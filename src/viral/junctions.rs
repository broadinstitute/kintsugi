//! `kintsugi experimental viral-junctions`: where viral sequence in a read stops and other DNA
//! begins. Research use only. Not validated. Step 1 of integration-site calling: it finds and
//! counts the joins; placing the other side in the human genome is a later step.
//!
//! Per read (only SEQ is read): the longest unbroken run of viral index k-mers (at least
//! `--min-kmer-block`) is the read's viral segment. The read is turned so that the segment reads
//! along the viral genome's forward strand. Each side of the segment with at least
//! `--min-foreign` bases and NO viral index k-mer at all is a candidate join: a stretch with any
//! viral k-mer is viral sequence the run broke on (a sequencing error, a lineage variant), not
//! another molecule's DNA.
//!
//! A join is named by its viral type, the viral base at its wall (1-based, in the type's position
//! record: its first record in --viral-fasta, normally its reference genome), and the side the
//! other DNA is on: `+` after the wall (higher viral positions), `-` before it. Bases the two
//! sides share at the join (microhomology) cannot be assigned by the read; they go to the viral
//! side, so the wall is the last base the viral genome explains. Joins are
//! clustered on those three, counting molecules (read names) and reads. For each cluster it also
//! counts the distinct partner sequences (the first --partner-prefix bases of the other side,
//! next to the wall): a real integration joins a viral wall to one human locus, so one wall with
//! many partners is the pattern of chimeras formed in the library, not integration.
//!
//! **Placement** (with --reference-positions): every partner k-mer that occurs once in the human
//! genome implies a human position for the junction base and the direction the human sequence
//! runs from it; the cluster's placement is the one most of its placed k-mers agree on (within a
//! few bases, same chromosome and direction), reported with how many agree. --reference-kmers
//! classes the partner: `viral` when its longest sequence matches a viral genome ungapped (24 or
//! more bases, at most one mismatch per ten; the other side of a join within the virus, whose
//! k-mers broke on an N, a variant or a read end), else `not_human` when most partner k-mers are absent from the human genome (a
//! plasmid's vector backbone, a contaminant), even if a few of them place, since a vector can carry
//! a short stretch that is unique in the human genome; `human_unplaced` when they are human but
//! none is genome-unique (repeats), `too_short` when the partner has no k-mer. The positions file
//! is sampled (a k-mer is stored only if its hash passes the file's stride), so a short partner
//! can be human, unique and still unplaced.
//!
//! Not yet: a molecule floor or any verdict. Every join this finds is a candidate.

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::io::Write;

use anyhow::{bail, Result};
use tracing::info;

use super::count::{load_index, LoadedIndex};
use super::RESEARCH_NOTICE;
use crate::cli::ViralJunctionsArgs;

fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|b| match b | 0x20 {
            b'a' => b'T',
            b'c' => b'G',
            b'g' => b'C',
            b't' => b'A',
            _ => b'N',
        })
        .collect()
}

/// Viral coordinates: canonical k-mer -> (type id, 0-based start in that type's position record,
/// genome length, forward). Only k-mers that occur once in the record are mapped.
#[derive(Default)]
pub(crate) struct Positions {
    pub map: HashMap<u64, (u16, u32, u32, bool)>,
    pub records: Vec<String>, // position record name per type id
    pub lengths: Vec<u32>,    // position record length per type id (0 = none)
    /// Position record sequence per type id (empty = none), for matching a join's other side.
    pub seqs: Vec<Vec<u8>>,
}

/// Seed length for matching a join's other side against the viral genomes.
const VIRAL_SEED: usize = 12;
/// A join's other side is `viral` when this many of its bases or more match a viral genome
/// ungapped, with at most one mismatch per ten bases (an N is neither).
pub(crate) const VIRAL_MATCH_MIN: usize = 24;

/// Where a join's other side matches a viral genome: the type, the first and last record base
/// matched (1-based; first > last when the match crosses the record's end), whether it reads
/// along the record's forward strand as the join's viral side does, and the bases matched and
/// mismatched.
#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize)]
pub(crate) struct PartnerViral {
    #[serde(rename = "type")]
    pub ty: String,
    pub start: u32,
    pub end: u32,
    pub same_strand: bool,
    pub bases: usize,
    pub mismatches: usize,
    /// Bases of the queried sequence (as given) before and after the matched stretch.
    #[serde(skip)]
    pub lead: usize,
    #[serde(skip)]
    pub trail: usize,
}

impl PartnerViral {
    /// Bases between the wall and the matched stretch: at the start of the other side when it
    /// lies after the wall, at its end when before.
    pub(crate) fn bases_to_wall(&self, after: bool) -> usize {
        if after {
            self.lead
        } else {
            self.trail
        }
    }
}

/// How far (bases, either way) the other side may pick up from where the viral side's genome
/// carries on and still be the same genome read through a variant rather than a join.
pub(crate) const VARIANT_GAP_MAX: u32 = 20;

/// The other side is the join's own genome, same strand, carrying on within
/// [`VARIANT_GAP_MAX`] bases of the wall: the reads follow the genome through a stretch that
/// differs from the record (a variant, an indel or an error), not a join. `len` is the record's
/// length (circular).
pub(crate) fn is_viral_variant(
    ty: &str,
    wall: u32,
    after: bool,
    pv: &PartnerViral,
    len: usize,
) -> bool {
    if pv.ty != ty || !pv.same_strand {
        return false;
    }
    // the other side's base nearest the wall
    let near = if after { pv.start } else { pv.end };
    let d = near.abs_diff(wall);
    let d = if len > 0 {
        d.min((len as u32).saturating_sub(d))
    } else {
        d
    };
    d <= VARIANT_GAP_MAX
}

/// Every viral position record's 12-mers, for seeding [`viral_match`].
pub(crate) struct ViralSeeds {
    map: HashMap<u32, Vec<(u16, u32)>>,
}

fn pack12(s: &[u8]) -> Option<u32> {
    let mut v = 0u32;
    for &b in s {
        let c = match b {
            b'A' | b'a' => 0,
            b'C' | b'c' => 1,
            b'G' | b'g' => 2,
            b'T' | b't' => 3,
            _ => return None,
        };
        v = (v << 2) | c;
    }
    Some(v)
}

impl ViralSeeds {
    pub(crate) fn new(pos: &Positions) -> Self {
        let mut map: HashMap<u32, Vec<(u16, u32)>> = HashMap::new();
        for (t, s) in pos.seqs.iter().enumerate() {
            if s.len() < VIRAL_SEED {
                continue;
            }
            // circular: seeds across the record's end too
            let c: Vec<u8> = s.iter().chain(&s[..VIRAL_SEED - 1]).copied().collect();
            for i in 0..s.len() {
                if let Some(k) = pack12(&c[i..i + VIRAL_SEED]) {
                    map.entry(k).or_default().push((t as u16, i as u32));
                }
            }
        }
        ViralSeeds { map }
    }
}

/// How many of a join's reads (the longest distinct ones) are tried for its viral match.
pub(crate) const VIRAL_MATCH_READS: usize = 8;

/// The best viral match among a join's reads: the longest read, then the next longest distinct
/// ones (up to [`VIRAL_MATCH_READS`] in all), each matched as [`viral_match`] does and kept only
/// when it starts within [`VIRAL_NEAR_WALL_MAX`] bases of the wall. Best: most bases matched, then
/// fewest mismatches, then nearest the wall. Returns the match and the read it came from.
pub(crate) fn best_viral_match<'a>(
    longest: &'a [u8],
    all: &'a [(Vec<u8>, bool)],
    after: bool,
    seeds: &ViralSeeds,
    pos: &Positions,
    types: &[String],
) -> Option<(PartnerViral, &'a [u8])> {
    let mut reads: Vec<&[u8]> = vec![longest];
    let mut rest: Vec<&[u8]> = all.iter().map(|(p, _)| p.as_slice()).collect();
    rest.sort_by(|a, b| b.len().cmp(&a.len()).then(a.cmp(b)));
    rest.dedup();
    reads.extend(
        rest.into_iter()
            .filter(|r| *r != longest)
            .take(VIRAL_MATCH_READS - 1),
    );
    reads
        .into_iter()
        .filter_map(|r| {
            viral_match(r, seeds, pos, types)
                .filter(|m| m.bases_to_wall(after) <= VIRAL_NEAR_WALL_MAX)
                .map(|m| (m, r))
        })
        .max_by(|(a, _), (b, _)| {
            a.bases
                .cmp(&b.bases)
                .then(b.mismatches.cmp(&a.mismatches))
                .then(b.bases_to_wall(after).cmp(&a.bases_to_wall(after)))
        })
}

/// The best ungapped match of `other` (on the join's viral forward strand) to any viral genome,
/// either strand, of at least [`VIRAL_MATCH_MIN`] bases with at most one mismatch per ten.
pub(crate) fn viral_match(
    other: &[u8],
    seeds: &ViralSeeds,
    pos: &Positions,
    types: &[String],
) -> Option<PartnerViral> {
    viral_match_min(other, seeds, pos, types, VIRAL_MATCH_MIN)
}

/// [`viral_match`] with its own minimum length (at least the seed length).
pub(crate) fn viral_match_min(
    other: &[u8],
    seeds: &ViralSeeds,
    pos: &Positions,
    types: &[String],
    min: usize,
) -> Option<PartnerViral> {
    let min = min.max(VIRAL_SEED);
    if other.len() < min {
        return None;
    }
    let mut best: Option<(i64, PartnerViral)> = None;
    for same in [true, false] {
        let q: Vec<u8> = if same { other.to_vec() } else { revcomp(other) };
        let mut tried: std::collections::HashSet<(u16, i64)> = Default::default();
        for i in 0..=q.len() - VIRAL_SEED {
            let Some(k) = pack12(&q[i..i + VIRAL_SEED]) else {
                continue;
            };
            let Some(hits) = seeds.map.get(&k) else {
                continue;
            };
            if hits.len() > 64 {
                continue; // low-complexity seed
            }
            for &(t, p) in hits {
                let s = &pos.seqs[t as usize];
                let len = s.len() as i64;
                let d = p as i64 - i as i64; // record offset of q[0]
                if !tried.insert((t, d.rem_euclid(len))) {
                    continue;
                }
                // the best-scoring stretch on this diagonal: match +1, mismatch -4, N 0
                let (mut sc, mut st, mut top) = (0i64, 0usize, (0i64, 0usize, 0usize));
                for (j, &b) in q.iter().enumerate() {
                    let r = s[(d + j as i64).rem_euclid(len) as usize].to_ascii_uppercase();
                    let b = b.to_ascii_uppercase();
                    sc += if b == b'N' || r == b'N' {
                        0
                    } else if b == r {
                        1
                    } else {
                        -4
                    };
                    if sc <= 0 {
                        sc = 0;
                        st = j + 1;
                    } else if sc > top.0 {
                        top = (sc, st, j + 1);
                    }
                }
                let (score, a, e) = top;
                let n = e.saturating_sub(a);
                if n < min {
                    continue;
                }
                let mm = (a..e)
                    .filter(|&j| {
                        let r = s[(d + j as i64).rem_euclid(len) as usize].to_ascii_uppercase();
                        let b = q[j].to_ascii_uppercase();
                        b != b'N' && r != b'N' && b != r
                    })
                    .count();
                if mm * 10 > n {
                    continue;
                }
                let first = (d + a as i64).rem_euclid(len) as u32 + 1;
                let last = (d + e as i64 - 1).rem_euclid(len) as u32 + 1;
                // a match read on the other strand runs down the record from the join
                let (start, end) = if same { (first, last) } else { (last, first) };
                // q[a..e] in the query's own orientation
                let (lead, trail) = if same {
                    (a, q.len() - e)
                } else {
                    (q.len() - e, a)
                };
                if best.as_ref().is_none_or(|(b, _)| score > *b) {
                    best = Some((
                        score,
                        PartnerViral {
                            ty: types.get(t as usize).cloned().unwrap_or_default(),
                            start,
                            end,
                            same_strand: same,
                            bases: n,
                            mismatches: mm,
                            lead,
                            trail,
                        },
                    ));
                }
            }
        }
    }
    best.map(|(_, v)| v)
}

pub(crate) fn positions(
    idx: &LoadedIndex,
    records: &[super::Record],
    type_map: Option<&HashMap<String, String>>,
) -> Positions {
    let mut first: BTreeMap<u16, &super::Record> = BTreeMap::new();
    for r in records {
        let t = super::type_of(&r.name, type_map);
        if let Some(id) = idx.types.iter().position(|x| *x == t) {
            first.entry(id as u16).or_insert(r);
        }
    }
    let mut names = vec![String::new(); idx.types.len()];
    let mut lengths = vec![0u32; idx.types.len()];
    let mut seqs = vec![Vec::new(); idx.types.len()];
    let mut seen: HashMap<u64, Option<(u16, u32, u32, bool)>> = HashMap::new();
    for (t, r) in &first {
        names[*t as usize] = r.name.clone();
        seqs[*t as usize] = r.seq.clone();
        let len = r.seq.len();
        lengths[*t as usize] = len as u32;
        let mut seq = r.seq.clone();
        if len >= idx.k {
            seq.extend_from_slice(&r.seq[..idx.k - 1]); // circular join, as the index
        }
        for (km, pos, fwd) in crate::kmer::kmer_iter_stranded(&seq, idx.k) {
            if !idx.kmers.contains_key(&km) {
                continue;
            }
            seen.entry(km)
                .and_modify(|e| *e = None)
                .or_insert(Some((*t, pos as u32, len as u32, fwd)));
        }
    }
    Positions {
        map: seen
            .into_iter()
            .filter_map(|(k, v)| v.map(|v| (k, v)))
            .collect(),
        records: names,
        lengths,
        seqs,
    }
}

/// One join seen in one read.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Join {
    pub ty: u16,
    /// 1-based viral base at the wall (the last viral base before the other DNA).
    pub wall: u32,
    /// `true`: the other DNA is after the wall (`+`, higher viral positions).
    pub after: bool,
    /// The other DNA as it lies on the viral genome's forward strand.
    pub partner: Vec<u8>,
    /// The whole read turned to the viral forward strand, and the index in it where the join
    /// falls: the first base after the viral segment (`after`) or its first base (`!after`).
    pub read: Vec<u8>,
    pub junction_at: usize,
}

impl Join {
    /// The `n` partner bases nearest the wall, or `None` when the partner is shorter.
    pub fn prefix(&self, n: usize) -> Option<&[u8]> {
        if self.partner.len() < n {
            None
        } else if self.after {
            Some(&self.partner[..n])
        } else {
            Some(&self.partner[self.partner.len() - n..])
        }
    }
}

/// The joins in one read: at most one per side of its longest viral run.
pub(crate) fn read_joins(
    idx: &LoadedIndex,
    pos: &Positions,
    seq: &[u8],
    min_block: usize,
    min_foreign: usize,
) -> Vec<Join> {
    let k = idx.k;
    let n = seq.len();
    // (read offset, canonical k-mer, read's own spelling is canonical)
    let hits: Vec<(usize, u64, bool)> = crate::kmer::kmer_iter_stranded(seq, k)
        .filter(|(km, _, _)| idx.kmers.contains_key(km))
        .map(|(km, p, f)| (p, km, f))
        .collect();
    let (mut best, mut cur) = ((0usize, 0usize), (0usize, 0usize));
    for i in 0..hits.len() {
        cur = if i > 0 && hits[i - 1].0 + 1 == hits[i].0 {
            (cur.0, i)
        } else {
            (i, i)
        };
        if cur.1 - cur.0 > best.1 - best.0 {
            best = cur;
        }
    }
    if hits.is_empty() || best.1 - best.0 + 1 < min_block {
        return Vec::new();
    }
    let run = &hits[best.0..=best.1];
    // Mapped k-mers of the run: (read offset, type, viral start, genome length, read runs along
    // the viral forward strand here).
    let mapped: Vec<(usize, u16, i64, i64, bool)> = run
        .iter()
        .filter_map(|(p, km, read_canon)| {
            let (t, vs, len, rec_canon) = pos.map.get(km)?;
            Some((*p, *t, *vs as i64, *len as i64, read_canon == rec_canon))
        })
        .collect();
    let Some(&(_, ty, _, len, _)) = mapped.first() else {
        return Vec::new();
    };
    let votes = |f: bool| mapped.iter().filter(|m| m.1 == ty && m.4 == f).count();
    let (fv, rv) = (votes(true), votes(false));
    if fv == rv {
        return Vec::new();
    }
    let read_fwd = fv > rv;
    // Viral 0-based coordinate of read base r, from the nearest consistent mapped k-mer.
    let coord = |r: usize| -> Option<i64> {
        let m = mapped
            .iter()
            .filter(|m| m.1 == ty && m.4 == read_fwd)
            .min_by_key(|m| (m.0 as i64 - r as i64).abs())?;
        let d = r as i64 - m.0 as i64;
        let c = if read_fwd {
            m.2 + d
        } else {
            m.2 + (k as i64 - 1) - d
        };
        Some(c.rem_euclid(len))
    };
    let a = run[0].0; // first read base of the viral segment
    let b = run[run.len() - 1].0 + k - 1; // last read base
                                          // A side counts as other DNA only if its `min_foreign` bases next to the wall are all
                                          // A/C/G/T (so their k-mers can be checked; an N leaves the windows over it unchecked) and no
                                          // viral k-mer lies anywhere on it. Without the first condition, a viral read broken by a
                                          // sequencing error and a nearby N passes for lack of evidence: duplex consensus leaves Ns
                                          // where its strands disagree.
    let acgt = |r: std::ops::Range<usize>| {
        seq[r]
            .iter()
            .all(|b| matches!(b | 0x20, b'a' | b'c' | b'g' | b't'))
    };
    let no_viral = |lo: usize, hi: usize| !hits.iter().any(|(p, _, _)| *p + k > lo && *p < hi);
    // A side whose viral k-mers do not carry on the segment's genome: its nearest viral k-mer to
    // the wall is another type, the other strand, or more than VARIANT_GAP_MAX bases from where
    // the segment would be. That side is still other DNA for this wall: a join within the viral
    // genome (a deletion, inversion or duplication), not a variant or a sequencing error, which
    // shift the position by a few bases or not at all.
    let jumps = |near: Option<&(usize, u64, bool)>| -> bool {
        let Some(&(p, km, read_canon)) = near else {
            return false;
        };
        let Some((t, vs, _, rec_canon)) = pos.map.get(&km) else {
            return false;
        };
        if *t != ty || (read_canon == *rec_canon) != read_fwd {
            return true;
        }
        let Some(expect) = coord(p) else {
            return false;
        };
        let actual = if read_fwd {
            *vs as i64
        } else {
            *vs as i64 + k as i64 - 1
        };
        let d = (actual - expect).rem_euclid(len);
        d.min(len - d) > VARIANT_GAP_MAX as i64
    };
    let left_ok = no_viral(0, a) || jumps(hits.iter().rev().find(|(p, _, _)| *p + k <= a));
    let right_ok = no_viral(b + 1, n) || jumps(hits.iter().find(|(p, _, _)| *p > b));
    let clean_left = a >= min_foreign && acgt(a - min_foreign..a) && left_ok;
    let clean_right =
        n > b && n - (b + 1) >= min_foreign && acgt(b + 1..b + 1 + min_foreign) && right_ok;
    // On the viral forward strand: the part before the segment and the part after it, each with
    // the read base at its wall.
    let (before, after) = if read_fwd {
        (
            (clean_left, a, seq[..a].to_vec()),
            (clean_right, b, seq[b + 1..].to_vec()),
        )
    } else {
        (
            (clean_right, b, revcomp(&seq[b + 1..])),
            (clean_left, a, revcomp(&seq[..a])),
        )
    };
    // The read on the viral forward strand, and its viral segment's first and last index there.
    let vread = if read_fwd { seq.to_vec() } else { revcomp(seq) };
    let (va, vb) = if read_fwd {
        (a, b)
    } else {
        (n - 1 - b, n - 1 - a)
    };
    let mut out = Vec::new();
    for (is_after, (ok, wall_base, partner)) in [(false, before), (true, after)] {
        if ok {
            if let Some(c) = coord(wall_base) {
                out.push(Join {
                    ty,
                    wall: (c + 1) as u32,
                    after: is_after,
                    partner,
                    read: vread.clone(),
                    junction_at: if is_after { vb + 1 } else { va },
                });
            }
        }
    }
    out
}

/// Where a cluster's partner sits in the human genome.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Placement {
    pub chrom_id: u16,
    /// 1-based human base next to the viral wall.
    pub pos: u32,
    /// The human sequence continues from `pos` toward higher (`true`) or lower coordinates.
    pub downstream: bool,
    /// Partner k-mers placed within `PLACE_SLACK` of this placement, and all placed k-mers.
    pub agree: usize,
    pub placed: usize,
}

/// Placed k-mers voting for junction positions this close (in bases, same chromosome and
/// direction) count as one placement: sequencing errors and small indels in the partner shift a
/// k-mer's implied junction by a base or two.
const PLACE_SLACK: i64 = 3;

/// Bases next to the wall that may be neither viral nor human (non-templated bases inserted when
/// the virus joined the chromosome) before the human-share measure starts on a partner.
pub(crate) const JUNCTION_INSERT_MAX: usize = 10;

/// The most bases between the wall and a viral match for the other side to count as viral: more
/// is other DNA (an adapter, say) that happens to carry viral sequence further on.
pub(crate) const VIRAL_NEAR_WALL_MAX: usize = 30;

/// The shortest viral stretch next to the wall that lets the human-share measure start past it.
pub(crate) const WALL_VIRAL_MIN: usize = 18;

/// A stretch of viral sequence between the wall and the other DNA (a piece of a viral genome, of
/// either strand, joined in between): [`WALL_VIRAL_MIN`] or more bases of the partner matching a
/// viral genome, starting within 2 bases of the wall and leaving at least a k-mer past it. The
/// genome is the join's own (`ty`): a stretch that short matching another type is left alone. The
/// human-share measure and the first human base then start past it.
pub(crate) fn wall_viral(
    ty: &str,
    partner: &[u8],
    after: bool,
    k: usize,
    seeds: &ViralSeeds,
    pos: &Positions,
    types: &[String],
) -> Option<PartnerViral> {
    // the bases next to the wall, as the partner reads (its start when after, its end when before)
    let w = partner.len().min(60);
    let win = if after {
        &partner[..w]
    } else {
        &partner[partner.len() - w..]
    };
    let m = viral_match_min(win, seeds, pos, types, WALL_VIRAL_MIN)?;
    if m.ty != ty {
        return None;
    }
    let (near, far) = if after {
        (m.lead, m.trail)
    } else {
        (m.trail, m.lead)
    };
    let past = far + (partner.len() - w);
    (near <= 2 && past >= k).then_some(m)
}

/// A partner's k-mers as (bases between the wall and the k-mer, in the human genome).
fn partner_kmer_flags(
    p: &[u8],
    after: bool,
    k: usize,
    is_human: &impl Fn(u64) -> bool,
) -> Vec<(usize, bool)> {
    crate::kmer::kmer_iter(p, k)
        .map(|(km, o)| {
            let d = if after { o } else { p.len() - (o + k) };
            (d, is_human(km))
        })
        .collect()
}

/// Bases between the wall and a partner's nearest human k-mer, when that k-mer starts within
/// `insert_max` bases of the wall; `None` when none is that close.
fn unmatched_len(flags: &[(usize, bool)], insert_max: usize) -> Option<usize> {
    flags
        .iter()
        .filter(|&&(d, h)| h && d <= insert_max)
        .map(|&(d, _)| d)
        .min()
}

/// (human, total) partner k-mers for the `not_human` test. A partner whose k-mers next to the wall
/// are absent from the human genome but which turns human within `insert_max` bases is
/// measured from that first human k-mer: every k-mer overlapping a few inserted bases at the
/// junction is non-human, and on a 30–40-base partner they outnumber the human ones. A partner with
/// no human k-mer that close (a vector, a contaminant) is measured whole.
///
/// `piece`: bases next to the wall that are a piece of viral sequence ([`wall_viral`]; 0 for
/// none). The insert allowance starts past them, and a partner with no human k-mer that close is
/// measured past them: a k-mer on the piece says nothing about the other DNA.
pub(crate) fn partner_human_share(
    partners: &[(Vec<u8>, bool)],
    k: usize,
    piece: usize,
    is_human: impl Fn(u64) -> bool,
) -> (usize, usize) {
    let (mut h, mut n) = (0, 0);
    for (p, after) in partners {
        let flags = partner_kmer_flags(p, *after, k, &is_human);
        let m = unmatched_len(&flags, piece + JUNCTION_INSERT_MAX).unwrap_or(piece);
        for &(d, x) in &flags {
            if d >= m {
                n += 1;
                h += usize::from(x);
            }
        }
    }
    (h, n)
}

/// The cluster's bases between the wall and the first human k-mer: the most common count among
/// its partners (ties to the smaller), so one read's error near the wall does not set it. A
/// partner with no human k-mer near the wall counts as 0, unless a viral `piece` sits at the
/// wall ([`partner_human_share`]): then it has too little past the piece to say, and no vote.
pub(crate) fn cluster_unmatched(
    partners: &[(Vec<u8>, bool)],
    k: usize,
    piece: usize,
    is_human: impl Fn(u64) -> bool,
) -> usize {
    let mut n: HashMap<usize, usize> = HashMap::new();
    for (p, after) in partners {
        let m = unmatched_len(
            &partner_kmer_flags(p, *after, k, &is_human),
            piece + JUNCTION_INSERT_MAX,
        );
        match m {
            Some(m) => *n.entry(m).or_default() += 1,
            None if piece == 0 => *n.entry(0).or_default() += 1,
            None => {}
        }
    }
    n.into_iter()
        .max_by_key(|&(m, c)| (c, std::cmp::Reverse(m)))
        .map_or(0, |(m, _)| m)
}

/// The `m` partner bases next to the wall (its start when after, its end when before).
fn wall_bases(p: &[u8], after: bool, m: usize) -> String {
    let m = m.min(p.len());
    let b = if after { &p[..m] } else { &p[p.len() - m..] };
    String::from_utf8_lossy(b).into_owned()
}

/// The partner k-mers' sampled hashes, for one batched lookup.
pub(crate) fn partner_kmers(partners: &[(Vec<u8>, bool)], k: usize) -> Vec<u64> {
    partners
        .iter()
        .flat_map(|(p, _)| crate::kmer::kmer_iter(p, k).map(|(km, _)| km))
        .collect()
}

/// Vote the partners' genome-unique k-mers into placements: the `max` strongest vote clusters,
/// most agreeing k-mers first. Each partner is (sequence on the viral forward strand, other DNA
/// after the wall); its junction base is its first base when after, its last when before.
pub(crate) fn place_candidates(
    partners: &[(Vec<u8>, bool)],
    k: usize,
    hits: &HashMap<u64, crate::reference_positions::Hit>,
    max: usize,
) -> Vec<Placement> {
    // (chrom, junction 0-based, downstream)
    let mut votes: Vec<(u16, i64, bool)> = Vec::new();
    for (p, after) in partners {
        let j = if *after { 0i64 } else { p.len() as i64 - 1 };
        for (km, o, canon_fwd) in crate::kmer::kmer_iter_stranded(p, k) {
            let Some(h) = hits.get(&km) else { continue };
            let same = canon_fwd == h.fwd; // partner forward strand = genome forward strand
            let d = j - o as i64;
            let g = if same {
                h.pos as i64 + d
            } else {
                h.pos as i64 + (k as i64 - 1) - d
            };
            // Away from the wall: increasing partner index when after, decreasing when before.
            let downstream = same == *after;
            votes.push((h.chrom_id, g, downstream));
        }
    }
    if votes.is_empty() {
        return Vec::new();
    }
    let placed = votes.len();
    let mut scored: Vec<(usize, std::cmp::Reverse<(u16, i64, bool)>)> = votes
        .iter()
        .map(|&(c, g, d)| {
            let n = votes
                .iter()
                .filter(|&&(c2, g2, d2)| c2 == c && d2 == d && (g2 - g).abs() <= PLACE_SLACK)
                .count();
            (n, std::cmp::Reverse((c, g, d)))
        })
        .collect();
    scored.sort_unstable_by(|a, b| b.cmp(a));
    // the strongest vote clusters, each more than PLACE_SLACK from the ones already taken
    let mut out: Vec<Placement> = Vec::new();
    for (agree, std::cmp::Reverse((chrom_id, g, downstream))) in scored {
        if out.len() == max {
            break;
        }
        if g < 0
            || out.iter().any(|p| {
                p.chrom_id == chrom_id
                    && p.downstream == downstream
                    && (p.pos as i64 - 1 - g).abs() <= PLACE_SLACK
            })
        {
            continue;
        }
        out.push(Placement {
            chrom_id,
            pos: (g + 1) as u32,
            downstream,
            agree,
            placed,
        });
    }
    out
}

/// The strongest placement of [`place_candidates`].
pub(crate) fn place(
    partners: &[(Vec<u8>, bool)],
    k: usize,
    hits: &HashMap<u64, crate::reference_positions::Hit>,
) -> Option<Placement> {
    place_candidates(partners, k, hits, 1).into_iter().next()
}

/// A placement resting on fewer than [`LOCUS_FEW`] agreeing genome-unique k-mers stands only when
/// the placed locus spells at least this share of the partners' human k-mers. A partner from a
/// repeated sequence can carry a few k-mers unique in the genome that point at a diverged copy of
/// the repeat, while its other k-mers match the exact copies elsewhere: the vote then agrees, on a
/// handful of k-mers, on a locus that explains little of the partner. A placement with many
/// agreeing unique k-mers stands whatever the share: a partner can hold a second human piece past
/// a further join (the share then counts both pieces), or a cluster can hold partners of two
/// events at one wall.
pub(crate) const LOCUS_MIN: f64 = 0.5;

/// Agreeing genome-unique k-mers below which a placement must also explain its partner ([`LOCUS_MIN`]).
pub(crate) const LOCUS_FEW: usize = 20;

/// A placement whose locus spells less than this share of the partners' human k-mers does not
/// stand however many unique k-mers agree on it: a repeat with many diverged copies (an Alu) splits
/// its unique k-mers' votes among copies, and the strongest cluster can be a copy that spells a
/// few k-mers of the partner while another locus spells nearly all of it.
pub(crate) const LOCUS_FLOOR: f64 = 0.25;

/// Vote clusters tried, strongest first, for a locus that explains the partner ([`LOCUS_MIN`]).
pub(crate) const PLACE_CANDIDATES: usize = 5;

/// Partners read for [`locus_share`] (a strong join has thousands; the share settles well before).
const LOCUS_PARTNERS: usize = 200;

/// The share of the partners' human k-mers that the human reference spells in `window` (the
/// placed locus and its surroundings), or `None` when no partner k-mer is human.
pub(crate) fn locus_share(
    partners: &[(Vec<u8>, bool)],
    k: usize,
    window: &[u8],
    is_human: impl Fn(u64) -> bool,
) -> Option<f64> {
    let here: std::collections::HashSet<u64> = crate::kmer::kmer_iter(window, k)
        .map(|(km, _)| km)
        .collect();
    let (mut human, mut hit) = (0usize, 0usize);
    for (p, _) in partners.iter().take(LOCUS_PARTNERS) {
        for (km, _) in crate::kmer::kmer_iter(p, k) {
            if is_human(km) {
                human += 1;
                hit += usize::from(here.contains(&km));
            }
        }
    }
    (human > 0).then(|| hit as f64 / human as f64)
}

/// Most bases at a join that both sides could spell (microhomology) this measure reports.
pub(crate) const SHARED_MAX: usize = 20;

/// Viral record base at 1-based position `p` (circular).
fn rec_base(rec: &[u8], p: i64) -> u8 {
    rec[(p - 1).rem_euclid(rec.len() as i64) as usize].to_ascii_uppercase()
}

/// Bases at the wall that the human genome also spells next to the join's first human base
/// (`hp`, 1-based; `dir` the way the human DNA runs from it, away from the wall), read from the
/// human reference: the largest `j` such that the `j` viral bases at the wall equal the `j` human
/// bases past `hp` toward the wall, on the viral forward strand. Those bases are the viral side's
/// (the wall is the last base the viral genome explains) but could equally be the human side's.
#[allow(clippy::too_many_arguments)]
pub(crate) fn human_shared(
    rec: &[u8],
    wall: u32,
    after: bool,
    fasta: &mut crate::build_fusion_index::IndexedFasta,
    chrom: &str,
    hp: u32,
    dir_plus: bool,
) -> usize {
    if rec.is_empty() || !fasta.has(chrom) {
        return 0;
    }
    let n = SHARED_MAX;
    let hp = hp as usize;
    // the human bases past hp toward the wall: below it when the human DNA runs up from it
    let got = if dir_plus {
        if hp <= n {
            return 0;
        }
        fasta.fetch(chrom, hp - 1 - n, hp - 2) // 1-based hp-n ..= hp-1
    } else {
        fasta.fetch(chrom, hp, hp + n - 1) // 1-based hp+1 ..= hp+n
    };
    let Ok(h) = got else { return 0 };
    // i-th human base toward the wall, as the viral forward strand reads it
    let comp = after != dir_plus;
    let human_at = |i: usize| -> Option<u8> {
        let b = if dir_plus {
            *h.get(h.len().checked_sub(i)?)?
        } else {
            *h.get(i - 1)?
        };
        let b = b.to_ascii_uppercase();
        Some(if comp {
            match b {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                b'T' => b'A',
                x => x,
            }
        } else {
            b
        })
    };
    let w = wall as i64;
    (1..=n)
        .take_while(|&i| {
            let v = rec_base(
                rec,
                if after {
                    w - i as i64 + 1
                } else {
                    w + i as i64 - 1
                },
            );
            matches!(human_at(i), Some(b) if b == v && b != b'N')
        })
        .count()
}

/// Bases at a join within the viral genomes that both stretches spell: the viral bases at the
/// wall equal the bases next to the partner's match on its genome (same strand only).
pub(crate) fn viral_shared(
    rec: &[u8],
    wall: u32,
    after: bool,
    prec: &[u8],
    pv: &PartnerViral,
) -> usize {
    if rec.is_empty() || prec.is_empty() || !pv.same_strand {
        return 0;
    }
    let (w, s, e) = (wall as i64, pv.start as i64, pv.end as i64);
    (1..=SHARED_MAX as i64)
        .take_while(|&i| {
            if after {
                rec_base(rec, w - i + 1) == rec_base(prec, s - i)
            } else {
                rec_base(rec, w + i - 1) == rec_base(prec, e + i)
            }
        })
        .count()
}

/// `pos` moved `m` bases away from the wall along the human direction (`downstream`: higher
/// coordinates).
fn shift_from_wall(pos: u32, downstream: bool, m: usize) -> u32 {
    if downstream {
        pos + m as u32
    } else {
        pos.saturating_sub(m as u32).max(1)
    }
}

/// A cluster's partner class. Most partner k-mers absent from the human genome make it
/// `not_human` even when a few of them place: a plasmid's vector can carry a short stretch that
/// is unique in the human genome, and a placement on that stretch is not an integration site.
pub(crate) fn classify(
    placed: bool,
    human_share: Option<(usize, usize)>,
    have_positions: bool,
) -> &'static str {
    match human_share {
        Some((_, 0)) if !placed => "too_short",
        Some((h, n)) if n > 0 && (h as f64) < 0.5 * n as f64 => "not_human",
        _ if placed => "placed",
        Some(_) => "human_unplaced",
        None if have_positions => "unplaced",
        None => "NA",
    }
}

type Key = (u16, u32, bool);

/// One (type, wall, side) cluster of joins.
#[derive(Default)]
pub(crate) struct Cluster {
    molecules: BTreeSet<Vec<u8>>,
    reads: u64,
    partners: BTreeMap<Vec<u8>, BTreeSet<Vec<u8>>>,
    /// Up to PILE_CAP reads (turned to the viral forward strand) with the join's index in each and
    /// the read name, for the contig view.
    pile: Vec<(Vec<u8>, usize, Vec<u8>)>,
    /// The other read of each pile read's pair, as sequenced (adapter trimmed), when the BAM
    /// holds the pair's two records next to each other (name-grouped, as unaligned BAMs are).
    mates: Vec<Option<Vec<u8>>>,
    longest: Vec<u8>,
    all: Vec<(Vec<u8>, bool)>,
}

/// The junction settings.
pub(crate) struct JunctionSettings {
    pub block: usize,
    pub min_foreign: usize,
    pub partner_prefix: usize,
}

/// Joins accumulated read by read.
#[derive(Default)]
pub(crate) struct JunctionAcc {
    clusters: BTreeMap<Key, Cluster>,
    joined_reads: u64,
    adapter_trimmed: u64,
    /// The previous record (name, adapter-trimmed bases), for its mate.
    prev_q: Vec<u8>,
    prev_seq: Vec<u8>,
    /// Pile reads whose mate is the next record if that record has `pending_q` as its name.
    pending: Vec<(Key, usize)>,
    pending_q: Vec<u8>,
}

/// The Illumina TruSeq adapters as read after the insert (read 1, read 2): a read whose fragment is
/// shorter than the read runs into one. Adapter is neither viral nor human, so a viral read running
/// into it looks like a join to non-human DNA.
/// Both start `AGATCGGAAGAG`.
const ADAPTERS: [&[u8]; 2] = [
    b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC",
    b"AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT",
];
/// Fewest adapter bases matched for a cut (at a read's end, fewer are left uncut).
const ADAPTER_MIN: usize = 12;
/// Adapter bases compared at most: an insertion or deletion further into the adapter (common in
/// read-through tails) must not hide it.
const ADAPTER_CMP: usize = 20;

/// Where an adapter starts in `seq`, leftmost: its first [`ADAPTER_CMP`] bases (or all that
/// remain at the read's end, at least [`ADAPTER_MIN`]) matching one of [`ADAPTERS`] with at most
/// one mismatch per ten bases (at least one): a sequencing error in the adapter must not hide it.
fn adapter_start(seq: &[u8]) -> Option<usize> {
    let up = |b: u8| b.to_ascii_uppercase();
    (0..=seq.len().saturating_sub(ADAPTER_MIN)).find(|&i| {
        ADAPTERS.iter().any(|a| {
            let l = a.len().min(seq.len() - i).min(ADAPTER_CMP);
            let allowed = (l / 10).max(1);
            let mut mm = 0;
            for (x, y) in seq[i..i + l].iter().zip(a.iter()) {
                if up(*x) != *y {
                    mm += 1;
                    if mm > allowed {
                        return false;
                    }
                }
            }
            true
        })
    })
}

/// The read without adapter read-through: cut at the adapter's start (keep what is before it)
/// or, for a read stored reverse-complemented in an aligned BAM where the adapter sits at the
/// start, after its reverse complement's end (keep what is after it). `None` when the read
/// carries neither.
pub(crate) fn trim_adapter(seq: &[u8]) -> Option<&[u8]> {
    if let Some(i) = adapter_start(seq) {
        return Some(&seq[..i]);
    }
    let rc = revcomp(seq);
    adapter_start(&rc).map(|i| &seq[seq.len() - i..])
}

impl JunctionAcc {
    /// Add one calling read.
    pub(crate) fn observe(
        &mut self,
        idx: &LoadedIndex,
        pos: &Positions,
        s: &JunctionSettings,
        qname: &[u8],
        seq: &[u8],
    ) {
        let seq = match trim_adapter(seq) {
            Some(t) => {
                self.adapter_trimmed += 1;
                t
            }
            None => seq,
        };
        // the mate of pile reads seen just before this record
        if !self.pending.is_empty() {
            if self.pending_q == qname {
                for (k, i) in self.pending.drain(..) {
                    if let Some(c) = self.clusters.get_mut(&k) {
                        c.mates[i] = Some(seq.to_vec());
                    }
                }
            } else {
                self.pending.clear();
            }
        }
        let joins = read_joins(idx, pos, seq, s.block, s.min_foreign);
        if !joins.is_empty() {
            self.joined_reads += 1;
        }
        for j in joins {
            let c = self.clusters.entry((j.ty, j.wall, j.after)).or_default();
            c.molecules.insert(qname.to_vec());
            c.reads += 1;
            if let Some(pre) = j.prefix(s.partner_prefix) {
                c.partners
                    .entry(pre.to_vec())
                    .or_default()
                    .insert(qname.to_vec());
            }
            if j.partner.len() > c.longest.len() {
                c.longest = j.partner.clone();
            }
            if c.pile.len() < PILE_CAP {
                c.pile.push((j.read, j.junction_at, qname.to_vec()));
                if self.prev_q == qname {
                    c.mates.push(Some(self.prev_seq.clone()));
                } else {
                    c.mates.push(None);
                    self.pending
                        .push(((j.ty, j.wall, j.after), c.pile.len() - 1));
                    self.pending_q.clear();
                    self.pending_q.extend_from_slice(qname);
                }
            }
            c.all.push((j.partner, j.after));
        }
        self.prev_q.clear();
        self.prev_q.extend_from_slice(qname);
        self.prev_seq.clear();
        self.prev_seq.extend_from_slice(seq);
    }
}

/// Viral coordinates from the FASTA the index was built from.
pub(crate) fn load_positions(
    idx: &LoadedIndex,
    viral_fasta: &std::path::Path,
    type_map: Option<&std::path::Path>,
) -> Result<Positions> {
    let records = super::read_fasta(viral_fasta)?;
    let type_map = type_map.map(super::read_type_map).transpose()?;
    let pos = positions(idx, &records, type_map.as_ref());
    if pos.map.is_empty() {
        bail!("no index k-mer maps to a position in --viral-fasta: is it the FASTA the index was built from?");
    }
    info!(mapped_kmers = pos.map.len(), "viral positions loaded");
    Ok(pos)
}

/// Reads kept per join for the contig view.
pub(crate) const PILE_CAP: usize = 400;
/// Reads drawn under a contig (one per molecule, most central first).
pub(crate) const SHOW_READS: usize = 40;

/// One read of a fragment drawn under a contig: where it starts in the contig (may be negative:
/// it starts before the contig) and its bases, on the contig's strand.
#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize)]
pub(crate) struct PileMate {
    pub start: i64,
    pub seq: String,
    /// This read crosses the join (it is the read the join was found in).
    pub junction: bool,
}

/// One fragment (read pair) under a contig: the junction read and, when found and placed, its
/// mate.
#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize)]
pub(crate) struct PileFrag {
    pub name: String,
    pub mates: Vec<PileMate>,
    /// `found`: the mate is drawn; `off_contig`: the mate was found but shares too little
    /// sequence with the contig to place (the insert is longer than the contig reaches);
    /// `missing`: the BAM did not hold it next to this read (or the read is unpaired).
    pub mate: &'static str,
    /// The mate as sequenced, when found but not placed (`off_contig`).
    pub unplaced_mate: Option<String>,
}

/// The junction contig: the majority base at each position across a join's reads, lined up at
/// the join, kept while at least two reads cover it (one, when the join has a single read).
#[derive(Debug, Clone, PartialEq, serde::Serialize)]
pub(crate) struct Contig {
    /// On the viral forward strand.
    pub seq: String,
    /// Index in `seq` where the join falls: bases before it are one side, from it the other.
    pub junction: usize,
    /// `true`: the viral part is left of the junction (the other DNA is after the wall).
    pub viral_left: bool,
    /// Reads covering each contig base.
    pub depth: Vec<u32>,
    /// Viral positions (1-based, the position record's) of the viral part's first and last base
    /// as drawn, left to right: the stretch from the wall that follows the record.
    pub viral_span: (u32, u32),
    /// The viral side's bases past that stretch (away from the junction), when there are any.
    pub viral_rest: Option<ContigRest>,
    /// Human coordinates of the other part's first and last base as drawn, left to right, when
    /// the join is placed.
    pub human_span: Option<(String, u32, u32)>,
    /// A join within the viral genome: the other part's bases past its viral match (away from
    /// the junction), when a k-mer's worth or more ([`place_rests`]).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub other_rest: Option<ContigRest>,
    /// That other part's viral match over the whole contig (the row's is from one read).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub other_match: Option<PartnerViral>,
    pub frags: Vec<PileFrag>,
    pub reads_kept: usize,
    /// Molecules among the kept reads (one per read name), and how many distinct contig spans
    /// they cover (leftmost to rightmost base of the molecule's reads placed on the contig):
    /// copies of one fragment share a span.
    pub molecules_kept: usize,
    pub distinct_spans: usize,
}

fn as_refs(p: &[(Vec<u8>, i64)]) -> Vec<(&[u8], i64)> {
    p.iter().map(|(r, s)| (r.as_slice(), *s)).collect()
}

/// Seed length for placing a mate on a contig.
const MATE_SEED: usize = 15;

/// Where `read` (either strand) sits on `contig`, ungapped: the start (may be negative) and the
/// read on the contig's strand. Needs seeds on one diagonal from at least two distinct read
/// positions and at most 10% mismatches over the overlap.
fn place_on(contig: &[u8], read: &[u8]) -> Option<(i64, Vec<u8>)> {
    if contig.len() < MATE_SEED || read.len() < MATE_SEED {
        return None;
    }
    let mut at: HashMap<&[u8], Vec<usize>> = HashMap::new();
    for i in 0..=contig.len() - MATE_SEED {
        at.entry(&contig[i..i + MATE_SEED]).or_default().push(i);
    }
    let mut best: Option<(usize, i64, Vec<u8>)> = None;
    for r in [read.to_ascii_uppercase(), revcomp(read)] {
        let mut votes: HashMap<i64, usize> = HashMap::new();
        for i in 0..=r.len() - MATE_SEED {
            if let Some(ps) = at.get(&r[i..i + MATE_SEED]) {
                for &p in ps {
                    *votes.entry(p as i64 - i as i64).or_default() += 1;
                }
            }
        }
        if let Some((&d, &n)) = votes
            .iter()
            .max_by_key(|(d, n)| (**n, std::cmp::Reverse(**d)))
        {
            if n >= 2 && best.as_ref().is_none_or(|b| n > b.0) {
                best = Some((n, d, r));
            }
        }
    }
    let (_, d, r) = best?;
    let (mut over, mut mm) = (0usize, 0usize);
    for (i, b) in r.iter().enumerate() {
        let c = d + i as i64;
        if c >= 0 && (c as usize) < contig.len() {
            over += 1;
            mm += usize::from(*b != contig[c as usize] && *b != b'N' && contig[c as usize] != b'N');
        }
    }
    (mm * 10 <= over).then_some((d, r))
}

/// The majority base per position over reads placed in one frame (`(bases, start)`), kept
/// outward from `junction` while at least `floor` reads cover it: the sequence, the junction's
/// index in it, the depth, and the frame position of its first base.
fn consensus(
    reads: &[(&[u8], i64)],
    junction: i64,
    floor: u32,
) -> Option<(String, usize, Vec<u32>, i64)> {
    let lo0 = reads.iter().map(|(_, s)| *s).min()?;
    let hi0 = reads.iter().map(|(r, s)| s + r.len() as i64).max()?;
    if junction < lo0 || junction > hi0 {
        return None;
    }
    let width = (hi0 - lo0) as usize;
    let mut counts = vec![[0u32; 4]; width];
    for (r, st) in reads {
        for (i, b) in r.iter().enumerate() {
            let k = match b.to_ascii_uppercase() {
                b'A' => 0,
                b'C' => 1,
                b'G' => 2,
                b'T' => 3,
                _ => continue,
            };
            counts[(st - lo0) as usize + i][k] += 1;
        }
    }
    let depth: Vec<u32> = counts.iter().map(|c| c.iter().sum()).collect();
    let j = (junction - lo0) as usize;
    let mut lo = j;
    while lo > 0 && depth[lo - 1] >= floor {
        lo -= 1;
    }
    let mut hi = j;
    while hi < width && depth[hi] >= floor {
        hi += 1;
    }
    if lo == hi {
        return None;
    }
    let seq: String = counts[lo..hi]
        .iter()
        .map(|c| {
            let (k, n) = c
                .iter()
                .enumerate()
                .max_by_key(|(k, n)| (**n, std::cmp::Reverse(*k)))
                .unwrap_or((0, &0));
            if *n == 0 {
                'N'
            } else {
                b"ACGT"[k] as char
            }
        })
        .collect();
    Some((seq, j - lo, depth[lo..hi].to_vec(), lo0 + lo as i64))
}

/// The contig from a join's reads and their mates, and the fragments drawn under it.
///
/// The junction reads fix the frame (the join at 0); each mate is placed on the contig they
/// build, and placed mates extend it (two rounds, so a mate placed only on the extension also
/// counts). Fragments drawn: one per molecule, those whose junction read reaches furthest
/// across the join first, at most SHOW_READS.
#[allow(clippy::type_complexity)]
fn contig_with_mates(
    pile: &[(Vec<u8>, usize, Vec<u8>)],
    mates: &[Option<Vec<u8>>],
) -> Option<(String, usize, Vec<u32>, Vec<PileFrag>, usize, usize)> {
    let floor = if pile.len() > 1 { 2 } else { 1 };
    let mut placed: Vec<(Vec<u8>, i64)> = pile
        .iter()
        .map(|(r, j, _)| (r.clone(), -(*j as i64)))
        .collect();
    let mut mate_at: Vec<Option<(i64, Vec<u8>)>> = vec![None; pile.len()];
    let mut cur = consensus(&as_refs(&placed), 0, floor)?;
    for _ in 0..2 {
        let mut added = false;
        for (i, m) in mates.iter().enumerate() {
            if mate_at[i].is_some() {
                continue;
            }
            let Some(m) = m else { continue };
            if let Some((d, r)) = place_on(cur.0.as_bytes(), m) {
                let st = cur.3 + d; // frame position
                placed.push((r.clone(), st));
                mate_at[i] = Some((st, r));
                added = true;
            }
        }
        if !added {
            break;
        }
        cur = consensus(&as_refs(&placed), 0, floor)?;
    }
    let (seq, junction, depth, lo) = cur;
    // every kept molecule's span on the contig (its junction read and placed mate)
    let mut spans: BTreeMap<&[u8], (i64, i64)> = BTreeMap::new();
    for (i, (r, j, q)) in pile.iter().enumerate() {
        let a = -(*j as i64);
        let mut sp = (a, a + r.len() as i64);
        if let Some((st, mr)) = &mate_at[i] {
            sp = (sp.0.min(*st), sp.1.max(st + mr.len() as i64));
        }
        let e = spans.entry(q.as_slice()).or_insert(sp);
        *e = (e.0.min(sp.0), e.1.max(sp.1));
    }
    let molecules_kept = spans.len();
    let distinct_spans = spans.values().collect::<BTreeSet<_>>().len();
    // fragments
    let mut seen = BTreeSet::new();
    let mut frags: Vec<(usize, PileFrag)> = Vec::new();
    for (i, (r, j, q)) in pile.iter().enumerate() {
        if !seen.insert(q.clone()) {
            continue;
        }
        let span = (*j).min(r.len() - j);
        let mut ms = vec![PileMate {
            start: -(*j as i64) - lo,
            seq: String::from_utf8_lossy(r).into_owned(),
            junction: true,
        }];
        let mut unplaced_mate = None;
        let mate = match (&mates[i], &mate_at[i]) {
            (_, Some((st, mr))) => {
                ms.push(PileMate {
                    start: st - lo,
                    seq: String::from_utf8_lossy(mr).into_owned(),
                    junction: false,
                });
                "found"
            }
            (Some(m), None) => {
                unplaced_mate = Some(String::from_utf8_lossy(m).into_owned());
                "off_contig"
            }
            (None, None) => "missing",
        };
        ms.sort_by_key(|m| m.start);
        frags.push((
            span,
            PileFrag {
                name: String::from_utf8_lossy(q).into_owned(),
                mates: ms,
                mate,
                unplaced_mate,
            },
        ));
    }
    frags.sort_by(|a, b| {
        b.0.cmp(&a.0)
            .then(a.1.mates[0].start.cmp(&b.1.mates[0].start))
    });
    frags.truncate(SHOW_READS);
    let mut v: Vec<PileFrag> = frags.into_iter().map(|(_, p)| p).collect();
    v.sort_by_key(|f| f.mates[0].start);
    Some((seq, junction, depth, v, molecules_kept, distinct_spans))
}

/// The junction contig of one cluster, with its viral and (when placed) human spans.
#[allow(clippy::too_many_arguments)]
/// How many bases from the wall outward a contig's viral part follows the record: the end of the
/// best-scoring prefix (match +1, mismatch -4, N 0), so a lone error does not end it but a
/// stretch from elsewhere does.
fn anchored_extent(v: &[u8], rec_at: impl Fn(usize) -> u8) -> usize {
    let (mut sc, mut best, mut at) = (0i64, 0i64, 0usize);
    for (i, &b) in v.iter().enumerate() {
        let b = b.to_ascii_uppercase();
        let r = rec_at(i);
        sc += if b == b'N' || r == b'N' {
            0
        } else if b == r {
            1
        } else {
            -4
        };
        if sc > best {
            best = sc;
            at = i + 1;
        }
        if sc < best - 24 {
            break; // well past the end of the match
        }
    }
    at
}

/// The part of a contig's viral side past where it follows the type's record from the wall:
/// its length, and where it matches a viral genome, if anywhere.
#[derive(Debug, Clone, PartialEq, serde::Serialize)]
pub(crate) struct ContigRest {
    pub bases: usize,
    pub matches: Option<PartnerViral>,
    /// Where it places in the human genome ([`place_rests`]): chromosome and the human positions
    /// of its first and last base in contig order.
    pub human: Option<(String, u32, u32)>,
    /// Its bases, in contig order (for placing it).
    #[serde(skip)]
    pub seq: Vec<u8>,
}

/// Place each contig's rest ([`ContigRest`]) that matches no viral genome in the human genome
/// (the viral side's past its record, and for a join within the viral genome the other side's
/// past its viral match, filled here),
/// with the reference positions: a placement most of whose placed k-mers agree (and at least
/// two) gives its human span.
pub(crate) fn place_rests<'a>(
    rows: impl IntoIterator<Item = &'a mut JunctionRow>,
    reference_positions: Option<&std::path::Path>,
    k: usize,
    seeds: &ViralSeeds,
    pos: &Positions,
    types: &[String],
) -> Result<()> {
    let Some(path) = reference_positions else {
        return Ok(());
    };
    let mut rests: Vec<&mut ContigRest> = Vec::new();
    for r in rows {
        let Some(c) = r.contig.as_mut() else { continue };
        // a join within the viral genome: the other part past its viral match
        if let (Some(pv), "viral", None) = (&r.partner_viral, r.partner_class, &c.other_rest) {
            let after = r.partner_side == "+";
            let n = c.seq.len();
            // the other part, from the contig, matched again: it can run past one read's match
            let oseq = if c.viral_left {
                &c.seq.as_bytes()[c.junction..]
            } else {
                &c.seq.as_bytes()[..c.junction]
            };
            let m = viral_match(oseq, seeds, pos, types)
                .filter(|m| m.ty == pv.ty && m.bases_to_wall(after) <= VIRAL_NEAR_WALL_MAX);
            let piece = m.as_ref().map_or(pv.bases_to_wall(after) + pv.bases, |m| {
                m.bases_to_wall(after) + m.bases
            });
            c.other_match = m;
            let other = if c.viral_left {
                n - c.junction
            } else {
                c.junction
            };
            if other >= piece + k {
                let seq = if c.viral_left {
                    c.seq.as_bytes()[c.junction + piece..].to_vec()
                } else {
                    c.seq.as_bytes()[..c.junction - piece].to_vec()
                };
                c.other_rest = Some(ContigRest {
                    bases: seq.len(),
                    matches: None,
                    human: None,
                    seq,
                });
            }
        }
        for rest in [c.viral_rest.as_mut(), c.other_rest.as_mut()]
            .into_iter()
            .flatten()
        {
            if rest.matches.is_none() && rest.human.is_none() && rest.seq.len() >= k {
                rests.push(rest);
            }
        }
    }
    if rests.is_empty() {
        return Ok(());
    }
    let rp = crate::reference_positions::ReferencePositions::open(path, k as u8)?;
    let all: Vec<u64> = rests
        .iter()
        .flat_map(|r| crate::kmer::kmer_iter(&r.seq, k).map(|(km, _)| km))
        .collect();
    let hits = rp.lookup(&all)?;
    for r in rests.iter_mut() {
        // anchored at the rest's first base; "downstream": the genome runs on along the contig
        let Some(p) = place(&[(r.seq.clone(), true)], k, &hits) else {
            continue;
        };
        if p.agree < 2 || p.agree * 2 < p.placed {
            continue;
        }
        let n = r.seq.len() as i64 - 1;
        let first = p.pos as i64;
        let last = if p.downstream { first + n } else { first - n };
        if last < 1 {
            continue;
        }
        let chrom = rp.contig_name(p.chrom_id).unwrap_or("?").to_string();
        r.human = Some((chrom, first as u32, last as u32));
    }
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn make_contig(
    c: &Cluster,
    pos: &Positions,
    t: u16,
    wall: u32,
    after: bool,
    chrom: Option<&str>,
    hpos: Option<u32>,
    dir: Option<&'static str>,
    unmatched: usize,
    seeds: Option<&ViralSeeds>,
    types: &[String],
) -> Option<Contig> {
    let (t, wall, after) = (&t, &wall, &after);
    contig_with_mates(&c.pile, &c.mates).map(
        |(seq, junction, depth, frags, molecules_kept, distinct_spans)| {
            let n = seq.len() as i64;
            let jn = junction as i64;
            let len = pos.lengths[*t as usize].max(1) as i64;
            let wrap = |p: i64| ((p - 1).rem_euclid(len) + 1) as u32;
            let w = *wall as i64;
            // The viral part (left of the junction when the other DNA is after the wall), read
            // from the wall outward, follows the type's record only as far as it matches it: a
            // contig built with mates can carry, past that, another stretch of viral genome or
            // sequence that is no viral genome. The span covers the matching stretch; the rest
            // is described on its own.
            let rec = &pos.seqs[*t as usize];
            let vpart: Vec<u8> = if *after {
                seq.as_bytes()[..junction].iter().rev().copied().collect()
            } else {
                seq.as_bytes()[junction..].to_vec()
            };
            let step = if *after { -1 } else { 1 };
            let ext = if rec.is_empty() {
                vpart.len()
            } else {
                anchored_extent(&vpart, |i| rec_base(rec, w + step * i as i64))
            };
            let e = ext.max(1) as i64;
            let viral_span = if *after {
                (wrap(w - (e - 1)), wrap(w))
            } else {
                (wrap(w), wrap(w + (e - 1)))
            };
            let viral_rest = (ext < vpart.len()).then(|| {
                // the rest on the viral forward strand, in contig order
                let rest: Vec<u8> = if *after {
                    seq.as_bytes()[..junction - ext].to_vec()
                } else {
                    seq.as_bytes()[junction + ext..].to_vec()
                };
                ContigRest {
                    bases: rest.len(),
                    matches: seeds.and_then(|s| viral_match(&rest, s, pos, types)),
                    human: None,
                    seq: rest,
                }
            });
            let human_span = match (chrom, hpos, dir) {
                (Some(ch), Some(p), Some(d)) => {
                    let p = p as i64;
                    let step = if d == "+" { 1 } else { -1 };
                    let u = unmatched as i64;
                    // human bases: right of the junction (after) or left of it (before), from
                    // `p` (the first human base, `u` unmatched bases past the wall) outward
                    let (first, last) = if *after {
                        (p, p + step * (n - jn - 1 - u))
                    } else {
                        (p + step * (jn - 1 - u), p)
                    };
                    Some((ch.to_string(), first.max(1) as u32, last.max(1) as u32))
                }
                _ => None,
            };
            Contig {
                seq,
                junction,
                viral_left: *after,
                depth,
                viral_span,
                viral_rest,
                human_span,
                other_rest: None,
                other_match: None,
                frags,
                reads_kept: c.pile.len(),
                molecules_kept,
                distinct_spans,
            }
        },
    )
}

/// The row of the join (type, viral wall, side), with its contig built if the row has none yet
/// (rows past the evidence rows carry none). `None` if no such join.
pub(crate) fn row_with_contig(
    rows: &[JunctionRow],
    idx: &LoadedIndex,
    pos: &Positions,
    acc: &JunctionAcc,
    ty: &str,
    wall: u32,
    side: &str,
    seeds: &ViralSeeds,
) -> Option<JunctionRow> {
    let mut row = rows
        .iter()
        .find(|r| r.ty == ty && r.viral_wall == wall && r.partner_side == side)?
        .clone();
    if row.contig.is_none() {
        let t = idx.types.iter().position(|x| x == ty)? as u16;
        let after = side == "+";
        let c = acc.clusters.get(&(t, wall, after))?;
        row.contig = make_contig(
            c,
            pos,
            t,
            wall,
            after,
            row.human_chrom.as_deref(),
            row.human_pos,
            row.human_direction,
            row.unmatched_bases.as_ref().map_or(0, |s| s.len()),
            Some(seeds),
            &idx.types,
        );
    }
    Some(row)
}

/// One row of the junctions table.
#[derive(Debug, Clone, serde::Serialize)]
pub(crate) struct JunctionRow {
    #[serde(rename = "type")]
    pub ty: String,
    pub position_record: String,
    pub viral_wall: u32,
    /// `+`: the other DNA is after the wall; `-`: before it.
    pub partner_side: &'static str,
    pub molecules: usize,
    pub reads: u64,
    pub distinct_partners: usize,
    pub top_partner_molecules: usize,
    pub partner_class: &'static str,
    pub human_chrom: Option<String>,
    pub human_pos: Option<u32>,
    pub human_direction: Option<&'static str>,
    pub placed_kmers_agree: Option<usize>,
    pub placed_kmers: Option<usize>,
    pub partner_human_kmer_share: Option<f64>,
    /// The share of the partners' human k-mers that the placed locus spells ([`locus_share`]);
    /// the placement is the strongest vote cluster at or over [`LOCUS_MIN`]; when none is, the
    /// strongest stands unless it is under [`LOCUS_FLOOR`], or under [`LOCUS_MIN`] on fewer than
    /// [`LOCUS_FEW`] agreeing k-mers (then `human_unplaced`, with its share still reported).
    pub placed_locus_share: Option<f64>,
    pub partner_seq: String,
    /// Bases between the wall and the first partner k-mer found in the human genome (within
    /// `JUNCTION_INSERT_MAX`), from the longest partner; `human_pos` is the base after them. Bases
    /// inserted at the junction, or a variant or error next to it, leave these.
    pub unmatched_bases: Option<String>,
    /// Bases at the wall both sides spell (microhomology), on the viral forward strand: the viral
    /// side's by convention (they end at `viral_wall`), but the break can sit anywhere across them.
    pub shared_bases: Option<String>,
    /// A join that skips forward along its own genome: the depth over the skipped bases as a
    /// share of the depth at the joint ([`mark_fixed_gaps`]).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub gap_depth_ratio: Option<f64>,
    /// A turn back onto the other strand nearby: the join's reads as a share of the depth at the
    /// wall ([`mark_foldbacks`]).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub foldback_share: Option<f64>,
    /// Splice signals at the joint ([`splice_fit`]): the joint may sit this many bases over (within
    /// bases both sides share) so that the left part is followed by GT in its own genome and the
    /// right part preceded by AG: an intron removed from an RNA.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub splice_shift: Option<i64>,
    /// A piece of viral sequence between the wall and the other DNA ([`wall_viral`]), when the
    /// other side is not itself viral: the human measures start past it.
    pub wall_viral: Option<PartnerViral>,
    /// Where the other side matches a viral genome: a join within the virus (class `viral`), or
    /// the same genome carrying on past a variant next to the wall (class `viral_variant`).
    pub partner_viral: Option<PartnerViral>,
    /// The junction contig (filled for the report's top rows only).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub contig: Option<Contig>,
}

/// Place, classify and build the junctions table, most molecules first. Evidence is filled for
/// the first `evidence_rows` rows.
#[allow(clippy::too_many_arguments)]
pub(crate) fn junction_rows(
    idx: &LoadedIndex,
    pos: &Positions,
    acc: &JunctionAcc,
    records_n: u64,
    reference_positions: Option<&std::path::Path>,
    reference_kmers: Option<&std::path::Path>,
    reference: Option<&std::path::Path>,
    evidence_rows: usize,
) -> Result<Vec<JunctionRow>> {
    // the human reference, for the bases a placed join shares with it (microhomology)
    let mut fasta = reference
        .map(crate::build_fusion_index::IndexedFasta::open)
        .transpose()?;
    let clusters = &acc.clusters;
    info!(
        records = records_n,
        joined_reads = acc.joined_reads,
        clusters = clusters.len(),
        "viral joins found"
    );
    // Placement: one batched lookup over every cluster's partner k-mers.
    let rp = reference_positions
        .map(|p| crate::reference_positions::ReferencePositions::open(p, idx.k as u8))
        .transpose()?;
    let rk = reference_kmers
        .map(|p| crate::reference_kmers::ReferenceKmers::open(p, idx.k as u8))
        .transpose()?;
    let hits = match &rp {
        Some(rp) => {
            let all: Vec<u64> = clusters
                .values()
                .flat_map(|c| partner_kmers(&c.all, idx.k))
                .collect();
            rp.lookup(&all)?
        }
        None => HashMap::new(),
    };
    let seeds = ViralSeeds::new(pos);
    let mut keyed: Vec<(&Key, &Cluster)> = clusters.iter().collect();
    keyed.sort_by(|a, b| {
        b.1.molecules
            .len()
            .cmp(&a.1.molecules.len())
            .then(a.0.cmp(b.0))
    });
    let mut rows = Vec::with_capacity(keyed.len());
    for (i, ((t, wall, after), c)) in keyed.into_iter().enumerate() {
        // a piece of viral sequence between the wall and the other DNA: measure past it
        let wv = rk.as_ref().and_then(|_| {
            wall_viral(
                &idx.types[*t as usize],
                &c.longest,
                *after,
                idx.k,
                &seeds,
                pos,
                &idx.types,
            )
        });
        // the same genome carrying on past a variant: the other DNA starts past it. Any other
        // piece (the other strand, or a jump along the genome) is what the wall joins to: a join
        // within the viral genome, whatever lies past it (that is another join's wall)
        let tlen = pos.seqs[*t as usize].len();
        let (carry, jump) = match wv {
            Some(m) if is_viral_variant(&idx.types[*t as usize], *wall, *after, &m, tlen) => {
                (Some(m), None)
            }
            other => (None, other),
        };
        let piece = carry
            .as_ref()
            .map_or(0, |m| m.bases_to_wall(*after) + m.bases);
        let human_share = rk
            .as_ref()
            .map(|rk| partner_human_share(&c.all, idx.k, piece, |km| rk.contains(km)));
        let cands = if rp.is_some() {
            place_candidates(&c.all, idx.k, &hits, PLACE_CANDIDATES)
        } else {
            Vec::new()
        };
        // the placement: the strongest vote cluster whose locus spells most of the partners'
        // human sequence; failing that the strongest, unless it explains too little of it
        let mut locus = None;
        let pl = match (rp.as_ref(), fasta.as_mut(), rk.as_ref()) {
            (Some(rpp), Some(f), Some(rkk)) if !cands.is_empty() => {
                let span = c.all.iter().map(|(s, _)| s.len()).max().unwrap_or(0) + 50;
                let mut shares: Vec<Option<f64>> = Vec::with_capacity(cands.len());
                for p in &cands {
                    let name = rpp.contig_name(p.chrom_id).unwrap_or("?").to_string();
                    shares.push(if f.has(&name) {
                        let lo = (p.pos as usize).saturating_sub(span + 1);
                        let w = f
                            .fetch(&name, lo, p.pos as usize + span)
                            .unwrap_or_default();
                        locus_share(&c.all, idx.k, &w, |km| rkk.contains(km))
                    } else {
                        None
                    });
                }
                match shares
                    .iter()
                    .position(|s| s.is_some_and(|s| s >= LOCUS_MIN))
                {
                    Some(i) => {
                        locus = shares[i];
                        Some(cands[i])
                    }
                    None => {
                        locus = shares[0];
                        let p = cands[0];
                        let thin = p.agree < LOCUS_FEW && locus.is_some_and(|s| s < LOCUS_MIN);
                        let poor = locus.is_some_and(|s| s < LOCUS_FLOOR);
                        (!thin && !poor).then_some(p)
                    }
                }
            }
            _ => cands.first().copied(),
        };
        let class = classify(pl.is_some(), human_share, rp.is_some());
        // a partner that is viral sequence after all: its k-mers broke on an N, a variant or a
        // read end, so no read showed a whole viral k-mer there (a join within the viral genome)
        let mut pv_seq: &[u8] = &c.longest;
        let partner_viral = jump.or_else(|| {
            if class == "placed" {
                return None;
            }
            // several of the join's reads, not only the longest: a long read whose tail is
            // poor (errors, a run of one base) can fail the match its neighbours make
            let (m, s) = best_viral_match(&c.longest, &c.all, *after, &seeds, pos, &idx.types)?;
            pv_seq = s;
            Some(m)
        });
        let class = match &partner_viral {
            Some(pv)
                if is_viral_variant(
                    &idx.types[*t as usize],
                    *wall,
                    *after,
                    pv,
                    pos.seqs[*t as usize].len(),
                ) =>
            {
                "viral_variant"
            }
            Some(_) => "viral",
            None => class,
        };
        let unmatched = match &partner_viral {
            // a join within the viral genome: the bases between the wall and the viral match
            // (the human k-mer count means nothing there)
            Some(pv) if class == "viral" => pv.bases_to_wall(*after),
            _ => rk.as_ref().map_or(0, |rk| {
                cluster_unmatched(&c.all, idx.k, piece, |km| rk.contains(km))
            }),
        };
        let (chrom, hpos, dir, agree, placed) = match (&pl, &rp) {
            (Some(p), Some(rp)) => (
                Some(rp.contig_name(p.chrom_id).unwrap_or("?").to_string()),
                // the first human base: past the unmatched bases, away from the wall
                Some(shift_from_wall(p.pos, p.downstream, unmatched)),
                Some(if p.downstream { "+" } else { "-" }),
                Some(p.agree),
                Some(p.placed),
            ),
            _ => (None, None, None, None, None),
        };
        let share = human_share.and_then(|(h, n)| (n > 0).then(|| h as f64 / n as f64));
        let contig = if i < evidence_rows {
            make_contig(
                c,
                pos,
                *t,
                *wall,
                *after,
                chrom.as_deref(),
                hpos,
                dir,
                unmatched,
                Some(&seeds),
                &idx.types,
            )
        } else {
            None
        };
        // the bases between the wall and the viral match come from the read that gave the match
        let unmatched_src: &[u8] = if class == "viral" { pv_seq } else { &c.longest };
        let unmatched_bases = (unmatched > 0).then(|| wall_bases(unmatched_src, *after, unmatched));
        // bases at the wall both sides spell (none when unmatched bases sit between them)
        let rec = &pos.seqs[*t as usize];
        let shared = if unmatched > 0 {
            0
        } else if let Some(pv) = partner_viral.as_ref().filter(|_| class == "viral") {
            idx.types
                .iter()
                .position(|x| *x == pv.ty)
                .map_or(0, |pt| viral_shared(rec, *wall, *after, &pos.seqs[pt], pv))
        } else if let (true, Some(f), Some(ch), Some(hp), Some(d)) =
            (class == "placed", fasta.as_mut(), &chrom, hpos, dir)
        {
            human_shared(rec, *wall, *after, f, ch, hp, d == "+")
        } else {
            0
        };
        let shared_bases = (shared > 0).then(|| {
            let w = *wall as i64;
            let r: Vec<u8> = if *after {
                (w - shared as i64 + 1..=w)
                    .map(|p| rec_base(rec, p))
                    .collect()
            } else {
                (w..w + shared as i64).map(|p| rec_base(rec, p)).collect()
            };
            String::from_utf8_lossy(&r).into_owned()
        });
        rows.push(JunctionRow {
            ty: idx.types[*t as usize].clone(),
            position_record: pos.records[*t as usize].clone(),
            viral_wall: *wall,
            partner_side: if *after { "+" } else { "-" },
            molecules: c.molecules.len(),
            reads: c.reads,
            distinct_partners: c.partners.len(),
            top_partner_molecules: c.partners.values().map(|s| s.len()).max().unwrap_or(0),
            partner_class: class,
            human_chrom: chrom,
            human_pos: hpos,
            human_direction: dir,
            placed_kmers_agree: agree,
            placed_kmers: placed,
            partner_human_kmer_share: share,
            placed_locus_share: locus,
            partner_seq: String::from_utf8_lossy(&c.longest).into_owned(),
            unmatched_bases,
            shared_bases,
            gap_depth_ratio: None,
            foldback_share: None,
            splice_shift: None,
            wall_viral: carry.filter(|_| partner_viral.is_none()),
            partner_viral,
            contig,
        });
    }
    // splice signals: a join within the virus with them is an intron spliced out of an RNA
    // (viral_splice); a placed join keeps its class and carries the shift
    let seq_of = |ty: &str| {
        idx.types
            .iter()
            .position(|x| x == ty)
            .map(|t| pos.seqs[t].clone())
    };
    for r in rows.iter_mut() {
        let Some(t) = idx.types.iter().position(|x| *x == r.ty) else {
            continue;
        };
        if !matches!(r.partner_class, "viral" | "placed") {
            continue;
        }
        r.splice_shift = row_splice(r, &pos.seqs[t], seq_of, fasta.as_mut());
        if r.splice_shift.is_some() && r.partner_class == "viral" {
            r.partner_class = "viral_splice";
        }
    }
    Ok(rows)
}

/// A viral match for the TSV: `type:start-end:strand:bases/mismatches`, or `-`.
fn pv_txt(v: &Option<PartnerViral>) -> String {
    v.as_ref().map_or("-".to_string(), |v| {
        format!(
            "{}:{}-{}:{}:{}/{}",
            v.ty,
            v.start,
            v.end,
            if v.same_strand { "same" } else { "opposite" },
            v.bases,
            v.mismatches
        )
    })
}

/// A skipped stretch counts as missing from the sample's genome when its depth is below this
/// share of the depth at the joint.
pub(crate) const FIXED_GAP_RATIO: f64 = 0.1;

/// Joins within the viral genome that skip forward along their own genome (same type and
/// strand, more than [`VARIANT_GAP_MAX`] bases, less than half the genome): record the median
/// depth over the skipped bases as a share of the lower depth at the two sides of the joint, and
/// reclass the join `viral_variant` when that share is under [`FIXED_GAP_RATIO`]: nearly every
/// copy lacks those bases, so they are a difference of this sample's genome from the record (a
/// deletion), not a rearrangement among its copies. `depth(type)` gives the per-base depth.
pub(crate) fn mark_fixed_gaps(rows: &mut [JunctionRow], depth: impl Fn(&str) -> Option<Vec<u64>>) {
    for r in rows.iter_mut().filter(|r| r.partner_class == "viral") {
        let Some(pv) = &r.partner_viral else { continue };
        if pv.ty != r.ty || !pv.same_strand {
            continue;
        }
        let Some(d) = depth(&r.ty) else { continue };
        let len = d.len() as i64;
        if len == 0 {
            continue;
        }
        let w = r.viral_wall as i64;
        // the last base before the gap and the first after it, along the genome (1-based)
        let (a, b) = if r.partner_side == "+" {
            (w, pv.start as i64)
        } else {
            (pv.end as i64, w)
        };
        let gap = (b - a - 1).rem_euclid(len);
        if gap <= VARIANT_GAP_MAX as i64 || gap >= len / 2 {
            continue;
        }
        let at = |p: i64| d[(p - 1).rem_euclid(len) as usize];
        let mut inner: Vec<u64> = (1..=gap).map(|i| at(a + i)).collect();
        inner.sort_unstable();
        let joint = at(a).min(at(b));
        if joint == 0 {
            continue;
        }
        let ratio = inner[inner.len() / 2] as f64 / joint as f64;
        r.gap_depth_ratio = Some(ratio);
        if ratio < FIXED_GAP_RATIO {
            r.partner_class = "viral_variant";
        }
    }
}

/// How far a joint may slide (within bases both sides share) to meet splice signals.
pub(crate) const SPLICE_SLIDE: i64 = 3;

/// Splice signals at a joint: the shift `s` (|s| <= [`SPLICE_SLIDE`], sliding only through bases
/// both sides share, so the joined sequence is unchanged) at which the left part's own genome
/// continues with GT and the right part's own genome has AG just before it: the ends of an intron
/// spliced out of an RNA. `left(i)`: the left part's genome at offset i from its last base
/// (i > 0 past it, in the molecule's reading direction); `right(i)`: the right part's genome at
/// offset i from its first base (i < 0 before it).
pub(crate) fn splice_fit(
    left: impl Fn(i64) -> Option<u8>,
    right: impl Fn(i64) -> Option<u8>,
) -> Option<i64> {
    (-SPLICE_SLIDE..=SPLICE_SLIDE).find(|&s| {
        let slid = if s > 0 { 1..=s } else { s + 1..=0 }
            .all(|i| left(i).is_some() && left(i) == right(i - 1));
        slid && left(s + 1) == Some(b'G')
            && left(s + 2) == Some(b'T')
            && right(s - 2) == Some(b'A')
            && right(s - 1) == Some(b'G')
    })
}

fn comp_base(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        x => x,
    }
}

/// [`splice_fit`] for one row: a join within the viral genome on the same strand of its own
/// type, or a placed join (its human DNA read along the molecule from the reference), with no
/// unmatched bases between the two sides.
fn row_splice(
    r: &JunctionRow,
    rec: &[u8],
    seq_of: impl Fn(&str) -> Option<Vec<u8>>,
    fasta: Option<&mut crate::build_fusion_index::IndexedFasta>,
) -> Option<i64> {
    if r.unmatched_bases.is_some() || rec.is_empty() {
        return None;
    }
    let w = r.viral_wall as i64;
    let after = r.partner_side == "+";
    let viral = |i: i64| Some(rec_base(rec, w + i));
    if let Some(pv) = &r.partner_viral {
        if pv.ty != r.ty || !pv.same_strand || pv.bases_to_wall(after) > 0 {
            return None;
        }
        let prec = seq_of(&pv.ty)?;
        if prec.is_empty() {
            return None;
        }
        return if after {
            let b = pv.start as i64;
            splice_fit(viral, |i| Some(rec_base(&prec, b + i)))
        } else {
            let a = pv.end as i64;
            splice_fit(|i| Some(rec_base(&prec, a + i)), viral)
        };
    }
    let (Some(ch), Some(hp), Some(dir), Some(f)) = (
        r.human_chrom.as_deref(),
        r.human_pos,
        r.human_direction,
        fasta,
    ) else {
        return None;
    };
    let span = (SPLICE_SLIDE + 3) as usize;
    let hp = hp as usize;
    if hp <= span {
        return None;
    }
    // 1-based hp-span ..= hp+span
    let win = f.fetch(ch, hp - 1 - span, hp - 1 + span).ok()?;
    let h = |p: i64| -> Option<u8> {
        let o = p - (hp - span) as i64;
        win.get(usize::try_from(o).ok()?)
            .map(|b| b.to_ascii_uppercase())
    };
    let hp = hp as i64;
    let up = dir == "+";
    // the human part along the molecule: after the wall it runs away from it in `dir`; before the
    // wall the molecule reaches it moving against `dir`
    if after {
        splice_fit(viral, |i| {
            if up {
                h(hp + i)
            } else {
                h(hp - i).map(comp_base)
            }
        })
    } else {
        splice_fit(
            |i| {
                if up {
                    h(hp - i).map(comp_base)
                } else {
                    h(hp + i)
                }
            },
            viral,
        )
    }
}

/// How near its own wall (bases, either way along the genome) a turn onto the other strand lands
/// to count as a fold-back.
pub(crate) const FOLDBACK_MAX: i64 = 500;
/// The share of the depth at the wall below which such a turn is reclassed `viral_foldback`.
pub(crate) const FOLDBACK_SHARE: f64 = 0.05;

/// Joins within the viral genome that turn onto the other strand of their own genome within
/// [`FOLDBACK_MAX`] bases of the wall: record their reads as a share of the depth at the wall,
/// and reclass them `viral_foldback` under [`FOLDBACK_SHARE`]. A molecule folding back on itself
/// (a hairpin) is made during library preparation from single-stranded ends, and gives exactly
/// this: the same sequence read forward then back, in a small share of the molecules there. An
/// inversion carried by the sample's genome is not distinguished by sequence, only by its share.
pub(crate) fn mark_foldbacks(rows: &mut [JunctionRow], depth: impl Fn(&str) -> Option<Vec<u64>>) {
    for r in rows.iter_mut().filter(|r| r.partner_class == "viral") {
        let Some(pv) = &r.partner_viral else { continue };
        if pv.ty != r.ty || pv.same_strand {
            continue;
        }
        let Some(d) = depth(&r.ty) else { continue };
        let len = d.len() as i64;
        if len == 0 {
            continue;
        }
        let w = r.viral_wall as i64;
        // the other side's base nearest the wall, either way round the circle
        let near = if r.partner_side == "+" {
            pv.start
        } else {
            pv.end
        } as i64;
        let dist = (near - w).rem_euclid(len);
        if dist.min(len - dist) > FOLDBACK_MAX {
            continue;
        }
        let at = d[(w - 1).rem_euclid(len) as usize];
        if at == 0 {
            continue;
        }
        let share = r.reads as f64 / at as f64;
        r.foldback_share = Some(share);
        if share < FOLDBACK_SHARE {
            r.partner_class = "viral_foldback";
        }
    }
}

/// Write the junctions TSV.
pub(crate) fn write_junctions_table(
    rows: &[JunctionRow],
    records_n: u64,
    joined_reads: u64,
    adapter_trimmed: u64,
    sample_id: &str,
    s: &JunctionSettings,
    out: &std::path::Path,
) -> Result<()> {
    let mut w = crate::out_file::OutFile::create(out)?;
    writeln!(
        w,
        "# kintsugi experimental viral-junctions v{}: {RESEARCH_NOTICE} Candidates only: no join is \
         called.",
        env!("CARGO_PKG_VERSION")
    )?;
    writeln!(
        w,
        "# sample={sample_id} records={records_n} joined_reads={joined_reads} \
         adapter_trimmed_reads={adapter_trimmed} min_kmer_block={} \
         min_foreign={} partner_prefix={}",
        s.block, s.min_foreign, s.partner_prefix
    )?;
    writeln!(
        w,
        "sample_id\ttype\tposition_record\tviral_wall\tpartner_side\tmolecules\treads\t\
         distinct_partners\ttop_partner_molecules\tpartner_class\thuman_chrom\thuman_pos\t\
         human_direction\tplaced_kmers_agree\tplaced_kmers\tpartner_human_kmer_share\tpartner_seq\t\
         unmatched_bases\tpartner_viral\tshared_bases\twall_viral\tsplice_motif\tplaced_locus_share"
    )?;
    let na = |o: Option<String>| o.unwrap_or_else(|| "NA".into());
    for r in rows {
        writeln!(
            w,
            "{sample_id}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            r.ty,
            r.position_record,
            r.viral_wall,
            r.partner_side,
            r.molecules,
            r.reads,
            r.distinct_partners,
            r.top_partner_molecules,
            r.partner_class,
            na(r.human_chrom.clone()),
            na(r.human_pos.map(|v| v.to_string())),
            na(r.human_direction.map(|v| v.to_string())),
            na(r.placed_kmers_agree.map(|v| v.to_string())),
            na(r.placed_kmers.map(|v| v.to_string())),
            na(r.partner_human_kmer_share.map(|v| format!("{v:.3}"))),
            r.partner_seq,
            r.unmatched_bases.as_deref().unwrap_or("-"),
            pv_txt(&r.partner_viral),
            r.shared_bases.as_deref().unwrap_or("-"),
            pv_txt(&r.wall_viral),
            r.splice_shift
                .map_or("-".to_string(), |sh| format!("GT-AG:{sh:+}")),
            na(r.placed_locus_share.map(|v| format!("{v:.3}"))),
        )?;
    }
    w.commit()?;
    Ok(())
}

/// Place, classify and write the junctions TSV.
#[allow(clippy::too_many_arguments)]
pub(crate) fn write_junctions(
    idx: &LoadedIndex,
    pos: &Positions,
    acc: &JunctionAcc,
    records_n: u64,
    sample_id: &str,
    s: &JunctionSettings,
    reference_positions: Option<&std::path::Path>,
    reference_kmers: Option<&std::path::Path>,
    reference: Option<&std::path::Path>,
    out: &std::path::Path,
) -> Result<()> {
    let rows = junction_rows(
        idx,
        pos,
        acc,
        records_n,
        reference_positions,
        reference_kmers,
        reference,
        0,
    )?;
    write_junctions_table(
        &rows,
        records_n,
        acc.joined_reads,
        acc.adapter_trimmed,
        sample_id,
        s,
        out,
    )
}

impl JunctionAcc {
    pub(crate) fn joined_reads(&self) -> u64 {
        self.joined_reads
    }

    pub(crate) fn adapter_trimmed(&self) -> u64 {
        self.adapter_trimmed
    }
}

/// Run `kintsugi experimental viral-junctions`.
pub fn run_viral_junctions(args: &ViralJunctionsArgs) -> Result<()> {
    tracing::warn!("kintsugi experimental viral-junctions: {RESEARCH_NOTICE}");
    let idx = load_index(&args.index)?;
    let pos = load_positions(&idx, &args.viral_fasta, args.type_map.as_deref())?;
    let s = JunctionSettings {
        block: args.min_kmer_block,
        min_foreign: args.min_foreign,
        partner_prefix: args.partner_prefix,
    };
    let mut acc = JunctionAcc::default();
    let totals = super::scan_bam(&args.bam, args.reference.as_deref(), |q, sq, _| {
        acc.observe(&idx, &pos, &s, q, sq)
    })?;
    write_junctions(
        &idx,
        &pos,
        &acc,
        totals.records,
        &args.sample_id,
        &s,
        args.reference_positions.as_deref(),
        args.reference_kmers.as_deref(),
        args.reference.as_deref(),
        &args.output,
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A fixed pseudo-random sequence (no `rand` dependency in tests).
    fn seq(n: usize, seed: u64) -> Vec<u8> {
        let mut x = seed;
        (0..n)
            .map(|_| {
                x = x
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                b"ACGT"[(x >> 33) as usize % 4]
            })
            .collect()
    }

    const K: usize = 11;

    fn setup() -> (LoadedIndex, Positions, Vec<u8>, Vec<u8>) {
        let v = seq(160, 7);
        let mut h = seq(80, 99);
        // No accidental microhomology at the walls the tests build (h then v[40..], v[..100]
        // then h): a shared base there would rightly move the wall onto the viral side.
        let other = |b: u8| if b == b'A' { b'C' } else { b'A' };
        if h[39] == v[39] {
            h[39] = other(v[39]);
        }
        if h[0] == v[100] {
            h[0] = other(v[100]);
        }
        let rec = super::super::Record {
            name: "V1_Ref".into(),
            seq: v.clone(),
        };
        let built = super::super::build(std::slice::from_ref(&rec), K, true, None, |_| false);
        let kmers: HashMap<u64, Vec<u16>> =
            built.entries.keys().map(|km| (*km, vec![0u16])).collect();
        // the test needs the human stretch to share no k-mer with the virus
        assert!(crate::kmer::kmer_iter(&h, K).all(|(km, _)| !kmers.contains_key(&km)));
        let idx = LoadedIndex {
            k: K,
            types: vec!["V1".into()],
            kmers,
            unique_per_type: vec![0],
            records: Vec::new(),
            record_type: Vec::new(),
            kmer_records: HashMap::new(),
            record_unique: Vec::new(),
        };
        let pos = positions(&idx, &[rec], None);
        (idx, pos, v, h)
    }

    fn cat(a: &[u8], b: &[u8]) -> Vec<u8> {
        [a, b].concat()
    }

    #[test]
    fn a_join_after_the_wall_is_found_in_either_read_orientation() {
        let (idx, pos, v, h) = setup();
        let read = cat(&v[40..100], &h[..40]);
        let want = vec![Join {
            ty: 0,
            wall: 100,
            after: true,
            partner: h[..40].to_vec(),
            read: read.clone(),
            junction_at: 60,
        }];
        assert_eq!(read_joins(&idx, &pos, &read, 5, 30), want);
        assert_eq!(read_joins(&idx, &pos, &revcomp(&read), 5, 30), want);
    }

    #[test]
    fn a_join_before_the_wall_is_found_in_either_read_orientation() {
        let (idx, pos, v, h) = setup();
        let read = cat(&h[..40], &v[40..100]);
        let want = vec![Join {
            ty: 0,
            wall: 41,
            after: false,
            partner: h[..40].to_vec(),
            read: read.clone(),
            junction_at: 40,
        }];
        assert_eq!(read_joins(&idx, &pos, &read, 5, 30), want);
        assert_eq!(read_joins(&idx, &pos, &revcomp(&read), 5, 30), want);
        assert_eq!(want[0].prefix(20), Some(&h[20..40]), "nearest the wall");
    }

    fn genome_hits(g: &[u8]) -> HashMap<u64, crate::reference_positions::Hit> {
        crate::kmer::kmer_iter_stranded(g, K)
            .map(|(km, pos, fwd)| {
                (
                    km,
                    crate::reference_positions::Hit {
                        chrom_id: 0,
                        pos: pos as u32,
                        fwd,
                    },
                )
            })
            .collect()
    }

    #[test]
    fn a_partner_places_its_junction_base_and_direction_in_either_orientation() {
        let g = seq(400, 31);
        let hits = genome_hits(&g);
        let part = g[200..240].to_vec(); // genome bases 201..240 (1-based)
        let at = |p: Vec<u8>, after: bool| place(&[(p, after)], K, &hits).unwrap();
        // after the wall, genome-forward: junction base 201, human runs upward
        let p = at(part.clone(), true);
        assert_eq!((p.pos, p.downstream), (201, true));
        // after the wall, genome-reverse: the junction base is genome 240, human runs downward
        let p = at(revcomp(&part), true);
        assert_eq!((p.pos, p.downstream), (240, false));
        // before the wall, genome-forward: junction base is the last, 240, human runs downward
        let p = at(part.clone(), false);
        assert_eq!((p.pos, p.downstream), (240, false));
        // before the wall, genome-reverse: junction base genome 201, human runs upward
        let p = at(revcomp(&part), false);
        assert_eq!((p.pos, p.downstream), (201, true));
        assert_eq!(p.agree, p.placed, "every k-mer agrees");
        // nothing placed: no placement
        assert_eq!(place(&[(seq(40, 5), true)], K, &HashMap::new()), None);
    }

    #[test]
    fn a_viral_continuation_hidden_by_an_error_and_an_n_is_not_a_join() {
        let (idx, pos, v, h) = setup();
        // viral read: a mismatch right after base 99, then an N 10 bases on, then viral again:
        // no complete viral k-mer survives on the far side, but it is viral sequence.
        let mut read = v[40..150].to_vec();
        let m = 60; // read offset of viral base 101
        read[m] = if read[m] == b'A' { b'C' } else { b'A' };
        read[m + 10] = b'N';
        read[m + 32] = b'N';
        assert!(read_joins(&idx, &pos, &read, 5, 30).is_empty());
        // a real join whose partner has an N far from the wall is still found
        let mut hn = h[..40].to_vec();
        hn[35] = b'N';
        let j = read_joins(&idx, &pos, &cat(&v[40..100], &hn), 5, 30);
        assert_eq!(j.len(), 1);
        assert_eq!((j[0].wall, j[0].after), (100, true));
        // and one with an N inside the 30 bases next to the wall is not
        let mut hn = h[..40].to_vec();
        hn[10] = b'N';
        assert!(read_joins(&idx, &pos, &cat(&v[40..100], &hn), 5, 30).is_empty());
    }

    #[test]
    fn a_mostly_non_human_partner_is_not_human_even_when_a_few_kmers_place() {
        // the vector case: 14 of 3,279 partner k-mers are human, and they place
        assert_eq!(classify(true, Some((4, 3279)), true), "not_human");
        assert_eq!(classify(true, Some((26, 26)), true), "placed");
        assert_eq!(classify(false, Some((26, 26)), true), "human_unplaced");
        assert_eq!(classify(false, Some((0, 0)), true), "too_short");
        assert_eq!(classify(true, None, true), "placed");
        assert_eq!(classify(false, None, true), "unplaced");
        assert_eq!(classify(false, None, false), "NA");
    }

    #[test]
    fn a_viral_piece_at_the_wall_is_left_out_of_the_human_measures() {
        let k = 11;
        let human = seq(60, 99);
        let set: std::collections::HashSet<u64> = crate::kmer::kmer_iter(&human, k)
            .map(|(km, _)| km)
            .collect();
        let is_h = |km: u64| set.contains(&km);
        let piece = seq(20, 3); // a 20-base viral piece next to the wall
                                // a long partner (human, then the piece, before the wall) and two short ones whose
                                // human part is too short for a k-mer
        let long = (cat(&human[..50], &piece), false);
        let short = (cat(&human[..8], &piece), false);
        let parts = [long.clone(), short.clone(), short.clone()];
        // without the piece: every short partner's k-mers count, and they vote 0
        let (h, n) = partner_human_share(&parts, k, 0, is_h);
        assert!(h * 2 < n);
        assert_eq!(cluster_unmatched(&parts, k, 0, is_h), 0);
        // with it: measured past the piece, the short partners have nothing to say
        assert_eq!(partner_human_share(&parts, k, 20, is_h), (40, 40));
        assert_eq!(cluster_unmatched(&parts, k, 20, is_h), 20);
    }

    #[test]
    fn a_few_inserted_bases_at_the_wall_do_not_make_a_human_partner_not_human() {
        let k = 11;
        let human = seq(40, 99);
        let set: std::collections::HashSet<u64> = crate::kmer::kmer_iter(&human, k)
            .map(|(km, _)| km)
            .collect();
        let is_h = |km: u64| set.contains(&km);
        // 7 bases that are neither viral nor human, then 31 human bases: 7 of the 28 k-mers
        // overlap the insert, and the measure starts at the first human one
        let insert = b"GGGGGGG".to_vec();
        let after = cat(&insert, &human[..31]);
        assert_eq!(
            partner_human_share(&[(after.clone(), true)], k, 0, is_h),
            (21, 21)
        );
        // the same partner before the wall: the insert is at its end
        let before = cat(&human[..31], &insert);
        assert_eq!(
            partner_human_share(&[(before, false)], k, 0, is_h),
            (21, 21)
        );
        // the old measure on the same partner was 21 of 28; with a 20-base insert the measure
        // is whole, since the partner does not turn human within JUNCTION_INSERT_MAX k-mers
        let long = cat(&[b'G'; 20], &human[..31]);
        let (h, n) = partner_human_share(&[(long, true)], k, 0, is_h);
        assert_eq!((h, n), (21, 41));
        assert_eq!(classify(true, Some((h, n)), true), "placed");
        // a vector-like partner with no human k-mer near the wall stays not_human
        let vector = cat(&seq(40, 5), &human[..12]);
        let (h, n) = partner_human_share(&[(vector, true)], k, 0, is_h);
        assert_eq!((h, n), (2, 42));
        assert_eq!(classify(true, Some((h, n)), true), "not_human");
    }

    #[test]
    fn the_human_position_starts_after_the_bases_inserted_at_the_wall() {
        let k = 11;
        let human = seq(40, 99);
        let set: std::collections::HashSet<u64> = crate::kmer::kmer_iter(&human, k)
            .map(|(km, _)| km)
            .collect();
        let is_h = |km: u64| set.contains(&km);
        let ins = b"GGGGGGG".to_vec();
        let after = cat(&ins, &human[..31]);
        let before = cat(&human[..31], &ins);
        assert_eq!(cluster_unmatched(&[(after.clone(), true)], k, 0, is_h), 7);
        assert_eq!(cluster_unmatched(&[(before.clone(), false)], k, 0, is_h), 7);
        assert_eq!(wall_bases(&after, true, 7), "GGGGGGG");
        assert_eq!(wall_bases(&before, false, 7), "GGGGGGG");
        // the most common count wins: one read with an error two bases from the wall does not
        // move a join whose other reads start human at the wall
        let mut err = human[..31].to_vec();
        err[1] = if err[1] == b'A' { b'C' } else { b'A' };
        let clean = (human[..31].to_vec(), true);
        let parts = [clean.clone(), clean, (err, true)];
        assert_eq!(cluster_unmatched(&parts, k, 0, is_h), 0);
        // a partner with no human k-mer near the wall keeps its position
        assert_eq!(
            cluster_unmatched(&[(cat(&[b'G'; 20], &human[..31]), true)], k, 0, is_h),
            0
        );
        // moved away from the wall along the human direction
        assert_eq!(shift_from_wall(85_381_189, false, 7), 85_381_182);
        assert_eq!(shift_from_wall(1_000, true, 7), 1_007);
        assert_eq!(shift_from_wall(3, false, 7), 1);
    }

    #[test]
    fn the_contig_spans_both_sides_of_the_join_with_viral_coordinates() {
        let (idx, pos, v, h) = setup();
        let s = JunctionSettings {
            block: 5,
            min_foreign: 30,
            partner_prefix: 20,
        };
        let mut acc = JunctionAcc::default();
        // two molecules joined after viral base 100 (one read reverse), one before base 41
        acc.observe(&idx, &pos, &s, b"m1", &cat(&v[40..100], &h[..40]));
        acc.observe(&idx, &pos, &s, b"m2", &revcomp(&cat(&v[50..100], &h[..40])));
        acc.observe(&idx, &pos, &s, b"m3", &cat(&h[..40], &v[40..100]));
        let rows = junction_rows(&idx, &pos, &acc, 3, None, None, None, 2).unwrap();
        assert_eq!(rows.len(), 2);
        let up = |b: &[u8]| String::from_utf8(b.to_vec()).unwrap();
        // the + join at 100: two reads; the contig keeps where both cover it (viral 51..100)
        let c = rows[0].contig.as_ref().unwrap();
        assert_eq!((rows[0].viral_wall, rows[0].partner_side), (100, "+"));
        assert_eq!(c.seq, up(&cat(&v[50..100], &h[..40])));
        assert_eq!(
            (c.junction, c.viral_left, c.viral_span),
            (50, true, (51, 100))
        );
        assert_eq!(c.frags.len(), 2, "one fragment per molecule");
        assert!(
            c.frags.iter().all(|f| f.mate == "missing"),
            "no mate records given"
        );
        assert!(c.depth.iter().all(|&d| d == 2));
        assert_eq!(c.human_span, None, "not placed without a positions file");
        // the - join at 41: one read, so the contig is that read
        let c = rows[1].contig.as_ref().unwrap();
        assert_eq!((rows[1].viral_wall, rows[1].partner_side), (41, "-"));
        assert_eq!(c.seq, up(&cat(&h[..40], &v[40..100])));
        assert_eq!(
            (c.junction, c.viral_left, c.viral_span),
            (40, false, (41, 100))
        );
        // without evidence rows no contig is built
        let bare = junction_rows(&idx, &pos, &acc, 3, None, None, None, 0).unwrap();
        assert!(bare.iter().all(|r| r.contig.is_none()));
    }

    #[test]
    fn the_contig_takes_the_majority_base_and_stops_where_coverage_ends() {
        // the join at frame 0; q3 starts one base earlier and runs two later
        let reads: Vec<(&[u8], i64)> = vec![
            (b"AAACCCGGG", -3),
            (b"AAACCCGTG", -3),
            (b"TAAACCCGGGTT", -4),
        ];
        let (seq, junction, depth, lo) = consensus(&reads, 0, 2).unwrap();
        // the columns only q3 covers have one read
        assert_eq!(seq, "AAACCCGGG", "majority G over one T at the 8th base");
        assert_eq!((junction, lo), (3, -3));
        assert_eq!(depth, vec![3; 9]);
    }

    #[test]
    fn a_mate_next_to_its_read_is_placed_and_extends_the_contig() {
        let (idx, pos, v, h) = setup();
        let s = JunctionSettings {
            block: 5,
            min_foreign: 30,
            partner_prefix: 20,
        };
        let up = |b: &[u8]| String::from_utf8(b.to_vec()).unwrap();
        let h = cat(&h, &seq(200, 123)); // longer human DNA
        let read = cat(&v[40..100], &h[..40]);
        // the mate, as sequenced: the other strand, further into the human DNA
        let mate = revcomp(&h[10..70]);
        for mate_first in [false, true] {
            let mut acc = JunctionAcc::default();
            if mate_first {
                acc.observe(&idx, &pos, &s, b"m1", &mate);
                acc.observe(&idx, &pos, &s, b"m1", &read);
            } else {
                acc.observe(&idx, &pos, &s, b"m1", &read);
                acc.observe(&idx, &pos, &s, b"m1", &mate);
            }
            // another pair's record does not count as this read's mate
            acc.observe(&idx, &pos, &s, b"m2", &h[100..160]);
            let rows = junction_rows(&idx, &pos, &acc, 3, None, None, None, 1).unwrap();
            let c = rows[0].contig.as_ref().unwrap();
            assert_eq!(
                c.seq,
                up(&cat(&v[40..100], &h[..70])),
                "extended by the mate"
            );
            let f = &c.frags[0];
            assert_eq!((f.name.as_str(), f.mate), ("m1", "found"));
            let starts: Vec<(i64, bool)> = f.mates.iter().map(|m| (m.start, m.junction)).collect();
            assert_eq!(starts, vec![(0, true), (70, false)]);
            assert_eq!(f.mates[1].seq, up(&h[10..70]), "on the contig's strand");
            assert_eq!((c.molecules_kept, c.distinct_spans), (1, 1));
        }
        // a mate sharing nothing with the contig is found but not placed
        let mut acc = JunctionAcc::default();
        acc.observe(&idx, &pos, &s, b"m1", &read);
        acc.observe(&idx, &pos, &s, b"m1", &h[200..260]);
        let rows = junction_rows(&idx, &pos, &acc, 2, None, None, None, 1).unwrap();
        let c = rows[0].contig.as_ref().unwrap();
        assert_eq!((c.frags[0].mate, c.frags[0].mates.len()), ("off_contig", 1));
        assert_eq!(
            c.frags[0].unplaced_mate.as_deref(),
            Some(up(&h[200..260]).as_str())
        );
    }

    #[test]
    fn adapter_read_through_is_cut_before_joins_are_looked_for() {
        assert_eq!(trim_adapter(b"ACGTAGATCGGAAGAGCACAC"), Some(&b"ACGT"[..]));
        assert_eq!(trim_adapter(b"GTGTGCTCTTCCGATCTTTGCA"), Some(&b"TTGCA"[..]));
        assert_eq!(
            trim_adapter(b"acgtagatcggaagagc"),
            Some(&b"acgt"[..]),
            "case-insensitive"
        );
        assert_eq!(trim_adapter(b"ACGTACGTACGT"), None);
        // one mismatch in the adapter's first bases (a sequencing error) still cuts
        assert_eq!(
            trim_adapter(b"ACGTAGATAGGAAGAGCGTCGTGTAGGG"),
            Some(&b"ACGT"[..])
        );
        assert_eq!(
            trim_adapter(b"CCCTACACGACGCTCTTCCAATCTTTGCA"),
            Some(&b"TTGCA"[..])
        );
        // a deletion past the adapter's first 20 bases still cuts
        assert_eq!(
            trim_adapter(b"TTGCAGATCGGAAGAGCACACGCTGAACTCCAGTCAC"),
            Some(&b"TTGC"[..])
        );
        // two mismatches in 12 bases at the read's end are not adapter
        assert_eq!(trim_adapter(b"ACGTACGTAGATAGGAAGTG"), None);
        let (idx, pos, v, h) = setup();
        let s = JunctionSettings {
            block: 5,
            min_foreign: 30,
            partner_prefix: 20,
        };
        // viral sequence running into adapter: no join, one trimmed read
        let adapter = b"AGATCGGAAGAGCACACGTCTGAACTCCAGTCACATCACGATCTCGTATGC";
        let mut acc = JunctionAcc::default();
        acc.observe(&idx, &pos, &s, b"m1", &cat(&v[40..100], adapter));
        assert!(acc.clusters.is_empty());
        assert_eq!(acc.adapter_trimmed(), 1);
        // a real join followed by adapter still counts, with the partner cut at the adapter
        acc.observe(
            &idx,
            &pos,
            &s,
            b"m2",
            &cat(&cat(&v[40..100], &h[..40]), adapter),
        );
        assert_eq!(acc.clusters.len(), 1);
        let c = acc.clusters.values().next().unwrap();
        assert_eq!(c.longest, h[..40].to_vec());
    }

    #[test]
    fn viral_reads_short_tails_and_viral_deletions_are_not_joins() {
        let (idx, pos, v, h) = setup();
        // all viral, including across the circular start/end join
        assert!(read_joins(&idx, &pos, &v[10..110], 5, 30).is_empty());
        let wrap = cat(&v[130..], &v[..40]);
        assert!(read_joins(&idx, &pos, &wrap, 5, 30).is_empty());
        // a tail shorter than --min-foreign
        assert!(read_joins(&idx, &pos, &cat(&v[40..100], &h[..20]), 5, 30).is_empty());
        // a viral deletion of up to VARIANT_GAP_MAX bases: a variant's size, not a join
        assert!(read_joins(&idx, &pos, &cat(&v[20..80], &v[100..150]), 5, 30).is_empty());
    }

    #[test]
    fn a_gap_nearly_no_copy_covers_is_the_samples_genome_not_a_join() {
        let row = |wall: u32, side: &'static str, start: u32, end: u32| JunctionRow {
            ty: "T".into(),
            position_record: "T_Ref".into(),
            viral_wall: wall,
            partner_side: side,
            molecules: 10,
            reads: 10,
            distinct_partners: 1,
            top_partner_molecules: 10,
            partner_class: "viral",
            human_chrom: None,
            human_pos: None,
            human_direction: None,
            placed_kmers_agree: None,
            placed_kmers: None,
            partner_human_kmer_share: None,
            placed_locus_share: None,
            partner_seq: String::new(),
            unmatched_bases: None,
            shared_bases: None,
            gap_depth_ratio: None,
            foldback_share: None,
            splice_shift: None,
            wall_viral: None,
            partner_viral: Some(PartnerViral {
                ty: "T".into(),
                start,
                end,
                same_strand: true,
                bases: 30,
                mismatches: 0,
                lead: 0,
                trail: 0,
            }),
            contig: None,
        };
        // depth 100 everywhere except bases 301-327 (2) and 501-600 (60)
        let mut d = vec![100u64; 1000];
        d[300..327].iter_mut().for_each(|x| *x = 2);
        d[500..600].iter_mut().for_each(|x| *x = 60);
        let mut rows = vec![
            row(300, "+", 328, 357), // skips 301-327: barely covered, the sample's genome
            row(328, "-", 271, 300), // the same gap seen from its far side
            row(500, "+", 601, 630), // skips 501-600: mostly covered, a rearrangement
            row(700, "+", 712, 740), // a 11-base step: a variant's size, left alone
        ];
        mark_fixed_gaps(&mut rows, |_| Some(d.clone()));
        let got: Vec<_> = rows
            .iter()
            .map(|r| (r.partner_class, r.gap_depth_ratio))
            .collect();
        assert_eq!(got[0], ("viral_variant", Some(0.02)));
        assert_eq!(got[1], ("viral_variant", Some(0.02)));
        assert_eq!(got[2], ("viral", Some(0.6)));
        assert_eq!(got[3], ("viral", None));
    }

    #[test]
    fn a_rare_turn_onto_the_other_strand_nearby_is_a_foldback() {
        let row = |wall: u32, side: &'static str, start: u32, end: u32, same: bool, reads: u64| {
            JunctionRow {
                ty: "T".into(),
                position_record: "T_Ref".into(),
                viral_wall: wall,
                partner_side: side,
                molecules: reads as usize,
                reads,
                distinct_partners: 1,
                top_partner_molecules: 1,
                partner_class: "viral",
                human_chrom: None,
                human_pos: None,
                human_direction: None,
                placed_kmers_agree: None,
                placed_kmers: None,
                partner_human_kmer_share: None,
                placed_locus_share: None,
                partner_seq: String::new(),
                unmatched_bases: None,
                shared_bases: None,
                gap_depth_ratio: None,
                foldback_share: None,
                splice_shift: None,
                wall_viral: None,
                partner_viral: Some(PartnerViral {
                    ty: "T".into(),
                    start,
                    end,
                    same_strand: same,
                    bases: 30,
                    mismatches: 0,
                    lead: 0,
                    trail: 0,
                }),
                contig: None,
            }
        };
        let d = vec![1000u64; 2000];
        let mut rows = vec![
            row(500, "-", 560, 531, false, 20), // turns back 31 bases on, 2%: a fold-back
            row(500, "-", 560, 531, false, 300), // the same turn in 30%: kept as a join
            row(500, "-", 1800, 1771, false, 20), // the other strand 700 bases on: kept
            row(500, "+", 560, 590, true, 20),  // the same strand: not a turn
        ];
        mark_foldbacks(&mut rows, |_| Some(d.clone()));
        let got: Vec<_> = rows
            .iter()
            .map(|r| (r.partner_class, r.foldback_share))
            .collect();
        assert_eq!(got[0], ("viral_foldback", Some(0.02)));
        assert_eq!(got[1], ("viral", Some(0.3)));
        assert_eq!(got[2], ("viral", None));
        assert_eq!(got[3], ("viral", None));
    }

    #[test]
    fn splice_signals_are_found_through_shared_bases_only() {
        let at = |s: &'static [u8], first: i64| move |i: i64| s.get((first + i) as usize).copied();
        // left ...ACC|GTAAG..., right ...TTTAG|CCA...: GT after the left, AG before the right
        let left = b"AAACCGTAAG";
        let right = b"TTTAGCCA";
        assert_eq!(splice_fit(at(left, 4), at(right, 5)), Some(0));
        // the joint reported one base late (the shared C): found by sliding back one
        let left2 = b"AAACCGTAAG"; // last kept base reported at the second C (offset 4) ...
        let right2 = b"TTTAGCCA"; // ... and the right part's first base at offset 5
        assert_eq!(
            splice_fit(at(left2, 3), at(right2, 4)),
            None,
            "no shared base to slide over"
        );
        // no AG before the right part: no splice
        assert_eq!(splice_fit(at(left, 4), at(b"TTTCCCCA", 5)), None);
        // sliding needs the shared bases: left continues C, right starts C, so the joint can move
        let l3 = b"AAAGTCC"; // GT after base 2 (A)
        let r3 = b"TTAGCCA"; // AG before base 4 (C)
                             // reported joint: left last base at offset 3 (G), right first at offset 5 (C): slide -1
        assert_eq!(splice_fit(at(l3, 3), at(r3, 5)), None);
        assert_eq!(splice_fit(at(l3, 2), at(r3, 4)), Some(0));
    }

    #[test]
    fn the_viral_match_is_tried_on_several_reads_not_only_the_longest() {
        let v = seq(300, 41);
        let pos = Positions {
            seqs: vec![v.clone()],
            records: vec!["V1_Ref".into()],
            lengths: vec![300],
            ..Default::default()
        };
        let seeds = ViralSeeds::new(&pos);
        let types = vec!["V1".to_string()];
        // the longest read: viral for 20 bases (too few), then a poor tail of one base
        let mut longest = v[100..120].to_vec();
        longest.extend(std::iter::repeat_n(b'A', 60));
        // a shorter read of the same join: 40 clean viral bases
        let short = v[100..140].to_vec();
        assert!(viral_match(&longest, &seeds, &pos, &types).is_none());
        let all = vec![(longest.clone(), true), (short.clone(), true)];
        let (m, from) =
            best_viral_match(&longest, &all, true, &seeds, &pos, &types).expect("match");
        assert_eq!((m.start, m.bases), (101, 40));
        assert_eq!(from, short.as_slice());
        // nothing viral in any read: none
        let other = seq(60, 9);
        assert!(
            best_viral_match(&other, &[(other.clone(), true)], true, &seeds, &pos, &types)
                .is_none()
        );
    }

    #[test]
    fn a_deletion_within_the_viral_genome_is_a_join() {
        let (idx, pos, v, _) = setup();
        // bases 61..=60+gap deleted; the gap chosen so no base is shared at the joint (a shared
        // base would rightly move the wall)
        let gap = (30..55)
            .find(|g| v[59] != v[59 + g] && v[60] != v[60 + g])
            .expect("a gap without microhomology");
        let far = 60 + gap; // 0-based index of the first base after the deletion
                            // the near side longer: the join is found from base 60, the far side as its other DNA
        let read = cat(&v[10..60], &v[far..far + 40]);
        let j = read_joins(&idx, &pos, &read, 5, 30);
        assert_eq!(j.len(), 1);
        assert_eq!((j[0].wall, j[0].after), (60, true));
        assert_eq!(j[0].partner, v[far..far + 40].to_vec());
        // the same molecule read on the other strand gives the same join
        let j = read_joins(&idx, &pos, &revcomp(&read), 5, 30);
        assert_eq!(j.len(), 1);
        assert_eq!((j[0].wall, j[0].after), (60, true));
        // the far side longer: the join is found from that side's wall instead
        let j = read_joins(&idx, &pos, &cat(&v[25..60], &v[far..far + 45]), 5, 30);
        assert_eq!(j.len(), 1);
        assert_eq!((j[0].wall, j[0].after), (far as u32 + 1, false));
        assert_eq!(j[0].partner, v[25..60].to_vec());
    }

    #[test]
    fn a_viral_piece_at_the_wall_is_found_and_the_rest_left_to_measure() {
        let v = seq(300, 41);
        let pos = Positions {
            seqs: vec![v.clone()],
            records: vec!["V1_Ref".into()],
            lengths: vec![300],
            ..Default::default()
        };
        let seeds = ViralSeeds::new(&pos);
        let types = vec!["V1".to_string()];
        let other = seq(60, 9); // the other DNA
                                // before the wall: other DNA, then 20 viral bases of the opposite strand, then the wall
        let piece = revcomp(&v[113..133]);
        let p = cat(&other, &piece);
        let m = wall_viral("V1", &p, false, 23, &seeds, &pos, &types).expect("piece");
        assert_eq!((m.start, m.end, m.same_strand), (133, 114, false));
        assert!(m.bases_to_wall(false) == 0 && m.bases >= 20);
        // after the wall: the piece first
        let p = cat(&v[200..220], &other);
        let m = wall_viral("V1", &p, true, 23, &seeds, &pos, &types).expect("piece");
        assert_eq!(
            (m.start, m.same_strand, m.bases_to_wall(true)),
            (201, true, 0)
        );
        // too short, too little past it, or not at the wall: none
        assert!(wall_viral(
            "V1",
            &cat(&other, &v[113..128]),
            false,
            23,
            &seeds,
            &pos,
            &types
        )
        .is_none());
        assert!(wall_viral(
            "V1",
            &cat(&other[..10], &piece),
            false,
            23,
            &seeds,
            &pos,
            &types
        )
        .is_none());
        assert!(wall_viral(
            "V1",
            &cat(&piece, &other[..30]),
            false,
            23,
            &seeds,
            &pos,
            &types
        )
        .is_none());
    }

    #[test]
    fn a_partner_that_is_viral_sequence_with_an_n_and_a_variant_is_found() {
        let v = seq(300, 41);
        let pos = Positions {
            seqs: vec![v.clone()],
            records: vec!["V1_Ref".into()],
            lengths: vec![300],
            ..Default::default()
        };
        let seeds = ViralSeeds::new(&pos);
        let types = vec!["V1".to_string()];
        // viral bases 101-132 with an N and one changed base, after 8 bases of something else
        let mut p = v[100..132].to_vec();
        p[8] = b'N';
        p[26] = if p[26] == b'A' { b'C' } else { b'A' };
        // the filler's last base differs from the genome's base before 101 (no chance overlap)
        let mut fill = b"GGGGCCCC".to_vec();
        fill[7] = if v[99] == b'C' { b'G' } else { b'C' };
        let other = cat(&fill, &p);
        let m = viral_match(&other, &seeds, &pos, &types).expect("viral");
        assert_eq!(
            (m.ty.as_str(), m.start, m.end, m.same_strand),
            ("V1", 101, 132, true)
        );
        assert_eq!((m.bases, m.mismatches), (32, 1));
        // the same stretch on the other strand: it runs down the record from the join
        let m = viral_match(&revcomp(&v[100..132]), &seeds, &pos, &types).expect("viral");
        assert_eq!((m.start, m.end, m.same_strand), (132, 101, false));
        // across the record's end
        let m = viral_match(&cat(&v[285..300], &v[..15]), &seeds, &pos, &types).expect("viral");
        assert_eq!((m.start, m.end), (286, 15));
        // too short, or too many mismatches, or unrelated: not viral
        assert!(viral_match(&v[100..120], &seeds, &pos, &types).is_none());
        let mut bad = v[100..130].to_vec();
        for i in [3, 9, 15, 21] {
            bad[i] = if bad[i] == b'A' { b'C' } else { b'A' };
        }
        assert!(viral_match(&bad, &seeds, &pos, &types).is_none());
        assert!(viral_match(&seq(40, 7), &seeds, &pos, &types).is_none());
        // bases inserted before the match are counted from the wall's end
        // filler whose base next to the match differs from the genome's there
        let fill = |next: u8| {
            let b = if next == b'G' { b'C' } else { b'G' };
            vec![b; 11]
        };
        let ins = fill(v[99]);
        let m = viral_match(&cat(&ins, &v[100..140]), &seeds, &pos, &types).expect("viral");
        assert_eq!((m.lead, m.trail, m.bases_to_wall(true)), (11, 0, 11));
        let ins = fill(v[140]);
        let m = viral_match(&cat(&v[100..140], &ins), &seeds, &pos, &types).expect("viral");
        assert_eq!((m.lead, m.trail, m.bases_to_wall(false)), (0, 11, 11));
        // the other strand, inserted bases at the start of the query as given
        let ins = fill(revcomp(&v[140..141])[0]);
        let m =
            viral_match(&cat(&ins, &revcomp(&v[100..140])), &seeds, &pos, &types).expect("viral");
        assert_eq!((m.same_strand, m.bases_to_wall(true)), (false, 11));
    }

    #[test]
    fn shared_bases_at_a_join_are_the_ones_both_sides_spell() {
        let v = seq(200, 3);
        // within the virus: bases at the wall equal those before the partner's match
        let mut w = v.clone();
        w[149..152].copy_from_slice(&v[97..100]); // genome 150-152 = 98-100
        let pv = PartnerViral {
            ty: "V1".into(),
            start: 153,
            end: 180,
            same_strand: true,
            bases: 28,
            mismatches: 0,
            lead: 0,
            trail: 0,
        };
        assert!(viral_shared(&w, 100, true, &w, &pv) >= 3);
        assert_eq!(
            viral_shared(
                &w,
                100,
                true,
                &w,
                &PartnerViral {
                    same_strand: false,
                    ..pv
                }
            ),
            0
        );
    }

    #[test]
    fn viral_variant_is_the_genome_carrying_on_next_to_the_wall() {
        let pv = |ty: &str, start, end, same_strand| PartnerViral {
            ty: ty.into(),
            start,
            end,
            same_strand,
            bases: 30,
            mismatches: 1,
            lead: 0,
            trail: 0,
        };
        // other side after the wall picking up a base or two on: a variant
        assert!(is_viral_variant(
            "T",
            3736,
            true,
            &pv("T", 3738, 3778, true),
            8000
        ));
        // other side before the wall ending next to it
        assert!(is_viral_variant(
            "T",
            4200,
            false,
            &pv("T", 4162, 4199, true),
            8000
        ));
        // within 20 bases, across the record's end
        assert!(is_viral_variant(
            "T",
            7995,
            true,
            &pv("T", 10, 40, true),
            8000
        ));
        // a jump of more than 20 bases, the other strand, or another genome: joins
        assert!(!is_viral_variant(
            "T",
            4657,
            true,
            &pv("T", 5541, 5565, true),
            8000
        ));
        assert!(!is_viral_variant(
            "T",
            1376,
            true,
            &pv("T", 1344, 1373, true),
            8000
        ));
        assert!(!is_viral_variant(
            "T",
            3076,
            false,
            &pv("T", 3087, 3052, false),
            8000
        ));
        assert!(!is_viral_variant(
            "T",
            483,
            false,
            &pv("U", 348, 374, true),
            8000
        ));
    }

    #[test]
    fn human_shared_bases_are_read_from_the_reference_on_either_strand() {
        let dir = tempfile::tempdir().unwrap();
        let fa = dir.path().join("h.fa");
        // chrT: 60 bases; the join's first human base is 31 (1-based)
        let h = seq(60, 21);
        std::fs::write(&fa, [b">chrT\n".as_slice(), &h, b"\n"].concat()).unwrap();
        std::fs::write(dir.path().join("h.fa.fai"), "chrT\t60\t6\t60\t61\n").unwrap();
        let mut f = crate::build_fusion_index::IndexedFasta::open(&fa).unwrap();
        let rc = |b: u8| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            _ => b'A',
        };
        let mut v = seq(200, 3);
        let other = |b: u8| if b == b'A' { b'C' } else { b'A' };
        // after the wall (100), human running up from 31: viral 98-100 = human 28-30
        v[97..100].copy_from_slice(&h[27..30]);
        v[96] = other(h[26]);
        assert_eq!(human_shared(&v, 100, true, &mut f, "chrT", 31, true), 3);
        // after the wall, human running down from 31: viral 98-100 = complement of human 34,33,32
        let mut v2 = seq(200, 4);
        v2[97] = rc(h[33]);
        v2[98] = rc(h[32]);
        v2[99] = rc(h[31]);
        v2[96] = other(rc(h[34]));
        assert_eq!(human_shared(&v2, 100, true, &mut f, "chrT", 31, false), 3);
        // before the wall (100), human running up from 31: viral 100-101 = complement of human 30,29
        let mut v3 = seq(200, 5);
        v3[99] = rc(h[29]);
        v3[100] = rc(h[28]);
        v3[101] = other(rc(h[27]));
        assert_eq!(human_shared(&v3, 100, false, &mut f, "chrT", 31, true), 2);
        // before the wall, human running down from 31: viral 100-101 = human 32-33
        let mut v4 = seq(200, 6);
        v4[99..101].copy_from_slice(&h[31..33]);
        v4[101] = other(h[33]);
        assert_eq!(human_shared(&v4, 100, false, &mut f, "chrT", 31, false), 2);
        // a contig the reference lacks: nothing measured
        assert_eq!(human_shared(&v, 100, true, &mut f, "chrZ", 31, true), 0);
    }

    #[test]
    fn a_contig_viral_part_is_labelled_only_as_far_as_it_follows_the_record() {
        let rec = seq(300, 13);
        let at = |i: usize| rec[100 + i];
        // follows the record for 80 bases, one error at 30
        let mut v: Vec<u8> = rec[100..180].to_vec();
        v[30] = if v[30] == b'A' { b'C' } else { b'A' };
        assert_eq!(anchored_extent(&v, at), 80, "a lone error does not end it");
        // then 60 bases from elsewhere
        let mut w = v.clone();
        w.extend_from_slice(&seq(60, 99));
        let e = anchored_extent(&w, at);
        assert!(
            (80..=82).contains(&e),
            "ends where the record stops (a chance match may add a base or two): {e}"
        );
        // nothing matches
        assert_eq!(anchored_extent(&seq(40, 98), at), 0);
    }

    #[test]
    fn a_placement_must_explain_the_partner() {
        let k = 23;
        // a 200-base locus; the partner is 100 bases of it, or 30 of it then 70 bases of elsewhere
        let locus = seq(200, 7);
        let other = seq(70, 99);
        let whole = locus[50..150].to_vec();
        let mut part = locus[50..80].to_vec();
        part.extend_from_slice(&other);
        let all_human = |_: u64| true;
        let s = locus_share(&[(whole, true)], k, &locus, all_human).unwrap();
        assert!(
            (s - 1.0).abs() < 1e-9,
            "the locus spells the whole partner: {s}"
        );
        let s = locus_share(&[(part, true)], k, &locus, all_human).unwrap();
        assert!(
            s < LOCUS_MIN,
            "the locus spells only the first 30 bases: {s}"
        );
        assert_eq!(
            locus_share(&[(b"ACGT".to_vec(), true)], k, &locus, all_human),
            None
        );
    }

    #[test]
    fn placement_candidates_are_distinct_clusters_strongest_first() {
        // two partners from two places of one genome: 40 bases at 101.. and 30 bases at 301..
        let g = seq(500, 13);
        let hits = genome_hits(&g);
        let a = g[100..140].to_vec();
        let b = g[300..330].to_vec();
        let c = place_candidates(&[(a, true), (b, true)], K, &hits, 5);
        assert_eq!(c.len(), 2, "one candidate per cluster: {c:?}");
        assert_eq!(
            (c[0].pos, c[1].pos),
            (101, 301),
            "the 40-base partner's cluster first"
        );
        assert!(c[0].agree > c[1].agree, "strongest first: {c:?}");
        assert_eq!(c[0].placed, c[1].placed, "both report every placed k-mer");
        assert_eq!(
            place_candidates(&[(g[100..140].to_vec(), true)], K, &hits, 0),
            vec![]
        );
    }
}
