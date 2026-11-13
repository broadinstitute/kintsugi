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
//! classes the partner: `not_human` when most partner k-mers are absent from the human genome (a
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
pub(crate) struct Positions {
    pub map: HashMap<u64, (u16, u32, u32, bool)>,
    pub records: Vec<String>, // position record name per type id
    pub lengths: Vec<u32>,    // position record length per type id (0 = none)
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
    let mut seen: HashMap<u64, Option<(u16, u32, u32, bool)>> = HashMap::new();
    for (t, r) in &first {
        names[*t as usize] = r.name.clone();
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
    let clean_left = a >= min_foreign && acgt(a - min_foreign..a) && no_viral(0, a);
    let clean_right = n > b
        && n - (b + 1) >= min_foreign
        && acgt(b + 1..b + 1 + min_foreign)
        && no_viral(b + 1, n);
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
    let mut out = Vec::new();
    for (is_after, (ok, wall_base, partner)) in [(false, before), (true, after)] {
        if ok {
            if let Some(c) = coord(wall_base) {
                out.push(Join {
                    ty,
                    wall: (c + 1) as u32,
                    after: is_after,
                    partner,
                });
            }
        }
    }
    out
}

/// Where a cluster's partner sits in the human genome.
#[derive(Debug, Clone, PartialEq, Eq)]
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

/// The partner k-mers' sampled hashes, for one batched lookup.
pub(crate) fn partner_kmers(partners: &[(Vec<u8>, bool)], k: usize) -> Vec<u64> {
    partners
        .iter()
        .flat_map(|(p, _)| crate::kmer::kmer_iter(p, k).map(|(km, _)| km))
        .collect()
}

/// Vote the partners' genome-unique k-mers into one placement. Each partner is
/// (sequence on the viral forward strand, other DNA after the wall); its junction base is its
/// first base when after, its last when before.
pub(crate) fn place(
    partners: &[(Vec<u8>, bool)],
    k: usize,
    hits: &HashMap<u64, crate::reference_positions::Hit>,
) -> Option<Placement> {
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
        return None;
    }
    let placed = votes.len();
    let best = votes
        .iter()
        .map(|&(c, g, d)| {
            let n = votes
                .iter()
                .filter(|&&(c2, g2, d2)| c2 == c && d2 == d && (g2 - g).abs() <= PLACE_SLACK)
                .count();
            (n, std::cmp::Reverse((c, g, d)))
        })
        .max()?;
    let (agree, std::cmp::Reverse((chrom_id, g, downstream))) = best;
    if g < 0 {
        return None;
    }
    Some(Placement {
        chrom_id,
        pos: (g + 1) as u32,
        downstream,
        agree,
        placed,
    })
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
            c.all.push((j.partner, j.after));
        }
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
    out: &std::path::Path,
) -> Result<()> {
    let clusters = &acc.clusters;
    let joined_reads = acc.joined_reads;
    info!(
        records = records_n,
        joined_reads,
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
    let mut placements: BTreeMap<Key, (String, String)> = BTreeMap::new();
    for (key, c) in clusters {
        let human_share = rk.as_ref().map(|rk| {
            let ks = partner_kmers(&c.all, idx.k);
            let n = ks.iter().filter(|km| rk.contains(**km)).count();
            (n, ks.len())
        });
        let pl = rp.as_ref().and_then(|_| place(&c.all, idx.k, &hits));
        let class = classify(pl.is_some(), human_share, rp.is_some());
        let site = match (&pl, &rp) {
            (Some(p), Some(rp)) => format!(
                "{}\t{}\t{}\t{}\t{}",
                rp.contig_name(p.chrom_id).unwrap_or("?"),
                p.pos,
                if p.downstream { "+" } else { "-" },
                p.agree,
                p.placed
            ),
            _ => "NA\tNA\tNA\tNA\tNA".to_string(),
        };
        let hs = human_share
            .map(|(h, n)| {
                if n > 0 {
                    format!("{:.3}", h as f64 / n as f64)
                } else {
                    "NA".into()
                }
            })
            .unwrap_or_else(|| "NA".into());
        placements.insert(*key, (class.to_string(), format!("{site}\t{hs}")));
    }

    let mut rows: Vec<(&Key, &Cluster)> = clusters.iter().collect();
    rows.sort_by(|a, b| {
        b.1.molecules
            .len()
            .cmp(&a.1.molecules.len())
            .then(a.0.cmp(b.0))
    });
    let mut w = crate::out_file::OutFile::create(out)?;
    writeln!(
        w,
        "# kintsugi experimental viral-junctions v{}: {RESEARCH_NOTICE} Candidates only: the partner \
         is not yet placed in the human genome.",
        env!("CARGO_PKG_VERSION")
    )?;
    writeln!(
        w,
        "# sample={sample_id} records={records_n} joined_reads={joined_reads} min_kmer_block={} \
         min_foreign={} partner_prefix={}",
        s.block, s.min_foreign, s.partner_prefix
    )?;
    writeln!(
        w,
        "sample_id\ttype\tposition_record\tviral_wall\tpartner_side\tmolecules\treads\t\
         distinct_partners\ttop_partner_molecules\tpartner_class\thuman_chrom\thuman_pos\t\
         human_direction\tplaced_kmers_agree\tplaced_kmers\tpartner_human_kmer_share\tpartner_seq"
    )?;
    for ((t, wall, after), c) in rows {
        let top = c.partners.values().map(|s| s.len()).max().unwrap_or(0);
        let (class, site) = &placements[&(*t, *wall, *after)];
        writeln!(
            w,
            "{sample_id}\t{}\t{}\t{wall}\t{}\t{}\t{}\t{}\t{top}\t{class}\t{site}\t{}",
            idx.types[*t as usize],
            pos.records[*t as usize],
            if *after { "+" } else { "-" },
            c.molecules.len(),
            c.reads,
            c.partners.len(),
            String::from_utf8_lossy(&c.longest)
        )?;
    }
    w.commit()?;
    Ok(())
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
    let totals = super::scan_bam(&args.bam, args.reference.as_deref(), |q, sq| {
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
    fn viral_reads_short_tails_and_viral_deletions_are_not_joins() {
        let (idx, pos, v, h) = setup();
        // all viral, including across the circular start/end join
        assert!(read_joins(&idx, &pos, &v[10..110], 5, 30).is_empty());
        let wrap = cat(&v[130..], &v[..40]);
        assert!(read_joins(&idx, &pos, &wrap, 5, 30).is_empty());
        // a tail shorter than --min-foreign
        assert!(read_joins(&idx, &pos, &cat(&v[40..100], &h[..20]), 5, 30).is_empty());
        // a viral deletion: the far side is viral sequence, not another molecule's DNA
        assert!(read_joins(&idx, &pos, &cat(&v[20..80], &v[100..150]), 5, 30).is_empty());
    }
}
