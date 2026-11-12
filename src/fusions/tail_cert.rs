//! The genome-wide uniqueness certificate of a named breakend tail.
//!
//! The named stretch `S` of a breakend tail (the longest stretch of the junction-consistent tail,
//! past any untemplated bases and at any offset in it, that matches a panel locus `P` exactly:
//! `named.rs`) matches `P` for its whole length: `S` IS the reference at `P`, read in the
//! tail's direction. Naming the partner from `S` is safe only when no OTHER place in the genome
//! could have produced the same reads. The certificate asks exactly that, at edit margin `m`:
//! is every other nuclear primary-contig sequence at least `m` edits (substitution, insertion or
//! deletion) from `S`? A read population whose true source is another copy `Q` is then misnamed
//! only if sequencing errors turn at least `m` of `Q`'s bases into `P`'s in every molecule — at
//! `m = 2`, two specific errors per molecule.
//!
//! **Scope: the nuclear primary contigs** (1-22, X, Y; `fusions::is_primary_contig`), the
//! contigs the positions sidecar is built over. The mitochondrion, alts, decoys and unplaced
//! contigs are not examined, so "genome-wide" means these contigs: a copy of `S` on chrM does not
//! fail the certificate (audit 6 C6-064). The recipe's FASTA (`filter-primary-contigs`) keeps
//! chrM; the certificate does not read it.
//!
//! The answer is exact and exhaustive, by pigeonhole. Cut `S` into `q` disjoint pieces; one edit
//! touches at most one piece, so a copy within `m - 1` edits carries at least `q - m + 1` of them
//! exactly. Two routes use that:
//!
//! 1. **Unique pieces (the positions sidecar).** If at least `m` disjoint pieces of `S` are
//!    genome-unique 23-mers (listed in `--reference-positions`, which keeps a SAMPLED subset of
//!    the k-mers that occur once on the nuclear primary contigs: about one in `sample_mod`,
//!    default 4, chosen by hash; `reference_positions.rs`) and each is listed AT `P`, any copy
//!    within `m - 1` edits carries one of them intact, so it sits on `P` itself, shifted by at
//!    most `m - 1` bases by its indels. No other copy exists: PASS. No genome scan is needed.
//!    Only listed pieces count, so sampling can send to route 2 a tail that would otherwise pass
//!    here; it never makes a piece count as unique.
//! 2. **Seed scan (the reference FASTA).** Otherwise (typically a repeat-derived tail, whose
//!    pieces all occur many times) `S` is cut into `m` or more disjoint seeds (23-mers when
//!    `len >= 23m`, else 12-mers). One pass over the nuclear primary contigs counts every seed's exact
//!    occurrences and records where they are; the `m` rarest seeds of each tail are chosen (any
//!    copy within `m - 1` edits carries one of them exactly), and each locus they imply is
//!    verified by a banded semi-global edit distance of `S` against the genome window it implies (`S` fully
//!    consumed, free window ends, band +-3 — exact for up to 2 edits). A copy within `m - 1`
//!    edits that is not `P` itself (same strand, start within +-2) FAILS the certificate. A tail
//!    whose chosen seeds together occur more than `MAX_HITS` times is `high_copy` and rejected
//!    without verification: that can only cost a name, never add one.
//!
//! Both routes read sequence only: the sidecar's k-mer list and the FASTA. Nothing is
//! precomputed for this purpose.

use std::collections::HashMap;

use anyhow::Result;

use crate::kmer::kmer_iter_stranded;
use crate::reference_positions::sampled;

/// Chosen-seed occurrences above which a tail is rejected unverified (`high_copy`).
pub(crate) const MAX_HITS: u64 = 100_000;
/// Half-width of the verification band, in bases (exact for up to 2 edits).
const BAND: i64 = 3;
/// Self-exclusion: an occurrence on `P`'s strand starting within this many bases of `P` is `P`.
const SELF_SLOP: i64 = 2;
/// The sidecar's k.
const K_UNIQUE: usize = 23;

/// One tail to certify.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub(crate) struct CertQuery {
    /// Uppercase bases of the named stretch: `ell` bases of the tail starting `tail_offset`
    /// bases past the partner's first base (the longest exact stretch, not necessarily a prefix).
    pub s: Vec<u8>,
    pub p_chrom: String,
    /// 1-based reference position of `S[0]` at `P`.
    pub p_pos: i64,
    /// `+`: `S` runs rightwards from `p_pos`; `-`: `S[0]` is the complement of `p_pos` and `S`
    /// runs leftwards.
    pub p_strand: char,
    pub margin: usize,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) enum Verdict {
    /// Every other nuclear primary-contig sequence is at least `margin` edits from `S`. `by_unique_pieces`
    /// says which route proved it.
    Pass {
        by_unique_pieces: bool,
    },
    /// Another locus within `margin - 1` edits: (contig, 1-based start, strand).
    Fail {
        other: (String, i64, char),
    },
    HighCopy {
        chosen_hits: u64,
    },
    /// Shorter than `12 * margin`: too short to cut into `margin` seeds.
    ShortForMargin,
}

impl Verdict {
    pub(crate) fn is_pass(&self) -> bool {
        matches!(self, Verdict::Pass { .. })
    }
    pub(crate) fn label(&self) -> &'static str {
        match self {
            Verdict::Pass { .. } => "pass",
            Verdict::Fail { .. } => "fail",
            Verdict::HighCopy { .. } => "high_copy",
            Verdict::ShortForMargin => "short_for_margin",
        }
    }
}

/// Whole contigs, for one scan worker.
pub(crate) trait ContigReader {
    fn contig(&mut self, name: &str) -> Result<Vec<u8>>;
}

struct FastaReader(crate::build_fusion_index::IndexedFasta);

impl ContigReader for FastaReader {
    fn contig(&mut self, name: &str) -> Result<Vec<u8>> {
        let len = self
            .0
            .sequences()
            .into_iter()
            .find(|(n, _)| n == name)
            .map(|(_, l)| l)
            .unwrap_or(0);
        if len == 0 {
            return Ok(Vec::new());
        }
        let mut s = self.0.fetch(name, 0, len - 1)?;
        s.make_ascii_uppercase();
        Ok(s)
    }
}

/// The reference, as the certificate reads it.
pub(crate) trait Genome {
    /// The nuclear primary contigs (1-22, X, Y; not chrM: `fusions::is_primary_contig`), with
    /// lengths, in reference order.
    fn primary_contigs(&self) -> Vec<(String, usize)>;
    /// An independent whole-contig reader for a scan worker.
    fn reader(&self) -> Result<Box<dyn ContigReader + Send>>;
    /// Uppercase bases of `name[lo..hi)` (0-based), `N` outside the contig.
    fn window(&mut self, name: &str, lo: i64, hi: i64) -> Result<Vec<u8>>;
    /// The sidecar: for each hash that is a listed (genome-unique, sampled) k-mer, where it is:
    /// (contig, 0-based start, forward spelling is canonical).
    fn unique_hits(&mut self, hashes: &[u64]) -> Result<HashMap<u64, (String, u32, bool)>>;
    fn sample_mod(&self) -> u32;
}

fn complement(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        _ => b'N',
    }
}

fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter().rev().map(|&b| complement(b)).collect()
}

fn code(b: u8) -> Option<u64> {
    match b {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

/// Canonical code of `s` and whether its forward spelling is the canonical one.
fn canon(s: &[u8]) -> Option<(u64, bool)> {
    let (mut f, mut r) = (0u64, 0u64);
    for (j, &b) in s.iter().enumerate() {
        let c = code(b)?;
        f = (f << 2) | c;
        r |= (3 - c) << (2 * j);
    }
    Some((f.min(r), f <= r))
}

/// Route 1: at least `margin` disjoint unique pieces of `S`, each listed at `P`.
fn unique_pieces_pass(q: &CertQuery, hits: &HashMap<u64, (String, u32, bool)>) -> bool {
    let mut n = 0usize;
    let mut next_free = 0usize;
    for (h, off, fwd) in kmer_iter_stranded(&q.s, K_UNIQUE) {
        if off < next_free {
            continue;
        }
        let Some((chrom, pos, gfwd)) = hits.get(&h) else {
            continue;
        };
        // Where this piece sits at P, and which strand spells it canonically there.
        let (want_pos, want_fwd) = if q.p_strand == '+' {
            (q.p_pos - 1 + off as i64, fwd)
        } else {
            (q.p_pos - off as i64 - K_UNIQUE as i64, !fwd)
        };
        if chrom == &q.p_chrom && *pos as i64 == want_pos && *gfwd == want_fwd {
            n += 1;
            next_free = off + K_UNIQUE;
            if n >= q.margin {
                return true;
            }
        }
    }
    false
}

/// Banded semi-global edit distance of `s` (fully consumed) inside `w` (free ends), on the
/// diagonals `j - i` in `0..=2*BAND`; `w` is the genome from `start - BAND` to
/// `start + len(s) + BAND`. True when it is at most `e`. N (in either) is a mismatch.
fn within_edits(s: &[u8], w: &[u8], e: usize) -> bool {
    let nd = (2 * BAND + 1) as usize;
    let cap = (e + 1) as u16;
    let wb = |j: usize| -> u8 { w.get(j).copied().unwrap_or(b'N') };
    let mut prev = vec![0u16; nd];
    let mut cur = vec![0u16; nd];
    for i in 1..=s.len() {
        let si = s[i - 1];
        for d in 0..nd {
            let wj = wb(i + d - 1);
            let mm = (wj != si || si == b'N' || wj == b'N') as u16;
            let mut v = prev[d] + mm;
            if d + 1 < nd {
                v = v.min(prev[d + 1] + 1);
            }
            if d > 0 {
                v = v.min(cur[d - 1] + 1);
            }
            cur[d] = v.min(cap);
        }
        std::mem::swap(&mut prev, &mut cur);
    }
    prev.iter().copied().min().unwrap_or(cap) as usize <= e
}

/// Rolling canonical k-mers of one contig for the seed lengths in `ks` (12 and/or 23) in one
/// pass: calls `f(k, code, forward_is_canonical, start)` for every N-free window whose code
/// is a seed of `set`.
fn scan_contig(
    seq: &[u8],
    ks: &[usize],
    set: &SeedSet,
    mut f: impl FnMut(usize, u64, bool, usize),
) {
    let masks: Vec<u64> = ks.iter().map(|&k| (1u64 << (2 * k)) - 1).collect();
    let mut fw = vec![0u64; ks.len()];
    let mut rv = vec![0u64; ks.len()];
    let mut valid = 0usize;
    for (i, &b) in seq.iter().enumerate() {
        let Some(c) = code(b) else {
            valid = 0;
            continue;
        };
        valid += 1;
        for (j, &k) in ks.iter().enumerate() {
            fw[j] = ((fw[j] << 2) | c) & masks[j];
            rv[j] = (rv[j] >> 2) | ((3 - c) << (2 * (k - 1)));
            if valid >= k {
                let can = fw[j].min(rv[j]);
                if set.maybe(can) && set.ids.contains_key(&(k, can)) {
                    f(k, can, fw[j] <= rv[j], i + 1 - k);
                }
            }
        }
    }
}

/// A seed of one query: (k, canonical code, forward-is-canonical, offset in S).
type Seed = (usize, u64, bool, usize);

fn seeds_of(q: &CertQuery) -> Vec<Seed> {
    let l = q.s.len();
    let k = if l >= 23 * q.margin { 23 } else { 12 };
    let mut out = Vec::new();
    let mut o = 0;
    while o + k <= l {
        if let Some((c, f)) = canon(&q.s[o..o + k]) {
            out.push((k, c, f, o));
        }
        o += k;
    }
    out
}

/// Membership test for seed codes: a bitset on the low 24 bits, then the exact map.
struct SeedSet {
    bits: Vec<u64>,
    ids: HashMap<(usize, u64), usize>,
}

impl SeedSet {
    fn new(seeds: &[(usize, u64)]) -> Self {
        let mut bits = vec![0u64; (1 << 24) / 64];
        let mut ids = HashMap::new();
        for (i, &(k, c)) in seeds.iter().enumerate() {
            let lo = (c & 0xFF_FFFF) as usize;
            bits[lo / 64] |= 1 << (lo % 64);
            ids.insert((k, c), i);
        }
        SeedSet { bits, ids }
    }
    #[inline(always)]
    fn maybe(&self, c: u64) -> bool {
        let lo = (c & 0xFF_FFFF) as usize;
        self.bits[lo / 64] & (1 << (lo % 64)) != 0
    }
}

/// Certify every query. Verdicts are returned in query order.
pub(crate) fn certify(
    genome: &mut dyn Genome,
    queries: &[CertQuery],
    threads: usize,
) -> Result<Vec<Verdict>> {
    let mut out: Vec<Option<Verdict>> = vec![None; queries.len()];
    // Route 2 scans the nuclear primary contigs; with none it would scan nothing, find no copy,
    // and PASS every tail it had to search for. *Change after v0.1.26 (audit 7 D4-2):* that
    // empty search passed silently; it is an error, as the positions sidecar's builder already
    // refuses such a genome (`detect_fusions` refuses it at startup too, before any work).
    if genome.primary_contigs().is_empty() {
        anyhow::bail!(
            "the reference has no primary contigs (chr1-22, X, Y or 1-22, X, Y); the named-tail \
             certificate scans nothing"
        );
    }

    // Route 1: sampled 23-mers of every tail, looked up once.
    let sm = genome.sample_mod();
    let mut want: Vec<u64> = queries
        .iter()
        .flat_map(|q| {
            kmer_iter_stranded(&q.s, K_UNIQUE)
                .map(|(h, _, _)| h)
                .filter(|&h| sampled(h, sm))
                .collect::<Vec<_>>()
        })
        .collect();
    want.sort_unstable();
    want.dedup();
    let uniq = if want.is_empty() {
        HashMap::new()
    } else {
        genome.unique_hits(&want)?
    };
    for (i, q) in queries.iter().enumerate() {
        if q.s.len() < 12 * q.margin {
            out[i] = Some(Verdict::ShortForMargin);
        } else if unique_pieces_pass(q, &uniq) {
            out[i] = Some(Verdict::Pass {
                by_unique_pieces: true,
            });
        }
    }

    // Route 2: the seed scan, for the rest.
    let slow: Vec<usize> = (0..queries.len()).filter(|&i| out[i].is_none()).collect();
    if slow.is_empty() {
        return Ok(out.into_iter().map(|v| v.expect("set")).collect());
    }
    let q_seeds: Vec<Vec<Seed>> = slow.iter().map(|&i| seeds_of(&queries[i])).collect();
    let mut all: Vec<(usize, u64)> = q_seeds
        .iter()
        .flat_map(|v| v.iter().map(|&(k, c, _, _)| (k, c)))
        .collect();
    all.sort_unstable();
    all.dedup();
    let set = SeedSet::new(&all);
    let ks_of = |v: &[(usize, u64)]| -> Vec<usize> {
        let mut ks: Vec<usize> = v.iter().map(|&(k, _)| k).collect();
        ks.sort_unstable();
        ks.dedup();
        ks
    };
    let ks_all = ks_of(&all);
    let contigs = genome.primary_contigs();

    // One pass over the primary contigs: every seed's exact occurrence count, and its
    // occurrences while there are at most MAX_HITS of them (a seed with more can only be chosen
    // by a tail that is high_copy, whose occurrences are never verified).
    // Contigs are scanned `threads` at a time, longest first, each worker with its own reader.
    let mut order: Vec<usize> = (0..contigs.len()).collect();
    order.sort_by_key(|&i| std::cmp::Reverse(contigs[i].1));
    let next = std::sync::atomic::AtomicUsize::new(0);
    let n_workers = threads.clamp(1, contigs.len().max(1));
    type Part = (Vec<u64>, Vec<Vec<(u16, u32, bool)>>);
    let parts: Vec<Result<Part>> = std::thread::scope(|sc| {
        let workers: Vec<_> = (0..n_workers)
            .map(|_| {
                let reader = genome.reader();
                let (set, ks_all, contigs, order, next) = (&set, &ks_all, &contigs, &order, &next);
                sc.spawn(move || -> Result<Part> {
                    let mut reader = reader?;
                    let mut counts = vec![0u64; set.ids.len()];
                    let mut hits: Vec<Vec<(u16, u32, bool)>> = vec![Vec::new(); set.ids.len()];
                    loop {
                        let o = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                        let Some(&ci) = order.get(o) else { break };
                        let seq = reader.contig(&contigs[ci].0)?;
                        scan_contig(&seq, ks_all, set, |k, c, gfwd, pos| {
                            let id = set.ids[&(k, c)];
                            counts[id] += 1;
                            if counts[id] <= MAX_HITS {
                                hits[id].push((ci as u16, pos as u32, gfwd));
                            }
                        });
                    }
                    Ok((counts, hits))
                })
            })
            .collect();
        workers
            .into_iter()
            .map(|w| w.join().expect("certificate scan worker panicked"))
            .collect()
    });
    let mut counts = vec![0u64; all.len()];
    let mut hits: Vec<Vec<(u16, u32, bool)>> = vec![Vec::new(); all.len()];
    for part in parts {
        let (c, h) = part?;
        for id in 0..all.len() {
            counts[id] += c[id];
            if hits[id].len() as u64 <= MAX_HITS {
                hits[id].extend_from_slice(&h[id]);
            }
        }
    }
    let cnt = |k: usize, c: u64| counts[set.ids[&(k, c)]];

    // Choose each tail's `margin` rarest seeds (stable on ties: earlier offset first), then
    // verify every locus they imply against the reference window there.
    let rc_s: Vec<Vec<u8>> = slow.iter().map(|&i| revcomp(&queries[i].s)).collect();
    for (qi, &i) in slow.iter().enumerate() {
        let q = &queries[i];
        let mut sd = q_seeds[qi].clone();
        sd.sort_by_key(|&(k, c, _, _)| cnt(k, c));
        sd.truncate(q.margin);
        let tot: u64 = sd.iter().map(|&(k, c, _, _)| cnt(k, c)).sum();
        if sd.len() < q.margin {
            out[i] = Some(Verdict::ShortForMargin);
            continue;
        }
        if tot > MAX_HITS {
            out[i] = Some(Verdict::HighCopy { chosen_hits: tot });
            continue;
        }
        let l = q.s.len() as i64;
        let self_start = if q.p_strand == '+' {
            q.p_pos - 1
        } else {
            q.p_pos - l
        };
        let mut seen: std::collections::HashSet<(u16, i64, bool)> = Default::default();
        let mut locs: Vec<(u16, i64, bool)> = Vec::new();
        for &(sk, c, sfwd, off) in &sd {
            for &(ci, pos, gfwd) in &hits[set.ids[&(sk, c)]] {
                let same = gfwd == sfwd;
                let start = if same {
                    pos as i64 - off as i64
                } else {
                    pos as i64 - (l - off as i64 - sk as i64)
                };
                if contigs[ci as usize].0 == q.p_chrom
                    && same == (q.p_strand == '+')
                    && (start - self_start).abs() <= SELF_SLOP
                {
                    continue;
                }
                if seen.insert((ci, start, same)) {
                    locs.push((ci, start, same));
                }
            }
        }
        locs.sort_unstable();
        let mut found: Option<(String, i64, char)> = None;
        for (ci, start, same) in locs {
            let name = &contigs[ci as usize].0;
            let w = genome.window(name, start - BAND, start + l + BAND)?;
            let sq = if same { &q.s } else { &rc_s[qi] };
            if within_edits(sq, &w, q.margin - 1) {
                found = Some((name.clone(), start + 1, if same { '+' } else { '-' }));
                break;
            }
        }
        out[i] = Some(match found {
            Some(other) => Verdict::Fail { other },
            None => Verdict::Pass {
                by_unique_pieces: false,
            },
        });
    }
    Ok(out.into_iter().map(|v| v.expect("set")).collect())
}

/// The certificate's genome: the reference FASTA plus the positions sidecar.
pub(crate) struct FastaGenome<'a> {
    pub path: std::path::PathBuf,
    pub fasta: crate::build_fusion_index::IndexedFasta,
    pub positions: &'a crate::reference_positions::ReferencePositions,
}

impl Genome for FastaGenome<'_> {
    fn primary_contigs(&self) -> Vec<(String, usize)> {
        self.fasta
            .sequences()
            .into_iter()
            .filter(|(n, _)| super::is_primary_contig(n))
            .collect()
    }
    fn reader(&self) -> Result<Box<dyn ContigReader + Send>> {
        Ok(Box::new(FastaReader(
            crate::build_fusion_index::IndexedFasta::open(&self.path)?,
        )))
    }
    fn window(&mut self, name: &str, lo: i64, hi: i64) -> Result<Vec<u8>> {
        let len = self
            .fasta
            .sequences()
            .into_iter()
            .find(|(n, _)| n == name)
            .map(|(_, l)| l as i64)
            .unwrap_or(0);
        let (a, b) = (lo.max(0), hi.min(len));
        let mut mid = if b > a {
            self.fasta.fetch(name, a as usize, (b - 1) as usize)?
        } else {
            Vec::new()
        };
        mid.make_ascii_uppercase();
        let mut w = vec![b'N'; (a - lo).max(0) as usize];
        w.extend_from_slice(&mid);
        w.resize((hi - lo).max(0) as usize, b'N');
        Ok(w)
    }
    fn unique_hits(&mut self, hashes: &[u64]) -> Result<HashMap<u64, (String, u32, bool)>> {
        let hits = self.positions.lookup(hashes)?;
        Ok(hits
            .into_iter()
            .filter_map(|(h, hit)| {
                self.positions
                    .contig_name(hit.chrom_id)
                    .map(|n| (h, (n.to_string(), hit.pos, hit.fwd)))
            })
            .collect())
    }
    fn sample_mod(&self) -> u32 {
        self.positions.sample_mod
    }
}

/// An in-memory genome for tests: uniqueness is counted directly.
#[cfg(test)]
pub(crate) struct MemGenome {
    pub contigs: Vec<(String, Vec<u8>)>,
    pub sample_mod: u32,
}

#[cfg(test)]
impl Genome for MemGenome {
    /// The nuclear primary contigs, by the rule [`FastaGenome`] applies
    /// (`fusions::is_primary_contig`).
    fn primary_contigs(&self) -> Vec<(String, usize)> {
        self.contigs
            .iter()
            .filter(|(n, _)| super::is_primary_contig(n))
            .map(|(n, s)| (n.clone(), s.len()))
            .collect()
    }
    fn reader(&self) -> Result<Box<dyn ContigReader + Send>> {
        struct R(Vec<(String, Vec<u8>)>);
        impl ContigReader for R {
            fn contig(&mut self, name: &str) -> Result<Vec<u8>> {
                Ok(self
                    .0
                    .iter()
                    .find(|(n, _)| n == name)
                    .map(|(_, s)| s.clone())
                    .unwrap_or_default())
            }
        }
        Ok(Box::new(R(self.contigs.clone())))
    }
    fn window(&mut self, name: &str, lo: i64, hi: i64) -> Result<Vec<u8>> {
        let s = self
            .contigs
            .iter()
            .find(|(n, _)| n == name)
            .map(|(_, s)| s.clone())
            .unwrap_or_default();
        Ok((lo..hi)
            .map(|p| {
                if p < 0 || p as usize >= s.len() {
                    b'N'
                } else {
                    s[p as usize]
                }
            })
            .collect())
    }
    fn unique_hits(&mut self, hashes: &[u64]) -> Result<HashMap<u64, (String, u32, bool)>> {
        let want: std::collections::HashSet<u64> = hashes.iter().copied().collect();
        let mut seen: HashMap<u64, (usize, (String, u32, bool))> = HashMap::new();
        for (n, s) in &self.contigs {
            for (h, off, fwd) in kmer_iter_stranded(s, K_UNIQUE) {
                if want.contains(&h) && sampled(h, self.sample_mod) {
                    let e = seen.entry(h).or_insert((0, (n.clone(), off as u32, fwd)));
                    e.0 += 1;
                }
            }
        }
        Ok(seen
            .into_iter()
            .filter(|(_, (c, _))| *c == 1)
            .map(|(h, (_, v))| (h, v))
            .collect())
    }
    fn sample_mod(&self) -> u32 {
        self.sample_mod
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rand_seq(seed: u64, n: usize) -> Vec<u8> {
        let mut x = seed | 1;
        (0..n)
            .map(|_| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                b"ACGT"[(x & 3) as usize]
            })
            .collect()
    }

    fn sub(b: u8) -> u8 {
        match b {
            b'A' => b'G',
            b'G' => b'T',
            b'T' => b'C',
            _ => b'A',
        }
    }

    /// A synthetic repeat with the structure the margins are about: the named locus P carries a
    /// 200 bp element; one other copy differs from it at element positions 19, 71 and 96 (and
    /// nowhere else). A tail S = P[:len] then has a copy within one edit while len <= 71, within
    /// two edits while len <= 96, and none after: the information limits are U_2 = 72 and
    /// U_3 = 97 — the shortest tail unique at margin 2, and at margin 3. The copy sits on a
    /// second contig on the opposite strand so both strands are exercised.
    fn repeat_genome(sample_mod: u32) -> (MemGenome, Vec<u8>, i64) {
        let element = rand_seq(7, 200);
        let mut copy = element.clone();
        for p in [19usize, 71, 96] {
            copy[p] = sub(copy[p]);
        }
        let p0 = 5_000usize;
        let mut chr1 = rand_seq(11, 20_000);
        chr1[p0..p0 + 200].copy_from_slice(&element);
        let mut chr2 = rand_seq(13, 20_000);
        chr2[9_000..9_200].copy_from_slice(&revcomp(&copy));
        (
            MemGenome {
                contigs: vec![("chr1".into(), chr1), ("chr2".into(), chr2)],
                sample_mod,
            },
            element,
            p0 as i64 + 1,
        )
    }

    fn verdict(g: &mut MemGenome, el: &[u8], p_pos: i64, len: usize, m: usize) -> Verdict {
        let q = CertQuery {
            s: el[..len].to_vec(),
            p_chrom: "chr1".into(),
            p_pos,
            p_strand: '+',
            margin: m,
        };
        certify(g, &[q], 2).unwrap().remove(0)
    }

    /// Audit 7 D4-2: a genome with no nuclear primary contig (every name outside chr1-22, X, Y
    /// and 1-22, X, Y) gives the seed scan nothing to scan, and every route-2 tail used to PASS
    /// on an empty search. The certificate refuses instead, with the sidecar builder's wording.
    #[test]
    fn a_genome_without_primary_contigs_is_refused_not_passed() {
        let (g, el, p) = repeat_genome(u32::MAX);
        let mut renamed = MemGenome {
            contigs: g
                .contigs
                .into_iter()
                .enumerate()
                .map(|(i, (_, s))| (format!("scaffold_{}", i + 1), s))
                .collect(),
            sample_mod: u32::MAX,
        };
        assert!(renamed.primary_contigs().is_empty());
        let q = CertQuery {
            s: el[..150].to_vec(),
            p_chrom: "scaffold_1".into(),
            p_pos: p,
            p_strand: '+',
            margin: 2,
        };
        let e = certify(&mut renamed, &[q], 2)
            .expect_err("an empty primary set must not certify")
            .to_string();
        assert!(e.contains("no primary contigs"), "{e}");
    }

    #[test]
    fn a_tail_is_unique_at_margin_m_exactly_from_its_information_limit_u_m() {
        // Sample-mod large enough that no piece is listed: the seed scan decides every length,
        // as it does for a repeat-derived tail.
        let (mut g, el, p) = repeat_genome(u32::MAX);
        for len in [30usize, 60, 71] {
            assert!(
                matches!(verdict(&mut g, &el, p, len, 2), Verdict::Fail { .. }),
                "len {len} m 2"
            );
        }
        for len in [72usize, 73, 90, 96] {
            assert_eq!(
                verdict(&mut g, &el, p, len, 2),
                Verdict::Pass {
                    by_unique_pieces: false
                },
                "len {len} m 2"
            );
        }
        for len in [72usize, 90, 96] {
            assert!(
                matches!(verdict(&mut g, &el, p, len, 3), Verdict::Fail { .. }),
                "len {len} m 3"
            );
        }
        for len in [97usize, 98, 150] {
            assert!(verdict(&mut g, &el, p, len, 3).is_pass(), "len {len} m 3");
        }
        // The copy it reports is the planted one, on the opposite strand.
        match verdict(&mut g, &el, p, 71, 2) {
            Verdict::Fail { other } => {
                assert_eq!(other.0, "chr2");
                assert_eq!(other.2, '-');
            }
            v => panic!("{v:?}"),
        }
    }

    #[test]
    fn a_tail_read_from_the_minus_strand_certifies_the_same() {
        let (mut g, el, p) = repeat_genome(u32::MAX);
        // The same locus, named from the other side: S = revcomp of the element, S[0] at the
        // element's last base.
        let rc = revcomp(&el);
        let q = |len: usize, m: usize| CertQuery {
            s: rc[..len].to_vec(),
            p_chrom: "chr1".into(),
            p_pos: p + 199,
            p_strand: '-',
            margin: m,
        };
        // rc[..len] covers element positions 200-len..200; the copy's differences at 96, 71, 19
        // enter at len 104, 129 and 181: one edit up to 128, two up to 180, three from 181.
        let v = certify(
            &mut g,
            &[q(103, 2), q(129, 2), q(128, 2), q(181, 3), q(180, 3)],
            2,
        )
        .unwrap();
        assert!(matches!(v[0], Verdict::Fail { .. }), "{v:?}");
        assert!(v[1].is_pass(), "{v:?}");
        assert!(matches!(v[2], Verdict::Fail { .. }), "{v:?}");
        assert!(v[3].is_pass(), "{v:?}");
        assert!(matches!(v[4], Verdict::Fail { .. }), "{v:?}");
    }

    #[test]
    fn unique_pieces_prove_a_unique_tail_without_a_scan() {
        // Every k-mer listed (sample-mod 1): a tail of unique sequence has disjoint unique pieces
        // at P, so route 1 decides it without a scan.
        let (mut g, el, p) = repeat_genome(1);
        let unique_tail = g.contigs[0].1[1_000..1_120].to_vec();
        let q = CertQuery {
            s: unique_tail,
            p_chrom: "chr1".into(),
            p_pos: 1_001,
            p_strand: '+',
            margin: 3,
        };
        let v = certify(&mut g, &[q], 2).unwrap();
        assert_eq!(
            v[0],
            Verdict::Pass {
                by_unique_pieces: true
            }
        );
        // The repeat element: its 23-mers are unique only where they cover one of the copy's
        // differing bases, so a unique piece exists only for each difference. The routes agree
        // with the scan-only verdicts of the test above at every length.
        let (mut g0, _, _) = repeat_genome(u32::MAX);
        for (len, m) in [(71usize, 2usize), (72, 2), (96, 3), (97, 3), (140, 3)] {
            assert_eq!(
                verdict(&mut g, &el, p, len, m).is_pass(),
                verdict(&mut g0, &el, p, len, m).is_pass(),
                "len {len} m {m}"
            );
        }
    }

    #[test]
    fn an_indel_copy_is_found_and_high_copy_and_short_tails_are_refused() {
        let el = rand_seq(21, 120);
        let mut copy = el.clone();
        copy.remove(60); // one deletion
        let mut chr1 = rand_seq(22, 10_000);
        chr1[2_000..2_120].copy_from_slice(&el);
        chr1[6_000..6_119].copy_from_slice(&copy);
        let mut g = MemGenome {
            contigs: vec![("chr1".into(), chr1)],
            sample_mod: u32::MAX,
        };
        let q = |len: usize, m: usize| CertQuery {
            s: el[..len].to_vec(),
            p_chrom: "chr1".into(),
            p_pos: 2_001,
            p_strand: '+',
            margin: m,
        };
        let v = certify(&mut g, &[q(120, 2), q(30, 3)], 1).unwrap();
        assert_eq!(
            v[0],
            Verdict::Fail {
                other: ("chr1".into(), 6_001, '+')
            }
        );
        assert_eq!(v[1], Verdict::ShortForMargin);

        // A poly-A tail: every seed occurs everywhere.
        let mut chr = rand_seq(23, 5_000);
        for _ in 0..3_000 {
            chr.extend_from_slice(&[b'A'; 60]);
            chr.extend_from_slice(&rand_seq(chr.len() as u64, 5));
        }
        let mut g = MemGenome {
            contigs: vec![("chr1".into(), chr)],
            sample_mod: u32::MAX,
        };
        let v = certify(
            &mut g,
            &[CertQuery {
                s: vec![b'A'; 50],
                p_chrom: "chr1".into(),
                p_pos: 5_001,
                p_strand: '+',
                margin: 2,
            }],
            3,
        )
        .unwrap();
        assert!(matches!(v[0], Verdict::HighCopy { .. }), "{v:?}");
    }

    #[test]
    fn banded_distance_counts_substitutions_and_indels() {
        let s = rand_seq(3, 40);
        let pad = |x: &[u8]| [b"GGG".as_slice(), x, b"TTT"].concat();
        assert!(within_edits(&s, &pad(&s), 0));
        let mut one = s.clone();
        one[10] = sub(one[10]);
        assert!(!within_edits(&s, &pad(&one), 0));
        assert!(within_edits(&s, &pad(&one), 1));
        let mut del = s.clone();
        del.remove(20);
        assert!(within_edits(&s, &pad(&del), 1));
        let mut two = one.clone();
        two.insert(30, b'A');
        assert!(!within_edits(&s, &pad(&two), 1));
        assert!(within_edits(&s, &pad(&two), 2));
    }
}
