//! Allele fraction of an event, from k-mer molecule counts; no alignment is read.
//!
//! For every called event three kinds of 23-mer are chosen from the reference:
//!
//! - **junction** (alt only): the k-mers across the join, `[22 bases ending at b] + inserted +
//!   [22 bases starting at a]`, each with at least 8 bases on either side, kept only when the
//!   reference k-mer filter says they are absent from the genome;
//! - **boundary / reference-only**, genome-unique panel k-mers across `b | b+1` (the "right"
//!   set) and across `a-1 | a` (the "left" set), each with at least 8 bases either side;
//! - **span** (DUP of at most 21 bases with its insertion, INS): reference k-mers across the whole
//!   event, which the alt allele cannot contain.
//!
//! A second pass over the BAM counts distinct fragments (read names) carrying any k-mer of each
//! set. The estimator depends on what the reference k-mers mean for the class:
//!
//! - **DUP**: in the alt allele the two boundaries are copy 2's end and copy 1's start, so they
//!   occur once per allele and count the local depth: `AF = J / max(left, right)`; the larger
//!   boundary because every disturbance (a nearby variant, an error hotspot) only lowers a
//!   genome-unique k-mer's count. Both boundary sets must exist. For short events the span set is
//!   reference-only: `AF_span = J / (J + span)`.
//! - **DEL, COMPLEX**: both boundaries enter the deleted segment, so they are reference-only:
//!   `AF = J / (J + max(left, right))`.
//! - **INS**: the span set across `b | a` is reference-only: `AF = J / (J + span)`.
//!
//! An AF above 1, or a set that has no k-mers, gives NA with the reason; two DUP estimators that
//! disagree by more than 0.2 are flagged. `compat` reproduces W5's prototype (one boundary set
//! suffices; no NA above 1).

use std::collections::{HashMap, HashSet};
use std::path::Path;

use anyhow::Result;
use rust_htslib::bam::{self, Read};

use super::annotate::Kind;
use super::events::Event;
use super::index::{SvIndex, K};
use crate::build_fusion_index::IndexedFasta;
use crate::reference_kmers::ReferenceKmers;

/// Bases each junction or boundary k-mer must have on either side of the join.
const SIDE_MIN: usize = 8;

#[derive(Clone, Debug, Default)]
pub(crate) struct AlleleFraction {
    pub n_junction: usize,
    pub n_left: usize,
    pub n_right: usize,
    pub n_span: usize,
    pub junction: usize,
    pub left: usize,
    pub right: usize,
    pub span: usize,
    pub af: Option<f64>,
    pub method: &'static str,
    pub note: String,
}

#[derive(Clone, Copy, PartialEq, Eq, Hash)]
enum Tag {
    Junction,
    Left,
    Right,
    Span,
}

fn fetch(fa: &mut IndexedFasta, chrom: &str, lo: i64, hi: i64) -> Result<Vec<u8>> {
    let lo = lo.max(0);
    if hi <= lo {
        return Ok(Vec::new());
    }
    Ok(fa
        .fetch(chrom, lo as usize, (hi - 1) as usize)?
        .to_ascii_uppercase())
}

fn canon_of(s: &[u8]) -> Option<u64> {
    crate::kmer::kmer_iter(s, K)
        .next()
        .filter(|_| s.len() == K)
        .map(|(c, _)| c)
}

/// The k-mer sets of one event (canonical codes), before genome filtering of the junction set.
fn sets(
    e: &Event,
    fa: &mut IndexedFasta,
    idx: &SvIndex,
    rk: &ReferenceKmers,
) -> Result<HashMap<Tag, Vec<u64>>> {
    let (a0, b0) = (e.a1 - 1, e.b1 - 1);
    let ins = e.ins_seq.as_bytes();
    let unique = |c: &u64| idx.table.get(*c).is_some();
    let kmers_at = |w: &[u8], starts: std::ops::Range<usize>| -> Vec<u64> {
        starts
            .filter(|&s| s + K <= w.len())
            .filter_map(|s| canon_of(&w[s..s + K]))
            .collect()
    };
    let mut out: HashMap<Tag, Vec<u64>> = HashMap::new();
    // junction: 22 bases ending at b, the insertion, 22 bases starting at a
    let left = fetch(fa, &e.chrom, b0 - 21, b0 + 1)?;
    let right = fetch(fa, &e.chrom, a0, a0 + 22)?;
    let alt: Vec<u8> = [&left[..], ins, &right[..]].concat();
    let j: Vec<u64> = kmers_at(&alt, (SIDE_MIN - 1 + ins.len())..(K - SIDE_MIN))
        .into_iter()
        .filter(|c| !rk.contains(*c))
        .collect();
    out.insert(Tag::Junction, j);
    let l = e.dup_len();
    // across b | b+1 and across a-1 | a, at least SIDE_MIN bases either side
    let wr = fetch(fa, &e.chrom, b0 - 21, b0 + 23)?;
    let wl = fetch(fa, &e.chrom, a0 - 22, a0 + 22)?;
    let (mut r, mut lft): (Vec<u64>, Vec<u64>) = (Vec::new(), Vec::new());
    for s in (SIDE_MIN - 1)..(K - SIDE_MIN) {
        // DUP: inside the duplicated segment only (both copies end/start with it)
        let r_ok = e.kind != Kind::Dup || 22 - s as i64 <= l;
        let l_ok = e.kind != Kind::Dup || (s as i64) < l;
        if r_ok && s + K <= wr.len() {
            if let Some(c) = canon_of(&wr[s..s + K]) {
                r.push(c);
            }
        }
        if l_ok && s + K <= wl.len() {
            if let Some(c) = canon_of(&wl[s..s + K]) {
                lft.push(c);
            }
        }
    }
    if e.kind != Kind::Ins {
        out.insert(Tag::Right, r.iter().copied().filter(unique).collect());
        out.insert(Tag::Left, lft.into_iter().filter(unique).collect());
    }
    // span: reference k-mers the alt allele cannot contain
    let span: Vec<u64> = match e.kind {
        Kind::Dup if l + ins.len() as i64 <= 21 => {
            let w = fetch(fa, &e.chrom, a0 - 22, b0 + 23)?;
            let a: Vec<u8> = [
                fetch(fa, &e.chrom, a0 - 22, b0 + 1)?,
                ins.to_vec(),
                fetch(fa, &e.chrom, a0, b0 + 23)?,
            ]
            .concat();
            let akm: HashSet<u64> = crate::kmer::kmer_iter(&a, K).map(|(c, _)| c).collect();
            crate::kmer::kmer_iter(&w, K)
                .map(|(c, _)| c)
                .filter(|c| !akm.contains(c))
                .filter(unique)
                .collect()
        }
        Kind::Ins => r.into_iter().filter(unique).collect(),
        _ => Vec::new(),
    };
    out.insert(Tag::Span, span);
    Ok(out)
}

/// Estimate the allele fraction of every called event with one more pass over `bam`.
pub(crate) fn estimate(
    events: &[Event],
    called: &[usize],
    bam_path: &Path,
    reference: &Path,
    fa: &mut IndexedFasta,
    idx: &SvIndex,
    rk: &ReferenceKmers,
    compat: bool,
) -> Result<HashMap<usize, AlleleFraction>> {
    // k-mer -> the (event, tag) sets it belongs to
    let mut member: HashMap<u64, Vec<(usize, Tag)>> = HashMap::new();
    let mut sizes: HashMap<(usize, Tag), usize> = HashMap::new();
    for &ei in called {
        for (tag, ks) in sets(&events[ei], fa, idx, rk)? {
            sizes.insert((ei, tag), ks.len());
            for k in ks {
                member.entry(k).or_default().push((ei, tag));
            }
        }
    }
    let mut mols: HashMap<(usize, Tag), HashSet<u64>> = HashMap::new();
    if !member.is_empty() {
        // A CRAM decodes with --reference (`reads_input`, audit 6 C6-029).
        let mut bam = crate::reads_input::open(bam_path, Some(reference))?;
        let mut rec = bam::Record::new();
        while let Some(r) = bam.read(&mut rec) {
            r?;
            // The default policy, as the SV scan (no --keep-duplicate-flagged here).
            if !crate::read_policy::ReadPolicy::default().is_calling_read(rec.flags()) {
                continue;
            }
            let seq = rec.seq().as_bytes();
            let mut hit: HashSet<(usize, Tag)> = HashSet::new();
            for (c, _) in crate::kmer::kmer_iter(&seq, K) {
                if let Some(v) = member.get(&c) {
                    hit.extend(v.iter().copied());
                }
            }
            if hit.is_empty() {
                continue;
            }
            let q = fnv(rec.qname());
            for h in hit {
                mols.entry(h).or_default().insert(q);
            }
        }
    }
    let n = |ei: usize, t: Tag| sizes.get(&(ei, t)).copied().unwrap_or(0);
    let m = |ei: usize, t: Tag| mols.get(&(ei, t)).map_or(0, |s| s.len());
    let mut out = HashMap::new();
    for &ei in called {
        let e = &events[ei];
        let mut a = AlleleFraction {
            n_junction: n(ei, Tag::Junction),
            n_left: n(ei, Tag::Left),
            n_right: n(ei, Tag::Right),
            n_span: n(ei, Tag::Span),
            junction: m(ei, Tag::Junction),
            left: m(ei, Tag::Left),
            right: m(ei, Tag::Right),
            span: m(ei, Tag::Span),
            ..Default::default()
        };
        estimate_one(e.kind, &mut a, compat);
        out.insert(ei, a);
    }
    Ok(out)
}

fn ratio(x: usize, y: usize) -> Option<f64> {
    (y > 0).then(|| x as f64 / y as f64)
}

fn estimate_one(kind: Kind, a: &mut AlleleFraction, compat: bool) {
    let jn = a.n_junction > 0;
    let depth_b = a.left.max(a.right);
    match kind {
        Kind::Dup => {
            let boundary_ok = jn
                && if compat {
                    a.n_left > 0 || a.n_right > 0
                } else {
                    a.n_left > 0 && a.n_right > 0
                };
            let af_b = if boundary_ok {
                ratio(a.junction, depth_b)
            } else {
                None
            };
            let af_s = if jn && a.n_span > 0 {
                ratio(a.junction, a.junction + a.span)
            } else {
                None
            };
            let (af, method) = match (af_b, af_s) {
                (Some(x), _) => (Some(x), "junction/boundary"),
                (None, Some(y)) => (Some(y), "junction/span"),
                _ => (None, ""),
            };
            a.af = af;
            a.method = method;
            if let (Some(x), Some(y)) = (af_b, af_s) {
                if (x - y).abs() > 0.2 && !compat {
                    a.note = format!(
                        "estimators disagree: junction/boundary {x:.3}, junction/span {y:.3}"
                    );
                }
            }
            if af.is_none() {
                a.note = if !jn {
                    "no genome-absent junction k-mer".into()
                } else if !boundary_ok && a.n_span == 0 {
                    "a boundary k-mer set is empty".into()
                } else {
                    "no molecules at the boundaries".into()
                };
            }
        }
        Kind::Del | Kind::Complex => {
            if jn && (a.n_left > 0 || a.n_right > 0) {
                a.af = ratio(a.junction, a.junction + depth_b);
                a.method = "junction/(junction+reference)";
            } else {
                a.note = if jn {
                    "no reference-only k-mer".into()
                } else {
                    "no genome-absent junction k-mer".into()
                };
            }
        }
        Kind::Ins => {
            if jn && a.n_span > 0 {
                a.af = ratio(a.junction, a.junction + a.span);
                a.method = "junction/(junction+reference)";
            } else {
                a.note = if jn {
                    "no reference-only k-mer".into()
                } else {
                    "no genome-absent junction k-mer".into()
                };
            }
        }
    }
    if !compat {
        if let Some(x) = a.af {
            if x > 1.0 {
                a.note = format!("AF {x:.3} > 1: the reference k-mers undercount the local depth");
                a.af = None;
            }
        }
    }
}

fn fnv(b: &[u8]) -> u64 {
    let mut h: u64 = 0xcbf29ce484222325;
    for &x in b {
        h ^= x as u64;
        h = h.wrapping_mul(0x100000001b3);
    }
    h
}

#[cfg(test)]
mod tests {
    use super::*;

    fn af(
        j: usize,
        l: usize,
        r: usize,
        s: usize,
        nl: usize,
        nr: usize,
        ns: usize,
    ) -> AlleleFraction {
        AlleleFraction {
            n_junction: 8,
            n_left: nl,
            n_right: nr,
            n_span: ns,
            junction: j,
            left: l,
            right: r,
            span: s,
            ..Default::default()
        }
    }

    #[test]
    fn a_duplication_divides_by_the_larger_boundary() {
        let mut a = af(1156, 12, 2512, 0, 4, 8, 0);
        estimate_one(Kind::Dup, &mut a, false);
        assert!((a.af.unwrap() - 0.4602).abs() < 1e-3);
    }

    #[test]
    fn a_missing_boundary_set_is_na_except_in_compat_mode() {
        let mut a = af(262, 158, 0, 0, 5, 0, 0);
        estimate_one(Kind::Dup, &mut a, false);
        assert!(a.af.is_none(), "{a:?}");
        let mut c = af(262, 158, 0, 0, 5, 0, 0);
        estimate_one(Kind::Dup, &mut c, true);
        assert!(
            (c.af.unwrap() - 1.658).abs() < 1e-3,
            "the prototype's DGCR8 value"
        );
    }

    #[test]
    fn a_deletion_divides_by_junction_plus_reference() {
        let mut a = af(50, 40, 50, 0, 8, 8, 0);
        estimate_one(Kind::Del, &mut a, false);
        assert!((a.af.unwrap() - 0.5).abs() < 1e-9);
    }
}
