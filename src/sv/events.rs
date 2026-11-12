//! Junction rows -> events: clustering, support, repeat context, call and tier.
//!
//! Clustering. A junction read reports (gene, a, b, inserted bases). `shift` (the diagonal
//! difference) is exact whatever the sequencing errors near the junction, while a, b and the
//! insertion move when an error sits at the junction. Rows are grouped by (gene, class, shift),
//! the class (tandem duplication, deletion, insertion, deletion-insertion) read off each row by
//! `row_kind`, then by single linkage on |a - a'| <= 5 OR |b - b'| <= 5 among the distinct
//! (a, b) forms (an error next to the junction moves one end, not both). An event is represented
//! by its most common exact form.
//!
//! Support. `molecules` = distinct read names; `footprints` = distinct molecule starts, a
//! molecule's start being the diagonal (genomic position of the normalised read's first base) of
//! its leftmost junction read — fixed by the read's own k-mers, never by an alignment. Independent
//! molecules of one allele start at many places; copies of one molecule share a start.
//!
//! Repeat context (rule v3). A duplication whose segment already sits next to a copy of itself in
//! the reference is the expansion of an existing tandem array (homopolymer / STR / VNTR length
//! allele, or slippage on one): `repeat_expansion`, never a call (`PASS`, or `ITD` under
//! `--w5-compat`). Slippage and unequal exchange need an existing repeat; a de novo duplication
//! of unique sequence does not. The same rule reads a deletion's deleted segment (a contraction
//! of an array) and an insertion's inserted bases (units added to the array beside it); a
//! deletion-insertion is never `repeat_expansion`.
//!
//! Ported from W5's prototype, which called tandem duplications only; that mode (TD only, no
//! minimum length) is the hidden, test-only `--w5-compat` (`compat` below), not the default.

use std::collections::{BTreeMap, HashMap, HashSet};

use anyhow::Result;

use super::annotate::{Annotation, Kind, Transcripts};
use super::scan::Jump;
use crate::build_fusion_index::IndexedFasta;

/// |a - a'| or |b - b'| within this many bases links two forms of one event.
const LINK_BP: i64 = 5;
/// Periods tried by the repeat rule's periodic test (VNTR units are at most a few hundred bp).
const PERIOD_MAX: usize = 500;

#[derive(Clone, Debug)]
pub(crate) struct Event {
    pub gene: usize,
    pub kind: Kind,
    pub chrom: String,
    pub a1: i64,
    pub b1: i64,
    pub ins_seq: String,
    pub shift: i64,
    pub molecules: usize,
    pub footprints: usize,
    pub reads: usize,
    pub fragments_both_reads: usize,
    pub rep_reads: usize,
    pub min_flank_median: i64,
    pub repeat_context: bool,
    pub ann: Option<Annotation>,
    pub call: &'static str,
    pub tier: &'static str,
}

impl Event {
    pub(crate) fn dup_len(&self) -> i64 {
        self.b1 - self.a1 + 1
    }

    /// Length of the event: duplicated, deleted or inserted bases; for a deletion-insertion the
    /// larger of the two.
    pub(crate) fn sv_len(&self) -> i64 {
        let ins = self.ins_seq.len() as i64;
        match self.kind {
            Kind::Dup => self.dup_len(),
            Kind::Del => -self.dup_len(),
            Kind::Ins => ins,
            Kind::Complex => (-self.dup_len()).max(ins),
        }
    }
}

/// The class of one junction row: `dup = b - a + 1` and the inserted bases decide it.
pub(crate) fn row_kind(j: &Jump) -> Kind {
    let dup = j.b1 - j.a1 + 1;
    if dup >= 1 {
        Kind::Dup
    } else if j.ins_seq.is_empty() {
        Kind::Del
    } else if dup == 0 {
        Kind::Ins
    } else {
        Kind::Complex
    }
}

fn kind_order(k: Kind) -> u8 {
    match k {
        Kind::Dup => 0,
        Kind::Del => 1,
        Kind::Ins => 2,
        Kind::Complex => 3,
    }
}

fn find(parent: &mut [usize], mut x: usize) -> usize {
    while parent[x] != x {
        parent[x] = parent[parent[x]];
        x = parent[x];
    }
    x
}

/// numpy's median of integers, truncated toward zero the way `int(np.median(..))` is.
fn median_trunc(v: &mut [i64]) -> i64 {
    v.sort_unstable();
    let n = v.len();
    if n % 2 == 1 {
        v[n / 2]
    } else {
        let m = (v[n / 2 - 1] + v[n / 2]) as f64 / 2.0;
        m.trunc() as i64
    }
}

/// Cluster junction rows into events (support only; no calls yet). Rows are grouped by
/// (gene, class, shift). `compat` keeps the prototype's tandem duplications only.
pub(crate) fn cluster(
    jumps: &[Jump],
    chrom_of: impl Fn(usize) -> String,
    compat: bool,
) -> Vec<Event> {
    let mut by_key: BTreeMap<(usize, u8, i64), (Kind, Vec<usize>)> = BTreeMap::new();
    for (i, j) in jumps.iter().enumerate() {
        let k = row_kind(j);
        if compat && k != Kind::Dup {
            continue;
        }
        by_key
            .entry((j.gene, kind_order(k), j.shift))
            .or_insert((k, Vec::new()))
            .1
            .push(i);
    }
    let mut events = Vec::new();
    for ((gene, _, shift), (kind, rows)) in by_key {
        let forms: Vec<(i64, i64)> = {
            let s: std::collections::BTreeSet<(i64, i64)> =
                rows.iter().map(|&i| (jumps[i].a1, jumps[i].b1)).collect();
            s.into_iter().collect()
        };
        let mut parent: Vec<usize> = (0..forms.len()).collect();
        for coord in 0..2 {
            let key = |i: usize| if coord == 0 { forms[i].0 } else { forms[i].1 };
            let mut order: Vec<usize> = (0..forms.len()).collect();
            order.sort_by_key(|&i| (key(i), i));
            for w in order.windows(2) {
                if key(w[1]) - key(w[0]) <= LINK_BP {
                    let (ru, rv) = (find(&mut parent, w[0]), find(&mut parent, w[1]));
                    parent[ru] = rv;
                }
            }
        }
        let form_ix: HashMap<(i64, i64), usize> =
            forms.iter().enumerate().map(|(i, f)| (*f, i)).collect();
        let mut groups: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
        for &i in &rows {
            let r = find(&mut parent, form_ix[&(jumps[i].a1, jumps[i].b1)]);
            groups.entry(r).or_default().push(i);
        }
        for (_, sub) in groups {
            // Representative: the most common exact form; ties to the smallest (a, b, ins) so
            // the choice never depends on sort stability.
            let mut forms_n: BTreeMap<(i64, i64, &str), usize> = BTreeMap::new();
            for &i in &sub {
                *forms_n
                    .entry((jumps[i].a1, jumps[i].b1, jumps[i].ins_seq.as_str()))
                    .or_default() += 1;
            }
            // A group always holds at least one row; an empty one has nothing to report.
            let Some((&(a1, b1, ins), &nrep)) = forms_n
                .iter()
                .max_by(|x, y| x.1.cmp(y.1).then_with(|| y.0.cmp(x.0)))
            else {
                continue;
            };
            let mut reads_of: BTreeMap<&str, HashSet<u8>> = BTreeMap::new();
            let mut start_of: BTreeMap<&str, i64> = BTreeMap::new();
            for &i in &sub {
                let j = &jumps[i];
                reads_of.entry(j.qname.as_str()).or_default().insert(j.read);
                let s = start_of.entry(j.qname.as_str()).or_insert(j.d1);
                *s = (*s).min(j.d1);
            }
            let footprints: HashSet<i64> = start_of.values().copied().collect();
            let mut flanks: Vec<i64> = sub
                .iter()
                .map(|&i| jumps[i].lflank.min(jumps[i].rflank) as i64)
                .collect();
            events.push(Event {
                gene,
                kind,
                chrom: chrom_of(gene),
                a1,
                b1,
                ins_seq: ins.to_string(),
                shift,
                molecules: reads_of.len(),
                footprints: footprints.len(),
                reads: sub.len(),
                fragments_both_reads: reads_of.values().filter(|r| r.len() == 2).count(),
                rep_reads: nrep,
                min_flank_median: median_trunc(&mut flanks),
                repeat_context: false,
                ann: None,
                call: "",
                tier: "",
            });
        }
    }
    events
}

/// Hamming allowance for "this adjacent sequence is a copy of the S-base block": exact for
/// S <= 9; otherwise min(m_alpha, floor(0.2 S)), m_alpha being the largest m whose chance of a
/// copy that close on either side of a unique segment is <= 1e-4.
pub(crate) fn m_allow(s: usize) -> usize {
    if s <= 9 {
        return 0;
    }
    let cap = s / 5;
    if s > 40 {
        return cap; // m_alpha(S) >= floor(0.2 S) for every S >= 12
    }
    // 2 * sum_{j<=k} C(S, j) 3^j / 4^S <= 1e-4, in exact integers.
    let four_s: u128 = 1u128 << (2 * s);
    let (mut acc, mut ma, mut c, mut p3): (u128, usize, u128, u128) = (0, 0, 1, 1);
    for k in 0..=s {
        if k > 0 {
            c = c * (s - k + 1) as u128 / k as u128;
            p3 *= 3;
        }
        acc += c * p3;
        if 2 * acc * 10_000 <= four_s {
            ma = k;
        } else {
            break;
        }
    }
    ma.min(cap)
}

fn ham(x: &[u8], y: &[u8]) -> usize {
    x.iter().zip(y).filter(|(p, q)| p != q).count() + x.len().abs_diff(y.len())
}

fn ham_le(x: &[u8], y: &[u8], cap: usize) -> bool {
    let mut n = 0;
    for (p, q) in x.iter().zip(y) {
        if p != q {
            n += 1;
            if n > cap {
                return false;
            }
        }
    }
    n + x.len().abs_diff(y.len()) <= cap
}

/// Python-style half-open fetch `[lo, hi)` in 0-based coordinates, `lo` clamped at 0.
fn fetch(fa: &mut IndexedFasta, chrom: &str, lo: i64, hi: i64) -> Result<Vec<u8>> {
    let lo = lo.max(0);
    if hi <= lo {
        return Ok(Vec::new());
    }
    Ok(fa
        .fetch(chrom, lo as usize, (hi - 1) as usize)?
        .to_ascii_uppercase())
}

/// Rule v3: true if the event only changes the copy number of a tandem array already in the
/// reference. `a`, `b` are 1-based inclusive.
pub(crate) fn repeat_context_v3(
    fa: &mut IndexedFasta,
    chrom: &str,
    a: i64,
    b: i64,
    ins: &str,
) -> Result<bool> {
    let l = (b - a + 1) as usize;
    let d = fetch(fa, chrom, a - 1, b)?;
    let ins = ins.as_bytes();
    let br: Vec<u8> = ins.iter().chain(d.iter()).copied().collect();
    let bl: Vec<u8> = d.iter().chain(ins.iter()).copied().collect();
    let s = br.len();
    let right = fetch(fa, chrom, b, b + s as i64)?;
    let left = fetch(fa, chrom, a - 1 - s as i64, a - 1)?;
    if ham(&br, &right) <= m_allow(s) || ham(&bl, &left) <= m_allow(s) {
        return Ok(true);
    }
    for p in 1..=(l / 2).min(PERIOD_MAX) {
        if ham_le(&d[p..], &d[..l - p], m_allow(l - p)) {
            let nxt = fetch(fa, chrom, b, b + p as i64)?;
            let prv = fetch(fa, chrom, a - 1 - p as i64, a - 1)?;
            return Ok(ham(&nxt, &d[..p]) <= m_allow(p) || ham(&prv, &d[l - p..]) <= m_allow(p));
        }
    }
    Ok(false)
}

/// Rule v3 for an insertion of `ins` between reference bases `b` and `b + 1` (1-based `b`):
/// true if the inserted sequence adds units to a tandem array already there — it copies the
/// adjacent reference on either side, or it is periodic and the reference continues its period.
pub(crate) fn repeat_context_ins(
    fa: &mut IndexedFasta,
    chrom: &str,
    b: i64,
    ins: &str,
) -> Result<bool> {
    let i = ins.as_bytes();
    let s = i.len();
    if s == 0 {
        return Ok(false);
    }
    let right = fetch(fa, chrom, b, b + s as i64)?;
    let left = fetch(fa, chrom, b - s as i64, b)?;
    if ham(i, &right) <= m_allow(s) || ham(i, &left) <= m_allow(s) {
        return Ok(true);
    }
    for p in 1..=(s / 2).min(PERIOD_MAX) {
        if ham_le(&i[p..], &i[..s - p], m_allow(s - p)) {
            let nxt = fetch(fa, chrom, b, b + p as i64)?;
            let prv = fetch(fa, chrom, b - p as i64, b)?;
            return Ok(ham(&nxt, &i[..p]) <= m_allow(p) || ham(&prv, &i[s - p..]) <= m_allow(p));
        }
    }
    Ok(false)
}

/// Floor, minimum length, repeat context, annotation, call and tier.
///
/// `compat` reproduces the prototype: no minimum length, W5's frame, and the called value `ITD`.
/// Otherwise events shorter than `min_len` are `below_min_len` and a called event is `PASS`.
pub(crate) fn call(
    events: &mut [Event],
    fa: &mut IndexedFasta,
    tx: &Transcripts,
    gene_names: &[String],
    min_footprints: usize,
    min_len: i64,
    compat: bool,
) -> Result<()> {
    for e in events.iter_mut() {
        let supported = e.footprints >= min_footprints;
        let long_enough = compat || e.sv_len() >= min_len;
        let ins_len = e.ins_seq.len() as i64;
        if supported && long_enough {
            e.repeat_context = match e.kind {
                Kind::Dup => repeat_context_v3(fa, &e.chrom, e.a1, e.b1, &e.ins_seq)?,
                // the deleted segment is b+1 ..= a-1
                Kind::Del => repeat_context_v3(fa, &e.chrom, e.b1 + 1, e.a1 - 1, "")?,
                Kind::Ins => repeat_context_ins(fa, &e.chrom, e.b1, &e.ins_seq)?,
                Kind::Complex => false,
            };
            let g = &gene_names[e.gene];
            e.ann = Some(match e.kind {
                Kind::Dup => tx.annotate(g, Kind::Dup, e.a1, e.b1, ins_len, compat),
                Kind::Del | Kind::Complex => {
                    tx.annotate(g, e.kind, e.b1 + 1, e.a1 - 1, ins_len, compat)
                }
                Kind::Ins => tx.annotate(g, Kind::Ins, e.b1, e.a1, ins_len, compat),
            });
        }
        e.call = if !supported {
            "below_floor"
        } else if !long_enough {
            "below_min_len"
        } else if e.repeat_context {
            "repeat_expansion"
        } else if compat {
            "ITD"
        } else {
            "PASS"
        };
        e.tier = if e.call != "ITD" && e.call != "PASS" {
            ""
        } else {
            match &e.ann {
                Some(a)
                    if (a.region == "exonic" || a.region == "exon+intron") && a.coding_bp > 0 =>
                {
                    "coding"
                }
                _ => "noncoding",
            }
        };
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn m_allow_matches_the_prototype_at_its_breakpoints() {
        assert_eq!(m_allow(9), 0);
        assert_eq!(m_allow(41), 8);
        assert_eq!(m_allow(100), 20);
        // below 41 the chance bound or the 0.2 S cap, whichever is smaller
        for s in 10..=40 {
            assert!(m_allow(s) <= s / 5);
        }
    }

    #[test]
    fn median_truncates_like_int_of_numpy_median() {
        assert_eq!(median_trunc(&mut [1, 2]), 1);
        assert_eq!(median_trunc(&mut [3, 1, 2]), 2);
        assert_eq!(median_trunc(&mut [4, 7]), 5);
    }
}
