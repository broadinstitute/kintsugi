//! The in-read route: junctions read off a read's own k-mer diagonals.
//!
//! Every record is a bag of bases: its SEQ is read, never its CIGAR, position, MAPQ or SA tag,
//! and records are never selected by region. Flags consulted: 0x100/0x800 (skip the extra copies
//! an aligner writes of one read), 0x200/0x400 (skip QC-fail and duplicate records: the default
//! `read_policy`, with no `--keep-duplicate-flagged` here) and 0x40 (which of the pair's reads
//! this is). The read name is an opaque molecule key.
//!
//! A read's genome-unique gene k-mers each carry a genomic position, so each lies on a DIAGONAL
//! (position minus read offset, with the read normalised to the gene's reference strand). A read
//! from reference sequence lies on one diagonal. A read crossing a tandem duplication lies on two,
//! the position jumping BACKWARD by the duplicated length; a forward jump is a deletion. Ungapped
//! base-level extension of each diagonal against the gene body finds the junction, any
//! non-templated bases inserted at it, and microhomology, resolved leftmost.
//!
//! Ported from W5's prototype scanner; the counters and junction rows are meant to match it.

use std::collections::HashMap;
use std::io::Write;

use anyhow::Result;
use rust_htslib::bam::{self, Read};

use super::index::{Gene, SvIndex, K};

const MIN_RUN: usize = 3; // k-mer hits a diagonal needs before it counts as a run
const REF_MAX_MM: usize = 2; // fast path: a one-diagonal read with <= this many mismatches is reference
const RESUME: usize = 8; // extension: a mismatch followed by this many matches is an error, not a junction
const TAIL_MIN: usize = 10; // unexplained bases at a read end before it is reported as a tail
const JFLANK: usize = 22;

#[derive(Clone, Copy)]
struct Hit {
    off: usize, // normalised read offset of the k-mer start
    gene: usize,
    plus: bool,
    diag: i64,
}

fn hits(seq: &[u8], idx: &SvIndex, stride: usize) -> Vec<Hit> {
    let n = seq.len();
    let mut out = Vec::new();
    if n < K {
        return out;
    }
    let last = n - K;
    for (canon, start, read_fwd) in crate::kmer::kmer_iter_stranded(seq, K) {
        if stride > 1 && start % stride != 0 && start != last {
            continue;
        }
        if let Some(v) = idx.table.get(canon) {
            let pos = (v & 0xffff_ffff) as i64;
            let gene = ((v >> 32) & 0xffff) as usize;
            let ref_fwd = (v >> 48) & 1 == 1;
            let plus = read_fwd == ref_fwd;
            let off = if plus { start } else { last - start };
            out.push(Hit {
                off,
                gene,
                plus,
                diag: pos - off as i64,
            });
        }
    }
    out
}

pub(crate) fn revcomp(s: &[u8]) -> Vec<u8> {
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

/// Last read offset (inclusive) explained by `diag`, extending rightward from `from`.
fn extend_right(s: &[u8], g: &Gene, diag: i64, from: usize) -> usize {
    let n = s.len();
    let mut x = from;
    let mut last_ok = from.saturating_sub(1);
    while x < n {
        match g.base(diag + x as i64) {
            Some(b) if b == s[x] => {
                last_ok = x;
                x += 1;
            }
            Some(_) => {
                // an isolated error is tolerated only if the diagonal resumes for RESUME bases
                let ok = (1..=RESUME)
                    .all(|j| x + j < n && g.base(diag + (x + j) as i64) == Some(s[x + j]));
                if ok {
                    x += 1;
                } else {
                    break;
                }
            }
            None => break,
        }
    }
    last_ok
}

/// First read offset explained by `diag`, extending leftward from `from` (inclusive start).
fn extend_left(s: &[u8], g: &Gene, diag: i64, from: isize) -> usize {
    let mut x = from;
    let mut first_ok = (from + 1) as usize;
    while x >= 0 {
        let xu = x as usize;
        match g.base(diag + x as i64) {
            Some(b) if b == s[xu] => {
                first_ok = xu;
                x -= 1;
            }
            Some(_) => {
                let ok = (1..=RESUME as isize).all(|j| {
                    x - j >= 0 && g.base(diag + (x - j) as i64) == Some(s[(x - j) as usize])
                });
                if ok {
                    x -= 1;
                } else {
                    break;
                }
            }
            None => break,
        }
    }
    first_ok
}

fn mismatches(s: &[u8], g: &Gene, diag: i64, lo: usize, hi: usize) -> usize {
    let mut mm = 0;
    for (x, &c) in s.iter().enumerate().take(hi).skip(lo) {
        if let Some(b) = g.base(diag + x as i64) {
            if b != c {
                mm += 1;
            }
        }
    }
    mm
}

/// Scan counters, in the prototype's order and names.
#[derive(Default, Debug, Clone)]
pub(crate) struct Stats {
    pub records: u64,
    pub skipped_sec_supp: u64,
    pub no_hit: u64,
    pub multi_gene: u64,
    pub ref_fast: u64,
    pub full_scanned: u64,
    pub ref_after_full: u64,
    pub interleaved: u64,
    pub mixed_orient: u64,
    pub jumps: u64,
    pub tails: u64,
}

impl Stats {
    pub(crate) fn rows(&self) -> [(&'static str, u64); 11] {
        [
            ("records", self.records),
            ("skipped_secondary_supplementary", self.skipped_sec_supp),
            ("no_index_hit", self.no_hit),
            ("multi_gene", self.multi_gene),
            ("reference_fast_path", self.ref_fast),
            ("full_scanned", self.full_scanned),
            ("reference_after_full_scan", self.ref_after_full),
            ("interleaved_runs", self.interleaved),
            ("mixed_orientation", self.mixed_orient),
            ("jump_rows", self.jumps),
            ("tail_rows", self.tails),
        ]
    }
}

/// Junction class as the scanner sees it: `b - a + 1 >= 1` is a tandem duplication, `<= 0` with
/// nothing inserted a deletion, anything else complex.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub(crate) enum JumpClass {
    Td,
    Del,
    Cplx,
}

impl JumpClass {
    pub(crate) fn as_str(self) -> &'static str {
        match self {
            JumpClass::Td => "TD",
            JumpClass::Del => "DEL",
            JumpClass::Cplx => "CPLX",
        }
    }
}

/// One junction seen in one read.
#[derive(Clone, Debug)]
pub(crate) struct Jump {
    pub qname: String,
    /// 1 or 2: which read of the pair.
    pub read: u8,
    pub gene: usize,
    pub plus: bool,
    pub class: JumpClass,
    /// 1-based first base of the second segment.
    pub a1: i64,
    /// 1-based last base of the first segment.
    pub b1: i64,
    pub ins_seq: String,
    /// Diagonal difference (first segment minus second): exact whatever the errors near the join.
    pub shift: i64,
    pub junction_off: usize,
    pub read_len: usize,
    pub lflank: usize,
    pub rflank: usize,
    pub hits1: usize,
    pub hits2: usize,
    pub mm1: usize,
    pub mm2: usize,
    pub jseq: String,
    /// 0-based genomic position of the normalised read's first base, from its first diagonal.
    pub d1: i64,
    pub d2: i64,
}

impl Jump {
    pub(crate) fn dup_len(&self) -> i64 {
        self.b1 - self.a1 + 1
    }
}

pub(crate) const JUMP_HEADER: &str = "qname\tread\tgene\tchrom\torient\tclass\ta1\tb1\tdup_len\tins_len\tins_seq\tshift\tjunction_off\tread_len\tlflank\trflank\thits1\thits2\tmm1\tmm2\tjseq\td1\td2";

pub(crate) fn write_jump(w: &mut impl Write, j: &Jump, genes: &[Gene]) -> std::io::Result<()> {
    let g = &genes[j.gene];
    writeln!(
        w,
        "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
        j.qname,
        j.read,
        g.name,
        g.chrom,
        if j.plus { '+' } else { '-' },
        j.class.as_str(),
        j.a1,
        j.b1,
        j.dup_len(),
        j.ins_seq.len(),
        j.ins_seq,
        j.shift,
        j.junction_off,
        j.read_len,
        j.lflank,
        j.rflank,
        j.hits1,
        j.hits2,
        j.mm1,
        j.mm2,
        j.jseq,
        j.d1,
        j.d2
    )
}

struct Run {
    diag: i64,
    n: usize,
    lo: usize,
    hi: usize,
}

fn runs_of(hs: &[Hit]) -> Vec<Run> {
    let mut m: HashMap<i64, Run> = HashMap::new();
    for h in hs {
        let r = m.entry(h.diag).or_insert(Run {
            diag: h.diag,
            n: 0,
            lo: usize::MAX,
            hi: 0,
        });
        r.n += 1;
        r.lo = r.lo.min(h.off);
        r.hi = r.hi.max(h.off);
    }
    let mut v: Vec<Run> = m.into_values().filter(|r| r.n >= MIN_RUN).collect();
    // `diag` breaks ties so the order never depends on hash-map iteration.
    v.sort_by_key(|r| (r.lo, r.diag));
    v
}

/// Scan every record of `bam`; return the junction rows and the counters.
pub(crate) fn scan(
    bam_path: &std::path::Path,
    reference: &std::path::Path,
    idx: &SvIndex,
    stride: usize,
) -> Result<(Vec<Jump>, Stats)> {
    // A CRAM decodes with --reference (`reads_input`, audit 6 C6-029).
    let mut bam = crate::reads_input::open(bam_path, Some(reference))?;
    let mut st = Stats::default();
    let mut jumps = Vec::new();
    let mut rec = bam::Record::new();
    while let Some(r) = bam.read(&mut rec) {
        r?;
        st.records += 1;
        let fl = rec.flags();
        if fl & crate::read_policy::ALIGNER_COPY != 0 {
            st.skipped_sec_supp += 1;
            continue;
        }
        // The experimental SV path has no --keep-duplicate-flagged: the default policy.
        if !crate::read_policy::ReadPolicy::default().is_calling_read(fl) {
            continue; // QC-fail or duplicate
        }
        let seq = rec.seq().as_bytes();
        let hs = hits(&seq, idx, stride);
        if hs.is_empty() {
            st.no_hit += 1;
            continue;
        }
        let g0 = hs[0].gene;
        if hs.iter().any(|h| h.gene != g0) {
            st.multi_gene += 1;
            continue;
        }
        let gene = &idx.genes[g0];
        let both = hs.iter().any(|h| h.plus) && hs.iter().any(|h| !h.plus);
        let d0 = hs[0].diag;
        let one_diag = !both && hs.iter().all(|h| h.diag == d0);
        if one_diag {
            let s: Vec<u8> = if hs[0].plus {
                seq.clone()
            } else {
                revcomp(&seq)
            };
            if mismatches(&s, gene, d0, 0, s.len()) <= REF_MAX_MM {
                st.ref_fast += 1;
                continue;
            }
        }
        st.full_scanned += 1;
        let all = hits(&seq, idx, 1);
        if all.iter().any(|h| h.gene != g0) {
            st.multi_gene += 1;
            continue;
        }
        let np = all.iter().filter(|h| h.plus).count();
        let plus = np * 2 >= all.len();
        if all.iter().any(|h| h.plus != plus) {
            st.mixed_orient += 1; // inversion-like: its own route (P2)
        }
        let hs: Vec<Hit> = all.into_iter().filter(|h| h.plus == plus).collect();
        let runs = runs_of(&hs);
        if runs.is_empty() {
            continue;
        }
        let s: Vec<u8> = if plus { seq.clone() } else { revcomp(&seq) };
        let n = s.len();
        if runs.windows(2).any(|w| w[0].hi >= w[1].lo) {
            st.interleaved += 1;
            continue;
        }
        let first = &runs[0];
        let lstart = extend_left(&s, gene, first.diag, first.lo as isize - 1);
        if lstart >= TAIL_MIN {
            st.tails += 1;
        }
        let lastr = &runs[runs.len() - 1];
        let rend = extend_right(&s, gene, lastr.diag, lastr.hi + K);
        if n - 1 - rend >= TAIL_MIN {
            st.tails += 1;
        }
        if runs.len() == 1 {
            st.ref_after_full += (lstart < TAIL_MIN && n - 1 - rend < TAIL_MIN) as u64;
            continue;
        }
        let qname = String::from_utf8_lossy(rec.qname()).into_owned();
        let read = if fl & 0x40 != 0 { 1 } else { 2 };
        for w in runs.windows(2) {
            let (r1, r2) = (&w[0], &w[1]);
            let r1end = extend_right(&s, gene, r1.diag, r1.hi + K);
            let r2start = extend_left(&s, gene, r2.diag, r2.lo as isize - 1);
            let (j, ins) = if r2start <= r1end + 1 {
                (r2start, 0usize)
            } else {
                (r1end + 1, r2start - r1end - 1)
            };
            let b = j as i64 - 1 + r1.diag; // 0-based last base of the first segment
            let a = (j + ins) as i64 + r2.diag; // 0-based first base of the second segment
            let dup = b - a + 1;
            let class = if dup >= 1 {
                JumpClass::Td
            } else if ins == 0 {
                JumpClass::Del
            } else {
                JumpClass::Cplx
            };
            let js = &s[j.saturating_sub(JFLANK)..(j + ins + JFLANK).min(n)];
            jumps.push(Jump {
                qname: qname.clone(),
                read,
                gene: g0,
                plus,
                class,
                a1: a + 1,
                b1: b + 1,
                ins_seq: String::from_utf8_lossy(&s[j..j + ins]).into_owned(),
                shift: r1.diag - r2.diag,
                junction_off: j,
                read_len: n,
                lflank: j,
                rflank: n - j - ins,
                hits1: r1.n,
                hits2: r2.n,
                mm1: mismatches(&s, gene, r1.diag, 0, j),
                mm2: mismatches(&s, gene, r2.diag, j + ins, n),
                jseq: String::from_utf8_lossy(js).into_owned(),
                d1: r1.diag,
                d2: r2.diag,
            });
            st.jumps += 1;
        }
    }
    Ok((jumps, st))
}
