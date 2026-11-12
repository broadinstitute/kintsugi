//! The report's "genome path" plot: a fusion read 5'->3' as a path of pieces, each junction at
//! base scale, the chromosomes it touches with the thread between them, and each piece in
//! context. Display only: nothing here is read by any verdict, and no call can change with it.
//!
//! A path is a list of [`PathPiece`]s in reading order. Where they come from:
//!
//! - **Pair calls**: the selected junction contig's anatomy ([`super::anatomy`]: exact k-mer
//!   placement against the pair's padded reference windows, no read alignment), after its
//!   small-indel merge. Each segment is a piece as the contig reads it, marked inverted when it
//!   reads against its gene's strand; any contig bases between two segments (even one) are an
//!   unplaced piece with no chromosome, and so is a ragged end of at least
//!   [`MIN_UNPLACED_PIECE`] bases. The contig is read in whichever orientation puts more of its
//!   bases in their gene's sense (the anatomy chain's `sense_flip`).
//! - **Bridged calls**: the two breakend arms. Gene A from its 5' end to its wall, the foreign
//!   segment between the arms' foreign boundaries (read only at its ends: each arm's foreign
//!   length), then gene B from its wall to its 3' end. In 5'->3' order when the call has one,
//!   otherwise index order.
//! - **Named breakends**: the gene to its wall, then the named tail at the partner locus (or
//!   the tail, then the gene, when the partner is 5').
//!
//! Between consecutive placed pieces sits a [`PathJunction`]: [`WIN`] reference bases either side
//! of each piece's junction end, read in the path's direction (reverse-complemented on a piece
//! read toward lower coordinates), so the page can show the bases the fusion reads against the
//! reference it leaves. Bases two adjacent anatomy segments both claim are given to the first
//! piece; the page finds the microhomology itself, from the windows.
//!
//! [`finish`] then gives each gene piece its transcript (MANE Select when the annotation tags
//! one, else the longest coding transcript, else the longest; curated accessions before
//! predicted `XM_`/`XR_`), each non-gene piece the annotation genes in its context window, and
//! collects what the plots share: the transcripts, the chromosome lengths and the
//! `--cytobands` rows of the chromosomes drawn.

use std::collections::{BTreeMap, HashMap, HashSet};

use serde::Serialize;

use super::anatomy::{sense_flip, Anatomy};
use crate::build_fusion_index::Transcript;

/// Reference bases shown on each side of a junction end.
pub(crate) const WIN: usize = 18;
/// Uncovered contig stretches this long and up are pieces of their own.
pub(crate) const MIN_UNPLACED_PIECE: usize = 10;
/// Inserted bases a junction embeds as sequence, at most.
const MAX_INS_SEQ: usize = 40;
/// A non-gene piece's context window: the piece padded by a fifth of its length, at least this.
pub(crate) const MIN_CONTEXT_PAD: i64 = 300;
/// Annotation genes drawn in a non-gene piece's context window, at most.
const MAX_NEAR: usize = 3;

/// `fetch(chrom, lo, hi)`: 1-based inclusive forward-strand reference bases (shorter at a
/// chromosome end, `None` when unreadable).
pub(crate) type Fetch<'a> = &'a mut dyn FnMut(&str, i64, i64) -> Option<Vec<u8>>;

/// One stretch of the path, in reading order.
#[derive(Serialize, Debug, Clone, PartialEq, Eq, Default)]
pub struct PathPiece {
    /// What the page calls it: the gene, `<chrom> segment`, or `unplaced`.
    pub label: String,
    /// The gene whose transcript gives this piece its context, when it is read from a gene.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub gene: Option<String>,
    /// Colour role: `A` / `B` (the call's two genes), `x` (foreign sequence), `u` (unplaced).
    pub side: char,
    /// `None` for an unplaced piece.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub chrom: Option<String>,
    /// First and last reference base the path reads, 1-based; `to < from` when it reads toward
    /// lower coordinates. Zero for an unplaced piece.
    pub from: i64,
    pub to: i64,
    /// Bases: the reference span, or the contig stretch for an unplaced piece.
    pub len: i64,
    /// Bases actually read at each end, when the middle is inferred (a bridged segment).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub observed: Option<(usize, usize)>,
    /// The contig range (display orientation, 0-based half-open), on a pair call's path.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub q: Option<(usize, usize)>,
    /// The path reads this piece in its gene's transcriptional sense (`false`: inverted).
    /// `None` when the strand is unknown or the piece is not a gene's.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub sense: Option<bool>,
    /// The gene's transcript, a key of [`GenomeModels::tx`] (set by [`finish`]).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub tx: Option<String>,
    /// For a placed piece that is not a gene's: the annotation genes in its context window, keys
    /// of [`GenomeModels::tx`] (set by [`finish`]).
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub near: Vec<String>,
    /// For an inner piece: whether its bases (either strand) occur exactly anywhere else on the
    /// nuclear primary contigs, not chrM (the named-breakend certificate at margin 1): `unique`, `other:<chrom>:
    /// <pos>` (another exact copy), `high_copy`, or `short` (under 12 bp, not checkable).
    /// `None`: not checked.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub copies: Option<String>,
    /// The wall as an interval (1-based), when microhomology leaves it anywhere in one.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub wall_iv: Option<(i64, i64)>,
}

impl PathPiece {
    fn dir(&self) -> i64 {
        if self.to >= self.from {
            1
        } else {
            -1
        }
    }

    /// The context window of a non-gene piece: its span padded by a fifth of its length, at
    /// least [`MIN_CONTEXT_PAD`]; 1-based inclusive.
    pub(crate) fn context(&self) -> (i64, i64) {
        let (lo, hi) = (self.from.min(self.to), self.from.max(self.to));
        let pad = ((hi - lo + 1) / 5).max(MIN_CONTEXT_PAD);
        ((lo - pad).max(1), hi + pad)
    }
}

/// One junction at base scale, between placed pieces `a` and `b` (indices into the pieces).
#[derive(Serialize, Debug, Clone, PartialEq, Eq)]
pub struct PathJunction {
    pub a: usize,
    pub b: usize,
    /// `2 * WIN` bases in the path's direction around `a`'s last read base: the first `WIN` are
    /// read, the rest are the reference the path leaves. Empty when unreadable.
    pub wa: String,
    /// The same around `b`'s first read base: the first `WIN` are the reference before it, the
    /// rest are read.
    pub wb: String,
    /// Reference coordinate of `wa[WIN - 1]` (a's last read base) and of `wb[WIN]` (b's first).
    pub pa: i64,
    pub pb: i64,
    /// Contig bases between the two pieces (pair calls), and those bases when few.
    #[serde(skip_serializing_if = "is_zero")]
    pub ins: usize,
    #[serde(skip_serializing_if = "String::is_empty")]
    pub ins_seq: String,
    /// Bases both anatomy segments claimed, given to `a` (so `pb` is past them).
    #[serde(skip_serializing_if = "is_zero")]
    pub shared: usize,
    /// Independent molecules crossing this edge ([`edge_molecules`]: the edge-window rule), when
    /// the call's reads were weighed.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub molecules: Option<usize>,
    /// The caller's own count, on the one edge that is the contig's junction
    /// ([`mark_caller_junction`]): the contig's independent molecules spanning its junction
    /// (`ContigEvidence::independent`, the contigs table's `n_independent`).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub caller_molecules: Option<usize>,
    /// The pair's junction call this edge is ([`mark_junction_calls`]), for the derivatives
    /// ([`derivatives`]); not drawn.
    #[serde(skip)]
    pub call: Option<EdgeCall>,
}

/// A path edge that is one of the pair's junction calls: its index in the pair's `JunctionCall`
/// list (the junction TSV's `isoform`), its spanning fragments (`n_spanning`), and whether it is
/// the contig's own junction (the call the contig represents) or a further boundary of the
/// contig that another call is (`JunctionCall::carried_elsewhere`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct EdgeCall {
    pub junction: usize,
    pub n_spanning: usize,
    pub own: bool,
}

fn is_zero(n: &usize) -> bool {
    *n == 0
}

/// The plot's data for one path, or why there is none.
#[derive(Serialize, Debug, Clone, PartialEq, Eq)]
pub struct PathPlot {
    #[serde(skip_serializing_if = "Option::is_none")]
    pub why: Option<String>,
    /// `pair`, `bridged` or `named`.
    pub kind: &'static str,
    /// What set the reading direction: `join` (the join plot's), `chain` (the anatomy chain's),
    /// `5to3` (the call's 5'->3' order), `index` (gene-index order: undetermined).
    pub order: &'static str,
    /// The contig is shown reverse-complemented (pair calls).
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub flip: bool,
    /// Contig length (pair calls).
    #[serde(skip_serializing_if = "is_zero")]
    pub len: usize,
    /// The anatomy verdict and chain (pair calls).
    #[serde(skip_serializing_if = "String::is_empty")]
    pub verdict: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub chain: Option<String>,
    /// `call`: the anatomy the caller computed (a passing junction's, the one the outputs carry).
    /// `display`: decomposed the same way for this page only. `breakends`: the breakend data.
    pub source: &'static str,
    pub pieces: Vec<PathPiece>,
    pub junctions: Vec<PathJunction>,
    /// Independent molecules carrying the whole run of inner pieces (between the two end
    /// pieces), when there is one and the reads were weighed.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub run_molecules: Option<usize>,
    /// The junction call this contig represents (pair calls; [`mark_junction_calls`]), for the
    /// derivatives; not drawn.
    #[serde(skip)]
    pub own_call: Option<EdgeCall>,
}

impl PathPlot {
    pub(crate) fn none(kind: &'static str, why: impl Into<String>) -> Self {
        PathPlot {
            why: Some(why.into()),
            kind,
            order: "index",
            flip: false,
            len: 0,
            verdict: String::new(),
            chain: None,
            source: "display",
            pieces: Vec::new(),
            junctions: Vec::new(),
            run_molecules: None,
            own_call: None,
        }
    }
}

/// One chosen transcript, embedded once per report (1-based inclusive coordinates).
#[derive(Serialize, Debug, Clone, PartialEq, Eq)]
pub struct TxModel {
    pub name: String,
    pub gene: String,
    pub chrom: String,
    pub strand: char,
    pub s: i64,
    pub e: i64,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub cds: Option<(i64, i64)>,
    /// Exons, ascending.
    pub ex: Vec<(i64, i64)>,
    /// MANE Select or Plus Clinical, by `--mane-summary` or the annotation's own tag.
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub mane: bool,
    /// How its MANE standing reads (`MANE Select v1.5`, `≈ MANE NM_x.4 (MANE Select v1.5)`).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub mane_note: Option<String>,
    /// How many transcripts of the gene the annotation has on this chromosome.
    pub n_tx: usize,
}

/// One cytoband row: 0-based start, end, name, stain (UCSC `cytoBand.txt`).
pub type Band = (i64, i64, String, String);

/// What the plots share, embedded once per report.
#[derive(Serialize, Debug, Clone, Default, PartialEq, Eq)]
pub struct GenomeModels {
    /// The annotation and cytoband files used (file names), when given.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub annotation: Option<String>,
    /// The MANE summary used (`--mane-summary`): its file name and release.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub mane: Option<(String, Option<String>)>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub cytobands: Option<String>,
    #[serde(skip_serializing_if = "BTreeMap::is_empty")]
    pub tx: BTreeMap<String, TxModel>,
    /// Lengths (`.fai`) and bands of the chromosomes drawn, by the reference's names.
    #[serde(skip_serializing_if = "BTreeMap::is_empty")]
    pub chroms: BTreeMap<String, u64>,
    #[serde(skip_serializing_if = "BTreeMap::is_empty")]
    pub bands: BTreeMap<String, Vec<Band>>,
    /// The paths of calls without a contig of their own: bridged and named calls, by their
    /// evidence (`align`) key.
    #[serde(skip_serializing_if = "BTreeMap::is_empty")]
    pub calls: BTreeMap<String, PathPlot>,
    /// Each call's implied derivative chromosomes ([`derivatives`]), by evidence key.
    #[serde(skip_serializing_if = "BTreeMap::is_empty")]
    pub derivs: BTreeMap<String, DerivPanel>,
}

/// One arm (or stretch) of a derivative: `chrom` from `lo` to `hi` (1-based inclusive), read
/// ascending (`dir` 1) or descending (-1) left to right.
#[derive(Serialize, Debug, Clone, PartialEq, Eq)]
pub struct DerivArm {
    pub chrom: String,
    pub lo: i64,
    pub hi: i64,
    pub dir: i8,
    /// The colour role of the end piece it continues (`A`, `B`, `x`).
    pub side: char,
}

/// One implied derivative chromosome: a junction contig's two end pieces' arms joined through
/// its inner pieces (or one junction of a reciprocal contig). Inferred, not observed: only the
/// contig is.
#[derive(Serialize, Debug, Clone, PartialEq, Eq)]
pub struct Derivative {
    /// `der(N)` (one centromere, named after its chromosome), `dicentric product` or
    /// `acentric product` (both end pieces read in their gene's sense), `unresolved at the
    /// contig end` (not one centromere, and the end piece it rests on reads against its gene's
    /// sense: an inner-type piece, which may be an inserted fragment rather than the chromosome
    /// continuing), `derivative chrN` (every piece on one chromosome), or `derivative` (no
    /// cytobands: centromeres unknown).
    pub name: String,
    /// Left and right arm, in display order (pter on the left when there is one centromere).
    pub arms: [DerivArm; 2],
    /// The contig's inner pieces between the two end pieces, in display order; `dir` turns with
    /// the display.
    pub inner: Vec<PathPiece>,
    /// The display is the path read backwards (so the one centromere's arm reads from pter).
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub flipped: bool,
    /// Centromeres the arms carry; `None` without cytobands.
    pub centromeres: Option<usize>,
    /// The DNA junctions it carries, `A::B` in path order, each named from its adjacent pair of
    /// placed pieces (one for a two-piece path; a complex contig's every junction).
    pub carries: Vec<String>,
    /// The contig it is read from (pair calls) and its length.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub contig: Option<usize>,
    #[serde(skip_serializing_if = "is_zero")]
    pub len: usize,
    /// An inversion read off two junction contigs (one per junction): the second and its length.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub contig2: Option<usize>,
    #[serde(skip_serializing_if = "is_zero")]
    pub len2: usize,
    /// The spanning fragments (`n_spanning`, the junction TSV's) of the junction call(s) it is
    /// read from: a contig's derivative, the junction the contig represents; one junction of a
    /// reciprocal contig, the call that join is (none when it is no call's), so the contig's two
    /// derivatives print their own junctions' counts, not the contig's own junction's twice
    /// (RPT-7); an inversion read off two contigs, both junctions'. Pair calls only.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub n_spanning: Vec<usize>,
    /// For an acentric or dicentric product: the end piece the inference rests on.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub warn: Option<String>,
}

/// The implied derivatives of one call, and the normal chromosomes they come from.
#[derive(Serialize, Debug, Clone, PartialEq, Eq)]
pub struct DerivPanel {
    /// Sequence-based ISCN, `seq[GRCh38] t(A;B)(bandA;bandB)`, chromosomes in numeric order
    /// (inferred from sequence; not a karyotype); `None` for an intrachromosomal call, without
    /// bands, or when withheld.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub iscn: Option<String>,
    /// Why the ISCN is withheld where one would otherwise be written: an inner piece on a
    /// chromosome the arms are not on, or of one of the call's genes; or one chromosome's breaks
    /// in more than one band.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub iscn_withheld: Option<String>,
    /// The involved chromosomes in numeric order: name, length, and the breaks on it (every
    /// junction end).
    pub normal: Vec<(String, i64, Vec<i64>)>,
    pub ders: Vec<Derivative>,
    /// Derivatives not drawn, each with the reason (an inversion-type junction on one
    /// chromosome).
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub withheld: Vec<String>,
}

impl GenomeModels {
    pub(crate) fn is_empty(&self) -> bool {
        self.annotation.is_none()
            && self.cytobands.is_none()
            && self.tx.is_empty()
            && self.chroms.is_empty()
            && self.calls.is_empty()
            && self.derivs.is_empty()
    }
}

fn comp(b: u8) -> u8 {
    match b.to_ascii_uppercase() {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        _ => b'N',
    }
}

/// `2 * WIN` reference bases in reading direction `d` starting at coordinate `first`, each
/// complemented when `d < 0`; `N` where the reference does not reach. Empty when unreadable.
fn window(chrom: &str, first: i64, d: i64, fetch: &mut Option<Fetch>) -> String {
    let Some(f) = fetch.as_mut() else {
        return String::new();
    };
    let n = 2 * WIN as i64;
    let last = first + d * (n - 1);
    let (lo, hi) = (first.min(last).max(1), first.max(last));
    if hi < lo {
        return String::new();
    }
    let Some(bases) = f(chrom, lo, hi) else {
        return String::new();
    };
    (0..n)
        .map(|t| {
            let p = first + d * t;
            let b = if p < lo {
                None
            } else {
                bases.get((p - lo) as usize).copied()
            };
            match b {
                Some(b) if d < 0 => comp(b) as char,
                Some(b) => b.to_ascii_uppercase() as char,
                None => 'N',
            }
        })
        .collect()
}

/// The junction between placed pieces `ai` and `bi`: `shared` bases of `b` already read by `a`
/// are skipped; `ins` contig bases lie between them.
fn junction(
    pieces: &[PathPiece],
    ai: usize,
    bi: usize,
    shared: usize,
    ins: (usize, String),
    fetch: &mut Option<Fetch>,
) -> PathJunction {
    let (a, b) = (&pieces[ai], &pieces[bi]);
    let (da, db) = (a.dir(), b.dir());
    let pa = a.to;
    let pb = b.from + db * shared as i64;
    let ca = a.chrom.as_deref().unwrap_or("");
    let cb = b.chrom.as_deref().unwrap_or("");
    PathJunction {
        a: ai,
        b: bi,
        wa: window(ca, pa - da * (WIN as i64 - 1), da, fetch),
        wb: window(cb, pb - db * WIN as i64, db, fetch),
        pa,
        pb,
        ins: ins.0,
        ins_seq: ins.1,
        shared,
        molecules: None,
        caller_molecules: None,
        call: None,
    }
}

/// The path of one pair-call contig from its anatomy. `contig`: its bases as stored; `ga`: the
/// pair's first gene (side `A`); `flip`: an orientation to use instead of the sense rule
/// (`None`: the orientation with more bases in gene sense); `fetch`: the reference for the
/// junction windows.
pub(crate) fn pair_path(
    a: &Anatomy,
    contig: &[u8],
    ga: u32,
    flip: Option<bool>,
    source: &'static str,
    mut fetch: Option<Fetch>,
) -> PathPlot {
    let len = contig.len();
    if a.segments.is_empty() {
        let mut p = PathPlot::none(
            "pair",
            "the anatomy found no segment: no stretch of this contig matched either gene's \
             reference window",
        );
        p.len = len;
        return p;
    }
    let order = if flip.is_some() { "given" } else { "sense" };
    let flip = flip.unwrap_or_else(|| sense_flip(&a.segments));
    let shown: Vec<u8> = if flip {
        contig.iter().rev().map(|&b| comp(b)).collect()
    } else {
        contig.to_ascii_uppercase()
    };
    let turn = |q0: usize, q1: usize| if flip { (len - q1, len - q0) } else { (q0, q1) };
    let mut segs: Vec<PathPiece> = a
        .segments
        .iter()
        .map(|s| {
            let (q0, q1) = turn(s.q_start, s.q_end);
            let fwd = s.forward != flip;
            let (lo, hi) = (s.r_start + 1, s.r_end);
            let sense = match s.strand {
                '+' => Some(fwd),
                '-' => Some(!fwd),
                _ => None,
            };
            PathPiece {
                label: s.name().to_string(),
                gene: Some(
                    s.host
                        .as_deref()
                        .and_then(|h| h.split('/').next())
                        .unwrap_or(&s.gene)
                        .to_string(),
                ),
                side: if s.gene_idx == ga { 'A' } else { 'B' },
                chrom: Some(s.chrom.clone()),
                from: if fwd { lo } else { hi },
                to: if fwd { hi } else { lo },
                len: hi - lo + 1,
                q: Some((q0, q1)),
                sense,
                ..Default::default()
            }
        })
        .collect();
    segs.sort_by_key(|p| p.q);
    // Pieces in contig order, with the uncovered stretches between them.
    let mut pieces: Vec<PathPiece> = Vec::new();
    let mut cursor = 0usize;
    let unplaced = |a: usize, b: usize| PathPiece {
        label: "unplaced".into(),
        side: 'u',
        len: (b - a) as i64,
        q: Some((a, b)),
        ..Default::default()
    };
    for s in segs {
        let (q0, q1) = s.q.unwrap_or_default();
        // Between two segments every unplaced base is a piece; a ragged leading end only from
        // MIN_UNPLACED_PIECE bases.
        if q0 > cursor && (!pieces.is_empty() || q0 >= cursor + MIN_UNPLACED_PIECE) {
            pieces.push(unplaced(cursor, q0));
        }
        cursor = cursor.max(q1);
        pieces.push(s);
    }
    if len >= cursor + MIN_UNPLACED_PIECE {
        pieces.push(unplaced(cursor, len));
    }
    let placed: Vec<usize> = (0..pieces.len())
        .filter(|&i| pieces[i].chrom.is_some())
        .collect();
    let junctions = placed
        .windows(2)
        .map(|w| {
            let (qa, qb) = (
                pieces[w[0]].q.unwrap_or_default(),
                pieces[w[1]].q.unwrap_or_default(),
            );
            let shared = super::anatomy::shared_bases(qa, qb);
            let gap = qb.0.saturating_sub(qa.1);
            let seq = if gap > 0 && gap <= MAX_INS_SEQ {
                String::from_utf8_lossy(&shown[qa.1..qb.0]).into_owned()
            } else {
                String::new()
            };
            junction(&pieces, w[0], w[1], shared, (gap, seq), &mut fetch)
        })
        .collect();
    PathPlot {
        why: None,
        kind: "pair",
        order,
        flip,
        len,
        verdict: a.verdict().to_string(),
        chain: a.chain(),
        source,
        pieces,
        junctions,
        run_molecules: None,
        own_call: None,
    }
}

/// One gene's reference extent and identity, for the bridged and named paths.
#[derive(Debug, Clone)]
pub(crate) struct GeneSpan {
    pub name: String,
    pub chrom: String,
    /// Transcript bounds, 1-based inclusive.
    pub start: i64,
    pub end: i64,
}

/// One arm of a bridged call: the gene's wall and the foreign side it opens onto.
#[derive(Debug, Clone)]
pub(crate) struct BridgeArm {
    pub gene: GeneSpan,
    /// The last gene base (1-based), and whether the foreign sequence follows it on the
    /// reference (lies at higher coordinates).
    pub wall: i64,
    pub junction_right: bool,
    pub foreign_chrom: String,
    /// The junction-adjacent foreign base (1-based).
    pub boundary: i64,
    /// The foreign sequence runs to higher coordinates from `boundary` (the placement's
    /// `extends_right`): which way the bridged segment leaves this arm.
    pub foreign_extends_right: bool,
    /// Foreign bases the arm's reads carry past the junction.
    pub foreign_len: usize,
}

/// A gene read from its 5' end to its wall (`first`) or from its wall to its 3' end: the part
/// of the gene on the side of the wall away from the foreign sequence.
fn gene_piece(g: &GeneSpan, wall: i64, foreign_right: bool, first: bool, side: char) -> PathPiece {
    let far = if foreign_right { g.start } else { g.end };
    let (from, to) = if first { (far, wall) } else { (wall, far) };
    PathPiece {
        label: g.name.clone(),
        gene: Some(g.name.clone()),
        side,
        chrom: Some(g.chrom.clone()),
        from,
        to,
        len: (to - from).abs() + 1,
        ..Default::default()
    }
}

/// The path of a bridged call: `arms` in reading order (`order`: `5to3` or `index`), the
/// foreign segment between their boundaries.
pub(crate) fn bridged_path(
    arms: [&BridgeArm; 2],
    order: &'static str,
    mut fetch: Option<Fetch>,
) -> PathPlot {
    let [x, y] = arms;
    // The bracketed segment runs from x's boundary the way x's foreign sequence leaves it; its
    // signed length is the breakends TSV's `bridge_span`. At 0 the arms abut, below 0 their
    // boundaries cross: no reference base lies between them, and the segment is drawn as that,
    // never as a stretch of reference read backwards (audit 7 C7-069).
    let span = if x.foreign_extends_right {
        y.boundary - x.boundary + 1
    } else {
        x.boundary - y.boundary + 1
    };
    let seg = if span > 0 {
        PathPiece {
            label: format!("{} segment", x.foreign_chrom),
            side: 'x',
            chrom: Some(x.foreign_chrom.clone()),
            from: x.boundary,
            to: y.boundary,
            len: span,
            observed: Some((x.foreign_len, y.foreign_len)),
            ..Default::default()
        }
    } else {
        PathPiece {
            label: if span == 0 {
                format!("{}: arms abut", x.foreign_chrom)
            } else {
                format!("{}: arms overlap {} bp", x.foreign_chrom, -span)
            },
            side: 'x',
            chrom: Some(x.foreign_chrom.clone()),
            from: x.boundary,
            to: x.boundary,
            len: 0,
            ..Default::default()
        }
    };
    let pieces = vec![
        gene_piece(&x.gene, x.wall, x.junction_right, true, 'A'),
        seg,
        gene_piece(&y.gene, y.wall, y.junction_right, false, 'B'),
    ];
    let junctions = vec![
        junction(&pieces, 0, 1, 0, (0, String::new()), &mut fetch),
        junction(&pieces, 1, 2, 0, (0, String::new()), &mut fetch),
    ];
    PathPlot {
        why: None,
        kind: "bridged",
        order,
        flip: false,
        len: 0,
        verdict: String::new(),
        chain: None,
        source: "breakends",
        pieces,
        junctions,
        run_molecules: None,
        own_call: None,
    }
}

/// The partner side of a named breakend: where its tail starts and which way it reads.
#[derive(Debug, Clone)]
pub(crate) struct NamedTail {
    pub partner: GeneSpan,
    /// 1-based position of the tail's first base, and its strand at the partner.
    pub pos: i64,
    pub strand: char,
    pub len: usize,
}

/// The path of a named breakend: the gene to its wall, then the named tail (`gene_first`), or
/// the tail read into the junction, then the gene from its wall (the partner is 5').
#[allow(clippy::too_many_arguments)]
pub(crate) fn named_path(
    gene: &GeneSpan,
    wall: i64,
    wall_iv: Option<(i64, i64)>,
    foreign_right: bool,
    tail: &NamedTail,
    gene_first: bool,
    order: &'static str,
    mut fetch: Option<Fetch>,
) -> PathPlot {
    let d = if tail.strand == '-' { -1 } else { 1 };
    let far = tail.pos + d * (tail.len.max(1) as i64 - 1);
    let (from, to) = if gene_first {
        (tail.pos, far)
    } else {
        (far, tail.pos)
    };
    let tp = PathPiece {
        label: tail.partner.name.clone(),
        gene: Some(tail.partner.name.clone()),
        side: 'B',
        chrom: Some(tail.partner.chrom.clone()),
        from,
        to,
        len: tail.len as i64,
        ..Default::default()
    };
    let mut gp = gene_piece(gene, wall, foreign_right, gene_first, 'A');
    gp.wall_iv = wall_iv;
    let pieces = if gene_first {
        vec![gp, tp]
    } else {
        vec![tp, gp]
    };
    let junctions = vec![junction(&pieces, 0, 1, 0, (0, String::new()), &mut fetch)];
    PathPlot {
        why: None,
        kind: "named",
        order,
        flip: false,
        len: 0,
        verdict: String::new(),
        chain: None,
        source: "breakends",
        pieces,
        junctions,
        run_molecules: None,
        own_call: None,
    }
}

/// Contig bases required either side of an edge for a read to count as crossing it: `k - 3`.
/// Just under one seeding k-mer, so a read crossing the edge by about a k-mer each side counts.
/// The 3 is a fixed allowance, not derived from a model (audit 7 C7-072). Its cost: the window
/// must match EXACTLY, so a crossing read with a sequencing error inside the 2(k - 3) bases does
/// not count; at a per-base error rate `e` a crossing read counts with probability about
/// `(1 - e)^(2(k - 3))` (0.67 at 1% and k = 23), and the page's count runs below the molecules
/// that crossed. The page says so beside the count.
pub(crate) fn edge_flank(k: usize) -> usize {
    k.saturating_sub(3).max(1)
}

/// One evidence read, for [`edge_molecules`]: its fragment (read name), molecule tag (the
/// normalised UMI, empty without one) and bases as sequenced, read-through clipped (the insert, as
/// every other measurement of a contig reads it).
pub(crate) struct EdgeRead<'a> {
    pub fragment: &'a [u8],
    pub umi: &'a str,
    pub seq: &'a [u8],
}

/// Independent molecules crossing an edge of `contig`: the fragments with a read that carries
/// `contig[lo..hi]` (the edge at `edge`) exactly, as sequenced or reverse-complemented, counted
/// with the caller's molecule rule (`molecules::independent_molecules`: distinct footprints and
/// tags, never the alignment) over each fragment's FOOTPRINT ON THE CONTIG, as the caller's
/// `ContigEvidence` takes it: the union of the projected extents of all the fragment's reads that
/// place there. A carrying read is placed where it carries the window; the fragment's other reads
/// by the caller's k-mer placement (`place_detailed`, at least `MIN_SPANNING_ANCHOR_KMERS`
/// agreeing). Footprints from the carrying reads alone would group fixed-length reads that start
/// within the duplicate window as copies of one molecule, whatever their mates say.
pub(crate) fn edge_molecules(
    contig: &[u8],
    lo: usize,
    hi: usize,
    edge: usize,
    reads: &[EdgeRead],
    k: usize,
) -> usize {
    if hi <= lo || hi > contig.len() || edge < lo || edge > hi {
        return 0;
    }
    let window = &contig[lo..hi];
    let rc: Vec<u8> = window.iter().rev().map(|&b| comp(b)).collect();
    let find = |hay: &[u8], needle: &[u8]| hay.windows(needle.len()).position(|w| w == needle);
    // Where a read carrying the window puts its base 0, oriented like the contig: the window
    // forward in the read, or the reverse complement of the read carrying it (where it sits at
    // `len - i - window`).
    let carried = |r: &EdgeRead| {
        find(r.seq, window)
            .or_else(|| find(r.seq, &rc).map(|i| r.seq.len() - i - window.len()))
            .map(|at| lo as i64 - at as i64)
    };
    // Fragment -> (extent on the contig, tag), from its carrying reads.
    let kpos = crate::fusion_report::contig_kmer_pos(contig, k);
    let place_detailed = crate::fusion_report::place_detailed;
    let mut frags: BTreeMap<&[u8], (i64, i64, &str)> = BTreeMap::new();
    let mut carrying = vec![false; reads.len()];
    for (ri, r) in reads.iter().enumerate() {
        let Some(s0) = carried(r) else {
            continue;
        };
        carrying[ri] = true;
        // The read's extent on the contig as the caller takes it: its projected,
        // indel-corrected placement, not its start plus its length, which two copies of one
        // molecule differing by an indel would not share (audit 7 C7-070). Anchored where it
        // carries the window when the k-mer placement does not resolve.
        let (s0, e0) = match place_detailed(r.seq, &kpos, k) {
            Some(p) if p.votes >= crate::fusion_junctions::MIN_SPANNING_ANCHOR_KMERS => {
                (p.ext_lo, p.ext_hi)
            }
            _ => (s0, s0 + r.seq.len() as i64),
        };
        let f = frags.entry(r.fragment).or_insert((s0, e0, r.umi));
        f.0 = f.0.min(s0);
        f.1 = f.1.max(e0);
        if f.2.is_empty() {
            f.2 = r.umi;
        }
    }
    if frags.is_empty() {
        return 0;
    }
    // The carrying fragments' other reads, where the caller's placement puts them.
    for (ri, r) in reads.iter().enumerate() {
        if carrying[ri] {
            continue;
        }
        let Some(f) = frags.get_mut(r.fragment) else {
            continue;
        };
        let Some(p) = place_detailed(r.seq, &kpos, k) else {
            continue;
        };
        if p.votes < crate::fusion_junctions::MIN_SPANNING_ANCHOR_KMERS {
            continue;
        }
        f.0 = f.0.min(p.ext_lo);
        f.1 = f.1.max(p.ext_hi);
        if f.2.is_empty() {
            f.2 = r.umi;
        }
    }
    // One footprint per fragment, junction-relative at the edge (every extent starts at or
    // before it: a carrying read covers it).
    let jr: Vec<super::molecules::JunctionRead> = frags
        .iter()
        .map(|(f, &(s0, e0, umi))| super::molecules::JunctionRead {
            fragment: f,
            umi,
            j: (edge as i64 - s0) as usize,
            len: (e0 - s0) as usize,
        })
        .collect();
    super::molecules::independent_molecules(&jr).independent
}

/// Put the caller's own count on the edge that is the contig's junction: `jx` is the contig's
/// junction offset as stored, `n` its independent molecules (`ContigEvidence::independent`). The
/// edge is the path junction nearest `jx` in display orientation, if it lies within
/// `edge_flank(k)` bases of it; otherwise no edge gets the count.
pub(crate) fn mark_caller_junction(p: &mut PathPlot, jx: usize, n: usize, k: usize) {
    if let Some(i) = edge_at(p, jx, k) {
        p.junctions[i].caller_molecules = Some(n);
    }
}

/// Mark the junction calls a pair call's path carries ([`EdgeCall`]): the one the contig
/// represents (`own`, kept on the path as [`PathPlot::own_call`]), and each at its offset on the
/// contig as stored (`jx`, the `junction_pos` convention: the contig's own junction, or a further
/// boundary's `pos`) on the edge nearest it, as [`mark_caller_junction`] finds it. The
/// derivatives read them: each derivative prints its own junction's count, and a reciprocal
/// contig's second junction that is another call's own is drawn once, as that call's.
pub(crate) fn mark_junction_calls(p: &mut PathPlot, calls: &[(usize, EdgeCall)], k: usize) {
    if p.kind == "pair" && p.why.is_none() {
        p.own_call = calls.iter().map(|c| c.1).find(|c| c.own);
    }
    for &(jx, c) in calls {
        if let Some(i) = edge_at(p, jx, k) {
            p.junctions[i].call = Some(c);
        }
    }
}

/// The path junction nearest the stored contig offset `jx` in display orientation, if it lies
/// within `edge_flank(k)` bases of it.
fn edge_at(p: &PathPlot, jx: usize, k: usize) -> Option<usize> {
    if p.kind != "pair" || p.why.is_some() || jx > p.len {
        return None;
    }
    let at = if p.flip { p.len - jx } else { jx } as i64;
    let mut best: Option<(i64, usize)> = None;
    for (i, j) in p.junctions.iter().enumerate() {
        let (Some(qa), Some(qb)) = (p.pieces[j.a].q, p.pieces[j.b].q) else {
            continue;
        };
        let (lo, hi) = (qa.1.min(qb.0) as i64, qa.1.max(qb.0) as i64);
        let d = if at < lo {
            lo - at
        } else if at > hi {
            at - hi
        } else {
            0
        };
        if best.is_none_or(|(bd, _)| d < bd) {
            best = Some((d, i));
        }
    }
    best.filter(|&(d, _)| d <= edge_flank(k) as i64)
        .map(|(_, i)| i)
}

/// Weigh a pair call's path against its reads: molecules crossing each junction edge (the
/// contig's `edge_flank(k)` bases either side of where the two pieces meet, any inserted or
/// shared bases included) and, when there are inner pieces, molecules carrying the whole run
/// of them (from the first inner piece's start minus the flank to the last one's end plus it).
/// `contig`: the stored bases (the path is in display orientation, `flip` turns it).
pub(crate) fn weigh_support(p: &mut PathPlot, contig: &[u8], reads: &[EdgeRead], k: usize) {
    if p.kind != "pair" || p.why.is_some() {
        return;
    }
    let shown: Vec<u8> = if p.flip {
        contig.iter().rev().map(|&b| comp(b)).collect()
    } else {
        contig.to_ascii_uppercase()
    };
    let f = edge_flank(k);
    let win = |lo: usize, hi: usize| -> (usize, usize) {
        (lo.saturating_sub(f), (hi + f).min(shown.len()))
    };
    for j in p.junctions.iter_mut() {
        let (Some(qa), Some(qb)) = (p.pieces[j.a].q, p.pieces[j.b].q) else {
            continue;
        };
        let (lo, hi) = win(qa.1.min(qb.0), qa.1.max(qb.0));
        let edge = qa.1.min(qb.0);
        j.molecules = Some(edge_molecules(&shown, lo, hi, edge, reads, k));
    }
    let placed: Vec<usize> = (0..p.pieces.len())
        .filter(|&i| p.pieces[i].chrom.is_some())
        .collect();
    if let (Some(&first), Some(&last)) = (placed.first(), placed.last()) {
        if last > first + 1 {
            let inner = &p.pieces[first + 1..last];
            if let (Some(a), Some(b)) = (
                inner.first().and_then(|x| x.q),
                inner.last().and_then(|x| x.q),
            ) {
                let (lo, hi) = win(a.0, b.1);
                p.run_molecules = Some(edge_molecules(&shown, lo, hi, a.0, reads, k));
            }
        }
    }
}

/// How a [`PathPiece::copies`] label reads a margin-1 certificate verdict.
pub(crate) fn copies_label(v: &super::tail_cert::Verdict) -> String {
    use super::tail_cert::Verdict;
    match v {
        Verdict::Pass { .. } => "unique".to_string(),
        Verdict::Fail { other } => format!("other:{}:{}", other.0, other.1),
        Verdict::HighCopy { .. } => "high_copy".to_string(),
        Verdict::ShortForMargin => "short".to_string(),
    }
}

/// The inner pieces of pair paths whose genome-wide uniqueness the report checks: (path index,
/// piece index, bases as the path reads them, chrom, first base, strand).
pub(crate) fn inner_queries(
    paths: &[(&PathPlot, &[u8])],
) -> Vec<(usize, usize, Vec<u8>, String, i64, char)> {
    let mut out = Vec::new();
    for (pi, (p, contig)) in paths.iter().enumerate() {
        if p.kind != "pair" || p.why.is_some() {
            continue;
        }
        let shown: Vec<u8> = if p.flip {
            contig.iter().rev().map(|&b| comp(b)).collect()
        } else {
            contig.to_ascii_uppercase()
        };
        let placed: Vec<usize> = (0..p.pieces.len())
            .filter(|&i| p.pieces[i].chrom.is_some())
            .collect();
        let (Some(&first), Some(&last)) = (placed.first(), placed.last()) else {
            continue;
        };
        for i in first + 1..last {
            let x = &p.pieces[i];
            let (Some(q), Some(c)) = (x.q, x.chrom.clone()) else {
                continue;
            };
            out.push((
                pi,
                i,
                shown[q.0..q.1.min(shown.len())].to_vec(),
                c,
                x.from,
                if x.dir() > 0 { '+' } else { '-' },
            ));
        }
    }
    out
}

/// A model-predicted RefSeq accession (`XM_` / `XR_`), which a curated one outranks.
fn predicted(x: &Transcript) -> bool {
    x.name.starts_with("XM_") || x.name.starts_with("XR_")
}

/// A MANE summary (`--mane-summary`, NCBI's `MANE.<assembly>.v<release>.summary.txt[.gz]`):
/// RefSeq accession without its version -> (the accession as MANE writes it, its status,
/// gene symbol), and the release the file name gives. Report-only.
#[derive(Debug, Clone, Default)]
pub(crate) struct Mane {
    pub by_acc: HashMap<String, (String, ManeStatus, String)>,
    /// `v1.5`, read off the file name; `None` when the name does not say.
    pub release: Option<String>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum ManeStatus {
    Select,
    PlusClinical,
}

/// An accession without its version (`NM_181458.4` -> `NM_181458`).
fn acc_base(acc: &str) -> &str {
    acc.split('.').next().unwrap_or(acc)
}

impl Mane {
    /// Read the `RefSeq_nuc`, `MANE_status` and `symbol` columns, by their header names.
    pub(crate) fn load(path: &std::path::Path) -> anyhow::Result<Mane> {
        use anyhow::Context;
        use std::io::BufRead;
        let file = std::fs::File::open(path)
            .with_context(|| format!("cannot open MANE summary: {}", path.display()))?;
        let reader: Box<dyn BufRead> = if path.extension().and_then(|e| e.to_str()) == Some("gz") {
            Box::new(std::io::BufReader::new(flate2::read::MultiGzDecoder::new(
                file,
            )))
        } else {
            Box::new(std::io::BufReader::new(file))
        };
        let mut cols: Option<(usize, usize, usize)> = None;
        let mut by_acc = HashMap::new();
        for line in reader.lines() {
            let line = line?;
            let f: Vec<&str> = line.split('\t').collect();
            let Some((ia, is, ig)) = cols else {
                let name = |n: &str| f.iter().position(|c| c.trim_start_matches('#') == n);
                cols = Some((
                    name("RefSeq_nuc").context("MANE summary has no RefSeq_nuc column")?,
                    name("MANE_status").context("MANE summary has no MANE_status column")?,
                    name("symbol").context("MANE summary has no symbol column")?,
                ));
                continue;
            };
            let (Some(acc), Some(st)) = (f.get(ia), f.get(is)) else {
                continue;
            };
            let status = match *st {
                "MANE Select" => ManeStatus::Select,
                "MANE Plus Clinical" => ManeStatus::PlusClinical,
                _ => continue,
            };
            if acc.is_empty() {
                continue;
            }
            by_acc.insert(
                acc_base(acc).to_string(),
                (
                    acc.to_string(),
                    status,
                    f.get(ig).copied().unwrap_or("").to_string(),
                ),
            );
        }
        let fname = path
            .file_name()
            .map(|n| n.to_string_lossy().into_owned())
            .unwrap_or_default();
        let release = fname.split('.').enumerate().find_map(|(i, part)| {
            let v = part.strip_prefix('v')?;
            let minor = fname.split('.').nth(i + 1)?;
            (v.chars().all(|c| c.is_ascii_digit()) && minor.chars().all(|c| c.is_ascii_digit()))
                .then(|| format!("v{v}.{minor}"))
        });
        Ok(Mane { by_acc, release })
    }

    fn status(&self, x: &Transcript) -> Option<(ManeStatus, &str)> {
        self.by_acc
            .get(acc_base(&x.name))
            .map(|(acc, st, _)| (*st, acc.as_str()))
    }
}

/// How a transcript's MANE standing reads in the report: `MANE Select v1.5` when the
/// annotation's accession is MANE's exactly, `≈ MANE NM_x.4 (MANE Select v1.5)` when only the
/// version differs, `MANE Select (annotation tag)` for an annotation-tagged one. `None` for none.
fn mane_note(x: &Transcript, mane: Option<&Mane>) -> Option<String> {
    let rel = mane
        .and_then(|m| m.release.clone())
        .unwrap_or_else(|| "release unknown".into());
    if let Some((st, acc)) = mane.and_then(|m| m.status(x)) {
        let what = match st {
            ManeStatus::Select => "MANE Select",
            ManeStatus::PlusClinical => "MANE Plus Clinical",
        };
        return Some(if acc == x.name {
            format!("{what} {rel}")
        } else {
            format!("≈ MANE {acc} ({what} {rel})")
        });
    }
    x.mane.then(|| "MANE Select (annotation tag)".to_string())
}

/// The transcript drawn for `gene` on `chrom`: MANE Select (by `--mane-summary`, matched on the
/// accession without its version, or by the annotation's own tag), then MANE Plus Clinical when
/// the gene has no Select, then coding, then curated before predicted, then the longest span,
/// then the name. With the gene's transcript count on that chromosome.
pub(crate) fn choose_tx<'a>(
    txs: &'a [Transcript],
    gene: &str,
    chrom: &str,
    mane: Option<&Mane>,
) -> Option<(&'a Transcript, usize)> {
    let of: Vec<&Transcript> = txs
        .iter()
        .filter(|x| x.gene == gene && x.chrom == chrom)
        .collect();
    let st = |x: &Transcript| mane.and_then(|m| m.status(x)).map(|(s, _)| s);
    let select = |x: &Transcript| x.mane || st(x) == Some(ManeStatus::Select);
    let has_select = of.iter().any(|x| select(x));
    let rank = |x: &Transcript| {
        if select(x) {
            0
        } else if !has_select && st(x) == Some(ManeStatus::PlusClinical) {
            1
        } else {
            2
        }
    };
    let best = of.iter().copied().min_by_key(|x| {
        (
            rank(x),
            std::cmp::Reverse(x.cds.is_some()),
            predicted(x),
            std::cmp::Reverse(x.end - x.start),
            x.name.clone(),
            x.start,
        )
    })?;
    Some((best, of.len()))
}

/// What one annotation pass must keep for the plots: the genes (name, chrom) the gene pieces
/// name, and the context windows (chrom -> 1-based ranges) of the other placed pieces.
pub(crate) type Needs = (HashSet<(String, String)>, HashMap<String, Vec<(i64, i64)>>);

pub(crate) fn needs(plots: &[&PathPlot]) -> Needs {
    let mut genes = HashSet::new();
    let mut windows: HashMap<String, Vec<(i64, i64)>> = HashMap::new();
    for x in plots.iter().flat_map(|p| p.pieces.iter()) {
        let Some(c) = x.chrom.clone() else {
            continue;
        };
        match &x.gene {
            Some(g) => {
                genes.insert((g.clone(), c));
            }
            None => windows.entry(c).or_default().push(x.context()),
        }
    }
    (genes, windows)
}

/// The chromosomes the plots draw.
pub(crate) fn needed_chroms(plots: &[&PathPlot]) -> HashSet<String> {
    plots
        .iter()
        .flat_map(|p| p.pieces.iter())
        .filter_map(|x| x.chrom.clone())
        .collect()
}

fn tx_key(x: &Transcript) -> String {
    format!("{}@{}:{}", x.name, x.chrom, x.start + 1)
}

fn model(x: &Transcript, n_tx: usize, mane: Option<&Mane>) -> TxModel {
    TxModel {
        name: x.name.clone(),
        gene: x.gene.clone(),
        chrom: x.chrom.clone(),
        strand: x.strand,
        s: x.start as i64 + 1,
        e: x.end as i64,
        cds: x.cds.map(|(s, e)| (s as i64 + 1, e as i64)),
        ex: x
            .exons
            .iter()
            .map(|&(s, e)| (s as i64 + 1, e as i64))
            .collect(),
        mane: x.mane || mane.and_then(|m| m.status(x)).is_some(),
        mane_note: mane_note(x, mane),
        n_tx,
    }
}

/// Give every gene piece its transcript and every other placed piece the genes in its context
/// window (one transcript each, nearest first), and collect what the plots share: the
/// transcripts, the lengths and bands of the chromosomes drawn.
pub(crate) fn finish(
    plots: &mut [&mut PathPlot],
    txs: &[Transcript],
    chrom_lens: &HashMap<String, u64>,
    bands: &HashMap<String, Vec<Band>>,
    mane: Option<&Mane>,
    g: &mut GenomeModels,
) {
    let keep = |t: &Transcript, n: usize, g: &mut GenomeModels| {
        let key = tx_key(t);
        g.tx.entry(key.clone()).or_insert_with(|| model(t, n, mane));
        key
    };
    for p in plots.iter_mut() {
        for x in p.pieces.iter_mut() {
            let Some(chrom) = x.chrom.clone() else {
                continue;
            };
            if let Some(&n) = chrom_lens.get(&chrom) {
                g.chroms.insert(chrom.clone(), n);
            }
            if let Some(b) = bands.get(&chrom) {
                g.bands.insert(chrom.clone(), b.clone());
            }
            match x.gene.as_deref() {
                Some(gene) => {
                    if let Some((t, n)) = choose_tx(txs, gene, &chrom, mane) {
                        x.tx = Some(keep(t, n, g));
                    }
                }
                None => {
                    let (lo, hi) = x.context();
                    let mid = (x.from + x.to) / 2;
                    let mut names: Vec<(i64, &str)> = txs
                        .iter()
                        .filter(|t| t.chrom == chrom && (t.start as i64) < hi && t.end as i64 >= lo)
                        .map(|t| {
                            let d = if mid < t.start as i64 {
                                t.start as i64 - mid
                            } else if mid > t.end as i64 {
                                mid - t.end as i64
                            } else {
                                0
                            };
                            (d, t.gene.as_str())
                        })
                        .collect();
                    names.sort();
                    let mut seen = HashSet::new();
                    names.retain(|(_, n)| seen.insert(*n));
                    x.near = names
                        .into_iter()
                        .take(MAX_NEAR)
                        .filter_map(|(_, n)| choose_tx(txs, n, &chrom, mane))
                        .map(|(t, n)| keep(t, n, g))
                        .collect();
                }
            }
        }
    }
}

/// A chromosome's centromere: the p/q boundary of its `acen` bands (the end of the p one), or
/// the middle of their extent; `None` without `acen` bands.
pub(crate) fn centromere(bands: &[Band]) -> Option<i64> {
    let acen: Vec<&Band> = bands.iter().filter(|b| b.3 == "acen").collect();
    if acen.is_empty() {
        return None;
    }
    acen.iter()
        .find(|b| b.2.starts_with('p'))
        .map(|b| b.1)
        .or_else(|| {
            let lo = acen.iter().map(|b| b.0).min()?;
            let hi = acen.iter().map(|b| b.1).max()?;
            Some((lo + hi) / 2)
        })
}

/// The band (`q14.11`) a 1-based position lies in, or "".
pub(crate) fn band_at(bands: &[Band], pos: i64) -> &str {
    bands
        .iter()
        .find(|b| b.0 < pos && pos <= b.1)
        .map(|b| b.2.as_str())
        .unwrap_or("")
}

/// A chromosome's number for naming and ordering (`chr13` -> `13`).
fn chrom_number(c: &str) -> &str {
    c.strip_prefix("chr").unwrap_or(c)
}

/// Numeric chromosome order: 1..22, then X, Y, then the rest by name.
fn chrom_rank(c: &str) -> (u32, String) {
    let n = chrom_number(c);
    match n.parse::<u32>() {
        Ok(v) => (v, String::new()),
        Err(_) => (
            match n {
                "X" => 100,
                "Y" => 101,
                _ => 200,
            },
            n.to_string(),
        ),
    }
}

/// The implied derivative chromosomes of one call, from its paths (`(contig, path)`: one per
/// PASS junction contig of a pair call, or the call's one path). Sequence only.
///
/// A path is one molecule, so it is one derivative: its first placed piece says which arm of its
/// chromosome stays attached before the first join (read ascending: pter up to its end;
/// descending: qter down to it), its last placed piece which arm follows the last join
/// (ascending: from its start to qter; descending: down to pter), and the derivative is those two
/// arms through the inner pieces. The exception is a `reciprocal` contig (no fragment links its
/// two junctions, and the library could have shown one): it is two junctions, so each adjacent
/// pair of placed pieces is a derivative of its own (`[A, B]` and `[B, A']`). Never a reciprocal
/// the call does not carry.
///
/// Every junction end is a break (each adjacent placed pair's two ends, inner pieces included),
/// and a derivative names every junction it carries, each from its adjacent pair of pieces.
/// Each derivative is read off for centromeres (`centromere` of the bands): one names it
/// `der(N)` and orients it pter-left; none or two flags it, naming the shorter end piece the
/// inference rests on. A derivative whose pieces all lie on one chromosome and whose end pieces
/// read in opposite directions (an inversion-type junction) is not drawn alone: read with nothing
/// else rearranged it is a chromosome reading pter (or qter) twice. When the inversion's other
/// junction is observed too (a two-piece head reading ascending then descending, and a two-piece
/// tail reading descending then ascending, whose breaks nest on one chromosome, allowing the
/// bases each join's pieces share), the two are drawn as one derivative, the chromosome with the
/// stretch between them turned round. Otherwise the inversion a reader expects needs a second
/// junction that is not observed, and [`DerivPanel::withheld`] says so instead. The
/// ISCN is withheld, with the reason, when an inner piece lies on a chromosome neither arm is on
/// or is one of the call's genes (a t() of the arms' bands would not name every break), or when
/// one chromosome's breaks lie in more than one band. No thresholds.
pub(crate) fn derivatives(
    paths: &[(Option<usize>, &PathPlot)],
    chrom_lens: &HashMap<String, u64>,
    bands: &HashMap<String, Vec<Band>>,
    assembly: Option<&str>,
) -> Option<DerivPanel> {
    let mut ders = Vec::new();
    let mut withheld = Vec::new();
    let mut iscn_why: Option<String> = None;
    let mut walls: BTreeMap<String, Vec<i64>> = BTreeMap::new();
    let cen = |c: &str| bands.get(c).and_then(|b| centromere(b));
    // The junction calls some path is the contig of (its own junction): drawn from that path.
    let drawn: std::collections::HashSet<usize> = paths
        .iter()
        .filter_map(|(_, p)| p.own_call)
        .map(|c| c.junction)
        .collect();
    // Every derivative to read: a path's placed pieces (one molecule), or one adjacent pair of
    // them on a reciprocal contig.
    struct Unit<'p> {
        p: &'p PathPlot,
        contig: Option<usize>,
        u: Vec<usize>,
    }
    let mut units: Vec<Unit> = Vec::new();
    for &(contig, p) in paths {
        let placed: Vec<usize> = (0..p.pieces.len())
            .filter(|&i| p.pieces[i].chrom.is_some())
            .collect();
        if placed.len() < 2 {
            continue;
        }
        // Every junction end is a break: the two ends of each adjacent placed pair.
        for w in placed.windows(2) {
            let (x, y) = (&p.pieces[w[0]], &p.pieces[w[1]]);
            walls.entry(x.chrom.clone()?).or_default().push(x.to);
            walls.entry(y.chrom.clone()?).or_default().push(y.from);
        }
        if p.verdict == "reciprocal" {
            // A reciprocal contig is two junctions that no fragment links: one derivative each,
            // except a junction that is another call's own, which that call's path draws.
            for w in placed.windows(2) {
                let call = p
                    .junctions
                    .iter()
                    .find(|j| j.a == w[0] && j.b == w[1])
                    .and_then(|j| j.call);
                if call.is_some_and(|c| !c.own && drawn.contains(&c.junction)) {
                    continue;
                }
                units.push(Unit {
                    p,
                    contig,
                    u: w.to_vec(),
                });
            }
        } else {
            units.push(Unit {
                p,
                contig,
                u: placed,
            });
        }
    }
    // The spanning fragments of the junction call each unit is read from (pair calls only): a
    // path's, the junction its contig represents; one junction of a reciprocal contig, the call
    // that join is, if any.
    let counts = |x: &Unit| -> Vec<usize> {
        if x.contig.is_none() {
            return Vec::new();
        }
        let call = if x.p.verdict == "reciprocal" {
            x.p.junctions
                .iter()
                .find(|j| j.a == x.u[0] && j.b == x.u[1])
                .and_then(|j| j.call)
        } else {
            x.p.own_call
        };
        call.map(|c| c.n_spanning).into_iter().collect()
    };
    let carries = |x: &Unit| -> Vec<String> {
        x.u.windows(2)
            .map(|w| format!("{}::{}", x.p.pieces[w[0]].label, x.p.pieces[w[1]].label))
            .collect()
    };
    // An inversion-type unit (two pieces of one chromosome read in opposite directions): which
    // end of the inversion it is (`head`: read ascending then descending; else descending then
    // ascending), its chromosome, and its two break positions, low and high. Either junction's
    // contig may be read either way round: the break pair and the kind of end are the same.
    let inversion_end = |x: &Unit| -> Option<(bool, String, i64, i64)> {
        let (a, b) = (&x.p.pieces[x.u[0]], &x.p.pieces[x.u[x.u.len() - 1]]);
        let c = a.chrom.clone()?;
        let one =
            x.u.iter()
                .all(|&i| x.p.pieces[i].chrom.as_deref() == Some(&c));
        (one && a.dir() != b.dir()).then(|| (a.dir() > 0, c, a.to.min(b.from), a.to.max(b.from)))
    };
    // The bases both pieces of a two-piece unit claim at its join (`PathJunction::shared`):
    // microhomology, across which the break can sit anywhere.
    let shared = |x: &Unit| -> i64 {
        x.p.junctions
            .iter()
            .find(|j| j.a == x.u[0] && j.b == x.u[1])
            .map_or(0, |j| j.shared as i64)
    };
    // Both junctions of an inversion observed (RPT-3): a head (pter side, its breaks `b1` and
    // `c2`) and a tail (qter side, `c1` and `d`) on one chromosome with b1 < c1 <= c2 < d are
    // one derivative, the chromosome with [c1, c2] turned round; each two-piece unit pairs once.
    //
    // Microhomology (FIXREP-1). Each piece runs through the bases both references spell at its
    // join, so a break pair read off the pieces is moved by up to the join's shared bases `s`
    // toward its partner: with `s` at the head and `s'` at the tail, b1 and c2 can each read up
    // to `s` high (together exactly `s`), c1 and d up to `s'` low. A balanced inversion's
    // two joins mirror the same bases, so with any microhomology its blunt `b1 + 1 = c1` and
    // `c2 + 1 = d` read `b1 = c1` and `c2 = d`, which the strict test refused (both derivatives
    // withheld as "the second junction is not observed"). The tests are therefore relaxed by
    // `s + s'`, which is exact for blunt joins. Among the tails a head pairs with, the nearest
    // (|c1 - b1 - 1| + |d - c2 - 1|, then unit order) is taken.
    let mut partner: Vec<Option<usize>> = vec![None; units.len()];
    for h in 0..units.len() {
        let Some((true, ch, h_lo, h_hi)) =
            inversion_end(&units[h]).filter(|_| units[h].u.len() == 2)
        else {
            continue;
        };
        let mut best: Option<(i64, usize)> = None;
        for t in 0..units.len() {
            if partner[t].is_some() || units[t].u.len() != 2 {
                continue;
            }
            if let Some((false, ct, t_lo, t_hi)) = inversion_end(&units[t]) {
                let s = shared(&units[h]) + shared(&units[t]);
                if ct == ch && h_lo < t_lo + s && t_lo <= h_hi && h_hi < t_hi + s {
                    let d = (t_lo - h_lo - 1).abs() + (t_hi - h_hi - 1).abs();
                    if best.is_none_or(|(bd, _)| d < bd) {
                        best = Some((d, t));
                    }
                }
            }
        }
        if let Some((_, t)) = best {
            partner[h] = Some(t);
            partner[t] = Some(h);
        }
    }
    // A unit with a piece on a chromosome --reference's .fai does not list cannot be drawn to
    // scale: it alone is withheld, with a note naming the chromosome, and an inversion partner
    // is drawn alone. *Change after v0.1.27 (audit 7 C7-071):* one such unit made this function
    // return None, so the whole panel vanished without a word.
    let mut unscaled: Vec<Option<String>> = vec![None; units.len()];
    for (i, x) in units.iter().enumerate() {
        let missing =
            x.u.iter()
                .filter_map(|&k| x.p.pieces[k].chrom.as_deref())
                .find(|c| !chrom_lens.contains_key(*c));
        if let Some(c) = missing {
            unscaled[i] = Some(c.to_string());
            if let Some(t) = partner[i].take() {
                partner[t] = None;
            }
        }
    }
    if let Some(c) = unscaled.iter().flatten().next() {
        tracing::warn!(
            chrom = %c,
            "a derivative's chromosome is not in --reference's .fai; that derivative is withheld"
        );
    }
    for (i, x) in units.iter().enumerate() {
        let (p, contig, u) = (x.p, x.contig, &x.u[..]);
        if let Some(c) = &unscaled[i] {
            let carries_u = carries(x);
            withheld.push(format!(
                "The derivative carrying the DNA junction{} {} is not drawn: {c} is not in \
                 --reference's .fai, so it cannot be drawn to scale.",
                if carries_u.len() == 1 { "" } else { "s" },
                carries_u.join(", "),
            ));
            continue;
        }
        let (ia, ib) = (u[0], u[u.len() - 1]);
        let (a, b) = (&p.pieces[ia], &p.pieces[ib]);
        let (ca, cb) = (a.chrom.clone()?, b.chrom.clone()?);
        let (la, lb) = (*chrom_lens.get(&ca)? as i64, *chrom_lens.get(&cb)? as i64);
        if let Some(t) = partner[i] {
            if t < i {
                continue; // drawn with its partner
            }
            // The inversion: pter up to the first break, the turned stretch read from its high
            // end down, the chromosome on from the last break to qter.
            let (head, tail) = if inversion_end(x).is_some_and(|e| e.0) {
                (x, &units[t])
            } else {
                (&units[t], x)
            };
            let (_, _, h_lo, h_hi) = inversion_end(head)?;
            let (_, _, t_lo, t_hi) = inversion_end(tail)?;
            let end_at = |y: &Unit, pos: i64| {
                let (a, b) = (&y.p.pieces[y.u[0]], &y.p.pieces[y.u[1]]);
                if a.to == pos {
                    a.clone()
                } else {
                    b.clone()
                }
            };
            let (left_piece, right_piece) = (end_at(head, h_lo), end_at(tail, t_hi));
            let left = DerivArm {
                chrom: ca.clone(),
                lo: 1,
                hi: h_lo,
                dir: 1,
                side: left_piece.side,
            };
            let right = DerivArm {
                chrom: ca.clone(),
                lo: t_hi,
                hi: la,
                dir: 1,
                side: right_piece.side,
            };
            let turned = PathPiece {
                label: format!("{ca} segment"),
                side: 'x',
                chrom: Some(ca.clone()),
                from: h_hi,
                to: t_lo,
                len: h_hi - t_lo + 1,
                ..Default::default()
            };
            // Centromeres: the arms', and the turned stretch's (a pericentric inversion).
            let carrying = |lo: i64, hi: i64| cen(&ca).map(|c| lo < c && c < hi);
            let centromeres = match (carrying(1, h_lo), carrying(t_hi, la), carrying(t_lo, h_hi)) {
                (Some(x), Some(y), Some(z)) => Some(x as usize + y as usize + z as usize),
                _ => None,
            };
            let inverted_end = [&left_piece, &right_piece]
                .into_iter()
                .find(|x| x.sense == Some(false));
            let warn = match (centromeres, inverted_end) {
                (Some(1), _) | (None, _) => None,
                (Some(n), Some(e)) => Some(format!(
                    "{} as read: this rests on the contig's end piece {} (inverted) ({} bp). If \
                     that piece is an inserted fragment, the chromosome beyond the contig end is \
                     not observed.",
                    if n == 2 { "Dicentric" } else { "Acentric" },
                    e.label,
                    e.len
                )),
                (Some(_), None) => Some(
                    "Not expected from one simple two-break join: the event is likely more \
                     complex (e.g. an insertion or a further rearrangement); only the junction \
                     is observed."
                        .to_string(),
                ),
            };
            ders.push(Derivative {
                name: format!("derivative {ca}"),
                arms: [left, right],
                inner: vec![turned],
                flipped: false,
                centromeres,
                carries: [carries(head), carries(tail)].concat(),
                contig: head.contig,
                len: head.p.len,
                contig2: tail.contig,
                len2: tail.p.len,
                n_spanning: [counts(head), counts(tail)].concat(),
                warn,
            });
            continue;
        }
        let carries_u = carries(x);
        // Intrachromosomal: every placed piece on one chromosome (a deletion, duplication or
        // inversion product), named generically.
        let one_chrom = u.iter().all(|&i| p.pieces[i].chrom.as_deref() == Some(&ca));
        if one_chrom && a.dir() != b.dir() {
            withheld.push(format!(
                "The derivative carrying the DNA junction{} {} is not drawn: every piece lies \
                 on {ca} and its end pieces read in opposite directions (an inversion-type \
                 junction). Read with nothing else rearranged it would be a {ca} reading {} \
                 at both ends; an inversion needs a second junction, which is not observed. \
                 Only the junction is observed.",
                if carries_u.len() == 1 { "" } else { "s" },
                carries_u.join(", "),
                if a.dir() > 0 { "pter" } else { "qter" },
            ));
            continue;
        }
        for &i in &u[1..u.len() - 1] {
            let x = &p.pieces[i];
            if iscn_why.is_some() {
                break;
            }
            if x.chrom != a.chrom && x.chrom != b.chrom {
                iscn_why = Some(format!(
                    "no ISCN: a derivative carries {} bp of {} between its arms, which a t() \
                     of the arms' chromosomes would leave out",
                    x.len,
                    x.chrom.as_deref().unwrap_or("?")
                ));
            } else if x.side == 'A' || x.side == 'B' {
                iscn_why = Some(format!(
                    "no ISCN: a derivative carries {} bp of the call's gene {} between its \
                     arms, so the bands of its end pieces need not be the bands of the call's \
                     breaks",
                    x.len, x.label
                ));
            }
        }
        let left = if a.dir() > 0 {
            DerivArm {
                chrom: ca.clone(),
                lo: 1,
                hi: a.to,
                dir: 1,
                side: a.side,
            }
        } else {
            DerivArm {
                chrom: ca.clone(),
                lo: a.to,
                hi: la,
                dir: -1,
                side: a.side,
            }
        };
        let right = if b.dir() > 0 {
            DerivArm {
                chrom: cb.clone(),
                lo: b.from,
                hi: lb,
                dir: 1,
                side: b.side,
            }
        } else {
            DerivArm {
                chrom: cb.clone(),
                lo: 1,
                hi: b.from,
                dir: -1,
                side: b.side,
            }
        };
        let mut inner: Vec<PathPiece> = p.pieces[ia + 1..ib].to_vec();
        let carrying = |arm: &DerivArm| cen(&arm.chrom).map(|c| arm.lo < c && c < arm.hi);
        let centromeres = match (carrying(&left), carrying(&right)) {
            (Some(x), Some(y)) => Some(x as usize + y as usize),
            _ => None,
        };
        let mut arms = [left, right];
        // One centromere on an arm read descending: show the bar the other way round, so that
        // arm reads from pter on the left.
        let flipped =
            centromeres == Some(1) && arms.iter().any(|x| carrying(x) == Some(true) && x.dir < 0);
        if flipped {
            arms.reverse();
            for x in arms.iter_mut() {
                x.dir = -x.dir;
            }
            inner.reverse();
            for x in inner.iter_mut() {
                std::mem::swap(&mut x.from, &mut x.to);
                if let Some(o) = x.observed {
                    x.observed = Some((o.1, o.0));
                }
            }
        }
        // An end piece read against its gene's sense (an inverted fragment) may be an inserted
        // piece rather than the chromosome continuing: a reading that rests on it is
        // unresolved. With both end pieces in sense the count stands as read.
        let inverted_end = [a, b].into_iter().find(|x| x.sense == Some(false));
        let name = match centromeres {
            _ if one_chrom => format!("derivative {ca}"),
            Some(1) => {
                let c = arms.iter().find(|x| carrying(x) == Some(true))?;
                format!("der({})", chrom_number(&c.chrom))
            }
            Some(_) if inverted_end.is_some() => "unresolved at the contig end".to_string(),
            Some(2) => "dicentric product".to_string(),
            Some(_) => "acentric product".to_string(),
            None => "derivative".to_string(),
        };
        // One chromosome or two, a product with no centromere or two is noted: the name of an
        // intrachromosomal one says nothing about its centromeres.
        let warn = match (centromeres, inverted_end) {
            (Some(1), _) => None,
            (Some(n), Some(e)) => Some(format!(
                "{} as read: this rests on the contig's end piece {} (inverted) ({} bp). If \
                 that piece is an inserted fragment, the chromosome beyond the contig end is \
                 not observed.",
                if n == 2 { "Dicentric" } else { "Acentric" },
                e.label,
                e.len
            )),
            (Some(_), None) => Some(
                "Not expected from one simple two-break join: the event is likely more \
                 complex (e.g. an insertion or a further rearrangement); only the junction \
                 is observed."
                    .to_string(),
            ),
            (None, _) => None,
        };
        ders.push(Derivative {
            name,
            arms,
            inner,
            flipped,
            centromeres,
            carries: carries_u,
            contig,
            len: p.len,
            contig2: None,
            len2: 0,
            n_spanning: counts(x),
            warn,
        });
    }
    if ders.is_empty() && withheld.is_empty() {
        return None;
    }
    let mut normal: Vec<(String, i64, Vec<i64>)> = walls
        .into_iter()
        .map(|(c, mut w)| {
            w.sort_unstable();
            w.dedup();
            let n = chrom_lens.get(&c).copied().unwrap_or(0) as i64;
            (c, n, w)
        })
        .collect();
    normal.sort_by_key(|(c, ..)| chrom_rank(c));
    let mut iscn_withheld = None;
    let iscn = if normal.len() >= 2 && normal.iter().all(|(c, ..)| bands.contains_key(c)) {
        // One band per chromosome, or the t() would pick one break's band for all of them.
        let split = normal.iter().find_map(|(c, _, w)| {
            let mut bs: Vec<&str> = w.iter().map(|&x| band_at(&bands[c], x)).collect();
            bs.dedup();
            (bs.len() > 1).then(|| {
                format!(
                    "no ISCN: the breaks on {c} lie in more than one band ({})",
                    bs.join(", ")
                )
            })
        });
        match iscn_why.or(split) {
            Some(why) => {
                iscn_withheld = Some(why);
                None
            }
            None => {
                let (cs, bs): (Vec<&str>, Vec<&str>) = normal
                    .iter()
                    .map(|(c, _, w)| (chrom_number(c), band_at(&bands[c], w[0])))
                    .unzip();
                Some(format!(
                    "seq[{}] t({})({})",
                    assembly.unwrap_or("unknown assembly"),
                    cs.join(";"),
                    bs.join(";")
                ))
            }
        }
    } else {
        None
    };
    Some(DerivPanel {
        iscn,
        iscn_withheld,
        normal,
        ders,
        withheld,
    })
}

/// The assembly a reference is, by chromosome 1's length (`1` or `chr1`): GRCh38 or GRCh37.
/// `None` for any other.
pub(crate) fn assembly_name(contigs: &[(String, usize)]) -> Option<&'static str> {
    let n = contigs
        .iter()
        .find(|(c, _)| chrom_number(c) == "1")
        .map(|(_, n)| *n)?;
    match n {
        248_956_422 => Some("GRCh38"),
        249_250_621 => Some("GRCh37"),
        _ => None,
    }
}

/// UCSC `cytoBand.txt[.gz]` rows for `chroms` (the reference's names). A row matches a
/// chromosome by name, or failing that with the `chr` prefix ignored (`1` and `chr1` are one
/// chromosome; the mitochondrion is never matched across namings), so a b37 reference and a
/// UCSC band file agree.
pub(crate) fn load_cytobands(
    path: &std::path::Path,
    chroms: &HashSet<String>,
) -> anyhow::Result<HashMap<String, Vec<Band>>> {
    use anyhow::Context;
    use std::io::BufRead;
    let file = std::fs::File::open(path)
        .with_context(|| format!("cannot open cytoband file: {}", path.display()))?;
    let reader: Box<dyn BufRead> = if path.extension().and_then(|e| e.to_str()) == Some("gz") {
        Box::new(std::io::BufReader::new(flate2::read::MultiGzDecoder::new(
            file,
        )))
    } else {
        Box::new(std::io::BufReader::new(file))
    };
    let mut exact: HashMap<String, Vec<Band>> = HashMap::new();
    let mut other: HashMap<String, Vec<Band>> = HashMap::new();
    let by_norm: HashMap<String, &String> = chroms
        .iter()
        .filter_map(|c| crate::artifact_identity::normalized(c).map(|n| (n, c)))
        .collect();
    for line in reader.lines() {
        let line = line?;
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 5 {
            continue;
        }
        let (Ok(s), Ok(e)) = (f[1].parse::<i64>(), f[2].parse::<i64>()) else {
            continue;
        };
        let band = (s, e, f[3].to_string(), f[4].to_string());
        if chroms.contains(f[0]) {
            exact.entry(f[0].to_string()).or_default().push(band);
        } else if let Some(c) =
            crate::artifact_identity::normalized(f[0]).and_then(|n| by_norm.get(&n))
        {
            other.entry((*c).clone()).or_default().push(band);
        }
    }
    for (c, v) in other {
        exact.entry(c).or_insert(v);
    }
    for v in exact.values_mut() {
        v.sort();
    }
    Ok(exact)
}

#[cfg(test)]
mod tests {
    use super::super::anatomy::Segment;
    use super::*;

    /// Deterministic pseudo-random bases.
    fn gen(seed: u64, n: usize) -> Vec<u8> {
        let mut x = seed
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (0..n)
            .map(|_| {
                x = x
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                b"ACGT"[(x >> 33) as usize % 4]
            })
            .collect()
    }

    struct Genome(HashMap<&'static str, Vec<u8>>);

    impl Genome {
        fn new() -> Self {
            Genome(
                [
                    ("chr1", gen(1, 3000)),
                    ("chr2", gen(2, 3000)),
                    ("chr3", gen(3, 3000)),
                ]
                .into(),
            )
        }
        fn get(&self, chrom: &str, lo: i64, hi: i64) -> Option<Vec<u8>> {
            let s = self.0.get(chrom)?;
            if lo < 1 || lo as usize > s.len() {
                return None;
            }
            Some(s[lo as usize - 1..(hi as usize).min(s.len())].to_vec())
        }
        /// 1-based inclusive, read forward (`from <= to`) or as the reverse complement.
        fn read(&self, chrom: &str, from: i64, to: i64) -> Vec<u8> {
            if from <= to {
                self.get(chrom, from, to).unwrap()
            } else {
                self.get(chrom, to, from)
                    .unwrap()
                    .iter()
                    .rev()
                    .map(|&b| comp(b))
                    .collect()
            }
        }
    }

    fn seg(
        q: (usize, usize),
        chrom: &str,
        r: (i64, i64),
        fwd: bool,
        gene: (&str, u32),
        strand: char,
    ) -> Segment {
        Segment {
            q_start: q.0,
            q_end: q.1,
            chrom: chrom.into(),
            r_start: r.0,
            r_end: r.1,
            forward: fwd,
            gene: gene.0.into(),
            gene_idx: gene.1,
            dist_to_tx: 0,
            strand,
            host: None,
            indels: Vec::new(),
            copies: 1,
        }
    }

    const A: (&str, u32) = ("GENEA", 0);
    const B: (&str, u32) = ("GENEB", 1);

    fn anatomy(segments: Vec<Segment>) -> Anatomy {
        Anatomy {
            segments,
            unplaced: Vec::new(),
            complexity: Vec::new(),
            linking: None,
            linking_reach: None,
            walled: vec![],
            join_ci: Vec::new(),
            k: 23,
        }
    }

    /// A '+' gene read forward into a '-' gene read in its sense (reverse): two pieces, one
    /// junction whose windows are the reference around each end, in the path's direction.
    #[test]
    fn a_two_gene_contig_is_two_pieces_and_one_junction_at_base_scale() {
        let g = Genome::new();
        // chr1 1001..1100 forward, then chr2 2000 down to 1901 (reverse complement).
        let contig = [g.read("chr1", 1001, 1100), g.read("chr2", 2000, 1901)].concat();
        let a = anatomy(vec![
            seg((0, 100), "chr1", (1000, 1100), true, A, '+'),
            seg((100, 200), "chr2", (1900, 2000), false, B, '-'),
        ]);
        let mut f = |c: &str, lo: i64, hi: i64| g.get(c, lo, hi);
        let p = pair_path(&a, &contig, 0, Some(false), "call", Some(&mut f));
        assert_eq!(p.why, None);
        assert_eq!(p.pieces.len(), 2);
        let (x, y) = (&p.pieces[0], &p.pieces[1]);
        assert_eq!((x.from, x.to, x.side), (1001, 1100, 'A'));
        assert_eq!((y.from, y.to, y.side), (2000, 1901, 'B'));
        let j = &p.junctions[0];
        assert_eq!((j.pa, j.pb), (1100, 2000));
        // wa: the last WIN read bases of A, then the reference A leaves.
        assert_eq!(
            j.wa.as_bytes(),
            g.read("chr1", 1100 - 17, 1100 + 18).as_slice()
        );
        // wb: the reference before B's first base in B's reading direction, then B.
        assert_eq!(
            j.wb.as_bytes(),
            g.read("chr2", 2000 + 18, 2000 - 17).as_slice()
        );
        assert_eq!(&j.wa.as_bytes()[..WIN], &contig[100 - WIN..100]);
        assert_eq!(&j.wb.as_bytes()[WIN..], &contig[100..100 + WIN]);
        assert_eq!((j.ins, j.shared), (0, 0));
    }

    /// Bases both segments claim go to the first piece: the second's window starts past them.
    /// An uncovered stretch long enough is a piece of its own, with no chromosome, and the
    /// junction across it carries the inserted bases.
    #[test]
    fn shared_bases_go_to_the_first_piece_and_an_insert_is_a_piece() {
        let g = Genome::new();
        let ins = b"ACGTACGTACGTAC";
        let contig = [
            g.read("chr1", 1001, 1100),
            ins.to_vec(),
            g.read("chr2", 1001, 1100),
        ]
        .concat();
        let a = anatomy(vec![
            seg((0, 100), "chr1", (1000, 1100), true, A, '+'),
            seg((114, 214), "chr2", (1000, 1100), true, B, '+'),
        ]);
        let p = pair_path(&a, &contig, 0, Some(false), "display", None);
        assert_eq!(p.pieces.iter().map(|x| x.side).collect::<String>(), "AuB");
        assert_eq!(p.pieces[1].q, Some((100, 114)));
        let j = &p.junctions[0];
        assert_eq!((j.a, j.b, j.ins), (0, 2, 14));
        assert_eq!(j.ins_seq.as_bytes(), ins);
        assert!(j.wa.is_empty(), "no reference, no windows");

        let a2 = anatomy(vec![
            seg((0, 105), "chr1", (1000, 1105), true, A, '+'),
            seg((100, 200), "chr2", (1000, 1100), true, B, '+'),
        ]);
        let p2 = pair_path(&a2, &contig[..200], 0, Some(false), "display", None);
        let j2 = &p2.junctions[0];
        assert_eq!((j2.shared, j2.pa, j2.pb), (5, 1105, 1006));
    }

    /// A four-segment contig with a small inverted piece of its first gene, 2 bp shared at one
    /// join, a 6 bp insert at the next and a 1 bp one after: every interior unplaced base is a
    /// piece, the inverted piece says so, and there is one junction per pair of placed pieces.
    #[test]
    fn a_multi_piece_contig_keeps_its_inverted_piece_and_every_insert() {
        let a = anatomy(vec![
            seg((0, 195), "chr1", (1000, 1195), true, A, '+'),
            seg((193, 219), "chr1", (1300, 1326), false, A, '+'),
            seg((225, 300), "chr2", (2000, 2075), true, B, '+'),
            seg((301, 400), "chr2", (2075, 2174), true, B, '+'),
        ]);
        let p = pair_path(&a, &[b'C'; 400], 0, None, "call", None);
        assert!(!p.flip, "most bases read in sense as stored");
        assert_eq!(p.order, "sense");
        let kinds: Vec<(&str, Option<bool>, i64)> = p
            .pieces
            .iter()
            .map(|x| (x.label.as_str(), x.sense, x.len))
            .collect();
        assert_eq!(
            kinds,
            [
                ("GENEA", Some(true), 195),
                ("GENEA", Some(false), 26),
                ("unplaced", None, 6),
                ("GENEB", Some(true), 75),
                ("unplaced", None, 1),
                ("GENEB", Some(true), 99),
            ]
        );
        let j: Vec<(usize, usize, usize, usize)> = p
            .junctions
            .iter()
            .map(|j| (j.a, j.b, j.shared, j.ins))
            .collect();
        assert_eq!(j, [(0, 1, 2, 0), (1, 3, 0, 6), (3, 5, 0, 1)]);
        assert_eq!(p.junctions[1].ins_seq, "CCCCCC");
    }

    /// A reciprocal contig (A, B, A'): three pieces and two junctions.
    #[test]
    fn a_reciprocal_contig_reads_as_two_junctions() {
        let mut a = anatomy(vec![
            seg((0, 200), "chr1", (1000, 1200), true, A, '+'),
            seg((200, 260), "chr2", (1000, 1060), true, B, '+'),
            seg((260, 460), "chr1", (1200, 1400), true, A, '+'),
        ]);
        a.complexity = vec!["segments:3".into()];
        a.resolve_linking(
            0,
            crate::fusions::anatomy::LinkReach {
                needed: 100,
                library: Some(200),
                crossing: 0,
            },
        );
        let p = pair_path(&a, &[b'A'; 460], 0, None, "call", None);
        assert_eq!(p.verdict, "reciprocal");
        assert_eq!(p.order, "sense");
        assert_eq!(p.junctions.len(), 2);
        assert_eq!(
            p.pieces
                .iter()
                .map(|x| x.label.as_str())
                .collect::<Vec<_>>(),
            ["GENEA", "GENEB", "GENEA"]
        );
        assert_eq!(p.chain.as_deref(), Some("GENEA::GENEB | GENEB::GENEA"));
    }

    /// The display can be the reverse complement: pieces swap order and each turns.
    #[test]
    fn a_flipped_contig_reads_its_pieces_the_other_way() {
        let a = anatomy(vec![
            seg((0, 100), "chr1", (1000, 1100), true, A, '-'),
            seg((100, 300), "chr2", (5000, 5200), true, B, '-'),
        ]);
        // Both genes '-' read forward: antisense as stored, so the chain's orientation flips.
        let p = pair_path(&a, &[b'A'; 300], 0, None, "call", None);
        assert!(p.flip);
        let x = &p.pieces[0];
        assert_eq!(
            (x.label.as_str(), x.from, x.to, x.q),
            ("GENEB", 5200, 5001, Some((0, 200)))
        );
    }

    /// No segment: no plot, and the reason says so.
    #[test]
    fn a_contig_with_no_anatomy_draws_nothing_and_says_why() {
        let p = pair_path(&anatomy(vec![]), &[b'A'; 300], 0, None, "display", None);
        assert!(p.why.as_deref().unwrap().contains("no segment"));
        let j = serde_json::to_value(&p).unwrap();
        assert!(j["pieces"].as_array().unwrap().is_empty());
        assert_eq!(j["len"], 300);
    }

    fn span(name: &str, chrom: &str, start: i64, end: i64) -> GeneSpan {
        GeneSpan {
            name: name.into(),
            chrom: chrom.into(),
            start,
            end,
        }
    }

    /// Audit 7 C7-069: arms whose foreign boundaries cross (x's segment would start at 1000 and
    /// run right, y's end at 996) bracket no reference base: the bridge span is -3, the arms
    /// overlap by 3 bases. The segment is drawn as that overlap, never as a 5-base reverse-strand
    /// stretch of reference from 1000 down to 996.
    #[test]
    fn crossed_bridge_arms_are_drawn_as_an_overlap_not_reference() {
        let x = BridgeArm {
            gene: span("GENEA", "chr1", 1001, 2500),
            wall: 1500,
            junction_right: false,
            foreign_chrom: "chr3".into(),
            boundary: 1000,
            foreign_extends_right: true,
            foreign_len: 50,
        };
        let y = BridgeArm {
            gene: span("GENEB", "chr2", 1001, 2800),
            wall: 2001,
            junction_right: false,
            foreign_chrom: "chr3".into(),
            boundary: 996,
            foreign_extends_right: false,
            foreign_len: 50,
        };
        let p = bridged_path([&x, &y], "5to3", None);
        let seg = &p.pieces[1];
        assert_eq!(seg.label, "chr3: arms overlap 3 bp", "{seg:?}");
        assert_eq!(seg.len, 0, "no reference base is bracketed");
        assert_eq!(seg.from, seg.to, "no direction");
    }

    /// A bridged call over three chromosomes: gene A from its 5' end to its wall, the segment
    /// between the arms' foreign boundaries (read only at its ends), gene B from its wall to its
    /// 3' end; two junctions at the arms' boundaries.
    #[test]
    fn a_bridged_call_is_gene_segment_gene_across_three_chromosomes() {
        let g = Genome::new();
        // Gene A kept above its wall at 1500, the foreign sequence below it.
        let x = BridgeArm {
            gene: span("GENEA", "chr1", 1001, 2500),
            wall: 1500,
            junction_right: false,
            foreign_chrom: "chr3".into(),
            boundary: 1000,
            foreign_extends_right: true,
            foreign_len: 111,
        };
        // Gene B: its wall at 2001, the foreign sequence below it, kept above.
        let y = BridgeArm {
            gene: span("GENEB", "chr2", 1001, 2800),
            wall: 2001,
            junction_right: false,
            foreign_chrom: "chr3".into(),
            boundary: 1400,
            foreign_extends_right: false,
            foreign_len: 119,
        };
        let mut f = |c: &str, lo: i64, hi: i64| g.get(c, lo, hi);
        let p = bridged_path([&x, &y], "5to3", Some(&mut f));
        assert_eq!(p.kind, "bridged");
        let pc = &p.pieces;
        assert_eq!((pc[0].from, pc[0].to), (2500, 1500));
        assert_eq!(
            (pc[1].label.as_str(), pc[1].from, pc[1].to, pc[1].len),
            ("chr3 segment", 1000, 1400, 401)
        );
        assert_eq!(pc[1].observed, Some((111, 119)));
        assert_eq!(pc[1].context(), (700, 1700));
        assert_eq!((pc[2].from, pc[2].to), (2001, 2800));
        let chroms: Vec<_> = pc.iter().map(|x| x.chrom.clone().unwrap()).collect();
        assert_eq!(chroms, ["chr1", "chr3", "chr2"]);
        assert_eq!(p.junctions.len(), 2);
        let j = &p.junctions[0];
        assert_eq!(
            j.wa.as_bytes(),
            g.read("chr1", 1500 + 17, 1500 - 18).as_slice()
        );
        assert_eq!(
            j.wb.as_bytes(),
            g.read("chr3", 1000 - 18, 1000 + 17).as_slice()
        );
        let j2 = &p.junctions[1];
        assert_eq!((j2.pa, j2.pb), (1400, 2001));
    }

    /// A named breakend: the gene to its wall, then the tail at the partner in its strand; with
    /// the partner 5', the tail first, read into the junction.
    #[test]
    fn a_named_breakend_is_the_gene_then_the_partner_tail() {
        let gene = span("GENEA", "chr1", 1001, 2000);
        let tail = NamedTail {
            partner: span("GENEP", "chr2", 1001, 2000),
            pos: 1500,
            strand: '-',
            len: 100,
        };
        let p = named_path(&gene, 1800, None, true, &tail, true, "5to3", None);
        assert_eq!(p.kind, "named");
        assert_eq!((p.pieces[0].from, p.pieces[0].to), (1001, 1800));
        assert_eq!(
            (p.pieces[1].from, p.pieces[1].to, p.pieces[1].len),
            (1500, 1401, 100)
        );
        let q = named_path(&gene, 1800, None, true, &tail, false, "5to3", None);
        assert_eq!(q.pieces[0].label, "GENEP");
        assert_eq!((q.pieces[0].from, q.pieces[0].to), (1401, 1500));
        assert_eq!((q.pieces[1].from, q.pieces[1].to), (1800, 1001));
        assert_eq!((q.junctions[0].pa, q.junctions[0].pb), (1500, 1800));
    }

    fn tx(name: &str, gene: &str, exons: &[(usize, usize)], coding: bool) -> Transcript {
        Transcript {
            name: name.into(),
            gene: gene.into(),
            chrom: "chr1".into(),
            strand: '+',
            start: exons[0].0,
            end: exons[exons.len() - 1].1,
            cds: coding.then(|| (exons[0].0, exons[exons.len() - 1].1)),
            exons: exons.to_vec(),
            mane: false,
        }
    }

    /// MANE Select first; then coding, curated over predicted, longest.
    #[test]
    fn the_transcript_is_mane_then_longest_coding() {
        let nc = tx("NR_1", "GENEA", &[(0, 10), (900, 1000)], false);
        let short = tx("NM_2", "GENEA", &[(100, 200), (300, 400)], true);
        let long = tx("NM_3", "GENEA", &[(50, 200), (300, 700)], true);
        let xm = tx("XM_4", "GENEA", &[(0, 200), (300, 950)], true);
        let mut txs = vec![nc, short.clone(), long, xm];
        assert_eq!(
            choose_tx(&txs, "GENEA", "chr1", None).map(|(t, n)| (t.name.as_str(), n)),
            Some(("NM_3", 4))
        );
        txs.push(Transcript {
            mane: true,
            name: "NM_5".into(),
            ..short
        });
        assert_eq!(
            choose_tx(&txs, "GENEA", "chr1", None).unwrap().0.name,
            "NM_5"
        );
        assert!(choose_tx(&txs, "GENEA", "chr2", None).is_none());
    }

    /// With a MANE summary: its Select wins over a longer coding transcript, matched without the
    /// version (and the note says when the version differs); Plus Clinical only for a gene with no
    /// Select; the release comes from the file name.
    #[test]
    fn a_mane_summary_picks_select_then_plus_clinical() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("MANE.GRCh38.v9.7.summary.txt");
        std::fs::write(
            &p,
            "#NCBI_GeneID\tsymbol\tname\tRefSeq_nuc\tMANE_status\n\
             GeneID:1\tGENEA\ta\tNM_2.5\tMANE Select\n\
             GeneID:2\tGENEB\tb\tNM_7.1\tMANE Plus Clinical\n\
             GeneID:3\tGENEC\tc\tNM_8.1\tMANE Plus Clinical\n\
             GeneID:3\tGENEC\tc\tNM_9.2\tMANE Select\n",
        )
        .unwrap();
        let m = Mane::load(&p).unwrap();
        assert_eq!(m.release.as_deref(), Some("v9.7"));
        let mut short = tx("NM_2.4", "GENEA", &[(100, 200), (300, 400)], true);
        let long = tx("NM_3.1", "GENEA", &[(50, 200), (300, 700)], true);
        let txs = vec![short.clone(), long.clone()];
        assert_eq!(
            choose_tx(&txs, "GENEA", "chr1", None).unwrap().0.name,
            "NM_3.1"
        );
        let (t, _) = choose_tx(&txs, "GENEA", "chr1", Some(&m)).unwrap();
        assert_eq!(
            t.name, "NM_2.4",
            "MANE's accession, though the annotation has version 4"
        );
        assert_eq!(
            model(t, 2, Some(&m)).mane_note.as_deref(),
            Some("≈ MANE NM_2.5 (MANE Select v9.7)")
        );
        short.name = "NM_2.5".into();
        assert_eq!(
            model(&short, 2, Some(&m)).mane_note.as_deref(),
            Some("MANE Select v9.7")
        );
        assert_eq!(model(&long, 2, Some(&m)).mane_note, None);
        let mk = |n: &str, g: &str, e: &[(usize, usize)]| tx(n, g, e, true);
        let b = vec![
            mk("NM_6.1", "GENEB", &[(0, 900)]),
            mk("NM_7.1", "GENEB", &[(0, 100)]),
        ];
        assert_eq!(
            choose_tx(&b, "GENEB", "chr1", Some(&m)).unwrap().0.name,
            "NM_7.1",
            "Plus Clinical when the gene has no Select"
        );
        let c = vec![
            mk("NM_8.1", "GENEC", &[(0, 900)]),
            mk("NM_9.2", "GENEC", &[(0, 100)]),
        ];
        assert_eq!(
            choose_tx(&c, "GENEC", "chr1", Some(&m)).unwrap().0.name,
            "NM_9.2",
            "Select over Plus Clinical"
        );
    }

    /// The shared table: each gene piece names its transcript, a non-gene piece the genes in its
    /// context window, chromosomes carry their lengths and bands; nothing about reads.
    #[test]
    fn finish_names_transcripts_and_collects_lengths_and_bands() {
        let x = BridgeArm {
            gene: span("GENEA", "chr1", 1001, 2000),
            wall: 1800,
            junction_right: true,
            foreign_chrom: "chr2".into(),
            boundary: 1000,
            foreign_extends_right: true,
            foreign_len: 50,
        };
        let y = BridgeArm {
            gene: span("GENEB", "chr3", 1001, 2000),
            wall: 1500,
            junction_right: true,
            foreign_chrom: "chr2".into(),
            boundary: 1200,
            foreign_extends_right: false,
            foreign_len: 60,
        };
        let mut p = bridged_path([&x, &y], "index", None);
        let mut gz = tx("NM_Z", "GENEZ", &[(1300, 1400), (1500, 1600)], true);
        gz.chrom = "chr2".into();
        let mut far = tx("NM_F", "GENEF", &[(2600, 2700)], true);
        far.chrom = "chr2".into();
        let txs = vec![
            tx("NM_A", "GENEA", &[(1000, 1100), (1700, 2000)], true),
            gz,
            far,
        ];
        let lens: HashMap<String, u64> = [("chr1", 3000), ("chr2", 3000), ("chr3", 3000)]
            .iter()
            .map(|&(c, n)| (c.to_string(), n))
            .collect();
        let bands: HashMap<String, Vec<Band>> = [(
            "chr1".to_string(),
            vec![(0, 3000, "p11".to_string(), "gneg".to_string())],
        )]
        .into();
        let mut g = GenomeModels::default();
        finish(&mut [&mut p], &txs, &lens, &bands, None, &mut g);
        assert_eq!(p.pieces[0].tx.as_deref(), Some("NM_A@chr1:1001"));
        assert_eq!(p.pieces[2].tx, None, "no transcript for GENEB");
        assert_eq!(
            p.pieces[1].near,
            vec!["NM_Z@chr2:1301".to_string()],
            "the gene in the segment's window, not the one beyond it"
        );
        assert_eq!(g.tx["NM_A@chr1:1001"].ex[1], (1701, 2000));
        assert_eq!(g.chroms.len(), 3);
        assert_eq!(g.bands["chr1"].len(), 1);
        assert!(!g.bands.contains_key("chr2"));
        let j = serde_json::to_value(&p).unwrap();
        assert_eq!(j["pieces"][1]["side"], "x");
        assert_eq!(j["pieces"][1]["observed"][1], 60);
        assert!(j["pieces"][2].get("tx").is_none());
        assert_eq!(j["junctions"][0]["pa"], 1800);
    }

    /// Two chromosomes with a centromere each: chr1 (1,000 bp, centromere at 400) and chr2
    /// (800 bp, centromere at 300), bands p1/q1 either side.
    fn geometry() -> (HashMap<String, u64>, HashMap<String, Vec<Band>>) {
        let b = |c: i64, n: i64| {
            vec![
                (0, c - 50, "p1".to_string(), "gneg".to_string()),
                (c - 50, c, "p11".to_string(), "acen".to_string()),
                (c, c + 50, "q11".to_string(), "acen".to_string()),
                (c + 50, n, "q1".to_string(), "gpos50".to_string()),
            ]
        };
        (
            [("chr1".to_string(), 1000), ("chr2".to_string(), 800)].into(),
            [
                ("chr1".to_string(), b(400, 1000)),
                ("chr2".to_string(), b(300, 800)),
            ]
            .into(),
        )
    }

    fn piece(label: &str, chrom: &str, from: i64, to: i64, sense: bool) -> PathPiece {
        PathPiece {
            label: label.into(),
            gene: Some(label.into()),
            side: if label == "GENEA" { 'A' } else { 'B' },
            chrom: Some(chrom.into()),
            from,
            to,
            len: (to - from).abs() + 1,
            sense: Some(sense),
            ..Default::default()
        }
    }

    fn path(pieces: Vec<PathPiece>, len: usize) -> PathPlot {
        PathPlot {
            pieces,
            len,
            source: "call",
            ..PathPlot::none("pair", "")
        }
    }

    /// A junction and its reciprocal: two monocentric derivatives, each keeping the arm of its
    /// first chromosome before the break and of its second after it.
    #[test]
    fn a_chromosome_missing_from_the_reference_withholds_only_its_derivative() {
        // Audit 7 C7-071: one unit on a chromosome absent from --reference's .fai made
        // derivatives() return None for the whole panel, silently. Now only that derivative is
        // withheld, with a note naming the chromosome, and the others are drawn.
        let (lens, bands) = geometry();
        let mut j = path(
            vec![
                piece("GENEA", "chr1", 500, 600, true),
                piece("GENEB", "chr2", 500, 560, true),
            ],
            161,
        );
        let mut k = path(
            vec![
                piece("GENEA", "chr1", 500, 600, true),
                piece("GENEC", "chrUnplaced", 500, 560, true),
            ],
            161,
        );
        j.why = None;
        k.why = None;
        let d = derivatives(&[(Some(0), &j), (Some(1), &k)], &lens, &bands, None)
            .expect("the panel is drawn");
        assert_eq!(d.ders.len(), 1, "the chr1-chr2 derivative is drawn");
        assert!(
            d.withheld.iter().any(|w| w.contains("chrUnplaced")),
            "{:?}",
            d.withheld
        );
    }

    #[test]
    fn a_reciprocal_pair_gives_two_monocentric_derivatives() {
        let (lens, bands) = geometry();
        let mut j = path(
            vec![
                piece("GENEA", "chr1", 500, 600, true),
                piece("GENEB", "chr2", 500, 560, true),
            ],
            161,
        );
        let mut r = path(
            vec![
                piece("GENEB", "chr2", 440, 499, true),
                piece("GENEA", "chr1", 601, 700, true),
            ],
            160,
        );
        j.why = None;
        r.why = None;
        let d = derivatives(
            &[(Some(0), &j), (Some(1), &r)],
            &lens,
            &bands,
            Some("GRCh38"),
        )
        .unwrap();
        assert_eq!(d.ders.len(), 2);
        let (x, y) = (&d.ders[0], &d.ders[1]);
        assert_eq!(x.name, "der(1)");
        assert_eq!(
            (x.arms[0].lo, x.arms[0].hi, x.arms[1].lo, x.arms[1].hi),
            (1, 600, 500, 800)
        );
        assert_eq!(y.name, "der(2)");
        assert_eq!(
            (
                y.arms[0].chrom.as_str(),
                y.arms[0].hi,
                y.arms[1].lo,
                y.arms[1].hi
            ),
            ("chr2", 499, 601, 1000)
        );
        assert_eq!(x.centromeres, Some(1));
        assert!(x.warn.is_none() && !x.flipped);
        assert_eq!(d.iscn.as_deref(), Some("seq[GRCh38] t(1;2)(q1;q1)"));
        assert_eq!(d.normal[0], ("chr1".to_string(), 1000, vec![600, 601]));
    }

    /// A contig whose last piece is a short inverted fragment of the first gene: both arms then
    /// carry chr1's centromere, and the flag names the piece the inference rests on.
    #[test]
    fn a_short_inverted_end_piece_is_flagged_dicentric() {
        let (lens, bands) = geometry();
        let mut p = path(
            vec![
                piece("GENEA", "chr1", 500, 600, true),
                piece("GENEB", "chr2", 500, 560, true),
                piece("GENEA", "chr1", 650, 620, false),
            ],
            200,
        );
        p.why = None;
        let d = derivatives(&[(Some(3), &p)], &lens, &bands, None).unwrap();
        let x = &d.ders[0];
        assert_eq!(
            x.name, "unresolved at the contig end",
            "it rests on an inverted end piece: not called dicentric"
        );
        assert_eq!(x.centromeres, Some(2));
        assert_eq!((x.arms[1].lo, x.arms[1].hi, x.arms[1].dir), (1, 650, -1));
        let w = x.warn.as_deref().unwrap();
        assert!(w.starts_with("Dicentric as read"), "{w}");
        assert!(w.contains("GENEA (inverted) (31 bp)"), "{w}");
        assert_eq!(x.inner.len(), 1);
    }

    /// Both end pieces read in their gene's sense, the genes in opposite orientation, and both
    /// arms carry a centromere: a dicentric product as read, which one simple two-break join
    /// cannot make, and the warning says so.
    #[test]
    fn two_sense_end_pieces_with_two_centromeres_are_dicentric() {
        let (lens, bands) = geometry();
        let mut p = path(
            vec![
                piece("GENEA", "chr1", 500, 600, true),
                piece("GENEB", "chr2", 400, 350, true),
            ],
            152,
        );
        p.why = None;
        let d = derivatives(&[(Some(0), &p)], &lens, &bands, None).unwrap();
        let x = &d.ders[0];
        assert_eq!(x.name, "dicentric product");
        assert!(
            x.warn
                .as_deref()
                .unwrap()
                .starts_with("Not expected from one simple two-break join"),
            "{:?}",
            x.warn
        );
    }

    /// One junction: one derivative, and no reciprocal is invented. A centromere on the arm read
    /// descending turns the display so that arm reads from pter.
    #[test]
    fn a_single_junction_gives_one_derivative_turned_pter_left() {
        let (lens, bands) = geometry();
        // GENEA read descending to its break at 700 keeps chr1's qter side (no centromere);
        // GENEB read descending from 350 keeps chr2's pter side, which carries its centromere.
        let mut p = path(
            vec![
                piece("GENEA", "chr1", 900, 700, true),
                piece("GENEB", "chr2", 350, 300, true),
            ],
            250,
        );
        p.why = None;
        let d = derivatives(&[(Some(0), &p)], &lens, &bands, None).unwrap();
        assert_eq!(d.ders.len(), 1);
        let x = &d.ders[0];
        assert_eq!(x.name, "der(2)");
        assert!(
            x.flipped,
            "chr2's arm reads descending: shown the other way round"
        );
        assert_eq!(
            (
                x.arms[0].chrom.as_str(),
                x.arms[0].lo,
                x.arms[0].hi,
                x.arms[0].dir
            ),
            ("chr2", 1, 350, 1)
        );
        assert_eq!(
            (
                x.arms[1].chrom.as_str(),
                x.arms[1].lo,
                x.arms[1].hi,
                x.arms[1].dir
            ),
            ("chr1", 700, 1000, 1)
        );
    }

    /// A bridged call: the bracketed segment is an inner piece at the join.
    #[test]
    fn a_bridged_call_carries_its_segment_at_the_join() {
        let (lens, bands) = geometry();
        let x = BridgeArm {
            gene: span("GENEA", "chr1", 450, 700),
            wall: 600,
            junction_right: true,
            foreign_chrom: "chr2".into(),
            boundary: 100,
            foreign_extends_right: true,
            foreign_len: 30,
        };
        let y = BridgeArm {
            gene: span("GENEB", "chr1", 750, 900),
            wall: 800,
            junction_right: false,
            foreign_chrom: "chr2".into(),
            boundary: 180,
            foreign_extends_right: false,
            foreign_len: 40,
        };
        let p = bridged_path([&x, &y], "5to3", None);
        let d = derivatives(&[(None, &p)], &lens, &bands, None).unwrap();
        let der = &d.ders[0];
        assert_eq!(der.inner.len(), 1);
        assert_eq!(der.inner[0].label, "chr2 segment");
        assert_eq!(der.inner[0].observed, Some((30, 40)));
        assert_eq!(
            der.name, "der(1)",
            "the segment is on another chromosome: not intrachromosomal"
        );
        assert!(d.iscn.is_none(), "both end pieces on chr1: no t() name");
    }

    /// A complex contig: an outer piece of chr1 labelled by its host gene, a short inner piece
    /// of the call's gene A on chr1, then gene B on chr2. Two DNA junctions, one molecule: one
    /// derivative that names both junctions (never the outer pieces' labels joined, which is no
    /// junction on the contig), every junction end a break line, and no ISCN, since a t(1;2)
    /// read off the outer piece would put the call's band at a piece that is not the call's.
    #[test]
    fn a_complex_contig_names_its_real_junctions_and_withholds_the_iscn() {
        let (lens, bands) = geometry();
        let host = PathPiece {
            label: "GENEC".into(),
            gene: Some("GENEC".into()),
            side: 'A',
            chrom: Some("chr1".into()),
            from: 100,
            to: 300,
            len: 201,
            sense: Some(true),
            ..Default::default()
        };
        let mut p = path(
            vec![
                host,
                piece("GENEA", "chr1", 520, 547, true),
                piece("GENEB", "chr2", 500, 560, true),
            ],
            300,
        );
        p.why = None;
        p.verdict = "complex".into();
        let d = derivatives(&[(Some(0), &p)], &lens, &bands, Some("GRCh38")).unwrap();
        let j = serde_json::to_value(&d).unwrap();
        assert_eq!(j["ders"].as_array().unwrap().len(), 1, "one molecule");
        assert_eq!(
            j["ders"][0]["carries"],
            serde_json::json!(["GENEC::GENEA", "GENEA::GENEB"]),
            "the contig's two junctions, not GENEC::GENEB"
        );
        assert_eq!(
            j["normal"],
            serde_json::json!([["chr1", 1000, [300, 520, 547]], ["chr2", 800, [500]]]),
            "every junction end is a break, the call's own included"
        );
        assert!(j.get("iscn").is_none(), "{j}");
        let why = j["iscn_withheld"].as_str().unwrap();
        assert!(why.contains("GENEA"), "{why}");
    }

    /// A reciprocal contig (A, B, A' with no fragment linking its two junctions) is two
    /// junctions, so two derivatives: der(A) carrying A::B and der(B) carrying B::A', each from
    /// its own adjacent pair of pieces, never one der(A) with B drawn as an insertion.
    #[test]
    fn a_reciprocal_contig_gives_one_derivative_per_junction() {
        let (lens, bands) = geometry();
        let mut p = path(
            vec![
                piece("GENEA", "chr1", 300, 500, true),
                piece("GENEB", "chr2", 500, 560, true),
                piece("GENEA", "chr1", 501, 700, true),
            ],
            460,
        );
        p.why = None;
        p.verdict = "reciprocal".into();
        let d = derivatives(&[(Some(2), &p)], &lens, &bands, Some("GRCh38")).unwrap();
        let j = serde_json::to_value(&d).unwrap();
        let ders = j["ders"].as_array().unwrap();
        assert_eq!(ders.len(), 2, "{j}");
        assert_eq!(ders[0]["carries"], serde_json::json!(["GENEA::GENEB"]));
        assert_eq!(ders[1]["carries"], serde_json::json!(["GENEB::GENEA"]));
        assert_eq!(ders[0]["name"], "der(1)");
        assert_eq!(ders[1]["name"], "der(2)");
        assert!(ders
            .iter()
            .all(|x| x["inner"].as_array().unwrap().is_empty()));
        assert_eq!(
            (
                ders[1]["arms"][0]["hi"].as_i64(),
                ders[1]["arms"][1]["lo"].as_i64()
            ),
            (Some(560), Some(501))
        );
        assert_eq!(ders[0]["contig"], 2);
        assert_eq!(ders[1]["contig"], 2);
        assert_eq!(
            j["normal"],
            serde_json::json!([["chr1", 1000, [500, 501]], ["chr2", 800, [500, 560]]])
        );
        assert_eq!(j["iscn"], "seq[GRCh38] t(1;2)(q1;q1)");
    }

    /// An edge between pieces `a` and `b`, marked as junction call `call` (or not).
    fn edge(a: usize, b: usize, call: Option<(usize, usize, bool)>) -> PathJunction {
        PathJunction {
            a,
            b,
            wa: String::new(),
            wb: String::new(),
            pa: 0,
            pb: 0,
            ins: 0,
            ins_seq: String::new(),
            shared: 0,
            molecules: None,
            caller_molecules: None,
            call: call.map(|(junction, n_spanning, own)| EdgeCall {
                junction,
                n_spanning,
                own,
            }),
        }
    }

    /// RPT-7: a reciprocal contig's two derivatives each carry their own junction's spanning
    /// fragments, not the contig's own junction's twice; a join that is no junction call has no
    /// count; and a second junction that is another call's own, drawn from that call's contig, is
    /// not drawn twice.
    #[test]
    fn each_derivative_carries_its_own_junctions_spanning_count() {
        let (lens, bands) = geometry();
        let recip = |second: Option<(usize, usize, bool)>| {
            let mut p = path(
                vec![
                    piece("GENEA", "chr1", 300, 500, true),
                    piece("GENEB", "chr2", 500, 560, true),
                    piece("GENEA", "chr1", 501, 700, true),
                ],
                460,
            );
            p.why = None;
            p.verdict = "reciprocal".into();
            p.junctions = vec![edge(0, 1, Some((0, 9, true))), edge(1, 2, second)];
            p.own_call = p.junctions[0].call;
            p
        };
        // The second junction is another call (isoform 1, 4 fragments) with no path of its own.
        let p = recip(Some((1, 4, false)));
        let d = derivatives(&[(Some(2), &p)], &lens, &bands, None).unwrap();
        assert_eq!(d.ders.len(), 2);
        assert_eq!(d.ders[0].n_spanning, vec![9]);
        assert_eq!(d.ders[1].n_spanning, vec![4], "its own junction's count");
        // A join that is no junction call: no count.
        let p = recip(None);
        let d = derivatives(&[(Some(2), &p)], &lens, &bands, None).unwrap();
        assert!(d.ders[1].n_spanning.is_empty());
        // The second junction is the own junction of another contig drawn beside it: drawn once,
        // from that contig.
        let p = recip(Some((1, 4, false)));
        let mut other = path(
            vec![
                piece("GENEB", "chr2", 500, 560, true),
                piece("GENEA", "chr1", 501, 700, true),
            ],
            260,
        );
        other.why = None;
        other.verdict = "simple".into();
        other.junctions = vec![edge(0, 1, Some((1, 4, true)))];
        other.own_call = other.junctions[0].call;
        let d = derivatives(&[(Some(2), &p), (Some(5), &other)], &lens, &bands, None).unwrap();
        assert_eq!(d.ders.len(), 2, "{:?}", d.ders);
        assert_eq!(
            d.ders
                .iter()
                .map(|x| (x.contig, x.n_spanning.clone(), x.carries.clone()))
                .collect::<Vec<_>>(),
            vec![
                (Some(2), vec![9], vec!["GENEA::GENEB".to_string()]),
                (Some(5), vec![4], vec!["GENEB::GENEA".to_string()]),
            ]
        );
        // A path that is not a reciprocal: the junction its contig represents.
        let mut simple = recip(None);
        simple.verdict = "complex".into();
        let d = derivatives(&[(Some(2), &simple)], &lens, &bands, None).unwrap();
        assert_eq!(d.ders.len(), 1);
        assert_eq!(d.ders[0].n_spanning, vec![9]);
        // A bridged or named call's path: no counts.
        let d = derivatives(&[(None, &recip(None))], &lens, &bands, None).unwrap();
        assert!(d.ders.iter().all(|x| x.n_spanning.is_empty()));
    }

    /// One junction joining two pieces of one chromosome read in opposite directions (an
    /// inversion-type junction). Read with nothing else rearranged it is a chromosome reading pter
    /// twice (here with one centromere, which the 0-or-2 rule would pass silently); the inversion
    /// a reader expects needs a second junction that is not observed. Neither reading is drawn:
    /// the panel says why, and the junction's two ends stay break lines.
    #[test]
    fn a_one_chromosome_inversion_junction_is_not_drawn_and_says_why() {
        let (lens, bands) = geometry();
        let mut p = path(
            vec![
                piece("GENEA", "chr1", 100, 300, true),
                piece("GENEB", "chr1", 900, 700, true),
            ],
            402,
        );
        p.why = None;
        p.verdict = "simple".into();
        let d = derivatives(&[(Some(0), &p)], &lens, &bands, None).expect("a panel that says why");
        let j = serde_json::to_value(&d).unwrap();
        assert!(j["ders"].as_array().unwrap().is_empty(), "{j}");
        let why = j["withheld"][0].as_str().unwrap();
        assert!(why.contains("GENEA::GENEB"), "{why}");
        assert!(why.contains("opposite directions"), "{why}");
        assert!(why.contains("second junction"), "{why}");
        assert_eq!(j["normal"], serde_json::json!([["chr1", 1000, [300, 900]]]));

        // Same direction on one chromosome (a deletion) is drawn; across the centromere it is
        // acentric, which one simple two-break join cannot leave as a chromosome: flagged, as
        // between two chromosomes.
        let mut del = path(
            vec![
                piece("GENEA", "chr1", 100, 200, true),
                piece("GENEB", "chr1", 600, 700, true),
            ],
            202,
        );
        del.why = None;
        let d = derivatives(&[(Some(0), &del)], &lens, &bands, None).unwrap();
        let x = &d.ders[0];
        assert_eq!(x.name, "derivative chr1");
        assert_eq!(x.centromeres, Some(0));
        assert!(
            x.warn
                .as_deref()
                .is_some_and(|w| w.starts_with("Not expected from one simple two-break join")),
            "{:?}",
            x.warn
        );
        let mut small = path(
            vec![
                piece("GENEA", "chr1", 500, 600, true),
                piece("GENEB", "chr1", 800, 900, true),
            ],
            202,
        );
        small.why = None;
        let d = derivatives(&[(Some(0), &small)], &lens, &bands, None).unwrap();
        assert_eq!(d.ders[0].centromeres, Some(1));
        assert_eq!(
            d.ders[0].warn, None,
            "one centromere: drawn as read, no note"
        );
    }

    /// Both junctions of an inversion observed (RPT-3): each junction's contig alone joins two
    /// pieces of one chromosome read in opposite directions, and together they are one
    /// derivative, the chromosome with the stretch between the cuts turned round: pter up to the
    /// first cut, the stretch read descending, the chromosome on from the second cut. Nothing is
    /// withheld for want of a second junction. The contig of either junction may be assembled
    /// either way round. At f7d38ea both were withheld as "the second junction is not observed".
    #[test]
    fn an_inversion_with_both_junctions_observed_is_one_derivative() {
        let (lens, bands) = geometry();
        let mk = |pieces: Vec<PathPiece>| {
            let mut p = path(pieces, 300);
            p.why = None;
            p.verdict = "simple".into();
            p
        };
        // chr1 1..300 | 700..301 | 701..: the first junction joins 300 to 700 (read
        // descending), the second 301 (read descending) to 701.
        let first = mk(vec![
            piece("GENEA", "chr1", 151, 300, true),
            piece("GENEB", "chr1", 700, 551, true),
        ]);
        let second = mk(vec![
            piece("GENEA", "chr1", 450, 301, false),
            piece("GENEB", "chr1", 701, 850, false),
        ]);
        // The same two junctions with each contig assembled the other way round.
        let first_rc = mk(vec![
            piece("GENEB", "chr1", 551, 700, false),
            piece("GENEA", "chr1", 300, 151, false),
        ]);
        let second_rc = mk(vec![
            piece("GENEB", "chr1", 850, 701, true),
            piece("GENEA", "chr1", 301, 450, true),
        ]);
        for (x, y) in [
            (&first, &second),
            (&second, &first),
            (&first_rc, &second_rc),
            (&second_rc, &first),
        ] {
            let d = derivatives(&[(Some(0), x), (Some(1), y)], &lens, &bands, None).unwrap();
            let j = serde_json::to_value(&d).unwrap();
            assert!(d.withheld.is_empty(), "{j}");
            assert_eq!(d.ders.len(), 1, "{j}");
            let v = &d.ders[0];
            assert_eq!(v.name, "derivative chr1", "{j}");
            assert_eq!(v.carries.len(), 2, "{j}");
            assert_eq!(
                (v.arms[0].lo, v.arms[0].hi, v.arms[0].dir),
                (1, 300, 1),
                "{j}"
            );
            assert_eq!(
                (v.arms[1].lo, v.arms[1].hi, v.arms[1].dir),
                (701, 1000, 1),
                "{j}"
            );
            assert_eq!(v.inner.len(), 1, "{j}");
            assert_eq!((v.inner[0].from, v.inner[0].to), (700, 301), "{j}");
            assert_eq!(v.inner[0].chrom.as_deref(), Some("chr1"));
            // The turned stretch carries chr1's centromere (at 400): one centromere, no note.
            assert_eq!(v.centromeres, Some(1), "{j}");
            assert_eq!(v.warn, None, "{j}");
            assert_eq!(
                j["normal"],
                serde_json::json!([["chr1", 1000, [300, 301, 700, 701]]])
            );
        }
        // Two junctions that are not one inversion's (the second cut before the first): each is
        // still withheld on its own.
        let other = mk(vec![
            piece("GENEA", "chr1", 100, 51, false),
            piece("GENEB", "chr1", 801, 900, false),
        ]);
        let d = derivatives(&[(Some(0), &first), (Some(1), &other)], &lens, &bands, None).unwrap();
        assert!(d.ders.is_empty());
        assert_eq!(d.withheld.len(), 2);
    }

    /// FIXREP-1: an inversion with one base of microhomology at its breaks. Each junction's
    /// pieces claim the shared base (the head's ascending piece ends at 301, the tail's ascending
    /// piece starts at 700), so the two break pairs coincide (301, 700) instead of nesting; read
    /// with the shared bases each join carries, they are one inversion. Without the shared bases
    /// recorded on the joins, the same pieces are two unrelated inversion-type junctions.
    #[test]
    fn an_inversion_with_microhomology_at_its_breaks_is_one_derivative() {
        let (lens, bands) = geometry();
        let mk = |pieces: Vec<PathPiece>, shared: usize| {
            let mut p = path(pieces, 300);
            p.why = None;
            p.verdict = "simple".into();
            p.junctions = vec![PathJunction {
                a: 0,
                b: 1,
                wa: String::new(),
                wb: String::new(),
                pa: 0,
                pb: 0,
                ins: 0,
                ins_seq: String::new(),
                shared,
                molecules: None,
                caller_molecules: None,
                call: None,
            }];
            p
        };
        let head = |s| {
            mk(
                vec![
                    piece("GENEA", "chr1", 151, 301, true),
                    piece("GENEB", "chr1", 700, 551, true),
                ],
                s,
            )
        };
        let tail = |s| {
            mk(
                vec![
                    piece("GENEA", "chr1", 450, 301, false),
                    piece("GENEB", "chr1", 700, 850, false),
                ],
                s,
            )
        };
        let (h, t) = (head(1), tail(1));
        let d = derivatives(&[(Some(0), &h), (Some(1), &t)], &lens, &bands, None).unwrap();
        let j = serde_json::to_value(&d).unwrap();
        assert!(d.withheld.is_empty(), "{j}");
        assert_eq!(d.ders.len(), 1, "{j}");
        assert_eq!(d.ders[0].carries.len(), 2, "{j}");
        assert_eq!(d.ders[0].inner.len(), 1, "{j}");

        let (h, t) = (head(0), tail(0));
        let d = derivatives(&[(Some(0), &h), (Some(1), &t)], &lens, &bands, None).unwrap();
        assert!(d.ders.is_empty());
        assert_eq!(d.withheld.len(), 2);
    }

    /// Molecules crossing an edge: a read carrying the window forward or reverse-complemented
    /// counts; two reads that are copies of one molecule (one tag, one footprint) count once; a
    /// read missing a base of the window does not count.
    #[test]
    fn edge_support_counts_molecules_not_reads() {
        let contig = gen(9, 120);
        let f = edge_flank(23);
        assert_eq!(f, 20);
        let rc = |s: &[u8]| -> Vec<u8> { s.iter().rev().map(|&b| comp(b)).collect() };
        let r1 = contig[30..110].to_vec();
        let r2 = rc(&contig[35..115]);
        let dup = contig[30..110].to_vec();
        let short = contig[45..75].to_vec();
        let reads = [
            EdgeRead {
                fragment: b"m1",
                umi: "AAA-CCC",
                seq: &r1,
            },
            EdgeRead {
                fragment: b"m2",
                umi: "GGG-TTT",
                seq: &r2,
            },
            EdgeRead {
                fragment: b"m1dup",
                umi: "AAA-CCC",
                seq: &dup,
            },
            EdgeRead {
                fragment: b"m3",
                umi: "ACG-TGA",
                seq: &short,
            },
        ];
        assert_eq!(edge_molecules(&contig, 60 - f, 60 + f, 60, &reads, 23), 2);
        // On a path: the junction between two pieces gets its count, and a run of inner pieces
        // is weighed as a whole.
        let a = anatomy(vec![
            seg((0, 60), "chr1", (1000, 1060), true, A, '+'),
            seg((60, 70), "chr1", (1200, 1210), false, A, '+'),
            seg((70, 120), "chr2", (1000, 1050), true, B, '+'),
        ]);
        let mut p = pair_path(&a, &contig, 0, Some(false), "call", None);
        weigh_support(&mut p, &contig, &reads, 23);
        assert_eq!(p.junctions[0].molecules, Some(2));
        assert_eq!(p.junctions[1].molecules, Some(2));
        assert_eq!(
            p.run_molecules,
            Some(2),
            "from 40 to 90: both full reads carry it"
        );
    }

    /// Audit 7 C7-070: a carrying read's footprint is its indel-corrected extent, as the
    /// caller takes it. Two untagged copies of one molecule, one with a 4-base deletion in a
    /// homopolymer past the window, with anchor k-mers beyond it: by read length their ends
    /// differ by 4 (> DUP_WINDOW), by projected extent (the caller's `place_detailed`) they
    /// coincide, so they are one molecule.
    #[test]
    fn an_untagged_copy_with_a_deletion_is_the_same_molecule_at_an_edge() {
        let mut contig = gen(19, 160);
        for b in &mut contig[88..100] {
            *b = b'A';
        }
        let f = edge_flank(23);
        let full = contig[30..150].to_vec();
        let del: Vec<u8> = [&contig[30..92], &contig[96..150]].concat();
        let reads = [
            EdgeRead {
                fragment: b"c1",
                umi: "",
                seq: &full,
            },
            EdgeRead {
                fragment: b"c2",
                umi: "",
                seq: &del,
            },
        ];
        assert_eq!(edge_molecules(&contig, 60 - f, 60 + f, 60, &reads, 23), 1);
    }

    /// Thirty fragments, each with its own tag, whose junction reads (all one length) start
    /// within 4 bp of each other: their mates sit at thirty different places on the contig, so
    /// thirty molecules cross the edge. Footprints taken from the junction reads alone would group
    /// them into a couple of start bins and print a number far below the caller's.
    #[test]
    fn edge_support_counts_fragments_whose_junction_reads_start_alike() {
        let contig = gen(31, 500);
        let rc = |s: &[u8]| -> Vec<u8> { s.iter().rev().map(|&b| comp(b)).collect() };
        let names: Vec<String> = (0..30).map(|i| format!("frag{i}")).collect();
        let umis: Vec<String> = (0..30)
            .map(|i| {
                let b = |x: usize| b"ACGT"[x % 4] as char;
                format!(
                    "{}{}{}-{}{}{}",
                    b(i),
                    b(i / 4),
                    b(i / 16),
                    b(i + 1),
                    b(i / 4),
                    b(3)
                )
            })
            .collect();
        let seqs: Vec<(Vec<u8>, Vec<u8>)> = (0..30)
            .map(|i| {
                let s = 60 + i % 5;
                (
                    contig[s..s + 80].to_vec(),
                    rc(&contig[150 + 5 * i..230 + 5 * i]),
                )
            })
            .collect();
        let mut reads = Vec::new();
        for i in 0..30 {
            for seq in [&seqs[i].0, &seqs[i].1] {
                reads.push(EdgeRead {
                    fragment: names[i].as_bytes(),
                    umi: umis[i].as_str(),
                    seq,
                });
            }
        }
        let a = anatomy(vec![
            seg((0, 100), "chr1", (1000, 1100), true, A, '+'),
            seg((100, 500), "chr2", (1000, 1400), true, B, '+'),
        ]);
        let mut p = pair_path(&a, &contig, 0, Some(false), "call", None);
        weigh_support(&mut p, &contig, &reads, 23);
        assert_eq!(p.junctions[0].molecules, Some(30));
    }

    /// The caller's count goes on the one edge that is the contig's junction, found in display
    /// orientation from the stored junction offset, and on no edge when none is near it.
    #[test]
    fn the_callers_count_marks_the_contigs_own_junction_edge() {
        let a = anatomy(vec![
            seg((0, 100), "chr1", (1000, 1100), true, A, '+'),
            seg((100, 130), "chr1", (1500, 1530), true, A, '+'),
            seg((130, 300), "chr2", (1000, 1170), true, B, '+'),
        ]);
        let fresh = || pair_path(&a, &[b'A'; 300], 0, Some(true), "call", None);
        let marked = |jx: usize| {
            let mut p = fresh();
            mark_caller_junction(&mut p, jx, 71, 23);
            p.junctions
                .iter()
                .map(|j| j.caller_molecules)
                .collect::<Vec<_>>()
        };
        // Shown reverse-complemented: the stored offsets 130 and 100 are the display edges 170
        // and 200.
        assert_eq!(marked(130), [Some(71), None]);
        assert_eq!(marked(100), [None, Some(71)]);
        assert_eq!(marked(250), [None, None], "no edge within the flank of it");
    }

    /// An inner piece whose bases occur twice in the genome is not unique: the certificate at
    /// margin 1 finds the other exact copy, and the label says where.
    #[test]
    fn a_duplicated_inner_piece_is_labelled_with_its_other_copy() {
        use super::super::tail_cert::{certify, CertQuery, MemGenome};
        let mut chr = gen(21, 6000);
        let piece = chr[2000..2030].to_vec();
        chr[4000..4030].copy_from_slice(&piece);
        let mut g = MemGenome {
            contigs: vec![("chr1".into(), chr.clone()), ("chr2".into(), gen(22, 3000))],
            sample_mod: 1,
        };
        let q = |s: Vec<u8>, pos: i64| CertQuery {
            s,
            p_chrom: "chr1".into(),
            p_pos: pos,
            p_strand: '+',
            margin: 1,
        };
        let v = certify(
            &mut g,
            &[q(piece, 2001), q(chr[3000..3030].to_vec(), 3001)],
            1,
        )
        .unwrap();
        assert_eq!(copies_label(&v[0]), "other:chr1:4001");
        assert_eq!(copies_label(&v[1]), "unique");
    }

    /// Band rows match the reference's chromosome names exactly, or with the `chr` prefix
    /// ignored; an exact match wins, and the mitochondrion is never matched across namings.
    #[test]
    fn cytoband_names_match_with_or_without_the_chr_prefix() {
        let dir = tempfile::tempdir().unwrap();
        let p = dir.path().join("cytoBand.txt");
        std::fs::write(
            &p,
            "chr1\t0\t2300000\tp36.33\tgneg\nchr1\t2300000\t5300000\tp36.32\tgpos25\n\
             chr9\t0\t2200000\tp24.3\tgneg\n9\t0\t100\tp99\tgneg\nchrM\t0\t16569\tm\tgneg\n",
        )
        .unwrap();
        let want: HashSet<String> = ["1", "chr9", "MT"].iter().map(|s| s.to_string()).collect();
        let b = load_cytobands(&p, &want).unwrap();
        assert_eq!(b["1"].len(), 2, "a b37 name finds the UCSC rows");
        assert_eq!(b["1"][1].2, "p36.32");
        assert_eq!(
            b["chr9"].len(),
            1,
            "the exact name wins over the other naming"
        );
        assert_eq!(b["chr9"][0].2, "p24.3");
        assert!(!b.contains_key("MT"));
    }

    /// The page's layout (the template's `pathCore` block) against its node harness. Skipped,
    /// and said so, where node is not installed.
    #[test]
    fn the_pages_path_layout_passes_its_node_harness() {
        let harness = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests")
            .join("js")
            .join("path_plot_harness.js");
        match std::process::Command::new("node").arg(&harness).output() {
            Ok(out) => assert!(
                out.status.success(),
                "path plot harness failed:\n{}{}",
                String::from_utf8_lossy(&out.stdout),
                String::from_utf8_lossy(&out.stderr)
            ),
            Err(_) if std::env::var_os("KINTSUGI_REQUIRE_NODE").is_some() => {
                panic!("node not found, and KINTSUGI_REQUIRE_NODE is set")
            }
            Err(_) => eprintln!("node not found: path plot harness skipped"),
        }
    }
}
