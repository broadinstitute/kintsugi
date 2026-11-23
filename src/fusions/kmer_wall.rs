//! The k-mer-defined gene-side wall of a breakend read (docs/ALIGNMENT_FREE_BREAKENDS.md, "The
//! gene-side wall").
//!
//! A breakend read carries one gene's sequence and then something else. The WALL is the last base
//! of the gene: where the gene's reference stops spelling the read. It used to be read off the
//! aligner (the soft-clip boundary of the primary alignment), which made it a property of the
//! aligner's choices rather than of the read: when the aligner made the foreign piece primary the
//! wall vanished, and the side of the junction came from the orientation the aligner stored the
//! read in. Here it comes from sequence only:
//!
//! 1. **Anchor.** The read's k-mers that the fusion index assigns to the breakend's gene, each with
//!    the reference position the index recorded for it and the strand the read spells it on
//!    (derived from the reference FASTA at that position). Collinear hits share a diagonal:
//!    `pos - offset` when the read spells the forward reference, `pos + offset` when it spells the
//!    reverse complement. The modal diagonal (within `DIAG_SLOP`, the tolerance the foreign-arm
//!    placement already uses for small indels) with at least `MIN_RUN_KMERS` hits is the gene's
//!    run in the read. Hits of the gene on another diagonal are a second segment of the same gene,
//!    not part of the run.
//! 2. **Walk.** From the run's outermost k-mer toward each read end that has bases past it, each
//!    read base is compared with the reference base on the same diagonal. The wall is the
//!    MAXIMUM-LIKELIHOOD CHANGE POINT between two models of the bases walked: the gene continuing
//!    (a base matches with probability 1 - delta) and foreign sequence (a base matches with
//!    probability p_foreign, chance). The log-likelihood ratio gives a score per base,
//!    `ln((1 - delta) / p_foreign)` for a match and `ln(delta / (1 - p_foreign))` for a
//!    mismatch, and the change point is the argmax of the cumulative score. delta = 1% covers
//!    sequencing error
//!    plus a germline variant with margin; p_foreign = 1/4 is a random base. Neither is fitted:
//!    together they say a mismatch is outweighed by the four matches after it (a mismatch costs
//!    about 3.1 matches; an aligner scoring +1/-4 needs five).
//! 3. **Small indels.** At a mismatch near the running best, the look-ahead is the called bases
//!    among the next `LOOK_W` positions that lie before the partner. When the current diagonal
//!    explains fewer than 80% of them, every diagonal within `DIAG_SLOP` of the anchored one is
//!    scored on the window; the one that explains the MOST bases is taken if it explains at least
//!    80%, and is charged one mismatch. Among diagonals that explain equally many, the one nearest
//!    the current diagonal wins; two at the same distance on opposite sides are a TIE, and a tie
//!    is not taken, so the walk gives the same answer on a read and on its reverse complement.
//! 4. **Observation.** A wall counts when at least `WALL_MIN_TAIL` called bases (A/C/G/T, not `N`)
//!    lie past the change point (the same 10 bases the soft-clip wall asked for). It is `(contig, side, G)`: `G` is the
//!    1-based reference coordinate of the last gene base, and the side says whether the foreign
//!    sequence follows `G` on the reference (right) or precedes it (left). The side comes from the
//!    strand of the gene's k-mers and the read end, never from the orientation the BAM stored.
//! 5. **Two references at a junction** (`junction_walls`, audit 6 C6-005). On a junction contig
//!    both genes are known, and each one-reference wall above compares its gene's continuation
//!    only with chance: it stops at a 1-bp indel up to ~15 bases before the junction, because the
//!    look-ahead's 20 bases are mostly the partner's, which no shifted diagonal explains; and it
//!    walks into partner sequence that resembles the gene's continuation closely enough (more
//!    than ~76% identical), calling it shared. So the walls of a contig whose two walks both
//!    reach the junction are read against both references: each gene's walk is rerun with its
//!    look-ahead ending at the partner's first spelled base, and each wall is that walk's change
//!    point, never past the maximum-likelihood change point gene A | gene B over the stretch
//!    between the two runs (the named wall's two-reference comparison, F-022), and on a base its
//!    gene spells. Exact microhomology stays with both walls; bases neither reference spells lie
//!    between them. A variant within four bases of the junction is still such a stretch: one
//!    mismatch is outweighed only by four matches after it, and a variant there spells the same
//!    contig as untemplated bases, so its walls stay at the stretch's edges and the interval
//!    spans it. The anatomy places every other boundary of a decomposed contig by the same walk
//!    (`join_walls`, one core with `junction_walls`: audit 6 DEC-7 (c), NF-1), on its two
//!    segments' diagonals instead of the gene k-mers' runs.
//!
//!    **Indel readings** (`two_reference_cut`). With the look-ahead ending at the partner, the
//!    window that decides an indel shift near a junction is short, so the walk's one reading can
//!    be wrong either way and the evidence cannot separate the two: a germline insertion with a
//!    few gene bases between it and the junction leaves the gene's wall past the insertion (the
//!    window is mostly inserted bases), and an untemplated insertion that a shifted diagonal
//!    happens to explain is claimed as a deletion. Each wall therefore also carries the readings
//!    its walk weighed. At every branch point of the two walks (a mismatch near the running best
//!    where the indel test ran), each other diagonal within `DIAG_SLOP` that passes the walk's
//!    own 80% test on the look-ahead window, the bases an insertion reading inserts taken out of
//!    it, is a reading of the bases past the branch point. It is ADMITTED when it claims a base
//!    past the indel by the walk's change-point rule and lies within `SUPPORT_LN100` (1/100
//!    support) of the walk's maximum: the reading's own maximum on the gene's side of the
//!    two-reference cut read UNDER the reading, against the walk's maximum over every base it
//!    read (which can include bases past the cut, where partner sequence resembles the gene;
//!    such a reading is refused, so that wall keeps its narrower region: conservative) (its per-base scores in place of its gene's trace: the trace reads the
//!    gene's own bases past an insertion it refused on the wrong diagonal, as mismatches, so the
//!    trace's cut can fall short of them on one chance match of the partner's). It is scored as the walk scores a shift it takes (one
//!    mismatch for the indel, then each base on its diagonal) except that under an insertion
//!    reading the inserted bases score 0: by that reading they are neither gene's, both models
//!    draw them as random bases, and their likelihood ratio is 1, as for an `N` (the walk scores
//!    them as gene mismatches only because, once shifted, it scores every base on the new
//!    diagonal). An admitted reading adds the positions it supports to its wall's uncertainty
//!    region (`WallRegions`) and its change point to the wall's interval (`IndelReadings`, the
//!    VCF's `CIPOS`). Where the walk took a shift on its way to its change point, the reading
//!    without it (the trace up to that branch point) joins the interval when within support; its
//!    position is already in the region. A reading that leaves bases neither gene spells before
//!    the partner's wall widens the partner's interval into them, the crossed-walls rule read on
//!    that reading. The walls never move: the walk's control flow, trace and change point are its
//!    own, and every breakpoint, `POS` and `ALT` keep its reading. Residual: an insertion with
//!    three or fewer gene bases between it and the junction (one mismatch is outweighed only by
//!    four matches after it, so no reading claims them), or longer than `DIAG_SLOP` (no diagonal
//!    is scored). With an `N` among an insertion reading's inserted bases, its 80% test drops
//!    that many CALLED bases from the window while its score skips that many positions, so the
//!    test is decided on a window one gene base shorter than the reading scored: it can admit or
//!    refuse a marginal reading (a region or `CIPOS`, never a wall). *Change after v0.1.29 (audit 7 fix review F1-2 and F3-2):* each wall's region
//!    held only the readings its own trace weighed, so the reading the walk refused or took the
//!    other way was in neither the region nor `CIPOS`.
//! 6. **One locus at a junction** (`one_locus`, audit 6 C6-014). Whether a junction sequence is
//!    one locus's (the other gene's k-mers spelled inside it by paralog homology) is the same
//!    two-reference comparison: a gene's reference explaining the bases past its run, across the
//!    junction and through the partner's run, up to its own change point, at least as well as
//!    the junction does (the gene up to a change point, the partner from there through its run
//!    to its own change point) makes it one locus; a stretch the partner explains strictly
//!    better is a junction. Each gene stops at its change point under both readings, so a
//!    non-reference end of the sequence does not weigh on this comparison (it does on the other
//!    rule, below: a non-reference base at a short decisive end stops that rule's walk short of
//!    the end, docs/FUSION_FILTER.md's known limitation). This comparison is one of two
//!    rules: a junction contig is one locus when it OR v0.1.25's "a gene's walk toward the
//!    junction runs to the sequence's end" says so (`contig_geometry::one_locus_either`). The
//!    comparison has no cost for the junction hypothesis, so on its own it reads a paralog
//!    contig with little gene-B-only sequence on its decisive side as a junction (SPAN-1 of the
//!    C6-014 review).
//!
//! This is sequence comparison on a diagonal fixed by the read's own k-mers: no search, no gapped
//! dynamic programming, no mapping quality. Read-level only: the breakend's wall is the modal
//! observation over its reads (`modal_wall`); the two-reference walls of step 5 and the one-locus
//! reading of step 6 are read on junction contigs only, where both genes' runs are placed.

use std::collections::{HashMap, HashSet};
use std::path::Path;

use anyhow::{bail, Context, Result};
use duckdb::Connection;

use crate::fusion_index::FusionIndex;
use crate::kmer::kmer_iter_stranded;

/// Bases past the change point for a wall observation — the soft-clip wall's old minimum clip,
/// kept so a wall means the same amount of foreign sequence as before.
pub(crate) const WALL_MIN_TAIL: usize = 10;
/// Collinear gene k-mers a read needs before its run anchors a walk. Two hits on one diagonal
/// happen by chance; three are a run (the foreign-arm placement asks the same).
pub(crate) const MIN_RUN_KMERS: usize = 3;
/// Diagonal tolerance of a run, and the largest indel shift the walk takes.
pub(crate) const DIAG_SLOP: i64 = 8;
/// Look-ahead window, in bases, for deciding whether a mismatch is an indel.
const LOOK_W: i64 = 20;
/// Observations within this many bases of the modal wall count as "at" it.
pub(crate) const MODE_TOL: i64 = 2;

/// Per-base scores of the change-point model, in millionths so the walk is integer arithmetic and
/// identical on every platform: `ln((1 - 0.01) / 0.25)` and `ln(0.01 / (1 - 0.25))`, rounded
/// (`delta = 1%`, `p_foreign = 1/4`; derivation in the module doc, checked by a unit test).
const S_MATCH: i64 = 1_376_244;
const S_MISMATCH: i64 = -4_317_488;
// A mismatch is outweighed by four matches after it, not by three (module doc, step 2).
const _: () = assert!(4 * S_MATCH + S_MISMATCH > 0 && 3 * S_MATCH + S_MISMATCH < 0);
/// The support interval of a wall's position (`WallRegions`): every candidate change point whose
/// segmentation log-likelihood is within `ln(100)` of the best, in the walk's millionths of a
/// nat. A 1/100 likelihood support interval, the standard likelihood-ratio interval (no value was
/// fitted or tried against data): a position the evidence disfavours less than a hundredfold is
/// one the wall may be at. Under the walk's model a run of matches moves the change point at a
/// cost of `S_MATCH` per base, so a clean wall's region is its last four bases (three matches
/// cost 4.13 nats, four 5.50); a mismatch costs `-S_MISMATCH`, so one mismatch near the wall,
/// and the matches after it, lie inside the region when the evidence for either reading is that
/// close.
pub(crate) const SUPPORT_LN100: i64 = 4_605_170;
// ln(100) = 4.605170..., in millionths.
const _: () = assert!(SUPPORT_LN100 > 3 * S_MATCH && SUPPORT_LN100 < 4 * S_MATCH);

/// Each wall's UNCERTAINTY REGION on a junction sequence (second-pass crossing, CRIT-2): the
/// candidate positions of gene A's last base (`a_last`) and of gene B's first base (`b_first`),
/// inclusive contig-offset ranges, whose support is within [`SUPPORT_LN100`] of the best. Read
/// where the walls are read (`junction_walls`), from the same model: each gene's walk toward the
/// junction (its per-base scores against chance, indel shifts charged as the walk takes them),
/// the indel readings it weighed and admitted (module doc, step 5: the positions each supports),
/// no candidate past the two-reference cut, and the cut's own equally supported positions on
/// bases the gene's walk claims (exact microhomology: the shared bases). Always holds the wall
/// itself; the hull of its candidates, so a region holding a reading across an insertion holds
/// the inserted bases too, and can be wider than `k - 1` (no window then covers it with a base
/// either side, and only the partner's wall is crossed). Walls, breakpoints and everything else
/// read the walls, not the regions.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct WallRegions {
    pub a_last: (usize, usize),
    pub b_first: (usize, usize),
}

/// The walk stops once the score falls this far below its running maximum: three mismatches'
/// worth. A true continuation at 1% divergence essentially never drops that far; foreign
/// sequence drifts down by about 2.9 per base.
const X_DROP: i64 = 3 * -S_MISMATCH;

fn is_acgt(b: u8) -> bool {
    matches!(b, b'A' | b'C' | b'G' | b'T')
}

pub(crate) fn complement(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        _ => b'N',
    }
}

/// Reference bases for the walks: the FASTA read in 64 kb blocks, uppercased, cached. Every walk
/// stays within a read length of an index k-mer, so the blocks touched are the ones around the
/// genes that have breakend candidates.
pub(crate) struct RefBases {
    fasta: crate::build_fusion_index::IndexedFasta,
    blocks: HashMap<(u16, u64), Vec<u8>>,
    contigs: Vec<String>,
    /// First fetch error, surfaced by `take_error` — a walk cannot return one mid-comparison.
    err: Option<anyhow::Error>,
}

const BLOCK: u64 = 1 << 16;

impl RefBases {
    pub(crate) fn open(path: &Path) -> Result<Self> {
        Ok(RefBases {
            fasta: crate::build_fusion_index::IndexedFasta::open(path).with_context(|| {
                format!("breakend walls: opening --reference {}", path.display())
            })?,
            blocks: HashMap::new(),
            contigs: Vec::new(),
            err: None,
        })
    }

    pub(crate) fn contig_id(&mut self, name: &str) -> u16 {
        match self.contigs.iter().position(|c| c == name) {
            Some(i) => i as u16,
            None => {
                self.contigs.push(name.to_string());
                (self.contigs.len() - 1) as u16
            }
        }
    }

    pub(crate) fn contig_name(&self, id: u16) -> &str {
        &self.contigs[id as usize]
    }

    /// Uppercase reference base at 0-based `pos`; `N` outside the contig.
    pub(crate) fn base(&mut self, contig: u16, pos: i64) -> u8 {
        if pos < 0 {
            return b'N';
        }
        let (bi, off) = (pos as u64 / BLOCK, (pos as u64 % BLOCK) as usize);
        if !self.blocks.contains_key(&(contig, bi)) {
            let name = self.contigs[contig as usize].clone();
            let lo = (bi * BLOCK) as usize;
            let hi = ((bi + 1) * BLOCK - 1) as usize;
            let mut seq = match self.fasta.fetch(&name, lo, hi) {
                Ok(s) => s,
                Err(e) => {
                    if self.err.is_none() {
                        self.err = Some(e);
                    }
                    Vec::new()
                }
            };
            seq.make_ascii_uppercase();
            self.blocks.insert((contig, bi), seq);
        }
        self.blocks[&(contig, bi)].get(off).copied().unwrap_or(b'N')
    }

    /// `len` uppercase bases from 0-based `pos` (`N` past the contig's end).
    pub(crate) fn slice(&mut self, contig: u16, pos: i64, len: usize) -> Vec<u8> {
        let off = (pos.max(0) as u64 % BLOCK) as usize;
        if pos >= 0 && off + len <= BLOCK as usize {
            self.base(contig, pos); // fills the block
            let blk = &self.blocks[&(contig, pos as u64 / BLOCK)];
            if off + len <= blk.len() {
                return blk[off..off + len].to_vec();
            }
        }
        (0..len as i64)
            .map(|i| self.base(contig, pos + i))
            .collect()
    }

    /// `len` uppercase bases from 0-based `pos` on contig `name`, read straight from the FASTA
    /// and NOT cached: for one short look at a locus the walls never visit (a foreign placement,
    /// `breakends::refine_boundary`), where caching its 64 kb block would only grow the cache.
    /// `N` outside the contig; `None` when the FASTA has no such contig (the reference cannot
    /// speak to it); a read error is kept for `take_error`, as `base` keeps one.
    pub(crate) fn window(&mut self, name: &str, pos: i64, len: usize) -> Option<Vec<u8>> {
        if !self.fasta.has(name) {
            return None;
        }
        let mut out = vec![b'N'; len];
        let hi = pos + len as i64 - 1;
        if len == 0 || hi < 0 {
            return Some(out);
        }
        let lo = pos.max(0);
        match self.fasta.fetch(name, lo as usize, hi as usize) {
            Ok(mut seq) => {
                seq.make_ascii_uppercase();
                for (i, b) in seq.into_iter().enumerate() {
                    out[(lo - pos) as usize + i] = b;
                }
            }
            Err(e) => {
                if self.err.is_none() {
                    self.err = Some(e);
                }
            }
        }
        Some(out)
    }

    pub(crate) fn take_error(&mut self) -> Result<()> {
        match self.err.take() {
            Some(e) => Err(e.context("breakend walls: reading the reference")),
            None => Ok(()),
        }
    }
}

/// Where the index says each of the needed gene k-mers sits, and on which strand the forward
/// reference spells it there: `canonical hash -> (contig, 0-based start, forward-is-canonical)`.
#[derive(Default)]
pub(crate) struct GeneKmerPositions {
    map: HashMap<u64, (u16, u32, bool)>,
}

impl GeneKmerPositions {
    /// Stream the index's `kmer_positions` table once and keep the `needed` k-mers. The strand is
    /// not stored in the index; it is read off the reference at the recorded position, and a
    /// position whose reference bases do not spell the k-mer at all is dropped rather than trusted.
    pub(crate) fn load(
        index_path: &Path,
        needed: &HashSet<u64>,
        refb: &mut RefBases,
        k: usize,
    ) -> Result<Self> {
        let mut map = HashMap::with_capacity(needed.len());
        if needed.is_empty() {
            return Ok(GeneKmerPositions { map });
        }
        // Read-only: parallel harness slots may share one index file.
        let conn = Connection::open_with_flags(
            index_path,
            duckdb::Config::default().access_mode(duckdb::AccessMode::ReadOnly)?,
        )
        .with_context(|| format!("failed to open {} read-only", index_path.display()))?;
        let has_table: i64 = conn
            .query_row(
                "SELECT count(*) FROM duckdb_tables() WHERE table_name = 'kmer_positions'",
                [],
                |r| r.get(0),
            )
            .context("breakend walls: inspecting the fusion index")?;
        if has_table == 0 {
            bail!(
                "the fusion index {} has no kmer_positions table, which the breakend wall needs; \
                 rebuild it with `kintsugi build-fusion-index`",
                index_path.display()
            );
        }
        let mut st = conn.prepare("SELECT kmer_hash, chrom, pos FROM kmer_positions")?;
        let mut rows = st.query([])?;
        let mut raw: Vec<(u64, u16, u32)> = Vec::new();
        while let Some(r) = rows.next()? {
            let h = r.get::<_, i64>(0)? as u64;
            if !needed.contains(&h) {
                continue;
            }
            let chrom: String = r.get(1)?;
            let pos: i32 = r.get(2)?;
            if pos < 0 {
                continue;
            }
            raw.push((h, refb.contig_id(&chrom), pos as u32));
        }
        for (h, contig, pos) in raw {
            let bases = refb.slice(contig, pos as i64, k);
            if let Some((hc, _, fwd)) = kmer_iter_stranded(&bases, k).next() {
                if hc == h {
                    map.insert(h, (contig, pos, fwd));
                }
            }
        }
        refb.take_error()?;
        Ok(GeneKmerPositions { map })
    }

    /// Add another load's positions (a later load of k-mers this one did not look for).
    pub(crate) fn absorb(&mut self, other: GeneKmerPositions) {
        self.map.extend(other.map);
    }

    #[cfg(test)]
    pub(crate) fn from_map(map: HashMap<u64, (u16, u32, bool)>) -> Self {
        GeneKmerPositions { map }
    }
}

/// One wall observation: the last gene base, and which side of it the foreign sequence is on.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub(crate) struct WallObs {
    pub contig: u16,
    /// The foreign sequence follows `g` on the reference (the TSV's `junction_side=right`).
    pub right: bool,
    /// 1-based reference coordinate of the last gene base.
    pub g: i64,
}

impl WallObs {
    /// The TSV's `gene_wall_pos`: the gene base next to the junction, 1-based, on either side
    /// (the last gene base before a right-side junction, the first after a left-side one), as
    /// the named breakends and a gene-right arm always reported. The soft-clip wall this
    /// replaced named the first FOREIGN base on a right-side junction, one past the gene.
    pub(crate) fn gene_wall_pos(&self) -> i64 {
        self.g
    }
}

/// The k-mer facts of one read against one gene.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub(crate) struct ReadWalls {
    /// The strand of the gene's run: the read spells the forward reference (true) or its reverse
    /// complement. `None` when the read has no run of `MIN_RUN_KMERS` collinear gene k-mers.
    pub forward: Option<bool>,
    /// Wall observations at the read's right end and left end (as stored), when the tail past the
    /// change point is at least `WALL_MIN_TAIL`.
    pub right_end: Option<WallObs>,
    pub left_end: Option<WallObs>,
    /// Read offsets of those walls, as stored: the first foreign base past a right-end wall,
    /// and the foreign base next to the gene at a left-end wall. Where the read's own bases
    /// leave the gene, whatever the index's k-mer coverage there.
    pub right_end_x: Option<usize>,
    pub left_end_x: Option<usize>,
}

impl ReadWalls {
    pub(crate) fn observations(&self) -> impl Iterator<Item = WallObs> + '_ {
        self.right_end.iter().chain(self.left_end.iter()).copied()
    }
}

/// What the walk found at one end of a sequence, past the gene's run.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum End {
    /// The gene's reference stops spelling the sequence, with at least `WALL_MIN_TAIL` bases of
    /// something else after: a wall.
    Wall(WallObs),
    /// The gene's reference spells the sequence all the way to this end.
    Continues,
    /// A change point too near the end to count as a wall.
    Short,
}

/// The gene's run in a sequence and what each end shows past it. `forward` is `None`, and both
/// ends are `None`, without a run; an end is `None` when the run reaches it (no bases past).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct ReadEnds {
    pub forward: Option<bool>,
    pub right: Option<End>,
    pub left: Option<End>,
    /// The read offsets of `right` / `left` when they are walls (`ReadWalls::right_end_x`).
    pub right_x: Option<usize>,
    pub left_x: Option<usize>,
    /// The run itself, placed on the reference: the diagonal both walks start from.
    pub run: Option<Run>,
}

/// A gene's run in a sequence, placed on the reference: the diagonal its walks follow.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Run {
    pub contig: u16,
    /// The sequence spells the forward reference (true) or its reverse complement.
    pub forward: bool,
    /// (sequence offset, 0-based reference position) of the run's first and last k-mer.
    pub first: (i64, i64),
    pub last: (i64, i64),
}

impl Run {
    /// The reference base the sequence would show at (virtual) offset `v` on the diagonal of the
    /// anchor k-mer at sequence offset `ao` and reference position `ap`.
    fn ref_base(&self, refb: &mut RefBases, k: i64, (ao, ap): (i64, i64), v: i64) -> u8 {
        if self.forward {
            refb.base(self.contig, ap + (v - ao))
        } else {
            complement(refb.base(self.contig, ap + ao + k - 1 - v))
        }
    }

    /// The 1-based reference coordinate there.
    fn coord(&self, k: i64, (ao, ap): (i64, i64), v: i64) -> i64 {
        if self.forward {
            ap + (v - ao) + 1
        } else {
            ap + ao + k - 1 - v + 1
        }
    }
}

/// The walls of `seq` against gene `gene_idx`.
pub(crate) fn read_walls<HS: std::hash::BuildHasher + Sync>(
    seq: &[u8],
    gene_idx: u32,
    k: usize,
    index: &FusionIndex<HS>,
    positions: &GeneKmerPositions,
    refb: &mut RefBases,
) -> ReadWalls {
    let e = read_ends(seq, gene_idx, k, index, positions, refb);
    let wall = |x: Option<End>| match x {
        Some(End::Wall(w)) => Some(w),
        _ => None,
    };
    ReadWalls {
        forward: e.forward,
        right_end: wall(e.right),
        left_end: wall(e.left),
        right_end_x: e.right_x,
        left_end_x: e.left_x,
    }
}

/// The gene's run in `seq` and what lies past it at each end (`read_walls` keeps only the walls).
pub(crate) fn read_ends<HS: std::hash::BuildHasher + Sync>(
    seq: &[u8],
    gene_idx: u32,
    k: usize,
    index: &FusionIndex<HS>,
    positions: &GeneKmerPositions,
    refb: &mut RefBases,
) -> ReadEnds {
    read_ends_within(seq, gene_idx, k, index, positions, refb, 0..usize::MAX)
}

/// [`read_ends`] with the gene's run taken only from k-mers starting at an offset in `starts`.
/// The walks still cover the whole sequence. A junction contig can carry more than one
/// transition (A, then B, then A again); its junction's run for A is the one before
/// `junction_pos`, and B's the one after, however long a run elsewhere in the contig is.
pub(crate) fn read_ends_within<HS: std::hash::BuildHasher + Sync>(
    seq: &[u8],
    gene_idx: u32,
    k: usize,
    index: &FusionIndex<HS>,
    positions: &GeneKmerPositions,
    refb: &mut RefBases,
    starts: std::ops::Range<usize>,
) -> ReadEnds {
    // (read offset, contig, 0-based pos, read spells the forward reference, diagonal)
    let mut hits: Vec<(i64, u16, i64, bool, i64)> = Vec::new();
    for (h, off, fwd_read) in kmer_iter_stranded(seq, k) {
        if !starts.contains(&off) || index.kmer_to_gene.get(&h) != Some(&gene_idx) {
            continue;
        }
        let Some(&(contig, pos, fwd_ref)) = positions.map.get(&h) else {
            continue;
        };
        let forward = fwd_read == fwd_ref;
        let (off, pos) = (off as i64, pos as i64);
        let diag = if forward { pos - off } else { pos + off };
        hits.push((off, contig, pos, forward, diag));
    }
    if hits.len() < MIN_RUN_KMERS {
        return ReadEnds::default();
    }
    // Modal (contig, strand, diagonal): the hit with the most companions within DIAG_SLOP. Ties go
    // to the smallest (contig, lowest reference position among the companions, the hit's own
    // reference position): reference coordinates, which a read and its reverse complement share,
    // where strand and diagonal both flip. So the choice depends neither on read order nor on the
    // orientation the record was stored in.
    let mut best: Option<(usize, (u16, i64, i64), (u16, bool, i64))> = None;
    for &(_, c, p, f, d) in &hits {
        let (n, lo) = hits
            .iter()
            .filter(|&&(_, c2, _, f2, d2)| c2 == c && f2 == f && (d2 - d).abs() <= DIAG_SLOP)
            .fold((0usize, i64::MAX), |(n, lo), &(_, _, p2, _, _)| {
                (n + 1, lo.min(p2))
            });
        let tie = (c, lo, p);
        if best.is_none_or(|(bn, bt, _)| n > bn || (n == bn && tie < bt)) {
            best = Some((n, tie, (c, f, d)));
        }
    }
    let best = best.map(|(n, _, key)| (n, key));
    let (n_run, (contig, forward, d0)) = best.expect("hits is non-empty");
    if n_run < MIN_RUN_KMERS {
        return ReadEnds::default();
    }
    let run: Vec<(i64, i64)> = hits
        .iter()
        .filter(|&&(_, c, _, f, d)| c == contig && f == forward && (d - d0).abs() <= DIAG_SLOP)
        .map(|&(o, _, p, _, _)| (o, p))
        .collect();
    let &(omin, pmin) = run.iter().min_by_key(|(o, _)| *o).expect("run");
    let &(omax, pmax) = run.iter().max_by_key(|(o, _)| *o).expect("run");
    let l = seq.len() as i64;
    let kk = k as i64;
    let placed = Run {
        contig,
        forward,
        first: (omin, pmin),
        last: (omax, pmax),
    };
    let mut out = ReadEnds {
        forward: Some(forward),
        run: Some(placed),
        ..ReadEnds::default()
    };
    // Right read end: walk forward from the first base past the run's last k-mer.
    if l - (omax + kk) >= 1 {
        let (xw, sh) = walk(seq, omax + kk, 1, &mut |v| {
            placed.ref_base(refb, kk, placed.last, v)
        });
        out.right = Some(match xw {
            Some(xw) if called_tail(seq, xw, 1) >= WALL_MIN_TAIL => {
                out.right_x = Some(xw as usize);
                End::Wall(WallObs {
                    contig,
                    right: forward,
                    g: placed.coord(kk, placed.last, xw - 1 - sh),
                })
            }
            Some(_) => End::Short,
            None => End::Continues,
        });
    }
    // Left read end: walk backward from the base before the run's first k-mer.
    if omin >= 1 {
        let (xw, sh) = walk(seq, omin - 1, -1, &mut |v| {
            placed.ref_base(refb, kk, placed.first, v)
        });
        out.left = Some(match xw {
            Some(xw) if called_tail(seq, xw, -1) >= WALL_MIN_TAIL => {
                out.left_x = Some(xw as usize);
                End::Wall(WallObs {
                    contig,
                    right: !forward,
                    g: placed.coord(kk, placed.first, xw + 1 - sh),
                })
            }
            Some(_) => End::Short,
            None => End::Continues,
        });
    }
    out
}

/// The called bases (A/C/G/T) from read offset `x` to the read's end in direction `step`, `x`
/// included: what a wall's tail is measured in against `WALL_MIN_TAIL`. An `N` is no
/// observation of the foreign side (audit 7 C7-046): the walk passes over it, so a tail of `N`s
/// would otherwise make a wall with no foreign base seen.
fn called_tail(seq: &[u8], x: i64, step: i64) -> usize {
    let tail = if step > 0 {
        &seq[x as usize..]
    } else {
        &seq[..=x as usize]
    };
    tail.iter().filter(|&&b| is_acgt(b)).count()
}

/// The change-point walk from read offset `x0` in direction `step` (+1 or -1). `expect(v)` is the
/// reference base the gene would put at virtual diagonal offset `v`; after an indel shift `sh`,
/// read offset `x` sits at `v = x - sh`. Returns the first foreign offset (`None` when the gene
/// runs to the read end) and the shift in effect at the change point.
fn walk(seq: &[u8], x0: i64, step: i64, expect: &mut dyn FnMut(i64) -> u8) -> (Option<i64>, i64) {
    walk_traced(seq, x0, step, expect, None, None, None)
}

/// One base a walk read (the trace holds them in walk order, one per offset from the start): the
/// score it added, the indel charge included, and the shift it was read on.
#[derive(Clone, Copy, Debug)]
struct Step {
    score: i64,
    sh: i64,
}

/// A branch point of a walk (module doc, step 5, "Indel readings"): a mismatch near the running
/// best where the indel test ran, and one diagonal `c` (not the current `sh`) that passed the
/// walk's own 80% test on the look-ahead window with the bases an insertion reading puts there
/// taken out. `ins`: how many bases that reading inserts (`c` lies `ins` positions ahead of `sh`
/// in walk direction; 0 for a deletion). `cum_before`/`best`: the walk's cumulative score before
/// the base at `x`, and its running maximum there.
#[derive(Clone, Copy, Debug)]
struct Branch {
    x: i64,
    cum_before: i64,
    best: i64,
    c: i64,
    ins: usize,
}

/// [`walk`], three additions for the two-reference junction walls (module doc, step 5).
/// `partner_from`: the offset where a known partner's reference starts spelling the sequence;
/// the indel look-ahead then stops before it, because the bases past it are the partner's and say
/// nothing about whether the gene continues on a shifted diagonal (with `None`, the look-ahead
/// is the full `LOOK_W`, as [`walk`]). `trace`: every base walked, in walk order. `branches`:
/// every branch point's diagonals that pass the indel test as readings ([`Branch`]); recording
/// them changes nothing the walk does or returns.
fn walk_traced(
    seq: &[u8],
    x0: i64,
    step: i64,
    expect: &mut dyn FnMut(i64) -> u8,
    partner_from: Option<i64>,
    mut trace: Option<&mut Vec<Step>>,
    mut branches: Option<&mut Vec<Branch>>,
) -> (Option<i64>, i64) {
    let l = seq.len() as i64;
    let inside = |y: i64| (0..l).contains(&y);
    let before_partner = |y: i64| partner_from.is_none_or(|p| (p - y) * step > 0);
    let mut x = x0;
    let mut sh = 0i64;
    let mut cum = 0i64;
    let mut best = 0i64;
    let mut best_last = x0 - step; // the last GENE base at the maximum (none walked yet)
    let mut sh_at_best = 0i64;
    while inside(x) {
        let b = seq[x as usize];
        if !is_acgt(b) {
            // Not a base call: neither continues nor breaks the gene.
            if let Some(t) = trace.as_deref_mut() {
                t.push(Step { score: 0, sh });
            }
            x += step;
            continue;
        }
        let cum_before = cum;
        if b == expect(x - sh) {
            cum += S_MATCH;
        } else {
            let mut took_shift = false;
            // Only near the running best is an indel worth considering: far below it, the gene
            // has already been left behind.
            if cum >= best + S_MISMATCH {
                let ys: Vec<i64> = (0..=LOOK_W)
                    .map(|i| x + step * i)
                    .filter(|&y| inside(y) && is_acgt(seq[y as usize]) && before_partner(y))
                    .collect();
                if ys.len() >= 2 {
                    let rest = &ys[1..];
                    let cur = rest
                        .iter()
                        .filter(|&&y| seq[y as usize] == expect(y - sh))
                        .count();
                    // The current diagonal explains < 80% of what follows the mismatch.
                    if 5 * cur < 4 * rest.len() {
                        let win = &ys[..ys.len() - 1];
                        // (matches, |shift - sh|) of every alternative diagonal
                        let scored: Vec<(i64, usize)> = (-DIAG_SLOP..=DIAG_SLOP)
                            .filter(|&c| c != sh)
                            .map(|c| {
                                (
                                    c,
                                    win.iter()
                                        .filter(|&&y| seq[y as usize] == expect(y - c))
                                        .count(),
                                )
                            })
                            .collect();
                        // The readings (module doc, step 5): the same test per diagonal, an
                        // insertion's own bases out of its window. Recorded only.
                        if let Some(br) = branches.as_deref_mut() {
                            for c in (-DIAG_SLOP..=DIAG_SLOP).filter(|&c| c != sh) {
                                let ins = if (c - sh) * step > 0 {
                                    (c - sh).unsigned_abs() as usize
                                } else {
                                    0
                                };
                                let w = &win[ins.min(win.len())..];
                                let n = w
                                    .iter()
                                    .filter(|&&y| seq[y as usize] == expect(y - c))
                                    .count();
                                if !w.is_empty() && 5 * n >= 4 * w.len() {
                                    br.push(Branch {
                                        x,
                                        cum_before,
                                        best,
                                        c,
                                        ins,
                                    });
                                }
                            }
                        }
                        let top = scored.iter().map(|&(_, n)| n).max().unwrap_or(0);
                        let dist = scored
                            .iter()
                            .filter(|&&(_, n)| n == top)
                            .map(|&(c, _)| (c - sh).abs())
                            .min()
                            .unwrap_or(0);
                        let winners: Vec<i64> = scored
                            .iter()
                            .filter(|&&(c, n)| n == top && (c - sh).abs() == dist)
                            .map(|&(c, _)| c)
                            .collect();
                        // >= 80% of the window, and not a tie between +s and -s.
                        if 5 * top >= 4 * win.len() && winners.len() == 1 {
                            sh = winners[0];
                            took_shift = true;
                            cum += S_MISMATCH;
                            if b == expect(x - sh) {
                                cum += S_MATCH;
                            }
                        }
                    }
                }
            }
            if !took_shift {
                cum += S_MISMATCH;
            }
        }
        if let Some(t) = trace.as_deref_mut() {
            t.push(Step {
                score: cum - cum_before,
                sh,
            });
        }
        if cum > best {
            best = cum;
            best_last = x;
            sh_at_best = sh;
        } else if cum < best - X_DROP {
            break;
        }
        x += step;
    }
    let read_end = if step > 0 { l - 1 } else { 0 };
    if best_last == read_end {
        return (None, sh_at_best);
    }
    let wall = best_last + step;
    if !inside(wall) {
        return (None, sh_at_best);
    }
    (Some(wall), sh_at_best)
}

/// The two walls of an A->B junction sequence, each read against BOTH genes' references (module
/// doc, step 5): gene A's last base before the junction and the first offset it does not claim,
/// gene B's first base after it and the last offset it does not claim (as `ReadEnds::right_x` /
/// `left_x`, so `contig_geometry`'s interval and overlap read them unchanged).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct TwoReferenceWalls {
    pub a: WallObs,
    pub a_x: usize,
    pub b: WallObs,
    pub b_x: usize,
    /// Each wall's uncertainty region ([`WallRegions`]).
    pub regions: WallRegions,
    /// Each wall's indel-reading interval ([`IndelReadings`]), as reference-coordinate offsets
    /// from the wall's coordinate (`a.g`, `b.g`).
    pub readings: IndelReadings,
}

/// The candidate change points of a walk within [`SUPPORT_LN100`] of its best, as the range of
/// how many bases it claims (`0` = none past its start): the walk's support interval.
fn walk_support(t: &[Step]) -> (usize, usize) {
    let cum: Vec<i64> = std::iter::once(0)
        .chain(t.iter().scan(0i64, |c, st| {
            *c += st.score;
            Some(*c)
        }))
        .collect();
    let best = cum.iter().copied().max().unwrap_or(0);
    let within: Vec<usize> = (0..cum.len())
        .filter(|&j| cum[j] >= best - SUPPORT_LN100)
        .collect();
    (within[0], within[within.len() - 1])
}

/// The walls of a junction sequence whose gene A run (`a`, read toward the junction at its right
/// end) and gene B run (`b`, at its left end) both end in one-reference walls, read against both
/// references at once. `None` when either does not (no partner to read against: the caller keeps
/// each gene's own walk, the one-reference fallback).
///
/// **Rule.** Each gene's wall is its own change point, from a walk whose indel look-ahead stops
/// at the first base the partner's reference spells (the partner's one-reference wall): partner
/// sequence past the junction is no evidence against the gene continuing on a shifted diagonal.
/// And no wall lies past the junction the two references give: the maximum-likelihood change
/// point gene A | gene B over the stretch from A's last run k-mer to B's first, each gene
/// predicting every base on its own diagonal as its walk read it (the walk's per-base scores, an
/// indel shift charged one mismatch), so sequence the partner's reference spells better than the
/// gene's continuation is the partner's, however many matches the gene's reference alone finds in
/// it (the named wall's two-reference comparison, F-022). Equally likely change points (bases
/// both references spell exactly) go to both walls, each taking the end at its own gene: exact
/// microhomology. A wall ends on a base its gene's reference spells; bases neither spells lie
/// between the walls.
///
/// The walls are not read off a gene | untemplated | partner segmentation (the named wall's
/// three states): there a base both references spell can only be one side's, so a shared base at
/// the junction would stop counting toward the four matches that carry a gene across a variant,
/// and a substitution five bases before a junction with one base of chance microhomology would
/// become four bases neither spells. The gene's own change point is the evidence; the partner
/// only bounds it.
pub(crate) fn junction_walls(
    seq: &[u8],
    k: usize,
    a: &ReadEnds,
    b: &ReadEnds,
    refb: &mut RefBases,
) -> Option<TwoReferenceWalls> {
    let (ra, rb) = (a.run?, b.run?);
    let (Some(End::Wall(_)), Some(ax1), Some(End::Wall(_)), Some(bx1)) =
        (a.right, a.right_x, b.left, b.left_x)
    else {
        return None;
    };
    let kk = k as i64;
    // The stretch read against both references: gene A's last run k-mer through gene B's first.
    let (lo, hi) = (ra.last.0, rb.first.0 + kk);
    let cut = two_reference_cut(
        seq,
        kk,
        lo,
        hi,
        ax1 as i64,
        bx1 as i64,
        &mut |is_a, v| {
            if is_a {
                ra.ref_base(refb, kk, ra.last, v)
            } else {
                rb.ref_base(refb, kk, rb.first, v)
            }
        },
        true,
    )?;
    Some(TwoReferenceWalls {
        a: WallObs {
            contig: ra.contig,
            right: ra.forward,
            g: ra.coord(kk, ra.last, cut.a_x as i64 - 1 - cut.sh_a),
        },
        a_x: cut.a_x,
        b: WallObs {
            contig: rb.contig,
            right: !rb.forward,
            g: rb.coord(kk, rb.first, cut.b_first as i64 - cut.sh_b),
        },
        b_x: cut.b_first - 1,
        regions: cut.regions,
        readings: cut.readings.on_reference(ra.forward, rb.forward),
    })
}

/// Where the two-reference walk cuts a join of a sequence (module doc, step 5), in sequence
/// offsets: gene A's reference spells it up to `a_x` (exclusive), its last spelled base read on
/// indel shift `sh_a`; gene B's from `b_first`, read on `sh_b`. A base's reference coordinate is
/// its gene's diagonal at virtual offset `offset - shift` ([`walk`]'s convention): gene A's last
/// spelled base at `a_x - 1 - sh_a`, gene B's first at `b_first - sh_b`. `b_first < a_x` is exact
/// microhomology (both spell `b_first..a_x`); `b_first > a_x`, bases neither spells.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct JoinCut {
    pub a_x: usize,
    pub sh_a: i64,
    pub b_first: usize,
    pub sh_b: i64,
    /// Each wall's uncertainty region ([`WallRegions`]); read by the junction's own walls (the
    /// second pass's crossing test), not by the anatomy's further joins.
    pub regions: WallRegions,
    /// Each wall's INDEL-READING INTERVAL ([`IndelReadings`]): where the wall lies under the
    /// indel readings its walk weighed, as offsets from the wall on its gene's diagonal.
    pub readings: IndelReadings,
}

/// The indel readings a junction's walls admit (module doc, step 5, "Indel readings"), each
/// wall's as an interval of VIRTUAL-offset deltas from the wall on its gene's diagonal
/// (`(min, max)`, both `0` when no reading moves it; positive toward higher contig offsets):
/// `ci_a` for gene A's last base, `ci_b` for gene B's first. A reference coordinate is the
/// diagonal's, so a delta is a reference-coordinate offset, negated where the gene reads on the
/// reverse strand. `widened_a`/`widened_b`: an admitted reading added positions to that wall's
/// uncertainty region. Walls, shifts and breakpoints never read these.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct IndelReadings {
    pub ci_a: (i64, i64),
    pub ci_b: (i64, i64),
    pub widened_a: bool,
    pub widened_b: bool,
}

impl IndelReadings {
    /// The intervals as reference-coordinate offsets: a gene read on the reverse strand counts
    /// its coordinates down as its virtual offsets count up ([`Run::coord`]).
    pub(crate) fn on_reference(self, fwd_a: bool, fwd_b: bool) -> IndelReadings {
        let flip = |(lo, hi): (i64, i64), fwd: bool| if fwd { (lo, hi) } else { (-hi, -lo) };
        IndelReadings {
            ci_a: flip(self.ci_a, fwd_a),
            ci_b: flip(self.ci_b, fwd_b),
            ..self
        }
    }
}

/// [`junction_walls`]'s walk on any two diagonals (audit 6 DEC-7 (c), NF-1): the join of a
/// sequence whose gene A piece's last anchor k-mer starts at `a_last` and gene B piece's first
/// anchor k-mer at `b_first_kmer`, `expect(true, v)` the base gene A's diagonal puts at virtual
/// offset `v` and `expect(false, v)` gene B's. The anatomy places every boundary between two
/// consecutive segments with it, each segment's diagonal fixed by its exact seeds
/// (`anatomy::PairWindows::place_joins`), as the junction's own walls are placed on the gene
/// k-mers' runs: the same one-reference walks toward the join (`End::Wall` with at least
/// `WALL_MIN_TAIL` bases past it, as [`read_ends`] asks), then the same two-reference cut. `None`
/// when either walk does not end in a wall (it runs to the sequence's end, or stops within
/// `WALL_MIN_TAIL` of it) or the stretch is empty: the walk could not place the join, and the
/// caller keeps its seed-bounded ends.
pub(crate) fn join_walls(
    seq: &[u8],
    k: usize,
    a_last: usize,
    b_first_kmer: usize,
    expect: &mut dyn FnMut(bool, i64) -> u8,
) -> Option<JoinCut> {
    join_walls_with(seq, k, a_last, b_first_kmer, expect, true)
}

/// [`join_walls`] without the indel readings: the walks' traces alone, as before they were read
/// (the tests' reference for "readings never move a wall and never narrow a region").
#[cfg(test)]
fn join_walls_trace_only(
    seq: &[u8],
    k: usize,
    a_last: usize,
    b_first_kmer: usize,
    expect: &mut dyn FnMut(bool, i64) -> u8,
) -> Option<JoinCut> {
    join_walls_with(seq, k, a_last, b_first_kmer, expect, false)
}

fn join_walls_with(
    seq: &[u8],
    k: usize,
    a_last: usize,
    b_first_kmer: usize,
    expect: &mut dyn FnMut(bool, i64) -> u8,
    with_readings: bool,
) -> Option<JoinCut> {
    let (l, kk) = (seq.len() as i64, k as i64);
    let (sa0, sb0) = (a_last as i64 + kk, b_first_kmer as i64 - 1);
    // Gene A's one-reference walk toward the join (`read_ends`' right end), then gene B's (its
    // left end).
    if l - sa0 < 1 || sb0 < 0 {
        return None;
    }
    let ax1 = match walk(seq, sa0, 1, &mut |v| expect(true, v)) {
        (Some(xw), _) if called_tail(seq, xw, 1) >= WALL_MIN_TAIL => xw,
        _ => return None,
    };
    let bx1 = match walk(seq, sb0, -1, &mut |v| expect(false, v)) {
        (Some(xw), _) if called_tail(seq, xw, -1) >= WALL_MIN_TAIL => xw,
        _ => return None,
    };
    two_reference_cut(
        seq,
        kk,
        a_last as i64,
        sb0 + 1 + kk,
        ax1,
        bx1,
        expect,
        with_readings,
    )
}

/// The two-reference cut of [`junction_walls`] (module doc, step 5) over the stretch `lo..hi`
/// (gene A's last anchor k-mer through gene B's first), given each gene's one-reference wall
/// (`ax1`: the first offset gene A's walk does not claim; `bx1`: the last gene B's does not) and
/// `expect` as [`join_walls`] takes it. One function for the junction's own walls and every other
/// boundary's, so the two are the same walk.
fn two_reference_cut(
    seq: &[u8],
    kk: i64,
    lo: i64,
    hi: i64,
    ax1: i64,
    bx1: i64,
    expect: &mut dyn FnMut(bool, i64) -> u8,
    with_readings: bool,
) -> Option<JoinCut> {
    if lo >= hi || hi > seq.len() as i64 {
        return None;
    }
    // Each gene's walk toward the junction, the look-ahead ending at the partner's first base.
    let (sa0, sb0) = (lo + kk, hi - kk - 1);
    let mut ta: Vec<Step> = Vec::new();
    let (mut bra, mut brb): (Vec<Branch>, Vec<Branch>) = (Vec::new(), Vec::new());
    let (wa, _) = walk_traced(
        seq,
        sa0,
        1,
        &mut |v| expect(true, v),
        Some(bx1 + 1),
        Some(&mut ta),
        with_readings.then_some(&mut bra),
    );
    let mut tb: Vec<Step> = Vec::new();
    let (wb, _) = walk_traced(
        seq,
        sb0,
        -1,
        &mut |v| expect(false, v),
        Some(ax1 - 1),
        Some(&mut tb),
        with_readings.then_some(&mut brb),
    );
    // The first base gene A's walk does not claim, and gene B's first claimed base.
    let (wa, wb_first) = (wa?, wb? + 1);
    // Per base of the stretch and per gene: (score, the gene's reference spells it, shift).
    // Inside its own run k-mer a gene reads on the run's diagonal; past it, as its walk read the
    // base; past where its walk stopped, on the walk's last shift.
    let m = (hi - lo) as usize;
    let mut read = |is_a: bool, x: i64, sh: i64| {
        let (base, want) = (seq[x as usize], expect(is_a, x - sh));
        let spelled = is_acgt(base) && base == want;
        let score = if !is_acgt(base) {
            0
        } else if spelled {
            S_MATCH
        } else {
            S_MISMATCH
        };
        (score, spelled, sh)
    };
    let last_sh = |t: &[Step]| t.last().map_or(0, |s| s.sh);
    let mut sa: Vec<(i64, bool, i64)> = Vec::with_capacity(m);
    let mut sb: Vec<(i64, bool, i64)> = Vec::with_capacity(m);
    for x in lo..hi {
        sa.push(if x < sa0 {
            read(true, x, 0)
        } else if let Some(st) = ta.get((x - sa0) as usize) {
            let (_, spelled, _) = read(true, x, st.sh);
            (st.score, spelled, st.sh)
        } else {
            read(true, x, last_sh(&ta))
        });
        sb.push(if x > sb0 {
            read(false, x, 0)
        } else if let Some(st) = tb.get((sb0 - x) as usize) {
            let (_, spelled, _) = read(false, x, st.sh);
            (st.score, spelled, st.sh)
        } else {
            read(false, x, last_sh(&tb))
        });
    }
    // The change point gene A | gene B: gene A on [lo, lo + t), gene B on [lo + t, hi). Integer
    // sums, so a tie is exact; its ends are each gene's end of the tie.
    let mut f: Vec<i64> = Vec::with_capacity(m + 1);
    f.push(sb.iter().map(|s| s.0).sum());
    for (x, y) in sa.iter().zip(&sb) {
        let prev = f[f.len() - 1];
        f.push(prev + x.0 - y.0);
    }
    let best = *f.iter().max()?;
    let t_hi = lo + (0..=m).rev().find(|&t| f[t] == best)? as i64;
    let t_lo = lo + (0..=m).find(|&t| f[t] == best)? as i64;
    // Each wall: its walk's, never past the two-reference junction, on a base its gene spells.
    let spelled_a = |x: i64| x < lo || (x < hi && sa[(x - lo) as usize].1);
    let spelled_b = |x: i64| x >= hi || (x >= lo && sb[(x - lo) as usize].1);
    let mut a_x = wa.min(t_hi);
    while a_x > lo && !spelled_a(a_x - 1) {
        a_x -= 1;
    }
    let mut b_first = wb_first.max(t_lo);
    while b_first < hi && !spelled_b(b_first) {
        b_first += 1;
    }
    if b_first < 1 {
        return None;
    }
    // THE UNCERTAINTY REGIONS (`WallRegions`). Gene A's last base: every count of bases its walk
    // could claim within the support interval (`walk_support`), none past the cut; plus the cut's
    // own supported positions on bases A's walk claims (microhomology the walk's support alone
    // would cut short); plus the wall itself. Gene B's first base: the same, mirrored.
    let cut_hi = (0..=m)
        .filter(|&t| f[t] >= best - SUPPORT_LN100)
        .collect::<Vec<usize>>();
    let (wa_lo, wa_hi) = walk_support(&ta);
    let mut a_cands: Vec<i64> = (wa_lo..=wa_hi)
        .map(|j| sa0 + j as i64 - 1)
        .filter(|&c| c < t_hi)
        .collect();
    a_cands.extend(
        cut_hi
            .iter()
            .map(|&t| lo + t as i64 - 1)
            .filter(|&c| c < wa),
    );
    a_cands.push(a_x - 1);
    let (wb_lo, wb_hi) = walk_support(&tb);
    let mut b_cands: Vec<i64> = (wb_lo..=wb_hi)
        .map(|j| sb0 - j as i64 + 1)
        .filter(|&c| c >= t_lo)
        .collect();
    b_cands.extend(
        cut_hi
            .iter()
            .map(|&t| lo + t as i64)
            .filter(|&c| c >= wb_first),
    );
    b_cands.push(b_first);
    let hull = |v: &[i64]| {
        let (a, b) = (*v.iter().min().unwrap_or(&0), *v.iter().max().unwrap_or(&0));
        (a.max(0) as usize, b.max(0) as usize)
    };
    // The shift each wall base was read on (`lo <= a_x - 1 < hi`, `lo <= b_first < hi`, or a
    // base of the run k-mer itself, on the run's own diagonal).
    let sh_a = if a_x > lo {
        sa[(a_x - 1 - lo) as usize].2
    } else {
        0
    };
    let sh_b = if b_first < hi {
        sb[(b_first - lo) as usize].2
    } else {
        0
    };
    // THE INDEL READINGS (module doc, step 5): each wall's region gains the positions an admitted
    // reading supports, and each wall's interval every alternative change point, as a
    // virtual-offset delta from the wall (gene A's last base `a_x - 1` read on `sh_a`, gene B's
    // first `b_first` on `sh_b`).
    let (va, vb) = (a_x - 1 - sh_a, b_first - sh_b);
    let mut readings = IndelReadings::default();
    let widen = |ci: &mut (i64, i64), d: i64| *ci = (ci.0.min(d), ci.1.max(d));
    // Gene A's alternative last bases (contig offset, diagonal), gene B's alternative first.
    let mut alt_a: Vec<(i64, i64)> = Vec::new();
    let mut alt_b: Vec<(i64, i64)> = Vec::new();
    let (trace_a, trace_b) = (a_cands.len(), b_cands.len());
    // The two-reference cut under a reading: the change point gene A | gene B with the reading's
    // per-base scores in place of its gene's trace over the bases it covers. The trace reads a
    // gene's bases past an insertion it refused on the wrong diagonal, as mismatches, so the
    // trace's cut can fall short of them on a chance match of the partner's; under the reading
    // they are the gene's. Gene A's end of it (the last maximum), or gene B's (the first).
    let cut_under = |is_a: bool, r: &[(i64, i64, bool)], br: &Branch| -> i64 {
        let (mut ra, mut rb): (Vec<i64>, Vec<i64>) = (
            sa.iter().map(|s| s.0).collect(),
            sb.iter().map(|s| s.0).collect(),
        );
        let mut prev = br.cum_before;
        for &(y, cum, _) in r {
            if (lo..hi).contains(&y) {
                let row = if is_a { &mut ra } else { &mut rb };
                row[(y - lo) as usize] = cum - prev;
            }
            prev = cum;
        }
        let mut fr: Vec<i64> = Vec::with_capacity(m + 1);
        fr.push(rb.iter().sum());
        for (x, y) in ra.iter().zip(&rb) {
            fr.push(fr[fr.len() - 1] + x - y);
        }
        let top = fr.iter().copied().max().unwrap_or(0);
        let at = |t: usize| lo + t as i64;
        if is_a {
            at((0..=m).rev().find(|&t| fr[t] == top).unwrap_or(m))
        } else {
            at((0..=m).find(|&t| fr[t] == top).unwrap_or(0))
        }
    };
    if with_readings {
        let best_a = walk_best(&ta);
        for br in &bra {
            let r = continuation(seq, br, 1, Some(bx1 + 1), &mut |v| expect(true, v));
            let cut = cut_under(true, &r, br);
            if let Some(cp) = admit(&r, br, best_a, |y| y < cut, &mut a_cands) {
                alt_a.push((cp, br.c));
            }
        }
        alt_a.extend(
            unshifted(&ta, best_a, sa0, 1)
                .into_iter()
                .filter(|&(y, _)| y < t_hi),
        );
        let best_b = walk_best(&tb);
        for br in &brb {
            let r = continuation(seq, br, -1, Some(ax1 - 1), &mut |v| expect(false, v));
            let cut = cut_under(false, &r, br);
            if let Some(cp) = admit(&r, br, best_b, |y| y >= cut, &mut b_cands) {
                alt_b.push((cp, br.c));
            }
        }
        alt_b.extend(
            unshifted(&tb, best_b, sb0, -1)
                .into_iter()
                .filter(|&(y, _)| y >= t_lo),
        );
    }
    // A reading ending on the wall's own base leaves the partner what the walls leave it (the
    // crossed-walls stretch, already the boundary's interval); any other leaves the partner's
    // end free to lie as far into the bases it gives to neither gene.
    for &(y, c) in &alt_a {
        widen(&mut readings.ci_a, y - c - va);
        let gap = b_first - (y + 1);
        if y != a_x - 1 && gap > 0 {
            widen(&mut readings.ci_b, -gap);
        }
    }
    for &(y, c) in &alt_b {
        widen(&mut readings.ci_b, y - c - vb);
        let gap = y - a_x;
        if y != b_first && gap > 0 {
            widen(&mut readings.ci_a, gap);
        }
    }
    let regions = WallRegions {
        a_last: hull(&a_cands),
        b_first: hull(&b_cands),
    };
    readings.widened_a = regions.a_last != hull(&a_cands[..trace_a]);
    readings.widened_b = regions.b_first != hull(&b_cands[..trace_b]);
    Some(JoinCut {
        a_x: a_x as usize,
        sh_a,
        b_first: b_first as usize,
        sh_b,
        regions,
        readings,
    })
}

/// One reading's continuation from its branch point (module doc, step 5, "Indel readings"),
/// scored as the walk scores a shift it takes: one mismatch for the indel, then each base on the
/// reading's diagonal (`S_MATCH`/`S_MISMATCH`, 0 for `N`), except that the bases the reading
/// inserts score 0 (neither gene's, under it). It stops before the partner's first spelled base
/// or where the walk would ([`X_DROP`] below the running maximum). Per base: (offset, cumulative
/// score after it, the reading claims it: past its inserted bases and spelled on its diagonal).
fn continuation(
    seq: &[u8],
    br: &Branch,
    step: i64,
    partner_from: Option<i64>,
    expect: &mut dyn FnMut(i64) -> u8,
) -> Vec<(i64, i64, bool)> {
    let l = seq.len() as i64;
    let mut out = Vec::new();
    let (mut cum, mut best) = (br.cum_before + S_MISMATCH, br.best);
    let mut y = br.x;
    let mut i = 0usize;
    while (0..l).contains(&y) && partner_from.is_none_or(|p| (p - y) * step > 0) {
        let b = seq[y as usize];
        let spelled = i >= br.ins && is_acgt(b) && b == expect(y - br.c);
        if i >= br.ins && is_acgt(b) {
            // The branch base's mismatch is the indel's charge, already counted.
            if spelled {
                cum += S_MATCH;
            } else if i > 0 {
                cum += S_MISMATCH;
            }
        }
        out.push((y, cum, spelled));
        if cum > best {
            best = cum;
        } else if cum < best - X_DROP {
            break;
        }
        y += step;
        i += 1;
    }
    out
}

/// Whether a reading is admitted (module doc, step 5): it claims a base past its indel (its
/// maximum over the bases it claims exceeds the walk's score before the branch point) and lies
/// within [`SUPPORT_LN100`] of the walk's maximum `best`. If so, its claimed positions within
/// `SUPPORT_LN100` of the larger maximum on the wall's side of the two-reference cut (`inside`)
/// join the region candidates, and its change point (the first maximum there) is returned.
fn admit(
    r: &[(i64, i64, bool)],
    br: &Branch,
    best: i64,
    inside: impl Fn(i64) -> bool,
    cands: &mut Vec<i64>,
) -> Option<i64> {
    let claimed = || r.iter().filter(|&&(y, _, sp)| sp && inside(y));
    let best_r = claimed().map(|&(_, c, _)| c).max()?;
    if best_r <= br.cum_before || best_r < best - SUPPORT_LN100 {
        return None;
    }
    let m = best.max(best_r);
    cands.extend(
        claimed()
            .filter(|&&(_, c, _)| c >= m - SUPPORT_LN100)
            .map(|&(y, _, _)| y),
    );
    claimed()
        .find(|&&(_, c, _)| c == best_r)
        .map(|&(y, _, _)| y)
}

/// The readings WITHOUT each shift the walk took before its change point (module doc, step 5):
/// the walk's trace up to that branch point, whose change point is the first maximum of that
/// prefix. Those within [`SUPPORT_LN100`] of the walk's maximum `best`, as (the last claimed
/// base's offset, the diagonal it was read on); walking from `x0` in direction `step`, the run's
/// own base before `x0` when the prefix claims none. A shift past the change point is no part of
/// the walk's reading, so there is no reading without it.
fn unshifted(t: &[Step], best: i64, x0: i64, step: i64) -> Vec<(i64, i64)> {
    let cum: Vec<i64> = std::iter::once(0)
        .chain(t.iter().scan(0i64, |c, st| {
            *c += st.score;
            Some(*c)
        }))
        .collect();
    let claimed = cum.iter().position(|&c| c == best).unwrap_or(0);
    let mut out = Vec::new();
    let (mut pmax, mut pj) = (0i64, 0usize);
    for j0 in 0..claimed {
        if cum[j0] > pmax {
            (pmax, pj) = (cum[j0], j0);
        }
        let prev = if j0 == 0 { 0 } else { t[j0 - 1].sh };
        if t[j0].sh != prev && pmax >= best - SUPPORT_LN100 {
            let sh = if pj == 0 { 0 } else { t[pj - 1].sh };
            out.push((x0 + step * (pj as i64 - 1), sh));
        }
    }
    out
}

/// Every base a walk reads from offset `x0` in direction `step` on the diagonal of `r`'s k-mer at
/// `anchor`, the look-ahead unbounded ([`walk`]'s own model): its trace, empty when `x0` is off
/// the sequence.
fn walk_trace(
    seq: &[u8],
    x0: i64,
    step: i64,
    r: &Run,
    anchor: (i64, i64),
    k: i64,
    refb: &mut RefBases,
) -> Vec<Step> {
    let mut t = Vec::new();
    if (0..seq.len() as i64).contains(&x0) {
        walk_traced(
            seq,
            x0,
            step,
            &mut |v| r.ref_base(refb, k, anchor, v),
            None,
            Some(&mut t),
            None,
        );
    }
    t
}

/// The walk's maximum: the score of the bases up to its change point (0 when it claims none).
fn walk_best(t: &[Step]) -> i64 {
    t.iter()
        .scan(0i64, |cum, s| {
            *cum += s.score;
            Some(*cum)
        })
        .fold(0, i64::max)
}

/// Whether an A->B junction sequence is ONE locus, read against both genes' references (module
/// doc, step 6; audit 6, C6-014): `Some(true)` when either gene's reference explains the
/// sequence across the junction at least as well as the junction does, `Some(false)` when the
/// junction explains it strictly better for both. `None` when either gene's run is not placed:
/// there is no partner to read against, and the caller keeps the one-reference rule. One of the
/// two rules of a junction contig's one-locus verdict (`contig_geometry::one_locus_either`, which
/// also says one locus when a gene's walk toward the junction runs to the sequence's end).
///
/// **Rule.** Two hypotheses over the bases past gene A's run (gene A's walk toward the junction,
/// to the sequence's right end), each a sum of the walks' own per-base scores:
/// - one locus: gene A's reference explains them up to its own change point (the walk's
///   maximum, so its mismatch tolerance and X-drop are the model's), and the rest are chance;
/// - a junction: gene A explains a prefix of the stretch from its last run k-mer to gene B's
///   first (`junction_walls`'s stretch), gene B explains the stretch from some point on and goes
///   on through its run to ITS change point, bases between the two (neither's: untemplated) and
///   past gene B's change point are chance.
///
/// Gene A makes the sequence one locus when the first scores at least as well as the second;
/// a stretch gene B's reference explains strictly better is the partner's, so a junction. The
/// same with the roles swapped over the bases past gene B's run toward the sequence's left end.
/// Both hypotheses end each gene at its own change point, so a non-reference end of the sequence
/// (a sequencing error, an adapter, a recruit-extended tail) weighs on neither: the one-reference
/// rule asked whether a gene's reference spelled the sequence to its very last base, which one
/// such base defeated, and it never asked the partner, so a partner more than ~76% identical to
/// the gene's continuation read as the gene. That rule still stands beside this one
/// (`contig_geometry::one_locus_either`): a gene's walk that does run to the end still says one
/// locus, close partner or not, and where that rule alone holds a contig one locus (a short
/// decisive side, which this comparison reads as a junction) a non-reference base within the
/// end's last few bases still hides it (both known limitations in docs/FUSION_FILTER.md). The
/// partner's segment always holds its first run
/// k-mer, so a junction is never a chance match of the partner's diagonal in a tail. No new
/// constant: the scores are the walk's (`S_MATCH`, `S_MISMATCH`, the shift's one-mismatch
/// charge, `X_DROP`), the comparison exact integer sums.
pub(crate) fn one_locus(
    seq: &[u8],
    k: usize,
    a: &ReadEnds,
    b: &ReadEnds,
    refb: &mut RefBases,
) -> Option<bool> {
    let (ra, rb) = (a.run?, b.run?);
    let kk = k as i64;
    // The stretch the junction splits: gene A's last run k-mer through gene B's first.
    let (lo, hi) = (ra.last.0, rb.first.0 + kk);
    if lo >= hi || hi > seq.len() as i64 {
        return None;
    }
    // Each gene's walk toward the junction (the walks `read_ends` ran), and away from it past
    // the stretch: gene A's from before its last run k-mer, gene B's from after its first.
    let (sa0, sb0) = (ra.last.0 + kk, rb.first.0 - 1);
    let ta = walk_trace(seq, sa0, 1, &ra, ra.last, kk, refb);
    let tb = walk_trace(seq, sb0, -1, &rb, rb.first, kk, refb);
    let ta_out = walk_trace(seq, lo - 1, -1, &ra, ra.last, kk, refb);
    let tb_out = walk_trace(seq, hi, 1, &rb, rb.first, kk, refb);
    // A base of a run k-mer, on the run's own diagonal.
    let mut on_kmer = |r: &Run, anchor: (i64, i64), x: i64| {
        let base = seq[x as usize];
        if !is_acgt(base) {
            0
        } else if base == r.ref_base(refb, kk, anchor, x) {
            S_MATCH
        } else {
            S_MISMATCH
        }
    };
    // Per base of the stretch and per gene: its score, `None` past where its walk stopped (the
    // walk has left the gene there, under either hypothesis).
    let m = (hi - lo) as usize;
    let mut sa: Vec<Option<i64>> = Vec::with_capacity(m);
    let mut sb: Vec<Option<i64>> = Vec::with_capacity(m);
    for x in lo..hi {
        sa.push(if x < sa0 {
            Some(on_kmer(&ra, ra.last, x))
        } else {
            ta.get((x - sa0) as usize).map(|s| s.score)
        });
        sb.push(if x > sb0 {
            Some(on_kmer(&rb, rb.first, x))
        } else {
            tb.get((sb0 - x) as usize).map(|s| s.score)
        });
    }
    // The junction over the stretch: gene A on [lo, lo + t1), chance on [lo + t1, lo + t2), gene
    // B on [lo + t2, hi), t1 <= t2.
    let mut suf_b: Vec<Option<i64>> = vec![None; m + 1];
    suf_b[m] = Some(0);
    for i in (0..m).rev() {
        suf_b[i] = suf_b[i + 1].zip(sb[i]).map(|(s, x)| s + x);
    }
    let (mut pre_a, mut best_pre_a) = (Some(0i64), 0i64);
    let mut junction = i64::MIN;
    for t in 0..=m {
        if t > 0 {
            pre_a = pre_a.zip(sa[t - 1]).map(|(s, x)| s + x);
        }
        if let Some(p) = pre_a {
            best_pre_a = best_pre_a.max(p);
        }
        if let Some(s) = suf_b[t] {
            junction = junction.max(best_pre_a + s);
        }
    }
    let kmer_a: i64 = sa[..(sa0 - lo) as usize].iter().flatten().sum();
    let kmer_b: i64 = sb[(sb0 + 1 - lo) as usize..].iter().flatten().sum();
    let a_one_locus = kmer_a + walk_best(&ta) >= junction + walk_best(&tb_out);
    let b_one_locus = kmer_b + walk_best(&tb) >= junction + walk_best(&ta_out);
    Some(a_one_locus || b_one_locus)
}

/// Where a placed foreign locus starts spelling a junction sequence, reading from the junction
/// toward the gene: the foreign side of a breakend's junction, which the gene's own wall cannot
/// see. The gene's wall puts any microhomology on the gene side (its change point runs as far as
/// the gene keeps spelling), so the foreign locus may already spell some bases before it; and a
/// variant or a non-templated base at the junction leaves bases neither side spells.
///
/// `seq` is the junction sequence with the gene on the left and `wall` its first base past the
/// gene's wall; the foreign placement puts that base at the foreign locus's `boundary` (1-based)
/// and says which way the foreign segment runs from it (`extends_right`: the sequence reads the
/// reference forward). The walk is the gene wall's change point ([`walk`], same model, same
/// indel shifts) run from the sequence's far foreign end back toward the gene on that diagonal,
/// so the answer rests on the foreign bases the placement voted for, not on the one base at the
/// boundary (a placement's median diagonal can sit a base off at the junction when an indel lies
/// between it and the k-mers that placed it). Returns the offset of the first base the foreign
/// locus spells: `wall` with no microhomology, less with it, more where the bases next to the
/// wall are spelled by neither side; `seq.len()` when the foreign locus does not spell even the
/// far end (the placement and this sequence disagree, and a consumer reads that as unmeasured).
pub(crate) fn foreign_spelled_from(
    refb: &mut RefBases,
    chrom: &str,
    boundary: i64,
    extends_right: bool,
    seq: &[u8],
    wall: usize,
) -> Option<usize> {
    if wall >= seq.len() {
        return None;
    }
    let contig = refb.contig_id(chrom);
    let (b0, w) = (boundary - 1, wall as i64);
    // The foreign reference base the sequence would show at offset `v`.
    let mut expect = |v: i64| -> u8 {
        if extends_right {
            refb.base(contig, b0 + (v - w))
        } else {
            complement(refb.base(contig, b0 - (v - w)))
        }
    };
    Some(spelled_from(seq, &mut expect).0)
}

/// [`foreign_spelled_from`]'s walk with any reference accessor: `expect(v)` is the base the
/// placed foreign locus puts at virtual offset `v` of `seq` on the anchor's diagonal. Returns the
/// offset of the first base of `seq` that locus spells (0 when it spells `seq` to its start,
/// `seq.len()` when it does not spell even the far end) and the indel shift in effect there: that
/// base sits at virtual offset `offset - shift`, so its reference coordinate is the diagonal's
/// image of `offset - shift` ([`walk`]'s convention).
pub(crate) fn spelled_from(seq: &[u8], expect: &mut dyn FnMut(i64) -> u8) -> (usize, i64) {
    let (first_not, sh) = walk(seq, seq.len() as i64 - 1, -1, expect);
    (first_not.map_or(0, |x| x as usize + 1), sh)
}

/// Whether two wall observations are one wall: the same contig and side, within `MODE_TOL` bases
/// (the test [`modal_wall`] counts by).
pub(crate) fn same_wall(a: &WallObs, b: &WallObs) -> bool {
    a.contig == b.contig && a.right == b.right && (a.g - b.g).abs() <= MODE_TOL
}

/// The modal wall of a set of reads: the observation with the most observations within
/// `MODE_TOL` bases on its own contig and side, ties to the smallest `(contig name, side, G)`.
/// Returns the mode and how many READS have an observation within `MODE_TOL` of it.
pub(crate) fn modal_wall(
    reads: &[&ReadWalls],
    contig_name: &dyn Fn(u16) -> String,
) -> Option<(WallObs, usize)> {
    let mut obs: Vec<(String, WallObs)> = reads
        .iter()
        .flat_map(|r| r.observations())
        .map(|o| (contig_name(o.contig), o))
        .collect();
    if obs.is_empty() {
        return None;
    }
    obs.sort_by(|a, b| (&a.0, a.1.right, a.1.g).cmp(&(&b.0, b.1.right, b.1.g)));
    let near = same_wall;
    let mut best: Option<(usize, WallObs)> = None;
    let mut prev: Option<WallObs> = None;
    for (_, o) in &obs {
        if prev == Some(*o) {
            continue;
        }
        prev = Some(*o);
        let n = obs.iter().filter(|(_, p)| near(o, p)).count();
        // Ascending order, strictly greater: ties stay with the smallest.
        if best.is_none_or(|(bn, _)| n > bn) {
            best = Some((n, *o));
        }
    }
    let (_, mode) = best?;
    let n_reads = reads
        .iter()
        .filter(|r| r.observations().any(|o| near(&mode, &o)))
        .count();
    Some((mode, n_reads))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn scores_are_the_change_point_models_log_likelihood_ratios() {
        let (delta, p_f): (f64, f64) = (0.01, 0.25);
        assert_eq!(S_MATCH, (((1.0 - delta) / p_f).ln() * 1e6).round() as i64);
        assert_eq!(
            S_MISMATCH,
            ((delta / (1.0 - p_f)).ln() * 1e6).round() as i64
        );
    }

    fn pseudo(n: usize, mut seed: u64) -> Vec<u8> {
        (0..n)
            .map(|_| {
                seed = seed
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                b"ACGT"[((seed >> 33) % 4) as usize]
            })
            .collect()
    }

    fn rc(s: &[u8]) -> Vec<u8> {
        s.iter().rev().map(|&b| complement(b)).collect()
    }

    /// Foreign sequence that disagrees with `cont` at every base (its complement, not reversed), so
    /// no chance match can move a change point in these fixtures.
    fn anti(cont: &[u8]) -> Vec<u8> {
        cont.iter().map(|&b| complement(b)).collect()
    }

    /// A walk over `read` against `reference` on the diagonal read[i] ~ reference[i + d].
    fn walk_fwd(read: &[u8], reference: &[u8], x0: i64, d: i64) -> (Option<i64>, i64) {
        walk(read, x0, 1, &mut |v| {
            let p = v + d;
            if p < 0 || p as usize >= reference.len() {
                b'N'
            } else {
                reference[p as usize]
            }
        })
    }

    #[test]
    fn a_clean_junction_walls_at_the_first_foreign_base() {
        let gene = pseudo(300, 1);
        let read: Vec<u8> = [&gene[100..160], &anti(&gene[160..220])[..]].concat();
        assert_eq!(walk_fwd(&read, &gene, 30, 100), (Some(60), 0));
        // A foreign base that happens to equal the gene's next base is microhomology: it goes to
        // the gene side, exactly one base further.
        let mut read = read;
        read[60] = gene[160];
        assert_eq!(walk_fwd(&read, &gene, 30, 100).0, Some(61));
    }

    #[test]
    fn the_gene_running_to_the_read_end_is_no_wall() {
        let gene = pseudo(300, 3);
        let read = gene[100..220].to_vec();
        assert_eq!(walk_fwd(&read, &gene, 30, 100).0, None);
    }

    /// A mismatch k bases before the junction: the change point crosses it when at least four
    /// matches follow (4 x 1.376 > 4.317), and stops at it when fewer do.
    #[test]
    fn a_gene_side_mismatch_is_crossed_when_enough_matches_follow() {
        let gene = pseudo(300, 5);
        for (before, crossed) in [(3usize, false), (4, false), (5, true), (12, true)] {
            let mut read: Vec<u8> = [&gene[100..170], &anti(&gene[170..230])[..]].concat();
            let at = 70 - before;
            read[at] = complement(read[at]);
            let (xw, _) = walk_fwd(&read, &gene, 20, 100);
            let want = if crossed { 70 } else { at as i64 };
            assert_eq!(
                xw,
                Some(want),
                "mismatch {before} bases before the junction"
            );
        }
    }

    #[test]
    fn a_small_deletion_or_insertion_before_the_junction_is_taken_as_a_shift() {
        let gene = pseudo(400, 7);
        let foreign = anti(&gene[190..250]);
        // 2-base deletion 25 bases before the junction: read = gene[100..145] + gene[147..190].
        let read: Vec<u8> = [&gene[100..145], &gene[147..190], &foreign[..]].concat();
        let (xw, sh) = walk_fwd(&read, &gene, 20, 100);
        assert_eq!(xw, Some(45 + 43));
        assert_eq!(sh, -2, "a deletion moves the read ahead on the reference");
        // 3-base insertion; the gene resumes at 145 and continues to 187.
        let ins = anti(&gene[145..148]);
        let foreign = anti(&gene[187..247]);
        let read: Vec<u8> = [&gene[100..145], &ins[..], &gene[145..187], &foreign[..]].concat();
        let (xw, sh) = walk_fwd(&read, &gene, 20, 100);
        assert_eq!(xw, Some(45 + 3 + 42));
        assert_eq!(sh, 3);
    }

    /// The indel look-ahead next to a known partner (step 5). A 1-bp deletion eight bases before
    /// the junction leaves seven gene bases on a diagonal shifted by one, then the partner's
    /// sequence. The full 20-base look-ahead is mostly partner, which no shifted diagonal
    /// explains, so the walk stops at the deletion; ending the look-ahead at the partner's first
    /// base, the shifted diagonal explains every gene base in it, the shift is taken (charged one
    /// mismatch) and the wall is the junction. With fewer than four gene bases past the deletion
    /// the shift does not pay for itself and the wall stays at the deletion either way.
    #[test]
    fn the_look_ahead_ends_at_the_partner_so_an_indel_near_the_junction_is_a_shift() {
        let mut gene = pseudo(400, 23);
        // No homopolymer at the deletion, so it sits exactly where it is put.
        for p in 180..200 {
            if gene[p] == gene[p + 1] {
                gene[p + 1] = complement(gene[p + 1]);
            }
        }
        for (d, crossed) in [(8usize, true), (5, true), (4, false), (2, false)] {
            let del = 200 - d; // gene[200 - d] is deleted; d - 1 gene bases follow it
            let read: Vec<u8> = [
                &gene[100..del],
                &gene[del + 1..200],
                &anti(&gene[200..260])[..],
            ]
            .concat();
            let junction = 99i64; // first partner base, as a read offset (99 gene bases)
            let (one_ref, _) = walk_fwd(&read, &gene, 20, 100);
            assert_eq!(
                one_ref,
                Some((del - 100) as i64),
                "d={d}: no partner, stops"
            );
            let (two, sh) = walk_traced(
                &read,
                20,
                1,
                &mut |v| gene.get((v + 100) as usize).copied().unwrap_or(b'N'),
                Some(junction),
                None,
                None,
            );
            if crossed {
                assert_eq!((two, sh), (Some(junction), -1), "d={d}");
            } else {
                assert_eq!(two, Some((del - 100) as i64), "d={d}");
            }
        }
    }

    #[test]
    fn an_n_is_neither_a_match_nor_a_mismatch() {
        let gene = pseudo(300, 9);
        let mut read: Vec<u8> = [&gene[100..170], &anti(&gene[170..230])[..]].concat();
        read[67] = b'N';
        read[68] = b'N';
        assert_eq!(walk_fwd(&read, &gene, 20, 100).0, Some(70));
    }

    /// A tie between shifting +s and -s is not taken. After the mismatch the read continues a
    /// (CA)n one base out of phase with the reference, which the +1 and -1 diagonals explain
    /// equally well; taking either would be a choice by search order, which is what made a
    /// read and its reverse complement disagree.
    #[test]
    fn a_tied_shift_is_not_taken() {
        let reference: Vec<u8> = [
            &b"ACGTTGCAAGCTTCGATCGGATCCAGTACTGA"[..],
            &b"CACACACACACACACACACACACACACACACA"[..],
        ]
        .concat();
        let mut read: Vec<u8> = reference[..32].to_vec();
        read.push(b'G'); // mismatches reference[32] = C, and reference[31] = A, reference[33] = A
        read.extend_from_slice(b"CACACACACACACACACACACACACACACA");
        let (xw, sh) = walk_fwd(&read, &reference, 23, 0);
        assert_eq!(sh, 0, "a tied shift must not be taken");
        assert_eq!(xw, Some(32));
    }

    /// A synthetic index + reference: gene k-mers of `reference[g0..g1]` on contig 0.
    fn fixture(
        reference: &[u8],
        g0: usize,
        g1: usize,
        k: usize,
    ) -> (FusionIndex, GeneKmerPositions) {
        let mut kmer_to_gene = HashMap::new();
        let mut map = HashMap::new();
        for (h, pos, fwd) in kmer_iter_stranded(&reference[g0..g1], k) {
            kmer_to_gene.insert(h, 0u32);
            map.insert(h, (0u16, (g0 + pos) as u32, fwd));
        }
        let index = FusionIndex {
            kmer_to_gene,
            gene_names: vec!["GENEA".into()],
            gene_chroms: vec!["chr1".into()],
            gene_strands: vec!['+'],
            gene_tx_start: vec![g0 as i64],
            gene_tx_end: vec![g1 as i64],
            has_strand: true,
            unique_kmers: None,
            gene_unique_total: None,
            multi_copy_kmers: None,
        };
        (index, GeneKmerPositions::from_map(map))
    }

    fn refbases(dir: &Path, reference: &[u8]) -> RefBases {
        let fa = dir.join("ref.fa");
        let mut body = b">chr1\n".to_vec();
        for chunk in reference.chunks(60) {
            body.extend_from_slice(chunk);
            body.push(b'\n');
        }
        std::fs::write(&fa, body).unwrap();
        std::fs::write(
            dir.join("ref.fa.fai"),
            format!("chr1\t{}\t6\t60\t61\n", reference.len()),
        )
        .unwrap();
        let mut rb = RefBases::open(&fa).unwrap();
        assert_eq!(rb.contig_id("chr1"), 0);
        rb
    }

    /// The same read and its reverse complement give the same wall: coordinate and side come from
    /// the gene k-mers' strand and the read end, not from how the read was stored. Also checks the
    /// gene at either read end and the coordinate convention.
    #[test]
    fn the_wall_is_the_same_on_both_strands_and_at_either_read_end() {
        let dir = tempfile::tempdir().unwrap();
        let reference = pseudo(3000, 11);
        let k = 23;
        let (index, pos) = fixture(&reference, 1000, 2000, k);
        let mut rb = refbases(dir.path(), &reference);
        // gene 1400..1500 (0-based), then foreign: last gene base is 1-based 1500, side right.
        let read: Vec<u8> = [&reference[1400..1500], &anti(&reference[1500..1550])[..]].concat();
        let w = read_walls(&read, 0, k, &index, &pos, &mut rb);
        let want = WallObs {
            contig: 0,
            right: true,
            g: 1500,
        };
        assert_eq!(w.forward, Some(true));
        assert_eq!(w.right_end, Some(want));
        assert_eq!(w.left_end, None);
        assert_eq!(want.gene_wall_pos(), 1500);
        assert_eq!(
            w.right_end_x,
            Some(100),
            "the first foreign base, as a read offset"
        );
        let r = read_walls(&rc(&read), 0, k, &index, &pos, &mut rb);
        assert_eq!(
            r.left_end_x,
            Some(49),
            "the foreign base next to the gene, stored rc"
        );
        assert_eq!(r.forward, Some(false));
        assert_eq!(
            r.left_end,
            Some(want),
            "the same wall, now at the stored left end"
        );
        assert_eq!(r.right_end, None);
        // Foreign BEFORE the gene: the last gene base is the first gene base, 1-based 1401, left.
        let read: Vec<u8> = [&anti(&reference[1350..1400])[..], &reference[1400..1500]].concat();
        let want = WallObs {
            contig: 0,
            right: false,
            g: 1401,
        };
        assert_eq!(
            read_walls(&read, 0, k, &index, &pos, &mut rb).left_end,
            Some(want)
        );
        assert_eq!(
            read_walls(&rc(&read), 0, k, &index, &pos, &mut rb).right_end,
            Some(want)
        );
        assert_eq!(want.gene_wall_pos(), 1401);
    }

    /// Audit 7 C7-106: the read's run at its constants. Exactly `MIN_RUN_KMERS` (3) collinear gene
    /// k-mers (k + 2 gene bases) place the read; one fewer does not. Of two same-strand diagonals
    /// the one with more k-mers is the run (60 gene bases against 50). Two equal diagonals (50 and
    /// 50) tie, and the tie goes to the lower reference position, the same for the read and its
    /// reverse complement.
    #[test]
    fn the_read_run_is_placed_at_its_constants() {
        let dir = tempfile::tempdir().unwrap();
        let reference = pseudo(3000, 29);
        let k = 23;
        let (index, pos) = fixture(&reference, 1000, 2000, k);
        let mut rb = refbases(dir.path(), &reference);
        // Foreign bases that differ from the gene's continuation at `at`, base by base (`anti`),
        // so no k-mer reaches past a piece's end by chance.
        let foreign = |at: usize| anti(&reference[at..at + 60]);
        let walls = |read: &[u8], rb: &mut RefBases| read_walls(read, 0, k, &index, &pos, rb);
        // MIN_RUN_KMERS: 25 gene bases = 3 k-mers place the read; 24 = 2 do not.
        assert_eq!(MIN_RUN_KMERS, 3);
        let three: Vec<u8> = [&reference[1475..1500], &foreign(1500)[..]].concat();
        assert_eq!(walls(&three, &mut rb).forward, Some(true));
        let two: Vec<u8> = [&reference[1476..1500], &foreign(1500)[..]].concat();
        assert_eq!(walls(&two, &mut rb).forward, None);
        // Two diagonals, 50 and 60 gene bases: the 60 is the run, so the wall is its end.
        let unequal: Vec<u8> = [
            &reference[1100..1150],
            &reference[1400..1460],
            &foreign(1460)[..],
        ]
        .concat();
        assert_eq!(walls(&unequal, &mut rb).right_end.map(|o| o.g), Some(1460));
        // Two equal diagonals: the lower reference position wins, so the run is the 1100 piece and
        // the read leaves it at 1150; the reverse complement reads the same wall at its left end.
        let tied: Vec<u8> = [
            &reference[1100..1150],
            &reference[1400..1450],
            &foreign(1450)[..],
        ]
        .concat();
        let w = walls(&tied, &mut rb);
        assert_eq!(w.right_end.map(|o| o.g), Some(1150), "{w:?}");
        let r = walls(&rc(&tied), &mut rb);
        assert_eq!(r.left_end, w.right_end, "{r:?}");
    }

    /// Audit 7 C7-105: the shift-corrected wall at the read level (`read_ends`' `xw - 1 - sh`).
    /// A one-base deletion 20 bases before the wall: past the run's last k-mer (fewer than k gene
    /// bases follow it, so no k-mer on the shifted diagonal joins the run), with enough gene
    /// bases after it for the look-ahead to take the shift. The wall is the gene's true last
    /// base (1-based 1500), at either read end, only because the shift is subtracted; its read
    /// offset is one base earlier than without the deletion. (A deletion further back is
    /// absorbed by the run itself: collinear k-mers within DIAG_SLOP join it.) Eight bases
    /// before the wall the one-reference look-ahead is mostly foreign sequence and the shift is
    /// not taken: the wall stays at the deletion (module doc, step 5; on a junction contig the
    /// two-reference walls correct it).
    #[test]
    fn a_deletion_before_the_wall_is_shift_corrected_at_either_read_end() {
        let dir = tempfile::tempdir().unwrap();
        let reference = pseudo(3000, 23);
        let k = 23;
        let (index, pos) = fixture(&reference, 1000, 2000, k);
        let mut rb = refbases(dir.path(), &reference);
        let read_with_deletion = |at: usize| -> Vec<u8> {
            [
                &reference[1400..at],
                &reference[at + 1..1500],
                &anti(&reference[1500..1550])[..],
            ]
            .concat()
        };
        let want = WallObs {
            contig: 0,
            right: true,
            g: 1500,
        };
        let read = read_with_deletion(1480);
        let w = read_walls(&read, 0, k, &index, &pos, &mut rb);
        assert_eq!(w.right_end, Some(want), "{w:?}");
        assert_eq!(
            w.right_end_x,
            Some(99),
            "the first foreign base, as a read offset"
        );
        let r = read_walls(&rc(&read), 0, k, &index, &pos, &mut rb);
        assert_eq!(r.left_end, Some(want), "{r:?}");
        // The documented one-reference limit: eight bases before the wall, no shift.
        let near = read_walls(&read_with_deletion(1492), 0, k, &index, &pos, &mut rb);
        assert_eq!(near.right_end.map(|o| o.g), Some(1492), "{near:?}");
    }

    /// Microhomology: bases the foreign piece shares with the gene's continuation go to the gene
    /// side, as an aligner puts them; the wall is ambiguous by exactly that many bases.
    #[test]
    fn microhomology_goes_to_the_gene_side() {
        let dir = tempfile::tempdir().unwrap();
        let reference = pseudo(3000, 13);
        let k = 23;
        let (index, pos) = fixture(&reference, 1000, 2000, k);
        let mut rb = refbases(dir.path(), &reference);
        // The foreign piece starts with the 4 bases the gene would have continued with, then
        // disagrees with it.
        let mut foreign = anti(&reference[1500..1550]);
        foreign[..4].copy_from_slice(&reference[1500..1504]);
        let read: Vec<u8> = [&reference[1400..1500], &foreign[..]].concat();
        let w = read_walls(&read, 0, k, &index, &pos, &mut rb);
        assert_eq!(w.right_end.map(|o| o.g), Some(1504));
    }

    /// The foreign side of a breakend junction: the bases before the wall that the placed
    /// foreign locus also spells are microhomology, on either strand; none when the base before
    /// the wall disagrees; nothing measured when the base at the wall is not the boundary base.
    #[test]
    fn the_foreign_locus_spells_the_microhomology_before_the_wall() {
        let dir = tempfile::tempdir().unwrap();
        let reference = pseudo(3000, 17);
        let mut rb = refbases(dir.path(), &reference);
        let gene = pseudo(22, 99);
        let diff = |b: u8, want: u8| if b == want { complement(b) } else { b };
        // Forward: the foreign segment runs right from 1-based 1501 (reference[1500]).
        let mut s: Vec<u8> = [&gene[..], &reference[1500..1522]].concat();
        s[21] = diff(s[21], reference[1499]);
        assert_eq!(
            foreign_spelled_from(&mut rb, "chr1", 1501, true, &s, 22),
            Some(22)
        );
        s[19..22].copy_from_slice(&reference[1497..1500]);
        s[18] = diff(s[18], reference[1496]);
        assert_eq!(
            foreign_spelled_from(&mut rb, "chr1", 1501, true, &s, 22),
            Some(19)
        );
        // Reverse: the foreign segment runs left from 1-based 1500 (reference[1499]), read as
        // its reverse complement; the microhomology continues it past the boundary.
        let fwd_piece: Vec<u8> = anti(&reference[1478..1500]).into_iter().rev().collect();
        let mut r: Vec<u8> = [&gene[..], &fwd_piece[..]].concat();
        let comp_at = |p: usize| complement(reference[p]);
        r[19] = comp_at(1502);
        r[20] = comp_at(1501);
        r[21] = comp_at(1500);
        r[18] = diff(r[18], comp_at(1503));
        assert_eq!(
            foreign_spelled_from(&mut rb, "chr1", 1500, false, &r, 22),
            Some(19)
        );
        // A base at the wall that neither side spells (a variant, or a non-templated base):
        // the foreign locus starts one past it.
        let mut bad = s.clone();
        bad[22] = complement(bad[22]);
        assert_eq!(
            foreign_spelled_from(&mut rb, "chr1", 1501, true, &bad, 22),
            Some(23)
        );
        // A one-base deletion three bases past the wall, the placement's diagonal that of the
        // bases beyond it (the read is missing reference[1502]): the walk from the far end
        // stops at the deletion, so the bases before it count as spelled by neither side —
        // a wider interval, never a narrower one.
        let del: Vec<u8> = [&gene[..], &reference[1499..1502], &reference[1503..1524]].concat();
        let f = foreign_spelled_from(&mut rb, "chr1", 1501, true, &del, 22).unwrap();
        assert!((22..=25).contains(&f), "{f}");
        // A placement on the wrong locus spells nothing of the sequence.
        assert_eq!(
            foreign_spelled_from(&mut rb, "chr1", 2501, true, &s, 22),
            Some(s.len())
        );
        rb.take_error().unwrap();
    }

    /// A sequence with two runs of the gene (60 bases forward, then foreign, then 100 bases
    /// reverse-complemented): the longer run wins on the whole sequence, and restricting the
    /// k-mer starts to the first segment gives that segment's run and its wall at the transition.
    #[test]
    fn restricting_the_starts_picks_the_run_on_that_side() {
        let dir = tempfile::tempdir().unwrap();
        let reference = pseudo(3000, 19);
        let k = 23;
        let (index, pos) = fixture(&reference, 1000, 2000, k);
        let mut rb = refbases(dir.path(), &reference);
        let read: Vec<u8> = [
            &reference[1400..1460],
            &anti(&reference[1460..1510])[..],
            &rc(&reference[1600..1700])[..],
        ]
        .concat();
        let whole = read_ends(&read, 0, k, &index, &pos, &mut rb);
        assert_eq!(
            whole.forward,
            Some(false),
            "the longer run is the inverted one"
        );
        let first = read_ends_within(&read, 0, k, &index, &pos, &mut rb, 0..60);
        assert_eq!(first.forward, Some(true));
        assert_eq!(
            first.right,
            Some(End::Wall(WallObs {
                contig: 0,
                right: true,
                g: 1460
            }))
        );
        assert_eq!(first.left, None);
        assert_eq!(
            read_ends_within(&read, 0, k, &index, &pos, &mut rb, 0..usize::MAX),
            whole
        );
    }

    #[test]
    fn a_read_without_three_collinear_gene_kmers_has_no_run() {
        let dir = tempfile::tempdir().unwrap();
        let reference = pseudo(3000, 15);
        let k = 23;
        let (index, pos) = fixture(&reference, 1000, 2000, k);
        let mut rb = refbases(dir.path(), &reference);
        // 24 gene bases = 2 gene k-mers, then foreign.
        let read: Vec<u8> = [&reference[1400..1424], &pseudo(80, 16)[..]].concat();
        assert_eq!(
            read_walls(&read, 0, k, &index, &pos, &mut rb),
            ReadWalls::default()
        );
    }

    #[test]
    fn a_tail_shorter_than_ten_bases_is_not_a_wall() {
        let dir = tempfile::tempdir().unwrap();
        let reference = pseudo(3000, 17);
        let k = 23;
        let (index, pos) = fixture(&reference, 1000, 2000, k);
        let mut rb = refbases(dir.path(), &reference);
        let read: Vec<u8> = [&reference[1400..1500], &anti(&reference[1500..1509])[..]].concat();
        let w = read_walls(&read, 0, k, &index, &pos, &mut rb);
        assert_eq!(w.forward, Some(true));
        assert_eq!(w.right_end, None);
    }

    /// Audit 7 C7-046: only called bases count toward `WALL_MIN_TAIL`. A tail of `N`s observes
    /// no foreign base, and 6 foreign bases padded by `N`s are 6, not 16: neither is a wall.
    /// Ten called foreign bases with `N`s after them still are.
    #[test]
    fn n_bases_do_not_count_toward_the_wall_tail() {
        let dir = tempfile::tempdir().unwrap();
        let reference = pseudo(3000, 19);
        let k = 23;
        let (index, pos) = fixture(&reference, 1000, 2000, k);
        let mut rb = refbases(dir.path(), &reference);
        let foreign = anti(&reference[1500..1520]);
        let ns = |n: usize| vec![b'N'; n];
        for (tail, wall) in [
            ([&ns(12)[..]].concat(), false),
            ([&foreign[..6], &ns(10)[..]].concat(), false),
            ([&foreign[..10], &ns(10)[..]].concat(), true),
        ] {
            let read: Vec<u8> = [&reference[1440..1500], &tail[..]].concat();
            let w = read_walls(&read, 0, k, &index, &pos, &mut rb);
            assert_eq!(w.forward, Some(true));
            assert_eq!(
                w.right_end.is_some(),
                wall,
                "{}",
                String::from_utf8_lossy(&tail)
            );
        }
    }

    #[test]
    fn the_modal_wall_counts_reads_within_two_bases_and_breaks_ties_low() {
        let o = |g: i64| WallObs {
            contig: 0,
            right: true,
            g,
        };
        let rw = |g: i64| ReadWalls {
            forward: Some(true),
            right_end: Some(o(g)),
            ..ReadWalls::default()
        };
        let name = |_: u16| "chr1".to_string();
        let reads = [
            rw(100),
            rw(101),
            rw(102),
            rw(500),
            rw(501),
            ReadWalls::default(),
        ];
        let refs: Vec<&ReadWalls> = reads.iter().collect();
        let (mode, n) = modal_wall(&refs, &name).unwrap();
        // 100, 101 and 102 each see all three; 500 sees two.
        assert_eq!(n, 3);
        assert_eq!(mode.g, 100, "ties go to the smallest coordinate");
        // A left-side observation at the same coordinate is a different wall.
        let mut left = rw(100);
        left.right_end = None;
        left.left_end = Some(WallObs {
            contig: 0,
            right: false,
            g: 100,
        });
        let reads = [rw(100), left.clone(), left];
        let refs: Vec<&ReadWalls> = reads.iter().collect();
        let (mode, n) = modal_wall(&refs, &name).unwrap();
        assert_eq!((mode.right, n), (false, 2));
        assert!(modal_wall(&[], &name).is_none());
    }

    // Indel readings at a junction's walls (module doc, step 5, "Indel readings").

    const JK: usize = 23;

    /// A two-gene join as [`join_walls`] reads it: gene A spells the contig up to its last anchor
    /// k-mer at `a_last`, on the diagonal `x -> ga[x + da]`; gene B from its first anchor k-mer at
    /// `b_first_kmer`, on `x -> gb[x + db]`. `a_end`: the first contig offset past gene A's piece;
    /// `b_start`: gene B's piece's first.
    #[derive(Clone, Debug)]
    struct Join {
        contig: Vec<u8>,
        ga: Vec<u8>,
        da: i64,
        gb: Vec<u8>,
        db: i64,
        a_last: usize,
        b_first_kmer: usize,
        a_end: usize,
        b_start: usize,
    }

    impl Join {
        fn cut_with(&self, readings: bool) -> Option<JoinCut> {
            let mut expect = |is_a: bool, v: i64| -> u8 {
                let (g, d) = if is_a {
                    (&self.ga, self.da)
                } else {
                    (&self.gb, self.db)
                };
                usize::try_from(v + d)
                    .ok()
                    .and_then(|p| g.get(p).copied())
                    .unwrap_or(b'N')
            };
            let (c, a, b) = (&self.contig, self.a_last, self.b_first_kmer);
            if readings {
                join_walls(c, JK, a, b, &mut expect)
            } else {
                join_walls_trace_only(c, JK, a, b, &mut expect)
            }
        }

        fn cut(&self) -> JoinCut {
            self.cut_with(true).expect("the walk places the join")
        }

        /// The cut from the walks' traces alone: what every wall and region was before the
        /// readings.
        fn trace_only(&self) -> JoinCut {
            self.cut_with(false).expect("the walk places the join")
        }

        /// The same join on the other strand: the contig reverse-complemented, so gene B's
        /// reverse complement is read first.
        fn rc(&self) -> Join {
            let l = self.contig.len();
            Join {
                contig: rc(&self.contig),
                ga: rc(&self.gb),
                da: self.gb.len() as i64 - l as i64 - self.db,
                gb: rc(&self.ga),
                db: self.ga.len() as i64 - l as i64 - self.da,
                a_last: l - JK - self.b_first_kmer,
                b_first_kmer: l - JK - self.a_last,
                a_end: l - self.b_start,
                b_start: l - self.a_end,
            }
        }
    }

    /// What a gene's piece carries near the join. Distances count gene bases between the
    /// variant and the join.
    #[derive(Clone, Debug)]
    enum Edit {
        Clean,
        /// Substitutions `s` bases from the join (the base next to it is 1).
        Snvs(Vec<usize>),
        /// `n` reference bases deleted, `d` gene bases between the deletion and the join.
        Del(usize, usize),
        /// These bases inserted, `g` gene bases between them and the join.
        Ins(Vec<u8>, usize),
        /// `L` bases inserted, `g` gene bases between them and the join, each differing from what
        /// the gene's anchor diagonal and the insertion's diagonal predict there (no chance
        /// match decides the case).
        InsAvoid(usize, usize),
    }

    /// The contig's bases between the pieces.
    #[derive(Clone, Debug)]
    enum Mid {
        Untemplated(Vec<u8>),
        /// Gene A's own bases `skip` past its piece's end, `len` of them: an untemplated
        /// insertion a diagonal shifted by `-skip` explains (or a real `skip`-base deletion).
        GeneAOn(usize, usize),
    }

    /// A base other than `b`.
    fn other(b: u8) -> u8 {
        match b {
            b'A' => b'C',
            b'C' => b'G',
            b'G' => b'T',
            _ => b'A',
        }
    }

    /// The first base, starting the search at `ACGT[j % 4]`, that is none of `avoid`.
    fn avoiding(j: usize, avoid: &[u8]) -> u8 {
        (0..4)
            .map(|i| b"ACGT"[(i + j) % 4])
            .find(|b| !avoid.contains(b))
            .expect("four bases, at most two avoided")
    }

    /// A join of gene A's piece `ga[300..400]` and gene B's `gb[500..600]`, each edited, with
    /// `mid` between them. Each gene's continuation past its piece (gene A after, gene B before)
    /// is made to differ from the contig at every base on the diagonal it would read it, so no
    /// chance microhomology moves a wall. Each anchor is the piece's run end: the last (gene A)
    /// or first (gene B) stretch of 23 or more bases collinear with the reference, as the gene
    /// k-mers' run places it.
    fn join_of(seed: u64, a: Edit, mid: Mid, b: Edit) -> Join {
        let mut ga = pseudo(1200, seed);
        let mut gb = pseudo(1200, seed + 1000);
        // No homopolymer next to any edit: each indel sits exactly where it is put.
        for g in [&mut ga, &mut gb] {
            for p in 280..620 {
                if g[p] == g[p + 1] {
                    g[p + 1] = complement(g[p + 1]);
                }
            }
        }
        let piece = |g: &[u8], lo: usize| -> Vec<(u8, Option<usize>)> {
            (lo..lo + 100).map(|i| (g[i], Some(i))).collect()
        };
        // Gene A's piece, its edit counted back from its end.
        let mut pa = piece(&ga, 300);
        match &a {
            Edit::Clean => {}
            Edit::Snvs(ss) => {
                for &s in ss {
                    let at = 100 - s;
                    pa[at] = (other(pa[at].0), None);
                }
            }
            Edit::Del(n, d) => {
                pa.drain(100 - d - n..100 - d);
            }
            Edit::Ins(bases, g) => {
                let at = 100 - g;
                pa.splice(at..at, bases.iter().map(|&b| (b, None)));
            }
            Edit::InsAvoid(l, g) => {
                let bases: Vec<(u8, Option<usize>)> = (0..*l)
                    .map(|j| (avoiding(j, &[ga[400 - g + j], ga[400 - g + j - l]]), None))
                    .collect();
                let at = 100 - g;
                pa.splice(at..at, bases);
            }
        }
        let mid_bases: Vec<u8> = match &mid {
            Mid::Untemplated(m) => m.clone(),
            Mid::GeneAOn(skip, len) => ga[400 + skip..400 + skip + len].to_vec(),
        };
        let prefix: Vec<u8> = pa.iter().map(|&(b, _)| b).chain(mid_bases).collect();
        // Gene B's upstream differs from the contig before its piece, base for base.
        for (i, &c) in prefix.iter().rev().enumerate().take(500) {
            gb[499 - i] = complement(c);
        }
        let mut pb = piece(&gb, 500);
        match &b {
            Edit::Clean => {}
            Edit::Snvs(ss) => {
                for &s in ss {
                    pb[s - 1] = (other(pb[s - 1].0), None);
                }
            }
            Edit::Del(n, d) => {
                pb.drain(*d..d + n);
            }
            Edit::Ins(bases, g) => {
                pb.splice(*g..*g, bases.iter().map(|&b| (b, None)));
            }
            Edit::InsAvoid(l, g) => {
                let bases: Vec<(u8, Option<usize>)> = (0..*l)
                    .map(|j| (avoiding(j, &[gb[500 + g + j], gb[500 + g + j - l]]), None))
                    .collect();
                pb.splice(*g..*g, bases);
            }
        }
        let (a_end, b_start) = (pa.len(), prefix.len());
        let contig: Vec<u8> = prefix
            .iter()
            .copied()
            .chain(pb.iter().map(|&(b, _)| b))
            .collect();
        // Gene A's continuation differs from the contig past its piece, on the diagonal it
        // continues on (past the templated stretch, when there is one).
        let (from_ref, from_x) = match mid {
            Mid::Untemplated(_) => (400, a_end),
            Mid::GeneAOn(skip, len) => {
                for i in 0..skip {
                    ga[400 + i] = other(contig[a_end + i]);
                }
                (400 + skip + len, b_start)
            }
        };
        for (i, &c) in contig[from_x..].iter().enumerate() {
            if from_ref + i < ga.len() {
                ga[from_ref + i] = complement(c);
            }
        }
        // Each anchor: the run of 23 or more collinear bases nearest the join.
        let runs = |p: &[(u8, Option<usize>)], off: usize| -> Vec<(usize, usize, i64)> {
            let mut out: Vec<(usize, usize, i64)> = Vec::new(); // (start, end, diagonal)
            for (i, &(_, r)) in p.iter().enumerate() {
                let Some(r) = r else { continue };
                let (x, d) = (off + i, r as i64 - (off + i) as i64);
                match out.last_mut() {
                    Some(last) if last.1 == x && last.2 == d => last.1 = x + 1,
                    _ => out.push((x, x + 1, d)),
                }
            }
            out.retain(|&(s, e, _)| e - s >= JK);
            out
        };
        let &(_, ae, da) = runs(&pa, 0).last().expect("gene A's anchor");
        let &(bs, _, db) = runs(&pb, b_start).first().expect("gene B's anchor");
        Join {
            contig,
            ga,
            da,
            gb,
            db,
            a_last: ae - JK,
            b_first_kmer: bs,
            a_end,
            b_start,
        }
    }

    /// The walls equal and every region holding the trace-only one: what no reading may change.
    fn assert_readings_only_widen(j: &Join, ctx: &str) -> (JoinCut, JoinCut) {
        let (on, off) = (j.cut(), j.trace_only());
        assert_eq!(
            (on.a_x, on.sh_a, on.b_first, on.sh_b),
            (off.a_x, off.sh_a, off.b_first, off.sh_b),
            "{ctx}: the walls moved"
        );
        let holds = |r: (usize, usize), t: (usize, usize)| r.0 <= t.0 && t.1 <= r.1;
        assert!(
            holds(on.regions.a_last, off.regions.a_last)
                && holds(on.regions.b_first, off.regions.b_first),
            "{ctx}: a region narrowed: {:?} from {:?}",
            on.regions,
            off.regions
        );
        assert_eq!(off.readings, IndelReadings::default(), "{ctx}");
        let r = on.readings;
        assert!(
            r.ci_a.0 <= 0 && 0 <= r.ci_a.1 && r.ci_b.0 <= 0 && 0 <= r.ci_b.1,
            "{ctx}: an interval without its wall: {r:?}"
        );
        assert_eq!(
            (r.widened_a, r.widened_b),
            (
                on.regions.a_last != off.regions.a_last,
                on.regions.b_first != off.regions.b_first
            ),
            "{ctx}: `widened` says whether the region grew"
        );
        (on, off)
    }

    /// F1-2: a germline insertion of `L` bases in gene B with `g` of B's bases between it and the
    /// junction. B's run starts past the insertion, and B's walk toward the junction meets the
    /// inserted bases first. With the look-ahead ending at the partner, "B on the insertion's
    /// diagonal" explains g - 1 of the L + g - 1 bases at the first inserted base (80% needs
    /// g >= 4L + 1) and g - 1 of L + g - 2 at the second (g >= 4L - 7; the walk tests no third,
    /// being two mismatches below its best), so for L >= 3 with g <= 8, and L = 2 with g = 4, it
    /// refuses the shift and B's wall and region stay past the insertion (`b_first` =
    /// jx + g + L). The reading it refused explains every base past the inserted ones, and with
    /// the inserted bases scoring 0 (neither gene's, under that reading) it claims g bases for one
    /// mismatch: admitted for g >= 4, so B's region reaches the junction and B's interval holds
    /// B's true first base, g bases toward the junction. The walls do not move. The mirror (the
    /// insertion in gene A, g bases before the junction) is the same.
    ///
    /// L = 2 is read today at the second inserted base: with g = 6 the shift is taken there and
    /// does not pay (-2 x 4.32 + 6 x 1.38 = -0.38 nats), so the region already reaches the
    /// junction and only the interval is new; with g = 8 it pays (+2.38) and the wall IS the
    /// junction, and the reading without the shift (B from past the insertion, 2.38 nats below)
    /// goes into the interval: B's reaches g bases back past the insertion, A's the g + L bases
    /// that reading leaves to neither gene.
    ///
    /// The seed is one whose genes put no chance match on another diagonal of these short
    /// windows (a chance shift is the guard's and the untemplated control's business).
    #[test]
    fn an_insertion_before_a_junction_puts_its_reading_in_the_partner_side_region() {
        let grid = [3usize, 4, 5]
            .iter()
            .flat_map(|&l| [4usize, 6, 8].map(|g| (l, g)))
            .chain([(2, 4)]);
        for (l, g) in grid {
            let ctx = format!("B: L={l} g={g}");
            let j = join_of(
                8,
                Edit::Clean,
                Mid::Untemplated(Vec::new()),
                Edit::InsAvoid(l, g),
            );
            let jx = j.b_start;
            let (on, off) = assert_readings_only_widen(&j, &ctx);
            assert_eq!((on.a_x, on.b_first), (jx, jx + g + l), "{ctx}");
            assert_eq!(off.regions.b_first, (jx + g + l - 1, jx + g + l), "{ctx}");
            assert_eq!(on.regions.b_first, (jx, jx + g + l), "{ctx}");
            assert_eq!(on.regions.a_last, off.regions.a_last, "{ctx}");
            assert_eq!(
                on.readings,
                IndelReadings {
                    ci_a: (0, 0),
                    ci_b: (-(g as i64), 0),
                    widened_a: false,
                    widened_b: true,
                },
                "{ctx}"
            );
            let ctx = format!("A: L={l} g={g}");
            let j = join_of(
                8,
                Edit::InsAvoid(l, g),
                Mid::Untemplated(Vec::new()),
                Edit::Clean,
            );
            let (ins, jx) = (j.a_end - g - l, j.a_end);
            let (on, off) = assert_readings_only_widen(&j, &ctx);
            assert_eq!((on.a_x, on.b_first), (ins, jx), "{ctx}");
            assert_eq!(off.regions.a_last, (ins - 1, ins), "{ctx}");
            assert_eq!(on.regions.a_last, (ins - 1, jx - 1), "{ctx}");
            assert_eq!(on.regions.b_first, off.regions.b_first, "{ctx}");
            assert_eq!(
                on.readings,
                IndelReadings {
                    ci_a: (0, g as i64),
                    ci_b: (0, 0),
                    widened_a: true,
                    widened_b: false,
                },
                "{ctx}"
            );
        }
        // L = 2: read at the second inserted base today.
        for g in [6usize, 8] {
            let (gi, li) = (g as i64, 2i64);
            let ctx = format!("B: L=2 g={g}");
            let j = join_of(
                8,
                Edit::Clean,
                Mid::Untemplated(Vec::new()),
                Edit::InsAvoid(2, g),
            );
            let jx = j.b_start;
            let (on, off) = assert_readings_only_widen(&j, &ctx);
            assert_eq!(off.regions.b_first.0, jx, "{ctx}: read today");
            let want = if g == 6 {
                ((jx, jx + g + 2), (0, 0), (-gi, 0))
            } else {
                ((jx, jx), (0, gi + li), (0, gi))
            };
            assert_eq!(
                ((on.a_x, on.b_first), on.readings.ci_a, on.readings.ci_b),
                want,
                "{ctx}"
            );
            assert!(!on.readings.widened_b, "{ctx}");
            let ctx = format!("A: L=2 g={g}");
            let j = join_of(
                8,
                Edit::InsAvoid(2, g),
                Mid::Untemplated(Vec::new()),
                Edit::Clean,
            );
            let (ins, jx) = (j.a_end - g - 2, j.a_end);
            let (on, off) = assert_readings_only_widen(&j, &ctx);
            assert_eq!(off.regions.a_last.1, jx - 1, "{ctx}: read today");
            let want = if g == 6 {
                ((ins, jx), (0, gi), (0, 0))
            } else {
                ((jx, jx), (-gi, 0), (-(gi + li), 0))
            };
            assert_eq!(
                ((on.a_x, on.b_first), on.readings.ci_a, on.readings.ci_b),
                want,
                "{ctx}"
            );
            assert!(!on.readings.widened_a, "{ctx}");
        }
    }

    /// The bound on a reading is the two-reference cut read UNDER that reading. Gene A with a
    /// 3-base insertion 6 bases before the junction (F1-2's mirror), and gene B's reference
    /// spelling one of those 6 bases by chance (on B's run diagonal, 2 bases before the
    /// junction). The trace reads A's 6 bases on the wrong diagonal (mismatches), so its cut A | B
    /// falls before B's chance match, 2 bases short of the junction; the reading reads them as
    /// A's, and its cut is the junction. A's region reaches the junction.
    #[test]
    fn a_partner_chance_match_past_a_refused_insertion_does_not_cut_the_reading_short() {
        let mut j = join_of(
            8,
            Edit::InsAvoid(3, 6),
            Mid::Untemplated(Vec::new()),
            Edit::Clean,
        );
        let (ins, jx) = (j.a_end - 9, j.a_end);
        let at = jx - 2;
        j.gb[(at as i64 + j.db) as usize] = j.contig[at];
        let (on, off) = assert_readings_only_widen(&j, "chance partner base");
        assert_eq!((on.a_x, on.b_first), (ins, jx));
        assert_eq!(off.regions.a_last, (ins - 1, ins));
        assert_eq!(on.regions.a_last, (ins - 1, jx - 1));
        assert_eq!(on.readings.ci_a, (0, 6));
    }

    /// The residual of F1-2. With 3 or fewer gene bases between the insertion and the junction
    /// the reading cannot claim them (one mismatch is outweighed only by four matches after it),
    /// and an insertion longer than `DIAG_SLOP` has no diagonal the walk scores: no reading is
    /// admitted, and every region and interval is the trace-only one. The seed is one with no
    /// chance match on another diagonal of these short windows: an insertion this close to the
    /// junction is, to the walk, an untemplated stretch, where a diagonal explaining four bases
    /// by chance is admitted like any other (about one join in seven across seeds here; the
    /// design's R1, bounded by the run's log line).
    #[test]
    fn an_insertion_with_three_or_fewer_gene_bases_before_the_junction_admits_no_reading() {
        let mut cases: Vec<(usize, usize)> = [3usize, 5, 8]
            .iter()
            .flat_map(|&l| (0..=3).map(move |g| (l, g)))
            .collect();
        cases.push((9, 6));
        for (l, g) in cases {
            for (side, j) in [
                (
                    "B",
                    join_of(
                        104,
                        Edit::Clean,
                        Mid::Untemplated(Vec::new()),
                        Edit::InsAvoid(l, g),
                    ),
                ),
                (
                    "A",
                    join_of(
                        104,
                        Edit::InsAvoid(l, g),
                        Mid::Untemplated(Vec::new()),
                        Edit::Clean,
                    ),
                ),
            ] {
                let ctx = format!("{side}: L={l} g={g}");
                let (on, off) = assert_readings_only_widen(&j, &ctx);
                assert_eq!(on.regions, off.regions, "{ctx}");
                assert_eq!(on.readings, IndelReadings::default(), "{ctx}");
            }
        }
    }

    /// F3-2: `N` untemplated bases at a join that equal gene A's own bases 4 further on. With
    /// the look-ahead ending at the partner, the diagonal shifted by -4 explains every base of
    /// the window, so the walk takes the shift and claims the N bases for gene A (its wall
    /// N + 4 reference bases past the true join: walls as before). The reading without the shift
    /// ends at the true join, and N <= 6 supporting bases leave it within 1/100 of the walk's
    /// (+1.19, +2.56, +3.94 nats): gene A's interval reaches N + 4 bases back, and gene B's, which
    /// that reading leaves N bases short of gene A, reaches N bases into them. At N = 7 the
    /// unshifted reading is 5.32 nats below, outside: no interval.
    #[test]
    fn a_shift_on_six_or_fewer_bases_keeps_the_unshifted_reading_in_the_interval() {
        for n in [4usize, 5, 6, 7] {
            let ctx = format!("N={n}");
            let j = join_of(9, Edit::Clean, Mid::GeneAOn(4, n), Edit::Clean);
            let (on, off) = assert_readings_only_widen(&j, &ctx);
            let jx = j.b_start;
            assert_eq!((on.a_x, on.sh_a, on.b_first), (jx, -4, jx), "{ctx}");
            assert_eq!(on.regions, off.regions, "{ctx}");
            let n = n as i64;
            let want = if n <= 6 {
                IndelReadings {
                    ci_a: (-(n + 4), 0),
                    ci_b: (-n, 0),
                    ..IndelReadings::default()
                }
            } else {
                IndelReadings::default()
            };
            assert_eq!(on.readings, want, "{ctx}");
        }
    }

    /// Control: five random untemplated bases that no diagonal explains. No shift, no reading:
    /// walls, regions and intervals as the trace alone gives them.
    #[test]
    fn a_random_untemplated_insert_is_unchanged() {
        let j = join_of(
            8,
            Edit::Clean,
            Mid::Untemplated(b"CTCGA".to_vec()),
            Edit::Clean,
        );
        let (on, off) = assert_readings_only_widen(&j, "random insert");
        assert_eq!(
            (on.a_x, on.sh_a, on.b_first, on.sh_b),
            (j.a_end, 0, j.b_start, 0)
        );
        assert_eq!(on.regions, off.regions);
        assert_eq!(on.readings, IndelReadings::default());
    }

    /// The three regimes of an indel near a junction wall (audit 7 C7-105), on gene A's side.
    /// - A 1-base deletion with `d - 1` gene bases after it: d <= 4, the walk does not take the
    ///   shift and no reading claims (it needs four net matches): unchanged. d = 5..=7, the walk
    ///   takes it (wall at the junction, as before) and the reading without it, within 1/100,
    ///   ends `d` reference bases back (the deleted base and the d - 1 after it): gene A's
    ///   interval reaches it, and gene B's reaches the d - 1 bases that reading leaves to neither
    ///   gene. d = 8..=22, the unshifted reading is outside: unchanged. d = 30, the run absorbs
    ///   the deletion (a whole k-mer follows it): no branch point, unchanged.
    /// - A 3-base insertion with `g` gene bases between it and the junction: g = 6, the walk
    ///   refuses the shift and the reading is admitted (F1-2's mirror); g = 18, the walk takes it
    ///   (g >= 4L + 1) and reads the junction itself: unchanged; g = 30, absorbed by the run.
    ///   A 4-base insertion with g = 16 is refused by the walk (15 of 19 window bases, under 80%,
    ///   at its first inserted base; at its second the shift is taken but the walk drops three
    ///   mismatches below its best before the gene's bases) and admitted as a reading: gene A's
    ///   region runs from the insertion to the junction, wider than k - 1 (`WallRegions`).
    #[test]
    fn the_three_indel_regimes_at_a_junction() {
        for d in [2usize, 4, 5, 6, 7, 8, 12, 15, 18, 20, 22, 30] {
            let ctx = format!("deletion d={d}");
            let j = join_of(
                8,
                Edit::Del(1, d - 1),
                Mid::Untemplated(Vec::new()),
                Edit::Clean,
            );
            let (on, off) = assert_readings_only_widen(&j, &ctx);
            assert_eq!(on.regions, off.regions, "{ctx}");
            let jx = j.b_start;
            let crossed = d >= 5;
            assert_eq!(on.a_x, if crossed { jx } else { jx - (d - 1) }, "{ctx}");
            let d = d as i64;
            let want = if (5..=7).contains(&d) {
                IndelReadings {
                    ci_a: (-d, 0),
                    ci_b: (-(d - 1), 0),
                    ..IndelReadings::default()
                }
            } else {
                IndelReadings::default()
            };
            assert_eq!(on.readings, want, "{ctx}");
        }
        for (l, g) in [(3usize, 6usize), (3, 18), (3, 30), (4, 16)] {
            let ctx = format!("insertion L={l} g={g}");
            let j = join_of(
                8,
                Edit::InsAvoid(l, g),
                Mid::Untemplated(Vec::new()),
                Edit::Clean,
            );
            let (on, off) = assert_readings_only_widen(&j, &ctx);
            let (ins, jx) = (j.a_end - g - l, j.a_end);
            let refused = (l, g) == (3, 6) || (l, g) == (4, 16);
            assert_eq!(on.a_x, if refused { ins } else { jx }, "{ctx}");
            if refused {
                assert_eq!(on.regions.a_last, (ins - 1, jx - 1), "{ctx}");
                assert_eq!(on.readings.ci_a, (0, g as i64), "{ctx}");
            } else {
                assert_eq!(on.regions, off.regions, "{ctx}");
                assert_eq!(on.readings, IndelReadings::default(), "{ctx}");
            }
        }
    }

    /// The guard: over a seeded grid of joins (clean; a substitution 1..=15 bases out; two-
    /// substitution clusters; deletions of 1..=8 bases 1..=30 out; insertions of 1..=8 bases
    /// 0..=30 out, either gene; untemplated stretches of 1..=12 bases), the readings never move a
    /// wall or a shift, never narrow a region, and every interval holds its wall.
    #[test]
    fn alternative_readings_never_narrow_a_region_or_move_a_wall() {
        let none = || Mid::Untemplated(Vec::new());
        let mut n = 0usize;
        for seed in [101u64, 103, 107] {
            let mut cases: Vec<(String, Edit, Mid, Edit)> =
                vec![("clean".into(), Edit::Clean, none(), Edit::Clean)];
            for s in 1..=15 {
                cases.push((
                    format!("A snv {s}"),
                    Edit::Snvs(vec![s]),
                    none(),
                    Edit::Clean,
                ));
                cases.push((
                    format!("B snv {s}"),
                    Edit::Clean,
                    none(),
                    Edit::Snvs(vec![s]),
                ));
                cases.push((
                    format!("B snvs {s},{}", s + 4),
                    Edit::Clean,
                    none(),
                    Edit::Snvs(vec![s, s + 4]),
                ));
            }
            for len in 1..=8 {
                for d in 1..=30 {
                    cases.push((
                        format!("A del {len}@{d}"),
                        Edit::Del(len, d),
                        none(),
                        Edit::Clean,
                    ));
                    cases.push((
                        format!("B del {len}@{d}"),
                        Edit::Clean,
                        none(),
                        Edit::Del(len, d),
                    ));
                }
                for g in 0..=30 {
                    let bases = pseudo(len, seed * 31 + (len * 37 + g) as u64);
                    cases.push((
                        format!("A ins {len}@{g}"),
                        Edit::Ins(bases.clone(), g),
                        none(),
                        Edit::Clean,
                    ));
                    cases.push((
                        format!("B ins {len}@{g}"),
                        Edit::Clean,
                        none(),
                        Edit::Ins(bases, g),
                    ));
                }
            }
            for len in 1..=12 {
                cases.push((
                    format!("untemplated {len}"),
                    Edit::Clean,
                    Mid::Untemplated(pseudo(len, seed * 7 + len as u64)),
                    Edit::Clean,
                ));
            }
            for (label, a, mid, b) in cases {
                let j = join_of(seed, a, mid, b);
                if j.cut_with(false).is_none() {
                    continue; // no wall to read: no readings either
                }
                assert_readings_only_widen(&j, &format!("seed {seed} {label}"));
                n += 1;
            }
        }
        assert!(n > 2000, "the grid ran: {n}");
    }

    /// A substitution spawns no reading: the current diagonal explains 80% or more of what
    /// follows it (`walk_traced`'s indel test is not entered), so there is no branch point. One
    /// substitution 1..=15 bases from the junction on either side, and a three-substitution
    /// cluster in gene B (at its offsets 5, 8 and 11): regions and intervals as before.
    #[test]
    fn a_substitution_spawns_no_reading() {
        let none = || Mid::Untemplated(Vec::new());
        let mut cases: Vec<(String, Edit, Edit)> = (1..=15)
            .flat_map(|s| {
                [
                    (format!("A snv {s}"), Edit::Snvs(vec![s]), Edit::Clean),
                    (format!("B snv {s}"), Edit::Clean, Edit::Snvs(vec![s])),
                ]
            })
            .collect();
        cases.push(("B 5,8,11".into(), Edit::Clean, Edit::Snvs(vec![6, 9, 12])));
        for (label, a, b) in cases {
            let j = join_of(67, a, none(), b);
            let (on, off) = assert_readings_only_widen(&j, &label);
            assert_eq!(on.regions, off.regions, "{label}");
            assert_eq!(on.readings, IndelReadings::default(), "{label}");
        }
    }

    /// Strand symmetry: the F1-2 and F3-2 joins read on the reverse complement (gene B's reverse
    /// complement first) give the mirrored walls and regions and the same intervals, each on its
    /// gene (a virtual-offset delta on the reverse-complemented gene is the negated one).
    #[test]
    fn readings_are_the_same_on_the_reverse_complement() {
        let joins = [
            (
                "F1-2 B",
                join_of(
                    8,
                    Edit::Clean,
                    Mid::Untemplated(Vec::new()),
                    Edit::InsAvoid(3, 6),
                ),
            ),
            (
                "F1-2 A",
                join_of(
                    8,
                    Edit::InsAvoid(4, 6),
                    Mid::Untemplated(Vec::new()),
                    Edit::Clean,
                ),
            ),
            (
                "F3-2",
                join_of(9, Edit::Clean, Mid::GeneAOn(4, 5), Edit::Clean),
            ),
        ];
        for (label, j) in joins {
            let (f, r) = (j.cut(), j.rc().cut());
            let l = j.contig.len();
            assert_ne!(
                f.readings,
                IndelReadings::default(),
                "{label}: a reading to mirror"
            );
            let m = |(lo, hi): (usize, usize)| (l - 1 - hi, l - 1 - lo);
            let neg = |(lo, hi): (i64, i64)| (-hi, -lo);
            assert_eq!(
                (r.a_x, r.b_first, r.regions.a_last, r.regions.b_first),
                (
                    l - f.b_first,
                    l - f.a_x,
                    m(f.regions.b_first),
                    m(f.regions.a_last)
                ),
                "{label}"
            );
            assert_eq!(
                r.readings,
                IndelReadings {
                    ci_a: neg(f.readings.ci_b),
                    ci_b: neg(f.readings.ci_a),
                    widened_a: f.readings.widened_b,
                    widened_b: f.readings.widened_a,
                },
                "{label}"
            );
        }
    }
}
