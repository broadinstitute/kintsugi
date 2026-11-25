//! `--breakends`: single-gene breakend detection + chaining into bridged fusions.
//!
//! Pass 1's recall unit is the gene PAIR, which is structurally blind to an
//! insertion-bridged fusion: a foreign segment (kilobase-scale, often intergenic)
//! inserted between the partners makes each DNA junction gene::non-gene, so no
//! fragment anywhere carries two genes' k-mers and nothing is ever assembled —
//! regardless of evidence depth. See docs/BREAKEND_CHAINING.md for the full design.
//!
//! This module implements that design's single-gene breakends and their chaining. The stages
//! keep the design's labels (docs/BREAKEND_CHAINING.md, "Pipeline"; docs/GLOSSARY.md, "B1 to
//! B5c") and are listed in the order `run` runs them:
//!
//! - **B1 candidate collection** — one streaming sweep. A read is a candidate when
//!   it carries exactly one gene's k-mers and a genome-novel run (the junction
//!   straddle) sits ADJACENT to the gene block, bounded by gene k-mers on exactly
//!   one side. Mid-read sequencing errors are gene-bounded on both sides and never
//!   qualify; read-end errors qualify but cannot recur with identical novel k-mers
//!   across independent molecules, which is what B2 requires. After the sweep, a novel k-mer
//!   seen in the candidates of more than `CROSS_GENE_KMER_MAX` genes is struck from every
//!   candidate as technical sequence (`cross_gene_technical`).
//! - **B3a wall** — each candidate's gene-side wall is found by sequence, before any
//!   clustering: the gene's collinear index k-mers anchor a change-point walk against the
//!   reference (`kmer_wall`). A cluster's wall is the modal one, and it must be the
//!   consensus of the cluster's molecules (`WALL_MIN_SUPPORT_PER`). (The step comments in `run`
//!   call this step "B3".)
//! - **B2 clustering** — candidates group by shared straddle k-mers (novel k-mers
//!   are manufactured by one junction and exist nowhere else); **B3b** merges groups of one gene
//!   at one wall whose straddles overlap (one junction seen from both sides,
//!   `merge_groups_by_wall`); each cluster reports its wall family with the most molecules counted over
//!   its junction reads (`wall_families`, `reduce_cluster`); that family's count is then widened
//!   to whole fragments (`whole_fragment_counts`, after B4) and compared with the detection floor.
//! - **B4 placement** — the foreign arm is located by sequence too: the cluster's
//!   foreign consensus (B3: the reported family's members piled up from the junction outward,
//!   one vote per molecule, `foreign_consensus`) placed by its genome-unique k-mers
//!   (docs/ALIGNMENT_FREE_BREAKENDS.md). No verdict, coordinate or count here reads a
//!   CIGAR, an SA tag, a mapping position, a mapping quality or a mate field; the report's
//!   read pileups (`evidence_pileups`) display those fields as the aligner wrote them and
//!   feed nothing back.
//! - **B5 chaining** — two placed breakends from different genes whose foreign
//!   boundaries bracket one interval (each pointing into it) within
//!   `--bridge-max-span` become one bridged-fusion claim. No evidence pooling:
//!   each breakend must clear its own floor. **B5c** (experimental, off by default:
//!   `--bridge-min-verified-arm-molecules 0`) may place an arm at the floors that is not eligible
//!   to chain (unplaced, or placed but local, in a panel gene or without a consensus wall) by its
//!   straddle's foreign end in a placed partner's window: the partner's boundary plus and minus
//!   `--bridge-max-span` and `BRACKET_TOLERANCE` together (`place_by_sequence`).
//!
//! Not here (the design has them): breakend contig assembly for calling (the HTML report
//! assembles a display-only contig per bridge arm, `assemble_breakend_arm`, which nothing
//! judges), second-pass recruit credit, and a contig anatomy over a bridge. Every breakend this
//! module writes is disclosed in the breakends TSV (`--fusion-breakends-output`), with an
//! info-level summary, and its member reads carry `BK` in the evidence BAM. Its bridges are
//! calls: a bridge is a calls parquet/TSV row with `bridged` in its `call_classes`, of its own or
//! merged into the pair-path row of the same gene pair, whose `filter` it makes `PASS` (and whose
//! `call_class` it becomes) when the pair path did not pass (`emit.rs`; `pair_filter` keeps the
//! pair path's verdict); four `BR<n>` records in the VCF; and a bridge in the HTML report. (The
//! first slice changed no existing output.)

use std::collections::{BTreeMap, HashMap, HashSet};

use anyhow::{Context, Result};
use rust_htslib::bam::{self, Read};
use tracing::info;

use crate::fusion_index::FusionIndex;
use crate::kmer::{kmer_iter, kmer_iter_stranded};
use crate::reference_kmers::{novel_runs_outside, ReferenceKmers};
use crate::reference_positions::{sampled, Hit, ReferencePositions};

use super::kmer_wall::{self, GeneKmerPositions, ReadWalls, RefBases};
use super::reads::read_sa_tag;

/// A straddle run longer than this is a long novel insertion, not a two-sided
/// junction into reference sequence — collected nowhere, since its foreign side
/// cannot be placed against the reference anyway.
const MAX_STRADDLE_FACTOR: usize = 3;
/// Adjacency slop between the gene block and the straddle run, in k-mer positions:
/// index gaps (edit-distance-filtered or copy-excluded k-mers) can retreat the
/// observed gene block a few positions from the true junction.
const ADJACENCY_SLOP: usize = 25;
/// How far two breakends may bracket a NEGATIVE interval and still be read as one
/// segment. Negative means the two arms face AWAY from each other: each one's foreign
/// sequence runs off in the opposite direction, so there is no segment between them to
/// be the insert. A little of that is real — microhomology at the junction is a handful
/// of bases, and both boundaries are medians with placement jitter of their own, so on a
/// very short insert the two can cross slightly. A lot of it is not: two clipped pieces
/// that both match one stretch of genome, facing outward, are the shape of a ligation
/// chimera, not of a bridge.
///
/// This was 1,000, which is not microhomology by any reading and let outward-facing
/// chimera pairs through as if they bracketed something. A true bridge's span is positive
/// up to junction microhomology and median jitter, while the outward-facing chimera class
/// overlaps by far more than either can explain, so the tolerance belongs in the gap between
/// the two. The value was set from internal measurement (private validation record).
/// Benchmark-guided, not derived (audit 7 C7-017): the planned rule is the largest junction
/// microhomology plus twice the boundary placement's uncertainty (docs/FUSION_FILTER.md,
/// "Benchmark-guided thresholds").
pub(crate) const BRACKET_TOLERANCE: i64 = 50;
/// A novel k-mer that appears in candidates of MORE than this many DIFFERENT genes is
/// technical sequence (adapter read-through, ligation chimera motifs): a junction's
/// manufactured novelty belongs to one locus, while library chemistry is global.
/// Adapter clusters can carry many reads at one recurrent wall in many panel genes
/// at once — a floor or a per-gene cap cannot separate them from junctions, but
/// cross-gene recurrence separates them by construction.
const CROSS_GENE_KMER_MAX: usize = 2;
/// Shortest exact match, in bases, between the foreign end of an unplaced arm's straddle
/// sequence and the reference inside a trusted partner's bracket window, for the arm to be
/// placed by sequence (B5c). The straddle's foreign portion is at most k-1 = 22 bases (the
/// novel run stops where k-mers stop crossing the junction), so this asks for nearly all of
/// it. An 18-mer occurring by chance in a ~50 kb window on either strand is a ~1e-6 event per
/// (arm, partner) test, and the match must additionally be unique in the window and sit in
/// facing, bracketing geometry with the partner.
pub(crate) const PARTNER_SEQ_MIN_MATCH: usize = 18;

/// B3b: two straddle-clusters of one gene, on the same junction side, whose modal k-mer walls
/// lie within this many bases are one breakend when their straddles overlap (see
/// `WALL_MERGE_MIN_OVERLAP`). The wall is a change point on the gene's own reference diagonal,
/// exact up to the ambiguity a microhomology leaves.
pub(super) const WALL_MERGE_MAX_DIST: i64 = 2;
/// B3b: the shortest exact suffix/prefix overlap between two clusters' straddle sequences that
/// says they spell one junction. Straddle-window clustering needs the clusters to SHARE a k-mer,
/// which two views of one junction fail to do when their reads end on opposite sides of it
/// (one carries <= k-2 gene bases, the other <= k-2 foreign bases: no 23-mer in common, though
/// they overlap by up to 2k-4 bases). At low input a real arm can split into two small
/// clusters at the same wall that overlap by most of that, each below the floors that the
/// merged arm clears.
const WALL_MERGE_MIN_OVERLAP: usize = 15;
/// B3b: mismatches the straddle overlap of two clusters at one wall may hold and still spell one
/// junction: one read's expected sequencing error (audit 7 C7-014). An error within a window's
/// reach of the junction changes every straddle k-mer covering it, so its read shares no window
/// with its siblings and B2 leaves it a cluster of its own; at one wall, overlapping its
/// siblings' straddle at every base but that one, it is the same junction. Two errors in one
/// overlap are not one read's error, and two partners at one wall that differ there stay apart.
const WALL_MERGE_MAX_MISMATCH: usize = 1;

/// A foreign boundary this close to the breakend's own gene wall is a local event
/// (an insertion allele, a messy locus), not a fusion breakend arm.
const LOCAL_MAX_DIST: i64 = 2_000;

/// A gene-side wall counts only when at least this percentage of the cluster's
/// fragments have their own wall observation there (within `kmer_wall::MODE_TOL` of the
/// modal wall). A cluster where a few reads leave the gene and the rest carry it straight
/// through is a repeat-family block that happens to carry the straddle k-mers, and those few
/// walls do not define its junction. A true arm's molecules all cross the junction, so most of
/// them have their wall there; a repeat-family block is dominated by reads that carry the gene
/// straight through, and it is those blocks that would fill the per-gene cap and pair into
/// chance bridges.
///
/// **A benchmark-guided value, not yet derived (audit 7 C7-017).** v0.1.28 set 10, between where
/// development cases fell. *Change after v0.1.28 (Mark: C):* 50, the mechanism's floor at the
/// smallest arm a bridge takes. A true junction's molecules nearly all show its wall (it is
/// missed only where a molecule's reads carry too few gene bases, or an error sits at the wall),
/// so with that share near 0.8, 1 walled molecule of 4 is improbable for a true arm and 2 of 4
/// is not. The derived rule, planned for a later version, is per cluster size: reject when the
/// walled molecule count is improbably low for a true junction, `P(Binomial(n, p0) <= walled) <
/// alpha`, with `p0` from the library's read geometry. 50 is that floor at `n` = 4 and below it
/// for larger clusters.
const WALL_MIN_SUPPORT_PER: usize = 50;

/// Alignment-free placement (docs/ALIGNMENT_FREE_BREAKENDS.md): a cluster's foreign consensus
/// places where at least this many of its sampled genome-unique k-mers land on one diagonal...
const PLACE_MIN_KMER_HITS: usize = 3;
/// ...and that diagonal carries at least this share of every hit (per 100). Hits scattered
/// across diagonals are a chimeric assembly or a repeat, not a placement.
const PLACE_MIN_KMER_SHARE_PER: usize = 80;

/// The shortest sequence that can hold PLACE_MIN_KMER_HITS k-mers (`k + PLACE_MIN_KMER_HITS -
/// 1` bases): no placement of anything shorter can be trusted, whatever its k-mers.
pub(crate) fn placement_min_len(k: usize) -> usize {
    k + PLACE_MIN_KMER_HITS - 1
}
/// Hits on one locus are collinear up to small indels; this is the diagonal tolerance.
const DIAG_SLOP: i64 = 8;
/// Member reads piled into a cluster's foreign consensus: a consensus does not get better past
/// a few hundred reads and the deep clusters run to thousands. A deeper cluster gives the
/// consensus the members whose reads reach farthest past the junction (`consensus_members`).
const ASM_MAX_READS: usize = 400;

/// Is this a NUCLEAR primary contig (1..22, X, Y — chr-prefixed or not)? The definition behind
/// the positions sidecar (`build-reference-positions` scans only these contigs, so "genome-unique"
/// there means unique among them), the named-tail certificate's genome (`tail_cert::FastaGenome`)
/// and the trust of a foreign arm's placement here. Exactly: the name, less an optional `chr`, is
/// `X`, `Y`, or parses as an integer 1..=22 (Rust's integer parse, so a leading zero or `+` is
/// accepted: `chr01`). The mitochondrion is NOT one: `chrM`/`MT` are excluded, so the sidecar
/// holds no chrM k-mer, a k-mer present once on the nuclear contigs and again on chrM counts as
/// unique, and the certificate never scans chrM (audit 6 C6-064).
///
/// It is not the recipe's definition, `filter_primary_contigs::is_primary_contig` (which FASTA and annotation the index, the reference k-mer filter and the
/// `fasta_primary_contigs_only` fingerprint field are built over): that one keeps `M`/`MT`. Two
/// definitions, both stated: "nuclear primary contigs" here, "primary contigs (with chrM)" there.
///
/// The mitochondrion and every decoy/alt/unplaced contig are chimera and NUMT magnets:
/// chimeric reads from many genes map short segments onto them, so two unrelated
/// low-support breakends coincidentally "bracket" there — the shape of a false bridge
/// between two minimally supported chimeric arms meeting on chrM or on a recurrent
/// repeat. A foreign arm on such a contig is
/// never a fusion arm, so it is not a trusted placement and cannot chain.
pub(crate) fn is_primary_contig(chrom: &str) -> bool {
    let c = chrom.strip_prefix("chr").unwrap_or(chrom);
    matches!(c.parse::<u8>(), Ok(1..=22)) || c == "X" || c == "Y"
}

pub(crate) struct BreakendParams {
    pub min_fragments: usize,
    pub min_straddle_block: usize,
    pub max_per_gene: usize,
    pub bridge_max_span: i64,
    /// Per-arm molecule floor for CHAINING (distinct from `min_fragments`, the
    /// detection floor). A bridge is a much stronger claim than a lone breakend, and
    /// a chance bridge is two unrelated arms each at the thinnest evidence detection
    /// accepts — so chaining demands more support than mere detection. Each arm needs at least this many
    /// independent molecules to enter a bridge.
    pub bridge_min_arm_molecules: usize,
    /// Per-arm molecule floor for an arm placed BY SEQUENCE against its partner's window
    /// (B5c). Separate from `bridge_min_arm_molecules` because the two placements carry
    /// different weight: a self-placed arm rests on its own foreign consensus, a
    /// sequence-placed arm on an exact, window-unique match of its straddle's foreign end at
    /// the one locus the partner already bracketed.
    pub bridge_min_verified_arm_molecules: usize,
    pub min_kmer_hits: u32,
    pub min_anchor_kmers: u32,
    /// Pass 1's UMI census: whether a read-name tag is the sample barcode (`molecules::UmiCensus`).
    pub umi: super::molecules::UmiCensus,
    /// The run's read policy (`read_policy::ReadPolicy`): which records are calling reads.
    pub policy: crate::read_policy::ReadPolicy,
}

/// A placed foreign boundary within an indexed gene's transcript span plus or minus this many
/// bases is panel overlap: never chained (`panel-overlap`), and not a partner-sequence placement.
/// Checked only with a strand-annotated index.
const PANEL_OVERLAP_PAD: i64 = 1_000;

/// Fragments among `cands`: distinct read names. Both mates of one pair can straddle the
/// junction (overlapping mates), and they are one fragment.
fn distinct_names(cands: &[&Candidate]) -> usize {
    cands
        .iter()
        .map(|c| c.qname.as_slice())
        .collect::<std::collections::HashSet<_>>()
        .len()
}

/// One qualifying read from the B1 sweep.
struct Candidate {
    qname: Vec<u8>,
    gene_idx: u32,
    /// The straddle FOLLOWS the gene block in the read's bases as stored (it is at the read's
    /// right end). A fact about the read, not about the reference: which reference side the
    /// foreign sequence is on comes from `walls.forward` (the gene k-mers' strand).
    gene_left: bool,
    /// Straddle-run canonical k-mer hashes, in read order.
    novel: Vec<u64>,
    /// The straddle run — the genotypable junction signature — as spelled on the gene's
    /// forward reference strand when the read has a gene run (`walls.forward`), as stored
    /// otherwise. Set by `orient_straddle` once the walls are known.
    straddle_seq: String,
    /// Whether, in `straddle_seq` as written, the gene side is on the left.
    straddle_gene_left: bool,
    /// Offset in the read, as stored, of the straddle run's first base.
    straddle_off: usize,
    /// The read's gene run and wall observations (`kmer_wall::read_walls`), filled in once the
    /// candidates' gene k-mer positions are loaded.
    walls: ReadWalls,
    /// The read's bases as stored — what the cluster's foreign consensus is built from.
    seq: Vec<u8>,
    /// Start index of the read's last gene k-mer (`gene_left`) or first gene k-mer
    /// (`!gene_left`), in stored orientation: where the gene block meets the junction.
    gene_edge: usize,
    /// The record's molecule tag (`molecules::record_umi`: `RX`, else a sequenced UMI in the
    /// name's last colon field; empty when it carries none). Never parsed from a consensus
    /// caller's name, which embeds the aligner's coordinates.
    umi: String,
    /// `umi` came from the read name (the record has no `RX`): subject to the barcode guard.
    umi_from_name: bool,
    /// Index of the read's first base past its gene block, with the read turned gene-left:
    /// where it sits relative to the junction, from its own bases (`molecules::JunctionRead::j`).
    junction_j: usize,
}

impl Candidate {
    /// Index of the read's first foreign base with the read turned gene-left: where its own
    /// bases stop spelling the gene (its k-mer wall, `ReadWalls::right_end_x` / `left_end_x`).
    /// Without a wall, the base past the last indexed gene k-mer, which an index gap or a
    /// germline variant near the junction moves short of it.
    fn junction_index(&self, k: usize) -> usize {
        let l = self.seq.len();
        if self.gene_left {
            self.walls.right_end_x.unwrap_or(self.gene_edge + k)
        } else {
            self.walls
                .left_end_x
                .map(|x| l - 1 - x)
                .unwrap_or(l - self.gene_edge)
        }
    }

    /// The read's own gene wall inside its straddle, with the straddle turned gene-left (the
    /// orientation the foreign consensus is built in): the offset of the straddle's first base
    /// past the wall. `None` without a wall on the straddle's side, or one outside the straddle.
    fn straddle_wall(&self) -> Option<usize> {
        let len = self.straddle_seq.len();
        let w = if self.gene_left {
            self.walls.right_end_x?.checked_sub(self.straddle_off)?
        } else {
            // Stored with the straddle first: its first gene base is the one past the foreign
            // base next to the gene, and turning it gene-left reflects that boundary.
            len.checked_sub((self.walls.left_end_x? + 1).checked_sub(self.straddle_off)?)?
        };
        (w > 0 && w < len).then_some(w)
    }

    /// The reference side the foreign sequence is on, from the gene run's strand and the read end
    /// the straddle sits at: `Some(true)` = it follows the gene on the reference. `None` without a
    /// gene run.
    fn junction_right(&self) -> Option<bool> {
        self.walls.forward.map(|f| f == self.gene_left)
    }

    /// Re-spell the straddle on the gene's forward reference strand, so the breakend's signature
    /// does not depend on the orientation the BAM stored the read in.
    fn orient_straddle(&mut self) {
        if self.walls.forward == Some(false) {
            self.straddle_seq =
                String::from_utf8(super::reads::revcomp(self.straddle_seq.as_bytes()))
                    .expect("revcomp of ASCII is ASCII");
            self.straddle_gene_left = !self.gene_left;
        } else {
            self.straddle_gene_left = self.gene_left;
        }
    }
}

/// The k-mer route's verdict on one cluster: the modal diagonal of its foreign consensus's
/// sampled genome-unique k-mers, reduced to the same geometry SA placement produces.
#[derive(Clone, PartialEq, Eq, Debug)]
pub(crate) struct KmerPlace {
    /// The placement. Its boundary is the first base past the gene wall that the placed locus's
    /// reference spells (`refine_boundary`); when that could not be measured, the junction-side
    /// base of the first placed k-mer (k-mer-anchored, `untemplated_len` None). Never
    /// extrapolated along the diagonal to the consensus's first base (C6-007).
    pub place: ForeignPlace,
    /// Consensus offset of the first placed k-mer (the smallest offset on the modal diagonal).
    pub anchor: usize,
    /// Consensus bases between the gene wall and `place.boundary` that the placed locus does not
    /// spell — the named breakends' `untemplated_len`, measured the same way. `None` when the
    /// boundary is k-mer-anchored.
    pub untemplated_len: Option<usize>,
    /// Those bases themselves (`untemplated_len` of them), read from the gene wall outward as
    /// the consensus is; empty when there are none or the boundary is k-mer-anchored. The VCF
    /// writes them into both of the arm's records' `ALT` (C6-009, the same rule as a junction's).
    pub untemplated: Vec<u8>,
    /// Bases past `place.boundary`, along the segment, that the break may also lie at (audit 8
    /// G1-1): consensus positions next to the first spelled base where no base had a strict
    /// majority of molecules and the reference's base was not among the most-voted ones. Those
    /// bases are given to the segment (an `N` is no observation, never written as untemplated),
    /// and the VCF's `CIPOS` on the arm's foreign record says the break may lie this many bases
    /// further. 0 otherwise.
    pub boundary_uncertain: usize,
    /// The modal diagonal's image of the consensus's first base (1-based): where the placement
    /// put the boundary before C6-007. An anchor for walks along the diagonal
    /// (`kmer_wall::foreign_spelled_from`, which starts from the far end and so does not depend
    /// on it being exact), never reported as a coordinate.
    pub diagonal_origin: i64,
    /// Sampled unique k-mers on the modal diagonal / in the consensus at all.
    pub n_hits: usize,
    pub n_total: usize,
    /// Bases of foreign consensus past the junction.
    pub foreign_len: usize,
    /// Members that joined the consensus pileup (shared >= CONSENSUS_MIN_SHARED straddle
    /// k-mers with the representative) over the members considered: a placement must describe
    /// the CLUSTER. A junction's members all share its straddle; a novelty family welded from
    /// many junctions piles up only the representative's own kin.
    pub n_aligned: usize,
    pub n_members: usize,
    /// Clears PLACE_MIN_KMER_HITS and PLACE_MIN_KMER_SHARE_PER.
    pub trusted: bool,
}

/// A foreign-arm placement: the junction-adjacent foreign base and the direction the foreign
/// segment runs from it.
#[derive(Clone, PartialEq, Eq, Debug)]
pub(crate) struct ForeignPlace {
    pub(crate) chrom: String,
    /// 1-based reference position of the junction-adjacent foreign base.
    pub(crate) boundary: i64,
    /// The foreign segment occupies coordinates >= boundary (true) or <= boundary.
    pub(crate) extends_right: bool,
}

/// B1's straddle: of the read's novel runs, the one adjacent to its gene block (outside it, within
/// `ADJACENCY_SLOP` k-mer positions of the block's edge, bounded by gene k-mers on exactly one
/// side), with `gene_left` = the run follows the block in the read as stored. Among qualifying
/// runs the longest wins; ties go to the smaller gap to the block (the straddle is the run next to
/// the gene), then to the smaller canonical sequence (the lesser of the run and its reverse
/// complement). Every criterion is the same for a read and its reverse complement, so the choice
/// does not depend on the orientation the record was stored in. Taking the first run in stored
/// order on a tie did: a read with two equal runs on one side kept the far one as stored and the
/// near one reverse-complemented.
fn choose_straddle(
    runs: &[crate::reference_kmers::NovelRun],
    g_min: usize,
    g_max: usize,
    min_block: usize,
    k: usize,
) -> Option<(bool, &crate::reference_kmers::NovelRun)> {
    let canonical = |s: &str| -> Vec<u8> {
        let f = s.as_bytes().to_vec();
        let r = super::reads::revcomp(&f);
        f.min(r)
    };
    let mut best: Option<(bool, &crate::reference_kmers::NovelRun, usize, Vec<u8>)> = None;
    for run in runs {
        if run.n_kmers < min_block || run.n_kmers > MAX_STRADDLE_FACTOR * k {
            continue;
        }
        let (gene_left, gap) = if run.offset > g_max && run.offset <= g_max + 1 + ADJACENCY_SLOP {
            (true, run.offset - (g_max + 1))
        } else if run.offset + run.n_kmers <= g_min
            && run.offset + run.n_kmers + ADJACENCY_SLOP >= g_min
        {
            (false, g_min - (run.offset + run.n_kmers))
        } else {
            continue;
        };
        let better = match &best {
            None => true,
            Some((_, b, bgap, bcanon)) => {
                (run.n_kmers, std::cmp::Reverse(gap)) > (b.n_kmers, std::cmp::Reverse(*bgap))
                    || (run.n_kmers == b.n_kmers && gap == *bgap && canonical(&run.seq) < *bcanon)
            }
        };
        if better {
            best = Some((gene_left, run, gap, canonical(&run.seq)));
        }
    }
    best.map(|(gl, run, _, _)| (gl, run))
}

/// One clustered breakend, ready for the TSV and for chaining.
#[derive(Clone)]
pub(crate) struct Breakend {
    pub gene_idx: u32,
    /// The reference side the foreign sequence is on: `Some(true)` = it follows the gene wall
    /// (the TSV's `junction_side=right`). The modal wall's side; without a wall, the majority of
    /// the members' gene-run sides; `None` when no member has a gene run.
    pub junction_right: Option<bool>,
    /// Fragments (distinct read names) among the wall family's candidate reads; both mates of
    /// one pair are one fragment (change after v0.1.29: each straddling record counted).
    pub n_fragments: usize,
    /// Fragments (distinct read names) in the whole straddle cluster the breakend's wall family was chosen from.
    /// `n_fragments` for a one-family cluster. The wall-share guard reads the cluster's molecules
    /// (`n_cluster_molecules`).
    pub n_cluster_fragments: usize,
    /// Independent molecules (`molecules::whole_fragment_molecules`: tags and junction-relative
    /// whole-fragment footprints, never the read name) — what every floor and the per-gene cap
    /// read. `reduce_cluster` sets the junction reads' count; `run` replaces it (RPT-5).
    pub n_molecules: usize,
    pub max_straddle: usize,
    /// The modal k-mer wall of the members — the gene-side breakpoint — as
    /// (contig, `gene_wall_pos`).
    pub wall: Option<(String, i64)>,
    /// Members with a wall observation within `kmer_wall::MODE_TOL` of `wall`.
    pub n_walled: usize,
    /// Independent molecules among the members walled at `wall` (`molecules::independent_molecules`):
    /// the wall-share guard's numerator (audit 8 G1-3).
    pub n_wall_molecules: usize,
    /// Independent molecules in the whole straddle cluster the wall family was chosen from: the
    /// wall-share guard's denominator (audit 8 G1-3). `n_molecules` for a one-family cluster
    /// until `run` sets it.
    pub n_cluster_molecules: usize,
    /// Foreign placement, from the cluster's foreign consensus (or B5c in chaining).
    pub place: Option<ForeignPlace>,
    /// `place` was set by matching this cluster's straddle sequence against the reference
    /// inside a trusted partner's bracket window (B5c); the match length is what
    /// `placement()` stands on.
    pub placed_by_sequence: bool,
    /// Another indexed gene whose transcript span contains the foreign boundary:
    /// the direct-pair machinery owns that claim; this breakend never chains.
    pub panel_overlap: Option<String>,
    /// Foreign boundary within LOCAL_MAX_DIST of the breakend's own wall: a local
    /// event, never chained, never counted toward the flood cap.
    pub local: bool,
    /// Representative straddle sequence (longest candidate run), for genotyping, spelled on the
    /// gene's forward reference strand when the representative has a gene run.
    pub straddle_seq: String,
    /// Whether, in `straddle_seq` as written, the gene side is on the left (B5c needs to know
    /// which end is foreign).
    pub straddle_gene_left: bool,
    /// The representative straddle's junction, both in the straddle turned gene-left: the
    /// offset of its first base past the gene's own wall (the representative read's k-mer
    /// wall), and the offset from which the placed foreign locus spells it (microhomology
    /// moves this before the wall). Either `None` when not measured. Emitted as
    /// `straddle_junction` ([`Breakend::straddle_junction`]) for `kintsugi genotype`; nothing
    /// in calling reads them.
    pub straddle_wall: Option<usize>,
    pub foreign_from: Option<usize>,
    /// The same for the arm consensus (`arm`, gene-left): the offset from which the placed
    /// foreign locus spells it. With the arm's own wall it is `arm_junction`, the junction
    /// measured on the consensus itself (audit 7 C7-029), which `kintsugi genotype` cuts a
    /// bridged arm's signature from.
    pub arm_foreign_from: Option<usize>,
    /// Which rule chose `straddle_seq` ([`signature_straddle`]): `confirmed` (every novel k-mer
    /// carried by enough of the cluster's molecules), `unconfirmed` (no member qualified: the
    /// longest straddle, kept so genotype has something to scan, but no molecule majority vouches
    /// for it), or `none` (no straddle). Emitted as `straddle_source` (audit 7 C7-029).
    pub straddle_source: &'static str,
    /// Alignment-free placement of the cluster's foreign consensus, when a consensus assembled
    /// (docs/ALIGNMENT_FREE_BREAKENDS.md). Always disclosed; `place` when trusted.
    pub kmer: Option<KmerPlace>,
    /// The arm's consensus sequence (`arm_consensus`): emit-only, read by nothing in calling.
    /// Built for written (above-floor) breakends with a gene wall.
    pub arm: Option<ArmConsensus>,
    /// Member fragment names — the reads this breakend was clustered from. Populated
    /// only when the evidence BAM is requested, so a re-run reads them back as its
    /// input; empty otherwise.
    pub members: Vec<Vec<u8>>,
}

impl Breakend {
    /// The bases of `straddle_seq`, as written (0-based, inclusive), that a k-mer window must
    /// cover to cross the junction: one the foreign locus does not spell and one the gene does
    /// not spell (`contig_geometry::crossing_interval`), so with microhomology the window spans
    /// the shared bases. `None` unless both the gene wall and the foreign side were measured.
    /// `straddle_seq` turned gene-left (the orientation `straddle_wall` counts in).
    fn straddle_gene_left_bases(&self) -> Vec<u8> {
        if self.straddle_gene_left {
            self.straddle_seq.as_bytes().to_vec()
        } else {
            super::reads::revcomp(self.straddle_seq.as_bytes())
        }
    }

    pub(crate) fn straddle_junction(&self) -> Option<(usize, usize)> {
        let (lo, hi) = self.straddle_junction_gene_left()?;
        let len = self.straddle_seq.len();
        Some(if self.straddle_gene_left {
            (lo, hi)
        } else {
            (len - 1 - hi, len - 1 - lo)
        })
    }

    /// Bases between the gene wall and `place`'s boundary that the placed locus does not spell
    /// (`refine_boundary`), when the k-mer route placed this arm and measured them. `None` when
    /// the arm is unplaced, placed by sequence in its partner's window (B5c), or k-mer-anchored.
    pub(crate) fn untemplated_len(&self) -> Option<usize> {
        match self.placement() {
            "kmer" => self.kmer.as_ref()?.untemplated_len,
            _ => None,
        }
    }

    /// The bases [`Breakend::untemplated_len`] counts, read from the gene wall outward (C6-009);
    /// empty whenever it is `None` or 0.
    pub(crate) fn untemplated_bases(&self) -> &[u8] {
        match (self.placement(), self.kmer.as_ref()) {
            ("kmer", Some(kp)) => &kp.untemplated,
            _ => &[],
        }
    }

    /// [`Breakend::straddle_junction`] in the straddle turned gene-left.
    fn straddle_junction_gene_left(&self) -> Option<(usize, usize)> {
        let (w, f) = (self.straddle_wall?, self.foreign_from?);
        // Gene-left: the gene spells [0, w), the foreign locus [f, len).
        let (lo, hi) = super::contig_geometry::crossing_interval(f.checked_sub(1)?, w);
        (hi < self.straddle_seq.len()).then_some((lo, hi))
    }

    /// The breakends TSV's arm columns: `arm_seq`, `arm_wall`, `arm_junction`, `arm_voting_umis`
    /// (docs/OUTPUTS.md), all `None` without an arm consensus.
    ///
    /// `arm_seq` is spelled on the gene's forward reference strand, like `straddle_seq`: as
    /// built (gene on the left) when the junction is right of the gene wall, reverse-complemented
    /// when it is left of it. `arm_wall` is the 0-based offset, as written, of the gene base at
    /// `gene_wall_pos`. `arm_junction` is the junction measured on `arm_seq` itself: the arm's
    /// wall and where the placed foreign locus starts spelling the consensus
    /// (`arm_foreign_from`), as `straddle_junction` is on the straddle (`crossing_interval`).
    /// *Change after v0.1.28 (audit 7 C7-029):* it was `straddle_junction` carried into the arm,
    /// defined only when the representative read's straddle occurred in the arm exactly, so a
    /// straddle carrying that read's error, the case a consensus exists for, left it `NA`.
    pub(crate) fn arm_columns(&self) -> Option<(String, usize, Option<(usize, usize)>, usize)> {
        let arm = self.arm.as_ref()?;
        let right = self.junction_right?;
        let len = arm.seq.len();
        let junction = self.arm_foreign_from.and_then(|f| {
            let (lo, hi) = super::contig_geometry::crossing_interval(f.checked_sub(1)?, arm.wall);
            (hi < len).then_some((lo, hi))
        });
        let seq = if right {
            arm.seq.clone()
        } else {
            super::reads::revcomp(&arm.seq)
        };
        let (wall, junction) = if right {
            (arm.wall - 1, junction)
        } else {
            (
                len - arm.wall,
                junction.map(|(lo, hi)| (len - 1 - hi, len - 1 - lo)),
            )
        };
        Some((
            String::from_utf8_lossy(&seq).into_owned(),
            wall,
            junction,
            arm.molecules,
        ))
    }

    /// How `place` was decided: `kmer` (the cluster's own foreign consensus), `partner-seq`
    /// (straddle sequence matched in a partner's window, B5c), or `NA` when unplaced.
    pub(crate) fn placement(&self) -> &'static str {
        match (&self.place, self.placed_by_sequence) {
            (None, _) => "NA",
            (Some(_), true) => "partner-seq",
            (Some(_), false) => "kmer",
        }
    }

    pub(crate) fn passes(&self, min_fragments: usize) -> bool {
        self.n_molecules >= min_fragments
    }

    /// The wall is the cluster's consensus junction, not a minority report: it exists and at
    /// least `WALL_MIN_SUPPORT_PER` percent of the CLUSTER's molecules have their wall there
    /// (`n_cluster_molecules`, not the reported family's own). Molecules, as the family choice
    /// counts them (F5-1): counted by reads, PCR copies of one molecule at another wall voided a
    /// family most molecules support (audit 8 G1-3).
    pub(crate) fn wall_is_consensus(&self) -> bool {
        self.wall.is_some()
            && self.n_wall_molecules * 100 >= self.n_cluster_molecules * WALL_MIN_SUPPORT_PER
    }

    /// This breakend's verdict, given the run's floor and the chaining cap. The one
    /// place the verdict is decided — the TSV, the report and the evidence-BAM
    /// membership all read it here so they cannot disagree.
    pub(crate) fn verdict(&self, min_fragments: usize, capped: bool) -> &'static str {
        if !self.passes(min_fragments) {
            "lowfrag"
        } else if self.panel_overlap.is_some() {
            "panel-overlap"
        } else if self.local {
            "local"
        } else if self.place.is_none() {
            "unplaced"
        } else if !self.wall_is_consensus() {
            "unwalled"
        } else if capped {
            "gene-capped"
        } else {
            "PASS"
        }
    }
}

/// A chained pair of breakends: one bridged-fusion claim.
pub(crate) struct Bridge {
    pub a: usize,
    pub b: usize,
    pub chrom: String,
    /// The lower and higher of the two arms' foreign boundaries (1-based): the interval the
    /// bridge marks on `chrom`, as the outputs print it. For an inward bridge these are the
    /// segment's first and last bases; when the arms abut or cross, `start` is the
    /// left-extending arm's boundary and `end` the right-extending one's.
    pub start: i64,
    pub end: i64,
    /// The bracketed segment's length, signed (`Bracket::span`). Every output reports this one
    /// value.
    pub span: i64,
}

impl Bridge {
    /// The two arms in CANONICAL order — ascending gene index, the same convention
    /// `fusion_pair_label` uses for gene pairs.
    ///
    /// Without this the label followed whichever arm happened to rank stronger, so
    /// the same event surfaced as `PAX3::FOXO1` in one sample and `FOXO1::PAX3` in
    /// the next. Every consumer then has to normalise, and a benchmark scorer that
    /// forgets to silently scores the call as a miss. One ordering, decided here.
    pub(crate) fn arms(&self, breakends: &[Breakend]) -> (usize, usize) {
        if breakends[self.a].gene_idx <= breakends[self.b].gene_idx {
            (self.a, self.b)
        } else {
            (self.b, self.a)
        }
    }
}

/// A placement route (`Breakend::placement`) by the name the bridged disclosure uses.
pub(crate) fn placement_route_name(route: &str) -> &'static str {
    match route {
        "kmer" => "k-mer route",
        "partner-seq" => "sequence route",
        _ => "not placed",
    }
}

/// What a placement route's tail position rests on, and how far its uniqueness was checked.
/// The k-mer route places a tail by k-mers that each occur once in the reference, so its
/// placement is unique genome-wide; the sequence route (B5c) looks only inside the window the
/// partner arm's placement brackets, so its placement is unique there and was never checked
/// against the rest of the genome.
pub(crate) fn placement_basis(route: &str) -> &'static str {
    match route {
        "kmer" => "unique by genome positions (k-mer route)",
        "partner-seq" => {
            "unique within the partner's bracket window, not checked genome-wide (sequence route)"
        }
        _ => "not placed",
    }
}

/// A bridged call's evidence and inference, in the words the report shows: `(observed,
/// inferred)`. Observed is what each arm's own reads establish: its gene, independent molecules,
/// gene-side junction (the consensus wall), where its foreign tail places and which way it runs,
/// and the route that placed it. Inferred is what the call adds from the reference: one
/// derivative joining the two placements, carrying the reference between them when the arms
/// face inward (`span` bases, `Bridge::span`). No read spans that segment (each read crosses one
/// junction), nothing links the two arms' molecules, chaining computes no 5'/3' order, and a
/// sequence-placed tail was unique only inside the partner's bracket window
/// (docs/BREAKEND_CHAINING.md, B5). `arms` are the bridge's arms in canonical order
/// (`Bridge::arms`), as (breakend id, gene name, breakend).
pub(crate) fn bridge_disclosure(
    br: &Bridge,
    arms: [(&str, &str, &Breakend); 2],
) -> (String, String) {
    let observed: Vec<String> = arms
        .iter()
        .enumerate()
        .map(|(n, (id, gene, be))| {
            let junction = match &be.wall {
                Some((c, p)) => format!("junction at {c}:{p}"),
                None => "junction position not determined (no consensus gene wall)".to_string(),
            };
            let tail = match &be.place {
                Some(p) => format!(
                    "tail placed at {}:{} extending {}",
                    p.chrom,
                    p.boundary,
                    if p.extends_right { "right" } else { "left" }
                ),
                None => "tail not placed".to_string(),
            };
            format!(
                "arm {} ({id}) — {gene}, {} independent molecule{}, {junction}, {tail} ({})",
                n + 1,
                be.n_molecules,
                if be.n_molecules == 1 { "" } else { "s" },
                placement_route_name(be.placement())
            )
        })
        .collect();
    let (ra, rb) = (arms[0].2.placement(), arms[1].2.placement());
    let basis = if ra == rb {
        format!("tail placement {} on both arms", placement_basis(ra))
    } else {
        format!(
            "tail placement: arm 1 {}, arm 2 {}",
            placement_basis(ra),
            placement_basis(rb)
        )
    };
    // The span is signed (`Bracket::span`): the segment's bases when the arms face inward, 0 when
    // they abut, negative when their boundaries cross. Only a positive span is a segment.
    let between = if br.span > 0 {
        format!(
            "carrying {}:{}–{} ({} bp of reference) between the two placements. No read spans \
             the segment",
            br.chrom, br.start, br.end, br.span
        )
    } else {
        format!(
            "joining the two placements at {}:{}–{} directly (bridge span {}: the arms abut or \
             cross, so no reference segment lies between them). No read spans both junctions",
            br.chrom, br.start, br.end, br.span
        )
    };
    (
        format!("Observed: {}.", observed.join("; ")),
        format!(
            "Inferred: one derivative {between}; the two arms were not observed on one molecule; \
             5'/3' order not determined by the bridged route; {basis}."
        ),
    )
}

/// Everything `run` produces, for the caller's log, the HTML report, and the
/// evidence-BAM membership. `capped` names the breakends the per-gene cap ranked
/// out of chaining, so `Breakend::verdict` can be evaluated by any consumer.
pub(crate) struct BreakendReport {
    pub breakends: Vec<Breakend>,
    pub bridges: Vec<Bridge>,
    pub capped: HashSet<usize>,
    /// breakend index → bridge ordinal, for the ones that chained.
    pub bridge_of: HashMap<usize, usize>,
    pub min_fragments: usize,
    /// `--bridge-max-span` as resolved: the widest interval between two placements chaining
    /// accepted. The VCF header's statement of what a bridged record asserts quotes it.
    pub bridge_max_span: i64,
    /// Straddle-clusters at one gene wall merged only because their straddles' overlap was
    /// allowed one mismatch (one read's sequencing error, audit 7 C7-014): qc.json's
    /// `n_breakend_error_merges`.
    pub n_error_merged: usize,
}

impl BreakendReport {
    /// PASS breakends (the ones written and eligible to chain).
    pub(crate) fn n_pass(&self) -> usize {
        (0..self.breakends.len())
            .filter(|&i| {
                self.breakends[i].verdict(self.min_fragments, self.capped.contains(&i)) == "PASS"
            })
            .count()
    }
    /// Breakends worth surfacing: everything above the floor (PASS plus the
    /// disqualified-but-disclosed). Sub-floor clusters are counted, never listed.
    pub(crate) fn written(&self) -> impl Iterator<Item = (usize, &Breakend)> {
        self.breakends
            .iter()
            .enumerate()
            .filter(|(_, be)| be.passes(self.min_fragments))
    }
}

/// B5c: place an arm from its straddle sequence against a partner's reference window.
///
/// `gene_left` says which end of the straddle is foreign: the straddle is the novel run as
/// spelled in the read, `[gene][foreign]` when the gene block is on the left, `[foreign][gene]`
/// otherwise. The foreign end's first `PARTNER_SEQ_MIN_MATCH` bases (the core) must occur
/// EXACTLY once in the window across both strands; that fixes the strand and the locus. The
/// match is then extended base by base toward the gene side while the reference agrees, to at
/// most `max_len` bases (k-1: the longest foreign stretch a novel run can carry, so a gene-side
/// base that happens to agree with the reference flank cannot stretch the match past the
/// insert's edge) and never the whole straddle — if all of it is reference sequence at the
/// partner's locus, there is no junction with the gene here.
///
/// The hit fixes the placement: the foreign piece's junction-adjacent base is its first base
/// when it follows the gene, its last when it precedes it, and the strand says whether the
/// segment runs up or down the reference from that base. Returns the placement and the match
/// length. `window` is the uppercase reference from 1-based `win_start`.
fn place_by_sequence(
    straddle: &str,
    gene_left: bool,
    chrom: &str,
    win_start: i64,
    window: &[u8],
    max_len: usize,
) -> Option<(ForeignPlace, usize)> {
    let s = straddle.as_bytes();
    let min = PARTNER_SEQ_MIN_MATCH;
    if s.len() <= min || max_len < min {
        return None;
    }
    let revcomp = |q: &[u8]| -> Vec<u8> {
        q.iter()
            .rev()
            .map(|b| match b {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                b'T' => b'A',
                other => *other,
            })
            .collect()
    };
    let occurrences = |q: &[u8]| -> Vec<usize> {
        if q.is_empty() || window.len() < q.len() {
            return Vec::new();
        }
        window
            .windows(q.len())
            .enumerate()
            .filter(|(_, w)| *w == q)
            .map(|(o, _)| o)
            .collect()
    };
    // The whole straddle occurring at the partner's locus means the "junction" reads are
    // reference sequence there: no junction with the gene, nothing to place.
    if !occurrences(s).is_empty() || !occurrences(&revcomp(s)).is_empty() {
        return None;
    }
    // The foreign end, at length `len`, as spelled in the straddle.
    let piece = |len: usize| -> &[u8] {
        if gene_left {
            &s[s.len() - len..]
        } else {
            &s[..len]
        }
    };
    let core = piece(min);
    let fwd = occurrences(core);
    let rc = occurrences(&revcomp(core));
    let (reverse, o_core) = match (fwd.len(), rc.len()) {
        (1, 0) => (false, fwd[0]),
        (0, 1) => (true, rc[0]),
        _ => return None, // absent, or repeated inside the window: not a placement
    };
    // Extend toward the gene side while the reference agrees. Where the longer piece sits in
    // the window follows from which end of the straddle grows and which strand matched: the
    // added bases are at the piece's gene-side end, which is the window's LOW side for a
    // forward-strand suffix or a reverse-strand prefix, and its HIGH side otherwise.
    let grows_low = gene_left != reverse;
    let mut len = min;
    let mut o = o_core;
    let cap = max_len.min(s.len() - 1);
    while len < cap {
        let next = len + 1;
        let start = if grows_low {
            match o.checked_sub(1) {
                Some(v) => v,
                None => break,
            }
        } else {
            o
        };
        if start + next > window.len() {
            break;
        }
        let want = if reverse {
            revcomp(piece(next))
        } else {
            piece(next).to_vec()
        };
        if window[start..start + next] != want[..] {
            break;
        }
        len = next;
        o = start;
    }
    let lo = win_start + o as i64;
    let hi = lo + len as i64 - 1;
    // Junction-adjacent base: the piece's first base when the foreign follows the gene, its
    // last when it precedes it. On the forward strand the piece's first base is the match's
    // low end; on the reverse strand it is the high end. The segment extends AWAY from the
    // gene, i.e. from the junction-adjacent base toward the rest of the match.
    let (boundary, extends_right) = match (gene_left, reverse) {
        (true, false) => (lo, true),
        (true, true) => (hi, false),
        (false, false) => (hi, false),
        (false, true) => (lo, true),
    };
    Some((
        ForeignPlace {
            chrom: chrom.to_string(),
            boundary,
            extends_right,
        },
        len,
    ))
}

/// The TSV's `junction_side`: which reference side of the wall the foreign sequence is on.
pub(crate) fn side_label(junction_right: Option<bool>) -> &'static str {
    match junction_right {
        Some(true) => "right",
        Some(false) => "left",
        None => "NA",
    }
}

/// Two arms' foreign boundaries read as the two ends of one segment: `first` is the boundary of
/// the arm whose segment extends right (the segment's first base), `last` that of the arm whose
/// segment extends left (its last base). 1-based; `first > last` when the arms abut or cross.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Bracket {
    first: i64,
    last: i64,
}

impl Bracket {
    /// The segment's length, `last - first + 1`, signed. Positive: the segment's bases, both
    /// boundary bases included — the bases between the two genes that neither gene spells.
    /// 0: the arms abut and no segment base lies between them. Negative: the boundaries cross,
    /// and that many bases must be spelled both by a gene and by the segment (junction
    /// microhomology, or placement jitter) for the two arms to describe one segment.
    ///
    /// This is `junction_overlap`'s convention (contig_geometry.rs: positive = bases both sides
    /// spell, negative = bases neither spells) read from the other side, since a span counts the
    /// bases that are inserted: span = -overlap. Taking the absolute interval instead (as an
    /// earlier version did) reported abutting arms at 1000/999 as a 2-base insert.
    fn span(&self) -> i64 {
        self.last - self.first + 1
    }

    /// The interval on the foreign chromosome, low end first, as the outputs print it.
    fn interval(&self) -> (i64, i64) {
        (self.first.min(self.last), self.first.max(self.last))
    }

    /// The chainer's tie-break among equally supported proposals: the boundaries' distance,
    /// whichever way round, so a tight bracket is preferred whether or not the arms cross.
    fn distance(&self) -> i64 {
        (self.last - self.first).abs()
    }
}

/// The B5 geometry test: do two placed breakends describe the two ends of one
/// bridging segment? Exactly one must extend right (entering at the left boundary)
/// and the other left (entering at the right boundary), bracketing an interval no
/// larger than `max_span` (and no more negative than the microhomology tolerance).
fn bracket(p1: &ForeignPlace, p2: &ForeignPlace, max_span: i64) -> Option<Bracket> {
    if p1.chrom != p2.chrom || p1.extends_right == p2.extends_right {
        return None;
    }
    let (first, last) = if p1.extends_right {
        (p1.boundary, p2.boundary)
    } else {
        (p2.boundary, p1.boundary)
    };
    let b = Bracket { first, last };
    // The gate reads the same signed length every output reports, so the `--bridge-max-span`
    // gate and the reported span agree at the edge.
    let span = b.span();
    if span < -BRACKET_TOLERANCE || span > max_span {
        return None;
    }
    Some(b)
}

fn median(v: &mut [i64]) -> Option<i64> {
    if v.is_empty() {
        return None;
    }
    v.sort_unstable();
    Some(v[v.len() / 2])
}

/// The whole feature: sweep, cluster, place, chain, write. Returns
/// (n_breakends_passing, n_bridged) for the caller's summary log.
#[allow(clippy::too_many_arguments)]
pub(crate) fn run<HS: std::hash::BuildHasher + Sync>(
    bam_path: &std::path::Path,
    reference: &std::path::Path,
    index_path: &std::path::Path,
    index: &FusionIndex<HS>,
    k: usize,
    ref_kmers: &ReferenceKmers,
    ref_positions: &ReferencePositions,
    fusion_qnames: &HashMap<Vec<u8>, String>,
    params: &BreakendParams,
    sample_id: &str,
    output: Option<&std::path::Path>,
    want_members: bool,
) -> Result<BreakendReport> {
    // ---- B1: candidate sweep -------------------------------------------------
    // The reference is set for CRAM decoding; it is read again, base by base, for the walls.
    let mut reader = crate::reads_input::open_serial(bam_path, Some(reference))
        .with_context(|| format!("breakends: failed to open {}", bam_path.display()))?;

    let mut candidates: Vec<Candidate> = Vec::new();
    let mut record = bam::Record::new();
    while let Some(r) = reader.read(&mut record) {
        r.context("breakends: error reading BAM record")?;
        let flags = record.flags();
        if !params.policy.is_calling_read(flags) {
            continue; // secondary, supplementary, QC-fail; duplicates unless kept
        }
        if fusion_qnames.contains_key(record.qname()) {
            continue; // claimed by pass 1 — breakends add evidence, never re-count it
        }
        // The bases as sequenced (`read_policy`): the wall walk and the straddle are read off
        // them, and neither is exactly symmetric under reverse complement, so a read stored
        // reverse-complemented by an aligner must be turned back to give the same answer.
        let seq = crate::read_policy::as_sequenced(&record.seq().as_bytes(), flags);
        if seq.len() < k + params.min_straddle_block {
            continue;
        }
        // Exactly one gene, with a real anchor. `assign_gene` sets gene2 at the
        // 1-k-mer level; a sub-anchor second gene is noise, not a pair.
        let Some(rh) = super::assign_gene(&seq, index, k, params.min_kmer_hits, false) else {
            continue;
        };
        if rh.gene1_kmer_count < params.min_anchor_kmers {
            continue;
        }
        if rh.gene2_idx.is_some() && rh.gene2_kmer_count >= params.min_anchor_kmers {
            continue; // two anchored genes — pass 1's unit, not ours
        }
        let g_min = rh.gene1_kmer_min as usize;
        let g_max = rh.gene1_kmer_max as usize;
        let n_kmers = seq.len() - k + 1;

        // Cheap tail gate before the reference filter is consulted: is there room
        // for a qualifying straddle on either side of the gene block?
        let right_tail = n_kmers.saturating_sub(g_max + 1);
        let left_tail = g_min;
        if right_tail < params.min_straddle_block && left_tail < params.min_straddle_block {
            continue;
        }

        // The straddle: a novel run ADJACENT to the gene block, outside it, bounded
        // by gene k-mers on exactly one side (outside the block there are none, by
        // the definition of g_min/g_max).
        let runs = novel_runs_outside(&seq, k, ref_kmers, g_min, g_max);
        let best = choose_straddle(&runs, g_min, g_max, params.min_straddle_block, k);
        let Some((gene_left, run)) = best else {
            continue;
        };
        let novel: Vec<u64> = kmer_iter(run.seq.as_bytes(), k).map(|(km, _)| km).collect();
        if novel.is_empty() {
            continue;
        }
        let straddle_seq = run.seq.clone();

        let umi_and_source = super::molecules::record_umi_and_source(&record);
        candidates.push(Candidate {
            qname: record.qname().to_vec(),
            gene_idx: rh.gene_idx,
            gene_left,
            novel,
            straddle_seq,
            straddle_gene_left: gene_left,
            straddle_off: run.offset,
            walls: ReadWalls::default(),
            gene_edge: if gene_left { g_max } else { g_min },
            umi: umi_and_source.0,
            umi_from_name: umi_and_source.1,
            junction_j: if gene_left {
                g_max + k
            } else {
                seq.len() - g_min
            },
            seq,
        });
    }

    // A read-name "UMI" pass 1 decided is the sample barcode (raw values, sample-wide:
    // `molecules::UmiCensus`) is no tag: those candidates are counted by footprint alone. Never
    // decided here, on this subset: one molecule's family of 20+ copies normalises to one value
    // and would read as a barcode, dropping the very tag that says the copies are one molecule.
    for c in candidates.iter_mut() {
        if params.umi.ignores(&c.umi, c.umi_from_name) {
            c.umi.clear();
        }
    }

    // ---- cross-gene novelty blacklist ------------------------------------------
    // Technical sequence (adapter read-through, ligation motifs) manufactures the
    // SAME novel k-mers behind the gene block of read after read — in every gene.
    // A junction's straddle belongs to one locus. Any novel k-mer seen in more than
    // CROSS_GENE_KMER_MAX genes' candidates is struck from every candidate; a
    // candidate whose straddle falls below the block floor afterwards is dropped.
    {
        let items: Vec<(u32, &[u64])> = candidates
            .iter()
            .map(|c| (c.gene_idx, c.novel.as_slice()))
            .collect();
        let technical = cross_gene_technical(&items, CROSS_GENE_KMER_MAX);
        if !technical.is_empty() {
            let before = candidates.len();
            for c in &mut candidates {
                c.novel.retain(|km| !technical.contains(km));
            }
            candidates.retain(|c| c.novel.len() >= params.min_straddle_block);
            info!(
                n_technical_kmers = technical.len(),
                candidates_before = before,
                candidates_after = candidates.len(),
                "breakends: cross-gene technical novelty struck"
            );
        }
    }

    // ---- B3: every candidate's gene-side wall, by sequence (kmer_wall) -----------
    // One streaming read of the index's k-mer positions, kept only for the gene k-mers the
    // candidates carry; the strand of each is read off the reference, and so is every base the
    // walks compare. The candidates' own bases are the only other input.
    let mut refb = RefBases::open(reference)?;
    {
        let mut needed: HashSet<u64> = HashSet::new();
        for c in &candidates {
            needed.extend(
                kmer_iter(&c.seq, k)
                    .map(|(h, _)| h)
                    .filter(|h| index.kmer_to_gene.get(h) == Some(&c.gene_idx)),
            );
        }
        let positions = GeneKmerPositions::load(index_path, &needed, &mut refb, k)?;
        let n_needed = needed.len();
        drop(needed);
        let (mut n_run, mut n_walled) = (0usize, 0usize);
        for c in &mut candidates {
            c.walls = kmer_wall::read_walls(&c.seq, c.gene_idx, k, index, &positions, &mut refb);
            c.orient_straddle();
            // The footprint's junction offset, from the read's own wall (BE-3).
            c.junction_j = c.junction_index(k);
            n_run += usize::from(c.walls.forward.is_some());
            n_walled += usize::from(c.walls.observations().next().is_some());
        }
        refb.take_error()?;
        info!(
            n_candidates = candidates.len(),
            n_gene_kmers = n_needed,
            n_with_gene_run = n_run,
            n_with_wall = n_walled,
            "breakends: k-mer walls"
        );
    }
    let contig_name = |id: u16| refb.contig_name(id).to_string();

    // ---- B2: cluster by shared straddle k-mers, per gene ----------------------
    // Deterministic: candidates sort before grouping, so union order (and therefore
    // cluster numbering) cannot depend on BAM record order quirks. Ties go to the read's
    // bases, gene on the left (the same whichever strand an aligner stored it on), and only
    // then its name: a cluster's consensus considers its first ASM_MAX_READS members, and
    // which reads those are must not depend on what the reads are called.
    candidates.sort_by_cached_key(|c| {
        let gene_left_bases = if c.gene_left {
            c.seq.clone()
        } else {
            super::reads::revcomp(&c.seq)
        };
        (
            c.gene_idx,
            c.novel.iter().min().copied(),
            gene_left_bases,
            c.qname.clone(),
        )
    });
    let mut parent = {
        let items: Vec<(u32, &[u64])> = candidates
            .iter()
            .map(|c| (c.gene_idx, c.novel.as_slice()))
            .collect();
        union_by_straddle_windows(&items, params.min_straddle_block)
    };
    fn find(parent: &mut [usize], mut i: usize) -> usize {
        while parent[i] != i {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        i
    }
    let mut groups: HashMap<usize, Vec<usize>> = HashMap::new();
    for i in 0..candidates.len() {
        let root = find(&mut parent, i);
        groups.entry(root).or_default().push(i);
    }
    // ---- B3b: merge straddle-clusters that are one junction seen from both sides -------
    // Straddle-window clustering unites reads that SHARE novel k-mers. Two reads crossing
    // the same junction share none when they end on opposite sides of it: one carries at
    // most k-2 gene bases past the break, the other at most k-2 foreign bases, and no
    // k-mer fits in either overhang. Each becomes its own cluster at the same gene wall,
    // on the same side, with straddles that overlap by up to 2k-4 bases - and each is
    // judged alone against floors the junction as a whole clears. So: same gene, same
    // junction side, modal k-mer walls within WALL_MERGE_MAX_DIST on the same contig, and
    // straddles overlapping by at least WALL_MERGE_MIN_OVERLAP bases with at most
    // WALL_MERGE_MAX_MISMATCH (one a shifted view of the other, one read's error allowed;
    // `wall_merge_overlaps`) -> one cluster. The overlap test is what keeps two
    // different chimeras at one fragile base apart: their foreign sequences disagree.
    let n_before = groups.len();
    let (merged_groups, n_error_merged) = merge_groups_by_wall(&candidates, groups, &contig_name);
    if merged_groups.len() != n_before {
        info!(
            clusters_before = n_before,
            clusters_after = merged_groups.len(),
            n_error_merged,
            "breakends: straddle-clusters merged at shared gene walls"
        );
    }
    let groups = merged_groups;
    let mut roots: Vec<usize> = groups.keys().copied().collect();
    roots.sort_unstable();

    // ---- reduce each cluster to breakends ---------------------------------------
    // One breakend per cluster. (A cluster whose foreign consensus does not place stays one
    // unplaced breakend: it used to be split by its members' SA placements, which is the
    // aligner's partition of the reads, not the reads' own.)
    let mut breakends: Vec<Breakend> = Vec::new();
    // Per breakend, the foreign consensus the k-mer route will place (None for sub-floor
    // clusters); parallel to `breakends`.
    let mut foreigns: Vec<Option<(Vec<u8>, Vec<u8>, usize, usize)>> = Vec::new();
    // Per breakend, its members (indices into `candidates`), and the members that support its
    // reported junction (C7-007); both parallel to `breakends`.
    let mut cluster_members: Vec<Vec<usize>> = Vec::new();
    let mut cluster_support: Vec<Vec<usize>> = Vec::new();
    // One breakend per straddle cluster: its wall family with the most molecules (audit 7 C7-007,
    // fix review F5-1; Mark 2026-10-15, option D). A cluster can hold two junctions that share
    // genome-novel sequence (`wall_families`); the reported one is chosen by molecules, ties to
    // more fragments (distinct read names), then the smaller wall coordinate, and its consensus, counts and members are its
    // own (F5-2). The other families are not reported: one breakend per family put more arms into
    // the per-gene cap than it was measured with and cost a truth bridged call (VM session 29's
    // successor sentinel run); splitting with a chance model replacing the cap is the v0.1.29
    // design. The wall-share guard still reads the whole cluster (`n_cluster_molecules`).
    for root in &roots {
        let cluster = &groups[root];
        let ccands: Vec<&Candidate> = cluster.iter().map(|&i| &candidates[i]).collect();
        let mut best: Option<(Breakend, Vec<bool>, Vec<usize>)> = None;
        for fam in wall_families(&ccands, &contig_name) {
            let members: Vec<usize> = fam.iter().map(|&j| cluster[j]).collect();
            let cands: Vec<&Candidate> = members.iter().map(|&i| &candidates[i]).collect();
            let Some((be, support)) = reduce_cluster(&cands, index, &contig_name, want_members)
            else {
                continue;
            };
            let key = |b: &Breakend| {
                (
                    b.n_molecules,
                    b.n_fragments,
                    std::cmp::Reverse(b.wall.clone()),
                )
            };
            if best.as_ref().is_none_or(|(b, _, _)| key(&be) > key(b)) {
                best = Some((be, support, members));
            }
        }
        let Some((mut be, support, members)) = best else {
            continue;
        };
        be.n_cluster_fragments = distinct_names(&ccands);
        be.n_cluster_molecules = junction_molecules(&ccands);
        let members = &members;
        let cands: Vec<&Candidate> = members.iter().map(|&i| &candidates[i]).collect();
        // Built for every cluster that COULD reach the floor: its count is final only once its
        // fragments' other reads are placed on its arm (below), and that arm's foreign side is
        // this consensus and its placement. A cluster that ends below the floor drops them again.
        let foreign = if molecules_possible(&cands) >= params.min_fragments {
            be.arm = arm_consensus(&cands, &be, k, &contig_name);
            foreign_consensus(&cands, k)
        } else {
            None
        };
        breakends.push(be);
        foreigns.push(foreign);
        // The whole-fragment recount (RPT-5) counts the supporting members only, as above; every
        // member's junction reads stay junction reads (never another fragment's extra evidence).
        cluster_support.push(
            members
                .iter()
                .zip(&support)
                .filter(|(_, &s)| s)
                .map(|(&i, _)| i)
                .collect(),
        );
        cluster_members.push(members.clone());
    }

    // ---- B4: alignment-free placement (docs/ALIGNMENT_FREE_BREAKENDS.md) -------------
    // One batched lookup for every cluster's foreign k-mers, then a diagonal vote per
    // cluster. A trusted vote is the placement; an untrusted one is disclosed and the
    // breakend stays unplaced.
    {
        let rp = ref_positions;
        let mut hashes: Vec<u64> = Vec::new();
        for (f, _, _, _) in foreigns.iter().flatten() {
            hashes.extend(
                kmer_iter(f, k)
                    .map(|(h, _)| h)
                    .filter(|&h| sampled(h, rp.sample_mod)),
            );
        }
        let hits = rp.lookup(&hashes)?;
        let name = |id: u16| rp.contig_name(id).map(|s| s.to_string());
        let (mut n_consensus, mut n_placed, mut n_trusted) = (0usize, 0usize, 0usize);
        let mut n_kmer_anchored = 0usize;
        for (be, f) in breakends.iter_mut().zip(&foreigns) {
            let Some((f, ties, n_aligned, n_members)) = f else {
                continue;
            };
            n_consensus += 1;
            let kp = place_foreign(
                f,
                ties,
                k,
                &hits,
                &name,
                (*n_aligned, *n_members),
                &mut |c, pos, len| refb.window(c, pos, len),
            );
            if let Some(kp) = &kp {
                n_placed += 1;
                if kp.trusted {
                    n_trusted += 1;
                }
                if kp.untemplated_len.is_none() {
                    n_kmer_anchored += 1;
                }
            }
            be.place = kp
                .as_ref()
                .filter(|kp| kp.trusted)
                .map(|kp| kp.place.clone());
            be.kmer = kp;
            // The foreign side of the straddle's junction: the consensus starts at each
            // member's own wall, so the placement's diagonal maps the straddle's first base
            // past its wall to the diagonal's image of the consensus's first base; where the
            // foreign locus starts spelling the straddle on that diagonal is
            // `kmer_wall::foreign_spelled_from`.
            if let (Some(kp), true, Some(w)) = (&be.kmer, be.place.is_some(), be.straddle_wall) {
                let gl = be.straddle_gene_left_bases();
                be.foreign_from = kmer_wall::foreign_spelled_from(
                    &mut refb,
                    &kp.place.chrom,
                    kp.diagonal_origin,
                    kp.place.extends_right,
                    &gl,
                    w,
                );
            }
            // And on the arm consensus, by the same walk: its first base past the wall is the
            // same diagonal image (the arm is anchored at the cluster's wall, as the foreign
            // consensus is), so the junction is read from the molecules' agreed sequence, not
            // from one read's (audit 7 C7-029).
            if let (Some(kp), true, Some(arm)) = (&be.kmer, be.place.is_some(), be.arm.as_ref()) {
                be.arm_foreign_from = kmer_wall::foreign_spelled_from(
                    &mut refb,
                    &kp.place.chrom,
                    kp.diagonal_origin,
                    kp.place.extends_right,
                    &arm.seq,
                    arm.wall,
                );
            }
            annotate_place(be, index);
        }
        refb.take_error()?;
        info!(
            n_consensus,
            n_with_hits = n_placed,
            n_trusted,
            n_kmer_anchored,
            n_hashes = hashes.len(),
            "breakends: alignment-free placement of foreign consensuses"
        );
    }

    // ---- B4b: whole-fragment molecule counts (audit 6 RPT-5) -------------------------
    // Each fragment's footprint is the whole fragment's: its junction reads' extents widened by
    // its other reads placed on the breakend's arm, the pair path's rule. Every count, floor,
    // the per-gene cap and the order below read it.
    whole_fragment_counts(
        bam_path,
        reference,
        &candidates,
        &cluster_members,
        &cluster_support,
        &mut breakends,
        &foreigns,
        &mut refb,
        k,
        params.policy,
    )?;
    // A cluster still under two molecules is a read-end error, as before; one under the floor
    // keeps no consensus or placement, as before (they were built for every cluster that could
    // reach it).
    let breakends: Vec<Breakend> = breakends
        .into_iter()
        .filter(|be| be.n_molecules >= 2)
        .map(|mut be| {
            if !be.passes(params.min_fragments) {
                be.arm = None;
                be.kmer = None;
                be.place = None;
                be.foreign_from = None;
                be.arm_foreign_from = None;
                annotate_place(&mut be, index);
            }
            be
        })
        .collect();
    let mut breakends = breakends;

    // Deterministic order for IDs and output: strongest first, then gene, then wall.
    breakends.sort_by(|a, b| {
        (
            std::cmp::Reverse(a.n_molecules),
            &index.gene_names[a.gene_idx as usize],
            a.wall.as_ref().map(|w| w.1),
        )
            .cmp(&(
                std::cmp::Reverse(b.n_molecules),
                &index.gene_names[b.gene_idx as usize],
                b.wall.as_ref().map(|w| w.1),
            ))
    });
    let mut report = reduce_and_chain(
        breakends,
        index,
        params,
        sample_id,
        output,
        Some(reference),
        k,
    )?;
    report.n_error_merged = n_error_merged;
    Ok(report)
}

/// RPT-5: each breakend's `n_molecules` over whole fragments (`molecules::whole_fragment_molecules`).
///
/// One pass over the BAM collects every calling read of the breakends' member fragments (as
/// sequenced); for each breakend, a counted fragment's reads other than its own junction reads
/// (a mate, or a junction read of another wall family's breakend) are placed on the breakend's
/// arm ([`breakend_arm`]) by k-mers, as the pair path places a read on its contig. From the
/// junction reads alone, fixed-length reads starting within the copy window share one footprint
/// whatever their mates say, and distinct molecules collapsed into one. A footprint is the whole
/// fragment's: whether a fragment counts is the breakend's wall family's call (C7-007), how wide
/// it is every read of it that places (fix review F5-2; dropping a read the family does not
/// claim had narrowed a counted fragment and split footprints the whole fragment merges). Nothing
/// here reads an alignment field: the read's bases (as sequenced), its name and its tag. A
/// fragment whose other reads do not place keeps its junction reads' extent.
#[allow(clippy::too_many_arguments)]
fn whole_fragment_counts(
    bam_path: &std::path::Path,
    reference: &std::path::Path,
    candidates: &[Candidate],
    cluster_members: &[Vec<usize>],
    cluster_support: &[Vec<usize>],
    breakends: &mut [Breakend],
    foreigns: &[Option<(Vec<u8>, Vec<u8>, usize, usize)>],
    refb: &mut RefBases,
    k: usize,
    policy: crate::read_policy::ReadPolicy,
) -> Result<()> {
    // The member fragments; every calling read of each is collected below.
    let fragments: HashSet<&[u8]> = cluster_members
        .iter()
        .flatten()
        .map(|&i| candidates[i].qname.as_slice())
        .collect();
    if fragments.is_empty() {
        return Ok(());
    }
    let mut frag_reads: HashMap<Vec<u8>, Vec<Vec<u8>>> = HashMap::new();
    {
        let mut reader = crate::reads_input::open_serial(bam_path, Some(reference))
            .with_context(|| format!("breakends: failed to open {}", bam_path.display()))?;
        let mut record = bam::Record::new();
        while let Some(r) = reader.read(&mut record) {
            r.context("breakends: error reading BAM record")?;
            let flags = record.flags();
            if !policy.is_calling_read(flags) {
                continue;
            }
            if !fragments.contains(record.qname()) {
                continue;
            }
            let seq = crate::read_policy::as_sequenced(&record.seq().as_bytes(), flags);
            frag_reads
                .entry(record.qname().to_vec())
                .or_default()
                .push(seq);
        }
    }
    let (mut n_arms, mut n_raised, mut n_lowered) = (0usize, 0usize, 0usize);
    for ((be, members), foreign) in breakends.iter_mut().zip(cluster_support).zip(foreigns) {
        let arm = breakend_arm(be, foreign.as_ref().map(|f| f.0.as_slice()), refb, k);
        n_arms += usize::from(arm.is_some());
        let reads: Vec<super::molecules::JunctionRead<'_>> = members
            .iter()
            .map(|&i| {
                let c = &candidates[i];
                super::molecules::JunctionRead {
                    fragment: &c.qname,
                    umi: &c.umi,
                    j: c.junction_j,
                    len: c.seq.len(),
                }
            })
            .collect();
        // Each counted fragment's reads other than this breakend's own junction reads of it.
        let mut own: HashMap<&[u8], Vec<&[u8]>> = HashMap::new();
        for &i in members {
            let c = &candidates[i];
            own.entry(c.qname.as_slice()).or_default().push(&c.seq);
        }
        let mut names: Vec<&[u8]> = own.keys().copied().collect();
        names.sort_unstable();
        let other: Vec<super::molecules::OtherRead<'_>> = names
            .iter()
            .flat_map(|&q| {
                let mine = &own[q];
                frag_reads
                    .get(q)
                    .into_iter()
                    .flatten()
                    .filter(move |s| !mine.contains(&s.as_slice()))
                    .map(move |s| super::molecules::OtherRead {
                        fragment: q,
                        seq: s,
                    })
            })
            .collect();
        let n =
            super::molecules::whole_fragment_molecules(&reads, &other, arm.as_ref()).independent;
        n_raised += usize::from(n > be.n_molecules);
        n_lowered += usize::from(n < be.n_molecules);
        be.n_molecules = n;
    }
    refb.take_error()?;
    info!(
        n_breakends = breakends.len(),
        n_fragments = fragments.len(),
        n_fragment_reads = frag_reads.values().map(Vec::len).sum::<usize>(),
        n_arms,
        n_raised,
        n_lowered,
        "breakends: molecules counted over whole fragments"
    );
    Ok(())
}

/// The arm a breakend's fragments are placed on (`molecules::Arm`), gene on the left: the
/// reference's `ARM_REACH` gene bases up to the modal wall, then the foreign side — the cluster's
/// foreign consensus up to where its trusted placement's locus starts spelling it (the
/// untemplated bases, else the bases before the first placed k-mer), then that locus's reference
/// for `ARM_REACH` bases; the consensus alone when unplaced. No gene side without a wall and a
/// side, no foreign side without a consensus; `None` when neither holds a k-mer. Reference reads
/// that fail surface through `refb.take_error`.
fn breakend_arm(
    be: &Breakend,
    foreign: Option<&[u8]>,
    refb: &mut RefBases,
    k: usize,
) -> Option<super::molecules::Arm> {
    let reach = super::molecules::ARM_REACH;
    let gene: Vec<u8> = match (&be.wall, be.junction_right) {
        // The foreign sequence follows the gene: the gene's last `reach` bases up to the wall.
        (Some((chrom, g)), Some(true)) => refb.window(chrom, g - reach as i64, reach),
        // It precedes the gene: the gene from the wall on, turned gene-left.
        (Some((chrom, g)), Some(false)) => refb
            .window(chrom, g - 1, reach)
            .map(|w| super::reads::revcomp(&w)),
        _ => None,
    }
    .unwrap_or_default();
    let far: Vec<u8> = match (&be.place, &be.kmer, foreign) {
        (Some(pl), Some(kp), Some(cons)) => {
            let head = kp.untemplated_len.unwrap_or(kp.anchor).min(cons.len());
            let locus = if pl.extends_right {
                refb.window(&pl.chrom, pl.boundary - 1, reach)
            } else {
                refb.window(&pl.chrom, pl.boundary - reach as i64, reach)
                    .map(|w| super::reads::revcomp(&w))
            }
            .unwrap_or_default();
            [&cons[..head], &locus[..]].concat()
        }
        (_, _, Some(cons)) => cons.to_vec(),
        _ => Vec::new(),
    };
    super::molecules::Arm::new(&gene, &far, k)
}

/// B3b: union straddle-clusters of one gene that sit at one k-mer wall on the same junction
/// side and whose straddles overlap. Keys the merged group by its smallest member index.
fn merge_groups_by_wall(
    candidates: &[Candidate],
    groups: HashMap<usize, Vec<usize>>,
    contig_name: &dyn Fn(u16) -> String,
) -> (HashMap<usize, Vec<usize>>, usize) {
    struct G {
        root: usize,
        gene_idx: u32,
        /// (contig, side, G) of the group's modal wall - as `reduce_cluster` measures it.
        wall: Option<(u16, bool, i64)>,
        straddle: String,
    }
    let mut gs: Vec<G> = groups
        .iter()
        .map(|(&root, members)| {
            let cands: Vec<&Candidate> = members.iter().map(|&i| &candidates[i]).collect();
            let walls: Vec<&ReadWalls> = cands.iter().map(|c| &c.walls).collect();
            let wall =
                kmer_wall::modal_wall(&walls, contig_name).map(|(o, _)| (o.contig, o.right, o.g));
            let straddle = cands
                .iter()
                .map(|c| c.straddle_seq.as_str())
                .max_by_key(|s| s.len())
                .unwrap_or("")
                .to_string();
            G {
                root,
                gene_idx: cands[0].gene_idx,
                wall,
                straddle,
            }
        })
        .collect();
    // Sort so that mergeable groups are neighbours: same gene, contig and side, by wall.
    gs.sort_by_key(|g| (g.gene_idx, g.wall, g.root));
    let mut parent: Vec<usize> = (0..gs.len()).collect();
    let mut n_error_merged = 0usize;
    fn find(parent: &mut [usize], mut i: usize) -> usize {
        while parent[i] != i {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        i
    }
    for i in 0..gs.len() {
        let Some((ci, ri, pi)) = gs[i].wall else {
            continue;
        };
        for j in i + 1..gs.len() {
            if gs[j].gene_idx != gs[i].gene_idx {
                break;
            }
            let Some((cj, rj, pj)) = gs[j].wall else {
                continue;
            };
            if cj != ci || rj != ri || pj - pi > WALL_MERGE_MAX_DIST {
                break;
            }
            if wall_merge_overlaps(gs[i].straddle.as_bytes(), gs[j].straddle.as_bytes()) {
                let (a, b) = (find(&mut parent, i), find(&mut parent, j));
                if a != b {
                    parent[a.max(b)] = a.min(b);
                    // A merge only the one-mismatch tolerance made (C7-014): disclosed.
                    n_error_merged += usize::from(!straddles_overlap(
                        &gs[i].straddle,
                        &gs[j].straddle,
                        WALL_MERGE_MIN_OVERLAP,
                    ));
                }
            }
        }
    }
    let mut out: HashMap<usize, Vec<usize>> = HashMap::new();
    for i in 0..gs.len() {
        let r = find(&mut parent, i);
        out.entry(r)
            .or_default()
            .extend(groups[&gs[i].root].iter().copied());
    }
    let out = out
        .into_values()
        .map(|mut members| {
            members.sort_unstable();
            (members[0], members)
        })
        .collect();
    (out, n_error_merged)
}

/// Two straddle sequences spell one junction when one is a shifted view of the other: an exact
/// suffix-of-one / prefix-of-the-other overlap of at least `min` bases, or containment.
fn straddles_overlap(a: &str, b: &str, min: usize) -> bool {
    let (a, b) = (a.as_bytes(), b.as_bytes());
    if a.len() < min || b.len() < min {
        return false;
    }
    let contains = |x: &[u8], y: &[u8]| x.windows(y.len()).any(|w| w == y);
    if contains(a, b) || contains(b, a) {
        return true;
    }
    let overlap = |x: &[u8], y: &[u8]| {
        // suffix of x == prefix of y, length >= min
        (min..=x.len().min(y.len())).any(|l| x[x.len() - l..] == y[..l])
    };
    overlap(a, b) || overlap(b, a)
}

/// [`straddles_overlap`] allowing up to `max_mm` mismatched bases in the overlap (containment or
/// suffix/prefix of at least `min` bases). With `max_mm = 0` it is [`straddles_overlap`].
fn straddles_overlap_within(a: &str, b: &str, min: usize, max_mm: usize) -> bool {
    let (a, b) = (a.as_bytes(), b.as_bytes());
    if a.len() < min || b.len() < min {
        return false;
    }
    let within = |x: &[u8], y: &[u8]| x.iter().zip(y).filter(|(p, q)| p != q).count() <= max_mm;
    // `y` inside `x`, at any offset.
    let contains = |x: &[u8], y: &[u8]| x.windows(y.len()).any(|w| within(w, y));
    if contains(a, b) || contains(b, a) {
        return true;
    }
    // A suffix of `x` over a prefix of `y`, at least `min` long.
    let overlap = |x: &[u8], y: &[u8]| {
        (min..=x.len().min(y.len())).any(|l| within(&x[x.len() - l..], &y[..l]))
    };
    overlap(a, b) || overlap(b, a)
}

/// B3b's wall-merge test on two straddles: they spell one junction when one is a shifted view of
/// the other, an overlap of at least `WALL_MERGE_MIN_OVERLAP` bases (or containment) with at most
/// `WALL_MERGE_MAX_MISMATCH`, one read's expected sequencing error (audit 7 C7-014). Both routes
/// merge by it: breakend clusters here, and named wall groups (`named::build_clusters`; docs audit
/// A3-26: the named route required an exact overlap of its own copied constants).
pub(super) fn wall_merge_overlaps(a: &[u8], b: &[u8]) -> bool {
    match (std::str::from_utf8(a), std::str::from_utf8(b)) {
        (Ok(a), Ok(b)) => {
            straddles_overlap_within(a, b, WALL_MERGE_MIN_OVERLAP, WALL_MERGE_MAX_MISMATCH)
        }
        _ => false,
    }
}

/// Cross-gene technical novelty: the novel k-mers that occur in candidates of more than
/// `max_genes` genes. Technical sequence (adapter read-through, ligation motifs) manufactures the
/// SAME novel k-mers behind the gene block of read after read, in every gene; a junction's
/// straddle belongs to one locus. Input: (gene, straddle k-mers) per candidate.
pub(super) fn cross_gene_technical(items: &[(u32, &[u64])], max_genes: usize) -> HashSet<u64> {
    let mut kmer_genes: HashMap<u64, HashSet<u32>> = HashMap::new();
    for (g, novel) in items {
        for &km in *novel {
            kmer_genes.entry(km).or_default().insert(*g);
        }
    }
    kmer_genes
        .into_iter()
        .filter(|(_, genes)| genes.len() > max_genes)
        .map(|(km, _)| km)
        .collect()
}

/// B2: union-find parents over candidates (in the given order) that share a full window of `w`
/// CONSECUTIVE straddle k-mers of the same gene. Two reads of one junction share long runs of its
/// straddle k-mers, so they always share a full window; a background novelty family at the same
/// locus shares at most a stray variant k-mer or two, and unioning on ANY shared k-mer let one
/// such stray weld a real junction's few molecules into a thousand-fragment unplaceable blob. The
/// window is sorted before hashing so the two read orientations of one junction produce
/// identical keys. The union keeps the smaller index as the root.
pub(super) fn union_by_straddle_windows(items: &[(u32, &[u64])], w: usize) -> Vec<usize> {
    fn find(parent: &mut [usize], mut i: usize) -> usize {
        while parent[i] != i {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        i
    }
    let mut parent: Vec<usize> = (0..items.len()).collect();
    let mut seen: HashMap<(u32, u64), usize> = HashMap::new();
    for (i, (gene, novel)) in items.iter().enumerate() {
        if novel.len() < w {
            continue;
        }
        for win in novel.windows(w) {
            let mut sorted: Vec<u64> = win.to_vec();
            sorted.sort_unstable();
            let mut h = 0xcbf2_9ce4_8422_2325u64;
            for km in sorted {
                h ^= km;
                h = h.wrapping_mul(0x1000_0000_01b3);
            }
            match seen.entry((*gene, h)) {
                std::collections::hash_map::Entry::Occupied(e) => {
                    let (a, b) = (find(&mut parent, *e.get()), find(&mut parent, i));
                    if a != b {
                        parent[b.max(a)] = b.min(a);
                    }
                }
                std::collections::hash_map::Entry::Vacant(e) => {
                    e.insert(i);
                }
            }
        }
    }
    parent
}

/// Independent molecules among these candidates' junction reads (`molecules::independent_molecules`,
/// each read's tag and its place relative to the junction): the rule `reduce_cluster` counts a
/// breakend's molecules by.
fn junction_molecules(cands: &[&Candidate]) -> usize {
    let reads: Vec<super::molecules::JunctionRead<'_>> = cands
        .iter()
        .map(|c| super::molecules::JunctionRead {
            fragment: &c.qname,
            umi: &c.umi,
            j: c.junction_j,
            len: c.seq.len(),
        })
        .collect();
    super::molecules::independent_molecules(&reads).independent
}

/// The most independent molecules a cluster could count, whatever its fragments' whole footprints:
/// min(fragments, distinct tags + untagged fragments). A footprint count never exceeds the
/// fragments, so a cluster below a floor here is below it however its mates place.
fn molecules_possible(cands: &[&Candidate]) -> usize {
    let reads: Vec<super::molecules::JunctionRead<'_>> = cands
        .iter()
        .map(|c| super::molecules::JunctionRead {
            fragment: &c.qname,
            umi: &c.umi,
            j: c.junction_j,
            len: c.seq.len(),
        })
        .collect();
    let mc = super::molecules::independent_molecules(&reads);
    mc.tags.map_or(mc.fragments, |t| t.min(mc.fragments))
}

/// A straddle cluster's wall families (audit 7 C7-007; fix review F5-1), as indices into `cands`:
/// the members walled at its modal wall (`kmer_wall::same_wall`), then at the modal wall of the
/// members left, and so on; an unwalled member joins the family whose members' genome-novel
/// k-mers it shares most, and none when it shares none or ties (rule C). A cluster without any
/// wall observation is one family. Each family is its own breakend: two junctions that share
/// novel sequence (a germline variant in the first foreign bases, a shared insert) co-cluster,
/// and choosing one of them by reads handed a junction's call to whichever family had more
/// reads, while pooling them let two weak junctions clear a floor neither could alone.
fn wall_families(cands: &[&Candidate], contig_name: &dyn Fn(u16) -> String) -> Vec<Vec<usize>> {
    let walled = |i: usize| cands[i].walls.observations().next().is_some();
    let mut left: Vec<usize> = (0..cands.len()).filter(|&i| walled(i)).collect();
    if left.is_empty() {
        return vec![(0..cands.len()).collect()];
    }
    let mut families: Vec<Vec<usize>> = Vec::new();
    while !left.is_empty() {
        let walls: Vec<&ReadWalls> = left.iter().map(|&i| &cands[i].walls).collect();
        let Some((mode, _)) = kmer_wall::modal_wall(&walls, contig_name) else {
            families.push(left);
            break;
        };
        let (fam, rest): (Vec<usize>, Vec<usize>) = left.into_iter().partition(|&i| {
            cands[i]
                .walls
                .observations()
                .any(|o| kmer_wall::same_wall(&mode, &o))
        });
        if fam.is_empty() {
            families.push(rest);
            break;
        }
        families.push(fam);
        left = rest;
    }
    let novel: Vec<HashSet<u64>> = families
        .iter()
        .map(|f| {
            f.iter()
                .flat_map(|&i| cands[i].novel.iter().copied())
                .collect()
        })
        .collect();
    for i in (0..cands.len()).filter(|&i| !walled(i)) {
        let shared: Vec<usize> = novel
            .iter()
            .map(|ks| cands[i].novel.iter().filter(|h| ks.contains(h)).count())
            .collect();
        let best = shared.iter().copied().max().unwrap_or(0);
        if best > 0 && shared.iter().filter(|&&n| n == best).count() == 1 {
            if let Some(f) = shared.iter().position(|&n| n == best) {
                families[f].push(i);
            }
        }
    }
    for f in &mut families {
        f.sort_unstable();
    }
    families
}

/// Reduce one candidate set (a cluster) to a breakend. `None` when it could not carry two
/// independent molecules ([`molecules_possible`]). `n_molecules` is the count from the junction
/// reads alone until `run` widens each fragment's footprint by its other reads
/// ([`whole_fragment_counts`]).
fn reduce_cluster<HS: std::hash::BuildHasher + Sync>(
    cands: &[&Candidate],
    index: &FusionIndex<HS>,
    contig_name: &dyn Fn(u16) -> String,
    want_members: bool,
) -> Option<(Breakend, Vec<bool>)> {
    {
        let cands: Vec<&Candidate> = cands.to_vec();
        let gene_idx = cands[0].gene_idx;

        // Independent molecules: the rule the named breakends and the pair path use
        // (`molecules::independent_molecules`): min(distinct footprints, distinct tags +
        // untagged fragments), from each read's tag and its position relative to the junction.
        // The fragment name only groups a fragment's own reads; it is never parsed. Provisional:
        // `run` gives each fragment its whole footprint once the arm is known (RPT-5).
        if molecules_possible(&cands) < 2 {
            return None; // a single molecule is a read-end error until proven otherwise
        }

        // Gene-side wall: the modal k-mer wall of the members, and how many members have their
        // own wall there. The side is the wall's; a cluster without any wall observation takes
        // the majority of its members' gene-run sides (ties: right), and has none when no
        // member carries a gene run at all.
        let walls: Vec<&ReadWalls> = cands.iter().map(|c| &c.walls).collect();
        let modal = kmer_wall::modal_wall(&walls, contig_name);

        // The members that support the junction this breakend reports (audit 7 C7-007): those
        // whose own wall is the modal wall, and an unwalled member attributed to it (the family
        // whose members' genome-novel k-mers it shares most; a tie or nothing shared does not
        // count). `run` already hands this one wall family (`wall_families`), so this keeps out
        // only a member walled more than MODE_TOL from the family's own mode; a cluster with no
        // wall observed counts every member, as before.
        let support: Vec<bool> = match &modal {
            None => vec![true; cands.len()],
            Some((mode, _)) => {
                let at_mode: Vec<bool> = cands
                    .iter()
                    .map(|c| {
                        c.walls
                            .observations()
                            .any(|o| kmer_wall::same_wall(mode, &o))
                    })
                    .collect();
                // The other walls' families: each walled-elsewhere member joins the first family
                // whose wall it shares, or starts one.
                let mut families: Vec<(kmer_wall::WallObs, HashSet<u64>)> = Vec::new();
                for (i, c) in cands.iter().enumerate() {
                    if at_mode[i] {
                        continue;
                    }
                    let Some(own) = c.walls.observations().next() else {
                        continue;
                    };
                    match families
                        .iter_mut()
                        .find(|(w, _)| c.walls.observations().any(|o| kmer_wall::same_wall(w, &o)))
                    {
                        Some((_, ks)) => ks.extend(c.novel.iter().copied()),
                        None => families.push((own, c.novel.iter().copied().collect())),
                    }
                }
                let mode_ks: HashSet<u64> = (0..cands.len())
                    .filter(|&i| at_mode[i])
                    .flat_map(|i| cands[i].novel.iter().copied())
                    .collect();
                let shared = |ks: &HashSet<u64>, c: &Candidate| {
                    c.novel.iter().filter(|h| ks.contains(h)).count()
                };
                (0..cands.len())
                    .map(|i| {
                        let c = cands[i];
                        if at_mode[i] {
                            return true;
                        }
                        if c.walls.observations().next().is_some() {
                            return false; // walled elsewhere: another junction's member
                        }
                        let here = shared(&mode_ks, c);
                        let best_other = families
                            .iter()
                            .map(|(_, ks)| shared(ks, c))
                            .max()
                            .unwrap_or(0);
                        here > 0 && here > best_other
                    })
                    .collect()
            }
        };
        let reads: Vec<super::molecules::JunctionRead<'_>> = cands
            .iter()
            .zip(&support)
            .filter(|(_, &s)| s)
            .map(|(c, _)| super::molecules::JunctionRead {
                fragment: &c.qname,
                umi: &c.umi,
                j: c.junction_j,
                len: c.seq.len(),
            })
            .collect();
        let n_molecules = super::molecules::independent_molecules(&reads).independent;
        let (wall, n_walled) = match &modal {
            Some((o, n)) => (Some((contig_name(o.contig), o.gene_wall_pos())), *n),
            None => (None, 0),
        };
        // The molecules of the members walled at the modal wall (the guard's numerator).
        let n_wall_molecules = match &modal {
            Some((mode, _)) => {
                let walled: Vec<&Candidate> = cands
                    .iter()
                    .copied()
                    .filter(|c| {
                        c.walls
                            .observations()
                            .any(|o| kmer_wall::same_wall(mode, &o))
                    })
                    .collect();
                junction_molecules(&walled)
            }
            None => 0,
        };
        let junction_right = match &modal {
            Some((o, _)) => Some(o.right),
            None => {
                let sides: Vec<bool> = cands.iter().filter_map(|c| c.junction_right()).collect();
                (!sides.is_empty()).then(|| sides.iter().filter(|&&r| r).count() * 2 >= sides.len())
            }
        };

        // Longest straddle run in the cluster: its length, disclosed as is.
        let max_straddle = cands.iter().map(|c| c.novel.len()).max().unwrap_or(0);
        let (straddle_seq, straddle_gene_left, straddle_wall, straddle_source) =
            signature_straddle(&cands);

        let mut be = Breakend {
            gene_idx,
            junction_right,
            n_fragments: distinct_names(&cands),
            n_cluster_fragments: distinct_names(&cands),
            n_molecules,
            max_straddle,
            wall,
            n_walled,
            n_wall_molecules,
            n_cluster_molecules: n_molecules,
            place: None,
            placed_by_sequence: false,
            panel_overlap: None,
            local: false,
            straddle_seq,
            straddle_gene_left,
            straddle_wall,
            straddle_source,
            foreign_from: None,
            arm_foreign_from: None,
            kmer: None,
            arm: None,
            members: if want_members {
                cands.iter().map(|c| c.qname.clone()).collect()
            } else {
                Vec::new()
            },
        };
        annotate_place(&mut be, index);
        Some((be, support))
    }
}

/// Derive what follows from `place` and `wall`: the two demotions that keep a placed breakend
/// out of chaining. Called whenever `place` is (re)decided, so every route is judged by one
/// rule.
fn annotate_place<HS: std::hash::BuildHasher + Sync>(be: &mut Breakend, index: &FusionIndex<HS>) {
    // Panel overlap: a foreign boundary inside ANOTHER indexed gene's transcript span is the
    // direct-pair machinery's claim, not ours — and one inside the breakend's OWN gene is an
    // intragenic event (or the mirror image of a chimera anchored elsewhere), not a fusion
    // arm. Either way, never chained.
    be.panel_overlap = be.place.as_ref().and_then(|p| {
        (0..index.gene_names.len())
            .find(|&g| {
                index.gene_chroms[g] == p.chrom
                    && index.has_strand
                    && p.boundary >= index.gene_tx_start[g] - PANEL_OVERLAP_PAD
                    && p.boundary <= index.gene_tx_end[g] + PANEL_OVERLAP_PAD
            })
            .map(|g| index.gene_names[g].clone())
    });
    // A foreign boundary at (or kb-near) the breakend's own wall is a local event — an
    // insertion allele, a messy locus — not a fusion arm. Demoted from chaining AND from the
    // flood ledger: local artifacts are common enough that counting them would drown a
    // gene's one real junction.
    be.local = match (&be.place, &be.wall) {
        (Some(p), Some((wc, wp))) => p.chrom == *wc && (p.boundary - wp).abs() <= LOCAL_MAX_DIST,
        _ => false,
    };
}

/// Minimum molecules voting at a position for the foreign consensus to continue through it
/// (each molecule votes once, with the majority base of its own reads).
const CONSENSUS_MIN_DEPTH: usize = 2;
/// Shared straddle k-mers a member needs before it is aligned into the pileup.
const CONSENSUS_MIN_SHARED: usize = 3;
/// Representatives the foreign consensus tries, one per k-mer family, before giving up (audit 8
/// ACC-5): the best-ranked first, then the best of a family it does not share, when the one
/// before piled up fewer than CONSENSUS_MIN_DEPTH molecules.
const CONSENSUS_MAX_REPRESENTATIVES: usize = 3;

/// The junction's genotypable signature: the longest member straddle whose every genome-novel
/// k-mer is carried by at least half as many molecules as the cluster's best-supported k-mer.
///
/// Every k-mer of the junction itself is carried by the molecules that cross it. A difference
/// carried by a few of them — a private sequencing error, a recurrent error at a homopolymer, a
/// minority haplotype — turns up to k k-mers novel, so the member with the LONGEST novel run is
/// the one most likely to carry such a difference, and a signature spelled from it matches almost
/// no molecule. A k-mer carried by a majority of the junction's molecules is the junction's own.
/// Molecules are counted as molecules ([`member_molecules`]: a fragment's reads are one, fragments
/// group by tag, else by place); audit 8 ACC-5: counted by read name, unflagged PCR copies of one
/// molecule carrying an error confirmed its k-mers as several carriers, and the signature carried
/// the error. Ties go to the smallest sequence. With no qualifying
/// straddle the longest is kept, by the same rule, and disclosed as `unconfirmed` (audit 7
/// C7-029: the fallback was silent and broke ties the other way). Returns the straddle,
/// whether, as written, its gene side is on the left, the chosen read's own gene wall in it
/// (`Candidate::straddle_wall`), and which rule chose it (`Breakend::straddle_source`). The straddles are spelled on the gene's forward strand
/// (`orient_straddle`), so neither the choice nor the tie depends on stored orientation.
fn signature_straddle(cands: &[&Candidate]) -> (String, bool, Option<usize>, &'static str) {
    let molecule = member_molecules(cands);
    let mut carriers: HashMap<u64, HashSet<usize>> = HashMap::new();
    for (c, &m) in cands.iter().zip(&molecule) {
        for &h in &c.novel {
            carriers.entry(h).or_default().insert(m);
        }
    }
    let best = carriers.values().map(|s| s.len()).max().unwrap_or(0);
    // At least half the best-supported k-mer's molecules (rounded up), and never fewer than two.
    let need = best.div_ceil(2).max(2);
    let confirmed = |c: &&&Candidate| {
        !c.novel.is_empty()
            && c.novel
                .iter()
                .all(|h| carriers.get(h).is_some_and(|s| s.len() >= need))
    };
    // One rule in both branches (C7-029): the longest run, ties to the smallest sequence.
    let pick = |it: &mut dyn Iterator<Item = &&Candidate>| {
        it.map(|c| (c.novel.len(), c.straddle_seq.as_str(), c))
            .max_by(|a, b| a.0.cmp(&b.0).then_with(|| b.1.cmp(a.1)))
            .map(|(_, s, c)| (s.to_string(), c.straddle_gene_left, c.straddle_wall()))
    };
    if let Some((s, l, w)) = pick(&mut cands.iter().filter(confirmed)) {
        return (s, l, w, "confirmed");
    }
    match pick(&mut cands.iter()) {
        Some((s, l, w)) => (s, l, w, "unconfirmed"),
        None => (String::new(), true, None, "none"),
    }
}

/// Each member's molecule, numbered from 0 (audit 8 ACC-5): a fragment's reads are one molecule;
/// fragments group by tag, else by place relative to the junction (`junction_j`, the extent the
/// cluster's molecule count reads; [`fragment_molecules`]). In member order, so deterministic.
fn member_molecules(cands: &[&Candidate]) -> Vec<usize> {
    let mut frag_of: HashMap<&[u8], usize> = HashMap::new();
    let mut frags: Vec<(String, i64, i64)> = Vec::new();
    let mut of_member: Vec<usize> = Vec::with_capacity(cands.len());
    for c in cands {
        let (lo, hi) = (
            -(c.junction_j as i64),
            c.seq.len() as i64 - c.junction_j as i64,
        );
        let f = *frag_of.entry(c.qname.as_slice()).or_insert_with(|| {
            frags.push((String::new(), lo, hi));
            frags.len() - 1
        });
        let fr = &mut frags[f];
        if fr.0.is_empty() {
            fr.0 = c.umi.clone();
        }
        fr.1 = fr.1.min(lo);
        fr.2 = fr.2.max(hi);
        of_member.push(f);
    }
    let molecule_of = fragment_molecules(&frags);
    of_member.into_iter().map(|f| molecule_of[f]).collect()
}

/// The members a cluster's foreign consensus is built from: all of them up to
/// ASM_MAX_READS; past that, the ones whose reads carry the most foreign bases past their own
/// junction (the consensus reaches only as far as its members do and needs depth there),
/// ties to the bases (gene on the left) and then the name. Kept in cluster order.
fn consensus_members<'a>(cands: &[&'a Candidate], k: usize) -> Vec<&'a Candidate> {
    if cands.len() <= ASM_MAX_READS {
        return cands.to_vec();
    }
    let mut ranked: Vec<(std::cmp::Reverse<usize>, Vec<u8>, &[u8], usize)> = cands
        .iter()
        .enumerate()
        .map(|(i, c)| {
            let bases = if c.gene_left {
                c.seq.clone()
            } else {
                super::reads::revcomp(&c.seq)
            };
            let foreign = c.seq.len().saturating_sub(c.junction_index(k));
            (std::cmp::Reverse(foreign), bases, c.qname.as_slice(), i)
        })
        .collect();
    ranked.sort();
    let mut keep: Vec<usize> = ranked[..ASM_MAX_READS].iter().map(|r| r.3).collect();
    keep.sort_unstable();
    keep.into_iter().map(|i| cands[i]).collect()
}

/// The cluster's foreign consensus, oriented so index 0 is the junction-adjacent foreign base
/// and the sequence runs AWAY from the gene. `None` when nothing extends k bases past it.
///
/// Built as a PILEUP anchored on the straddle, not by de Bruijn assembly: at the depth a real
/// junction reaches (hundreds of reads) the greedy walk ends at the junction — its winning edge
/// is consumed by the first walk through, every later walk stops there, and the foreign side
/// comes out as a litter of read-length fragments. Members of one cluster share straddle
/// k-mers by construction, which is exactly an alignment: orient every member gene-left,
/// place it at the offset its shared straddle k-mers dictate, and read the bases per position
/// outward from the junction while at least CONSENSUS_MIN_DEPTH molecules cover it. The
/// consensus reaches as far as the second-longest molecule's clip, which is what a per-read
/// placement could never use.
///
/// **One vote per molecule** (audit 7 C7-019), as [`arm_vote`] counts: a fragment's reads are
/// one molecule, fragments grouped by tag, else by footprint ([`fragment_molecules`]). A molecule
/// votes the base a strict majority of its reads carry; the base written is the one a strict
/// majority of the covering molecules vote for, with at least CONSENSUS_MIN_DEPTH votes, else
/// `N`. A read-level tally with ties to the alphabetically first base let one molecule's PCR
/// copies, or an even split, choose a wrong base; at foreign index 0-3 that made the k-mers over
/// it miss and moved the foreign boundary (VCF `POS`, `bridge_span`, `KS_UNTEMPLATED`). `N` is
/// masked by `kmer_iter`; where an `N` stands before the first base the reference spells, the
/// boundary step settles it from the most-voted bases (`refine_boundary`, audit 8 G1-1). Trailing
/// `N`s are trimmed.
/// Returns `(consensus, ties, members aligned, members considered)`: `ties[i]` is, where the
/// consensus wrote `N`, the bases with the most molecule votes there (bit `b` for `ACGT[b]`;
/// 0 when no molecule voted), and 0 where it wrote a base.
fn foreign_consensus(cands: &[&Candidate], k: usize) -> Option<(Vec<u8>, Vec<u8>, usize, usize)> {
    // Representative: the member whose straddle the others share. Each of its straddle k-mers
    // scores the number of considered MOLECULES carrying it ([`member_molecules`]), so a private
    // k-mer (a sequencing error, or another junction merged into the cluster) adds 1 and a shared
    // one adds up to the molecules present. Ties: the longer straddle, then the earlier member.
    // The longest straddle alone -- the old rule -- is the one most likely to carry private
    // novelty, and a representative the others cannot align to piles nothing. Audit 8 ACC-5: the
    // count was per READ, so unflagged PCR copies of one molecule carrying an error near the
    // junction outscored every correct read, the correct reads could not align to it, and the arm
    // went unplaced.
    let chosen = consensus_members(cands, k);
    let cands: &[&Candidate] = &chosen;
    let molecule = member_molecules(cands);
    let mut carriers: HashMap<u64, HashSet<usize>> = HashMap::new();
    for (c, &m) in cands.iter().zip(&molecule) {
        for &h in &c.novel {
            carriers.entry(h).or_default().insert(m);
        }
    }
    let shared = |c: &Candidate| -> usize {
        let own: HashSet<u64> = c.novel.iter().copied().collect();
        own.iter()
            .map(|h| carriers.get(h).map_or(0, |m| m.len()))
            .sum()
    };
    let mut ranked: Vec<(std::cmp::Reverse<usize>, std::cmp::Reverse<usize>, usize)> = (0..cands
        .len())
        .map(|i| {
            (
                std::cmp::Reverse(shared(cands[i])),
                std::cmp::Reverse(cands[i].novel.len()),
                i,
            )
        })
        .collect();
    ranked.sort();
    // A representative that piles up fewer than CONSENSUS_MIN_DEPTH molecules is no consensus of
    // the cluster: the next one tried is the best-ranked member of another k-mer family (sharing
    // fewer than CONSENSUS_MIN_SHARED straddle k-mers with every one tried), at most
    // CONSENSUS_MAX_REPRESENTATIVES in all.
    let mut tried: Vec<usize> = Vec::new();
    for &(_, _, rep_i) in &ranked {
        let mine: HashSet<u64> = cands[rep_i].novel.iter().copied().collect();
        if tried.iter().any(|&t| {
            cands[t].novel.iter().filter(|h| mine.contains(h)).count() >= CONSENSUS_MIN_SHARED
        }) {
            continue;
        }
        tried.push(rep_i);
        let (built, n_molecules) = foreign_pileup(cands, rep_i, k);
        if built.is_some() || n_molecules >= CONSENSUS_MIN_DEPTH {
            return built;
        }
        if tried.len() >= CONSENSUS_MAX_REPRESENTATIVES {
            break;
        }
    }
    None
}

/// A member's bases turned gene-left and the index of its first foreign base (its own wall,
/// `Candidate::junction_index`).
fn oriented_member(c: &Candidate, k: usize) -> (Vec<u8>, usize) {
    let j = c.junction_index(k);
    if c.gene_left {
        (c.seq.clone(), j)
    } else {
        (super::reads::revcomp(&c.seq), j)
    }
}

/// [`foreign_consensus`] around one representative: the consensus (as `foreign_consensus`
/// returns it) and the molecules that joined the pileup.
#[allow(clippy::type_complexity)]
fn foreign_pileup(
    cands: &[&Candidate],
    rep_i: usize,
    k: usize,
) -> (Option<(Vec<u8>, Vec<u8>, usize, usize)>, usize) {
    let (rep, rep_j) = oriented_member(cands[rep_i], k);
    if rep_j >= rep.len() {
        return (None, 0);
    }
    // Straddle k-mers of the representative, by position, for aligning the others.
    let mut rep_pos: HashMap<u64, usize> = HashMap::new();
    for (h, pos) in kmer_iter(&rep, k) {
        rep_pos.entry(h).or_insert(pos);
    }
    let novel_set: HashSet<u64> = cands[rep_i].novel.iter().copied().collect();
    let code = |b: u8| -> Option<usize> {
        match b | 0x20 {
            b'a' => Some(0),
            b'c' => Some(1),
            b'g' => Some(2),
            b't' => Some(3),
            _ => None,
        }
    };
    let n_members = cands.len().min(ASM_MAX_READS);
    let mut n_aligned = 0usize;
    // Each aligned read: its fragment and its (consensus coordinate, base code) pairs, foreign
    // side only (coordinates relative to rep_j). Fragments: (tag, lo, hi) in consensus
    // coordinates, in member order.
    let mut frag_of: HashMap<&[u8], usize> = HashMap::new();
    let mut frags: Vec<(String, i64, i64)> = Vec::new();
    let mut aligned: Vec<(usize, Vec<(usize, usize)>)> = Vec::new();
    // A member's own wall anchors it when its straddle k-mers cannot (audit 8 ACC-4): an error in
    // the first foreign bases changes every genome-novel k-mer of a read, so it shares none with a
    // representative that lacks the error, and only the representative's own group joined the
    // pileup; the molecule vote then never saw the split. Both walls are the reads' own k-mer
    // walls (`junction_index`), so the coordinate is the base's distance past its wall.
    let walled = |c: &Candidate| {
        if c.gene_left {
            c.walls.right_end_x.is_some()
        } else {
            c.walls.left_end_x.is_some()
        }
    };
    let rep_walled = walled(cands[rep_i]);
    for c in cands.iter().take(ASM_MAX_READS) {
        let (seq, own_j) = oriented_member(c, k);
        // Offset = rep position - read position, agreed by the shared straddle k-mers.
        let mut deltas: Vec<i64> = Vec::new();
        for (h, pos) in kmer_iter(&seq, k) {
            if !novel_set.contains(&h) {
                continue;
            }
            if let Some(&rp) = rep_pos.get(&h) {
                deltas.push(rp as i64 - pos as i64);
            }
        }
        let off = if deltas.len() >= CONSENSUS_MIN_SHARED {
            let Some(off) = median(&mut deltas) else {
                continue;
            };
            off
        } else if rep_walled && walled(c) {
            rep_j as i64 - own_j as i64
        } else {
            continue;
        };
        n_aligned += 1;
        let (lo, hi) = (off - rep_j as i64, seq.len() as i64 + off - rep_j as i64);
        let f = *frag_of.entry(c.qname.as_slice()).or_insert_with(|| {
            frags.push((String::new(), lo, hi));
            frags.len() - 1
        });
        let fr = &mut frags[f];
        if fr.0.is_empty() {
            fr.0 = c.umi.clone();
        }
        fr.1 = fr.1.min(lo);
        fr.2 = fr.2.max(hi);
        let bases: Vec<(usize, usize)> = seq
            .iter()
            .enumerate()
            .filter_map(|(i, &b)| {
                let coord = i as i64 + off - rep_j as i64;
                (coord >= 0).then_some(coord as usize).zip(code(b))
            })
            .collect();
        aligned.push((f, bases));
    }
    // Per molecule and coordinate: its reads' base counts. Then per coordinate: the molecules
    // covering it, and each base's molecule votes (a strict majority of the molecule's reads).
    let molecule_of = fragment_molecules(&frags);
    let mut own: BTreeMap<usize, Vec<[u32; 4]>> = BTreeMap::new();
    for (f, bases) in &aligned {
        let counts = own.entry(molecule_of[*f]).or_default();
        for &(coord, bi) in bases {
            if counts.len() <= coord {
                counts.resize(coord + 1, [0; 4]);
            }
            counts[coord][bi] += 1;
        }
    }
    let mut cover: Vec<u32> = Vec::new();
    let mut votes: Vec<[u32; 4]> = Vec::new();
    for counts in own.values() {
        if cover.len() < counts.len() {
            cover.resize(counts.len(), 0);
            votes.resize(counts.len(), [0; 4]);
        }
        for (coord, n) in counts.iter().enumerate() {
            let total: u32 = n.iter().sum();
            if total == 0 {
                continue;
            }
            cover[coord] += 1;
            if let Some(bi) = (0..4).find(|&b| 2 * n[b] > total) {
                votes[coord][bi] += 1;
            }
        }
    }
    let min = CONSENSUS_MIN_DEPTH as u32;
    let (mut out, mut ties): (Vec<u8>, Vec<u8>) = cover
        .iter()
        .zip(&votes)
        .take_while(|(c, _)| **c >= min)
        .map(
            |(c, v)| match (0..4).find(|&b| 2 * v[b] > *c && v[b] >= min) {
                Some(b) => (b"ACGT"[b], 0),
                None => {
                    let top = *v.iter().max().unwrap_or(&0);
                    let mask = (0..4)
                        .filter(|&b| top > 0 && v[b] == top)
                        .fold(0u8, |m, b| m | (1 << b));
                    (b'N', mask)
                }
            },
        )
        .unzip();
    while out.last() == Some(&b'N') {
        out.pop();
        ties.pop();
    }
    let n_molecules = own.len();
    (
        (out.len() >= k).then_some((out, ties, n_aligned, n_members)),
        n_molecules,
    )
}

/// Molecules that must cover a position for the arm consensus to extend through it — and votes
/// a base needs to be written there. One molecule is a read-end error until proven otherwise
/// (the cluster floor's rule, and the foreign consensus's `CONSENSUS_MIN_DEPTH`).
const ARM_MIN_MOLECULES: usize = 2;

/// A breakend arm's consensus sequence, gene on the left: the gene side up to its wall, then the
/// foreign side (docs/OUTPUTS.md, `arm_seq`). Emit-only.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct ArmConsensus {
    /// Consensus bases, gene-left (A/C/G/T, `N` where the molecules do not agree).
    pub seq: Vec<u8>,
    /// Offset of the first base past the gene wall: the gene spells `seq[..wall]`.
    pub wall: usize,
    /// Molecules that voted.
    pub molecules: usize,
}

/// One voting read for [`arm_vote`]: its bases turned gene-left, the index of its first base
/// past its own gene wall, and the molecule it belongs to.
struct ArmRead {
    bases: Vec<u8>,
    wall: usize,
    molecule: usize,
}

/// The arm consensus of a breakend's members (docs/OUTPUTS.md, `arm_seq`).
///
/// **Who votes.** A member whose own k-mer wall on its straddle's side (`right_end` for a read
/// stored gene-left, `left_end` otherwise) is exactly the breakend's modal wall — contig, side
/// and gene base. Its anchor is that wall (`Candidate::junction_index`): nothing else positions a
/// read, no alignment and no offset search. A member whose own wall lies elsewhere disagrees with
/// the cluster about where the gene ends, so its bases near the junction are not the junction's;
/// placing it anyway would need an offset from something other than its own wall.
///
/// **One vote per molecule.** A fragment's reads are one molecule. Fragments carrying a molecule
/// tag (`Candidate::umi`, after the sample-wide barcode guard) group by tag; untagged ones by
/// footprint — their junction-relative extents, both ends within `DUP_WINDOW`, grouped by the
/// representative rule `footprint_diversity` counts with. Every member votes: unlike the foreign
/// consensus's `ASM_MAX_READS`, which bounds a per-member k-mer offset search, this is one linear
/// pass over bases, and a cap that keeps the reads reaching farthest past the junction would
/// starve the gene side.
///
/// Votes are counts, so member order matters only to the footprint grouping, which runs in the
/// cluster's own deterministic order (`run`: bases gene-left, then name). `None` without a gene
/// wall (`be.wall`) or when [`arm_vote`] builds nothing.
fn arm_consensus(
    cands: &[&Candidate],
    be: &Breakend,
    k: usize,
    contig_name: &dyn Fn(u16) -> String,
) -> Option<ArmConsensus> {
    let (wall_chrom, wall_pos) = be.wall.as_ref()?;
    let right = be.junction_right?;
    let at_wall = |c: &Candidate| {
        let own = if c.gene_left {
            c.walls.right_end
        } else {
            c.walls.left_end
        };
        own.is_some_and(|o| {
            o.right == right && o.g == *wall_pos && contig_name(o.contig) == *wall_chrom
        })
    };
    let voters: Vec<&Candidate> = cands.iter().copied().filter(|c| at_wall(c)).collect();
    // Fragments in cluster order, each with its tag and its junction-relative extent.
    let mut frag_of: HashMap<&[u8], usize> = HashMap::new();
    let mut frags: Vec<(String, i64, i64)> = Vec::new();
    let mut reads: Vec<ArmRead> = Vec::with_capacity(voters.len());
    for c in &voters {
        let wall = c.junction_index(k);
        let bases = if c.gene_left {
            c.seq.clone()
        } else {
            super::reads::revcomp(&c.seq)
        };
        let (lo, hi) = (-(wall as i64), bases.len() as i64 - wall as i64);
        let f = *frag_of.entry(c.qname.as_slice()).or_insert_with(|| {
            frags.push((String::new(), lo, hi));
            frags.len() - 1
        });
        let fr = &mut frags[f];
        if fr.0.is_empty() {
            fr.0 = c.umi.clone();
        }
        fr.1 = fr.1.min(lo);
        fr.2 = fr.2.max(hi);
        reads.push(ArmRead {
            bases,
            wall,
            molecule: f,
        });
    }
    let molecule_of = fragment_molecules(&frags);
    for r in &mut reads {
        r.molecule = molecule_of[r.molecule];
    }
    arm_vote(&reads)
}

/// Each fragment's molecule, numbered from 0: fragments carrying a molecule tag group by tag,
/// untagged ones by footprint (their junction-relative extents `(lo, hi)`, both ends within the
/// copy window, by the representative rule `footprint_diversity` counts with). `frags` is
/// `(tag, lo, hi)` per fragment, in a deterministic order.
fn fragment_molecules(frags: &[(String, i64, i64)]) -> Vec<usize> {
    let untagged: Vec<usize> = (0..frags.len())
        .filter(|&f| frags[f].0.is_empty())
        .collect();
    let fps: Vec<crate::fusion_junctions::MoleculeFootprint> = untagged
        .iter()
        .map(|&f| crate::fusion_junctions::MoleculeFootprint {
            lo: frags[f].1,
            hi: frags[f].2,
            plo: frags[f].1,
            phi: frags[f].2,
            umi: String::new(),
        })
        .collect();
    let (groups, _) = crate::fusion_junctions::footprint_group_ids(&fps);
    // Each untagged fragment's footprint representative (a fragment index).
    let mut foot_rep = vec![0usize; frags.len()];
    for (i, &f) in untagged.iter().enumerate() {
        foot_rep[f] = untagged[groups[i]];
    }
    let mut key_of: HashMap<(bool, String, usize), usize> = HashMap::new();
    let mut molecule_of = vec![0usize; frags.len()];
    for (f, (umi, _, _)) in frags.iter().enumerate() {
        let key = if umi.is_empty() {
            (false, String::new(), foot_rep[f])
        } else {
            (true, umi.clone(), 0)
        };
        let n = key_of.len();
        molecule_of[f] = *key_of.entry(key).or_insert(n);
    }
    molecule_of
}

/// The arm consensus of reads already anchored at their walls and grouped into molecules
/// (see [`arm_consensus`]).
///
/// Per molecule and position (distance from the wall, on each side): the base a strict majority
/// of the molecule's reads carry there, else no vote; the molecule COVERS the position when any
/// of its reads has an A/C/G/T there. Each side extends from the wall while at least
/// `ARM_MIN_MOLECULES` molecules cover the position, and stops at the first that falls short. The
/// base written is the one a strict majority of the covering molecules vote for, with at least
/// `ARM_MIN_MOLECULES` votes; otherwise `N` — an unresolved base (a heterozygous site, a split
/// vote) does not truncate the arm. `N`s at either outer end are trimmed. `None` with fewer than
/// `ARM_MIN_MOLECULES` molecules or with a side empty after trimming.
fn arm_vote(reads: &[ArmRead]) -> Option<ArmConsensus> {
    let code = |b: u8| -> Option<usize> {
        match b | 0x20 {
            b'a' => Some(0),
            b'c' => Some(1),
            b'g' => Some(2),
            b't' => Some(3),
            _ => None,
        }
    };
    let n_molecules = reads
        .iter()
        .map(|r| r.molecule)
        .collect::<HashSet<usize>>()
        .len();
    if n_molecules < ARM_MIN_MOLECULES {
        return None;
    }
    let mut order: Vec<usize> = (0..reads.len()).collect();
    order.sort_by_key(|&i| reads[i].molecule);
    // Per side (0 = gene, outward from the wall; 1 = foreign), per position: covering molecules
    // and per-base molecule votes.
    let mut cover: [Vec<u32>; 2] = [Vec::new(), Vec::new()];
    let mut votes: [Vec<[u32; 4]>; 2] = [Vec::new(), Vec::new()];
    let mut i = 0;
    while i < order.len() {
        let m = reads[order[i]].molecule;
        let j = i + order[i..]
            .iter()
            .take_while(|&&x| reads[x].molecule == m)
            .count();
        // This molecule's per-read base counts, per side and position.
        let mut own: [Vec<[u32; 4]>; 2] = [Vec::new(), Vec::new()];
        for &x in &order[i..j] {
            let r = &reads[x];
            for (p, &b) in r.bases.iter().enumerate() {
                let Some(bi) = code(b) else {
                    continue;
                };
                let (side, d) = if p < r.wall {
                    (0, r.wall - 1 - p)
                } else {
                    (1, p - r.wall)
                };
                if own[side].len() <= d {
                    own[side].resize(d + 1, [0; 4]);
                }
                own[side][d][bi] += 1;
            }
        }
        for side in 0..2 {
            if cover[side].len() < own[side].len() {
                cover[side].resize(own[side].len(), 0);
                votes[side].resize(own[side].len(), [0; 4]);
            }
            for (d, n) in own[side].iter().enumerate() {
                let total: u32 = n.iter().sum();
                if total == 0 {
                    continue;
                }
                cover[side][d] += 1;
                if let Some(bi) = (0..4).find(|&b| 2 * n[b] > total) {
                    votes[side][d][bi] += 1;
                }
            }
        }
        i = j;
    }
    let min = ARM_MIN_MOLECULES as u32;
    let side_calls = |side: usize| -> Vec<u8> {
        let mut out: Vec<u8> = cover[side]
            .iter()
            .zip(&votes[side])
            .take_while(|(c, _)| **c >= min)
            .map(
                |(c, v)| match (0..4).find(|&b| 2 * v[b] > *c && v[b] >= min) {
                    Some(b) => b"ACGT"[b],
                    None => b'N',
                },
            )
            .collect();
        while out.last() == Some(&b'N') {
            out.pop();
        }
        out
    };
    let (gene, foreign) = (side_calls(0), side_calls(1));
    if gene.is_empty() || foreign.is_empty() {
        return None;
    }
    let wall = gene.len();
    let mut seq: Vec<u8> = gene.into_iter().rev().collect();
    seq.extend(foreign);
    Some(ArmConsensus {
        seq,
        wall,
        molecules: n_molecules,
    })
}

/// Place a foreign consensus from the positions its sampled genome-unique k-mers have.
///
/// Every hit is `(offset in the consensus, reference position, strand agreement)`. Hits from
/// one locus are collinear: `pos - offset` is constant when the consensus reads the reference
/// forward, `pos + offset` when it reads it reversed. The modal `(chrom, strand, diagonal)`
/// within DIAG_SLOP is the placement; its hit count over all hits is the trust.
///
/// Geometry: the consensus is oriented with the junction-adjacent base at index 0 and the gene
/// conceptually to its left, so the foreign segment extends RIGHT of that base iff the
/// consensus reads the reference forward. A base at consensus offset `i` sits, on diagonal `d`,
/// at `d + i` (forward) or `d + k - 1 - i` (reverse), 0-based.
///
/// The boundary is the junction-side base of the FIRST PLACED k-mer, on that k-mer's own
/// diagonal: the first base the placement's k-mers vouch for. The bases before it are not
/// known to be the segment's: untemplated bases at the junction, or the bases before an indel,
/// are not reference sequence on this diagonal, and taking the diagonal's image of index 0
/// instead moved the boundary by their length (C6-007). `refine_boundary` then measures, against
/// the reference, how many of them the segment does spell.
fn kmer_place(
    foreign: &[u8],
    k: usize,
    hits: &HashMap<u64, Hit>,
    contig_name: &dyn Fn(u16) -> Option<String>,
    members: (usize, usize),
) -> Option<KmerPlace> {
    // (chrom, forward, diagonal, k-mer offset)
    let mut obs: Vec<(u16, bool, i64, u32)> = Vec::new();
    for (h, off, f_q) in kmer_iter_stranded(foreign, k) {
        let Some(hit) = hits.get(&h) else {
            continue;
        };
        let forward = f_q == hit.fwd;
        let d = if forward {
            hit.pos as i64 - off as i64
        } else {
            hit.pos as i64 + off as i64
        };
        obs.push((hit.chrom_id, forward, d, off as u32));
    }
    let md = modal_diagonal(&mut obs)?;
    let f0 = md.first_kmer as i64;
    // (the first placed k-mer's junction-side base, the diagonal's image of index 0), 0-based.
    let (anchor0, origin0) = if md.forward {
        (md.first_diag + f0, md.diag)
    } else {
        (md.first_diag + k as i64 - 1 - f0, md.diag + k as i64 - 1)
    };
    let chrom = contig_name(md.chrom_id)?;
    Some(KmerPlace {
        place: ForeignPlace {
            chrom,
            boundary: anchor0 + 1,
            extends_right: md.forward,
        },
        anchor: md.first_kmer as usize,
        untemplated_len: None,
        untemplated: Vec::new(),
        boundary_uncertain: 0,
        diagonal_origin: origin0 + 1,
        n_hits: md.n_hits,
        n_total: md.n_total,
        foreign_len: foreign.len(),
        n_aligned: members.0,
        n_members: members.1,
        trusted: md.trusted(),
    })
}

/// A cluster's foreign consensus placed (`kmer_place`) and its boundary measured against the
/// reference (`refine_boundary`). `window` reads the reference as `refine_boundary`'s does.
fn place_foreign(
    foreign: &[u8],
    ties: &[u8],
    k: usize,
    hits: &HashMap<u64, Hit>,
    contig_name: &dyn Fn(u16) -> Option<String>,
    members: (usize, usize),
    window: &mut dyn FnMut(&str, i64, usize) -> Option<Vec<u8>>,
) -> Option<KmerPlace> {
    let mut kp = kmer_place(foreign, k, hits, contig_name, members)?;
    refine_boundary(&mut kp, foreign, ties, k, window);
    Some(kp)
}

/// C6-007: a placed consensus's foreign boundary, measured against the reference.
///
/// **Rule.** The foreign boundary is the first base past the gene wall that the placed locus's
/// reference spells along the placed diagonal; the consensus bases between the wall and it are
/// `untemplated_len`. It is the change point between "untemplated" (any base, 1/4) and "the
/// partner's reference" (a base it explains matches with probability 0.99) that the named
/// route's `segment` takes for a named tail, by the same scores (`kmer_wall`'s), found by
/// `kmer_wall::spelled_from`: the walk runs from the end of the first placed k-mer (an exact
/// genome-unique match) back to the consensus's first base, and takes the indel shifts the gene
/// wall's walk takes, so an indel between the junction and the first placed k-mer shifts the
/// diagonal instead of being called untemplated. The gene's half of `segment`'s segmentation
/// (gene, then untemplated, then partner) is the wall itself: consensus index 0 is the first base
/// past the members' k-mer wall, the gene's own change point, so the gene's continuation explains
/// no base past it better than chance; bases both references spell (microhomology) lie at or
/// before the wall, go to the gene as in `segment`, and `straddle_junction` discloses them.
///
/// **Fallback.** When the reference cannot be compared over the bases the walk judges (the
/// contig is not in `--reference`, a base there is not A/C/G/T, or the reference does not spell
/// the placed k-mer itself), the boundary stays the first placed k-mer's junction-side base
/// (`kmer_place`) and `untemplated_len` stays `None`: k-mer-anchored, never extrapolated.
///
/// **An `N` is no observation** (audit 8 G1-1; Mark: B). The walk scores an `N` 0, so an `N` the
/// consensus wrote right before the first spelled base (no strict majority of molecules there)
/// would be counted as an untemplated base, moving the boundary one base along the segment and
/// writing `N` into the VCF `ALT`. Each such `N`, from the first spelled base back toward the
/// wall, is settled from the votes (`ties`, `foreign_consensus`): when the base the reference
/// puts there is one of the most-voted ones, it is the segment's; otherwise it is still given to
/// the segment (an unknown base is never written as inserted sequence) and `boundary_uncertain`
/// counts it, for the VCF's `CIPOS`.
///
/// `window(chrom, pos, len)` reads `len` reference bases from 0-based `pos` (`N` off the contig,
/// `None` when the contig is unknown).
fn refine_boundary(
    kp: &mut KmerPlace,
    foreign: &[u8],
    ties: &[u8],
    k: usize,
    window: &mut dyn FnMut(&str, i64, usize) -> Option<Vec<u8>>,
) {
    let f0 = kp.anchor;
    if f0 == 0 {
        // The first placed k-mer starts at the wall: its exact match spells the first base.
        kp.untemplated_len = Some(0);
        kp.untemplated.clear();
        return;
    }
    let end = f0 + k;
    let Some(seq) = foreign.get(..end) else {
        return;
    };
    let fwd = kp.place.extends_right;
    let a0 = kp.place.boundary - 1;
    // 0-based reference position of virtual offset `v` on the first placed k-mer's diagonal.
    let at = |v: i64| -> i64 {
        if fwd {
            a0 + (v - f0 as i64)
        } else {
            a0 - (v - f0 as i64)
        }
    };
    // Every base the walk can ask for: the sequence's offsets, shifted by up to the walk's slop.
    let slop = kmer_wall::DIAG_SLOP;
    let (p, q) = (at(-slop), at(end as i64 - 1 + slop));
    let lo = p.min(q);
    let Some(win) = window(&kp.place.chrom, lo, (p.max(q) - lo + 1) as usize) else {
        return;
    };
    let base = |v: i64| -> u8 {
        let b = win.get((at(v) - lo) as usize).copied().unwrap_or(b'N');
        if fwd {
            b
        } else {
            kmer_wall::complement(b)
        }
    };
    if (0..end as i64).any(|v| !matches!(base(v), b'A' | b'C' | b'G' | b'T')) {
        return;
    }
    let (mut f, sh) = kmer_wall::spelled_from(seq, &mut |v| base(v));
    if f > f0 {
        return; // the reference does not spell the placed k-mer: not a measurement
    }
    // Undecided bases before the first spelled one (G1-1): the segment's, settled by the votes
    // when the reference's base is among the most-voted, disclosed as uncertainty otherwise.
    let mut uncertain = 0;
    while f > 0 && seq[f - 1] == b'N' {
        let i = f - 1;
        let voted = ties.get(i).copied().unwrap_or(0);
        let r = base(i as i64 - sh);
        let settled = b"ACGT"
            .iter()
            .position(|&b| b == r)
            .is_some_and(|b| voted & (1 << b) != 0);
        if !settled {
            uncertain += 1;
        }
        f = i;
    }
    // The first spelled base sits at virtual offset `f - sh` on the k-mer's diagonal.
    let d = f as i64 - sh - f0 as i64;
    kp.place.boundary += if fwd { d } else { -d };
    kp.untemplated_len = Some(f);
    kp.untemplated = seq[..f].to_vec();
    kp.boundary_uncertain = uncertain;
}

/// The modal diagonal of a sequence's k-mer placements (`modal_diagonal`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct ModalDiag {
    pub(crate) chrom_id: u16,
    /// The sequence reads the reference forward on this diagonal.
    pub(crate) forward: bool,
    /// The median diagonal of the observations within DIAG_SLOP of the modal one.
    pub(crate) diag: i64,
    /// Distinct k-mers of the sequence on the modal diagonal / with any observation at all.
    pub(crate) n_hits: usize,
    pub(crate) n_total: usize,
    /// Smallest and largest k-mer offset on the modal diagonal.
    pub(crate) first_kmer: u32,
    pub(crate) last_kmer: u32,
    /// The diagonal the `first_kmer` observation itself lies on (of several at that offset, a
    /// multi-copy k-mer's, the one nearest `diag`, then the lower): exact for that k-mer, where
    /// `diag` is a median over the window.
    pub(crate) first_diag: i64,
}

impl ModalDiag {
    /// Clears PLACE_MIN_KMER_HITS and PLACE_MIN_KMER_SHARE_PER.
    pub(crate) fn trusted(&self) -> bool {
        self.n_hits >= PLACE_MIN_KMER_HITS
            && self.n_hits * 100 >= self.n_total * PLACE_MIN_KMER_SHARE_PER
    }
}

/// The placement rule of the k-mer route, on observations `(chrom, forward, diagonal, k-mer
/// offset)`: a k-mer at `offset` seen at reference position `pos` lies on diagonal
/// `pos - offset` when the sequence reads the reference forward, `pos + offset` when reversed.
/// The modal `(chrom, strand, diagonal)` is the observation with the most distinct k-mers within
/// DIAG_SLOP of it on its own chrom/strand (ties to the smallest (chrom, strand, diagonal), for
/// determinism); its share is those k-mers over every k-mer observed anywhere.
///
/// A genome-unique k-mer has one observation, so this is a vote of k-mers. A k-mer with several
/// observations (a multi-copy k-mer, e.g. one looked up in the panel's gene bodies) votes on
/// each of its diagonals but counts once per diagonal and once in the total: the share stays
/// "the sequence's k-mers that agree with this locus".
pub(crate) fn modal_diagonal(obs: &mut [(u16, bool, i64, u32)]) -> Option<ModalDiag> {
    if obs.is_empty() {
        return None;
    }
    obs.sort_unstable();
    let n_total = obs.iter().map(|o| o.3).collect::<HashSet<u32>>().len();
    // Centred windows [d - SLOP, d + SLOP] per (chrom, strand) group, by two pointers over the
    // sorted diagonals, counting distinct k-mers in the window.
    let mut best: Option<(usize, usize)> = None; // (distinct k-mers, anchor index)
    let mut gs = 0usize;
    while gs < obs.len() {
        let key = (obs[gs].0, obs[gs].1);
        let ge = gs + obs[gs..].iter().take_while(|o| (o.0, o.1) == key).count();
        let (mut lo, mut hi) = (gs, gs);
        let mut cnt: HashMap<u32, usize> = HashMap::new();
        for i in gs..ge {
            let d = obs[i].2;
            while hi < ge && obs[hi].2 <= d + DIAG_SLOP {
                *cnt.entry(obs[hi].3).or_insert(0) += 1;
                hi += 1;
            }
            while obs[lo].2 < d - DIAG_SLOP {
                if let Some(e) = cnt.get_mut(&obs[lo].3) {
                    *e -= 1;
                    if *e == 0 {
                        cnt.remove(&obs[lo].3);
                    }
                }
                lo += 1;
            }
            if best.is_none_or(|(bn, _)| cnt.len() > bn) {
                best = Some((cnt.len(), i));
            }
        }
        gs = ge;
    }
    let (n_hits, anchor) = best?;
    let (chrom_id, forward, d0, _) = obs[anchor];
    let window: Vec<&(u16, bool, i64, u32)> = obs
        .iter()
        .filter(|&&(c, f, d, _)| c == chrom_id && f == forward && (d - d0).abs() <= DIAG_SLOP)
        .collect();
    let mut ds: Vec<i64> = window.iter().map(|o| o.2).collect();
    let diag = median(&mut ds)?;
    let first_kmer = window.iter().map(|o| o.3).min()?;
    let first_diag = window
        .iter()
        .filter(|o| o.3 == first_kmer)
        .map(|o| o.2)
        .min_by_key(|&d| ((d - diag).abs(), d))?;
    Some(ModalDiag {
        chrom_id,
        forward,
        diag,
        n_hits,
        n_total,
        first_kmer,
        last_kmer: window.iter().map(|o| o.3).max()?,
        first_diag,
    })
}

/// Cap, chain and write the reduced breakend set — the back half of `run`.
fn reduce_and_chain<HS: std::hash::BuildHasher + Sync>(
    mut breakends: Vec<Breakend>,
    index: &FusionIndex<HS>,
    params: &BreakendParams,
    sample_id: &str,
    output: Option<&std::path::Path>,
    reference: Option<&std::path::Path>,
    k: usize,
) -> Result<BreakendReport> {
    // ---- per-gene cap: only each gene's strongest breakends may chain ----------
    // Deep genes carry a floor-clearing residue of ligation-chimera clusters (a few
    // molecules each, one junction each, scattered foreign partners) that no
    // within-sample gate can separate from a diluted real junction — that residue
    // is the recurrence filter's job. What a CAP can do is bound the random-pairing
    // surface: each gene enters chaining with at most `max_per_gene` eligible
    // breakends, ranked by support (independent molecules; ties keep output order, which
    // is deterministic). The mate-corroboration and SA-depth tie-breaks this used to have
    // were the aligner's and are gone with it.
    // A rank, not a veto: an all-or-nothing exclusion would throw away a
    // gene's deep junction because a crowd of few-molecule crumbs stood next to it. Repeat-family blocks (hundreds of molecules, a few clipped
    // reads) do not compete here: `wall_is_consensus` has already excluded them,
    // which is the right place — ranking by wall-clipped reads instead would demote a
    // thin real arm with only one clipped read below the crumbs.
    // A bridge is a claim about two junction COORDINATES, so an arm must have both ends: a
    // foreign placement and a gene-side wall. An arm with no wall has no member whose gene
    // sequence stops at a common base (a repeat-family gene block), so the gene end of its
    // junction is nowhere — it cannot be reported as a junction and it cannot chain. A true
    // bridge's arms both cross real junctions, so both are walled. Excluding wall-less arms also
    // shrinks the pairing surface a chance bridge needs. A wall only a small fraction of a
    // cluster's reads have is the same absence (see `WALL_MIN_SUPPORT_PER`): such clusters are a
    // large share of the eligible surface, and exactly the material a chance bridge is built from.
    let eligible = |be: &Breakend| {
        be.passes(params.min_fragments)
            && be.place.is_some()
            && be.wall_is_consensus()
            && be.panel_overlap.is_none()
            && !be.local
    };
    let mut ranked: HashMap<u32, Vec<usize>> = HashMap::new();
    for (i, be) in breakends.iter().enumerate() {
        if eligible(be) {
            ranked.entry(be.gene_idx).or_default().push(i);
        }
    }
    let mut capped: HashSet<usize> = HashSet::new();
    if params.max_per_gene > 0 {
        for idxs in ranked.values_mut() {
            idxs.sort_by_key(|&i| (std::cmp::Reverse(breakends[i].n_molecules), i));
            for &i in idxs.iter().skip(params.max_per_gene) {
                capped.insert(i);
            }
        }
    }

    // ---- B5: chaining ----------------------------------------------------------
    // Candidate bridges among each gene's top eligible breakends, different genes,
    // bracketing geometry; greedy by (min support desc, span asc), each breakend
    // used once.
    let capped = capped;
    // Chaining demands the arm floor on top of eligibility — a bridge is a stronger
    // claim than a lone breakend, so both arms must clear `bridge_min_arm_molecules`.
    let chainable = |be_idx: usize| {
        eligible(&breakends[be_idx])
            && !capped.contains(&be_idx)
            && breakends[be_idx].n_molecules >= params.bridge_min_arm_molecules
    };
    struct Proposal {
        /// 0 = both arms placed themselves; 1 = one arm placed by sequence in its partner's
        /// window (B5c). Self-placed bridges are settled first, so a partner-placed arm can
        /// never displace an arm that placed itself.
        rank: u8,
        support: usize,
        distance: i64,
        i: usize,
        j: usize,
        bracket: Bracket,
        chrom: String,
        /// (arm index, its sequence placement, match length) when rank 1.
        corroborated: Option<(usize, ForeignPlace, usize)>,
    }
    let mut proposals: Vec<Proposal> = Vec::new();
    for i in 0..breakends.len() {
        if !chainable(i) {
            continue;
        }
        for j in i + 1..breakends.len() {
            if !chainable(j) || breakends[i].gene_idx == breakends[j].gene_idx {
                continue;
            }
            let (pa, pb) = (
                breakends[i].place.as_ref().expect("chainable"),
                breakends[j].place.as_ref().expect("chainable"),
            );
            if let Some(bracket) = bracket(pa, pb, params.bridge_max_span) {
                let support = breakends[i].n_molecules.min(breakends[j].n_molecules);
                proposals.push(Proposal {
                    rank: 0,
                    support,
                    distance: bracket.distance(),
                    i,
                    j,
                    bracket,
                    chrom: pa.chrom.clone(),
                    corroborated: None,
                });
            }
        }
    }

    let in_panel = |p: &ForeignPlace| {
        (0..index.gene_names.len()).any(|g| {
            index.gene_chroms[g] == p.chrom
                && index.has_strand
                && p.boundary >= index.gene_tx_start[g] - PANEL_OVERLAP_PAD
                && p.boundary <= index.gene_tx_end[g] + PANEL_OVERLAP_PAD
        })
    };

    // ---- B5c: sequence-corroborated placement ---------------------------------
    // An arm can end up unplaced beside a trusted partner: its foreign consensus is too
    // short, or its k-mers do not vote for one locus. The arm still carries its straddle
    // sequence, whose foreign end is the first (up to k-1) bases of the inserted segment
    // as read in the junction reads. The partner's trusted placement says where that segment
    // lies to within `bridge_max_span`; so ask the reference directly whether the
    // straddle's foreign end occurs, exactly once, inside that window, on either
    // strand. A hit gives the foreign boundary AND the direction the segment extends
    // (from which strand matched and which end of the straddle is foreign), and it
    // must then pass the same bracketing, facing and panel tests as any bridge.
    //
    // The case it is written for: at low input, an arm sits at the true wall with a few
    // molecules and too little foreign sequence to place itself, while its straddle carries
    // an exact match of twenty-odd bases at the insert's edge. Its own floor
    // (`bridge_min_verified_arm_molecules`) is separate because the evidence is of a
    // different kind. Settled after the self-placed bridges (rank 1).
    //
    // OFF by default (`bridge_min_verified_arm_molecules` = 0). Run as a general search it
    // is not safe: it also places background arms - large clusters
    // whose straddles are poly-A, tetranucleotide repeat or
    // Alu fragment, matching once in a wide window by chance. It would need a
    // sequence-complexity gate before any default.
    if let (Some(fa_path), true) = (reference, params.bridge_min_verified_arm_molecules > 0) {
        let mut fa: Option<crate::build_fusion_index::IndexedFasta> = None;
        for i in 0..breakends.len() {
            if !chainable(i) {
                continue;
            }
            let pa = breakends[i].place.clone().expect("chainable");
            let mut window: Option<(i64, Vec<u8>)> = None;
            for j in 0..breakends.len() {
                let bj = &breakends[j];
                if i == j
                    || bj.gene_idx == breakends[i].gene_idx
                    || eligible(bj)
                    || !bj.passes(params.min_fragments)
                    || bj.n_molecules < params.bridge_min_verified_arm_molecules
                    || !bj.wall_is_consensus()
                    || bj.straddle_seq.len() <= PARTNER_SEQ_MIN_MATCH
                {
                    continue;
                }
                if window.is_none() {
                    let reader = match fa.as_mut() {
                        Some(r) => r,
                        None => fa.insert(
                            crate::build_fusion_index::IndexedFasta::open(fa_path)
                                .context("breakends: opening --reference for B5c")?,
                        ),
                    };
                    let pad = params.bridge_max_span + BRACKET_TOLERANCE;
                    let lo = (pa.boundary - pad).max(1);
                    let hi = pa.boundary + pad;
                    let mut seq = reader
                        .fetch(&pa.chrom, (lo - 1) as usize, (hi - 1) as usize)
                        .with_context(|| format!("breakends: B5c window {}:{lo}-{hi}", pa.chrom))?;
                    seq.make_ascii_uppercase();
                    window = Some((lo, seq));
                }
                let (lo, win) = window.as_ref().expect("set above");
                let Some((p, matched)) = place_by_sequence(
                    &bj.straddle_seq,
                    bj.straddle_gene_left,
                    &pa.chrom,
                    *lo,
                    win,
                    k.saturating_sub(1),
                ) else {
                    continue;
                };
                if in_panel(&p) {
                    continue;
                }
                if let Some(bracket) = bracket(&pa, &p, params.bridge_max_span) {
                    proposals.push(Proposal {
                        rank: 1,
                        support: breakends[i].n_molecules.min(bj.n_molecules),
                        distance: bracket.distance(),
                        i,
                        j,
                        bracket,
                        chrom: pa.chrom.clone(),
                        corroborated: Some((j, p, matched)),
                    });
                }
            }
        }
    }
    proposals.sort_by(|a, b| {
        (a.rank, std::cmp::Reverse(a.support), a.distance, a.i, a.j).cmp(&(
            b.rank,
            std::cmp::Reverse(b.support),
            b.distance,
            b.i,
            b.j,
        ))
    });
    let mut used: HashSet<usize> = HashSet::new();
    let mut bridges: Vec<Bridge> = Vec::new();
    for pr in proposals {
        if used.contains(&pr.i) || used.contains(&pr.j) {
            continue;
        }
        used.insert(pr.i);
        used.insert(pr.j);
        if let Some((k, p, matched)) = pr.corroborated {
            // The arm's own verdict becomes PASS: it is placed, at the partner's
            // segment, its self-placement (if any) was the local/panel one, and only an arm
            // with a consensus wall is a candidate here (docs audit A3-21).
            let be = &mut breakends[k];
            be.place = Some(p);
            be.placed_by_sequence = true;
            // The matched piece is the straddle's foreign end, extended toward the gene while
            // the reference agreed: exactly the bases the foreign locus spells.
            be.foreign_from = be.straddle_seq.len().checked_sub(matched);
            be.panel_overlap = None;
            be.local = false;
        }
        let (start, end) = pr.bracket.interval();
        bridges.push(Bridge {
            a: pr.i,
            b: pr.j,
            chrom: pr.chrom,
            start,
            end,
            span: pr.bracket.span(),
        });
    }

    // ---- output -----------------------------------------------------------------
    let bridge_of: HashMap<usize, usize> = bridges
        .iter()
        .enumerate()
        .flat_map(|(bi, br)| [(br.a, bi), (br.b, bi)])
        .collect();

    if let Some(path) = output {
        use std::io::Write;
        let mut w = crate::out_file::OutFile::create(path).with_context(|| {
            format!("failed to create fusion breakends TSV: {}", path.display())
        })?;
        writeln!(
            w,
            "row_type\tsample_id\tid\tgene\tgene_wall_chrom\tgene_wall_pos\tn_walled\t\
             junction_side\tn_fragments\tn_molecules\tmax_straddle_kmers\t\
             foreign_chrom\tforeign_boundary\tforeign_extends\tn_sa_placed\t\
             n_mate_corroborated\tpanel_overlap\tverdict\tbridge_id\t\
             breakend_ids\tbridge_span\tstraddle_seq\tplacement\t\
             kmer_chrom\tkmer_boundary\tkmer_extends\tn_kmer_hits\tn_kmer_total\tforeign_len\t\
             kmer_members\tstraddle_junction\tuntemplated_len\tarm_seq\tarm_wall\tarm_junction\tarm_voting_umis\t\
             straddle_source\tn_wall_molecules\tn_cluster_molecules"
        )?;
        let na = "NA".to_string();
        // Sub-floor clusters are overwhelmingly read-end error families and stray
        // chimeric molecules — hundreds of thousands of rows on a deep BAM. They are
        // counted in the log, not written: a disclosure surface nobody can open is
        // not disclosing anything.
        let n_lowfrag = breakends
            .iter()
            .filter(|be| !be.passes(params.min_fragments))
            .count();
        if n_lowfrag > 0 {
            info!(
                n_lowfrag,
                floor = params.min_fragments,
                "breakends: sub-floor clusters counted but not written"
            );
        }
        for (i, be) in breakends.iter().enumerate() {
            if !be.passes(params.min_fragments) {
                continue;
            }
            let verdict = be.verdict(params.min_fragments, capped.contains(&i));
            let (wc, wp) = be
                .wall
                .as_ref()
                .map(|(c, p)| (c.clone(), p.to_string()))
                .unwrap_or((na.clone(), na.clone()));
            let (fc, fp, fx) = be
                .place
                .as_ref()
                .map(|p| {
                    (
                        p.chrom.clone(),
                        p.boundary.to_string(),
                        if p.extends_right { "right" } else { "left" }.to_string(),
                    )
                })
                .unwrap_or((na.clone(), na.clone(), na.clone()));
            let (kc, kb, kx, kh, kt, kl, km) = match &be.kmer {
                Some(kp) => (
                    kp.place.chrom.clone(),
                    kp.place.boundary.to_string(),
                    if kp.place.extends_right {
                        "right"
                    } else {
                        "left"
                    }
                    .to_string(),
                    kp.n_hits.to_string(),
                    kp.n_total.to_string(),
                    kp.foreign_len.to_string(),
                    format!("{}/{}", kp.n_aligned, kp.n_members),
                ),
                None => (
                    na.clone(),
                    na.clone(),
                    na.clone(),
                    na.clone(),
                    na.clone(),
                    na.clone(),
                    na.clone(),
                ),
            };
            let (arm_seq, arm_wall, arm_junction, arm_voting_umis) = match be.arm_columns() {
                Some((s, w, j, m)) => (
                    s,
                    w.to_string(),
                    crate::fusion_junctions::fmt_interval(j),
                    m.to_string(),
                ),
                None => (na.clone(), na.clone(), na.clone(), na.clone()),
            };
            // n_sa_placed and n_mate_corroborated (columns 15-16) are NA: they counted the
            // aligner's SA entries and mate coordinates, which nothing reads any more. Kept as
            // columns for one release so positional readers do not shift (docs/OUTPUTS.md).
            writeln!(
                w,
                "breakend\t{sample_id}\tBE{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\tNA\tNA\t{}\t{}\t{}\tNA\tNA\t{}\t{}\t{kc}\t{kb}\t{kx}\t{kh}\t{kt}\t{kl}\t{km}\t{}\t{}\t{arm_seq}\t{arm_wall}\t{arm_junction}\t{arm_voting_umis}\t{}\t{}\t{}",
                i + 1,
                index.gene_names[be.gene_idx as usize],
                wc,
                wp,
                be.n_walled,
                side_label(be.junction_right),
                be.n_fragments,
                be.n_molecules,
                be.max_straddle,
                fc,
                fp,
                fx,
                be.panel_overlap.as_deref().unwrap_or("NA"),
                verdict,
                bridge_of
                    .get(&i)
                    .map(|b| format!("BR{}", b + 1))
                    .unwrap_or_else(|| "NA".into()),
                be.straddle_seq,
                be.placement(),
                crate::fusion_junctions::fmt_interval(be.straddle_junction()),
                // The k-mer route's measurement, beside `kmer_boundary` (NA k-mer-anchored).
                be.kmer
                    .as_ref()
                    .and_then(|kp| kp.untemplated_len)
                    .map_or_else(|| na.clone(), |u| u.to_string()),
                be.straddle_source,
                be.n_wall_molecules,
                be.n_cluster_molecules,
            )?;
        }
        // Bridged rows: the fusion claim. `gene` is A::B; the bridge interval lands
        // in the foreign_* columns (it IS the bridging segment); the support columns
        // carry the MINIMUM of the two junctions' counts — the claim is only as
        // strong as its weaker half. Per-half detail lives on the breakend rows.
        for (bi, br) in bridges.iter().enumerate() {
            // Canonical arm order, so the gene label is stable across samples.
            let (ia, ib) = br.arms(&breakends);
            let (ga, gb) = (&breakends[ia], &breakends[ib]);
            writeln!(
                w,
                "bridged\t{sample_id}\tBR{}\t{}::{}\tNA\tNA\tNA\tNA\t{}\t{}\tNA\t{}\t{}\tNA\tNA\tNA\tNA\tPASS\tBR{}\tBE{}+BE{}\t{}\tNA\t{}\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA",
                bi + 1,
                index.gene_names[ga.gene_idx as usize],
                index.gene_names[gb.gene_idx as usize],
                ga.n_fragments.min(gb.n_fragments),
                ga.n_molecules.min(gb.n_molecules),
                br.chrom,
                br.start,
                bi + 1,
                ia + 1,
                ib + 1,
                br.span,
                if ga.placed_by_sequence || gb.placed_by_sequence {
                    "partner-seq"
                } else {
                    "kmer"
                },
            )?;
        }
        w.commit().context("failed to write fusion breakends TSV")?;
        info!(output = %path.display(), "fusion breakends TSV written");
    }

    Ok(BreakendReport {
        breakends,
        bridges,
        capped,
        bridge_of,
        min_fragments: params.min_fragments,
        bridge_max_span: params.bridge_max_span,
        // Set by `run`, which did the clustering.
        n_error_merged: 0,
    })
}

/// Merge the reads behind the written breakends into the evidence BAM, so a re-run
/// over the (small) evidence BAM reproduces the breakend calls without the full-BAM
/// sweep, and tag every record of the BAM with its breakend membership.
///
/// Membership is the union of every WRITTEN breakend's member fragments (those above
/// the floor — PASS and the disqualified-but-disclosed alike, so the evidence BAM
/// reproduces the whole written TSV, not just the bridges), then the named breakends'
/// member fragments. One targeted pass over the source BAM pulls both mates of each member
/// qname (the straddle-bearing read AND its mate, which the re-run needs for placement),
/// skipping only secondary/supplementary/duplicate records — exactly the reads the B1 sweep
/// admits. A pulled record is added only where the evidence BAM has no record for its
/// (qname, first/second-in-pair) slot yet (a member fragment whose mate the second pass already
/// wrote is not duplicated; pass 1 never wrote one, since breakend and named members exclude the
/// fragments pass 1 counted); it is copied without the input's evidence tags
/// (`reads::EVIDENCE_TAGS`).
///
/// `BK` is then set on EVERY record of the merged BAM from the membership alone, whichever step
/// wrote the record: `BK:Z:BE<n> [BR<m>] <gene>` (the breakend, the bridge it chained into if
/// any, its gene) or `BK:Z:NB<n> <gene>` (a named breakend), and no `BK` on a record of no
/// member fragment. So a member the second pass recruited carries `XC` and `BK`, its two mates
/// carry the same `BK`, and `BK` does not move when recruitment does.
pub(crate) fn write_evidence<HS: std::hash::BuildHasher + Sync>(
    bam_path: &std::path::Path,
    reference: Option<&std::path::Path>,
    reads_output: &std::path::Path,
    report: Option<&BreakendReport>,
    index: &FusionIndex<HS>,
    named: &[(Vec<u8>, String)],
    policy: crate::read_policy::ReadPolicy,
) -> Result<usize> {
    let tag_of = evidence_membership(report, index, named);
    if tag_of.is_empty() {
        // No member fragment: no record carries BK (every step strips the input's).
        return Ok(0);
    }

    // Targeted pass: collect both mates of each member qname.
    let mut reader = crate::reads_input::open_serial(bam_path, reference)
        .with_context(|| format!("breakend evidence: failed to open {}", bam_path.display()))?;
    let mut new_records: Vec<bam::Record> = Vec::new();
    let mut record = bam::Record::new();
    while let Some(r) = reader.read(&mut record) {
        r.context("breakend evidence: error reading BAM record")?;
        if !policy.is_calling_read(record.flags()) {
            continue;
        }
        if !tag_of.contains_key(record.qname()) {
            continue;
        }
        let mut rec = record.clone();
        super::reads::strip_evidence_tags(&mut rec);
        new_records.push(rec);
    }

    // Append to the existing evidence BAM, dedup by (qname, mate-bit), re-sort, tag,
    // re-index — the same buffer-and-rewrite the second pass uses.
    let tmp = reads_output.with_extension("bam.be_tmp");
    let n = {
        // This run's own evidence BAM: always BAM, so no reference.
        let mut existing = crate::reads_input::open(reads_output, None).with_context(|| {
            format!("failed to re-open evidence BAM {}", reads_output.display())
        })?;
        // The header as this run wrote it, `@PG` included: a rewrite within the run adds none.
        let header = bam::Header::from_template(existing.header());
        let mut writer = bam::Writer::from_path(&tmp, &header, bam::Format::Bam)
            .context("failed to create merged evidence BAM")?;
        crate::reads_input::add_write_threads(&mut writer, &tmp)?;
        let mate_bit = |r: &bam::Record| r.flags() & 0xc0;
        let mut seen: HashSet<(Vec<u8>, u16)> = HashSet::new();
        let mut all: Vec<bam::Record> = Vec::new();
        let mut rec2 = bam::Record::new();
        while let Some(r) = existing.read(&mut rec2) {
            r.context("error reading evidence BAM")?;
            seen.insert((rec2.qname().to_vec(), mate_bit(&rec2)));
            all.push(rec2.clone());
        }
        for rec in new_records {
            if seen.insert((rec.qname().to_vec(), mate_bit(&rec))) {
                all.push(rec);
            }
        }
        let sortpos = |r: &bam::Record| -> (u32, i64) {
            if r.tid() < 0 {
                (u32::MAX, r.pos())
            } else {
                (r.tid() as u32, r.pos())
            }
        };
        all.sort_by_key(sortpos);
        // BK from membership, on every record, whichever step wrote it.
        for rec in all.iter_mut() {
            while rec.remove_aux(b"BK").is_ok() {}
            if let Some(tag) = tag_of.get(rec.qname()) {
                rec.push_aux(b"BK", bam::record::Aux::String(tag))
                    .context("failed to tag breakend evidence record (BK)")?;
            }
        }
        let n = all.len();
        for rec in &all {
            writer
                .write(rec)
                .context("failed to write merged evidence BAM")?;
        }
        crate::out_file::close_bam(writer, &tmp, "merged evidence BAM")?;
        n
    };
    std::fs::rename(&tmp, reads_output).context("failed to replace evidence BAM")?;
    bam::index::build(reads_output, None, bam::index::Type::Bai, 0)
        .with_context(|| format!("failed to re-index {}", reads_output.display()))?;
    Ok(n)
}

/// The evidence BAM's breakend membership: qname -> its `BK` value. Written breakends first,
/// strongest first (a qname shared by two breakends takes the stronger's tag — deterministic,
/// `breakends` is pre-sorted), then the named breakends' member fragments (`NB<n> <gene>`), so
/// a re-run over the evidence BAM sees every read the naming path used. First match wins.
fn evidence_membership<'a, HS: std::hash::BuildHasher + Sync>(
    report: Option<&'a BreakendReport>,
    index: &FusionIndex<HS>,
    named: &'a [(Vec<u8>, String)],
) -> HashMap<&'a [u8], String> {
    let mut tag_of: HashMap<&[u8], String> = HashMap::new();
    if let Some(report) = report {
        for (i, be) in report.written() {
            let tag = match report.bridge_of.get(&i) {
                Some(&b) => format!(
                    "BE{} BR{} {}",
                    i + 1,
                    b + 1,
                    index.gene_names[be.gene_idx as usize]
                ),
                None => format!("BE{} {}", i + 1, index.gene_names[be.gene_idx as usize]),
            };
            for qn in &be.members {
                tag_of.entry(qn.as_slice()).or_insert_with(|| tag.clone());
            }
        }
    }
    for (qn, tag) in named {
        tag_of.entry(qn.as_slice()).or_insert_with(|| tag.clone());
    }
    tag_of
}

/// Build the HTML report's breakend + bridge rows from a finished `BreakendReport`.
/// Emit-only projection: the verdicts and coordinates come straight from the report,
/// so the HTML cannot disagree with the TSV.
/// The bridged fusions as the call rows (calls parquet and TSV) carry them: `BR<n>` in chaining
/// order, canonical arms, and the weaker arm's support, exactly as the breakends TSV's bridged
/// rows state them.
pub(crate) fn call_rows(report: &BreakendReport) -> Vec<super::emit::BridgedCallRow> {
    report
        .bridges
        .iter()
        .enumerate()
        .map(|(bi, br)| {
            let (ia, ib) = br.arms(&report.breakends);
            let (ga, gb) = (&report.breakends[ia], &report.breakends[ib]);
            super::emit::BridgedCallRow {
                id: format!("BR{}", bi + 1),
                pair_key: (ga.gene_idx, gb.gene_idx),
                n_fragments: ga.n_fragments.min(gb.n_fragments),
                n_molecules: ga.n_molecules.min(gb.n_molecules),
                span: br.span,
            }
        })
        .collect()
}

pub(crate) fn report_entries<HS: std::hash::BuildHasher + Sync>(
    report: &BreakendReport,
    index: &FusionIndex<HS>,
) -> (
    Vec<crate::fusion_report::BreakendEntry>,
    Vec<crate::fusion_report::BridgeEntry>,
) {
    let wall_str = |be: &Breakend| be.wall.as_ref().map(|(c, p)| format!("{c}:{p}"));
    // The report shows the real single-gene junctions (PASS) and the bridges; the
    // disqualified-but-disclosed rows (panel-overlap, unplaced, local, gene-capped)
    // are hundreds on a deep sample and belong in the TSV audit, not a summary.
    let mut bes = Vec::new();
    for (i, be) in report.written() {
        let verdict = be.verdict(report.min_fragments, report.capped.contains(&i));
        if verdict != "PASS" {
            continue;
        }
        bes.push(crate::fusion_report::BreakendEntry {
            id: format!("BE{}", i + 1),
            gene: index.gene_names[be.gene_idx as usize].clone(),
            gene_wall: wall_str(be),
            junction_side: side_label(be.junction_right).to_string(),
            n_fragments: be.n_fragments,
            n_molecules: be.n_molecules,
            max_straddle: be.max_straddle,
            foreign: be
                .place
                .as_ref()
                .map(|p| format!("{}:{}", p.chrom, p.boundary)),
            foreign_extends: be
                .place
                .as_ref()
                .map(|p| if p.extends_right { "right" } else { "left" }.to_string()),
            placement: be.placement().to_string(),
            verdict: verdict.to_string(),
            bridge_id: report.bridge_of.get(&i).map(|b| format!("BR{}", b + 1)),
            straddle_seq: be.straddle_seq.clone(),
        });
    }
    let bridges = report
        .bridges
        .iter()
        .enumerate()
        .map(|(bi, br)| {
            let (ia, ib) = br.arms(&report.breakends);
            let (ga, gb) = (&report.breakends[ia], &report.breakends[ib]);
            let (be_a, be_b) = (format!("BE{}", ia + 1), format!("BE{}", ib + 1));
            let (name_a, name_b) = (
                &index.gene_names[ga.gene_idx as usize],
                &index.gene_names[gb.gene_idx as usize],
            );
            let arm =
                |id: &str, gene: &str, be: &Breakend| crate::fusion_report::BridgeObservedArm {
                    breakend: id.to_string(),
                    gene: gene.to_string(),
                    n_molecules: be.n_molecules,
                    junction: wall_str(be),
                    tail: be
                        .place
                        .as_ref()
                        .map(|p| format!("{}:{}", p.chrom, p.boundary)),
                    tail_extends: be
                        .place
                        .as_ref()
                        .map(|p| if p.extends_right { "right" } else { "left" }.to_string()),
                    placement: be.placement().to_string(),
                };
            let (observed, inferred) =
                bridge_disclosure(br, [(&be_a, name_a, ga), (&be_b, name_b, gb)]);
            crate::fusion_report::BridgeEntry {
                id: format!("BR{}", bi + 1),
                gene_a: name_a.clone(),
                gene_b: name_b.clone(),
                wall_a: wall_str(ga),
                wall_b: wall_str(gb),
                bridge_chrom: br.chrom.clone(),
                bridge_start: br.start,
                bridge_end: br.end,
                span: br.span,
                n_molecules: ga.n_molecules.min(gb.n_molecules),
                observed_arms: vec![arm(&be_a, name_a, ga), arm(&be_b, name_b, gb)],
                observed,
                inferred,
                be_a,
                be_b,
                arms: arm_geometry(ga, index)
                    .zip(arm_geometry(gb, index))
                    .map(|(x, y)| [x, y]),
            }
        })
        .collect();
    (bes, bridges)
}

/// One arm's geometry for the report's genome-path plot (display only): the gene's wall and
/// extent, the foreign placement, and the foreign bases its reads carry (the k-mer consensus's,
/// else the longest straddle). `None` without a wall or a placement.
fn arm_geometry<HS: std::hash::BuildHasher + Sync>(
    be: &Breakend,
    index: &FusionIndex<HS>,
) -> Option<super::path_plot::BridgeArm> {
    let gi = be.gene_idx as usize;
    let (chrom, wall) = be.wall.clone()?;
    let place = be.place.as_ref()?;
    Some(super::path_plot::BridgeArm {
        gene: super::path_plot::GeneSpan {
            name: index.gene_names.get(gi)?.clone(),
            chrom,
            start: *index.gene_tx_start.get(gi)? + 1,
            end: *index.gene_tx_end.get(gi)?,
        },
        wall,
        junction_right: be.junction_right.unwrap_or(place.extends_right),
        foreign_chrom: place.chrom.clone(),
        boundary: place.boundary,
        foreign_extends_right: place.extends_right,
        foreign_len: be
            .kmer
            .as_ref()
            .map(|k| k.foreign_len)
            .unwrap_or(be.max_straddle),
    })
}

/// Assemble one breakend's member reads (bases as sequenced) into a junction-spanning contig,
/// and locate the gene→foreign boundary on it. The gene is labelled `A` and a sentinel `B`
/// (never in the index), so foreign/novel k-mers fall to `Neither` and the junction is the
/// A↔Neither boundary. `None` when nothing assembled with the gene present.
///
/// The junction is a BASE offset: the first base on the far side of the boundary, as a pair
/// contig's junction offset is the first base of gene B. Foreign first, that is the first gene
/// k-mer's first base (`a_min`); gene first, the base after the last gene k-mer's last base
/// (`a_max + k`, clamped to the contig). It used to be `a_max + 1` there, the first k-mer
/// containing a foreign base, whose first base is k - 1 bases inside the gene, so the arm's
/// junction-window count (`edge_molecules`) looked for the window in the gene (audit 6 C6-040).
fn assemble_breakend_arm<HS: std::hash::BuildHasher + Sync>(
    reads: &[Vec<u8>],
    gene_idx: u32,
    k: usize,
    index: &FusionIndex<HS>,
) -> Option<(Vec<u8>, Option<usize>, bool)> {
    use crate::fusion_assembly::KmerGene;
    // Each read is its own observation here (`&[]`, per-read coverage, unchanged by C6-010):
    // this contig is drawn, never judged — the breakend's molecule counts and wall come from
    // its candidates, not from this assembly.
    let contigs = crate::fusion_assembly::assemble_fusion(
        reads,
        &[],
        k,
        gene_idx,
        u32::MAX, // sentinel gene B — no real gene, so foreign stays Neither
        |kmer| index.kmer_to_gene.get(&kmer).copied(),
        false,
    );
    // The arm's representative contig is the one carrying the most gene k-mers.
    let best = contigs.into_iter().max_by_key(|c| {
        c.kmer_genes
            .iter()
            .filter(|g| matches!(g, KmerGene::A))
            .count()
    })?;
    let a_pos: Vec<usize> = best
        .kmer_genes
        .iter()
        .enumerate()
        .filter(|(_, g)| matches!(g, KmerGene::A))
        .map(|(i, _)| i)
        .collect();
    if a_pos.is_empty() {
        return None;
    }
    let (a_min, a_max) = (a_pos[0], *a_pos.last().expect("non-empty"));
    // The junction is where the gene block gives way to foreign sequence: after the
    // gene run if foreign extends right along the contig, before it otherwise.
    let (jx, foreign_right) = if a_max + 1 < best.kmer_genes.len() {
        (Some((a_max + k).min(best.seq.len())), true)
    } else if a_min > 0 {
        (Some(a_min), false)
    } else {
        (None, true)
    };
    Some((best.seq, jx, foreign_right))
}

/// One breakend whose member reads the report renders against their own assembled contig: a
/// bridged fusion's arm, or a named breakend.
struct ArmSpec {
    gene_idx: u32,
    /// The partner's gene index for the gene track and the reads' `FL` labels (`u32::MAX` for a
    /// bridge arm, whose partner is a foreign locus, not a gene).
    partner_idx: u32,
    /// What the pileup labels the non-gene side: the foreign locus, or the named partner gene.
    foreign: String,
    label: String,
    role: &'static str,
}

/// Build the report's own evidence pileups for the calls the pair path cannot show: every bridged
/// fusion's two arms, and every named breakend. Each is assembled from its cluster's member
/// reads (gene wall + foreign tail consensus) and rendered with the same `build_pileup`
/// machinery every pair call uses — so a bridged or named call's evidence reads exactly like
/// any other call's. One targeted pass over the evidence BAM serves both. Returns (display key
/// → pileups): a bridge's two arms under `fusion_report::bridge_pileup_key`, a named call's one
/// pileup under `fusion_report::named_pileup_key`, for insertion into the report's `align` map.
#[allow(clippy::too_many_arguments)]
pub(crate) fn evidence_pileups<HS: std::hash::BuildHasher + Sync>(
    bam_path: &std::path::Path,
    reference: Option<&std::path::Path>,
    report: Option<&BreakendReport>,
    named: Option<&super::named::NameReport>,
    index: &FusionIndex<HS>,
    k: usize,
    ref_kmers: Option<&ReferenceKmers>,
    policy: crate::read_policy::ReadPolicy,
) -> Result<Vec<(String, Vec<crate::fusion_report::Pileup>)>> {
    use super::reads::{aux_int, umi_tag};
    let mut specs: Vec<ArmSpec> = Vec::new();
    // qname -> the specs it is evidence for. A bridge arm claims a fragment for at most one arm
    // (first writer wins, arms visited in breakend order, which is strongest-first: `bridge_of`
    // is a HashMap, and walking it directly handed a fragment shared by two arms to whichever
    // came first in per-process iteration order). A named call keeps all of its members.
    let mut qname_specs: HashMap<Vec<u8>, Vec<usize>> = HashMap::new();
    let mut bridge_claimed: HashSet<Vec<u8>> = HashSet::new();
    let mut arm_spec: HashMap<usize, usize> = HashMap::new();
    if let Some(report) = report.filter(|r| !r.bridges.is_empty()) {
        let mut arm_of: Vec<usize> = report.bridge_of.keys().copied().collect();
        arm_of.sort_unstable();
        for &i in &arm_of {
            let be = &report.breakends[i];
            let si = specs.len();
            specs.push(ArmSpec {
                gene_idx: be.gene_idx,
                partner_idx: u32::MAX,
                foreign: be
                    .place
                    .as_ref()
                    .map(|p| format!("{}:{}", p.chrom, p.boundary))
                    .unwrap_or_else(|| "insert".into()),
                label: format!("BE{} {}", i + 1, index.gene_names[be.gene_idx as usize]),
                role: "breakend",
            });
            arm_spec.insert(i, si);
            for qn in &be.members {
                if bridge_claimed.insert(qn.clone()) {
                    qname_specs.entry(qn.clone()).or_default().push(si);
                }
            }
        }
    }
    let mut named_spec: Vec<(String, usize)> = Vec::new();
    if let Some(named) = named {
        for (ni, c) in named.calls().into_iter().enumerate() {
            let (gene, partner) = (
                &index.gene_names[c.gene_idx as usize],
                &super::named::partner_name(c, index),
            );
            let si = specs.len();
            specs.push(ArmSpec {
                gene_idx: c.gene_idx,
                partner_idx: c.partner_idx(),
                foreign: partner.clone(),
                label: format!("NB{} {gene}", ni + 1),
                role: "named",
            });
            named_spec.push((
                crate::fusion_report::named_pileup_key(&format!("NB{}", ni + 1), gene, partner),
                si,
            ));
            for qn in &c.members {
                let v = qname_specs.entry(qn.clone()).or_default();
                if !v.contains(&si) {
                    v.push(si);
                }
            }
        }
    }
    if qname_specs.is_empty() {
        return Ok(Vec::new());
    }

    // One targeted pass: collect both mates of each spec's member fragments.
    let mut reader = crate::reads_input::open_serial(bam_path, reference)
        .with_context(|| format!("evidence pileups: failed to open {}", bam_path.display()))?;
    let tnames: Vec<String> = {
        let hdr = reader.header();
        (0..hdr.target_count())
            .map(|i| String::from_utf8_lossy(hdr.tid2name(i)).into_owned())
            .collect()
    };
    let mut per_spec: HashMap<usize, Vec<crate::fusion_report::ReadMeta>> = HashMap::new();
    let mut rec = bam::Record::new();
    while let Some(r) = reader.read(&mut rec) {
        r.context("evidence pileups: error reading BAM record")?;
        if !policy.is_calling_read(rec.flags()) {
            continue;
        }
        let Some(sis) = qname_specs.get(rec.qname()) else {
            continue;
        };
        let mate = if rec.is_first_in_template() {
            1
        } else if rec.is_last_in_template() {
            2
        } else {
            0
        };
        let name_of = |tid: i32| {
            if tid >= 0 {
                tnames
                    .get(tid as usize)
                    .cloned()
                    .unwrap_or_else(|| "*".into())
            } else {
                "*".into()
            }
        };
        // As sequenced, as every other read site and `ReadMeta::seq` take it: the arm's contig is
        // assembled from these, so the stored strand must not decide it (audit 6 C6-040).
        let seq = crate::read_policy::as_sequenced(&rec.seq().as_bytes(), rec.flags());
        for &si in sis {
            let spec = &specs[si];
            per_spec
                .entry(si)
                .or_default()
                .push(crate::fusion_report::ReadMeta {
                    seq: seq.clone(),
                    name: String::from_utf8_lossy(rec.qname()).into_owned(),
                    xv: aux_int(&rec, b"XV"),
                    rx: umi_tag(&rec),
                    mate,
                    chrom: name_of(rec.tid()),
                    pos: rec.pos() + 1,
                    mapq: rec.mapq(),
                    flag: rec.flags(),
                    cigar: if rec.tid() >= 0 {
                        rec.cigar().to_string()
                    } else {
                        "*".into()
                    },
                    mate_chrom: name_of(rec.mtid()),
                    mate_pos: if rec.mpos() >= 0 { rec.mpos() + 1 } else { 0 },
                    tlen: rec.insert_size(),
                    nm: aux_int(&rec, b"NM"),
                    sa: read_sa_tag(&rec),
                    clip: Default::default(),
                    fl: super::measure::fusion_layout_track(
                        &seq,
                        k,
                        &index.kmer_to_gene,
                        spec.gene_idx,
                        spec.partner_idx,
                    ),
                });
        }
    }

    // Assemble each spec and build its pileup.
    let empty_comp: HashMap<String, String> = HashMap::new();
    let mut spec_pileup: HashMap<usize, crate::fusion_report::Pileup> = HashMap::new();
    for (&si, reads) in &per_spec {
        let spec = &specs[si];
        let seqs: Vec<Vec<u8>> = reads.iter().map(|r| r.seq.clone()).collect();
        let Some((contig, jx, _)) = assemble_breakend_arm(&seqs, spec.gene_idx, k, index) else {
            continue;
        };
        let pileup = crate::fusion_report::build_pileup(
            &contig,
            jx,
            0,
            spec.role,
            &index.gene_names[spec.gene_idx as usize],
            &spec.foreign,
            spec.gene_idx,
            spec.partner_idx,
            &spec.label,
            reads,
            k,
            &index.kmer_to_gene,
            index.unique_kmers.as_ref(),
            ref_kmers,
            None,
            None,
            None,
            None,
            None,
            None,
            &empty_comp,
            None,
        );
        // A bridge arm's edge support: its member reads across the gene->foreign boundary, by
        // the pair contigs' edge rule.
        let mut pileup = pileup;
        if spec.role == "breakend" {
            if let Some(j) = jx {
                let f = super::path_plot::edge_flank(k);
                let (lo, hi) = (j.saturating_sub(f), (j + f).min(contig.len()));
                pileup.edge_molecules = Some(crate::fusion_report::with_edge_reads(reads, |er| {
                    super::path_plot::edge_molecules(&contig, lo, hi, j, er, k)
                }));
            }
        }
        spec_pileup.insert(si, pileup);
    }

    // Group a bridge's two arms under one key, in canonical arm order so the key matches the
    // label the TSV and the report table use.
    let mut out = Vec::new();
    if let Some(report) = report {
        for (bi, br) in report.bridges.iter().enumerate() {
            let (ia, ib) = br.arms(&report.breakends);
            let (ga, gb) = (
                &index.gene_names[report.breakends[ia].gene_idx as usize],
                &index.gene_names[report.breakends[ib].gene_idx as usize],
            );
            let key = crate::fusion_report::bridge_pileup_key(&format!("BR{}", bi + 1), ga, gb);
            let mut arms = Vec::new();
            for (ci, &idx) in [ia, ib].iter().enumerate() {
                if let Some(mut p) = arm_spec.get(&idx).and_then(|si| spec_pileup.remove(si)) {
                    p.contig_idx = ci;
                    arms.push(p);
                }
            }
            if !arms.is_empty() {
                out.push((key, arms));
            }
        }
    }
    for (key, si) in named_spec {
        if let Some(p) = spec_pileup.remove(&si) {
            out.push((key, vec![p]));
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Mirror a read's runs onto its reverse complement: `n` k-mer positions in the read.
    fn mirror(
        runs: &[crate::reference_kmers::NovelRun],
        n: usize,
    ) -> Vec<crate::reference_kmers::NovelRun> {
        let mut out: Vec<crate::reference_kmers::NovelRun> = runs
            .iter()
            .map(|r| crate::reference_kmers::NovelRun {
                offset: n - (r.offset + r.n_kmers),
                n_kmers: r.n_kmers,
                seq: String::from_utf8(super::super::reads::revcomp(r.seq.as_bytes())).unwrap(),
            })
            .collect();
        out.sort_by_key(|r| r.offset);
        out
    }

    #[test]
    fn the_straddle_choice_does_not_depend_on_the_stored_orientation() {
        let k = 23;
        let run = |offset: usize, n_kmers: usize, seed: u64| crate::reference_kmers::NovelRun {
            offset,
            n_kmers,
            seq: String::from_utf8(pseudo_dna(n_kmers + k - 1, seed)).unwrap(),
        };
        // 124 k-mer positions; the gene block is k-mers 21..=123, so everything novel is on its
        // left. Two equal 10-k-mer runs there: at 0 (gap 11) and at 11 (gap 0).
        let n = 124;
        let (g_min, g_max) = (21, 123);
        let runs = vec![run(0, 10, 1), run(11, 10, 2)];
        let (gl, r) = choose_straddle(&runs, g_min, g_max, 8, k).expect("a straddle");
        assert!(!gl, "left of the block as stored");
        assert_eq!(
            r.offset, 11,
            "the run next to the block, not the first one seen"
        );
        // The same read reverse-complemented: the block is k-mers 0..=102, the runs on its right.
        let rc = mirror(&runs, n);
        let (gl2, r2) =
            choose_straddle(&rc, n - 1 - g_max, n - 1 - g_min, 8, k).expect("a straddle");
        assert!(gl2, "right of the block reverse-complemented");
        assert_eq!(
            r2.seq.as_bytes(),
            super::super::reads::revcomp(r.seq.as_bytes()),
            "the same run"
        );
        // Equal runs, equal gaps, opposite sides: the canonical sequence decides, both ways round.
        let (g_min, g_max) = (40, 60);
        let runs = vec![run(20, 10, 3), run(71, 10, 4)];
        let a = choose_straddle(&runs, g_min, g_max, 8, k)
            .expect("a straddle")
            .1
            .seq
            .clone();
        let rc = mirror(&runs, 101);
        let b = choose_straddle(&rc, 100 - g_max, 100 - g_min, 8, k)
            .expect("a straddle")
            .1
            .seq
            .clone();
        assert_eq!(
            b.as_bytes(),
            super::super::reads::revcomp(a.as_bytes()),
            "the same run both ways"
        );
        // Longest still wins over nearest.
        let runs = vec![run(0, 12, 5), run(11, 10, 6)];
        assert_eq!(choose_straddle(&runs, 21, 123, 8, k).unwrap().1.offset, 0);
    }

    #[test]
    fn bracket_accepts_inward_pair_and_rejects_geometry_violations() {
        let right = |b: i64| ForeignPlace {
            chrom: "chr9".into(),
            boundary: b,
            extends_right: true,
        };
        let left = |b: i64| ForeignPlace {
            chrom: "chr9".into(),
            boundary: b,
            extends_right: false,
        };
        // The expected shape: enter right at lo, enter left at hi, kb-scale span.
        let inward = Bracket {
            first: 100,
            last: 5000,
        };
        assert_eq!(bracket(&right(100), &left(5000), 100_000), Some(inward));
        // Argument order must not matter.
        assert_eq!(bracket(&left(5000), &right(100), 100_000), Some(inward));
        // Same direction: two claims on one boundary, not a segment.
        assert!(bracket(&right(100), &right(5000), 100_000).is_none());
        // Pointing away from each other beyond the microhomology tolerance.
        assert!(bracket(&right(5000), &left(100), 100_000).is_none());
        // A small negative overlap is microhomology plus boundary jitter on a short insert,
        // and is allowed.
        assert!(bracket(&right(5000), &left(4970), 100_000).is_some());
        // Further out it is not microhomology: two clipped pieces facing away from each other
        // and matching one stretch of genome is a ligation chimera, and brackets no segment.
        assert!(bracket(&right(5000), &left(4500), 100_000).is_none());
        // Span cap.
        assert!(bracket(&right(100), &left(300_000), 100_000).is_none());
        // Different chromosomes never bracket.
        let other = ForeignPlace {
            chrom: "chr3".into(),
            boundary: 5000,
            extends_right: false,
        };
        assert!(bracket(&right(100), &other, 100_000).is_none());
    }

    /// The span is signed (`Bracket::span`): the segment's bases when the arms face inward, 0
    /// when they abut, minus the crossed-over bases when they overlap. The printed interval is
    /// low end first in every case. Taking the absolute interval reported abutting arms at
    /// 1000/999 as a 2-base insert and a 1-base crossing as 3.
    #[test]
    fn bridge_span_is_signed_for_abutting_and_crossing_arms() {
        let right = |b: i64| ForeignPlace {
            chrom: "chr9".into(),
            boundary: b,
            extends_right: true,
        };
        let left = |b: i64| ForeignPlace {
            chrom: "chr9".into(),
            boundary: b,
            extends_right: false,
        };
        let span_of = |p1: ForeignPlace, p2: ForeignPlace| {
            let b = bracket(&p1, &p2, 100_000).expect("brackets");
            (b.span(), b.interval())
        };
        // Inward: both boundary bases are segment bases.
        assert_eq!(span_of(right(1000), left(1004)), (5, (1000, 1004)));
        // A one-base segment: the two boundaries are the same base.
        assert_eq!(span_of(right(1000), left(1000)), (1, (1000, 1000)));
        // Abutting: the segment would start at 1000 and end at 999, so it has no bases.
        assert_eq!(span_of(right(1000), left(999)), (0, (999, 1000)));
        // Crossing by one and by four bases: that many must be shared with a gene.
        assert_eq!(span_of(right(1000), left(998)), (-1, (998, 1000)));
        assert_eq!(span_of(right(1000), left(995)), (-4, (995, 1000)));
        // Argument order never changes the answer.
        assert_eq!(span_of(left(995), right(1000)), (-4, (995, 1000)));
        // The tolerance edge is on the same signed value.
        assert!(bracket(&right(1000), &left(1000 - BRACKET_TOLERANCE - 1), 100_000).is_some());
        assert!(bracket(&right(1000), &left(1000 - BRACKET_TOLERANCE - 2), 100_000).is_none());
        // The chainer's tie-break is unchanged: the boundaries' distance either way round.
        let d = |p1: ForeignPlace, p2: ForeignPlace| bracket(&p1, &p2, 100_000).unwrap().distance();
        assert_eq!(d(right(1000), left(1004)), 4);
        assert_eq!(d(right(1000), left(996)), 4);
    }

    #[test]
    fn bridge_arms_are_canonically_ordered_by_gene_index() {
        // The same event must label identically no matter which arm ranked stronger:
        // a scorer that matches on the label would otherwise miss half the calls.
        let mk = |gene_idx: u32| Breakend {
            gene_idx,
            junction_right: Some(true),
            n_fragments: 1,
            n_cluster_fragments: 1,
            n_molecules: 1,
            max_straddle: 0,
            wall: None,
            n_walled: 0,
            n_wall_molecules: 0,
            n_cluster_molecules: 1,
            place: None,
            placed_by_sequence: false,
            panel_overlap: None,
            local: false,
            straddle_seq: String::new(),
            straddle_gene_left: true,
            straddle_wall: None,
            straddle_source: "none",
            foreign_from: None,
            arm_foreign_from: None,
            kmer: None,
            arm: None,
            members: Vec::new(),
        };
        let bes = vec![mk(7), mk(3)]; // index 0 => gene 7, index 1 => gene 3
        let fwd = Bridge {
            a: 0,
            b: 1,
            chrom: "chr9".into(),
            start: 1,
            end: 2,
            span: 2,
        };
        let rev = Bridge {
            a: 1,
            b: 0,
            chrom: "chr9".into(),
            start: 1,
            end: 2,
            span: 2,
        };
        // Both orderings canonicalise to (lower gene index first) = arm index 1, then 0.
        assert_eq!(fwd.arms(&bes), (1, 0));
        assert_eq!(rev.arms(&bes), (1, 0));
    }

    /// The bridged disclosure separates what each arm's reads show from what the call infers,
    /// names each arm's placement route, and states how far each tail's uniqueness was checked:
    /// genome-wide for the k-mer route, only the partner's window for the sequence route. A
    /// bridge whose arms abut has no segment between its placements and says so.
    #[test]
    fn bridge_disclosure_states_observed_and_inferred() {
        let a = mk_arm(0, 9, Some(place_at("chr9", 5_001, true)));
        let mut b = mk_arm(1, 4, Some(place_at("chr9", 5_600, false)));
        b.placed_by_sequence = true;
        let br = Bridge {
            a: 0,
            b: 1,
            chrom: "chr9".into(),
            start: 5_001,
            end: 5_600,
            span: 600,
        };
        let (obs, inf) = bridge_disclosure(&br, [("BE1", "GENEA", &a), ("BE2", "GENEB", &b)]);
        assert_eq!(
            obs,
            "Observed: arm 1 (BE1) — GENEA, 9 independent molecules, junction at chr1:1000000, \
             tail placed at chr9:5001 extending right (k-mer route); arm 2 (BE2) — GENEB, 4 \
             independent molecules, junction at chr1:1100000, tail placed at chr9:5600 extending \
             left (sequence route)."
        );
        assert_eq!(
            inf,
            "Inferred: one derivative carrying chr9:5001–5600 (600 bp of reference) between the \
             two placements. No read spans the segment; the two arms were not observed on one \
             molecule; 5'/3' order not determined by the bridged route; tail placement: arm 1 \
             unique by genome positions (k-mer route), arm 2 unique within the partner's bracket \
             window, not checked genome-wide (sequence route)."
        );
        // One route on both arms is said once.
        b.placed_by_sequence = false;
        let (_, inf) = bridge_disclosure(&br, [("BE1", "GENEA", &a), ("BE2", "GENEB", &b)]);
        assert!(
            inf.ends_with("tail placement unique by genome positions (k-mer route) on both arms."),
            "{inf}"
        );
        // Abutting arms (span 0): the placements join directly, with no segment between them.
        let abut = Bridge {
            a: 0,
            b: 1,
            chrom: "chr9".into(),
            start: 5_600,
            end: 5_601,
            span: 0,
        };
        let (_, inf) = bridge_disclosure(&abut, [("BE1", "GENEA", &a), ("BE2", "GENEB", &b)]);
        assert!(
            inf.starts_with(
                "Inferred: one derivative joining the two placements at chr9:5600–5601 directly \
                 (bridge span 0: the arms abut or cross, so no reference segment lies between \
                 them). No read spans both junctions;"
            ),
            "{inf}"
        );
    }

    fn mk_index_ab() -> FusionIndex {
        FusionIndex {
            kmer_to_gene: HashMap::new(),
            gene_names: vec!["GENEA".to_string(), "GENEB".to_string()],
            gene_chroms: vec!["chr2".to_string(), "chr13".to_string()],
            gene_strands: vec!['-', '-'],
            gene_tx_start: vec![222_000_000, 40_500_000],
            gene_tx_end: vec![222_300_000, 40_700_000],
            has_strand: true,
            unique_kmers: None,
            gene_unique_total: None,
            multi_copy_kmers: None,
        }
    }

    fn mk_params() -> BreakendParams {
        BreakendParams {
            min_fragments: 3,
            min_straddle_block: 5,
            max_per_gene: 0,
            bridge_max_span: 25_000,
            bridge_min_arm_molecules: 4,
            bridge_min_verified_arm_molecules: 3,
            min_kmer_hits: 1,
            min_anchor_kmers: 1,
            umi: Default::default(),
            policy: Default::default(),
        }
    }

    /// The wall-share guard reads the whole straddle cluster, not the reported wall family: a
    /// clean four-molecule family in a fifty-molecule cluster is a minority wall (a repeat-family
    /// block), however clean it looks on its own.
    #[test]
    fn the_wall_share_guard_reads_the_whole_cluster() {
        let mut be = mk_arm(0, 4, None);
        (be.n_wall_molecules, be.n_cluster_molecules) = (4, 50);
        (be.n_walled, be.n_cluster_fragments) = (4, 50);
        assert!(!be.wall_is_consensus(), "4 of 50 cluster molecules");
        (be.n_wall_molecules, be.n_cluster_molecules) = (4, 8);
        (be.n_walled, be.n_cluster_fragments) = (4, 8);
        assert!(
            be.wall_is_consensus(),
            "4 of 8 cluster molecules is the 50% floor (audit 7 C7-017; it was 10%)"
        );
        (be.n_wall_molecules, be.n_cluster_molecules) = (4, 9);
        (be.n_walled, be.n_cluster_fragments) = (4, 9);
        assert!(!be.wall_is_consensus(), "4 of 9 cluster molecules");
    }

    /// Audit 8 G1-3: the guard counts MOLECULES, as the family choice does (F5-1). Three molecules
    /// at the reported wall, one read each, beside one molecule at another wall present as thirty
    /// unflagged PCR copies: 3 of 4 molecules are walled there, so the wall is the cluster's
    /// consensus, though 3 of 33 reads would not be.
    #[test]
    fn the_wall_share_guard_counts_molecules_not_reads() {
        let mut be = mk_arm(0, 3, None);
        (be.n_walled, be.n_cluster_fragments) = (3, 33);
        (be.n_wall_molecules, be.n_cluster_molecules) = (3, 4);
        assert!(be.wall_is_consensus(), "3 of 4 molecules; 3 of 33 reads");
        // And the other way round: many reads of one molecule at the wall are one molecule.
        (be.n_walled, be.n_cluster_fragments) = (30, 33);
        (be.n_wall_molecules, be.n_cluster_molecules) = (1, 20);
        assert!(!be.wall_is_consensus(), "1 of 20 molecules; 30 of 33 reads");
    }

    fn mk_arm(gene_idx: u32, n_molecules: usize, place: Option<ForeignPlace>) -> Breakend {
        Breakend {
            gene_idx,
            junction_right: Some(true),
            n_fragments: n_molecules,
            n_cluster_fragments: n_molecules,
            n_molecules,
            max_straddle: 10,
            // Chaining requires a gene-side wall; give every test arm one, far from any
            // foreign placement the tests use so `local` never trips.
            wall: Some(("chr1".to_string(), 1_000_000 + gene_idx as i64 * 100_000)),
            n_walled: n_molecules,
            n_wall_molecules: n_molecules,
            n_cluster_molecules: n_molecules,
            place,
            placed_by_sequence: false,
            panel_overlap: None,
            local: false,
            straddle_seq: String::new(),
            straddle_gene_left: true,
            straddle_wall: None,
            straddle_source: "none",
            foreign_from: None,
            arm_foreign_from: None,
            kmer: None,
            arm: None,
            members: Vec::new(),
        }
    }

    fn place_at(chrom: &str, boundary: i64, extends_right: bool) -> ForeignPlace {
        ForeignPlace {
            chrom: chrom.into(),
            boundary,
            extends_right,
        }
    }

    /// A repeat-family block — 800 molecules, four reads clipped at its wall — is not a
    /// junction claim: its wall is a minority report, the arm is `unwalled`, and it
    /// cannot take the gene's cap slot from a real five-molecule arm.
    #[test]
    fn low_support_wall_is_unwalled_and_never_takes_a_cap_slot() {
        let mut blob = mk_arm(0, 800, Some(place_at("chr5", 50_000_000, true)));
        // 4 of the cluster's 800 molecules walled there (the guard counts molecules, audit 8
        // G1-3).
        (blob.n_walled, blob.n_wall_molecules) = (4, 4);
        let real = mk_arm(0, 5, Some(place_at("chr9", 86_604_879, false)));
        let partner = mk_arm(1, 5, Some(place_at("chr9", 86_600_000, true)));
        let mut params = mk_params();
        params.max_per_gene = 1;
        let report = reduce_and_chain(
            vec![blob, real, partner],
            &mk_index_ab(),
            &params,
            "S",
            None,
            None,
            23,
        )
        .unwrap();
        assert_eq!(
            report.bridges.len(),
            1,
            "the real arm must keep the cap slot and chain"
        );
        assert_eq!(
            (report.bridges[0].start, report.bridges[0].end),
            (86_600_000, 86_604_879)
        );
        let blob = report
            .breakends
            .iter()
            .find(|b| b.n_molecules == 800)
            .unwrap();
        assert!(!blob.wall_is_consensus());
        assert_eq!(blob.verdict(3, false), "unwalled");
        // Where the line sits: `the_wall_share_line_is_half_the_clusters_molecules`.
    }

    /// Audit 7 C7-017 (Mark: C): the wall-share line is half the cluster's molecules, the
    /// mechanism's floor at the smallest arm a bridge takes (4 molecules: a true junction's
    /// molecules nearly all show its wall, so 1 of 4 is improbable and 2 of 4 is not). At 10%
    /// a cluster whose wall only a few of its molecules share was chaining-eligible.
    #[test]
    fn the_wall_share_line_is_half_the_clusters_molecules() {
        let mut arm = mk_arm(0, 4, None);
        arm.n_wall_molecules = 2;
        assert!(arm.wall_is_consensus(), "2 of 4");
        arm.n_wall_molecules = 1;
        assert!(!arm.wall_is_consensus(), "1 of 4");
        let mut big = mk_arm(0, 800, None);
        big.n_wall_molecules = 400;
        assert!(big.wall_is_consensus(), "400 of 800");
        big.n_wall_molecules = 399;
        assert!(!big.wall_is_consensus(), "399 of 800");
    }

    /// The per-gene cap ranks by molecules alone. Two arms of one gene with equal molecules keep
    /// their output order; nothing the aligner recorded (it is no longer on the breakend) can
    /// reorder them.
    #[test]
    fn the_cap_ranks_by_molecules_then_output_order() {
        let first = mk_arm(0, 8, Some(place_at("chr5", 50_000_000, true)));
        let second = mk_arm(0, 8, Some(place_at("chr9", 86_604_879, false)));
        let partner = mk_arm(1, 8, Some(place_at("chr9", 86_600_000, true)));
        let mut params = mk_params();
        params.max_per_gene = 1;
        let r = reduce_and_chain(
            vec![first, second, partner],
            &mk_index_ab(),
            &params,
            "S",
            None,
            None,
            23,
        )
        .unwrap();
        assert!(
            r.capped.contains(&1),
            "the later of two equal arms is the one capped"
        );
        assert!(
            r.bridges.is_empty(),
            "the capped arm was the only one that could chain"
        );
        // A molecule more, and the same arm takes the slot and chains.
        let first = mk_arm(0, 8, Some(place_at("chr5", 50_000_000, true)));
        let second = mk_arm(0, 9, Some(place_at("chr9", 86_604_879, false)));
        let partner = mk_arm(1, 8, Some(place_at("chr9", 86_600_000, true)));
        let r = reduce_and_chain(
            vec![first, second, partner],
            &mk_index_ab(),
            &params,
            "S",
            None,
            None,
            23,
        )
        .unwrap();
        assert_eq!(r.bridges.len(), 1);
    }

    /// A placed arm with no wall at all cannot chain, however strong it is: the gene end of
    /// its junction is nowhere. Its side may still be known from its reads' gene runs.
    #[test]
    fn an_arm_without_a_wall_cannot_chain() {
        let mut wall_less = mk_arm(0, 50, Some(place_at("chr9", 86_604_879, false)));
        wall_less.wall = None;
        wall_less.n_walled = 0;
        let partner = mk_arm(1, 50, Some(place_at("chr9", 86_600_000, true)));
        let r = reduce_and_chain(
            vec![wall_less, partner],
            &mk_index_ab(),
            &mk_params(),
            "S",
            None,
            None,
            23,
        )
        .unwrap();
        assert!(r.bridges.is_empty());
        assert_eq!(r.breakends[0].verdict(3, false), "unwalled");
    }

    /// `n_fragments` counts read names, not records: both mates of one read pair straddling the
    /// junction (overlapping mates) are one fragment. Before v0.1.30 each straddling record
    /// counted, so such a pair counted twice.
    #[test]
    fn breakend_fragments_count_read_names_not_records() {
        let idx = mk_index_ab();
        let name = |c: u16| format!("chr{c}");
        let members = [
            cand(0, Some((2, false, 1_000)), "", "p:ACGT"),
            cand(0, Some((2, false, 1_000)), "", "p:ACGT"),
            cand(0, Some((2, false, 1_001)), "", "q:ACGA"),
        ];
        let refs: Vec<&Candidate> = members.iter().collect();
        let be = reduce_cluster(&refs, &idx, &name, false).unwrap().0;
        assert_eq!(be.n_fragments, 2, "two read names, three records");
        assert_eq!(be.n_cluster_fragments, 2);
    }

    /// The breakend's wall and side come from its members' k-mer walls: the mode, the members
    /// within two bases of it, and the side of the mode. Without any wall, the side is the
    /// majority of the members' gene-run sides; with no gene run at all, it is unknown.
    #[test]
    fn the_breakend_wall_and_side_come_from_the_members_kmer_walls() {
        let idx = mk_index_ab();
        let name = |c: u16| format!("chr{c}");
        let members = [
            cand(0, Some((2, false, 1_000)), "", "a:ACGT"),
            cand(0, Some((2, false, 1_001)), "", "b:ACGA"),
            cand(0, Some((2, false, 1_002)), "", "c:ACGC"),
            cand(0, Some((2, false, 1_400)), "", "d:ACGG"),
            cand(0, None, "", "e:ACTT"),
        ];
        let refs: Vec<&Candidate> = members.iter().collect();
        let be = reduce_cluster(&refs, &idx, &name, false).unwrap().0;
        assert_eq!(
            be.wall,
            Some(("chr2".to_string(), 1_000)),
            "left side: G itself"
        );
        assert_eq!((be.n_walled, be.n_fragments), (3, 5));
        assert_eq!(be.junction_right, Some(false));
        // No wall observation anywhere, but gene runs: the majority side.
        let mut runs = [
            cand(0, None, "", "a:ACGT"),
            cand(0, None, "", "b:ACGA"),
            cand(0, None, "", "c:ACGC"),
        ];
        for (i, c) in runs.iter_mut().enumerate() {
            c.walls.forward = Some(i != 0); // two forward runs at the right read end, one reverse
        }
        let refs: Vec<&Candidate> = runs.iter().collect();
        let be = reduce_cluster(&refs, &idx, &name, false).unwrap().0;
        assert_eq!((be.wall.clone(), be.junction_right), (None, Some(true)));
        // No gene run at all: the side is not known.
        let bare = [cand(0, None, "", "a:ACGT"), cand(0, None, "", "b:ACGA")];
        let refs: Vec<&Candidate> = bare.iter().collect();
        let be = reduce_cluster(&refs, &idx, &name, false).unwrap().0;
        assert_eq!(be.junction_right, None);
        assert_eq!(side_label(be.junction_right), "NA");
    }

    /// An unwalled member supports the breakend's junction when it shares more genome-novel
    /// k-mers with the modal wall's members than with any one other wall's members (audit 7
    /// C7-007): the family it most resembles. A member sharing nothing, or tying, does not count.
    #[test]
    fn an_unwalled_member_counts_for_the_wall_family_it_shares_most() {
        let idx = mk_index_ab();
        let name = |c: u16| format!("chr{c}");
        let with = |mut c: Candidate, ks: &[u64]| {
            c.novel = ks.to_vec();
            c
        };
        let family = |ks: &[u64]| {
            vec![
                with(cand(0, Some((2, false, 1_000)), "", "m1:ACGT"), ks),
                with(cand(0, Some((2, false, 1_000)), "", "m2:ACGA"), ks),
                with(cand(0, Some((2, false, 1_001)), "", "m3:ACGC"), ks),
            ]
        };
        let support = |members: &[Candidate]| {
            let refs: Vec<&Candidate> = members.iter().collect();
            reduce_cluster(&refs, &idx, &name, false).unwrap().1
        };
        // Each half of the modal family's novel sequence is also another wall's; the unwalled
        // read carries all of it: 6 shared with the modal family, 3 with either other one.
        let mut m = family(&[1, 2, 3, 4, 5, 6]);
        m.push(with(
            cand(0, Some((2, false, 1_400)), "", "o1:ACTA"),
            &[1, 2, 3],
        ));
        m.push(with(
            cand(0, Some((2, false, 1_800)), "", "o2:ACTC"),
            &[4, 5, 6],
        ));
        m.push(with(cand(0, None, "", "u:ACTG"), &[1, 2, 3, 4, 5, 6]));
        assert_eq!(support(&m), [true, true, true, false, false, true]);
        // One k-mer only the modal family carries, three another wall's family carries: the read
        // is that family's.
        let mut m = family(&[1, 2, 3]);
        m.push(with(
            cand(0, Some((2, false, 1_400)), "", "o1:ACTA"),
            &[10, 11, 12, 13],
        ));
        m.push(with(cand(0, None, "", "u:ACTG"), &[1, 10, 11, 12]));
        assert_eq!(support(&m), [true, true, true, false, false]);
        // Only sequence both families carry (a shared variant): a tie, not counted; nothing
        // shared with any family: not counted.
        let mut m = family(&[1, 2, 3]);
        m.push(with(
            cand(0, Some((2, false, 1_400)), "", "o1:ACTA"),
            &[1, 2, 3, 13],
        ));
        m.push(with(cand(0, None, "", "u:ACTG"), &[1, 2]));
        m.push(with(cand(0, None, "", "v:ACTT"), &[40, 41]));
        assert_eq!(support(&m), [true, true, true, false, false, false]);
    }

    /// A straddle is re-spelled on the gene's forward reference strand, so the same junction read
    /// stored in either orientation gives the same signature.
    #[test]
    fn the_straddle_is_spelled_on_the_genes_forward_strand() {
        let mut fwd = cand(0, None, "AACCGGTTTG", "r0");
        fwd.walls.forward = Some(true);
        fwd.gene_left = true;
        fwd.orient_straddle();
        let mut rev = cand(0, None, "CAAACCGGTT", "r1"); // the same bases, stored reversed
        rev.walls.forward = Some(false);
        rev.gene_left = false;
        rev.orient_straddle();
        assert_eq!(fwd.straddle_seq, rev.straddle_seq);
        assert!(fwd.straddle_gene_left && rev.straddle_gene_left);
        assert_eq!(fwd.junction_right(), rev.junction_right());
    }

    /// Two arms facing AWAY from each other bracket nothing, however well supported each one
    /// is on its own. The span is negative by more than microhomology and jitter can explain,
    /// so there is no segment between them to be the insert — the shape of a ligation chimera
    /// whose two clipped pieces both match one stretch of genome. A small negative span still
    /// chains, because a very short insert plus two median boundaries genuinely can cross.
    #[test]
    fn arms_facing_outward_do_not_bracket_a_segment() {
        // Right-extender at the HIGHER coordinate and left-extender at the LOWER: each arm's
        // foreign sequence runs off away from the other. Signed span -104.
        let out_a = mk_arm(0, 40, Some(place_at("chr14", 99_846_230, true)));
        let out_b = mk_arm(1, 40, Some(place_at("chr14", 99_846_126, false)));
        let report = reduce_and_chain(
            vec![out_a, out_b],
            &mk_index_ab(),
            &mk_params(),
            "S",
            None,
            None,
            23,
        )
        .unwrap();
        assert!(
            report.bridges.is_empty(),
            "outward-facing arms must not chain: they bracket no segment"
        );

        // Inside the tolerance the same geometry is a short insert whose two boundaries
        // crossed, and it still chains.
        let near_a = mk_arm(0, 40, Some(place_at("chr14", 99_846_150, true)));
        let near_b = mk_arm(1, 40, Some(place_at("chr14", 99_846_126, false)));
        let report = reduce_and_chain(
            vec![near_a, near_b],
            &mk_index_ab(),
            &mk_params(),
            "S",
            None,
            None,
            23,
        )
        .unwrap();
        assert_eq!(
            report.bridges.len(),
            1,
            "a negative span within BRACKET_TOLERANCE is microhomology, not a chimera"
        );
    }

    /// The chaining floor must sit ABOVE the detection floor, or it asks nothing extra of a
    /// far stronger claim. A chance bridge's arms sit at the detection floor itself, so the
    /// separating line is one molecule wide — which means a test has to pin it. Without this, `bridge_min_arm_molecules` could be walked back to
    /// the detection floor and every suite here would still pass.
    #[test]
    fn an_arm_at_the_detection_floor_is_too_thin_to_chain() {
        // Geometry that chains cleanly when both arms are thick enough: inward-facing,
        // a few kb apart. Only the molecule count varies below.
        let chain_at = |n: usize| {
            let a = mk_arm(0, n, Some(place_at("chr14", 99_840_000, true)));
            let b = mk_arm(1, n, Some(place_at("chr14", 99_844_879, false)));
            reduce_and_chain(
                vec![a, b],
                &mk_index_ab(),
                &mk_params(),
                "S",
                None,
                None,
                23,
            )
            .unwrap()
            .bridges
            .len()
        };

        let floor = mk_params().bridge_min_arm_molecules;
        assert!(
            floor > 3,
            "the chaining floor must exceed the detection floor of 3; it is {floor}"
        );
        assert_eq!(
            chain_at(floor - 1),
            0,
            "arms one molecule below the chaining floor must not bridge"
        );
        assert_eq!(
            chain_at(floor),
            1,
            "arms at the chaining floor must still bridge — the floor is a threshold, not a ban"
        );
    }

    #[test]
    fn primary_contig_gate_excludes_artifact_magnets() {
        for good in ["chr1", "1", "chr22", "22", "chrX", "X", "chrY", "Y"] {
            assert!(is_primary_contig(good), "{good} should be primary");
        }
        for bad in [
            "chrM",
            "MT",
            "chrEBV",
            "chrUn_KI270302v1",
            "chr1_KI270706v1_random",
            "HLA-A",
            "chr14_GL000009v2_random",
            "23",
            "chr23",
        ] {
            assert!(!is_primary_contig(bad), "{bad} should be excluded");
        }
    }

    #[test]
    fn median_is_deterministic_middle() {
        assert_eq!(median(&mut [5, 1, 9]), Some(5));
        assert_eq!(median(&mut []), None);
    }

    // ---- B5c: sequence-corroborated placement ------------------------------------

    /// Deterministic pseudo-random ACGT of `n` bases (LCG), so the fixture's window has no
    /// accidental repeats of the pieces the tests plant in it.
    fn pseudo_seq(n: usize, mut seed: u64) -> String {
        (0..n)
            .map(|_| {
                seed = seed
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                b"ACGT"[((seed >> 33) % 4) as usize] as char
            })
            .collect()
    }

    fn revcomp(s: &str) -> String {
        s.chars()
            .rev()
            .map(|c| match c {
                'A' => 'T',
                'C' => 'G',
                'G' => 'C',
                'T' => 'A',
                o => o,
            })
            .collect()
    }

    /// The gene side of a fixture straddle: a run random sequence does not produce.
    const GENE_SIDE: &str = "GGGGGGGGGGCCCCCCCCCC";

    /// Write a one-contig FASTA plus its `.fai` (60 bases per line), as `samtools faidx` would.
    fn write_fasta(dir: &std::path::Path, name: &str, seq: &str) -> std::path::PathBuf {
        use std::io::Write;
        let fa = dir.join("ref.fa");
        let mut w = std::fs::File::create(&fa).unwrap();
        writeln!(w, ">{name}").unwrap();
        for chunk in seq.as_bytes().chunks(60) {
            w.write_all(chunk).unwrap();
            w.write_all(b"\n").unwrap();
        }
        let offset = name.len() + 2;
        std::fs::write(
            format!("{}.fai", fa.display()),
            format!("{name}\t{}\t{offset}\t60\t61\n", seq.len()),
        )
        .unwrap();
        fa
    }

    /// The four geometries: which end of the straddle is foreign x which strand matched.
    /// Each must recover the junction-adjacent base and the direction the segment extends.
    #[test]
    fn sequence_placement_reads_boundary_and_direction_from_the_match() {
        let win = pseudo_seq(2_000, 7);
        let win_start = 10_001i64; // window covers 10_001..=12_000
        let piece = &win[1_000..1_022]; // reference 11_001..=11_022
        let place = |straddle: &str, gene_left: bool| {
            place_by_sequence(straddle, gene_left, "chr9", win_start, win.as_bytes(), 22)
                .unwrap_or_else(|| panic!("no placement for {straddle} gene_left={gene_left}"))
        };
        // Foreign precedes the gene, read on the forward strand: the piece's LAST base abuts
        // the junction and the segment extends down the reference from it.
        let (p, n) = place(&format!("{piece}{GENE_SIDE}"), false);
        assert_eq!((p, n), (place_at("chr9", 11_022, false), 22));
        // Foreign follows the gene, forward strand: its FIRST base abuts, segment extends up.
        let (p, n) = place(&format!("{GENE_SIDE}{piece}"), true);
        assert_eq!((p, n), (place_at("chr9", 11_001, true), 22));
        // Foreign precedes the gene but was read on the reverse strand: the piece's last
        // base (junction-adjacent) is the match's LOW end and the segment extends up.
        let rc = revcomp(piece);
        let (p, n) = place(&format!("{rc}{GENE_SIDE}"), false);
        assert_eq!((p, n), (place_at("chr9", 11_001, true), 22));
        // Foreign follows the gene, reverse strand: junction-adjacent base at the HIGH end.
        let (p, n) = place(&format!("{GENE_SIDE}{rc}"), true);
        assert_eq!((p, n), (place_at("chr9", 11_022, false), 22));
    }

    /// No placement from a piece that repeats inside the window, from a straddle too short
    /// to carry an 18-base foreign end, from a foreign end shorter than the floor, or from a
    /// straddle that is itself reference sequence at the partner's locus.
    #[test]
    fn sequence_placement_refuses_repeats_short_pieces_and_reference_straddles() {
        let mut win = pseudo_seq(2_000, 11);
        let piece = win[1_000..1_022].to_string();
        // Planted twice: the second copy 500 bases downstream.
        win.replace_range(1_500..1_522, &piece);
        assert!(place_by_sequence(
            &format!("{piece}{GENE_SIDE}"),
            false,
            "chr9",
            1,
            win.as_bytes(),
            22
        )
        .is_none());
        let win = pseudo_seq(2_000, 11);
        // 17 foreign bases: under the floor even though they match uniquely.
        let short = &win[1_000..1_017];
        assert!(place_by_sequence(
            &format!("{short}{GENE_SIDE}"),
            false,
            "chr9",
            1,
            win.as_bytes(),
            22
        )
        .is_none());
        // Whole straddle no longer than the floor.
        assert!(
            place_by_sequence(&win[1_000..1_018], false, "chr9", 1, win.as_bytes(), 22).is_none()
        );
        // Every base of the straddle is reference at the partner's locus: not a junction.
        assert!(
            place_by_sequence(&win[1_000..1_040], false, "chr9", 1, win.as_bytes(), 22).is_none()
        );
        // Straddle with no relation to the window at all.
        let other = pseudo_seq(40, 99);
        assert!(place_by_sequence(&other, false, "chr9", 1, win.as_bytes(), 22).is_none());
    }

    /// End to end through chaining: GENEB's arm placed itself at the insert's far edge;
    /// GENEA's arm at the same event could not place itself, and carries only its straddle.
    /// The straddle's foreign end matches the reference once inside the window the partner
    /// brackets, on the reverse strand -> placed by sequence, chained, disclosed.
    #[test]
    fn sequence_corroboration_places_an_unplaced_arm_and_chains() {
        let dir = tempfile::tempdir().unwrap();
        let chr9 = pseudo_seq(60_000, 3);
        let fa = write_fasta(dir.path(), "chr9", &chr9);
        // Partner: foreign boundary 30_000, segment extends DOWN from it (left).
        let placed = mk_arm(1, 10, Some(place_at("chr9", 30_000, false)));
        // The insert's near edge at 25_000, segment extending UP from it; the arm's reads
        // spell it on the reverse strand with the gene on the right ([foreign][gene]).
        let foreign = &chr9[24_999..25_021]; // 1-based 25_000..=25_021
        let mut unplaced = mk_arm(0, 4, None);
        unplaced.straddle_gene_left = false;
        unplaced.straddle_seq = format!("{}{GENE_SIDE}", revcomp(foreign));
        let mut prm = mk_params();
        prm.bridge_min_arm_molecules = 5; // above this arm's 4 molecules on purpose
        prm.bridge_min_verified_arm_molecules = 3;
        let report = reduce_and_chain(
            vec![placed.clone(), unplaced.clone()],
            &mk_index_ab(),
            &prm,
            "S",
            None,
            Some(fa.as_path()),
            23,
        )
        .unwrap();
        assert_eq!(
            report.bridges.len(),
            1,
            "the two arms must chain by sequence"
        );
        let arm = &report.breakends[1];
        assert!(arm.placed_by_sequence);
        assert_eq!(arm.place, Some(place_at("chr9", 25_000, true)));
        assert_eq!(arm.placement(), "partner-seq");
        assert_eq!(arm.verdict(3, false), "PASS");
        assert_eq!(
            (report.bridges[0].start, report.bridges[0].end),
            (25_000, 30_000)
        );

        // An arm whose molecules do not agree on a wall is not rescued (docs audit A3-21): the
        // route places an arm so that it can chain, and chaining takes PASS arms, so a rescued
        // arm must be PASS once placed; without a consensus wall it would chain `unwalled`.
        let mut unwalled = unplaced.clone();
        unwalled.n_wall_molecules = 0;
        assert!(!unwalled.wall_is_consensus());
        let r = reduce_and_chain(
            vec![placed.clone(), unwalled],
            &mk_index_ab(),
            &prm,
            "S",
            None,
            Some(fa.as_path()),
            23,
        )
        .unwrap();
        assert!(
            r.bridges.is_empty(),
            "an unwalled arm must not be rescued into a bridge"
        );
        assert!(!r.breakends[1].placed_by_sequence);

        // Without a reference there is nothing to ask: no placement, no bridge.
        let r = reduce_and_chain(
            vec![placed.clone(), unplaced.clone()],
            &mk_index_ab(),
            &prm,
            "S",
            None,
            None,
            23,
        )
        .unwrap();
        assert!(r.bridges.is_empty() && r.breakends[1].placement() == "NA");
        // Below its own floor, the sequence route does not chain either.
        let mut thin = unplaced.clone();
        thin.n_molecules = 2;
        thin.n_fragments = 2;
        let r = reduce_and_chain(
            vec![placed.clone(), thin],
            &mk_index_ab(),
            &prm,
            "S",
            None,
            Some(fa.as_path()),
            23,
        )
        .unwrap();
        assert!(r.bridges.is_empty());
        // A foreign end that faces the WRONG way (the segment would extend away from the
        // partner) fails the bracket test: same piece, gene on the other side.
        let mut wrong = unplaced.clone();
        wrong.straddle_gene_left = true;
        wrong.straddle_seq = format!("{GENE_SIDE}{}", revcomp(foreign));
        let r = reduce_and_chain(
            vec![placed, wrong],
            &mk_index_ab(),
            &prm,
            "S",
            None,
            Some(fa.as_path()),
            23,
        )
        .unwrap();
        assert!(r.bridges.is_empty(), "facing geometry must still hold");
    }

    // ---- B3b: wall-based cluster merge ----------------------------------------------

    #[test]
    fn straddle_overlap_recognises_shifted_views_of_one_junction() {
        // Two views of one junction: 21 bases of exact overlap, no shared 23-mer.
        let a = "CGAGAAAAGACAAGTATTTTTTGAGGAGAGGG";
        let b = "AAGTATTTTTTGAGGAGAGGGCAGAAATGA";
        assert!(straddles_overlap(a, b, 15));
        assert!(straddles_overlap(b, a, 15));
        assert!(
            !straddles_overlap(a, b, 22),
            "the overlap is 21 bases, not 22"
        );
        // Containment counts; unrelated sequence does not.
        assert!(straddles_overlap(a, &a[5..25], 15));
        assert!(!straddles_overlap(a, "TTTTTTTTTTTTTTTTTTTTTTTTTT", 15));
        assert!(!straddles_overlap(a, "GAGG", 15), "shorter than the floor");
    }

    /// Audit 7 C7-014: one mismatch in the overlap is one read's error and still one junction;
    /// two are not; with no mismatch allowed it is the exact test.
    #[test]
    fn a_straddle_overlap_tolerates_one_mismatch_and_no_more() {
        let a = "ACGTTGCAAGCTTAGGCATCCGATTACGGA";
        let mut one = a.as_bytes().to_vec();
        one[0] = b'T';
        let one = String::from_utf8(one).unwrap();
        let mut two = one.as_bytes().to_vec();
        two[5] = b'A';
        let two = String::from_utf8(two).unwrap();
        assert!(straddles_overlap_within(a, &one, 15, 1));
        assert!(!straddles_overlap_within(a, &two, 15, 1));
        assert!(!straddles_overlap_within(a, &one, 15, 0));
        assert_eq!(
            straddles_overlap_within(a, &a[5..25], 15, 0),
            straddles_overlap(a, &a[5..25], 15)
        );
        // A shifted view with one error in the overlap.
        let mut shifted = a.as_bytes()[8..].to_vec();
        shifted[2] = b'A';
        let shifted = String::from_utf8(shifted).unwrap();
        assert!(straddles_overlap_within(a, &shifted, 15, 1));
        assert!(!straddles_overlap_within(a, &shifted, 15, 0));
    }

    /// The representative read's own wall, located inside its straddle in the gene-left
    /// orientation, for both stored orientations of the read and both gene strands; and the
    /// straddle's junction interval mapped back to `straddle_seq` as written, microhomology
    /// between the gene's wall and where the foreign locus starts.
    #[test]
    fn the_straddle_junction_sits_at_the_reads_own_wall() {
        // A 40-base read; the straddle run is read[10..34) (24 bases).
        let mk = |gene_left: bool, forward: bool, right_x: Option<usize>, left_x: Option<usize>| {
            let mut c = cand(0, None, &"ACGT".repeat(6), "r");
            c.gene_left = gene_left;
            c.straddle_off = 10;
            c.walls.forward = Some(forward);
            c.walls.right_end_x = right_x;
            c.walls.left_end_x = left_x;
            c.orient_straddle();
            c
        };
        // Gene, then straddle: the wall (first foreign base) at read 22 -> straddle 12,
        // whatever strand the gene reads on (the gene-left orientation is the read as stored).
        assert_eq!(mk(true, true, Some(22), None).straddle_wall(), Some(12));
        assert_eq!(mk(true, false, Some(22), None).straddle_wall(), Some(12));
        // Straddle, then gene: the foreign base next to the gene at read 21, so the gene starts
        // at straddle 12 as stored; turned gene-left the boundary reflects to 24 - 12.
        assert_eq!(mk(false, true, None, Some(21)).straddle_wall(), Some(12));
        assert_eq!(mk(false, true, None, Some(25)).straddle_wall(), Some(8));
        // No wall on the straddle's side, or one outside the straddle: not measured.
        assert_eq!(mk(true, true, None, Some(5)).straddle_wall(), None);
        assert_eq!(mk(true, true, Some(40), None).straddle_wall(), None);

        let mut be = mk_arm(0, 5, None);
        be.straddle_seq = "A".repeat(24);
        be.straddle_wall = Some(12);
        assert_eq!(be.straddle_junction(), None, "foreign side not measured");
        be.foreign_from = Some(12);
        assert_eq!(be.straddle_junction(), Some((11, 12)));
        be.foreign_from = Some(9); // three bases of microhomology
        assert_eq!(be.straddle_junction(), Some((8, 12)));
        // Written with the gene on the right: the same interval, reflected.
        be.straddle_gene_left = false;
        assert_eq!(be.straddle_junction(), Some((11, 15)));
    }

    /// A candidate whose read has one wall observation `(contig, right, G)` at its right end.
    /// Every call is its own molecule: its junction offset sits 5 bases from every other
    /// call's, more than the 2-base copy window, so no two helper candidates share a footprint.
    fn cand(
        gene_idx: u32,
        wall: Option<(u16, bool, i64)>,
        straddle: &str,
        qname: &str,
    ) -> Candidate {
        let walls = match wall {
            Some((contig, right, g)) => ReadWalls {
                forward: Some(right),
                right_end: Some(kmer_wall::WallObs { contig, right, g }),
                ..ReadWalls::default()
            },
            None => ReadWalls::default(),
        };
        Candidate {
            qname: qname.as_bytes().to_vec(),
            gene_idx,
            gene_left: true,
            novel: Vec::new(),
            straddle_seq: straddle.to_string(),
            straddle_gene_left: true,
            straddle_off: 0,
            walls,
            seq: Vec::new(),
            gene_edge: 0,
            umi: String::new(),
            umi_from_name: false,
            junction_j: {
                static NEXT: std::sync::atomic::AtomicUsize =
                    std::sync::atomic::AtomicUsize::new(0);
                let step = 5; // the pair path's DUP_WINDOW (2 bp) + 3
                step * NEXT.fetch_add(1, std::sync::atomic::Ordering::Relaxed)
            },
        }
    }

    /// The signature is never spelled from the member whose read carries an error: its extra
    /// novel k-mers are private to one molecule, so the longest CONFIRMED straddle wins.
    #[test]
    fn the_signature_straddle_skips_a_read_with_a_private_error() {
        let mut ok1 = cand(0, None, "JUNCTION", "m1");
        let mut ok2 = cand(0, None, "JUNCTION", "m2");
        let mut ok3 = cand(0, None, "JUNCTIO", "m3");
        let mut err = cand(0, None, "JUNXTIONXX", "m4");
        ok1.novel = vec![1, 2, 3];
        ok2.novel = vec![1, 2, 3];
        ok3.novel = vec![1, 2];
        err.novel = vec![1, 2, 90, 91, 92, 93]; // longest run, four k-mers seen once
        let refs = [&ok1, &ok2, &ok3, &err];
        assert_eq!(signature_straddle(&refs).0, "JUNCTION");
        // Both reads of one molecule share its name: they confirm nothing for each other.
        let mut mate = cand(0, None, "JUNXTIONXX", "m4");
        mate.novel = err.novel.clone();
        assert_eq!(signature_straddle(&[&ok1, &ok2, &err, &mate]).0, "JUNCTION");
        // A difference shared by a MINORITY of molecules (two of five) is not the junction's.
        let mut v1 = cand(0, None, "JUNCTIONVV", "m5");
        let mut v2 = cand(0, None, "JUNCTIONVV", "m6");
        v1.novel = vec![1, 2, 3, 70, 71];
        v2.novel = vec![1, 2, 3, 70, 71];
        let mut ok4 = cand(0, None, "JUNCTION", "m7");
        ok4.novel = vec![1, 2, 3];
        assert_eq!(
            signature_straddle(&[&ok1, &ok2, &ok4, &v1, &v2]).0,
            "JUNCTION"
        );
        assert_eq!(signature_straddle(&refs).3, "confirmed");
        // One molecule only: nothing is confirmed, the longest straddle is kept, and says so.
        assert_eq!(signature_straddle(&[&err]).0, "JUNXTIONXX");
        assert_eq!(signature_straddle(&[&err]).3, "unconfirmed");
        assert_eq!(signature_straddle(&[]).3, "none");
    }

    /// Audit 7 C7-029: one tie rule in both branches. Two straddles of equal length go to the
    /// smaller sequence whether or not any member is confirmed; the unconfirmed fallback took
    /// the larger.
    #[test]
    fn the_signature_straddle_breaks_length_ties_one_way_in_both_branches() {
        // Confirmed: two molecules each carry both sequences' k-mers.
        let mut c1 = cand(0, None, "BBBB", "c1");
        let mut c2 = cand(0, None, "AAAA", "c2");
        let mut c3 = cand(0, None, "BBBB", "c3");
        let mut c4 = cand(0, None, "AAAA", "c4");
        for c in [&mut c1, &mut c2, &mut c3, &mut c4] {
            c.novel = vec![1, 2];
        }
        assert_eq!(signature_straddle(&[&c1, &c2, &c3, &c4]).0, "AAAA");
        // Unconfirmed: one molecule each, nothing shared.
        let mut u1 = cand(0, None, "BBBB", "u1");
        let mut u2 = cand(0, None, "AAAA", "u2");
        u1.novel = vec![10, 11];
        u2.novel = vec![20, 21];
        assert_eq!(signature_straddle(&[&u1, &u2]).0, "AAAA");
    }

    /// A synthetic reference and the hit table a positions sidecar at sample_mod 1 would
    /// hold for it: every k-mer, 0-based forward start, canonical-is-forward flag.
    fn synthetic_hits(reference: &[u8], k: usize) -> HashMap<u64, Hit> {
        let mut hits = HashMap::new();
        for (h, pos, fwd) in kmer_iter_stranded(reference, k) {
            hits.insert(
                h,
                Hit {
                    chrom_id: 0,
                    pos: pos as u32,
                    fwd,
                },
            );
        }
        hits
    }

    fn pseudo_dna(n: usize, mut seed: u64) -> Vec<u8> {
        (0..n)
            .map(|_| {
                seed = seed
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                b"ACGT"[((seed >> 33) % 4) as usize]
            })
            .collect()
    }

    /// Members of one junction, clipped at different offsets on both strands, pile into one
    /// foreign consensus that starts at the junction and reaches the longest clip.
    /// A cluster deeper than ASM_MAX_READS builds its consensus from the members reaching
    /// farthest past their junction, whatever their order or names; a shallower one uses all.
    #[test]
    fn a_deep_clusters_consensus_takes_the_members_reaching_farthest() {
        let k = 23;
        let mk = |name: &str, foreign: usize| {
            let mut c = cand(0, None, "", name);
            c.gene_left = true;
            c.gene_edge = 50 - k; // junction at 50
            c.seq = vec![b'A'; 50 + foreign];
            c
        };
        // ASM_MAX_READS short-tailed members first, then two long-tailed ones at the end.
        let mut v: Vec<Candidate> = (0..ASM_MAX_READS)
            .map(|i| mk(&format!("s{i:04}"), 20))
            .collect();
        v.push(mk("zz_long1", 90));
        v.push(mk("zz_long2", 80));
        let refs: Vec<&Candidate> = v.iter().collect();
        let chosen = consensus_members(&refs, k);
        assert_eq!(chosen.len(), ASM_MAX_READS);
        let names: Vec<&[u8]> = chosen.iter().map(|c| c.qname.as_slice()).collect();
        assert!(names.contains(&b"zz_long1".as_slice()) && names.contains(&b"zz_long2".as_slice()));
        assert_eq!(
            consensus_members(&refs[..10], k).len(),
            10,
            "a shallow cluster uses all"
        );
    }

    /// BE-1: the index has no gene k-mer in the last `r` bases before the junction (an index
    /// gap, or a germline variant there), so each read's last indexed gene k-mer ends `r` short
    /// of it. The consensus starts at each read's own wall, the real junction; anchored on the
    /// k-mer block instead it would start `r` gene bases early, moving the partner by `r`.
    #[test]
    fn the_foreign_consensus_starts_at_each_reads_wall_not_its_last_indexed_kmer() {
        let k = 23;
        let r = 10;
        let gene = pseudo_dna(120, 51);
        let foreign = pseudo_dna(140, 52);
        let junction: Vec<u8> = [gene.as_slice(), foreign.as_slice()].concat();
        let build = |with_walls: bool| -> Vec<Candidate> {
            let mut cands = Vec::new();
            for (n, clip) in (25..=70).step_by(5).enumerate() {
                let end = gene.len() + clip;
                let start = end - 100;
                let read = junction[start..end].to_vec();
                let g_len = gene.len() - start;
                let mut c = cand(0, None, "", &format!("r{n}"));
                let js = g_len - (k - 1);
                c.novel = kmer_iter(&read[js..g_len + k - 1], k)
                    .map(|(h, _)| h)
                    .collect();
                if n % 2 == 0 {
                    c.gene_left = true;
                    c.gene_edge = g_len - k - r; // last INDEXED gene k-mer, r short
                    if with_walls {
                        c.walls.right_end_x = Some(g_len); // first foreign base
                    }
                    c.seq = read;
                } else {
                    let rc = super::super::reads::revcomp(&read);
                    c.gene_left = false;
                    c.gene_edge = rc.len() - g_len + r;
                    if with_walls {
                        c.walls.left_end_x = Some(rc.len() - g_len - 1); // foreign base by the gene
                    }
                    c.seq = rc;
                }
                cands.push(c);
            }
            cands
        };
        let walled = build(true);
        let refs: Vec<&Candidate> = walled.iter().collect();
        let (cons, _, _, _) = foreign_consensus(&refs, k).expect("consensus");
        assert_eq!(&cons[..], &foreign[..65], "starts at the junction");
        let unwalled = build(false);
        let refs: Vec<&Candidate> = unwalled.iter().collect();
        let (cons, _, _, _) = foreign_consensus(&refs, k).expect("consensus");
        assert_eq!(
            &cons[..r],
            &gene[gene.len() - r..],
            "without a wall the k-mer block edge is the only anchor, r bases early"
        );
    }

    #[test]
    fn foreign_consensus_piles_members_from_the_junction_outward() {
        let k = 23;
        let gene = pseudo_dna(120, 41);
        let foreign = pseudo_dna(140, 42);
        let junction: Vec<u8> = [gene.as_slice(), foreign.as_slice()].concat();
        // Reads: 100 bp windows ending 25..=70 bases into the foreign (so each keeps >= 30
        // gene bases), gene on the left; every other one stored reverse-complemented
        // (gene_left = false, gene_edge = first gene k-mer's start in stored orientation).
        let mut cands: Vec<Candidate> = Vec::new();
        for (n, clip) in (25..=70).step_by(5).enumerate() {
            let end = gene.len() + clip;
            let start = end - 100;
            let read = junction[start..end].to_vec();
            let g_len = gene.len() - start; // gene bases in this read
            let mut c = cand(0, None, "", &format!("r{n}"));
            // straddle: every k-mer that spans the junction
            let js = g_len - (k - 1);
            c.novel = kmer_iter(&read[js..g_len + k - 1], k)
                .map(|(h, _)| h)
                .collect();
            if n % 2 == 0 {
                c.gene_left = true;
                c.gene_edge = g_len - k; // last gene k-mer starts k before the junction
                c.seq = read;
            } else {
                let rc = super::super::reads::revcomp(&read);
                c.gene_left = false;
                // first gene k-mer in stored (revcomp) orientation starts at len - g_len
                c.gene_edge = rc.len() - g_len;
                c.seq = rc;
            }
            cands.push(c);
        }
        let refs: Vec<&Candidate> = cands.iter().collect();
        let (cons, _, n_aligned, n_members) = foreign_consensus(&refs, k).expect("consensus");
        assert_eq!(
            (n_aligned, n_members),
            (refs.len(), refs.len()),
            "every member shares the straddle"
        );
        // Depth >= 2 holds out to the second-longest clip (65 bases of foreign).
        assert_eq!(cons.len(), 65, "{}", String::from_utf8_lossy(&cons));
        assert_eq!(&cons[..], &foreign[..65]);
        // A single member cannot reach depth 2: nothing.
        assert!(foreign_consensus(&refs[..1], k).is_none());
    }

    /// Members for the foreign-consensus tie tests (audit 7 C7-019): 100-base reads, gene on the
    /// left, each ending 60 bases into the foreign side, with `base` at foreign index 3 and the
    /// given molecule tag. Starts step by 5 bases, so untagged reads are distinct footprints. Each
    /// read's straddle is its own junction-spanning k-mers, so a read with another base at index
    /// 3 still shares the three that end before it and aligns.
    fn tie_members(gene: &[u8], foreign: &[u8], k: usize, reads: &[(u8, &str)]) -> Vec<Candidate> {
        reads
            .iter()
            .enumerate()
            .map(|(n, &(base, umi))| {
                let end = gene.len() + 60 - 5 * n;
                let start = end - 100;
                let mut read = [gene, foreign].concat()[start..end].to_vec();
                let g_len = gene.len() - start;
                read[g_len + 3] = base;
                let mut c = cand(0, None, "", &format!("t{n}"));
                c.novel = kmer_iter(&read[g_len - (k - 1)..g_len + k - 1], k)
                    .map(|(h, _)| h)
                    .collect();
                c.gene_left = true;
                c.gene_edge = g_len - k;
                c.seq = read;
                c.umi = umi.to_string();
                c
            })
            .collect()
    }

    /// An even split between molecules is no evidence for either base: `N`, not the
    /// alphabetically first (audit 7 C7-019). A wrong base near the junction makes the k-mers over
    /// it miss and moves the foreign boundary by up to four bases; `N` is read as unknown.
    #[test]
    fn an_even_molecule_split_in_the_foreign_consensus_is_n() {
        let k = 23;
        let gene = pseudo_dna(120, 61);
        let mut foreign = pseudo_dna(140, 62);
        foreign[3] = b'T';
        for alt in *b"AG" {
            let cands = tie_members(
                &gene,
                &foreign,
                k,
                &[(b'T', ""), (alt, ""), (b'T', ""), (alt, "")],
            );
            let refs: Vec<&Candidate> = cands.iter().collect();
            let (cons, _, n_aligned, _) = foreign_consensus(&refs, k).expect("consensus");
            assert_eq!(n_aligned, 4, "every member aligns");
            assert_eq!(cons[3], b'N', "{}", String::from_utf8_lossy(&cons));
            assert_eq!(&cons[..3], &foreign[..3]);
            assert_eq!(&cons[4..], &foreign[4..cons.len()]);
        }
        // A strict majority of molecules is the base.
        let cands = tie_members(
            &gene,
            &foreign,
            k,
            &[(b'T', ""), (b'A', ""), (b'T', ""), (b'T', "")],
        );
        let refs: Vec<&Candidate> = cands.iter().collect();
        let (cons, _, _, _) = foreign_consensus(&refs, k).expect("consensus");
        assert_eq!(cons[3], b'T');
    }

    /// Arm members for the audit 8 ACC-5/ACC-4 cases: one read per entry `(foreign index of a
    /// substitution or None, umi, copies)`, molecule `n` ending `5 * n` bases short of the longest
    /// so molecules differ in footprint, and `copies` reads of it with the same bases, start and
    /// tag under distinct names (unflagged PCR duplicates). Every read has its own wall
    /// (`right_end_x`), gene on the left. The substituted base is `sub` of the true one.
    fn arm_members(
        gene: &[u8],
        foreign: &[u8],
        k: usize,
        mols: &[(Option<usize>, &str, usize)],
    ) -> Vec<Candidate> {
        let sub = |b: u8| match b {
            b'A' => b'G',
            b'G' => b'T',
            b'T' => b'C',
            _ => b'A',
        };
        let mut out = Vec::new();
        for (n, &(err, umi, copies)) in mols.iter().enumerate() {
            let end = gene.len() + 60 - 5 * n;
            let start = end - 100;
            let mut read = [gene, foreign].concat()[start..end].to_vec();
            let g_len = gene.len() - start;
            if let Some(i) = err {
                read[g_len + i] = sub(read[g_len + i]);
            }
            for copy in 0..copies {
                let mut c = cand(0, None, "", &format!("m{n}c{copy}"));
                let js = g_len - (k - 1);
                c.novel = kmer_iter(&read[js..g_len + k - 1], k)
                    .map(|(h, _)| h)
                    .collect();
                c.straddle_seq = String::from_utf8(read[js..g_len + k - 1].to_vec()).unwrap();
                c.gene_left = true;
                c.gene_edge = g_len - k;
                c.walls.right_end_x = Some(g_len);
                // Copies of one molecule share its place relative to the junction.
                c.junction_j = g_len;
                c.seq = read.clone();
                c.umi = umi.to_string();
                out.push(c);
            }
        }
        out
    }

    /// Audit 8 ACC-5 (Mark: A): the consensus and the signature count MOLECULES. One molecule
    /// carrying an error in the first foreign bases, present as three unflagged copies, beside
    /// three correct single-read molecules: the representative is a correct molecule (it was the
    /// erroneous read, whose copies outnumbered every correct read), the correct molecules pile
    /// up, the true base is written, and the genotype signature is a correct straddle (the copies
    /// confirmed the error's k-mers as three carriers). Error at foreign index 0, 1 and 2, with and
    /// without UMIs (untagged copies are one molecule by footprint).
    #[test]
    fn an_erroneous_molecules_copies_do_not_choose_the_consensus_or_the_signature() {
        let k = 23;
        let gene = pseudo_dna(120, 71);
        let foreign = pseudo_dna(140, 72);
        for at in 0..3 {
            for tagged in [true, false] {
                let t = |u: &'static str| if tagged { u } else { "" };
                let cands = arm_members(
                    &gene,
                    &foreign,
                    k,
                    &[
                        (Some(at), t("AAAAA+CCCCC"), 3),
                        (None, t("ACGTA+CCCCC"), 1),
                        (None, t("CAGTC+CCCCC"), 1),
                        (None, t("GTACG+CCCCC"), 1),
                    ],
                );
                let refs: Vec<&Candidate> = cands.iter().collect();
                let what = format!("error at {at}, tagged {tagged}");
                let (cons, _, n_aligned, _) =
                    foreign_consensus(&refs, k).unwrap_or_else(|| panic!("{what}: no consensus"));
                assert_eq!(&cons[..10], &foreign[..10], "{what}");
                assert!(n_aligned >= 3, "{what}: the correct molecules pile up");
                let (sig, ..) = signature_straddle(&refs);
                assert!(
                    cands[3..].iter().any(|c| c.straddle_seq == sig),
                    "{what}: the signature is a correct molecule's straddle"
                );
            }
        }
    }

    /// Audit 8 ACC-4 (Mark: A): two correct and two erroneous molecules, the error at foreign
    /// index 0, and no other novelty near the junction, so the two groups share no genome-novel
    /// k-mer. Every member is aligned by its own wall, so the molecule vote sees all four: an even
    /// split at index 0 (`N`, settled later by the reference, G1-1), not the representative
    /// group's base written unanimously.
    #[test]
    fn every_member_of_an_arm_is_aligned_by_its_own_wall() {
        let k = 23;
        let gene = pseudo_dna(120, 73);
        let foreign = pseudo_dna(140, 74);
        let cands = arm_members(
            &gene,
            &foreign,
            k,
            &[
                (Some(0), "AAAAA+CCCCC", 1),
                (Some(0), "ACGTA+CCCCC", 1),
                (None, "CAGTC+CCCCC", 1),
                (None, "GTACG+CCCCC", 1),
            ],
        );
        let refs: Vec<&Candidate> = cands.iter().collect();
        let (cons, ties, n_aligned, n_members) = foreign_consensus(&refs, k).expect("consensus");
        assert_eq!((n_aligned, n_members), (4, 4));
        assert_eq!(cons[0], b'N', "{}", String::from_utf8_lossy(&cons));
        assert_eq!(ties[0].count_ones(), 2, "both bases are the most voted");
        assert_eq!(&cons[1..10], &foreign[1..10]);
    }

    /// One molecule's PCR copies are one vote (audit 7 C7-019): three copies of a molecule
    /// carrying A do not tie three molecules carrying the reference T.
    #[test]
    fn a_molecules_copies_are_one_vote_in_the_foreign_consensus() {
        let k = 23;
        let gene = pseudo_dna(120, 63);
        let mut foreign = pseudo_dna(140, 64);
        foreign[3] = b'T';
        let cands = tie_members(
            &gene,
            &foreign,
            k,
            &[
                (b'A', "AAAAA+CCCCC"),
                (b'A', "AAAAA+CCCCC"),
                (b'A', "AAAAA+CCCCC"),
                (b'T', "ACGTA+CCCCC"),
                (b'T', "CAGTC+CCCCC"),
                (b'T', "GTACG+CCCCC"),
            ],
        );
        let refs: Vec<&Candidate> = cands.iter().collect();
        let (cons, _, _, _) = foreign_consensus(&refs, k).expect("consensus");
        assert_eq!(cons[3], b'T', "{}", String::from_utf8_lossy(&cons));
    }

    /// A foreign consensus that reads the reference FORWARD from its junction-adjacent base:
    /// the segment extends right of that base, and the boundary is that base (1-based).
    /// A member whose straddle is the longest but shared by nobody (errors, or another junction
    /// merged in) must not become the pileup's representative: the consensus is still the
    /// junction's foreign sequence, built from the members that share their straddle.
    #[test]
    fn an_outlier_with_the_longest_straddle_does_not_become_the_representative() {
        let k = 23;
        let gene = pseudo_dna(120, 51);
        let foreign = pseudo_dna(140, 52);
        let junction: Vec<u8> = [gene.as_slice(), foreign.as_slice()].concat();
        let mut cands: Vec<Candidate> = Vec::new();
        // The outlier, first in member order: gene then 60 bases of unrelated sequence, with a
        // longer straddle than any real member.
        let other = pseudo_dna(60, 53);
        let read: Vec<u8> = [&gene[40..], &other[..]].concat();
        let mut c = cand(0, None, "outlier", "outlier");
        c.novel = kmer_iter(&read[(80 - (k - 1))..], k)
            .map(|(h, _)| h)
            .collect();
        c.gene_left = true;
        c.gene_edge = 80 - k;
        c.seq = read;
        cands.push(c);
        for (n, clip) in (25..=70).step_by(5).enumerate() {
            let end = gene.len() + clip;
            let start = end - 100;
            let read = junction[start..end].to_vec();
            let g_len = gene.len() - start;
            let mut c = cand(0, None, "", &format!("r{n}"));
            let js = g_len - (k - 1);
            // Straddles of 10-24 k-mers: all shorter than the outlier's 38.
            c.novel = kmer_iter(&read[js..(g_len + 10 + n).min(read.len())], k)
                .map(|(h, _)| h)
                .collect();
            c.gene_left = true;
            c.gene_edge = g_len - k;
            c.seq = read;
            cands.push(c);
        }
        assert!(cands[1..]
            .iter()
            .all(|c| c.novel.len() < cands[0].novel.len()));
        let refs: Vec<&Candidate> = cands.iter().collect();
        let (cons, _, n_aligned, _) = foreign_consensus(&refs, k).expect("consensus");
        assert_eq!(
            n_aligned,
            refs.len() - 1,
            "every real member aligns; the outlier does not"
        );
        assert_eq!(
            &cons[..],
            &foreign[..cons.len()],
            "the junction's own foreign sequence"
        );
        assert!(cons.len() >= 60);
    }

    #[test]
    fn kmer_place_forward_consensus_extends_right_from_its_first_base() {
        let r = pseudo_dna(600, 3);
        let hits = synthetic_hits(&r, 23);
        let name = |id: u16| (id == 0).then(|| "chr9".to_string());
        let foreign = &r[200..300];
        let kp = kmer_place(foreign, 23, &hits, &name, (5, 5)).expect("placed");
        assert_eq!(kp.place, place_at("chr9", 201, true));
        assert_eq!(kp.n_hits, 100 - 23 + 1);
        assert_eq!(kp.n_total, kp.n_hits);
        assert!(kp.trusted);
        assert_eq!(kp.foreign_len, 100);
    }

    /// The same segment read on the other strand: index 0 is now the reference base at 299,
    /// and the segment extends LEFT (toward lower coordinates) from it.
    #[test]
    fn kmer_place_reverse_consensus_extends_left_from_its_first_base() {
        let r = pseudo_dna(600, 4);
        let hits = synthetic_hits(&r, 23);
        let name = |id: u16| (id == 0).then(|| "chr9".to_string());
        let foreign = super::super::reads::revcomp(&r[200..300]);
        let kp = kmer_place(&foreign, 23, &hits, &name, (5, 5)).expect("placed");
        assert_eq!(kp.place, place_at("chr9", 300, false));
        assert!(kp.trusted);
    }

    /// C6-007: bases between the junction and the segment that the reference does not spell
    /// (here 5 untemplated bases) are not the segment. Without the reference to compare them
    /// with, the boundary is the first base the placed k-mers vouch for — the first placed
    /// k-mer's junction-side base — never the diagonal extrapolated back to the consensus's
    /// first base, which put the segment 5 bases early (196).
    #[test]
    fn kmer_place_anchors_on_its_first_placed_kmer_not_the_consensus_start() {
        let r = pseudo_dna(600, 3);
        let hits = synthetic_hits(&r, 23);
        let name = |id: u16| (id == 0).then(|| "chr9".to_string());
        let foreign: Vec<u8> = [b"GATCA".as_slice(), &r[200..300]].concat();
        let kp = kmer_place(&foreign, 23, &hits, &name, (5, 5)).expect("placed");
        assert_eq!(kp.place, place_at("chr9", 201, true));
        assert!(kp.trusted);
        // The same on the reverse strand: the segment's junction-side base is 300, extending
        // left (305 before).
        let foreign: Vec<u8> = [
            b"GATCA".as_slice(),
            &super::super::reads::revcomp(&r[200..300]),
        ]
        .concat();
        let kp = kmer_place(&foreign, 23, &hits, &name, (5, 5)).expect("placed");
        assert_eq!(kp.place, place_at("chr9", 300, false));
    }

    /// The modal diagonal is a median: an indel 30 bases into the consensus puts most k-mers on
    /// the far side's diagonal, and the image of index 0 on it is 3 bases off (204). The boundary
    /// is the first placed k-mer's own base (201).
    #[test]
    fn kmer_place_does_not_take_the_boundary_from_the_median_diagonal() {
        let r = pseudo_dna(600, 7);
        let hits = synthetic_hits(&r, 23);
        let name = |id: u16| (id == 0).then(|| "chr9".to_string());
        let foreign: Vec<u8> = [&r[200..230], &r[233..330]].concat();
        let kp = kmer_place(&foreign, 23, &hits, &name, (5, 5)).expect("placed");
        assert_eq!(kp.place, place_at("chr9", 201, true));
        assert_eq!((kp.anchor, kp.diagonal_origin), (0, 204));
    }

    /// `refine_boundary` on a synthetic reference: `window` reads `r` as contig chr9.
    fn refined(r: &[u8], foreign: &[u8], hits: &HashMap<u64, Hit>) -> KmerPlace {
        refined_with_ties(r, foreign, &[], hits)
    }

    /// [`refined`] with the consensus's most-voted bases at its `N`s (`foreign_consensus`).
    fn refined_with_ties(
        r: &[u8],
        foreign: &[u8],
        ties: &[u8],
        hits: &HashMap<u64, Hit>,
    ) -> KmerPlace {
        let name = |id: u16| (id == 0).then(|| "chr9".to_string());
        let mut kp = kmer_place(foreign, 23, hits, &name, (5, 5)).expect("placed");
        refine_boundary(&mut kp, foreign, ties, 23, &mut |c, pos, len| {
            (c == "chr9").then(|| {
                (pos..pos + len as i64)
                    .map(|p| {
                        usize::try_from(p)
                            .ok()
                            .and_then(|p| r.get(p))
                            .copied()
                            .unwrap_or(b'N')
                    })
                    .collect()
            })
        });
        kp
    }

    /// Bases neither the segment nor (here) anything else spells: each differs from the
    /// reference base the segment's diagonal puts there (`flank`, read the consensus's way).
    fn untemplated_before(flank: &[u8]) -> Vec<u8> {
        flank
            .iter()
            .map(|&f| *b"ACGT".iter().find(|&&b| b != f).unwrap())
            .collect()
    }

    /// C6-007, the rule: the boundary is the first base past the wall that the segment's
    /// reference spells along the placed diagonal, and the bases before it are `untemplated_len`.
    #[test]
    fn refine_boundary_finds_the_segments_first_base_past_untemplated_bases() {
        let r = pseudo_dna(600, 11);
        let hits = synthetic_hits(&r, 23);
        let seg = &r[200..300];
        for n in [1usize, 5, 12] {
            let ins = untemplated_before(&r[200 - n..200]);
            let kp = refined(&r, &[&ins[..], seg].concat(), &hits);
            assert_eq!(kp.place, place_at("chr9", 201, true), "{n} untemplated");
            assert_eq!(kp.untemplated_len, Some(n));
            assert_eq!(kp.untemplated, ins, "C6-009: the bases themselves, as read");
            assert_eq!(kp.anchor, n);
        }
        // Reverse strand: the segment read leftward from 300; the bases its diagonal puts
        // before it are the complement of r[300..], read outward.
        let rc = super::super::reads::revcomp(seg);
        let flank = super::super::reads::revcomp(&r[300..305]);
        let ins = untemplated_before(&flank);
        let kp = refined(&r, &[&ins[..], &rc[..]].concat(), &hits);
        assert_eq!(kp.place, place_at("chr9", 300, false));
        assert_eq!(kp.untemplated_len, Some(5));
        assert_eq!(
            kp.untemplated, ins,
            "C6-009: as read, away from the gene wall"
        );
    }

    /// Audit 8 G1-1 (Mark: B): an `N` the consensus wrote right before the segment's first
    /// spelled base is no observation. When the reference's base there is one of the most-voted,
    /// it is the segment's base: the boundary is the image of that position and nothing is
    /// untemplated. When none of the most-voted bases is the reference's, it is still given to
    /// the segment (never written as inserted sequence) and `boundary_uncertain` counts it. An
    /// untemplated base before the `N` stays untemplated. Forward and reverse.
    #[test]
    fn refine_boundary_settles_an_undecided_base_from_the_votes() {
        let r = pseudo_dna(600, 11);
        let hits = synthetic_hits(&r, 23);
        let bit = |b: u8| 1u8 << b"ACGT".iter().position(|&x| x == b).unwrap();
        let other = |b: u8| *b"ACGT".iter().find(|&&x| x != b).unwrap();
        let seg = &r[200..300];
        let with_n = |s: &[u8], at: usize| {
            let mut v = s.to_vec();
            v[at] = b'N';
            v
        };
        // Forward: the first base undecided between the reference's and another.
        let f = with_n(seg, 0);
        let mut ties = vec![0u8; f.len()];
        ties[0] = bit(r[200]) | bit(other(r[200]));
        let kp = refined_with_ties(&r, &f, &ties, &hits);
        assert_eq!(kp.place, place_at("chr9", 201, true));
        assert_eq!(
            (
                kp.untemplated_len,
                kp.untemplated.clone(),
                kp.boundary_uncertain
            ),
            (Some(0), vec![], 0)
        );
        // No most-voted base is the reference's: the segment's still, and disclosed.
        ties[0] = bit(other(r[200]));
        let kp = refined_with_ties(&r, &f, &ties, &hits);
        assert_eq!(kp.place, place_at("chr9", 201, true));
        assert_eq!(
            (kp.untemplated_len, kp.boundary_uncertain),
            (Some(0), 1),
            "an unknown base is never inserted sequence"
        );
        // An untemplated base, then the undecided one: the untemplated base stays.
        let g = untemplated_before(&r[199..200]);
        let f: Vec<u8> = [&g[..], &with_n(seg, 0)[..]].concat();
        let mut ties = vec![0u8; f.len()];
        ties[1] = bit(r[200]) | bit(other(r[200]));
        let kp = refined_with_ties(&r, &f, &ties, &hits);
        assert_eq!(kp.place, place_at("chr9", 201, true));
        assert_eq!(
            (
                kp.untemplated_len,
                kp.untemplated.clone(),
                kp.boundary_uncertain
            ),
            (Some(1), g, 0)
        );
        // Reverse strand: the segment read leftward from 300.
        let rc = with_n(&super::super::reads::revcomp(seg), 0);
        let mut ties = vec![0u8; rc.len()];
        let first = kmer_wall::complement(r[299]);
        ties[0] = bit(first) | bit(other(first));
        let kp = refined_with_ties(&r, &rc, &ties, &hits);
        assert_eq!(kp.place, place_at("chr9", 300, false));
        assert_eq!((kp.untemplated_len, kp.boundary_uncertain), (Some(0), 0));
    }

    /// A one-base deletion four bases past the junction. The k-mers that place the consensus
    /// all lie past it; the walk back from the first of them takes the one-base shift, so the
    /// boundary is the segment's first base and nothing is untemplated.
    #[test]
    fn refine_boundary_crosses_a_deletion_next_to_the_junction() {
        let r = pseudo_dna(600, 13);
        let hits = synthetic_hits(&r, 23);
        let fwd: Vec<u8> = [&r[200..204], &r[205..300]].concat();
        let kp = refined(&r, &fwd, &hits);
        assert_eq!(
            (kp.place.clone(), kp.untemplated_len),
            (place_at("chr9", 201, true), Some(0))
        );
        assert!(kp.untemplated.is_empty(), "a deletion is not untemplated");
        assert!(
            kp.anchor >= 4,
            "the k-mers spanning the deletion are not in the reference"
        );
        let seg = super::super::reads::revcomp(&r[200..300]);
        let rev: Vec<u8> = [&seg[..4], &seg[5..]].concat();
        let kp = refined(&r, &rev, &hits);
        assert_eq!(
            (kp.place, kp.untemplated_len),
            (place_at("chr9", 300, false), Some(0))
        );
    }

    /// The walk's resolution, pinned: a shift costs one mismatch (about three matches), so an
    /// indel with fewer than four bases between it and the junction is not crossed, and those
    /// bases are untemplated — the reading `straddle_junction` already gives such a junction
    /// (the shape of one real arm: two bases, then a deletion in a homopolymer). Here: two bases,
    /// then a deletion; the boundary is the first base past the deletion, 2 untemplated.
    #[test]
    fn refine_boundary_calls_bases_before_a_close_indel_untemplated() {
        let r = pseudo_dna(600, 13);
        let hits = synthetic_hits(&r, 23);
        let fwd: Vec<u8> = [&r[200..202], &r[203..300]].concat();
        let kp = refined(&r, &fwd, &hits);
        assert_eq!(
            (kp.place, kp.untemplated_len),
            (place_at("chr9", 204, true), Some(2))
        );
    }

    /// A sampled positions sidecar (production samples 1 k-mer in `sample_mod`) can leave the
    /// first placed k-mer a few bases in with nothing untemplated: the walk spells those bases
    /// and the boundary is the consensus's first base, as before C6-007.
    #[test]
    fn refine_boundary_reads_back_to_the_wall_when_the_first_kmers_are_unsampled() {
        let r = pseudo_dna(600, 13);
        let mut hits = synthetic_hits(&r, 23);
        let foreign = &r[200..300];
        for (h, _) in kmer_iter(&foreign[..26], 23).take(3) {
            hits.remove(&h);
        }
        let kp = refined(&r, foreign, &hits);
        assert_eq!(kp.anchor, 3);
        assert_eq!(
            (kp.place, kp.untemplated_len),
            (place_at("chr9", 201, true), Some(0))
        );
    }

    /// The fallback: with no reference to compare (the contig is not in the FASTA, or a base the
    /// walk would judge is not A/C/G/T), the boundary is the first placed k-mer's own base and
    /// the bases before it are unmeasured — never the extrapolation to the consensus's start.
    #[test]
    fn refine_boundary_without_the_reference_stays_kmer_anchored() {
        let r = pseudo_dna(600, 14);
        let mut hits = synthetic_hits(&r, 23);
        let foreign = &r[200..300];
        for (h, _) in kmer_iter(&foreign[..26], 23).take(3) {
            hits.remove(&h);
        }
        let name = |id: u16| (id == 0).then(|| "chr9".to_string());
        let mut kp = kmer_place(foreign, 23, &hits, &name, (5, 5)).expect("placed");
        refine_boundary(&mut kp, foreign, &[], 23, &mut |_, _, _| None);
        assert_eq!(
            (kp.place.clone(), kp.untemplated_len),
            (place_at("chr9", 204, true), None)
        );
        let mut masked = r.clone();
        masked[201] = b'N';
        let kp = refined(&masked, foreign, &hits);
        assert_eq!(
            (kp.place, kp.untemplated_len),
            (place_at("chr9", 204, true), None)
        );
    }

    /// A chimeric consensus — two loci spliced — splits its hits across two diagonals; the
    /// modal one wins but does not clear the share floor, so it is disclosed, not trusted.
    #[test]
    fn kmer_place_chimeric_consensus_is_not_trusted() {
        let r = pseudo_dna(1000, 5);
        let hits = synthetic_hits(&r, 23);
        let name = |id: u16| (id == 0).then(|| "chr9".to_string());
        let foreign: Vec<u8> = [&r[100..160], &r[700..760]].concat();
        let kp = kmer_place(&foreign, 23, &hits, &name, (5, 5)).expect("some hits");
        assert!(!kp.trusted, "{kp:?}");
        assert!(kp.n_hits * 100 < kp.n_total * PLACE_MIN_KMER_SHARE_PER);
        // Nothing at all in the reference: no placement to disclose.
        assert!(kmer_place(&pseudo_dna(80, 99), 23, &hits, &name, (5, 5)).is_none());
    }

    /// A k-mer seen at several places (a multi-copy k-mer) votes on each of its diagonals once,
    /// and counts once in the share's total: the share is still "the sequence's k-mers that
    /// agree with this locus".
    #[test]
    fn modal_diagonal_counts_a_multi_copy_kmer_once() {
        // Ten k-mers on diagonal 1000; k-mers 0..4 also at a second locus (diagonal 5000), and
        // k-mer 0 twice there (a tandem copy within the slop).
        let mut obs: Vec<(u16, bool, i64, u32)> = (0..10).map(|o| (0, true, 1_000, o)).collect();
        obs.extend((0..4).map(|o| (0, true, 5_000, o)));
        obs.push((0, true, 5_003, 0));
        let md = modal_diagonal(&mut obs).unwrap();
        assert_eq!((md.diag, md.n_hits, md.n_total), (1_000, 10, 10));
        assert_eq!((md.first_kmer, md.last_kmer), (0, 9));
        assert!(md.trusted());
        // Without the first locus, the second holds 4 distinct k-mers of 4: trusted.
        let mut obs: Vec<(u16, bool, i64, u32)> = (0..4).map(|o| (0, true, 5_000, o)).collect();
        obs.push((0, true, 5_003, 0));
        let md = modal_diagonal(&mut obs).unwrap();
        assert_eq!((md.n_hits, md.n_total), (4, 4));
    }

    /// Two hits on a diagonal is a coincidence, three is a placement.
    #[test]
    fn kmer_place_needs_three_collinear_hits() {
        let r = pseudo_dna(600, 6);
        let hits = synthetic_hits(&r, 23);
        let name = |id: u16| (id == 0).then(|| "chr9".to_string());
        let two = &r[200..224]; // 24 bases = 2 k-mers
        assert!(!kmer_place(two, 23, &hits, &name, (5, 5)).unwrap().trusted);
        let three = &r[200..225];
        assert!(kmer_place(three, 23, &hits, &name, (5, 5)).unwrap().trusted);
    }

    #[test]
    fn clusters_at_one_wall_with_overlapping_straddles_merge_and_others_do_not() {
        let a = "CGAGAAAAGACAAGTATTTTTTGAGGAGAGGG";
        let b = "AAGTATTTTTTGAGGAGAGGGCAGAAATGA";
        let other = "ACGTACGTTGCATGCATTGACCGGTTAACC";
        let cands = vec![
            cand(0, Some((1, false, 222_200_000)), a, "r0"),
            cand(0, Some((1, false, 222_200_000)), a, "r1"),
            cand(0, Some((1, false, 222_200_001)), b, "r2"), // one base of wall jitter
            cand(0, Some((1, false, 222_200_000)), other, "r3"), // same wall, different junction
            cand(0, Some((1, true, 222_200_000)), b, "r4"),  // other junction side
            cand(1, Some((1, false, 222_200_000)), b, "r5"), // other gene
            cand(0, Some((1, false, 222_200_090)), b, "r6"), // too far
            cand(0, None, b, "r7"),                          // no wall: never merged
            cand(0, Some((2, false, 222_200_000)), b, "r8"), // other contig
        ];
        let mut groups: HashMap<usize, Vec<usize>> = HashMap::new();
        groups.insert(0, vec![0, 1]);
        for i in 2..cands.len() {
            groups.insert(i, vec![i]);
        }
        let name = |c: u16| format!("chr{c}");
        let (merged, _) = merge_groups_by_wall(&cands, groups, &name);
        let mut sets: Vec<Vec<usize>> = merged.into_values().collect();
        sets.sort();
        assert_eq!(
            sets,
            vec![
                vec![0, 1, 2],
                vec![3],
                vec![4],
                vec![5],
                vec![6],
                vec![7],
                vec![8]
            ],
            "only the two views of one junction at one wall merge"
        );
    }

    // ---- arm consensus ------------------------------------------------------------------------

    /// Reads for `arm_vote`: (molecule, gene-left bases, wall index).
    fn arm_reads(spec: &[(usize, &str, usize)]) -> Vec<ArmRead> {
        spec.iter()
            .map(|&(molecule, bases, wall)| ArmRead {
                bases: bases.as_bytes().to_vec(),
                wall,
                molecule,
            })
            .collect()
    }

    fn arm_str(a: &ArmConsensus) -> (String, usize, usize) {
        (
            String::from_utf8(a.seq.clone()).unwrap(),
            a.wall,
            a.molecules,
        )
    }

    /// One vote per molecule: three copies of one molecule carrying an error at one base are
    /// one vote, and lose to two molecules that agree; a molecule whose own copies disagree
    /// abstains there (it still covers the base).
    #[test]
    fn arm_vote_counts_molecules_not_reads() {
        // gene "ACGT" | foreign "TTGCA"; molecule 0 has three copies reading G->C at foreign 2.
        let reads = arm_reads(&[
            (0, "ACGTTTCCA", 4),
            (0, "ACGTTTCCA", 4),
            (0, "ACGTTTCCA", 4),
            (1, "ACGTTTGCA", 4),
            (2, "ACGTTTGCA", 4),
        ]);
        assert_eq!(
            arm_str(&arm_vote(&reads).unwrap()),
            ("ACGTTTGCA".to_string(), 4, 3)
        );
        // Molecule 0's copies split 1:1 at foreign 2: it abstains but still covers the base, and
        // the other two agree: 2 of 3 covering molecules is a majority.
        let reads = arm_reads(&[
            (0, "ACGTTTCCA", 4),
            (0, "ACGTTTACA", 4),
            (1, "ACGTTTGCA", 4),
            (2, "ACGTTTGCA", 4),
        ]);
        assert_eq!(arm_str(&arm_vote(&reads).unwrap()).0, "ACGTTTGCA");
        // With only one other molecule voting, the abstention leaves 1 of 2: unresolved.
        let reads = arm_reads(&[
            (0, "ACGTTTCCA", 4),
            (0, "ACGTTTACA", 4),
            (1, "ACGTTTGCA", 4),
        ]);
        assert_eq!(arm_str(&arm_vote(&reads).unwrap()).0, "ACGTTTNCA");
    }

    /// A disagreement inside the arm is written `N`, not a stop; `N`s at either outer end are
    /// trimmed; each side stops at the first base fewer than two molecules cover.
    #[test]
    fn arm_vote_writes_n_inside_trims_ends_and_stops_below_two_molecules() {
        // Gene | foreign: molecule 0 GAACG|TTTGCAA, molecule 1 GACCG|TTTGCAC, molecule 2 ACG|TTTGC.
        // Third gene base from the wall: A, C, A -> A (2 of 3). Last foreign base: A vs C with
        // two molecules covering -> N, at the outer end -> trimmed.
        let reads = arm_reads(&[
            (0, "GAACGTTTGCAA", 5),
            (1, "GACCGTTTGCAC", 5),
            (2, "ACGTTTGC", 3),
        ]);
        let a = arm_vote(&reads).unwrap();
        assert_eq!(arm_str(&a), ("GAACGTTTGCA".to_string(), 5, 3));
        // Without molecule 2 that gene base is a 1:1 split inside the arm: N, kept.
        let a = arm_vote(&reads[..2]).unwrap();
        assert_eq!(arm_str(&a), ("GANCGTTTGCA".to_string(), 5, 2));
        // A base covered by one molecule only ends the side.
        let reads = arm_reads(&[(0, "TTACGTGGG", 5), (1, "CGTGG", 2)]);
        assert_eq!(
            arm_str(&arm_vote(&reads).unwrap()),
            ("CGTGG".to_string(), 2, 2)
        );
    }

    /// Thin arms: one molecule (however many reads) builds nothing; a side left empty after
    /// trimming builds nothing.
    #[test]
    fn arm_vote_needs_two_molecules_and_both_sides() {
        let one = arm_reads(&[(0, "ACGTTTGCA", 4), (0, "ACGTTTGCA", 4)]);
        assert_eq!(arm_vote(&one), None);
        // The two molecules disagree at the only foreign base both cover.
        let split = arm_reads(&[(0, "ACGTA", 4), (1, "ACGTC", 4)]);
        assert_eq!(arm_vote(&split), None);
        let ok = arm_reads(&[(0, "ACGTA", 4), (1, "ACGTA", 4)]);
        assert_eq!(
            arm_str(&arm_vote(&ok).unwrap()),
            ("ACGTA".to_string(), 4, 2)
        );
    }

    /// A candidate for `arm_consensus`: gene-left bases with the gene's wall at `wall`, stored
    /// gene-left or reverse-complemented, with its own wall observation `obs` on the straddle's
    /// side.
    fn arm_cand(
        name: &str,
        umi: &str,
        gene_left_bases: &[u8],
        wall: usize,
        stored_gene_left: bool,
        obs: kmer_wall::WallObs,
    ) -> Candidate {
        let mut c = cand(0, None, "", name);
        c.umi = umi.to_string();
        c.gene_left = stored_gene_left;
        if stored_gene_left {
            c.seq = gene_left_bases.to_vec();
            c.walls.right_end = Some(obs);
            c.walls.right_end_x = Some(wall);
        } else {
            c.seq = super::super::reads::revcomp(gene_left_bases);
            c.walls.left_end = Some(obs);
            c.walls.left_end_x = Some(gene_left_bases.len() - 1 - wall);
        }
        c
    }

    /// `arm_consensus`: members vote only at their own wall when it IS the modal wall, whichever
    /// strand the read was stored on; fragments group into molecules by tag, untagged ones by
    /// footprint, and a fragment's two reads are one molecule.
    #[test]
    fn arm_consensus_votes_by_own_wall_and_molecule() {
        let k = 23;
        let gene = pseudo_dna(60, 11);
        let foreign = pseudo_dna(60, 13);
        let obs = kmer_wall::WallObs {
            contig: 0,
            right: true,
            g: 1_000,
        };
        let off = kmer_wall::WallObs { g: 1_001, ..obs };
        // Read i: gene[gs..] + foreign[..fe], wall at 60 - gs.
        let read = |gs: usize, fe: usize| [&gene[gs..], &foreign[..fe]].concat();
        let mut be = mk_arm(0, 5, None);
        be.wall = Some(("chr1".to_string(), 1_000));
        be.junction_right = Some(true);
        let name = |_: u16| "chr1".to_string();
        let a = arm_cand("a", "AAA-CCC", &read(10, 40), 50, true, obs);
        let b = arm_cand("b", "GGG-TTT", &read(20, 50), 40, false, obs);
        // Two copies of molecule b under another name (same tag): one vote.
        let b2 = arm_cand("b2", "GGG-TTT", &read(5, 55), 55, true, obs);
        // A member whose own wall is one base off never votes, however long it reaches.
        let o = arm_cand("o", "ACA-CAC", &read(0, 60), 60, true, off);
        let refs = [&a, &b, &b2, &o];
        let arm = arm_consensus(&refs, &be, k, &name).unwrap();
        // Gene side: molecules a (50 gene bases) and b (40 from b, 55 from b2) -> 50 bases at
        // depth 2. Foreign: a 40, b 55 -> 40.
        assert_eq!(arm.molecules, 2);
        assert_eq!(arm.wall, 50);
        assert_eq!(arm.seq, read(10, 40));
        // Without b's tag the two names are two fragments at different footprints: three votes.
        let mut b2u = arm_cand("b2", "", &read(5, 55), 55, true, obs);
        let mut bu = arm_cand("b", "", &read(20, 50), 40, false, obs);
        let arm = arm_consensus(&[&a, &bu, &b2u], &be, k, &name).unwrap();
        assert_eq!(arm.molecules, 3);
        assert_eq!(arm.seq, read(10, 50));
        // ...but at one footprint (both ends within the copy window) they are one molecule.
        b2u.seq = read(20, 51);
        b2u.walls.right_end_x = Some(40);
        assert_eq!(
            arm_consensus(&[&a, &bu, &b2u], &be, k, &name)
                .unwrap()
                .molecules,
            2
        );
        // And two reads of one fragment (one name) are one molecule whatever their footprints.
        bu.qname = b"frag".to_vec();
        b2u.qname = b"frag".to_vec();
        b2u.seq = read(0, 30);
        b2u.walls.right_end_x = Some(60);
        assert_eq!(
            arm_consensus(&[&a, &bu, &b2u], &be, k, &name)
                .unwrap()
                .molecules,
            2
        );
        // No wall on the breakend, or only one voting molecule: nothing.
        let mut nowall = be.clone();
        nowall.wall = None;
        assert_eq!(arm_consensus(&refs, &nowall, k, &name), None);
        assert_eq!(arm_consensus(&[&a, &o], &be, k, &name), None);
    }

    /// The arm columns: spelled on the gene's forward strand (as built when the junction is
    /// right of the gene, reverse-complemented when left), `arm_wall` on the gene base at the
    /// wall, and `arm_junction` measured on the arm itself, from its wall and where the foreign
    /// locus spells it (`arm_foreign_from`), whatever the representative read's straddle says
    /// (audit 7 C7-029: it was the straddle's junction, carried over only where the straddle sat
    /// on the arm exactly, so a straddle carrying one read's error left it NA).
    #[test]
    fn arm_columns_orientation_and_junction() {
        // Built gene-left: gene GGGGCCAT (8 bases), foreign TTAGACCGT; the foreign locus spells
        // the arm from offset 7 (one base of microhomology).
        let built = b"GGGGCCATTTAGACCGT";
        let mut be = mk_arm(0, 5, None);
        be.arm = Some(ArmConsensus {
            seq: built.to_vec(),
            wall: 8,
            molecules: 4,
        });
        be.arm_foreign_from = Some(7);
        be.junction_right = None;
        assert_eq!(be.arm_columns(), None, "no side, no orientation");
        be.junction_right = Some(true);
        assert_eq!(
            be.arm_columns(),
            Some((
                String::from_utf8(built.to_vec()).unwrap(),
                7,
                Some((6, 8)),
                4
            ))
        );
        // Gene right of the junction: written reverse-complemented, the wall's gene base is the
        // first gene base (offset 17 - 8 = 9), the junction reflected.
        be.junction_right = Some(false);
        let rc = String::from_utf8(super::super::reads::revcomp(built)).unwrap();
        assert_eq!(be.arm_columns(), Some((rc.clone(), 9, Some((8, 10)), 4)));
        assert_eq!(
            &rc[9..10],
            "A",
            "the gene base at the wall (built: T at 7 -> A)"
        );
        // The representative straddle does not decide it: one carrying a read's error (or none)
        // leaves the arm's own junction as it is.
        be.straddle_seq = "CCATTGAG".to_string();
        be.straddle_gene_left = true;
        be.straddle_wall = Some(4);
        be.foreign_from = Some(3);
        assert_eq!(be.arm_columns().unwrap().2, Some((8, 10)));
        be.straddle_seq.clear();
        (be.straddle_wall, be.foreign_from) = (None, None);
        assert_eq!(be.arm_columns().unwrap().2, Some((8, 10)));
        // The arm's foreign side unmeasured (unplaced, or placed by sequence in a partner's
        // window): NA there, the sequence and the wall still written.
        be.arm_foreign_from = None;
        let cols = be.arm_columns().unwrap();
        assert_eq!((cols.1, cols.2), (9, None));
        // No arm: no columns.
        be.arm = None;
        assert_eq!(be.arm_columns(), None);
    }
}
