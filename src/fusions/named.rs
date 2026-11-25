//! Named breakends: the partner of a ONE-gene breakend cluster, named from its assembled
//! foreign tail when that tail is unique genome-wide (`--breakend-names`).
//!
//! A breakend is a junction seen from one side: one panel gene's reads continue into something
//! else. When that something else is another panel gene's sequence, the pair path would call the
//! fusion if it saw the partner's genome-unique k-mers; it does not when the partner side of the
//! junction is a repeat (an Alu, say) whose k-mers the index rightly excludes. The breakend
//! still carries the information: its reads, piled up past the gene-side wall and walked
//! outward, spell a tail `T`. If a stretch of `T` matches one panel locus `P` exactly and every
//! other place on the nuclear primary contigs is at least `m` edits from it (none within `m - 1`:
//! `tail_cert`), then the reads can have come from `P` and nowhere else, and the partner is
//! named. Everything is sequence: the fusion index, the reference k-mer
//! filter, the positions sidecar and the reference FASTA. No alignment field is read.
//!
//! The steps, per sample:
//!
//! 1. **Candidates (B1, sequence-defined).** Each primary record not claimed by the pair path,
//!    decoded to its bases as sequenced, is assigned to genes by its index k-mers. A read with
//!    one anchored gene (>= 3 k-mers, runner-up < 3) gets a sequence-defined wall on each end
//!    that has bases past the gene: from the outermost k-mer of the gene's modal collinear run,
//!    the gene side is extended base by base against the gene's reference, over at most
//!    `MAX_EXT` (160) bases past that k-mer, and the wall is the
//!    maximum-likelihood change point between "gene continues" (a base matches 99 times in 100)
//!    and "foreign" (one time in four). A side qualifies with >= `min_block` (8) bases past its wall. The
//!    read is a candidate when a run of 8..3k genome-novel k-mers sits within 25 positions of
//!    the gene block on a qualifying side (the longest such run wins; the first in the read on a
//!    tie). The anchor and the block are the breakend path's: `--min-anchor-kmers` (3) and
//!    `--breakend-min-straddle-block` (8) (`NameParams::min_anchor`, `min_block`; *change after
//!    v0.1.29:* they were fixed here at those values, and the flags did not reach this path).
//! 2. **Clusters.** Cross-gene technical novelty is struck (a novel k-mer in candidates of more
//!    than `CROSS_GENE_MAX` genes; a candidate left with fewer than 8 is dropped) and candidates
//!    are clustered by shared 8-windows of straddle k-mers per gene (B2's union, shared with the
//!    breakend path; no wall families). Groups of one gene, contig and side whose walls (each the
//!    lower median of its members' walls on the majority contig and side) lie within 2 bases,
//!    and whose longest gene-left straddles overlap EXACTLY by >= 15 bases, are merged (the same
//!    junction seen from both sides). The breakend path's B3b allows one mismatch in that
//!    overlap (audit 7 C7-014); this merge does not.
//! 3. **Tail.** A cluster whose members carry fewer distinct tags plus untagged fragments than
//!    `--breakend-name-min-molecules` cannot reach the support floor and is dropped first, with
//!    no row (the log's `n_kept` counts the clusters kept). Members at the cluster's modal wall
//!    (the wall the most molecules hold), oriented gene-left, are piled up from the first foreign base while >= 2 molecules vote and one base
//!    has the most votes (a molecule votes its reads' strict-majority base; a tie for the most
//!    stops the pileup, audit 7 C7-056; audit 8 G1-5; *change after v0.1.28, audit 8 G5-1:* reads
//!    voted, so two copies of one molecule could seed a base); the tail is then walked
//!    outward over every read of the member fragments (a base is appended when its k-mer is in at
//!    least 2 molecules and in more molecules than the other three bases together). When the modal
//!    wall's members cannot seed it (no two at one exact wall), or the tail they seed is shorter
//!    than the placement floor, the members on the side most of them leave the gene by are re-cut
//!    at the wall that keeps the most of them (ties: nearest the gene) and piled up there, the
//!    longer of the two tails is kept (ties: the modal one), and the junction's wall span (step
//!    5) reaches the farthest wall piled from (`modal_seed`, `recut_seed`; *change after v0.1.27,
//!    audit 7 C7-006:* such a cluster was skipped with no row, count or reason; the too-short
//!    case is fix review F5-4). A cluster that still yields no seed is a `no_seed`
//!    row (TSV only; `n_no_seed` in the log).
//! 4. **Placement and partner.** The tail is placed by the modal diagonal of its k-mers, the
//!    rule the breakend route places foreign arms by (`breakends::modal_diagonal`): its
//!    sampled genome-unique k-mers first, else the occurrences of all its k-mers in the
//!    panel's gene bodies (transcript span +- 1 kb, repeats included). Placement only PROPOSES
//!    the partner locus; the certificate (step 6) alone proves it, whichever route proposed it
//!    (`placed_by`). In practice the panel route proposes the named tails: a tail carrying a
//!    panel gene's genome-unique k-mers puts two genes in its read, which the pair path claims.
//!    A tail neither route places is an `unplaced` row when it could hold the placement
//!    floor's k-mers (`breakends::placement_min_len`, `k + 3 - 1` bases); a shorter one can
//!    never be placed: it is counted (`ShortTails`, log and QC JSON) and is a `short_tail` row
//!    (*change after v0.1.27, fix review F5-4:* counted only). Along the diagonal, the maximum-likelihood change point from
//!    "untemplated" to "the partner's reference" (`segment`) gives the partner's first base
//!    `P` and `untemplated_len`. Kept when `P` is not within 2 kb of the wall (a local event)
//!    and not inside the own gene's body padded by `BODY_PAD`; the partner GENE is the one whose
//!    unpadded annotated body holds `P` (else whose padded body does), a tie named `GENE1/GENE2`
//!    (`partners_at`). A tail that is local, in its own gene or in no panel gene has no row
//!    (counted in the log and the QC JSON). `ell` = the longest exact stretch of the tail at `P`;
//!    one shorter than `ell_min(margin)` (24 at margin 2, 36 at 3) is `short`, never certified.
//!
//!    The wall, in two steps. B1's wall compares the read with the gene's continuation only, so
//!    partner sequence similar to it drags the wall through the homology. Once the tail is
//!    placed, `segment` compares the junction with BOTH references (gene continuation and the
//!    partner along the diagonal) over the gene-side bases B1 read and the placed tail: gene,
//!    untemplated, partner. Its wall is the one reported, with every equally likely wall as
//!    `wall_lo`..`wall_hi` (exact microhomology; the point gives it to the gene), and when it
//!    moved, the tail is re-cut there before the partner, the junction test, the named stretch
//!    and the certificate are taken.
//! 5. **Junction-consistent support.** The records that stand for the junction are those of the
//!    member fragments whose one-sided wall lies in the junction's wall span — from the
//!    two-reference interval to the farthest member one-sided wall on the seed's side (*change
//!    after v0.1.27:* to the modal wall, so one more molecule sharing a short read's wall could
//!    leave the others outside and remove the call), ends included, so a read that ends
//!    inside partner homology (its own wall short of the modal one) counts — each re-cut at the
//!    reported wall (`recut_at_named_wall`, C6-012) and kept only with >= `min_block` (8) bases
//!    past it, then extended by a mate that starts with its last >= `MATE_OVERLAP` (30) bases
//!    exactly (`extend_by_mates`; bases only, molecule counts unchanged). They are piled up again
//!    from that wall, and a fragment carries the named junction when one of these records agrees
//!    with `T` for `n_i` bases in the maximum-likelihood sense
//!    (change point between "same sequence", match 0.99, and "unrelated sequence", match `p0_i`,
//!    the chance agreement of two sequences with these base compositions, held to 0.001..0.98;
//!    `n_i` = `max(8, ceil(8 ln 4 / -ln p0_i))`, which keeps the false-carry probability at 4^-8
//!    under that null), or for its whole tail when shorter. Support = independent molecules
//!    among carrying fragments (`molecules.rs`). Every pileup base must be shown by >= 2 molecules whose own
//!    base agrees; the tail is cut where that fails, and walked only when it does not.
//! 6. **Certificate** (`tail_cert.rs`) of `S` (that longest exact stretch) at its own position
//!    at `P`, genome-wide, at margin `m`.
//!
//! A named breakend is a call of its own class (`named_breakend`): it is reported in the calls
//! TSV and the VCF with its margin. It is not a bridge arm and takes no chaining slot.

use std::collections::{HashMap, HashSet};
use std::path::Path;

use anyhow::{Context, Result};
use rust_htslib::bam::{self, Read};
use tracing::info;

use crate::fusion_index::FusionIndex;
use crate::kmer::{kmer_iter, kmer_iter_stranded};
use crate::reference_kmers::ReferenceKmers;
use crate::reference_positions::{sampled, Hit, ReferencePositions};

use super::molecules::{
    record_umi_and_source, whole_fragment_molecules, Arm, JunctionRead, OtherRead,
};
use super::tail_cert::{self, CertQuery, Verdict};

/// A straddle may start this many k-mer positions past the gene block.
const ADJ: usize = 25;
/// Most novel k-mers in a straddle: 3k.
const MAX_STRADDLE_FACTOR: usize = 3;
/// A novel k-mer seen in candidates of more genes than this is technical and struck.
const CROSS_GENE_MAX: usize = 2;
/// Collinear gene k-mers share a diagonal within this slop.
const DIAG_SLOP: i64 = 8;
/// Molecules that must vote for a pileup base (audit 8 G5-1: reads), and that must show one.
const DEPTH: usize = 2;
/// Shortest tail matched exactly at the partner locus (two disjoint 12-mer seeds): the margin-2
/// floor. A margin `m` certificate cuts the tail into `m` disjoint 12-mer seeds, so the floor in
/// force is [`ell_min`].
pub(crate) const ELL_MIN: usize = 24;

/// The shortest tail the certificate at `margin` can scan: `max(ELL_MIN, 12 x margin)` (24 at
/// margin 2, 36 at margin 3). A shorter tail is `short`, never scanned (audit 7 C7-057: at margin
/// 3 a 24-35-base tail was reported `cert-fail`, whose FILTER says another locus lies within
/// that many edits, though no locus was looked for).
pub(crate) fn ell_min(margin: usize) -> usize {
    ELL_MIN.max(12 * margin)
}
/// A partner locus this close to the wall is a local event.
const LOCAL_MAX_DIST: i64 = 2_000;
/// Gene bodies: transcript span +- this.
const BODY_PAD: i64 = 1_000;
/// Walk safety bound (the walk also stops on any repeated k-mer).
const WALK_MAX: usize = 100_000;
/// Change-point scores of the wall: gene continues (match 0.99) vs foreign (match 1/4).
fn wall_scores() -> (f64, f64) {
    ((0.99f64 / 0.25).ln(), (0.01f64 / 0.75).ln())
}

pub(crate) struct NameParams {
    /// Edit margin a named tail must hold genome-wide (2 or 3).
    pub margin: usize,
    /// Independent molecules carrying the named junction.
    pub min_molecules: usize,
    /// Workers for the certificate's reference scan.
    pub threads: usize,
    /// Pass 1's UMI census: whether a read-name tag is the sample barcode (`molecules::UmiCensus`).
    pub umi: super::molecules::UmiCensus,
    /// The run's read policy (`read_policy::ReadPolicy`): which records are calling reads.
    pub policy: crate::read_policy::ReadPolicy,
    /// Gene k-mers that anchor a read, and the runner-up gene's ceiling (`--min-anchor-kmers`).
    pub min_anchor: usize,
    /// Fewest novel k-mers in a straddle; fewest foreign bases past a qualifying wall
    /// (`--breakend-min-straddle-block`).
    pub min_block: usize,
}

/// One named (or evaluated) breakend.
#[derive(Clone, Debug)]
pub(crate) struct NamedBreakend {
    pub gene_idx: u32,
    /// The partner gene(s), in genomic order (`partners_at`): one gene, or the genes tied for
    /// the placed position, named together as `GENE1/GENE2`.
    pub partners: Vec<u32>,
    /// Contig of the gene, 0-based coordinate of the last gene base, and +1 when the foreign
    /// sequence follows it on the reference (-1 when it precedes it).
    pub wall_chrom: String,
    pub wall_pos0: i64,
    /// Every equally likely wall (0-based, genomic order; `segment`): the two references explain
    /// `wall_hi0 - wall_lo0` bases equally (exact microhomology). `wall_pos0` is the end that
    /// gives them to the gene.
    pub wall_lo0: i64,
    pub wall_hi0: i64,
    pub wall_dir: i8,
    pub p_chrom: String,
    /// 1-based position of the partner's first base (the first tail base past the untemplated
    /// stretch) at the partner locus; `p_strand` the direction the tail runs from it.
    pub p_pos: i64,
    /// Bases from `p_pos` to the named partner's annotated body (`tx_start`..`tx_end`): 0 inside
    /// it, more when the partner was named by the body padded by `BODY_PAD` because no
    /// annotated body holds the position; `None` unplaced (audit 7 C7-051: undisclosed).
    pub partner_dist_to_tx: Option<i64>,
    pub p_strand: char,
    /// Tail bases between the gene wall and the partner's first base that neither explains
    /// (the maximum-likelihood untemplated stretch, `segment`).
    pub untemplated_len: usize,
    /// The untemplated stretch's bases (`untemplated_len` of them), read from the gene wall
    /// toward the partner as the tail is; empty when there are none or the tail is unplaced. The
    /// VCF writes them into both records' `ALT` (C6-009).
    pub untemplated: String,
    /// How the tail was placed: `unique_kmers` or `panel_kmers` (`TailPlace::by`); empty when
    /// unplaced.
    pub placed_by: &'static str,
    /// Longest exact stretch at P of the stage-1 tail, and of the junction-consistent tail.
    pub ell_v1: usize,
    pub ell: usize,
    /// Bases from the partner's first base to the named tail's first base, and the 1-based
    /// position of that base at P.
    pub tail_offset: usize,
    pub tail_pos: i64,
    /// The named tail S: `ell` bases that are the partner's reference at `tail_pos`. For an
    /// `unplaced` row, the tail consensus that could not be placed.
    pub tail: String,
    pub support: usize,
    pub n_footprints: usize,
    pub n_tags: Option<usize>,
    pub n_starts: usize,
    pub n_carry_frags: usize,
    pub n_member_frags: usize,
    pub n_at_wall: usize,
    pub seed_len: usize,
    pub covered: usize,
    pub walked: bool,
    /// Certificate verdicts at margins 2 and 3 (`None` when not evaluated).
    pub cert_m2: Option<&'static str>,
    pub cert_m3: Option<&'static str>,
    /// `named`, or why not.
    pub verdict: &'static str,
    /// The cluster's member fragments (evidence-BAM membership: a re-run over the evidence BAM
    /// sees every read the tail was built from).
    pub members: Vec<Vec<u8>>,
}

impl NamedBreakend {
    pub(crate) fn is_named(&self) -> bool {
        self.verdict == "named"
    }
    /// The partner the call is keyed on: the first of `partners` in genomic order.
    pub(crate) fn partner_idx(&self) -> u32 {
        self.partners[0]
    }
    /// The partners' common transcription strand, or `.` when they disagree (a tie of genes on
    /// opposite strands has no 5'->3' reading).
    fn partner_strand<HS: std::hash::BuildHasher + Sync>(&self, index: &FusionIndex<HS>) -> char {
        let strand = |g: u32| index.gene_strands.get(g as usize).copied().unwrap_or('.');
        let s0 = strand(self.partner_idx());
        if self.partners.iter().all(|&g| strand(g) == s0) {
            s0
        } else {
            '.'
        }
    }
    /// The largest margin the name holds at among those evaluated (3 means "at least 3").
    pub(crate) fn achieved_margin(&self) -> Option<usize> {
        if self.cert_m3 == Some("pass") {
            Some(3)
        } else if self.cert_m2 == Some("pass") {
            Some(2)
        } else {
            None
        }
    }
    /// Bases both references explain equally at the junction: the width of the wall interval.
    pub(crate) fn microhomology(&self) -> i64 {
        self.wall_hi0 - self.wall_lo0
    }
    /// The name holds at margin 2 but not at 3: its tail is 2 edits from another locus.
    pub(crate) fn thin_margin(&self) -> bool {
        self.achieved_margin() == Some(2)
    }
    /// Foreign sequence follows the gene on the reference.
    pub(crate) fn gene_left(&self) -> bool {
        self.wall_dir > 0
    }
    /// The call's 5'->3' partner order (see `orient`), from the genes' transcription strands.
    pub(crate) fn orientation<HS: std::hash::BuildHasher + Sync>(
        &self,
        index: &FusionIndex<HS>,
    ) -> Orientation {
        let strand = |g: u32| index.gene_strands.get(g as usize).copied().unwrap_or('.');
        orient(
            strand(self.gene_idx),
            self.partner_strand(index),
            self.wall_dir,
            self.p_strand,
        )
    }
    /// (5' gene, 3' gene) when the orientation is determined; the partner side is
    /// `partner_idx()`, displayed as `partner_name`.
    pub(crate) fn five_three<HS: std::hash::BuildHasher + Sync>(
        &self,
        index: &FusionIndex<HS>,
    ) -> Option<(u32, u32)> {
        match self.orientation(index) {
            Orientation::GeneFivePrime => Some((self.gene_idx, self.partner_idx())),
            Orientation::PartnerFivePrime => Some((self.partner_idx(), self.gene_idx)),
            Orientation::Undetermined(_) => None,
        }
    }
}

/// A named breakend's 5'->3' partner order.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Orientation {
    /// The breakend's own gene is the 5' partner (its promoter drives the fusion).
    GeneFivePrime,
    /// The named partner is the 5' partner.
    PartnerFivePrime,
    /// No sense reading exists, or a strand is unknown: the reason (`antisense`,
    /// `strand_unknown`). Never guessed: the call keeps gene-index order.
    Undetermined(&'static str),
}

impl Orientation {
    /// `5to3` when determined, else the reason.
    pub(crate) fn reason(self) -> &'static str {
        match self {
            Orientation::GeneFivePrime | Orientation::PartnerFivePrime => "5to3",
            Orientation::Undetermined(r) => r,
        }
    }
}

/// A named breakend's 5'->3' order, from sequence geometry alone (no alignment field).
///
/// Read the junction molecule gene-left: the gene up to its wall, then the tail. On that strand
/// the gene is traversed along the reference's `+` strand when the foreign sequence follows it on
/// the reference (`wall_dir > 0`), else along `-`; the partner along `p_strand`, the strand the
/// tail matches its locus on. A fusion transcript runs from the 5' partner's promoter across the
/// junction into the 3' partner, reading BOTH genes sense. So:
///
/// - gene and partner both sense on this strand: the gene is 5' (it keeps its 5' end, the wall
///   is downstream in it, and transcription continues into the partner);
/// - both antisense: the other strand reads both sense, so the partner is 5';
/// - one sense, one antisense (head-to-head or tail-to-tail): no strand reads both genes sense,
///   so there is no 5'->3' order — `antisense`;
/// - a gene strand or `p_strand` not `+`/`-`: `strand_unknown`.
pub(crate) fn orient(
    gene_strand: char,
    partner_strand: char,
    wall_dir: i8,
    p_strand: char,
) -> Orientation {
    let known = |c: char| c == '+' || c == '-';
    if !known(gene_strand) || !known(partner_strand) || !known(p_strand) || wall_dir == 0 {
        return Orientation::Undetermined("strand_unknown");
    }
    let r_gene = if wall_dir > 0 { '+' } else { '-' };
    match (r_gene == gene_strand, p_strand == partner_strand) {
        (true, true) => Orientation::GeneFivePrime,
        (false, false) => Orientation::PartnerFivePrime,
        _ => Orientation::Undetermined("antisense"),
    }
}

pub(crate) struct NameReport {
    /// Every candidate that reached the support stage (named or not), in cluster order.
    pub rows: Vec<NamedBreakend>,
    /// Tails too short to hold the placement floor's k-mers (`breakends::placement_min_len`):
    /// they can never be placed, so they get no row; counted here (log and QC JSON), split
    /// into those shorter than one k-mer and those of `k` up to the floor.
    pub short_tails: ShortTails,
    /// Placed tails rejected before a row is built: the partner's first base within
    /// `LOCAL_MAX_DIST` of the wall or inside the gene's own padded body (`local_or_own`), or in
    /// no panel gene's padded body (`not_panel`). No row; counted (log and QC JSON, audit 7
    /// C7-050: log only, though CONFIGURATION.md said every placed tail is written).
    pub placed_local_or_own: usize,
    pub placed_not_panel: usize,
}

/// Counts of the tails below the placement floor (`NameReport::short_tails`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct ShortTails {
    /// The floor itself: `k + PLACE_MIN_KMER_HITS - 1` bases.
    pub floor: usize,
    /// Tails shorter than `k` (no k-mer at all).
    pub below_k: usize,
    /// Tails of `k` bases up to `floor - 1` (fewer k-mers than the floor).
    pub below_floor: usize,
}

impl NameReport {
    /// The calls: one per gene pair, the best-supported (first on ties).
    pub(crate) fn calls(&self) -> Vec<&NamedBreakend> {
        let mut best: Vec<&NamedBreakend> = Vec::new();
        for r in self.rows.iter().filter(|r| r.is_named()) {
            let key = pair_key(r.gene_idx, r.partner_idx());
            match best
                .iter_mut()
                .find(|b| pair_key(b.gene_idx, b.partner_idx()) == key)
            {
                Some(b) => {
                    if r.support > b.support {
                        *b = r;
                    }
                }
                None => best.push(r),
            }
        }
        best
    }
}

/// Evidence-BAM tags for the named calls' member fragments: (fragment, `NB<n> <gene>`).
pub(crate) fn evidence_tags<HS: std::hash::BuildHasher + Sync>(
    rep: &NameReport,
    index: &FusionIndex<HS>,
) -> Vec<(Vec<u8>, String)> {
    let mut out = Vec::new();
    for (i, c) in rep.calls().into_iter().enumerate() {
        let tag = format!("NB{} {}", i + 1, index.gene_names[c.gene_idx as usize]);
        for q in &c.members {
            out.push((q.clone(), tag.clone()));
        }
    }
    out
}

/// The calls as the HTML report's named-breakends table shows them (`NB<n>` as in the VCF).
pub(crate) fn report_entries<HS: std::hash::BuildHasher + Sync>(
    rep: &NameReport,
    index: &FusionIndex<HS>,
) -> Vec<crate::fusion_report::NamedEntry> {
    rep.calls()
        .into_iter()
        .enumerate()
        .map(|(i, c)| crate::fusion_report::NamedEntry {
            id: format!("NB{}", i + 1),
            gene: index.gene_names[c.gene_idx as usize].clone(),
            partner: partner_name(c, index),
            fusion: fusion_name(c, index),
            partner_order: order_label(c, index).to_string(),
            orientation_reason: c.orientation(index).reason().to_string(),
            margin: c.achieved_margin().unwrap_or(0),
            thin_margin: c.thin_margin(),
            n_molecules: c.support,
            tail_len: c.ell,
            untemplated_len: c.untemplated_len,
            partner_locus: format!("{}:{}({})", c.p_chrom, c.p_pos, c.p_strand),
            wall: if c.wall_hi0 > c.wall_lo0 {
                format!(
                    "{}:{} (microhomology: wall anywhere in {}-{})",
                    c.wall_chrom,
                    c.wall_pos0 + 1,
                    c.wall_lo0 + 1,
                    c.wall_hi0 + 1
                )
            } else {
                format!("{}:{}", c.wall_chrom, c.wall_pos0 + 1)
            },
            junction_side: if c.gene_left() { "right" } else { "left" }.to_string(),
            key: crate::fusion_report::named_pileup_key(
                &format!("NB{}", i + 1),
                &index.gene_names[c.gene_idx as usize],
                &partner_name(c, index),
            ),
            tail: c.tail.clone(),
            n_fragments: c.n_carry_frags,
            members: c
                .members
                .iter()
                .take(crate::fusion_report::MAX_NAMED_MEMBERS)
                .map(|q| String::from_utf8_lossy(q).into_owned())
                .collect(),
            n_members: c.members.len(),
            geo: Some(crate::fusion_report::NamedGeo {
                gene_idx: c.gene_idx,
                partner_idx: c.partner_idx(),
                wall: c.wall_pos0 + 1,
                wall_iv: (c.wall_hi0 > c.wall_lo0).then_some((c.wall_lo0 + 1, c.wall_hi0 + 1)),
                foreign_right: c.gene_left(),
                p_pos: c.p_pos,
                p_strand: c.p_strand,
                tail_len: c.ell,
                gene_5p: c.five_three(index).map(|(a, _)| a == c.gene_idx),
            }),
        })
        .collect()
}

/// The partner as every output names it: the gene, or the tied genes joined by `/` in genomic
/// order (`GENE1/GENE2`).
pub(crate) fn partner_name<HS: std::hash::BuildHasher + Sync>(
    c: &NamedBreakend,
    index: &FusionIndex<HS>,
) -> String {
    c.partners
        .iter()
        .map(|&g| index.gene_names[g as usize].as_str())
        .collect::<Vec<_>>()
        .join("/")
}

/// The A/B label of a tied call, keyed by the partner index it stands for: `None` when the
/// partner is one gene.
fn tie_label<HS: std::hash::BuildHasher + Sync>(
    c: &NamedBreakend,
    index: &FusionIndex<HS>,
) -> Option<(u32, String)> {
    (c.partners.len() > 1).then(|| (c.partner_idx(), partner_name(c, index)))
}

/// The call's name: `5'::3'` when the orientation is determined, else gene-index order.
pub(crate) fn fusion_name<HS: std::hash::BuildHasher + Sync>(
    c: &NamedBreakend,
    index: &FusionIndex<HS>,
) -> String {
    let (a, b) = c
        .five_three(index)
        .unwrap_or_else(|| pair_key(c.gene_idx, c.partner_idx()));
    let name = |g: u32| {
        if g == c.partner_idx() {
            partner_name(c, index)
        } else {
            index.gene_names[g as usize].clone()
        }
    };
    format!("{}::{}", name(a), name(b))
}

/// `5to3` when `fusion_name` is in 5'->3' order, `index` when it is in gene-index order.
pub(crate) fn order_label<HS: std::hash::BuildHasher + Sync>(
    c: &NamedBreakend,
    index: &FusionIndex<HS>,
) -> &'static str {
    if c.five_three(index).is_some() {
        "5to3"
    } else {
        "index"
    }
}

/// The calls as the call rows (calls parquet and TSV) carry them, `NB<n>` in `calls()` order as
/// in the VCF and the HTML report.
pub(crate) fn call_rows<HS: std::hash::BuildHasher + Sync>(
    rep: &NameReport,
    index: &FusionIndex<HS>,
) -> Vec<super::emit::NamedCallRow> {
    rep.calls()
        .into_iter()
        .enumerate()
        .map(|(i, c)| super::emit::NamedCallRow {
            id: format!("NB{}", i + 1),
            pair_key: pair_key(c.gene_idx, c.partner_idx()),
            partner_label: tie_label(c, index),
            five_three: c.five_three(index),
            orientation_reason: c.orientation(index).reason(),
            n_fragments: c.n_carry_frags,
            n_molecules: c.support,
            margin: c.achieved_margin().unwrap_or(0),
            thin_margin: c.thin_margin(),
            tail_len: c.ell,
            // Placed calls only (an unplaced tail is never a call): the gene's wall, 1-based, with
            // its side, and the partner's first base with the direction the tail runs from it.
            site: matches!(c.p_strand, '+' | '-').then(|| super::emit::NamedSite {
                gene: c.gene_idx,
                wall: c.wall_pos0 + 1,
                gene_below: c.gene_left(),
                partner_pos: c.p_pos,
                partner_up: c.p_strand == '+',
                microhomology: c.wall_hi0 - c.wall_lo0,
            }),
        })
        .collect()
}

fn pair_key(a: u32, b: u32) -> (u32, u32) {
    (a.min(b), a.max(b))
}

// ---------------------------------------------------------------------------------------------
// Sequence helpers

fn code(b: u8) -> u8 {
    match b {
        b'A' => 0,
        b'C' => 1,
        b'G' => 2,
        b'T' => 3,
        _ => 4,
    }
}

fn revcomp(s: &[u8]) -> Vec<u8> {
    super::reads::revcomp(s)
}

/// A panel gene's body: transcript span +- BODY_PAD, uppercase.
struct Body {
    chrom: String,
    /// 0-based genome coordinate of `seq[0]`.
    lo0: i64,
    seq: Vec<u8>,
}

impl Body {
    fn base(&self, gp: i64) -> Option<u8> {
        let o = gp - self.lo0;
        if o < 0 || o as usize >= self.seq.len() {
            None
        } else {
            Some(self.seq[o as usize])
        }
    }
}

/// Everything read from the reference once per run.
struct Refs {
    bodies: Vec<Body>,
    /// Gene k-mer -> (0-based start, the forward reference spells it canonically).
    positions: HashMap<u64, (i64, bool)>,
}

fn load_bodies<HS: std::hash::BuildHasher + Sync>(
    index: &FusionIndex<HS>,
    fasta: &mut crate::build_fusion_index::IndexedFasta,
) -> Result<Vec<Body>> {
    let lens: HashMap<String, usize> = fasta.sequences().into_iter().collect();
    let mut out = Vec::with_capacity(index.gene_names.len());
    for g in 0..index.gene_names.len() {
        let chrom = index.gene_chroms[g].clone();
        let len = *lens.get(&chrom).unwrap_or(&0) as i64;
        // 1-based [tx_start - 1000, tx_end + 1000], clamped: 0-based [lo0, hi0).
        let lo1 = (index.gene_tx_start[g] - BODY_PAD).max(1);
        let hi1 = (index.gene_tx_end[g] + BODY_PAD).min(len);
        let seq = if len > 0 && hi1 >= lo1 {
            let mut s = fasta.fetch(&chrom, (lo1 - 1) as usize, (hi1 - 1) as usize)?;
            s.make_ascii_uppercase();
            s
        } else {
            Vec::new()
        };
        out.push(Body {
            chrom,
            lo0: lo1 - 1,
            seq,
        });
    }
    Ok(out)
}

/// Positions of the needed gene k-mers from the index's `kmer_positions`, each strand read off
/// the reference at the recorded position (a position whose bases do not spell the k-mer is
/// dropped).
fn load_positions<HS: std::hash::BuildHasher + Sync>(
    index_path: &Path,
    needed: &HashSet<u64>,
    index: &FusionIndex<HS>,
    bodies: &[Body],
    fasta: &mut crate::build_fusion_index::IndexedFasta,
    k: usize,
) -> Result<HashMap<u64, (i64, bool)>> {
    let mut out = HashMap::with_capacity(needed.len());
    if needed.is_empty() {
        return Ok(out);
    }
    let conn = duckdb::Connection::open_with_flags(
        index_path,
        duckdb::Config::default().access_mode(duckdb::AccessMode::ReadOnly)?,
    )
    .with_context(|| {
        format!(
            "named breakends: opening {} read-only",
            index_path.display()
        )
    })?;
    let n_tab: i64 = conn.query_row(
        "SELECT count(*) FROM duckdb_tables() WHERE table_name = 'kmer_positions'",
        [],
        |r| r.get(0),
    )?;
    anyhow::ensure!(
        n_tab > 0,
        "--breakend-names needs the fusion index's kmer_positions table; rebuild the index"
    );
    let mut st = conn.prepare("SELECT kmer_hash, chrom, pos FROM kmer_positions")?;
    let mut rows = st.query([])?;
    let mut raw: Vec<(u64, String, i64)> = Vec::new();
    while let Some(r) = rows.next()? {
        let h = r.get::<_, i64>(0)? as u64;
        if !needed.contains(&h) {
            continue;
        }
        let pos: i32 = r.get(2)?;
        if pos < 0 {
            continue;
        }
        raw.push((h, r.get(1)?, pos as i64));
    }
    for (h, chrom, pos) in raw {
        if out.contains_key(&h) {
            continue;
        }
        // The k-mer's own gene body usually holds it; the FASTA otherwise.
        let from_body = index
            .kmer_to_gene
            .get(&h)
            .map(|&g| &bodies[g as usize])
            .filter(|b| b.chrom == chrom)
            .and_then(|b| {
                let o = pos - b.lo0;
                (o >= 0 && (o as usize) + k <= b.seq.len())
                    .then(|| b.seq[o as usize..o as usize + k].to_vec())
            });
        let bases = match from_body {
            Some(b) => b,
            None => {
                let mut s = fasta.fetch(&chrom, pos as usize, pos as usize + k - 1)?;
                s.make_ascii_uppercase();
                s
            }
        };
        if let Some((hc, _, fwd)) = kmer_iter_stranded(&bases, k).next() {
            if hc == h && bases.len() == k {
                out.insert(h, (pos, fwd));
            }
        }
    }
    Ok(out)
}

// ---------------------------------------------------------------------------------------------
// B1: candidates by sequence

/// The wall of one candidate: gene contig, 0-based last gene base, foreign direction.
#[derive(Clone, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
struct Wall {
    chrom: String,
    pos: i64,
    dir: i8,
}

#[derive(Clone)]
struct Cand {
    rec: usize,
    gene: u32,
    novel: Vec<u64>,
    /// The straddle run's bases, oriented gene-left.
    strad: Vec<u8>,
    wall: Wall,
    /// The read oriented gene-left; `fstart` = index of its first foreign base.
    oseq: Vec<u8>,
    fstart: usize,
    /// Index in `oseq` of the first base of the outermost k-mer of the gene's modal collinear
    /// run on the wall's side: from there to the wall the read is mapped onto the gene by that
    /// run's diagonal (the bases the wall model scored), so the junction's segmentation may move
    /// the wall anywhere in it.
    gstart: usize,
}

/// One record kept for candidate evaluation (bases as sequenced).
struct Rec {
    qname: Vec<u8>,
    umi: String,
    /// `umi` came from the read name (no `RX`): subject to the barcode guard.
    umi_from_name: bool,
    seq: Vec<u8>,
    gene: u32,
}

/// The read's index hits: (offset, canonical, read spells it canonically, gene).
fn index_hits<HS: std::hash::BuildHasher + Sync>(
    seq: &[u8],
    k: usize,
    index: &FusionIndex<HS>,
) -> Vec<(usize, u64, bool, u32)> {
    kmer_iter_stranded(seq, k)
        .filter_map(|(h, off, fwd)| index.kmer_to_gene.get(&h).map(|&g| (off, h, fwd, g)))
        .collect()
}

/// gene1 (most k-mers, ties to the lower index) and its count, and the runner-up's count.
fn top_genes(hits: &[(usize, u64, bool, u32)]) -> Option<(u32, usize, usize)> {
    let mut cnt: HashMap<u32, usize> = HashMap::new();
    for h in hits {
        *cnt.entry(h.3).or_insert(0) += 1;
    }
    let mut v: Vec<(u32, usize)> = cnt.into_iter().collect();
    v.sort_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(&b.0)));
    let (g1, n1) = *v.first()?;
    let n2 = v.get(1).map_or(0, |x| x.1);
    Some((g1, n1, n2))
}

/// Novel runs of the read on each side of the gene block, and whether a run qualifies on a side:
/// `min_block..=3k` novel k-mers starting 0..=ADJ positions past the gene block (right) or ending
/// 0..=ADJ before it (left). Returns `(start offset, novel k-mers, right side)` of the longest
/// qualifying run (first on ties), given which sides may qualify.
///
/// Runs are collected over the whole read, so the 3k cap reads a run's own length (audit 7
/// C7-054): a longer run is a long novel insertion on either side, as the breakend route's
/// `choose_straddle` reads it. Runs used to be collected inside a window one position wider on
/// the left, and the cap read the cut length: a long run at the full gap was taken on the right
/// and refused on the left, so a read's candidacy depended on its sequenced strand.
fn best_straddle(
    kmers: &[(u64, usize)],
    novel: &dyn Fn(u64) -> bool,
    gmin: usize,
    gmax: usize,
    wr: bool,
    wl: bool,
    k: usize,
    min_block: usize,
) -> Option<(usize, Vec<u64>, bool)> {
    let maxstr = MAX_STRADDLE_FACTOR * k;
    let gmin = gmin as i64;
    let gmax = gmax as i64;
    let mut runs: Vec<(i64, Vec<u64>)> = Vec::new();
    for &(h, off) in kmers {
        let off = off as i64;
        if !novel(h) {
            continue;
        }
        match runs.last_mut() {
            Some((st, v)) if *st + v.len() as i64 == off => v.push(h),
            _ => runs.push((off, vec![h])),
        }
    }
    let mut best: Option<(usize, Vec<u64>, bool)> = None;
    for (st, v) in runs {
        let n = v.len() as i64;
        let is_r = st > gmax && st <= gmax + 1 + ADJ as i64 && wr;
        let is_l = !is_r && st + n <= gmin && st + n + ADJ as i64 >= gmin && wl;
        if v.len() < min_block || v.len() > maxstr || !(is_r || is_l) {
            continue;
        }
        if best.as_ref().is_none_or(|b| v.len() > b.1.len()) {
            best = Some((st as usize, v, is_r));
        }
    }
    best
}

/// The refined wall on one side: (qualifies, read offset of the last gene base, 0-based genome
/// position of it, foreign direction).
#[allow(clippy::too_many_arguments)]
fn refine_side(
    seq: &[u8],
    e0: i64,
    step: i64,
    diag: i64,
    same: bool,
    body: &Body,
    right: bool,
    k: usize,
    min_block: usize,
) -> Option<(i64, i64, i8)> {
    let (s_m, s_x) = wall_scores();
    let len = seq.len() as i64;
    let kk = k as i64;
    let gp_of = |jj: i64| if same { diag + jj } else { diag + kk - 1 - jj };
    let mut cum = 0.0f64;
    let (mut best, mut t) = (0.0f64, 0i64);
    // To the end of the read, whatever its length: past the wall the read is the partner's
    // sequence, which matches one base in four and so drifts the score down, so a later best
    // needs the gene itself. (A fixed 160-base cap, a prototype's array width, misplaced a wall
    // further out on a long read.)
    let n = if step > 0 { len - e0 } else { e0 + 1 }.max(0);
    for j in 0..n {
        let jj = e0 + step * j;
        let sc = {
            let rb = code(seq[jj as usize]);
            match body.base(gp_of(jj)) {
                None => s_x,
                Some(rbase) => {
                    let mut r = code(rbase);
                    if !same && r <= 3 {
                        r = 3 - r;
                    }
                    if rb == 4 {
                        0.0
                    } else if rb == r {
                        s_m
                    } else {
                        s_x
                    }
                }
            }
        };
        cum += sc;
        if cum > best {
            best = cum;
            t = j + 1;
        }
    }
    let last = e0 - step + step * t;
    let tail = if step > 0 { len - 1 - last } else { last };
    if tail < min_block as i64 {
        return None;
    }
    let gpos = if t > 0 {
        gp_of(e0 + step * (t - 1))
    } else {
        gp_of(last)
    };
    let dir = if same == right { 1 } else { -1 };
    Some((last, gpos, dir))
}

/// B1 for one record against its gene. `None` when it is not a candidate.
fn candidate<HS: std::hash::BuildHasher + Sync>(
    rec_i: usize,
    rec: &Rec,
    k: usize,
    index: &FusionIndex<HS>,
    refs: &Refs,
    ref_kmers: &ReferenceKmers,
    min_block: usize,
) -> Option<Cand> {
    let seq = &rec.seq;
    let g1 = rec.gene;
    let hits = index_hits(seq, k, index);
    // Gene-1 hits with a position: (offset, diagonal, same strand).
    let gh: Vec<(i64, i64, bool)> = hits
        .iter()
        .filter(|h| h.3 == g1)
        .filter_map(|&(off, h, fwd, _)| {
            refs.positions.get(&h).map(|&(p, pf)| {
                let same = fwd == pf;
                let o = off as i64;
                (o, if same { p - o } else { p + o }, same)
            })
        })
        .collect();
    if gh.is_empty() {
        return None;
    }
    // Modal (strand, diagonal); ties to the smallest (strand, diagonal), opposite strand first.
    let mut dcount: HashMap<(bool, i64), usize> = HashMap::new();
    for &(_, d, s) in &gh {
        *dcount.entry((s, d)).or_insert(0) += 1;
    }
    let (&(mode_same, mode_diag), _) = dcount
        .iter()
        .max_by(|a, b| a.1.cmp(b.1).then_with(|| b.0.cmp(a.0)))
        .expect("non-empty");
    let (mut omin, mut omax) = (i64::MAX, -1i64);
    let (mut gmin, mut gmax) = (i64::MAX, -1i64);
    for &(o, d, s) in &gh {
        gmin = gmin.min(o);
        gmax = gmax.max(o);
        if s == mode_same && (d - mode_diag).abs() <= DIAG_SLOP {
            omin = omin.min(o);
            omax = omax.max(o);
        }
    }
    if omax < 0 {
        return None;
    }
    let body = &refs.bodies[g1 as usize];
    let kk = k as i64;
    let nk = seq.len() as i64 - kk + 1;
    let wall_r = if nk - 1 - omax >= 1 {
        refine_side(
            seq,
            omax + kk,
            1,
            mode_diag,
            mode_same,
            body,
            true,
            k,
            min_block,
        )
    } else {
        None
    };
    let wall_l = if omin >= 1 {
        refine_side(
            seq,
            omin - 1,
            -1,
            mode_diag,
            mode_same,
            body,
            false,
            k,
            min_block,
        )
    } else {
        None
    };
    if wall_r.is_none() && wall_l.is_none() {
        return None;
    }
    let kmers: Vec<(u64, usize)> = kmer_iter(seq, k).collect();
    let (st, novel, right) = best_straddle(
        &kmers,
        &|h| !ref_kmers.contains(h),
        gmin as usize,
        gmax as usize,
        wall_r.is_some(),
        wall_l.is_some(),
        k,
        min_block,
    )?;
    let (last, gpos, dir) = if right { wall_r? } else { wall_l? };
    let strad_fwd = &seq[st..(st + novel.len() + k - 1).min(seq.len())];
    let (strad, oseq, fstart, gstart) = if right {
        (
            strad_fwd.to_vec(),
            seq.clone(),
            (last + 1) as usize,
            omax as usize,
        )
    } else {
        (
            revcomp(strad_fwd),
            revcomp(seq),
            seq.len() - last as usize,
            seq.len() - omin as usize - k,
        )
    };
    Some(Cand {
        rec: rec_i,
        gene: g1,
        novel,
        strad,
        wall: Wall {
            chrom: body.chrom.clone(),
            pos: gpos,
            dir,
        },
        oseq,
        fstart,
        gstart,
    })
}

// ---------------------------------------------------------------------------------------------
// Clusters

fn uf_find(parent: &mut [usize], mut i: usize) -> usize {
    while parent[i] != i {
        parent[i] = parent[parent[i]];
        i = parent[i];
    }
    i
}

fn uf_union(parent: &mut [usize], a: usize, b: usize) {
    let (a, b) = (uf_find(parent, a), uf_find(parent, b));
    if a != b {
        parent[a.max(b)] = a.min(b);
    }
}

/// Strike cross-gene technical novelty, B2 union, and the wall merge. `cands` are sorted and
/// filtered in place; returns the clusters as lists of indices into the result.
fn build_clusters(cands: &mut Vec<Cand>, recs: &[Rec], min_block: usize) -> Vec<Vec<usize>> {
    let items: Vec<(u32, &[u64])> = cands.iter().map(|c| (c.gene, c.novel.as_slice())).collect();
    let technical = super::breakends::cross_gene_technical(&items, CROSS_GENE_MAX);
    if !technical.is_empty() {
        for c in cands.iter_mut() {
            c.novel.retain(|km| !technical.contains(km));
        }
        cands.retain(|c| c.novel.len() >= min_block);
    }
    // Ties go to the read's bases (as sequenced) before its name: groups are numbered, and their
    // walls merged, in this order, which must not depend on what the reads are called.
    cands.sort_by(|a, b| {
        (
            a.gene,
            a.novel.iter().min(),
            &recs[a.rec].seq,
            &recs[a.rec].qname,
        )
            .cmp(&(
                b.gene,
                b.novel.iter().min(),
                &recs[b.rec].seq,
                &recs[b.rec].qname,
            ))
    });
    let items: Vec<(u32, &[u64])> = cands.iter().map(|c| (c.gene, c.novel.as_slice())).collect();
    let mut parent = super::breakends::union_by_straddle_windows(&items, min_block);

    // Groups in order of their first member.
    let mut order: Vec<usize> = Vec::new();
    let mut groups: HashMap<usize, Vec<usize>> = HashMap::new();
    for i in 0..cands.len() {
        let r = uf_find(&mut parent, i);
        groups
            .entry(r)
            .or_insert_with(|| {
                order.push(r);
                Vec::new()
            })
            .push(i);
    }
    // The wall merge: per group, the majority (contig, direction) wall (ties to the greatest),
    // its lower-median position, the longest straddle (first on ties).
    struct G<'a> {
        gene: u32,
        chrom: &'a str,
        dir: i8,
        pos: i64,
        root: usize,
        strad: &'a [u8],
    }
    let mut gs: Vec<G> = order
        .iter()
        .map(|&root| {
            let mem = &groups[&root];
            let mut by: HashMap<(&str, i8), Vec<i64>> = HashMap::new();
            for &i in mem {
                let w = &cands[i].wall;
                by.entry((w.chrom.as_str(), w.dir)).or_default().push(w.pos);
            }
            let ((chrom, dir), ps) = by
                .into_iter()
                .max_by(|a, b| a.1.len().cmp(&b.1.len()).then_with(|| a.0.cmp(&b.0)))
                .expect("non-empty");
            let mut ps = ps;
            ps.sort_unstable();
            let pos = ps[(ps.len() - 1) / 2];
            let mut strad: &[u8] = &[];
            for &i in mem {
                if cands[i].strad.len() > strad.len() {
                    strad = &cands[i].strad;
                }
            }
            G {
                gene: cands[mem[0]].gene,
                chrom,
                dir,
                pos,
                root,
                strad,
            }
        })
        .collect();
    gs.sort_by(|a, b| {
        (a.gene, a.chrom, a.dir, a.pos, a.root, a.strad)
            .cmp(&(b.gene, b.chrom, b.dir, b.pos, b.root, b.strad))
    });
    let mut merges: Vec<(usize, usize)> = Vec::new();
    for a in 0..gs.len() {
        for b in a + 1..gs.len() {
            if (gs[b].gene, gs[b].chrom, gs[b].dir) != (gs[a].gene, gs[a].chrom, gs[a].dir)
                || gs[b].pos - gs[a].pos > super::breakends::WALL_MERGE_MAX_DIST
            {
                break;
            }
            if super::breakends::wall_merge_overlaps(gs[a].strad, gs[b].strad) {
                merges.push((gs[a].root, gs[b].root));
            }
        }
    }
    for (a, b) in merges {
        uf_union(&mut parent, a, b);
    }
    let mut out_order: Vec<usize> = Vec::new();
    let mut out: HashMap<usize, Vec<usize>> = HashMap::new();
    for i in 0..cands.len() {
        let r = uf_find(&mut parent, i);
        out.entry(r)
            .or_insert_with(|| {
                out_order.push(r);
                Vec::new()
            })
            .push(i);
    }
    out_order
        .into_iter()
        .map(|r| out.remove(&r).expect("root"))
        .collect()
}

// ---------------------------------------------------------------------------------------------
// Tail: pileup, walk, partner locus

/// A member's molecule for the named pileups: its record's tag, else its fragment (read name),
/// the walk's key (`mol_of`; audit 8 G5-1).
fn named_molecule<'r>(c: &Cand, recs: &'r [Rec]) -> (bool, &'r [u8]) {
    let r = &recs[c.rec];
    if r.umi.is_empty() {
        (false, r.qname.as_slice())
    } else {
        (true, r.umi.as_bytes())
    }
}

/// One pileup column in molecules: each molecule's read counts there in, its vote out. A
/// molecule votes the base a strict majority of its reads carry; a split molecule votes for
/// nothing.
fn molecule_votes<'m>(per_molecule: impl Iterator<Item = &'m [u32; 4]>) -> [u32; 4] {
    let mut v = [0u32; 4];
    for r in per_molecule {
        let total: u32 = r.iter().sum();
        if let Some(b) = (0..4).find(|&b| 2 * r[b] > total) {
            v[b] += 1;
        }
    }
    v
}

/// Pileup of the members at their modal wall: (wall, members at it, seed, the k-1 gene bases
/// before the first foreign base of the first member that has them).
///
/// Counted in molecules, as the walk counts (audit 8 G5-1): a member's molecule is its record's
/// tag, else its fragment (read name), the walk's key (`mol_of`). The modal wall is the one the
/// most molecules hold (ties: more members, then first seen). Per position from the first foreign
/// base, each molecule votes the base a strict majority of its reads there carry (a split
/// molecule votes for nothing); the seed runs while >= DEPTH molecules vote and one base has the
/// most votes (a tie stops it, audit 7 C7-056). Before, each read was a vote, so two copies of one
/// molecule could seed a base alone and could make a wall modal.
fn pileup<'a>(
    members: &[&'a Cand],
    recs: &[Rec],
    k: usize,
) -> Option<(&'a Wall, usize, Vec<u8>, Option<Vec<u8>>)> {
    let molecule = |c: &Cand| named_molecule(c, recs);
    // (wall, members, molecules) per wall, in first-seen order.
    let mut walls: Vec<(&Wall, usize, HashSet<(bool, &[u8])>)> = Vec::new();
    for c in members {
        let i = match walls.iter().position(|(w, _, _)| *w == &c.wall) {
            Some(i) => i,
            None => {
                walls.push((&c.wall, 0, HashSet::new()));
                walls.len() - 1
            }
        };
        walls[i].1 += 1;
        walls[i].2.insert(molecule(c));
    }
    let mut best: Option<(&Wall, usize, usize)> = None;
    for (w, n, mols) in &walls {
        if best.is_none_or(|b| (mols.len(), *n) > (b.2, b.1)) {
            best = Some((w, *n, mols.len()));
        }
    }
    let (wall, nw, _) = best?;
    // Per molecule (in first-seen order), its reads' base counts per position.
    let mut mol_idx: HashMap<(bool, &[u8]), usize> = HashMap::new();
    let mut votes: Vec<Vec<[u32; 4]>> = Vec::new();
    let mut ctx: Option<Vec<u8>> = None;
    for c in members.iter().filter(|c| &c.wall == wall) {
        let t = &c.oseq[c.fstart.min(c.oseq.len())..];
        if ctx.is_none() && c.fstart >= k - 1 {
            ctx = Some(c.oseq[c.fstart - (k - 1)..c.fstart].to_vec());
        }
        let n = mol_idx.len();
        let m = *mol_idx.entry(molecule(c)).or_insert(n);
        if votes.len() <= m {
            votes.push(Vec::new());
        }
        let v = &mut votes[m];
        if v.len() < t.len() {
            v.resize(t.len(), [0; 4]);
        }
        for (i, &b) in t.iter().enumerate() {
            let cb = code(b);
            if cb < 4 {
                v[i][cb as usize] += 1;
            }
        }
    }
    let len = votes.iter().map(Vec::len).max().unwrap_or(0);
    let mut seed = Vec::new();
    for i in 0..len {
        let v = molecule_votes(votes.iter().filter_map(|mv| mv.get(i)));
        if (v.iter().sum::<u32>() as usize) < DEPTH {
            break;
        }
        // A tie for the most votes is no majority: stop, as the walk does (audit 7 C7-056).
        let Some(bi) = sole_top(&v) else {
            break;
        };
        seed.push(b"ACGT"[bi]);
    }
    Some((wall, nw, seed, ctx))
}

/// Stage 1's pileup of a kept cluster: (wall, the farthest member wall piled from (genomic
/// position), seed, the k-1 gene bases before it).
///
/// The members at the modal exact wall (`pileup`). When they cannot seed a tail (no base shown by
/// DEPTH of them: typically each wall held by one member, as where reads end inside partner
/// homology and each walls one-sidedly where its own gene score peaks), the members on the side
/// most of them leave the gene by are re-cut at one of their walls (`recut_at_named_wall` over
/// the span of their walls) and piled up there (audit 7 C7-006): the wall whose re-cut keeps the
/// most members, ties to the one nearest the gene. The re-cut seed is meant to stand for as many
/// members as can share one junction, and that is the criterion itself; a one-sided wall drifts
/// only past the junction, into sequence both references spell, so the bases between the chosen
/// wall and a member's own are the partner's as much as the gene's, and stage 2 finds the junction
/// by both references and re-cuts the members at it (C6-012) whichever wall seeded the tail.
/// Before, such a cluster was skipped with no row, no count and no reason. `None` when no wall
/// keeps two members with a base past it (the cluster's `no_seed` row).
#[cfg(test)]
fn stage1_seed(
    members: &[&Cand],
    recs: &[Rec],
    k: usize,
    min_block: usize,
) -> Option<(Wall, i64, Vec<u8>, Vec<u8>)> {
    modal_seed(members, recs, k).or_else(|| recut_seed(members, recs, k, min_block))
}

/// The modal exact wall's pileup (`stage1_seed`), when it seeds a tail.
///
/// Its reach is the farthest member wall on the modal wall's contig and side, as a re-cut seed's
/// is (Mark 2026-10-15, option A): at a few molecules the modal wall can be two short reads'
/// wall inside partner homology, and a span stopping there left out the members walled beyond it
/// (the reads that pass the homology), so one more supporting molecule could remove a call. The
/// junction test decides each record the span admits.
fn modal_seed(members: &[&Cand], recs: &[Rec], k: usize) -> Option<(Wall, i64, Vec<u8>, Vec<u8>)> {
    let (wall, _, seed, ctx) = pileup(members, recs, k)?;
    let ctx = ctx?;
    let reach = members
        .iter()
        .filter(|c| c.wall.chrom == wall.chrom && c.wall.dir == wall.dir)
        .map(|c| c.wall.pos)
        .max_by_key(|p| p * wall.dir as i64)
        .unwrap_or(wall.pos);
    (!seed.is_empty()).then(|| (wall.clone(), reach, seed, ctx))
}

/// The re-cut pileup (`stage1_seed`): the members on the majority side re-cut at the wall that
/// keeps the most of them.
fn recut_seed(
    members: &[&Cand],
    recs: &[Rec],
    k: usize,
    min_block: usize,
) -> Option<(Wall, i64, Vec<u8>, Vec<u8>)> {
    // The side (contig, direction) most members leave the gene by (ties: first seen).
    let mut sides: Vec<((&str, i8), usize)> = Vec::new();
    for c in members {
        let key = (c.wall.chrom.as_str(), c.wall.dir);
        match sides.iter_mut().find(|(s, _)| *s == key) {
            Some(e) => e.1 += 1,
            None => sides.push((key, 1)),
        }
    }
    let mut side = sides.first()?.0;
    let mut most = 0;
    for &(s, n) in &sides {
        if n > most {
            (side, most) = (s, n);
        }
    }
    let on_side: Vec<&Cand> = members
        .iter()
        .copied()
        .filter(|c| (c.wall.chrom.as_str(), c.wall.dir) == side)
        .collect();
    let span = (
        on_side.iter().map(|c| c.wall.pos).min()?,
        on_side.iter().map(|c| c.wall.pos).max()?,
    );
    // Each member's wall on that side, tried as the re-cut point: the one whose re-cut keeps the
    // most members (ties: nearest the gene, then lowest position).
    let recut_at = |w: &Wall| -> Vec<(Cand, i64)> {
        on_side
            .iter()
            .filter_map(|c| recut_at_named_wall(c, w, span, min_block).map(|r| (r, c.wall.pos)))
            .collect()
    };
    let best = on_side
        .iter()
        .map(|c| &c.wall)
        .map(|w| (recut_at(w).len(), w))
        .min_by_key(|(n, w)| (std::cmp::Reverse(*n), w.pos * w.dir as i64, w.pos))?
        .1;
    let (recut, own): (Vec<Cand>, Vec<i64>) = recut_at(best).into_iter().unzip();
    let refs: Vec<&Cand> = recut.iter().collect();
    let (_, _, seed, ctx) = pileup(&refs, recs, k)?;
    let ctx = ctx?;
    let reach = own.into_iter().max_by_key(|p| p * best.dir as i64)?;
    (!seed.is_empty()).then(|| (best.clone(), reach, seed, ctx))
}

/// The row of a kept cluster that yields no stage-1 seed (`stage1_seed` is `None`; audit 7
/// C7-006: such a cluster was dropped with no row, count or reason); also the base of a
/// `short_tail` row (a tail under the placement floor), with its seed wall and tail. Verdict `no_seed`; the modal
/// wall (`pileup`'s); the member fragments and their independent molecules over the junction
/// reads alone (`molecules::independent_molecules`: no tail, so no junction test and no arm to
/// widen a footprint on); no partner, no tail.
///
/// Counted at the row's wall, as a named row is (audit 8 G2-1): the members re-cut there
/// (`recut_at_named_wall`, over the span from the wall to `reach`, the farthest member wall on its
/// side), so `n_molecules` reads each molecule's place relative to that one wall and `n_at_wall`
/// is the records re-cut at it. Counted at each member's OWN wall, distinct molecules walled a few
/// bases apart could share a footprint and collapse, and `n_at_wall` counted the modal wall's
/// members whatever wall the row named. A member that cannot be re-cut there (another side, or
/// outside the span) is counted at its own wall, as before, so none drops out of the count; when
/// none can be, `n_at_wall` is the modal wall's count, as before.
fn no_seed_row(members: &[&Cand], recs: &[Rec], k: usize, min_block: usize) -> NamedBreakend {
    let wall = pileup(members, recs, k)
        .map(|(w, _, _, _)| w.clone())
        .unwrap_or_else(|| members[0].wall.clone());
    let reach = members
        .iter()
        .filter(|c| c.wall.chrom == wall.chrom && c.wall.dir == wall.dir)
        .map(|c| c.wall.pos)
        .max_by_key(|p| p * wall.dir as i64)
        .unwrap_or(wall.pos);
    tailless_row(members, recs, k, &wall, reach, min_block)
}

/// [`no_seed_row`] at a given wall and reach (a `short_tail` row's seed wall and reach).
fn tailless_row(
    members: &[&Cand],
    recs: &[Rec],
    k: usize,
    wall: &Wall,
    reach: i64,
    min_block: usize,
) -> NamedBreakend {
    let span = (wall.pos.min(reach), wall.pos.max(reach));
    // Each member re-cut at the row's wall where it can be; a member that cannot (another side,
    // or outside the span) keeps its own wall, so no member drops out of the count.
    let placed: Vec<(Cand, bool)> = members
        .iter()
        .map(|c| match recut_at_named_wall(c, wall, span, min_block) {
            Some(r) => (r, true),
            None => ((*c).clone(), false),
        })
        .collect();
    let counted: Vec<&Cand> = placed.iter().map(|(c, _)| c).collect();
    let n_recut = placed.iter().filter(|(_, r)| *r).count();
    let n_at_wall = if n_recut == 0 {
        pileup(members, recs, k).map_or(0, |(_, n, _, _)| n)
    } else {
        n_recut
    };
    let wall = wall.clone();
    let reads: Vec<JunctionRead<'_>> = counted
        .iter()
        .map(|c| {
            let r = &recs[c.rec];
            JunctionRead {
                fragment: &r.qname,
                umi: &r.umi,
                j: c.fstart,
                len: c.oseq.len(),
            }
        })
        .collect();
    let mc = super::molecules::independent_molecules(&reads);
    let mut names: Vec<Vec<u8>> = members.iter().map(|c| recs[c.rec].qname.clone()).collect();
    names.sort_unstable();
    names.dedup();
    NamedBreakend {
        gene_idx: members[0].gene,
        partners: Vec::new(),
        wall_chrom: wall.chrom.clone(),
        wall_pos0: wall.pos,
        wall_lo0: wall.pos,
        wall_hi0: wall.pos,
        wall_dir: wall.dir,
        p_chrom: String::new(),
        p_pos: 0,
        partner_dist_to_tx: None,
        p_strand: '.',
        untemplated_len: 0,
        untemplated: String::new(),
        placed_by: "",
        ell_v1: 0,
        ell: 0,
        tail_offset: 0,
        tail_pos: 0,
        tail: String::new(),
        support: mc.independent,
        n_footprints: mc.footprints,
        n_tags: mc.tags,
        n_starts: 0,
        n_carry_frags: 0,
        n_member_frags: names.len(),
        n_at_wall,
        seed_len: 0,
        covered: 0,
        walked: false,
        cert_m2: None,
        cert_m3: None,
        verdict: "no_seed",
        members: names,
    }
}

/// Extend `ctx + seed` by a k-mer walk over `reads` (molecule id, bases); returns the foreign
/// part (seed + extension).
fn walk(ctx: &[u8], seed: &[u8], reads: &[(usize, &[u8])], k: usize) -> Vec<u8> {
    let mut support: HashMap<u64, HashSet<usize>> = HashMap::new();
    for &(m, s) in reads {
        for (h, _) in kmer_iter(s, k) {
            support.entry(h).or_default().insert(m);
        }
    }
    let mut s: Vec<u8> = [ctx, seed].concat();
    let mut used: HashSet<u64> = kmer_iter(&s, k).map(|(h, _)| h).collect();
    if s.len() < k - 1 || s[s.len() - (k - 1)..].iter().any(|&b| code(b) > 3) {
        return s[ctx.len()..].to_vec();
    }
    let km1 = k - 1;
    let mask = (1u64 << (2 * km1)) - 1;
    let (mut f, mut r) = (0u64, 0u64);
    for &b in &s[s.len() - km1..] {
        let v = code(b) as u64;
        f = (f << 2) | v;
        r = (r >> 2) | ((3 - v) << (2 * (km1 - 1)));
    }
    for _ in 0..WALK_MAX {
        let mut cnt: Vec<(usize, u64, u64)> = (0..4u64)
            .map(|v| {
                let fw = (f << 2) | v;
                let rv = ((3 - v) << (2 * km1)) | r;
                let h = fw.min(rv);
                (support.get(&h).map_or(0, |m| m.len()), h, v)
            })
            .collect();
        cnt.sort_by(|a, b| b.0.cmp(&a.0).then(b.2.cmp(&a.2)));
        let (top, h, v) = cnt[0];
        let rest: usize = cnt[1..].iter().map(|x| x.0).sum();
        if top < DEPTH || top <= rest || used.contains(&h) {
            break;
        }
        s.push(b"ACGT"[v as usize]);
        used.insert(h);
        f = ((f << 2) | v) & mask;
        r = (r >> 2) | ((3 - v) << (2 * (km1 - 1)));
    }
    s[ctx.len()..].to_vec()
}

/// Every occurrence of the queried canonical k-mers among the panel bodies, in gene order then
/// position order: (gene, 0-based start, forward spelling is canonical).
fn panel_occurrences(
    bodies: &[Body],
    queries: &HashSet<u64>,
    k: usize,
) -> HashMap<u64, Vec<(u32, i64, bool)>> {
    let mut out: HashMap<u64, Vec<(u32, i64, bool)>> = HashMap::new();
    if queries.is_empty() {
        return out;
    }
    for (g, b) in bodies.iter().enumerate() {
        for (h, off, fwd) in kmer_iter_stranded(&b.seq, k) {
            if queries.contains(&h) {
                out.entry(h)
                    .or_default()
                    .push((g as u32, b.lo0 + off as i64, fwd));
            }
        }
    }
    out
}

/// A tail's placement: the modal diagonal of its k-mers (`breakends::modal_diagonal`, the rule
/// the breakend route places foreign arms by), trusted at the same floors.
#[derive(Clone, Debug, PartialEq, Eq)]
struct TailPlace {
    chrom: String,
    /// The tail reads the reference forward.
    forward: bool,
    /// 0-based reference position the diagonal gives the tail's index 0.
    b0: i64,
    /// Tail bases the placement covers: through the last k-mer on the diagonal.
    seg_end: usize,
    /// `unique_kmers` (sampled genome-unique k-mers, `--reference-positions`) or `panel_kmers`
    /// (every k-mer's occurrences in the panel's gene bodies).
    by: &'static str,
}

impl TailPlace {
    /// 0-based reference position of the tail's index `i` on the diagonal.
    fn pos0(&self, i: i64) -> i64 {
        if self.forward {
            self.b0 + i
        } else {
            self.b0 - i
        }
    }

    /// The same placement for the tail re-cut `delta` bases later (earlier when negative).
    fn shifted(&self, delta: i64) -> TailPlace {
        TailPlace {
            b0: self.pos0(delta),
            seg_end: (self.seg_end as i64 - delta).max(0) as usize,
            ..self.clone()
        }
    }

    fn from_diag(
        md: &super::breakends::ModalDiag,
        chrom: String,
        k: usize,
        by: &'static str,
    ) -> Option<TailPlace> {
        md.trusted().then(|| TailPlace {
            chrom,
            forward: md.forward,
            b0: if md.forward {
                md.diag
            } else {
                md.diag + k as i64 - 1
            },
            seg_end: md.last_kmer as usize + k,
            by,
        })
    }
}

/// Place a tail by its sampled genome-unique k-mers.
fn place_by_unique_kmers(
    tail: &[u8],
    k: usize,
    hits: &HashMap<u64, Hit>,
    rp: &ReferencePositions,
) -> Option<TailPlace> {
    let mut obs: Vec<(u16, bool, i64, u32)> = Vec::new();
    for (h, off, f_q) in kmer_iter_stranded(tail, k) {
        if let Some(hit) = hits.get(&h) {
            let forward = f_q == hit.fwd;
            let (p, o) = (hit.pos as i64, off as i64);
            obs.push((
                hit.chrom_id,
                forward,
                if forward { p - o } else { p + o },
                off as u32,
            ));
        }
    }
    let md = super::breakends::modal_diagonal(&mut obs)?;
    let chrom = rp.contig_name(md.chrom_id)?.to_string();
    TailPlace::from_diag(&md, chrom, k, "unique_kmers")
}

/// Place a tail by the occurrences of all its k-mers in the panel's gene bodies.
fn place_by_panel_kmers(
    tail: &[u8],
    k: usize,
    occ: &HashMap<u64, Vec<(u32, i64, bool)>>,
    bodies: &[Body],
) -> Option<TailPlace> {
    let mut chroms: Vec<&str> = Vec::new();
    let mut obs: Vec<(u16, bool, i64, u32)> = Vec::new();
    for (h, off, f_q) in kmer_iter_stranded(tail, k) {
        for &(g, p, pf) in occ.get(&h).into_iter().flatten() {
            let c = bodies[g as usize].chrom.as_str();
            let id = match chroms.iter().position(|&x| x == c) {
                Some(i) => i,
                None => {
                    chroms.push(c);
                    chroms.len() - 1
                }
            };
            let forward = f_q == pf;
            let o = off as i64;
            obs.push((
                id as u16,
                forward,
                if forward { p - o } else { p + o },
                off as u32,
            ));
        }
    }
    let md = super::breakends::modal_diagonal(&mut obs)?;
    let chrom = chroms[md.chrom_id as usize].to_string();
    TailPlace::from_diag(&md, chrom, k, "panel_kmers")
}

/// The reference along a placed diagonal: element `j` is the base the tail's index `i0 + j`
/// reads there (complemented when the tail reads the reverse strand), `None` off the contig.
fn diag_bases(
    fasta: &mut crate::build_fusion_index::IndexedFasta,
    pl: &TailPlace,
    i0: i64,
    n: usize,
) -> Result<Vec<Option<u8>>> {
    if n == 0 {
        return Ok(Vec::new());
    }
    let (a, b) = (pl.pos0(i0), pl.pos0(i0 + n as i64 - 1));
    let (lo, hi) = (a.min(b), a.max(b));
    let mut bases = if hi < 0 {
        Vec::new()
    } else {
        fasta.fetch(&pl.chrom, lo.max(0) as usize, hi as usize)?
    };
    bases.make_ascii_uppercase();
    let at = |p: i64| -> Option<u8> {
        let o = p - lo.max(0);
        if p < 0 || o < 0 {
            return None;
        }
        bases.get(o as usize).copied()
    };
    Ok((0..n as i64)
        .map(|j| {
            let b = at(pl.pos0(i0 + j))?;
            Some(if pl.forward { b } else { complement(b) })
        })
        .collect())
}

/// The gene's reference base that the stage-1 tail's index `i` reads on the gene's continuation
/// past `wall` (index -1 is the wall's own base), complemented when the gene runs leftwards.
fn gene_base(body: &Body, wall: &Wall, i: i64) -> Option<u8> {
    let b = body.base(wall.pos + wall.dir as i64 * (i + 1))?;
    Some(if wall.dir > 0 { b } else { complement(b) })
}

fn complement(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        o => o,
    }
}

/// How many leading bases of the emitted pileup `seed` are each shown by at least `DEPTH`
/// molecules whose own base agrees with it. `votes`: each carrying record's molecule, its tail,
/// and how far into the tail it reaches. *Change after v0.1.27 (audit 7 C7-053):* agreement was
/// with the stage-1 tail, so where the stage-2 pileup wrote another base, molecules showing the
/// stage-1 base covered it.
fn covered_len(seed: &[u8], votes: &[(String, &[u8], usize)]) -> usize {
    for j in 0..seed.len() {
        let n: HashSet<&str> = votes
            .iter()
            .filter(|(_, t, a)| *a > j && t[j] == seed[j])
            .map(|(m, _, _)| m.as_str())
            .collect();
        if n.len() < DEPTH {
            return j;
        }
    }
    seed.len()
}

/// The base with strictly the most votes, `None` on a tie for the most (no majority to write;
/// never the base that comes first in A, C, G, T order, audit 7 C7-056).
fn sole_top<T: Copy + Ord>(v: &[T; 4]) -> Option<usize> {
    let top = *v.iter().max()?;
    let mut at_top = (0..4).filter(|&b| v[b] == top);
    let bi = at_top.next()?;
    at_top.next().is_none().then_some(bi)
}

/// The gene-side consensus of the members at one wall, in read order, ending at the wall: the
/// bases from each member's `gstart` (its outermost collinear gene k-mer) to its wall, piled up
/// backwards from the wall while >= DEPTH molecules vote and one base has the most votes, in
/// molecules as `pileup` (audit 8 G5-1: it counted reads).
fn gene_side(members: &[&Cand], recs: &[Rec]) -> Vec<u8> {
    let mut out = Vec::new();
    for r in 1.. {
        // Per molecule, in first-seen order: its reads' base counts at this position.
        let mut idx: HashMap<(bool, &[u8]), usize> = HashMap::new();
        let mut per: Vec<[u32; 4]> = Vec::new();
        for c in members {
            if c.fstart >= r && c.fstart - r >= c.gstart {
                let cb = code(c.oseq[c.fstart - r]);
                if cb < 4 {
                    let n = idx.len();
                    let m = *idx.entry(named_molecule(c, recs)).or_insert(n);
                    if per.len() <= m {
                        per.push([0; 4]);
                    }
                    per[m][cb as usize] += 1;
                }
            }
        }
        let v = molecule_votes(per.iter());
        if (v.iter().sum::<u32>() as usize) < DEPTH {
            break;
        }
        // A tie for the most votes is no majority: stop, as the walk does (audit 7 C7-056).
        let Some(bi) = sole_top(&v) else {
            break;
        };
        out.push(b"ACGT"[bi]);
    }
    out.reverse();
    out
}

/// A member record re-cut at the named wall when its own one-sided wall lies in the junction's
/// wall span; `None` when it does not, or when fewer than min_block bases lie past the named wall
/// (B1's own rule for a qualifying side).
///
/// The rule (C6-012). B1's wall compares a read with the gene's continuation only, so where the
/// partner's sequence resembles that continuation each read's wall lands where its OWN gene score
/// peaks: at the cluster's modal wall for the reads that pass the homology, short of it for a read
/// that ends inside the homology (or carries an error there) — between the two-reference wall
/// interval (`wall_lo`..`wall_hi`, `segment`) and the modal one-sided wall, that is in the
/// microhomology both references explain or in the bases `segment` moved the wall across. A
/// record of the cluster's gene stands for the named junction — in the pileup and the junction
/// test — when its one-sided wall is on the named wall's contig and side and inside that stretch
/// (`span`: genomic order, both ends included), not only at the modal point. It is re-cut by its
/// own distance to the named wall along the gene (its last gene base is `fstart - 1`; the bases
/// between its own wall and the named one are taken base for base along the gene, as the modal
/// members' re-cut by `delta` already takes them), and the junction test then decides whether it
/// carries, as for every record. When the wall did not move, the stretch is the named interval
/// itself, to the farthest member wall on the seed's side; a one-sided wall short of the named
/// interval is outside it.
fn recut_at_named_wall(c: &Cand, named: &Wall, span: (i64, i64), min_block: usize) -> Option<Cand> {
    if c.wall.chrom != named.chrom
        || c.wall.dir != named.dir
        || c.wall.pos < span.0
        || c.wall.pos > span.1
    {
        return None;
    }
    let f = c.fstart as i64 + (named.pos - c.wall.pos) * named.dir as i64;
    (f >= 0 && c.oseq.len() as i64 - f >= min_block as i64).then(|| {
        let mut c = c.clone();
        c.fstart = f as usize;
        c.wall = named.clone();
        c
    })
}

/// Least exact overlap for joining a member record to its mate (`extend_by_mates`).
const MATE_OVERLAP: usize = 30;

/// A member record's bases (`oseq`, oriented gene-left) extended by its fragment's other reads:
/// where a mate's bases, in either orientation, start with the record's last >= `MATE_OVERLAP`
/// bases exactly, the mate's bases past them are appended (the longest such overlap; the longest
/// extension over the mates). The fragment is one molecule, so its two reads are one sequence;
/// a mate whose own bases place no wall (too few gene bases) is otherwise lost to the tail.
fn extend_by_mates(oseq: &[u8], mates: &[&[u8]]) -> Vec<u8> {
    let mut best: Vec<u8> = Vec::new();
    for &m in mates {
        for o in [m.to_vec(), revcomp(m)] {
            let top = oseq.len().min(o.len());
            let ov = (MATE_OVERLAP..=top)
                .rev()
                .find(|&ov| oseq[oseq.len() - ov..] == o[..ov]);
            if let Some(ov) = ov.filter(|&ov| o.len() - ov > best.len()) {
                best = o[ov..].to_vec();
            }
        }
    }
    [oseq, &best[..]].concat()
}

/// The longest stretch of `s` equal base for base to `r` (first on ties): (offset, length).
fn longest_run(s: &[u8], r: &[Option<u8>]) -> (usize, usize) {
    let (mut best, mut cur_start, mut cur) = ((0usize, 0usize), 0usize, 0usize);
    for (i, &b) in s.iter().enumerate() {
        if r.get(i).copied().flatten() == Some(b) && code(b) < 4 {
            if cur == 0 {
                cur_start = i;
            }
            cur += 1;
            if cur > best.1 {
                best = (cur_start, cur);
            }
        } else {
            cur = 0;
        }
    }
    best
}

/// A junction's segmentation: `w` the last base the gene explains (-1: none), `v >= w` the
/// last base neither reference explains (the untemplated stretch is `w+1..=v`), the partner
/// from `v+1`; `w_lo..=w` the contiguous run of wall positions equally likely segmentations put
/// there, ending at `w`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Seg {
    w_lo: i64,
    w: i64,
    v: i64,
}

/// The maximum-likelihood segmentation of `read` into gene, untemplated, partner — in that
/// order — given the base each hypothesis predicts at every position (`None`: that reference
/// has no base there). A base explained by a reference matches it with probability 0.99; an
/// untemplated base is any base (1/4): the wall model's own scores (`wall_scores`), scored
/// against the untemplated null, so an untemplated base scores 0 and an `N` read base 0 under
/// every hypothesis. Positions where the gene and the partner explain the bases equally
/// (exact microhomology) leave the wall ambiguous: `w` is the gene-side end of the optimal
/// walls (the homology goes to the gene, the convention of `kmer_wall`), `w_lo..=w` the
/// contiguous run of optimal walls ending there, `v` the shortest untemplated stretch with it.
/// An optimal wall cut off from `w` by a worse one is not in the interval (C7-020).
fn segment(read: &[u8], gene: &[Option<u8>], partner: &[Option<u8>]) -> Seg {
    let (s_m, s_x) = wall_scores();
    let sc = |b: u8, r: Option<u8>| {
        if code(b) > 3 {
            0.0
        } else if r == Some(b) {
            s_m
        } else {
            s_x
        }
    };
    let n = read.len();
    // g[a] = gene score of read[..a]; p[b] = partner score of read[b..].
    let mut g = vec![0.0f64; n + 1];
    for i in 0..n {
        g[i + 1] = g[i] + sc(read[i], gene.get(i).copied().flatten());
    }
    let mut p = vec![0.0f64; n + 1];
    for i in (0..n).rev() {
        p[i] = p[i + 1] + sc(read[i], partner.get(i).copied().flatten());
    }
    // A segmentation is (a, b) with a <= b: gene read[..a], untemplated read[a..b], partner
    // read[b..]. suf[a] = the best partner score of any b >= a.
    let mut suf = p.clone();
    for a in (0..n).rev() {
        suf[a] = suf[a].max(suf[a + 1]);
    }
    let best = (0..=n)
        .map(|a| g[a] + suf[a])
        .fold(f64::NEG_INFINITY, f64::max);
    // Sums of the same two scores: unequal sums differ by far more than rounding.
    let tie = |x: f64| x >= best - 1e-9;
    let opt: Vec<usize> = (0..=n).filter(|&a| tie(g[a] + suf[a])).collect();
    // The chosen split is the last optimal one; the interval is the contiguous run of optimal
    // splits ending there. The optimal set can skip splits (C7-020: one mismatch on each side
    // of a homologous stretch), and its first member then lay beyond worse splits, overstating
    // the microhomology and CIPOS.
    let a = opt[opt.len() - 1];
    let run = opt
        .iter()
        .rev()
        .zip((0..=a).rev())
        .take_while(|(o, x)| *o == x)
        .count();
    let a_lo = a + 1 - run;
    let b = (a..=n).find(|&b| tie(g[a] + p[b])).expect("optimal");
    Seg {
        w_lo: a_lo as i64 - 1,
        w: a as i64 - 1,
        v: b as i64 - 1,
    }
}

/// Bases from 0-based `pos0` to gene `g`'s annotated body (`tx_start`..`tx_end`, half-open): 0
/// inside it (C7-051).
pub(crate) fn dist_to_body<HS: std::hash::BuildHasher + Sync>(
    index: &FusionIndex<HS>,
    g: u32,
    pos0: i64,
) -> i64 {
    let (lo, hi) = (
        index.gene_tx_start[g as usize],
        index.gene_tx_end[g as usize],
    );
    if pos0 < lo {
        lo - pos0
    } else if pos0 >= hi {
        pos0 - hi + 1
    } else {
        0
    }
}

/// The partner gene(s) of a tail placed at 0-based `pos0` on `chrom`, in genomic order.
///
/// Body first: the genes whose UNPADDED annotated body holds the position — the transcript span
/// the index's `genes` table records (`tx_start`..`tx_end`, 0-based half-open: for a genePred
/// annotation the union of the gene's transcripts, min txStart to max txEnd; for a GTF the
/// `gene` row). Only when no body holds it, the genes whose body padded by `BODY_PAD` does (the
/// span the partner search reads). One gene is the partner. Two or more (bodies that overlap,
/// or a position only in paddings) are a true tie the annotation cannot break: all are
/// returned, in genomic order (`tx_start`, then `tx_end`, then gene index), and named together.
/// Empty when no padded body holds the position.
pub(crate) fn partners_at<HS: std::hash::BuildHasher + Sync>(
    index: &FusionIndex<HS>,
    chrom: &str,
    pos0: i64,
) -> Vec<u32> {
    let on = |g: usize, pad: i64| {
        index.gene_chroms[g] == chrom
            && pos0 >= index.gene_tx_start[g] - pad
            && pos0 < index.gene_tx_end[g] + pad
    };
    let n = index.gene_names.len();
    let mut set: Vec<u32> = (0..n).filter(|&g| on(g, 0)).map(|g| g as u32).collect();
    if set.is_empty() {
        set = (0..n)
            .filter(|&g| on(g, BODY_PAD))
            .map(|g| g as u32)
            .collect();
    }
    set.sort_by_key(|&g| {
        (
            index.gene_tx_start[g as usize],
            index.gene_tx_end[g as usize],
            g,
        )
    });
    set
}

// ---------------------------------------------------------------------------------------------
// Junction-consistent support

fn composition(s: &[u8]) -> [f64; 4] {
    let mut c = [0f64; 4];
    for &b in s {
        let x = code(b);
        if x < 4 {
            c[x as usize] += 1.0;
        }
    }
    let n: f64 = c.iter().sum::<f64>();
    let n = if n > 0.0 { n } else { 1.0 };
    [c[0] / n, c[1] / n, c[2] / n, c[3] / n]
}

/// The chance agreement of two unrelated sequences with these compositions.
fn chance_agreement(t: &[u8], s: &[u8]) -> f64 {
    let (fs, ft) = (composition(s), composition(t));
    let p0: f64 = (0..4).map(|b| fs[b] * ft[b]).sum();
    p0.clamp(1e-3, 0.98)
}

/// ML change point of the agreement of read tail `t` with consensus tail `tt` (N neutral).
fn agree_len(t: &[u8], tt: &[u8], s_m: f64, s_x: f64) -> usize {
    let (mut best, mut cum, mut arg) = (0.0f64, 0.0f64, 0usize);
    for j in 0..t.len().min(tt.len()) {
        let (a, b) = (t[j], tt[j]);
        cum += if a == b'N' || b == b'N' {
            0.0
        } else if a == b {
            s_m
        } else {
            s_x
        };
        if cum > best {
            best = cum;
            arg = j + 1;
        }
    }
    arg
}

/// Agreement a read tail needs to carry the junction: `min_block` bases at the uniform null,
/// re-derived under the composition-matched null so the false-carry probability stays
/// 4^-`min_block` (4^-8 at the default).
fn carry_min(p0: f64, min_block: usize) -> usize {
    let n = (min_block as f64 * 4f64.ln() / -p0.ln()).ceil() as usize;
    n.max(min_block)
}

// ---------------------------------------------------------------------------------------------

/// Run the named-breakend path over one BAM.
#[allow(clippy::too_many_arguments)]
pub(crate) fn run<HS: std::hash::BuildHasher + Sync>(
    bam_path: &Path,
    reference: &Path,
    index_path: &Path,
    index: &FusionIndex<HS>,
    k: usize,
    ref_kmers: &ReferenceKmers,
    ref_positions: &ReferencePositions,
    fusion_qnames: &HashMap<Vec<u8>, String>,
    params: &NameParams,
) -> Result<NameReport> {
    anyhow::ensure!(
        index.has_strand,
        "--breakend-names needs a fusion index with gene bodies (tx coordinates); rebuild it"
    );
    anyhow::ensure!(
        params.margin == 2 || params.margin == 3,
        "--breakend-name-margin must be 2 or 3"
    );
    let t0 = std::time::Instant::now();
    let mut fasta = crate::build_fusion_index::IndexedFasta::open(reference)?;
    let bodies = load_bodies(index, &mut fasta)?;

    // ---- pass 1: records with one anchored gene and a straddle-shaped novel run ----
    let mut recs: Vec<Rec> = Vec::new();
    let mut needed: HashSet<u64> = HashSet::new();
    let mut n_records = 0usize;
    for_each_record(
        bam_path,
        reference,
        params.policy,
        |_| true,
        |qname, seq, record| {
            n_records += 1;
            if fusion_qnames.contains_key(qname) || seq.len() < k + params.min_block {
                return;
            }
            let hits = index_hits(&seq, k, index);
            let Some((g1, n1, n2)) = top_genes(&hits) else {
                return;
            };
            if n1 < params.min_anchor || n2 >= params.min_anchor {
                return;
            }
            let offs = hits.iter().filter(|h| h.3 == g1).map(|h| h.0);
            let (gmin, gmax) = offs.fold((usize::MAX, 0), |(a, b), o| (a.min(o), b.max(o)));
            // Only runs wholly outside the gene block can qualify: skip the filter inside it.
            let kmers: Vec<(u64, usize)> = kmer_iter(&seq, k)
                .filter(|&(_, off)| off <= gmin || off >= gmax)
                .collect();
            if best_straddle(
                &kmers,
                &|h| !ref_kmers.contains(h),
                gmin,
                gmax,
                true,
                true,
                k,
                params.min_block,
            )
            .is_none()
            {
                return;
            }
            needed.extend(hits.iter().filter(|h| h.3 == g1).map(|h| h.1));
            let (umi, umi_from_name) = record_umi_and_source(record);
            recs.push(Rec {
                qname: qname.to_vec(),
                umi,
                umi_from_name,
                seq,
                gene: g1,
            });
        },
    )?;
    // A read-name "UMI" pass 1 decided is the sample barcode (raw values, sample-wide:
    // `molecules::UmiCensus`) is no tag: those records are untagged here, and in the fragment
    // scan below. Never decided here, on this subset: a cluster of 20+ copies of ONE molecule
    // normalises to one value and would read as a barcode, dropping the tag that says the copies
    // are one molecule — so one family met a four-molecule floor by footprint.
    for r in recs.iter_mut() {
        if params.umi.ignores(&r.umi, r.umi_from_name) {
            r.umi.clear();
        }
    }
    // One order fixed by the reads (bases, then gene, then name), not by where records sit in the
    // file: candidates, clusters and their tie-breaks are built in this order, and a name-sorted or
    // renamed copy of the same BAM must give the same answer.
    recs.sort_by(|a, b| (&a.seq, a.gene, &a.qname).cmp(&(&b.seq, b.gene, &b.qname)));
    let t_pass1 = t0.elapsed().as_secs_f64();
    let positions = load_positions(index_path, &needed, index, &bodies, &mut fasta, k)?;
    let refs = Refs { bodies, positions };
    let t_pos = t0.elapsed().as_secs_f64();

    // ---- B1 with sequence-defined walls ----
    // `candidate` reads only its record and shared, unchanging inputs, so the records are judged
    // on a pool of `params.threads` workers; an indexed collect keeps `recs` order, which is the
    // order the candidates had when judged one after another.
    let all: Vec<Cand> = {
        use rayon::prelude::*;
        rayon::ThreadPoolBuilder::new()
            .num_threads(params.threads.max(1))
            .build()
            .context("named breakends: failed to build the candidate thread pool")?
            .install(|| {
                recs.par_iter()
                    .enumerate()
                    .filter_map(|(i, r)| {
                        candidate(i, r, k, index, &refs, ref_kmers, params.min_block)
                    })
                    .collect()
            })
    };
    // Pre-strike candidates by fragment, for the junction-consistency test.
    let mut by_frag: HashMap<&[u8], Vec<usize>> = HashMap::new();
    for (ci, c) in all.iter().enumerate() {
        by_frag
            .entry(recs[c.rec].qname.as_slice())
            .or_default()
            .push(ci);
    }
    let mut cands: Vec<Cand> = all
        .iter()
        .map(|c| Cand {
            rec: c.rec,
            gene: c.gene,
            novel: c.novel.clone(),
            strad: c.strad.clone(),
            wall: c.wall.clone(),
            oseq: Vec::new(),
            fstart: c.fstart,
            gstart: c.gstart,
        })
        .collect();
    // (oseq is read from `all` through `rec`; the clustering copy does not need it.)
    let n_cand = cands.len();
    let clusters = build_clusters(&mut cands, &recs, params.min_block);
    // Map clustered candidates back to `all` by record (one candidate per record).
    let cand_of_rec: HashMap<usize, usize> =
        all.iter().enumerate().map(|(i, c)| (c.rec, i)).collect();

    // Clusters that could reach the support floor at all: distinct tags among members.
    let keep: Vec<Vec<usize>> = clusters
        .iter()
        .map(|mem| {
            mem.iter()
                .map(|&i| cand_of_rec[&cands[i].rec])
                .collect::<Vec<usize>>()
        })
        .filter(|mem| {
            let mut tags: HashSet<&str> = HashSet::new();
            let mut untagged: HashSet<&[u8]> = HashSet::new();
            for &ci in mem {
                let r = &recs[all[ci].rec];
                if r.umi.is_empty() {
                    untagged.insert(&r.qname);
                } else {
                    tags.insert(&r.umi);
                }
            }
            tags.len() + untagged.len() >= params.min_molecules
        })
        .collect();

    // ---- pass 2: every primary record of the kept clusters' fragments ----
    let need: HashSet<Vec<u8>> = keep
        .iter()
        .flat_map(|m| m.iter().map(|&ci| recs[all[ci].rec].qname.clone()))
        .collect();
    let mut frag_reads: HashMap<Vec<u8>, Vec<(String, Vec<u8>)>> = HashMap::new();
    if !need.is_empty() {
        for_each_record(
            bam_path,
            reference,
            params.policy,
            |q| need.contains(q),
            |qname, seq, record| {
                if need.contains(qname) {
                    frag_reads.entry(qname.to_vec()).or_default().push({
                        let (mut u, from_name) = record_umi_and_source(record);
                        if params.umi.ignores(&u, from_name) {
                            u.clear();
                        }
                        (u, seq)
                    });
                }
            },
        )?;
    }
    // Molecule ids for the walk: the fragment's tag, or the fragment itself when untagged.
    let mut mol_ids: HashMap<String, usize> = HashMap::new();
    let mut mol_of = |umi: &str, qname: &[u8]| -> usize {
        let key = if umi.is_empty() {
            format!("\u{0}{}", String::from_utf8_lossy(qname))
        } else {
            umi.to_string()
        };
        let n = mol_ids.len();
        *mol_ids.entry(key).or_insert(n)
    };

    // ---- stage 1: the tail of every kept cluster ----
    // Members at the modal wall are piled up and the pileup walked outward over the member
    // fragments' reads: the cluster's tail consensus, placed below whatever its first bases are
    // (`stage1_seed`).
    struct Stage1 {
        members: Vec<usize>,
        wall: Wall,
        /// The farthest member one-sided wall (genomic position) on the seed wall's contig and
        /// side (`modal_seed`, `recut_seed`): where the stage-2 wall span ends.
        reach: i64,
        tail: Vec<u8>,
    }
    let mut stage1: Vec<Stage1> = Vec::new();
    let mut tailless: Vec<NamedBreakend> = Vec::new();
    let floor = super::breakends::placement_min_len(k);
    for mem in &keep {
        let m: Vec<&Cand> = mem.iter().map(|&ci| &all[ci]).collect();
        let reads = member_reads(mem, &all, &recs, &frag_reads, &mut mol_of);
        let rr: Vec<(usize, &[u8])> = reads.iter().map(|(m, s)| (*m, s.as_slice())).collect();
        // The modal seed's tail; when there is none, or it is too short to place, the re-cut
        // seed's too (fix review F5-4), the longer kept (ties: the modal one).
        let walked = |s: Option<(Wall, i64, Vec<u8>, Vec<u8>)>| {
            s.map(|(wall, reach, seed, ctx)| (wall, reach, walk(&ctx, &seed, &rr, k)))
        };
        let mut pick = walked(modal_seed(&m, &recs, k));
        if pick.as_ref().is_none_or(|p| p.2.len() < floor) {
            if let Some(r) = walked(recut_seed(&m, &recs, k, params.min_block)) {
                if pick.as_ref().is_none_or(|p| r.2.len() > p.2.len()) {
                    pick = Some(r);
                }
            }
        }
        let Some((wall, reach, tail)) = pick else {
            tailless.push(no_seed_row(&m, &recs, k, params.min_block));
            continue;
        };
        stage1.push(Stage1 {
            members: mem.clone(),
            wall,
            reach,
            tail,
        });
    }

    // ---- placement (F-021): the modal diagonal of the tail's k-mers ----
    // First by the breakend route's own rule: the tail's sampled genome-unique k-mers
    // (`--reference-positions`), one batched lookup for every tail. A tail that rule cannot
    // place (a repeat-derived tail has no genome-unique k-mer) is placed by the same rule over
    // the occurrences of ALL its k-mers in the panel's gene bodies, repeats included; that the
    // named stretch is unique genome-wide is what the certificate proves afterwards.
    let mut places: Vec<Option<TailPlace>> = {
        let mut hashes: Vec<u64> = Vec::new();
        for s1 in &stage1 {
            hashes.extend(
                kmer_iter(&s1.tail, k)
                    .map(|(h, _)| h)
                    .filter(|&h| sampled(h, ref_positions.sample_mod)),
            );
        }
        let hits = ref_positions.lookup(&hashes)?;
        stage1
            .iter()
            .map(|s1| place_by_unique_kmers(&s1.tail, k, &hits, ref_positions))
            .collect()
    };
    {
        let queries: HashSet<u64> = stage1
            .iter()
            .zip(&places)
            .filter(|(_, p)| p.is_none())
            .flat_map(|(s1, _)| kmer_iter(&s1.tail, k).map(|(h, _)| h))
            .collect();
        let occ = panel_occurrences(&refs.bodies, &queries, k);
        for (s1, p) in stage1.iter().zip(places.iter_mut()) {
            if p.is_none() {
                *p = place_by_panel_kmers(&s1.tail, k, &occ, &refs.bodies);
            }
        }
    }

    // ---- per tail: the untemplated stretch, the partner, support, the named tail ----
    let mut rows: Vec<NamedBreakend> = Vec::new();
    let (mut n_unplaced, mut n_local, mut n_not_panel) = (0usize, 0usize, 0usize);
    let mut short = ShortTails {
        floor: super::breakends::placement_min_len(k),
        ..ShortTails::default()
    };
    for (s1, place) in stage1.iter().zip(&places) {
        let gene = all[s1.members[0]].gene;
        // The partner geometry of a placed tail: the junction's segmentation (the refined wall,
        // the untemplated stretch, where the partner's own sequence starts) and the partner
        // reference along the diagonal from there. `place` is in the coordinates of `tt`, the
        // tail from the refined wall.
        struct Geo {
            place: TailPlace,
            untemplated: usize,
            pstart0: i64,
            partners: Vec<u32>,
            pref: Vec<Option<u8>>,
        }
        let mut tt: Vec<u8> = s1.tail.clone();
        let mut wall = s1.wall.clone();
        let (mut wall_lo, mut wall_hi) = (wall.pos, wall.pos);
        let geo: Option<Geo> = match place {
            // A tail shorter than the placement floor could not have been placed whatever it
            // is: counted, and a `short_tail` row (fix review F5-4; Mark 2026-10-15: no kept
            // cluster is silent). A tail that could hold the floor's k-mers and still was not
            // placed is an `unplaced` row.
            None if s1.tail.len() < short.floor => {
                if s1.tail.len() < k {
                    short.below_k += 1;
                } else {
                    short.below_floor += 1;
                }
                let m: Vec<&Cand> = s1.members.iter().map(|&ci| &all[ci]).collect();
                let mut row = tailless_row(&m, &recs, k, &s1.wall, s1.reach, params.min_block);
                row.verdict = "short_tail";
                row.tail = String::from_utf8_lossy(&s1.tail).into_owned();
                tailless.push(row);
                continue;
            }
            None => {
                n_unplaced += 1;
                None
            }
            Some(pl) => {
                // F-022, step 1: with the partner placed, the wall is where the partner's
                // reference explains the bases better than the gene's continuation — both
                // references compared base by base over the gene-side bases the wall model read
                // (`gene_side`) and the placed stretch of the tail, not the gene's alone.
                let body = &refs.bodies[gene as usize];
                // The gene side is read from the seed's members re-cut at its wall, over the span
                // from the seed wall to its reach (`s1.reach`, the farthest member wall on its
                // side): the wall span that admits the other members to the support below (C6-012)
                // is what this segmentation finds. With a re-cut seed (C7-006) one member's own
                // wall is the seed wall, and one member cannot vote a gene side, so the wall was
                // never refined (fix review F5-3). For a modal seed the reach also runs past the
                // modal wall (C6-012 monotonicity, Mark 2026-10-15: A), so members walled beyond
                // it vote too, re-cut back to it; their bases before the modal wall are gene bases
                // by their own wall (audit 8 G2-2: this said a modal seed's span was the wall
                // itself).
                let seed_span = (s1.wall.pos.min(s1.reach), s1.wall.pos.max(s1.reach));
                let recut: Vec<Cand> = s1
                    .members
                    .iter()
                    .filter_map(|&ci| {
                        recut_at_named_wall(&all[ci], &s1.wall, seed_span, params.min_block)
                    })
                    .collect();
                let at_wall: Vec<&Cand> = recut.iter().collect();
                let gside = gene_side(&at_wall, &recs);
                let gs = gside.len() as i64;
                let end = pl.seg_end.min(s1.tail.len());
                let read: Vec<u8> = [&gside[..], &s1.tail[..end]].concat();
                let gref: Vec<Option<u8>> = (-gs..end as i64)
                    .map(|i| gene_base(body, &s1.wall, i))
                    .collect();
                let pref = diag_bases(&mut fasta, pl, -gs, read.len())?;
                let seg = segment(&read, &gref, &pref);
                // In the coordinates of the stage-1 tail (its index 0 = the first base past the
                // sequence-defined wall).
                let (w, w_lo, v) = (seg.w - gs, seg.w_lo - gs, seg.v - gs);
                let g_at = |i: i64| s1.wall.pos + s1.wall.dir as i64 * (i + 1);
                wall.pos = g_at(w);
                (wall_lo, wall_hi) = (g_at(w_lo).min(g_at(w)), g_at(w_lo).max(g_at(w)));
                let delta = w + 1;
                // F-022, step 2: the tail from the refined wall, which naming, the junction
                // test and the certificate below all read.
                if delta != 0 {
                    let full: Vec<u8> = [&gside[..], &s1.tail[..]].concat();
                    tt = full[(gs + delta) as usize..].to_vec();
                }
                let pl = pl.shifted(delta);
                let untemplated = (v - w) as usize;
                let pstart0 = pl.pos0(untemplated as i64);
                let local = pl.chrom == wall.chrom && (pstart0 - wall.pos).abs() <= LOCAL_MAX_DIST;
                let in_own = pl.chrom == index.gene_chroms[gene as usize]
                    && pstart0 >= index.gene_tx_start[gene as usize] - BODY_PAD
                    && pstart0 < index.gene_tx_end[gene as usize] + BODY_PAD;
                if local || in_own {
                    n_local += 1;
                    continue;
                }
                // F-017: the partner is the gene whose annotated body holds the partner's first
                // base, a tie named A/B.
                let partners = partners_at(index, &pl.chrom, pstart0);
                if partners.is_empty() {
                    n_not_panel += 1;
                    continue;
                }
                let n = tt.len().saturating_sub(untemplated);
                let pref = diag_bases(&mut fasta, &pl, untemplated as i64, n)?;
                Some(Geo {
                    place: pl,
                    untemplated,
                    pstart0,
                    partners,
                    pref,
                })
            }
        };
        let tt: &[u8] = &tt;
        // The stage-1 tail's longest exact stretch at the partner: the composition the
        // junction test's null is built from (the tail itself when unplaced).
        let (off_v1, ell_v1) = match &geo {
            Some(g) => longest_run(tt.get(g.untemplated..).unwrap_or(&[]), &g.pref),
            None => (0, 0),
        };
        let s_ref: &[u8] = match &geo {
            Some(g) if ell_v1 > 0 => &tt[g.untemplated + off_v1..g.untemplated + off_v1 + ell_v1],
            _ => tt,
        };
        let member_q: HashSet<&[u8]> = s1
            .members
            .iter()
            .map(|&ci| recs[all[ci].rec].qname.as_slice())
            .collect();
        let mut member_sorted: Vec<&[u8]> = member_q.iter().copied().collect();
        member_sorted.sort_unstable();
        // Records of the member fragments (pre-strike candidates) of the cluster's gene whose
        // one-sided wall lies in the junction's wall span — the named interval and the stretch
        // up to the modal one-sided wall, not only the modal point (C6-012) — in fragment order,
        // re-cut at the refined wall (`recut_at_named_wall`). The pileup, the junction test, the
        // support and the named tail below all read these records.
        // With a re-cut stage-1 seed (C7-006) the stretch reaches the farthest member wall the
        // seed was piled from: every such member was taken as this junction's to build the tail,
        // and the junction test below decides, record by record, whether it carries.
        let span = (
            wall_lo.min(s1.wall.pos).min(s1.reach),
            wall_hi.max(s1.wall.pos).max(s1.reach),
        );
        let at_refined: Vec<Cand> = member_sorted
            .iter()
            .flat_map(|q| by_frag.get(q).into_iter().flatten())
            .map(|&ci| &all[ci])
            .filter(|c| c.gene == gene)
            .filter_map(|c| recut_at_named_wall(c, &wall, span, params.min_block))
            .collect();
        // Each record joined to its fragment's reads that place no wall here (`extend_by_mates`):
        // a fragment is one molecule, so a tail base it shows only on its
        // mate (a read with too few gene bases to place a wall) is that molecule's, and counts
        // toward the pileup and the coverage below as such. A mate that is itself one of these
        // records is skipped: its bases are piled up already. Only the bases grow: footprints
        // take the record's own length (`JunctionRead::len`), so molecule counts do not move.
        let walled: HashSet<(&[u8], &[u8])> = at_refined
            .iter()
            .map(|c| (recs[c.rec].qname.as_slice(), recs[c.rec].seq.as_slice()))
            .collect();
        let at_refined: Vec<Cand> = at_refined
            .iter()
            .map(|c| {
                let q = recs[c.rec].qname.as_slice();
                let mates: Vec<&[u8]> = frag_reads
                    .get(q)
                    .into_iter()
                    .flatten()
                    .map(|(_, s)| s.as_slice())
                    .filter(|s| !walled.contains(&(q, *s)))
                    .collect();
                let mut c = c.clone();
                if !mates.is_empty() {
                    c.oseq = extend_by_mates(&c.oseq, &mates);
                }
                c
            })
            .collect();
        let atw: Vec<&Cand> = at_refined.iter().collect();
        let (seed2, ctx2) = match pileup(&atw, &recs, k) {
            Some((_, _, s, c)) => (s, c),
            None => (Vec::new(), None),
        };
        // Per record: tail, agreement length, carry threshold.
        let rec_a: Vec<(&Cand, &[u8], usize, usize)> = atw
            .iter()
            .map(|c| {
                let t = &c.oseq[c.fstart.min(c.oseq.len())..];
                let p0 = chance_agreement(t, s_ref);
                let (sm, sx) = ((0.99 / p0).ln(), (0.01 / (1.0 - p0)).ln());
                (
                    *c,
                    t,
                    agree_len(t, tt, sm, sx),
                    carry_min(p0, params.min_block),
                )
            })
            .collect();
        let carry_q: HashSet<&[u8]> = rec_a
            .iter()
            .filter(|(_, t, a, n)| *a >= t.len().min(*n))
            .map(|(c, _, _, _)| recs[c.rec].qname.as_slice())
            .collect();
        let carry: Vec<&(&Cand, &[u8], usize, usize)> = rec_a
            .iter()
            .filter(|(c, _, _, _)| carry_q.contains(recs[c.rec].qname.as_slice()))
            .collect();
        let jr: Vec<JunctionRead> = carry
            .iter()
            .map(|(c, _, _, _)| JunctionRead {
                fragment: &recs[c.rec].qname,
                umi: &recs[c.rec].umi,
                j: c.fstart,
                // The record as sequenced, not its mate-extended bases (`extend_by_mates`).
                len: recs[c.rec].seq.len(),
            })
            .collect();
        // Each carrying fragment's footprint is the whole fragment's (audit 6 RPT-5): its other
        // reads placed on the junction's arm — the gene's reference up to the named wall, then
        // the tail up to the partner's first base and the partner's reference along the placed
        // diagonal (the tail alone when unplaced). From the carrying reads alone, fixed-length
        // reads starting within the copy window shared one footprint whatever their mates say.
        let arm = {
            let reach = super::molecules::ARM_REACH;
            let body = &refs.bodies[gene as usize];
            let gene_side: Vec<u8> = (-(reach as i64)..0)
                .map(|i| gene_base(body, &wall, i).unwrap_or(b'N'))
                .collect();
            let far: Vec<u8> = match &geo {
                Some(g) => {
                    let head = &tt[..g.untemplated.min(tt.len())];
                    let partner = diag_bases(&mut fasta, &g.place, g.untemplated as i64, reach)?;
                    head.iter()
                        .copied()
                        .chain(partner.into_iter().map(|b| b.unwrap_or(b'N')))
                        .collect()
                }
                None => tt.to_vec(),
            };
            Arm::new(&gene_side, &far, k)
        };
        // The carrying fragments' other reads: every calling read of the fragment (`frag_reads`)
        // but its carrying records.
        let carried: HashSet<(&[u8], &[u8])> = carry
            .iter()
            .map(|(c, _, _, _)| (recs[c.rec].qname.as_slice(), recs[c.rec].seq.as_slice()))
            .collect();
        let mut carry_names: Vec<&[u8]> = carry_q.iter().copied().collect();
        carry_names.sort_unstable();
        let others: Vec<OtherRead> = carry_names
            .iter()
            .flat_map(|&q| {
                let carried = &carried;
                frag_reads
                    .get(q)
                    .into_iter()
                    .flatten()
                    .filter(move |(_, s)| !carried.contains(&(q, s.as_slice())))
                    .map(move |(_, s)| OtherRead {
                        fragment: q,
                        seq: s,
                    })
            })
            .collect();
        let mc = whole_fragment_molecules(&jr, &others, arm.as_ref());
        let frag_mol = |c: &Cand| -> String {
            let r = &recs[c.rec];
            if r.umi.is_empty() {
                format!("\u{0}{}", String::from_utf8_lossy(&r.qname))
            } else {
                r.umi.clone()
            }
        };
        let mut starts: HashMap<&[u8], &[u8]> = HashMap::new();
        for (c, _, _, _) in &carry {
            let s16 = &c.oseq[..16.min(c.oseq.len())];
            let e = starts.entry(recs[c.rec].qname.as_slice()).or_insert(s16);
            if s16 < *e {
                *e = s16;
            }
        }
        let n_starts = starts.values().collect::<HashSet<_>>().len();
        // Coverage: each pileup base shown by >= 2 molecules whose own base agrees.
        let votes: Vec<(String, &[u8], usize)> = carry
            .iter()
            .map(|(c, t, a, _)| (frag_mol(c), *t, *a))
            .collect();
        let covered = covered_len(&seed2, &votes);
        let (tn, walked) = if covered < seed2.len() || ctx2.is_none() {
            (seed2[..covered].to_vec(), false)
        } else {
            let reads = member_reads(&s1.members, &all, &recs, &frag_reads, &mut mol_of);
            let rr: Vec<(usize, &[u8])> = reads.iter().map(|(m, s)| (*m, s.as_slice())).collect();
            (walk(ctx2.as_deref().expect("ctx"), &seed2, &rr, k), true)
        };
        // The named tail S: the longest stretch of the junction-consistent tail, past the
        // untemplated bases, that IS the partner's reference along the placed diagonal (first on
        // ties, nearest the junction). An isolated mismatch splits the stretch, never the event.
        let (tail_offset, ell, tail_pos, tail) = match &geo {
            Some(g) => {
                let u = g.untemplated;
                let pref = if tn.len() > tt.len() {
                    diag_bases(&mut fasta, &g.place, u as i64, tn.len() - u)?
                } else {
                    g.pref.clone()
                };
                // A junction-consistent tail cut before the partner's first base has no stretch.
                let past = tn.get(u..).unwrap_or(&[]);
                let (o, l) = longest_run(past, &pref);
                let s = String::from_utf8_lossy(&past[o..o + l]).into_owned();
                (o, l, g.place.pos0((u + o) as i64) + 1, s)
            }
            None => (0, 0, 0, String::from_utf8_lossy(tt).into_owned()),
        };
        let members: Vec<Vec<u8>> = member_sorted.iter().map(|q| q.to_vec()).collect();
        let verdict = if geo.is_none() {
            "unplaced"
        } else if ell < ell_min(params.margin) {
            "short"
        } else if mc.independent < params.min_molecules {
            "lowsupport"
        } else {
            "certify"
        };
        let untemplated = geo
            .as_ref()
            .map(|g| String::from_utf8_lossy(&tt[..g.untemplated.min(tt.len())]).into_owned())
            .unwrap_or_default();
        let (p_chrom, p_pos, p_strand, partners, untemplated_len, placed_by) = match geo {
            Some(g) => (
                g.place.chrom.clone(),
                g.pstart0 + 1,
                if g.place.forward { '+' } else { '-' },
                g.partners,
                g.untemplated,
                g.place.by,
            ),
            None => (String::new(), 0, '.', Vec::new(), 0, ""),
        };
        let partner_dist_to_tx = partners.first().map(|&g| dist_to_body(index, g, p_pos - 1));
        rows.push(NamedBreakend {
            gene_idx: gene,
            partners,
            partner_dist_to_tx,
            wall_chrom: wall.chrom.clone(),
            wall_pos0: wall.pos,
            wall_lo0: wall_lo,
            wall_hi0: wall_hi,
            wall_dir: wall.dir,
            p_chrom,
            p_pos,
            p_strand,
            untemplated_len,
            untemplated,
            placed_by,
            ell_v1,
            ell,
            tail_offset,
            tail_pos,
            tail,
            support: mc.independent,
            n_footprints: mc.footprints,
            n_tags: mc.tags,
            n_starts,
            n_carry_frags: carry_q.len(),
            n_member_frags: member_q.len(),
            n_at_wall: atw.len(),
            seed_len: seed2.len(),
            covered,
            walked,
            cert_m2: None,
            cert_m3: None,
            verdict,
            members,
        });
    }

    let t_tails = t0.elapsed().as_secs_f64();
    // ---- the certificate, on demand, for the rows that would otherwise be named ----
    let to_cert: Vec<usize> = (0..rows.len())
        .filter(|&i| rows[i].verdict == "certify")
        .collect();
    if !to_cert.is_empty() {
        let mut genome = tail_cert::FastaGenome {
            path: reference.to_path_buf(),
            fasta: crate::build_fusion_index::IndexedFasta::open(reference)?,
            positions: ref_positions,
        };
        let mut queries: Vec<CertQuery> = Vec::new();
        let mut slot: HashMap<CertQuery, usize> = HashMap::new();
        let mut want = |r: &NamedBreakend, m: usize, queries: &mut Vec<CertQuery>| -> usize {
            let q = CertQuery {
                s: r.tail.as_bytes().to_vec(),
                p_chrom: r.p_chrom.clone(),
                p_pos: r.tail_pos,
                p_strand: r.p_strand,
                margin: m,
            };
            *slot.entry(q.clone()).or_insert_with(|| {
                queries.push(q);
                queries.len() - 1
            })
        };
        // Margin 3 always (it decides the thin-margin flag); margin 2 when that is the rule.
        // One call, so the genome is scanned once for every tail of the sample.
        let slots: Vec<(usize, Option<usize>)> = to_cert
            .iter()
            .map(|&i| {
                let s3 = want(&rows[i], 3, &mut queries);
                let s2 = (params.margin == 2).then(|| want(&rows[i], 2, &mut queries));
                (s3, s2)
            })
            .collect();
        let v = tail_cert::certify(&mut genome, &queries, params.threads)?;
        for (j, &i) in to_cert.iter().enumerate() {
            let r = &mut rows[i];
            let (s3, s2) = slots[j];
            r.cert_m3 = Some(v[s3].label());
            r.cert_m2 = s2.map(|x| v[x].label());
            let ok = match s2 {
                Some(x) => v[x].is_pass(),
                None => v[s3].is_pass(),
            };
            r.verdict = if ok { "named" } else { "cert-fail" };
            if let Verdict::Fail { other } = &v[s3] {
                tracing::debug!(gene = %index.gene_names[r.gene_idx as usize], ?other,
                    "named breakends: a copy within two edits");
            }
        }
    }
    // The kept clusters that yielded no seed, after every evaluated tail (C7-006).
    // The kept clusters with no placeable tail, after every evaluated tail: `no_seed` rows (stage
    // 1), then `short_tail` rows.
    let n_no_seed = tailless.iter().filter(|r| r.verdict == "no_seed").count();
    rows.extend(tailless);
    let n_named = rows.iter().filter(|r| r.is_named()).count();
    info!(
        n_records,
        n_prefiltered = recs.len(),
        n_candidates = n_cand,
        n_clusters = clusters.len(),
        n_kept = keep.len(),
        n_no_seed,
        n_evaluated = rows.len(),
        n_unplaced,
        placement_floor = short.floor,
        n_short_below_k = short.below_k,
        n_short_below_floor = short.below_floor,
        n_local_or_own = n_local,
        n_not_panel,
        n_named,
        margin = params.margin,
        s_pass1 = format!("{t_pass1:.1}"),
        s_positions = format!("{:.1}", t_pos - t_pass1),
        s_tails = format!("{:.1}", t_tails - t_pos),
        s_certificate = format!("{:.1}", t0.elapsed().as_secs_f64() - t_tails),
        "named breakends complete"
    );
    Ok(NameReport {
        rows,
        short_tails: short,
        placed_local_or_own: n_local,
        placed_not_panel: n_not_panel,
    })
}

/// Header of the named-breakend TSV (`--fusion-named-breakends-output`); guarded against
/// docs/OUTPUTS.md by `tests/outputs_doc.rs`.
pub(crate) const TSV_HEADER: &str = "sample_id\tgene\tpartner\tverdict\tname_margin\tthin_margin\tgene_wall_chrom\tgene_wall_pos\twall_lo\twall_hi\tjunction_side\tpartner_chrom\tpartner_pos\tpartner_strand\tuntemplated_len\tplaced_by\tell_stage1\tell\ttail_offset\tn_tie\tn_molecules\tn_footprints\tn_umis\tn_starts\tn_carry_fragments\tn_member_fragments\tn_at_wall\tpileup_len\tcovered_len\twalked\tcert_m2\tcert_m3\ttail\tpartner_dist_to_tx";

/// Write every evaluated tail, one row each, in cluster order, then a `no_seed` row per kept
/// cluster that yielded no tail and a `short_tail` row per kept cluster whose tail is under the
/// placement floor. An `unplaced` or `short_tail` row has no partner columns (`NA`) and carries
/// the tail that could not be placed; a `no_seed` row has neither partner nor tail.
pub(crate) fn write_tsv<HS: std::hash::BuildHasher + Sync>(
    rep: &NameReport,
    sample_id: &str,
    index: &FusionIndex<HS>,
    path: &Path,
) -> Result<()> {
    use std::io::Write;
    let mut w = crate::out_file::OutFile::create(path)
        .with_context(|| format!("failed to create {}", path.display()))?;
    writeln!(w, "{TSV_HEADER}")?;
    let na = |v: Option<String>| v.unwrap_or_else(|| "NA".into());
    for r in &rep.rows {
        let placed = !r.partners.is_empty();
        let p = |v: String| if placed { v } else { "NA".into() };
        let fields: Vec<String> = vec![
            sample_id.to_string(),
            index.gene_names[r.gene_idx as usize].clone(),
            p(partner_name(r, index)),
            r.verdict.to_string(),
            na(r.achieved_margin().map(|m| m.to_string())),
            if r.achieved_margin().is_some() {
                if r.thin_margin() { "yes" } else { "no" }.to_string()
            } else {
                "NA".into()
            },
            r.wall_chrom.clone(),
            (r.wall_pos0 + 1).to_string(),
            (r.wall_lo0 + 1).to_string(),
            (r.wall_hi0 + 1).to_string(),
            if r.gene_left() { "right" } else { "left" }.to_string(),
            p(r.p_chrom.clone()),
            p(r.p_pos.to_string()),
            p(r.p_strand.to_string()),
            p(r.untemplated_len.to_string()),
            p(r.placed_by.to_string()),
            p(r.ell_v1.to_string()),
            p(r.ell.to_string()),
            p(r.tail_offset.to_string()),
            r.partners.len().to_string(),
            r.support.to_string(),
            r.n_footprints.to_string(),
            na(r.n_tags.map(|t| t.to_string())),
            r.n_starts.to_string(),
            r.n_carry_frags.to_string(),
            r.n_member_frags.to_string(),
            r.n_at_wall.to_string(),
            r.seed_len.to_string(),
            r.covered.to_string(),
            r.walked.to_string(),
            r.cert_m2.unwrap_or("NA").to_string(),
            r.cert_m3.unwrap_or("NA").to_string(),
            r.tail.clone(),
            na(r.partner_dist_to_tx.map(|d| d.to_string())),
        ];
        writeln!(w, "{}", fields.join("\t"))?;
    }
    w.commit()
}

/// Every primary record of the member fragments, as (molecule id, bases).
fn member_reads(
    members: &[usize],
    all: &[Cand],
    recs: &[Rec],
    frag_reads: &HashMap<Vec<u8>, Vec<(String, Vec<u8>)>>,
    mol_of: &mut dyn FnMut(&str, &[u8]) -> usize,
) -> Vec<(usize, Vec<u8>)> {
    let mut qs: Vec<&[u8]> = members
        .iter()
        .map(|&ci| recs[all[ci].rec].qname.as_slice())
        .collect();
    qs.sort_unstable();
    qs.dedup();
    // In the reads' own order (bases, then tag, then name), and molecule ids handed out in that
    // order, so neither the walk's input order nor its ids depend on what the reads are called.
    let mut reads: Vec<(&Vec<u8>, &str, &[u8])> = qs
        .iter()
        .flat_map(|&q| {
            frag_reads
                .get(q)
                .into_iter()
                .flatten()
                .map(move |(umi, s)| (s, umi.as_str(), q))
        })
        .collect();
    reads.sort();
    reads
        .into_iter()
        .map(|(s, umi, q)| (mol_of(umi, q), s.clone()))
        .collect()
}

/// Stream every calling read (the run's `ReadPolicy`: secondary, supplementary, QC-fail and, by
/// default, duplicate-flagged records skipped); nothing else is read from the flags but the
/// strand the record was stored on, to recover the bases as sequenced. A CRAM is decoded with
/// the run's `--reference` (*change after v0.1.26, audit 6 C6-029:* it was opened with none, so
/// htslib looked a reference up by itself; `reads_input`).
fn for_each_record(
    bam_path: &Path,
    reference: &Path,
    policy: crate::read_policy::ReadPolicy,
    // Read-name filter, tested before the sequence is decoded: a record it rejects is skipped
    // exactly as if `f` had ignored it, without the decode.
    wanted: impl Fn(&[u8]) -> bool,
    mut f: impl FnMut(&[u8], Vec<u8>, &bam::Record),
) -> Result<()> {
    let mut reader = crate::reads_input::open_serial(bam_path, Some(reference))
        .with_context(|| format!("named breakends: failed to open {}", bam_path.display()))?;
    let mut record = bam::Record::new();
    while let Some(r) = reader.read(&mut record) {
        r.context("named breakends: error reading BAM record")?;
        if !policy.is_calling_read(record.flags()) || !wanted(record.qname()) {
            continue;
        }
        let mut seq = crate::read_policy::as_sequenced(&record.seq().as_bytes(), record.flags());
        seq.make_ascii_uppercase();
        f(record.qname(), seq, &record);
    }
    Ok(())
}

/// A named breakend with only its geometry set, for orientation tests.
#[cfg(test)]
pub(crate) fn geometry_only(
    gene: u32,
    partner: u32,
    wall_dir: i8,
    p_strand: char,
) -> NamedBreakend {
    NamedBreakend {
        gene_idx: gene,
        partners: vec![partner],
        wall_chrom: "chr1".into(),
        wall_pos0: 999,
        wall_lo0: 999,
        wall_hi0: 999,
        wall_dir,
        p_chrom: "chr2".into(),
        p_pos: 5_000,
        partner_dist_to_tx: Some(0),
        p_strand,
        untemplated_len: 0,
        untemplated: String::new(),
        placed_by: "unique_kmers",
        ell_v1: 40,
        ell: 40,
        tail_offset: 0,
        tail_pos: 5_000,
        tail: String::new(),
        support: 5,
        n_footprints: 5,
        n_tags: None,
        n_starts: 5,
        n_carry_frags: 5,
        n_member_frags: 5,
        n_at_wall: 5,
        seed_len: 0,
        covered: 0,
        walked: false,
        cert_m2: Some("pass"),
        cert_m3: Some("pass"),
        verdict: "named",
        members: Vec::new(),
    }
}

#[cfg(test)]
mod orientation_tests {
    use super::{orient, Orientation};

    /// Every strand/side combination. Read gene-left, the gene runs along `+` when the wall faces
    /// right (`wall_dir > 0`) and the partner along `p_strand`; the gene is 5' when both read
    /// sense, the partner when both read antisense, and a mixed reading has no sense strand.
    #[test]
    fn every_strand_and_side_combination() {
        use Orientation::*;
        let cases: &[(char, char, i8, char, Orientation)] = &[
            // gene +, wall right: the gene keeps its 5' end and reads sense.
            ('+', '+', 1, '+', GeneFivePrime),
            ('+', '-', 1, '-', GeneFivePrime),
            ('+', '+', 1, '-', Undetermined("antisense")),
            ('+', '-', 1, '+', Undetermined("antisense")),
            // gene +, wall left: the gene keeps its 3' end.
            ('+', '+', -1, '-', PartnerFivePrime),
            ('+', '-', -1, '+', PartnerFivePrime),
            ('+', '+', -1, '+', Undetermined("antisense")),
            ('+', '-', -1, '-', Undetermined("antisense")),
            // gene -, wall left: the gene keeps its 5' end.
            ('-', '+', -1, '+', GeneFivePrime),
            ('-', '-', -1, '-', GeneFivePrime),
            ('-', '+', -1, '-', Undetermined("antisense")),
            ('-', '-', -1, '+', Undetermined("antisense")),
            // gene -, wall right: the gene keeps its 3' end.
            ('-', '+', 1, '-', PartnerFivePrime),
            ('-', '-', 1, '+', PartnerFivePrime),
            ('-', '+', 1, '+', Undetermined("antisense")),
            ('-', '-', 1, '-', Undetermined("antisense")),
        ];
        for &(gs, ps, wd, pst, want) in cases {
            assert_eq!(
                orient(gs, ps, wd, pst),
                want,
                "gene {gs} partner {ps} wall {wd} p {pst}"
            );
        }
    }

    /// A 5' gene on + whose wall faces right into a 3' gene on -, reached on its - strand: the
    /// classic reciprocal-strand translocation (EWSR1-like on + into an ERG-like gene on -).
    #[test]
    fn a_plus_strand_donor_into_a_minus_strand_acceptor() {
        assert_eq!(orient('+', '-', 1, '-'), Orientation::GeneFivePrime);
        // Seen from the acceptor's side instead: the acceptor on - with the donor read on -.
        assert_eq!(orient('-', '+', 1, '-'), Orientation::PartnerFivePrime);
    }

    #[test]
    fn an_unknown_strand_is_never_guessed() {
        for (gs, ps, pst) in [('.', '+', '+'), ('+', '.', '+'), ('+', '+', '?')] {
            assert_eq!(
                orient(gs, ps, 1, pst),
                Orientation::Undetermined("strand_unknown")
            );
        }
        assert_eq!(
            orient('+', '+', 0, '+'),
            Orientation::Undetermined("strand_unknown")
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The named route merges two wall groups by the breakend route's rule (docs audit A3-26,
    /// audit 7 C7-014): walls within 2 bases, straddles overlapping by at least 15 bases with at
    /// most ONE mismatch, one read's expected sequencing error. It required an exact overlap, so a
    /// read whose one error sat in the overlap stayed a group of its own and a 3 + 1 split of a
    /// four-molecule junction named nothing.
    #[test]
    fn the_named_wall_merge_allows_one_sequencing_error() {
        let a = b"ACGTTGCAAGGCTTACCGATAGCTAGGCTA";
        let b_exact = a[6..].to_vec();
        let mut b_one = b_exact.clone();
        b_one[10] = if b_one[10] == b'A' { b'C' } else { b'A' };
        let mut b_two = b_one.clone();
        b_two[3] = if b_two[3] == b'G' { b'T' } else { b'G' };
        assert!(super::super::breakends::wall_merge_overlaps(a, &b_exact));
        assert!(
            super::super::breakends::wall_merge_overlaps(a, &b_one),
            "one error merges"
        );
        assert!(
            !super::super::breakends::wall_merge_overlaps(a, &b_two),
            "two do not"
        );
    }

    /// The default `--breakend-min-straddle-block`, the block these unit tests were written at.
    const MIN_BLOCK: usize = 8;

    /// The wall walk reads to the end of the read, on both sides: a wall more than 160 bases past
    /// the last collinear k-mer (a long read) is placed at its own base. The walk was capped at
    /// 160 bases (`MAX_EXT`, a prototype's array width), which on such a read put the wall at the
    /// cap and called the gene's remaining bases foreign.
    #[test]
    fn the_wall_walk_reaches_a_wall_beyond_160_bases() {
        let k = 23usize;
        // A gene body with no period, and a foreign base that differs from the body everywhere.
        let mut x = 7u64;
        let body_seq: Vec<u8> = (0..600)
            .map(|_| {
                x = x
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                b"ACGT"[(x >> 62) as usize]
            })
            .collect();
        let other = |b: u8| match b {
            b'A' => b'C',
            b'C' => b'G',
            b'G' => b'T',
            _ => b'A',
        };
        let lo0 = 1000i64;
        let body = Body {
            chrom: "chrT".into(),
            lo0,
            seq: body_seq.clone(),
        };
        let (anchor, gene_run, foreign) = (30usize, 190usize, 40usize);

        // Right: anchor and gene run from body offset 100, then foreign bases.
        let mut right: Vec<u8> = body_seq[100..100 + anchor + gene_run].to_vec();
        right.extend((0..foreign).map(|i| other(body_seq[100 + anchor + gene_run + i])));
        let diag = lo0 + 100;
        let wall = (anchor + gene_run - 1) as i64;
        let got = refine_side(
            &right,
            anchor as i64,
            1,
            diag,
            true,
            &body,
            true,
            k,
            MIN_BLOCK,
        );
        assert_eq!(
            got,
            Some((wall, diag + wall, 1)),
            "right wall at its own base"
        );

        // Left, mirrored: foreign bases, then the gene run and the anchor.
        let start = 300usize;
        let mut left: Vec<u8> = (0..foreign)
            .map(|i| other(body_seq[start - foreign + i]))
            .collect();
        left.extend_from_slice(&body_seq[start..start + gene_run + anchor]);
        let diag = lo0 + start as i64 - foreign as i64;
        let e0 = (foreign + gene_run) as i64 - 1;
        let wall = foreign as i64;
        let got = refine_side(&left, e0, -1, diag, true, &body, false, k, MIN_BLOCK);
        assert_eq!(
            got,
            Some((wall, diag + wall, -1)),
            "left wall at its own base"
        );
    }

    /// A read's k-mers for `best_straddle`: offsets 0..n, novel (hash >= NOVEL) where `novel`
    /// says, reference otherwise.
    fn straddle_read(n: usize, novel: impl Fn(usize) -> bool) -> Vec<(u64, usize)> {
        const NOVEL: u64 = 1 << 40;
        (0..n)
            .map(|o| (if novel(o) { NOVEL + o as u64 } else { o as u64 }, o))
            .collect()
    }

    /// Audit 7 C7-054: the 3k cap on a straddle run (longer is a long novel insertion, not a
    /// junction) reads the run's own length, on both sides. It read the run as cut by the
    /// straddle window, which is one position wider on the gene-left side: a run longer than 3k
    /// at the full gap was cut to exactly 3k and taken on the right, cut to 3k + 1 and refused
    /// on the left, so a read's candidacy depended on the strand it was sequenced from.
    #[test]
    fn a_straddle_runs_length_cap_reads_its_own_length_on_both_sides() {
        let k = 23usize;
        let novel = |h: u64| h >= 1 << 40;
        let long = MAX_STRADDLE_FACTOR * k + 5;
        // Right: gene block at offsets 0..=29, the run at the full gap.
        let (gmax, st) = (29usize, 29 + 1 + ADJ);
        let right = straddle_read(st + long + 10, |o| o >= st && o < st + long);
        assert_eq!(
            best_straddle(&right, &novel, 0, gmax, true, true, k, MIN_BLOCK),
            None,
            "a run longer than the cap is no straddle on the right"
        );
        // Left, mirrored: the run ends at the full gap before the gene block.
        let gmin = 150usize;
        let end = gmin - ADJ;
        let left = straddle_read(gmin + 40, |o| o + long >= end && o < end);
        assert_eq!(
            best_straddle(&left, &novel, gmin, gmin + 29, true, true, k, MIN_BLOCK),
            None,
            "nor on the left"
        );
        // Within the cap, every gap 0..=ADJ qualifies on both sides.
        for len in [MIN_BLOCK, MAX_STRADDLE_FACTOR * k] {
            for gap in 0..=ADJ {
                let st = gmax + 1 + gap;
                let r = straddle_read(st + len + 10, |o| o >= st && o < st + len);
                let got = best_straddle(&r, &novel, 0, gmax, true, true, k, MIN_BLOCK);
                assert_eq!(
                    got.map(|(o, v, right)| (o, v.len(), right)),
                    Some((st, len, true))
                );
                let end = gmin - gap;
                let l = straddle_read(gmin + 40, |o| o + len >= end && o < end);
                let got = best_straddle(&l, &novel, gmin, gmin + 29, true, true, k, MIN_BLOCK);
                assert_eq!(
                    got.map(|(o, v, right)| (o, v.len(), right)),
                    Some((end - len, len, false)),
                    "left, len {len}, gap {gap}"
                );
            }
        }
    }

    /// Four genes: A on chr1 (the breakend's own gene, far away); B and C on chr2, C's body
    /// starting 500 bases after B's ends (so B's body lies in C's padding and vice versa); D and
    /// E on chr3 with overlapping bodies. Strands per test.
    fn tie_index(strands: [char; 5]) -> FusionIndex {
        FusionIndex {
            kmer_to_gene: HashMap::new(),
            gene_names: ["GA", "GB", "GC", "GD", "GE"].map(String::from).to_vec(),
            gene_chroms: ["chr1", "chr2", "chr2", "chr3", "chr3"]
                .map(String::from)
                .to_vec(),
            gene_strands: strands.to_vec(),
            // C is listed before B in the index but lies after it on the genome; E before D
            // likewise: genomic order, not index order, must decide the A/B label.
            gene_tx_start: vec![1_000, 20_000, 30_500, 50_000, 40_000],
            gene_tx_end: vec![9_000, 30_000, 40_000, 60_000, 55_000],
            has_strand: true,
            unique_kmers: None,
            gene_unique_total: None,
            multi_copy_kmers: None,
        }
    }

    /// F-017: the partner is the gene whose UNPADDED body holds the placed position; a gene
    /// whose padding also holds it does not tie with it.
    #[test]
    fn a_tail_in_one_body_and_another_genes_padding_names_the_body() {
        let ix = tie_index(['+'; 5]);
        // 29_800 is in B's body and within 1 kb of C's start (C's padding).
        assert_eq!(partners_at(&ix, "chr2", 29_800), vec![1]);
        // 30_700 is in C's body and within 1 kb of B's end.
        assert_eq!(partners_at(&ix, "chr2", 30_700), vec![2]);
        // The body is half-open: 30_000 is B's padding only, and C's padding too: a tie.
        assert_eq!(partners_at(&ix, "chr2", 30_200), vec![1, 2]);
        // Outside every padded body: no partner.
        assert!(partners_at(&ix, "chr2", 45_000).is_empty());
        assert!(partners_at(&ix, "chr9", 25_000).is_empty());
    }

    /// C7-051: the partner's distance to its annotated body, 0 inside (half-open), counted
    /// outward on either side.
    #[test]
    fn dist_to_body_is_zero_inside_and_counts_outward() {
        // Gene 0 (GA): body 1_000..9_000.
        let ix = tie_index(['+'; 5]);
        assert_eq!(dist_to_body(&ix, 0, 1_000), 0);
        assert_eq!(dist_to_body(&ix, 0, 8_999), 0);
        assert_eq!(dist_to_body(&ix, 0, 9_000), 1);
        assert_eq!(dist_to_body(&ix, 0, 200), 800, "800 bases upstream");
    }

    /// F-017: a position inside two genes' bodies is a true tie, named `GENE1/GENE2` in genomic
    /// order everywhere, with a 5'->3' order only when the two genes share a strand.
    #[test]
    fn a_tail_in_two_overlapping_bodies_is_named_a_slash_b() {
        // E (index 4) starts before D (index 3): genomic order puts E first.
        for (strands, want_order) in [
            (['+', '+', '+', '-', '+'], None),
            (['+', '+', '+', '+', '+'], Some("GA::GE/GD")),
        ] {
            let ix = tie_index(strands);
            let partners = partners_at(&ix, "chr3", 52_000);
            assert_eq!(partners, vec![4, 3]);
            // Gene A + strand, wall right, tail read on + at the partner: both sense when the
            // partners are + as well.
            let mut c = geometry_only(0, 4, 1, '+');
            c.partners = partners;
            assert_eq!(partner_name(&c, &ix), "GE/GD");
            match want_order {
                None => {
                    assert_eq!(
                        c.orientation(&ix),
                        Orientation::Undetermined("strand_unknown")
                    );
                    assert_eq!(order_label(&c, &ix), "index");
                    assert_eq!(fusion_name(&c, &ix), "GA::GE/GD");
                }
                Some(name) => {
                    assert_eq!(c.orientation(&ix), Orientation::GeneFivePrime);
                    assert_eq!(fusion_name(&c, &ix), name);
                }
            }
            // The calls rows and the report carry the same label.
            let rep = NameReport {
                rows: vec![c],
                placed_local_or_own: 0,
                placed_not_panel: 0,
                short_tails: ShortTails::default(),
            };
            let entries = report_entries(&rep, &ix);
            assert_eq!(entries[0].partner, "GE/GD");
            assert!(entries[0].key.contains("GE/GD"), "{}", entries[0].key);
            let named = call_rows(&rep, &ix);
            assert_eq!(named[0].partner_label, Some((4, "GE/GD".to_string())));
            let rows = super::super::emit::build_call_rows(
                &[],
                Vec::new(),
                named,
                "S",
                &ix.gene_names,
                &ix.gene_chroms,
                &HashMap::new(),
            );
            assert_eq!(rows.len(), 1);
            let r = &rows[0];
            match want_order {
                None => {
                    assert_eq!((r.gene_a.as_str(), r.gene_b.as_str()), ("GA", "GE/GD"));
                    assert_eq!(r.named_orientation, None);
                }
                Some(name) => {
                    assert_eq!(format!("{}::{}", r.gene_a, r.gene_b), name);
                    assert_eq!(r.named_orientation.as_deref(), Some(name));
                }
            }
        }
    }

    fn opt(s: &[u8]) -> Vec<Option<u8>> {
        s.iter().map(|&b| Some(b)).collect()
    }

    /// F-022: 60 bases of the partner at 85% identity to the gene's continuation. Compared
    /// with both references, the wall stays at the true junction; it moves only over bases
    /// both explain equally.
    #[test]
    fn the_two_reference_wall_does_not_drift_through_homology() {
        let pseudo = |n: usize, mut x: u64| -> Vec<u8> {
            (0..n)
                .map(|_| {
                    x ^= x << 13;
                    x ^= x >> 7;
                    x ^= x << 17;
                    b"ACGT"[(x & 3) as usize]
                })
                .collect()
        };
        let sub = |b: u8| match b {
            b'A' => b'G',
            b'G' => b'T',
            b'T' => b'C',
            _ => b'A',
        };
        let gene = pseudo(130, 11); // the gene: 30 bases to the wall, then its continuation
        let mut partner = pseudo(130, 13); // the partner: 30 bases before its junction, then on
        for j in 0..60 {
            partner[30 + j] = if j % 7 == 0 {
                sub(gene[30 + j])
            } else {
                gene[30 + j]
            };
        }
        if partner[29] == gene[29] {
            partner[29] = sub(partner[29]);
        }
        let read: Vec<u8> = [&gene[..30], &partner[30..]].concat();
        let seg = segment(&read, &opt(&gene), &opt(&partner));
        assert_eq!(
            seg,
            Seg {
                w_lo: 29,
                w: 29,
                v: 29
            }
        );
        // The same with the first homologous base identical in both: the wall can now be
        // anywhere over the leading run of bases identical in both (homology bases 0..7, up to
        // the next difference at 7), and nowhere else.
        let mut p2 = partner.clone();
        p2[30] = gene[30];
        let r2: Vec<u8> = [&gene[..30], &p2[30..]].concat();
        let seg = segment(&r2, &opt(&gene), &opt(&p2));
        assert_eq!(
            seg,
            Seg {
                w_lo: 29,
                w: 36,
                v: 36
            }
        );
    }

    /// F-022: exact 4-base microhomology: the wall can be any of five positions (all four bases
    /// to the partner .. all four to the gene), a 4-base interval with the point at its gene end.
    #[test]
    fn exact_microhomology_is_a_wall_interval() {
        let gene = b"ACGTTGCAGGTACCTTGAACGTACGATCGGATCACGT".to_vec();
        // The partner differs from the gene everywhere but positions 12..16.
        let mut partner: Vec<u8> = gene.iter().map(|&b| complement(b)).collect();
        partner[12..16].copy_from_slice(&gene[12..16]);
        let read: Vec<u8> = [&gene[..16], &partner[16..]].concat();
        let seg = segment(&read, &opt(&gene), &opt(&partner));
        assert_eq!(
            seg,
            Seg {
                w_lo: 11,
                w: 15,
                v: 15
            }
        );
    }

    /// F-021: with the gene side fixed, the segmentation finds where the partner's own sequence
    /// starts: after an untemplated stretch, and not after an isolated early mismatch.
    #[test]
    fn segmentation_finds_the_untemplated_stretch_and_rides_over_a_mismatch() {
        let partner = b"TTGACCATGCAGTCGATCCAGTAGCATGACT".to_vec();
        let none = vec![None; partner.len()];
        // The read: 3 untemplated bases (differing from the partner's preceding bases), then the
        // partner from its 4th base on.
        let mut read = b"CAC".to_vec();
        read.extend_from_slice(&partner[3..]);
        assert_eq!(
            segment(&read, &none, &opt(&partner)),
            Seg {
                w_lo: -1,
                w: -1,
                v: 2
            }
        );
        // A mismatch at base 5: the partner explains the read from base 0 regardless.
        let mut read = partner.clone();
        read[5] = b'A';
        assert_eq!(segment(&read, &none, &opt(&partner)).v, -1);
        // The longest exact stretch at the partner is past the mismatch.
        assert_eq!(longest_run(&read, &opt(&partner)), (6, partner.len() - 6));
    }

    #[test]
    fn carry_threshold_keeps_the_false_carry_probability_at_four_to_the_minus_eight() {
        assert_eq!(carry_min(0.25, MIN_BLOCK), 8);
        assert_eq!(carry_min(0.5, MIN_BLOCK), 16);
        assert_eq!(carry_min(0.6, MIN_BLOCK), 22);
        // Near-uniform composition stays at the block floor's 8-9.
        assert!(carry_min(0.26, MIN_BLOCK) <= 9);
    }

    #[test]
    fn agreement_is_a_change_point_not_an_exact_prefix() {
        let (sm, sx) = ((0.99f64 / 0.25).ln(), (0.01f64 / 0.75).ln());
        let tt = b"ACGTACGGTCAGTTACGATCGA";
        // One error at 5, recovered by the matches after it.
        let mut t = tt.to_vec();
        t[5] = b'T';
        assert_eq!(agree_len(&t, tt, sm, sx), tt.len());
        // A different continuation from 10 on.
        let mut u = tt[..10].to_vec();
        u.extend_from_slice(b"TTTTTTTTTTTT");
        assert!(agree_len(&u, tt, sm, sx) <= 11);
        // N is neutral.
        let mut n = tt.to_vec();
        n[3] = b'N';
        assert_eq!(agree_len(&n, tt, sm, sx), tt.len());
    }

    /// A tail cut where only one molecule's records reach, though another molecule's mate reads
    /// on: the carrying record holds 75 gene bases and 71 of the tail; its mate, on the other strand,
    /// holds 13 gene bases (too few to place a wall) and 133 of the tail. Joined on their overlap
    /// the fragment reads 75 gene bases and 133 of the tail.
    /// Pseudo-random bases (xorshift; odd seeds).
    fn gen(seed: u64, n: usize) -> Vec<u8> {
        let mut x = seed;
        (0..n)
            .map(|_| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                b"ACGT"[(x & 3) as usize]
            })
            .collect()
    }

    #[test]
    fn a_record_is_extended_by_its_mate_on_their_exact_overlap() {
        let gene = gen(11, 75);
        let tail = gen(13, 133);
        let rec: Vec<u8> = [&gene[..], &tail[..71]].concat();
        let mate_fwd: Vec<u8> = [&gene[62..], &tail[..]].concat();
        let mate = revcomp(&mate_fwd);
        let ext = extend_by_mates(&rec, &[&mate]);
        assert_eq!(ext, [&gene[..], &tail[..]].concat());
        // A mate sharing fewer than MATE_OVERLAP bases, or none, extends nothing.
        let short: Vec<u8> = tail[71 - (MATE_OVERLAP - 1)..].to_vec();
        assert_eq!(extend_by_mates(&rec, &[&short]), rec);
        assert_eq!(extend_by_mates(&rec, &[&gen(17, 150)]), rec);
    }

    /// One record per member, each its own molecule (a distinct name and tag), for the pileup
    /// tests: member `i` is `rec: i`.
    fn distinct_recs(n: usize) -> Vec<Rec> {
        (0..n)
            .map(|i| Rec {
                qname: format!("q{i}").into_bytes(),
                umi: format!("UMI{i:03}"),
                umi_from_name: false,
                seq: Vec::new(),
                gene: 0,
            })
            .collect()
    }

    #[test]
    fn pileup_votes_by_majority_while_two_reads_cover() {
        let mk = |o: &[u8], f: usize| Cand {
            rec: 0,
            gene: 0,
            novel: vec![],
            strad: vec![],
            wall: Wall {
                chrom: "chr1".into(),
                pos: 100,
                dir: 1,
            },
            oseq: o.to_vec(),
            fstart: f,
            gstart: 0,
        };
        let a = mk(b"GGGGACGTAA", 4);
        let mut b = mk(b"GGGGACGTC", 4);
        let mut c = mk(b"GGGGTCG", 4);
        (b.rec, c.rec) = (1, 2);
        let (_, n, seed, ctx) = pileup(&[&a, &b, &c], &distinct_recs(3), 3).unwrap();
        assert_eq!(n, 3);
        // Two reads cover the fifth base and split A against C: no majority, the seed stops
        // (C7-056; it used to take A, first in A, C, G, T order).
        assert_eq!(seed, b"ACGT".to_vec());
        assert_eq!(ctx.unwrap(), b"GG".to_vec());
    }

    /// Audit 8 G5-1: the tail pileup counts molecules, not reads. Two copies of one molecule (one
    /// tag, two read names) reach past the third member; the seed stops where only that one
    /// molecule covers, as the walk would. Before, its two reads were two votes and the seed ran
    /// on to their end.
    #[test]
    fn copies_of_one_molecule_do_not_extend_the_named_seed() {
        let mk = |o: &[u8], rec: usize| Cand {
            rec,
            gene: 0,
            novel: vec![],
            strad: vec![],
            wall: Wall {
                chrom: "chr1".into(),
                pos: 100,
                dir: 1,
            },
            oseq: o.to_vec(),
            fstart: 4,
            gstart: 0,
        };
        let mut recs = distinct_recs(3);
        recs[1].umi = recs[0].umi.clone();
        let (x1, x2, y) = (
            mk(b"GGGGACGTACGT", 0),
            mk(b"GGGGACGTACGT", 1),
            mk(b"GGGGACG", 2),
        );
        let (_, n, seed, _) = pileup(&[&x1, &x2, &y], &recs, 3).unwrap();
        assert_eq!(n, 3, "members at the wall are still counted as members");
        assert_eq!(seed, b"ACG".to_vec());
        // Untagged, a fragment is a molecule: its two reads (one name) are one vote.
        let mut recs = distinct_recs(3);
        for r in &mut recs {
            r.umi.clear();
        }
        recs[1].qname = recs[0].qname.clone();
        let (_, _, seed, _) = pileup(&[&x1, &x2, &y], &recs, 3).unwrap();
        assert_eq!(seed, b"ACG".to_vec());
        // The gene side likewise: one molecule's two reads vote no gene base.
        assert_eq!(gene_side(&[&x1, &x2], &recs), Vec::<u8>::new());
        assert_eq!(gene_side(&[&x1, &y], &recs), b"GGGG".to_vec());
    }

    /// Audit 8 G5-1: the modal wall is the one the most molecules hold. Three copies of one
    /// molecule at one wall do not outvote two molecules at another.
    #[test]
    fn the_named_modal_wall_is_chosen_by_molecules() {
        let mk = |pos: i64, rec: usize| Cand {
            rec,
            gene: 0,
            novel: vec![],
            strad: vec![],
            wall: Wall {
                chrom: "chr1".into(),
                pos,
                dir: 1,
            },
            oseq: b"GGGGACGTAC".to_vec(),
            fstart: 4,
            gstart: 0,
        };
        let mut recs = distinct_recs(5);
        recs[1].umi = recs[0].umi.clone();
        recs[2].umi = recs[0].umi.clone();
        let (a, b, c, d, e) = (mk(100, 0), mk(100, 1), mk(100, 2), mk(140, 3), mk(140, 4));
        let (wall, n, _, _) = pileup(&[&a, &b, &c, &d, &e], &recs, 3).unwrap();
        assert_eq!(wall.pos, 140);
        assert_eq!(n, 2);
    }

    /// Audit 7 C7-056: a 1-1 split is no majority. The seed and the gene-side consensus stop
    /// there, as the walk does, rather than take the base that comes first in A, C, G, T order.
    #[test]
    fn a_split_vote_stops_the_named_pileups() {
        let mk = |o: &[u8], f: usize| Cand {
            rec: 0,
            gene: 0,
            novel: vec![],
            strad: vec![],
            wall: Wall {
                chrom: "chr1".into(),
                pos: 100,
                dir: 1,
            },
            oseq: o.to_vec(),
            fstart: f,
            gstart: 0,
        };
        // Foreign side: A, C agree; then T against A.
        let a = mk(b"GGGGACTGG", 4);
        let mut b = mk(b"GGGGACAGG", 4);
        b.rec = 1;
        let (_, _, seed, _) = pileup(&[&a, &b], &distinct_recs(2), 3).unwrap();
        assert_eq!(seed, b"AC".to_vec());
        // Gene side, read back from the wall: C, G, T agree; then T against A.
        let a = mk(b"TTGCAAAA", 4);
        let mut b = mk(b"ATGCAAAA", 4);
        b.rec = 1;
        assert_eq!(gene_side(&[&a, &b], &distinct_recs(2)), b"TGC".to_vec());
    }

    /// Audit 7 C7-020: the wall interval is the contiguous run of optimal splits around the
    /// chosen one, not [first, last] of every optimal split. Per base (the read is all A): gene
    /// only, partner only, both x3, gene only, both, partner only. Splits after 1, 6 and 7
    /// bases tie; the chosen split (7) and its run {6, 7} make the interval, and split 1, cut off
    /// by worse splits between, does not widen it to 6 bases of "microhomology".
    #[test]
    fn the_named_wall_interval_is_the_contiguous_run_around_the_chosen_split() {
        let (a, c) = (Some(b'A'), Some(b'C'));
        let (go, po, both) = ((a, c), (c, a), (a, a));
        let cols = [go, po, both, both, both, go, both, po];
        let read = vec![b'A'; cols.len()];
        let gene: Vec<Option<u8>> = cols.iter().map(|x| x.0).collect();
        let partner: Vec<Option<u8>> = cols.iter().map(|x| x.1).collect();
        let sg = segment(&read, &gene, &partner);
        assert_eq!(sg.w, 6, "the chosen split, as before");
        assert_eq!(sg.w_lo, 5, "the run {{6, 7}}, not from split 1");
    }

    /// Audit 7 C7-053: `covered_len` counts the molecules that show the EMITTED base. Two
    /// molecules read A, the stage-1 tail's base; the emitted pileup says G, shown by one
    /// molecule's two records. G is shown by one molecule, so nothing is covered.
    #[test]
    fn covered_len_counts_molecules_showing_the_emitted_base() {
        let votes: Vec<(String, &[u8], usize)> = vec![
            ("m1".into(), b"A", 1),
            ("m2".into(), b"A", 1),
            ("m3".into(), b"G", 1),
            ("m3".into(), b"G", 1),
        ];
        assert_eq!(covered_len(b"G", &votes), 0);
        // Two molecules showing it cover it.
        let mut two = votes.clone();
        two.push(("m4".into(), b"G", 1));
        assert_eq!(covered_len(b"G", &two), 1);
    }

    /// Audit 7 C7-006: with no two members at one exact wall, the re-cut seed is taken on the
    /// side most members leave the gene by, at the wall whose re-cut keeps the most members
    /// (ties: the wall nearest the gene); never a lone member's wall on the other side, nor an
    /// outlier wall the others cannot be re-cut to. One member per side seeds nothing.
    #[test]
    fn a_recut_seed_takes_the_wall_that_keeps_the_most_members() {
        let mk = |pos: i64, dir: i8, fstart: usize| Cand {
            rec: 0,
            gene: 0,
            novel: vec![],
            strad: vec![],
            wall: Wall {
                chrom: "chr2".into(),
                pos,
                dir,
            },
            oseq: vec![b'A'; 146],
            fstart,
            gstart: 0,
        };
        let seed = |m: &[Cand]| {
            let m: Vec<Cand> = m
                .iter()
                .enumerate()
                .map(|(i, c)| Cand {
                    rec: i,
                    ..c.clone()
                })
                .collect();
            let refs: Vec<&Cand> = m.iter().collect();
            stage1_seed(&refs, &distinct_recs(m.len()), 23, MIN_BLOCK)
                .map(|(w, reach, _, _)| (w.pos, w.dir, reach))
        };
        // Three members leave rightwards at three walls, one leftwards.
        let mixed = [
            mk(1000, 1, 120),
            mk(990, -1, 110),
            mk(1001, 1, 121),
            mk(1002, 1, 122),
        ];
        assert_eq!(seed(&mixed), Some((1000, 1, 1002)));
        // Three leftward walls within 10 bases, one 180 bases on (the gene runs leftwards, so
        // the wall nearest the gene is the highest position).
        let outlier = [
            mk(4_102_363, -1, 122),
            mk(4_102_371, -1, 121),
            mk(4_102_373, -1, 131),
            mk(4_102_553, -1, 72),
        ];
        assert_eq!(seed(&outlier), Some((4_102_373, -1, 4_102_363)));
        // One member each side: no wall keeps two.
        assert_eq!(seed(&[mk(1000, 1, 120), mk(990, -1, 110)]), None);
    }

    /// Audit 8 G2-1: a tailless row counts its members at the ROW's wall, as a named row does:
    /// each re-cut there (`recut_at_named_wall`, over the span to the farthest member wall on its
    /// side). Two untagged molecules walled 10 bases apart whose own-wall extents coincide are two
    /// molecules at the row's wall, and both members count toward `n_at_wall`.
    #[test]
    fn a_tailless_row_counts_its_members_at_its_own_wall() {
        let mk = |pos: i64, rec: usize| Cand {
            rec,
            gene: 1,
            novel: vec![],
            strad: vec![],
            wall: Wall {
                chrom: "chr2".into(),
                pos,
                dir: 1,
            },
            oseq: vec![b'A'; 60],
            fstart: 50,
            gstart: 0,
        };
        let rec = |q: &str| Rec {
            qname: q.as_bytes().to_vec(),
            umi: String::new(),
            umi_from_name: false,
            seq: Vec::new(),
            gene: 1,
        };
        let recs = [rec("q1"), rec("q2")];
        let members = [mk(100, 0), mk(110, 1)];
        let refs: Vec<&Cand> = members.iter().collect();
        let row = no_seed_row(&refs, &recs, 23, MIN_BLOCK);
        assert_eq!(row.wall_pos0, 100);
        assert_eq!(
            (row.support, row.n_at_wall),
            (2, 2),
            "two molecules, both re-cut at the row's wall"
        );
    }

    /// A kept cluster that yields no seed is a row, never silence (audit 7 C7-006): verdict
    /// `no_seed`, the modal wall, its members and their independent molecules (no junction test
    /// was possible), no partner and no tail; the TSV writes its partner columns `NA`.
    #[test]
    fn a_cluster_without_a_seed_is_a_no_seed_row() {
        let mk = |pos: i64, dir: i8, fstart: usize, rec: usize| Cand {
            rec,
            gene: 1,
            novel: vec![],
            strad: vec![],
            wall: Wall {
                chrom: "chr2".into(),
                pos,
                dir,
            },
            oseq: vec![b'A'; 146],
            fstart,
            gstart: 0,
        };
        let rec = |q: &str, umi: &str| Rec {
            qname: q.as_bytes().to_vec(),
            umi: umi.into(),
            umi_from_name: false,
            seq: Vec::new(),
            gene: 1,
        };
        let recs = [rec("q1", "AAA"), rec("q2", "CCC")];
        let members = [mk(25_000, 1, 120, 0), mk(24_990, -1, 110, 1)];
        let refs: Vec<&Cand> = members.iter().collect();
        assert!(stage1_seed(&refs, &recs, 23, MIN_BLOCK).is_none());
        let row = no_seed_row(&refs, &recs, 23, MIN_BLOCK);
        assert_eq!(row.verdict, "no_seed");
        assert_eq!(
            (
                row.gene_idx,
                row.wall_chrom.as_str(),
                row.wall_pos0,
                row.wall_dir
            ),
            (1, "chr2", 25_000, 1)
        );
        assert!(row.partners.is_empty() && row.tail.is_empty());
        assert_eq!(
            (row.n_member_frags, row.support, row.n_carry_frags),
            (2, 2, 0)
        );
        assert_eq!(row.members, vec![b"q1".to_vec(), b"q2".to_vec()]);
        let dir = tempfile::TempDir::new().unwrap();
        let path = dir.path().join("named.tsv");
        let rep = NameReport {
            rows: vec![row],
            placed_local_or_own: 0,
            placed_not_panel: 0,
            short_tails: ShortTails::default(),
        };
        write_tsv(&rep, "S1", &tie_index(['+'; 5]), &path).unwrap();
        let tsv = std::fs::read_to_string(&path).unwrap();
        let line: Vec<&str> = tsv.lines().nth(1).unwrap().split('\t').collect();
        assert_eq!(&line[..4], ["S1", "GB", "NA", "no_seed"]);
    }

    /// C6-012: the member records that stand for a placed junction, and where each is re-cut.
    /// A junction whose one-sided modal wall drifted 50 bases into partner homology: every
    /// record whose own wall lies between the named wall interval and the modal wall is re-cut
    /// at the named wall by its own distance to it; a wall outside that stretch, on the other
    /// side or contig, or a re-cut leaving fewer than MIN_BLOCK bases, is not this junction's.
    #[test]
    fn members_in_the_wall_span_are_recut_at_the_named_wall() {
        let mk = |pos: i64, dir: i8, fstart: usize, len: usize| Cand {
            rec: 0,
            gene: 0,
            novel: vec![],
            strad: vec![],
            wall: Wall {
                chrom: "chr1".into(),
                pos,
                dir,
            },
            oseq: vec![b'A'; len],
            fstart,
            gstart: 0,
        };
        let at = |w: &Wall, c: Cand, span: (i64, i64)| recut_at_named_wall(&c, w, span, MIN_BLOCK);
        // The gene runs rightwards: modal wall 159; named interval 99..=109, the point at 109.
        let named = Wall {
            chrom: "chr1".into(),
            pos: 109,
            dir: 1,
        };
        let span = (99, 159);
        // At the modal wall: re-cut 50 bases earlier (F-022's re-cut, as before).
        let c = at(&named, mk(159, 1, 120, 150), span).unwrap();
        assert_eq!((c.fstart, &c.wall), (70, &named));
        // A read ending inside the homology, its own wall at 139: re-cut 30 bases earlier.
        let c = at(&named, mk(139, 1, 100, 108), span).unwrap();
        assert_eq!((c.fstart, &c.wall), (70, &named));
        // Inside the microhomology, short of the point: re-cut 8 bases later.
        assert_eq!(at(&named, mk(101, 1, 60, 150), span).unwrap().fstart, 68);
        // Both ends of the span are in it; one base beyond either end is not.
        assert!(at(&named, mk(99, 1, 60, 150), span).is_some());
        assert!(at(&named, mk(98, 1, 60, 150), span).is_none());
        assert!(at(&named, mk(160, 1, 121, 150), span).is_none());
        // The other side, or another contig.
        assert!(at(&named, mk(139, -1, 100, 150), span).is_none());
        let mut other = mk(139, 1, 100, 150);
        other.wall.chrom = "chr2".into();
        assert!(at(&named, other, span).is_none());
        // Re-cut 8 bases later, 2 bases would remain past the wall: no qualifying side.
        assert!(at(&named, mk(101, 1, 140, 150), span).is_none());

        // Mirrored: the gene runs leftwards, the modal wall drifted down to 41, the named
        // interval 91..=101 with the point (the gene-side end) at 91.
        let left = Wall {
            chrom: "chr1".into(),
            pos: 91,
            dir: -1,
        };
        let lspan = (41, 101);
        assert_eq!(at(&left, mk(41, -1, 120, 150), lspan).unwrap().fstart, 70);
        assert_eq!(at(&left, mk(61, -1, 100, 108), lspan).unwrap().fstart, 70);
        assert_eq!(at(&left, mk(101, -1, 60, 150), lspan).unwrap().fstart, 70);
        assert!(at(&left, mk(40, -1, 121, 150), lspan).is_none());
        assert!(at(&left, mk(102, -1, 60, 150), lspan).is_none());

        // A wall that did not move, with no interval (or an unplaced tail): the modal wall
        // alone, not re-cut.
        let point = Wall {
            chrom: "chr1".into(),
            pos: 159,
            dir: 1,
        };
        assert_eq!(
            at(&point, mk(159, 1, 120, 150), (159, 159)).unwrap().fstart,
            120
        );
        assert!(at(&point, mk(158, 1, 119, 150), (159, 159)).is_none());
    }
}
