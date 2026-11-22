//! Self-contained single-sample HTML fusion report (`--fusion-html-report`).
//!
//! Emits one self-contained HTML file (all data embedded, no external assets — like the
//! fastp / GeneFuse reports) from the call set, assembled junction contigs, and supporting
//! reads already in memory after a `kintsugi fusions` run. Panels, top to bottom: one card per
//! PASS call; the selected call's own evidence (a read-vs-contig pileup with a copyable detail
//! panel); sample QC; a collapsed review section (near-floor candidates, junction, breakend and
//! contig tables, the metric explorer); provenance and the exact invocation.
//!
//! This module owns the serialised `Report` contract (mirrored by the embedded
//! `fusion_report_template.html`), the pileup primitives that place each supporting read onto
//! its contig, and (`write_fusion_html_report`) the assembly of a `Report` from a finished
//! `kintsugi fusions` call set. It began as a port of a Python prototype that is not part of
//! this repository; comments below that say "as in the prototype" record behaviour kept from
//! it. The report's contents are specified in docs/OUTPUTS.md ("HTML report"). Emit-only:
//! nothing here reads back into which calls are filtered.

use std::collections::HashMap;

use anyhow::{Context, Result};
use serde::Serialize;

use crate::fusion_breakpoints::BreakpointStats;
use crate::fusion_index::FusionIndex;
use crate::fusions::{contig_role, fusion_pair_label, FusionRecord};

/// One supporting read of a fusion, carrying the metadata the pileup needs. Populated during
/// the second BAM pass in `fusions::detect_fusions` when `--fusion-html-report` is set. The
/// `*`/BAM-record fields feed the clicked-read "BAM alignment" panel (for cross-referencing in
/// a genome browser), independent of how the read is drawn against the contig.
pub struct ReadMeta {
    /// The bases as sequenced (`read_policy::as_sequenced`; upper-case A/C/G/T/N), whatever
    /// strand an aligner stored them on.
    pub seq: Vec<u8>,
    /// Read name (`QNAME`), used to group a read pair into one fragment row.
    pub name: String,
    /// `XV` PCR/consensus family size, or `None` when the tag is absent.
    pub xv: Option<i64>,
    /// `RX` raw UMI sequence, or `None` when absent.
    ///
    /// The RAW observation, not `MI`. `MI` is fgbio's molecule assignment, which is keyed on
    /// UMI **plus genome position** — and position is exactly what the aligner gets wrong for
    /// a chimeric read, so one physical molecule can be split across families (each with
    /// family size 1). `RX` survives that split and is what lets the molecule be reassembled
    /// in contig space.
    pub rx: Option<String>,
    /// 1 = first-in-template, 2 = last-in-template, 0 = unpaired.
    pub mate: u8,
    /// Alignment chromosome (`*` when unmapped) — SAM `RNAME`.
    pub chrom: String,
    /// 1-based alignment position (SAM `POS`).
    pub pos: i64,
    /// SAM `MAPQ`.
    pub mapq: u8,
    /// SAM `FLAG` (decoded in the report).
    pub flag: u16,
    /// SAM `CIGAR` string (`*` when unmapped) — the read's real alignment, not the contig fit.
    pub cigar: String,
    /// Mate chromosome (SAM `RNEXT`, `*` when unset) and 1-based mate position (`PNEXT`).
    pub mate_chrom: String,
    pub mate_pos: i64,
    /// SAM `TLEN` (observed template length / insert size).
    pub tlen: i64,
    /// `NM` edit-distance tag, when present.
    pub nm: Option<i64>,
    /// `SA` supplementary-alignment tag (the split-read record), when present.
    pub sa: Option<String>,
    /// The read's OWN per-k-mer layout against the pair — the value of the `FL` BAM tag,
    /// produced by the same `fusion_layout_track` call, so the report and the evidence BAM
    /// cannot disagree about it.
    ///
    /// This is a DIFFERENT MEASUREMENT from the gene track drawn under a placed mate. That one
    /// is the CONTIG's labels read off at the columns the read covers, and answers "where on
    /// the contig does this read sit". This answers "what does this read contain" — and the two
    /// diverge exactly where it matters: a read whose only gene-A k-mers are in its
    /// soft-clipped flank has no A anywhere in the contig-projected track, because the flank
    /// has no contig column, while `FL` shows the A that made the fragment a candidate.
    ///
    /// On the read as sequenced (`seq`'s frame; C6-042): the evidence BAM's `FL` is the same
    /// track in the stored frame, so on a reverse-strand record it is this reversed. The template
    /// re-indexes it for a mate the contig fit flipped — see `flTrack`.
    pub fl: String,
    /// Read-through clip inferred from this fragment's mate overlap; empty when none was
    /// inferable. `seq` stays WHOLE — the report shows the full read on demand — and every
    /// measurement slices through `clip.apply()`.
    pub clip: crate::fusion_insert::Clip,
}

// ─── Serialised output contract (shape mirrors fusion_report_template.html) ───────────────

#[derive(Serialize)]
pub struct Report {
    pub sample: String,
    pub meta: Meta,
    /// Every call row whose `filter` is PASS — the calls TSV/parquet's PASS rows, in their
    /// order, every call class, never capped. The page's first table.
    pub calls_of_record: Vec<RecordCall>,
    pub calls: Vec<Call>,
    /// Pair label → that pair's contigs (index 0 is the dominant one shown by default).
    /// BTreeMap, not HashMap: this serializes into the report JSON, and serialized map
    /// key order must be deterministic — byte-identical outputs are a shipped guarantee.
    pub align: std::collections::BTreeMap<String, Vec<Pileup>>,
    /// Junction-level calls: one per merged junction contig (isoforms kept separate), with the
    /// independent-spanning-molecule count and the pass gate. Empty when no junctions assembled.
    pub junctions: Vec<JunctionEntry>,
    /// One row per assembled CONTIG — the metric explorer's points.
    ///
    /// Kept separate from `calls` rather than replacing it: the all-calls table, the junction
    /// panel and the pileup selector are legitimately pair-keyed (`CALLBYPAIR`,
    /// `selectCall(c.pair)`), and repointing them at contigs would break the pileup wiring for
    /// no gain. The explorer is the one panel whose unit genuinely changed.
    pub contigs: Vec<ContigPoint>,
    /// `--breakends`: one row per written single-gene breakend. Empty when the pass did
    /// not run. These are a separate call class from `calls` (no gene pair, no contig),
    /// rendered in their own report section.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub breakends: Vec<BreakendEntry>,
    /// `--breakends`: one row per bridged fusion — two breakends chained across an
    /// inserted segment. Empty when none chained.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub bridges: Vec<BridgeEntry>,
    /// `--breakend-names`: one row per named-breakend call (a one-gene breakend whose partner
    /// was named from its genome-unique tail). A call class of its own, counted in the PASS
    /// tile beside the pair and bridged calls.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub named: Vec<NamedEntry>,
    /// The Sample QC section: what the QC JSON (`--fusion-qc-output`) carries, plus the scan's
    /// read counts. Shown plainly; the report draws no adequacy verdict from it.
    pub qc: ReportQc,
    /// What the genome-path plots share (`fusions::path_plot`): the gene models their tracks
    /// draw and the chromosome lengths. Display only.
    #[serde(
        default,
        skip_serializing_if = "crate::fusions::path_plot::GenomeModels::is_empty"
    )]
    pub genome: crate::fusions::path_plot::GenomeModels,
}

/// What the report's genome-path plots need beyond the anatomy: the `--gene-annotation` map
/// that names segments, the annotation file for the gene models, `--cytobands`, and
/// `--anatomy-pad` for the contigs the caller did not decompose. Display only.
pub(crate) struct PathInputs<'a> {
    pub gene_map: Option<&'a crate::fusions::anatomy::GeneMap>,
    pub gene_annotation: Option<&'a std::path::Path>,
    /// `--cytobands`: UCSC band rows for the chromosome tier.
    pub cytobands: Option<&'a std::path::Path>,
    /// `--mane-summary`: which transcript each gene's model and exon numbers use.
    pub mane_summary: Option<&'a std::path::Path>,
    pub anatomy_pad: usize,
    /// The library's median fragment length (`measure::LibraryFragments`), which the `A::B::A'`
    /// linking check weighs a zero against — the caller's value, so the display-only anatomies
    /// read as the caller's do.
    pub library_fragment: Option<usize>,
    /// `--reference-positions` and `--threads`: the inner pieces' genome-wide uniqueness check
    /// (the named-breakend certificate at margin 1).
    pub positions: Option<&'a crate::reference_positions::ReferencePositions>,
    pub threads: usize,
}

/// What the report's Sample QC section shows.
#[derive(Serialize, Default)]
pub struct ReportQc {
    /// Records read in the first BAM pass.
    pub reads_processed: u64,
    /// Of those, records whose k-mers assigned them to a panel gene.
    pub reads_assigned: u64,
    /// Distinct source fragments seen.
    pub source_fragments: u64,
    /// The QC JSON, exactly as `--fusion-qc-output` writes it (`fusion_noise::fusion_qc_value`):
    /// the chimeric-noise summary and fitted background model, the UMI source and the library's
    /// fragment length.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub noise: Option<serde_json::Value>,
}

/// The `align` key of a bridged fusion's two arm pileups: `BR<n> A::B`, arms in canonical order.
pub(crate) fn bridge_pileup_key(id: &str, gene_a: &str, gene_b: &str) -> String {
    format!("{id} {gene_a}::{gene_b}")
}

/// The `align` key of a named breakend's pileup: `NB<n> A::B`, the gene pair in sorted order.
pub(crate) fn named_pileup_key(id: &str, gene: &str, partner: &str) -> String {
    format!("{id} {}", sorted_pair_label(gene, partner))
}

/// How far below the support floor (`--min-contig-molecules`) a candidate may sit and still be
/// "near the floor": embedded with its read pileups, and listed in the review tables' default
/// view. One molecule: the candidates one more molecule would have made a call.
pub const NEAR_FLOOR_SLACK: usize = 1;

/// The smallest independent-molecule count that is "near the floor" (see [`NEAR_FLOOR_SLACK`]).
pub fn near_floor_min(support_floor: usize) -> usize {
    support_floor.saturating_sub(NEAR_FLOOR_SLACK)
}

/// THE pileup-embedding rule: whether a pair-path candidate's read pileups are embedded in the
/// report.
///
/// Pileups are most of a report's size, and most candidates are chimeric background no reviewer
/// opens. So a pair's pileups are embedded only when its call is PASS (whatever class carries
/// it), or when it is near the floor: its best junction contig's independent molecules
/// (`ContigEvidence::independent`, the number `--min-contig-molecules` judges) are at least
/// [`near_floor_min`]. A near-floor candidate must also have `min_fragments` supporting fragments
/// (`--report-pileup-min-fragments`). Every candidate keeps its table rows either way.
pub fn embeds_pileup(
    call_is_pass: bool,
    best_independent: Option<usize>,
    support_floor: usize,
    supporting_fragments: i32,
    min_fragments: u32,
) -> bool {
    call_is_pass
        || (best_independent.is_some_and(|n| n >= near_floor_min(support_floor))
            && supporting_fragments >= min_fragments as i32)
}

/// The evidence view a call of record opens on: (`align` key, contig ordinal within it).
///
/// Each class opens on its OWN evidence, never on another class's: a pair call on the contig of
/// its passing junction (not merely the pair's first contig); a bridged call on its bridge's arm
/// pileups; a named call on its named pileup. `None` when that evidence has no pileup in the
/// report, in which case the page shows the class's evidence panel without one.
pub fn pick_evidence(
    call_class: &str,
    pair: Option<(&str, usize)>,
    bridge_key: Option<&str>,
    named_key: Option<&str>,
) -> Option<(String, usize)> {
    match call_class {
        "pair" => pair.map(|(k, c)| (k.to_string(), c)),
        "bridged" => bridge_key.map(|k| (k.to_string(), 0)),
        "named_breakend" => named_key.map(|k| (k.to_string(), 0)),
        _ => None,
    }
}

/// One call of record: a call row whose `filter` is PASS, carrying the calls TSV's own values
/// (nothing here is re-derived by the report).
#[derive(Serialize)]
pub struct RecordCall {
    /// Sorted gene-name pair: the key of the pair views (`calls`, `align`, `contigs`).
    pub pair: String,
    pub gene_a: String,
    pub gene_b: String,
    pub partner_order: String,
    /// `GENE5::GENE3` where some route determined the order (`CallRow::five_three_label`).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub five_three: Option<String>,
    /// `5to3`, `named_5to3`, `reciprocal`, `named_breakend`, or `undetermined`.
    pub order_source: String,
    pub call_class: String,
    pub call_classes: Vec<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub pair_filter: Option<String>,
    pub filter_reason: String,
    /// Whose measurement `supporting_fragments` and `n_spanning_reads` are: `pair` (the
    /// pair path carries the call, so they are its evidence), `pair_path_rejected` (the call is
    /// carried by a bridged or named call, and these are the pair path's values for a pair it
    /// rejected, measured on a junction it judged not a call: NOT the call's evidence, which is
    /// the class's own molecules and margin), or the carrying class (`bridged`,
    /// `named_breakend`) on a row the pair path never saw, where they are that class's junction
    /// fragments.
    pub support_from: String,
    pub supporting_fragments: i32,
    /// `None` (null) on a row the pair path never saw (C7-048).
    pub n_spanning_reads: Option<i32>,
    pub n_coherent_fragments: i32,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub bridge_ids: Vec<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub bridge_molecules: Option<usize>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub bridge_span: Option<i64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub named_id: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub named_molecules: Option<usize>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub named_margin: Option<usize>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub named_thin_margin: Option<bool>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub named_orientation: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub orientation_conflict: Option<bool>,
    /// The call's named breakend IS one of the pair path's passing junctions (the calls TSV's
    /// same-junction rule, `CallRow::named_junction`): one DNA junction found by two routes, not
    /// two fusions (audit 6 C6-111). The named call stays a call of its own (its NB record, its
    /// molecules and its reads' NB tags are unchanged); the card says the two are one junction.
    /// Set only when that junction is one the card lists ([`named_junction_listed`]): the rule
    /// matches any junction whose own verdict passes, the card lists the representative and the
    /// junctions past the gate, and the card's line says the junction is "listed above".
    #[serde(skip_serializing_if = "is_false")]
    pub named_is_pair_junction: bool,
    /// That junction's VCF event (`J<n>`, `fusions::vcf::junction_events`), which the named
    /// call's VCF records name in `KS_NAME_JUNCTION`; `None` when the junction has no event.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub named_junction_event: Option<String>,
    /// The pair path's representative passing junction (see [`PassJunction`]): the first of
    /// `pair_junctions`; `None` when the pair path has no passing junction for this pair.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub pair_junction: Option<PassJunction>,
    /// Every junction of the pair the card lists (audit 6 C6-023): each one past the junction
    /// gate, the representative first, then strongest first; the representative alone when no
    /// junction clears the gate. Empty when the pair path has no passing junction.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub pair_junctions: Vec<PassJunction>,
    /// Both 5'->3' orders were observed (`partner_order` = `reciprocal`): the pair's PASS
    /// junctions name both genes as the 5' partner, or the pair path's order and a named call at a
    /// different junction do.
    #[serde(skip_serializing_if = "is_false")]
    pub reciprocal: bool,
    /// The evidence view this call opens on ([`pick_evidence`]): an `align` key and the contig
    /// ordinal within it. Absent when the call's evidence has no pileup in the report.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub evidence_key: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub evidence_contig: Option<usize>,
}

/// A pair call's passing junction, as the call card shows it: its representative contig, that
/// contig's independent molecules and spanning fragments, and its walls.
#[derive(Serialize, Clone)]
pub struct PassJunction {
    /// The junction's VCF event (`J<n>`), the numbering the VCF gives this junction's records
    /// (`fusions::vcf::junction_events`); `None` when the VCF would write no record for it
    /// (no decomposed anatomy, which needs `--reference`).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub event: Option<String>,
    /// The junction TSV's `isoform`.
    pub isoform: usize,
    /// The pair's representative junction: the first by rank (`fusions::assemble::rank_key`:
    /// junction gate, carrying the pair's order, molecules) of the passing junctions not oriented
    /// against the pair (`fusions::assemble::representative_junction`), the one the calls TSV's row
    /// stands for and the support floor's verdict is read on.
    #[serde(skip_serializing_if = "is_false")]
    pub representative: bool,
    /// Representative contig ordinal (matches a pileup's and the FASTA's `contig_idx`).
    pub contig_idx: usize,
    /// `ContigEvidence::independent()` on that contig: the number `--min-contig-molecules`
    /// judged.
    pub n_independent: usize,
    pub n_spanning: usize,
    /// The junction TSV's `breakpoint_a` / `breakpoint_b`: each gene's wall on the contig,
    /// 1-based, each with its gene, in THIS junction's own 5'->3' order (`JunctionFrame`), as its
    /// junction TSV row names them; not the call's order, which a reciprocal or `named_5to3` call
    /// can reverse.
    pub gene_a: String,
    pub chrom_a: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub bp_a: Option<i64>,
    pub gene_b: String,
    pub chrom_b: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub bp_b: Option<i64>,
    /// The junction TSV's `panel_unique_arm` when an arm is identified by panel-unique k-mers
    /// only (its gene is certain, its locus is not: the wall is the annotated copy's coordinate
    /// and the bases could be any copy); absent otherwise.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub panel_unique_arm: Option<String>,
    /// Whether this junction cleared the spanning gate (`junction_pass`). `false` on the
    /// representative of a PASS call none of whose junctions did (the gated diagnostic; the
    /// junction its VCF call record is, `FILTER=junction_span`), or on a representative below the
    /// gate listed before a gated junction positively oriented against the pair (one whose
    /// contig names the other 5' partner; a gated junction whose anatomy names no order, or both,
    /// is never against the pair and outranks it).
    pub junction_pass: bool,
}

impl RecordCall {
    fn from_row(row: &crate::fusions::CallRow) -> Self {
        let (five_three, order_source) = match row.five_three_label() {
            Some((l, src)) => (Some(l), src),
            None => (None, "undetermined"),
        };
        let named = row.named.as_ref();
        RecordCall {
            pair: sorted_pair_label(&row.gene_a, &row.gene_b),
            gene_a: row.gene_a.clone(),
            gene_b: row.gene_b.clone(),
            partner_order: row.partner_order.clone(),
            five_three,
            order_source: order_source.to_string(),
            call_class: row.call_class.as_str().to_string(),
            call_classes: row
                .call_classes
                .iter()
                .map(|c| c.as_str().to_string())
                .collect(),
            pair_filter: row.pair_filter.clone(),
            filter_reason: row.filter_reason.clone(),
            support_from: match (row.call_class, row.record) {
                (crate::fusions::CallClass::Pair, _) => "pair",
                (_, Some(_)) => "pair_path_rejected",
                (c, None) => c.as_str(),
            }
            .to_string(),
            supporting_fragments: row.supporting_fragments,
            n_spanning_reads: row.n_spanning_reads,
            n_coherent_fragments: row.n_coherent_fragments,
            bridge_ids: row.bridge_ids.clone(),
            bridge_molecules: row.bridge.as_ref().map(|b| b.n_molecules),
            bridge_span: row.bridge.as_ref().map(|b| b.span),
            named_id: named.map(|n| n.id.clone()),
            named_molecules: named.map(|n| n.n_molecules),
            named_margin: named.map(|n| n.margin),
            named_thin_margin: named.map(|n| n.thin_margin),
            named_orientation: row.named_orientation.clone(),
            orientation_conflict: row.orientation_conflict,
            named_is_pair_junction: named.is_some() && row.named_junction.is_some(),
            named_junction_event: None,
            pair_junction: None,
            pair_junctions: Vec::new(),
            reciprocal: false,
            evidence_key: None,
            evidence_contig: None,
        }
    }
}

/// Whether the pair junction a named call is (`CallRow::named_junction`, its junction index) is
/// one the call card lists (`listed`, the pair's listed junctions: the representative and every
/// junction past the gate). A junction whose own verdict passes but that the card does not list
/// is not "a pair junction listed above".
fn named_junction_listed(named_junction: Option<usize>, listed: Option<&Vec<usize>>) -> bool {
    named_junction.is_some_and(|ji| listed.is_some_and(|l| l.contains(&ji)))
}

/// The report's pair key: the two gene names in ascending order, `A::B`. A KEY, stable under
/// 5'->3' reordering, not an orientation claim; the page never shows it as a fusion label.
fn sorted_pair_label(a: &str, b: &str) -> String {
    if a <= b {
        format!("{a}::{b}")
    } else {
        format!("{b}::{a}")
    }
}

/// One named-breakend call, for the report's named-breakends table.
#[derive(Serialize)]
pub struct NamedEntry {
    pub id: String,
    /// The `align` key of this call's pileup ([`named_pileup_key`]), whether or not one was
    /// embedded.
    pub key: String,
    pub gene: String,
    pub partner: String,
    /// The fusion as reported: `5'::3'` when `partner_order` is `5to3`, else gene-index order.
    pub fusion: String,
    /// `5to3` or `index`, as in the calls TSV.
    pub partner_order: String,
    /// `5to3`, or why the order is undetermined (`antisense`, `strand_unknown`).
    pub orientation_reason: String,
    /// The genome-wide edit margin the tail holds: 2, or 3 meaning at least 3.
    pub margin: usize,
    /// Holds at margin 2 but not at 3: another locus is exactly two edits from the tail.
    pub thin_margin: bool,
    pub n_molecules: usize,
    pub tail_len: usize,
    /// Untemplated bases between the gene wall and the partner's first base.
    pub untemplated_len: usize,
    /// "chrom:pos(strand)" of the partner's first base.
    pub partner_locus: String,
    /// "chrom:pos" of the last gene base, and which side the foreign sequence continues on.
    pub wall: String,
    pub junction_side: String,
    /// The named tail: the foreign sequence past the gene wall that matched the partner.
    pub tail: String,
    /// Fragments carrying the named junction.
    pub n_fragments: usize,
    /// The cluster's member fragments (read names), at most [`MAX_NAMED_MEMBERS`] of them;
    /// `n_members` is the full count.
    pub members: Vec<String>,
    pub n_members: usize,
    /// The call's geometry, for the genome-path plot (display only; not serialised).
    #[serde(skip)]
    pub geo: Option<NamedGeo>,
}

/// A named breakend's geometry, for the genome-path plot.
#[derive(Debug, Clone)]
pub struct NamedGeo {
    pub gene_idx: u32,
    pub partner_idx: u32,
    /// The last gene base (1-based), and whether the foreign sequence follows it.
    pub wall: i64,
    /// The wall interval (1-based) when microhomology leaves the wall anywhere in it.
    pub wall_iv: Option<(i64, i64)>,
    pub foreign_right: bool,
    /// The tail's first base at the partner (1-based), its strand there, and its length.
    pub p_pos: i64,
    pub p_strand: char,
    pub tail_len: usize,
    /// `Some(true)`: the gene is 5'; `Some(false)`: the partner is; `None`: undetermined.
    pub gene_5p: Option<bool>,
}

/// Member read names a named call embeds for its evidence panel.
pub const MAX_NAMED_MEMBERS: usize = 400;

/// One written breakend, for the report's breakends table.
#[derive(Serialize)]
pub struct BreakendEntry {
    pub id: String,
    pub gene: String,
    pub gene_wall: Option<String>,
    pub junction_side: String,
    pub n_fragments: usize,
    pub n_molecules: usize,
    pub max_straddle: usize,
    pub foreign: Option<String>,
    pub foreign_extends: Option<String>,
    /// `kmer` (the cluster's own foreign consensus) or `partner-seq` (its straddle placed in
    /// the other arm's window).
    pub placement: String,
    pub verdict: String,
    pub bridge_id: Option<String>,
    pub straddle_seq: String,
}

/// One bridged fusion, for the report's bridges table and diagram.
#[derive(Serialize)]
pub struct BridgeEntry {
    pub id: String,
    pub gene_a: String,
    pub gene_b: String,
    /// Gene-side wall of each arm, "chrom:pos", for the diagram ends.
    pub wall_a: Option<String>,
    pub wall_b: Option<String>,
    pub bridge_chrom: String,
    pub bridge_start: i64,
    pub bridge_end: i64,
    pub span: i64,
    /// The weaker arm's molecule count — the claim's strength.
    pub n_molecules: usize,
    pub be_a: String,
    pub be_b: String,
    /// The two arms' geometry in canonical order, for the genome-path plot (display only;
    /// not serialised). `None` when an arm has no wall or no foreign placement.
    #[serde(skip)]
    pub arms: Option<[crate::fusions::path_plot::BridgeArm; 2]>,
    /// The two arms as their own reads place them, in canonical order (`gene_a`'s arm first):
    /// what the bridged call observed.
    pub observed_arms: Vec<BridgeObservedArm>,
    /// What the arms' reads establish and what the call infers from the reference between the
    /// two placements, as the report states them (`breakends::bridge_disclosure`).
    pub observed: String,
    pub inferred: String,
}

/// One arm of a bridged fusion, as its own reads place it.
#[derive(Serialize)]
pub struct BridgeObservedArm {
    /// `BE<n>`, the breakend this arm is.
    pub breakend: String,
    pub gene: String,
    /// Independent (UMI-deduplicated) molecules carrying this arm's junction.
    pub n_molecules: usize,
    /// Gene-side junction (the breakend's consensus wall), "chrom:pos".
    pub junction: Option<String>,
    /// The foreign tail's junction-adjacent base, "chrom:pos", and the side it runs to.
    pub tail: Option<String>,
    pub tail_extends: Option<String>,
    /// The route that placed the tail: `kmer` or `partner-seq`.
    pub placement: String,
}

/// One assembled contig, as a point in the metric explorer.
///
/// Every metric here is measured on THIS contig. The `Call` row's `contig_len` / `mm_*` fields
/// describe only the pair's representative contig, so a pair that assembled a clean junction
/// plus two ragged arms was previously one point carrying the best contig's numbers — the
/// arms were invisible, and a pair could look clean because its dominant piece was.
#[derive(Serialize)]
pub struct ContigPoint {
    /// Sorted gene-name pair — matches the `align` key, so clicking a point can open the
    /// pileup for the pair this contig belongs to.
    pub pair: String,
    pub gene_a: String,
    pub gene_b: String,
    /// Ordinal within the pair's assembly; matches the FASTA `contig=` field.
    pub contig_idx: usize,
    /// `junction` = one clean A->B transition (the only role that is a fusion claim);
    /// `A-arm`/`B-arm` = single-gene fragments; `both-nojxn` = both genes but interleaved
    /// (homology, not a cut); `off-target` = no panel-gene k-mers.
    pub role: String,
    pub len: i64,
    /// 0-based A->B junction offset; absent for a contig with no clean transition.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub junction: Option<i64>,
    /// Independent MOLECULES whose matched k-mer footprint crosses this contig's junction.
    ///
    /// The support metric the contig-level threshold gates on. Per contig, not per pair and
    /// not per merged junction call — a pair's dominant isoform cannot lend its support to a
    /// weaker contig beside it. `None` for a contig with no junction: there is nothing to
    /// span, which is not the same as "spanned by nobody".
    #[serde(skip_serializing_if = "Option::is_none")]
    pub n_span: Option<i64>,
    /// Molecules placing anywhere on this contig, junction or not — the denominator that
    /// makes `n_span` readable (few spanning of many placed is a different story from few of
    /// few).
    /// `n_span` after contig-space duplicate grouping (normalised UMI + footprint).
    ///
    /// Two copies of one physical molecule place at the same contig coordinates even when
    /// the aligner scattered them across the genome, so genome-space duplicate marking
    /// cannot see them. `None` for a contig with no junction.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub n_span_dedup: Option<i64>,
    /// Spanning molecules excluded from every count here under `--marker-support`: their bases
    /// contradict the contig at one of its private k-mers. Disclosed so a count thinned by the
    /// exclusion reads as "n molecules (+m foreign, excluded)" rather than silently disagreeing
    /// with the pileup's not-measured rows.
    pub n_span_foreign: i64,
    /// The fraction of spanning molecules that collapsed (`1 - dedup/span`).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub dup_ratio: Option<f64>,
    /// Spanning molecules with a clean A->B k-mer layout — the input
    /// `--min-coherent-fragments` gates on, shown next to the verdict it produced.
    pub n_coherent: i64,
    pub n_placed: i64,
    pub kmers_a: i64,
    pub kmers_b: i64,
    /// Longest run of CONSECUTIVE k-mers on each arm. `kmers_a`/`kmers_b` say how much of each
    /// gene is present; these say whether any of it is contiguous — the difference between an
    /// arm and a coincidence, since junction detection accepts one k-mer per side.
    pub run_a: i64,
    pub run_b: i64,
    /// Distinct footprints and distinct STARTS among the spanning molecules, positions only.
    /// `dup_ratio` asks how much support is duplicated and lets the UMI answer; these ask
    /// whether the support occupies more than one position at all, which the UMI cannot say.
    pub n_footprints: i64,
    pub n_starts: i64,
    /// Distinct normalised UMIs among the spanning molecules — the same question as
    /// `n_footprints`, asked of the tag instead of the position, so the two disagreeing is
    /// itself the finding. Absent when no molecule carried a UMI: unknown, not zero.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub n_umis: Option<i64>,
    /// Spanning molecules carrying no UMI — with `n_umis`, one half of `independent()`.
    pub n_no_umi: i64,
    /// Second-pass recruits credited to the floor — the other addend of `independent()`.
    pub n_recruited: i64,
    /// The longer sibling contig this one is an error copy of (`error_variant_parents`), and
    /// the mismatches between them; the report folds such contigs. Display only.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub error_variant_of: Option<usize>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub error_variant_mm: Option<usize>,
    /// Distinct genomic starts among those recruits (`ContigEvidence::n_recruit_starts`). It
    /// comes from the aligner's positions, so it is display only: it is in no calling output
    /// and no verdict reads it. Absent when no recruit was credited.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub n_recruit_starts: Option<i64>,
    /// `ContigEvidence::independent()`: the independent molecules `--min-contig-molecules`
    /// judges. Absent for a contig with no junction.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub n_independent: Option<i64>,
    /// Weakest k-mer coverage along the contig — where the assembly is thinnest.
    pub min_kmer_cov: i64,
    /// Distinct junctions this contig's PAIR produced. A filter input
    /// (`--max-contig-isoforms`) that was not visible anywhere in the report.
    pub n_isoforms: i64,
    /// Read-vs-contig agreement for THIS contig (see [`AlignStats`]).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub mm_rate: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub mm_conc: Option<f64>,
    pub mm_hot: i64,
    pub mm_reads: i64,
    /// THIS contig's own verdict from the caller (`--min-contig-molecules`): `PASS`, or
    /// `lowfrag` when too few molecules span its junction. The report displays the caller's
    /// decision rather than recomputing one, so the plot and the scored output cannot
    /// disagree about which contigs are calls.
    pub contig_filter: String,
}

/// One junction-level call for the report's junction table (mirrors `fusion_junctions::JunctionCall`
/// plus the pair context and the inherited PASS + spanning-gate verdict).
#[derive(Serialize)]
pub struct JunctionEntry {
    /// Sorted gene-name pair (matches the `align` key so a row can open the pileup).
    pub pair: String,
    /// The junction's genes in its own 5'->3' order, as its junction TSV row names them
    /// (`JunctionFrame`): the junction table's label and coordinate order, and the join keys the
    /// integration suite matches report junctions against the TSV on.
    pub gene_a: String,
    pub gene_b: String,
    pub isoform: usize,
    pub n_isoforms: usize,
    /// Representative contig ordinal (matches a pileup's `contig_idx`).
    pub contig_idx: usize,
    pub junction: usize,
    pub n_spanning: usize,
    pub n_contigs_merged: usize,
    pub supporting_fragments: i32,
    /// This junction's OWN verdict — `contig_verdict` on the representative contig. The
    /// call unit is the contig, so this is the verdict the table shows.
    ///
    /// `filter` below is the PAIR rollup, which is any-pass (`FilterSet::from_contigs`): a
    /// pair reads PASS as soon as one of its contigs does. Displaying that as a junction
    /// row's verdict marked every weak isoform of a strong pair PASS, while the pileup —
    /// reading the per-contig verdict — said `lowfrag` for the same contig. Same class of
    /// bug as the junction gate documented below, one column over.
    pub contig_filter: String,
    /// Pair-level rollup, kept for continuity with the calls table and the Parquet `filter`
    /// column. Not this junction's verdict — see `contig_filter`.
    pub filter: String,
    /// Composed filter IDs beyond the primary verdict (see `Call::filter_reasons`).
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub filter_reasons: Vec<String>,
    pub pass: bool,
    /// `ContigEvidence::independent()` on the representative contig: the molecules the support
    /// floor judged.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub n_independent: Option<usize>,
    /// The 5' gene this junction's own sequence names, when it names one (then `gene_a`).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub five_prime: Option<String>,
    /// The junction TSV's `contig_strand`: how the stored contig (whose offset `junction` is)
    /// reads against `gene_a`/`gene_b`.
    pub contig_strand: &'static str,
    /// Each gene's wall on the representative contig (1-based reference coordinates, the junction
    /// TSV's `breakpoint_a`/`breakpoint_b`); `None` when the contig's sequence does not place it.
    pub chrom_a: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub bp_a: Option<i64>,
    pub chrom_b: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub bp_b: Option<i64>,
}

#[derive(Serialize)]
pub struct Meta {
    pub n_calls: usize,
    /// Every PASS call of every class: the calls TSV/parquet's PASS rows, one per gene pair, and
    /// always `calls_of_record.len()` (counted from the same call rows, never re-derived). A
    /// fusion several classes found (say a pair call and a bridged call) is one call. So
    /// `n_pass <= n_pass_pair + n_pass_bridged + n_pass_named`.
    pub n_pass: usize,
    /// PASS calls whose pair-path verdict (`pair_filter`) is PASS.
    pub n_pass_pair: usize,
    /// PASS calls with a bridged fusion (`--breakends`).
    pub n_pass_bridged: usize,
    /// PASS calls with a named breakend (`--breakend-names`).
    pub n_pass_named: usize,
    /// DIAGNOSTIC, not a verdict: PASS pair-path candidates none of whose assembled junctions
    /// reaches `--min-junction-spanning-molecules` (every one has `junction_pass = false` in the junction
    /// TSV). They are PASS in the calls TSV and counted in `n_pass`: the caller's pair verdict
    /// does not apply the spanning floor.
    pub n_junction_gated: usize,
    /// Pair-path candidates whose pileups are embedded ([`embeds_pileup`]).
    pub n_pileups: usize,
    pub pileup_min_fragments: u32,
    /// `--min-contig-molecules`, the support floor, and the smallest count "near" it
    /// ([`near_floor_min`]): the review tables open on PASS + near-floor rows.
    pub support_floor: usize,
    pub near_floor_min: usize,
    /// The caller version that produced this report. A copied-out diagnostic outlives the
    /// report file, and thresholds have moved between releases — a metric pasted somewhere
    /// without its version cannot be interpreted later.
    pub caller_version: String,
    /// Whether a reference k-mer filter was supplied. The track's `C` symbol is ABSENT both
    /// when nothing is novel and when nothing was asked, and those read identically — so the
    /// legend says which, rather than letting a silent absence be taken for a measurement.
    pub ref_kmers: bool,
    /// The EXACT command line this process was invoked with, argv[0] included and arguments
    /// quoted where they need it. The report's numbers are a function of the invocation —
    /// thresholds, filters, inputs — and a report whose settings must be reconstructed from a
    /// pipeline's logs is a report that cannot be reproduced once those logs rotate. Captured
    /// from the process itself, not passed in, so it cannot drift from what actually ran.
    pub command: String,
    /// Whether `--marker-metrics` was on, i.e. whether the marker labels CHANGED any number.
    ///
    /// Distinct from `ref_kmers`, and the distinction is the point: labels are measured
    /// whenever a filter was supplied, so `foreign` fragments are identifiable either way, but
    /// they are only left out of a contig's metrics with this on. The pileup dims a fragment to
    /// mean "excluded" and says so in the tooltip and the legend, so without this it asserted
    /// an exclusion that never happened.
    pub marker_metrics: bool,
    /// Build, run, resource and parameter identity, shown at the top of the report.
    pub provenance: Provenance,
    /// Rendering caps, so the page can say when it draws less than there is: fragments embedded
    /// per contig pileup (`MAX_ALIGNED`) and contig pileups per pair.
    pub max_aligned_fragments: usize,
    pub max_report_contigs: usize,
    /// Contigs of at least k bases the report's pairs assembled, before the per-pair cap
    /// (`max_report_contigs`) drops non-junction ones from the pileups and the contig table:
    /// overall and per pair (`GENE1::GENE2`, names sorted), so the page can say "N of M"
    /// (audit 7 C7-074: the cap was undisclosed, and the page said every contig was listed).
    pub n_contigs_assembled: usize,
    pub pair_contigs_assembled: std::collections::BTreeMap<String, usize>,
}

/// The git commit this binary was built from (`build.rs`), or `unknown`.
pub(crate) const BUILD_COMMIT: &str = match option_env!("KINTSUGI_GIT_COMMIT") {
    Some(c) => c,
    None => "unknown",
};
/// Whether tracked files had uncommitted changes when the binary was built: `yes`, `no` or
/// `unknown` (`build.rs`).
pub(crate) const BUILD_DIRTY: &str = match option_env!("KINTSUGI_GIT_DIRTY") {
    Some(c) => c,
    None => "unknown",
};

/// What produced this report and from what: enough to tell a release build from a development
/// one, to find the resources it read, and to interpret every number under the parameters that
/// were in force, including defaults (which the recorded command line does not show).
#[derive(Serialize)]
pub struct Provenance {
    /// `CARGO_PKG_VERSION`. A development build past a release tag reports the same string,
    /// which is why `commit` and `dirty` sit beside it.
    pub version: String,
    pub commit: String,
    pub dirty: String,
    /// When the report was written, UTC, ISO 8601.
    pub run_utc: String,
    /// `clock`, or `SOURCE_DATE_EPOCH` when that variable fixed the time, which keeps a report
    /// byte-identical across runs where that is wanted.
    pub run_time_source: String,
    pub index_path: String,
    /// The tool version the fusion index's `meta` table records as having built it.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub index_built_by: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub index_bytes: Option<u64>,
    /// Every verdict-affecting parameter as resolved, and the named inputs: the same record the
    /// calls parquet's metadata and its `.provenance.json` sidecar carry.
    pub params: Vec<(String, String)>,
}

/// UTC civil time for seconds since the Unix epoch, as `YYYY-MM-DDTHH:MM:SSZ`.
fn utc_iso8601(secs: i64) -> String {
    let (days, rem) = (secs.div_euclid(86_400), secs.rem_euclid(86_400));
    // Days to a proleptic Gregorian date (the standard era-based conversion).
    let z = days + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z.rem_euclid(146_097);
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let m = if mp < 10 { mp + 3 } else { mp - 9 };
    let y = yoe + era * 400 + i64::from(m <= 2);
    format!(
        "{y:04}-{m:02}-{d:02}T{:02}:{:02}:{:02}Z",
        rem / 3600,
        rem % 3600 / 60,
        rem % 60
    )
}

/// The report's run time and where it came from: `SOURCE_DATE_EPOCH` when set to an integer
/// (reproducible output), else the system clock.
fn report_run_time() -> (String, &'static str) {
    if let Some(s) = std::env::var("SOURCE_DATE_EPOCH")
        .ok()
        .and_then(|v| v.trim().parse::<i64>().ok())
    {
        return (utc_iso8601(s), "SOURCE_DATE_EPOCH");
    }
    let now = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|d| d.as_secs() as i64)
        .unwrap_or(0);
    (utc_iso8601(now), "clock")
}

/// Escape text for an HTML text or attribute context.
fn html_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for c in s.chars() {
        match c {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            '\'' => out.push_str("&#39;"),
            c => out.push(c),
        }
    }
    out
}

/// One candidate call's per-metric row. Every field here is READ by the template
/// (`c.reads`, `c.n_spanning`, …); `None`/omitted fields render as "–".
///
/// Pair-level noise metrics do NOT belong here. `expected_background` / `enrichment` /
/// `n_unique_anchored` are real signals and stay in the TSV, but the template deliberately
/// shows no pair-level metric in the contig views (see its `METRICS` comment), so carrying
/// them in the embedded JSON only grew every report by a field nothing rendered.
#[derive(Serialize)]
pub struct Call {
    pub pair: String,
    /// In the call row's order (the calls TSV's), which `partner_order` qualifies.
    pub gene_a: String,
    pub gene_b: String,
    /// The call row's `partner_order`: `5to3`, `named_5to3`, `reciprocal` or `index`.
    pub partner_order: String,
    /// The CALL's verdict (the calls TSV `filter`): PASS when any class passes. `filter` below
    /// stays the pair path's own verdict, so a pair called through a bridged or named route can
    /// say both ("PASS via bridged; pair path nocontig").
    pub call_filter: String,
    /// The class that carries the call, and every class that found the pair (comma-joined).
    pub call_class: String,
    pub call_classes: String,
    pub filter: String,
    /// Composed filter IDs beyond the primary verdict (`FilterSet::secondary_filters`). Empty on
    /// every call the pair rollup writes, which carries one ID; the pair-level stages that
    /// composed several (chimera sub-reasons, chimera_hub, samelocus) were removed.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub filter_reasons: Vec<String>,
    /// The calls TSV's `filter_reason`: the dominant junction's own verdict behind a `lowfrag`
    /// rollup (`samestart`, `shortarm`, ...), which `filter` (any-pass over junctions) hides.
    pub filter_reason: String,
    pub supporting_fragments: i32,
    pub n_spanning: i32,
    pub n_coherent: i32,
    pub contig_len: i64,
    /// Read-vs-contig agreement on this call's representative contig (see [`AlignStats`]).
    /// Flattened onto the call row so the metric explorer and all-calls table can read them.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub mm_rate: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub mm_conc: Option<f64>,
    pub mm_hot: i64,
    /// Reads placed on the representative contig — the floor to read `mm_rate` against.
    pub mm_reads: i64,
    /// Per-arm breakpoint, keyed by gene NAME (so the template's `c.bp[c.gene_a]` lookup is
    /// robust to 5'→3' partner reordering). BTreeMap for deterministic serialized order —
    /// this was the one map that leaked HashMap order into the report bytes. The pair's
    /// representative junction's: the first of `bp_junctions`.
    pub bp: std::collections::BTreeMap<String, Bp>,
    /// The modal breakpoints of every junction the breakpoints TSV lists for this pair, one entry
    /// per row, in its order (audit 6 C6-023). Empty without breakpoint estimates.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub bp_junctions: Vec<JunctionBp>,
}

/// One breakpoints TSV row's modal breakpoints, for the report: which junction it was read from
/// and each gene's modal breakpoint.
#[derive(Serialize)]
pub struct JunctionBp {
    #[serde(skip_serializing_if = "Option::is_none")]
    pub isoform: Option<usize>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub contig_idx: Option<usize>,
    /// The junction's VCF event (`J<n>`), where it has one.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub event: Option<String>,
    pub bp: std::collections::BTreeMap<String, Bp>,
}

#[derive(Serialize, Clone)]
pub struct Bp {
    pub chrom: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub brk: Option<i64>,
    /// Estimates behind `brk`. Kept where the spread and concentration were dropped: a
    /// breakpoint read without its support count is the trap those two were, one level up.
    pub n: usize,
}

/// Read-vs-contig agreement for one contig — how well the supporting reads match the consensus
/// they themselves assembled.
///
/// The contig is built *from* these reads (`fusion_assembly::assemble_fusion`), so in a true
/// fusion they are copies of one molecule species and should match it at roughly the sequencing
/// error rate. Elevated disagreement means the read set is heterogeneous — reads assigned to this
/// pair are not all from one locus, which is the paralog/homology and retrogene/segdup false
/// positive signature.
///
/// `rate` and `conc` answer different questions and are both needed:
/// - `rate` is *how much* disagreement there is, normalised by aligned bases (so unlike
///   `contig_len` or `n_spanning` it does not scale with library depth).
/// - `conc` is *how columnar* it is. Sequencing error is spread roughly uniformly along the
///   contig; paralog divergence sits at fixed positions. A high `conc` says the mismatches stack
///   in a few columns — two loci collapsed into one contig — while a low `conc` says they are
///   scattered singletons, i.e. error. This is the same "how clumped, not how much" move as
///   the removed `--min-breakpoint-concentration` filter, on a different axis.
///
/// **Degeneracy at low support:** with one placed read the contig *is* that read, so `rate` is 0
/// by construction, and it stays near 0 for 2–3 reads. This is the same trap as a zero breakpoint
/// std over a one-molecule stack. Always read `n_reads` alongside `rate`; never threshold on
/// `rate` without a floor on `n_reads`.
#[derive(Serialize, Clone, Debug, Default)]
pub struct AlignStats {
    /// Reads that anchored on this contig (k-mer placement succeeded).
    pub n_reads: usize,
    /// Contig columns covered by a placed read base that could be CALLED — deletions,
    /// off-contig overhang and no-calls (see `n_ambig`) excluded.
    pub n_bases: usize,
    /// Placed read bases disagreeing with the contig at their aligned column.
    pub n_mismatch: usize,
    /// Placed read bases that could not be compared: an `N` (or any other non-ACGT code) in the
    /// read or in the contig at that column.
    ///
    /// A no-call is evidence of neither agreement nor disagreement, so it is excluded from
    /// `n_bases` and `n_mismatch` rather than counted as a mismatch — it is reported here so the
    /// exclusion is visible instead of silent. Counting it as a mismatch inflated `rate` (a
    /// problem at a ceiling as tight as `--max-contig-mm-rate 0.005`) and, worse, let a column
    /// that is merely unsequenced register as a `hot` minor-allele column, which is the exact
    /// signal `conc` uses to mean "a second locus collapsed in".
    pub n_ambig: usize,
    /// `n_mismatch / n_bases` — mismatches per CALLED base; `None` when no read base landed on
    /// the contig.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub rate: Option<f64>,
    /// Fraction of placed reads whose own mismatch rate is at most [`CLEAN_READ_RATE`]; `None`
    /// when no read placed. More robust than `rate` to a single bad read in an otherwise good pile.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub frac_clean: Option<f64>,
    /// Contig columns carrying a real minor allele: at least [`MIN_COL_DEPTH`] placed bases, at
    /// least [`MIN_COL_ALT`] of them disagreeing, and a disagreeing fraction of at least
    /// [`HOT_COL_FRAC`].
    pub n_hot_cols: usize,
    /// Fraction of all mismatches falling in a hot column; `None` when there are no mismatches.
    /// High ⇒ columnar (collapsed loci); low ⇒ scattered (sequencing error).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub conc: Option<f64>,
}

/// Per-read mismatch rate at or below which a read counts toward `frac_clean`. Comfortably above
/// an Illumina Q30 substitution rate and below the divergence of a paralog pair.
pub const CLEAN_READ_RATE: f64 = 0.02;
/// Placed bases a column needs before its minor-allele fraction is trusted.
pub const MIN_COL_DEPTH: u32 = 3;
/// Disagreeing reads a column needs to count as a minor allele rather than an error.
///
/// The fraction bar alone is not enough at the depths that matter here: at four placed reads a
/// *single* erroneous base is already 25%, so every scattered error would register as a collapsed
/// locus. A second locus contributes its bases to every read drawn from it, so requiring two
/// independent disagreeing reads costs nothing real and removes the singleton failure mode.
pub const MIN_COL_ALT: u32 = 2;
/// Minor-allele fraction at which a column counts as "hot" (a real second allele, not error).
pub const HOT_COL_FRAC: f64 = 0.25;

#[derive(Serialize)]
pub struct Pileup {
    pub pair: String,
    /// Gene names in contig orientation (gene A's k-mers lead), for the A/B track labels.
    pub ga: String,
    pub gb: String,
    /// Ordinal of this contig within the pair's assembly (matches the FASTA `contig=` header).
    pub contig_idx: usize,
    /// `junction` / `A-arm` / `B-arm` / `both-nojxn` / `off-target` — labels this contig in the
    /// pileup's contig selector (a pair can assemble several).
    pub role: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub junction: Option<usize>,
    pub seq: String,
    /// Per-k-mer gene label: `A`/`B` (→ ga/gb), lower-case = genome multi-copy, `x` = a third
    /// (co-captured) gene, `.` = not a panel k-mer (untiled / novel).
    pub genetrack: String,
    /// Gene A lies RIGHT of the junction (a breakend or named contig assembled on the strand
    /// that puts the foreign side first); the page then draws arm A on the right.
    #[serde(skip_serializing_if = "is_false")]
    pub a_right: bool,
    pub n_frag: usize,
    pub n_frag_aligned: usize,
    pub n_offtgt_total: usize,
    /// Read-vs-contig agreement for THIS contig. Scored over the **assembly** read set (the same
    /// records `assemble_fusion` consumed), not the primary reads drawn as fragments below and
    /// not capped at `MAX_ALIGNED` — so the number does not move with the rendering cap, and it
    /// means the same thing here as in the `contig_mm_*` TSV columns.
    pub mm: AlignStats,
    /// How many DRAWN fragments `mm` did not cover — counted before the `MAX_ALIGNED` cut, so
    /// it does not shrink when the rendering cap does. Zero also when the caller measured
    /// nothing for this contig, since then nothing is claimed either way.
    pub n_unmeasured: usize,
    /// Fragments with a mate marked `fits_better`, counted before the `MAX_ALIGNED` cut.
    /// A display count: nothing is measured or judged on it.
    pub n_fits_better: usize,
    /// Gene-label disagreement for this contig, over the same reads as `mm`. Default (all zero,
    /// `rate` absent) when the caller measured nothing.
    pub flip: FlipStats,
    /// Marker counts for this contig, for the contig label line. `None` without a filter.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub marks: Option<MarkerCounts>,
    pub frags: Vec<Fragment>,
    pub offtgt: Vec<OffTgt>,
    /// `--reference` contig anatomy for this contig, when it carries a PASSING junction:
    /// how the contig decomposes against the two genes' reference windows. Absent without
    /// a reference, for non-PASS contigs, and when decomposition found nothing usable.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub anatomy: Option<AnatomyJson>,
    /// The "contig against a simple join" dot plot's data (`fusions::join_plot`), on junction
    /// contigs only: the two genes' reference windows cut at this contig's walls, or why there
    /// is no plot. Display only.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub join: Option<crate::fusions::join_plot::JoinPlot>,
    /// A breakend arm's pileup: independent molecules among its member reads crossing its
    /// gene->foreign boundary (`path_plot::edge_molecules`, the pair contigs' edge rule), for the
    /// bridged call's junction windows. Display only.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub edge_molecules: Option<usize>,
    /// The "genome path" plot's data (`fusions::path_plot`): this contig's anatomy segments laid
    /// out on genomic tracks, or why there is none. Display only.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub path: Option<crate::fusions::path_plot::PathPlot>,
    /// As `ContigPoint::error_variant_of` / `error_variant_mm`. Display only.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub error_variant_of: Option<usize>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub error_variant_mm: Option<usize>,
    /// A junction contig's junction from its two walls (`ContigGeometry`), for the pileup's
    /// junction mark: `[from, to)` the contig bases between the walls (empty at a clean join,
    /// where the mark is a line at `from`), and `kind`: `shared` (both genes spell them),
    /// `neither` (inserted bases or a variant at the junction) or `exact`. Absent when either
    /// wall is not read; the page then falls back to `junction` (the k-mer label boundary).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub jx_span: Option<JxSpan>,
}

/// See [`Pileup::jx_span`].
#[derive(Serialize, Clone, Copy, Debug, PartialEq, Eq)]
pub struct JxSpan {
    pub from: usize,
    pub to: usize,
    pub kind: &'static str,
}

impl JxSpan {
    /// From a contig's `junction_interval` and `junction_overlap`.
    pub(crate) fn of(interval: Option<(usize, usize)>, overlap: Option<i64>) -> Option<Self> {
        let (lo, hi) = interval?;
        let o = overlap?;
        Some(JxSpan {
            from: lo + 1,
            to: hi,
            kind: if o > 0 {
                "shared"
            } else if o < 0 {
                "neither"
            } else {
                "exact"
            },
        })
    }
}

/// One reference-matched segment of a contig, in display coordinates (r0/r1 1-based
/// inclusive, matching every breakpoint column in the report).
#[derive(Serialize)]
pub struct AnatomySeg {
    pub q0: usize,
    pub q1: usize,
    pub chrom: String,
    pub r0: i64,
    pub r1: i64,
    pub fwd: bool,
    pub gene: String,
    /// Containing gene from `--gene-annotation` when it differs from `gene` (an
    /// off-transcript breakend's real address). Display name = host || gene.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub host: Option<String>,
    /// Distance from the segment to the gene's transcript bounds, kb; 0 = inside.
    pub dist_kb: i64,
    /// Small indels the segment was merged across: `[contig_pos, contig_gap, ref_gap]`.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub indels: Vec<(usize, i64, i64)>,
}

#[derive(Serialize)]
pub struct AnatomyJson {
    /// `simple` / `complex` / `reciprocal` / `undetermined` / `undecomposed`.
    pub verdict: String,
    /// The derivative as a gene chain in transcriptional sense order, e.g.
    /// `GENEA::GENEC(28bp)::GENEB`; on a `reciprocal` contig its two junctions' own chains,
    /// `GENEA::GENEB | GENEB::GENEA`. Absent below two segments.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub chain: Option<String>,
    pub segments: Vec<AnatomySeg>,
    /// Query ranges matched by neither gene window (insertions / unmatched ends).
    pub unplaced: Vec<(usize, usize)>,
    pub reasons: Vec<String>,
}

impl AnatomyJson {
    pub(crate) fn from_anatomy(a: &crate::fusions::anatomy::Anatomy) -> Self {
        AnatomyJson {
            verdict: a.verdict().to_string(),
            chain: a.chain(),
            segments: a
                .segments
                .iter()
                .map(|s| AnatomySeg {
                    q0: s.q_start,
                    q1: s.q_end,
                    chrom: s.chrom.clone(),
                    r0: s.r_start + 1,
                    r1: s.r_end,
                    fwd: s.forward,
                    gene: s.gene.clone(),
                    host: s.host.clone(),
                    dist_kb: s.dist_to_tx / 1000,
                    indels: s.indels.iter().map(|d| (d.q, d.q_gap, d.r_gap)).collect(),
                })
                .collect(),
            unplaced: a.unplaced.clone(),
            reasons: a.complexity.clone(),
        }
    }
}

/// What this contig's private k-mers found, for the contig label line.
#[derive(Serialize)]
pub struct MarkerCounts {
    /// Novel k-mers a clipped read of this contig actually carries.
    pub n_marker: usize,
    pub member: usize,
    pub foreign: usize,
    pub unknown: usize,
}

#[derive(Serialize)]
pub struct Fragment {
    pub name: String,
    pub mates: Vec<Mate>,
    pub start: i64,
    pub end: i64,
    pub spans: bool,
    /// "A", "B", or "AB" — which arm(s) this fragment's mates touch.
    pub arms: String,
    /// How many of this fragment's records did not place on the contig. Equal to
    /// `unplaced.len()` by construction — kept as a field because readers used it before the
    /// reads themselves were carried.
    pub n_unaln: usize,
    /// Those records, with their sequence and SAM fields.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub unplaced: Vec<UnplacedMate>,
    /// Raw `RX` UMI, as observed. NOT normalised — the copy-out is for diagnosis, and the
    /// whole point is being able to see that two fragments carry the same duplex UMI with
    /// its halves swapped. Normalising here would hide exactly what needs looking at.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub umi: Option<String>,
    /// `XV` consensus family size. `1` means the grouper saw this as its own molecule —
    /// which is what duplicates that escaped position-based grouping look like.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub xv: Option<i64>,
    /// Recruited by `--second-pass`: a junction-crossing fragment pass 1 never admitted
    /// (C-k-mer qualifying rule). Drawn tinted, excluded from mm/agreement metrics.
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub recruited: bool,
    /// Recruit composition (`A+C`/`B+C`/`A+B+C`/`C-only`), present on recruited rows.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub xc: Option<String>,
    /// What this contig's private k-mers say about the fragment: `"member"`, `"foreign"`, or
    /// absent for `Unknown` / no filter.
    ///
    /// Only `foreign` is dimmed in the pileup, and only `foreign` is excluded by
    /// `--marker-metrics` — dimmed and not-counted are deliberately the same set. `Unknown` is
    /// NOT dimmed: those fragments carry no marker because they never covered one, which
    /// includes a marker falling in the unsequenced gap between two mates. Dimming them would
    /// grey out most of a long contig and say nothing.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub marker: Option<&'static str>,
    /// True when this fragment placed on the contig and was drawn, but is NOT one of the
    /// fragments `Pileup::mm` was measured over.
    ///
    /// The pileup's rows and the caller's measured set were never the same set: a fragment
    /// that fits this contig but lost the best-fit competition to a sibling still fits, and
    /// still gets a row. Leaving that unmarked put twenty rows under a header reading
    /// `over 4 read(s)`, and made every per-read number on this contig uncheckable against
    /// what a reader sees. Absent when the caller measured nothing for the contig.
    #[serde(skip_serializing_if = "is_false")]
    pub unmeasured: bool,
    /// For an `unmeasured` fragment: the caller ordinal of the contig whose measured set DOES
    /// hold it — the contig that won it under best-fit assignment. `None` on a measured
    /// fragment, and `None` on an unmeasured one that no contig's set holds (marker-excluded
    /// under `--marker-metrics`, or the winner assembled nothing).
    ///
    /// Emitted by the caller, not derived in the renderer: the renderer could search its own
    /// sibling pileups, but those are a SUBSET of the caller's contigs capped at `MAX_ALIGNED`
    /// fragments each, so the search would come up empty exactly when the answer is
    /// interesting.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub won_by: Option<usize>,
    /// The contig columns where this fragment's own k-mers name a different gene than the contig
    /// does — see [`contig_flip_stats`]. Absent when there are none, and absent on an
    /// `unmeasured` fragment, which was never measured for this either.
    ///
    /// The positions, not a count, so the pileup marks exactly the columns the caller counted.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub flip_cols: Option<Vec<usize>>,
    /// The first sibling contig any of this fragment's drawn mates fits better (`Mate::fits_better`).
    /// The row is outlined; the counts above it are not changed.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub fits_better: Option<usize>,
}

/// `skip_serializing_if` predicate — `bool::not` takes `self` by value and will not do.
fn is_false(b: &bool) -> bool {
    !*b
}

/// A mate that reached the evidence set but did not place on this contig.
///
/// It has no contig coordinates, so it cannot be drawn in the pileup and has no alignment to
/// bold — but it is half of a real molecule, and omitting it made the detail panel show a
/// single read where a pair was clicked. `report_reads` admits records by QNAME rather than by
/// locus, so this read was always in memory; `align_mate` returned `None` and it was dropped.
#[derive(Serialize)]
pub struct UnplacedMate {
    pub mate: u8,
    /// The read as sequenced (`ReadMeta::seq`, C6-042; not oriented — there is no placement to
    /// orient against).
    pub seq: String,
    /// Per-base gene track derived from THIS READ's own k-mers, not projected from the contig.
    ///
    /// A placed mate's track is the contig's labels at the columns it covers, which answers
    /// "where on the contig does this read sit". That question is meaningless here — the read
    /// is not on the contig — so this answers the one that matters instead: what does the read
    /// itself contain. For the mate of a fusion-supporting fragment that is the interesting
    /// half, because it says whether the molecule's other end came from gene A, gene B, a third
    /// captured gene, or somewhere off panel entirely.
    ///
    /// One char per BASE, matching `mateTrack`'s convention: base `i` is labelled by the k-mer
    /// starting at `i`, and the trailing `k - 1` bases start no k-mer and are `.`.
    pub track: String,
    /// The `FL` tag: the same read's layout in the FL alphabet (`A`/`B`/`a`/`b`/`N`/`.`), which
    /// is what the evidence BAM carries. Shown beside `track` because the two answer the same
    /// question in different alphabets — `track` adds `X` for a third gene and `C` for novel,
    /// `fl` adds SNP-rescue case — and a reader cross-referencing samtools wants the tag.
    #[serde(skip_serializing_if = "String::is_empty")]
    pub fl: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub fam: Option<i64>,
    pub bam: BamAln,
}

#[derive(Serialize)]
pub struct Mate {
    pub start: i64,
    /// One char per contig column [start, start+len): read base for a match/mismatch, `-` for
    /// a deletion (contig base with no read base).
    pub aln: String,
    /// Inserted bases with no contig column: `[contig_col, bases]` pairs.
    pub ins: Vec<(i64, String)>,
    /// Soft-clipped flanks: read bases the contig does not account for. Shown unbolded around
    /// the aligned core, because on a fusion contig the clipped tail is frequently the other
    /// gene and on a chimera it is wherever the read actually came from.
    #[serde(skip_serializing_if = "String::is_empty")]
    pub clip_lead: String,
    #[serde(skip_serializing_if = "String::is_empty")]
    pub clip_trail: String,
    pub orient: char,
    pub mate: u8,
    pub arm: char,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub fam: Option<i64>,
    /// The read's genomic BAM alignment record (for the clicked-read detail panel / IGV cross-ref).
    pub bam: BamAln,
    /// Adapter read-through removed BEFORE fitting: bases the instrument read past the end of
    /// the insert, which are not sample DNA. Absent when the fragment was long enough, or when
    /// its length could not be inferred.
    ///
    /// Kept off the pileup deliberately — drawing adapter against contig columns is exactly the
    /// misreading that inflates the mismatch rate — but carried here so the full read is one
    /// click away and the clip point is visible rather than silent.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub readthrough: Option<ReadThrough>,
    /// The `FL` track: this read's own k-mer layout, on the read as sequenced (C6-042). See
    /// `ReadMeta::fl` for its frame and for why it is not the same thing as the gene track drawn
    /// beneath the read.
    #[serde(skip_serializing_if = "String::is_empty")]
    pub fl: String,
    /// The caller ordinal of a sibling contig this mate fits better, when its mismatches here
    /// are implausible at this contig's own measured rate ([`PairContigs::fits_better_elsewhere`]).
    /// Drawn dimmed: by its sequence it is not this contig's read. Display only.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub fits_better: Option<usize>,
}

/// The adapter tail trimmed off one read, and the fragment length that determined it.
#[derive(Serialize)]
pub struct ReadThrough {
    /// Inferred fragment length, in bases.
    pub insert: usize,
    /// Removed bases in stored `SEQ` orientation. A reverse-strand record holds the read's 3'
    /// end at the START of `SEQ`, so its read-through lands in `lead`.
    #[serde(skip_serializing_if = "String::is_empty")]
    pub lead: String,
    #[serde(skip_serializing_if = "String::is_empty")]
    pub trail: String,
}

/// A read's SAM alignment record fields, shown verbatim in the pinned detail panel.
#[derive(Serialize)]
pub struct BamAln {
    pub chrom: String,
    pub pos: i64,
    pub mapq: u8,
    pub cigar: String,
    pub flag: u16,
    pub mate_chrom: String,
    pub mate_pos: i64,
    pub tlen: i64,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub nm: Option<i64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub sa: Option<String>,
}

#[derive(Serialize)]
pub struct OffTgt {
    pub name: String,
    pub chrom: String,
    pub pos: i64,
    pub nmate: usize,
}

/// Cap on reads drawn per pileup and off-target reads listed (mirrors the prototype).
pub const MAX_ALIGNED: usize = 120;

/// Junction-spanning fragments always drawn when a pileup is capped (up to this many).
const DRAWN_SPANNING: usize = MAX_ALIGNED / 4;

/// Reverse-complement a drawn stretch of bases, case kept, any other character (`-`, `N`)
/// kept as it is.
fn rc_text(s: &str) -> String {
    s.chars()
        .rev()
        .map(|c| match c {
            'A' => 'T',
            'C' => 'G',
            'G' => 'C',
            'T' => 'A',
            'a' => 't',
            'c' => 'g',
            'g' => 'c',
            't' => 'a',
            o => o,
        })
        .collect()
}

/// A junction contig's pileup in the frame the contig is WRITTEN in (audit 7 C7-062,
/// `fusions::frame`): the contigs FASTA's sequence, so the report draws the same contig the
/// FASTA, the junction TSV and the molecules TSV index. Applied once the pileup is complete, after
/// every measurement on the stored contig (the join and path plots' `flip` and the sequence move
/// together, as `check_inner_uniqueness` reads both). `labels` are the stored contig's per-k-mer
/// gene labels (for the written junction offset). Gene identity is kept: `genetrack` labels, `ga`/
/// `gb` and each mate's `arm` still name `pair_key.0`/`pair_key.1`; `a_right` says gene A is now
/// drawn on the right.
pub(crate) fn pileup_in_frame(
    p: &mut Pileup,
    cf: &crate::fusions::frame::ContigFrame,
    labels: &[crate::fusion_assembly::KmerGene],
    k: usize,
) {
    if !cf.flipped() {
        return;
    }
    p.junction = p.junction.map(|j| cf.junction(labels, j));
    p.seq = rc_text(&p.seq);
    p.genetrack = p.genetrack.chars().rev().collect();
    p.a_right = !p.a_right;
    p.jx_span = p.jx_span.map(|x| {
        let (from, to) = cf.span((x.from as i64, x.to as i64));
        JxSpan {
            from: from as usize,
            to: to as usize,
            kind: x.kind,
        }
    });
    for f in &mut p.frags {
        (f.start, f.end) = cf.span((f.start, f.end));
        for m in &mut f.mates {
            let n = m.aln.chars().count() as i64;
            m.start = cf.read_start(m.start, n);
            m.aln = rc_text(&m.aln);
            // An insertion before column `c` sits at the boundary `c`.
            m.ins = m
                .ins
                .iter()
                .rev()
                .map(|(c, b)| (cf.span((*c, *c)).0, rc_text(b)))
                .collect();
            let (lead, trail) = (rc_text(&m.clip_trail), rc_text(&m.clip_lead));
            (m.clip_lead, m.clip_trail) = (lead, trail);
            m.orient = match m.orient {
                '+' => '-',
                '-' => '+',
                o => o,
            };
        }
        if let Some(cols) = f.flip_cols.as_mut() {
            for c in cols.iter_mut() {
                *c = cf.kmer_start(*c, k);
            }
            cols.sort_unstable();
        }
    }
    p.frags.sort_by(|a, b| {
        a.start
            .cmp(&b.start)
            .then((b.end - b.start).cmp(&(a.end - a.start)))
            .then(a.name.cmp(&b.name))
    });
    if let Some(a) = p.anatomy.as_mut() {
        for g in &mut a.segments {
            let (q0, q1) = cf.span((g.q0 as i64, g.q1 as i64));
            (g.q0, g.q1) = (q0 as usize, q1 as usize);
            g.fwd = cf.strand(g.fwd);
            for d in &mut g.indels {
                let end = d.0 as i64 + d.1.max(0);
                d.0 = cf.span((d.0 as i64, end)).0 as usize;
            }
            g.indels.reverse();
        }
        a.segments.reverse();
        for u in &mut a.unplaced {
            let (x, y) = cf.span((u.0 as i64, u.1 as i64));
            *u = (x as usize, y as usize);
        }
        a.unplaced.reverse();
    }
    if let Some(jp) = p.join.as_mut() {
        jp.flip = !jp.flip;
    }
    if let Some(pp) = p.path.as_mut() {
        pp.flip = !pp.flip;
    }
}

/// The fragments a capped pileup draws, in start order. Within the cap, all of them. Past it,
/// the leftmost `cap` would leave a long contig's right side looking unsupported (every read
/// starting past the 120th start is dropped), so instead: up to `DRAWN_SPANNING` fragments
/// that span the junction, then the rest spread over the contig, one per equal-width
/// start-position bin in turn. Within a group, longer fragments first, then by name: the
/// choice depends on the fragments, never on input order. Counts (`n_frag_aligned`,
/// `n_unmeasured`) are taken before this, so only the drawing is sampled.
pub(crate) fn drawn_fragments(mut fragments: Vec<Fragment>, cap: usize) -> Vec<Fragment> {
    let by_start = |a: &Fragment, b: &Fragment| {
        a.start
            .cmp(&b.start)
            .then((b.end - b.start).cmp(&(a.end - a.start)))
            .then(a.name.cmp(&b.name))
    };
    if fragments.len() <= cap {
        fragments.sort_by(by_start);
        return fragments;
    }
    let pref = |a: &Fragment, b: &Fragment| {
        (b.end - b.start)
            .cmp(&(a.end - a.start))
            .then(a.name.cmp(&b.name))
            .then(a.start.cmp(&b.start))
    };
    let mut taken = vec![false; fragments.len()];
    let mut spanning: Vec<usize> = (0..fragments.len())
        .filter(|&i| fragments[i].spans)
        .collect();
    spanning.sort_by(|&a, &b| pref(&fragments[a], &fragments[b]));
    for &i in spanning.iter().take(DRAWN_SPANNING.min(cap)) {
        taken[i] = true;
    }
    let lo = fragments.iter().map(|f| f.start).min().unwrap_or(0);
    let hi = fragments.iter().map(|f| f.start).max().unwrap_or(0);
    let n_bins = cap.max(1) as i64;
    let width = ((hi - lo) / n_bins).max(1);
    let mut bins: Vec<Vec<usize>> = vec![Vec::new(); cap.max(1)];
    for i in (0..fragments.len()).filter(|&i| !taken[i]) {
        let b = (((fragments[i].start - lo) / width) as usize).min(bins.len() - 1);
        bins[b].push(i);
    }
    for b in &mut bins {
        b.sort_by(|&x, &y| pref(&fragments[x], &fragments[y]));
        b.reverse(); // pop() takes the preferred one
    }
    let mut n = taken.iter().filter(|&&t| t).count();
    while n < cap {
        let mut any = false;
        for b in &mut bins {
            if n >= cap {
                break;
            }
            if let Some(i) = b.pop() {
                taken[i] = true;
                n += 1;
                any = true;
            }
        }
        if !any {
            break;
        }
    }
    let mut out: Vec<Fragment> = fragments
        .into_iter()
        .zip(taken)
        .filter_map(|(f, t)| t.then_some(f))
        .collect();
    out.sort_by(by_start);
    out
}
pub const MAX_OFFTGT: usize = 30;

// ─── k-mer helpers (forward + canonical 2-bit, matching the index hashing) ────────────────

/// Forward 2-bit encoding of a k-mer window; `None` if any base is not A/C/G/T.
fn enc_fwd(win: &[u8]) -> Option<u64> {
    let mut v: u64 = 0;
    for &b in win {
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

/// Reverse-complement of a forward 2-bit code of length `k`.
fn rc_code(mut v: u64, k: usize) -> u64 {
    let mut r: u64 = 0;
    for _ in 0..k {
        r = (r << 2) | (3 - (v & 3));
        v >>= 2;
    }
    r
}

/// Seed length for [`error_variant_parents`]. With at most one mismatch, a contig of at least
/// `2 * VARIANT_SEED` bases has its first or its last `VARIANT_SEED` bases free of it.
const VARIANT_SEED: usize = 11;

/// A pair's contigs that are error copies of a longer sibling, for display only.
///
/// `out[i] = Some((j, mm))`: contig `i`, along its whole length and on either strand, matches a
/// window of the LONGER contig `j` with `mm <= 1` mismatches and no indel. Deep pairs produce
/// these: a sequencing or PCR error seen twice clears the assembler's coverage floor, the main
/// walk takes the correct base, and the error's own k-mers are later walked as a contig of
/// their own that ends where it rejoins the sibling (2k-1 bases for one substitution in the
/// middle). Such a contig carries no panel k-mer and only genome-novel ones, which reads as
/// "off-target" when it is the sibling's own sequence, one base off.
///
/// `j` is the longest qualifying sibling that is not itself an error variant (lowest ordinal on
/// a tie). Contigs in `keep` (those representing a passing junction) are never marked. The
/// report folds the marked contigs and gives them pileup slots last; nothing is called,
/// measured or emitted from this.
pub(crate) fn error_variant_parents(
    seqs: &[&[u8]],
    k: usize,
    keep: &std::collections::HashSet<usize>,
) -> Vec<Option<(usize, usize)>> {
    let w = VARIANT_SEED;
    let min_len = k.max(2 * w);
    let mut out: Vec<Option<(usize, usize)>> = vec![None; seqs.len()];
    let strands: Vec<[Vec<u8>; 2]> = seqs
        .iter()
        .map(|s| {
            let rc: Vec<u8> = s
                .iter()
                .rev()
                .map(|&b| match b.to_ascii_uppercase() {
                    b'A' => b'T',
                    b'C' => b'G',
                    b'G' => b'C',
                    b'T' => b'A',
                    _ => b'N',
                })
                .collect();
            [s.to_ascii_uppercase(), rc]
        })
        .collect();
    let mut seed_at: HashMap<&[u8], Vec<(usize, usize, usize)>> = HashMap::new();
    for (j, st) in strands.iter().enumerate() {
        if seqs[j].len() < min_len {
            continue;
        }
        for (s, t) in st.iter().enumerate() {
            for (pos, win) in t.windows(w).enumerate() {
                seed_at.entry(win).or_default().push((j, s, pos));
            }
        }
    }
    let mut order: Vec<usize> = (0..seqs.len()).collect();
    order.sort_by(|&a, &b| seqs[b].len().cmp(&seqs[a].len()).then(a.cmp(&b)));
    for &i in &order {
        let q = strands[i][0].as_slice();
        let l = q.len();
        if l < min_len || keep.contains(&i) {
            continue;
        }
        let mut best: Option<(usize, usize)> = None;
        for (seed, off) in [(&q[..w], 0), (&q[l - w..], l - w)] {
            for &(j, s, pos) in seed_at.get(seed).map(Vec::as_slice).unwrap_or(&[]) {
                if seqs[j].len() <= l || out[j].is_some() || pos < off {
                    continue;
                }
                let t = &strands[j][s];
                let start = pos - off;
                if start + l > t.len() {
                    continue;
                }
                let mut mm = 0;
                for (a, b) in q.iter().zip(&t[start..start + l]) {
                    if a != b {
                        mm += 1;
                        if mm > 1 {
                            break;
                        }
                    }
                }
                if mm > 1 {
                    continue;
                }
                let better = match best {
                    None => true,
                    Some((bj, bm)) => {
                        (seqs[j].len(), std::cmp::Reverse(mm), std::cmp::Reverse(j))
                            > (seqs[bj].len(), std::cmp::Reverse(bm), std::cmp::Reverse(bj))
                    }
                };
                if better {
                    best = Some((j, mm));
                }
            }
        }
        out[i] = best;
    }
    out
}

/// Canonical hash (min of forward and reverse-complement), matching the index's `kmer_hash`.
fn canon(win: &[u8], k: usize) -> Option<u64> {
    let f = enc_fwd(win)?;
    Some(f.min(rc_code(f, k)))
}

/// Forward k-mer → first contig position, for anchoring reads to THIS contig's frame.
pub(crate) fn contig_kmer_pos(seq: &[u8], k: usize) -> HashMap<u64, i64> {
    let mut m = HashMap::new();
    if seq.len() >= k {
        for i in 0..=seq.len() - k {
            if let Some(v) = enc_fwd(&seq[i..i + k]) {
                m.entry(v).or_insert(i as i64);
            }
        }
    }
    m
}

/// A read's placement on a contig, with the evidence that produced it.
///
/// `off` alone says only where read base 0 *would* sit — it is a projection from however many
/// k-mers agreed, which can be as few as one. `votes` and the `anchor_*` footprint expose that
/// evidence so callers doing quantitative work (rather than rendering) can require the read's
/// matched sequence to actually cover a position, instead of inferring coverage from read length.
pub(crate) struct Placement {
    pub(crate) orient: char,
    /// Contig index where read base 0 sits (may be negative).
    pub(crate) off: i64,
    pub(crate) seq: Vec<u8>,
    /// How many of the read's k-mers agree with `off` — the placement's anchor weight.
    pub(crate) votes: usize,
    /// Contig position of the first base of the FIRST and LAST agreeing k-mer. The matched
    /// footprint is therefore `[anchor_lo, anchor_hi + k)`, which is generally much narrower than
    /// the read's projected extent `[ext_lo, ext_hi)`.
    ///
    /// Taken over every k-mer within [`MAX_INDEL_OFFSET`] of the modal offset, not only those
    /// agreeing with it exactly — a read with an internal indel votes for TWO offsets, and
    /// keeping only the modal cluster truncated its footprint at the indel.
    pub(crate) anchor_lo: i64,
    pub(crate) anchor_hi: i64,
    /// The contig interval the read actually COVERS, indel-corrected: `[ext_lo, ext_hi)`.
    ///
    /// Not `[off, off + seq.len())`. That mixes a contig coordinate with a READ length, so a
    /// read carrying a d-base deletion covers d more contig bases than its own length and its
    /// extent comes out d short — while the modal offset also shifts by d, moving BOTH ends.
    /// With `DUP_WINDOW` at 2 bp, any indel above 2 bp made a copy of a molecule register as
    /// an independent one, understating `dup_ratio` on exactly the contigs it exists to catch.
    /// Homopolymer indels are the common case, so this was systematic rather than rare.
    ///
    /// Fix: extrapolate each end from the k-mer nearest THAT end, using the offset that k-mer
    /// itself implies, rather than one offset for the whole read:
    ///
    ///   ext_lo = offset implied by the EARLIEST matched k-mer (in read coordinates)
    ///   ext_hi = offset implied by the LATEST matched k-mer, plus the read length
    ///
    /// A read's leading flank precedes any indel and its trailing flank follows all of them, so
    /// each end is extrapolated across sequence with no indel in it. Correct for insertions and
    /// deletions alike, and identical to `[off, off + len)` for a read with neither.
    pub(crate) ext_lo: i64,
    pub(crate) ext_hi: i64,
}

/// How far from the modal offset a k-mer may sit and still be treated as the same read.
///
/// Bounds the indel correction above. A genuine indel moves the implied offset by its own
/// length; a spurious match in a repeat can move it by the length of the contig, and dragging
/// `ext_lo`/`ext_hi` out to a repeat hit would over-merge molecules that are genuinely distinct
/// — the opposite failure. 50 bp comfortably covers real indels (homopolymer slippage is 1-5)
/// without reaching a second copy of anything. Beyond it a read falls back to modal behaviour,
/// which is the right answer anyway: a read needing a >50 bp correction is not a clean copy.
const MAX_INDEL_OFFSET: i64 = 50;

/// Best placement for a read on the contig via k-mer anchors, or `None` if unanchored.
pub(crate) fn place_detailed(
    read_seq: &[u8],
    kpos: &HashMap<u64, i64>,
    k: usize,
) -> Option<Placement> {
    let mut best: Option<Placement> = None;
    for (orient, s) in [
        ('+', read_seq.to_vec()),
        ('-', crate::fusions::revcomp(read_seq)),
    ] {
        if s.len() < k {
            continue;
        }
        // offset → (vote count, index of the read k-mer that first produced it, min r, max r).
        // The first index is the tie-break: on an equal vote (a repeat-ambiguous read anchoring at
        // two offsets), prefer the offset seen earliest in the scan — matching the prototype's
        // `Counter.most_common`, which returns the first-inserted key on a count tie.
        let mut offs: HashMap<i64, (usize, usize, usize, usize)> = HashMap::new();
        // Every match, kept so the ends can be extrapolated per-k-mer once the mode is known.
        // A read carrying an indel splits its votes across two offsets and only one survives
        // the argmax below; these are what let the other cluster still inform the extent.
        let mut hits: Vec<(usize, i64)> = Vec::new();
        for r in 0..=s.len() - k {
            if let Some(v) = enc_fwd(&s[r..r + k]) {
                if let Some(&q) = kpos.get(&v) {
                    let e = offs.entry(q - r as i64).or_insert((0, r, r, r));
                    e.0 += 1;
                    e.2 = e.2.min(r);
                    e.3 = e.3.max(r);
                    hits.push((r, q - r as i64));
                }
            }
        }
        if let Some((&off, &(n, _, _, _))) = offs
            .iter()
            .max_by(|a, b| a.1 .0.cmp(&b.1 .0).then(b.1 .1.cmp(&a.1 .1)))
        {
            // First orientation ('+') wins an inter-orientation tie (strict `>`), as in the prototype.
            if best.as_ref().is_none_or(|b| n > b.votes) {
                // Everything plausibly from THIS read: the modal cluster plus any indel-shifted
                // cluster, but not a repeat hit elsewhere on the contig.
                let near: Vec<(usize, i64)> = hits
                    .iter()
                    .copied()
                    .filter(|(_, o)| (o - off).abs() <= MAX_INDEL_OFFSET)
                    .collect();
                // Extrapolate each end from the k-mer nearest it, with the offset that k-mer
                // implies — so an indel between them shifts neither end. `near` is non-empty:
                // the modal offset's own k-mers are always within 0 of it.
                let lead = near.iter().min_by_key(|(r, _)| *r).expect("modal hit");
                let trail = near.iter().max_by_key(|(r, _)| *r).expect("modal hit");
                best = Some(Placement {
                    orient,
                    off,
                    votes: n,
                    // The matched footprint over the SAME set, so an indel no longer truncates
                    // it at the shift — this is the interval the junction-spanning test reads.
                    anchor_lo: near
                        .iter()
                        .map(|(r, o)| o + *r as i64)
                        .min()
                        .expect("modal hit"),
                    anchor_hi: near
                        .iter()
                        .map(|(r, o)| o + *r as i64)
                        .max()
                        .expect("modal hit"),
                    ext_lo: lead.1,
                    ext_hi: trail.1 + s.len() as i64,
                    seq: s,
                });
            }
        }
    }
    best
}

/// Banded fitting alignment of `read` onto `contig` anchored near `off` (read consumed fully,
/// free end-gaps on the contig, unit edit costs). Returns `(start_col, aln, ins)`:
/// `aln` holds one char per consumed contig column (read base for match/mismatch, `-` for a
/// deletion); `ins` lists `[contig_col, inserted_bases]` for read bases with no contig column.
/// Leading/trailing insertions are overhang past the contig — RETURNED as the soft-clipped
/// flanks rather than discarded, so the report can show the whole read and mark which part of
/// it the contig actually accounts for. On a fusion contig the clipped tail is often the other
/// gene, and on a chimera it is wherever the read really came from; dropping it silently made
/// the panel show only the part that agreed.
fn gapped_align(
    read: &[u8],
    contig: &[u8],
    off: i64,
    band: i64,
) -> Option<(i64, String, Vec<(i64, String)>, String, String)> {
    let m = read.len();
    let w0 = (off - band).max(0) as usize;
    let w1 = ((off + m as i64 + band).max(0) as usize).min(contig.len());
    if w1 <= w0 {
        return None;
    }
    let win = &contig[w0..w1];
    let n = win.len();
    // ptr: 0 = diag (match/mismatch), 1 = up (insertion), 2 = left (deletion).
    let mut ptr = vec![vec![0u8; n + 1]; m + 1];
    ptr[0].fill(2); // row 0: free start anywhere in the window
    let mut prev: Vec<usize> = vec![0; n + 1];
    for i in 1..=m {
        let mut cur = vec![0usize; n + 1];
        cur[0] = i;
        ptr[i][0] = 1;
        let ai = read[i - 1];
        for j in 1..=n {
            let sub = prev[j - 1] + if ai == win[j - 1] { 0 } else { 1 };
            let up = prev[j] + 1;
            let left = cur[j - 1] + 1;
            let (mut best, mut p) = (sub, 0u8);
            if up < best {
                best = up;
                p = 1;
            }
            if left < best {
                best = left;
                p = 2;
            }
            cur[j] = best;
            ptr[i][j] = p;
        }
        prev = cur;
    }
    // Free end gap: end the read at the min-cost column of the last row.
    let mut jend = 0usize;
    for j in 1..=n {
        if prev[j] < prev[jend] {
            jend = j;
        }
    }
    // Traceback.
    let (mut i, mut j) = (m, jend);
    let mut ops: Vec<(u8, u8, i64)> = Vec::new(); // (kind: 0=M 1=I 2=D, base, contig_col)
    while i > 0 {
        let p = ptr[i][j];
        if j > 0 && p == 0 {
            ops.push((0, read[i - 1], w0 as i64 + j as i64 - 1));
            i -= 1;
            j -= 1;
        } else if p == 1 || j == 0 {
            ops.push((1, read[i - 1], -1));
            i -= 1;
        } else {
            ops.push((2, b'-', w0 as i64 + j as i64 - 1));
            j -= 1;
        }
    }
    ops.reverse();
    let mut aln_chars: Vec<u8> = Vec::new();
    let mut ins: Vec<(i64, String)> = Vec::new();
    let mut buf: Vec<u8> = Vec::new();
    let mut seen = false;
    let mut clip_lead = String::new();
    for &(kind, b, c) in &ops {
        if kind == 1 {
            buf.push(b);
        } else {
            if !buf.is_empty() {
                if seen {
                    ins.push((c, String::from_utf8_lossy(&buf).into_owned()));
                } else {
                    // Insertions BEFORE the first aligned column are the read hanging off the
                    // contig start, not an insertion into it.
                    clip_lead = String::from_utf8_lossy(&buf).into_owned();
                }
                buf.clear();
            }
            seen = true;
            aln_chars.push(if kind == 0 { b } else { b'-' });
        }
    }
    // Whatever is still buffered ran past the last aligned column: the trailing overhang.
    let clip_trail = String::from_utf8_lossy(&buf).into_owned();
    if aln_chars.is_empty() {
        return None;
    }
    let start = ops
        .iter()
        .find(|&&(kind, _, _)| kind != 1)
        .map(|&(_, _, c)| c)?;
    Some((
        start,
        String::from_utf8_lossy(&aln_chars).into_owned(),
        ins,
        clip_lead,
        clip_trail,
    ))
}

/// Substitutions an ungapped placement may carry before the banded gapped fit is tried. Above
/// this an indel is the likelier explanation, and an ungapped fit would read the frameshifted
/// tail as one long mismatch run.
const UNGAPPED_MAX_MM: usize = 2;
/// Band half-width for the gapped fallback.
const GAP_BAND: i64 = 10;

/// One read's fit onto a contig: where it sits and what it spells there.
pub(crate) struct ReadFit {
    pub(crate) orient: char,
    /// Anchor k-mers agreeing with the placement — carried through from [`Placement::votes`] so
    /// a caller comparing this read's fit across several contigs does not have to place it twice.
    pub(crate) votes: usize,
    /// Contig column of `aln`'s first character.
    pub(crate) start: i64,
    /// One char per consumed contig column — read base for a match/mismatch, `-` for a deletion.
    pub(crate) aln: String,
    /// Read bases with no contig column: `[contig_col, bases]`.
    pub(crate) ins: Vec<(i64, String)>,
    /// Read bases before the first / after the last aligned column — the soft-clipped flanks.
    /// Empty on the ungapped path, which keeps the whole read in `aln`.
    pub(crate) clip_lead: String,
    pub(crate) clip_trail: String,
}

/// Fit one read onto `contig`: k-mer placement, then an ungapped comparison, falling back to the
/// banded gapped alignment when the ungapped profile carries more than [`UNGAPPED_MAX_MM`]
/// substitutions. `None` when the read does not anchor.
///
/// Both the drawn pileup and [`contig_align_stats`] go through here, so the mismatch counts a
/// reader sees in the report are the ones the metric is computed from.
pub(crate) fn fit_read(
    read_seq: &[u8],
    contig: &[u8],
    kpos: &HashMap<u64, i64>,
    k: usize,
) -> Option<ReadFit> {
    let l = contig.len() as i64;
    let p = place_detailed(read_seq, kpos, k)?;
    let (orient, off, s) = (p.orient, p.off, p.seq);
    // Mismatches under the ungapped placement; a clean substitution profile keeps it, otherwise
    // fall back to a banded gapped fit for indels.
    let mut mm = 0usize;
    for (jj, &sb) in s.iter().enumerate() {
        let col = off + jj as i64;
        if col >= 0 && col < l && sb != contig[col as usize] {
            mm += 1;
        }
    }
    // The ungapped path consumes the whole read into `aln` (with `start` free to be negative),
    // so nothing is clipped there — the overhang is present, just at out-of-range columns.
    let (start, aln, ins, clip_lead, clip_trail) = if mm <= UNGAPPED_MAX_MM {
        (
            off,
            String::from_utf8_lossy(&s).into_owned(),
            Vec::new(),
            String::new(),
            String::new(),
        )
    } else {
        gapped_align(&s, contig, off, GAP_BAND).unwrap_or_else(|| {
            (
                off,
                String::from_utf8_lossy(&s).into_owned(),
                Vec::new(),
                String::new(),
                String::new(),
            )
        })
    };
    Some(ReadFit {
        orient,
        votes: p.votes,
        start,
        aln,
        ins,
        clip_lead,
        clip_trail,
    })
}

// ─── Which pair contig a mate fits best ─────────────────────────────────────────────────────
//
// A pair with several contigs routinely has reads that place on more than one of them: a read of
// one derivative of a reciprocal translocation anchors on the other through the stretch they
// share, and is then drawn there with a dozen mismatches and scattered inserted bases where it
// leaves the shared stretch. Drawn as plain support it says the contig is noisier than it is and
// that the read belongs there. The question is answered by sequence, per mate: does this mate fit
// this contig implausibly badly for this contig's own error rate, and does a sibling contig
// explain it better? Display and anatomy only: the measured sets (`assign_reads_to_contigs`) and
// every count are untouched.

/// One read's fit on one contig, counted the way [`contig_align_stats`] counts: `n` read bases
/// compared against a called contig base (deletions, overhang and no-calls excluded), `mm` of
/// them disagreeing, and `indel` the inserted read bases plus deleted contig columns.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct MateFit {
    pub(crate) n: usize,
    pub(crate) mm: usize,
    pub(crate) indel: usize,
}

impl MateFit {
    pub(crate) fn of(f: &ReadFit, contig: &[u8]) -> Self {
        let l = contig.len() as i64;
        let mut m = MateFit {
            indel: f.ins.iter().map(|(_, b)| b.len()).sum(),
            ..MateFit::default()
        };
        for (i, ch) in f.aln.bytes().enumerate() {
            let col = f.start + i as i64;
            if col < 0 || col >= l {
                continue;
            }
            if ch == b'-' {
                m.indel += 1;
                continue;
            }
            let (Some(rb), Some(cb)) = (unambiguous(ch), unambiguous(contig[col as usize])) else {
                continue;
            };
            m.n += 1;
            m.mm += usize::from(rb != cb);
        }
        m
    }

    /// Read bases this contig explains, and read/contig disagreements of any kind.
    fn matched(&self) -> usize {
        self.n - self.mm
    }
    fn misfit(&self) -> usize {
        self.mm + self.indel
    }

    /// A better fit on BOTH counts: explains at least as many of the read's bases, and
    /// contradicts it fewer times. Neither alone will do — a contig the read mostly hangs off
    /// contradicts it little by explaining little, and a contig that explains many bases can
    /// still contradict it everywhere else.
    fn dominates(&self, other: &MateFit) -> bool {
        self.matched() >= other.matched() && self.misfit() < other.misfit()
    }
}

/// Family-wise rate of marking a mate as misplaced by chance, over one contig's placed mates.
/// Bonferroni over those mates: the conventional 5% for "this pileup marks no read of its own
/// by chance", not a value fitted to data.
const MISPLACED_FWER: f64 = 0.05;

/// Are `fit.mm` mismatches over `fit.n` bases implausible at the contig's OWN measured mismatch
/// rate — the upper binomial tail below [`MISPLACED_FWER`] / `n_tests`? The rate is the caller's
/// `AlignStats` for this contig, Laplace-smoothed (`(mm + 1) / (bases + 2)`) so a contig whose
/// measured reads happened to carry no mismatch does not make every single error "implausible".
/// `false` when the contig was not measured: there is no rate to be above.
fn mismatches_implausible(fit: &MateFit, st: &AlignStats, n_tests: usize) -> bool {
    if st.n_bases == 0 || fit.mm == 0 {
        return false;
    }
    let p = (st.n_mismatch as f64 + 1.0) / (st.n_bases as f64 + 2.0);
    crate::fusion_vaf::binomial_sf(fit.mm, fit.n, p) < MISPLACED_FWER / n_tests.max(1) as f64
}

/// A pair's contigs ready for fitting one read against each, keyed by the caller's contig
/// ordinal (the `contig=` of the FASTA, `rc.idx` in the report).
pub(crate) struct PairContigs<'a> {
    contigs: Vec<(usize, &'a [u8], HashMap<u64, i64>)>,
    k: usize,
}

impl<'a> PairContigs<'a> {
    pub(crate) fn new(contigs: impl IntoIterator<Item = (usize, &'a [u8])>, k: usize) -> Self {
        PairContigs {
            contigs: contigs
                .into_iter()
                .filter(|(_, s)| s.len() >= k)
                .map(|(i, s)| (i, s, contig_kmer_pos(s, k)))
                .collect(),
            k,
        }
    }

    /// For each of `placed` — reads that fit contig `ci`, with that fit — the sibling contig it
    /// fits better, when its mismatches on `ci` are implausible at `ci`'s own rate `st`; `None`
    /// for a read that belongs here as far as its sequence can say. The family `n_tests` is
    /// `placed.len()`, so the caller hands over every read placed on `ci`, not a sample.
    ///
    /// The best sibling is the one with the fewest disagreements among those that dominate the
    /// fit here (most bases explained, then lowest ordinal, on a tie).
    pub(crate) fn fits_better_elsewhere(
        &self,
        ci: usize,
        placed: &[(&[u8], MateFit)],
        st: Option<&AlignStats>,
    ) -> Vec<Option<usize>> {
        let Some(st) = st else {
            return vec![None; placed.len()];
        };
        placed
            .iter()
            .map(|(read, here)| {
                if !mismatches_implausible(here, st, placed.len()) {
                    return None;
                }
                self.contigs
                    .iter()
                    .filter(|(cj, ..)| *cj != ci)
                    .filter_map(|(cj, seq, kpos)| {
                        let f = fit_read(read, seq, kpos, self.k)?;
                        let m = MateFit::of(&f, seq);
                        m.dominates(here).then_some((
                            m.misfit(),
                            std::cmp::Reverse(m.matched()),
                            *cj,
                        ))
                    })
                    .min()
                    .map(|(.., cj)| cj)
            })
            .collect()
    }
}

// ─── Which contig owns a read ─────────────────────────────────────────────────────────────
//
// A pair can assemble several contigs, and every one of them used to be handed the pair's WHOLE
// read set: each placed whatever it could, independently, with no floor on the anchor. So a read
// whose k-mers built contig 2 was also placed on contig 1 off a single shared k-mer, and every
// base of it counted as a mismatch there. That is how a real fusion gets a `mismatch` verdict
// from reads that were never part of it.
//
// The assembler does not have this problem: `assemble_fusion` walks from each unused seed with a
// global `used` set, so a k-mer builds exactly one contig. It is only the ATTRIBUTION afterwards
// that re-merged what assembly had already separated.
//
// So contigs compete for reads. A read is counted by the contig that best explains it — and by
// any other contig that explains it nearly as well, which is not a hedge: two isoform contigs
// share most of their sequence, a read genuinely does belong to both, and splitting such reads
// between them would drop both below the support floor and turn one good call into two failures.
// The polluting case is never ambiguous — an interloper fits one contig well and the other
// terribly — so it falls outside the margin every time.

/// Anchor votes within this fraction of the winner's still count for a contig. Two isoform
/// contigs differing over a short stretch land well inside it; a read sharing a k-mer or two with
/// an unrelated contig does not come close.
const ASSIGN_VOTE_FRAC: f64 = 0.90;

/// ...and the read must also be no worse than this much on mismatch rate against the runner-up.
/// Guards the case where a read anchors equally well on two contigs that differ in the bases
/// BETWEEN the anchors — equal votes, one clean fit and one full of substitutions.
const ASSIGN_MM_SLACK: f64 = 0.01;

/// How well one read is explained by one contig: anchor votes, and the mismatches over the bases
/// compared. Counts rather than a rate, so the fits of a fragment's reads can be summed
/// ([`assign_fragments_to_contigs`]).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
struct FitScore {
    votes: usize,
    misses: usize,
    bases: usize,
}

impl FitScore {
    /// (anchor votes, mismatch rate): what the competition ranks. No comparable base means the
    /// fit says nothing about agreement. Rate 1.0 rather than 0.0: an unscoreable fit must not win
    /// a tie-break against one that was actually measured.
    fn quality(&self) -> (usize, f64) {
        let rate = if self.bases > 0 {
            self.misses as f64 / self.bases as f64
        } else {
            1.0
        };
        (self.votes, rate)
    }

    fn plus(self, o: FitScore) -> FitScore {
        FitScore {
            votes: self.votes + o.votes,
            misses: self.misses + o.misses,
            bases: self.bases + o.bases,
        }
    }
}

fn fit_score(read: &[u8], contig: &[u8], kpos: &HashMap<u64, i64>, k: usize) -> Option<FitScore> {
    fit_score_span(read, contig, kpos, k).map(|(f, _)| f)
}

/// [`fit_score`], and the contig columns the read's fit occupies, `[start, end)` (an ungapped fit
/// may run past either end of the contig).
fn fit_score_span(
    read: &[u8],
    contig: &[u8],
    kpos: &HashMap<u64, i64>,
    k: usize,
) -> Option<(FitScore, (i64, i64))> {
    let f = fit_read(read, contig, kpos, k)?;
    let l = contig.len() as i64;
    let (mut bases, mut misses) = (0usize, 0usize);
    for (i, ch) in f.aln.bytes().enumerate() {
        if ch == b'-' {
            continue;
        }
        let col = f.start + i as i64;
        if col < 0 || col >= l {
            continue;
        }
        let (Some(rb), Some(cb)) = (unambiguous(ch), unambiguous(contig[col as usize])) else {
            continue;
        };
        bases += 1;
        if rb != cb {
            misses += 1;
        }
    }
    let span = (f.start, f.start + f.aln.len() as i64);
    Some((
        FitScore {
            votes: f.votes,
            misses,
            bases,
        },
        span,
    ))
}

/// Where contig `b`'s columns sit on contig `a`: the modal `pos_in_b - pos_in_a` over the k-mers
/// they share (forward-stranded, as `contig_kmer_pos` stores them; ties: the smaller shift).
/// `None` when they share none: the two cannot be laid against each other.
fn contig_offset(a: &HashMap<u64, i64>, b: &HashMap<u64, i64>) -> Option<i64> {
    let mut votes: HashMap<i64, usize> = HashMap::new();
    for (h, &pa) in a {
        if let Some(&pb) = b.get(h) {
            *votes.entry(pb - pa).or_insert(0) += 1;
        }
    }
    votes
        .into_iter()
        .max_by_key(|&(d, n)| (n, std::cmp::Reverse(d.abs()), std::cmp::Reverse(d)))
        .map(|(d, _)| d)
}

/// The contigs the competition awards a read (or a fragment) scored `scores`, one per contig
/// (`None` where it does not place): the winner, by most anchor votes and then the cleaner fit,
/// and every contig within `ASSIGN_VOTE_FRAC` of its votes and `ASSIGN_MM_SLACK` of its rate (a
/// fit that good on two contigs is evidence for both). Empty when it places nowhere.
fn awarded(scores: &[Option<(usize, f64)>]) -> Vec<usize> {
    let Some((best_votes, best_rate)) = scores
        .iter()
        .flatten()
        .copied()
        .max_by(|a, b| a.0.cmp(&b.0).then(b.1.total_cmp(&a.1)))
    else {
        return Vec::new();
    };
    let vote_floor = (best_votes as f64 * ASSIGN_VOTE_FRAC).ceil() as usize;
    scores
        .iter()
        .enumerate()
        .filter_map(|(ci, s)| match *s {
            Some((v, rate)) if v >= vote_floor && rate <= best_rate + ASSIGN_MM_SLACK => Some(ci),
            _ => None,
        })
        .collect()
}

/// For each contig of a pair, which of `reads` it should count.
///
/// Returns one index list per contig, in `contigs` order. A read explained by no contig appears
/// in none of them — it is an orphan, which the pair-level orphan count already reports. Reads
/// are never silently dropped from the pair: they move between contigs, and the totals over
/// contigs plus orphans are conserved. That invariant is what stops this from "fixing" a junk
/// contig by taking its evidence away and leaving it looking clean.
pub(crate) fn assign_reads_to_contigs(
    contigs: &[&[u8]],
    reads: &[&[u8]],
    k: usize,
) -> Vec<Vec<usize>> {
    let mut out = vec![Vec::new(); contigs.len()];
    if contigs.is_empty() {
        return out;
    }
    // One contig: nothing to compete with, and every read it can place is its own. Skips the
    // scoring entirely, which is the common case.
    if contigs.len() == 1 {
        let kpos = contig_kmer_pos(contigs[0], k);
        for (ri, r) in reads.iter().enumerate() {
            if fit_score(r, contigs[0], &kpos, k).is_some() {
                out[0].push(ri);
            }
        }
        return out;
    }

    let kposs: Vec<HashMap<u64, i64>> = contigs.iter().map(|c| contig_kmer_pos(c, k)).collect();

    for (ri, r) in reads.iter().enumerate() {
        let scores: Vec<Option<(usize, f64)>> = contigs
            .iter()
            .zip(&kposs)
            .map(|(c, kpos)| fit_score(r, c, kpos, k).map(|f| f.quality()))
            .collect();
        for ci in awarded(&scores) {
            out[ci].push(ri);
        }
    }
    out
}

/// [`assign_reads_to_contigs`] by FRAGMENT: `fragment[i]` names the fragment read `i` belongs to,
/// and a fragment's reads move as one (A12). A fragment's fit to a contig is its reads' fits
/// summed (anchor votes, mismatches and compared bases), over the reads that are a fair test
/// between the contigs it places on: a read every one of those contigs spans (laid against each
/// other by their shared k-mers, `contig_offset`), so its fit on one and its misfit on another are
/// evidence. A read lying past a contig's end is no test of that contig and is left out of the
/// comparison: summed in, its votes made the longer contig win by length (*change after v0.1.27,
/// audit 7 fix review F2-1:* a fragment whose mate carried the short contig's allele went to the
/// longer contig, whose allele it contradicts). A read a contig spans but that does not place on
/// it still counts, as evidence against it. So the mate that covers what tells the contigs apart
/// decides for the mate that does not. With no read a fair test, or contigs that share no k-mer,
/// every read that places is summed, as before. The competition ([`awarded`]) is the read
/// competition's, applied to that sum. Every read of the
/// fragment, including one that places on neither contig, goes to each contig the fragment is
/// awarded; a fragment placing on no contig is in none. A one-read fragment is assigned exactly
/// as [`assign_reads_to_contigs`] assigns its read. Index lists ascend.
pub(crate) fn assign_fragments_to_contigs(
    contigs: &[&[u8]],
    reads: &[&[u8]],
    fragment: &[usize],
    k: usize,
) -> Vec<Vec<usize>> {
    debug_assert_eq!(reads.len(), fragment.len());
    let mut out = vec![Vec::new(); contigs.len()];
    let kposs: Vec<HashMap<u64, i64>> = contigs.iter().map(|c| contig_kmer_pos(c, k)).collect();
    // Fragments in the order of their first read, so the result does not depend on hashing.
    let mut members: Vec<(usize, Vec<usize>)> = Vec::new();
    let mut slot: HashMap<usize, usize> = HashMap::new();
    for (ri, &f) in fragment.iter().enumerate() {
        let s = *slot.entry(f).or_insert_with(|| {
            members.push((f, Vec::new()));
            members.len() - 1
        });
        members[s].1.push(ri);
    }
    // offsets[a][b]: contig b's columns on contig a (`contig_offset`).
    let offsets: Vec<Vec<Option<i64>>> = (0..contigs.len())
        .map(|a| {
            (0..contigs.len())
                .map(|b| {
                    if a == b {
                        Some(0)
                    } else {
                        contig_offset(&kposs[a], &kposs[b])
                    }
                })
                .collect()
        })
        .collect();
    for (_, rs) in &members {
        // fits[r][c]: read rs[r] on contig c, with the columns it occupies.
        let fits: Vec<Vec<Option<(FitScore, (i64, i64))>>> = rs
            .iter()
            .map(|&ri| {
                contigs
                    .iter()
                    .zip(&kposs)
                    .map(|(c, kpos)| fit_score_span(reads[ri], c, kpos, k))
                    .collect()
            })
            .collect();
        let candidates: Vec<usize> = (0..contigs.len())
            .filter(|&c| fits.iter().any(|f| f[c].is_some()))
            .collect();
        // Contig `c` spans read `r` when, laid against a contig the read places on, the read's
        // columns fall inside `c`. Unknown when the contigs share no k-mer: counted as spanned.
        let spans = |r: usize, c: usize| {
            candidates.iter().any(|&d| {
                let Some((_, (lo, hi))) = fits[r][d] else {
                    return false;
                };
                match offsets[c][d] {
                    None => true,
                    Some(off) => lo - off >= 0 && hi - off <= contigs[c].len() as i64,
                }
            })
        };
        let fair: Vec<usize> = (0..rs.len())
            .filter(|&r| {
                candidates
                    .iter()
                    .all(|&c| fits[r][c].is_some() || spans(r, c))
            })
            .collect();
        let deciding: Vec<usize> = if fair.is_empty() {
            (0..rs.len()).collect()
        } else {
            fair
        };
        let scores: Vec<Option<(usize, f64)>> = (0..contigs.len())
            .map(|c| {
                deciding
                    .iter()
                    .filter_map(|&r| fits[r][c].map(|(f, _)| f))
                    .reduce(FitScore::plus)
                    .map(|f| f.quality())
            })
            .collect();
        for ci in awarded(&scores) {
            out[ci].extend(rs.iter().copied());
        }
    }
    for v in &mut out {
        v.sort_unstable();
    }
    out
}

/// Read-vs-contig agreement over `reads` placed on `contig` — see [`AlignStats`] for what the
/// fields mean and why low `n_reads` makes `rate` degenerate.
///
/// Deletions, insertions, and overhang past the contig end are excluded from both the base and
/// the mismatch count, so a read with one indel is not scored as a long mismatch run.
/// The unambiguous base a byte denotes, or `None` for a no-call.
///
/// `N` is the common case, but consensus callers emit IUPAC codes too and every one of them means
/// "not determined" for this purpose. Matching on the four real bases rather than blacklisting `N`
/// means a code nobody anticipated is treated as a no-call rather than as a mismatch against
/// whatever the contig happens to say. Case-folding is incidental but correct: a soft-masked `a`
/// is an A, not a disagreement with `A`.
#[inline]
pub(crate) fn unambiguous(b: u8) -> Option<u8> {
    match b.to_ascii_uppercase() {
        c @ (b'A' | b'C' | b'G' | b'T') => Some(c),
        _ => None,
    }
}

pub(crate) fn contig_align_stats(contig: &[u8], reads: &[&[u8]], k: usize) -> AlignStats {
    let mut st = AlignStats::default();
    let l = contig.len();
    if l == 0 {
        return st;
    }
    let kpos = contig_kmer_pos(contig, k);
    let mut depth = vec![0u32; l];
    let mut mism = vec![0u32; l];
    let mut n_clean = 0usize;

    for read in reads {
        let Some(f) = fit_read(read, contig, &kpos, k) else {
            continue;
        };
        st.n_reads += 1;
        let (mut bases, mut misses) = (0usize, 0usize);
        for (i, ch) in f.aln.bytes().enumerate() {
            if ch == b'-' {
                continue; // deletion: no read base at this column
            }
            let col = f.start + i as i64;
            if col < 0 || col >= l as i64 {
                continue; // overhang past the contig
            }
            let col = col as usize;
            // An N on either side is a NO-CALL: the base was not determined, so it is evidence
            // of neither agreement nor disagreement. Excluded from the denominator as well as
            // the numerator — keeping it in the denominator would dilute `rate` and make an
            // N-heavy read look cleaner than a fully-called one.
            let (Some(rb), Some(cb)) = (unambiguous(ch), unambiguous(contig[col])) else {
                st.n_ambig += 1;
                continue;
            };
            bases += 1;
            depth[col] += 1;
            if rb != cb {
                misses += 1;
                mism[col] += 1;
            }
        }
        st.n_bases += bases;
        st.n_mismatch += misses;
        if bases > 0 && (misses as f64 / bases as f64) <= CLEAN_READ_RATE {
            n_clean += 1;
        }
    }

    if st.n_bases > 0 {
        st.rate = Some(st.n_mismatch as f64 / st.n_bases as f64);
    }
    if st.n_reads > 0 {
        st.frac_clean = Some(n_clean as f64 / st.n_reads as f64);
    }
    // Hot columns: enough placed bases to trust the fraction, and a minor allele rather than a
    // stray error. `conc` is the share of all mismatches these columns account for.
    let mut hot_mm = 0u32;
    for col in 0..l {
        if depth[col] >= MIN_COL_DEPTH
            && mism[col] >= MIN_COL_ALT
            && mism[col] as f64 >= HOT_COL_FRAC * depth[col] as f64
        {
            st.n_hot_cols += 1;
            hot_mm += mism[col];
        }
    }
    if st.n_mismatch > 0 {
        st.conc = Some(hot_mm as f64 / st.n_mismatch as f64);
    }
    st
}

/// One read as the flip measure needs it: its name, its sequence with read-through already
/// clipped off, and its own gene labels.
pub(crate) struct FlipRead<'a> {
    pub name: &'a str,
    /// Reference-forward, clipped.
    pub seq: &'a [u8],
    /// `fusion_layout_track` over `seq`, in the read's stored orientation.
    ///
    /// Passed in rather than derived here because it depends only on the read: a read is
    /// weighed against every contig of its pair, and recomputing its labels once per contig
    /// would repeat the rescue pass dozens of times for one answer.
    ///
    /// Over the CLIPPED read, not the `FL` BAM tag, which covers the whole stored record.
    /// Adapter read-through carries no gene identity, so scoring it would invent disagreements
    /// out of sequencing chemistry.
    pub fl: &'a str,
}

/// A/B disagreement between a read's own gene labels and the contig's, at the columns where the
/// read sits — the read is claiming a gene identity the contig does not have there.
#[derive(Serialize, Default, Clone)]
pub struct FlipStats {
    /// Columns where BOTH sides named a gene, so a comparison was possible. The denominator.
    pub n_compared: usize,
    /// Of those, how many disagreed A-vs-B.
    pub n_flip: usize,
    /// `n_flip / n_compared`; `None` when nothing was comparable.
    pub rate: Option<f64>,
    /// Fragments that contributed at least one comparable column.
    pub n_frag: usize,
    /// Fragments carrying at least one flip. The number that matters: sequencing error
    /// scatters flips thinly across many reads, a misplaced read concentrates them in a few.
    pub n_flip_frag: usize,
    /// name -> the contig columns that flipped, sorted, for the fragments that have any. Not
    /// serialised as a map — the report puts each fragment's columns on the fragment itself, so
    /// repeating them here would double the payload for a lookup the renderer already has.
    ///
    /// COLUMNS, not events: both mates of a fragment may cover the same column, and that is one
    /// molecule disagreeing once. Emitting the positions rather than a bare count is what lets
    /// the pileup mark exactly the columns the caller counted, instead of the renderer finding
    /// its own — the divergence this codebase keeps paying for.
    #[serde(skip)]
    pub per_frag: HashMap<String, Vec<usize>>,
}

/// Mismatches per FRAGMENT against a contig, summed over the mates that place on it.
///
/// The general form of the question [`contig_flip_stats`] asks a narrow version of. A flip
/// requires the disagreeing bases to form k-mers the index assigns to the partner gene; a
/// foreign read whose differing bases form novel or unassigned k-mers carries no flip and is
/// merely mismatch-dense. In an observed mixed pool, the majority of foreign fragments were of
/// that kind — invisible to flips, obvious to this.
///
/// Deletions, indel-inserted bases, overhang, and no-calls are excluded exactly as
/// [`contig_align_stats`] excludes them, so "N mismatches here" means the same thing it means
/// in `mm_rate`'s numerator. Reads that do not place contribute nothing — not belonging to the
/// contig's coordinate system at all is a different condition from disagreeing with it.
pub(crate) fn fragment_misfit(
    contig: &[u8],
    reads: &[FlipRead<'_>],
    k: usize,
) -> HashMap<String, usize> {
    let mut out: HashMap<String, usize> = HashMap::new();
    let l = contig.len() as i64;
    if contig.len() < k {
        return out;
    }
    let kpos = contig_kmer_pos(contig, k);
    for r in reads {
        let Some(f) = fit_read(r.seq, contig, &kpos, k) else {
            continue;
        };
        let mut mm = 0usize;
        for (i, ch) in f.aln.bytes().enumerate() {
            if ch == b'-' {
                continue;
            }
            let col = f.start + i as i64;
            if col < 0 || col >= l {
                continue;
            }
            if let (Some(rb), Some(cb)) = (unambiguous(ch), unambiguous(contig[col as usize])) {
                if rb != cb {
                    mm += 1;
                }
            }
        }
        // Summed by name: a fragment is one molecule, and its two mates disagreeing 4 and 3
        // times is one molecule disagreeing 7 times.
        *out.entry(r.name.to_string()).or_insert(0) += mm;
    }
    out
}

/// Where a read's gene labels contradict the contig's.
///
/// The contig track and the read's FL track are built by different rules — the contig's filters
/// on genome-uniqueness, the read's rescues windows within edit distance 1 — but both answer the
/// same question, "which gene is this k-mer from". Where a read matches the contig exactly the
/// two must agree, because the read's k-mers ARE the contig's. So a disagreement means the read
/// carries a base the contig does not have AND the k-mer that base creates belongs to the other
/// gene: not a random error, but sequence from somewhere else that assembly pulled in.
///
/// Deliberately narrower than the mismatch rate, which counts every substitution regardless of
/// what it implies. A read with twenty scattered errors and no flips is a noisy read of THIS
/// contig; a read with five flips is a read of something else.
///
/// Scored over every read that PLACES on the contig, which is a different scope from the
/// mismatch rate's -- see the call site. The mismatch rate excludes reads a sibling contig won,
/// so that a read belonging elsewhere cannot dump its disagreement here; this measure exists to
/// FIND those reads, and excluding them made it read zero on contigs whose panels visibly
/// contradicted themselves.
///
/// Windows within `k` of the junction are skipped. A window there spans the breakpoint and
/// belongs to neither gene by construction, so whatever label either side assigns it is an
/// artefact of where the rescue rules happened to land, not evidence about the read.
#[allow(clippy::too_many_arguments)]
pub(crate) fn contig_flip_stats<S1: std::hash::BuildHasher>(
    contig: &[u8],
    junction: Option<usize>,
    reads: &[FlipRead<'_>],
    k: usize,
    kmer_to_gene: &std::collections::HashMap<u64, u32, S1>,
    unique_kmers: Option<&std::collections::HashSet<u64, S1>>,
    ga_idx: u32,
    gb_idx: u32,
) -> FlipStats {
    let mut st = FlipStats::default();
    if contig.len() < k {
        return st;
    }
    // No `ref_kmers`: novelty is not a gene, and `C` is excluded from the comparison anyway.
    // Passing it would only turn some `.` into `C`, both of which are skipped.
    let track: Vec<u8> =
        gene_track(contig, k, kmer_to_gene, unique_kmers, ga_idx, gb_idx, None).into_bytes();
    let kpos = contig_kmer_pos(contig, k);
    // A/B or nothing. `X`/`x` is a third gene, `C` novel, `.`/`N` unlabelled — none of them is
    // one of the two genes whose boundary this contig asserts, so none can contradict it.
    let side = |c: u8| match c {
        b'A' | b'a' => Some(b'A'),
        b'B' | b'b' => Some(b'B'),
        _ => None,
    };

    // Per FRAGMENT: which columns could be compared, and which of them disagreed. Accumulated
    // by name so a fragment whose two mates overlap is counted once where they agree with each
    // other, and so `n_flip / n_compared` is a ratio of the same unit on both sides.
    type Cols = std::collections::HashSet<usize>;
    let mut per: HashMap<&str, (Cols, Cols)> = HashMap::new();
    for r in reads {
        let Some(f) = fit_read(r.seq, contig, &kpos, k) else {
            continue;
        };
        // The read's own labels, in the orientation it was PLACED in. Reversing the forward
        // track is not a shortcut: k-mer labels come from canonical hashes, so window i of the
        // reverse complement is window (n-1-i) of the forward read.
        let fl: Vec<u8> = if f.orient == '-' {
            r.fl.bytes().rev().collect()
        } else {
            r.fl.as_bytes().to_vec()
        };
        // Inserted bases occupy read positions but no contig column, so the read cursor has to
        // step over them or every label after the first insertion reads against the wrong base.
        let mut ins_at: HashMap<i64, usize> = HashMap::new();
        for (col, b) in &f.ins {
            *ins_at.entry(*col).or_insert(0) += b.len();
        }
        let e = per.entry(r.name).or_default();
        let mut rpos = 0usize; // read position, in placed orientation
        for (i, ch) in f.aln.bytes().enumerate() {
            let col = f.start + i as i64;
            if let Some(n) = ins_at.get(&col) {
                rpos += n;
            }
            if ch == b'-' {
                continue; // deletion: a contig column with no read base
            }
            let here = rpos;
            rpos += 1;
            if col < 0 || col >= track.len() as i64 {
                continue; // overhang, or the k-1 tail where no window starts
            }
            if junction.is_some_and(|j| (col - j as i64).abs() < k as i64) {
                continue;
            }
            let Some(&rc) = fl.get(here) else {
                continue; // the read's own k-1 tail
            };
            let (Some(a), Some(b)) = (side(rc), side(track[col as usize])) else {
                continue;
            };
            e.0.insert(col as usize);
            if a != b {
                e.1.insert(col as usize);
            }
        }
    }
    for (name, (compared, flipped)) in per {
        if compared.is_empty() {
            continue;
        }
        st.n_frag += 1;
        st.n_compared += compared.len();
        if !flipped.is_empty() {
            st.n_flip += flipped.len();
            st.n_flip_frag += 1;
            let mut cols: Vec<usize> = flipped.into_iter().collect();
            cols.sort_unstable();
            st.per_frag.insert(name.to_string(), cols);
        }
    }
    if st.n_compared > 0 {
        st.rate = Some(st.n_flip as f64 / st.n_compared as f64);
    }
    st
}

/// Per-k-mer gene label along a contig (one char per k-mer start position). `ga_idx`/`gb_idx`
/// are the fusion pair's gene indices; `unique_kmers` (the genome-unique set) drives the
/// upper/lower case, `None` ⇒ all upper-case (uniqueness not tracked).
pub fn gene_track<S1: std::hash::BuildHasher>(
    seq: &[u8],
    k: usize,
    kmer_to_gene: &std::collections::HashMap<u64, u32, S1>,
    unique_kmers: Option<&std::collections::HashSet<u64, S1>>,
    ga_idx: u32,
    gb_idx: u32,
    ref_kmers: Option<&crate::reference_kmers::ReferenceKmers>,
) -> String {
    if seq.len() < k {
        return String::new();
    }
    let n = seq.len() - k + 1;
    let mut out = String::with_capacity(n);
    for i in 0..n {
        let win = &seq[i..i + k];
        match canon(win, k) {
            // A window carrying a non-ACGT base cannot be looked up at all. `N`, not `.`,
            // matching the read-level FL track — and so that `.` stops meaning two things.
            None => out.push('N'),
            Some(h) => match kmer_to_gene.get(&h) {
                None => {
                    // Not in the index. Either it is genome sequence off the panel, or it is
                    // in no genome at all — and only the second is worth a symbol. Note this
                    // is the ONLY branch novelty can reach: an A/B/x k-mer came out of the
                    // index, which was built FROM the reference, so it is in the genome by
                    // construction and can never be novel.
                    let novel = ref_kmers.is_some_and(|rk| !rk.contains(h));
                    out.push(if novel { 'C' } else { '.' });
                }
                Some(&gi) => {
                    let mut ch = if gi == ga_idx {
                        'A'
                    } else if gi == gb_idx {
                        'B'
                    } else {
                        // Upper-case, so the case convention below can lower it. It used to be
                        // written lower-case, which made `to_ascii_lowercase` a no-op and hid
                        // the unique/multi-copy distinction for third-gene k-mers entirely —
                        // A/a and B/b carried it, X/x silently did not.
                        'X'
                    };
                    let uniq = unique_kmers.is_none_or(|s| s.contains(&h));
                    if !uniq {
                        ch = ch.to_ascii_lowercase();
                    }
                    out.push(ch);
                }
            },
        }
    }
    out
}

/// Assemble the pileup payload for one call: place every supporting read onto its contig,
/// group read pairs into fragment rows, and list reads whose mate maps off-contig. Mirrors
/// the prototype's `build_call`/`build_pair`.
#[allow(clippy::too_many_arguments)]
pub fn build_pileup<S1: std::hash::BuildHasher>(
    contig_seq: &[u8],
    junction: Option<usize>,
    contig_idx: usize,
    role: &str,
    ga_name: &str,
    gb_name: &str,
    ga_idx: u32,
    gb_idx: u32,
    pair_label: &str,
    reads: &[ReadMeta],
    k: usize,
    kmer_to_gene: &std::collections::HashMap<u64, u32, S1>,
    unique_kmers: Option<&std::collections::HashSet<u64, S1>>,
    ref_kmers: Option<&crate::reference_kmers::ReferenceKmers>,
    // Fragment labels for THIS contig, measured once by the caller. `None` when no reference
    // filter was supplied, in which case nothing is dimmed.
    marks: Option<&crate::fusions::ContigMarkers>,
    // THE CALLER'S read-vs-contig agreement for this contig, not a second opinion about it.
    //
    // This used to be `contig_align_stats(seq, stats_reads, k)` — the same function over what
    // the report believed was the same read set. It was not the same set, so the report could
    // print a mismatch rate above the ceiling, over a different read count, for a contig the
    // caller had measured under it and passed. A reader compares the displayed rate against the
    // threshold and concludes the filter ignored itself, which sends them into caller logic that
    // was correct all along.
    //
    // Re-deriving a filter input in the renderer cannot be made safe by making the two
    // derivations agree today, which is what the previous fix attempted (matching the
    // best-fit assignment, then the marker filter). Any later change to how the caller
    // chooses the reads it measures reopens it silently. So the value is threaded through
    // instead: there is one measurement, and the report has no way to disagree with it.
    //
    // `None` only when the caller has no stats for this contig — the report then shows nothing
    // rather than inventing a number, which is the honest rendering of "not measured".
    mm: Option<&AlignStats>,
    // The fragment names `mm` was measured over. `None` when the caller measured nothing for
    // this contig, in which case no row is marked — the same honesty rule `mm` follows.
    measured: Option<&std::collections::HashSet<String>>,
    // Gene-label disagreement for this contig, and the per-fragment counts behind it. Threaded
    // in for the same reason `mm` is: the renderer must not be able to hold a second opinion
    // about a number the caller measured.
    flip: Option<&FlipStats>,
    // fragment name -> caller ordinal of the contig whose measured set holds it, over ALL of
    // the pair's contigs. Answers "who won it" for the rows this contig lost.
    winners: Option<&HashMap<String, usize>>,
    // `--second-pass` recruited fragment names for this PAIR; `None`/absent = flag off.
    recruited: Option<&std::collections::HashSet<String>>,
    // qname -> XC composition for recruited fragments (global; qnames are unique).
    recruited_comp: &HashMap<String, String>,
    // The pair's contigs (this one included, at `contig_idx`), for asking whether a mate that
    // fits this contig badly fits a sibling better. `None` when there are no siblings to ask
    // (breakend and named pileups).
    siblings: Option<&PairContigs>,
) -> Pileup {
    let seq = contig_seq;
    let jx = junction.map(|j| j as i64);
    let kpos = contig_kmer_pos(seq, k);
    let track = gene_track(
        seq,
        k,
        kmer_to_gene,
        unique_kmers,
        ga_idx,
        gb_idx,
        ref_kmers,
    );
    // A pair contig is assembled gene A first, so arm A is left of its junction. A breakend or
    // named contig is assembled from one gene's reads in whichever strand the assembly walked,
    // so its gene can sit on EITHER side; read the side off the gene track.
    let a_right = (role == "breakend" || role == "named") && gene_a_right(&track, junction);

    let align_mate = |mt: &ReadMeta| -> Option<(Mate, MateFit)> {
        // Fit the INSERT, not the whole read. `mt.seq` stays whole so the detail panel can show
        // it; everything measured or drawn goes through the clip.
        let f = fit_read(mt.clip.apply(&mt.seq), seq, &kpos, k)?;
        let fit = MateFit::of(&f, seq);
        let mid = f.start as f64 + f.aln.chars().count() as f64 / 2.0;
        let arm = if jx.is_none_or(|j| (mid < j as f64) != a_right) {
            'A'
        } else {
            'B'
        };
        let mate = Mate {
            start: f.start,
            aln: f.aln,
            ins: f.ins,
            clip_lead: f.clip_lead,
            clip_trail: f.clip_trail,
            orient: f.orient,
            mate: mt.mate,
            arm,
            fam: mt.xv,
            bam: BamAln {
                chrom: mt.chrom.clone(),
                pos: mt.pos,
                mapq: mt.mapq,
                cigar: mt.cigar.clone(),
                flag: mt.flag,
                mate_chrom: mt.mate_chrom.clone(),
                mate_pos: mt.mate_pos,
                tlen: mt.tlen,
                nm: mt.nm,
                sa: mt.sa.clone(),
            },
            readthrough: (!mt.clip.is_empty()).then(|| ReadThrough {
                insert: mt.clip.insert,
                lead: String::from_utf8_lossy(&mt.seq[..mt.clip.lead.min(mt.seq.len())])
                    .into_owned(),
                trail: String::from_utf8_lossy(
                    &mt.seq[mt.seq.len().saturating_sub(mt.clip.trail)..],
                )
                .into_owned(),
            }),
            fl: mt.fl.clone(),
            fits_better: None,
        };
        Some((mate, fit))
    };

    // Group the supporting reads into fragments by read name (both mates kept).
    let mut order: Vec<String> = Vec::new();
    let mut by_name: HashMap<String, Vec<&ReadMeta>> = HashMap::new();
    for r in reads {
        by_name
            .entry(r.name.clone())
            .or_insert_with(|| {
                order.push(r.name.clone());
                Vec::new()
            })
            .push(r);
    }
    let n_frag = order.len();

    let mut fragments: Vec<Fragment> = Vec::new();
    // Per fragment, parallel to `fragments`: each drawn mate's clipped read and its fit here.
    let mut frag_fits: Vec<Vec<(&[u8], MateFit)>> = Vec::new();
    let mut offtgt: Vec<OffTgt> = Vec::new();
    for name in &order {
        let mates = &by_name[name];
        let mut aln_mates: Vec<Mate> = Vec::new();
        let mut fits: Vec<(&[u8], MateFit)> = Vec::new();
        // Kept rather than counted. These are half of a real molecule and the panel used to
        // show a single read where a pair was clicked; `n_unaln` is now just this list's length.
        let mut unplaced: Vec<UnplacedMate> = Vec::new();
        for mt in mates {
            match align_mate(mt) {
                Some((a, fit)) => {
                    aln_mates.push(a);
                    fits.push((mt.clip.apply(&mt.seq), fit));
                }
                None => unplaced.push(UnplacedMate {
                    mate: mt.mate,
                    // Never fitted to the contig, so it is printed as sequenced, the frame `fl`
                    // and `seq` are both in, and needs no re-indexing here. (The evidence BAM's
                    // `FL` is in the stored frame: on a reverse-strand record it is this
                    // reversed.)
                    fl: mt.fl.clone(),
                    seq: String::from_utf8_lossy(&mt.seq).into_owned(),
                    // Over the WHOLE read as sequenced, so it lines up character for character with
                    // the sequence printed above it.
                    track: {
                        let mut t = gene_track(
                            &mt.seq,
                            k,
                            kmer_to_gene,
                            unique_kmers,
                            ga_idx,
                            gb_idx,
                            ref_kmers,
                        );
                        // `gene_track` yields one char per k-mer window, so it is `k - 1` short
                        // of the read. Those trailing bases begin no window.
                        if !t.is_empty() {
                            t.push_str(&".".repeat(k - 1));
                        }
                        t
                    },
                    fam: mt.xv,
                    bam: BamAln {
                        chrom: mt.chrom.clone(),
                        pos: mt.pos,
                        mapq: mt.mapq,
                        cigar: mt.cigar.clone(),
                        flag: mt.flag,
                        mate_chrom: mt.mate_chrom.clone(),
                        mate_pos: mt.mate_pos,
                        tlen: mt.tlen,
                        nm: mt.nm,
                        sa: mt.sa.clone(),
                    },
                }),
            }
        }
        let n_unaln = unplaced.len();
        if aln_mates.is_empty() {
            if offtgt.len() < MAX_OFFTGT {
                let m0 = mates[0];
                offtgt.push(OffTgt {
                    name: name.clone(),
                    chrom: m0.chrom.clone(),
                    pos: m0.pos,
                    nmate: mates.len(),
                });
            }
            continue;
        }
        let start = aln_mates.iter().map(|m| m.start).min().unwrap();
        let end = aln_mates
            .iter()
            .map(|m| m.start + m.aln.chars().count() as i64)
            .max()
            .unwrap();
        let mut arm_set: Vec<char> = aln_mates.iter().map(|m| m.arm).collect();
        arm_set.sort_unstable();
        arm_set.dedup();
        let arms: String = arm_set.iter().collect();
        let spans = jx.is_some_and(|j| start < j && end > j);
        let is_recruited = recruited.is_some_and(|s| s.contains(name.as_str()));
        let xc = is_recruited
            .then(|| recruited_comp.get(name.as_str()).cloned())
            .flatten();
        frag_fits.push(fits);
        fragments.push(Fragment {
            fits_better: None,
            recruited: is_recruited,
            xc,
            name: name.clone(),
            mates: aln_mates,
            start,
            end,
            spans,
            arms,
            n_unaln,
            unplaced,
            umi: mates.iter().find_map(|m| m.rx.clone()),
            xv: mates.iter().find_map(|m| m.xv),
            // Drawn here, but not part of what `mm` (and any later per-read measure) counted.
            // Two ways in: the fragment fits this contig but another one won it, or it is
            // marker-`Foreign` under `--marker-metrics`. The `marker` field below separates
            // them; a row with no marker and `unmeasured` set is one this contig lost.
            // A recruited fragment is legitimately outside every measured set — it was
            // never pass-1 evidence. Its own tint says what it is; marking it unmeasured
            // too would HIDE it behind the default toggle, defeating the disclosure.
            unmeasured: !is_recruited && measured.is_some_and(|s| !s.contains(name)),
            won_by: measured
                .is_some_and(|s| !s.contains(name))
                .then(|| winners.and_then(|w| w.get(name.as_str()).copied()))
                .flatten(),
            // Looked up, never recomputed: this is the caller's count for this fragment.
            flip_cols: flip.and_then(|f| f.per_frag.get(name.as_str()).cloned()),
            marker: marks.and_then(|mk| match mk.labels.get(name.as_str()) {
                Some(crate::fusion_markers::Label::Member) => Some("member"),
                Some(crate::fusion_markers::Label::Foreign) => Some("foreign"),
                // `Unknown`, or a fragment this contig did not win. Neither is dimmed, and
                // neither is worth a JSON field on every row.
                _ => None,
            }),
        });
    }
    // Which drawn mates fit a sibling contig better, over EVERY mate placed here (the test's
    // family), before the sort and the cap.
    if let Some(sib) = siblings {
        let placed: Vec<(&[u8], MateFit)> = frag_fits.iter().flatten().copied().collect();
        let mut marks = sib
            .fits_better_elsewhere(contig_idx, &placed, mm)
            .into_iter();
        for f in &mut fragments {
            for m in &mut f.mates {
                m.fits_better = marks.next().flatten();
            }
            f.fits_better = f.mates.iter().find_map(|m| m.fits_better);
        }
    }
    let n_fits_better = fragments.iter().filter(|f| f.fits_better.is_some()).count();
    // Sort by start ascending, then longer fragment first.
    fragments.sort_by(|a, b| {
        a.start
            .cmp(&b.start)
            .then((b.end - b.start).cmp(&(a.end - a.start)))
    });
    let n_frag_aligned = fragments.len();
    // Before the cap, or the count reports the cap rather than the contig.
    let n_unmeasured = fragments.iter().filter(|f| f.unmeasured).count();
    let fragments = drawn_fragments(fragments, MAX_ALIGNED);

    Pileup {
        pair: pair_label.to_string(),
        ga: ga_name.to_string(),
        gb: gb_name.to_string(),
        contig_idx,
        role: role.to_string(),
        junction,
        seq: String::from_utf8_lossy(seq).into_owned(),
        genetrack: track,
        a_right,
        n_frag,
        n_frag_aligned,
        n_offtgt_total: n_frag - n_frag_aligned,
        mm: mm.cloned().unwrap_or_default(),
        n_unmeasured,
        n_fits_better,
        flip: flip.cloned().unwrap_or_default(),
        marks: marks.map(|mk| MarkerCounts {
            n_marker: mk.markers.len(),
            member: mk.n_member,
            foreign: mk.n_foreign,
            unknown: mk.n_unknown,
        }),
        frags: fragments,
        offtgt,
        anatomy: None,
        join: None,
        path: None,
        edge_molecules: None,
        error_variant_of: None,
        error_variant_mm: None,
        jx_span: None,
    }
}

/// Whether gene A's k-mers (`A`/`a` in a [`gene_track`]) sit mostly right of `junction`.
fn gene_a_right(track: &str, junction: Option<usize>) -> bool {
    let Some(j) = junction else {
        return false;
    };
    let is_a = |c: &u8| matches!(c, b'A' | b'a');
    let t = track.as_bytes();
    let j = j.min(t.len());
    t[j..].iter().filter(|c| is_a(c)).count() > t[..j].iter().filter(|c| is_a(c)).count()
}

/// The join plot of junction contig `ci` of pair `pk` ([`crate::fusions::join_plot`]).
fn join_for<HS: std::hash::BuildHasher + Sync>(
    index: &FusionIndex<HS>,
    pk: (u32, u32),
    ci: usize,
    geometry: &crate::fusions::Geometry,
    orientations: &crate::fusions::Orientations,
    fasta: &mut Option<Option<crate::build_fusion_index::IndexedFasta>>,
) -> crate::fusions::join_plot::JoinPlot {
    use crate::fusions::join_plot::{
        join_plot, split_wide, GeneAt, JoinPlot, JOIN_HALF, JOIN_WIDE,
    };
    let gene = |g: u32| GeneAt {
        name: index.gene_names[g as usize].as_str(),
        chrom: index
            .gene_chroms
            .get(g as usize)
            .map(String::as_str)
            .unwrap_or(""),
        strand: index.gene_strands.get(g as usize).copied().unwrap_or('.'),
    };
    let (a, b) = (gene(pk.0), gene(pk.1));
    let geom = geometry.contig(pk, ci);
    match fasta {
        None => join_plot(&a, &b, &geom, orientations.pair(pk), None, JOIN_HALF),
        Some(None) => JoinPlot::none("the --reference FASTA could not be opened for this plot"),
        Some(Some(fa)) => {
            if !index.has_strand {
                return JoinPlot::none(
                    "the index carries no gene strands, so this contig's walls were not \
                     computed and there is no place to cut the join",
                );
            }
            // 1-based inclusive in, 0-based inclusive to the FASTA.
            let mut fetch = |chrom: &str, lo: i64, hi: i64| -> Option<Vec<u8>> {
                if lo < 1 || hi < lo {
                    return None;
                }
                fa.fetch(chrom, lo as usize - 1, hi as usize - 1).ok()
            };
            // The wide cut for the zoomed-out view; a gene too near a chromosome end for it
            // falls back to the plain window, which is all the main plot needs.
            let wide = join_plot(
                &a,
                &b,
                &geom,
                orientations.pair(pk),
                Some(&mut fetch),
                JOIN_WIDE,
            );
            if wide.why.is_none() {
                split_wide(wide, JOIN_HALF)
            } else {
                join_plot(
                    &a,
                    &b,
                    &geom,
                    orientations.pair(pk),
                    Some(&mut fetch),
                    JOIN_HALF,
                )
            }
        }
    }
}

/// Display-only anatomy for contigs of pair `pk` the caller did not decompose (`contigs`:
/// ordinal and sequence): [`crate::fusions::anatomy::decompose_all`] against the pair's windows,
/// each contig's equal copies placed by its own walls (`geometry`) as the caller places them,
/// then the same linking check the caller runs on an `A::B::A'` contig, on the same inputs (the
/// pair's reads and contigs, the contig's own agreement). Keyed by contig ordinal; `None` where
/// the windows could not be read. Empty without an open `--reference`.
#[allow(clippy::too_many_arguments)]
fn display_anatomies<'s, HS: std::hash::BuildHasher + Sync>(
    index: &FusionIndex<HS>,
    pk: (u32, u32),
    geometry: &crate::fusions::Geometry,
    contigs: impl Iterator<Item = (usize, &'s [u8])>,
    reads: &[ReadMeta],
    siblings: Option<&PairContigs>,
    mm: Option<&[AlignStats]>,
    k: usize,
    paths: &PathInputs,
    fasta: &mut Option<Option<crate::build_fusion_index::IndexedFasta>>,
) -> HashMap<usize, Option<crate::fusions::anatomy::Anatomy>> {
    let contigs: Vec<(usize, &[u8])> = contigs.collect();
    let Some(Some(fa)) = fasta.as_mut() else {
        return HashMap::new();
    };
    if contigs.is_empty() {
        return HashMap::new();
    }
    let seqs: Vec<&[u8]> = contigs.iter().map(|&(_, s)| s).collect();
    let walls: Vec<crate::fusions::anatomy::Anchors> = contigs
        .iter()
        .map(|&(ci, _)| {
            let g = geometry.contig(pk, ci);
            [g.wall_a, g.wall_b]
        })
        .collect();
    let got = crate::fusions::anatomy::decompose_all(
        fa,
        index,
        pk.0,
        pk.1,
        &seqs,
        k,
        paths.anatomy_pad,
        paths.gene_map,
        &walls,
    );
    contigs
        .iter()
        .zip(got)
        .map(|(&(ci, seq), a)| {
            let a = a.map(|mut a| {
                if let Some(sib) = siblings {
                    a.check_linking(
                        ci,
                        seq,
                        reads,
                        sib,
                        mm.and_then(|v| v.get(ci)),
                        k,
                        paths.library_fragment,
                    );
                }
                a
            });
            (ci, a)
        })
        .collect()
}

/// The genome-path plot of one contig ([`crate::fusions::path_plot`]): from the caller's anatomy
/// when it has one (`call`), else from the display-only one (`shown`), else the reason there is
/// neither.
fn path_for<HS: std::hash::BuildHasher + Sync>(
    call: Option<&crate::fusions::anatomy::Anatomy>,
    shown: Option<&Option<crate::fusions::anatomy::Anatomy>>,
    index: &FusionIndex<HS>,
    pk: (u32, u32),
    contig: &[u8],
    fasta: &mut Option<Option<crate::build_fusion_index::IndexedFasta>>,
) -> crate::fusions::path_plot::PathPlot {
    use crate::fusions::path_plot::{pair_path, PathPlot};
    let a = match (call, shown) {
        (Some(a), _) => Some((a, "call")),
        (None, Some(Some(a))) => Some((a, "display")),
        _ => None,
    };
    if let Some((a, source)) = a {
        return with_fetch(fasta, |f| pair_path(a, contig, pk.0, None, source, f));
    }
    let why = match fasta {
        None => {
            "this plot needs --reference: the contig's pieces are placed by matching its \
                 k-mers to the reference"
        }
        Some(None) => "the --reference FASTA could not be opened for this plot",
        Some(Some(_)) if !index.has_strand => {
            "the index carries no gene transcript coordinates, so the contig was not decomposed \
             against the genes' reference windows"
        }
        Some(Some(_)) => {
            "the genes' reference windows could not be read (a chromosome the reference does \
             not name), or the contig is shorter than one k-mer"
        }
    };
    let mut p = PathPlot::none("pair", why);
    p.len = contig.len();
    p
}

/// `f` with the reference as a [`crate::fusions::path_plot::Fetch`] (1-based inclusive), or
/// `None` without one.
fn with_fetch<T>(
    fasta: &mut Option<Option<crate::build_fusion_index::IndexedFasta>>,
    f: impl FnOnce(Option<crate::fusions::path_plot::Fetch>) -> T,
) -> T {
    match fasta {
        Some(Some(fa)) => {
            let mut fetch = |chrom: &str, lo: i64, hi: i64| -> Option<Vec<u8>> {
                if lo < 1 || hi < lo {
                    return None;
                }
                fa.fetch(chrom, lo as usize - 1, hi as usize - 1).ok()
            };
            f(Some(&mut fetch))
        }
        _ => f(None),
    }
}

/// `f` over a call's evidence reads as the edge counts read them: primary reads only, as
/// sequenced and read-through clipped (the insert, as the caller's placement reads it), the
/// fragment's name and its normalised UMI (the caller's molecule key). One rule for pair contigs
/// and bridge arms.
pub(crate) fn with_edge_reads<T>(
    reads: &[ReadMeta],
    f: impl FnOnce(&[crate::fusions::path_plot::EdgeRead]) -> T,
) -> T {
    let umis: Vec<String> = reads
        .iter()
        .map(|r| {
            r.rx.as_deref()
                .map(crate::fusion_junctions::normalise_umi)
                .unwrap_or_default()
        })
        .collect();
    let er: Vec<crate::fusions::path_plot::EdgeRead> = reads
        .iter()
        .zip(&umis)
        .filter(|(r, _)| r.flag & 0x900 == 0)
        .map(|(r, u)| crate::fusions::path_plot::EdgeRead {
            fragment: r.name.as_bytes(),
            umi: u.as_str(),
            seq: r.clip.apply(&r.seq),
        })
        .collect();
    f(&er)
}

/// One indexed gene's extent for the bridged and named paths.
fn gene_span<HS: std::hash::BuildHasher + Sync>(
    index: &FusionIndex<HS>,
    g: u32,
) -> Option<crate::fusions::path_plot::GeneSpan> {
    let gi = g as usize;
    Some(crate::fusions::path_plot::GeneSpan {
        name: index.gene_names.get(gi)?.clone(),
        chrom: index.gene_chroms.get(gi)?.clone(),
        start: *index.gene_tx_start.get(gi)? + 1,
        end: *index.gene_tx_end.get(gi)?,
    })
}

/// The genome paths of the calls with no contig of their own, by evidence key: each bridged
/// call (its two arms, in its 5'->3' order when the call row has one), and each named breakend.
fn call_paths<HS: std::hash::BuildHasher + Sync>(
    call_rows: &[crate::fusions::CallRow],
    align: &std::collections::BTreeMap<String, Vec<Pileup>>,
    bridges: &[BridgeEntry],
    named: &[NamedEntry],
    index: &FusionIndex<HS>,
    fasta: &mut Option<Option<crate::build_fusion_index::IndexedFasta>>,
) -> std::collections::BTreeMap<String, crate::fusions::path_plot::PathPlot> {
    use crate::fusions::path_plot::{bridged_path, named_path, NamedTail, PathPlot};
    let mut out = std::collections::BTreeMap::new();
    for br in bridges {
        let key = bridge_pileup_key(&br.id, &br.gene_a, &br.gene_b);
        let plot = match &br.arms {
            None => PathPlot::none(
                "bridged",
                "an arm of this bridge has no gene wall or no foreign placement to draw",
            ),
            Some([x, y]) => {
                let row = call_rows.iter().find(|r| {
                    r.bridge.as_ref().is_some_and(|b| b.id == br.id)
                        || r.bridge_ids.contains(&br.id)
                });
                let five = row
                    .filter(|r| r.partner_order == "5to3")
                    .map(|r| r.gene_a.as_str());
                let (first, second, order, swapped) = match five {
                    Some(g) if g == y.gene.name && g != x.gene.name => (y, x, "5to3", true),
                    Some(_) => (x, y, "5to3", false),
                    None => (x, y, "index", false),
                };
                let mut plot = with_fetch(fasta, |f| bridged_path([first, second], order, f));
                // Each junction window's edge support is its arm's: the arm pileups are in
                // canonical arm order (`contig_idx` 0, 1), the path in reading order.
                let arm = |ci: usize| {
                    align
                        .get(&key)
                        .and_then(|v| v.iter().find(|p| p.contig_idx == ci))
                        .and_then(|p| p.edge_molecules)
                };
                let (m0, m1) = if swapped {
                    (arm(1), arm(0))
                } else {
                    (arm(0), arm(1))
                };
                if let [j0, j1] = plot.junctions.as_mut_slice() {
                    j0.molecules = m0;
                    j1.molecules = m1;
                }
                plot
            }
        };
        out.insert(key, plot);
    }
    for n in named {
        let plot = match n.geo.as_ref().and_then(|g| {
            Some((
                g,
                gene_span(index, g.gene_idx)?,
                gene_span(index, g.partner_idx)?,
            ))
        }) {
            None => PathPlot::none("named", "this named breakend's genes are not in the index"),
            Some((g, gene, mut partner)) => {
                // The tail lies where it was named, whatever chromosome the index files the
                // partner under.
                if let Some((c, _)) = n.partner_locus.rsplit_once(':') {
                    partner.chrom = c.to_string();
                }
                let tail = NamedTail {
                    partner,
                    pos: g.p_pos,
                    strand: g.p_strand,
                    len: g.tail_len,
                };
                let (gene_first, order) = match g.gene_5p {
                    Some(f) => (f, "5to3"),
                    None => (true, "index"),
                };
                with_fetch(fasta, |f| {
                    named_path(
                        &gene,
                        g.wall,
                        g.wall_iv,
                        g.foreign_right,
                        &tail,
                        gene_first,
                        order,
                        f,
                    )
                })
            }
        };
        out.insert(n.key.clone(), plot);
    }
    out
}

/// Whether each inner piece of a PASS junction contig's path (the pieces a derivative's join
/// carries) occurs exactly anywhere else on the nuclear primary contigs (not chrM), either
/// strand: the
/// named-breakend certificate (`tail_cert::certify`) at margin 1, which asks exactly that. One
/// call, so the genome is scanned at most once. Display only; needs `--reference` and
/// `--reference-positions`, and is skipped (pieces left unchecked) without them or on error.
fn check_inner_uniqueness(
    align: &mut std::collections::BTreeMap<String, Vec<Pileup>>,
    paths: &PathInputs,
    reference: Option<&std::path::Path>,
) {
    use crate::fusions::path_plot;
    use crate::fusions::tail_cert::{certify, CertQuery, FastaGenome};
    let (Some(positions), Some(reference)) = (paths.positions, reference) else {
        return;
    };
    let mut slots: Vec<(String, usize, usize)> = Vec::new();
    let mut queries: Vec<CertQuery> = Vec::new();
    for (key, pileups) in align.iter() {
        for (pi, p) in pileups.iter().enumerate() {
            let Some(path) = p.path.as_ref().filter(|x| x.source == "call") else {
                continue;
            };
            for (_, i, s, chrom, pos, strand) in
                path_plot::inner_queries(&[(path, p.seq.as_bytes())])
            {
                slots.push((key.clone(), pi, i));
                queries.push(CertQuery {
                    s,
                    p_chrom: chrom,
                    p_pos: pos,
                    p_strand: strand,
                    margin: 1,
                });
            }
        }
    }
    if queries.is_empty() {
        return;
    }
    let verdicts = crate::build_fusion_index::IndexedFasta::open(reference).and_then(|fa| {
        let mut genome = FastaGenome {
            path: reference.to_path_buf(),
            fasta: fa,
            positions,
        };
        certify(&mut genome, &queries, paths.threads)
    });
    let verdicts = match verdicts {
        Ok(v) => v,
        Err(e) => {
            tracing::warn!(error = %e, "inner-piece uniqueness for the report's genome path not checked");
            return;
        }
    };
    for ((key, pi, i), v) in slots.into_iter().zip(verdicts) {
        let label = path_plot::copies_label(&v);
        if let Some(x) = align
            .get_mut(&key)
            .and_then(|v| v.get_mut(pi))
            .and_then(|p| p.path.as_mut())
            .and_then(|p| p.pieces.get_mut(i))
        {
            x.copies = Some(label);
        }
    }
}

/// Give every genome-path plot its transcripts and collect what they share: one pass over
/// `--gene-annotation` for the genes the pieces name and the genes in the other pieces' context
/// windows, the `--cytobands` rows and `.fai` lengths of the chromosomes drawn. An annotation or
/// band file that cannot be read leaves the plots without it (logged), never fails the report.
fn finish_paths(
    align: &mut std::collections::BTreeMap<String, Vec<Pileup>>,
    g: &mut crate::fusions::path_plot::GenomeModels,
    paths: &PathInputs,
    fasta: &Option<Option<crate::build_fusion_index::IndexedFasta>>,
    reference: Option<&std::path::Path>,
) {
    use crate::fusions::path_plot;
    check_inner_uniqueness(align, paths, reference);
    let mut calls = std::mem::take(&mut g.calls);
    let mut plots: Vec<&mut path_plot::PathPlot> = align
        .values_mut()
        .flat_map(|v| v.iter_mut())
        .filter_map(|p| p.path.as_mut())
        .chain(calls.values_mut())
        .collect();
    let view: Vec<&path_plot::PathPlot> = plots.iter().map(|p| &**p).collect();
    let (genes, windows) = path_plot::needs(&view);
    let chroms = path_plot::needed_chroms(&view);
    let txs = match paths.gene_annotation {
        Some(ann) if !genes.is_empty() || !windows.is_empty() => {
            let keep = |gene: &str, c: &str, s: usize, e: usize| {
                genes.contains(&(gene.to_string(), c.to_string()))
                    || windows.get(c).is_some_and(|v| {
                        v.iter().any(|&(lo, hi)| (s as i64) < hi && e as i64 >= lo)
                    })
            };
            crate::build_fusion_index::parse_transcripts(ann, &keep).unwrap_or_else(|e| {
                tracing::warn!(error = %e, "gene models for the report's genome path not read");
                Vec::new()
            })
        }
        _ => Vec::new(),
    };
    let bands = match paths.cytobands {
        Some(p) if !chroms.is_empty() => {
            path_plot::load_cytobands(p, &chroms).unwrap_or_else(|e| {
                tracing::warn!(error = %e, "cytobands for the report's genome path not read");
                HashMap::new()
            })
        }
        _ => HashMap::new(),
    };
    let chrom_lens: HashMap<String, u64> = match fasta {
        Some(Some(fa)) => fa
            .contigs()
            .into_iter()
            .filter(|(c, _)| chroms.contains(c))
            .map(|(c, n)| (c, n as u64))
            .collect(),
        _ => HashMap::new(),
    };
    let name = |p: &std::path::Path| {
        p.file_name()
            .map(|n| n.to_string_lossy().into_owned())
            .unwrap_or_else(|| p.display().to_string())
    };
    g.annotation = paths.gene_annotation.map(name);
    g.cytobands = paths.cytobands.map(name);
    let assembly = match fasta {
        Some(Some(fa)) => path_plot::assembly_name(&fa.contigs()),
        _ => None,
    };
    let mane = paths
        .mane_summary
        .and_then(|p| match path_plot::Mane::load(p) {
            Ok(m) => Some(m),
            Err(e) => {
                tracing::warn!(error = %e, "MANE summary for the report's genome path not read");
                None
            }
        });
    if let (Some(p), Some(m)) = (paths.mane_summary, mane.as_ref()) {
        g.mane = Some((name(p), m.release.clone()));
    }
    path_plot::finish(&mut plots, &txs, &chrom_lens, &bands, mane.as_ref(), g);
    drop(plots);
    // Each call's implied derivatives: a pair call's from its PASS junction contigs (the ones
    // the caller decomposed), a bridged or named call's from its one path.
    for (key, pileups) in align.iter() {
        let paths: Vec<(Option<usize>, &path_plot::PathPlot)> = pileups
            .iter()
            .filter_map(|p| Some((Some(p.contig_idx), p.path.as_ref()?)))
            .filter(|(_, p)| p.why.is_none() && p.source == "call")
            .collect();
        if let Some(d) = path_plot::derivatives(&paths, &chrom_lens, &bands, assembly) {
            g.derivs.insert(key.clone(), d);
        }
    }
    for (key, p) in &calls {
        if p.why.is_none() {
            if let Some(d) = path_plot::derivatives(&[(None, p)], &chrom_lens, &bands, assembly) {
                g.derivs.insert(key.clone(), d);
            }
        }
    }
    g.calls = calls;
}

/// JSON made safe to embed in a `<script>` element. A `<` can occur only inside a JSON string,
/// where `\u003c` means the same character, so no `</script>` or `<!--` in any value (a read
/// name, a sample ID, a path in the command line) can end the script or open a comment and blank
/// the page. The parsed value is unchanged.
fn script_safe_json(json: String) -> String {
    if json.contains('<') {
        json.replace('<', "\\u003c")
    } else {
        json
    }
}

/// Inject the `Report` into the embedded template, returning the self-contained HTML.
pub fn render_html(report: &Report) -> Result<String> {
    const TEMPLATE: &str = include_str!("fusion_report_template.html");
    let json =
        script_safe_json(serde_json::to_string(report).context("serialising fusion report JSON")?);
    let payload = format!("const REPORT = {json};");
    // The sample in the page title, so a browser tab, a saved PDF or a printout carries it.
    let title = format!(
        "<title>Kintsugi fusion report — {}</title>",
        html_escape(&report.sample)
    );
    Ok(TEMPLATE
        .replacen("<title>Kintsugi — sample fusion report</title>", &title, 1)
        .replacen("/*__REPORT_DATA__*/", &payload, 1))
}

/// Build and write the self-contained single-sample HTML report (`--fusion-html-report`).
/// Emit-only: assembled from the finished call set, the de-novo junction contigs, and the
/// supporting reads captured in the second BAM pass. Never alters a `filter` tag.
#[allow(clippy::too_many_arguments)]
pub(crate) fn write_fusion_html_report<HS: std::hash::BuildHasher + Sync>(
    path: &std::path::Path,
    // The run's `--sample-id`. Not read off the first record: with no pair-path candidate there
    // is no record, and a report whose only calls are bridged or named read "Kintsugi fusions —"
    // with no sample.
    sample_id: &str,
    // `FusionsArgs::provenance`: every verdict-affecting parameter as resolved, and the inputs.
    provenance: &[(String, String)],
    // `--index`, for its size and the builder version recorded in its `meta` table.
    index_path: &std::path::Path,
    // The unified call rows the calls TSV and parquet are written from: the calls of record,
    // and each pair row's final gene order and call verdict.
    call_rows: &[crate::fusions::CallRow],
    records: &[FusionRecord],
    // Per pair, its breakpoints TSV rows: one per listed junction, the representative first.
    breakpoint_stats: &HashMap<String, Vec<BreakpointStats>>,
    contig_reads: &HashMap<(u32, u32), Vec<crate::fusions::AsmRead>>,
    report_reads: &HashMap<(u32, u32), Vec<ReadMeta>>,
    // Per-contig evidence and read-vs-contig agreement, MEASURED ONCE by the caller and
    // handed over. This function used to re-derive both from `prebuilt` + `contig_reads` +
    // `report_reads` — the same inputs, the same formulas, a second time — which is how the
    // report came to disagree with the contigs FASTA about a contig's verdict. Indexed by
    // position in `prebuilt[pk]`, so `contig_ev[pk][i]` and `contig_mm[pk][i]` describe
    // `prebuilt[pk][i]`.
    contig_ev: &HashMap<(u32, u32), Vec<crate::fusions::ContigEvidence>>,
    contig_mm: &HashMap<(u32, u32), Vec<AlignStats>>,
    // WHICH fragments each `contig_mm` entry was measured over, by name, recorded by the caller
    // in the same pass that measured them. Indexed the same way.
    //
    // The pileup draws every fragment that fits the contig; the caller measures only the ones
    // this contig won under `assign_reads_to_contigs`, minus the marker-excluded. Those two
    // sets are not the same and never were, which left a panel of rows sitting under a header
    // reading `over 4 read(s)` with nothing marking the four. Any per-read measure defined on
    // the caller's set — a flip count, next — is uncheckable against the panel until a reader
    // can see which rows it covers.
    contig_measured: &HashMap<(u32, u32), Vec<std::collections::HashSet<String>>>,
    // Gene-label disagreement per contig. Indexed like `contig_mm`, but NOT scoped like it:
    // measured over every read that places on the contig, including the ones a sibling won.
    // A fragment marked `unmeasured` can therefore still carry flips -- that combination is the
    // interesting one, not a contradiction.
    contig_flips: &HashMap<(u32, u32), Vec<FlipStats>>,
    // Fragment labels per contig, measured once by the caller alongside `contig_ev`. Indexed
    // the same way: `contig_marks[pk][i]` describes `prebuilt[pk][i]`.
    contig_marks: &HashMap<(u32, u32), Vec<crate::fusions::ContigMarkers>>,
    // `--marker-metrics`. Needed for two things that must agree with the caller: which
    // fragments `Pileup::mm` scores, and whether the pileup may claim a dimmed fragment was
    // excluded. Labels exist whenever `--reference-kmers` was given, but they only CHANGE a
    // metric when this is on — so the report has to know the flag, not merely the labels.
    marker_metrics: bool,
    // Junction-level calls, merged once by the caller and shared with breakpoint attribution.
    //
    // Sides are in PAIR-KEY order, NOT the biological 5'->3' order — `bp_a` belongs to
    // `pair_key.0`. Each junction row is put in its OWN junction's order at DISPLAY
    // (`orientations.frame`), exactly as `write_fusion_junction_calls` does. Computing them
    // in another order instead gives the same rendered result by a second route, and that
    // second route is the one that drifts.
    junctions_by_pair: &HashMap<(u32, u32), Vec<crate::fusion_junctions::JunctionCall>>,
    // The caller's own verdict for each of those junctions (`judge_junctions`), in the same
    // order: what the junction TSV writes and the pair verdicts roll up. The junction rows read
    // these rather than judging the contigs again.
    junction_verdicts: &HashMap<(u32, u32), Vec<crate::fusions::filters::JunctionVerdict>>,
    // Each pair's listed junctions, by index into `junctions_by_pair[pk]`: every junction past
    // the junction gate, the representative junction first
    // (`fusions::assemble::representative_junction`), then strongest first. The breakpoints TSV
    // has one row per listed junction, and the call card lists the same. Chosen once by the
    // caller.
    listed_junctions: &HashMap<(u32, u32), Vec<usize>>,
    // Each junction's VCF event (`J<n>`, `fusions::vcf::junction_events`), for the card's labels.
    junction_events: &HashMap<((u32, u32), usize), String>,
    // Each junction's own 5'->3' orientation, from its contig's sequence: for the junction rows'
    // 5' gene and the call cards' reciprocal flag.
    orientations: &crate::fusions::Orientations,
    // Each junction contig's walls and run strands (`contig_geometry`), and `--reference`: the
    // join plot's cut points and the windows it cuts. Display only.
    geometry: &crate::fusions::Geometry,
    reference: Option<&std::path::Path>,
    // Contigs assembled once up front. The report used to rebuild them from
    // `contig_reads`; it still needs those reads for the read-vs-contig pileup.
    // Named `prebuilt` because this function already has a local `assembled`
    // cache holding a different, rendered shape.
    prebuilt: &HashMap<(u32, u32), Vec<crate::fusion_assembly::FusionContig>>,
    index: &FusionIndex<HS>,
    k: usize,
    min_junction_spanning_molecules: u32,
    contig_params: &crate::fusions::filters::ContigFilterParams,
    // Optional genome k-mer membership, so the contig track can mark sequence that occurs in
    // no reference locus at all. `None` when --reference-kmers was not given, and the track
    // then carries no `C` — which the legend must distinguish from "checked, none found".
    ref_kmers: Option<&crate::reference_kmers::ReferenceKmers>,
    // `--reference` contig anatomy keyed (pair_key, CONTIG ordinal) — already reduced from
    // the per-junction map by the caller, so the report keys it exactly like every other
    // per-contig input above. Empty without a reference.
    anatomy: &HashMap<((u32, u32), usize), crate::fusions::anatomy::Anatomy>,
    // The genome-path plot's annotation and window pad (display only).
    paths: PathInputs,
    // `--report-pileup-min-fragments`: near-floor candidates below this render no pileup
    // (emit-only; see `embeds_pileup`).
    pileup_min_fragments_arg: u32,
    // qname -> XC composition for recruited fragments; empty with the flag off.
    recruited_comp: &HashMap<String, String>,
    // `--second-pass` recruited fragment names per pair; empty with the flag off.
    recruited: &HashMap<(u32, u32), std::collections::HashSet<String>>,
    // `--breakends` report rows (breakend table + bridge diagram); empty when off.
    breakend_entries: Vec<BreakendEntry>,
    bridge_entries: Vec<BridgeEntry>,
    // Per-bridge arm pileups and per-named-call pileups (`breakends::evidence_pileups`: display
    // key → pileups), merged into `align` so their reads render like any other call's.
    evidence_pileups: Vec<(String, Vec<Pileup>)>,
    // The Sample QC section's numbers.
    qc: ReportQc,
    // `--breakend-names` calls; empty when off.
    named_entries: Vec<NamedEntry>,
) -> Result<()> {
    let support_floor = contig_params.min_fragments as usize;

    let unique_kmers = index.unique_kmers.as_ref();
    let gname = |gi: u32| index.gene_names[gi as usize].as_str();
    let row_by_pk: HashMap<(u32, u32), &crate::fusions::CallRow> =
        call_rows.iter().map(|r| (r.pair_key, r)).collect();

    // All of a pair's contigs the report can show (junction-first, then longest; index 0 is the
    // dominant pick) + the max assembled length (the `contig_len` column). A pair routinely
    // assembles several contigs — a bridged junction plus the two arms — so the pileup carries
    // them all and the UI switches between them, rather than surfacing only the dominant one.
    struct RContig {
        idx: usize,
        seq: Vec<u8>,
        junction: Option<usize>,
        role: &'static str,
    }
    // Per pair: its report contigs, the max assembled length (`contig_len`), and the
    // read-vs-contig agreement on the DOMINANT contig (index 0) — computed here rather than in
    // the pileup loop because a `Call` row exists for every record while pileups are built only
    // for `selected` ones.
    // The join plot's reference, opened once (`None`: no `--reference`; `Some(None)`: it would
    // not open, which the plot reports rather than failing the report).
    let mut join_fasta: Option<Option<crate::build_fusion_index::IndexedFasta>> =
        reference.map(|p| crate::build_fusion_index::IndexedFasta::open(p).ok());
    let mut assembled: HashMap<(u32, u32), (Vec<RContig>, i64, AlignStats)> = HashMap::new();
    // Per pair, indexed by contig ordinal: the longer sibling each contig is an error copy of
    // (`error_variant_parents`). Display only.
    let mut variants_by_pair: HashMap<(u32, u32), Vec<Option<(usize, usize)>>> = HashMap::new();
    const MAX_REPORT_CONTIGS: usize = 8;
    // The contig ordinals that represent a junction whose own verdict passes: always among the
    // report's contigs for their pair, so a call's evidence view can open on its passing contig
    // however many longer contigs the pair assembled.
    let pass_reps = |pk: &(u32, u32)| -> std::collections::HashSet<usize> {
        let vs = junction_verdicts.get(pk);
        junctions_by_pair
            .get(pk)
            .map(|jcs| {
                jcs.iter()
                    .enumerate()
                    .filter(|(ji, _)| vs.and_then(|v| v.get(*ji)).is_some_and(|v| v.pass()))
                    .map(|(_, jc)| jc.contig_idx)
                    .collect()
            })
            .unwrap_or_default()
    };
    // Per pair: its listed junctions for the call card, in listed order.
    let mut pass_junction: HashMap<(u32, u32), Vec<PassJunction>> = HashMap::new();

    let mut calls: Vec<Call> = Vec::with_capacity(records.len());
    // One row per assembled contig — the metric explorer's points. Built inside the
    // per-pair assembly block below, so each pair contributes exactly once.
    let mut contig_points: Vec<ContigPoint> = Vec::new();
    // Per pair, its contigs of at least k bases before the cap (C7-074).
    let mut pair_contigs_assembled: std::collections::BTreeMap<String, usize> =
        std::collections::BTreeMap::new();
    let mut align: std::collections::BTreeMap<String, Vec<Pileup>> = Default::default();
    let mut junctions: Vec<JunctionEntry> = Vec::new();
    let min_span = min_junction_spanning_molecules;
    // Diagnostic only (see `Meta::n_junction_gated`): PASS pair-path candidates none of whose
    // junctions reaches --min-junction-spanning-molecules. They stay PASS, as in the calls TSV.
    let mut n_junction_gated = 0usize;

    for r in records.iter() {
        let pk = r.pair_key;
        // Pileups only for PASS calls and near-floor candidates: `embeds_pileup`.
        let call_is_pass = r.is_pass() || row_by_pk.get(&pk).is_some_and(|w| w.filter == "PASS");
        let best_independent = contig_ev.get(&pk).and_then(|v| {
            v.iter()
                .filter(|e| e.n_span.is_some())
                .map(|e| e.independent())
                .max()
        });
        let selected = embeds_pileup(
            call_is_pass,
            best_independent,
            support_floor,
            r.supporting_fragments,
            pileup_min_fragments_arg,
        );

        // Assemble (once per pair) before building the row, so contig_len is populated for EVERY
        // call — matching the --fusion-contigs-output column, which assembles every pair (a
        // 1-read fragment can still carry several records → a real arm contig). Assemble from the
        // SAME all-records set that output uses (mates + split alignments add real bases at the
        // junction), not the primary-only pileup reads, so the report's contig is byte-identical
        // to the emitted FASTA.
        if let std::collections::hash_map::Entry::Vacant(assembled_entry) = assembled.entry(pk) {
            if contig_reads.contains_key(&pk) {
                use crate::fusion_assembly::KmerGene;
                let no_contigs: Vec<crate::fusion_assembly::FusionContig> = Vec::new();
                let contigs = prebuilt.get(&pk).unwrap_or(&no_contigs).clone();
                let max_len = contigs.iter().map(|c| c.seq.len()).max().unwrap_or(0) as i64;
                let variants = error_variant_parents(
                    &contigs.iter().map(|c| c.seq.as_slice()).collect::<Vec<_>>(),
                    k,
                    &pass_reps(&pk),
                );
                // Junction contigs first (longest), then the rest (longest), lowest ordinal on a
                // tie — so index 0 is the dominant pick (identical to the historical single view).
                // Within each, error copies of a sibling go last: they take a pileup slot only
                // when the real contigs leave one.
                let mut order: Vec<usize> = (0..contigs.len())
                    .filter(|&i| contigs[i].seq.len() >= k)
                    .collect();
                order.sort_by(|&a, &b| {
                    let (ja, jb) = (
                        contigs[a].junction_pos.is_some(),
                        contigs[b].junction_pos.is_some(),
                    );
                    jb.cmp(&ja)
                        .then(variants[a].is_some().cmp(&variants[b].is_some()))
                        .then(contigs[b].seq.len().cmp(&contigs[a].seq.len()))
                        .then(a.cmp(&b))
                });
                let n_assembled = order.len();
                // Capped, but never at the cost of a contig that represents a passing junction.
                if order.len() > MAX_REPORT_CONTIGS {
                    let keep = pass_reps(&pk);
                    let mut kept: Vec<usize> =
                        order.iter().copied().filter(|i| keep.contains(i)).collect();
                    for &i in &order {
                        if kept.len() >= MAX_REPORT_CONTIGS.max(keep.len()) {
                            break;
                        }
                        if !kept.contains(&i) {
                            kept.push(i);
                        }
                    }
                    order.retain(|i| kept.contains(i));
                }
                let list: Vec<RContig> = order
                    .into_iter()
                    .map(|i| {
                        let c = &contigs[i];
                        let n_a = c.kmer_genes.iter().filter(|&&g| g == KmerGene::A).count();
                        let n_b = c.kmer_genes.iter().filter(|&&g| g == KmerGene::B).count();
                        RContig {
                            idx: i,
                            seq: c.seq.clone(),
                            junction: c.junction_pos,
                            role: contig_role(n_a, n_b, c.junction_pos.is_some()),
                        }
                    })
                    .collect();
                // Agreement on the dominant contig, scored over the ASSEMBLY read set (the
                // same set `Pileup::mm` and the contig_mm_* TSV columns use) — so the call row
                // and the rendered pileup report the same numbers. Not "the primary reads the
                // pileup draws": mm_reads counts placed RECORDS, not independent fragments.
                let dom_mm = list
                    .first()
                    .and_then(|rc| contig_mm.get(&pk).and_then(|v| v.get(rc.idx)))
                    .cloned()
                    .unwrap_or_default();

                // ---- metric-explorer points: one per contig, measured on that contig ----
                //
                // EVERY junction-role contig gets a point, with no truncation. Those are the
                // fusion claims and the unit the benchmark scores, so the explorer must not
                // hide one — a scored contig missing from the plot is a silent disagreement
                // between what is measured and what is looked at. Non-junction contigs (arms,
                // homology, off-target) are capped, since a fragmented pair can produce
                // dozens and they make no fusion claim.
                let (na_p, nb_p) = (gname(pk.0).to_string(), gname(pk.1).to_string());
                let pair_p = if na_p <= nb_p {
                    format!("{na_p}::{nb_p}")
                } else {
                    format!("{nb_p}::{na_p}")
                };
                pair_contigs_assembled.insert(pair_p.clone(), n_assembled);
                // Still needed for `n_placed` — molecules placing ANYWHERE on the contig, which
                // is a report-only denominator and not part of `ContigEvidence`.
                let empty_rd: Vec<ReadMeta> = Vec::new();
                let rd_all = report_reads.get(&pk).unwrap_or(&empty_rd);
                for (i, c) in contigs.iter().enumerate() {
                    if c.seq.len() < k {
                        continue;
                    }
                    let n_a = c.kmer_genes.iter().filter(|&&g| g == KmerGene::A).count();
                    let n_b = c.kmer_genes.iter().filter(|&&g| g == KmerGene::B).count();
                    let role = contig_role(n_a, n_b, c.junction_pos.is_some());
                    // Emit a row for every contig the PILEUP can show, plus every junction
                    // contig. The pileup selects top-N junction-first-then-longest while an
                    // index-order cap here would select a different set — so a pileup contig
                    // could have no row, and its drill-down would silently show no verdict.
                    // Keying off `list` makes the join total by construction rather than by
                    // the two rules happening to agree.
                    if role != "junction" && !list.iter().any(|rc| rc.idx == i) {
                        continue;
                    }
                    // THE measurements, looked up — not measured again. `ContigEvidence` is
                    // the caller's single membership pass over this contig's spanning
                    // molecules, so the coherent and deduplicated counts here are fractions
                    // OF the same n_span the FASTA and the junction gate were judged on.
                    let ev = contig_ev
                        .get(&pk)
                        .and_then(|v| v.get(i))
                        .copied()
                        .unwrap_or_default();
                    let mm = contig_mm
                        .get(&pk)
                        .and_then(|v| v.get(i))
                        .cloned()
                        .unwrap_or_default();
                    let n_span = ev.n_span.map(|n| n as i64);
                    let n_coherent_n = ev.n_coherent as i64;
                    let (n_footprints, n_starts) = (ev.n_footprints, ev.n_starts);
                    // Molecules placing anywhere on the contig — the denominator that makes
                    // n_span readable.
                    let kpos = contig_kmer_pos(&c.seq, k);
                    let mut placed: std::collections::HashSet<&str> =
                        std::collections::HashSet::new();
                    for rm in rd_all {
                        if let Some(p) = place_detailed(rm.clip.apply(&rm.seq), &kpos, k) {
                            if p.votes >= crate::fusion_junctions::MIN_SPANNING_ANCHOR_KMERS {
                                placed.insert(rm.name.as_str());
                            }
                        }
                    }
                    // The CONTIG views' verdict (the explorer point, the contig table, the
                    // pileup), computed once here for every contig, arms included: the same
                    // function on the caller's own measurements, as the contigs FASTA header's
                    // verdict. The junction rows do not read it: they carry the caller's
                    // junction verdicts, as the junction TSV does.
                    //
                    // Through `for_contig`, NOT field by field — which is what makes that true of
                    // the CALLER too, and not only of the panels. This site used to assemble the
                    // struct by hand and read `n_footprints` where the caller reads
                    // `independent()`, so the report passed contigs the caller rejected —
                    // exactly the ones `independent()` exists to catch. Agreement across the report was never
                    // the hard part; agreement with the verdict the FASTA and the TSV carry is.
                    let verdict = crate::fusions::filters::contig_verdict(
                        &crate::fusions::filters::ContigMetrics::for_contig(
                            &ev,
                            c.junction_pos.is_some(),
                            mm.rate,
                        ),
                        contig_params,
                    )
                    .to_string();
                    contig_points.push(ContigPoint {
                        pair: pair_p.clone(),
                        gene_a: na_p.clone(),
                        gene_b: nb_p.clone(),
                        contig_idx: i,
                        role: role.to_string(),
                        len: c.seq.len() as i64,
                        // In the contig as written, as the FASTA (audit 7 C7-062).
                        junction: c.junction_pos.map(|j| {
                            crate::fusions::frame::ContigFrame::new(
                                geometry.contig(pk, i).five_prime,
                                c.seq.len(),
                            )
                            .junction(&c.kmer_genes, j) as i64
                        }),
                        n_span,
                        n_span_dedup: ev.n_dedup.map(|d| d as i64),
                        n_span_foreign: ev.n_span_foreign as i64,
                        n_no_umi: ev.n_no_umi as i64,
                        n_recruited: ev.n_recruited as i64,
                        error_variant_of: variants[i].map(|v| v.0),
                        error_variant_mm: variants[i].map(|v| v.1),
                        n_recruit_starts: (ev.n_recruited > 0)
                            .then_some(ev.n_recruit_starts as i64),
                        n_independent: ev.n_span.map(|_| ev.independent() as i64),
                        dup_ratio: ev.dup_ratio,
                        n_coherent: n_coherent_n,
                        n_placed: placed.len() as i64,
                        kmers_a: n_a as i64,
                        kmers_b: n_b as i64,
                        run_a: ev.run_a as i64,
                        run_b: ev.run_b as i64,
                        n_footprints: n_footprints as i64,
                        n_starts: n_starts as i64,
                        n_umis: ev.n_umis.map(|n| n as i64),
                        min_kmer_cov: c.min_coverage as i64,
                        n_isoforms: junctions_by_pair
                            .get(&pk)
                            .map(|v| v.len() as i64)
                            .unwrap_or(0),
                        // Breakpoint stats are computed per JUNCTION CALL, so they reach
                        // the contig that represents one. A merged call's other contigs
                        // are the same junction assembled twice; a contig representing no
                        // call has none, which is absent rather than zero.
                        mm_rate: mm.rate,
                        mm_conc: mm.conc,
                        mm_hot: mm.n_hot_cols as i64,
                        mm_reads: mm.n_reads as i64,
                        contig_filter: verdict,
                    });
                }

                assembled_entry.insert((list, max_len, dom_mm));
                variants_by_pair.insert(pk, variants.clone());
            }
        }

        // Sorted gene-name pair (the template's stable key across 5'→3' reordering).
        let pair = sorted_pair_label(gname(pk.0), gname(pk.1));

        // Junction-level calls for this pair: inherit the pair verdict + the per-junction gate.
        //
        // `junction_gated` records, for the CALL, whether the pair is PASS at pair level yet no
        // junction cleared the gate. Without it the junction gate reached the report in exactly
        // one place — this table's `pass` column — while the KPI row, the all-calls table, the
        // metric explorer and the pileup all kept showing the pair verdict. A call the gate
        // removes therefore still read as PASS everywhere a reader actually looks.
        let mut n_junctions = 0usize;
        let mut n_junctions_passing = 0usize;
        let ((gene0, chrom0), (gene1, chrom1)) = r.pair_key_sides();
        if let Some(jcs) = junctions_by_pair.get(&pk) {
            let vs = junction_verdicts.get(&pk);
            for (ji, jc) in jcs.iter().enumerate() {
                // The junction's OWN verdict, the caller's, exactly as the junction TSV writes
                // it — NOT the pair rollup, and not judged again here. Inheriting the pair
                // verdict let a rejected isoform render a green pass pill beside its own
                // `lowfrag` verdict whenever a sibling junction carried the pair; re-judging the
                // contig let the report and the junction TSV disagree about which junctions pass.
                let v = vs.and_then(|vs| vs.get(ji));
                let self_pass = crate::fusions::own_pass(vs, ji);
                let pass =
                    crate::fusion_junctions::junction_passes(self_pass, jc.n_independent, min_span);
                n_junctions += 1;
                n_junctions_passing += usize::from(pass);
                let n_independent = contig_ev
                    .get(&pk)
                    .and_then(|v| v.get(jc.contig_idx))
                    .filter(|e| e.n_span.is_some())
                    .map(|e| e.independent());
                // `jc` is in pair-key side order; every field below is in THIS junction's own
                // 5'->3' order, the same `JunctionFrame` `write_fusion_junction_calls` uses, so
                // the report and the junction TSV name the same gene first and put a breakpoint
                // on the same arm. Never the call's order (F-053).
                let fr = orientations.frame(pk, ji);
                let (gene_a, gene_b) = fr.order(gene0, gene1);
                let (chrom_a, chrom_b) = fr.order(chrom0, chrom1);
                let (bp_a, bp_b) = fr.order(jc.bp_a, jc.bp_b);
                let five_prime = fr.oriented().then(|| gene_a.to_string());
                // The card's junctions: the pair's listed junctions (every one past the junction
                // gate, the representative first; on a PASS call none of whose junctions clears
                // the gate, the representative alone), as the breakpoints TSV lists them (audit 6
                // C6-023). Placed in listed order below.
                let listed = listed_junctions.get(&pk);
                let rank = listed.and_then(|l| l.iter().position(|&x| x == ji));
                if let (true, true, Some(rank)) = (r.is_pass(), pass || self_pass, rank) {
                    let cand = PassJunction {
                        event: junction_events.get(&(pk, ji)).cloned(),
                        isoform: jc.isoform_idx,
                        representative: rank == 0,
                        contig_idx: jc.contig_idx,
                        n_independent: n_independent.unwrap_or(0),
                        n_spanning: jc.n_spanning,
                        gene_a: gene_a.to_string(),
                        chrom_a: chrom_a.to_string(),
                        bp_a,
                        gene_b: gene_b.to_string(),
                        chrom_b: chrom_b.to_string(),
                        bp_b,
                        panel_unique_arm: jc.panel_unique_arm.filter(|f| f[0] || f[1]).map(|f| {
                            let (x, y) = fr.order(f[0], f[1]);
                            crate::fusion_junctions::panel_unique_label(
                                Some([x, y]),
                                [gene_a, gene_b],
                            )
                        }),
                        junction_pass: pass,
                    };
                    let card = pass_junction.entry(pk).or_default();
                    card.push(cand);
                    // Listed order: the representative first, then strongest first.
                    let order = |c: &PassJunction| {
                        listed
                            .and_then(|l| {
                                l.iter().position(|&x| {
                                    jcs.get(x).is_some_and(|j| j.contig_idx == c.contig_idx)
                                })
                            })
                            .unwrap_or(usize::MAX)
                    };
                    card.sort_by_key(order);
                }
                junctions.push(JunctionEntry {
                    pair: pair.clone(),
                    gene_a: gene_a.to_string(),
                    gene_b: gene_b.to_string(),
                    isoform: jc.isoform_idx,
                    n_isoforms: jc.n_isoforms,
                    contig_idx: jc.contig_idx,
                    // In the contig as written, as the junction TSV (audit 7 C7-062).
                    junction: {
                        let cf = fr.contig_frame(jc.contig_len);
                        prebuilt
                            .get(&pk)
                            .and_then(|v| v.get(jc.contig_idx))
                            .map_or(cf.boundary(jc.junction), |ct| {
                                cf.junction(&ct.kmer_genes, jc.junction)
                            })
                    },
                    n_spanning: jc.n_spanning,
                    n_contigs_merged: jc.n_contigs_merged,
                    supporting_fragments: r.supporting_fragments,
                    // The junction TSV's `junction_filter`: `NA` where the caller judged no
                    // junction (it judges every junction of every record, so in practice never).
                    contig_filter: v.map(|v| v.filter()).unwrap_or_else(|| "NA".to_string()),
                    filter: r.primary_filter().to_string(),
                    filter_reasons: r.secondary_filters(),
                    pass,
                    n_independent,
                    five_prime,
                    contig_strand: fr.contig_strand(),
                    chrom_a: chrom_a.to_string(),
                    bp_a,
                    chrom_b: chrom_b.to_string(),
                    bp_b,
                });
            }
        }

        // Per-arm modal breakpoints, keyed by gene name: one set per breakpoints TSV row.
        let bp_of = |s: &BreakpointStats| {
            let mut bp: std::collections::BTreeMap<String, Bp> = Default::default();
            bp.insert(
                index.gene_names[s.gene_a_idx as usize].clone(),
                Bp {
                    chrom: s.chrom_a.clone(),
                    brk: s.bp_a.map(|x| x as i64),
                    n: s.bp_a_n,
                },
            );
            bp.insert(
                index.gene_names[s.gene_b_idx as usize].clone(),
                Bp {
                    chrom: s.chrom_b.clone(),
                    brk: s.bp_b.map(|x| x as i64),
                    n: s.bp_b_n,
                },
            );
            bp
        };
        let bp_junctions: Vec<JunctionBp> = breakpoint_stats
            .get(&fusion_pair_label(pk, &index.gene_names))
            .map(|rows| {
                rows.iter()
                    .map(|s| JunctionBp {
                        isoform: s.junction.map(|j| j.0),
                        contig_idx: s.junction.map(|j| j.1),
                        // A junction's isoform is its index in the pair's `JunctionCall` list
                        // (`fusion_junctions`: ranked, then numbered), the events' key.
                        event: s
                            .junction
                            .and_then(|(iso, _)| junction_events.get(&(pk, iso)).cloned()),
                        bp: bp_of(s),
                    })
                    .collect()
            })
            .unwrap_or_default();
        let bp = bp_junctions
            .first()
            .map(|j| j.bp.clone())
            .unwrap_or_default();

        let contig_len = assembled.get(&pk).map(|(_, ml, _)| *ml).unwrap_or(0);
        let dom_mm = assembled.get(&pk).map(|(_, _, mm)| mm);
        // A PASS pair none of whose junctions reaches --min-junction-spanning-molecules. Counted as a
        // labelled diagnostic, never relabelled: the pair views show the caller's verdict, which
        // is the calls TSV's (the caller's PASS does not apply the spanning floor). Relabelling
        // it here made the page's PASS tile disagree with its own calls of record and the TSV.
        // Pairs with no assembled junction are not counted: absent evidence is not a rejection.
        if r.is_pass() && n_junctions > 0 && n_junctions_passing == 0 {
            n_junction_gated += 1;
        }
        let display_filter = r.primary_filter().to_string();
        let row = row_by_pk.get(&pk);
        calls.push(Call {
            pair: pair.clone(),
            gene_a: row.map_or_else(|| r.gene_a.clone(), |w| w.gene_a.clone()),
            gene_b: row.map_or_else(|| r.gene_b.clone(), |w| w.gene_b.clone()),
            partner_order: row.map_or_else(|| r.partner_order.clone(), |w| w.partner_order.clone()),
            call_filter: row.map_or_else(|| r.filter.to_string(), |w| w.filter.clone()),
            call_class: row.map_or("pair", |w| w.call_class.as_str()).to_string(),
            call_classes: row.map_or_else(|| "pair".to_string(), |w| w.call_classes_str()),
            filter: display_filter,
            filter_reasons: r.secondary_filters(),
            filter_reason: r.filter_reason.clone(),
            supporting_fragments: r.supporting_fragments,
            n_spanning: r.n_spanning_reads,
            n_coherent: r.n_coherent_fragments,
            contig_len,
            mm_rate: dom_mm.and_then(|m| m.rate),
            mm_conc: dom_mm.and_then(|m| m.conc),
            mm_hot: dom_mm.map(|m| m.n_hot_cols as i64).unwrap_or(0),
            mm_reads: dom_mm.map(|m| m.n_reads as i64).unwrap_or(0),
            bp,
            bp_junctions,
        });

        // Pileups for the selected calls: one per assembled contig of the pair (index 0 is the
        // dominant one the UI opens by default; the rest are reachable via the contig selector).
        if selected && !align.contains_key(&pair) {
            if let (Some((list, _, _)), Some(reads)) = (assembled.get(&pk), report_reads.get(&pk)) {
                // NOTHING IS RE-DERIVED HERE ANY MORE.
                //
                // This block used to rebuild the caller's read selection — the same best-fit
                // contig competition, the same read-through trimming, the same `--marker-metrics`
                // filter — purely so it could recompute `mm` and arrive at the caller's number.
                // It did not: the report showed `0.0440 over 5 read(s)` where the caller had
                // measured `0.00364 over 4` and passed the contig on a `0.005` ceiling.
                //
                // Two earlier rounds of this fix added a missing step to the copy (first the
                // competition, then the marker filter). That approach cannot converge — it makes
                // the two derivations agree for today's caller and re-breaks the moment the
                // caller's read choice changes, silently, because nothing asserts they match.
                // `contig_mm` is now threaded into `build_pileup` and there is ONE measurement.
                if !list.is_empty() {
                    // name -> winning contig ordinal, from the caller's own measured sets. The
                    // sets are disjoint by construction (best-fit assignment gives a read to
                    // one contig), so a plain insert cannot clobber a different answer.
                    let winners: Option<HashMap<String, usize>> =
                        contig_measured.get(&pk).map(|sets| {
                            sets.iter()
                                .enumerate()
                                .flat_map(|(i, set)| set.iter().map(move |n| (n.clone(), i)))
                                .collect()
                        });
                    // Every contig of the pair, not only the report's `list`: a mate's better
                    // fit can be a contig the report does not draw.
                    let siblings = prebuilt.get(&pk).map(|cs| {
                        PairContigs::new(
                            cs.iter().enumerate().map(|(i, c)| (i, c.seq.as_slice())),
                            k,
                        )
                    });
                    // The genome-path plot draws every contig shown, not only the ones the
                    // caller decomposed (passing junctions): the rest are decomposed here, the
                    // same way, for display only. Keyed on `rc.idx`.
                    let shown = display_anatomies(
                        index,
                        pk,
                        geometry,
                        list.iter()
                            .filter(|rc| !anatomy.contains_key(&(pk, rc.idx)))
                            .map(|rc| (rc.idx, rc.seq.as_slice())),
                        reads,
                        siblings.as_ref(),
                        contig_mm.get(&pk).map(Vec::as_slice),
                        k,
                        &paths,
                        &mut join_fasta,
                    );
                    let pileups: Vec<Pileup> = list
                        .iter()
                        // NOT `.enumerate()`. Every per-contig lookup here keys on `rc.idx` — the
                        // caller's contig number — and having a list position in scope beside it
                        // is what produced two wrong-contig lookups in the first place.
                        .map(|rc| {
                            let mut p = build_pileup(
                                &rc.seq,
                                rc.junction,
                                rc.idx,
                                rc.role,
                                gname(pk.0),
                                gname(pk.1),
                                pk.0,
                                pk.1,
                                &pair,
                                reads,
                                k,
                                &index.kmer_to_gene,
                                unique_kmers,
                                ref_kmers,
                                // Same keying, same reason: `contig_marks` is built by the caller
                                // over the CALLER's contig vector (`label_all(&assembled, ..)`),
                                // so a position in the report's shorter `list` selects another
                                // contig's marker labels — which drives both the row dimming and
                                // the marker counts shown in the header.
                                contig_marks.get(&pk).and_then(|v| v.get(rc.idx)),
                                // The caller's own number for this contig, from the same
                                // `contig_mm` the verdict was computed from.
                                //
                                // KEYED ON `rc.idx`, NOT on the position in `list`. `list` is the
                                // report's contig set and is a SUBSET of the caller's — 8 entries
                                // against the caller's 10 on the contig this bug was found on —
                                // so enumerating it gives an index into the wrong contig's stats.
                                // `rc.idx` is the caller's own contig number, which is also what
                                // is handed to `contig_idx` two lines up, so the stats and the
                                // label a reader sees now name the same contig.
                                contig_mm.get(&pk).and_then(|v| v.get(rc.idx)),
                                // Same keying again — the set that goes with that number.
                                contig_measured.get(&pk).and_then(|v| v.get(rc.idx)),
                                contig_flips.get(&pk).and_then(|v| v.get(rc.idx)),
                                winners.as_ref(),
                                recruited.get(&pk),
                                recruited_comp,
                                siblings.as_ref(),
                            );
                            // Keyed on `rc.idx` like every other per-contig input — see the
                            // block comments above for why a `list` position is never used.
                            p.anatomy = anatomy.get(&(pk, rc.idx)).map(AnatomyJson::from_anatomy);
                            if rc.role == "junction" {
                                let g = geometry.contig(pk, rc.idx);
                                p.jx_span = JxSpan::of(g.junction_interval, g.junction_overlap);
                                p.join = Some(join_for(
                                    index,
                                    pk,
                                    rc.idx,
                                    geometry,
                                    orientations,
                                    &mut join_fasta,
                                ));
                            }
                            let mut path = path_for(
                                anatomy.get(&(pk, rc.idx)),
                                shown.get(&rc.idx),
                                index,
                                pk,
                                &rc.seq,
                                &mut join_fasta,
                            );
                            // Molecules across each edge, from the call's own evidence reads.
                            with_edge_reads(reads, |er| {
                                crate::fusions::path_plot::weigh_support(&mut path, &rc.seq, er, k)
                            });
                            // The caller's own count on the edge that is this contig's junction,
                            // keyed on `rc.idx` like every other per-contig input.
                            if let (Some(jx), Some(n)) = (
                                rc.junction,
                                contig_ev
                                    .get(&pk)
                                    .and_then(|v| v.get(rc.idx))
                                    .filter(|e| e.n_span.is_some())
                                    .map(|e| e.independent()),
                            ) {
                                crate::fusions::path_plot::mark_caller_junction(
                                    &mut path, jx, n, k,
                                );
                            }
                            // The edges that are the pair's junction calls, for the
                            // derivatives (RPT-7): the junction this contig represents, at its
                            // junction offset, and each further boundary another call is.
                            if let Some((ji, jc)) = junctions_by_pair.get(&pk).and_then(|v| {
                                v.iter().enumerate().find(|(_, c)| c.contig_idx == rc.idx)
                            }) {
                                use crate::fusions::path_plot::EdgeCall;
                                let calls = junctions_by_pair.get(&pk).map(Vec::as_slice);
                                let mut marks: Vec<(usize, EdgeCall)> = rc
                                    .junction
                                    .map(|jx| {
                                        (
                                            jx,
                                            EdgeCall {
                                                junction: ji,
                                                n_spanning: jc.n_spanning,
                                                own: true,
                                            },
                                        )
                                    })
                                    .into_iter()
                                    .collect();
                                for ce in &jc.carried_elsewhere {
                                    if let Some(other) = calls.and_then(|v| v.get(ce.by)) {
                                        marks.push((
                                            ce.boundary.pos,
                                            EdgeCall {
                                                junction: ce.by,
                                                n_spanning: other.n_spanning,
                                                own: false,
                                            },
                                        ));
                                    }
                                }
                                crate::fusions::path_plot::mark_junction_calls(
                                    &mut path, &marks, k,
                                );
                            }
                            p.path = Some(path);
                            // Written 5'->3' (audit 7 C7-062): last, once every measurement on
                            // the stored contig is done.
                            if let Some(stored) = prebuilt.get(&pk).and_then(|v| v.get(rc.idx)) {
                                let cf = crate::fusions::frame::ContigFrame::new(
                                    geometry.contig(pk, rc.idx).five_prime,
                                    stored.seq.len(),
                                );
                                pileup_in_frame(&mut p, &cf, &stored.kmer_genes, k);
                            }
                            if let Some(v) = variants_by_pair
                                .get(&pk)
                                .and_then(|v| v.get(rc.idx))
                                .copied()
                                .flatten()
                            {
                                p.error_variant_of = Some(v.0);
                                p.error_variant_mm = Some(v.1);
                            }
                            p
                        })
                        .collect();
                    align.insert(pair.clone(), pileups);
                }
            }
        }
    }

    calls.sort_by_key(|c| std::cmp::Reverse(c.supporting_fragments));
    let n_pileups = align.len();
    let sample = sample_id.to_string();
    let (run_utc, run_time_source) = report_run_time();
    let provenance = Provenance {
        version: env!("CARGO_PKG_VERSION").to_string(),
        commit: BUILD_COMMIT.to_string(),
        dirty: BUILD_DIRTY.to_string(),
        run_utc,
        run_time_source: run_time_source.to_string(),
        index_path: index_path.display().to_string(),
        index_built_by: gated_index_version(provenance),
        index_bytes: std::fs::metadata(index_path).ok().map(|m| m.len()),
        params: provenance.to_vec(),
    };

    // Bridged and named calls draw their call's path (from the breakend data), not the
    // arm's or the tail's contig: their pileups carry none, and the page looks the call up.
    for (key, pileups) in evidence_pileups {
        align.insert(key, pileups);
    }
    let mut genome = crate::fusions::path_plot::GenomeModels {
        calls: call_paths(
            call_rows,
            &align,
            &bridge_entries,
            &named_entries,
            index,
            &mut join_fasta,
        ),
        ..Default::default()
    };
    finish_paths(&mut align, &mut genome, &paths, &join_fasta, reference);
    let has_pile = |k: &str| align.get(k).is_some_and(|v| !v.is_empty());
    let calls_of_record: Vec<RecordCall> = call_rows
        .iter()
        .filter(|r| r.filter == "PASS")
        .map(|row| {
            let mut rc = RecordCall::from_row(row);
            rc.named_is_pair_junction &=
                named_junction_listed(row.named_junction, listed_junctions.get(&row.pair_key));
            // The pair junction this call's named breakend is: the event the VCF links it to.
            rc.named_junction_event = row
                .named_junction
                .filter(|_| rc.named_is_pair_junction)
                .and_then(|ji| junction_events.get(&(row.pair_key, ji)).cloned());
            rc.pair_junctions = pass_junction
                .get(&row.pair_key)
                .cloned()
                .unwrap_or_default();
            rc.pair_junction = rc.pair_junctions.first().cloned();
            // The call row's own reading (`partner_order`), not a second derivation of it.
            rc.reciprocal = row.partner_order == "reciprocal";
            // The pair's pileup, on its passing junction's contig (else its first contig).
            let pair_ev = has_pile(&rc.pair).then(|| {
                let c = rc
                    .pair_junction
                    .as_ref()
                    .map(|j| j.contig_idx)
                    .unwrap_or_else(|| align[&rc.pair].first().map(|p| p.contig_idx).unwrap_or(0));
                (rc.pair.as_str(), c)
            });
            // The strongest bridge first, then the others.
            let bridge_key = row
                .bridge
                .as_ref()
                .map(|b| b.id.clone())
                .into_iter()
                .chain(row.bridge_ids.iter().cloned())
                .filter_map(|id| bridge_entries.iter().find(|b| b.id == id))
                .map(|b| bridge_pileup_key(&b.id, &b.gene_a, &b.gene_b))
                .find(|k| has_pile(k));
            let named_key = row
                .named
                .as_ref()
                .and_then(|n| named_entries.iter().find(|e| e.id == n.id))
                .map(|e| e.key.clone())
                .filter(|k| has_pile(k));
            if let Some((k, c)) = pick_evidence(
                row.call_class.as_str(),
                pair_ev,
                bridge_key.as_deref(),
                named_key.as_deref(),
            ) {
                rc.evidence_key = Some(k);
                rc.evidence_contig = Some(c);
            }
            rc
        })
        .collect();
    // The PASS tile and its split, counted from the same call rows: the tile always equals the
    // calls-of-record table and the calls TSV's PASS rows. A class's count is the PASS rows that
    // class found (the pair path only where its own verdict passed), so a fusion several classes
    // found is one PASS call and appears in each of their counts.
    let pass_rows = || call_rows.iter().filter(|r| r.filter == "PASS");
    let n_pass = calls_of_record.len();
    let n_pass_pair = pass_rows()
        .filter(|r| r.pair_filter.as_deref() == Some("PASS"))
        .count();
    let n_pass_bridged = pass_rows().filter(|r| r.bridge.is_some()).count();
    let n_pass_named = pass_rows().filter(|r| r.named.is_some()).count();
    let report = Report {
        sample,
        calls_of_record,
        meta: Meta {
            n_calls: records.len(),
            n_pass,
            n_pass_pair,
            n_pass_bridged,
            n_pass_named,
            n_junction_gated,
            n_pileups,
            pileup_min_fragments: pileup_min_fragments_arg,
            support_floor,
            near_floor_min: near_floor_min(support_floor),
            caller_version: env!("CARGO_PKG_VERSION").to_string(),
            ref_kmers: ref_kmers.is_some(),
            command: report_command_line(std::env::args_os()),
            marker_metrics,
            provenance,
            max_aligned_fragments: MAX_ALIGNED,
            max_report_contigs: MAX_REPORT_CONTIGS,
            n_contigs_assembled: pair_contigs_assembled.values().sum(),
            pair_contigs_assembled,
        },
        calls,
        align,
        junctions,
        contigs: contig_points,
        breakends: breakend_entries,
        bridges: bridge_entries,
        named: named_entries,
        qc,
        genome,
    };
    let html = render_html(&report)?;
    crate::out_file::write_atomic(path, html)
        .with_context(|| format!("failed to write fusion HTML report: {}", path.display()))?;
    Ok(())
}

/// The fusion index's builder version as the run gated it: provenance's `index_builder_version`,
/// `None` when the index records none.
/// *Change after v0.1.27 (audit 7 C7-075):* the report read the index file a second time, which
/// became "not recorded" on any error and could disagree with the version the run gated on.
fn gated_index_version(provenance: &[(String, String)]) -> Option<String> {
    provenance
        .iter()
        .find(|(k, _)| k == "index_builder_version")
        .map(|(_, v)| v.clone())
        .filter(|v| v != "none" && v != "unrecorded")
}

/// The run's command line for the report, POSIX-sh quoted only where needed: paste-back-into-a-shell
/// is the whole point of recording it. *Change after v0.1.27:* read with `std::env::args()`, which
/// panics on a non-UTF-8 argument.
fn report_command_line(args: impl IntoIterator<Item = std::ffi::OsString>) -> String {
    args.into_iter()
        .map(|a| {
            // Lossy, as bam_header.rs does: a non-UTF-8 argument is shown with U+FFFD, never a
            // panic that would lose every output written after the report (audit 7 C7-076).
            let a = a.to_string_lossy().into_owned();
            if !a.is_empty()
                && a.bytes()
                    .all(|b| b.is_ascii_alphanumeric() || b"._-/=:,@+%".contains(&b))
            {
                a
            } else {
                format!("'{}'", a.replace('\'', r"'\''"))
            }
        })
        .collect::<Vec<_>>()
        .join(" ")
}

#[cfg(test)]
mod tests {
    /// Audit 7 C7-062: a pileup in the written frame. A contig written reverse-complemented
    /// moves every drawn position with it: a mate's aligned bases, its insertion and its clips
    /// land where the written contig spells them, its strand turns, the junction span and the
    /// flip columns mirror, and the fragments stay in start order. Applied twice it is the
    /// identity.
    #[test]
    fn a_pileup_in_the_written_frame() {
        let mate = |start: i64, aln: &str, ins: Vec<(i64, String)>, lead: &str, trail: &str| Mate {
            start,
            aln: aln.into(),
            ins,
            clip_lead: lead.into(),
            clip_trail: trail.into(),
            orient: '+',
            mate: 1,
            arm: 'A',
            fam: None,
            bam: BamAln {
                chrom: "chr1".into(),
                pos: 1,
                mapq: 60,
                cigar: "4M".into(),
                flag: 0,
                mate_chrom: "*".into(),
                mate_pos: 0,
                tlen: 0,
                nm: None,
                sa: None,
            },
            readthrough: None,
            fl: String::new(),
            fits_better: None,
        };
        let frag = |name: &str, start: i64, end: i64, m: Mate, cols: Vec<usize>| Fragment {
            name: name.into(),
            mates: vec![m],
            start,
            end,
            spans: true,
            arms: "A".into(),
            n_unaln: 0,
            unplaced: Vec::new(),
            umi: None,
            xv: None,
            recruited: false,
            xc: None,
            marker: None,
            unmeasured: false,
            won_by: None,
            flip_cols: Some(cols),
            fits_better: None,
        };
        let k = 3;
        // Stored: AACCGGTTAC (10 bases, 8 k-mers), junction boundary 5, interval (4, 6).
        let pile = || Pileup {
            pair: "G0::G1".into(),
            ga: "G0".into(),
            gb: "G1".into(),
            contig_idx: 0,
            role: "junction".into(),
            junction: Some(5),
            seq: "AACCGGTTAC".into(),
            genetrack: "AAA..BBB".into(),
            a_right: false,
            n_frag: 2,
            n_frag_aligned: 2,
            n_offtgt_total: 0,
            mm: AlignStats::default(),
            n_unmeasured: 0,
            n_fits_better: 0,
            flip: FlipStats::default(),
            marks: None,
            frags: vec![
                // A read over columns 2..6 with one inserted base before column 4 and a clipped
                // base before it.
                frag(
                    "r1",
                    1,
                    6,
                    mate(2, "CCGG", vec![(4, "T".into())], "G", ""),
                    vec![1],
                ),
                frag("r2", 5, 10, mate(6, "TTac", vec![], "", ""), vec![5]),
            ],
            offtgt: Vec::new(),
            anatomy: None,
            join: None,
            edge_molecules: None,
            path: None,
            error_variant_of: None,
            error_variant_mm: None,
            jx_span: JxSpan::of(Some((4, 6)), Some(1)),
        };
        use crate::fusion_assembly::KmerGene::{Neither as N, A, B};
        let labels = [A, A, A, N, N, B, B, B];
        let cf = crate::fusions::frame::ContigFrame::new(Some(false), 10);
        let mut w = pile();
        pileup_in_frame(&mut w, &cf, &labels, k);
        assert_eq!(w.seq, "GTAACCGGTT");
        assert_eq!(w.genetrack, "BBB..AAA");
        assert!(w.a_right);
        assert_eq!(w.junction, Some(cf.junction(&labels, 5)));
        let js = w.jx_span.unwrap();
        assert_eq!(
            (js.from, js.to),
            (4, 5),
            "the interior of the mirrored interval (3, 5)"
        );
        // Fragments in written start order: r2 [0, 5) then r1 [4, 9).
        assert_eq!(
            w.frags
                .iter()
                .map(|f| (f.name.as_str(), f.start, f.end))
                .collect::<Vec<_>>(),
            vec![("r2", 0, 5), ("r1", 4, 9)]
        );
        let m = &w.frags[1].mates[0];
        assert_eq!((m.start, m.aln.as_str(), m.orient), (4, "CCGG", '-'));
        assert_eq!(
            &w.seq[4..8],
            "CCGG",
            "the mate's bases on the written contig"
        );
        assert_eq!(m.ins, vec![(6, "A".to_string())]);
        assert_eq!((m.clip_lead.as_str(), m.clip_trail.as_str()), ("", "C"));
        let m2 = &w.frags[0].mates[0];
        assert_eq!((m2.start, m2.aln.as_str()), (0, "gtAA"));
        assert_eq!(w.frags[1].flip_cols, Some(vec![10 - k - 1]));
        // Twice is the identity (the written contig's labels are the stored ones reversed).
        pileup_in_frame(&mut w, &cf, &[B, B, B, N, N, A, A, A], k);
        assert_eq!(
            serde_json::to_string(&w).unwrap(),
            serde_json::to_string(&pile()).unwrap()
        );
    }

    /// The report's "fusion index built by vX" is the version the run gated on, read once from
    /// the run's provenance (audit 7 C7-075): it was a second read of the index file at report
    /// time, which became "not recorded" on any error and could disagree with the gated value.
    #[test]
    fn the_report_shows_the_gated_index_version() {
        let p = |v: &str| {
            vec![
                ("sample_id".to_string(), "S1".to_string()),
                ("index_builder_version".to_string(), v.to_string()),
            ]
        };
        assert_eq!(
            super::gated_index_version(&p("0.1.27")).as_deref(),
            Some("0.1.27")
        );
        assert_eq!(super::gated_index_version(&p("unrecorded")), None);
        assert_eq!(super::gated_index_version(&p("none")), None);
        assert_eq!(super::gated_index_version(&[]), None);
    }

    /// A non-UTF-8 argument (a path from a filesystem that allows any bytes) is recorded lossily,
    /// never a panic (audit 7 C7-076): `std::env::args()` used to panic while the report was
    /// assembled, losing every output written after it.
    #[cfg(unix)]
    #[test]
    fn a_non_utf8_argument_is_recorded_not_a_panic() {
        use std::os::unix::ffi::OsStringExt;
        let args = vec![
            std::ffi::OsString::from("kintsugi"),
            std::ffi::OsString::from("--bam"),
            std::ffi::OsString::from_vec(b"/data/\xff/s.bam".to_vec()),
        ];
        let line = super::report_command_line(args);
        assert!(line.starts_with("kintsugi --bam "), "{line}");
        assert!(
            line.contains('\u{fffd}'),
            "the bad byte is shown as U+FFFD: {line}"
        );
    }

    /// A deterministic, non-repetitive test sequence.
    fn noise(n: usize, seed: u64) -> Vec<u8> {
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

    fn rc(s: &[u8]) -> Vec<u8> {
        s.iter()
            .rev()
            .map(|&b| match b {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                _ => b'A',
            })
            .collect()
    }

    fn flip(b: u8) -> u8 {
        if b == b'A' {
            b'C'
        } else {
            b'A'
        }
    }

    /// A 45 bp window of a longer contig with one base changed (the 2k-1 error branch) is an
    /// error variant of it, on either strand, wherever the base sits; two changed bases, an
    /// unrelated contig, and a contig representing a passing junction are not.
    #[test]
    fn error_variants_are_one_base_copies_of_a_longer_sibling() {
        let main = noise(400, 7);
        let mut one = main[100..145].to_vec();
        one[22] = flip(one[22]);
        let mut edge = main[300..345].to_vec();
        edge[0] = flip(edge[0]);
        let mut back = main[200..245].to_vec();
        back[44] = flip(back[44]);
        let back = rc(&back);
        let mut two = main[50..95].to_vec();
        two[10] = flip(two[10]);
        two[30] = flip(two[30]);
        let other = noise(45, 99);
        let seqs: Vec<&[u8]> = vec![&main, &one, &edge, &back, &two, &other];
        let none = std::collections::HashSet::new();
        let v = super::error_variant_parents(&seqs, 23, &none);
        assert_eq!(
            v,
            vec![None, Some((0, 1)), Some((0, 1)), Some((0, 1)), None, None]
        );
        let keep: std::collections::HashSet<usize> = [1].into_iter().collect();
        assert_eq!(super::error_variant_parents(&seqs, 23, &keep)[1], None);
    }

    /// The parent is the longest qualifying sibling that is not itself a variant: a copy of a
    /// copy names the original.
    #[test]
    fn an_error_variant_is_never_a_parent() {
        let main = noise(300, 3);
        let mut mid = main[0..120].to_vec();
        mid[60] = flip(mid[60]);
        let mut small = mid[30..75].to_vec();
        small[5] = flip(small[5]);
        let seqs: Vec<&[u8]> = vec![&small, &mid, &main];
        let v = super::error_variant_parents(&seqs, 23, &std::collections::HashSet::new());
        assert_eq!(v[1], Some((2, 1)));
        assert_eq!(v[2], None);
        // `small` is two bases off `main` (its own change and `mid`'s) and one off `mid`, which
        // is a variant: no parent.
        assert_eq!(v[0], None);
    }

    fn frag(name: &str, start: i64, end: i64, spans: bool) -> Fragment {
        Fragment {
            name: name.into(),
            mates: Vec::new(),
            start,
            end,
            spans,
            arms: String::new(),
            n_unaln: 0,
            unplaced: Vec::new(),
            umi: None,
            xv: None,
            recruited: false,
            xc: None,
            marker: None,
            unmeasured: false,
            won_by: None,
            flip_cols: None,
            fits_better: None,
        }
    }

    /// A long contig with reads along its whole length: the capped pileup draws reads in every
    /// part of it (not the leftmost `cap`), keeps junction-spanning reads, and the choice does
    /// not depend on input order.
    #[test]
    fn a_capped_pileup_draws_reads_across_the_whole_contig() {
        // 1,000 fragments, 150 bp each, starting every base or two along a 1,700 bp contig;
        // the junction at 300.
        let all: Vec<Fragment> = (0..1000)
            .map(|i| {
                let s = (i as i64 * 155) % 1550;
                frag(&format!("f{i:04}"), s, s + 150, s < 300 && s + 150 > 300)
            })
            .collect();
        let drawn = drawn_fragments(all, MAX_ALIGNED);
        assert_eq!(drawn.len(), MAX_ALIGNED);
        // Every tenth of the start range is represented.
        for decile in 0..10 {
            let (lo, hi) = (decile * 155, (decile + 1) * 155);
            assert!(
                drawn.iter().any(|f| f.start >= lo && f.start < hi),
                "no drawn read starts in [{lo}, {hi})"
            );
        }
        assert!(drawn.iter().filter(|f| f.spans).count() >= DRAWN_SPANNING.min(10));
        assert!(
            drawn.windows(2).all(|w| w[0].start <= w[1].start),
            "start order"
        );
        // Same set whatever order the fragments arrive in.
        let mut rev: Vec<Fragment> = (0..1000)
            .rev()
            .map(|i| {
                let s = (i as i64 * 155) % 1550;
                frag(&format!("f{i:04}"), s, s + 150, s < 300 && s + 150 > 300)
            })
            .collect();
        rev = drawn_fragments(rev, MAX_ALIGNED);
        let names = |v: &[Fragment]| v.iter().map(|f| f.name.clone()).collect::<Vec<_>>();
        assert_eq!(names(&drawn), names(&rev));
        // Under the cap: everything, in start order.
        let few = drawn_fragments(
            vec![frag("b", 50, 200, false), frag("a", 10, 160, true)],
            120,
        );
        assert_eq!(names(&few), vec!["a", "b"]);
    }

    use super::*;

    /// S3: the card says a named breakend is "a pair junction listed above" only when the
    /// junction it is is listed: not for a junction whose own verdict passes but that the card
    /// does not list (it lists the representative and the junctions past the gate).
    #[test]
    fn a_named_breakend_is_a_listed_pair_junction_only_when_the_card_lists_it() {
        let listed = vec![2usize, 0];
        assert!(named_junction_listed(Some(0), Some(&listed)));
        assert!(named_junction_listed(Some(2), Some(&listed)));
        assert!(!named_junction_listed(Some(1), Some(&listed)), "not listed");
        assert!(!named_junction_listed(None, Some(&listed)));
        assert!(
            !named_junction_listed(Some(0), None),
            "the pair lists nothing"
        );
    }

    /// A call carried by a named (or bridged) call over a gene pair the pair path rejected
    /// says its reads and spanning are the pair path's, not the call's evidence, and keeps
    /// the class's own molecules and margin beside them. The values themselves are the TSV's.
    #[test]
    fn a_class_carried_call_labels_the_pair_paths_support() {
        use crate::fusions::{build_call_rows, BridgedCallRow, NamedCallRow};
        let rec = |pk: (u32, u32), filter: &str, support: i32| FusionRecord {
            pair_key: pk,
            sample_id: "S".into(),
            gene_a: format!("G{}", pk.0),
            gene_b: format!("G{}", pk.1),
            chrom_a: "c".into(),
            chrom_b: "c".into(),
            supporting_fragments: support,
            n_spanning_reads: support,
            n_coherent_fragments: 1,
            filter: crate::fusions::FilterSet::from(filter),
            filter_reason: filter.into(),
            partner_order: "index".into(),
            gene_a_is_pair_key_0: true,
            n_unique_anchored: None,
            n_unassembled_fragments: 0,
        };
        let named = |pk: (u32, u32)| NamedCallRow {
            id: "NB1".into(),
            pair_key: pk,
            partner_label: None,
            five_three: None,
            orientation_reason: "antisense",
            n_fragments: 5,
            n_molecules: 4,
            margin: 3,
            thin_margin: false,
            tail_len: 100,
            site: None,
        };
        let gn: Vec<String> = (0..4).map(|i| format!("G{i}")).collect();
        let gc: Vec<String> = (0..4).map(|i| format!("chr{i}")).collect();
        let rows = build_call_rows(
            &[rec((0, 1), "lowfrag", 40), rec((0, 2), "PASS", 12)],
            vec![BridgedCallRow {
                id: "BR1".into(),
                pair_key: (2, 3),
                n_fragments: 7,
                n_molecules: 6,
                span: 100,
            }],
            vec![named((0, 1))],
            "S",
            &gn,
            &gc,
            &HashMap::new(),
        );
        let rc: Vec<RecordCall> = rows
            .iter()
            .filter(|r| r.filter == "PASS")
            .map(RecordCall::from_row)
            .collect();
        let by = |a: &str, b: &str| rc.iter().find(|r| r.gene_a == a && r.gene_b == b).unwrap();
        // Named-carried over a rejected pair: the TSV's 40 reads, labelled the pair path's.
        let r = by("G0", "G1");
        assert_eq!(r.call_class, "named_breakend");
        assert_eq!(r.support_from, "pair_path_rejected");
        assert_eq!(r.supporting_fragments, 40);
        assert_eq!(r.pair_filter.as_deref(), Some("lowfrag"));
        assert_eq!((r.named_molecules, r.named_margin), (Some(4), Some(3)));
        // Pair-carried: the pair path's values are the call's evidence.
        assert_eq!(by("G0", "G2").support_from, "pair");
        // Bridged, no pair candidate: the class's own junction fragments.
        let r = by("G2", "G3");
        assert_eq!(r.support_from, "bridged");
        assert_eq!((r.supporting_fragments, r.bridge_molecules), (7, Some(6)));
    }

    /// Each call class opens on its OWN evidence: a pair call on its passing junction's contig,
    /// a bridged call on its bridge's arms, a named call on its named pileup — never on another
    /// class's pileup, and nothing when its own evidence has no pileup.
    #[test]
    fn each_call_class_opens_on_its_own_evidence() {
        let pair = Some(("G0::G1", 3usize));
        let (br, nb) = (Some("BR1 G0::G1"), Some("NB1 G0::G1"));
        assert_eq!(
            pick_evidence("pair", pair, br, nb),
            Some(("G0::G1".to_string(), 3)),
            "a pair call opens on the contig of its passing junction, not contig 0"
        );
        assert_eq!(
            pick_evidence("bridged", pair, br, nb),
            Some(("BR1 G0::G1".to_string(), 0))
        );
        assert_eq!(
            pick_evidence("named_breakend", pair, br, nb),
            Some(("NB1 G0::G1".to_string(), 0)),
            "a named call does not fall through to the pair path's arm contig"
        );
        assert_eq!(pick_evidence("named_breakend", pair, br, None), None);
        assert_eq!(pick_evidence("bridged", pair, None, nb), None);
        assert_eq!(pick_evidence("pair", None, br, nb), None);
        // The keys the pileups are stored under, built in one place.
        assert_eq!(bridge_pileup_key("BR2", "G1", "G0"), "BR2 G1::G0");
        assert_eq!(named_pileup_key("NB1", "G1", "G0"), "NB1 G0::G1");
    }

    /// Pileups are embedded for PASS calls and for candidates within one molecule of the
    /// support floor, and for nothing else.
    #[test]
    fn pileups_are_embedded_for_pass_calls_and_near_floor_candidates_only() {
        assert_eq!(near_floor_min(3), 2);
        assert_eq!(near_floor_min(0), 0);
        // PASS: always, whatever its molecules or reads.
        assert!(embeds_pileup(true, None, 3, 0, 2));
        assert!(embeds_pileup(true, Some(0), 3, 1, 2));
        // Near the floor: one molecule short.
        assert!(embeds_pileup(false, Some(2), 3, 5, 2));
        assert!(embeds_pileup(false, Some(9), 3, 5, 2));
        // Two short, or no junction contig at all: no pileup, however many reads.
        assert!(!embeds_pileup(false, Some(1), 3, 500, 2));
        assert!(!embeds_pileup(false, None, 3, 500, 2));
        // `--report-pileup-min-fragments` still applies to a near-floor candidate.
        assert!(!embeds_pileup(false, Some(2), 3, 1, 2));
    }

    /// A breakend or named contig can carry its gene on either side of the junction; the arm
    /// labels follow the gene's own k-mers, not a left-is-A assumption.
    #[test]
    fn the_gene_side_of_a_one_gene_contig_is_read_off_its_track() {
        assert!(!gene_a_right("AAAAA.....CCCC", Some(5)));
        assert!(gene_a_right("CCCC.....aAAAA", Some(9)));
        assert!(!gene_a_right("AAAA", None), "no junction, no side");
        assert!(
            !gene_a_right("AA", Some(40)),
            "a junction past the track is clamped"
        );
    }

    /// VAF stays in the TSV, parquet and VCF; the report carries none, in its data or its page.
    #[test]
    fn the_report_carries_no_vaf() {
        use crate::fusions::{build_call_rows, NamedCallRow};
        let rec = FusionRecord {
            pair_key: (0, 1),
            sample_id: "S".into(),
            gene_a: "G0".into(),
            gene_b: "G1".into(),
            chrom_a: "c".into(),
            chrom_b: "c".into(),
            supporting_fragments: 9,
            n_spanning_reads: 9,
            n_coherent_fragments: 1,
            filter: crate::fusions::FilterSet::from("PASS"),
            filter_reason: "PASS".into(),
            partner_order: "5to3".into(),
            gene_a_is_pair_key_0: true,
            n_unique_anchored: None,
            n_unassembled_fragments: 0,
        };
        let gn: Vec<String> = (0..2).map(|i| format!("G{i}")).collect();
        let gc: Vec<String> = (0..2).map(|i| format!("chr{i}")).collect();
        let rows = build_call_rows(
            &[rec],
            Vec::new(),
            vec![NamedCallRow {
                id: "NB1".into(),
                pair_key: (0, 1),
                partner_label: None,
                five_three: None,
                orientation_reason: "antisense",
                n_fragments: 5,
                n_molecules: 4,
                margin: 3,
                thin_margin: false,
                tail_len: 100,
                site: None,
            }],
            "S",
            &gn,
            &gc,
            &HashMap::new(),
        );
        let report = Report {
            sample: "S".into(),
            meta: Meta {
                n_calls: 1,
                n_pass: 1,
                n_pass_pair: 1,
                n_pass_bridged: 0,
                n_pass_named: 1,
                n_junction_gated: 0,
                n_pileups: 0,
                pileup_min_fragments: 2,
                support_floor: 3,
                near_floor_min: 2,
                caller_version: "0".into(),
                ref_kmers: false,
                command: String::new(),
                marker_metrics: false,
                provenance: Provenance {
                    version: "0".into(),
                    commit: "c".into(),
                    dirty: "no".into(),
                    run_utc: "t".into(),
                    run_time_source: "clock".into(),
                    index_path: "i".into(),
                    index_built_by: None,
                    index_bytes: None,
                    params: Vec::new(),
                },
                max_aligned_fragments: MAX_ALIGNED,
                max_report_contigs: 8,
                n_contigs_assembled: 0,
                pair_contigs_assembled: Default::default(),
            },
            calls_of_record: rows.iter().map(RecordCall::from_row).collect(),
            calls: Vec::new(),
            align: Default::default(),
            junctions: Vec::new(),
            contigs: Vec::new(),
            breakends: Vec::new(),
            bridges: Vec::new(),
            named: Vec::new(),
            qc: ReportQc::default(),
            genome: Default::default(),
        };
        let json = serde_json::to_string(&report).unwrap();
        assert!(
            json.contains("calls_of_record") && json.contains("G0"),
            "{json}"
        );
        assert!(!json.to_ascii_lowercase().contains("vaf"), "{json}");
        let html = render_html(&report).unwrap();
        assert!(
            !html.to_ascii_lowercase().contains("vaf"),
            "the report page mentions VAF"
        );
    }

    /// Deterministic pseudo-random DNA — a fixture needs sequences that share no k-mer by
    /// accident, and hand-written ones do not reliably have that property.
    fn dna(seed: u64, n: usize) -> Vec<u8> {
        let mut x = seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1;
        (0..n)
            .map(|_| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                b"ACGT"[(x >> 33) as usize % 4]
            })
            .collect()
    }

    /// The bug this was written for: a pair assembles two contigs, and a read belonging to the
    /// SECOND one shares a single k-mer with the first. Every contig used to be handed the whole
    /// read set, so the interloper placed on contig A as well and every one of its bases counted
    /// as a mismatch there — enough to give a real fusion a `mismatch` verdict.
    #[test]
    fn a_read_belonging_to_one_contig_is_not_counted_by_another() {
        let k = 25;
        let shared = dna(1, k); // the one k-mer the two contigs have in common
        let mut ca = dna(2, 90);
        ca.extend_from_slice(&shared);
        ca.extend_from_slice(&dna(3, 90));
        let mut cb = dna(4, 90);
        cb.extend_from_slice(&shared);
        cb.extend_from_slice(&dna(5, 90));

        // A read wholly from contig B, positioned so it covers the shared k-mer — so it DOES
        // anchor on contig A, exactly as the real interlopers do.
        let read_b = cb[60..170].to_vec();
        let read_a = ca[10..120].to_vec();

        let contigs: Vec<&[u8]> = vec![&ca, &cb];
        let reads: Vec<&[u8]> = vec![&read_a, &read_b];
        let owned = assign_reads_to_contigs(&contigs, &reads, k);

        assert_eq!(owned[0], vec![0], "contig A keeps only its own read");
        assert_eq!(owned[1], vec![1], "contig B keeps only its own read");

        // And the consequence: contig A's mismatch rate is clean once it stops counting a read
        // that was never its own. Both numbers from the same function, one read set apart.
        let polluted: Vec<&[u8]> = vec![&read_a, &read_b];
        let assigned: Vec<&[u8]> = owned[0].iter().map(|&i| reads[i]).collect();
        let st_bad = contig_align_stats(&ca, &polluted, k);
        let st_good = contig_align_stats(&ca, &assigned, k);
        // Compared against CLEAN_READ_RATE rather than a number picked to pass: that is the
        // threshold the code itself calls "a clean read", and the polluted contig is an order
        // of magnitude the wrong side of it (~0.12 against 0.02).
        assert!(
            st_bad.rate.unwrap() > CLEAN_READ_RATE * 5.0,
            "the old behaviour: an unrelated read makes contig A look badly mismatched ({:?})",
            st_bad.rate
        );
        assert_eq!(
            st_good.rate,
            Some(0.0),
            "with best-fit assignment the contig is scored on its own reads"
        );
    }

    /// The case that makes strict exclusivity wrong. Two isoform contigs share nearly all their
    /// sequence; a read genuinely belongs to both, and handing it to one would halve the support
    /// on each and can drop both below the fragment floor — one good call becoming two failures.
    #[test]
    fn near_identical_contigs_both_keep_a_genuinely_ambiguous_read() {
        let k = 25;
        let base = dna(7, 300);
        let ca = base.clone();
        let mut cb = base.clone();
        cb.splice(150..150, dna(8, 40)); // an inserted exon: same sequence either side

        let read = base[20..140].to_vec(); // upstream of the difference — truly shared
        let contigs: Vec<&[u8]> = vec![&ca, &cb];
        let reads: Vec<&[u8]> = vec![&read];
        let owned = assign_reads_to_contigs(&contigs, &reads, k);

        assert_eq!(owned[0], vec![0]);
        assert_eq!(
            owned[1],
            vec![0],
            "a read that fits both isoforms equally must count for both, or the support floor \
             rejects a call that has plenty of evidence"
        );
    }

    #[test]
    fn a_read_matching_no_contig_is_an_orphan_and_the_totals_are_conserved() {
        let k = 25;
        let ca = dna(11, 200);
        let cb = dna(12, 200);
        let mine = ca[10..120].to_vec();
        let stranger = dna(13, 110); // shares nothing with either

        let contigs: Vec<&[u8]> = vec![&ca, &cb];
        let reads: Vec<&[u8]> = vec![&mine, &stranger];
        let owned = assign_reads_to_contigs(&contigs, &reads, k);

        assert_eq!(owned[0], vec![0]);
        assert!(owned[1].is_empty());
        // Nothing is invented: every assignment names a real read, and the stranger is counted
        // by no contig rather than being quietly given to the nearest one.
        let placed: std::collections::HashSet<usize> = owned.iter().flatten().copied().collect();
        assert!(!placed.contains(&1), "the stranger belongs to no contig");
        assert!(placed.len() <= reads.len());
    }

    #[test]
    fn a_single_contig_keeps_every_read_it_can_place() {
        let k = 25;
        let ca = dna(21, 200);
        let r1 = ca[0..110].to_vec();
        let r2 = ca[80..190].to_vec();
        let stranger = dna(22, 110);
        let contigs: Vec<&[u8]> = vec![&ca];
        let reads: Vec<&[u8]> = vec![&r1, &r2, &stranger];
        // With nothing to compete against, the fast path must still admit both real reads and
        // still reject the stranger.
        assert_eq!(assign_reads_to_contigs(&contigs, &reads, k)[0], vec![0, 1]);
    }

    /// A12: fragment-level assignment is read-level assignment when every fragment is one read
    /// (the reads of the tests above: interloper, shared isoform read, stranger), and a pair's
    /// two reads are summed: here the first mate fits contig B alone and the second fits A a little
    /// better on its own (one substitution against B), and together they go to B, both of them.
    #[test]
    fn a_fragment_moves_as_one_on_its_reads_summed_fit() {
        let k = 25;
        let base = dna(31, 300);
        let ca = base.clone();
        let mut cb = base.clone();
        for p in [40, 55, 70, 85, 100, 220] {
            cb[p] = if base[p] == b'A' { b'C' } else { b'A' };
        }
        let r_b = cb[20..120].to_vec();
        let r_a = base[180..280].to_vec();
        let shared = base[120..175].to_vec();
        let stranger = dna(32, 100);
        let contigs: Vec<&[u8]> = vec![&ca, &cb];
        let reads: Vec<&[u8]> = vec![&r_b, &r_a, &shared, &stranger];
        let singles = assign_fragments_to_contigs(&contigs, &reads, &[0, 1, 2, 3], k);
        assert_eq!(singles, assign_reads_to_contigs(&contigs, &reads, k));
        assert_eq!(
            singles,
            vec![vec![1, 2], vec![0, 2]],
            "read by read: the mates split"
        );
        let paired = assign_fragments_to_contigs(&contigs, &reads, &[0, 0, 2, 3], k);
        assert_eq!(
            paired,
            vec![vec![2], vec![0, 1, 2]],
            "by fragment: both mates to B"
        );
    }

    /// Fix review F2-1: a fragment's reads are compared only where they can tell the contigs apart.
    /// Contig X (short) carries allele x at site 50, contig Y (longer) allele y there and the
    /// bases past X's end. Mate 1 covers the site and reads x; mate 2 lies past X's end, so it
    /// places on Y alone and says nothing about X against Y. Summed, mate 2's votes outweighed
    /// mate 1's evidence and both reads went to Y, the pool whose allele mate 1 contradicts; scored
    /// over the reads that place on both, mate 1 decides and the fragment goes to X.
    #[test]
    fn a_fragments_pool_is_decided_by_the_reads_that_tell_the_contigs_apart() {
        let k = 25;
        let base = dna(41, 400);
        let mut y = base.clone();
        y[50] = if base[50] == b'A' { b'C' } else { b'A' };
        let x = base[..150].to_vec();
        let mate1 = x[..100].to_vec();
        let mate2 = base[250..350].to_vec();
        let contigs: Vec<&[u8]> = vec![&x, &y];
        let reads: Vec<&[u8]> = vec![&mate1, &mate2];
        assert_eq!(
            assign_reads_to_contigs(&contigs, &reads, k),
            vec![vec![0], vec![1]],
            "read by read: mate 1 to X, mate 2 to Y"
        );
        assert_eq!(
            assign_fragments_to_contigs(&contigs, &reads, &[0, 0], k),
            vec![vec![0, 1], vec![]],
            "by fragment: mate 1's allele decides"
        );
    }

    #[test]
    fn enc_and_canon_are_orientation_consistent() {
        // canonical(k-mer) == canonical(revcomp k-mer)
        let a = canon(b"ACGTACGTA", 9).unwrap();
        let b = canon(b"TACGTACGT", 9).unwrap();
        assert_eq!(a, b);
        assert!(enc_fwd(b"ACGN").is_none()); // non-ACGT rejected
    }

    #[test]
    fn place_finds_exact_substring_offset_and_orientation() {
        // A/C-only contig: its reverse complement is G/T-only, so a read can only anchor in the
        // forward orientation — orientation is unambiguous regardless of the sequence content.
        let contig = b"AACACCAACAACCACAAC".to_vec();
        let k = 8;
        let kpos = contig_kmer_pos(&contig, k);
        // A prefix substring: every read k-mer's first (and here only relevant) contig occurrence
        // is at its own read position, so the offset vote is a unanimous 0 even with any repeats.
        let read = &contig[0..12];
        let p = place_detailed(read, &kpos, k).unwrap();
        assert_eq!(p.orient, '+');
        assert_eq!(p.off, 0);
        // Its reverse complement (G/T-only) anchors at the same offset with orient '-'.
        let rc = crate::fusions::revcomp(read);
        let p2 = place_detailed(&rc, &kpos, k).unwrap();
        assert_eq!(p2.orient, '-');
        assert_eq!(p2.off, 0);
    }

    /// A `ReadMeta` carrying nothing but a name and a sequence — every other field is BAM
    /// provenance the pileup copies through untouched and no assertion here reads.
    fn bare_read(name: &str, seq: &[u8]) -> ReadMeta {
        ReadMeta {
            seq: seq.to_vec(),
            name: name.to_string(),
            xv: None,
            rx: None,
            mate: 1,
            chrom: "chr1".into(),
            pos: 1,
            mapq: 60,
            flag: 0,
            cigar: "*".into(),
            mate_chrom: "*".into(),
            mate_pos: -1,
            tlen: 0,
            nm: None,
            sa: None,
            fl: String::new(),
            clip: Default::default(),
        }
    }

    /// The pileup draws every fragment that FITS the contig; the caller measures only the ones
    /// this contig WON. Those two sets can differ widely — many drawn rows above a header
    /// counting only a few reads — and until each row said which side it was on, no
    /// per-read number could be checked against what a reader sees.
    #[test]
    fn a_drawn_fragment_the_contig_did_not_win_is_marked_unmeasured() {
        let k = 25;
        let contig = stats_contig();
        let reads = [
            bare_read("won", &contig[0..60]),
            bare_read("lost", &contig[40..100]),
        ];
        let measured: std::collections::HashSet<String> = ["won".to_string()].into_iter().collect();
        let winners: HashMap<String, usize> = [("won".to_string(), 0), ("lost".to_string(), 1)]
            .into_iter()
            .collect();
        let build = |m: Option<&std::collections::HashSet<String>>| {
            build_pileup(
                &contig,
                Some(60),
                0,
                "junction",
                "GENEA",
                "GENEB",
                0,
                1,
                "GENEA::GENEB",
                &reads,
                k,
                &HashMap::new(),
                None,
                None,
                None,
                None,
                m,
                None,
                // The winner map the caller would hand over: "lost" is held by contig 1.
                Some(&winners),
                None,
                &HashMap::new(),
                None,
            )
        };

        let p = build(Some(&measured));
        assert_eq!(p.frags.len(), 2, "both reads should place on the contig");
        assert_eq!(p.n_unmeasured, 1);
        for f in &p.frags {
            assert_eq!(
                f.unmeasured,
                f.name == "lost",
                "{}: marked {} — the flag has to follow the caller's set, not the drawn set",
                f.name,
                f.unmeasured
            );
            // The winner is NAMED on the lost fragment, and only there: a measured fragment
            // carrying a `won_by` would claim this contig lost a read it owns.
            assert_eq!(
                f.won_by,
                (f.name == "lost").then_some(1),
                "{}: won_by {:?}",
                f.name,
                f.won_by
            );
        }

        // No set means the caller measured nothing for this contig. Claiming a fragment is
        // outside a set that does not exist is the same invention as printing a mismatch rate
        // for an unmeasured contig, so nothing is marked.
        let p = build(None);
        assert_eq!(p.n_unmeasured, 0);
        assert!(p.frags.iter().all(|f| !f.unmeasured));
    }

    /// Two sibling contigs sharing a stretch, then diverging (every tenth base differs past it):
    /// the two derivatives of a balanced translocation look like this. A fragment of contig B
    /// whose second mate leaves the shared stretch anchors on contig A through it, and fits A
    /// with a mismatch every ten bases from there on. On A that mate is marked as fitting B
    /// better, and only that mate; a fragment of A itself is drawn as before, and no count moves.
    #[test]
    fn a_mate_that_fits_a_sibling_contig_better_is_marked_on_the_contig_it_misfits() {
        let k = 25;
        let shared = dna(5, 300);
        let tail_a = dna(6, 300);
        let mut tail_b = tail_a.clone();
        for i in (3..tail_b.len()).step_by(10) {
            tail_b[i] = if tail_b[i] == b'A' { b'C' } else { b'A' };
        }
        let ca: Vec<u8> = [&shared[..], &tail_a[..]].concat();
        let cb: Vec<u8> = [&shared[..], &tail_b[..]].concat();
        let mate = |name: &str, n: u8, seq: &[u8]| {
            let mut r = bare_read(name, seq);
            r.mate = n;
            r
        };
        let reads = [
            // B's fragment: mate 1 in the shared stretch (fits both), mate 2 crossing into B's tail.
            mate("of_b", 1, &cb[50..200]),
            mate("of_b", 2, &cb[250..400]),
            // A's own fragment, the same geometry on A.
            mate("of_a", 1, &ca[60..210]),
            mate("of_a", 2, &ca[240..390]),
        ];
        // Contig A's own measured agreement: a clean contig, about one error per thousand bases.
        let st = AlignStats {
            n_reads: 40,
            n_bases: 6000,
            n_mismatch: 6,
            rate: Some(0.001),
            ..AlignStats::default()
        };
        let sibs = PairContigs::new([(0usize, &ca[..]), (1, &cb[..])], k);
        let build = |sib: Option<&PairContigs>| {
            build_pileup(
                &ca,
                None,
                0,
                "junction",
                "GENEA",
                "GENEB",
                0,
                1,
                "GENEA::GENEB",
                &reads,
                k,
                &HashMap::new(),
                None,
                None,
                None,
                Some(&st),
                None,
                None,
                None,
                None,
                &HashMap::new(),
                sib,
            )
        };
        let p = build(Some(&sibs));
        assert_eq!(p.frags.len(), 2, "both fragments place on contig A");
        assert_eq!(p.n_fits_better, 1);
        for f in &p.frags {
            let marks: Vec<(u8, Option<usize>)> =
                f.mates.iter().map(|m| (m.mate, m.fits_better)).collect();
            if f.name == "of_b" {
                assert_eq!(f.fits_better, Some(1), "{marks:?}");
                assert_eq!(marks, vec![(1, None), (2, Some(1))]);
            } else {
                assert_eq!(f.fits_better, None, "{marks:?}");
                assert!(marks.iter().all(|(_, c)| c.is_none()), "{marks:?}");
            }
        }
        // Display only: the same counts with and without the sibling test.
        let q = build(None);
        assert_eq!(
            (q.n_frag_aligned, q.n_unmeasured),
            (p.n_frag_aligned, p.n_unmeasured)
        );
        assert_eq!(q.n_fits_better, 0);
        // On contig B the same B mate fits cleanly and is not marked.
        let on_b = sibs.fits_better_elsewhere(
            1,
            &[(&cb[250..400], {
                let kpos = contig_kmer_pos(&cb, k);
                MateFit::of(&fit_read(&cb[250..400], &cb, &kpos, k).unwrap(), &cb)
            })],
            Some(&st),
        );
        assert_eq!(on_b, vec![None]);
    }

    /// A two-arm fusion contig and an index that labels each arm's k-mers, as a real index does.
    /// Windows spanning the junction are labelled by neither gene — which is what happens on real
    /// data, and is why the flip measure has a junction guard at all.
    fn flip_fixture(k: usize) -> (Vec<u8>, usize, HashMap<u64, u32>) {
        let mut seq = Vec::new();
        let mut x: u64 = 99;
        while seq.len() < 400 {
            x = x
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            seq.push(b"ACGT"[((x >> 33) & 3) as usize]);
        }
        let jx = 200usize;
        let mut k2g = HashMap::new();
        for i in 0..=seq.len() - k {
            let Some(h) = canon(&seq[i..i + k], k) else {
                continue;
            };
            if i + k <= jx {
                k2g.insert(h, 0);
            } else if i >= jx {
                k2g.insert(h, 1);
            }
        }
        (seq, jx, k2g)
    }

    /// The measure that separates "a noisy read of THIS contig" from "a read of something else".
    ///
    /// Both reads below carry exactly one substitution and so exactly one mismatch. The only
    /// difference is what the substituted base's k-mers ARE: in one they belong to the contig's
    /// other gene, in the other they belong to nothing. A mismatch rate cannot tell those apart;
    /// that is the whole reason this measure exists, so it is what the test asserts.
    #[test]
    fn a_flip_is_a_mismatch_whose_kmers_name_the_other_gene() {
        let k = 25;
        let (contig, jx, mut k2g) = flip_fixture(k);
        let span = 20..90; // wholly inside the A arm, far from the junction guard
        let clean = contig[span.clone()].to_vec();
        let hit = 35usize; // read offset of the substitution -> contig column 55

        // Same read, same single substitution, twice over: once with the new k-mers belonging to
        // gene B, once with them belonging to nothing.
        let mut mutated = clean.clone();
        mutated[hit] = if mutated[hit] == b'A' { b'C' } else { b'A' };
        let novel: Vec<u64> = (0..=mutated.len() - k)
            .filter_map(|i| canon(&mutated[i..i + k], k))
            .filter(|h| !k2g.contains_key(h))
            .collect();
        assert_eq!(
            novel.len(),
            k,
            "the substitution should break exactly the k windows covering it"
        );

        let stats = |reads: &[FlipRead<'_>], k2g: &HashMap<u64, u32>| {
            contig_flip_stats(&contig, Some(jx), reads, k, k2g, None, 0, 1)
        };

        // Unlabelled: a mismatch, and nothing more. `.` is not a gene, so there is nothing to
        // contradict — the read never claims to be from anywhere.
        let st = stats(
            &[FlipRead {
                name: "unlabelled",
                seq: &mutated,
                fl: &crate::fusions::fusion_layout_track(&mutated, k, &k2g, 0, 1),
            }],
            &k2g,
        );
        assert_eq!(st.n_flip, 0, "an unlabelled mismatch is not a flip");
        assert!(st.n_compared > 0, "the rest of the read must be comparable");

        // The same bases, now belonging to gene B. The contig says gene A at those columns.
        for h in &novel {
            k2g.insert(*h, 1);
        }
        let st = stats(
            &[
                FlipRead {
                    name: "clean",
                    seq: &clean,
                    fl: &crate::fusions::fusion_layout_track(&clean, k, &k2g, 0, 1),
                },
                FlipRead {
                    name: "chimeric",
                    seq: &mutated,
                    fl: &crate::fusions::fusion_layout_track(&mutated, k, &k2g, 0, 1),
                },
            ],
            &k2g,
        );
        assert_eq!(st.n_frag, 2, "both reads place and compare");
        assert_eq!(st.n_flip_frag, 1, "only one of them contradicts the contig");
        assert_eq!(st.per_frag.len(), 1);
        let cols = &st.per_frag["chimeric"];
        assert_eq!(
            cols.len(),
            k,
            "every window covering the substitution flips"
        );
        assert_eq!(st.n_flip, k);
        // The columns are the windows that COVER the substituted base, at the contig offset the
        // read placed at -- not the base's own column, and not the read's coordinates.
        let base_col = span.start + hit;
        assert_eq!(*cols.first().unwrap(), base_col - (k - 1));
        assert_eq!(*cols.last().unwrap(), base_col);
        assert!(st.rate.unwrap() > 0.0);
    }

    /// The failure this measure shipped with: it was scored over the reads a contig WON, and a
    /// read whose labels contradict the contig is a poor fit here by construction, so the
    /// competition hands it to a sibling and its flips are never counted. A contig whose panel
    /// shows fragments visibly contradicting it could then read zero flips.
    ///
    /// So: a read that `assign_reads_to_contigs` awards elsewhere must still contribute its
    /// flips to every contig it PLACES on.
    #[test]
    fn a_read_a_sibling_contig_wins_still_counts_its_flips() {
        let k = 25;
        let (contig, jx, mut k2g) = flip_fixture(k);
        // A second contig made of the read's own sequence, so the competition prefers it by a
        // wide margin -- the shape of the real case, where the read shared 15 of its k-mers
        // with the contig it was drawn on and 85 with a sibling.
        let span = 20..90;
        let mut read = contig[span.clone()].to_vec();
        let hit = 35usize;
        read[hit] = if read[hit] == b'A' { b'C' } else { b'A' };
        for i in 0..=read.len() - k {
            if let Some(h) = canon(&read[i..i + k], k) {
                k2g.entry(h).or_insert(1); // the substitution's k-mers name gene B
            }
        }
        let sibling = read.clone();
        let owned = assign_reads_to_contigs(&[&contig, &sibling], &[&read], k);
        assert_eq!(
            owned[0],
            Vec::<usize>::new(),
            "fixture must reproduce the loss: contig 0 has to LOSE this read"
        );
        assert_eq!(owned[1], vec![0]);

        // Measured anyway, because it places here.
        let st = contig_flip_stats(
            &contig,
            Some(jx),
            &[FlipRead {
                name: "lost-the-competition",
                seq: &read,
                fl: &crate::fusions::fusion_layout_track(&read, k, &k2g, 0, 1),
            }],
            k,
            &k2g,
            None,
            0,
            1,
        );
        assert_eq!(
            st.n_flip, k,
            "the read a sibling won still contradicts THIS contig"
        );
        assert_eq!(st.n_flip_frag, 1);
    }

    /// The seed criterion repooling actually needs: a foreign fragment whose differing bases
    /// form k-mers belonging to NOTHING carries no flip — `contig_flip_stats` scores it 0 —
    /// but it still disagrees base by base, and this counts that.
    #[test]
    fn a_mismatch_dense_fragment_with_no_flips_is_still_a_misfit() {
        let k = 25;
        let (contig, jx, k2g) = flip_fixture(k);
        let span = 20..90;
        let clean = contig[span.clone()].to_vec();
        let mut foreign = clean.clone();
        // Five substitutions, CLUSTERED: spaced wider than k they would leave no clean k-mer
        // window anywhere and the read could not anchor at all. Clustered, the flanks anchor it
        // -- which is also what a foreign read looks like: a contiguous stretch of somewhere
        // else, not error sprinkled evenly. Their k-mers are in no gene, so no flip is possible.
        for &pos in &[40usize, 42, 44, 46, 48] {
            foreign[pos] = if foreign[pos] == b'A' { b'C' } else { b'A' };
        }
        let reads = [
            FlipRead {
                name: "clean",
                seq: &clean,
                fl: &crate::fusions::fusion_layout_track(&clean, k, &k2g, 0, 1),
            },
            FlipRead {
                name: "foreign",
                seq: &foreign,
                fl: &crate::fusions::fusion_layout_track(&foreign, k, &k2g, 0, 1),
            },
        ];
        // Invisible to flips...
        let st = contig_flip_stats(&contig, Some(jx), &reads, k, &k2g, None, 0, 1);
        assert_eq!(st.n_flip, 0, "unassigned k-mers must not flip");
        // ...counted here.
        let mm = fragment_misfit(&contig, &reads, k);
        assert_eq!(mm.get("clean"), Some(&0));
        assert_eq!(mm.get("foreign"), Some(&5));
    }

    /// A window that spans the breakpoint belongs to neither gene, so whichever label the two
    /// sides' different rescue rules happen to give it says nothing about the read. Without this
    /// guard the reads that MAKE the call -- the ones crossing the junction -- would score flips.
    ///
    /// Tested by running the SAME read twice, once with the junction declared and once without.
    /// A spanning read that merely matches the contig would prove nothing here: its k-mers are
    /// the contig's, so it cannot flip with or without a guard.
    #[test]
    fn windows_at_the_junction_are_not_counted() {
        let k = 25;
        let (contig, jx, mut k2g) = flip_fixture(k);
        // Placed across the breakpoint, with one substitution 10 bases into the B arm. Every
        // window covering it starts within k of the junction, so a working guard drops all of
        // them; the columns from the junction on are labelled B by the contig.
        let span = jx - 30..jx + 50;
        let mut read = contig[span.clone()].to_vec();
        let hit = 40usize; // contig column jx + 10
        read[hit] = if read[hit] == b'A' { b'C' } else { b'A' };
        // ...and the new k-mers belong to gene A, contradicting the B arm they sit on.
        for i in 0..=read.len() - k {
            if let Some(h) = canon(&read[i..i + k], k) {
                k2g.entry(h).or_insert(0);
            }
        }
        let run = |j: Option<usize>| {
            contig_flip_stats(
                &contig,
                j,
                &[FlipRead {
                    name: "spanning",
                    seq: &read,
                    fl: &crate::fusions::fusion_layout_track(&read, k, &k2g, 0, 1),
                }],
                k,
                &k2g,
                None,
                0,
                1,
            )
        };

        // Guard off: the contradiction is there to be found, and is found.
        let off = run(None);
        assert_eq!(
            off.n_flip,
            11,
            "columns {jx}..={} -- where the contig says B and the read says A",
            jx + 10
        );

        // Guard on: the same columns, all within k of the junction, all dropped.
        let on = run(Some(jx));
        assert_eq!(on.n_flip, 0, "junction-adjacent flips must not be counted");
        assert!(
            on.n_compared > 0 && on.n_compared < off.n_compared,
            "the guard should drop the junction window band and nothing else \
             (compared {} with the guard, {} without)",
            on.n_compared,
            off.n_compared
        );
    }

    /// A 120 bp contig with no repeated k-mer, so reads anchor unambiguously.
    fn stats_contig() -> Vec<u8> {
        let mut s = Vec::new();
        let mut x: u64 = 1;
        while s.len() < 120 {
            x = x
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            s.push(b"ACGT"[((x >> 33) & 3) as usize]);
        }
        s
    }

    #[test]
    fn identical_reads_have_no_mismatch() {
        let contig = stats_contig();
        let r = &contig[10..90];
        let reads: Vec<&[u8]> = vec![r, r, r, r];
        let st = contig_align_stats(&contig, &reads, 25);
        assert_eq!(st.n_reads, 4);
        assert_eq!(st.n_mismatch, 0);
        assert_eq!(st.rate, Some(0.0));
        assert_eq!(st.frac_clean, Some(1.0));
        assert_eq!(st.n_hot_cols, 0);
        assert_eq!(st.conc, None); // no mismatches ⇒ concentration undefined, not 0
    }

    /// Every read differing at the SAME contig column is a collapsed second locus: the column
    /// goes hot and concentration is 1. This is the paralog/homology signature.
    #[test]
    fn a_shared_substitution_makes_one_hot_column_and_full_concentration() {
        let contig = stats_contig();
        let mut variant = contig[10..90].to_vec();
        let col = 40usize; // contig column 50
        variant[col] = if contig[10 + col] == b'A' { b'C' } else { b'A' };
        let reads: Vec<&[u8]> = vec![&variant, &variant, &variant, &variant];
        let st = contig_align_stats(&contig, &reads, 25);
        assert_eq!(st.n_reads, 4);
        assert_eq!(
            st.n_mismatch, 4,
            "one shared substitution across four reads"
        );
        assert_eq!(st.n_hot_cols, 1);
        assert_eq!(st.conc, Some(1.0));
    }

    /// An `N` is a NO-CALL, not a mismatch.
    ///
    /// It used to be both: counted in the numerator (`ch != contig[col]`) AND the denominator.
    /// That inflated `rate` against a ceiling as tight as `--max-contig-mm-rate 0.005`, and it
    /// made an N-heavy read look dirty when it is merely uninformative.
    #[test]
    fn an_n_is_not_a_mismatch() {
        let contig = stats_contig();
        let mut read = contig[10..90].to_vec();
        for b in &mut read[30..35] {
            *b = b'N';
        }
        let reads: Vec<&[u8]> = vec![&read, &read, &read, &read];
        let st = contig_align_stats(&contig, &reads, 25);
        assert_eq!(st.n_reads, 4);
        assert_eq!(st.n_mismatch, 0, "no-calls must not count as disagreement");
        assert_eq!(st.rate, Some(0.0));
        assert_eq!(
            st.n_ambig, 20,
            "5 no-calls in each of 4 reads, reported not dropped"
        );
        assert_eq!(
            st.n_bases,
            4 * 80 - 20,
            "no-calls leave the denominator too — keeping them would dilute the rate and make \
             an N-heavy read look CLEANER than a fully-called one"
        );
        assert_eq!(st.frac_clean, Some(1.0));
    }

    /// The failure mode that actually matters: a column every read declines to call must not
    /// register as a minor-allele column.
    ///
    /// `conc` is read as "a second locus collapsed into this contig". A column of `N` is the
    /// opposite — nobody called a base there. Counting no-calls as mismatches made an
    /// unsequenced column indistinguishable from a paralog, in the one metric whose whole job
    /// is telling those apart.
    #[test]
    fn a_column_of_no_calls_is_not_a_minor_allele_column() {
        let contig = stats_contig();
        let mut read = contig[10..90].to_vec();
        read[40] = b'N'; // contig column 50, in every read
        let reads: Vec<&[u8]> = vec![&read, &read, &read, &read];
        let st = contig_align_stats(&contig, &reads, 25);
        // Asserted FIRST, because it is the claim this test is named for: counting no-calls as
        // mismatches makes this column hot (4 of 4 reads "disagree"), and an assertion ordered
        // after n_ambig would report the bookkeeping failure instead of the misdiagnosis.
        assert_eq!(
            st.n_hot_cols, 0,
            "an unsequenced column is not a second locus"
        );
        assert_eq!(st.n_ambig, 4);
        assert_eq!(
            st.conc, None,
            "no mismatches at all ⇒ concentration undefined"
        );
        assert_eq!(st.rate, Some(0.0));
    }

    /// Any non-ACGT code is a no-call, not just `N` — and a soft-masked base is a base.
    ///
    /// Matching on the four real bases rather than blacklisting `N` is what makes this hold: a
    /// code nobody anticipated becomes a no-call rather than a mismatch against whatever the
    /// contig happens to say.
    #[test]
    fn iupac_codes_are_no_calls_and_case_is_not_a_mismatch() {
        let contig = stats_contig();
        let mut read = contig[10..90].to_vec();
        read[20] = b'R'; // purine — ambiguous
        read[21] = b'Y'; // pyrimidine — ambiguous
        read[22] = read[22].to_ascii_lowercase(); // soft-masked, but a real base
        let reads: Vec<&[u8]> = vec![&read];
        let st = contig_align_stats(&contig, &reads, 25);
        assert_eq!(
            st.n_ambig, 2,
            "R and Y are no-calls; the lower-case base is not"
        );
        assert_eq!(
            st.n_mismatch, 0,
            "a soft-masked base agrees with its upper-case contig base"
        );
    }

    /// An `N` in the CONTIG is equally uncomparable — the direction of the no-call does not
    /// change what it means.
    #[test]
    fn an_n_in_the_contig_is_also_a_no_call() {
        let mut contig = stats_contig();
        let read = contig[10..90].to_vec();
        contig[50] = b'N'; // after slicing the read, so the read keeps its real base
        let reads: Vec<&[u8]> = vec![&read, &read, &read, &read];
        let st = contig_align_stats(&contig, &reads, 25);
        assert_eq!(
            st.n_mismatch, 0,
            "the contig declined to call, not the read"
        );
        assert_eq!(st.n_ambig, 4);
    }

    /// The same total mismatch count spread across distinct columns is sequencing error: no
    /// column clears the minor-allele bar, so concentration is 0. `rate` alone cannot tell these
    /// two cases apart — which is why `conc` exists.
    ///
    /// Also pins [`MIN_COL_ALT`]: with four placed reads a lone erroneous base is exactly
    /// `HOT_COL_FRAC`, so without the two-disagreeing-reads rule every one of these singletons
    /// would register as a hot column and this case would be indistinguishable from the one above.
    #[test]
    fn scattered_substitutions_are_not_concentrated() {
        let contig = stats_contig();
        let base = contig[10..90].to_vec();
        let flip = |b: u8| if b == b'A' { b'C' } else { b'A' };
        let mut reads_owned: Vec<Vec<u8>> = Vec::new();
        for (i, at) in [20usize, 30, 45, 60].iter().enumerate() {
            let mut v = base.clone();
            v[*at] = flip(v[*at]);
            assert!(i < 4);
            reads_owned.push(v);
        }
        let reads: Vec<&[u8]> = reads_owned.iter().map(|v| v.as_slice()).collect();
        let st = contig_align_stats(&contig, &reads, 25);
        assert_eq!(st.n_reads, 4);
        assert_eq!(
            st.n_mismatch, 4,
            "same total as the shared-substitution case"
        );
        assert_eq!(
            st.n_hot_cols, 0,
            "each mismatch is a singleton in its column"
        );
        assert_eq!(st.conc, Some(0.0));
        // Identical `rate`, opposite `conc` — the discrimination lives entirely in the profile.
        let mut variant = base.clone();
        variant[40] = flip(variant[40]);
        let shared: Vec<&[u8]> = vec![&variant, &variant, &variant, &variant];
        let st2 = contig_align_stats(&contig, &shared, 25);
        assert_eq!(st.rate, st2.rate);
        assert_ne!(st.conc, st2.conc);
    }

    /// A single read IS the contig it assembled, so its rate is 0 by construction. The metric
    /// must still report `n_reads` so a consumer can refuse to trust it.
    #[test]
    fn single_read_rate_is_degenerate_but_reports_its_support() {
        let contig = stats_contig();
        let r = &contig[0..60];
        let st = contig_align_stats(&contig, &[r], 25);
        assert_eq!(st.n_reads, 1);
        assert_eq!(st.rate, Some(0.0));
    }

    /// An indel must not read as a long mismatch run: the gapped fallback realigns the tail, so
    /// a one-base insertion costs no mismatches.
    #[test]
    fn an_insertion_does_not_inflate_the_mismatch_rate() {
        let contig = stats_contig();
        let mut read = contig[5..85].to_vec();
        read.insert(40, b'A');
        let st = contig_align_stats(&contig, &[&read], 25);
        assert_eq!(st.n_reads, 1);
        assert!(
            st.n_mismatch <= 1,
            "insertion should be absorbed as a gap, got {} mismatches",
            st.n_mismatch
        );
    }

    #[test]
    fn unanchored_reads_are_not_counted() {
        let contig = stats_contig();
        let junk = vec![b'A'; 80]; // shares no k-mer with the contig
        let st = contig_align_stats(&contig, &[&junk], 25);
        assert_eq!(st.n_reads, 0);
        assert_eq!(st.rate, None);
        assert_eq!(st.frac_clean, None);
    }

    #[test]
    fn gapped_align_recovers_a_single_insertion() {
        // contig: ...GGGG...; read has one extra base inserted mid-way.
        let contig = b"ACGTACGTACGTACGT".to_vec();
        let mut read = contig.clone();
        read.insert(8, b'A'); // insertion at column 8
        let (start, aln, ins, clip_lead, clip_trail) = gapped_align(&read, &contig, 0, 10).unwrap();
        assert_eq!(start, 0);
        // Every contig column is consumed as a match (no deletions), one insertion recorded.
        assert!(!aln.contains('-'));
        assert_eq!(ins.len(), 1);
        assert_eq!(ins[0].1, "A");
        // An interior insertion is not overhang: nothing is soft-clipped at either end.
        assert_eq!((clip_lead.as_str(), clip_trail.as_str()), ("", ""));
    }

    /// Overhang past the contig is returned as the clipped flank, not silently discarded.
    ///
    /// The report shows the whole read and bolds the part the contig accounts for, which it
    /// can only do if the unaccounted part survives the alignment.
    #[test]
    fn gapped_align_returns_the_overhanging_flanks() {
        let contig = b"ACGTACGTACGTACGT".to_vec();
        // The read is the contig with junk on both ends and an interior insertion, so the
        // gapped path (not the ungapped one) handles it.
        let mut read = b"TTTTT".to_vec();
        let mut core = contig.clone();
        core.insert(8, b'A');
        read.extend_from_slice(&core);
        read.extend_from_slice(b"GGGGG");
        let (_start, _aln, ins, clip_lead, clip_trail) =
            gapped_align(&read, &contig, -5, 10).unwrap();
        assert_eq!(
            clip_lead, "TTTTT",
            "leading overhang is clipped, and returned"
        );
        assert_eq!(clip_trail, "GGGGG", "as is the trailing overhang");
        assert_eq!(ins.len(), 1, "the INTERIOR insertion is still an insertion");
    }

    #[test]
    fn gene_track_labels_a_then_b_with_case_for_multicopy() {
        // First 8-mer → gene 3 (A, genome-unique), last 8-mer → gene 7 (B, multi-copy). The two
        // k-mers are canonically distinct and not reverse complements of each other.
        let seq = b"AAAAAAACAAAAAAAG";
        let k = 8;
        let ha = canon(&seq[0..8], k).unwrap();
        let hb = canon(&seq[8..16], k).unwrap();
        assert_ne!(ha, hb, "fixture must use canonically-distinct k-mers");
        let mut k2g: HashMap<u64, u32> = HashMap::new();
        k2g.insert(ha, 3);
        k2g.insert(hb, 7);
        let mut uniq = std::collections::HashSet::new();
        uniq.insert(ha); // only the A k-mer is genome-unique
        let tr = gene_track(seq, k, &k2g, Some(&uniq), 3, 7, None);
        assert_eq!(tr.chars().next().unwrap(), 'A'); // unique → upper-case
        assert_eq!(tr.chars().last().unwrap(), 'b'); // multi-copy → lower-case
    }

    /// A third panel gene's k-mer must carry the same unique/multi-copy distinction A and B do.
    /// It did not: the symbol was written lower-case, so `to_ascii_lowercase` was a no-op and
    /// every third-gene k-mer rendered `x` whether it was genome-unique or not.
    #[test]
    fn a_third_gene_kmer_distinguishes_unique_from_multi_copy() {
        let seq = b"AAAAAAACAAAAAAAG";
        let k = 8;
        let ha = canon(&seq[0..8], k).unwrap();
        let hb = canon(&seq[8..16], k).unwrap();
        let mut k2g: HashMap<u64, u32> = HashMap::new();
        k2g.insert(ha, 11); // neither the A nor the B gene of this pair
        k2g.insert(hb, 11);
        let mut uniq = std::collections::HashSet::new();
        uniq.insert(ha);
        let tr = gene_track(seq, k, &k2g, Some(&uniq), 3, 7, None);
        assert_eq!(tr.chars().next().unwrap(), 'X', "genome-unique third gene");
        assert_eq!(tr.chars().last().unwrap(), 'x', "multi-copy third gene");
    }

    /// The `C` symbol, and the constraint that makes it unambiguous: a k-mer carrying a gene
    /// label came OUT of the index, which was built FROM the reference, so it is in the genome
    /// by construction and can never be novel. `C` can therefore only ever refine `.`.
    #[test]
    fn novel_kmers_are_marked_c_and_only_where_no_gene_label_applies() {
        use crate::reference_kmers::Builder;
        let k = 23;
        // A "genome" of one locus, and a contig made of that locus plus a stretch that is in no
        // genome at all — the shape of a junction or an insertion.
        let genome = {
            let mut x = 12345u64 | 1;
            (0..2_000)
                .map(|_| {
                    x ^= x << 13;
                    x ^= x >> 7;
                    x ^= x << 17;
                    b"ACGT"[(x >> 33) as usize % 4]
                })
                .collect::<Vec<u8>>()
        };
        let b = Builder::new(k as u8, 4_000, 16);
        let mut n = 0u64;
        for (kmer, _) in crate::kmer::kmer_iter(&genome, k) {
            b.insert(kmer);
            n += 1;
        }
        let rk = b.finish(n);

        let mut contig = genome[0..100].to_vec();
        contig.extend_from_slice(b"TTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT"); // in no genome
        contig.extend_from_slice(&genome[100..200]);

        // The first window is a gene-A k-mer AND in the genome; label must win over novelty,
        // which is not a conflict because that combination is the only one possible.
        let mut k2g: HashMap<u64, u32> = HashMap::new();
        k2g.insert(canon(&contig[0..k], k).unwrap(), 3);

        let tr = gene_track(&contig, k, &k2g, None, 3, 7, Some(&rk));
        assert_eq!(tr.chars().next().unwrap(), 'A', "gene label, not C");
        assert!(
            tr.contains('C'),
            "the inserted stretch must be marked: {tr}"
        );
        // Every C sits in the poly-T region or the windows straddling it — never inside the
        // reference-derived flanks.
        for (i, ch) in tr.char_indices() {
            if ch == 'C' {
                assert!(
                    i + k > 100 && i < 140,
                    "a C at {i} is outside the inserted stretch: {tr}"
                );
            }
        }
        // Without a filter there are no Cs at all — the symbol means "checked and absent",
        // never "not looked at".
        assert!(!gene_track(&contig, k, &k2g, None, 3, 7, None).contains('C'));
    }

    /// A window with a non-ACGT base cannot be looked up, so it is `N` — distinct from `.`,
    /// which now means only "in the genome but off panel".
    #[test]
    fn an_uncallable_window_is_n_not_a_dot() {
        let k = 8;
        let seq = b"AAAAAAAANAAAAAAAA";
        let tr = gene_track(seq, k, &HashMap::new(), None, 3, 7, None);
        assert!(
            tr.contains('N'),
            "a window spanning the N must render N: {tr}"
        );
        assert_eq!(tr.chars().next().unwrap(), '.', "a clean window is still .");
    }
}

#[cfg(test)]
mod indel_extent_tests {
    use super::{contig_kmer_pos, place_detailed};

    /// Two copies of ONE molecule must cover the same contig interval even when one carries a
    /// homopolymer deletion.
    ///
    /// The failure shape: several copies of one molecule, every one spanning the whole contig
    /// and carrying the same UMI after duplex normalisation, yet the panel reporting TWO
    /// distinct start positions, because one copy carried a short deletion at the head of an
    /// A-homopolymer.
    ///
    /// The extent was `[off, off + read_len)`, mixing a contig coordinate with a READ length.
    /// A read with an internal deletion votes for two offsets; the modal one wins and shifts
    /// by the deletion length, moving BOTH ends. A deletion longer than `DUP_WINDOW` made a copy
    /// register as an independent molecule, so `dup_ratio` read low and the contig could clear a
    /// duplication ceiling it should have failed.
    #[test]
    fn a_homopolymer_deletion_does_not_move_a_read_s_extent() {
        // A contig with a homopolymer partway along.
        let contig: Vec<u8> = b"GCACTCTAGCCTGGATGACAGAGCAAGACACTGTCTCAAAAAAAAAAAAACAAAACAAAAAAAAGAGGACAGAAAACCCTTAGGGTACTAGGGACGACTGAGGAATTCCCAGCTGAAGCAGTGGCAACTCCAAAGTTGGTGCTCCCTACCACC".to_vec();
        let k = 23;
        let kpos = contig_kmer_pos(&contig, k);

        // The clean copy: the whole contig.
        let clean = contig.clone();
        // The same molecule, read with 4 bases dropped from the homopolymer at offset 37.
        let mut deleted = contig[..37].to_vec();
        deleted.extend_from_slice(&contig[41..]);

        let pc = place_detailed(&clean, &kpos, k).expect("clean read places");
        let pd = place_detailed(&deleted, &kpos, k).expect("deleted read places");

        assert_eq!(
            (pc.ext_lo, pc.ext_hi),
            (0, contig.len() as i64),
            "the clean copy covers the whole contig"
        );
        assert_eq!(
            (pd.ext_lo, pd.ext_hi),
            (pc.ext_lo, pc.ext_hi),
            "a 4 bp deletion must not move either end — the read covers 4 MORE contig bases \
             than its own length, which `off + read_len` cannot express"
        );
        // The old behaviour, kept here as the thing being ruled out: the modal offset itself
        // still shifts, and the naive extent built from it still splits the pair.
        let naive_clean = (pc.off, pc.off + pc.seq.len() as i64);
        let naive_del = (pd.off, pd.off + pd.seq.len() as i64);
        assert_ne!(
            naive_clean, naive_del,
            "if these ever agree the fixture no longer reproduces the bug and the test above \
             proves nothing"
        );
    }

    /// The same correction, for an insertion. Deletions and insertions displace the modal
    /// offset in OPPOSITE directions, so a fix derived from one can be exactly wrong for the
    /// other; extrapolating each end from the k-mer nearest it is neutral to which it was.
    #[test]
    fn an_insertion_does_not_move_a_read_s_extent_either() {
        let contig: Vec<u8> = b"GCACTCTAGCCTGGATGACAGAGCAAGACACTGTCTCAAAAAAAAAAAAACAAAACAAAAAAAAGAGGACAGAAAACCCTTAGGGTACTAGGGACGACTGAGGAATTCCCAGCTGAAGCAGTGGCAACTCCAAAGTTGGTGCTCCCTACCACC".to_vec();
        let k = 23;
        let kpos = contig_kmer_pos(&contig, k);

        let clean = contig.clone();
        let mut inserted = contig[..37].to_vec();
        inserted.extend_from_slice(b"AAAA");
        inserted.extend_from_slice(&contig[37..]);

        let pc = place_detailed(&clean, &kpos, k).expect("clean read places");
        let pi = place_detailed(&inserted, &kpos, k).expect("inserted read places");
        assert_eq!(
            (pi.ext_lo, pi.ext_hi),
            (pc.ext_lo, pc.ext_hi),
            "a 4 bp insertion must not move either end"
        );
    }

    /// A repeat hit far from the read's real placement must not drag an end out to it.
    /// Over-merging is the opposite failure and just as wrong: distinct molecules would
    /// collapse and `dup_ratio` would be OVERstated.
    #[test]
    fn a_distant_repeat_hit_does_not_stretch_the_extent() {
        // The same 30 bp block twice, 400 bp apart — a read matching the first copy must not
        // have its extent pulled to the second.
        let block = "GCACTCTAGCCTGGATGACAGAGCAAGACACTGTCTCAAAG";
        let filler_a = "TCGGATCTTGACCTAGGCATTGACCATGGTCAAGCTTAGGCATCGGATCAGGCATTAGCCTAGGACTTGACCATGGTCAAGCTTAGGCATCGGATCAAAC";
        let contig: Vec<u8> =
            format!("{block}{filler_a}{filler_a}{filler_a}{filler_a}{block}").into_bytes();
        let k = 23;
        let kpos = contig_kmer_pos(&contig, k);
        let read = contig[..60].to_vec();
        let p = place_detailed(&read, &kpos, k).expect("read places");
        assert!(
            p.ext_hi - p.ext_lo < 200,
            "extent {}..{} was stretched to a repeat copy; it must stay near the read's own \
             length ({})",
            p.ext_lo,
            p.ext_hi,
            read.len()
        );
    }
}

/// Static checks on `fusion_report_template.html`, which `cargo test` would otherwise never
/// look inside: the page is JavaScript that only runs in a browser.
#[cfg(test)]
mod template_contract_tests {
    const TEMPLATE: &str = include_str!("fusion_report_template.html");

    /// Number of elements of the JavaScript array literal whose `[` is at byte `open`.
    ///
    /// A small scanner, not a parser: it skips string, template and comment text, tracks
    /// bracket nesting (including `${...}` inside template literals), and counts the non-empty
    /// segments between top-level commas, so a trailing comma adds nothing.
    fn array_literal_len(src: &str, open: usize) -> usize {
        let b = src.as_bytes();
        assert_eq!(b[open], b'[', "array literal must start at a `[`");
        // Open constructs: `[`, `(`, `{`, a template literal `` ` ``, or a `$` substitution.
        let mut stack: Vec<u8> = vec![b'['];
        let (mut i, mut seg_start, mut n) = (open + 1, open + 1, 0usize);
        let count_seg = |from: usize, to: usize, n: &mut usize| {
            if !src[from..to].trim().is_empty() {
                *n += 1;
            }
        };
        while i < b.len() {
            let c = b[i];
            if stack.last() == Some(&b'`') {
                match c {
                    b'\\' => i += 1,
                    b'`' => {
                        stack.pop();
                    }
                    b'$' if b.get(i + 1) == Some(&b'{') => {
                        stack.push(b'$');
                        i += 1;
                    }
                    _ => {}
                }
                i += 1;
                continue;
            }
            match c {
                b'"' | b'\'' => {
                    i += 1;
                    while i < b.len() && b[i] != c {
                        if b[i] == b'\\' {
                            i += 1;
                        }
                        i += 1;
                    }
                }
                b'`' => stack.push(b'`'),
                b'/' if b.get(i + 1) == Some(&b'/') => {
                    while i < b.len() && b[i] != b'\n' {
                        i += 1;
                    }
                }
                b'/' if b.get(i + 1) == Some(&b'*') => {
                    i += src[i..].find("*/").expect("unterminated comment") + 1;
                }
                b'[' | b'(' | b'{' => stack.push(c),
                b']' | b')' | b'}' => {
                    stack.pop();
                    if stack.is_empty() {
                        count_seg(seg_start, i, &mut n);
                        return n;
                    }
                }
                b',' if stack.len() == 1 => {
                    count_seg(seg_start, i, &mut n);
                    seg_start = i + 1;
                }
                _ => {}
            }
            i += 1;
        }
        panic!("unterminated array literal at byte {open}");
    }

    /// The report's data sits inside a `<script>`; no value may end it or open a comment.
    #[test]
    fn embedded_json_cannot_close_the_script() {
        let v = serde_json::json!({"sample": "</script><!--x", "qname": "r<1>&2", "n": 1});
        let safe = super::script_safe_json(serde_json::to_string(&v).unwrap());
        assert!(!safe.contains('<'), "{safe}");
        let back: serde_json::Value = serde_json::from_str(&safe).unwrap();
        assert_eq!(back, v, "escaping must not change the parsed value");
        assert_eq!(TEMPLATE.matches("/*__REPORT_DATA__*/").count(), 1);
        assert!(TEMPLATE.contains("<script>/*__REPORT_DATA__*/</script>"));
    }

    #[test]
    fn the_array_scanner_counts_what_a_browser_would() {
        let n = |s: &str| array_literal_len(s, 0);
        assert_eq!(n("[]"), 0);
        assert_eq!(n("[a,b,]"), 2, "a trailing comma adds no element");
        assert_eq!(n(r#"[f(a,b),"x,y",'z,]',[1,2]]"#), 4);
        assert_eq!(
            n("[`a,${f(1,[2,3])},b`,c]"),
            2,
            "template text and substitutions"
        );
        assert_eq!(n("[`${`${x}`}`,y]"), 2, "nested templates");
        assert_eq!(n("[a, // x,y\n b /* c,d */]"), 2, "comments hold no commas");
        assert_eq!(n(r#"["a\"],b",c]"#), 2, "escaped quote");
    }

    /// Every rendered table row has exactly one cell per header.
    ///
    /// Each table declares its headers as `const XCOLS=[...]`, builds a row's `const cells=[...]`
    /// and fills the row with `fillRow(tr,XCOLS,cells)`. A cells array one entry longer than its
    /// headers shifted every value after the extra entry under the wrong header, with no error
    /// anywhere; this is the static half of the guard (`fillRow` refuses such a row at render
    /// time).
    #[test]
    fn every_template_table_has_one_cell_per_header() {
        let t = TEMPLATE;
        let mut checked = Vec::new();
        for (pos, _) in t.match_indices("fillRow(tr,") {
            if t[..pos].ends_with("function ") {
                continue; // the helper's own definition
            }
            let name = t[pos + "fillRow(tr,".len()..]
                .split(',')
                .next()
                .unwrap()
                .trim();
            assert!(
                name.ends_with("COLS"),
                "fillRow at byte {pos} takes a header array named *COLS, got {name:?}"
            );
            let decl = format!("const {name}=[");
            let d = t
                .find(&decl)
                .unwrap_or_else(|| panic!("no `{decl}` declaration"));
            let n_cols = array_literal_len(t, d + decl.len() - 1);
            let c = t[..pos]
                .rfind("const cells=[")
                .unwrap_or_else(|| panic!("fillRow({name}) has no preceding `const cells=[`"));
            assert!(
                !t[c..pos].contains("fillRow(tr,"),
                "fillRow({name}) must be filled from its own cells array"
            );
            let n_cells = array_literal_len(t, c + "const cells=".len());
            assert_eq!(
                n_cells, n_cols,
                "table {name}: {n_cells} cells for {n_cols} headers — every value after the \
                 drift would render under the wrong header"
            );
            checked.push(name.to_string());
        }
        assert!(
            checked.len() >= 4,
            "expected every report table to be filled through fillRow, found {checked:?}"
        );
        // No table may bypass the guard: the only cell-by-index fill is fillRow's own.
        assert_eq!(
            t.matches("innerHTML=cells[i]").count(),
            1,
            "a table row is filled by index outside fillRow, where nothing checks the count"
        );
    }
}

#[cfg(test)]
mod provenance_tests {
    use super::{html_escape, utc_iso8601};

    #[test]
    fn utc_timestamps_are_civil_dates() {
        assert_eq!(utc_iso8601(0), "1970-01-01T00:00:00Z");
        assert_eq!(utc_iso8601(951_782_400), "2000-02-29T00:00:00Z", "leap day");
        assert_eq!(utc_iso8601(1_790_000_000), "2026-09-21T14:13:20Z");
        assert_eq!(utc_iso8601(-1), "1969-12-31T23:59:59Z");
    }

    #[test]
    fn html_escape_covers_markup_and_quotes() {
        assert_eq!(
            html_escape(r#"<a href="x">&'</a>"#),
            "&lt;a href=&quot;x&quot;&gt;&amp;&#39;&lt;/a&gt;"
        );
    }
}
