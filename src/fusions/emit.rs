//! The caller's file outputs: the calls TSV, `FusionRecord` and its Parquet encoding,
//! the `FilterSet` vocabulary, the assembly-seams TSV, and the contigs FASTA + novel-runs
//! TSV writer (which also stamps THE per-contig verdict every scored output reads).
//! Nothing here measures — every number is handed in, written once, in one format each.

use std::collections::HashMap;
use std::path::Path;

use anyhow::{Context, Result};
use arrow::array::{ArrayRef, Int32Array, StringArray};
use arrow::datatypes::{DataType, Field, Schema};
use arrow::record_batch::RecordBatch;
use parquet::arrow::ArrowWriter;
use parquet::basic::Compression;
use parquet::file::properties::WriterProperties;
use tracing::info;

use crate::fusion_index::FusionIndex;
use crate::fusion_noise::CallBackground;
use std::sync::Arc;

use super::measure::ContigEvidence;
use super::vaf::CallVaf;
use super::{contig_role, fusion_pair_label, AsmRead, PairContigMetrics};

// ─── TSV output ───────────────────────────────────────────────────────────────

/// Format an optional float for the TSV, `NA` when absent.
pub(super) fn fmt_opt(v: Option<f64>, decimals: usize) -> String {
    v.map(|x| format!("{x:.decimals$}"))
        .unwrap_or_else(|| "NA".to_string())
}

/// One row of the calls TSV, in its column order. The parquet's columns are the same values,
/// typed; the TSV adds the per-record VAF and contig columns. (The chimera-background columns
/// moved to `write_fusion_background` after v0.1.28, audit 7 C7-015.)
pub(super) fn write_fusion_tsv(
    rows: &[CallRow],
    vafs: &[Option<CallVaf>],
    contig_lens: &[Option<i64>],
    contig_mms: &[Option<crate::fusion_report::AlignStats>],
    // Per record: its junctions past the junction gate (`n_pass_junctions`).
    n_pass_junctions: &[usize],
    // Per record: its representative junction's `panel_unique_arm`.
    panel_unique: &[String],
    output: &Path,
) -> Result<()> {
    use std::io::Write;
    let mut w = crate::out_file::OutFile::create(output)
        .with_context(|| format!("failed to create TSV: {}", output.display()))?;
    writeln!(w, "sample_id\tgene_a\tgene_b\tchrom_a\tchrom_b\tsupporting_fragments\tn_spanning_reads\tn_coherent_fragments\tfilter\tpartner_order\tn_unique_anchored\tvaf\tvaf_ci_lo\tvaf_ci_hi\tcontig_len\tcontig_mm_rate\tcontig_mm_conc\tcontig_mm_hot\tcontig_mm_reads\tcontig_mm_ambig\tn_unassembled_fragments\tcall_class\tnamed_margin\tnamed_thin_margin\tnamed_molecules\tnamed_tail_len\tcall_classes\tpair_filter\tbridge_ids\tbridge_molecules\tbridge_span\tnamed_id\tfilter_reason\tnamed_orientation\tnamed_orientation_reason\torientation_conflict\tn_pass_junctions\tpanel_unique_arm")?;
    let na = || "NA".to_string();
    for r in rows {
        let n_unique = r
            .n_unique_anchored
            .map(|v| v.to_string())
            .unwrap_or_else(na);
        // The per-record columns exist only where the pair path measured the gene pair. A row
        // with no pair record (a bridged or named call the pair path never saw) reads NA.
        let v = r.record.and_then(|i| vafs[i].as_ref());
        let clen = r.record.and_then(|i| contig_lens[i]);
        let cmm = r.record.and_then(|i| contig_mms[i].as_ref());
        // Compact VAF = the combined estimate (rich detail in the VAF TSV): the
        // inverse-variance-weighted mean of the two breakpoint sides' raw VAFs. NOT noise-
        // corrected: `vaf_for_call` passes expected_noise = 0.0, so it still carries chimeric
        // contamination.
        let (vaf, vaf_lo, vaf_hi) = match v {
            Some(cv) => (
                Some(cv.combined.vaf),
                Some(cv.combined.ci_lo),
                Some(cv.combined.ci_hi),
            ),
            None => (None, None, None),
        };
        // Max assembled contig length for this call (--fusion-contigs-output or
        // --fusion-novel-kmers-output; assembly runs either way); NA otherwise.
        let contig_len = clen.map(|v| v.to_string()).unwrap_or_else(na);
        // Read-vs-contig agreement on the representative contig (same flag gate as contig_len).
        // `contig_mm_reads` is not decoration: mm_rate is 0 by construction on a single placed
        // read and near-0 for two or three, so it must be read against this count.
        let (mm_rate, mm_conc, mm_hot, mm_reads, mm_ambig) = match cmm {
            Some(m) => (
                fmt_opt(m.rate, 5),
                fmt_opt(m.conc, 3),
                m.n_hot_cols.to_string(),
                m.n_reads.to_string(),
                m.n_ambig.to_string(),
            ),
            None => (na(), na(), na(), na(), na()),
        };
        let named = r.named.as_ref();
        let bridge = r.bridge.as_ref();
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            r.sample_id,
            r.gene_a,
            r.gene_b,
            r.chrom_a,
            r.chrom_b,
            r.supporting_fragments,
            r.n_spanning_reads
                .map_or_else(|| "NA".to_string(), |n| n.to_string()),
            r.n_coherent_fragments,
            r.filter,
            r.partner_order,
            n_unique,
            fmt_opt(vaf, 5),
            fmt_opt(vaf_lo, 5),
            fmt_opt(vaf_hi, 5),
            contig_len,
            mm_rate,
            mm_conc,
            mm_hot,
            mm_reads,
            mm_ambig,
            r.n_unassembled_fragments,
            r.call_class.as_str(),
            named.map(|n| n.margin.to_string()).unwrap_or_else(na),
            named
                .map(|n| if n.thin_margin { "yes" } else { "no" }.to_string())
                .unwrap_or_else(na),
            named.map(|n| n.n_molecules.to_string()).unwrap_or_else(na),
            named.map(|n| n.tail_len.to_string()).unwrap_or_else(na),
            r.call_classes_str(),
            r.pair_filter.clone().unwrap_or_else(na),
            r.bridge_ids_str().unwrap_or_else(na),
            bridge.map(|b| b.n_molecules.to_string()).unwrap_or_else(na),
            bridge.map(|b| b.span.to_string()).unwrap_or_else(na),
            named.map(|n| n.id.clone()).unwrap_or_else(na),
            r.filter_reason,
            r.named_orientation.clone().unwrap_or_else(na),
            named
                .map(|n| n.orientation_reason.to_string())
                .unwrap_or_else(na),
            r.orientation_conflict
                .map(|c| if c { "yes" } else { "no" }.to_string())
                .unwrap_or_else(na),
            r.record
                .map(|i| n_pass_junctions[i].to_string())
                .unwrap_or_else(na),
            r.record
                .map(|i| panel_unique[i].clone())
                .unwrap_or_else(na),
        )?;
    }
    w.commit()
}

/// The specific reason behind a pair's rolled-up `filter`: the filter itself on `PASS` and
/// `nocontig`, else the REPRESENTATIVE junction's own verdict (`representative`, the junction
/// the row's vaf, contig_mm_*, panel_unique_arm and the breakpoints TSV describe), since
/// `lowfrag` is the rollup label for every contig-level rejection. With no representative (no
/// junction eligible) the dominant one, index 0 (most spanning fragments). *Change after
/// v0.1.29 (docs audit A5-34):* it was always index 0, so a rejected row's reason and its
/// measurements could describe two junctions.
pub(super) fn filter_reason(
    filter: &FilterSet,
    verdicts: Option<&[super::filters::JunctionVerdict]>,
    representative: Option<usize>,
) -> String {
    if filter.is_pass() || filter.as_str() == "nocontig" {
        return filter.to_string();
    }
    verdicts
        .and_then(|v| v.get(representative.unwrap_or(0)))
        .map(|j| j.reason.to_string())
        .unwrap_or_else(|| filter.to_string())
}

// ─── The call row: every call class, one representation ───────────────────────

/// Which detection route made a call. Declaration order is the precedence used to name the
/// class that CARRIES a row found by several routes: the first class whose own verdict passes.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) enum CallClass {
    /// A two-gene call of the pair path (a fragment carries both genes' k-mers).
    Pair,
    /// Two breakends of different genes chained across an inserted segment (`--breakends`).
    Bridged,
    /// A one-gene breakend whose partner was named from its genome-unique tail
    /// (`--breakend-names`).
    NamedBreakend,
}

impl CallClass {
    pub(crate) fn as_str(self) -> &'static str {
        match self {
            CallClass::Pair => "pair",
            CallClass::Bridged => "bridged",
            CallClass::NamedBreakend => "named_breakend",
        }
    }
}

/// One named-breakend call as the call rows carry it.
pub(crate) struct NamedCallRow {
    /// `NB<n>`, the same identifier the VCF and the HTML report use.
    pub(crate) id: String,
    /// Canonical (ascending gene-index) pair.
    pub(crate) pair_key: (u32, u32),
    /// A tied partner (`named::partners_at`): the pair-key index it stands for and its A/B label
    /// (`GENE1/GENE2`), which every name this call contributes uses in place of that one gene's
    /// name. `None` when the partner is one gene.
    pub(crate) partner_label: Option<(u32, String)>,
    /// (5' gene, 3' gene) from the breakend's sequence geometry (`named::orient`); `None` when
    /// undetermined.
    pub(crate) five_three: Option<(u32, u32)>,
    /// `5to3`, or why the order is undetermined (`antisense`, `strand_unknown`).
    pub(crate) orientation_reason: &'static str,
    /// Fragments carrying the named junction.
    pub(crate) n_fragments: usize,
    pub(crate) n_molecules: usize,
    pub(crate) margin: usize,
    pub(crate) thin_margin: bool,
    pub(crate) tail_len: usize,
    /// Where the named junction sits (`NamedSite`): what decides whether it is one of the pair
    /// path's junctions. `None` when not known.
    pub(crate) site: Option<NamedSite>,
}

/// A named call's junction in the terms a pair junction's walls are in: the named gene's wall
/// and the side of it the gene's own bases lie on, and the partner's first base and the direction
/// the partner's sequence runs from it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct NamedSite {
    /// The named gene (an index into the pair key).
    pub(crate) gene: u32,
    /// The gene's wall, 1-based: its last base, the end that gives any microhomology to the
    /// gene (the pair junction's walls do the same).
    pub(crate) wall: i64,
    /// The gene's own bases lie BELOW the wall (the foreign sequence follows it on the reference).
    pub(crate) gene_below: bool,
    /// The partner's first base past any untemplated bases, 1-based.
    pub(crate) partner_pos: i64,
    /// The partner's sequence runs toward HIGHER coordinates from `partner_pos`.
    pub(crate) partner_up: bool,
    /// Bases both references explain at the wall (exact microhomology): the pair junction gives
    /// them to the partner too, the named call only to the gene, so the partner's position may
    /// differ by this many.
    pub(crate) microhomology: i64,
}

/// One of the pair path's PASS junctions (own verdict), as a named call is compared with it:
/// its walls with their sides (pair-key order) and its contig's 5'->3' reading at those walls.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct JunctionSite {
    /// The junction's index in its pair's `JunctionCall` list: what the VCF's `J<n>` event of
    /// that junction is looked up by (`KS_NAME_JUNCTION`).
    pub(crate) ji: usize,
    pub(crate) walls: crate::fusion_junctions::Walls,
    /// Gene A (`pair_key.0`) is the 5' partner at this junction (`Some(true)`), gene B is, or
    /// neither is determined.
    pub(crate) five: Option<bool>,
}

/// Whether named call `n` (pair key `pk`) is the DNA junction a pair junction's `walls` describe:
/// the named gene's wall within `MERGE_WALL_TOL` of that gene's wall ON THE SAME SIDE, and the
/// partner's first base within `MERGE_WALL_TOL` plus the named call's microhomology of the
/// partner's wall, its sequence running the same way.
///
/// The side is not optional. A balanced reciprocal's two derivatives break each gene in the same
/// place; a named call at the reciprocal junction sits a few bases from the pair junction's walls
/// and differs only in which side of each break it keeps.
pub(crate) fn named_is_junction(
    n: &NamedSite,
    pk: (u32, u32),
    walls: &crate::fusion_junctions::Walls,
) -> bool {
    let tol = crate::fusion_junctions::MERGE_WALL_TOL;
    let (Some(a), Some(b), Some(fa), Some(fb)) = (walls.a, walls.b, walls.fwd_a, walls.fwd_b)
    else {
        return false;
    };
    // From the named gene's side of the junction. A contig read forward puts gene A's bases
    // below its wall and gene B's above its own; read from B's side, B's bases lie below its
    // wall when the contig reads B in reverse, and A's sequence runs away from the junction
    // downward when the contig reads A forward.
    let (gene_wall, gene_below, partner_wall, partner_up) = if n.gene == pk.0 {
        (a, fa, b, fb)
    } else if n.gene == pk.1 {
        (b, !fb, a, !fa)
    } else {
        return false;
    };
    n.gene_below == gene_below
        && n.partner_up == partner_up
        && (n.wall - gene_wall).abs() <= tol
        && (n.partner_pos - partner_wall).abs() <= tol + n.microhomology
}

/// One bridged fusion as the call rows carry it (genes in canonical index order).
pub(crate) struct BridgedCallRow {
    /// `BR<n>`, the same identifier the breakends TSV, the VCF and the HTML report use.
    pub(crate) id: String,
    /// Canonical (ascending gene-index) pair.
    pub(crate) pair_key: (u32, u32),
    /// The weaker arm's fragments: the claim is only as strong as its weaker half.
    pub(crate) n_fragments: usize,
    /// The weaker arm's independent molecules.
    pub(crate) n_molecules: usize,
    /// The bracketed segment's length in bases, signed (`Bridge::span`: 0 when the arms abut,
    /// negative when they cross). The segment between the two arm placements is inferred from
    /// the reference; no read spans it.
    pub(crate) span: i64,
}

/// One call, whatever route made it: the ONE representation the calls parquet and the calls
/// TSV are both written from, so the two cannot disagree about which fusions were called.
///
/// A gene pair found by several routes is ONE row. The identity and support columns come from
/// the pair path's record when there is one (so a pair row is what it always was), else from the
/// carrying class. Every class that found the pair is listed in `call_classes`, and each class's
/// own evidence keeps its own columns — nothing a route found is dropped to make the row.
pub(crate) struct CallRow {
    /// Canonical (ascending gene-index) pair: the key the classes are merged on.
    pub(crate) pair_key: (u32, u32),
    /// Index into the pair-path records, when the pair path had a candidate for this pair.
    pub(crate) record: Option<usize>,
    pub(crate) sample_id: String,
    pub(crate) gene_a: String,
    pub(crate) gene_b: String,
    pub(crate) chrom_a: String,
    pub(crate) chrom_b: String,
    pub(crate) supporting_fragments: i32,
    /// The pair path's per-read spanning count; `None` (NA) on a row the pair path never saw
    /// (bridged-only, named-only), whose `supporting_fragments` is its class's junction fragments
    /// (audit 7 C7-048: it carried that fragment count too, under a per-read name).
    pub(crate) n_spanning_reads: Option<i32>,
    pub(crate) n_coherent_fragments: i32,
    /// The CALL's verdict: `PASS` when any class passes, else the pair path's own verdict.
    pub(crate) filter: String,
    /// `5to3` (the pair's junction contigs, or the named call's on a row only naming found),
    /// `named_5to3` (a pair row the pair path left at `index`, ordered by its merged named call
    /// at one of its junctions), `reciprocal` (both orientations observed: the pair's PASS
    /// junctions name both genes as the 5' partner, or the pair path's order and a named call at
    /// a different junction do; gene-index order), or `index` (no order determined: gene-index
    /// order).
    pub(crate) partner_order: String,
    pub(crate) n_unique_anchored: Option<i32>,
    pub(crate) n_unassembled_fragments: i32,
    /// The class that carries the call (see `CallClass` for the precedence).
    pub(crate) call_class: CallClass,
    /// Every class that found this gene pair, in precedence order.
    pub(crate) call_classes: Vec<CallClass>,
    /// The pair path's own verdict, `None` when the pair path had no candidate.
    pub(crate) pair_filter: Option<String>,
    /// The specific reason behind `filter`: `PASS` when the call passes, else the pair path's
    /// `filter_reason` (see `FusionRecord::filter_reason`).
    pub(crate) filter_reason: String,
    /// Every bridged fusion of this pair; `bridge` is the strongest of them.
    pub(crate) bridge_ids: Vec<String>,
    pub(crate) bridge: Option<BridgedCallRow>,
    pub(crate) named: Option<NamedCallRow>,
    /// The named call's `5'::3'` gene pair; `None` when there is no named call or its order is
    /// undetermined.
    pub(crate) named_orientation: Option<String>,
    /// Set on a row with both a pair-path record and a named call: `true` when the named call IS
    /// one of the pair path's PASS junctions (`named_is_junction`) and the two read that one
    /// junction's 5' partner differently. `false` otherwise: they agree, either makes no claim,
    /// or the named call is a different junction (whose opposite order makes the row
    /// `reciprocal`, not a conflict).
    pub(crate) orientation_conflict: Option<bool>,
    /// The pair junction the named call IS (`JunctionSite::ji`), when it is one of the pair path's
    /// PASS junctions: the junction `orientation_conflict` compares it with, and the VCF's
    /// `KS_NAME_JUNCTION`. `None` otherwise.
    pub(crate) named_junction: Option<usize>,
}

impl CallRow {
    pub(crate) fn call_classes_str(&self) -> String {
        self.call_classes
            .iter()
            .map(|c| c.as_str())
            .collect::<Vec<_>>()
            .join(",")
    }

    pub(crate) fn bridge_ids_str(&self) -> Option<String> {
        (!self.bridge_ids.is_empty()).then(|| self.bridge_ids.join(","))
    }

    /// The call as `5'::3'` where some route determined the order, and which route: `5to3` (the
    /// pair's junction contigs, the row's own order), `named_5to3` (the named call's order,
    /// adopted by a pair row the pair path could not orient), `reciprocal` (both orders,
    /// `A::B with reciprocal B::A`), or `named_breakend` (the named
    /// call's order on a row that keeps gene-index order, e.g. a bridged row). `None` when no
    /// route determined it: the genes are then in gene-index order and must not be read 5'::3'.
    /// A named order that CONFLICTS with the pair path's never replaces the row's own.
    pub(crate) fn five_three_label(&self) -> Option<(String, &'static str)> {
        match self.partner_order.as_str() {
            "5to3" => Some((format!("{}::{}", self.gene_a, self.gene_b), "5to3")),
            "named_5to3" => Some((format!("{}::{}", self.gene_a, self.gene_b), "named_5to3")),
            // Both orientations observed; the first written is gene-index order, not a claim
            // that it is the main one.
            "reciprocal" => Some((
                format!(
                    "{a}::{b} with reciprocal {b}::{a}",
                    a = self.gene_a,
                    b = self.gene_b
                ),
                "reciprocal",
            )),
            _ => match (&self.named_orientation, self.orientation_conflict) {
                (Some(o), c) if c != Some(true) => Some((o.clone(), "named_breakend")),
                _ => None,
            },
        }
    }
}

/// Merge every call class into one row per gene pair.
///
/// Row order: the pair-path records in their own order (so pair rows keep their positions), then
/// gene pairs found only by bridging, in bridge order, then pairs found only by naming, in naming
/// order. Deterministic: every input is already in a deterministic order.
pub(crate) fn build_call_rows(
    records: &[FusionRecord],
    bridged: Vec<BridgedCallRow>,
    named: Vec<NamedCallRow>,
    sample_id: &str,
    gene_names: &[String],
    gene_chroms: &[String],
    // Each pair's PASS junctions (own verdict), for comparing a named call with the junction it
    // is, if it is one of them.
    pass_junctions: &HashMap<(u32, u32), Vec<JunctionSite>>,
) -> Vec<CallRow> {
    let mut rows: Vec<CallRow> = records
        .iter()
        .enumerate()
        .map(|(i, r)| CallRow {
            pair_key: r.pair_key,
            record: Some(i),
            sample_id: r.sample_id.clone(),
            gene_a: r.gene_a.clone(),
            gene_b: r.gene_b.clone(),
            chrom_a: r.chrom_a.clone(),
            chrom_b: r.chrom_b.clone(),
            supporting_fragments: r.supporting_fragments,
            n_spanning_reads: Some(r.n_spanning_reads),
            n_coherent_fragments: r.n_coherent_fragments,
            filter: r.filter.to_string(),
            partner_order: r.partner_order.clone(),
            n_unique_anchored: r.n_unique_anchored,
            n_unassembled_fragments: r.n_unassembled_fragments,
            call_class: CallClass::Pair,
            call_classes: vec![CallClass::Pair],
            pair_filter: Some(r.filter.to_string()),
            filter_reason: r.filter_reason.clone(),
            bridge_ids: Vec::new(),
            bridge: None,
            named: None,
            named_orientation: None,
            orientation_conflict: None,
            named_junction: None,
        })
        .collect();
    let mut by_key: HashMap<(u32, u32), usize> = rows
        .iter()
        .enumerate()
        .map(|(i, r)| (r.pair_key, i))
        .collect();
    // A row for a pair the pair path never saw: canonical gene order, no pair-path measurement.
    // The support columns are the carrying class's junction fragments, so a consumer summing
    // `supporting_fragments` stays in fragments; `n_coherent_fragments` and `n_unassembled_fragments`
    // are 0 because no read carries both genes' k-mers — that is why the pair path is blind.
    let fresh = |pk: (u32, u32), class: CallClass, n_fragments: usize| CallRow {
        pair_key: pk,
        record: None,
        sample_id: sample_id.to_string(),
        gene_a: gene_names[pk.0 as usize].clone(),
        gene_b: gene_names[pk.1 as usize].clone(),
        chrom_a: gene_chroms[pk.0 as usize].clone(),
        chrom_b: gene_chroms[pk.1 as usize].clone(),
        supporting_fragments: n_fragments as i32,
        n_spanning_reads: None,
        n_coherent_fragments: 0,
        filter: "PASS".to_string(),
        partner_order: "index".to_string(),
        n_unique_anchored: None,
        n_unassembled_fragments: 0,
        call_class: class,
        call_classes: Vec::new(),
        pair_filter: None,
        filter_reason: "PASS".to_string(),
        bridge_ids: Vec::new(),
        bridge: None,
        named: None,
        named_orientation: None,
        orientation_conflict: None,
        named_junction: None,
    };
    let mut bridged_only: Vec<usize> = Vec::new();
    for b in bridged {
        let i = *by_key.entry(b.pair_key).or_insert_with(|| {
            rows.push(fresh(b.pair_key, CallClass::Bridged, b.n_fragments));
            bridged_only.push(rows.len() - 1);
            rows.len() - 1
        });
        let row = &mut rows[i];
        row.bridge_ids.push(b.id.clone());
        // The strongest bridge of the pair describes it: most molecules, then fragments; the
        // first on a tie, so the choice follows the chainer's own deterministic order.
        let stronger = row
            .bridge
            .as_ref()
            .is_none_or(|cur| (b.n_molecules, b.n_fragments) > (cur.n_molecules, cur.n_fragments));
        if stronger {
            row.bridge = Some(b);
        }
    }
    // A row the bridges made counts the fragments of the bridge that describes it, the one
    // `bridge_molecules` and `bridge_span` read (docs audit A5-16: it was the first bridge's);
    // every bridge stays in `bridge_ids`, each with its own breakends-TSV row.
    for &i in &bridged_only {
        if let Some(b) = rows[i].bridge.as_ref() {
            rows[i].supporting_fragments = b.n_fragments as i32;
        }
    }
    for n in named {
        // A tied partner is shown by its A/B label wherever this call names it.
        let name = |g: u32| match &n.partner_label {
            Some((p, label)) if *p == g => label.clone(),
            _ => gene_names[g as usize].clone(),
        };
        let mut new_row = false;
        let i = *by_key.entry(n.pair_key).or_insert_with(|| {
            let mut r = fresh(n.pair_key, CallClass::NamedBreakend, n.n_fragments);
            r.gene_a = name(n.pair_key.0);
            r.gene_b = name(n.pair_key.1);
            rows.push(r);
            new_row = true;
            rows.len() - 1
        });
        let row = &mut rows[i];
        if let Some((five, three)) = n.five_three {
            row.named_orientation = Some(format!("{}::{}", name(five), name(three)));
            // A row only naming found takes the named call's 5'->3' order. A row another class
            // also found keeps its name (a pair row the pair path oriented is what it always was;
            // a bridged row keeps its canonical order), and `named_orientation` carries the named
            // order beside it. A pair row the pair path left at `index` is the exception below.
            if new_row {
                row.gene_a = name(five);
                row.gene_b = name(three);
                row.chrom_a = gene_chroms[five as usize].clone();
                row.chrom_b = gene_chroms[three as usize].clone();
                row.partner_order = "5to3".to_string();
            }
        }
        if let Some(ri) = row.record {
            let r = &records[ri];
            let pk = n.pair_key;
            // Which of the pair path's PASS junctions this named call IS, if any. A named call and
            // a pair junction are compared only when they are the same DNA junction: a named call
            // at the RECIPROCAL junction reads the opposite 5' partner because it is the other
            // derivative, which is no disagreement about either.
            let sites = pass_junctions.get(&pk).map(Vec::as_slice).unwrap_or(&[]);
            let same = n
                .site
                .as_ref()
                .and_then(|s| sites.iter().find(|j| named_is_junction(s, pk, &j.walls)));
            let named_five = n.five_three.map(|(f, _)| f);
            let gene5 = |a_is_5: bool| if a_is_5 { pk.0 } else { pk.1 };
            row.orientation_conflict = Some(matches!(
                (same.and_then(|j| j.five), named_five),
                (Some(a5), Some(f)) if gene5(a5) != f
            ));
            row.named_junction = same.map(|j| j.ji);
            match r.partner_order.as_str() {
                // The pair path could not orient this pair and the named call did: the row takes
                // the named 5'->3' order, and `named_5to3` says where the order came from — when
                // the named call is one of the pair's PASS junctions, or the pair path has none
                // (the named call is then the call's only junction). A named call at a different
                // junction orders that junction, not the one the pair path passed. Only the ORDER
                // of the two genes (and their chromosomes) changes; which calls exist and their
                // verdicts do not. The row's own chrom values are swapped rather than re-read, so
                // they stay the record's.
                "index" if sites.is_empty() || same.is_some() => {
                    if let Some(five) = named_five {
                        if row.gene_a != gene_names[five as usize] {
                            std::mem::swap(&mut row.gene_a, &mut row.gene_b);
                            std::mem::swap(&mut row.chrom_a, &mut row.chrom_b);
                        }
                        row.partner_order = "named_5to3".to_string();
                    }
                }
                // The pair path names one 5' partner and a named call at a DIFFERENT junction
                // names the other: the fusion and its reciprocal were both observed. Reported as
                // `reciprocal`, in gene-index order, like a pair whose own PASS junctions name
                // both.
                "5to3" if same.is_none() => {
                    let pair_five = gene5(r.gene_a_is_pair_key_0);
                    if named_five.is_some_and(|f| f != pair_five) {
                        if !r.gene_a_is_pair_key_0 {
                            std::mem::swap(&mut row.gene_a, &mut row.gene_b);
                            std::mem::swap(&mut row.chrom_a, &mut row.chrom_b);
                        }
                        row.partner_order = "reciprocal".to_string();
                    }
                }
                _ => {}
            }
        }
        // `NameReport::calls` already keeps one call per pair (the best-supported tail).
        row.named = Some(n);
    }
    for row in &mut rows {
        let pair_pass = row.pair_filter.as_deref() == Some("PASS");
        let mut classes = Vec::new();
        if row.pair_filter.is_some() {
            classes.push(CallClass::Pair);
        }
        if row.bridge.is_some() {
            classes.push(CallClass::Bridged);
        }
        if row.named.is_some() {
            classes.push(CallClass::NamedBreakend);
        }
        // Bridged and named calls exist only when they passed their own gates, so the first
        // passing class is the pair path when it passed, else the first other class present.
        let carrier = classes
            .iter()
            .copied()
            .find(|&c| c != CallClass::Pair || pair_pass)
            .unwrap_or(CallClass::Pair);
        if carrier != CallClass::Pair {
            row.filter = "PASS".to_string();
            row.filter_reason = "PASS".to_string();
        }
        row.call_class = carrier;
        row.call_classes = classes;
    }
    rows
}

// ─── Parquet output ───────────────────────────────────────────────────────────

pub(crate) struct FusionRecord {
    // Not written to output — used to rebuild fusion_label after filtering.
    pub(crate) pair_key: (u32, u32),
    pub(crate) sample_id: String,
    pub(crate) gene_a: String,
    pub(crate) gene_b: String,
    pub(crate) chrom_a: String,
    pub(crate) chrom_b: String,
    pub(crate) supporting_fragments: i32,
    // Junction-coherence counts (from --min-coherent-fragments filter).
    // n_spanning_reads counts reads where gene2_idx matches the fusion partner,
    // including reads where the partner-side anchor is < min_anchor_kmers (those
    // reads are spanning but not coherent). Use n_coherent_fragments as the
    // quality-gated signal; n_spanning_reads is a raw sensitivity indicator.
    pub(crate) n_spanning_reads: i32,
    /// Fragments (qnames) with at least one coherent spanning read.
    pub(crate) n_coherent_fragments: i32,
    // VCF-style filter status: "PASS" by default, or a `;`-joined set of failed-filter
    // IDs. Rows are never dropped — the label lets downstream tools include or exclude
    // them.
    pub(crate) filter: FilterSet,
    /// The specific reason behind `filter`: `PASS`, `nocontig`, or — when junctions assembled
    /// but none passed (`lowfrag`) — the dominant junction's own contig-level verdict.
    pub(crate) filter_reason: String,
    // How gene_a/gene_b are ordered: "5to3" when the biological 5'->3' orientation was
    // read from the pair's junction contigs (gene_a is the 5'/donor partner), or "index" when it
    // could not be determined and partners fall back to gene-index order. Distinguishes a
    // biologically meaningful order from an arbitrary one for downstream readers.
    pub(crate) partner_order: String,
    /// Whether `gene_a`/`chrom_a` still describe `pair_key.0`. Starts `true`; set `false` by
    /// `reorient_five_prime_three_prime` when it swaps the A/B fields to present 5'->3' order.
    /// `pair_key` is never reordered, so after a swap the two disagree — and consumers that need
    /// to map a displayed side back to a gene INDEX (e.g. `write_fusion_junction_calls`, which
    /// looks up each side's locus in the index) must consult this rather than comparing
    /// `gene_a` against `index.gene_names[pair_key.0]`. That name comparison is ambiguous
    /// whenever both partners carry the same gene name.
    pub(crate) gene_a_is_pair_key_0: bool,
    // Supporting fragments anchored by a genome-unique (genome_copies==1) k-mer on the
    // higher-uniqueness partner — the raw evidence behind the unique-anchor filter. The
    // denominator is `supporting_fragments`, so n_unique_anchored / supporting_fragments is the
    // unique-anchored fraction; any threshold can be applied offline without re-running.
    // Some(_) only when uniqueness tracking ran (--min-unique-anchor-reads > 0 or
    // --emit-unique-anchor with a --check-genome-uniqueness index); None ("NA") otherwise,
    // so a strict/untracked run is not misread as "0 unique anchors".
    pub(crate) n_unique_anchored: Option<i32>,
    /// Supporting fragments that claimed NO contig of this pair — the orphan count.
    ///
    /// Under contig-first evidence a fragment contributes only to the contigs its molecule
    /// spans, so a fragment that places on none of them contributes nowhere. That is
    /// correct (it is evidence for no particular junction) but it is also invisible: the
    /// pair's `supporting_fragments` still counts it, while every contig's statistics are
    /// computed without it. A call can therefore look well supported at pair level and be
    /// starved at junction level, which is exactly the shape that falls through the
    /// breakpoint tiers into `chimera`.
    ///
    /// `n_unassembled_fragments / supporting_fragments` is the fraction of a call's evidence that
    /// no contig could account for. A pair with no A->B contig at all has every fragment
    /// orphaned, which is the honest reading: nothing assembled.
    ///
    /// Named for read-pairs (fragments), not gene pairs.
    pub(crate) n_unassembled_fragments: i32,
}

impl FusionRecord {
    /// True when the call passed every filter — the VCF-style set is empty (serialized "PASS").
    pub(crate) fn is_pass(&self) -> bool {
        self.filter.is_pass()
    }

    /// Single-label compatibility view: the highest-precedence failed filter, or "PASS".
    /// Used by the per-sample summary/report counts and pileup selection that predate the
    /// VCF-set model and must stay byte-identical to the old first-wins label. Falls back to
    /// the first token for a set of only-unknown IDs (e.g. a future reason not yet ranked).
    pub(crate) fn primary_filter(&self) -> &str {
        self.filter.primary_filter()
    }

    /// Every filter ID in the set except the primary (verdict) one — the composed detail the
    /// umbrella label hides (chimera sub-reasons, plus any additional filters). Empty for PASS.
    pub(crate) fn secondary_filters(&self) -> Vec<String> {
        self.filter.secondary_filters()
    }

    /// `(gene, chrom)` of `pair_key.0` and of `pair_key.1`, whatever order the 5'->3'
    /// reorientation left `gene_a`/`gene_b` in: the per-junction outputs order these by each
    /// junction's own reading (`contig_geometry::JunctionFrame`), never by the record's.
    pub(crate) fn pair_key_sides(&self) -> ((&str, &str), (&str, &str)) {
        let a = (self.gene_a.as_str(), self.chrom_a.as_str());
        let b = (self.gene_b.as_str(), self.chrom_b.as_str());
        if self.gene_a_is_pair_key_0 {
            (a, b)
        } else {
            (b, a)
        }
    }
}

/// The VCF-style set of failed-filter IDs a `FusionRecord` carries — semantically a set of
/// string tokens (the pair rollup, `from_contigs`, writes `PASS`, `lowfrag` or `nocontig`; the
/// pair-level tokens it was built for, "chimera", "chimera_hub", ..., were removed), serialized as a `;`-joined string
/// ("PASS" when empty) for the Parquet/TSV `filter` column. This newtype replaces the plain
/// `String` the set operations used to re-parse (`.split(';')`) ad hoc at each read site: the
/// set logic (`is_pass`/`has_filter`/`add`/`primary_filter`/`secondary_filters`) now lives here,
/// once, and `FusionRecord`'s identically-named methods are thin delegations so every existing
/// call site (`r.add_filter(..)`, `r.is_pass()`, etc.) is unchanged.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct FilterSet(String);

impl FilterSet {
    /// Precedence for the single-label compatibility view, highest priority first.
    ///
    /// The four PAIR-level stages this ranked — chimera, chimera_hub, samelocus,
    /// no_unique_anchor — are gone; filtering happens per CONTIG now. What remains is the
    /// rollup of contig verdicts, so the ranking is between the two ways a pair can fail to
    /// produce a call at all.
    const PRECEDENCE: [&'static str; 2] = ["nocontig", "lowfrag"];

    /// Roll a pair's CONTIG verdicts up into its own: one per junction, read on the junction's
    /// representative contig (`n_junction_contigs` counts junctions).
    ///
    /// A pair is `PASS` when at least one of its contigs is — the same "admit if ANY"
    /// direction junction-level calling already used, and the only one consistent with a
    /// contig being the unit of calling: one weak isoform beside a strong one must not sink
    /// the pair. `nocontig` (nothing with a junction assembled) is ranked above `lowfrag`
    /// (contigs assembled but none carried enough spanning support) because it is the more
    /// fundamental failure — there was nothing to judge, rather than something judged and
    /// rejected.
    pub(super) fn from_contigs(n_junction_contigs: usize, n_passing: usize) -> Self {
        if n_passing > 0 {
            FilterSet::pass()
        } else if n_junction_contigs == 0 {
            FilterSet("nocontig".to_string())
        } else {
            FilterSet("lowfrag".to_string())
        }
    }

    /// The "PASS" sentinel: a set with no failed-filter IDs.
    pub(super) fn pass() -> Self {
        FilterSet("PASS".to_string())
    }

    /// True when the set is empty (serialized "PASS").
    fn is_pass(&self) -> bool {
        self.0 == "PASS" || self.0.is_empty()
    }

    /// Single-label compatibility view: the highest-precedence failed filter, or "PASS". Falls
    /// back to the first token for a set of only-unknown IDs (e.g. a future reason not yet
    /// ranked in `PRECEDENCE`).
    fn primary_filter(&self) -> &str {
        if self.is_pass() {
            return "PASS";
        }
        for id in Self::PRECEDENCE {
            if let Some(tok) = self.0.split(';').find(|f| *f == id) {
                return tok;
            }
        }
        self.0.split(';').next().unwrap_or("PASS")
    }

    /// Every filter ID in the set except the primary (verdict) one. Empty for PASS.
    fn secondary_filters(&self) -> Vec<String> {
        if self.is_pass() {
            return Vec::new();
        }
        let primary = self.primary_filter();
        self.0
            .split(';')
            .filter(|f| *f != primary)
            .map(String::from)
            .collect()
    }

    /// The raw `;`-joined representation, as written to the Parquet/TSV `filter` column.
    fn as_str(&self) -> &str {
        &self.0
    }
}

impl std::fmt::Display for FilterSet {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}

impl From<&str> for FilterSet {
    fn from(s: &str) -> Self {
        FilterSet(s.to_string())
    }
}

impl PartialEq<str> for FilterSet {
    fn eq(&self, other: &str) -> bool {
        self.0 == other
    }
}

impl PartialEq<&str> for FilterSet {
    fn eq(&self, other: &&str) -> bool {
        self.0 == *other
    }
}

/// Write the calls parquet (`--output`): one row per gene pair any route found (every pair-path
/// candidate, PASS or not, and every passing bridged or named call), the columns of [`CallRow`]
/// the parquet carries (docs/OUTPUTS.md, "Calls parquet").
pub(super) fn write_fusion_parquet(
    rows: &[CallRow],
    output: &Path,
    // The provenance record (version, verdict-affecting parameters, input identities)
    // — stamped as parquet key-value metadata so the deliverable of record is
    // auditable from the file alone. Readable with any parquet tool.
    provenance: &[(String, String)],
) -> Result<()> {
    use arrow::array::{BooleanArray, Int64Array};
    let schema = Arc::new(Schema::new(vec![
        Field::new("sample_id", DataType::Utf8, false),
        Field::new("gene_a", DataType::Utf8, false),
        Field::new("gene_b", DataType::Utf8, false),
        Field::new("chrom_a", DataType::Utf8, false),
        Field::new("chrom_b", DataType::Utf8, false),
        Field::new("supporting_fragments", DataType::Int32, false),
        Field::new("n_spanning_reads", DataType::Int32, true),
        Field::new("n_coherent_fragments", DataType::Int32, false),
        Field::new("filter", DataType::Utf8, false),
        Field::new("partner_order", DataType::Utf8, false),
        Field::new("n_unique_anchored", DataType::Int32, true),
        Field::new("n_unassembled_fragments", DataType::Int32, false),
        Field::new("call_class", DataType::Utf8, false),
        Field::new("call_classes", DataType::Utf8, false),
        Field::new("pair_filter", DataType::Utf8, true),
        Field::new("bridge_ids", DataType::Utf8, true),
        Field::new("bridge_molecules", DataType::Int32, true),
        Field::new("bridge_span", DataType::Int64, true),
        Field::new("named_id", DataType::Utf8, true),
        Field::new("named_margin", DataType::Int32, true),
        Field::new("named_thin_margin", DataType::Boolean, true),
        Field::new("named_molecules", DataType::Int32, true),
        Field::new("named_tail_len", DataType::Int32, true),
        Field::new("filter_reason", DataType::Utf8, false),
        Field::new("named_orientation", DataType::Utf8, true),
        Field::new("named_orientation_reason", DataType::Utf8, true),
        Field::new("orientation_conflict", DataType::Boolean, true),
    ]));

    let file = crate::out_file::OutFile::create(output)
        .with_context(|| format!("failed to create output: {}", output.display()))?;
    let props = WriterProperties::builder()
        .set_compression(Compression::SNAPPY)
        .set_key_value_metadata(Some(
            provenance
                .iter()
                .map(|(k, v)| {
                    parquet::file::metadata::KeyValue::new(format!("kintsugi.{k}"), v.clone())
                })
                .collect(),
        ))
        .build();
    let mut writer = ArrowWriter::try_new(file, Arc::clone(&schema), Some(props))
        .context("failed to create Parquet writer")?;

    let strs = |f: &dyn Fn(&CallRow) -> &str| -> ArrayRef {
        Arc::new(StringArray::from(rows.iter().map(f).collect::<Vec<_>>()))
    };
    let opt_strs = |f: &dyn Fn(&CallRow) -> Option<String>| -> ArrayRef {
        Arc::new(StringArray::from(rows.iter().map(f).collect::<Vec<_>>()))
    };
    let ints = |f: &dyn Fn(&CallRow) -> Option<i32>| -> ArrayRef {
        Arc::new(Int32Array::from(rows.iter().map(f).collect::<Vec<_>>()))
    };
    let batch = RecordBatch::try_new(
        Arc::clone(&schema),
        vec![
            strs(&|r| r.sample_id.as_str()),
            strs(&|r| r.gene_a.as_str()),
            strs(&|r| r.gene_b.as_str()),
            strs(&|r| r.chrom_a.as_str()),
            strs(&|r| r.chrom_b.as_str()),
            ints(&|r| Some(r.supporting_fragments)),
            ints(&|r| r.n_spanning_reads),
            ints(&|r| Some(r.n_coherent_fragments)),
            strs(&|r| r.filter.as_str()),
            strs(&|r| r.partner_order.as_str()),
            ints(&|r| r.n_unique_anchored),
            ints(&|r| Some(r.n_unassembled_fragments)),
            strs(&|r| r.call_class.as_str()),
            opt_strs(&|r| Some(r.call_classes_str())),
            opt_strs(&|r| r.pair_filter.clone()),
            opt_strs(&|r| r.bridge_ids_str()),
            ints(&|r| r.bridge.as_ref().map(|b| b.n_molecules as i32)),
            Arc::new(Int64Array::from(
                rows.iter()
                    .map(|r| r.bridge.as_ref().map(|b| b.span))
                    .collect::<Vec<_>>(),
            )) as ArrayRef,
            opt_strs(&|r| r.named.as_ref().map(|n| n.id.clone())),
            ints(&|r| r.named.as_ref().map(|n| n.margin as i32)),
            Arc::new(BooleanArray::from(
                rows.iter()
                    .map(|r| r.named.as_ref().map(|n| n.thin_margin))
                    .collect::<Vec<_>>(),
            )) as ArrayRef,
            ints(&|r| r.named.as_ref().map(|n| n.n_molecules as i32)),
            ints(&|r| r.named.as_ref().map(|n| n.tail_len as i32)),
            strs(&|r| r.filter_reason.as_str()),
            opt_strs(&|r| r.named_orientation.clone()),
            opt_strs(&|r| r.named.as_ref().map(|n| n.orientation_reason.to_string())),
            Arc::new(BooleanArray::from(
                rows.iter()
                    .map(|r| r.orientation_conflict)
                    .collect::<Vec<_>>(),
            )) as ArrayRef,
        ],
    )
    .context("failed to build record batch")?;

    writer.write(&batch).context("failed to write batch")?;
    let file = writer.into_inner().context("failed to finalize Parquet")?;
    file.commit()
}

/// `--fusion-seams-output`: one row per `k-1` adjacency between two emitted contigs.
///
/// EMIT-ONLY. Nothing reads this back; it exists to answer one question with a number instead of
/// an argument — of the places assembly split a pair into arms, how many were a NON-BRANCHING
/// path the walk fragmented (a merge there asserts nothing the graph does not already say), and
/// how many were a real branch (where a merge would fabricate). `unitig_seam` is that split.
///
/// The contig ordinals match the contigs FASTA, so a row can be taken straight to the sequence.
/// A seam is recorded at assembly, naming its contigs by their ordinals as assembled, and later
/// passes change the list (a reciprocal twin inserted beside its original, repooling's split
/// contigs, extension's longer ends). Each seam is resolved here, through the contigs' permanent
/// IDs (`FusionContig::assembly_id`), to the ordinals the contigs have NOW (audit 8 G3-5: the
/// recorded ordinals were written as they were, so after a twin a row could name the twin, or the
/// next contig, in place of the two that overlap). `seam_status` says what the row can show:
/// `as_assembled` (both contigs present, the left's last `overlap` bases are the right's first),
/// `end_extended` (both present, but the second pass grew one past the join, so the overlap is no
/// longer at their ends), or `contig_rebuilt` (repooling split a contig of the seam; its ordinal
/// and its columns are `.`). The contigs are named as WRITTEN (audit 7 C7-062: 5'->3' where their
/// junction reads a 5' partner): `left_rc` and `right_rc` say which written contig is reverse-
/// complemented for the left's tail to meet the right's head.
pub(super) fn write_fusion_seams<HS: std::hash::BuildHasher + Sync>(
    path: &Path,
    seams: &HashMap<(u32, u32), Vec<crate::fusion_assembly::Seam>>,
    assembled: &HashMap<(u32, u32), Vec<crate::fusion_assembly::FusionContig>>,
    index: &FusionIndex<HS>,
    k: usize,
    sample_id: &str,
    // Each contig's reading, for the frame it is written in (audit 7 C7-062).
    geometry: &super::contig_geometry::Geometry,
) -> Result<()> {
    use crate::fusion_assembly::{FusionContig, KmerGene};
    use std::io::Write;
    let mut w = crate::out_file::OutFile::create(path)
        .with_context(|| format!("failed to create seams TSV: {}", path.display()))?;
    writeln!(
        w,
        "sample_id\tgene_a\tgene_b\tleft_contig\tright_contig\tright_rc\toverlap\t\
         in_degree\tout_degree\tleft_cov\tright_cov\tunitig_seam\tleft_role\tright_role\t\
         left_len\tright_len\tleft_novel\tright_novel\tseam_status\tleft_rc"
    )?;
    let role = |c: &FusionContig| {
        let na = c.kmer_genes.iter().filter(|&&g| g == KmerGene::A).count();
        let nb = c.kmer_genes.iter().filter(|&&g| g == KmerGene::B).count();
        contig_role(na, nb, c.junction_pos.is_some()).to_string()
    };
    // Novel k-mers either side of the join are the junction signature — a seam carrying
    // none is two arms that merely abut.
    let novel = |c: &FusionContig| {
        c.kmer_genes
            .iter()
            .filter(|&&g| g == KmerGene::Neither)
            .count()
    };
    let dot = || ".".to_string();
    let mut n = 0usize;
    let mut unitig = 0usize;
    let mut n_rebuilt = 0usize;
    let mut n_extended = 0usize;
    // Deterministic order: pairs by gene index, then by the seams' as-assembled ordinals.
    let mut keys: Vec<&(u32, u32)> = seams.keys().collect();
    keys.sort();
    for pk in keys {
        let Some(contigs) = assembled.get(pk) else {
            continue;
        };
        // Permanent ID -> the contig's ordinal now.
        let now: HashMap<usize, usize> = contigs
            .iter()
            .enumerate()
            .filter_map(|(i, c)| c.assembly_id.map(|id| (id, i)))
            .collect();
        let mut rows = seams[pk].clone();
        rows.sort_by_key(|s| (s.left, s.right, s.right_rc));
        for s in rows {
            let (li, ri) = (now.get(&s.left).copied(), now.get(&s.right).copied());
            let (a, b) = (li.map(|i| &contigs[i]), ri.map(|i| &contigs[i]));
            let status = match (a, b) {
                (Some(a), Some(b)) => {
                    let head = if s.right_rc {
                        crate::fusions::revcomp(&b.seq)
                    } else {
                        b.seq.clone()
                    };
                    let ov = s.overlap;
                    let meets = a.seq.len() >= ov
                        && head.len() >= ov
                        && a.seq[a.seq.len() - ov..] == head[..ov];
                    if meets {
                        "as_assembled"
                    } else {
                        n_extended += 1;
                        "end_extended"
                    }
                }
                _ => {
                    n_rebuilt += 1;
                    "contig_rebuilt"
                }
            };
            // The seam on the contigs AS WRITTEN (audit 7 C7-062): a contig written reverse-
            // complemented turns its stored end around, so the left one is reverse-complemented
            // (`left_rc`) for its tail to meet the right's head, and the right's own turn adds to
            // the stored `right_rc`. `seam_status` above is the same either way. `.` for a
            // rebuilt side, which has no written frame.
            let flipped = |i: Option<usize>, c: Option<&FusionContig>| {
                i.zip(c).map(|(i, c)| {
                    super::frame::ContigFrame::new(geometry.contig(*pk, i).five_prime, c.seq.len())
                        .flipped()
                })
            };
            let left_rc = flipped(li, a).map_or_else(dot, |f| f.to_string());
            let right_rc = flipped(ri, b).map_or_else(dot, |f| (s.right_rc != f).to_string());
            let ord = |i: Option<usize>| i.map_or_else(dot, |i| i.to_string());
            let col = |c: Option<&FusionContig>, f: &dyn Fn(&FusionContig) -> String| {
                c.map_or_else(dot, f)
            };
            if s.is_unitig_seam() {
                unitig += 1;
            }
            n += 1;
            writeln!(
                w,
                "{sample_id}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{status}\t{left_rc}",
                index.gene_names[pk.0 as usize],
                index.gene_names[pk.1 as usize],
                ord(li),
                ord(ri),
                right_rc,
                s.overlap,
                s.in_degree,
                s.out_degree,
                s.left_cov,
                s.right_cov,
                s.is_unitig_seam(),
                col(a, &role),
                col(b, &role),
                col(a, &|c| c.seq.len().to_string()),
                col(b, &|c| c.seq.len().to_string()),
                col(a, &|c| novel(c).to_string()),
                col(b, &|c| novel(c).to_string()),
            )?;
        }
    }
    w.commit()?;
    info!(
        output = %path.display(),
        seams = n,
        unitig_seams = unitig,
        seams_contig_rebuilt = n_rebuilt,
        seams_end_extended = n_extended,
        branch_seams = n - unitig,
        k,
        "assembly seams written (emit-only)"
    );
    Ok(())
}

/// `--fusion-background-output`: the chimera-background statistics, one row per pair candidate
/// (`records`, the calls parquet's population, in its order). EMIT-ONLY: no verdict, filter or
/// other output reads them (audit 7 C7-015, Mark's option C: they left the calls TSV and the
/// contigs FASTA header, the default outputs).
///
/// - `typical_background_fragments`: the reads fit for two genes of this pair's sizes (`model` in
///   the QC JSON, R² beside it). A least-squares fit on log counts, so a typical (geometric-mean)
///   count, not an expected one; `fragment_ratio` is `supporting_fragments` over it.
/// - `contig`: the contig the call is described by (the calls TSV's `contig_mm_*` contig, the
///   contigs FASTA ordinal); `n_footprints` its molecules by position.
/// - `typical_background_molecules`: the same fit in molecules; `support_score` is
///   -log10 P(at least `n_footprints` | Poisson at that rate), on a contig with a junction. The
///   counts are overdispersed, so the tail is not a calibrated P.
///
/// `NA` where the model did not fit, the pair has no contig, or (the score) the contig has no
/// junction.
#[allow(clippy::too_many_arguments)]
pub(super) fn write_fusion_background(
    path: &Path,
    records: &[FusionRecord],
    backgrounds: &[CallBackground],
    call_contig: &HashMap<(u32, u32), usize>,
    contig_ev: &HashMap<(u32, u32), Vec<ContigEvidence>>,
    assembled: &HashMap<(u32, u32), Vec<crate::fusion_assembly::FusionContig>>,
) -> Result<()> {
    use std::io::Write;
    let mut w = crate::out_file::OutFile::create(path)
        .with_context(|| format!("failed to create background TSV: {}", path.display()))?;
    writeln!(
        w,
        "sample_id\tgene_a\tgene_b\tfilter\tsupporting_fragments\ttypical_background_fragments\t\
         fragment_ratio\tcontig\tn_footprints\ttypical_background_molecules\tsupport_score"
    )?;
    let na = || "NA".to_string();
    for (r, bg) in records.iter().zip(backgrounds) {
        let ci = call_contig.get(&r.pair_key).copied();
        let ev = ci.and_then(|i| contig_ev.get(&r.pair_key)?.get(i));
        let has_junction = ci
            .and_then(|i| assembled.get(&r.pair_key)?.get(i))
            .is_some_and(|c| c.junction_pos.is_some());
        let score = ev
            .filter(|_| has_junction)
            .zip(bg.expected_mol)
            .and_then(|(e, l)| crate::fusion_noise::support_score(e.n_footprints as u32, l));
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            r.sample_id,
            r.gene_a,
            r.gene_b,
            r.filter.as_str(),
            r.supporting_fragments,
            fmt_opt(bg.expected, 2),
            fmt_opt(bg.enrichment, 4),
            ci.map_or_else(na, |i| i.to_string()),
            ev.map_or_else(na, |e| e.n_footprints.to_string()),
            fmt_opt(bg.expected_mol, 3),
            fmt_opt(score, 3),
        )?;
    }
    w.commit()?;
    info!(output = %path.display(), rows = records.len(), "chimera background written (emit-only)");
    Ok(())
}

pub(super) fn assemble_and_write_contigs<HS: std::hash::BuildHasher + Sync>(
    records: &[FusionRecord],
    contig_reads: &HashMap<(u32, u32), Vec<AsmRead>>,
    assembled: &HashMap<(u32, u32), Vec<crate::fusion_assembly::FusionContig>>,
    index: &FusionIndex<HS>,
    k: usize,
    sample_id: &str,
    contig_path: Option<&Path>,
    // Where to list every contig k-mer that occurs in no reference locus, if asked. Written in
    // this function rather than its own pass because the verdict, the label and the contig are
    // all in hand here, and a marker set is worthless without the verdict that qualifies it.
    novel_path: Option<&Path>,
    ref_kmers: Option<&crate::reference_kmers::ReferenceKmers>,
    min_novel_run: usize,
    contig_params: &crate::fusions::filters::ContigFilterParams,
    // Read-vs-contig agreement per contig, computed once by the caller.
    contig_mm: &HashMap<(u32, u32), Vec<crate::fusion_report::AlignStats>>,
    // Gene-label disagreement per contig, from the same pass over the same reads. In the header
    // because that is what the benchmark harness reads: a per-contig number that only ever
    // appeared in the HTML could not be aggregated across samples without re-parsing every report.
    contig_flips: &HashMap<(u32, u32), Vec<crate::fusion_report::FlipStats>>,
    // Every contig's claimed evidence, measured once by the caller. This function used to
    // re-derive the spanning/coherent/dedup counts from `report_reads` + `coherent_qnames`;
    // both parameters became unnecessary when the measurement was consolidated.
    contig_ev: &HashMap<(u32, u32), Vec<ContigEvidence>>,
    // (pair, contig ordinal) -> that JUNCTION's spanning count, for the contig representing
    // it. A junction split by assembly jitter into two contigs is ONE junction whose evidence
    // is the union; judging its representative on one half's share reported `lowfrag` for a
    // junction that had the support. Equal to the contig's own count when nothing merged.
    merged_span: &HashMap<((u32, u32), usize), usize>,
    // Same keying: how many contigs were merged into that junction.
    n_merged_by_rep: &HashMap<((u32, u32), usize), usize>,
    // Every junction contig's facts from its own sequence; only the junction interval is
    // written here (`junction_interval=`), for `kintsugi genotype`.
    geometry: &super::contig_geometry::Geometry,
    // The contig each call is described by: its representative junction's (audit 7 C7-013).
    call_contig: &HashMap<(u32, u32), usize>,
) -> Result<HashMap<(u32, u32), PairContigMetrics>> {
    // Per-pair contig summary for the TSV. Filled only when one of the two writers below is asked
    // for (assembly itself runs on every run, before this); every record maps to None otherwise.
    let mut contig_len_by_pair: HashMap<(u32, u32), PairContigMetrics> = HashMap::new();
    // Either output drives the same walk over every contig. The novel-k-mer TSV must not
    // require the FASTA: a marker set is a legitimate thing to want on its own.
    if contig_path.is_some() || novel_path.is_some() {
        use crate::out_file::OutFile;
        use std::io::Write;
        let filter_of: HashMap<(u32, u32), &str> = records
            .iter()
            .map(|r| (r.pair_key, r.filter.as_str()))
            .collect();
        let mut cw = match contig_path {
            Some(p) => Some(OutFile::create(p).with_context(|| {
                format!("failed to create fusion contigs FASTA: {}", p.display())
            })?),
            None => None,
        };
        let mut nw = match novel_path {
            Some(p) => {
                let mut w = OutFile::create(p).with_context(|| {
                    format!("failed to create fusion novel k-mers TSV: {}", p.display())
                })?;
                writeln!(
                    w,
                    "sample_id\tgene_a\tgene_b\tcontig\trole\tcontig_filter\toffset\t\
                     n_kmers\tseq"
                )?;
                Some(w)
            }
            None => None,
        };
        let mut n_novel_rows = 0usize;
        let mut pairs: Vec<(u32, u32)> = contig_reads.keys().copied().collect();
        pairs.sort_unstable();
        let mut n_contigs = 0usize;
        for pk in pairs {
            let reads = &contig_reads[&pk];
            let label = fusion_pair_label(pk, &index.gene_names);
            let filter = filter_of.get(&pk).copied().unwrap_or("NA");
            let empty: Vec<crate::fusion_assembly::FusionContig> = Vec::new();
            let contigs = assembled.get(&pk).unwrap_or(&empty);
            // Longest contig for this pair (contigs are sorted longest-first) → the `contig_len`
            // column. 0 when the pair produced no contig above the coverage floor.
            let max_len = contigs.iter().map(|c| c.seq.len()).max().unwrap_or(0) as i64;
            // Read-vs-contig agreement, per contig: do the reads that BUILT this contig actually
            // match it? Scored over the same `reads` set `assemble_fusion` consumed.
            // Reuse the caller's per-contig agreement stats rather than recomputing them:
            // they are a filter input now, and a second derivation could disagree.
            let no_mm: Vec<crate::fusion_report::AlignStats> = Vec::new();
            let mm_per_contig: &Vec<crate::fusion_report::AlignStats> =
                contig_mm.get(&pk).unwrap_or(&no_mm);
            let no_flip: Vec<crate::fusion_report::FlipStats> = Vec::new();
            let flip_per_contig: &Vec<crate::fusion_report::FlipStats> =
                contig_flips.get(&pk).unwrap_or(&no_flip);
            let rep = call_contig.get(&pk).copied();
            contig_len_by_pair.insert(
                pk,
                PairContigMetrics {
                    max_len,
                    mm: rep.map(|i| mm_per_contig[i].clone()).unwrap_or_default(),
                },
            );
            // Per-pair summary. A single event routinely fragments into several contigs (the
            // greedy walk stops at every branch / coverage cliff rather than guessing through
            // it — most often at the junction itself), so these aggregates let a reader tell a
            // clean single-transition assembly from an arms-but-no-bridge case at a glance:
            //   n_contigs_for_pair  — how many pieces this pair split into
            //   pair_has_junction   — did ANY piece assemble a clean A->B transition
            let n_contigs_for_pair = contigs.len();
            let pair_has_junction = contigs.iter().any(|c| c.junction_pos.is_some());
            for (i, c) in contigs.iter().enumerate() {
                // The contig as written: 5'->3' where its junction reads a 5' partner (audit 7
                // C7-062; `frame`). The sequence, `junction=`, `junction_interval=` and the novel
                // runs below are in it; every count is frame-free.
                let cf =
                    super::frame::ContigFrame::new(geometry.contig(pk, i).five_prime, c.seq.len());
                let written = cf.seq(&c.seq);
                let five_prime_gene = cf.five_prime_gene().map_or("NA", |g| {
                    index.gene_names[[pk.0, pk.1][g] as usize].as_str()
                });
                let junction = match c.junction_pos {
                    Some(p) => cf.junction(&c.kmer_genes, p).to_string(),
                    None => "none".to_string(),
                };
                use crate::fusion_assembly::KmerGene;
                let n_a = c.kmer_genes.iter().filter(|&&g| g == KmerGene::A).count();
                let n_b = c.kmer_genes.iter().filter(|&&g| g == KmerGene::B).count();
                // Contiguity, not just count — emitted so the run distribution can be measured
                // across samples before any threshold is chosen for it.
                let run_a = crate::fusion_assembly::longest_gene_run(&c.kmer_genes, KmerGene::A);
                let run_b = crate::fusion_assembly::longest_gene_run(&c.kmer_genes, KmerGene::B);
                let role = contig_role(n_a, n_b, c.junction_pos.is_some());
                // Independent MOLECULES crossing THIS contig's junction — the per-contig
                // support count. `n_reads` below is the PAIR's total and cannot stand in for
                // it: a pair's dominant isoform would lend its support to every weaker contig
                // beside it. "none" where there is no junction to span, which is not the same
                // as spanned by nobody. Same `spanning_names` test the caller claims evidence
                // with and the HTML explorer plots, so the number a downstream threshold sees
                // is the number the call was built from.
                // Molecules spanning THIS contig's junction, and how many of them are
                // coherent — both counted over the same set, so the coherence fraction is
                // meaningful rather than a ratio of two different populations.
                let ev = contig_ev
                    .get(&pk)
                    .and_then(|v| v.get(i))
                    .copied()
                    .unwrap_or_default();
                // All from the shared measurement — this used to call spanning_molecules
                // again, a third derivation of numbers a filter now depends on.
                // The number this contig REPORTS as `n_span=`. For the contig representing a
                // junction, that is the junction's pair-wide union (the junction TSV's
                // `n_spanning`); otherwise the contig's own count. Display only: the verdict
                // below reads the contig's own measured population from `ev`, never this — the
                // union holds molecules other contigs won or `--marker-support` excluded, and
                // comparing it against the own-population `n_contiguous` disarmed `nobreakpoint`.
                let n_span_n: Option<usize> = merged_span.get(&(pk, i)).copied().or(ev.n_span);
                let n_merged_here = n_merged_by_rep.get(&(pk, i)).copied().unwrap_or(0);
                let n_coherent_n = ev.n_coherent;
                // Distinct MOLECULES after contig-space duplicate grouping, and the raw
                // count it came from. EMIT-ONLY: nothing filters on these yet. Whether
                // duplication separates true from false contigs is a question for the
                // benchmark, not an assumption to bake into a threshold.
                let n_span_dedup = ev
                    .n_dedup
                    .map(|d| d.to_string())
                    .unwrap_or_else(|| "none".to_string());
                let dup_ratio = ev
                    .dup_ratio
                    .map(|r| format!("{r:.4}"))
                    .unwrap_or_else(|| "NA".to_string());
                let n_span = n_span_n
                    .map(|n| n.to_string())
                    .unwrap_or_else(|| "none".to_string());
                // THIS CONTIG's own verdict, distinct from `filter=` above, which is the
                // PAIR's. A contig with no junction can never pass: it makes no fusion
                // claim, so there is nothing for support to support.
                // THE shared verdict — not a second copy of the rule. This header is what
                // the benchmark scorer reads, so a local reimplementation here would let the
                // scored set drift from the one the caller actually admitted.
                // Whether the contig's own sequence is one locus rather than a junction — what
                // the `nobreakpoint` gate reads: yes / no / NA (not decidable); "none" where
                // there is no junction.
                let one_locus = match (c.junction_pos, ev.one_locus) {
                    (None, _) => "none",
                    (Some(_), Some(true)) => "yes",
                    (Some(_), Some(false)) => "no",
                    (Some(_), None) => "NA",
                };
                let contig_filter = crate::fusions::filters::contig_verdict(
                    &crate::fusions::filters::ContigMetrics::for_contig(
                        &ev,
                        c.junction_pos.is_some(),
                        mm_per_contig.get(i).and_then(|a| a.rate),
                    ),
                    contig_params,
                );
                // Header: sample, fusion label, this candidate's filter tag, contig ordinal,
                // and the per-pair summary (n_contigs_for_pair, pair_has_junction, role). `role`
                // classifies THIS contig — "junction" is the clean single A->B transition to
                // compare against `filter`; "A-arm"/"B-arm" are one-gene fragments (an event that
                // shows only arms with pair_has_junction=false is a junction that failed to
                // bridge); "both-nojxn" has both genes but interleaved blocks (homology, not a
                // clean cut); "off-target" carries no panel-gene k-mers. Then the per-contig
                // geometry: oriented length, 0-based A->B junction offset (or "none"), min k-mer
                // coverage along the contig, gene-A / gene-B labelled k-mer counts, and the
                // pair's supporting-read count. Then read-vs-contig agreement for THIS contig:
                // mm_rate (mismatches per aligned base), mm_conc (share of those mismatches
                // sitting in high-minor-allele columns — high means two loci collapsed, low
                // means scattered sequencing error), mm_hot (how many such columns), and
                // mm_reads (placed reads; mm_rate is degenerate below ~3).
                let mm = &mm_per_contig[i];
                // Same contig, same reads: where those reads' own gene labels CONTRADICT this
                // contig's, rather than merely differing from its bases. Indexed identically to
                // `mm_per_contig`, and defaulted rather than indexed blindly so a pair the
                // agreement pass skipped emits zeros instead of panicking.
                let default_flip = crate::fusion_report::FlipStats::default();
                let fp = flip_per_contig.get(i).unwrap_or(&default_flip);
                // Sequence the reference genome does not contain, when --reference-kmers was
                // given. `NA` without it — which is NOT the same claim as `0`, and rendering it
                // as 0 would say "we checked and found none" about a check never made.
                // NA, not 0: a contig whose reads carry no UMI has an UNKNOWN tag count, and
                // printing 0 would assert there were no independent molecules.
                let n_umis = match ev.n_umis {
                    Some(n) => n.to_string(),
                    None => "NA".to_string(),
                };
                // From the SAME ContigEvidence every other field here comes from, so the
                // header cannot disagree with the metrics about what the markers said.
                let n_marker = ev.n_marker;
                let n_member = ev.n_member;
                let n_foreign = ev.n_foreign;
                let n_unknown = ev.n_unknown;
                let (n_novel, novel_run) = match ev.novelty {
                    Some(n) => (n.n_novel.to_string(), n.novel_run.to_string()),
                    None => ("NA".to_string(), "NA".to_string()),
                };
                // NA, not 0: measured only (with --reference) for junction contigs whose
                // weaker INDEXED run is under the shortarm floor. A rescued contig is the
                // one whose run_a/run_b read under the floor while contig_filter says PASS —
                // these two columns are what reconcile that header for a reader.
                let fmt_run_ref =
                    |r: Option<usize>| r.map(|v| v.to_string()).unwrap_or_else(|| "NA".into());
                let run_ref_a = fmt_run_ref(ev.run_ref_a);
                let run_ref_b = fmt_run_ref(ev.run_ref_b);
                // The bases a window must cover to cross this contig's junction (`none` with
                // no junction, `NA` when the walls were not read).
                let junction_interval = match c.junction_pos {
                    None => "none".to_string(),
                    Some(_) => crate::fusion_junctions::fmt_interval(
                        geometry
                            .contig(pk, i)
                            .junction_interval
                            .map(|iv| cf.interval(iv)),
                    ),
                };
                // 1 when the second pass's extension would have moved this contig's walls or
                // interval (EVB-4): the interval above and the verdict read it as assembled.
                let moved = match c.junction_pos {
                    None => "none",
                    Some(_) if geometry.moved_by_extension(pk, i) => "1",
                    Some(_) => "0",
                };
                // The contig this one is the reciprocal twin of (C7-008), `none` otherwise.
                let twin_of = c
                    .twin_of
                    .map_or_else(|| "none".to_string(), |t| t.to_string());
                if let Some(cw) = cw.as_mut() {
                    writeln!(
                    cw,
                    ">{sample_id} {label} filter={filter} contig={i} n_contigs_for_pair={n_contigs_for_pair} pair_has_junction={pair_has_junction} role={role} contig_filter={contig_filter} len={} len_core={} junction={junction} n_span={n_span} n_merged={} n_span_dedup={n_span_dedup} n_span_foreign={} n_recruited={} n_recruit_raw={} dup_ratio={dup_ratio} n_coherent={n_coherent_n} min_kmer_cov={} kmers_a={n_a} kmers_b={n_b} run_a={run_a} run_b={run_b} n_footprints={} n_starts={} n_umis={n_umis} n_no_umi={} n_novel={n_novel} novel_run={novel_run} n_marker={n_marker} n_member={n_member} n_foreign={n_foreign} n_unknown={n_unknown} n_reads={} mm_rate={} mm_conc={} mm_hot={} mm_reads={} mm_ambig={} n_flip={} flip_rate={} flip_frags={} flip_compared={} run_ref_a={run_ref_a} run_ref_b={run_ref_b} one_locus={one_locus} junction_interval={junction_interval} interval_moved_by_extension={moved} twin_of={twin_of} orientation={} five_prime_gene={five_prime_gene}",
                    c.seq.len(),
                    c.core_len.unwrap_or(c.seq.len()),
                    // Contigs merged into the junction this contig represents. `n_span` above
                    // is the union over them, so >1 explains a count larger than this contig
                    // alone could show. 1 for an unmerged junction, 0 for a non-representative.
                    n_merged_here,
                    ev.n_span_foreign,
                    ev.n_recruited,
                    ev.n_recruit_raw,
                    c.min_coverage,
                    ev.n_footprints,
                    ev.n_starts,
                    ev.n_no_umi,
                    reads.len(),
                    fmt_opt(mm.rate, 5),
                    fmt_opt(mm.conc, 3),
                    mm.n_hot_cols,
                    mm.n_reads,
                    mm.n_ambig,
                    fp.n_flip,
                    fmt_opt(fp.rate, 5),
                    // `n_flip` alone cannot separate "one misplaced read carrying 40" from
                    // "40 reads carrying one each", and only the first is a repooling target.
                    fp.n_flip_frag,
                    fp.n_compared,
                    cf.orientation(),
                )?;
                    for chunk in written.chunks(80) {
                        cw.write_all(chunk)?;
                        cw.write_all(b"\n")?;
                    }
                }
                // The C positions of the report's gene track, as sequences. Emitted for EVERY
                // contig with its verdict alongside, not only PASSing ones: which contigs to
                // trust as a marker source is the consumer's decision, and a set silently
                // restricted here could not be widened without re-running the caller.
                if let (Some(nw), Some(rk)) = (nw.as_mut(), ref_kmers) {
                    // Found on the contig as written: novelty is strand-free, so the runs are the
                    // stored contig's, mirrored, and their offsets index the FASTA's sequence.
                    for m in crate::reference_kmers::novel_runs(&written, k, rk) {
                        if m.n_kmers < min_novel_run {
                            continue;
                        }
                        writeln!(
                            nw,
                            "{sample_id}\t{}\t{}\t{i}\t{role}\t{contig_filter}\t{}\t{}\t{}",
                            index.gene_names[pk.0 as usize],
                            index.gene_names[pk.1 as usize],
                            m.offset,
                            m.n_kmers,
                            m.seq,
                        )?;
                        n_novel_rows += 1;
                    }
                }
                n_contigs += 1;
            }
        }
        if let Some(cw) = cw {
            cw.commit()
                .context("failed to write fusion contigs FASTA")?;
            info!(fusions = contig_reads.len(), contigs = n_contigs, output = %contig_path.unwrap().display(), "fusion contigs FASTA written");
        }
        if let Some(nw) = nw {
            nw.commit()
                .context("failed to write fusion novel k-mers TSV")?;
            info!(rows = n_novel_rows, output = %novel_path.unwrap().display(), "fusion novel k-mers TSV written");
        }
    }
    Ok(contig_len_by_pair)
}

#[cfg(test)]
mod call_row_tests {
    use super::*;
    use crate::fusions::filters::JunctionVerdict;

    /// `filter_reason` names the REPRESENTATIVE junction's own rejection (docs audit A5-34): the
    /// junction the row's vaf, contig_mm_*, panel_unique_arm and the breakpoints TSV describe. It
    /// named junction 0 (most spanning fragments), which the representative need not be, so a
    /// rejected row's reason and its measurements could describe two junctions.
    #[test]
    fn filter_reason_is_the_representative_junctions_own_rejection() {
        let v = [
            JunctionVerdict {
                reason: "lowfrag",
                rescue_would_pass: false,
                member_would_pass: false,
            },
            JunctionVerdict {
                reason: "mismatch",
                rescue_would_pass: false,
                member_would_pass: false,
            },
        ];
        let f = FilterSet::from_contigs(v.len(), 0);
        assert_eq!(filter_reason(&f, Some(&v), Some(1)), "mismatch");
        assert_eq!(filter_reason(&f, Some(&v), Some(0)), "lowfrag");
        // No representative (no eligible junction): the dominant junction, as before.
        assert_eq!(filter_reason(&f, Some(&v), None), "lowfrag");
    }

    /// `filter_reason` names the junction's own rejection for every contig-level reason, while
    /// `filter` keeps its rollup label.
    #[test]
    fn filter_reason_is_the_dominant_junctions_own_rejection() {
        for reason in [
            "lowfrag",
            "shortarm",
            "nobreakpoint",
            "mismatch",
            "highdup",
            "samestart",
            "lowcoherence",
            "wall_na",
        ] {
            let v = [
                JunctionVerdict {
                    reason,
                    rescue_would_pass: false,
                    member_would_pass: false,
                },
                JunctionVerdict {
                    reason: "lowfrag",
                    rescue_would_pass: false,
                    member_would_pass: false,
                },
            ];
            let f = FilterSet::from_contigs(v.len(), 0);
            assert_eq!(f.as_str(), "lowfrag", "the rollup label is unchanged");
            assert_eq!(filter_reason(&f, Some(&v), Some(0)), reason);
        }
        let pass = FilterSet::from_contigs(2, 1);
        let v = [
            JunctionVerdict {
                reason: "shortarm",
                rescue_would_pass: false,
                member_would_pass: false,
            },
            JunctionVerdict {
                reason: "PASS",
                rescue_would_pass: false,
                member_would_pass: false,
            },
        ];
        assert_eq!(filter_reason(&pass, Some(&v), Some(1)), "PASS");
        let none = FilterSet::from_contigs(0, 0);
        assert_eq!(filter_reason(&none, None, None), "nocontig");
    }

    fn rec(pk: (u32, u32), filter: &str, support: i32) -> FusionRecord {
        FusionRecord {
            pair_key: pk,
            sample_id: "S".into(),
            gene_a: format!("G{}", pk.0),
            gene_b: format!("G{}", pk.1),
            chrom_a: "c".into(),
            chrom_b: "c".into(),
            supporting_fragments: support,
            n_spanning_reads: support,
            n_coherent_fragments: 1,
            filter: FilterSet::from(filter),
            filter_reason: filter.into(),
            partner_order: "index".into(),
            gene_a_is_pair_key_0: true,
            n_unique_anchored: None,
            n_unassembled_fragments: 0,
        }
    }
    fn bridge(id: &str, pk: (u32, u32), mols: usize) -> BridgedCallRow {
        BridgedCallRow {
            id: id.into(),
            pair_key: pk,
            n_fragments: mols + 1,
            n_molecules: mols,
            span: 100,
        }
    }
    fn named(id: &str, pk: (u32, u32)) -> NamedCallRow {
        NamedCallRow {
            id: id.into(),
            pair_key: pk,
            partner_label: None,
            n_fragments: 9,
            n_molecules: 8,
            margin: 3,
            thin_margin: false,
            tail_len: 100,
            five_three: None,
            orientation_reason: "antisense",
            site: None,
        }
    }
    /// Illustrative walls: gene A's at 1000 with its bases below, gene B's at 5000 above.
    fn walls() -> crate::fusion_junctions::Walls {
        crate::fusion_junctions::Walls {
            a: Some(1000),
            fwd_a: Some(true),
            b: Some(5000),
            fwd_b: Some(true),
        }
    }
    /// A named call on gene `pk.0` at exactly the junction `walls()` describes.
    fn at_walls(pk: (u32, u32)) -> NamedSite {
        NamedSite {
            gene: pk.0,
            wall: 1000,
            gene_below: true,
            partner_pos: 5000,
            partner_up: true,
            microhomology: 0,
        }
    }
    fn site(five: Option<bool>) -> JunctionSite {
        JunctionSite {
            ji: 0,
            walls: walls(),
            five,
        }
    }
    fn oriented(id: &str, five: u32, three: u32) -> NamedCallRow {
        NamedCallRow {
            five_three: Some((five, three)),
            orientation_reason: "5to3",
            ..named(id, (five.min(three), five.max(three)))
        }
    }

    /// A row only naming found takes the named 5'->3' order; a merged row whose pair path
    /// oriented it keeps the pair path's name and flags a disagreement AT THE SAME JUNCTION; a
    /// named call at a different junction reading the opposite order makes the row
    /// `reciprocal`; a merged row the pair path left at `index` takes the named order as
    /// `named_5to3` only from a named call that is one of its PASS junctions (or when it has
    /// none); an undetermined named order keeps index order.
    #[test]
    fn named_orientation_and_the_conflict_flag() {
        let (gn, gc) = names();
        let mut agree = rec((0, 1), "PASS", 50);
        agree.partner_order = "5to3".into();
        let mut disagree = rec((2, 3), "PASS", 4);
        disagree.partner_order = "5to3".into();
        let mut index_order = rec((0, 4), "PASS", 9);
        (index_order.chrom_a, index_order.chrom_b) = ("chr0".into(), "chr4".into());
        // Pair path 5to3 G4::G3 (gene B of the pair key is 5'), and a named call G3::G4 at
        // another junction: the reciprocal.
        let mut other_junction = rec((3, 4), "PASS", 30);
        other_junction.partner_order = "5to3".into();
        other_junction.gene_a_is_pair_key_0 = false;
        (other_junction.gene_a, other_junction.gene_b) = ("G4".into(), "G3".into());
        (other_junction.chrom_a, other_junction.chrom_b) = ("chr4".into(), "chr3".into());
        // Pair path at index with a PASS junction (unoriented), and a named call elsewhere.
        let index_elsewhere = rec((1, 2), "PASS", 12);
        let elsewhere = |n: NamedCallRow| NamedCallRow {
            site: Some(NamedSite {
                wall: 1033,
                ..at_walls(n.pair_key)
            }),
            ..n
        };
        let matched = |n: NamedCallRow| NamedCallRow {
            site: Some(at_walls(n.pair_key)),
            ..n
        };
        let pass_junctions: HashMap<(u32, u32), Vec<JunctionSite>> = [
            ((0, 1), vec![site(Some(true))]),
            ((2, 3), vec![site(Some(true))]),
            ((3, 4), vec![site(Some(false))]),
            ((1, 2), vec![site(None)]),
        ]
        .into();
        let rows = build_call_rows(
            &[
                agree,
                disagree,
                index_order,
                other_junction,
                index_elsewhere,
            ],
            vec![bridge("BR1", (1, 4), 5)],
            vec![
                matched(oriented("NB1", 0, 1)),
                matched(oriented("NB2", 3, 2)),
                oriented("NB3", 4, 0),
                oriented("NB4", 5, 2),
                named("NB5", (1, 3)),
                oriented("NB6", 4, 1),
                elsewhere(oriented("NB7", 3, 4)),
                elsewhere(oriented("NB8", 2, 1)),
            ],
            "S",
            &gn,
            &gc,
            &pass_junctions,
        );
        let row = |pk: (u32, u32)| rows.iter().find(|r| r.pair_key == pk).unwrap();
        // Pair 5to3 G0::G1, named G0::G1: agree.
        let r = row((0, 1));
        assert_eq!((r.gene_a.as_str(), r.gene_b.as_str()), ("G0", "G1"));
        assert_eq!(r.named_orientation.as_deref(), Some("G0::G1"));
        assert_eq!(r.orientation_conflict, Some(false));
        // Pair 5to3 G2::G3, named G3::G2: the pair row keeps its name, the conflict is flagged.
        let r = row((2, 3));
        assert_eq!((r.gene_a.as_str(), r.gene_b.as_str()), ("G2", "G3"));
        assert_eq!(r.partner_order, "5to3");
        assert_eq!(r.named_orientation.as_deref(), Some("G3::G2"));
        assert_eq!(r.orientation_conflict, Some(true));
        // Pair at index order makes no claim: no conflict, and the row takes the named 5'->3'
        // order, marked `named_5to3`; its chromosomes follow the genes; its verdict is its own.
        let r = row((0, 4));
        assert_eq!(
            (
                r.gene_a.as_str(),
                r.gene_b.as_str(),
                r.chrom_a.as_str(),
                r.chrom_b.as_str(),
                r.partner_order.as_str()
            ),
            ("G4", "G0", "chr4", "chr0", "named_5to3")
        );
        assert_eq!(r.named_orientation.as_deref(), Some("G4::G0"));
        assert_eq!(r.orientation_conflict, Some(false));
        assert_eq!((r.filter.as_str(), r.call_class), ("PASS", CallClass::Pair));
        assert_eq!(
            r.five_three_label(),
            Some(("G4::G0".to_string(), "named_5to3"))
        );
        // Named only, determined: reported 5'->3', chromosomes follow the genes.
        let r = row((2, 5));
        assert_eq!(
            (
                r.gene_a.as_str(),
                r.gene_b.as_str(),
                r.chrom_a.as_str(),
                r.chrom_b.as_str()
            ),
            ("G5", "G2", "chr5", "chr2")
        );
        assert_eq!(r.partner_order, "5to3");
        assert_eq!(r.orientation_conflict, None);
        // Named only, undetermined: index order, no orientation, the reason kept.
        let r = row((1, 3));
        assert_eq!(
            (r.gene_a.as_str(), r.partner_order.as_str()),
            ("G1", "index")
        );
        assert_eq!(r.named_orientation, None);
        assert_eq!(r.named.as_ref().unwrap().orientation_reason, "antisense");
        // Bridged + named: the bridged row keeps its canonical order.
        let r = row((1, 4));
        assert_eq!(
            (r.gene_a.as_str(), r.partner_order.as_str()),
            ("G1", "index")
        );
        assert_eq!(r.named_orientation.as_deref(), Some("G4::G1"));
        assert_eq!(r.orientation_conflict, None);
        // Pair path G4::G3 and a named G3::G4 at a different junction: both orientations
        // observed. Reciprocal, back in gene-index order, no conflict, both orders in the label.
        let r = row((3, 4));
        assert_eq!(
            (
                r.gene_a.as_str(),
                r.gene_b.as_str(),
                r.chrom_a.as_str(),
                r.partner_order.as_str()
            ),
            ("G3", "G4", "chr3", "reciprocal")
        );
        assert_eq!(r.orientation_conflict, Some(false));
        assert_eq!(r.named_orientation.as_deref(), Some("G3::G4"));
        assert_eq!(
            r.five_three_label(),
            Some(("G3::G4 with reciprocal G4::G3".to_string(), "reciprocal"))
        );
        // Pair path at index with a PASS junction the named call is not: the named order
        // describes another junction and does not order this row.
        let r = row((1, 2));
        assert_eq!(
            (r.gene_a.as_str(), r.partner_order.as_str()),
            ("G1", "index")
        );
        assert_eq!(r.orientation_conflict, Some(false));
        assert_eq!(r.named_orientation.as_deref(), Some("G2::G1"));
    }

    /// A named call is a pair junction when its gene's wall and its partner's first base match the
    /// junction's walls, each on the same side; from either gene's side; the partner within the
    /// named call's microhomology as well as the tolerance. Illustrative coordinates.
    #[test]
    fn a_named_call_is_a_pair_junction_by_walls_and_sides() {
        let pk = (0, 1);
        let w = walls();
        let a = at_walls(pk);
        assert!(named_is_junction(&a, pk, &w));
        assert!(named_is_junction(&NamedSite { wall: 1002, ..a }, pk, &w));
        assert!(!named_is_junction(&NamedSite { wall: 1003, ..a }, pk, &w));
        // The reciprocal derivative: the same breaks, the other sides.
        assert!(!named_is_junction(
            &NamedSite {
                gene_below: false,
                partner_up: false,
                wall: 1001,
                partner_pos: 4999,
                ..a
            },
            pk,
            &w
        ));
        // Microhomology moves the partner's first base past the shared bases.
        let mh = NamedSite {
            partner_pos: 5004,
            microhomology: 2,
            ..a
        };
        assert!(named_is_junction(&mh, pk, &w));
        assert!(!named_is_junction(
            &NamedSite {
                microhomology: 1,
                ..mh
            },
            pk,
            &w
        ));
        // The same junction named from gene B: B's wall, B's bases above it (so not below), and
        // A's sequence running down from A's wall.
        let from_b = NamedSite {
            gene: 1,
            wall: 5000,
            gene_below: false,
            partner_pos: 1000,
            partner_up: false,
            microhomology: 0,
        };
        assert!(named_is_junction(&from_b, pk, &w));
        assert!(!named_is_junction(&NamedSite { gene: 7, ..from_b }, pk, &w));
        let unplaced = crate::fusion_junctions::Walls { b: None, ..w };
        assert!(!named_is_junction(&a, pk, &unplaced));
    }
    fn names() -> (Vec<String>, Vec<String>) {
        (
            (0..6).map(|i| format!("G{i}")).collect(),
            (0..6).map(|i| format!("chr{i}")).collect(),
        )
    }

    /// A bridged-only row is described by ONE bridge, its strongest (docs audit A5-16): its
    /// `supporting_fragments` is that bridge's fragments, like `bridge_molecules` and `bridge_span`.
    /// It was the first bridge's (lowest BR number), so a row could put one bridge's fragments
    /// beside another's molecules. Every bridge stays listed in `bridge_ids`.
    #[test]
    fn a_bridged_rows_support_is_its_strongest_bridges() {
        let (gn, gc) = names();
        let rows = build_call_rows(
            &[],
            vec![bridge("BR1", (2, 4), 3), bridge("BR2", (2, 4), 8)],
            vec![],
            "S",
            &gn,
            &gc,
            &HashMap::new(),
        );
        assert_eq!(rows.len(), 1);
        let r = &rows[0];
        assert_eq!(r.bridge_ids_str().as_deref(), Some("BR1,BR2"));
        let b = r.bridge.as_ref().unwrap();
        assert_eq!((b.id.as_str(), b.n_molecules), ("BR2", 8));
        assert_eq!(
            r.supporting_fragments, 9,
            "BR2's fragments, the bridge the row describes"
        );
    }

    /// One row per gene pair, whatever found it; every class recorded; the pair path's own
    /// verdict kept; rows the pair path never saw appended in class order.
    #[test]
    fn classes_merge_into_one_row_per_gene_pair() {
        let (gn, gc) = names();
        let records = vec![
            rec((0, 1), "PASS", 50),
            rec((0, 2), "nocontig", 3),
            rec((3, 4), "lowfrag", 2),
        ];
        let rows = build_call_rows(
            &records,
            vec![
                bridge("BR1", (0, 2), 5),
                bridge("BR2", (1, 5), 4),
                bridge("BR3", (0, 2), 9),
            ],
            vec![
                named("NB1", (0, 1)),
                named("NB2", (2, 5)),
                named("NB3", (1, 5)),
            ],
            "S",
            &gn,
            &gc,
            &HashMap::new(),
        );
        let key: Vec<(u32, u32)> = rows.iter().map(|r| r.pair_key).collect();
        assert_eq!(key, vec![(0, 1), (0, 2), (3, 4), (1, 5), (2, 5)]);

        // Pair PASS + named: carried by the pair; the pair row's values are untouched.
        let r = &rows[0];
        assert_eq!(r.call_class, CallClass::Pair);
        assert_eq!(r.call_classes_str(), "pair,named_breakend");
        assert_eq!((r.filter.as_str(), r.supporting_fragments), ("PASS", 50));
        assert_eq!(r.named.as_ref().unwrap().id, "NB1");

        // Pair non-PASS + two bridges: the call PASSes on the bridge, the pair verdict survives
        // in pair_filter, both bridge ids are listed and the strongest describes the row.
        let r = &rows[1];
        assert_eq!(r.call_class, CallClass::Bridged);
        assert_eq!(r.call_classes_str(), "pair,bridged");
        assert_eq!(r.filter, "PASS");
        assert_eq!(r.pair_filter.as_deref(), Some("nocontig"));
        assert_eq!(r.bridge_ids_str().as_deref(), Some("BR1,BR3"));
        assert_eq!(r.bridge.as_ref().unwrap().n_molecules, 9);
        assert_eq!(
            r.supporting_fragments, 3,
            "pair-path support is not replaced"
        );

        // A pair candidate nothing else found is exactly what it was.
        let r = &rows[2];
        assert_eq!(
            (r.call_class, r.filter.as_str()),
            (CallClass::Pair, "lowfrag")
        );
        assert_eq!(r.call_classes_str(), "pair");

        // Bridged + named, no pair candidate: one row, carried by the bridge.
        let r = &rows[3];
        assert_eq!(r.record, None);
        assert_eq!(r.call_class, CallClass::Bridged);
        assert_eq!(r.call_classes_str(), "bridged,named_breakend");
        assert_eq!(r.pair_filter, None);
        assert_eq!((r.gene_a.as_str(), r.gene_b.as_str()), ("G1", "G5"));
        assert_eq!((r.chrom_a.as_str(), r.chrom_b.as_str()), ("chr1", "chr5"));
        assert_eq!(r.supporting_fragments, 5, "the weaker arm's fragments");
        assert_eq!(r.filter, "PASS");

        // Named only.
        let r = &rows[4];
        assert_eq!(r.call_class, CallClass::NamedBreakend);
        assert_eq!(r.call_classes_str(), "named_breakend");
        assert_eq!(r.supporting_fragments, 9);
    }
}

#[cfg(test)]
mod seam_tests {
    use super::*;
    use crate::fusion_assembly::{FusionContig, KmerGene, Seam};

    fn contig(seq: &[u8], k: usize, id: Option<usize>) -> FusionContig {
        FusionContig {
            seq: seq.to_vec(),
            min_coverage: 2,
            kmer_genes: vec![KmerGene::Neither; seq.len() + 1 - k],
            junction_pos: None,
            core_len: None,
            twin_of: None,
            assembly_id: id,
        }
    }

    fn seam(left: usize, right: usize, k: usize) -> Seam {
        Seam {
            left,
            right,
            right_rc: false,
            overlap: k - 1,
            out_degree: 1,
            in_degree: 1,
            left_cov: 2,
            right_cov: 2,
        }
    }

    /// The written rows, as (column -> value) maps.
    fn written(
        seams: &HashMap<(u32, u32), Vec<Seam>>,
        assembled: &HashMap<(u32, u32), Vec<FusionContig>>,
        k: usize,
    ) -> Vec<HashMap<String, String>> {
        written_in(
            seams,
            assembled,
            k,
            &crate::fusions::contig_geometry::Geometry::default(),
        )
    }

    /// [`written`] with each contig's reading (`geometry`), which decides its written frame.
    fn written_in(
        seams: &HashMap<(u32, u32), Vec<Seam>>,
        assembled: &HashMap<(u32, u32), Vec<FusionContig>>,
        k: usize,
        geometry: &crate::fusions::contig_geometry::Geometry,
    ) -> Vec<HashMap<String, String>> {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("seams.tsv");
        let index = crate::fusions::breakpoint_gate_population_tests::index();
        write_fusion_seams(&path, seams, assembled, &index, k, "S", geometry).unwrap();
        let text = std::fs::read_to_string(&path).unwrap();
        let mut lines = text.lines();
        let header: Vec<String> = lines
            .next()
            .unwrap()
            .split('\t')
            .map(str::to_string)
            .collect();
        lines
            .map(|l| {
                header
                    .iter()
                    .cloned()
                    .zip(l.split('\t').map(str::to_string))
                    .collect()
            })
            .collect()
    }

    /// Audit 8 G3-5: a seam names the two contigs whose ends overlap, whatever happened to the
    /// pair's contig list after assembly. Here a reciprocal twin was inserted after contig 0, so
    /// the seam recorded between contigs 1 and 2 as assembled now lies between 2 and 3; every
    /// written row's left contig must end with its right contig's first k-1 bases.
    #[test]
    fn a_written_seam_names_contigs_that_overlap() {
        let k = 5;
        let (x, y, z) = (
            b"AAAAACCCCC".to_vec(),
            b"GGTTTTACGT".to_vec(),
            b"ACGTCATCAT".to_vec(),
        );
        let x_twin = crate::fusions::revcomp(&x);
        // As assembled: x, y, z (IDs 0, 1, 2); the twin of x (no ID) now sits at 1.
        let assembled: HashMap<(u32, u32), Vec<FusionContig>> = HashMap::from([(
            (0, 1),
            vec![
                contig(&x, k, Some(0)),
                contig(&x_twin, k, None),
                contig(&y, k, Some(1)),
                contig(&z, k, Some(2)),
            ],
        )]);
        let seams: HashMap<(u32, u32), Vec<Seam>> = HashMap::from([((0, 1), vec![seam(1, 2, k)])]);
        let rows = written(&seams, &assembled, k);
        assert_eq!(rows.len(), 1);
        let contigs = &assembled[&(0, 1)];
        for r in rows {
            assert_eq!(r["seam_status"], "as_assembled");
            let (l, rt): (usize, usize) = (
                r["left_contig"].parse().unwrap(),
                r["right_contig"].parse().unwrap(),
            );
            let (a, b) = (&contigs[l].seq, &contigs[rt].seq);
            assert_eq!(
                &a[a.len() - (k - 1)..],
                &b[..k - 1],
                "seam row names contigs {l} and {rt}, which do not overlap"
            );
        }
    }

    /// Audit 8 G3-5: a seam whose contig repooling rebuilt is marked, with no ordinal for the
    /// rebuilt side, never re-pointed at the contig now at that position; a seam whose left
    /// contig the second pass extended past the join is marked `end_extended`.
    #[test]
    fn a_seam_on_a_rebuilt_or_extended_contig_is_marked() {
        let k = 5;
        let (y, z) = (b"GGTTTTACGT".to_vec(), b"ACGTCATCAT".to_vec());
        // Repooling split contig 1 (y): its rebuilt pieces carry no ID.
        let assembled: HashMap<(u32, u32), Vec<FusionContig>> = HashMap::from([(
            (0, 1),
            vec![
                contig(b"GGTTTTAC", k, None),
                contig(&z, k, Some(2)),
                contig(b"TTTTACGT", k, None),
            ],
        )]);
        let seams: HashMap<(u32, u32), Vec<Seam>> = HashMap::from([((0, 1), vec![seam(1, 2, k)])]);
        let r = &written(&seams, &assembled, k)[0];
        assert_eq!(r["seam_status"], "contig_rebuilt");
        assert_eq!(
            (r["left_contig"].as_str(), r["right_contig"].as_str()),
            (".", "1")
        );
        assert_eq!(r["left_len"], ".");
        // The second pass grew y past the join: same contigs, the overlap no longer at the ends.
        let y_ext: Vec<u8> = [&y[..], b"GGGG"].concat();
        let assembled: HashMap<(u32, u32), Vec<FusionContig>> = HashMap::from([(
            (0, 1),
            vec![contig(&y_ext, k, Some(1)), contig(&z, k, Some(2))],
        )]);
        let r = &written(&seams, &assembled, k)[0];
        assert_eq!(r["seam_status"], "end_extended");
        assert_eq!(
            (r["left_contig"].as_str(), r["right_contig"].as_str()),
            ("0", "1")
        );
    }

    /// Audit 7 C7-062: a seam names its contigs as WRITTEN. With either contig written reverse-
    /// complemented (its junction reads both genes antisense), `left_rc`/`right_rc` say which of
    /// the written contigs is reverse-complemented for the left's tail to meet the right's head,
    /// and that holds on the written sequences.
    #[test]
    fn a_seam_names_its_contigs_as_written() {
        use crate::fusions::contig_geometry::{ContigGeometry, Geometry};
        let k = 5;
        let (y, z) = (b"GGTTTTACGT".to_vec(), b"ACGTCATCAT".to_vec());
        let assembled: HashMap<(u32, u32), Vec<FusionContig>> =
            HashMap::from([((0, 1), vec![contig(&y, k, Some(1)), contig(&z, k, Some(2))])]);
        let seams: HashMap<(u32, u32), Vec<Seam>> = HashMap::from([((0, 1), vec![seam(1, 2, k)])]);
        let antisense = ContigGeometry {
            five_prime: Some(false),
            ..Default::default()
        };
        let rc = |s: &[u8]| crate::fusions::reads::revcomp(s);
        for (flip_y, flip_z) in [(false, false), (true, false), (false, true), (true, true)] {
            let mut g = Vec::new();
            if flip_y {
                g.push((((0, 1), 0), antisense));
            }
            if flip_z {
                g.push((((0, 1), 1), antisense));
            }
            let r = &written_in(&seams, &assembled, k, &Geometry::with_contigs(&g))[0];
            assert_eq!(
                (r["left_rc"].as_str(), r["right_rc"].as_str()),
                (
                    if flip_y { "true" } else { "false" },
                    if flip_z { "true" } else { "false" }
                ),
                "flip y {flip_y}, z {flip_z}"
            );
            assert_eq!(r["seam_status"], "as_assembled");
            // On the written sequences: orient each as the row says, then the left's last k-1
            // bases are the right's first.
            let wy = if flip_y { rc(&y) } else { y.clone() };
            let wz = if flip_z { rc(&z) } else { z.clone() };
            let left = if r["left_rc"] == "true" { rc(&wy) } else { wy };
            let right = if r["right_rc"] == "true" { rc(&wz) } else { wz };
            assert_eq!(&left[left.len() - (k - 1)..], &right[..k - 1]);
        }
    }
}
