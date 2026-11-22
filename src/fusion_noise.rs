//! Chimeric-noise metrics (emit-only). Everything here is a reduction over the
//! already-computed fusion call set plus per-gene body lengths already loaded in the index: no
//! extra I/O, no second BAM pass, and no `filter` tag is ever mutated. Purpose: (a) describe
//! each call's read count against a typical chimeric background for two genes of that size
//! (`--fusion-background-output`), and (b) summarize the per-sample chimeric burden as a QC
//! signal (`--fusion-qc-output`). Both are specified in docs/OUTPUTS.md ("Background TSV",
//! "QC JSON").
//!
//! Background model. Chimeric read count is modelled as growing with the product of the two
//! genes' captured territory. We fit  log10(fragments) ~ a + b*log10(len_a*len_b)  by least squares
//! on the background population ALONE — every call the contig filter did not admit, i.e. every
//! non-PASS call (`is_background`), with at least one supporting fragment and known gene lengths —
//! then describe EVERY call against it:
//!     typical_background_fragments = 10^(a + b*log10(len_a*len_b))
//!     fragment_ratio               = supporting_fragments / typical_background_fragments
//! The same regression is fitted a second time with molecules as the response (the molecule
//! model: `independent()` on the call's representative contig, the count the support floor
//! takes, over background calls with at least one), giving `typical_background_molecules`, the
//! Poisson rate `support_score` scores that contig's `n_footprints` against.
//! A fit on log counts gives a geometric mean, a TYPICAL count, not an expected one, and how
//! much it explains varies by sample (`r_squared` in the QC JSON; it can be low). This is
//! descriptive only — nothing is filtered on it, and since v0.1.29 none of it is in a calling
//! output (audit 7 C7-015: the calls TSV's `expected_background`/`enrichment` and the contigs
//! FASTA's `score` moved to the emit-only `--fusion-background-output`). A count model for
//! overdispersed data (negative binomial) and a depth-based territory term are the follow-ups
//! should anyone come to rely on it.

use std::collections::{HashMap, HashSet};
use std::path::Path;

use anyhow::{Context, Result};
use serde::Serialize;

use crate::fusion_index::FusionIndex;
use crate::fusions::FusionRecord;

/// Genes fused (as chimera) to at least this many distinct partners are counted as
/// hubs in the QC summary. Descriptive only — independent of the `--max-fusion-partners`
/// chimera-hub *filter* threshold.
const HUB_DESCRIPTIVE_PARTNERS: u32 = 10;
/// Minimum background calls with known gene lengths required to fit the background model.
const NOISE_MODEL_MIN_POINTS: usize = 20;

/// Per-call background annotation, aligned index-for-index with `records`. `None` fields
/// render as `NA` (index lacked gene lengths, or the model could not be fit).
#[derive(Clone, Copy)]
pub(crate) struct CallBackground {
    pub(crate) expected: Option<f64>,
    pub(crate) enrichment: Option<f64>,
    /// The same background model refitted against independent MOLECULES rather than reads —
    /// the Poisson rate `support_score` scores a contig's `n_footprints` against.
    ///
    /// A separate fit, not a rescaling. Reads and molecules differ by the duplicate factor,
    /// which varies per library and per pair, so scoring a molecule count against a rate
    /// fitted for reads would read as enrichment on every call. Score the statistic you fit.
    pub(crate) expected_mol: Option<f64>,
}

/// The fitted coverage-product background model (reported in the QC JSON).
#[derive(Serialize)]
pub(crate) struct BackgroundModel {
    /// False when there were fewer than `NOISE_MODEL_MIN_POINTS` usable chimera calls or
    /// the index carries no transcript coordinates; then every per-call value is `NA`.
    pub(crate) fit: bool,
    /// Intercept `a` and slope `b` of log10(reads) ~ a + b*log10(len_a*len_b).
    intercept: Option<f64>,
    slope: Option<f64>,
    n_points: usize,
    r_squared: Option<f64>,
    /// Root-mean-square residual of the fit in log10(reads) units: how far a pair's count
    /// typically sits from the fitted line. Descriptive; nothing reads it (VAF is not
    /// noise-corrected).
    residual_log10_rmse: Option<f64>,
    /// The parallel fit in MOLECULE units, which `support_score` scores against. Reported
    /// separately because it can fail when the reads fit succeeds: it is restricted to
    /// background pairs that actually assembled a junction contig, which is a smaller
    /// population. A score of NA on every contig with `fit: true` above is explained here.
    mol_fit: bool,
    mol_intercept: Option<f64>,
    mol_slope: Option<f64>,
    mol_n_points: usize,
    mol_r_squared: Option<f64>,
}

/// Gene body coordinates for a gene appearing in this run's fusion records. Emitted in the
/// QC JSON so downstream plots (size-product enrichment, positional coherence) have gene
/// sizes/coords without re-opening the index. Only present when the index carries tx coords.
#[derive(Serialize)]
struct PanelGene {
    gene: String,
    chrom: String,
    tx_start: i64,
    tx_end: i64,
    body_len: i64,
}

/// Per-sample chimeric-noise QC summary — one JSON object per fusion run.
#[derive(Serialize)]
pub(crate) struct ChimeraNoiseSummary {
    sample_id: String,
    n_calls: usize,
    pub(crate) n_chimera_calls: usize,
    n_pass_calls: usize,
    total_fusion_fragments: i64,
    chimeric_fragments: i64,
    /// chimeric_fragments / total_fusion_fragments — the headline per-sample QC ratio.
    pub(crate) chimeric_fragment_fraction: Option<f64>,
    /// Fraction of chimera calls whose two genes sit on different chromosomes
    /// Library-prep chimeras pair genes close to at random, so noise runs far more
    /// interchromosomal than a sample's real fusions; a high fraction flags a noisy library.
    interchromosomal_fraction: Option<f64>,
    /// The gene fused (as chimera) to the most distinct partners, and that count.
    max_partners_gene: Option<String>,
    max_partners: u32,
    /// Genes fused to >= `HUB_DESCRIPTIVE_PARTNERS` distinct chimera partners.
    n_hub_genes: usize,
    /// Median / 95th-percentile enrichment over chimera calls; median ~1 by construction.
    median_chimera_enrichment: Option<f64>,
    p95_chimera_enrichment: Option<f64>,
    pub(crate) model: BackgroundModel,
    /// Named-breakend tails too short to be placed (`named::ShortTails`), which get no
    /// named-TSV row: shorter than one k-mer, and one k-mer long up to one short of the
    /// placement floor. Per-sample counts, so here and not in provenance (which holds
    /// settings); `null` when naming did not run.
    pub(crate) breakend_name_short_tails_below_k: Option<usize>,
    pub(crate) breakend_name_short_tails_below_floor: Option<usize>,
    /// Placed named tails rejected before a row (`named::NameReport::placed_local_or_own`,
    /// `placed_not_panel`); `null` when naming did not run.
    pub(crate) breakend_name_placed_local_or_own: Option<usize>,
    pub(crate) breakend_name_placed_not_panel: Option<usize>,
    /// Gene body coords/sizes for genes appearing in this run's records (empty when the index
    /// lacks tx coords). Lets the plotter compute size-product enrichment and position-in-gene
    /// without the index.
    panel_genes: Vec<PanelGene>,
}

/// Transcript body length of gene index `g`, or `None` when the index lacks transcript
/// coordinates (a legacy index without `gene_strand=1`), so a call whose genes have no
/// length is annotated `NA` rather than given a bogus background.
fn gene_body_len<HS: std::hash::BuildHasher + Sync>(
    index: &FusionIndex<HS>,
    g: u32,
) -> Option<f64> {
    if !index.has_strand {
        return None;
    }
    let i = g as usize;
    let start = *index.gene_tx_start.get(i)?;
    let end = *index.gene_tx_end.get(i)?;
    let len = end - start;
    if len > 0 {
        Some(len as f64)
    } else {
        None
    }
}

/// Sorted-slice percentile (0.0–1.0), nearest-rank. Assumes `v` is non-empty and sorted.
fn percentile_sorted(v: &[f64], p: f64) -> f64 {
    let idx = ((p * (v.len() as f64 - 1.0)).round() as usize).min(v.len() - 1);
    v[idx]
}

/// What counts as chimeric background: every call the contig filter did NOT admit.
///
/// Defined ONCE because it has already drifted once. This used to be spelled
/// `primary_filter() == "chimera"` in two places; when that verdict was removed the
/// per-sample summary was updated and the model fit was not, so the fit trained on zero points
/// and `expected_background` / `enrichment` were NA on every call of every run — silently,
/// because "too few points to fit" is a legitimate outcome. Two copies of a class definition
/// in one function is what made a half-applied change possible; there is now one.
fn is_background(r: &FusionRecord) -> bool {
    !r.is_pass()
}

/// Ordinary least squares on `(xs, ys)`, returning `(intercept, slope, r_squared, rmse)`.
///
/// `None` below [`NOISE_MODEL_MIN_POINTS`] or when x has no spread — the two ways a fit is
/// not a fit. Extracted so the reads model and the molecule model cannot drift apart: they
/// are the same regression over the same population, differing only in the response.
fn ols(xs: &[f64], ys: &[f64]) -> Option<(f64, f64, f64, f64)> {
    let n = xs.len();
    if n < NOISE_MODEL_MIN_POINTS || n != ys.len() {
        return None;
    }
    let mx = xs.iter().sum::<f64>() / n as f64;
    let my = ys.iter().sum::<f64>() / n as f64;
    let (mut sxx, mut sxy, mut syy) = (0.0f64, 0.0f64, 0.0f64);
    for i in 0..n {
        let dx = xs[i] - mx;
        let dy = ys[i] - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    if sxx <= 0.0 {
        return None;
    }
    let b = sxy / sxx;
    let a = my - b * mx;
    let r2 = if syy > 0.0 {
        (sxy * sxy) / (sxx * syy)
    } else {
        0.0
    };
    // Residual RMSE in log10 space (n-2 dof), reused for the VAF noise-sd.
    let sse = (syy - b * sxy).max(0.0);
    let dof = (n as f64 - 2.0).max(1.0);
    Some((a, b, r2, (sse / dof).sqrt()))
}

/// How surprising this much independent support is, if the pair only ever produced chimeric
/// background: `-log10 P(X >= n | Poisson(lambda))`.
///
/// One number, in the same units as a phred score, replacing what a conjunction of hard
/// thresholds gropes at. It is monotone in independent molecules, and because `lambda` comes
/// from the gene-size-product null it is automatically discounted for gene size — 20 molecules
/// between two large genes scores below 20 between two small ones, which no threshold knows.
///
/// EMIT-ONLY. Nothing filters on it. It exists to be calibrated against truth first, the same
/// way `n_starts` was measured before it was ever allowed to reject anything.
///
/// Scored on `n_footprints` — molecules distinguished by POSITION alone. Duplicates are not
/// independent observations, so the evidence in a call is the number of distinct originals;
/// `n_footprints` counts those by position alone (fragments pairwise farther apart than one
/// copy can be from another; see `--min-contig-molecules`). It is not bounded by `n_dedup`,
/// whose single-linkage groups can chain distinct positions together.
///
/// `None` when the null did not fit. Returns `0.0` at or below the background rate — no
/// surprise at all — never a negative score.
pub(crate) fn support_score(n: u32, lambda: f64) -> Option<f64> {
    if !lambda.is_finite() || lambda <= 0.0 || n == 0 {
        return None;
    }
    // ln P(X = n): -lambda + n*ln(lambda) - ln(n!). ln(n!) by summation rather than a lgamma
    // implementation — molecule counts are small and this runs once per contig.
    let ln_fact: f64 = (1..=n).map(|i| (i as f64).ln()).sum();
    let ln_pmf_n = -lambda + (n as f64) * lambda.ln() - ln_fact;

    // Sum the upper tail forward from n. Terms fall by lambda/(k+1) per step, so once k is
    // past lambda the series collapses fast and a relative-tolerance stop is exact to double
    // precision. The cap is a backstop for the n <= lambda case, where the tail is ~1 and the
    // score is ~0 anyway.
    let mut term = ln_pmf_n.exp();
    let mut total = term;
    let mut k = n;
    while k < n.saturating_add(100_000) {
        k += 1;
        term *= lambda / k as f64;
        if term <= 0.0 || term < total * 1e-15 {
            break;
        }
        total += term;
    }
    if total > 0.0 {
        Some((-total.log10()).max(0.0))
    } else {
        // The tail underflowed f64. The first term dominates by a factor of lambda/(n+1) per
        // step, so its own log IS the answer — reporting 0 here would invert the meaning of
        // the score on exactly the strongest calls.
        Some((-ln_pmf_n / std::f64::consts::LN_10).max(0.0))
    }
}

/// Fit the coverage-product background model (reads, and molecules) on the background calls
/// ([`is_background`]) and score every call against it. Returns per-call annotations aligned
/// with `records` and the QC summary. Pure over its inputs; mutates nothing.
pub(crate) fn compute_chimera_noise<HS: std::hash::BuildHasher + Sync>(
    records: &[FusionRecord],
    index: &FusionIndex<HS>,
    // Independent molecules on each record's REPRESENTATIVE contig (`n_footprints`), aligned
    // index-for-index with `records`. `None` when the pair assembled nothing.
    mol_counts: &[Option<u32>],
    // The run's sample (`sample_identity`): the summary names it whether or not there are calls.
    sample_id: &str,
) -> (Vec<CallBackground>, ChimeraNoiseSummary) {
    // log10(len_a * len_b) per record, computed once and reused.
    let logprod: Vec<Option<f64>> = records
        .iter()
        .map(|r| {
            match (
                gene_body_len(index, r.pair_key.0),
                gene_body_len(index, r.pair_key.1),
            ) {
                (Some(la), Some(lb)) => Some((la * lb).log10()),
                _ => None,
            }
        })
        .collect();

    // Fit the null on the calls the contig filter did NOT admit (PASS calls are excluded by
    // construction, so they score as outliers against their own background).
    //
    // `!r.is_pass()`, matching the per-sample summary below. This used to key on
    // `primary_filter() == "chimera"`, a verdict `FilterSet::from_contigs` has been unable to
    // produce since the pair-level filter stages were removed — so the fit trained on zero
    // points, `n < NOISE_MODEL_MIN_POINTS`
    // took the unfitted branch, and `expected_background` / `enrichment` were NA on every call
    // of every run, along with the model block and the two enrichment percentiles in the QC
    // JSON. It failed silently, because "not enough points to fit" is a legitimate outcome.
    // The summary below was updated when the verdict was removed; this was not.
    let mut xs = Vec::new();
    let mut ys = Vec::new();
    for (r, lp) in records.iter().zip(&logprod) {
        if is_background(r) && r.supporting_fragments >= 1 {
            if let Some(x) = lp {
                xs.push(*x);
                ys.push((r.supporting_fragments as f64).log10());
            }
        }
    }
    let n = xs.len();
    let (fit, intercept, slope, r_squared, residual_rmse) = match ols(&xs, &ys) {
        Some((a, b, r2, rmse)) => (true, Some(a), Some(b), Some(r2), Some(rmse)),
        None => (false, None, None, None, None),
    };

    // The SAME null, refitted against independent molecules. Same x (log10 of the gene-size
    // product), same background population, different response — so a contig's molecule count
    // is scored against a rate in molecule units.
    let mut mxs = Vec::new();
    let mut mys = Vec::new();
    for ((r, lp), nm) in records.iter().zip(&logprod).zip(mol_counts) {
        // `>= 1` mirrors the reads fit's `supporting_fragments >= 1`: the null is "pairs that got
        // far enough to make a claim", not "every pair in the panel". A pair that assembled no
        // junction contributes no molecule count and cannot inform a molecule-count null.
        if is_background(r) && nm.is_some_and(|m| m >= 1) {
            if let Some(x) = lp {
                mxs.push(*x);
                mys.push((nm.unwrap() as f64).log10());
            }
        }
    }
    let mol_model = ols(&mxs, &mys);
    let n_mol_points = mxs.len();

    // Score every call against the fitted null.
    let per_call: Vec<CallBackground> = records
        .iter()
        .zip(&logprod)
        .map(|(r, lp)| match (intercept, slope, lp) {
            (Some(a), Some(b), Some(x)) => {
                let expected = 10f64.powf(a + b * x);
                let enrichment = if expected > 0.0 {
                    Some(r.supporting_fragments as f64 / expected)
                } else {
                    None
                };
                CallBackground {
                    expected: Some(expected),
                    enrichment,
                    expected_mol: mol_model.map(|(ma, mb, _, _)| 10f64.powf(ma + mb * x)),
                }
            }
            _ => CallBackground {
                expected: None,
                enrichment: None,
                expected_mol: None,
            },
        })
        .collect();

    // Per-sample summary.
    let mut total_reads = 0i64;
    let mut chimeric_fragments = 0i64;
    let mut n_chimera = 0usize;
    let mut n_pass = 0usize;
    let mut n_interchrom = 0usize;
    let mut partners: HashMap<u32, HashSet<u32>> = HashMap::new();
    let mut chim_enrich: Vec<f64> = Vec::new();
    for (r, bg) in records.iter().zip(&per_call) {
        total_reads += r.supporting_fragments as i64;
        // "Chimeric background" now means every call the contig filter did NOT admit.
        // This used to key on the `chimera` verdict, which no longer exists — leaving it
        // would have made the QC JSON report 0 chimeric calls on every sample forever,
        // which reads as a clean run rather than a dead metric.
        if is_background(r) {
            n_chimera += 1;
            chimeric_fragments += r.supporting_fragments as i64;
            if r.chrom_a != r.chrom_b {
                n_interchrom += 1;
            }
            partners
                .entry(r.pair_key.0)
                .or_default()
                .insert(r.pair_key.1);
            partners
                .entry(r.pair_key.1)
                .or_default()
                .insert(r.pair_key.0);
            if let Some(e) = bg.enrichment {
                chim_enrich.push(e);
            }
        } else {
            n_pass += 1;
        }
    }
    let (max_partners, max_partners_gene) = partners
        .iter()
        .map(|(g, p)| (p.len() as u32, *g))
        // Ties go to the lowest gene index: `partners` is a HashMap, so without a total key
        // the gene named here would follow its per-process iteration order.
        .max_by_key(|&(count, g)| (count, std::cmp::Reverse(g)))
        .map(|(count, g)| {
            let name = index.gene_names.get(g as usize).cloned();
            (count, name)
        })
        .unwrap_or((0, None));
    let n_hub_genes = partners
        .values()
        .filter(|p| p.len() as u32 >= HUB_DESCRIPTIVE_PARTNERS)
        .count();
    chim_enrich.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    let (median_e, p95_e) = if chim_enrich.is_empty() {
        (None, None)
    } else {
        (
            Some(percentile_sorted(&chim_enrich, 0.5)),
            Some(percentile_sorted(&chim_enrich, 0.95)),
        )
    };

    // Gene coords/sizes for every gene appearing in this run's records — emitted so the
    // plotter has size-product and position-in-gene inputs without the index. Empty for
    // legacy indexes with no tx coords (`has_strand == false`).
    let mut seen_genes: Vec<u32> = records
        .iter()
        .flat_map(|r| [r.pair_key.0, r.pair_key.1])
        .collect();
    seen_genes.sort_unstable();
    seen_genes.dedup();
    let panel_genes: Vec<PanelGene> = if index.has_strand {
        seen_genes
            .iter()
            .filter_map(|&g| {
                let i = g as usize;
                let (name, chrom) = (index.gene_names.get(i)?, index.gene_chroms.get(i)?);
                let (start, end) = (*index.gene_tx_start.get(i)?, *index.gene_tx_end.get(i)?);
                (end > start).then(|| PanelGene {
                    gene: name.clone(),
                    chrom: chrom.clone(),
                    tx_start: start,
                    tx_end: end,
                    body_len: end - start,
                })
            })
            .collect()
    } else {
        Vec::new()
    };

    let summary = ChimeraNoiseSummary {
        sample_id: sample_id.to_string(),
        n_calls: records.len(),
        n_chimera_calls: n_chimera,
        n_pass_calls: n_pass,
        total_fusion_fragments: total_reads,
        chimeric_fragments,
        chimeric_fragment_fraction: (total_reads > 0)
            .then(|| chimeric_fragments as f64 / total_reads as f64),
        interchromosomal_fraction: (n_chimera > 0).then(|| n_interchrom as f64 / n_chimera as f64),
        max_partners_gene,
        max_partners,
        n_hub_genes,
        median_chimera_enrichment: median_e,
        p95_chimera_enrichment: p95_e,
        model: BackgroundModel {
            fit,
            intercept,
            slope,
            n_points: n,
            r_squared,
            residual_log10_rmse: residual_rmse,
            mol_fit: mol_model.is_some(),
            mol_intercept: mol_model.map(|(a, _, _, _)| a),
            mol_slope: mol_model.map(|(_, b, _, _)| b),
            mol_n_points: n_mol_points,
            mol_r_squared: mol_model.map(|(_, _, r2, _)| r2),
        },
        // Filled by the caller from the naming path's report.
        breakend_name_short_tails_below_k: None,
        breakend_name_short_tails_below_floor: None,
        breakend_name_placed_local_or_own: None,
        breakend_name_placed_not_panel: None,
        panel_genes,
    };

    (per_call, summary)
}

/// Write the per-sample chimeric-noise QC summary as pretty JSON.
/// The library's fragment length as qc.json discloses it (`measure::LibraryFragments`).
#[derive(Serialize)]
struct FragmentLengthQc {
    /// Fragments measured: both mates placed on one junction contig of their pair.
    n_fragments: usize,
    /// Their median contig-space length; `null` when none was measured.
    median: Option<usize>,
}

/// The missing-wall guard's cost (`filters::contig_verdict`, `wall_na`), over the pair path's
/// junction rows: how many fail `wall_na` (each would otherwise pass: the guard is the
/// verdict's last check), and how many of those cleared `shortarm` only through the
/// reference-window rescue (the junction TSV's `rescue_would_pass`, audit 7 D4-1).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct JunctionVerdictQc {
    pub(crate) n_junctions_wall_na: usize,
    pub(crate) n_junctions_rescue_would_pass: usize,
    /// Junction rows whose representative fails while another complete member passes
    /// (`member_would_pass`, audit 7 fix review F2-3): what the representative rule costs.
    pub(crate) n_junctions_member_would_pass: usize,
}

/// The QC JSON: the chimeric-noise summary, then where the run's molecule tags came from
/// (`umi_source`, `molecules::UmiCensus`), the records the read policy skipped or kept for the
/// duplicate flag alone and whether duplicate-flagged records were kept
/// (`n_duplicate_flagged_skipped`, `n_duplicate_flagged_kept`, `keep_duplicate_flagged`,
/// `read_policy`), the library's fragment length the `A::B::A'` linking
/// check weighed (`library_fragment_length`), the PASS calls the VCF cannot hold
/// (`n_pass_calls_without_vcf_record`), the junction contigs recruit extension would have moved
/// the walls of (`n_interval_moved_by_extension`), the repool splits refused for losing a
/// junction or allowed while replacing it with another (`splits_lost_junction`,
/// `splits_other_junction_only`), and the missing-wall guard's counts.
#[derive(Serialize)]
struct QcJson<'a> {
    #[serde(flatten)]
    summary: &'a ChimeraNoiseSummary,
    umi_source: &'a crate::fusions::molecules::UmiSourceQc,
    /// Records pass 1 skipped for the duplicate flag (0x400) alone: primary, not QC-fail, and a
    /// calling read but for the flag (`ReadPolicy::skips_as_duplicate`). Always written, 0
    /// included, as pass 1 always reads every record: its absence means not measured. 0 with
    /// `keep_duplicate_flagged`, which skips none.
    n_duplicate_flagged_skipped: u64,
    /// Records admitted as calling reads only because `--keep-duplicate-flagged` keeps
    /// duplicate-flagged ones (`ReadPolicy::keeps_as_duplicate`). Always written, 0 included;
    /// 0 without the flag. With the flag on it is what the skip count would have been.
    n_duplicate_flagged_kept: u64,
    /// `--keep-duplicate-flagged`: duplicate-flagged records were calling reads (not the
    /// default configuration).
    keep_duplicate_flagged: bool,
    /// Primary records beyond the first under one read name and mate, among the records the run
    /// collected (pass 1's gene-assigned reads, the candidate fragments' calling records): what
    /// `--allow-duplicate-primary-records` merged (audit 6 C6-047). Always written, 0 included;
    /// without the flag a run that would count one stops instead, so it is 0.
    n_duplicate_primary_records: u64,
    /// `--allow-duplicate-primary-records`: several primary records of one read were merged
    /// instead of refused (not the default configuration).
    allow_duplicate_primary_records: bool,
    /// Calling records whose CIGAR hard-clips bases (`H`): an aligner removed those bases from
    /// `SEQ`, so junction bases among them were never scanned and a call they carried can be
    /// missed. Always written, 0 included; standard aligners hard-clip only supplementary
    /// records, which are not calling records (audit 7 C7-097).
    n_hard_clipped_records: u64,
    library_fragment_length: FragmentLengthQc,
    /// Pair-path PASS calls the VCF writes no call record for
    /// (`vcf::pass_calls_without_vcf_record`; critic X1 of the audit 6 review): in the calls
    /// parquet/TSV, absent from a VCF read for its PASS set. Written only when not 0, so a run
    /// where it never happens has the same QC JSON as before the field existed.
    #[serde(skip_serializing_if = "Option::is_none")]
    n_pass_calls_without_vcf_record: Option<usize>,
    /// Junction contigs whose walls or junction interval the second pass's recruit extension
    /// would have moved (`Geometry::pre_extension`, EVB-4): their verdict and breakpoints read the
    /// contig as assembled. Written whenever the second pass ran, 0 included, so its absence means
    /// the comparison was not made rather than that nothing moved.
    #[serde(skip_serializing_if = "Option::is_none")]
    n_interval_moved_by_extension: Option<usize>,
    /// Repool splits refused because neither side rebuilt a junction contig (audit A13): the
    /// original contig was kept. Written whenever repooling ran, 0 included, so its absence means the
    /// pass was off rather than that nothing was refused.
    #[serde(skip_serializing_if = "Option::is_none")]
    splits_lost_junction: Option<usize>,
    /// Repool splits allowed whose sides rebuilt only junctions other than the original contig's
    /// (none carries its junction-spanning k-mers): the original junction is no longer in the
    /// output. Written whenever repooling ran, 0 included.
    #[serde(skip_serializing_if = "Option::is_none")]
    splits_other_junction_only: Option<usize>,
    /// The missing-wall guard's counts ([`JunctionVerdictQc`]). Written whenever walls were read
    /// (`--reference` with a strand-annotated index), 0 included: there the guard is in force,
    /// and a 0 says it cost nothing. Absent otherwise, where the guard cannot fire and a 0 would
    /// claim a check that never ran.
    #[serde(skip_serializing_if = "Option::is_none")]
    n_junctions_wall_na: Option<usize>,
    #[serde(skip_serializing_if = "Option::is_none")]
    n_junctions_rescue_would_pass: Option<usize>,
    #[serde(skip_serializing_if = "Option::is_none")]
    n_junctions_member_would_pass: Option<usize>,
    /// Breakend straddle-clusters at one gene wall merged only through the one-mismatch tolerance
    /// (a read's sequencing error near its junction, audit 7 C7-014). Written when breakend
    /// detection ran.
    #[serde(skip_serializing_if = "Option::is_none")]
    n_breakend_error_merges: Option<usize>,
    /// What the input held, as measured numbers (`fusions::coverage`): the record census with
    /// the reasons records were not calling reads, the modal read length and family sizes.
    /// Always written.
    census: &'a crate::fusions::coverage::Census,
    /// Every gene in the index, zeros included: the calling reads, fragments and raw fragments
    /// pass 1 assigned to it. Always written.
    gene_coverage: &'a [crate::fusions::coverage::GeneCoverage],
    /// What the run cost ([`RunResources`]): the only part of the QC JSON that varies between
    /// reruns of one input, so it is one object, written last, that a determinism check sets
    /// aside whole (Mark 2026-10-24).
    run_resources: RunResources,
}

/// What a run cost, measured once when the QC JSON is written: the process's peak resident
/// memory, the scan's thread count as resolved and the wall time since the run started. Sizes a
/// WDL's `memory_gb` from the sample itself. The file and the report's Sample QC carry the same
/// measurement.
#[derive(Serialize, Clone, Copy, Debug)]
pub(crate) struct RunResources {
    /// Peak resident set size so far, in MiB (`/proc/self/status` `VmHWM`, [`crate::mem`]).
    /// `null` where the OS gives no reading (not Linux). The last outputs (the report, the VCF)
    /// are written after it, so it can sit a little under the peak the run logs at exit.
    peak_rss_mb: Option<u64>,
    /// `--threads` as resolved: 0 is replaced by the logical CPUs it stands for.
    threads: u32,
    /// Whole seconds from the start of the run to the QC JSON's write.
    wall_s: u64,
}

impl RunResources {
    pub(crate) fn measure(threads: u32, started: std::time::Instant) -> Self {
        let threads = if threads == 0 {
            std::thread::available_parallelism().map_or(0, |n| n.get() as u32)
        } else {
            threads
        };
        RunResources {
            peak_rss_mb: crate::mem::peak_rss_mb(),
            threads,
            wall_s: started.elapsed().as_secs(),
        }
    }
}

impl<'a> QcJson<'a> {
    fn new(
        summary: &'a ChimeraNoiseSummary,
        umi_source: &'a crate::fusions::molecules::UmiSourceQc,
        duplicates: DuplicateFlagQc,
        n_fragments: usize,
        fragment_median: Option<usize>,
        n_pass_calls_without_vcf_record: usize,
        n_interval_moved_by_extension: Option<usize>,
        splits_lost_junction: Option<usize>,
        splits_other_junction_only: Option<usize>,
        wall_na: Option<JunctionVerdictQc>,
        breakend_error_merges: Option<usize>,
        coverage: &'a crate::fusions::coverage::Coverage,
        run_resources: RunResources,
    ) -> Self {
        QcJson {
            summary,
            umi_source,
            n_duplicate_flagged_skipped: duplicates.n_skipped,
            n_duplicate_flagged_kept: duplicates.n_kept,
            keep_duplicate_flagged: duplicates.keep,
            n_duplicate_primary_records: duplicates.n_duplicate_primary,
            allow_duplicate_primary_records: duplicates.allow_duplicate_primary,
            n_hard_clipped_records: duplicates.n_hard_clipped,
            library_fragment_length: FragmentLengthQc {
                n_fragments,
                median: fragment_median,
            },
            n_pass_calls_without_vcf_record: (n_pass_calls_without_vcf_record > 0)
                .then_some(n_pass_calls_without_vcf_record),
            n_interval_moved_by_extension,
            splits_lost_junction,
            splits_other_junction_only,
            n_junctions_wall_na: wall_na.map(|q| q.n_junctions_wall_na),
            n_junctions_rescue_would_pass: wall_na.map(|q| q.n_junctions_rescue_would_pass),
            n_junctions_member_would_pass: wall_na.map(|q| q.n_junctions_member_would_pass),
            n_breakend_error_merges: breakend_error_merges,
            census: &coverage.census,
            gene_coverage: &coverage.gene_coverage,
            run_resources,
        }
    }
}

/// What the run's read policy did with duplicate-flagged records, for qc.json: pass 1's counts of
/// records skipped for the flag alone and of those kept under `--keep-duplicate-flagged`, and
/// whether the flag was on.
#[derive(Clone, Copy, Debug)]
pub(crate) struct DuplicateFlagQc {
    pub(crate) n_skipped: u64,
    pub(crate) n_kept: u64,
    pub(crate) keep: bool,
    /// Primary records merged under `--allow-duplicate-primary-records` (C6-047): beyond the
    /// first under one read name and mate (`read_policy::DuplicatePrimaries`).
    pub(crate) n_duplicate_primary: u64,
    pub(crate) allow_duplicate_primary: bool,
    /// Calling records whose CIGAR hard-clips bases (C7-097).
    pub(crate) n_hard_clipped: u64,
}

/// The QC JSON as a value, for the HTML report's Sample QC: the same object
/// [`write_fusion_qc_json`] writes, so the page and the file cannot disagree.
pub(crate) fn fusion_qc_value(
    summary: &ChimeraNoiseSummary,
    umi_source: &crate::fusions::molecules::UmiSourceQc,
    duplicates: DuplicateFlagQc,
    n_fragments: usize,
    fragment_median: Option<usize>,
    n_pass_calls_without_vcf_record: usize,
    n_interval_moved_by_extension: Option<usize>,
    splits_lost_junction: Option<usize>,
    splits_other_junction_only: Option<usize>,
    wall_na: Option<JunctionVerdictQc>,
    breakend_error_merges: Option<usize>,
    coverage: &crate::fusions::coverage::Coverage,
    run_resources: RunResources,
) -> Option<serde_json::Value> {
    serde_json::to_value(QcJson::new(
        summary,
        umi_source,
        duplicates,
        n_fragments,
        fragment_median,
        n_pass_calls_without_vcf_record,
        n_interval_moved_by_extension,
        splits_lost_junction,
        splits_other_junction_only,
        wall_na,
        breakend_error_merges,
        coverage,
        run_resources,
    ))
    .ok()
}

pub(crate) fn write_fusion_qc_json(
    summary: &ChimeraNoiseSummary,
    umi_source: &crate::fusions::molecules::UmiSourceQc,
    duplicates: DuplicateFlagQc,
    n_fragments: usize,
    fragment_median: Option<usize>,
    n_pass_calls_without_vcf_record: usize,
    n_interval_moved_by_extension: Option<usize>,
    splits_lost_junction: Option<usize>,
    splits_other_junction_only: Option<usize>,
    wall_na: Option<JunctionVerdictQc>,
    breakend_error_merges: Option<usize>,
    coverage: &crate::fusions::coverage::Coverage,
    run_resources: RunResources,
    output: &Path,
) -> Result<()> {
    let mut file = crate::out_file::OutFile::create(output)
        .with_context(|| format!("failed to create fusion QC JSON: {}", output.display()))?;
    let qc = QcJson::new(
        summary,
        umi_source,
        duplicates,
        n_fragments,
        fragment_median,
        n_pass_calls_without_vcf_record,
        n_interval_moved_by_extension,
        splits_lost_junction,
        splits_other_junction_only,
        wall_na,
        breakend_error_merges,
        coverage,
        run_resources,
    );
    serde_json::to_writer_pretty(&mut file, &qc)
        .context("failed to serialize fusion QC metrics")?;
    file.commit()
}

#[cfg(test)]
mod score_tests {
    use super::support_score;

    /// Against a known Poisson tail. lambda = 1, n = 5:
    ///   P(X >= 5) = 1 - e^-1 (1 + 1 + 1/2 + 1/6 + 1/24) = 0.00365984...
    ///   -log10 => 2.4365...
    #[test]
    fn matches_the_poisson_upper_tail() {
        let s = support_score(5, 1.0).unwrap();
        assert!(
            (s - 2.4365).abs() < 1e-3,
            "expected ~2.4365 for n=5, lambda=1, got {s}"
        );
        // n = 1 is just P(X >= 1) = 1 - e^-lambda.
        let s1 = support_score(1, 1.0).unwrap();
        assert!(
            (s1 - -(1.0f64 - (-1.0f64).exp()).log10()).abs() < 1e-9,
            "n=1 must be exactly 1 - e^-lambda, got {s1}"
        );
    }

    /// More independent molecules is always a better call, and a bigger background rate is
    /// always a worse one. If either monotonicity fails the score cannot be thresholded.
    #[test]
    fn monotone_in_support_and_in_background() {
        let rising: Vec<f64> = (1..12).map(|n| support_score(n, 2.0).unwrap()).collect();
        for w in rising.windows(2) {
            assert!(w[1] > w[0], "score must rise with molecules: {rising:?}");
        }
        let falling: Vec<f64> = (1..12)
            .map(|i| support_score(10, i as f64).unwrap())
            .collect();
        for w in falling.windows(2) {
            assert!(
                w[1] < w[0],
                "score must fall as background rises: {falling:?}"
            );
        }
    }

    /// Gene size is the discount no threshold applies. Two calls with IDENTICAL support score
    /// differently when their genes differ in size, because lambda comes from the size product
    /// — the whole reason for scoring rather than thresholding `n_footprints`.
    #[test]
    fn identical_support_scores_lower_for_bigger_genes() {
        let small = support_score(12, 0.5).unwrap();
        let large = support_score(12, 4.0).unwrap();
        assert!(
            small > large,
            "12 molecules between small genes ({small}) must beat 12 between large ones ({large})"
        );
    }

    /// A call at or below its own background is not evidence, and must never score negative —
    /// a negative would sort below "no fit at all" once these are ranked.
    #[test]
    fn no_surprise_at_or_below_background() {
        assert_eq!(support_score(1, 50.0), Some(0.0));
        assert!(support_score(3, 20.0).unwrap() < 1e-6);
    }

    /// Deep true calls drive the tail below f64's smallest normal, where the naive
    /// `-log10(sum)` returns `inf` and the score silently inverts: the strongest calls in a
    /// run would rank as unscoreable. The first term dominates, so its log is the answer.
    #[test]
    fn an_extreme_tail_does_not_overflow_to_infinity() {
        let s = support_score(400, 0.5).unwrap();
        assert!(
            s.is_finite() && s > 100.0,
            "400 molecules against lambda=0.5 must be a large FINITE score, got {s}"
        );
        // Still monotone out there, which is what makes the fallback branch usable rather
        // than merely non-crashing.
        assert!(support_score(500, 0.5).unwrap() > s);
    }

    /// Guard rails: no rate, no score. Never a default that reads as a real measurement.
    #[test]
    fn unfitted_or_empty_is_none_not_zero() {
        assert_eq!(support_score(10, 0.0), None);
        assert_eq!(support_score(10, f64::NAN), None);
        assert_eq!(support_score(0, 1.0), None);
    }
}
