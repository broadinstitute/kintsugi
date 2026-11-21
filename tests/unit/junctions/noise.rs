//! Unit tests for `src/fusion_noise.rs`.

use crate::fusion_index::FusionIndex;
use crate::fusion_noise::compute_chimera_noise;
use crate::fusions::{FilterSet, FusionRecord};
use std::collections::HashMap;

/// `n` genes where gene `i` has a transcript body of 100 * (i + 1)^2 bases on `chr1` (even `i`)
/// or `chr2` (odd `i`).
fn index(n: usize, has_strand: bool) -> FusionIndex {
    let len = |i: usize| 100 * ((i + 1) * (i + 1)) as i64;
    FusionIndex {
        kmer_to_gene: Default::default(),
        gene_names: (0..n).map(|i| format!("G{i}")).collect(),
        gene_chroms: (0..n)
            .map(|i| if i % 2 == 0 { "chr1" } else { "chr2" }.to_string())
            .collect(),
        gene_strands: vec!['+'; n],
        gene_tx_start: vec![0; n],
        gene_tx_end: (0..n).map(len).collect(),
        has_strand,
        unique_kmers: None,
        gene_unique_total: None,
        multi_copy_kmers: None,
    }
}

fn record(index: &FusionIndex, a: u32, b: u32, support: i32, filter: &str) -> FusionRecord {
    FusionRecord {
        pair_key: (a, b),
        sample_id: "S".into(),
        gene_a: index.gene_names[a as usize].clone(),
        gene_b: index.gene_names[b as usize].clone(),
        chrom_a: index.gene_chroms[a as usize].clone(),
        chrom_b: index.gene_chroms[b as usize].clone(),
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

/// Every pair of the first `n` genes as a non-PASS call whose support is sqrt(len_a * len_b) =
/// 100 * (a + 1) * (b + 1) fragments: exactly the line log10(reads) = 0 + 0.5 * log10(product).
fn power_law_records(index: &FusionIndex, n: u32) -> Vec<FusionRecord> {
    let mut out = Vec::new();
    for a in 0..n {
        for b in (a + 1)..n {
            out.push(record(
                index,
                a,
                b,
                (100 * (a + 1) * (b + 1)) as i32,
                "lowfrag",
            ));
        }
    }
    out
}

fn json(summary: &impl serde::Serialize) -> serde_json::Value {
    serde_json::to_value(summary).unwrap()
}

fn close(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol
}

#[test]
fn the_background_fit_recovers_an_exact_power_law() {
    let idx = index(11, true);
    let mut records = power_law_records(&idx, 11);
    // A PASS call is scored against the fit but is not part of it.
    records.push(record(&idx, 0, 1, 5, "PASS"));
    let (per_call, summary) = compute_chimera_noise(&records, &idx, &[], "S");
    let j = json(&summary);
    let model = &j["model"];
    assert_eq!(model["fit"], true);
    assert_eq!(model["n_points"], 55);
    assert!(close(model["intercept"].as_f64().unwrap(), 0.0, 1e-9));
    assert!(close(model["slope"].as_f64().unwrap(), 0.5, 1e-9));
    assert!(close(model["r_squared"].as_f64().unwrap(), 1.0, 1e-9));
    assert!(model["residual_log10_rmse"].as_f64().unwrap() < 1e-6);

    // Pair (0, 1): expected = 10^(0 + 0.5 * log10(100 * 400)) = 200 = its own support.
    let first = per_call[0];
    assert!(close(first.expected.unwrap(), 200.0, 1e-6));
    assert!(close(first.enrichment.unwrap(), 1.0, 1e-9));
    // The PASS call (5 fragments against 200 expected) is scored but excluded from the summary
    // percentiles.
    let pass = per_call[55];
    assert!(close(pass.enrichment.unwrap(), 5.0 / 200.0, 1e-9));
    assert!(close(
        j["median_chimera_enrichment"].as_f64().unwrap(),
        1.0,
        1e-9
    ));
    assert!(close(
        j["p95_chimera_enrichment"].as_f64().unwrap(),
        1.0,
        1e-9
    ));
}

#[test]
fn the_summary_counts_background_and_pass_calls_and_their_fragments() {
    let idx = index(11, true);
    let mut records = power_law_records(&idx, 11);
    records.push(record(&idx, 0, 1, 5, "PASS"));
    let (_, summary) = compute_chimera_noise(&records, &idx, &[], "S");
    let j = json(&summary);
    // Sum over pairs a < b of 100 (a+1)(b+1) with a, b in 0..11: 100 * (66^2 - 506) / 2.
    assert_eq!(j["sample_id"], "S");
    assert_eq!(j["n_calls"], 56);
    assert_eq!(j["n_chimera_calls"], 55);
    assert_eq!(j["n_pass_calls"], 1);
    assert_eq!(j["chimeric_fragments"], 192_500);
    assert_eq!(j["total_fusion_fragments"], 192_505);
    assert!(close(
        j["chimeric_fragment_fraction"].as_f64().unwrap(),
        192_500.0 / 192_505.0,
        1e-12
    ));
    // Genes 0..11 sit on alternating chromosomes: 6 even and 5 odd, so 30 of the 55 pairs span
    // two chromosomes.
    assert!(close(
        j["interchromosomal_fraction"].as_f64().unwrap(),
        30.0 / 55.0,
        1e-12
    ));
}

#[test]
fn hub_genes_need_ten_partners_and_ties_name_the_lowest_gene_index() {
    let idx = index(11, true);
    let records = power_law_records(&idx, 11);
    let (_, summary) = compute_chimera_noise(&records, &idx, &[], "S");
    let j = json(&summary);
    // Every one of the 11 genes pairs with the other 10.
    assert_eq!(j["max_partners"], 10);
    assert_eq!(j["n_hub_genes"], 11);
    assert_eq!(j["max_partners_gene"], "G0");

    // Nine partners is below the hub threshold of ten.
    let smaller = power_law_records(&idx, 10);
    let (_, summary) = compute_chimera_noise(&smaller, &idx, &[], "S");
    let j = json(&summary);
    assert_eq!(j["max_partners"], 9);
    assert_eq!(j["n_hub_genes"], 0);
}

#[test]
fn the_molecule_fit_uses_only_background_pairs_that_assembled_a_contig() {
    let idx = index(11, true);
    let records = power_law_records(&idx, 11);
    // Molecules = (a + 1)(b + 1): log10 = 0.5 * log10(product) - 2.
    let mut mols = Vec::new();
    for r in &records {
        let (a, b) = r.pair_key;
        mols.push(Some((a + 1) * (b + 1)));
    }
    // The first pair assembled nothing and the second has a zero count: neither informs the fit.
    mols[0] = None;
    mols[1] = Some(0);
    let (per_call, summary) = compute_chimera_noise(&records, &idx, &mols, "S");
    let j = json(&summary);
    let model = &j["model"];
    assert_eq!(model["mol_fit"], true);
    assert_eq!(model["mol_n_points"], 53);
    assert!(close(model["mol_intercept"].as_f64().unwrap(), -2.0, 1e-9));
    assert!(close(model["mol_slope"].as_f64().unwrap(), 0.5, 1e-9));
    // Pair (0, 1) is excluded from the fit but still scored: (0 + 1)(1 + 1) = 2.
    assert!(close(per_call[0].expected_mol.unwrap(), 2.0, 1e-6));
}

#[test]
fn fewer_than_twenty_background_points_fit_nothing_and_every_call_is_na() {
    let idx = index(11, true);
    // 6 genes give 15 pairs.
    let records = power_law_records(&idx, 6);
    let (per_call, summary) = compute_chimera_noise(&records, &idx, &[], "S");
    let j = json(&summary);
    assert_eq!(j["model"]["fit"], false);
    assert_eq!(j["model"]["n_points"], 15);
    assert!(j["model"]["slope"].is_null());
    assert!(j["median_chimera_enrichment"].is_null());
    assert!(per_call
        .iter()
        .all(|c| c.expected.is_none() && c.enrichment.is_none() && c.expected_mol.is_none()));
}

#[test]
fn an_index_without_transcript_coordinates_gives_no_background_and_no_panel_genes() {
    let idx = index(11, false);
    let records = power_law_records(&idx, 11);
    let (per_call, summary) = compute_chimera_noise(&records, &idx, &[], "S");
    let j = json(&summary);
    assert_eq!(j["model"]["fit"], false);
    assert_eq!(j["model"]["n_points"], 0);
    assert_eq!(j["panel_genes"].as_array().unwrap().len(), 0);
    assert!(per_call.iter().all(|c| c.expected.is_none()));
    // The counts that need no lengths are still reported.
    assert_eq!(j["n_chimera_calls"], 55);
}

#[test]
fn calls_whose_genes_all_have_one_size_have_no_spread_to_fit() {
    // Twenty-five calls between the same two genes: n >= 20 but the size product never varies.
    let idx = index(2, true);
    let records: Vec<FusionRecord> = (0..25)
        .map(|i| record(&idx, 0, 1, 10 + i, "lowfrag"))
        .collect();
    let (per_call, summary) = compute_chimera_noise(&records, &idx, &[], "S");
    let j = json(&summary);
    assert_eq!(j["model"]["n_points"], 25);
    assert_eq!(j["model"]["fit"], false);
    assert!(per_call.iter().all(|c| c.expected.is_none()));
}

#[test]
fn panel_genes_list_each_gene_once_with_its_body_and_skip_empty_bodies() {
    let mut idx = index(3, true);
    // Gene 2 has a zero-length body: no coordinates to report, and no length for a background.
    idx.gene_tx_end[2] = idx.gene_tx_start[2];
    let records = vec![
        record(&idx, 0, 1, 7, "lowfrag"),
        record(&idx, 0, 2, 7, "lowfrag"),
    ];
    let (per_call, summary) = compute_chimera_noise(&records, &idx, &[], "S");
    let j = json(&summary);
    let genes = j["panel_genes"].as_array().unwrap();
    assert_eq!(genes.len(), 2);
    assert_eq!(genes[0]["gene"], "G0");
    assert_eq!(genes[0]["chrom"], "chr1");
    assert_eq!(genes[0]["tx_start"], 0);
    assert_eq!(genes[0]["tx_end"], 100);
    assert_eq!(genes[0]["body_len"], 100);
    assert_eq!(genes[1]["gene"], "G1");
    assert_eq!(genes[1]["body_len"], 400);
    assert!(per_call.iter().all(|c| c.expected.is_none()));
}

#[test]
fn summary_of_no_calls_names_the_sample_and_reports_no_ratios() {
    let idx = index(2, true);
    let (per_call, summary) = compute_chimera_noise(&[], &idx, &[], "sample_x");
    let j = json(&summary);
    assert!(per_call.is_empty());
    assert_eq!(j["sample_id"], "sample_x");
    assert_eq!(j["n_calls"], 0);
    assert!(j["chimeric_fragment_fraction"].is_null());
    assert!(j["interchromosomal_fraction"].is_null());
    assert!(j["max_partners_gene"].is_null());
    assert_eq!(j["max_partners"], 0);
}

#[test]
fn run_resources_resolve_zero_threads_to_the_logical_cpus() {
    let started = std::time::Instant::now();
    let r = crate::fusion_noise::RunResources::measure(0, started);
    let v = serde_json::to_value(r).unwrap();
    assert!(v["threads"].as_u64().unwrap() >= 1);
    let r = crate::fusion_noise::RunResources::measure(3, started);
    assert_eq!(serde_json::to_value(r).unwrap()["threads"], 3);
}
