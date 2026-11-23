//! Unit tests for `src/fusions/run_record.rs` (the run record, `docs/OUTPUTS.md` "Run record").

use crate::fusions::run_record::{build, write, RecordInputs, RECORD_FORMAT};
use crate::fusions::vcf::CallEnd;
use crate::fusions::{BridgedCallRow, CallClass, CallRow, NamedCallRow};

fn coverage() -> crate::fusions::coverage::Coverage {
    crate::fusions::coverage::finish(
        &Default::default(),
        crate::fusions::coverage::ScanTotals {
            records: 0,
            on_target_reads: 0,
            source_fragments: 0,
            source_raw_fragments: 0,
            duplicate_flags_on_consensus: false,
        },
        std::iter::empty(),
        &[],
    )
}

fn row(pair_key: (u32, u32), filter: &str, class: CallClass) -> CallRow {
    CallRow {
        pair_key,
        record: None,
        sample_id: "S".into(),
        gene_a: format!("G{}", pair_key.0),
        gene_b: format!("G{}", pair_key.1),
        chrom_a: "chr1".into(),
        chrom_b: "chr2".into(),
        supporting_fragments: 7,
        n_spanning_reads: None,
        n_coherent_fragments: 0,
        filter: filter.into(),
        partner_order: "index".into(),
        n_unique_anchored: None,
        n_unassembled_fragments: 0,
        call_class: class,
        call_classes: vec![class],
        pair_filter: None,
        filter_reason: filter.into(),
        bridge_ids: Vec::new(),
        bridge: None,
        named: None,
        named_orientation: None,
        orientation_conflict: None,
        named_junction: None,
    }
}

fn names() -> Vec<String> {
    ["G0", "G1", "G2"].iter().map(|s| s.to_string()).collect()
}

fn prov(pairs: &[(&str, &str)]) -> Vec<(String, String)> {
    pairs
        .iter()
        .map(|(k, v)| (k.to_string(), v.to_string()))
        .collect()
}

fn record_json(
    provenance: &[(String, String)],
    rows: &[CallRow],
    panel_unique: &[String],
    ends: Option<&[CallEnd]>,
) -> serde_json::Value {
    let cov = coverage();
    let names = names();
    let rec = build(&RecordInputs {
        provenance,
        inputs: &[],
        coverage: &cov,
        call_rows: rows,
        panel_unique,
        provenance_path: std::path::Path::new("/some/dir/run.provenance.json"),
        call_ends: ends,
        gene_names: &names,
        outputs: &[],
    });
    serde_json::to_value(&rec).unwrap()
}

#[test]
fn the_record_copies_software_sample_and_the_provenance_file_name() {
    let p = prov(&[
        ("kintsugi_version", "9.9.9"),
        ("kintsugi_commit", "abc123"),
        ("kintsugi_dirty", "false"),
        ("sample_id", "S1"),
    ]);
    let v = record_json(&p, &[], &[], None);
    assert_eq!(v["record_format"], RECORD_FORMAT);
    assert_eq!(v["kintsugi"]["version"], "9.9.9");
    assert_eq!(v["kintsugi"]["commit"], "abc123");
    assert_eq!(v["kintsugi"]["dirty"], "false");
    assert_eq!(v["sample_id"], "S1");
    assert_eq!(v["provenance"], "run.provenance.json");
}

#[test]
fn the_record_with_empty_provenance_has_empty_strings_not_missing_fields() {
    let v = record_json(&[], &[], &[], None);
    assert_eq!(v["kintsugi"]["version"], "");
    assert_eq!(v["sample_id"], "");
    assert_eq!(v["calls"], serde_json::json!([]));
}

#[test]
fn artifacts_are_the_documented_provenance_keys_and_nothing_else() {
    let p = prov(&[
        ("index_fingerprint", "f1"),
        ("reference_kmers_builder", "b"),
        ("reference_positions_digest", "d"),
        ("input_index", "idx.fi"),
        ("input_reference", "ref.fa"),
        ("reference_content", "rc"),
        ("bam_assembly", "ba"),
        ("bam_content", "bc"),
        ("assembly_check", "ok"),
        ("content_check", "ok"),
        ("content_digest", "cd"),
        ("sample_id", "S1"),
        ("min_support", "3"),
        ("input_bam", "x.bam"),
    ]);
    let v = record_json(&p, &[], &[], None);
    let got: std::collections::BTreeSet<String> = v["artifacts"]
        .as_object()
        .unwrap()
        .keys()
        .cloned()
        .collect();
    let want: std::collections::BTreeSet<String> = [
        "index_fingerprint",
        "reference_kmers_builder",
        "reference_positions_digest",
        "input_index",
        "input_reference",
        "reference_content",
        "bam_assembly",
        "bam_content",
        "assembly_check",
        "content_check",
        "content_digest",
    ]
    .iter()
    .map(|s| s.to_string())
    .collect();
    assert_eq!(got, want);
    assert_eq!(v["artifacts"]["input_index"], "idx.fi");
}

#[test]
fn only_pass_rows_are_calls_and_n_calls_counts_each_carrying_class_with_zeros() {
    let rows = vec![
        row((0, 1), "PASS", CallClass::Pair),
        row((0, 2), "lowsupport", CallClass::Pair),
        row((1, 2), "PASS", CallClass::Bridged),
        row((0, 1), "PASS", CallClass::Pair),
    ];
    let v = record_json(&[], &rows, &[], None);
    let calls = v["calls"].as_array().unwrap();
    // The `row` of a call is its position among ALL rows, so the rejected row 1 leaves a gap.
    let positions: Vec<u64> = calls.iter().map(|c| c["row"].as_u64().unwrap()).collect();
    assert_eq!(positions, vec![0, 2, 3]);
    assert_eq!(v["n_calls"]["pair"], 2);
    assert_eq!(v["n_calls"]["bridged"], 1);
    assert_eq!(v["n_calls"]["named_breakend"], 0);
    assert_eq!(calls[1]["call_class"], "bridged");
    assert_eq!(calls[0]["gene_a"], "G0");
    assert_eq!(calls[0]["chrom_b"], "chr2");
    assert_eq!(calls[0]["supporting_fragments"], 7);
}

#[test]
fn a_call_carries_the_bridge_and_named_identifiers_and_molecule_counts() {
    let mut r = row((0, 1), "PASS", CallClass::Pair);
    r.call_classes = vec![
        CallClass::Pair,
        CallClass::Bridged,
        CallClass::NamedBreakend,
    ];
    r.bridge_ids = vec!["BR1".into(), "BR2".into()];
    r.bridge = Some(BridgedCallRow {
        id: "BR1".into(),
        pair_key: (0, 1),
        n_fragments: 6,
        n_molecules: 5,
        span: 10,
    });
    r.named = Some(NamedCallRow {
        id: "NB1".into(),
        pair_key: (0, 1),
        partner_label: None,
        five_three: None,
        orientation_reason: "antisense",
        n_fragments: 4,
        n_molecules: 3,
        margin: 2,
        thin_margin: false,
        tail_len: 50,
        site: None,
    });
    let v = record_json(&[], &[r], &[], None);
    let c = &v["calls"][0];
    assert_eq!(c["bridge_ids"], serde_json::json!(["BR1", "BR2"]));
    assert_eq!(c["bridge_molecules"], 5);
    assert_eq!(c["named_id"], "NB1");
    assert_eq!(c["named_molecules"], 3);
    assert_eq!(
        c["call_classes"],
        serde_json::json!(["pair", "bridged", "named_breakend"])
    );
    assert_eq!(c["flags"], serde_json::json!([]));
}

#[test]
fn a_call_without_bridge_or_named_evidence_has_empty_and_null_fields() {
    let v = record_json(&[], &[row((0, 1), "PASS", CallClass::Pair)], &[], None);
    let c = &v["calls"][0];
    assert_eq!(c["bridge_ids"], serde_json::json!([]));
    assert!(c["bridge_molecules"].is_null());
    assert!(c["named_id"].is_null());
    assert!(c["named_molecules"].is_null());
    assert_eq!(c["panel_unique_arm"], serde_json::json!([]));
}

#[test]
fn flags_name_each_fact_the_row_carries_in_a_fixed_order() {
    let mut r = row((0, 1), "PASS", CallClass::Pair);
    r.partner_order = "reciprocal".into();
    r.orientation_conflict = Some(true);
    r.record = Some(0);
    r.named = Some(NamedCallRow {
        id: "NB1".into(),
        pair_key: (0, 1),
        partner_label: None,
        five_three: None,
        orientation_reason: "5to3",
        n_fragments: 4,
        n_molecules: 3,
        margin: 1,
        thin_margin: true,
        tail_len: 50,
        site: None,
    });
    let pu = vec!["G0,G1".to_string()];
    let v = record_json(&[], &[r], &pu, None);
    let c = &v["calls"][0];
    assert_eq!(
        c["flags"],
        serde_json::json!([
            "reciprocal",
            "named_thin_margin",
            "orientation_conflict",
            "panel_unique_arm"
        ])
    );
    assert_eq!(c["panel_unique_arm"], serde_json::json!(["G0", "G1"]));
}

#[test]
fn an_orientation_conflict_of_false_or_unset_raises_no_flag() {
    let mut r = row((0, 1), "PASS", CallClass::Pair);
    r.orientation_conflict = Some(false);
    let v = record_json(&[], &[r, row((0, 2), "PASS", CallClass::Pair)], &[], None);
    assert_eq!(v["calls"][0]["flags"], serde_json::json!([]));
    assert_eq!(v["calls"][1]["flags"], serde_json::json!([]));
}

#[test]
fn a_panel_unique_label_of_na_or_none_or_a_missing_record_names_no_arm() {
    for label in ["NA", "none"] {
        let mut r = row((0, 1), "PASS", CallClass::Pair);
        r.record = Some(0);
        let v = record_json(&[], &[r], &[label.to_string()], None);
        assert_eq!(v["calls"][0]["panel_unique_arm"], serde_json::json!([]));
        assert_eq!(v["calls"][0]["flags"], serde_json::json!([]), "{label}");
    }
    // A record index past the labels (or no record at all) is not measured.
    let mut r = row((0, 1), "PASS", CallClass::Pair);
    r.record = Some(5);
    let v = record_json(&[], &[r], &["G0".to_string()], None);
    assert_eq!(v["calls"][0]["panel_unique_arm"], serde_json::json!([]));
}

fn end(id: &str, event: &str, kind: &str, genes: &str) -> CallEnd {
    CallEnd {
        id: id.into(),
        event: event.into(),
        kind: kind.into(),
        genes: genes.into(),
        chrom: "chr1".into(),
        pos: 100,
        cipos: Some([-2, 0]),
        gene: Some("G0".into()),
    }
}

#[test]
fn breakpoints_are_null_without_a_vcf_and_empty_when_the_vcf_has_no_record() {
    let rows = [row((0, 1), "PASS", CallClass::Pair)];
    let v = record_json(&[], &rows, &[], None);
    assert!(v["calls"][0]["breakpoints"].is_null());
    let v = record_json(&[], &rows, &[], Some(&[]));
    assert_eq!(v["calls"][0]["breakpoints"], serde_json::json!([]));
}

#[test]
fn a_call_takes_the_junction_ends_of_its_pair_and_the_ends_of_its_bridge_and_named_events() {
    let mut r = row((0, 1), "PASS", CallClass::Pair);
    r.bridge_ids = vec!["BR1".into()];
    r.named = Some(NamedCallRow {
        id: "NB4".into(),
        pair_key: (0, 1),
        partner_label: None,
        five_three: None,
        orientation_reason: "5to3",
        n_fragments: 4,
        n_molecules: 3,
        margin: 1,
        thin_margin: false,
        tail_len: 50,
        site: None,
    });
    let ends = vec![
        end("J1a", "J1", "junction", "G0::G1"),
        end("J2a", "J2", "junction", "G0::G2"),
        end("B1a", "BR1", "bridged", "G0::G1"),
        end("B2a", "BR2", "bridged", "G0::G1"),
        end("N4a", "NB4", "named", "G0::G1"),
        end("N5a", "NB5", "named", "G0::G1"),
    ];
    let v = record_json(&[], &[r], &[], Some(&ends));
    let bp = v["calls"][0]["breakpoints"].as_array().unwrap();
    let ids: Vec<&str> = bp.iter().map(|e| e["id"].as_str().unwrap()).collect();
    // The junction of another pair (J2), another bridge (BR2) and another named call (NB5)
    // are not this call's, even where the gene label matches (BR2).
    assert_eq!(ids, vec!["J1a", "B1a", "N4a"]);
    assert_eq!(bp[0]["type"], "junction");
    assert_eq!(bp[0]["pos"], 100);
    assert_eq!(bp[0]["cipos"], serde_json::json!([-2, 0]));
    assert!(
        bp[0].get("genes").is_none(),
        "the pair label is not serialised"
    );
}

#[test]
fn the_record_is_written_as_pretty_json_with_a_final_newline() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("run.run_record.json");
    let cov = coverage();
    let names = names();
    let p = prov(&[("sample_id", "S9")]);
    let rec = build(&RecordInputs {
        provenance: &p,
        inputs: &[],
        coverage: &cov,
        call_rows: &[],
        panel_unique: &[],
        provenance_path: std::path::Path::new("run.provenance.json"),
        call_ends: None,
        gene_names: &names,
        outputs: &[],
    });
    write(&rec, &path).unwrap();
    let text = std::fs::read_to_string(&path).unwrap();
    assert!(text.ends_with("}\n"), "{text:?}");
    assert!(text.contains("\n  \"record_format\": 1"), "pretty printed");
    let v: serde_json::Value = serde_json::from_str(&text).unwrap();
    assert_eq!(v["sample_id"], "S9");
}

#[test]
fn writing_the_record_into_a_missing_directory_names_the_record_in_the_error() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("no_such_dir").join("run.run_record.json");
    let cov = coverage();
    let rec = build(&RecordInputs {
        provenance: &[],
        inputs: &[],
        coverage: &cov,
        call_rows: &[],
        panel_unique: &[],
        provenance_path: std::path::Path::new("p.json"),
        call_ends: None,
        gene_names: &[],
        outputs: &[],
    });
    let e = write(&rec, &path).expect_err("no directory to write into");
    assert!(
        format!("{e:#}").contains("failed to create the run record"),
        "{e:#}"
    );
}
