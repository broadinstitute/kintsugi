//! Unit tests for `src/fusions/coverage.rs`: the pass-1 census and per-gene coverage that become
//! qc.json's `census` and `gene_coverage`.

use serde_json::{json, Value};

use crate::fusions::coverage::{finish, ScanCensus, ScanTotals};
use crate::fusions::ReadHit;
use crate::read_policy::ReadPolicy;

fn totals(records: u64, fragments: u64, raw: u64) -> ScanTotals {
    ScanTotals {
        records,
        on_target_reads: 0,
        source_fragments: fragments,
        source_raw_fragments: raw,
        duplicate_flags_on_consensus: false,
    }
}

/// A read hit assigned to gene 0 (the only gene a test can assign: the index is private) with
/// the given family size.
fn hit(family: u16) -> ReadHit {
    let mut h = ReadHit::for_kmer_hits(Vec::new());
    h.family = family;
    h
}

fn census_json(c: &ScanCensus, t: ScanTotals) -> Value {
    let names = vec!["GENEA".to_string()];
    serde_json::to_value(finish(c, t, std::iter::empty::<&Vec<ReadHit>>(), &names).census).unwrap()
}

#[test]
fn an_aligner_copy_flag_wins_over_qc_fail_and_duplicate() {
    let mut c = ScanCensus::default();
    let p = ReadPolicy::default();
    // 0x100 secondary, 0x200 QC-fail, 0x400 duplicate: the first reason in that order is kept.
    c.note_record(0x100 | 0x200 | 0x400, p, 100);
    c.note_record(0x800 | 0x200, p, 100);
    let j = census_json(&c, totals(2, 0, 0));
    assert_eq!(
        j["not_calling"],
        json!({"aligner_copy": 2, "qc_fail": 0, "duplicate": 0})
    );
    assert_eq!(j["calling_reads"], 0);
    assert_eq!(
        j["modal_read_length"],
        Value::Null,
        "no calling read, no modal length"
    );
}

#[test]
fn merging_censuses_adds_every_tally() {
    let p = ReadPolicy::default();
    let mut a = ScanCensus::default();
    a.note_record(0, p, 100);
    a.note_record(0x400, p, 100);
    a.note_family(1);
    a.note_on_target(0);
    let mut b = ScanCensus::default();
    b.note_record(0, p, 100);
    b.note_record(0, p, 150);
    b.note_record(0x200, p, 100);
    b.note_record(0x100, p, 100);
    b.note_family(1);
    b.note_family(7);
    b.note_on_target(0);
    b.note_on_target(0);
    a.merge(b);
    let names = vec!["GENEA".to_string()];
    let cov = finish(
        &a,
        totals(6, 3, 9),
        std::iter::empty::<&Vec<ReadHit>>(),
        &names,
    );
    let j = serde_json::to_value(&cov).unwrap();
    assert_eq!(j["census"]["calling_reads"], 3);
    assert_eq!(
        j["census"]["not_calling"],
        json!({"aligner_copy": 1, "qc_fail": 1, "duplicate": 1})
    );
    // Three reads of 100 bases against one of 150.
    assert_eq!(j["census"]["modal_read_length"], 100);
    assert_eq!(j["census"]["umi_family_size"]["n_singletons"], 2);
    assert_eq!(j["gene_coverage"][0]["on_target_reads"], 3);
}

#[test]
fn a_tie_between_read_lengths_goes_to_the_shorter_length() {
    let p = ReadPolicy::default();
    let mut c = ScanCensus::default();
    for len in [150, 100, 150, 100] {
        c.note_record(0, p, len);
    }
    assert_eq!(census_json(&c, totals(4, 0, 0))["modal_read_length"], 100);
    c.note_record(0, p, 150);
    assert_eq!(census_json(&c, totals(5, 0, 0))["modal_read_length"], 150);
}

#[test]
fn the_family_median_is_the_lower_middle_value_for_an_even_count() {
    let family_sizes = |sizes: &[u64]| {
        let mut c = ScanCensus::default();
        for &s in sizes {
            c.note_family(s);
        }
        census_json(&c, totals(0, sizes.len() as u64, sizes.iter().sum()))
    };
    // Four fragments: the lower of the two middle values.
    assert_eq!(family_sizes(&[8, 2, 6, 4])["umi_family_size"]["median"], 4);
    // Three: the middle one.
    assert_eq!(family_sizes(&[9, 1, 3])["umi_family_size"]["median"], 3);
    // One fragment: itself.
    assert_eq!(family_sizes(&[5])["umi_family_size"]["median"], 5);
    assert_eq!(family_sizes(&[5])["umi_family_size"]["n_singletons"], 0);
}

#[test]
fn the_mean_family_size_is_raw_fragments_over_fragments() {
    let c = ScanCensus::default();
    let j = census_json(&c, totals(0, 4, 10));
    assert_eq!(j["umi_family_size"]["mean"], 2.5);
    let none = census_json(&c, totals(0, 0, 0));
    assert_eq!(none["umi_family_size"]["mean"], Value::Null);
}

#[test]
fn a_fragment_counts_its_largest_family_and_a_zero_family_counts_as_one() {
    let names = vec!["GENEA".to_string()];
    let c = ScanCensus::default();
    // Fragment 1: two reads, families 3 and 9 -> 9. Fragment 2: a read with family 0 -> 1.
    let frag1 = vec![hit(3), hit(9)];
    let frag2 = vec![hit(0)];
    let cov = finish(&c, totals(3, 2, 10), [&frag1, &frag2], &names);
    let row = serde_json::to_value(&cov).unwrap()["gene_coverage"][0].clone();
    assert_eq!(row["on_target_fragments"], 2);
    assert_eq!(row["on_target_raw_fragments"], 10);
}

#[test]
fn a_read_assigned_to_a_gene_the_index_does_not_have_is_ignored() {
    // Gene 0 is assigned but there are no gene names: no row, and no panic.
    let c = ScanCensus::default();
    let frag = vec![hit(2)];
    let cov = finish(&c, totals(1, 1, 2), [&frag], &[]);
    assert!(cov.gene_coverage.is_empty());
}
