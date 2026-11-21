//! Unit tests for `src/fusions/molecules.rs`: molecule tags, the UMI census and independent
//! molecule counts.

use rust_htslib::bam;

use crate::fusions::molecules::{
    assembly_molecules, assembly_observations, independent_molecules, record_umi,
    record_umi_and_source, Arm, JunctionRead, MoleculeCount, UmiCensus, UmiSourceQc, ARM_REACH,
};

fn record(name: &str, rx: Option<&str>) -> bam::Record {
    let mut r = bam::Record::new();
    r.set(name.as_bytes(), None, b"ACGT", &[30; 4]);
    if let Some(u) = rx {
        r.push_aux(b"RX", bam::record::Aux::String(u)).unwrap();
    }
    r
}

fn read<'a>(fragment: &'a str, umi: &'a str, j: usize, len: usize) -> JunctionRead<'a> {
    JunctionRead {
        fragment: fragment.as_bytes(),
        umi,
        j,
        len,
    }
}

#[test]
fn a_record_tag_is_its_rx_normalised_else_the_read_name_umi_else_empty() {
    // RX first, the halves of a duplex UMI sorted; the source is not the read name.
    let r = record("q:1:TTG+AAC", Some("CCA+AAC"));
    assert_eq!(record_umi(&r), "AAC-CCA");
    assert_eq!(record_umi_and_source(&r), ("AAC-CCA".to_string(), false));
    // No RX: the read name's last colon field.
    let r = record("q:1:TTG+AAC", None);
    assert_eq!(record_umi_and_source(&r), ("AAC-TTG".to_string(), true));
    // An empty RX is no RX.
    let r = record("q:1:TTG+AAC", Some(""));
    assert_eq!(record_umi_and_source(&r), ("AAC-TTG".to_string(), true));
    // Neither: no tag, and the tag is said to come from the name.
    let r = record("plain_name", None);
    assert_eq!(record_umi(&r), "");
    assert_eq!(record_umi_and_source(&r), (String::new(), true));
}

#[test]
fn a_barcode_in_the_read_names_ignores_only_name_tags_and_never_an_empty_one() {
    let mut c = UmiCensus::default();
    for i in 0..20 {
        c.observe(&record(&format!("r{i}:ACG+TTA"), None));
    }
    assert!(c.ignores("ACG+TTA", true));
    assert!(!c.ignores("", true), "an empty tag is already untagged");
    assert!(
        !c.ignores("GGG+CCC", true),
        "a different value is a real UMI"
    );
    assert!(!c.ignores("ACG+TTA", false), "RX is never a name barcode");
    // No barcode decided: nothing is ignored.
    let few = UmiCensus::default();
    assert!(!few.ignores("ACG+TTA", true));
}

#[test]
fn the_qc_umi_source_serialises_without_an_rx_constant_when_there_is_none() {
    let mut c = UmiCensus::default();
    c.observe(&record("a", Some("AC+GT")));
    c.observe(&record("b", Some("TT+GG")));
    c.observe(&record("c", None));
    let qc = UmiSourceQc::from(&c);
    assert_eq!(
        (qc.source, qc.n_records_rx, qc.n_records_none),
        ("RX", 2, 1)
    );
    let j = serde_json::to_value(&qc).unwrap();
    assert!(j.get("rx_constant").is_none(), "{j}");
    assert_eq!(j["n_records_rx_empty"], 0, "written even when 0");
    assert_eq!(j["read_name_barcode"], serde_json::Value::Null);
}

#[test]
fn one_fragments_reads_are_one_molecule_with_the_first_non_empty_tag_and_the_union_footprint() {
    // Two reads of fragment "a" (the first untagged), one of "b".
    let reads = [
        read("a", "", 40, 100),
        read("a", "AC-GT", 10, 100),
        read("b", "TT-GG", 40, 100),
    ];
    let c = independent_molecules(&reads);
    assert_eq!(c.fragments, 2, "reads of one name are one fragment");
    assert_eq!(c.tags, Some(2), "AC-GT for a, TT-GG for b");
}

#[test]
fn independent_molecules_is_the_smaller_of_footprints_and_tags_plus_untagged() {
    // Three well-separated footprints sharing two tags: independent = min(3, 2).
    let reads = [
        read("a", "AC-GT", 40, 100),
        read("b", "AC-GT", 400, 100),
        read("c", "TT-GG", 900, 100),
    ];
    assert_eq!(
        independent_molecules(&reads),
        MoleculeCount {
            independent: 2,
            footprints: 3,
            tags: Some(2),
            fragments: 3,
        }
    );
    // Add an untagged fragment: it counts once towards the tags.
    let mut more = reads.to_vec();
    more.push(read("d", "", 1500, 100));
    let c = independent_molecules(&more);
    assert_eq!((c.footprints, c.tags, c.independent), (4, Some(3), 3));
    assert_eq!(independent_molecules(&[]), MoleculeCount::default());
}

#[test]
fn an_arm_needs_at_least_one_kmer_and_a_default_reach_of_a_kilobase() {
    assert!(Arm::new(b"ACGTACGTAC", b"GGTTGGTT", 23).is_none());
    assert!(Arm::new(b"", b"", 23).is_none());
    assert!(Arm::new(b"ACGT".repeat(10).as_slice(), b"", 23).is_some());
    assert_eq!(ARM_REACH, 1_000);
}

#[test]
fn an_empty_assembly_pool_has_no_molecules_and_no_observations() {
    assert!(assembly_molecules(&[], 23).is_empty());
    assert!(assembly_observations(&[], 23).is_empty());
}
