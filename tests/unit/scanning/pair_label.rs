//! Unit tests for `src/fusions/mod.rs`: the pair label, the contig role and the detect-fusions
//! argument checks.
use crate::fusions::{contig_role, fusion_pair_label};

#[test]
fn a_pair_label_names_the_genes_in_pair_key_order() {
    let names = vec![
        "GENEA".to_string(),
        "GENEB".to_string(),
        "GENEC".to_string(),
    ];
    assert_eq!(fusion_pair_label((0, 2), &names), "GENEA::GENEC");
    assert_eq!(fusion_pair_label((2, 1), &names), "GENEC::GENEB");
}

#[test]
fn a_contig_role_with_both_genes_and_a_clean_transition_is_a_junction() {
    assert_eq!(contig_role(5, 7, true), "junction");
}

#[test]
fn a_contig_role_with_both_genes_and_no_clean_transition_is_both_nojxn() {
    assert_eq!(contig_role(5, 7, false), "both-nojxn");
}

#[test]
fn a_contig_role_with_one_gene_is_that_genes_arm_whatever_the_junction_flag() {
    assert_eq!(contig_role(5, 0, false), "A-arm");
    assert_eq!(contig_role(5, 0, true), "A-arm");
    assert_eq!(contig_role(0, 7, false), "B-arm");
    assert_eq!(contig_role(0, 7, true), "B-arm");
}

#[test]
fn a_contig_role_with_no_panel_gene_kmers_is_off_target() {
    assert_eq!(contig_role(0, 0, false), "off-target");
    assert_eq!(contig_role(0, 0, true), "off-target");
}
