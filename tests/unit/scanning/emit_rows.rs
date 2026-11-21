//! Unit tests for `src/fusions/emit.rs`: the filter set, the call classes and the call rows.
use crate::fusions::{
    build_call_rows, BridgedCallRow, CallClass, FilterSet, FusionRecord, NamedCallRow,
};
use std::collections::HashMap;

fn names() -> (Vec<String>, Vec<String>) {
    (
        vec!["GENEA".into(), "GENEB".into(), "GENEC".into()],
        vec!["chr1".into(), "chr2".into(), "chr3".into()],
    )
}

fn record(pair_key: (u32, u32), filter: &str, partner_order: &str) -> FusionRecord {
    let (gn, gc) = names();
    FusionRecord {
        pair_key,
        sample_id: "S".into(),
        gene_a: gn[pair_key.0 as usize].clone(),
        gene_b: gn[pair_key.1 as usize].clone(),
        chrom_a: gc[pair_key.0 as usize].clone(),
        chrom_b: gc[pair_key.1 as usize].clone(),
        supporting_fragments: 4,
        n_spanning_reads: 3,
        n_coherent_fragments: 2,
        filter: FilterSet::from(filter),
        filter_reason: filter.to_string(),
        partner_order: partner_order.to_string(),
        gene_a_is_pair_key_0: true,
        n_unique_anchored: None,
        n_unassembled_fragments: 0,
    }
}

fn bridge(id: &str, pair_key: (u32, u32), n_molecules: usize) -> BridgedCallRow {
    BridgedCallRow {
        id: id.into(),
        pair_key,
        n_fragments: n_molecules + 1,
        n_molecules,
        span: 0,
    }
}

fn named(id: &str, pair_key: (u32, u32), five_three: Option<(u32, u32)>) -> NamedCallRow {
    NamedCallRow {
        id: id.into(),
        pair_key,
        partner_label: None,
        five_three,
        orientation_reason: if five_three.is_some() {
            "5to3"
        } else {
            "strand_unknown"
        },
        n_fragments: 5,
        n_molecules: 4,
        margin: 20,
        thin_margin: false,
        tail_len: 30,
        site: None,
    }
}

#[test]
fn a_filter_set_compares_equal_to_a_str_and_to_a_str_reference() {
    let f = FilterSet::from("lowfrag");
    assert!(f == *"lowfrag");
    assert!(f == "lowfrag");
    assert!(f != *"nocontig");
    assert!(f != "PASS");
}

#[test]
fn a_filter_set_displays_as_its_joined_ids() {
    assert_eq!(
        FilterSet::from("lowfrag;extra").to_string(),
        "lowfrag;extra"
    );
}

#[test]
fn a_record_is_pass_for_pass_or_an_empty_set_and_not_otherwise() {
    assert!(record((0, 1), "PASS", "index").is_pass());
    assert!(record((0, 1), "", "index").is_pass());
    assert!(!record((0, 1), "lowfrag", "index").is_pass());
}

#[test]
fn the_primary_filter_follows_the_precedence_nocontig_before_lowfrag() {
    let r = record((0, 1), "lowfrag;nocontig", "index");
    assert_eq!(r.primary_filter(), "nocontig");
    assert_eq!(r.secondary_filters(), vec!["lowfrag".to_string()]);
}

#[test]
fn a_set_of_unranked_ids_takes_its_first_id_as_primary() {
    let r = record((0, 1), "zzz;aaa", "index");
    assert_eq!(r.primary_filter(), "zzz");
    assert_eq!(r.secondary_filters(), vec!["aaa".to_string()]);
}

#[test]
fn a_pass_record_has_no_secondary_filters() {
    let r = record((0, 1), "PASS", "index");
    assert_eq!(r.primary_filter(), "PASS");
    assert!(r.secondary_filters().is_empty());
}

#[test]
fn pair_key_sides_follow_the_pair_key_whatever_order_gene_a_and_gene_b_hold() {
    let mut r = record((0, 2), "PASS", "5to3");
    assert_eq!(r.pair_key_sides(), (("GENEA", "chr1"), ("GENEC", "chr3")));
    // After a 5'->3' swap the displayed fields are reversed and the flag is false.
    std::mem::swap(&mut r.gene_a, &mut r.gene_b);
    std::mem::swap(&mut r.chrom_a, &mut r.chrom_b);
    r.gene_a_is_pair_key_0 = false;
    assert_eq!(r.pair_key_sides(), (("GENEA", "chr1"), ("GENEC", "chr3")));
}

#[test]
fn call_classes_have_stable_labels() {
    assert_eq!(CallClass::Pair.as_str(), "pair");
    assert_eq!(CallClass::Bridged.as_str(), "bridged");
    assert_eq!(CallClass::NamedBreakend.as_str(), "named_breakend");
}

#[test]
fn call_classes_sort_in_precedence_order() {
    assert!(CallClass::Pair < CallClass::Bridged);
    assert!(CallClass::Bridged < CallClass::NamedBreakend);
}

#[test]
fn a_row_found_by_all_three_routes_lists_its_classes_in_precedence_order() {
    let (gn, gc) = names();
    let rows = build_call_rows(
        &[record((0, 1), "PASS", "5to3")],
        vec![bridge("BR1", (0, 1), 3), bridge("BR2", (0, 1), 3)],
        vec![named("NB1", (0, 1), Some((0, 1)))],
        "S",
        &gn,
        &gc,
        &HashMap::new(),
    );
    assert_eq!(rows.len(), 1);
    assert_eq!(rows[0].call_classes_str(), "pair,bridged,named_breakend");
    assert_eq!(rows[0].bridge_ids_str().as_deref(), Some("BR1,BR2"));
    assert_eq!(rows[0].call_class, CallClass::Pair);
    // Equal molecule and fragment counts: the first bridge describes the row.
    assert_eq!(rows[0].bridge.as_ref().unwrap().id, "BR1");
}

#[test]
fn a_row_with_no_bridge_has_no_bridge_ids() {
    let (gn, gc) = names();
    let rows = build_call_rows(
        &[record((0, 1), "PASS", "index")],
        vec![],
        vec![],
        "S",
        &gn,
        &gc,
        &HashMap::new(),
    );
    assert_eq!(rows[0].bridge_ids_str(), None);
    assert_eq!(rows[0].call_classes_str(), "pair");
}

#[test]
fn a_failing_pair_row_is_carried_and_passed_by_a_bridge_but_keeps_its_own_verdict() {
    let (gn, gc) = names();
    let rows = build_call_rows(
        &[record((0, 1), "lowfrag", "index")],
        vec![bridge("BR1", (0, 1), 3)],
        vec![],
        "S",
        &gn,
        &gc,
        &HashMap::new(),
    );
    let r = &rows[0];
    assert_eq!(r.call_class, CallClass::Bridged);
    assert_eq!(r.filter, "PASS");
    assert_eq!(r.filter_reason, "PASS");
    assert_eq!(r.pair_filter.as_deref(), Some("lowfrag"));
}

#[test]
fn a_failing_pair_row_with_no_other_class_keeps_its_verdict_and_class() {
    let (gn, gc) = names();
    let rows = build_call_rows(
        &[record((0, 1), "nocontig", "index")],
        vec![],
        vec![],
        "S",
        &gn,
        &gc,
        &HashMap::new(),
    );
    assert_eq!(rows[0].call_class, CallClass::Pair);
    assert_eq!(rows[0].filter, "nocontig");
    assert_eq!(rows[0].filter_reason, "nocontig");
}

#[test]
fn rows_are_ordered_pair_records_then_bridged_only_then_named_only() {
    let (gn, gc) = names();
    let rows = build_call_rows(
        &[record((0, 1), "PASS", "5to3")],
        vec![bridge("BR1", (1, 2), 2)],
        vec![named("NB1", (0, 2), Some((2, 0)))],
        "S",
        &gn,
        &gc,
        &HashMap::new(),
    );
    let order: Vec<(u32, u32)> = rows.iter().map(|r| r.pair_key).collect();
    assert_eq!(order, vec![(0, 1), (1, 2), (0, 2)]);
    assert_eq!(rows[1].call_class, CallClass::Bridged);
    assert_eq!(rows[2].call_class, CallClass::NamedBreakend);
}

#[test]
fn a_named_only_row_takes_the_named_calls_five_prime_first_order() {
    let (gn, gc) = names();
    let rows = build_call_rows(
        &[],
        vec![],
        vec![named("NB1", (0, 2), Some((2, 0)))],
        "S",
        &gn,
        &gc,
        &HashMap::new(),
    );
    let r = &rows[0];
    assert_eq!((r.gene_a.as_str(), r.gene_b.as_str()), ("GENEC", "GENEA"));
    assert_eq!((r.chrom_a.as_str(), r.chrom_b.as_str()), ("chr3", "chr1"));
    assert_eq!(r.partner_order, "5to3");
    assert_eq!(r.n_spanning_reads, None);
    assert_eq!(r.supporting_fragments, 5);
    assert_eq!(
        r.five_three_label(),
        Some(("GENEC::GENEA".to_string(), "5to3"))
    );
}

#[test]
fn a_named_only_row_with_an_undetermined_order_stays_in_gene_index_order_with_no_label() {
    let (gn, gc) = names();
    let rows = build_call_rows(
        &[],
        vec![],
        vec![named("NB1", (0, 2), None)],
        "S",
        &gn,
        &gc,
        &HashMap::new(),
    );
    let r = &rows[0];
    assert_eq!((r.gene_a.as_str(), r.gene_b.as_str()), ("GENEA", "GENEC"));
    assert_eq!(r.partner_order, "index");
    assert_eq!(r.five_three_label(), None);
}

#[test]
fn a_tied_partner_is_shown_by_its_label_on_a_named_only_row() {
    let (gn, gc) = names();
    let mut n = named("NB1", (0, 2), Some((0, 2)));
    n.partner_label = Some((2, "GENEC/GENED".to_string()));
    let rows = build_call_rows(&[], vec![], vec![n], "S", &gn, &gc, &HashMap::new());
    assert_eq!(rows[0].gene_b, "GENEC/GENED");
    assert_eq!(
        rows[0].five_three_label(),
        Some(("GENEA::GENEC/GENED".to_string(), "5to3"))
    );
}

#[test]
fn a_bridged_row_keeps_its_gene_index_order_and_reports_the_named_order_beside_it() {
    let (gn, gc) = names();
    let rows = build_call_rows(
        &[],
        vec![bridge("BR1", (0, 2), 2)],
        vec![named("NB1", (0, 2), Some((2, 0)))],
        "S",
        &gn,
        &gc,
        &HashMap::new(),
    );
    let r = &rows[0];
    assert_eq!((r.gene_a.as_str(), r.gene_b.as_str()), ("GENEA", "GENEC"));
    assert_eq!(r.partner_order, "index");
    assert_eq!(r.named_orientation.as_deref(), Some("GENEC::GENEA"));
    assert_eq!(
        r.five_three_label(),
        Some(("GENEC::GENEA".to_string(), "named_breakend"))
    );
}

#[test]
fn a_pair_row_the_pair_path_could_not_orient_adopts_the_named_order() {
    let (gn, gc) = names();
    let rows = build_call_rows(
        &[record((0, 1), "PASS", "index")],
        vec![],
        vec![named("NB1", (0, 1), Some((1, 0)))],
        "S",
        &gn,
        &gc,
        &HashMap::new(),
    );
    let r = &rows[0];
    assert_eq!(r.partner_order, "named_5to3");
    assert_eq!((r.gene_a.as_str(), r.gene_b.as_str()), ("GENEB", "GENEA"));
    assert_eq!((r.chrom_a.as_str(), r.chrom_b.as_str()), ("chr2", "chr1"));
    assert_eq!(
        r.five_three_label(),
        Some(("GENEB::GENEA".to_string(), "named_5to3"))
    );
}

#[test]
fn a_pair_row_oriented_one_way_and_a_named_call_at_another_junction_the_other_is_reciprocal() {
    let (gn, gc) = names();
    let rows = build_call_rows(
        &[record((0, 1), "PASS", "5to3")],
        vec![],
        vec![named("NB1", (0, 1), Some((1, 0)))],
        "S",
        &gn,
        &gc,
        &HashMap::new(),
    );
    let r = &rows[0];
    assert_eq!(r.partner_order, "reciprocal");
    // Gene-index order is kept.
    assert_eq!((r.gene_a.as_str(), r.gene_b.as_str()), ("GENEA", "GENEB"));
    assert_eq!(
        r.five_three_label(),
        Some((
            "GENEA::GENEB with reciprocal GENEB::GENEA".to_string(),
            "reciprocal"
        ))
    );
}

#[test]
fn a_named_call_that_agrees_with_the_pair_order_leaves_the_row_at_five_to_three() {
    let (gn, gc) = names();
    let rows = build_call_rows(
        &[record((0, 1), "PASS", "5to3")],
        vec![],
        vec![named("NB1", (0, 1), Some((0, 1)))],
        "S",
        &gn,
        &gc,
        &HashMap::new(),
    );
    assert_eq!(rows[0].partner_order, "5to3");
    assert_eq!(rows[0].orientation_conflict, Some(false));
}
