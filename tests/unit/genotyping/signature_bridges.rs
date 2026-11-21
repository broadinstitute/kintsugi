//! Tests of `genotype/signature.rs`: `derive_bridges`, the bridged-fusion derivation.

use super::fixture::*;
use crate::genotype::signature::{derive_bridges, BridgeDerivation};
use std::path::{Path, PathBuf};

type Row = Vec<(&'static str, String)>;

const COLS: &[&str] = &[
    "row_type",
    "id",
    "gene",
    "gene_wall_chrom",
    "gene_wall_pos",
    "foreign_chrom",
    "foreign_boundary",
    "verdict",
    "n_molecules",
    "breakend_ids",
    "straddle_seq",
    "straddle_junction",
    "junction_side",
];

fn cell(row: &Row, col: &str) -> String {
    row.iter()
        .find(|(c, _)| *c == col)
        .map_or("NA".to_string(), |(_, v)| v.clone())
}

fn write_table(path: &Path, cols: &[&str], rows: &[Row]) {
    let mut text = cols.join("\t");
    text.push('\n');
    for r in rows {
        let cells: Vec<String> = cols.iter().map(|c| cell(r, c)).collect();
        text.push_str(&cells.join("\t"));
        text.push('\n');
    }
    std::fs::write(path, text).unwrap();
}

/// A breakend row: its gene, straddle consensus, the junction interval within it and the side
/// the foreign sequence lies on.
fn breakend(id: &str, gene: &str, seq: &str, interval: &str, side: &str) -> Row {
    vec![
        ("row_type", "breakend".into()),
        ("id", id.into()),
        ("gene", gene.into()),
        ("gene_wall_chrom", "chr1".into()),
        ("gene_wall_pos", "100".into()),
        ("foreign_chrom", "chr9".into()),
        ("foreign_boundary", "500".into()),
        ("verdict", "PASS".into()),
        ("straddle_seq", seq.into()),
        ("straddle_junction", interval.into()),
        ("junction_side", side.into()),
    ]
}

fn bridged(id: &str, label: &str, ids: &str, n: u32) -> Row {
    vec![
        ("row_type", "bridged".into()),
        ("id", id.into()),
        ("gene", label.into()),
        ("n_molecules", n.to_string()),
        ("breakend_ids", ids.into()),
    ]
}

fn derive(rows: &[Row]) -> (tempfile::TempDir, BridgeDerivation) {
    let dir = tempfile::tempdir().unwrap();
    let p: PathBuf = dir.path().join("b.tsv");
    write_table(&p, COLS, rows);
    let d = derive_bridges(&[p], &[], None, K).unwrap();
    (dir, d)
}

fn straddles() -> (String, String) {
    let a = String::from_utf8(pseudo(44, 21)).unwrap();
    let b = String::from_utf8(pseudo(44, 22)).unwrap();
    (a, b)
}

#[test]
fn a_bridge_label_that_is_not_two_genes_is_passed_over() {
    let (sa, sb) = straddles();
    let (_d, d) = derive(&[
        breakend("BE1", "PAX3", &sa, "21-22", "right"),
        breakend("BE2", "FOXO1", &sb, "21-22", "left"),
        bridged("BR1", "PAX3", "BE1+BE2", 5),
    ]);
    assert!(d.bridges.is_empty());
    assert!(d.warnings.is_empty(), "{:?}", d.warnings);
}

#[test]
fn breakend_ids_that_do_not_split_on_a_plus_skip_the_bridge_with_a_warning() {
    let (sa, sb) = straddles();
    let (_d, d) = derive(&[
        breakend("BE1", "PAX3", &sa, "21-22", "right"),
        breakend("BE2", "FOXO1", &sb, "21-22", "left"),
        bridged("BR1", "PAX3::FOXO1", "BE1,BE2", 5),
    ]);
    assert!(d.bridges.is_empty());
    assert_eq!(d.warnings.len(), 1, "{:?}", d.warnings);
    assert!(
        d.warnings[0].contains("unparseable breakend_ids `BE1,BE2`"),
        "{}",
        d.warnings[0]
    );
    assert!(d.warnings[0].contains("bridge skipped"));
}

#[test]
fn a_bridge_naming_a_breakend_without_a_row_is_skipped_with_a_warning() {
    let (sa, _sb) = straddles();
    let (_d, d) = derive(&[
        breakend("BE1", "PAX3", &sa, "21-22", "right"),
        bridged("BR1", "PAX3::FOXO1", "BE1+BE9", 5),
    ]);
    assert!(d.bridges.is_empty());
    assert!(
        d.warnings
            .iter()
            .any(|w| w.contains("breakend BE9 has no row") && w.contains("bridge skipped")),
        "{:?}",
        d.warnings
    );
}

#[test]
fn an_arm_whose_junction_no_window_spans_has_no_signature_and_says_why() {
    let (sa, sb) = straddles();
    // A 30-base straddle has windows starting at 0..=7; an interval ending at 39 is out of reach.
    let short = &sb[..30];
    let (_d, d) = derive(&[
        breakend("BE1", "PAX3", &sa, "21-22", "right"),
        breakend("BE2", "FOXO1", short, "38-39", "left"),
        bridged("BR1", "PAX3::FOXO1", "BE1+BE2", 5),
    ]);
    assert_eq!(d.bridges.len(), 1, "the bridge keeps its row");
    let [a, b] = &d.bridges[0].sigs;
    assert_eq!(a.kmers.len(), 22);
    assert!(b.kmers.is_empty());
    let why = b.emptied.as_deref().unwrap();
    assert!(
        why.contains("no k-mer window of its straddle spans its junction interval 38-39"),
        "{why}"
    );
    assert!(
        d.warnings
            .iter()
            .any(|w| w.contains("that arm has no signature, so the bridge is unassessable")),
        "{:?}",
        d.warnings
    );
}

#[test]
fn an_arm_with_no_measured_straddle_junction_has_no_signature() {
    let (sa, sb) = straddles();
    let (_d, d) = derive(&[
        breakend("BE1", "PAX3", &sa, "NA", "right"),
        breakend("BE2", "FOXO1", &sb, "21-22", "left"),
        bridged("BR1", "PAX3::FOXO1", "BE1+BE2", 5),
    ]);
    let [a, b] = &d.bridges[0].sigs;
    assert!(a.kmers.is_empty());
    assert!(
        a.emptied
            .as_deref()
            .unwrap()
            .contains("no measured junction in its straddle (straddle_junction NA)"),
        "{:?}",
        a.emptied
    );
    assert_eq!(b.kmers.len(), 22);
}

#[test]
fn the_junction_side_decides_which_end_the_gene_is_drawn_on() {
    let (sa, sb) = straddles();
    let (_d, d) = derive(&[
        breakend("BE1", "PAX3", &sa, "21-22", "right"),
        breakend("BE2", "FOXO1", &sb, "21-22", "left"),
        bridged("BR1", "PAX3::FOXO1", "BE1+BE2", 5),
    ]);
    let [a, b] = &d.bridges[0].sigs;
    // `right`: the foreign sequence lies right of the gene's wall, so the gene is drawn left.
    let sides = a.runs[0].view.sides.as_ref().unwrap();
    assert_eq!(sides[0].label, "PAX3");
    assert_eq!(sides[0].locus, Some(("chr1".to_string(), 100)));
    assert_eq!(sides[1].label, "bridging segment");
    assert_eq!(sides[1].locus, Some(("chr9".to_string(), 500)));
    // `left`: the other way round.
    let sides = b.runs[0].view.sides.as_ref().unwrap();
    assert_eq!(sides[0].label, "bridging segment");
    assert_eq!(sides[1].label, "FOXO1");
    // A bridge arm's straddle has no junction line drawn.
    assert!(!a.runs[0].junction_known);
}

#[test]
fn an_unknown_junction_side_leaves_the_sides_undrawn() {
    let (sa, sb) = straddles();
    let (_d, d) = derive(&[
        breakend("BE1", "PAX3", &sa, "21-22", "NA"),
        breakend("BE2", "FOXO1", &sb, "21-22", "both"),
        bridged("BR1", "PAX3::FOXO1", "BE1+BE2", 5),
    ]);
    let [a, b] = &d.bridges[0].sigs;
    assert!(a.runs[0].view.sides.is_none());
    assert!(b.runs[0].view.sides.is_none());
    // The interval the windows were cut by is still recorded.
    assert_eq!(a.runs[0].view.interval, Some((21, 22)));
}

#[test]
fn a_zero_breakpoint_is_not_drawn_as_a_locus() {
    let (sa, sb) = straddles();
    let mut be1 = breakend("BE1", "PAX3", &sa, "21-22", "right");
    be1.retain(|(c, _)| *c != "gene_wall_pos");
    be1.push(("gene_wall_pos", "NA".to_string()));
    let (_d, d) = derive(&[
        be1,
        breakend("BE2", "FOXO1", &sb, "21-22", "left"),
        bridged("BR1", "PAX3::FOXO1", "BE1+BE2", 5),
    ]);
    let sides = d.bridges[0].sigs[0].runs[0].view.sides.as_ref().unwrap();
    assert_eq!(sides[0].label, "PAX3");
    assert_eq!(
        sides[0].locus, None,
        "an unparseable wall position reads as 0"
    );
    assert!(sides[1].locus.is_some());
}
