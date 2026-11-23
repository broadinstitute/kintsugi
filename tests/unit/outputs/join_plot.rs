//! Unit tests for `src/fusions/join_plot.rs` (the report's join plot data).

use crate::fusions::join_plot::{join_plot, split_wide, GeneAt, JoinPlot, JoinSide};
use crate::fusions::Geometry;

const A: GeneAt = GeneAt {
    name: "GENEA",
    chrom: "chr1",
    strand: '+',
};
const B: GeneAt = GeneAt {
    name: "GENEB",
    chrom: "chr2",
    strand: '+',
};

/// A contig geometry with both walls set; the type itself is not nameable from here, so it comes
/// from the default geometry's lookup of a contig nothing was recorded for.
macro_rules! geometry {
    ($wa:expr, $fa:expr, $wb:expr, $fb:expr) => {{
        let mut g = Geometry::default().contig((0, 1), 0);
        g.wall_a = Some($wa);
        g.fwd_a = Some($fa);
        g.wall_b = Some($wb);
        g.fwd_b = Some($fb);
        g.one_locus = Some(false);
        g.five_prime = Some(true);
        g
    }};
}

fn side(seq: &str, far: &str) -> JoinSide {
    JoinSide {
        gene: "G".into(),
        chrom: "chr1".into(),
        strand: '+',
        wall: 100,
        dir: 1,
        seq: seq.into(),
        far: far.into(),
    }
}

fn two_sided(left: JoinSide, right: JoinSide) -> JoinPlot {
    JoinPlot {
        why: None,
        left: Some(left),
        right: Some(right),
        flip: false,
        reciprocal: false,
        order: "pair",
        sense: true,
    }
}

#[test]
fn a_side_no_wider_than_the_cut_is_left_whole_while_the_other_is_split() {
    // Only the right window is wider than 4 bases: the left keeps all of its bases and no far.
    let p = two_sided(side("ACGT", ""), side("TTGGCCAA", ""));
    let q = split_wide(p, 4);
    let (l, r) = (q.left.unwrap(), q.right.unwrap());
    assert_eq!((l.seq.as_str(), l.far.as_str()), ("ACGT", ""));
    assert_eq!((r.seq.as_str(), r.far.as_str()), ("TTGG", "CCAA"));
}

#[test]
fn a_left_window_wider_than_the_cut_keeps_its_junction_side_bases() {
    // The left window reads away from the junction toward its start, so the bases kept are the
    // LAST `half` ones and the far bases are the first.
    let p = two_sided(side("AACCGGTT", ""), side("ACGT", ""));
    let q = split_wide(p, 3);
    let (l, r) = (q.left.unwrap(), q.right.unwrap());
    assert_eq!((l.seq.as_str(), l.far.as_str()), ("GTT", "AACCG"));
    assert_eq!((r.seq.as_str(), r.far.as_str()), ("ACG", "T"));
}

#[test]
fn a_plot_with_no_windows_is_unchanged_by_the_split() {
    let p = JoinPlot::none("no reference");
    assert_eq!(split_wide(p.clone(), 10), p);
}

#[test]
fn the_reason_plot_has_no_windows_and_the_index_order() {
    let p = JoinPlot::none("because");
    assert_eq!(p.why.as_deref(), Some("because"));
    assert!(p.left.is_none() && p.right.is_none());
    assert_eq!(p.order, "index");
    assert!(!p.flip && !p.reciprocal && !p.sense);
}

#[test]
fn an_unreadable_second_gene_window_names_that_gene_and_its_wall() {
    let g = geometry!(100, true, 500, true);
    let mut f = |chrom: &str, _lo: i64, _hi: i64| (chrom == "chr1").then(|| vec![b'A'; 20]);
    let p = join_plot(&A, &B, &g, Some(true), Some(&mut f), 20);
    let why = p.why.expect("no plot");
    assert!(why.contains("GENEB") && why.contains("chr2:500"), "{why}");
    assert!(p.left.is_none() && p.right.is_none());
}

#[test]
fn an_unreadable_first_gene_window_names_that_gene_and_its_wall() {
    let g = geometry!(100, true, 500, true);
    let mut f = |chrom: &str, _lo: i64, _hi: i64| (chrom == "chr2").then(|| vec![b'A'; 20]);
    let p = join_plot(&A, &B, &g, Some(true), Some(&mut f), 20);
    let why = p.why.expect("no plot");
    assert!(why.contains("GENEA") && why.contains("chr1:100"), "{why}");
}

#[test]
fn a_reference_that_returns_no_bases_draws_nothing() {
    let g = geometry!(100, true, 500, true);
    let mut f = |_: &str, _: i64, _: i64| Some(Vec::new());
    let p = join_plot(&A, &B, &g, Some(true), Some(&mut f), 20);
    assert!(p.why.unwrap().contains("could not be read"));
}

#[test]
fn a_gene_window_cut_short_before_its_wall_by_a_chromosome_end_draws_nothing() {
    // Gene A forward must END at its wall (1-based 100). A reference that stops at 90 cannot
    // supply that window, and shifting it would put the wrong bases at the junction.
    let g = geometry!(100, true, 500, true);
    let mut f = |_: &str, lo: i64, hi: i64| {
        let hi = hi.min(90);
        (lo <= hi).then(|| vec![b'C'; (hi - lo + 1) as usize])
    };
    let p = join_plot(&A, &B, &g, Some(true), Some(&mut f), 20);
    let why = p.why.expect("no plot");
    assert!(why.contains("GENEA"), "{why}");
}

#[test]
fn reference_bases_are_upper_cased_and_a_no_call_stays_n_when_the_gene_is_read_reversed() {
    // Gene A is read as the reverse complement (fwd_a = false), so its window is the reference
    // from its wall upward, reverse-complemented: "acNT" -> "ACNT" -> reverse "TNCA" ->
    // complement "ANGT". Gene B is read forward.
    let g = geometry!(100, false, 500, true);
    let mut f = |chrom: &str, lo: i64, hi: i64| {
        if chrom == "chr1" {
            assert_eq!(
                (lo, hi),
                (100, 103),
                "gene A reads the wall and the 3 bases above it"
            );
            Some(b"acNT".to_vec())
        } else {
            assert_eq!((lo, hi), (500, 503));
            Some(b"ttga".to_vec())
        }
    };
    let p = join_plot(&A, &B, &g, Some(true), Some(&mut f), 4);
    let (l, r) = (p.left.unwrap(), p.right.unwrap());
    assert_eq!(l.seq, "ANGT");
    assert_eq!(l.dir, -1);
    assert_eq!(r.seq, "TTGA");
    assert_eq!(r.dir, 1);
}

#[test]
fn no_reference_is_a_reason_that_names_the_option() {
    let g = geometry!(100, true, 500, true);
    let p = join_plot(&A, &B, &g, Some(true), None, 20);
    assert!(p.why.unwrap().contains("--reference"));
}
