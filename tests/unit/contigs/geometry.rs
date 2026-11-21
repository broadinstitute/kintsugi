//! Unit tests for `src/fusions/contig_geometry.rs`: what `Geometry`, `Orientations` and the
//! junction frame report about junction contigs, through the items the `fusions` module exports.

use std::collections::HashMap;

use crate::fusion_assembly::{FusionContig, KmerGene};
use crate::fusion_junctions::Walls;
use crate::fusions::frame::ContigFrame;
use crate::fusions::{Geometry, Orientations};

const PAIR: (u32, u32) = (0, 1);

fn contig_with_junction(pos: Option<usize>) -> FusionContig {
    FusionContig {
        seq: vec![b'A'; 60],
        min_coverage: 2,
        kmer_genes: vec![KmerGene::A; 38],
        junction_pos: pos,
        core_len: None,
        twin_of: None,
        assembly_id: None,
    }
}

#[test]
fn an_empty_geometry_knows_nothing_and_says_so_without_rejecting() {
    let g = Geometry::default();
    assert_eq!(g.n_contigs(), 0);
    assert_eq!(g.contig(PAIR, 0).five_prime, None);
    assert_eq!(g.contig(PAIR, 0).walls(), Walls::default());
    assert_eq!(
        g.wall_na(PAIR, 0),
        None,
        "walls not read is not a missing wall"
    );
    assert!(g.further(PAIR, 0).is_empty());
    assert!(!g.moved_by_extension(PAIR, 0));
    assert_eq!(g.n_moved_by_extension(), 0);
    assert_eq!(g.n_walls_widened(), 0);
}

#[test]
fn a_contig_with_a_missing_wall_is_flagged_and_one_with_both_is_not() {
    let mut base = Geometry::default().contig(PAIR, 0);
    base.wall_a = Some(100);
    let mut both = base;
    both.wall_b = Some(2000);
    let g = Geometry::with_contigs(&[((PAIR, 0), base), ((PAIR, 1), both)]);
    assert_eq!(g.n_contigs(), 2);
    assert_eq!(g.wall_na(PAIR, 0), Some(true), "wall B is missing");
    assert_eq!(g.wall_na(PAIR, 1), Some(false));
    assert_eq!(g.wall_na(PAIR, 2), None);
}

#[test]
fn a_wall_carries_its_side_only_where_the_wall_is_placed() {
    let mut c = Geometry::default().contig(PAIR, 0);
    c.wall_a = Some(150);
    c.fwd_a = Some(true);
    c.wall_b = None;
    c.fwd_b = Some(false);
    assert_eq!(
        c.walls(),
        Walls {
            a: Some(150),
            fwd_a: Some(true),
            b: None,
            fwd_b: None,
        }
    );
}

#[test]
fn a_junction_frame_orders_genes_by_the_junctions_own_five_prime_partner() {
    let o = Orientations::with_junctions(&[((PAIR, 0), true), ((PAIR, 1), false)]);
    // Gene A is the 5' partner: pair-key order.
    let sense = o.frame(PAIR, 0);
    assert_eq!(sense.order("a", "b"), ("a", "b"));
    assert!(sense.oriented());
    assert_eq!(sense.contig_strand(), "+");
    assert_eq!(sense.contig_frame(40), ContigFrame::new(Some(true), 40));
    // Gene B is the 5' partner: the row names it first and the written contig is flipped.
    let anti = o.frame(PAIR, 1);
    assert_eq!(anti.order("a", "b"), ("b", "a"));
    assert!(anti.oriented());
    assert_eq!(
        anti.contig_strand(),
        "+",
        "written 5'->3' whenever a partner is named"
    );
    assert!(anti.contig_frame(40).flipped());
    // A junction with no reading names no partner: the contig's own order, no claim.
    let none = o.frame(PAIR, 7);
    assert_eq!(none.order("a", "b"), ("a", "b"));
    assert!(!none.oriented());
    assert_eq!(none.contig_strand(), ".");
    assert_eq!(none.contig_frame(40), ContigFrame::new(None, 40));
}

#[test]
fn orienting_pairs_starts_from_scratch_each_time() {
    let mut o = Orientations::with_junctions(&[((PAIR, 0), true), (((2, 3), 0), false)]);
    let pass = |a: bool, b: bool| -> HashMap<(u32, u32), Vec<bool>> {
        [(PAIR, vec![a]), ((2, 3), vec![b])].into_iter().collect()
    };
    o.orient_pairs(&pass(true, true));
    assert_eq!((o.pair(PAIR), o.pair((2, 3))), (Some(true), Some(false)));
    assert_eq!(o.n_pairs(), 2);
    // A later run where the first pair's junction no longer passes: it names nothing now.
    o.orient_pairs(&pass(false, true));
    assert_eq!((o.pair(PAIR), o.pair((2, 3))), (None, Some(false)));
    assert_eq!(o.n_pairs(), 1);
    assert_eq!(o.n_reciprocal(), 0);
}

#[test]
fn two_passing_junctions_naming_opposite_partners_make_a_pair_reciprocal() {
    let mut o = Orientations::with_junctions(&[((PAIR, 0), true), ((PAIR, 1), false)]);
    let pass: HashMap<(u32, u32), Vec<bool>> = [(PAIR, vec![true, true])].into_iter().collect();
    o.orient_pairs(&pass);
    assert!(o.is_reciprocal(PAIR));
    assert_eq!(o.pair(PAIR), None, "no single 5' partner");
    assert_eq!((o.n_pairs(), o.n_reciprocal()), (0, 1));
    // The failing junction is not a call: only the first one votes.
    let pass: HashMap<(u32, u32), Vec<bool>> = [(PAIR, vec![true, false])].into_iter().collect();
    o.orient_pairs(&pass);
    assert!(!o.is_reciprocal(PAIR));
    assert_eq!(o.pair(PAIR), Some(true));
}

#[test]
fn extension_carries_the_early_reading_by_the_bases_prepended() {
    let key = (PAIR, 0);
    let mut early_g = Geometry::default().contig(PAIR, 0);
    early_g.junction_interval = Some((100, 110));
    early_g.one_locus = Some(false);
    let early = Geometry::with_contigs(&[(key, early_g)]);
    // After extension the contig has 30 more bases on its left: the junction offset moves from
    // 100 to 130 and every offset with it.
    let early_jp: HashMap<_, _> = [(key, 100usize)].into_iter().collect();
    let assembled: HashMap<_, _> = [(PAIR, vec![contig_with_junction(Some(130))])]
        .into_iter()
        .collect();

    // Read after extension, the same contig gives the same interval at the shifted offsets and
    // the same one-locus reading: extension moved nothing.
    let mut same = early_g;
    same.junction_interval = Some((130, 140));
    let late = Geometry::with_contigs(&[(key, same)]);
    let (out, changed) = Geometry::pre_extension(early, &early_jp, &late, &assembled);
    assert_eq!(out.contig(PAIR, 0).junction_interval, Some((130, 140)));
    assert!(!out.moved_by_extension(PAIR, 0));
    assert_eq!(changed, 0);
}

#[test]
fn extension_that_would_have_moved_the_reading_is_disclosed_not_applied() {
    let key = (PAIR, 0);
    let mut early_g = Geometry::default().contig(PAIR, 0);
    early_g.junction_interval = Some((100, 110));
    early_g.one_locus = Some(false);
    let early = Geometry::with_contigs(&[(key, early_g)]);
    let early_jp: HashMap<_, _> = [(key, 100usize)].into_iter().collect();
    let assembled: HashMap<_, _> = [(PAIR, vec![contig_with_junction(Some(130))])]
        .into_iter()
        .collect();
    // Read after extension, the interval and the one-locus reading both differ.
    let mut moved = early_g;
    moved.junction_interval = Some((131, 141));
    moved.one_locus = Some(true);
    let late = Geometry::with_contigs(&[(key, moved)]);
    let (out, changed) = Geometry::pre_extension(early, &early_jp, &late, &assembled);
    // The reading everything uses is the early one, shifted.
    assert_eq!(out.contig(PAIR, 0).junction_interval, Some((130, 140)));
    assert_eq!(out.contig(PAIR, 0).one_locus, Some(false));
    assert!(out.moved_by_extension(PAIR, 0));
    assert_eq!(out.n_moved_by_extension(), 1);
    assert_eq!(
        changed, 1,
        "one contig's one-locus reading would have changed"
    );
}

#[test]
fn a_contig_without_a_junction_after_extension_is_left_out() {
    let key = (PAIR, 0);
    let mut early_g = Geometry::default().contig(PAIR, 0);
    early_g.junction_interval = Some((100, 110));
    let early = Geometry::with_contigs(&[(key, early_g)]);
    let late = Geometry::with_contigs(&[(key, early_g)]);
    let early_jp: HashMap<_, _> = [(key, 100usize)].into_iter().collect();
    // The assembled contig carries no junction offset; a pair that has no such contig at all
    // is skipped the same way.
    let no_jp: HashMap<_, _> = [(PAIR, vec![contig_with_junction(None)])]
        .into_iter()
        .collect();
    let (out, changed) = Geometry::pre_extension(early, &early_jp, &late, &no_jp);
    assert_eq!(out.n_contigs(), 0);
    assert_eq!(out.n_moved_by_extension(), 0);
    assert_eq!(changed, 0);

    let early = Geometry::with_contigs(&[(key, early_g)]);
    let no_pair: HashMap<(u32, u32), Vec<FusionContig>> = HashMap::new();
    let (out, _) = Geometry::pre_extension(early, &early_jp, &late, &no_pair);
    assert_eq!(out.n_contigs(), 0);
}
