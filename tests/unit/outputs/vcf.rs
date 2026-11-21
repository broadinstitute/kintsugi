//! Unit tests for `src/fusions/vcf.rs` (VCF record construction).

use crate::fusions::anatomy::{Anatomy, JunctionWalls, Segment};
use crate::fusions::vcf::{
    anatomy_info, boundary_chains, is_bgzf_path, junction_boundaries, pair_alts, single_alt,
    vcf_scope, End, Retained, VcfScope,
};
use std::path::Path;

fn end(chrom: &str, pos: i64, retained: Retained) -> End {
    End {
        chrom: chrom.into(),
        pos,
        retained,
        gene: None,
    }
}

fn seg(chrom: &str, q: (usize, usize), r: (i64, i64), gene: &str, idx: u32) -> Segment {
    Segment {
        q_start: q.0,
        q_end: q.1,
        chrom: chrom.into(),
        r_start: r.0,
        r_end: r.1,
        forward: true,
        gene: gene.into(),
        gene_idx: idx,
        dist_to_tx: 0,
        strand: '+',
        host: None,
        indels: Vec::new(),
        copies: 1,
    }
}

fn anatomy(segments: Vec<Segment>) -> Anatomy {
    Anatomy {
        segments,
        unplaced: vec![],
        complexity: vec![],
        linking: None,
        linking_reach: None,
        walled: vec![],
        join_ci: Vec::new(),
        k: 23,
    }
}

// ─── ALT forms ────────────────────────────────────────────────────────────────────────────

#[test]
fn a_single_breakend_alt_puts_the_dot_on_the_side_the_record_does_not_place() {
    // VCF 4.2 section 5.4.9: `t.` when the retained piece lies left of POS, `.t` when right.
    assert_eq!(single_alt(&end("chr1", 100, Retained::Left), 'G'), "G.");
    assert_eq!(single_alt(&end("chr1", 100, Retained::Right), 'G'), ".G");
}

#[test]
fn inserted_bases_are_upper_cased_and_reverse_complemented_where_the_record_reads_down_its_strand()
{
    // ends.0 keeps its left: the bases are read as given on its record; ends.1 keeps its right:
    // arriving at it they run up its strand too. A left-left pair reverses them on the second.
    let ends = (
        end("chr1", 100, Retained::Left),
        end("chr2", 500, Retained::Left),
    );
    let [first, second] = pair_alts(&ends, b"aacg", ('C', 'T'));
    assert_eq!(first, "CAACG]chr2:500]");
    // ends.1 keeps its left, so the bases are reverse-complemented on its strand: CGTT.
    assert_eq!(second, "TCGTT]chr1:100]");
}

// ─── scope and file names ─────────────────────────────────────────────────────────────────

#[test]
fn the_vcf_holds_judged_candidates_unless_pass_only_is_given() {
    assert_eq!(vcf_scope(false), VcfScope::Judged);
    assert_eq!(vcf_scope(true), VcfScope::Calls);
}

#[test]
fn a_gz_extension_of_either_case_names_a_bgzipped_vcf() {
    assert!(is_bgzf_path(Path::new("calls.vcf.gz")));
    assert!(is_bgzf_path(Path::new("CALLS.VCF.GZ")));
    assert!(!is_bgzf_path(Path::new("calls.vcf")));
    assert!(!is_bgzf_path(Path::new("calls.vcf.gz.tmp")));
    assert!(!is_bgzf_path(Path::new("gz")));
}

// ─── anatomy INFO ─────────────────────────────────────────────────────────────────────────

#[test]
fn a_simple_anatomy_gives_its_verdict_and_no_reasons() {
    let a = anatomy(vec![
        seg("chr1", (0, 100), (1000, 1100), "G1", 0),
        seg("chr2", (100, 200), (5000, 5100), "G2", 1),
    ]);
    assert_eq!(anatomy_info(&a), vec![("KS_ANATOMY", "simple".to_string())]);
}

#[test]
fn a_complex_anatomy_lists_its_reasons_in_their_own_order_after_the_verdict() {
    let mut a = anatomy(vec![
        seg("chr1", (0, 100), (1000, 1100), "G1", 0),
        seg("chr2", (100, 200), (5000, 5100), "G2", 1),
    ]);
    a.complexity = vec!["zeta".into(), "alpha".into()];
    assert_eq!(
        anatomy_info(&a),
        vec![
            ("KS_ANATOMY", "complex".to_string()),
            ("KS_ANATOMY_REASONS", "zeta,alpha".to_string())
        ]
    );
}

#[test]
fn an_anatomy_below_two_segments_is_undecomposed() {
    let a = anatomy(vec![seg("chr1", (0, 100), (1000, 1100), "G1", 0)]);
    assert_eq!(
        anatomy_info(&a),
        vec![("KS_ANATOMY", "undecomposed".to_string())]
    );
}

#[test]
fn every_boundary_of_a_chained_contig_carries_the_one_chain_of_the_molecule() {
    let a = anatomy(vec![
        seg("chr1", (0, 100), (1000, 1100), "G1", 0),
        seg("chr2", (100, 200), (5000, 5100), "G2", 1),
        seg("chr3", (200, 300), (9000, 9100), "G3", 2),
    ]);
    let chains = boundary_chains(&a);
    assert_eq!(chains.len(), 2);
    assert_eq!(chains[0], chains[1]);
    assert_eq!(chains[0].as_deref(), Some("G1::G2::G3"));
}

#[test]
fn a_contig_with_no_boundary_has_no_chains() {
    let a = anatomy(vec![seg("chr1", (0, 100), (1000, 1100), "G1", 0)]);
    assert!(boundary_chains(&a).is_empty());
    assert!(boundary_chains(&anatomy(vec![])).is_empty());
}

// ─── boundaries placed from an anatomy ────────────────────────────────────────────────────

fn gap_anatomy() -> Anatomy {
    // Gene G1 spells contig 0..90 and G2 spells 100..200: ten bases between neither claims.
    anatomy(vec![
        seg("chr1", (0, 90), (1000, 1090), "G1", 0),
        seg("chr2", (100, 200), (5000, 5100), "G2", 1),
    ])
}

#[test]
fn bases_between_two_segments_are_inserted_bases_and_n_when_the_contig_is_not_given() {
    let a = gap_anatomy();
    let b = &junction_boundaries(&a, None, None)[0];
    assert_eq!(b.inserted, b"NNNNNNNNNN".to_vec());
    let contig: Vec<u8> = (0..200).map(|i| b"ACGT"[i % 4]).collect();
    let b = &junction_boundaries(&a, Some(&contig), None)[0];
    assert_eq!(b.inserted, contig[90..100].to_vec());
    // Without a wall walk the positions stay exact.
    assert_eq!((b.ends.0.pos, b.ends.1.pos), (1090, 5001));
    assert!(b.info[0].is_empty() && b.info[1].is_empty());
}

#[test]
fn a_wall_walked_boundary_spreads_the_gap_into_cipos_and_the_indel_readings_widen_it() {
    // The anatomy's own walk placed this boundary (`walled`), leaving a 10-base stretch neither
    // gene spells: the end keeping its left may extend 10 bases right (0,10), the end keeping its
    // right 10 bases left (-10,0). The readings (offsets from each wall) only widen those.
    let mut a = gap_anatomy();
    a.walled = vec![true];
    a.join_ci = vec![[(-2, 0), (0, 4)]];
    let b = &junction_boundaries(&a, None, None)[0];
    assert_eq!(b.info[0], vec![("CIPOS", "-2,10".to_string())]);
    assert_eq!(b.info[1], vec![("CIPOS", "-10,4".to_string())]);
    assert!(b.readings_cipos);
}

#[test]
fn readings_inside_the_interval_the_gap_already_gives_do_not_widen_it() {
    let mut a = gap_anatomy();
    a.walled = vec![true];
    a.join_ci = vec![[(0, 3), (-3, 0)]];
    let b = &junction_boundaries(&a, None, None)[0];
    assert_eq!(b.info[0], vec![("CIPOS", "0,10".to_string())]);
    assert_eq!(b.info[1], vec![("CIPOS", "-10,0".to_string())]);
    assert!(!b.readings_cipos);
}

#[test]
fn indel_readings_at_an_exact_junction_give_cipos_where_there_was_none() {
    let a = anatomy(vec![
        seg("chr1", (0, 100), (1000, 1100), "G1", 0),
        seg("chr2", (100, 200), (5000, 5100), "G2", 1),
    ]);
    let w = JunctionWalls {
        gene_a: 0,
        a: 1100,
        fwd_a: true,
        gene_b: 1,
        b: 5001,
        fwd_b: true,
        a_end: 100,
        b_start: 100,
        ci: [(-3, 0), (0, 5)],
    };
    let b = &junction_boundaries(&a, None, Some(&w))[0];
    assert_eq!((b.ends.0.pos, b.ends.1.pos), (1100, 5001));
    assert_eq!(b.info[0], vec![("CIPOS", "-3,0".to_string())]);
    assert_eq!(b.info[1], vec![("CIPOS", "0,5".to_string())]);
    assert!(b.readings_cipos);
    assert!(b.inserted.is_empty());
}

#[test]
fn a_segment_with_several_equal_copies_flags_its_own_record_only() {
    let mut a = gap_anatomy();
    a.segments[0].copies = 3;
    let b = &junction_boundaries(&a, None, None)[0];
    assert!(b.info[0]
        .iter()
        .any(|(k, _)| *k == "KS_PLACEMENT_AMBIGUOUS"));
    assert!(b.info[1]
        .iter()
        .all(|(k, _)| *k != "KS_PLACEMENT_AMBIGUOUS"));
}

#[test]
fn a_reverse_segment_reads_its_homology_as_the_reverse_complement_on_its_record() {
    // Two overlapping segments (contig 100..102 claimed by both). G1 forward keeps its left;
    // G2 is reverse, so its record spells the shared bases as the reverse complement.
    let contig: Vec<u8> = (0..200).map(|i| b"ACGT"[i % 4]).collect();
    let mut a = anatomy(vec![
        seg("chr1", (0, 102), (1000, 1102), "G1", 0),
        seg("chr2", (100, 200), (5000, 5100), "G2", 1),
    ]);
    a.segments[1].forward = false;
    let b = &junction_boundaries(&a, Some(&contig), None)[0];
    // contig[100..102] = "AC": forward on G1's record, reverse complement "GT" on G2's.
    let homseq = |i: usize| {
        b.info[i]
            .iter()
            .find(|(k, _)| *k == "HOMSEQ")
            .map(|(_, v)| v.clone())
    };
    assert_eq!(homseq(0).as_deref(), Some("AC"));
    assert_eq!(homseq(1).as_deref(), Some("GT"));
    let homlen = |i: usize| {
        b.info[i]
            .iter()
            .find(|(k, _)| *k == "HOMLEN")
            .map(|(_, v)| v.clone())
    };
    assert_eq!(homlen(0).as_deref(), Some("2"));
    assert_eq!(homlen(1).as_deref(), Some("2"));
}
