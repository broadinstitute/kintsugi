//! Unit tests for `src/fusions/path_plot.rs` (the report's genome-path plots).

use crate::fusions::anatomy::{Anatomy, Segment};
use crate::fusions::path_plot::{
    assembly_name, band_at, bridged_path, centromere, edge_flank, inner_queries, load_cytobands,
    mark_caller_junction, mark_junction_calls, named_path, needed_chroms, needs, pair_path,
    BridgeArm, EdgeCall, GeneSpan, Mane, ManeStatus, NamedTail, PathPiece, PathPlot,
};
use std::collections::HashSet;
use std::io::Write;

/// Deterministic pseudo-random bases.
fn bases(seed: u64, n: usize) -> Vec<u8> {
    let mut x = seed | 1;
    (0..n)
        .map(|_| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            b"ACGT"[(x & 3) as usize]
        })
        .collect()
}

fn seg(
    q: (usize, usize),
    chrom: &str,
    r: (i64, i64),
    fwd: bool,
    gene: (&str, u32),
    strand: char,
) -> Segment {
    Segment {
        q_start: q.0,
        q_end: q.1,
        chrom: chrom.into(),
        r_start: r.0,
        r_end: r.1,
        forward: fwd,
        gene: gene.0.into(),
        gene_idx: gene.1,
        dist_to_tx: 0,
        strand,
        host: None,
        indels: Vec::new(),
        copies: 1,
    }
}

const A: (&str, u32) = ("GENEA", 0);
const B: (&str, u32) = ("GENEB", 1);

fn anatomy(segments: Vec<Segment>) -> Anatomy {
    Anatomy {
        segments,
        unplaced: Vec::new(),
        complexity: Vec::new(),
        linking: None,
        linking_reach: None,
        walled: vec![],
        join_ci: Vec::new(),
        k: 23,
    }
}

fn span(name: &str, chrom: &str, start: i64, end: i64) -> GeneSpan {
    GeneSpan {
        name: name.into(),
        chrom: chrom.into(),
        start,
        end,
    }
}

/// Two forward pieces of a 120-base contig meeting at contig offset 60.
fn two_piece_path(flip: bool) -> PathPlot {
    let contig = bases(5, 120);
    let a = anatomy(vec![
        seg((0, 60), "chr1", (1000, 1060), true, A, '+'),
        seg((60, 120), "chr2", (2000, 2060), true, B, '+'),
    ]);
    pair_path(&a, &contig, 0, Some(flip), "call", None)
}

// ─── piece geometry ───────────────────────────────────────────────────────────────────────

fn piece(from: i64, to: i64) -> PathPiece {
    PathPiece {
        chrom: Some("chr1".into()),
        from,
        to,
        len: (to - from).abs() + 1,
        ..Default::default()
    }
}

#[test]
fn a_short_piece_is_padded_by_the_minimum_context_on_both_sides() {
    // 101 bases: a fifth is 20, below the 300 minimum.
    assert_eq!(piece(1_000, 1_100).context(), (700, 1_400));
}

#[test]
fn a_long_piece_is_padded_by_a_fifth_of_its_length() {
    // 5,000 bases: a fifth is 1,000.
    assert_eq!(piece(10_000, 14_999).context(), (9_000, 15_999));
}

#[test]
fn a_piece_read_toward_lower_coordinates_has_the_same_context_as_the_forward_one() {
    assert_eq!(piece(1_100, 1_000).context(), piece(1_000, 1_100).context());
}

#[test]
fn the_context_window_never_starts_before_base_one() {
    assert_eq!(piece(50, 120).context(), (1, 420));
}

#[test]
fn the_edge_flank_is_k_minus_three_and_at_least_one_base() {
    assert_eq!(edge_flank(23), 20);
    assert_eq!(edge_flank(4), 1);
    assert_eq!(edge_flank(3), 1);
    assert_eq!(edge_flank(0), 1);
}

// ─── what an annotation pass must keep ────────────────────────────────────────────────────

#[test]
fn needs_lists_gene_pieces_by_name_and_other_placed_pieces_by_context_window() {
    let gene = PathPiece {
        gene: Some("GENEA".into()),
        ..piece(1_000, 1_100)
    };
    let foreign = PathPiece {
        chrom: Some("chr3".into()),
        ..piece(5_000, 5_100)
    };
    let unplaced = PathPiece {
        label: "unplaced".into(),
        side: 'u',
        ..Default::default()
    };
    let mut p = PathPlot::none("pair", "");
    p.why = None;
    p.pieces = vec![gene, foreign, unplaced];
    let (genes, windows) = needs(&[&p]);
    assert_eq!(
        genes,
        HashSet::from([("GENEA".to_string(), "chr1".to_string())])
    );
    assert_eq!(windows.len(), 1);
    assert_eq!(windows["chr3"], vec![(4_700, 5_400)]);
    let chroms = needed_chroms(&[&p]);
    assert_eq!(
        chroms,
        HashSet::from(["chr1".to_string(), "chr3".to_string()]),
        "an unplaced piece draws no chromosome"
    );
}

#[test]
fn no_plots_need_nothing() {
    let (genes, windows) = needs(&[]);
    assert!(genes.is_empty() && windows.is_empty());
    assert!(needed_chroms(&[]).is_empty());
}

// ─── cytobands and assembly ───────────────────────────────────────────────────────────────

fn band(s: i64, e: i64, name: &str, stain: &str) -> (i64, i64, String, String) {
    (s, e, name.into(), stain.into())
}

#[test]
fn the_centromere_is_the_end_of_the_p_arm_acen_band() {
    let bands = vec![
        band(0, 1_000, "p36.33", "gneg"),
        band(1_000, 2_000, "p11.1", "acen"),
        band(2_000, 3_000, "q11", "acen"),
        band(3_000, 4_000, "q12", "gneg"),
    ];
    assert_eq!(centromere(&bands), Some(2_000));
}

#[test]
fn without_a_p_arm_acen_band_the_centromere_is_the_middle_of_the_acen_bands() {
    let bands = vec![
        band(0, 1_000, "q10", "gneg"),
        band(1_000, 2_000, "q11", "acen"),
        band(2_000, 3_000, "q12", "acen"),
    ];
    assert_eq!(centromere(&bands), Some(2_000));
    let odd = vec![band(1_000, 2_001, "q11", "acen")];
    assert_eq!(
        centromere(&odd),
        Some(1_500),
        "integer midpoint of 1000 and 2001"
    );
}

#[test]
fn no_acen_band_means_no_centromere() {
    assert_eq!(centromere(&[]), None);
    assert_eq!(centromere(&[band(0, 10, "p1", "gneg")]), None);
}

#[test]
fn a_position_is_in_the_band_that_starts_below_it_and_ends_at_or_above_it() {
    let bands = vec![band(0, 100, "p1", "gneg"), band(100, 200, "q1", "gpos")];
    assert_eq!(band_at(&bands, 1), "p1");
    assert_eq!(band_at(&bands, 100), "p1", "a band's end is inside it");
    assert_eq!(band_at(&bands, 101), "q1");
    assert_eq!(band_at(&bands, 200), "q1");
    assert_eq!(band_at(&bands, 0), "", "base 0 does not exist");
    assert_eq!(band_at(&bands, 201), "");
}

#[test]
fn the_assembly_is_named_from_chromosome_one_with_or_without_chr() {
    let c = |n: &str, l: usize| vec![("chr2".to_string(), 1), (n.to_string(), l)];
    assert_eq!(assembly_name(&c("chr1", 248_956_422)), Some("GRCh38"));
    assert_eq!(assembly_name(&c("1", 248_956_422)), Some("GRCh38"));
    assert_eq!(assembly_name(&c("1", 249_250_621)), Some("GRCh37"));
    assert_eq!(assembly_name(&c("chr1", 1_000)), None);
    assert_eq!(assembly_name(&[("chr2".to_string(), 242_193_529)]), None);
}

#[test]
fn bands_are_read_from_a_gzipped_file_skipping_comments_short_and_non_numeric_rows() {
    let dir = tempfile::tempdir().unwrap();
    let p = dir.path().join("cytoBand.txt.gz");
    let text = "#chrom\tstart\tend\tname\tstain\n\
                chr1\t2300000\t5300000\tp36.32\tgpos25\n\
                \n\
                chr1\t0\t2300000\tp36.33\tgneg\n\
                chr1\tx\t5\tbad\tgneg\n\
                chr1\t1\t2\n";
    let mut enc = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    enc.write_all(text.as_bytes()).unwrap();
    std::fs::write(&p, enc.finish().unwrap()).unwrap();
    let want: HashSet<String> = ["chr1".to_string()].into();
    let b = load_cytobands(&p, &want).unwrap();
    let rows = &b["chr1"];
    assert_eq!(rows.len(), 2);
    assert_eq!(rows[0].2, "p36.33", "rows are sorted by start");
    assert_eq!(rows[1].2, "p36.32");
}

#[test]
fn a_missing_band_file_is_an_error_naming_it() {
    let dir = tempfile::tempdir().unwrap();
    let e = load_cytobands(&dir.path().join("none.txt"), &HashSet::new()).unwrap_err();
    assert!(
        format!("{e:#}").contains("cannot open cytoband file"),
        "{e:#}"
    );
}

// ─── MANE summary ─────────────────────────────────────────────────────────────────────────

const MANE_HEADER: &str = "#NCBI_GeneID\tEnsembl_Gene\tHGNC_ID\tsymbol\tname\tRefSeq_nuc\tRefSeq_prot\tEnsembl_nuc\tEnsembl_prot\tMANE_status\tGRCh38_chr\n";

fn mane_row(symbol: &str, acc: &str, status: &str) -> String {
    format!("1\tE\tH\t{symbol}\tn\t{acc}\tNP_1\tENST1\tENSP1\t{status}\tchr1\n")
}

#[test]
fn a_mane_summary_is_read_by_header_name_with_versionless_keys_and_the_release_from_the_file_name()
{
    let dir = tempfile::tempdir().unwrap();
    let p = dir.path().join("MANE.GRCh38.v1.5.summary.txt");
    let body = format!(
        "{MANE_HEADER}{}{}{}{}",
        mane_row("GENEA", "NM_000001.3", "MANE Select"),
        mane_row("GENEB", "NM_000002.1", "MANE Plus Clinical"),
        mane_row("GENEC", "NM_000003.2", "Other status"),
        mane_row("GENED", "", "MANE Select"),
    );
    std::fs::write(&p, body).unwrap();
    let m = Mane::load(&p).unwrap();
    assert_eq!(m.release.as_deref(), Some("v1.5"));
    assert_eq!(
        m.by_acc.len(),
        2,
        "other statuses and empty accessions are skipped"
    );
    let (acc, st, sym) = &m.by_acc["NM_000001"];
    assert_eq!(
        (acc.as_str(), *st, sym.as_str()),
        ("NM_000001.3", ManeStatus::Select, "GENEA")
    );
    assert_eq!(m.by_acc["NM_000002"].1, ManeStatus::PlusClinical);
}

#[test]
fn a_gzipped_mane_summary_reads_the_same_and_a_name_without_a_version_has_no_release() {
    let dir = tempfile::tempdir().unwrap();
    let p = dir.path().join("summary.txt.gz");
    let body = format!(
        "{MANE_HEADER}{}",
        mane_row("GENEA", "NM_000001.3", "MANE Select")
    );
    let mut enc = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    enc.write_all(body.as_bytes()).unwrap();
    std::fs::write(&p, enc.finish().unwrap()).unwrap();
    let m = Mane::load(&p).unwrap();
    assert_eq!(m.by_acc.len(), 1);
    assert_eq!(m.release, None);
}

#[test]
fn a_mane_summary_missing_a_required_column_is_refused_naming_it() {
    let dir = tempfile::tempdir().unwrap();
    for (missing, header) in [
        ("RefSeq_nuc", "symbol\tMANE_status\n"),
        ("MANE_status", "symbol\tRefSeq_nuc\n"),
        ("symbol", "RefSeq_nuc\tMANE_status\n"),
    ] {
        let p = dir.path().join(format!("no_{missing}.txt"));
        std::fs::write(&p, header).unwrap();
        let e = Mane::load(&p).unwrap_err();
        assert!(format!("{e:#}").contains(missing), "{missing}: {e:#}");
    }
    let e = Mane::load(&dir.path().join("absent.txt")).unwrap_err();
    assert!(
        format!("{e:#}").contains("cannot open MANE summary"),
        "{e:#}"
    );
}

// ─── bridged and named paths ──────────────────────────────────────────────────────────────

fn arm(gene: GeneSpan, wall: i64, boundary: i64, extends_right: bool) -> BridgeArm {
    BridgeArm {
        gene,
        wall,
        junction_right: false,
        foreign_chrom: "chr3".into(),
        boundary,
        foreign_extends_right: extends_right,
        foreign_len: 40,
    }
}

#[test]
fn bridged_arms_whose_boundaries_are_adjacent_are_drawn_as_abutting() {
    // x's foreign sequence leaves boundary 1000 upward and y's leaves 999 downward: no base
    // lies between them.
    let x = arm(span("GENEA", "chr1", 1001, 2500), 1500, 1000, true);
    let y = arm(span("GENEB", "chr2", 1001, 2800), 2001, 999, false);
    let p = bridged_path([&x, &y], "5to3", None);
    assert_eq!(p.pieces[1].label, "chr3: arms abut");
    assert_eq!(p.pieces[1].len, 0);
    assert_eq!(
        (p.kind, p.order, p.source),
        ("bridged", "5to3", "breakends")
    );
}

#[test]
fn a_bridged_segment_runs_from_the_first_arms_boundary_the_way_its_foreign_side_leaves_it() {
    // Extending right: from 1000 up to 1400 is 401 bases.
    let x = arm(span("GENEA", "chr1", 1001, 2500), 1500, 1000, true);
    let y = arm(span("GENEB", "chr2", 1001, 2800), 2001, 1400, false);
    let s = bridged_path([&x, &y], "index", None).pieces.remove(1);
    assert_eq!(
        (s.label.as_str(), s.from, s.to, s.len),
        ("chr3 segment", 1000, 1400, 401)
    );
    assert_eq!(s.observed, Some((40, 40)));
    // Extending left: x at 1400 leaves downward and y at 1000 closes it: also 401 bases.
    let x = arm(span("GENEA", "chr1", 1001, 2500), 1500, 1400, false);
    let y = arm(span("GENEB", "chr2", 1001, 2800), 2001, 1000, true);
    let s = bridged_path([&x, &y], "index", None).pieces.remove(1);
    assert_eq!((s.from, s.to, s.len), (1400, 1000, 401));
}

fn tail(pos: i64, strand: char, len: usize) -> NamedTail {
    NamedTail {
        partner: span("GENEP", "chr5", 100, 90_000),
        pos,
        strand,
        len,
    }
}

#[test]
fn a_named_tail_that_comes_first_on_the_minus_strand_is_read_up_to_its_first_base() {
    // The tail's first base (5000) sits at the junction; on the minus strand the tail runs
    // down to 4951, and read before the gene it is read from 4951 up to 5000.
    let gene = span("GENEA", "chr1", 1001, 3000);
    let p = named_path(
        &gene,
        2000,
        Some((1990, 2000)),
        true,
        &tail(5000, '-', 50),
        false,
        "index",
        None,
    );
    assert_eq!(p.kind, "named");
    assert_eq!(p.pieces[0].label, "GENEP");
    assert_eq!(
        (p.pieces[0].from, p.pieces[0].to, p.pieces[0].len),
        (4951, 5000, 50)
    );
    assert_eq!(p.pieces[1].label, "GENEA");
    assert_eq!(p.pieces[1].wall_iv, Some((1990, 2000)));
    assert_eq!(p.junctions.len(), 1);
    assert_eq!((p.junctions[0].a, p.junctions[0].b), (0, 1));
}

#[test]
fn a_named_tail_of_length_zero_is_still_one_base() {
    let gene = span("GENEA", "chr1", 1001, 3000);
    let p = named_path(
        &gene,
        2000,
        None,
        false,
        &tail(5000, '+', 0),
        true,
        "5to3",
        None,
    );
    assert_eq!((p.pieces[1].from, p.pieces[1].to), (5000, 5000));
    assert_eq!(p.pieces[1].len, 0, "the length shown is the one named");
    assert_eq!(p.order, "5to3");
}

// ─── marking the caller's junction calls ──────────────────────────────────────────────────

#[test]
fn the_callers_molecule_count_goes_to_the_edge_nearest_the_junction_within_the_flank() {
    let mut p = two_piece_path(false);
    mark_caller_junction(&mut p, 62, 5, 23);
    assert_eq!(p.junctions[0].caller_molecules, Some(5));
}

#[test]
fn a_junction_offset_beyond_the_flank_or_the_contig_marks_no_edge() {
    let mut p = two_piece_path(false);
    mark_caller_junction(&mut p, 81, 5, 23); // 21 bases from the edge at 60, flank 20
    mark_caller_junction(&mut p, 121, 5, 23); // past the end of the 120-base contig
    assert_eq!(p.junctions[0].caller_molecules, None);
    mark_caller_junction(&mut p, 80, 5, 23); // exactly the flank
    assert_eq!(p.junctions[0].caller_molecules, Some(5));
}

#[test]
fn on_a_flipped_path_the_stored_offset_is_turned_before_it_is_compared() {
    let mut p = two_piece_path(true);
    assert!(p.flip);
    mark_caller_junction(&mut p, 39, 4, 23); // turned: 120 - 39 = 81, 21 from 60
    assert_eq!(p.junctions[0].caller_molecules, None);
    mark_caller_junction(&mut p, 58, 4, 23); // turned: 62
    assert_eq!(p.junctions[0].caller_molecules, Some(4));
}

#[test]
fn only_pair_paths_with_a_drawing_take_the_callers_marks() {
    let x = arm(span("GENEA", "chr1", 1001, 2500), 1500, 1000, true);
    let y = arm(span("GENEB", "chr2", 1001, 2800), 2001, 1400, false);
    let mut bridged = bridged_path([&x, &y], "index", None);
    mark_caller_junction(&mut bridged, 0, 3, 23);
    assert!(bridged
        .junctions
        .iter()
        .all(|j| j.caller_molecules.is_none()));
    let mut none = PathPlot::none("pair", "no anatomy");
    mark_caller_junction(&mut none, 0, 3, 23);
    assert!(none.junctions.is_empty());
}

#[test]
fn junction_calls_are_placed_on_their_edges_and_the_own_call_is_kept_on_the_path() {
    let mut p = two_piece_path(false);
    let own = EdgeCall {
        junction: 0,
        n_spanning: 3,
        own: true,
    };
    let other = EdgeCall {
        junction: 1,
        n_spanning: 9,
        own: false,
    };
    // `other` lies 40 bases from the only edge: past the flank, so it lands nowhere.
    mark_junction_calls(&mut p, &[(60, own), (100, other)], 23);
    assert_eq!(p.own_call, Some(own));
    assert_eq!(p.junctions[0].call, Some(own));
}

#[test]
fn a_path_with_no_own_call_keeps_none_and_a_non_pair_path_never_keeps_one() {
    let mut p = two_piece_path(false);
    let c = EdgeCall {
        junction: 0,
        n_spanning: 2,
        own: false,
    };
    mark_junction_calls(&mut p, &[(60, c)], 23);
    assert_eq!(p.own_call, None);
    assert_eq!(p.junctions[0].call, Some(c));
    let x = arm(span("GENEA", "chr1", 1001, 2500), 1500, 1000, true);
    let y = arm(span("GENEB", "chr2", 1001, 2800), 2001, 1400, false);
    let mut bridged = bridged_path([&x, &y], "index", None);
    let own = EdgeCall { own: true, ..c };
    mark_junction_calls(&mut bridged, &[(0, own)], 23);
    assert_eq!(bridged.own_call, None);
}

// ─── pair paths from anatomy ──────────────────────────────────────────────────────────────

#[test]
fn unplaced_stretches_become_pieces_by_the_minimum_length_rule_at_the_ends_only() {
    let contig = bases(7, 100);
    // Leading 5 bases (under 10) are dropped; the 20 between the segments is a piece whatever
    // its length; the trailing 10 are kept at exactly the minimum.
    let a = anatomy(vec![
        seg((5, 40), "chr1", (1000, 1035), true, A, '.'),
        seg((60, 90), "chr2", (2000, 2030), true, B, '+'),
    ]);
    let p = pair_path(&a, &contig, 0, Some(false), "call", None);
    let shape: Vec<(&str, Option<(usize, usize)>)> =
        p.pieces.iter().map(|x| (x.label.as_str(), x.q)).collect();
    assert_eq!(
        shape,
        vec![
            ("GENEA", Some((5, 40))),
            ("unplaced", Some((40, 60))),
            ("GENEB", Some((60, 90))),
            ("unplaced", Some((90, 100))),
        ]
    );
    assert_eq!(
        p.junctions.len(),
        1,
        "one junction between the two placed pieces"
    );
    assert_eq!(p.junctions[0].ins, 20);
    assert_eq!(
        p.junctions[0].ins_seq,
        String::from_utf8(contig[40..60].to_vec()).unwrap()
    );
    assert_eq!(p.order, "given");
}

#[test]
fn a_leading_stretch_of_ten_bases_is_a_piece() {
    let contig = bases(8, 100);
    let a = anatomy(vec![
        seg((10, 50), "chr1", (1000, 1040), true, A, '+'),
        seg((50, 100), "chr2", (2000, 2050), true, B, '+'),
    ]);
    let p = pair_path(&a, &contig, 0, None, "call", None);
    assert_eq!(p.pieces[0].label, "unplaced");
    assert_eq!(p.pieces[0].q, Some((0, 10)));
    assert_eq!(p.order, "sense");
}

#[test]
fn a_strand_less_gene_has_no_sense_and_a_minus_gene_reads_inverted_when_the_contig_is_forward() {
    let contig = bases(9, 100);
    let a = anatomy(vec![
        seg((0, 50), "chr1", (1000, 1050), true, A, '.'),
        seg((50, 100), "chr2", (2000, 2050), true, B, '-'),
    ]);
    let p = pair_path(&a, &contig, 0, Some(false), "call", None);
    assert_eq!(p.pieces[0].sense, None);
    assert_eq!(p.pieces[1].sense, Some(false));
    let p = pair_path(&a, &contig, 0, Some(true), "call", None);
    // Turned: both pieces read the other way round, so the minus gene is now in sense.
    let b = p.pieces.iter().find(|x| x.label == "GENEB").unwrap();
    assert_eq!(b.sense, Some(true));
}

#[test]
fn an_anatomy_without_segments_is_a_reason_that_carries_the_contig_length() {
    let p = pair_path(&anatomy(vec![]), &bases(1, 77), 0, None, "call", None);
    assert!(p.why.unwrap().contains("no segment"));
    assert_eq!(p.len, 77);
    assert!(p.pieces.is_empty());
}

#[test]
fn inner_pieces_are_queried_by_their_bases_chromosome_start_and_strand() {
    // Three placed pieces; the middle one is the only inner piece, read upward on chr9.
    let contig = bases(11, 90);
    let a = anatomy(vec![
        seg((0, 30), "chr1", (1000, 1030), true, A, '+'),
        seg((30, 60), "chr9", (500, 530), true, A, '+'),
        seg((60, 90), "chr2", (2000, 2030), true, B, '+'),
    ]);
    let p = pair_path(&a, &contig, 0, Some(false), "call", None);
    let qs = inner_queries(&[(&p, contig.as_slice())]);
    assert_eq!(qs.len(), 1);
    let (pi, i, s, chrom, first, strand) = &qs[0];
    assert_eq!((*pi, *i), (0, 1));
    assert_eq!(s.as_slice(), &contig[30..60]);
    assert_eq!((chrom.as_str(), *first, *strand), ("chr9", 501, '+'));
}

#[test]
fn an_inverted_inner_piece_is_queried_on_the_minus_strand() {
    let contig = bases(12, 90);
    let a = anatomy(vec![
        seg((0, 30), "chr1", (1000, 1030), true, A, '+'),
        seg((30, 60), "chr9", (500, 530), false, A, '+'),
        seg((60, 90), "chr2", (2000, 2030), true, B, '+'),
    ]);
    let p = pair_path(&a, &contig, 0, Some(false), "call", None);
    let qs = inner_queries(&[(&p, contig.as_slice())]);
    // A reverse piece starts at its highest base.
    assert_eq!((qs[0].4, qs[0].5), (530, '-'));
}

#[test]
fn a_flipped_path_queries_the_reverse_complement_of_the_stored_contig() {
    let contig = bases(13, 90);
    let a = anatomy(vec![
        seg((0, 30), "chr1", (1000, 1030), true, A, '+'),
        seg((30, 60), "chr9", (500, 530), true, A, '+'),
        seg((60, 90), "chr2", (2000, 2030), true, B, '+'),
    ]);
    let p = pair_path(&a, &contig, 0, Some(true), "call", None);
    assert!(p.flip);
    let qs = inner_queries(&[(&p, contig.as_slice())]);
    let rc: Vec<u8> = contig
        .iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            _ => b'A',
        })
        .collect();
    let q = p.pieces[1].q.unwrap();
    assert_eq!(qs[0].2.as_slice(), &rc[q.0..q.1]);
}

#[test]
fn paths_with_two_placed_pieces_or_that_are_not_pair_paths_have_no_inner_queries() {
    let p = two_piece_path(false);
    let contig = bases(5, 120);
    assert!(inner_queries(&[(&p, contig.as_slice())]).is_empty());
    let none = PathPlot::none("pair", "no anatomy");
    assert!(inner_queries(&[(&none, contig.as_slice())]).is_empty());
    let x = arm(span("GENEA", "chr1", 1001, 2500), 1500, 1000, true);
    let y = arm(span("GENEB", "chr2", 1001, 2800), 2001, 1400, false);
    let bridged = bridged_path([&x, &y], "index", None);
    assert!(inner_queries(&[(&bridged, contig.as_slice())]).is_empty());
}
