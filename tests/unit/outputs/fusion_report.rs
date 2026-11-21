//! Unit tests for `src/fusion_report.rs` (the single-sample HTML report's data and measures).

use crate::fusion_report::{
    assign_reads_to_contigs, bridge_pileup_key, contig_align_stats, contig_flip_stats,
    contig_kmer_pos, drawn_fragments, fit_read, fragment_misfit, gene_track, named_pileup_key,
    near_floor_min, pick_evidence, with_edge_reads, AlignStats, Fragment, JxSpan, MateFit,
    PairContigs, ReadFit, ReadMeta, NEAR_FLOOR_SLACK,
};
use std::collections::HashMap;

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

fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            o => o,
        })
        .collect()
}

fn frag(name: &str, start: i64, end: i64, spans: bool) -> Fragment {
    Fragment {
        name: name.into(),
        mates: Vec::new(),
        start,
        end,
        spans,
        arms: String::new(),
        n_unaln: 0,
        unplaced: Vec::new(),
        umi: None,
        xv: None,
        recruited: false,
        xc: None,
        marker: None,
        unmeasured: false,
        won_by: None,
        flip_cols: None,
        fits_better: None,
    }
}

// ─── keys and the near-floor rule ─────────────────────────────────────────────────────────

#[test]
fn a_bridge_key_keeps_the_arms_in_the_given_order_and_a_named_key_sorts_the_genes() {
    assert_eq!(bridge_pileup_key("BR3", "ZETA", "ALPHA"), "BR3 ZETA::ALPHA");
    assert_eq!(named_pileup_key("NB2", "ZETA", "ALPHA"), "NB2 ALPHA::ZETA");
    assert_eq!(named_pileup_key("NB2", "ALPHA", "ZETA"), "NB2 ALPHA::ZETA");
}

#[test]
fn near_the_floor_means_one_molecule_below_it_and_never_below_zero() {
    assert_eq!(NEAR_FLOOR_SLACK, 1);
    assert_eq!(near_floor_min(3), 2);
    assert_eq!(near_floor_min(1), 0);
    assert_eq!(near_floor_min(0), 0);
}

#[test]
fn an_unknown_call_class_or_a_missing_key_opens_on_no_pileup() {
    assert_eq!(
        pick_evidence("other", Some(("k", 1)), Some("b"), Some("n")),
        None
    );
    assert_eq!(pick_evidence("pair", None, Some("b"), Some("n")), None);
    assert_eq!(
        pick_evidence("bridged", Some(("k", 1)), None, Some("n")),
        None
    );
    assert_eq!(
        pick_evidence("named_breakend", Some(("k", 1)), Some("b"), None),
        None
    );
}

// ─── the junction span ────────────────────────────────────────────────────────────────────

#[test]
fn the_junction_span_is_one_based_and_its_kind_follows_the_sign_of_the_overlap() {
    // Interval (lo, hi) 0-based half-open becomes from = lo + 1, to = hi.
    let of = JxSpan::of;
    assert_eq!(
        of(Some((10, 14)), Some(2)),
        Some(JxSpan {
            from: 11,
            to: 14,
            kind: "shared"
        })
    );
    assert_eq!(
        of(Some((10, 14)), Some(-3)),
        Some(JxSpan {
            from: 11,
            to: 14,
            kind: "neither"
        })
    );
    assert_eq!(
        of(Some((10, 10)), Some(0)),
        Some(JxSpan {
            from: 11,
            to: 10,
            kind: "exact"
        })
    );
    assert_eq!(of(None, Some(1)), None);
    assert_eq!(of(Some((1, 2)), None), None);
}

// ─── drawing a capped set of fragments ────────────────────────────────────────────────────

#[test]
fn within_the_cap_every_fragment_is_drawn_ordered_by_start_then_length_then_name() {
    let v = vec![
        frag("c", 50, 100, false),
        frag("b", 10, 40, false),
        frag("a", 10, 40, false),
        frag("z", 10, 90, false),
    ];
    let names: Vec<String> = drawn_fragments(v, 10).into_iter().map(|f| f.name).collect();
    // Start 10 first, the longer z before the equal-length a and b (a before b by name).
    assert_eq!(names, vec!["z", "a", "b", "c"]);
}

#[test]
fn past_the_cap_exactly_the_cap_is_drawn_and_the_choice_ignores_input_order() {
    let all: Vec<Fragment> = (0..40)
        .map(|i| frag(&format!("f{i:02}"), i * 10, i * 10 + 30, false))
        .collect();
    let a: Vec<String> = drawn_fragments(
        (0..40)
            .map(|i| frag(&format!("f{i:02}"), i * 10, i * 10 + 30, false))
            .collect(),
        8,
    )
    .into_iter()
    .map(|f| f.name)
    .collect();
    let b: Vec<String> = drawn_fragments(all.into_iter().rev().collect(), 8)
        .into_iter()
        .map(|f| f.name)
        .collect();
    assert_eq!(a.len(), 8);
    assert_eq!(a, b);
    // Spread over the contig rather than the leftmost eight (which would end at f07).
    assert!(a.iter().any(|n| n.as_str() > "f30"), "{a:?}");
}

#[test]
fn a_cap_of_zero_draws_nothing_and_an_empty_set_draws_nothing() {
    assert!(drawn_fragments(Vec::new(), 5).is_empty());
    let v = vec![frag("a", 0, 10, true), frag("b", 5, 15, false)];
    assert!(drawn_fragments(v, 0).is_empty());
}

// ─── k-mer positions ──────────────────────────────────────────────────────────────────────

#[test]
fn a_kmer_keeps_its_first_position_and_windows_with_a_no_call_are_skipped() {
    // Windows of "ACACNAC" at k = 2: AC@0, CA@1, AC@2 (a repeat of the first), CN skipped,
    // NA skipped, AC@5 (a repeat).
    let m = contig_kmer_pos(b"ACACNAC", 2);
    let mut pos: Vec<i64> = m.values().copied().collect();
    pos.sort_unstable();
    assert_eq!(pos, vec![0, 1]);
}

#[test]
fn a_contig_shorter_than_k_has_no_kmer_positions() {
    assert!(contig_kmer_pos(b"ACG", 4).is_empty());
    assert!(contig_kmer_pos(b"", 4).is_empty());
    assert_eq!(contig_kmer_pos(b"ACGT", 4).len(), 1);
}

#[test]
fn lower_case_bases_index_like_upper_case_ones() {
    assert_eq!(contig_kmer_pos(b"acgtac", 3), contig_kmer_pos(b"ACGTAC", 3));
}

// ─── fitting a read onto a contig ─────────────────────────────────────────────────────────

const K: usize = 12;

#[test]
fn a_read_that_matches_the_contig_exactly_fits_ungapped_at_its_offset() {
    let contig = bases(3, 200);
    let kpos = contig_kmer_pos(&contig, K);
    let read = contig[40..100].to_vec();
    let f = fit_read(&read, &contig, &kpos, K).expect("anchors");
    assert_eq!(f.orient, '+');
    assert_eq!(f.start, 40);
    assert_eq!(f.aln.as_bytes(), read.as_slice());
    assert!(f.ins.is_empty() && f.clip_lead.is_empty() && f.clip_trail.is_empty());
}

#[test]
fn a_read_stored_on_the_other_strand_is_fitted_as_its_reverse_complement() {
    let contig = bases(3, 200);
    let kpos = contig_kmer_pos(&contig, K);
    let read = revcomp(&contig[40..100]);
    let f = fit_read(&read, &contig, &kpos, K).expect("anchors");
    assert_eq!(f.orient, '-');
    assert_eq!(f.start, 40);
    assert_eq!(f.aln.as_bytes(), &contig[40..100]);
}

#[test]
fn a_read_sharing_no_kmer_with_the_contig_does_not_anchor() {
    let contig = bases(3, 200);
    let kpos = contig_kmer_pos(&contig, K);
    // A homopolymer shares no 12-mer with a random 200-base contig of this seed.
    assert!(fit_read(&[b'A'; 40], &contig, &kpos, K).is_none());
}

#[test]
fn up_to_two_substitutions_keep_the_ungapped_fit_with_the_read_bases_as_sequenced() {
    let contig = bases(4, 200);
    let kpos = contig_kmer_pos(&contig, K);
    let mut read = contig[20..80].to_vec();
    read[5] = if read[5] == b'A' { b'C' } else { b'A' };
    read[50] = if read[50] == b'A' { b'C' } else { b'A' };
    let f = fit_read(&read, &contig, &kpos, K).unwrap();
    assert_eq!((f.start, f.aln.as_bytes()), (20, read.as_slice()));
    assert!(f.ins.is_empty());
}

#[test]
fn a_single_inserted_base_is_recorded_as_an_insertion_not_a_run_of_mismatches() {
    let contig = bases(5, 200);
    let kpos = contig_kmer_pos(&contig, K);
    // 60 contig bases with one extra base after the 30th: the ungapped comparison would see the
    // whole second half shifted by one.
    let extra = if contig[70] == b'A' { b'C' } else { b'A' };
    let mut read = contig[40..70].to_vec();
    read.push(extra);
    read.extend_from_slice(&contig[70..100]);
    let f = fit_read(&read, &contig, &kpos, K).unwrap();
    assert_eq!(f.ins.len(), 1, "{:?}", f.ins);
    assert_eq!(f.ins[0].1.len(), 1);
    assert_eq!(f.aln.len(), 60, "one character per consumed contig column");
    let m = MateFit::of(&f, &contig);
    assert_eq!((m.mm, m.indel), (0, 1));
    assert_eq!(m.n, 60);
}

fn fit(start: i64, aln: &str, ins: Vec<(i64, String)>) -> ReadFit {
    ReadFit {
        orient: '+',
        votes: 5,
        start,
        aln: aln.into(),
        ins,
        clip_lead: String::new(),
        clip_trail: String::new(),
    }
}

#[test]
fn a_mate_fit_counts_compared_bases_mismatches_and_indel_bases_separately() {
    // Columns 0-5 against ACGAAA: A=A, C=C, G=G, T/A mismatch, '-' is a deleted column, A=A.
    // The two inserted read bases add 2 to the indel count, the deleted column 1.
    let f = fit(0, "ACGT-A", vec![(2, "GG".into())]);
    assert_eq!(
        MateFit::of(&f, b"ACGAAA"),
        MateFit {
            n: 5,
            mm: 1,
            indel: 3
        }
    );
}

#[test]
fn a_no_call_in_the_read_or_the_contig_is_not_compared() {
    let f = fit(0, "ACNT", vec![]);
    assert_eq!(
        MateFit::of(&f, b"ACGT"),
        MateFit {
            n: 3,
            mm: 0,
            indel: 0
        }
    );
    let f = fit(0, "ACGT", vec![]);
    assert_eq!(
        MateFit::of(&f, b"ACNT"),
        MateFit {
            n: 3,
            mm: 0,
            indel: 0
        }
    );
}

#[test]
fn read_bases_hanging_off_either_end_of_the_contig_are_not_compared() {
    // Columns -2 and -1 are off the contig; columns 0 and 1 are compared (A=A, A/C mismatch).
    let f = fit(-2, "AAAA", vec![]);
    assert_eq!(
        MateFit::of(&f, b"ACGT"),
        MateFit {
            n: 2,
            mm: 1,
            indel: 0
        }
    );
    // Columns 2, 3 on the contig; 4 and 5 past its end.
    let f = fit(2, "GTAA", vec![]);
    assert_eq!(
        MateFit::of(&f, b"ACGT"),
        MateFit {
            n: 2,
            mm: 0,
            indel: 0
        }
    );
}

// ─── a read that fits a sibling contig better ─────────────────────────────────────────────

fn clean_stats() -> AlignStats {
    AlignStats {
        n_reads: 100,
        n_bases: 10_000,
        n_mismatch: 0,
        ..AlignStats::default()
    }
}

#[test]
fn a_contig_with_no_measured_stats_hands_every_read_back_as_belonging() {
    let c0 = bases(21, 150);
    let pc = PairContigs::new([(0, c0.as_slice())], K);
    let read = c0[10..60].to_vec();
    let placed = [(
        read.as_slice(),
        MateFit {
            n: 50,
            mm: 9,
            indel: 0,
        },
    )];
    assert_eq!(pc.fits_better_elsewhere(0, &placed, None), vec![None]);
}

#[test]
fn a_read_with_implausible_mismatches_here_moves_to_the_sibling_that_explains_it() {
    let c0 = bases(21, 150);
    let c1 = bases(23, 150);
    let pc = PairContigs::new([(0, c0.as_slice()), (1, c1.as_slice())], K);
    // The read is c1's exact sequence; on c0 it was fitted with 4 mismatches over 50 bases,
    // against a contig that measured clean: the upper binomial tail is far below 5%.
    let read = c1[30..80].to_vec();
    let here = MateFit {
        n: 50,
        mm: 4,
        indel: 0,
    };
    let st = clean_stats();
    let out = pc.fits_better_elsewhere(0, &[(read.as_slice(), here)], Some(&st));
    assert_eq!(out, vec![Some(1)]);
}

#[test]
fn a_read_whose_mismatches_are_plausible_at_the_contigs_own_rate_stays() {
    let c0 = bases(21, 150);
    let c1 = bases(23, 150);
    let pc = PairContigs::new([(0, c0.as_slice()), (1, c1.as_slice())], K);
    let read = c1[30..80].to_vec();
    // A contig that itself runs at 10% mismatch makes 4 in 50 unremarkable.
    let st = AlignStats {
        n_reads: 100,
        n_bases: 10_000,
        n_mismatch: 1_000,
        ..AlignStats::default()
    };
    let here = MateFit {
        n: 50,
        mm: 4,
        indel: 0,
    };
    assert_eq!(
        pc.fits_better_elsewhere(0, &[(read.as_slice(), here)], Some(&st)),
        vec![None]
    );
    // And a read with no mismatch here is never moved.
    let here = MateFit {
        n: 50,
        mm: 0,
        indel: 0,
    };
    assert_eq!(
        pc.fits_better_elsewhere(0, &[(read.as_slice(), here)], Some(&clean_stats())),
        vec![None]
    );
}

#[test]
fn a_sibling_that_does_not_explain_the_read_better_is_not_chosen() {
    let c0 = bases(21, 150);
    let c1 = bases(23, 150);
    let c2 = bases(25, 150);
    // The read belongs to neither c1 nor c2 (both unrelated), so there is nowhere to move it.
    let pc = PairContigs::new(
        [(0, c0.as_slice()), (1, c1.as_slice()), (2, c2.as_slice())],
        K,
    );
    let read = c0[30..80].to_vec();
    let here = MateFit {
        n: 50,
        mm: 4,
        indel: 0,
    };
    assert_eq!(
        pc.fits_better_elsewhere(0, &[(read.as_slice(), here)], Some(&clean_stats())),
        vec![None]
    );
}

#[test]
fn contigs_shorter_than_k_are_left_out_of_the_pair() {
    let long = bases(9, 150);
    let short = bases(10, K - 1);
    let pc = PairContigs::new([(0, long.as_slice()), (1, short.as_slice())], K);
    let read = long[10..60].to_vec();
    let here = MateFit {
        n: 50,
        mm: 4,
        indel: 0,
    };
    assert_eq!(
        pc.fits_better_elsewhere(0, &[(read.as_slice(), here)], Some(&clean_stats())),
        vec![None]
    );
}

// ─── who owns a read ──────────────────────────────────────────────────────────────────────

#[test]
fn no_contigs_own_no_reads() {
    let r = bases(1, 50);
    assert!(assign_reads_to_contigs(&[], &[r.as_slice()], K).is_empty());
}

#[test]
fn a_read_is_owned_by_the_contig_that_spells_it_and_a_foreign_read_by_none() {
    let c0 = bases(11, 200);
    let c1 = bases(12, 200);
    let r0 = c0[20..70].to_vec();
    let r1 = c1[100..150].to_vec();
    let foreign = vec![b'A'; 50];
    let own = assign_reads_to_contigs(
        &[c0.as_slice(), c1.as_slice()],
        &[r0.as_slice(), r1.as_slice(), foreign.as_slice()],
        K,
    );
    assert_eq!(own, vec![vec![0], vec![1]]);
}

// ─── measures on empty or too-short contigs ───────────────────────────────────────────────

#[test]
fn an_empty_contig_has_default_alignment_stats() {
    let r = bases(1, 50);
    let st = contig_align_stats(b"", &[r.as_slice()], K);
    assert_eq!(
        (st.n_reads, st.n_bases, st.n_mismatch, st.n_hot_cols),
        (0, 0, 0, 0)
    );
    assert!(st.rate.is_none() && st.frac_clean.is_none() && st.conc.is_none());
}

#[test]
fn a_contig_shorter_than_k_measures_no_fragment_misfit_and_no_flips() {
    let short = bases(2, K - 1);
    let read = bases(3, 30);
    let flip_read = crate::fusion_report::FlipRead {
        name: "r",
        seq: &read,
        fl: "",
    };
    assert!(fragment_misfit(&short, &[flip_read], K).is_empty());
    let flip_read = crate::fusion_report::FlipRead {
        name: "r",
        seq: &read,
        fl: "",
    };
    let st = contig_flip_stats(&short, None, &[flip_read], K, &HashMap::new(), None, 0, 1);
    assert_eq!(
        (st.n_compared, st.n_flip, st.n_frag, st.n_flip_frag),
        (0, 0, 0, 0)
    );
    assert!(st.rate.is_none() && st.per_frag.is_empty());
}

#[test]
fn a_sequence_shorter_than_k_has_an_empty_gene_track() {
    assert_eq!(gene_track(b"ACG", 4, &HashMap::new(), None, 0, 1, None), "");
    assert_eq!(gene_track(b"", 4, &HashMap::new(), None, 0, 1, None), "");
}

// ─── the edge reads ───────────────────────────────────────────────────────────────────────

fn meta(
    name: &str,
    flag: u16,
    seq: &[u8],
    rx: Option<&str>,
    lead: usize,
    trail: usize,
) -> ReadMeta {
    ReadMeta {
        seq: seq.to_vec(),
        name: name.into(),
        xv: None,
        rx: rx.map(String::from),
        mate: 1,
        chrom: "chr1".into(),
        pos: 100,
        mapq: 60,
        flag,
        cigar: "10M".into(),
        mate_chrom: "=".into(),
        mate_pos: 300,
        tlen: 250,
        nm: None,
        sa: None,
        fl: String::new(),
        clip: crate::fusion_insert::Clip {
            lead,
            trail,
            insert: seq.len().saturating_sub(lead + trail),
        },
    }
}

#[test]
fn edge_reads_are_the_primary_records_clipped_with_a_normalised_molecule_tag() {
    let reads = vec![
        meta("p1", 0, b"ACGTACGTAC", Some("TTT-AAA"), 2, 3),
        meta("sec", 0x100, b"ACGTACGTAC", Some("TTT-AAA"), 0, 0),
        meta("sup", 0x800, b"ACGTACGTAC", Some("TTT-AAA"), 0, 0),
        meta("p2", 16, b"GGGGCCCC", Some("AAA-TTT"), 0, 0),
        meta("p3", 0, b"ACGT", None, 0, 0),
    ];
    let seen = with_edge_reads(&reads, |er| {
        er.iter()
            .map(|r| {
                (
                    String::from_utf8(r.fragment.to_vec()).unwrap(),
                    r.umi.to_string(),
                    String::from_utf8(r.seq.to_vec()).unwrap(),
                )
            })
            .collect::<Vec<_>>()
    });
    // Secondary (0x100) and supplementary (0x800) records are not evidence; the first read
    // keeps bases 2..7 of its ten (lead 2, trail 3); the two halves of a duplex tag sort, so
    // TTT-AAA and AAA-TTT are one tag; an untagged read has the empty tag.
    assert_eq!(
        seen,
        vec![
            ("p1".to_string(), "AAA-TTT".to_string(), "GTACG".to_string()),
            (
                "p2".to_string(),
                "AAA-TTT".to_string(),
                "GGGGCCCC".to_string()
            ),
            ("p3".to_string(), String::new(), "ACGT".to_string()),
        ]
    );
}

#[test]
fn no_reads_give_no_edge_reads() {
    let n = with_edge_reads(&[], |er| er.len());
    assert_eq!(n, 0);
}
