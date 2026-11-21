//! Unit tests for `src/fusions/measure.rs`: the per-window layout track written to the `FL` tag.
use crate::fusions::fusion_layout_track;
use crate::kmer::kmer_iter;
use std::collections::HashMap;

const K: usize = 11;
const A: &str = "GCTAAAGACAATTACATAACATACACGTCAGCACGAAACT";
const B: &str = "TGTTGGCCCAGTGTGAATCGCTTAAGGGTTAAGTAAGTGT";
const C: &str = "GATGCATACGCCTTTACTTGCTGTGTCCACCCCATCGGAC";

/// k-mer -> gene for A (0), B (1) and C (2); the three sequences share no canonical 11-mer.
fn kmers() -> HashMap<u64, u32> {
    let mut m = HashMap::new();
    for (g, s) in [A, B, C].iter().enumerate() {
        for (k, _) in kmer_iter(s.as_bytes(), K) {
            assert!(m.insert(k, g as u32).is_none());
        }
    }
    m
}

#[test]
fn a_sequence_shorter_than_k_has_an_empty_track() {
    let t = fusion_layout_track(&A.as_bytes()[..K - 1], K, &kmers(), 0, 1);
    assert_eq!(t, "");
}

#[test]
fn a_sequence_of_exactly_k_bases_has_one_window() {
    let t = fusion_layout_track(&A.as_bytes()[..K], K, &kmers(), 0, 1);
    assert_eq!(t, "A");
}

#[test]
fn there_is_one_character_per_window() {
    let seq = [&A.as_bytes()[..20], &B.as_bytes()[10..30]].concat();
    let t = fusion_layout_track(&seq, K, &kmers(), 0, 1);
    assert_eq!(t.len(), seq.len() - K + 1);
}

#[test]
fn exact_gene_windows_are_capitals_with_the_unmatched_junction_windows_between() {
    // Windows 0..=9 lie inside the A part, 20..=29 inside the B part; the ten between them
    // straddle the join. A window with one foreign base at the end of an A block is within one
    // substitution of an A window and is lowercase `a`; likewise `b` at the start of the B block.
    let seq = [&A.as_bytes()[..20], &B.as_bytes()[10..30]].concat();
    let t = fusion_layout_track(&seq, K, &kmers(), 0, 1);
    assert_eq!(&t[..10], "AAAAAAAAAA");
    assert_eq!(&t[10..11], "a");
    assert_eq!(&t[19..20], "b");
    assert_eq!(&t[20..], "BBBBBBBBBB");
    assert!(
        t[11..19]
            .bytes()
            .all(|c| !c.is_ascii_uppercase() || c == b'.'),
        "no capital A or B among the straddling windows: {t}"
    );
}

#[test]
fn the_gene_arguments_decide_which_letter_a_window_gets() {
    // Asking for the pair (1, 0) instead of (0, 1) swaps the letters.
    let seq = [&A.as_bytes()[..20], &B.as_bytes()[10..30]].concat();
    let t = fusion_layout_track(&seq, K, &kmers(), 1, 0);
    assert_eq!(&t[..10], "BBBBBBBBBB");
    assert_eq!(&t[20..], "AAAAAAAAAA");
}

#[test]
fn windows_matching_a_gene_outside_the_pair_are_not_marked() {
    // The read is gene C throughout; the pair is (A, B), so nothing is an exact match.
    let t = fusion_layout_track(&C.as_bytes()[..20], K, &kmers(), 0, 1);
    assert_eq!(t.len(), 10);
    assert!(t.bytes().all(|c| c == b'.'), "{t}");
}

#[test]
fn a_single_n_inside_a_gene_block_resolves_to_the_capital_letter() {
    // A single no-call in a read that is otherwise gene A: every window covers the N once, and
    // substituting the true base recovers a gene A k-mer, so each is a capital `A`.
    let mut seq = A.as_bytes()[..20].to_vec();
    seq[10] = b'N';
    let t = fusion_layout_track(&seq, K, &kmers(), 0, 1);
    assert_eq!(t, "AAAAAAAAAA");
}

#[test]
fn two_ns_in_one_window_stay_masked() {
    let mut seq = A.as_bytes()[..20].to_vec();
    seq[9] = b'N';
    seq[10] = b'N';
    let t = fusion_layout_track(&seq, K, &kmers(), 0, 1);
    // Windows 0..=9 each cover both positions 9 and 10 (window i spans i..i+11).
    assert_eq!(t, "NNNNNNNNNN");
}
