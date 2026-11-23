//! Unit tests for `src/kmer.rs`: strand flags, the length bounds, the layout track and the
//! edit-distance-1 rescue.

use std::collections::HashMap;

use crate::kmer::{
    kmer_iter, kmer_iter_stranded, non_acgt_positions, render_layout_track, rescue_layout_track,
};

/// A k-mer index of `(sequence, gene)` pairs, keyed by canonical encoding.
fn index(k: usize, entries: &[(&[u8], u32)]) -> HashMap<u64, u32> {
    let mut m = HashMap::new();
    for (s, g) in entries {
        for (kmer, _) in kmer_iter(s, k) {
            m.insert(kmer, *g);
        }
    }
    m
}

/// The rescued layout of `seq` with exact matches taken from `m`, as `fusions` builds it.
fn layout(seq: &[u8], k: usize, m: &HashMap<u64, u32>) -> String {
    let (mut a, mut b) = (Vec::new(), Vec::new());
    for (kmer, pos) in kmer_iter(seq, k) {
        match m.get(&kmer) {
            Some(0) => a.push(pos),
            Some(1) => b.push(pos),
            _ => {}
        }
    }
    let mut track =
        render_layout_track(seq.len() - k + 1, &a, &b, &non_acgt_positions(seq), k).into_bytes();
    rescue_layout_track(&mut track, seq, k, m, 0, 1);
    String::from_utf8(track).unwrap()
}

#[test]
fn canonical_value_is_the_smaller_of_the_two_strands() {
    // AAAC encodes as 0b00000001 = 1; its reverse complement GTTT as 0b10111111 = 191.
    assert_eq!(kmer_iter(b"AAAC", 4).collect::<Vec<_>>(), vec![(1, 0)]);
    assert_eq!(kmer_iter(b"GTTT", 4).collect::<Vec<_>>(), vec![(1, 0)]);
}

#[test]
fn case_does_not_change_the_k_mers() {
    let upper: Vec<_> = kmer_iter(b"ACGTTGCA", 3).collect();
    let lower: Vec<_> = kmer_iter(b"acgttgca", 3).collect();
    assert_eq!(upper, lower);
    assert_eq!(upper.len(), 6);
}

#[test]
fn a_single_base_k_mer_is_the_smaller_of_base_and_complement() {
    // A=0/T=3 -> 0, C=1/G=2 -> 1.
    let got: Vec<u64> = kmer_iter(b"ACGT", 1).map(|(h, _)| h).collect();
    assert_eq!(got, vec![0, 1, 1, 0]);
}

#[test]
fn the_longest_allowed_k_mer_uses_all_62_bits() {
    // 31 T's is 2^62 - 1; its reverse complement is 31 A's = 0.
    let seq = vec![b'T'; 31];
    assert_eq!(kmer_iter(&seq, 31).collect::<Vec<_>>(), vec![(0, 0)]);
    // 31 C's is 0b0101...01; its reverse complement (31 G's) is 0b1010...10, which is larger.
    let seq = vec![b'C'; 31];
    let want = (0..31).fold(0u64, |acc, _| (acc << 2) | 1);
    assert_eq!(kmer_iter(&seq, 31).collect::<Vec<_>>(), vec![(want, 0)]);
}

#[test]
#[should_panic(expected = "k must be 1..=31")]
fn k_of_zero_is_rejected() {
    let _ = kmer_iter(b"ACGT", 0);
}

#[test]
#[should_panic(expected = "k must be 1..=31")]
fn k_of_thirty_two_is_rejected() {
    let _ = kmer_iter(&[b'A'; 40], 32);
}

#[test]
fn stranded_flag_is_true_when_the_forward_spelling_is_canonical() {
    // AAAC is canonical (1 < 191), GTTT is not.
    assert_eq!(
        kmer_iter_stranded(b"AAAC", 4).collect::<Vec<_>>(),
        vec![(1, 0, true)]
    );
    assert_eq!(
        kmer_iter_stranded(b"GTTT", 4).collect::<Vec<_>>(),
        vec![(1, 0, false)]
    );
}

#[test]
fn stranded_iterator_skips_windows_covering_a_non_acgt_base() {
    // k=3 over AAACNAAAC: windows 0 (AAA) and 1 (AAC) are clean, 2..=4 cover the N,
    // windows 5 (AAA) and 6 (AAC) are clean again.
    let got: Vec<(u64, usize, bool)> = kmer_iter_stranded(b"AAACNAAAC", 3).collect();
    let starts: Vec<usize> = got.iter().map(|g| g.1).collect();
    assert_eq!(starts, vec![0, 1, 5, 6]);
    // AAA is canonical (0 < TTT = 63); AAC (1) beats its reverse complement GTT (47).
    assert!(got.iter().all(|g| g.2));
}

#[test]
fn stranded_iterator_of_a_short_sequence_is_empty() {
    assert_eq!(kmer_iter_stranded(b"AC", 3).count(), 0);
}

#[test]
fn render_layout_track_clamps_a_mask_at_the_start_and_the_end() {
    // k=4, 5 windows (an 8 base sequence). A no-call at base 0 masks only window 0; a no-call at
    // base 7 masks only window 4.
    assert_eq!(render_layout_track(5, &[], &[], &[0], 4), "N....");
    assert_eq!(render_layout_track(5, &[], &[], &[7], 4), "....N");
}

#[test]
fn render_layout_track_ignores_gene_positions_past_the_last_window() {
    assert_eq!(render_layout_track(3, &[1, 9], &[2, 3], &[], 4), ".AB");
}

#[test]
fn render_layout_track_with_adjacent_no_calls_masks_their_union() {
    // k=3, 8 windows; no-calls at bases 3 and 4 mask windows 1..=4.
    assert_eq!(render_layout_track(8, &[], &[], &[3, 4], 3), ".NNNN...");
}

#[test]
fn rescue_with_two_no_calls_in_a_window_leaves_it_masked() {
    // Gene 0 is ACGATCGTAGCTAGG (k=6). The read has no-calls at bases 5 and 6, so windows 1..=5
    // hold two of them and stay N, while windows 0 and 6 hold one each and resolve to gene 0.
    let k = 6;
    let m = index(k, &[(b"ACGATCGTAGCTAGG", 0)]);
    assert_eq!(layout(b"ACGATNNTAGCTAGG", k, &m), "ANNNNNAAAA");
}

#[test]
fn rescue_snp_with_agreeing_flanks_is_inferred_lowercase() {
    // GTTT matches neither gene exactly but one substitution reaches gene 0 (ATTT) and gene 1
    // (CTTT). The windows on both sides are exact gene 0, so the flanks decide: 'a'.
    let k = 4;
    let m = index(
        k,
        &[
            (b"ATTT", 0),
            (b"CTTT", 1),
            (b"CCCG", 0),
            (b"CCGT", 0),
            (b"CGTT", 0),
            (b"TTTC", 0),
            (b"TTCC", 0),
            (b"TCCC", 0),
        ],
    );
    assert_eq!(layout(b"CCCGTTTCCC", k, &m), "AAAaAAA");
}

#[test]
fn rescue_snp_between_gene_blocks_is_left_undetermined() {
    // The same split window between a gene 0 block and a gene 1 block has no agreeing flank.
    let k = 4;
    let m = index(
        k,
        &[
            (b"ATTT", 0),
            (b"CTTT", 1),
            (b"CCCG", 0),
            (b"CCGT", 0),
            (b"CGTT", 0),
            (b"TTTG", 1),
            (b"TTGG", 1),
            (b"TGGG", 1),
        ],
    );
    assert_eq!(layout(b"CCCGTTTGGG", k, &m), "AAA.BBB");
}

#[test]
fn rescue_never_changes_exact_matches() {
    let k = 4;
    let m4 = index(k, &[(b"ACGTAC", 0)]);
    let exact = render_layout_track(3, &[0, 1, 2], &[], &[], k);
    let mut track = exact.clone().into_bytes();
    rescue_layout_track(&mut track, b"ACGTAC", k, &m4, 0, 1);
    assert_eq!(String::from_utf8(track).unwrap(), exact);
    assert_eq!(exact, "AAA");
}
