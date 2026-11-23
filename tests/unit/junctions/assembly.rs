//! Unit tests for `src/fusion_assembly.rs`.

use crate::fusion_assembly::{find_seams, FusionContig, KmerGene};
use std::cell::RefCell;
use std::collections::HashMap;

const K: usize = 5;

/// A 20-base sequence with no repeated 5-mer on either strand.
const G: &[u8] = b"ACGGTCATTGCAAGTCCTGA";

fn contig(seq: &[u8]) -> FusionContig {
    FusionContig {
        seq: seq.to_vec(),
        min_coverage: 2,
        kmer_genes: Vec::new(),
        junction_pos: None,
        core_len: None,
        twin_of: None,
        assembly_id: None,
    }
}

fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            _ => b'A',
        })
        .collect()
}

/// Coverage of every k-mer of `seqs`, each at `c`.
fn coverage(seqs: &[&[u8]], c: u32) -> HashMap<u64, u32> {
    let mut m = HashMap::new();
    for s in seqs {
        for (h, _) in crate::kmer::kmer_iter(s, K) {
            m.insert(h, c);
        }
    }
    m
}

#[test]
fn contigs_sharing_k_minus_one_bases_form_a_non_branching_seam() {
    // Left = G[0..12], right = G[8..20]: they share G[8..12], 4 = k - 1 bases.
    let contigs = [contig(&G[0..12]), contig(&G[8..20])];
    let cov = coverage(&[G], 5);
    let seams = find_seams(&contigs, &cov, K);
    assert_eq!(seams.len(), 1);
    let s = &seams[0];
    assert_eq!((s.left, s.right, s.right_rc), (0, 1, false));
    assert_eq!(s.overlap, K - 1);
    // Only G[12] follows the anchor and only G[7] precedes it.
    assert_eq!((s.out_degree, s.in_degree), (1, 1));
    assert!(s.is_unitig_seam());
    // The k-mer ending the left contig and the best successor of the anchor are at coverage 5.
    assert_eq!((s.left_cov, s.right_cov), (5, 5));
}

#[test]
fn a_contig_assembled_on_the_other_strand_joins_as_a_reverse_complement() {
    let right_rc = revcomp(&G[8..20]);
    let contigs = [contig(&G[0..12]), contig(&right_rc)];
    let cov = coverage(&[G], 5);
    let seams = find_seams(&contigs, &cov, K);
    assert_eq!(seams.len(), 2);
    assert!(seams
        .iter()
        .any(|s| (s.left, s.right, s.right_rc) == (0, 1, true)));
    // Reverse-complement symmetry: the two contigs also meet read the other way round (the
    // first contig's reverse complement begins with the reverse complement of the shared bases).
    let mut pairs: Vec<(usize, usize, bool)> =
        find_seams(&[contig(&right_rc), contig(&G[0..12])], &cov, K)
            .iter()
            .map(|s| (s.left, s.right, s.right_rc))
            .collect();
    pairs.sort();
    assert_eq!(pairs, [(0, 1, true), (1, 0, true)]);
}

#[test]
fn a_second_successor_of_the_anchor_makes_the_seam_a_branch() {
    // Shared bases G[9..13] = "GCAA" (not its own reverse complement, so a successor is not also
    // a predecessor). Add the k-mer anchor + 'T' (G[13] is 'G') at coverage 3.
    let contigs = [contig(&G[0..13]), contig(&G[9..20])];
    let mut cov = coverage(&[G], 5);
    for (h, _) in crate::kmer::kmer_iter(b"GCAAT", K) {
        cov.insert(h, 3);
    }
    let seams = find_seams(&contigs, &cov, K);
    assert_eq!(seams.len(), 1);
    assert_eq!(seams[0].out_degree, 2);
    assert_eq!(seams[0].in_degree, 1);
    assert!(!seams[0].is_unitig_seam());
    // The winner's coverage is reported, not the minority edge's.
    assert_eq!(seams[0].right_cov, 5);
}

#[test]
fn contigs_that_do_not_overlap_or_are_shorter_than_k_have_no_seams() {
    let cov = coverage(&[G], 5);
    // Disjoint pieces.
    assert!(find_seams(&[contig(&G[0..8]), contig(&G[12..20])], &cov, K).is_empty());
    // A one-base overlap is not k - 1.
    assert!(find_seams(&[contig(&G[0..9]), contig(&G[8..20])], &cov, K).is_empty());
    // A contig shorter than k never seams, even when its bases continue another.
    assert!(find_seams(&[contig(&G[0..12]), contig(&G[8..12])], &cov, K).is_empty());
    // A contig is not joined to itself, and k < 2 is refused outright.
    assert!(find_seams(&[contig(&G[0..12])], &cov, K).is_empty());
    assert!(find_seams(&[contig(&G[0..12]), contig(&G[8..20])], &cov, 1).is_empty());
}

#[test]
fn extend_with_nothing_changes_nothing() {
    let mut c = contig(&G[0..12]);
    c.junction_pos = Some(4);
    c.extend(b"", b"", K, 0, 1, &|_| None);
    assert_eq!(c.seq, &G[0..12]);
    assert_eq!(c.junction_pos, Some(4));
    assert!(c.kmer_genes.is_empty());
}

#[test]
fn extend_prepends_shifts_the_junction_and_relabels_every_kmer() {
    let mut c = contig(&G[4..12]);
    c.junction_pos = Some(3);
    // Gene 0 owns the k-mers of G[0..8], gene 1 those of G[8..20].
    let lookup = |kmer: u64| {
        let in_seq = |s: &[u8]| crate::kmer::kmer_iter(s, K).any(|(h, _)| h == kmer);
        if in_seq(&G[0..8]) {
            Some(0)
        } else if in_seq(&G[8..20]) {
            Some(1)
        } else {
            None
        }
    };
    c.extend(&G[0..4], &G[12..16], K, 0, 1, &lookup);
    assert_eq!(c.seq, &G[0..16]);
    assert_eq!(c.junction_pos, Some(7));
    // 12 k-mers over 16 bases: G[0..5], G[1..6], G[2..7], G[3..8] are gene 0; the rest are gene 1
    // (G[4..9] spans the boundary and is in neither gene's set, so it is Neither).
    let expected: Vec<KmerGene> = (0..12)
        .map(|i| match i {
            0..=3 => KmerGene::A,
            4..=6 => KmerGene::Neither,
            _ => KmerGene::B,
        })
        .collect();
    assert_eq!(c.kmer_genes, expected);
}

#[test]
fn extension_bases_that_are_no_calls_are_looked_up_as_a_in_the_two_bit_code() {
    let mut c = contig(&G[0..12]);
    let seen = RefCell::new(Vec::new());
    c.extend(b"N", b"", K, 0, 1, &|kmer| {
        seen.borrow_mut().push(kmer);
        None
    });
    // The first window is "N" + G[0..4] and encodes as "A" + G[0..4].
    let as_a = [&b"A"[..], &G[0..4]].concat();
    let want = crate::kmer::kmer_iter(&as_a, K).next().unwrap().0;
    assert_eq!(seen.borrow()[0], want);
    assert!(c.kmer_genes.iter().all(|g| *g == KmerGene::Neither));
}
