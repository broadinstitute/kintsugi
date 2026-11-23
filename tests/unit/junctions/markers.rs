//! Unit tests for `src/fusion_markers.rs`.

use crate::fusion_markers::{label_fragment, markers, Label};
use crate::reference_kmers::{Builder, ReferenceKmers};

const K: usize = 23;

fn dna(n: usize, mut x: u64) -> Vec<u8> {
    (0..n)
        .map(|_| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            b"ACGT"[(x >> 33) as usize % 4]
        })
        .collect()
}

/// A reference filter over `genome`'s k-mers.
fn filter(genome: &[u8]) -> ReferenceKmers {
    let b = Builder::new(K as u8, 8_000, 24);
    let mut n = 0u64;
    for (kmer, _) in crate::kmer::kmer_iter(genome, K) {
        b.insert(kmer);
        n += 1;
    }
    b.finish(n)
}

/// A contig of reference sequence with a 40-base stretch found in no genome spliced in at the
/// returned offset.
fn contig_with_private_stretch() -> (Vec<u8>, ReferenceKmers, usize) {
    let genome = dna(3_000, 99);
    let rk = filter(&genome);
    let mut contig = genome[0..300].to_vec();
    let at = contig.len();
    contig.extend_from_slice(&dna(40, 777));
    contig.extend_from_slice(&genome[300..600]);
    (contig, rk, at)
}

#[test]
fn a_read_shorter_than_a_marker_window_never_observed_it_so_is_unknown() {
    let (contig, rk, at) = contig_with_private_stretch();
    let m = markers(&contig, K, &rk);
    assert!(!m.is_empty());
    // 20 bases of reference sequence, placed over the junction on paper, but too short to hold
    // any 23-base marker window: no base to compare, so no disagreement.
    let genome = dna(3_000, 99);
    let short = &genome[1_000..1_020];
    let placed = Some(((at - 40) as i64, (at + 40) as i64));
    assert_eq!(label_fragment(&[short], &[placed], K, &m), Label::Unknown);
}

#[test]
fn a_fragment_is_foreign_when_only_one_of_its_mates_observed_a_marker_and_disagreed() {
    let (contig, rk, at) = contig_with_private_stretch();
    let m = markers(&contig, K, &rk);
    let genome = dna(3_000, 99);
    let arm = &contig[0..60];
    let across = &genome[1_000..1_060];
    let arm_placed = Some((0, 60));
    let across_placed = Some(((at - 40) as i64, (at + 40) as i64));
    // One mate on the arm (no opinion), one across the markers carrying other sequence.
    assert_eq!(
        label_fragment(&[arm, across], &[arm_placed, across_placed], K, &m),
        Label::Foreign
    );
    // An unplaced second mate cannot disagree, whatever it holds.
    assert_eq!(label_fragment(&[across], &[None], K, &m), Label::Unknown);
}
