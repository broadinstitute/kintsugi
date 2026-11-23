//! Unit tests for `src/fusions/frame.rs`: the frame a junction contig is written in.

use crate::fusion_assembly::KmerGene::{Neither as N, A, B};
use crate::fusions::frame::ContigFrame;

#[test]
fn a_flipped_junction_with_no_gene_a_block_falls_back_to_the_boundary_mirror() {
    // A stored contig of 7 bases (k = 5, so 3 k-mer labels) that is all gene B, junction at 0:
    // no bases lie left of the boundary in the stored frame, so all 7 do once it is flipped.
    let f = ContigFrame::new(Some(false), 7);
    assert_eq!(f.junction(&[B, B, B], 0), 7);
    assert_eq!(f.junction(&[B, B, B], 0), f.boundary(0));
}

#[test]
fn a_junction_offset_past_the_labels_is_read_from_the_last_gene_a_kmer() {
    // Three gene-A k-mers (stored starts 0, 1, 2) in a contig of 7 bases, k = 5. Flipped, the
    // right-hand gene is A and its first written k-mer is the mirror of the stored k-mer at 2,
    // which starts at 7 - 5 - 2 = 0 in the written contig.
    let f = ContigFrame::new(Some(false), 7);
    assert_eq!(f.junction(&[A, A, A], 10), 0);
    assert_eq!(f.junction(&[A, A, A], 3), 0);
}

#[test]
fn an_unflipped_or_undetermined_frame_returns_the_stored_junction_offset() {
    for frame in [
        ContigFrame::new(Some(true), 7),
        ContigFrame::new(None, 7),
        ContigFrame::stored(7),
    ] {
        assert_eq!(frame.junction(&[A, N, B], 2), 2);
    }
}

#[test]
fn the_stored_frame_claims_no_five_prime_gene_and_is_never_flipped() {
    let f = ContigFrame::stored(12);
    assert!(!f.flipped());
    assert_eq!(f.orientation(), "index");
    assert_eq!(f.five_prime_gene(), None);
    assert_eq!(f.seq(b"ACGTTT"), b"ACGTTT".to_vec());
    assert!(f.strand(true) && !f.strand(false));
}

#[test]
fn a_flipped_frame_reverses_the_strand_and_reads_the_complement() {
    let f = ContigFrame::new(Some(false), 6);
    assert_eq!(
        f.seq(b"AACGTT"),
        b"AACGTT".to_vec(),
        "a reverse-complement palindrome"
    );
    assert_eq!(f.seq(b"AAAAGC"), b"GCTTTT".to_vec());
    assert!(!f.strand(true) && f.strand(false));
}
