//! Unit tests for `src/fusions/pairs.rs`: gene assignment and gene-pair formation.
use crate::fusion_index::FusionIndex;
use crate::fusions::{
    assign_gene, fragment_top_pair, read_coherence, read_unique_anchored, ReadHit,
};
use crate::kmer::kmer_iter;
use std::collections::{HashMap, HashSet};

const K: usize = 11;
const A: &str = "GCTAAAGACAATTACATAACATACACGTCAGCACGAAACT";
const B: &str = "TGTTGGCCCAGTGTGAATCGCTTAAGGGTTAAGTAAGTGT";
const C: &str = "GATGCATACGCCTTTACTTGCTGTGTCCACCCCATCGGAC";

/// An index over the three 40-base sequences above (genes 0, 1, 2), k = 11. The test
/// sequences share no canonical 11-mer, which `index()` asserts.
fn index() -> FusionIndex {
    let mut map: crate::fusion_index::KmerMap<u32> = Default::default();
    for (gene, seq) in [A, B, C].iter().enumerate() {
        for (kmer, _) in kmer_iter(seq.as_bytes(), K) {
            assert!(
                map.insert(kmer, gene as u32).is_none(),
                "test sequences must not share a k-mer"
            );
        }
    }
    FusionIndex {
        kmer_to_gene: map,
        gene_names: vec!["GENEA".into(), "GENEB".into(), "GENEC".into()],
        gene_chroms: vec!["chr1".into(), "chr2".into(), "chr3".into()],
        gene_strands: vec!['+', '+', '+'],
        gene_tx_start: vec![0, 0, 0],
        gene_tx_end: vec![40, 40, 40],
        has_strand: true,
        unique_kmers: None,
        gene_unique_total: None,
        multi_copy_kmers: None,
    }
}

/// Concatenate `seq[a..b]` slices of the three genes into one read.
fn read(parts: &[(&str, usize, usize)]) -> Vec<u8> {
    parts
        .iter()
        .flat_map(|(s, a, b)| s.as_bytes()[*a..*b].to_vec())
        .collect()
}

fn hit(parts: &[(&str, usize, usize)]) -> ReadHit {
    assign_gene(&read(parts), &index(), K, 1, false).expect("read should be assigned")
}

#[test]
fn a_read_from_one_gene_has_no_second_gene_and_no_pair_on_its_own() {
    let rh = hit(&[(A, 0, 30)]);
    assert_eq!(fragment_top_pair(&[rh]), None);
}

#[test]
fn a_read_with_no_matching_kmer_is_not_assigned() {
    let junk = b"ACACACACACACACACACACACAC";
    assert!(assign_gene(junk, &index(), K, 1, false).is_none());
}

#[test]
fn a_read_shorter_than_k_is_not_assigned() {
    assert!(assign_gene(&A.as_bytes()[..K - 1], &index(), K, 1, false).is_none());
}

#[test]
fn min_hits_gates_on_the_winning_genes_kmer_count() {
    // A[0..20] holds 10 eleven-mers, all gene 0.
    let seq = read(&[(A, 0, 20)]);
    assert!(assign_gene(&seq, &index(), K, 10, false).is_some());
    assert!(assign_gene(&seq, &index(), K, 11, false).is_none());
}

#[test]
fn the_winner_is_the_gene_with_more_kmers_even_when_it_has_the_higher_index() {
    // 20 windows of B and 5 of A: the read is a B read whose second gene is A.
    let rh = hit(&[(B, 0, 30), (A, 0, 15)]);
    // Primary votes name only gene 1; the supplemental round adds gene 0 as the partner.
    assert_eq!(fragment_top_pair(&[rh]), Some((0, 1)));
}

#[test]
fn collect_detail_keeps_every_matching_kmer_with_its_gene_and_position() {
    let seq = read(&[(A, 0, 20), (B, 10, 30)]);
    let rh = assign_gene(&seq, &index(), K, 1, true).unwrap();
    // Windows 0..=9 lie inside the A part, 20..=29 inside the B part; the ten between
    // them straddle the join.
    let mut seen: Vec<(u32, usize)> = rh.kmer_hits.iter().map(|&(_, g, p)| (g, p)).collect();
    seen.sort();
    let mut want: Vec<(u32, usize)> = (0..10).map(|p| (0, p)).collect();
    want.extend((20..30).map(|p| (1, p)));
    assert_eq!(seen, want);
    // The stored k-mer is the canonical one the index is keyed by.
    for (kmer, g, _) in &rh.kmer_hits {
        assert_eq!(index().kmer_to_gene[kmer], *g);
    }
}

#[test]
fn without_collect_detail_no_kmer_hits_are_kept() {
    let rh = hit(&[(A, 0, 20), (B, 10, 30)]);
    assert!(rh.kmer_hits.is_empty());
}

#[test]
fn a_new_read_hit_has_family_size_one() {
    assert_eq!(hit(&[(A, 0, 30)]).family, 1);
}

#[test]
fn a_reverse_complemented_read_is_assigned_to_the_same_gene() {
    let fwd = read(&[(A, 0, 20), (B, 10, 30)]);
    let rc: Vec<u8> = fwd
        .iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            _ => b'A',
        })
        .collect();
    let rh = assign_gene(&rc, &index(), K, 1, false).unwrap();
    assert_eq!(fragment_top_pair(&[rh]), Some((0, 1)));
}

#[test]
fn a_pair_is_normalised_to_ascending_gene_index_and_ties_go_to_the_lower_index() {
    // Gene 2 gets two votes, genes 0 and 1 one each: the second slot is the tie between
    // 0 and 1, which the lower index wins, and the pair is written (0, 2).
    let hits = [
        hit(&[(C, 0, 30)]),
        hit(&[(C, 5, 35)]),
        hit(&[(A, 0, 30)]),
        hit(&[(B, 0, 30)]),
    ];
    assert_eq!(fragment_top_pair(&hits), Some((0, 2)));
}

#[test]
fn the_most_voted_two_genes_form_the_pair() {
    let hits = [
        hit(&[(B, 0, 30)]),
        hit(&[(B, 5, 35)]),
        hit(&[(C, 0, 30)]),
        hit(&[(A, 0, 30)]),
        hit(&[(A, 5, 35)]),
        hit(&[(A, 3, 33)]),
    ];
    // Votes: A 3, B 2, C 1.
    assert_eq!(fragment_top_pair(&hits), Some((0, 1)));
}

#[test]
fn no_read_hits_give_no_pair() {
    assert_eq!(fragment_top_pair(&[]), None);
}

#[test]
fn the_supplemental_partner_is_chosen_by_total_second_gene_kmers() {
    // Both reads are primarily gene 0.
    // Read 1: 20 A windows, 5 B windows. Read 2: 15 A windows, 10 C windows.
    // Partner evidence: gene 1 has 5 k-mers, gene 2 has 10.
    let hits = [
        hit(&[(A, 0, 30), (B, 0, 15)]),
        hit(&[(A, 0, 25), (C, 0, 20)]),
    ];
    assert_eq!(fragment_top_pair(&hits), Some((0, 2)));
}

#[test]
fn equal_supplemental_evidence_goes_to_the_lower_gene_index() {
    // Each read: 20 A windows plus 5 windows of a second gene.
    let hits = [
        hit(&[(A, 0, 30), (C, 0, 15)]),
        hit(&[(A, 0, 30), (B, 0, 15)]),
    ];
    assert_eq!(fragment_top_pair(&hits), Some((0, 1)));
}

#[test]
fn a_junction_read_is_spanning_and_coherent_for_its_pair_in_either_argument_order() {
    // A block at windows 0..=9, B block at windows 20..=29; the A block ends at 9 + 11 = 20,
    // exactly where the B block begins, so the blocks do not overlap.
    let rh = hit(&[(A, 0, 20), (B, 10, 30)]);
    assert_eq!(read_coherence(&rh, 0, 1, K, 3), (true, true));
    assert_eq!(read_coherence(&rh, 1, 0, K, 3), (true, true));
}

#[test]
fn a_b_then_a_read_is_coherent_when_the_b_block_ends_before_the_a_block_begins() {
    let rh = hit(&[(B, 0, 20), (A, 10, 30)]);
    assert_eq!(read_coherence(&rh, 0, 1, K, 3), (true, true));
}

#[test]
fn interleaved_blocks_are_spanning_but_not_coherent() {
    // A (windows 0..=4), B (15..=19), then A again (30..=34): the gene-0 block
    // [0, 45) contains the gene-1 block [15, 30), a homology-like layout.
    let rh = hit(&[(A, 0, 15), (B, 0, 15), (A, 15, 30)]);
    assert_eq!(read_coherence(&rh, 0, 1, K, 3), (true, false));
}

#[test]
fn a_short_anchor_on_either_side_makes_a_spanning_read_not_coherent() {
    // 10 gene-0 windows and 5 gene-1 windows.
    let rh = hit(&[(A, 0, 20), (B, 0, 15)]);
    assert_eq!(read_coherence(&rh, 0, 1, K, 5), (true, true));
    assert_eq!(read_coherence(&rh, 0, 1, K, 6), (true, false));
}

#[test]
fn a_read_of_one_gene_is_not_spanning() {
    let rh = hit(&[(A, 0, 30)]);
    assert_eq!(read_coherence(&rh, 0, 1, K, 1), (false, false));
    // The same read asked about a pair that does not contain its gene.
    assert_eq!(read_coherence(&rh, 1, 2, K, 1), (false, false));
}

#[test]
fn a_read_of_the_second_pair_gene_alone_is_not_spanning() {
    let rh = hit(&[(B, 0, 30)]);
    assert_eq!(read_coherence(&rh, 0, 1, K, 1), (false, false));
}

#[test]
fn a_read_whose_second_gene_is_not_the_asked_partner_is_not_spanning() {
    // Gene 0 primary with gene 1 secondary: not a (0, 2) or (2, 0) read.
    let rh = hit(&[(A, 0, 30), (B, 0, 15)]);
    assert_eq!(read_coherence(&rh, 0, 2, K, 1), (false, false));
    // Gene 1 as the asked primary with a different partner.
    let rh = hit(&[(B, 0, 30), (A, 0, 15)]);
    assert_eq!(read_coherence(&rh, 1, 2, K, 1), (false, false));
    assert_eq!(read_coherence(&rh, 2, 1, K, 1), (false, false));
}

fn unique_index(unique: &[&str]) -> FusionIndex {
    let mut idx = index();
    let mut set = crate::fusion_index::KmerSet::default();
    for s in unique {
        for (kmer, _) in kmer_iter(s.as_bytes(), K) {
            set.insert(kmer);
        }
    }
    idx.unique_kmers = Some(set);
    idx
}

#[test]
fn unique_anchoring_counts_genome_unique_kmers_of_the_named_gene() {
    // Only gene 0's k-mers are genome-unique.
    let idx = unique_index(&[A]);
    let seq = read(&[(A, 0, 20), (B, 10, 30)]);
    let rh = assign_gene(&seq, &idx, K, 1, false).unwrap();
    assert!(read_unique_anchored(&rh, 0));
    assert!(!read_unique_anchored(&rh, 1));
    // A gene on neither side of the read.
    assert!(!read_unique_anchored(&rh, 2));
}

#[test]
fn unique_anchoring_reads_the_second_gene_counts_when_the_anchor_is_the_second_gene() {
    let idx = unique_index(&[B]);
    let seq = read(&[(A, 0, 20), (B, 10, 30)]);
    let rh = assign_gene(&seq, &idx, K, 1, false).unwrap();
    assert!(!read_unique_anchored(&rh, 0));
    assert!(read_unique_anchored(&rh, 1));
}

#[test]
fn without_a_unique_set_no_read_is_unique_anchored() {
    let rh = hit(&[(A, 0, 20), (B, 10, 30)]);
    assert!(!read_unique_anchored(&rh, 0));
    assert!(!read_unique_anchored(&rh, 1));
}
