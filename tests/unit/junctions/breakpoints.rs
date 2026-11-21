//! Unit tests for `src/fusion_breakpoints.rs`.

use crate::fusion_breakpoints::{
    accumulate_breakpoint_record, compute_breakpoint_stats, seed_breakpoint_accumulators,
    BreakpointAccumulator, ClaimMap,
};
use crate::fusion_index::FusionIndex;
use crate::fusions::ReadHit;
use rust_htslib::bam::{self, record::Cigar, record::CigarString};
use std::collections::HashMap;

const K: usize = 23;
const LABEL: &str = "GENEA::GENEB";

fn index(chroms: [&str; 2]) -> FusionIndex {
    FusionIndex {
        kmer_to_gene: Default::default(),
        gene_names: vec!["GENEA".into(), "GENEB".into()],
        gene_chroms: chroms.iter().map(|c| c.to_string()).collect(),
        gene_strands: vec!['+', '+'],
        gene_tx_start: vec![0, 0],
        gene_tx_end: vec![500, 500],
        has_strand: true,
        unique_kmers: None,
        gene_unique_total: None,
        multi_copy_kmers: None,
    }
}

fn seeded(claims: &ClaimMap) -> HashMap<(String, usize), BreakpointAccumulator> {
    let labels: HashMap<(u32, u32), String> =
        [((0u32, 1u32), LABEL.to_string())].into_iter().collect();
    seed_breakpoint_accumulators(&labels, claims)
}

fn record(name: &[u8], tid: i32, pos: i64, cigar: Vec<Cigar>, seq_len: usize) -> bam::Record {
    let mut r = bam::Record::new();
    r.set(
        name,
        Some(&CigarString(cigar)),
        &vec![b'A'; seq_len],
        &vec![b'I'; seq_len],
    );
    r.set_tid(tid);
    r.set_pos(pos);
    r.set_flags(0);
    r
}

fn feed(
    acc: &mut HashMap<(String, usize), BreakpointAccumulator>,
    rec: &bam::Record,
    hits: Vec<(u64, u32, usize)>,
) {
    let names = vec!["chr1".to_string(), "chr2".to_string()];
    accumulate_breakpoint_record(
        acc,
        &ClaimMap::new(),
        LABEL,
        rec,
        &ReadHit::for_kmer_hits(hits),
        &names,
        K,
    );
}

#[test]
fn a_label_that_was_never_seeded_accumulates_nothing() {
    let mut acc: HashMap<(String, usize), BreakpointAccumulator> = HashMap::new();
    let rec = record(b"r", 0, 100, vec![Cigar::Match(50)], 50);
    feed(&mut acc, &rec, vec![(0, 0, 3)]);
    assert!(acc.is_empty());
}

#[test]
fn a_gene_without_an_annotated_chromosome_takes_the_modal_read_chromosome() {
    // Neither gene has a chromosome in the index, so the reads' alignments vote.
    let idx = index(["", "."]);
    let mut acc = seeded(&ClaimMap::new());
    let on = |tid| record(b"r", tid, 100, vec![Cigar::Match(50)], 50);
    // Gene A: two reads on chr2, one on chr1. Gene B: one read on each.
    feed(&mut acc, &on(1), vec![(0, 0, 3)]);
    feed(&mut acc, &on(1), vec![(0, 0, 3)]);
    feed(&mut acc, &on(0), vec![(0, 0, 3)]);
    feed(&mut acc, &on(0), vec![(0, 1, 3)]);
    feed(&mut acc, &on(1), vec![(0, 1, 3)]);
    let stats = compute_breakpoint_stats(&acc[&(LABEL.to_string(), 0)], &idx, Some(true));
    assert_eq!(stats.chrom_a, "chr2");
    // A tie breaks to the lexicographically smallest chromosome name.
    assert_eq!(stats.chrom_b, "chr1");
}

#[test]
fn an_annotated_chromosome_outranks_the_read_votes() {
    let idx = index(["chr1", "chr1"]);
    let mut acc = seeded(&ClaimMap::new());
    for _ in 0..3 {
        feed(
            &mut acc,
            &record(b"r", 1, 100, vec![Cigar::Match(50)], 50),
            vec![(0, 0, 3)],
        );
    }
    let stats = compute_breakpoint_stats(&acc[&(LABEL.to_string(), 0)], &idx, Some(true));
    assert_eq!(stats.chrom_a, "chr1");
}

#[test]
fn hard_clipped_bases_do_not_shift_a_spanning_reads_breakpoints() {
    // Same-chromosome pair, so the matched-span check applies as well.
    let idx = index(["chr1", "chr1"]);
    let hits = || vec![(0, 0, 5), (1, 1, 30)];
    // Gene A's k-mer block ends one k-mer from offset 5, so its junction is at offset 5 + 23 =
    // 28; gene B's block starts at offset 30.
    let plain = record(b"r", 0, 1_000, vec![Cigar::Match(60)], 60);
    let hard = record(
        b"r",
        0,
        1_000,
        vec![Cigar::HardClip(10), Cigar::Match(60)],
        60,
    );
    let mut stats = Vec::new();
    for rec in [&plain, &hard] {
        let mut acc = seeded(&ClaimMap::new());
        feed(&mut acc, rec, hits());
        stats.push(compute_breakpoint_stats(
            &acc[&(LABEL.to_string(), 0)],
            &idx,
            Some(true),
        ));
    }
    for s in &stats {
        assert_eq!((s.bp_a, s.bp_b), (Some(1_028.0), Some(1_030.0)));
        assert_eq!(s.n_spanning, 1);
    }
}

#[test]
fn reads_hitting_neither_partner_or_unmapped_cast_no_votes() {
    let idx = index(["chr1", "chr2"]);
    let mut acc = seeded(&ClaimMap::new());
    // k-mers of some other gene only.
    feed(
        &mut acc,
        &record(b"r1", 0, 100, vec![Cigar::Match(50)], 50),
        vec![(0, 9, 3)],
    );
    // Unmapped (tid -1) spanning and single-gene reads.
    feed(
        &mut acc,
        &record(b"r2", -1, -1, vec![], 50),
        vec![(0, 0, 3), (1, 1, 30)],
    );
    feed(
        &mut acc,
        &record(b"r3", -1, -1, vec![], 50),
        vec![(0, 0, 3)],
    );
    let stats = compute_breakpoint_stats(&acc[&(LABEL.to_string(), 0)], &idx, Some(true));
    assert_eq!(stats.n_spanning, 0);
    assert_eq!((stats.bp_a, stats.bp_b), (None, None));
    assert_eq!((stats.bp_a_n, stats.bp_b_n), (0, 0));
}
