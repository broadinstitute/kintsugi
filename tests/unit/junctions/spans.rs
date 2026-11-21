//! Unit tests for `src/fusion_junctions.rs`.

use crate::fusion_junctions::{
    fmt_homology, panel_unique_arms, spanning_molecules_detail, write_fusion_junction_calls,
    SpanTarget, Walls,
};
use crate::fusion_report::ReadMeta;
use std::collections::{HashMap, HashSet};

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

fn walls(a: Option<i64>, fa: Option<bool>, b: Option<i64>, fb: Option<bool>) -> Walls {
    Walls {
        a,
        fwd_a: fa,
        b,
        fwd_b: fb,
    }
}

#[test]
fn walls_within_the_tolerance_on_the_same_sides_are_one_junction() {
    let w = walls(Some(100), Some(true), Some(200), Some(false));
    let near = walls(Some(102), Some(true), Some(198), Some(false));
    let far = walls(Some(103), Some(true), Some(198), Some(false));
    let flipped = walls(Some(100), Some(true), Some(200), Some(true));
    assert!(w.same_junction(&near));
    assert!(!w.same_junction(&far));
    assert!(!w.same_junction(&flipped));
}

#[test]
fn walls_missing_a_gene_are_never_the_same_junction_but_can_disagree() {
    let w = walls(Some(100), Some(true), Some(200), Some(false));
    let only_a = walls(Some(100), Some(true), None, None);
    // Incomplete wall sets are decided on shared molecules, not here.
    assert!(!w.same_junction(&only_a));
    assert!(!only_a.same_junction(&w));
    assert!(!only_a.complete());
    // A wall both place agrees (no disagreement) ...
    assert!(!w.disagrees(&only_a));
    // ... and one both place more than the tolerance apart is a disagreement even when the other
    // wall is unknown to one side.
    let moved_a = walls(Some(110), Some(true), None, None);
    assert!(w.disagrees(&moved_a));
    let opposite_side = walls(Some(100), Some(false), None, None);
    assert!(w.disagrees(&opposite_side));
}

/// A contig of 40 bases of gene 0 then 40 of gene 1, with the index mapping each part's k-mers to
/// its gene.
fn two_gene_contig(k: usize) -> (Vec<u8>, HashMap<u64, u32>, Vec<u64>, Vec<u64>) {
    let a = dna(40, 11);
    let b = dna(40, 22);
    let mut map = HashMap::new();
    let mut a_kmers = Vec::new();
    let mut b_kmers = Vec::new();
    for (h, _) in crate::kmer::kmer_iter(&a, k) {
        map.insert(h, 0u32);
        a_kmers.push(h);
    }
    for (h, _) in crate::kmer::kmer_iter(&b, k) {
        map.insert(h, 1u32);
        b_kmers.push(h);
    }
    ([a, b].concat(), map, a_kmers, b_kmers)
}

#[test]
fn an_arm_is_panel_unique_only_when_all_its_index_kmers_are_multi_copy() {
    const K: usize = 15;
    let (contig, map, a_kmers, b_kmers) = two_gene_contig(K);
    let multi: crate::fusion_index::KmerSet = a_kmers.iter().copied().collect();
    // Every gene-0 k-mer is multi-copy; gene 1's are all genome-unique.
    assert_eq!(
        panel_unique_arms(&contig, K, &map, Some(&multi), (0, 1)),
        Some([true, false])
    );
    // The same call with the pair's genes the other way round flags the other slot.
    assert_eq!(
        panel_unique_arms(&contig, K, &map, Some(&multi), (1, 0)),
        Some([false, true])
    );
    // One genome-unique k-mer of gene 0 on the contig places it: the arm is no longer flagged.
    let mut some_unique = multi.clone();
    some_unique.remove(&a_kmers[3]);
    assert_eq!(
        panel_unique_arms(&contig, K, &map, Some(&some_unique), (0, 1)),
        Some([false, false])
    );
    // Both arms multi-copy.
    let both: crate::fusion_index::KmerSet = a_kmers.iter().chain(&b_kmers).copied().collect();
    assert_eq!(
        panel_unique_arms(&contig, K, &map, Some(&both), (0, 1)),
        Some([true, true])
    );
}

#[test]
fn panel_unique_arms_is_unknown_without_copy_counts_and_false_for_absent_arms() {
    const K: usize = 15;
    let (contig, map, a_kmers, _) = two_gene_contig(K);
    // No copy counts in the index: unknown, not false.
    assert_eq!(panel_unique_arms(&contig, K, &map, None, (0, 1)), None);
    let multi: crate::fusion_index::KmerSet = a_kmers.iter().copied().collect();
    // A contig carrying only gene 1 has no gene-0 k-mer, so gene 0 is not flagged.
    assert_eq!(
        panel_unique_arms(&contig[40..], K, &map, Some(&multi), (0, 1)),
        Some([false, false])
    );
    // A sequence shorter than k has no k-mers at all.
    assert_eq!(
        panel_unique_arms(&contig[..K - 1], K, &map, Some(&multi), (0, 1)),
        Some([false, false])
    );
}

fn read(name: &str, mate: u8, seq: Vec<u8>) -> ReadMeta {
    ReadMeta {
        seq,
        name: name.to_string(),
        xv: None,
        rx: None,
        mate,
        chrom: "chr1".to_string(),
        pos: 1,
        mapq: 60,
        flag: 0,
        cigar: "*".to_string(),
        mate_chrom: "*".to_string(),
        mate_pos: 0,
        tlen: 0,
        nm: None,
        sa: None,
        clip: Default::default(),
        fl: String::new(),
    }
}

#[test]
fn a_fragment_of_three_reads_does_not_span_as_a_straddling_pair() {
    // Reads lying wholly on either side of the junction at 699-700 of a 1,400-base contig.
    let contig = dna(1_400, 71);
    let target = SpanTarget::of(700, Some((699, 700)));
    let left = contig[450..600].to_vec();
    let right_rc = revcomp(&contig[750..900]);
    let mut reads = [
        read("pair", 1, left.clone()),
        read("pair", 2, right_rc.clone()),
        // The same two ends plus a second left read: no longer exactly two ends of one molecule.
        read("three", 1, left.clone()),
        read("three", 2, right_rc),
        read("three", 1, contig[480..630].to_vec()),
    ];
    reads.sort_by(|a, b| a.name.cmp(&b.name));
    let (mols, rows) = spanning_molecules_detail(&contig, target, reads.iter(), 23, 1_000);
    let names: Vec<&str> = mols.iter().map(|(n, _)| *n).collect();
    assert_eq!(names, ["pair"]);
    // All five reads placed; the detail rows say so.
    assert_eq!(rows.len(), 5);
    assert!(rows.iter().all(|r| r.placed));
}

#[test]
fn a_boundary_range_beyond_the_contig_has_a_length_but_no_spelled_bases() {
    use crate::fusions::anatomy::{Anatomy, Segment};
    let seg = |q_start: usize, q_end: usize| Segment {
        q_start,
        q_end,
        chrom: "chr1".into(),
        r_start: 0,
        r_end: (q_end - q_start) as i64,
        forward: true,
        gene: "G".into(),
        gene_idx: 0,
        dist_to_tx: 0,
        strand: '+',
        host: None,
        indels: Vec::new(),
        copies: 1,
    };
    let anatomy = Anatomy {
        segments: vec![seg(0, 12), seg(10, 30), seg(37, 50)],
        unplaced: vec![],
        complexity: vec![],
        linking: None,
        linking_reach: None,
        walled: vec![],
        join_ci: Vec::new(),
        k: 23,
    };
    // Boundary 1 shares contig bases 10..12, boundary 2 shares nothing. An 11-base contig holds
    // none of the first range. Pins the current output: `NA` where the bases cannot be read.
    let contig = b"acgtacgtacG";
    let frame = crate::fusions::frame::ContigFrame::stored(contig.len());
    assert_eq!(
        fmt_homology(Some(&anatomy), Some(contig), None, &frame),
        ("2,0".to_string(), "NA,.".to_string())
    );
    assert_eq!(
        fmt_homology(Some(&anatomy), None, None, &frame),
        ("2,0".to_string(), "NA,.".to_string())
    );
}

fn write_empty(path: &std::path::Path) -> anyhow::Result<()> {
    write_fusion_junction_calls(
        path,
        &[],
        &HashMap::new(),
        &HashMap::new(),
        &HashMap::new(),
        &HashMap::new(),
        2,
        None,
        &HashMap::new(),
        &HashMap::new(),
        &Default::default(),
        &Default::default(),
    )
}

#[test]
fn the_junction_calls_table_with_no_records_is_just_its_header() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("junctions.tsv");
    write_empty(&path).unwrap();
    let text = std::fs::read_to_string(&path).unwrap();
    assert_eq!(text.lines().count(), 1);
    let header: Vec<&str> = text.trim_end().split('\t').collect();
    assert_eq!(&header[..3], ["sample_id", "gene_a", "gene_b"]);
    assert_eq!(
        &header[header.len() - 3..],
        ["panel_unique_arm", "orientation", "five_prime_gene"]
    );
    // One column per name, none repeated.
    let unique: HashSet<&&str> = header.iter().collect();
    assert_eq!(unique.len(), header.len());
}

#[test]
fn the_junction_calls_table_names_the_file_it_could_not_create() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("missing_dir").join("junctions.tsv");
    let err = write_empty(&path).unwrap_err();
    assert!(
        format!("{err:#}").contains("failed to create fusion junction calls TSV"),
        "got {err:#}"
    );
    assert!(!path.exists());
}
