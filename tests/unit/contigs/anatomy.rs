//! Unit tests for `src/fusions/anatomy.rs`: decomposing a junction contig against the two genes'
//! reference windows, and the rules that read an anatomy (verdict, sense, chain, linking).

use std::collections::HashMap;

use crate::build_fusion_index::IndexedFasta;
use crate::fusion_index::FusionIndex;
use crate::fusion_report::{AlignStats, PairContigs, ReadMeta};
use crate::fusions::anatomy::{
    arm_ref_runs, decompose, decompose_all, sense_flip, Anatomy, GeneMap, LinkReach, Segment,
    NO_WALLS,
};

const K: usize = 23;
const PAD: usize = 500;

/// Deterministic pseudo-random bases (an LCG over ACGT); different seeds share no 23-mer in
/// practice at these lengths.
fn gen(seed: u64, n: usize) -> Vec<u8> {
    let mut s = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
    (0..n)
        .map(|_| {
            s = s
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            b"ACGT"[(s >> 33) as usize % 4]
        })
        .collect()
}

/// Writes a single-line FASTA and its `.fai` into `dir` and returns the FASTA path.
fn write_ref(dir: &std::path::Path, chroms: &[(&str, &[u8])]) -> std::path::PathBuf {
    let mut body = Vec::new();
    let mut fai = String::new();
    let mut offset = 0usize;
    for (name, seq) in chroms {
        let header = format!(">{name}\n");
        offset += header.len();
        body.extend_from_slice(header.as_bytes());
        body.extend_from_slice(seq);
        body.push(b'\n');
        fai.push_str(&format!(
            "{name}\t{len}\t{offset}\t{len}\t{width}\n",
            len = seq.len(),
            width = seq.len() + 1
        ));
        offset += seq.len() + 1;
    }
    let fa = dir.join("ref.fa");
    std::fs::write(&fa, body).unwrap();
    std::fs::write(dir.join("ref.fa.fai"), fai).unwrap();
    fa
}

/// Two '+' genes: GENEA on chr1 and GENEB on chr2, GENEB's transcript at `tx_b`.
fn index(tx_b: (i64, i64)) -> FusionIndex {
    FusionIndex {
        kmer_to_gene: Default::default(),
        gene_names: vec!["GENEA".to_string(), "GENEB".to_string()],
        gene_chroms: vec!["chr1".to_string(), "chr2".to_string()],
        gene_strands: vec!['+', '+'],
        gene_tx_start: vec![2000, tx_b.0],
        gene_tx_end: vec![3000, tx_b.1],
        has_strand: true,
        unique_kmers: None,
        gene_unique_total: None,
        multi_copy_kmers: None,
    }
}

fn segment(q: (usize, usize), chrom: &str, r_start: i64, forward: bool, strand: char) -> Segment {
    Segment {
        q_start: q.0,
        q_end: q.1,
        chrom: chrom.into(),
        r_start,
        r_end: r_start + (q.1 - q.0) as i64,
        forward,
        gene: "G".into(),
        gene_idx: 0,
        dist_to_tx: 0,
        strand,
        host: None,
        indels: Vec::new(),
        copies: 1,
    }
}

fn anatomy(segments: Vec<Segment>, unplaced: Vec<(usize, usize)>) -> Anatomy {
    Anatomy {
        segments,
        unplaced,
        complexity: Vec::new(),
        linking: None,
        linking_reach: None,
        walled: Vec::new(),
        join_ci: Vec::new(),
        k: K,
    }
}

/// Contig = 200 bases inside GENEA (chr1 2400..2600) then 200 bases of chr2 4500..4700, which
/// lies 1500 bases past GENEB's transcript (2000..3000), inside the padded window (pad 2500).
fn off_transcript_case() -> (tempfile::TempDir, std::path::PathBuf, Vec<u8>) {
    let (c1, c2) = (gen(11, 6000), gen(22, 6000));
    let dir = tempfile::tempdir().unwrap();
    let fa = write_ref(dir.path(), &[("chr1", &c1), ("chr2", &c2)]);
    let contig = [&c1[2400..2600], &c2[4500..4700]].concat();
    (dir, fa, contig)
}

fn gene_map(chrom: &str, genes: &[(usize, usize, &str, char)]) -> GeneMap {
    let mut m = GeneMap::new();
    m.insert(
        chrom.to_string(),
        genes
            .iter()
            .map(|&(s, e, n, st)| (s, e, n.to_string(), st))
            .collect(),
    );
    m
}

#[test]
fn an_off_transcript_segment_with_no_containing_annotation_gene_keeps_the_window_gene_and_strand() {
    let (_dir, fa, contig) = off_transcript_case();
    let mut fasta = IndexedFasta::open(&fa).unwrap();
    // The only annotated gene lies elsewhere on chr2.
    let genes = gene_map("chr2", &[(100, 200, "ELSEWHERE", '-')]);
    let a = decompose(
        &mut fasta,
        &index((2000, 3000)),
        0,
        1,
        &contig,
        K,
        2500,
        Some(&genes),
        NO_WALLS,
    )
    .unwrap();
    let b = &a.segments[1];
    // The segment starts at 4500, give or take the base or two where the wall walk finds the
    // preceding bases match both genes; its distance is measured from GENEB's transcript end.
    assert!((4495..=4500).contains(&b.r_start), "{}", b.r_start);
    assert_eq!(b.dist_to_tx, b.r_start - 3000);
    assert_eq!(b.host, None);
    assert_eq!(b.name(), "GENEB");
    assert_eq!(b.strand, '+', "the index's strand for the window gene");
}

#[test]
fn nested_annotation_genes_are_all_named_smallest_first_and_mixed_strands_are_unknown() {
    let (_dir, fa, contig) = off_transcript_case();
    let mut fasta = IndexedFasta::open(&fa).unwrap();
    // The segment's midpoint is chr2:4600. BIG contains it (+), SMALL nests inside BIG (-).
    let genes = gene_map(
        "chr2",
        &[(4000, 5000, "BIG", '+'), (4400, 4800, "SMALL", '-')],
    );
    let a = decompose(
        &mut fasta,
        &index((2000, 3000)),
        0,
        1,
        &contig,
        K,
        2500,
        Some(&genes),
        NO_WALLS,
    )
    .unwrap();
    let b = &a.segments[1];
    assert_eq!(b.host.as_deref(), Some("SMALL/BIG"));
    assert_eq!(b.name(), "SMALL/BIG");
    assert_eq!(b.strand, '.', "containing genes disagree on strand");
}

#[test]
fn nested_annotation_genes_on_one_strand_give_that_strand() {
    let (_dir, fa, contig) = off_transcript_case();
    let mut fasta = IndexedFasta::open(&fa).unwrap();
    let genes = gene_map(
        "chr2",
        &[(4000, 5000, "BIG", '-'), (4400, 4800, "SMALL", '-')],
    );
    let a = decompose(
        &mut fasta,
        &index((2000, 3000)),
        0,
        1,
        &contig,
        K,
        2500,
        Some(&genes),
        NO_WALLS,
    )
    .unwrap();
    let b = &a.segments[1];
    assert_eq!(b.host.as_deref(), Some("SMALL/BIG"));
    assert_eq!(b.strand, '-');
}

#[test]
fn an_annotation_gene_with_the_window_genes_name_adds_no_host_but_gives_its_strand() {
    let (_dir, fa, contig) = off_transcript_case();
    let mut fasta = IndexedFasta::open(&fa).unwrap();
    let genes = gene_map("chr2", &[(4000, 5000, "GENEB", '-')]);
    let a = decompose(
        &mut fasta,
        &index((2000, 3000)),
        0,
        1,
        &contig,
        K,
        2500,
        Some(&genes),
        NO_WALLS,
    )
    .unwrap();
    let b = &a.segments[1];
    assert_eq!(b.host, None, "the window gene already has that name");
    assert_eq!(b.strand, '-', "the annotation's strand is the one used");
}

#[test]
fn a_contig_shorter_than_k_has_no_anatomy_and_no_arm_runs() {
    let (_dir, fa, _) = off_transcript_case();
    let mut fasta = IndexedFasta::open(&fa).unwrap();
    let idx = index((2000, 3000));
    let short = gen(5, K - 1);
    assert!(decompose(&mut fasta, &idx, 0, 1, &short, K, PAD, None, NO_WALLS).is_none());
    assert!(arm_ref_runs(&mut fasta, &idx, 0, 1, &short, K, PAD, NO_WALLS).is_none());
    let all = decompose_all(
        &mut fasta,
        &idx,
        0,
        1,
        &[&short[..]],
        K,
        PAD,
        None,
        &[NO_WALLS],
    );
    assert_eq!(all.len(), 1);
    assert!(all[0].is_none());
}

#[test]
fn a_legacy_index_without_transcript_coordinates_gives_no_anatomy_for_any_contig() {
    let (c1, c2) = (gen(11, 6000), gen(22, 6000));
    let dir = tempfile::tempdir().unwrap();
    let fa = write_ref(dir.path(), &[("chr1", &c1), ("chr2", &c2)]);
    let mut idx = index((2000, 3000));
    idx.has_strand = false;
    let contig = [&c1[2400..2600], &c2[2500..2700]].concat();
    let mut fasta = IndexedFasta::open(&fa).unwrap();
    let all = decompose_all(
        &mut fasta,
        &idx,
        0,
        1,
        &[&contig[..], &contig[..]],
        K,
        PAD,
        None,
        &[NO_WALLS, NO_WALLS],
    );
    assert_eq!(all.len(), 2, "one entry per contig");
    assert!(all.iter().all(Option::is_none));
}

#[test]
fn decompose_all_gives_each_contig_the_anatomy_decompose_gives_it_alone() {
    let (c1, c2) = (gen(11, 6000), gen(22, 6000));
    let dir = tempfile::tempdir().unwrap();
    let fa = write_ref(dir.path(), &[("chr1", &c1), ("chr2", &c2)]);
    let idx = index((2000, 3000));
    let clean = [&c1[2400..2600], &c2[2500..2700]].concat();
    let reversed = crate::fusions::revcomp(&clean);
    let short = gen(5, K - 1);
    let mut fasta = IndexedFasta::open(&fa).unwrap();
    let all = decompose_all(
        &mut fasta,
        &idx,
        0,
        1,
        &[&clean[..], &short[..], &reversed[..]],
        K,
        PAD,
        None,
        &[NO_WALLS; 3],
    );
    assert_eq!(all.len(), 3);
    assert!(all[1].is_none(), "a contig under k bases has no anatomy");
    for (i, contig) in [(0, &clean), (2, &reversed)] {
        let alone = decompose(&mut fasta, &idx, 0, 1, contig, K, PAD, None, NO_WALLS).unwrap();
        let together = all[i].as_ref().unwrap();
        assert_eq!(together.chain(), alone.chain(), "contig {i}");
        assert_eq!(together.verdict(), alone.verdict(), "contig {i}");
        assert_eq!(together.detail(), alone.detail(), "contig {i}");
    }
    // The reverse-complemented contig is the same junction read from the other strand: the
    // chain is read in transcriptional sense either way.
    assert_eq!(
        all[2].as_ref().unwrap().chain().as_deref(),
        Some("GENEA::GENEB")
    );
}

#[test]
fn an_unmatched_end_of_25_bases_or_more_is_reported_and_a_shorter_one_is_not() {
    let (c1, c2) = (gen(11, 6000), gen(22, 6000));
    let dir = tempfile::tempdir().unwrap();
    let fa = write_ref(dir.path(), &[("chr1", &c1), ("chr2", &c2)]);
    let idx = index((2000, 3000));
    let junction = [&c1[2400..2600], &c2[2500..2700]].concat(); // 400 bases
    let mut fasta = IndexedFasta::open(&fa).unwrap();

    let long_tail = [&junction[..], &gen(91, 40)[..]].concat();
    let a = decompose(&mut fasta, &idx, 0, 1, &long_tail, K, PAD, None, NO_WALLS).unwrap();
    assert_eq!(a.unplaced, vec![(400, 440)]);
    assert!(a.complexity.iter().any(|r| r == "unplaced_end:40bp"));
    assert_eq!(a.verdict(), "complex");

    let long_head = [&gen(92, 30)[..], &junction[..]].concat();
    let a = decompose(&mut fasta, &idx, 0, 1, &long_head, K, PAD, None, NO_WALLS).unwrap();
    assert_eq!(a.unplaced, vec![(0, 30)]);
    assert!(a.complexity.iter().any(|r| r == "unplaced_end:30bp"));

    let short_tail = [&junction[..], &gen(93, 24)[..]].concat();
    let a = decompose(&mut fasta, &idx, 0, 1, &short_tail, K, PAD, None, NO_WALLS).unwrap();
    assert!(a.unplaced.is_empty(), "{:?}", a.unplaced);
    assert!(a.complexity.is_empty(), "{:?}", a.complexity);
    assert_eq!(a.verdict(), "simple");
}

#[test]
fn a_kmer_repeated_over_fifty_times_in_the_windows_does_not_seed_a_segment() {
    // GENEA's window holds 130 bases of poly-A, so the poly-A 23-mer occurs 108 times (more than
    // the 50 hits a seed may have). A contig stretch of poly-A therefore matches nothing, and is
    // an insertion between the two genes' matched stretches.
    let (mut c1, c2) = (gen(11, 6000), gen(22, 6000));
    c1[2600..2730].fill(b'A');
    let dir = tempfile::tempdir().unwrap();
    let fa = write_ref(dir.path(), &[("chr1", &c1), ("chr2", &c2)]);
    let idx = index((2000, 3000));
    let contig = [&c1[2400..2500], &[b'A'; 40][..], &c2[2500..2600]].concat();
    let mut fasta = IndexedFasta::open(&fa).unwrap();
    let a = decompose(&mut fasta, &idx, 0, 1, &contig, K, PAD, None, NO_WALLS).unwrap();
    assert_eq!(a.segments.len(), 2, "{:?}", a.segments);
    assert_eq!(a.segments[0].gene, "GENEA");
    assert_eq!(a.segments[1].gene, "GENEB");
    // The 40 inserted bases sit between the segments (the segment ends may move a base or two
    // where the next base happens to match).
    assert_eq!(a.unplaced.len(), 1, "{:?}", a.unplaced);
    let (lo, hi) = a.unplaced[0];
    assert!((38..=42).contains(&(hi - lo)), "{:?}", a.unplaced);
    assert!(a.complexity.iter().any(|r| r.starts_with("insertion:")));
}

#[test]
fn arm_runs_count_the_longest_unique_stretch_of_each_gene_and_skip_a_window_shorter_than_k() {
    let (c1, c2) = (gen(11, 6000), gen(22, 6000));
    let dir = tempfile::tempdir().unwrap();
    let fa = write_ref(dir.path(), &[("chr1", &c1), ("chr2", &c2)]);
    let contig = [&c1[2400..2600], &c2[2500..2700]].concat();
    let mut fasta = IndexedFasta::open(&fa).unwrap();
    // Both windows hold the stretch: 200 bases of each gene give 200 - 23 + 1 = 178 k-mers each.
    let both = arm_ref_runs(
        &mut fasta,
        &index((2000, 3000)),
        0,
        1,
        &contig,
        K,
        PAD,
        NO_WALLS,
    );
    assert_eq!(both, Some((178, 178)));
    // GENEB's transcript is 10 bases and the pad is 0: its window is shorter than k, holds no
    // k-mer, and its arm has no run; GENEA's is unchanged.
    let tiny_b = arm_ref_runs(
        &mut fasta,
        &index((2000, 2010)),
        0,
        1,
        &contig,
        K,
        0,
        NO_WALLS,
    );
    assert_eq!(tiny_b, Some((178, 0)));
}

#[test]
fn a_sibling_contig_that_fits_a_read_better_takes_it_from_the_linking_count() {
    let (c1, c2) = (gen(11, 6000), gen(22, 6000));
    let dir = tempfile::tempdir().unwrap();
    let fa = write_ref(dir.path(), &[("chr1", &c1), ("chr2", &c2)]);
    let idx = index((2000, 3000));
    // A, B, then A again: an insertion of 200 bases of GENEB into GENEA.
    let x: Vec<u8> = [&c1[2300..2600], &c2[2500..2700], &c1[2600..2900]].concat();
    let mut fasta = IndexedFasta::open(&fa).unwrap();
    let a = decompose(&mut fasta, &idx, 0, 1, &x, K, PAD, None, NO_WALLS).unwrap();
    let js = a.linked_junctions().expect("an A::B::A' contig");
    // A sibling that differs from x by a substitution every 40 bases between 270 and 470.
    let mut sibling = x.clone();
    for p in (270..=470).step_by(40) {
        sibling[p] = match x[p] {
            b'A' => b'C',
            b'C' => b'G',
            b'G' => b'T',
            _ => b'A',
        };
    }
    let read = |seq: &[u8]| ReadMeta {
        seq: seq.to_vec(),
        name: "frag".to_string(),
        xv: None,
        rx: None,
        mate: 1,
        chrom: "*".into(),
        pos: 0,
        mapq: 0,
        flag: 0,
        cigar: "*".into(),
        mate_chrom: "*".into(),
        mate_pos: 0,
        tlen: 0,
        nm: None,
        sa: None,
        fl: String::new(),
        clip: Default::default(),
    };
    let stats = AlignStats {
        n_reads: 80,
        n_bases: 10_000,
        n_mismatch: 10,
        rate: Some(0.001),
        ..AlignStats::default()
    };
    let count = |r: &ReadMeta, siblings: &PairContigs| {
        crate::fusions::anatomy::count_linking_fragments(
            js,
            0,
            &x,
            std::slice::from_ref(r),
            siblings,
            Some(&stats),
            K,
        )
    };
    // One read of 320 bases crossing both junctions.
    let own = read(&x[250..570]);
    let alone = PairContigs::new([(0usize, &x[..])], K);
    assert_eq!(
        count(&own, &alone),
        (1, 1),
        "a read of x links the two junctions"
    );
    // The sibling's read has 6 mismatches on x (implausible at rate 0.001) and none on the
    // sibling: it is the sibling's read, and counts for neither number.
    let variant = read(&sibling[250..570]);
    assert_eq!(
        count(&variant, &alone),
        (1, 1),
        "without the sibling it is x's read"
    );
    let both = PairContigs::new([(0usize, &x[..]), (1, &sibling[..])], K);
    assert_eq!(count(&variant, &both), (0, 0));
    assert_eq!(count(&own, &both), (1, 1), "a read of x stays x's");
    // A read of exactly k bases has one anchor k-mer, below the two the placement needs: it is
    // not placed on the contig by sequence, so it crosses nothing.
    let one_kmer = read(&x[290..290 + K]);
    assert_eq!(count(&one_kmer, &alone), (0, 0));
}

#[test]
fn the_sense_flip_follows_the_matched_bases_and_a_tie_follows_the_genome() {
    // Both segments read in their gene's sense: no flip.
    let fwd = segment((0, 100), "chr1", 500, true, '+');
    let rev_minus = segment((100, 200), "chr2", 900, false, '-');
    assert!(!sense_flip(&[fwd.clone(), rev_minus.clone()]));
    // Both antisense: more matched bases are antisense, so read the reverse complement.
    let anti_a = segment((0, 100), "chr1", 500, false, '+');
    let anti_b = segment((100, 200), "chr2", 900, true, '-');
    assert!(sense_flip(&[anti_a, anti_b]));
    // The longer piece decides: 150 sense bases against 50 antisense.
    let long_sense = segment((0, 150), "chr1", 500, true, '+');
    let short_anti = segment((150, 200), "chr2", 900, true, '-');
    assert!(!sense_flip(&[long_sense, short_anti]));
    // A tie (equal lengths, one sense and one antisense): the chain starts at the end that lies
    // at the lower (chromosome, start), so flip when the LAST segment is the lower one.
    let first_low = segment((0, 100), "chr1", 500, true, '+');
    let last_high = segment((100, 200), "chr2", 900, true, '-');
    assert!(!sense_flip(&[first_low.clone(), last_high.clone()]));
    assert!(sense_flip(&[last_high, first_low]));
    // Strandless genes score nothing, so the genome decides, on the start within a chromosome.
    let low = segment((0, 100), "chr1", 100, true, '.');
    let high = segment((100, 200), "chr1", 700, true, '.');
    assert!(!sense_flip(&[low.clone(), high.clone()]));
    assert!(sense_flip(&[high, low]));
    assert!(!sense_flip(&[]), "no segments, no flip");
}

#[test]
fn the_verdict_follows_the_segment_count_the_linking_result_and_the_reasons() {
    let s = |q| segment(q, "chr1", 0, true, '+');
    let mut one = anatomy(vec![s((0, 100))], vec![]);
    assert_eq!(one.verdict(), "undecomposed");
    assert_eq!(one.chain(), None, "no chain below two segments");
    one.linking = Some(0);
    assert_eq!(
        one.verdict(),
        "undecomposed",
        "too few segments beats linking"
    );

    let mut two = anatomy(vec![s((0, 100)), s((100, 200))], vec![]);
    assert_eq!(two.verdict(), "simple");
    two.complexity.push("inversion".into());
    assert_eq!(two.verdict(), "complex");
    // Zero linking fragments from a library that could have shown one: two junctions.
    let reach = |library| LinkReach {
        needed: 250,
        library,
        crossing: 3,
    };
    two.linking = Some(0);
    two.linking_reach = Some(reach(Some(250)));
    assert_eq!(two.verdict(), "reciprocal");
    // From a library that could not (or whose length is unknown): undetermined.
    two.linking_reach = Some(reach(Some(249)));
    assert_eq!(two.verdict(), "undetermined");
    two.linking_reach = Some(reach(None));
    assert_eq!(two.verdict(), "undetermined");
    // Some linking fragments leave the reasons to decide.
    two.linking = Some(2);
    assert_eq!(two.verdict(), "complex");
}

#[test]
fn zero_linking_fragments_say_what_they_were_weighed_against() {
    let s = |q| segment(q, "chr1", 0, true, '+');
    let mut a = anatomy(vec![s((0, 100)), s((100, 200)), s((200, 300))], vec![]);
    a.complexity.push("segments:3".into());
    a.resolve_linking(
        0,
        LinkReach {
            needed: 260,
            library: Some(300),
            crossing: 4,
        },
    );
    assert_eq!(
        a.complexity,
        vec![
            "linking_fragments:0",
            "junction_fragments:4",
            "linking_needs:260bp",
            "library_fragment:300bp"
        ],
        "segments:3 goes when the library could have shown a link"
    );
    let mut b = anatomy(vec![s((0, 100)), s((100, 200)), s((200, 300))], vec![]);
    b.complexity.push("segments:3".into());
    b.resolve_linking(
        0,
        LinkReach {
            needed: 260,
            library: None,
            crossing: 0,
        },
    );
    assert_eq!(
        b.complexity,
        vec![
            "segments:3",
            "linking_fragments:0",
            "junction_fragments:0",
            "linking_needs:260bp",
            "library_fragment:NA"
        ]
    );
    // With linking fragments only the count is recorded.
    let mut c = anatomy(vec![s((0, 100)), s((100, 200)), s((200, 300))], vec![]);
    c.complexity.push("segments:3".into());
    c.resolve_linking(
        5,
        LinkReach {
            needed: 260,
            library: Some(300),
            crossing: 5,
        },
    );
    assert_eq!(c.complexity, vec!["segments:3", "linking_fragments:5"]);
    assert_eq!(c.linking, Some(5));
}
