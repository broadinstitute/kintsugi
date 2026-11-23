//! Tests for `src/shared_kmers.rs`: the `shared-kmers` command.
use std::collections::BTreeMap;
use std::path::PathBuf;

use super::fixtures::*;
use crate::cli::SharedKmersArgs;

const K: usize = 11;

/// A genome in which gene GA (chr1, 0-based 50..150) and gene GB (chr1, 210..310) share a 40-base
/// core, GB holding its reverse complement, and chr2 carries one more copy of the core.
struct Pair {
    dir: tempfile::TempDir,
    fasta: PathBuf,
    gtf: PathBuf,
    ga: String,
    gb: String,
    chr1: String,
    chr2: String,
}

fn pair(core_in_b: impl Fn(&str) -> String) -> Pair {
    let dir = tempfile::tempdir().unwrap();
    let core = dna(2, 40);
    let ga = format!("{}{}{}", dna(1, 30), core, dna(3, 30));
    let gb = format!("{}{}{}", dna(4, 30), core_in_b(&core), dna(5, 30));
    let chr1 = format!("{}{}{}{}{}", dna(6, 50), ga, dna(7, 60), gb, dna(8, 50));
    let chr2 = format!("{}{}{}", dna(9, 30), core, dna(10, 30));
    let fasta = dir.path().join("ref.fa");
    write_fasta(&fasta, &[("chr1", &chr1), ("chr2", &chr2)]);
    let gtf = dir.path().join("genes.gtf");
    write_gtf(&gtf, &[("chr1", "GA", 51, 150), ("chr1", "GB", 211, 310)]);
    Pair {
        dir,
        fasta,
        gtf,
        ga,
        gb,
        chr1,
        chr2,
    }
}

fn exact_pair() -> Pair {
    pair(revcomp)
}

fn run(p: &Pair, extra: &[&str]) -> anyhow::Result<Vec<Vec<String>>> {
    static N: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
    let n = N.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    let out = p.dir.path().join(format!("out{n}.tsv"));
    let mut args = vec![
        "--gene-annotation",
        s(&p.gtf),
        "--fasta",
        s(&p.fasta),
        "--gene-a",
        "GA",
        "--gene-b",
        "GB",
        "--kmer-size",
        "11",
        "--output",
        s(&out),
    ];
    args.extend_from_slice(extra);
    let a: SharedKmersArgs = parse(&args);
    crate::shared_kmers::shared_kmers(&a)?;
    let text = std::fs::read_to_string(&out).unwrap();
    Ok(text
        .lines()
        .map(|l| l.split('\t').map(str::to_string).collect())
        .collect())
}

fn hamming(a: &str, b: &str) -> usize {
    a.bytes().zip(b.bytes()).filter(|(x, y)| x != y).count()
}

/// Reference matches: (a, b, dist) over every pair of canonical k-mers, sorted by (hash a, hash b).
fn expected_pairs(
    ka: &BTreeMap<String, usize>,
    kb: &BTreeMap<String, usize>,
    n: usize,
) -> Vec<(String, String, usize)> {
    let mut v = Vec::new();
    for a in ka.keys() {
        for b in kb.keys() {
            let d = if a == b {
                0
            } else {
                hamming(a, b).min(hamming(a, &revcomp(b)))
            };
            if d <= n {
                v.push((a.clone(), b.clone(), d));
            }
        }
    }
    v.sort_by_key(|(a, b, _)| (hash_of(a), hash_of(b)));
    v
}

fn offset_map(m: BTreeMap<String, usize>, by: usize) -> BTreeMap<String, usize> {
    m.into_iter().map(|(k, v)| (k, v + by)).collect()
}

const HEADER: [&str; 7] = [
    "kmer_seq_a",
    "chrom_a",
    "pos_a",
    "kmer_seq_b",
    "chrom_b",
    "pos_b",
    "ab_dist",
];

#[test]
fn exact_shared_kmers_are_the_canonical_intersection_with_first_positions() {
    let p = exact_pair();
    let rows = run(&p, &[]).unwrap();
    assert_eq!(rows[0], HEADER);
    let ka = offset_map(first_occurrences(&p.ga, K), 50);
    let kb = offset_map(first_occurrences(&p.gb, K), 210);
    let want = expected_pairs(&ka, &kb, 0);
    // The 40-base core gives 30 windows, each shared by both genes in opposite orientation.
    assert!(want.len() >= 30);
    let got: Vec<_> = rows[1..].to_vec();
    assert_eq!(got.len(), want.len());
    for (row, (a, b, d)) in got.iter().zip(&want) {
        assert_eq!(
            row,
            &vec![
                a.clone(),
                "chr1".to_string(),
                ka[a].to_string(),
                b.clone(),
                "chr1".to_string(),
                kb[b].to_string(),
                d.to_string()
            ]
        );
    }
}

#[test]
fn rows_are_ordered_by_the_hash_of_gene_a_kmer() {
    let p = exact_pair();
    let rows = run(&p, &[]).unwrap();
    let hashes: Vec<i64> = rows[1..].iter().map(|r| hash_of(&r[0])).collect();
    let mut sorted = hashes.clone();
    sorted.sort();
    assert_eq!(hashes, sorted);
}

#[test]
fn edit_distance_pairs_near_identical_kmers_with_their_distance() {
    // GB's copy of the core carries one substitution in the middle (core position 20).
    let p = pair(|core| {
        let mut c: Vec<u8> = core.bytes().collect();
        c[20] = if c[20] == b'A' { b'C' } else { b'A' };
        String::from_utf8(c).unwrap()
    });
    let ka = offset_map(first_occurrences(&p.ga, K), 50);
    let kb = offset_map(first_occurrences(&p.gb, K), 210);

    let exact = run(&p, &[]).unwrap();
    let want0 = expected_pairs(&ka, &kb, 0);
    assert_eq!(exact.len() - 1, want0.len());
    // 40-base core, substitution at 20: windows starting 0..=9 and 21..=29 are untouched.
    assert!(want0.len() >= 19);

    let near = run(&p, &["--edit-distance", "1"]).unwrap();
    let want1 = expected_pairs(&ka, &kb, 1);
    assert!(want1.len() > want0.len());
    assert_eq!(near.len() - 1, want1.len());
    for (row, (a, b, d)) in near[1..].iter().zip(&want1) {
        assert_eq!(row[0], *a);
        assert_eq!(row[3], *b);
        assert_eq!(row[6], d.to_string());
    }
    assert!(near[1..].iter().any(|r| r[6] == "1"));
}

#[test]
fn check_reference_adds_genome_wide_copy_counts() {
    let p = exact_pair();
    let rows = run(&p, &["--check-reference"]).unwrap();
    let mut header: Vec<&str> = HEADER.to_vec();
    header.extend(["ref_copies_a", "ref_copies_b"]);
    assert_eq!(rows[0], header);
    let count = |canon: &str| -> usize {
        [&p.chr1, &p.chr2]
            .iter()
            .map(|c| {
                (0..=c.len() - K)
                    .filter(|&i| canonical(&c[i..i + K]) == canon)
                    .count()
            })
            .sum()
    };
    assert!(rows.len() > 30);
    for r in &rows[1..] {
        assert_eq!(r[7], count(&r[0]).to_string());
        assert_eq!(r[8], count(&r[3]).to_string());
    }
    // A core k-mer sits in GA, in GB (reverse complemented) and on chr2.
    assert!(rows[1..].iter().any(|r| r[7] == "3"));
}

#[test]
fn index_columns_flag_which_kmers_the_index_holds() {
    let p = pair(|core| {
        let mut c: Vec<u8> = core.bytes().collect();
        c[20] = if c[20] == b'A' { b'C' } else { b'A' };
        String::from_utf8(c).unwrap()
    });
    let idx = build_index(p.dir.path(), &p.fasta, &p.gtf, K as u8);
    let rows = run(&p, &["--edit-distance", "1", "--index", s(&idx)]).unwrap();
    let mut header: Vec<&str> = HEADER.to_vec();
    header.extend(["in_index_a", "in_index_b"]);
    assert_eq!(rows[0], header);
    let ka = first_occurrences(&p.ga, K);
    let kb = first_occurrences(&p.gb, K);
    let mut saw_true = false;
    let mut saw_false = false;
    for r in &rows[1..] {
        // The index drops k-mers that occur in both genes; an exclusive k-mer stays.
        let a_in = !kb.contains_key(&r[0]);
        let b_in = !ka.contains_key(&r[3]);
        assert_eq!(r[7], a_in.to_string(), "row {r:?}");
        assert_eq!(r[8], b_in.to_string(), "row {r:?}");
        saw_true |= a_in;
        saw_false |= !a_in;
    }
    assert!(saw_true && saw_false);
}

#[test]
fn index_built_at_another_kmer_size_is_refused() {
    let p = exact_pair();
    let idx = build_index(p.dir.path(), &p.fasta, &p.gtf, 13);
    let err = run(&p, &["--index", s(&idx)]).unwrap_err();
    assert!(format!("{err:#}").contains("does not match the index"));
}

#[test]
fn a_gene_with_bodies_on_two_contigs_unions_their_kmers() {
    let dir = tempfile::tempdir().unwrap();
    let extra = dna(21, 60);
    let ga1 = dna(22, 80);
    let gb = format!("{}{}{}", dna(23, 20), revcomp(&extra[10..50]), dna(24, 20));
    let chr1 = format!("{}{}{}{}", dna(25, 20), ga1, dna(26, 20), gb);
    let fasta = dir.path().join("ref.fa");
    write_fasta(&fasta, &[("chr1", &chr1), ("chr2", &extra)]);
    let gtf = dir.path().join("genes.gtf");
    write_gtf(
        &gtf,
        &[
            ("chr1", "GA", 21, 100),
            ("chr2", "GA", 1, 60),
            ("chr1", "GB", 121, 200),
        ],
    );
    let p = Pair {
        dir,
        fasta,
        gtf,
        ga: ga1,
        gb,
        chr1,
        chr2: extra.clone(),
    };
    let rows = run(&p, &[]).unwrap();
    // The 40-base stretch extra[10..50] is GB's only link to GA, through GA's chr2 body.
    let want = first_occurrences(&extra[10..50], K);
    assert!(rows.len() > want.len());
    let from_chr2: Vec<_> = rows[1..].iter().filter(|r| r[1] == "chr2").collect();
    assert_eq!(from_chr2.len(), want.len());
    let ka2 = first_occurrences(&extra, K);
    for r in from_chr2 {
        assert!(want.contains_key(&r[0]));
        assert_eq!(r[2], ka2[&r[0]].to_string());
    }
}

#[test]
fn kmer_size_outside_one_to_thirty_one_is_refused() {
    let p = exact_pair();
    for k in ["0", "32"] {
        let a: SharedKmersArgs = parse(&[
            "--gene-annotation",
            s(&p.gtf),
            "--fasta",
            s(&p.fasta),
            "--gene-a",
            "GA",
            "--gene-b",
            "GB",
            "--kmer-size",
            k,
        ]);
        let err = crate::shared_kmers::shared_kmers(&a).unwrap_err();
        assert!(err
            .to_string()
            .contains("kmer-size must be between 1 and 31"));
    }
}

#[test]
fn an_unknown_gene_is_named_in_the_error() {
    let p = exact_pair();
    for (ga, gb, missing) in [("NOPE", "GB", "NOPE"), ("GA", "ABSENT", "ABSENT")] {
        let a: SharedKmersArgs = parse(&[
            "--gene-annotation",
            s(&p.gtf),
            "--fasta",
            s(&p.fasta),
            "--gene-a",
            ga,
            "--gene-b",
            gb,
            "--kmer-size",
            "11",
        ]);
        let err = crate::shared_kmers::shared_kmers(&a).unwrap_err();
        let msg = err.to_string();
        assert!(
            msg.contains(&format!("gene '{missing}' not found")),
            "{msg}"
        );
    }
}

#[test]
fn a_fasta_without_its_fai_is_refused() {
    let p = exact_pair();
    std::fs::remove_file(format!("{}.fai", p.fasta.display())).unwrap();
    let err = run(&p, &[]).unwrap_err();
    assert!(format!("{err:#}").contains("FASTA index"));
}
