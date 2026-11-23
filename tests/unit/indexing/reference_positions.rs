//! Unit tests for `src/reference_positions.rs`: the sampling rule, the lookup of positions, the
//! loader's refusals and the `build-reference-positions` command.

use std::path::{Path, PathBuf};

use duckdb::Connection;

use super::fixtures::{dna, write_fasta};
use crate::cli::BuildReferencePositionsArgs;
use crate::kmer::kmer_iter_stranded;
use crate::reference_kmers::mix;
use crate::reference_positions::{build, sampled, Hit, ReferencePositions, DEFAULT_SAMPLE_MOD};

fn args(fa: &Path, out: &Path, k: u8, sample_mod: u32) -> BuildReferencePositionsArgs {
    BuildReferencePositionsArgs {
        fasta: fa.to_path_buf(),
        output: out.to_path_buf(),
        kmer_size: k,
        sample_mod,
        threads: 2,
    }
}

fn build_one(dir: &Path, seqs: &[(&str, &[u8])], k: u8, sample_mod: u32) -> PathBuf {
    let fa = write_fasta(dir, "ref.fa", seqs, 60);
    let out = dir.join("pos.duckdb");
    build(&args(&fa, &out, k, sample_mod)).unwrap();
    out
}

fn edit(path: &Path, sql: &str) {
    Connection::open(path).unwrap().execute_batch(sql).unwrap();
}

#[test]
fn the_default_stride_is_four() {
    assert_eq!(DEFAULT_SAMPLE_MOD, 4);
}

#[test]
fn a_stride_of_zero_or_one_samples_every_k_mer() {
    for h in [0u64, 1, 99, u64::MAX] {
        assert!(sampled(h, 0));
        assert!(sampled(h, 1));
    }
}

#[test]
fn a_larger_stride_samples_the_hashes_whose_mix_is_a_multiple_of_it() {
    for h in 0..200u64 {
        assert_eq!(sampled(h, 4), mix(h).is_multiple_of(4), "{h}");
        assert_eq!(sampled(h, 7), mix(h).is_multiple_of(7), "{h}");
    }
    // A quarter of the hashes are kept at stride 4, give or take.
    let kept = (0..4000u64).filter(|&h| sampled(h, 4)).count();
    assert!((800..1200).contains(&kept), "{kept}");
}

#[test]
fn hits_compare_by_all_three_fields() {
    let a = Hit {
        chrom_id: 1,
        pos: 5,
        fwd: true,
    };
    assert_eq!(
        a,
        Hit {
            chrom_id: 1,
            pos: 5,
            fwd: true
        }
    );
    assert_ne!(
        a,
        Hit {
            chrom_id: 1,
            pos: 5,
            fwd: false
        }
    );
    assert_ne!(
        a,
        Hit {
            chrom_id: 2,
            pos: 5,
            fwd: true
        }
    );
    assert_ne!(
        a,
        Hit {
            chrom_id: 1,
            pos: 6,
            fwd: true
        }
    );
}

#[test]
fn build_refuses_a_k_outside_one_to_thirty_one_before_reading_the_fasta() {
    let dir = tempfile::tempdir().unwrap();
    let out = dir.path().join("o.duckdb");
    for k in [0u8, 33] {
        // 33 is odd and out of range; 0 is even and out of range: the range check comes first.
        let e = build(&args(&dir.path().join("missing.fa"), &out, k, 1))
            .unwrap_err()
            .to_string();
        assert!(e.contains("--kmer-size must be 1..=31"), "{k}: {e}");
    }
}

#[test]
fn build_refuses_a_zero_sample_stride() {
    let dir = tempfile::tempdir().unwrap();
    let fa = write_fasta(dir.path(), "r.fa", &[("chr1", &dna(1, 100))], 60);
    let e = build(&args(&fa, &dir.path().join("o.duckdb"), 23, 0))
        .unwrap_err()
        .to_string();
    assert!(e.contains("--sample-mod must be >= 1"), "{e}");
}

#[test]
fn build_refuses_a_missing_fasta_by_name() {
    let dir = tempfile::tempdir().unwrap();
    let e = format!(
        "{:#}",
        build(&args(
            &dir.path().join("nope.fa"),
            &dir.path().join("o.duckdb"),
            23,
            1
        ))
        .unwrap_err()
    );
    assert!(e.contains("nope.fa"), "{e}");
}

#[test]
fn build_records_the_run_parameters_and_unique_count() {
    let dir = tempfile::tempdir().unwrap();
    let seq = dna(31, 500);
    let out = build_one(dir.path(), &[("chr3", &seq)], 23, 1);
    let rp = ReferencePositions::open(&out, 23).unwrap();
    assert_eq!(rp.k, 23);
    assert_eq!(rp.sample_mod, 1);
    // Every window of a random 500-base contig occurs once (a collision at k=23 would need
    // a 46-bit coincidence), so every window is unique.
    assert_eq!(rp.n_unique, 500 - 23 + 1);
    let conn = Connection::open(&out).unwrap();
    let get = |key: &str| -> String {
        conn.query_row("SELECT value FROM meta WHERE key = ?", [key], |r| r.get(0))
            .unwrap()
    };
    assert_eq!(get("format"), "reference_positions");
    assert_eq!(get("contigs"), "primary");
    assert_eq!(get("source_fasta"), "ref.fa");
    assert_eq!(get("n_sampled"), (500 - 23 + 1).to_string());
    assert_eq!(get("n_unique"), (500 - 23 + 1).to_string());
}

#[test]
fn contigs_are_numbered_in_fai_order_over_the_nuclear_primary_contigs_only() {
    let dir = tempfile::tempdir().unwrap();
    let out = build_one(
        dir.path(),
        &[
            ("chr2", &dna(1, 100)),
            ("chrUn_1", &dna(2, 100)),
            ("chrM", &dna(3, 100)),
            ("chrX", &dna(4, 100)),
            ("chr1", &dna(5, 100)),
        ],
        23,
        1,
    );
    let rp = ReferencePositions::open(&out, 23).unwrap();
    assert_eq!(rp.contig_name(0), Some("chr2"));
    assert_eq!(rp.contig_name(1), Some("chrX"));
    assert_eq!(rp.contig_name(2), Some("chr1"));
    assert_eq!(rp.contig_name(3), None);
    assert_eq!(rp.contig_name(u16::MAX), None);
}

#[test]
fn a_k_mer_repeated_inside_one_contig_is_not_placed() {
    let dir = tempfile::tempdir().unwrap();
    let rep = dna(41, 40);
    let seq: Vec<u8> = [
        dna(40, 100),
        rep.clone(),
        dna(42, 100),
        rep.clone(),
        dna(43, 50),
    ]
    .concat();
    let out = build_one(dir.path(), &[("chr1", &seq)], 23, 1);
    let rp = ReferencePositions::open(&out, 23).unwrap();
    let all: Vec<u64> = kmer_iter_stranded(&seq, 23).map(|(h, _, _)| h).collect();
    let hits = rp.lookup(&all).unwrap();
    // The windows inside the repeat (18 per copy) are in the table zero times; every other
    // window once.
    let repeated: Vec<u64> = kmer_iter_stranded(&rep, 23).map(|(h, _, _)| h).collect();
    assert_eq!(repeated.len(), 40 - 23 + 1);
    for h in &repeated {
        assert!(!hits.contains_key(h));
    }
    assert_eq!(hits.len(), seq.len() - 23 + 1 - 2 * repeated.len());
}

#[test]
fn a_no_call_removes_the_windows_that_cover_it_from_the_table() {
    let dir = tempfile::tempdir().unwrap();
    let mut seq = dna(51, 200);
    seq[100] = b'N';
    let out = build_one(dir.path(), &[("chr1", &seq)], 23, 1);
    let rp = ReferencePositions::open(&out, 23).unwrap();
    assert_eq!(rp.n_unique as usize, 200 - 22 - 23);
    let hits = rp
        .lookup(
            &kmer_iter_stranded(&seq, 23)
                .map(|(h, _, _)| h)
                .collect::<Vec<_>>(),
        )
        .unwrap();
    // Every placed window starts before 78 or after 100 and reports its own start.
    for (h, off, fwd) in kmer_iter_stranded(&seq, 23) {
        let hit = hits[&h];
        assert_eq!((hit.chrom_id, hit.pos as usize, hit.fwd), (0, off, fwd));
    }
}

#[test]
fn lookup_of_an_empty_list_or_unsampled_hashes_returns_nothing() {
    let dir = tempfile::tempdir().unwrap();
    let out = build_one(dir.path(), &[("chr1", &dna(61, 300))], 23, 4);
    let rp = ReferencePositions::open(&out, 23).unwrap();
    assert!(rp.lookup(&[]).unwrap().is_empty());
    let unsampled: Vec<u64> = (0..64u64).filter(|&h| !sampled(h, 4)).collect();
    assert!(!unsampled.is_empty());
    assert!(rp.lookup(&unsampled).unwrap().is_empty());
}

#[test]
fn lookup_ignores_duplicate_query_hashes_and_unknown_hashes() {
    let dir = tempfile::tempdir().unwrap();
    let seq = dna(71, 200);
    let out = build_one(dir.path(), &[("chr1", &seq)], 23, 1);
    let rp = ReferencePositions::open(&out, 23).unwrap();
    let (h, off, fwd) = kmer_iter_stranded(&seq, 23).nth(10).unwrap();
    let hits = rp
        .lookup(&[h, h, h, 0x1234_5678_9abc_def0 & ((1u64 << 46) - 1)])
        .unwrap();
    assert_eq!(
        hits[&h],
        Hit {
            chrom_id: 0,
            pos: off as u32,
            fwd
        }
    );
    assert!(hits.len() <= 2);
}

#[test]
fn lookup_returns_every_hash_from_a_query_larger_than_one_batch() {
    let dir = tempfile::tempdir().unwrap();
    let seq = dna(81, 400);
    let out = build_one(dir.path(), &[("chr1", &seq)], 23, 1);
    let rp = ReferencePositions::open(&out, 23).unwrap();
    // 25 000 distinct query values spans two statements of 20 000; the real hashes are among them.
    let mut q: Vec<u64> = (1..=25_000u64).map(|i| i << 50).collect();
    let real: Vec<u64> = kmer_iter_stranded(&seq, 23).map(|(h, _, _)| h).collect();
    q.extend(&real);
    let hits = rp.lookup(&q).unwrap();
    assert_eq!(hits.len(), real.len());
}

#[test]
fn debug_output_counts_contigs_instead_of_listing_them() {
    let dir = tempfile::tempdir().unwrap();
    let out = build_one(
        dir.path(),
        &[("chr1", &dna(91, 100)), ("chr2", &dna(92, 100))],
        23,
        1,
    );
    let rp = ReferencePositions::open(&out, 23).unwrap();
    let s = format!("{rp:?}");
    assert!(
        s.contains("ReferencePositions") && s.contains("k: 23") && s.contains("contigs: 2"),
        "{s}"
    );
}

#[test]
fn a_file_of_another_kind_is_refused_by_name() {
    let dir = tempfile::tempdir().unwrap();
    let fa = write_fasta(dir.path(), "r.fa", &[("chr1", &dna(1, 300))], 60);
    let kmers = dir.path().join("kmers.duckdb");
    crate::reference_kmers::build(&crate::cli::BuildReferenceKmersArgs {
        fasta: fa,
        output: kmers.clone(),
        kmer_size: 23,
        bits_per_kmer: 9,
        threads: 2,
    })
    .unwrap();
    let e = ReferencePositions::open(&kmers, 23)
        .unwrap_err()
        .to_string();
    assert!(e.contains("not a kintsugi reference positions file"), "{e}");
}

#[test]
fn an_unsupported_format_version_is_refused() {
    let dir = tempfile::tempdir().unwrap();
    let out = build_one(dir.path(), &[("chr1", &dna(1, 300))], 23, 1);
    edit(
        &out,
        "UPDATE meta SET value = '7' WHERE key = 'format_version'",
    );
    let e = ReferencePositions::open(&out, 23).unwrap_err().to_string();
    assert!(
        e.contains("format version 7") && e.contains("reads 1"),
        "{e}"
    );
}

#[test]
fn a_missing_meta_row_is_named() {
    let dir = tempfile::tempdir().unwrap();
    let out = build_one(dir.path(), &[("chr1", &dna(1, 300))], 23, 1);
    edit(&out, "DELETE FROM meta WHERE key = 'n_unique'");
    let e = ReferencePositions::open(&out, 23).unwrap_err().to_string();
    assert!(e.contains("has no n_unique"), "{e}");
}

#[test]
fn a_gap_in_the_contig_numbers_is_refused() {
    let dir = tempfile::tempdir().unwrap();
    let out = build_one(
        dir.path(),
        &[("chr1", &dna(1, 300)), ("chr2", &dna(2, 300))],
        23,
        1,
    );
    edit(&out, "UPDATE contigs SET chrom_id = 5 WHERE name = 'chr2'");
    let e = ReferencePositions::open(&out, 23).unwrap_err().to_string();
    assert!(e.contains("gap in its contigs table"), "{e}");
}
