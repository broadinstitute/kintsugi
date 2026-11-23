//! Unit tests for `src/reference_kmers.rs`: the sizing formulas, the filter's bookkeeping, the
//! file loader's refusals and the `build-reference-kmers` command.

use duckdb::Connection;

use super::fixtures::{canon, dna, revcomp, windows, write_fasta};
use crate::cli::BuildReferenceKmersArgs;
use crate::reference_kmers::{
    build, clean_straddle_kmers, contig_novelty, novel_runs, optimal_hashes, planned_fpr, run_miss,
    Builder, Novelty, ReferenceKmers, DEFAULT_BITS_PER_KMER, RUN_FLOOR, RUN_MISS_BUDGET,
};

fn build_args(
    fa: &std::path::Path,
    out: &std::path::Path,
    k: u8,
    bits: u32,
) -> BuildReferenceKmersArgs {
    BuildReferenceKmersArgs {
        fasta: fa.to_path_buf(),
        output: out.to_path_buf(),
        kmer_size: k,
        bits_per_kmer: bits,
        threads: 2,
    }
}

fn filter_of(seq: &[u8], k: usize) -> ReferenceKmers {
    filter_with_bits(seq, k, DEFAULT_BITS_PER_KMER)
}

fn filter_with_bits(seq: &[u8], k: usize, bits: u32) -> ReferenceKmers {
    let w = windows(seq, k);
    let b = Builder::new(k as u8, w.len() as u64, bits);
    for (h, _) in &w {
        b.insert(*h);
    }
    b.finish(w.len() as u64)
}

#[test]
fn the_hash_count_is_bits_times_ln2_rounded_and_kept_between_one_and_eight() {
    // b * ln 2: 1 -> 0.69, 9 -> 6.24, 12 -> 8.32, 16 -> 11.09.
    assert_eq!(optimal_hashes(0), 1);
    assert_eq!(optimal_hashes(1), 1);
    assert_eq!(optimal_hashes(9), 6);
    assert_eq!(optimal_hashes(12), 8);
    assert_eq!(optimal_hashes(16), 8);
}

#[test]
fn the_default_filter_plans_about_one_percent_false_positives() {
    // (1 - exp(-6/9))^6 = 0.01327.
    let f = planned_fpr(DEFAULT_BITS_PER_KMER);
    assert!((f - 0.01327).abs() < 1e-4, "{f}");
    // More bits per k-mer plan a lower rate; a zero is treated as one bit.
    assert!(planned_fpr(12) < f);
    assert_eq!(planned_fpr(0), planned_fpr(1));
}

#[test]
fn a_clean_junction_straddles_k_minus_one_windows() {
    assert_eq!(clean_straddle_kmers(23), 22);
    assert_eq!(clean_straddle_kmers(1), 0);
    assert_eq!(clean_straddle_kmers(0), 0);
}

#[test]
fn run_miss_edge_cases() {
    // No run is required: nothing can be missed.
    assert_eq!(run_miss(0.3, 10, 0), 0.0);
    // Too few k-mers to hold the run at all.
    assert_eq!(run_miss(0.0, 3, 4), 1.0);
    // A rate of zero never breaks a run that fits; a rate of one always does.
    assert_eq!(run_miss(0.0, 8, 8), 0.0);
    assert_eq!(run_miss(1.0, 20, 8), 1.0);
    // Rates outside [0, 1] are clamped.
    assert_eq!(run_miss(-0.5, 8, 8), 0.0);
    assert_eq!(run_miss(2.0, 8, 8), 1.0);
}

#[test]
fn run_miss_matches_counting_the_strings_without_a_long_enough_run() {
    // Each k-mer is present with probability 1/2, so every one of the 2^n present/absent strings
    // is equally likely. Strings of length 2 with no run of 2 absent: all but "absent absent",
    // 3/4. Length 3: 5 of 8 hold no two consecutive absent (PPP, PPA, PAP, APP, APA).
    assert!((run_miss(0.5, 2, 2) - 0.75).abs() < 1e-12);
    assert!((run_miss(0.5, 3, 2) - 0.625).abs() < 1e-12);
    // One position and a run of one: the only string must be absent, so a miss is a false positive.
    assert!((run_miss(0.2, 1, 1) - 0.2).abs() < 1e-12);
    // n == run: any false positive breaks the single possible run, 1 - (1 - f)^run.
    let f = 0.1f64;
    assert!((run_miss(f, 4, 4) - (1.0 - (1.0 - f).powi(4))).abs() < 1e-12);
}

#[test]
fn the_run_floor_and_budget_are_the_documented_constants() {
    assert_eq!(RUN_FLOOR, 8);
    assert_eq!(RUN_MISS_BUDGET, 1e-3);
    assert_eq!(DEFAULT_BITS_PER_KMER, 9);
}

#[test]
fn a_new_table_is_at_least_one_64_bit_word() {
    let b = Builder::new(23, 0, 9);
    assert_eq!(b.table_bytes(), 8);
    assert_eq!(b.n_hash(), 6);
}

#[test]
fn the_table_is_rounded_up_to_whole_words() {
    // 100 k-mers at 9 bits is 900 bits, 15 words of 64.
    let b = Builder::new(23, 100, 9);
    assert_eq!(b.table_bytes(), 15 * 8);
}

#[test]
fn an_empty_filter_contains_nothing_and_has_no_fill() {
    let rk = Builder::new(23, 50, 9).finish(0);
    assert_eq!(rk.k, 23);
    assert_eq!(rk.n_inserted, 0);
    assert_eq!(rk.fill_ratio(), 0.0);
    assert_eq!(rk.est_fpr(), 0.0);
    for kmer in [0u64, 1, 12345, u64::MAX] {
        assert!(!rk.contains(kmer));
    }
    assert_eq!(rk.run_miss_over_budget(), None);
}

#[test]
fn one_insert_sets_between_one_and_n_hash_bits_and_is_found() {
    let b = Builder::new(23, 1000, 9);
    let bits = b.table_bytes() * 8;
    let n_hash = b.n_hash() as u64;
    b.insert(0xDEAD_BEEF);
    let rk = b.finish(1);
    assert!(rk.contains(0xDEAD_BEEF));
    let set = (rk.fill_ratio() * bits as f64).round() as u64;
    assert!((1..=n_hash).contains(&set), "{set} bits set");
    // The estimated rate is the fill raised to the number of probes.
    assert!((rk.est_fpr() - rk.fill_ratio().powi(n_hash as i32)).abs() < 1e-15);
}

#[test]
fn inserting_the_same_k_mer_twice_changes_nothing() {
    let b = Builder::new(23, 1000, 9);
    b.insert(42);
    let once = {
        let b2 = Builder::new(23, 1000, 9);
        b2.insert(42);
        b2.finish(1).fill_ratio()
    };
    b.insert(42);
    assert_eq!(b.finish(2).fill_ratio(), once);
}

#[test]
fn an_overloaded_filter_reports_a_run_miss_over_budget() {
    // 4 k-mer positions of room and 20 000 distinct k-mers inserted: nearly every bit is set.
    let b = Builder::new(23, 4, 9);
    for i in 0..20_000u64 {
        b.insert(i);
    }
    let rk = b.finish(20_000);
    assert!(rk.fill_ratio() > 0.99);
    let miss = rk.run_miss_over_budget().expect("over budget");
    assert!(miss > RUN_MISS_BUDGET);
    // The miss is the exact run formula at the estimated rate over the 22 clean-junction windows.
    assert_eq!(
        rk.clean_junction_run_miss(),
        run_miss(rk.est_fpr(), 22, RUN_FLOOR)
    );
    assert_eq!(miss, rk.clean_junction_run_miss());
}

#[test]
fn a_well_sized_filter_is_within_the_run_budget() {
    let seq = dna(5, 3000);
    let rk = filter_of(&seq, 23);
    assert_eq!(rk.run_miss_over_budget(), None);
    assert!(rk.clean_junction_run_miss() <= RUN_MISS_BUDGET);
}

#[test]
fn debug_output_names_the_parameters_without_printing_the_table() {
    let rk = Builder::new(23, 64, 9).finish(7);
    let s = format!("{rk:?}");
    assert!(
        s.contains("ReferenceKmers") && s.contains("k: 23") && s.contains("n_inserted: 7"),
        "{s}"
    );
    assert!(s.contains("m_bits: 576") && !s.contains(" bits:"), "{s}");
}

#[test]
fn opening_a_path_that_does_not_exist_names_it() {
    let dir = tempfile::tempdir().unwrap();
    let e = ReferenceKmers::open(&dir.path().join("none.duckdb"), 23)
        .unwrap_err()
        .to_string();
    assert!(
        e.contains("no reference k-mer file") && e.contains("none.duckdb"),
        "{e}"
    );
}

/// Write a small filter to `<dir>/f.duckdb` and return its path.
fn written(dir: &std::path::Path) -> std::path::PathBuf {
    let seq = dna(9, 400);
    let rk = filter_of(&seq, 23);
    let path = dir.join("f.duckdb");
    rk.write(&path, None).unwrap();
    path
}

fn edit(path: &std::path::Path, sql: &str) {
    let c = Connection::open(path).unwrap();
    c.execute_batch(sql).unwrap();
}

#[test]
fn an_unsupported_format_version_is_refused() {
    let dir = tempfile::tempdir().unwrap();
    let path = written(dir.path());
    edit(
        &path,
        "UPDATE meta SET value = '99' WHERE key = 'format_version'",
    );
    let e = ReferenceKmers::open(&path, 23).unwrap_err().to_string();
    assert!(
        e.contains("format version 99") && e.contains("rebuild"),
        "{e}"
    );
}

#[test]
fn a_missing_required_meta_row_is_named() {
    let dir = tempfile::tempdir().unwrap();
    let path = written(dir.path());
    edit(&path, "DELETE FROM meta WHERE key = 'n_hash'");
    let e = ReferenceKmers::open(&path, 23).unwrap_err().to_string();
    assert!(e.contains("has no n_hash"), "{e}");
}

#[test]
fn two_bit_rows_with_one_chunk_id_are_refused() {
    let dir = tempfile::tempdir().unwrap();
    let path = written(dir.path());
    edit(&path, "UPDATE bits SET chunk_id = 0");
    // A 400-base filter at 9 bits per k-mer is 3.7 kbit, a single 512 KiB row: duplicate the row.
    edit(&path, "INSERT INTO bits SELECT chunk_id, data FROM bits");
    let e = ReferenceKmers::open(&path, 23).unwrap_err().to_string();
    assert!(e.contains("two bits rows with chunk_id 0"), "{e}");
}

#[test]
fn a_bit_row_that_is_not_whole_words_is_refused() {
    let dir = tempfile::tempdir().unwrap();
    let path = written(dir.path());
    // One byte more than whole words.
    edit(&path, "UPDATE bits SET data = data || '\\x01'::BLOB");
    let e = ReferenceKmers::open(&path, 23).unwrap_err().to_string();
    assert!(e.contains("not a whole number of 64-bit words"), "{e}");
}

#[test]
fn more_bit_data_than_m_bits_declares_is_refused() {
    let dir = tempfile::tempdir().unwrap();
    let path = written(dir.path());
    edit(&path, "UPDATE bits SET data = data || data");
    let e = ReferenceKmers::open(&path, 23).unwrap_err().to_string();
    assert!(e.contains("more bit data than its m_bits declares"), "{e}");
}

#[test]
fn the_k_mismatch_message_names_the_flag_to_rebuild_with() {
    let dir = tempfile::tempdir().unwrap();
    let path = written(dir.path());
    let e = ReferenceKmers::open(&path, 19).unwrap_err().to_string();
    assert!(
        e.contains("built with k=23") && e.contains("--kmer-size 19"),
        "{e}"
    );
}

#[test]
fn build_refuses_a_k_outside_one_to_thirty_one() {
    let dir = tempfile::tempdir().unwrap();
    let fa = write_fasta(dir.path(), "r.fa", &[("chr1", &dna(1, 100))], 60);
    for k in [0u8, 32, 255] {
        let e = build(&build_args(&fa, &dir.path().join("o.duckdb"), k, 9))
            .unwrap_err()
            .to_string();
        assert!(
            e.contains("--kmer-size must be 1..=31") && e.contains(&k.to_string()),
            "{k}: {e}"
        );
    }
    assert!(!dir.path().join("o.duckdb").exists());
}

#[test]
fn build_refuses_a_missing_fasta_and_a_fasta_without_sequences() {
    let dir = tempfile::tempdir().unwrap();
    let out = dir.path().join("o.duckdb");
    let e = format!(
        "{:#}",
        build(&build_args(&dir.path().join("none.fa"), &out, 23, 9)).unwrap_err()
    );
    assert!(e.contains("none.fa"), "{e}");
    // An index listing only a zero-length sequence has nothing to scan.
    let fa = dir.path().join("empty.fa");
    std::fs::write(&fa, ">chr1\n").unwrap();
    std::fs::write(dir.path().join("empty.fa.fai"), "chr1\t0\t6\t60\t61\n").unwrap();
    let e = build(&build_args(&fa, &out, 23, 9))
        .unwrap_err()
        .to_string();
    assert!(e.contains("lists no sequences"), "{e}");
    assert!(!out.exists());
}

#[test]
fn build_writes_a_filter_that_holds_every_window_of_every_contig() {
    let dir = tempfile::tempdir().unwrap();
    let k = 21;
    let c1 = dna(11, 500);
    let mut c2 = dna(12, 300);
    c2[100] = b'N'; // no window covers the no-call
    let fa = write_fasta(dir.path(), "r.fa", &[("chr1", &c1), ("chrUn_x", &c2)], 70);
    let out = dir.path().join("o.duckdb");
    build(&build_args(&fa, &out, k, 9)).unwrap();
    let rk = ReferenceKmers::open(&out, k).unwrap();
    // Positions are counted, not distinct values, and a no-call removes the k windows around it.
    let expected = windows(&c1, k as usize).len() + windows(&c2, k as usize).len();
    assert_eq!(expected, (500 - 20) + (300 - 20 - 21));
    assert_eq!(rk.n_inserted, expected as u64);
    for seq in [&c1, &c2] {
        for (h, _) in windows(seq, k as usize) {
            assert!(rk.contains(h));
        }
    }
    // The reverse complement of an inserted sequence reads as present (canonical k-mers).
    for (h, _) in windows(&revcomp(&c1), k as usize) {
        assert!(rk.contains(h));
    }
    let meta = Connection::open(&out).unwrap();
    let get = |key: &str| -> String {
        meta.query_row("SELECT value FROM meta WHERE key = ?", [key], |r| r.get(0))
            .unwrap()
    };
    assert_eq!(get("format"), "reference_kmers");
    assert_eq!(get("kmer_size"), "21");
    assert_eq!(get("source_fasta"), "r.fa");
    assert_eq!(get("n_inserted"), expected.to_string());
}

#[test]
fn a_filter_built_at_one_bit_per_kmer_still_loads_and_says_it_is_over_budget() {
    let dir = tempfile::tempdir().unwrap();
    let k = 21;
    let fa = write_fasta(dir.path(), "r.fa", &[("chr1", &dna(13, 4000))], 60);
    let out = dir.path().join("o.duckdb");
    build(&build_args(&fa, &out, k, 1)).unwrap();
    let rk = ReferenceKmers::open(&out, k).unwrap();
    assert!(rk.run_miss_over_budget().is_some());
    // Absent k-mers read as present at roughly the filter's fill, so novelty is under-reported;
    // inserted k-mers are still always found.
    for (h, _) in windows(&dna(13, 4000), k as usize) {
        assert!(rk.contains(h));
    }
}

#[test]
fn contig_novelty_of_a_sequence_shorter_than_k_is_empty() {
    let rk = filter_of(&dna(3, 200), 23);
    assert_eq!(contig_novelty(b"ACGT", 23, &rk), Novelty::default());
    assert!(novel_runs(b"", 23, &rk).is_empty());
}

#[test]
fn novelty_counts_only_tested_windows_in_its_denominator() {
    let k = 23;
    let reference = dna(3, 300);
    let rk = filter_of(&reference, k);
    // Reference sequence with one no-call: windows covering it are neither tested nor novel.
    let mut contig = reference[50..120].to_vec();
    contig[30] = b'N';
    let n = contig_novelty(&contig, k, &rk);
    assert_eq!(n.n_kmers, 70 - k + 1 - k);
    assert_eq!(n.n_novel, 0);
    assert_eq!(n.novel_run, 0);
}

#[test]
fn a_foreign_insert_is_one_novel_run_spanning_the_join() {
    let k = 21;
    let reference = dna(21, 400);
    // 64 bits per k-mer keeps false positives, which would split the run, very unlikely.
    let rk = filter_with_bits(&reference, k, 64);
    let mut foreign = dna(22, 30);
    // No microhomology: the insert's ends differ from the reference bases on either side of the
    // join (each shared base would remove one novel window).
    foreign[0] = if reference[60] == b'A' { b'C' } else { b'A' };
    foreign[29] = if reference[199] == b'A' { b'C' } else { b'A' };
    // 60 reference bases, 30 foreign bases, 60 reference bases.
    let contig: Vec<u8> = [&reference[..60], &foreign[..], &reference[200..260]].concat();
    // Only windows overlapping the foreign bases can be novel: starts 60-(k-1) ..= 60+30-1,
    // i.e. 30 + k - 1 windows, none of whose k-mers occurs in the reference by chance here.
    let runs = novel_runs(&contig, k, &rk);
    assert_eq!(runs.len(), 1, "{runs:?}");
    assert_eq!(runs[0].offset, 60 - (k - 1));
    assert_eq!(runs[0].n_kmers, 30 + k - 1);
    assert_eq!(runs[0].seq.len(), runs[0].n_kmers + k - 1);
    let n = contig_novelty(&contig, k, &rk);
    assert_eq!(n.n_novel, 30 + k - 1);
    assert_eq!(n.novel_run, 30 + k - 1);
    assert_eq!(n.n_kmers, contig.len() - k + 1);
    // The canonical value of a window of the run is not in the filter.
    assert!(!rk.contains(canon(&runs[0].seq.as_bytes()[..k])));
}
