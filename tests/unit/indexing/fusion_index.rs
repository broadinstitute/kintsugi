//! Unit tests for `src/fusion_index.rs`: opening a fusion index, the k and version checks, and
//! loading its genes and k-mers (with and without strand, genome copy counts and filters).

use std::path::{Path, PathBuf};

use duckdb::Connection;

use crate::fusion_index::{
    check_index_kmer_size, decode_kmer, load_index, open_index_at_k, open_index_read_only,
};

/// What a hand-built index holds.
struct Spec<'a> {
    meta: Vec<(&'a str, String)>,
    /// `(gene_index, name, chrom, strand, tx_start, tx_end)`.
    genes: Vec<(u32, &'a str, &'a str, &'a str, u64, u64)>,
    /// `(kmer_hash, gene_index, genome_copies)`; `None` for a table without the column.
    kmers: Vec<(i64, u32, Option<i32>)>,
    with_strand_columns: bool,
    with_copies_column: bool,
}

fn current_version() -> String {
    env!("CARGO_PKG_VERSION").to_string()
}

/// A strand-aware index at k=23 built by the current version, with two genes and the given
/// k-mers.
fn spec(kmers: Vec<(i64, u32, Option<i32>)>) -> Spec<'static> {
    Spec {
        meta: vec![
            ("kmer_size", "23".to_string()),
            ("kintsugi_version", current_version()),
            ("gene_strand", "1".to_string()),
        ],
        genes: vec![
            (0, "GENEA", "chr1", "+", 100, 200),
            (1, "GENEB", "chr2", "-", 300, 450),
        ],
        kmers,
        with_strand_columns: true,
        with_copies_column: true,
    }
}

fn write_index(dir: &Path, s: &Spec) -> PathBuf {
    let path = dir.join("index.duckdb");
    let conn = Connection::open(&path).unwrap();
    conn.execute_batch("CREATE TABLE meta (key VARCHAR, value VARCHAR);")
        .unwrap();
    for (k, v) in &s.meta {
        conn.execute("INSERT INTO meta VALUES (?, ?)", duckdb::params![k, v])
            .unwrap();
    }
    if s.with_strand_columns {
        conn.execute_batch(
            "CREATE TABLE genes (gene_index UINTEGER, gene_name VARCHAR, chrom VARCHAR, \
             strand VARCHAR, tx_start UBIGINT, tx_end UBIGINT);",
        )
        .unwrap();
        for (i, n, c, st, a, b) in &s.genes {
            conn.execute(
                "INSERT INTO genes VALUES (?, ?, ?, ?, ?, ?)",
                duckdb::params![i, n, c, st, a, b],
            )
            .unwrap();
        }
    } else {
        conn.execute_batch(
            "CREATE TABLE genes (gene_index UINTEGER, gene_name VARCHAR, chrom VARCHAR);",
        )
        .unwrap();
        for (i, n, c, ..) in &s.genes {
            conn.execute(
                "INSERT INTO genes VALUES (?, ?, ?)",
                duckdb::params![i, n, c],
            )
            .unwrap();
        }
    }
    if s.with_copies_column {
        conn.execute_batch(
            "CREATE TABLE kmers (kmer_hash BIGINT, gene_index UINTEGER, genome_copies INTEGER);",
        )
        .unwrap();
        for (h, g, c) in &s.kmers {
            conn.execute(
                "INSERT INTO kmers VALUES (?, ?, ?)",
                duckdb::params![h, g, c],
            )
            .unwrap();
        }
    } else {
        conn.execute_batch("CREATE TABLE kmers (kmer_hash BIGINT, gene_index UINTEGER);")
            .unwrap();
        for (h, g, _) in &s.kmers {
            conn.execute("INSERT INTO kmers VALUES (?, ?)", duckdb::params![h, g])
                .unwrap();
        }
    }
    conn.close().map_err(|(_, e)| e).unwrap();
    path
}

fn err<T>(r: anyhow::Result<T>) -> String {
    match r {
        Ok(_) => panic!("expected an error"),
        Err(e) => e.to_string(),
    }
}

fn load(
    path: &Path,
    max: Option<u32>,
    unique: bool,
    explicit: bool,
) -> anyhow::Result<crate::fusion_index::FusionIndex> {
    load_index(path, 23, max, unique, explicit, false)
}

#[test]
fn a_missing_index_file_is_refused_by_name() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("absent.duckdb");
    let e = open_index_read_only(&path).unwrap_err().to_string();
    assert!(
        e.contains("fusion index not found") && e.contains("absent.duckdb"),
        "{e}"
    );
    assert!(!path.exists(), "opening must not create the file");
}

#[test]
fn a_directory_is_not_an_index() {
    let dir = tempfile::tempdir().unwrap();
    let e = open_index_read_only(dir.path()).unwrap_err().to_string();
    assert!(e.contains("fusion index not found"), "{e}");
}

#[test]
fn the_index_is_opened_read_only() {
    let dir = tempfile::tempdir().unwrap();
    let path = write_index(dir.path(), &spec(vec![]));
    let conn = open_index_read_only(&path).unwrap();
    assert!(conn.execute("DELETE FROM kmers", []).is_err());
}

#[test]
fn k_check_names_the_flag_when_k_comes_from_a_flag() {
    let dir = tempfile::tempdir().unwrap();
    let path = write_index(dir.path(), &spec(vec![]));
    let conn = open_index_read_only(&path).unwrap();
    assert!(check_index_kmer_size(&conn, 23, "--kmer-size").is_ok());
    let e = check_index_kmer_size(&conn, 21, "--kmer-size")
        .unwrap_err()
        .to_string();
    assert!(
        e.contains("--kmer-size 21 does not match the index (built with k=23)")
            && e.contains("pass --kmer-size 23 or rebuild the index with k=21"),
        "{e}"
    );
}

#[test]
fn k_check_describes_the_base_count_when_k_comes_from_a_sequence() {
    let dir = tempfile::tempdir().unwrap();
    let path = write_index(dir.path(), &spec(vec![]));
    let conn = open_index_read_only(&path).unwrap();
    let e = check_index_kmer_size(&conn, 25, "the k-mer's length")
        .unwrap_err()
        .to_string();
    assert!(
        e.contains("built with k=23")
            && e.contains("use a 23-base k-mer, or an index built with k=25"),
        "{e}"
    );
}

#[test]
fn k_check_refuses_an_index_that_records_no_k() {
    let dir = tempfile::tempdir().unwrap();
    let mut s = spec(vec![]);
    s.meta.retain(|(k, _)| *k != "kmer_size");
    let path = write_index(dir.path(), &s);
    let conn = open_index_read_only(&path).unwrap();
    let e = check_index_kmer_size(&conn, 23, "--kmer-size")
        .unwrap_err()
        .to_string();
    assert!(
        e.contains("no `kmer_size`") && e.contains("--kmer-size 23"),
        "{e}"
    );
}

#[test]
fn k_check_refuses_a_k_that_is_not_an_integer() {
    let dir = tempfile::tempdir().unwrap();
    let mut s = spec(vec![]);
    s.meta[0].1 = "twenty-three".to_string();
    let path = write_index(dir.path(), &s);
    let conn = open_index_read_only(&path).unwrap();
    let e = check_index_kmer_size(&conn, 23, "--kmer-size")
        .unwrap_err()
        .to_string();
    assert!(
        e.contains("not an integer") && e.contains("twenty-three"),
        "{e}"
    );
}

#[test]
fn open_at_k_adds_the_index_path_to_a_mismatch() {
    let dir = tempfile::tempdir().unwrap();
    let path = write_index(dir.path(), &spec(vec![]));
    assert!(open_index_at_k(&path, 23, "--kmer-size").is_ok());
    let e = format!(
        "{:#}",
        open_index_at_k(&path, 19, "--kmer-size").unwrap_err()
    );
    assert!(
        e.contains("index.duckdb") && e.contains("does not match"),
        "{e}"
    );
}

#[test]
fn a_strand_aware_index_loads_genes_with_strand_and_bounds() {
    let dir = tempfile::tempdir().unwrap();
    let path = write_index(
        dir.path(),
        &spec(vec![(5, 0, None), (-7, 1, None), (9, 1, None)]),
    );
    let idx = load(&path, None, false, false).unwrap();
    assert!(idx.has_strand);
    assert_eq!(idx.gene_names, vec!["GENEA", "GENEB"]);
    assert_eq!(idx.gene_chroms, vec!["chr1", "chr2"]);
    assert_eq!(idx.gene_strands, vec!['+', '-']);
    assert_eq!(idx.gene_tx_start, vec![100, 300]);
    assert_eq!(idx.gene_tx_end, vec![200, 450]);
    // The BIGINT hash column is reinterpreted as u64: -7 is 2^64 - 7.
    assert_eq!(idx.kmer_to_gene.len(), 3);
    assert_eq!(idx.kmer_to_gene[&5], 0);
    assert_eq!(idx.kmer_to_gene[&(-7i64 as u64)], 1);
    assert_eq!(idx.kmer_to_gene[&9], 1);
    assert!(idx.unique_kmers.is_none() && idx.gene_unique_total.is_none());
}

#[test]
fn a_legacy_index_without_strand_loads_with_unknown_strand() {
    let dir = tempfile::tempdir().unwrap();
    let mut s = spec(vec![(5, 0, None), (6, 1, None)]);
    s.meta.retain(|(k, _)| *k != "gene_strand");
    s.with_strand_columns = false;
    s.with_copies_column = false;
    let path = write_index(dir.path(), &s);
    let idx = load(&path, None, false, false).unwrap();
    assert!(!idx.has_strand);
    assert_eq!(idx.gene_names, vec!["GENEA", "GENEB"]);
    assert_eq!(idx.gene_strands, vec!['.', '.']);
    assert_eq!(idx.gene_tx_start, vec![0, 0]);
    assert_eq!(idx.gene_tx_end, vec![0, 0]);
    assert_eq!(idx.kmer_to_gene.len(), 2);
    assert!(idx.multi_copy_kmers.is_none(), "no copies column, no set");
}

#[test]
fn a_gene_table_with_a_gap_in_gene_index_is_refused_with_strand() {
    let dir = tempfile::tempdir().unwrap();
    let mut s = spec(vec![]);
    s.genes[1].0 = 2;
    let path = write_index(dir.path(), &s);
    let e = err(load(&path, None, false, false));
    assert!(
        e.contains("not densely 0-based") && e.contains("expected gene_index 1, got 2"),
        "{e}"
    );
}

#[test]
fn a_gene_table_with_a_gap_in_gene_index_is_refused_without_strand() {
    let dir = tempfile::tempdir().unwrap();
    let mut s = spec(vec![]);
    s.meta.retain(|(k, _)| *k != "gene_strand");
    s.with_strand_columns = false;
    s.genes[0].0 = 1;
    let path = write_index(dir.path(), &s);
    let e = err(load(&path, None, false, false));
    assert!(
        e.contains("not densely 0-based") && e.contains("expected gene_index 0, got 1"),
        "{e}"
    );
}

#[test]
fn a_k_mer_naming_a_missing_gene_is_refused_on_the_plain_path() {
    let dir = tempfile::tempdir().unwrap();
    let path = write_index(dir.path(), &spec(vec![(5, 7, None)]));
    let e = err(load(&path, None, false, false));
    assert!(e.contains("gene_index 7 out of range (2 genes)"), "{e}");
}

#[test]
fn a_k_mer_naming_a_missing_gene_is_refused_on_the_copies_path() {
    let dir = tempfile::tempdir().unwrap();
    let path = write_index(dir.path(), &spec(vec![(5, 7, Some(1))]));
    let e = err(load(&path, Some(2), false, false));
    assert!(e.contains("gene_index 7 out of range (2 genes)"), "{e}");
}

#[test]
fn the_copy_ceiling_drops_common_and_unknown_k_mers() {
    let dir = tempfile::tempdir().unwrap();
    let path = write_index(
        dir.path(),
        &spec(vec![
            (1, 0, Some(1)),
            (2, 0, Some(2)),
            (3, 1, Some(3)),
            (4, 1, None),
            (5, 1, Some(-1)),
        ]),
    );
    let idx = load(&path, Some(2), false, false).unwrap();
    let mut kept: Vec<u64> = idx.kmer_to_gene.keys().copied().collect();
    kept.sort_unstable();
    assert_eq!(
        kept,
        vec![1, 2],
        "copies 3, unknown and negative are excluded"
    );
    assert!(idx.unique_kmers.is_none());
}

#[test]
fn unique_tracking_records_single_copy_k_mers_and_per_gene_totals() {
    let dir = tempfile::tempdir().unwrap();
    let path = write_index(
        dir.path(),
        &spec(vec![
            (1, 0, Some(1)),
            (2, 0, Some(1)),
            (3, 0, Some(2)),
            (4, 1, Some(1)),
            (5, 1, Some(4)),
        ]),
    );
    let idx = load(&path, None, true, true).unwrap();
    assert_eq!(idx.kmer_to_gene.len(), 5, "no ceiling: every k-mer is kept");
    let mut unique: Vec<u64> = idx.unique_kmers.unwrap().into_iter().collect();
    unique.sort_unstable();
    assert_eq!(unique, vec![1, 2, 4]);
    assert_eq!(idx.gene_unique_total.unwrap(), vec![2, 1]);
}

#[test]
fn multi_copy_k_mers_are_listed_whatever_the_flags() {
    let dir = tempfile::tempdir().unwrap();
    let path = write_index(
        dir.path(),
        &spec(vec![
            (1, 0, Some(1)),
            (2, 0, Some(2)),
            (3, 1, Some(9)),
            (4, 1, None),
        ]),
    );
    let idx = load(&path, None, false, false).unwrap();
    let mut multi: Vec<u64> = idx.multi_copy_kmers.unwrap().into_iter().collect();
    multi.sort_unstable();
    assert_eq!(multi, vec![2, 3]);
}

#[test]
fn an_all_null_copies_column_gives_no_multi_copy_set() {
    let dir = tempfile::tempdir().unwrap();
    let path = write_index(dir.path(), &spec(vec![(1, 0, None), (2, 1, None)]));
    let idx = load(&path, None, false, false).unwrap();
    assert!(idx.multi_copy_kmers.is_none());
}

#[test]
fn an_empty_index_with_a_copies_column_counts_as_usable() {
    let dir = tempfile::tempdir().unwrap();
    let path = write_index(dir.path(), &spec(vec![]));
    let idx = load(&path, Some(1), true, true).unwrap();
    assert!(idx.kmer_to_gene.is_empty());
    assert_eq!(idx.unique_kmers.unwrap().len(), 0);
    assert_eq!(idx.gene_unique_total.unwrap(), vec![0, 0]);
    assert_eq!(idx.multi_copy_kmers.unwrap().len(), 0);
}

#[test]
fn an_implied_uniqueness_request_degrades_when_the_column_is_missing() {
    let dir = tempfile::tempdir().unwrap();
    let mut s = spec(vec![(1, 0, None), (2, 1, None)]);
    s.with_copies_column = false;
    let path = write_index(dir.path(), &s);
    // Both the ceiling and the unique tracking are dropped; every k-mer loads.
    let idx = load(&path, Some(1), true, false).unwrap();
    assert!(idx.unique_kmers.is_none() && idx.gene_unique_total.is_none());
    assert_eq!(
        idx.kmer_to_gene.len(),
        2,
        "the ceiling is dropped with the column"
    );
}

#[test]
fn an_implied_uniqueness_request_degrades_when_every_count_is_null() {
    let dir = tempfile::tempdir().unwrap();
    let path = write_index(dir.path(), &spec(vec![(1, 0, None), (2, 1, None)]));
    let idx = load(&path, None, true, false).unwrap();
    assert!(idx.unique_kmers.is_none());
    assert_eq!(idx.kmer_to_gene.len(), 2);
}

#[test]
fn an_explicit_uniqueness_request_fails_without_usable_counts() {
    let dir = tempfile::tempdir().unwrap();
    let mut s = spec(vec![(1, 0, None)]);
    s.with_copies_column = false;
    let path = write_index(dir.path(), &s);
    let e = err(load(&path, Some(1), false, true));
    assert!(
        e.contains("no usable genome_copies") && e.contains("--check-genome-uniqueness"),
        "{e}"
    );
}

#[test]
fn a_version_mismatch_is_refused_unless_skipped() {
    let dir = tempfile::tempdir().unwrap();
    let mut s = spec(vec![]);
    s.meta[1].1 = "0.0.1".to_string();
    let path = write_index(dir.path(), &s);
    let e = err(load(&path, None, false, false));
    assert!(
        e.contains("built by v0.0.1") && e.contains("--skip-version-check"),
        "{e}"
    );
    assert!(load_index(&path, 23, None, false, false, true).is_ok());
}

#[test]
fn the_k_check_in_load_is_not_bypassed_by_skipping_the_version_check() {
    let dir = tempfile::tempdir().unwrap();
    let path = write_index(dir.path(), &spec(vec![]));
    let e = err(load_index(&path, 25, None, false, false, true));
    assert!(e.contains("--kmer-size 25 does not match"), "{e}");
}

#[test]
fn decode_kmer_writes_the_leftmost_base_from_the_top_bits() {
    assert_eq!(decode_kmer(1, 1), "C");
    assert_eq!(decode_kmer(2, 1), "G");
    // 0b01_00 = CA at k=2.
    assert_eq!(decode_kmer(4, 2), "CA");
    // Bits above the k-mer width are ignored.
    assert_eq!(decode_kmer(0b11_00_01, 2), "AC");
    assert_eq!(decode_kmer((1u64 << 62) - 1, 31), "T".repeat(31));
    assert_eq!(decode_kmer(0, 0), "");
}
