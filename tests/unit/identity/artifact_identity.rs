//! Tests for `src/artifact_identity.rs`: assemblies, build fingerprints and the run-time check.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use duckdb::Connection;

use crate::artifact_identity::{
    check_genotype_reference, check_meta_rows_match_build_params, check_run, compare,
    digest_reference, file_sha256, normalized, params, read_identity, read_identity_at,
    sha256_tagged, stamp, stamp_file, ArtifactIdentity, Assembly, Compat, ContentCheck,
    RunIdentity, KIND_INDEX, KIND_REFERENCE_KMERS, KIND_REFERENCE_POSITIONS,
};

const MD5_ACGTACGTAC: &str = "45aff2fecf7615d56bc0567dffab9fa8";
const MD5_ACGTAC: &str = "1617b7d879d437fa4c87da5875264b14";

fn asm(c: &[(&str, u64)]) -> Assembly {
    Assembly::names_lengths(c.iter().map(|(n, l)| (n.to_string(), *l)).collect())
}

fn with_md5(mut a: Assembly, m: &[(&str, &str)]) -> Assembly {
    for (n, d) in m {
        a.md5.insert(n.to_string(), d.to_string());
    }
    a
}

fn hex32(c: char) -> String {
    c.to_string().repeat(32)
}

// ---- digests ----------------------------------------------------------------------------

#[test]
fn sha256_tagged_prefixes_the_hex_digest_with_the_algorithm() {
    assert_eq!(
        sha256_tagged(b"abc"),
        "sha256:ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
    );
}

#[test]
fn file_sha256_digests_the_bytes_of_a_file_and_names_a_missing_one() {
    let dir = tempfile::tempdir().unwrap();
    let p = dir.path().join("f");
    std::fs::write(&p, b"abc").unwrap();
    assert_eq!(
        file_sha256(&p).unwrap(),
        "sha256:ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"
    );
    std::fs::write(&p, b"").unwrap();
    assert_eq!(
        file_sha256(&p).unwrap(),
        "sha256:e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"
    );
    assert!(file_sha256(&dir.path().join("gone")).is_err());
}

#[test]
fn the_names_and_lengths_digest_is_sha256_over_tab_separated_lines() {
    let a = asm(&[("chr1", 10), ("chr2", 6)]);
    assert_eq!(a.digest(), sha256_tagged(b"chr1\t10\nchr2\t6\n"));
    assert_eq!(a.describe(), format!("{} (2 contigs)", a.digest()));
}

#[test]
fn the_digest_depends_on_contig_order() {
    let ab = asm(&[("a", 1), ("b", 2)]);
    let ba = asm(&[("b", 2), ("a", 1)]);
    assert_ne!(ab.digest(), ba.digest());
}

#[test]
fn the_content_digest_adds_the_per_contig_md5_to_each_line() {
    let a = with_md5(
        asm(&[("chr1", 10), ("chr2", 6)]),
        &[("chr1", MD5_ACGTACGTAC), ("chr2", MD5_ACGTAC)],
    );
    let text = format!("chr1\t10\t{MD5_ACGTACGTAC}\nchr2\t6\t{MD5_ACGTAC}\n");
    assert_eq!(a.content_digest(), Some(sha256_tagged(text.as_bytes())));
    assert_eq!(
        a.describe_content(),
        Some(format!("{} (2 contigs)", sha256_tagged(text.as_bytes())))
    );
}

#[test]
fn the_content_digest_is_absent_unless_every_contig_has_a_digest() {
    let a = with_md5(
        asm(&[("chr1", 10), ("chr2", 6)]),
        &[("chr1", MD5_ACGTACGTAC)],
    );
    assert_eq!(a.content_digest(), None);
    assert_eq!(a.describe_content(), None);
    assert_eq!(asm(&[("chr1", 10)]).content_digest(), None);
}

#[test]
fn an_assembly_of_no_contigs_has_the_empty_digest() {
    let a = asm(&[]);
    assert_eq!(a.digest(), sha256_tagged(b""));
    assert_eq!(a.describe(), format!("{} (0 contigs)", a.digest()));
    assert!(a.primary_only());
}

#[test]
fn primary_only_accepts_chromosomes_with_or_without_chr_and_refuses_decoys() {
    assert!(asm(&[("chr1", 1), ("chrX", 1), ("chrM", 1), ("22", 1), ("MT", 1)]).primary_only());
    assert!(!asm(&[("chr1", 1), ("chrUn_KI270302v1", 1)]).primary_only());
    assert!(!asm(&[("chr1_KI270706v1_random", 1)]).primary_only());
}

#[test]
fn normalized_removes_chr_and_excludes_the_mitochondrion() {
    assert_eq!(normalized("chr1").as_deref(), Some("1"));
    assert_eq!(normalized("1").as_deref(), Some("1"));
    assert_eq!(normalized("chrX").as_deref(), Some("X"));
    assert_eq!(normalized("chrM"), None);
    assert_eq!(normalized("MT"), None);
    assert_eq!(normalized("M"), None);
    assert_eq!(normalized("chrchr1").as_deref(), Some("chr1"));
}

// ---- compare ----------------------------------------------------------------------------

#[test]
fn compare_counts_shared_contigs_when_names_and_lengths_agree() {
    let a = asm(&[("chr1", 10), ("chr2", 6), ("only_a", 3)]);
    let b = asm(&[("chr2", 6), ("chr1", 10), ("only_b", 4)]);
    assert_eq!(compare(&a, &b), Ok(Compat::Consistent { shared: 2 }));
}

#[test]
fn compare_names_the_contig_whose_length_differs() {
    let a = asm(&[("chr1", 10)]);
    let b = asm(&[("chr1", 11)]);
    let e = compare(&a, &b).unwrap_err();
    assert!(
        e.contains("contig chr1 is 10 bp in one and 11 bp in the other"),
        "{e}"
    );
}

#[test]
fn compare_reports_the_same_genome_under_another_naming_with_an_example() {
    let a = asm(&[("chr1", 10), ("chr2", 6)]);
    let b = asm(&[("1", 10), ("2", 6)]);
    assert_eq!(
        compare(&a, &b),
        Ok(Compat::ConsistentOtherNaming {
            shared: 2,
            example: ("chr1".to_string(), "1".to_string()),
        })
    );
}

#[test]
fn compare_refuses_a_length_difference_found_only_after_chr_removal() {
    let a = asm(&[("chr1", 10)]);
    let b = asm(&[("1", 12)]);
    let e = compare(&a, &b).unwrap_err();
    assert!(
        e.contains("contig chr1 is 10 bp in one and 1 is 12 bp in the other"),
        "{e}"
    );
}

#[test]
fn compare_refuses_different_bases_under_the_same_name() {
    let a = with_md5(asm(&[("chr1", 10)]), &[("chr1", &hex32('a'))]);
    let b = with_md5(asm(&[("chr1", 10)]), &[("chr1", &hex32('b'))]);
    let e = compare(&a, &b).unwrap_err();
    assert!(
        e.starts_with("contig chr1 is 10 bp in both but holds different bases"),
        "{e}"
    );
    assert!(e.contains(&hex32('a')) && e.contains(&hex32('b')), "{e}");
}

#[test]
fn compare_refuses_different_bases_under_another_naming_and_names_both() {
    let a = with_md5(asm(&[("chr1", 10)]), &[("chr1", &hex32('a'))]);
    let b = with_md5(asm(&[("1", 10)]), &[("1", &hex32('b'))]);
    let e = compare(&a, &b).unwrap_err();
    assert!(e.contains("contig chr1 (named 1 in the other)"), "{e}");
    assert!(e.contains("holds different bases"), "{e}");
}

#[test]
fn compare_accepts_equal_digests_under_another_naming() {
    let a = with_md5(asm(&[("chr1", 10)]), &[("chr1", &hex32('a'))]);
    let b = with_md5(asm(&[("1", 10)]), &[("1", &hex32('a'))]);
    assert!(matches!(
        compare(&a, &b),
        Ok(Compat::ConsistentOtherNaming { shared: 1, .. })
    ));
}

#[test]
fn compare_skips_content_when_only_one_side_has_a_digest() {
    let a = with_md5(asm(&[("chr1", 10)]), &[("chr1", &hex32('a'))]);
    let b = asm(&[("chr1", 10)]);
    assert_eq!(compare(&a, &b), Ok(Compat::Consistent { shared: 1 }));
}

#[test]
fn compare_is_disjoint_without_a_common_name_and_the_mitochondrion_never_pairs() {
    assert_eq!(
        compare(&asm(&[("foo", 10)]), &asm(&[("bar", 10)])),
        Ok(Compat::Disjoint)
    );
    // chrM and MT are excluded from the cross-naming pass, so they do not pair.
    assert_eq!(
        compare(&asm(&[("chrM", 16)]), &asm(&[("MT", 16)])),
        Ok(Compat::Disjoint)
    );
    assert_eq!(compare(&asm(&[]), &asm(&[])), Ok(Compat::Disjoint));
}

// ---- stamping and reading ---------------------------------------------------------------

fn meta_conn() -> Connection {
    let c = Connection::open_in_memory().unwrap();
    c.execute_batch("CREATE TABLE meta (key VARCHAR, value VARCHAR);")
        .unwrap();
    c
}

fn digested(c: &[(&str, u64)]) -> Assembly {
    let mut a = asm(c);
    for (i, (n, _)) in c.iter().enumerate() {
        a.md5.insert(
            n.to_string(),
            hex32(char::from_digit(i as u32 + 1, 16).unwrap()),
        );
    }
    a
}

#[test]
fn params_builds_a_sorted_map_from_pairs() {
    let m = params([("b", "2".to_string()), ("a", "1".to_string())]);
    assert_eq!(
        m.into_iter().collect::<Vec<_>>(),
        vec![("a".into(), "1".into()), ("b".into(), "2".into())]
    );
}

#[test]
fn stamp_refuses_an_assembly_without_digests() {
    let c = meta_conn();
    let e = stamp(&c, KIND_INDEX, &asm(&[("chr1", 5)]), &BTreeMap::new())
        .unwrap_err()
        .to_string();
    assert!(e.contains("no sequence digest"), "{e}");
}

#[test]
fn stamp_writes_the_meta_rows_and_the_contig_table() {
    let c = meta_conn();
    let a = digested(&[("chr1", 5), ("chr2", 7)]);
    let fp = stamp(&c, KIND_INDEX, &a, &params([("k", "23".to_string())])).unwrap();
    assert!(fp.starts_with("sha256:"));
    let get = |k: &str| -> String {
        c.query_row("SELECT value FROM meta WHERE key = ?", [k], |r| r.get(0))
            .unwrap()
    };
    assert_eq!(get("fingerprint_schema"), "2");
    assert_eq!(get("build_fingerprint"), fp);
    assert_eq!(get("assembly_digest"), a.content_digest().unwrap());
    let bp: BTreeMap<String, String> = serde_json::from_str(&get("build_params")).unwrap();
    assert_eq!(bp["k"], "23");
    assert_eq!(bp["builder_version"], env!("CARGO_PKG_VERSION"));
    let rows: Vec<(i32, String, u64, String)> = c
        .prepare("SELECT ord, name, length, md5 FROM assembly_contigs ORDER BY ord")
        .unwrap()
        .query_map([], |r| Ok((r.get(0)?, r.get(1)?, r.get(2)?, r.get(3)?)))
        .unwrap()
        .map(|r| r.unwrap())
        .collect();
    assert_eq!(
        rows,
        vec![
            (0, "chr1".to_string(), 5, hex32('1')),
            (1, "chr2".to_string(), 7, hex32('2'))
        ]
    );
}

#[test]
fn the_fingerprint_depends_on_the_artifact_kind_and_the_parameters() {
    let a = digested(&[("chr1", 5)]);
    let fp = |kind: &str, k: &str| {
        let c = meta_conn();
        stamp(&c, kind, &a, &params([("k", k.to_string())])).unwrap()
    };
    assert_eq!(fp(KIND_INDEX, "23"), fp(KIND_INDEX, "23"));
    assert_ne!(fp(KIND_INDEX, "23"), fp(KIND_INDEX, "24"));
    assert_ne!(fp(KIND_INDEX, "23"), fp(KIND_REFERENCE_KMERS, "23"));
}

#[test]
fn read_identity_of_a_database_without_a_meta_table_is_empty_and_unverified() {
    let c = Connection::open_in_memory().unwrap();
    let id = read_identity(&c, KIND_INDEX).unwrap();
    assert!(id.params.is_empty());
    assert_eq!(id.builder_version, None);
    assert_eq!(id.builder_commit, None);
    assert_eq!(id.fingerprint, None);
    assert!(id.assembly.is_none());
    assert_eq!(id.content(), None);
}

#[test]
fn a_legacy_index_keeps_every_meta_row_and_reads_the_old_version_key() {
    let c = meta_conn();
    c.execute_batch(
        "INSERT INTO meta VALUES ('geac_version','0.1.0'),('kmer_size','23'),\
         ('builder_commit','abc123');",
    )
    .unwrap();
    let id = read_identity(&c, KIND_INDEX).unwrap();
    assert_eq!(id.builder_version.as_deref(), Some("0.1.0"));
    assert_eq!(id.params["kmer_size"], "23");
    assert!(id.assembly.is_none());
    // A commit without a dirty flag reads the flag as unrecorded.
    assert_eq!(
        id.builder_commit,
        Some(("abc123".to_string(), "unrecorded".to_string()))
    );
}

#[test]
fn kintsugi_version_wins_over_the_legacy_geac_version_key() {
    let c = meta_conn();
    c.execute_batch(
        "INSERT INTO meta VALUES ('geac_version','0.1.0'),('kintsugi_version','0.2.0');",
    )
    .unwrap();
    let id = read_identity(&c, KIND_INDEX).unwrap();
    assert_eq!(id.builder_version.as_deref(), Some("0.2.0"));
}

#[test]
fn the_first_of_two_meta_rows_with_one_key_wins_and_null_reads_as_empty() {
    let c = meta_conn();
    c.execute_batch("INSERT INTO meta VALUES ('kmer_size','23'),('kmer_size','31'),('note',NULL);")
        .unwrap();
    let id = read_identity(&c, KIND_INDEX).unwrap();
    assert_eq!(id.params["kmer_size"], "23");
    assert_eq!(id.params["note"], "");
}

#[test]
fn a_legacy_positions_sidecar_still_reports_its_contigs_in_chrom_id_order() {
    let c = meta_conn();
    c.execute_batch(
        "CREATE TABLE contigs (chrom_id INTEGER, name VARCHAR, length UBIGINT);
         INSERT INTO contigs VALUES (1,'chr2',6),(0,'chr1',10);",
    )
    .unwrap();
    let id = read_identity(&c, KIND_REFERENCE_POSITIONS).unwrap();
    assert_eq!(id.fingerprint, None);
    let a = id.assembly.unwrap();
    assert_eq!(
        a.contigs,
        vec![("chr1".to_string(), 10), ("chr2".to_string(), 6)]
    );
    assert!(a.md5.is_empty());
    // The same table is not read for another artifact kind.
    assert!(read_identity(&c, KIND_INDEX).unwrap().assembly.is_none());
}

#[test]
fn a_fingerprint_without_build_params_is_refused() {
    let c = meta_conn();
    c.execute_batch(
        "INSERT INTO meta VALUES ('build_fingerprint','sha256:x'),('fingerprint_schema','2');",
    )
    .unwrap();
    let e = read_identity(&c, KIND_INDEX).unwrap_err().to_string();
    assert!(e.contains("no build_params"), "{e}");
}

#[test]
fn a_fingerprint_with_non_object_build_params_is_refused() {
    let c = meta_conn();
    c.execute_batch(
        "INSERT INTO meta VALUES ('build_fingerprint','sha256:x'),('fingerprint_schema','2'),\
         ('build_params','[1,2]');",
    )
    .unwrap();
    let e = read_identity(&c, KIND_INDEX).unwrap_err().to_string();
    assert!(e.contains("not a JSON object"), "{e}");
}

#[test]
fn a_fingerprint_without_the_contig_table_is_refused() {
    let c = meta_conn();
    c.execute_batch(
        "INSERT INTO meta VALUES ('build_fingerprint','sha256:x'),('fingerprint_schema','2'),\
         ('build_params','{}');",
    )
    .unwrap();
    let e = read_identity(&c, KIND_INDEX).unwrap_err().to_string();
    assert!(e.contains("no assembly_contigs table"), "{e}");
}

#[test]
fn an_unknown_fingerprint_schema_names_the_schemas_this_build_reads() {
    let c = meta_conn();
    c.execute_batch(
        "INSERT INTO meta VALUES ('build_fingerprint','sha256:x'),('fingerprint_schema','9');",
    )
    .unwrap();
    let e = read_identity(&c, KIND_INDEX).unwrap_err().to_string();
    assert!(e.contains("schema \"9\""), "{e}");
    assert!(e.contains("reads schemas 1 and 2"), "{e}");
}

#[test]
fn a_missing_schema_row_is_reported_as_none() {
    let c = meta_conn();
    c.execute_batch("INSERT INTO meta VALUES ('build_fingerprint','sha256:x');")
        .unwrap();
    let e = read_identity(&c, KIND_INDEX).unwrap_err().to_string();
    assert!(e.contains("(none)"), "{e}");
}

#[test]
fn a_contig_without_a_valid_md5_is_refused_naming_the_contig() {
    let c = meta_conn();
    let a = digested(&[("chr1", 5), ("chr2", 7)]);
    stamp(&c, KIND_INDEX, &a, &BTreeMap::new()).unwrap();
    c.execute_batch("UPDATE assembly_contigs SET md5 = 'xyz' WHERE name = 'chr2';")
        .unwrap();
    let e = read_identity(&c, KIND_INDEX).unwrap_err().to_string();
    assert!(e.contains("no valid md5 for contig chr2"), "{e}");
    c.execute_batch("UPDATE assembly_contigs SET md5 = NULL WHERE name = 'chr2';")
        .unwrap();
    let e = read_identity(&c, KIND_INDEX).unwrap_err().to_string();
    assert!(e.contains("no valid md5 for contig chr2"), "{e}");
}

#[test]
fn a_reordered_contig_table_no_longer_matches_the_recorded_digest() {
    let c = meta_conn();
    let a = digested(&[("chr1", 5), ("chr2", 7)]);
    stamp(&c, KIND_INDEX, &a, &BTreeMap::new()).unwrap();
    c.execute_batch("UPDATE assembly_contigs SET ord = 1 - ord;")
        .unwrap();
    let e = read_identity(&c, KIND_INDEX).unwrap_err().to_string();
    assert!(e.contains("assembly_digest does not match"), "{e}");
}

#[test]
fn the_stamped_values_reach_the_provenance_array_in_order() {
    let c = meta_conn();
    let a = digested(&[("chr1", 5)]);
    let fp = stamp(&c, KIND_INDEX, &a, &params([("k", "23".to_string())])).unwrap();
    let id = read_identity(&c, KIND_INDEX).unwrap();
    let v = id.provenance_values();
    assert_eq!(v[0], "unrecorded");
    assert_eq!(v[1], crate::fusion_report::BUILD_COMMIT.to_string());
    assert_eq!(v[2], crate::fusion_report::BUILD_DIRTY.to_string());
    assert_eq!(v[3], fp);
    assert_eq!(v[4], a.describe());
    assert_eq!(v[5], a.describe_content().unwrap());
    let bp: BTreeMap<String, String> = serde_json::from_str(&v[6]).unwrap();
    assert_eq!(bp["k"], "23");
    assert_eq!(id.content(), a.describe_content());
}

fn bare_identity() -> ArtifactIdentity {
    ArtifactIdentity {
        kind: KIND_INDEX,
        builder_version: None,
        builder_commit: None,
        fingerprint: None,
        assembly: None,
        params: BTreeMap::new(),
    }
}

#[test]
fn an_identity_with_nothing_recorded_says_unrecorded_or_unverified() {
    let v = bare_identity().provenance_values();
    assert_eq!(
        v,
        [
            "unrecorded",
            "unrecorded",
            "unrecorded",
            "unverified",
            "unrecorded",
            "unverified",
            "{}"
        ]
    );
}

#[test]
fn an_identity_with_an_assembly_but_no_digests_has_unverified_content() {
    let mut id = bare_identity();
    id.assembly = Some(asm(&[("chr1", 5)]));
    id.builder_commit = Some(("deadbee".into(), "true".into()));
    let v = id.provenance_values();
    assert_eq!(v[1], "deadbee");
    assert_eq!(v[2], "true");
    assert_eq!(v[4], asm(&[("chr1", 5)]).describe());
    assert_eq!(v[5], "unverified");
}

#[test]
fn stamp_file_and_read_identity_at_round_trip_through_a_file() {
    let dir = tempfile::tempdir().unwrap();
    let p = dir.path().join("kmers.duckdb");
    {
        let c = Connection::open(&p).unwrap();
        c.execute_batch("CREATE TABLE meta (key VARCHAR, value VARCHAR);")
            .unwrap();
    }
    let a = digested(&[("chr1", 5)]);
    let fp = stamp_file(&p, KIND_REFERENCE_KMERS, &a, &BTreeMap::new()).unwrap();
    let id = read_identity_at(&p, KIND_REFERENCE_KMERS).unwrap();
    assert_eq!(id.fingerprint.as_deref(), Some(fp.as_str()));
    assert_eq!(id.assembly, Some(a));
    let e = format!("{:#}", read_identity_at(&p, KIND_INDEX).unwrap_err());
    assert!(e.contains("fusion_index"), "{e}");
    assert!(e.contains("does not match"), "{e}");
}

#[test]
fn stamp_file_of_a_missing_file_or_one_without_a_meta_table_fails_naming_it() {
    let dir = tempfile::tempdir().unwrap();
    let p = dir.path().join("empty.duckdb");
    Connection::open(&p).unwrap();
    let e = format!(
        "{:#}",
        stamp_file(&p, KIND_INDEX, &digested(&[("chr1", 5)]), &BTreeMap::new()).unwrap_err()
    );
    assert!(e.contains("failed to stamp"), "{e}");
    let e = format!(
        "{:#}",
        read_identity_at(&dir.path().join("gone.duckdb"), KIND_INDEX).unwrap_err()
    );
    assert!(e.contains("gone.duckdb"), "{e}");
}

// ---- meta rows against build parameters --------------------------------------------------

fn stamped_with_rows(rows: &str) -> Connection {
    let c = meta_conn();
    let a = digested(&[("chr1", 5)]);
    stamp(
        &c,
        KIND_INDEX,
        &a,
        &params([
            ("kmer_size", "23".to_string()),
            ("mode", "fast".to_string()),
        ]),
    )
    .unwrap();
    c.execute_batch(rows).unwrap();
    c
}

#[test]
fn meta_rows_equal_to_the_build_parameters_pass() {
    let c = stamped_with_rows("INSERT INTO meta VALUES ('kmer_size','23');");
    check_meta_rows_match_build_params(&c, Path::new("x.duckdb"), &["kmer_size"]).unwrap();
}

#[test]
fn an_edited_meta_row_is_refused_naming_the_key_and_both_values() {
    let c = stamped_with_rows("INSERT INTO meta VALUES ('kmer_size','31');");
    let e = check_meta_rows_match_build_params(&c, Path::new("x.duckdb"), &["kmer_size"])
        .unwrap_err()
        .to_string();
    assert!(e.contains("x.duckdb"), "{e}");
    assert!(e.contains("kmer_size = 31"), "{e}");
    assert!(e.contains("kmer_size = 23"), "{e}");
    assert!(e.contains("rebuild it"), "{e}");
}

#[test]
fn keys_missing_from_the_meta_rows_or_the_parameters_are_skipped() {
    let c = stamped_with_rows("INSERT INTO meta VALUES ('other','1');");
    // `mode` is a build parameter without a meta row; `other` is a meta row without a parameter.
    check_meta_rows_match_build_params(&c, Path::new("x"), &["mode", "other", "absent"]).unwrap();
}

#[test]
fn an_artifact_without_build_params_has_nothing_to_compare_and_passes() {
    let c = meta_conn();
    c.execute_batch("INSERT INTO meta VALUES ('kmer_size','31');")
        .unwrap();
    check_meta_rows_match_build_params(&c, Path::new("x"), &["kmer_size"]).unwrap();
}

#[test]
fn build_params_that_are_not_an_object_are_refused_with_the_path() {
    let c = meta_conn();
    c.execute_batch("INSERT INTO meta VALUES ('build_params','not json');")
        .unwrap();
    let e = check_meta_rows_match_build_params(&c, Path::new("idx.duckdb"), &["k"])
        .unwrap_err()
        .to_string();
    assert!(
        e.contains("idx.duckdb") && e.contains("not a JSON object"),
        "{e}"
    );
}

// ---- run identity summaries --------------------------------------------------------------

fn run_identity(reference: Result<Assembly, String>, bam: Result<Assembly, String>) -> RunIdentity {
    RunIdentity {
        index: bare_identity(),
        reference_kmers: None,
        reference_positions: None,
        reference,
        bam,
        assembly_check: String::new(),
        content: ContentCheck {
            check: String::new(),
            digest: String::new(),
        },
    }
}

#[test]
fn artifact_values_are_none_for_an_absent_artifact_and_the_provenance_otherwise() {
    assert_eq!(RunIdentity::artifact_values(None), ["none"; 7]);
    let id = bare_identity();
    assert_eq!(
        RunIdentity::artifact_values(Some(&id)),
        id.provenance_values()
    );
}

#[test]
fn side_value_is_the_assembly_description_or_the_reason() {
    let a = asm(&[("chr1", 5)]);
    assert_eq!(RunIdentity::side_value(&Ok(a.clone())), a.describe());
    assert_eq!(RunIdentity::side_value(&Err("none".into())), "none");
}

#[test]
fn reference_content_says_not_digested_without_digests() {
    let a = digested(&[("chr1", 5)]);
    let r = run_identity(Ok(a.clone()), Err("x".into()));
    assert_eq!(r.reference_content(), a.describe_content().unwrap());
    let r = run_identity(Ok(asm(&[("chr1", 5)])), Err("x".into()));
    assert_eq!(r.reference_content(), "not digested");
    let r = run_identity(Err("none".into()), Err("x".into()));
    assert_eq!(r.reference_content(), "none");
}

fn bam_content(a: Result<Assembly, String>) -> String {
    run_identity(Err("none".into()), a).bam_content()
}

#[test]
fn bam_content_reports_a_failure_reason_unchanged() {
    assert_eq!(
        bam_content(Err("no @SQ lines (unaligned input or FASTQ)".into())),
        "no @SQ lines (unaligned input or FASTQ)"
    );
}

#[test]
fn bam_content_without_any_m5_says_none_was_compared() {
    assert_eq!(
        bam_content(Ok(asm(&[("chr1", 5)]))),
        "not compared: no @SQ line carries M5"
    );
}

#[test]
fn bam_content_with_every_line_digested_is_the_content_description() {
    let a = with_md5(
        asm(&[("chr1", 5), ("chr2", 6)]),
        &[("chr1", &hex32('a')), ("chr2", &hex32('b'))],
    );
    assert_eq!(bam_content(Ok(a.clone())), a.describe_content().unwrap());
}

#[test]
fn bam_content_with_some_lines_digested_counts_them() {
    let a = with_md5(asm(&[("chr1", 5), ("chr2", 6)]), &[("chr1", &hex32('a'))]);
    assert_eq!(
        bam_content(Ok(a)),
        "M5 on 1 of 2 @SQ lines; those are compared"
    );
}

#[test]
fn bam_content_names_one_malformed_tag_in_the_singular() {
    let mut a = asm(&[("chr1", 5)]);
    a.md5_malformed = vec!["chr1".into()];
    assert_eq!(
        bam_content(Ok(a)),
        "not compared: 1 malformed @SQ M5 tag (not 32 hex digits) not compared: chr1"
    );
}

#[test]
fn bam_content_shows_five_malformed_names_then_an_ellipsis() {
    let mut a = asm(&[]);
    a.md5_malformed = (1..=7).map(|i| format!("c{i}")).collect();
    assert_eq!(
        bam_content(Ok(a)),
        "not compared: 7 malformed @SQ M5 tags (not 32 hex digits) not compared: \
         c1, c2, c3, c4, c5, ..."
    );
}

#[test]
fn bam_content_appends_malformed_tags_after_the_digested_part() {
    let mut a = with_md5(asm(&[("chr1", 5), ("chr2", 6)]), &[("chr1", &hex32('a'))]);
    a.md5_malformed = vec!["chr2".into()];
    assert_eq!(
        bam_content(Ok(a)),
        "M5 on 1 of 2 @SQ lines; those are compared; 1 malformed @SQ M5 tag (not 32 hex digits) \
         not compared: chr2"
    );
}

// ---- files: FASTA, BAM, index ------------------------------------------------------------

/// Write a FASTA with one sequence line per contig and its `.fai`.
fn write_fasta(dir: &Path, name: &str, contigs: &[(&str, &str)]) -> PathBuf {
    let fa = dir.join(name);
    let mut text = String::new();
    let mut fai = String::new();
    for (n, seq) in contigs {
        text.push_str(&format!(">{n}\n"));
        let offset = text.len();
        text.push_str(&format!("{seq}\n"));
        fai.push_str(&format!(
            "{n}\t{}\t{offset}\t{}\t{}\n",
            seq.len(),
            seq.len(),
            seq.len() + 1
        ));
    }
    std::fs::write(&fa, text).unwrap();
    std::fs::write(dir.join(format!("{name}.fai")), fai).unwrap();
    fa
}

/// Write an empty BAM whose header holds the given `@SQ` lines (name, length, optional M5).
fn write_bam(path: &Path, sq: &[(&str, u64, Option<&str>)]) {
    use rust_htslib::bam;
    let mut header = bam::Header::new();
    for (n, l, m5) in sq {
        let mut rec = bam::header::HeaderRecord::new(b"SQ");
        rec.push_tag(b"SN", *n).push_tag(b"LN", *l);
        if let Some(m) = m5 {
            rec.push_tag(b"M5", *m);
        }
        header.push_record(&rec);
    }
    drop(bam::Writer::from_path(path, &header, bam::Format::Bam).unwrap());
}

#[test]
fn from_fasta_digests_every_contig_in_fai_order_as_sam_m5() {
    let dir = tempfile::tempdir().unwrap();
    let fa = write_fasta(
        dir.path(),
        "r.fa",
        &[("chr2", "acgtacgtac"), ("chr1", "ACGTAC")],
    );
    let a = Assembly::from_fasta(&fa).unwrap();
    assert_eq!(
        a.contigs,
        vec![("chr2".to_string(), 10), ("chr1".to_string(), 6)]
    );
    assert_eq!(a.md5["chr2"], MD5_ACGTACGTAC);
    assert_eq!(a.md5["chr1"], MD5_ACGTAC);
    assert!(a.md5_malformed.is_empty());
}

#[test]
fn from_fasta_without_a_fai_names_the_missing_index() {
    let dir = tempfile::tempdir().unwrap();
    let fa = dir.path().join("r.fa");
    std::fs::write(&fa, ">chr1\nACGT\n").unwrap();
    let e = format!("{:#}", Assembly::from_fasta(&fa).unwrap_err());
    assert!(e.contains("r.fa.fai"), "{e}");
}

#[test]
fn digest_reference_gives_the_same_assembly_whatever_the_thread_count() {
    let dir = tempfile::tempdir().unwrap();
    let fa = write_fasta(
        dir.path(),
        "r.fa",
        &[("chr1", "ACGTAC"), ("chr2", "ACGTACGTAC")],
    );
    let one = digest_reference(&fa, 1).unwrap();
    let three = digest_reference(&fa, 3).unwrap();
    assert_eq!(one, three);
    assert_eq!(one, Assembly::from_fasta(&fa).unwrap());
}

#[test]
fn digest_reference_of_an_unindexed_fasta_names_the_reference() {
    let dir = tempfile::tempdir().unwrap();
    let fa = dir.path().join("r.fa");
    std::fs::write(&fa, ">chr1\nACGT\n").unwrap();
    let e = format!("{:#}", digest_reference(&fa, 1).unwrap_err());
    assert!(e.contains("cannot digest --reference"), "{e}");
}

fn genotype_check(
    fasta_contigs: &[(&str, &str)],
    bam: Option<&[(&str, u64, Option<&str>)]>,
) -> anyhow::Result<(String, String)> {
    let dir = tempfile::tempdir().unwrap();
    let fa = write_fasta(dir.path(), "r.fa", fasta_contigs);
    let bam_path = bam.map(|sq| {
        let p = dir.path().join("in.bam");
        write_bam(&p, sq);
        p
    });
    check_genotype_reference(&fa, bam_path.as_deref())
}

#[test]
fn genotype_reference_without_a_bam_is_not_compared() {
    let (content, check) = genotype_check(&[("chr1", "ACGTAC")], None).unwrap();
    assert!(content.ends_with("(1 contigs)"), "{content}");
    assert_eq!(check, "not compared: FASTQ input has no header");
}

#[test]
fn genotype_reference_with_matching_lengths_and_no_m5_compares_lengths_only() {
    let (_, check) = genotype_check(&[("chr1", "ACGTAC")], Some(&[("chr1", 6, None)])).unwrap();
    assert_eq!(
        check,
        "BAM header lengths consistent; content not compared: no @SQ M5"
    );
}

#[test]
fn genotype_reference_verifies_contigs_whose_m5_matches() {
    let (_, check) = genotype_check(
        &[("chr1", "ACGTAC"), ("chr2", "ACGTACGTAC")],
        Some(&[("chr1", 6, Some(MD5_ACGTAC)), ("chr2", 10, None)]),
    )
    .unwrap();
    assert_eq!(
        check,
        "verified against the BAM header's @SQ M5 (1 contigs compared)"
    );
}

#[test]
fn genotype_reference_refuses_a_matching_length_with_a_different_m5() {
    let e = genotype_check(
        &[("chr1", "ACGTAC")],
        Some(&[("chr1", 6, Some(MD5_ACGTACGTAC))]),
    )
    .unwrap_err()
    .to_string();
    assert!(e.contains("not one assembly"), "{e}");
    assert!(e.contains("holds different bases"), "{e}");
}

#[test]
fn genotype_reference_refuses_a_different_contig_length() {
    let e = genotype_check(&[("chr1", "ACGTAC")], Some(&[("chr1", 7, None)]))
        .unwrap_err()
        .to_string();
    assert!(
        e.contains("contig chr1 is 6 bp in one and 7 bp in the other"),
        "{e}"
    );
}

#[test]
fn genotype_reference_notes_another_naming_and_no_shared_name() {
    let (_, check) = genotype_check(&[("chr1", "ACGTAC")], Some(&[("1", 6, None)])).unwrap();
    assert_eq!(
        check,
        "not compared: the BAM header names contigs another way"
    );
    let (_, check) = genotype_check(&[("chr1", "ACGTAC")], Some(&[("other", 6, None)])).unwrap();
    assert_eq!(check, "not compared: the BAM header shares no contig name");
}

#[test]
fn genotype_reference_explains_a_header_without_sq_lines_or_an_unreadable_bam() {
    let (_, check) = genotype_check(&[("chr1", "ACGTAC")], Some(&[])).unwrap();
    assert_eq!(
        check,
        "not compared: BAM header: no @SQ lines (unaligned input or FASTQ)"
    );
    let dir = tempfile::tempdir().unwrap();
    let fa = write_fasta(dir.path(), "r.fa", &[("chr1", "ACGTAC")]);
    let junk = dir.path().join("junk.bam");
    std::fs::write(&junk, b"not a bam").unwrap();
    let (_, check) = check_genotype_reference(&fa, Some(&junk)).unwrap();
    assert_eq!(
        check,
        "not compared: BAM header: unreadable here (the scan reports it)"
    );
}

// ---- check_run ---------------------------------------------------------------------------

struct Run {
    dir: tempfile::TempDir,
}

impl Run {
    fn new() -> Self {
        Run {
            dir: tempfile::tempdir().unwrap(),
        }
    }

    fn p(&self, name: &str) -> PathBuf {
        self.dir.path().join(name)
    }

    /// A stamped artifact of `kind` over `assembly`, with a `genes` table naming `genes_on`.
    fn artifact(
        &self,
        name: &str,
        kind: &str,
        assembly: &Assembly,
        extra: &[(&str, &str)],
        genes_on: &[&str],
    ) -> PathBuf {
        let path = self.p(name);
        {
            let c = Connection::open(&path).unwrap();
            c.execute_batch(
                "CREATE TABLE meta (key VARCHAR, value VARCHAR); CREATE TABLE genes (chrom VARCHAR);",
            )
            .unwrap();
            for g in genes_on {
                c.execute("INSERT INTO genes VALUES (?)", [g]).unwrap();
            }
            let p: BTreeMap<String, String> = extra
                .iter()
                .map(|(k, v)| (k.to_string(), v.to_string()))
                .collect();
            stamp(&c, kind, assembly, &p).unwrap();
        }
        path
    }

    fn args(&self, extra: &[&str]) -> crate::cli::FusionsArgs {
        let mut argv: Vec<String> = [
            "kintsugi",
            "fusions",
            "--bam",
            self.p("in.bam").to_str().unwrap(),
            "--sample-id",
            "S",
            "--index",
            self.p("index.duckdb").to_str().unwrap(),
            "--output",
            self.p("S1.fusions.parquet").to_str().unwrap(),
            "--threads",
            "2",
        ]
        .map(String::from)
        .to_vec();
        argv.extend(extra.iter().map(|e| e.to_string()));
        // `--reference-positions` requires `--reference-kmers`; a path that does not exist is
        // skipped by the identity check, so it stands in when a test names no filter.
        if extra.contains(&"--reference-positions") && !extra.contains(&"--reference-kmers") {
            argv.push("--reference-kmers".into());
            argv.push(self.p("no_such_kmers.duckdb").to_str().unwrap().to_string());
        }
        match <crate::cli::Cli as clap::Parser>::parse_from(argv).command {
            crate::cli::Command::Fusions(a) => a,
            _ => panic!("fusions"),
        }
    }
}

const CHR1: &str = "ACGTACGTAC";
const CHR2: &str = "ACGTAC";

/// A run whose index, reference and BAM header all describe chr1 and chr2 of one FASTA.
fn consistent_run() -> (Run, Assembly) {
    let r = Run::new();
    let fa = write_fasta(r.dir.path(), "ref.fa", &[("chr1", CHR1), ("chr2", CHR2)]);
    let a = Assembly::from_fasta(&fa).unwrap();
    r.artifact("index.duckdb", KIND_INDEX, &a, &[], &["chr1"]);
    write_bam(&r.p("in.bam"), &[("chr1", 10, None), ("chr2", 6, None)]);
    (r, a)
}

#[test]
fn a_run_whose_index_reference_and_bam_agree_is_consistent_and_content_verified() {
    let (r, a) = consistent_run();
    let id = check_run(&r.args(&["--reference", r.p("ref.fa").to_str().unwrap()])).unwrap();
    assert_eq!(
        id.assembly_check,
        "consistent: fusion index, --reference, BAM header"
    );
    assert_eq!(id.index.assembly.as_ref(), Some(&a));
    assert_eq!(id.reference.as_ref().unwrap(), &a);
    assert_eq!(id.bam.as_ref().unwrap().contigs, a.contigs);
    // The BAM header carries no M5, so only the index and --reference were compared by content.
    assert_eq!(
        id.content.check,
        "verified: fusion index, --reference (2 contigs compared); not compared: \
         BAM header (no @SQ M5)"
    );
    assert_ne!(id.content.digest, "none");
}

#[test]
fn a_bam_header_with_matching_m5_tags_is_verified_by_content() {
    let (r, _) = consistent_run();
    write_bam(
        &r.p("in.bam"),
        &[
            ("chr1", 10, Some(MD5_ACGTACGTAC)),
            ("chr2", 6, Some(MD5_ACGTAC)),
        ],
    );
    let id = check_run(&r.args(&["--reference", r.p("ref.fa").to_str().unwrap()])).unwrap();
    assert_eq!(
        id.content.check,
        "verified: fusion index, --reference, BAM header (2 contigs compared)"
    );
    assert_eq!(id.bam_content(), id.reference_content());
}

#[test]
fn a_bam_whose_m5_differs_from_the_reference_is_refused_as_another_assembly() {
    let (r, _) = consistent_run();
    write_bam(
        &r.p("in.bam"),
        &[("chr1", 10, Some(&hex32('c'))), ("chr2", 6, None)],
    );
    let e = check_run(&r.args(&["--reference", r.p("ref.fa").to_str().unwrap()]))
        .unwrap_err()
        .to_string();
    assert!(e.contains("not built on one assembly"), "{e}");
    assert!(e.contains("holds different bases"), "{e}");
}

#[test]
fn a_contig_length_conflict_names_the_two_sides() {
    let (r, _) = consistent_run();
    write_bam(&r.p("in.bam"), &[("chr1", 11, None), ("chr2", 6, None)]);
    let e = check_run(&r.args(&[])).unwrap_err().to_string();
    assert!(e.contains("fusion index vs BAM header"), "{e}");
    assert!(
        e.contains("contig chr1 is 10 bp in one and 11 bp in the other"),
        "{e}"
    );
}

#[test]
fn a_bam_naming_contigs_without_chr_is_refused_as_another_naming() {
    let (r, _) = consistent_run();
    write_bam(&r.p("in.bam"), &[("1", 10, None), ("2", 6, None)]);
    let e = check_run(&r.args(&[])).unwrap_err().to_string();
    assert!(e.contains("name their contigs differently"), "{e}");
    assert!(
        e.contains("fusion index names a contig `chr1` where BAM header names it `1`"),
        "{e}"
    );
}

#[test]
fn a_reference_without_a_fai_is_listed_among_the_sides_with_no_contig_list() {
    let (r, _) = consistent_run();
    std::fs::write(r.p("plain.fa"), ">chr1\nACGTACGTAC\n").unwrap();
    let id = check_run(&r.args(&["--reference", r.p("plain.fa").to_str().unwrap()])).unwrap();
    assert_eq!(
        id.reference.as_ref().unwrap_err(),
        "no readable .fai beside --reference; not compared"
    );
    assert_eq!(
        id.assembly_check,
        "consistent: fusion index, BAM header; no contig list: --reference"
    );
    assert!(
        id.content.check.contains("--reference (no readable .fai"),
        "{}",
        id.content.check
    );
}

#[test]
fn a_fastq_run_has_no_bam_side_and_compares_the_remaining_sides() {
    let (r, _) = consistent_run();
    let mut args = r.args(&["--reference", r.p("ref.fa").to_str().unwrap()]);
    args.bam = None;
    let id = check_run(&args).unwrap();
    assert_eq!(
        id.assembly_check,
        "consistent: fusion index, --reference; no contig list: BAM header"
    );
    assert_eq!(
        id.bam.as_ref().unwrap_err(),
        "no @SQ lines (unaligned input or FASTQ)"
    );
}

#[test]
fn a_run_with_only_an_index_has_nothing_to_compare() {
    let (r, _) = consistent_run();
    let mut args = r.args(&[]);
    args.bam = None;
    let id = check_run(&args).unwrap();
    assert_eq!(
        id.assembly_check,
        "nothing to compare; no contig list: BAM header"
    );
    assert_eq!(id.content.digest, "none");
    assert!(
        id.content.check.starts_with("no sequence content compared"),
        "{}",
        id.content.check
    );
}

#[test]
fn an_unfingerprinted_index_is_refused_by_default_and_run_when_allowed() {
    let r = Run::new();
    {
        let c = Connection::open(r.p("index.duckdb")).unwrap();
        c.execute_batch(
            "CREATE TABLE meta (key VARCHAR, value VARCHAR); CREATE TABLE genes (chrom VARCHAR);",
        )
        .unwrap();
    }
    write_bam(&r.p("in.bam"), &[("chr1", 10, None)]);
    let e = check_run(&r.args(&[])).unwrap_err().to_string();
    assert!(e.contains("--require-artifact-fingerprints"), "{e}");
    assert!(
        e.contains("the fusion index has no build fingerprint"),
        "{e}"
    );
    assert!(e.contains("so its identity"), "{e}");
    let id = check_run(&r.args(&["--require-artifact-fingerprints", "false"])).unwrap();
    assert_eq!(id.index.provenance_values()[3], "unverified");
    assert!(
        id.content
            .check
            .contains("fusion index (content unverified"),
        "{}",
        id.content.check
    );
}

#[test]
fn two_unfingerprinted_artifacts_are_refused_in_the_plural() {
    let r = Run::new();
    for name in ["index.duckdb", "kmers.duckdb"] {
        let c = Connection::open(r.p(name)).unwrap();
        c.execute_batch(
            "CREATE TABLE meta (key VARCHAR, value VARCHAR); CREATE TABLE genes (chrom VARCHAR);",
        )
        .unwrap();
    }
    write_bam(&r.p("in.bam"), &[("chr1", 10, None)]);
    let e = check_run(&r.args(&["--reference-kmers", r.p("kmers.duckdb").to_str().unwrap()]))
        .unwrap_err()
        .to_string();
    assert!(
        e.contains("the fusion index, reference k-mer filter have no build fingerprint"),
        "{e}"
    );
    assert!(e.contains("so their identity"), "{e}");
}

/// Rewrite a stamped artifact as fingerprint schema 1: contig names and lengths only.
fn downgrade_to_schema_1(path: &Path, a: &Assembly) {
    let c = Connection::open(path).unwrap();
    let digest = a.digest();
    let params: String = c
        .query_row(
            "SELECT value FROM meta WHERE key = 'build_params'",
            [],
            |r| r.get(0),
        )
        .unwrap();
    let material = format!(
        "kintsugi artifact fingerprint v1\nartifact={KIND_INDEX}\nassembly={digest}\nparams={params}\n"
    );
    let fp = sha256_tagged(material.as_bytes());
    c.execute(
        "UPDATE meta SET value = '1' WHERE key = 'fingerprint_schema'",
        [],
    )
    .unwrap();
    c.execute(
        "UPDATE meta SET value = ? WHERE key = 'assembly_digest'",
        [digest.as_str()],
    )
    .unwrap();
    c.execute(
        "UPDATE meta SET value = ? WHERE key = 'build_fingerprint'",
        [fp.as_str()],
    )
    .unwrap();
}

#[test]
fn a_schema_1_index_is_refused_by_default_for_having_no_sequence_digests() {
    let (r, a) = consistent_run();
    downgrade_to_schema_1(&r.p("index.duckdb"), &a);
    let e = check_run(&r.args(&[])).unwrap_err().to_string();
    assert!(
        e.contains(
            "the fusion index carries no per-contig sequence digests (fingerprint schema 1)"
        ),
        "{e}"
    );
    let id = check_run(&r.args(&["--require-artifact-fingerprints", "false"])).unwrap();
    assert!(id.index.fingerprint.is_some());
    assert_eq!(id.index.content(), None);
    assert_eq!(id.index.provenance_values()[5], "unverified");
    assert_eq!(id.assembly_check, "consistent: fusion index, BAM header");
}

#[test]
fn a_mix_of_unfingerprinted_and_schema_1_artifacts_is_described_in_one_refusal() {
    let (r, a) = consistent_run();
    downgrade_to_schema_1(&r.p("index.duckdb"), &a);
    {
        let c = Connection::open(r.p("kmers.duckdb")).unwrap();
        c.execute_batch("CREATE TABLE meta (key VARCHAR, value VARCHAR);")
            .unwrap();
    }
    let e = check_run(&r.args(&["--reference-kmers", r.p("kmers.duckdb").to_str().unwrap()]))
        .unwrap_err()
        .to_string();
    assert!(
        e.contains(
            "the reference k-mer filter has no build fingerprint; the fusion index carries no"
        ),
        "{e}"
    );
    assert!(e.contains("so their identity"), "{e}");
}

#[test]
fn a_positions_sidecar_at_a_non_default_stride_is_refused_unless_fingerprints_are_optional() {
    let (r, a) = consistent_run();
    r.artifact(
        "positions.duckdb",
        KIND_REFERENCE_POSITIONS,
        &a,
        &[("sample_mod", "7")],
        &[],
    );
    let pos = r.p("positions.duckdb");
    let e = check_run(&r.args(&["--reference-positions", pos.to_str().unwrap()]))
        .unwrap_err()
        .to_string();
    assert!(e.contains("sampling stride 7"), "{e}");
    assert!(e.contains("default is stride 4"), "{e}");
    check_run(&r.args(&[
        "--reference-positions",
        pos.to_str().unwrap(),
        "--require-artifact-fingerprints",
        "false",
    ]))
    .unwrap();
}

#[test]
fn a_positions_sidecar_at_the_default_stride_passes() {
    let (r, a) = consistent_run();
    r.artifact(
        "positions.duckdb",
        KIND_REFERENCE_POSITIONS,
        &a,
        &[("sample_mod", "4")],
        &[],
    );
    let pos = r.p("positions.duckdb");
    let id = check_run(&r.args(&["--reference-positions", pos.to_str().unwrap()])).unwrap();
    assert!(id.reference_positions.is_some());
    assert_eq!(
        id.assembly_check,
        "consistent: fusion index, reference positions sidecar, BAM header"
    );
}

#[test]
fn a_positions_sidecar_without_a_recorded_stride_is_refused_as_unrecorded() {
    let (r, a) = consistent_run();
    r.artifact("positions.duckdb", KIND_REFERENCE_POSITIONS, &a, &[], &[]);
    let pos = r.p("positions.duckdb");
    let e = check_run(&r.args(&["--reference-positions", pos.to_str().unwrap()]))
        .unwrap_err()
        .to_string();
    assert!(e.contains("sampling stride unrecorded"), "{e}");
}

#[test]
fn a_positions_sidecar_sharing_no_contig_name_with_the_bam_is_refused() {
    let (r, _) = consistent_run();
    let other = digested(&[("alpha", 3)]);
    r.artifact(
        "positions.duckdb",
        KIND_REFERENCE_POSITIONS,
        &other,
        &[("sample_mod", "4")],
        &[],
    );
    let pos = r.p("positions.duckdb");
    let e = check_run(&r.args(&["--reference-positions", pos.to_str().unwrap()]))
        .unwrap_err()
        .to_string();
    assert!(e.contains("share no contig name"), "{e}");
    assert!(
        e.contains("fusion index / reference positions sidecar"),
        "{e}"
    );
}

#[test]
fn a_bam_sharing_no_contig_name_with_the_index_only_warns_and_is_recorded() {
    let r = Run::new();
    let a = digested(&[("chr1", 10)]);
    // No genes, so the gene-chromosome check has nothing to look up.
    r.artifact("index.duckdb", KIND_INDEX, &a, &[], &[]);
    write_bam(&r.p("in.bam"), &[("alpha", 10, None)]);
    let id = check_run(&r.args(&[])).unwrap();
    assert_eq!(
        id.assembly_check,
        "consistent: fusion index, BAM header; not comparable: fusion index / BAM header"
    );
}

#[test]
fn an_artifact_sharing_no_contig_name_with_the_reference_is_refused() {
    let r = Run::new();
    let a = digested(&[("alpha", 10)]);
    r.artifact("index.duckdb", KIND_INDEX, &a, &[], &[]);
    write_fasta(r.dir.path(), "ref.fa", &[("chr1", CHR1)]);
    write_bam(&r.p("in.bam"), &[("chr1", 10, None)]);
    let e = check_run(&r.args(&["--reference", r.p("ref.fa").to_str().unwrap()]))
        .unwrap_err()
        .to_string();
    assert!(e.contains("share no contig name"), "{e}");
    assert!(e.contains("fusion index / --reference"), "{e}");
}

#[test]
fn genes_on_a_contig_missing_from_the_bam_header_are_refused() {
    let r = Run::new();
    let a = digested(&[("chr1", 10), ("chr2", 6)]);
    r.artifact("index.duckdb", KIND_INDEX, &a, &[], &["chr1", "chr2"]);
    write_bam(&r.p("in.bam"), &[("chr1", 10, None)]);
    let e = check_run(&r.args(&[])).unwrap_err().to_string();
    assert!(
        e.contains("BAM header lacks 1 of the index's gene chromosomes (chr2)"),
        "{e}"
    );
    assert!(!e.contains("different `chr` convention"), "{e}");
}

#[test]
fn a_missing_gene_contig_that_exists_with_another_chr_spelling_is_called_a_naming_issue() {
    let r = Run::new();
    // The index and the BAM share chr1 only, so they compare; gene chromosome chr2 exists in the
    // BAM as `2`.
    let a = digested(&[("chr1", 10), ("chr2", 6)]);
    r.artifact("index.duckdb", KIND_INDEX, &a, &[], &["chr2"]);
    write_bam(&r.p("in.bam"), &[("chr1", 10, None), ("2", 6, None)]);
    let e = check_run(&r.args(&[])).unwrap_err().to_string();
    assert!(
        e.contains("BAM header lacks 1 of the index's gene chromosome"),
        "{e}"
    );
    assert!(
        e.contains("it names them with a different `chr` convention"),
        "{e}"
    );
}

#[test]
fn more_than_five_missing_gene_contigs_are_abbreviated_with_a_count() {
    let r = Run::new();
    let names: Vec<String> = (1..=8).map(|i| format!("c{i}")).collect();
    let contigs: Vec<(&str, u64)> = names.iter().map(|n| (n.as_str(), 5)).collect();
    let a = digested(&contigs);
    let genes: Vec<&str> = names.iter().map(String::as_str).collect();
    r.artifact("index.duckdb", KIND_INDEX, &a, &[], &genes);
    write_bam(&r.p("in.bam"), &[("c1", 5, None)]);
    let e = check_run(&r.args(&[])).unwrap_err().to_string();
    assert!(
        e.contains("lacks 7 of the index's gene chromosomes (c2, c3, c4, c5, c6 and 2 more)"),
        "{e}"
    );
}

#[test]
fn a_gene_table_with_one_chromosome_is_named_in_the_singular() {
    let r = Run::new();
    let a = digested(&[("chr1", 10)]);
    r.artifact("index.duckdb", KIND_INDEX, &a, &[], &["chr9"]);
    write_bam(&r.p("in.bam"), &[("chr1", 10, None)]);
    let e = check_run(&r.args(&[])).unwrap_err().to_string();
    assert!(e.contains("gene chromosome (chr9)"), "{e}");
}

#[test]
fn a_vcf_output_needs_every_primary_contig_of_the_sidecar_in_the_reference() {
    let r = Run::new();
    let seqs: Vec<(String, &str)> = (1..=7).map(|i| (format!("chr{i}"), CHR2)).collect();
    let all: Vec<(&str, &str)> = seqs.iter().map(|(n, s)| (n.as_str(), *s)).collect();
    let full = write_fasta(r.dir.path(), "full.fa", &all);
    let a_full = Assembly::from_fasta(&full).unwrap();
    write_fasta(r.dir.path(), "ref.fa", &[("chr1", CHR2)]);
    let a_ref = Assembly::from_fasta(&r.p("ref.fa")).unwrap();
    r.artifact("index.duckdb", KIND_INDEX, &a_ref, &[], &["chr1"]);
    r.artifact(
        "positions.duckdb",
        KIND_REFERENCE_POSITIONS,
        &a_full,
        &[("sample_mod", "4")],
        &[],
    );
    write_bam(&r.p("in.bam"), &[("chr1", 6, None)]);
    let ref_fa = r.p("ref.fa");
    let positions = r.p("positions.duckdb");
    let base = [
        "--reference",
        ref_fa.to_str().unwrap(),
        "--reference-positions",
        positions.to_str().unwrap(),
    ];
    // Without --vcf-output the partial reference is accepted.
    check_run(&r.args(&base)).unwrap();
    let mut with_vcf = base.to_vec();
    let vcf = r.p("S1.fusions.vcf.gz");
    with_vcf.extend(["--vcf-output", vcf.to_str().unwrap()]);
    let e = check_run(&r.args(&with_vcf)).unwrap_err().to_string();
    assert!(e.contains("--vcf-output"), "{e}");
    assert!(
        e.contains("6 chromosomes --reference does not hold (chr2, chr3, chr4, chr5, chr6, ...)"),
        "{e}"
    );
}

#[test]
fn a_vcf_output_ignores_sidecar_contigs_that_are_not_primary() {
    let r = Run::new();
    let full = write_fasta(
        r.dir.path(),
        "full.fa",
        &[("chr1", CHR2), ("chrUn_decoy", CHR2)],
    );
    let a_full = Assembly::from_fasta(&full).unwrap();
    write_fasta(r.dir.path(), "ref.fa", &[("chr1", CHR2)]);
    let a_ref = Assembly::from_fasta(&r.p("ref.fa")).unwrap();
    r.artifact("index.duckdb", KIND_INDEX, &a_ref, &[], &["chr1"]);
    r.artifact(
        "positions.duckdb",
        KIND_REFERENCE_POSITIONS,
        &a_full,
        &[("sample_mod", "4")],
        &[],
    );
    write_bam(&r.p("in.bam"), &[("chr1", 6, None)]);
    let vcf = r.p("S1.fusions.vcf.gz");
    check_run(&r.args(&[
        "--reference",
        r.p("ref.fa").to_str().unwrap(),
        "--reference-positions",
        r.p("positions.duckdb").to_str().unwrap(),
        "--vcf-output",
        vcf.to_str().unwrap(),
    ]))
    .unwrap();
}

#[test]
fn a_reference_k_mer_filter_that_does_not_exist_yet_is_skipped() {
    let (r, _) = consistent_run();
    let id =
        check_run(&r.args(&["--reference-kmers", r.p("absent.duckdb").to_str().unwrap()])).unwrap();
    assert!(id.reference_kmers.is_none());
}

#[test]
fn an_unreadable_index_is_reported_with_its_role() {
    let r = Run::new();
    std::fs::write(r.p("index.duckdb"), b"not a database").unwrap();
    write_bam(&r.p("in.bam"), &[("chr1", 10, None)]);
    let e = format!("{:#}", check_run(&r.args(&[])).unwrap_err());
    assert!(e.contains("cannot read the fusion index's identity"), "{e}");
}

#[test]
fn an_unreadable_bam_is_a_side_without_a_contig_list_not_an_error() {
    let (r, _) = consistent_run();
    std::fs::write(r.p("in.bam"), b"junk").unwrap();
    let id = check_run(&r.args(&[])).unwrap();
    assert_eq!(
        id.bam.as_ref().unwrap_err(),
        "unreadable here (the scan reports it)"
    );
    assert_eq!(
        id.assembly_check,
        "nothing to compare; no contig list: BAM header"
    );
}
