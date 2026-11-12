//! Artifact identity at load (docs/CONFIGURATION.md, Artifact identity): every artifact the builders
//! write carries a build fingerprint that reaches provenance; a definite assembly mismatch
//! between the artifacts or against the BAM header is refused; an artifact built before
//! fingerprints loads with exactly one warning and reads `unverified`, unless
//! `--require-artifact-fingerprints` refuses it. Under fingerprint schema 2 each artifact also
//! carries every contig's SAM `M5`; `--reference` is digested on every run and the BAM header's
//! `@SQ M5` read when present, and a contig that two sides name with the same length but
//! different bases is refused. A schema-1 artifact loads with its content `unverified`.

#[allow(dead_code)]
mod common;

use common::{assert_kintsugi_success, fusions_args, run_kintsugi};
use rust_htslib::bam;
use std::path::{Path, PathBuf};
use tempfile::TempDir;

fn gen_seq(seed: u64, n: usize) -> String {
    let mut x = seed | 1;
    (0..n)
        .map(|_| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            b"ACGT"[(x & 3) as usize] as char
        })
        .collect()
}

/// A one-contig reference (`chr1` of `seq`'s length) with its `.fai`, under `name`.
fn write_fasta(dir: &Path, name: &str, seq: &str) -> PathBuf {
    write_fasta_contig(dir, name, "chr1", seq)
}

/// A one-contig reference whose contig is called `contig`, with its `.fai`.
fn write_fasta_contig(dir: &Path, name: &str, contig: &str, seq: &str) -> PathBuf {
    let fa = dir.join(name);
    std::fs::write(&fa, format!(">{contig}\n{seq}\n")).unwrap();
    std::fs::write(
        dir.join(format!("{name}.fai")),
        format!(
            "{contig}\t{}\t{}\t{}\t{}\n",
            seq.len(),
            contig.len() + 2,
            seq.len(),
            seq.len() + 1
        ),
    )
    .unwrap();
    fa
}

struct Fixture {
    _dir: TempDir,
    root: PathBuf,
    fasta: PathBuf,
    index: PathBuf,
    filter: PathBuf,
    positions: PathBuf,
    seq: String,
}

/// Two genes on chr1, one chimeric fragment, and every artifact built from the same FASTA.
fn fixture() -> Fixture {
    let dir = TempDir::new().unwrap();
    let root = dir.path().to_path_buf();
    let gene_a = gen_seq(2, 300);
    let gene_b = gen_seq(4, 300);
    let seq = format!(
        "{}{gene_a}{}{gene_b}{}",
        gen_seq(1, 100),
        gen_seq(3, 200),
        gen_seq(5, 100)
    );
    let fasta = write_fasta(&root, "ref.fa", &seq);
    let gtf = root.join("genes.gtf");
    std::fs::write(
        &gtf,
        "chr1\tt\tgene\t101\t400\t.\t+\t.\tgene_name \"GENEA\";\n\
         chr1\tt\tgene\t601\t900\t.\t+\t.\tgene_name \"GENEB\";\n",
    )
    .unwrap();
    let index = root.join("idx.duckdb");
    let filter = root.join("ref.kmers.duckdb");
    let positions = root.join("ref.positions.duckdb");
    let (f, g, i, r, p) = (
        fasta.to_str().unwrap(),
        gtf.to_str().unwrap(),
        index.to_str().unwrap(),
        filter.to_str().unwrap(),
        positions.to_str().unwrap(),
    );
    assert_kintsugi_success(&[
        "build-fusion-index",
        "--gene-annotation",
        g,
        "--fasta",
        f,
        "--output",
        i,
    ]);
    assert_kintsugi_success(&["build-reference-kmers", "--fasta", f, "--output", r]);
    assert_kintsugi_success(&[
        "build-reference-positions",
        "--fasta",
        f,
        "--output",
        p,
        "--sample-mod",
        "4",
    ]);
    let fx = Fixture {
        _dir: dir,
        root,
        fasta,
        index,
        filter,
        positions,
        seq,
    };
    write_bam(&fx, "reads.bam", fx.seq.len() as i64, &gene_a, &gene_b);
    fx
}

/// One unmapped chimeric pair under a header whose `@SQ chr1` has length `sq_len`.
fn write_bam(fx: &Fixture, name: &str, sq_len: i64, gene_a: &str, gene_b: &str) -> PathBuf {
    write_bam_sq(fx, name, &[("chr1", sq_len)], gene_a, gene_b)
}

/// One unmapped chimeric pair under a header with these `@SQ` lines (none: unaligned input).
fn write_bam_sq(
    fx: &Fixture,
    name: &str,
    sq_lines: &[(&str, i64)],
    gene_a: &str,
    gene_b: &str,
) -> PathBuf {
    let sq: Vec<(&str, i64, Option<&str>)> = sq_lines.iter().map(|(n, l)| (*n, *l, None)).collect();
    write_bam_sq_m5(fx, name, &sq, gene_a, gene_b)
}

/// `write_bam_sq` with an optional `M5` tag per `@SQ` line.
fn write_bam_sq_m5(
    fx: &Fixture,
    name: &str,
    sq_lines: &[(&str, i64, Option<&str>)],
    gene_a: &str,
    gene_b: &str,
) -> PathBuf {
    let mut header = bam::Header::new();
    for (sn, ln, m5) in sq_lines {
        let mut sq = bam::header::HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", sn);
        sq.push_tag(b"LN", ln);
        if let Some(m5) = m5 {
            sq.push_tag(b"M5", m5);
        }
        header.push_record(&sq);
    }
    let path = fx.root.join(name);
    let mut w = bam::Writer::from_path(&path, &header, bam::Format::Bam).unwrap();
    let qual = vec![30u8; 60];
    for (flags, s) in [(77u16, &gene_a[50..110]), (141u16, &gene_b[50..110])] {
        let mut rec = bam::record::Record::new();
        rec.set(b"frag1", None, s.as_bytes(), &qual);
        rec.set_tid(-1);
        rec.set_pos(-1);
        rec.set_mtid(-1);
        rec.set_mpos(-1);
        rec.set_flags(flags);
        w.write(&rec).unwrap();
    }
    path
}

/// Run `fusions` on the fixture with these artifacts; returns (success, log, provenance).
fn run(
    fx: &Fixture,
    bam: &Path,
    index: &Path,
    filter: &Path,
    extra: &[&str],
) -> (bool, String, String) {
    run_with(
        fx,
        bam,
        index,
        filter,
        Some(&fx.positions),
        Some(&fx.fasta),
        extra,
    )
}

/// `run` with the positions sidecar and `--reference` chosen (or left out).
fn run_with(
    fx: &Fixture,
    bam: &Path,
    index: &Path,
    filter: &Path,
    positions: Option<&Path>,
    reference: Option<&Path>,
    extra: &[&str],
) -> (bool, String, String) {
    let out = fx.root.join("calls.parquet");
    let _ = std::fs::remove_file(fx.root.join("calls.provenance.json"));
    let mut a: Vec<&str> = vec![
        "--bam",
        bam.to_str().unwrap(),
        "--index",
        index.to_str().unwrap(),
        "--reference-kmers",
        filter.to_str().unwrap(),
        "--sample-id",
        "S1",
        "--output",
        out.to_str().unwrap(),
        "--min-supporting-fragments",
        "1",
    ];
    if let Some(p) = positions {
        a.extend(["--reference-positions", p.to_str().unwrap()]);
    }
    if let Some(r) = reference {
        a.extend(["--reference", r.to_str().unwrap()]);
    }
    a.extend_from_slice(extra);
    let argv = fusions_args(&a);
    let o = run_kintsugi(&argv.iter().map(String::as_str).collect::<Vec<_>>());
    let prov = std::fs::read_to_string(fx.root.join("calls.provenance.json")).unwrap_or_default();
    // Log lines (the warnings) go to stdout, errors to stderr: read both.
    (
        o.status.success(),
        format!(
            "{}{}",
            String::from_utf8_lossy(&o.stdout),
            String::from_utf8_lossy(&o.stderr)
        ),
        prov,
    )
}

/// `run` without the fixture suite's pinned `--require-artifact-fingerprints false`, so the
/// binary's own default decides (this fixture's sidecar is at the default stride).
fn run_unpinned(fx: &Fixture, index: &Path) -> (bool, String, String) {
    let out = fx.root.join("calls.parquet");
    let _ = std::fs::remove_file(fx.root.join("calls.provenance.json"));
    let bam = fx.root.join("reads.bam");
    let a = [
        "--bam",
        bam.to_str().unwrap(),
        "--index",
        index.to_str().unwrap(),
        "--reference-kmers",
        fx.filter.to_str().unwrap(),
        "--reference-positions",
        fx.positions.to_str().unwrap(),
        "--reference",
        fx.fasta.to_str().unwrap(),
        "--sample-id",
        "S1",
        "--output",
        out.to_str().unwrap(),
        "--min-supporting-fragments",
        "1",
    ];
    let mut argv = fusions_args(&a);
    let i = argv
        .iter()
        .position(|s| s == "--require-artifact-fingerprints")
        .expect("the fixture config pins the gate");
    argv.drain(i..i + 2);
    let o = run_kintsugi(&argv.iter().map(String::as_str).collect::<Vec<_>>());
    let prov = std::fs::read_to_string(fx.root.join("calls.provenance.json")).unwrap_or_default();
    (
        o.status.success(),
        format!(
            "{}{}",
            String::from_utf8_lossy(&o.stdout),
            String::from_utf8_lossy(&o.stderr)
        ),
        prov,
    )
}

fn prov_value(prov: &str, key: &str) -> String {
    let needle = format!("\"{key}\": \"");
    let i = prov
        .find(&needle)
        .unwrap_or_else(|| panic!("no {key} in provenance:\n{prov}"))
        + needle.len();
    prov[i..].split('"').next().unwrap().to_string()
}

fn meta(db: &Path, key: &str) -> Option<String> {
    let c = duckdb::Connection::open(db).unwrap();
    c.query_row(
        "SELECT value FROM meta WHERE key = ?",
        duckdb::params![key],
        |r| r.get(0),
    )
    .ok()
}

/// Strip the fingerprint from a copy of an artifact: what one built before fingerprints looks like.
fn legacy_copy(src: &Path, dst: &Path) {
    std::fs::copy(src, dst).unwrap();
    let c = duckdb::Connection::open(dst).unwrap();
    c.execute_batch(
        "DELETE FROM meta WHERE key IN \
           ('build_fingerprint','build_params','assembly_digest','fingerprint_schema'); \
         DROP TABLE assembly_contigs;",
    )
    .unwrap();
}

#[test]
fn fingerprints_are_stamped_and_reach_provenance() {
    let fx = fixture();
    for db in [&fx.index, &fx.filter, &fx.positions] {
        let fp = meta(db, "build_fingerprint").unwrap();
        assert!(fp.starts_with("sha256:"), "{}: {fp}", db.display());
    }
    let params = meta(&fx.index, "build_params").unwrap();
    for k in [
        "\"edit_distance_filter\"",
        "\"panel_unique_genes\"",
        "\"min_gene_kmers\"",
        "\"genes_file_sha256\":\"none\"",
        "\"gene_annotation_sha256\":\"sha256:",
        "\"builder_version\"",
    ] {
        assert!(params.contains(k), "index build_params lack {k}: {params}");
    }
    let (ok, err, prov) = run(&fx, &fx.root.join("reads.bam"), &fx.index, &fx.filter, &[]);
    assert!(ok, "{err}");
    assert!(!err.contains("no build fingerprint"), "{err}");
    assert_eq!(
        prov_value(&prov, "index_fingerprint"),
        meta(&fx.index, "build_fingerprint").unwrap()
    );
    assert_eq!(
        prov_value(&prov, "reference_kmers_fingerprint"),
        meta(&fx.filter, "build_fingerprint").unwrap()
    );
    assert!(prov_value(&prov, "reference_positions_fingerprint").starts_with("sha256:"));
    let check = prov_value(&prov, "assembly_check");
    assert!(
        check.starts_with("consistent: fusion index, reference k-mer filter, reference positions sidecar, --reference, BAM header"),
        "{check}"
    );
    assert!(prov_value(&prov, "bam_assembly").ends_with("(1 contigs)"));
    // Schema 2: every artifact carries its contigs' M5, and all of them, with --reference,
    // were compared contig by contig. The BAM header has no M5, so it is disclosed.
    for db in [&fx.index, &fx.filter, &fx.positions] {
        assert_eq!(meta(db, "fingerprint_schema").as_deref(), Some("2"));
    }
    let content = prov_value(&prov, "reference_content");
    assert!(
        content.starts_with("sha256:") && content.ends_with("(1 contigs)"),
        "{content}"
    );
    for k in [
        "index_content",
        "reference_kmers_content",
        "reference_positions_content",
    ] {
        assert_eq!(prov_value(&prov, k), content, "{k}");
    }
    assert_eq!(
        prov_value(&prov, "content_check"),
        "verified: fusion index, reference k-mer filter, reference positions sidecar, \
         --reference (1 contigs compared); not compared: BAM header (no @SQ M5)"
    );
    assert_eq!(prov_value(&prov, "content_digest"), content);
    assert_eq!(
        prov_value(&prov, "bam_content"),
        "not compared: no @SQ line carries M5"
    );
    // The stored digest is the standard M5 of the contig (as `samtools dict` writes it).
    let c = duckdb::Connection::open(&fx.index).unwrap();
    let m5: String = c
        .query_row(
            "SELECT md5 FROM assembly_contigs WHERE name = 'chr1'",
            [],
            |r| r.get(0),
        )
        .unwrap();
    let want: String = c
        .query_row("SELECT md5(?)", duckdb::params![fx.seq], |r| r.get(0))
        .unwrap();
    assert_eq!(m5, want);
}

#[test]
fn artifacts_on_different_assemblies_are_refused() {
    let fx = fixture();
    // The same contig name at another length: another assembly.
    let other = write_fasta(&fx.root, "other.fa", &format!("{}ACGTACG", fx.seq));
    let other_filter = fx.root.join("other.kmers.duckdb");
    assert_kintsugi_success(&[
        "build-reference-kmers",
        "--fasta",
        other.to_str().unwrap(),
        "--output",
        other_filter.to_str().unwrap(),
    ]);
    let (ok, err, _) = run(
        &fx,
        &fx.root.join("reads.bam"),
        &fx.index,
        &other_filter,
        &[],
    );
    assert!(!ok, "a filter from another assembly must be refused");
    assert!(err.contains("not built on one assembly"), "{err}");
    assert!(
        err.contains("fusion index vs reference k-mer filter: contig chr1"),
        "{err}"
    );
}

#[test]
fn an_index_that_disagrees_with_the_bam_header_is_refused() {
    let fx = fixture();
    let a = &fx.seq[100..400];
    let b = &fx.seq[600..900];
    let bam = write_bam(&fx, "other_header.bam", fx.seq.len() as i64 + 7, a, b);
    let (ok, err, _) = run(&fx, &bam, &fx.index, &fx.filter, &[]);
    assert!(!ok, "a BAM aligned to another assembly must be refused");
    assert!(
        err.contains("fusion index vs BAM header: contig chr1"),
        "{err}"
    );
}

#[test]
fn a_filter_of_another_format_version_is_refused() {
    let fx = fixture();
    let f2 = fx.root.join("v2.kmers.duckdb");
    std::fs::copy(&fx.filter, &f2).unwrap();
    duckdb::Connection::open(&f2)
        .unwrap()
        .execute_batch("UPDATE meta SET value = '2' WHERE key = 'format_version';")
        .unwrap();
    let (ok, err, _) = run(&fx, &fx.root.join("reads.bam"), &fx.index, &f2, &[]);
    assert!(!ok);
    assert!(err.contains("format version 2"), "{err}");
}

#[test]
fn a_legacy_index_loads_with_one_warning_and_the_strict_flag_refuses_it() {
    let fx = fixture();
    let legacy = fx.root.join("legacy.duckdb");
    legacy_copy(&fx.index, &legacy);
    let (ok, err, prov) = run(&fx, &fx.root.join("reads.bam"), &legacy, &fx.filter, &[]);
    assert!(ok, "{err}");
    assert_eq!(
        err.matches("fusion index has no build fingerprint; identity cannot be checked")
            .count(),
        1,
        "exactly one warning for the legacy index:\n{err}"
    );
    assert!(!err.contains("filter has no build fingerprint"), "{err}");
    assert_eq!(prov_value(&prov, "index_fingerprint"), "unverified");
    assert_eq!(prov_value(&prov, "index_assembly"), "unrecorded");
    assert!(prov_value(&prov, "assembly_check").contains("no contig list: fusion index"));

    let (ok, err, _) = run(
        &fx,
        &fx.root.join("reads.bam"),
        &legacy,
        &fx.filter,
        &["--require-artifact-fingerprints"],
    );
    assert!(!ok, "the strict flag must refuse a legacy index");
    assert!(
        err.contains("--require-artifact-fingerprints: the fusion index has no build fingerprint"),
        "{err}"
    );
}

/// The identity gate is the default configuration, so it is the binary's default as well as the
/// WDL's: a run given no flag refuses an artifact it cannot identify, and
/// `--require-artifact-fingerprints false` is the explicit, non-default way to load one.
#[test]
fn the_identity_gate_is_on_by_default_and_false_turns_it_off() {
    let fx = fixture();
    let legacy = fx.root.join("legacy.duckdb");
    legacy_copy(&fx.index, &legacy);
    let (ok, err, _) = run_unpinned(&fx, &legacy);
    assert!(!ok, "with no flag a legacy index must be refused");
    assert!(
        err.contains("--require-artifact-fingerprints: the fusion index has no build fingerprint"),
        "{err}"
    );

    let (ok, err, prov) = run(
        &fx,
        &fx.root.join("reads.bam"),
        &legacy,
        &fx.filter,
        &["--require-artifact-fingerprints", "false"],
    );
    assert!(ok, "{err}");
    assert!(
        err.contains("fusion index has no build fingerprint; identity cannot be checked"),
        "{err}"
    );
    assert_eq!(prov_value(&prov, "require_artifact_fingerprints"), "false");
    assert_eq!(prov_value(&prov, "index_fingerprint"), "unverified");

    // A fingerprinted run with no flag records the gate as on.
    let (ok, err, prov) = run_unpinned(&fx, &fx.index);
    assert!(ok, "{err}");
    assert_eq!(prov_value(&prov, "require_artifact_fingerprints"), "true");
}

#[test]
fn an_edited_fingerprinted_index_is_refused() {
    let fx = fixture();
    let edited = fx.root.join("edited.duckdb");
    std::fs::copy(&fx.index, &edited).unwrap();
    duckdb::Connection::open(&edited)
        .unwrap()
        .execute_batch(
            "UPDATE meta SET value = replace(value, '\"edit_distance_filter\":\"0\"', \
             '\"edit_distance_filter\":\"1\"') WHERE key = 'build_params';",
        )
        .unwrap();
    let (ok, err, _) = run(&fx, &fx.root.join("reads.bam"), &edited, &fx.filter, &[]);
    assert!(!ok);
    assert!(err.contains("does not match its recorded build"), "{err}");
}

/// The fixture's genome under the other naming convention (`1`, not `chr1`): a FASTA, and an
/// index, filter and positions sidecar built from it.
struct NoChr {
    fasta: PathBuf,
    index: PathBuf,
    filter: PathBuf,
    positions: PathBuf,
}

fn nochr(fx: &Fixture) -> NoChr {
    let fasta = write_fasta_contig(&fx.root, "ref1.fa", "1", &fx.seq);
    let gtf = fx.root.join("genes1.gtf");
    std::fs::write(
        &gtf,
        "1\tt\tgene\t101\t400\t.\t+\t.\tgene_name \"GENEA\";\n\
         1\tt\tgene\t601\t900\t.\t+\t.\tgene_name \"GENEB\";\n",
    )
    .unwrap();
    let n = NoChr {
        index: fx.root.join("idx1.duckdb"),
        filter: fx.root.join("ref1.kmers.duckdb"),
        positions: fx.root.join("ref1.positions.duckdb"),
        fasta,
    };
    let (f, g, i, r, p) = (
        n.fasta.to_str().unwrap(),
        gtf.to_str().unwrap(),
        n.index.to_str().unwrap(),
        n.filter.to_str().unwrap(),
        n.positions.to_str().unwrap(),
    );
    assert_kintsugi_success(&[
        "build-fusion-index",
        "--gene-annotation",
        g,
        "--fasta",
        f,
        "--output",
        i,
    ]);
    assert_kintsugi_success(&["build-reference-kmers", "--fasta", f, "--output", r]);
    assert_kintsugi_success(&[
        "build-reference-positions",
        "--fasta",
        f,
        "--output",
        p,
        "--sample-mod",
        "1",
    ]);
    n
}

/// `chr1` against `1` with equal lengths is one genome under two namings. Everything joins on
/// the name, so a run over mixed inputs would lose its named calls, VAF and rescue without a
/// word. Each input in turn is swapped for its `1`-named version, and each swap is refused.
#[test]
fn each_input_named_without_chr_is_refused() {
    let fx = fixture();
    let n = nochr(&fx);
    let a = &fx.seq[100..400];
    let b = &fx.seq[600..900];
    let bam1 = write_bam_sq(&fx, "reads1.bam", &[("1", fx.seq.len() as i64)], a, b);
    let bam = fx.root.join("reads.bam");
    let cases: [(&str, &Path, &Path, &Path, &Path, &Path); 5] = [
        (
            "fusion index",
            &bam,
            &n.index,
            &fx.filter,
            &fx.positions,
            &fx.fasta,
        ),
        (
            "reference k-mer filter",
            &bam,
            &fx.index,
            &n.filter,
            &fx.positions,
            &fx.fasta,
        ),
        (
            "reference positions sidecar",
            &bam,
            &fx.index,
            &fx.filter,
            &n.positions,
            &fx.fasta,
        ),
        (
            "--reference",
            &bam,
            &fx.index,
            &fx.filter,
            &fx.positions,
            &n.fasta,
        ),
        (
            "BAM header",
            &bam1,
            &fx.index,
            &fx.filter,
            &fx.positions,
            &fx.fasta,
        ),
    ];
    for (side, bam, index, filter, positions, reference) in cases {
        let (ok, err, _) = run_with(
            &fx,
            bam,
            index,
            filter,
            Some(positions),
            Some(reference),
            &[],
        );
        assert!(!ok, "{side} named `1` against `chr1` must be refused");
        assert!(
            err.contains("name their contigs differently"),
            "{side}: {err}"
        );
        assert!(
            err.contains(&format!("{side} names a contig `1`"))
                || err.contains(&format!("where {side} names it `1`")),
            "{side}: {err}"
        );
    }
    // The all-`1` set is consistent and runs.
    let (ok, err, _) = run_with(
        &fx,
        &bam1,
        &n.index,
        &n.filter,
        Some(&n.positions),
        Some(&n.fasta),
        &[],
    );
    assert!(ok, "{err}");
}

/// An index built before contig lists were recorded still names each gene's chromosome. Those
/// names must be in the BAM header; a primary-only index against a fuller header, and input with
/// no `@SQ` at all, still run.
#[test]
fn a_legacy_index_whose_gene_chromosomes_the_bam_lacks_is_refused() {
    let fx = fixture();
    let legacy = fx.root.join("legacy.duckdb");
    legacy_copy(&fx.index, &legacy);
    let legacy_filter = fx.root.join("legacy.kmers.duckdb");
    legacy_copy(&fx.filter, &legacy_filter);
    let a = &fx.seq[100..400];
    let b = &fx.seq[600..900];
    let len = fx.seq.len() as i64;

    // No other contig list in the run, so only the gene table can catch these.
    // Breakend chaining would need a positions sidecar, whose contig list is compared pairwise.
    let no_chain = ["--breakends", "false", "--breakend-names", "false"];
    let run_legacy =
        |bam: &Path| run_with(&fx, bam, &legacy, &legacy_filter, None, None, &no_chain);

    let bam1 = write_bam_sq(&fx, "reads1.bam", &[("1", len)], a, b);
    let (ok, err, _) = run_legacy(&bam1);
    assert!(
        !ok,
        "the BAM names the gene chromosome `1`, the index `chr1`"
    );
    assert!(
        err.contains("BAM header lacks 1 of the index's gene chromosome (chr1)"),
        "{err}"
    );
    assert!(err.contains("different `chr` convention"), "{err}");

    let other = write_bam_sq(&fx, "other.bam", &[("contigA", len)], a, b);
    let (ok, err, _) = run_legacy(&other);
    assert!(!ok);
    assert!(err.contains("BAM header lacks"), "{err}");

    // The same check against --reference, over input with no @SQ, so nothing else compares.
    let ref1 = write_fasta_contig(&fx.root, "only1.fa", "1", &fx.seq);
    let unaligned = write_bam_sq(&fx, "unaligned.bam", &[], a, b);
    let (ok, err, _) = run_with(
        &fx,
        &unaligned,
        &legacy,
        &legacy_filter,
        None,
        Some(&ref1),
        &no_chain,
    );
    assert!(!ok);
    assert!(
        err.contains("--reference lacks 1 of the index's gene chromosome (chr1)"),
        "{err}"
    );

    let full = write_bam_sq(
        &fx,
        "full.bam",
        &[("chr1", len), ("chr2", 1000), ("chrUn_extra", 500)],
        a,
        b,
    );
    let (ok, err, _) = run_legacy(&full);
    assert!(
        ok,
        "a fuller header holding every gene chromosome runs: {err}"
    );

    let (ok, err, _) = run_legacy(&unaligned);
    assert!(ok, "input with no @SQ is not compared: {err}");
}

/// A copy of `src` restamped as fingerprint schema 1 (names and lengths only, no per-contig
/// digests): what an artifact built by v0.1.17 to v0.1.23 looks like. The digests are recomputed
/// with DuckDB's own `sha256`, over the schema-1 material.
fn schema1_copy(src: &Path, dst: &Path, kind: &str) {
    std::fs::copy(src, dst).unwrap();
    let c = duckdb::Connection::open(dst).unwrap();
    c.execute_batch("ALTER TABLE assembly_contigs DROP COLUMN md5;")
        .unwrap();
    let digest: String = c
        .query_row(
            "SELECT 'sha256:' || sha256(string_agg(name || chr(9) || length::VARCHAR || chr(10), \
             '' ORDER BY ord)) FROM assembly_contigs",
            [],
            |r| r.get(0),
        )
        .unwrap();
    let params = meta(dst, "build_params").unwrap();
    let material = format!(
        "kintsugi artifact fingerprint v1\nartifact={kind}\nassembly={digest}\nparams={params}\n"
    );
    let fp: String = c
        .query_row(
            "SELECT 'sha256:' || sha256(?)",
            duckdb::params![material],
            |r| r.get(0),
        )
        .unwrap();
    for (k, v) in [
        ("fingerprint_schema", "1".to_string()),
        ("assembly_digest", digest),
        ("build_fingerprint", fp),
    ] {
        c.execute(
            "UPDATE meta SET value = ? WHERE key = ?",
            duckdb::params![v, k],
        )
        .unwrap();
    }
}

/// The fixture's FASTA rewritten (same names, lengths and wrapping) by `f` over its bases,
/// with the original `.fai`.
fn rewritten_reference(fx: &Fixture, name: &str, f: impl Fn(&str) -> String) -> PathBuf {
    let fa = fx.root.join(name);
    std::fs::write(&fa, format!(">chr1\n{}\n", f(&fx.seq))).unwrap();
    std::fs::copy(
        fx.root.join("ref.fa.fai"),
        fx.root.join(format!("{name}.fai")),
    )
    .unwrap();
    fa
}

/// External audit 2026-10-02 F3 (X-3): every base of the reference substituted, names, lengths
/// and wrapping kept. The name/length identity of fingerprint schema 1 let this run complete
/// under the strict flag; the per-contig digests refuse it.
#[test]
fn audit_reference_content_mismatch_must_be_refused() {
    let fx = fixture();
    let changed = rewritten_reference(&fx, "changed.fa", |s| {
        s.chars()
            .map(|c| match c {
                'A' => 'C',
                'C' => 'G',
                'G' => 'T',
                'T' => 'A',
                _ => c,
            })
            .collect()
    });
    let (ok, err, _) = run_with(
        &fx,
        &fx.root.join("reads.bam"),
        &fx.index,
        &fx.filter,
        Some(&fx.positions),
        Some(&changed),
        &["--require-artifact-fingerprints"],
    );
    assert!(
        !ok,
        "A different reference sequence must not pass strict artifact identity checks"
    );
    assert!(err.contains("not built on one assembly"), "{err}");
    assert!(
        err.contains("vs --reference: contig chr1 is") && err.contains("different bases"),
        "{err}"
    );
    // Without the strict flag too: a definite content mismatch is always refused.
    let (ok, err, _) = run_with(
        &fx,
        &fx.root.join("reads.bam"),
        &fx.index,
        &fx.filter,
        Some(&fx.positions),
        Some(&changed),
        &[],
    );
    assert!(!ok, "{err}");
}

/// Soft-masking is annotation: a lowercase copy of the reference digests equal and runs. A
/// hard-masked stretch (N) is another sequence and is refused. A re-wrapped copy (another line
/// width, its own `.fai`) is the same reference.
#[test]
fn reference_content_is_case_blind_n_aware_and_wrap_blind() {
    let fx = fixture();
    let bam = fx.root.join("reads.bam");
    let strict = ["--require-artifact-fingerprints"];
    let (ok, err, base) = run(&fx, &bam, &fx.index, &fx.filter, &strict);
    assert!(ok, "{err}");
    let want = prov_value(&base, "reference_content");

    let soft = rewritten_reference(&fx, "soft.fa", |s| s.to_ascii_lowercase());
    let (ok, err, prov) = run_with(
        &fx,
        &bam,
        &fx.index,
        &fx.filter,
        Some(&fx.positions),
        Some(&soft),
        &strict,
    );
    assert!(ok, "a soft-masked copy is the same reference: {err}");
    assert_eq!(prov_value(&prov, "reference_content"), want);

    let masked = rewritten_reference(&fx, "nmask.fa", |s| {
        s.char_indices()
            .map(|(i, c)| if (450..500).contains(&i) { 'N' } else { c })
            .collect()
    });
    let (ok, err, _) = run_with(
        &fx,
        &bam,
        &fx.index,
        &fx.filter,
        Some(&fx.positions),
        Some(&masked),
        &[],
    );
    assert!(!ok, "an N-masked copy is another sequence");
    assert!(err.contains("different bases"), "{err}");

    let rewrapped = fx.root.join("rewrapped.fa");
    let lines: String = fx
        .seq
        .as_bytes()
        .chunks(60)
        .map(|c| format!("{}\n", std::str::from_utf8(c).unwrap()))
        .collect();
    std::fs::write(&rewrapped, format!(">chr1 rewrapped copy\n{lines}")).unwrap();
    std::fs::write(
        fx.root.join("rewrapped.fa.fai"),
        format!(
            "chr1\t{}\t{}\t60\t61\n",
            fx.seq.len(),
            ">chr1 rewrapped copy\n".len()
        ),
    )
    .unwrap();
    let (ok, err, prov) = run_with(
        &fx,
        &bam,
        &fx.index,
        &fx.filter,
        Some(&fx.positions),
        Some(&rewrapped),
        &strict,
    );
    assert!(ok, "a re-wrapped copy is the same reference: {err}");
    assert_eq!(prov_value(&prov, "reference_content"), want);
}

/// A filter built from the full assembly (with an extra unplaced contig) against an index built
/// from its primary contigs: consistent, compared on the shared contig, and the run digest
/// covers only what was compared.
#[test]
fn primary_only_and_full_artifacts_are_consistent() {
    let fx = fixture();
    let extra = gen_seq(77, 400);
    let full = fx.root.join("full.fa");
    let head = format!(">chr1\n{}\n>chrUn_x\n", fx.seq);
    std::fs::write(&full, format!("{head}{extra}\n")).unwrap();
    std::fs::write(
        fx.root.join("full.fa.fai"),
        format!(
            "chr1\t{n}\t6\t{n}\t{n1}\nchrUn_x\t{}\t{}\t{}\t{}\n",
            extra.len(),
            head.len(),
            extra.len(),
            extra.len() + 1,
            n = fx.seq.len(),
            n1 = fx.seq.len() + 1,
        ),
    )
    .unwrap();
    let full_filter = fx.root.join("full.kmers.duckdb");
    assert_kintsugi_success(&[
        "build-reference-kmers",
        "--fasta",
        full.to_str().unwrap(),
        "--output",
        full_filter.to_str().unwrap(),
    ]);
    let (ok, err, prov) = run_with(
        &fx,
        &fx.root.join("reads.bam"),
        &fx.index,
        &full_filter,
        Some(&fx.positions),
        Some(&full),
        &["--require-artifact-fingerprints"],
    );
    assert!(ok, "{err}");
    assert!(
        prov_value(&prov, "content_check").starts_with(
            "verified: fusion index, reference k-mer filter, reference positions sidecar, \
             --reference (2 contigs compared)"
        ),
        "{prov}"
    );
    assert!(prov_value(&prov, "reference_kmers_content").ends_with("(2 contigs)"));
    assert!(prov_value(&prov, "index_content").ends_with("(1 contigs)"));
    assert!(prov_value(&prov, "content_digest").ends_with("(2 contigs)"));
}

/// Option B: a schema-1 artifact (no per-contig digests) loads with exactly one warning and its
/// content `unverified`; the strict flag refuses it.
#[test]
fn a_schema_1_artifact_loads_unverified_and_the_strict_flag_refuses_it() {
    let fx = fixture();
    let old = fx.root.join("schema1.kmers.duckdb");
    schema1_copy(&fx.filter, &old, "reference_kmers");
    let bam = fx.root.join("reads.bam");
    let (ok, err, prov) = run(&fx, &bam, &fx.index, &old, &[]);
    assert!(ok, "{err}");
    assert_eq!(
        err.matches("reference k-mer filter carries no per-contig sequence digests")
            .count(),
        1,
        "exactly one warning for the schema-1 filter:\n{err}"
    );
    assert!(!err.contains("has no build fingerprint"), "{err}");
    assert_eq!(
        prov_value(&prov, "reference_kmers_fingerprint"),
        meta(&old, "build_fingerprint").unwrap(),
        "a schema-1 fingerprint still verifies"
    );
    assert_eq!(prov_value(&prov, "reference_kmers_content"), "unverified");
    assert!(prov_value(&prov, "index_content").starts_with("sha256:"));
    assert!(
        prov_value(&prov, "content_check")
            .contains("reference k-mer filter (content unverified: no per-contig digests)"),
        "{prov}"
    );
    let (ok, err, _) = run(
        &fx,
        &bam,
        &fx.index,
        &old,
        &["--require-artifact-fingerprints"],
    );
    assert!(!ok, "the strict flag must refuse a schema-1 artifact");
    assert!(
        err.contains(
            "--require-artifact-fingerprints: the reference k-mer filter carries no per-contig \
             sequence digests (fingerprint schema 1)"
        ),
        "{err}"
    );
}

/// The BAM header's `@SQ M5` (header text only, never alignment use): a matching one is compared
/// and verified, a different one is refused, an absent one is disclosed as not compared.
#[test]
fn the_bam_header_m5_is_compared_when_present() {
    let fx = fixture();
    let a = &fx.seq[100..400];
    let b = &fx.seq[600..900];
    let len = fx.seq.len() as i64;
    let good = meta_md5(&fx.index);
    let bam = write_bam_sq_m5(&fx, "m5.bam", &[("chr1", len, Some(&good))], a, b);
    let (ok, err, prov) = run(&fx, &bam, &fx.index, &fx.filter, &[]);
    assert!(ok, "{err}");
    assert!(
        prov_value(&prov, "content_check").contains("--reference, BAM header (1 contigs compared)"),
        "{prov}"
    );
    assert_eq!(
        prov_value(&prov, "bam_content"),
        prov_value(&prov, "reference_content")
    );

    let bad = write_bam_sq_m5(
        &fx,
        "m5bad.bam",
        &[("chr1", len, Some("0123456789abcdef0123456789abcdef"))],
        a,
        b,
    );
    let (ok, err, _) = run(&fx, &bad, &fx.index, &fx.filter, &[]);
    assert!(!ok, "a BAM aligned to another sequence must be refused");
    assert!(
        err.contains("vs BAM header: contig chr1 is") && err.contains("different bases"),
        "{err}"
    );
}

fn meta_md5(db: &Path) -> String {
    duckdb::Connection::open(db)
        .unwrap()
        .query_row(
            "SELECT md5 FROM assembly_contigs WHERE name = 'chr1'",
            [],
            |r| r.get(0),
        )
        .unwrap()
}

/// The positions sidecar's sampling stride decides which short foreign arms can place (audit 7
/// C7-005), so the default configuration uses one stride: `build-reference-positions` builds at it by
/// default, provenance names the stride the run used, and `--require-artifact-fingerprints`
/// refuses a sidecar built at any other (a run with the gate off warns and proceeds).
#[test]
fn the_positions_sidecar_is_built_and_checked_at_the_validated_stride() {
    let fx = fixture();
    let bam = fx.root.join("reads.bam");
    let f = fx.fasta.to_str().unwrap();
    let default = fx.root.join("default.positions.duckdb");
    assert_kintsugi_success(&[
        "build-reference-positions",
        "--fasta",
        f,
        "--output",
        default.to_str().unwrap(),
    ]);
    assert_eq!(meta(&default, "sample_mod").as_deref(), Some("4"));
    let strict = ["--require-artifact-fingerprints"];
    let (ok, err, prov) = run(&fx, &bam, &fx.index, &fx.filter, &strict);
    assert!(ok, "{err}");
    assert!(!err.contains("sampling stride"), "{err}");
    assert_eq!(prov_value(&prov, "reference_positions_sample_mod"), "4");

    for other in ["1", "8"] {
        let side = fx.root.join(format!("m{other}.positions.duckdb"));
        assert_kintsugi_success(&[
            "build-reference-positions",
            "--fasta",
            f,
            "--output",
            side.to_str().unwrap(),
            "--sample-mod",
            other,
        ]);
        let pos = Some(side.as_path());
        let (ok, err, prov) = run_with(&fx, &bam, &fx.index, &fx.filter, pos, Some(&fx.fasta), &[]);
        assert!(ok, "{err}");
        assert_eq!(
            err.matches("sampling stride").count(),
            1,
            "one warning for a sidecar at stride {other}:\n{err}"
        );
        assert_eq!(prov_value(&prov, "reference_positions_sample_mod"), other);
        let (ok, err, _) = run_with(
            &fx,
            &bam,
            &fx.index,
            &fx.filter,
            pos,
            Some(&fx.fasta),
            &strict,
        );
        assert!(
            !ok,
            "the strict flag must refuse a sidecar at stride {other}"
        );
        assert!(
            err.contains(&format!(
                "--require-artifact-fingerprints: the reference positions sidecar was built at \
                 sampling stride {other}"
            )),
            "{err}"
        );
    }
    // No sidecar named (both breakend routes off, as they must be without one): nothing to check.
    let off = ["--breakends", "false", "--breakend-names", "false"];
    let (ok, err, prov) = run_with(
        &fx,
        &bam,
        &fx.index,
        &fx.filter,
        None,
        Some(&fx.fasta),
        &off,
    );
    assert!(ok, "{err}");
    assert_eq!(prov_value(&prov, "reference_positions_sample_mod"), "none");
}

/// The parallel scan opens the input's index once per worker thread, not once per region. Every
/// open reloads the index, and htslib warns on each load of an index older than its data file: a
/// whole-genome header (3,366 contigs for hg38) turned one stale timestamp into ~3,400 identical
/// warnings. Here a header with 60 extra contigs, an index stamped older than the BAM, and two
/// threads: the warning appears a handful of times (the region enumeration, one per thread, the
/// VAF pass), never once per contig.
#[test]
fn a_stale_index_is_warned_about_once_per_reader_not_once_per_contig() {
    let fx = fixture();
    let gene_a = gen_seq(2, 300);
    let gene_b = gen_seq(4, 300);
    let mut sq: Vec<(String, i64)> = vec![("chr1".into(), fx.seq.len() as i64)];
    sq.extend((0..60).map(|i| (format!("chrUn_extra{i}"), 1_000)));
    let sq_ref: Vec<(&str, i64)> = sq.iter().map(|(n, l)| (n.as_str(), *l)).collect();
    let bam = write_bam_sq(&fx, "stale.bam", &sq_ref, &gene_a, &gene_b);
    bam::index::build(&bam, None, bam::index::Type::Bai, 1).unwrap();
    // The data file written after its index: what a copy that keeps modification times can give.
    let later = std::time::SystemTime::now() + std::time::Duration::from_secs(120);
    std::fs::File::options()
        .write(true)
        .open(&bam)
        .unwrap()
        .set_modified(later)
        .unwrap();
    let (ok, log, _) = run(&fx, &bam, &fx.index, &fx.filter, &["--threads", "2"]);
    assert!(ok, "{log}");
    let n = log.matches("older than the data file").count();
    assert!(n >= 1, "the stale index must still be warned about:\n{log}");
    assert!(n <= 4, "{n} warnings for one stale index:\n{log}");
}
