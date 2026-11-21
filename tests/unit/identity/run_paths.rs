//! Tests for `src/run_paths.rs`: output paths checked against the inputs and each other.

use std::path::Path;

use crate::cli::{Cli, Command, FusionsArgs};
use crate::run_paths::{
    build_fusion_index, build_reference_kmers, build_reference_positions, diagnose_fusion,
    extract_gene, filter_primary_contigs, genotype, refuse_overlapping_paths, require_calls_suffix,
    shared_kmers, sidecar, sv, RunPaths, CALLS_SUFFIX,
};

fn parse(argv: &[&str]) -> Command {
    let mut v = vec!["kintsugi"];
    v.extend_from_slice(argv);
    <Cli as clap::Parser>::parse_from(v).command
}

fn s(p: &Path) -> &str {
    p.to_str().unwrap()
}

fn fusions(dir: &Path, extra: &[&str]) -> FusionsArgs {
    let d = |n: &str| s(&dir.join(n)).to_string();
    let mut argv: Vec<String> = [
        "fusions",
        "--bam",
        &d("in.bam"),
        "--sample-id",
        "S",
        "--index",
        &d("x.duckdb"),
        "--output",
        &d("S1.fusions.parquet"),
    ]
    .map(String::from)
    .to_vec();
    argv.extend(extra.iter().map(|e| e.to_string()));
    let argv: Vec<&str> = argv.iter().map(String::as_str).collect();
    match parse(&argv) {
        Command::Fusions(a) => a,
        _ => panic!("fusions"),
    }
}

fn extract(dir: &Path, bam: &str, output: &str, extra: &[&str]) -> RunPaths {
    let d = |n: &str| s(&dir.join(n)).to_string();
    let mut argv = vec![
        "extract-gene".to_string(),
        "--bam".into(),
        d(bam),
        "--index".into(),
        d("x.duckdb"),
        "--gene".into(),
        "GENEA".into(),
        "--output".into(),
        d(output),
    ];
    argv.extend(extra.iter().map(|e| e.to_string()));
    let argv: Vec<&str> = argv.iter().map(String::as_str).collect();
    match parse(&argv) {
        Command::ExtractGene(a) => extract_gene(&a),
        _ => panic!("extract-gene"),
    }
}

#[test]
fn require_calls_suffix_accepts_a_parquet_name_with_a_stem() {
    require_calls_suffix(Path::new("S1.fusions.parquet")).unwrap();
    require_calls_suffix(Path::new("some/dir/a.parquet")).unwrap();
    assert_eq!(CALLS_SUFFIX, ".parquet");
}

#[test]
fn require_calls_suffix_refuses_other_endings_and_a_bare_suffix() {
    for bad in [
        "S1.fusions",
        "S1.parquet.tmp",
        ".parquet",
        "dir/.parquet",
        "S1",
        "S1.pq",
    ] {
        let e = require_calls_suffix(Path::new(bad))
            .unwrap_err()
            .to_string();
        assert!(e.contains("must end in .parquet"), "{bad}: {e}");
        assert!(e.contains(bad), "{bad}: {e}");
    }
}

#[test]
fn require_calls_suffix_refuses_a_path_without_a_file_name() {
    assert!(require_calls_suffix(Path::new("")).is_err());
    assert!(require_calls_suffix(Path::new("..")).is_err());
}

#[test]
fn a_sidecar_keeps_the_directory_and_replaces_only_the_final_ending() {
    assert_eq!(
        sidecar(Path::new("out/S1.fusions.parquet"), "provenance.json"),
        Path::new("out/S1.fusions.provenance.json")
    );
    assert_eq!(
        sidecar(Path::new("a.parquet.parquet"), "qc.json"),
        Path::new("a.parquet.qc.json")
    );
}

#[test]
fn a_sidecar_of_an_output_without_the_ending_gets_the_name_appended() {
    assert_eq!(
        sidecar(Path::new("calls.tsv"), "qc.json"),
        Path::new("calls.tsv.qc.json")
    );
}

#[test]
fn distinct_fusions_paths_are_accepted() {
    let dir = tempfile::tempdir().unwrap();
    refuse_overlapping_paths(&fusions(dir.path(), &[])).unwrap();
}

#[test]
fn a_fusions_output_naming_the_bam_is_refused_with_both_labels() {
    let dir = tempfile::tempdir().unwrap();
    let bam = dir.path().join("in.bam");
    let args = fusions(dir.path(), &["--tsv-output", s(&bam)]);
    let e = refuse_overlapping_paths(&args).unwrap_err().to_string();
    assert!(e.contains("--tsv-output"), "{e}");
    assert!(e.contains("is the same file as --bam"), "{e}");
    assert!(e.contains("would overwrite an input"), "{e}");
}

#[test]
fn a_fusions_output_naming_the_bam_index_is_refused() {
    let dir = tempfile::tempdir().unwrap();
    let bai = dir.path().join("in.bam.bai");
    let args = fusions(dir.path(), &["--tsv-output", s(&bai)]);
    let e = refuse_overlapping_paths(&args).unwrap_err().to_string();
    assert!(e.contains("--bam's index (.bai)"), "{e}");
}

#[test]
fn a_fusions_output_replacing_the_reference_fai_is_refused() {
    let dir = tempfile::tempdir().unwrap();
    let fa = dir.path().join("ref.fa");
    let fai = dir.path().join("ref.fa.fai");
    let args = fusions(
        dir.path(),
        &["--reference", s(&fa), "--tsv-output", s(&fai)],
    );
    let e = refuse_overlapping_paths(&args).unwrap_err().to_string();
    assert!(e.contains("--reference's .fai"), "{e}");
}

#[test]
fn two_fusions_outputs_with_one_path_are_refused_naming_both() {
    let dir = tempfile::tempdir().unwrap();
    let t = dir.path().join("table.tsv");
    let args = fusions(
        dir.path(),
        &["--tsv-output", s(&t), "--fusion-qc-output", s(&t)],
    );
    let e = refuse_overlapping_paths(&args).unwrap_err().to_string();
    assert!(e.contains("--tsv-output"), "{e}");
    assert!(e.contains("--fusion-qc-output"), "{e}");
    assert!(e.contains("are the same file"), "{e}");
    assert!(e.contains("one output would replace the other"), "{e}");
}

#[test]
fn outputs_differing_only_in_case_are_refused_with_a_note() {
    let dir = tempfile::tempdir().unwrap();
    let lower = dir.path().join("table.tsv");
    let upper = dir.path().join("TABLE.tsv");
    let args = fusions(
        dir.path(),
        &["--tsv-output", s(&lower), "--fusion-qc-output", s(&upper)],
    );
    let e = refuse_overlapping_paths(&args).unwrap_err().to_string();
    assert!(e.contains("differ only in letter case"), "{e}");
}

#[test]
fn a_relative_path_to_an_input_is_resolved_before_comparing() {
    let dir = tempfile::tempdir().unwrap();
    let sub = dir.path().join("sub");
    std::fs::create_dir(&sub).unwrap();
    let alias = format!("{}/../in.bam", s(&sub));
    let args = fusions(dir.path(), &["--tsv-output", &alias]);
    let e = refuse_overlapping_paths(&args).unwrap_err().to_string();
    assert!(e.contains("is the same file as --bam"), "{e}");
}

#[cfg(unix)]
#[test]
fn a_symlink_and_a_hard_link_to_an_existing_input_are_refused() {
    let dir = tempfile::tempdir().unwrap();
    let bam = dir.path().join("in.bam");
    std::fs::write(&bam, b"x").unwrap();
    let sym = dir.path().join("sym.tsv");
    std::os::unix::fs::symlink(&bam, &sym).unwrap();
    let hard = dir.path().join("hard.tsv");
    std::fs::hard_link(&bam, &hard).unwrap();
    for link in [&sym, &hard] {
        let args = fusions(dir.path(), &["--tsv-output", s(link)]);
        let e = refuse_overlapping_paths(&args).unwrap_err().to_string();
        assert!(e.contains("is the same file as --bam"), "{e}");
    }
}

#[cfg(unix)]
#[test]
fn several_outputs_may_share_a_device_because_it_is_written_in_place() {
    let dir = tempfile::tempdir().unwrap();
    let args = fusions(
        dir.path(),
        &[
            "--tsv-output",
            "/dev/null",
            "--fusion-qc-output",
            "/dev/null",
        ],
    );
    refuse_overlapping_paths(&args).unwrap();
}

#[test]
fn extract_gene_with_separate_outputs_passes() {
    let dir = tempfile::tempdir().unwrap();
    extract(dir.path(), "in.bam", "out.bam", &[])
        .refuse_overlaps()
        .unwrap();
}

#[test]
fn extract_gene_output_equal_to_its_input_bam_is_refused() {
    let dir = tempfile::tempdir().unwrap();
    let e = extract(dir.path(), "in.bam", "in.bam", &[])
        .refuse_overlaps()
        .unwrap_err()
        .to_string();
    assert!(e.contains("--output"), "{e}");
    assert!(e.contains("is the same file as --bam"), "{e}");
}

#[test]
fn extract_gene_output_bam_index_may_not_be_the_input_index() {
    // `--output out.bam` writes out.bam.bai; the input `in.bam` is read with in.bam.bai, so naming
    // the input's index path as the output's own index clashes only when the BAMs share a name.
    let dir = tempfile::tempdir().unwrap();
    let bai = dir.path().join("in.bam.bai");
    let e = extract(
        dir.path(),
        "in.bam",
        "out.bam",
        &["--kmer-hits-output", s(&bai)],
    )
    .refuse_overlaps()
    .unwrap_err()
    .to_string();
    assert!(e.contains("--kmer-hits-output"), "{e}");
    assert!(e.contains("--bam's index (.bai)"), "{e}");
}

#[test]
fn extract_gene_complement_output_gets_an_index_that_may_not_collide() {
    let dir = tempfile::tempdir().unwrap();
    // The complement BAM's index (comp.bam.bai) would be the same file as --kmer-hits-output.
    let target = dir.path().join("comp.bam.bai");
    let e = extract(
        dir.path(),
        "in.bam",
        "out.bam",
        &[
            "--complement-output",
            s(&dir.path().join("comp.bam")),
            "--kmer-hits-output",
            s(&target),
        ],
    )
    .refuse_overlaps()
    .unwrap_err()
    .to_string();
    assert!(e.contains("--complement-output's index"), "{e}");
    assert!(e.contains("--kmer-hits-output"), "{e}");
}

#[test]
fn build_reference_kmers_output_named_as_the_fasta_index_is_refused() {
    let dir = tempfile::tempdir().unwrap();
    let fa = dir.path().join("ref.fa");
    let fai = dir.path().join("ref.fa.fai");
    let Command::BuildReferenceKmers(a) = parse(&[
        "build-reference-kmers",
        "--fasta",
        s(&fa),
        "--output",
        s(&fai),
    ]) else {
        panic!("build-reference-kmers")
    };
    let e = build_reference_kmers(&a)
        .refuse_overlaps()
        .unwrap_err()
        .to_string();
    assert!(e.contains("--fasta's .fai"), "{e}");
}

#[test]
fn build_reference_kmers_with_a_fresh_output_passes() {
    let dir = tempfile::tempdir().unwrap();
    let Command::BuildReferenceKmers(a) = parse(&[
        "build-reference-kmers",
        "--fasta",
        s(&dir.path().join("ref.fa")),
        "--output",
        s(&dir.path().join("kmers.duckdb")),
    ]) else {
        panic!("build-reference-kmers")
    };
    build_reference_kmers(&a).refuse_overlaps().unwrap();
}

#[test]
fn build_fusion_index_output_equal_to_the_annotation_is_refused() {
    let dir = tempfile::tempdir().unwrap();
    let gtf = dir.path().join("genes.gtf");
    let Command::BuildFusionIndex(a) = parse(&[
        "build-fusion-index",
        "--gene-annotation",
        s(&gtf),
        "--fasta",
        s(&dir.path().join("ref.fa")),
        "--output",
        s(&gtf),
    ]) else {
        panic!("build-fusion-index")
    };
    let e = build_fusion_index(&a)
        .refuse_overlaps()
        .unwrap_err()
        .to_string();
    assert!(e.contains("is the same file as --gene-annotation"), "{e}");
}

#[test]
fn build_fusion_index_report_outputs_may_not_share_a_path() {
    let dir = tempfile::tempdir().unwrap();
    let bed = dir.path().join("regions.bed");
    let Command::BuildFusionIndex(a) = parse(&[
        "build-fusion-index",
        "--gene-annotation",
        s(&dir.path().join("genes.gtf")),
        "--fasta",
        s(&dir.path().join("ref.fa")),
        "--output",
        s(&dir.path().join("idx.duckdb")),
        "--bed-output",
        s(&bed),
        "--gene-stats-output",
        s(&bed),
    ]) else {
        panic!("build-fusion-index")
    };
    let e = build_fusion_index(&a)
        .refuse_overlaps()
        .unwrap_err()
        .to_string();
    assert!(e.contains("--bed-output"), "{e}");
    assert!(e.contains("--gene-stats-output"), "{e}");
}

#[test]
fn genotype_output_equal_to_one_of_its_listed_inputs_is_refused() {
    let dir = tempfile::tempdir().unwrap();
    let novel = dir.path().join("novel.tsv");
    let Command::Genotype(a) = parse(&[
        "genotype",
        "--novel",
        s(&novel),
        "--junctions",
        s(&dir.path().join("junctions.tsv")),
        "--bam",
        s(&dir.path().join("in.bam")),
        "--output",
        s(&novel),
    ]) else {
        panic!("genotype")
    };
    let e = genotype(&a).refuse_overlaps().unwrap_err().to_string();
    assert!(e.contains("is the same file as --novel"), "{e}");
}

#[test]
fn genotype_output_equal_to_its_bam_index_is_refused() {
    let dir = tempfile::tempdir().unwrap();
    let bai = dir.path().join("in.bam.bai");
    let Command::Genotype(a) = parse(&[
        "genotype",
        "--novel",
        s(&dir.path().join("novel.tsv")),
        "--junctions",
        s(&dir.path().join("junctions.tsv")),
        "--bam",
        s(&dir.path().join("in.bam")),
        "--output",
        s(&bai),
    ]) else {
        panic!("genotype")
    };
    let e = genotype(&a).refuse_overlaps().unwrap_err().to_string();
    assert!(e.contains("--bam's index (.bai)"), "{e}");
}

#[test]
fn sv_stats_output_equal_to_the_reference_index_is_refused() {
    let dir = tempfile::tempdir().unwrap();
    let fa = dir.path().join("ref.fa");
    let Command::Experimental(crate::cli::ExperimentalCommand::Sv(a)) = parse(&[
        "experimental",
        "sv",
        "--bam",
        s(&dir.path().join("in.bam")),
        "--index",
        s(&dir.path().join("x.duckdb")),
        "--sample-id",
        "S",
        "--reference",
        s(&fa),
        "--gene-annotation",
        s(&dir.path().join("genes.gtf")),
        "--output",
        s(&dir.path().join("out.tsv")),
        "--stats-output",
        s(&dir.path().join("ref.fa.fai")),
    ]) else {
        panic!("sv")
    };
    let e = sv(&a).refuse_overlaps().unwrap_err().to_string();
    assert!(e.contains("--stats-output"), "{e}");
    assert!(e.contains("--reference's .fai"), "{e}");
}

#[test]
fn build_reference_positions_output_named_as_the_fasta_gzi_is_refused() {
    let dir = tempfile::tempdir().unwrap();
    let fa = dir.path().join("ref.fa.gz");
    let Command::BuildReferencePositions(a) = parse(&[
        "build-reference-positions",
        "--fasta",
        s(&fa),
        "--output",
        s(&dir.path().join("ref.fa.gz.gzi")),
    ]) else {
        panic!("build-reference-positions")
    };
    let e = build_reference_positions(&a)
        .refuse_overlaps()
        .unwrap_err()
        .to_string();
    assert!(e.contains("--fasta's .gzi"), "{e}");
}

#[test]
fn filter_primary_contigs_may_not_write_over_its_annotation_or_one_file_twice() {
    let dir = tempfile::tempdir().unwrap();
    let d = |n: &str| s(&dir.path().join(n)).to_string();
    let run = |out_fasta: &str, out_annotation: &str| {
        let argv = [
            "filter-primary-contigs".to_string(),
            "--fasta".into(),
            d("ref.fa"),
            "--annotation".into(),
            d("genes.gtf"),
            "--out-fasta".into(),
            d(out_fasta),
            "--out-annotation".into(),
            d(out_annotation),
        ];
        let argv: Vec<&str> = argv.iter().map(String::as_str).collect();
        let Command::FilterPrimaryContigs(a) = parse(&argv) else {
            panic!("filter-primary-contigs")
        };
        filter_primary_contigs(&a).refuse_overlaps()
    };
    run("out.fa", "out.gtf").unwrap();
    let e = run("out.fa", "genes.gtf").unwrap_err().to_string();
    assert!(e.contains("--out-annotation"), "{e}");
    assert!(e.contains("is the same file as --annotation"), "{e}");
    let e = run("out.fa", "out.fa").unwrap_err().to_string();
    assert!(e.contains("are the same file"), "{e}");
}

#[test]
fn shared_kmers_output_equal_to_the_index_is_refused() {
    let dir = tempfile::tempdir().unwrap();
    let idx = dir.path().join("x.duckdb");
    let Command::SharedKmers(a) = parse(&[
        "shared-kmers",
        "--gene-a",
        "GENEA",
        "--gene-b",
        "GENEB",
        "--gene-annotation",
        s(&dir.path().join("genes.gtf")),
        "--fasta",
        s(&dir.path().join("ref.fa")),
        "--index",
        s(&idx),
        "--output",
        s(&idx),
    ]) else {
        panic!("shared-kmers")
    };
    let e = shared_kmers(&a).refuse_overlaps().unwrap_err().to_string();
    assert!(e.contains("is the same file as --index"), "{e}");
}

#[test]
fn diagnose_fusion_report_may_not_replace_the_evidence_bam() {
    let dir = tempfile::tempdir().unwrap();
    let reads = dir.path().join("evidence.bam");
    let Command::DiagnoseFusion(a) = parse(&[
        "diagnose-fusion",
        "--reads",
        s(&reads),
        "--index",
        s(&dir.path().join("x.duckdb")),
        "--gene-a",
        "GENEA",
        "--gene-b",
        "GENEB",
        "--output",
        s(&reads),
    ]) else {
        panic!("diagnose-fusion")
    };
    let e = diagnose_fusion(&a)
        .refuse_overlaps()
        .unwrap_err()
        .to_string();
    assert!(e.contains("is the same file as --reads"), "{e}");
}
