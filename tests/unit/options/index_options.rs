//! `BuildFusionIndexArgs` in `src/cli.rs`: every `kintsugi build-fusion-index` option parses into
//! its field, takes its documented default, and is refused with a bad value or without what it
//! requires.

use super::helpers::{
    case, case_flags, long_options, p, refusal, refusal_kind, run_cases, try_parse, with_base, Case,
};
use crate::cli::{BuildFusionIndexArgs, Command};
use clap::error::ErrorKind;

const BASE: &[(&str, &str)] = &[
    ("--gene-annotation", "genes.gtf"),
    ("--fasta", "ref.fa"),
    ("--output", "idx.duckdb"),
];

fn argv(extra: &[&str]) -> Vec<String> {
    let mut v = with_base(&["build-fusion-index"], BASE, extra);
    // `-o` is the short form of `--output`.
    if extra.contains(&"-o") {
        let i = v.iter().position(|s| s == "--output").unwrap();
        v.drain(i..i + 2);
    }
    v
}

fn parse(extra: &[&str]) -> BuildFusionIndexArgs {
    let v = argv(extra);
    let refs: Vec<&str> = v.iter().map(String::as_str).collect();
    match try_parse(&refs) {
        Ok(cli) => match cli.command {
            Command::BuildFusionIndex(a) => a,
            other => panic!("not build-fusion-index: {other:?}"),
        },
        Err(e) => panic!("{refs:?} refused: {e}"),
    }
}

fn refused(extra: &[&str]) -> String {
    let v = argv(extra);
    let refs: Vec<&str> = v.iter().map(String::as_str).collect();
    refusal(&refs)
}

fn cases() -> Vec<Case<BuildFusionIndexArgs>> {
    vec![
        case!(
            "--gene-annotation",
            ["--gene-annotation", "ann.txt.gz"],
            |a| assert_eq!(a.gene_annotation, p("ann.txt.gz"))
        ),
        case!("--fasta", ["--fasta", "g.fa"], |a| assert_eq!(
            a.fasta,
            p("g.fa")
        )),
        case!("--kmer-size", ["--kmer-size", "31"], |a| assert_eq!(
            a.kmer_size,
            31u8
        )),
        case!(
            "--min-gene-kmers",
            ["--min-gene-kmers", "40"],
            |a| assert_eq!(a.min_gene_kmers, 40u32)
        ),
        case!("--output", ["--output", "x.duckdb"], |a| assert_eq!(
            a.output,
            p("x.duckdb")
        )),
        case!("--genes", ["--genes", "panel.txt"], |a| assert_eq!(
            a.genes,
            Some(p("panel.txt"))
        )),
        case!(
            "--allow-empty-genes",
            [
                "--allow-empty-genes",
                "GENEA,GENEB",
                "--allow-empty-genes",
                "GENEC"
            ],
            |a| assert_eq!(a.allow_empty_genes, vec!["GENEA", "GENEB", "GENEC"])
        ),
        case!(
            "--check-genome-uniqueness",
            ["--check-genome-uniqueness"],
            |a| assert!(a.check_genome_uniqueness)
        ),
        case!(
            "--max-genome-copies",
            ["--max-genome-copies", "3"],
            |a| assert_eq!(a.max_genome_copies, 3u32)
        ),
        case!(
            "--copy-histogram-output",
            ["--copy-histogram-output", "hist.tsv"],
            |a| assert_eq!(a.copy_histogram_output, Some(p("hist.tsv")))
        ),
        case!("--bed-output", ["--bed-output", "u.bed"], |a| assert_eq!(
            a.bed_output,
            Some(p("u.bed"))
        )),
        case!(
            "--bed-output-by-copies",
            ["--bed-output-by-copies", "tiers"],
            |a| assert_eq!(a.bed_output_by_copies, Some(p("tiers")))
        ),
        case!(
            "--gene-stats-output",
            ["--gene-stats-output", "stats.tsv"],
            |a| assert_eq!(a.gene_stats_output, Some(p("stats.tsv")))
        ),
        case!(
            "--edit-distance-filter",
            ["--edit-distance-filter", "2"],
            |a| assert_eq!(a.edit_distance_filter, 2u32)
        ),
        case!(
            "--panel-unique-genes",
            [
                "--panel-unique-genes",
                "GENEA,GENEB",
                "--panel-unique-genes",
                "GENEC"
            ],
            |a| assert_eq!(a.panel_unique_genes, vec!["GENEA", "GENEB", "GENEC"])
        ),
        case!("--threads", ["--threads", "6"], |a| assert_eq!(
            a.threads,
            6u32
        )),
        case!("--gene-padding", ["--gene-padding", "150"], |a| assert_eq!(
            a.gene_padding,
            150u64
        )),
    ]
}

#[test]
fn every_build_fusion_index_option_lands_in_its_field_with_its_type() {
    run_cases(&cases(), parse);
}

#[test]
fn every_build_fusion_index_option_has_an_accepting_case() {
    assert_eq!(case_flags(&cases()), long_options(&["build-fusion-index"]));
}

#[test]
fn the_short_form_o_names_the_output() {
    assert_eq!(parse(&["-o", "short.duckdb"]).output, p("short.duckdb"));
}

#[test]
fn a_build_given_only_its_required_options_has_every_default() {
    let a = parse(&[]);
    assert_eq!(a.gene_annotation, p("genes.gtf"));
    assert_eq!(a.fasta, p("ref.fa"));
    assert_eq!(a.output, p("idx.duckdb"));
    assert_eq!(a.kmer_size, 23);
    assert_eq!(a.min_gene_kmers, 1);
    assert_eq!(a.genes, None);
    assert!(a.allow_empty_genes.is_empty());
    assert!(!a.check_genome_uniqueness);
    assert_eq!(a.max_genome_copies, 1);
    assert_eq!(a.copy_histogram_output, None);
    assert_eq!(a.bed_output, None);
    assert_eq!(a.bed_output_by_copies, None);
    assert_eq!(a.gene_stats_output, None);
    assert_eq!(a.edit_distance_filter, 0);
    assert!(a.panel_unique_genes.is_empty());
    assert_eq!(a.threads, 0);
    assert_eq!(a.gene_padding, 0);
}

#[test]
fn each_required_build_fusion_index_option_is_reported_when_missing() {
    for (missing, _) in BASE {
        let mut v = vec!["build-fusion-index"];
        for (f, val) in BASE {
            if f != missing {
                v.push(f);
                v.push(val);
            }
        }
        assert_eq!(
            refusal_kind(&v),
            ErrorKind::MissingRequiredArgument,
            "{missing}"
        );
        assert!(refusal(&v).contains(missing), "{missing}");
    }
}

#[test]
fn a_count_option_refuses_text_a_negative_and_a_fraction() {
    for flag in [
        "--kmer-size",
        "--min-gene-kmers",
        "--max-genome-copies",
        "--edit-distance-filter",
        "--threads",
        "--gene-padding",
    ] {
        for bad in ["abc", "-1", "2.5"] {
            let joined = format!("{flag}={bad}");
            let e = refused(&[&joined]);
            assert!(e.contains(flag), "{joined}: {e}");
        }
    }
}

#[test]
fn a_count_beyond_its_type_is_refused() {
    assert!(refused(&["--kmer-size", "256"]).contains("--kmer-size"));
    assert!(refused(&["--min-gene-kmers", "4294967296"]).contains("--min-gene-kmers"));
    assert_eq!(
        parse(&["--gene-padding", "4294967296"]).gene_padding,
        4_294_967_296
    );
}

#[test]
fn the_genome_uniqueness_switch_takes_no_value() {
    let e = refused(&["--check-genome-uniqueness", "true"]);
    assert!(e.contains("unexpected argument 'true'"), "{e}");
}

#[test]
fn a_gene_list_option_splits_on_commas_and_accumulates() {
    let a = parse(&["--allow-empty-genes", "A,B,C"]);
    assert_eq!(a.allow_empty_genes, vec!["A", "B", "C"]);
    let a = parse(&["--panel-unique-genes", "X", "--panel-unique-genes", "Y,Z"]);
    assert_eq!(a.panel_unique_genes, vec!["X", "Y", "Z"]);
}

#[test]
fn the_retired_edit_distance_name_is_not_an_option() {
    let e = refused(&["--edit-distance", "1"]);
    assert!(e.contains("unexpected argument '--edit-distance'"), "{e}");
}
