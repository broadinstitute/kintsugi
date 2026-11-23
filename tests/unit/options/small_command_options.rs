//! The smaller subcommands in `src/cli.rs`: `extract-gene`, `lookup-kmer`, `scan-read`,
//! `shared-kmers`, `diagnose-fusion` and `filter-primary-contigs`, plus the dispatch from a
//! subcommand name to its `Command` variant.

use super::helpers::{
    case, case_flags, long_options, p, refusal, refusal_kind, run_cases, try_parse, with_base, Case,
};
use crate::cli::{
    Command, DiagnoseFusionArgs, ExperimentalCommand, ExtractGeneArgs, FilterPrimaryContigsArgs,
    LookupKmerArgs, ScanReadArgs, SharedKmersArgs,
};
use clap::error::ErrorKind;

fn strs(v: &[String]) -> Vec<&str> {
    v.iter().map(String::as_str).collect()
}

fn run<T>(sub: &str, base: &[(&str, &str)], extra: &[&str], pick: impl Fn(Command) -> T) -> T {
    let v = with_base(&[sub], base, extra);
    match try_parse(&strs(&v)) {
        Ok(cli) => pick(cli.command),
        Err(e) => panic!("{v:?} refused: {e}"),
    }
}

fn refused(sub: &str, base: &[(&str, &str)], extra: &[&str]) -> String {
    let v = with_base(&[sub], base, extra);
    refusal(&strs(&v))
}

fn missing_each(sub: &str, base: &[(&str, &str)]) {
    for (missing, _) in base {
        let mut v = vec![sub];
        for (f, val) in base {
            if f != missing {
                v.push(f);
                v.push(val);
            }
        }
        assert_eq!(
            refusal_kind(&v),
            ErrorKind::MissingRequiredArgument,
            "{sub} {missing}"
        );
        assert!(refusal(&v).contains(missing), "{sub} {missing}");
    }
}

// ─── extract-gene ──────────────────────────────────────────────────────────────────────────────

const EXTRACT_BASE: &[(&str, &str)] = &[
    ("--bam", "in.bam"),
    ("--index", "idx.duckdb"),
    ("--gene", "GENEA"),
    ("--output", "out.bam"),
];

fn extract(extra: &[&str]) -> ExtractGeneArgs {
    run("extract-gene", EXTRACT_BASE, extra, |c| match c {
        Command::ExtractGene(a) => a,
        other => panic!("{other:?}"),
    })
}

fn extract_cases() -> Vec<Case<ExtractGeneArgs>> {
    vec![
        case!("--bam", ["--bam", "x.bam"], |a| assert_eq!(
            a.bam,
            p("x.bam")
        )),
        case!("--index", ["--index", "x.duckdb"], |a| assert_eq!(
            a.index,
            p("x.duckdb")
        )),
        case!("--reference", ["--reference", "ref.fa"], |a| assert_eq!(
            a.reference,
            Some(p("ref.fa"))
        )),
        case!("--sample-id", ["--sample-id", "S1"], |a| assert_eq!(
            a.sample_id.as_deref(),
            Some("S1")
        )),
        case!(
            "--gene",
            ["--gene", "GENEA", "--gene", "GENEB"],
            |a| assert_eq!(a.genes, vec!["GENEA", "GENEB"])
        ),
        case!("--output", ["--output", "o.bam"], |a| assert_eq!(
            a.output,
            p("o.bam")
        )),
        case!("--kmer-size", ["--kmer-size", "29"], |a| assert_eq!(
            a.kmer_size,
            29u8
        )),
        case!("--min-kmer-hits", ["--min-kmer-hits", "5"], |a| assert_eq!(
            a.min_kmer_hits,
            5u32
        )),
        case!("--min-mapq", ["--min-mapq", "30"], |a| assert_eq!(
            a.min_mapq,
            30u8
        )),
        case!(
            "--kmer-hits-output",
            ["--kmer-hits-output", "h.tsv"],
            |a| assert_eq!(a.kmer_hits_output, Some(p("h.tsv")))
        ),
        case!(
            "--complement-output",
            ["--complement-output", "c.bam"],
            |a| assert_eq!(a.complement_output, Some(p("c.bam")))
        ),
        case!(
            "--debug-region",
            ["--debug-region", "chr1:100-200"],
            |a| assert_eq!(a.debug_region.as_deref(), Some("chr1:100-200"))
        ),
    ]
}

#[test]
fn every_extract_gene_option_lands_in_its_field_with_its_type() {
    run_cases(&extract_cases(), extract);
}

#[test]
fn every_extract_gene_option_has_an_accepting_case() {
    assert_eq!(
        case_flags(&extract_cases()),
        long_options(&["extract-gene"])
    );
}

#[test]
fn extract_gene_short_forms_name_reference_and_output() {
    let v = [
        "extract-gene",
        "--bam",
        "b",
        "--index",
        "i",
        "--gene",
        "G",
        "-o",
        "o.bam",
        "-r",
        "r.fa",
    ];
    match try_parse(&v).unwrap().command {
        Command::ExtractGene(a) => {
            assert_eq!(a.output, p("o.bam"));
            assert_eq!(a.reference, Some(p("r.fa")));
        }
        other => panic!("{other:?}"),
    }
}

#[test]
fn extract_gene_defaults_are_one_hit_and_mapq_zero() {
    let a = extract(&[]);
    assert_eq!(a.kmer_size, 23);
    assert_eq!(a.min_kmer_hits, 1);
    assert_eq!(a.min_mapq, 0);
    assert_eq!(a.reference, None);
    assert_eq!(a.sample_id, None);
    assert_eq!(a.kmer_hits_output, None);
    assert_eq!(a.complement_output, None);
    assert_eq!(a.debug_region, None);
}

#[test]
fn extract_gene_reports_each_missing_required_option() {
    missing_each("extract-gene", EXTRACT_BASE);
}

#[test]
fn extract_gene_refuses_bad_numbers_and_a_mapq_above_255() {
    for flag in ["--kmer-size", "--min-kmer-hits", "--min-mapq"] {
        for bad in ["abc", "-1", "2.5"] {
            let joined = format!("{flag}={bad}");
            let e = refused("extract-gene", EXTRACT_BASE, &[&joined]);
            assert!(e.contains(flag), "{joined}: {e}");
        }
    }
    assert!(refused("extract-gene", EXTRACT_BASE, &["--min-mapq", "256"]).contains("--min-mapq"));
    assert_eq!(extract(&["--min-mapq", "255"]).min_mapq, 255);
}

#[test]
fn extract_gene_refuses_a_bad_sample_id() {
    let e = refused("extract-gene", EXTRACT_BASE, &["--sample-id", "a\tb"]);
    assert!(e.contains("a sample id must be non-empty"), "{e}");
}

// ─── lookup-kmer and scan-read ────────────────────────────────────────────────────────────────

fn lookup_cases() -> Vec<Case<LookupKmerArgs>> {
    vec![
        case!("--index", ["--index", "x.duckdb"], |a| assert_eq!(
            a.index,
            p("x.duckdb")
        )),
        case!("--kmer", ["--kmer", "ACGT"], |a| assert_eq!(a.kmer, "ACGT")),
    ]
}

const LOOKUP_BASE: &[(&str, &str)] = &[("--index", "idx.duckdb"), ("--kmer", "ACGTACGT")];

fn lookup(extra: &[&str]) -> LookupKmerArgs {
    run("lookup-kmer", LOOKUP_BASE, extra, |c| match c {
        Command::LookupKmer(a) => a,
        other => panic!("{other:?}"),
    })
}

#[test]
fn every_lookup_kmer_option_lands_in_its_field() {
    run_cases(&lookup_cases(), lookup);
}

#[test]
fn every_lookup_kmer_option_has_an_accepting_case() {
    assert_eq!(case_flags(&lookup_cases()), long_options(&["lookup-kmer"]));
}

#[test]
fn lookup_kmer_reports_each_missing_required_option() {
    missing_each("lookup-kmer", LOOKUP_BASE);
}

const SCAN_BASE: &[(&str, &str)] = &[("--index", "idx.duckdb"), ("--read", "ACGTACGT")];

fn scan(extra: &[&str]) -> ScanReadArgs {
    run("scan-read", SCAN_BASE, extra, |c| match c {
        Command::ScanRead(a) => a,
        other => panic!("{other:?}"),
    })
}

fn scan_cases() -> Vec<Case<ScanReadArgs>> {
    vec![
        case!("--index", ["--index", "x.duckdb"], |a| assert_eq!(
            a.index,
            p("x.duckdb")
        )),
        case!("--read", ["--read", "ACGTTGCA"], |a| assert_eq!(
            a.read,
            "ACGTTGCA"
        )),
        case!("--kmer-size", ["--kmer-size", "17"], |a| assert_eq!(
            a.kmer_size,
            17u8
        )),
    ]
}

#[test]
fn every_scan_read_option_lands_in_its_field_with_its_type() {
    run_cases(&scan_cases(), scan);
}

#[test]
fn every_scan_read_option_has_an_accepting_case() {
    assert_eq!(case_flags(&scan_cases()), long_options(&["scan-read"]));
}

#[test]
fn scan_read_defaults_to_k_23_and_reports_each_missing_required_option() {
    assert_eq!(scan(&[]).kmer_size, 23);
    missing_each("scan-read", SCAN_BASE);
}

#[test]
fn scan_read_refuses_a_k_that_is_not_a_u8() {
    for bad in ["abc", "-1", "256", "2.5"] {
        let joined = format!("--kmer-size={bad}");
        let e = refused("scan-read", SCAN_BASE, &[&joined]);
        assert!(e.contains("--kmer-size"), "{joined}: {e}");
    }
}

// ─── shared-kmers ─────────────────────────────────────────────────────────────────────────────

const SHARED_BASE: &[(&str, &str)] = &[
    ("--gene-annotation", "genes.gtf"),
    ("--fasta", "ref.fa"),
    ("--gene-a", "GENEA"),
    ("--gene-b", "GENEB"),
];

fn shared(extra: &[&str]) -> SharedKmersArgs {
    run("shared-kmers", SHARED_BASE, extra, |c| match c {
        Command::SharedKmers(a) => a,
        other => panic!("{other:?}"),
    })
}

fn shared_cases() -> Vec<Case<SharedKmersArgs>> {
    vec![
        case!(
            "--gene-annotation",
            ["--gene-annotation", "a.gtf"],
            |a| assert_eq!(a.gene_annotation, p("a.gtf"))
        ),
        case!("--fasta", ["--fasta", "g.fa"], |a| assert_eq!(
            a.fasta,
            p("g.fa")
        )),
        case!("--gene-a", ["--gene-a", "X"], |a| assert_eq!(a.gene_a, "X")),
        case!("--gene-b", ["--gene-b", "Y"], |a| assert_eq!(a.gene_b, "Y")),
        case!("--kmer-size", ["--kmer-size", "15"], |a| assert_eq!(
            a.kmer_size,
            15u8
        )),
        case!("--output", ["--output", "o.tsv"], |a| assert_eq!(
            a.output,
            Some(p("o.tsv"))
        )),
        case!("--edit-distance", ["--edit-distance", "2"], |a| assert_eq!(
            a.edit_distance,
            2u32
        )),
        case!("--check-reference", ["--check-reference"], |a| assert!(
            a.check_reference
        )),
        case!("--threads", ["--threads", "2"], |a| assert_eq!(
            a.threads,
            2u32
        )),
        case!("--index", ["--index", "i.duckdb"], |a| assert_eq!(
            a.index,
            Some(p("i.duckdb"))
        )),
    ]
}

#[test]
fn every_shared_kmers_option_lands_in_its_field_with_its_type() {
    run_cases(&shared_cases(), shared);
}

#[test]
fn every_shared_kmers_option_has_an_accepting_case() {
    assert_eq!(case_flags(&shared_cases()), long_options(&["shared-kmers"]));
}

#[test]
fn shared_kmers_defaults_report_exact_matches_to_stdout_without_a_scan() {
    let a = shared(&[]);
    assert_eq!(a.kmer_size, 23);
    assert_eq!(a.output, None);
    assert_eq!(a.edit_distance, 0);
    assert!(!a.check_reference);
    assert_eq!(a.threads, 0);
    assert_eq!(a.index, None);
}

#[test]
fn shared_kmers_short_form_o_names_the_output() {
    let mut v = vec!["shared-kmers"];
    for (f, val) in SHARED_BASE {
        v.push(f);
        v.push(val);
    }
    v.extend(["-o", "short.tsv"]);
    match try_parse(&v).unwrap().command {
        Command::SharedKmers(a) => assert_eq!(a.output, Some(p("short.tsv"))),
        other => panic!("{other:?}"),
    }
}

#[test]
fn shared_kmers_reports_each_missing_required_option() {
    missing_each("shared-kmers", SHARED_BASE);
}

#[test]
fn shared_kmers_refuses_bad_numbers_and_a_switch_with_a_value() {
    for flag in ["--kmer-size", "--edit-distance", "--threads"] {
        for bad in ["abc", "-1", "2.5"] {
            let joined = format!("{flag}={bad}");
            let e = refused("shared-kmers", SHARED_BASE, &[&joined]);
            assert!(e.contains(flag), "{joined}: {e}");
        }
    }
    let e = refused("shared-kmers", SHARED_BASE, &["--check-reference", "yes"]);
    assert!(e.contains("unexpected argument 'yes'"), "{e}");
}

// ─── diagnose-fusion ──────────────────────────────────────────────────────────────────────────

const DIAG_BASE: &[(&str, &str)] = &[
    ("--reads", "ev.bam"),
    ("--index", "idx.duckdb"),
    ("--gene-a", "GENEA"),
    ("--gene-b", "GENEB"),
];

fn diag(extra: &[&str]) -> DiagnoseFusionArgs {
    run("diagnose-fusion", DIAG_BASE, extra, |c| match c {
        Command::DiagnoseFusion(a) => a,
        other => panic!("{other:?}"),
    })
}

fn diag_cases() -> Vec<Case<DiagnoseFusionArgs>> {
    vec![
        case!("--reads", ["--reads", "r.bam"], |a| assert_eq!(
            a.reads,
            p("r.bam")
        )),
        case!("--index", ["--index", "i.duckdb"], |a| assert_eq!(
            a.index,
            p("i.duckdb")
        )),
        case!("--reference", ["--reference", "ref.fa"], |a| assert_eq!(
            a.reference,
            Some(p("ref.fa"))
        )),
        case!("--gene-a", ["--gene-a", "X"], |a| assert_eq!(a.gene_a, "X")),
        case!("--gene-b", ["--gene-b", "Y"], |a| assert_eq!(a.gene_b, "Y")),
        case!("--kmer-size", ["--kmer-size", "19"], |a| assert_eq!(
            a.kmer_size,
            19u8
        )),
        case!("--min-anchor", ["--min-anchor", "7"], |a| assert_eq!(
            a.min_anchor,
            7u32
        )),
        case!("--output", ["--output", "rep.txt"], |a| assert_eq!(
            a.output,
            Some(p("rep.txt"))
        )),
        case!(
            "--per-read-output",
            ["--per-read-output", "pr.tsv"],
            |a| assert_eq!(a.per_read_output, Some(p("pr.tsv")))
        ),
    ]
}

#[test]
fn every_diagnose_fusion_option_lands_in_its_field_with_its_type() {
    run_cases(&diag_cases(), diag);
}

#[test]
fn every_diagnose_fusion_option_has_an_accepting_case() {
    assert_eq!(
        case_flags(&diag_cases()),
        long_options(&["diagnose-fusion"])
    );
}

#[test]
fn diagnose_fusion_defaults_are_k_23_anchor_3_and_stdout() {
    let a = diag(&[]);
    assert_eq!(a.kmer_size, 23);
    assert_eq!(a.min_anchor, 3);
    assert_eq!(a.output, None);
    assert_eq!(a.per_read_output, None);
    assert_eq!(a.reference, None);
}

#[test]
fn diagnose_fusion_short_forms_name_reference_and_output() {
    let mut v = vec!["diagnose-fusion"];
    for (f, val) in DIAG_BASE {
        v.push(f);
        v.push(val);
    }
    v.extend(["-r", "r.fa", "-o", "o.txt"]);
    match try_parse(&v).unwrap().command {
        Command::DiagnoseFusion(a) => {
            assert_eq!(a.reference, Some(p("r.fa")));
            assert_eq!(a.output, Some(p("o.txt")));
        }
        other => panic!("{other:?}"),
    }
}

#[test]
fn diagnose_fusion_reports_each_missing_required_option() {
    missing_each("diagnose-fusion", DIAG_BASE);
}

#[test]
fn diagnose_fusion_refuses_bad_numbers() {
    for flag in ["--kmer-size", "--min-anchor"] {
        for bad in ["abc", "-1", "2.5"] {
            let joined = format!("{flag}={bad}");
            let e = refused("diagnose-fusion", DIAG_BASE, &[&joined]);
            assert!(e.contains(flag), "{joined}: {e}");
        }
    }
}

// ─── filter-primary-contigs ───────────────────────────────────────────────────────────────────

fn filter(args: &[&str]) -> FilterPrimaryContigsArgs {
    let mut v = vec!["filter-primary-contigs"];
    v.extend(args);
    match try_parse(&v) {
        Ok(cli) => match cli.command {
            Command::FilterPrimaryContigs(a) => a,
            other => panic!("{other:?}"),
        },
        Err(e) => panic!("{v:?} refused: {e}"),
    }
}

fn filter_cases() -> Vec<Case<FilterPrimaryContigsArgs>> {
    vec![
        case!(
            "--fasta",
            ["--fasta", "g.fa", "--out-fasta", "o.fa"],
            |a| assert_eq!(a.fasta, Some(p("g.fa")))
        ),
        case!(
            "--out-fasta",
            ["--out-fasta", "o.fa", "--fasta", "g.fa"],
            |a| assert_eq!(a.out_fasta, Some(p("o.fa")))
        ),
        case!(
            "--annotation",
            ["--annotation", "g.gtf.gz", "--out-annotation", "o.gtf.gz"],
            |a| assert_eq!(a.annotation, Some(p("g.gtf.gz")))
        ),
        case!(
            "--out-annotation",
            ["--out-annotation", "o.gtf", "--annotation", "g.gtf"],
            |a| assert_eq!(a.out_annotation, Some(p("o.gtf")))
        ),
    ]
}

#[test]
fn every_filter_primary_contigs_option_lands_in_its_field() {
    run_cases(&filter_cases(), filter);
}

#[test]
fn every_filter_primary_contigs_option_has_an_accepting_case() {
    assert_eq!(
        case_flags(&filter_cases()),
        long_options(&["filter-primary-contigs"])
    );
}

#[test]
fn filter_primary_contigs_accepts_both_pairs_together() {
    let a = filter(&[
        "--fasta",
        "g.fa",
        "--out-fasta",
        "o.fa",
        "--annotation",
        "a.gtf",
        "--out-annotation",
        "o.gtf",
    ]);
    assert_eq!(a.fasta, Some(p("g.fa")));
    assert_eq!(a.out_fasta, Some(p("o.fa")));
    assert_eq!(a.annotation, Some(p("a.gtf")));
    assert_eq!(a.out_annotation, Some(p("o.gtf")));
}

#[test]
fn filter_primary_contigs_parses_with_no_option_and_leaves_the_refusal_to_the_command() {
    let a = filter(&[]);
    assert_eq!(
        (a.fasta, a.out_fasta, a.annotation, a.out_annotation),
        (None, None, None, None)
    );
}

#[test]
fn each_filter_input_requires_its_output_and_back() {
    for (given, needs) in [
        ("--fasta", "--out-fasta"),
        ("--out-fasta", "--fasta"),
        ("--annotation", "--out-annotation"),
        ("--out-annotation", "--annotation"),
    ] {
        let v = ["filter-primary-contigs", given, "x"];
        assert_eq!(
            refusal_kind(&v),
            ErrorKind::MissingRequiredArgument,
            "{given}"
        );
        assert!(refusal(&v).contains(needs), "{given}");
    }
}

// ─── dispatch from the subcommand name to its variant ─────────────────────────────────────────

#[test]
fn each_subcommand_name_selects_its_command_variant() {
    let cases: Vec<(Vec<&str>, &str)> = vec![
        (
            vec!["fusions", "--bam", "b", "--index", "i", "--output", "o"],
            "Fusions",
        ),
        (
            vec![
                "genotype",
                "--novel",
                "n",
                "--junctions",
                "j",
                "--bam",
                "b",
                "--output",
                "o",
            ],
            "Genotype",
        ),
        (
            vec![
                "build-fusion-index",
                "--gene-annotation",
                "g",
                "--fasta",
                "f",
                "-o",
                "o",
            ],
            "BuildFusionIndex",
        ),
        (
            vec!["build-reference-kmers", "--fasta", "f", "--output", "o"],
            "BuildReferenceKmers",
        ),
        (
            vec!["build-reference-positions", "--fasta", "f", "--output", "o"],
            "BuildReferencePositions",
        ),
        (
            vec![
                "extract-gene",
                "--bam",
                "b",
                "--index",
                "i",
                "--gene",
                "G",
                "-o",
                "o",
            ],
            "ExtractGene",
        ),
        (
            vec!["lookup-kmer", "--index", "i", "--kmer", "ACGT"],
            "LookupKmer",
        ),
        (
            vec!["scan-read", "--index", "i", "--read", "ACGT"],
            "ScanRead",
        ),
        (
            vec![
                "shared-kmers",
                "--gene-annotation",
                "g",
                "--fasta",
                "f",
                "--gene-a",
                "A",
                "--gene-b",
                "B",
            ],
            "SharedKmers",
        ),
        (
            vec![
                "diagnose-fusion",
                "--reads",
                "r",
                "--index",
                "i",
                "--gene-a",
                "A",
                "--gene-b",
                "B",
            ],
            "DiagnoseFusion",
        ),
        (vec!["filter-primary-contigs"], "FilterPrimaryContigs"),
        (
            vec![
                "experimental",
                "sv",
                "--bam",
                "b",
                "--index",
                "i",
                "--sample-id",
                "S",
                "--output",
                "o",
                "--reference",
                "r",
                "--gene-annotation",
                "g",
            ],
            "Experimental",
        ),
    ];
    for (args, variant) in cases {
        let cmd = try_parse(&args)
            .unwrap_or_else(|e| panic!("{args:?}: {e}"))
            .command;
        let name = format!("{cmd:?}");
        assert!(
            name.starts_with(variant),
            "{args:?} gave {}",
            &name[..name.len().min(40)]
        );
        if variant == "Experimental" {
            assert!(matches!(
                cmd,
                Command::Experimental(ExperimentalCommand::Sv(_))
            ));
        }
    }
}

#[test]
fn an_unknown_subcommand_and_a_missing_subcommand_are_refused() {
    let e = refusal(&["fuse"]);
    assert!(e.contains("unrecognized subcommand 'fuse'"), "{e}");
    assert_eq!(
        refusal_kind(&[]),
        ErrorKind::DisplayHelpOnMissingArgumentOrSubcommand
    );
    assert_eq!(
        refusal_kind(&["experimental"]),
        ErrorKind::DisplayHelpOnMissingArgumentOrSubcommand
    );
}

#[test]
fn the_old_subcommand_spelling_with_underscores_is_refused() {
    let e = refusal(&["build_fusion_index"]);
    assert!(e.contains("unrecognized subcommand"), "{e}");
}
