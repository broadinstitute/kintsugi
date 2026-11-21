//! `FusionsArgs` in `src/cli.rs`: every `kintsugi fusions` option parses into its field, takes
//! its documented default, and is refused with a bad value or without what it requires.

use std::path::PathBuf;

use super::helpers::{case, case_flags, long_options, p, refusal, run_cases, with_base, Case};
use crate::cli::{Ceiling, Command, FusionsArgs};
use clap::error::ErrorKind;

const BASE: &[(&str, &str)] = &[
    ("--bam", "in.bam"),
    ("--index", "idx.duckdb"),
    ("--output", "out.parquet"),
];

fn argv(extra: &[&str]) -> Vec<String> {
    let mut v = with_base(&["fusions"], BASE, extra);
    // `--bam` and `--fastq` exclude one another.
    if extra.contains(&"--fastq") && !extra.contains(&"--bam") {
        let i = v.iter().position(|s| s == "--bam").unwrap();
        v.drain(i..i + 2);
    }
    v
}

fn parse(extra: &[&str]) -> FusionsArgs {
    let v = argv(extra);
    let refs: Vec<&str> = v.iter().map(String::as_str).collect();
    match super::helpers::try_parse(&refs) {
        Ok(cli) => match cli.command {
            Command::Fusions(a) => a,
            other => panic!("not fusions: {other:?}"),
        },
        Err(e) => panic!("{refs:?} refused: {e}"),
    }
}

fn refused(extra: &[&str]) -> String {
    let v = argv(extra);
    let refs: Vec<&str> = v.iter().map(String::as_str).collect();
    refusal(&refs)
}

fn cases() -> Vec<Case<FusionsArgs>> {
    vec![
        case!("--bam", ["--bam", "reads.cram"], |a| assert_eq!(
            a.bam,
            Some(p("reads.cram"))
        )),
        case!(
            "--fastq",
            ["--fastq", "r1.fq", "r2.fq", "--sample-id", "S1"],
            |a| assert_eq!(a.fastq, vec![p("r1.fq"), p("r2.fq")])
        ),
        case!("--index", ["--index", "other.duckdb"], |a| assert_eq!(
            a.index,
            p("other.duckdb")
        )),
        case!("--reference", ["--reference", "ref.fa"], |a| assert_eq!(
            a.reference,
            Some(p("ref.fa"))
        )),
        case!(
            "--keep-duplicate-flagged",
            ["--keep-duplicate-flagged"],
            |a| assert!(a.keep_duplicate_flagged)
        ),
        case!(
            "--allow-duplicate-primary-records",
            ["--allow-duplicate-primary-records", "true"],
            |a| assert!(a.allow_duplicate_primary_records)
        ),
        case!("--sample-id", ["--sample-id", "S1"], |a| assert_eq!(
            a.sample_id.as_deref(),
            Some("S1")
        )),
        case!("--output", ["--output", "calls.parquet"], |a| assert_eq!(
            a.output,
            p("calls.parquet")
        )),
        case!("--kmer-size", ["--kmer-size", "31"], |a| assert_eq!(
            a.kmer_size,
            31u8
        )),
        case!("--min-kmer-hits", ["--min-kmer-hits", "4"], |a| assert_eq!(
            a.min_kmer_hits,
            4u32
        )),
        case!(
            "--min-supporting-fragments",
            ["--min-supporting-fragments", "6"],
            |a| assert_eq!(a.min_supporting_fragments, 6u32)
        ),
        case!("--threads", ["--threads", "8"], |a| assert_eq!(
            a.threads,
            8u32
        )),
        case!(
            "--reads-output",
            ["--reads-output", "ev.bam"],
            |a| assert_eq!(a.reads_output, Some(p("ev.bam")))
        ),
        case!(
            "--tsv-output",
            ["--tsv-output", "calls.tsv"],
            |a| assert_eq!(a.tsv_output, Some(p("calls.tsv")))
        ),
        case!(
            "--vcf-output",
            ["--vcf-output", "calls.vcf", "--reference", "ref.fa"],
            |a| assert_eq!(a.vcf_output, Some(p("calls.vcf")))
        ),
        case!("--vcf-pass-only", ["--vcf-pass-only"], |a| assert!(
            a.vcf_pass_only
        )),
        case!(
            "--vcf-breakends",
            [
                "--vcf-breakends",
                "--vcf-output",
                "calls.vcf",
                "--reference",
                "ref.fa"
            ],
            |a| assert!(a.vcf_breakends)
        ),
        case!(
            "--fusion-qc-output",
            ["--fusion-qc-output", "qc.json"],
            |a| assert_eq!(a.fusion_qc_output, Some(p("qc.json")))
        ),
        case!(
            "--fusion-vaf-output",
            ["--fusion-vaf-output", "vaf.tsv"],
            |a| assert_eq!(a.fusion_vaf_output, Some(p("vaf.tsv")))
        ),
        case!(
            "--fusion-fragments-output",
            ["--fusion-fragments-output", "frag.tsv"],
            |a| assert_eq!(a.fusion_fragments_output, Some(p("frag.tsv")))
        ),
        case!(
            "--kmer-hits-output",
            ["--kmer-hits-output", "hits.tsv"],
            |a| assert_eq!(a.kmer_hits_output, Some(p("hits.tsv")))
        ),
        case!(
            "--reference-kmers",
            ["--reference-kmers", "ref.kmers"],
            |a| assert_eq!(a.reference_kmers, Some(p("ref.kmers")))
        ),
        case!(
            "--reference-positions",
            [
                "--reference-positions",
                "ref.pos",
                "--reference-kmers",
                "ref.kmers"
            ],
            |a| assert_eq!(a.reference_positions, Some(p("ref.pos")))
        ),
        case!("--anatomy-pad", ["--anatomy-pad", "1000"], |a| assert_eq!(
            a.anatomy_pad,
            1000usize
        )),
        case!(
            "--gene-annotation",
            ["--gene-annotation", "genes.gtf"],
            |a| assert_eq!(a.gene_annotation, Some(p("genes.gtf")))
        ),
        case!("--cytobands", ["--cytobands", "bands.txt"], |a| assert_eq!(
            a.cytobands,
            Some(p("bands.txt"))
        )),
        case!(
            "--mane-summary",
            ["--mane-summary", "mane.txt"],
            |a| assert_eq!(a.mane_summary, Some(p("mane.txt")))
        ),
        case!("--second-pass", ["--second-pass", "false"], |a| assert_eq!(
            a.second_pass,
            Some(false)
        )),
        case!(
            "--second-pass-min-block",
            ["--second-pass-min-block", "12"],
            |a| assert_eq!(a.second_pass_min_block, 12usize)
        ),
        case!(
            "--second-pass-min-crossing-windows",
            ["--second-pass-min-crossing-windows", "9"],
            |a| assert_eq!(a.second_pass_min_crossing_windows, 9u32)
        ),
        case!(
            "--second-pass-max-recruit-molecules",
            ["--second-pass-max-recruit-molecules", "20"],
            |a| assert_eq!(a.second_pass_max_recruit_molecules, 20usize)
        ),
        case!(
            "--second-pass-min-recruit-molecules",
            ["--second-pass-min-recruit-molecules", "3"],
            |a| assert_eq!(a.second_pass_min_recruit_molecules, 3usize)
        ),
        case!("--breakends", ["--breakends", "false"], |a| assert_eq!(
            a.breakends,
            Some(false)
        )),
        case!(
            "--breakend-placement",
            ["--breakend-placement", "sa"],
            |a| assert_eq!(a.breakend_placement, "sa")
        ),
        case!(
            "--breakend-min-molecules",
            ["--breakend-min-molecules", "5"],
            |a| assert_eq!(a.breakend_min_molecules, Some(5u32))
        ),
        case!(
            "--breakend-min-straddle-block",
            ["--breakend-min-straddle-block", "10"],
            |a| assert_eq!(a.breakend_min_straddle_block, 10usize)
        ),
        case!(
            "--breakend-max-per-gene",
            ["--breakend-max-per-gene", "2"],
            |a| assert_eq!(a.breakend_max_per_gene, 2usize)
        ),
        case!(
            "--bridge-max-span",
            ["--bridge-max-span", "50000"],
            |a| assert_eq!(a.bridge_max_span, 50_000i64)
        ),
        case!(
            "--bridge-min-arm-molecules",
            ["--bridge-min-arm-molecules", "7"],
            |a| assert_eq!(a.bridge_min_arm_molecules, 7usize)
        ),
        case!(
            "--bridge-min-partner-molecules",
            ["--bridge-min-partner-molecules", "3"],
            |a| assert_eq!(a.bridge_min_partner_molecules, Some(3usize))
        ),
        case!(
            "--bridge-min-verified-arm-molecules",
            ["--bridge-min-verified-arm-molecules", "2"],
            |a| assert_eq!(a.bridge_min_verified_arm_molecules, 2usize)
        ),
        case!("--breakend-names", ["--breakend-names"], |a| assert_eq!(
            a.breakend_names,
            Some(true)
        )),
        case!(
            "--breakend-name-margin",
            ["--breakend-name-margin", "3"],
            |a| assert_eq!(a.breakend_name_margin, 3u8)
        ),
        case!(
            "--breakend-name-min-molecules",
            ["--breakend-name-min-molecules", "9"],
            |a| assert_eq!(a.breakend_name_min_molecules, 9usize)
        ),
        case!(
            "--fusion-named-breakends-output",
            ["--fusion-named-breakends-output", "named.tsv"],
            |a| assert_eq!(a.fusion_named_breakends_output, Some(p("named.tsv")))
        ),
        case!(
            "--fusion-breakends-output",
            ["--fusion-breakends-output", "bk.tsv"],
            |a| assert_eq!(a.fusion_breakends_output, Some(p("bk.tsv")))
        ),
        case!(
            "--fusion-novel-kmers-output",
            ["--fusion-novel-kmers-output", "novel.tsv"],
            |a| assert_eq!(a.fusion_novel_kmers_output, Some(p("novel.tsv")))
        ),
        case!(
            "--seed-novel-first",
            ["--seed-novel-first", "false"],
            |a| assert!(!a.seed_novel_first)
        ),
        case!(
            "--fusion-seams-output",
            ["--fusion-seams-output", "seams.tsv"],
            |a| assert_eq!(a.fusion_seams_output, Some(p("seams.tsv")))
        ),
        case!(
            "--fusion-background-output",
            ["--fusion-background-output", "bg.tsv"],
            |a| assert_eq!(a.fusion_background_output, Some(p("bg.tsv")))
        ),
        case!(
            "--fusion-molecules-output",
            ["--fusion-molecules-output", "mol.tsv"],
            |a| assert_eq!(a.fusion_molecules_output, Some(p("mol.tsv")))
        ),
        case!(
            "--molecules-min-span",
            ["--molecules-min-span", "2"],
            |a| assert_eq!(a.molecules_min_span, 2usize)
        ),
        case!("--min-novel-run", ["--min-novel-run", "5"], |a| assert_eq!(
            a.min_novel_run,
            5usize
        )),
        case!(
            "--report-pileup-min-fragments",
            ["--report-pileup-min-fragments", "4"],
            |a| assert_eq!(a.report_pileup_min_fragments, 4u32)
        ),
        case!(
            "--breakpoints-output",
            ["--breakpoints-output", "bp.tsv"],
            |a| assert_eq!(a.breakpoints_output, Some(p("bp.tsv")))
        ),
        case!(
            "--fusion-contigs-output",
            ["--fusion-contigs-output", "contigs.fa"],
            |a| assert_eq!(a.fusion_contigs_output, Some(p("contigs.fa")))
        ),
        case!(
            "--fusion-pool-fastq",
            ["--fusion-pool-fastq", "pool"],
            |a| assert_eq!(a.fusion_pool_fastq, Some(p("pool")))
        ),
        case!(
            "--fusion-repool-flips",
            ["--fusion-repool-flips", "7"],
            |a| assert_eq!(a.fusion_repool_flips, 7usize)
        ),
        case!(
            "--fusion-repool-mismatches",
            ["--fusion-repool-mismatches", "11"],
            |a| assert_eq!(a.fusion_repool_mismatches, 11usize)
        ),
        case!(
            "--fusion-pool-pair",
            ["--fusion-pool-pair", "GENEA::GENEB"],
            |a| assert_eq!(a.fusion_pool_pair.as_deref(), Some("GENEA::GENEB"))
        ),
        case!(
            "--fusion-html-report",
            ["--fusion-html-report", "r.html"],
            |a| assert_eq!(a.fusion_html_report, Some(p("r.html")))
        ),
        case!(
            "--fusion-junction-calls",
            ["--fusion-junction-calls", "junctions.tsv"],
            |a| assert_eq!(a.fusion_junction_calls, Some(p("junctions.tsv")))
        ),
        case!(
            "--min-junction-spanning-molecules",
            ["--min-junction-spanning-molecules", "5"],
            |a| assert_eq!(a.min_junction_spanning_molecules, 5u32)
        ),
        case!(
            "--junction-straddle-max-insert",
            ["--junction-straddle-max-insert", "600"],
            |a| assert_eq!(a.junction_straddle_max_insert, 600u32)
        ),
        case!(
            "--min-contig-molecules",
            ["--min-contig-molecules", "0"],
            |a| assert_eq!(a.min_contig_molecules, 0u32)
        ),
        case!(
            "--max-contig-mm-rate",
            ["--max-contig-mm-rate", "0.02"],
            |a| assert_eq!(a.max_contig_mm_rate.0, Some(0.02))
        ),
        case!(
            "--min-arm-kmer-run",
            ["--min-arm-kmer-run", "0"],
            |a| assert_eq!(a.min_arm_kmer_run, 0u32)
        ),
        case!(
            "--require-breakpoint",
            ["--require-breakpoint", "false"],
            |a| assert!(!a.require_breakpoint)
        ),
        case!(
            "--junction-boundaries",
            ["--junction-boundaries", "false"],
            |a| assert!(!a.junction_boundaries)
        ),
        case!(
            "--marker-metrics",
            ["--marker-metrics", "false"],
            |a| assert!(!a.marker_metrics)
        ),
        case!(
            "--marker-support",
            ["--marker-support", "false"],
            |a| assert!(!a.marker_support)
        ),
        case!(
            "--min-distinct-starts",
            ["--min-distinct-starts", "0"],
            |a| assert_eq!(a.min_distinct_starts, 0u32)
        ),
        case!(
            "--max-contig-dup-ratio",
            ["--max-contig-dup-ratio", "0.5"],
            |a| assert_eq!(a.max_contig_dup_ratio.0, Some(0.5))
        ),
        case!(
            "--max-kmer-copies",
            ["--max-kmer-copies", "3"],
            |a| assert_eq!(a.max_kmer_copies, Some(3u32))
        ),
        case!(
            "--min-coherent-fragments",
            ["--min-coherent-fragments", "2"],
            |a| assert_eq!(a.min_coherent_fragments, 2u32)
        ),
        case!("--min-anchor-kmers", ["--min-anchor-kmers", "5"], |a| {
            assert_eq!(a.min_anchor_kmers, 5u32)
        }),
        case!("--emit-unique-anchor", ["--emit-unique-anchor"], |a| {
            assert!(a.emit_unique_anchor)
        }),
        case!("--skip-version-check", ["--skip-version-check"], |a| {
            assert!(a.skip_version_check)
        }),
        case!(
            "--require-artifact-fingerprints",
            ["--require-artifact-fingerprints", "false"],
            |a| assert!(!a.require_artifact_fingerprints)
        ),
    ]
}

#[test]
fn every_fusions_option_lands_in_its_field_with_its_type() {
    run_cases(&cases(), parse);
}

#[test]
fn every_fusions_option_has_an_accepting_case() {
    assert_eq!(case_flags(&cases()), long_options(&["fusions"]));
}

#[test]
fn the_short_forms_o_and_r_name_output_and_reference() {
    let a = parse(&["-r", "ref.fa"]);
    assert_eq!(a.reference, Some(p("ref.fa")));
    let v = [
        "fusions",
        "--bam",
        "b.bam",
        "--index",
        "i",
        "-o",
        "o.parquet",
    ];
    match super::helpers::try_parse(&v).unwrap().command {
        Command::Fusions(a) => assert_eq!(a.output, p("o.parquet")),
        other => panic!("{other:?}"),
    }
}

#[test]
fn a_run_given_only_its_required_options_has_every_default() {
    let a = parse(&[]);
    assert_eq!(a.bam, Some(p("in.bam")));
    assert_eq!(a.index, p("idx.duckdb"));
    assert_eq!(a.output, p("out.parquet"));
    assert!(a.fastq.is_empty());
    assert_eq!(a.reference, None);
    assert!(!a.keep_duplicate_flagged);
    assert!(!a.allow_duplicate_primary_records);
    assert_eq!(a.sample_id, None);
    assert_eq!(a.kmer_size, 23);
    assert_eq!(a.min_kmer_hits, 1);
    assert_eq!(a.min_supporting_fragments, 1);
    assert_eq!(a.threads, 1);
    assert_eq!(a.reads_output, None);
    assert_eq!(a.tsv_output, None);
    assert_eq!(a.vcf_output, None);
    assert!(!a.vcf_pass_only);
    assert!(!a.vcf_breakends);
    assert_eq!(a.fusion_qc_output, None);
    assert_eq!(a.fusion_vaf_output, None);
    assert_eq!(a.fusion_fragments_output, None);
    assert_eq!(a.kmer_hits_output, None);
    assert_eq!(a.reference_kmers, None);
    assert_eq!(a.reference_positions, None);
    assert_eq!(a.anatomy_pad, 250_000);
    assert_eq!(a.gene_annotation, None);
    assert_eq!(a.cytobands, None);
    assert_eq!(a.mane_summary, None);
    assert_eq!(a.second_pass, None);
    assert_eq!(a.second_pass_min_block, 8);
    assert_eq!(a.second_pass_min_crossing_windows, 5);
    assert_eq!(a.second_pass_max_recruit_molecules, 50);
    assert_eq!(a.second_pass_min_recruit_molecules, 2);
    assert_eq!(a.breakends, None);
    assert_eq!(a.breakend_placement, "kmer");
    assert_eq!(a.breakend_min_molecules, None);
    assert_eq!(a.breakend_min_straddle_block, 8);
    assert_eq!(a.breakend_max_per_gene, 6);
    assert_eq!(a.bridge_max_span, 25_000);
    assert_eq!(a.bridge_min_arm_molecules, 4);
    assert_eq!(a.bridge_min_partner_molecules, None);
    assert_eq!(a.bridge_min_verified_arm_molecules, 0);
    assert_eq!(a.breakend_names, None);
    assert_eq!(a.breakend_name_margin, 2);
    assert_eq!(a.breakend_name_min_molecules, 4);
    assert_eq!(a.fusion_named_breakends_output, None);
    assert_eq!(a.fusion_breakends_output, None);
    assert_eq!(a.fusion_novel_kmers_output, None);
    assert!(a.seed_novel_first);
    assert_eq!(a.fusion_seams_output, None);
    assert_eq!(a.fusion_background_output, None);
    assert_eq!(a.fusion_molecules_output, None);
    assert_eq!(a.molecules_min_span, 1);
    assert_eq!(a.min_novel_run, 1);
    assert_eq!(a.report_pileup_min_fragments, 1);
    assert_eq!(a.breakpoints_output, None);
    assert_eq!(a.fusion_contigs_output, None);
    assert_eq!(a.fusion_pool_fastq, None);
    assert_eq!(a.fusion_repool_flips, 5);
    assert_eq!(a.fusion_repool_mismatches, 8);
    assert_eq!(a.fusion_pool_pair, None);
    assert_eq!(a.fusion_html_report, None);
    assert_eq!(a.fusion_junction_calls, None);
    assert_eq!(a.min_junction_spanning_molecules, 3);
    assert_eq!(a.junction_straddle_max_insert, 1000);
    assert_eq!(a.min_contig_molecules, 3);
    assert_eq!(a.max_contig_mm_rate.0, Some(0.005));
    assert_eq!(a.min_arm_kmer_run, 6);
    assert!(a.require_breakpoint);
    assert!(a.junction_boundaries);
    assert!(a.marker_metrics);
    assert!(a.marker_support);
    assert_eq!(a.min_distinct_starts, 2);
    assert_eq!(a.max_contig_dup_ratio.0, None);
    assert_eq!(a.max_kmer_copies, None);
    assert_eq!(a.min_coherent_fragments, 0);
    assert_eq!(a.min_anchor_kmers, 3);
    assert!(!a.emit_unique_anchor);
    assert!(!a.skip_version_check);
    assert!(a.require_artifact_fingerprints);
}

#[test]
fn a_switch_with_an_optional_value_means_true_bare_and_takes_true_or_false() {
    for (flag, get) in [
        (
            "--keep-duplicate-flagged",
            (|a: &FusionsArgs| a.keep_duplicate_flagged) as fn(&FusionsArgs) -> bool,
        ),
        ("--allow-duplicate-primary-records", |a| {
            a.allow_duplicate_primary_records
        }),
    ] {
        assert!(get(&parse(&[flag])), "{flag} bare");
        assert!(get(&parse(&[flag, "true"])), "{flag} true");
        assert!(!get(&parse(&[flag, "false"])), "{flag} false");
    }
    for (flag, get) in [
        (
            "--seed-novel-first",
            (|a: &FusionsArgs| a.seed_novel_first) as fn(&FusionsArgs) -> bool,
        ),
        ("--require-breakpoint", |a| a.require_breakpoint),
        ("--junction-boundaries", |a| a.junction_boundaries),
        ("--marker-metrics", |a| a.marker_metrics),
        ("--marker-support", |a| a.marker_support),
        ("--require-artifact-fingerprints", |a| {
            a.require_artifact_fingerprints
        }),
    ] {
        assert!(get(&parse(&[flag])), "{flag} bare");
        assert!(get(&parse(&[flag, "true"])), "{flag} true");
        assert!(!get(&parse(&[flag, "false"])), "{flag} false");
    }
}

#[test]
fn a_tri_state_switch_is_unset_until_given_then_true_or_false() {
    for (flag, get) in [
        (
            "--second-pass",
            (|a: &FusionsArgs| a.second_pass) as fn(&FusionsArgs) -> Option<bool>,
        ),
        ("--breakends", |a| a.breakends),
        ("--breakend-names", |a| a.breakend_names),
    ] {
        assert_eq!(get(&parse(&[])), None, "{flag} absent");
        assert_eq!(get(&parse(&[flag])), Some(true), "{flag} bare");
        assert_eq!(get(&parse(&[flag, "true"])), Some(true), "{flag} true");
        assert_eq!(get(&parse(&[flag, "false"])), Some(false), "{flag} false");
    }
}

#[test]
fn a_boolean_option_refuses_a_value_that_is_not_true_or_false() {
    for flag in [
        "--keep-duplicate-flagged",
        "--allow-duplicate-primary-records",
        "--second-pass",
        "--breakends",
        "--breakend-names",
        "--seed-novel-first",
        "--require-breakpoint",
        "--junction-boundaries",
        "--marker-metrics",
        "--marker-support",
        "--require-artifact-fingerprints",
    ] {
        let e = refused(&[flag, "maybe"]);
        assert!(e.contains("maybe") && e.contains(flag), "{flag}: {e}");
    }
}

#[test]
fn a_plain_switch_takes_no_value() {
    for flag in [
        "--vcf-pass-only",
        "--emit-unique-anchor",
        "--skip-version-check",
    ] {
        let e = refused(&[flag, "false"]);
        assert!(e.contains("unexpected argument 'false'"), "{flag}: {e}");
    }
}

#[test]
fn a_count_option_refuses_text_a_negative_and_a_fraction() {
    for flag in [
        "--min-kmer-hits",
        "--min-supporting-fragments",
        "--threads",
        "--anatomy-pad",
        "--second-pass-min-block",
        "--second-pass-max-recruit-molecules",
        "--second-pass-min-recruit-molecules",
        "--breakend-min-molecules",
        "--breakend-min-straddle-block",
        "--breakend-max-per-gene",
        "--bridge-min-arm-molecules",
        "--bridge-min-partner-molecules",
        "--bridge-min-verified-arm-molecules",
        "--breakend-name-min-molecules",
        "--molecules-min-span",
        "--min-novel-run",
        "--report-pileup-min-fragments",
        "--fusion-repool-flips",
        "--fusion-repool-mismatches",
        "--min-junction-spanning-molecules",
        "--junction-straddle-max-insert",
        "--min-contig-molecules",
        "--min-arm-kmer-run",
        "--min-distinct-starts",
        "--max-kmer-copies",
        "--min-coherent-fragments",
        "--min-anchor-kmers",
        "--kmer-size",
        "--second-pass-min-crossing-windows",
        "--breakend-name-margin",
    ] {
        for bad in ["abc", "-1", "2.5", ""] {
            let joined = format!("{flag}={bad}");
            let e = refused(&[&joined]);
            assert!(e.contains(flag), "{joined}: {e}");
        }
    }
}

#[test]
fn a_signed_option_takes_a_negative_number_but_not_text() {
    assert_eq!(parse(&["--bridge-max-span=-5"]).bridge_max_span, -5);
    assert!(refused(&["--bridge-max-span=far"]).contains("--bridge-max-span"));
}

#[test]
fn a_count_beyond_its_type_is_refused() {
    assert!(refused(&["--kmer-size", "256"]).contains("--kmer-size"));
    assert!(refused(&["--threads", "4294967296"]).contains("--threads"));
    assert_eq!(parse(&["--kmer-size", "255"]).kmer_size, 255);
    assert_eq!(parse(&["--threads", "4294967295"]).threads, u32::MAX);
}

#[test]
fn the_second_pass_crossing_windows_floor_refuses_zero() {
    let e = refused(&["--second-pass-min-crossing-windows", "0"]);
    assert!(e.contains("0 is not in 1.."), "{e}");
    assert_eq!(
        parse(&["--second-pass-min-crossing-windows", "1"]).second_pass_min_crossing_windows,
        1
    );
}

#[test]
fn the_breakend_name_margin_is_two_or_three() {
    for ok in ["2", "3"] {
        assert_eq!(
            parse(&["--breakend-name-margin", ok])
                .breakend_name_margin
                .to_string(),
            ok
        );
    }
    for bad in ["1", "4", "0"] {
        let e = refused(&["--breakend-name-margin", bad]);
        assert!(e.contains("is not in 2..=3"), "{bad}: {e}");
    }
}

#[test]
fn the_breakend_placement_names_kmer_and_still_parses_the_retired_sa() {
    assert_eq!(
        parse(&["--breakend-placement", "kmer"]).breakend_placement,
        "kmer"
    );
    assert_eq!(
        parse(&["--breakend-placement", "sa"]).breakend_placement,
        "sa"
    );
    let e = refused(&["--breakend-placement", "aligner"]);
    assert!(e.contains("invalid value 'aligner'"), "{e}");
    assert!(
        e.contains("[possible values: kmer]"),
        "the hidden value is not listed: {e}"
    );
}

#[test]
fn a_contig_ceiling_takes_off_a_number_and_nothing_else() {
    for flag in ["--max-contig-mm-rate", "--max-contig-dup-ratio"] {
        assert_eq!(
            match flag {
                "--max-contig-mm-rate" => parse(&[flag, "off"]).max_contig_mm_rate,
                _ => parse(&[flag, "off"]).max_contig_dup_ratio,
            }
            .0,
            None
        );
        for bad in ["-1", "nan", "inf", "never"] {
            let joined = format!("{flag}={bad}");
            let e = refused(&[&joined]);
            assert!(e.contains(flag), "{joined}: {e}");
        }
    }
    let zero: Ceiling = parse(&["--max-contig-mm-rate", "0"]).max_contig_mm_rate;
    assert_eq!(zero.0, Some(0.0), "0 is the strictest ceiling, not off");
}

#[test]
fn a_sample_id_must_be_one_non_empty_field() {
    for bad in ["", "   ", "a\tb", "a\nb", "a\rb"] {
        let e = refused(&["--sample-id", bad]);
        assert!(e.contains("a sample id must be non-empty"), "{bad:?}: {e}");
    }
    assert_eq!(
        parse(&["--sample-id", "a b"]).sample_id.as_deref(),
        Some("a b")
    );
}

#[test]
fn fastq_takes_one_or_two_files() {
    let one = parse(&["--fastq", "r.fq", "--sample-id", "S"]);
    assert_eq!(one.fastq, vec![p("r.fq")]);
    let e = refused(&["--fastq", "a", "b", "c", "--sample-id", "S"]);
    assert!(e.contains("unexpected argument 'c'"), "{e}");
    let e = refused(&["--fastq", "--sample-id", "S"]);
    assert!(e.contains("--fastq"), "{e}");
}

#[test]
fn fastq_requires_a_sample_id() {
    let e = refused(&["--fastq", "r.fq"]);
    assert!(e.contains("--sample-id"), "{e}");
}

#[test]
fn bam_and_fastq_are_exclusive_and_one_is_required() {
    let e = refused(&["--bam", "a.bam", "--fastq", "r.fq", "--sample-id", "S"]);
    assert!(e.contains("cannot be used with"), "{e}");
    let v = ["fusions", "--index", "i", "--output", "o"];
    let e = super::helpers::refusal(&v);
    assert!(e.contains("--bam <BAM>"), "{e}");
    assert_eq!(
        super::helpers::refusal_kind(&v),
        ErrorKind::MissingRequiredArgument
    );
}

#[test]
fn each_required_fusions_option_is_reported_when_missing() {
    let full = [("--bam", "in.bam"), ("--index", "idx"), ("--output", "out")];
    for (missing, _) in full {
        let mut v = vec!["fusions"];
        for (f, val) in full {
            if f != missing {
                v.push(f);
                v.push(val);
            }
        }
        assert_eq!(
            super::helpers::refusal_kind(&v),
            ErrorKind::MissingRequiredArgument,
            "{missing}"
        );
        let e = refusal(&v);
        assert!(e.contains(missing), "{missing}: {e}");
    }
}

#[test]
fn the_vcf_output_needs_a_reference() {
    let e = refused(&["--vcf-output", "calls.vcf"]);
    assert!(e.contains("--reference"), "{e}");
    assert_eq!(
        super::helpers::refusal_kind(&[
            "fusions",
            "--bam",
            "b",
            "--index",
            "i",
            "--output",
            "o",
            "--vcf-output",
            "v"
        ]),
        ErrorKind::MissingRequiredArgument
    );
}

#[test]
fn vcf_breakends_needs_a_vcf_output() {
    let e = refused(&["--vcf-breakends"]);
    assert!(e.contains("--vcf-output"), "{e}");
}

#[test]
fn reference_positions_need_the_reference_kmers() {
    let e = refused(&["--reference-positions", "ref.pos"]);
    assert!(e.contains("--reference-kmers"), "{e}");
}

#[test]
fn an_option_given_twice_is_refused() {
    let e = refused(&["--kmer-size", "21", "--kmer-size", "25"]);
    assert!(e.contains("cannot be used multiple times"), "{e}");
}

#[test]
fn an_unknown_option_is_refused() {
    let e = refused(&["--min-anchor", "3"]);
    assert!(e.contains("unexpected argument '--min-anchor'"), "{e}");
}

#[test]
fn a_path_option_keeps_its_value_verbatim() {
    let a = parse(&["--tsv-output", "dir with space/out file.tsv"]);
    assert_eq!(
        a.tsv_output,
        Some(PathBuf::from("dir with space/out file.tsv"))
    );
}
