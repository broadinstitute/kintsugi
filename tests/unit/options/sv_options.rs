//! `SvArgs` in `src/cli.rs`: every `kintsugi experimental sv` option.

use super::helpers::{
    case, case_flags, long_options, p, refusal, refusal_kind, run_cases, try_parse, with_base, Case,
};
use crate::cli::{Command, ExperimentalCommand, SvArgs};
use clap::error::ErrorKind;

const BASE: &[(&str, &str)] = &[
    ("--bam", "in.bam"),
    ("--index", "idx.duckdb"),
    ("--sample-id", "S1"),
    ("--output", "events.tsv"),
    ("--reference", "ref.fa"),
    ("--gene-annotation", "genes.txt.gz"),
];

fn parse(extra: &[&str]) -> SvArgs {
    let v = with_base(&["experimental", "sv"], BASE, extra);
    let refs: Vec<&str> = v.iter().map(String::as_str).collect();
    match try_parse(&refs) {
        Ok(cli) => match cli.command {
            Command::Experimental(ExperimentalCommand::Sv(a)) => a,
            other => panic!("{other:?}"),
        },
        Err(e) => panic!("{refs:?} refused: {e}"),
    }
}

fn refused(extra: &[&str]) -> String {
    let v = with_base(&["experimental", "sv"], BASE, extra);
    let refs: Vec<&str> = v.iter().map(String::as_str).collect();
    refusal(&refs)
}

fn cases() -> Vec<Case<SvArgs>> {
    vec![
        case!("--bam", ["--bam", "x.cram"], |a| assert_eq!(
            a.bam,
            p("x.cram")
        )),
        case!("--index", ["--index", "x.duckdb"], |a| assert_eq!(
            a.index,
            p("x.duckdb")
        )),
        case!("--sample-id", ["--sample-id", "S9"], |a| assert_eq!(
            a.sample_id,
            "S9"
        )),
        case!("--output", ["--output", "o.tsv"], |a| assert_eq!(
            a.output,
            p("o.tsv")
        )),
        case!("--reference", ["--reference", "r.fa"], |a| assert_eq!(
            a.reference,
            p("r.fa")
        )),
        case!(
            "--gene-annotation",
            ["--gene-annotation", "g.txt"],
            |a| assert_eq!(a.gene_annotation, p("g.txt"))
        ),
        case!(
            "--min-footprints",
            ["--min-footprints", "9"],
            |a| assert_eq!(a.min_footprints, 9usize)
        ),
        case!(
            "--curated-genes",
            ["--curated-genes", "c.txt"],
            |a| assert_eq!(a.curated_genes, Some(p("c.txt")))
        ),
        case!(
            "--reference-kmers",
            ["--reference-kmers", "k.bin"],
            |a| assert_eq!(a.reference_kmers, Some(p("k.bin")))
        ),
        case!("--min-len", ["--min-len=-2"], |a| assert_eq!(
            a.min_len,
            -2i64
        )),
        case!("--w5-compat", ["--w5-compat"], |a| assert!(a.w5_compat)),
        case!("--stride", ["--stride", "1"], |a| assert_eq!(
            a.stride,
            1usize
        )),
        case!(
            "--jumps-output",
            ["--jumps-output", "j.tsv"],
            |a| assert_eq!(a.jumps_output, Some(p("j.tsv")))
        ),
        case!(
            "--stats-output",
            ["--stats-output", "s.tsv"],
            |a| assert_eq!(a.stats_output, Some(p("s.tsv")))
        ),
    ]
}

#[test]
fn every_experimental_sv_option_lands_in_its_field_with_its_type() {
    run_cases(&cases(), parse);
}

#[test]
fn every_experimental_sv_option_has_an_accepting_case() {
    assert_eq!(case_flags(&cases()), long_options(&["experimental", "sv"]));
}

#[test]
fn sv_defaults_are_four_footprints_length_three_and_stride_four() {
    let a = parse(&[]);
    assert_eq!(a.min_footprints, 4);
    assert_eq!(a.min_len, 3);
    assert_eq!(a.stride, 4);
    assert!(!a.w5_compat);
    assert_eq!(a.curated_genes, None);
    assert_eq!(a.reference_kmers, None);
    assert_eq!(a.jumps_output, None);
    assert_eq!(a.stats_output, None);
}

#[test]
fn sv_reports_each_missing_required_option() {
    for (missing, _) in BASE {
        let mut v = vec!["experimental", "sv"];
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
fn sv_refuses_bad_numbers() {
    for flag in ["--min-footprints", "--stride"] {
        for bad in ["abc", "-1", "2.5"] {
            let joined = format!("{flag}={bad}");
            let e = refused(&[&joined]);
            assert!(e.contains(flag), "{joined}: {e}");
        }
    }
    for bad in ["abc", "2.5"] {
        let joined = format!("--min-len={bad}");
        assert!(refused(&[&joined]).contains("--min-len"), "{joined}");
    }
}

#[test]
fn a_negative_min_len_needs_the_equals_form() {
    let e = refused(&["--min-len", "-2"]);
    assert!(e.contains("unexpected argument '-2'"), "{e}");
}

#[test]
fn the_w5_compat_switch_takes_no_value() {
    let e = refused(&["--w5-compat", "true"]);
    assert!(e.contains("unexpected argument 'true'"), "{e}");
}
