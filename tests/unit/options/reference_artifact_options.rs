//! `BuildReferenceKmersArgs` and `BuildReferencePositionsArgs` in `src/cli.rs`: every option of
//! `build-reference-kmers` and `build-reference-positions`.

use super::helpers::{
    case, case_flags, long_options, p, refusal, refusal_kind, run_cases, try_parse, with_base, Case,
};
use crate::cli::{BuildReferenceKmersArgs, BuildReferencePositionsArgs, Command};
use clap::error::ErrorKind;

const BASE: &[(&str, &str)] = &[("--fasta", "ref.fa"), ("--output", "out.bin")];

fn argv(sub: &str, extra: &[&str]) -> Vec<String> {
    with_base(&[sub], BASE, extra)
}

fn refs(v: &[String]) -> Vec<&str> {
    v.iter().map(String::as_str).collect()
}

fn kmers(extra: &[&str]) -> BuildReferenceKmersArgs {
    let v = argv("build-reference-kmers", extra);
    match try_parse(&refs(&v)) {
        Ok(cli) => match cli.command {
            Command::BuildReferenceKmers(a) => a,
            other => panic!("{other:?}"),
        },
        Err(e) => panic!("{v:?} refused: {e}"),
    }
}

fn positions(extra: &[&str]) -> BuildReferencePositionsArgs {
    let v = argv("build-reference-positions", extra);
    match try_parse(&refs(&v)) {
        Ok(cli) => match cli.command {
            Command::BuildReferencePositions(a) => a,
            other => panic!("{other:?}"),
        },
        Err(e) => panic!("{v:?} refused: {e}"),
    }
}

fn kmers_cases() -> Vec<Case<BuildReferenceKmersArgs>> {
    vec![
        case!("--fasta", ["--fasta", "g.fa"], |a| assert_eq!(
            a.fasta,
            p("g.fa")
        )),
        case!("--output", ["--output", "f.bin"], |a| assert_eq!(
            a.output,
            p("f.bin")
        )),
        case!("--kmer-size", ["--kmer-size", "25"], |a| assert_eq!(
            a.kmer_size,
            25u8
        )),
        case!(
            "--bits-per-kmer",
            ["--bits-per-kmer", "12"],
            |a| assert_eq!(a.bits_per_kmer, 12u32)
        ),
        case!("--threads", ["--threads", "3"], |a| assert_eq!(
            a.threads,
            3usize
        )),
    ]
}

fn positions_cases() -> Vec<Case<BuildReferencePositionsArgs>> {
    vec![
        case!("--fasta", ["--fasta", "g.fa"], |a| assert_eq!(
            a.fasta,
            p("g.fa")
        )),
        case!("--output", ["--output", "pos.duckdb"], |a| assert_eq!(
            a.output,
            p("pos.duckdb")
        )),
        case!("--kmer-size", ["--kmer-size", "25"], |a| assert_eq!(
            a.kmer_size,
            25u8
        )),
        case!("--sample-mod", ["--sample-mod", "1"], |a| assert_eq!(
            a.sample_mod,
            1u32
        )),
        case!("--threads", ["--threads", "3"], |a| assert_eq!(
            a.threads,
            3usize
        )),
    ]
}

#[test]
fn every_build_reference_kmers_option_lands_in_its_field_with_its_type() {
    run_cases(&kmers_cases(), kmers);
}

#[test]
fn every_build_reference_kmers_option_has_an_accepting_case() {
    assert_eq!(
        case_flags(&kmers_cases()),
        long_options(&["build-reference-kmers"])
    );
}

#[test]
fn every_build_reference_positions_option_lands_in_its_field_with_its_type() {
    run_cases(&positions_cases(), positions);
}

#[test]
fn every_build_reference_positions_option_has_an_accepting_case() {
    assert_eq!(
        case_flags(&positions_cases()),
        long_options(&["build-reference-positions"])
    );
}

#[test]
fn the_reference_filter_defaults_are_k_23_nine_bits_and_all_cpus() {
    let a = kmers(&[]);
    assert_eq!(a.kmer_size, 23);
    assert_eq!(a.bits_per_kmer, 9);
    assert_eq!(a.threads, 0);
}

#[test]
fn the_positions_defaults_are_k_23_stride_four_and_all_cpus() {
    let a = positions(&[]);
    assert_eq!(a.kmer_size, 23);
    assert_eq!(a.sample_mod, 4);
    assert_eq!(a.threads, 0);
}

#[test]
fn both_builders_report_a_missing_fasta_and_a_missing_output() {
    for sub in ["build-reference-kmers", "build-reference-positions"] {
        for (missing, _) in BASE {
            let mut v = vec![sub];
            for (f, val) in BASE {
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
}

#[test]
fn a_numeric_option_of_the_reference_builders_refuses_text_a_negative_and_a_fraction() {
    for (sub, flags) in [
        (
            "build-reference-kmers",
            vec!["--kmer-size", "--bits-per-kmer", "--threads"],
        ),
        (
            "build-reference-positions",
            vec!["--kmer-size", "--sample-mod", "--threads"],
        ),
    ] {
        for flag in flags {
            for bad in ["abc", "-1", "2.5"] {
                let joined = format!("{flag}={bad}");
                let v = argv(sub, &[&joined]);
                let e = refusal(&refs(&v));
                assert!(e.contains(flag), "{sub} {joined}: {e}");
            }
        }
    }
}

#[test]
fn the_kmer_size_of_both_builders_is_a_u8() {
    for sub in ["build-reference-kmers", "build-reference-positions"] {
        let v = argv(sub, &["--kmer-size", "256"]);
        assert!(refusal(&refs(&v)).contains("--kmer-size"), "{sub}");
    }
}

#[test]
fn sample_mod_zero_parses_and_is_refused_by_the_builder_not_the_parser() {
    // The help says "0 is refused"; the refusal comes from `reference_positions::build`
    // (tests/cli_options.rs runs it), so the parser itself accepts the number.
    assert_eq!(positions(&["--sample-mod", "0"]).sample_mod, 0);
}
