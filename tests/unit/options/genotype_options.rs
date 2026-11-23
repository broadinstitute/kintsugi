//! `GenotypeArgs` in `src/cli.rs`: every `kintsugi genotype` option parses into its field, takes
//! its documented default, and is refused with a bad value or without what it requires.

use super::helpers::{
    case, case_flags, long_options, p, refusal, refusal_kind, run_cases, try_parse, with_base, Case,
};
use crate::cli::{Command, GenotypeArgs};
use clap::error::ErrorKind;

const BASE: &[(&str, &str)] = &[
    ("--novel", "n.tsv"),
    ("--junctions", "j.tsv"),
    ("--bam", "s.bam"),
    ("--output", "o.tsv"),
];

fn argv(extra: &[&str]) -> Vec<String> {
    let mut v = with_base(&["genotype"], BASE, extra);
    // `--bam` excludes `--fastq`, and `--breakends` replaces `--novel`/`--junctions`.
    let mut drop = vec![];
    if extra.contains(&"--fastq") {
        drop.push("--bam");
    }
    if extra.contains(&"--breakends") {
        drop.push("--novel");
        drop.push("--junctions");
    }
    for flag in drop.into_iter().filter(|f| !extra.contains(f)) {
        if let Some(i) = v.iter().position(|s| s == flag) {
            v.drain(i..i + 2);
        }
    }
    v
}

fn parse(extra: &[&str]) -> GenotypeArgs {
    let v = argv(extra);
    let refs: Vec<&str> = v.iter().map(String::as_str).collect();
    match try_parse(&refs) {
        Ok(cli) => match cli.command {
            Command::Genotype(a) => a,
            other => panic!("not genotype: {other:?}"),
        },
        Err(e) => panic!("{refs:?} refused: {e}"),
    }
}

fn refused(extra: &[&str]) -> String {
    let v = argv(extra);
    let refs: Vec<&str> = v.iter().map(String::as_str).collect();
    refusal(&refs)
}

fn cases() -> Vec<Case<GenotypeArgs>> {
    vec![
        case!(
            "--novel",
            ["--novel", "a.tsv", "b.tsv", "--junctions", "x.tsv", "y.tsv"],
            |a| assert_eq!(a.novel, vec![p("a.tsv"), p("b.tsv")])
        ),
        case!(
            "--junctions",
            ["--junctions", "x.tsv", "y.tsv", "--novel", "a.tsv", "b.tsv"],
            |a| assert_eq!(a.junctions, vec![p("x.tsv"), p("y.tsv")])
        ),
        case!(
            "--breakends",
            ["--breakends", "bk1.tsv", "bk2.tsv"],
            |a| assert_eq!(a.breakends, vec![p("bk1.tsv"), p("bk2.tsv")])
        ),
        case!("--bam", ["--bam", "other.bam"], |a| assert_eq!(
            a.bam,
            Some(p("other.bam"))
        )),
        case!("--fastq", ["--fastq", "r1.fq", "r2.fq"], |a| assert_eq!(
            a.fastq,
            vec![p("r1.fq"), p("r2.fq")]
        )),
        case!(
            "--contigs",
            ["--contigs", "c1.fa", "c2.fa"],
            |a| assert_eq!(a.contigs, vec![p("c1.fa"), p("c2.fa")])
        ),
        case!("--pair", ["--pair", "GENEA::GENEB"], |a| assert_eq!(
            a.pair.as_deref(),
            Some("GENEA::GENEB")
        )),
        case!(
            "--contig",
            ["--contig", "3", "--pair", "GENEA::GENEB"],
            |a| assert_eq!(a.contig, Some(3usize))
        ),
        case!(
            "--control",
            ["--control", "c1.tsv", "--control", "c2.tsv"],
            |a| assert_eq!(a.control, vec![p("c1.tsv"), p("c2.tsv")])
        ),
        case!("--min-fragments", ["--min-fragments", "0"], |a| assert_eq!(
            a.min_fragments,
            0u32
        )),
        case!(
            "--min-kmer-block",
            ["--min-kmer-block", "9"],
            |a| assert_eq!(a.min_kmer_block, 9u32)
        ),
        case!("--kmer-size", ["--kmer-size", "31"], |a| assert_eq!(
            a.kmer_size,
            31u8
        )),
        case!("--reference", ["--reference", "ref.fa"], |a| assert_eq!(
            a.reference,
            Some(p("ref.fa"))
        )),
        case!("--arm-window", ["--arm-window", "800"], |a| assert_eq!(
            a.arm_window,
            800usize
        )),
        case!(
            "--min-arm-kmers",
            ["--min-arm-kmers", "12"],
            |a| assert_eq!(a.min_arm_kmers, 12u32)
        ),
        case!(
            "--min-recovery-cross",
            ["--min-recovery-cross", "15"],
            |a| assert_eq!(a.min_recovery_cross, 15u32)
        ),
        case!(
            "--max-recovery-mm",
            ["--max-recovery-mm", "1"],
            |a| assert_eq!(a.max_recovery_mm, 1u32)
        ),
        case!("--sample-id", ["--sample-id", "S1"], |a| assert_eq!(
            a.sample_id.as_deref(),
            Some("S1")
        )),
        case!("--output", ["--output", "res.tsv"], |a| assert_eq!(
            a.output,
            p("res.tsv")
        )),
        case!(
            "--html-report",
            ["--html-report", "r.html"],
            |a| assert_eq!(a.html_report, Some(p("r.html")))
        ),
    ]
}

#[test]
fn every_genotype_option_lands_in_its_field_with_its_type() {
    run_cases(&cases(), parse);
}

#[test]
fn every_genotype_option_has_an_accepting_case() {
    assert_eq!(case_flags(&cases()), long_options(&["genotype"]));
}

#[test]
fn a_genotype_run_given_only_its_required_options_has_every_default() {
    let a = parse(&[]);
    assert_eq!(a.novel, vec![p("n.tsv")]);
    assert_eq!(a.junctions, vec![p("j.tsv")]);
    assert_eq!(a.bam, Some(p("s.bam")));
    assert_eq!(a.output, p("o.tsv"));
    assert!(a.breakends.is_empty());
    assert!(a.fastq.is_empty());
    assert!(a.contigs.is_empty());
    assert_eq!(a.pair, None);
    assert_eq!(a.contig, None);
    assert!(a.control.is_empty());
    assert_eq!(a.min_fragments, 3);
    assert_eq!(a.min_kmer_block, 5);
    assert_eq!(a.kmer_size, 23);
    assert_eq!(a.reference, None);
    assert_eq!(a.arm_window, 500);
    assert_eq!(a.min_arm_kmers, 8);
    assert_eq!(a.min_recovery_cross, 10);
    assert_eq!(a.max_recovery_mm, 2);
    assert_eq!(a.sample_id, None);
    assert_eq!(a.html_report, None);
}

#[test]
fn novel_and_junctions_are_required_unless_breakends_supplies_the_signature() {
    for missing in ["--novel", "--junctions"] {
        let mut v = vec!["genotype", "--bam", "s.bam", "--output", "o"];
        for (f, val) in [("--novel", "n"), ("--junctions", "j")] {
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
    let only_breakends = [
        "genotype",
        "--bam",
        "s.bam",
        "--output",
        "o",
        "--breakends",
        "bk.tsv",
    ];
    assert!(try_parse(&only_breakends).is_ok());
}

#[test]
fn bam_and_fastq_are_exclusive_and_one_is_required() {
    let e = refused(&["--fastq", "r.fq", "--bam", "s.bam"]);
    assert!(e.contains("cannot be used with"), "{e}");
    let v = [
        "genotype",
        "--novel",
        "n",
        "--junctions",
        "j",
        "--output",
        "o",
    ];
    assert_eq!(refusal_kind(&v), ErrorKind::MissingRequiredArgument);
    assert!(refusal(&v).contains("--bam"));
}

#[test]
fn the_output_is_required() {
    let v = ["genotype", "--novel", "n", "--junctions", "j", "--bam", "b"];
    assert_eq!(refusal_kind(&v), ErrorKind::MissingRequiredArgument);
    assert!(refusal(&v).contains("--output"));
}

#[test]
fn fastq_takes_one_or_two_files_and_not_three() {
    assert_eq!(parse(&["--fastq", "r.fq"]).fastq, vec![p("r.fq")]);
    let e = refused(&["--fastq", "a", "b", "c"]);
    assert!(e.contains("unexpected argument 'c'"), "{e}");
}

#[test]
fn contig_needs_pair() {
    let e = refused(&["--contig", "2"]);
    assert!(e.contains("--pair"), "{e}");
}

#[test]
fn the_kmer_size_is_one_to_thirty_one() {
    for ok in ["1", "31"] {
        assert_eq!(parse(&["--kmer-size", ok]).kmer_size.to_string(), ok);
    }
    for bad in ["0", "32", "256"] {
        let e = refused(&["--kmer-size", bad]);
        assert!(e.contains("--kmer-size"), "{bad}: {e}");
    }
}

#[test]
fn a_count_option_refuses_text_a_negative_and_a_fraction() {
    for flag in [
        "--contig",
        "--min-fragments",
        "--min-kmer-block",
        "--kmer-size",
        "--arm-window",
        "--min-arm-kmers",
        "--min-recovery-cross",
        "--max-recovery-mm",
    ] {
        for bad in ["abc", "-1", "2.5"] {
            let joined = format!("{flag}={bad}");
            let extra: Vec<&str> = if flag == "--contig" {
                vec![&joined, "--pair", "A::B"]
            } else {
                vec![&joined]
            };
            let e = refused(&extra);
            assert!(e.contains(flag), "{joined}: {e}");
        }
    }
}

#[test]
fn a_sample_id_must_be_one_non_empty_field() {
    for bad in ["", "a\tb", "a\nb"] {
        let e = refused(&["--sample-id", bad]);
        assert!(e.contains("a sample id must be non-empty"), "{bad:?}: {e}");
    }
}

#[test]
fn a_list_option_collects_every_value_up_to_the_next_option() {
    let a = parse(&["--control", "c1", "--contigs", "x", "y", "z"]);
    assert_eq!(a.control, vec![p("c1")]);
    assert_eq!(a.contigs, vec![p("x"), p("y"), p("z")]);
    let e = refused(&["--contigs"]);
    assert!(e.contains("--contigs"), "{e}");
}
