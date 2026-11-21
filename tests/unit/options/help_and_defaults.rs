//! `--help` against the parser in `src/cli.rs`: every long option is documented, the defaults
//! the parser has are the ones each option's own help states, and the required options are the
//! ones the docs name.

use super::helpers::{long_options, subcommand};

const SUBCOMMANDS: &[&[&str]] = &[
    &["fusions"],
    &["genotype"],
    &["build-fusion-index"],
    &["build-reference-kmers"],
    &["build-reference-positions"],
    &["extract-gene"],
    &["lookup-kmer"],
    &["scan-read"],
    &["shared-kmers"],
    &["diagnose-fusion"],
    &["filter-primary-contigs"],
    &["experimental", "sv"],
];

/// Options a subcommand hides from `--help` on purpose.
const HIDDEN: &[(&str, &str)] = &[("experimental sv", "w5-compat")];

fn help_text(path: &[&str]) -> String {
    subcommand(path).render_long_help().to_string()
}

fn arg_help(path: &[&str], long: &str) -> String {
    let cmd = subcommand(path);
    let arg = cmd
        .get_arguments()
        .find(|a| a.get_long() == Some(long))
        .unwrap_or_else(|| panic!("{path:?} has no --{long}"));
    arg.get_long_help()
        .or_else(|| arg.get_help())
        .map(|s| s.to_string())
        .unwrap_or_default()
}

fn default_of(path: &[&str], long: &str) -> Option<String> {
    let cmd = subcommand(path);
    let arg = cmd
        .get_arguments()
        .find(|a| a.get_long() == Some(long))
        .unwrap_or_else(|| panic!("{path:?} has no --{long}"));
    let d: Vec<String> = arg
        .get_default_values()
        .iter()
        .map(|v| v.to_string_lossy().into_owned())
        .collect();
    match d.len() {
        0 => None,
        1 => Some(d[0].clone()),
        _ => panic!("{long} has several defaults"),
    }
}

/// Whether `help` has an entry for `--long`: a line that starts with it, or with its short form.
fn lists_option(help: &str, long: &str) -> bool {
    help.lines().any(|l| {
        let t = l.trim_start();
        let t = t
            .strip_prefix("-")
            .filter(|r| !r.starts_with('-'))
            .map_or(t, |r| r.split_once(", ").map_or(t, |(_, rest)| rest));
        t.strip_prefix(&format!("--{long}"))
            .is_some_and(|rest| rest.is_empty() || rest.starts_with([' ', '=']))
    })
}

#[test]
fn every_long_option_of_every_subcommand_has_an_entry_in_its_help() {
    for path in SUBCOMMANDS {
        let help = help_text(path);
        let name = path.join(" ");
        for long in long_options(path) {
            let hidden = HIDDEN.contains(&(name.as_str(), long.as_str()));
            assert_eq!(
                lists_option(&help, &long),
                !hidden,
                "`kintsugi {name} --help` and --{long}"
            );
        }
    }
}

#[test]
fn every_option_has_help_text_of_its_own() {
    for path in SUBCOMMANDS {
        let name = path.join(" ");
        for long in long_options(path) {
            if HIDDEN.contains(&(name.as_str(), long.as_str())) {
                continue;
            }
            assert!(
                arg_help(path, &long).trim().len() > 10,
                "{name} --{long} has no help text"
            );
        }
    }
}

#[test]
fn the_hidden_option_is_still_a_parsed_option() {
    assert!(long_options(&["experimental", "sv"]).contains(&"w5-compat".to_string()));
    let cmd = subcommand(&["experimental", "sv"]);
    let arg = cmd
        .get_arguments()
        .find(|a| a.get_long() == Some("w5-compat"))
        .unwrap();
    assert!(arg.is_hide_set());
    assert!(!lists_option(
        &help_text(&["experimental", "sv"]),
        "w5-compat"
    ));
}

#[test]
fn the_configuration_doc_index_recipe_names_options_the_parser_has() {
    let doc = include_str!("../../../docs/CONFIGURATION.md");
    let opts = long_options(&["build-fusion-index"]);
    let mut seen = 0;
    for line in doc
        .lines()
        .filter(|l| l.starts_with("| `") && l.contains("| `--"))
    {
        let cols: Vec<&str> = line.split('|').map(str::trim).collect();
        let flag = cols[2].trim_matches('`').trim_start_matches("--");
        assert!(
            opts.contains(&flag.to_string()),
            "--{flag} is not a build-fusion-index option"
        );
        seen += 1;
    }
    assert!(seen >= 8, "{seen}");
}

/// (subcommand path, option, the default as clap holds it, a sentence of the option's help that
/// states it or that the default configuration docs state).
const STATED: &[(&[&str], &str, &str, &str)] = &[
    (&["build-fusion-index"], "min-gene-kmers", "1", "Default 1"),
    (
        &["build-fusion-index"],
        "edit-distance-filter",
        "0",
        "Default 0 disables the filter",
    ),
    (
        &["build-fusion-index"],
        "gene-padding",
        "0",
        "Default 0 (no padding)",
    ),
    (
        &["build-fusion-index"],
        "check-genome-uniqueness",
        "false",
        "Disabled by default",
    ),
    (
        &["build-reference-kmers"],
        "bits-per-kmer",
        "9",
        "the default, 9",
    ),
    (
        &["build-reference-positions"],
        "sample-mod",
        "4",
        "The default, 4",
    ),
    (&["extract-gene"], "min-kmer-hits", "1", "Defaults to 1"),
    (&["extract-gene"], "min-mapq", "0", "Defaults to 0"),
    (&["shared-kmers"], "edit-distance", "0", "0 (default)"),
    (
        &["fusions"],
        "keep-duplicate-flagged",
        "false",
        "OFF by default",
    ),
    (
        &["fusions"],
        "allow-duplicate-primary-records",
        "false",
        "OFF by default",
    ),
    (&["fusions"], "vcf-pass-only", "false", "Off by default"),
    (&["fusions"], "threads", "1", "1 (the default)"),
    (&["fusions"], "min-supporting-fragments", "1", "Default 1"),
    (&["fusions"], "second-pass-min-block", "8", "Default 8"),
    (
        &["fusions"],
        "second-pass-min-crossing-windows",
        "5",
        "Default 5",
    ),
    (
        &["fusions"],
        "second-pass-min-recruit-molecules",
        "2",
        "The default of 2",
    ),
    (&["fusions"], "bridge-min-arm-molecules", "4", "Default 4"),
    (
        &["fusions"],
        "bridge-min-verified-arm-molecules",
        "0",
        "off by default (`0`)",
    ),
    (
        &["fusions"],
        "min-junction-spanning-molecules",
        "3",
        "Default 3",
    ),
    (
        &["fusions"],
        "min-contig-molecules",
        "3",
        "Default 3 independent molecules",
    ),
    (&["fusions"], "max-contig-mm-rate", "0.005", "On by default"),
    (&["fusions"], "min-arm-kmer-run", "6", "the default is 6"),
    (&["fusions"], "require-breakpoint", "true", "On by default"),
    (&["fusions"], "junction-boundaries", "true", "On by default"),
    (&["fusions"], "marker-metrics", "true", "On by default"),
    (&["fusions"], "marker-support", "true", "ON BY DEFAULT"),
    (&["fusions"], "seed-novel-first", "true", "ON BY DEFAULT"),
    (&["fusions"], "min-distinct-starts", "2", "Default 2"),
    (&["fusions"], "max-contig-dup-ratio", "off", "Default `off`"),
    (
        &["fusions"],
        "min-coherent-fragments",
        "0",
        "Default: 0 (off)",
    ),
    (
        &["fusions"],
        "emit-unique-anchor",
        "false",
        "Default: false",
    ),
    (&["fusions"], "molecules-min-span", "1", "`1` (default)"),
    (&["fusions"], "min-novel-run", "1", "`1` (default)"),
    (
        &["fusions"],
        "require-artifact-fingerprints",
        "true",
        "ON by default",
    ),
];

#[test]
fn each_default_the_help_states_is_the_parser_default() {
    for (path, long, default, sentence) in STATED {
        let help = arg_help(path, long);
        let flat = help.split_whitespace().collect::<Vec<_>>().join(" ");
        assert!(
            flat.contains(sentence),
            "--{long}: help does not say {sentence:?}: {flat}"
        );
        assert_eq!(
            default_of(path, long).as_deref(),
            Some(*default),
            "--{long}"
        );
    }
}

#[test]
fn options_without_a_default_are_the_documented_optional_inputs() {
    let none = |path: &[&str], long: &str| assert_eq!(default_of(path, long), None, "{long}");
    for long in [
        "reference",
        "reference-kmers",
        "reference-positions",
        "max-kmer-copies",
        "breakend-min-molecules",
        "second-pass",
        "breakends",
        "breakend-names",
        "sample-id",
        "bridge-min-partner-molecules",
    ] {
        none(&["fusions"], long);
    }
    for long in ["genes", "bed-output", "copy-histogram-output"] {
        none(&["build-fusion-index"], long);
    }
}

#[test]
fn the_diagnose_anchor_default_matches_the_fusions_min_anchor_kmers_default() {
    assert_eq!(
        default_of(&["diagnose-fusion"], "min-anchor"),
        default_of(&["fusions"], "min-anchor-kmers")
    );
    assert!(arg_help(&["diagnose-fusion"], "min-anchor")
        .contains("`fusions --min-anchor-kmers` default"));
}

#[test]
fn the_k_mer_size_default_is_twenty_three_in_every_command_that_has_one() {
    for path in SUBCOMMANDS {
        if long_options(path).contains(&"kmer-size".to_string()) {
            assert_eq!(
                default_of(path, "kmer-size").as_deref(),
                Some("23"),
                "{path:?}"
            );
        }
    }
}

#[test]
fn the_unconditionally_required_options_of_each_subcommand_are_the_ones_the_docs_name() {
    // `--bam` and `--novel`/`--junctions` of `fusions` and `genotype` are required unless
    // another option supplies the input; the option tests cover those rules.
    let expected: &[(&[&str], &[&str])] = &[
        (&["fusions"], &["index", "output"]),
        (&["genotype"], &["output"]),
        (
            &["build-fusion-index"],
            &["fasta", "gene-annotation", "output"],
        ),
        (&["build-reference-kmers"], &["fasta", "output"]),
        (&["build-reference-positions"], &["fasta", "output"]),
        (&["extract-gene"], &["bam", "gene", "index", "output"]),
        (&["lookup-kmer"], &["index", "kmer"]),
        (&["scan-read"], &["index", "read"]),
        (
            &["shared-kmers"],
            &["fasta", "gene-a", "gene-annotation", "gene-b"],
        ),
        (
            &["diagnose-fusion"],
            &["gene-a", "gene-b", "index", "reads"],
        ),
        (&["filter-primary-contigs"], &[]),
        (
            &["experimental", "sv"],
            &[
                "bam",
                "gene-annotation",
                "index",
                "output",
                "reference",
                "sample-id",
            ],
        ),
    ];
    for (path, want) in expected {
        let conditional: &[&str] = if path[0] == "fusions" || path[0] == "genotype" {
            &["bam", "novel", "junctions"]
        } else {
            &[]
        };
        let mut got: Vec<String> = subcommand(path)
            .get_arguments()
            .filter(|a| a.is_required_set())
            .filter_map(|a| a.get_long().map(str::to_string))
            .filter(|l| !conditional.contains(&l.as_str()))
            .collect();
        got.sort();
        assert_eq!(got, *want, "{path:?}");
    }
}
