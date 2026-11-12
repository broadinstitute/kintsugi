//! The command help is for running the tool: it states each rule's mechanism in its own words
//! and names no audit item. Audit identifiers (`C7-017`, `G3-1`) point into review records a
//! reader of `--help` cannot open; they stay in the docs' change notes, the release notes and the
//! commit history (docs audit, Mark: A).

#[allow(dead_code)]
mod common;

/// Every subcommand whose help is printed, `experimental sv` included.
const SUBCOMMANDS: &[&[&str]] = &[
    &[],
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
    &["experimental"],
    &["experimental", "sv"],
    &["filter-primary-contigs"],
];

/// An audit identifier: "audit 7", or an item id such as `C7-017`, `G3-1`, `A3-21`, `F1-4`.
fn audit_ids(text: &str) -> Vec<String> {
    let mut out = Vec::new();
    let words: Vec<&str> = text
        .split(|c: char| !(c.is_ascii_alphanumeric() || c == '-'))
        .collect();
    for (i, w) in words.iter().enumerate() {
        if *w == "audit" && words.get(i + 1).is_some_and(|n| n.parse::<u32>().is_ok()) {
            out.push(format!("audit {}", words[i + 1]));
        }
        // One or two capitals and one digit, a dash, digits (`C7-017`, `G3-1`, `A3-21`), or a
        // series without the digit (`ACC-5`, `GS-7`, `CRIT-1`): not `UTF-8`.
        if let Some((head, tail)) = w.split_once('-') {
            let letters = head.trim_end_matches(|c: char| c.is_ascii_digit());
            let digits = &head[letters.len()..];
            let numbered = (1..=2).contains(&letters.len())
                && letters.chars().all(|c| c.is_ascii_uppercase())
                && digits.len() == 1;
            let series = digits.is_empty() && ["ACC", "GS", "CRIT", "FIXREP"].contains(&letters);
            if (numbered || series) && !tail.is_empty() && tail.chars().all(|c| c.is_ascii_digit())
            {
                out.push((*w).to_string());
            }
        }
    }
    out
}

#[test]
fn the_audit_id_matcher_finds_both_forms() {
    assert_eq!(
        audit_ids("(audit 7 C7-017), G3-1 and ACC-5; UTF-8, k-1, 2k-4"),
        vec!["audit 7", "C7-017", "G3-1", "ACC-5"]
    );
}

#[test]
fn no_help_text_names_an_audit_item() {
    for sub in SUBCOMMANDS {
        let mut args: Vec<&str> = sub.to_vec();
        args.push("--help");
        let o = common::run_kintsugi(&args);
        assert!(o.status.success(), "kintsugi {args:?} failed");
        let help = String::from_utf8_lossy(&o.stdout);
        let ids = audit_ids(&help);
        assert!(
            ids.is_empty(),
            "`kintsugi {}` help names audit items: {ids:?}",
            args.join(" ")
        );
    }
}
