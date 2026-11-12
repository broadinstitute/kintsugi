//! A count's name states its unit, one word per unit everywhere (flags, help, docs, columns):
//! `reads` count records, `fragments` count read names (copies of one molecule each count), and
//! `molecules` count fragments with copies collapsed (docs/GLOSSARY.md, "Counting units"). The
//! flags below once named a different unit from the one they count; they were renamed after
//! v0.1.29 with no aliases (Mark: no users yet, so one name per floor).

#[allow(dead_code)]
mod common;

/// (old name, new name): every count flag renamed to its unit.
const RENAMED_FLAGS: &[(&str, &str)] = &[
    ("--min-supporting-reads", "--min-supporting-fragments"),
    ("--report-pileup-min-reads", "--report-pileup-min-fragments"),
    ("--min-contig-fragments", "--min-contig-molecules"),
    ("--breakend-min-fragments", "--breakend-min-molecules"),
    (
        "--min-junction-spanning",
        "--min-junction-spanning-molecules",
    ),
    (
        "--second-pass-min-recruits",
        "--second-pass-min-recruit-molecules",
    ),
    (
        "--second-pass-max-recruits",
        "--second-pass-max-recruit-molecules",
    ),
];

/// Every subcommand whose help is printed.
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

/// Whether `text` holds `flag` as a whole flag (not as the prefix of a longer one).
fn names_flag(text: &str, flag: &str) -> bool {
    text.match_indices(flag).any(|(i, _)| {
        let next = text[i + flag.len()..].chars().next();
        !next.is_some_and(|c| c.is_ascii_alphanumeric() || c == '-' || c == '_')
    })
}

#[test]
fn the_flag_matcher_respects_flag_boundaries() {
    assert!(names_flag(
        "use --min-junction-spanning 3",
        "--min-junction-spanning"
    ));
    assert!(!names_flag(
        "use --min-junction-spanning-molecules 3",
        "--min-junction-spanning"
    ));
    assert!(names_flag(
        "(--min-contig-fragments)",
        "--min-contig-fragments"
    ));
}

#[test]
fn count_flags_are_named_for_their_unit() {
    let o = common::run_kintsugi(&["fusions", "--help"]);
    assert!(o.status.success());
    let help = String::from_utf8_lossy(&o.stdout);
    for (old, new) in RENAMED_FLAGS {
        assert!(names_flag(&help, new), "fusions --help lacks {new}");
        assert!(!names_flag(&help, old), "fusions --help still names {old}");
    }
}

#[test]
fn no_help_text_names_a_retired_flag() {
    for sub in SUBCOMMANDS {
        let mut args: Vec<&str> = sub.to_vec();
        args.push("--help");
        let o = common::run_kintsugi(&args);
        assert!(o.status.success(), "kintsugi {args:?} failed");
        let help = String::from_utf8_lossy(&o.stdout);
        for (old, _) in RENAMED_FLAGS {
            assert!(
                !names_flag(&help, old),
                "`kintsugi {}` help names the retired {old}",
                args.join(" ")
            );
        }
    }
}

#[test]
fn a_retired_flag_name_is_refused() {
    for (old, _) in RENAMED_FLAGS {
        let o = common::run_kintsugi(&["fusions", old, "1", "--help"]);
        assert!(!o.status.success(), "fusions accepted the retired {old}");
    }
}

#[test]
fn no_doc_or_workflow_names_a_retired_flag() {
    let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR"));
    let mut files = vec![root.join("README.md")];
    for dir in ["docs", "wdl"] {
        for e in std::fs::read_dir(root.join(dir)).unwrap() {
            let p = e.unwrap().path();
            if matches!(
                p.extension().and_then(|x| x.to_str()),
                Some("md") | Some("wdl")
            ) {
                files.push(p);
            }
        }
    }
    for f in files {
        let text = std::fs::read_to_string(&f).unwrap();
        for (old, _) in RENAMED_FLAGS {
            // A change note may name the old flag once it says what it became.
            let ok = text
                .lines()
                .filter(|l| names_flag(l, old))
                .all(|l| l.contains("renamed") || l.contains("was "));
            assert!(ok, "{} names the retired {old}", f.display());
        }
    }
}

/// Output columns renamed to their unit after v0.1.29 (old name, new name).
const RENAMED_COLUMNS: &[(&str, &str)] = &[
    ("supporting_reads", "supporting_fragments"),
    ("typical_background_reads", "typical_background_fragments"),
    ("read_ratio", "fragment_ratio"),
    ("n_unassembled_pairs", "n_unassembled_fragments"),
    ("total_fusion_reads", "total_fusion_fragments"),
    ("chimeric_reads", "chimeric_fragments"),
    ("chimeric_read_fraction", "chimeric_fragment_fraction"),
    ("mol_plo", "frag_plo"),
    ("mol_phi", "frag_phi"),
    ("mol_umi", "frag_umi"),
    ("mols_both_reads", "fragments_both_reads"),
    ("junction_molecules", "junction_fragments"),
    ("left_molecules", "left_fragments"),
    ("right_molecules", "right_fragments"),
    ("span_molecules", "span_fragments"),
];

/// The column names a docs table row defines: the backticked names in its first cell.
fn table_row_columns(line: &str) -> Vec<&str> {
    let Some(cell) = line.strip_prefix("| ").and_then(|l| l.split(" | ").next()) else {
        return Vec::new();
    };
    cell.split('`').skip(1).step_by(2).collect()
}

/// OUTPUTS.md's tables are held to the writers' headers (`tests/outputs_doc.rs`), so a retired
/// name defining no row there is defined by no output either.
#[test]
fn no_output_column_keeps_a_retired_unit_name() {
    let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR"));
    let text = std::fs::read_to_string(root.join("docs/OUTPUTS.md")).unwrap();
    let defined: std::collections::HashSet<&str> =
        text.lines().flat_map(table_row_columns).collect();
    for (old, new) in RENAMED_COLUMNS {
        assert!(!defined.contains(old), "OUTPUTS.md still defines `{old}`");
        assert!(defined.contains(new), "OUTPUTS.md does not define `{new}`");
    }
}
