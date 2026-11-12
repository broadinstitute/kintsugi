//! Guards `docs/FUSION_FILTER.md` against the contig verdict drifting out from under it.
//!
//! The page draws `contig_verdict` as a flowchart and names the caller's flags, and nothing
//! else connects those to the code. Two checks: every `► "reason"` arrow target, in order,
//! equals the `return` reasons of `contig_verdict` (read out of `src/fusions/filters.rs`, so a
//! reordered or renamed reason changes what the test expects at the same moment it changes the
//! code), and every `--flag` the page names is one `kintsugi fusions --help` or
//! `build-fusion-index --help` accepts.
//!
//! It guards VOCABULARY and ORDER, not semantics: a flag can keep its name while the quantity
//! behind it moves, and no string check sees that. Until the documentation audit of 2026-10
//! this file also guarded two animated HTML walkthroughs stamped v0.1.8; they were removed from
//! the repository as stale, and the checks that read them went with them.

use std::collections::HashSet;

const FILTER_MD: &str = include_str!("../docs/FUSION_FILTER.md");
const FILTERS_RS: &str = include_str!("../src/fusions/filters.rs");

/// The contig verdicts the doc is allowed to name, in the order `contig_verdict` checks them.
///
/// Read out of the source rather than hardcoded, so this file cannot itself go stale: a reordered
/// or renamed reason changes what the test expects at the same moment it changes the code.
/// Scoped to `contig_verdict`'s body so a `return "..."` added to a neighbouring function does
/// not silently join the list.
fn verdict_reasons_in_order() -> Vec<String> {
    let start = FILTERS_RS
        .find("pub(crate) fn contig_verdict")
        .expect("contig_verdict not found in src/fusions/filters.rs — did it move or get renamed?");
    // The function ends at the first line that closes a block at column 0.
    let body = &FILTERS_RS[start..];
    let end = body
        .find("\n}\n")
        .expect("could not find the end of contig_verdict");
    let body = &body[..end];

    let mut out = Vec::new();
    let mut rest = body;
    while let Some(i) = rest.find("return \"") {
        rest = &rest[i + "return \"".len()..];
        let j = rest.find('"').expect("unterminated return string literal");
        out.push(rest[..j].to_string());
        rest = &rest[j..];
    }
    assert!(
        out.len() >= 5,
        "only found {} verdict reasons in contig_verdict — the extraction is probably broken, \
         not the doc",
        out.len()
    );
    out
}

/// Long flags the binary really accepts, taken from clap's own `--help` for one subcommand.
///
/// Shelling out rather than importing `cli::FusionsArgs`: the crate has no lib target, so a
/// test cannot construct the clap command directly. `--help` is the same source of truth a user
/// reads, which makes it the right one to hold the docs to.
fn real_flags(subcommand: &[&str]) -> HashSet<String> {
    let out = std::process::Command::new(env!("CARGO_BIN_EXE_kintsugi"))
        .args(subcommand)
        .arg("--help")
        .output()
        .expect("failed to run kintsugi --help");
    assert!(
        out.status.success(),
        "kintsugi {subcommand:?} --help failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    let help = String::from_utf8_lossy(&out.stdout);
    extract_flags(&help)
}

/// Pull `--flag` tokens out of arbitrary text.
///
/// Rejects the run-of-dashes that clap's help tables draw, which would otherwise read as a flag
/// named `-----`: a real flag has a letter right after the two dashes.
fn extract_flags(text: &str) -> HashSet<String> {
    let bytes = text.as_bytes();
    let mut out = HashSet::new();
    let mut i = 0;
    while i + 2 < bytes.len() {
        if bytes[i] == b'-' && bytes[i + 1] == b'-' && bytes[i + 2].is_ascii_lowercase() {
            let mut j = i + 2;
            while j < bytes.len()
                && (bytes[j].is_ascii_lowercase() || bytes[j].is_ascii_digit() || bytes[j] == b'-')
            {
                j += 1;
            }
            // Trim a trailing dash: `--foo-` is a flag followed by punctuation, not a flag.
            let mut end = j;
            while end > i + 2 && bytes[end - 1] == b'-' {
                end -= 1;
            }
            out.insert(text[i..end].to_string());
            i = j;
        } else {
            i += 1;
        }
    }
    out
}

/// The verdict names an ASCII chain diagram routes to, in order: the `"reason"` at the end of
/// each `► "reason"` arrow.
///
/// `FUSION_FILTER.md` draws `contig_verdict` as a flowchart, which makes it the one doc that
/// states the whole chain in one place — and therefore the one that goes most visibly wrong when
/// a stage is added. It was missing two.
fn arrow_targets(md: &str) -> Vec<String> {
    let mut out = Vec::new();
    let mut rest = md;
    while let Some(i) = rest.find('►') {
        rest = &rest[i + '►'.len_utf8()..];
        // The target is the first quoted string after the arrow, on the same line.
        let line_end = rest.find('\n').unwrap_or(rest.len());
        let line = &rest[..line_end];
        if let Some(a) = line.find('"') {
            if let Some(b) = line[a + 1..].find('"') {
                out.push(line[a + 1..a + 1 + b].to_string());
            }
        }
    }
    out
}

#[test]
fn the_filter_doc_charts_every_contig_filter_in_order() {
    let reasons = verdict_reasons_in_order();

    // Every arrow target except the trailing `otherwise ──► "PASS"`, which is `contig_verdict`'s
    // tail expression rather than one of its `return`s.
    let charted = arrow_targets(FILTER_MD);
    assert_eq!(
        charted.last().map(String::as_str),
        Some("PASS"),
        "docs/FUSION_FILTER.md's chain no longer ends at PASS — charted: {charted:?}"
    );
    let charted = &charted[..charted.len() - 1];

    assert_eq!(
        charted,
        reasons.as_slice(),
        "docs/FUSION_FILTER.md charts the contig filters as {charted:?}, but contig_verdict \
         checks them as {reasons:?}.\n\
         This doc draws the WHOLE chain as a flowchart, so a stage missing here is a stage a \
         reader will conclude does not exist."
    );
}

#[test]
fn every_flag_the_filter_doc_names_still_exists() {
    // Unlike the HTML walkthroughs this scans the whole file, not just marked-up spans: the
    // flowchart names its flags bare inside a fenced block, and those are exactly the ones worth
    // checking. Consequence: a sentence naming a REMOVED flag will fail here. Write such a
    // sentence without the leading `--` (or name the verdict instead) — the point of this doc is
    // the current chain, not a changelog.
    let mut real = real_flags(&["fusions"]);
    real.extend(real_flags(&["build-fusion-index"]));

    let named = extract_flags(FILTER_MD);
    assert!(
        !named.is_empty(),
        "found no --flag in docs/FUSION_FILTER.md — the extraction broke, not the doc"
    );
    let mut missing: Vec<&String> = named.iter().filter(|f| !real.contains(*f)).collect();
    missing.sort();
    assert!(
        missing.is_empty(),
        "docs/FUSION_FILTER.md names flags the binary no longer accepts: {missing:?}"
    );
}
