//! docs/CONSTANTS.md is held to the code. Every row of its tables names a constant or a flag, where
//! it lives, and its value; this test fails when the page and the code disagree.
//!
//! Row format (every table on the page has exactly this header):
//!
//! ```text
//! | name | where | value | does | reason | status |
//! ```
//!
//! - `name`: a constant as `` `CONST_NAME` ``, or a flag as `` `--flag-name` ``. A flag of a
//!   subcommand other than `fusions` carries the subcommand before it: `` `genotype --min-fragments` ``.
//! - `where`: `cli` for a flag; for a constant, one or more `src/<path>.rs` files, comma-separated
//!   (a constant defined with the same name and value in several files lists each of them).
//! - `value`: backticked. For a constant, its initializer as the source writes it; compared after
//!   removing whitespace, `_` digit separators and a trailing numeric type suffix (`2_000` = `2000`,
//!   `3 * -S_MISMATCH` = `3*-S_MISMATCH`). For a flag, the text of its `[default: VALUE]` in
//!   `kintsugi <subcommand> --help`.
//! - `status`: exactly one of the four statuses below. A row whose status is the empirical one must
//!   carry the page's exact empirical sentence in its reason, and the values whose
//!   robustness is not yet measured must say so.
//!
//! For a constant, each listed file must hold exactly one `const NAME` (any visibility) whose
//! initializer matches. For a flag, its help block (from its definition line to the next flag) must
//! show `[default: VALUE]`, found the way `the_call_changing_defaults_are_pinned` in
//! tests/integration.rs finds it.

#[allow(dead_code)]
mod common;

use std::collections::HashMap;
use std::sync::LazyLock;

const STATUSES: [&str; 4] = [
    "Derived",
    "Policy",
    "Bound",
    "Chosen empirically during development",
];

const EMPIRICAL_SENTENCE: &str = "Chosen empirically during development; no mechanism is claimed.";
const ROBUSTNESS_SENTENCE: &str = "Robustness not yet measured.";

/// The values whose robustness (stability of the calls at nearby values) is not yet measured; each row must say so in its reason.
const ROBUSTNESS_ROWS: [&str; 5] = [
    "--second-pass-max-recruit-molecules",
    "--breakend-max-per-gene",
    "--bridge-max-span",
    "--fusion-repool-flips",
    "REPOOL_MAX_DEPTH",
];

const HEADER: &str = "| name | where | value | does | reason | status |";

static DOC: LazyLock<String> = LazyLock::new(|| {
    std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/docs/CONSTANTS.md"))
        .expect("docs/CONSTANTS.md")
});

#[derive(Debug, Clone)]
struct Row {
    line: usize,
    name: String,
    place: String,
    value: String,
    reason: String,
    status: String,
}

fn unbacktick(s: &str) -> String {
    s.trim().trim_matches('`').trim().to_string()
}

/// Every table row on the page (a line starting `| ` that is neither a header nor a separator),
/// checking every header is the page's one header.
fn rows(doc: &str) -> (Vec<Row>, Vec<String>) {
    let mut out = Vec::new();
    let mut errs = Vec::new();
    let mut in_table = false;
    for (i, line) in doc.lines().enumerate() {
        let line_no = i + 1;
        if !line.starts_with('|') {
            in_table = false;
            continue;
        }
        if !in_table {
            // The first line of a table is its header.
            in_table = true;
            if line.trim_end() != HEADER {
                errs.push(format!(
                    "line {line_no}: table header must be `{HEADER}`, is `{line}`"
                ));
            }
            continue;
        }
        if line.starts_with("|---") || line.starts_with("| ---") {
            continue;
        }
        let cells: Vec<&str> = line.trim_end().split('|').collect();
        // `| a | b | c | d | e | f |` splits into 8: empty, six cells, empty.
        if cells.len() != 8 || !cells[0].is_empty() || !cells[7].is_empty() {
            errs.push(format!(
                "line {line_no}: a row needs exactly six cells (no `|` inside a cell): {line}"
            ));
            continue;
        }
        out.push(Row {
            line: line_no,
            name: unbacktick(cells[1]),
            place: unbacktick(cells[2]),
            value: unbacktick(cells[3]),
            reason: cells[5].trim().to_string(),
            status: cells[6].trim().to_string(),
        });
    }
    (out, errs)
}

/// A Rust literal or expression with whitespace, `_` digit separators and a trailing numeric
/// type suffix removed: `2_000` and `2000i64` both read `2000`.
fn normalise(s: &str) -> String {
    let compact: Vec<char> = s.chars().filter(|c| !c.is_whitespace()).collect();
    let mut out = String::new();
    for (i, &c) in compact.iter().enumerate() {
        let digit_before = i > 0 && compact[i - 1].is_ascii_hexdigit();
        let digit_after = compact.get(i + 1).is_some_and(|n| n.is_ascii_hexdigit());
        if c == '_' && digit_before && digit_after {
            continue;
        }
        out.push(c);
    }
    for suffix in [
        "usize", "isize", "u128", "i128", "u64", "i64", "u32", "i32", "u16", "i16", "u8", "i8",
        "f64", "f32",
    ] {
        if let Some(head) = out.strip_suffix(suffix) {
            if head.ends_with(|c: char| c.is_ascii_digit() || c == '.') {
                return head.to_string();
            }
        }
    }
    out
}

/// The initializers of every `const NAME` in `source` (any visibility, any type).
fn const_initializers(source: &str, name: &str) -> Vec<String> {
    let needle = format!("const {name}");
    let mut out = Vec::new();
    let mut from = 0;
    while let Some(at) = source[from..].find(&needle) {
        let start = from + at;
        let after = start + needle.len();
        from = after;
        // A whole name: `const DIAG_SLOP` must not match `const DIAG_SLOP_WIDE`, nor
        // `const XDIAG_SLOP` (the character before `const` is checked by the find on `const `).
        let next = source[after..].chars().next();
        if !matches!(next, Some(':') | Some(' ')) {
            continue;
        }
        let before = source[..start].chars().next_back();
        if before.is_some_and(|c| c.is_ascii_alphanumeric() || c == '_') {
            continue;
        }
        let rest = &source[after..];
        let (Some(eq), Some(semi)) = (rest.find('='), rest.find(';')) else {
            continue;
        };
        if eq < semi {
            out.push(rest[eq + 1..semi].trim().to_string());
        }
    }
    out
}

fn source(path: &str) -> Option<String> {
    std::fs::read_to_string(format!("{}/{}", env!("CARGO_MANIFEST_DIR"), path)).ok()
}

/// Problems with a constant row: each listed file must define the constant exactly once, at the
/// stated value.
fn check_constant(row: &Row) -> Vec<String> {
    let mut errs = Vec::new();
    if !row
        .name
        .chars()
        .all(|c| c.is_ascii_uppercase() || c.is_ascii_digit() || c == '_')
    {
        errs.push(format!(
            "line {}: `{}` is neither a flag (`--name`) nor a constant (`CONST_NAME`)",
            row.line, row.name
        ));
        return errs;
    }
    for path in row.place.split(',').map(unbacktick) {
        if !(path.starts_with("src/") && path.ends_with(".rs")) {
            errs.push(format!(
                "line {}: `where` for constant {} must be `src/<path>.rs` (or several, \
                 comma-separated), is `{path}`",
                row.line, row.name
            ));
            continue;
        }
        let Some(text) = source(&path) else {
            errs.push(format!(
                "line {}: {path} does not exist ({})",
                row.line, row.name
            ));
            continue;
        };
        let inits = const_initializers(&text, &row.name);
        match inits.as_slice() {
            [] => errs.push(format!(
                "line {}: {path} defines no `const {}` (removed or renamed? drop or fix the row)",
                row.line, row.name
            )),
            [init] => {
                if normalise(init) != normalise(&row.value) {
                    errs.push(format!(
                        "line {}: {} in {path} is `{init}`, the page says `{}`",
                        row.line, row.name, row.value
                    ));
                }
            }
            many => errs.push(format!(
                "line {}: {path} defines `const {}` {} times; the row cannot say which",
                row.line,
                row.name,
                many.len()
            )),
        }
    }
    errs
}

/// `kintsugi <subcommand> --help`, once per subcommand.
fn help(sub: &str, cache: &mut HashMap<String, String>) -> String {
    cache
        .entry(sub.to_string())
        .or_insert_with(|| {
            let out = common::run_kintsugi(&[sub, "--help"]);
            assert!(out.status.success(), "kintsugi {sub} --help failed");
            String::from_utf8_lossy(&out.stdout).into_owned()
        })
        .clone()
}

/// A flag's help block: from its definition line (`--flag <V>` or `--flag [<V>]`, not a mention
/// in another flag's prose) to the next flag's.
fn flag_block<'a>(help: &'a str, flag: &str) -> Option<&'a str> {
    let at = help
        .find(&format!("{flag} <"))
        .or_else(|| help.find(&format!("{flag} [<")))?;
    let mut cut = help.len().min(at + 8000);
    while !help.is_char_boundary(cut) {
        cut -= 1;
    }
    let block = &help[at..cut];
    let end = block.find("\n      --").unwrap_or(block.len());
    Some(&block[..end])
}

fn check_flag(row: &Row, cache: &mut HashMap<String, String>) -> Vec<String> {
    let (sub, flag) = match row.name.split_once(' ') {
        Some((sub, flag)) => (sub.trim(), flag.trim()),
        None => ("fusions", row.name.as_str()),
    };
    if row.place != "cli" {
        return vec![format!(
            "line {}: flag {} must have `where` = `cli`, has `{}`",
            row.line, row.name, row.place
        )];
    }
    let text = help(sub, cache);
    let Some(block) = flag_block(&text, flag) else {
        return vec![format!(
            "line {}: {flag} is not in `kintsugi {sub} --help`",
            row.line
        )];
    };
    let want = format!("[default: {}]", row.value);
    if block.contains(&want) {
        Vec::new()
    } else {
        vec![format!(
            "line {}: `kintsugi {sub} --help` does not show {want} for {flag}; its block:\n{block}",
            row.line
        )]
    }
}

fn check_status(row: &Row) -> Vec<String> {
    let mut errs = Vec::new();
    if !STATUSES.contains(&row.status.as_str()) {
        errs.push(format!(
            "line {}: status of {} is `{}`, not one of {STATUSES:?}",
            row.line, row.name, row.status
        ));
    }
    if row.status == STATUSES[3] && !row.reason.contains(EMPIRICAL_SENTENCE) {
        errs.push(format!(
            "line {}: {} is empirical, so its reason must say exactly \"{EMPIRICAL_SENTENCE}\"",
            row.line, row.name
        ));
    }
    let flag = row.name.rsplit(' ').next().unwrap_or(&row.name);
    if ROBUSTNESS_ROWS.contains(&flag) && !row.reason.contains(ROBUSTNESS_SENTENCE) {
        errs.push(format!(
            "line {}: {} has unmeasured robustness; its reason must say \
             \"{ROBUSTNESS_SENTENCE}\"",
            row.line, row.name
        ));
    }
    // The repository makes no validation claim; a row must not claim a value was validated.
    let lower = row.reason.to_lowercase();
    for claim in ["set by validation", "confirmed by validation"] {
        if lower.contains(claim) {
            errs.push(format!(
                "line {}: {} claims \"{claim}\"; the repository makes no \
                 validation claim",
                row.line, row.name
            ));
        }
    }
    errs
}

fn check(row: &Row, cache: &mut HashMap<String, String>) -> Vec<String> {
    let mut errs = check_status(row);
    if row.name.contains("--") {
        errs.extend(check_flag(row, cache));
    } else {
        errs.extend(check_constant(row));
    }
    errs
}

#[test]
fn every_listed_value_is_the_codes() {
    let (rows, mut errs) = rows(&DOC);
    assert!(!rows.is_empty(), "docs/CONSTANTS.md has no table rows");
    let mut cache = HashMap::new();
    for row in &rows {
        errs.extend(check(row, &mut cache));
    }
    // Every robustness-checked value is on the page.
    for name in ROBUSTNESS_ROWS {
        if !rows.iter().any(|r| r.name.rsplit(' ').next() == Some(name)) {
            errs.push(format!("{name} (a robustness-checked value) has no row"));
        }
    }
    assert!(
        errs.is_empty(),
        "docs/CONSTANTS.md disagrees with the code ({} problems):\n{}",
        errs.len(),
        errs.join("\n")
    );
}

#[test]
fn the_page_states_the_empirical_sentence_and_the_four_statuses() {
    assert!(DOC.contains(EMPIRICAL_SENTENCE));
    for s in STATUSES {
        assert!(
            DOC.contains(&format!("**{s}**")),
            "the intro must define **{s}**"
        );
    }
}

#[test]
fn normalise_reads_literals_as_the_source_writes_them() {
    assert_eq!(normalise("25_000"), "25000");
    assert_eq!(normalise("2_000i64"), "2000");
    assert_eq!(normalise("0.90"), "0.90");
    assert_eq!(normalise("3 * -S_MISMATCH"), "3*-S_MISMATCH");
    assert_eq!(normalise("1e-3"), "1e-3");
    // An identifier's underscores are not digit separators.
    assert_eq!(normalise("MAX_ALIGNED / 4"), "MAX_ALIGNED/4");
}

/// The checker itself: a wrong value, a missing constant and an unknown status are each reported.
#[test]
fn the_checker_rejects_a_wrong_value() {
    let row = |name: &str, place: &str, value: &str, status: &str| Row {
        line: 0,
        name: name.into(),
        place: place.into(),
        value: value.into(),
        reason: EMPIRICAL_SENTENCE.into(),
        status: status.into(),
    };
    let mut cache = HashMap::new();
    let good = row("DUP_WINDOW", "src/fusion_junctions.rs", "2", STATUSES[3]);
    assert!(
        check(&good, &mut cache).is_empty(),
        "{:?}",
        check(&good, &mut cache)
    );
    let wrong = row("DUP_WINDOW", "src/fusion_junctions.rs", "3", STATUSES[3]);
    assert!(!check(&wrong, &mut cache).is_empty());
    let gone = row(
        "NO_SUCH_CONSTANT",
        "src/fusion_junctions.rs",
        "1",
        STATUSES[3],
    );
    assert!(!check(&gone, &mut cache).is_empty());
    let status = row(
        "DUP_WINDOW",
        "src/fusion_junctions.rs",
        "2",
        "Set by validation",
    );
    assert!(!check(&status, &mut cache).is_empty());
}
