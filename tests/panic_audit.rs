//! docs/PANIC_AUDIT.md is guarded: every non-test `.unwrap()` / `.expect(` / `panic!(` /
//! `unreachable!(` / `assert!(` / `assert_eq!(` / `assert_ne!(` site in `src/` must have a row
//! there, and every row must name a site that exists. Matched by FILE and by the quoted CALL (the
//! site's line as written, trimmed), not by line number, so an unrelated edit above a site does not
//! fail it, while a new site, a removed one, or a site replaced by another in the same file does
//! (docs audit A1-16, A1-17: the guard compared per-file counts, so one site swapped for another
//! passed, and it ignored `assert!`). `debug_assert!` is not a release-build panic and is not
//! counted.

use std::path::Path;

/// A site or a row: (file under `src/`, the call as written).
type Site = (String, String);

fn rs_files(dir: &Path, out: &mut Vec<std::path::PathBuf>) {
    for e in std::fs::read_dir(dir).unwrap() {
        let p = e.unwrap().path();
        if p.is_dir() {
            rs_files(&p, out);
        } else if p.extension().is_some_and(|x| x == "rs") {
            out.push(p);
        }
    }
}

/// Whether `line` holds a panicking call: `assert!` and its `_eq`/`_ne` forms count unless they
/// are `debug_` ones.
fn is_site(line: &str) -> bool {
    let assert = ["assert!(", "assert_eq!(", "assert_ne!("].iter().any(|m| {
        line.match_indices(m).any(|(at, _)| {
            !line[..at]
                .chars()
                .next_back()
                .is_some_and(|c| c.is_ascii_alphanumeric() || c == '_')
        })
    });
    line.contains(".unwrap()")
        || line.contains(".expect(")
        || line.contains("panic!(")
        || line.contains("unreachable!(")
        || assert
}

/// (file under `src/`, the site's trimmed line) for every non-test site.
fn code_sites(root: &Path) -> Vec<Site> {
    let mut files = Vec::new();
    rs_files(&root.join("src"), &mut files);
    let mut out = Vec::new();
    for f in files {
        let text = std::fs::read_to_string(&f).unwrap();
        let lines: Vec<&str> = text.lines().collect();
        // The test module: `#[cfg(test)]` directly above a `mod` item.
        let cut = (0..lines.len().saturating_sub(1))
            .find(|&i| {
                lines[i].starts_with("#[cfg(test)]") && {
                    let n = lines[i + 1].trim_start();
                    n.starts_with("mod ")
                        || n.starts_with("pub mod ")
                        || n.starts_with("pub(crate) mod ")
                }
            })
            .unwrap_or(lines.len());
        let rel = f
            .strip_prefix(root)
            .unwrap()
            .to_string_lossy()
            .replace('\\', "/");
        for l in &lines[..cut] {
            if !l.trim_start().starts_with("//") && is_site(l) {
                out.push((rel.clone(), l.trim().to_string()));
            }
        }
    }
    out
}

/// (file under `src/`, quoted call) for every row of the page's tables: a first column of
/// `src/<file>:<line>` or `` `<file>:<line>` `` (the `assert!` table), a second column quoting the
/// call in backticks (markdown's `\|` is a `|`; a quote ending `...` is a prefix of a long line).
fn doc_sites(doc: &str) -> Vec<Site> {
    let mut out = Vec::new();
    for l in doc.lines() {
        let cols: Vec<&str> = l.split(" | ").collect();
        if cols.len() < 3 {
            continue;
        }
        let site = cols[0].trim_start_matches("| ").trim_matches('`');
        let Some((file, line)) = site.rsplit_once(':') else {
            continue;
        };
        if !file.ends_with(".rs") || line.parse::<u32>().is_err() {
            continue;
        }
        let file = if file.starts_with("src/") {
            file.to_string()
        } else {
            format!("src/{file}")
        };
        let quote = cols[1..cols.len() - 1].join(" | ");
        let quote = quote.trim().trim_matches('`').replace("\\|", "|");
        out.push((file, quote));
    }
    out
}

/// Pairs each documented row with a code site of its file whose line it quotes (exactly, or as a
/// prefix when the quote ends `...`). Returns the unmatched code sites and unmatched rows.
fn unmatched(mut code: Vec<Site>, doc: Vec<Site>) -> (Vec<Site>, Vec<Site>) {
    let mut rows_left = Vec::new();
    for (file, quote) in doc {
        let hit = code.iter().position(|(f, l)| {
            *f == file
                && match quote.strip_suffix("...") {
                    Some(prefix) => l.starts_with(prefix),
                    None => *l == quote,
                }
        });
        match hit {
            Some(i) => {
                code.swap_remove(i);
            }
            None => rows_left.push((file, quote)),
        }
    }
    (code, rows_left)
}

#[test]
fn a_site_swapped_for_another_in_one_file_is_caught() {
    let code = vec![("src/a.rs".to_string(), "x.unwrap();".to_string())];
    let doc = vec![("src/a.rs".to_string(), "y.unwrap();".to_string())];
    let (c, d) = unmatched(code, doc);
    assert_eq!(
        (c.len(), d.len()),
        (1, 1),
        "a per-file count saw no change here"
    );
    let code = vec![(
        "src/a.rs".to_string(),
        "info!(output = %p.unwrap().display(), \"written\");".to_string(),
    )];
    let doc = vec![(
        "src/a.rs".to_string(),
        "info!(output = %p.unwrap()...".to_string(),
    )];
    assert_eq!(
        unmatched(code, doc),
        (vec![], vec![]),
        "a truncated quote matches"
    );
    assert!(is_site("    assert!(k > 0);") && !is_site("    debug_assert!(k > 0);"));
}

#[test]
fn every_panic_site_is_classified_in_the_panic_audit() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let doc = std::fs::read_to_string(root.join("docs/PANIC_AUDIT.md")).unwrap();
    let (code_left, rows_left) = unmatched(code_sites(root), doc_sites(&doc));
    assert!(
        code_left.is_empty() && rows_left.is_empty(),
        "docs/PANIC_AUDIT.md and the code's panic sites differ.\nsites with no row (classify \
         them there): {code_left:#?}\nrows naming no site (remove or update them): {rows_left:#?}"
    );
}
