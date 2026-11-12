//! Every String or File value the WDLs interpolate into a shell command is double-quoted
//! (audit 7 C7-089).
//!
//! *Change after v0.1.27:* the fusions WDL interpolated `sample_id` and every path unquoted, so a
//! value with a space, a glob character or a semicolon split into several arguments or ran as
//! shell; the genotype WDL already quoted them. Numbers and booleans need no quotes and are not
//! checked. Inside double quotes the shell still expands `$` and backticks, so the quoting does
//! not make such a value safe; kintsugi's own sample-name rule and Terra's paths are what keep
//! those out.

use std::collections::BTreeSet;

/// The WDL's String and File declarations (inputs, task body), optional or not, and arrays of
/// them (`Array[File]`, `Array[String]`, `+` or `?`): every one of them reaches the command line as
/// text (fix review F4-2: the genotype WDL's `Array[File]` controls were not seen).
fn string_like_names(wdl: &str) -> BTreeSet<String> {
    let ident = |rest: &str| -> Option<String> {
        if !rest.starts_with(char::is_whitespace) {
            return None;
        }
        let name: String = rest
            .trim_start()
            .chars()
            .take_while(|c| c.is_ascii_alphanumeric() || *c == '_')
            .collect();
        (!name.is_empty()).then_some(name)
    };
    let mut out = BTreeSet::new();
    for line in wdl.lines() {
        let t = line.trim_start();
        for ty in ["String", "File", "Array[String]", "Array[File]"] {
            let Some(rest) = t.strip_prefix(ty) else {
                continue;
            };
            // `File? x`, `Array[File]+ x`, `Array[File]? x`.
            let rest = rest.trim_start_matches(['?', '+']);
            if let Some(name) = ident(rest) {
                out.insert(name);
            }
        }
    }
    out
}

/// Every task's `command <<< ... >>>` block (a WDL can hold several tasks: fix review F4-2, the
/// build-index WDL's second task was never checked).
fn command_blocks(wdl: &str) -> Vec<&str> {
    let mut out = Vec::new();
    let mut i = 0;
    while let Some(p) = wdl[i..].find("command <<<") {
        let start = i + p;
        let end = start + wdl[start..].find(">>>").expect("command block end");
        out.push(&wdl[start..end]);
        i = end;
    }
    assert!(!out.is_empty(), "no command block");
    out
}

/// Each `~{...}` placeholder on a line: (byte offset of `~{`, the expression inside).
fn placeholders(line: &str) -> Vec<(usize, &str)> {
    let mut out = Vec::new();
    let mut i = 0;
    while let Some(p) = line[i..].find("~{") {
        let start = i + p;
        let mut depth = 0usize;
        let mut end = None;
        for (j, c) in line[start + 1..].char_indices() {
            match c {
                '{' => depth += 1,
                '}' => {
                    depth -= 1;
                    if depth == 0 {
                        end = Some(start + 1 + j);
                        break;
                    }
                }
                _ => {}
            }
        }
        let end = end.expect("unbalanced ~{ } in the WDL command");
        out.push((start, &line[start + 2..end]));
        i = end + 1;
    }
    out
}

/// Whether byte offset `at` of `line` sits inside a shell double-quoted string: the placeholder is
/// wrapped directly (`"~{x}"`, as inside `$(basename "~{x}")`), or an odd number of unescaped `"`
/// precede it, counting only characters outside `~{...}` placeholders.
fn inside_shell_quotes(line: &str, at: usize, spans: &[(usize, &str)]) -> bool {
    let b = line.as_bytes();
    if let Some((_, e)) = spans.iter().find(|(s, _)| *s == at) {
        let after = at + 2 + e.len() + 1;
        if at > 0 && b[at - 1] == b'"' && after < b.len() && b[after] == b'"' {
            return true;
        }
    }
    let mut quotes = 0usize;
    let mut k = 0;
    while k < at {
        if let Some((s, e)) = spans.iter().find(|(s, _)| *s == k) {
            k = s + 2 + e.len() + 1;
            continue;
        }
        if b[k] == b'"' && (k == 0 || b[k - 1] != b'\\') {
            quotes += 1;
        }
        k += 1;
    }
    quotes % 2 == 1
}

/// The identifiers an expression concatenates with `+` (`"--flag " + x`), or the bare identifier.
fn concatenated_names(expr: &str) -> Vec<String> {
    expr.split(['+', '(', ')', ' ', ','])
        .map(|t| t.trim())
        .filter(|t| !t.is_empty() && !t.starts_with('"') && !t.starts_with('\''))
        .filter(|t| t.chars().all(|c| c.is_ascii_alphanumeric() || c == '_'))
        .map(str::to_string)
        .collect()
}

/// The bare identifiers directly on either side of a `+` in `expr`.
fn plus_operands(expr: &str) -> Vec<String> {
    let ident = |t: &str| -> Option<String> {
        let t = t.trim();
        (!t.is_empty() && t.chars().all(|c| c.is_ascii_alphanumeric() || c == '_'))
            .then(|| t.to_string())
    };
    let parts: Vec<&str> = expr.split('+').collect();
    let mut out = Vec::new();
    for (i, p) in parts.iter().enumerate() {
        // The operand is the text after the previous `+` (or the start) up to this `+`: take its
        // last whitespace-separated word on the left side and its first on the right side.
        if i > 0 {
            if let Some(w) = p.split_whitespace().next().and_then(ident) {
                out.push(w);
            }
        }
        if i + 1 < parts.len() {
            if let Some(w) = p.split_whitespace().last().and_then(ident) {
                out.push(w);
            }
        }
    }
    out
}

fn check(wdl_file: &str) -> usize {
    let wdl = std::fs::read_to_string(format!("{}/wdl/{wdl_file}", env!("CARGO_MANIFEST_DIR")))
        .expect("the WDL");
    let strings = string_like_names(&wdl);
    let mut checked = 0;
    for line in command_blocks(&wdl).iter().flat_map(|c| c.lines()) {
        let code = line.split(" #").next().unwrap_or("");
        let spans = placeholders(code);
        for &(at, expr) in &spans {
            let templated = expr.contains('+');
            // A templated flag puts its `+` operands on the command line; a name elsewhere in the
            // expression (a condition such as `defined(x)`) is not interpolated.
            let names: Vec<String> = if templated {
                plus_operands(expr)
            } else {
                concatenated_names(expr)
            }
            .into_iter()
            .filter(|n| strings.contains(n))
            .collect();
            if names.is_empty() {
                continue;
            }
            checked += 1;
            if templated {
                // `"--flag \"" + x + "\""`: every String/File operand is wrapped in escaped quotes.
                for n in &names {
                    let wrapped = expr.contains(&format!("\\\"\" + {n} + \"\\\""))
                        || expr.contains(&format!("\\\"\" + basename({n})"));
                    assert!(
                        wrapped,
                        "{wdl_file}: `~{{{expr}}}` puts {n} on the command line unquoted; write \
                         \"--flag \\\"\" + {n} + \"\\\"\""
                    );
                }
            } else {
                assert!(
                    inside_shell_quotes(code, at, &spans),
                    "{wdl_file}: `~{{{expr}}}` is interpolated outside shell double quotes: {}",
                    line.trim()
                );
            }
        }
    }
    checked
}

#[test]
fn the_fusions_wdl_quotes_every_string_and_path_it_interpolates() {
    assert!(
        check("kintsugi_fusions.wdl") > 20,
        "the scrape found too few placeholders"
    );
}

#[test]
fn the_genotype_wdl_quotes_every_string_and_path_it_interpolates() {
    assert!(check("kintsugi_genotype.wdl") > 3);
}

#[test]
fn the_build_wdls_quote_every_string_and_path_they_interpolate() {
    for w in [
        "kintsugi_build_fusion_index.wdl",
        "kintsugi_build_reference_kmers.wdl",
        "kintsugi_build_reference_positions.wdl",
    ] {
        assert!(check(w) > 1, "{w}: the scrape found too few placeholders");
    }
}
