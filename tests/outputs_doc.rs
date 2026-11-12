//! docs/OUTPUTS.md is guarded: each output's documented column list must match the
//! header literal in the emit code, in order. A column added or renamed in code
//! without updating the doc — or vice versa — fails here. This is the test that
//! would have caught a help text claiming 16 columns over a 12-column writer.

use std::sync::LazyLock;

static DOC: LazyLock<String> = LazyLock::new(|| {
    std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/docs/OUTPUTS.md"))
        .expect("docs/OUTPUTS.md")
});

fn src(path: &str) -> String {
    std::fs::read_to_string(format!("{}/{}", env!("CARGO_MANIFEST_DIR"), path)).expect(path)
}

/// The `| `col` | … |` table rows under a `## heading`, in order.
fn doc_columns(heading: &str) -> Vec<String> {
    let start = DOC
        .find(heading)
        .unwrap_or_else(|| panic!("heading missing from OUTPUTS.md: {heading}"));
    let section = &DOC[start..];
    let end = section[2..]
        .find("\n## ")
        .map(|i| i + 2)
        .unwrap_or(section.len());
    section[..end]
        .lines()
        .filter(|l| l.starts_with("| `"))
        .map(|l| {
            l.trim_start_matches("| `")
                .split('`')
                .next()
                .unwrap()
                .to_string()
        })
        .collect()
}

/// A `\t`-separated header literal from a source file, located by its first column.
fn source_header(file: &str, first_col: &str) -> Vec<String> {
    let t = src(file);
    let needle = format!("\"{first_col}\\t");
    let start = t
        .find(&needle)
        .unwrap_or_else(|| panic!("no header starting with {first_col} in {file}"));
    let rest = &t[start + 1..];
    let lit = &rest[..rest.find('"').expect("string end")];
    // Normalise the literal by removing `\` line continuations, then split on \t.
    let mut s = lit.to_string();
    while let Some(i) = s.find("\\\n") {
        let mut j = i + 2;
        let bytes = s.as_bytes();
        while j < bytes.len() && (bytes[j] == b' ' || bytes[j] == b'\t') {
            j += 1;
        }
        s.replace_range(i..j, "");
    }
    s.split("\\t").map(|c| c.trim().to_string()).collect()
}

#[test]
fn calls_tsv_columns_match() {
    assert_eq!(
        doc_columns("## Calls parquet")
            .into_iter()
            .chain(doc_columns("## Calls TSV"))
            .collect::<Vec<_>>()
            .len(),
        38,
        "parquet (27) + TSV extras (11) = the calls TSV's 38 columns (audit 7 C7-015 moved two out)"
    );
    let emitted = source_header("src/fusions/emit.rs", "sample_id");
    // The TSV interleaves the shared and extra columns; assert SET equality plus count.
    let mut documented: Vec<String> = doc_columns("## Calls parquet");
    documented.extend(doc_columns("## Calls TSV"));
    let mut a = documented.clone();
    let mut b = emitted.clone();
    a.sort();
    b.sort();
    assert_eq!(a, b, "calls TSV columns differ between code and OUTPUTS.md");
}

/// The calls TSV's ORDER (audit A5-10): its file interleaves the parquet's columns with its own,
/// so the two tables cannot state it; the "Column order in the file" list under Calls TSV does,
/// and it must name every header column, in the header's order. Only the list sentence is read
/// (up to the change note that follows it), and only backticked names that are column-shaped
/// (`named_*` and file names are skipped).
#[test]
fn calls_tsv_column_order_matches_the_documented_list() {
    let start = DOC.find("## Calls TSV").expect("calls TSV section");
    let section = &DOC[start..];
    let at = section
        .find("Column order in the file:")
        .expect("calls TSV column-order list");
    let list = &section[at..];
    let end = [list.find("*Change"), list.find("\n\n")]
        .into_iter()
        .flatten()
        .min()
        .unwrap_or(list.len());
    let documented: Vec<String> = list[..end]
        .split('`')
        .skip(1)
        .step_by(2)
        .filter(|s| {
            !s.is_empty()
                && s.chars()
                    .all(|c| c.is_ascii_lowercase() || c.is_ascii_digit() || c == '_')
        })
        .map(str::to_string)
        .collect();
    assert_eq!(
        documented,
        source_header("src/fusions/emit.rs", "sample_id"),
        "the calls TSV column order in OUTPUTS.md differs from the header emit.rs writes"
    );
}

#[test]
fn named_breakends_tsv_columns_match() {
    let t = src("src/fusions/named.rs");
    let start =
        t.find("TSV_HEADER: &str = \"").expect("named TSV header") + "TSV_HEADER: &str = \"".len();
    let lit = &t[start..start + t[start..].find('"').unwrap()];
    let emitted: Vec<String> = lit.split("\\t").map(str::to_string).collect();
    // First table cell of each row; a cell may name several columns (`a` / `b`).
    let start = DOC
        .find("## Named breakends TSV")
        .expect("named TSV section");
    let section = &DOC[start..];
    let end = section[2..]
        .find("\n## ")
        .map(|i| i + 2)
        .unwrap_or(section.len());
    let documented: Vec<String> = section[..end]
        .lines()
        .filter(|l| l.starts_with("| `"))
        .flat_map(|l| {
            let cell = l.trim_start_matches("| ").split(" |").next().unwrap();
            cell.split('`')
                .enumerate()
                .filter(|(i, _)| i % 2 == 1)
                .map(|(_, c)| c.to_string())
                .collect::<Vec<_>>()
        })
        .collect();
    assert_eq!(
        documented, emitted,
        "named-breakends TSV columns differ from OUTPUTS.md"
    );
}

#[test]
fn parquet_fields_match() {
    let t = src("src/fusions/emit.rs");
    let mut fields = Vec::new();
    for cap in t.split("Field::new(\"").skip(1) {
        fields.push(cap.split('"').next().unwrap().to_string());
    }
    assert_eq!(
        doc_columns("## Calls parquet"),
        fields,
        "parquet schema differs from OUTPUTS.md"
    );
}

/// The parquet table's `type` cell is each field's Arrow type, `, nullable` appended when the
/// schema lets it hold null (audit A5-26).
#[test]
fn parquet_types_match() {
    let t = src("src/fusions/emit.rs");
    let mut fields = Vec::new();
    for cap in t.split("Field::new(\"").skip(1) {
        let name = cap.split('"').next().unwrap().to_string();
        let rest = &cap[cap.find("DataType::").expect("DataType") + "DataType::".len()..];
        let ty = rest.split(',').next().unwrap().trim().to_string();
        let nullable = rest
            .split(',')
            .nth(1)
            .expect("nullable flag")
            .trim()
            .trim_end_matches(')')
            .trim()
            == "true";
        fields.push((
            name,
            if nullable {
                format!("{ty}, nullable")
            } else {
                ty
            },
        ));
    }
    assert!(
        fields.len() >= 27,
        "only {} parquet fields found",
        fields.len()
    );
    let start = DOC.find("## Calls parquet").expect("parquet section");
    let section = &DOC[start..];
    let section = &section[..section[2..]
        .find("\n## ")
        .map(|i| i + 2)
        .unwrap_or(section.len())];
    let documented: Vec<(String, String)> = section
        .lines()
        .filter(|l| l.starts_with("| `"))
        .map(|l| {
            let mut cells = l.trim_start_matches("| ").split(" | ");
            let name = cells.next().unwrap().trim_matches('`').to_string();
            let ty = cells.next().expect("type cell").trim().to_string();
            (name, ty)
        })
        .collect();
    assert_eq!(
        documented, fields,
        "parquet types or nullability differ between emit.rs and OUTPUTS.md"
    );
}

#[test]
fn genotype_results_tsv_columns_match() {
    assert_eq!(
        doc_columns("## Genotype results TSV"),
        source_header("src/genotype/mod.rs", "sample_id"),
        "genotype results TSV columns differ from OUTPUTS.md"
    );
}

#[test]
fn junction_tsv_columns_match() {
    assert_eq!(
        doc_columns("## Junction calls TSV"),
        source_header("src/fusion_junctions.rs", "sample_id"),
        "junction TSV columns differ from OUTPUTS.md"
    );
}

#[test]
fn breakpoints_tsv_columns_match() {
    assert_eq!(
        doc_columns("## Breakpoints TSV"),
        source_header("src/fusions/scan.rs", "fusion\\tgene_a"),
        "breakpoints TSV columns differ from OUTPUTS.md"
    );
}

#[test]
fn vaf_tsv_columns_match() {
    assert_eq!(
        doc_columns("## VAF TSV"),
        source_header(
            "src/fusions/vaf.rs",
            "sample_id\\tgene_a\\tgene_b\\tsupport"
        ),
        "VAF TSV columns differ from OUTPUTS.md"
    );
}

#[test]
fn fragments_tsv_columns_match() {
    assert_eq!(
        doc_columns("## Fragments TSV"),
        source_header(
            "src/fusions/scan.rs",
            "sample_id\\tgene_a\\tgene_b\\tread_gene"
        ),
        "fragments TSV columns differ from OUTPUTS.md"
    );
}

#[test]
fn kmer_hits_tsv_columns_match() {
    assert_eq!(
        doc_columns("## K-mer hits TSV"),
        source_header("src/fusions/scan.rs", "fusion\\tsample_id"),
        "k-mer hits TSV columns differ from OUTPUTS.md"
    );
}

#[test]
fn seams_tsv_columns_match() {
    assert_eq!(
        doc_columns("## Seams TSV"),
        source_header(
            "src/fusions/emit.rs",
            "sample_id\\tgene_a\\tgene_b\\tleft_contig"
        ),
        "seams TSV columns differ from OUTPUTS.md"
    );
}

#[test]
fn novel_tsv_columns_match() {
    let t = src("src/fusions/emit.rs");
    let start = t
        .find("sample_id\\tgene_a\\tgene_b\\tcontig\\trole")
        .expect("novel TSV header literal");
    let rest = &t[start..];
    let lit = &rest[..rest.find('"').expect("end")];
    let mut s = lit.to_string();
    while let Some(i) = s.find("\\\n") {
        let mut j = i + 2;
        let bytes = s.as_bytes();
        while j < bytes.len() && (bytes[j] == b' ') {
            j += 1;
        }
        s.replace_range(i..j, "");
    }
    let cols: Vec<String> = s.split("\\t").map(|c| c.trim().to_string()).collect();
    assert_eq!(
        doc_columns("## Novel k-mers TSV"),
        cols,
        "novel TSV columns differ from OUTPUTS.md"
    );
}

#[test]
fn molecules_tsv_columns_match() {
    assert_eq!(
        doc_columns("## Molecules TSV"),
        source_header("src/fusions/measure.rs", "sample_id"),
        "molecules TSV columns differ from OUTPUTS.md"
    );
}

#[test]
fn fasta_header_tokens_match() {
    let t = src("src/fusions/emit.rs");
    let start = t
        .find(">{sample_id} {label} ")
        .expect("FASTA header literal");
    let rest = &t[start..];
    let lit = &rest[..rest.find('"').expect("end")];
    let mut tokens = Vec::new();
    for piece in lit.split_whitespace() {
        if let Some(eq) = piece.find('=') {
            tokens.push(piece[..eq].to_string());
        }
    }
    assert_eq!(
        doc_columns("## Contigs FASTA header"),
        tokens,
        "contigs FASTA header tokens differ from OUTPUTS.md"
    );
}

#[test]
fn provenance_keys_match() {
    let t = src("src/cli.rs");
    let body_start = t.find("pub fn provenance").expect("provenance fn");
    let body_end = t[body_start..]
        .find("\n    /// The BAM the run reads")
        .map(|i| body_start + i)
        .expect("end of the provenance fn");
    let body = &t[body_start..body_end];
    // Every key is written `"key".into()`, on its tuple's line or the next one; values written
    // the same way (`"none".into()`, `"off".into()`) are not keys.
    const VALUES: [&str; 2] = ["none", "off"];
    let mut keys = Vec::new();
    let pieces: Vec<&str> = body.split("\".into()").collect();
    for piece in &pieces[..pieces.len() - 1] {
        let k = piece.rsplit('"').next().unwrap().to_string();
        if !k.is_empty()
            && k.chars().all(|c| c.is_ascii_lowercase() || c == '_')
            && !VALUES.contains(&k.as_str())
            && !keys.contains(&k)
        {
            keys.push(k);
        }
    }
    assert!(
        keys.len() >= 50,
        "only {} provenance keys found",
        keys.len()
    );
    // The doc lists keys in a prose paragraph as backticked names; the paragraph also names
    // `kintsugi_dirty`'s values and the `none` an absent input reads.
    let start = DOC.find("## Provenance").expect("provenance section");
    let section = &DOC[start..];
    let keys_at = section.find("Keys:").expect("Keys: paragraph");
    let keys_para = &section[keys_at..];
    let keys_para = &keys_para[..keys_para.find("\n\n").unwrap_or(keys_para.len())];
    const DIRTY_VALUES: [&str; 3] = ["yes", "no", "unknown"];
    let documented: Vec<String> = keys_para
        .split('`')
        .skip(1)
        .step_by(2)
        .map(|s| s.to_string())
        .filter(|s| s.chars().all(|c| c.is_ascii_lowercase() || c == '_'))
        .filter(|s| !DIRTY_VALUES.contains(&s.as_str()) && !VALUES.contains(&s.as_str()))
        .collect();
    for k in &keys {
        assert!(
            documented.contains(k),
            "provenance key `{k}` is emitted but not documented in OUTPUTS.md"
        );
    }
    // And the other way: a documented key the code no longer writes is a stale promise.
    for k in &documented {
        assert!(
            keys.contains(k),
            "OUTPUTS.md documents provenance key `{k}`, which the code does not write"
        );
    }
}

/// The QC JSON is the serde serialisation of `QcJson`: `ChimeraNoiseSummary` flattened, then
/// `QcJson`'s own fields. Its documented fields are those, in order.
#[test]
fn qc_json_fields_match() {
    let t = src("src/fusion_noise.rs");
    // A struct's field names, in order (comment lines and `#[...]` attributes skipped).
    let struct_fields = |decl: &str| -> Vec<String> {
        let start = t.find(decl).unwrap_or_else(|| panic!("{decl}"));
        let body = &t[start..];
        let body = &body[body.find('{').unwrap() + 1..body.find("\n}").expect("struct end")];
        body.lines()
            .map(str::trim)
            .filter(|l| !l.starts_with("//") && !l.starts_with('#') && l.contains(':'))
            .map(|l| {
                l.trim_start_matches("pub(crate) ")
                    .split(':')
                    .next()
                    .unwrap()
                    .to_string()
            })
            .collect()
    };
    let mut fields = struct_fields("pub(crate) struct ChimeraNoiseSummary {");
    assert!(fields.len() >= 15, "only {} QC fields found", fields.len());
    let outer = struct_fields("struct QcJson<'a> {");
    assert_eq!(
        outer.first().map(String::as_str),
        Some("summary"),
        "QcJson flattens the summary first"
    );
    fields.extend(outer.into_iter().skip(1));
    assert_eq!(
        doc_columns("## QC JSON"),
        fields,
        "QC JSON fields differ between fusion_noise.rs and OUTPUTS.md"
    );
}

/// The first quoted string of every tuple row in a `const NAME: &[...] = &[ ... ];` block.
fn const_ids(file: &str, name: &str) -> Vec<String> {
    let t = src(file);
    let start = t
        .find(&format!("const {name}:"))
        .unwrap_or_else(|| panic!("{name} missing from {file}"));
    let body = &t[start..];
    let body = &body[body.find("&[").unwrap()..];
    let end = body.find("];").expect("const end");
    // rustfmt may put a long tuple's first string on its own line after `(`, so
    // collapse whitespace before looking for the `("ID"` openers.
    let flat = body[..end]
        .split_whitespace()
        .collect::<Vec<_>>()
        .join(" ")
        .replace("( \"", "(\"");
    flat.split("(\"")
        .skip(1)
        .map(|r| r.split('"').next().unwrap().to_string())
        .collect()
}

#[test]
fn vcf_header_ids_match() {
    let mut expect = const_ids("src/fusions/vcf.rs", "INFO_FIELDS");
    expect.extend(const_ids("src/fusions/vcf.rs", "FORMAT_FIELDS"));
    expect.extend(const_ids("src/fusions/vcf.rs", "FILTER_IDS"));
    assert_eq!(
        doc_columns("## VCF"),
        expect,
        "VCF INFO/FORMAT/FILTER ids differ between vcf.rs and OUTPUTS.md"
    );
}

/// `(first, second)` quoted strings of every tuple row in a `const NAME: &[...] = &[ ... ];`
/// block; a string continued with `\` at a line end resumes at the next line's first non-space.
fn const_pairs(file: &str, name: &str) -> Vec<(String, String)> {
    let t = src(file);
    let start = t
        .find(&format!("const {name}:"))
        .unwrap_or_else(|| panic!("{name} missing from {file}"));
    let body = &t[start..];
    let body = &body[body.find("&[").unwrap()..];
    let mut s = body[..body.find("];").expect("const end")].to_string();
    while let Some(i) = s.find("\\\n") {
        let mut j = i + 2;
        while matches!(s.as_bytes().get(j), Some(b' ' | b'\t')) {
            j += 1;
        }
        s.replace_range(i..j, "");
    }
    let flat = s
        .split_whitespace()
        .collect::<Vec<_>>()
        .join(" ")
        .replace("( \"", "(\"");
    flat.split("(\"")
        .skip(1)
        .map(|r| {
            let mut q = r.split('"');
            let first = q.next().unwrap().to_string();
            q.next(); // the separator between the two strings
            (first, q.next().unwrap_or_default().to_string())
        })
        .collect()
}

/// The VCF's FILTER meanings are guarded like its ids (audit 6, C6-032). `nobreakpoint` states the
/// rule the contig verdict applies, from the contig's sequence (`one_locus`: a gene's reference
/// spells the contig straight across the junction), never the alignment rule it replaced; and
/// OUTPUTS.md's FILTER table gives every id exactly the meaning `FILTER_IDS` carries (backticks
/// aside), the meaning the header's `Description` is built from, so the two cannot drift apart
/// again.
#[test]
fn vcf_filter_meanings_match_the_doc_and_nobreakpoint_is_the_sequence_rule() {
    let code = const_pairs("src/fusions/vcf.rs", "FILTER_IDS");
    let nb = &code
        .iter()
        .find(|(id, _)| id == "nobreakpoint")
        .expect("nobreakpoint in FILTER_IDS")
        .1;
    assert!(
        nb.contains("reference spells the contig")
            && !nb.contains("align")
            && !nb.contains("split"),
        "nobreakpoint is the sequence rule, not an alignment rule: {nb}"
    );
    let start = DOC.find("## VCF").expect("VCF section");
    let section = &DOC[start..];
    let section = &section[..section[2..]
        .find("\n## ")
        .map(|i| i + 2)
        .unwrap_or(section.len())];
    let table = &section[section.find("| id | meaning |").expect("FILTER table")..];
    let doc: Vec<(String, String)> = table
        .lines()
        .skip(2)
        .take_while(|l| l.starts_with("| `"))
        .map(|l| {
            let (id, meaning) = l
                .trim_start_matches("| ")
                .split_once(" | ")
                .expect("two cells");
            (
                id.trim_matches('`').to_string(),
                meaning.trim_end_matches(" |").replace('`', ""),
            )
        })
        .collect();
    assert_eq!(
        doc, code,
        "VCF FILTER meanings differ between OUTPUTS.md and vcf.rs FILTER_IDS"
    );
}

/// The breakends TSV header in `breakends.rs` against its OUTPUTS.md table, in order. A table
/// cell may name several columns (`a` / `b`).
#[test]
fn breakends_tsv_columns_match() {
    let emitted = source_header("src/fusions/breakends.rs", "row_type");
    let start = DOC.find("## Breakends TSV").expect("breakends TSV section");
    let section = &DOC[start..];
    let end = section[2..]
        .find("\n## ")
        .map(|i| i + 2)
        .unwrap_or(section.len());
    let documented: Vec<String> = section[..end]
        .lines()
        .filter(|l| l.starts_with("| `"))
        .flat_map(|l| {
            let cell = l.trim_start_matches("| ").split(" |").next().unwrap();
            cell.split('`')
                .enumerate()
                .filter(|(i, _)| i % 2 == 1)
                .map(|(_, c)| c.to_string())
                .collect::<Vec<_>>()
        })
        .collect();
    assert_eq!(
        documented, emitted,
        "breakends TSV columns differ from OUTPUTS.md"
    );
}

/// The column names of a table whose first cell may name several columns (`a`, `b` or `a` / `b`),
/// under a `## heading`, in order.
fn doc_cell_columns(heading: &str) -> Vec<String> {
    let start = DOC
        .find(heading)
        .unwrap_or_else(|| panic!("heading missing from OUTPUTS.md: {heading}"));
    let section = &DOC[start..];
    let end = section[2..]
        .find("\n## ")
        .map(|i| i + 2)
        .unwrap_or(section.len());
    section[..end]
        .lines()
        .filter(|l| l.starts_with("| `"))
        .flat_map(|l| {
            let cell = l.trim_start_matches("| ").split(" |").next().unwrap();
            cell.split('`')
                .enumerate()
                .filter(|(i, _)| i % 2 == 1)
                .map(|(_, c)| c.to_string())
                .collect::<Vec<_>>()
        })
        .collect()
}

/// The emit-only Background TSV (audit 7 C7-015) against its OUTPUTS.md table, in order.
#[test]
fn background_tsv_columns_match() {
    assert_eq!(
        doc_cell_columns("## Background TSV"),
        source_header(
            "src/fusions/emit.rs",
            "sample_id\\tgene_a\\tgene_b\\tfilter\\tsupporting_fragments"
        ),
        "Background TSV columns differ from OUTPUTS.md"
    );
}

/// The experimental SV events TSV (`EVENT_HEADER`) against its OUTPUTS.md table, in order.
#[test]
fn sv_events_tsv_columns_match() {
    assert_eq!(
        doc_cell_columns("## Experimental SV events TSV"),
        source_header("src/sv/mod.rs", "sample_id\\tgene"),
        "experimental SV events TSV columns differ from OUTPUTS.md"
    );
}

/// The table row of column `col` under a `## heading` (the whole `| `col` | … |` line).
fn doc_row(heading: &str, col: &str) -> String {
    let start = DOC
        .find(heading)
        .unwrap_or_else(|| panic!("heading missing from OUTPUTS.md: {heading}"));
    let section = &DOC[start..];
    let end = section[2..]
        .find("\n## ")
        .map(|i| i + 2)
        .unwrap_or(section.len());
    let lead = format!("| `{col}` |");
    section[..end]
        .lines()
        .find(|l| l.starts_with(&lead))
        .unwrap_or_else(|| panic!("no `{col}` row under {heading}"))
        .to_string()
}

/// The string literals standing alone on a line (a returned value), in source order, from
/// `start` up to the first line that is `end` exactly.
fn literal_lines(file: &str, start: &str, end: &str) -> Vec<String> {
    let t = src(file);
    let at = t
        .find(start)
        .unwrap_or_else(|| panic!("{start} missing from {file}"));
    t[at..]
        .lines()
        .skip(1)
        .take_while(|l| *l != end)
        .map(|l| l.trim().trim_end_matches(','))
        .filter(|l| l.len() > 2 && l.starts_with('"') && l.ends_with('"'))
        .map(|l| l.trim_matches('"').to_string())
        .collect()
}

/// Which of `names` a table row names in backticks, in the order each first appears.
fn first_mentions(row: &str, names: &[String]) -> Vec<String> {
    let mut out: Vec<String> = Vec::new();
    for tok in row.split('`').skip(1).step_by(2) {
        if names.iter().any(|n| n == tok) && !out.iter().any(|o| o == tok) {
            out.push(tok.to_string());
        }
    }
    out
}

/// The breakends TSV's `verdict` row states the order `Breakend::verdict` tests in (audit A6-8):
/// a test moved in the code, or a verdict added, fails here until the row says so. `lowfrag` is
/// never written (sub-floor clusters have no row) and `PASS` is what remains.
#[test]
fn breakend_verdict_order_matches_the_code() {
    let code = literal_lines(
        "src/fusions/breakends.rs",
        "pub(crate) fn verdict(&self, min_fragments: usize, capped: bool)",
        "    }",
    );
    assert_eq!(
        code.first().map(String::as_str),
        Some("lowfrag"),
        "the floor is the first test: {code:?}"
    );
    assert_eq!(code.last().map(String::as_str), Some("PASS"), "{code:?}");
    let tested: Vec<String> = code[1..code.len() - 1].to_vec();
    assert!(
        tested.len() >= 5,
        "only {tested:?} found in Breakend::verdict"
    );
    let row = doc_row("## Breakends TSV", "verdict");
    assert_eq!(
        first_mentions(&row, &tested),
        tested,
        "the breakends TSV `verdict` row lists the tests in another order than Breakend::verdict"
    );
}

/// The experimental SV events TSV's `call` row states the order the module tests in (audit
/// A6-5, A6-18): `events::call` (floor, length, repeat context), then the background floor
/// (`background::apply`: no AF, then below the floor).
#[test]
fn sv_call_order_matches_the_code() {
    let mut code: Vec<String> = literal_lines("src/sv/events.rs", "e.call = if", "        };")
        .into_iter()
        .filter(|c| c != "ITD" && c != "PASS")
        .collect();
    let bg = src("src/sv/background.rs");
    let apply = &bg[bg.find("pub(crate) fn apply(").expect("background::apply")..];
    for v in ["af_na", "below_background"] {
        assert!(
            apply.contains(&format!("\"{v}\"")),
            "background::apply sets {v}"
        );
    }
    assert!(
        apply.find("\"af_na\"") < apply.find("\"below_background\""),
        "background::apply tests the missing AF first"
    );
    code.extend(["af_na".to_string(), "below_background".to_string()]);
    assert_eq!(code.len(), 5, "SV call values found: {code:?}");
    let row = doc_row("## Experimental SV events TSV", "call");
    assert_eq!(
        first_mentions(&row, &code),
        code,
        "the SV events TSV `call` row lists the tests in another order than the code"
    );
}

/// The backticked ids in the first cell of each row of the markdown table that opens with
/// `header`, in docs/VCF_OUTPUT.md. A cell may name several ids (`` `KS_VAF`, `KS_VAF_CI` ``).
fn vcf_doc_table_ids(header: &str) -> std::collections::BTreeSet<String> {
    let doc = src("docs/VCF_OUTPUT.md");
    let table = &doc[doc
        .find(header)
        .unwrap_or_else(|| panic!("VCF_OUTPUT.md: no table {header:?}"))..];
    table
        .lines()
        .skip(2)
        .take_while(|l| l.starts_with("| "))
        .flat_map(|l| {
            let cell = l.trim_start_matches("| ").split(" | ").next().unwrap_or("");
            cell.split('`')
                .skip(1)
                .step_by(2)
                .map(str::to_string)
                .collect::<Vec<_>>()
        })
        .collect()
}

/// docs/VCF_OUTPUT.md, the VCF's own specification, names exactly the INFO, FORMAT and FILTER ids
/// the writer can declare (docs audit A4-5: OUTPUTS.md's VCF section was guarded, this file by
/// nothing). Its INFO table leaves the named-breakend keys (`KS_NAME_*`) to OUTPUTS.md, and its
/// FILTER table adds `PASS`, which is no `##FILTER` id.
#[test]
fn vcf_output_md_names_every_header_id() {
    let set = |v: Vec<String>| v.into_iter().collect::<std::collections::BTreeSet<_>>();
    let info: std::collections::BTreeSet<String> =
        set(const_ids("src/fusions/vcf.rs", "INFO_FIELDS"))
            .into_iter()
            .filter(|id| !id.starts_with("KS_NAME_"))
            .collect();
    assert_eq!(
        vcf_doc_table_ids("| key | type | on | meaning |"),
        info,
        "VCF_OUTPUT.md's INFO table differs from vcf.rs INFO_FIELDS (KS_NAME_* aside)"
    );
    assert_eq!(
        vcf_doc_table_ids("| key | Number | meaning |"),
        set(const_ids("src/fusions/vcf.rs", "FORMAT_FIELDS")),
        "VCF_OUTPUT.md's FORMAT table differs from vcf.rs FORMAT_FIELDS"
    );
    let mut filters = vcf_doc_table_ids("| `FILTER` | from | meaning |");
    assert!(filters.remove("PASS"), "the FILTER table lists PASS");
    assert_eq!(
        filters,
        set(const_ids("src/fusions/vcf.rs", "FILTER_IDS")),
        "VCF_OUTPUT.md's FILTER table differs from vcf.rs FILTER_IDS"
    );
}
