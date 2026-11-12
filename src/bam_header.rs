//! Headers of the BAMs Kintsugi writes.
//!
//! Every BAM a run hands back to the user carries one SAM `@PG` record for that run, so a BAM
//! moved on its own can still be traced to the Kintsugi build and the command that wrote it:
//!
//! - `ID:kintsugi`, made unique against the template's own `@PG` IDs the way samtools does
//!   (`kintsugi.1`, `kintsugi.2`, ...), so a BAM that went through Kintsugi before (a re-run over
//!   an evidence BAM) keeps the earlier run's record and gains its own;
//! - `PN:kintsugi`;
//! - `PP:` the end of the template's `@PG` chain, when it has one;
//! - `VN:` the line `kintsugi --version` prints (`cli::VERSION_LINE`, the one source of truth);
//! - `CL:` the command line, as `command_line` renders it.
//!
//! ONE RUN, ONE `@PG`: a BAM a run rewrites (the evidence BAM's second-pass and breakend merges)
//! is built from the header this module already stamped, and copies it unchanged.

use rust_htslib::bam;

/// `PN:` of the record, and the `ID:` it starts from.
pub(crate) const PROGRAM: &str = "kintsugi";

/// `Header::from_template` that is safe on a template with no header text.
///
/// rust-htslib keeps the template text as one header record and joins records with `\n`,
/// so an empty template followed by `push_comment` gives a header whose first line is
/// blank. htslib refuses to parse it, and rust-htslib's `Writer` dereferences the NULL
/// header it gets back: a segfault, not an error. A header-less unaligned BAM is legal
/// input (the `--fastq` import used to be one), so an empty template starts from the
/// unaligned `@HD` line instead. Nothing is lost: a template with no text has no targets.
pub(crate) fn from_template(template: &bam::HeaderView) -> bam::Header {
    if template.as_bytes().iter().all(u8::is_ascii_whitespace) {
        unaligned()
    } else {
        bam::Header::from_template(template)
    }
}

/// [`from_template`] for a BAM written in coordinate order whatever the template's order (the
/// evidence BAM): its `@HD` says `SO:coordinate`. A template that already says so is copied
/// unchanged; otherwise the `@HD` line's `SO` (and `GO`/`SS`, which a re-sort invalidates) is
/// replaced, or an `@HD VN:1.6 SO:coordinate` line is put first when the template has none.
pub(crate) fn from_template_coordinate_sorted(template: &bam::HeaderView) -> bam::Header {
    let text = String::from_utf8_lossy(template.as_bytes()).into_owned();
    let lines: Vec<&str> = text.lines().filter(|l| !l.trim().is_empty()).collect();
    let hd = lines
        .iter()
        .position(|l| l.split('\t').next() == Some("@HD"));
    if hd.is_some_and(|i| lines[i].split('\t').any(|f| f == "SO:coordinate")) {
        return from_template(template);
    }
    let mut out: Vec<String> = Vec::with_capacity(lines.len() + 1);
    if hd.is_none() {
        out.push("@HD\tVN:1.6\tSO:coordinate".into());
    }
    for (i, l) in lines.iter().enumerate() {
        if Some(i) == hd {
            let mut fields: Vec<&str> = l
                .split('\t')
                .filter(|f| !(f.starts_with("SO:") || f.starts_with("GO:") || f.starts_with("SS:")))
                .collect();
            fields.push("SO:coordinate");
            out.push(fields.join("\t"));
        } else {
            out.push(l.to_string());
        }
    }
    let text = out.join("\n") + "\n";
    bam::Header::from_template(&bam::HeaderView::from_bytes(text.as_bytes()))
}

/// The header of an unaligned BAM: `@HD VN:1.6 SO:unsorted` and nothing else.
pub(crate) fn unaligned() -> bam::Header {
    let mut hd = bam::header::HeaderRecord::new(b"HD");
    hd.push_tag(b"VN", "1.6").push_tag(b"SO", "unsorted");
    let mut header = bam::Header::new();
    header.push_record(&hd);
    header
}

/// Append this run's `@PG` record to `header` (a header built from the source's template).
pub(crate) fn push_run_pg(header: &mut bam::Header) {
    let pg = pg_record(&header.to_bytes(), &command_line());
    header.push_record(&pg);
}

/// This process's command line as `CL:` records it (`format_command_line` over argv).
pub(crate) fn command_line() -> String {
    format_command_line(std::env::args_os().map(|a| a.to_string_lossy().into_owned()))
}

/// The arguments joined with single spaces. An argument holding whitespace is single-quoted
/// (POSIX sh: an embedded `'` becomes `'\''`), so a path with a space reads back as one argument;
/// every other argument is written as it is. A header field cannot hold a tab or a line break, so
/// tab, newline and carriage return are written `\t`, `\n` and `\r`, and any other control
/// character `\xHH`. (A backslash is left alone: an argument that already spells `\t` reads the
/// same as one holding a tab. Neither turns up in a real command line, and escaping every
/// backslash would garble the ordinary ones.)
pub(crate) fn format_command_line<I, S>(args: I) -> String
where
    I: IntoIterator<Item = S>,
    S: AsRef<str>,
{
    args.into_iter()
        .map(|a| {
            let a = a.as_ref();
            let mut out = String::with_capacity(a.len() + 2);
            for c in a.chars() {
                match c {
                    '\t' => out.push_str(r"\t"),
                    '\n' => out.push_str(r"\n"),
                    '\r' => out.push_str(r"\r"),
                    c if c.is_control() => out.push_str(&format!(r"\x{:02x}", c as u32)),
                    c => out.push(c),
                }
            }
            if a.chars().any(char::is_whitespace) {
                format!("'{}'", out.replace('\'', r"'\''"))
            } else {
                out
            }
        })
        .collect::<Vec<_>>()
        .join(" ")
}

/// The `@PG` record for this run, given the text of the header it joins and the command line.
///
/// `ID` is `kintsugi`, or the first of `kintsugi.1`, `kintsugi.2`, ... the header does not
/// already use (samtools' rule). `PP` is the end of the header's `@PG` chain: the record no other
/// `@PG` names as its `PP` (the SAM spec's `@PG` chaining). A header with SEVERAL chains (several
/// such records, e.g. BAMs merged from different pipelines) has no one predecessor; ours chains
/// to the chain end that comes LAST in header order, the record most recently appended. A header
/// whose `PP`s form a cycle has no chain end at all; ours then chains to its last `@PG` line.
pub(crate) fn pg_record(header_text: &[u8], cl: &str) -> bam::header::HeaderRecord<'static> {
    let text = String::from_utf8_lossy(header_text);
    // (ID, PP) of every @PG line, in header order.
    let pgs: Vec<(&str, Option<&str>)> = text
        .lines()
        .filter_map(|l| l.strip_prefix("@PG\t"))
        .filter_map(|l| {
            let field = |t: &str| l.split('\t').find_map(|f| f.strip_prefix(t));
            Some((field("ID:")?, field("PP:")))
        })
        .collect();
    let taken = |id: &str| pgs.iter().any(|&(i, _)| i == id);
    let mut id = PROGRAM.to_string();
    let mut n = 0u64;
    while taken(&id) {
        n += 1;
        id = format!("{PROGRAM}.{n}");
    }
    let named_as_pp = |id: &str| pgs.iter().any(|&(_, pp)| pp == Some(id));
    let pp = pgs
        .iter()
        .rev()
        .find(|&&(i, _)| !named_as_pp(i))
        .or(pgs.last())
        .map(|&(i, _)| i.to_string());

    let mut rec = bam::header::HeaderRecord::new(b"PG");
    rec.push_tag(b"ID", id).push_tag(b"PN", PROGRAM);
    if let Some(pp) = pp {
        rec.push_tag(b"PP", pp);
    }
    rec.push_tag(b"VN", crate::cli::VERSION_LINE)
        .push_tag(b"CL", cl);
    rec
}

#[cfg(test)]
mod tests {
    use super::*;
    use rust_htslib::bam::Read as _;

    fn sorted_text(template: &str) -> String {
        let h = from_template_coordinate_sorted(&bam::HeaderView::from_bytes(template.as_bytes()));
        String::from_utf8(h.to_bytes()).unwrap()
    }

    #[test]
    fn the_evidence_header_says_coordinate_whatever_the_template_says() {
        let sq = "@SQ\tSN:chr1\tLN:1000\n@RG\tID:a\tSM:S1\n";
        // Already coordinate: copied unchanged.
        let t = format!("@HD\tVN:1.4\tSO:coordinate\n{sq}");
        assert_eq!(sorted_text(&t).trim_end(), t.trim_end());
        // Another order: SO replaced, GO/SS dropped, every other field and line kept.
        let t = format!("@HD\tVN:1.6\tSO:queryname\tGO:query\tSS:queryname:natural\n{sq}");
        assert_eq!(
            sorted_text(&t).trim_end(),
            format!("@HD\tVN:1.6\tSO:coordinate\n{sq}").trim_end()
        );
        // No @HD: one is put first.
        assert_eq!(
            sorted_text(sq).trim_end(),
            format!("@HD\tVN:1.6\tSO:coordinate\n{sq}").trim_end()
        );
    }

    /// The tags of every `@PG` line in `text`, in order, each as (tag, value) pairs.
    fn pg_lines(text: &str) -> Vec<Vec<(String, String)>> {
        text.lines()
            .filter(|l| l.starts_with("@PG\t"))
            .map(|l| {
                l.split('\t')
                    .skip(1)
                    .map(|f| {
                        let (t, v) = f.split_at(2);
                        (t.to_string(), v[1..].to_string())
                    })
                    .collect()
            })
            .collect()
    }

    fn tag<'a>(pg: &'a [(String, String)], t: &str) -> Option<&'a str> {
        pg.iter().find(|(k, _)| k == t).map(|(_, v)| v.as_str())
    }

    /// The header text of `source` with this run's `@PG` pushed, as a written BAM reads it back.
    fn written(source: &str, cl: &str) -> String {
        let mut header = from_template(&bam::HeaderView::from_bytes(source.as_bytes()));
        let pg = pg_record(&header.to_bytes(), cl);
        header.push_record(&pg);
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("pg.bam");
        drop(bam::Writer::from_path(&path, &header, bam::Format::Bam).unwrap());
        let reader = bam::Reader::from_path(&path).unwrap();
        String::from_utf8(reader.header().as_bytes().to_vec()).unwrap()
    }

    const SQ: &str = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n";

    /// A source with no `@PG`: exactly one record, ID/PN/VN/CL, and no `PP`.
    #[test]
    fn a_source_without_pg_gets_one_record_and_no_pp() {
        let text = written(SQ, "kintsugi fusions --bam in.bam");
        let pgs = pg_lines(&text);
        assert_eq!(pgs.len(), 1, "{text}");
        let pg = &pgs[0];
        assert_eq!(tag(pg, "ID"), Some("kintsugi"));
        assert_eq!(tag(pg, "PN"), Some("kintsugi"));
        assert_eq!(tag(pg, "VN"), Some(crate::cli::VERSION_LINE));
        assert_eq!(tag(pg, "CL"), Some("kintsugi fusions --bam in.bam"));
        assert_eq!(tag(pg, "PP"), None, "{text}");
        assert!(text.starts_with(SQ), "the source lines come first: {text}");
    }

    /// Two aligner records chained by `PP`: ours chains to the last one, in either line order.
    #[test]
    fn the_record_chains_to_the_end_of_the_source_chain() {
        let chain = "@PG\tID:dragen\tPN:dragen\tVN:1\n@PG\tID:dragen.1\tPN:dragen\tPP:dragen\n";
        let pgs = pg_lines(&written(&format!("{SQ}{chain}"), "x"));
        assert_eq!(pgs.len(), 3);
        assert_eq!(tag(&pgs[2], "ID"), Some("kintsugi"));
        assert_eq!(tag(&pgs[2], "PP"), Some("dragen.1"));
        // The chain's end is the record no other names as its PP, not the last line.
        let reversed = "@PG\tID:dragen.1\tPN:dragen\tPP:dragen\n@PG\tID:dragen\tPN:dragen\n";
        let pgs = pg_lines(&written(&format!("{SQ}{reversed}"), "x"));
        assert_eq!(tag(&pgs[2], "PP"), Some("dragen.1"));
    }

    /// Several chains: the end that comes last in header order.
    #[test]
    fn several_chains_pick_the_last_chain_end_in_header_order() {
        let chains =
            "@PG\tID:a\tPN:a\n@PG\tID:b\tPN:b\n@PG\tID:a2\tPN:a\tPP:a\n@PG\tID:b0\tPN:b\tPP:b\n";
        let pgs = pg_lines(&written(&format!("{SQ}{chains}"), "x"));
        assert_eq!(tag(&pgs[4], "PP"), Some("b0"));
        let chains =
            "@PG\tID:a\tPN:a\n@PG\tID:b\tPN:b\n@PG\tID:b0\tPN:b\tPP:b\n@PG\tID:a2\tPN:a\tPP:a\n";
        let pgs = pg_lines(&written(&format!("{SQ}{chains}"), "x"));
        assert_eq!(tag(&pgs[4], "PP"), Some("a2"));
    }

    /// A source that already went through Kintsugi: ours gets the next free ID and chains to it.
    #[test]
    fn an_existing_kintsugi_id_is_made_unique() {
        let once = "@PG\tID:kintsugi\tPN:kintsugi\tVN:0\tCL:kintsugi fusions\n";
        let pgs = pg_lines(&written(&format!("{SQ}{once}"), "x"));
        assert_eq!(pgs.len(), 2);
        assert_eq!(tag(&pgs[1], "ID"), Some("kintsugi.1"));
        assert_eq!(tag(&pgs[1], "PP"), Some("kintsugi"));
        let twice = format!("{once}@PG\tID:kintsugi.1\tPN:kintsugi\tPP:kintsugi\n");
        let pgs = pg_lines(&written(&format!("{SQ}{twice}"), "x"));
        assert_eq!(tag(&pgs[2], "ID"), Some("kintsugi.2"));
        assert_eq!(tag(&pgs[2], "PP"), Some("kintsugi.1"));
    }

    /// Only arguments holding whitespace are quoted; a quote inside one is escaped POSIX-style.
    #[test]
    fn the_command_line_quotes_only_arguments_with_whitespace() {
        assert_eq!(
            format_command_line(["kintsugi", "fusions", "--bam", "/data/a b/in.bam", "--x=1"]),
            "kintsugi fusions --bam '/data/a b/in.bam' --x=1"
        );
        assert_eq!(
            format_command_line(["a", "it's", "it's x"]),
            r"a it's 'it'\''s x'"
        );
        assert_eq!(format_command_line(["a", ""]), "a ");
    }

    /// A tab, newline or other control character never reaches the header field.
    #[test]
    fn the_command_line_escapes_tabs_and_line_breaks() {
        assert_eq!(
            format_command_line(["k", "a\tb", "c\nd", "e\rf", "g\u{1}h"]),
            r"k 'a\tb' 'c\nd' 'e\rf' g\x01h"
        );
    }

    /// `CL` round-trips through a written BAM: a path with a space comes back whole, and an
    /// argument with a tab or newline leaves the `@PG` line one line of tab-separated tags.
    #[test]
    fn the_command_line_round_trips_through_a_written_header() {
        let cl = format_command_line([
            "kintsugi",
            "fusions",
            "--bam",
            "/data/a b/in.bam",
            "x\ty\nz",
        ]);
        let text = written(SQ, &cl);
        let pgs = pg_lines(&text);
        assert_eq!(pgs.len(), 1, "{text}");
        assert_eq!(
            tag(&pgs[0], "CL"),
            Some(r"kintsugi fusions --bam '/data/a b/in.bam' 'x\ty\nz'")
        );
        let line = text.lines().find(|l| l.starts_with("@PG")).unwrap();
        assert_eq!(line.split('\t').count(), 5, "@PG ID PN VN CL: {line}");
        assert_eq!(text.lines().count(), 3, "{text}");
    }

    /// A header-less template (a header-less uBAM) must still give the evidence BAM a header
    /// htslib accepts once its `@CO` line is pushed; `Header::from_template` alone gives one
    /// starting with a blank line, and the writer dereferences htslib's NULL header.
    #[test]
    fn an_empty_template_still_gives_a_writable_header() {
        let empty = bam::HeaderView::from_header(&bam::Header::new());
        let mut header = from_template(&empty);
        header.push_comment(b"kintsugi source_fragments=0");
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("ev.bam");
        drop(bam::Writer::from_path(&path, &header, bam::Format::Bam).unwrap());
        let reader = bam::Reader::from_path(&path).unwrap();
        let text = String::from_utf8_lossy(reader.header().as_bytes()).into_owned();
        assert!(text.starts_with("@HD\tVN:1.6\tSO:unsorted\n"), "{text}");
        assert!(text.contains("@CO\tkintsugi source_fragments=0"), "{text}");
    }

    /// A template with text is copied unchanged.
    #[test]
    fn a_template_with_text_is_copied() {
        let mut src = bam::Header::new();
        let mut sq = bam::header::HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "chr1").push_tag(b"LN", 1000);
        src.push_record(&sq);
        let view = bam::HeaderView::from_header(&src);
        let copied = from_template(&view);
        assert_eq!(copied.to_bytes(), b"@SQ\tSN:chr1\tLN:1000".to_vec());
    }
}
