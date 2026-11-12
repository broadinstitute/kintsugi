//! The HTML report template's page script, checked without a browser.

use std::path::Path;

/// "Copy all metrics" builds its text with `pileupText`; the node harness runs that function on
/// synthetic contigs (a junction span of either kind, a point junction) and checks the export is
/// written and flags spanning fragments in the junction's block only. Skipped, and said so,
/// where node is not installed.
#[test]
fn the_contig_metrics_export_passes_its_node_harness() {
    let harness = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests")
        .join("js")
        .join("report_text_harness.js");
    match std::process::Command::new("node").arg(&harness).output() {
        Ok(out) => assert!(
            out.status.success(),
            "report text harness failed:\n{}{}",
            String::from_utf8_lossy(&out.stdout),
            String::from_utf8_lossy(&out.stderr)
        ),
        Err(_) if std::env::var_os("KINTSUGI_REQUIRE_NODE").is_some() => {
            panic!("node not found, and KINTSUGI_REQUIRE_NODE is set")
        }
        Err(_) => eprintln!("node not found: report text harness skipped"),
    }
}

/// Every number the page formats with digit grouping is formatted as en-US (`29,288,458`), the
/// way the genome path and join plot always were. A bare `toLocaleString()` follows the viewer's
/// locale, so in some browsers a card's breakpoint read `29.288.458` or `29 288 458` beside the
/// figure's `29,288,458` on the same page.
#[test]
fn every_grouped_number_on_the_page_is_formatted_en_us() {
    let t = std::fs::read_to_string(
        Path::new(env!("CARGO_MANIFEST_DIR")).join("src/fusion_report_template.html"),
    )
    .unwrap();
    let bare: Vec<(usize, &str)> = t
        .lines()
        .enumerate()
        .filter(|(_, l)| l.contains("toLocaleString()") || l.contains("Intl.NumberFormat()"))
        .map(|(i, l)| (i + 1, l.trim()))
        .collect();
    assert!(
        bare.is_empty(),
        "locale-dependent number formatting at template line(s): {:?}",
        bare.iter().map(|(i, _)| i).collect::<Vec<_>>()
    );
    assert!(t.contains("toLocaleString(\"en-US\")"));
}

fn template() -> String {
    std::fs::read_to_string(
        Path::new(env!("CARGO_MANIFEST_DIR")).join("src/fusion_report_template.html"),
    )
    .unwrap()
}

/// The text of a top-level `const NAME="...";` string in the template.
fn const_string(t: &str, name: &str) -> String {
    let start = format!("const {name}=\"");
    let i = t
        .find(&start)
        .unwrap_or_else(|| panic!("{name} is not declared in the template"))
        + start.len();
    let j = i + t[i..].find("\";").expect("end of the string");
    t[i..j].to_string()
}

/// Audit 6 C6-022: the call card's "how to read" text and the junction table's breakpoint
/// column help define `breakpoint_a`/`breakpoint_b` from ONE string, and it says what the junction
/// TSV writes: gene A's last base before the junction, gene B's FIRST base after it. The card
/// used to call both "each gene's last base before the junction".
#[test]
fn the_card_and_the_junction_table_define_the_breakpoints_with_one_string() {
    let t = template();
    assert!(
        !t.contains("each gene's last base"),
        "the template still defines both breakpoints as a last base before the junction"
    );
    let conv = const_string(&t, "BP_CONV");
    for want in [
        "breakpoint_a",
        "5' gene's wall, its last base before the junction",
        "breakpoint_b",
        "3' gene's wall, its first base after it",
        "microhomology",
        "Wall",
    ] {
        assert!(conv.contains(want), "BP_CONV lacks {want:?}: {conv}");
    }
    // "Wall" is defined at the start of the card's help, before anything there uses the word,
    // and in one place in docs/OUTPUTS.md.
    let help_start = t.find("how to read a call card").expect("card help");
    let help = &t[help_start..help_start + t[help_start..].find("</details>").unwrap()];
    let def = help
        .find("<b>Wall</b>")
        .expect("the card's help defines Wall");
    let first_use = help.to_lowercase().find("wall").unwrap();
    assert_eq!(
        first_use,
        def + 3,
        "the card's help uses 'wall' before defining it"
    );
    for want in [
        "last base before the junction",
        "first base after it",
        "microhomology",
        "homology_len",
        "neither",
        "CIPOS",
    ] {
        assert!(
            help[def..].contains(want),
            "the card's wall definition lacks {want:?}"
        );
    }
    let doc =
        std::fs::read_to_string(Path::new(env!("CARGO_MANIFEST_DIR")).join("docs/OUTPUTS.md"))
            .unwrap();
    assert_eq!(
        doc.matches("**Wall**").count(),
        1,
        "docs/OUTPUTS.md defines a wall in exactly one place"
    );
    // The card's help is filled from it, and both junction-table breakpoint columns quote it.
    assert!(
        t.contains("id=\"bpConv\""),
        "the card help has no slot for BP_CONV"
    );
    assert!(
        t.contains("$(\"#bpConv\").textContent=BP_CONV"),
        "the card help is not filled from BP_CONV"
    );
    for key in ["  bp_a:", "  bp_a_j:"] {
        let line = t
            .lines()
            .find(|l| l.starts_with(key))
            .unwrap_or_else(|| panic!("HELP has no {key} entry"));
        assert!(line.contains("BP_CONV"), "HELP{key} does not use BP_CONV");
    }
}

/// Audit 6 C6-021: the call card's support is what the call's evidence is. The card shows the
/// independent molecules and, beside them, the spanning fragments (the junction's `n_spanning`,
/// copies not collapsed) of the pair junction it already shows breakpoints for; the calls TSV's
/// `n_spanning_reads` (a raw pass-1 count, which the card used to print as "spanning reads"
/// beside the two) is not on the card, and the card's help says where it lives. The junction's
/// `n_spanning` is "spanning fragments" wherever the page prints it, and docs/OUTPUTS.md does
/// not call it molecules.
#[test]
fn the_card_shows_molecules_and_spanning_fragments_only() {
    let t = template();
    let card_start = t.find("function cardHTML(r){").expect("cardHTML");
    let card = &t[card_start..card_start + t[card_start..].find("\nfunction ").unwrap()];
    assert!(
        !card.contains("n_spanning_reads"),
        "the call card still prints the calls TSV's pass-1 n_spanning_reads"
    );
    assert!(
        card.contains("j.n_spanning"),
        "the call card does not show its pair junction's spanning fragments"
    );
    assert!(
        card.contains(">spanning fragments</dt>"),
        "the card's spanning-fragment row is not labelled 'spanning fragments'"
    );
    assert!(!t.contains(">spanning reads<"));
    assert!(
        !t.contains("J.n_spanning)} spanning reads"),
        "the derivative panel calls the junction's fragment count spanning reads"
    );
    // The derivative panel's caption (`pathDerivFrom`): each derivative's own junction's
    // count (RPT-7), as spanning fragments.
    assert!(t.contains("join(\" and \")} spanning fragments"));
    let help_start = t.find("how to read a call card").expect("card help");
    let help = &t[help_start..help_start + t[help_start..].find("</details>").unwrap()];
    for term in ["<b>independent molecules</b>", "<b>spanning fragments</b>"] {
        assert!(
            help.contains(term),
            "the card's help does not define {term}"
        );
    }
    assert!(
        !help.contains("pass-1 crossing reads"),
        "the card's help defines a count the card no longer shows"
    );
    assert!(
        help.contains("<code>n_spanning_reads</code>"),
        "the card's help does not say where the pass-1 count lives"
    );
    let doc =
        std::fs::read_to_string(Path::new(env!("CARGO_MANIFEST_DIR")).join("docs/OUTPUTS.md"))
            .unwrap();
    let row = doc
        .lines()
        .find(|l| l.starts_with("| `n_spanning` |"))
        .expect("the junction TSV's n_spanning row");
    assert!(
        !row.contains("molecules") && row.contains("fragments"),
        "OUTPUTS.md defines the junction TSV's n_spanning as something other than fragments: {row}"
    );
}

fn doc(name: &str) -> String {
    std::fs::read_to_string(
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("docs")
            .join(name),
    )
    .unwrap()
}

/// The "pair path (not the call's evidence)" tag could never show: a card lists pair junctions
/// only for a call whose pair-path verdict is PASS, and then the pair path carries the call, so a
/// pair-path number is never on a card another class carries over a pair the pair path rejected.
/// Neither the card, its help nor docs/OUTPUTS.md describes it.
#[test]
fn the_card_has_no_pair_path_not_evidence_tag() {
    let t = template();
    assert!(
        !t.contains("pair path (not the call's evidence)"),
        "the template still has the dead pair-path tag"
    );
    assert!(!t.contains("notEvTag"));
    assert!(
        !doc("OUTPUTS.md").contains("pair path (not the"),
        "OUTPUTS.md still describes the dead pair-path tag"
    );
}

/// The report's `fl` is the read's k-mer layout on its bases as sequenced (C6-042), and its
/// comments say so: neither the Rust fields nor the template's `flTrack`/`mateMarkup` describe it
/// as stored-SEQ order.
#[test]
fn the_reports_fl_frame_is_as_sequenced_in_every_comment() {
    let rs =
        std::fs::read_to_string(Path::new(env!("CARGO_MANIFEST_DIR")).join("src/fusion_report.rs"))
            .unwrap();
    for (i, l) in rs.lines().enumerate() {
        let lower = l.to_lowercase();
        if lower.contains("stored seq order") || lower.contains("stored-seq order") {
            panic!("src/fusion_report.rs:{}: {}", i + 1, l.trim());
        }
    }
    let t = template();
    let j = t.find("function flTrack(").expect("flTrack");
    let i = t[..j].rfind("/*").expect("flTrack's comment");
    assert!(
        !t[i..j].contains("stored order") && !t[i..j].contains("stored SEQ"),
        "flTrack's comment still puts FL in stored order"
    );
    let m = t.find("function mateMarkup(").unwrap();
    let body = &t[m..m + t[m..].find("\nfunction ").unwrap()];
    assert!(
        !body.contains("full revcomp of stored"),
        "mateMarkup's comment still says the FL track is in stored order"
    );
}

/// docs: `KS_VAF` over an unindexed `--bam` is absent (the writer omits it; only the `VF`/`AF`
/// sample values are `.`), and the derivative panel's "other passing breakends" are measured
/// against the selected contig's breaks.
#[test]
fn the_docs_say_ks_vaf_is_absent_over_an_unindexed_bam() {
    let outputs = doc("OUTPUTS.md");
    let row = outputs
        .lines()
        .find(|l| l.starts_with("| `KS_VAF` |"))
        .expect("OUTPUTS.md's KS_VAF row");
    assert!(
        !row.contains("`.` over an unindexed"),
        "OUTPUTS.md says KS_VAF is `.` over an unindexed --bam: {row}"
    );
    assert!(row.contains("unindexed"), "{row}");
    let vcf = doc("VCF_OUTPUT.md");
    let row = vcf
        .lines()
        .find(|l| l.starts_with("| `KS_VAF`, `KS_VAF_CI` |"))
        .expect("VCF_OUTPUT.md's KS_VAF row");
    assert!(
        !row.contains("`.` then when the `--bam` is not indexed"),
        "VCF_OUTPUT.md says KS_VAF is `.` over an unindexed --bam: {row}"
    );
    assert!(row.contains("not indexed"), "{row}");
    assert!(
        outputs.contains("against the selected contig's"),
        "OUTPUTS.md does not say other passing breakends are measured against the selected contig"
    );
}

/// Audit 7 C7-072: the page's edge-window count says what its window is and what that costs:
/// `k − 3` bases a side is a fixed allowance, not derived, and an exact match over the window
/// misses a crossing read with a sequencing error in it, so the count runs low.
#[test]
fn the_edge_window_count_states_its_allowance_and_its_bias() {
    let t = template();
    let flat = t.split_whitespace().collect::<Vec<_>>().join(" ");
    assert!(
        flat.contains("a fixed allowance, not derived"),
        "the edge window's k − 3 is not stated as a fixed allowance"
    );
    assert!(
        flat.contains("runs below the molecules that crossed"),
        "the edge count's downward bias is not stated"
    );
}
