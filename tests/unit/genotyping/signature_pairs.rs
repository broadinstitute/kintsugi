//! Tests of `genotype/signature.rs`: `derive`, the pair-signature derivation.

use super::fixture::*;
use crate::genotype::signature::{derive, Derivation, DeriveParams, NO_CONTROLS_WARNING};
use std::path::{Path, PathBuf};

fn run(
    _p: &Pair,
    novel: &[PathBuf],
    junctions: &[PathBuf],
    contigs: &[PathBuf],
    pair: Option<&str>,
    contig: Option<usize>,
    k: usize,
) -> anyhow::Result<Derivation> {
    derive(&DeriveParams {
        novel,
        junctions,
        contigs,
        controls: &[],
        pair,
        contig,
        k,
    })
}

fn plain(p: &Pair) -> anyhow::Result<Derivation> {
    run(
        p,
        std::slice::from_ref(&p.novel),
        std::slice::from_ref(&p.junctions),
        &[],
        None,
        None,
        K,
    )
}

fn err(r: anyhow::Result<Derivation>) -> String {
    format!("{:#}", r.err().expect("expected an error"))
}

fn fused_run(p: &Pair) -> (usize, String, usize) {
    junction_run(&p.fused())
}

fn jx(contig: usize, interval: &str) -> JxRow<'_> {
    JxRow {
        ga: "GENEA",
        gb: "GENEB",
        contig,
        offset: 100,
        interval,
        chrom_a: "chrA",
        bp_a: "1000",
        chrom_b: "chrB",
        bp_b: "1000",
    }
}

fn novel_row<'a>(contig: usize, filter: &'a str, run: &'a (usize, String, usize)) -> NovelRow<'a> {
    NovelRow {
        ga: "GENEA",
        gb: "GENEB",
        contig,
        role: "junction",
        filter,
        offset: run.0,
        seq: &run.1,
        n_kmers: run.2,
    }
}

#[test]
fn a_clean_junction_keeps_the_windows_over_both_bases_next_to_it() {
    let dir = tempfile::tempdir().unwrap();
    let p = build_pair(dir.path());
    let d = plain(&p).unwrap();
    assert_eq!(d.signatures.len(), 1);
    let s = &d.signatures[0];
    assert_eq!(s.pair, "GENEA::GENEB");
    // The 44-base run holds 22 windows, and every one covers fused bases 99 and 100.
    assert_eq!(s.kmers.len(), 22);
    assert_eq!(s.runs.len(), 1);
    assert_eq!(s.runs[0].junction_in_run, 22);
    assert_eq!(s.runs[0].view.interval, Some((21, 22)));
    assert_eq!(s.source_contigs, vec![(0, "PASS".to_string())]);
    assert_eq!(
        s.breakpoints,
        vec![("chrA".to_string(), 1000, "chrB".to_string(), 1000)]
    );
    // The drawn sides are the junction row's genes, gene A first, each with its breakpoint.
    let sides = s.runs[0].view.sides.as_ref().unwrap();
    assert_eq!(sides[0].label, "GENEA");
    assert_eq!(sides[0].locus, Some(("chrA".to_string(), 1000)));
    assert_eq!(sides[1].label, "GENEB");
    assert_eq!(sides[1].locus, Some(("chrB".to_string(), 1000)));
    assert!(d.warnings.iter().any(|w| w == NO_CONTROLS_WARNING));
}

#[test]
fn novel_and_junction_files_must_pair_up() {
    let dir = tempfile::tempdir().unwrap();
    let p = build_pair(dir.path());
    let two = [p.novel.clone(), p.novel.clone()];
    let msg = err(run(
        &p,
        &two,
        std::slice::from_ref(&p.junctions),
        &[],
        None,
        None,
        K,
    ));
    assert!(msg.contains("must pair up"), "{msg}");
    assert!(msg.contains("2 novel TSV(s) and 1 junction"), "{msg}");
}

#[test]
fn contigs_fastas_must_pair_up_with_the_novel_files() {
    let dir = tempfile::tempdir().unwrap();
    let p = build_pair(dir.path());
    let fa = dir.path().join("c.fa");
    std::fs::write(&fa, ">x\nACGT\n").unwrap();
    let two = [fa.clone(), fa];
    let msg = err(run(
        &p,
        std::slice::from_ref(&p.novel),
        std::slice::from_ref(&p.junctions),
        &two,
        None,
        None,
        K,
    ));
    assert!(msg.contains("--contigs, when given, must pair up"), "{msg}");
}

#[test]
fn a_pair_that_does_not_name_two_genes_is_refused() {
    let dir = tempfile::tempdir().unwrap();
    let p = build_pair(dir.path());
    for bad in ["GENEA", "GENEA::", "::GENEB"] {
        let msg = err(run(
            &p,
            std::slice::from_ref(&p.novel),
            std::slice::from_ref(&p.junctions),
            &[],
            Some(bad),
            None,
            K,
        ));
        assert!(
            msg.contains("--pair must look like GENEA::GENEB"),
            "{bad}: {msg}"
        );
    }
}

#[test]
fn a_pair_is_matched_whatever_the_order_of_its_genes() {
    let dir = tempfile::tempdir().unwrap();
    let p = build_pair(dir.path());
    let d = run(
        &p,
        std::slice::from_ref(&p.novel),
        std::slice::from_ref(&p.junctions),
        &[],
        Some("GENEB::GENEA"),
        None,
        K,
    )
    .unwrap();
    assert_eq!(d.signatures[0].pair, "GENEA::GENEB");
}

#[test]
fn a_junction_table_without_the_interval_column_names_the_fix() {
    let dir = tempfile::tempdir().unwrap();
    let p = build_pair(dir.path());
    write_junctions(&p.junctions, &[jx(0, "99-100")], false);
    let msg = err(plain(&p));
    assert!(msg.contains("no `junction_interval` column"), "{msg}");
    assert!(msg.contains("Re-run `fusions`"), "{msg}");
}

#[test]
fn a_malformed_junction_interval_is_refused() {
    let dir = tempfile::tempdir().unwrap();
    let p = build_pair(dir.path());
    // Not two numbers, equal ends, and reversed ends: the interval is `lo-hi` with lo < hi.
    for bad in ["abc", "7-7", "9-3", "5-x"] {
        write_junctions(&p.junctions, &[jx(0, bad)], true);
        let msg = err(plain(&p));
        assert!(msg.contains("is not `lo-hi`"), "{bad}: {msg}");
        assert!(msg.contains(&format!("`{bad}`")), "{bad}: {msg}");
    }
}

#[test]
fn a_run_written_with_another_k_is_refused_and_the_right_k_named() {
    let dir = tempfile::tempdir().unwrap();
    let p = build_pair(dir.path());
    let msg = err(run(
        &p,
        std::slice::from_ref(&p.novel),
        std::slice::from_ref(&p.junctions),
        &[],
        None,
        None,
        21,
    ));
    assert!(msg.contains("--kmer-size 21 does not match"), "{msg}");
    assert!(msg.contains("written with k = 23"), "{msg}");
}

#[test]
fn a_contig_without_a_junction_row_is_skipped_and_the_fix_is_named() {
    let dir = tempfile::tempdir().unwrap();
    let p = build_pair(dir.path());
    // The junction table only describes contig 5; the novel run is on contig 0.
    write_junctions(&p.junctions, &[jx(5, "99-100")], true);
    let msg = err(plain(&p));
    assert!(msg.contains("no junction row in"), "{msg}");
    assert!(msg.contains("SKIPPED"), "{msg}");
    assert!(msg.contains("--contigs FASTA"), "{msg}");
    assert!(msg.contains("no signature could be derived"), "{msg}");
}

#[test]
fn a_junction_whose_interval_was_not_measured_contributes_nothing() {
    let dir = tempfile::tempdir().unwrap();
    let p = build_pair(dir.path());
    write_junctions(&p.junctions, &[jx(0, "NA")], true);
    let msg = err(plain(&p));
    assert!(msg.contains("was not measured"), "{msg}");
    assert!(
        msg.contains("were SKIPPED") || msg.contains("SKIPPED"),
        "{msg}"
    );
}

#[test]
fn naming_a_pair_the_input_lacks_says_so_for_both_contig_modes() {
    let dir = tempfile::tempdir().unwrap();
    let p = build_pair(dir.path());
    let msg = err(run(
        &p,
        std::slice::from_ref(&p.novel),
        std::slice::from_ref(&p.junctions),
        &[],
        Some("GENEC::GENED"),
        None,
        K,
    ));
    assert!(
        msg.contains("--pair GENEC::GENED: no junction novel runs matched"),
        "{msg}"
    );
    assert!(msg.contains("on a PASSing contig"), "{msg}");
    let msg = err(run(
        &p,
        std::slice::from_ref(&p.novel),
        std::slice::from_ref(&p.junctions),
        &[],
        Some("GENEC::GENED"),
        Some(0),
        K,
    ));
    assert!(msg.contains("(with --contig 0)"), "{msg}");
    assert!(msg.contains("on that contig"), "{msg}");
}

#[test]
fn a_rejected_contig_reaches_a_signature_only_when_named_with_its_pair() {
    let dir = tempfile::tempdir().unwrap();
    let p = build_pair(dir.path());
    let run_seq = fused_run(&p);
    write_novel(&p.novel, &[novel_row(0, "FAIL_support", &run_seq)]);
    // By default only PASSing contigs count, so nothing is left.
    let msg = err(plain(&p));
    assert!(msg.contains("no signature could be derived"), "{msg}");
    // Naming the pair and the contig selects it whatever its verdict, and says so.
    let d = run(
        &p,
        std::slice::from_ref(&p.novel),
        std::slice::from_ref(&p.junctions),
        &[],
        Some("GENEA::GENEB"),
        Some(0),
        K,
    )
    .unwrap();
    let s = &d.signatures[0];
    assert_eq!(s.source_contigs, vec![(0, "FAIL_support".to_string())]);
    assert!(s.provenance.explicit);
    assert_eq!(s.kmers.len(), 22);
    // A different contig number does not widen to the rejected one.
    let msg = err(run(
        &p,
        std::slice::from_ref(&p.novel),
        std::slice::from_ref(&p.junctions),
        &[],
        Some("GENEA::GENEB"),
        Some(3),
        K,
    ));
    assert!(msg.contains("no junction novel runs matched"), "{msg}");
}

fn write_contigs_fasta(path: &Path, headers: &[&str]) {
    let mut text = String::new();
    for h in headers {
        text.push_str(h);
        text.push_str("\nACGT\n");
    }
    std::fs::write(path, text).unwrap();
}

#[test]
fn a_contigs_fasta_header_recovers_a_sibling_contig_without_a_junction_row() {
    let dir = tempfile::tempdir().unwrap();
    let p = build_pair(dir.path());
    let run_seq = fused_run(&p);
    // Contig 0 has a junction row; contig 1 (the same junction on a sibling contig) has none.
    write_novel(
        &p.novel,
        &[
            novel_row(0, "PASS", &run_seq),
            novel_row(1, "PASS", &run_seq),
        ],
    );
    let without = plain(&p).unwrap();
    assert_eq!(without.signatures[0].runs.len(), 1);
    assert!(
        without
            .warnings
            .iter()
            .any(|w| w.contains("contig 1: no junction row")),
        "{:?}",
        without.warnings
    );
    let fa = dir.path().join("contigs.fa");
    write_contigs_fasta(
		&fa,
		&[
			">DX GENEA::GENEB n=2 contig=1 junction=100 junction_interval=99-100 five_prime_gene=GENEB",
			// Lines the reader must pass over without error.
			">lonely",
			">DX NOPAIR contig=2 junction=100",
			">DX GENEA::GENEB contig=x junction=y",
			">DX GENEA::GENEB contig=7",
		],
	);
    let d = run(
        &p,
        std::slice::from_ref(&p.novel),
        std::slice::from_ref(&p.junctions),
        std::slice::from_ref(&fa),
        None,
        None,
        K,
    )
    .unwrap();
    let s = &d.signatures[0];
    assert_eq!(s.runs.len(), 2, "the sibling's run joins the signature");
    assert_eq!(s.runs[1].contig, 1);
    // Both runs hold the same windows, and the first placement wins.
    assert_eq!(s.kmers.len(), 22);
    assert!(s.kmers.values().all(|&(run, _)| run == 0));
    assert_eq!(s.source_contigs.len(), 2);
    // The sibling's sides come from its header: the 5' gene on the left, no loci. Here the
    // header's 5' gene is the pair's second gene, so GENEB is drawn first.
    let sides = s.runs[1].view.sides.as_ref().unwrap();
    assert_eq!(sides[0].label, "GENEB");
    assert_eq!(sides[1].label, "GENEA");
    assert_eq!(sides[0].locus, None);
}

#[test]
fn a_sibling_header_naming_the_second_gene_as_five_prime_swaps_the_drawn_sides() {
    let dir = tempfile::tempdir().unwrap();
    let p = build_pair(dir.path());
    let run_seq = fused_run(&p);
    write_novel(
        &p.novel,
        &[
            novel_row(0, "PASS", &run_seq),
            novel_row(1, "PASS", &run_seq),
        ],
    );
    let fa = dir.path().join("contigs.fa");
    // The header's pair order is GENEB::GENEA, and its 5' gene is GENEA (its second gene), so
    // the contig is drawn GENEA then GENEB.
    write_contigs_fasta(
        &fa,
        &[">DX GENEB::GENEA contig=1 junction=100 junction_interval=99-100 five_prime_gene=GENEA"],
    );
    let d = run(
        &p,
        std::slice::from_ref(&p.novel),
        std::slice::from_ref(&p.junctions),
        std::slice::from_ref(&fa),
        None,
        None,
        K,
    )
    .unwrap();
    let sides = d.signatures[0].runs[1].view.sides.as_ref().unwrap();
    assert_eq!(sides[0].label, "GENEA");
    assert_eq!(sides[1].label, "GENEB");
    // Without a five_prime_gene the pair's own order is kept.
    write_contigs_fasta(
        &fa,
        &[">DX GENEB::GENEA contig=1 junction=100 junction_interval=99-100 five_prime_gene=NA"],
    );
    let d = run(
        &p,
        std::slice::from_ref(&p.novel),
        std::slice::from_ref(&p.junctions),
        std::slice::from_ref(&fa),
        None,
        None,
        K,
    )
    .unwrap();
    let sides = d.signatures[0].runs[1].view.sides.as_ref().unwrap();
    assert_eq!(sides[0].label, "GENEB");
}

#[test]
fn a_sibling_header_with_no_measured_interval_is_skipped_with_a_warning() {
    let dir = tempfile::tempdir().unwrap();
    let p = build_pair(dir.path());
    let run_seq = fused_run(&p);
    write_novel(
        &p.novel,
        &[
            novel_row(0, "PASS", &run_seq),
            novel_row(2, "PASS", &run_seq),
        ],
    );
    let fa = dir.path().join("contigs.fa");
    write_contigs_fasta(
        &fa,
        &[">DX GENEA::GENEB contig=2 junction=100 junction_interval=none"],
    );
    let d = run(
        &p,
        std::slice::from_ref(&p.novel),
        std::slice::from_ref(&p.junctions),
        std::slice::from_ref(&fa),
        None,
        None,
        K,
    )
    .unwrap();
    assert_eq!(d.signatures[0].runs.len(), 1);
    assert!(
        d.warnings
            .iter()
            .any(|w| w.contains("contig 2") && w.contains("was not measured")),
        "{:?}",
        d.warnings
    );
}
