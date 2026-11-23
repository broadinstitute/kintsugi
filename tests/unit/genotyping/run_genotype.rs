//! Tests of `genotype/mod.rs` `run_genotype` and `genotype/report.rs` `write_report`: the results
//! TSV and the HTML report of whole runs, built from small synthetic inputs.

use super::fixture::*;
use crate::cli::{Cli, Command, GenotypeArgs};
use crate::genotype::run_genotype;
use clap::Parser;
use std::path::Path;

fn parse(v: &[&str]) -> GenotypeArgs {
    let mut full = vec!["kintsugi", "genotype"];
    full.extend_from_slice(v);
    match Cli::try_parse_from(full).unwrap().command {
        Command::Genotype(a) => a,
        _ => unreachable!("the subcommand is genotype"),
    }
}

fn s(p: &Path) -> &str {
    p.to_str().unwrap()
}

/// The molecules of the arm-tier scenario (see `scan.rs`), as paired unmapped BAM records.
fn pair_bam(p: &Pair) -> std::path::PathBuf {
    let f = p.fused();
    let mut broken = f[40..190].to_vec();
    broken[48] = other(broken[48]);
    broken[70] = other(broken[70]);
    let mols: Vec<(&str, Vec<u8>, Vec<u8>)> = vec![
        // The name carries a closing script tag: the report must not end its data block with it.
        (
            "frag_a</script>x",
            f[50..200].to_vec(),
            revcomp(&p.b[1050..1100]),
        ),
        ("frag_b", f[60..200].to_vec(), revcomp(&p.a[920..970])),
        ("frag_c", f[70..200].to_vec(), pseudo(50, 5)),
        ("gap_1", p.a[930..980].to_vec(), revcomp(&p.b[1020..1070])),
        ("gap_2", p.a[930..980].to_vec(), p.a[940..990].to_vec()),
        ("rec_1", broken.clone(), pseudo(50, 6)),
        ("mix_1", broken, f[60..200].to_vec()),
    ];
    let mut recs = Vec::new();
    for (n, r1, r2) in &mols {
        recs.push(rec(n, r1, 0x1 | 0x4 | 0x8 | 0x40));
        recs.push(rec(n, r2, 0x1 | 0x4 | 0x8 | 0x80));
    }
    write_bam(&p.dir, "reads.bam", &recs)
}

#[test]
fn a_pair_run_writes_the_row_the_scan_implies_and_a_report_that_agrees() {
    let dir = tempfile::tempdir().unwrap();
    let p = build_pair(dir.path());
    let bam = pair_bam(&p);
    let out = dir.path().join("out.tsv");
    let html = dir.path().join("report.html");
    let args = parse(&[
        "--novel",
        s(&p.novel),
        "--junctions",
        s(&p.junctions),
        "--bam",
        s(&bam),
        "--sample-id",
        "S1",
        "--reference",
        s(&p.fasta),
        "--arm-window",
        "100",
        "--output",
        s(&out),
        "--html-report",
        s(&html),
    ]);
    run_genotype(&args).unwrap();
    let (comments, rows) = read_tsv(&out);
    assert_eq!(rows.len(), 1);
    let r = &rows[0];
    assert_eq!(r["sample_id"], "S1");
    assert_eq!(r["pair"], "GENEA::GENEB");
    // Four fragments carry a 22-window block (3 junction reads and mix_1's mate): at least
    // --min-fragments (3) of them qualify.
    assert_eq!(r["verdict"], "detected");
    assert_eq!(r["frags_qualifying"], "4");
    assert_eq!(r["frags_any_hit"], "4");
    assert_eq!(r["reads_hit"], "4");
    assert_eq!(r["kmers_seen"], "22");
    assert_eq!(r["kmers_total"], "22");
    assert_eq!(r["max_block"], "22");
    // 4 qualifying fragments per 7 scanned, per million.
    assert_eq!(r["rate_per_million"], "571428.571");
    assert_eq!(
        (
            r["depth_min_reads"].as_str(),
            r["depth_median_reads"].as_str(),
            r["depth_max_reads"].as_str()
        ),
        ("4", "4", "4")
    );
    // Arm tiers: three qualifying fragments have a mate or broken read in an arm.
    assert_eq!(r["mate_corroborated"], "3");
    assert_eq!(r["gap_straddlers"], "1");
    assert_eq!(r["recovered_frags"], "1");
    assert_eq!(r["source_contigs"], "0:PASS");
    assert_eq!(r["dropped_runs"], "0");
    assert_eq!(r["subtracted_kmers"], "0");
    assert_eq!((r["arm_a"].as_str(), r["arm_b"].as_str()), ("NA", "NA"));
    let has = |t: &str| comments.iter().any(|c| c.contains(t));
    assert!(
        has("# controls: NONE (no --control subtraction)"),
        "{comments:?}"
    );
    assert!(has("# params: k=23 min_fragments=3 min_kmer_block=5"));
    assert!(has("# scanned: 14 records, 7 fragments"));
    assert!(has("# skipped: 0 duplicate/QC-fail records"));
    assert!(has("(arm_window=100 min_arm_kmers=8)"));
    assert!(has("# reference_content_check:"));
    assert!(has("# warning: no --control libraries were subtracted"));

    // The report carries the same numbers, and its data block cannot be closed from inside.
    let page = std::fs::read_to_string(&html).unwrap();
    assert!(page.contains("\"sample\":\"S1\""));
    assert!(page.contains("\"verdict\":\"detected\""));
    assert!(page.contains("\"n_corroborated\":3"));
    assert!(page.contains("\"n_gap_straddlers\":1"));
    assert!(page.contains("\"n_recovered\":1"));
    assert!(page.contains("frag_a<\\/script>x"), "the tag is escaped");
    assert!(!page.contains("frag_a</script>x"));
    // Running without controls is stated neutrally on the page, not repeated as a warning.
    assert!(!page.contains("no --control libraries were subtracted"));
}

fn write_breakends(path: &Path, sa: &str, sb: &str) {
    let head = "row_type\tid\tgene\tgene_wall_chrom\tgene_wall_pos\tforeign_chrom\tforeign_boundary\tverdict\tn_molecules\tbreakend_ids\tstraddle_seq\tstraddle_junction\tjunction_side\n";
    let text = format!(
        "{head}\
		 breakend\tBE1\tPAX3\tchr1\t100\tchr9\t500\tPASS\tNA\tNA\t{sa}\t21-22\tright\n\
		 breakend\tBE2\tFOXO1\tchr1\t100\tchr9\t500\tPASS\tNA\tNA\t{sb}\t21-22\tleft\n\
		 bridged\tBR1\tPAX3::FOXO1\tNA\tNA\tNA\tNA\tPASS\t5\tBE1+BE2\tNA\tNA\tNA\n"
    );
    std::fs::write(path, text).unwrap();
}

#[test]
fn a_bridge_run_reports_its_weaker_arm_and_continues_when_the_pair_path_finds_nothing() {
    let dir = tempfile::tempdir().unwrap();
    let p = build_pair(dir.path());
    // The pair input has only a rejected contig: fatal alone, expected beside --breakends.
    let run_seq = junction_run(&p.fused());
    write_novel(
        &p.novel,
        &[NovelRow {
            ga: "GENEA",
            gb: "GENEB",
            contig: 0,
            role: "junction",
            filter: "FAIL_support",
            offset: run_seq.0,
            seq: &run_seq.1,
            n_kmers: run_seq.2,
        }],
    );
    let sa = pseudo(44, 31);
    let sb = pseudo(44, 32);
    let be = dir.path().join("be.tsv");
    write_breakends(
        &be,
        std::str::from_utf8(&sa).unwrap(),
        std::str::from_utf8(&sb).unwrap(),
    );
    // Three molecules cross the PAX3 arm's junction, two the FOXO1 arm's.
    let fq = write_fastq(
        dir.path(),
        "se.fq",
        &[
            ("a1", &sa),
            ("a2", &sa),
            ("a3", &sa),
            ("b1", &sb),
            ("b2", &sb),
        ],
    );
    let out = dir.path().join("out.tsv");
    let html = dir.path().join("report.html");
    let args = parse(&[
        "--novel",
        s(&p.novel),
        "--junctions",
        s(&p.junctions),
        "--breakends",
        s(&be),
        "--fastq",
        s(&fq),
        "--sample-id",
        "S2",
        "--reference",
        s(&p.fasta),
        "--output",
        s(&out),
        "--html-report",
        s(&html),
    ]);
    run_genotype(&args).unwrap();
    let (comments, rows) = read_tsv(&out);
    assert_eq!(rows.len(), 1, "one row per bridge, never one per arm");
    let r = &rows[0];
    assert_eq!(r["pair"], "FOXO1::PAX3");
    assert_eq!(r["source_contigs"], "BR1:BE1+BE2:bridged");
    // The row is the weaker arm's summary: FOXO1, two qualifying molecules, below the floor of 3.
    assert_eq!(r["verdict"], "trace");
    assert_eq!(r["frags_qualifying"], "2");
    assert_eq!(r["arm_a"], "PAX3:detected:q=3:block=22:kmers=22/22:sub=0");
    assert_eq!(r["arm_b"], "FOXO1:trace:q=2:block=22:kmers=22/22:sub=0");
    // Arm reconstruction is not applied to bridge arms: the tier columns read NA.
    assert_eq!(r["mate_corroborated"], "NA");
    assert_eq!(r["gap_straddlers"], "NA");
    assert_eq!(r["recovered_frags"], "NA");
    let has = |t: &str| comments.iter().any(|c| c.contains(t));
    assert!(
        has("# bridge: FOXO1::PAX3 BR1 = BE1(PAX3) + BE2(FOXO1)"),
        "{comments:?}"
    );
    assert!(has("# breakends:"));
    assert!(has("# warning: pair-signature derivation found nothing"));
    assert!(has(
        "--reference arm tiers are not applied to bridged-arm signatures"
    ));
    assert!(has(
        "# reference_content_check: not compared: FASTQ input has no header"
    ));
    let page = std::fs::read_to_string(&html).unwrap();
    assert!(page.contains("\"bridges\":[{\"pair\":\"FOXO1::PAX3\""));
    assert!(page.contains("\"weaker\":1"));
}

#[test]
fn a_run_that_derives_no_signature_from_any_input_names_the_pair() {
    let dir = tempfile::tempdir().unwrap();
    let p = build_pair(dir.path());
    let run_seq = junction_run(&p.fused());
    write_novel(
        &p.novel,
        &[NovelRow {
            ga: "GENEA",
            gb: "GENEB",
            contig: 0,
            role: "junction",
            filter: "FAIL_support",
            offset: run_seq.0,
            seq: &run_seq.1,
            n_kmers: run_seq.2,
        }],
    );
    // A breakends file with a breakend but no bridged row.
    let be = dir.path().join("be.tsv");
    std::fs::write(
		&be,
		"row_type\tid\tgene\tgene_wall_chrom\tgene_wall_pos\tforeign_chrom\tforeign_boundary\tverdict\tn_molecules\tbreakend_ids\tstraddle_seq\tstraddle_junction\n\
		 breakend\tBE1\tPAX3\tchr1\t100\tchr9\t500\tPASS\tNA\tNA\tACGT\t1-2\n",
	)
	.unwrap();
    let fq = write_fastq(dir.path(), "se.fq", &[("a", &pseudo(60, 3))]);
    let out = dir.path().join("out.tsv");
    let mut base = vec![
        "--novel",
        s(&p.novel),
        "--junctions",
        s(&p.junctions),
        "--breakends",
        s(&be),
        "--fastq",
        s(&fq),
        "--sample-id",
        "S3",
        "--output",
        s(&out),
    ];
    let msg = format!("{:#}", run_genotype(&parse(&base)).unwrap_err());
    assert!(
        msg.contains("no signature could be derived from any input"),
        "{msg}"
    );
    assert!(!msg.contains("--pair"), "{msg}");
    base.extend(["--pair", "GENEA::GENEB"]);
    let msg = format!("{:#}", run_genotype(&parse(&base)).unwrap_err());
    assert!(msg.contains("matched --pair GENEA::GENEB"), "{msg}");
    assert!(
        !out.exists(),
        "nothing is written when there is no signature"
    );
}

#[test]
fn a_signature_shorter_than_the_block_floor_is_reported_unassessable_with_the_reason() {
    let dir = tempfile::tempdir().unwrap();
    let p = build_pair(dir.path());
    let f = p.fused();
    let fq = write_fastq(
        dir.path(),
        "se.fq",
        &[("m1", &f[50..200]), ("m2", &f[60..200])],
    );
    let out = dir.path().join("out.tsv");
    let args = parse(&[
        "--novel",
        s(&p.novel),
        "--junctions",
        s(&p.junctions),
        "--fastq",
        s(&fq),
        "--sample-id",
        "S4",
        "--min-kmer-block",
        "30",
        "--output",
        s(&out),
    ]);
    run_genotype(&args).unwrap();
    let (comments, rows) = read_tsv(&out);
    assert_eq!(rows[0]["verdict"], "unassessable");
    assert_eq!(rows[0]["frags_qualifying"], "0");
    assert!(
        comments.iter().any(|c| c.contains(
            "the signature's longest run of consecutive k-mers is 22, below --min-kmer-block 30"
        )),
        "{comments:?}"
    );
}

#[test]
fn a_negative_from_a_bam_with_hard_clipped_records_says_bases_were_never_scanned() {
    let dir = tempfile::tempdir().unwrap();
    let p = build_pair(dir.path());
    let mut clipped = rec("h1", &pseudo(120, 77), 0);
    clipped.hard_clip = 30;
    let bam = write_bam(
        dir.path(),
        "reads.bam",
        &[clipped, rec("u1", &pseudo(120, 78), 0x4)],
    );
    let out = dir.path().join("out.tsv");
    let args = parse(&[
        "--novel",
        s(&p.novel),
        "--junctions",
        s(&p.junctions),
        "--bam",
        s(&bam),
        "--sample-id",
        "S5",
        "--output",
        s(&out),
    ]);
    run_genotype(&args).unwrap();
    let (comments, rows) = read_tsv(&out);
    assert_eq!(rows[0]["verdict"], "not_detected");
    assert_eq!(rows[0]["mate_corroborated"], "NA");
    let has = |t: &str| comments.iter().any(|c| c.contains(t));
    assert!(has(
        "# hard_clipped: 1 records with hard-clipped bases (CIGAR H)"
    ));
    assert!(
        has("GENEA::GENEB: not_detected, but 1 scanned records have hard-clipped bases"),
        "{comments:?}"
    );
}
