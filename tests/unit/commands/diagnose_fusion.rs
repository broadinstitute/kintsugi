//! Tests for `src/diagnose_fusion.rs`: the `diagnose-fusion` command.
use std::path::{Path, PathBuf};

use super::fixtures::*;
use crate::cli::DiagnoseFusionArgs;

const K: usize = 15;
const SQ: [(&str, usize); 1] = [("chr1", 1000)];
const FX: &str = "GENEA::GENEB";

fn diagnose(index: &Path, bam: &Path, out: &Path, extra: &[&str]) -> anyhow::Result<String> {
    let mut args = vec![
        "--reads",
        s(bam),
        "--index",
        s(index),
        "--gene-a",
        "GENEA",
        "--gene-b",
        "GENEB",
        "--output",
        s(out),
    ];
    if !extra.contains(&"--kmer-size") {
        args.extend(["--kmer-size", "15"]);
    }
    args.extend_from_slice(extra);
    let a: DiagnoseFusionArgs = parse(&args);
    crate::diagnose_fusion::diagnose_fusion(&a)?;
    Ok(std::fs::read_to_string(out).unwrap())
}

fn evidence(g: &Genome, recs: &[Rec]) -> PathBuf {
    let p = g.path("ev.bam");
    write_bam(&p, &header(&SQ, None), recs);
    p
}

fn tagged<'a>(mut r: Rec<'a>, fx: &'a str) -> Rec<'a> {
    r.fx = Some(fx);
    r
}

/// An 80-base read: the last 40 bases of gene A followed by the first 40 of gene B.
fn junction(g: &Genome) -> String {
    format!("{}{}", g.at(160, 200), g.at(700, 740))
}

/// 20 bases of A, 20 of B, 20 of A: both genes present but not as disjoint blocks.
fn interleaved(g: &Genome) -> String {
    format!("{}{}{}", g.at(100, 120), g.at(700, 720), g.at(140, 160))
}

fn line_with<'a>(text: &'a str, start: &str) -> &'a str {
    text.lines()
        .find(|l| l.starts_with(start))
        .unwrap_or_else(|| panic!("no line starting {start:?} in:\n{text}"))
}

#[test]
fn a_disjoint_a_to_b_read_is_a_coherent_spanning_read_with_its_layout_track() {
    let g = Genome::new();
    let idx = g.index(K as u8);
    let read = junction(&g);
    let a_only = g.at(200, 260);
    let bam = evidence(
        &g,
        &[
            tagged(Rec::mapped("j1", 160, &read), FX),
            tagged(Rec::mapped("m1", 200, &a_only), FX),
        ],
    );
    let tsv = g.path("per_read.tsv");
    let text = diagnose(
        &idx,
        &bam,
        &g.path("out.txt"),
        &["--per-read-output", s(&tsv)],
    )
    .unwrap();
    assert!(text.starts_with("diagnose-fusion: GENEA::GENEB\n"));
    assert_eq!(
        line_with(&text, "fragments (FX="),
        "fragments (FX=GENEA::GENEB): 2"
    );
    assert_eq!(line_with(&text, "evidence reads:"), "evidence reads: 2");
    assert_eq!(
        line_with(&text, "  reads with no"),
        "  reads with no GENEA/GENEB k-mers (mates etc.): 0"
    );
    assert_eq!(
        line_with(&text, "spanning reads"),
        "spanning reads (k-mers from both genes): 1"
    );
    assert!(text.contains("junction-like): 1\n"));
    assert!(text.contains("homology-like): 0\n"));
    assert!(text.contains("coherent fragments (>=1 coherent read): 1 / 2\n"));
    assert!(text.contains("median anchor k-mers per spanning read: GENEA=26  GENEB=26\n"));
    assert!(
        line_with(&text, "verdict:").contains("100% of spanning reads show disjoint A→B blocks")
    );
    assert!(line_with(&text, "verdict:").contains("REAL junction"));
    // The 26/26 read ties; the A-only read is an A vote.
    assert!(text.contains("tie (GENEA==GENEB) reads (n=1):"));
    assert!(text.contains("GENEA-voting reads (n=1):"));
    assert!(!text.contains("GENEB-voting"));
    assert!(text.contains("chr1:160-160"));
    assert!(text.contains("== Per-read k-mer layout written to"));

    let rows: Vec<Vec<String>> = std::fs::read_to_string(&tsv)
        .unwrap()
        .lines()
        .map(|l| l.split('\t').map(str::to_string).collect())
        .collect();
    assert_eq!(
        rows[0].join("\t"),
        "qname\tchrom\tpos\tmapq\ta_count\tb_count\tspanning\tcoherent\tlayout_5to3"
    );
    // Windows 26..=39 straddle the junction and match neither gene exactly; the edit-distance-1
    // rescue may mark one as a lowercase a or b, never as a capital.
    let layout = rows[1][8].as_str();
    assert_eq!(layout.len(), 66);
    assert_eq!(&layout[..26], "A".repeat(26));
    assert_eq!(&layout[40..], "B".repeat(26));
    assert!(
        layout[26..40].chars().all(|c| matches!(c, '.' | 'a' | 'b')),
        "{layout}"
    );
    assert!(layout[26..40].matches('.').count() >= 12, "{layout}");
    assert_eq!(
        rows[1][..8],
        ["j1", "chr1", "160", "60", "26", "26", "true", "true"]
    );
    assert_eq!(rows[2][0], "m1");
    assert_eq!((rows[2][4].as_str(), rows[2][5].as_str()), ("46", "0"));
    assert_eq!(
        (rows[2][6].as_str(), rows[2][7].as_str()),
        ("false", "false")
    );
}

#[test]
fn interleaved_blocks_read_as_a_homology_artifact() {
    let g = Genome::new();
    let idx = g.index(K as u8);
    let read = interleaved(&g);
    let bam = evidence(&g, &[tagged(Rec::mapped("h1", 100, &read), FX)]);
    let text = diagnose(&idx, &bam, &g.path("out.txt"), &[]).unwrap();
    assert!(text.contains("coherent fragments (>=1 coherent read): 0 / 1\n"));
    let v = line_with(&text, "verdict:");
    assert!(v.contains("0% of spanning reads are coherent"), "{v}");
    assert!(v.contains("HOMOLOGY/PARALOG artifact"), "{text}");
    assert!(!v.contains("weakly anchored"), "{v}");
}

#[test]
fn a_thinly_anchored_side_is_called_out_and_min_anchor_decides_coherence() {
    let g = Genome::new();
    let idx = g.index(K as u8);
    // 60 bases of A then 16 of B: 46 A windows, 2 B windows. The B stretch starts where neither
    // junction base repeats its neighbour across the join, so no window straddling it matches.
    let b0 = (700..800)
        .find(|&i| {
            g.seq.as_bytes()[i - 1] != g.seq.as_bytes()[179]
                && g.seq.as_bytes()[i] != g.seq.as_bytes()[180]
        })
        .unwrap();
    let read = format!("{}{}", g.at(120, 180), g.at(b0, b0 + 16));
    let bam = evidence(&g, &[tagged(Rec::mapped("w1", 120, &read), FX)]);
    let text = diagnose(&idx, &bam, &g.path("out.txt"), &[]).unwrap();
    let v = line_with(&text, "verdict:");
    assert!(
        v.contains("one side is weakly anchored (median GENEA=46, GENEB=2)"),
        "{text}"
    );
    let text2 = diagnose(&idx, &bam, &g.path("out2.txt"), &["--min-anchor", "2"]).unwrap();
    assert!(
        line_with(&text2, "verdict:").contains("REAL junction"),
        "{text2}"
    );
    assert!(text2.contains("min_anchor=2"));
}

#[test]
fn half_coherent_spanning_reads_are_mixed() {
    let g = Genome::new();
    let idx = g.index(K as u8);
    let j = junction(&g);
    let i = interleaved(&g);
    let bam = evidence(
        &g,
        &[
            tagged(Rec::mapped("i1", 100, &i), FX),
            tagged(Rec::mapped("j1", 160, &j), FX),
        ],
    );
    let text = diagnose(&idx, &bam, &g.path("out.txt"), &[]).unwrap();
    let v = line_with(&text, "verdict:");
    assert!(v.contains("50% of spanning reads are coherent"), "{v}");
    assert!(v.contains("MIXED"), "{text}");
}

#[test]
fn without_spanning_reads_the_verdict_says_mate_based_and_unmapped_reads_are_grouped() {
    let g = Genome::new();
    let idx = g.index(K as u8);
    let a = g.at(200, 260);
    let b = g.at(800, 860);
    let junk = dna(77, 60);
    let bam = evidence(
        &g,
        &[
            tagged(Rec::mapped("a1", 200, &a), FX),
            tagged(Rec::mapped("b1", 800, &b), FX),
            tagged(Rec::unmapped("u1", &junk), FX),
        ],
    );
    let tsv = g.path("rows.tsv");
    let text = diagnose(
        &idx,
        &bam,
        &g.path("out.txt"),
        &["--per-read-output", s(&tsv)],
    )
    .unwrap();
    assert!(line_with(&text, "verdict:").contains("no spanning reads"));
    assert!(text.contains("GENEA-voting reads (n=1):"));
    assert!(text.contains("GENEB-voting reads (n=1):"));
    assert!(text.contains("no k-mer hits reads (n=1):"));
    assert!(text.contains("  unmapped"));
    assert!(text.contains("reads with no GENEA/GENEB k-mers (mates etc.): 1"));
    let rows = std::fs::read_to_string(&tsv).unwrap();
    let un = rows.lines().find(|l| l.starts_with("u1\t")).unwrap();
    assert!(
        un.starts_with("u1\tunmapped\tNA\t0\t0\t0\tfalse\tfalse\t"),
        "{un}"
    );
}

#[test]
fn only_reads_tagged_with_exactly_the_pair_count_in_either_order() {
    let g = Genome::new();
    let idx = g.index(K as u8);
    let a1 = g.at(200, 260);
    let a2 = g.at(210, 270);
    let a3 = g.at(220, 280);
    let a4 = g.at(230, 290);
    let bam = evidence(
        &g,
        &[
            tagged(Rec::mapped("rev", 200, &a1), "GENEB::GENEA"),
            tagged(Rec::mapped("other", 210, &a2), "GENEA::GENEC"),
            Rec::mapped("untagged", 220, &a3),
            tagged(Rec::mapped("same", 230, &a4), "GENEA::GENEA"),
        ],
    );
    let text = diagnose(&idx, &bam, &g.path("out.txt"), &[]).unwrap();
    assert!(text.contains("evidence reads: 1\n"));
    assert!(text.contains("fragments (FX=GENEA::GENEB): 1\n"));
}

#[test]
fn no_matching_reads_is_an_error_that_counts_the_records_checked() {
    let g = Genome::new();
    let idx = g.index(K as u8);
    let a1 = g.at(200, 260);
    let a2 = g.at(210, 270);
    let bam = evidence(
        &g,
        &[
            tagged(Rec::mapped("other", 200, &a1), "GENEA::GENEC"),
            Rec::mapped("untagged", 210, &a2),
        ],
    );
    let err = diagnose(&idx, &bam, &g.path("out.txt"), &[]).unwrap_err();
    let msg = err.to_string();
    assert!(
        msg.contains("are tagged FX:Z for the pair GENEA::GENEB"),
        "{msg}"
    );
    assert!(msg.contains("checked 2 records"), "{msg}");
    assert!(!g.path("out.txt").exists());
}

#[test]
fn the_default_report_shows_the_first_fifteen_reads_and_the_per_read_file_all() {
    let g = Genome::new();
    let idx = g.index(K as u8);
    let seq = g.at(200, 260);
    let names: Vec<String> = (0..17).map(|i| format!("r{i:02}")).collect();
    let recs: Vec<Rec> = names
        .iter()
        .enumerate()
        .map(|(i, n)| tagged(Rec::mapped(n, 100 + i as i64, &seq), FX))
        .collect();
    let bam = evidence(&g, &recs);
    let text = diagnose(&idx, &bam, &g.path("out.txt"), &[]).unwrap();
    assert!(text.contains("first 15 reads; --per-read-output for all"));
    assert!(text.contains("layout_5to3 legend:"));
    let after = text.split("qname\tchrom").nth(1).unwrap();
    assert_eq!(
        after
            .lines()
            .skip(1)
            .filter(|l| l.contains("\tchr1\t"))
            .count(),
        15
    );
    assert!(text.contains("r14\t") && !text.contains("r15\t"));

    let tsv = g.path("all.tsv");
    let text = diagnose(
        &idx,
        &bam,
        &g.path("out2.txt"),
        &["--per-read-output", s(&tsv)],
    )
    .unwrap();
    assert!(!text.contains("layout_5to3 legend"));
    assert_eq!(std::fs::read_to_string(&tsv).unwrap().lines().count(), 18);
}

/// A genome in which gene B holds a copy of a 15-base stretch of gene A with one substitution.
fn near_copy() -> (Genome, String, String) {
    let dir = tempfile::tempdir().unwrap();
    let ga = dna(31, 100);
    let a_region = ga[40..55].to_string();
    let mut b_region: Vec<u8> = a_region.bytes().collect();
    b_region[7] = if b_region[7] == b'A' { b'C' } else { b'A' };
    let b_region = String::from_utf8(b_region).unwrap();
    let gb = format!("{}{}{}", dna(32, 30), b_region, dna(33, 55));
    let seq = format!("{}{}{}{}{}", dna(34, 50), ga, dna(35, 50), gb, dna(36, 50));
    let fasta = dir.path().join("ref.fa");
    write_fasta(&fasta, &[("chr1", &seq)]);
    let gtf = dir.path().join("genes.gtf");
    write_gtf(
        &gtf,
        &[("chr1", "GENEA", 51, 150), ("chr1", "GENEB", 201, 300)],
    );
    // The read: A[25..70] with the substituted base, so it holds B's copy of the stretch.
    let mut read: Vec<u8> = ga[25..70].bytes().collect();
    read[22] = b_region.as_bytes()[7];
    let read = String::from_utf8(read).unwrap();
    (
        Genome {
            dir,
            fasta,
            gtf,
            seq,
        },
        read,
        a_region + "|" + &b_region,
    )
}

#[test]
fn a_minority_kmer_one_substitution_from_the_other_gene_is_listed_as_suspicious() {
    let (g, read, regions) = near_copy();
    let (a_region, b_region) = regions.split_once('|').unwrap();
    let idx = g.index(K as u8);
    let bam = evidence(
        &g,
        &[
            tagged(Rec::mapped("x1", 75, &read), FX),
            tagged(Rec::mapped("x2", 76, &read), FX),
        ],
    );
    let text = diagnose(&idx, &bam, &g.path("out.txt"), &[]).unwrap();
    // Reference: a read window votes for a gene when its canonical k-mer is in that gene's index
    // set, which holds every k-mer of the gene except those the other gene shares.
    let ka = first_occurrences(&g.seq[50..150], K);
    let kb = first_occurrences(&g.seq[200..300], K);
    let mut b_hits: Vec<String> = Vec::new();
    let mut total_a = 0;
    for i in 0..=read.len() - K {
        let c = canonical(&read[i..i + K]);
        if kb.contains_key(&c) && !ka.contains_key(&c) {
            b_hits.push(c);
        } else if ka.contains_key(&c) && !kb.contains_key(&c) {
            total_a += 1;
        }
    }
    assert!(b_hits.contains(&canonical(b_region)));
    let head = format!(
        "== Suspicious GENEB k-mers (minority side: {} vs {} total k-mer hits) ==",
        2 * b_hits.len(),
        2 * total_a
    );
    assert!(text.contains(&head), "{head}\n{text}");
    assert!(text.contains("kmer_seq\tn_reads\t1edit_from_other\tref_copies\n"));
    let rows: Vec<&str> = text
        .lines()
        .skip_while(|l| !l.starts_with("kmer_seq\tn_reads"))
        .skip(1)
        .take_while(|l| !l.is_empty())
        .collect();
    assert_eq!(rows.len(), b_hits.len());
    // The substituted stretch's own window is one substitution from gene A's original k-mer.
    let row = format!(
        "{}\t2\tyes:{}\tNA",
        canonical(b_region),
        canonical(a_region)
    );
    assert!(rows.contains(&row.as_str()), "missing {row:?} in {rows:?}");
    for r in rows {
        assert!(r.contains("\t2\tyes:") && r.ends_with("\tNA"), "{r}");
    }
}

#[test]
fn genome_copy_counts_appear_when_the_index_recorded_them() {
    let (g, read, regions) = near_copy();
    let (_, b_region) = regions.split_once('|').unwrap();
    let out = g.path("idx_unique.duckdb");
    let a: crate::cli::BuildFusionIndexArgs = parse(&[
        "--gene-annotation",
        s(&g.gtf),
        "--fasta",
        s(&g.fasta),
        "--kmer-size",
        "15",
        "--min-gene-kmers",
        "1",
        "--check-genome-uniqueness",
        "--threads",
        "2",
        "--output",
        s(&out),
    ]);
    crate::build_fusion_index::build_fusion_index(&a).unwrap();
    let bam = evidence(&g, &[tagged(Rec::mapped("x1", 75, &read), FX)]);
    let text = diagnose(&out, &bam, &g.path("out.txt"), &[]).unwrap();
    let row = format!("{}\t1\t", canonical(b_region));
    let line = text.lines().find(|l| l.starts_with(&row)).unwrap();
    assert!(line.ends_with("\t1"), "{line}");
}

#[test]
fn a_gene_absent_from_the_index_is_named() {
    let g = Genome::new();
    let idx = g.index(K as u8);
    let a1 = g.at(200, 260);
    let bam = evidence(&g, &[tagged(Rec::mapped("a", 200, &a1), FX)]);
    let a: DiagnoseFusionArgs = parse(&[
        "--reads",
        s(&bam),
        "--index",
        s(&idx),
        "--gene-a",
        "GENEA",
        "--gene-b",
        "NOGENE",
        "--kmer-size",
        "15",
    ]);
    let err = crate::diagnose_fusion::diagnose_fusion(&a).unwrap_err();
    assert!(err
        .to_string()
        .contains("gene 'NOGENE' is not present in the index"));
}

#[test]
fn kmer_size_and_index_mismatches_are_refused() {
    let g = Genome::new();
    let idx = g.index(K as u8);
    let a1 = g.at(200, 260);
    let bam = evidence(&g, &[tagged(Rec::mapped("a", 200, &a1), FX)]);
    for k in ["0", "32"] {
        let a: DiagnoseFusionArgs = parse(&[
            "--reads",
            s(&bam),
            "--index",
            s(&idx),
            "--gene-a",
            "GENEA",
            "--gene-b",
            "GENEB",
            "--kmer-size",
            k,
        ]);
        let err = crate::diagnose_fusion::diagnose_fusion(&a).unwrap_err();
        assert!(err
            .to_string()
            .contains("kmer-size must be between 1 and 31"));
    }
    let err = diagnose(&idx, &bam, &g.path("o.txt"), &["--kmer-size", "11"]).unwrap_err();
    assert!(format!("{err:#}").contains("does not match the index"));
}

#[test]
fn a_truncated_evidence_bam_is_refused() {
    let g = Genome::new();
    let idx = g.index(K as u8);
    let a1 = g.at(200, 260);
    let bam = evidence(&g, &[tagged(Rec::mapped("a", 200, &a1), FX)]);
    let bytes = std::fs::read(&bam).unwrap();
    let cut = g.path("cut.bam");
    std::fs::write(&cut, &bytes[..bytes.len() - 28]).unwrap();
    let err = diagnose(&idx, &cut, &g.path("o.txt"), &[]).unwrap_err();
    assert!(err.to_string().contains("--reads") && err.to_string().contains("truncated"));
}
