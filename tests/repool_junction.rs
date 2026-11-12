//! A repool split must not remove a pair's junction (audit A13).
//!
//! Repooling replaces a junction contig with whatever its two sides re-assemble. When the
//! junction is carried by only two split fragments and one of them is mismatch-dense away from
//! the junction, the split puts the two in different pools; neither pool has enough observations
//! to re-assemble the junction, and the pair used to read `nocontig` with nothing to say a split
//! caused it. The split is now refused, the original contig kept, and `splits_lost_junction`
//! counted.
//!
//! The fixture is synthetic: GENEA (chr1, +) :: GENEB (chr2, +), unaligned paired reads, the
//! defaults (repooling on) under the default inputs.

#[allow(dead_code)]
mod common;

use common::{assert_kintsugi_success, run_kintsugi};
use std::path::Path;
use tempfile::TempDir;

fn gen_seq(seed: u64, n: usize) -> Vec<u8> {
    let mut x = seed | 1;
    let mut s = Vec::with_capacity(n);
    for _ in 0..n {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        s.push(b"ACGT"[(x & 3) as usize]);
    }
    s
}

fn rc(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            _ => b'A',
        })
        .collect()
}

fn sub(b: u8) -> u8 {
    match b {
        b'A' => b'G',
        b'G' => b'T',
        b'T' => b'C',
        _ => b'A',
    }
}

/// Builds the fixture and runs `fusions` at the defaults. Returns the GENEA::GENEB calls
/// row's filter and the run log (stdout and stderr; it carries the repool info line).
///
/// The fusion molecule is A[900..1500] + B[1000..1600], junction at 600. `n_clean + n_noisy`
/// split fragments have R1 crossing the junction (at least 45 bp each side) and R2 in GENEB; a
/// noisy one carries `nerr` substitutions at R2's sequenced 3' tail, away from the junction, or
/// half of them in R1's GENEA part with `mate_split`. `n_disc` discordant pairs have R1 wholly
/// in GENEA and R2 wholly in GENEB.
fn run(
    dir: &Path,
    n_clean: usize,
    n_noisy: usize,
    nerr: usize,
    n_disc: usize,
    mate_split: bool,
) -> (String, String) {
    let (filter, log, _) = run_with(dir, n_clean, n_noisy, nerr, n_disc, mate_split, None);
    (filter, log)
}

/// [`run`], plus `other`: `(n, a_end, b_start)` adds `n` split fragments of a SECOND junction of
/// the pair, GENEA up to `a_end` (exclusive) fused to GENEB from `b_start`, laid out as the first
/// junction's clean split fragments are. Also returns the run's qc.json.
fn run_with(
    dir: &Path,
    n_clean: usize,
    n_noisy: usize,
    nerr: usize,
    n_disc: usize,
    mate_split: bool,
    other: Option<(usize, usize, usize)>,
) -> (String, String, serde_json::Value) {
    use rust_htslib::bam;
    const CL: usize = 8000;
    const J: usize = 600;
    const RL: usize = 150;
    let chr1 = gen_seq(4101, CL);
    let chr2 = gen_seq(4103, CL);
    let (a, b) = (&chr1[2000..5000], &chr2[2000..5000]);
    let m: Vec<u8> = [&a[900..1500], &b[1000..1600]].concat();

    let fa = dir.join("ref.fa");
    let mut fasta = String::new();
    for (name, seq) in [("chr1", &chr1), ("chr2", &chr2)] {
        fasta.push_str(&format!(">{name}\n{}\n", String::from_utf8_lossy(seq)));
    }
    std::fs::write(&fa, &fasta).unwrap();
    // One sequence line per contig: offset of chr1's bases is 6, chr2's after chr1's line.
    let off2 = 6 + CL + 1 + 6;
    std::fs::write(
        dir.join("ref.fa.fai"),
        format!(
            "chr1\t{CL}\t6\t{CL}\t{}\nchr2\t{CL}\t{off2}\t{CL}\t{}\n",
            CL + 1,
            CL + 1
        ),
    )
    .unwrap();
    let gtf = dir.join("genes.gtf");
    std::fs::write(
        &gtf,
        "chr1\tt\tgene\t2001\t5000\t.\t+\t.\tgene_name \"GENEA\";\n\
         chr2\tt\tgene\t2001\t5000\t.\t+\t.\tgene_name \"GENEB\";\n",
    )
    .unwrap();

    let umis: Vec<String> = {
        let mut v = Vec::new();
        for x in b"ACGT" {
            for y in b"ACGT" {
                for z in b"ACGT" {
                    v.push(String::from_utf8(vec![*x, *y, *z]).unwrap());
                }
            }
        }
        v
    };
    let mut frags: Vec<(String, Vec<u8>, Vec<u8>, String)> = Vec::new();
    let n_split = n_clean + n_noisy;
    for (i, umi) in umis.iter().enumerate().take(n_split) {
        let s = if n_split > 1 {
            J - (45 + (60 * i) / (n_split - 1))
        } else {
            J - 75
        };
        let l = 360 + 7 * i;
        let mut r1 = m[s..s + RL].to_vec();
        let mut r2_fwd = m[s + l - RL..s + l].to_vec();
        let noisy = i >= n_clean;
        if noisy {
            let mut rest = nerr;
            if mate_split {
                let h1 = nerr / 2;
                for e in 0..h1 {
                    let p = 3 + 4 * e;
                    assert!(p < (J - s) - 30);
                    r1[p] = sub(r1[p]);
                }
                rest = nerr - h1;
            }
            for e in 0..rest {
                let p = 3 + 5 * e;
                r2_fwd[p] = sub(r2_fwd[p]);
            }
        }
        let tag = if noisy { "n" } else { "c" };
        frags.push((
            format!("split_{tag}{i}"),
            r1,
            rc(&r2_fwd),
            format!("{umi}+CCA"),
        ));
    }
    for d in 0..n_disc {
        let e1 = J - 5 - 3 * d;
        let b2 = J + 5 + 4 * d;
        frags.push((
            format!("disc{d}"),
            m[e1 - RL..e1].to_vec(),
            rc(&m[b2..b2 + RL]),
            format!("{}+GGT", umis[20 + d]),
        ));
    }

    if let Some((n, a_end, b_start)) = other {
        let m2: Vec<u8> = [&a[a_end - J..a_end], &b[b_start..b_start + J]].concat();
        for i in 0..n {
            let s = J - (45 + (60 * i) / n.max(2));
            let l = 360 + 7 * i;
            frags.push((
                format!("other{i}"),
                m2[s..s + RL].to_vec(),
                rc(&m2[s + l - RL..s + l]),
                format!("{}+TTG", umis[40 + i]),
            ));
        }
    }

    let mut header = bam::Header::new();
    for name in ["chr1", "chr2"] {
        let mut sq = bam::header::HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", name);
        sq.push_tag(b"LN", CL as i64);
        header.push_record(&sq);
    }
    let mut rg = bam::header::HeaderRecord::new(b"RG");
    rg.push_tag(b"ID", "rg1");
    rg.push_tag(b"SM", "SYNTH");
    header.push_record(&rg);
    let bam_path = dir.join("r.bam");
    {
        let mut w = bam::Writer::from_path(&bam_path, &header, bam::Format::Bam).unwrap();
        for (name, r1, r2, umi) in &frags {
            for (mate, seq) in [(0x40u16, r1), (0x80u16, r2)] {
                let mut rec = bam::record::Record::new();
                rec.set(name.as_bytes(), None, seq, &vec![37u8; seq.len()]);
                rec.set_tid(-1);
                rec.set_pos(-1);
                rec.set_mtid(-1);
                rec.set_mpos(-1);
                rec.set_flags(0x1 | 0x4 | 0x8 | mate);
                rec.push_aux(b"RX", bam::record::Aux::String(umi)).unwrap();
                rec.push_aux(b"RG", bam::record::Aux::String("rg1"))
                    .unwrap();
                w.write(&rec).unwrap();
            }
        }
    }

    let (index, refk, refp) = (
        dir.join("idx.duckdb"),
        dir.join("ref.duckdb"),
        dir.join("ref.positions.duckdb"),
    );
    let s = |p: &Path| p.to_str().unwrap().to_string();
    assert_kintsugi_success(&[
        "build-fusion-index",
        "--gene-annotation",
        &s(&gtf),
        "--fasta",
        &s(&fa),
        "--min-gene-kmers",
        "1",
        "--check-genome-uniqueness",
        "--max-genome-copies",
        "1",
        "--edit-distance-filter",
        "1",
        "--output",
        &s(&index),
    ]);
    assert_kintsugi_success(&[
        "build-reference-kmers",
        "--fasta",
        &s(&fa),
        "--output",
        &s(&refk),
        "--bits-per-kmer",
        "16",
    ]);
    assert_kintsugi_success(&[
        "build-reference-positions",
        "--fasta",
        &s(&fa),
        "--output",
        &s(&refp),
        "--sample-mod",
        "1",
    ]);

    // The defaults: no calling flag is set, so repooling runs at its default seeds.
    let tsv = dir.join("calls.tsv");
    let qc = dir.join("qc.json");
    let out = run_kintsugi(&[
        "fusions",
        // stride-1 fixture sidecar, which the identity gate (on by default) refuses: common::PINNED
        "--require-artifact-fingerprints",
        "false",
        "--bam",
        &s(&bam_path),
        "--index",
        &s(&index),
        "--reference-kmers",
        &s(&refk),
        "--reference-positions",
        &s(&refp),
        "--reference",
        &s(&fa),
        "--sample-id",
        "SYNTH",
        "--output",
        &s(&dir.join("calls.parquet")),
        "--tsv-output",
        &s(&tsv),
        "--fusion-qc-output",
        &s(&qc),
    ]);
    // The run log (tracing) goes to stdout; keep both streams.
    let log = format!(
        "{}{}",
        String::from_utf8_lossy(&out.stdout),
        String::from_utf8_lossy(&out.stderr)
    );
    assert!(out.status.success(), "fusions failed:\n{log}");
    let text = std::fs::read_to_string(&tsv).unwrap();
    let hdr: Vec<&str> = text.lines().next().unwrap().split('\t').collect();
    let fi = hdr.iter().position(|c| *c == "filter").unwrap();
    let filter = text
        .lines()
        .skip(1)
        .map(|l| l.split('\t').collect::<Vec<_>>())
        .find(|r| (r[1] == "GENEA" && r[2] == "GENEB") || (r[1] == "GENEB" && r[2] == "GENEA"))
        .map(|r| r[fi].to_string())
        .unwrap_or_else(|| "absent".to_string());
    let qc: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(&qc).unwrap()).unwrap();
    (filter, log, qc)
}

fn counter(log: &str, key: &str) -> Option<usize> {
    let at = log.find(&format!("{key}="))? + key.len() + 1;
    log[at..]
        .chars()
        .take_while(|c| c.is_ascii_digit())
        .collect::<String>()
        .parse()
        .ok()
}

/// The audit's case: two split fragments, one with 8 substitutions in R2's tail. The split
/// separates them, neither side re-assembles the junction, and the split must be refused.
#[test]
fn a_split_that_would_lose_the_junction_is_refused() {
    for mate_split in [false, true] {
        let dir = TempDir::new().unwrap();
        let (filter, log) = run(dir.path(), 1, 1, 8, 8, mate_split);
        assert_eq!(
            filter, "PASS",
            "the junction contig was lost to a repool split (mate_split={mate_split})"
        );
        assert_eq!(
            counter(&log, "splits_lost_junction"),
            Some(1),
            "the refused split is counted (mate_split={mate_split})"
        );
    }
}

/// Controls: a third split fragment lets the clean side re-assemble the junction (the split is
/// allowed), and 7 substitutions do not seed a split at all. Both call PASS and count nothing.
#[test]
fn splits_that_keep_a_junction_are_unaffected() {
    for (n_clean, nerr) in [(2usize, 8usize), (1, 7)] {
        let dir = TempDir::new().unwrap();
        let (filter, log) = run(dir.path(), n_clean, 1, nerr, 8, false);
        assert_eq!(filter, "PASS", "n_clean={n_clean} nerr={nerr}");
        assert_eq!(
            counter(&log, "splits_lost_junction"),
            Some(0),
            "n_clean={n_clean} nerr={nerr}"
        );
    }
}

/// The disclosure the decided rule needs (Mark, 2026-10-12): a split is allowed when ANY side
/// rebuilds a junction contig, so a split whose sides rebuild only a DIFFERENT junction replaces
/// the original junction with another. Such splits are counted (`splits_other_junction_only`,
/// log and qc.json), never refused.
///
/// The audit's two split fragments of the junction (one clean, one with 8 substitutions in R2's
/// tail) plus two split fragments of a second junction of the pair, GENEA up to 1450 fused to
/// GENEB from 1050, whose GENEA part overlaps the first junction contig's GENEA arm and whose
/// GENEB part overlaps its GENEB arm, so both place on it and are mismatch-dense there. The first
/// junction contig's split rebuilds no contig carrying its junction-spanning k-mers on either
/// side, but the orphan side rebuilds the second junction: allowed, counted 1. And qc.json
/// carries both counts whenever repooling ran, 0 included: the audit's case alone is a refused
/// split (`splits_lost_junction` 1); the clean-split control writes both keys as 0.
#[test]
fn a_split_that_rebuilds_only_another_junction_is_counted() {
    let dir = TempDir::new().unwrap();
    let (_, log, qc) = run_with(dir.path(), 1, 1, 8, 8, false, Some((2, 1450, 1050)));
    assert_eq!(
        counter(&log, "splits_other_junction_only"),
        Some(1),
        "{log}"
    );
    assert_eq!(counter(&log, "splits_lost_junction"), Some(0), "{log}");
    assert_eq!(qc["splits_other_junction_only"], 1, "{qc}");
    assert_eq!(qc["splits_lost_junction"], 0, "{qc}");
    assert!(
        log.lines()
            .any(|l| l.contains("WARN") && l.contains("rebuilt only a junction other")),
        "{log}"
    );

    let dir = TempDir::new().unwrap();
    let (filter, log, qc) = run_with(dir.path(), 1, 1, 8, 8, false, None);
    assert_eq!(filter, "PASS");
    assert_eq!(
        counter(&log, "splits_other_junction_only"),
        Some(0),
        "{log}"
    );
    assert_eq!(qc["splits_lost_junction"], 1, "{qc}");
    assert_eq!(qc["splits_other_junction_only"], 0, "{qc}");

    let dir = TempDir::new().unwrap();
    let (filter, log, qc) = run_with(dir.path(), 2, 1, 8, 8, false, None);
    assert_eq!(filter, "PASS");
    assert_eq!(
        counter(&log, "splits_other_junction_only"),
        Some(0),
        "{log}"
    );
    assert_eq!(qc["splits_lost_junction"], 0, "{qc}");
    assert_eq!(qc["splits_other_junction_only"], 0, "{qc}");
}
