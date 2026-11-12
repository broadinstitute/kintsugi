//! `kintsugi experimental sv` on a synthetic genome: one annotated gene carrying a 60 bp in-frame
//! duplication, a 30 bp deletion, a 10 bp non-templated insertion, a deletion-insertion, a
//! homopolymer +2 and a single-molecule duplication, each at allele fraction 0.2. Reads are
//! 150 bp of sequence only (every record unmapped), alternate molecules reverse-complemented.
//! Each event must come out with its exact coordinates, class and call.

#[allow(dead_code)]
mod common;

use rust_htslib::bam;
use std::collections::HashMap;
use std::path::{Path, PathBuf};
use tempfile::TempDir;

fn gen_seq(seed: u64, n: usize) -> Vec<u8> {
    let mut x = seed | 1;
    (0..n)
        .map(|_| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            b"ACGT"[(x & 3) as usize]
        })
        .collect()
}

fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            o => *o,
        })
        .collect()
}

const LEAD: usize = 2_000; // chr1 bases before the gene
const GENE_LEN: usize = 4_000;
const READ: usize = 150;

/// The planted events, in gene coordinates (0-based). Each helper returns (alt haplotype window,
/// offset of the junction in it) so reads can be tiled across the junction.
struct Planted {
    alt: Vec<u8>,
    junction: usize,
    molecules: usize,
}

/// First offset at or after `from` where `ok` holds.
fn first(from: usize, ok: impl Fn(usize) -> bool) -> usize {
    (from..from + 200).find(|&i| ok(i)).unwrap()
}

struct Fixture {
    index: PathBuf,
    filter: PathBuf,
    fasta: PathBuf,
    annot: PathBuf,
    bam: PathBuf,
    /// name -> expected (a1, b1, ins_seq, sv_len), 1-based genomic
    expect: HashMap<&'static str, (i64, i64, String, i64)>,
}

fn build(dir: &Path) -> Fixture {
    let mut g = gen_seq(401, GENE_LEN);
    // a homopolymer A9 with non-A flanks, for the repeat-expansion case
    let h = 2_300;
    g[h - 1] = b'C';
    for b in &mut g[h..h + 9] {
        *b = b'A';
    }
    g[h + 9] = b'G';
    let chr1: Vec<u8> = [gen_seq(403, LEAD), g.clone(), gen_seq(405, 3_000)].concat();
    let gp = |i: usize| (LEAD + i) as i64; // gene offset -> 0-based genomic

    let mut planted = Vec::new();
    let mut expect = HashMap::new();
    // DUP of [s, s+60): alt = g[..s+60] + g[s..]; no microhomology at either side of the join.
    let s = first(400, |s| g[s] != g[s + 60] && g[s - 1] != g[s + 59]);
    let alt = [&g[s + 60 - 200..s + 60], &g[s..s + 200]].concat();
    planted.push(Planted {
        alt,
        junction: 200,
        molecules: 20,
    });
    expect.insert("dup60", (gp(s) + 1, gp(s + 59) + 1, String::new(), 60));
    // DEL of [s, s+30)
    let s = first(900, |s| g[s] != g[s + 30] && g[s - 1] != g[s + 29]);
    let alt = [&g[s - 200..s], &g[s + 30..s + 230]].concat();
    planted.push(Planted {
        alt,
        junction: 200,
        molecules: 20,
    });
    expect.insert("del30", (gp(s + 30) + 1, gp(s - 1) + 1, String::new(), 30));
    // INS of 10 non-templated bases before g[s]
    let ins = b"TTAGCCGTAA".to_vec();
    let s = first(1_400, |s| g[s] != ins[0] && g[s - 1] != ins[9]);
    let alt = [&g[s - 200..s], &ins[..], &g[s..s + 200]].concat();
    planted.push(Planted {
        alt,
        junction: 200,
        molecules: 20,
    });
    expect.insert(
        "ins10",
        (
            gp(s) + 1,
            gp(s - 1) + 1,
            String::from_utf8(ins.clone()).unwrap(),
            10,
        ),
    );
    // deletion of [s, s+20) with 5 inserted bases
    let di = b"GGATC".to_vec();
    let s = first(1_900, |s| {
        g[s] != di[0] && g[s + 20] != di[0] && g[s - 1] != di[4] && g[s + 19] != di[4]
    });
    let alt = [&g[s - 200..s], &di[..], &g[s + 20..s + 220]].concat();
    planted.push(Planted {
        alt,
        junction: 200,
        molecules: 20,
    });
    expect.insert(
        "delins",
        (
            gp(s + 20) + 1,
            gp(s - 1) + 1,
            String::from_utf8(di.clone()).unwrap(),
            20,
        ),
    );
    // homopolymer A9 -> A11
    let alt = [&g[h - 200..h + 9], b"AA", &g[h + 9..h + 200]].concat();
    planted.push(Planted {
        alt,
        junction: 209,
        molecules: 12,
    });
    // a 40 bp duplication seen in one molecule
    let s = first(3_000, |s| g[s] != g[s + 40] && g[s - 1] != g[s + 39]);
    let alt = [&g[s + 40 - 200..s + 40], &g[s..s + 200]].concat();
    planted.push(Planted {
        alt,
        junction: 200,
        molecules: 1,
    });
    expect.insert("single", (gp(s) + 1, gp(s + 39) + 1, String::new(), 40));

    let fasta = dir.join("ref.fa");
    {
        let mut body = String::from(">chr1\n");
        for chunk in chr1.chunks(60) {
            body.push_str(std::str::from_utf8(chunk).unwrap());
            body.push('\n');
        }
        std::fs::write(&fasta, body).unwrap();
        std::fs::write(
            dir.join("ref.fa.fai"),
            format!("chr1\t{}\t6\t60\t61\n", chr1.len()),
        )
        .unwrap();
    }
    let (tx0, tx1) = (LEAD, LEAD + GENE_LEN);
    let gtf = dir.join("genes.gtf");
    std::fs::write(
        &gtf,
        format!(
            "chr1\tt\tgene\t{}\t{}\t.\t+\t.\tgene_name \"GENEA\";\n",
            tx0 + 1,
            tx1
        ),
    )
    .unwrap();
    // One transcript: a single exon over the whole gene, CDS inside it (0-based, UCSC style).
    let annot = dir.join("refseq.txt");
    std::fs::write(
        &annot,
        format!(
            "0\tNM_000001.1\tchr1\t+\t{tx0}\t{tx1}\t{}\t{}\t1\t{tx0},\t{tx1},\t0\tGENEA\tcmpl\tcmpl\t0,\n",
            tx0 + 100,
            tx1 - 100
        ),
    )
    .unwrap();

    // Reads: every record unmapped, sequence only. Each molecule is one read of READ bases whose
    // start tiles the junction (flanks >= 30); four reference molecules per alt one, from the
    // same windows of the reference.
    let bam_path = dir.join("reads.bam");
    {
        let mut header = bam::Header::new();
        header.push_comment(b"synthetic, unaligned");
        let mut w = bam::Writer::from_path(&bam_path, &header, bam::Format::Bam).unwrap();
        let mut n = 0usize;
        let mut write = |seq: &[u8], w: &mut bam::Writer| {
            n += 1;
            let s = if n.is_multiple_of(2) {
                revcomp(seq)
            } else {
                seq.to_vec()
            };
            let mut r = bam::Record::new();
            let q = vec![37u8; s.len()];
            r.set(format!("m{n}").as_bytes(), None, &s, &q);
            r.set_flags(0x4);
            r.set_tid(-1);
            r.set_pos(-1);
            r.set_mtid(-1);
            r.set_mpos(-1);
            w.write(&r).unwrap();
        };
        for p in &planted {
            for m in 0..p.molecules {
                let start = p.junction - 120 + (m * 90 / p.molecules.max(1));
                write(&p.alt[start..start + READ], &mut w);
            }
        }
        for (i, off) in [300usize, 800, 1_300, 1_800, 2_200, 2_900]
            .iter()
            .enumerate()
        {
            for m in 0..80 {
                let start = off + (m * 5) % 250 + i;
                write(&g[start..start + READ], &mut w);
            }
        }
    }

    let index = dir.join("idx.duckdb");
    common::assert_kintsugi_success(&[
        "build-fusion-index",
        "--gene-annotation",
        gtf.to_str().unwrap(),
        "--fasta",
        fasta.to_str().unwrap(),
        "--min-gene-kmers",
        "1",
        "--check-genome-uniqueness",
        "--max-genome-copies",
        "1",
        "--output",
        index.to_str().unwrap(),
    ]);
    // The reference k-mer filter: DEL and COMPLEX need an allele fraction to be called.
    let filter = dir.join("ref.kmers.duckdb");
    common::assert_kintsugi_success(&[
        "build-reference-kmers",
        "--fasta",
        fasta.to_str().unwrap(),
        "--output",
        filter.to_str().unwrap(),
        "--bits-per-kmer",
        "16",
    ]);
    Fixture {
        index,
        filter,
        fasta,
        annot,
        bam: bam_path,
        expect,
    }
}

/// The research-use notice, word for word.
const NOTICE: &str = "Research use only. Not validated.";

fn run_sv(fx: &Fixture, out: &Path, extra: &[&str]) -> Vec<HashMap<String, String>> {
    let mut args = vec![
        "experimental",
        "sv",
        "--bam",
        fx.bam.to_str().unwrap(),
        "--index",
        fx.index.to_str().unwrap(),
        "--reference",
        fx.fasta.to_str().unwrap(),
        "--gene-annotation",
        fx.annot.to_str().unwrap(),
        "--reference-kmers",
        fx.filter.to_str().unwrap(),
        "--sample-id",
        "S1",
        "--output",
        out.to_str().unwrap(),
    ];
    args.extend_from_slice(extra);
    let o = common::run_kintsugi(&args);
    let log = format!(
        "{}{}",
        String::from_utf8_lossy(&o.stdout),
        String::from_utf8_lossy(&o.stderr)
    );
    assert!(o.status.success(), "kintsugi {args:?} failed:\n{log}");
    // Research use only (audit 7 C7-112; wording: Mark, docs audit 7e): the run's log says so,
    // and so does the file's first line, which a TSV separated from its command line still
    // carries. The header follows it.
    assert!(log.contains(NOTICE), "{log}");
    let text = std::fs::read_to_string(out).unwrap();
    let first = text.lines().next().unwrap_or_default();
    assert!(
        first.starts_with("# kintsugi experimental sv v") && first.contains(NOTICE),
        "{text}"
    );
    let mut lines = text.lines().filter(|l| !l.starts_with('#'));
    let head: Vec<&str> = lines.next().unwrap().split('\t').collect();
    lines
        .map(|l| {
            head.iter()
                .zip(l.split('\t'))
                .map(|(h, v)| (h.to_string(), v.to_string()))
                .collect()
        })
        .collect()
}

fn find<'a>(
    rows: &'a [HashMap<String, String>],
    want: &(i64, i64, String, i64),
) -> Option<&'a HashMap<String, String>> {
    rows.iter().find(|r| {
        r["a1"] == want.0.to_string() && r["b1"] == want.1.to_string() && r["ins_seq"] == want.2
    })
}

#[test]
fn every_planted_event_comes_out_with_its_coordinates_class_and_call() {
    let dir = TempDir::new().unwrap();
    let fx = build(dir.path());
    let rows = run_sv(&fx, &dir.path().join("sv.tsv"), &[]);
    for (name, class, call, frame) in [
        ("dup60", "DUP", "PASS", "in-frame"),
        ("del30", "DEL", "PASS", "in-frame"),
        ("ins10", "INS", "PASS", "frameshift"),
        ("delins", "COMPLEX", "PASS", "in-frame"), // 20 deleted, 5 inserted: net 15
        ("single", "DUP", "below_floor", ""),
    ] {
        let want = &fx.expect[name];
        let r =
            find(&rows, want).unwrap_or_else(|| panic!("{name} {want:?} not found in {rows:#?}"));
        assert_eq!(r["class"], class, "{name}");
        assert_eq!(r["call"], call, "{name}");
        assert_eq!(r["sv_len"], want.3.to_string(), "{name}");
        if call == "PASS" {
            assert_eq!(r["tier"], "coding", "{name}");
            assert_eq!(r["frame"], frame, "{name}");
            assert_eq!(r["region"], "exonic", "{name}");
        }
    }
    // The homopolymer A9 -> A11 is a 2 bp duplication of an existing array: too short to call,
    // and in the prototype's mode a repeat expansion.
    let hp: Vec<_> = rows
        .iter()
        .filter(|r| {
            r["class"] == "DUP"
                && r["sv_len"] == "2"
                && r["fragments"].parse::<usize>().unwrap() >= 10
        })
        .collect();
    assert_eq!(hp.len(), 1, "{rows:#?}");
    assert_eq!(hp[0]["call"], "below_min_len");
    let compat = run_sv(&fx, &dir.path().join("compat.tsv"), &["--w5-compat"]);
    let hp_c = compat
        .iter()
        .find(|r| r["a1"] == hp[0]["a1"] && r["b1"] == hp[0]["b1"])
        .unwrap();
    assert_eq!(hp_c["call"], "repeat_expansion");
    assert!(
        compat.iter().all(|r| r["class"] == "DUP"),
        "compat mode is duplications only"
    );
    assert_eq!(find(&compat, &fx.expect["dup60"]).unwrap()["call"], "ITD");
}

#[test]
fn two_processes_write_identical_output() {
    let dir = TempDir::new().unwrap();
    let fx = build(dir.path());
    run_sv(&fx, &dir.path().join("a.tsv"), &[]);
    run_sv(&fx, &dir.path().join("b.tsv"), &[]);
    assert_eq!(
        std::fs::read(dir.path().join("a.tsv")).unwrap(),
        std::fs::read(dir.path().join("b.tsv")).unwrap()
    );
}

#[test]
fn without_the_reference_filter_deletions_and_duplications_cannot_be_called() {
    let dir = TempDir::new().unwrap();
    let fx = build(dir.path());
    let out = dir.path().join("nofilter.tsv");
    common::assert_kintsugi_success(&[
        "experimental",
        "sv",
        "--bam",
        fx.bam.to_str().unwrap(),
        "--index",
        fx.index.to_str().unwrap(),
        "--reference",
        fx.fasta.to_str().unwrap(),
        "--gene-annotation",
        fx.annot.to_str().unwrap(),
        "--sample-id",
        "S1",
        "--output",
        out.to_str().unwrap(),
    ]);
    let text = std::fs::read_to_string(&out).unwrap();
    let mut body = text.lines().filter(|l| !l.starts_with('#'));
    let head: Vec<&str> = body.next().unwrap().split('\t').collect();
    let col = |name: &str| head.iter().position(|h| *h == name).unwrap();
    let (cls, call) = (col("class"), col("call"));
    for l in body {
        let f: Vec<&str> = l.split('\t').collect();
        if f[cls] == "DEL" || f[cls] == "COMPLEX" || f[cls] == "DUP" {
            assert_ne!(f[call], "PASS", "{l}");
        }
    }
    assert!(
        text.lines().any(|l| l.contains("\taf_na\t")),
        "no af_na row"
    );
}

/// A BAM without its BGZF end-of-file block (one that stopped early: a writer killed or out of
/// disk, a copy cut short) is refused before any work, naming the file, and no output is
/// created. htslib would read the blocks that are there as the whole file.
#[test]
fn a_bam_without_its_end_of_file_block_is_refused() {
    let dir = TempDir::new().unwrap();
    let fx = build(dir.path());
    // The whole BAM runs.
    run_sv(&fx, &dir.path().join("whole.tsv"), &[]);
    let bytes = std::fs::read(&fx.bam).unwrap();
    let cut = dir.path().join("no_eof.bam");
    std::fs::write(&cut, &bytes[..bytes.len() - 28]).unwrap();
    let out = dir.path().join("cut.tsv");
    let r = common::run_kintsugi(&[
        "experimental",
        "sv",
        "--bam",
        cut.to_str().unwrap(),
        "--index",
        fx.index.to_str().unwrap(),
        "--reference",
        fx.fasta.to_str().unwrap(),
        "--gene-annotation",
        fx.annot.to_str().unwrap(),
        "--reference-kmers",
        fx.filter.to_str().unwrap(),
        "--sample-id",
        "S1",
        "--output",
        out.to_str().unwrap(),
    ]);
    let err = String::from_utf8_lossy(&r.stderr);
    assert!(!r.status.success(), "must refuse; stderr: {err}");
    assert!(
        err.contains("is truncated: it has no BGZF end-of-file marker")
            && err.contains(cut.to_str().unwrap()),
        "the refusal names the file and the truncation; got: {err}"
    );
    assert!(!out.exists(), "no output");
}

/// Audit 6 C6-029: `experimental sv` reads its input twice (the scan and the allele-fraction
/// pass), and on a CRAM both decode with `--reference`. The fixture's records, placed on chr1 so a
/// CRAM of them is reference-compressed (the scan reads sequence only, so the placement changes
/// nothing), written as BAM and as a CRAM whose own `UR:` names a deleted file, with htslib's
/// lookup directories empty: the two runs write the same events.
#[test]
fn a_cram_input_gives_the_bam_runs_events() {
    use rust_htslib::bam::record::{Cigar, CigarString};
    use rust_htslib::bam::Read;
    let dir = TempDir::new().unwrap();
    let fx = build(dir.path());
    let fai = std::fs::read_to_string(dir.path().join("ref.fa.fai")).unwrap();
    let chr1_len: i64 = fai.split('\t').nth(1).unwrap().parse().unwrap();
    let placed = dir.path().join("placed.bam");
    {
        let mut header = bam::Header::new();
        let mut sq = bam::header::HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "chr1");
        sq.push_tag(b"LN", chr1_len);
        header.push_record(&sq);
        let mut w = bam::Writer::from_path(&placed, &header, bam::Format::Bam).unwrap();
        let mut r = bam::Reader::from_path(&fx.bam).unwrap();
        for rec in r.records() {
            let rec = rec.unwrap();
            let seq = rec.seq().as_bytes();
            let mut out = bam::Record::new();
            out.set(
                rec.qname(),
                Some(&CigarString(vec![Cigar::Match(seq.len() as u32)])),
                &seq,
                rec.qual(),
            );
            out.set_tid(0);
            out.set_pos(LEAD as i64);
            out.set_mapq(60);
            out.set_mtid(-1);
            out.set_mpos(-1);
            out.set_flags(0);
            w.write(&out).unwrap();
        }
    }
    let cram = dir.path().join("placed.cram");
    common::bam_to_cram_with_an_unfindable_reference(&placed, &fx.fasta, &cram);
    let env = common::no_reference_lookup_env(dir.path());
    let run = |input: &Path, out: &Path| {
        let o = common::run_kintsugi_env(
            &[
                "experimental",
                "sv",
                "--bam",
                input.to_str().unwrap(),
                "--index",
                fx.index.to_str().unwrap(),
                "--reference",
                fx.fasta.to_str().unwrap(),
                "--gene-annotation",
                fx.annot.to_str().unwrap(),
                "--reference-kmers",
                fx.filter.to_str().unwrap(),
                "--sample-id",
                "S1",
                "--output",
                out.to_str().unwrap(),
            ],
            &env,
        );
        assert!(
            o.status.success(),
            "{}: {}",
            input.display(),
            String::from_utf8_lossy(&o.stderr)
        );
        std::fs::read_to_string(out).unwrap()
    };
    let from_bam = run(&placed, &dir.path().join("bam.tsv"));
    let from_cram = run(&cram, &dir.path().join("cram.tsv"));
    assert_eq!(from_cram, from_bam);
    assert!(from_bam.lines().count() > 1, "events called:\n{from_bam}");
}
