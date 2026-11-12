//! Every call class reaches every output, one row per gene pair, whatever outputs are requested.
//!
//! A synthetic genome carries three events:
//!
//! - **Bridged** GENEA -> S -> GENEB: an intergenic segment S (unique, on chr2) is inserted between
//!   the partners, and no read reaches from one gene to the other, so only breakend chaining can
//!   call it.
//! - **Named** GENEC -> Y, Y inside GENED: Y has a four-mismatch copy on chr2, so it carries no
//!   indexed k-mer and the pair path is blind; the tail names GENED at margin 3.
//! - **Pair + named** GENEC -> Z, Z inside GENEA: the same construction as Y, plus molecules whose
//!   reads run on past Z into GENEA's indexed sequence. Those carry both genes' k-mers, so the pair
//!   path has a candidate for GENEA::GENEC as well as the named call. It must be ONE row.

#[allow(dead_code)]
mod common;

use common::assert_fusions_success;
use std::path::{Path, PathBuf};
use tempfile::TempDir;

/// Pseudo-random bases (xorshift). Seeds must be distinct ODD numbers.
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

fn sub(b: u8) -> u8 {
    match b {
        b'A' => b'G',
        b'G' => b'T',
        b'T' => b'C',
        _ => b'A',
    }
}

const GENE_LEN: usize = 3_000;
const GAP: usize = 4_000;
/// Repeat-derived tails (Y, Z) and the bridging segment S.
const SEG: usize = 140;
const S_LEN: usize = 600;
const S_AT: usize = 5_000; // chr2 offset of S
const Y_OFF: usize = 1_500; // Y inside GENED
const Z_OFF: usize = 1_200; // Z inside GENEA

struct Fixture {
    index: PathBuf,
    fasta: PathBuf,
    filter: PathBuf,
    positions: PathBuf,
    bam: PathBuf,
}

/// First offset in `range` at which `gene[a..]` and `foreign` differ on their first 6 bases, so
/// the sequence-defined wall is exact.
fn wall_after(gene: &[u8], foreign: &[u8], range: std::ops::Range<usize>) -> usize {
    range
        .clone()
        .find(|&a| (0..6).all(|i| gene[a + i] != foreign[i]))
        .unwrap()
}

/// Last offset in `range` at which the bases before `gene[b]` and the end of `foreign` differ.
fn wall_before(gene: &[u8], foreign: &[u8], range: std::ops::Range<usize>) -> usize {
    let n = foreign.len();
    range
        .clone()
        .find(|&b| (1..=6).all(|i| gene[b - i] != foreign[n - i]))
        .unwrap()
}

/// The fixture, its pair reads (`pz*`) ending at distinct 3' positions (see [`build_with`]).
fn build(dir: &Path) -> Fixture {
    build_with(dir, false)
}

/// The fixture. `pz_shared_end`: the pair reads all end at one 3' position, so under the default
/// `--min-distinct-starts` the pair's junction is rejected `samestart` (the case a test of a
/// rejected junction beside named calls needs); otherwise each ends 4 bases short of the
/// previous one and the junction passes (audit 7 C7-043: the pinned run then pins a PASS pair
/// verdict, which it never did).
fn build_with(dir: &Path, pz_shared_end: bool) -> Fixture {
    let genes: Vec<Vec<u8>> = [201u64, 203, 205, 207]
        .iter()
        .map(|&s| gen_seq(s, GENE_LEN))
        .collect();
    let mut chr1 = gen_seq(209, 200);
    let mut starts = Vec::new();
    for (i, g) in genes.iter().enumerate() {
        starts.push(chr1.len());
        chr1.extend_from_slice(g);
        chr1.extend(gen_seq(211 + 2 * i as u64, GAP));
    }
    let (ga, gb, gc, gd) = (&genes[0], &genes[1], &genes[2], &genes[3]);
    let y = gd[Y_OFF..Y_OFF + SEG].to_vec();
    let z = ga[Z_OFF..Z_OFF + SEG].to_vec();
    let mut chr2 = gen_seq(223, 20_000);
    let s_seg = chr2[S_AT..S_AT + S_LEN].to_vec();
    // Four-mismatch copies of Y and Z: no indexed k-mer survives in either, and each tail still
    // holds at margin 3.
    for (at, seg) in [(12_000usize, &y), (15_000, &z)] {
        let mut copy = seg.clone();
        for p in [20usize, 45, 70, 95] {
            copy[p] = sub(copy[p]);
        }
        chr2[at..at + SEG].copy_from_slice(&copy);
    }

    let fasta = dir.join("ref.fa");
    {
        let mut body = String::new();
        let mut fai = String::new();
        let mut offset = 0usize;
        for (name, seq) in [("chr1", &chr1), ("chr2", &chr2)] {
            let hdr = format!(">{name}\n");
            offset += hdr.len();
            body.push_str(&hdr);
            for chunk in seq.chunks(60) {
                body.push_str(std::str::from_utf8(chunk).unwrap());
                body.push('\n');
            }
            fai.push_str(&format!("{name}\t{}\t{offset}\t60\t61\n", seq.len()));
            offset += seq.len() + seq.len().div_ceil(60);
        }
        std::fs::write(&fasta, body).unwrap();
        std::fs::write(dir.join("ref.fa.fai"), fai).unwrap();
    }
    let gtf = dir.join("genes.gtf");
    let mut g = String::new();
    for (i, name) in ["GENEA", "GENEB", "GENEC", "GENED"].iter().enumerate() {
        g.push_str(&format!(
            "chr1\tt\tgene\t{}\t{}\t.\t+\t.\tgene_name \"{name}\";\n",
            starts[i] + 1,
            starts[i] + GENE_LEN
        ));
    }
    std::fs::write(&gtf, g).unwrap();

    // Reads: molecules differ in name, UMI and extent; alternate molecules are sequenced from
    // the reverse strand. The bridge arms are stored as a split-read aligner writes them (primary
    // on the gene, the foreign part soft-clipped): the chainer's gene wall is read from that clip.
    // Everything else is unmapped, as a FASTQ import is.
    struct Read {
        name: String,
        umi: String,
        fwd: Vec<u8>,
        reverse: bool,
        /// (0-based position, gene-first?, gene bases) for an aligned arm read.
        aln: Option<(usize, bool, usize)>,
    }
    let umis = ["AAC", "CAG", "GTA", "TTC", "ACG", "CGT", "GAT", "TGA"];
    let mut reads: Vec<Read> = Vec::new();
    let mut push = |tag: &str, i: usize, fwd: Vec<u8>, aln: Option<(usize, bool, usize)>| {
        reads.push(Read {
            name: format!("{tag}{i}"),
            umi: format!("{}+CCA", umis[i % 8]),
            fwd,
            reverse: i % 2 == 1,
            aln,
        });
    };
    // Bridged: arm A = GENEA then S's head; arm B = S's tail then GENEB.
    let a = wall_after(ga, &s_seg, 1_000..1_100);
    let b = wall_before(gb, &s_seg, 1_500..1_600);
    for i in 0..8usize {
        let gl = 40 + 5 * i;
        let fl = 150 - gl;
        push(
            "ba",
            i,
            [&ga[a - gl..a], &s_seg[..fl]].concat(),
            Some((starts[0] + a - gl, true, gl)),
        );
        push(
            "bb",
            i,
            [&s_seg[S_LEN - fl..], &gb[b..b + gl]].concat(),
            Some((starts[1] + b, false, gl)),
        );
    }
    // Named: GENEC then Y.
    let c1 = wall_after(gc, &y, 1_000..1_100);
    for i in 0..8usize {
        let gl = 40 + 5 * i;
        push("ny", i, [&gc[c1 - gl..c1], &y[..150 - gl]].concat(), None);
    }
    // Pair + named: GENEC then Z; as many molecules again read on past Z into GENEA.
    let c2 = wall_after(gc, &z, 2_000..2_100);
    for i in 0..8usize {
        let gl = 40 + 5 * i;
        push("nz", i, [&gc[c2 - gl..c2], &z[..150 - gl]].concat(), None);
    }
    for i in 0..8usize {
        let gl = 30 + 3 * i;
        let past_len = if pz_shared_end { 60 } else { 60 - 4 * i };
        let past = &ga[Z_OFF + SEG..Z_OFF + SEG + past_len];
        push("pz", i, [&gc[c2 - gl..c2], &z[..], past].concat(), None);
    }

    let bam = dir.join("r.bam");
    {
        use rust_htslib::bam;
        use rust_htslib::bam::record::{Aux, Cigar, CigarString};
        let mut header = bam::Header::new();
        for (name, len) in [("chr1", chr1.len()), ("chr2", chr2.len())] {
            let mut sq = bam::header::HeaderRecord::new(b"SQ");
            sq.push_tag(b"SN", name);
            sq.push_tag(b"LN", len as i64);
            header.push_record(&sq);
        }
        let mut recs = Vec::new();
        for r in &reads {
            let mut rec = bam::Record::new();
            let qual = vec![35u8; r.fwd.len()];
            match r.aln {
                Some((pos, gene_first, gl)) => {
                    let fl = (r.fwd.len() - gl) as u32;
                    let cig = if gene_first {
                        vec![Cigar::Match(gl as u32), Cigar::SoftClip(fl)]
                    } else {
                        vec![Cigar::SoftClip(fl), Cigar::Match(gl as u32)]
                    };
                    rec.set(r.name.as_bytes(), Some(&CigarString(cig)), &r.fwd, &qual);
                    rec.set_tid(0);
                    rec.set_pos(pos as i64);
                    rec.set_mapq(60);
                    rec.set_flags(if r.reverse { 0x10 } else { 0 });
                }
                None => {
                    let seq = if r.reverse {
                        revcomp(&r.fwd)
                    } else {
                        r.fwd.clone()
                    };
                    rec.set(r.name.as_bytes(), None, &seq, &qual);
                    rec.set_tid(-1);
                    rec.set_pos(-1);
                    rec.set_flags(0x4);
                }
            }
            rec.set_mtid(-1);
            rec.set_mpos(-1);
            rec.push_aux(b"RX", Aux::String(&r.umi)).unwrap();
            recs.push(rec);
        }
        recs.sort_by_key(|r| {
            (
                if r.tid() < 0 { i32::MAX } else { r.tid() },
                r.pos(),
                r.qname().to_vec(),
            )
        });
        {
            let mut w = bam::Writer::from_path(&bam, &header, bam::Format::Bam).unwrap();
            for r in &recs {
                w.write(r).unwrap();
            }
        }
        bam::index::build(&bam, None, bam::index::Type::Bai, 1).unwrap();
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
        "--edit-distance-filter",
        "1",
        "--output",
        index.to_str().unwrap(),
    ]);
    let filter = dir.join("ref.duckdb");
    common::assert_kintsugi_success(&[
        "build-reference-kmers",
        "--fasta",
        fasta.to_str().unwrap(),
        "--output",
        filter.to_str().unwrap(),
        "--bits-per-kmer",
        "16",
    ]);
    let positions = dir.join("ref.positions.duckdb");
    common::assert_kintsugi_success(&[
        "build-reference-positions",
        "--fasta",
        fasta.to_str().unwrap(),
        "--output",
        positions.to_str().unwrap(),
        "--sample-mod",
        "1",
    ]);
    Fixture {
        index,
        fasta,
        filter,
        positions,
        bam,
    }
}

/// Inputs only; outputs are appended per run.
fn inputs(fx: &Fixture, parquet: &Path) -> Vec<String> {
    [
        "--bam",
        fx.bam.to_str().unwrap(),
        "--index",
        fx.index.to_str().unwrap(),
        "--sample-id",
        "S1",
        "--output",
        parquet.to_str().unwrap(),
        "--min-supporting-fragments",
        "1",
        "--reference-kmers",
        fx.filter.to_str().unwrap(),
        "--reference-positions",
        fx.positions.to_str().unwrap(),
        "--reference",
        fx.fasta.to_str().unwrap(),
    ]
    .iter()
    .map(|s| s.to_string())
    .collect()
}

fn run(args: &[String]) {
    assert_fusions_success(&args.iter().map(String::as_str).collect::<Vec<_>>());
}

/// Every row of a parquet as text, in file order.
fn parquet_rows(path: &Path) -> Vec<String> {
    let conn = duckdb::Connection::open_in_memory().unwrap();
    let mut stmt = conn
        .prepare(&format!(
            "SELECT * EXCLUDE (named_thin_margin), CAST(named_thin_margin AS VARCHAR) \
             FROM read_parquet('{}')",
            path.display()
        ))
        .unwrap();
    let mut rows = stmt.query([]).unwrap();
    let mut out = Vec::new();
    while let Some(row) = rows.next().unwrap() {
        let cols = row.as_ref().column_count();
        let mut fields = Vec::new();
        for i in 0..cols {
            let v: duckdb::types::Value = row.get(i).unwrap();
            fields.push(format!("{v:?}"));
        }
        out.push(fields.join("\t"));
    }
    out
}

/// The value of `col` in the parquet row for the unordered gene pair `(g1, g2)`; asserts there
/// is exactly one such row.
fn parquet_cell(path: &Path, g1: &str, g2: &str, col: &str) -> String {
    let conn = duckdb::Connection::open_in_memory().unwrap();
    let q = format!(
        "SELECT CAST({col} AS VARCHAR) FROM read_parquet('{}') \
         WHERE (gene_a = '{g1}' AND gene_b = '{g2}') OR (gene_a = '{g2}' AND gene_b = '{g1}')",
        path.display()
    );
    let mut stmt = conn.prepare(&q).unwrap();
    let vals: Vec<Option<String>> = stmt
        .query_map([], |r| r.get(0))
        .unwrap()
        .map(|r| r.unwrap())
        .collect();
    assert_eq!(vals.len(), 1, "exactly one parquet row for {g1}::{g2}");
    vals[0].clone().unwrap_or_else(|| "NA".into())
}

/// Calls-TSV rows for the unordered gene pair.
fn tsv_rows<'a>(tsv: &'a str, g1: &str, g2: &str) -> Vec<&'a str> {
    tsv.lines()
        .skip(1)
        .filter(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            (f[1] == g1 && f[2] == g2) || (f[1] == g2 && f[2] == g1)
        })
        .collect()
}

fn tsv_col<'a>(tsv: &'a str, row: &'a str, name: &str) -> &'a str {
    let i = tsv
        .lines()
        .next()
        .unwrap()
        .split('\t')
        .position(|h| h == name)
        .unwrap_or_else(|| panic!("no column {name}"));
    row.split('\t').nth(i).unwrap()
}

fn report_json(html: &Path) -> serde_json::Value {
    let text = std::fs::read_to_string(html).unwrap();
    let s = text.find("const REPORT = ").expect("embedded report") + "const REPORT = ".len();
    let e = s + text[s..].find("};").unwrap() + 1;
    serde_json::from_str(&text[s..e]).unwrap()
}

fn report_meta(html: &Path) -> serde_json::Value {
    report_json(html)["meta"].clone()
}

/// Audit 7 C7-074: the report knows how many contigs were assembled, not only how many it
/// shows: `n_contigs_assembled` (the contigs FASTA's records of at least k bases) and, per pair,
/// `pair_contigs_assembled`, so the page can say "N of M" when the per-pair cap drops some.
#[test]
fn the_report_carries_the_assembled_contig_counts() {
    let dir = TempDir::new().unwrap();
    let fx = build(dir.path());
    let pq = dir.path().join("k.parquet");
    let html = dir.path().join("k.html");
    let fa = dir.path().join("k.contigs.fa");
    let mut args = inputs(&fx, &pq);
    args.extend([
        "--fusion-html-report".into(),
        html.to_str().unwrap().into(),
        "--fusion-contigs-output".into(),
        fa.to_str().unwrap().into(),
    ]);
    run(&args);
    let meta = report_meta(&html);
    let fasta = std::fs::read_to_string(&fa).unwrap();
    let n_fa = fasta.lines().filter(|l| l.starts_with('>')).count() as u64;
    assert_eq!(meta["n_contigs_assembled"].as_u64(), Some(n_fa), "{meta}");
    let per_pair: u64 = meta["pair_contigs_assembled"]
        .as_object()
        .expect("per-pair counts")
        .values()
        .map(|v| v.as_u64().unwrap())
        .sum();
    assert_eq!(per_pair, n_fa, "{meta}");
}

/// A named call is reported 5'->3' in every output: the breakend's gene GENEC (+ strand) keeps
/// its 5' end (its wall faces right) and its tail reads GENED sense (+ at the partner), so GENEC
/// is 5' and GENED 3'. (The index-order swap itself is covered by `build_call_rows`' unit test.)
/// The merged GENEA::GENEC row carries the named order beside the pair path's own name.
#[test]
fn a_named_call_is_reported_five_prime_first_everywhere() {
    let dir = TempDir::new().unwrap();
    let fx = build(dir.path());
    let pq = dir.path().join("o.parquet");
    let tsv = dir.path().join("o.tsv");
    let vcf = dir.path().join("o.vcf");
    let html = dir.path().join("o.html");
    let mut args = inputs(&fx, &pq);
    args.extend([
        "--tsv-output".into(),
        tsv.to_str().unwrap().into(),
        "--vcf-output".into(),
        vcf.to_str().unwrap().into(),
        "--fusion-html-report".into(),
        html.to_str().unwrap().into(),
    ]);
    run(&args);

    // Parquet.
    assert_eq!(parquet_cell(&pq, "GENEC", "GENED", "gene_a"), "GENEC");
    assert_eq!(parquet_cell(&pq, "GENEC", "GENED", "gene_b"), "GENED");
    assert_eq!(parquet_cell(&pq, "GENEC", "GENED", "partner_order"), "5to3");
    assert_eq!(
        parquet_cell(&pq, "GENEC", "GENED", "named_orientation"),
        "GENEC::GENED"
    );
    assert_eq!(
        parquet_cell(&pq, "GENEC", "GENED", "named_orientation_reason"),
        "5to3"
    );
    assert_eq!(
        parquet_cell(&pq, "GENEC", "GENED", "orientation_conflict"),
        "NA"
    );
    let id = parquet_cell(&pq, "GENEC", "GENED", "named_id");
    // Merged pair + named: the named order beside the pair row, never a conflict here.
    assert_eq!(
        parquet_cell(&pq, "GENEA", "GENEC", "named_orientation"),
        "GENEC::GENEA"
    );
    // The pair path orients the pair itself, GENEC 5', as the named call does: no conflict.
    // Asserted as values (audit 7 C7-110: `conflict == (5to3 && gene_a != GENEC)` held for any
    // consistent output, so it could not fail on the verdict it appeared to pin).
    assert_eq!(parquet_cell(&pq, "GENEA", "GENEC", "partner_order"), "5to3");
    assert_eq!(parquet_cell(&pq, "GENEA", "GENEC", "gene_a"), "GENEC");
    assert_eq!(
        parquet_cell(&pq, "GENEA", "GENEC", "orientation_conflict"),
        "false"
    );

    // TSV.
    let t = std::fs::read_to_string(&tsv).unwrap();
    let rows = tsv_rows(&t, "GENEC", "GENED");
    assert_eq!(rows.len(), 1, "{t}");
    let f: Vec<&str> = rows[0].split('\t').collect();
    assert_eq!((f[1], f[2]), ("GENEC", "GENED"));
    assert_eq!(tsv_col(&t, rows[0], "partner_order"), "5to3");
    assert_eq!(tsv_col(&t, rows[0], "named_orientation"), "GENEC::GENED");
    assert_eq!(tsv_col(&t, rows[0], "orientation_conflict"), "NA");

    // VCF: the named records carry the 5'->3' fusion; the BND sides are the geometry's (GENEC
    // keeps its left, GENED its right: t[p[ at GENEC, ]p]t at GENED).
    let v = std::fs::read_to_string(&vcf).unwrap();
    let nb: Vec<&str> = v
        .lines()
        .filter(|l| {
            !l.starts_with('#') && l.split('\t').nth(2).unwrap().starts_with(&format!("{id}:"))
        })
        .collect();
    assert_eq!(nb.len(), 2, "{v}");
    for l in &nb {
        assert!(l.contains("KS_NAME_FUSION=GENEC::GENED"), "{l}");
        assert!(l.contains("KS_NAME_ORDER=5to3"), "{l}");
        let alt = l.split('\t').nth(4).unwrap();
        if l.contains("KS_GENE=GENEC") {
            assert!(
                alt.contains('[') && !alt.starts_with('['),
                "5' end keeps its left: {l}"
            );
        } else {
            assert!(alt.starts_with(']'), "3' end keeps its right: {l}");
        }
    }

    // Report.
    let rep = report_json(&html);
    let e = rep["named"]
        .as_array()
        .unwrap()
        .iter()
        .find(|e| e["id"] == id.as_str())
        .unwrap()
        .clone();
    assert_eq!(e["fusion"], "GENEC::GENED", "{e}");
    assert_eq!(e["partner_order"], "5to3", "{e}");
}

/// Audit 7 C7-048: `n_spanning_reads` is the pair path's per-read count, so it is NA on a row
/// the pair path never saw (bridged-only, named-only), in the parquet (null) and the calls TSV;
/// `supporting_fragments` stays the cross-class fragment count every row has. The pair row keeps
/// its number.
#[test]
fn n_spanning_reads_is_na_on_rows_the_pair_path_never_saw() {
    let dir = TempDir::new().unwrap();
    let fx = build(dir.path());
    let pq = dir.path().join("s.parquet");
    let tsv = dir.path().join("s.tsv");
    let mut args = inputs(&fx, &pq);
    args.extend(["--tsv-output".into(), tsv.to_str().unwrap().into()]);
    run(&args);
    let t = std::fs::read_to_string(&tsv).unwrap();
    for (g1, g2) in [("GENEA", "GENEB"), ("GENEC", "GENED")] {
        assert_eq!(parquet_cell(&pq, g1, g2, "pair_filter"), "NA");
        assert_eq!(parquet_cell(&pq, g1, g2, "n_spanning_reads"), "NA");
        assert_ne!(parquet_cell(&pq, g1, g2, "supporting_fragments"), "NA");
        let rows = tsv_rows(&t, g1, g2);
        assert_eq!(tsv_col(&t, rows[0], "n_spanning_reads"), "NA", "{t}");
    }
    assert_ne!(
        parquet_cell(&pq, "GENEA", "GENEC", "n_spanning_reads"),
        "NA"
    );
}

/// The bridged call: one parquet row and one TSV row; VCF `BR` records when the only output
/// requested beside the parquet is the VCF; and the report counts it as a PASS call.
#[test]
fn a_bridged_call_reaches_every_output() {
    let dir = TempDir::new().unwrap();
    let fx = build(dir.path());

    // Parquet + VCF only: no breakend consumer is requested, and chaining still runs.
    let pq = dir.path().join("v.parquet");
    let vcf = dir.path().join("v.vcf");
    let mut args = inputs(&fx, &pq);
    args.extend(["--vcf-output".into(), vcf.to_str().unwrap().into()]);
    run(&args);
    assert_eq!(parquet_cell(&pq, "GENEA", "GENEB", "call_class"), "bridged");
    assert_eq!(
        parquet_cell(&pq, "GENEA", "GENEB", "call_classes"),
        "bridged"
    );
    assert_eq!(parquet_cell(&pq, "GENEA", "GENEB", "filter"), "PASS");
    assert_eq!(parquet_cell(&pq, "GENEA", "GENEB", "bridge_ids"), "BR1");
    assert_eq!(parquet_cell(&pq, "GENEA", "GENEB", "pair_filter"), "NA");
    assert_eq!(
        parquet_cell(&pq, "GENEA", "GENEB", "bridge_span"),
        S_LEN.to_string(),
        "the bracketed segment is S: its first and last bases are both in it"
    );
    let vcf_text = std::fs::read_to_string(&vcf).unwrap();
    let br: Vec<&str> = vcf_text
        .lines()
        .filter(|l| !l.starts_with('#') && l.split('\t').nth(2).unwrap().starts_with("BR1:"))
        .collect();
    assert_eq!(br.len(), 4, "four BND records for the bridge:\n{vcf_text}");
    assert!(br.iter().all(|l| l.contains("KS_GENES=GENEA::GENEB")));
    // The segment between the placements is inferred, and the header says what a bridged record
    // asserts: one ##kintsugi_bridged line quoting the run's span ceiling, the facing test and the
    // inference, and the span's declaration calls the segment inferred. The records are the
    // calls-only VCF's (the PASS pin above): no per-record flag, which would mark exactly the
    // KS_TYPE=bridge_arm records and move every bridged PASS record.
    assert!(
        br.iter()
            .all(|l| l.contains("KS_TYPE=bridge_arm") && !l.contains("KS_SEGMENT_INFERRED")),
        "{vcf_text}"
    );
    let headers = |prefix: &str| {
        vcf_text
            .lines()
            .filter(|l| l.starts_with(prefix))
            .collect::<Vec<_>>()
    };
    let stmt = headers("##kintsugi_bridged=");
    assert_eq!(stmt.len(), 1, "one ##kintsugi_bridged line:\n{vcf_text}");
    assert!(
        stmt[0].contains("--bridge-max-span 25000 bases")
            && stmt[0].contains("facing")
            && stmt[0].contains("no read spans that segment"),
        "{}",
        stmt[0]
    );
    let span_decl = headers("##INFO=<ID=KS_BRIDGE_SPAN,");
    assert!(
        span_decl.len() == 1
            && span_decl[0]
                .contains("the segment is inferred from the reference, not read-spanned"),
        "{vcf_text}"
    );

    // TSV + report.
    let pq2 = dir.path().join("t.parquet");
    let tsv = dir.path().join("t.tsv");
    let html = dir.path().join("t.html");
    let mut args = inputs(&fx, &pq2);
    args.extend([
        "--tsv-output".into(),
        tsv.to_str().unwrap().into(),
        "--fusion-html-report".into(),
        html.to_str().unwrap().into(),
    ]);
    run(&args);
    let t = std::fs::read_to_string(&tsv).unwrap();
    let rows = tsv_rows(&t, "GENEA", "GENEB");
    assert_eq!(rows.len(), 1, "one TSV row for the bridge:\n{t}");
    assert_eq!(tsv_col(&t, rows[0], "call_class"), "bridged");
    assert_eq!(tsv_col(&t, rows[0], "filter"), "PASS");
    assert_eq!(tsv_col(&t, rows[0], "bridge_ids"), "BR1");
    let meta = report_meta(&html);
    assert_eq!(meta["n_pass_bridged"], 1, "{meta}");
    assert!(meta["n_pass"].as_u64().unwrap() >= 1, "{meta}");

    // The report states what each arm observed and what the call inferred, from the bridge's
    // own data: S is the inferred segment, S_AT+1..S_AT+S_LEN on chr2, both arms k-mer placed.
    let rep = report_json(&html);
    let b = &rep["bridges"][0];
    let observed = b["observed"].as_str().unwrap();
    let inferred = b["inferred"].as_str().unwrap();
    for arm in [
        "arm 1 (BE",
        ") — GENEA, 8 independent molecules, junction at chr1:",
        &format!(
            "tail placed at chr2:{} extending right (k-mer route)",
            S_AT + 1
        ),
        "arm 2 (BE",
        ") — GENEB, 8 independent molecules, junction at chr1:",
        &format!(
            "tail placed at chr2:{} extending left (k-mer route)",
            S_AT + S_LEN
        ),
    ] {
        assert!(observed.contains(arm), "{arm:?} in {observed}");
    }
    assert_eq!(
        inferred,
        format!(
            "Inferred: one derivative carrying chr2:{}–{} ({} bp of reference) between the two \
             placements. No read spans the segment; the two arms were not observed on one \
             molecule; 5'/3' order not determined by the bridged route; tail placement unique by \
             genome positions (k-mer route) on both arms.",
            S_AT + 1,
            S_AT + S_LEN,
            S_LEN
        )
    );
    assert_eq!(b["observed_arms"].as_array().unwrap().len(), 2, "{b}");
    assert_eq!(b["observed_arms"][0]["placement"], "kmer", "{b}");
    let page = std::fs::read_to_string(&html).unwrap();
    assert!(
        page.contains("No read spans the segment"),
        "the disclosure is in the page"
    );
    // The section says only the junctions are observed, and no longer that the arms bracket an
    // inserted segment.
    assert!(page.contains("Only the two junctions are observed in reads"));
    assert!(!page.contains("bracket one short"));
    assert!(page.contains(
        "weaker arm's independent molecules; the bracketed segment is inferred, see the bridged section"
    ));
}

/// The named call: the same, through the naming route.
#[test]
fn a_named_call_reaches_every_output() {
    let dir = TempDir::new().unwrap();
    let fx = build(dir.path());
    let pq = dir.path().join("v.parquet");
    let vcf = dir.path().join("v.vcf");
    let mut args = inputs(&fx, &pq);
    args.extend(["--vcf-output".into(), vcf.to_str().unwrap().into()]);
    run(&args);
    assert_eq!(
        parquet_cell(&pq, "GENEC", "GENED", "call_class"),
        "named_breakend"
    );
    assert_eq!(
        parquet_cell(&pq, "GENEC", "GENED", "call_classes"),
        "named_breakend"
    );
    assert_eq!(parquet_cell(&pq, "GENEC", "GENED", "filter"), "PASS");
    assert_eq!(parquet_cell(&pq, "GENEC", "GENED", "named_margin"), "3");
    assert_eq!(
        parquet_cell(&pq, "GENEC", "GENED", "named_thin_margin"),
        "false"
    );
    let id = parquet_cell(&pq, "GENEC", "GENED", "named_id");
    let vcf_text = std::fs::read_to_string(&vcf).unwrap();
    let nb = vcf_text
        .lines()
        .filter(|l| {
            !l.starts_with('#') && l.split('\t').nth(2).unwrap().starts_with(&format!("{id}:"))
        })
        .count();
    assert_eq!(nb, 2, "two BND records for {id}:\n{vcf_text}");

    let pq2 = dir.path().join("t.parquet");
    let tsv = dir.path().join("t.tsv");
    let html = dir.path().join("t.html");
    let mut args = inputs(&fx, &pq2);
    args.extend([
        "--tsv-output".into(),
        tsv.to_str().unwrap().into(),
        "--fusion-html-report".into(),
        html.to_str().unwrap().into(),
    ]);
    run(&args);
    let t = std::fs::read_to_string(&tsv).unwrap();
    let rows = tsv_rows(&t, "GENEC", "GENED");
    assert_eq!(rows.len(), 1, "one TSV row for the named call:\n{t}");
    assert_eq!(tsv_col(&t, rows[0], "call_class"), "named_breakend");
    assert_eq!(tsv_col(&t, rows[0], "named_id"), id);
    let meta = report_meta(&html);
    assert!(meta["n_pass_named"].as_u64().unwrap() >= 1, "{meta}");
    assert!(meta["n_pass"].as_u64().unwrap() >= 1, "{meta}");

    // Report provenance: the sample is the run's --sample-id (not read off a pair-path record,
    // which a run without pair candidates does not have), the page title carries it, and the
    // parameters shown are exactly the provenance sidecar's, defaults included.
    let rep = report_json(&html);
    assert_eq!(rep["sample"], "S1");
    let page = std::fs::read_to_string(&html).unwrap();
    assert!(
        page.contains("<title>Kintsugi fusion report — S1</title>"),
        "the page title names the sample"
    );
    let p = &rep["meta"]["provenance"];
    assert_eq!(p["version"], env!("CARGO_PKG_VERSION"), "{p}");
    assert!(!p["commit"].as_str().unwrap().is_empty(), "{p}");
    assert!(
        ["yes", "no", "unknown"].contains(&p["dirty"].as_str().unwrap()),
        "{p}"
    );
    assert!(p["run_utc"].as_str().unwrap().ends_with('Z'), "{p}");
    assert_eq!(p["index_path"], fx.index.to_str().unwrap(), "{p}");
    assert_eq!(p["index_built_by"], env!("CARGO_PKG_VERSION"), "{p}");
    assert!(p["index_bytes"].as_u64().unwrap() > 0, "{p}");
    let sidecar: serde_json::Map<String, serde_json::Value> = serde_json::from_str(
        &std::fs::read_to_string(pq2.with_extension("provenance.json")).unwrap(),
    )
    .unwrap();
    // The build's commit and dirty flag are in every provenance record, not only the report:
    // the sidecar (and so the parquet metadata), the VCF header, and `--version`.
    assert_eq!(sidecar["kintsugi_commit"], p["commit"], "{p}");
    assert_eq!(sidecar["kintsugi_dirty"], p["dirty"], "{p}");
    let commit = p["commit"].as_str().unwrap();
    assert!(
        vcf_text.contains(&format!("##kintsugi_commit={commit}\n")),
        "the VCF header names the commit"
    );
    let kv: String = duckdb::Connection::open_in_memory()
        .unwrap()
        .query_row(
            &format!(
                "SELECT decode(value) FROM parquet_kv_metadata('{}') \
                 WHERE decode(key) = 'kintsugi.kintsugi_commit'",
                pq2.display()
            ),
            [],
            |r| r.get(0),
        )
        .unwrap();
    assert_eq!(kv, commit, "the parquet metadata names the commit");
    let v = common::run_kintsugi(&["--version"]);
    let v = String::from_utf8_lossy(&v.stdout).to_string();
    assert_eq!(
        v.split_whitespace().nth(1),
        Some(env!("CARGO_PKG_VERSION")),
        "the release stays the second word: {v}"
    );
    assert!(v.contains(&format!("commit {commit}")), "{v}");
    // F-005 / O-2: `##source` carries the same `--version` line, and the artifacts this binary
    // built for the fixture name it as their builder.
    let line = v.trim().strip_prefix("kintsugi ").unwrap();
    assert!(
        vcf_text.contains(&format!("##source=kintsugi {line}\n")),
        "##source is the --version line: {line}"
    );
    for a in ["index", "reference_kmers", "reference_positions"] {
        assert_eq!(sidecar[&format!("{a}_builder_commit")], p["commit"], "{a}");
        assert_eq!(sidecar[&format!("{a}_builder_dirty")], p["dirty"], "{a}");
        assert!(
            vcf_text.contains(&format!("##kintsugi_{a}_builder_commit={commit}\n")),
            "{a}"
        );
    }
    let shown: serde_json::Map<String, serde_json::Value> = p["params"]
        .as_array()
        .unwrap()
        .iter()
        .map(|kv| (kv[0].as_str().unwrap().to_string(), kv[1].clone()))
        .collect();
    assert_eq!(
        shown, sidecar,
        "report parameters equal the provenance sidecar"
    );
    for k in [
        "breakend_name_margin",
        "breakend_name_min_molecules",
        "breakend_names",
    ] {
        assert!(
            shown.contains_key(k),
            "call-changing parameter {k} is shown"
        );
    }
}

/// The report's calls of record are exactly the calls TSV's PASS rows, in TSV order, with the
/// TSV's own values, whatever class carries them (pair, bridged, named); and every pair-path row
/// of the report carries the TSV's gene order, partner order and call verdict.
#[test]
fn the_reports_calls_of_record_are_the_tsvs_pass_rows() {
    let dir = TempDir::new().unwrap();
    let fx = build(dir.path());
    let pq = dir.path().join("r.parquet");
    let tsv = dir.path().join("r.tsv");
    let html = dir.path().join("r.html");
    let jtsv = dir.path().join("r.junctions.tsv");
    let mut args = inputs(&fx, &pq);
    args.extend([
        "--tsv-output".into(),
        tsv.to_str().unwrap().into(),
        "--fusion-html-report".into(),
        html.to_str().unwrap().into(),
        "--fusion-junction-calls".into(),
        jtsv.to_str().unwrap().into(),
    ]);
    run(&args);
    let t = std::fs::read_to_string(&tsv).unwrap();
    let pass: Vec<&str> = t
        .lines()
        .skip(1)
        .filter(|l| tsv_col(&t, l, "filter") == "PASS")
        .collect();
    let rep = report_json(&html);
    let rec = rep["calls_of_record"].as_array().unwrap();
    assert_eq!(rec.len(), pass.len(), "one call of record per TSV PASS row");
    // The PASS tile is the calls of record, counted from the same rows, and so is its split.
    let meta = &rep["meta"];
    assert_eq!(meta["n_pass"], pass.len(), "PASS tile = TSV PASS rows");
    let count = |f: &dyn Fn(&str) -> bool| pass.iter().filter(|r| f(r)).count();
    assert_eq!(
        meta["n_pass_pair"],
        count(&|r| tsv_col(&t, r, "pair_filter") == "PASS")
    );
    assert_eq!(
        meta["n_pass_bridged"],
        count(&|r| tsv_col(&t, r, "bridge_ids") != "NA")
    );
    assert_eq!(
        meta["n_pass_named"],
        count(&|r| tsv_col(&t, r, "named_id") != "NA")
    );
    assert!(meta["n_pass_bridged"].as_u64().unwrap() >= 1);
    assert!(meta["n_pass_named"].as_u64().unwrap() >= 1);
    // The report's junction rows carry the caller's junction verdicts: the junction TSV's
    // `junction_filter` and `junction_pass`, the same multiset of verdicts.
    let jt = std::fs::read_to_string(&jtsv).unwrap();
    let want: Vec<(String, String)> = jt
        .lines()
        .skip(1)
        .map(|l| {
            (
                tsv_col(&jt, l, "junction_filter").to_string(),
                tsv_col(&jt, l, "junction_pass").to_string(),
            )
        })
        .collect();
    let mut got: Vec<(String, String)> = rep["junctions"]
        .as_array()
        .unwrap()
        .iter()
        .map(|j| {
            (
                j["contig_filter"].as_str().unwrap().to_string(),
                j["pass"].as_bool().unwrap().to_string(),
            )
        })
        .collect();
    let mut want_sorted = want.clone();
    want_sorted.sort();
    got.sort();
    assert!(!want.is_empty(), "the fixture assembles junctions");
    assert_eq!(got, want_sorted, "report junction verdicts = junction TSV");
    let classes: std::collections::HashSet<String> = rec
        .iter()
        .map(|r| r["call_class"].as_str().unwrap().to_string())
        .collect();
    assert!(
        classes.contains("bridged") && classes.contains("named_breakend"),
        "the fixture's bridged and named calls are calls of record: {classes:?}"
    );
    for (r, row) in rec.iter().zip(&pass) {
        // Whose measurement the support columns are: the pair path's own call, the pair
        // path's values for a pair it rejected under a class-carried call, or the carrying
        // class's fragments on a row the pair path never saw.
        let (cc, pf) = (
            tsv_col(&t, row, "call_class"),
            tsv_col(&t, row, "pair_filter"),
        );
        let want = match (cc, pf) {
            ("pair", _) => "pair",
            (_, "NA") => cc,
            _ => "pair_path_rejected",
        };
        assert_eq!(r["support_from"], want, "{r}");
        for (rk, tk) in [
            ("gene_a", "gene_a"),
            ("gene_b", "gene_b"),
            ("partner_order", "partner_order"),
            ("call_class", "call_class"),
        ] {
            assert_eq!(r[rk], tsv_col(&t, row, tk), "{rk}: {r}");
        }
        assert_eq!(
            r["call_classes"]
                .as_array()
                .unwrap()
                .iter()
                .map(|c| c.as_str().unwrap())
                .collect::<Vec<_>>()
                .join(","),
            tsv_col(&t, row, "call_classes")
        );
        for (rk, tk) in [
            ("supporting_fragments", "supporting_fragments"),
            ("n_spanning_reads", "n_spanning_reads"),
        ] {
            // The report's null is the TSV's NA (C7-048: no pair-path count on the row).
            let v = match &r[rk] {
                serde_json::Value::Null => "NA".to_string(),
                v => v.to_string(),
            };
            assert_eq!(v, tsv_col(&t, row, tk), "{rk}: {r}");
        }
        // 5'::3' only where the TSV makes an order claim.
        let order = tsv_col(&t, row, "partner_order");
        if order == "5to3" || order == "named_5to3" {
            assert_eq!(
                r["five_three"],
                format!(
                    "{}::{}",
                    tsv_col(&t, row, "gene_a"),
                    tsv_col(&t, row, "gene_b")
                )
            );
        } else if tsv_col(&t, row, "named_orientation") != "NA"
            && tsv_col(&t, row, "orientation_conflict") != "yes"
        {
            assert_eq!(r["five_three"], tsv_col(&t, row, "named_orientation"));
        } else {
            assert!(r["five_three"].is_null(), "no order claim: {r}");
        }
    }
    for c in rep["calls"].as_array().unwrap() {
        let (a, b) = (c["gene_a"].as_str().unwrap(), c["gene_b"].as_str().unwrap());
        let rows = tsv_rows(&t, a, b);
        assert_eq!(rows.len(), 1, "{c}");
        assert_eq!(
            (a, b),
            (
                tsv_col(&t, rows[0], "gene_a"),
                tsv_col(&t, rows[0], "gene_b")
            )
        );
        assert_eq!(c["partner_order"], tsv_col(&t, rows[0], "partner_order"));
        assert_eq!(c["call_filter"], tsv_col(&t, rows[0], "filter"));
    }
}

/// A gene pair the pair path and the naming path both found is ONE row carrying both classes,
/// with the pair path's own values and verdict kept and the named evidence beside them.
#[test]
fn a_gene_pair_found_by_two_classes_is_one_row() {
    let dir = TempDir::new().unwrap();
    let fx = build(dir.path());
    let pq = dir.path().join("f.parquet");
    let tsv = dir.path().join("f.tsv");
    let html = dir.path().join("f.html");
    let mut args = inputs(&fx, &pq);
    args.extend([
        "--tsv-output".into(),
        tsv.to_str().unwrap().into(),
        "--fusion-html-report".into(),
        html.to_str().unwrap().into(),
    ]);
    run(&args);
    assert_eq!(
        parquet_cell(&pq, "GENEA", "GENEC", "call_classes"),
        "pair,named_breakend"
    );
    // The pair path's own verdict is PASS (audit 7 C7-043: the fixture's pair reads used to
    // share their 3' end and the junction was rejected `samestart`, so this test branched on the
    // verdict and pinned no PASS pair at all), and the row is the pair's.
    let pair_filter = parquet_cell(&pq, "GENEA", "GENEC", "pair_filter");
    assert_eq!(pair_filter, "PASS");
    assert_eq!(parquet_cell(&pq, "GENEA", "GENEC", "call_class"), "pair");
    assert_eq!(parquet_cell(&pq, "GENEA", "GENEC", "filter"), "PASS");
    assert_ne!(parquet_cell(&pq, "GENEA", "GENEC", "named_id"), "NA");
    let t = std::fs::read_to_string(&tsv).unwrap();
    let rows = tsv_rows(&t, "GENEA", "GENEC");
    assert_eq!(rows.len(), 1, "one TSV row for the pair:\n{t}");
    assert_eq!(tsv_col(&t, rows[0], "call_classes"), "pair,named_breakend");
    assert_eq!(tsv_col(&t, rows[0], "pair_filter"), pair_filter);
    // The report counts the gene pair once in its total.
    let meta = report_meta(&html);
    let parts = meta["n_pass_pair"].as_u64().unwrap()
        + meta["n_pass_bridged"].as_u64().unwrap()
        + meta["n_pass_named"].as_u64().unwrap();
    let pass_rows = t
        .lines()
        .skip(1)
        .filter(|l| l.split('\t').nth(8) == Some("PASS"))
        .count() as u64;
    assert_eq!(meta["n_pass"].as_u64().unwrap(), parts - 1, "{meta}");
    assert!(meta["n_pass"].as_u64().unwrap() <= pass_rows, "{meta}\n{t}");
}

/// Audit 7 C7-102: the report's page script, run on reports of every call-class mix (all three
/// classes, bridged only, named only, pair with named, no call), boots every panel and opens
/// every call without an error (`tests/js/report_boot_harness.js`). A ReferenceError in a branch
/// only one mix reaches (C6-034) otherwise shows only when someone opens such a report. The
/// mixes come from the fixture's reads, kept by name: `ba`/`bb` the bridged arms, `ny` the named
/// tail, `pz`/`nz` the pair junction and its named tail. Node is required when
/// `KINTSUGI_REQUIRE_NODE` is set (CI); elsewhere its absence skips the run, and says so.
#[test]
fn the_report_script_boots_on_every_call_class_mix() {
    use rust_htslib::bam::{self, Read};
    let dir = TempDir::new().unwrap();
    let fx = build(dir.path());
    let records: Vec<bam::Record> = {
        let mut r = bam::Reader::from_path(&fx.bam).unwrap();
        r.records().map(|x| x.unwrap()).collect()
    };
    let header = bam::Header::from_template(bam::Reader::from_path(&fx.bam).unwrap().header());
    let mixes: [(&str, &[&str]); 5] = [
        ("all", &["ba", "bb", "ny", "nz", "pz"]),
        ("bridged", &["ba", "bb"]),
        ("named", &["ny"]),
        ("pair_named", &["nz", "pz"]),
        ("none", &["ny0"]),
    ];
    let mut reports = Vec::new();
    for (tag, keep) in mixes {
        let bam_path = dir.path().join(format!("{tag}.bam"));
        {
            let mut w = bam::Writer::from_path(&bam_path, &header, bam::Format::Bam).unwrap();
            for r in records.iter().filter(|r| {
                let q = std::str::from_utf8(r.qname()).unwrap();
                keep.iter().any(|p| q.starts_with(p))
            }) {
                w.write(r).unwrap();
            }
        }
        let html = dir.path().join(format!("{tag}.html"));
        let mut args = inputs(&fx, &dir.path().join(format!("{tag}.parquet")));
        let at = args.iter().position(|a| a == "--bam").unwrap() + 1;
        args[at] = bam_path.to_str().unwrap().to_string();
        args.extend(["--fusion-html-report".into(), html.to_str().unwrap().into()]);
        run(&args);
        reports.push(html);
    }
    // The mixes are what they say: the classes of each report's calls of record.
    let classes = |h: &Path| -> Vec<String> {
        let mut c: Vec<String> = report_json(h)["calls_of_record"]
            .as_array()
            .unwrap()
            .iter()
            .map(|c| c["call_class"].as_str().unwrap().to_string())
            .collect();
        c.sort();
        c.dedup();
        c
    };
    assert_eq!(classes(&reports[1]), ["bridged"]);
    assert_eq!(classes(&reports[2]), ["named_breakend"]);
    assert!(classes(&reports[4]).is_empty());
    let harness = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/js/report_boot_harness.js");
    match std::process::Command::new("node")
        .arg(&harness)
        .args(&reports)
        .output()
    {
        Ok(out) => assert!(
            out.status.success(),
            "the report script failed on a call-class mix:\n{}{}",
            String::from_utf8_lossy(&out.stdout),
            String::from_utf8_lossy(&out.stderr)
        ),
        Err(_) if std::env::var_os("KINTSUGI_REQUIRE_NODE").is_some() => {
            panic!("node not found, and KINTSUGI_REQUIRE_NODE is set")
        }
        Err(_) => eprintln!("node not found: report boot harness skipped"),
    }
}

/// Audit 7 C7-111: the outputs do not depend on the order of the BAM's records. Several rules
/// read input order (the assembler's first witness, a breakend cluster's first member, a junction
/// merge's last-on-tie), and no test held the order fixed against them. The fixture's BAM is
/// rewritten name-sorted and in reverse, and every text output of the three runs is the same,
/// path-free.
#[test]
fn the_outputs_do_not_depend_on_bam_record_order() {
    use rust_htslib::bam::{self, Read};
    let dir = TempDir::new().unwrap();
    let fx = build(dir.path());
    let records: Vec<bam::Record> = {
        let mut r = bam::Reader::from_path(&fx.bam).unwrap();
        r.records().map(|x| x.unwrap()).collect()
    };
    let header = bam::Header::from_template(bam::Reader::from_path(&fx.bam).unwrap().header());
    let write = |name: &str, recs: &[bam::Record]| -> PathBuf {
        let p = dir.path().join(name);
        let mut w = bam::Writer::from_path(&p, &header, bam::Format::Bam).unwrap();
        for r in recs {
            w.write(r).unwrap();
        }
        p
    };
    let mut by_name = records.clone();
    by_name.sort_by(|a, b| a.qname().cmp(b.qname()));
    let mut reversed = records.clone();
    reversed.reverse();
    let outs = [
        ("tsv", "--tsv-output"),
        ("junctions.tsv", "--fusion-junction-calls"),
        ("contigs.fa", "--fusion-contigs-output"),
        ("breakends.tsv", "--fusion-breakends-output"),
        ("named.tsv", "--fusion-named-breakends-output"),
        ("breakpoints.tsv", "--breakpoints-output"),
        ("vcf", "--vcf-output"),
    ];
    let run_order = |tag: &str, bam_path: &Path| -> Vec<(String, String)> {
        let sub = dir.path().join(tag);
        std::fs::create_dir_all(&sub).unwrap();
        let mut fx2_args = inputs(&fx, &sub.join("c.parquet"));
        let at = fx2_args.iter().position(|a| a == "--bam").unwrap() + 1;
        fx2_args[at] = bam_path.to_str().unwrap().to_string();
        for (ext, flag) in outs {
            fx2_args.push(flag.to_string());
            fx2_args.push(sub.join(format!("c.{ext}")).to_str().unwrap().to_string());
        }
        run(&fx2_args);
        outs.iter()
            .map(|(ext, _)| {
                let text = std::fs::read_to_string(sub.join(format!("c.{ext}"))).unwrap();
                // Paths (the BAM's included) are run identity, not output.
                let body: String = text
                    .lines()
                    .filter(|l| !l.starts_with("##") || !l.contains(dir.path().to_str().unwrap()))
                    .map(|l| format!("{l}\n"))
                    .collect();
                (ext.to_string(), body)
            })
            .collect()
    };
    let base = run_order("coord", &fx.bam);
    for (tag, recs) in [("name", &by_name), ("reverse", &reversed)] {
        let p = write(&format!("{tag}.bam"), recs);
        let got = run_order(tag, &p);
        for ((ext, want), (_, have)) in base.iter().zip(&got) {
            assert_eq!(want, have, "{tag}-ordered BAM: c.{ext} differs");
        }
    }
}

/// Which outputs a run asks for never changes its calls: the parquet is byte-identical whether it
/// is the only output or one of many, and so is the calls TSV between two selections.
#[test]
fn calls_are_identical_whatever_outputs_are_requested() {
    let dir = TempDir::new().unwrap();
    let fx = build(dir.path());
    let p = |n: &str| dir.path().join(n).to_str().unwrap().to_string();

    let selections: Vec<Vec<String>> = vec![
        Vec::new(),
        vec![
            "--tsv-output".into(),
            p("b.tsv"),
            "--vcf-output".into(),
            p("b.vcf"),
        ],
        [
            "--tsv-output",
            &p("c.tsv"),
            "--vcf-output",
            &p("c.vcf"),
            "--fusion-html-report",
            &p("c.html"),
            "--fusion-breakends-output",
            &p("c.breakends.tsv"),
            "--fusion-named-breakends-output",
            &p("c.named.tsv"),
            "--fusion-junction-calls",
            &p("c.junctions.tsv"),
            "--fusion-contigs-output",
            &p("c.contigs.fa"),
            "--fusion-fragments-output",
            &p("c.fragments.tsv"),
            "--reads-output",
            &p("c.evidence.bam"),
        ]
        .iter()
        .map(|s| s.to_string())
        .collect(),
    ];
    let mut parquets = Vec::new();
    for (i, sel) in selections.iter().enumerate() {
        let pq = dir.path().join(format!("{i}.parquet"));
        let mut args = inputs(&fx, &pq);
        args.extend(sel.iter().cloned());
        run(&args);
        parquets.push(pq);
    }
    let rows0 = parquet_rows(&parquets[0]);
    assert!(
        rows0.iter().any(|r| r.contains("\"bridged\""))
            && rows0.iter().any(|r| r.contains("named_breakend")),
        "every class is present with the parquet as the only output:\n{}",
        rows0.join("\n")
    );
    for pq in &parquets[1..] {
        assert_eq!(
            parquet_rows(pq),
            rows0,
            "parquet rows differ across output selections"
        );
        assert_eq!(
            std::fs::read(pq).unwrap(),
            std::fs::read(&parquets[0]).unwrap(),
            "parquet bytes differ across output selections"
        );
    }
    // The contig columns are filled only when the contigs FASTA is requested (they describe
    // that output); every other column is the same whatever else was asked for.
    let calls_cols = |path: String| -> Vec<String> {
        let t = std::fs::read_to_string(path).unwrap();
        let keep: Vec<bool> = t
            .lines()
            .next()
            .unwrap()
            .split('\t')
            .map(|h| !h.starts_with("contig_"))
            .collect();
        t.lines()
            .map(|l| {
                l.split('\t')
                    .zip(&keep)
                    .filter(|(_, k)| **k)
                    .map(|(f, _)| f)
                    .collect::<Vec<_>>()
                    .join("\t")
            })
            .collect()
    };
    assert_eq!(
        calls_cols(p("b.tsv")),
        calls_cols(p("c.tsv")),
        "calls TSV differs across output selections"
    );
    // Explicitly turning a class off is a different call set, and says so.
    let pq = dir.path().join("off.parquet");
    let mut args = inputs(&fx, &pq);
    args.extend(["--breakends".into(), "false".into()]);
    run(&args);
    assert!(!parquet_rows(&pq).iter().any(|r| r.contains("\"bridged\"")));
}

/// The same input gives byte-identical calls TSV, parquet, contigs FASTA and VCF run to run and
/// across `--threads`: nothing that reaches an output or a verdict may follow a hash map's
/// per-process iteration order. The shortarm floor is set, so the reference arm runs (which
/// `anatomy::decompose` computes) are measured and stamped on the contigs.
#[test]
fn outputs_are_byte_identical_run_to_run_and_across_threads() {
    let dir = TempDir::new().unwrap();
    let fx = build(dir.path());
    let names = ["calls.tsv", "calls.parquet", "contigs.fa", "calls.vcf"];
    let mut runs: Vec<(String, Vec<Vec<u8>>)> = Vec::new();
    for (tag, threads) in [("a", "1"), ("b", "1"), ("c", "4"), ("d", "4")] {
        let p = |n: &str| dir.path().join(format!("{tag}.{n}"));
        let mut args = inputs(&fx, &p("calls.parquet"));
        args.extend(
            [
                "--tsv-output",
                p("calls.tsv").to_str().unwrap(),
                "--fusion-contigs-output",
                p("contigs.fa").to_str().unwrap(),
                "--vcf-output",
                p("calls.vcf").to_str().unwrap(),
                "--min-arm-kmer-run",
                "6",
                "--threads",
                threads,
            ]
            .iter()
            .map(|s| s.to_string()),
        );
        run(&args);
        runs.push((
            format!("{tag} (--threads {threads})"),
            names.iter().map(|n| std::fs::read(p(n)).unwrap()).collect(),
        ));
    }
    let contigs = String::from_utf8_lossy(&runs[0].1[2]).to_string();
    assert!(
        contigs.contains("run_ref_a="),
        "the arm runs are measured:\n{contigs}"
    );
    // Same `--threads`: every file byte for byte. Across `--threads`: the provenance record
    // (parquet metadata, VCF header) states the thread count, so there the parquet's ROWS and the
    // VCF minus its `##kintsugi_threads=` line must match; the TSV and FASTA are byte-identical.
    for (j, (label, files)) in runs.iter().enumerate().skip(1) {
        let base = if j < 2 { 0 } else { 2 };
        for (i, n) in names.iter().enumerate() {
            assert!(
                files[i] == runs[base].1[i],
                "{n} differs between {} and {label}",
                runs[base].0
            );
            if *n == "calls.vcf" {
                let strip = |b: &[u8]| -> String {
                    String::from_utf8_lossy(b)
                        .lines()
                        .filter(|l| !l.starts_with("##kintsugi_threads="))
                        .collect::<Vec<_>>()
                        .join("\n")
                };
                assert_eq!(
                    strip(&files[i]),
                    strip(&runs[0].1[i]),
                    "VCF differs between {} and {label}",
                    runs[0].0
                );
            } else if *n != "calls.parquet" {
                assert!(
                    files[i] == runs[0].1[i],
                    "{n} differs between {} and {label}",
                    runs[0].0
                );
            }
        }
    }
    assert_eq!(
        parquet_rows(&dir.path().join("a.calls.parquet")),
        parquet_rows(&dir.path().join("c.calls.parquet")),
        "parquet rows differ across --threads"
    );
}

/// The build's identity is masked before hashing: the provenance and the VCF header record the
/// commit and dirty flag (`kintsugi_commit`, `kintsugi_dirty`, and `##source`, which carries the
/// `--version` line), and the fixture's artifacts, built by this binary, record it as their
/// builder (`*_builder_commit`, `*_builder_dirty`). All change with every commit and with
/// uncommitted edits without any output having changed. The version is kept.
const BUILD_IDENTITY_KEYS: [&str; 8] = [
    "kintsugi_commit",
    "kintsugi_dirty",
    "index_builder_commit",
    "index_builder_dirty",
    "reference_kmers_builder_commit",
    "reference_kmers_builder_dirty",
    "reference_positions_builder_commit",
    "reference_positions_builder_dirty",
];

fn mask_build_identity(text: &str) -> String {
    let mut out = String::with_capacity(text.len());
    for line in text.split_inclusive('\n') {
        let mut l = line.to_string();
        // VCF header: `##source=kintsugi <version> (commit <c>, dirty: <d>)`.
        if l.starts_with("##source=") {
            if let (Some(i), Some(j)) = (l.find(" (commit "), l.rfind(')')) {
                l.replace_range(i + 2..j, "<MASKED>");
            }
        }
        for key in BUILD_IDENTITY_KEYS {
            // VCF header: `##kintsugi_<key>=<value>` (a `kintsugi_` key keeps its prefix once).
            let vcf = format!(
                "##kintsugi_{}=",
                key.strip_prefix("kintsugi_").unwrap_or(key)
            );
            if let Some(rest) = l.strip_prefix(&vcf) {
                let nl = if rest.ends_with('\n') { "\n" } else { "" };
                l = format!("{vcf}<MASKED>{nl}");
            }
            // JSON: `"<key>": "<value>"`.
            let json = format!("\"{key}\": \"");
            if let Some(i) = l.find(&json) {
                let start = i + json.len();
                if let Some(len) = l[start..].find('"') {
                    l.replace_range(start..start + len, "<MASKED>");
                }
            }
        }
        out.push_str(&l);
    }
    out
}

/// FNV-1a, 64 bit: a stable content hash with no dependency.
fn fnv64(bytes: &[u8]) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for &b in bytes {
        h ^= b as u64;
        h = h.wrapping_mul(0x0000_0100_0000_01b3);
    }
    h
}

/// An evidence BAM's content as a canonical text, and its record counts.
struct EvidenceBam {
    text: String,
    n_records: usize,
    /// XC-tagged: second-pass recruits.
    n_xc: usize,
    /// BK-tagged: every record of a breakend or named-breakend member fragment, whichever step
    /// wrote it (second-pass recruits included).
    n_bk: usize,
    /// FM-tagged: reads whose mate is in the BAM with its own layout track.
    n_fm: usize,
}

impl EvidenceBam {
    /// The pinned rows, under `prefix`: the content hash (after `tmp` is replaced by `<TMP>`),
    /// then the counts.
    fn pin_rows(&self, prefix: &str, tmp: &[String]) -> String {
        let mut text = self.text.clone();
        for t in tmp {
            text = text.replace(t.as_str(), "<TMP>");
        }
        format!(
            "{prefix}.records\t{:016x}\n{prefix}.n_records\t{}\n{prefix}.n_xc_records\t{}\n\
             {prefix}.n_bk_records\t{}\n{prefix}.n_fm_records\t{}\n",
            fnv64(text.as_bytes()),
            self.n_records,
            self.n_xc,
            self.n_bk,
            self.n_fm
        )
    }
}

/// An evidence BAM's content ([`EvidenceBam`]).
///
/// The text holds the header's `@SQ` lines, then every record in file order: QNAME, FLAG, RNAME,
/// POS, MAPQ, CIGAR, RNEXT, PNEXT, TLEN, SEQ, QUAL, and all aux tags sorted by tag name, each with
/// its BAM type and value. Hashing it catches any change in which reads the evidence BAM holds,
/// in their order, or in their tags. It is decoded content, not the file's bytes, so it is robust
/// to the BGZF compression library and level; and no other header line is read, so the `@PG`/
/// `@CO` lines (version, commit, command line, paths) cannot move it. The `.bai` is not read.
fn evidence_bam_content(path: &Path) -> EvidenceBam {
    use rust_htslib::bam::{record::Aux, Read};
    use std::fmt::Write;
    fn arr<T: std::fmt::Display>(t: char, v: impl Iterator<Item = T>) -> String {
        let v: Vec<String> = v.map(|x| x.to_string()).collect();
        format!("B:{t}:{}", v.join(","))
    }
    let mut r = rust_htslib::bam::Reader::from_path(path).unwrap();
    let header = r.header().clone();
    let mut text = String::new();
    for l in String::from_utf8_lossy(header.as_bytes()).lines() {
        if l.starts_with("@SQ\t") {
            text.push_str(l);
            text.push('\n');
        }
    }
    let name = |tid: i32| -> String {
        if tid < 0 {
            "*".into()
        } else {
            String::from_utf8_lossy(header.tid2name(tid as u32)).into_owned()
        }
    };
    let (mut n, mut n_xc, mut n_bk, mut n_fm) = (0, 0, 0, 0);
    for rec in r.records() {
        let rec = rec.unwrap();
        n += 1;
        let mut tags: Vec<([u8; 2], String)> = rec
            .aux_iter()
            .map(|x| {
                let (tag, v) = x.unwrap();
                let v = match v {
                    Aux::Char(c) => format!("A:{}", c as char),
                    Aux::I8(x) => format!("c:{x}"),
                    Aux::U8(x) => format!("C:{x}"),
                    Aux::I16(x) => format!("s:{x}"),
                    Aux::U16(x) => format!("S:{x}"),
                    Aux::I32(x) => format!("i:{x}"),
                    Aux::U32(x) => format!("I:{x}"),
                    Aux::Float(x) => format!("f:{x}"),
                    Aux::Double(x) => format!("d:{x}"),
                    Aux::String(x) => format!("Z:{x}"),
                    Aux::HexByteArray(x) => format!("H:{x}"),
                    Aux::ArrayI8(a) => arr('c', a.iter()),
                    Aux::ArrayU8(a) => arr('C', a.iter()),
                    Aux::ArrayI16(a) => arr('s', a.iter()),
                    Aux::ArrayU16(a) => arr('S', a.iter()),
                    Aux::ArrayI32(a) => arr('i', a.iter()),
                    Aux::ArrayU32(a) => arr('I', a.iter()),
                    Aux::ArrayFloat(a) => arr('f', a.iter()),
                };
                ([tag[0], tag[1]], v)
            })
            .collect();
        tags.sort_by_key(|(t, _)| *t);
        n_xc += tags.iter().any(|(t, _)| t == b"XC") as usize;
        n_bk += tags.iter().any(|(t, _)| t == b"BK") as usize;
        n_fm += tags.iter().any(|(t, _)| t == b"FM") as usize;
        write!(
            text,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t",
            String::from_utf8_lossy(rec.qname()),
            rec.flags(),
            name(rec.tid()),
            rec.pos(),
            rec.mapq(),
            rec.cigar(),
            name(rec.mtid()),
            rec.mpos(),
            rec.insert_size(),
            String::from_utf8_lossy(&rec.seq().as_bytes()),
        )
        .unwrap();
        let qual: Vec<String> = rec.qual().iter().map(|q| q.to_string()).collect();
        text.push_str(&qual.join(","));
        for (t, v) in &tags {
            write!(text, "\t{}{}:{v}", t[0] as char, t[1] as char).unwrap();
        }
        text.push('\n');
    }
    EvidenceBam {
        text,
        n_records: n,
        n_xc,
        n_bk,
        n_fm,
    }
}

/// The recruit case for the pinned evidence BAM: a junction carried by two paired molecules,
/// whose mates are each fusion-supporting (so both carry `FL` and therefore `FM`), and two
/// unpaired fragments that cross the junction by fewer than k bases into the partner. Those carry
/// no partner k-mer, so pass 1 cannot admit them, but they carry the junction's genome-novel
/// k-mers and the second pass recruits them (`XC`). Writes the fixture under `dir` and returns
/// the `fusions` arguments, outputs other than the parquet left to the caller.
fn recruit_fixture(dir: &Path) -> Vec<String> {
    use rust_htslib::bam;
    use rust_htslib::bam::record::{Cigar, CigarString};
    let lead = gen_seq(301, 100);
    let gene_a = gen_seq(303, 300); // chr1:101-400
    let mid = gen_seq(305, 200);
    let gene_b = gen_seq(307, 300); // chr1:601-900
    let tail = gen_seq(309, 100);
    let genome = [&lead[..], &gene_a[..], &mid[..], &gene_b[..], &tail[..]].concat();
    let fasta = dir.join("ref.fa");
    std::fs::write(
        &fasta,
        format!(">chr1\n{}\n", String::from_utf8_lossy(&genome)),
    )
    .unwrap();
    std::fs::write(
        dir.join("ref.fa.fai"),
        format!("chr1\t{0}\t6\t{0}\t{1}\n", genome.len(), genome.len() + 1),
    )
    .unwrap();
    let gtf = dir.join("genes.gtf");
    std::fs::write(
        &gtf,
        "chr1\tt\tgene\t101\t400\t.\t+\t.\tgene_name \"GENEA\";\n\
         chr1\tt\tgene\t601\t900\t.\t+\t.\tgene_name \"GENEB\";\n",
    )
    .unwrap();

    let junction = [&gene_a[240..300], &gene_b[0..60]].concat();
    let mut header = bam::Header::new();
    let mut sq = bam::header::HeaderRecord::new(b"SQ");
    sq.push_tag(b"SN", "chr1");
    sq.push_tag(b"LN", genome.len() as i64);
    header.push_record(&sq);
    let mut recs: Vec<bam::Record> = Vec::new();
    let mut push = |name: &str, seq: &[u8], flags: u16, pos: Option<i64>| {
        let mut rec = bam::Record::new();
        let qual = vec![30u8; seq.len()];
        match pos {
            Some(p) => {
                let cigar = CigarString(vec![Cigar::Match(seq.len() as u32)]);
                rec.set(name.as_bytes(), Some(&cigar), seq, &qual);
                rec.set_tid(0);
                rec.set_pos(p);
                rec.set_mapq(60);
            }
            None => {
                rec.set(name.as_bytes(), None, seq, &qual);
                rec.set_tid(-1);
                rec.set_pos(-1);
            }
        }
        rec.set_mtid(-1);
        rec.set_mpos(-1);
        rec.set_flags(flags);
        recs.push(rec);
    };
    // Two molecules (two records per start, for assembly coverage), each paired: read 1 spans
    // the junction, read 2 is gene B further on, read as an FR mate reads it.
    for i in 0..4usize {
        let start = (i / 2) * 4;
        let mate = revcomp(&gene_b[100 + 10 * i..220 + 10 * i]);
        push(
            &format!("span{i}"),
            &junction[start..],
            0x1 | 0x4 | 0x8 | 0x40,
            None,
        );
        push(&format!("span{i}"), &mate, 0x1 | 0x4 | 0x8 | 0x80, None);
    }
    // The recruits: mapped, unpaired, 10 bases into gene B (under k), at distinct starts.
    for i in 0..2usize {
        let short = [&gene_a[200 + i * 7..300], &gene_b[0..10]].concat();
        push(&format!("acr{i}"), &short, 0, Some(300 + 7 * i as i64));
    }
    recs.sort_by_key(|r| (if r.tid() < 0 { i32::MAX } else { r.tid() }, r.pos()));
    let bam_path = dir.join("r.bam");
    {
        let mut w = bam::Writer::from_path(&bam_path, &header, bam::Format::Bam).unwrap();
        for r in &recs {
            w.write(r).unwrap();
        }
    }
    bam::index::build(&bam_path, None, bam::index::Type::Bai, 1).unwrap();

    let index = dir.join("idx.duckdb");
    common::assert_kintsugi_success(&[
        "build-fusion-index",
        "--gene-annotation",
        gtf.to_str().unwrap(),
        "--fasta",
        fasta.to_str().unwrap(),
        "--min-gene-kmers",
        "1",
        "--output",
        index.to_str().unwrap(),
    ]);
    let filter = dir.join("ref.duckdb");
    common::assert_kintsugi_success(&[
        "build-reference-kmers",
        "--fasta",
        fasta.to_str().unwrap(),
        "--output",
        filter.to_str().unwrap(),
        "--bits-per-kmer",
        "16",
    ]);
    common::fusions_args(&[
        "--bam",
        bam_path.to_str().unwrap(),
        "--index",
        index.to_str().unwrap(),
        "--reference-kmers",
        filter.to_str().unwrap(),
        "--second-pass",
        "true",
        "--breakends",
        "false",
        "--breakend-names",
        "false",
        "--sample-id",
        "S1",
        "--output",
        "r.parquet",
        "--min-supporting-fragments",
        "1",
        "--min-kmer-hits",
        "1",
        "--min-contig-molecules",
        "3",
    ])
}

/// The fusion outputs are pinned: `experimental` subcommands (and any change that is not meant to
/// move a fusion call) must leave every `fusions` output of the fixture byte-identical under the
/// binary's own defaults.
///
/// Each output's hash, after the run's temporary directory is replaced by `<TMP>` and the build
/// commit and dirty flag are masked, must equal the one in `tests/fusion_output_hashes.tsv`. The HTML report is left out (it embeds the build
/// commit) and so is the parquet, whose content the text outputs carry. The evidence BAM is
/// pinned by the hash of its decoded content ([`evidence_bam_content`]), not its bytes, with its
/// record count, XC-tagged (second-pass recruit) count and BK-tagged (breakend or named member,
/// every record) count beside it, so a failure says what moved.
///
/// The `BK` tags are pinned as they are, inside the content hash. Their values are positional
/// (a breakend's number counts the clusters below the floor too, and a bridged call's comes from
/// chaining), so a later change on the breakend side can renumber them with no read added or
/// lost. Such a BK-only change is a documented re-pin, not a membership change: when only the
/// content hash moves and the record and XC-recruit counts hold, check the diff of the `BK`
/// values and re-pin; when a count moves, the evidence BAM's membership changed.
///
/// A second case, `r.reads.bam` ([`recruit_fixture`]), pins only an evidence BAM, the same way.
/// The main fixture has no second-pass recruit and no paired read, so its evidence BAM carries no
/// `XC` and no `FM`; this case exists to catch a change confined to the recruits or to `FM`, and
/// asserts it still has both. Expected re-pins: the pending recruit work (C6-010, C6-113) changes
/// which recruits are credited by design, so when it merges this pin moves, and the commit says
/// why.
///
/// A change that is MEANT to move fusion outputs regenerates the file with
/// `KINTSUGI_UPDATE_FUSION_HASHES=1 cargo test --test call_rows fusion_outputs_match` and the
/// new hashes are reviewed in the diff. A version bump moves the provenance and VCF hashes.
/// The run record (v0.1.31 decisions 1-9) states what the run read and found, every value copied
/// from an output the run also wrote: the input's SHA-256 of its bytes, the build and artifact
/// identities from the provenance, the coverage from the QC JSON, one summary per PASS calls row
/// (by row, in the calls TSV's order) and the limits with docs/LIMITATIONS.md's IDs. It is written
/// on every run, named from --output.
#[test]
fn the_run_record_copies_what_the_other_outputs_say() {
    use sha2::{Digest, Sha256};
    let dir = TempDir::new().unwrap();
    let fx = build(dir.path());
    let d = dir.path().join("run");
    std::fs::create_dir_all(&d).unwrap();
    let mut args: Vec<String> = vec![
        "fusions".into(),
        "--require-artifact-fingerprints".into(),
        "false".into(),
    ];
    args.extend(inputs(&fx, Path::new("c.parquet")));
    for (flag, name) in [
        ("--tsv-output", "c.tsv"),
        ("--fusion-qc-output", "c.qc.json"),
        ("--vcf-output", "c.vcf"),
    ] {
        args.push(flag.into());
        args.push(name.into());
    }
    let o = std::process::Command::new(env!("CARGO_BIN_EXE_kintsugi"))
        .args(&args)
        .current_dir(&d)
        .output()
        .unwrap();
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let json = |n: &str| -> serde_json::Value {
        serde_json::from_str(&std::fs::read_to_string(d.join(n)).unwrap()).unwrap()
    };
    let rec = json("c.run_record.json");
    let prov = json("c.provenance.json");
    let qc = json("c.qc.json");

    assert_eq!(rec["record_format"], 1);
    assert_eq!(rec["kintsugi"]["version"], env!("CARGO_PKG_VERSION"));
    assert_eq!(rec["kintsugi"]["commit"], prov["kintsugi_commit"]);
    assert_eq!(rec["sample_id"], "S1");
    assert_eq!(rec["provenance"], "c.provenance.json");
    // The input as Kintsugi measured it.
    let bytes = std::fs::read(&fx.bam).unwrap();
    let want: String = Sha256::digest(&bytes)
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect();
    let input = &rec["inputs"][0];
    assert_eq!(input["sha256"], want.as_str());
    assert_eq!(input["bytes"], bytes.len() as u64);
    assert_eq!(rec["inputs"].as_array().unwrap().len(), 1);
    // Artifact identities: the provenance's, copied.
    let art = rec["artifacts"].as_object().unwrap();
    for k in [
        "index_fingerprint",
        "reference_kmers_fingerprint",
        "reference_positions_fingerprint",
    ] {
        assert_eq!(art[k], prov[k], "{k}");
    }
    // Coverage: the QC JSON's own values.
    assert_eq!(rec["coverage"]["census"], qc["census"]);
    assert_eq!(rec["coverage"]["gene_coverage"], qc["gene_coverage"]);
    // One summary per PASS row of the calls TSV, by row.
    let tsv = std::fs::read_to_string(d.join("c.tsv")).unwrap();
    let mut lines = tsv.lines().filter(|l| !l.starts_with('#'));
    let hdr: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let col = |n: &str| hdr.iter().position(|h| *h == n).unwrap();
    let pass: Vec<(usize, String, String, String)> = lines
        .enumerate()
        .filter_map(|(i, l)| {
            let f: Vec<&str> = l.split('\t').collect();
            (f[col("filter")] == "PASS").then(|| {
                (
                    i,
                    f[col("gene_a")].into(),
                    f[col("gene_b")].into(),
                    f[col("call_class")].into(),
                )
            })
        })
        .collect();
    assert!(
        pass.len() >= 2,
        "the fixture has PASS calls of more than one class: {pass:?}"
    );
    let calls = rec["calls"].as_array().unwrap();
    let got: Vec<(usize, String, String, String)> = calls
        .iter()
        .map(|c| {
            (
                c["row"].as_u64().unwrap() as usize,
                c["gene_a"].as_str().unwrap().into(),
                c["gene_b"].as_str().unwrap().into(),
                c["call_class"].as_str().unwrap().into(),
            )
        })
        .collect();
    assert_eq!(got, pass, "the record's calls are the TSV's PASS rows");
    let n: u64 = rec["n_calls"]
        .as_object()
        .unwrap()
        .values()
        .map(|v| v.as_u64().unwrap())
        .sum();
    assert_eq!(n as usize, pass.len());
    // Limits: classes from the provenance, settings with the provenance's values, the page's IDs.
    let lim = &rec["limits"];
    let ran = |c: &str| {
        lim["call_classes"]
            .as_array()
            .unwrap()
            .iter()
            .find(|x| x["class"] == c)
            .unwrap()["ran"]
            .clone()
    };
    assert_eq!(
        ran("bridged"),
        serde_json::Value::Bool(prov["breakends"] == "true")
    );
    assert_eq!(
        ran("named_breakend"),
        serde_json::Value::Bool(prov["breakend_names"] == "true")
    );
    let setting = |k: &str| {
        lim["settings"]
            .as_array()
            .unwrap()
            .iter()
            .find(|x| x["key"] == k)
            .map(|x| x["value"].clone())
    };
    assert_eq!(
        setting("min_contig_molecules"),
        Some(prov["min_contig_molecules"].clone())
    );
    let ids: Vec<&str> = lim["limitations"]
        .as_array()
        .unwrap()
        .iter()
        .map(|x| x["id"].as_str().unwrap())
        .collect();
    assert_eq!(ids.first(), Some(&"L1"));
    assert!(ids.len() >= 16);
    // Breakpoints: exactly the VCF's PASS call records, both ways (ID, CHROM, POS, CIPOS).
    let vcf = std::fs::read_to_string(d.join("c.vcf")).unwrap();
    let mut want: Vec<(String, String, i64, Option<String>)> = vcf
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| l.split('\t').collect::<Vec<_>>())
        .filter(|f| f[6] == "PASS")
        .map(|f| {
            let cipos = f[7]
                .split(';')
                .find_map(|kv| kv.strip_prefix("CIPOS="))
                .map(String::from);
            (
                f[2].to_string(),
                f[0].to_string(),
                f[1].parse().unwrap(),
                cipos,
            )
        })
        .collect();
    let mut got: Vec<(String, String, i64, Option<String>)> = calls
        .iter()
        .flat_map(|c| {
            c["breakpoints"]
                .as_array()
                .expect("breakpoints with --reference")
                .clone()
        })
        .map(|e| {
            let cipos = e["cipos"].as_array().map(|a| format!("{},{}", a[0], a[1]));
            (
                e["id"].as_str().unwrap().into(),
                e["chrom"].as_str().unwrap().into(),
                e["pos"].as_i64().unwrap(),
                cipos,
            )
        })
        .collect();
    want.sort();
    got.sort();
    assert!(!want.is_empty(), "the fixture's VCF has PASS records");
    assert_eq!(
        got, want,
        "the record's breakpoints are the VCF's PASS records"
    );
    // The manifest: every other output, its size and SHA-256 as on disk; not the record itself.
    let mut listed: Vec<String> = rec["outputs"]
        .as_array()
        .unwrap()
        .iter()
        .map(|o| {
            let p = o["path"].as_str().unwrap();
            let bytes = std::fs::read(d.join(p)).unwrap();
            let sha: String = Sha256::digest(&bytes)
                .iter()
                .map(|b| format!("{b:02x}"))
                .collect();
            assert_eq!(o["sha256"], sha.as_str(), "{p}");
            assert_eq!(o["bytes"], bytes.len() as u64, "{p}");
            p.to_string()
        })
        .collect();
    listed.sort();
    assert_eq!(
        listed,
        [
            "c.parquet",
            "c.provenance.json",
            "c.qc.json",
            "c.tsv",
            "c.vcf"
        ],
        "every output the run wrote, the record excluded"
    );
}

#[test]
fn fusion_outputs_match_the_pinned_hashes() {
    let dir = TempDir::new().unwrap();
    let fx = build(dir.path());
    let outs: &[(&str, &str)] = &[
        ("--tsv-output", "c.tsv"),
        ("--fusion-junction-calls", "c.junctions.tsv"),
        ("--fusion-contigs-output", "c.contigs.fa"),
        ("--fusion-vaf-output", "c.vaf.tsv"),
        ("--fusion-qc-output", "c.qc.json"),
        ("--fusion-breakends-output", "c.breakends.tsv"),
        ("--fusion-named-breakends-output", "c.named.tsv"),
        ("--fusion-novel-kmers-output", "c.novel.tsv"),
        ("--fusion-seams-output", "c.seams.tsv"),
        ("--fusion-molecules-output", "c.molecules.tsv"),
        ("--fusion-fragments-output", "c.fragments.tsv"),
        ("--breakpoints-output", "c.breakpoints.tsv"),
        ("--kmer-hits-output", "c.kmer_hits.tsv"),
        ("--vcf-output", "c.vcf"),
        ("--reads-output", "c.reads.bam"),
    ];
    let d = dir.path().join("run");
    std::fs::create_dir_all(&d).unwrap();
    let mut args: Vec<String> = vec![
        "fusions".into(),
        // stride-1 fixture sidecar, which the identity gate (on by default) refuses: common::PINNED
        "--require-artifact-fingerprints".into(),
        "false".into(),
    ];
    args.extend(inputs(&fx, Path::new("c.parquet")));
    for (flag, name) in outs {
        args.push(flag.to_string());
        args.push(name.to_string());
    }
    let o = std::process::Command::new(env!("CARGO_BIN_EXE_kintsugi"))
        .args(&args)
        .current_dir(&d)
        .env("SOURCE_DATE_EPOCH", "1700000000")
        .output()
        .unwrap();
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let tmp: Vec<String> = [dir.path().to_path_buf(), dir.path().canonicalize().unwrap()]
        .iter()
        .map(|p| p.to_string_lossy().into_owned())
        .collect();
    let mut got = String::from(
        "# file\tfnv64 (tmp dir replaced by <TMP>); `.n_` rows are evidence-BAM record counts\n",
    );
    let text_outs = outs
        .iter()
        .map(|(_, n)| *n)
        .filter(|n| !n.ends_with(".bam"));
    for name in text_outs.chain(["c.provenance.json"]) {
        let mut text = String::from_utf8(std::fs::read(d.join(name)).unwrap()).unwrap();
        for t in &tmp {
            text = text.replace(t.as_str(), "<TMP>");
        }
        // qc.json's run_resources (peak memory, threads, wall time) varies run to run.
        let text = common::mask_run_resources(&mask_build_identity(&text));
        // Every key once in each, and the VCF's `##source` besides.
        let n_masked = match name {
            "c.vcf" => BUILD_IDENTITY_KEYS.len() + 1,
            "c.provenance.json" => BUILD_IDENTITY_KEYS.len(),
            _ => 0,
        };
        assert_eq!(
            text.matches("<MASKED>").count(),
            n_masked,
            "{name} must carry the commits and dirty flags the mask removes"
        );
        got.push_str(&format!("{name}\t{:016x}\n", fnv64(text.as_bytes())));
    }
    // The VCF's PASS records are pinned on their own, before any regeneration below can return
    // (audit 6, C6-026): the rejected candidates the VCF writes beside them are additions, so
    // the calls a consumer selects with `bcftools view -f PASS` are pinned (their count and the
    // fnv64 of their lines): the bridged fusion's four records, the two named calls' four, and
    // the pair junction's two. *Audit 7 C7-043:* the pair reads shared one 3' end, so the junction
    // was rejected `samestart` under the defaults and no PASS pair record was pinned (8 records,
    // 198c8b3d583600ef, as 3c9fbf5 wrote them); the named call through the junction now links it
    // (`KS_NAME_JUNCTION=J1`). The rejected-junction case is
    // `a_named_pass_record_is_the_same_beside_a_rejected_junction` (`build_with(.., true)`).
    // *Audit 7 C7-062:* J1's contig is stored GENEA-first but GENEC is its 5' gene, so its
    // `KS_CONTIG` is now written reverse-complemented, 5'→3' (792cf9098c1ac387 before); the
    // two J1 records' `KS_CONTIG` is the only field that moved.
    let vcf = std::fs::read_to_string(d.join("c.vcf")).unwrap();
    let pass: String = vcf
        .lines()
        .filter(|l| !l.starts_with('#') && l.split('\t').nth(6) == Some("PASS"))
        .map(|l| format!("{l}\n"))
        .collect();
    assert_eq!(
        (
            pass.lines().count(),
            format!("{:016x}", fnv64(pass.as_bytes()))
        ),
        (10, "7eb4dc2165f598d9".to_string()),
        "the VCF's PASS records moved:\n{pass}"
    );

    got.push_str(&evidence_bam_content(&d.join("c.reads.bam")).pin_rows("c.reads.bam", &tmp));

    // The recruit case: its evidence BAM only.
    let rd = dir.path().join("recruit");
    std::fs::create_dir_all(&rd).unwrap();
    let mut args = recruit_fixture(&rd);
    args.extend(["--reads-output".into(), "r.reads.bam".into()]);
    let o = std::process::Command::new(env!("CARGO_BIN_EXE_kintsugi"))
        .args(&args)
        .current_dir(&rd)
        .env("SOURCE_DATE_EPOCH", "1700000000")
        .output()
        .unwrap();
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let r = evidence_bam_content(&rd.join("r.reads.bam"));
    assert!(
        r.n_xc > 0 && r.n_fm > 0,
        "the recruit case must keep XC-tagged recruits ({}) and FM-tagged mates ({})",
        r.n_xc,
        r.n_fm
    );
    got.push_str(&r.pin_rows("r.reads.bam", &tmp));
    let pinned = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fusion_output_hashes.tsv");
    if std::env::var("KINTSUGI_UPDATE_FUSION_HASHES").as_deref() == Ok("1") {
        std::fs::write(&pinned, &got).unwrap();
        return;
    }
    let want = std::fs::read_to_string(&pinned).unwrap_or_default();
    assert_eq!(
        want,
        got,
        "a fusions output changed. If that is intended, regenerate {} and review the diff",
        pinned.display()
    );
}

/// A named PASS record does not change because a rejected junction is written beside it (audit
/// 6, C6-026). On this fixture the one junction is rejected (`samestart`) and the two named calls
/// are PASS: the default `--vcf-output` writes the rejected junction (and any placed tail that was
/// not named) beside the named records, `--vcf-pass-only` writes the calls alone, and every
/// record of the pass-only file — the named ones included, `KS_NAME_JUNCTION` and all — is the
/// same line in the default file. `KS_NAME_JUNCTION` links only a junction a call is written
/// through (a PASS or `junction_span` record), so a rejected junction can gain no named link.
/// The pass-only records are the ones v0.1.25's candidate wrote (count and fnv64 pinned, as
/// `fusion_outputs_match_the_pinned_hashes` pins the default file's PASS records).
#[test]
fn a_named_pass_record_is_the_same_beside_a_rejected_junction() {
    let dir = TempDir::new().unwrap();
    let fx = build_with(dir.path(), true);
    let mut texts = Vec::new();
    for (tag, extra) in [("full", None), ("pass_only", Some("--vcf-pass-only"))] {
        let vcf = dir.path().join(format!("{tag}.vcf"));
        let mut args = inputs(&fx, &dir.path().join(format!("{tag}.parquet")));
        // VAF too, as the pinned run asks for it (it adds the VF/AF sample fields).
        let vaf = dir.path().join(format!("{tag}.vaf.tsv"));
        args.extend([
            "--vcf-output".to_string(),
            vcf.to_str().unwrap().to_string(),
            "--fusion-vaf-output".to_string(),
            vaf.to_str().unwrap().to_string(),
        ]);
        args.extend(extra.map(str::to_string));
        // The binary's own defaults, as the pinned run uses them: under them the
        // fixture's junction is rejected.
        let o = std::process::Command::new(env!("CARGO_BIN_EXE_kintsugi"))
            .arg("fusions")
            // stride-1 fixture sidecar, which the identity gate (on by default) refuses: common::PINNED
            .args(["--require-artifact-fingerprints", "false"])
            .args(&args)
            .env("SOURCE_DATE_EPOCH", "1700000000")
            .output()
            .unwrap();
        assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
        texts.push(std::fs::read_to_string(&vcf).unwrap());
    }
    let (full, pass_only) = (&texts[0], &texts[1]);
    let recs = |t: &str| -> Vec<String> {
        t.lines()
            .filter(|l| !l.starts_with('#'))
            .map(str::to_string)
            .collect()
    };
    let (full_recs, po_recs) = (recs(full), recs(pass_only));
    let filter = |l: &str| l.split('\t').nth(6).unwrap().to_string();
    // The fixture's shape: a rejected junction is written beside the named PASS records.
    assert!(
        full_recs
            .iter()
            .any(|l| l.contains("KS_TYPE=junction") && filter(l) != "PASS"),
        "a rejected junction record:\n{full}"
    );
    let named: Vec<&String> = po_recs
        .iter()
        .filter(|l| l.contains("KS_TYPE=named_breakend"))
        .collect();
    assert_eq!(named.len(), 4, "two named calls:\n{pass_only}");
    // Every pass-only record, named ones included, is the same line in the default file, and the
    // default file's PASS records are exactly them.
    assert!(po_recs.iter().all(|l| filter(l) == "PASS"), "{pass_only}");
    let full_pass: Vec<&String> = full_recs.iter().filter(|l| filter(l) == "PASS").collect();
    assert_eq!(
        full_pass,
        po_recs.iter().collect::<Vec<_>>(),
        "{full}\n{pass_only}"
    );
    let body: String = po_recs.iter().map(|l| format!("{l}\n")).collect();
    assert_eq!(
        (po_recs.len(), format!("{:016x}", fnv64(body.as_bytes()))),
        (8, "198c8b3d583600ef".to_string()),
        "the --vcf-pass-only records moved:\n{body}"
    );
}

/// A named breakend that IS one of the pair path's passing junctions (audit 6 C6-111) stays a
/// call of its own and the card says the two are one junction. Under the fixture configuration
/// GENEA::GENEC's junction passes and its named breakend (`NB2`) is that junction: the named call
/// keeps its NB record (linked to the junction's event by `KS_NAME_JUNCTION`) and its member
/// reads keep their `NB2` tag in the evidence BAM, and the call card marks the link on the named
/// line ("this named breakend is pair junction J<n>") and on the junction's own line.
#[test]
fn a_named_call_that_is_a_pair_junction_is_linked_on_the_card_and_kept() {
    let dir = TempDir::new().unwrap();
    let fx = build(dir.path());
    let (vcf, html, ev) = (
        dir.path().join("c.vcf"),
        dir.path().join("c.html"),
        dir.path().join("ev.bam"),
    );
    let mut args = inputs(&fx, &dir.path().join("c.parquet"));
    for (flag, p) in [
        ("--vcf-output", &vcf),
        ("--fusion-html-report", &html),
        ("--reads-output", &ev),
    ] {
        args.extend([flag.to_string(), p.to_str().unwrap().to_string()]);
    }
    run(&args);
    let text = std::fs::read_to_string(&vcf).unwrap();
    let info = |id: &str| -> String {
        text.lines()
            .find(|l| l.split('\t').nth(2) == Some(id))
            .unwrap_or_else(|| panic!("{id}:\n{text}"))
            .split('\t')
            .nth(7)
            .unwrap()
            .to_string()
    };
    // The named call is kept, PASS, and linked to the pair junction it is.
    let nb = info("NB2:0");
    assert!(nb.contains("KS_GENES=GENEA::GENEC"), "{nb}");
    let event = nb
        .split(';')
        .find_map(|kv| kv.strip_prefix("KS_NAME_JUNCTION="))
        .unwrap_or_else(|| panic!("NB2 names the junction it is: {nb}"))
        .to_string();
    let j = info(&format!("{event}:0"));
    assert!(
        j.contains("KS_TYPE=junction") && j.contains("KS_GENES=GENEA::GENEC"),
        "{j}"
    );
    for id in [
        "NB2:0",
        "NB2:1",
        &format!("{event}:0"),
        &format!("{event}:1"),
    ] {
        let l = text
            .lines()
            .find(|l| l.split('\t').nth(2) == Some(id))
            .unwrap();
        assert_eq!(l.split('\t').nth(6), Some("PASS"), "{l}");
    }
    // Its members stay in the calls: NB2's record carries its own molecules, and the evidence
    // BAM is the one a run without the card writes (the annotation is display only, so no
    // read's tag or presence moves).
    assert!(
        nb.contains("KS_NSPAN=") && nb.contains("KS_NAME_MARGIN="),
        "{nb}"
    );
    let tags = |bam: &Path| -> Vec<(Vec<u8>, String)> {
        use rust_htslib::bam::Read;
        let mut r = rust_htslib::bam::Reader::from_path(bam).unwrap();
        let mut v: Vec<(Vec<u8>, String)> = r
            .records()
            .map(|x| {
                let x = x.unwrap();
                let t = match x.aux(b"BK") {
                    Ok(rust_htslib::bam::record::Aux::String(t)) => t.to_string(),
                    _ => String::new(),
                };
                (x.qname().to_vec(), t)
            })
            .collect();
        v.sort();
        v
    };
    let ev2 = dir.path().join("ev2.bam");
    let mut args2 = inputs(&fx, &dir.path().join("c2.parquet"));
    args2.extend([
        "--reads-output".to_string(),
        ev2.to_str().unwrap().to_string(),
    ]);
    run(&args2);
    let (with_card, without) = (tags(&ev), tags(&ev2));
    assert!(!with_card.is_empty());
    assert_eq!(
        with_card, without,
        "the evidence BAM does not depend on the card"
    );
    // The card: the call of record carries the link and its event, and the page says it.
    let rep = report_json(&html);
    let rec = rep["calls_of_record"]
        .as_array()
        .unwrap()
        .iter()
        .find(|c| c["named_id"] == "NB2")
        .unwrap_or_else(|| panic!("NB2's call of record"));
    assert_eq!(rec["named_is_pair_junction"], true, "{rec}");
    assert_eq!(rec["named_junction_event"], event.as_str(), "{rec}");
    assert!(
        rec["pair_junctions"]
            .as_array()
            .unwrap()
            .iter()
            .any(|j| j["event"] == event.as_str()),
        "the card lists the junction under the same event: {rec}"
    );
    let page = std::fs::read_to_string(&html).unwrap();
    assert!(page.contains("this named breakend is ${nbJx}"));
    assert!(page.contains("= named ${esc(r.named_id)}, the same junction"));
    // A named call at no pair junction carries no link.
    let other = rep["calls_of_record"]
        .as_array()
        .unwrap()
        .iter()
        .find(|c| c["named_id"] == "NB1")
        .unwrap();
    assert!(other.get("named_is_pair_junction").is_none(), "{other}");
    assert!(other.get("named_junction_event").is_none(), "{other}");
}

/// The HTML report's genome-path plot is display only: the run that writes the report (with a
/// gene annotation for its gene models, so every part of it runs) leaves every other fusions
/// output byte-identical to the run that does not, and the page carries the plot's data.
#[test]
fn the_genome_path_plot_moves_no_output() {
    let dir = TempDir::new().unwrap();
    let fx = build(dir.path());
    // Gene models: three exons per gene, at the fixture's gene coordinates.
    let ann = dir.path().join("models.gtf");
    let mut g = String::new();
    for (i, name) in ["GENEA", "GENEB", "GENEC", "GENED"].iter().enumerate() {
        let s = 200 + i * (GENE_LEN + GAP);
        for (a, b) in [(1, 300), (1_300, 1_600), (2_700, 3_000)] {
            g.push_str(&format!(
                "chr1\tt\texon\t{}\t{}\t.\t+\t.\tgene_name \"{name}\"; transcript_id \"T{i}\";\n",
                s + a,
                s + b
            ));
        }
    }
    std::fs::write(&ann, g).unwrap();
    let outs = [
        ("--tsv-output", "c.tsv"),
        ("--fusion-junction-calls", "c.junctions.tsv"),
        ("--fusion-contigs-output", "c.contigs.fa"),
        ("--fusion-breakends-output", "c.breakends.tsv"),
        ("--fusion-named-breakends-output", "c.named.tsv"),
        ("--vcf-output", "c.vcf"),
    ];
    // A MANE summary naming GENEB's transcript at another version: report-only.
    let mane = dir.path().join("MANE.GRCh38.v0.1.summary.txt");
    std::fs::write(
        &mane,
        "#NCBI_GeneID\tsymbol\tRefSeq_nuc\tMANE_status\nGeneID:2\tGENEB\tT1.3\tMANE Select\n",
    )
    .unwrap();
    let run_in = |sub: &str, report: bool, with_mane: bool| {
        let d = dir.path().join(sub);
        std::fs::create_dir_all(&d).unwrap();
        let mut args: Vec<String> = vec![
            "fusions".into(),
            // stride-1 fixture sidecar, which the identity gate (on by default) refuses: common::PINNED
            "--require-artifact-fingerprints".into(),
            "false".into(),
        ];
        args.extend(inputs(&fx, Path::new("c.parquet")));
        args.extend(["--gene-annotation".into(), ann.to_str().unwrap().into()]);
        for (flag, name) in outs {
            args.extend([flag.to_string(), name.to_string()]);
        }
        if report {
            args.extend(["--fusion-html-report".into(), "c.html".into()]);
        }
        if with_mane {
            args.extend(["--mane-summary".into(), mane.to_str().unwrap().into()]);
        }
        let o = std::process::Command::new(env!("CARGO_BIN_EXE_kintsugi"))
            .args(&args)
            .current_dir(&d)
            .env("SOURCE_DATE_EPOCH", "1700000000")
            .output()
            .unwrap();
        assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
        d
    };
    let (plain, with) = (run_in("plain", false, false), run_in("with", true, false));
    let maned = run_in("mane", true, true);
    // The VCF header records the inputs, `--mane-summary` among them; nothing else may move.
    let unrecorded = |b: Vec<u8>| -> String {
        String::from_utf8(b)
            .unwrap()
            .lines()
            .filter(|l| !l.starts_with("##kintsugi_input_mane_summary="))
            .collect::<Vec<_>>()
            .join("\n")
    };
    for (_, name) in outs {
        let a = std::fs::read(plain.join(name)).unwrap();
        let b = std::fs::read(with.join(name)).unwrap();
        let c = std::fs::read(maned.join(name)).unwrap();
        assert!(a == b, "{name} differs when the report is written");
        assert!(
            unrecorded(a) == unrecorded(c),
            "{name} differs with --mane-summary"
        );
    }
    // A bridged call's junction windows carry its arms' edge support: molecules among each
    // arm's member reads crossing its gene->foreign boundary.
    let report: serde_json::Value = {
        let html = std::fs::read_to_string(with.join("c.html")).unwrap();
        let at = html.find("const REPORT = ").unwrap() + "const REPORT = ".len();
        let end = at + html[at..].find(";</script>").unwrap();
        serde_json::from_str(&html[at..end]).unwrap()
    };
    let calls = report["genome"]["calls"].as_object().unwrap();
    let (_, br) = calls.iter().find(|(k, _)| k.starts_with("BR")).unwrap();
    let js = br["junctions"].as_array().unwrap();
    assert_eq!(js.len(), 2);
    for j in js {
        assert!(
            j["molecules"].as_u64().unwrap() > 0,
            "each bridge arm's edge is counted: {j}"
        );
    }
    let vcf = std::fs::read_to_string(maned.join("c.vcf")).unwrap();
    assert!(vcf.contains("##kintsugi_input_mane_summary="));
    let mh = std::fs::read_to_string(maned.join("c.html")).unwrap();
    assert!(
        mh.contains("MANE T1.3 (MANE Select v0.1)"),
        "the report names the MANE transcript and release"
    );
    let html = std::fs::read_to_string(with.join("c.html")).unwrap();
    assert!(
        html.contains("\"path\":{"),
        "the pileups carry genome-path records"
    );
    assert!(
        html.contains("\"genome\":{"),
        "the report carries the shared gene models"
    );
}

/// The evidence BAM (`--reads-output`) is written, rewritten by the breakend merge and indexed at
/// a staging path, and appears with its index only when the run finishes. A run that fails after
/// the BAM was staged (here, its last output cannot be created) leaves neither the BAM nor any
/// staging file; a successful one leaves the BAM, its index and nothing else.
#[test]
fn the_evidence_bam_appears_only_when_the_run_finishes() {
    let dir = TempDir::new().unwrap();
    let fx = build(dir.path());
    let out = dir.path().join("out");
    std::fs::create_dir_all(&out).unwrap();
    let listing = || {
        let mut v: Vec<String> = std::fs::read_dir(&out)
            .unwrap()
            .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
            .collect();
        v.sort();
        v
    };
    let bam = out.join("ev.bam");
    let mut args = inputs(&fx, &out.join("c.parquet"));
    args.extend([
        "--reads-output".into(),
        bam.to_str().unwrap().into(),
        "--fusion-breakends-output".into(),
        out.join("be.tsv").to_str().unwrap().into(),
        "--vcf-output".into(),
        out.join("no_such_dir")
            .join("c.vcf")
            .to_str()
            .unwrap()
            .into(),
    ]);
    let o = common::run_fusions(&args.iter().map(String::as_str).collect::<Vec<_>>());
    assert!(!o.status.success(), "the VCF cannot be created");
    let left = listing();
    assert!(
        !left
            .iter()
            .any(|n| n.starts_with("ev.bam") || n.starts_with(".ev.bam")),
        "no evidence BAM, index or staging file after a failed run: {left:?}"
    );
    let n = args.len();
    args[n - 1] = out.join("c.vcf").to_str().unwrap().into();
    run(&args);
    let left = listing();
    assert!(left.contains(&"ev.bam".to_string()) && left.contains(&"ev.bam.bai".to_string()));
    assert!(
        !left.iter().any(|n| n.starts_with('.')),
        "no staging file: {left:?}"
    );
    // The committed BAM reads, and carries the breakend merge's BK-tagged reads.
    let mut r = rust_htslib::bam::Reader::from_path(&bam).unwrap();
    use rust_htslib::bam::Read;
    let bk = r
        .records()
        .filter(|x| x.as_ref().unwrap().aux(b"BK").is_ok())
        .count();
    assert!(bk > 0, "the breakend merge wrote into the staged BAM");
}

/// The header text of a BAM.
fn bam_header_text(path: &Path) -> String {
    use rust_htslib::bam::Read;
    let r = rust_htslib::bam::Reader::from_path(path).unwrap();
    String::from_utf8(r.header().as_bytes().to_vec()).unwrap()
}

/// Every `@PG` line of a header, as its (tag, value) pairs in order.
fn pg_records(text: &str) -> Vec<Vec<(String, String)>> {
    text.lines()
        .filter(|l| l.starts_with("@PG\t"))
        .map(|l| {
            l.split('\t')
                .skip(1)
                .map(|f| (f[..2].to_string(), f[3..].to_string()))
                .collect()
        })
        .collect()
}

fn pg_tag<'a>(pg: &'a [(String, String)], t: &str) -> Option<&'a str> {
    pg.iter().find(|(k, _)| k == t).map(|(_, v)| v.as_str())
}

/// Every BAM `fusions` writes records the run in ONE standard `@PG` line: `ID:kintsugi`, `PN`,
/// `VN` = what `kintsugi --version` prints, `CL` = the exact command line, and `PP` = the end of
/// the source's `@PG` chain (absent when the source has none). The second-pass and breakend
/// rewrites of the evidence BAM keep that one line; a LATER run over the evidence BAM adds its
/// own, `kintsugi.1`, chained to the first. The source-fragment `@CO` line stays.
#[test]
fn the_evidence_bam_header_records_the_run_in_one_pg_line() {
    use rust_htslib::bam::{self, Read};
    let dir = TempDir::new().unwrap();
    let fx = build(dir.path());
    let version = {
        let o = common::run_kintsugi(&["--version"]);
        let v = String::from_utf8(o.stdout).unwrap();
        v.trim_end().strip_prefix("kintsugi ").unwrap().to_string()
    };
    // A directory with a space: the BAM path in CL must come back as one argument.
    let out = dir.path().join("run out");
    std::fs::create_dir_all(&out).unwrap();
    let run_to = |src: &Path, name: &str| -> (PathBuf, String) {
        let bam_out = out.join(format!("{name}.evidence.bam"));
        let mut extra = inputs(&fx_with_bam(&fx, src), &out.join(format!("{name}.parquet")));
        extra.extend([
            "--reads-output".into(),
            bam_out.to_str().unwrap().into(),
            "--fusion-breakends-output".into(),
            out.join(format!("{name}.be.tsv")).to_str().unwrap().into(),
        ]);
        let argv = common::fusions_args(&extra.iter().map(String::as_str).collect::<Vec<_>>());
        let exe = env!("CARGO_BIN_EXE_kintsugi");
        let o = std::process::Command::new(exe)
            .args(&argv)
            .env("SOURCE_DATE_EPOCH", "1700000000")
            .output()
            .unwrap();
        assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
        let cl = std::iter::once(exe.to_string())
            .chain(argv)
            .map(|a| {
                if a.chars().any(char::is_whitespace) {
                    format!("'{a}'")
                } else {
                    a
                }
            })
            .collect::<Vec<_>>()
            .join(" ");
        (bam_out, cl)
    };

    // 1. A source with no @PG.
    assert!(pg_records(&bam_header_text(&fx.bam)).is_empty());
    let (ev, cl) = run_to(&fx.bam, "plain");
    let text = bam_header_text(&ev);
    let pgs = pg_records(&text);
    assert_eq!(pgs.len(), 1, "one @PG for one run:\n{text}");
    assert_eq!(
        pgs[0].iter().map(|(t, _)| t.as_str()).collect::<Vec<_>>(),
        ["ID", "PN", "VN", "CL"],
        "{text}"
    );
    assert_eq!(pg_tag(&pgs[0], "ID"), Some("kintsugi"));
    assert_eq!(pg_tag(&pgs[0], "PN"), Some("kintsugi"));
    assert_eq!(pg_tag(&pgs[0], "VN"), Some(version.as_str()));
    assert_eq!(pg_tag(&pgs[0], "CL"), Some(cl.as_str()));
    assert!(cl.contains(&format!("'{}'", ev.display())), "{cl}");
    assert!(
        text.contains("\n@CO\tkintsugi source_fragments="),
        "the source-fragment line stays:\n{text}"
    );
    // The run rewrote the BAM after writing it (the breakend merge's BK-tagged reads), and the
    // rewrite kept the one line.
    let tagged = |path: &Path, t: &[u8]| {
        bam::Reader::from_path(path)
            .unwrap()
            .records()
            .filter(|r| r.as_ref().unwrap().aux(t).is_ok())
            .count()
    };
    assert!(tagged(&ev, b"BK") > 0, "the breakend rewrite ran");

    // 2. A source with an aligner's two-record @PG chain: ours chains to its end.
    let chained = dir.path().join("chained.bam");
    {
        let mut r = bam::Reader::from_path(&fx.bam).unwrap();
        let mut text = r.header().as_bytes().to_vec();
        while text.last() == Some(&b'\n') {
            text.pop();
        }
        text.extend_from_slice(
            b"\n@PG\tID:aligner\tPN:aligner\tVN:1.0\n@PG\tID:aligner.1\tPN:aligner\tPP:aligner\tVN:1.0\n",
        );
        let header = bam::Header::from_template(&bam::HeaderView::from_bytes(&text));
        let mut w = bam::Writer::from_path(&chained, &header, bam::Format::Bam).unwrap();
        for rec in r.records() {
            w.write(&rec.unwrap()).unwrap();
        }
        drop(w);
        bam::index::build(&chained, None, bam::index::Type::Bai, 1).unwrap();
    }
    let (ev2, cl2) = run_to(&chained, "chained");
    let pgs = pg_records(&bam_header_text(&ev2));
    assert_eq!(pgs.len(), 3, "the source's two and ours");
    assert_eq!(pg_tag(&pgs[2], "ID"), Some("kintsugi"));
    assert_eq!(pg_tag(&pgs[2], "PP"), Some("aligner.1"));
    assert_eq!(pg_tag(&pgs[2], "CL"), Some(cl2.as_str()));

    // 3. A later run over the first run's evidence BAM: its own record, a unique ID, chained.
    let (ev3, cl3) = run_to(&ev, "again");
    let pgs = pg_records(&bam_header_text(&ev3));
    assert_eq!(pgs.len(), 2, "the earlier run's and this run's");
    assert_eq!(pg_tag(&pgs[0], "CL"), Some(cl.as_str()));
    assert_eq!(pg_tag(&pgs[1], "ID"), Some("kintsugi.1"));
    assert_eq!(pg_tag(&pgs[1], "PP"), Some("kintsugi"));
    assert_eq!(pg_tag(&pgs[1], "CL"), Some(cl3.as_str()));
}

/// The fixture with another source BAM.
fn fx_with_bam(fx: &Fixture, bam: &Path) -> Fixture {
    Fixture {
        index: fx.index.clone(),
        fasta: fx.fasta.clone(),
        filter: fx.filter.clone(),
        positions: fx.positions.clone(),
        bam: bam.to_path_buf(),
    }
}

/// Determinism under the defaults: two SEPARATE processes (the standard hash maps
/// are seeded per process, so an iteration order that reached an output would differ between
/// them) run `fusions` with every default call class on (the reference, the k-mer filter and the
/// positions sidecar given), `--threads` above 1 and every output requested, and every file they
/// write must be byte-identical. The one volatile field is the report's run timestamp, fixed by
/// `SOURCE_DATE_EPOCH`. Each run writes into its own directory under the same relative names, so
/// the paths the outputs record (the report's command line, the provenance) are identical too.
#[test]
fn every_output_is_byte_identical_across_processes_under_the_defaults() {
    let dir = TempDir::new().unwrap();
    let fx = build(dir.path());
    let outs: &[(&str, &str)] = &[
        ("--tsv-output", "c.tsv"),
        ("--fusion-junction-calls", "c.junctions.tsv"),
        ("--fusion-contigs-output", "c.contigs.fa"),
        ("--fusion-vaf-output", "c.vaf.tsv"),
        ("--fusion-qc-output", "c.qc.json"),
        ("--fusion-html-report", "c.html"),
        ("--fusion-breakends-output", "c.breakends.tsv"),
        ("--fusion-named-breakends-output", "c.named.tsv"),
        ("--fusion-novel-kmers-output", "c.novel.tsv"),
        ("--fusion-seams-output", "c.seams.tsv"),
        ("--fusion-molecules-output", "c.molecules.tsv"),
        ("--fusion-fragments-output", "c.fragments.tsv"),
        ("--breakpoints-output", "c.breakpoints.tsv"),
        ("--kmer-hits-output", "c.kmer_hits.tsv"),
        ("--vcf-output", "c.vcf"),
        ("--reads-output", "c.evidence.bam"),
    ];
    let run_in = |sub: &str| -> PathBuf {
        let d = dir.path().join(sub);
        std::fs::create_dir_all(&d).unwrap();
        // The fixture's inputs (absolute paths, shared) with NO pinned research configuration:
        // the binary's own defaults.
        let mut args: Vec<String> = vec![
            "fusions".into(),
            // stride-1 fixture sidecar, which the identity gate (on by default) refuses: common::PINNED
            "--require-artifact-fingerprints".into(),
            "false".into(),
        ];
        args.extend(inputs(&fx, Path::new("c.parquet")));
        for (flag, name) in outs {
            args.push(flag.to_string());
            args.push(name.to_string());
        }
        args.extend(["--threads".into(), "4".into()]);
        let o = std::process::Command::new(env!("CARGO_BIN_EXE_kintsugi"))
            .args(&args)
            .current_dir(&d)
            .env("SOURCE_DATE_EPOCH", "1700000000")
            .output()
            .unwrap();
        assert!(
            o.status.success(),
            "{sub}: {}",
            String::from_utf8_lossy(&o.stderr)
        );
        d
    };
    let (a, b) = (run_in("a"), run_in("b"));
    let files = |d: &Path| -> Vec<String> {
        let mut v: Vec<String> = std::fs::read_dir(d)
            .unwrap()
            .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
            .collect();
        v.sort();
        v
    };
    let names = files(&a);
    assert_eq!(names, files(&b), "the two runs wrote different file sets");
    // Every requested output, the provenance sidecar and the evidence BAM's index exist.
    for want in
        outs.iter()
            .map(|(_, n)| *n)
            .chain(["c.parquet", "c.provenance.json", "c.evidence.bam.bai"])
    {
        assert!(names.iter().any(|n| n == want), "{want} missing: {names:?}");
    }
    for n in &names {
        let (mut x, mut y) = (
            std::fs::read(a.join(n)).unwrap(),
            std::fs::read(b.join(n)).unwrap(),
        );
        // The QC JSON's run_resources, in qc.json and the report's embedded copy, records what
        // each run cost and is the one part allowed to differ (OUTPUTS.md, QC JSON).
        if n.ends_with(".json") || n.ends_with(".html") {
            let m =
                |v: &[u8]| common::mask_run_resources(std::str::from_utf8(v).unwrap()).into_bytes();
            (x, y) = (m(&x), m(&y));
        }
        // The run record's manifest hashes every other output as written, so an entry for a file
        // that carries run_resources (the QC JSON, the report) inherits its variation: its size
        // and SHA-256 are set aside, and every other entry is compared.
        if n.ends_with(".run_record.json") {
            let m = |v: &[u8], d: &Path| -> Vec<u8> {
                let mut rec: serde_json::Value = serde_json::from_slice(v).unwrap();
                for o in rec["outputs"].as_array_mut().unwrap() {
                    let p = o["path"].as_str().unwrap().to_string();
                    let text = std::fs::read(d.join(&p)).unwrap();
                    if String::from_utf8_lossy(&text).contains("\"run_resources\"") {
                        o["sha256"] = "<RUN>".into();
                        o["bytes"] = "<RUN>".into();
                    }
                }
                serde_json::to_vec(&rec).unwrap()
            };
            (x, y) = (m(&x, &a), m(&y, &b));
        }
        assert!(x == y, "{n} differs between two processes");
    }
    // Not a vacuous comparison: the default run calls the fixture's events.
    let t = std::fs::read_to_string(a.join("c.tsv")).unwrap();
    let n_pass = t
        .lines()
        .skip(1)
        .filter(|l| tsv_col(&t, l, "filter") == "PASS")
        .count();
    assert!(n_pass >= 1, "no PASS call under defaults:\n{t}");
    let page = std::fs::read_to_string(a.join("c.html")).unwrap();
    assert!(
        page.contains("2023-11-14T22:13:20Z"),
        "SOURCE_DATE_EPOCH fixes the run time"
    );
}

/// The input BAM with every alignment field removed: each record unmapped (no position, CIGAR,
/// mate or strand flag), its bases and qualities restored to the sequenced orientation, and only
/// its molecule tag kept. The read name is replaced by an opaque hash of itself (both reads of a
/// fragment keep sharing one), as a consensus caller's names embed aligner coordinates: what the
/// reads are called must not change any output either.
fn strip_alignment(src: &Path, dst: &Path) {
    use rust_htslib::bam::{self, record::Aux, Read};
    let mut r = bam::Reader::from_path(src).unwrap();
    let header = bam::Header::from_template(r.header());
    let mut w = bam::Writer::from_path(dst, &header, bam::Format::Bam).unwrap();
    for rec in r.records() {
        let rec = rec.unwrap();
        let (mut seq, mut qual) = (rec.seq().as_bytes(), rec.qual().to_vec());
        if rec.is_reverse() {
            seq = revcomp(&seq);
            qual.reverse();
        }
        let mut out = bam::Record::new();
        let name = format!("r{:016x}", fnv64(rec.qname()));
        out.set(name.as_bytes(), None, &seq, &qual);
        out.set_tid(-1);
        out.set_pos(-1);
        out.set_mtid(-1);
        out.set_mpos(-1);
        out.set_flags(0x4);
        if let Ok(Aux::String(rx)) = rec.aux(b"RX") {
            out.push_aux(b"RX", Aux::String(rx)).unwrap();
        }
        w.write(&out).unwrap();
    }
}

/// The fixture's BAM with the pair call's junction reads (`nz*`, `pz*`: GENEC then GENEA) stored
/// as a split-read aligner writes them: the GENEC part aligned, the rest soft-clipped, reverse
/// reads reverse-complemented. Sixteen aligned spanning reads are enough for the read-geometry
/// vote that used to order a pair, so this is input whose order an aligner could have decided.
fn align_pair_reads(fx: &Fixture, dst: &Path) {
    use rust_htslib::bam::{self, record::Aux, record::Cigar, record::CigarString, Read};
    let fasta = std::fs::read_to_string(&fx.fasta).unwrap();
    let chr1: Vec<u8> = fasta
        .split('>')
        .find(|b| b.starts_with("chr1\n"))
        .unwrap()
        .lines()
        .skip(1)
        .collect::<String>()
        .into_bytes();
    let mut r = bam::Reader::from_path(&fx.bam).unwrap();
    let header = bam::Header::from_template(r.header());
    let mut recs = Vec::new();
    let mut n_aligned = 0;
    for rec in r.records() {
        let rec = rec.unwrap();
        let name = String::from_utf8(rec.qname().to_vec()).unwrap();
        let gl = match (name.get(..2), name[2..].parse::<usize>()) {
            (Some("nz"), Ok(i)) => 40 + 5 * i,
            (Some("pz"), Ok(i)) => 30 + 3 * i,
            _ => {
                recs.push(rec);
                continue;
            }
        };
        let i: usize = name[2..].parse().unwrap();
        let stored = rec.seq().as_bytes();
        let fwd = if i % 2 == 1 { revcomp(&stored) } else { stored };
        let pos = chr1
            .windows(gl)
            .position(|w| w == &fwd[..gl])
            .expect("GENEC part in chr1");
        let cig = CigarString(vec![
            Cigar::Match(gl as u32),
            Cigar::SoftClip((fwd.len() - gl) as u32),
        ]);
        let mut out = bam::Record::new();
        out.set(rec.qname(), Some(&cig), &fwd, &vec![35u8; fwd.len()]);
        out.set_tid(0);
        out.set_pos(pos as i64);
        out.set_mapq(60);
        out.set_flags(if i % 2 == 1 { 0x10 } else { 0 });
        out.set_mtid(-1);
        out.set_mpos(-1);
        if let Ok(Aux::String(rx)) = rec.aux(b"RX") {
            out.push_aux(b"RX", Aux::String(rx)).unwrap();
        }
        recs.push(out);
        n_aligned += 1;
    }
    assert_eq!(n_aligned, 16, "the pair call's junction reads");
    recs.sort_by_key(|r| {
        (
            if r.tid() < 0 { i32::MAX } else { r.tid() },
            r.pos(),
            r.qname().to_vec(),
        )
    });
    {
        let mut w = bam::Writer::from_path(dst, &header, bam::Format::Bam).unwrap();
        for r in &recs {
            w.write(r).unwrap();
        }
    }
    bam::index::build(dst, None, bam::index::Type::Bai, 1).unwrap();
}

/// `src` with the aligner's extra records added, as `bwa mem -Y` and a sequencer's filter write
/// them: for each split junction read, a supplementary record (0x800) of the same read with the
/// other part aligned and the first soft-clipped, and a secondary record (0x100) of the whole
/// read; and for every aligned read, a QC-fail (0x200) copy under its own name. None of
/// them is a read Kintsugi calls on, so outputs on `dst` must equal those on `src` stripped.
fn add_aligner_copies(src: &Path, dst: &Path) {
    use rust_htslib::bam::{self, record::Cigar, record::CigarString, Read};
    let mut r = bam::Reader::from_path(src).unwrap();
    let header = bam::Header::from_template(r.header());
    let mut recs = Vec::new();
    let (mut n_supp, mut n_qc) = (0, 0);
    for rec in r.records() {
        let rec = rec.unwrap();
        let clip = rec.cigar().iter().find_map(|c| match c {
            Cigar::SoftClip(n) => Some(*n),
            _ => None,
        });
        if rec.tid() >= 0 {
            if let Some(clip) = clip {
                let len = rec.seq_len() as u32;
                let (seq, qual) = (rec.seq().as_bytes(), rec.qual().to_vec());
                let mut supp = bam::Record::new();
                let cig = CigarString(vec![Cigar::SoftClip(len - clip), Cigar::Match(clip)]);
                supp.set(rec.qname(), Some(&cig), &seq, &qual);
                supp.set_tid(rec.tid());
                supp.set_pos(rec.pos() + (len - clip) as i64);
                supp.set_mapq(60);
                supp.set_flags(0x800 | (rec.flags() & 0x10));
                supp.set_mtid(-1);
                supp.set_mpos(-1);
                recs.push(supp);
                let mut sec = rec.clone();
                sec.set_flags(rec.flags() | 0x100);
                sec.set_mapq(0);
                recs.push(sec);
                n_supp += 1;
            }
            let mut qc = rec.clone();
            let name = [b"qc_".as_slice(), rec.qname()].concat();
            qc.set_qname(&name);
            qc.set_flags(rec.flags() | 0x200);
            recs.push(qc);
            n_qc += 1;
        }
        recs.push(rec);
    }
    assert!(n_supp > 0, "split junction reads to copy");
    assert!(n_qc > 0, "aligned reads to copy");
    recs.sort_by_key(|r| {
        (
            if r.tid() < 0 { i32::MAX } else { r.tid() },
            r.pos(),
            r.qname().to_vec(),
            r.flags(),
        )
    });
    {
        let mut w = bam::Writer::from_path(dst, &header, bam::Format::Bam).unwrap();
        for r in &recs {
            w.write(r).unwrap();
        }
    }
    bam::index::build(dst, None, bam::index::Type::Bai, 1).unwrap();
}

/// 5'->3' partner order comes from the junction contigs' own sequence, so stripping every
/// alignment field from the input leaves every PASS call's order, and its label, unchanged —
/// including a pair whose junction reads are aligned.
#[test]
fn partner_order_does_not_depend_on_the_alignment() {
    let dir = TempDir::new().unwrap();
    let fx = build(dir.path());
    let aligned_bam = dir.path().join("aligned.bam");
    align_pair_reads(&fx, &aligned_bam);
    let stripped = dir.path().join("stripped.bam");
    strip_alignment(&aligned_bam, &stripped);
    let calls = |bam: &Path, tag: &str| -> Vec<String> {
        let d = dir.path().join(tag);
        std::fs::create_dir_all(&d).unwrap();
        let mut args = inputs(&fx, &d.join("c.parquet"));
        let i = args.iter().position(|a| a == "--bam").unwrap();
        args[i + 1] = bam.to_str().unwrap().to_string();
        args.extend([
            "--tsv-output".to_string(),
            d.join("c.tsv").to_str().unwrap().to_string(),
        ]);
        run(&args);
        let t = std::fs::read_to_string(d.join("c.tsv")).unwrap();
        let mut rows: Vec<String> = t
            .lines()
            .skip(1)
            .filter(|l| tsv_col(&t, l, "filter") == "PASS")
            .map(|l| {
                ["call_class", "gene_a", "gene_b", "partner_order"]
                    .map(|c| tsv_col(&t, l, c))
                    .join(" ")
            })
            .collect();
        rows.sort();
        rows
    };
    let aligned = calls(&aligned_bam, "aligned");
    let unaligned = calls(&stripped, "stripped");
    // The pair row is ordered by its own junction contig, not borrowed from the named class
    // (`named_5to3`) or left in gene-index order.
    assert!(
        aligned.contains(&"pair GENEC GENEA 5to3".to_string()),
        "the pair call must be ordered from its junction contig: {aligned:?}"
    );
    assert_eq!(
        aligned, unaligned,
        "partner order must not depend on the alignment"
    );
}

/// Calling outputs do not depend on the alignment: the same reads aligned (split-read records
/// with CIGARs, positions and strand flags) and with every alignment field removed give
/// byte-identical calling outputs. The only columns allowed to differ are the ones the
/// alignment-use policy permits or that are still under output review: VAF, the breakpoint
/// pass's alignment-derived counts (`bp_a_modal_n`/`bp_b_modal_n`). None of them reaches a
/// verdict. The contigs FASTA must match byte for byte. The run's own input path (the BAM
/// name in provenance-carrying headers) is masked.
///
/// The aligned input also carries the aligner's supplementary and secondary records and
/// QC-fail copies (`add_aligner_copies`); the stripped input has the reads alone, as
/// `samtools fastq` would give them. So the same comparison checks that those records never
/// count as reads.
#[test]
fn calling_outputs_are_the_same_aligned_or_not() {
    let dir = TempDir::new().unwrap();
    let fx = build(dir.path());
    let plain = dir.path().join("plain_aligned.bam");
    align_pair_reads(&fx, &plain);
    let aligned_bam = dir.path().join("aligned.bam");
    add_aligner_copies(&plain, &aligned_bam);
    let stripped = dir.path().join("stripped.bam");
    strip_alignment(&plain, &stripped);
    let outs = [
        ("--tsv-output", "c.tsv"),
        ("--fusion-junction-calls", "c.junctions.tsv"),
        ("--fusion-contigs-output", "c.contigs.fa"),
        ("--fusion-breakends-output", "c.breakends.tsv"),
        ("--fusion-named-breakends-output", "c.named.tsv"),
        ("--vcf-output", "c.vcf"),
    ];
    let run_on = |bam: &Path, tag: &str| -> PathBuf {
        let d = dir.path().join(tag);
        std::fs::create_dir_all(&d).unwrap();
        let mut args = inputs(&fx, &d.join("c.parquet"));
        let i = args.iter().position(|a| a == "--bam").unwrap();
        args[i + 1] = bam.to_str().unwrap().to_string();
        for (flag, name) in outs {
            args.extend([flag.to_string(), d.join(name).to_str().unwrap().to_string()]);
        }
        run(&args);
        d
    };
    let (a, b) = (
        run_on(&aligned_bam, "aligned"),
        run_on(&stripped, "stripped"),
    );
    // Columns the policy lets differ, by header name, for the TSVs.
    const ALLOWED: [&str; 4] = ["vaf", "bp_a_modal_n", "bp_b_modal_n", "vaf_ci"];
    let masked = |d: &Path, name: &str| -> Vec<String> {
        let text = std::fs::read_to_string(d.join(name)).unwrap();
        let text = text.replace(d.to_str().unwrap(), "<RUN>");
        let text = text
            .replace(aligned_bam.to_str().unwrap(), "<BAM>")
            .replace(stripped.to_str().unwrap(), "<BAM>");
        if name.ends_with(".vcf") {
            // VAF INFO/FORMAT values are allowed to differ; everything else must not.
            return text
                .lines()
                .map(|l| {
                    if l.starts_with('#') {
                        return l.to_string();
                    }
                    l.split('\t')
                        .map(|f| {
                            f.split(';')
                                .filter(|kv| !kv.starts_with("KS_VAF"))
                                .collect::<Vec<_>>()
                                .join(";")
                        })
                        .collect::<Vec<_>>()
                        .join("\t")
                })
                .collect();
        }
        let mut lines = text.lines();
        let Some(header) = lines.next() else {
            return Vec::new();
        };
        if !name.ends_with(".tsv") {
            return text.lines().map(str::to_string).collect();
        }
        let cols: Vec<&str> = header.split('\t').collect();
        let keep: Vec<bool> = cols
            .iter()
            .map(|c| !ALLOWED.iter().any(|x| c.starts_with(x)))
            .collect();
        std::iter::once(header.to_string())
            .chain(lines.map(|l| {
                l.split('\t')
                    .zip(&keep)
                    .map(|(v, &k)| if k { v } else { "<ALLOWED>" })
                    .collect::<Vec<_>>()
                    .join("\t")
            }))
            .collect()
    };
    for (_, name) in outs {
        let (x, y) = (masked(&a, name), masked(&b, name));
        let first = x.iter().zip(&y).position(|(p, q)| p != q);
        assert!(
            x == y,
            "{name} differs aligned vs stripped ({} vs {} lines){}",
            x.len(),
            y.len(),
            first.map_or(String::new(), |i| format!(
                "; first difference at line {i}:\n  aligned:  {}\n  stripped: {}",
                x[i], y[i]
            ))
        );
    }
}

/// The report's join plot (display only) on the pair path's junction contig, which joins
/// GENEC to GENEA with nothing between them: every junction pileup carries a join record; the
/// drawn one's two reference windows, read the way the contig is shown, contain the contig
/// whole (it IS the simple join), and they meet at the contig's walls. Without `--reference`
/// the record says the plot needs it and carries no sequence.
#[test]
fn the_join_plot_embeds_the_contigs_own_simple_join() {
    let dir = TempDir::new().unwrap();
    let fx = build(dir.path());
    let pq = dir.path().join("o.parquet");
    let html = dir.path().join("o.html");
    let mut args = inputs(&fx, &pq);
    args.extend(["--fusion-html-report".into(), html.to_str().unwrap().into()]);
    run(&args);
    let r = report_json(&html);
    let mut drawn = 0;
    for (key, pileups) in r["align"].as_object().unwrap() {
        for p in pileups.as_array().unwrap() {
            let j = &p["join"];
            if p["role"] != "junction" {
                assert!(j.is_null(), "{key}: only junction contigs carry a join");
                continue;
            }
            assert!(
                j.is_object(),
                "{key}: a junction contig carries a join record"
            );
            if j["left"].is_null() {
                assert!(j["why"].is_string(), "{key}: no plot says why");
                continue;
            }
            drawn += 1;
            let seq = p["seq"].as_str().unwrap().as_bytes().to_vec();
            let shown = if j["flip"] == true {
                revcomp(&seq)
            } else {
                seq
            };
            let (l, rt) = (
                j["left"]["seq"].as_str().unwrap(),
                j["right"]["seq"].as_str().unwrap(),
            );
            let x = format!("{l}{rt}");
            let at = x
                .find(std::str::from_utf8(&shown).unwrap())
                .unwrap_or_else(|| panic!("{key}: the contig is its own simple join"));
            assert!(
                at < l.len() && at + shown.len() > l.len(),
                "{key}: the contig spans the junction of its join"
            );
        }
    }
    assert!(drawn > 0, "a junction contig was drawn");

    // Without --reference: a reason, no sequence.
    let html2 = dir.path().join("o2.html");
    let pq2 = dir.path().join("o2.parquet");
    let mut args = inputs(&fx, &pq2);
    let i = args.iter().position(|a| a == "--reference").unwrap();
    args.drain(i..i + 2);
    args.extend([
        "--breakends".into(),
        "false".into(),
        "--breakend-names".into(),
        "false".into(),
        "--fusion-html-report".into(),
        html2.to_str().unwrap().into(),
    ]);
    run(&args);
    let r = report_json(&html2);
    let mut n = 0;
    for pileups in r["align"].as_object().unwrap().values() {
        for p in pileups.as_array().unwrap() {
            if p["role"] == "junction" {
                n += 1;
                assert!(p["join"]["left"].is_null());
                assert!(p["join"]["why"].as_str().unwrap().contains("--reference"));
            }
        }
    }
    assert!(n > 0, "a junction contig was reported without --reference");
}

/// VAF is research-only: the junction VAF pass runs, and VAF is written anywhere, only when
/// `--fusion-vaf-output` asks for it. `--vcf-output` alone used to run the pass too (F-055), which
/// put VAF into the VCF and the calls TSV of a run that never asked for it.
///
/// On an aligned, indexed BAM (where the pass has something to count), a run without
/// `--fusion-vaf-output` has NA in the calls TSV's `vaf`/`vaf_ci_lo`/`vaf_ci_hi`, no `KS_VAF`,
/// `KS_VAF_CI`, `VF` or `AF` anywhere in the VCF (records or header), and no VAF pass in its
/// log. The run with it carries VAF in all three: numeric on the pair call, as before. Between
/// the two, the junctions, contigs, breakends and named outputs are byte-identical, the calls
/// TSV differs only in its VAF columns, and the VCF only in its VAF fields and their header
/// definitions. On the same reads without alignments, a requested VAF is `.`, not zero.
#[test]
fn vaf_is_computed_and_written_only_with_fusion_vaf_output() {
    let dir = TempDir::new().unwrap();
    let fx = build(dir.path());
    let aligned = dir.path().join("aligned.bam");
    align_pair_reads_both_sides(&fx, &aligned);
    let outs = [
        ("--tsv-output", "c.tsv"),
        ("--fusion-junction-calls", "c.junctions.tsv"),
        ("--fusion-contigs-output", "c.contigs.fa"),
        ("--fusion-breakends-output", "c.breakends.tsv"),
        ("--fusion-named-breakends-output", "c.named.tsv"),
        ("--vcf-output", "c.vcf"),
    ];
    // Runs one configuration; returns its directory and its whole log (stdout and stderr).
    let run_on = |tag: &str, bam: &Path, with_vaf: bool| -> (PathBuf, String) {
        let d = dir.path().join(tag);
        std::fs::create_dir_all(&d).unwrap();
        let mut args = inputs(&fx, &d.join("c.parquet"));
        let i = args.iter().position(|a| a == "--bam").unwrap();
        args[i + 1] = bam.to_str().unwrap().to_string();
        for (flag, name) in outs {
            args.extend([flag.to_string(), d.join(name).to_str().unwrap().to_string()]);
        }
        if with_vaf {
            args.extend([
                "--fusion-vaf-output".into(),
                d.join("c.vaf.tsv").to_str().unwrap().into(),
            ]);
        }
        let full = common::fusions_args(&args.iter().map(String::as_str).collect::<Vec<_>>());
        let o = common::run_kintsugi(&full.iter().map(String::as_str).collect::<Vec<_>>());
        let log = format!(
            "{}{}",
            String::from_utf8_lossy(&o.stdout),
            String::from_utf8_lossy(&o.stderr)
        );
        assert!(o.status.success(), "{log}");
        (d, log)
    };
    let read = |d: &Path, name: &str| -> String {
        std::fs::read_to_string(d.join(name))
            .unwrap()
            .replace(d.to_str().unwrap(), "<RUN>")
    };
    let records = |vcf: &str| -> Vec<String> {
        vcf.lines()
            .filter(|l| !l.starts_with('#'))
            .map(String::from)
            .collect()
    };
    let format_value = |rec: &str, key: &str| -> Option<String> {
        let f: Vec<&str> = rec.split('\t').collect();
        let at = f[8].split(':').position(|k| k == key)?;
        Some(f[9].split(':').nth(at).unwrap().to_string())
    };
    // The calls TSV's three VAF columns, per row.
    let tsv_vafs = |tsv: &str| -> Vec<[String; 3]> {
        let mut lines = tsv.lines();
        let cols: Vec<&str> = lines.next().unwrap().split('\t').collect();
        let at = |c: &str| cols.iter().position(|x| *x == c).unwrap();
        let (v, lo, hi) = (at("vaf"), at("vaf_ci_lo"), at("vaf_ci_hi"));
        lines
            .map(|l| {
                let f: Vec<&str> = l.split('\t').collect();
                [f[v].to_string(), f[lo].to_string(), f[hi].to_string()]
            })
            .collect()
    };
    // The VCF with every VAF field and its header definition removed.
    let without_vaf = |vcf: &str| -> String {
        let mut out = String::new();
        for l in vcf.lines() {
            if ["##INFO=<ID=KS_VAF,", "##INFO=<ID=KS_VAF_CI,"]
                .iter()
                .chain(&["##FORMAT=<ID=VF,", "##FORMAT=<ID=AF,"])
                .any(|p| l.starts_with(p))
            {
                continue;
            }
            if l.starts_with('#') {
                out.push_str(l);
                out.push('\n');
                continue;
            }
            let mut f: Vec<String> = l.split('\t').map(String::from).collect();
            f[7] = f[7]
                .split(';')
                .filter(|kv| {
                    let k = kv.split('=').next().unwrap();
                    k != "KS_VAF" && k != "KS_VAF_CI"
                })
                .collect::<Vec<_>>()
                .join(";");
            let keys: Vec<&str> = f[8].split(':').collect();
            let vals: Vec<&str> = f[9].split(':').collect();
            let keep: Vec<usize> = (0..keys.len())
                .filter(|&i| keys[i] != "VF" && keys[i] != "AF")
                .collect();
            let (k, v) = (
                keep.iter().map(|&i| keys[i]).collect::<Vec<_>>().join(":"),
                keep.iter().map(|&i| vals[i]).collect::<Vec<_>>().join(":"),
            );
            f[8] = k;
            f[9] = v;
            out.push_str(&f.join("\t"));
            out.push('\n');
        }
        out
    };

    let (plain, plain_log) = run_on("plain", &aligned, false);
    let (with, with_log) = run_on("with_vaf", &aligned, true);
    let (plain_vcf, with_vcf) = (read(&plain, "c.vcf"), read(&with, "c.vcf"));

    // Not requested: no pass, no VAF anywhere.
    assert!(
        !plain_log.contains("VAF"),
        "a run without --fusion-vaf-output ran the VAF pass:\n{plain_log}"
    );
    for needle in ["KS_VAF", "ID=VF,", "ID=AF,"] {
        assert!(
            !plain_vcf.contains(needle),
            "{needle} in a VCF without --fusion-vaf-output:\n{plain_vcf}"
        );
    }
    assert!(!records(&plain_vcf).is_empty(), "{plain_vcf}");
    assert!(
        records(&plain_vcf)
            .iter()
            .all(|r| r.split('\t').nth(8) == Some("MOL")),
        "{plain_vcf}"
    );
    let plain_tsv_vafs = tsv_vafs(&read(&plain, "c.tsv"));
    assert!(!plain_tsv_vafs.is_empty());
    assert!(
        plain_tsv_vafs.iter().flatten().all(|v| v == "NA"),
        "{plain_tsv_vafs:?}"
    );

    // Requested: the pass runs, and the calls TSV, the VAF TSV and the VCF all carry it.
    assert!(with_log.contains("junction VAF computed"), "{with_log}");
    assert!(with.join("c.vaf.tsv").exists());
    let with_tsv_vafs = tsv_vafs(&read(&with, "c.tsv"));
    assert!(
        with_tsv_vafs
            .iter()
            .any(|r| r.iter().all(|v| v.parse::<f64>().is_ok())),
        "the pair call's VAF in the calls TSV: {with_tsv_vafs:?}"
    );
    for decl in [
        "##INFO=<ID=KS_VAF,",
        "##INFO=<ID=KS_VAF_CI,",
        "##FORMAT=<ID=VF,",
        "##FORMAT=<ID=AF,",
    ] {
        assert!(
            with_vcf.lines().any(|l| l.starts_with(decl)),
            "{decl}\n{with_vcf}"
        );
    }
    let junction_recs: Vec<String> = records(&with_vcf)
        .into_iter()
        .filter(|r| r.contains("KS_TYPE=junction"))
        .collect();
    assert!(
        !junction_recs.is_empty(),
        "the pair call is in the VCF:\n{with_vcf}"
    );
    for r in &junction_recs {
        let af = format_value(r, "AF").expect("AF in FORMAT");
        assert!(af.parse::<f64>().is_ok(), "AF must be numeric: {r}");
        assert!(
            r.contains("KS_VAF="),
            "KS_VAF on every junction record: {r}"
        );
    }

    // Everything else is the same either way.
    for name in [
        "c.junctions.tsv",
        "c.contigs.fa",
        "c.breakends.tsv",
        "c.named.tsv",
    ] {
        assert_eq!(read(&plain, name), read(&with, name), "{name} moved");
    }
    let tsv_without_vaf = |d: &Path| -> String {
        let text = read(d, "c.tsv");
        let mut lines = text.lines();
        let header = lines.next().unwrap();
        let cols: Vec<&str> = header.split('\t').collect();
        let vaf_cols: Vec<usize> = ["vaf", "vaf_ci_lo", "vaf_ci_hi"]
            .iter()
            .map(|c| cols.iter().position(|x| x == c).unwrap())
            .collect();
        std::iter::once(header.to_string())
            .chain(lines.map(|l| {
                l.split('\t')
                    .enumerate()
                    .map(|(i, f)| if vaf_cols.contains(&i) { "NA" } else { f })
                    .collect::<Vec<_>>()
                    .join("\t")
            }))
            .collect::<Vec<_>>()
            .join("\n")
    };
    assert_eq!(
        tsv_without_vaf(&plain),
        tsv_without_vaf(&with),
        "the calls TSV differs beyond its VAF columns"
    );
    assert_eq!(
        plain_vcf,
        without_vaf(&with_vcf),
        "the VCF differs beyond its VAF fields"
    );

    // Requested over the same reads without alignments: nothing to count, so `.`, not zero.
    let stripped = dir.path().join("stripped.bam");
    strip_alignment(&aligned, &stripped);
    let (unaligned, _) = run_on("unaligned", &stripped, true);
    let unaligned_vcf = read(&unaligned, "c.vcf");
    let afs: Vec<String> = records(&unaligned_vcf)
        .iter()
        .filter(|r| r.contains("KS_TYPE=junction"))
        .map(|r| format_value(r, "AF").expect("AF in FORMAT"))
        .collect();
    assert!(!afs.is_empty());
    assert!(afs.iter().all(|af| af == "."), "{afs:?}");
}

/// [`align_pair_reads`], with a split-read cluster on EACH side of the pair call's junction for
/// the VAF pass to anchor on. Only the `pz*` reads are the pair path's (the `nz*` ones are
/// claimed by the named breakend), and the VAF pass wants several split reads per side, so each
/// `pz*` read is stored twice: as itself with the GENEC part aligned (the rest soft-clipped), and
/// as a second fragment `pz*m` with the GENEA part aligned (the GENEC part soft-clipped).
fn align_pair_reads_both_sides(fx: &Fixture, dst: &Path) {
    use rust_htslib::bam::{self, record::Aux, record::Cigar, record::CigarString, Read};
    let fasta = std::fs::read_to_string(&fx.fasta).unwrap();
    let chr1: Vec<u8> = fasta
        .split('>')
        .find(|b| b.starts_with("chr1\n"))
        .unwrap()
        .lines()
        .skip(1)
        .collect::<String>()
        .into_bytes();
    let find = |part: &[u8]| -> i64 {
        chr1.windows(part.len())
            .position(|w| w == part)
            .expect("each part is in chr1") as i64
    };
    let mut r = bam::Reader::from_path(&fx.bam).unwrap();
    let header = bam::Header::from_template(r.header());
    let mut recs = Vec::new();
    let mut n_side = [0usize; 2];
    for rec in r.records() {
        let rec = rec.unwrap();
        let name = String::from_utf8(rec.qname().to_vec()).unwrap();
        let gl = match (name.get(..2), name[2..].parse::<usize>()) {
            (Some("nz"), Ok(i)) => 40 + 5 * i,
            (Some("pz"), Ok(i)) => 30 + 3 * i,
            _ => {
                recs.push(rec);
                continue;
            }
        };
        let i: usize = name[2..].parse().unwrap();
        let stored = rec.seq().as_bytes();
        let fwd = if i % 2 == 1 { revcomp(&stored) } else { stored };
        let rx = match rec.aux(b"RX") {
            Ok(Aux::String(rx)) => Some(rx.to_string()),
            _ => None,
        };
        let mut sides = vec![(name.clone(), true)];
        if name.starts_with("pz") {
            sides.push((format!("{name}m"), false));
        }
        for (qname, left) in sides {
            let (pos, cig) = if left {
                (
                    find(&fwd[..gl]),
                    vec![
                        Cigar::Match(gl as u32),
                        Cigar::SoftClip((fwd.len() - gl) as u32),
                    ],
                )
            } else {
                (
                    find(&fwd[gl..]),
                    vec![
                        Cigar::SoftClip(gl as u32),
                        Cigar::Match((fwd.len() - gl) as u32),
                    ],
                )
            };
            let mut out = bam::Record::new();
            out.set(
                qname.as_bytes(),
                Some(&CigarString(cig)),
                &fwd,
                &vec![35u8; fwd.len()],
            );
            out.set_tid(0);
            out.set_pos(pos);
            out.set_mapq(60);
            out.set_flags(if i % 2 == 1 { 0x10 } else { 0 });
            out.set_mtid(-1);
            out.set_mpos(-1);
            if let Some(rx) = &rx {
                out.push_aux(b"RX", Aux::String(rx)).unwrap();
            }
            recs.push(out);
            if qname.starts_with("pz") {
                n_side[usize::from(!left)] += 1;
            }
        }
    }
    assert_eq!(
        n_side,
        [8, 8],
        "the pair path's junction reads, on both sides"
    );
    recs.sort_by_key(|r| {
        (
            if r.tid() < 0 { i32::MAX } else { r.tid() },
            r.pos(),
            r.qname().to_vec(),
        )
    });
    {
        let mut w = bam::Writer::from_path(dst, &header, bam::Format::Bam).unwrap();
        for r in &recs {
            w.write(r).unwrap();
        }
    }
    bam::index::build(dst, None, bam::index::Type::Bai, 1).unwrap();
}

/// Inputs that change what an output says are recorded in provenance (O-6): the
/// `--gene-annotation` path (anatomy segment names), `--vcf-breakends` (lone-breakend VCF
/// records), `--vcf-pass-only` (a VCF of the calls' records alone) and `--emit-unique-anchor` (the `n_unique_anchored` column) reach the sidecar, the
/// parquet's `kintsugi.*` metadata and the VCF header, with their defaults when not given.
#[test]
fn output_changing_inputs_are_in_the_provenance() {
    let dir = TempDir::new().unwrap();
    let fx = build(dir.path());
    let gtf = dir.path().join("genes.gtf");
    assert!(gtf.exists(), "the fixture's annotation");
    let record = |tag: &str, extra: &[&str]| -> Vec<(String, String, String, String)> {
        let d = dir.path().join(tag);
        std::fs::create_dir_all(&d).unwrap();
        let pq = d.join("c.parquet");
        let vcf = d.join("c.vcf");
        let mut args = inputs(&fx, &pq);
        args.extend(["--vcf-output".into(), vcf.to_str().unwrap().into()]);
        args.extend(extra.iter().map(|s| s.to_string()));
        run(&args);
        let sidecar: serde_json::Value =
            serde_json::from_str(&std::fs::read_to_string(d.join("c.provenance.json")).unwrap())
                .unwrap();
        let vcf_text = std::fs::read_to_string(&vcf).unwrap();
        let conn = duckdb::Connection::open_in_memory().unwrap();
        [
            "input_gene_annotation",
            "vcf_breakends",
            "vcf_pass_only",
            "emit_unique_anchor",
        ]
        .iter()
        .map(|k| {
            let header = vcf_text
                .lines()
                .find_map(|l| l.strip_prefix(&format!("##kintsugi_{k}=")))
                .unwrap_or_else(|| panic!("no ##kintsugi_{k}= in the VCF header"))
                .to_string();
            let kv: String = conn
                .query_row(
                    &format!(
                        "SELECT decode(value) FROM parquet_kv_metadata('{}') \
                             WHERE decode(key) = 'kintsugi.{k}'",
                        pq.display()
                    ),
                    [],
                    |r| r.get(0),
                )
                .unwrap_or_else(|e| panic!("kintsugi.{k} not in the parquet metadata: {e}"));
            let side = sidecar[*k]
                .as_str()
                .unwrap_or_else(|| panic!("{k} not in the sidecar"))
                .to_string();
            (k.to_string(), side, kv, header)
        })
        .collect()
    };
    let check = |rows: &[(String, String, String, String)], want: &[(&str, &str)]| {
        for ((k, side, kv, header), (wk, wv)) in rows.iter().zip(want) {
            assert_eq!(k, wk);
            assert_eq!(side, wv, "{k} in the sidecar");
            assert_eq!(kv, wv, "{k} in the parquet metadata");
            assert_eq!(header, wv, "{k} in the VCF header");
        }
    };
    check(
        &record("defaults", &[]),
        &[
            ("input_gene_annotation", "none"),
            ("vcf_breakends", "false"),
            ("vcf_pass_only", "false"),
            ("emit_unique_anchor", "false"),
        ],
    );
    check(
        &record(
            "given",
            &[
                "--gene-annotation",
                gtf.to_str().unwrap(),
                "--vcf-breakends",
                "--vcf-pass-only",
                "--emit-unique-anchor",
            ],
        ),
        &[
            ("input_gene_annotation", gtf.to_str().unwrap()),
            ("vcf_breakends", "true"),
            ("vcf_pass_only", "true"),
            ("emit_unique_anchor", "true"),
        ],
    );
}

/// The fixture's BAM with every record's storage strand turned: SEQ reverse-complemented,
/// QUAL reversed and 0x10 toggled, so each read's bases AS SEQUENCED are unchanged. An aligner
/// that had placed every read on the other strand would have written this.
fn flip_storage(src: &Path, dst: &Path) {
    use rust_htslib::bam::{self, Read};
    let mut r = bam::Reader::from_path(src).unwrap();
    let header = bam::Header::from_template(r.header());
    {
        let mut w = bam::Writer::from_path(dst, &header, bam::Format::Bam).unwrap();
        for rec in r.records() {
            let mut rec = rec.unwrap();
            let seq = revcomp(&rec.seq().as_bytes());
            let mut qual = rec.qual().to_vec();
            qual.reverse();
            let cigar = (rec.tid() >= 0).then(|| rec.cigar().take());
            let name = rec.qname().to_vec();
            rec.set(&name, cigar.as_ref(), &seq, &qual);
            rec.set_flags(rec.flags() ^ 0x10);
            w.write(&rec).unwrap();
        }
    }
    bam::index::build(dst, None, bam::index::Type::Bai, 1).unwrap();
}

/// Audit 6 C6-040: a bridge arm's junction-window molecule count (the report's `edge_molecules`,
/// shown on the bridged call's junction windows) counts the molecules carrying the arm's
/// gene->foreign boundary, wherever the boundary falls on the arm's contig and whatever strand
/// the BAM stored the reads on. Every arm read carries at least 40 gene bases and 75 foreign
/// ones, so all 8 molecules of each arm hold the 2 x (k - 3)-base window. The gene-first arm's
/// window used to sit k - 1 bases inside the gene (its junction was a k-mer index, not a base),
/// and the arms were assembled from the stored bases, so the aligned copy counted 7 and 8, the
/// strand-flipped copy 8 and 7, the unaligned copy 8 and 8.
#[test]
fn a_bridge_arms_edge_molecules_do_not_depend_on_storage() {
    let dir = TempDir::new().unwrap();
    let fx = build(dir.path());
    let flipped = dir.path().join("flipped.bam");
    flip_storage(&fx.bam, &flipped);
    let stripped = dir.path().join("stripped.bam");
    strip_alignment(&fx.bam, &stripped);
    let edges = |bam: &Path, tag: &str| -> Vec<(u64, u64)> {
        let f = fx_with_bam(&fx, bam);
        let html = dir.path().join(format!("{tag}.html"));
        let mut args = inputs(&f, &dir.path().join(format!("{tag}.parquet")));
        args.extend(["--fusion-html-report".into(), html.to_str().unwrap().into()]);
        run(&args);
        let r = report_json(&html);
        let (key, arms) = r["align"]
            .as_object()
            .unwrap()
            .iter()
            .find(|(k, _)| k.starts_with("BR1 "))
            .unwrap_or_else(|| panic!("{tag}: the bridged call has arm pileups"));
        let mut out: Vec<(u64, u64)> = arms
            .as_array()
            .unwrap()
            .iter()
            .map(|p| {
                (
                    p["contig_idx"].as_u64().unwrap(),
                    p["edge_molecules"]
                        .as_u64()
                        .unwrap_or_else(|| panic!("{tag} {key}: an arm without edge_molecules")),
                )
            })
            .collect();
        out.sort_unstable();
        out
    };
    let aligned = edges(&fx.bam, "aligned");
    assert_eq!(
        aligned,
        vec![(0, 8), (1, 8)],
        "aligned: each arm's 8 molecules"
    );
    assert_eq!(
        edges(&flipped, "flipped"),
        aligned,
        "strand-flipped storage"
    );
    assert_eq!(edges(&stripped, "stripped"), aligned, "alignments removed");
}

/// The input BAM with an earlier run's evidence tags on every record (`BK`, `XC`, `FX`, `FL`,
/// `FM`), as a re-run over that run's evidence BAM sees them.
fn add_stale_evidence_tags(src: &Path, dst: &Path) {
    use rust_htslib::bam::{self, record::Aux, Read};
    let mut r = bam::Reader::from_path(src).unwrap();
    let header = bam::Header::from_template(r.header());
    {
        let mut w = bam::Writer::from_path(dst, &header, bam::Format::Bam).unwrap();
        for rec in r.records() {
            let mut rec = rec.unwrap();
            for (t, v) in [
                (b"BK", "BE9 BR4 GENED"),
                (b"XC", "A+C"),
                (b"FX", "GENEB::GENED"),
                (b"FL", "AAAA...."),
                (b"FM", "....BBBB"),
            ] {
                rec.push_aux(t, Aux::String(v)).unwrap();
            }
            w.write(&rec).unwrap();
        }
    }
    bam::index::build(dst, None, bam::index::Type::Bai, 1).unwrap();
}

/// Every record of an evidence BAM: (qname, flags) -> its aux tags, as `XX:value` text.
fn evidence_records(path: &Path) -> std::collections::BTreeMap<(String, u16), Vec<String>> {
    use rust_htslib::bam::{self, record::Aux, Read};
    let mut r = bam::Reader::from_path(path).unwrap();
    let mut out = std::collections::BTreeMap::new();
    for rec in r.records() {
        let rec = rec.unwrap();
        let mut tags: Vec<String> = rec
            .aux_iter()
            .map(|x| {
                let (t, v) = x.unwrap();
                let v = match v {
                    Aux::String(s) => s.to_string(),
                    other => format!("{other:?}"),
                };
                format!("{}:{v}", String::from_utf8_lossy(t))
            })
            .collect();
        tags.sort();
        out.insert(
            (
                String::from_utf8_lossy(rec.qname()).into_owned(),
                rec.flags(),
            ),
            tags,
        );
    }
    out
}

/// A re-run over an earlier evidence BAM: every evidence tag of the earlier run on the input is
/// stripped where its record is copied, so this run's evidence BAM (pass-1 `FX`/`FL`, breakend
/// and bridge `BK`) is the one a run over the same reads without those tags writes, record for
/// record and tag for tag (`RX` passes through).
#[test]
fn an_input_s_evidence_tags_do_not_reach_the_evidence_bam() {
    let dir = TempDir::new().unwrap();
    let fx = build(dir.path());
    let stale = dir.path().join("stale.bam");
    add_stale_evidence_tags(&fx.bam, &stale);
    let run_on = |src: &Path, name: &str| -> PathBuf {
        let ev = dir.path().join(format!("{name}.evidence.bam"));
        let mut args = inputs(
            &fx_with_bam(&fx, src),
            &dir.path().join(format!("{name}.parquet")),
        );
        args.extend(["--reads-output".into(), ev.to_str().unwrap().into()]);
        run(&args);
        ev
    };
    let want = evidence_records(&run_on(&fx.bam, "clean"));
    let got = evidence_records(&run_on(&stale, "stale"));
    let has = |p: &str| want.values().any(|t| t.iter().any(|v| v.starts_with(p)));
    assert!(
        has("BK:BE") && has("FX:") && has("FL:"),
        "the fixture writes breakend and pass-1 records: {want:#?}"
    );
    assert!(
        want.values()
            .all(|t| t.iter().any(|v| v.starts_with("RX:"))),
        "RX passes through"
    );
    assert_eq!(got, want);
}

/// A `--vcf-output` path ending in `.gz` is written bgzipped with a tabix index beside it
/// (`<path>.tbi`): the decompressed bytes are the plain VCF's, byte for byte, and the index
/// returns each contig's records by region, as `bcftools`/`tabix` would. Nothing is left
/// behind but the two files.
#[test]
fn a_gz_vcf_output_is_bgzipped_and_tabix_indexed() {
    use rust_htslib::tbx::{self, Read as _};
    use std::io::Read as _;
    let dir = TempDir::new().unwrap();
    let fx = build(dir.path());
    let out = dir.path().join("out");
    std::fs::create_dir_all(&out).unwrap();
    let (plain, gz) = (out.join("c.vcf"), out.join("c.vcf.gz"));
    for vcf in [&plain, &gz] {
        let mut args = inputs(&fx, &out.join("c.parquet"));
        args.extend([
            "--vcf-output".to_string(),
            vcf.to_str().unwrap().to_string(),
        ]);
        run(&args);
    }
    let text = std::fs::read_to_string(&plain).unwrap();
    assert!(
        rust_htslib::bgzf::is_bgzip(&gz).unwrap(),
        "{} is not BGZF",
        gz.display()
    );
    let mut got = String::new();
    rust_htslib::bgzf::Reader::from_path(&gz)
        .unwrap()
        .read_to_string(&mut got)
        .unwrap();
    assert_eq!(got, text, "the .gz holds the plain VCF's bytes");

    let tbi = out.join("c.vcf.gz.tbi");
    assert!(tbi.exists(), "no tabix index beside {}", gz.display());
    let body: Vec<&str> = text.lines().filter(|l| !l.starts_with('#')).collect();
    let mut chroms: Vec<&str> = body.iter().map(|l| l.split('\t').next().unwrap()).collect();
    chroms.dedup();
    assert!(
        chroms.len() >= 2,
        "the fixture's records span contigs:\n{text}"
    );
    let mut r = tbx::Reader::from_path(&gz).unwrap();
    for chrom in chroms {
        let tid = r.tid(chrom).unwrap();
        r.fetch(tid, 0, u32::MAX as u64).unwrap();
        let fetched: Vec<String> = r
            .records()
            .map(|l| String::from_utf8(l.unwrap()).unwrap())
            .collect();
        let want: Vec<String> = body
            .iter()
            .filter(|l| l.split('\t').next() == Some(chrom))
            .map(|l| l.to_string())
            .collect();
        assert_eq!(fetched, want, "tabix fetch of {chrom}");
    }

    let mut names: Vec<String> = std::fs::read_dir(&out)
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
        .filter(|n| n.contains("vcf"))
        .collect();
    names.sort();
    assert_eq!(
        names,
        ["c.vcf", "c.vcf.gz", "c.vcf.gz.tbi"],
        "staging left behind"
    );
}
