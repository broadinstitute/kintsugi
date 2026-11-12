//! A balanced translocation whose two joins are each assembled twice (audit 6, C6-024).
//!
//! GENEA (chr1) and GENEB (chr2) swap arms: der1 = GENEA up to sense offset 1500, then GENEB from
//! 1000; der2 = GENEB up to `1000 + D`, then GENEA from 1500. A stretch D of GENEB (80 or 90
//! bases) sits on BOTH derivatives, so the assembler walks one contig A::B::A' through it, from
//! der1's join into der2's, and the reads of one derivative also assemble a contig of their own
//! join alone. Single-end 150-base reads, each crossing its join by 20 bases or more, so no read
//! links the two joins and the A::B::A' anatomy is `undetermined`.
//!
//! Two DNA joins, so two junctions, each written once. The A::B::A' contig's junction is its
//! first A->B transition; its other boundary is the join the standalone contig carries. Merging
//! used to key on each contig's first transition only, so that join was one junction (the
//! standalone contig's) and also the A::B::A' contig's second VCF boundary: three BND pairs for
//! two joins. A contig now offers each of its boundaries to merging: the A::B::A' contig's other
//! boundary has the standalone contig's walls, on the same sides, and joins that junction, which
//! is written once (its own BND pair) and counts both contigs.
//!
//! D = 90 assembles the A::B::A' contig reading der1's join first; D = 80 assembles it reverse
//! complemented, reading der2's join first (and a second contig of der2's join merges into it on
//! its walls), so each derivative's join is the duplicated one once.

#[allow(dead_code)]
mod common;

use common::assert_kintsugi_success;
use std::collections::HashMap;
use std::path::Path;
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

fn rc(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            _ => b'A',
        })
        .collect()
}

/// GENEA's join point (sense offset, = genome offset - 2000) and GENEB's.
const I: usize = 1500;
const J: usize = 1000;
/// Both genes start at genome offset 2000 on the forward strand.
const GENE_START: usize = 2000;

/// Writes the genome, the annotation and the reads; returns nothing (paths are fixed in `dir`).
/// `n1` molecules of der1 and `n2` of der2, starts evenly spaced so every read crosses its join by
/// 20 to 130 bases; odd molecules stored reverse-complemented; each molecule its own RX tag.
fn write_fixture(dir: &Path, d: usize, n1: usize, n2: usize) {
    write_fixture_snv(dir, d, n1, n2, None)
}

/// [`write_fixture`] with an SNV on der2's GENEA bases, `snv` bases past its join.
fn write_fixture_snv(dir: &Path, d: usize, n1: usize, n2: usize, snv: Option<usize>) {
    use rust_htslib::bam;
    let chroms: Vec<Vec<u8>> = (1..=2).map(|i| gen_seq(901 + 2 * i, 12_000)).collect();
    let mut fa = String::new();
    let mut fai = String::new();
    let mut offset = 0usize;
    for (i, c) in chroms.iter().enumerate() {
        let header = format!(">chr{}\n", i + 1);
        offset += header.len();
        fa.push_str(&header);
        fa.push_str(std::str::from_utf8(c).unwrap());
        fa.push('\n');
        fai.push_str(&format!(
            "chr{}\t{}\t{}\t{}\t{}\n",
            i + 1,
            c.len(),
            offset,
            c.len(),
            c.len() + 1
        ));
        offset += c.len() + 1;
    }
    std::fs::write(dir.join("ref.fa"), fa).unwrap();
    std::fs::write(dir.join("ref.fa.fai"), fai).unwrap();
    std::fs::write(
        dir.join("genes.gtf"),
        "chr1\tt\tgene\t2001\t5000\t.\t+\t.\tgene_name \"GENEA\";\n\
         chr2\tt\tgene\t2001\t5000\t.\t+\t.\tgene_name \"GENEB\";\n",
    )
    .unwrap();
    let a = &chroms[0][GENE_START..GENE_START + 3000];
    let b = &chroms[1][GENE_START..GENE_START + 3000];
    let der1 = [&a[I - 300..I], &b[J..J + 300]].concat();
    let mut der2 = [&b[J + d - 300..J + d], &a[I..I + 300]].concat();
    if let Some(v) = snv {
        let p = 300 + v;
        der2[p] = match der2[p] {
            b'A' => b'G',
            b'G' => b'T',
            b'T' => b'C',
            _ => b'A',
        };
    }

    let mut header = bam::Header::new();
    for (i, c) in chroms.iter().enumerate() {
        let mut sq = bam::header::HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", format!("chr{}", i + 1));
        sq.push_tag(b"LN", c.len() as i64);
        header.push_record(&sq);
    }
    let mut w = bam::Writer::from_path(dir.join("reads.bam"), &header, bam::Format::Bam).unwrap();
    let mut q = 0usize;
    for (tag, der, n) in [("d1", &der1, n1), ("d2", &der2, n2)] {
        for m in 0..n {
            let s = 170 + (110 * m) / n;
            let r = &der[s..s + 150];
            let seq = if m % 2 == 1 { rc(r) } else { r.to_vec() };
            q += 1;
            let half = |v: usize| -> String {
                (0..5)
                    .map(|i| b"ACGT"[(v >> (2 * i)) & 3] as char)
                    .collect()
            };
            let umi = format!("{}+{}", half(q), half(q * 7));
            let mut rec = bam::record::Record::new();
            rec.set(
                format!("{tag}m{m}").as_bytes(),
                None,
                &seq,
                &vec![40u8; seq.len()],
            );
            rec.set_tid(-1);
            rec.set_pos(-1);
            rec.set_mtid(-1);
            rec.set_mpos(-1);
            rec.set_flags(4);
            rec.push_aux(b"RX", bam::record::Aux::String(&umi)).unwrap();
            w.write(&rec).unwrap();
        }
    }
}

/// Runs the caller under its defaults (`--reference`, `--reference-kmers`; breakend
/// chaining off, which needs reference positions and is not what this tests). Returns the junction
/// TSV rows and the VCF.
fn run(d: usize, n: usize) -> (Vec<HashMap<String, String>>, String) {
    run_with(d, n, n, &[])
}

/// [`run`] with `n1` der1 and `n2` der2 molecules and `extra` arguments to `fusions`.
fn run_with(
    d: usize,
    n1: usize,
    n2: usize,
    extra: &[&str],
) -> (Vec<HashMap<String, String>>, String) {
    let tmp = TempDir::new().unwrap();
    let dir = tmp.path();
    write_fixture(dir, d, n1, n2);
    run_built(dir, extra)
}

/// Builds the index and filter for the fixture already written in `dir` and runs the caller as
/// [`run_with`] does.
fn run_built(dir: &Path, extra: &[&str]) -> (Vec<HashMap<String, String>>, String) {
    let p = |f: &str| dir.join(f).to_str().unwrap().to_string();
    assert_kintsugi_success(&[
        "build-fusion-index",
        "--gene-annotation",
        &p("genes.gtf"),
        "--fasta",
        &p("ref.fa"),
        "--min-gene-kmers",
        "1",
        "--output",
        &p("idx.duckdb"),
    ]);
    assert_kintsugi_success(&[
        "build-reference-kmers",
        "--fasta",
        &p("ref.fa"),
        "--output",
        &p("ref.duckdb"),
        "--bits-per-kmer",
        "16",
    ]);
    let (bam, idx, fa, refk) = (
        p("reads.bam"),
        p("idx.duckdb"),
        p("ref.fa"),
        p("ref.duckdb"),
    );
    let (out, jx, vcf) = (p("calls.parquet"), p("junctions.tsv"), p("calls.vcf"));
    let mut args: Vec<&str> = vec![
        "fusions",
        "--bam",
        &bam,
        "--index",
        &idx,
        "--reference",
        &fa,
        "--reference-kmers",
        &refk,
        "--breakends",
        "false",
        "--breakend-names",
        "false",
        "--sample-id",
        "SAMPLE01",
        "--output",
        &out,
        "--fusion-junction-calls",
        &jx,
        "--vcf-output",
        &vcf,
    ];
    args.extend_from_slice(extra);
    assert_kintsugi_success(&args);
    let tsv = std::fs::read_to_string(dir.join("junctions.tsv")).unwrap();
    let mut lines = tsv.lines();
    let hdr: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let rows = lines
        .map(|l| {
            hdr.iter()
                .zip(l.split('\t'))
                .map(|(k, v)| (k.to_string(), v.to_string()))
                .collect()
        })
        .collect();
    (
        rows,
        std::fs::read_to_string(dir.join("calls.vcf")).unwrap(),
    )
}

/// The two DNA joins, 1-based: (GENEA's wall on chr1, GENEB's wall on chr2). der1 keeps GENEA's
/// bases up to its wall and GENEB's from its wall; der2 the other sides.
fn joins(d: usize) -> [(&'static str, i64, i64); 2] {
    let g = GENE_START as i64;
    [
        ("der1", g + I as i64, g + J as i64 + 1),
        ("der2", g + I as i64 + 1, g + (J + d) as i64),
    ]
}

/// A junction TSV row's walls as (GENEA's, GENEB's), whichever order the row names the genes in.
fn row_walls(r: &HashMap<String, String>) -> (i64, i64) {
    let w = |s: &str| {
        r[&format!("breakpoint_{s}")]
            .parse::<i64>()
            .unwrap_or_else(|_| panic!("a junction without walls: {r:?}"))
    };
    if r["gene_a"] == "GENEA" {
        (w("a"), w("b"))
    } else {
        (w("b"), w("a"))
    }
}

/// Every junction BND pair in the VCF: its base ID (`J<n>` or `J<n>.<b>`) and its two ends'
/// positions as (chr1, chr2).
fn bnd_pairs(vcf: &str) -> Vec<(String, (i64, i64))> {
    let mut by_id: HashMap<String, (Option<i64>, Option<i64>)> = HashMap::new();
    for l in vcf.lines().filter(|l| !l.starts_with('#')) {
        let f: Vec<&str> = l.split('\t').collect();
        if !f[7].split(';').any(|kv| kv == "KS_TYPE=junction") {
            continue;
        }
        let (stem, _) = f[2].rsplit_once(':').expect("ID <event>:<0|1>");
        let pos: i64 = f[1].parse().unwrap();
        let e = by_id.entry(stem.to_string()).or_default();
        match f[0] {
            "chr1" => e.0 = Some(pos),
            "chr2" => e.1 = Some(pos),
            c => panic!("a junction end on {c}"),
        }
    }
    let mut out: Vec<(String, (i64, i64))> = by_id
        .into_iter()
        .map(|(id, (x, y))| (id.clone(), (x.unwrap(), y.unwrap())))
        .collect();
    out.sort();
    out
}

/// Within the bases a microhomology gives both walls (1 at D = 80's der2 join, where GENEB's
/// wall reads 3081 for the true 3080) and lets a VCF record move (`HOMLEN`).
fn near(x: (i64, i64), y: (i64, i64)) -> bool {
    (x.0 - y.0).abs() <= 2 && (x.1 - y.1).abs() <= 2
}

#[test]
fn each_join_of_a_reciprocal_with_a_shared_stretch_is_one_junction_written_once() {
    for (d, n) in [(90usize, 40usize), (80, 20)] {
        let (rows, vcf) = run(d, n);
        let ctx = format!("D={d} n={n}\n{rows:#?}\n{vcf}");
        // The shape under test: one junction's representative is the A::B::A' contig.
        assert!(
            rows.iter()
                .any(|r| r["anatomy_chain"] == "GENEA::GENEB::GENEA"
                    && r["anatomy"] == "undetermined"),
            "the fixture no longer assembles an A::B::A' contig: {ctx}"
        );
        // Two joins, two junctions.
        assert_eq!(rows.len(), 2, "{ctx}");
        let pairs = bnd_pairs(&vcf);
        for (name, wa, wb) in joins(d) {
            let mine: Vec<&HashMap<String, String>> = rows
                .iter()
                .filter(|r| near(row_walls(r), (wa, wb)))
                .collect();
            assert_eq!(mine.len(), 1, "one junction row for {name}: {ctx}");
            assert_eq!(mine[0]["junction_pass"], "true", "{name}: {ctx}");
            // Written once: one BND pair at this join, not one per contig that carries it.
            let written: Vec<&String> = pairs
                .iter()
                .filter(|(_, ends)| near(*ends, (wa, wb)))
                .map(|(id, _)| id)
                .collect();
            assert_eq!(
                written.len(),
                1,
                "{name} written once, got {written:?}: {ctx}"
            );
        }
        assert_eq!(pairs.len(), 2, "two BND pairs for two joins: {ctx}");
        // The A::B::A' contig carries both joins and is written with its reciprocal twin (audit 7
        // C7-008), so each join's junction holds one boundary of each, plus the join's standalone
        // contig where one assembles: der2's alone at D = 90, both joins' at D = 80. Every contig
        // that carries a join is merged into that join's ONE junction.
        let mut merged: Vec<(&str, &str)> = rows
            .iter()
            .map(|r| {
                let name = joins(d)
                    .into_iter()
                    .find(|(_, wa, wb)| near(row_walls(r), (*wa, *wb)))
                    .unwrap()
                    .0;
                (name, r["n_contigs_merged"].as_str())
            })
            .collect();
        merged.sort();
        let standalone = |name: &str| usize::from(name == "der2" || d == 80);
        let expected: Vec<(&str, String)> = ["der1", "der2"]
            .into_iter()
            .map(|name| (name, (2 + standalone(name)).to_string()))
            .collect();
        let merged: Vec<(&str, String)> = merged
            .into_iter()
            .map(|(n, m)| (n, m.to_string()))
            .collect();
        assert_eq!(merged, expected, "{ctx}");
    }
}

/// Every junction BND pair in the VCF with its `FILTER`: (base ID, FILTER, (chr1, chr2) positions).
fn bnd_pairs_with_filter(vcf: &str) -> Vec<(String, String, (i64, i64))> {
    let filters: HashMap<String, String> = vcf
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            let (stem, _) = f[2].rsplit_once(':').expect("ID <event>:<0|1>");
            (stem.to_string(), f[6].to_string())
        })
        .collect();
    bnd_pairs(vcf)
        .into_iter()
        .map(|(id, ends)| {
            let filter = filters[&id].clone();
            (id, filter, ends)
        })
        .collect()
}

/// C6-024 composed with C6-026 (every judged junction is written, its verdict in `FILTER`). The
/// junction gate (`--min-junction-spanning-molecules`, independent molecules) passes one join's junction and
/// rejects the other's (`junction_spanning`) while the A::B::A' contig carries both joins:
///
/// - der1 40 molecules, der2 35, gate 27: the A::B::A' contig's junction (der1's join, 29
///   independent molecules) is the call, and writes its own join. der2's join is the A::B::A'
///   contig's reciprocal twin (audit 7 C7-008), its own junction (25, rejected): it is written
///   once, by the twin, with the twin's verdict. *Change after v0.1.28 (audit 8 ACC-1; Mark: B):*
///   a call's record never deferred to a rejected one, so the call kept der2's join as a PASS
///   record carrying der1's count beside the twin's rejected record; a join the call's own twin
///   is now goes to the twin whatever its verdict.
/// - der1 30, der2 70, gate 33: the standalone junction (der2's join, 37) is the call; the
///   rejected A::B::A' junction (29) writes its own join only, and the call's join is written
///   once, as the call.
#[test]
fn a_join_a_call_shares_with_a_rejected_junction_stays_with_the_call_unless_it_is_the_calls_twin() {
    let [(_, d1a, d1b), (_, d2a, d2b)] = joins(90);
    let (der1, der2) = ((d1a, d1b), (d2a, d2b));
    for (n1, n2, gate, aba_is_the_call) in [(40usize, 35usize, "27", true), (30, 70, "33", false)] {
        let (rows, vcf) = run_with(90, n1, n2, &["--min-junction-spanning-molecules", gate]);
        let ctx = format!("n1={n1} n2={n2} gate={gate}\n{rows:#?}\n{vcf}");
        assert_eq!(rows.len(), 2, "two joins, two junctions: {ctx}");
        // The row of each join, and its `J<n>` (its 1-based junction TSV row).
        let row_of = |w: (i64, i64)| {
            let i = rows
                .iter()
                .position(|r| near(row_walls(r), w))
                .unwrap_or_else(|| panic!("no junction row at {w:?}: {ctx}"));
            (&rows[i], format!("J{}", i + 1))
        };
        let ((r1, j1), (r2, j2)) = (row_of(der1), row_of(der2));
        let (call, call_j, call_join, rejected_j, rejected_join) = if aba_is_the_call {
            (r1, &j1, der1, &j2, der2)
        } else {
            (r2, &j2, der2, &j1, der1)
        };
        let rejected = if aba_is_the_call { r2 } else { r1 };
        assert_eq!(call["junction_pass"], "true", "{ctx}");
        assert_eq!(rejected["junction_pass"], "false", "{ctx}");
        let pairs = bnd_pairs_with_filter(&vcf);
        let pass: Vec<&(String, String, (i64, i64))> =
            pairs.iter().filter(|(_, f, _)| f == "PASS").collect();
        let other: Vec<&(String, String, (i64, i64))> =
            pairs.iter().filter(|(_, f, _)| f != "PASS").collect();
        // The rejected junction is written at its own join, under its own row's ID, as ONE
        // boundary from its walls: a rejected junction is never decomposed for the VCF (C6-026
        // as revised), so even the A::B::A' contig's rejected junction is `J<n>`, not `J<n>.0`,
        // and the join the call writes is not among its boundaries at all.
        assert_eq!(other.len(), 1, "{ctx}");
        assert_eq!(other[0].1, "junction_spanning", "{ctx}");
        assert!(near(other[0].2, rejected_join), "{ctx}");
        assert_eq!(&other[0].0, rejected_j, "{ctx}");
        if aba_is_the_call {
            // The call writes its own join only (J<n>.0); der2's join is the twin's, rejected.
            assert_eq!(pass.len(), 1, "{ctx}");
            assert!(pass[0].0.starts_with(&format!("{call_j}.")), "{ctx}");
            assert!(near(pass[0].2, der1), "{ctx}");
            assert_eq!(pairs.len(), 2, "each join written once: {ctx}");
        } else {
            // The call's join once, as the call; the A::B::A' event lacks that boundary.
            assert_eq!(pass.len(), 1, "{ctx}");
            assert_eq!(&pass[0].0, call_j, "{ctx}");
            assert!(near(pass[0].2, call_join), "{ctx}");
            assert_eq!(pairs.len(), 2, "each join written once: {ctx}");
        }
    }
}

/// A TSV's rows, each a header-keyed map.
fn tsv_rows(path: &Path) -> Vec<HashMap<String, String>> {
    let text = std::fs::read_to_string(path).unwrap();
    let mut lines = text.lines();
    let hdr: Vec<&str> = lines.next().unwrap().split('\t').collect();
    lines
        .map(|l| {
            hdr.iter()
                .zip(l.split('\t'))
                .map(|(k, v)| (k.to_string(), v.to_string()))
                .collect()
        })
        .collect()
}

/// FIXREP-2 (the second trigger of RPT-2 / N-1): only a junction positively oriented AGAINST the
/// pair is left out of the call's representative (D3). The junction of der2's join (50 molecules,
/// 33 independent) clears the junction gate (`--min-junction-spanning-molecules 30`); the junction of der1's
/// join (45 molecules, 26 independent, own verdict PASS) does not. The gated junction is the
/// A::B::A' contig's reciprocal twin (audit 7 C7-008); its anatomy is `undetermined` (no fragment
/// links the contig's two joins), so it names no order. It reads GENEB before GENEA, which is how
/// the contig happened to be assembled, not an order. At 3d04848 that reading excluded it as
/// "against the pair", so the ungated junction represented the call (card, breakpoints TSV, VAF
/// anchor) while the VCF wrote the gated one as the call's PASS record. The gated junction
/// represents the call in every view.
#[test]
fn a_gated_junction_whose_anatomy_names_no_order_represents_the_call() {
    let tmp = TempDir::new().unwrap();
    let dir = tmp.path();
    write_fixture_snv(dir, 90, 45, 50, Some(10));
    let p = |f: &str| dir.join(f).to_str().unwrap().to_string();
    assert_kintsugi_success(&[
        "build-fusion-index",
        "--gene-annotation",
        &p("genes.gtf"),
        "--fasta",
        &p("ref.fa"),
        "--min-gene-kmers",
        "1",
        "--output",
        &p("idx.duckdb"),
    ]);
    assert_kintsugi_success(&[
        "build-reference-kmers",
        "--fasta",
        &p("ref.fa"),
        "--output",
        &p("ref.duckdb"),
        "--bits-per-kmer",
        "16",
    ]);
    let args = [
        "fusions",
        "--bam",
        &p("reads.bam"),
        "--index",
        &p("idx.duckdb"),
        "--reference",
        &p("ref.fa"),
        "--reference-kmers",
        &p("ref.duckdb"),
        "--breakends",
        "false",
        "--breakend-names",
        "false",
        "--sample-id",
        "SAMPLE01",
        "--min-supporting-fragments",
        "1",
        "--min-junction-spanning-molecules",
        "30",
        "--output",
        &p("calls.parquet"),
        "--tsv-output",
        &p("calls.tsv"),
        "--fusion-junction-calls",
        &p("junctions.tsv"),
        "--breakpoints-output",
        &p("bp.tsv"),
        "--fusion-html-report",
        &p("report.html"),
        "--vcf-output",
        &p("calls.vcf"),
    ];
    assert_kintsugi_success(&args);
    let rows = tsv_rows(&dir.join("junctions.tsv"));
    let vcf = std::fs::read_to_string(dir.join("calls.vcf")).unwrap();
    let ctx = format!("{rows:#?}\n{vcf}");
    // The fixture's shape: two junctions, the gated one `undetermined`, the other ungated.
    assert_eq!(rows.len(), 2, "{ctx}");
    let gated: Vec<&HashMap<String, String>> = rows
        .iter()
        .filter(|r| r["junction_pass"] == "true")
        .collect();
    assert_eq!(gated.len(), 1, "one junction clears the gate: {ctx}");
    let gated = gated[0];
    assert_eq!(gated["anatomy"], "undetermined", "{ctx}");
    let other = rows.iter().find(|r| r["junction_pass"] == "false").unwrap();
    assert_eq!(other["junction_filter"], "PASS", "own verdict PASS: {ctx}");
    let iso = gated["isoform"].clone();

    // The VCF's PASS records are the gated junction's.
    let pass_iso: Vec<String> = vcf
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| l.split('\t').collect::<Vec<_>>())
        .filter(|f| f[6] == "PASS")
        .filter_map(|f| {
            f[7].split(';')
                .find_map(|kv| kv.strip_prefix("KS_ISOFORM="))
                .map(str::to_string)
        })
        .collect();
    assert!(
        !pass_iso.is_empty() && pass_iso.iter().all(|x| *x == iso),
        "the VCF's PASS records are the gated junction's: {ctx}"
    );
    // The breakpoints TSV's first row (the VAF anchor) is the gated junction.
    let bp = tsv_rows(&dir.join("bp.tsv"));
    assert_eq!(bp[0]["isoform"], iso, "{bp:#?}\n{ctx}");
    // The card's representative is the gated junction.
    let html = std::fs::read_to_string(dir.join("report.html")).unwrap();
    let s = html.find("const REPORT = ").unwrap() + "const REPORT = ".len();
    let e = s + html[s..].find(";</script>").unwrap();
    let r: serde_json::Value = serde_json::from_str(&html[s..e]).unwrap();
    let card = r["calls_of_record"]
        .as_array()
        .unwrap()
        .iter()
        .find(|c| {
            let g = (c["gene_a"].as_str().unwrap(), c["gene_b"].as_str().unwrap());
            g == ("GENEA", "GENEB") || g == ("GENEB", "GENEA")
        })
        .expect("GENEA::GENEB is a call of record")
        .clone();
    let pjs = card["pair_junctions"]
        .as_array()
        .expect("the card's junctions");
    assert_eq!(pjs[0]["representative"], true, "{card}");
    assert_eq!(pjs[0]["isoform"].to_string(), iso, "{card}\n{ctx}");
    assert_eq!(pjs[0]["junction_pass"], true, "{card}");
}

/// Audit 7 C7-045, end to end: both joins' junctions are `undetermined` A::B::A' contigs (no
/// fragment links the joins, and these single-end reads give no library fragment length to say
/// one could have), so neither names an order and the call falls back to index order. With the
/// anatomy not applied (`Orientations::apply_anatomy` emptied), each junction's transition would
/// name the pair's order, the two in opposite senses, and the call would read `reciprocal`.
#[test]
fn undetermined_junctions_give_the_call_no_order() {
    let out = TempDir::new().unwrap();
    let calls_tsv = out.path().join("calls.tsv");
    for (d, n) in [(90usize, 40usize), (80, 20)] {
        let (rows, vcf) = run_with(d, n, n, &["--tsv-output", calls_tsv.to_str().unwrap()]);
        let ctx = format!("D={d} n={n}\n{rows:#?}\n{vcf}");
        assert_eq!(rows.len(), 2, "{ctx}");
        assert!(rows.iter().all(|r| r["anatomy"] == "undetermined"), "{ctx}");
        let calls = tsv_rows(&calls_tsv);
        assert_eq!(calls.len(), 1, "{ctx}");
        assert_eq!(calls[0]["partner_order"], "index", "{ctx}");
    }
}

/// Audit 8 ACC-2 (Mark: B). One DNA molecule carrying both joins: 60 bases of GENEB inserted into
/// GENEA, which loses `loss` bases there (A1 | B | A2). Single-end 150-base reads tile it, and
/// most of them read through the whole insert, so they link the two joins: the contig's anatomy
/// is `complex`. With `swap` GENEA is on chr2 and GENEB on chr1, so the inserted gene has the
/// lower gene index. `n` molecules, each its own RX tag; odd ones stored reverse-complemented.
fn write_insertion(dir: &Path, loss: usize, n: usize, swap: bool) {
    use rust_htslib::bam;
    let chroms: Vec<Vec<u8>> = (1..=2).map(|i| gen_seq(901 + 2 * i, 12_000)).collect();
    let mut fa = String::new();
    let mut fai = String::new();
    let mut offset = 0usize;
    for (i, c) in chroms.iter().enumerate() {
        let header = format!(">chr{}\n", i + 1);
        offset += header.len();
        fa.push_str(&header);
        fa.push_str(std::str::from_utf8(c).unwrap());
        fa.push('\n');
        fai.push_str(&format!(
            "chr{}\t{}\t{}\t{}\t{}\n",
            i + 1,
            c.len(),
            offset,
            c.len(),
            c.len() + 1
        ));
        offset += c.len() + 1;
    }
    std::fs::write(dir.join("ref.fa"), fa).unwrap();
    std::fs::write(dir.join("ref.fa.fai"), fai).unwrap();
    let (host_chr, ins_chr) = if swap { (2, 1) } else { (1, 2) };
    std::fs::write(
        dir.join("genes.gtf"),
        format!(
            "chr{host_chr}\tt\tgene\t2001\t5000\t.\t+\t.\tgene_name \"GENEA\";\n\
             chr{ins_chr}\tt\tgene\t2001\t5000\t.\t+\t.\tgene_name \"GENEB\";\n"
        ),
    )
    .unwrap();
    let a = &chroms[host_chr - 1][GENE_START..GENE_START + 3000];
    let b = &chroms[ins_chr - 1][GENE_START..GENE_START + 3000];
    let der = [&a[I - 300..I], &b[J..J + 60], &a[I + loss..I + loss + 300]].concat();
    let mut header = bam::Header::new();
    for (i, c) in chroms.iter().enumerate() {
        let mut sq = bam::header::HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", format!("chr{}", i + 1));
        sq.push_tag(b"LN", c.len() as i64);
        header.push_record(&sq);
    }
    let mut w = bam::Writer::from_path(dir.join("reads.bam"), &header, bam::Format::Bam).unwrap();
    for m in 0..n {
        // Starts from 200 to 290: every read covers the 60-base insert and both joins.
        let st = 200 + (90 * m) / n;
        let r = &der[st..st + 150];
        let seq = if m % 2 == 1 { rc(r) } else { r.to_vec() };
        let half = |v: usize| -> String {
            (0..5)
                .map(|i| b"ACGT"[(v >> (2 * i)) & 3] as char)
                .collect()
        };
        let umi = format!("{}+{}", half(m + 1), half((m + 1) * 7));
        let mut rec = bam::record::Record::new();
        rec.set(
            format!("ins{m}").as_bytes(),
            None,
            &seq,
            &vec![40u8; seq.len()],
        );
        rec.set_tid(-1);
        rec.set_pos(-1);
        rec.set_mtid(-1);
        rec.set_mpos(-1);
        rec.set_flags(4);
        rec.push_aux(b"RX", bam::record::Aux::String(&umi)).unwrap();
        w.write(&rec).unwrap();
    }
}

/// Audit 8 ACC-2 (Mark: B): a contig whose fragments show ONE molecule carrying both of its joins
/// (anatomy `complex`) is not a reciprocal translocation. Both joins are still junctions of their
/// own (the reciprocal twin, C7-008), but the twin names no order: the call reads GENEA (the host)
/// to GENEB 5'->3' as before the twin, not `reciprocal`, and gene_a stays GENEA when GENEB has the
/// lower gene index. Outer GENEA pieces 700 bases apart, and 62 (the reciprocal shape, made
/// complex by the reads that link the joins).
#[test]
fn a_complex_contigs_twin_does_not_make_the_call_reciprocal() {
    for loss in [700usize, 62] {
        for swap in [false, true] {
            let tmp = TempDir::new().unwrap();
            let dir = tmp.path();
            write_insertion(dir, loss, 40, swap);
            let calls_tsv = dir.join("calls.tsv");
            let (rows, vcf) = run_built(dir, &["--tsv-output", calls_tsv.to_str().unwrap()]);
            let calls = tsv_rows(&calls_tsv);
            let ctx = format!("loss={loss} swap={swap}\n{rows:#?}\n{calls:#?}\n{vcf}");
            // The shape under test: a complex A::B::A' contig.
            assert!(rows.iter().any(|r| r["anatomy"] == "complex"), "{ctx}");
            assert_eq!(calls.len(), 1, "{ctx}");
            assert_eq!(calls[0]["partner_order"], "5to3", "{ctx}");
            assert_eq!(
                (calls[0]["gene_a"].as_str(), calls[0]["gene_b"].as_str()),
                ("GENEA", "GENEB"),
                "the host is the 5' partner: {ctx}"
            );
        }
    }
}

/// Audit 8 ACC-1 (Mark: B): every join is written once, with its own verdict. A balanced
/// translocation whose A::B::A' contig carries both joins (der1 40 molecules, der2 35), the
/// junction gate at 27 independent molecules: der1's join (29) passes, der2's (25, the A::B::A'
/// contig's reciprocal twin) does not. The junction TSV says der2's join does not pass, and the
/// VCF agrees. Before, the A::B::A' contig's call kept der2's join as one of its own PASS records
/// (carrying der1's support count) beside the twin's own rejected record.
#[test]
fn a_join_whose_twin_fails_is_not_a_pass_record_of_the_call() {
    let [(_, d1a, d1b), (_, d2a, d2b)] = joins(90);
    let (der1, der2) = ((d1a, d1b), (d2a, d2b));
    let (rows, vcf) = run_with(90, 40, 35, &["--min-junction-spanning-molecules", "27"]);
    let ctx = format!("{rows:#?}\n{vcf}");
    let pairs = bnd_pairs_with_filter(&vcf);
    // Every row's verdict and every BND pair's FILTER agree at each join.
    for (join, name) in [(der1, "der1"), (der2, "der2")] {
        let row = rows.iter().find(|r| near(row_walls(r), join));
        let at: Vec<&(String, String, (i64, i64))> =
            pairs.iter().filter(|(_, _, e)| near(*e, join)).collect();
        let pass_at = at.iter().any(|(_, f, _)| f == "PASS");
        match row {
            Some(r) => assert_eq!(
                pass_at,
                r["junction_pass"] == "true",
                "{name}: the VCF's FILTER and the junction TSV disagree: {ctx}"
            ),
            None => assert!(!pass_at, "{name}: a PASS record without a junction: {ctx}"),
        }
        assert!(at.len() <= 1, "{name} written once: {ctx}");
    }
    assert!(
        pairs.iter().any(|(_, f, e)| f == "PASS" && near(*e, der1)),
        "der1's join is the call: {ctx}"
    );
}
