//! A junction with bases inserted between the two genes' walls, and the second pass.
//!
//! The second pass recruits fragments that carry a junction contig's genome-novel k-mers (the C
//! table) but no k-mer of the partner gene. An insertion of N bases between the walls widens the
//! junction's wall interval to N + 2 bases. When the inserted bases are genome sequence (a
//! templated insertion: a piece of another locus), every window wholly inside them is in the
//! reference k-mer filter, so the junction's novelty is two runs, gene A into the insert and the
//! insert into gene B, and once N >= k - 2 neither run covers the whole interval. The C table
//! must not ask a novelty run to span the junction; the spanning rule is a molecule's, and is
//! asked of each recruit's own contig-space footprint (audit 6, C6-113 follow-up).
//!
//! Credit also asks for a block of windows that cross a wall (the credit guard, CRIT-2, default
//! 5): each covering that wall's uncertainty region with a confidently placed base either side.
//! Across an insert both walls are confident, their regions narrow, so a recruit reading across
//! either wall carries the junction whatever the insert's length.
//!
//! The fixture: GENEA's end, an insert, GENEB's start, carried by
//! - two organic molecules (pass 1): GENEA, the insert and 50-55 bases of GENEB, one short of the
//!   default three-molecule floor;
//! - four recruits: GENEA, the insert and 10 bases of GENEB: no GENEB k-mer, so pass 1 cannot
//!   admit them; each reads through the last GENEA base and the first GENEB bases, so each covers
//!   the wall interval. Distinct UMIs: four molecules, which lift the call over the floor.
//!
//! Synthetic sequence throughout (xorshift); GENEA and GENEB are illustrative names.
#[allow(dead_code)]
mod common;
use common::assert_kintsugi_success;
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

/// GENEA (chr1:101-400), GENEB (chr1:1401-1700), and an intergenic locus later on the same
/// chromosome that a templated insert is copied from.
fn genes() -> (Vec<u8>, Vec<u8>, Vec<u8>) {
    (gen_seq(701, 300), gen_seq(703, 300), gen_seq(705, 200))
}

/// Where the inserted bases come from.
#[derive(Clone, Copy, Debug)]
enum Insert {
    /// Genome sequence: `len` bases of the intergenic locus.
    Templated(usize),
    /// Sequence found nowhere in the genome.
    Random(usize),
}

impl Insert {
    fn bases(self) -> Vec<u8> {
        let (_, _, source) = genes();
        match self {
            Insert::Templated(n) => source[50..50 + n].to_vec(),
            Insert::Random(n) => gen_seq(715, n),
        }
    }
}

struct Reference {
    fasta: PathBuf,
    index: PathBuf,
    filter: PathBuf,
    positions: PathBuf,
}

/// The genome, its annotation, fusion index, reference k-mer filter and reference positions,
/// built as the recommended index is (genome-unique gene k-mers, edit-distance filter).
fn reference(dir: &Path) -> Reference {
    let (gene_a, gene_b, source) = genes();
    let genome = [
        gen_seq(707, 100),
        gene_a,
        gen_seq(709, 1000),
        gene_b,
        gen_seq(711, 500),
        source,
        gen_seq(713, 100),
    ]
    .concat();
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
         chr1\tt\tgene\t1401\t1700\t.\t+\t.\tgene_name \"GENEB\";\n",
    )
    .unwrap();
    let index = dir.join("idx.duckdb");
    assert_kintsugi_success(&[
        "build-fusion-index",
        "--gene-annotation",
        gtf.to_str().unwrap(),
        "--fasta",
        fasta.to_str().unwrap(),
        "--min-gene-kmers",
        "1",
        "--check-genome-uniqueness",
        "--edit-distance-filter",
        "1",
        "--gene-padding",
        "150",
        "--output",
        index.to_str().unwrap(),
    ]);
    let filter = dir.join("ref.duckdb");
    assert_kintsugi_success(&[
        "build-reference-kmers",
        "--fasta",
        fasta.to_str().unwrap(),
        "--output",
        filter.to_str().unwrap(),
        "--bits-per-kmer",
        "16",
    ]);
    let positions = dir.join("positions.duckdb");
    assert_kintsugi_success(&[
        "build-reference-positions",
        "--fasta",
        fasta.to_str().unwrap(),
        "--output",
        positions.to_str().unwrap(),
        "--sample-mod",
        "1",
    ]);
    Reference {
        fasta,
        index,
        filter,
        positions,
    }
}

/// The recruits' UMIs, one molecule each.
const RECRUIT_UMIS: [&str; 4] = ["GTA-CCA", "TCA-GAC", "ACG-TGT", "CGT-ACA"];

/// The sample (see the module doc), unmapped and unpaired as a FASTQ import writes it, plus
/// `extra` records: (name, bases, UMI).
fn write_sample(path: &Path, insert: Insert, extra: &[(String, Vec<u8>, &str)]) {
    write_sample_with(path, &insert.bases(), extra)
}

/// [`write_sample`] with the inserted bases given.
fn write_sample_with(path: &Path, ins: &[u8], extra: &[(String, Vec<u8>, &str)]) {
    let (gene_a, gene_b, _) = genes();
    let mut recs: Vec<(String, Vec<u8>, String)> = Vec::new();
    for i in 0..2usize {
        let s = 200 + 7 * i;
        recs.push((
            format!("org{i}"),
            [&gene_a[s..300], ins, &gene_b[0..50 + 5 * i]].concat(),
            format!("OGA-{i:03}"),
        ));
    }
    for (i, umi) in RECRUIT_UMIS.iter().enumerate() {
        let s = 150 + 9 * i;
        recs.push((
            format!("rc{i}"),
            [&gene_a[s..300], ins, &gene_b[0..10]].concat(),
            umi.to_string(),
        ));
    }
    for (name, seq, umi) in extra {
        recs.push((name.clone(), seq.clone(), umi.to_string()));
    }
    recs.sort();
    let genome_len = 100 + 300 + 1000 + 300 + 500 + 200 + 100;
    let mut header = bam::Header::new();
    let mut sq = bam::header::HeaderRecord::new(b"SQ");
    sq.push_tag(b"SN", "chr1");
    sq.push_tag(b"LN", genome_len as i64);
    header.push_record(&sq);
    let mut w = bam::Writer::from_path(path, &header, bam::Format::Bam).unwrap();
    for (name, seq, umi) in &recs {
        let mut rec = bam::Record::new();
        rec.set(name.as_bytes(), None, seq, &vec![30u8; seq.len()]);
        rec.set_tid(-1);
        rec.set_pos(-1);
        rec.set_mtid(-1);
        rec.set_mpos(-1);
        rec.set_flags(0x4);
        rec.push_aux(b"RX", bam::record::Aux::String(umi)).unwrap();
        w.write(&rec).unwrap();
    }
}

/// What one run at the defaults says about the junction.
struct Outcome {
    /// The calls TSV's `filter` for the GENEA/GENEB call.
    filter: String,
    /// The junction contig's `n_recruited` and `n_recruit_raw` (contigs FASTA).
    n_recruited: usize,
    n_recruit_raw: usize,
    /// Names of the evidence-BAM records carrying a second-pass `XC` tag.
    xc: Vec<String>,
    /// The junction contig's `junction_interval` width minus one (`hi - lo`), or `None` when NA.
    interval_span: Option<usize>,
    log: String,
}

fn run(dir: &Path, r: &Reference, bam_path: &Path, tag: &str) -> Outcome {
    let p = |ext: &str| dir.join(format!("{tag}.{ext}"));
    let s = |p: &PathBuf| p.to_str().unwrap().to_string();
    let (out, tsv, fa, ev) = (p("parquet"), p("tsv"), p("fa"), p("evidence.bam"));
    let (out_s, tsv_s, fa_s, ev_s) = (s(&out), s(&tsv), s(&fa), s(&ev));
    let o = common::run_kintsugi(&[
        "fusions",
        // stride-1 fixture sidecar, which the identity gate (on by default) refuses: common::PINNED
        "--require-artifact-fingerprints",
        "false",
        "--bam",
        bam_path.to_str().unwrap(),
        "--reference",
        r.fasta.to_str().unwrap(),
        "--index",
        r.index.to_str().unwrap(),
        "--reference-kmers",
        r.filter.to_str().unwrap(),
        "--reference-positions",
        r.positions.to_str().unwrap(),
        "--sample-id",
        "S1",
        "--output",
        &out_s,
        "--tsv-output",
        &tsv_s,
        "--fusion-contigs-output",
        &fa_s,
        "--reads-output",
        &ev_s,
    ]);
    let log = format!(
        "{}\n{}",
        String::from_utf8_lossy(&o.stdout),
        String::from_utf8_lossy(&o.stderr)
    );
    assert!(o.status.success(), "{log}");
    let rows = tsv_rows(&tsv);
    let call: Vec<_> = rows
        .iter()
        .filter(|r| r.values().any(|v| v == "GENEA") && r.values().any(|v| v == "GENEB"))
        .collect();
    assert_eq!(call.len(), 1, "one GENEA/GENEB call: {rows:?}\n{log}");
    let heads = contig_headers(&fa);
    let junction: Vec<_> = heads
        .iter()
        .filter(|h| h.get("role").map(String::as_str) == Some("junction"))
        .collect();
    assert_eq!(junction.len(), 1, "one junction contig: {heads:?}\n{log}");
    let num = |k: &str| -> usize {
        junction[0]
            .get(k)
            .unwrap_or_else(|| panic!("{k} on the junction contig: {heads:?}"))
            .parse()
            .unwrap()
    };
    Outcome {
        filter: call[0]["filter"].clone(),
        n_recruited: num("n_recruited"),
        n_recruit_raw: num("n_recruit_raw"),
        xc: xc_records(&ev),
        interval_span: junction[0]
            .get("junction_interval")
            .and_then(|v| v.split_once('-'))
            .map(|(lo, hi)| hi.parse::<usize>().unwrap() - lo.parse::<usize>().unwrap()),
        log,
    }
}

/// The contigs FASTA's headers, one `key=value` map per contig.
fn contig_headers(path: &Path) -> Vec<HashMap<String, String>> {
    std::fs::read_to_string(path)
        .unwrap()
        .lines()
        .filter(|l| l.starts_with('>'))
        .map(|l| {
            l.split_whitespace()
                .filter_map(|t| t.split_once('='))
                .map(|(k, v)| (k.to_string(), v.to_string()))
                .collect()
        })
        .collect()
}

/// A TSV's data rows, each a header-keyed map.
fn tsv_rows(path: &Path) -> Vec<HashMap<String, String>> {
    let text = std::fs::read_to_string(path).unwrap();
    let mut lines = text.lines();
    let cols: Vec<&str> = lines.next().expect("a header").split('\t').collect();
    lines
        .map(|l| {
            cols.iter()
                .zip(l.split('\t'))
                .map(|(c, v)| (c.to_string(), v.to_string()))
                .collect()
        })
        .collect()
}

/// Names of the evidence-BAM records carrying `XC` (credited second-pass recruits).
fn xc_records(path: &Path) -> Vec<String> {
    use rust_htslib::bam::Read as _;
    let mut reader = bam::Reader::from_path(path).unwrap();
    let mut rec = bam::Record::new();
    let mut out = Vec::new();
    while let Some(r) = reader.read(&mut rec) {
        r.unwrap();
        if rec.aux(b"XC").is_ok() {
            out.push(String::from_utf8_lossy(rec.qname()).into_owned());
        }
    }
    out.sort();
    out
}

fn recruit_names() -> Vec<String> {
    (0..RECRUIT_UMIS.len()).map(|i| format!("rc{i}")).collect()
}

/// A templated insert of k - 1 bases or more between the walls splits the junction's novelty
/// into two runs, neither covering the wall interval. The four recruits still cover it, each
/// reading from GENEA through the insert into GENEB, so all four are credited and the call
/// passes, as it does with a short templated insert or an insert found nowhere in the genome.
/// Each recruit also carries the junction (the credit guard, CRIT-2): it crosses GENEA's wall,
/// whose uncertainty region is narrow however long the insert, with a window per base it reads
/// past it. Inserted bases of 12, 19, 20, 24 and 40 (templated), and 40 found nowhere in the
/// genome; `hi - lo` is the interval's width minus one, an end base of the insert that a gene's
/// flank shares by chance being that gene's.
#[test]
fn a_recruit_across_an_insert_is_credited_at_every_width() {
    let dir = TempDir::new().unwrap();
    let r = reference(dir.path());
    let inserts = [
        (Insert::Templated(12), 13usize),
        (Insert::Templated(19), 18),
        (Insert::Templated(20), 19),
        (Insert::Templated(24), 24),
        (Insert::Templated(40), 41),
        (Insert::Random(40), 41),
    ];
    let mut got = Vec::new();
    let mut logs = String::new();
    for (insert, _) in inserts {
        let tag = format!("{insert:?}").replace(['(', ')'], "");
        let bam_path = dir.path().join(format!("{tag}.bam"));
        write_sample(&bam_path, insert, &[]);
        let o = run(dir.path(), &r, &bam_path, &tag);
        got.push((
            insert,
            o.interval_span,
            o.n_recruited,
            o.n_recruit_raw,
            o.filter,
            o.xc,
        ));
        logs.push_str(&o.log);
    }
    let want: Vec<_> = inserts
        .iter()
        .map(|&(i, span)| (i, Some(span), 4, 4, "PASS".to_string(), recruit_names()))
        .collect();
    assert_eq!(
        format!("{got:?}"),
        format!("{want:?}"),
        "(insert, hi - lo, n_recruited, n_recruit_raw, filter, XC records)\n{logs}"
    );
}

/// The spanning rule is asked of each recruit: a fragment that carries the junction's novel
/// k-mers but not a base on each side of the wall interval is not credited. Here, beside the
/// four recruits, one fragment reads the insert into GENEB but no GENEA base (its footprint
/// does not reach the interval's low end), one reads GENEA into the insert but no GENEB base
/// (its footprint stops short of the high end), and one reads GENEA into the insert and then
/// adapter: its length projects it past the interval, but its MATCHED footprint, the one the
/// spanning rule reads, stops inside the insert. Each has its own UMI and a block of the
/// junction's novel k-mers well over the default eight, so each still counts toward the flood
/// cap (`n_recruit_raw`), a ceiling on table hits.
#[test]
fn a_recruit_whose_footprint_does_not_cover_the_wall_interval_is_not_credited() {
    let dir = TempDir::new().unwrap();
    let r = reference(dir.path());
    let (gene_a, gene_b, _) = genes();
    let insert = Insert::Templated(40);
    let ins = insert.bases();
    let extra = vec![
        (
            "bc0".to_string(),
            [&ins[..], &gene_b[0..100]].concat(),
            "TTG-CAA",
        ),
        (
            "ac0".to_string(),
            [&gene_a[160..300], &ins[..30]].concat(),
            "GAT-CTG",
        ),
        (
            "ad0".to_string(),
            [&gene_a[170..300], &ins[..30], b"AGATCGGAAGAGCACACGTC"].concat(),
            "CTA-AGG",
        ),
    ];
    let bam_path = dir.path().join("partial.bam");
    write_sample(&bam_path, insert, &extra);
    let o = run(dir.path(), &r, &bam_path, "partial");
    assert_eq!(
        (o.n_recruited, o.n_recruit_raw),
        (4, 7),
        "only the four covering recruits are credited; all seven count toward the flood cap\n{}",
        o.log
    );
    assert!(o.log.contains("n_not_spanning=3"), "{}", o.log);
    assert_eq!(o.filter, "PASS", "{}", o.log);
    assert_eq!(
        o.xc,
        recruit_names(),
        "no one-sided fragment is merged as a recruit"
    );
}

/// The base a germline SNV puts in place of `b`.
fn alt(b: u8) -> u8 {
    match b {
        b'A' => b'C',
        b'C' => b'G',
        b'G' => b'T',
        _ => b'A',
    }
}

/// One molecule's tag: distinct by construction for each (`salt`, `i`).
fn umi(i: usize, salt: usize) -> String {
    let b4 = |v: usize, n: usize| -> String {
        (0..n)
            .map(|t| b"ACGT"[(v >> (2 * t)) & 3] as char)
            .collect()
    };
    format!("T{}{}-G{}", b4(salt, 3), b4(i, 4), b4(i * 7 + salt, 7))
}

/// The flood cap counts fragments carrying the junction, and wild-type reads of a templated
/// insert's source locus do not (FIXSPAN-1, the templated-insert case). The sample carries a
/// homozygous SNV in the middle of the inserted segment's source locus, so the inserted copy
/// carries it too and the windows wholly inside the insert that hold it are novel; 60 wild-type
/// reads of the source locus, each its own molecule, carry it. At 40 and 100 bases such windows
/// are a block of 18 and 23 k-mers, and each source read counted toward the cap, which fired (64
/// molecules over 50) and discarded the four real recruits (lowfrag). A source read holds no base of either
/// gene, and every window that crosses a wall holds one, so it no longer counts. Except by chance:
/// at 40 bases the source locus's flank continues as GENEB begins for two bases, so its reads do
/// spell the two windows holding GENEB's wall and those bases; a fragment counts toward the cap
/// only on a qualifying block of crossing windows, which two are not. At 24 bases a window wholly
/// inside the insert is too short a block to recruit anything (a guard).
#[test]
fn source_locus_reads_of_a_templated_insert_do_not_trip_the_flood_cap() {
    let dir = TempDir::new().unwrap();
    let r = reference(dir.path());
    let (_, _, source) = genes();
    let mut got = Vec::new();
    let mut logs = String::new();
    for len in [24usize, 40, 100] {
        // The sample's source locus, the SNV at insert offset len / 2.
        let p = 50 + len / 2;
        let mut sx = source.clone();
        sx[p] = alt(sx[p]);
        let ins = sx[50..50 + len].to_vec();
        let extra: Vec<(String, Vec<u8>, String)> = (0..60usize)
            .map(|i| {
                let s = p - 40 + i % 6;
                (format!("wt{i:03}"), sx[s..s + 90].to_vec(), umi(i, 3))
            })
            .collect();
        let extra: Vec<(String, Vec<u8>, &str)> = extra
            .iter()
            .map(|(n, s, u)| (n.clone(), s.clone(), u.as_str()))
            .collect();
        let tag = format!("srcsnv{len}");
        let bam_path = dir.path().join(format!("{tag}.bam"));
        write_sample_with(&bam_path, &ins, &extra);
        let o = run(dir.path(), &r, &bam_path, &tag);
        got.push((len, o.n_recruited, o.n_recruit_raw, o.filter, o.xc));
        logs.push_str(&o.log);
    }
    let want: Vec<_> = [24usize, 40, 100]
        .iter()
        .map(|&len| (len, 4, 4, "PASS".to_string(), recruit_names()))
        .collect();
    assert_eq!(
        format!("{got:?}"),
        format!("{want:?}"),
        "(insert length, n_recruited, n_recruit_raw, filter, XC records)\n{logs}"
    );
}

/// What the cap is for, across an insert. 60 fragments carrying the junction's sequence, each its
/// own molecule:
/// - a 12-base templated insert, every fragment reading GENEA, the insert and 12 bases of GENEB:
///   each crosses GENEA's wall with a window per base it reads past it, so each counts. 64 molecules over the
///   ceiling of 50: the four recruits are discarded and the call stays lowfrag.
/// - a 40-base insert (k = 23), half reading GENEA into the insert and half the insert into
///   GENEB: none spans (each reads one wall only), but each crosses a wall, covering its narrow
///   uncertainty region with a base either side, which no wild-type read of either gene or of
///   the source locus can spell. 64 again: capped.
#[test]
fn a_flood_of_junction_carrying_reads_across_an_insert_is_still_capped() {
    let dir = TempDir::new().unwrap();
    let r = reference(dir.path());
    let (gene_a, gene_b, _) = genes();
    let mut got = Vec::new();
    let mut logs = String::new();
    for insert in [Insert::Templated(12), Insert::Templated(40)] {
        let ins = insert.bases();
        let extra: Vec<(String, Vec<u8>, String)> = (0..60usize)
            .map(|i| {
                let j = i % 6;
                let seq = match insert {
                    Insert::Templated(12) => {
                        [&gene_a[200 + j..300], &ins[..], &gene_b[0..12]].concat()
                    }
                    _ if i % 2 == 0 => [&gene_a[200 + j..300], &ins[..30]].concat(),
                    _ => [&ins[10..], &gene_b[0..70 + j]].concat(),
                };
                (format!("fl{i:03}"), seq, umi(i, 4))
            })
            .collect();
        let extra: Vec<(String, Vec<u8>, &str)> = extra
            .iter()
            .map(|(n, s, u)| (n.clone(), s.clone(), u.as_str()))
            .collect();
        let tag = format!("flood{insert:?}").replace(['(', ')'], "");
        let bam_path = dir.path().join(format!("{tag}.bam"));
        write_sample(&bam_path, insert, &extra);
        let o = run(dir.path(), &r, &bam_path, &tag);
        got.push((insert, o.n_recruited, o.n_recruit_raw, o.filter, o.xc));
        logs.push_str(&o.log);
    }
    let want = vec![
        (
            Insert::Templated(12),
            0,
            64,
            "lowfrag".to_string(),
            Vec::<String>::new(),
        ),
        (
            Insert::Templated(40),
            0,
            64,
            "lowfrag".to_string(),
            Vec::new(),
        ),
    ];
    assert_eq!(
        format!("{got:?}"),
        format!("{want:?}"),
        "(insert, n_recruited, n_recruit_raw, filter, XC records)\n{logs}"
    );
}
