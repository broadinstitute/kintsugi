//! X-1: a second-pass recruit that is a molecule pass 1 already counted on the same contig adds
//! nothing to the support floor. Ported from the external audit's regression test (its fixture,
//! illustrative sequence throughout).
//!
//! C6-004: and a recruit the verdict does not credit (a recount of a pass-1 molecule, or one below
//! the reproducibility floor) does nothing else either: it extends no contig, so it cannot change
//! which contig is judged or what that contig's arms measure, and it is neither drawn as a recruit
//! nor merged into the evidence BAM. Its count stays disclosed.
#[allow(dead_code)]
mod common;
use common::assert_kintsugi_success;
use rust_htslib::bam;
use std::path::{Path, PathBuf};
use tempfile::TempDir;

fn fusion_gen_seq(seed: u64, n: usize) -> String {
    let mut x = seed | 1;
    let mut s = String::with_capacity(n);
    for _ in 0..n {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        s.push(b"ACGT"[(x & 3) as usize] as char);
    }
    s
}

/// One junction, GENEA's last 60 bases fused to GENEB's first 60, carried by:
/// - TWO independent full-spanning molecules (UMIs `AAA-CCC` and `GGG-TTT`), two records each
///   (two distinct starts, so two footprints) — one short of a floor of three;
/// - TWO more records of those SAME two molecules (same UMIs), under other names, that reach only
///   10 bases into GENEB: zero GENEB k-mers, so pass 1 cannot admit them, but 11 consecutive
///   junction C k-mers sit inside them, so the second pass recruits them. Mapped at distinct
///   genomic positions (the aligner placed each copy somewhere different, as it does a chimeric
///   molecule), and beginning before the contig's GENEA arm, so they also extend the contig.
///
/// Only two molecules exist in the whole BAM.
fn fixture(dir: &Path) -> (PathBuf, PathBuf, PathBuf, PathBuf, PathBuf) {
    let (gene_a, gene_b) = genes();
    let junction = format!("{}{}", &gene_a[240..300], &gene_b[0..60]);
    let bam_path = dir.join("sample.bam");
    let mut reads: Vec<(String, String, Option<i64>, &str)> = Vec::new();
    for i in 0..4 {
        let start = (i / 2) * 4;
        reads.push((
            format!("span{i}"),
            junction[start..].to_string(),
            None,
            if i < 2 { "AAA-CCC" } else { "GGG-TTT" },
        ));
    }
    for i in 0..2 {
        let short = format!("{}{}", &gene_a[200 + i * 7..300], &gene_b[0..10]);
        reads.push((
            format!("acr{i}"),
            short,
            Some(300 + (i as i64) * 7),
            if i == 0 { "AAA-CCC" } else { "GGG-TTT" },
        ));
    }
    write_bam(&bam_path, &reads);
    let (fa, index, filter, positions) = reference(dir);
    (bam_path, fa, index, filter, positions)
}

/// GENEA and GENEB of the fixture genome (chr1:101-400 and chr1:1401-1700).
fn genes() -> (String, String) {
    (fusion_gen_seq(101, 300), fusion_gen_seq(103, 300))
}

/// The fixture genome, its gene annotation, fusion index, reference k-mer filter and reference
/// positions: (fasta, index, filter, positions).
fn reference(dir: &Path) -> (PathBuf, PathBuf, PathBuf, PathBuf) {
    let lead = fusion_gen_seq(107, 100);
    let (gene_a, gene_b) = genes();
    let mid = fusion_gen_seq(109, 1000);
    let tail = fusion_gen_seq(111, 100);
    let genome = format!("{lead}{gene_a}{mid}{gene_b}{tail}");
    let fa = dir.join("ref.fa");
    std::fs::write(&fa, format!(">chr1\n{genome}\n")).unwrap();
    std::fs::write(
        dir.join("ref.fa.fai"),
        format!(
            "chr1\t{}\t6\t{}\t{}\n",
            genome.len(),
            genome.len(),
            genome.len() + 1
        ),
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
        fa.to_str().unwrap(),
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
        fa.to_str().unwrap(),
        "--output",
        filter.to_str().unwrap(),
        "--bits-per-kmer",
        "16",
    ]);

    let positions = dir.join("positions.duckdb");
    assert_kintsugi_success(&[
        "build-reference-positions",
        "--fasta",
        fa.to_str().unwrap(),
        "--output",
        positions.to_str().unwrap(),
        "--sample-mod",
        "4",
    ]);
    (fa, index, filter, positions)
}

/// One record per read, unpaired, in the order given: (name, sequence, mapped position or
/// unmapped, RX). A mapped record is all-match at that position, MAPQ 0.
fn write_bam(path: &Path, reads: &[(String, String, Option<i64>, &str)]) {
    let genome_len = 100 + 300 + 1000 + 300 + 100;
    let mut header = bam::Header::new();
    let mut sq = bam::header::HeaderRecord::new(b"SQ");
    sq.push_tag(b"SN", "chr1");
    sq.push_tag(b"LN", genome_len as i64);
    header.push_record(&sq);
    let mut writer = bam::Writer::from_path(path, &header, bam::Format::Bam).unwrap();
    for (name, seq, pos, umi) in reads {
        let mut rec = bam::record::Record::new();
        match pos {
            Some(p) => {
                let cigar =
                    bam::record::CigarString(vec![bam::record::Cigar::Match(seq.len() as u32)]);
                rec.set(
                    name.as_bytes(),
                    Some(&cigar),
                    seq.as_bytes(),
                    &vec![30u8; seq.len()],
                );
                rec.set_tid(0);
                rec.set_pos(*p);
                rec.set_flags(0);
            }
            None => {
                rec.set(
                    name.as_bytes(),
                    None,
                    seq.as_bytes(),
                    &vec![30u8; seq.len()],
                );
                rec.set_tid(-1);
                rec.set_pos(-1);
                rec.set_flags(4);
            }
        }
        rec.set_mtid(-1);
        rec.set_mpos(-1);
        rec.push_aux(b"RX", bam::record::Aux::String(umi)).unwrap();
        writer.write(&rec).unwrap();
    }
}

fn run(
    dir: &Path,
    fx: &(PathBuf, PathBuf, PathBuf, PathBuf, PathBuf),
    tag: &str,
    extra: &[&str],
) -> std::process::Output {
    run_on(dir, &fx.0, (&fx.1, &fx.2, &fx.3, &fx.4), tag, extra)
}

/// `fusions` on `bam` at the defaults, writing every output under `<tag>.*`: calls
/// parquet and TSV, contigs FASTA, QC JSON, junction TSV, VCF and evidence BAM.
fn run_on(
    dir: &Path,
    bam: &Path,
    (fa, index, filter, positions): (&Path, &Path, &Path, &Path),
    tag: &str,
    extra: &[&str],
) -> std::process::Output {
    let out = |ext: &str| {
        dir.join(format!("{tag}.{ext}"))
            .to_str()
            .unwrap()
            .to_string()
    };
    let (output, tsv, contigs, qc, junctions, vcf, evidence) = (
        out("parquet"),
        out("tsv"),
        out("fa"),
        out("qc.json"),
        out("junctions.tsv"),
        out("vcf"),
        out("evidence.bam"),
    );
    let mut args = vec![
        "fusions",
        "--bam",
        bam.to_str().unwrap(),
        "--reference",
        fa.to_str().unwrap(),
        "--index",
        index.to_str().unwrap(),
        "--reference-kmers",
        filter.to_str().unwrap(),
        "--reference-positions",
        positions.to_str().unwrap(),
        "--sample-id",
        "AUDIT",
        "--output",
        &output,
        "--tsv-output",
        &tsv,
        "--fusion-contigs-output",
        &contigs,
        "--fusion-qc-output",
        &qc,
        "--fusion-junction-calls",
        &junctions,
        "--vcf-output",
        &vcf,
        "--reads-output",
        &evidence,
        "--require-artifact-fingerprints",
    ];
    args.extend_from_slice(extra);
    let o = common::run_kintsugi(&args);
    if o.status.success() {
        common::assert_credited_recruits_within_cap(&std::fs::read_to_string(&contigs).unwrap());
    }
    o
}

fn log(o: &std::process::Output) -> String {
    format!(
        "{}\n{}",
        String::from_utf8_lossy(&o.stdout),
        String::from_utf8_lossy(&o.stderr)
    )
}

/// Two molecules, each also arriving as a recruit under another name: the recruits carry the
/// pass-1 molecules' own UMIs on footprints overlapping theirs on the contig, so they are those
/// molecules and add nothing. A three-molecule floor must not pass on two molecules. And qc.json
/// says where the tags came from.
#[test]
fn recruits_do_not_recount_pass1_molecules() {
    let dir = TempDir::new().unwrap();
    let fx = fixture(dir.path());
    let off = run(dir.path(), &fx, "off", &["--second-pass", "false"]);
    assert!(off.status.success(), "{}", log(&off));
    let off_tsv = std::fs::read_to_string(dir.path().join("off.tsv")).unwrap();
    assert!(off_tsv.contains("lowfrag"), "{off_tsv}");
    let on = run(dir.path(), &fx, "on", &[]);
    assert!(on.status.success(), "{}", log(&on));
    let tsv = std::fs::read_to_string(dir.path().join("on.tsv")).unwrap();
    let contigs = std::fs::read_to_string(dir.path().join("on.fa")).unwrap();
    assert!(
        !tsv.contains("\tPASS\t"),
        "only two UMI identities in the entire BAM; the default three-molecule floor must not \
         pass\nOFF:\n{off_tsv}ON:\n{tsv}CONTIGS:\n{contigs}"
    );
    // The recruits were found (both), and both were recognised as pass-1 molecules: nothing is
    // left to cap or credit.
    assert!(
        contigs.contains("n_recruited=0 n_recruit_raw=0"),
        "{contigs}\n{}",
        log(&on)
    );
    let qc: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(dir.path().join("on.qc.json")).unwrap())
            .unwrap();
    assert_eq!(qc["umi_source"]["source"], "RX", "{qc}");
    assert_eq!(qc["umi_source"]["n_records_rx"], 6, "{qc}");
    assert_eq!(qc["umi_source"]["n_records_read_name"], 0, "{qc}");
    assert!(qc["umi_source"]["read_name_barcode"].is_null(), "{qc}");
    // C6-048: RX varies here, so there is no constant to disclose and the key is not written.
    assert!(qc["umi_source"].get("rx_constant").is_none(), "{qc}");
}

/// C6-048: one RX value on every record. Twenty molecules at twenty distinct starts, every
/// record tagged with one placeholder value. The run says so (a warning, and
/// `umi_source.rx_constant` in qc.json), and nothing else changes: the tag is not ignored, so it
/// still counts molecules — one tag, at most one molecule, below the floor — and the source
/// stays `RX`. Given distinct tags, the same reads are twenty molecules and pass, so the
/// constant tag is what holds the call down.
#[test]
fn a_constant_rx_is_disclosed_and_still_counts_molecules() {
    let dir = TempDir::new().unwrap();
    let (gene_a, gene_b) = genes();
    let junction = format!("{}{}", &gene_a[180..300], &gene_b[0..100]);
    let reads = |umi: &dyn Fn(usize) -> String| -> Vec<(String, String, Option<i64>, String)> {
        (0..20)
            .map(|i| {
                let start = i * 3;
                (
                    format!("m{i}"),
                    junction[start..start + 150].to_string(),
                    None,
                    umi(i),
                )
            })
            .collect()
    };
    let (fa, index, filter, positions) = reference(dir.path());
    let refs = (
        fa.as_path(),
        index.as_path(),
        filter.as_path(),
        positions.as_path(),
    );
    let mut out = Vec::new();
    // A distinct four-base value per molecule.
    let bases = |i: usize| -> String {
        (0..4)
            .map(|b| b"ACGT"[(i >> (2 * b)) & 3] as char)
            .collect()
    };
    let constant = |_: usize| "NNNN-NNNN".to_string();
    let distinct = |i: usize| format!("{}-TTGA", bases(i));
    for (tag, umi) in [
        ("constant", &constant as &dyn Fn(usize) -> String),
        ("distinct", &distinct),
    ] {
        let rs = reads(umi);
        let bam = dir.path().join(format!("{tag}.bam"));
        let borrowed: Vec<(String, String, Option<i64>, &str)> = rs
            .iter()
            .map(|(n, q, p, u)| (n.clone(), q.clone(), *p, u.as_str()))
            .collect();
        write_bam(&bam, &borrowed);
        let o = run_on(dir.path(), &bam, refs, tag, &[]);
        assert!(o.status.success(), "{}", log(&o));
        let qc: serde_json::Value = serde_json::from_str(
            &std::fs::read_to_string(dir.path().join(format!("{tag}.qc.json"))).unwrap(),
        )
        .unwrap();
        let tsv = std::fs::read_to_string(dir.path().join(format!("{tag}.tsv"))).unwrap();
        out.push((o, qc, tsv));
    }
    let (o, qc, tsv) = &out[0];
    assert!(
        log(o).contains("every RX tag in this sample is the same value"),
        "{}",
        log(o)
    );
    assert_eq!(qc["umi_source"]["source"], "RX", "{qc}");
    assert_eq!(qc["umi_source"]["n_records_rx"], 20, "{qc}");
    assert_eq!(qc["umi_source"]["rx_constant"], "NNNN-NNNN", "{qc}");
    assert!(qc["umi_source"]["read_name_barcode"].is_null(), "{qc}");
    assert!(
        !tsv.contains("\tPASS\t"),
        "one tag is at most one molecule: the constant RX must still count\n{tsv}"
    );
    let (o, qc, tsv) = &out[1];
    assert!(
        !log(o).contains("every RX tag in this sample is the same value"),
        "{}",
        log(o)
    );
    assert!(qc["umi_source"].get("rx_constant").is_none(), "{qc}");
    assert!(tsv.contains("\tPASS\t"), "distinct tags pass\n{tsv}");
}

/// The contigs FASTA's headers, one `key=value` map per contig.
fn contig_headers(path: &Path) -> Vec<std::collections::HashMap<String, String>> {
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
fn tsv_rows(path: &Path) -> Vec<std::collections::HashMap<String, String>> {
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

/// The VCF's records (header lines dropped: they name this run's own paths).
fn vcf_records(path: &Path) -> Vec<String> {
    std::fs::read_to_string(path)
        .unwrap()
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(str::to_string)
        .collect()
}

/// `name:XC` of every evidence-BAM record carrying a second-pass composition tag.
fn xc_records(path: &Path) -> Vec<String> {
    use rust_htslib::bam::Read as _;
    let mut reader = bam::Reader::from_path(path).unwrap();
    let mut rec = bam::Record::new();
    let mut out = Vec::new();
    while let Some(r) = reader.read(&mut rec) {
        r.unwrap();
        if let Ok(bam::record::Aux::String(s)) = rec.aux(b"XC") {
            out.push(format!("{}:{s}", String::from_utf8_lossy(rec.qname())));
        }
    }
    out
}

/// C6-004, recount facet: the two recruits ARE the two pass-1 molecules (X-1), so the verdict does
/// not credit them, and nothing else may take them as new evidence either. They begin 40 and 33
/// bases before the contig's GENEA arm, so before the fix they extended the judged contig by 40
/// bases on molecules it had already counted, and were merged into the evidence BAM as
/// `XC`-tagged recruits. The contig is its assembled core, and the evidence BAM holds no recruit;
/// the log says both were found and recognised (so "nothing recruited" cannot pass this).
#[test]
fn recounted_recruits_neither_extend_the_contig_nor_enter_the_evidence_bam() {
    let dir = TempDir::new().unwrap();
    let fx = fixture(dir.path());
    let on = run(dir.path(), &fx, "on", &[]);
    assert!(on.status.success(), "{}", log(&on));
    assert!(
        log(&on).contains("n_recounts=2"),
        "both recruits must be found and recognised as pass-1 molecules\n{}",
        log(&on)
    );
    let heads = contig_headers(&dir.path().join("on.fa"));
    let junction: Vec<_> = heads.iter().filter(|h| h["role"] == "junction").collect();
    assert_eq!(junction.len(), 1, "{heads:?}");
    assert_eq!(
        junction[0]["len"], junction[0]["len_core"],
        "a recount must not extend the judged contig: {heads:?}"
    );
    let xc = xc_records(&dir.path().join("on.evidence.bam"));
    assert!(
        xc.is_empty(),
        "a recount is a pass-1 molecule, not a recruit, in the evidence BAM: {xc:?}"
    );
}

/// The H3-1 fixture: GENEA's last 120 bases fused to GENEB's first 60, carried by two alleles of
/// the GENEA arm, so default repooling assembles two junction contigs with the same walls, which
/// merge into ONE junction:
/// - X, the reference allele: FIVE molecules, GENEA parts 120/116/112/108/104 (five starts), the
///   longer contig (GENEA from offset 184, 176 bases);
/// - Y, an allele carrying 8 SNPs 39-60 bases before the junction (8 mismatches against X, the
///   default repool seed): TWO molecules, GENEA parts 80/78, the shorter contig (138 bases, 38
///   shorter than X).
///
/// X is the longer, so X represents the junction and its five molecules carry the verdict: PASS.
/// With `recruit`, ONE more allele-2 molecule (its own UMI) reaches only 10 bases into GENEB:
/// zero GENEB k-mers, so pass 1 cannot admit it, and 10 junction C k-mers, so the second pass
/// recruits it, alone, under the default 2-recruit floor: uncredited. Its read exact-overlaps Y's
/// first 88 bases and overhangs Y's 5' end by 50 > 38 (it mismatches X, so it cannot extend X).
/// Returns the BAM.
fn two_allele_bam(dir: &Path, recruit: bool) -> PathBuf {
    let (gene_a, gene_b) = genes();
    let mut a2 = gene_a.clone().into_bytes();
    for p in [240, 243, 246, 249, 252, 255, 258, 261] {
        a2[p] = match a2[p] {
            b'A' => b'C',
            b'C' => b'G',
            b'G' => b'T',
            _ => b'A',
        };
    }
    let a2 = String::from_utf8(a2).unwrap();
    let mut reads: Vec<(String, String, Option<i64>, &str)> = Vec::new();
    let umis = [
        "AAC-GGT", "CAG-TTA", "GTA-CCA", "TCA-GAC", "ACG-TGT", "CGT-ACA", "GAT-CTG",
    ];
    for (i, al) in [120usize, 116, 112, 108, 104].into_iter().enumerate() {
        let seq = format!("{}{}", &gene_a[300 - al..], &gene_b[..60]);
        reads.push((format!("x{i}"), seq, None, umis[i]));
    }
    for (i, al) in [80usize, 78].into_iter().enumerate() {
        let seq = format!("{}{}", &a2[300 - al..], &gene_b[..60]);
        reads.push((format!("y{i}"), seq, None, umis[5 + i]));
    }
    if recruit {
        let seq = format!("{}{}", &a2[172..], &gene_b[..10]);
        reads.push(("rec0".to_string(), seq, Some(100 + 172), "TTG-CAA"));
    }
    let path = dir.join(if recruit { "with.bam" } else { "without.bam" });
    write_bam(&path, &reads);
    path
}

/// C6-004 / H3-1: one uncredited, unreplicated, one-sided read must not decide which contig is
/// judged. Before the fix the sub-floor recruit extended Y past X, Y became the junction's
/// representative, and the call was judged on Y's two molecules: `lowfrag` instead of PASS,
/// `partner_order` `index` instead of `5to3`, anatomy NA, and no VCF record. The junction's
/// representative, verdicts, order and VCF records are the same with and without that read, and
/// the same as with the second pass off; the read is still disclosed (`n_recruit_raw=1`).
#[test]
fn a_sub_floor_recruit_does_not_choose_the_junction_representative() {
    let dir = TempDir::new().unwrap();
    let (fa, index, filter, positions) = reference(dir.path());
    let refs = (
        fa.as_path(),
        index.as_path(),
        filter.as_path(),
        positions.as_path(),
    );
    let without = two_allele_bam(dir.path(), false);
    let with = two_allele_bam(dir.path(), true);
    for (bam, tag, extra) in [
        (&without, "without", &[][..]),
        (&with, "with", &[][..]),
        (&with, "off", &["--second-pass", "false"][..]),
    ] {
        let o = run_on(dir.path(), bam, refs, tag, extra);
        assert!(o.status.success(), "{tag}: {}", log(&o));
    }
    let p = |tag: &str, ext: &str| dir.path().join(format!("{tag}.{ext}"));

    // The fixture is what it says: two same-wall junction contigs merged into one junction, X
    // (contig 0, five molecules) representing it, PASS; and the read WAS recruited, uncredited.
    let base = tsv_rows(&p("without", "junctions.tsv"));
    assert_eq!(base.len(), 1, "{base:?}");
    assert_eq!(base[0]["n_contigs_merged"], "2", "{base:?}");
    assert_eq!(base[0]["contig_idx"], "0", "{base:?}");
    assert_eq!(base[0]["junction_filter"], "PASS", "{base:?}");
    let heads = contig_headers(&p("with", "fa"));
    assert!(
        heads
            .iter()
            .filter(|h| h["role"] == "junction")
            .all(|h| h["n_recruited"] == "0" && h["n_recruit_raw"] == "1"),
        "the read must be recruited by the junction contigs and not credited: {heads:?}"
    );

    let junction_cols = [
        "contig_idx",
        "contig_len",
        "junction_offset",
        "n_spanning",
        "n_contigs_merged",
        "pair_filter",
        "junction_filter",
        "junction_pass",
        "anatomy",
        "anatomy_chain",
        "anatomy_detail",
        "junction_interval",
    ];
    let call_cols = ["filter", "partner_order", "gene_a", "gene_b", "contig_len"];
    let calls_base = tsv_rows(&p("without", "tsv"));
    let vcf_base = vcf_records(&p("without", "vcf"));
    assert_eq!(
        vcf_base.len(),
        2,
        "a PASS junction writes its two BND records"
    );
    for tag in ["with", "off"] {
        let rows = tsv_rows(&p(tag, "junctions.tsv"));
        assert_eq!(rows.len(), base.len(), "{tag}: {rows:?}");
        for c in junction_cols {
            assert_eq!(
                rows[0][c], base[0][c],
                "{tag}: junction column {c} moved on one uncredited read\n{rows:?}\n{base:?}"
            );
        }
        let calls = tsv_rows(&p(tag, "tsv"));
        assert_eq!(calls.len(), calls_base.len(), "{tag}: {calls:?}");
        for c in call_cols {
            assert_eq!(
                calls[0][c], calls_base[0][c],
                "{tag}: call column {c} moved on one uncredited read"
            );
        }
        assert_eq!(
            vcf_records(&p(tag, "vcf")),
            vcf_base,
            "{tag}: the VCF records moved on one uncredited read"
        );
    }
    // Nothing the read did not earn: no extension, no recruit in the evidence BAM.
    assert!(
        heads.iter().all(|h| h["len"] == h["len_core"]),
        "an uncredited recruit must not extend a contig: {heads:?}"
    );
    let xc = xc_records(&p("with", "evidence.bam"));
    assert!(xc.is_empty(), "{xc:?}");
}

/// The one reader C6-004 leaves as it was: the junction-VAF confirmation tier. A recruit's read
/// carries the junction's own genome-novel k-mers whether or not the verdict credits it, so a
/// sub-floor recruit soft-clipped at the junction still confirms as `alt` (it has no `SA` and the
/// run has no `--reference`, so recruit membership is its only confirmation). The H3-1 junction,
/// aligned: X's five molecules split at GENEA, five more at GENEB (the VAF needs five breakpoint
/// reads on each side), Y's two at GENEA; the recruit reaches 18 bases into GENEB (a clip VAF
/// reads, still no GENEB k-mer).
#[test]
fn the_vaf_recruit_tier_still_confirms_an_uncredited_recruit() {
    use bam::record::Cigar::{Match, SoftClip};
    let dir = TempDir::new().unwrap();
    // No --reference: the clip's anchored realignment must not confirm it first.
    let (_fa, index, filter, positions) = reference(dir.path());
    let (gene_a, gene_b) = genes();
    let mut a2 = gene_a.clone().into_bytes();
    for p in [240, 243, 246, 249, 252, 255, 258, 261] {
        a2[p] = match a2[p] {
            b'A' => b'C',
            b'C' => b'G',
            b'G' => b'T',
            _ => b'A',
        };
    }
    let a2 = String::from_utf8(a2).unwrap();
    // (name, sequence, 0-based position, CIGAR, RX, SA).
    let mut reads: Vec<(String, String, i64, Vec<bam::record::Cigar>, String, String)> = Vec::new();
    for (i, al) in [120u32, 116, 112, 108, 104, 100, 96, 92, 88, 84]
        .into_iter()
        .enumerate()
    {
        let seq = format!("{}{}", &gene_a[300 - al as usize..], &gene_b[..60]);
        let a_pos = 100 + 300 - al as i64;
        let sa = format!("chr1,{},+,{al}M60S,60,0;", a_pos + 1);
        let (pos, cigar) = if i < 5 {
            (a_pos, vec![Match(al), SoftClip(60)])
        } else {
            (1400, vec![SoftClip(al), Match(60)])
        };
        reads.push((format!("x{i}"), seq, pos, cigar, format!("XU{i}-GGA"), sa));
    }
    for (i, al) in [80u32, 78].into_iter().enumerate() {
        let seq = format!("{}{}", &a2[300 - al as usize..], &gene_b[..60]);
        let pos = 100 + 300 - al as i64;
        reads.push((
            format!("y{i}"),
            seq,
            pos,
            vec![Match(al), SoftClip(60)],
            format!("YU{i}-CCA"),
            "chr1,1401,+,80S60M,60,0;".to_string(),
        ));
    }
    let rec0 = format!("{}{}", &a2[172..], &gene_b[..18]);
    reads.push((
        "rec0".to_string(),
        rec0,
        100 + 172,
        vec![Match(128), SoftClip(18)],
        "TTG-CAA".to_string(),
        String::new(),
    ));
    reads.sort_by(|a, b| (a.2, &a.0).cmp(&(b.2, &b.0)));
    let bam_path = dir.path().join("split.bam");
    {
        let mut header = bam::Header::new();
        let mut hd = bam::header::HeaderRecord::new(b"HD");
        hd.push_tag(b"VN", "1.6");
        hd.push_tag(b"SO", "coordinate");
        header.push_record(&hd);
        let mut sq = bam::header::HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "chr1");
        sq.push_tag(b"LN", 1800i64);
        header.push_record(&sq);
        let mut writer = bam::Writer::from_path(&bam_path, &header, bam::Format::Bam).unwrap();
        for (name, seq, pos, cigar, umi, sa) in &reads {
            let mut rec = bam::record::Record::new();
            let cigar = bam::record::CigarString(cigar.clone());
            rec.set(
                name.as_bytes(),
                Some(&cigar),
                seq.as_bytes(),
                &vec![30u8; seq.len()],
            );
            rec.set_tid(0);
            rec.set_pos(*pos);
            rec.set_flags(0);
            rec.set_mapq(60);
            rec.set_mtid(-1);
            rec.set_mpos(-1);
            rec.push_aux(b"RX", bam::record::Aux::String(umi)).unwrap();
            if !sa.is_empty() {
                rec.push_aux(b"SA", bam::record::Aux::String(sa)).unwrap();
            }
            writer.write(&rec).unwrap();
        }
    }
    bam::index::build(&bam_path, None, bam::index::Type::Bai, 1).unwrap();
    let out = |ext: &str| dir.path().join(format!("v.{ext}"));
    let o = common::run_kintsugi(&[
        "fusions",
        "--bam",
        bam_path.to_str().unwrap(),
        "--index",
        index.to_str().unwrap(),
        "--reference-kmers",
        filter.to_str().unwrap(),
        "--reference-positions",
        positions.to_str().unwrap(),
        "--breakends",
        "false",
        "--breakend-names",
        "false",
        "--sample-id",
        "AUDIT",
        "--output",
        out("parquet").to_str().unwrap(),
        "--fusion-contigs-output",
        out("fa").to_str().unwrap(),
        "--fusion-vaf-output",
        out("vaf.tsv").to_str().unwrap(),
    ]);
    assert!(o.status.success(), "{}", log(&o));
    let heads = contig_headers(&out("fa"));
    assert!(
        heads
            .iter()
            .filter(|h| h["role"] == "junction")
            .all(|h| h["n_recruited"] == "0" && h["n_recruit_raw"] == "1"),
        "the read must be recruited and not credited: {heads:?}"
    );
    let vaf = tsv_rows(&out("vaf.tsv"));
    assert_eq!(vaf.len(), 1, "{vaf:?}");
    assert_eq!(
        vaf[0]["alt_recruit_a"], "1",
        "the uncredited recruit still confirms as alt: {vaf:?}"
    );
    assert_eq!(vaf[0]["alt_a"], "8", "{vaf:?}");
}

/// EVB-4: one junction fixture whose pass-1 molecules carry GENEA's last `a_arm` bases fused to
/// GENEB's first 100-106 (three molecules, three ends, one UMI each), plus two recruits (their own
/// UMIs) carrying GENEA from `recruit_start` (and 7 bases later) to its end and only 10 bases of
/// GENEB: zero GENEB k-mers, so pass 1 cannot admit them, and 10 junction C k-mers, so the second
/// pass recruits them. Both are credited (two molecules, the default floor) and, exact-overlapping
/// the contig's GENEA end, extend it. Returns the BAM.
fn extension_bam(dir: &Path, tag: &str, a_arm: usize, recruit_start: usize) -> PathBuf {
    let (gene_a, gene_b) = genes();
    let mut reads: Vec<(String, String, Option<i64>, String)> = Vec::new();
    for i in 0..3 {
        reads.push((
            format!("m{i}"),
            format!("{}{}", &gene_a[300 - a_arm..300], &gene_b[0..100 + 3 * i]),
            None,
            format!("{}-CCC", ["AAA", "GGG", "TTT"][i]),
        ));
    }
    for i in 0..2 {
        reads.push((
            format!("rec{i}"),
            format!("{}{}", &gene_a[recruit_start + 7 * i..300], &gene_b[0..10]),
            None,
            format!("{}-GGA", ["CAC", "TGT"][i]),
        ));
    }
    let bam = dir.join(format!("{tag}.bam"));
    let borrowed: Vec<(String, String, Option<i64>, &str)> = reads
        .iter()
        .map(|(n, q, p, u)| (n.clone(), q.clone(), *p, u.as_str()))
        .collect();
    write_bam(&bam, &borrowed);
    bam
}

/// EVB-4: the junction's walls and interval are read ONCE, on the contig as assembled (its core:
/// k-mers two molecules agree on), and every consumer reads that one reading; the recruits'
/// extension still adds their bases to the contig.
///
/// - `moved`: the pass-1 molecules carry only 24 bases of GENEA (two GENEA k-mers, under the three
///   a run needs), so the assembled contig places no GENEA wall and no junction interval. The
///   recruits extend its GENEA end by 76 bases, after which a GENEA wall would be read. Before the
///   fix the verdict, the breakpoints and the interval read that post-extension wall (a wall from
///   two single-read tails) while recruit credit had used the assembled contig's (none). Now
///   everything reads the assembled contig's: `breakpoint_a` and `junction_interval` NA, and the
///   contig is disclosed (`interval_moved_by_extension=1` on the junction row and in the FASTA,
///   `n_interval_moved_by_extension` in qc.json).
/// - `clean`: both arms long; the recruits extend GENEA by 50 bases and the walls do not move.
///   Walls 400 | 1401, the interval shifted by the 50 bases prepended, disclosure 0 and no qc.json
///   key.
#[test]
fn the_verdict_reads_the_walls_of_the_contig_as_assembled() {
    let dir = TempDir::new().unwrap();
    let (fa, index, filter, positions) = reference(dir.path());
    let refs = (
        fa.as_path(),
        index.as_path(),
        filter.as_path(),
        positions.as_path(),
    );
    for (tag, a_arm, recruit_start, ext, moved) in
        [("moved", 24, 200, 76, true), ("clean", 100, 150, 50, false)]
    {
        let bam = extension_bam(dir.path(), tag, a_arm, recruit_start);
        let o = run_on(dir.path(), &bam, refs, tag, &[]);
        assert!(o.status.success(), "{}", log(&o));
        let heads = contig_headers(&dir.path().join(format!("{tag}.fa")));
        let junction: Vec<_> = heads.iter().filter(|h| h["role"] == "junction").collect();
        assert_eq!(junction.len(), 1, "{tag}: {heads:?}");
        let h = junction[0];
        assert_eq!(
            h["n_recruited"], "2",
            "{tag}: both recruits credited: {h:?}"
        );
        let (len, core): (usize, usize) =
            (h["len"].parse().unwrap(), h["len_core"].parse().unwrap());
        assert_eq!(
            len - core,
            ext,
            "{tag}: the recruits still extend the contig: {h:?}"
        );
        let rows = tsv_rows(&dir.path().join(format!("{tag}.junctions.tsv")));
        assert_eq!(rows.len(), 1, "{tag}: {rows:?}");
        let row = &rows[0];
        let qc: serde_json::Value = serde_json::from_str(
            &std::fs::read_to_string(dir.path().join(format!("{tag}.qc.json"))).unwrap(),
        )
        .unwrap();
        assert_eq!(row["breakpoint_b"], "1401", "{tag}: {row:?}");
        if moved {
            assert_eq!(
                (
                    row["breakpoint_a"].as_str(),
                    row["junction_interval"].as_str()
                ),
                ("NA", "NA"),
                "{tag}: the assembled contig places no GENEA wall; the verdict and the \
                 breakpoints must not take one from the recruits' tails: {row:?}"
            );
            assert_eq!(h["junction_interval"], "NA", "{tag}: {h:?}");
            // Fix review F2-2: the verdict. At the defaults its one start fails `samestart`
            // first. With that gate relaxed it clears every other gate and is `wall_na` (no GENEA
            // wall on the assembled contig), which v0.1.26 passed on the post-extension wall; it
            // is not a rescue case, so `rescue_would_pass` stays 0. The class is found by
            // `junction_filter=wall_na` with `interval_moved_by_extension=1` (OUTPUTS.md).
            assert_eq!(row["junction_filter"], "samestart", "{tag}: {row:?}");
            let relaxed = format!("{tag}_starts1");
            let o1 = run_on(
                dir.path(),
                &bam,
                refs,
                &relaxed,
                &["--min-distinct-starts", "1"],
            );
            assert!(o1.status.success(), "{}", log(&o1));
            let r1 = tsv_rows(&dir.path().join(format!("{relaxed}.junctions.tsv")));
            assert_eq!(r1.len(), 1, "{relaxed}: {r1:?}");
            assert_eq!(
                (
                    r1[0]["junction_filter"].as_str(),
                    r1[0]["rescue_would_pass"].as_str(),
                    r1[0]["interval_moved_by_extension"].as_str()
                ),
                ("wall_na", "0", "1"),
                "{relaxed}: {:?}",
                r1[0]
            );
            assert_eq!(
                row.get("interval_moved_by_extension").map(String::as_str),
                Some("1"),
                "{tag}: {row:?}"
            );
            assert_eq!(
                h.get("interval_moved_by_extension").map(String::as_str),
                Some("1"),
                "{tag}: {h:?}"
            );
            assert_eq!(qc["n_interval_moved_by_extension"], 1, "{tag}: {qc}");
            assert!(
                log(&o).contains("n_interval_moved_by_extension=1"),
                "{tag}: {}",
                log(&o)
            );
        } else {
            assert_eq!(row["breakpoint_a"], "400", "{tag}: {row:?}");
            assert_eq!(
                row["junction_interval"],
                format!("{}-{}", 99 + ext, 100 + ext),
                "{tag}: the assembled contig's interval, in the extended contig's offsets: {row:?}"
            );
            assert_eq!(
                row.get("interval_moved_by_extension").map(String::as_str),
                Some("0"),
                "{tag}: {row:?}"
            );
            assert_eq!(
                h.get("interval_moved_by_extension").map(String::as_str),
                Some("0"),
                "{tag}: {h:?}"
            );
            // Written whenever the second pass ran, 0 included.
            assert_eq!(qc["n_interval_moved_by_extension"], 0, "{tag}: {qc}");
            assert!(
                log(&o).contains("n_interval_moved_by_extension=0"),
                "{tag}: {}",
                log(&o)
            );
        }
    }
}

/// Audit 8 G4-1 (Mark: A): a reference k-mer filter too small for its consumers (4 bits per
/// k-mer: a clean junction loses its intact novel run about a quarter of the time) is refused
/// under `--require-artifact-fingerprints`, the default configuration, as a positions sidecar at
/// an undefault stride is; with the gate off the run proceeds and warns. Either way the run
/// records the filter's estimated false-positive rate and clean-junction run-miss in provenance.
#[test]
fn an_undersized_reference_filter_is_refused_in_strict_mode_and_recorded() {
    let dir = TempDir::new().unwrap();
    let fx = fixture(dir.path());
    let small = dir.path().join("ref4.duckdb");
    assert_kintsugi_success(&[
        "build-reference-kmers",
        "--fasta",
        fx.1.to_str().unwrap(),
        "--output",
        small.to_str().unwrap(),
        "--bits-per-kmer",
        "4",
    ]);
    // Strict (run_on passes --require-artifact-fingerprints): refused, naming the filter.
    let strict = run_on(
        dir.path(),
        &fx.0,
        (&fx.1, &fx.2, &small, &fx.4),
        "strict",
        &[],
    );
    assert!(!strict.status.success(), "{}", log(&strict));
    let err = String::from_utf8_lossy(&strict.stderr);
    assert!(
        err.contains("--require-artifact-fingerprints") && err.contains("reference k-mer filter"),
        "{err}"
    );
    // Not strict: the run proceeds and provenance records the filter's quality.
    let out = dir.path().join("lax.parquet");
    let o = common::run_kintsugi(&[
        "fusions",
        // Not strict: the gate is on by default, so it is turned off explicitly.
        "--require-artifact-fingerprints",
        "false",
        "--bam",
        fx.0.to_str().unwrap(),
        "--reference",
        fx.1.to_str().unwrap(),
        "--index",
        fx.2.to_str().unwrap(),
        "--reference-kmers",
        small.to_str().unwrap(),
        "--reference-positions",
        fx.4.to_str().unwrap(),
        "--sample-id",
        "AUDIT",
        "--output",
        out.to_str().unwrap(),
    ]);
    assert!(o.status.success(), "{}", log(&o));
    let prov: serde_json::Value = serde_json::from_str(
        &std::fs::read_to_string(dir.path().join("lax.provenance.json")).unwrap(),
    )
    .unwrap();
    let text = prov.to_string();
    for key in [
        "reference_kmers_est_fpr",
        "reference_kmers_clean_junction_run_miss",
    ] {
        assert!(text.contains(key), "provenance records {key}: {text}");
    }
}

/// Audit 8 G4-5: with `--fastq`, the startup refusals that need only the artifacts (here
/// `--require-artifact-fingerprints` refusing an undersized reference filter, G4-1) run before the
/// FASTQ is imported, as the argument checks do (C7-088): a misconfigured run fails in a second,
/// not after importing a whole library.
#[test]
fn artifact_refusals_come_before_the_fastq_import() {
    let dir = TempDir::new().unwrap();
    let fx = fixture(dir.path());
    let small = dir.path().join("ref4.duckdb");
    assert_kintsugi_success(&[
        "build-reference-kmers",
        "--fasta",
        fx.1.to_str().unwrap(),
        "--output",
        small.to_str().unwrap(),
        "--bits-per-kmer",
        "4",
    ]);
    let (gene_a, gene_b) = genes();
    let read = format!("{}{}", &gene_a[240..300], &gene_b[0..60]);
    let fq = dir.path().join("r.fq");
    std::fs::write(&fq, format!("@r1\n{read}\n+\n{}\n", "I".repeat(read.len()))).unwrap();
    let out = dir.path().join("fq.parquet");
    let o = common::run_kintsugi(&[
        "fusions",
        "--fastq",
        fq.to_str().unwrap(),
        "--reference",
        fx.1.to_str().unwrap(),
        "--index",
        fx.2.to_str().unwrap(),
        "--reference-kmers",
        small.to_str().unwrap(),
        "--reference-positions",
        fx.4.to_str().unwrap(),
        "--sample-id",
        "AUDIT",
        "--output",
        out.to_str().unwrap(),
        "--require-artifact-fingerprints",
    ]);
    let l = log(&o);
    assert!(!o.status.success(), "{l}");
    assert!(
        l.contains("reference k-mer filter"),
        "the filter refusal: {l}"
    );
    assert!(
        !l.contains("FASTQ imported"),
        "refused before the import: {l}"
    );
}

/// Audit 8 G3-1 (Mark: A): two pass-1 molecules (one short of the floor of three) and three
/// recruit records at ONE contig footprint (the same short read at the same place, under three
/// names) carrying `tags`. The recruits' tags are far from the pass-1 molecules' own, so none is a
/// recount.
fn tied_recruits_bam(dir: &Path, name: &str, tags: &[&str], reverse: bool) -> PathBuf {
    let (gene_a, gene_b) = genes();
    let junction = format!("{}{}", &gene_a[240..300], &gene_b[0..60]);
    let mut reads: Vec<(String, String, Option<i64>, &str)> = Vec::new();
    for i in 0..4 {
        let start = (i / 2) * 4;
        reads.push((
            format!("span{i}"),
            junction[start..].to_string(),
            None,
            if i < 2 { "AAA-CCC" } else { "GGG-TTT" },
        ));
    }
    let short = format!("{}{}", &gene_a[200..300], &gene_b[0..10]);
    for (i, t) in tags.iter().enumerate() {
        reads.push((format!("rc{name}{i}"), short.clone(), Some(300), t));
    }
    if reverse {
        reads.reverse();
    }
    let path = dir.join(format!("{name}.bam"));
    write_bam(&path, &reads);
    path
}

/// The run's junction verdict, its credited recruits, and the bytes of its four text outputs of
/// record (calls TSV, junction TSV, contigs FASTA, VCF minus the header).
fn tied_run(
    dir: &Path,
    bam: &Path,
    refs: (&Path, &Path, &Path, &Path),
    tag: &str,
) -> (String, String, String) {
    let o = run_on(dir, bam, refs, tag, &[]);
    assert!(o.status.success(), "{}", log(&o));
    let h = contig_headers(&dir.join(format!("{tag}.fa")));
    let j = h
        .iter()
        .find(|c| c.get("role").map(String::as_str) == Some("junction"))
        .unwrap_or_else(|| panic!("no junction contig: {h:?}"));
    let read = |ext: &str| std::fs::read_to_string(dir.join(format!("{tag}.{ext}"))).unwrap();
    let vcf: String = read("vcf")
        .lines()
        .filter(|l| !l.starts_with('#'))
        .collect::<Vec<_>>()
        .join("\n");
    let outputs = format!(
        "{}\n{}\n{}\n{vcf}",
        read("tsv"),
        read("junctions.tsv"),
        read("fa")
    );
    (
        j["contig_filter"].clone(),
        format!("{}/{}", j["n_recruited"], j["n_recruit_raw"]),
        outputs,
    )
}

/// The same BAM gives the same verdict and outputs on every run, and in any record order or
/// naming (audit 8 G3-1: the recruit list's order came from a per-process hash seed, and the
/// count at the floor followed it). Two cases, each run several times and in two record orders:
/// - a one-mismatch STAR of three tags (one recruit molecule split into three records, two with a
///   UMI misread): one molecule, under `--second-pass-min-recruit-molecules 2`, so `lowfrag` every time;
/// - two DISTINCT tags and an untagged copy beside them: two molecules, so with the two pass-1
///   molecules the floor of three is met and the call PASSes every time.
#[test]
fn tied_recruits_give_one_answer_on_every_run_and_in_any_order() {
    let dir = TempDir::new().unwrap();
    let (fa, index, filter, positions) = reference(dir.path());
    let refs = (
        fa.as_path(),
        index.as_path(),
        filter.as_path(),
        positions.as_path(),
    );
    let cases: [(&str, [&str; 3], &str, &str); 2] = [
        ("star", ["ACG-TCA", "ACG-TCC", "ACT-TCA"], "lowfrag", "0/3"),
        ("mixed", ["ACG-TCA", "TGT-GAC", ""], "PASS", "2/3"),
    ];
    for (name, tags, want_filter, want_recruits) in cases {
        let mut seen = std::collections::BTreeSet::new();
        for (order, reverse) in [("fwd", false), ("rev", true)] {
            let bam = tied_recruits_bam(dir.path(), &format!("{name}_{order}"), &tags, reverse);
            for r in 0..6 {
                let (filter_got, recruits, outputs) =
                    tied_run(dir.path(), &bam, refs, &format!("{name}_{order}_{r}"));
                assert_eq!(
                    (filter_got.as_str(), recruits.as_str()),
                    (want_filter, want_recruits),
                    "{name} {order} run {r}"
                );
                // Read names differ between the two orders' BAMs only in their prefix, which no
                // output records, so every run of a case writes the same bytes.
                seen.insert(outputs.replace(&format!("{name}_{order}"), "X"));
            }
        }
        assert_eq!(
            seen.len(),
            1,
            "{name}: {} distinct output states",
            seen.len()
        );
    }
}

/// REVIEW (v0.1.30, F1-4 B): the flood cap's verdict must not depend on whether the BAM carries
/// a pass-1 molecule as one record or as two. Two BAMs of the SAME four molecules: two pass-1
/// spanning molecules (below a floor of three on their own) and two fresh one-sided recruits
/// (new tags, new places). In the second BAM each pass-1 molecule also arrives as a second,
/// one-sided record under another name (a recount: same tag, overlapping footprint), as a
/// consensus caller emits a chimeric molecule. The molecules are identical; only the record
/// layout differs. With the cap at 3 (the mechanism is the same at 50), the first BAM credits
/// both recruits (2 <= 3) and passes on 2 + 2 molecules; in the second the cap also counts the
/// two recounts (4 > 3), discards the recruits and the call is lost.
#[test]
fn review_the_flood_cap_does_not_depend_on_how_many_records_a_pass1_molecule_has() {
    let (gene_a, gene_b) = genes();
    let junction = format!("{}{}", &gene_a[240..300], &gene_b[0..60]);
    let bam_of = |dir: &Path, with_recounts: bool| -> PathBuf {
        let mut reads: Vec<(String, String, Option<i64>, &str)> = Vec::new();
        for i in 0..4 {
            let start = (i / 2) * 4;
            reads.push((
                format!("span{i}"),
                junction[start..].to_string(),
                None,
                if i < 2 { "AAA-CCC" } else { "GGG-TTT" },
            ));
        }
        // Two fresh molecules, one-sided (10 GENEB bases: no GENEB k-mer), new tags and places.
        for (i, t) in ["TCA-GAT", "CTG-ATC"].into_iter().enumerate() {
            reads.push((
                format!("fresh{i}"),
                format!("{}{}", &gene_a[190 + i * 5..300], &gene_b[0..10]),
                Some(290 + (i as i64) * 5),
                t,
            ));
        }
        if with_recounts {
            for i in 0..2 {
                reads.push((
                    format!("acr{i}"),
                    format!("{}{}", &gene_a[200 + i * 7..300], &gene_b[0..10]),
                    Some(300 + (i as i64) * 7),
                    if i == 0 { "AAA-CCC" } else { "GGG-TTT" },
                ));
            }
        }
        let p = dir.join(if with_recounts { "rec.bam" } else { "one.bam" });
        write_bam(&p, &reads);
        p
    };
    let dir = TempDir::new().unwrap();
    let refs = reference(dir.path());
    let refs = (
        refs.0.as_path(),
        refs.1.as_path(),
        refs.2.as_path(),
        refs.3.as_path(),
    );
    let cap = ["--second-pass-max-recruit-molecules", "3"];
    let verdict = |with_recounts: bool| -> (String, String) {
        let bam = bam_of(dir.path(), with_recounts);
        let tag = if with_recounts { "rec" } else { "one" };
        let o = run_on(dir.path(), &bam, refs, tag, &cap);
        assert!(o.status.success(), "{}", log(&o));
        let rows = tsv_rows(&dir.path().join(format!("{tag}.tsv")));
        let contigs = std::fs::read_to_string(dir.path().join(format!("{tag}.fa"))).unwrap();
        let f = rows
            .iter()
            .find(|r| r["gene_a"] == "GENEA" || r["gene_b"] == "GENEA")
            .map(|r| r["filter"].clone())
            .unwrap_or_default();
        (f, contigs)
    };
    let (one, one_c) = verdict(false);
    assert_eq!(
        one, "PASS",
        "fixture: two pass-1 molecules + two credited recruits pass\n{one_c}"
    );
    let (rec, rec_c) = verdict(true);
    assert_eq!(
        rec, one,
        "the same four molecules, one record layout apart, must get one verdict\n\
         ONE RECORD EACH:\n{one_c}\nWITH RECOUNT RECORDS:\n{rec_c}"
    );
}
