//! One locus against a junction, end to end (audit 6, C6-014).
//!
//! `--require-breakpoint` rejects a junction contig whose own sequence is ONE locus: one gene's
//! reference spells it straight across the junction, the other gene's k-mers spelled inside it
//! by paralog homology (`contig_filter=nobreakpoint`). Two fixtures, each read by six unaligned
//! molecules (odd ones stored reverse-complemented), 150 bases, no fusion of the paralog kind:
//!
//! - **A paralog contig.** Gene B's reference holds a 60-base stretch that is gene A's sequence
//!   but for three paralogous sequence variants (PSVs), and the sample's gene B locus carries
//!   gene A's alleles there: a run of gene A k-mers inside gene B, no junction in the genome.
//!   The two molecules at each end of the contig carry one base the reference does not (a
//!   sequencing error near the read end), or 15 (adapter read-through). Gene B's reference
//!   spells the contig across the run either way: `nobreakpoint`. The rule used to ask whether
//!   the reference spelled the contig to its very last base, so the non-reference end left the
//!   gate silent (one base) or read as a second wall (15 bases), and the paralog contig passed.
//! - **A fusion to a close paralog.** A true gene A::gene B fusion whose gene B part is gene A's
//!   continuation with a substitution every `period` bases (90% and 80% identical). Gene B's
//!   reference spells the partner part exactly and gene A's only with mismatches, so the
//!   two-reference comparison reads a junction; but gene A's reference reaches the contig's last
//!   base, and that says one locus too (the rule is either-or since the review of the C6-014
//!   fix, SPAN-1). Known limitation: called one locus, `nobreakpoint` (docs/FUSION_FILTER.md).

#[allow(dead_code)]
mod common;

use common::assert_fusions_success;
use std::collections::HashMap;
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

fn other(b: u8) -> u8 {
    match b {
        b'A' => b'G',
        b'G' => b'T',
        b'T' => b'C',
        _ => b'A',
    }
}

/// Both genes start at 2000 on their chromosome, `+` strand, 3000 bases.
const G0: usize = 2000;

fn write_genome(dir: &Path, chroms: &[Vec<u8>]) -> (PathBuf, PathBuf) {
    let fa = dir.join("ref.fa");
    let mut body = String::new();
    let mut fai = String::new();
    let mut offset = 0usize;
    for (i, c) in chroms.iter().enumerate() {
        let header = format!(">chr{}\n", i + 1);
        offset += header.len();
        body.push_str(&header);
        body.push_str(std::str::from_utf8(c).unwrap());
        body.push('\n');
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
    std::fs::write(&fa, body).unwrap();
    std::fs::write(dir.join("ref.fa.fai"), fai).unwrap();
    let gtf = dir.join("genes.gtf");
    let lines: String = ["GENEA", "GENEB"]
        .iter()
        .enumerate()
        .map(|(i, name)| {
            format!(
                "chr{}\tt\tgene\t{}\t{}\t.\t+\t.\tgene_name \"{name}\";\n",
                i + 1,
                G0 + 1,
                G0 + 3000
            )
        })
        .collect();
    std::fs::write(&gtf, lines).unwrap();
    (fa, gtf)
}

/// `reads` as unaligned single-end records, odd ones reverse complemented; with `umis`, molecule
/// `m` carries `RX:Z:umis[m]`.
fn write_reads(
    dir: &Path,
    chroms: &[Vec<u8>],
    reads: &[Vec<u8>],
    umis: Option<&[String]>,
) -> PathBuf {
    use rust_htslib::bam;
    let mut header = bam::Header::new();
    for (i, c) in chroms.iter().enumerate() {
        let mut sq = bam::header::HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", format!("chr{}", i + 1));
        sq.push_tag(b"LN", c.len() as i64);
        header.push_record(&sq);
    }
    let path = dir.join("reads.bam");
    let mut w = bam::Writer::from_path(&path, &header, bam::Format::Bam).unwrap();
    for (m, fwd) in reads.iter().enumerate() {
        let seq = if m % 2 == 1 { rc(fwd) } else { fwd.clone() };
        let qual = vec![30u8; seq.len()];
        let mut rec = bam::record::Record::new();
        rec.set(format!("m{m}").as_bytes(), None, &seq, &qual);
        rec.set_tid(-1);
        rec.set_pos(-1);
        rec.set_mtid(-1);
        rec.set_mpos(-1);
        rec.set_flags(4);
        if let Some(u) = umis {
            rec.push_aux(b"RX", bam::record::Aux::String(&u[m]))
                .unwrap();
        }
        w.write(&rec).unwrap();
    }
    path
}

/// The pair's one junction row and its contig's FASTA header fields.
struct Junction {
    row: HashMap<String, String>,
    contig: HashMap<String, String>,
}

/// Build the index, run the caller with `--reference` (the boundary scan on, as by default:
/// a paralog contig reads B..A..B), return the pair's junction.
fn run(chroms: &[Vec<u8>], reads: &[Vec<u8>]) -> Junction {
    let tmp = TempDir::new().unwrap();
    let dir = tmp.path();
    let (fa, gtf) = write_genome(dir, chroms);
    let bam = write_reads(dir, chroms, reads, None);
    let index = dir.join("idx.duckdb");
    common::assert_kintsugi_success(&[
        "build-fusion-index",
        "--gene-annotation",
        gtf.to_str().unwrap(),
        "--fasta",
        fa.to_str().unwrap(),
        "--min-gene-kmers",
        "1",
        "--output",
        index.to_str().unwrap(),
    ]);
    let jx = dir.join("junctions.tsv");
    let contigs = dir.join("contigs.fa");
    assert_fusions_success(&[
        "--bam",
        bam.to_str().unwrap(),
        "--index",
        index.to_str().unwrap(),
        "--sample-id",
        "SAMPLE01",
        "--output",
        dir.join("calls.parquet").to_str().unwrap(),
        "--min-supporting-fragments",
        "1",
        "--junction-boundaries",
        "true",
        "--reference",
        fa.to_str().unwrap(),
        "--fusion-junction-calls",
        jx.to_str().unwrap(),
        "--fusion-contigs-output",
        contigs.to_str().unwrap(),
    ]);
    let tsv = std::fs::read_to_string(&jx).unwrap();
    let mut lines = tsv.lines();
    let hdr: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let rows: Vec<HashMap<String, String>> = lines
        .map(|l| {
            hdr.iter()
                .zip(l.split('\t'))
                .map(|(k, v)| (k.to_string(), v.to_string()))
                .collect()
        })
        .collect();
    assert_eq!(rows.len(), 1, "one junction: {rows:#?}");
    let row = rows.into_iter().next().unwrap();
    let fasta = std::fs::read_to_string(&contigs).unwrap();
    let ci = &row["contig_idx"];
    let contig = fasta
        .lines()
        .filter(|l| l.starts_with('>'))
        .map(|l| {
            l.split_whitespace()
                .filter_map(|kv| kv.split_once('='))
                .map(|(k, v)| (k.to_string(), v.to_string()))
                .collect::<HashMap<String, String>>()
        })
        .find(|h| h.get("contig") == Some(ci) && h.get("junction").is_some_and(|j| j != "none"))
        .unwrap_or_else(|| panic!("contig {ci} in the FASTA:\n{fasta}"));
    Junction { row, contig }
}

/// The paralog fixture: gene B's [1500, 1560) is gene A's [1200, 1260) but for PSVs at 15, 30
/// and 45; six molecules of the sample's gene B locus (gene A's alleles at the PSVs) starting
/// 80..47 bases before the stretch. `end`: what the two molecules at each contig end carry.
#[derive(Clone, Copy, Debug)]
enum End {
    Plain,
    /// One base the reference does not spell, second from the read end.
    Error,
    /// 15 bases the reference does not spell (adapter read-through).
    Adapter,
}

fn paralog(end: End) -> Junction {
    let mut chroms: Vec<Vec<u8>> = (0..2).map(|i| gen_seq(1101 + 2 * i, 12_000)).collect();
    let (x, y) = (G0 + 1500, G0 + 1200);
    let stretch_a = chroms[0][y..y + 60].to_vec();
    let mut stretch_b = stretch_a.clone();
    for p in [15, 30, 45] {
        stretch_b[p] = other(stretch_b[p]);
    }
    chroms[1][x..x + 60].copy_from_slice(&stretch_b);
    let mut sample = chroms[1].clone();
    sample[x..x + 60].copy_from_slice(&stretch_a);
    let adapter = b"AGATCGGAAGAGCAC";
    let reads: Vec<Vec<u8>> = [80usize, 80, 62, 55, 47, 47]
        .iter()
        .enumerate()
        .map(|(m, &before)| {
            let mut r = sample[x - before..x - before + 150].to_vec();
            match (end, m) {
                (End::Error, 0 | 1) => r[1] = other(r[1]),
                (End::Error, 4 | 5) => r[148] = other(r[148]),
                (End::Adapter, 0 | 1) => r[..15].copy_from_slice(adapter),
                (End::Adapter, 4 | 5) => r[135..].copy_from_slice(adapter),
                _ => {}
            }
            r
        })
        .collect();
    run(&chroms, &reads)
}

/// A true fusion: gene A up to sense offset 1500, then gene B from 1000, where gene B's
/// [1000, 1200) is gene A's [1500, 1700) with a substitution every `period` bases.
fn close_paralog_fusion(period: usize) -> Junction {
    let mut chroms: Vec<Vec<u8>> = (0..2).map(|i| gen_seq(1301 + 2 * i, 12_000)).collect();
    let (i5, j3) = (G0 + 1500, G0 + 1000);
    let mut para = chroms[0][i5..i5 + 200].to_vec();
    for p in (period / 2..200).step_by(period) {
        para[p] = other(para[p]);
    }
    chroms[1][j3..j3 + 200].copy_from_slice(&para);
    let reads: Vec<Vec<u8>> = [60usize, 73, 86, 99, 112, 125]
        .iter()
        .map(|&bl| [&chroms[0][i5 - (150 - bl)..i5], &chroms[1][j3..j3 + bl]].concat())
        .collect();
    run(&chroms, &reads)
}

#[test]
fn a_paralog_contig_is_one_locus_whatever_its_ends_read() {
    for end in [End::Plain, End::Error, End::Adapter] {
        let j = paralog(end);
        assert_eq!(
            (
                j.contig["one_locus"].as_str(),
                j.row["junction_filter"].as_str()
            ),
            ("yes", "nobreakpoint"),
            "{end:?}: {:?} {:?}",
            j.row,
            j.contig
        );
    }
}

/// Known limitation (the SPAN-1 trade-off): a fusion to a close paralog is called one locus,
/// `nobreakpoint`, because gene A's reference spells the contig to its last base; see
/// docs/FUSION_FILTER.md, "Known limitation". This asserted `("no", "PASS")` from f5395e9 until
/// one locus became either rule; flipped, not dropped, so a change to either side is seen (and
/// renamed from `a_fusion_to_a_close_paralog_is_a_junction`, which its assertion contradicted).
#[test]
fn a_fusion_to_a_close_paralog_is_called_one_locus() {
    for period in [10, 5] {
        let j = close_paralog_fusion(period);
        assert_eq!(
            (
                j.contig["one_locus"].as_str(),
                j.row["junction_filter"].as_str()
            ),
            ("yes", "nobreakpoint"),
            "period {period}: {:?} {:?}",
            j.row,
            j.contig
        );
    }
}

// ---- The binary's own defaults (audit 6 review of f5395e9, SPAN-1) ------------------------
//
// The two-reference comparison alone charges gene B's reading of a paralog contig about 4.1
// gene-B-only bases per gene-A-allele PSV on the contig's decisive side. Fixtures with a short
// decisive side read `one_locus = no` there, and passed as a call with no VCF record. Each is
// run as a default run is: `--reference`, `--reference-kmers`, `--reference-positions`, every
// verdict flag at its default, one molecule per read (distinct `RX`).

/// A TSV's data rows, keyed by its header.
fn read_tsv(path: &Path) -> Vec<HashMap<String, String>> {
    let tsv = std::fs::read_to_string(path).unwrap();
    let mut lines = tsv.lines();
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

/// What a run at the defaults wrote.
struct Defaults {
    /// The junction TSV's rows, each with its contig's FASTA header fields.
    junctions: Vec<Junction>,
    /// The calls TSV's `filter` column.
    call_filters: Vec<String>,
    /// The VCF's records' `FILTER` column.
    vcf_filters: Vec<String>,
    /// The whole VCF, header included.
    vcf: String,
    qc: serde_json::Value,
}

impl Defaults {
    /// No call passes and every junction is `nobreakpoint`, its contig read as one locus.
    fn assert_one_locus(&self, what: &str) {
        assert!(!self.junctions.is_empty(), "{what}: no junction row");
        for j in &self.junctions {
            assert_eq!(
                (
                    j.contig["one_locus"].as_str(),
                    j.row["junction_filter"].as_str()
                ),
                ("yes", "nobreakpoint"),
                "{what}: {:?} {:?}",
                j.row,
                j.contig
            );
        }
        assert!(
            self.call_filters.iter().all(|f| f != "PASS"),
            "{what}: calls {:?}",
            self.call_filters
        );
        assert!(
            self.vcf_filters.iter().all(|f| f != "PASS"),
            "{what}: VCF {:?}",
            self.vcf_filters
        );
        // No PASS call, so none the VCF lacks: the qc.json count is written only when not 0.
        assert_eq!(
            self.qc.get("n_pass_calls_without_vcf_record"),
            None,
            "{what}: {}",
            self.qc
        );
    }
}

/// A distinct `RX` per molecule.
fn umis(n: usize) -> Vec<String> {
    let half = |v: usize| -> String {
        (0..6)
            .map(|i| b"ACGT"[(v >> (2 * i)) & 3] as char)
            .collect()
    };
    (0..n)
        .map(|q| format!("{}+{}", half(q * 37 + 5), half(q * 101 + 11)))
        .collect()
}

fn run_defaults(chroms: &[Vec<u8>], reads: &[Vec<u8>]) -> Defaults {
    run_defaults_tagged(chroms, reads, &umis(reads.len()))
}

/// [`run_defaults`] with each read's `RX` given (a copy of a molecule repeats its tag).
fn run_defaults_tagged(chroms: &[Vec<u8>], reads: &[Vec<u8>], tags: &[String]) -> Defaults {
    let tmp = TempDir::new().unwrap();
    let dir = tmp.path();
    let p = |f: &str| dir.join(f).to_str().unwrap().to_string();
    let (fa, gtf) = write_genome(dir, chroms);
    let bam = write_reads(dir, chroms, reads, Some(tags));
    let fa = fa.to_str().unwrap();
    common::assert_kintsugi_success(&[
        "build-fusion-index",
        "--gene-annotation",
        gtf.to_str().unwrap(),
        "--fasta",
        fa,
        "--min-gene-kmers",
        "1",
        "--output",
        &p("idx.duckdb"),
    ]);
    common::assert_kintsugi_success(&[
        "build-reference-kmers",
        "--fasta",
        fa,
        "--output",
        &p("ref.kmers"),
        "--bits-per-kmer",
        "16",
    ]);
    common::assert_kintsugi_success(&[
        "build-reference-positions",
        "--fasta",
        fa,
        "--output",
        &p("ref.positions.duckdb"),
        "--sample-mod",
        "1",
    ]);
    // `kintsugi fusions` as it ships: no pinned fixture flag.
    let out = common::run_kintsugi(&[
        "fusions",
        // stride-1 fixture sidecar, which the identity gate (on by default) refuses: common::PINNED
        "--require-artifact-fingerprints",
        "false",
        "--bam",
        bam.to_str().unwrap(),
        "--index",
        &p("idx.duckdb"),
        "--sample-id",
        "SAMPLE01",
        "--reference",
        fa,
        "--reference-kmers",
        &p("ref.kmers"),
        "--reference-positions",
        &p("ref.positions.duckdb"),
        "--output",
        &p("calls.parquet"),
        "--tsv-output",
        &p("calls.tsv"),
        "--fusion-junction-calls",
        &p("junctions.tsv"),
        "--fusion-contigs-output",
        &p("contigs.fa"),
        "--fusion-qc-output",
        &p("qc.json"),
        "--vcf-output",
        &p("calls.vcf"),
        "--threads",
        "1",
    ]);
    assert!(
        out.status.success(),
        "fusions failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    let fasta = std::fs::read_to_string(dir.join("contigs.fa")).unwrap();
    let headers: Vec<HashMap<String, String>> = fasta
        .lines()
        .filter(|l| l.starts_with('>'))
        .map(|l| {
            l.split_whitespace()
                .filter_map(|kv| kv.split_once('='))
                .map(|(k, v)| (k.to_string(), v.to_string()))
                .collect()
        })
        .collect();
    let junctions = read_tsv(&dir.join("junctions.tsv"))
        .into_iter()
        .map(|row| {
            let ci = &row["contig_idx"];
            let contig = headers
                .iter()
                .find(|h| {
                    h.get("contig") == Some(ci) && h.get("junction").is_some_and(|j| j != "none")
                })
                .cloned()
                .unwrap_or_else(|| panic!("contig {ci} in the FASTA:\n{fasta}"));
            Junction { row, contig }
        })
        .collect();
    let call_filters = read_tsv(&dir.join("calls.tsv"))
        .into_iter()
        .map(|r| r["filter"].clone())
        .collect();
    let vcf = std::fs::read_to_string(dir.join("calls.vcf")).unwrap();
    let vcf_filters = vcf
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| l.split('\t').nth(6).unwrap().to_string())
        .collect();
    let qc = serde_json::from_str(&std::fs::read_to_string(dir.join("qc.json")).unwrap()).unwrap();
    Defaults {
        junctions,
        call_filters,
        vcf_filters,
        vcf,
        qc,
    }
}

/// The audit's paralog genome (as `paralog`): gene B's [x - shared, x + 60 + shared) is gene A's
/// [y - shared, y + 60 + shared) but for PSVs at stretch offsets 15, 30 and 45, where gene B's
/// reference carries its own alleles; the sample's gene B locus carries gene A's at `psvs`. One
/// 150-base molecule from each of `starts`, relative to the stretch's first base `x`.
fn paralog_genome(psvs: &[usize], shared: usize, starts: &[i64]) -> (Vec<Vec<u8>>, Vec<Vec<u8>>) {
    let mut chroms: Vec<Vec<u8>> = (0..2).map(|i| gen_seq(1101 + 2 * i, 12_000)).collect();
    let (x, y) = (G0 + 1500, G0 + 1200);
    let region = chroms[0][y - shared..y + 60 + shared].to_vec();
    chroms[1][x - shared..x + 60 + shared].copy_from_slice(&region);
    for p in [15, 30, 45] {
        chroms[1][x + p] = other(chroms[0][y + p]);
    }
    let mut sample = chroms[1].clone();
    for &p in psvs {
        sample[x + p] = chroms[0][y + p];
    }
    let reads = starts
        .iter()
        .map(|&s| {
            let from = (x as i64 + s) as usize;
            sample[from..from + 150].to_vec()
        })
        .collect();
    (chroms, reads)
}

/// Two molecules from each start.
fn twice(starts: &[i64]) -> Vec<i64> {
    starts.iter().flat_map(|&s| [s, s]).collect()
}

/// 12 gene-B-only bases on the decisive side (molecules starting 12, 9, 6 and 3 bases before
/// the stretch): the arithmetic's threshold is 13 for three PSVs.
#[test]
fn a_paralog_contig_with_a_short_decisive_flank_is_one_locus_at_the_defaults() {
    let (chroms, reads) = paralog_genome(&[15, 30, 45], 0, &twice(&[-12, -9, -6, -3]));
    run_defaults(&chroms, &reads).assert_one_locus("12 gene-B-only bases");
}

/// 35 bases on the decisive side, 30 of them paralogous (both references spell them, so they
/// weigh on neither reading) and 5 gene-B-only: B-only evidence decides, not flank length.
#[test]
fn a_paralog_contig_behind_a_paralogous_flank_is_one_locus_at_the_defaults() {
    let (chroms, reads) = paralog_genome(&[15, 30, 45], 30, &twice(&[-35, -32, -29, -26]));
    run_defaults(&chroms, &reads).assert_one_locus("30 paralogous + 5 gene-B-only bases");
}

/// Dense uniform coverage (a molecule every 5 bases from 300 before the stretch to 250 after)
/// across a paralogous segment 200 bases to the stretch's left and 60 to its right; the sample
/// carries gene A's alleles at two PSVs only. The contig's extent is set by which molecules
/// carry both genes' k-mers, not by chosen read starts.
#[test]
fn a_densely_covered_two_psv_paralog_is_one_locus_at_the_defaults() {
    let mut chroms: Vec<Vec<u8>> = (0..2).map(|i| gen_seq(1101 + 2 * i, 12_000)).collect();
    let (x, y) = (G0 + 1500, G0 + 1200);
    let region = chroms[0][y - 200..y + 60 + 60].to_vec();
    chroms[1][x - 200..x + 120].copy_from_slice(&region);
    for p in [15, 30, 45] {
        chroms[1][x + p] = other(chroms[0][y + p]);
    }
    let mut sample = chroms[1].clone();
    for p in [30, 45] {
        sample[x + p] = chroms[0][y + p];
    }
    let reads: Vec<Vec<u8>> = (-300i64..=250)
        .step_by(5)
        .map(|s| {
            let from = (x as i64 + s) as usize;
            sample[from..from + 150].to_vec()
        })
        .collect();
    run_defaults(&chroms, &reads).assert_one_locus("dense coverage, two PSVs");
}

impl Defaults {
    /// The missing-wall guard held: at least one junction row, every row with a wall NA is
    /// `wall_na` (none passes), no call passes, no VCF record passes, and qc.json counts the
    /// `wall_na` rows. Each `wall_na` row with one wall is ONE VCF record, a single breakend
    /// from that wall, `FILTER=wall_na`, unflagged (no rescue here); one with neither has none.
    fn assert_wall_na(&self, what: &str) {
        assert!(!self.junctions.is_empty(), "{what}: no junction row");
        let mut n_wall_na = 0;
        for (i, j) in self.junctions.iter().enumerate() {
            let wall_missing = j.row["breakpoint_a"] == "NA" || j.row["breakpoint_b"] == "NA";
            if wall_missing {
                assert_eq!(
                    (
                        j.row["junction_filter"].as_str(),
                        j.row["junction_pass"].as_str()
                    ),
                    ("wall_na", "false"),
                    "{what}: {:?} {:?}",
                    j.row,
                    j.contig
                );
                assert_eq!(
                    j.contig["contig_filter"], "wall_na",
                    "{what}: {:?}",
                    j.contig
                );
                // `J<n>`: n is the junction TSV's data row.
                let event = format!("J{}", i + 1);
                let (a, b) = (&j.row["breakpoint_a"], &j.row["breakpoint_b"]);
                if a == "NA" && b == "NA" {
                    assert!(
                        !self
                            .vcf
                            .lines()
                            .any(|l| !l.starts_with('#') && l.contains(&format!("EVENT={event};"))),
                        "{what}: no wall, no record:\n{}",
                        self.vcf
                    );
                } else {
                    common::assert_one_wall_single_breakend(
                        &self.vcf, &event, a, b, "wall_na", false,
                    );
                }
                n_wall_na += 1;
            }
            assert_ne!(j.row["junction_filter"], "PASS", "{what}: {:?}", j.row);
        }
        assert!(n_wall_na > 0, "{what}: no row with a wall NA");
        assert!(
            self.call_filters.iter().all(|f| f != "PASS"),
            "{what}: calls {:?}",
            self.call_filters
        );
        assert!(
            self.vcf_filters.iter().all(|f| f != "PASS"),
            "{what}: VCF {:?}",
            self.vcf_filters
        );
        assert_eq!(
            self.qc["n_junctions_wall_na"],
            serde_json::json!(n_wall_na),
            "{what}: {}",
            self.qc
        );
        // Molecules on both arms' indexed k-mers: no reference-window rescue was needed.
        assert_eq!(
            self.qc["n_junctions_rescue_would_pass"],
            serde_json::json!(0),
            "{what}: {}",
            self.qc
        );
    }
}

/// The missing-wall guard (`wall_na`, audit 6 WALLNA: End::Short): a junction contig with
/// either wall NA cannot pass, whatever `one_locus` reads.
///
/// A paralog contig whose decisive end lies 1 to 3 bases from a gene-A-allele PSV (molecules
/// starting 12, 13 or 14 bases into the stretch, the first PSV at 15). Gene B's walk toward the
/// junction meets the PSV with too few bases past it for a wall (`End::Short`): not a wall, so
/// `breakpoint_b` is NA, and not the contig's end, so v0.1.25's rule does not say one locus.
/// The two-reference comparison reads a junction (the two other PSVs, no gene-B-only bases),
/// so `one_locus = no`, and the call passed (in the calls TSV and as two PASS VCF records)
/// until the guard. v0.1.25's rule alone read the same contig `one_locus = NA` and passed it
/// too: the either-or rule does not cause this and does not cure it; the guard does.
#[test]
fn one_locus_no_does_not_pass_without_both_walls() {
    for start in [12i64, 13, 14] {
        let starts: Vec<i64> = (0..4).map(|i| start + 3 * i).collect();
        let (chroms, reads) = paralog_genome(&[15, 30, 45], 0, &twice(&starts));
        let d = run_defaults(&chroms, &reads);
        for j in &d.junctions {
            let wall_missing = j.row["breakpoint_a"] == "NA" || j.row["breakpoint_b"] == "NA";
            assert!(
                !(j.contig["one_locus"] == "no"
                    && wall_missing
                    && j.row["junction_filter"] == "PASS"),
                "start {start}: {:?} {:?}",
                j.row,
                j.contig
            );
        }
        d.assert_wall_na(&format!("start {start}"));
    }
}

/// The audit 6 review's `sw3_13` (REV-1): three PSVs, the decisive end 2 bases before PSV 15,
/// and its twin 2 bases before PSV 30 (the second End::Short window of the same sweep). Both
/// passed with `breakpoint_b` NA and wrote two PASS BND records to the VCF, which nothing
/// counted or warned on; the guard makes them `wall_na`.
#[test]
fn a_paralog_contig_ending_beside_a_psv_is_wall_na_not_two_pass_records() {
    for start in [13i64, 28] {
        let starts: Vec<i64> = (0..4).map(|i| start + 3 * i).collect();
        let (chroms, reads) = paralog_genome(&[15, 30, 45], 0, &twice(&starts));
        let d = run_defaults(&chroms, &reads);
        let one_locus: Vec<&str> = d
            .junctions
            .iter()
            .map(|j| j.contig["one_locus"].as_str())
            .collect();
        assert!(
            one_locus.iter().all(|o| *o != "yes"),
            "start {start}: the fixture is the End::Short hole, not a one-locus contig: \
             {one_locus:?}"
        );
        d.assert_wall_na(&format!("sw3_{start}"));
    }
}

/// FIXC14-1 (audit 6): the assembled core keeps k-mers at least two OBSERVATIONS carry, so a
/// molecule read twice (two copies, one tag, one stored strand) is one observation and its
/// prefix is trimmed off the contig. Molecule 0 starts `a` bases into the stretch and is read
/// twice; the others start at a+3, a+6 and a+9, two distinct molecules each. The contig starts
/// at a+3, 1 to 3 bases before PSV 15: the End::Short window, though the reads reach further.
#[test]
fn a_trimmed_prefix_that_lands_beside_a_psv_is_wall_na() {
    for a in [9i64, 10, 11] {
        let starts = [a, a + 3, a, a + 3, a + 6, a + 6, a + 9, a + 9];
        let (chroms, reads) = paralog_genome(&[15, 30, 45], 0, &starts);
        // Read 2 is a copy of read 0: same bases, same stored strand (both even), same tag.
        let mut tags = umis(reads.len());
        tags[2] = tags[0].clone();
        let d = run_defaults_tagged(&chroms, &reads, &tags);
        d.assert_wall_na(&format!("FIXC14-1 a={a}"));
    }
}

/// FIXC14-2 (audit 6): the 12-gene-B-only-base geometry (SPAN-1), with one non-reference base
/// at offset `e` of both molecules starting 12 bases before the stretch: an error two
/// observations share, which the assembled core keeps. Within the decisive end's last 3 bases it
/// stops gene B's walk short of the end with no wall; the call passed with no VCF record.
#[test]
fn a_shared_error_at_the_decisive_end_is_wall_na() {
    for e in [0usize, 1, 2] {
        let (chroms, mut reads) = paralog_genome(&[15, 30, 45], 0, &twice(&[-12, -9, -6, -3]));
        for r in &mut reads[..2] {
            r[e] = other(r[e]);
        }
        let d = run_defaults(&chroms, &reads);
        d.assert_wall_na(&format!("FIXC14-2 e={e}"));
        // No PASS call, so none the VCF lacks.
        assert_eq!(
            d.qc.get("n_pass_calls_without_vcf_record"),
            None,
            "e={e}: {}",
            d.qc
        );
    }
}
