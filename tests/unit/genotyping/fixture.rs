//! Shared fixtures for the genotyping tests: random sequence, FASTA/FASTQ/BAM writers and a
//! two-gene junction (gene A on `chrA`, gene B on `chrB`) with the TSVs a diagnostic run writes.

use rust_htslib::bam;
use std::path::{Path, PathBuf};

pub const K: usize = 23;
/// Breakpoint on both chromosomes: gene A's sequence ends at 0-based `BP` (exclusive), gene B's
/// resumes at 0-based `BP`.
pub const BP: usize = 1000;

pub fn pseudo(n: usize, mut seed: u64) -> Vec<u8> {
    (0..n)
        .map(|_| {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            b"ACGT"[((seed >> 33) % 4) as usize]
        })
        .collect()
}

/// A base that differs from `b`.
pub fn other(b: u8) -> u8 {
    match b {
        b'A' => b'C',
        b'C' => b'G',
        b'G' => b'T',
        _ => b'A',
    }
}

pub fn revcomp(s: &[u8]) -> Vec<u8> {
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

/// Write a FASTA (60 bases per line) with its `.fai`.
pub fn write_fasta(dir: &Path, name: &str, contigs: &[(&str, &[u8])]) -> PathBuf {
    let path = dir.join(name);
    let mut body = String::new();
    let mut fai = String::new();
    for (cname, seq) in contigs {
        body.push_str(&format!(">{cname}\n"));
        let offset = body.len();
        for chunk in seq.chunks(60) {
            body.push_str(std::str::from_utf8(chunk).unwrap());
            body.push('\n');
        }
        fai.push_str(&format!("{cname}\t{}\t{offset}\t60\t61\n", seq.len()));
    }
    std::fs::write(&path, body).unwrap();
    std::fs::write(dir.join(format!("{name}.fai")), fai).unwrap();
    path
}

pub fn write_fastq(dir: &Path, name: &str, recs: &[(&str, &[u8])]) -> PathBuf {
    let path = dir.join(name);
    let mut text = String::new();
    for (n, s) in recs {
        text.push_str(&format!(
            "@{n}\n{}\n+\n{}\n",
            std::str::from_utf8(s).unwrap(),
            "I".repeat(s.len())
        ));
    }
    std::fs::write(&path, text).unwrap();
    path
}

/// One BAM record: sequence only, unmapped unless `hard_clip` is set.
pub struct Rec {
    pub qname: String,
    pub seq: Vec<u8>,
    pub flags: u16,
    /// Bases an aligner removed from the front of `SEQ` (a `<n>H` CIGAR operation).
    pub hard_clip: u32,
}

pub fn rec(qname: &str, seq: &[u8], flags: u16) -> Rec {
    Rec {
        qname: qname.to_string(),
        seq: seq.to_vec(),
        flags,
        hard_clip: 0,
    }
}

/// Write a BAM whose header names one contig (`chrA`, 2000 bases), so a hard-clipped record can
/// be placed on it.
pub fn write_bam(dir: &Path, name: &str, recs: &[Rec]) -> PathBuf {
    let path = dir.join(name);
    let mut header = bam::Header::new();
    let mut sq = bam::header::HeaderRecord::new(b"SQ");
    sq.push_tag(b"SN", "chrA");
    sq.push_tag(b"LN", 2000);
    header.push_record(&sq);
    let mut w = bam::Writer::from_path(&path, &header, bam::Format::Bam).unwrap();
    for r in recs {
        let mut rec = bam::Record::new();
        let q = vec![37u8; r.seq.len()];
        if r.hard_clip > 0 {
            let cigar = bam::record::CigarString(vec![
                bam::record::Cigar::HardClip(r.hard_clip),
                bam::record::Cigar::Match(r.seq.len() as u32),
            ]);
            rec.set(r.qname.as_bytes(), Some(&cigar), &r.seq, &q);
            rec.set_tid(0);
            rec.set_pos(0);
        } else {
            rec.set(r.qname.as_bytes(), None, &r.seq, &q);
            rec.set_tid(-1);
            rec.set_pos(-1);
        }
        rec.set_mtid(-1);
        rec.set_mpos(-1);
        rec.set_flags(r.flags);
        w.write(&rec).unwrap();
    }
    drop(w);
    path
}

/// One row of a diagnostic run's novel-runs TSV.
pub struct NovelRow<'a> {
    pub ga: &'a str,
    pub gb: &'a str,
    pub contig: usize,
    pub role: &'a str,
    pub filter: &'a str,
    pub offset: usize,
    pub seq: &'a str,
    pub n_kmers: usize,
}

pub fn write_novel(path: &Path, rows: &[NovelRow]) {
    let mut text = String::from(
        "sample_id\tgene_a\tgene_b\tcontig\trole\tcontig_filter\toffset\tn_kmers\tseq\n",
    );
    for r in rows {
        text.push_str(&format!(
            "DX\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
            r.ga, r.gb, r.contig, r.role, r.filter, r.offset, r.n_kmers, r.seq
        ));
    }
    std::fs::write(path, text).unwrap();
}

/// One row of the junction calls TSV (only the columns the genotyper reads carry real values).
pub struct JxRow<'a> {
    pub ga: &'a str,
    pub gb: &'a str,
    pub contig: usize,
    pub offset: usize,
    pub interval: &'a str,
    pub chrom_a: &'a str,
    pub bp_a: &'a str,
    pub chrom_b: &'a str,
    pub bp_b: &'a str,
}

pub fn write_junctions(path: &Path, rows: &[JxRow], with_interval_column: bool) {
    let mut text = String::from(
        "sample_id\tgene_a\tgene_b\tchrom_a\tbreakpoint_a\tchrom_b\tbreakpoint_b\tcontig_idx\tjunction_offset",
    );
    if with_interval_column {
        text.push_str("\tjunction_interval");
    }
    text.push('\n');
    for r in rows {
        text.push_str(&format!(
            "DX\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            r.ga, r.gb, r.chrom_a, r.bp_a, r.chrom_b, r.bp_b, r.contig, r.offset
        ));
        if with_interval_column {
            text.push_str(&format!("\t{}", r.interval));
        }
        text.push('\n');
    }
    std::fs::write(path, text).unwrap();
}

/// Gene A on `chrA` and gene B on `chrB`, 2000 bases each, with a clean break at [`BP`]: neither
/// gene's two bases around the breakpoint equal the other's.
pub struct Pair {
    pub dir: PathBuf,
    pub a: Vec<u8>,
    pub b: Vec<u8>,
    pub fasta: PathBuf,
    pub novel: PathBuf,
    pub junctions: PathBuf,
}

impl Pair {
    /// The fused allele around the junction: 100 bases of gene A ending at the breakpoint and
    /// 100 of gene B from it (the junction is at offset 100).
    pub fn fused(&self) -> Vec<u8> {
        [&self.a[BP - 100..BP], &self.b[BP..BP + 100]].concat()
    }
}

/// The run of genome-novel windows a junction at fused offset 100 leaves: the 22 windows that
/// cover both bases next to the junction, as one 44-base run starting at fused offset 78.
pub fn junction_run(fused: &[u8]) -> (usize, String, usize) {
    (
        78,
        String::from_utf8(fused[78..122].to_vec()).unwrap(),
        44 - K + 1,
    )
}

pub fn build_pair(dir: &Path) -> Pair {
    build_pair_with(dir, |_, _| {})
}

/// Like [`build_pair`], letting `tweak` edit the two chromosomes before they are written.
pub fn build_pair_with(dir: &Path, tweak: impl FnOnce(&mut Vec<u8>, &mut Vec<u8>)) -> Pair {
    let mut a = pseudo(2000, 7);
    let mut b = pseudo(2000, 8);
    b[BP] = other(a[BP]);
    b[BP - 1] = other(a[BP - 1]);
    tweak(&mut a, &mut b);
    let fasta = write_fasta(dir, "ref.fa", &[("chrA", &a), ("chrB", &b)]);
    let fused = [&a[BP - 100..BP], &b[BP..BP + 100]].concat();
    let (offset, seq, n_kmers) = junction_run(&fused);
    let novel = dir.join("dx.novel.tsv");
    write_novel(
        &novel,
        &[NovelRow {
            ga: "GENEA",
            gb: "GENEB",
            contig: 0,
            role: "junction",
            filter: "PASS",
            offset,
            seq: &seq,
            n_kmers,
        }],
    );
    let junctions = dir.join("dx.junctions.tsv");
    write_junctions(
        &junctions,
        &[JxRow {
            ga: "GENEA",
            gb: "GENEB",
            contig: 0,
            offset: 100,
            interval: "99-100",
            chrom_a: "chrA",
            bp_a: "1000",
            chrom_b: "chrB",
            bp_b: "1000",
        }],
        true,
    );
    Pair {
        dir: dir.to_path_buf(),
        a,
        b,
        fasta,
        novel,
        junctions,
    }
}

/// Parse a results TSV: the `#` comment lines, the column names and the data rows as maps.
pub fn read_tsv(path: &Path) -> (Vec<String>, Vec<std::collections::HashMap<String, String>>) {
    let text = std::fs::read_to_string(path).unwrap();
    let comments: Vec<String> = text
        .lines()
        .filter(|l| l.starts_with('#'))
        .map(str::to_string)
        .collect();
    let mut body = text.lines().filter(|l| !l.starts_with('#'));
    let head: Vec<&str> = body.next().unwrap().split('\t').collect();
    let rows = body
        .map(|l| {
            head.iter()
                .zip(l.split('\t'))
                .map(|(h, v)| (h.to_string(), v.to_string()))
                .collect()
        })
        .collect();
    (comments, rows)
}
