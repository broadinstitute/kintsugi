//! Shared fixtures for the command tests: tiny genomes, GTF/FASTA/FAI files, fusion indexes and
//! BAMs built in a temporary directory, plus reference implementations of canonical k-mers.
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use clap::Parser;
use rust_htslib::bam::{self, header::HeaderRecord, record::Aux, record::CigarString, Read};

/// A deterministic pseudo-random DNA string of length `n`.
pub fn dna(seed: u64, n: usize) -> String {
    let mut x = seed.wrapping_mul(0x9E3779B97F4A7C15) | 1;
    (0..n)
        .map(|_| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            b"ACGT"[(x & 3) as usize] as char
        })
        .collect()
}

pub fn revcomp(s: &str) -> String {
    s.bytes()
        .rev()
        .map(|b| match b {
            b'A' => 'T',
            b'C' => 'G',
            b'G' => 'C',
            _ => 'A',
        })
        .collect()
}

/// The lexicographically smaller of a k-mer and its reverse complement.
pub fn canonical(s: &str) -> String {
    let rc = revcomp(s);
    if rc.as_str() < s {
        rc
    } else {
        s.to_string()
    }
}

/// Canonical k-mers of `seq` with the 0-based start of their first forward occurrence.
pub fn first_occurrences(seq: &str, k: usize) -> BTreeMap<String, usize> {
    let mut out = BTreeMap::new();
    for i in 0..(seq.len() + 1).saturating_sub(k) {
        out.entry(canonical(&seq[i..i + k])).or_insert(i);
    }
    out
}

/// The signed 64-bit hash the index stores for a canonical k-mer (A=0 C=1 G=2 T=3, leftmost base
/// in the high bits).
pub fn hash_of(canon: &str) -> i64 {
    canon.bytes().fold(0u64, |h, b| {
        (h << 2)
            | match b {
                b'A' => 0,
                b'C' => 1,
                b'G' => 2,
                _ => 3,
            }
    }) as i64
}

pub fn parse<T: Parser>(args: &[&str]) -> T {
    let mut v = vec!["kintsugi"];
    v.extend_from_slice(args);
    T::parse_from(v)
}

pub fn s(p: &Path) -> &str {
    p.to_str().unwrap()
}

/// Write a FASTA with one line per contig and its `.fai`.
pub fn write_fasta(path: &Path, contigs: &[(&str, &str)]) {
    let mut fa = String::new();
    let mut fai = String::new();
    for (name, seq) in contigs {
        fa.push_str(&format!(">{name}\n"));
        let offset = fa.len();
        fa.push_str(seq);
        fa.push('\n');
        fai.push_str(&format!(
            "{name}\t{len}\t{offset}\t{len}\t{w}\n",
            len = seq.len(),
            w = seq.len() + 1
        ));
    }
    std::fs::write(path, fa).unwrap();
    std::fs::write(format!("{}.fai", path.display()), fai).unwrap();
}

/// A GTF with one `gene` line per `(contig, name, start_1based, end_1based)`.
pub fn write_gtf(path: &Path, genes: &[(&str, &str, usize, usize)]) {
    let mut t = String::new();
    for (c, n, a, b) in genes {
        t.push_str(&format!(
            "{c}\tt\tgene\t{a}\t{b}\t.\t+\t.\tgene_name \"{n}\";\n"
        ));
    }
    std::fs::write(path, t).unwrap();
}

/// Build a fusion index at `k` from a FASTA and GTF.
pub fn build_index(dir: &Path, fasta: &Path, gtf: &Path, k: u8) -> PathBuf {
    let out = dir.join("idx.duckdb");
    let args: crate::cli::BuildFusionIndexArgs = parse(&[
        "--gene-annotation",
        s(gtf),
        "--fasta",
        s(fasta),
        "--kmer-size",
        &k.to_string(),
        "--min-gene-kmers",
        "1",
        "--output",
        s(&out),
    ]);
    crate::build_fusion_index::build_fusion_index(&args).unwrap();
    out
}

/// One BAM record to write.
pub struct Rec<'a> {
    pub qname: &'a str,
    pub flags: u16,
    pub tid: i32,
    pub pos: i64,
    pub mapq: u8,
    pub seq: &'a str,
    pub fx: Option<&'a str>,
}

impl<'a> Rec<'a> {
    pub fn mapped(qname: &'a str, pos: i64, seq: &'a str) -> Self {
        Rec {
            qname,
            flags: 0,
            tid: 0,
            pos,
            mapq: 60,
            seq,
            fx: None,
        }
    }
    pub fn unmapped(qname: &'a str, seq: &'a str) -> Self {
        Rec {
            qname,
            flags: 4,
            tid: -1,
            pos: -1,
            mapq: 0,
            seq,
            fx: None,
        }
    }
}

/// Header text with one `@SQ` per contig and, when given, one `@RG` with that `SM`.
pub fn header(contigs: &[(&str, usize)], sm: Option<&str>) -> bam::Header {
    let mut h = bam::Header::new();
    let mut hd = HeaderRecord::new(b"HD");
    hd.push_tag(b"VN", "1.6").push_tag(b"SO", "coordinate");
    h.push_record(&hd);
    for (n, l) in contigs {
        let mut sq = HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", *n).push_tag(b"LN", *l);
        h.push_record(&sq);
    }
    if let Some(sm) = sm {
        let mut rg = HeaderRecord::new(b"RG");
        rg.push_tag(b"ID", "rg1").push_tag(b"SM", sm);
        h.push_record(&rg);
    }
    h
}

/// Write records (in the order given: keep them coordinate-sorted) to a BAM.
pub fn write_bam(path: &Path, header: &bam::Header, recs: &[Rec]) {
    let mut w = bam::Writer::from_path(path, header, bam::Format::Bam).unwrap();
    for r in recs {
        let mut rec = bam::Record::new();
        let qual = vec![30u8; r.seq.len()];
        let cigar = CigarString(vec![bam::record::Cigar::Match(r.seq.len() as u32)]);
        if r.flags & 4 != 0 {
            rec.set(r.qname.as_bytes(), None, r.seq.as_bytes(), &qual);
        } else {
            rec.set(r.qname.as_bytes(), Some(&cigar), r.seq.as_bytes(), &qual);
        }
        rec.set_flags(r.flags);
        rec.set_tid(r.tid);
        rec.set_pos(r.pos);
        rec.set_mapq(r.mapq);
        if let Some(fx) = r.fx {
            rec.push_aux(b"FX", Aux::String(fx)).unwrap();
        }
        w.write(&rec).unwrap();
    }
}

/// Every record of a BAM as (qname, flags, sequence).
pub fn read_bam(path: &Path) -> Vec<(String, u16, String)> {
    let mut r = bam::Reader::from_path(path).unwrap();
    r.records()
        .map(|x| {
            let x = x.unwrap();
            (
                String::from_utf8(x.qname().to_vec()).unwrap(),
                x.flags(),
                String::from_utf8(x.seq().as_bytes()).unwrap(),
            )
        })
        .collect()
}

/// Header text of a BAM.
pub fn header_text(path: &Path) -> String {
    let r = bam::Reader::from_path(path).unwrap();
    String::from_utf8(r.header().as_bytes().to_vec()).unwrap()
}

/// A two-gene genome on `chr1`: lead 100, GENEA 300, spacer 200, GENEB 300, tail 100. GENEA is
/// chr1:101-400 and GENEB chr1:601-900 (1-based).
pub struct Genome {
    pub dir: tempfile::TempDir,
    pub fasta: PathBuf,
    pub gtf: PathBuf,
    pub seq: String,
}

impl Genome {
    pub fn new() -> Self {
        let dir = tempfile::tempdir().unwrap();
        let seq = format!(
            "{}{}{}{}{}",
            dna(101, 100),
            dna(102, 300),
            dna(103, 200),
            dna(104, 300),
            dna(105, 100)
        );
        let fasta = dir.path().join("ref.fa");
        write_fasta(&fasta, &[("chr1", &seq)]);
        let gtf = dir.path().join("genes.gtf");
        write_gtf(
            &gtf,
            &[("chr1", "GENEA", 101, 400), ("chr1", "GENEB", 601, 900)],
        );
        Genome {
            dir,
            fasta,
            gtf,
            seq,
        }
    }
    /// 0-based slice of the genome.
    pub fn at(&self, from: usize, to: usize) -> String {
        self.seq[from..to].to_string()
    }
    pub fn index(&self, k: u8) -> PathBuf {
        build_index(self.dir.path(), &self.fasta, &self.gtf, k)
    }
    pub fn path(&self, name: &str) -> PathBuf {
        self.dir.path().join(name)
    }
}

/// FNV-1a over the bytes, 64-bit, as lower-case hex of its low 32 bits.
pub fn fnv_low8(bytes: &[u8]) -> String {
    let mut h: u64 = 0xcbf29ce484222325;
    for &b in bytes {
        h ^= b as u64;
        h = h.wrapping_mul(0x100000001b3);
    }
    format!("{:08x}", h as u32)
}
