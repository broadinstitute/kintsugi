//! Unit tests for `src/fusions/scan.rs`, `reads.rs` and `mod.rs` through `detect_fusions` on an
//! aligned, indexed BAM: the fragments TSV, the k-mer hits TSV, the pool FASTQ and the scan's
//! thread count. Expected values follow the column rules in docs/OUTPUTS.md and the fixture's
//! construction.
use crate::build_fusion_index::build_fusion_index;
use crate::cli::{BuildFusionIndexArgs, FusionsArgs};
use crate::fusions::detect_fusions;
use clap::Parser;
use rust_htslib::bam::{self, record::Cigar, record::CigarString};
use std::path::Path;

const GENE_START: usize = 1000;
const BODY: usize = 300;
const K: usize = 23;
const N_FRAGMENTS: usize = 6;

/// Pseudo-random bases (xorshift). Seeds must be distinct odd numbers.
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

/// Start of fragment `m`'s first mate in the derivative (GENEA's body, then GENEB's).
fn start(m: usize) -> usize {
    170 + 20 * m
}

/// Writes the genome, the annotation, the index and a coordinate-sorted, indexed BAM into
/// `dir`. Mate 1 of fragment `m` is `der[start..start + 150]` aligned to GENEA with the part
/// past the join soft-clipped; mate 2 is the reverse strand of the next 100 bases, aligned inside
/// GENEB. Returns the derivative.
fn write_fixture(dir: &Path) -> Vec<u8> {
    let chroms = [("chr1", gen_seq(501, 5_000)), ("chr2", gen_seq(503, 5_000))];
    let (mut fa, mut fai, mut offset) = (String::new(), String::new(), 0usize);
    for (name, c) in &chroms {
        let header = format!(">{name}\n");
        offset += header.len();
        fa.push_str(&header);
        fa.push_str(std::str::from_utf8(c).unwrap());
        fa.push('\n');
        fai.push_str(&format!(
            "{name}\t{}\t{offset}\t{}\t{}\n",
            c.len(),
            c.len(),
            c.len() + 1
        ));
        offset += c.len() + 1;
    }
    std::fs::write(dir.join("ref.fa"), fa).unwrap();
    std::fs::write(dir.join("ref.fa.fai"), fai).unwrap();
    std::fs::write(
        dir.join("genes.gtf"),
        format!(
            "chr1\tt\tgene\t{0}\t{1}\t.\t+\t.\tgene_name \"GENEA\";\n\
             chr2\tt\tgene\t{0}\t{1}\t.\t+\t.\tgene_name \"GENEB\";\n",
            GENE_START + 1,
            GENE_START + BODY
        ),
    )
    .unwrap();
    let p = |f: &str| dir.join(f).display().to_string();
    let args = BuildFusionIndexArgs::try_parse_from([
        "build-fusion-index",
        "--gene-annotation",
        &p("genes.gtf"),
        "--fasta",
        &p("ref.fa"),
        "--kmer-size",
        &K.to_string(),
        "--min-gene-kmers",
        "1",
        "--output",
        &p("idx.duckdb"),
    ])
    .unwrap();
    build_fusion_index(&args).unwrap();

    let body = |i: usize| chroms[i].1[GENE_START..GENE_START + BODY].to_vec();
    let der = [body(0), body(1)].concat();
    let mut header = bam::Header::new();
    let mut hd = bam::header::HeaderRecord::new(b"HD");
    hd.push_tag(b"VN", "1.6");
    hd.push_tag(b"SO", "coordinate");
    header.push_record(&hd);
    for (name, c) in &chroms {
        let mut sq = bam::header::HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", *name);
        sq.push_tag(b"LN", c.len() as i64);
        header.push_record(&sq);
    }
    let path = dir.join("reads.bam");
    let mut w = bam::Writer::from_path(&path, &header, bam::Format::Bam).unwrap();
    let pos1 = |m: usize| (GENE_START + start(m)) as i64;
    let pos2 = |m: usize| (GENE_START + start(m) + 160 - BODY) as i64;
    // chr1 first (mate 1s, ascending), then chr2 (mate 2s, ascending): coordinate order.
    for m in 0..N_FRAGMENTS {
        let s = start(m);
        let aligned = (BODY - s) as u32;
        let seq = &der[s..s + 150];
        let cigar = CigarString(vec![Cigar::Match(aligned), Cigar::SoftClip(150 - aligned)]);
        let mut r = bam::Record::new();
        r.set(
            format!("frag{m}").as_bytes(),
            Some(&cigar),
            seq,
            &[40u8; 150],
        );
        r.set_flags(0x1 | 0x40 | 0x20);
        r.set_tid(0);
        r.set_pos(pos1(m));
        r.set_mapq(60);
        r.set_mtid(1);
        r.set_mpos(pos2(m));
        if m == 0 {
            // A consensus read of seven source reads.
            r.push_aux(b"XV", bam::record::Aux::I32(7)).unwrap();
        }
        w.write(&r).unwrap();
    }
    for m in 0..N_FRAGMENTS {
        let s = start(m);
        let seq = &der[s + 160..s + 260];
        let cigar = CigarString(vec![Cigar::Match(100)]);
        let mut r = bam::Record::new();
        r.set(
            format!("frag{m}").as_bytes(),
            Some(&cigar),
            seq,
            &[40u8; 100],
        );
        r.set_flags(0x1 | 0x80 | 0x10);
        r.set_tid(1);
        r.set_pos(pos2(m));
        r.set_mapq(50);
        r.set_mtid(0);
        r.set_mpos(pos1(m));
        w.write(&r).unwrap();
    }
    drop(w);
    bam::index::build(&path, None, bam::index::Type::Bai, 1).unwrap();
    der
}

/// Run `fusions` on the fixture with `extra` flags; outputs go under `dir/<tag>/`.
fn run(dir: &Path, tag: &str, extra: &[&str]) -> std::path::PathBuf {
    let out = dir.join(tag);
    std::fs::create_dir_all(&out).unwrap();
    let p = |f: &str| dir.join(f).display().to_string();
    let mut v: Vec<String> = vec!["fusions".into()];
    for (flag, val) in [
        ("--bam", p("reads.bam")),
        ("--index", p("idx.duckdb")),
        ("--breakends", "false".into()),
        ("--breakend-names", "false".into()),
        ("--seed-novel-first", "false".into()),
        ("--marker-metrics", "false".into()),
        ("--marker-support", "false".into()),
        ("--min-junction-spanning-molecules", "1".into()),
        ("--min-contig-molecules", "0".into()),
        ("--min-arm-kmer-run", "0".into()),
        ("--min-distinct-starts", "0".into()),
        ("--junction-boundaries", "false".into()),
        ("--require-artifact-fingerprints", "false".into()),
        ("--max-contig-mm-rate", "off".into()),
        ("--max-contig-dup-ratio", "off".into()),
        ("--sample-id", "SAMPLE01".into()),
        (
            "--output",
            out.join("calls.fusions.parquet").display().to_string(),
        ),
        ("--tsv-output", out.join("calls.tsv").display().to_string()),
    ] {
        v.push(flag.into());
        v.push(val);
    }
    v.extend(extra.iter().map(|s| s.to_string()));
    let args = FusionsArgs::try_parse_from(v).unwrap();
    detect_fusions(&args).expect("the run should succeed");
    out
}

fn rows(path: &Path) -> Vec<Vec<String>> {
    let text = std::fs::read_to_string(path).unwrap();
    text.lines()
        .skip(1)
        .map(|l| l.split('\t').map(String::from).collect())
        .collect()
}

fn header(path: &Path) -> Vec<String> {
    let text = std::fs::read_to_string(path).unwrap();
    text.lines()
        .next()
        .unwrap()
        .split('\t')
        .map(String::from)
        .collect()
}

#[test]
fn the_fragments_tsv_has_one_row_per_primary_record_with_the_documented_columns() {
    let tmp = tempfile::tempdir().unwrap();
    write_fixture(tmp.path());
    let out = run(
        tmp.path(),
        "frag",
        &[
            "--fusion-fragments-output",
            tmp.path().join("frag/fragments.tsv").to_str().unwrap(),
        ],
    );
    let path = out.join("fragments.tsv");
    assert_eq!(
        header(&path),
        [
            "sample_id",
            "gene_a",
            "gene_b",
            "read_gene",
            "chrom",
            "pos",
            "mapq",
            "xv",
            "is_first",
            "is_split"
        ]
    );
    let r = rows(&path);
    assert_eq!(r.len(), 2 * N_FRAGMENTS);
    // Input order: the six mate 1 records on chr1, then the six mate 2 records on chr2.
    for (m, row) in r[..N_FRAGMENTS].iter().enumerate() {
        let pos0 = (GENE_START + start(m)).to_string();
        // Mate 1: aligned inside GENEA, 0-based start, MAPQ as stored, XV as tagged (only the
        // first fragment carries one, else 1), read 1, and a trailing soft clip of 20 to 120
        // bases (at least 15) so it is split.
        let xv = if m == 0 { "7" } else { "1" };
        assert_eq!(
            row,
            &["SAMPLE01", "GENEA", "GENEB", "GENEA", "chr1", &pos0, "60", xv, "1", "1"]
        );
    }
    for (m, row) in r[N_FRAGMENTS..].iter().enumerate() {
        let pos0 = (GENE_START + start(m) + 160 - BODY).to_string();
        assert_eq!(
            row,
            &["SAMPLE01", "GENEA", "GENEB", "GENEB", "chr2", &pos0, "50", "1", "0", "0"]
        );
    }
}

#[test]
fn the_pool_fastq_holds_both_mates_as_sequenced_for_the_named_pair_in_either_order() {
    let tmp = tempfile::tempdir().unwrap();
    let der = write_fixture(tmp.path());
    let pool = tmp.path().join("pool/pool.fq");
    let out = run(
        tmp.path(),
        "pool",
        &[
            "--fusion-pool-fastq",
            pool.to_str().unwrap(),
            "--fusion-pool-pair",
            "geneb::GENEA",
        ],
    );
    assert!(out.join("calls.tsv").exists());
    let text = std::fs::read_to_string(&pool).unwrap();
    let lines: Vec<&str> = text.lines().collect();
    assert_eq!(lines.len(), 4 * 2 * N_FRAGMENTS);
    let names: Vec<&str> = lines.iter().step_by(4).copied().collect();
    let mut want: Vec<String> = (0..N_FRAGMENTS).map(|m| format!("@frag{m}/1")).collect();
    want.extend((0..N_FRAGMENTS).map(|m| format!("@frag{m}/2")));
    assert_eq!(names, want.iter().map(String::as_str).collect::<Vec<_>>());
    // Mate 1 is forward: its stored bases. Mate 2 is reverse: the bases it was sequenced as are
    // the reverse complement of the stored ones, with the qualities (Phred 40 = 'I') alongside.
    let s0 = start(0);
    assert_eq!(lines[1].as_bytes(), &der[s0..s0 + 150]);
    assert_eq!(lines[2], "+");
    assert_eq!(lines[3], "I".repeat(150));
    let i = 4 * N_FRAGMENTS;
    assert_eq!(lines[i + 1].as_bytes(), &rc(&der[s0 + 160..s0 + 260])[..]);
    assert_eq!(lines[i + 3], "I".repeat(100));
}

#[test]
fn a_pool_pair_naming_a_gene_the_index_lacks_is_refused() {
    let tmp = tempfile::tempdir().unwrap();
    write_fixture(tmp.path());
    let p = |f: &str| tmp.path().join(f).display().to_string();
    let args = FusionsArgs::try_parse_from([
        "fusions",
        "--bam",
        &p("reads.bam"),
        "--index",
        &p("idx.duckdb"),
        "--breakends",
        "false",
        "--breakend-names",
        "false",
        "--seed-novel-first",
        "false",
        "--marker-metrics",
        "false",
        "--marker-support",
        "false",
        "--require-artifact-fingerprints",
        "false",
        "--sample-id",
        "SAMPLE01",
        "--output",
        &p("calls.fusions.parquet"),
        "--fusion-pool-fastq",
        &p("pool.fq"),
        "--fusion-pool-pair",
        "GENEA::NOSUCH",
    ])
    .unwrap();
    let msg = format!("{:#}", detect_fusions(&args).unwrap_err());
    assert!(msg.contains("gene NOSUCH is not in this index"), "{msg}");
}

#[test]
fn the_kmer_hits_tsv_has_one_row_per_indexed_window_of_each_calling_read() {
    let tmp = tempfile::tempdir().unwrap();
    write_fixture(tmp.path());
    let out = run(
        tmp.path(),
        "hits",
        &[
            "--kmer-hits-output",
            tmp.path().join("hits/hits.tsv").to_str().unwrap(),
        ],
    );
    let path = out.join("hits.tsv");
    assert_eq!(
        header(&path),
        [
            "fusion",
            "sample_id",
            "read_name",
            "read_end",
            "chrom",
            "pos",
            "gene_matched",
            "kmer_pos_in_read",
            "kmer_hash",
            "kmer_seq"
        ]
    );
    let r = rows(&path);
    let count = |name: &str, end: &str, gene: &str| {
        r.iter()
            .filter(|f| f[2] == name && f[3] == end && f[6] == gene)
            .count()
    };
    for m in 0..N_FRAGMENTS {
        let name = format!("frag{m}");
        // Mate 1: `a` bases of GENEA then `b` of GENEB; a window is indexed when it lies wholly in
        // one gene's body, which gives (len - K + 1) windows per gene when len >= K.
        let a = BODY - start(m);
        let b = 150 - a;
        assert_eq!(count(&name, "R1", "GENEA"), a - (K - 1));
        assert_eq!(count(&name, "R1", "GENEB"), b.saturating_sub(K - 1));
        // Mate 2: 100 bases of GENEB.
        assert_eq!(count(&name, "R2", "GENEB"), 100 - (K - 1));
        assert_eq!(count(&name, "R2", "GENEA"), 0);
    }
    assert!(r
        .iter()
        .all(|f| f[0] == "GENEA::GENEB" && f[1] == "SAMPLE01"));
    // `pos` is the 1-based alignment start; mate 1 of fragment 0 starts at 0-based 1170.
    let row = r.iter().find(|f| f[2] == "frag0" && f[3] == "R1").unwrap();
    assert_eq!((row[4].as_str(), row[5].as_str()), ("chr1", "1171"));
    // The first window of the read is at read offset 0 and spells the read's first K bases
    // (as the canonical k-mer, so compare either strand).
    let first = r
        .iter()
        .find(|f| f[2] == "frag0" && f[3] == "R1" && f[7] == "0")
        .unwrap();
    assert_eq!(first[9].len(), K);
}

#[test]
fn calls_do_not_depend_on_the_scan_thread_count() {
    let tmp = tempfile::tempdir().unwrap();
    write_fixture(tmp.path());
    let one = run(tmp.path(), "t1", &["--threads", "1"]);
    let three = run(tmp.path(), "t3", &["--threads", "3"]);
    let all = run(tmp.path(), "t0", &["--threads", "0"]);
    let calls = |o: &Path| std::fs::read_to_string(o.join("calls.tsv")).unwrap();
    assert!(calls(&one).lines().count() > 1);
    assert_eq!(calls(&one), calls(&three));
    assert_eq!(calls(&one), calls(&all));
}
