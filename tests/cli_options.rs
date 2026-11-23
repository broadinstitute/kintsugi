//! Every cheap subcommand run through the binary with each of its options set to a non-default
//! value, asserting the effect the option's `--help` describes: output content, exit status or an
//! error-message fragment. `tests/unit/options/` covers how the options parse; this file covers
//! what the commands then do with them.

#[allow(dead_code)]
mod common;
use common::run_kintsugi;

use std::collections::HashSet;
use std::path::{Path, PathBuf};
use tempfile::TempDir;

// ─── fixtures ──────────────────────────────────────────────────────────────────────────────────

/// `n` pseudo-random bases, each a hash of (seed, position): unlike a shift-register stream,
/// two seeds never share a stretch of sequence, so every k-mer is unique unless a test copies one.
fn gen_seq(seed: u64, n: usize) -> String {
    (0..n as u64)
        .map(|i| {
            let mut z = seed
                .wrapping_mul(0x9E37_79B9_7F4A_7C15)
                .wrapping_add((i + 1).wrapping_mul(0xD1B5_4A32_D192_ED03));
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            z ^= z >> 31;
            b"ACGT"[(z >> 33 & 3) as usize] as char
        })
        .collect()
}

fn revcomp(s: &str) -> String {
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

/// The canonical (lexicographically smaller of forward and reverse complement) k-mers of `s`.
fn canonical_kmers(s: &str, k: usize) -> HashSet<String> {
    (0..=s.len() - k)
        .map(|i| {
            let f = s[i..i + k].to_string();
            let r = revcomp(&f);
            f.min(r)
        })
        .collect()
}

fn s(p: &Path) -> &str {
    p.to_str().unwrap()
}

/// What a command printed on stdout besides its own log lines. The binary's tracing subscriber
/// writes to stdout, so a TSV printed there is preceded and followed by timestamped log lines.
fn stdout(o: &std::process::Output) -> String {
    let text = String::from_utf8_lossy(&o.stdout);
    let is_log = |l: &str| {
        let b = l.as_bytes();
        b.len() > 20 && b[4] == b'-' && b[7] == b'-' && b[10] == b'T' && b[13] == b':'
    };
    text.lines()
        .filter(|l| !is_log(l))
        .map(|l| format!("{l}\n"))
        .collect()
}

/// Everything a run printed, stdout and stderr, log lines included.
fn log(o: &std::process::Output) -> String {
    format!(
        "{}{}",
        String::from_utf8_lossy(&o.stdout),
        String::from_utf8_lossy(&o.stderr)
    )
}

fn stderr(o: &std::process::Output) -> String {
    String::from_utf8_lossy(&o.stderr).into_owned()
}

fn ok(args: &[&str]) -> std::process::Output {
    let o = run_kintsugi(args);
    assert!(
        o.status.success(),
        "kintsugi {args:?} failed ({})\nstderr: {}",
        o.status,
        stderr(&o)
    );
    o
}

fn fails(args: &[&str]) -> String {
    let o = run_kintsugi(args);
    assert!(
        !o.status.success(),
        "kintsugi {args:?} succeeded:\n{}",
        stdout(&o)
    );
    stderr(&o)
}

/// chr1 = lead (100) + GENEA (300, chr1:101-400) + spacer (200) + GENEB (300, chr1:601-900) +
/// tail (100), as a FASTA with its `.fai`, a GTF naming the two genes, and (once built) an index.
struct Fx {
    dir: TempDir,
    fasta: PathBuf,
    gtf: PathBuf,
    index: PathBuf,
    genome: String,
}

/// The pieces a fixture is made of, each replaceable so a test can plant a repeat.
struct Parts {
    lead: String,
    gene_a: String,
    spacer: String,
    gene_b: String,
    tail: String,
}

impl Parts {
    fn basic() -> Parts {
        Parts {
            lead: gen_seq(1, 100),
            gene_a: gen_seq(2, 300),
            spacer: gen_seq(3, 200),
            gene_b: gen_seq(4, 300),
            tail: gen_seq(5, 100),
        }
    }
}

impl Fx {
    fn new(parts: Parts) -> Fx {
        let dir = TempDir::new().unwrap();
        let genome = format!(
            "{}{}{}{}{}",
            parts.lead, parts.gene_a, parts.spacer, parts.gene_b, parts.tail
        );
        let len = genome.len();
        let fasta = dir.path().join("ref.fa");
        std::fs::write(&fasta, format!(">chr1\n{genome}\n")).unwrap();
        std::fs::write(
            dir.path().join("ref.fa.fai"),
            format!("chr1\t{len}\t6\t{len}\t{}\n", len + 1),
        )
        .unwrap();
        let gtf = dir.path().join("genes.gtf");
        std::fs::write(
            &gtf,
            "chr1\tt\tgene\t101\t400\t.\t+\t.\tgene_name \"GENEA\";\n\
             chr1\tt\tgene\t601\t900\t.\t+\t.\tgene_name \"GENEB\";\n",
        )
        .unwrap();
        let index = dir.path().join("idx.duckdb");
        Fx {
            dir,
            fasta,
            gtf,
            index,
            genome,
        }
    }

    fn basic() -> Fx {
        Fx::new(Parts::basic())
    }

    fn path(&self, name: &str) -> PathBuf {
        self.dir.path().join(name)
    }

    /// Build the index at `self.index` with `extra` options.
    fn build(&self, extra: &[&str]) -> std::process::Output {
        let mut args = vec![
            "build-fusion-index",
            "--gene-annotation",
            s(&self.gtf),
            "--fasta",
            s(&self.fasta),
            "--output",
            s(&self.index),
        ];
        args.extend_from_slice(extra);
        run_kintsugi(&args)
    }

    fn built(parts: Parts) -> Fx {
        let fx = Fx::new(parts);
        ok_out(&fx.build(&[]));
        fx
    }
}

fn ok_out(o: &std::process::Output) {
    assert!(o.status.success(), "failed: {}", stderr(o));
}

// ─── lookup-kmer ───────────────────────────────────────────────────────────────────────────────

#[test]
fn lookup_kmer_names_the_gene_of_a_kmer_given_with_index_and_kmer() {
    let fx = Fx::built(Parts::basic());
    let kmer = &fx.genome[150..173];
    let o = ok(&["lookup-kmer", "--index", s(&fx.index), "--kmer", kmer]);
    let out = stdout(&o);
    assert!(out.contains(&format!("kmer\t{kmer}\n")), "{out}");
    assert!(out.contains("k\t23\n"), "{out}");
    assert!(out.contains("GENEA\t"), "{out}");
    assert!(!out.contains("GENEB"), "{out}");
}

#[test]
fn lookup_kmer_finds_the_reverse_complement_of_an_indexed_kmer() {
    let fx = Fx::built(Parts::basic());
    let kmer = revcomp(&fx.genome[650..673]);
    let out = stdout(&ok(&[
        "lookup-kmer",
        "--index",
        s(&fx.index),
        "--kmer",
        &kmer,
    ]));
    assert!(out.contains("GENEB\t"), "{out}");
}

#[test]
fn lookup_kmer_reports_a_dot_row_for_a_kmer_not_in_the_index() {
    let fx = Fx::built(Parts::basic());
    // The spacer lies outside both genes.
    let kmer = &fx.genome[450..473];
    let out = stdout(&ok(&[
        "lookup-kmer",
        "--index",
        s(&fx.index),
        "--kmer",
        kmer,
    ]));
    assert!(out.ends_with(".\t.\t.\n"), "{out}");
}

#[test]
fn lookup_kmer_takes_the_k_from_the_length_of_its_kmer_option() {
    let fx = Fx::built(Parts::basic());
    let kmer = &fx.genome[150..171];
    let e = fails(&["lookup-kmer", "--index", s(&fx.index), "--kmer", kmer]);
    assert!(e.contains("21") && e.contains("23"), "{e}");
}

#[test]
fn lookup_kmer_refuses_a_kmer_with_a_base_that_is_not_acgt() {
    let fx = Fx::built(Parts::basic());
    let e = fails(&[
        "lookup-kmer",
        "--index",
        s(&fx.index),
        "--kmer",
        "ACGTACGTACGTACGTACGTNCG",
    ]);
    assert!(e.contains("invalid base 'N'"), "{e}");
}

#[test]
fn lookup_kmer_refuses_a_kmer_longer_than_thirty_one() {
    let fx = Fx::built(Parts::basic());
    let long = "A".repeat(32);
    let e = fails(&["lookup-kmer", "--index", s(&fx.index), "--kmer", &long]);
    assert!(e.contains("k-mer length must be 1"), "{e}");
}

#[test]
fn lookup_kmer_refuses_an_index_that_does_not_exist() {
    let fx = Fx::basic();
    let e = fails(&[
        "lookup-kmer",
        "--index",
        s(&fx.path("missing.duckdb")),
        "--kmer",
        &fx.genome[150..173],
    ]);
    assert!(e.contains("missing.duckdb"), "{e}");
}

// ─── scan-read ─────────────────────────────────────────────────────────────────────────────────

#[test]
fn scan_read_reports_every_kmer_hit_of_a_read_with_its_offset_and_gene() {
    let fx = Fx::built(Parts::basic());
    // 30 bases of GENEA then 30 of GENEB, 60 - 23 + 1 = 38 windows; 8 cross the junction.
    let read = format!("{}{}", &fx.genome[150..180], &fx.genome[650..680]);
    let o = ok(&["scan-read", "--index", s(&fx.index), "--read", &read]);
    let out = stdout(&o);
    let rows: Vec<&str> = out.lines().skip(1).collect();
    assert_eq!(
        out.lines().next().unwrap(),
        "offset\tkmer\tgene\tchrom\tpos_0based"
    );
    let a_rows = rows.iter().filter(|r| r.contains("\tGENEA\t")).count();
    let b_rows = rows.iter().filter(|r| r.contains("\tGENEB\t")).count();
    assert_eq!((a_rows, b_rows), (8, 8));
    assert_eq!(rows.len(), 16);
    assert!(rows[0].starts_with("0\t"), "{}", rows[0]);
    assert!(
        stderr(&o).contains("scan complete: 16/38 k-mers matched (k=23)"),
        "{}",
        stderr(&o)
    );
}

#[test]
fn scan_read_kmer_size_selects_the_k_the_index_was_built_with() {
    let fx = Fx::new(Parts::basic());
    ok_out(&fx.build(&["--kmer-size", "21"]));
    let read = &fx.genome[150..200];
    let e = fails(&["scan-read", "--index", s(&fx.index), "--read", read]);
    assert!(e.contains("--kmer-size"), "{e}");
    let o = ok(&[
        "scan-read",
        "--index",
        s(&fx.index),
        "--read",
        read,
        "--kmer-size",
        "21",
    ]);
    assert!(stderr(&o).contains("(k=21)"), "{}", stderr(&o));
    assert_eq!(stdout(&o).lines().skip(1).count(), 30);
}

#[test]
fn scan_read_refuses_a_kmer_size_of_zero_and_one_above_thirty_one() {
    let fx = Fx::built(Parts::basic());
    for bad in ["0", "32"] {
        let e = fails(&[
            "scan-read",
            "--index",
            s(&fx.index),
            "--read",
            "ACGTACGTACGTACGTACGTACGTACGT",
            "--kmer-size",
            bad,
        ]);
        assert!(e.contains("--kmer-size must be 1"), "{bad}: {e}");
    }
}

// ─── shared-kmers ──────────────────────────────────────────────────────────────────────────────

/// GENEA and GENEB share 60 bases (GENEA[100..160] = GENEB[100..160]) when `snv` is None; when
/// it is `Some(i)`, GENEB's copy differs from GENEA's at offset `i` of the copy by one base.
fn shared_parts(snv: Option<usize>) -> Parts {
    let mut p = Parts::basic();
    let mut copy = p.gene_a[100..160].to_string();
    if let Some(i) = snv {
        let b = if &copy[i..i + 1] == "A" { "C" } else { "A" };
        copy.replace_range(i..i + 1, b);
    }
    p.gene_b.replace_range(100..160, &copy);
    // The bases just outside the copy differ, so the shared stretch is exactly the 60 bases.
    for i in [99usize, 160] {
        if p.gene_a[i..i + 1] == p.gene_b[i..i + 1] {
            let other = if &p.gene_a[i..i + 1] == "A" { "C" } else { "A" };
            p.gene_b.replace_range(i..i + 1, other);
        }
    }
    p
}

fn shared_args<'a>(fx: &'a Fx, extra: &[&'a str]) -> Vec<&'a str> {
    let mut v = vec![
        "shared-kmers",
        "--gene-annotation",
        s(&fx.gtf),
        "--fasta",
        s(&fx.fasta),
        "--gene-a",
        "GENEA",
        "--gene-b",
        "GENEB",
    ];
    v.extend_from_slice(extra);
    v
}

#[test]
fn shared_kmers_lists_the_exact_kmers_two_genes_share_on_stdout() {
    let fx = Fx::new(shared_parts(None));
    let out = stdout(&ok(&shared_args(&fx, &[])));
    let mut lines = out.lines();
    assert_eq!(
        lines.next().unwrap(),
        "kmer_seq_a\tchrom_a\tpos_a\tkmer_seq_b\tchrom_b\tpos_b\tab_dist"
    );
    let a = canonical_kmers(&fx.genome[100..400], 23);
    let b = canonical_kmers(&fx.genome[600..900], 23);
    let expect = a.intersection(&b).count();
    assert_eq!(expect, 38);
    let rows: Vec<Vec<&str>> = lines.map(|l| l.split('\t').collect()).collect();
    assert_eq!(rows.len(), expect);
    assert!(rows.iter().all(|r| r[6] == "0" && r[0] == r[3]));
}

#[test]
fn shared_kmers_kmer_size_changes_the_window_length_of_the_shared_set() {
    let fx = Fx::new(shared_parts(None));
    let out = stdout(&ok(&shared_args(&fx, &["--kmer-size", "31"])));
    let rows: Vec<&str> = out.lines().skip(1).collect();
    assert_eq!(rows.len(), 60 - 31 + 1);
    assert!(rows
        .iter()
        .all(|r| r.split('\t').next().unwrap().len() == 31));
}

#[test]
fn shared_kmers_output_writes_a_file_and_leaves_stdout_empty() {
    let fx = Fx::new(shared_parts(None));
    let out_path = fx.path("shared.tsv");
    let o = ok(&shared_args(&fx, &["--output", s(&out_path)]));
    assert_eq!(stdout(&o), "");
    let text = std::fs::read_to_string(&out_path).unwrap();
    assert_eq!(text.lines().count(), 1 + 38);
}

#[test]
fn shared_kmers_edit_distance_adds_near_identical_kmer_pairs() {
    let fx = Fx::new(shared_parts(Some(30)));
    let exact = stdout(&ok(&shared_args(&fx, &[])));
    let near = stdout(&ok(&shared_args(&fx, &["--edit-distance", "1"])));
    let dist = |t: &str, d: &str| {
        t.lines()
            .skip(1)
            .filter(|l| l.split('\t').nth(6) == Some(d))
            .count()
    };
    // 38 windows in the 60-base copy; the 23 that cover the changed base (copy offset 30) differ
    // by one base. Two more windows, the one starting on the base just before the copy and the
    // one ending on the base just after it, hold one base outside the copy and 22 inside.
    assert_eq!(dist(&exact, "0"), 15);
    assert_eq!(dist(&exact, "1"), 0);
    assert_eq!(dist(&near, "0"), 15);
    assert_eq!(dist(&near, "1"), 23 + 2);
}

#[test]
fn shared_kmers_check_reference_adds_the_genome_wide_copy_counts() {
    let fx = Fx::new(shared_parts(None));
    let o = ok(&shared_args(&fx, &["--check-reference", "--threads", "2"]));
    let out = stdout(&o);
    let mut lines = out.lines();
    assert!(lines
        .next()
        .unwrap()
        .ends_with("\tab_dist\tref_copies_a\tref_copies_b"));
    let rows: Vec<Vec<&str>> = lines.map(|l| l.split('\t').collect()).collect();
    assert_eq!(rows.len(), 38);
    // Each shared k-mer is in GENEA's copy and in GENEB's copy: twice in the genome.
    assert!(rows.iter().all(|r| r[7] == "2" && r[8] == "2"), "{out}");
}

#[test]
fn shared_kmers_without_check_reference_has_no_copy_columns() {
    let fx = Fx::new(shared_parts(None));
    let out = stdout(&ok(&shared_args(&fx, &[])));
    assert!(!out.contains("ref_copies"));
    assert!(!out.contains("in_index"));
}

#[test]
fn shared_kmers_index_adds_whether_each_kmer_is_an_index_kmer() {
    let fx = Fx::built(shared_parts(None));
    let out = stdout(&ok(&shared_args(&fx, &["--index", s(&fx.index)])));
    let mut lines = out.lines();
    assert!(lines
        .next()
        .unwrap()
        .ends_with("\tab_dist\tin_index_a\tin_index_b"));
    let rows: Vec<Vec<&str>> = lines.map(|l| l.split('\t').collect()).collect();
    assert_eq!(rows.len(), 38);
    // Cross-gene deduplication removed every k-mer the two genes share from the index.
    assert!(
        rows.iter().all(|r| r[7] == "false" && r[8] == "false"),
        "{out}"
    );
}

#[test]
fn shared_kmers_refuses_a_gene_the_annotation_does_not_name() {
    let fx = Fx::new(shared_parts(None));
    let mut args = shared_args(&fx, &[]);
    let i = args.iter().position(|a| *a == "GENEB").unwrap();
    args[i] = "NOSUCH";
    let e = fails(&args);
    assert!(e.contains("gene 'NOSUCH' not found in annotation"), "{e}");
}

#[test]
fn shared_kmers_refuses_a_kmer_size_of_zero() {
    let fx = Fx::new(shared_parts(None));
    let e = fails(&shared_args(&fx, &["--kmer-size", "0"]));
    assert!(e.contains("kmer-size must be between 1 and 31"), "{e}");
}

// ─── filter-primary-contigs ────────────────────────────────────────────────────────────────────

/// A FASTA of five contigs: chr1 (130 bases), chrM (50), chr1_random (40), chrUn_x (40), chrX (70),
/// each on one line, and a GTF with one row on every contig.
fn contig_fixture() -> (TempDir, PathBuf, PathBuf) {
    let dir = TempDir::new().unwrap();
    let mut fa = String::new();
    for (name, seed, n) in [
        ("chr1", 21u64, 130usize),
        ("chrM", 22, 50),
        ("chr1_random", 23, 40),
        ("chrUn_x", 24, 40),
        ("chrX", 25, 70),
    ] {
        fa.push_str(&format!(">{name}\n{}\n", gen_seq(seed, n)));
    }
    let fasta = dir.path().join("all.fa");
    std::fs::write(&fasta, fa).unwrap();
    let mut gtf = String::from("#header line\n");
    for (name, gene) in [
        ("chr1", "G1"),
        ("chrM", "GM"),
        ("chr1_random", "GR"),
        ("chrUn_x", "GU"),
        ("chrX", "GX"),
    ] {
        gtf.push_str(&format!(
            "{name}\tt\tgene\t11\t40\t.\t+\t.\tgene_name \"{gene}\";\n"
        ));
    }
    let ann = dir.path().join("all.gtf");
    std::fs::write(&ann, gtf).unwrap();
    (dir, fasta, ann)
}

fn fasta_names(path: &Path) -> Vec<String> {
    std::fs::read_to_string(path)
        .unwrap()
        .lines()
        .filter_map(|l| l.strip_prefix('>').map(str::to_string))
        .collect()
}

#[test]
fn filter_primary_contigs_fasta_keeps_primary_contigs_at_sixty_bases_per_line_with_a_fai() {
    let (dir, fasta, _) = contig_fixture();
    let out = dir.path().join("primary.fa");
    ok(&[
        "filter-primary-contigs",
        "--fasta",
        s(&fasta),
        "--out-fasta",
        s(&out),
    ]);
    assert_eq!(fasta_names(&out), vec!["chr1", "chrM", "chrX"]);
    let text = std::fs::read_to_string(&out).unwrap();
    let chr1_lines: Vec<&str> = text.lines().skip(1).take(3).collect();
    // 130 bases wrap as 60 + 60 + 10.
    assert_eq!(
        chr1_lines.iter().map(|l| l.len()).collect::<Vec<_>>(),
        vec![60, 60, 10]
    );
    let fai = std::fs::read_to_string(dir.path().join("primary.fa.fai")).unwrap();
    let rows: Vec<Vec<&str>> = fai.lines().map(|l| l.split('\t').collect()).collect();
    assert_eq!(rows.len(), 3);
    assert_eq!(rows[0], vec!["chr1", "130", "6", "60", "61"]);
    assert_eq!(rows[1][..2], ["chrM", "50"]);
    assert_eq!(rows[2][..2], ["chrX", "70"]);
}

#[test]
fn filter_primary_contigs_annotation_drops_rows_on_other_contigs_and_keeps_the_header() {
    let (dir, _, ann) = contig_fixture();
    let out = dir.path().join("primary.gtf");
    ok(&[
        "filter-primary-contigs",
        "--annotation",
        s(&ann),
        "--out-annotation",
        s(&out),
    ]);
    let text = std::fs::read_to_string(&out).unwrap();
    let rows: Vec<&str> = text.lines().collect();
    assert_eq!(rows[0], "#header line");
    let contigs: Vec<&str> = rows[1..]
        .iter()
        .map(|l| l.split('\t').next().unwrap())
        .collect();
    assert_eq!(contigs, vec!["chr1", "chrM", "chrX"]);
}

#[test]
fn filter_primary_contigs_gzips_an_annotation_whose_output_name_ends_in_gz() {
    let (dir, _, ann) = contig_fixture();
    let gz_in = dir.path().join("all.gtf.gz");
    {
        use std::io::Write;
        let mut e = flate2::write::GzEncoder::new(
            std::fs::File::create(&gz_in).unwrap(),
            Default::default(),
        );
        e.write_all(&std::fs::read(&ann).unwrap()).unwrap();
        e.finish().unwrap();
    }
    let out = dir.path().join("primary.gtf.gz");
    ok(&[
        "filter-primary-contigs",
        "--annotation",
        s(&gz_in),
        "--out-annotation",
        s(&out),
    ]);
    let raw = std::fs::read(&out).unwrap();
    assert_eq!(&raw[..2], &[0x1f, 0x8b], "gzip magic");
    let mut text = String::new();
    std::io::Read::read_to_string(&mut flate2::read::MultiGzDecoder::new(&raw[..]), &mut text)
        .unwrap();
    assert_eq!(text.lines().count(), 1 + 3);
}

#[test]
fn filter_primary_contigs_does_both_inputs_in_one_run() {
    let (dir, fasta, ann) = contig_fixture();
    let (fa_out, ann_out) = (dir.path().join("p.fa"), dir.path().join("p.gtf"));
    ok(&[
        "filter-primary-contigs",
        "--fasta",
        s(&fasta),
        "--out-fasta",
        s(&fa_out),
        "--annotation",
        s(&ann),
        "--out-annotation",
        s(&ann_out),
    ]);
    assert_eq!(fasta_names(&fa_out).len(), 3);
    assert_eq!(
        std::fs::read_to_string(&ann_out).unwrap().lines().count(),
        4
    );
}

#[test]
fn filter_primary_contigs_with_no_option_has_nothing_to_do() {
    let e = fails(&["filter-primary-contigs"]);
    assert!(e.contains("nothing to do"), "{e}");
}

#[test]
fn filter_primary_contigs_refuses_a_gz_name_for_the_filtered_fasta() {
    let (dir, fasta, _) = contig_fixture();
    let e = fails(&[
        "filter-primary-contigs",
        "--fasta",
        s(&fasta),
        "--out-fasta",
        s(&dir.path().join("p.fa.gz")),
    ]);
    assert!(e.contains("ends in .gz"), "{e}");
}

#[test]
fn filter_primary_contigs_refuses_an_output_annotation_that_changes_the_format() {
    let (dir, _, ann) = contig_fixture();
    let e = fails(&[
        "filter-primary-contigs",
        "--annotation",
        s(&ann),
        "--out-annotation",
        s(&dir.path().join("p.txt")),
    ]);
    assert!(e.contains("give the output the input's extension"), "{e}");
}

#[test]
fn filter_primary_contigs_refuses_an_output_that_is_its_input() {
    let (_, fasta, _) = contig_fixture();
    let e = fails(&[
        "filter-primary-contigs",
        "--fasta",
        s(&fasta),
        "--out-fasta",
        s(&fasta),
    ]);
    assert!(e.contains("--out-fasta") || e.contains("--fasta"), "{e}");
}

// ─── build-reference-kmers and build-reference-positions ──────────────────────────────────────

/// The `meta` table of a DuckDB artifact as key/value pairs.
fn meta(path: &Path) -> std::collections::HashMap<String, String> {
    let conn = duckdb::Connection::open_with_flags(
        path,
        duckdb::Config::default()
            .access_mode(duckdb::AccessMode::ReadOnly)
            .unwrap(),
    )
    .unwrap();
    let mut st = conn.prepare("SELECT key, value FROM meta").unwrap();
    st.query_map([], |r| Ok((r.get::<_, String>(0)?, r.get::<_, String>(1)?)))
        .unwrap()
        .map(|r| r.unwrap())
        .collect()
}

fn count_rows(path: &Path, table: &str) -> i64 {
    let conn = duckdb::Connection::open_with_flags(
        path,
        duckdb::Config::default()
            .access_mode(duckdb::AccessMode::ReadOnly)
            .unwrap(),
    )
    .unwrap();
    conn.query_row(&format!("SELECT count(*) FROM {table}"), [], |r| r.get(0))
        .unwrap()
}

fn kmers_build(fx: &Fx, out: &str, extra: &[&str]) -> std::process::Output {
    let mut args = vec![
        "build-reference-kmers",
        "--fasta",
        s(&fx.fasta),
        "--output",
        out,
    ];
    args.extend_from_slice(extra);
    run_kintsugi(&args)
}

#[test]
fn build_reference_kmers_writes_a_filter_stamped_with_its_k_and_bits() {
    let fx = Fx::basic();
    let out = fx.path("rk.duckdb");
    let o = kmers_build(&fx, s(&out), &[]);
    ok_out(&o);
    let m = meta(&out);
    assert_eq!(m["format"], "reference_kmers");
    assert_eq!(m["kmer_size"], "23");
    // The log names the k-mer positions scanned: 1000 - 23 + 1.
    assert!(log(&o).contains("kmer_positions=978"), "{}", log(&o));
    assert!(log(&o).contains("bits_per_kmer=9"), "{}", log(&o));
}

#[test]
fn build_reference_kmers_kmer_size_sets_the_k_scanned_and_stamped() {
    let fx = Fx::basic();
    let out = fx.path("rk31.duckdb");
    let o = kmers_build(&fx, s(&out), &["--kmer-size", "31"]);
    ok_out(&o);
    assert_eq!(meta(&out)["kmer_size"], "31");
    assert!(log(&o).contains("kmer_positions=970"), "{}", log(&o));
}

#[test]
fn build_reference_kmers_bits_per_kmer_sizes_the_filter() {
    let fx = Fx::basic();
    let (small, large) = (fx.path("rk4.duckdb"), fx.path("rk18.duckdb"));
    let o_small = kmers_build(&fx, s(&small), &["--bits-per-kmer", "4"]);
    let o_large = kmers_build(&fx, s(&large), &["--bits-per-kmer", "18"]);
    ok_out(&o_small);
    ok_out(&o_large);
    assert!(
        log(&o_small).contains("bits_per_kmer=4"),
        "{}",
        log(&o_small)
    );
    assert!(
        log(&o_large).contains("bits_per_kmer=18"),
        "{}",
        log(&o_large)
    );
    // Four bits is below what keeps a clean junction's novel run intact: the build warns.
    assert!(log(&o_small).contains("too small"), "{}", log(&o_small));
    assert!(!log(&o_large).contains("too small"));
    // More bits per k-mer, a lower false-positive rate on the same 978 k-mers.
    let rate = |o: &std::process::Output| -> f64 {
        let text = log(o);
        let tail = text
            .split("est_false_positive=\"")
            .nth(1)
            .expect("rate in log");
        tail.split('%').next().unwrap().parse().unwrap()
    };
    assert!(
        rate(&o_large) < rate(&o_small),
        "{} vs {}",
        rate(&o_large),
        rate(&o_small)
    );
}

#[test]
fn build_reference_kmers_threads_does_not_change_the_filter_it_writes() {
    let fx = Fx::basic();
    let (one, two) = (fx.path("rk-t1.duckdb"), fx.path("rk-t2.duckdb"));
    ok_out(&kmers_build(&fx, s(&one), &["--threads", "1"]));
    ok_out(&kmers_build(&fx, s(&two), &["--threads", "2"]));
    // Same k-mers, same table size: the two files read back the same meta rows.
    let (m1, m2) = (meta(&one), meta(&two));
    for key in ["format", "kmer_size", "bits_per_kmer"] {
        assert_eq!(m1.get(key), m2.get(key), "{key}");
    }
}

#[test]
fn build_reference_kmers_refuses_a_kmer_size_above_thirty_one() {
    let fx = Fx::basic();
    let e = fails(&[
        "build-reference-kmers",
        "--fasta",
        s(&fx.fasta),
        "--output",
        s(&fx.path("rk.duckdb")),
        "--kmer-size",
        "32",
    ]);
    assert!(e.contains("--kmer-size must be 1..=31"), "{e}");
}

#[test]
fn build_reference_kmers_refuses_a_fasta_without_its_fai() {
    let fx = Fx::basic();
    std::fs::remove_file(fx.path("ref.fa.fai")).unwrap();
    let e = fails(&[
        "build-reference-kmers",
        "--fasta",
        s(&fx.fasta),
        "--output",
        s(&fx.path("rk.duckdb")),
    ]);
    assert!(e.contains("ref.fa"), "{e}");
}

fn positions_build(fx: &Fx, out: &str, extra: &[&str]) -> std::process::Output {
    let mut args = vec![
        "build-reference-positions",
        "--fasta",
        s(&fx.fasta),
        "--output",
        out,
    ];
    args.extend_from_slice(extra);
    run_kintsugi(&args)
}

#[test]
fn build_reference_positions_sample_mod_one_keeps_every_unique_kmer() {
    let fx = Fx::basic();
    let out = fx.path("pos1.duckdb");
    ok_out(&positions_build(&fx, s(&out), &["--sample-mod", "1"]));
    // 1000 - 23 + 1 windows, all unique in this random sequence.
    assert_eq!(count_rows(&out, "positions"), 978);
    assert_eq!(meta(&out)["sample_mod"], "1");
}

#[test]
fn build_reference_positions_default_stride_four_keeps_a_fraction_of_them() {
    let fx = Fx::basic();
    let (all, def) = (fx.path("pos-all.duckdb"), fx.path("pos-def.duckdb"));
    ok_out(&positions_build(&fx, s(&all), &["--sample-mod", "1"]));
    ok_out(&positions_build(&fx, s(&def), &[]));
    assert_eq!(meta(&def)["sample_mod"], "4");
    let n = count_rows(&def, "positions");
    assert!(n > 0 && n < count_rows(&all, "positions") / 2, "{n}");
}

#[test]
fn build_reference_positions_kmer_size_sets_the_k_scanned_and_stamped() {
    let fx = Fx::basic();
    let out = fx.path("pos21.duckdb");
    ok_out(&positions_build(
        &fx,
        s(&out),
        &["--sample-mod", "1", "--kmer-size", "21"],
    ));
    assert_eq!(meta(&out)["kmer_size"], "21");
    assert_eq!(count_rows(&out, "positions"), 1000 - 21 + 1);
}

#[test]
fn build_reference_positions_threads_does_not_change_the_rows_it_writes() {
    let fx = Fx::basic();
    let (one, two) = (fx.path("pos-t1.duckdb"), fx.path("pos-t2.duckdb"));
    ok_out(&positions_build(
        &fx,
        s(&one),
        &["--sample-mod", "1", "--threads", "1"],
    ));
    ok_out(&positions_build(
        &fx,
        s(&two),
        &["--sample-mod", "1", "--threads", "2"],
    ));
    assert_eq!(count_rows(&one, "positions"), count_rows(&two, "positions"));
}

#[test]
fn build_reference_positions_refuses_sample_mod_zero_and_an_even_kmer_size() {
    let fx = Fx::basic();
    let out = fx.path("pos.duckdb");
    let e = fails(&[
        "build-reference-positions",
        "--fasta",
        s(&fx.fasta),
        "--output",
        s(&out),
        "--sample-mod",
        "0",
    ]);
    assert!(e.contains("--sample-mod must be >= 1"), "{e}");
    let e = fails(&[
        "build-reference-positions",
        "--fasta",
        s(&fx.fasta),
        "--output",
        s(&out),
        "--kmer-size",
        "22",
    ]);
    assert!(e.contains("--kmer-size must be odd"), "{e}");
}

// ─── build-fusion-index ────────────────────────────────────────────────────────────────────────

/// The rows of a TSV as column-name lookups.
fn tsv_rows(path: &Path) -> Vec<std::collections::HashMap<String, String>> {
    let text = std::fs::read_to_string(path).unwrap();
    let mut lines = text.lines();
    let header: Vec<&str> = lines.next().unwrap().split('\t').collect();
    lines
        .map(|l| {
            header
                .iter()
                .map(|h| h.to_string())
                .zip(l.split('\t').map(str::to_string))
                .collect()
        })
        .collect()
}

/// `n_kmers=` from the build's "index written" log line.
fn index_kmers(o: &std::process::Output) -> u64 {
    let text = log(o);
    let line = text
        .lines()
        .find(|l| l.contains("index written"))
        .unwrap_or_else(|| panic!("no 'index written' line:\n{text}"));
    line.split("n_kmers=")
        .nth(1)
        .unwrap()
        .split_whitespace()
        .next()
        .unwrap()
        .parse()
        .unwrap()
}

/// GENEA's bases 100..160 also sit in the spacer, at spacer offset 70, unchanged or (with `snv`)
/// with the base at copy offset `snv` changed; the bases on either side of the spacer copy differ
/// from GENEA's, so the repeated stretch is exactly 60 bases. GENEA then has 278 k-mers at k = 23,
/// 38 of which (the windows inside the 60 bases) also occur in the spacer.
fn repeat_parts(snv: Option<usize>) -> Parts {
    let mut p = Parts::basic();
    let mut copy = p.gene_a[100..160].to_string();
    if let Some(i) = snv {
        let b = if &copy[i..i + 1] == "A" { "C" } else { "A" };
        copy.replace_range(i..i + 1, b);
    }
    p.spacer.replace_range(70..130, &copy);
    for (sp, ga) in [(69usize, 99usize), (130, 160)] {
        if p.spacer[sp..sp + 1] == p.gene_a[ga..ga + 1] {
            let other = if &p.gene_a[ga..ga + 1] == "A" {
                "C"
            } else {
                "A"
            };
            p.spacer.replace_range(sp..sp + 1, other);
        }
    }
    p
}

#[test]
fn build_fusion_index_indexes_the_unique_kmers_of_every_gene_by_default() {
    let fx = Fx::new(Parts::basic());
    let o = fx.build(&[]);
    ok_out(&o);
    // 300 - 23 + 1 windows in each of the two genes.
    assert_eq!(index_kmers(&o), 556);
    assert!(fx.index.exists());
}

#[test]
fn build_fusion_index_short_o_names_the_output() {
    let fx = Fx::new(Parts::basic());
    ok(&[
        "build-fusion-index",
        "--gene-annotation",
        s(&fx.gtf),
        "--fasta",
        s(&fx.fasta),
        "-o",
        s(&fx.index),
    ]);
    assert!(fx.index.exists());
}

#[test]
fn build_fusion_index_kmer_size_sets_the_k_of_the_index() {
    let fx = Fx::new(Parts::basic());
    let o = fx.build(&["--kmer-size", "31"]);
    ok_out(&o);
    assert_eq!(index_kmers(&o), 2 * (300 - 31 + 1));
    let e = fails(&[
        "lookup-kmer",
        "--index",
        s(&fx.index),
        "--kmer",
        &fx.genome[150..173],
    ]);
    assert!(e.contains("31"), "{e}");
}

#[test]
fn build_fusion_index_min_gene_kmers_drops_genes_with_fewer_kmers() {
    let fx = Fx::new(Parts::basic());
    let keep = fx.build(&["--min-gene-kmers", "278"]);
    ok_out(&keep);
    assert_eq!(index_kmers(&keep), 556);
    let drop = fx.build(&["--min-gene-kmers", "279"]);
    ok_out(&drop);
    assert!(log(&drop).contains("n_genes_removed=2"), "{}", log(&drop));
    assert_eq!(index_kmers(&drop), 0);
}

#[test]
fn build_fusion_index_genes_indexes_only_the_listed_genes() {
    let fx = Fx::new(Parts::basic());
    let panel = fx.path("panel.txt");
    std::fs::write(&panel, "# panel\n\nGENEB\n").unwrap();
    let o = fx.build(&["--genes", s(&panel)]);
    ok_out(&o);
    assert_eq!(index_kmers(&o), 278);
    let a = stdout(&ok(&[
        "lookup-kmer",
        "--index",
        s(&fx.index),
        "--kmer",
        &fx.genome[150..173],
    ]));
    assert!(
        a.ends_with(".\t.\t.\n"),
        "GENEA is not in the panel index: {a}"
    );
    let b = stdout(&ok(&[
        "lookup-kmer",
        "--index",
        s(&fx.index),
        "--kmer",
        &fx.genome[650..673],
    ]));
    assert!(b.contains("GENEB\t"), "{b}");
}

#[test]
fn build_fusion_index_refuses_a_listed_gene_that_ends_with_no_kmers() {
    // GENEB is a copy of GENEA, so cross-gene deduplication removes every k-mer of both.
    let mut parts = Parts::basic();
    parts.gene_b = parts.gene_a.clone();
    let fx = Fx::new(parts);
    let panel = fx.path("panel.txt");
    std::fs::write(&panel, "GENEA\nGENEB\n").unwrap();
    let e = String::from_utf8_lossy(&fx.build(&["--genes", s(&panel)]).stderr).into_owned();
    assert!(e.contains("GENEA") && e.contains("GENEB"), "{e}");
    assert!(e.contains("--allow-empty-genes"), "{e}");
}

#[test]
fn build_fusion_index_allow_empty_genes_lets_a_listed_gene_end_empty() {
    let mut parts = Parts::basic();
    parts.gene_b = parts.gene_a.clone();
    let fx = Fx::new(parts);
    let panel = fx.path("panel.txt");
    std::fs::write(&panel, "GENEA\nGENEB\n").unwrap();
    let o = fx.build(&["--genes", s(&panel), "--allow-empty-genes", "GENEA,GENEB"]);
    ok_out(&o);
    assert_eq!(index_kmers(&o), 0);
    assert!(
        log(&o).contains("GENEA") && log(&o).contains("GENEB"),
        "{}",
        log(&o)
    );
}

#[test]
fn build_fusion_index_check_genome_uniqueness_drops_kmers_found_elsewhere_in_the_genome() {
    let fx = Fx::new(repeat_parts(None));
    let plain = fx.build(&[]);
    ok_out(&plain);
    assert_eq!(index_kmers(&plain), 556);
    let checked = fx.build(&["--check-genome-uniqueness"]);
    ok_out(&checked);
    // GENEA's 38 windows inside the repeat also occur in the spacer: two copies.
    assert_eq!(index_kmers(&checked), 556 - 38);
}

#[test]
fn build_fusion_index_max_genome_copies_two_keeps_kmers_found_twice() {
    let fx = Fx::new(repeat_parts(None));
    let o = fx.build(&["--check-genome-uniqueness", "--max-genome-copies", "2"]);
    ok_out(&o);
    assert_eq!(index_kmers(&o), 556);
}

#[test]
fn build_fusion_index_max_genome_copies_above_one_needs_the_genome_scan_and_zero_is_refused() {
    let fx = Fx::new(Parts::basic());
    let e = String::from_utf8_lossy(&fx.build(&["--max-genome-copies", "2"]).stderr).into_owned();
    assert!(e.contains("requires --check-genome-uniqueness"), "{e}");
    let e = String::from_utf8_lossy(
        &fx.build(&["--check-genome-uniqueness", "--max-genome-copies", "0"])
            .stderr,
    )
    .into_owned();
    assert!(e.contains("--max-genome-copies must be >= 1"), "{e}");
}

#[test]
fn build_fusion_index_copy_histogram_output_counts_kmers_by_genome_wide_copies() {
    let fx = Fx::new(repeat_parts(None));
    let hist = fx.path("hist.tsv");
    ok_out(&fx.build(&[
        "--check-genome-uniqueness",
        "--copy-histogram-output",
        s(&hist),
    ]));
    let text = std::fs::read_to_string(&hist).unwrap();
    assert_eq!(text, "copies\tn_kmers\n1\t518\n2\t38\n");
}

#[test]
fn build_fusion_index_copy_histogram_output_needs_the_genome_scan() {
    let fx = Fx::new(Parts::basic());
    let hist = fx.path("hist.tsv");
    let o = fx.build(&["--copy-histogram-output", s(&hist)]);
    assert!(!o.status.success());
    assert!(String::from_utf8_lossy(&o.stderr).contains("requires --check-genome-uniqueness"));
}

#[test]
fn build_fusion_index_bed_output_merges_the_unique_kmer_extents() {
    let fx = Fx::new(repeat_parts(None));
    let bed = fx.path("unique.bed");
    ok_out(&fx.build(&["--check-genome-uniqueness", "--bed-output", s(&bed)]));
    // GENEA's unique windows start at 0-based 100..=199 and 238..=377 and span 23 bases each.
    assert_eq!(
        std::fs::read_to_string(&bed).unwrap(),
        "chr1\t100\t222\nchr1\t238\t400\nchr1\t600\t900\n"
    );
}

#[test]
fn build_fusion_index_bed_output_by_copies_writes_one_bed_per_copy_number() {
    let fx = Fx::new(repeat_parts(None));
    let prefix = fx.path("tiers");
    ok_out(&fx.build(&[
        "--check-genome-uniqueness",
        "--max-genome-copies",
        "2",
        "--bed-output-by-copies",
        s(&prefix),
    ]));
    let one = std::fs::read_to_string(fx.path("tiers.copies1.bed")).unwrap();
    assert_eq!(one, "chr1\t100\t222\nchr1\t238\t400\nchr1\t600\t900\n");
    let two = std::fs::read_to_string(fx.path("tiers.copies2.bed")).unwrap();
    // The 38 twice-occurring windows start at 200..=237 and cover 200..260.
    assert!(two.starts_with("chr1\t200\t260"), "{two}");
}

#[test]
fn build_fusion_index_gene_stats_output_reports_each_genes_uniqueness() {
    let fx = Fx::new(repeat_parts(None));
    let stats = fx.path("stats.tsv");
    ok_out(&fx.build(&[
        "--check-genome-uniqueness",
        "--gene-stats-output",
        s(&stats),
    ]));
    let rows = tsv_rows(&stats);
    assert_eq!(rows.len(), 2);
    let a = rows.iter().find(|r| r["gene"] == "GENEA").unwrap();
    assert_eq!(a["body_len"], "300");
    assert_eq!(a["panel_unique_kmers"], "278");
    assert_eq!(a["n_copies_1"], "240");
    assert_eq!(a["n_copies_2"], "38");
    let b = rows.iter().find(|r| r["gene"] == "GENEB").unwrap();
    assert_eq!(b["n_copies_1"], "278");
}

#[test]
fn build_fusion_index_edit_distance_filter_drops_kmers_with_a_near_neighbour() {
    // The spacer copy of GENEA's stretch differs from it at one base.
    let fx = Fx::new(repeat_parts(Some(30)));
    let plain = fx.build(&[]);
    ok_out(&plain);
    assert_eq!(index_kmers(&plain), 556);
    let filtered = fx.build(&["--edit-distance-filter", "1"]);
    ok_out(&filtered);
    // The 23 windows that cover the changed base are one base off a spacer window, and so are
    // the two windows that hold one base beside the copy. The 15 windows that are exact copies
    // are not dropped: this pins the current output (distance zero is the business of
    // `--max-genome-copies`, not of the neighbour filter).
    assert_eq!(index_kmers(&filtered), 556 - 23 - 2);
}

#[test]
fn build_fusion_index_panel_unique_genes_keeps_a_genes_kmers_despite_the_genome_filter() {
    let fx = Fx::new(repeat_parts(None));
    let o = fx.build(&["--check-genome-uniqueness", "--panel-unique-genes", "GENEA"]);
    ok_out(&o);
    assert_eq!(index_kmers(&o), 556);
    let e = String::from_utf8_lossy(
        &fx.build(&[
            "--check-genome-uniqueness",
            "--panel-unique-genes",
            "NOSUCH",
        ])
        .stderr,
    )
    .into_owned();
    assert!(
        e.contains("not in the index gene set") && e.contains("NOSUCH"),
        "{e}"
    );
}

#[test]
fn build_fusion_index_threads_does_not_change_the_index() {
    let fx = Fx::new(repeat_parts(None));
    let one = fx.build(&["--check-genome-uniqueness", "--threads", "1"]);
    let two = fx.build(&["--check-genome-uniqueness", "--threads", "2"]);
    ok_out(&one);
    ok_out(&two);
    assert_eq!(index_kmers(&one), index_kmers(&two));
    assert_eq!(index_kmers(&two), 518);
}

#[test]
fn build_fusion_index_gene_padding_widens_each_genes_extraction_window() {
    let fx = Fx::new(Parts::basic());
    let stats = fx.path("stats.tsv");
    let o = fx.build(&["--gene-padding", "50", "--gene-stats-output", s(&stats)]);
    ok_out(&o);
    // Each gene body of 300 grows to 400 bases: 378 windows each.
    assert_eq!(index_kmers(&o), 2 * (400 - 23 + 1));
    let rows = tsv_rows(&stats);
    for r in &rows {
        assert_eq!(
            r["body_len"], "300",
            "the genes table keeps the true bounds"
        );
        assert_eq!(
            (r["pad_left_bp"].as_str(), r["pad_right_bp"].as_str()),
            ("50", "50")
        );
    }
}

#[test]
fn build_fusion_index_reads_a_refflat_annotation() {
    let fx = Fx::new(Parts::basic());
    let table = fx.path("genes.refflat.txt");
    std::fs::write(
        &table,
        "GENEA\tNM_1\tchr1\t+\t100\t400\t100\t400\t1\t100,\t400,\n\
         GENEB\tNM_2\tchr1\t+\t600\t900\t600\t900\t1\t600,\t900,\n",
    )
    .unwrap();
    let o = ok(&[
        "build-fusion-index",
        "--gene-annotation",
        s(&table),
        "--fasta",
        s(&fx.fasta),
        "--output",
        s(&fx.index),
    ]);
    assert_eq!(index_kmers(&o), 556);
}

#[test]
fn build_fusion_index_refuses_a_fasta_without_its_fai() {
    let fx = Fx::new(Parts::basic());
    std::fs::remove_file(fx.path("ref.fa.fai")).unwrap();
    let o = fx.build(&[]);
    assert!(!o.status.success());
    assert!(String::from_utf8_lossy(&o.stderr).contains("ref.fa"));
}

#[test]
fn build_fusion_index_refuses_an_output_that_is_its_input() {
    let fx = Fx::new(Parts::basic());
    let e = fails(&[
        "build-fusion-index",
        "--gene-annotation",
        s(&fx.gtf),
        "--fasta",
        s(&fx.fasta),
        "--output",
        s(&fx.fasta),
    ]);
    assert!(e.contains("--output") || e.contains("--fasta"), "{e}");
}

// ─── reads ─────────────────────────────────────────────────────────────────────────────────────

/// One BAM record to write: its name, bases, flag, 0-based position on chr1 (-1 for none) and MAPQ.
struct Rec {
    name: &'static str,
    seq: String,
    flags: u16,
    pos: i64,
    mapq: u8,
}

fn rec(name: &'static str, seq: &str, flags: u16, pos: i64, mapq: u8) -> Rec {
    Rec {
        name,
        seq: seq.to_string(),
        flags,
        pos,
        mapq,
    }
}

/// A BAM over chr1 (`len` bases) whose read group names `sample`, holding `recs` in the given
/// order (the caller gives them in coordinate order, unmapped last).
fn write_bam(path: &Path, len: usize, sample: &str, recs: &[Rec]) {
    use rust_htslib::bam;
    let mut header = bam::Header::new();
    let mut hd = bam::header::HeaderRecord::new(b"HD");
    hd.push_tag(b"VN", "1.6").push_tag(b"SO", "coordinate");
    header.push_record(&hd);
    let mut sq = bam::header::HeaderRecord::new(b"SQ");
    sq.push_tag(b"SN", "chr1").push_tag(b"LN", len as i64);
    header.push_record(&sq);
    let mut rg = bam::header::HeaderRecord::new(b"RG");
    rg.push_tag(b"ID", "rg1").push_tag(b"SM", sample);
    header.push_record(&rg);
    let mut w = bam::Writer::from_path(path, &header, bam::Format::Bam).unwrap();
    for r in recs {
        let mut b = bam::Record::new();
        let qual = vec![30u8; r.seq.len()];
        if r.pos >= 0 {
            let cigar =
                bam::record::CigarString(vec![bam::record::Cigar::Match(r.seq.len() as u32)]);
            b.set(r.name.as_bytes(), Some(&cigar), r.seq.as_bytes(), &qual);
            b.set_tid(0);
        } else {
            b.set(r.name.as_bytes(), None, r.seq.as_bytes(), &qual);
            b.set_tid(-1);
        }
        b.set_pos(r.pos);
        b.set_mapq(r.mapq);
        b.set_mtid(-1);
        b.set_mpos(-1);
        b.set_flags(r.flags);
        w.write(&b).unwrap();
    }
}

fn bam_names(path: &Path) -> Vec<String> {
    use rust_htslib::bam::Read;
    let mut r = rust_htslib::bam::Reader::from_path(path).unwrap();
    r.records()
        .map(|x| String::from_utf8_lossy(x.unwrap().qname()).into_owned())
        .collect()
}

// ─── extract-gene ──────────────────────────────────────────────────────────────────────────────

/// Four fragments over the basic fixture. `fragA` and `fragB` read 60 bases of GENEA and of GENEB
/// (38 windows each) with an unrelated mate; `lowq` reads GENEA at MAPQ 5; `none` reads neither.
fn extract_fixture() -> (Fx, PathBuf) {
    let fx = Fx::built(Parts::basic());
    let g = &fx.genome;
    let filler = gen_seq(90, 60);
    let recs = vec![
        rec("fragA", &g[150..210], 65, 150, 60),
        rec("lowq", &g[250..310], 65, 250, 5),
        rec("fragA", &filler, 129, 300, 60),
        rec("lowq", &filler, 129, 330, 5),
        rec("fragB", &g[650..710], 65, 650, 60),
        rec("none", &gen_seq(91, 60), 65, 700, 60),
        rec("fragB", &filler, 129, 720, 60),
        rec("none", &filler, 129, 740, 60),
    ];
    let bam = fx.path("in.bam");
    write_bam(&bam, g.len(), "S1", &recs);
    (fx, bam)
}

fn extract_args<'a>(fx: &'a Fx, bam: &'a Path, out: &'a Path, extra: &[&'a str]) -> Vec<&'a str> {
    let mut v = vec![
        "extract-gene",
        "--bam",
        s(bam),
        "--index",
        s(&fx.index),
        "--output",
        s(out),
    ];
    v.extend_from_slice(extra);
    v
}

fn sorted(mut v: Vec<String>) -> Vec<String> {
    v.sort();
    v
}

#[test]
fn extract_gene_writes_both_mates_of_each_fragment_with_a_kmer_of_the_gene() {
    let (fx, bam) = extract_fixture();
    let out = fx.path("a.bam");
    ok(&extract_args(&fx, &bam, &out, &["--gene", "GENEA"]));
    assert_eq!(
        sorted(bam_names(&out)),
        vec!["fragA", "fragA", "lowq", "lowq"]
    );
    assert!(fx.path("a.bam.bai").exists());
}

#[test]
fn extract_gene_repeated_gene_takes_the_union_of_the_genes() {
    let (fx, bam) = extract_fixture();
    let out = fx.path("ab.bam");
    ok(&extract_args(
        &fx,
        &bam,
        &out,
        &["--gene", "GENEA", "--gene", "GENEB"],
    ));
    assert_eq!(
        sorted(bam_names(&out)),
        vec!["fragA", "fragA", "fragB", "fragB", "lowq", "lowq"]
    );
}

#[test]
fn extract_gene_short_o_names_the_output() {
    let (fx, bam) = extract_fixture();
    let out = fx.path("short.bam");
    ok(&[
        "extract-gene",
        "--bam",
        s(&bam),
        "--index",
        s(&fx.index),
        "--gene",
        "GENEB",
        "-o",
        s(&out),
    ]);
    assert_eq!(sorted(bam_names(&out)), vec!["fragB", "fragB"]);
}

#[test]
fn extract_gene_min_kmer_hits_is_the_floor_on_a_reads_hits() {
    let (fx, bam) = extract_fixture();
    // A 60-base read holds 38 windows of 23 bases, all of them GENEB k-mers.
    let at = fx.path("hits38.bam");
    ok(&extract_args(
        &fx,
        &bam,
        &at,
        &["--gene", "GENEB", "--min-kmer-hits", "38"],
    ));
    assert_eq!(sorted(bam_names(&at)), vec!["fragB", "fragB"]);
    let above = fx.path("hits39.bam");
    ok(&extract_args(
        &fx,
        &bam,
        &above,
        &["--gene", "GENEB", "--min-kmer-hits", "39"],
    ));
    assert!(bam_names(&above).is_empty());
}

#[test]
fn extract_gene_min_mapq_skips_mapped_reads_below_it() {
    let (fx, bam) = extract_fixture();
    let out = fx.path("q.bam");
    ok(&extract_args(
        &fx,
        &bam,
        &out,
        &["--gene", "GENEA", "--min-mapq", "30"],
    ));
    assert_eq!(sorted(bam_names(&out)), vec!["fragA", "fragA"]);
    let edge = fx.path("q5.bam");
    ok(&extract_args(
        &fx,
        &bam,
        &edge,
        &["--gene", "GENEA", "--min-mapq", "5"],
    ));
    assert_eq!(bam_names(&edge).len(), 4, "a read at the floor is kept");
}

#[test]
fn extract_gene_kmer_size_selects_the_k_of_the_index() {
    let fx = Fx::new(Parts::basic());
    ok_out(&fx.build(&["--kmer-size", "21"]));
    let bam = fx.path("in.bam");
    write_bam(
        &bam,
        fx.genome.len(),
        "S1",
        &[rec("fragA", &fx.genome[150..210], 4, -1, 0)],
    );
    let out = fx.path("k21.bam");
    let e = fails(&extract_args(&fx, &bam, &out, &["--gene", "GENEA"]));
    assert!(e.contains("--kmer-size"), "{e}");
    ok(&extract_args(
        &fx,
        &bam,
        &out,
        &["--gene", "GENEA", "--kmer-size", "21"],
    ));
    assert_eq!(bam_names(&out), vec!["fragA"]);
}

#[test]
fn extract_gene_complement_output_holds_the_reads_that_were_not_extracted() {
    let (fx, bam) = extract_fixture();
    let (out, comp) = (fx.path("a.bam"), fx.path("rest.bam"));
    ok(&extract_args(
        &fx,
        &bam,
        &out,
        &["--gene", "GENEA", "--complement-output", s(&comp)],
    ));
    assert_eq!(
        sorted(bam_names(&comp)),
        vec!["fragB", "fragB", "none", "none"]
    );
    assert!(fx.path("rest.bam.bai").exists());
}

#[test]
fn extract_gene_kmer_hits_output_lists_each_matching_kmer_of_each_read() {
    let (fx, bam) = extract_fixture();
    let (out, hits) = (fx.path("a.bam"), fx.path("hits.tsv"));
    ok(&extract_args(
        &fx,
        &bam,
        &out,
        &["--gene", "GENEB", "--kmer-hits-output", s(&hits)],
    ));
    let text = std::fs::read_to_string(&hits).unwrap();
    assert_eq!(
        text.lines().next().unwrap(),
        "gene_matched\tsample_id\tread_name\tread_end\tchrom\tpos\tkmer_hash\tkmer_seq"
    );
    let rows = tsv_rows(&hits);
    assert_eq!(rows.len(), 38);
    assert!(rows.iter().all(|r| r["gene_matched"] == "GENEB"
        && r["read_name"] == "fragB"
        && r["read_end"] == "R1"
        && r["chrom"] == "chr1"));
    assert_eq!(rows.iter().map(|r| r["kmer_seq"].len()).max(), Some(23));
}

#[test]
fn extract_gene_sample_id_names_the_sample_in_the_kmer_hits_output() {
    let (fx, bam) = extract_fixture();
    let (out, hits) = (fx.path("a.bam"), fx.path("hits.tsv"));
    ok(&extract_args(
        &fx,
        &bam,
        &out,
        &["--gene", "GENEB", "--kmer-hits-output", s(&hits)],
    ));
    assert!(tsv_rows(&hits).iter().all(|r| r["sample_id"] == "S1"));
    let hits2 = fx.path("hits2.tsv");
    ok(&extract_args(
        &fx,
        &bam,
        &out,
        &[
            "--gene",
            "GENEB",
            "--kmer-hits-output",
            s(&hits2),
            "--sample-id",
            "RENAMED",
        ],
    ));
    assert!(tsv_rows(&hits2).iter().all(|r| r["sample_id"] == "RENAMED"));
}

#[test]
fn extract_gene_reference_decodes_a_cram() {
    let (fx, bam) = extract_fixture();
    let cram = fx.path("in.cram");
    common::bam_to_cram_with_an_unfindable_reference(&bam, &fx.fasta, &cram);
    let out = fx.path("c.bam");
    let no_ref = common::run_kintsugi_env(
        &extract_args(&fx, &cram, &out, &["--gene", "GENEA"]),
        &common::no_reference_lookup_env(fx.dir.path()),
    );
    assert!(!no_ref.status.success());
    assert!(
        stderr(&no_ref).contains("--reference"),
        "{}",
        stderr(&no_ref)
    );
    let with_ref = common::run_kintsugi_env(
        &extract_args(
            &fx,
            &cram,
            &out,
            &["--gene", "GENEA", "--reference", s(&fx.fasta)],
        ),
        &common::no_reference_lookup_env(fx.dir.path()),
    );
    assert!(with_ref.status.success(), "{}", stderr(&with_ref));
    assert_eq!(bam_names(&out).len(), 4);
    let short = fx.path("c2.bam");
    let with_r = common::run_kintsugi_env(
        &extract_args(&fx, &cram, &short, &["--gene", "GENEA", "-r", s(&fx.fasta)]),
        &common::no_reference_lookup_env(fx.dir.path()),
    );
    assert!(with_r.status.success(), "{}", stderr(&with_r));
}

#[test]
fn extract_gene_debug_region_logs_the_reads_in_the_region_without_their_names() {
    let (fx, bam) = extract_fixture();
    let out = fx.path("a.bam");
    let o = ok(&extract_args(
        &fx,
        &bam,
        &out,
        &["--gene", "GENEA", "--debug-region", "chr1:140-230"],
    ));
    let text = log(&o);
    assert!(text.contains("qname_id="), "{text}");
    assert!(text.contains("n_kmer_matches=38"), "{text}");
    assert!(
        !text.contains("fragA"),
        "the debug log carries no read name: {text}"
    );
    let e = fails(&extract_args(
        &fx,
        &bam,
        &out,
        &["--gene", "GENEA", "--debug-region", "chr1"],
    ));
    assert!(e.contains("invalid region"), "{e}");
}

#[test]
fn extract_gene_refuses_a_gene_the_index_lacks() {
    let (fx, bam) = extract_fixture();
    let out = fx.path("none.bam");
    let e = fails(&extract_args(&fx, &bam, &out, &["--gene", "NOSUCH"]));
    assert!(e.contains("not found in the index: NOSUCH"), "{e}");
}

#[test]
fn extract_gene_refuses_a_sample_id_with_a_tab() {
    let (fx, bam) = extract_fixture();
    let out = fx.path("a.bam");
    let e = fails(&extract_args(
        &fx,
        &bam,
        &out,
        &["--gene", "GENEA", "--sample-id", "a\tb"],
    ));
    assert!(e.contains("a sample id must be non-empty"), "{e}");
}

// ─── fusions ───────────────────────────────────────────────────────────────────────────────────

/// One fusion fragment over the basic fixture: read 1 is 60 bases of GENEA, read 2 is 60 bases of
/// GENEB, both unmapped (the k-mer calling reads sequence only). `common::run_fusions` pins the
/// test suite's caller configuration (no support floors, no reference-k-mer features) under the
/// options a test passes.
struct FusionRun {
    fx: Fx,
    bam: PathBuf,
}

/// The fragment's two records: flag bits 1 (paired), 4 and 8 (both unmapped), 64 / 128 (read 1 /
/// read 2), plus `extra_flags`.
fn fusion_records(g: &str, extra_flags: u16) -> Vec<Rec> {
    vec![
        rec("frag1", &g[150..210], 1 | 4 | 8 | 64 | extra_flags, -1, 0),
        rec("frag1", &g[650..710], 1 | 4 | 8 | 128 | extra_flags, -1, 0),
    ]
}

fn fusion_run_with(recs: impl FnOnce(&str) -> Vec<Rec>) -> FusionRun {
    let fx = Fx::built(Parts::basic());
    let bam = fx.path("reads.bam");
    let recs = recs(&fx.genome);
    write_bam(&bam, fx.genome.len(), "S1", &recs);
    rust_htslib::bam::index::build(&bam, None, rust_htslib::bam::index::Type::Bai, 1).unwrap();
    FusionRun { fx, bam }
}

fn fusion_run(extra_flags: u16) -> FusionRun {
    fusion_run_with(|g| fusion_records(g, extra_flags))
}

impl FusionRun {
    fn output(&self) -> PathBuf {
        self.fx.path("calls.parquet")
    }

    /// `fusions` on the BAM and index, with `--min-supporting-fragments 1` unless `extra` sets it.
    fn run(&self, extra: &[&str]) -> std::process::Output {
        let out = self.output();
        let mut args = vec!["--bam", s(&self.bam), "--output", s(&out)];
        if !extra.contains(&"--index") {
            args.extend(["--index", s(&self.fx.index)]);
        }
        if !extra.contains(&"--min-supporting-fragments") {
            args.extend(["--min-supporting-fragments", "1"]);
        }
        args.extend_from_slice(extra);
        common::run_fusions(&args)
    }

    fn ok(&self, extra: &[&str]) -> std::process::Output {
        let o = self.run(extra);
        assert!(o.status.success(), "fusions {extra:?} failed: {}", log(&o));
        o
    }

    /// The calls TSV of a run with `extra`.
    fn calls(&self, extra: &[&str]) -> Vec<std::collections::HashMap<String, String>> {
        let tsv = self.fx.path("calls.tsv");
        let mut args = vec!["--tsv-output", s(&tsv)];
        args.extend_from_slice(extra);
        self.ok(&args);
        tsv_rows(&tsv)
    }

    /// The parameters the run recorded in `calls.provenance.json`.
    fn provenance(&self) -> serde_json::Map<String, serde_json::Value> {
        let text = std::fs::read_to_string(self.fx.path("calls.provenance.json")).unwrap();
        serde_json::from_str::<serde_json::Value>(&text)
            .unwrap()
            .as_object()
            .unwrap()
            .clone()
    }

    /// A reference k-mer filter and positions sidecar for the fixture genome.
    fn reference_artifacts(&self) -> (PathBuf, PathBuf) {
        let (rk, rp) = (self.fx.path("rk.duckdb"), self.fx.path("rp.duckdb"));
        ok_out(&kmers_build(&self.fx, s(&rk), &[]));
        ok_out(&positions_build(&self.fx, s(&rp), &["--sample-mod", "1"]));
        (rk, rp)
    }
}

#[test]
fn fusions_calls_the_gene_pair_of_a_fragment_with_a_read_in_each_gene() {
    let r = fusion_run(0);
    let rows = r.calls(&[]);
    assert_eq!(rows.len(), 1);
    assert_eq!(rows[0]["gene_a"], "GENEA");
    assert_eq!(rows[0]["gene_b"], "GENEB");
    assert_eq!(rows[0]["supporting_fragments"], "1");
    assert!(r.output().exists());
}

#[test]
fn fusions_short_o_names_the_output() {
    let r = fusion_run(0);
    let out = r.fx.path("short.parquet");
    let o = common::run_fusions(&[
        "--bam",
        s(&r.bam),
        "--index",
        s(&r.fx.index),
        "-o",
        s(&out),
        "--min-supporting-fragments",
        "1",
    ]);
    assert!(o.status.success(), "{}", log(&o));
    assert!(out.exists());
}

#[test]
fn fusions_min_supporting_fragments_drops_a_pair_with_fewer() {
    let r = fusion_run(0);
    assert_eq!(r.calls(&["--min-supporting-fragments", "1"]).len(), 1);
    assert_eq!(r.calls(&["--min-supporting-fragments", "2"]).len(), 0);
}

#[test]
fn fusions_min_kmer_hits_is_the_floor_on_a_reads_hits_for_a_gene() {
    let r = fusion_run(0);
    // Each 60-base read holds 38 windows of 23 bases, all of them its gene's k-mers.
    assert_eq!(r.calls(&["--min-kmer-hits", "38"]).len(), 1);
    assert_eq!(r.calls(&["--min-kmer-hits", "39"]).len(), 0);
}

#[test]
fn fusions_index_names_the_k_mer_index_the_calls_come_from() {
    let r = fusion_run(0);
    let panel = r.fx.path("panel.txt");
    std::fs::write(&panel, "GENEA\n").unwrap();
    let one_gene = r.fx.path("one-gene.duckdb");
    ok_out(&common::run_kintsugi(&[
        "build-fusion-index",
        "--gene-annotation",
        s(&r.fx.gtf),
        "--fasta",
        s(&r.fx.fasta),
        "--genes",
        s(&panel),
        "--output",
        s(&one_gene),
    ]));
    assert_eq!(r.calls(&["--index", s(&one_gene)]).len(), 0);
    assert_eq!(r.calls(&["--index", s(&r.fx.index)]).len(), 1);
    assert!(r.provenance()["input_index"]
        .as_str()
        .unwrap()
        .ends_with("idx.duckdb"));
}

#[test]
fn fusions_refuses_an_index_that_does_not_exist() {
    let r = fusion_run(0);
    let o = r.run(&["--index", s(&r.fx.path("missing.duckdb"))]);
    assert!(!o.status.success());
    assert!(log(&o).contains("missing.duckdb"), "{}", log(&o));
}

#[test]
fn fusions_kmer_size_must_be_the_k_of_the_index() {
    let r = fusion_run(0);
    let o = r.run(&["--kmer-size", "21"]);
    assert!(!o.status.success());
    assert!(
        log(&o).contains("21") && log(&o).contains("23"),
        "{}",
        log(&o)
    );
    let k21 = r.fx.path("k21.duckdb");
    ok_out(&common::run_kintsugi(&[
        "build-fusion-index",
        "--gene-annotation",
        s(&r.fx.gtf),
        "--fasta",
        s(&r.fx.fasta),
        "--kmer-size",
        "21",
        "--output",
        s(&k21),
    ]));
    let rows = r.calls(&["--index", s(&k21), "--kmer-size", "21"]);
    assert_eq!(rows.len(), 1);
    assert_eq!(r.provenance()["kmer_size"], "21");
}

#[test]
fn fusions_sample_id_names_the_sample_in_the_calls() {
    let r = fusion_run(0);
    assert_eq!(
        r.calls(&[])[0]["sample_id"],
        "S1",
        "the header's one @RG SM"
    );
    let rows = r.calls(&["--sample-id", "RENAMED"]);
    assert_eq!(rows[0]["sample_id"], "RENAMED");
    assert_eq!(r.provenance()["sample_id"], "RENAMED");
}

#[test]
fn fusions_threads_do_not_change_the_calls() {
    let r = fusion_run(0);
    let one = r.calls(&["--threads", "1"]);
    let two = r.calls(&["--threads", "2"]);
    assert_eq!(one, two);
    assert_eq!(r.provenance()["threads"], "2");
}

#[test]
fn fusions_fastq_reads_the_fragment_from_two_fastq_files() {
    let r = fusion_run(0);
    let g = &r.fx.genome;
    let fq = |name: &str, read: &str| {
        let p = r.fx.path(name);
        std::fs::write(
            &p,
            format!("@frag1\n{read}\n+\n{}\n", "I".repeat(read.len())),
        )
        .unwrap();
        p
    };
    let (r1, r2) = (fq("r1.fq", &g[150..210]), fq("r2.fq", &g[650..710]));
    let out = r.fx.path("fq.parquet");
    let tsv = r.fx.path("fq.tsv");
    let o = common::run_fusions(&[
        "--fastq",
        s(&r1),
        s(&r2),
        "--sample-id",
        "FQ1",
        "--index",
        s(&r.fx.index),
        "--output",
        s(&out),
        "--tsv-output",
        s(&tsv),
        "--min-supporting-fragments",
        "1",
    ]);
    assert!(o.status.success(), "{}", log(&o));
    let rows = tsv_rows(&tsv);
    assert_eq!(rows.len(), 1);
    assert_eq!(
        (rows[0]["gene_a"].as_str(), rows[0]["gene_b"].as_str()),
        ("GENEA", "GENEB")
    );
    assert_eq!(rows[0]["sample_id"], "FQ1");
}

#[test]
fn fusions_keep_duplicate_flagged_makes_flagged_duplicates_calling_reads() {
    let r = fusion_run(0x400);
    assert_eq!(
        r.calls(&[]).len(),
        0,
        "duplicate-flagged records are skipped by default"
    );
    assert_eq!(r.calls(&["--keep-duplicate-flagged"]).len(), 1);
    assert_eq!(r.provenance()["keep_duplicate_flagged"], "true");
}

#[test]
fn fusions_allow_duplicate_primary_records_merges_what_the_run_otherwise_refuses() {
    let r = fusion_run_with(|g| {
        let mut v = fusion_records(g, 0);
        v.push(rec("frag1", &g[150..210], 1 | 4 | 8 | 64, -1, 0));
        v
    });
    let o = r.run(&[]);
    assert!(!o.status.success());
    assert!(
        log(&o).contains("has 2 primary records for read 1"),
        "{}",
        log(&o)
    );
    let rows = r.calls(&["--allow-duplicate-primary-records"]);
    assert_eq!(rows.len(), 1);
    assert_eq!(r.provenance()["allow_duplicate_primary_records"], "true");
}

#[test]
fn fusions_reference_is_digested_and_recorded() {
    let r = fusion_run(0);
    r.ok(&["--reference", s(&r.fx.fasta)]);
    let p = r.provenance();
    assert!(p["input_reference"].as_str().unwrap().ends_with("ref.fa"));
    assert_ne!(p["reference_content"].as_str().unwrap(), "none");
}

#[test]
fn fusions_short_r_names_the_reference() {
    let r = fusion_run(0);
    r.ok(&["-r", s(&r.fx.fasta)]);
    assert!(r.provenance()["input_reference"]
        .as_str()
        .unwrap()
        .ends_with("ref.fa"));
}

#[test]
fn fusions_refuses_a_bam_that_is_not_found() {
    let r = fusion_run(0);
    let out = r.fx.path("o.parquet");
    let o = common::run_fusions(&[
        "--bam",
        s(&r.fx.path("missing.bam")),
        "--index",
        s(&r.fx.index),
        "--output",
        s(&out),
    ]);
    assert!(!o.status.success());
    assert!(log(&o).contains("missing.bam"), "{}", log(&o));
}

/// (option, file, what the file's first line starts with). The first line of the BAM is not text.
const OUTPUTS: &[(&str, &str, &str)] = &[
    (
        "--tsv-output",
        "calls.tsv",
        "sample_id\tgene_a\tgene_b\tchrom_a",
    ),
    ("--vcf-output", "calls.vcf", "##fileformat=VCFv4.2"),
    ("--fusion-qc-output", "qc.json", "{"),
    (
        "--fusion-vaf-output",
        "vaf.tsv",
        "sample_id\tgene_a\tgene_b\tsupport",
    ),
    (
        "--fusion-fragments-output",
        "frags.tsv",
        "sample_id\tgene_a\tgene_b\tread_gene",
    ),
    (
        "--kmer-hits-output",
        "hits.tsv",
        "fusion\tsample_id\tread_name",
    ),
    (
        "--fusion-named-breakends-output",
        "named.tsv",
        "sample_id\tgene\tpartner\tverdict",
    ),
    (
        "--fusion-breakends-output",
        "bk.tsv",
        "row_type\tsample_id\tid\tgene",
    ),
    (
        "--fusion-novel-kmers-output",
        "novel.tsv",
        "sample_id\tgene_a\tgene_b\tcontig\trole",
    ),
    (
        "--fusion-seams-output",
        "seams.tsv",
        "sample_id\tgene_a\tgene_b\tleft_contig",
    ),
    (
        "--fusion-background-output",
        "bg.tsv",
        "sample_id\tgene_a\tgene_b\tfilter",
    ),
    (
        "--fusion-molecules-output",
        "mol.tsv",
        "sample_id\tgene_a\tgene_b\tcontig\tqname",
    ),
    (
        "--breakpoints-output",
        "bp.tsv",
        "fusion\tgene_a\tchrom_a\tbreakpoint_a",
    ),
    ("--fusion-html-report", "r.html", "<!doctype html>"),
    (
        "--fusion-junction-calls",
        "junc.tsv",
        "sample_id\tgene_a\tgene_b\tchrom_a",
    ),
];

#[test]
fn fusions_writes_each_output_the_options_name_with_its_documented_header() {
    let r = fusion_run(0);
    let (rk, rp) = r.reference_artifacts();
    let dir = r.fx.path("outputs");
    std::fs::create_dir_all(&dir).unwrap();
    let mut owned: Vec<String> = vec![];
    for (flag, name, _) in OUTPUTS {
        owned.extend([flag.to_string(), s(&dir.join(name)).to_string()]);
    }
    let reads = dir.join("reads.bam");
    let contigs = dir.join("contigs.fa");
    owned.extend(["--reads-output".into(), s(&reads).into()]);
    owned.extend(["--fusion-contigs-output".into(), s(&contigs).into()]);
    owned.extend([
        "--reference".into(),
        s(&r.fx.fasta).into(),
        "--reference-kmers".into(),
        s(&rk).into(),
        "--reference-positions".into(),
        s(&rp).into(),
    ]);
    let refs: Vec<&str> = owned.iter().map(String::as_str).collect();
    r.ok(&refs);
    for (flag, name, head) in OUTPUTS {
        let text =
            std::fs::read_to_string(dir.join(name)).unwrap_or_else(|e| panic!("{flag}: {e}"));
        assert!(
            text.lines().next().unwrap_or("").starts_with(head),
            "{flag} ({name}) starts {:?}",
            text.lines().next()
        );
    }
    assert!(contigs.exists(), "--fusion-contigs-output");
    // The evidence BAM tags each read of the called pair `FX:Z:GENEA::GENEB`.
    {
        use rust_htslib::bam::{self, Read};
        let mut rd = bam::Reader::from_path(&reads).unwrap();
        let tags: Vec<String> = rd
            .records()
            .map(|x| match x.unwrap().aux(b"FX") {
                Ok(bam::record::Aux::String(t)) => t.to_string(),
                other => panic!("no FX tag: {other:?}"),
            })
            .collect();
        assert_eq!(tags, vec!["GENEA::GENEB", "GENEA::GENEB"]);
    }
}

#[test]
fn fusions_qc_output_names_the_sample_and_the_calls_tsv_has_the_called_pair() {
    let r = fusion_run(0);
    let qc = r.fx.path("qc.json");
    r.ok(&["--fusion-qc-output", s(&qc)]);
    let v: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(&qc).unwrap()).unwrap();
    assert!(v.to_string().contains("S1"), "{v}");
}

#[test]
fn fusions_kmer_hits_output_lists_each_hit_of_the_fragments_reads() {
    let r = fusion_run(0);
    let hits = r.fx.path("hits.tsv");
    r.ok(&["--kmer-hits-output", s(&hits)]);
    let rows = tsv_rows(&hits);
    // Two reads of 38 windows each.
    assert_eq!(rows.len(), 76);
    assert!(rows.iter().all(|x| x["read_name"] == "frag1"));
    let genes: std::collections::HashSet<&str> =
        rows.iter().map(|x| x["gene_matched"].as_str()).collect();
    assert_eq!(genes, ["GENEA", "GENEB"].into_iter().collect());
}

#[test]
fn fusions_fusion_fragments_output_has_a_row_per_read_of_a_supporting_fragment() {
    let r = fusion_run(0);
    let frags = r.fx.path("frags.tsv");
    r.ok(&["--fusion-fragments-output", s(&frags)]);
    let rows = tsv_rows(&frags);
    assert_eq!(rows.len(), 2);
    assert!(rows
        .iter()
        .all(|x| x["gene_a"] == "GENEA" && x["gene_b"] == "GENEB"));
}

#[test]
fn fusions_vcf_output_needs_a_reference_and_writes_a_vcf_with_one() {
    let r = fusion_run(0);
    let vcf = r.fx.path("calls.vcf");
    let o = r.run(&["--vcf-output", s(&vcf)]);
    assert!(!o.status.success());
    assert!(log(&o).contains("--reference"), "{}", log(&o));
    r.ok(&["--vcf-output", s(&vcf), "--reference", s(&r.fx.fasta)]);
    let text = std::fs::read_to_string(&vcf).unwrap();
    assert!(text.starts_with("##fileformat=VCFv4.2"));
    assert!(text.lines().any(|l| l.starts_with("#CHROM")));
}

#[test]
fn fusions_vcf_pass_only_writes_the_calls_scope_in_the_vcf_header() {
    let r = fusion_run(0);
    let vcf = r.fx.path("calls.vcf");
    let scope = |extra: &[&str]| {
        let mut args = vec!["--vcf-output", s(&vcf), "--reference", s(&r.fx.fasta)];
        args.extend_from_slice(extra);
        r.ok(&args);
        std::fs::read_to_string(&vcf)
            .unwrap()
            .lines()
            .find(|l| l.starts_with("##kintsugi_vcf_scope="))
            .unwrap()
            .to_string()
    };
    let judged = scope(&[]);
    assert!(!judged.contains("Written with --vcf-pass-only"), "{judged}");
    let calls = scope(&["--vcf-pass-only"]);
    assert!(calls.contains("Written with --vcf-pass-only"), "{calls}");
    assert_eq!(r.provenance()["vcf_pass_only"], "true");
}

#[test]
fn fusions_vcf_breakends_needs_a_vcf_output_and_is_recorded() {
    let r = fusion_run(0);
    let vcf = r.fx.path("calls.vcf");
    r.ok(&[
        "--vcf-output",
        s(&vcf),
        "--reference",
        s(&r.fx.fasta),
        "--vcf-breakends",
    ]);
    assert_eq!(r.provenance()["vcf_breakends"], "true");
}

#[test]
fn fusions_fusion_vaf_output_is_refused_for_fastq_input() {
    let r = fusion_run(0);
    let g = &r.fx.genome;
    let fq = r.fx.path("r.fq");
    std::fs::write(
        &fq,
        format!("@frag1\n{}\n+\n{}\n", &g[150..210], "I".repeat(60)),
    )
    .unwrap();
    let out = r.fx.path("fq.parquet");
    let o = common::run_fusions(&[
        "--fastq",
        s(&fq),
        "--sample-id",
        "S1",
        "--index",
        s(&r.fx.index),
        "--output",
        s(&out),
        "--fusion-vaf-output",
        s(&r.fx.path("vaf.tsv")),
    ]);
    assert!(!o.status.success());
    assert!(log(&o).contains("fusion-vaf-output"), "{}", log(&o));
}

#[test]
fn fusions_fusion_novel_kmers_output_needs_the_reference_kmers() {
    let r = fusion_run(0);
    let o = r.run(&["--fusion-novel-kmers-output", s(&r.fx.path("novel.tsv"))]);
    assert!(!o.status.success());
    assert!(log(&o).contains("needs --reference-kmers"), "{}", log(&o));
}

#[test]
fn fusions_min_novel_run_and_molecules_min_span_only_choose_rows_of_their_outputs() {
    let r = fusion_run(0);
    let (rk, rp) = r.reference_artifacts();
    let novel = r.fx.path("novel.tsv");
    let mol = r.fx.path("mol.tsv");
    r.ok(&[
        "--reference",
        s(&r.fx.fasta),
        "--reference-kmers",
        s(&rk),
        "--reference-positions",
        s(&rp),
        "--fusion-novel-kmers-output",
        s(&novel),
        "--min-novel-run",
        "1000",
        "--fusion-molecules-output",
        s(&mol),
        "--molecules-min-span",
        "1000",
    ]);
    assert_eq!(tsv_rows(&novel).len(), 0);
    assert_eq!(tsv_rows(&mol).len(), 0);
    let p = r.provenance();
    assert!(!p.contains_key("min_novel_run") && !p.contains_key("molecules_min_span"));
}

#[test]
fn fusions_require_artifact_fingerprints_refuses_a_positions_sidecar_at_another_stride() {
    let r = fusion_run(0);
    let (rk, rp) = r.reference_artifacts();
    let args = |flag: &'static str| {
        vec![
            "--reference",
            s(&r.fx.fasta),
            "--reference-kmers",
            s(&rk),
            "--reference-positions",
            s(&rp),
            "--require-artifact-fingerprints",
            flag,
        ]
    };
    let strict = r.run(&args("true"));
    assert!(!strict.status.success());
    assert!(
        log(&strict).contains("sample_mod") || log(&strict).contains("stride"),
        "{}",
        log(&strict)
    );
    r.ok(&args("false"));
    assert_eq!(r.provenance()["require_artifact_fingerprints"], "false");
}

/// The recorded value of each call-changing option the run was given a non-default value of.
#[test]
fn fusions_records_every_call_changing_option_at_the_value_it_was_given() {
    let r = fusion_run(0);
    let (rk, rp) = r.reference_artifacts();
    let gtf = r.fx.gtf.clone();
    let cyto = r.fx.path("cyto.txt");
    let mane = r.fx.path("mane.txt");
    std::fs::write(&cyto, "chr1\t0\t1000\tp11\tgneg\n").unwrap();
    std::fs::write(&mane, "").unwrap();
    let given: &[(&str, &str, &str)] = &[
        ("--min-kmer-hits", "2", "min_kmer_hits"),
        ("--min-coherent-fragments", "1", "min_coherent_fragments"),
        ("--min-anchor-kmers", "4", "min_anchor_kmers"),
        (
            "--min-junction-spanning-molecules",
            "5",
            "min_junction_spanning_molecules",
        ),
        (
            "--junction-straddle-max-insert",
            "600",
            "junction_straddle_max_insert",
        ),
        ("--min-contig-molecules", "2", "min_contig_molecules"),
        ("--max-contig-mm-rate", "0.02", "max_contig_mm_rate"),
        ("--min-arm-kmer-run", "7", "min_arm_kmer_run"),
        ("--anatomy-pad", "1000", "anatomy_pad"),
        ("--require-breakpoint", "false", "require_breakpoint"),
        ("--min-distinct-starts", "3", "min_distinct_starts"),
        ("--max-contig-dup-ratio", "0.5", "max_contig_dup_ratio"),
        ("--junction-boundaries", "false", "junction_boundaries"),
        ("--seed-novel-first", "false", "seed_novel_first"),
        ("--fusion-repool-flips", "7", "fusion_repool_flips"),
        (
            "--fusion-repool-mismatches",
            "11",
            "fusion_repool_mismatches",
        ),
        ("--marker-metrics", "false", "marker_metrics"),
        ("--marker-support", "false", "marker_support"),
        ("--second-pass", "false", "second_pass"),
        ("--second-pass-min-block", "12", "second_pass_min_block"),
        (
            "--second-pass-min-crossing-windows",
            "9",
            "second_pass_min_crossing_windows",
        ),
        (
            "--second-pass-max-recruit-molecules",
            "20",
            "second_pass_max_recruit_molecules",
        ),
        (
            "--second-pass-min-recruit-molecules",
            "3",
            "second_pass_min_recruit_molecules",
        ),
        ("--breakends", "false", "breakends"),
        ("--breakend-min-molecules", "5", "breakend_min_molecules"),
        (
            "--breakend-min-straddle-block",
            "10",
            "breakend_min_straddle_block",
        ),
        ("--breakend-max-per-gene", "2", "breakend_max_per_gene"),
        ("--bridge-max-span", "50000", "bridge_max_span"),
        (
            "--bridge-min-arm-molecules",
            "7",
            "bridge_min_arm_molecules",
        ),
        (
            "--bridge-min-verified-arm-molecules",
            "2",
            "bridge_min_verified_arm_molecules",
        ),
        ("--breakend-names", "false", "breakend_names"),
        ("--breakend-name-margin", "3", "breakend_name_margin"),
        (
            "--breakend-name-min-molecules",
            "9",
            "breakend_name_min_molecules",
        ),
        ("--skip-version-check", "", "skip_version_check"),
    ];
    let mut owned: Vec<String> = vec![
        "--reference".into(),
        s(&r.fx.fasta).into(),
        "--reference-kmers".into(),
        s(&rk).into(),
        "--reference-positions".into(),
        s(&rp).into(),
        "--gene-annotation".into(),
        s(&gtf).into(),
        "--cytobands".into(),
        s(&cyto).into(),
        "--mane-summary".into(),
        s(&mane).into(),
    ];
    for (flag, value, _) in given {
        owned.push(flag.to_string());
        if !value.is_empty() {
            owned.push(value.to_string());
        }
    }
    let refs: Vec<&str> = owned.iter().map(String::as_str).collect();
    r.ok(&refs);
    let p = r.provenance();
    for (flag, value, key) in given {
        let recorded = p[*key].as_str().unwrap_or_else(|| panic!("{key} missing"));
        let want = if value.is_empty() { "true" } else { value };
        assert_eq!(recorded, want, "{flag}");
    }
    for (key, name) in [
        ("input_reference_kmers", "rk.duckdb"),
        ("input_reference_positions", "rp.duckdb"),
        ("input_gene_annotation", "genes.gtf"),
        ("input_cytobands", "cyto.txt"),
        ("input_mane_summary", "mane.txt"),
    ] {
        assert!(
            p[key].as_str().unwrap().ends_with(name),
            "{key}: {}",
            p[key]
        );
    }
}

#[test]
fn fusions_max_kmer_copies_and_emit_unique_anchor_need_genome_copy_counts_in_the_index() {
    let r = fusion_run(0);
    for extra in [
        &["--max-kmer-copies", "3"][..],
        &["--emit-unique-anchor"][..],
    ] {
        let o = r.run(extra);
        assert!(!o.status.success(), "{extra:?}");
        assert!(
            log(&o).contains("genome copy counts"),
            "{extra:?}: {}",
            log(&o)
        );
    }
    ok_out(&r.fx.build(&["--check-genome-uniqueness"]));
    r.ok(&["--max-kmer-copies", "3", "--emit-unique-anchor"]);
    let p = r.provenance();
    assert_eq!(p["max_kmer_copies"], "3");
    assert_eq!(p["emit_unique_anchor"], "true");
}

#[test]
fn fusions_second_pass_and_breakends_follow_the_reference_kmers_unless_set() {
    let r = fusion_run(0);
    r.ok(&[]);
    assert_eq!(r.provenance()["second_pass"], "false");
    assert_eq!(r.provenance()["breakends"], "false");
    let (rk, rp) = r.reference_artifacts();
    r.ok(&[
        "--reference",
        s(&r.fx.fasta),
        "--reference-kmers",
        s(&rk),
        "--reference-positions",
        s(&rp),
    ]);
    assert_eq!(r.provenance()["second_pass"], "true");
    assert_eq!(r.provenance()["breakends"], "true");
    assert_eq!(r.provenance()["breakend_names"], "true");
}

#[test]
fn fusions_breakend_placement_sa_is_refused_by_the_run() {
    let r = fusion_run(0);
    let o = r.run(&["--breakend-placement", "sa"]);
    assert!(!o.status.success());
    assert!(log(&o).contains("sa"), "{}", log(&o));
}

#[test]
fn fusions_second_pass_true_without_reference_kmers_is_an_error() {
    let r = fusion_run(0);
    let o = r.run(&["--second-pass", "true"]);
    assert!(!o.status.success());
    assert!(log(&o).contains("--reference-kmers"), "{}", log(&o));
}

#[test]
fn fusions_reference_positions_without_the_reference_kmers_is_refused_at_parse() {
    let r = fusion_run(0);
    let o = r.run(&["--reference-positions", s(&r.fx.path("rp.duckdb"))]);
    assert_eq!(o.status.code(), Some(2));
    assert!(stderr(&o).contains("--reference-kmers"), "{}", stderr(&o));
}

#[test]
fn fusions_fusion_pool_fastq_writes_the_reads_of_the_named_pair_in_their_original_orientation() {
    let r = fusion_run(0);
    let pool = r.fx.path("pool.fq");
    r.ok(&[
        "--fusion-pool-fastq",
        s(&pool),
        "--fusion-pool-pair",
        "GENEB::GENEA",
    ]);
    let text = std::fs::read_to_string(&pool).unwrap();
    let lines: Vec<&str> = text.lines().collect();
    assert_eq!(lines.len(), 8, "{text}");
    let mut records: Vec<(&str, &str)> = lines.chunks(4).map(|c| (c[0], c[1])).collect();
    records.sort();
    let g = &r.fx.genome;
    assert_eq!(records[0], ("@frag1/1", &g[150..210]));
    assert_eq!(records[1], ("@frag1/2", &g[650..710]));
}

#[test]
fn fusions_fusion_pool_fastq_and_pair_need_one_another() {
    let r = fusion_run(0);
    let pool = r.fx.path("pool.fq");
    let o = r.run(&["--fusion-pool-fastq", s(&pool)]);
    assert!(!o.status.success());
    assert!(log(&o).contains("--fusion-pool-pair"), "{}", log(&o));
    let o = r.run(&["--fusion-pool-pair", "GENEA::GENEB"]);
    assert!(!o.status.success());
    assert!(log(&o).contains("--fusion-pool-fastq"), "{}", log(&o));
}

#[test]
fn fusions_report_pileup_min_fragments_is_emit_only() {
    let r = fusion_run(0);
    let (small, big) = (r.fx.path("a.html"), r.fx.path("b.html"));
    let base = r.calls(&["--fusion-html-report", s(&small)]);
    let raised = r.calls(&[
        "--fusion-html-report",
        s(&big),
        "--report-pileup-min-fragments",
        "5",
    ]);
    assert_eq!(base, raised, "the calls do not change");
    assert!(std::fs::read_to_string(&big)
        .unwrap()
        .starts_with("<!doctype html>"));
}

#[test]
fn fusions_bridge_min_partner_molecules_is_accepted_and_changes_no_call() {
    let r = fusion_run(0);
    let base = r.calls(&[]);
    let with = r.calls(&["--bridge-min-partner-molecules", "5"]);
    assert_eq!(base, with);
}

// ─── genotype ──────────────────────────────────────────────────────────────────────────────────

/// A diagnostic run's novel-runs and junction-calls rows for a GENEA::GENEB junction: the 40-base
/// signature is the last 20 bases of GENEA's end (chr1 breakpoint 400) joined to the first 20 of
/// GENEB (breakpoint 600), a novel run at offset 20 of an 80-base contig whose junction is at 40.
struct Gt {
    fx: Fx,
    novel: PathBuf,
    junctions: PathBuf,
    junction_seq: String,
}

fn genotype_fixture() -> Gt {
    let fx = Fx::new(Parts::basic());
    let g = &fx.genome;
    let junction_seq = format!("{}{}", &g[380..400], &g[600..620]);
    let novel = fx.path("dx.novel.tsv");
    std::fs::write(
        &novel,
        format!(
            "sample_id\tgene_a\tgene_b\tcontig\trole\tcontig_filter\toffset\tn_kmers\tseq\n\
             DX\tGENEA\tGENEB\t0\tjunction\tPASS\t20\t18\t{junction_seq}\n"
        ),
    )
    .unwrap();
    let junctions = fx.path("dx.junctions.tsv");
    std::fs::write(
        &junctions,
        "sample_id\tgene_a\tgene_b\tchrom_a\tbreakpoint_a\tchrom_b\tbreakpoint_b\tisoform\t\
         n_isoforms\tcontig_idx\tcontig_len\tjunction_offset\tn_spanning\tn_contigs_merged\t\
         supporting_fragments\tpair_filter\tjunction_filter\tjunction_pass\tbp_a_modal_n\tbp_b_modal_n\tjunction_interval\n\
         DX\tGENEA\tGENEB\tchr1\t400\tchr1\t600\t0\t1\t0\t80\t40\t9\t1\t9\tPASS\tPASS\ttrue\t9\t9\t39-40\n",
    )
    .unwrap();
    Gt {
        fx,
        novel,
        junctions,
        junction_seq,
    }
}

impl Gt {
    /// A BAM of `n` junction fragments (one read each, 60 bases: 10 more of GENEA, the signature
    /// and 10 more of GENEB).
    fn bam(&self, n: usize) -> PathBuf {
        let g = &self.fx.genome;
        let read = format!("{}{}{}", &g[370..380], self.junction_seq, &g[620..630]);
        let names: Vec<&'static str> = ["m0", "m1", "m2", "m3", "m4", "m5", "m6", "m7"]
            .into_iter()
            .take(n)
            .collect();
        let recs: Vec<Rec> = names.iter().map(|nm| rec(nm, &read, 4, -1, 0)).collect();
        let bam = self.fx.path(&format!("junction{n}.bam"));
        write_bam(&bam, g.len(), "S1", &recs);
        bam
    }

    fn run(&self, input: &[&str], extra: &[&str], tag: &str) -> (std::process::Output, PathBuf) {
        let out = self.fx.path(&format!("{tag}.tsv"));
        let mut args = vec![
            "genotype",
            "--novel",
            s(&self.novel),
            "--junctions",
            s(&self.junctions),
            "--output",
            s(&out),
        ];
        args.extend_from_slice(input);
        args.extend_from_slice(extra);
        (run_kintsugi(&args), out)
    }
}

fn genotype_rows(path: &Path) -> Vec<std::collections::HashMap<String, String>> {
    let text = std::fs::read_to_string(path).unwrap();
    let body: String = text
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| format!("{l}\n"))
        .collect();
    let tmp = path.with_extension("body.tsv");
    std::fs::write(&tmp, body).unwrap();
    tsv_rows(&tmp)
}

/// The row of a genotype run's TSV (one signature per run here).
fn verdict_row(
    gt: &Gt,
    input: &[&str],
    extra: &[&str],
) -> std::collections::HashMap<String, String> {
    let (o, out) = gt.run(input, extra, "t");
    assert!(
        o.status.success(),
        "genotype {input:?} {extra:?}: {}",
        log(&o)
    );
    let mut rows = genotype_rows(&out);
    assert_eq!(rows.len(), 1);
    rows.remove(0)
}

#[test]
fn genotype_detects_a_signature_carried_by_enough_fragments_in_a_bam() {
    let gt = genotype_fixture();
    let bam = gt.bam(5);
    let row = verdict_row(&gt, &["--bam", s(&bam)], &[]);
    assert_eq!(row["pair"], "GENEA::GENEB");
    assert_eq!(row["verdict"], "detected");
    assert_eq!(row["frags_qualifying"], "5");
    // 40 bases of signature give 18 windows of 23, all of which span the junction.
    assert_eq!(row["kmers_total"], "18");
    assert_eq!(row["max_block"], "18");
    assert_eq!(row["sample_id"], "S1");
}

#[test]
fn genotype_min_fragments_is_the_floor_on_qualifying_fragments_for_detected() {
    let gt = genotype_fixture();
    let bam = gt.bam(2);
    assert_eq!(
        verdict_row(&gt, &["--bam", s(&bam)], &[])["verdict"],
        "trace"
    );
    let at = verdict_row(&gt, &["--bam", s(&bam)], &["--min-fragments", "2"]);
    assert_eq!(at["verdict"], "detected");
    let above = verdict_row(&gt, &["--bam", s(&bam)], &["--min-fragments", "3"]);
    assert_eq!(above["verdict"], "trace");
}

#[test]
fn genotype_min_fragments_zero_reads_detected_without_a_qualifying_fragment() {
    let gt = genotype_fixture();
    let bam = gt.fx.path("other.bam");
    write_bam(
        &bam,
        gt.fx.genome.len(),
        "S1",
        &[rec("x", &gt.fx.genome[800..860], 4, -1, 0)],
    );
    assert_eq!(
        verdict_row(&gt, &["--bam", s(&bam)], &[])["verdict"],
        "not_detected"
    );
    let zero = verdict_row(&gt, &["--bam", s(&bam)], &["--min-fragments", "0"]);
    assert_eq!(zero["verdict"], "detected");
    assert_eq!(zero["frags_qualifying"], "0");
}

#[test]
fn genotype_min_kmer_block_is_the_run_of_consecutive_kmers_a_fragment_needs() {
    let gt = genotype_fixture();
    let bam = gt.bam(5);
    let at = verdict_row(&gt, &["--bam", s(&bam)], &["--min-kmer-block", "18"]);
    assert_eq!(at["verdict"], "detected");
    // No run of 19 consecutive k-mers exists in an 18-window signature.
    let above = verdict_row(&gt, &["--bam", s(&bam)], &["--min-kmer-block", "19"]);
    assert_eq!(above["verdict"], "unassessable");
}

#[test]
fn genotype_kmer_size_must_be_the_k_of_the_novel_runs() {
    let gt = genotype_fixture();
    let bam = gt.bam(5);
    let (o, out) = gt.run(&["--bam", s(&bam)], &["--kmer-size", "21"], "k21");
    assert!(!o.status.success());
    assert!(stderr(&o).contains("--kmer-size"), "{}", stderr(&o));
    assert!(!out.exists());
}

#[test]
fn genotype_fastq_reads_the_sample_from_fastq_files() {
    let gt = genotype_fixture();
    let g = &gt.fx.genome;
    let read = format!("{}{}{}", &g[370..380], gt.junction_seq, &g[620..630]);
    let fq = gt.fx.path("r.fq");
    let mut text = String::new();
    for n in 0..4 {
        text.push_str(&format!("@m{n}\n{read}\n+\n{}\n", "I".repeat(read.len())));
    }
    std::fs::write(&fq, text).unwrap();
    let row = verdict_row(&gt, &["--fastq", s(&fq)], &["--sample-id", "FQ1"]);
    assert_eq!(row["verdict"], "detected");
    assert_eq!(row["frags_qualifying"], "4");
    assert_eq!(row["sample_id"], "FQ1");
}

#[test]
fn genotype_sample_id_names_the_sample_in_the_row() {
    let gt = genotype_fixture();
    let bam = gt.bam(3);
    let row = verdict_row(&gt, &["--bam", s(&bam)], &["--sample-id", "RENAMED"]);
    assert_eq!(row["sample_id"], "RENAMED");
}

#[test]
fn genotype_pair_picks_one_gene_pair_whatever_the_order_given() {
    let gt = genotype_fixture();
    let bam = gt.bam(3);
    for pair in ["GENEA::GENEB", "GENEB::GENEA"] {
        let row = verdict_row(&gt, &["--bam", s(&bam)], &["--pair", pair]);
        assert_eq!(row["pair"], "GENEA::GENEB", "{pair}");
    }
    let (o, _) = gt.run(&["--bam", s(&bam)], &["--pair", "NOSUCH::PAIR"], "np");
    assert!(!o.status.success());
}

#[test]
fn genotype_contig_builds_the_signature_from_that_contig_whatever_its_verdict() {
    let gt = genotype_fixture();
    let bam = gt.bam(3);
    let row = verdict_row(
        &gt,
        &["--bam", s(&bam)],
        &["--pair", "GENEA::GENEB", "--contig", "0"],
    );
    assert_eq!(row["verdict"], "detected");
    assert!(
        row["source_contigs"].starts_with("0:"),
        "{}",
        row["source_contigs"]
    );
    let (o, _) = gt.run(
        &["--bam", s(&bam)],
        &["--pair", "GENEA::GENEB", "--contig", "7"],
        "c7",
    );
    assert!(!o.status.success());
}

#[test]
fn genotype_contigs_brings_in_the_runs_of_a_sibling_contig_the_junction_table_does_not_list() {
    let gt = genotype_fixture();
    let bam = gt.bam(5);
    // A second junction contig of the same pair, merged away in the junction table (which names
    // only contig 0): its run is read only when the contigs FASTA gives its junction position.
    let novel = std::fs::read_to_string(&gt.novel).unwrap();
    let row = novel
        .lines()
        .nth(1)
        .unwrap()
        .replace("\t0\tjunction", "\t1\tjunction");
    let two = gt.fx.path("two.novel.tsv");
    std::fs::write(&two, format!("{novel}{row}\n")).unwrap();
    let fa = gt.fx.path("contigs.fa");
    std::fs::write(
        &fa,
        ">DX GENEA::GENEB filter=PASS contig=1 role=junction junction=40 junction_interval=39-40\nACGT\n",
    )
    .unwrap();
    let run = |extra: &[&str]| {
        let out = gt.fx.path("sib.tsv");
        let mut args = vec![
            "genotype",
            "--novel",
            s(&two),
            "--junctions",
            s(&gt.junctions),
            "--bam",
            s(&bam),
            "--output",
            s(&out),
        ];
        args.extend_from_slice(extra);
        ok(&args);
        genotype_rows(&out).remove(0)
    };
    assert_eq!(run(&[])["source_contigs"], "0:PASS");
    let with = run(&["--contigs", s(&fa)]);
    assert_eq!(with["source_contigs"], "0:PASS;1:PASS");
}

#[test]
fn genotype_control_subtracts_the_kmers_of_an_unrelated_library_from_the_signature() {
    let gt = genotype_fixture();
    let bam = gt.bam(5);
    // A control that holds the signature's own k-mers empties the signature.
    let row = verdict_row(&gt, &["--bam", s(&bam)], &["--control", s(&gt.novel)]);
    assert_eq!(row["verdict"], "unassessable");
    assert_eq!(row["subtracted_kmers"], "18");
    assert_eq!(row["kmers_total"], "0");
}

impl Gt {
    /// A BAM of `n` fragments that carry the junction with one base wrong at the base just before
    /// it, which destroys every signature k-mer (each of the 18 windows covers that base).
    fn broken_bam(&self, n: usize) -> PathBuf {
        let g = &self.fx.genome;
        let mut read = format!("{}{}{}", &g[370..380], self.junction_seq, &g[620..630]);
        let at = 10 + 19;
        let wrong = if &read[at..at + 1] == "A" { "C" } else { "A" };
        read.replace_range(at..at + 1, wrong);
        let names = ["m0", "m1", "m2", "m3", "m4", "m5"];
        let recs: Vec<Rec> = names
            .iter()
            .take(n)
            .map(|nm| rec(nm, &read, 4, -1, 0))
            .collect();
        let bam = self.fx.path(&format!("broken{n}.bam"));
        write_bam(&bam, g.len(), "S1", &recs);
        bam
    }
}

#[test]
fn genotype_reference_adds_the_error_recovery_columns() {
    let gt = genotype_fixture();
    let bam = gt.broken_bam(4);
    let without = verdict_row(&gt, &["--bam", s(&bam)], &[]);
    assert_eq!(without["recovered_frags"], "NA");
    assert_eq!(without["frags_qualifying"], "0");
    // The arm windows must not both hold both flanks: with the default window of 500 the two
    // breakpoints, 200 bases apart, share one region and the arms are ambiguous.
    let with = verdict_row(
        &gt,
        &["--bam", s(&bam)],
        &["--reference", s(&gt.fx.fasta), "--arm-window", "100"],
    );
    assert_eq!(with["recovered_frags"], "4");
    assert_eq!(with["mate_corroborated"], "0");
    assert_eq!(with["gap_straddlers"], "0");
    let ambiguous = verdict_row(&gt, &["--bam", s(&bam)], &["--reference", s(&gt.fx.fasta)]);
    assert_eq!(ambiguous["recovered_frags"], "NA");
}

#[test]
fn genotype_max_recovery_mm_is_the_mismatches_a_recovered_read_may_have() {
    let gt = genotype_fixture();
    let bam = gt.broken_bam(4);
    let reference = ["--reference", s(&gt.fx.fasta), "--arm-window", "100"];
    let mut at = reference.to_vec();
    at.extend(["--max-recovery-mm", "1"]);
    assert_eq!(
        verdict_row(&gt, &["--bam", s(&bam)], &at)["recovered_frags"],
        "4"
    );
    let mut below = reference.to_vec();
    below.extend(["--max-recovery-mm", "0"]);
    assert_eq!(
        verdict_row(&gt, &["--bam", s(&bam)], &below)["recovered_frags"],
        "0"
    );
}

#[test]
fn genotype_min_recovery_cross_is_the_bases_a_recovered_read_must_cross_the_boundary() {
    let gt = genotype_fixture();
    let bam = gt.broken_bam(4);
    let reference = ["--reference", s(&gt.fx.fasta), "--arm-window", "100"];
    // The read holds 30 bases on each side of the junction, less the microhomology between the
    // two arms (a base or two at most for these unrelated sequences).
    let mut at = reference.to_vec();
    at.extend(["--min-recovery-cross", "20"]);
    assert_eq!(
        verdict_row(&gt, &["--bam", s(&bam)], &at)["recovered_frags"],
        "4"
    );
    let mut above = reference.to_vec();
    above.extend(["--min-recovery-cross", "31"]);
    assert_eq!(
        verdict_row(&gt, &["--bam", s(&bam)], &above)["recovered_frags"],
        "0"
    );
}

#[test]
fn genotype_arm_window_and_min_arm_kmers_are_recorded_with_the_reference() {
    let gt = genotype_fixture();
    let bam = gt.bam(5);
    let (o, out) = gt.run(
        &["--bam", s(&bam)],
        &[
            "--reference",
            s(&gt.fx.fasta),
            "--arm-window",
            "120",
            "--min-arm-kmers",
            "12",
        ],
        "arm",
    );
    assert!(o.status.success(), "{}", log(&o));
    let text = std::fs::read_to_string(&out).unwrap();
    assert!(
        text.lines()
            .any(|l| l.starts_with("# reference:")
                && l.ends_with("(arm_window=120 min_arm_kmers=12)")),
        "{text}"
    );
}

#[test]
fn genotype_html_report_writes_a_self_contained_page() {
    let gt = genotype_fixture();
    let bam = gt.bam(5);
    let html = gt.fx.path("report.html");
    verdict_row(&gt, &["--bam", s(&bam)], &["--html-report", s(&html)]);
    let text = std::fs::read_to_string(&html).unwrap();
    assert!(
        text.starts_with("<!doctype html>") || text.starts_with("<!DOCTYPE html>"),
        "{}",
        &text[..40]
    );
    assert!(text.contains("GENEA::GENEB"));
}

#[test]
fn genotype_needs_a_bam_or_fastq_and_a_signature_source() {
    let gt = genotype_fixture();
    let (o, _) = gt.run(&[], &[], "none");
    assert_eq!(o.status.code(), Some(2));
    assert!(stderr(&o).contains("--bam"), "{}", stderr(&o));
}

// ─── diagnose-fusion ───────────────────────────────────────────────────────────────────────────

/// The evidence BAM of a `fusions --reads-output` run on one fragment whose read 1 is 30 bases
/// of GENEA then 30 of GENEB (8 windows of each gene's k-mers, none in between that match) and
/// whose read 2 lies in GENEB.
fn diagnose_fixture() -> (FusionRun, PathBuf) {
    let r = fusion_run_with(|g| {
        let junction = format!("{}{}", &g[150..180], &g[650..680]);
        vec![
            rec("frag1", &junction, 1 | 4 | 8 | 64, -1, 0),
            rec("frag1", &g[700..760], 1 | 4 | 8 | 128, -1, 0),
        ]
    });
    let reads = r.fx.path("ev.bam");
    r.ok(&["--reads-output", s(&reads)]);
    (r, reads)
}

fn diagnose_args<'a>(r: &'a FusionRun, reads: &'a Path, extra: &[&'a str]) -> Vec<&'a str> {
    let mut v = vec![
        "diagnose-fusion",
        "--reads",
        s(reads),
        "--index",
        s(&r.fx.index),
        "--gene-a",
        "GENEA",
        "--gene-b",
        "GENEB",
    ];
    v.extend_from_slice(extra);
    v
}

#[test]
fn diagnose_fusion_prints_the_report_to_stdout_by_default() {
    let (r, reads) = diagnose_fixture();
    let out = stdout(&ok(&diagnose_args(&r, &reads, &[])));
    assert!(out.contains("diagnose-fusion: GENEA::GENEB"), "{out}");
    assert!(out.contains("fragments (FX=GENEA::GENEB): 1"), "{out}");
    assert!(out.contains("evidence reads: 2"), "{out}");
    assert!(
        out.contains("spanning reads (k-mers from both genes): 1"),
        "{out}"
    );
    assert!(out.contains("k=23   min_anchor=3"), "{out}");
    assert!(
        out.contains("  coherent (disjoint A->B blocks = junction-like): 1"),
        "{out}"
    );
}

#[test]
fn diagnose_fusion_min_anchor_is_the_floor_on_k_mers_from_each_gene() {
    let (r, reads) = diagnose_fixture();
    let at = stdout(&ok(&diagnose_args(&r, &reads, &["--min-anchor", "8"])));
    assert!(at.contains("min_anchor=8"), "{at}");
    assert!(
        at.contains("  coherent (disjoint A->B blocks = junction-like): 1"),
        "{at}"
    );
    let above = stdout(&ok(&diagnose_args(&r, &reads, &["--min-anchor", "9"])));
    assert!(above.contains("min_anchor=9"), "{above}");
    assert!(
        above.contains("  coherent (disjoint A->B blocks = junction-like): 0"),
        "{above}"
    );
    assert!(
        above.contains("  interleaved (overlapping/short anchor = homology-like): 1"),
        "{above}"
    );
}

#[test]
fn diagnose_fusion_output_writes_the_report_to_a_file() {
    let (r, reads) = diagnose_fixture();
    let report = r.fx.path("report.txt");
    let o = ok(&diagnose_args(&r, &reads, &["--output", s(&report)]));
    assert!(!stdout(&o).contains("== Summary =="));
    let text = std::fs::read_to_string(&report).unwrap();
    assert!(text.starts_with("diagnose-fusion: GENEA::GENEB"), "{text}");
    assert!(text.contains("== Summary =="));
}

#[test]
fn diagnose_fusion_short_o_names_the_report_file() {
    let (r, reads) = diagnose_fixture();
    let report = r.fx.path("short.txt");
    let mut args = diagnose_args(&r, &reads, &[]);
    args.extend(["-o", s(&report)]);
    ok(&args);
    assert!(std::fs::read_to_string(&report)
        .unwrap()
        .contains("== Summary =="));
}

#[test]
fn diagnose_fusion_per_read_output_lists_every_evidence_read() {
    let (r, reads) = diagnose_fixture();
    let tsv = r.fx.path("per-read.tsv");
    let out = stdout(&ok(&diagnose_args(
        &r,
        &reads,
        &["--per-read-output", s(&tsv)],
    )));
    assert!(out.contains("Per-read k-mer layout written to"), "{out}");
    let rows = tsv_rows(&tsv);
    assert_eq!(rows.len(), 2);
    let spanning = rows
        .iter()
        .find(|x| x["spanning"] == "true" || x["spanning"] == "1")
        .unwrap();
    assert_eq!(spanning["a_count"], "8");
    assert_eq!(spanning["b_count"], "8");
    let default = stdout(&ok(&diagnose_args(&r, &reads, &[])));
    assert!(
        default.contains("first 15 reads; --per-read-output for all"),
        "{default}"
    );
}

#[test]
fn diagnose_fusion_reference_is_accepted_with_a_bam() {
    let (r, reads) = diagnose_fixture();
    let out = stdout(&ok(&diagnose_args(
        &r,
        &reads,
        &["--reference", s(&r.fx.fasta)],
    )));
    assert!(out.contains("== Summary =="), "{out}");
    let mut args = diagnose_args(&r, &reads, &[]);
    args.extend(["-r", s(&r.fx.fasta)]);
    ok(&args);
}

#[test]
fn diagnose_fusion_kmer_size_must_be_the_k_of_the_index() {
    let (r, reads) = diagnose_fixture();
    let e = fails(&diagnose_args(&r, &reads, &["--kmer-size", "21"]));
    assert!(e.contains("21") && e.contains("23"), "{e}");
}

#[test]
fn diagnose_fusion_refuses_a_gene_the_index_lacks() {
    let (r, reads) = diagnose_fixture();
    let mut args = diagnose_args(&r, &reads, &[]);
    let i = args.iter().position(|a| *a == "GENEA").unwrap();
    args[i] = "NOSUCH";
    let e = fails(&args);
    assert!(
        e.contains("gene 'NOSUCH' is not present in the index"),
        "{e}"
    );
}

// ─── experimental sv ───────────────────────────────────────────────────────────────────────────

/// A 1,200-base gene (GENEA, chr1:301-1500) carrying a 60-base tandem duplication seen by 20
/// molecules (each a 150-base read of sequence only), beside 160 reads of the unduplicated gene.
struct SvFixture {
    fx: Fx,
    annot: PathBuf,
    filter: PathBuf,
    bam: PathBuf,
    /// The duplicated stretch, 1-based genomic.
    a1: usize,
    b1: usize,
}

fn sv_fixture() -> SvFixture {
    const LEAD: usize = 300;
    let g = gen_seq(61, 1200);
    let dup = (500..700)
        .find(|&d| g[d..d + 1] != g[d + 60..d + 61] && g[d - 1..d] != g[d + 59..d + 60])
        .unwrap();
    let chr1 = format!("{}{}{}", gen_seq(62, LEAD), g, gen_seq(63, 300));
    let dir = TempDir::new().unwrap();
    let fasta = dir.path().join("ref.fa");
    let mut body = String::from(">chr1\n");
    for chunk in chr1.as_bytes().chunks(60) {
        body.push_str(std::str::from_utf8(chunk).unwrap());
        body.push('\n');
    }
    std::fs::write(&fasta, body).unwrap();
    std::fs::write(
        dir.path().join("ref.fa.fai"),
        format!("chr1\t{}\t6\t60\t61\n", chr1.len()),
    )
    .unwrap();
    let gtf = dir.path().join("genes.gtf");
    std::fs::write(
        &gtf,
        format!(
            "chr1\tt\tgene\t{}\t{}\t.\t+\t.\tgene_name \"GENEA\";\n",
            LEAD + 1,
            LEAD + 1200
        ),
    )
    .unwrap();
    let annot = dir.path().join("refseq.txt");
    std::fs::write(
        &annot,
        format!(
            "0\tNM_000001.1\tchr1\t+\t{LEAD}\t{}\t{}\t{}\t1\t{LEAD},\t{},\t0\tGENEA\tcmpl\tcmpl\t0,\n",
            LEAD + 1200,
            LEAD + 100,
            LEAD + 1100,
            LEAD + 1200
        ),
    )
    .unwrap();
    // The duplicated haplotype window: 200 bases up to the end of the copy, then the copy again.
    let alt = format!("{}{}", &g[dup + 60 - 200..dup + 60], &g[dup..dup + 200]);
    let bam = dir.path().join("reads.bam");
    {
        use rust_htslib::bam;
        let mut header = bam::Header::new();
        header.push_comment(b"synthetic, unaligned");
        let mut w = bam::Writer::from_path(&bam, &header, bam::Format::Bam).unwrap();
        let mut n = 0usize;
        let mut write = |seq: &str| {
            n += 1;
            let s = if n.is_multiple_of(2) {
                revcomp(seq)
            } else {
                seq.to_string()
            };
            let mut r = bam::Record::new();
            r.set(format!("m{n}").as_bytes(), None, s.as_bytes(), &[37u8; 150]);
            r.set_flags(0x4);
            r.set_tid(-1);
            r.set_pos(-1);
            r.set_mtid(-1);
            r.set_mpos(-1);
            w.write(&r).unwrap();
        };
        for m in 0..20usize {
            let start = 80 + m * 90 / 20;
            write(&alt[start..start + 150]);
        }
        for (i, off) in [100usize, 350, 800, 1000].iter().enumerate() {
            for m in 0..40usize {
                let start = off + (m * 5) % 40 + i;
                write(&g[start..start + 150]);
            }
        }
    }
    let mut fx = Fx::new(Parts::basic());
    fx.dir = dir;
    fx.fasta = fasta.clone();
    fx.gtf = gtf;
    fx.index = fx.dir.path().join("idx.duckdb");
    fx.genome = chr1;
    ok_out(&fx.build(&["--min-gene-kmers", "1", "--check-genome-uniqueness"]));
    let filter = fx.path("ref.kmers.duckdb");
    ok_out(&kmers_build(&fx, s(&filter), &["--bits-per-kmer", "16"]));
    SvFixture {
        fx,
        annot,
        filter,
        bam,
        a1: LEAD + dup + 1,
        b1: LEAD + dup + 60,
    }
}

impl SvFixture {
    fn run(&self, extra: &[&str]) -> std::process::Output {
        let out = self.fx.path("events.tsv");
        let mut args = vec![
            "experimental",
            "sv",
            "--bam",
            s(&self.bam),
            "--index",
            s(&self.fx.index),
            "--reference",
            s(&self.fx.fasta),
            "--gene-annotation",
            s(&self.annot),
            "--sample-id",
            "S1",
            "--output",
            s(&out),
        ];
        if !extra.contains(&"--reference-kmers") {
            args.extend(["--reference-kmers", s(&self.filter)]);
        }
        args.extend_from_slice(extra);
        run_kintsugi(&args)
    }

    fn events(&self, extra: &[&str]) -> Vec<std::collections::HashMap<String, String>> {
        let o = self.run(extra);
        assert!(o.status.success(), "{extra:?}: {}", log(&o));
        genotype_rows(&self.fx.path("events.tsv"))
    }
}

#[test]
fn sv_calls_a_planted_duplication_at_its_exact_coordinates() {
    let sv = sv_fixture();
    let rows = sv.events(&[]);
    assert_eq!(rows.len(), 1);
    let r = &rows[0];
    assert_eq!(
        (r["a1"].as_str(), r["b1"].as_str()),
        (sv.a1.to_string().as_str(), sv.b1.to_string().as_str())
    );
    assert_eq!(r["class"], "DUP");
    assert_eq!(r["dup_len"], "60");
    assert_eq!(r["call"], "PASS");
    assert_eq!(r["footprints"], "20");
    assert_eq!(r["gene"], "GENEA");
    assert_eq!(r["sample_id"], "S1");
    assert_eq!(r["curated"], "NA");
}

#[test]
fn sv_min_footprints_is_the_floor_on_independent_molecule_starts() {
    let sv = sv_fixture();
    assert_eq!(sv.events(&["--min-footprints", "20"])[0]["call"], "PASS");
    assert_eq!(
        sv.events(&["--min-footprints", "21"])[0]["call"],
        "below_floor"
    );
}

#[test]
fn sv_min_len_reports_shorter_events_as_below_min_len() {
    let sv = sv_fixture();
    assert_eq!(sv.events(&["--min-len", "60"])[0]["call"], "PASS");
    assert_eq!(sv.events(&["--min-len", "61"])[0]["call"], "below_min_len");
}

#[test]
fn sv_curated_genes_fills_the_curated_column_for_listed_genes() {
    let sv = sv_fixture();
    let list = sv.fx.path("curated.txt");
    std::fs::write(&list, "GENEA\n").unwrap();
    assert_eq!(
        sv.events(&["--curated-genes", s(&list)])[0]["curated"],
        "True"
    );
    std::fs::write(&list, "OTHER\n").unwrap();
    assert_eq!(
        sv.events(&["--curated-genes", s(&list)])[0]["curated"],
        "False"
    );
}

#[test]
fn sv_stride_one_looks_every_kmer_up_and_calls_the_same_event() {
    let sv = sv_fixture();
    assert_eq!(sv.events(&["--stride", "1"]), sv.events(&[]));
}

#[test]
fn sv_stats_output_counts_the_records_scanned() {
    let sv = sv_fixture();
    let stats = sv.fx.path("stats.tsv");
    sv.events(&["--stats-output", s(&stats)]);
    let text = std::fs::read_to_string(&stats).unwrap();
    let get = |k: &str| {
        text.lines()
            .find_map(|l| l.strip_prefix(&format!("{k}\t")))
            .unwrap_or_else(|| panic!("{k} missing:\n{text}"))
            .to_string()
    };
    // 20 reads of the duplicated allele and 160 of the reference.
    assert_eq!(get("records"), "180");
    assert_eq!(get("jump_rows"), "20");
}

#[test]
fn sv_jumps_output_lists_each_junction_seen_in_a_read() {
    let sv = sv_fixture();
    let jumps = sv.fx.path("jumps.tsv");
    sv.events(&["--jumps-output", s(&jumps)]);
    let rows = tsv_rows(&jumps);
    assert_eq!(rows.len(), 20);
    assert!(rows.iter().all(|r| r["a1"] == sv.a1.to_string()
        && r["b1"] == sv.b1.to_string()
        && r["class"] == "TD"));
}

#[test]
fn sv_without_the_reference_kmer_filter_has_no_allele_fraction_and_calls_af_na() {
    let sv = sv_fixture();
    let out = sv.fx.path("nofilter.tsv");
    ok(&[
        "experimental",
        "sv",
        "--bam",
        s(&sv.bam),
        "--index",
        s(&sv.fx.index),
        "--reference",
        s(&sv.fx.fasta),
        "--gene-annotation",
        s(&sv.annot),
        "--sample-id",
        "S1",
        "--output",
        s(&out),
    ]);
    let r = genotype_rows(&out).remove(0);
    assert_eq!(r["af"], "NA");
    assert_eq!(r["call"], "af_na");
    // The filter's allele fraction is what lets the same event pass.
    assert_eq!(sv.events(&[])[0]["call"], "PASS");
}

#[test]
fn sv_w5_compat_reproduces_the_prototype_wording_of_a_tandem_duplication() {
    let sv = sv_fixture();
    assert_eq!(sv.events(&["--w5-compat"])[0]["call"], "ITD");
}

#[test]
fn sv_writes_the_research_use_notice_as_the_first_line_of_its_output() {
    let sv = sv_fixture();
    let o = sv.run(&[]);
    assert!(
        log(&o).contains("Research use only. Not validated."),
        "{}",
        log(&o)
    );
    let text = std::fs::read_to_string(sv.fx.path("events.tsv")).unwrap();
    assert!(text.starts_with("# kintsugi experimental sv v"), "{text}");
}

#[test]
fn sv_refuses_a_bam_that_is_not_found() {
    let sv = sv_fixture();
    let out = sv.fx.path("o.tsv");
    let e = fails(&[
        "experimental",
        "sv",
        "--bam",
        s(&sv.fx.path("missing.bam")),
        "--index",
        s(&sv.fx.index),
        "--reference",
        s(&sv.fx.fasta),
        "--gene-annotation",
        s(&sv.annot),
        "--sample-id",
        "S1",
        "--output",
        s(&out),
    ]);
    assert!(e.contains("missing.bam"), "{e}");
}
