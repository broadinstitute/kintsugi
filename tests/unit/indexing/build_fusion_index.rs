//! Unit tests for `src/build_fusion_index.rs`: the k-mer helpers, the annotation parsers, the
//! indexed FASTA reader and the `build-fusion-index` command (index tables, filters, padding,
//! BED, statistics and histogram outputs), checked against a model of the documented rules.

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::path::{Path, PathBuf};

use duckdb::Connection;

use super::fixtures::{canon, dna, encode, revcomp, windows, write_fasta};
use crate::build_fusion_index::{
    annotation_is_gtf, build_fusion_index, genepred_row_columns, gtf_row_chrom,
    hamming_neighbors_canonical, parse_gene_bodies, read_fai_sequences, reverse_complement,
    IndexedFasta,
};
use crate::cli::BuildFusionIndexArgs;

// ─── pure helpers ────────────────────────────────────────────────────────────

fn decode(mut x: u64, k: usize) -> Vec<u8> {
    let mut v = vec![b'A'; k];
    for i in (0..k).rev() {
        v[i] = b"ACGT"[(x & 3) as usize];
        x >>= 2;
    }
    v
}

fn hamming(a: &[u8], b: &[u8]) -> usize {
    a.iter().zip(b).filter(|(x, y)| x != y).count()
}

#[test]
fn reverse_complement_of_known_k_mers() {
    // AAAC = 0b00000001 = 1 and its reverse complement GTTT = 0b10111111 = 191.
    assert_eq!(reverse_complement(1, 4), 191);
    assert_eq!(reverse_complement(191, 4), 1);
    // ACGT is its own reverse complement.
    assert_eq!(reverse_complement(27, 4), 27);
    // One base: A <-> T, C <-> G.
    assert_eq!(reverse_complement(0, 1), 3);
    assert_eq!(reverse_complement(1, 1), 2);
    // 31 T's (2^62 - 1) reverse-complement to 31 A's.
    assert_eq!(reverse_complement((1u64 << 62) - 1, 31), 0);
    assert_eq!(reverse_complement(0, 31), (1u64 << 62) - 1);
}

#[test]
fn reverse_complement_matches_the_string_definition_for_every_7_mer() {
    for x in 0..(1u64 << 14) {
        let want = encode(&revcomp(&decode(x, 7)));
        assert_eq!(reverse_complement(x, 7), want, "{x}");
    }
}

#[test]
fn zero_edit_distance_has_no_neighbors() {
    assert!(hamming_neighbors_canonical(canon(b"ACGTA"), 5, 0).is_empty());
}

#[test]
fn hamming_neighbors_are_the_canonical_forms_of_every_string_within_distance() {
    let k = 4;
    for seq in [&b"ACGA"[..], b"AAAC", b"CCGT", b"TTGA"] {
        let kmer = canon(seq);
        for d in 1..=3u32 {
            let mut want: BTreeSet<u64> = BTreeSet::new();
            for y in 0..(1u64 << (2 * k)) {
                let dist = hamming(&decode(y, k), &decode(kmer, k));
                if (1..=d as usize).contains(&dist) {
                    want.insert(canon(&decode(y, k)));
                }
            }
            want.remove(&kmer);
            let got: Vec<u64> = hamming_neighbors_canonical(kmer, k, d);
            let got_set: BTreeSet<u64> = got.iter().copied().collect();
            assert_eq!(got.len(), got_set.len(), "no repeats: {:?} d={d}", seq);
            assert_eq!(got_set, want, "{:?} d={d}", String::from_utf8_lossy(seq));
        }
    }
}

#[test]
fn one_substitution_reaches_three_k_neighbors_for_a_plain_k_mer() {
    // 3 alternative bases at each of k positions; for this k-mer no two are reverse complements.
    let kmer = canon(b"ACGGTCATTGCAG");
    assert_eq!(hamming_neighbors_canonical(kmer, 13, 1).len(), 3 * 13);
}

#[test]
fn annotation_format_follows_the_file_name() {
    for (name, gtf) in [
        ("a.gtf", true),
        ("a.gtf.gz", true),
        ("A.GTF", true),
        ("B.Gtf.GZ", true),
        ("dir.gtf/a.txt", false),
        ("a.gtf.txt", false),
        ("a.txt.gz", false),
        ("a.gff3", false),
        ("gtf", false),
        ("a.gtf.bz2", false),
        ("", false),
    ] {
        assert_eq!(annotation_is_gtf(Path::new(name)), gtf, "{name}");
    }
}

#[test]
fn a_gtf_row_needs_nine_columns_and_its_chromosome_is_the_first() {
    let nine = ["chr1", "s", "gene", "1", "9", ".", "+", ".", "a"];
    assert_eq!(gtf_row_chrom(&nine), Some("chr1"));
    assert_eq!(gtf_row_chrom(&nine[..8]), None);
    assert_eq!(gtf_row_chrom(&[]), None);
}

#[test]
fn genepred_columns_in_each_layout() {
    // genePredExt + bin: bin name chrom strand txStart txEnd ... name2 at column 12.
    let bin = [
        "585", "NM_1", "chr1", "+", "100", "900", "100", "900", "1", "100,", "900,", "0", "GENEA",
    ];
    assert_eq!(
        genepred_row_columns(&bin),
        Some(("GENEA", "chr1", "+", "100", "900"))
    );
    // One column short of the bin layout: unusable.
    assert_eq!(genepred_row_columns(&bin[..12]), None);
    // genePredExt without a bin: accession first, name2 at column 11, 15+ columns.
    let ext = [
        "NM_2", "chrX", "-", "10", "500", "10", "500", "1", "10,", "500,", "0", "GENEB", "c", "c",
        "0,",
    ];
    assert_eq!(
        genepred_row_columns(&ext),
        Some(("GENEB", "chrX", "-", "10", "500"))
    );
    for prefix in ["NR_9", "XM_9", "XR_9", "ENST0000001"] {
        let mut row = ext;
        row[0] = prefix;
        assert_eq!(genepred_row_columns(&row).unwrap().1, "chrX", "{prefix}");
    }
    // The same accession row with 14 columns is read as refFlat (geneName name chrom strand
    // txStart txEnd): the gene is column 0 and the chromosome column 2.
    assert_eq!(
        genepred_row_columns(&ext[..14]),
        Some(("NM_2", "-", "10", "500", "10"))
    );
    // An unknown prefix with 15 columns is refFlat too.
    let mut other = ext;
    other[0] = "GENEZ";
    assert_eq!(
        genepred_row_columns(&other),
        Some(("GENEZ", "-", "10", "500", "10"))
    );
    // refFlat: geneName name chrom strand txStart txEnd, at least six columns.
    let flat = ["GENEC", "NM_5", "chr2", "+", "5", "50"];
    assert_eq!(
        genepred_row_columns(&flat),
        Some(("GENEC", "chr2", "+", "5", "50"))
    );
    assert_eq!(genepred_row_columns(&flat[..5]), None);
}

fn write(dir: &Path, name: &str, text: &str) -> PathBuf {
    let p = dir.join(name);
    std::fs::write(&p, text).unwrap();
    p
}

fn bodies(path: &Path) -> Vec<(String, String, usize, usize, char)> {
    parse_gene_bodies(path)
        .unwrap()
        .into_iter()
        .map(|g| (g.gene_name, g.chrom, g.start, g.end, g.strand))
        .collect()
}

fn t(
    name: &str,
    chrom: &str,
    start: usize,
    end: usize,
    strand: char,
) -> (String, String, usize, usize, char) {
    (name.to_string(), chrom.to_string(), start, end, strand)
}

#[test]
fn gtf_gene_rows_become_zero_based_half_open_bodies() {
    let dir = tempfile::tempdir().unwrap();
    let gtf = write(
        dir.path(),
        "a.gtf",
        "#comment\n\
         \n\
         chr1\ts\tgene\t11\t20\t.\t+\t.\tgene_id \"X1\"; gene_name \"GENEA\";\n\
         chr1\ts\ttranscript\t11\t20\t.\t+\t.\tgene_name \"SKIP\";\n\
         chr1\ts\tgene\t31\t40\t.\t.\t.\tgene_name \"GENEB\";\n\
         chr2\ts\tgene\t5\t9\t.\t-\t.\tgene_id \"ONLYID\";\n",
    );
    assert_eq!(
        bodies(&gtf),
        vec![
            t("GENEA", "chr1", 10, 20, '+'),
            t("GENEB", "chr1", 30, 40, '.'),
            t("ONLYID", "chr2", 4, 9, '-'),
        ]
    );
}

#[test]
fn gtf_rows_that_cannot_make_a_body_are_skipped() {
    let dir = tempfile::tempdir().unwrap();
    let gtf = write(
        dir.path(),
        "a.gtf",
        "chr1\ts\tgene\t10\t10\t.\t+\t.\tgene_name \"EMPTY\";\n\
         chr1\ts\tgene\t10\t5\t.\t+\t.\tgene_name \"BACKWARDS\";\n\
         chr1\ts\tgene\tx\t50\t.\t+\t.\tgene_name \"BADSTART\";\n\
         chr1\ts\tgene\t10\ty\t.\t+\t.\tgene_name \"BADEND\";\n\
         chr1\ts\tgene\t10\t50\t.\t+\t.\tgene_biotype \"protein_coding\";\n\
         chr1\ts\tgene\t10\t50\t.\t+\n\
         chr1\ts\tgene\t10\t50\t.\t?\t.\tgene_name \"ODDSTRAND\";\n",
    );
    // Start 10, end 10 is one base, 0-based [9, 10); a row with end before start is dropped, and a
    // strand other than + or - reads as unknown.
    assert_eq!(
        bodies(&gtf),
        vec![
            t("EMPTY", "chr1", 9, 10, '+'),
            t("ODDSTRAND", "chr1", 9, 50, '.')
        ]
    );
}

#[test]
fn repeated_gtf_gene_rows_on_one_contig_merge_and_other_contigs_stay_apart() {
    let dir = tempfile::tempdir().unwrap();
    let gtf = write(
        dir.path(),
        "a.gtf",
        "chr1\ts\tgene\t101\t200\t.\t.\t.\tgene_name \"G\";\n\
         chrX\ts\tgene\t11\t20\t.\t+\t.\tgene_name \"PAR\";\n\
         chr1\ts\tgene\t51\t150\t.\t-\t.\tgene_name \"G\";\n\
         chrY\ts\tgene\t11\t20\t.\t+\t.\tgene_name \"PAR\";\n\
         chr1\ts\tgene\t301\t400\t.\t+\t.\tgene_name \"G\";\n",
    );
    // G: min start 50, max end 400, the first definite strand ('-'; the first row had '.').
    // PAR on two contigs stays two bodies, in first-appearance order.
    assert_eq!(
        bodies(&gtf),
        vec![
            t("G", "chr1", 50, 400, '-'),
            t("PAR", "chrX", 10, 20, '+'),
            t("PAR", "chrY", 10, 20, '+'),
        ]
    );
}

#[test]
fn genepred_transcripts_merge_into_one_body_per_gene_and_contig() {
    let dir = tempfile::tempdir().unwrap();
    let rows = [
        // refFlat rows: geneName name chrom strand txStart txEnd
        "GENEA\tNM_1\tchr1\t.\t100\t200",
        "GENEA\tNM_2\tchr1\t+\t50\t150",
        "GENEA\tNM_3\tchr1\t-\t120\t400",
        "GENEA\tNM_4\tchr2\t+\t10\t20",
        // dropped: end <= start, empty gene name, text coordinates, too few columns
        "GENEB\tNM_5\tchr1\t+\t300\t300",
        "\tNM_6\tchr1\t+\t300\t400",
        "GENEC\tNM_7\tchr1\t+\tabc\t400",
        "GENED\tNM_8\tchr1",
        "#GENEE\tNM_9\tchr1\t+\t5\t9",
        "",
    ];
    let p = write(dir.path(), "t.txt", &(rows.join("\n") + "\n"));
    assert_eq!(
        bodies(&p),
        vec![
            t("GENEA", "chr1", 50, 400, '+'),
            t("GENEA", "chr2", 10, 20, '+')
        ]
    );
}

#[test]
fn genepred_with_a_bin_column_reads_its_own_gene_column() {
    let dir = tempfile::tempdir().unwrap();
    let p = write(
        dir.path(),
        "t.txt",
        "585\tNM_1\tchr1\t-\t100\t900\t100\t900\t1\t100,\t900,\t0\tGENEA\tcmpl\tcmpl\t0,\n",
    );
    assert_eq!(bodies(&p), vec![t("GENEA", "chr1", 100, 900, '-')]);
}

#[test]
fn a_missing_annotation_is_refused_by_name() {
    let dir = tempfile::tempdir().unwrap();
    for name in ["none.gtf", "none.txt"] {
        let e = format!(
            "{:#}",
            parse_gene_bodies(&dir.path().join(name))
                .err()
                .expect("a missing file")
        );
        assert!(e.contains(name), "{e}");
    }
}

// ─── IndexedFasta ────────────────────────────────────────────────────────────

fn fa_with_fai(dir: &Path, fasta: &str, fai: &str) -> PathBuf {
    let fa = write(dir, "t.fa", fasta);
    write(dir, "t.fa.fai", fai);
    fa
}

#[test]
fn a_fasta_without_its_index_names_the_command_that_makes_one() {
    let dir = tempfile::tempdir().unwrap();
    let fa = write(dir.path(), "t.fa", ">c\nACGT\n");
    let e = IndexedFasta::open(&fa).err().expect("no .fai").to_string();
    assert!(
        e.contains("t.fa.fai") && e.contains("samtools faidx"),
        "{e}"
    );
    let e = format!("{:#}", read_fai_sequences(&fa).unwrap_err());
    assert!(e.contains("samtools faidx"), "{e}");
}

#[test]
fn a_fai_record_with_too_few_fields_is_refused_with_its_line_number() {
    let dir = tempfile::tempdir().unwrap();
    let fa = fa_with_fai(dir.path(), ">c\nACGT\n", "c\t4\t3\t4\t5\nd\t4\t3\t4\n");
    let e = IndexedFasta::open(&fa).err().expect("bad fai").to_string();
    assert!(
        e.contains("t.fa.fai:2") && e.contains("expected 5 tab-separated fields, got 4"),
        "{e}"
    );
}

#[test]
fn a_fai_number_that_does_not_parse_is_named() {
    let dir = tempfile::tempdir().unwrap();
    for (field, row) in [
        ("length", "c\tfour\t3\t4\t5\n"),
        ("offset", "c\t4\t-3\t4\t5\n"),
        ("linebases", "c\t4\t3\t4.5\t5\n"),
        ("linewidth", "c\t4\t3\t4\t\n"),
    ] {
        let fa = fa_with_fai(dir.path(), ">c\nACGT\n", row);
        let e = format!("{:#}", IndexedFasta::open(&fa).err().expect("bad fai"));
        assert!(e.contains(&format!("bad {field}")), "{field}: {e}");
    }
}

#[test]
fn a_fai_wrap_must_have_bases_per_line_and_room_for_them() {
    let dir = tempfile::tempdir().unwrap();
    for row in ["c\t4\t3\t0\t1\n", "c\t4\t3\t5\t4\n"] {
        let fa = fa_with_fai(dir.path(), ">c\nACGT\n", row);
        let e = IndexedFasta::open(&fa).err().expect("bad fai").to_string();
        assert!(e.contains("are not a valid wrap"), "{row:?}: {e}");
    }
}

#[test]
fn blank_fai_lines_are_skipped() {
    let dir = tempfile::tempdir().unwrap();
    let fa = fa_with_fai(dir.path(), ">c\nACGT\n", "\nc\t4\t3\t4\t5\n\n");
    assert_eq!(read_fai_sequences(&fa).unwrap(), vec![("c".to_string(), 4)]);
}

#[test]
fn contigs_lists_every_record_and_sequences_drops_empty_ones() {
    let dir = tempfile::tempdir().unwrap();
    let fa = fa_with_fai(
        dir.path(),
        ">a\nACGT\n>empty\n>b\nGG\n",
        "a\t4\t3\t4\t5\nempty\t0\t15\t4\t5\nb\t2\t22\t2\t3\n",
    );
    let f = IndexedFasta::open(&fa).unwrap();
    let all = vec![
        ("a".to_string(), 4),
        ("empty".to_string(), 0),
        ("b".to_string(), 2),
    ];
    assert_eq!(f.contigs(), all);
    assert_eq!(
        f.sequences(),
        vec![("a".to_string(), 4), ("b".to_string(), 2)]
    );
    assert!(f.has("empty") && f.has("a"));
    assert!(!f.has("c") && !f.has(""));
}

#[test]
fn byte_span_covers_the_bases_with_their_line_breaks() {
    let dir = tempfile::tempdir().unwrap();
    // 130 bases at 60 per line from byte 6: lines of 60, 60 and 10 bases, each followed by '\n'.
    let seq: Vec<u8> = (0..130).map(|i| b"ACGT"[i % 4]).collect();
    let fa = write_fasta(dir.path(), "w.fa", &[("chr1", &seq), ("e", &[])], 60);
    let f = IndexedFasta::open(&fa).unwrap();
    // The last base is at 6 + 2*61 + 9 = 137, so the span ends at 138.
    assert_eq!(f.byte_span("chr1"), Some((6, 138)));
    // A one-line contig ends just after its last base.
    assert_eq!(
        f.byte_span("e"),
        Some((f.byte_span("e").unwrap().0, f.byte_span("e").unwrap().0))
    );
    assert_eq!(f.byte_span("nope"), None);
}

#[test]
fn fetching_a_single_base_or_an_inverted_range() {
    let dir = tempfile::tempdir().unwrap();
    let seq: Vec<u8> = (0..130).map(|i| b"ACGT"[(i * 3) % 4]).collect();
    let fa = write_fasta(dir.path(), "w.fa", &[("chr1", &seq)], 60);
    let mut f = IndexedFasta::open(&fa).unwrap();
    // The first base of the second line and the last of the first.
    assert_eq!(f.fetch("chr1", 60, 60).unwrap(), vec![seq[60]]);
    assert_eq!(f.fetch("chr1", 59, 59).unwrap(), vec![seq[59]]);
    // An end before the begin is empty, not an error.
    assert!(f.fetch("chr1", 10, 5).unwrap().is_empty());
}

#[test]
fn fetching_from_a_zero_length_contig_is_empty() {
    let dir = tempfile::tempdir().unwrap();
    let fa = fa_with_fai(
        dir.path(),
        ">e\n>a\nACGT\n",
        "e\t0\t3\t4\t5\na\t4\t6\t4\t5\n",
    );
    let mut f = IndexedFasta::open(&fa).unwrap();
    assert!(f.fetch("e", 0, 10).unwrap().is_empty());
    assert_eq!(f.fetch("a", 1, 2).unwrap(), b"CG".to_vec());
}

#[test]
fn a_fasta_shorter_than_its_index_claims_is_a_short_read() {
    let dir = tempfile::tempdir().unwrap();
    let fa = fa_with_fai(dir.path(), ">c\nACGT\n", "c\t40\t3\t40\t41\n");
    let mut f = IndexedFasta::open(&fa).unwrap();
    let e = f.fetch("c", 0, 39).unwrap_err().to_string();
    assert!(e.contains("short read") && e.contains("c:0-39"), "{e}");
}

// ─── the build command ───────────────────────────────────────────────────────

#[derive(Clone, Debug)]
struct Gene {
    name: &'static str,
    chrom: &'static str,
    start: usize,
    end: usize,
    strand: char,
}

fn gene(name: &'static str, chrom: &'static str, start: usize, end: usize, strand: char) -> Gene {
    Gene {
        name,
        chrom,
        start,
        end,
        strand,
    }
}

struct World {
    dir: tempfile::TempDir,
    fasta: PathBuf,
    gtf: PathBuf,
    seqs: Vec<(String, Vec<u8>)>,
    genes: Vec<Gene>,
}

impl World {
    /// `genes` must be listed in the index's canonical order (chromosome, then start).
    fn new(seqs: Vec<(&str, Vec<u8>)>, genes: Vec<Gene>) -> World {
        let dir = tempfile::tempdir().unwrap();
        let refs: Vec<(&str, &[u8])> = seqs.iter().map(|(n, s)| (*n, s.as_slice())).collect();
        let fasta = write_fasta(dir.path(), "ref.fa", &refs, 50);
        let mut gtf = String::new();
        for g in &genes {
            gtf.push_str(&format!(
                "{}\tsrc\tgene\t{}\t{}\t.\t{}\t.\tgene_name \"{}\";\n",
                g.chrom,
                g.start + 1,
                g.end,
                g.strand,
                g.name
            ));
        }
        let gtf_path = write(dir.path(), "ann.gtf", &gtf);
        World {
            dir,
            fasta,
            gtf: gtf_path,
            seqs: seqs.into_iter().map(|(n, s)| (n.to_string(), s)).collect(),
            genes,
        }
    }

    fn path(&self, name: &str) -> PathBuf {
        self.dir.path().join(name)
    }

    fn args(&self, k: u8) -> BuildFusionIndexArgs {
        BuildFusionIndexArgs {
            gene_annotation: self.gtf.clone(),
            fasta: self.fasta.clone(),
            kmer_size: k,
            min_gene_kmers: 1,
            output: self.path("index.duckdb"),
            genes: None,
            allow_empty_genes: Vec::new(),
            check_genome_uniqueness: false,
            max_genome_copies: 1,
            copy_histogram_output: None,
            bed_output: None,
            bed_output_by_copies: None,
            gene_stats_output: None,
            edit_distance_filter: 0,
            panel_unique_genes: Vec::new(),
            threads: 2,
            gene_padding: 0,
        }
    }

    fn panel(&self, names: &[&str]) -> PathBuf {
        write(self.dir.path(), "panel.txt", &(names.join("\n") + "\n"))
    }
}

/// Chromosomes with planted repeats. The first gene's bases 10..40 are copied into the second
/// gene's body (a gene-body repeat), bases 50..70 twice more (one intergenic, one on chr2), and
/// the third gene's bases 5..30 into intergenic sequence on chr1.
fn repeat_world() -> World {
    let g1 = dna(101, 80);
    let g2 = dna(102, 100);
    let mut chr1 = dna(103, 400);
    chr1[0..80].copy_from_slice(&g1);
    chr1[120..150].copy_from_slice(&g1[10..40]);
    chr1[190..215].copy_from_slice(&g2[5..30]);
    chr1[300..320].copy_from_slice(&g1[50..70]);
    let mut chr2 = dna(104, 200);
    chr2[20..120].copy_from_slice(&g2);
    chr2[150..170].copy_from_slice(&g1[50..70]);
    World::new(
        vec![("chr1", chr1), ("chr2", chr2)],
        vec![
            gene("G1", "chr1", 0, 80, '+'),
            gene("OTHER", "chr1", 100, 180, '-'),
            gene("G2", "chr2", 20, 120, '+'),
        ],
    )
}

#[derive(Clone)]
struct Params {
    k: usize,
    panel: Option<Vec<&'static str>>,
    pad: usize,
    genome: bool,
    max_copies: u32,
    ed: u32,
    exempt: Vec<&'static str>,
    min_kmers: u32,
}

impl Params {
    fn new(k: usize) -> Params {
        Params {
            k,
            panel: None,
            pad: 0,
            genome: false,
            max_copies: 1,
            ed: 0,
            exempt: vec![],
            min_kmers: 1,
        }
    }
}

/// What the documented rules give for a world: panel genes, their padded extraction windows,
/// k-mers owned by exactly one gene body, genome-wide copy counts and the filters.
struct Model {
    genes: Vec<Gene>,
    /// `(left pad, right pad, genes that stopped the pad)` per retained gene.
    pads: Vec<(usize, usize, Vec<&'static str>)>,
    /// Panel-unique k-mers after the edit-distance filter: kmer -> (gene index, first position).
    stats_set: BTreeMap<u64, (usize, usize)>,
    /// Genome-wide occurrences of every panel-unique k-mer.
    copies: HashMap<u64, u32>,
    /// What the index holds.
    kept: BTreeMap<u64, (usize, usize)>,
}

fn model(w: &World, p: &Params) -> Model {
    let k = p.k;
    let genes: Vec<Gene> = w
        .genes
        .iter()
        .filter(|g| p.panel.as_ref().is_none_or(|names| names.contains(&g.name)))
        .cloned()
        .collect();
    let seq_of = |chrom: &str| -> &Vec<u8> { &w.seqs.iter().find(|(n, _)| n == chrom).unwrap().1 };

    // The pad stops at any other annotated gene's body, panel or not.
    let mut spans = Vec::new();
    let mut pads = Vec::new();
    for g in &genes {
        let mut lo = g.start.saturating_sub(p.pad);
        let mut hi = g.end + p.pad;
        let mut by: BTreeSet<&'static str> = BTreeSet::new();
        for o in w
            .genes
            .iter()
            .filter(|o| o.chrom == g.chrom && o.name != g.name)
        {
            if o.start < g.start && o.end > lo {
                lo = lo.max(o.end.min(g.start));
                by.insert(o.name);
            }
            if o.end > g.end && o.start < hi {
                hi = hi.min(o.start.max(g.end));
                by.insert(o.name);
            }
        }
        spans.push((lo, hi));
        pads.push((g.start - lo, hi - g.end, by.into_iter().collect()));
    }

    // Owners of each k-mer over the extraction windows (clamped to the contig).
    let mut owners: BTreeMap<u64, BTreeSet<usize>> = BTreeMap::new();
    let mut first: HashMap<u64, usize> = HashMap::new();
    for (i, g) in genes.iter().enumerate() {
        let seq = seq_of(g.chrom);
        let (lo, hi) = spans[i];
        let hi = hi.min(seq.len());
        for (kmer, off) in windows(&seq[lo..hi], k) {
            owners.entry(kmer).or_default().insert(i);
            first.entry(kmer).or_insert(lo + off);
        }
    }
    let candidates: BTreeMap<u64, (usize, usize)> = owners
        .iter()
        .filter(|(_, o)| o.len() == 1)
        .map(|(kmer, o)| (*kmer, (*o.iter().next().unwrap(), first[kmer])))
        .collect();

    // Genome-wide occurrences, counted over every contig of the FASTA.
    let mut copies: HashMap<u64, u32> = HashMap::new();
    let mut genome_windows: Vec<Vec<u8>> = Vec::new();
    for (_, seq) in &w.seqs {
        for (kmer, off) in windows(seq, k) {
            if candidates.contains_key(&kmer) {
                *copies.entry(kmer).or_insert(0) += 1;
            }
            genome_windows.push(seq[off..off + k].to_vec());
        }
    }
    let exempt = |gi: usize| p.exempt.contains(&genes[gi].name);

    // Edit-distance filter: reject a candidate that some genome window is within `ed`
    // substitutions of (on either strand), counted by comparing strings.
    let mut stats_set = candidates.clone();
    if p.ed > 0 {
        for gw in &genome_windows {
            let d = hamming(gw, &revcomp(gw));
            assert!(
                d as u32 > p.ed,
                "fixture holds a window within {} of its own reverse complement",
                p.ed
            );
        }
        stats_set.retain(|kmer, (gi, pos)| {
            let seq = seq_of(genes[*gi].chrom);
            let s = &seq[*pos..*pos + k];
            let cs = if encode(s) <= encode(&revcomp(s)) {
                s.to_vec()
            } else {
                revcomp(s)
            };
            let rc = revcomp(&cs);
            debug_assert_eq!(canon(&cs), *kmer);
            let rejected = genome_windows.iter().any(|gw| {
                let d = hamming(gw, &cs).min(hamming(gw, &rc));
                d >= 1 && d <= p.ed as usize
            });
            exempt(*gi) || !rejected
        });
    }

    let mut kept = stats_set.clone();
    if p.genome {
        kept.retain(|kmer, (gi, _)| {
            let c = copies[kmer];
            exempt(*gi) || (c >= 1 && c <= p.max_copies)
        });
    }
    if p.min_kmers > 0 {
        let mut per_gene = vec![0u32; genes.len()];
        for (gi, _) in kept.values() {
            per_gene[*gi] += 1;
        }
        kept.retain(|_, (gi, _)| per_gene[*gi] >= p.min_kmers);
    }
    Model {
        genes,
        pads,
        stats_set,
        copies,
        kept,
    }
}

/// Merge start positions into `[pos, pos + k)` intervals; windows that touch or overlap collapse.
fn merge(mut positions: Vec<usize>, k: usize) -> Vec<(usize, usize)> {
    positions.sort_unstable();
    let mut out: Vec<(usize, usize)> = Vec::new();
    for p in positions {
        match out.last_mut() {
            Some(last) if p <= last.1 => last.1 = last.1.max(p + k),
            _ => out.push((p, p + k)),
        }
    }
    out
}

fn kmer_rows(index: &Path) -> Vec<(u64, u32, Option<i32>)> {
    let conn = Connection::open(index).unwrap();
    let mut st = conn
        .prepare("SELECT kmer_hash, gene_index, genome_copies FROM kmers")
        .unwrap();
    let mut rows: Vec<(u64, u32, Option<i32>)> = st
        .query_map([], |r| {
            Ok((r.get::<_, i64>(0)? as u64, r.get(1)?, r.get(2)?))
        })
        .unwrap()
        .map(|r| r.unwrap())
        .collect();
    rows.sort_unstable_by_key(|r| r.0);
    rows
}

fn position_rows(index: &Path) -> Vec<(u64, String, u32)> {
    let conn = Connection::open(index).unwrap();
    let mut st = conn
        .prepare("SELECT kmer_hash, chrom, pos FROM kmer_positions")
        .unwrap();
    let mut rows: Vec<(u64, String, u32)> = st
        .query_map([], |r| {
            Ok((
                r.get::<_, i64>(0)? as u64,
                r.get(1)?,
                r.get::<_, i32>(2)? as u32,
            ))
        })
        .unwrap()
        .map(|r| r.unwrap())
        .collect();
    rows.sort_unstable();
    rows
}

fn gene_rows(index: &Path) -> Vec<(u32, String, String, String, u64, u64)> {
    let conn = Connection::open(index).unwrap();
    let mut st = conn
        .prepare("SELECT gene_index, gene_name, chrom, strand, tx_start, tx_end FROM genes ORDER BY gene_index")
        .unwrap();
    st.query_map([], |r| {
        Ok((
            r.get(0)?,
            r.get(1)?,
            r.get(2)?,
            r.get(3)?,
            r.get(4)?,
            r.get(5)?,
        ))
    })
    .unwrap()
    .map(|r| r.unwrap())
    .collect()
}

fn meta(index: &Path, key: &str) -> Option<String> {
    let conn = Connection::open(index).unwrap();
    conn.query_row("SELECT value FROM meta WHERE key = ?", [key], |r| r.get(0))
        .ok()
}

fn build_param(index: &Path, key: &str) -> String {
    let json = meta(index, "build_params").expect("a stamped index");
    let v: serde_json::Value = serde_json::from_str(&json).unwrap();
    v[key]
        .as_str()
        .unwrap_or_else(|| panic!("no build parameter {key}: {json}"))
        .to_string()
}

/// The index rows the model says the build must write.
fn assert_index_matches(index: &Path, m: &Model, genome: bool) {
    let want: Vec<(u64, u32, Option<i32>)> = m
        .kept
        .iter()
        .map(|(kmer, (gi, _))| (*kmer, *gi as u32, genome.then(|| m.copies[kmer] as i32)))
        .collect();
    assert_eq!(kmer_rows(index), want);
    let mut want_pos: Vec<(u64, String, u32)> = m
        .kept
        .iter()
        .map(|(kmer, (gi, pos))| (*kmer, m.genes[*gi].chrom.to_string(), *pos as u32))
        .collect();
    want_pos.sort_unstable();
    assert_eq!(position_rows(index), want_pos);
}

#[test]
fn the_index_holds_the_k_mers_owned_by_exactly_one_gene_body() {
    let w = repeat_world();
    let args = w.args(11);
    build_fusion_index(&args).unwrap();
    let m = model(&w, &Params::new(11));
    // G1's bases 10..40 also sit in OTHER, so the 20 windows inside them belong to two genes.
    assert!(m.kept.len() < windows(&w.seqs[0].1[0..80], 11).len() + 70 + 90);
    assert_index_matches(&args.output, &m, false);
    // No genome pass: every copy count is NULL.
    assert!(kmer_rows(&args.output).iter().all(|r| r.2.is_none()));
    // The shared windows are absent: G1's window 10 is in OTHER too.
    let shared = canon(&w.seqs[0].1[10..21]);
    assert!(!kmer_rows(&args.output).iter().any(|r| r.0 == shared));
}

#[test]
fn the_gene_table_keeps_true_bounds_strand_and_canonical_order() {
    let w = repeat_world();
    let args = w.args(11);
    build_fusion_index(&args).unwrap();
    let want: Vec<(u32, String, String, String, u64, u64)> = vec![
        (0, "G1".into(), "chr1".into(), "+".into(), 0, 80),
        (1, "OTHER".into(), "chr1".into(), "-".into(), 100, 180),
        (2, "G2".into(), "chr2".into(), "+".into(), 20, 120),
    ];
    assert_eq!(gene_rows(&args.output), want);
    assert_eq!(meta(&args.output, "kmer_size").as_deref(), Some("11"));
    assert_eq!(meta(&args.output, "gene_strand").as_deref(), Some("1"));
    assert_eq!(meta(&args.output, "gene_padding").as_deref(), Some("0"));
    assert_eq!(
        meta(&args.output, "edit_distance_filter").as_deref(),
        Some("0")
    );
    assert_eq!(
        meta(&args.output, "check_genome_uniqueness").as_deref(),
        Some("0")
    );
    assert_eq!(
        meta(&args.output, "max_genome_copies").as_deref(),
        Some("1")
    );
    assert_eq!(
        meta(&args.output, "kintsugi_version").as_deref(),
        Some(env!("CARGO_PKG_VERSION"))
    );
}

#[test]
fn genes_on_contigs_listed_in_another_order_get_the_same_indices() {
    // The FASTA lists chr2 first; the gene order is by chromosome, not by the FASTA's.
    let g_a = dna(111, 60);
    let g_b = dna(112, 60);
    let mut chr1 = dna(113, 120);
    chr1[10..70].copy_from_slice(&g_a);
    let mut chr2 = dna(114, 120);
    chr2[10..70].copy_from_slice(&g_b);
    let w = World::new(
        vec![("chr2", chr2), ("chr1", chr1)],
        vec![
            gene("A", "chr1", 10, 70, '+'),
            gene("B", "chr2", 10, 70, '-'),
        ],
    );
    let args = w.args(11);
    build_fusion_index(&args).unwrap();
    let genes = gene_rows(&args.output);
    assert_eq!(
        genes
            .iter()
            .map(|g| (g.0, g.1.as_str()))
            .collect::<Vec<_>>(),
        vec![(0, "A"), (1, "B")]
    );
    // chr1's k-mers belong to gene 0 whatever the FASTA order.
    let rows = kmer_rows(&args.output);
    let a_kmer = canon(&w.seqs[1].1[10..21]);
    assert_eq!(rows.iter().find(|r| r.0 == a_kmer).unwrap().1, 0);
}

#[test]
fn building_twice_writes_the_same_tables() {
    let w = repeat_world();
    let mut args = w.args(11);
    build_fusion_index(&args).unwrap();
    let first = (
        kmer_rows(&args.output),
        position_rows(&args.output),
        gene_rows(&args.output),
    );
    args.output = w.path("again.duckdb");
    build_fusion_index(&args).unwrap();
    let second = (
        kmer_rows(&args.output),
        position_rows(&args.output),
        gene_rows(&args.output),
    );
    assert_eq!(first, second);
}

#[test]
fn the_build_fingerprint_records_the_parameters_and_the_outputs() {
    let w = repeat_world();
    let mut args = w.args(11);
    args.genes = Some(w.panel(&["G1", "G2"]));
    args.min_gene_kmers = 3;
    args.panel_unique_genes = vec!["G2".into(), "G1".into(), "G2".into()];
    args.gene_padding = 2;
    build_fusion_index(&args).unwrap();
    let out = &args.output;
    assert_eq!(build_param(out, "kmer_size"), "11");
    assert_eq!(build_param(out, "min_gene_kmers"), "3");
    assert_eq!(build_param(out, "gene_padding"), "2");
    assert_eq!(build_param(out, "gene_padding_clip"), "annotated_bodies");
    assert_eq!(build_param(out, "panel_unique_genes"), "G1,G2");
    assert_eq!(build_param(out, "check_genome_uniqueness"), "false");
    assert_eq!(build_param(out, "max_genome_copies"), "1");
    assert_eq!(build_param(out, "edit_distance_filter"), "0");
    assert_eq!(build_param(out, "fasta_primary_contigs_only"), "true");
    assert_eq!(build_param(out, "out_n_genes"), "2");
    assert_eq!(
        build_param(out, "out_n_kmers"),
        kmer_rows(out).len().to_string()
    );
    assert_eq!(build_param(out, "allow_empty_genes"), "none");
    assert_eq!(build_param(out, "out_empty_panel_genes"), "none");
    assert_ne!(build_param(out, "genes_file_sha256"), "none");
    assert!(build_param(out, "gene_annotation_sha256").starts_with("sha256:"));
    assert!(build_param(out, "out_genes_sha256").starts_with("sha256:"));
    let mut plain = w.args(11);
    plain.output = w.path("plain.duckdb");
    build_fusion_index(&plain).unwrap();
    assert_eq!(build_param(&plain.output, "genes_file_sha256"), "none");
}

#[test]
fn a_panel_restricts_the_index_and_ignores_comments_blank_lines_and_a_byte_order_mark() {
    let w = repeat_world();
    let mut args = w.args(11);
    let panel = write(
        w.dir.path(),
        "genes.txt",
        "\u{feff}G1\n# a comment\n\n   G2   \r\n",
    );
    args.genes = Some(panel);
    build_fusion_index(&args).unwrap();
    let mut p = Params::new(11);
    p.panel = Some(vec!["G1", "G2"]);
    let m = model(&w, &p);
    assert_index_matches(&args.output, &m, false);
    let names: Vec<String> = gene_rows(&args.output).into_iter().map(|g| g.1).collect();
    assert_eq!(names, vec!["G1", "G2"]);
}

#[test]
fn a_gene_list_with_a_line_that_is_not_utf8_is_refused_with_the_line_number() {
    let w = repeat_world();
    let mut args = w.args(11);
    let panel = w.path("genes.txt");
    std::fs::write(&panel, b"G1\n# caf\xe9\nG2\n").unwrap();
    args.genes = Some(panel);
    let e = format!("{:#}", build_fusion_index(&args).unwrap_err());
    assert!(
        e.contains("cannot read line 2") && e.contains("partial panel"),
        "{e}"
    );
    assert!(!args.output.exists());
}

#[test]
fn a_panel_name_that_matches_no_gene_is_refused_unless_waived() {
    let w = repeat_world();
    let mut args = w.args(11);
    args.genes = Some(w.panel(&["G1", "NOPE", "ALSO"]));
    let e = build_fusion_index(&args).unwrap_err().to_string();
    assert!(
        e.contains("2 --genes entries matched no gene_name")
            && e.contains("\"ALSO\",\"NOPE\"")
            && e.contains("--allow-empty-genes"),
        "{e}"
    );
    assert!(!args.output.exists());
    // Waiving one of them is not enough.
    args.allow_empty_genes = vec!["NOPE".into()];
    let e = build_fusion_index(&args).unwrap_err().to_string();
    assert!(
        e.contains("1 --genes entry matched no gene_name") && e.contains("\"ALSO\""),
        "{e}"
    );
    // Waiving both builds the index without them and records them.
    args.allow_empty_genes = vec!["NOPE".into(), "ALSO".into()];
    build_fusion_index(&args).unwrap();
    assert_eq!(
        build_param(&args.output, "out_empty_panel_genes"),
        "ALSO,NOPE"
    );
    assert_eq!(build_param(&args.output, "allow_empty_genes"), "ALSO,NOPE");
}

#[test]
fn a_panel_of_only_unmatched_names_is_refused_even_when_waived() {
    let w = repeat_world();
    let mut args = w.args(11);
    args.genes = Some(w.panel(&["NOPE"]));
    args.allow_empty_genes = vec!["NOPE".into()];
    let e = build_fusion_index(&args).unwrap_err().to_string();
    assert!(
        e.contains("no genes from --genes matched any gene_name"),
        "{e}"
    );
}

#[test]
fn a_waiver_for_a_gene_that_is_not_empty_is_recorded_and_changes_nothing() {
    let w = repeat_world();
    let mut args = w.args(11);
    args.genes = Some(w.panel(&["G1"]));
    args.allow_empty_genes = vec!["G1".into()];
    build_fusion_index(&args).unwrap();
    assert_eq!(build_param(&args.output, "allow_empty_genes"), "G1");
    assert_eq!(build_param(&args.output, "out_empty_panel_genes"), "none");
}

#[test]
fn a_panel_gene_that_loses_every_k_mer_to_min_gene_kmers_fails_the_build() {
    let w = repeat_world();
    let mut args = w.args(11);
    args.genes = Some(w.panel(&["G1", "G2"]));
    args.min_gene_kmers = 1000;
    let e = build_fusion_index(&args).unwrap_err().to_string();
    assert!(
        e.contains("2 --genes panel genes would have no k-mers in the index")
            && e.contains("G1,G2"),
        "{e}"
    );
    // Waived, the same build succeeds with an empty k-mer table and names the genes.
    args.allow_empty_genes = vec!["G1".into(), "G2".into()];
    build_fusion_index(&args).unwrap();
    assert!(kmer_rows(&args.output).is_empty());
    assert_eq!(build_param(&args.output, "out_empty_panel_genes"), "G1,G2");
    assert_eq!(
        gene_rows(&args.output).len(),
        2,
        "the genes stay in the table"
    );
}

#[test]
fn a_failed_build_leaves_an_existing_index_untouched() {
    let w = repeat_world();
    let mut args = w.args(11);
    build_fusion_index(&args).unwrap();
    let before = std::fs::read(&args.output).unwrap();
    args.genes = Some(w.panel(&["NOPE"]));
    assert!(build_fusion_index(&args).is_err());
    assert_eq!(std::fs::read(&args.output).unwrap(), before);
}

#[test]
fn min_gene_kmers_removes_the_k_mers_of_a_gene_below_the_threshold() {
    let w = repeat_world();
    let mut args = w.args(11);
    let m1 = model(&w, &Params::new(11));
    let mut per_gene = [0u32; 3];
    for (gi, _) in m1.kept.values() {
        per_gene[*gi] += 1;
    }
    // A threshold just above the two smaller genes' counts drops exactly those two.
    let min = *per_gene.iter().min().unwrap() + 1;
    assert_eq!(
        per_gene.iter().filter(|&&c| c < min).count(),
        2,
        "{per_gene:?}"
    );
    args.min_gene_kmers = min;
    build_fusion_index(&args).unwrap();
    let mut p = Params::new(11);
    p.min_kmers = min;
    let m = model(&w, &p);
    assert_index_matches(&args.output, &m, false);
    assert_eq!(
        gene_rows(&args.output).len(),
        3,
        "the dropped genes stay in the genes table"
    );
}

#[test]
fn min_gene_kmers_of_zero_keeps_a_gene_with_no_k_mers() {
    // A gene shorter than k holds no window at all.
    let seq = dna(121, 100);
    let w = World::new(
        vec![("chr1", seq)],
        vec![
            gene("LONG", "chr1", 0, 60, '+'),
            gene("TINY", "chr1", 70, 75, '+'),
        ],
    );
    let mut args = w.args(11);
    args.min_gene_kmers = 0;
    build_fusion_index(&args).unwrap();
    assert_eq!(gene_rows(&args.output).len(), 2);
    assert!(kmer_rows(&args.output).iter().all(|r| r.1 == 0));
    // With the default of 1 the same gene is dropped from the k-mers but not the table.
    args.output = w.path("one.duckdb");
    args.min_gene_kmers = 1;
    build_fusion_index(&args).unwrap();
    assert_eq!(gene_rows(&args.output).len(), 2);
}

#[test]
fn the_genome_pass_keeps_only_k_mers_with_a_single_genome_copy_by_default() {
    let w = repeat_world();
    let mut args = w.args(11);
    args.check_genome_uniqueness = true;
    build_fusion_index(&args).unwrap();
    let mut p = Params::new(11);
    p.genome = true;
    let m = model(&w, &p);
    assert_index_matches(&args.output, &m, true);
    assert!(kmer_rows(&args.output).iter().all(|r| r.2 == Some(1)));
    assert_eq!(
        meta(&args.output, "check_genome_uniqueness").as_deref(),
        Some("1")
    );
    // Without the pass, k-mers repeated outside the indexed genes stay in the index.
    let mut plain = w.args(11);
    plain.output = w.path("plain.duckdb");
    build_fusion_index(&plain).unwrap();
    assert!(kmer_rows(&plain.output).len() > kmer_rows(&args.output).len());
}

#[test]
fn raising_max_genome_copies_keeps_k_mers_up_to_that_many_copies() {
    let w = repeat_world();
    for max in [2u32, 3] {
        let mut args = w.args(11);
        args.output = w.path(&format!("max{max}.duckdb"));
        args.genes = Some(w.panel(&["G1", "G2"]));
        args.check_genome_uniqueness = true;
        args.max_genome_copies = max;
        build_fusion_index(&args).unwrap();
        let mut p = Params::new(11);
        p.panel = Some(vec!["G1", "G2"]);
        p.genome = true;
        p.max_copies = max;
        let m = model(&w, &p);
        assert_index_matches(&args.output, &m, true);
        let copies: BTreeSet<i32> = kmer_rows(&args.output).iter().filter_map(|r| r.2).collect();
        assert_eq!(
            copies,
            (1..=max as i32).collect::<BTreeSet<_>>(),
            "max {max}"
        );
    }
}

#[test]
fn panel_unique_genes_keep_their_repeated_k_mers_under_the_genome_filters() {
    let w = repeat_world();
    let mut args = w.args(11);
    args.genes = Some(w.panel(&["G1", "G2"]));
    args.check_genome_uniqueness = true;
    args.panel_unique_genes = vec!["G1".into()];
    build_fusion_index(&args).unwrap();
    let mut p = Params::new(11);
    p.panel = Some(vec!["G1", "G2"]);
    p.genome = true;
    p.exempt = vec!["G1"];
    let m = model(&w, &p);
    assert_index_matches(&args.output, &m, true);
    let rows = kmer_rows(&args.output);
    // G1 keeps k-mers with 2 and 3 copies (their true copy count is still recorded); G2 keeps only
    // single-copy ones.
    assert!(rows.iter().any(|r| r.1 == 0 && r.2 == Some(3)));
    assert!(rows.iter().any(|r| r.1 == 0 && r.2 == Some(2)));
    assert!(rows.iter().filter(|r| r.1 == 1).all(|r| r.2 == Some(1)));
}

#[test]
fn a_panel_unique_gene_that_is_not_in_the_index_is_refused() {
    let w = repeat_world();
    let mut args = w.args(11);
    args.panel_unique_genes = vec!["G1".into(), "G 1".into()];
    let e = build_fusion_index(&args).unwrap_err().to_string();
    assert!(
        e.contains("--panel-unique-genes names an entry not in the index gene set")
            && e.contains("\"G 1\""),
        "{e}"
    );
    // A gene outside --genes is not in the index gene set either.
    args.panel_unique_genes = vec!["OTHER".into()];
    args.genes = Some(w.panel(&["G1"]));
    let e = build_fusion_index(&args).unwrap_err().to_string();
    assert!(e.contains("\"OTHER\""), "{e}");
}

#[test]
fn panel_unique_genes_without_a_genome_filter_change_nothing() {
    let w = repeat_world();
    let mut args = w.args(11);
    args.panel_unique_genes = vec!["G1".into()];
    build_fusion_index(&args).unwrap();
    let mut p = Params::new(11);
    p.exempt = vec!["G1"];
    assert_index_matches(&args.output, &model(&w, &p), false);
    assert_eq!(build_param(&args.output, "panel_unique_genes"), "G1");
}

/// Two copies of a gene's bases 30..50 with one substitution (at the tenth base) and another
/// with two (the sixth and ninth), outside the gene.
fn mutated_world() -> World {
    let g1 = dna(131, 100);
    let mut chr1 = dna(132, 300);
    chr1[0..100].copy_from_slice(&g1);
    chr1[150..170].copy_from_slice(&g1[30..50]);
    chr1[160] = if chr1[160] == b'A' { b'C' } else { b'A' };
    chr1[200..220].copy_from_slice(&g1[60..80]);
    for i in [205, 208] {
        chr1[i] = if chr1[i] == b'A' { b'C' } else { b'A' };
    }
    World::new(vec![("chr1", chr1)], vec![gene("G1", "chr1", 0, 100, '+')])
}

#[test]
fn the_edit_distance_filter_drops_k_mers_one_substitution_from_another_genome_k_mer() {
    let w = mutated_world();
    let mut args = w.args(13);
    args.edit_distance_filter = 1;
    build_fusion_index(&args).unwrap();
    let mut p = Params::new(13);
    p.ed = 1;
    let m = model(&w, &p);
    assert_index_matches(&args.output, &m, false);
    let none = model(&w, &Params::new(13));
    // The windows of the gene that the one-substitution copy neighbours are gone; the rest stay.
    assert!(m.kept.len() < none.kept.len());
    assert_eq!(
        meta(&args.output, "edit_distance_filter").as_deref(),
        Some("1")
    );
}

#[test]
fn the_edit_distance_filter_at_two_also_drops_two_substitution_neighbors() {
    let w = mutated_world();
    let mut a1 = w.args(13);
    a1.edit_distance_filter = 1;
    build_fusion_index(&a1).unwrap();
    let mut a2 = w.args(13);
    a2.output = w.path("ed2.duckdb");
    a2.edit_distance_filter = 2;
    build_fusion_index(&a2).unwrap();
    let mut p = Params::new(13);
    p.ed = 2;
    assert_index_matches(&a2.output, &model(&w, &p), false);
    assert!(kmer_rows(&a2.output).len() < kmer_rows(&a1.output).len());
}

#[test]
fn panel_unique_genes_are_exempt_from_the_edit_distance_filter() {
    let w = mutated_world();
    let mut args = w.args(13);
    args.edit_distance_filter = 1;
    args.panel_unique_genes = vec!["G1".into()];
    build_fusion_index(&args).unwrap();
    let mut p = Params::new(13);
    p.ed = 1;
    p.exempt = vec!["G1"];
    let m = model(&w, &p);
    assert_index_matches(&args.output, &m, false);
    assert_eq!(m.kept.len(), model(&w, &Params::new(13)).kept.len());
}

#[test]
fn a_padded_gene_is_extracted_over_its_window_and_the_pad_stops_at_neighbors() {
    // G4 and G1 touch, G3 (outside the panel) starts 2 bases past G1: a 5 bp pad is stopped at
    // each neighbouring body, whether or not the neighbour is in the panel.
    let w = World::new(
        vec![("chr1", dna(141, 400))],
        vec![
            gene("G4", "chr1", 2, 30, '+'),
            gene("G1", "chr1", 30, 60, '+'),
            gene("G3", "chr1", 62, 80, '-'),
            gene("G5", "chr1", 200, 240, '+'),
        ],
    );
    let mut args = w.args(11);
    args.genes = Some(w.panel(&["G4", "G1", "G5"]));
    args.gene_padding = 5;
    args.gene_stats_output = Some(w.path("stats.tsv"));
    build_fusion_index(&args).unwrap();
    let mut p = Params::new(11);
    p.panel = Some(vec!["G4", "G1", "G5"]);
    p.pad = 5;
    let m = model(&w, &p);
    assert_eq!(
        m.pads,
        vec![(2, 0, vec!["G1"]), (0, 2, vec!["G3", "G4"]), (5, 5, vec![]),]
    );
    assert_index_matches(&args.output, &m, false);
    // The genes table keeps the true bounds.
    let g: Vec<(String, u64, u64)> = gene_rows(&args.output)
        .into_iter()
        .map(|g| (g.1, g.4, g.5))
        .collect();
    assert_eq!(
        g,
        vec![
            ("G4".into(), 2, 30),
            ("G1".into(), 30, 60),
            ("G5".into(), 200, 240)
        ]
    );
    assert_eq!(meta(&args.output, "gene_padding").as_deref(), Some("5"));
    // The statistics report the pad kept on each side and who stopped it.
    let tsv = std::fs::read_to_string(args.gene_stats_output.as_ref().unwrap()).unwrap();
    let rows: Vec<Vec<&str>> = tsv
        .lines()
        .skip(1)
        .map(|l| l.split('\t').collect())
        .collect();
    let tail = |r: &Vec<&str>| {
        (
            r[r.len() - 3].to_string(),
            r[r.len() - 2].to_string(),
            r[r.len() - 1].to_string(),
        )
    };
    assert_eq!(tail(&rows[0]), ("2".into(), "0".into(), "G1".into()));
    assert_eq!(tail(&rows[1]), ("0".into(), "2".into(), "G3,G4".into()));
    assert_eq!(tail(&rows[2]), ("5".into(), "5".into(), "none".into()));
    assert_eq!(build_param(&args.output, "gene_padding"), "5");
}

#[test]
fn a_gene_pad_larger_than_the_contig_end_is_clamped_when_extracting() {
    let seq = dna(151, 100);
    let w = World::new(
        vec![("chr1", seq.clone())],
        vec![gene("E", "chr1", 60, 95, '+')],
    );
    let mut args = w.args(11);
    args.gene_padding = 50;
    build_fusion_index(&args).unwrap();
    // The window is [10, 100): the last window starts at 89.
    let want: BTreeSet<u64> = windows(&seq[10..100], 11)
        .into_iter()
        .map(|(h, _)| h)
        .collect();
    let got: BTreeSet<u64> = kmer_rows(&args.output).into_iter().map(|r| r.0).collect();
    assert_eq!(got, want);
    let max_pos = position_rows(&args.output)
        .iter()
        .map(|r| r.2)
        .max()
        .unwrap();
    assert_eq!(max_pos, 89);
}

#[test]
fn the_unique_k_mer_bed_merges_touching_and_overlapping_windows_per_chromosome() {
    let w = repeat_world();
    let mut args = w.args(11);
    args.bed_output = Some(w.path("unique.bed"));
    build_fusion_index(&args).unwrap();
    let m = model(&w, &Params::new(11));
    let mut want = String::new();
    for chrom in ["chr1", "chr2"] {
        let pos: Vec<usize> = m
            .kept
            .values()
            .filter(|(gi, _)| m.genes[*gi].chrom == chrom)
            .map(|(_, p)| *p)
            .collect();
        for (a, b) in merge(pos, 11) {
            want.push_str(&format!("{chrom}\t{a}\t{b}\n"));
        }
    }
    assert!(!want.is_empty());
    assert_eq!(
        std::fs::read_to_string(args.bed_output.unwrap()).unwrap(),
        want
    );
}

#[test]
fn the_bed_follows_the_fasta_order_of_chromosomes() {
    let a = dna(161, 60);
    let b = dna(162, 60);
    let w = World::new(
        vec![("chr2", b.clone()), ("chr1", a.clone())],
        vec![gene("A", "chr1", 0, 60, '+'), gene("B", "chr2", 0, 60, '+')],
    );
    let mut args = w.args(11);
    args.bed_output = Some(w.path("u.bed"));
    build_fusion_index(&args).unwrap();
    // Each gene's 50 windows touch, so each chromosome is one interval [0, 60).
    assert_eq!(
        std::fs::read_to_string(args.bed_output.unwrap()).unwrap(),
        "chr2\t0\t60\nchr1\t0\t60\n"
    );
}

/// The label the per-copy BED gives an interval: the sorted names of the annotated gene bodies
/// covering each occurrence's start, plus `intergenic` when some occurrence is outside all.
fn expected_label(w: &World, tier: &BTreeSet<u64>, k: usize) -> String {
    let mut names: BTreeSet<&str> = BTreeSet::new();
    let mut intergenic = false;
    for (chrom, seq) in &w.seqs {
        for (kmer, off) in windows(seq, k) {
            if !tier.contains(&kmer) {
                continue;
            }
            let hit: Vec<&str> = w
                .genes
                .iter()
                .filter(|g| g.chrom == chrom && g.start <= off && off < g.end)
                .map(|g| g.name)
                .collect();
            if hit.is_empty() {
                intergenic = true;
            }
            names.extend(hit);
        }
    }
    let mut parts: Vec<&str> = names.into_iter().collect();
    if intergenic {
        parts.push("intergenic");
    }
    parts.join(",")
}

#[test]
fn per_copy_beds_split_the_retained_k_mers_by_genome_copy_number() {
    let w = repeat_world();
    let k = 11;
    let mut args = w.args(k as u8);
    args.genes = Some(w.panel(&["G1", "G2"]));
    args.check_genome_uniqueness = true;
    args.max_genome_copies = 2;
    let prefix = w.path("tiers");
    args.bed_output_by_copies = Some(prefix.clone());
    build_fusion_index(&args).unwrap();
    let mut p = Params::new(k);
    p.panel = Some(vec!["G1", "G2"]);
    p.genome = true;
    p.max_copies = 2;
    let m = model(&w, &p);
    // Tier 3 is above --max-genome-copies: no file.
    assert!(!w.path("tiers.copies3.bed").exists());
    for tier in 1..=2u32 {
        let in_tier: Vec<(&u64, &(usize, usize))> = m
            .kept
            .iter()
            .filter(|(kmer, _)| m.copies[*kmer] == tier)
            .collect();
        assert!(!in_tier.is_empty(), "tier {tier} is empty in the fixture");
        let mut want = String::new();
        for chrom in ["chr1", "chr2"] {
            let sel: Vec<(usize, u64)> = in_tier
                .iter()
                .filter(|(_, (gi, _))| m.genes[*gi].chrom == chrom)
                .map(|(h, (_, pos))| (*pos, **h))
                .collect();
            let mut sorted = sel.clone();
            sorted.sort_unstable();
            // Intervals merge by position; each carries the label of its own k-mers.
            let mut cur: Option<(usize, usize, BTreeSet<u64>)> = None;
            let mut groups: Vec<(usize, usize, BTreeSet<u64>)> = Vec::new();
            for (pos, h) in sorted {
                match cur.as_mut() {
                    Some(c) if pos <= c.1 => {
                        c.1 = c.1.max(pos + k);
                        c.2.insert(h);
                    }
                    _ => {
                        groups.extend(cur.take());
                        cur = Some((pos, pos + k, BTreeSet::from([h])));
                    }
                }
            }
            groups.extend(cur);
            for (a, b, set) in groups {
                if tier == 1 {
                    want.push_str(&format!("{chrom}\t{a}\t{b}\n"));
                } else {
                    want.push_str(&format!(
                        "{chrom}\t{a}\t{b}\t{}\n",
                        expected_label(&w, &set, k)
                    ));
                }
            }
        }
        let got = std::fs::read_to_string(w.path(&format!("tiers.copies{tier}.bed"))).unwrap();
        assert_eq!(got, want, "tier {tier}");
        if tier == 2 {
            // The repeats were planted in an unindexed gene body and in intergenic sequence.
            assert!(got.contains("G1,OTHER"), "{got}");
            assert!(got.contains("G2,intergenic"), "{got}");
        }
    }
}

#[test]
fn an_empty_copy_tier_writes_no_file() {
    let w = repeat_world();
    let mut args = w.args(11);
    args.genes = Some(w.panel(&["G1"]));
    args.check_genome_uniqueness = true;
    args.max_genome_copies = 5;
    args.bed_output_by_copies = Some(w.path("t"));
    build_fusion_index(&args).unwrap();
    // G1's k-mers occur once, twice or three times; none four or five times.
    assert!(w.path("t.copies1.bed").exists());
    assert!(w.path("t.copies2.bed").exists());
    assert!(w.path("t.copies3.bed").exists());
    assert!(!w.path("t.copies4.bed").exists());
    assert!(!w.path("t.copies5.bed").exists());
}

#[test]
fn the_copy_histogram_counts_the_candidate_k_mers_by_genome_copy_number() {
    let w = repeat_world();
    let mut args = w.args(11);
    args.genes = Some(w.panel(&["G1", "G2"]));
    args.check_genome_uniqueness = true;
    args.max_genome_copies = 1;
    args.copy_histogram_output = Some(w.path("hist.tsv"));
    build_fusion_index(&args).unwrap();
    let mut p = Params::new(11);
    p.panel = Some(vec!["G1", "G2"]);
    p.genome = true;
    let m = model(&w, &p);
    let mut hist: BTreeMap<u32, u64> = BTreeMap::new();
    for kmer in m.stats_set.keys() {
        *hist.entry(m.copies[kmer]).or_insert(0) += 1;
    }
    let mut want = String::from("copies\tn_kmers\n");
    for (c, n) in &hist {
        want.push_str(&format!("{c}\t{n}\n"));
    }
    // The histogram is over the whole candidate set, before the copy cap removes anything.
    assert!(hist.len() >= 3, "{hist:?}");
    assert_eq!(
        std::fs::read_to_string(args.copy_histogram_output.unwrap()).unwrap(),
        want
    );
}

fn pct(num: usize, den: usize) -> String {
    format!(
        "{:.2}",
        if den > 0 {
            num as f64 / den as f64 * 100.0
        } else {
            0.0
        }
    )
}

#[test]
fn the_gene_stats_report_unique_k_mers_coverage_and_copy_buckets_per_gene() {
    let w = repeat_world();
    let k = 11;
    let mut args = w.args(k as u8);
    args.check_genome_uniqueness = true;
    args.max_genome_copies = 2;
    args.gene_stats_output = Some(w.path("stats.tsv"));
    build_fusion_index(&args).unwrap();
    let mut p = Params::new(k);
    p.genome = true;
    p.max_copies = 2;
    let m = model(&w, &p);
    let tsv = std::fs::read_to_string(args.gene_stats_output.as_ref().unwrap()).unwrap();
    let mut lines = tsv.lines();
    // The documented columns (pins the current column names and order).
    assert_eq!(
        lines.next().unwrap(),
        "gene\tchrom\tstart\tend\tbody_len\tpanel_unique_kmers\tkmer_windows\tpct_unique_windows\t\
         covered_bases\tpct_unique_bases\tn_copies_1\tn_copies_2\tn_copies_3_10\tn_copies_gt10\t\
         genome_unique_pct_bases\trelaxed_pct_bases\tpad_left_bp\tpad_right_bp\tpad_clipped_by"
    );
    for (gi, g) in m.genes.iter().enumerate() {
        let mine: Vec<(usize, u32)> = m
            .stats_set
            .iter()
            .filter(|(_, (i, _))| *i == gi)
            .map(|(kmer, (_, pos))| (*pos, m.copies[kmer]))
            .collect();
        let body = g.end - g.start;
        let windows_n = body - (k - 1);
        let covered = |sel: Vec<usize>| -> usize { merge(sel, k).iter().map(|(a, b)| b - a).sum() };
        let all: Vec<usize> = mine.iter().map(|x| x.0).collect();
        let n = |lo: u32, hi: u32| mine.iter().filter(|x| (lo..=hi).contains(&x.1)).count();
        let eq1: Vec<usize> = mine.iter().filter(|x| x.1 == 1).map(|x| x.0).collect();
        let le2: Vec<usize> = mine.iter().filter(|x| x.1 <= 2).map(|x| x.0).collect();
        let want = [
            g.name.to_string(),
            g.chrom.to_string(),
            g.start.to_string(),
            g.end.to_string(),
            body.to_string(),
            mine.len().to_string(),
            windows_n.to_string(),
            pct(mine.len(), windows_n),
            covered(all.clone()).to_string(),
            pct(covered(all), body),
            n(1, 1).to_string(),
            n(2, 2).to_string(),
            n(3, 10).to_string(),
            n(11, u32::MAX).to_string(),
            pct(covered(eq1), body),
            pct(covered(le2), body),
            "0".into(),
            "0".into(),
            "none".into(),
        ]
        .join("\t");
        assert_eq!(lines.next().unwrap(), want, "gene {}", g.name);
    }
    assert!(lines.next().is_none());
}

#[test]
fn the_gene_stats_without_a_genome_pass_have_no_copy_columns() {
    let w = repeat_world();
    let mut args = w.args(11);
    args.gene_stats_output = Some(w.path("stats.tsv"));
    build_fusion_index(&args).unwrap();
    let tsv = std::fs::read_to_string(args.gene_stats_output.as_ref().unwrap()).unwrap();
    let header: Vec<&str> = tsv.lines().next().unwrap().split('\t').collect();
    assert_eq!(header.len(), 13);
    assert!(!header.contains(&"n_copies_1"));
    assert_eq!(
        &header[10..],
        ["pad_left_bp", "pad_right_bp", "pad_clipped_by"]
    );
    let m = model(&w, &Params::new(11));
    let first: Vec<&str> = tsv.lines().nth(1).unwrap().split('\t').collect();
    let n_g1 = m.stats_set.values().filter(|(gi, _)| *gi == 0).count();
    assert_eq!((first[0], first[5]), ("G1", n_g1.to_string().as_str()));
}

#[test]
fn stats_are_written_before_the_min_gene_kmers_drop() {
    // A gene that --min-gene-kmers removes from the index still reports its real counts.
    let w = repeat_world();
    let mut args = w.args(11);
    args.min_gene_kmers = 100_000;
    args.gene_stats_output = Some(w.path("stats.tsv"));
    build_fusion_index(&args).unwrap();
    assert!(kmer_rows(&args.output).is_empty());
    let tsv = std::fs::read_to_string(args.gene_stats_output.unwrap()).unwrap();
    let m = model(&w, &Params::new(11));
    for (gi, line) in tsv.lines().skip(1).enumerate() {
        let n = m.stats_set.values().filter(|(i, _)| *i == gi).count();
        assert_eq!(line.split('\t').nth(5).unwrap(), n.to_string());
        assert!(n > 0);
    }
}

#[test]
fn option_combinations_that_need_the_genome_pass_are_refused_without_it() {
    let w = repeat_world();
    let mut a = w.args(11);
    a.max_genome_copies = 2;
    let e = build_fusion_index(&a).unwrap_err().to_string();
    assert!(
        e.contains("--max-genome-copies > 1 requires --check-genome-uniqueness"),
        "{e}"
    );
    let mut a = w.args(11);
    a.copy_histogram_output = Some(w.path("h.tsv"));
    let e = build_fusion_index(&a).unwrap_err().to_string();
    assert!(
        e.contains("--copy-histogram-output requires --check-genome-uniqueness"),
        "{e}"
    );
    assert!(!w.path("h.tsv").exists());
    let mut a = w.args(11);
    a.bed_output_by_copies = Some(w.path("t"));
    let e = build_fusion_index(&a).unwrap_err().to_string();
    assert!(
        e.contains("--bed-output-by-copies requires --check-genome-uniqueness"),
        "{e}"
    );
}

#[test]
fn a_zero_max_genome_copies_is_refused() {
    let w = repeat_world();
    let mut a = w.args(11);
    a.check_genome_uniqueness = true;
    a.max_genome_copies = 0;
    let e = build_fusion_index(&a).unwrap_err().to_string();
    assert!(e.contains("--max-genome-copies must be >= 1"), "{e}");
}

#[test]
fn a_k_outside_one_to_thirty_one_is_refused() {
    let w = repeat_world();
    for k in [0u8, 32] {
        let e = build_fusion_index(&w.args(k)).unwrap_err().to_string();
        assert!(
            e.contains("--kmer-size must be between 1 and 31"),
            "{k}: {e}"
        );
    }
    assert!(!w.path("index.duckdb").exists());
}

#[test]
fn an_annotation_with_no_gene_rows_is_refused_with_the_supported_formats() {
    let w = repeat_world();
    let mut a = w.args(11);
    a.gene_annotation = write(w.dir.path(), "empty.gtf", "# nothing here\n");
    let e = build_fusion_index(&a).unwrap_err().to_string();
    assert!(
        e.contains("no gene records found") && e.contains("GTF"),
        "{e}"
    );
}

#[test]
fn an_annotation_whose_contig_names_match_no_fasta_sequence_is_refused_naming_both_sides() {
    let w = repeat_world();
    let mut a = w.args(11);
    a.gene_annotation = write(
        w.dir.path(),
        "ens.gtf",
        "1\tsrc\tgene\t1\t80\t.\t+\t.\tgene_name \"G1\";\n",
    );
    let e = build_fusion_index(&a).unwrap_err().to_string();
    assert!(
        e.contains("no annotation contig matches any FASTA sequence")
            && e.contains("\"1\"")
            && e.contains("\"chr1\""),
        "{e}"
    );
    assert!(!a.output.exists());
}

#[test]
fn genes_on_a_contig_the_fasta_lacks_contribute_no_k_mers_but_stay_in_the_gene_table() {
    let w = repeat_world();
    let mut a = w.args(11);
    a.gene_annotation = write(
        w.dir.path(),
        "extra.gtf",
        &format!(
            "{}chrZ\tsrc\tgene\t1\t80\t.\t+\t.\tgene_name \"LOST\";\n",
            std::fs::read_to_string(&w.gtf).unwrap()
        ),
    );
    build_fusion_index(&a).unwrap();
    let rows = gene_rows(&a.output);
    assert_eq!(rows.last().unwrap().1, "LOST");
    assert!(kmer_rows(&a.output).iter().all(|r| r.1 != 3));
}

#[test]
fn a_missing_fasta_index_or_annotation_is_refused_by_name() {
    let w = repeat_world();
    let mut a = w.args(11);
    a.fasta = w.path("nothing.fa");
    let e = format!("{:#}", build_fusion_index(&a).unwrap_err());
    assert!(e.contains("nothing.fa"), "{e}");
    let mut a = w.args(11);
    a.gene_annotation = w.path("nothing.gtf");
    let e = format!("{:#}", build_fusion_index(&a).unwrap_err());
    assert!(e.contains("nothing.gtf"), "{e}");
}

#[test]
fn k_mers_of_a_gene_on_two_contigs_that_repeat_each_other_are_all_dropped() {
    // The same 60 bases as one gene on chrX and again on chrY (a PAR-like pair): the two bodies are
    // different genes of the same name, so every shared k-mer is cross-gene and is dropped.
    let shared = dna(171, 60);
    let mut x = dna(172, 100);
    x[20..80].copy_from_slice(&shared);
    let mut y = dna(173, 100);
    y[20..80].copy_from_slice(&shared);
    let w = World::new(
        vec![("chrX", x), ("chrY", y)],
        vec![
            gene("PAR", "chrX", 20, 80, '+'),
            gene("PAR", "chrY", 20, 80, '+'),
        ],
    );
    let mut a = w.args(11);
    a.min_gene_kmers = 0;
    build_fusion_index(&a).unwrap();
    assert_eq!(gene_rows(&a.output).len(), 2);
    assert!(kmer_rows(&a.output).is_empty());
}
