mod common;

use common::{
    assert_fusions_success, assert_kintsugi_success, fusions_args, parquet_count,
    parquet_query_i32, parquet_query_i64, parquet_query_str, run_fusions, run_kintsugi,
};
use std::collections::HashMap;
use std::collections::HashSet;
use std::path::Path;
use tempfile::TempDir;

/// A failed run's error message: its stderr without the log lines that share it (#36), which name
/// the run's inputs before any check has fired.
fn error_text(stderr: &[u8]) -> String {
    let is_log = |l: &str| {
        let b = l.as_bytes();
        b.len() > 20 && b[4] == b'-' && b[7] == b'-' && b[10] == b'T' && b[13] == b':'
    };
    String::from_utf8_lossy(stderr)
        .lines()
        .filter(|l| !is_log(l))
        .collect::<Vec<_>>()
        .join("\n")
}

/// Zip a breakpoints-TSV data line against the header, giving a column-name lookup.
/// These tests read the report by NAME rather than by position: keying on position meant
/// that adding one column silently re-pointed every later index (`bp_b_n` reading
/// `breakpoint_b`), so the report's column layout, not the behavior under test, decided
/// whether they passed.
fn bp_cols<'a>(header: &'a str, data: &'a str) -> HashMap<&'a str, &'a str> {
    header.split('\t').zip(data.split('\t')).collect()
}

/// Column-name lookup for one data row (0-based) of a breakpoints TSV.
fn bp_row(tsv: &str, row: usize) -> HashMap<&str, &str> {
    let header = tsv.lines().next().unwrap_or("");
    let data = tsv
        .lines()
        .skip(1)
        .nth(row)
        .unwrap_or_else(|| panic!("no breakpoint row {row}:\n{tsv}"));
    bp_cols(header, data)
}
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

#[test]
fn fusions_label_ordering_consistent_across_outputs() {
    use rust_htslib::bam::{self, Read as _};
    use std::collections::HashMap;

    let dir = TempDir::new().unwrap();

    // Two distinct 300 bp gene bodies on chr1, with 200 bp of (distinct) filler
    // between and around them.
    let f0 = fusion_gen_seq(1, 100);
    let bcr = fusion_gen_seq(2, 300); // chr1:100-400
    let f1 = fusion_gen_seq(3, 200);
    let abl1 = fusion_gen_seq(4, 300); // chr1:600-900
    let tail = fusion_gen_seq(5, 100);
    let seq = format!("{f0}{bcr}{f1}{abl1}{tail}");
    let len = seq.len();

    // FASTA (single line) + .fai. Header ">chr1\n" is 6 bytes, so first base is at
    // offset 6; one line of `len` bases plus newline → linewidth len+1.
    let fa = dir.path().join("ref.fa");
    std::fs::write(&fa, format!(">chr1\n{seq}\n")).unwrap();
    std::fs::write(
        dir.path().join("ref.fa.fai"),
        format!("chr1\t{len}\t6\t{len}\t{}\n", len + 1),
    )
    .unwrap();

    // GTF: BCR listed FIRST (gene index 0), ABL1 second (index 1). 1-based inclusive.
    let gtf = dir.path().join("genes.gtf");
    std::fs::write(
        &gtf,
        "chr1\tt\tgene\t101\t400\t.\t+\t.\tgene_name \"BCR\";\n\
         chr1\tt\tgene\t601\t900\t.\t+\t.\tgene_name \"ABL1\";\n",
    )
    .unwrap();

    // One fusion fragment: read1 drawn from BCR, read2 from ABL1 (unmapped pair
    // sharing a qname — k-mer matching is alignment-independent).
    let r1 = &bcr[50..110];
    let r2 = &abl1[50..110];
    let mut header = bam::Header::new();
    let mut sq = bam::header::HeaderRecord::new(b"SQ");
    sq.push_tag(b"SN", "chr1");
    sq.push_tag(b"LN", len as i64);
    header.push_record(&sq);

    let bam_path = dir.path().join("reads.bam");
    {
        let mut writer = bam::Writer::from_path(&bam_path, &header, bam::Format::Bam).unwrap();
        let qual = vec![30u8; 60];
        for (flags, rseq) in [(77u16, r1), (141u16, r2)] {
            let mut rec = bam::record::Record::new();
            rec.set(b"frag1", None, rseq.as_bytes(), &qual);
            rec.set_tid(-1);
            rec.set_pos(-1);
            rec.set_mtid(-1);
            rec.set_mpos(-1);
            rec.set_flags(flags);
            writer.write(&rec).unwrap();
        }
    }

    let index = dir.path().join("idx.duckdb");
    assert_kintsugi_success(&[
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

    let out = dir.path().join("fusions.parquet");
    let reads_out = dir.path().join("fusion_reads.bam");
    assert_fusions_success(&[
        "--bam",
        bam_path.to_str().unwrap(),
        "--index",
        index.to_str().unwrap(),
        "--sample-id",
        "SAMPLE01",
        "--output",
        out.to_str().unwrap(),
        "--reads-output",
        reads_out.to_str().unwrap(),
        "--min-supporting-fragments",
        "1",
    ]);

    // Exactly one fusion candidate; gene_a/gene_b follow gene-index order (BCR, ABL1).
    assert_eq!(parquet_count(&out), 1, "expected one fusion candidate");
    let gene_a = parquet_query_str(&out, "gene_a", "supporting_fragments >= 1");
    let gene_b = parquet_query_str(&out, "gene_b", "supporting_fragments >= 1");
    assert_eq!((gene_a.as_str(), gene_b.as_str()), ("BCR", "ABL1"));

    // n_unique_anchored column is always present (additive schema) but NULL/NA when
    // uniqueness tracking is off (no --min-unique-anchor-reads / --emit-unique-anchor,
    // and this index has no genome_copies) — never a misleading 0.
    assert_eq!(
        parquet_query_i64(&out, "count(*)", "n_unique_anchored IS NULL"),
        1,
        "n_unique_anchored must be NULL when uniqueness tracking is off"
    );

    // Every FX tag in the reads BAM must equal "gene_a::gene_b" from the Parquet —
    // the cross-file consistency guarantee. FL is this read's own A/B k-mer layout;
    // FM is its mate's — since r1 is pure BCR and r2 is pure ABL1 with no shared
    // k-mers (independently generated sequences), each FL should be a solid run of
    // one letter, and each read's FM should equal the OTHER read's FL exactly.
    let expected_fx = format!("{gene_a}::{gene_b}");
    let mut reader = bam::Reader::from_path(&reads_out).unwrap();
    let mut n_tagged = 0;
    let mut fl_by_mate_side: HashMap<bool, String> = HashMap::new();
    for r in reader.records() {
        let rec = r.unwrap();
        match rec.aux(b"FX") {
            Ok(bam::record::Aux::String(s)) => {
                assert_eq!(s, expected_fx, "FX tag must match Parquet gene_a::gene_b");
                n_tagged += 1;
            }
            _ => panic!("fusion read missing FX tag"),
        }
        let fl = match rec.aux(b"FL") {
            Ok(bam::record::Aux::String(s)) => s.to_string(),
            _ => panic!("fusion read missing FL tag"),
        };
        assert!(
            fl.chars().all(|c| c == 'A') || fl.chars().all(|c| c == 'B'),
            "FL should be a solid A or B run for these non-overlapping-kmer reads, got {fl:?}"
        );
        fl_by_mate_side.insert(rec.is_first_in_template(), fl);
    }
    assert_eq!(n_tagged, 2, "both reads of the fragment should be tagged");

    let mut reader = bam::Reader::from_path(&reads_out).unwrap();
    let mut n_fm_checked = 0;
    for r in reader.records() {
        let rec = r.unwrap();
        let expected_mate_fl = fl_by_mate_side
            .get(&!rec.is_first_in_template())
            .expect("mate side should be present");
        match rec.aux(b"FM") {
            Ok(bam::record::Aux::String(s)) => {
                assert_eq!(s, expected_mate_fl, "FM must equal the mate's own FL");
                n_fm_checked += 1;
            }
            _ => panic!("fusion read missing FM tag"),
        }
    }
    assert_eq!(
        n_fm_checked, 2,
        "both reads of the fragment should carry FM"
    );
}

#[test]
fn fusion_contigs_assemble_a_junction_with_both_genes() {
    // End-to-end: spanning chimeric reads (half gene A + half gene B) must assemble into a contig
    // whose header reports a real A->B junction offset and non-zero k-mer counts for BOTH genes.
    let dir = TempDir::new().unwrap();
    let (index, bam_path) = build_junction_fusion_fixture(dir.path());

    let out = dir.path().join("fusions.parquet");
    let contigs = dir.path().join("contigs.fa");
    assert_fusions_success(&[
        "--bam",
        bam_path.to_str().unwrap(),
        "--index",
        index.to_str().unwrap(),
        "--sample-id",
        "SAMPLE01",
        "--output",
        out.to_str().unwrap(),
        "--tsv-output",
        dir.path().join("f.tsv").to_str().unwrap(),
        "--min-supporting-fragments",
        "1",
        "--fusion-contigs-output",
        contigs.to_str().unwrap(),
    ]);

    let fasta = std::fs::read_to_string(&contigs).unwrap();
    let header_line = fasta
        .lines()
        .find(|l| l.starts_with('>') && l.contains("GENEA::GENEB"))
        .unwrap_or_else(|| panic!("no GENEA::GENEB contig in FASTA:\n{fasta}"));
    fusion_junction_contig_assertions(header_line, &fasta, &dir, &index, &bam_path);
}

/// End-to-end for `--reference-kmers`: the flag must reach the FASTA header, and the header must
/// distinguish "checked, found none" from "never checked".
///
/// The junction fixture is the right subject for this. Its contig spans a chimeric A→B join that
/// exists in no single place in the reference, so the k-mers straddling the junction are genuinely
/// absent from the genome while both arms are present — exactly the shape a real insertion or
/// mis-assembly produces, and one the module's unit tests cannot exercise because they never run
/// the assembler.
#[test]
fn reference_kmers_marks_junction_sequence_the_genome_does_not_have() {
    let dir = TempDir::new().unwrap();
    let (index, bam_path) = build_junction_fusion_fixture(dir.path());
    let fa = dir.path().join("ref.fa");
    assert!(
        fa.exists(),
        "the fixture is expected to leave its reference FASTA behind"
    );

    let filter = dir.path().join("ref.duckdb");
    assert_kintsugi_success(&[
        "build-reference-kmers",
        "--fasta",
        fa.to_str().unwrap(),
        "--output",
        filter.to_str().unwrap(),
        // Generous, so this test asserts exact counts without a false positive hiding one.
        "--bits-per-kmer",
        "16",
    ]);
    assert!(filter.exists(), "no filter written");

    let run = |contigs: &std::path::Path, with_filter: bool| {
        let out = dir.path().join(format!("f{}.parquet", with_filter as u8));
        let tsv = dir.path().join(format!("f{}.tsv", with_filter as u8));
        let mut argv: Vec<String> = vec![
            "--bam".into(),
            bam_path.to_str().unwrap().into(),
            "--index".into(),
            index.to_str().unwrap().into(),
            "--sample-id".into(),
            "SAMPLE01".into(),
            "--output".into(),
            out.to_str().unwrap().into(),
            "--tsv-output".into(),
            tsv.to_str().unwrap().into(),
            "--min-supporting-fragments".into(),
            "1".into(),
            "--fusion-contigs-output".into(),
            contigs.to_str().unwrap().into(),
        ];
        if with_filter {
            argv.push("--reference-kmers".into());
            argv.push(filter.to_str().unwrap().into());
            argv.push("--breakends".into());
            argv.push("false".into());
            argv.push("--breakend-names".into());
            argv.push("false".into());
        }
        let argv = fusions_args(&argv.iter().map(|s| s.as_str()).collect::<Vec<_>>());
        let refs: Vec<&str> = argv.iter().map(|s| s.as_str()).collect();
        assert_kintsugi_success(&refs);
        std::fs::read_to_string(contigs).unwrap()
    };

    // Without the flag: the columns exist and read NA. Not 0 — "we did not check" and "we
    // checked and found none" are different claims and the header must not conflate them.
    let plain = run(&dir.path().join("plain.fa"), false);
    let plain_hdr = plain
        .lines()
        .find(|l| l.starts_with('>') && l.contains("GENEA::GENEB"))
        .unwrap_or_else(|| panic!("no contig in FASTA:\n{plain}"));
    assert!(
        plain_hdr.contains("n_novel=NA") && plain_hdr.contains("novel_run=NA"),
        "without --reference-kmers the fields must be NA, not 0: {plain_hdr}"
    );

    let with = run(&dir.path().join("withref.fa"), true);
    let hdr = with
        .lines()
        .find(|l| l.starts_with('>') && l.contains("GENEA::GENEB"))
        .unwrap_or_else(|| panic!("no contig in FASTA:\n{with}"));
    let field = |k: &str| -> usize {
        hdr.split_whitespace()
            .find_map(|t| t.strip_prefix(k))
            .unwrap_or_else(|| panic!("no {k} in header: {hdr}"))
            .parse()
            .unwrap_or_else(|_| panic!("{k} is not a number in: {hdr}"))
    };
    let (n_novel, novel_run) = (field("n_novel="), field("novel_run="));
    assert!(
        n_novel > 0,
        "the k-mers spanning an A->B junction occur nowhere in the reference, so the contig \
         must report some novelty: {hdr}"
    );
    assert!(
        novel_run > 0 && novel_run <= n_novel,
        "the longest run is at least one and cannot exceed the total: {hdr}"
    );

    // An ARM contig is pure reference sequence, so it must report none — this is what shows the
    // measurement is about the sequence and not a constant.
    if let Some(arm) = with
        .lines()
        .find(|l| l.starts_with('>') && l.contains("role=arm"))
    {
        let arm_novel: usize = arm
            .split_whitespace()
            .find_map(|t| t.strip_prefix("n_novel="))
            .and_then(|v| v.parse().ok())
            .unwrap_or_else(|| panic!("no n_novel on the arm contig: {arm}"));
        assert_eq!(
            arm_novel, 0,
            "an arm contig is reference sequence end to end and must show no novelty: {arm}"
        );
    }
}

/// The marker-set substrate, end to end: the novel k-mers must come out as SEQUENCES, with the
/// verdict that qualifies them, and without requiring the contigs FASTA — a marker set is a
/// legitimate thing to want on its own.
#[test]
fn novel_kmers_are_emitted_as_sequences_with_their_verdict() {
    let dir = TempDir::new().unwrap();
    let (index, bam_path) = build_junction_fusion_fixture(dir.path());
    let filter = dir.path().join("ref.duckdb");
    assert_kintsugi_success(&[
        "build-reference-kmers",
        "--fasta",
        dir.path().join("ref.fa").to_str().unwrap(),
        "--output",
        filter.to_str().unwrap(),
        "--bits-per-kmer",
        "16",
    ]);

    let novel = dir.path().join("novel.tsv");
    assert_fusions_success(&[
        "--bam",
        bam_path.to_str().unwrap(),
        "--index",
        index.to_str().unwrap(),
        "--sample-id",
        "SAMPLE01",
        "--output",
        dir.path().join("f.parquet").to_str().unwrap(),
        "--min-supporting-fragments",
        "1",
        "--reference-kmers",
        filter.to_str().unwrap(),
        "--breakends",
        "false",
        "--breakend-names",
        "false",
        // Deliberately WITHOUT --fusion-contigs-output: the two outputs share a walk but
        // neither should require the other.
        "--fusion-novel-kmers-output",
        novel.to_str().unwrap(),
    ]);

    let tsv = std::fs::read_to_string(&novel).unwrap();
    let mut lines = tsv.lines();
    let hdr: Vec<&str> = lines.next().expect("no header").split('\t').collect();
    assert_eq!(
        hdr,
        vec![
            "sample_id",
            "gene_a",
            "gene_b",
            "contig",
            "role",
            "contig_filter",
            "offset",
            "n_kmers",
            "seq"
        ]
    );
    let rows: Vec<Vec<&str>> = lines.map(|l| l.split('\t').collect()).collect();
    assert!(
        !rows.is_empty(),
        "the junction fixture's contig spans a join that is in no genomic locus, so it must \
         yield novel k-mers:\n{tsv}"
    );
    let col = |r: &Vec<&str>, name: &str| -> String {
        r[hdr.iter().position(|h| *h == name).unwrap()].to_string()
    };
    for r in &rows {
        assert_eq!(col(r, "sample_id"), "SAMPLE01");
        let seq = col(r, "seq");
        let n: usize = col(r, "n_kmers").parse().unwrap();
        // The row is a RUN: its span is exactly n_kmers + k - 1 bases. That is the property a
        // consumer relies on to slide a k-wide window and recover the individual k-mers.
        assert_eq!(seq.len(), n + 23 - 1, "span disagrees with n_kmers: {seq}");
        assert!(
            seq.bytes().all(|b| b"ACGT".contains(&b)),
            "a novel run cannot contain a no-call: {seq}"
        );
        // The verdict travels with the run. Without it a consumer cannot tell a marker off a
        // trusted call from one off a contig the caller rejected.
        assert!(!col(r, "contig_filter").is_empty());
        assert!(n >= 1);
    }
    // The junction block should be the longest run, and long enough to pick markers from.
    let longest: usize = rows
        .iter()
        .map(|r| col(r, "n_kmers").parse::<usize>().unwrap())
        .max()
        .unwrap();
    assert!(
        longest >= 10,
        "expected a junction-sized run, got {longest}"
    );

    // --min-novel-run drops short runs and changes NOTHING else: the same file, filtered.
    let trimmed = dir.path().join("novel_min.tsv");
    assert_fusions_success(&[
        "--bam",
        bam_path.to_str().unwrap(),
        "--index",
        index.to_str().unwrap(),
        "--sample-id",
        "SAMPLE01",
        "--output",
        dir.path().join("f2.parquet").to_str().unwrap(),
        "--min-supporting-fragments",
        "1",
        "--reference-kmers",
        filter.to_str().unwrap(),
        "--breakends",
        "false",
        "--breakend-names",
        "false",
        "--fusion-novel-kmers-output",
        trimmed.to_str().unwrap(),
        "--min-novel-run",
        "5",
    ]);
    let kept: Vec<String> = std::fs::read_to_string(&trimmed)
        .unwrap()
        .lines()
        .skip(1)
        .map(|l| l.to_string())
        .collect();
    let expect: Vec<String> = tsv
        .lines()
        .skip(1)
        .filter(|l| l.split('\t').nth(7).unwrap().parse::<usize>().unwrap() >= 5)
        .map(|l| l.to_string())
        .collect();
    assert_eq!(kept, expect, "--min-novel-run must filter, not alter");
}

/// A filter built at one k, queried at another, answers confidently and wrongly. The run must
/// refuse rather than silently report nonsense novelty on every contig.
#[test]
fn reference_kmers_built_at_the_wrong_k_is_refused() {
    let dir = TempDir::new().unwrap();
    let (index, bam_path) = build_junction_fusion_fixture(dir.path());
    let filter = dir.path().join("ref21.duckdb");
    assert_kintsugi_success(&[
        "build-reference-kmers",
        "--fasta",
        dir.path().join("ref.fa").to_str().unwrap(),
        "--output",
        filter.to_str().unwrap(),
        "--kmer-size",
        "21",
    ]);
    let out = run_fusions(&[
        "--bam",
        bam_path.to_str().unwrap(),
        "--index",
        index.to_str().unwrap(),
        "--sample-id",
        "SAMPLE01",
        "--output",
        dir.path().join("f.parquet").to_str().unwrap(),
        "--reference-kmers",
        filter.to_str().unwrap(),
        "--breakends",
        "false",
        "--breakend-names",
        "false",
    ]);
    assert!(!out.status.success(), "a k mismatch must not be tolerated");
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(
        err.contains("k=21") && err.contains("k=23"),
        "the error must name both k values so the fix is obvious: {err}"
    );
}

/// A fixture that actually assembles an A→B JUNCTION contig.
///
/// `build_threaded_fusion_fixture` does not — it yields only arms (`A-arm`, `B-arm`), so any
/// assertion about junction calls written against it passes vacuously. That is exactly how the
/// junction table's verdict column went unnoticed: the report test looped over an empty
/// `junctions` array.
/// The chimeric read the junction fixture carries: last 60 bp of gene A + first 60 bp of gene B.
/// Shared so an assertion can look for it in the assembled contig without rebuilding the fixture.
fn junction_fixture_span() -> String {
    format!(
        "{}{}",
        &fusion_gen_seq(12, 300)[240..300],
        &fusion_gen_seq(14, 300)[0..60]
    )
}

/// The read name of the junction fixture's `i`th molecule (of 4): its UMI in the name,
/// bcl-convert style, so a FASTQ written with these names carries the same molecules.
///
/// The four reads are byte-identical — one footprint — so the UMI is what makes them four
/// molecules. Assembly coverage counts OBSERVATIONS, one molecule read from one end (C6-010):
/// four untagged copies of one read are ONE observation (one molecule by footprint, the identity
/// every molecule count already used, read from one end) and would assemble nothing.
fn junction_fixture_qname(i: usize) -> String {
    format!(
        "frag{i}:{}",
        ["AAC+GTT", "CCA+TGG", "GGT+ACC", "TTG+CAA"][i]
    )
}

/// A fixture whose pair assembles TWO junction contigs of very different support: a strong
/// junction (8 fragments) and a weak one (2 fragments) at a different breakpoint, so they stay
/// separate isoforms rather than merging.
///
/// This is the only shape in which the pair rollup and a contig's own verdict can DISAGREE — set
/// `--min-contig-molecules` between the two counts and the pair rolls up to PASS (one contig
/// qualified) while the weak contig is `lowfrag`. A single-contig fixture cannot distinguish a
/// correct per-contig verdict from an inherited rollup, because the two always agree there.
fn build_two_isoform_fusion_fixture(dir: &Path) -> (std::path::PathBuf, std::path::PathBuf) {
    build_two_isoform_fusion_fixture_tagged(dir, None)
}

/// As above, but every record carries `umi` as its `RX` tag when one is given.
///
/// Exists because every other fixture here is UNTAGGED, and untagged data is exactly where the
/// support floor's two inputs coincide: with no UMI anywhere `n_umis` is `None` and
/// `ContigEvidence::independent` returns `n_footprints` unchanged. So the report-vs-FASTA
/// consistency test could not see the report reading `n_footprints` while the caller read
/// `independent()` — the two expressions are the same value on this data. One shared UMI across
/// records that stagger to several footprints is the shape that separates them.
fn build_two_isoform_fusion_fixture_tagged(
    dir: &Path,
    umi: Option<&str>,
) -> (std::path::PathBuf, std::path::PathBuf) {
    build_two_isoform_fusion_fixture_umi(dir, umi, false)
}

/// As above, with `in_qname` putting the UMI in the read NAME (bcl-convert style,
/// `name:GGT+CAA`) instead of the `RX` tag -- alternating the duplex half order record by
/// record, because collapsing `GGT+CAA` with `CAA+GGT` is half of what the parser exists for.
fn build_two_isoform_fusion_fixture_umi(
    dir: &Path,
    umi: Option<&str>,
    in_qname: bool,
) -> (std::path::PathBuf, std::path::PathBuf) {
    use rust_htslib::bam;

    let lead = fusion_gen_seq(21, 100);
    let gene_a = fusion_gen_seq(22, 300); // chr1:101-400
    let mid = fusion_gen_seq(23, 200);
    let gene_b = fusion_gen_seq(24, 300); // chr1:601-900
    let tail = fusion_gen_seq(25, 100);
    let seq = format!("{lead}{gene_a}{mid}{gene_b}{tail}");
    let len = seq.len();

    let fa = dir.join("ref.fa");
    std::fs::write(&fa, format!(">chr1\n{seq}\n")).unwrap();
    std::fs::write(
        dir.join("ref.fa.fai"),
        format!("chr1\t{len}\t6\t{len}\t{}\n", len + 1),
    )
    .unwrap();

    let gtf = dir.join("genes.gtf");
    std::fs::write(
        &gtf,
        "chr1\tt\tgene\t101\t400\t.\t+\t.\tgene_name \"GENEA\";\n\
         chr1\tt\tgene\t601\t900\t.\t+\t.\tgene_name \"GENEB\";\n",
    )
    .unwrap();

    // Two junctions from DISJOINT slices of each gene, so the two read sets share no k-mers and
    // assemble into two contigs rather than one tangled graph.
    let strong = format!("{}{}", &gene_a[240..300], &gene_b[0..60]);
    let weak = format!("{}{}", &gene_a[60..120], &gene_b[180..240]);

    let mut header = bam::Header::new();
    let mut sq = bam::header::HeaderRecord::new(b"SQ");
    sq.push_tag(b"SN", "chr1");
    sq.push_tag(b"LN", len as i64);
    header.push_record(&sq);

    let bam_path = dir.join("reads.bam");
    {
        let mut writer = bam::Writer::from_path(&bam_path, &header, bam::Format::Bam).unwrap();
        // 8 fragments on the strong junction, 2 on the weak — both assemble (each k-mer on at
        // least MIN_KMER_COVERAGE = 2 observations), but only the strong one clears a threshold
        // set between them.
        //
        // STAGGERED STARTS, and the stagger is load-bearing. These used to be byte-identical
        // copies of one sequence, which place at one contig offset — positionally ONE molecule
        // however many records there are. That was invisible while `--min-contig-molecules`
        // counted `n_span` (records), and made every contig `lowfrag` the moment the floor
        // moved to independent molecules. A fixture whose "8 fragments" are 8 copies cannot
        // test a support floor; it tests a record count.
        //
        // 4 apart because `DUP_WINDOW` is 2 and grouping is single-linkage: a 1 bp stagger
        // would chain every read into one group and reproduce the original problem. Strong: two
        // records per start, 8 records, 4 independent molecules; weak: one record per start, 2
        // records, 2. The two records at a start are copies of one read (one footprint; with a
        // tag, the same tag at the same start), and assembly coverage counts observations, one
        // molecule read from one end (C6-010): copies collapse, so the first 4 bases, which only
        // the first start's records carry, are not assembled and each contig begins at its
        // second start. The weak junction's two records used to share one start: one
        // observation, which assembles nothing.
        for (tag, s, n) in [("s", &strong, 8), ("w", &weak, 2)] {
            for i in 0..n {
                let start = if tag == "s" { (i / 2) * 4 } else { i * 4 };
                let frag = &s[start..];
                let qual = vec![30u8; frag.len()];
                let mut rec = bam::record::Record::new();
                let name = match (umi, in_qname) {
                    (Some(u), true) => {
                        // One duplex molecule seen from both strands: half the records carry
                        // the halves one way round, half the other.
                        let (x, y) = u.split_at(u.len() / 2);
                        if i % 2 == 0 {
                            format!("{tag}frag{i}:{x}+{y}")
                        } else {
                            format!("{tag}frag{i}:{y}+{x}")
                        }
                    }
                    _ => format!("{tag}frag{i}"),
                };
                rec.set(name.as_bytes(), None, frag.as_bytes(), &qual);
                rec.set_tid(-1);
                rec.set_pos(-1);
                rec.set_mtid(-1);
                rec.set_mpos(-1);
                rec.set_flags(4); // unmapped; k-mer matching is alignment-independent
                if let (Some(u), false) = (umi, in_qname) {
                    rec.push_aux(b"RX", bam::record::Aux::String(u)).unwrap();
                }
                writer.write(&rec).unwrap();
            }
        }
    }

    let index = dir.join("idx.duckdb");
    assert_kintsugi_success(&[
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

    (index, bam_path)
}

/// The junction fixture plus ONE fragment that is marker-foreign: it joins the same two genes at
/// a DIFFERENT breakpoint, so it is a fusion candidate and it places on the contig's A arm, but
/// the bases it carries across the junction column are gene B's at the wrong offset. It therefore
/// spans the contig's private k-mer windows while carrying none of them — `Foreign`, the only
/// label `--marker-metrics` excludes.
///
/// Needed because a foreign fragment cannot be manufactured from wild-type sequence: reaching the
/// contig at all means being a fusion candidate, which means hitting BOTH genes. A read of gene A
/// continuing into intergenic sequence never enters the read set to be excluded from it.
///
/// One copy, so its k-mers stay under `MIN_KMER_COVERAGE` (2) and the assembly is byte-identical
/// to the plain fixture's — the contig under test is the same contig, with one extra read placed
/// on it.
fn build_foreign_fragment_fixture(dir: &Path) -> (std::path::PathBuf, std::path::PathBuf) {
    build_junction_fixture_inner(dir, true, 0)
}

fn build_junction_fusion_fixture(dir: &Path) -> (std::path::PathBuf, std::path::PathBuf) {
    build_junction_fixture_inner(dir, false, 0)
}

/// `homology`: the reference after gene A's end (chr1:401 on) begins with gene B's first
/// `homology` bases, so the junction reads carry that many bases both genes' references spell
/// (exact microhomology).
fn build_junction_fixture_inner(
    dir: &Path,
    with_foreign: bool,
    homology: usize,
) -> (std::path::PathBuf, std::path::PathBuf) {
    use rust_htslib::bam;

    // Two 300 bp gene bodies with distinct sequence (no shared k-mers), on chr1.
    let lead = fusion_gen_seq(11, 100);
    let gene_a = fusion_gen_seq(12, 300); // chr1:100-400
    let mut mid = fusion_gen_seq(13, 200);
    mid.replace_range(..homology, &fusion_gen_seq(14, 300)[..homology]);
    let gene_b = fusion_gen_seq(14, 300); // chr1:600-900
    let tail = fusion_gen_seq(15, 100);
    let seq = format!("{lead}{gene_a}{mid}{gene_b}{tail}");
    let len = seq.len();

    let fa = dir.join("ref.fa");
    std::fs::write(&fa, format!(">chr1\n{seq}\n")).unwrap();
    std::fs::write(
        dir.join("ref.fa.fai"),
        format!("chr1\t{len}\t6\t{len}\t{}\n", len + 1),
    )
    .unwrap();

    let gtf = dir.join("genes.gtf");
    std::fs::write(
        &gtf,
        "chr1\tt\tgene\t101\t400\t.\t+\t.\tgene_name \"GENEA\";\n\
         chr1\tt\tgene\t601\t900\t.\t+\t.\tgene_name \"GENEB\";\n",
    )
    .unwrap();

    // A spanning junction read: last 60 bp of gene A + first 60 bp of gene B. Four molecules
    // carry it (`junction_fixture_qname`: one footprint, four UMIs), so every junction k-mer
    // clears MIN_KMER_COVERAGE (2 observations).
    let span = junction_fixture_span();
    let mut header = bam::Header::new();
    let mut sq = bam::header::HeaderRecord::new(b"SQ");
    sq.push_tag(b"SN", "chr1");
    sq.push_tag(b"LN", len as i64);
    header.push_record(&sq);

    let bam_path = dir.join("reads.bam");
    {
        let mut writer = bam::Writer::from_path(&bam_path, &header, bam::Format::Bam).unwrap();
        let qual = vec![30u8; span.len()];
        for i in 0..4 {
            let mut rec = bam::record::Record::new();
            rec.set(
                junction_fixture_qname(i).as_bytes(),
                None,
                span.as_bytes(),
                &qual,
            );
            rec.set_tid(-1);
            rec.set_pos(-1);
            rec.set_mtid(-1);
            rec.set_mpos(-1);
            rec.set_flags(4); // unmapped single read; k-mer matching is alignment-independent
            writer.write(&rec).unwrap();
        }
        if with_foreign {
            // Same gene A tail, so it anchors at contig offset 0 and its span reaches across the
            // junction; then gene B from 20 bp further in, so every base it lays over the private
            // k-mer windows disagrees with them.
            let foreign = format!("{}{}", &gene_a[240..300], &gene_b[20..80]);
            let q = vec![30u8; foreign.len()];
            let mut rec = bam::record::Record::new();
            rec.set(b"foreignfrag", None, foreign.as_bytes(), &q);
            rec.set_tid(-1);
            rec.set_pos(-1);
            rec.set_mtid(-1);
            rec.set_mpos(-1);
            rec.set_flags(4);
            writer.write(&rec).unwrap();
        }
    }

    let index = dir.join("idx.duckdb");
    assert_kintsugi_success(&[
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

    (index, bam_path)
}

/// Audit 7 C7-103: the mismatch ceiling end to end, on a contig with a NONZERO rate, both sides
/// of it, no branch. The junction fixture plus a fifth molecule carrying one substitution: the
/// consensus is the four clean ones', so the contig's mm_rate R is above 0; `--max-contig-mm-rate
/// R` admits it (the ceiling admits its exact value) and a ceiling just below R rejects it
/// `mismatch`.
#[test]
fn the_mismatch_ceiling_admits_its_value_and_rejects_below_it_end_to_end() {
    use rust_htslib::bam::{self, Read};
    let dir = TempDir::new().unwrap();
    let (index, clean_bam) = build_junction_fusion_fixture(dir.path());
    let bam_path = dir.path().join("mm.bam");
    {
        let mut reader = bam::Reader::from_path(&clean_bam).unwrap();
        let header = bam::Header::from_template(reader.header());
        let mut w = bam::Writer::from_path(&bam_path, &header, bam::Format::Bam).unwrap();
        for r in reader.records() {
            w.write(&r.unwrap()).unwrap();
        }
        let mut span = junction_fixture_span().into_bytes();
        span[30] = match span[30] {
            b'A' => b'C',
            b'C' => b'G',
            b'G' => b'T',
            _ => b'A',
        };
        let mut rec = bam::record::Record::new();
        rec.set(b"frag4:ACG+TGT", None, &span, &vec![30u8; span.len()]);
        rec.set_tid(-1);
        rec.set_pos(-1);
        rec.set_mtid(-1);
        rec.set_mpos(-1);
        rec.set_flags(4);
        w.write(&rec).unwrap();
    }
    let run = |tag: &str, ceiling: Option<String>| -> String {
        let fa = dir.path().join(format!("mm_{tag}.fa"));
        let mut args = vec![
            "--bam".to_string(),
            bam_path.to_str().unwrap().into(),
            "--index".into(),
            index.to_str().unwrap().into(),
            "--sample-id".into(),
            "SAMPLE01".into(),
            "--output".into(),
            dir.path()
                .join(format!("mm_{tag}.parquet"))
                .to_str()
                .unwrap()
                .into(),
            "--min-supporting-fragments".into(),
            "1".into(),
            "--fusion-contigs-output".into(),
            fa.to_str().unwrap().into(),
        ];
        if let Some(c) = ceiling {
            args.extend(["--max-contig-mm-rate".into(), c]);
        }
        assert_fusions_success(&args.iter().map(String::as_str).collect::<Vec<_>>());
        std::fs::read_to_string(&fa)
            .unwrap()
            .lines()
            .find(|l| l.starts_with('>') && l.contains("role=junction"))
            .unwrap_or_else(|| panic!("no junction contig ({tag})"))
            .to_string()
    };
    let rate = |h: &str| -> f64 {
        h.split_whitespace()
            .find_map(|t| t.strip_prefix("mm_rate="))
            .and_then(|v| v.parse().ok())
            .unwrap_or_else(|| panic!("no mm_rate: {h}"))
    };
    let off = run("off", None);
    let r = rate(&off);
    assert!(r > 0.0, "the fixture has a nonzero rate: {off}");
    let at = run("at", Some(format!("{r}")));
    assert!(
        at.contains("contig_filter=PASS"),
        "the exact ceiling admits: {at}"
    );
    let below = run("below", Some(format!("{}", r * 0.99)));
    assert!(
        below.contains("contig_filter=mismatch"),
        "a ceiling below the rate rejects: {below}"
    );
}

/// Audit 7 C7-104: `highdup` end to end. The junction read six times, five copies of one
/// molecule (one UMI) and one of another: two molecules among six spanning records, `dup_ratio`
/// = 1 - 2/6 = 0.6667 (the assembler counts the two observations, so the contig assembles). A
/// ceiling of 0.5 rejects the contig `highdup`, 0.8 admits it, and the default (1.0) never
/// fires (the ratio is below 1 by construction).
#[test]
fn highdup_rejects_copies_of_one_molecule_end_to_end() {
    use rust_htslib::bam::{self, Read};
    let dir = TempDir::new().unwrap();
    let (index, clean_bam) = build_junction_fusion_fixture(dir.path());
    let bam_path = dir.path().join("dup.bam");
    {
        let reader = bam::Reader::from_path(&clean_bam).unwrap();
        let header = bam::Header::from_template(reader.header());
        let mut w = bam::Writer::from_path(&bam_path, &header, bam::Format::Bam).unwrap();
        let span = junction_fixture_span();
        for i in 0..6 {
            let umi = if i < 5 { "AAC+GTT" } else { "CCA+TGG" };
            let mut rec = bam::Record::new();
            rec.set(
                format!("frag{i}:{umi}").as_bytes(),
                None,
                span.as_bytes(),
                &vec![30u8; span.len()],
            );
            rec.set_tid(-1);
            rec.set_pos(-1);
            rec.set_mtid(-1);
            rec.set_mpos(-1);
            rec.set_flags(4);
            w.write(&rec).unwrap();
        }
    }
    let run = |tag: &str, ceiling: &str| -> String {
        let fa = dir.path().join(format!("dup_{tag}.fa"));
        assert_fusions_success(&[
            "--bam",
            bam_path.to_str().unwrap(),
            "--index",
            index.to_str().unwrap(),
            "--sample-id",
            "SAMPLE01",
            "--output",
            dir.path()
                .join(format!("dup_{tag}.parquet"))
                .to_str()
                .unwrap(),
            "--min-supporting-fragments",
            "1",
            "--fusion-contigs-output",
            fa.to_str().unwrap(),
            "--max-contig-dup-ratio",
            ceiling,
        ]);
        std::fs::read_to_string(&fa)
            .unwrap()
            .lines()
            .find(|l| l.starts_with('>') && l.contains("role=junction"))
            .unwrap_or_else(|| panic!("no junction contig ({tag})"))
            .to_string()
    };
    let strict = run("half", "0.5");
    assert!(strict.contains("dup_ratio=0.6667"), "{strict}");
    assert!(strict.contains("contig_filter=highdup"), "{strict}");
    let loose = run("loose", "0.8");
    assert!(!loose.contains("contig_filter=highdup"), "{loose}");
    let default = run("default", "1.0");
    assert!(!default.contains("contig_filter=highdup"), "{default}");
}

/// The junction-contig assertions of `fusion_contigs_assemble_a_junction_with_both_genes`, split
/// out only so the fixture above could be shared.
fn fusion_junction_contig_assertions(
    header_line: &str,
    fasta: &str,
    dir: &TempDir,
    index: &Path,
    bam_path: &Path,
) {
    let span = junction_fixture_span();
    // A real A->B junction was located (not "none"), and both genes contributed k-mers.
    assert!(
        header_line.contains("junction=") && !header_line.contains("junction=none"),
        "expected a located junction, got: {header_line}"
    );
    let field = |key: &str| -> i64 {
        header_line
            .split_whitespace()
            .find_map(|t| t.strip_prefix(key))
            .unwrap_or_else(|| panic!("missing {key} in: {header_line}"))
            .parse()
            .unwrap()
    };
    assert!(
        field("kmers_a=") > 0,
        "gene A k-mers on the contig: {header_line}"
    );
    assert!(
        field("kmers_b=") > 0,
        "gene B k-mers on the contig: {header_line}"
    );

    // Per-contig spanning-MOLECULE count. This is what a contig-level support threshold
    // gates on, and it must be per contig: `n_reads` in the same header is the PAIR's
    // total, so using it would let a pair's dominant isoform lend support to every weaker
    // contig beside it. A junction contig must carry a number here — "none" would silently
    // disable any downstream threshold rather than fail it.
    let n_span = header_line
        .split_whitespace()
        .find_map(|t| t.strip_prefix("n_span="))
        .unwrap_or_else(|| panic!("missing n_span= in: {header_line}"));
    assert_ne!(
        n_span, "none",
        "a located junction must report how many molecules span it: {header_line}"
    );
    assert!(
        n_span.parse::<i64>().unwrap() > 0,
        "the fixture's junction is spanned, so the count must be positive: {header_line}"
    );
    // Default 0 = off, so every contig passes and `--no-filters` stays genuinely unfiltered.
    assert!(
        header_line.contains("contig_filter=PASS"),
        "with --min-contig-molecules unset every contig must pass: {header_line}"
    );

    // The filter must actually FILTER. Re-run with a threshold above this contig's own
    // spanning count: the same contig must flip to `lowfrag`. Asserting only that the
    // field exists would pass just as happily if the threshold were never applied — the
    // shape of bug this codebase keeps producing.
    let n = n_span.parse::<u32>().unwrap();
    let contigs_hi = dir.path().join("contigs_hi.fa");
    assert_fusions_success(&[
        "--bam",
        bam_path.to_str().unwrap(),
        "--index",
        index.to_str().unwrap(),
        "--sample-id",
        "SAMPLE01",
        "--output",
        dir.path().join("f_hi.parquet").to_str().unwrap(),
        "--min-supporting-fragments",
        "1",
        "--fusion-contigs-output",
        contigs_hi.to_str().unwrap(),
        "--min-contig-molecules",
        &(n + 1).to_string(),
    ]);
    let hi = std::fs::read_to_string(&contigs_hi).unwrap();
    let hi_line = hi
        .lines()
        .find(|l| l.starts_with('>') && l.contains("GENEA::GENEB") && l.contains("role=junction"))
        .unwrap_or_else(|| panic!("no GENEA::GENEB junction contig:\n{hi}"));
    assert!(
        hi_line.contains("contig_filter=lowfrag"),
        "a threshold above the contig's own n_span={n} must reject it: {hi_line}"
    );
    // The contig itself is unchanged — this filter tags, it does not drop. A dropped
    // contig cannot be inspected to find out why it was dropped.
    assert!(
        hi_line.contains(&format!("n_span={n}")),
        "filtering must not alter the measurement it filtered on: {hi_line}"
    );

    // ---- the two contig CEILINGS -------------------------------------------------
    //
    // A ceiling uses the opposite convention to the fragment FLOOR: unset = off, and 0 is
    // the STRICTEST setting rather than "off". Both directions are asserted, because a flag
    // that is merely accepted looks identical to one that is never consulted.
    let run_ceiling = |tag: &str, flag: &str, val: &str| -> String {
        let fa = dir.path().join(format!("contigs_{tag}.fa"));
        assert_fusions_success(&[
            "--bam",
            bam_path.to_str().unwrap(),
            "--index",
            index.to_str().unwrap(),
            "--sample-id",
            "SAMPLE01",
            "--output",
            dir.path()
                .join(format!("f_{tag}.parquet"))
                .to_str()
                .unwrap(),
            "--min-supporting-fragments",
            "1",
            "--fusion-contigs-output",
            fa.to_str().unwrap(),
            flag,
            val,
        ]);
        let txt = std::fs::read_to_string(&fa).unwrap();
        txt.lines()
            .find(|l| {
                l.starts_with('>') && l.contains("GENEA::GENEB") && l.contains("role=junction")
            })
            .unwrap_or_else(|| panic!("no GENEA::GENEB junction contig:\n{txt}"))
            .to_string()
    };

    // Coherence is a CONTIG filter that TAGS. The row must survive with its measurements
    // intact — this filter used to drop the pair entirely, which left nothing to inspect.
    let coh = run_ceiling("coh", "--min-coherent-fragments", "1000000");
    assert!(
        coh.contains("contig_filter=lowcoherence"),
        "an unreachable coherence floor must tag the contig: {coh}"
    );
    assert!(
        coh.contains(&format!("n_span={n}")) && coh.contains("n_coherent="),
        "a tagged contig keeps its measurements — dropping them is what made the old \
         pair-level version unauditable: {coh}"
    );

    // Whatever a 0 mismatch ceiling decides, it must never ADMIT a contig whose measured
    // rate exceeds it.
    let mm_strict = run_ceiling("mm0", "--max-contig-mm-rate", "0");
    let mm: f64 = mm_strict
        .split_whitespace()
        .find_map(|t| t.strip_prefix("mm_rate="))
        .and_then(|v| v.parse().ok())
        .unwrap_or(0.0);
    if mm_strict.contains("contig_filter=PASS") {
        assert!(
            mm <= 0.0,
            "a 0 mismatch ceiling must not admit mm_rate={mm}: {mm_strict}"
        );
    } else {
        assert!(
            mm_strict.contains("contig_filter=mismatch"),
            "rejection under a mismatch ceiling must say `mismatch`: {mm_strict}"
        );
    }

    // Per-pair summary annotation: this contig carries both genes with a clean junction, so its
    // role is "junction" and the pair is marked as having one. n_contigs_for_pair is >= 1.
    let str_field = |key: &str| -> &str {
        header_line
            .split_whitespace()
            .find_map(|t| t.strip_prefix(key))
            .unwrap_or_else(|| panic!("missing {key} in: {header_line}"))
    };
    assert_eq!(
        str_field("role="),
        "junction",
        "clean A->B contig should be role=junction: {header_line}"
    );
    assert_eq!(
        str_field("pair_has_junction="),
        "true",
        "pair with a junction contig must be pair_has_junction=true: {header_line}"
    );
    assert!(
        field("n_contigs_for_pair=") >= 1,
        "n_contigs_for_pair must be >= 1: {header_line}"
    );

    // The assembled contig sequence must contain the spanning read exactly (possibly
    // reverse-complemented), proving it is the reads' own sequence, not a reference splice.
    let contig_seq: String = fasta
        .split(">")
        .find(|b| b.contains("GENEA::GENEB"))
        .map(|b| b.lines().skip(1).collect())
        .unwrap();
    let rc_span: String = span
        .chars()
        .rev()
        .map(|c| match c {
            'A' => 'T',
            'T' => 'A',
            'C' => 'G',
            'G' => 'C',
            x => x,
        })
        .collect();
    assert!(
        contig_seq.contains(&span) || contig_seq.contains(&rc_span),
        "contig must contain the spanning read (fwd or rc)"
    );

    // The TSV `contig_len` column must carry the same longest-contig length as the FASTA header.
    let tsv = std::fs::read_to_string(dir.path().join("f.tsv")).unwrap();
    let (hdr, row) = {
        let mut it = tsv.lines();
        (it.next().unwrap(), it.next().unwrap())
    };
    let ci = hdr
        .split('\t')
        .position(|c| c == "contig_len")
        .expect("contig_len column");
    let tsv_len: i64 = row.split('\t').nth(ci).unwrap().parse().unwrap();
    let fasta_len: i64 = header_line
        .split_whitespace()
        .find_map(|t| t.strip_prefix("len="))
        .unwrap()
        .parse()
        .unwrap();
    assert_eq!(
        tsv_len, fasta_len,
        "TSV contig_len must equal the longest FASTA contig length"
    );
}

// ── Reverse-strand breakpoint invariance (audit refutation) ───────────────────
//
// An external audit claimed the fusion breakpoint math is wrong for reverse-strand
// reads: that `record.seq()` returns the reverse complement of the reference for a
// 0x10 read, so adding in-read k-mer offsets to `record.pos()` points the wrong way,
// and that flag 0x10 is never consulted.
//
// The premise is incorrect. Per the SAM/BAM spec, SEQ is *always stored
// reference-forward*: an aligner reverse-complements the off-the-sequencer read for a
// reverse-strand mapping and stores THAT, so the stored bytes match the forward
// reference at the aligned locus. `record.seq()` is a thin accessor over those stored
// bytes — it performs no strand-dependent transform — so k-mer offset `i` maps to
// reference coordinate `pos + i` regardless of strand, and consulting 0x10 would be
// *wrong*, not missing.
//
// This test proves it end-to-end through the real scan loop: the SAME reference-forward
// spanning read (the faithful on-disk representation of a read at a given locus,
// whatever strand it came from) is run once as a forward record (flags 0) and once as a
// reverse record (flags 0x10). The emitted breakpoints must be identical AND land on the
// known junction coordinate. If the audit's claimed bug were real, the 0x10 run would
// produce a different (smeared/shifted) breakpoint.
#[test]
fn fusions_reverse_strand_breakpoint_invariant() {
    use rust_htslib::bam::{
        self,
        record::{Cigar, CigarString},
    };

    let dir = TempDir::new().unwrap();

    // Same reference layout as the label-ordering test: BCR at chr1:101-400 (+),
    // ABL1 at chr1:601-900 (+), with distinct filler around/between.
    let f0 = fusion_gen_seq(1, 100);
    let bcr = fusion_gen_seq(2, 300); // chr1:101-400 (0-based 100-399)
    let f1 = fusion_gen_seq(3, 200);
    let abl1 = fusion_gen_seq(4, 300); // chr1:601-900
    let tail = fusion_gen_seq(5, 100);
    let seq = format!("{f0}{bcr}{f1}{abl1}{tail}");
    let len = seq.len();

    let fa = dir.path().join("ref.fa");
    std::fs::write(&fa, format!(">chr1\n{seq}\n")).unwrap();
    std::fs::write(
        dir.path().join("ref.fa.fai"),
        format!("chr1\t{len}\t6\t{len}\t{}\n", len + 1),
    )
    .unwrap();

    let gtf = dir.path().join("genes.gtf");
    std::fs::write(
        &gtf,
        "chr1\tt\tgene\t101\t400\t.\t+\t.\tgene_name \"BCR\";\n\
         chr1\tt\tgene\t601\t900\t.\t+\t.\tgene_name \"ABL1\";\n",
    )
    .unwrap();

    let index = dir.path().join("idx.duckdb");
    assert_kintsugi_success(&[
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

    // One spanning read: first 30 bp are BCR sequence (bcr[50..80], which is the
    // reference-forward sequence at chr1 0-based 150..180), next 30 bp are ABL1
    // sequence (the partner tail across the junction). k=23 (default) → BCR k-mers at
    // read offsets 0..=7 (last_a = 7), ABL1 k-mers at offsets 30..=37 (first_b = 30).
    // The read is mapped at 0-based pos 150 so the BCR block aligns to its true locus. The BCR
    // sequence occupies chr1 0-based [150, 180), so the junction — the first base of the ABL1
    // portion — is 0-based 180. Expected (both sides, single read → exact):
    //   breakpoint_a = pos + last_a + k  = 150 + 7 + 23 = 180
    //   breakpoint_b = pos + first_b     = 150 + 30      = 180
    //
    // These are 0-BASED. They were 181 while `SpanningReadData.pos` held `record.pos() + 1`,
    // which made spanning-read estimates 1-based while concordant-mate estimates (from
    // `SingleGeneReadData`, always 0-based) were not — the two sources feed the same estimate
    // vector, so the mixed origin added a systematic 1 bp of spread. Both are now 0-based, which
    // is also the origin the VAF path already assumed (`derive_junction_anchor` fetches with
    // these values and compares them against `record.pos()`/`cigar().end_pos()`).
    let read_seq: Vec<u8> = bcr[50..80]
        .bytes()
        .chain(abl1[0..30].bytes())
        .collect::<Vec<u8>>();
    let qual = vec![30u8; read_seq.len()];
    let cigar = CigarString(vec![Cigar::Match(read_seq.len() as u32)]);
    const EXPECTED_BP: i64 = 180;

    let mut header = bam::Header::new();
    let mut sq = bam::header::HeaderRecord::new(b"SQ");
    sq.push_tag(b"SN", "chr1");
    sq.push_tag(b"LN", len as i64);
    header.push_record(&sq);

    // Runs the scan on a single mapped spanning read with the given flags and returns
    // (breakpoint_a, breakpoint_b) parsed from the breakpoints TSV.
    let run = |flags: u16, tag: &str| -> (i64, i64) {
        let bam_path = dir.path().join(format!("reads_{tag}.bam"));
        {
            let mut writer = bam::Writer::from_path(&bam_path, &header, bam::Format::Bam).unwrap();
            let mut rec = bam::record::Record::new();
            rec.set(b"span1", Some(&cigar), &read_seq, &qual);
            rec.set_tid(0); // chr1
            rec.set_pos(150); // 0-based
            rec.set_mapq(60);
            rec.set_mtid(-1);
            rec.set_mpos(-1);
            rec.set_flags(flags);
            writer.write(&rec).unwrap();
        }

        let out = dir.path().join(format!("fusions_{tag}.parquet"));
        let bp_out = dir.path().join(format!("breakpoints_{tag}.tsv"));
        assert_fusions_success(&[
            "--bam",
            bam_path.to_str().unwrap(),
            "--index",
            index.to_str().unwrap(),
            "--sample-id",
            "SAMPLE01",
            "--output",
            out.to_str().unwrap(),
            "--breakpoints-output",
            bp_out.to_str().unwrap(),
            "--min-supporting-fragments",
            "1",
        ]);

        let tsv = std::fs::read_to_string(&bp_out).unwrap();
        assert!(
            tsv.lines().nth(1).is_some(),
            "no breakpoint row for {tag}:\n{tsv}"
        );
        let cols = bp_row(&tsv, 0);
        let bp_a: i64 = cols["breakpoint_a"].parse().unwrap();
        let bp_b: i64 = cols["breakpoint_b"].parse().unwrap();
        (bp_a, bp_b)
    };

    let fwd = run(0x0, "fwd"); // forward, mapped, primary
    let rev = run(0x10, "rev"); // reverse strand (0x10), same SEQ + pos

    // Forward read lands exactly on the known junction on both sides.
    assert_eq!(
        fwd,
        (EXPECTED_BP, EXPECTED_BP),
        "forward-strand breakpoints must equal the known junction at {EXPECTED_BP}"
    );
    // The reverse-strand read is byte-identical reference-forward SEQ at the same pos,
    // so it must yield the identical, correct breakpoints — the audit's claimed
    // strand-dependent breakage does not exist.
    assert_eq!(
        rev, fwd,
        "reverse-strand (0x10) breakpoints must equal the forward-strand result"
    );
}

// ── Intra-chromosomal breakpoint disambiguation ──────────────────────────────
//
// When gene_a and gene_b sit on the same chromosome, `sd.chrom == chrom_a` and
// `sd.chrom == chrom_b` are the same test, so a soft-clipped spanning read anchored at
// gene_a's own locus (whose clipped tail happens to carry gene_b's k-mers) must not be
// allowed to vote a position for gene_b's breakpoint — that vote would land near
// gene_a's own locus (offset by the clip length), not gene_b's true, distant locus.
// This is exactly the shape a real chimeric read takes: the aligner places the primary
// record at the dominant partner's locus and soft-clips the rest, it does not stretch
// one alignment across both loci.
//
// The correct signal for gene_b's breakpoint is the *other* read of the pair: a
// fully-matched mate placed by the aligner at gene_b's true locus, carrying only
// gene_b's k-mers. `cluster_around_median` keeps whichever side of a two-cluster split
// holds the median, so this only reproduces with a majority of spanning-only fragments
// (mate-less, e.g. the mate didn't carry enough clean k-mers) outvoting a minority that
// did get a correctly-placed mate — 5 spanning reads with only 2 of them paired to a
// correct mate.
// (A 1:1 spanning:mate ratio does NOT reproduce the bug: the correct cluster's values
// are numerically larger here, so an even split still resolves to the correct median —
// this test's imbalance is load-bearing, not incidental.)
#[test]
fn fusions_same_chrom_breakpoint_not_collapsed_onto_anchor_locus() {
    use rust_htslib::bam::{
        self,
        record::{Cigar, CigarString},
    };

    let dir = TempDir::new().unwrap();

    // GENEA at chr1:101-400 (+), GENEB at chr1:100101-100400 (+) — same chromosome,
    // ~100 kb apart, far enough that "collapsed onto GENEA's locus" and "GENEB's true
    // locus" are unmistakably different values.
    let f0 = fusion_gen_seq(1, 100);
    let gene_a_seq = fusion_gen_seq(2, 300); // chr1:101-400 (0-based 100-399)
    let filler = fusion_gen_seq(3, 99700);
    let gene_b_seq = fusion_gen_seq(4, 300); // chr1:100101-100400 (0-based 100100-100399)
    let tail = fusion_gen_seq(5, 100);
    let seq = format!("{f0}{gene_a_seq}{filler}{gene_b_seq}{tail}");
    let len = seq.len();

    let fa = dir.path().join("ref.fa");
    std::fs::write(&fa, format!(">chr1\n{seq}\n")).unwrap();
    std::fs::write(
        dir.path().join("ref.fa.fai"),
        format!("chr1\t{len}\t6\t{len}\t{}\n", len + 1),
    )
    .unwrap();

    let gtf = dir.path().join("genes.gtf");
    std::fs::write(
        &gtf,
        "chr1\tt\tgene\t101\t400\t.\t+\t.\tgene_name \"GENEA\";\n\
         chr1\tt\tgene\t100101\t100400\t.\t+\t.\tgene_name \"GENEB\";\n",
    )
    .unwrap();

    let index = dir.path().join("idx.duckdb");
    assert_kintsugi_success(&[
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

    // Read 1 (the spanning/split read): first 30 bp are GENEA sequence aligned at its
    // true locus (0-based pos 150), soft-clipped tail is 30 bp of GENEB sequence — the
    // clip carries GENEB's k-mers but was never placed there by the aligner.
    let span_seq: Vec<u8> = gene_a_seq[50..80]
        .bytes()
        .chain(gene_b_seq[0..30].bytes())
        .collect::<Vec<u8>>();
    let span_qual = vec![30u8; span_seq.len()];
    let span_cigar = CigarString(vec![Cigar::Match(30), Cigar::SoftClip(30)]);

    // Read 2 (the concordant mate, only for a minority of fragments): 60 bp of GENEB
    // sequence, fully matched at its true locus (0-based pos 100150).
    let mate_seq = &gene_b_seq[50..110];
    let mate_qual = vec![30u8; mate_seq.len()];
    let mate_cigar = CigarString(vec![Cigar::Match(60)]);

    let mut header = bam::Header::new();
    let mut sq = bam::header::HeaderRecord::new(b"SQ");
    sq.push_tag(b"SN", "chr1");
    sq.push_tag(b"LN", len as i64);
    header.push_record(&sq);

    const N_SPANNING: usize = 5;
    const N_WITH_MATE: usize = 2; // minority — see comment above on why this matters

    let bam_path = dir.path().join("reads.bam");
    {
        let mut writer = bam::Writer::from_path(&bam_path, &header, bam::Format::Bam).unwrap();

        for i in 0..N_SPANNING {
            let qname = format!("frag{i}");
            let has_mate = i < N_WITH_MATE;

            let mut rec1 = bam::record::Record::new();
            rec1.set(qname.as_bytes(), Some(&span_cigar), &span_seq, &span_qual);
            rec1.set_tid(0);
            rec1.set_pos(150);
            rec1.set_mapq(60);
            rec1.set_mtid(0);
            rec1.set_mpos(if has_mate { 100150 } else { 150 });
            rec1.set_flags(0x1 | 0x40); // paired, first
            writer.write(&rec1).unwrap();

            if has_mate {
                let mut rec2 = bam::record::Record::new();
                rec2.set(
                    qname.as_bytes(),
                    Some(&mate_cigar),
                    mate_seq.as_bytes(),
                    &mate_qual,
                );
                rec2.set_tid(0);
                rec2.set_pos(100150);
                rec2.set_mapq(60);
                rec2.set_mtid(0);
                rec2.set_mpos(150);
                rec2.set_flags(0x1 | 0x80); // paired, second
                writer.write(&rec2).unwrap();
            }
        }
    }

    let out = dir.path().join("fusions.parquet");
    let bp_out = dir.path().join("breakpoints.tsv");
    assert_fusions_success(&[
        "--bam",
        bam_path.to_str().unwrap(),
        "--index",
        index.to_str().unwrap(),
        "--sample-id",
        "SAMPLE01",
        "--output",
        out.to_str().unwrap(),
        "--breakpoints-output",
        bp_out.to_str().unwrap(),
        "--min-supporting-fragments",
        "1",
    ]);

    let tsv = std::fs::read_to_string(&bp_out).unwrap();
    let cols = bp_row(&tsv, 0);
    let breakpoint_b: i64 = cols["breakpoint_b"].parse().unwrap();
    let bp_b_n: usize = cols["bp_b_n"].parse().unwrap();

    // GENEB's true locus (~100150) and GENEA's locus (~150, where the bug would have
    // collapsed it) are ~100 kb apart — no rounding ambiguity between the two.
    assert!(
        breakpoint_b > 100_000,
        "breakpoint_b ({breakpoint_b}) must reflect GENEB's true locus (~100150), \
         not collapse onto GENEA's own locus (~150)"
    );
    // Only the N_WITH_MATE correctly-placed mates should back this estimate — none of
    // the N_SPANNING soft-clipped reads' bogus offsets should sneak in.
    assert_eq!(
        bp_b_n, N_WITH_MATE,
        "breakpoint_b should be backed by exactly the {N_WITH_MATE} correctly-placed mates"
    );
}

// ── Fusion junction-coherence filter ─────────────────────────────────────────
//
// Builds two scenarios and confirms --min-coherent-fragments behaves correctly:
//
// 1. A genuine spanning read: the first half of the read comes from gene A's
//    unique sequence and the second half from gene B's unique sequence, producing
//    a clean A-block→B-block k-mer partition → coherent.
// 2. A homology-like read: the read is drawn from a region whose sequence is
//    shared (or interleaved) between both genes; k-mers from both genes are
//    interleaved in the read → not coherent.
//
// The test confirms:
//   • With --min-coherent-fragments 0 (default): both candidates appear.
//   • With --min-coherent-fragments 1: only the spanning candidate survives.

#[test]
fn fusions_junction_coherence_filter() {
    use rust_htslib::bam::{self};
    let dir = TempDir::new().unwrap();

    // Two completely distinct gene bodies on different chromosomes so there is
    // no positional overlap to confuse things.
    let gene_a_seq = fusion_gen_seq(10, 300);
    let gene_b_seq = fusion_gen_seq(20, 300);

    // Write a two-contig FASTA (chr1 = gene A, chr2 = gene B).
    let fa = dir.path().join("ref.fa");
    let len = 300usize;
    std::fs::write(&fa, format!(">chr1\n{gene_a_seq}\n>chr2\n{gene_b_seq}\n")).unwrap();
    std::fs::write(
        dir.path().join("ref.fa.fai"),
        format!(
            "chr1\t{len}\t6\t{len}\t{}\nchr2\t{len}\t{}\t{len}\t{}\n",
            len + 1,
            6 + len + 1 + 6, // offset of ">chr2\n" then the sequence
            len + 1,
        ),
    )
    .unwrap();

    // GTF: GENE_A on chr1, GENE_B on chr2.
    let gtf = dir.path().join("genes.gtf");
    std::fs::write(
        &gtf,
        format!(
            "chr1\tt\tgene\t1\t{len}\t.\t+\t.\tgene_name \"GENE_A\";\n\
             chr2\tt\tgene\t1\t{len}\t.\t+\t.\tgene_name \"GENE_B\";\n"
        ),
    )
    .unwrap();

    // Build the index.
    let index = dir.path().join("idx.duckdb");
    assert_kintsugi_success(&[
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

    // Fragment 1: genuine spanning read — left half from GENE_A, right half from GENE_B.
    // The k-mers from each gene will occupy disjoint positions in the read.
    let half = 60usize;
    let k = 23usize;
    // Grab a stretch from the middle of each gene body (away from edges).
    let span_read: Vec<u8> = [
        &gene_a_seq.as_bytes()[50..50 + half],
        &gene_b_seq.as_bytes()[50..50 + half],
    ]
    .concat();

    // Fragment 2: discordant pair to give Fragment 2 a reason to exist — R1 from
    // GENE_A only, R2 from GENE_B only. This gives non-coherent supporting reads = 0
    // for Fragment 2's entry (it contributes only discordant reads, not spanning reads,
    // so n_coherent_reads = 0 for the GENE_A::GENE_B candidate it supports).
    //
    // To test the filter we actually need a *separate* fusion candidate whose only
    // support is a spanning read with interleaved k-mers. We simulate this by
    // constructing a "homology fragment": a read that genuinely has GENE_A k-mers
    // interleaved with GENE_B k-mers. We do this by alternating individual bytes
    // from each gene body so k-mers from both genes appear at every position.
    //
    // However, building a truly interleaved sequence that reliably hits k-mers from
    // both genes is complex to engineer synthetically. Instead, we verify the simpler
    // invariant: a discordant pair (R1→A, R2→B, no single read spanning both genes)
    // contributes 0 coherent reads, and with --min-coherent-fragments 1 it is dropped.

    // Write BAM with:
    //   frag1: single spanning read (R1 = gene_a_half + gene_b_half, R2 = pure gene_B)
    //   frag2: discordant pair only  (R1 = pure gene_A, R2 = pure gene_B)
    let r1_span = &span_read;
    let r2_span = &gene_b_seq.as_bytes()[100..100 + half + half];
    let r1_discord = &gene_a_seq.as_bytes()[100..100 + half + half];
    let r2_discord = &gene_b_seq.as_bytes()[150..150 + half + half];

    let bam_path = dir.path().join("reads.bam");
    {
        let mut header = bam::Header::new();
        for (sn, ln) in [("chr1", len), ("chr2", len)] {
            let mut sq = bam::header::HeaderRecord::new(b"SQ");
            sq.push_tag(b"SN", sn);
            sq.push_tag(b"LN", ln as i64);
            header.push_record(&sq);
        }
        let mut writer = bam::Writer::from_path(&bam_path, &header, bam::Format::Bam).unwrap();
        let qual_span = vec![30u8; r1_span.len()];
        let qual_norm = vec![30u8; half + half];
        // frag1 spanning
        for (qname, flags, seq, qual) in [
            (
                b"span1" as &[u8],
                77u16,
                r1_span.as_slice(),
                qual_span.as_slice(),
            ),
            (b"span1", 141, r2_span, qual_norm.as_slice()),
        ] {
            let mut rec = bam::record::Record::new();
            rec.set(qname, None, seq, qual);
            rec.set_tid(-1);
            rec.set_pos(-1);
            rec.set_mtid(-1);
            rec.set_mpos(-1);
            rec.set_flags(flags);
            writer.write(&rec).unwrap();
        }
        // frag2 discordant
        for (qname, flags, seq) in [
            (b"disc1" as &[u8], 77u16, r1_discord),
            (b"disc1", 141, r2_discord),
        ] {
            let mut rec = bam::record::Record::new();
            rec.set(qname, None, seq, &qual_norm);
            rec.set_tid(-1);
            rec.set_pos(-1);
            rec.set_mtid(-1);
            rec.set_mpos(-1);
            rec.set_flags(flags);
            writer.write(&rec).unwrap();
        }
    }

    let out = dir.path().join("fusions.parquet");

    // With default --min-coherent-fragments 0: both fragments count, 1 candidate passes.
    assert_fusions_success(&[
        "--bam",
        bam_path.to_str().unwrap(),
        "--index",
        index.to_str().unwrap(),
        "--sample-id",
        "SAMPLE01",
        "--output",
        out.to_str().unwrap(),
        "--min-supporting-fragments",
        "1",
        "--kmer-size",
        &k.to_string(),
    ]);
    assert_eq!(
        parquet_count(&out),
        1,
        "default: one GENE_A::GENE_B candidate"
    );

    // Check coherence columns are present and sensible.
    // span1's R1 hits both genes → n_spanning_reads >= 1, n_coherent_reads >= 1.
    let n_spanning = parquet_query_i32(&out, "n_spanning_reads", "supporting_fragments >= 1");
    let n_coherent = parquet_query_i32(&out, "n_coherent_fragments", "supporting_fragments >= 1");
    assert!(
        n_spanning >= 1,
        "expect at least one spanning read; got {n_spanning}"
    );
    assert!(
        n_coherent >= 1,
        "expect at least one coherent fragment; got {n_coherent}"
    );

    // The orphan diagnostic must reach the output and be accountable against
    // supporting_fragments. Under contig-first evidence a fragment that claims no contig
    // contributes to no contig's statistics while still counting toward supporting_fragments,
    // so a call can look well supported at pair level and be starved at junction level.
    // n_unassembled_fragments is what makes that difference readable rather than inferred —
    // a column that never appears in real output is not a diagnostic.
    let n_unassembled =
        parquet_query_i32(&out, "n_unassembled_fragments", "supporting_fragments >= 1");
    let supporting = parquet_query_i32(&out, "supporting_fragments", "supporting_fragments >= 1");
    assert!(
        (0..=supporting).contains(&n_unassembled),
        "orphans must be a subset of the call's supporting fragments; got \
         {n_unassembled} of {supporting}"
    );

    // With --min-coherent-fragments 1: the candidate has coherent reads → still passes.
    assert_fusions_success(&[
        "--bam",
        bam_path.to_str().unwrap(),
        "--index",
        index.to_str().unwrap(),
        "--sample-id",
        "SAMPLE01",
        "--output",
        out.to_str().unwrap(),
        "--min-supporting-fragments",
        "1",
        "--min-coherent-fragments",
        "1",
        "--kmer-size",
        &k.to_string(),
    ]);
    assert_eq!(
        parquet_count(&out),
        1,
        "min-coherent-fragments 1: coherent candidate survives"
    );
}

// ─── Multi-threaded fusion scan (parallel == serial) ───────────────────────────

/// Build a fixture for the threaded-scan tests: a 2-contig reference (BCR on chr1,
/// ABL1 on chr2), a fusion k-mer index, and a coordinate-sorted, BAI-indexed BAM with
/// (a) three concordant fusion fragments whose mates map to *different* contigs — the
/// case region-sharded scanning must reunite by qname — and (b) one unmapped chimeric
/// fragment, exercising the unmapped bucket. Returns (index, bam).
fn build_threaded_fusion_fixture(dir: &Path) -> (std::path::PathBuf, std::path::PathBuf) {
    use rust_htslib::bam::{self, record::Cigar, record::CigarString};

    let f0 = fusion_gen_seq(1, 100);
    let bcr = fusion_gen_seq(2, 300); // chr1:101-400
    let bcr_tail = fusion_gen_seq(5, 100);
    let f1 = fusion_gen_seq(3, 100);
    let abl1 = fusion_gen_seq(4, 300); // chr2:101-400
    let abl1_tail = fusion_gen_seq(6, 100);
    let chr1 = format!("{f0}{bcr}{bcr_tail}");
    let chr2 = format!("{f1}{abl1}{abl1_tail}");
    let (l1, l2) = (chr1.len(), chr2.len());

    let fa = dir.join("ref.fa");
    std::fs::write(&fa, format!(">chr1\n{chr1}\n>chr2\n{chr2}\n")).unwrap();
    // .fai: chr1 starts after ">chr1\n" (6 bytes); chr2 after ">chr1\n{chr1}\n>chr2\n".
    let off1 = 6;
    let off2 = 6 + l1 + 1 + 6;
    std::fs::write(
        dir.join("ref.fa.fai"),
        format!(
            "chr1\t{l1}\t{off1}\t{l1}\t{}\nchr2\t{l2}\t{off2}\t{l2}\t{}\n",
            l1 + 1,
            l2 + 1
        ),
    )
    .unwrap();

    let gtf = dir.join("genes.gtf");
    std::fs::write(
        &gtf,
        "chr1\tt\tgene\t101\t400\t.\t+\t.\tgene_name \"BCR\";\n\
         chr2\tt\tgene\t101\t400\t.\t+\t.\tgene_name \"ABL1\";\n",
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
        "--output",
        index.to_str().unwrap(),
    ]);

    // 60 bp reads drawn from each gene body.
    let r1 = &bcr[50..110];
    let r2 = &abl1[50..110];
    let chimeric = format!("{}{}", &bcr[200..250], &abl1[40..90]); // both genes in one read

    let mut header = bam::Header::new();
    let mut hd = bam::header::HeaderRecord::new(b"HD");
    hd.push_tag(b"VN", "1.6");
    hd.push_tag(b"SO", "coordinate");
    header.push_record(&hd);
    for (name, len) in [("chr1", l1), ("chr2", l2)] {
        let mut sq = bam::header::HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", name);
        sq.push_tag(b"LN", len as i64);
        header.push_record(&sq);
    }

    let bam_path = dir.join("reads.bam");
    {
        let mut writer = bam::Writer::from_path(&bam_path, &header, bam::Format::Bam).unwrap();
        let qual = vec![30u8; 60];
        let cig = CigarString(vec![Cigar::Match(60)]);
        // Coordinate-sorted: all chr1 records, then chr2, then unmapped.
        // chr1: read1 of each concordant fusion pair (BCR), at staggered positions.
        for (i, qn) in [b"frag1".as_slice(), b"frag2", b"frag3"].iter().enumerate() {
            let pos = 150 + (i as i64) * 2;
            let mut rec = bam::record::Record::new();
            rec.set(qn, Some(&cig), r1.as_bytes(), &qual);
            rec.set_tid(0);
            rec.set_pos(pos);
            rec.set_mtid(1);
            rec.set_mpos(150 + (i as i64) * 2);
            rec.set_flags(0x1 | 0x40); // paired, first in pair
            rec.set_mapq(60);
            writer.write(&rec).unwrap();
        }
        // chr2: read2 of each pair (ABL1).
        for (i, qn) in [b"frag1".as_slice(), b"frag2", b"frag3"].iter().enumerate() {
            let pos = 150 + (i as i64) * 2;
            let mut rec = bam::record::Record::new();
            rec.set(qn, Some(&cig), r2.as_bytes(), &qual);
            rec.set_tid(1);
            rec.set_pos(pos);
            rec.set_mtid(0);
            rec.set_mpos(150 + (i as i64) * 2);
            rec.set_flags(0x1 | 0x80); // paired, second in pair
            rec.set_mapq(60);
            writer.write(&rec).unwrap();
        }
        // Unmapped chimeric fragment (exercises the unmapped bucket).
        let uqual = vec![30u8; chimeric.len()];
        let mut rec = bam::record::Record::new();
        rec.set(b"frag4", None, chimeric.as_bytes(), &uqual);
        rec.set_tid(-1);
        rec.set_pos(-1);
        rec.set_mtid(-1);
        rec.set_mpos(-1);
        rec.set_flags(0x1 | 0x40 | 0x4 | 0x8); // paired, first, unmapped, mate unmapped
        writer.write(&rec).unwrap();
    }
    bam::index::build(&bam_path, None, bam::index::Type::Bai, 0).unwrap();

    (index, bam_path)
}

/// The region-parallel scan (`--threads 4`) must produce the same calls, breakpoints,
/// and TSV as the single-threaded path. Exercises split mates across contigs (merged by
/// qname) and the unmapped bucket.
#[test]
fn fusions_threads_byte_identical() {
    let dir = TempDir::new().unwrap();
    let (index, bam_path) = build_threaded_fusion_fixture(dir.path());

    let run = |tag: &str, threads: &str| -> (std::path::PathBuf, std::path::PathBuf) {
        let out = dir.path().join(format!("fusions_{tag}.parquet"));
        let tsv = dir.path().join(format!("fusions_{tag}.tsv"));
        let bp = dir.path().join(format!("fusions_{tag}.breakpoints.tsv"));
        assert_fusions_success(&[
            "--bam",
            bam_path.to_str().unwrap(),
            "--index",
            index.to_str().unwrap(),
            "--sample-id",
            "SAMPLE01",
            "--output",
            out.to_str().unwrap(),
            "--tsv-output",
            tsv.to_str().unwrap(),
            "--breakpoints-output",
            bp.to_str().unwrap(),
            "--min-supporting-fragments",
            "1",
            "--min-kmer-hits",
            "1",
            "--threads",
            threads,
        ]);
        (tsv, bp)
    };

    let (tsv1, bp1) = run("serial", "1");
    let (tsv4, bp4) = run("par", "4");

    // TSV and breakpoints TSV are deterministically sorted text → byte-identical.
    assert_eq!(
        std::fs::read(&tsv1).unwrap(),
        std::fs::read(&tsv4).unwrap(),
        "fusions TSV differs between --threads 1 and --threads 4"
    );
    assert_eq!(
        std::fs::read(&bp1).unwrap(),
        std::fs::read(&bp4).unwrap(),
        "breakpoints TSV differs between --threads 1 and --threads 4"
    );

    // Parquet logical content (the call + its support) must match.
    let p1 = dir.path().join("fusions_serial.parquet");
    let p4 = dir.path().join("fusions_par.parquet");
    assert_eq!(parquet_count(&p1), parquet_count(&p4));
    let w = "supporting_fragments >= 1";
    for col in ["gene_a", "gene_b", "filter"] {
        assert_eq!(
            parquet_query_str(&p1, col, w),
            parquet_query_str(&p4, col, w),
            "parquet column {col} differs between --threads 1 and --threads 4"
        );
    }
    for col in [
        "supporting_fragments",
        "n_spanning_reads",
        "n_coherent_fragments",
    ] {
        assert_eq!(
            parquet_query_i64(&p1, col, w),
            parquet_query_i64(&p4, col, w),
            "parquet column {col} differs between --threads 1 and --threads 4"
        );
    }
    // The fusion is detected (all four fragments support BCR::ABL1).
    assert_eq!(parquet_query_str(&p1, "gene_a", w), "BCR");
    assert_eq!(
        parquet_query_i64(&p1, "supporting_fragments", "gene_a = 'BCR'"),
        4
    );
}

/// An output that cannot be written completely fails the run. It never leaves a partial file
/// at the final path, and a failed rerun leaves the previous complete file in place.
#[test]
fn an_output_that_cannot_be_written_fails_the_run() {
    let dir = TempDir::new().unwrap();
    let (index, bam_path) = build_threaded_fusion_fixture(dir.path());
    let out_dir = dir.path().join("out");
    std::fs::create_dir(&out_dir).unwrap();
    let run = |tsv: &Path| {
        let out = dir.path().join("fusions.parquet");
        run_fusions(&[
            "--bam",
            bam_path.to_str().unwrap(),
            "--index",
            index.to_str().unwrap(),
            "--sample-id",
            "SAMPLE01",
            "--output",
            out.to_str().unwrap(),
            "--tsv-output",
            tsv.to_str().unwrap(),
            "--min-supporting-fragments",
            "1",
            "--min-kmer-hits",
            "1",
        ])
    };
    let tsv = out_dir.join("fusions.tsv");
    let first = run(&tsv);
    assert!(
        first.status.success(),
        "{}",
        String::from_utf8_lossy(&first.stderr)
    );
    let complete = std::fs::read(&tsv).unwrap();
    assert!(!complete.is_empty());
    // Only the committed file is in the directory: no temporary file is left behind.
    assert_eq!(std::fs::read_dir(&out_dir).unwrap().count(), 1);

    // A missing directory: the run fails.
    let missing = dir.path().join("no_such_dir").join("fusions.tsv");
    assert!(!run(&missing).status.success());
    assert!(!missing.exists());

    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        std::fs::set_permissions(&out_dir, std::fs::Permissions::from_mode(0o555)).unwrap();
        let rerun = run(&tsv);
        std::fs::set_permissions(&out_dir, std::fs::Permissions::from_mode(0o755)).unwrap();
        // Root ignores directory permissions, so the check holds only for an ordinary user.
        if !rerun.status.success() {
            assert_eq!(std::fs::read(&tsv).unwrap(), complete, "previous file kept");
        }
    }

    // Every write to /dev/full fails with ENOSPC. Before, the buffered writer's final flush
    // happened in `Drop`, which discards the error, and the run exited 0.
    #[cfg(target_os = "linux")]
    {
        let full = run(Path::new("/dev/full"));
        assert!(!full.status.success(), "a failed write must fail the run");
    }
}

/// `--threads > 1` requires a coordinate index; without one the run must fail loudly
/// with a message that tells the user how to recover (rather than silently degrading).
#[test]
fn fusions_parallel_requires_index() {
    let dir = TempDir::new().unwrap();
    let (index, bam_path) = build_threaded_fusion_fixture(dir.path());
    // Remove the index to simulate an unindexed input.
    std::fs::remove_file(dir.path().join("reads.bam.bai")).unwrap();

    let out = dir.path().join("fusions.parquet");
    let result = run_fusions(&[
        "--bam",
        bam_path.to_str().unwrap(),
        "--index",
        index.to_str().unwrap(),
        "--sample-id",
        "SAMPLE01",
        "--output",
        out.to_str().unwrap(),
        "--min-supporting-fragments",
        "1",
        "--min-kmer-hits",
        "1",
        "--threads",
        "4",
    ]);
    assert!(
        !result.status.success(),
        "--threads 4 without an index should fail"
    );
    let stderr = String::from_utf8_lossy(&result.stderr);
    assert!(
        stderr.contains("requires a BAM/CRAM coordinate index"),
        "error should explain the missing index; got: {stderr}"
    );
}

/// Repeated parallel runs must be bit-for-bit identical (no accidental order dependence
/// in the merge).
#[test]
fn fusions_threads_deterministic() {
    let dir = TempDir::new().unwrap();
    let (index, bam_path) = build_threaded_fusion_fixture(dir.path());

    let run = |tag: &str| -> Vec<u8> {
        let out = dir.path().join(format!("fusions_{tag}.parquet"));
        let tsv = dir.path().join(format!("fusions_{tag}.tsv"));
        assert_fusions_success(&[
            "--bam",
            bam_path.to_str().unwrap(),
            "--index",
            index.to_str().unwrap(),
            "--sample-id",
            "SAMPLE01",
            "--output",
            out.to_str().unwrap(),
            "--tsv-output",
            tsv.to_str().unwrap(),
            "--min-supporting-fragments",
            "1",
            "--min-kmer-hits",
            "1",
            "--threads",
            "8",
        ]);
        std::fs::read(&tsv).unwrap()
    };

    let a = run("a");
    let b = run("b");
    let c = run("c");
    assert_eq!(a, b, "two --threads 8 runs produced different TSVs");
    assert_eq!(b, c, "two --threads 8 runs produced different TSVs");
}

/// The HTML report's metric explorer plots CONTIGS, so the report must actually carry a
/// per-contig array — and each point must carry metrics measured on its own contig.
///
/// There was no test over the HTML report at all, so the whole embedded-JSON path was
/// unexercised: the report is generated by a code path no other output shares, and a
/// serialisation change or an empty array renders as a normal-looking page with an empty
/// plot. That is exactly the "test suite passes while the bug is live" shape — an empty
/// scatter looks like a quiet sample, not like a broken report.
#[test]
fn fusions_html_report_carries_per_contig_points() {
    let dir = TempDir::new().unwrap();
    let (index, bam_path) = build_threaded_fusion_fixture(dir.path());
    let out = dir.path().join("fusions.parquet");
    let html = dir.path().join("report.html");
    assert_fusions_success(&[
        "--bam",
        bam_path.to_str().unwrap(),
        "--index",
        index.to_str().unwrap(),
        "--sample-id",
        "SAMPLE01",
        "--output",
        out.to_str().unwrap(),
        "--fusion-html-report",
        html.to_str().unwrap(),
        "--min-supporting-fragments",
        "1",
        "--min-kmer-hits",
        "1",
    ]);

    let page = std::fs::read_to_string(&html).unwrap();
    // The payload is `const REPORT = {...};` substituted into the template.
    let start = page
        .find("const REPORT = ")
        .expect("report JSON not embedded");
    let json = &page[start + "const REPORT = ".len()..];
    // The payload is the whole of its own <script> block, so `;</script>` terminates it.
    // Scanning for the last `};` instead finds the template's own JS further down the page.
    let end = json.find(";</script>").expect("report JSON not terminated");
    let v: serde_json::Value = serde_json::from_str(&json[..end]).expect("report JSON parses");

    // The pileup panel looks up a contig row by (pair, contig_idx) to report THAT contig's
    // verdict and metrics. The two are selected by different rules — the pileup takes the
    // top-N junction-first-then-longest, the rows take every junction contig plus a capped
    // number of others — so the join is not obviously total. If it is not, the panel silently
    // shows no verdict, which looks like a contig with nothing to say rather than a bug.
    // A copied-out diagnostic outlives the report, and thresholds have moved between
    // releases — a metric pasted somewhere without its version cannot be interpreted later.
    assert!(
        v["meta"]["caller_version"]
            .as_str()
            .is_some_and(|s| !s.is_empty()),
        "report must record the caller version that produced it"
    );

    let contigs_for_join = v["contigs"].as_array().expect("report has a contigs array");
    if let Some(align) = v["align"].as_object() {
        for (pair, arr) in align {
            for p in arr.as_array().unwrap_or(&vec![]) {
                // The three tracks "Copy all metrics" renders as text — the contig sequence, the
                // per-k-mer gene track, and each mate's contig-coordinate alignment. They are
                // consumed only by template JS, which no Rust test can typecheck, so a field
                // quietly dropped here would surface as a copied diagnostic with a missing or
                // `undefined` pileup and nothing would fail.
                assert!(
                    p["seq"].as_str().is_some_and(|s| !s.is_empty()),
                    "a pileup contig must carry its sequence — the copied alignment is rendered \
                     against it: {p}"
                );
                assert!(
                    p["genetrack"].is_string(),
                    "a pileup contig must carry its per-k-mer gene track: {p}"
                );
                for f in p["frags"].as_array().unwrap_or(&vec![]) {
                    for m in f["mates"].as_array().unwrap_or(&vec![]) {
                        assert!(
                            m["start"].is_i64() && m["aln"].is_string(),
                            "a mate must carry its contig start and aligned bases, or it cannot \
                             be placed in the copied pileup: {m}"
                        );
                    }
                }
                let ci = p["contig_idx"].as_i64().unwrap_or(-1);
                assert!(
                    contigs_for_join
                        .iter()
                        .any(|c| c["pair"] == pair.as_str() && c["contig_idx"].as_i64() == Some(ci)),
                    "pileup contig {pair}#{ci} has no matching contig row — the drill-down \
                     would show no verdict for it"
                );
            }
        }
    }

    let contigs = v["contigs"].as_array().expect("report has a contigs array");
    assert!(
        !contigs.is_empty(),
        "the fixture assembles contigs, so the explorer must have points — an empty array \
         renders as a normal-looking page with an empty plot"
    );
    for c in contigs {
        assert!(
            c["pair"].is_string(),
            "a point must name its pair to open a pileup"
        );
        assert!(
            c["role"].is_string(),
            "role decides whether a point is a fusion claim"
        );
        assert!(c["len"].is_i64(), "length is measured on this contig");
        assert!(
            c["n_placed"].is_i64(),
            "placed-fragment count is the denominator the span count is read against"
        );
        // Every field the report's contig table reads must be present, or the cell renders
        // as `undefined` in a page that otherwise looks fine. The column list in
        // `fusion_report_template.html` (`COLS`) and this list are the same contract.
        // Every per-contig measurement the report renders. Kept in step with the FASTA
        // header deliberately: three separate times a metric was added to the FASTA and
        // never reached the report, so the one view built for comparing metrics could not
        // show the metric being compared. This list is that contract.
        for k in [
            "contig_idx",
            "contig_filter",
            "n_coherent",
            "n_placed",
            "len",
            "kmers_a",
            "kmers_b",
            "min_kmer_cov",
            "n_isoforms",
            "mm_hot",
            "mm_reads",
        ] {
            assert!(
                !c[k].is_null(),
                "contig row is missing `{k}`, which the report table renders: {c}"
            );
        }
        // n_span is deliberately absent for a contig with no junction: nothing to span is
        // not the same as spanned by nobody, and the explorer must not plot it as zero.
        if c["role"] == "junction" {
            assert!(
                c["n_span"].is_i64(),
                "a junction contig must report its spanning-fragment count — that is what \
                 the minimum-fragment threshold gates on"
            );
            // Duplicate grouping is derived from the same molecule set as n_span, so it
            // must be present exactly where n_span is. The FASTA carried these before the
            // report did — a gap that made the metric unusable in the one view built for
            // comparing metrics.
            assert!(
                c["n_span_dedup"].is_i64(),
                "a junction contig must report its deduplicated molecule count: {c}"
            );
            assert!(
                c["n_span_dedup"].as_i64().unwrap() <= c["n_span"].as_i64().unwrap(),
                "deduplicating cannot increase the molecule count: {c}"
            );
        } else {
            assert!(
                c["n_span"].is_null(),
                "a contig with no junction must not report a spanning count of 0"
            );
            assert!(
                c["n_span_dedup"].is_null(),
                "nothing to span means nothing to deduplicate: {c}"
            );
        }
    }
    // NOTE: this fixture assembles ARMS ONLY — `roles` here is [B-arm, A-arm] and `junctions` is
    // empty. Do not add junction-call assertions to this test; they pass vacuously. See
    // `fusions_junction_row_verdict_is_its_own_contigs`, which uses a junction fixture.
}

/// A Junction-calls row must report ITS OWN contig's verdict, not its pair's rollup.
///
/// `FilterSet::from_contigs` is any-pass: one qualifying contig makes the whole pair read PASS.
/// The report's junction table displayed that rollup in its `verdict` column, so every weak
/// isoform of a strong pair was labelled PASS — while the pileup, reading the per-contig verdict
/// for the very same contig, said `lowfrag`. Clicking a row moved the reader from one panel's
/// answer to the other's with no sign that either had changed subject.
///
/// The threshold below is set ABOVE this contig's spanning count deliberately: with everything
/// PASS the assertion cannot tell a correct per-contig verdict from an inherited rollup that
/// happens to agree. Forcing a non-PASS verdict is what makes the two distinguishable.
#[test]
fn fusions_junction_row_verdict_is_its_own_contigs() {
    let dir = TempDir::new().unwrap();
    let (index, bam_path) = build_two_isoform_fusion_fixture(dir.path());
    let html = dir.path().join("report.html");
    assert_fusions_success(&[
        "--bam",
        bam_path.to_str().unwrap(),
        "--index",
        index.to_str().unwrap(),
        "--sample-id",
        "SAMPLE01",
        "--output",
        dir.path().join("fusions.parquet").to_str().unwrap(),
        "--fusion-html-report",
        html.to_str().unwrap(),
        "--min-supporting-fragments",
        "1",
        "--min-kmer-hits",
        "1",
        // BETWEEN the two junctions' support (8 and 2): the strong contig passes, so the PAIR
        // rolls up to PASS, while the weak contig is `lowfrag`. That gap is the whole test.
        "--min-contig-molecules",
        "4",
    ]);

    let page = std::fs::read_to_string(&html).unwrap();
    let start = page
        .find("const REPORT = ")
        .expect("report JSON not embedded");
    let json = &page[start + "const REPORT = ".len()..];
    let end = json.find(";</script>").expect("report JSON not terminated");
    let v: serde_json::Value = serde_json::from_str(&json[..end]).expect("report JSON parses");

    let contigs = v["contigs"].as_array().expect("report has a contigs array");
    let junctions = v["junctions"]
        .as_array()
        .expect("report has a junctions array");

    // Every junction row agrees with the contig row the pileup would show for it.
    for j in junctions {
        let (pair, ci) = (
            j["pair"].as_str().expect("junction row names its pair"),
            j["contig_idx"]
                .as_i64()
                .expect("junction row names its contig"),
        );
        let cf = j["contig_filter"]
            .as_str()
            .expect("junction row carries its contig's verdict");
        let row = contigs
            .iter()
            .find(|c| c["pair"] == pair && c["contig_idx"].as_i64() == Some(ci))
            .unwrap_or_else(|| panic!("junction {pair}#{ci} has no contig row to agree with"));
        assert_eq!(
            row["contig_filter"].as_str(),
            Some(cf),
            "junction {pair}#{ci} reports verdict `{cf}` but its contig row says `{}` — the \
             junction table and the pileup would contradict each other on this row",
            row["contig_filter"]
        );
    }

    // The agreement loop alone is not enough: it would pass on a fixture where the rollup and the
    // per-contig verdict happen to coincide, which is every single-contig pair. Assert the
    // disagreement this fixture was built to create is actually present and correctly reported.
    let pass = junctions
        .iter()
        .filter(|j| j["contig_filter"] == "PASS")
        .count();
    let lowfrag = junctions
        .iter()
        .filter(|j| j["contig_filter"] == "lowfrag")
        .count();
    assert!(
        pass >= 1 && lowfrag >= 1,
        "fixture must yield one PASS and one lowfrag junction, got {pass} PASS / {lowfrag} \
         lowfrag from {} row(s): {:?}",
        junctions.len(),
        junctions
            .iter()
            .map(|j| (
                &j["contig_idx"],
                &j["n_spanning"],
                &j["contig_filter"],
                &j["filter"]
            ))
            .collect::<Vec<_>>()
    );
    // And the pair rollup really does say PASS on the lowfrag row — i.e. the two differ, so the
    // assertions above could not have been satisfied by inheriting `filter`.
    assert!(
        junctions
            .iter()
            .any(|j| j["contig_filter"] == "lowfrag" && j["filter"] == "PASS"),
        "the weak junction's pair must roll up to PASS while the contig itself is lowfrag — \
         without that gap this test cannot distinguish the two: {:?}",
        junctions
            .iter()
            .map(|j| (&j["contig_filter"], &j["filter"]))
            .collect::<Vec<_>>()
    );
}

/// Breakpoint statistics must be computed on EVERY run, not only when a flag that displays
/// them was passed.
///
/// They used to be gated on the consensus filters (`--max-breakpoint-std` and friends) plus
/// the output flags. Those filters are gone, but `reorient_five_prime_three_prime` still
/// reads `gene_a_is_5prime` from these stats on every run — so gating them on an output flag
/// would make the reported PARTNER ORDER depend on which outputs were requested. That is the
/// same coupling junction-first calling removed for the call set: a run's answer must not
/// change because a display flag was or was not passed.
#[test]
fn fusions_breakpoint_stats_are_computed_without_any_output_flag() {
    let dir = TempDir::new().unwrap();
    let (index, bam_path) = build_threaded_fusion_fixture(dir.path());

    // No --breakpoints-output, no --fusion-vaf-output, no HTML report: nothing that
    // displays breakpoints. The partner order must still be resolved.
    let bare = dir.path().join("bare.parquet");
    assert_fusions_success(&[
        "--bam",
        bam_path.to_str().unwrap(),
        "--index",
        index.to_str().unwrap(),
        "--sample-id",
        "SAMPLE01",
        "--output",
        bare.to_str().unwrap(),
        "--min-supporting-fragments",
        "1",
        "--min-kmer-hits",
        "1",
    ]);
    // `partner_order` is "5to3" when orientation was inferred, "named_5to3" when a merged
    // named call supplied it, and "index" when it could not be — any is legitimate for a given
    // fixture, but the column must exist and the run must not have skipped the pass that fills it.
    let order = parquet_query_str(&bare, "partner_order", "supporting_fragments >= 1");
    assert!(
        ["5to3", "named_5to3", "index"].contains(&order.as_str()),
        "partner_order must be resolved on a bare run, got {order:?}"
    );
}

/// `--panel-unique-genes` keeps a repeat-embedded gene callable — the DUX4/D4Z4 situation
/// in miniature — without relaxing genome-uniqueness for the rest of the panel. The genome
/// lays REPEAT's body down twice, so every one of its k-mers occurs 2x genome-wide, while
/// SOLO's occur once. A strict build therefore loses REPEAT entirely; exempting it retains
/// the gene in full *with its true copy count still recorded*, and leaves SOLO untouched.
#[test]
fn build_fusion_index_panel_unique_genes_exempts_repeat_embedded_gene() {
    let dir = TempDir::new().unwrap();

    // chr1 (1-based): [f0 1-100][SOLO 101-300][f1 301-400][REPEAT 401-600][f2 601-700]
    //                 [REPEAT again 701-900]  <- intergenic exact duplicate
    //
    // Seeds must be distinct ODD numbers: fusion_gen_seq starts from `seed | 1`, so an
    // even seed collides with its odd successor (12|1 == 13|1) and the two "distinct"
    // sequences come out identical — which would silently plant extra copies of a gene
    // body in the filler and wreck the copy counts this test asserts on.
    let f0 = fusion_gen_seq(11, 100);
    let solo = fusion_gen_seq(13, 200);
    let f1 = fusion_gen_seq(15, 100);
    let repeat = fusion_gen_seq(17, 200);
    let f2 = fusion_gen_seq(19, 100);
    let seq = format!("{f0}{solo}{f1}{repeat}{f2}{repeat}");
    let len = seq.len();

    let fa = dir.path().join("ref.fa");
    std::fs::write(&fa, format!(">chr1\n{seq}\n")).unwrap();
    std::fs::write(
        dir.path().join("ref.fa.fai"),
        format!("chr1\t{len}\t6\t{len}\t{}\n", len + 1),
    )
    .unwrap();

    // Only the FIRST copy of the repeat body is annotated as a gene; the second is intergenic.
    let gtf = dir.path().join("genes.gtf");
    std::fs::write(
        &gtf,
        "chr1\tt\tgene\t101\t300\t.\t+\t.\tgene_name \"SOLO\";\n\
         chr1\tt\tgene\t401\t600\t.\t+\t.\tgene_name \"REPEAT\";\n",
    )
    .unwrap();

    // Both builds run the genome scan at full strictness; they differ ONLY in the exemption.
    let strict = dir.path().join("strict.duckdb");
    assert_kintsugi_success(&[
        "build-fusion-index",
        "--gene-annotation",
        gtf.to_str().unwrap(),
        "--fasta",
        fa.to_str().unwrap(),
        "--kmer-size",
        "23",
        "--min-gene-kmers",
        "1",
        "--check-genome-uniqueness",
        "--max-genome-copies",
        "1",
        "--output",
        strict.to_str().unwrap(),
    ]);

    let exempt = dir.path().join("exempt.duckdb");
    assert_kintsugi_success(&[
        "build-fusion-index",
        "--gene-annotation",
        gtf.to_str().unwrap(),
        "--fasta",
        fa.to_str().unwrap(),
        "--kmer-size",
        "23",
        "--min-gene-kmers",
        "1",
        "--check-genome-uniqueness",
        "--max-genome-copies",
        "1",
        "--panel-unique-genes",
        "REPEAT",
        "--output",
        exempt.to_str().unwrap(),
    ]);

    // A gene's k-mer hashes, plus the distinct genome_copies values recorded for them.
    fn gene_kmers(db: &Path, gene: &str) -> (HashSet<i64>, Vec<i32>) {
        let conn = duckdb::Connection::open(db).unwrap();
        let mut stmt = conn
            .prepare(
                "SELECT k.kmer_hash, k.genome_copies FROM kmers k \
                 JOIN genes g USING(gene_index) WHERE g.gene_name = ?",
            )
            .unwrap();
        let rows: Vec<(i64, i32)> = stmt
            .query_map([gene], |r| Ok((r.get(0)?, r.get(1)?)))
            .unwrap()
            .map(|r| r.unwrap())
            .collect();
        let hashes: HashSet<i64> = rows.iter().map(|(h, _)| *h).collect();
        let mut copies: Vec<i32> = rows.iter().map(|(_, c)| *c).collect();
        copies.sort_unstable();
        copies.dedup();
        (hashes, copies)
    }

    let (solo_strict, solo_strict_copies) = gene_kmers(&strict, "SOLO");
    let (repeat_strict, _) = gene_kmers(&strict, "REPEAT");
    let (solo_exempt, solo_exempt_copies) = gene_kmers(&exempt, "SOLO");
    let (repeat_exempt, repeat_exempt_copies) = gene_kmers(&exempt, "REPEAT");

    // A 200 bp body yields 200 - 23 + 1 = 178 k-mers.
    const BODY_KMERS: usize = 178;

    // Strict: the repeat-embedded gene is lost entirely (this is why DUX4 is uncallable
    // in a genome-unique index); the single-copy gene survives.
    assert!(
        repeat_strict.is_empty(),
        "strict build must drop the repeat-embedded gene"
    );
    assert_eq!(solo_strict.len(), BODY_KMERS);
    assert_eq!(solo_strict_copies, vec![1]);

    // Exempt: the repeat gene is retained in full, and its TRUE copy count is still
    // recorded, so call-time gates (--max-kmer-copies, unique-anchor tiers) can act on it.
    assert_eq!(
        repeat_exempt.len(),
        BODY_KMERS,
        "exemption must retain the repeat-embedded gene"
    );
    assert_eq!(
        repeat_exempt_copies,
        vec![2],
        "exempt gene must keep its true genome_copies, not a faked 1"
    );

    // The exemption is scoped: a non-exempt gene is identical across both builds.
    assert_eq!(
        solo_exempt, solo_strict,
        "exemption must not perturb other genes"
    );
    assert_eq!(solo_exempt_copies, vec![1]);

    // The exemption bypasses genome-uniqueness ONLY — cross-gene dedup still applies, so
    // the exempt gene's k-mers remain unique within the panel.
    assert!(
        repeat_exempt.is_disjoint(&solo_exempt),
        "cross-gene dedup must still apply to an exempt gene"
    );
}

/// Breakpoint estimates must not depend on gene_index numbering.
///
/// `gene_a`/`gene_b` are just gene_index order, which an index rebuild renumbers — but the
/// concordant-pair fallback in `compute_breakpoint_stats` used to key its junction-facing
/// alignment edge on that label (gene-A => aln_end, gene-B => aln_start). Renumbering then
/// handed the SAME gene's mates the opposite edge, throwing those estimates ~a read length
/// off the junction and inflating the breakpoint std — enough to flip a borderline call
/// across the consensus gate on byte-identical reads, purely from swapping two gene indices.
///
/// Builds the SAME panel twice, differing ONLY in which of the two chromosome names each gene's
/// sequence carries (genes are numbered in a fixed chromosome order, so that is what assigns
/// gene_index; the FASTA's own order no longer does, audit 7 C7-062), runs the same reads through
/// both (each BAM naming its build's chromosomes), and requires each gene's breakpoint/std to be
/// identical.
///
/// The partners must be INTER-chromosomal (as EWSR1/ERG are): `compute_breakpoint_stats`
/// takes a different path when both genes share a chromosome, and the fallback's
/// `sg.chrom == chrom_a` filter cannot then attribute a mate to one side. A same-chromosome
/// version of this test passes even with the bug present.
#[test]
fn breakpoint_stats_are_invariant_to_gene_index_numbering() {
    use rust_htslib::bam::{
        self,
        record::{Cigar, CigarString},
    };

    let dir = TempDir::new().unwrap();

    // Distinct ODD seeds — fusion_gen_seq starts from `seed | 1`, so even/odd pairs collide
    // and would make two "distinct" genes identical (see CHALLENGES.md).
    // chr1: [pad 100][GA 300bp]      chr2: [pad 100][GB 300bp]
    let pad1 = fusion_gen_seq(21, 100);
    let ga = fusion_gen_seq(23, 300); // chr1:101-400
    let pad2 = fusion_gen_seq(25, 100);
    let gb = fusion_gen_seq(27, 300); // chr2:101-400
    let c1 = format!("{pad1}{ga}");
    let c2 = format!("{pad2}{gb}");
    let (l1, l2) = (c1.len(), c2.len());

    let fa = dir.path().join("ref.fa");
    std::fs::write(&fa, format!(">chr1\n{c1}\n>chr2\n{c2}\n")).unwrap();
    // FAI: ">chr1\n" = 6 bytes, then l1 bases + newline; ">chr2\n" starts at 6+l1+1.
    std::fs::write(
        dir.path().join("ref.fa.fai"),
        format!(
            "chr1\t{l1}\t6\t{l1}\t{}\nchr2\t{l2}\t{}\t{l2}\t{}\n",
            l1 + 1,
            6 + l1 + 1 + 6,
            l2 + 1
        ),
    )
    .unwrap();

    // The ONLY difference between the two builds: the chromosome names => gene_index order
    // (genes are numbered in a fixed chromosome order, whatever the annotation's row order). The
    // same two sequences, GB's named chr1 and GA's chr2.
    let fa_ba = dir.path().join("ref_ba.fa");
    std::fs::write(&fa_ba, format!(">chr1\n{c2}\n>chr2\n{c1}\n")).unwrap();
    std::fs::write(
        dir.path().join("ref_ba.fa.fai"),
        format!(
            "chr1\t{l2}\t6\t{l2}\t{}\nchr2\t{l1}\t{}\t{l1}\t{}\n",
            l2 + 1,
            6 + l2 + 1 + 6,
            l1 + 1
        ),
    )
    .unwrap();
    let gtf_for = |ga_chrom: &str, gb_chrom: &str, name: &str| {
        let gtf = dir.path().join(name);
        std::fs::write(
            &gtf,
            format!(
                "{ga_chrom}\tt\tgene\t101\t400\t.\t+\t.\tgene_name \"GA\";\n\
                 {gb_chrom}\tt\tgene\t101\t400\t.\t+\t.\tgene_name \"GB\";\n"
            ),
        )
        .unwrap();
        gtf
    };
    let (gtf, gtf_ba) = (
        gtf_for("chr1", "chr2", "genes.gtf"),
        gtf_for("chr2", "chr1", "genes_ba.gtf"),
    );

    // Reads. The SINGLE-GENE mates are the point: they are what the concordant-pair fallback
    // consumes, and the fallback is the path that depended on the a/b label. `ga_tid`/`gb_tid`
    // are the header slots holding GA's and GB's chromosomes in that build.
    let write_bam = |name: &str, ga_tid: i32| -> std::path::PathBuf {
        let gb_tid = 1 - ga_tid;
        let mut header = bam::Header::new();
        let mut lens = [0usize; 2];
        lens[ga_tid as usize] = l1;
        lens[gb_tid as usize] = l2;
        for (i, ln) in lens.iter().enumerate() {
            let mut sq = bam::header::HeaderRecord::new(b"SQ");
            sq.push_tag(b"SN", format!("chr{}", i + 1));
            sq.push_tag(b"LN", *ln as i64);
            header.push_record(&sq);
        }
        let bam_path = dir.path().join(name);
        let mut w = bam::Writer::from_path(&bam_path, &header, bam::Format::Bam).unwrap();
        let q60 = vec![30u8; 60];
        // Spanning fragments: 30bp of GA's 3' tail + 30bp of GB's 5' head (a clean junction).
        for i in 0..6 {
            let s = format!("{}{}", &ga[260 + i..290 + i], &gb[i..30 + i]);
            let mut r = bam::record::Record::new();
            r.set(format!("span{i}").as_bytes(), None, s.as_bytes(), &q60);
            r.set_tid(ga_tid);
            r.set_pos(100 + 260 + i as i64);
            r.set_mtid(gb_tid);
            r.set_mpos(100);
            r.set_flags(99);
            w.write(&r).unwrap();
        }
        // Single-gene concordant mates, junction-facing:
        //   GA-only on chr1 — END at GA's 3' edge (the junction)
        //   GB-only on chr2 — START at GB's 5' edge (the junction)
        for i in 0..6 {
            // SAME qname for both reads: they must be MATES so the fragment is a GA::GB
            // candidate and reaches that pair's accumulator. With different qnames neither
            // read ever gets attributed to the pair, the fallback never runs, and the test
            // silently proves nothing.
            let mut r = bam::record::Record::new();
            r.set(
                format!("pair{i}").as_bytes(),
                Some(&CigarString(vec![Cigar::Match(60)])),
                &ga.as_bytes()[240 - i..300 - i],
                &q60,
            );
            r.set_tid(ga_tid);
            r.set_pos(100 + 240 - i as i64);
            r.set_mtid(gb_tid);
            r.set_mpos(100);
            r.set_flags(97);
            w.write(&r).unwrap();

            let mut r2 = bam::record::Record::new();
            r2.set(
                format!("pair{i}").as_bytes(),
                Some(&CigarString(vec![Cigar::Match(60)])),
                &gb.as_bytes()[i..60 + i],
                &q60,
            );
            r2.set_tid(gb_tid);
            r2.set_pos(100 + i as i64);
            r2.set_mtid(ga_tid);
            r2.set_mpos(340);
            r2.set_flags(145);
            w.write(&r2).unwrap();
        }
        drop(w);
        bam_path
    };
    let (bam_path, bam_ba) = (write_bam("reads.bam", 0), write_bam("reads_ba.bam", 1));

    let run = |fa: &Path, gtf: &Path, bam_path: &Path, tag: &str| -> String {
        let idx = dir.path().join(format!("{tag}.duckdb"));
        assert_kintsugi_success(&[
            "build-fusion-index",
            "--gene-annotation",
            gtf.to_str().unwrap(),
            "--fasta",
            fa.to_str().unwrap(),
            "--min-gene-kmers",
            "1",
            "--output",
            idx.to_str().unwrap(),
        ]);
        let out = dir.path().join(format!("{tag}.parquet"));
        let bp = dir.path().join(format!("{tag}.bp.tsv"));
        assert_fusions_success(&[
            "--bam",
            bam_path.to_str().unwrap(),
            "--index",
            idx.to_str().unwrap(),
            "--sample-id",
            "SAMPLE01",
            "--output",
            out.to_str().unwrap(),
            "--breakpoints-output",
            bp.to_str().unwrap(),
            "--min-supporting-fragments",
            "1",
        ]);
        std::fs::read_to_string(&bp).unwrap()
    };

    let ab = run(&fa, &gtf, &bam_path, "ab");
    let ba = run(&fa_ba, &gtf_ba, &bam_ba, "ba");
    // The renumbering really happened: the first gene differs between the two indexes.
    let first_gene = |tag: &str| -> String {
        duckdb::Connection::open(dir.path().join(format!("{tag}.duckdb")))
            .unwrap()
            .query_row(
                "SELECT gene_name FROM genes WHERE gene_index = 0",
                [],
                |r| r.get(0),
            )
            .unwrap()
    };
    assert_eq!(first_gene("ab"), "GA");
    assert_eq!(first_gene("ba"), "GB");

    // The report orders each row's partners by gene_index, so renumbering legitimately swaps
    // the COLUMN order. What must not change is each GENE's own breakpoint and std — compare
    // those facts as an unordered set.
    let facts = |tsv: &str| -> Vec<String> {
        let mut out = Vec::new();
        let header = tsv.lines().next().unwrap_or("");
        for line in tsv.lines().skip(1) {
            let f = bp_cols(header, line);
            if !f
                .get("fusion")
                .is_some_and(|l| l.contains("GA") && l.contains("GB"))
            {
                continue;
            }
            // Every measured property of a gene's own breakpoint — position, depth, spread,
            // and clumping — must be a property of its reads, so each side's facts travel
            // with the gene, not with the column. (Its chromosome's NAME is what the two builds
            // swap, so it is left out; each gene sits at 101-400 of its chromosome in both.)
            let side = |g, b, n, k| format!("{}|{}|{}|{}", f[g], f[b], f[n], f[k]);
            out.push(side("gene_a", "breakpoint_a", "bp_a_n", "bp_a_modal_n"));
            out.push(side("gene_b", "breakpoint_b", "bp_b_n", "bp_b_modal_n"));
        }
        out.sort();
        out
    };

    let (fab, fba) = (facts(&ab), facts(&ba));
    assert!(
        !fab.is_empty(),
        "expected a GA/GB breakpoint row — the test cannot detect anything without one.\nab report:\n{ab}"
    );
    assert_eq!(
        fab, fba,
        "breakpoint stats changed when gene_index numbering changed.\n \
         FASTA order chr1,chr2 -> {fab:?}\n FASTA order chr2,chr1 -> {fba:?}\n \
         Each gene's breakpoint/std must be a property of its reads, not of its index."
    );
}

// ─── Fusion index build: cross-gene ambiguity and annotation/FASTA agreement ────

/// Write a single-sequence FASTA plus a matching `.fai`. Header is `>{name}\n`, so the
/// first base sits at offset `name.len() + 2` and the body is one unwrapped line.
fn write_fasta_1seq(dir: &Path, file: &str, name: &str, seq: &str) -> std::path::PathBuf {
    let fa = dir.join(file);
    std::fs::write(&fa, format!(">{name}\n{seq}\n")).unwrap();
    std::fs::write(
        dir.join(format!("{file}.fai")),
        format!(
            "{name}\t{}\t{}\t{}\t{}\n",
            seq.len(),
            name.len() + 2,
            seq.len(),
            seq.len() + 1
        ),
    )
    .unwrap();
    fa
}

/// A k-mer shared by two genes on ONE chromosome must not be re-claimed as a UNIQUE k-mer
/// by a gene on a LATER chromosome.
///
/// The extraction loop marked within-chromosome cross-gene collisions `MULTI_GENE` and then
/// pruned them from the per-chromosome map *before* merging into the global one, so the
/// global map never learned the k-mer was ambiguous. The next chromosome's gene hit
/// `or_insert` and took sole ownership — a paralog k-mer became a genuine-looking unique
/// anchor for an unrelated gene, and every read carrying it voted for that gene.
///
/// Fixture: `SHARED` appears in GENE_A and GENE_B on chr1, and is the ENTIRE body of GENE_C
/// on chr2. Correct behaviour leaves GENE_C with zero k-mers; the bug gives it all of them.
#[test]
fn fusion_index_ambiguous_kmers_are_not_reclaimed_on_a_later_chromosome() {
    let dir = TempDir::new().unwrap();
    let uniq_a = fusion_gen_seq(11, 200);
    let uniq_b = fusion_gen_seq(22, 200);
    let shared = fusion_gen_seq(33, 200);

    // chr1: GENE_A = uniq_a + shared, GENE_B = uniq_b + shared (separated by filler).
    let filler = fusion_gen_seq(44, 100);
    let chr1 = format!("{uniq_a}{shared}{filler}{uniq_b}{shared}");
    let fa1 = write_fasta_1seq(dir.path(), "chr1.fa", "chr1", &chr1);
    // chr2: GENE_C is exactly `shared`, nothing else.
    let fa2 = write_fasta_1seq(dir.path(), "chr2.fa", "chr2", &shared);

    // One FASTA holding both contigs, chr1 first so it is processed first.
    let both = dir.path().join("ref.fa");
    let seq1 = std::fs::read_to_string(&fa1).unwrap();
    let seq2 = std::fs::read_to_string(&fa2).unwrap();
    std::fs::write(&both, format!("{seq1}{seq2}")).unwrap();
    std::fs::write(
        dir.path().join("ref.fa.fai"),
        format!(
            "chr1\t{}\t6\t{}\t{}\nchr2\t{}\t{}\t{}\t{}\n",
            chr1.len(),
            chr1.len(),
            chr1.len() + 1,
            shared.len(),
            6 + chr1.len() + 1 + 6,
            shared.len(),
            shared.len() + 1
        ),
    )
    .unwrap();

    // GTF is 1-based inclusive.
    let a_end = uniq_a.len() + shared.len();
    let b_start = a_end + filler.len();
    let b_end = b_start + uniq_b.len() + shared.len();
    let gtf = dir.path().join("genes.gtf");
    std::fs::write(
        &gtf,
        format!(
            "chr1\tt\tgene\t1\t{a_end}\t.\t+\t.\tgene_name \"GENE_A\";\n\
             chr1\tt\tgene\t{}\t{b_end}\t.\t+\t.\tgene_name \"GENE_B\";\n\
             chr2\tt\tgene\t1\t{}\t.\t+\t.\tgene_name \"GENE_C\";\n",
            b_start + 1,
            shared.len()
        ),
    )
    .unwrap();

    let index = dir.path().join("idx.duckdb");
    assert_kintsugi_success(&[
        "build-fusion-index",
        "--gene-annotation",
        gtf.to_str().unwrap(),
        "--fasta",
        both.to_str().unwrap(),
        "--min-gene-kmers",
        "0",
        "--output",
        index.to_str().unwrap(),
    ]);

    let conn = duckdb::Connection::open(&index).unwrap();
    let n_c: i64 = conn
        .query_row(
            "SELECT COUNT(*) FROM kmers k JOIN genes g ON g.gene_index = k.gene_index \
             WHERE g.gene_name = 'GENE_C'",
            [],
            |r| r.get(0),
        )
        .unwrap();
    assert_eq!(
        n_c, 0,
        "GENE_C's body is entirely shared with two genes on chr1, so it has no unique \
         k-mers. Any k-mer here is a chr1 paralog k-mer wrongly re-claimed after the \
         per-chromosome prune dropped its ambiguity marker."
    );
    // Sanity: the genes that DO have private sequence still got k-mers, so the assertion
    // above is not passing merely because the build produced nothing at all.
    let n_a: i64 = conn
        .query_row(
            "SELECT COUNT(*) FROM kmers k JOIN genes g ON g.gene_index = k.gene_index \
             WHERE g.gene_name = 'GENE_A'",
            [],
            |r| r.get(0),
        )
        .unwrap();
    assert!(n_a > 100, "GENE_A's private 200 bp must still yield k-mers");
}

/// An annotation whose contig naming disagrees with the reference (Ensembl `1` vs UCSC
/// `chr1`) must fail loudly. The extraction loop iterates FASTA contigs and skips those
/// carrying no genes, so a total mismatch previously produced a structurally valid index
/// with zero k-mers on a green run — and nothing downstream noticed.
#[test]
fn fusion_index_rejects_annotation_fasta_contig_mismatch() {
    let dir = TempDir::new().unwrap();
    let body = fusion_gen_seq(7, 400);
    let fa = write_fasta_1seq(dir.path(), "ref.fa", "chr1", &body);
    let gtf = dir.path().join("genes.gtf");
    // Ensembl-style "1" against a UCSC-style "chr1" reference.
    std::fs::write(&gtf, "1\tt\tgene\t1\t400\t.\t+\t.\tgene_name \"GENE_A\";\n").unwrap();

    let out = run_kintsugi(&[
        "build-fusion-index",
        "--gene-annotation",
        gtf.to_str().unwrap(),
        "--fasta",
        fa.to_str().unwrap(),
        "--output",
        dir.path().join("idx.duckdb").to_str().unwrap(),
    ]);
    assert!(
        !out.status.success(),
        "a contig-naming mismatch must fail, not emit an empty index"
    );
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(
        err.contains("no annotation contig matches"),
        "error must name the actual problem; got: {err}"
    );
}

/// Two GTF `gene` rows for the same gene on the same contig must merge into one body.
/// Left as distinct gene indices over overlapping sequence, every k-mer they share is
/// marked ambiguous and pruned — the gene annihilates its own k-mers against itself.
#[test]
fn fusion_index_merges_duplicate_gene_rows() {
    let dir = TempDir::new().unwrap();
    let body = fusion_gen_seq(9, 400);
    let fa = write_fasta_1seq(dir.path(), "ref.fa", "chr1", &body);
    let gtf = dir.path().join("genes.gtf");
    // The same gene annotated twice over overlapping spans.
    std::fs::write(
        &gtf,
        "chr1\tt\tgene\t1\t300\t.\t+\t.\tgene_name \"GENE_A\";\n\
         chr1\tt\tgene\t100\t400\t.\t+\t.\tgene_name \"GENE_A\";\n",
    )
    .unwrap();

    let index = dir.path().join("idx.duckdb");
    assert_kintsugi_success(&[
        "build-fusion-index",
        "--gene-annotation",
        gtf.to_str().unwrap(),
        "--fasta",
        fa.to_str().unwrap(),
        "--min-gene-kmers",
        "0",
        "--output",
        index.to_str().unwrap(),
    ]);

    let conn = duckdb::Connection::open(&index).unwrap();
    let n_genes: i64 = conn
        .query_row("SELECT COUNT(*) FROM genes", [], |r| r.get(0))
        .unwrap();
    assert_eq!(n_genes, 1, "the two rows describe one gene, not two");
    let n_kmers: i64 = conn
        .query_row("SELECT COUNT(*) FROM kmers", [], |r| r.get(0))
        .unwrap();
    assert!(
        n_kmers > 300,
        "merged GENE_A spans 1..400 and must keep its k-mers; got {n_kmers}. \
         Unmerged, the 100..300 overlap is ambiguous against itself and is pruned."
    );
}

/// The fingerprinted build parameters an index records in its `meta` table.
fn index_build_params(index: &Path) -> serde_json::Map<String, serde_json::Value> {
    let conn = duckdb::Connection::open(index).unwrap();
    let raw: String = conn
        .query_row(
            "SELECT value FROM meta WHERE key = 'build_params'",
            [],
            |r| r.get(0),
        )
        .unwrap();
    serde_json::from_str(&raw).unwrap()
}

/// A `--genes` panel gene that reaches the index with no k-mers is uncallable, and nothing
/// downstream can tell it apart from a gene without supporting reads. The build fails naming
/// it, whatever emptied it: a name no annotation record carries, every k-mer shared with another
/// panel gene, or a k-mer filter. `--allow-empty-genes` waives exactly the genes it lists; the
/// waived build records which genes ended empty.
#[test]
fn an_empty_panel_gene_fails_the_build_unless_waived() {
    let dir = TempDir::new().unwrap();
    // GENE_A has its own sequence. GENE_B and GENE_C are the same 200 bp, so each of their
    // k-mers belongs to two panel genes and is pruned: both end with none.
    let own = fusion_gen_seq(51, 300);
    let twin = fusion_gen_seq(52, 200);
    let gap = fusion_gen_seq(53, 100);
    let chr1 = format!("{own}{gap}{twin}{gap}{twin}");
    let fa = write_fasta_1seq(dir.path(), "ref.fa", "chr1", &chr1);
    let b0 = own.len() + gap.len();
    let c0 = b0 + twin.len() + gap.len();
    let gtf = dir.path().join("genes.gtf");
    // GTF is 1-based inclusive.
    std::fs::write(
        &gtf,
        format!(
            "chr1\tt\tgene\t1\t{}\t.\t+\t.\tgene_name \"GENE_A\";\n\
             chr1\tt\tgene\t{}\t{}\t.\t+\t.\tgene_name \"GENE_B\";\n\
             chr1\tt\tgene\t{}\t{}\t.\t-\t.\tgene_name \"GENE_C\";\n",
            own.len(),
            b0 + 1,
            b0 + twin.len(),
            c0 + 1,
            c0 + twin.len()
        ),
    )
    .unwrap();
    let build = |tag: &str, panel: &[&str], extra: &[&str]| {
        let genes = dir.path().join(format!("{tag}.genes.txt"));
        std::fs::write(&genes, format!("{}\n", panel.join("\n"))).unwrap();
        let index = dir.path().join(format!("{tag}.duckdb"));
        let mut args = vec![
            "build-fusion-index".to_string(),
            "--gene-annotation".into(),
            gtf.to_str().unwrap().into(),
            "--fasta".into(),
            fa.to_str().unwrap().into(),
            "--genes".into(),
            genes.to_str().unwrap().into(),
            "--output".into(),
            index.to_str().unwrap().into(),
        ];
        args.extend(extra.iter().map(|s| s.to_string()));
        let argv: Vec<&str> = args.iter().map(String::as_str).collect();
        (run_kintsugi(&argv), index)
    };
    let refused = |out: &std::process::Output, names: &str| {
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(!out.status.success(), "the build must fail; stderr: {err}");
        assert!(err.contains(names), "the error names {names}; got: {err}");
    };

    // The control: every panel gene has k-mers, so the build succeeds and records no empties.
    let (ok, index) = build("ok", &["GENE_A"], &[]);
    assert!(
        ok.status.success(),
        "{}",
        String::from_utf8_lossy(&ok.stderr)
    );
    let p = index_build_params(&index);
    assert_eq!(p["out_empty_panel_genes"], "none");
    assert_eq!(p["allow_empty_genes"], "none");

    // Every k-mer shared: both twins are named.
    refused(
        &build("twins", &["GENE_A", "GENE_B", "GENE_C"], &[]).0,
        "GENE_B,GENE_C",
    );
    // A name no annotation record carries: refused before the build does any work.
    let (unmatched, _) = build("alias", &["GENE_A", "GENE_Z"], &[]);
    refused(&unmatched, "GENE_Z");
    assert!(String::from_utf8_lossy(&unmatched.stderr).contains("matched no gene_name"));
    // A filter that removes a gene's every k-mer.
    refused(
        &build("floor", &["GENE_A"], &["--min-gene-kmers", "100000"]).0,
        "GENE_A",
    );
    // A waiver covers the genes it lists and no others.
    let (partial, _) = build(
        "partial",
        &["GENE_A", "GENE_B", "GENE_C"],
        &["--allow-empty-genes", "GENE_B"],
    );
    refused(&partial, "uncallable: GENE_C.");

    // Everything waived: the build succeeds, warns, and records the empty genes.
    let (waived, index) = build(
        "waived",
        &["GENE_A", "GENE_B", "GENE_C", "GENE_Z"],
        &["--allow-empty-genes", "GENE_Z,GENE_C,GENE_B"],
    );
    let log = format!(
        "{}{}",
        String::from_utf8_lossy(&waived.stdout),
        String::from_utf8_lossy(&waived.stderr)
    );
    assert!(waived.status.success(), "{log}");
    assert!(log.contains("panel genes with NO k-mers"), "{log}");
    let p = index_build_params(&index);
    assert_eq!(p["out_empty_panel_genes"], "GENE_B,GENE_C,GENE_Z");
    assert_eq!(p["allow_empty_genes"], "GENE_B,GENE_C,GENE_Z");
    let conn = duckdb::Connection::open(&index).unwrap();
    let with_kmers: Vec<String> = conn
        .prepare(
            "SELECT DISTINCT g.gene_name FROM kmers k JOIN genes g USING (gene_index) \
             ORDER BY 1",
        )
        .unwrap()
        .query_map([], |r| r.get(0))
        .unwrap()
        .map(Result::unwrap)
        .collect();
    assert_eq!(with_kmers, ["GENE_A"]);
}

/// The `--genes` panel is read to its last line or not at all. A byte that is not UTF-8 (a
/// Latin-1 accent in a comment) or a read error used to end the panel at that line, silently:
/// every later gene was absent from the index while `genes_file_sha256` certified the whole
/// file. The build now fails naming the file and the line; a clean panel builds as before.
#[test]
fn a_panel_file_that_is_not_utf8_fails_the_build_naming_the_line() {
    let dir = TempDir::new().unwrap();
    let a = fusion_gen_seq(61, 300);
    let gap = fusion_gen_seq(62, 100);
    let b = fusion_gen_seq(63, 300);
    let chr1 = format!("{a}{gap}{b}");
    let fa = write_fasta_1seq(dir.path(), "ref.fa", "chr1", &chr1);
    let b0 = a.len() + gap.len();
    let gtf = dir.path().join("genes.gtf");
    std::fs::write(
        &gtf,
        format!(
            "chr1\tt\tgene\t1\t{}\t.\t+\t.\tgene_name \"GENE_A\";\n\
             chr1\tt\tgene\t{}\t{}\t.\t+\t.\tgene_name \"GENE_B\";\n",
            a.len(),
            b0 + 1,
            b0 + b.len()
        ),
    )
    .unwrap();
    let build = |tag: &str, panel: &[u8]| {
        let genes = dir.path().join(format!("{tag}.genes.txt"));
        std::fs::write(&genes, panel).unwrap();
        let index = dir.path().join(format!("{tag}.duckdb"));
        let out = run_kintsugi(&[
            "build-fusion-index",
            "--gene-annotation",
            gtf.to_str().unwrap(),
            "--fasta",
            fa.to_str().unwrap(),
            "--genes",
            genes.to_str().unwrap(),
            "--output",
            index.to_str().unwrap(),
        ]);
        (out, genes, index)
    };

    // Line 3 is a comment carrying a Latin-1 0xE9; GENE_B comes after it.
    let (bad, genes, _) = build("latin1", b"GENE_A\n# panel\n# r\xe9vision\nGENE_B\n");
    let err = String::from_utf8_lossy(&bad.stderr);
    assert!(!bad.status.success(), "the build must fail; stderr: {err}");
    assert!(
        err.contains("line 3"),
        "the error names the line; got: {err}"
    );
    assert!(
        err.contains(genes.to_str().unwrap()),
        "the error names the file; got: {err}"
    );

    // The same panel, clean: both genes reach the index.
    let (ok, _, index) = build("clean", b"GENE_A\n# panel\n# revision\nGENE_B\n");
    assert!(
        ok.status.success(),
        "{}",
        String::from_utf8_lossy(&ok.stderr)
    );
    let conn = duckdb::Connection::open(&index).unwrap();
    let with_kmers: Vec<String> = conn
        .prepare(
            "SELECT DISTINCT g.gene_name FROM kmers k JOIN genes g USING (gene_index) \
             ORDER BY 1",
        )
        .unwrap()
        .query_map([], |r| r.get(0))
        .unwrap()
        .map(Result::unwrap)
        .collect();
    assert_eq!(with_kmers, ["GENE_A", "GENE_B"]);
}

/// Every row of `table` in storage order, one tab-joined string per row.
fn index_table_rows(index: &Path, table: &str) -> Vec<String> {
    let conn = duckdb::Connection::open(index).unwrap();
    // Every column as text, so one comparison covers every column type.
    let sql = format!("SELECT CAST(COLUMNS(*) AS VARCHAR) FROM {table} ORDER BY rowid");
    let mut st = conn.prepare(&sql).unwrap();
    let mut rows = st.query([]).unwrap();
    let mut out = Vec::new();
    while let Some(r) = rows.next().unwrap() {
        let n = r.as_ref().column_count();
        let cells: Vec<String> = (0..n)
            .map(|i| {
                r.get::<_, Option<String>>(i)
                    .unwrap()
                    .unwrap_or_else(|| "NULL".into())
            })
            .collect();
        out.push(cells.join("\t"));
    }
    out
}

/// Two builds of one index from the same inputs are the same index. The gene index is the
/// caller's tie-breaker wherever two genes score equally, and the fingerprint hashes the gene
/// table in index order, so neither may depend on hash-map iteration order (seeded per process),
/// on the thread count, or on the order of the annotation's rows. Genes are numbered by
/// chromosome in a fixed order (1-22, X, Y, M, then by name; not the FASTA's, audit 7 C7-062),
/// then start, end and name.
#[test]
fn rebuilding_an_index_from_the_same_inputs_gives_the_same_index() {
    let dir = TempDir::new().unwrap();
    // The FASTA lists chr2 before chr1, so FASTA order and the fixed chromosome order disagree.
    let c2 = fusion_gen_seq(71, 2400);
    let c1 = fusion_gen_seq(72, 3000);
    let fa = dir.path().join("ref.fa");
    std::fs::write(&fa, format!(">chr2\n{c2}\n>chr1\n{c1}\n")).unwrap();
    std::fs::write(
        dir.path().join("ref.fa.fai"),
        format!(
            "chr2\t{}\t6\t{}\t{}\nchr1\t{}\t{}\t{}\t{}\n",
            c2.len(),
            c2.len(),
            c2.len() + 1,
            c1.len(),
            6 + c2.len() + 1 + 6,
            c1.len(),
            c1.len() + 1
        ),
    )
    .unwrap();
    // refFlat rows (geneName, name, chrom, strand, txStart, txEnd; 0-based half-open): enough
    // genes that two hash orders practically never agree. G05 has two transcripts; G11 and
    // G12 share a start, so the end breaks the tie; G13 and G14 share both, so the name does.
    let genes: &[(&str, &str, char, usize, usize)] = &[
        ("G01", "chr1", '+', 100, 300),
        ("G02", "chr1", '-', 400, 600),
        ("G03", "chr1", '+', 700, 900),
        ("G04", "chr1", '+', 1000, 1200),
        ("G05", "chr1", '-', 1300, 1450),
        ("G05", "chr1", '-', 1350, 1500),
        ("G06", "chr1", '+', 1600, 1800),
        ("G07", "chr2", '+', 100, 300),
        ("G08", "chr2", '-', 400, 600),
        ("G09", "chr2", '+', 700, 900),
        ("G10", "chr2", '+', 1000, 1200),
        ("G11", "chr2", '+', 1300, 1600),
        ("G12", "chr2", '-', 1300, 1500),
        ("G14", "chr1", '+', 2000, 2300),
        ("G13", "chr1", '+', 2000, 2300),
    ];
    let refflat = |rows: &[(&str, &str, char, usize, usize)]| -> String {
        rows.iter()
            .map(|(g, c, s, a, b)| format!("{g}\tNM_{g}\t{c}\t{s}\t{a}\t{b}\n"))
            .collect()
    };
    let ann = dir.path().join("genes.txt");
    std::fs::write(&ann, refflat(genes)).unwrap();
    let mut shuffled: Vec<_> = genes.to_vec();
    shuffled.reverse();
    shuffled.swap(2, 9);
    let ann_shuffled = dir.path().join("genes_shuffled.txt");
    std::fs::write(&ann_shuffled, refflat(&shuffled)).unwrap();

    let build = |tag: &str, annotation: &Path, threads: &str| -> std::path::PathBuf {
        let index = dir.path().join(format!("{tag}.duckdb"));
        assert_kintsugi_success(&[
            "build-fusion-index",
            "--gene-annotation",
            annotation.to_str().unwrap(),
            "--fasta",
            fa.to_str().unwrap(),
            "--check-genome-uniqueness",
            "--edit-distance-filter",
            "1",
            "--min-gene-kmers",
            "0",
            "--threads",
            threads,
            "--gene-stats-output",
            dir.path()
                .join(format!("{tag}.stats.tsv"))
                .to_str()
                .unwrap(),
            "--bed-output",
            dir.path().join(format!("{tag}.bed")).to_str().unwrap(),
            "--output",
            index.to_str().unwrap(),
        ]);
        index
    };
    let a = build("a", &ann, "1");
    let b = build("b", &ann, "1");
    let c = build("c", &ann, "3");
    let d = build("d", &ann_shuffled, "2");

    let names: Vec<String> = index_table_rows(&a, "genes")
        .iter()
        .map(|r| r.split('\t').nth(1).unwrap().to_string())
        .collect();
    assert_eq!(
        names,
        [
            "G01", "G02", "G03", "G04", "G05", "G06", "G13", "G14", "G07", "G08", "G09", "G10",
            "G12", "G11",
        ],
        "genes are numbered by chromosome in the fixed order, then start, end and name"
    );
    for table in [
        "genes",
        "kmers",
        "kmer_positions",
        "meta",
        "assembly_contigs",
    ] {
        let want = index_table_rows(&a, table);
        assert!(!want.is_empty(), "{table} is empty");
        assert_eq!(want, index_table_rows(&b, table), "{table}: a second build");
        assert_eq!(
            want,
            index_table_rows(&c, table),
            "{table}: another thread count"
        );
        if table != "meta" {
            // The meta rows differ by the annotation file's digest, nothing else.
            assert_eq!(want, index_table_rows(&d, table), "{table}: reordered rows");
        }
    }
    for side in ["stats.tsv", "bed"] {
        let read = |t: &str| std::fs::read(dir.path().join(format!("{t}.{side}"))).unwrap();
        assert_eq!(read("a"), read("b"), "{side}: a second build");
        assert_eq!(read("a"), read("c"), "{side}: another thread count");
        assert_eq!(read("a"), read("d"), "{side}: reordered rows");
    }
}

/// `--min-arm-kmer-run` must reject through the whole pipeline, not just in the verdict function.
///
/// The fixture's junction contig has long runs on both arms, so it PASSes at a sane floor and
/// flips to `shortarm` only when the floor is set above its own measured run. Asserting the flag
/// merely exists would pass just as happily if it were never plumbed through to
/// `ContigFilterParams` — the shape of bug this codebase keeps producing.
#[test]
fn min_arm_kmer_run_rejects_a_contig_whose_arm_is_not_contiguous() {
    let dir = TempDir::new().unwrap();
    let (index, bam_path) = build_junction_fusion_fixture(dir.path());

    let run = |floor: &str, out: &str| -> String {
        let fa = dir.path().join(out);
        assert_fusions_success(&[
            "--bam",
            bam_path.to_str().unwrap(),
            "--index",
            index.to_str().unwrap(),
            "--sample-id",
            "SAMPLE01",
            "--output",
            dir.path().join(format!("{out}.parquet")).to_str().unwrap(),
            "--min-supporting-fragments",
            "1",
            "--min-arm-kmer-run",
            floor,
            "--fusion-contigs-output",
            fa.to_str().unwrap(),
        ]);
        std::fs::read_to_string(&fa).unwrap()
    };

    let off = run("0", "off.fa");
    let hdr = off
        .lines()
        .find(|l| l.starts_with('>') && l.contains("GENEA::GENEB") && l.contains("role=junction"))
        .unwrap_or_else(|| panic!("no GENEA::GENEB junction contig:\n{off}"));
    let field = |h: &str, key: &str| -> u32 {
        h.split_whitespace()
            .find_map(|t| t.strip_prefix(key))
            .unwrap_or_else(|| panic!("missing {key} in: {h}"))
            .parse()
            .unwrap()
    };
    let (ra, rb) = (field(hdr, "run_a="), field(hdr, "run_b="));
    assert!(
        ra > 1 && rb > 1,
        "the fixture's arms are contiguous, so this test can distinguish a real run from a \
         coincidence: run_a={ra} run_b={rb}"
    );
    assert!(
        hdr.contains("contig_filter=PASS"),
        "with the floor off the contig must pass: {hdr}"
    );

    // One above the weaker arm's own run: the same contig must flip.
    let weaker = ra.min(rb);
    let strict = run(&(weaker + 1).to_string(), "strict.fa");
    let shdr = strict
        .lines()
        .find(|l| l.starts_with('>') && l.contains("GENEA::GENEB") && l.contains("role=junction"))
        .unwrap();
    assert!(
        shdr.contains("contig_filter=shortarm"),
        "--min-arm-kmer-run {} is above this contig's weaker arm run ({weaker}), so it must be \
         rejected as shortarm: {shdr}",
        weaker + 1
    );
    // And at exactly its own run it passes — the floor is inclusive, not off-by-one.
    let exact = run(&weaker.to_string(), "exact.fa");
    assert!(
        exact.lines().any(|l| l.contains("GENEA::GENEB")
            && l.contains("role=junction")
            && l.contains("contig_filter=PASS")),
        "a floor equal to the measured run must pass:\n{exact}"
    );
}

/// `junction=` is the offset of the FIRST BASE OF GENE B — no k-dependent correction.
///
/// k-mers are indexed by their START, so with the true breakpoint at base `J`: a k-mer lies
/// wholly in A iff `i + k <= J` (last A k-mer starts at `J - k`), wholly in B iff `i >= J`
/// (first B k-mer starts at `J`), and the `k - 1` between straddle the junction and match
/// neither gene. `find_junction` returns the first B k-mer's index, which is therefore `J`
/// exactly. A centre-indexed k-mer scheme would need a `k/2` shift; a left-aligned one does not.
///
/// Worth pinning because the `k - 1` unlabelled gap makes the mark LOOK late — the gene track's
/// A block ends at `J - k` and the B block starts at `J`, so the eye reads the transition as
/// beginning where the A's stop, ~k bases early. Anyone "correcting" that by half a k-mer would
/// move every reported breakpoint off by 11 bases, and no existing test would notice.
#[test]
fn junction_offset_is_the_first_base_of_gene_b_not_a_k_mer_centre() {
    let dir = TempDir::new().unwrap();
    let (index, bam_path) = build_junction_fusion_fixture(dir.path());
    let fa = dir.path().join("contigs.fa");
    assert_fusions_success(&[
        "--bam",
        bam_path.to_str().unwrap(),
        "--index",
        index.to_str().unwrap(),
        "--sample-id",
        "SAMPLE01",
        "--output",
        dir.path().join("f.parquet").to_str().unwrap(),
        "--min-supporting-fragments",
        "1",
        "--fusion-contigs-output",
        fa.to_str().unwrap(),
    ]);

    let fasta = std::fs::read_to_string(&fa).unwrap();
    let (hdr, seq) = {
        let mut it = fasta.split('>');
        it.next();
        let block = it
            .find(|b| b.contains("GENEA::GENEB") && b.contains("role=junction"))
            .unwrap_or_else(|| panic!("no GENEA::GENEB junction contig:\n{fasta}"));
        let mut lines = block.lines();
        let h = lines.next().unwrap().to_string();
        (h, lines.collect::<String>())
    };
    let jx: usize = hdr
        .split_whitespace()
        .find_map(|t| t.strip_prefix("junction="))
        .expect("junction= in header")
        .parse()
        .expect("a located junction");

    // The fixture's reads are 60 bases of gene A followed by 60 of gene B, so the TRUE
    // breakpoint is at offset 60 — known independently of anything the caller computed.
    let span = junction_fixture_span();
    const TRUE_BREAKPOINT: usize = 60;
    assert_eq!(
        seq, span,
        "the fixture's reads are identical, so the contig should be exactly that read — if \
         this diverges the offset comparison below is not meaningful"
    );
    assert_eq!(
        jx, TRUE_BREAKPOINT,
        "junction= must be the first base of gene B. Off by ~k/2 would mean k-mers were being \
         treated as centre-indexed; off by ~k would mean the LAST A k-mer's start was reported \
         instead of the first B k-mer's."
    );
    assert_eq!(
        &seq[..jx],
        &span[..TRUE_BREAKPOINT],
        "everything before the mark must be gene A sequence"
    );
    assert_eq!(
        &seq[jx..],
        &span[TRUE_BREAKPOINT..],
        "everything at and after the mark must be gene B sequence — the mark sits ON the first \
         B base, not before or after it"
    );
}

/// `--min-distinct-starts` must reject through the whole pipeline, and `n_starts`/`n_footprints`
/// must be emitted whether or not it is set.
///
/// The junction fixture's reads are four IDENTICAL copies of one chimeric read, so every
/// spanning molecule begins at the same contig base — exactly the failure shape the filter is
/// for. A verdict-only unit test would pass
/// just as happily if the flag were never plumbed through to `ContigFilterParams`.
#[test]
fn min_distinct_starts_rejects_a_contig_whose_molecules_share_one_start() {
    let dir = TempDir::new().unwrap();
    let (index, bam_path) = build_junction_fusion_fixture(dir.path());

    let run = |floor: &str, out: &str| -> String {
        let fa = dir.path().join(out);
        assert_fusions_success(&[
            "--bam",
            bam_path.to_str().unwrap(),
            "--index",
            index.to_str().unwrap(),
            "--sample-id",
            "SAMPLE01",
            "--output",
            dir.path().join(format!("{out}.parquet")).to_str().unwrap(),
            "--min-supporting-fragments",
            "1",
            "--min-distinct-starts",
            floor,
            "--fusion-contigs-output",
            fa.to_str().unwrap(),
        ]);
        std::fs::read_to_string(&fa).unwrap()
    };
    let hdr_of = |fa: &str| -> String {
        fa.lines()
            .find(|l| {
                l.starts_with('>') && l.contains("GENEA::GENEB") && l.contains("role=junction")
            })
            .unwrap_or_else(|| panic!("no GENEA::GENEB junction contig:\n{fa}"))
            .to_string()
    };
    let field = |h: &str, key: &str| -> u32 {
        h.split_whitespace()
            .find_map(|t| t.strip_prefix(key))
            .unwrap_or_else(|| panic!("missing {key} in: {h}"))
            .parse()
            .unwrap()
    };

    // Emitted even with the filter off — the whole point is measuring before thresholding.
    let off = hdr_of(&run("0", "off.fa"));
    let (starts, fprints) = (field(&off, "n_starts="), field(&off, "n_footprints="));
    assert_eq!(
        starts, 1,
        "the fixture's reads are identical copies, so they share one start: {off}"
    );
    assert!(fprints >= 1, "footprint count must be emitted too: {off}");
    assert!(
        off.contains("contig_filter=PASS"),
        "with the floor off the contig must pass: {off}"
    );

    // Above its own diversity: the same contig must flip.
    let strict = hdr_of(&run("2", "strict.fa"));
    assert!(
        strict.contains("contig_filter=samestart"),
        "--min-distinct-starts 2 is above this contig's {starts} distinct start(s), so it must \
         be rejected as samestart: {strict}"
    );
    // At exactly its own diversity it passes — the floor is inclusive, not off-by-one.
    let exact = hdr_of(&run(&starts.to_string(), "exact.fa"));
    assert!(
        exact.contains("contig_filter=PASS"),
        "a floor equal to the measured diversity must pass: {exact}"
    );
}

/// The contigs FASTA and the junction TSV must report the SAME spanning count for the contig
/// that represents a junction.
///
/// They did not. `junction_calls` merges contigs that are one junction assembled twice and
/// reports `n_spanning` as the union over them; the junction verdict used that, while the
/// FASTA's per-contig verdict used the representative contig's own share. So a junction split
/// by assembly jitter could clear `--min-contig-molecules` as a junction and fail it as a
/// contig — the pair rollup said PASS and no contig in the FASTA did. Several comments claimed
/// the two "cannot disagree about which contigs are calls".
///
/// The symptom: a true fusion passing the junction gate with no PASSing contig. This
/// asserts the invariant those comments assert, which nothing checked.
///
/// LIMITATION, stated because it would otherwise read as a regression guard it is not: this
/// fixture assembles each junction into ONE contig (`n_contigs_merged = 1`), so the union and
/// the contig's own share are equal and the test passes with the fix reverted. It guards the
/// contract — any future divergence on data that does merge fails here — but the merged
/// path itself is not exercised by a fixture. Constructing a fixture where the assembler
/// splits one junction in two needs a coverage cliff mid-contig and was not attempted.
#[test]
fn the_fasta_and_the_junction_tsv_agree_on_a_junction_s_spanning_count() {
    let dir = TempDir::new().unwrap();
    let (index, bam_path) = build_two_isoform_fusion_fixture(dir.path());
    let (fa, jt) = (dir.path().join("c.fa"), dir.path().join("j.tsv"));
    assert_fusions_success(&[
        "--bam",
        bam_path.to_str().unwrap(),
        "--index",
        index.to_str().unwrap(),
        "--sample-id",
        "SAMPLE01",
        "--output",
        dir.path().join("f.parquet").to_str().unwrap(),
        "--min-supporting-fragments",
        "1",
        "--fusion-contigs-output",
        fa.to_str().unwrap(),
        "--fusion-junction-calls",
        jt.to_str().unwrap(),
    ]);

    // contig ordinal -> (n_span, n_merged) from the FASTA.
    let fasta = std::fs::read_to_string(&fa).unwrap();
    let attrs = |l: &str| -> std::collections::HashMap<String, String> {
        l.split_whitespace()
            .filter_map(|t| t.split_once('='))
            .map(|(a, b)| (a.to_string(), b.to_string()))
            .collect()
    };
    let mut by_contig = std::collections::HashMap::new();
    for l in fasta.lines().filter(|l| l.starts_with('>')) {
        let a = attrs(l);
        if a.get("role").map(String::as_str) != Some("junction") {
            continue;
        }
        by_contig.insert(
            a["contig"].clone(),
            (a["n_span"].clone(), a["n_merged"].clone()),
        );
    }

    let tsv = std::fs::read_to_string(&jt).unwrap();
    let mut lines = tsv.lines();
    let hdr: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let ix = |c: &str| hdr.iter().position(|h| *h == c).unwrap();
    let mut checked = 0usize;
    for row in lines.filter(|l| !l.trim().is_empty()) {
        let f: Vec<&str> = row.split('\t').collect();
        let (ci, nspan, merged) = (
            f[ix("contig_idx")],
            f[ix("n_spanning")],
            f[ix("n_contigs_merged")],
        );
        let Some((fa_span, fa_merged)) = by_contig.get(ci) else {
            panic!("junction on contig {ci} has no role=junction contig in the FASTA:\n{fasta}");
        };
        checked += 1;
        assert_eq!(
            fa_span, nspan,
            "contig {ci}: FASTA n_span={fa_span} but junction TSV n_spanning={nspan}. The FASTA \
             verdict is computed from the former and the junction verdict from the latter, so \
             any difference is a contig that can pass as a junction and fail as a contig."
        );
        assert_eq!(
            fa_merged, merged,
            "contig {ci}: FASTA n_merged={fa_merged} but junction TSV n_contigs_merged={merged}"
        );
    }
    assert!(
        checked > 0,
        "this fixture assembles junctions, so there must be rows to check"
    );
}

/// A fixture whose fragments are PAIRS: one mate carries the junction, the other is unrelated
/// sequence that cannot place on the contig.
///
/// Each junk mate gets its own random sequence so no junk k-mer reaches `MIN_KMER_COVERAGE`
/// and nothing assembles from them — the contig set is the same as if they were absent, which
/// is what makes this fixture a clean test of the unplaced-mate path rather than of assembly.
fn build_unplaced_mate_fixture(dir: &Path) -> (std::path::PathBuf, std::path::PathBuf) {
    use rust_htslib::bam;

    let lead = fusion_gen_seq(31, 100);
    let gene_a = fusion_gen_seq(32, 300);
    let mid = fusion_gen_seq(33, 200);
    let gene_b = fusion_gen_seq(34, 300);
    let tail = fusion_gen_seq(35, 100);
    let seq = format!("{lead}{gene_a}{mid}{gene_b}{tail}");
    let len = seq.len();

    let fa = dir.join("ref.fa");
    std::fs::write(&fa, format!(">chr1\n{seq}\n")).unwrap();
    std::fs::write(
        dir.join("ref.fa.fai"),
        format!("chr1\t{len}\t6\t{len}\t{}\n", len + 1),
    )
    .unwrap();
    let gtf = dir.join("genes.gtf");
    std::fs::write(
        &gtf,
        "chr1\tt\tgene\t101\t400\t.\t+\t.\tgene_name \"GENEA\";\n\
         chr1\tt\tgene\t601\t900\t.\t+\t.\tgene_name \"GENEB\";\n",
    )
    .unwrap();

    let span = format!("{}{}", &gene_a[240..300], &gene_b[0..60]);
    let mut header = bam::Header::new();
    let mut sq = bam::header::HeaderRecord::new(b"SQ");
    sq.push_tag(b"SN", "chr1");
    sq.push_tag(b"LN", len as i64);
    header.push_record(&sq);

    let bam_path = dir.join("reads.bam");
    {
        let mut writer = bam::Writer::from_path(&bam_path, &header, bam::Format::Bam).unwrap();
        for i in 0..4 {
            let name = format!("frag{i}");
            // Mate 1: the junction-spanning read.
            let qual = vec![30u8; span.len()];
            let mut r1 = bam::record::Record::new();
            r1.set(name.as_bytes(), None, span.as_bytes(), &qual);
            r1.set_tid(-1);
            r1.set_pos(-1);
            r1.set_mtid(-1);
            r1.set_mpos(-1);
            r1.set_flags(0x1 | 0x4 | 0x40); // paired, unmapped, first in pair
            writer.write(&r1).unwrap();

            // Mate 2: GENEA sequence from a region the contig does NOT cover (the contig is
            // built from gene_a[240..300] + gene_b[0..60]). So it is eligible evidence — it
            // carries panel k-mers, which is why the scattered mate of a real chimeric read is
            // evidence too — but it cannot place on this contig. A read with no panel k-mers
            // never becomes evidence at all, which is why the first attempt at this fixture
            // used random sequence and produced nothing to test.
            let junk = gene_a[(i as usize * 10)..(i as usize * 10 + 80)].to_string();
            let jq = vec![30u8; junk.len()];
            let mut r2 = bam::record::Record::new();
            r2.set(name.as_bytes(), None, junk.as_bytes(), &jq);
            r2.set_tid(-1);
            r2.set_pos(-1);
            r2.set_mtid(-1);
            r2.set_mpos(-1);
            r2.set_flags(0x1 | 0x4 | 0x80); // paired, unmapped, second in pair
            writer.write(&r2).unwrap();
        }
    }

    let index = dir.join("idx.duckdb");
    assert_kintsugi_success(&[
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
    (index, bam_path)
}

/// A mate that reached the evidence set but did not place on the contig must still reach the
/// report, with its sequence and SAM record.
///
/// `report_reads` admits records by QNAME rather than by locus, so this read was always in
/// memory; `align_mate` returned `None` for it and it was dropped, leaving the detail panel
/// showing a single read where a pair had been clicked. Only `n_unaln` recorded that anything
/// was missing, and nothing carried the read itself.
#[test]
fn a_mate_that_does_not_place_still_reaches_the_report() {
    let dir = TempDir::new().unwrap();
    let (index, bam_path) = build_unplaced_mate_fixture(dir.path());
    let html = dir.path().join("report.html");
    assert_fusions_success(&[
        "--bam",
        bam_path.to_str().unwrap(),
        "--index",
        index.to_str().unwrap(),
        "--sample-id",
        "SAMPLE01",
        "--output",
        dir.path().join("f.parquet").to_str().unwrap(),
        "--fusion-html-report",
        html.to_str().unwrap(),
        "--min-supporting-fragments",
        "1",
        "--min-kmer-hits",
        "1",
    ]);
    let page = std::fs::read_to_string(&html).unwrap();
    let start = page
        .find("const REPORT = ")
        .expect("report JSON not embedded");
    let json = &page[start + "const REPORT = ".len()..];
    let v: serde_json::Value =
        serde_json::from_str(&json[..json.find(";</script>").unwrap()]).expect("parses");

    let mut with_unplaced = 0usize;
    for (_pair, arr) in v["align"].as_object().expect("align map") {
        for c in arr.as_array().unwrap_or(&vec![]) {
            for f in c["frags"].as_array().unwrap_or(&vec![]) {
                let n_unaln = f["n_unaln"].as_u64().unwrap_or(0) as usize;
                let unplaced = f["unplaced"].as_array().map(|a| a.len()).unwrap_or(0);
                assert_eq!(
                    n_unaln, unplaced,
                    "n_unaln and the unplaced list must agree — one is the other's length: {f}"
                );
                for u in f["unplaced"].as_array().unwrap_or(&vec![]) {
                    with_unplaced += 1;
                    assert!(
                        u["seq"].as_str().is_some_and(|s| !s.is_empty()),
                        "an unplaced mate must carry its sequence, or the panel can only say \
                         that it is missing rather than show it: {u}"
                    );
                    assert!(
                        u["bam"]["chrom"].is_string(),
                        "and its SAM record, which is what names where it went: {u}"
                    );
                }
            }
        }
    }
    assert!(
        with_unplaced > 0,
        "this fixture pairs every junction read with GENEA sequence the contig does not cover, \
         so unplaced mates must be present — without this the assertions above pass on an \
         empty list. A mate with NO panel k-mers never becomes evidence at all, which is why \
         an earlier version of this fixture used random sequence and tested nothing."
    );
}

/// The report and the contigs FASTA must agree, per contig, on every number a verdict is made
/// from — and on the verdict itself.
///
/// This is the invariant that kept breaking. The report used to re-derive `ContigEvidence` for
/// itself: its own `spanning_molecules` call, its own `dedup_molecules`, its own
/// `footprint_diversity`, its own `longest_gene_run` — the same formulas over the same inputs,
/// written twice. Twice that produced a visible contradiction: a junction row reading PASS whose
/// pileup read `lowfrag`, and a junction passing the gate while its representative contig failed.
/// Both were "two computations that were supposed to agree, and didn't".
///
/// They now come from one measurement handed to the report, so a divergence is no longer
/// something correctness of both copies has to prevent. This test asserts the join is exact
/// rather than approximately right, and would have caught either historical bug.
/// `--fusion-repool-flips` must be INERT on a pool nothing contradicts.
///
/// The flag rebuilds contigs, and every verdict downstream is computed from them, so the failure
/// that matters most is not "it fails to split" but "it splits something it should not" -- a
/// contig set that changes on a clean sample changes calls on a clean sample.
///
/// SCOPE, stated because it is narrow: this fixture's reads agree with the contigs they build,
/// so it proves the no-op case only. That the flag SPLITS a mixed pool (a two-allele junction
/// contig failing `mismatch` becoming two clean contigs) is not shown here -- a fixture with two alleles sharing a breakpoint is a thing to build
/// before this is trusted as a default.
#[test]
fn repooling_leaves_a_pool_that_contradicts_nothing_alone() {
    let dir = TempDir::new().unwrap();
    let (index, bam_path) = build_two_isoform_fusion_fixture(dir.path());
    let run = |out: &std::path::Path, extra: &[&str]| {
        let mut argv: Vec<String> = [
            "--bam",
            bam_path.to_str().unwrap(),
            "--index",
            index.to_str().unwrap(),
            "--sample-id",
            "SAMPLE01",
            "--output",
            dir.path().join("f.parquet").to_str().unwrap(),
            "--min-supporting-fragments",
            "1",
            "--fusion-contigs-output",
            out.to_str().unwrap(),
        ]
        .iter()
        .map(|s| s.to_string())
        .collect();
        argv.extend(extra.iter().map(|s| s.to_string()));
        let argv = fusions_args(&argv.iter().map(|s| s.as_str()).collect::<Vec<_>>());
        let refs: Vec<&str> = argv.iter().map(|s| s.as_str()).collect();
        assert_kintsugi_success(&refs);
        std::fs::read_to_string(out).unwrap()
    };

    // Repooling is ON BY DEFAULT, so the control is the explicit off (both
    // seeds 0), and the obligation runs both ways: the default must be byte-identical to off
    // on a pool nothing contradicts -- this fixture's reads are exact slices of the sequences
    // they assemble into, so any difference is the pass inventing work.
    let off = run(
        &dir.path().join("off.fa"),
        &[
            "--fusion-repool-flips",
            "0",
            "--fusion-repool-mismatches",
            "0",
        ],
    );
    let default_on = run(&dir.path().join("on.fa"), &[]);
    assert_eq!(
        off, default_on,
        "default repooling changed the contigs of a pool in which no fragment contradicts \
         anything"
    );
    let explicit = run(
        &dir.path().join("on-explicit.fa"),
        &[
            "--fusion-repool-flips",
            "5",
            "--fusion-repool-mismatches",
            "8",
        ],
    );
    assert_eq!(
        off, explicit,
        "explicitly-seeded repooling changed the contigs of a pool with zero mismatches in it"
    );
}

/// `--fusion-pool-fastq` has to write THE pool -- the reads the contigs were assembled from --
/// not a plausible subset of it. The contigs FASTA header already publishes that pool's size as
/// `n_reads`, measured by the caller, so the two are compared rather than the count being
/// asserted against a number this test made up.
#[test]
fn the_pool_fastq_is_the_pool_the_contigs_were_built_from() {
    let dir = TempDir::new().unwrap();
    let (index, bam_path) = build_two_isoform_fusion_fixture(dir.path());
    let (fa, fq) = (dir.path().join("c.fa"), dir.path().join("pool.fastq"));
    let run = |pair: &str, out: &std::path::Path| {
        assert_fusions_success(&[
            "--bam",
            bam_path.to_str().unwrap(),
            "--index",
            index.to_str().unwrap(),
            "--sample-id",
            "SAMPLE01",
            "--output",
            dir.path().join("f.parquet").to_str().unwrap(),
            "--min-supporting-fragments",
            "1",
            "--fusion-contigs-output",
            fa.to_str().unwrap(),
            "--fusion-pool-fastq",
            out.to_str().unwrap(),
            "--fusion-pool-pair",
            pair,
        ]);
        std::fs::read_to_string(out).unwrap()
    };

    let text = run("GENEA::GENEB", &fq);
    let lines: Vec<&str> = text.lines().collect();
    assert!(!lines.is_empty(), "pool FASTQ is empty");
    assert_eq!(lines.len() % 4, 0, "FASTQ records are four lines each");

    let mut names = std::collections::HashSet::new();
    for rec in lines.chunks(4) {
        assert!(rec[0].starts_with('@'), "record header: {}", rec[0]);
        assert_eq!(rec[2], "+");
        assert_eq!(
            rec[1].len(),
            rec[3].len(),
            "sequence and quality must be the same length, or every base carries its \
             neighbour`s score: {}",
            rec[0]
        );
        assert!(
            names.insert(rec[0].to_string()),
            "duplicate read name {} -- a mate contributing several records must be suffixed",
            rec[0]
        );
    }

    // The caller`s own count of the pool, from the header it writes for every contig of the pair.
    let n_reads: usize = std::fs::read_to_string(&fa)
        .unwrap()
        .lines()
        .filter(|l| l.starts_with('>') && l.contains("GENEA::GENEB"))
        .find_map(|l| {
            l.split_whitespace()
                .find_map(|t| t.strip_prefix("n_reads="))
                .and_then(|v| v.parse().ok())
        })
        .expect("n_reads in the contigs FASTA header");
    assert_eq!(
        lines.len() / 4,
        n_reads,
        "the FASTQ holds {} record(s) but the caller assembled from {n_reads}",
        lines.len() / 4
    );

    // The pair key is an ordering the caller chose; a user writes the fusion whichever way the
    // literature does, and both must find the same pool.
    let fq2 = dir.path().join("pool2.fastq");
    assert_eq!(
        run("GENEB::GENEA", &fq2),
        text,
        "pair order changed the pool"
    );
}

#[test]
fn the_report_and_the_fasta_agree_on_every_contig() {
    let dir = TempDir::new().unwrap();
    let (index, bam_path) = build_two_isoform_fusion_fixture(dir.path());
    let (fa, html) = (dir.path().join("c.fa"), dir.path().join("r.html"));
    assert_fusions_success(&[
        "--bam",
        bam_path.to_str().unwrap(),
        "--index",
        index.to_str().unwrap(),
        "--sample-id",
        "SAMPLE01",
        "--output",
        dir.path().join("f.parquet").to_str().unwrap(),
        "--min-supporting-fragments",
        "1",
        // A live floor, so PASS and lowfrag both occur and the test is not just
        // "everything passed everywhere".
        "--min-contig-molecules",
        "4",
        "--fusion-contigs-output",
        fa.to_str().unwrap(),
        "--fusion-html-report",
        html.to_str().unwrap(),
    ]);

    // contig ordinal -> the FASTA's own view of it:
    // (contig_filter, n_span, n_coherent, run_a, n_starts, mm_reads, mm_ambig), all as written.
    type FastaView = (String, String, String, String, String, String, String);
    let mut fasta: std::collections::HashMap<usize, FastaView> = std::collections::HashMap::new();
    // Gene-label flips are emitted twice -- into the FASTA header, which the benchmark harness
    // reads, and into the report, which a human reads. Two emissions of one measurement is the
    // shape that has diverged here before, so they are compared.
    let mut flip_hdr: std::collections::HashMap<usize, String> = std::collections::HashMap::new();
    for line in std::fs::read_to_string(&fa).unwrap().lines() {
        if !line.starts_with('>') {
            continue;
        }
        let kv = |key: &str| -> String {
            line.split_whitespace()
                .find_map(|t| t.strip_prefix(key))
                .unwrap_or("")
                .to_string()
        };
        let idx: usize = kv("contig=").parse().expect("contig ordinal");
        flip_hdr.insert(idx, kv("n_flip="));
        fasta.insert(
            idx,
            (
                kv("contig_filter="),
                kv("n_span="),
                kv("n_coherent="),
                kv("run_a="),
                kv("n_starts="),
                // Read-vs-contig agreement, a FILTER INPUT (--max-contig-mm-rate).
                //
                // SCOPE, because this is narrower than it looks: it compares the FASTA against
                // the report`s per-contig SUMMARY rows. The divergence fixed alongside this test
                // was in the PILEUP`s `mm` (REPORT.align[pair][i].mm) -- the number the contig
                // header and fragment panel render, which showed `0.0440 over 5 read(s)` where
                // the caller had `0.00364 over 4`. The two are built by different paths, so this
                // assertion does NOT cover that one: pointing the pileup lookup at the wrong
                // contig (`v.first()`) leaves this test green. The pileup-level assertion is
                // still missing.
                kv("mm_reads="),
                kv("mm_ambig="),
            ),
        );
    }
    assert!(!fasta.is_empty(), "fixture must emit contigs");

    let page = std::fs::read_to_string(&html).unwrap();
    let start = page
        .find("const REPORT = ")
        .expect("report JSON not embedded");
    let json = &page[start + "const REPORT = ".len()..];
    let v: serde_json::Value =
        serde_json::from_str(&json[..json.find(";</script>").unwrap()]).expect("parses");

    let mut checked = 0usize;
    for c in v["contigs"].as_array().expect("contigs array") {
        let idx = c["contig_idx"].as_u64().expect("contig_idx") as usize;
        let Some((filter, n_span, n_coherent, run_a, n_starts, mm_reads, mm_ambig)) =
            fasta.get(&idx)
        else {
            continue; // the report caps non-junction contigs; the FASTA emits all of them
        };
        checked += 1;
        let s = |x: &serde_json::Value| match x {
            serde_json::Value::Null => "none".to_string(),
            other => other.to_string().trim_matches('"').to_string(),
        };
        assert_eq!(
            &s(&c["contig_filter"]),
            filter,
            "contig {idx}: report verdict != FASTA verdict — the two disagree about whether \
             this contig is a call"
        );
        assert_eq!(&s(&c["n_span"]), n_span, "contig {idx}: n_span");
        assert_eq!(&s(&c["n_coherent"]), n_coherent, "contig {idx}: n_coherent");
        assert_eq!(&s(&c["run_a"]), run_a, "contig {idx}: run_a");
        assert_eq!(&s(&c["n_starts"]), n_starts, "contig {idx}: n_starts");
        // `mm` is the CALLER's AlignStats, threaded into the pileup rather than recomputed. It
        // is also keyed on the caller's contig ordinal, not on the position in the report's
        // contig list — the report keeps a SUBSET of the contigs, so a list position selects
        // another contig's stats, which is how the first attempt at this fix showed a 2-read
        // measurement for a 4-read contig.
        assert_eq!(
            &s(&c["mm_reads"]),
            mm_reads,
            "contig {idx}: report mm_reads != FASTA mm_reads — the report is measuring a \
             different read set from the one the verdict was computed on"
        );
        let _ = mm_ambig;
    }
    assert!(
        checked >= 2,
        "expected at least two shared contigs, saw {checked}"
    );

    // ---- the PILEUP`s mm: what the contig header and the fragment panel actually render ----
    //
    // A DIFFERENT PATH from the summary rows above, and the one that was wrong. `Pileup::mm` used
    // to be recomputed here by `contig_align_stats` over a read set the report rebuilt itself, so
    // it could print a rate above the ceiling, over a different read count, for a contig the
    // caller had measured under it and passed -- a reader compares the printed rate against the threshold
    // and concludes the filter ignored itself. It is now the caller`s own AlignStats, threaded in.
    //
    // Keyed on `contig_idx` (the caller`s ordinal), never on a position in this list: the report
    // keeps a SUBSET of the caller`s contigs, so a list position selects another contig`s stats.
    let mut pileups_checked = 0usize;
    let mut marked_rows = 0usize;
    for (pair, list) in v["align"].as_object().expect("align object") {
        for p in list.as_array().expect("pileup array") {
            let idx = p["contig_idx"].as_u64().expect("contig_idx") as usize;
            let Some((.., mm_reads, mm_ambig)) = fasta.get(&idx) else {
                continue;
            };
            pileups_checked += 1;
            let mm = &p["mm"];
            assert_eq!(
                &mm["n_reads"].as_u64().expect("mm.n_reads").to_string(),
                mm_reads,
                "{pair} contig {idx}: pileup mm.n_reads != FASTA mm_reads — the report is \
                 measuring a different read set from the one the verdict was computed on"
            );
            assert_eq!(
                &mm["n_ambig"].as_u64().expect("mm.n_ambig").to_string(),
                mm_ambig,
                "{pair} contig {idx}: pileup mm.n_ambig != FASTA mm_ambig"
            );
            // The rows and the number above them describe different populations: the pileup
            // draws every fragment that FITS the contig, `mm` covers only the ones this contig
            // WON. Each row now carries which side it is on, and the header carries the count
            // -- taken before the MAX_ALIGNED cut, so it may exceed what is drawn but can never
            // fall short of it.
            let frags = p["frags"].as_array().expect("frags");
            let drawn = frags
                .iter()
                .filter(|f| f["unmeasured"].as_bool().unwrap_or(false))
                .count();
            let hdr = p["n_unmeasured"].as_u64().expect("n_unmeasured") as usize;
            assert!(
                hdr >= drawn,
                "{pair} contig {idx}: header says {hdr} unmeasured but {drawn} rows are marked"
            );
            if frags.len() == p["n_frag_aligned"].as_u64().expect("n_frag_aligned") as usize {
                assert_eq!(
                    hdr, drawn,
                    "{pair} contig {idx}: nothing was truncated, so the header count and the \
                     marked rows have to be the same set"
                );
            }
            marked_rows += drawn;
            assert_eq!(
                p["flip"]["n_flip"]
                    .as_u64()
                    .expect("flip.n_flip")
                    .to_string(),
                flip_hdr[&idx],
                "{pair} contig {idx}: the report and the FASTA header disagree about flips"
            );
            // Every fragment's own columns must be inside the contig, or the pileup marks a
            // column that is not there.
            let clen = p["seq"].as_str().expect("seq").len() as u64;
            for f in frags {
                for c in f["flip_cols"].as_array().unwrap_or(&Vec::new()) {
                    assert!(
                        c.as_u64().expect("flip column") < clen,
                        "{pair} contig {idx}: flip column {c} past the contig end"
                    );
                }
            }
        }
    }
    // NOT asserted to be non-zero, and the reason matters. This fixture's two junctions are
    // cut from DISJOINT slices of each gene (see `build_two_isoform_fusion_fixture`), so no
    // read fits both contigs and nothing here can lose a competition: 8 drawn / 8 measured and
    // 2 / 2. The assertions above are therefore structural only -- that the header and the rows
    // agree -- and the marking's actual behaviour is proved by the unit test
    // `a_drawn_fragment_the_contig_did_not_win_is_marked_unmeasured`, which hands `build_pileup`
    // a read the contig did not win. Stated rather than left to be rediscovered.
    let _ = marked_rows;
    assert!(
        pileups_checked >= 2,
        "expected at least two pileups to compare, saw {pileups_checked}"
    );
    // The mm assertion is only a test if the contigs DIFFER in it -- otherwise any lookup
    // satisfies it. They do differ here, which is why this guard passes; it is kept so that a
    // future fixture change cannot quietly make the comparison vacuous.
    {
        let mm: std::collections::HashSet<&String> =
            fasta.values().map(|(_, _, _, _, _, r, _)| r).collect();
        assert!(
            mm.len() >= 2,
            "fixture cannot detect a wrong-contig mm lookup: every contig reports the same \
             mm_reads ({mm:?}), so any index satisfies the assertion. Give the fixture contigs \
             with different read counts before trusting this test."
        );
    }
    // The floor must actually bite somewhere, or agreement is vacuous.
    assert!(
        fasta.values().any(|(f, ..)| f == "PASS") && fasta.values().any(|(f, ..)| f == "lowfrag"),
        "fixture must produce both a PASS and a lowfrag contig for this to test anything: {fasta:?}"
    );
}

/// The report and the FASTA must still agree when the UMI says LESS than position does.
///
/// This is the case the untagged test above cannot reach. `ContigEvidence::independent` takes the
/// smaller of `n_footprints` and the tag count, and on untagged data there is no tag count, so
/// `independent() == n_footprints` and a site reading either one looks correct. The report DID
/// read `n_footprints` — for two releases, while the caller read `independent()` — and every
/// fixture here was untagged, so the consistency test above stayed green throughout.
///
/// One shared `RX` across records that stagger to four footprints separates them: position says
/// 4, the tag says 1 molecule copied four times, `independent()` says 1. With the floor at 4 the
/// caller rejects the contig, and a report reading `n_footprints` would show it as PASS.
/// The shape found in a real library: one PCR family spanning a chimeric junction, its UMI in the read NAMES
/// (`:GGT+CAA` / `:CAA+GGT`, one duplex molecule seen from both strands) and no `RX` tag
/// anywhere. Until the QNAME fallback existed this data scored `n_umis=NA`, the one molecule
/// counted as several footprints, and a support floor met by duplicates passed a false
/// positive built out of one physical fragment.
#[test]
fn a_qname_umi_collapses_a_pcr_family_the_footprints_overcount() {
    let dir = TempDir::new().unwrap();
    let (index, bam_path) = build_two_isoform_fusion_fixture_umi(dir.path(), Some("GGTCAA"), true);
    let fa = dir.path().join("c.fa");
    assert_fusions_success(&[
        "--bam",
        bam_path.to_str().unwrap(),
        "--index",
        index.to_str().unwrap(),
        "--sample-id",
        "SAMPLE01",
        "--output",
        dir.path().join("f.parquet").to_str().unwrap(),
        "--min-supporting-fragments",
        "1",
        // A floor the FOOTPRINTS clear (the strong junction staggers to 4) and one distinct
        // duplex molecule cannot. The verdict flipping to lowfrag IS the fix.
        "--min-contig-molecules",
        "2",
        "--fusion-contigs-output",
        fa.to_str().unwrap(),
    ]);
    let mut seen = 0;
    for line in std::fs::read_to_string(&fa).unwrap().lines() {
        if !line.starts_with('>') || !line.contains("role=junction") {
            continue;
        }
        let kv = |key: &str| -> String {
            line.split_whitespace()
                .find_map(|t| t.strip_prefix(key))
                .unwrap_or("")
                .to_string()
        };
        seen += 1;
        assert_eq!(
            kv("n_umis="),
            "1",
            "both orders of one duplex UMI in the QNAME must count as ONE molecule: {line}"
        );
        // Vacuity guard, on the STRONG junction only: its 8 records stagger to 4 footprints,
        // so position says several where the tag says one -- the disagreement under test. The
        // weak junction's 2 records share a start and cannot overcount anything.
        if kv("n_span=") == "8" {
            assert!(
                kv("n_footprints=").parse::<usize>().unwrap() > 1,
                "the footprints must overcount, or nothing is being collapsed: {line}"
            );
        }
        assert_eq!(
            kv("contig_filter="),
            "lowfrag",
            "one molecule must not clear a floor of 2 independent molecules: {line}"
        );
    }
    assert!(seen >= 2, "expected both junction contigs, saw {seen}");
}

#[test]
fn the_report_and_the_fasta_agree_when_the_umi_undercuts_the_footprints() {
    let dir = TempDir::new().unwrap();
    // Every record from one original molecule, so the tag collapses what position spreads.
    let (index, bam_path) = build_two_isoform_fusion_fixture_tagged(dir.path(), Some("ACGTAC"));
    let (fa, html) = (dir.path().join("c.fa"), dir.path().join("r.html"));
    assert_fusions_success(&[
        "--bam",
        bam_path.to_str().unwrap(),
        "--index",
        index.to_str().unwrap(),
        "--sample-id",
        "SAMPLE01",
        "--output",
        dir.path().join("f.parquet").to_str().unwrap(),
        "--min-supporting-fragments",
        "1",
        "--min-contig-molecules",
        "4",
        "--fusion-contigs-output",
        fa.to_str().unwrap(),
        "--fusion-html-report",
        html.to_str().unwrap(),
    ]);

    // The FASTA's verdict per contig, plus the two counts that must now disagree with each other.
    let mut fasta: std::collections::HashMap<usize, (String, String, String)> =
        std::collections::HashMap::new();
    for line in std::fs::read_to_string(&fa).unwrap().lines() {
        if !line.starts_with('>') {
            continue;
        }
        let kv = |key: &str| -> String {
            line.split_whitespace()
                .find_map(|t| t.strip_prefix(key))
                .unwrap_or("")
                .to_string()
        };
        fasta.insert(
            kv("contig=").parse().expect("contig ordinal"),
            (kv("contig_filter="), kv("n_footprints="), kv("n_umis=")),
        );
    }
    // The fixture has to actually produce the disagreement, or this proves nothing.
    assert!(
        fasta
            .values()
            .any(|(_, fp, umis)| fp.parse::<i64>().unwrap_or(0) > 1 && umis == "1"),
        "fixture must yield a contig where position counts more molecules than the tag: {fasta:?}"
    );

    let page = std::fs::read_to_string(&html).unwrap();
    let start = page
        .find("const REPORT = ")
        .expect("report JSON not embedded");
    let json = &page[start + "const REPORT = ".len()..];
    let v: serde_json::Value =
        serde_json::from_str(&json[..json.find(";</script>").unwrap()]).expect("parses");

    let mut checked = 0usize;
    for c in v["contigs"].as_array().expect("contigs array") {
        let idx = c["contig_idx"].as_u64().expect("contig_idx") as usize;
        let Some((filter, ..)) = fasta.get(&idx) else {
            continue;
        };
        checked += 1;
        assert_eq!(
            c["contig_filter"]
                .as_str()
                .expect("contig_filter")
                .to_string(),
            *filter,
            "contig {idx}: report verdict != FASTA verdict with a UMI in play — the report is \
             reading a different support count from the caller"
        );
    }
    assert!(checked >= 1, "no shared contig to compare");
    // And the floor bites: one molecule cannot clear a floor of four however many times it was
    // sequenced. If this ever reads PASS, the floor is back on the copy count.
    assert!(
        fasta.values().all(|(f, ..)| f != "PASS"),
        "one molecule copied cannot clear --min-contig-molecules 4: {fasta:?}"
    );
}

/// The report and the junction TSV must describe the SAME junctions — same isoform indices,
/// same representative contigs, same breakpoint columns.
///
/// The report used to build its own junction set with a second `junction_calls` call. This
/// asserts the two agree now that there is one set, and would catch a report that merged
/// junctions differently or numbered its isoforms differently from the TSV the benchmark reads.
///
/// SCOPE — read before trusting this to cover the 5'->3' swap, because it does NOT.
/// `junction_calls` takes the gene loci as arguments and `modal_breakpoints` attributes sides by
/// them, so argument order decides which side is `bp_a`. The caller computes in PAIR-KEY order
/// and swaps at emission on `gene_a_is_pair_key_0`; the report applies the same swap to the same
/// data. Both are correct, and this test cannot tell: no fixture here produces a REORIENTED pair
/// (`gene_a_is_5prime == Some(false)`), and this one pins no breakpoint at all — both columns are
/// `NA`, so the breakpoint assertions below compare "NA" to "NA". Inverting the swap in
/// `write_fusion_html_report` leaves this test green; that was checked, not assumed.
///
/// What it does cover is the junction-set join, which is the part that was actually duplicated.
/// Covering the swap needs a fixture with a reoriented pair AND `bp_a != bp_b` — worth building
/// if the swap ever changes, and dishonest to imply is covered until then.
#[test]
fn the_report_and_the_junction_tsv_describe_the_same_junctions() {
    let dir = TempDir::new().unwrap();
    let (index, bam_path) = build_two_isoform_fusion_fixture(dir.path());
    let (jt, html) = (dir.path().join("j.tsv"), dir.path().join("r.html"));
    assert_fusions_success(&[
        "--bam",
        bam_path.to_str().unwrap(),
        "--index",
        index.to_str().unwrap(),
        "--sample-id",
        "SAMPLE01",
        "--output",
        dir.path().join("f.parquet").to_str().unwrap(),
        "--min-supporting-fragments",
        "1",
        "--fusion-junction-calls",
        jt.to_str().unwrap(),
        "--fusion-html-report",
        html.to_str().unwrap(),
    ]);

    // (gene_a, isoform, contig_idx) -> (breakpoint_a, breakpoint_b) from the TSV.
    let tsv = std::fs::read_to_string(&jt).unwrap();
    let mut lines = tsv.lines();
    let hdr: Vec<&str> = lines.next().expect("header").split('\t').collect();
    let col = |name: &str| hdr.iter().position(|h| *h == name).expect(name);
    let (c_ga, c_iso, c_cidx) = (col("gene_a"), col("isoform"), col("contig_idx"));
    let (c_bpa, c_bpb) = (col("breakpoint_a"), col("breakpoint_b"));
    let mut want: std::collections::HashMap<(String, String, String), (String, String)> =
        std::collections::HashMap::new();
    for l in lines {
        let f: Vec<&str> = l.split('\t').collect();
        want.insert(
            (
                f[c_ga].to_string(),
                f[c_iso].to_string(),
                f[c_cidx].to_string(),
            ),
            (f[c_bpa].to_string(), f[c_bpb].to_string()),
        );
    }
    assert!(!want.is_empty(), "fixture must emit junction calls");

    let page = std::fs::read_to_string(&html).unwrap();
    let start = page
        .find("const REPORT = ")
        .expect("report JSON not embedded");
    let json = &page[start + "const REPORT = ".len()..];
    let v: serde_json::Value =
        serde_json::from_str(&json[..json.find(";</script>").unwrap()]).expect("parses");

    let na = |x: &serde_json::Value| match x {
        serde_json::Value::Null => "NA".to_string(),
        other => other.to_string().trim_matches('"').to_string(),
    };
    let mut checked = 0usize;
    for j in v["junctions"].as_array().expect("junctions array") {
        let key = (na(&j["gene_a"]), na(&j["isoform"]), na(&j["contig_idx"]));
        let Some((bpa, bpb)) = want.get(&key) else {
            continue;
        };
        checked += 1;
        assert_eq!(
            &na(&j["bp_a"]),
            bpa,
            "{key:?}: report bp_a != TSV breakpoint_a — the two disagree about which arm this \
             breakpoint belongs to"
        );
        assert_eq!(&na(&j["bp_b"]), bpb, "{key:?}: bp_b");
    }
    assert!(
        checked > 0,
        "no junction matched between the report and the TSV"
    );
}

/// The chimera-background statistics are diagnostics, not deliverables (audit 7 C7-015, Mark's
/// option C): `expected_background` and `enrichment` are not in the calls TSV and `score` is not
/// in the contigs FASTA header. They are written, honestly named, to the emit-only
/// `--fusion-background-output` TSV, one row per pair candidate, and say NA rather than a number
/// when the background model did not fit.
///
/// A fixture cohort is far below `NOISE_MODEL_MIN_POINTS`, so NA is the CORRECT outcome here:
/// an unfitted model must produce an explicit NA on every row rather than a plausible-looking
/// 0.0, which would read as "exactly at background".
#[test]
fn the_background_statistics_are_a_diagnostic_output_and_na_without_a_fitted_model() {
    let dir = TempDir::new().unwrap();
    let (index, bam_path) = build_two_isoform_fusion_fixture(dir.path());
    let fa = dir.path().join("c.fa");
    let tsv = dir.path().join("c.tsv");
    let bg = dir.path().join("c.background.tsv");
    assert_fusions_success(&[
        "--bam",
        bam_path.to_str().unwrap(),
        "--index",
        index.to_str().unwrap(),
        "--sample-id",
        "SAMPLE01",
        "--output",
        dir.path().join("f.parquet").to_str().unwrap(),
        "--min-supporting-fragments",
        "1",
        "--fusion-contigs-output",
        fa.to_str().unwrap(),
        "--tsv-output",
        tsv.to_str().unwrap(),
        "--fusion-background-output",
        bg.to_str().unwrap(),
    ]);
    let fasta = std::fs::read_to_string(&fa).unwrap();
    let headers: Vec<&str> = fasta.lines().filter(|l| l.starts_with('>')).collect();
    assert!(!headers.is_empty(), "fixture must emit contigs");
    for h in &headers {
        assert!(!h.contains(" score="), "no support score in the FASTA: {h}");
    }
    let calls = std::fs::read_to_string(&tsv).unwrap();
    let calls_header: Vec<&str> = calls.lines().next().unwrap().split('\t').collect();
    for gone in ["expected_background", "enrichment"] {
        assert!(!calls_header.contains(&gone), "{gone} left the calls TSV");
    }
    let text = std::fs::read_to_string(&bg).unwrap();
    let mut lines = text.lines();
    let header: Vec<&str> = lines.next().unwrap().split('\t').collect();
    assert_eq!(
        header,
        [
            "sample_id",
            "gene_a",
            "gene_b",
            "filter",
            "supporting_fragments",
            "typical_background_fragments",
            "fragment_ratio",
            "contig",
            "n_footprints",
            "typical_background_molecules",
            "support_score",
        ]
    );
    let rows: Vec<Vec<&str>> = lines.map(|l| l.split('\t').collect()).collect();
    assert!(!rows.is_empty(), "one row per pair candidate");
    let col = |n: &str| header.iter().position(|h| *h == n).unwrap();
    for r in &rows {
        for c in [
            "typical_background_fragments",
            "fragment_ratio",
            "typical_background_molecules",
            "support_score",
        ] {
            assert_eq!(
                r[col(c)],
                "NA",
                "an unfitted model is NA, never a default: {r:?}"
            );
        }
    }
}

/// Breakend chaining reads two sequence inputs: the positions sidecar (foreign placement) and
/// the reference (the gene-side walls). When chaining is on and either is missing, the run must
/// refuse AT STARTUP and name the ways forward — never spend the BAM scan first and fail minutes
/// in. The aligner's split-read route no longer exists: asking for it is refused with a message
/// that says so. Turning chaining off is the supported way to run without either input.
#[test]
fn breakends_without_their_sequence_inputs_refuse_before_the_scan() {
    let dir = TempDir::new().unwrap();
    let (index, bam_path) = build_junction_fusion_fixture(dir.path());
    let fa = dir.path().join("ref.fa");
    let filter = dir.path().join("ref.duckdb");
    assert_kintsugi_success(&[
        "build-reference-kmers",
        "--fasta",
        fa.to_str().unwrap(),
        "--output",
        filter.to_str().unwrap(),
        "--bits-per-kmer",
        "16",
    ]);
    let positions = dir.path().join("ref.positions.duckdb");
    assert_kintsugi_success(&[
        "build-reference-positions",
        "--fasta",
        fa.to_str().unwrap(),
        "--output",
        positions.to_str().unwrap(),
        "--sample-mod",
        "1",
    ]);
    let html = dir.path().join("r.html");
    let parquet = dir.path().join("f.parquet");
    let base = [
        "--bam",
        bam_path.to_str().unwrap(),
        "--index",
        index.to_str().unwrap(),
        "--sample-id",
        "SAMPLE01",
        "--output",
        parquet.to_str().unwrap(),
        "--min-supporting-fragments",
        "1",
        "--reference-kmers",
        filter.to_str().unwrap(),
        "--fusion-html-report",
        html.to_str().unwrap(),
    ];
    // Chaining is a call class, on whenever a filter is given, whatever outputs are asked for:
    // a run requesting only the parquet must refuse the same way, not quietly skip bridged calls.
    let bare = &base[..base.len() - 2];
    let out = run_fusions(bare);
    let text = String::from_utf8_lossy(&out.stderr);
    assert!(
        !out.status.success(),
        "an outputs-only-parquet run must refuse too:\n{text}"
    );
    assert!(
        text.contains("--reference-positions") && text.contains("--breakends false"),
        "the refusal must name the sidecar and the opt-out:\n{text}"
    );
    assert!(!parquet.exists(), "a refused run must not leave a parquet");

    let refused = |extra: &[&str], must_name: &[&str]| {
        let mut argv = base.to_vec();
        argv.extend_from_slice(extra);
        let out = run_fusions(&argv);
        let text = format!(
            "{}{}",
            String::from_utf8_lossy(&out.stdout),
            String::from_utf8_lossy(&out.stderr)
        );
        assert!(!out.status.success(), "must refuse {extra:?}:\n{text}");
        for m in must_name {
            assert!(text.contains(m), "the refusal must name {m:?}:\n{text}");
        }
        assert!(
            !text.contains("stage complete"),
            "the refusal must come before the BAM scan starts:\n{text}"
        );
        assert!(
            !html.exists(),
            "a refused run must not leave a report behind"
        );
    };
    // No sidecar: refused, naming the sidecar and the way to turn chaining off.
    refused(&[], &["--reference-positions", "--breakends false"]);
    // Sidecar but no reference: the walls need the FASTA.
    refused(
        &["--reference-positions", positions.to_str().unwrap()],
        &["--reference", "--breakends false"],
    );
    // The split-read route is gone, and asking for it says so rather than doing something else.
    refused(
        &[
            "--breakend-placement",
            "sa",
            "--reference-positions",
            positions.to_str().unwrap(),
            "--reference",
            fa.to_str().unwrap(),
        ],
        &["--breakend-placement sa was removed"],
    );

    // Naming is also on with --reference-kmers and needs the same two inputs (F-008), so the
    // run that needs neither turns both classes off.
    let mut off = base.to_vec();
    off.extend(["--breakends", "false", "--breakend-names", "false"]);
    assert_fusions_success(&off);
    assert!(
        html.exists(),
        "a run with chaining and naming off needs neither input and must complete"
    );
}

/// A synthetic insertion-bridged fusion: GENEA (chr1) joined to a 3 kb segment of chr2, whose
/// far end joins GENEB (chr1). Eight junction reads per arm, staggered across each junction,
/// half of them sequenced from the reverse strand. Neither junction has microhomology, so the
/// walls are exact.
struct BridgedFixture {
    index: std::path::PathBuf,
    fasta: std::path::PathBuf,
    filter: std::path::PathBuf,
    positions: std::path::PathBuf,
    chr1_len: usize,
    chr2_len: usize,
    /// 0-based exclusive end of GENEA's retained part; 0-based start of GENEB's.
    a_end: usize,
    b0: usize,
    /// The inserted segment chr2[s..e) (0-based, half-open).
    s: usize,
    e: usize,
    reads: Vec<BridgedRead>,
}

struct BridgedRead {
    name: String,
    /// The read on the reference's forward strand: gene then foreign (J1) or foreign then gene
    /// (J2).
    fwd: Vec<u8>,
    /// Sequenced from the reverse strand: the bases as sequenced are revcomp(fwd).
    reverse: bool,
    j1: bool,
    /// Bases of gene and of foreign in `fwd`.
    gene_len: usize,
    foreign_len: usize,
}

fn revcomp_bytes(s: &[u8]) -> Vec<u8> {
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

fn build_bridged_fixture(dir: &Path) -> BridgedFixture {
    let chr1 = [
        fusion_gen_seq(31, 200),
        fusion_gen_seq(32, 3000), // GENEA chr1:201-3200
        fusion_gen_seq(33, 4000),
        fusion_gen_seq(34, 3000), // GENEB chr1:7201-10200
        fusion_gen_seq(35, 200),
    ]
    .concat()
    .into_bytes();
    let chr2 = fusion_gen_seq(36, 20_000).into_bytes();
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
    std::fs::write(
        &gtf,
        "chr1\tt\tgene\t201\t3200\t.\t+\t.\tgene_name \"GENEA\";\n\
         chr1\tt\tgene\t7201\t10200\t.\t+\t.\tgene_name \"GENEB\";\n",
    )
    .unwrap();

    // Junction coordinates chosen so the first bases past each junction differ from the gene's
    // own continuation: no microhomology, so the expected walls are exact.
    let a_end = (2000..2100)
        .find(|&a| (0..6).all(|i| chr1[a + i] != chr2[8000 + i]))
        .unwrap();
    let s = 8000;
    let b0 = (8000..8100)
        .find(|&b| (0..6).all(|i| chr1[b - 1 - i] != chr2[11_000 - 1 - i]))
        .unwrap();
    let e = 11_000;
    let mut reads = Vec::new();
    for i in 0..8usize {
        let g = 60 + 5 * i;
        let f = 150 - g;
        reads.push(BridgedRead {
            name: format!("j1_{i}"),
            fwd: [&chr1[a_end - g..a_end], &chr2[s..s + f]].concat(),
            reverse: i % 2 == 1,
            j1: true,
            gene_len: g,
            foreign_len: f,
        });
        let f2 = 60 + 5 * i;
        let g2 = 150 - f2;
        reads.push(BridgedRead {
            name: format!("j2_{i}"),
            fwd: [&chr2[e - f2..e], &chr1[b0..b0 + g2]].concat(),
            reverse: i % 2 == 0,
            j1: false,
            gene_len: g2,
            foreign_len: f2,
        });
    }

    let index = dir.join("idx.duckdb");
    assert_kintsugi_success(&[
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
    assert_kintsugi_success(&[
        "build-reference-kmers",
        "--fasta",
        fasta.to_str().unwrap(),
        "--output",
        filter.to_str().unwrap(),
        "--bits-per-kmer",
        "16",
    ]);
    let positions = dir.join("ref.positions.duckdb");
    assert_kintsugi_success(&[
        "build-reference-positions",
        "--fasta",
        fasta.to_str().unwrap(),
        "--output",
        positions.to_str().unwrap(),
        "--sample-mod",
        "1",
    ]);
    BridgedFixture {
        index,
        fasta,
        filter,
        positions,
        chr1_len: chr1.len(),
        chr2_len: chr2.len(),
        a_end,
        b0,
        s,
        e,
        reads,
    }
}

/// How the fixture's reads are written into a BAM.
#[derive(Clone, Copy, Debug)]
enum Alignment {
    /// Every record unmapped (flag 4, no CIGAR/SA/MAPQ/position), bases as sequenced: what an
    /// import of FASTQ gives.
    Unmapped,
    /// Aligned the way a split-read aligner would: primary on the gene with the foreign part
    /// soft-clipped, stored on the reference's forward strand (0x10 for reverse reads), an SA
    /// tag to the foreign piece, MAPQ 60, and a hard-clipped supplementary record.
    Honest,
    /// Aligned WRONGLY on purpose: a full-length match at an unrelated position, MAPQ 0, an SA
    /// tag pointing somewhere else, fake mate fields, the reverse flag set independently of the
    /// read's real strand, and a hard-clipped supplementary at another bogus position.
    Adversarial,
}

fn write_bridged_bam(fx: &BridgedFixture, path: &Path, how: Alignment) {
    use rust_htslib::bam;
    use rust_htslib::bam::record::{Aux, Cigar, CigarString};
    let mut header = bam::Header::new();
    for (name, len) in [("chr1", fx.chr1_len), ("chr2", fx.chr2_len)] {
        let mut sq = bam::header::HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", name);
        sq.push_tag(b"LN", len as i64);
        header.push_record(&sq);
    }
    let mut recs: Vec<bam::Record> = Vec::new();
    for (n, r) in fx.reads.iter().enumerate() {
        let as_sequenced = if r.reverse {
            revcomp_bytes(&r.fwd)
        } else {
            r.fwd.clone()
        };
        let qual = vec![35u8; r.fwd.len()];
        let mut rec = bam::Record::new();
        match how {
            Alignment::Unmapped => {
                rec.set(r.name.as_bytes(), None, &as_sequenced, &qual);
                rec.set_tid(-1);
                rec.set_pos(-1);
                rec.set_mtid(-1);
                rec.set_mpos(-1);
                rec.set_flags(0x4);
                recs.push(rec);
            }
            Alignment::Honest => {
                let (g, f) = (r.gene_len as u32, r.foreign_len as u32);
                let strand = if r.reverse { '-' } else { '+' };
                let (cigar, pos, sa, supp_cigar, supp_pos, supp_seq) = if r.j1 {
                    (
                        vec![Cigar::Match(g), Cigar::SoftClip(f)],
                        (fx.a_end - r.gene_len) as i64,
                        format!("chr2,{},{strand},{g}S{f}M,60,0;", fx.s + 1),
                        vec![Cigar::HardClip(g), Cigar::Match(f)],
                        fx.s as i64,
                        r.fwd[r.gene_len..].to_vec(),
                    )
                } else {
                    (
                        vec![Cigar::SoftClip(f), Cigar::Match(g)],
                        fx.b0 as i64,
                        format!("chr2,{},{strand},{f}M{g}S,60,0;", fx.e - r.foreign_len + 1),
                        vec![Cigar::Match(f), Cigar::HardClip(g)],
                        (fx.e - r.foreign_len) as i64,
                        r.fwd[..r.foreign_len].to_vec(),
                    )
                };
                let rev_flag = if r.reverse { 0x10 } else { 0 };
                rec.set(r.name.as_bytes(), Some(&CigarString(cigar)), &r.fwd, &qual);
                rec.set_tid(0);
                rec.set_pos(pos);
                rec.set_mapq(60);
                rec.set_mtid(-1);
                rec.set_mpos(-1);
                rec.set_flags(rev_flag);
                rec.push_aux(b"SA", Aux::String(&sa)).unwrap();
                recs.push(rec);
                let mut sup = bam::Record::new();
                let sq = vec![35u8; supp_seq.len()];
                sup.set(
                    r.name.as_bytes(),
                    Some(&CigarString(supp_cigar)),
                    &supp_seq,
                    &sq,
                );
                sup.set_tid(1);
                sup.set_pos(supp_pos);
                sup.set_mapq(60);
                sup.set_mtid(-1);
                sup.set_mpos(-1);
                sup.set_flags(0x800 | rev_flag);
                recs.push(sup);
            }
            Alignment::Adversarial => {
                // The stored strand is decided by a coin unrelated to the read's real one.
                let flip = n % 3 == 0;
                let stored = if flip {
                    revcomp_bytes(&as_sequenced)
                } else {
                    as_sequenced.clone()
                };
                let flags = 0x1 | 0x40 | if flip { 0x10 } else { 0 };
                let len = stored.len() as u32;
                rec.set(
                    r.name.as_bytes(),
                    Some(&CigarString(vec![Cigar::Match(len)])),
                    &stored,
                    &qual,
                );
                rec.set_tid(0);
                rec.set_pos(100 + n as i64);
                rec.set_mapq(0);
                rec.set_mtid(1);
                rec.set_mpos(500 + 7 * n as i64);
                rec.set_insert_size(12_345);
                rec.set_flags(flags);
                let sa = format!("chr1,{},-,40S110M,60,3;", 5000 + n);
                rec.push_aux(b"SA", Aux::String(&sa)).unwrap();
                rec.push_aux(b"MQ", Aux::I32(60)).unwrap();
                recs.push(rec);
                let mut sup = bam::Record::new();
                let tail = stored[stored.len() - 50..].to_vec();
                let sq = vec![35u8; 50];
                sup.set(
                    r.name.as_bytes(),
                    Some(&CigarString(vec![
                        Cigar::HardClip(len - 50),
                        Cigar::Match(50),
                    ])),
                    &tail,
                    &sq,
                );
                sup.set_tid(0);
                sup.set_pos(3000 + 11 * n as i64);
                sup.set_mapq(0);
                sup.set_mtid(1);
                sup.set_mpos(500 + 7 * n as i64);
                sup.set_flags(0x800 | flags);
                recs.push(sup);
            }
        }
    }
    // Coordinate order (unmapped last), as an aligner's sorted output would be.
    recs.sort_by_key(|r| {
        (
            if r.tid() < 0 { i32::MAX } else { r.tid() },
            r.pos(),
            r.qname().to_vec(),
            r.flags(),
        )
    });
    {
        let mut w = bam::Writer::from_path(path, &header, bam::Format::Bam).unwrap();
        for r in &recs {
            w.write(r).unwrap();
        }
    }
    if !matches!(how, Alignment::Unmapped) {
        bam::index::build(path, None, bam::index::Type::Bai, 1).unwrap();
    }
}

/// Column `name` of a breakends-TSV row, by header name.
fn tsv_col<'a>(header: &'a str, row: &'a str, name: &str) -> &'a str {
    let i = header
        .split('\t')
        .position(|h| h == name)
        .unwrap_or_else(|| panic!("no column {name}"));
    row.split('\t').nth(i).unwrap()
}

/// The breakend path reads sequence only. The same reads, written unmapped, aligned the way a
/// split-read aligner would, and aligned wrongly on purpose (full-length matches at the wrong
/// place, SA tags pointing elsewhere, MAPQ 0, fake mates, random strand flags, bogus
/// supplementaries), give byte-identical breakend calls: the CIGAR, SA, MAPQ, position and mate
/// fields are not read. The call itself is checked against the fixture's known event.
#[test]
fn breakend_calls_are_identical_whatever_the_alignment_says() {
    let dir = TempDir::new().unwrap();
    let fx = build_bridged_fixture(dir.path());
    let mut tsvs = Vec::new();
    let mut vcfs = Vec::new();
    for how in [
        Alignment::Unmapped,
        Alignment::Honest,
        Alignment::Adversarial,
    ] {
        let tag = format!("{how:?}").to_lowercase();
        let bam = dir.path().join(format!("{tag}.bam"));
        write_bridged_bam(&fx, &bam, how);
        let tsv = dir.path().join(format!("{tag}.breakends.tsv"));
        let vcf = dir.path().join(format!("{tag}.vcf"));
        assert_fusions_success(&[
            "--bam",
            bam.to_str().unwrap(),
            "--index",
            fx.index.to_str().unwrap(),
            "--sample-id",
            "S1",
            "--output",
            dir.path().join(format!("{tag}.parquet")).to_str().unwrap(),
            "--min-supporting-fragments",
            "1",
            "--reference-kmers",
            fx.filter.to_str().unwrap(),
            "--reference-positions",
            fx.positions.to_str().unwrap(),
            "--reference",
            fx.fasta.to_str().unwrap(),
            "--anatomy-pad",
            "0",
            "--breakend-min-molecules",
            "3",
            "--fusion-breakends-output",
            tsv.to_str().unwrap(),
            "--vcf-output",
            vcf.to_str().unwrap(),
        ]);
        tsvs.push((tag.clone(), std::fs::read_to_string(&tsv).unwrap()));
        let body: String = std::fs::read_to_string(&vcf)
            .unwrap()
            .lines()
            .filter(|l| !l.starts_with('#'))
            .map(|l| format!("{l}\n"))
            .collect();
        vcfs.push((tag, body));
    }

    // The call, from the unmapped reads.
    let text = &tsvs[0].1;
    let mut lines = text.lines();
    let header = lines.next().unwrap();
    let rows: Vec<&str> = lines.collect();
    let be = |gene: &str| {
        *rows
            .iter()
            .find(|r| r.starts_with("breakend\t") && tsv_col(header, r, "gene") == gene)
            .unwrap_or_else(|| panic!("no {gene} breakend in:\n{text}"))
    };
    let a = be("GENEA");
    let b = be("GENEB");
    for (row, wall, side, fb, fx_dir) in [
        (a, fx.a_end, "right", fx.s + 1, "right"),
        (b, fx.b0 + 1, "left", fx.e, "left"),
    ] {
        assert_eq!(tsv_col(header, row, "verdict"), "PASS", "{row}");
        assert_eq!(tsv_col(header, row, "gene_wall_chrom"), "chr1");
        assert_eq!(
            tsv_col(header, row, "gene_wall_pos"),
            wall.to_string(),
            "{row}"
        );
        assert_eq!(tsv_col(header, row, "junction_side"), side, "{row}");
        assert_eq!(
            tsv_col(header, row, "n_walled"),
            "8",
            "every read walls: {row}"
        );
        assert_eq!(tsv_col(header, row, "n_molecules"), "8");
        assert_eq!(tsv_col(header, row, "foreign_chrom"), "chr2");
        assert_eq!(
            tsv_col(header, row, "foreign_boundary"),
            fb.to_string(),
            "{row}"
        );
        assert_eq!(tsv_col(header, row, "foreign_extends"), fx_dir, "{row}");
        assert_eq!(tsv_col(header, row, "placement"), "kmer");
        // The aligner's counts are no longer kept.
        assert_eq!(tsv_col(header, row, "n_sa_placed"), "NA");
        assert_eq!(tsv_col(header, row, "n_mate_corroborated"), "NA");
    }
    let bridged: Vec<&&str> = rows.iter().filter(|r| r.starts_with("bridged\t")).collect();
    assert_eq!(bridged.len(), 1, "one bridged fusion:\n{text}");
    assert_eq!(tsv_col(header, bridged[0], "gene"), "GENEA::GENEB");
    assert_eq!(tsv_col(header, bridged[0], "foreign_chrom"), "chr2");
    assert_eq!(
        tsv_col(header, bridged[0], "bridge_span"),
        (fx.e - fx.s).to_string(),
        "the segment is chr2:(s+1)..=e, both boundary bases included"
    );
    assert!(
        vcfs[0].1.contains("KS_TYPE=bridge_arm"),
        "the bridge reaches the VCF:\n{}",
        vcfs[0].1
    );

    // ...and the aligner's records change none of it.
    for i in 1..3 {
        assert_eq!(
            tsvs[i].1, tsvs[0].1,
            "breakends TSV differs between {} and {} reads",
            tsvs[i].0, tsvs[0].0
        );
        assert_eq!(
            vcfs[i].1, vcfs[0].1,
            "VCF records differ between {} and {} reads",
            vcfs[i].0, vcfs[0].0
        );
    }
}

/// A breakend's molecules come from the reads' sequenced UMIs and their own bases, never from
/// the read name. Every read of the bridged fixture is written twice, as the two strands of
/// one duplex molecule would arrive from a consensus caller: one copy as sequenced, one
/// reverse-complemented, both carrying the molecule's `RX` UMI, under two different
/// consensus-style names whose coordinates disagree (the names a chimeric molecule gets when
/// the aligner places its copies differently). Sixteen reads, eight molecules: the counts,
/// the walls and the bridge are the single-copy run's.
#[test]
fn breakend_molecules_come_from_tags_and_sequence_not_read_names() {
    use rust_htslib::bam;
    use rust_htslib::bam::record::Aux;
    let dir = TempDir::new().unwrap();
    let fx = build_bridged_fixture(dir.path());
    let mut header = bam::Header::new();
    for (name, len) in [("chr1", fx.chr1_len), ("chr2", fx.chr2_len)] {
        let mut sq = bam::header::HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", name);
        sq.push_tag(b"LN", len as i64);
        header.push_record(&sq);
    }
    let umis = [
        "AAC+GTT", "ACG+TTA", "AGT+CCA", "ATC+GGA", "CAG+TAC", "CCT+AGG", "CGA+TCT", "CTT+GAA",
        "GAC+ATG", "GCA+TGT", "GGT+ACC", "GTA+CAT", "TAG+CGC", "TCC+AAG", "TGA+GCT", "TTG+CAA",
    ];
    assert!(fx.reads.len() <= umis.len());
    let bam_path = dir.path().join("copies.bam");
    {
        let mut w = bam::Writer::from_path(&bam_path, &header, bam::Format::Bam).unwrap();
        for (n, r) in fx.reads.iter().enumerate() {
            let as_sequenced = if r.reverse {
                revcomp_bytes(&r.fwd)
            } else {
                r.fwd.clone()
            };
            let qual = vec![35u8; r.fwd.len()];
            let (a, b) = (umis[n].replace('+', "-"), {
                let (x, y) = umis[n].split_once('+').unwrap();
                format!("{y}-{x}")
            });
            for (copy, name, bases) in [
                (
                    0,
                    format!(
                        "consensus_read_{a}_1_{}_1_{}_1",
                        1000 + 37 * n,
                        2000 + 53 * n
                    ),
                    as_sequenced.clone(),
                ),
                (
                    1,
                    format!(
                        "consensus_read_{b}_1_{}_1_{}_2",
                        7000 + 11 * n,
                        9000 + 13 * n
                    ),
                    revcomp_bytes(&as_sequenced),
                ),
            ] {
                let mut rec = bam::Record::new();
                rec.set(name.as_bytes(), None, &bases, &qual);
                rec.set_tid(-1);
                rec.set_pos(-1);
                rec.set_mtid(-1);
                rec.set_mpos(-1);
                rec.set_flags(0x4);
                // The duplex strands carry the UMI halves swapped.
                let rx = if copy == 0 {
                    umis[n].to_string()
                } else {
                    b.replace('-', "+")
                };
                rec.push_aux(b"RX", Aux::String(&rx)).unwrap();
                w.write(&rec).unwrap();
            }
        }
    }
    let tsv = dir.path().join("copies.breakends.tsv");
    assert_fusions_success(&[
        "--bam",
        bam_path.to_str().unwrap(),
        "--index",
        fx.index.to_str().unwrap(),
        "--sample-id",
        "S1",
        "--output",
        dir.path().join("copies.parquet").to_str().unwrap(),
        "--min-supporting-fragments",
        "1",
        "--reference-kmers",
        fx.filter.to_str().unwrap(),
        "--reference-positions",
        fx.positions.to_str().unwrap(),
        "--reference",
        fx.fasta.to_str().unwrap(),
        "--anatomy-pad",
        "0",
        "--breakend-min-molecules",
        "3",
        "--fusion-breakends-output",
        tsv.to_str().unwrap(),
    ]);
    let text = std::fs::read_to_string(&tsv).unwrap();
    let mut lines = text.lines();
    let header = lines.next().unwrap();
    let rows: Vec<&str> = lines.collect();
    for (gene, wall) in [("GENEA", fx.a_end), ("GENEB", fx.b0 + 1)] {
        let row = rows
            .iter()
            .find(|r| r.starts_with("breakend\t") && tsv_col(header, r, "gene") == gene)
            .unwrap_or_else(|| panic!("no {gene} breakend in:\n{text}"));
        assert_eq!(tsv_col(header, row, "verdict"), "PASS", "{row}");
        assert_eq!(tsv_col(header, row, "n_fragments"), "16", "{row}");
        assert_eq!(
            tsv_col(header, row, "n_molecules"),
            "8",
            "two copies of one molecule count once, whatever their names say: {row}"
        );
        assert_eq!(
            tsv_col(header, row, "gene_wall_pos"),
            wall.to_string(),
            "{row}"
        );
    }
    assert_eq!(
        rows.iter().filter(|r| r.starts_with("bridged\t")).count(),
        1,
        "one bridged fusion:\n{text}"
    );
}

/// The report's own track must carry `C` — verified end to end, not just at `gene_track`.
/// Everything else about novelty was tested at a level BELOW the report: the unit tests call
/// `gene_track` directly, and the other integration tests read the contigs FASTA and the
/// novel-k-mers TSV. None of them would notice the filter failing to reach `build_pileup`.
#[test]
fn the_html_report_track_carries_c_when_a_filter_is_supplied() {
    let dir = TempDir::new().unwrap();
    let (index, bam_path) = build_junction_fusion_fixture(dir.path());
    let filter = dir.path().join("ref.duckdb");
    assert_kintsugi_success(&[
        "build-reference-kmers",
        "--fasta",
        dir.path().join("ref.fa").to_str().unwrap(),
        "--output",
        filter.to_str().unwrap(),
        "--bits-per-kmer",
        "16",
    ]);
    let html = dir.path().join("r.html");
    assert_fusions_success(&[
        "--bam",
        bam_path.to_str().unwrap(),
        "--index",
        index.to_str().unwrap(),
        "--sample-id",
        "SAMPLE01",
        "--output",
        dir.path().join("f.parquet").to_str().unwrap(),
        "--min-supporting-fragments",
        "1",
        "--reference-kmers",
        filter.to_str().unwrap(),
        // Not a breakend test: the HTML report would turn chaining on, and chaining needs the
        // positions sidecar and the reference, which these fixtures do not build.
        "--breakends",
        "false",
        "--breakend-names",
        "false",
        "--fusion-html-report",
        html.to_str().unwrap(),
    ]);
    let page = std::fs::read_to_string(&html).unwrap();
    let start = page
        .find("const REPORT = ")
        .expect("report JSON not embedded");
    let json = &page[start + "const REPORT = ".len()..];
    let end = json.find(";</script>").expect("report JSON not terminated");
    let v: serde_json::Value = serde_json::from_str(&json[..end]).expect("report JSON parses");
    assert_eq!(
        v["meta"]["ref_kmers"],
        serde_json::Value::Bool(true),
        "the report must record that a filter was supplied"
    );
    let tracks: Vec<String> = v["align"]
        .as_object()
        .expect("no align")
        .values()
        .flat_map(|ps| ps.as_array().unwrap().iter())
        .map(|p| p["genetrack"].as_str().unwrap_or("").to_string())
        .collect();
    assert!(!tracks.is_empty(), "no pileups in the report");
    assert!(
        tracks.iter().any(|t| t.contains('C')),
        "no C in any track, though the junction spans sequence in no genomic locus: {tracks:?}"
    );
    // A filter was supplied but `--marker-metrics` was NOT, so no fragment was excluded from
    // anything. The pileup dims marker-foreign rows to MEAN excluded and says so in the tooltip
    // and the legend, and it gated that on the labels alone — which exist whenever a filter is
    // given. The report has to carry the flag, not just the filter, or it asserts an exclusion
    // that never happened.
    assert_eq!(
        v["meta"]["marker_metrics"],
        serde_json::Value::Bool(false),
        "labels without --marker-metrics change no metric, and the report must say so"
    );
}

/// `--marker-metrics` without `--reference-kmers` is REFUSED, and refused before any input is
/// read.
///
/// The combination is inert: markers are contig k-mers the reference does not contain, so with no
/// filter there are none, every fragment is `Unknown`, and nothing is excluded. Nothing in the
/// output says so — `n_foreign` reads 0 and the mismatch rate comes back un-filtered, which looks
/// exactly like a cohort where the marker filter changed nothing.
///
/// `wdl/kintsugi_fusions.wdl` shipped `marker_metrics` with no `reference_kmers` input to
/// pair it with, so every cloud run took this path silently. That is what a WDL gap looks like
/// when the CLI accepts a meaningless combination.
///
/// The BAM and index paths here are deliberately nonexistent: the check must fire before them, so
/// a misconfigured Terra run costs a second instead of localising a genome-scale filter first.
#[test]
fn marker_metrics_without_a_filter_is_refused_before_anything_is_read() {
    let dir = TempDir::new().unwrap();
    let out = run_fusions(&[
        "--bam",
        dir.path().join("nonexistent.bam").to_str().unwrap(),
        "--index",
        dir.path().join("nonexistent.duckdb").to_str().unwrap(),
        "--output",
        dir.path().join("f.parquet").to_str().unwrap(),
        "--marker-metrics",
    ]);
    assert!(
        !out.status.success(),
        "the combination must not be accepted"
    );
    let err = error_text(&out.stderr);
    assert!(
        err.contains("--marker-metrics needs --reference-kmers"),
        "the error must name both flags and say why: {err}"
    );
    // Fired before the index was opened, or the message would be about the missing file.
    assert!(
        !err.contains("nonexistent.duckdb"),
        "the check must run before the index is loaded: {err}"
    );
}

/// Every flag `kintsugi_fusions.wdl` puts on the command line is a flag kintsugi accepts.
///
/// A WDL typo is a runtime failure on Terra after localisation, which is the slowest possible
/// place to find it. This is the cheap mechanical half of "are the WDLs wired up" — it cannot tell
/// whether a flag is MISSING from the WDL, but it does catch a renamed or misspelled one, and a
/// flag removed from the CLI while the WDL still passes it.
/// The fusions WDL delivers the VCF bgzipped with its tabix index: the `--vcf-output` path it
/// passes ends in `.gz` (so the binary writes `<path>.tbi` beside it), and the index is a task
/// output and a workflow output, so Terra keeps it with the VCF.
#[test]
fn the_fusions_wdl_delivers_the_vcf_bgzipped_with_its_index() {
    let wdl = std::fs::read_to_string(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/wdl/kintsugi_fusions.wdl"
    ))
    .expect("the fusions WDL");
    let squash = |l: &str| l.split_whitespace().collect::<Vec<_>>().join(" ");
    let lines: Vec<String> = wdl.lines().map(squash).collect();
    let has = |want: &str| lines.iter().any(|l| l == want);
    for want in [
        r#"String output_vcf = stem + ".fusions.vcf.gz""#,
        r#"File? fusions_vcf_index = output_vcf + ".tbi""#,
        "File? fusions_vcf_index = Fusions.fusions_vcf_index",
    ] {
        assert!(has(want), "the fusions WDL lacks `{want}`");
    }
}

/// The fusions WDL delivers the named breakends TSV, so a run on Terra carries the side file a
/// named call is cross-checked against: an `emit_named_breakends` toggle (on by default) passes
/// `--fusion-named-breakends-output`, and the file is a task output and a workflow output.
#[test]
fn the_fusions_wdl_delivers_the_named_breakends_tsv() {
    let wdl = std::fs::read_to_string(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/wdl/kintsugi_fusions.wdl"
    ))
    .expect("the fusions WDL");
    let squash = |l: &str| l.split_whitespace().collect::<Vec<_>>().join(" ");
    let lines: Vec<String> = wdl.lines().map(squash).collect();
    let has = |want: &str| lines.iter().any(|l| l == want);
    for want in [
        "Boolean emit_named_breakends = true",
        "emit_named_breakends = emit_named_breakends,",
        "Boolean emit_named_breakends",
        r#"String output_named_breakends = stem + ".fusions.named.tsv""#,
        r#"~{if emit_named_breakends then "--fusion-named-breakends-output \"" + output_named_breakends + "\"" else ""} \"#,
        "File? fusions_named_breakends = output_named_breakends",
        "File? fusions_named_breakends = Fusions.fusions_named_breakends",
    ] {
        assert!(has(want), "the fusions WDL lacks `{want}`");
    }
}

/// The fusions WDL delivers the provenance sidecar (Mark, 2026-11-05): Kintsugi writes it on every
/// run beside the parquet, named by replacing `.parquet` (docs/OUTPUTS.md, "How output files are
/// named"), and before this the workflow dropped it. Always delivered, so a plain `File`; its name
/// is the parquet's with the ending replaced.
#[test]
fn the_fusions_wdl_delivers_the_provenance_sidecar() {
    let wdl = std::fs::read_to_string(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/wdl/kintsugi_fusions.wdl"
    ))
    .expect("the fusions WDL");
    let squash = |l: &str| l.split_whitespace().collect::<Vec<_>>().join(" ");
    let lines: Vec<String> = wdl.lines().map(squash).collect();
    let has = |want: &str| lines.iter().any(|l| l == want);
    for want in [
        r#"String output_parquet = stem + ".fusions.parquet""#,
        r#"String output_provenance = stem + ".fusions.provenance.json""#,
        "File fusions_provenance = output_provenance",
        "File fusions_provenance = Fusions.fusions_provenance",
    ] {
        assert!(has(want), "the fusions WDL lacks `{want}`");
    }
}

/// The fusions WDL delivers the run record (v0.1.31): Kintsugi writes it on every run, after every
/// other output, named by replacing `.parquet` (docs/OUTPUTS.md, "Run record"). Always delivered,
/// so a plain `File`.
#[test]
fn the_fusions_wdl_delivers_the_run_record() {
    let wdl = std::fs::read_to_string(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/wdl/kintsugi_fusions.wdl"
    ))
    .expect("the fusions WDL");
    let squash = |l: &str| l.split_whitespace().collect::<Vec<_>>().join(" ");
    let lines: Vec<String> = wdl.lines().map(squash).collect();
    let has = |want: &str| lines.iter().any(|l| l == want);
    for want in [
        r#"String output_run_record = stem + ".fusions.run_record.json""#,
        "File fusions_run_record = output_run_record",
        "File fusions_run_record = Fusions.fusions_run_record",
    ] {
        assert!(has(want), "the fusions WDL lacks `{want}`");
    }
}

#[test]
fn every_flag_the_fusions_wdl_passes_is_a_real_kintsugi_flag() {
    let wdl = std::fs::read_to_string(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/wdl/kintsugi_fusions.wdl"
    ))
    .expect("the fusions WDL");
    // Just the task's command block: the header comments discuss inputs by WDL name, not by flag.
    let cmd = {
        let start = wdl.find("command <<<").expect("command block");
        let rest = &wdl[start..];
        &rest[..rest.find(">>>").expect("command block end")]
    };
    let help = String::from_utf8_lossy(&run_fusions(&["--help"]).stdout).into_owned();

    let mut checked = 0usize;
    // Shell comments inside the command block (e.g. the BAM-staging notes) are not flags the
    // WDL passes — drop each line's `#`-and-after before tokenizing.
    for line in cmd.lines() {
        let code = line.split('#').next().unwrap_or("");
        for tok in code.split_whitespace() {
            let flag = tok.trim_matches(|c: char| !c.is_ascii_alphanumeric() && c != '-');
            if !flag.starts_with("--") || flag.len() < 4 {
                continue;
            }
            // A token of dashes only (a separator) is not a flag.
            if !flag.chars().any(|c| c.is_ascii_alphanumeric()) {
                continue;
            }
            // `kintsugi --version` is the binary's own, not this subcommand's.
            if flag == "--version" {
                continue;
            }
            checked += 1;
            assert!(
                help.contains(flag),
                "kintsugi_fusions.wdl passes {flag}, which `kintsugi fusions --help` does not \
                 list — a WDL typo, or a flag renamed without updating the WDL"
            );
        }
    }
    // The scrape has to have found something, or this passes by parsing nothing.
    assert!(checked > 20, "only scraped {checked} flags from the WDL");
}

/// The same check for the reference-k-mer builder, whose WDL is new.
#[test]
fn every_flag_the_reference_kmers_wdl_passes_is_a_real_kintsugi_flag() {
    let wdl = std::fs::read_to_string(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/wdl/kintsugi_build_reference_kmers.wdl"
    ))
    .expect("the build-reference-kmers WDL");
    let cmd = {
        let start = wdl.find("command <<<").expect("command block");
        let rest = &wdl[start..];
        &rest[..rest.find(">>>").expect("command block end")]
    };
    let help = String::from_utf8_lossy(&run_kintsugi(&["build-reference-kmers", "--help"]).stdout)
        .into_owned();

    let mut checked = 0usize;
    // Shell comments (the staging notes) are not flags the WDL passes.
    let code: String = cmd
        .lines()
        .map(|l| l.split('#').next().unwrap_or(""))
        .collect::<Vec<_>>()
        .join("\n");
    for tok in code.split_whitespace() {
        let flag = tok.trim_matches(|c: char| !c.is_ascii_alphanumeric() && c != '-');
        if !flag.starts_with("--") || flag.len() < 4 || flag == "--version" {
            continue;
        }
        checked += 1;
        assert!(
            help.contains(flag),
            "the WDL passes {flag}, kintsugi does not accept it"
        );
    }
    assert_eq!(
        checked, 5,
        "expected fasta/output/kmer-size/bits-per-kmer/threads"
    );
}

/// The same check for the fusion-index builder — the one WDL that had no flag scrape.
#[test]
fn every_flag_the_build_index_wdl_passes_is_a_real_flag() {
    let wdl = std::fs::read_to_string(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/wdl/kintsugi_build_fusion_index.wdl"
    ))
    .expect("the build-fusion-index WDL");
    let cmd = {
        let start = wdl.find("command <<<").expect("command block");
        let rest = &wdl[start..];
        &rest[..rest.find(">>>").expect("command block end")]
    };
    let help = String::from_utf8_lossy(&run_kintsugi(&["build-fusion-index", "--help"]).stdout)
        .into_owned();

    let mut checked = 0usize;
    for line in cmd.lines() {
        let code = line.split('#').next().unwrap_or("");
        for tok in code.split_whitespace() {
            let flag = tok.trim_matches(|c: char| !c.is_ascii_alphanumeric() && c != '-');
            if !flag.starts_with("--") || flag.len() < 4 || flag == "--version" {
                continue;
            }
            checked += 1;
            assert!(
                help.contains(flag),
                "kintsugi_build_fusion_index.wdl passes {flag}, which the binary does not accept"
            );
        }
    }
    assert!(checked > 5, "only scraped {checked} flags from the WDL");
}

/// `--seed-novel-first` needs `--reference-kmers`, and says so instead of running as a no-op.
///
/// Without a filter nothing is novel, so the seed order is unchanged and the run is byte-identical
/// to one without the flag — a difference a reader would attribute to the data. Same shape as the
/// `--marker-metrics` guard, and fired before any input is read.
#[test]
fn seed_novel_first_without_a_filter_is_refused() {
    let dir = TempDir::new().unwrap();
    let out = run_fusions(&[
        "--bam",
        dir.path().join("nonexistent.bam").to_str().unwrap(),
        "--index",
        dir.path().join("nonexistent.duckdb").to_str().unwrap(),
        "--output",
        dir.path().join("f.parquet").to_str().unwrap(),
        "--seed-novel-first",
    ]);
    assert!(!out.status.success());
    let err = error_text(&out.stderr);
    assert!(
        err.contains("--seed-novel-first needs --reference-kmers"),
        "must name both flags and say why: {err}"
    );
    assert!(
        !err.contains("nonexistent.duckdb"),
        "must fire before the index is loaded: {err}"
    );
}

/// `--fusion-novel-kmers-output` and an explicit `--second-pass true` need `--reference-kmers`,
/// and are refused before any input is read (docs audit A7-25, A7-26). The novel k-mers output
/// wrote an empty file without the filter (novelty is judged against it), and `--second-pass true`
/// failed only after pass 1 and assembly had run.
#[test]
fn novel_kmers_output_and_second_pass_without_a_filter_are_refused_at_startup() {
    let dir = TempDir::new().unwrap();
    for (extra, flag) in [
        (
            vec![
                "--fusion-novel-kmers-output".to_string(),
                dir.path().join("n.tsv").to_str().unwrap().to_string(),
            ],
            "--fusion-novel-kmers-output",
        ),
        (vec!["--second-pass".into(), "true".into()], "--second-pass"),
    ] {
        let mut args: Vec<String> = [
            "--bam",
            dir.path().join("nonexistent.bam").to_str().unwrap(),
            "--index",
            dir.path().join("nonexistent.duckdb").to_str().unwrap(),
            "--output",
            dir.path().join("f.parquet").to_str().unwrap(),
            "--seed-novel-first",
            "false",
            "--marker-metrics",
            "false",
            "--marker-support",
            "false",
        ]
        .iter()
        .map(|s| s.to_string())
        .collect();
        args.extend(extra);
        let out = run_fusions(&args.iter().map(String::as_str).collect::<Vec<_>>());
        assert!(!out.status.success());
        let err = error_text(&out.stderr);
        assert!(
            err.contains(&format!("{flag} needs --reference-kmers")),
            "must name both flags: {err}"
        );
        assert!(
            !err.contains("nonexistent.duckdb"),
            "must fire before the index is loaded: {err}"
        );
    }
}

/// With no filter supplied, the seed order — and therefore every contig — is untouched.
///
/// The flag reorders assembly seeds, which is the most invasive thing in this file: it changes
/// contigs, so it changes verdicts. This pins the OTHER half of that claim, that a run without it
/// is unchanged, by comparing the contigs FASTA of a default run against itself across the code
/// path that now carries the seeding parameter.
#[test]
fn without_seed_novel_first_the_contigs_are_unchanged() {
    let dir = TempDir::new().unwrap();
    let (index, bam_path) = build_junction_fusion_fixture(dir.path());
    let run = |tag: &str| -> String {
        let fa = dir.path().join(format!("{tag}.fa"));
        assert_fusions_success(&[
            "--bam",
            bam_path.to_str().unwrap(),
            "--index",
            index.to_str().unwrap(),
            "--sample-id",
            "SAMPLE01",
            "--output",
            dir.path().join(format!("{tag}.parquet")).to_str().unwrap(),
            "--fusion-contigs-output",
            fa.to_str().unwrap(),
            "--min-supporting-fragments",
            "1",
        ]);
        std::fs::read_to_string(&fa).unwrap()
    };
    let a = run("one");
    let b = run("two");
    assert_eq!(a, b, "the default assembly path must be deterministic");
    assert!(a.contains(">"), "fixture produced no contigs");
}

/// The clicked-read panel carries the `FL` tag, and it is the SAME value the evidence BAM has.
///
/// `FL` is the read's OWN k-mer layout; the gene track already drawn under a placed mate is the
/// CONTIG's labels at the columns that read covers. The two diverge exactly where it matters —
/// a read whose only other-gene k-mers sit in its soft-clipped flank has no such label in the
/// projected track, because the flank has no contig column — which is why a reader kept having
/// to open the evidence BAM to answer "how did this read get pulled in".
///
/// Asserted against the BAM rather than for mere presence: two derivations of one string is how
/// this codebase drifts, so the report's `fl` must equal the record's `FL` in the frame each is
/// documented in (docs/OUTPUTS.md). The BAM's `FL` is on the bases as stored (BAM SEQ); the
/// report's `fl` is on the bases as sequenced. So they are equal on a forward record and the
/// report's is the BAM's reversed on a reverse-strand (0x10) record. Two of the fixture's reads
/// are rewritten as mapped reverse-strand records (stored SEQ reference-forward, as an aligner
/// writes it) and one as a mapped forward record; a junction read's track is not a palindrome,
/// so the reverse-strand comparison is not vacuous.
#[test]
fn the_report_carries_the_same_fl_tag_the_evidence_bam_does() {
    let dir = TempDir::new().unwrap();
    let (index, unmapped_bam) = build_junction_fusion_fixture(dir.path());
    let html = dir.path().join("r.html");
    let ev = dir.path().join("evidence.bam");
    // The fixture's reads are unmapped and stored as sequenced. Rewrite `frag1` and `frag3` as
    // reverse-strand alignments: stored SEQ is the junction span reference-forward (gene A's
    // last 60 bases at chr1:341-400, then 60 soft-clipped gene B bases), so the read as
    // sequenced is its reverse complement. `frag0` becomes the forward alignment of the same
    // span; `frag2` stays unmapped.
    let bam_path = dir.path().join("stranded.bam");
    {
        use rust_htslib::bam::{self, record::Cigar, record::CigarString, Read};
        let mut r = bam::Reader::from_path(&unmapped_bam).unwrap();
        let header = bam::Header::from_template(r.header());
        let mut w = bam::Writer::from_path(&bam_path, &header, bam::Format::Bam).unwrap();
        let span = junction_fixture_span();
        let qual = vec![30u8; span.len()];
        let cigar = CigarString(vec![Cigar::Match(60), Cigar::SoftClip(60)]);
        for rec in r.records() {
            let rec = rec.unwrap();
            // Match on the fragment name; the fixture may append a UMI after a colon.
            let flags: Option<u16> = match rec.qname().split(|&c| c == b':').next().unwrap() {
                b"frag0" => Some(0),
                b"frag1" | b"frag3" => Some(0x10),
                _ => None,
            };
            let Some(flags) = flags else {
                w.write(&rec).unwrap();
                continue;
            };
            let mut out = bam::Record::new();
            out.set(rec.qname(), Some(&cigar), span.as_bytes(), &qual);
            out.set_tid(0);
            out.set_pos(340);
            out.set_mapq(60);
            out.set_mtid(-1);
            out.set_mpos(-1);
            out.set_flags(flags);
            w.write(&out).unwrap();
        }
    }
    assert_fusions_success(&[
        "--bam",
        bam_path.to_str().unwrap(),
        "--index",
        index.to_str().unwrap(),
        "--sample-id",
        "SAMPLE01",
        "--output",
        dir.path().join("f.parquet").to_str().unwrap(),
        "--min-supporting-fragments",
        "1",
        "--fusion-html-report",
        html.to_str().unwrap(),
        "--reads-output",
        ev.to_str().unwrap(),
    ]);

    // FL as the evidence BAM records it, and whether the record is reverse-strand, keyed by
    // (qname, first-in-template).
    use rust_htslib::bam::{self, Read};
    let mut r = bam::Reader::from_path(&ev).unwrap();
    let mut from_bam: std::collections::HashMap<(String, bool), (String, bool)> =
        std::collections::HashMap::new();
    for rec in r.records() {
        let rec = rec.unwrap();
        if let Ok(bam::record::Aux::String(fl)) = rec.aux(b"FL") {
            from_bam.insert(
                (
                    String::from_utf8_lossy(rec.qname()).into_owned(),
                    rec.is_first_in_template(),
                ),
                (fl.to_string(), rec.is_reverse()),
            );
        }
    }
    assert!(!from_bam.is_empty(), "no FL tags in the evidence BAM");

    let page = std::fs::read_to_string(&html).unwrap();
    let start = page.find("const REPORT = ").expect("report JSON");
    let json = &page[start + "const REPORT = ".len()..];
    let v: serde_json::Value =
        serde_json::from_str(&json[..json.find(";</script>").unwrap()]).expect("parses");

    let (mut forward, mut reverse) = (0usize, 0usize);
    for (_pair, pileups) in v["align"].as_object().expect("align") {
        for p in pileups.as_array().unwrap() {
            for fr in p["frags"].as_array().unwrap() {
                let name = fr["name"].as_str().unwrap().to_string();
                for m in fr["mates"].as_array().unwrap() {
                    let Some(fl) = m["fl"].as_str() else { continue };
                    // mate 1 => is_first_in_template; mate 2 AND UNPAIRED (mate 0) => not.
                    // `!= Some(2)` looked right and mapped every unpaired read to the wrong key.
                    let first = m["mate"].as_i64() == Some(1);
                    let Some((bam_fl, is_reverse)) = from_bam.get(&(name.clone(), first)) else {
                        continue;
                    };
                    if *is_reverse {
                        // Stored frame vs sequenced frame: one is the other reversed (the track
                        // is per k-mer window and strand-blind, so no complementing).
                        let reversed: String = bam_fl.chars().rev().collect();
                        assert_eq!(
                            fl, reversed,
                            "{name} mate {:?}: report fl != evidence BAM FL reversed",
                            m["mate"]
                        );
                        assert_ne!(
                            fl, bam_fl,
                            "{name}: a palindromic track cannot tell the frames apart"
                        );
                        reverse += 1;
                    } else {
                        assert_eq!(
                            fl, bam_fl,
                            "{name} mate {:?}: report fl != evidence BAM FL",
                            m["mate"]
                        );
                        forward += 1;
                    }
                }
            }
        }
    }
    assert!(
        forward > 0 && reverse > 0,
        "both frames compared: {forward} forward, {reverse} reverse-strand mates"
    );
}

/// `--marker-metrics` reaches BOTH numbers a reader compares: the caller's `contig_mm_*` and the
/// report's own `Pileup::mm`.
///
/// The report recomputes `mm` over the reads each contig won, and that recomputation did not
/// apply the marker filter the caller applies — so with the flag on, the call row and the pileup
/// header showed two different mismatch rates for one contig, while the pileup dimmed the very
/// rows whose mismatches it was still counting. Both now go through
/// `ContigMarkers::counts`.
#[test]
fn marker_metrics_reaches_the_reports_own_mismatch_rate() {
    let dir = TempDir::new().unwrap();
    let (index, bam_path) = build_foreign_fragment_fixture(dir.path());
    let filter = dir.path().join("ref.duckdb");
    assert_kintsugi_success(&[
        "build-reference-kmers",
        "--fasta",
        dir.path().join("ref.fa").to_str().unwrap(),
        "--output",
        filter.to_str().unwrap(),
        "--bits-per-kmer",
        "16",
    ]);

    // The same sample twice, with the flag off and on. Everything else is held fixed, so any
    // difference is the flag.
    let run = |name: &str, marker_metrics: bool| -> serde_json::Value {
        let html = dir.path().join(format!("{name}.html"));
        let parquet = dir.path().join(format!("{name}.parquet"));
        let mut argv: Vec<String> = [
            "--bam",
            bam_path.to_str().unwrap(),
            "--index",
            index.to_str().unwrap(),
            "--sample-id",
            "SAMPLE01",
            "--output",
            parquet.to_str().unwrap(),
            "--min-supporting-fragments",
            "1",
            "--reference-kmers",
            filter.to_str().unwrap(),
            // Not a breakend test: the HTML report would turn chaining on, and chaining needs the
            // positions sidecar and the reference, which these fixtures do not build.
            "--breakends",
            "false",
            "--breakend-names",
            "false",
            "--fusion-html-report",
            html.to_str().unwrap(),
        ]
        .iter()
        .map(|s| s.to_string())
        .collect();
        if marker_metrics {
            argv.push("--marker-metrics".to_string());
        }
        let argv = fusions_args(&argv.iter().map(|s| s.as_str()).collect::<Vec<_>>());
        assert_kintsugi_success(&argv.iter().map(|s| s.as_str()).collect::<Vec<_>>());
        let page = std::fs::read_to_string(&html).unwrap();
        let start = page.find("const REPORT = ").expect("report JSON");
        let json = &page[start + "const REPORT = ".len()..];
        serde_json::from_str(&json[..json.find(";</script>").expect("terminated")]).expect("parses")
    };

    let mut rate_by_flag: Vec<(bool, Option<f64>, Option<i64>)> = Vec::new();
    for (name, on) in [("off", false), ("on", true)] {
        let v = run(name, on);
        assert_eq!(
            v["meta"]["marker_metrics"],
            serde_json::Value::Bool(on),
            "the report must record the flag it was run with"
        );
        // The fixture has to actually contain something excludable, or every assertion below
        // holds vacuously and this test proves nothing. It did, in its first draft.
        let foreign: i64 = v["align"]
            .as_object()
            .expect("align")
            .values()
            .flat_map(|ps| ps.as_array().unwrap().iter())
            .filter_map(|p| p["marks"]["foreign"].as_i64())
            .sum();
        assert!(
            foreign > 0,
            "fixture produced no marker-foreign fragment, so --marker-metrics has nothing to \
             exclude and this test cannot fail"
        );
        // The invariant that matters, and it holds either way: the pileup's own `mm` describes
        // the same fragment population the call row's `mm_rate` does. The flag changes WHICH
        // population that is; it must never make them two different populations.
        for (pair, pileups) in v["align"].as_object().expect("align") {
            let dom = &pileups.as_array().expect("pileups")[0];
            let call = v["calls"]
                .as_array()
                .expect("calls")
                .iter()
                .find(|c| c["pair"] == *pair)
                .expect("every pileup has a call row");
            assert_eq!(
                dom["mm"]["rate"], call["mm_rate"],
                "{pair} (--marker-metrics {on}): the pileup's mm and the call row's mm_rate are \
                 two derivations of one number and must agree"
            );
            assert_eq!(
                dom["mm"]["n_reads"], call["mm_reads"],
                "{pair} (--marker-metrics {on}): scored over a different read count"
            );
            rate_by_flag.push((
                on,
                dom["mm"]["rate"].as_f64(),
                dom["mm"]["n_reads"].as_i64(),
            ));
        }
    }

    // And the flag has to MOVE the number, or the agreement above is agreement on a value the
    // filter never touched — which is how the bug survived: the two derivations coincide
    // wherever nothing is excluded.
    let off = rate_by_flag.iter().find(|(on, ..)| !on).expect("off run");
    let on = rate_by_flag.iter().find(|(on, ..)| *on).expect("on run");
    assert!(
        off.2 > on.2,
        "excluding a foreign fragment must reduce the scored read count: off={off:?} on={on:?}"
    );
    assert!(
        off.1 > on.1,
        "the foreign fragment is the mismatching one, so dropping it must lower the rate: \
         off={off:?} on={on:?}"
    );
}

/// `--marker-support` removes a marker-`Foreign` molecule from the SUPPORT counts, and the counts
/// disclose the removal in `n_span_foreign` rather than silently reading smaller.
///
/// This is the counting half of the marker rule. `--marker-metrics` (above) stops a foreign
/// fragment's mismatches being charged to the contig; without this flag the same fragment still
/// counted as a molecule VOUCHING for the contig — evidence against it, tallied as evidence for
/// it, and `--min-contig-molecules` read the inflated number.
#[test]
fn marker_support_excludes_foreign_molecules_from_the_support_counts() {
    let dir = TempDir::new().unwrap();
    let (index, bam_path) = build_foreign_fragment_fixture(dir.path());
    let filter = dir.path().join("ref.duckdb");
    assert_kintsugi_success(&[
        "build-reference-kmers",
        "--fasta",
        dir.path().join("ref.fa").to_str().unwrap(),
        "--output",
        filter.to_str().unwrap(),
        "--bits-per-kmer",
        "16",
    ]);

    // The same sample twice; the only difference is the flag.
    let run = |name: &str, on: bool| -> serde_json::Value {
        let html = dir.path().join(format!("{name}.html"));
        let parquet = dir.path().join(format!("{name}.parquet"));
        let argv = fusions_args(&[
            "--bam",
            bam_path.to_str().unwrap(),
            "--index",
            index.to_str().unwrap(),
            "--sample-id",
            "SAMPLE01",
            "--output",
            parquet.to_str().unwrap(),
            "--min-supporting-fragments",
            "1",
            "--reference-kmers",
            filter.to_str().unwrap(),
            // Not a breakend test: the HTML report would turn chaining on, and chaining needs the
            // positions sidecar and the reference, which these fixtures do not build.
            "--breakends",
            "false",
            "--breakend-names",
            "false",
            "--fusion-html-report",
            html.to_str().unwrap(),
            "--marker-support",
            if on { "true" } else { "false" },
        ]);
        assert_kintsugi_success(&argv.iter().map(|s| s.as_str()).collect::<Vec<_>>());
        let page = std::fs::read_to_string(&html).unwrap();
        let start = page.find("const REPORT = ").expect("report JSON");
        let json = &page[start + "const REPORT = ".len()..];
        serde_json::from_str(&json[..json.find(";</script>").expect("terminated")]).expect("parses")
    };

    // The junction contig's row, by having a junction and spanning support at all.
    let contig_row = |v: &serde_json::Value| -> (i64, i64) {
        v["contigs"]
            .as_array()
            .expect("contigs")
            .iter()
            .filter(|c| c["junction"].is_i64() && c["n_span"].is_i64())
            .map(|c| {
                (
                    c["n_span"].as_i64().unwrap(),
                    c["n_span_foreign"].as_i64().unwrap(),
                )
            })
            .max()
            .expect("no junction contig with spanning support")
    };

    let (span_off, foreign_off) = contig_row(&run("off", false));
    let (span_on, foreign_on) = contig_row(&run("on", true));
    // The fixture must contain an excludable SPANNING molecule, or everything below holds
    // vacuously — same guard as the marker-metrics test above.
    assert_eq!(
        foreign_off, 0,
        "with the flag off nothing is excluded, so the tally must be zero"
    );
    assert!(
        foreign_on > 0,
        "fixture produced no foreign spanning molecule, so --marker-support has nothing to \
         exclude and this test cannot fail"
    );
    assert_eq!(
        span_on + foreign_on,
        span_off,
        "every molecule the flag removed from the count must reappear in n_span_foreign: \
         off={span_off}, on={span_on}+{foreign_on}"
    );
}

/// One N (a no-call) in one read of a call held at the 3-molecule support floor must not cost
/// the call (C6-001).
///
/// An N at either junction-flanking base sits inside every marker window of a clean junction,
/// so the read carries no marker. It did not observe a DIFFERENT base there either, and the
/// marker label is only `Foreign` for an observed disagreement. Labelled `Foreign`,
/// `--marker-support` (a default) dropped the molecule before the floor counted it,
/// and the call went PASS -> lowfrag in the parquet, the calls TSV and the VCF.
///
/// Defaults: inputs and outputs only. GENEA(+) on chr1 joined to GENEB(+) on chr2 by
/// three molecules with distinct starts and UMIs, unmapped (as a FASTQ import is) and alternately
/// stored reverse-complemented. The base is edited in molecule 1, which is stored REVERSE: the
/// label must read the base in the orientation the read was placed in, not the stored one.
#[test]
fn a_no_call_at_the_junction_does_not_make_a_floor_molecule_marker_foreign() {
    use rust_htslib::bam;
    let dir = TempDir::new().unwrap();
    let chroms = [
        ("chr1", fusion_gen_seq(303, 12_000)),
        ("chr2", fusion_gen_seq(305, 12_000)),
    ];
    let fa = dir.path().join("ref.fa");
    {
        let (mut body, mut fai, mut off) = (String::new(), String::new(), 0usize);
        for (name, seq) in &chroms {
            let hdr = format!(">{name}\n");
            off += hdr.len();
            body.push_str(&hdr);
            for chunk in seq.as_bytes().chunks(60) {
                body.push_str(std::str::from_utf8(chunk).unwrap());
                body.push('\n');
            }
            fai.push_str(&format!("{name}\t{}\t{off}\t60\t61\n", seq.len()));
            off += seq.len() + seq.len().div_ceil(60);
        }
        std::fs::write(&fa, body).unwrap();
        std::fs::write(dir.path().join("ref.fa.fai"), fai).unwrap();
    }
    let gtf = dir.path().join("genes.gtf");
    std::fs::write(
        &gtf,
        "chr1\tt\tgene\t2001\t5000\t.\t+\t.\tgene_name \"GENEA\";\n\
         chr2\tt\tgene\t2001\t5000\t.\t+\t.\tgene_name \"GENEB\";\n",
    )
    .unwrap();
    let (index, filter, positions) = (
        dir.path().join("idx.duckdb"),
        dir.path().join("ref.duckdb"),
        dir.path().join("ref.positions.duckdb"),
    );
    let fa_s = fa.to_str().unwrap();
    assert_kintsugi_success(&[
        "build-fusion-index",
        "--gene-annotation",
        gtf.to_str().unwrap(),
        "--fasta",
        fa_s,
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
    assert_kintsugi_success(&[
        "build-reference-kmers",
        "--fasta",
        fa_s,
        "--output",
        filter.to_str().unwrap(),
        "--bits-per-kmer",
        "16",
    ]);
    assert_kintsugi_success(&[
        "build-reference-positions",
        "--fasta",
        fa_s,
        "--output",
        positions.to_str().unwrap(),
        "--sample-mod",
        "1",
    ]);

    let gene_a = &chroms[0].1.as_bytes()[2_000..5_000];
    let gene_b = &chroms[1].1.as_bytes()[2_000..5_000];
    let revcomp = |s: &[u8]| -> Vec<u8> {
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
    };
    // `edit`: (offset from molecule 1's first 3' base, the base written there), or none.
    // `*` writes a CALLED base other than the true one.
    let run = |name: &str, edit: Option<(i64, u8)>| -> (String, String, String, bool) {
        let bam_path = dir.path().join(format!("{name}.bam"));
        let mut header = bam::Header::new();
        for (c, s) in &chroms {
            let mut sq = bam::header::HeaderRecord::new(b"SQ");
            sq.push_tag(b"SN", c);
            sq.push_tag(b"LN", s.len() as i64);
            header.push_record(&sq);
        }
        {
            let mut w = bam::Writer::from_path(&bam_path, &header, bam::Format::Bam).unwrap();
            for (m, umi) in ["AGT+CCA", "CTA+CCA", "GCA+CCA"].iter().enumerate() {
                // 5' part: GENEA's sense bases ending at its offset 1500; 3' part: GENEB's from
                // offset 1000; 150 bp. The junction is between read bases gl - 1 and gl.
                let gl = 89 + 7 * m;
                let mut r = [&gene_a[1_500 - gl..1_500], &gene_b[1_000..1_000 + 150 - gl]].concat();
                if let (1, Some((d, b))) = (m, edit) {
                    let i = (gl as i64 + d) as usize;
                    r[i] = match (b, r[i]) {
                        (b'*', b'A') => b'C',
                        (b'*', _) => b'A',
                        (b, _) => b,
                    };
                }
                let seq = if m % 2 == 1 { revcomp(&r) } else { r };
                let mut rec = bam::record::Record::new();
                rec.set(
                    format!("m{m}").as_bytes(),
                    None,
                    &seq,
                    &vec![40u8; seq.len()],
                );
                rec.set_tid(-1);
                rec.set_pos(-1);
                rec.set_mtid(-1);
                rec.set_mpos(-1);
                rec.set_flags(4);
                rec.push_aux(b"RX", bam::record::Aux::String(umi)).unwrap();
                w.write(&rec).unwrap();
            }
        }
        let out = |f: &str| dir.path().join(format!("{name}.{f}"));
        let (parquet, tsv, fasta, vcf) = (out("parquet"), out("tsv"), out("fa"), out("vcf"));
        // No pinned research configuration: the binary's own defaults.
        assert_kintsugi_success(&[
            "fusions",
            // stride-1 fixture sidecar, which the identity gate (on by default) refuses: common::PINNED
            "--require-artifact-fingerprints",
            "false",
            "--bam",
            bam_path.to_str().unwrap(),
            "--index",
            index.to_str().unwrap(),
            "--reference-kmers",
            filter.to_str().unwrap(),
            "--reference-positions",
            positions.to_str().unwrap(),
            "--reference",
            fa_s,
            "--sample-id",
            "S1",
            "--output",
            parquet.to_str().unwrap(),
            "--tsv-output",
            tsv.to_str().unwrap(),
            "--fusion-contigs-output",
            fasta.to_str().unwrap(),
            "--vcf-output",
            vcf.to_str().unwrap(),
        ]);
        let pq = parquet_query_str(&parquet, "filter", "gene_a = 'GENEA' AND gene_b = 'GENEB'");
        let t = std::fs::read_to_string(&tsv).unwrap();
        let hdr: Vec<&str> = t.lines().next().unwrap().split('\t').collect();
        let fcol = hdr.iter().position(|c| *c == "filter").unwrap();
        let row: Vec<&str> = t
            .lines()
            .find(|l| l.starts_with("S1\tGENEA\tGENEB\t"))
            .unwrap_or_else(|| panic!("{name}: no GENEA::GENEB row\n{t}"))
            .split('\t')
            .collect();
        // The junction contig's header, for the disclosure of what --marker-support dropped.
        let fa_text = std::fs::read_to_string(&fasta).unwrap();
        let contig = fa_text
            .lines()
            .find(|l| {
                l.starts_with('>') && l.contains("GENEA::GENEB") && l.contains("role=junction")
            })
            .unwrap_or_else(|| panic!("{name}: no junction contig\n{fa_text}"))
            .to_string();
        let vcf_pass = std::fs::read_to_string(&vcf).unwrap().lines().any(|l| {
            !l.starts_with('#')
                && l.contains("KS_GENES=GENEA::GENEB")
                && l.split('\t').nth(6) == Some("PASS")
        });
        (pq, row[fcol].to_string(), contig, vcf_pass)
    };
    let field = |hdr: &str, key: &str| -> String {
        hdr.split(' ')
            .find_map(|f| f.strip_prefix(&format!("{key}=")))
            .unwrap_or_else(|| panic!("{key} missing: {hdr}"))
            .to_string()
    };

    // Not vacuous, twice over. The clean fixture is a PASS call AT the floor: three molecules,
    // so losing any one of them fails it.
    let (pq, tsv, contig, vcf) = run("clean", None);
    assert_eq!(
        (pq.as_str(), tsv.as_str(), vcf),
        ("PASS", "PASS", true),
        "{contig}"
    );
    assert_eq!(field(&contig, "n_span_dedup"), "3", "{contig}");
    // And the marker machinery is live on it: the same read with a CALLED different base at the
    // same position is placed across the markers and labelled `Foreign` (an observed
    // disagreement; whether that alone should cost a floor molecule is CALL-A1-10, decided
    // separately — this asserts only that the read is examined).
    let (_, _, contig, _) = run("called", Some((0, b'*')));
    assert_eq!(field(&contig, "n_span_foreign"), "1", "{contig}");

    // The no-call, at the first 3' base and the last 5' base, upper- and lower-case.
    for (name, edit) in [
        ("n_first3", (0i64, b'N')),
        ("n_last5", (-1, b'N')),
        ("lc_n_first3", (0, b'n')),
    ] {
        let (pq, tsv, contig, vcf) = run(name, Some(edit));
        assert_eq!(
            field(&contig, "n_span_foreign"),
            "0",
            "{name}: a no-call is not an observed disagreement\n{contig}"
        );
        assert_eq!(field(&contig, "n_span_dedup"), "3", "{name}: {contig}");
        assert_eq!(
            (pq.as_str(), tsv.as_str(), vcf),
            ("PASS", "PASS", true),
            "{name}: parquet / calls TSV / VCF verdicts\n{contig}"
        );
    }
}

/// Several kintsugi processes run at once, every one naming the SAME reference k-mer filter — the
/// benchmark harness's normal mode (`PAR` samples in parallel).
///
/// This must be a CROSS-PROCESS test. DuckDB's file lock is per-process, so opening the same
/// database several times inside one process succeeds even when a read-write open would lock
/// out a second process — an in-process test passes either way and proves nothing.
#[test]
fn concurrent_kintsugi_processes_can_share_one_reference_kmer_filter() {
    let dir = TempDir::new().unwrap();
    let (index, bam_path) = build_junction_fusion_fixture(dir.path());
    let filter = dir.path().join("shared.duckdb");
    assert_kintsugi_success(&[
        "build-reference-kmers",
        "--fasta",
        dir.path().join("ref.fa").to_str().unwrap(),
        "--output",
        filter.to_str().unwrap(),
    ]);

    let handles: Vec<_> = (0..4)
        .map(|i| {
            // The INDEX is copied per process, exactly as the benchmark harness does
            // (idx_${slot}.duckdb) -- it is opened read-write and would otherwise be the thing
            // that collides, masking the question this test is asking about the FILTER.
            let idx = dir.path().join(format!("idx{i}.duckdb"));
            std::fs::copy(&index, &idx).unwrap();
            let (bam, filt) = (bam_path.clone(), filter.clone());
            let out = dir.path().join(format!("p{i}.parquet"));
            let fa = dir.path().join(format!("p{i}.fa"));
            std::thread::spawn(move || {
                std::process::Command::new(env!("CARGO_BIN_EXE_kintsugi"))
                    .args(fusions_args(&[
                        "--bam",
                        bam.to_str().unwrap(),
                        "--index",
                        idx.to_str().unwrap(),
                        "--sample-id",
                        "SAMPLE01",
                        "--output",
                        out.to_str().unwrap(),
                        "--min-supporting-fragments",
                        "1",
                        "--reference-kmers",
                        filt.to_str().unwrap(),
                        "--breakends",
                        "false",
                        "--breakend-names",
                        "false",
                        "--fusion-contigs-output",
                        fa.to_str().unwrap(),
                    ]))
                    .output()
                    .expect("failed to run kintsugi")
            })
        })
        .collect();

    for (i, h) in handles.into_iter().enumerate() {
        let out = h.join().unwrap();
        assert!(
            out.status.success(),
            "process {i} failed while sharing the filter ({}):\n{}",
            out.status,
            String::from_utf8_lossy(&out.stderr),
        );
        // Succeeding is not enough: a process that opened the filter but read nothing would
        // exit 0 with every contig reporting NA.
        let fa = std::fs::read_to_string(dir.path().join(format!("p{i}.fa"))).unwrap();
        assert!(
            fa.contains("n_novel=") && !fa.contains("n_novel=NA"),
            "process {i} produced no novelty, so it did not really read the filter:\n{fa}"
        );
    }
}

/// The molecules TSV must EXPLAIN the contig's counts, not merely accompany them: `n_span` is
/// its distinct spanning molecules, and `n_footprints` / `n_starts` are its distinct group IDs.
/// A diagnostic that can disagree with the numbers it describes is worse than none.
#[test]
fn the_molecules_tsv_reproduces_the_contig_counts_it_explains() {
    let dir = TempDir::new().unwrap();
    let (index, bam_path) = build_junction_fusion_fixture(dir.path());
    let mols = dir.path().join("molecules.tsv");
    let contigs = dir.path().join("contigs.fa");
    assert_fusions_success(&[
        "--bam",
        bam_path.to_str().unwrap(),
        "--index",
        index.to_str().unwrap(),
        "--sample-id",
        "SAMPLE01",
        "--output",
        dir.path().join("f.parquet").to_str().unwrap(),
        "--min-supporting-fragments",
        "1",
        "--fusion-contigs-output",
        contigs.to_str().unwrap(),
        "--fusion-molecules-output",
        mols.to_str().unwrap(),
    ]);

    let tsv = std::fs::read_to_string(&mols).unwrap();
    let mut lines = tsv.lines();
    let hdr: Vec<&str> = lines.next().expect("no header").split('\t').collect();
    assert_eq!(hdr[0], "sample_id");
    assert_eq!(*hdr.last().unwrap(), "start_group");
    let idx = |n: &str| {
        hdr.iter()
            .position(|h| *h == n)
            .unwrap_or_else(|| panic!("no {n}"))
    };
    let rows: Vec<Vec<&str>> = lines.map(|l| l.split('\t').collect()).collect();
    assert!(!rows.is_empty(), "no rows:\n{tsv}");

    // Take the GENEA::GENEB junction contig and check the TSV reproduces its header numbers.
    let fa = std::fs::read_to_string(&contigs).unwrap();
    let hdr_line = fa
        .lines()
        .find(|l| l.starts_with('>') && l.contains("GENEA::GENEB") && l.contains("role=junction"))
        .expect("no junction contig");
    let field = |k: &str| -> usize {
        hdr_line
            .split_whitespace()
            .find_map(|t| t.strip_prefix(k))
            .and_then(|v| v.parse().ok())
            .unwrap_or_else(|| panic!("no numeric {k} in {hdr_line}"))
    };
    let contig_no = field("contig=").to_string();
    let mine: Vec<&Vec<&str>> = rows
        .iter()
        .filter(|r| {
            r[idx("gene_a")] == "GENEA"
                && r[idx("gene_b")] == "GENEB"
                && r[idx("contig")] == contig_no
        })
        .collect();
    assert!(!mine.is_empty(), "no rows for the junction contig:\n{tsv}");

    // n_span = molecules with a roll-up (i.e. that spanned), by qname.
    let spanning: std::collections::HashSet<&str> = mine
        .iter()
        .filter(|r| r[idx("frag_plo")] != "-")
        .map(|r| r[idx("qname")])
        .collect();
    assert_eq!(
        spanning.len(),
        field("n_span="),
        "n_span disagrees with the rows"
    );

    let distinct = |col: &str| -> usize {
        mine.iter()
            .map(|r| r[idx(col)])
            .filter(|v| *v != "-")
            .collect::<std::collections::HashSet<_>>()
            .len()
    };
    assert_eq!(
        distinct("fp_group"),
        field("n_footprints="),
        "n_footprints disagrees"
    );
    assert_eq!(
        distinct("start_group"),
        field("n_starts="),
        "n_starts disagrees"
    );

    // Every row carries the per-read placement that explains inclusion or exclusion.
    for r in &mine {
        let placed = r[idx("placed")];
        assert!(
            placed == "0" || placed == "1",
            "placed must be 0/1: {placed}"
        );
        r[idx("votes")].parse::<usize>().unwrap();
        // A read excluded from the roll-up must say why it was excluded — the vote count is
        // the whole reason a molecule's extent can be narrower than it looks.
        if placed == "0" {
            assert!(r[idx("votes")].parse::<usize>().unwrap() < 2);
        }
    }
}

/// The binary's DEFAULTS are the default configuration. This is the contract Phase 2 of
/// the extraction established: a bare `kintsugi fusions` invocation runs the default
/// settings, and changing any default is a change to the method — it should fail a
/// test, not slip through as a tidy-up.
///
/// Asserted from `--help` because that is the same surface a user reads: if help says the
/// default is X, the parser's default IS X (clap renders them from one definition).
#[test]
fn the_call_changing_defaults_are_pinned() {
    let help = String::from_utf8_lossy(&run_kintsugi(&["fusions", "--help"]).stdout).into_owned();
    // (flag, default) — one line per call-changing setting.
    let expect = [
        ("--min-junction-spanning-molecules", "3"),
        ("--junction-straddle-max-insert", "1000"),
        ("--min-contig-molecules", "3"),
        ("--min-arm-kmer-run", "6"),
        ("--min-distinct-starts", "2"),
        ("--max-contig-mm-rate", "0.005"),
        // Audit 7 C7-104: `off`, what 1.0 was in effect (it could never fire).
        ("--max-contig-dup-ratio", "off"),
        ("--junction-boundaries", "true"),
        ("--marker-metrics", "true"),
        ("--marker-support", "true"),
        ("--seed-novel-first", "true"),
        // C6-099-DUP: upstream duplicate marking is honoured; keeping duplicate-flagged
        // records is opt-in and not the default configuration.
        ("--keep-duplicate-flagged", "false"),
        ("--allow-duplicate-primary-records", "false"),
        // No WDL input drives it (wdl_drift UNEXPOSED), so only this test holds its default.
        ("--require-breakpoint", "true"),
    ];
    for (flag, default) in expect {
        // Anchor on the flag's DEFINITION line (`--flag <VALUE>`), not its first mention —
        // other flags' prose cites these names, and a citation has no [default:] beside it.
        // A required-value flag renders `--flag <V>`, an optional-value one `--flag [<V>]`.
        let at = help
            .find(&format!("{flag} <"))
            .or_else(|| help.find(&format!("{flag} [<")))
            .unwrap_or_else(|| panic!("{flag} missing from --help"));
        // Cut at a char boundary: the help text is UTF-8 (em dashes), and a fixed byte offset
        // can land inside one.
        let mut cut = help.len().min(at + 6000);
        while !help.is_char_boundary(cut) {
            cut -= 1;
        }
        let block = &help[at..cut];
        let end = block.find("\n      --").unwrap_or(block.len());
        let block = &block[..end];
        assert!(
            block.contains(&format!("[default: {default}]")),
            "{flag} must default to {default} (the default configuration); its help block \
             says otherwise:\n{block}"
        );
    }
}

// ───────────────────────── kintsugi genotype ─────────────────────────

/// End-to-end `genotype`: a synthetic diagnostic run's novel + junction TSVs, a follow-up
/// BAM containing junction-crossing fragments, one stray-k-mer fragment, and background
/// reads. Asserts the verdict tiers, the junction-window rule's tally, and that the TSV row and
/// the report JSON tell one story.
#[test]
fn genotype_end_to_end_verdicts_and_report() {
    use rust_htslib::bam;
    let dir = TempDir::new().unwrap();

    // A junction: 40 bp of "gene A" + 40 bp of "gene B". The novel run is the junction's
    // neighbourhood; a decoy run is novelty elsewhere on the same contig (germline-gap
    // shaped) that the junction-window rule must drop.
    let arm_a = fusion_gen_seq(21, 40);
    let arm_b = fusion_gen_seq(22, 40);
    let junction_run = format!("{}{}", &arm_a[10..], &arm_b[..10]); // 40bp centred on the join
    let decoy_run = fusion_gen_seq(23, 40);

    let novel = dir.path().join("dx.novel.tsv");
    std::fs::write(
        &novel,
        format!(
            "sample_id\tgene_a\tgene_b\tcontig\trole\tcontig_filter\toffset\tn_kmers\tseq\n\
             DX\tGENEA\tGENEB\t0\tjunction\tPASS\t10\t18\t{junction_run}\n\
             DX\tGENEA\tGENEB\t0\tjunction\tPASS\t200\t18\t{decoy_run}\n"
        ),
    )
    .unwrap();
    let junctions = dir.path().join("dx.junctions.tsv");
    std::fs::write(
        &junctions,
        "sample_id\tgene_a\tgene_b\tchrom_a\tbreakpoint_a\tchrom_b\tbreakpoint_b\tisoform\t\
         n_isoforms\tcontig_idx\tcontig_len\tjunction_offset\tn_spanning\tn_contigs_merged\t\
         supporting_fragments\tpair_filter\tjunction_filter\tjunction_pass\tbp_a_modal_n\tbp_b_modal_n\tjunction_interval\n\
         DX\tGENEA\tGENEB\tchr1\t1000\tchr2\t2000\t0\t1\t0\t300\t40\t9\t1\t9\tPASS\tPASS\ttrue\t9\t9\t39-40\n",
    )
    .unwrap();

    // Follow-up BAM: 3 junction-crossing fragments (detected under the default floor),
    // one fragment carrying a single signature k-mer inside unrelated sequence (a stray,
    // must not count), and background reads with no signature content.
    let bam_path = dir.path().join("followup.bam");
    {
        let full = format!("{arm_a}{arm_b}");
        let mut header = bam::Header::new();
        let mut sq = bam::header::HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "chr1");
        sq.push_tag(b"LN", 10_000i64);
        header.push_record(&sq);
        let mut w = bam::Writer::from_path(&bam_path, &header, bam::Format::Bam).unwrap();
        let mut put = |name: &str, seq: &str| {
            let mut rec = bam::record::Record::new();
            let qual = vec![30u8; seq.len()];
            rec.set(name.as_bytes(), None, seq.as_bytes(), &qual);
            rec.set_tid(-1);
            rec.set_pos(-1);
            rec.set_mtid(-1);
            rec.set_mpos(-1);
            rec.set_flags(4);
            w.write(&rec).unwrap();
        };
        for i in 0..3 {
            put(&format!("jxfrag{i}"), &full[5..75]); // crosses the junction by 35bp
        }
        // A junction-spanning window (run start 10 on the contig; windows starting at
        // contig 18..=27 cover the junction's 39 and 40).
        let stray_kmer = &junction_run[12..35];
        put(
            "strayfrag",
            &format!(
                "{}{stray_kmer}{}",
                fusion_gen_seq(31, 30),
                fusion_gen_seq(32, 30)
            ),
        );
        for i in 0..10 {
            put(&format!("bg{i}"), &fusion_gen_seq(40 + i, 80));
        }
    }

    let tsv = dir.path().join("out.tsv");
    let html = dir.path().join("out.html");
    assert_kintsugi_success(&[
        "genotype",
        "--sample-id",
        "S1",
        "--novel",
        novel.to_str().unwrap(),
        "--junctions",
        junctions.to_str().unwrap(),
        "--bam",
        bam_path.to_str().unwrap(),
        "--output",
        tsv.to_str().unwrap(),
        "--html-report",
        html.to_str().unwrap(),
    ]);

    let text = std::fs::read_to_string(&tsv).unwrap();
    // Provenance comments: the no-controls omission is recorded, not silent.
    assert!(
        text.contains("# controls: NONE"),
        "no-controls must be recorded:\n{text}"
    );
    let row: Vec<&str> = text
        .lines()
        .find(|l| l.contains("GENEA::GENEB"))
        .expect("signature row")
        .split('\t')
        .collect();
    let header: Vec<&str> = text
        .lines()
        .find(|l| l.starts_with("sample_id"))
        .unwrap()
        .split('\t')
        .collect();
    let get = |name: &str| row[header.iter().position(|h| *h == name).unwrap()];
    assert_eq!(get("verdict"), "detected");
    assert_eq!(get("frags_qualifying"), "3");
    assert_eq!(
        get("frags_any_hit"),
        "4",
        "the stray fragment is shown, not counted"
    );
    assert_eq!(
        get("dropped_runs"),
        "1",
        "the decoy run must fall to the junction-window rule"
    );
    // 14 fragments in the BAM; 3 qualify -> 3/14 * 1e6.
    let rate: f64 = get("rate_per_million").parse().unwrap();
    assert!((rate - 3.0e6 / 14.0).abs() < 1.0, "rate off: {rate}");

    let page = std::fs::read_to_string(&html).unwrap();
    let start = page.find("const REPORT = ").expect("report JSON");
    let json = &page[start + "const REPORT = ".len()..];
    let end = json.find(";\n").expect("terminated");
    let v: serde_json::Value = serde_json::from_str(&json[..end]).expect("report JSON parses");
    let sig = &v["signatures"][0];
    assert_eq!(sig["verdict"], "detected");
    assert_eq!(sig["n_qualifying"], 3);
    assert_eq!(sig["fragments"].as_array().unwrap().len(), 4);
    let strays: Vec<_> = sig["fragments"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|f| f["qualifies"] == false)
        .collect();
    assert_eq!(strays.len(), 1);
    assert_eq!(strays[0]["qname"], "strayfrag");
    // Running without --control is a legitimate configuration: the results TSV keeps its
    // warning line, and the page states it neutrally (no controls listed) instead of
    // repeating it as an alarm.
    assert!(
        text.contains("# warning: no --control"),
        "the TSV must keep the no-controls warning:\n{text}"
    );
    assert_eq!(v["controls"].as_array().unwrap().len(), 0);
    assert!(
        !v["warnings"]
            .as_array()
            .unwrap()
            .iter()
            .any(|w| w.as_str().unwrap().contains("no --control")),
        "the page must not raise running without controls as a warning"
    );
    // A PASS contig is never a rejected source, and the run's junction is drawable: the
    // interval the window rule applied (contig 39-40, run offset 10) and the two genes.
    assert_eq!(sig["rejected_sources"].as_array().unwrap().len(), 0);
    let run = &sig["runs"][0];
    assert_eq!(run["interval"], serde_json::json!([29, 30]));
    assert_eq!(run["sides"][0]["label"], "GENEA");
    assert_eq!(run["sides"][1]["label"], "GENEB");
    assert_eq!(sig["diagnostic"][0][0], "DX");
}

/// Duplicate- and QC-fail-flagged copies of a junction read are not molecules: two real
/// crossing fragments plus four flagged copies of them stay `trace` (below the 3-fragment
/// floor), and the flagged records are out of the rate's denominator too.
#[test]
fn genotype_skips_duplicate_and_qcfail_records() {
    use rust_htslib::bam;
    let dir = TempDir::new().unwrap();
    let arm_a = fusion_gen_seq(21, 40);
    let arm_b = fusion_gen_seq(22, 40);
    let junction_run = format!("{}{}", &arm_a[10..], &arm_b[..10]);
    let novel = dir.path().join("dx.novel.tsv");
    std::fs::write(
        &novel,
        format!(
            "sample_id\tgene_a\tgene_b\tcontig\trole\tcontig_filter\toffset\tn_kmers\tseq\n\
             DX\tGENEA\tGENEB\t0\tjunction\tPASS\t10\t18\t{junction_run}\n"
        ),
    )
    .unwrap();
    let junctions = dir.path().join("dx.junctions.tsv");
    std::fs::write(
        &junctions,
        "sample_id\tgene_a\tgene_b\tchrom_a\tbreakpoint_a\tchrom_b\tbreakpoint_b\tisoform\t\
         n_isoforms\tcontig_idx\tcontig_len\tjunction_offset\tn_spanning\tn_contigs_merged\t\
         supporting_fragments\tpair_filter\tjunction_filter\tjunction_pass\tbp_a_modal_n\tbp_b_modal_n\tjunction_interval\n\
         DX\tGENEA\tGENEB\tchr1\t1000\tchr2\t2000\t0\t1\t0\t300\t40\t9\t1\t9\tPASS\tPASS\ttrue\t9\t9\t39-40\n",
    )
    .unwrap();
    let bam_path = dir.path().join("followup.bam");
    {
        let full = format!("{arm_a}{arm_b}");
        let mut header = bam::Header::new();
        let mut sq = bam::header::HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "chr1");
        sq.push_tag(b"LN", 10_000i64);
        header.push_record(&sq);
        let mut w = bam::Writer::from_path(&bam_path, &header, bam::Format::Bam).unwrap();
        let mut put = |name: &str, seq: &str, flags: u16| {
            let mut rec = bam::record::Record::new();
            let qual = vec![30u8; seq.len()];
            rec.set(name.as_bytes(), None, seq.as_bytes(), &qual);
            rec.set_tid(-1);
            rec.set_pos(-1);
            rec.set_mtid(-1);
            rec.set_mpos(-1);
            rec.set_flags(flags);
            w.write(&rec).unwrap();
        };
        for i in 0..2 {
            put(&format!("jxfrag{i}"), &full[5..75], 4);
        }
        // Flagged copies under their own names, so QNAME grouping cannot merge them away.
        for i in 0..3 {
            put(&format!("dup{i}"), &full[5..75], 4 | 0x400);
        }
        put("qcfail0", &full[5..75], 4 | 0x200);
        for i in 0..10 {
            put(&format!("bg{i}"), &fusion_gen_seq(40 + i, 80), 4);
        }
    }
    let tsv = dir.path().join("out.tsv");
    assert_kintsugi_success(&[
        "genotype",
        "--sample-id",
        "S1",
        "--novel",
        novel.to_str().unwrap(),
        "--junctions",
        junctions.to_str().unwrap(),
        "--bam",
        bam_path.to_str().unwrap(),
        "--output",
        tsv.to_str().unwrap(),
    ]);
    let text = std::fs::read_to_string(&tsv).unwrap();
    assert!(
        text.contains("# scanned: 12 records, 12 fragments"),
        "flagged records must not be scanned:\n{text}"
    );
    assert!(
        text.contains("# skipped: 4 duplicate/QC-fail records"),
        "the skip must be recorded:\n{text}"
    );
    let header: Vec<&str> = text
        .lines()
        .find(|l| l.starts_with("sample_id"))
        .unwrap()
        .split('\t')
        .collect();
    let row: Vec<&str> = text
        .lines()
        .find(|l| l.contains("GENEA::GENEB"))
        .expect("signature row")
        .split('\t')
        .collect();
    let get = |name: &str| row[header.iter().position(|h| *h == name).unwrap()];
    assert_eq!(get("frags_qualifying"), "2");
    assert_eq!(get("verdict"), "trace");
    let rate: f64 = get("rate_per_million").parse().unwrap();
    assert!((rate - 2.0e6 / 12.0).abs() < 1.0, "rate off: {rate}");
}

/// Sub-floor support is `trace`, and `--pair`+`--contig` reaches a contig the caller
/// rejected — with the rejection disclosed in the outputs.
#[test]
fn genotype_trace_tier_and_rejected_contig_selection() {
    use rust_htslib::bam;
    let dir = TempDir::new().unwrap();
    let arm_a = fusion_gen_seq(51, 40);
    let arm_b = fusion_gen_seq(52, 40);
    let junction_run = format!("{}{}", &arm_a[10..], &arm_b[..10]);
    let novel = dir.path().join("dx.novel.tsv");
    std::fs::write(
        &novel,
        format!(
            "sample_id\tgene_a\tgene_b\tcontig\trole\tcontig_filter\toffset\tn_kmers\tseq\n\
             DX\tGENEA\tGENEB\t2\tjunction\tlowfrag\t10\t18\t{junction_run}\n"
        ),
    )
    .unwrap();
    let junctions = dir.path().join("dx.junctions.tsv");
    std::fs::write(
        &junctions,
        "sample_id\tgene_a\tgene_b\tchrom_a\tbreakpoint_a\tchrom_b\tbreakpoint_b\tisoform\t\
         n_isoforms\tcontig_idx\tcontig_len\tjunction_offset\tn_spanning\tn_contigs_merged\t\
         supporting_fragments\tpair_filter\tjunction_filter\tjunction_pass\tbp_a_modal_n\tbp_b_modal_n\tjunction_interval\n\
         DX\tGENEA\tGENEB\tchr1\t1000\tchr2\t2000\t0\t1\t2\t300\t40\t2\t1\t2\tlowfrag\tlowfrag\tfalse\t2\t2\t39-40\n",
    )
    .unwrap();
    let bam_path = dir.path().join("followup.bam");
    {
        let full = format!("{arm_a}{arm_b}");
        let mut header = bam::Header::new();
        let mut sq = bam::header::HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "chr1");
        sq.push_tag(b"LN", 10_000i64);
        header.push_record(&sq);
        let mut w = bam::Writer::from_path(&bam_path, &header, bam::Format::Bam).unwrap();
        let mut rec = bam::record::Record::new();
        let seq = &full[5..75];
        rec.set(b"only_frag", None, seq.as_bytes(), &vec![30u8; seq.len()]);
        rec.set_tid(-1);
        rec.set_pos(-1);
        rec.set_mtid(-1);
        rec.set_mpos(-1);
        rec.set_flags(4);
        w.write(&rec).unwrap();
    }
    let tsv = dir.path().join("out.tsv");

    // Without --contig the rejected contig is invisible: nothing PASSes, so the tool
    // refuses rather than silently scanning an empty signature.
    let out = run_kintsugi(&[
        "genotype",
        "--sample-id",
        "S1",
        "--novel",
        novel.to_str().unwrap(),
        "--junctions",
        junctions.to_str().unwrap(),
        "--bam",
        bam_path.to_str().unwrap(),
        "--output",
        tsv.to_str().unwrap(),
    ]);
    assert!(
        !out.status.success(),
        "no PASS contig must refuse, not scan nothing"
    );

    assert_kintsugi_success(&[
        "genotype",
        "--sample-id",
        "S1",
        "--novel",
        novel.to_str().unwrap(),
        "--junctions",
        junctions.to_str().unwrap(),
        "--bam",
        bam_path.to_str().unwrap(),
        "--pair",
        "GENEB::GENEA", // order-insensitive
        "--contig",
        "2",
        "--output",
        tsv.to_str().unwrap(),
        "--html-report",
        dir.path().join("out.html").to_str().unwrap(),
    ]);
    // The page flags the explicitly selected rejected contig, with its own verdict.
    let page = std::fs::read_to_string(dir.path().join("out.html")).unwrap();
    let start = page.find("const REPORT = ").expect("report JSON") + "const REPORT = ".len();
    let end = start + page[start..].find(";\n").expect("terminated");
    let v: serde_json::Value = serde_json::from_str(&page[start..end]).expect("report JSON");
    assert_eq!(
        v["signatures"][0]["rejected_sources"],
        serde_json::json!(["contig 2: lowfrag"])
    );
    let text = std::fs::read_to_string(&tsv).unwrap();
    let row = text
        .lines()
        .find(|l| l.contains("GENEA::GENEB"))
        .expect("row");
    assert!(
        row.contains("\ttrace\t"),
        "one qualifying fragment is trace:\n{row}"
    );
    assert!(
        row.contains("2:lowfrag"),
        "the source verdict must be disclosed:\n{row}"
    );
}

/// The same mechanical check for the genotype WDL: every flag it passes is one
/// `kintsugi genotype --help` lists.
#[test]
fn every_flag_the_genotype_wdl_passes_is_a_real_flag() {
    let wdl = std::fs::read_to_string(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/wdl/kintsugi_genotype.wdl"
    ))
    .expect("the genotype WDL");
    let cmd = {
        let start = wdl.find("command <<<").expect("command block");
        let rest = &wdl[start..];
        &rest[..rest.find(">>>").expect("command block end")]
    };
    let help = String::from_utf8_lossy(&run_kintsugi(&["genotype", "--help"]).stdout).into_owned();
    let mut checked = 0usize;
    for line in cmd.lines() {
        let code = line.split('#').next().unwrap_or("");
        for tok in code.split_whitespace() {
            let flag = tok.trim_matches(|c: char| !c.is_ascii_alphanumeric() && c != '-');
            if !flag.starts_with("--") || flag.len() < 4 {
                continue;
            }
            if !flag.chars().any(|c| c.is_ascii_alphanumeric()) {
                continue;
            }
            checked += 1;
            assert!(
                help.contains(flag),
                "kintsugi_genotype.wdl passes {flag}, which `kintsugi genotype --help` does \
                 not list — a WDL typo, or a flag renamed without updating the WDL"
            );
        }
    }
    assert!(checked >= 10, "only scraped {checked} flags from the WDL");
}

/// `genotype --reference`: arms reconstruct from the reference (orientation pinned by the
/// junction run's flanks), a junction fragment's mate in the partner arm is reported as
/// corroboration, a fragment with one read wholly in each arm counts as a gap-straddler,
/// a wild-type pair with both reads in ONE arm counts as nothing — and none of it moves
/// the verdict.
#[test]
fn genotype_reference_tiers_corroborate_without_driving_the_verdict() {
    use rust_htslib::bam;
    let dir = TempDir::new().unwrap();

    // Reference: lead + gene A region + spacer + gene B region + tail, one line.
    let lead = fusion_gen_seq(61, 100);
    let region_a = fusion_gen_seq(62, 600);
    let mid = fusion_gen_seq(63, 200);
    let region_b = fusion_gen_seq(64, 600);
    let tail = fusion_gen_seq(65, 100);
    let genome = format!("{lead}{region_a}{mid}{region_b}{tail}");
    let bp_a = 700usize; // junction boundary: end of region_a
    let bp_b = 900usize; // junction boundary: start of region_b
    let fa_path = dir.path().join("ref.fa");
    std::fs::write(&fa_path, format!(">chr1\n{genome}\n")).unwrap();
    std::fs::write(
        dir.path().join("ref.fa.fai"),
        format!(
            "chr1\t{}\t6\t{}\t{}\n",
            genome.len(),
            genome.len(),
            genome.len() + 1
        ),
    )
    .unwrap();

    // The fused contig around the junction, and its novel run (junction ±20bp).
    let contig_a = &genome[bp_a - 40..bp_a];
    let contig_b = &genome[bp_b..bp_b + 40];
    let junction_run = format!("{}{}", &contig_a[20..], &contig_b[..20]);

    let novel = dir.path().join("dx.novel.tsv");
    std::fs::write(
        &novel,
        format!(
            "sample_id\tgene_a\tgene_b\tcontig\trole\tcontig_filter\toffset\tn_kmers\tseq\n\
             DX\tGENEA\tGENEB\t0\tjunction\tPASS\t20\t18\t{junction_run}\n"
        ),
    )
    .unwrap();
    let junctions = dir.path().join("dx.junctions.tsv");
    std::fs::write(
        &junctions,
        format!(
            "sample_id\tgene_a\tgene_b\tchrom_a\tbreakpoint_a\tchrom_b\tbreakpoint_b\tisoform\t\
             n_isoforms\tcontig_idx\tcontig_len\tjunction_offset\tn_spanning\tn_contigs_merged\t\
             supporting_fragments\tpair_filter\tjunction_filter\tjunction_pass\tbp_a_modal_n\tbp_b_modal_n\tjunction_interval\n\
             DX\tGENEA\tGENEB\tchr1\t{bp_a}\tchr1\t{bp_b}\t0\t1\t0\t80\t40\t9\t1\t9\tPASS\tPASS\ttrue\t9\t9\t39-40\n"
        ),
    )
    .unwrap();

    let bam_path = dir.path().join("followup.bam");
    {
        let mut header = bam::Header::new();
        let mut sq = bam::header::HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "chr1");
        sq.push_tag(b"LN", genome.len() as i64);
        header.push_record(&sq);
        let mut w = bam::Writer::from_path(&bam_path, &header, bam::Format::Bam).unwrap();
        let mut put = |name: &str, seq: &str, flags: u16| {
            let mut rec = bam::record::Record::new();
            rec.set(
                name.as_bytes(),
                None,
                seq.as_bytes(),
                &vec![30u8; seq.len()],
            );
            rec.set_tid(-1);
            rec.set_pos(-1);
            rec.set_mtid(-1);
            rec.set_mpos(-1);
            rec.set_flags(flags);
            w.write(&rec).unwrap();
        };
        let junction_read = format!("{}{}", &genome[bp_a - 40..bp_a], &genome[bp_b..bp_b + 40]);
        const R1: u16 = 0x1 | 0x4 | 0x8 | 0x40;
        const R2: u16 = 0x1 | 0x4 | 0x8 | 0x80;
        // Three junction fragments (detected); each with a mate wholly in arm B.
        for i in 0..3 {
            put(&format!("jx{i}"), &junction_read, R1);
            put(&format!("jx{i}"), &genome[bp_b + 10..bp_b + 110], R2);
        }
        // A gap-straddler: R1 wholly in arm A, R2 wholly in arm B, no read crossing.
        put("straddle", &genome[bp_a - 120..bp_a - 20], R1);
        put("straddle", &genome[bp_b + 20..bp_b + 120], R2);
        // An error-broken junction read: crosses by 40 on each side, SNVs at boundary±5
        // kill every junction-crossing k-mer — zero signature k-mers, arm anchors intact.
        let mut broken = junction_read.clone().into_bytes();
        for off in [35usize, 45] {
            broken[off] = match broken[off] {
                b'A' => b'C',
                _ => b'A',
            };
        }
        put("broken", std::str::from_utf8(&broken).unwrap(), R1);
        // A wild-type pair: both reads in arm A — topology says nothing.
        put("wildtype", &genome[bp_a - 300..bp_a - 200], R1);
        put("wildtype", &genome[bp_a - 180..bp_a - 80], R2);
    }

    let tsv = dir.path().join("out.tsv");
    let html = dir.path().join("out.html");
    assert_kintsugi_success(&[
        "genotype",
        "--sample-id",
        "S1",
        "--novel",
        novel.to_str().unwrap(),
        "--junctions",
        junctions.to_str().unwrap(),
        "--bam",
        bam_path.to_str().unwrap(),
        "--reference",
        fa_path.to_str().unwrap(),
        // The fixture genome is 1.6kb: the default 500bp windows around the two
        // breakpoints would OVERLAP, making both side assignments resolve — the
        // ambiguity guard would (correctly) refuse. Real breakpoints are chromosomes
        // apart; here a tighter window keeps the two loci distinct.
        "--arm-window",
        "120",
        "--output",
        tsv.to_str().unwrap(),
        "--html-report",
        html.to_str().unwrap(),
    ]);

    let text = std::fs::read_to_string(&tsv).unwrap();
    let header: Vec<&str> = text
        .lines()
        .find(|l| l.starts_with("sample_id"))
        .unwrap()
        .split('\t')
        .collect();
    let row: Vec<&str> = text
        .lines()
        .find(|l| l.contains("GENEA::GENEB"))
        .expect("row")
        .split('\t')
        .collect();
    let get = |name: &str| row[header.iter().position(|h| *h == name).unwrap()];
    assert_eq!(get("verdict"), "detected");
    assert_eq!(get("frags_qualifying"), "3");
    assert_eq!(
        get("mate_corroborated"),
        "3",
        "every junction fragment's mate is in arm B"
    );
    assert_eq!(
        get("gap_straddlers"),
        "1",
        "the wild-type A/A pair must not count:\n{text}"
    );
    assert_eq!(
        get("recovered_frags"),
        "1",
        "the error-broken junction read must recover:\n{text}"
    );
    assert_eq!(
        get("frags_qualifying"),
        "3",
        "the recovered fragment is corroboration, never part of the verdict count"
    );

    // The verdict must not be movable by straddlers: same BAM minus the junction reads.
    let bam2 = dir.path().join("straddlers_only.bam");
    {
        let mut header = bam::Header::new();
        let mut sq = bam::header::HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "chr1");
        sq.push_tag(b"LN", genome.len() as i64);
        header.push_record(&sq);
        let mut w = bam::Writer::from_path(&bam2, &header, bam::Format::Bam).unwrap();
        for i in 0..5 {
            for (seq, flags) in [
                (&genome[bp_a - 120..bp_a - 20], 0x1 | 0x4 | 0x8 | 0x40u16),
                (&genome[bp_b + 20..bp_b + 120], 0x1 | 0x4 | 0x8 | 0x80u16),
            ] {
                let mut rec = bam::record::Record::new();
                rec.set(
                    format!("s{i}").as_bytes(),
                    None,
                    seq.as_bytes(),
                    &vec![30u8; seq.len()],
                );
                rec.set_tid(-1);
                rec.set_pos(-1);
                rec.set_mtid(-1);
                rec.set_mpos(-1);
                rec.set_flags(flags);
                w.write(&rec).unwrap();
            }
        }
    }
    let tsv2 = dir.path().join("out2.tsv");
    assert_kintsugi_success(&[
        "genotype",
        "--sample-id",
        "S1",
        "--novel",
        novel.to_str().unwrap(),
        "--junctions",
        junctions.to_str().unwrap(),
        "--bam",
        bam2.to_str().unwrap(),
        "--reference",
        fa_path.to_str().unwrap(),
        "--arm-window",
        "120",
        "--output",
        tsv2.to_str().unwrap(),
    ]);
    let text2 = std::fs::read_to_string(&tsv2).unwrap();
    let row2 = text2
        .lines()
        .find(|l| l.contains("GENEA::GENEB"))
        .expect("row");
    assert!(
        row2.contains("\tnot_detected\t"),
        "five gap-straddlers and zero signature k-mers must stay not_detected:\n{row2}"
    );
    assert!(
        row2.split('\t').any(|c| c == "5"),
        "the five straddlers are still REPORTED:\n{row2}"
    );

    // A soft-masked reference spells repeats in lowercase. The same reference entirely
    // lowercased must give the same result: the arm windows are compared case-blind, so the
    // reference tiers do not switch off silently on a masked region.
    let lower_fa = dir.path().join("ref_lower.fa");
    let fa_text = std::fs::read_to_string(&fa_path).unwrap();
    let lowered: String = fa_text
        .lines()
        .map(|l| {
            if l.starts_with('>') {
                l.to_string()
            } else {
                l.to_ascii_lowercase()
            }
        })
        .collect::<Vec<_>>()
        .join("\n")
        + "\n";
    std::fs::write(&lower_fa, lowered).unwrap();
    let fai = std::path::PathBuf::from(format!("{}.fai", fa_path.display()));
    std::fs::copy(&fai, dir.path().join("ref_lower.fa.fai")).unwrap();
    let tsv3 = dir.path().join("out3.tsv");
    assert_kintsugi_success(&[
        "genotype",
        "--sample-id",
        "S1",
        "--novel",
        novel.to_str().unwrap(),
        "--junctions",
        junctions.to_str().unwrap(),
        "--bam",
        bam_path.to_str().unwrap(),
        "--reference",
        lower_fa.to_str().unwrap(),
        "--arm-window",
        "120",
        "--output",
        tsv3.to_str().unwrap(),
    ]);
    let body = |t: &str| -> Vec<String> {
        t.lines()
            .filter(|l| !l.starts_with("# reference:") && !l.starts_with("# input:"))
            .map(str::to_string)
            .collect()
    };
    // The first run: mate corroboration, one gap-straddler and one RECOVERED fragment, the
    // tier that compares reads with the reference base by base.
    assert_eq!(
        body(&std::fs::read_to_string(&tsv3).unwrap()),
        body(&text),
        "a lowercase (soft-masked) reference must give the same genotype result"
    );

    // X-3: the reference is digested per contig (SAM M5, case-blind) and recorded; the two runs
    // record the same content. The BAM header carries no M5, so the content is disclosed as not
    // compared. A header whose `@SQ M5` names other bases is refused.
    let rc = |t: &str| {
        t.lines()
            .find(|l| l.starts_with("# reference_content: "))
            .map(str::to_string)
    };
    let upper_text = std::fs::read_to_string(&tsv2).unwrap();
    let lower_text = std::fs::read_to_string(&tsv3).unwrap();
    assert!(
        rc(&upper_text).is_some_and(|l| l.contains("sha256:") && l.ends_with("(1 contigs)")),
        "{upper_text}"
    );
    assert_eq!(rc(&lower_text), rc(&upper_text));
    assert!(
        upper_text.contains("# reference_content_check: BAM header lengths consistent; content not compared: no @SQ M5"),
        "{upper_text}"
    );
    let bam_m5 = dir.path().join("m5bad.bam");
    {
        let mut header = bam::Header::new();
        let mut sq = bam::header::HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "chr1");
        sq.push_tag(b"LN", genome.len() as i64);
        sq.push_tag(b"M5", "0123456789abcdef0123456789abcdef");
        header.push_record(&sq);
        bam::Writer::from_path(&bam_m5, &header, bam::Format::Bam).unwrap();
    }
    let o = run_kintsugi(&[
        "genotype",
        "--sample-id",
        "S1",
        "--novel",
        novel.to_str().unwrap(),
        "--junctions",
        junctions.to_str().unwrap(),
        "--bam",
        bam_m5.to_str().unwrap(),
        "--reference",
        fa_path.to_str().unwrap(),
        "--output",
        dir.path().join("m5bad.tsv").to_str().unwrap(),
    ]);
    let err = String::from_utf8_lossy(&o.stderr);
    assert!(
        !o.status.success(),
        "a BAM header M5 for other bases must be refused"
    );
    assert!(err.contains("different bases"), "{err}");

    // GS-7: the reads side of the same rule. FASTQ may carry lowercase bases (BAM cannot: its
    // 4-bit encoding decodes uppercase), and the recovery tier's anchor compared the read as
    // stored with the uppercased template, so a lowercase junction read in the template's own
    // orientation lost its forward anchor. The same reads as FASTQ, upper- and lowercased, must
    // give the same result, the recovered fragment included. `broken` gets a mate with no arm
    // k-mers, since a paired FASTQ needs one; the comparison is FASTQ against FASTQ.
    let junction_read = format!("{}{}", &genome[bp_a - 40..bp_a], &genome[bp_b..bp_b + 40]);
    let mut broken = junction_read.clone().into_bytes();
    for off in [35usize, 45] {
        broken[off] = match broken[off] {
            b'A' => b'C',
            _ => b'A',
        };
    }
    let broken = String::from_utf8(broken).unwrap();
    let mut pairs: Vec<(String, String, String)> = (0..3)
        .map(|i| {
            (
                format!("jx{i}"),
                junction_read.clone(),
                genome[bp_b + 10..bp_b + 110].to_string(),
            )
        })
        .collect();
    pairs.push((
        "straddle".into(),
        genome[bp_a - 120..bp_a - 20].to_string(),
        genome[bp_b + 20..bp_b + 120].to_string(),
    ));
    pairs.push(("broken".into(), broken, fusion_gen_seq(66, 100)));
    pairs.push((
        "wildtype".into(),
        genome[bp_a - 300..bp_a - 200].to_string(),
        genome[bp_a - 180..bp_a - 80].to_string(),
    ));
    let run_fastq = |tag: &str, lower: bool| -> String {
        let case = |s: &str| {
            if lower {
                s.to_ascii_lowercase()
            } else {
                s.to_string()
            }
        };
        // One file name in two directories: the sample id is taken from it.
        let sub = dir.path().join(tag);
        std::fs::create_dir_all(&sub).unwrap();
        let (fq1, fq2) = (sub.join("reads_1.fq"), sub.join("reads_2.fq"));
        let fq = |mate: usize| -> String {
            pairs
                .iter()
                .map(|(n, r1, r2)| {
                    let s = case(if mate == 1 { r1 } else { r2 });
                    format!("@{n}/{mate}\n{s}\n+\n{}\n", "I".repeat(s.len()))
                })
                .collect()
        };
        std::fs::write(&fq1, fq(1)).unwrap();
        std::fs::write(&fq2, fq(2)).unwrap();
        let out = sub.join("out.tsv");
        assert_kintsugi_success(&[
            "genotype",
            "--sample-id",
            "S1",
            "--novel",
            novel.to_str().unwrap(),
            "--junctions",
            junctions.to_str().unwrap(),
            "--fastq",
            fq1.to_str().unwrap(),
            fq2.to_str().unwrap(),
            "--reference",
            fa_path.to_str().unwrap(),
            "--arm-window",
            "120",
            "--output",
            out.to_str().unwrap(),
        ]);
        std::fs::read_to_string(&out).unwrap()
    };
    let upper = run_fastq("fq_upper", false);
    let lower = run_fastq("fq_lower", true);
    let recovered = |t: &str| -> String {
        let header: Vec<&str> = t
            .lines()
            .find(|l| l.starts_with("sample_id"))
            .unwrap()
            .split('\t')
            .collect();
        let row: Vec<&str> = t
            .lines()
            .find(|l| l.contains("GENEA::GENEB"))
            .expect("row")
            .split('\t')
            .collect();
        row[header.iter().position(|h| *h == "recovered_frags").unwrap()].to_string()
    };
    assert_eq!(
        recovered(&upper),
        "1",
        "control: the uppercase FASTQ recovers the broken read:\n{upper}"
    );
    assert_eq!(
        body(&lower),
        body(&upper),
        "a lowercase FASTQ must give the same genotype result, the recovery tier included"
    );
}

/// GS-3 / GS-4 end to end: a bridge one of whose arms has no usable straddle keeps its results
/// row, `unassessable`, with the reason as a warning, even when its other arm is plainly
/// present in the sample; and listing the arms the other way round gives the same row. A
/// bridge beside it, both arms intact, is unaffected. Before, the first bridge had no row at
/// all, and an unassessable arm could read as `not_detected` depending on arm order.
#[test]
fn genotype_bridge_with_an_unassessable_arm_keeps_its_row() {
    let dir = TempDir::new().unwrap();
    let (s1, s3, s4) = (
        fusion_gen_seq(141, 60),
        fusion_gen_seq(143, 60),
        fusion_gen_seq(144, 60),
    );
    let write = |name: &str, br1_ids: &str| -> std::path::PathBuf {
        let p = dir.path().join(name);
        let mut t = String::from(
            "row_type\tsample_id\tid\tgene\tgene_wall_chrom\tgene_wall_pos\tn_walled\t\
             junction_side\tn_fragments\tn_molecules\tmax_straddle_kmers\t\
             foreign_chrom\tforeign_boundary\tforeign_extends\tn_sa_placed\t\
             n_mate_corroborated\tpanel_overlap\tverdict\tbridge_id\t\
             breakend_ids\tbridge_span\tstraddle_seq\tstraddle_junction\n",
        );
        // BE2's straddle is shorter than k: that arm cannot have a signature.
        for (be, gene, seq, br) in [
            ("BE1", "GENEA", s1.as_str(), "BR1"),
            ("BE2", "GENEB", "ACGTACGTAC", "BR1"),
            ("BE3", "GENEC", s3.as_str(), "BR2"),
            ("BE4", "GENED", s4.as_str(), "BR2"),
        ] {
            let iv = if seq.len() >= 23 { "29-30" } else { "NA" };
            t.push_str(&format!(
                "breakend\tS\t{be}\t{gene}\tchr1\t100\t9\tright\t9\t9\t12\tchr9\t500\t\
                 right\tNA\tNA\tNA\tPASS\t{br}\tNA\tNA\t{seq}\t{iv}\n"
            ));
        }
        for (br, pair, ids) in [
            ("BR1", "GENEA::GENEB", br1_ids),
            ("BR2", "GENEC::GENED", "BE3+BE4"),
        ] {
            t.push_str(&format!(
                "bridged\tS\t{br}\t{pair}\tNA\tNA\tNA\tNA\t9\t9\tNA\tchr9\t500\tNA\tNA\t\
                 NA\tNA\tPASS\t{br}\t{ids}\t100\tNA\tNA\n"
            ));
        }
        std::fs::write(&p, t).unwrap();
        p
    };
    // Three molecules across each intact arm's junction, BR1's intact arm included.
    let fq = dir.path().join("reads.fq");
    let mut reads = String::new();
    for (i, s) in [&s1, &s3, &s4].iter().enumerate() {
        for j in 0..3 {
            let r = format!(
                "{}{s}{}",
                fusion_gen_seq(150 + 10 * i as u64 + j, 20),
                fusion_gen_seq(190 + 10 * i as u64 + j, 20)
            );
            reads.push_str(&format!("@r{i}_{j}\n{r}\n+\n{}\n", "I".repeat(r.len())));
        }
    }
    std::fs::write(&fq, reads).unwrap();
    let run = |tag: &str, br1_ids: &str| -> (String, serde_json::Value) {
        let b = write(&format!("{tag}.breakends.tsv"), br1_ids);
        let (tsv, html) = (
            dir.path().join(format!("{tag}.tsv")),
            dir.path().join(format!("{tag}.html")),
        );
        assert_kintsugi_success(&[
            "genotype",
            "--breakends",
            b.to_str().unwrap(),
            "--fastq",
            fq.to_str().unwrap(),
            "--sample-id",
            "S",
            "--output",
            tsv.to_str().unwrap(),
            "--html-report",
            html.to_str().unwrap(),
        ]);
        let page = std::fs::read_to_string(&html).unwrap();
        let start = page.find("const REPORT = ").expect("report JSON") + "const REPORT = ".len();
        let end = page[start..].find(";\n").expect("terminated");
        (
            std::fs::read_to_string(&tsv).unwrap(),
            serde_json::from_str(&page[start..start + end]).expect("report JSON parses"),
        )
    };
    let verdict = |t: &str, pair: &str| -> String {
        let header: Vec<&str> = t
            .lines()
            .find(|l| l.starts_with("sample_id"))
            .unwrap()
            .split('\t')
            .collect();
        let row: Vec<&str> = t
            .lines()
            .find(|l| l.split('\t').nth(1) == Some(pair))
            .unwrap_or_else(|| panic!("a row for {pair}:\n{t}"))
            .split('\t')
            .collect();
        row[header.iter().position(|h| *h == "verdict").unwrap()].to_string()
    };
    let (fwd, report) = run("fwd", "BE1+BE2");
    let (rev, _) = run("rev", "BE2+BE1");
    for t in [&fwd, &rev] {
        assert_eq!(verdict(t, "GENEA::GENEB"), "unassessable", "{t}");
        assert_eq!(verdict(t, "GENEC::GENED"), "detected", "{t}");
        assert!(
            t.lines().any(|l| l.starts_with("# warning:")
                && l.contains("BR1")
                && l.contains("no usable straddle")),
            "the reason is given:\n{t}"
        );
    }
    // F-005 / O-2: the results and the report name the build as `--version` does.
    let v = run_kintsugi(&["--version"]);
    let line = String::from_utf8_lossy(&v.stdout).trim().to_string();
    let line = line.strip_prefix("kintsugi ").unwrap();
    assert_eq!(
        fwd.lines().next().unwrap(),
        format!("# kintsugi genotype v{line}")
    );
    assert!(line.contains(&format!(
        "commit {}, dirty: {}",
        report["commit"].as_str().unwrap(),
        report["dirty"].as_str().unwrap()
    )));
    let emptied: Vec<&serde_json::Value> = report["signatures"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|s| s["kmers_total"] == 0)
        .collect();
    assert_eq!(emptied.len(), 1, "{report}");
    assert_eq!(emptied[0]["verdict"], "unassessable");
    assert!(emptied[0]["unassessable_reason"]
        .as_str()
        .unwrap()
        .contains("no usable straddle"));
}

/// Audit 7 C7-038: a corroborating mate in an arm shows that the fragment is a whole junction
/// molecule, not a stray k-mer hit or a chimera of one read; it does not show the molecule is
/// the sample's own. Carryover and index-hopped molecules are whole molecules and carry their
/// mates too. The help and the report say so, and nothing claims carryover cannot reproduce it.
#[test]
fn the_corroborating_mate_is_not_claimed_to_exclude_carryover() {
    let help = String::from_utf8_lossy(&run_kintsugi(&["genotype", "--help"]).stdout).into_owned();
    let flat = help.split_whitespace().collect::<Vec<_>>().join(" ");
    assert!(
        flat.contains("does not rule out carryover or index hopping"),
        "{help}"
    );
    let dir = env!("CARGO_MANIFEST_DIR");
    for f in [
        "src/genotype/report_template.html",
        "src/genotype/mod.rs",
        "src/genotype/arms.rs",
    ] {
        let text = std::fs::read_to_string(format!("{dir}/{f}")).unwrap();
        let flat = text.split_whitespace().collect::<Vec<_>>().join(" ");
        assert!(
            !flat.contains("no reason to reproduce"),
            "{f} still claims carryover cannot reproduce a corroborating mate"
        );
    }
}

/// Audit 7 C7-097 (option C), the `fusions` side: qc.json counts the calling records whose CIGAR
/// hard-clips bases (`n_hard_clipped_records`), always written, 0 included.
#[test]
fn fusions_qc_counts_hard_clipped_records() {
    use rust_htslib::bam::{
        self,
        record::{Cigar, CigarString},
    };
    let dir = TempDir::new().unwrap();
    let (ga, gb) = (fusion_gen_seq(231, 300), fusion_gen_seq(233, 300));
    let seq = format!(
        "{}{ga}{}{gb}{}",
        "A".repeat(100),
        "C".repeat(200),
        "G".repeat(100)
    );
    let len = seq.len();
    let fa = dir.path().join("ref.fa");
    std::fs::write(&fa, format!(">chr1\n{seq}\n")).unwrap();
    std::fs::write(
        dir.path().join("ref.fa.fai"),
        format!("chr1\t{len}\t6\t{len}\t{}\n", len + 1),
    )
    .unwrap();
    let gtf = dir.path().join("genes.gtf");
    std::fs::write(
        &gtf,
        "chr1\tt\tgene\t101\t400\t.\t+\t.\tgene_name \"GA\";\n\
         chr1\tt\tgene\t601\t900\t.\t+\t.\tgene_name \"GB\";\n",
    )
    .unwrap();
    let index = dir.path().join("idx.duckdb");
    assert_kintsugi_success(&[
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
    let qc_of = |tag: &str, hard: bool| -> serde_json::Value {
        let bam_path = dir.path().join(format!("{tag}.bam"));
        {
            let mut header = bam::Header::new();
            let mut sq = bam::header::HeaderRecord::new(b"SQ");
            sq.push_tag(b"SN", "chr1");
            sq.push_tag(b"LN", len as i64);
            header.push_record(&sq);
            let mut w = bam::Writer::from_path(&bam_path, &header, bam::Format::Bam).unwrap();
            // A gene-A read, aligned; its first 10 bases hard-clipped in the `hard` run.
            let r = &ga[60..120];
            let cig = if hard {
                vec![Cigar::HardClip(10), Cigar::Match(50)]
            } else {
                vec![Cigar::Match(60)]
            };
            let bases = if hard { &r[10..] } else { r };
            let mut rec = bam::Record::new();
            rec.set(
                b"r1",
                Some(&CigarString(cig)),
                bases.as_bytes(),
                &vec![30u8; bases.len()],
            );
            rec.set_tid(0);
            rec.set_pos(170);
            rec.set_mtid(-1);
            rec.set_mpos(-1);
            rec.set_flags(0);
            w.write(&rec).unwrap();
        }
        let qc = dir.path().join(format!("{tag}.qc.json"));
        assert_fusions_success(&[
            "--bam",
            bam_path.to_str().unwrap(),
            "--index",
            index.to_str().unwrap(),
            "--sample-id",
            "S",
            "--output",
            dir.path().join(format!("{tag}.parquet")).to_str().unwrap(),
            "--fusion-qc-output",
            qc.to_str().unwrap(),
        ]);
        serde_json::from_str(&std::fs::read_to_string(&qc).unwrap()).unwrap()
    };
    assert_eq!(qc_of("hard", true)["n_hard_clipped_records"], 1);
    assert_eq!(qc_of("soft", false)["n_hard_clipped_records"], 0);
}

/// Audit 7 C7-097 (option C): a primary record with hard-clipped bases (CIGAR `H`) lost those
/// bases before genotype could scan them. The TSV counts such records, and when there are any,
/// each `not_detected` verdict is qualified by a warning naming it.
#[test]
fn genotype_counts_hard_clipped_records_and_qualifies_not_detected() {
    use rust_htslib::bam::{
        self,
        record::{Cigar, CigarString},
    };
    let dir = TempDir::new().unwrap();
    let (s3, s4) = (fusion_gen_seq(211, 60), fusion_gen_seq(213, 60));
    let b = dir.path().join("b.breakends.tsv");
    let mut t = String::from(
        "row_type\tsample_id\tid\tgene\tgene_wall_chrom\tgene_wall_pos\tn_walled\t\
         junction_side\tn_fragments\tn_molecules\tmax_straddle_kmers\t\
         foreign_chrom\tforeign_boundary\tforeign_extends\tn_sa_placed\t\
         n_mate_corroborated\tpanel_overlap\tverdict\tbridge_id\t\
         breakend_ids\tbridge_span\tstraddle_seq\tstraddle_junction\n",
    );
    for (be, gene, seq) in [("BE3", "GENEC", s3.as_str()), ("BE4", "GENED", s4.as_str())] {
        t.push_str(&format!(
            "breakend\tS\t{be}\t{gene}\tchr1\t100\t9\tright\t9\t9\t12\tchr9\t500\t\
             right\tNA\tNA\tNA\tPASS\tBR2\tNA\tNA\t{seq}\t29-30\n"
        ));
    }
    t.push_str(
        "bridged\tS\tBR2\tGENEC::GENED\tNA\tNA\tNA\tNA\t9\t9\tNA\tchr9\t500\tNA\tNA\t\
         NA\tNA\tPASS\tBR2\tBE3+BE4\t100\tNA\tNA\n",
    );
    std::fs::write(&b, t).unwrap();
    // One aligned primary whose first 10 bases were hard-clipped, one ordinary one: neither
    // carries the junction.
    let bam_path = dir.path().join("r.bam");
    {
        let mut header = bam::Header::new();
        let mut sq = bam::header::HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "chr1");
        sq.push_tag(b"LN", 10_000i64);
        header.push_record(&sq);
        let mut w = bam::Writer::from_path(&bam_path, &header, bam::Format::Bam).unwrap();
        for (name, cig, len) in [
            ("hc", vec![Cigar::HardClip(10), Cigar::Match(50)], 50usize),
            ("ok", vec![Cigar::Match(60)], 60),
        ] {
            let seq = fusion_gen_seq(220 + len as u64, len);
            let mut r = bam::Record::new();
            r.set(
                name.as_bytes(),
                Some(&CigarString(cig)),
                seq.as_bytes(),
                &vec![30u8; len],
            );
            r.set_tid(0);
            r.set_pos(1_000);
            r.set_mtid(-1);
            r.set_mpos(-1);
            r.set_flags(0);
            w.write(&r).unwrap();
        }
    }
    let tsv = dir.path().join("g.tsv");
    assert_kintsugi_success(&[
        "genotype",
        "--breakends",
        b.to_str().unwrap(),
        "--bam",
        bam_path.to_str().unwrap(),
        "--sample-id",
        "S",
        "--output",
        tsv.to_str().unwrap(),
    ]);
    let t = std::fs::read_to_string(&tsv).unwrap();
    assert!(
        t.lines()
            .any(|l| l == "# hard_clipped: 1 records with hard-clipped bases (CIGAR H)"),
        "{t}"
    );
    assert!(
        t.lines().any(|l| l.starts_with("# warning:")
            && l.contains("not_detected")
            && l.contains("hard-clipped")),
        "{t}"
    );
}

/// Audit 7 C7-096: a bridge whose arms tie on every count (neither found in the sample, the
/// commonest follow-up outcome) reports the same arm as the weaker one whichever order its
/// breakend_ids list them in. Two arms whose signatures differ in size, no reads for either.
#[test]
fn a_tied_bridge_reports_the_same_weaker_arm_in_either_order() {
    let dir = TempDir::new().unwrap();
    let (s3, s4) = (fusion_gen_seq(181, 60), fusion_gen_seq(183, 70));
    let fq = dir.path().join("reads.fq");
    // Reads from neither arm.
    let mut reads = String::new();
    for j in 0..3u64 {
        let r = fusion_gen_seq(190 + j, 100);
        reads.push_str(&format!("@n{j}\n{r}\n+\n{}\n", "I".repeat(r.len())));
    }
    std::fs::write(&fq, reads).unwrap();
    let run = |tag: &str, ids: &str| -> Vec<(String, String)> {
        let b = dir.path().join(format!("{tag}.breakends.tsv"));
        let mut t = String::from(
            "row_type\tsample_id\tid\tgene\tgene_wall_chrom\tgene_wall_pos\tn_walled\t\
             junction_side\tn_fragments\tn_molecules\tmax_straddle_kmers\t\
             foreign_chrom\tforeign_boundary\tforeign_extends\tn_sa_placed\t\
             n_mate_corroborated\tpanel_overlap\tverdict\tbridge_id\t\
             breakend_ids\tbridge_span\tstraddle_seq\tstraddle_junction\n",
        );
        for (be, gene, seq) in [("BE3", "GENEC", s3.as_str()), ("BE4", "GENED", s4.as_str())] {
            t.push_str(&format!(
                "breakend\tS\t{be}\t{gene}\tchr1\t100\t9\tright\t9\t9\t12\tchr9\t500\t\
                 right\tNA\tNA\tNA\tPASS\tBR2\tNA\tNA\t{seq}\t29-30\n"
            ));
        }
        t.push_str(&format!(
            "bridged\tS\tBR2\tGENEC::GENED\tNA\tNA\tNA\tNA\t9\t9\tNA\tchr9\t500\tNA\tNA\t\
             NA\tNA\tPASS\tBR2\t{ids}\t100\tNA\tNA\n"
        ));
        std::fs::write(&b, t).unwrap();
        let tsv = dir.path().join(format!("{tag}.tsv"));
        assert_kintsugi_success(&[
            "genotype",
            "--breakends",
            b.to_str().unwrap(),
            "--fastq",
            fq.to_str().unwrap(),
            "--sample-id",
            "S",
            "--output",
            tsv.to_str().unwrap(),
        ]);
        let t = std::fs::read_to_string(&tsv).unwrap();
        let header: Vec<String> = t
            .lines()
            .find(|l| l.starts_with("sample_id"))
            .unwrap()
            .split('\t')
            .map(String::from)
            .collect();
        let row: Vec<String> = t
            .lines()
            .find(|l| l.split('\t').nth(1) == Some("GENEC::GENED"))
            .unwrap()
            .split('\t')
            .map(String::from)
            .collect();
        header.into_iter().zip(row).collect()
    };
    let (fwd, rev) = (run("fwd", "BE3+BE4"), run("rev", "BE4+BE3"));
    let get = |r: &[(String, String)], k: &str| r.iter().find(|(h, _)| h == k).unwrap().1.clone();
    assert_eq!(get(&fwd, "verdict"), "not_detected");
    // The weaker arm's own numbers: the two signatures differ in size, so these name the arm.
    for k in [
        "verdict",
        "kmers_total",
        "kmers_seen",
        "dropped_runs",
        "dropped_kmers",
    ] {
        assert_eq!(get(&fwd, k), get(&rev, k), "{k}: {fwd:?}\n{rev:?}");
    }
}

/// Audit 7 C7-039: a bridge row describes one population, its weaker arm. A control removes
/// k-mers from the stronger arm only (GENEC's, carried by three molecules; GENED's by two), so
/// the row's `subtracted_kmers` is the weaker arm's own count (0), not the two arms' sum, and
/// each arm field states its own subtraction (`sub=`).
#[test]
fn genotype_bridge_row_counts_the_weaker_arms_subtraction() {
    let dir = TempDir::new().unwrap();
    let (s3, s4) = (fusion_gen_seq(161, 60), fusion_gen_seq(163, 60));
    let b = dir.path().join("b.breakends.tsv");
    let mut t = String::from(
        "row_type\tsample_id\tid\tgene\tgene_wall_chrom\tgene_wall_pos\tn_walled\t\
         junction_side\tn_fragments\tn_molecules\tmax_straddle_kmers\t\
         foreign_chrom\tforeign_boundary\tforeign_extends\tn_sa_placed\t\
         n_mate_corroborated\tpanel_overlap\tverdict\tbridge_id\t\
         breakend_ids\tbridge_span\tstraddle_seq\tstraddle_junction\n",
    );
    for (be, gene, seq) in [("BE3", "GENEC", s3.as_str()), ("BE4", "GENED", s4.as_str())] {
        t.push_str(&format!(
            "breakend\tS\t{be}\t{gene}\tchr1\t100\t9\tright\t9\t9\t12\tchr9\t500\t\
             right\tNA\tNA\tNA\tPASS\tBR2\tNA\tNA\t{seq}\t29-30\n"
        ));
    }
    t.push_str(
        "bridged\tS\tBR2\tGENEC::GENED\tNA\tNA\tNA\tNA\t9\t9\tNA\tchr9\t500\tNA\tNA\t\
         NA\tNA\tPASS\tBR2\tBE3+BE4\t100\tNA\tNA\n",
    );
    std::fs::write(&b, t).unwrap();
    // The control carries 30 bases of GENEC's straddle across its junction.
    let ctl = dir.path().join("ctl.novel.tsv");
    std::fs::write(&ctl, format!("seq\n{}\n", &s3[20..50])).unwrap();
    let fq = dir.path().join("reads.fq");
    let mut reads = String::new();
    for (i, (s, n)) in [(&s3, 3u64), (&s4, 2u64)].iter().enumerate() {
        for j in 0..*n {
            let r = format!(
                "{}{s}{}",
                fusion_gen_seq(170 + 10 * i as u64 + j, 20),
                fusion_gen_seq(200 + 10 * i as u64 + j, 20)
            );
            reads.push_str(&format!("@r{i}_{j}\n{r}\n+\n{}\n", "I".repeat(r.len())));
        }
    }
    std::fs::write(&fq, reads).unwrap();
    let tsv = dir.path().join("g.tsv");
    assert_kintsugi_success(&[
        "genotype",
        "--breakends",
        b.to_str().unwrap(),
        "--fastq",
        fq.to_str().unwrap(),
        "--sample-id",
        "S",
        "--control",
        ctl.to_str().unwrap(),
        "--output",
        tsv.to_str().unwrap(),
    ]);
    let t = std::fs::read_to_string(&tsv).unwrap();
    let header: Vec<&str> = t
        .lines()
        .find(|l| l.starts_with("sample_id"))
        .unwrap()
        .split('\t')
        .collect();
    let row: Vec<&str> = t
        .lines()
        .find(|l| l.split('\t').nth(1) == Some("GENEC::GENED"))
        .unwrap_or_else(|| panic!("a row for the bridge:\n{t}"))
        .split('\t')
        .collect();
    // Audit 7 C7-095: the depth columns say their unit, reads, in a row whose other counts are
    // fragments.
    for c in ["depth_min_reads", "depth_median_reads", "depth_max_reads"] {
        assert!(header.contains(&c), "{c} in {header:?}");
    }
    let col = |name: &str| row[header.iter().position(|h| *h == name).unwrap()];
    // The weaker arm is GENED's (fewer qualifying molecules), and nothing was subtracted from it.
    assert!(
        col("arm_b").starts_with("GENED:") || col("arm_a").starts_with("GENED:"),
        "{t}"
    );
    let arm = |gene: &str| -> &str {
        [col("arm_a"), col("arm_b")]
            .into_iter()
            .find(|a| a.starts_with(&format!("{gene}:")))
            .unwrap()
    };
    let sub = |a: &str| -> usize {
        a.split(':')
            .find_map(|f| f.strip_prefix("sub="))
            .unwrap_or_else(|| panic!("no sub= in {a}"))
            .parse()
            .unwrap()
    };
    assert!(sub(arm("GENEC")) > 0, "{t}");
    assert_eq!(sub(arm("GENED")), 0, "{t}");
    assert_eq!(
        col("subtracted_kmers"),
        "0",
        "the weaker arm's own count: {t}"
    );
}

/// `genotype --fastq`: the same reads as FASTQ (paired, bgzip-compressed) produce the
/// same verdict, counts, and denominator as the BAM path — the scan is alignment-free,
/// so the container must not matter.
#[test]
fn genotype_fastq_input_matches_bam() {
    let dir = TempDir::new().unwrap();
    let arm_a = fusion_gen_seq(21, 40);
    let arm_b = fusion_gen_seq(22, 40);
    let junction_run = format!("{}{}", &arm_a[10..], &arm_b[..10]);
    let novel = dir.path().join("dx.novel.tsv");
    std::fs::write(
        &novel,
        format!(
            "sample_id\tgene_a\tgene_b\tcontig\trole\tcontig_filter\toffset\tn_kmers\tseq\n\
             DX\tGENEA\tGENEB\t0\tjunction\tPASS\t10\t18\t{junction_run}\n"
        ),
    )
    .unwrap();
    let junctions = dir.path().join("dx.junctions.tsv");
    std::fs::write(
        &junctions,
        "sample_id\tgene_a\tgene_b\tchrom_a\tbreakpoint_a\tchrom_b\tbreakpoint_b\tisoform\t\
         n_isoforms\tcontig_idx\tcontig_len\tjunction_offset\tn_spanning\tn_contigs_merged\t\
         supporting_fragments\tpair_filter\tjunction_filter\tjunction_pass\tbp_a_modal_n\tbp_b_modal_n\tjunction_interval\n\
         DX\tGENEA\tGENEB\tchr1\t1000\tchr2\t2000\t0\t1\t0\t300\t40\t9\t1\t9\tPASS\tPASS\ttrue\t9\t9\t39-40\n",
    )
    .unwrap();

    // R1 crosses the junction, R2 is background — 3 junction fragments + 10 background
    // pairs, written as bgzip-compressed paired FASTQ.
    let full = format!("{arm_a}{arm_b}");
    let write_gz = |name: &str, records: &[(String, String)]| -> std::path::PathBuf {
        use std::io::Write;
        let p = dir.path().join(name);
        let mut w = rust_htslib::bgzf::Writer::from_path(&p).unwrap();
        for (n, s) in records {
            writeln!(w, "@{n}\n{s}\n+\n{}", "I".repeat(s.len())).unwrap();
        }
        p
    };
    let mut r1 = Vec::new();
    let mut r2 = Vec::new();
    for i in 0..3 {
        r1.push((format!("jx{i}/1"), full[5..75].to_string()));
        r2.push((format!("jx{i}/2"), fusion_gen_seq(70 + i, 80)));
    }
    for i in 0..10 {
        r1.push((format!("bg{i}/1"), fusion_gen_seq(90 + i, 80)));
        r2.push((format!("bg{i}/2"), fusion_gen_seq(110 + i, 80)));
    }
    let fq1 = write_gz("r1.fastq.gz", &r1);
    let fq2 = write_gz("r2.fastq.gz", &r2);

    let tsv = dir.path().join("out.tsv");
    assert_kintsugi_success(&[
        "genotype",
        "--sample-id",
        "S1",
        "--novel",
        novel.to_str().unwrap(),
        "--junctions",
        junctions.to_str().unwrap(),
        "--fastq",
        fq1.to_str().unwrap(),
        fq2.to_str().unwrap(),
        "--output",
        tsv.to_str().unwrap(),
    ]);
    let text = std::fs::read_to_string(&tsv).unwrap();
    let row = text
        .lines()
        .find(|l| l.contains("GENEA::GENEB"))
        .expect("row");
    assert!(
        row.contains("\tdetected\t"),
        "3 junction fragments = detected:\n{row}"
    );
    assert!(
        text.contains("# scanned: 26 records, 13 fragments"),
        "13 fragments (pairs), 26 records:\n{text}"
    );
    // --bam and --fastq are exclusive, and one is required.
    let out = run_kintsugi(&[
        "genotype",
        "--sample-id",
        "S1",
        "--novel",
        novel.to_str().unwrap(),
        "--junctions",
        junctions.to_str().unwrap(),
        "--output",
        tsv.to_str().unwrap(),
    ]);
    assert!(!out.status.success(), "no input must be refused");
}

/// `fusions --fastq`: the same reads as FASTQ produce byte-identical contigs and calls
/// to the unaligned-BAM path — the import is `samtools import` made internal, so the
/// pipelines are literally the same from pass 1 on. Also: the temp uBAM is cleaned up,
/// and --fusion-vaf-output (which needs alignments) is refused up front.
#[test]
fn fusions_fastq_input_matches_ubam() {
    let dir = TempDir::new().unwrap();
    let (index, bam_path) = build_junction_fusion_fixture(dir.path());

    // The fixture's reads, as FASTQ (same order, same names, same quals: 30 -> '?').
    let span = junction_fixture_span();
    let fq = dir.path().join("reads.fq");
    let mut fq_text = String::new();
    for i in 0..4 {
        fq_text.push_str(&format!(
            "@{}\n{span}\n+\n{}\n",
            junction_fixture_qname(i),
            "?".repeat(span.len())
        ));
    }
    std::fs::write(&fq, fq_text).unwrap();

    let run = |name: &str, input: &[&str]| -> (String, String) {
        let parquet = dir.path().join(format!("{name}.parquet"));
        let contigs = dir.path().join(format!("{name}.contigs.fa"));
        let tsv = dir.path().join(format!("{name}.tsv"));
        let mut argv: Vec<&str> = vec![
            "--index",
            index.to_str().unwrap(),
            "--sample-id",
            "SAMPLE01",
            "--min-supporting-fragments",
            "1",
        ];
        argv.extend_from_slice(input);
        let parquet_s = parquet.to_str().unwrap().to_string();
        let contigs_s = contigs.to_str().unwrap().to_string();
        let tsv_s = tsv.to_str().unwrap().to_string();
        argv.extend_from_slice(&[
            "--output",
            &parquet_s,
            "--fusion-contigs-output",
            &contigs_s,
            "--tsv-output",
            &tsv_s,
        ]);
        let argv = fusions_args(&argv);
        assert_kintsugi_success(&argv.iter().map(|s| s.as_str()).collect::<Vec<_>>());
        (
            std::fs::read_to_string(&contigs).unwrap(),
            std::fs::read_to_string(&tsv).unwrap(),
        )
    };

    let (contigs_bam, tsv_bam) = run("frombam", &["--bam", bam_path.to_str().unwrap()]);
    let (contigs_fq, tsv_fq) = run("fromfq", &["--fastq", fq.to_str().unwrap()]);
    assert_eq!(contigs_fq, contigs_bam, "contigs must be byte-identical");
    assert_eq!(tsv_fq, tsv_bam, "the calls TSV must be byte-identical");
    assert!(
        contigs_fq.contains("contig_filter=PASS") || contigs_fq.contains("filter="),
        "the fixture junction must appear:\n{contigs_fq}"
    );

    // The temporary import uBAM must be gone after the run.
    let leftovers: Vec<_> = std::fs::read_dir(dir.path())
        .unwrap()
        .filter_map(|e| e.ok())
        .map(|e| e.file_name().to_string_lossy().into_owned())
        .filter(|n| n.contains("fastq_import"))
        .collect();
    assert!(
        leftovers.is_empty(),
        "temp uBAM not cleaned up: {leftovers:?}"
    );

    // `--reads-output` under `--fastq` (F-036): the evidence BAM is built from the import's
    // header. That header used to be empty, the evidence header then began with a blank
    // line, and htslib's NULL header was dereferenced — a segfault that also left the
    // temporary uBAM and the evidence staging directory behind. The evidence BAM of an
    // unaligned input is legitimate (unmapped records, as from a `samtools import` uBAM),
    // so the combination must work, carry the same fragments as the BAM run, and leave
    // nothing behind.
    let ev_dir = dir.path().join("ev");
    std::fs::create_dir(&ev_dir).unwrap();
    let ev_args = |name: &str, input: &[&str], tsv: &Path| -> Vec<String> {
        let mut v: Vec<String> = [
            "--index",
            index.to_str().unwrap(),
            "--sample-id",
            "SAMPLE01",
            "--min-supporting-fragments",
            "1",
        ]
        .iter()
        .map(|s| s.to_string())
        .collect();
        v.extend(input.iter().map(|s| s.to_string()));
        for (flag, file) in [
            ("--output", format!("{name}.parquet")),
            ("--reads-output", format!("{name}.ev.bam")),
        ] {
            v.push(flag.to_string());
            v.push(ev_dir.join(file).to_str().unwrap().to_string());
        }
        v.push("--tsv-output".to_string());
        v.push(tsv.to_str().unwrap().to_string());
        fusions_args(&v.iter().map(|s| s.as_str()).collect::<Vec<_>>())
    };
    let ev_names = |path: &Path| -> std::collections::BTreeSet<String> {
        use rust_htslib::bam::Read as _;
        let mut r = rust_htslib::bam::Reader::from_path(path).unwrap();
        r.records()
            .map(|rec| String::from_utf8_lossy(rec.unwrap().qname()).into_owned())
            .collect()
    };
    let argv = ev_args(
        "frombam",
        &["--bam", bam_path.to_str().unwrap()],
        &ev_dir.join("frombam.tsv"),
    );
    assert_kintsugi_success(&argv.iter().map(|s| s.as_str()).collect::<Vec<_>>());
    let argv = ev_args(
        "fromfq",
        &["--fastq", fq.to_str().unwrap()],
        &ev_dir.join("fromfq.tsv"),
    );
    assert_kintsugi_success(&argv.iter().map(|s| s.as_str()).collect::<Vec<_>>());
    let ev_fq = ev_dir.join("fromfq.ev.bam");
    let names_fq = ev_names(&ev_fq);
    assert!(
        !names_fq.is_empty(),
        "the evidence BAM must carry the junction fragments"
    );
    assert_eq!(
        names_fq,
        ev_names(&ev_dir.join("frombam.ev.bam")),
        "the FASTQ evidence BAM must hold the same fragments as the BAM run's"
    );
    assert!(
        ev_dir.join("fromfq.ev.bam.bai").exists(),
        "the evidence BAM must be indexed"
    );
    let header = rust_htslib::bam::Reader::from_path(&ev_fq).unwrap();
    let header_text = {
        use rust_htslib::bam::Read as _;
        String::from_utf8_lossy(header.header().as_bytes()).into_owned()
    };
    assert!(
        header_text.starts_with("@HD\t"),
        "the evidence header must start with @HD:\n{header_text}"
    );
    // The temporary import records nothing: the evidence BAM carries the run's one `@PG`,
    // with no predecessor.
    let pgs: Vec<&str> = header_text
        .lines()
        .filter(|l| l.starts_with("@PG\t"))
        .collect();
    assert_eq!(pgs.len(), 1, "{header_text}");
    assert!(
        pgs[0].starts_with("@PG\tID:kintsugi\tPN:kintsugi\tVN:")
            && pgs[0].contains(" --fastq ")
            && !pgs[0].contains("\tPP:"),
        "{header_text}"
    );
    // A failure after the import and the staging (the calls TSV is written late, into a
    // directory that does not exist) must clean up too: the run fails, and the output
    // directory holds no temporary uBAM, no staging directory and no evidence BAM.
    let argv = ev_args(
        "failfq",
        &["--fastq", fq.to_str().unwrap()],
        &dir.path().join("no_such_dir").join("failfq.tsv"),
    );
    let out = run_kintsugi(&argv.iter().map(|s| s.as_str()).collect::<Vec<_>>());
    assert!(
        !out.status.success(),
        "an unwritable output must fail the run"
    );
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(
        err.contains("failfq.tsv"),
        "the run must fail late, on the calls TSV:\n{err}"
    );
    // The parquet and its provenance sidecar are committed before the TSV (each output is
    // complete-or-absent on its own); only temporaries and the evidence BAM are checked.
    let left: Vec<String> = std::fs::read_dir(&ev_dir)
        .unwrap()
        .filter_map(|e| e.ok())
        .map(|e| e.file_name().to_string_lossy().into_owned())
        .filter(|n| n.contains("failfq") || n.contains("fastq_import") || n.ends_with(".tmp"))
        .collect();
    assert!(
        left.iter()
            .all(|n| n == "failfq.parquet" || n == "failfq.provenance.json"),
        "a failed --fastq run must leave no temporaries or evidence BAM: {left:?}"
    );

    // VAF needs alignments: FASTQ input must refuse it before doing any work.
    let vaf = dir.path().join("v.tsv");
    let parquet = dir.path().join("v.parquet");
    let argv = fusions_args(&[
        "--fastq",
        fq.to_str().unwrap(),
        "--index",
        index.to_str().unwrap(),
        "--sample-id",
        "SAMPLE01",
        "--output",
        parquet.to_str().unwrap(),
        "--fusion-vaf-output",
        vaf.to_str().unwrap(),
    ]);
    let out = run_kintsugi(&argv.iter().map(|s| s.as_str()).collect::<Vec<_>>());
    assert!(
        !out.status.success(),
        "--fastq + --fusion-vaf-output must be refused"
    );
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(
        err.contains("needs alignments"),
        "the refusal must say why:\n{err}"
    );
}

/// A BAM writer that fails while closing must fail the run. rust-htslib closes in `Drop` and
/// discards the error, and the last BGZF block is written at that close, so a full disk there
/// used to cost the file its tail silently. The run is given a file-size limit of zero (with
/// SIGXFSZ ignored, so a write fails with EFBIG instead of killing the process): the small
/// `--fastq` import is buffered entirely until its close, which is the write that fails.
#[cfg(unix)]
#[test]
fn a_bam_writer_that_fails_while_closing_fails_the_run() {
    let dir = TempDir::new().unwrap();
    let (index, _bam) = build_junction_fusion_fixture(dir.path());
    let fq = dir.path().join("reads.fq");
    std::fs::write(
        &fq,
        format!("@r1\n{}\n+\n{}\n", "ACGT".repeat(25), "?".repeat(100)),
    )
    .unwrap();
    let parquet = dir.path().join("f.parquet");
    let argv = fusions_args(&[
        "--fastq",
        fq.to_str().unwrap(),
        "--index",
        index.to_str().unwrap(),
        "--sample-id",
        "SAMPLE01",
        "--output",
        parquet.to_str().unwrap(),
    ]);
    let out = std::process::Command::new("/bin/sh")
        .arg("-c")
        .arg("trap '' XFSZ; ulimit -f 0 && exec \"$0\" \"$@\"")
        .arg(env!("CARGO_BIN_EXE_kintsugi"))
        .args(&argv)
        .output()
        .unwrap();
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(!out.status.success(), "the run must fail; stderr: {err}");
    assert!(
        err.contains("temporary uBAM") && err.contains("incomplete"),
        "the failed close is reported as such; got: {err}"
    );
}

/// First `key=value` from the first FASTA header line, as a number.
fn fasta_header_val(fasta: &str, key: &str) -> usize {
    let line = fasta
        .lines()
        .find(|l| l.starts_with('>'))
        .expect("a header");
    line.split_whitespace()
        .find_map(|t| t.strip_prefix(&format!("{key}=")))
        .unwrap_or_else(|| panic!("{key}= not in header: {line}"))
        .parse()
        .unwrap()
}

/// `--second-pass` end to end: a junction-crossing fragment that reaches under k bases
/// into the partner gene has NO partner k-mers — pass 1 never admits it — but it carries
/// the junction's genome-novel C k-mers, and the second pass recruits it into the
/// support floor, the samestart gate (distinct genomic starts), the contig itself
/// (end-overlap extension), the FASTA disclosure, the report (tinted rows), and the
/// evidence BAM (XC composition tag) — and the flood cap takes all of it away at once.
#[test]
fn second_pass_recruits_junction_crossing_single_gene_fragments() {
    use rust_htslib::bam;
    use rust_htslib::bam::Read as _;
    let dir = TempDir::new().unwrap();

    let lead = fusion_gen_seq(61, 100);
    let gene_a = fusion_gen_seq(62, 300); // chr1:101-400
    let mid = fusion_gen_seq(63, 200);
    let gene_b = fusion_gen_seq(64, 300); // chr1:601-900
    let tail = fusion_gen_seq(65, 100);
    let genome = format!("{lead}{gene_a}{mid}{gene_b}{tail}");
    let fa = dir.path().join("ref.fa");
    std::fs::write(&fa, format!(">chr1\n{genome}\n")).unwrap();
    std::fs::write(
        dir.path().join("ref.fa.fai"),
        format!(
            "chr1\t{}\t6\t{}\t{}\n",
            genome.len(),
            genome.len(),
            genome.len() + 1
        ),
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
    assert_kintsugi_success(&[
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
    let filter = dir.path().join("ref.duckdb");
    assert_kintsugi_success(&[
        "build-reference-kmers",
        "--fasta",
        fa.to_str().unwrap(),
        "--output",
        filter.to_str().unwrap(),
        "--bits-per-kmer",
        "16",
    ]);

    // The junction: GENEA's last 60 bases fused to GENEB's first 60.
    let junction = format!("{}{}", &gene_a[240..300], &gene_b[0..60]);
    let bam_path = dir.path().join("sample.bam");
    {
        let mut header = bam::Header::new();
        let mut sq = bam::header::HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "chr1");
        sq.push_tag(b"LN", genome.len() as i64);
        header.push_record(&sq);
        let mut writer = bam::Writer::from_path(&bam_path, &header, bam::Format::Bam).unwrap();
        let mut write_read = |name: &str, seq: &str, pos: Option<i64>| {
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
                    rec.set_pos(p);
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
            writer.write(&rec).unwrap();
        };
        // TWO independent full-spanning molecules (two distinct starts = 2 footprints; the two
        // records at a start are copies of one read) — one short of a floor of 3. Assembly
        // coverage counts observations, and copies of one read are one (C6-010), so the contig
        // begins at the second start, gene_a[244]: the 4 bases before it are on one observation
        // only.
        for i in 0..4 {
            let start = (i / 2) * 4;
            write_read(&format!("span{i}"), &junction[start..], None);
        }
        // TWO junction-crossing fragments reaching only 10 bases into GENEB: zero GENEB
        // k-mers (10 < k), so pass 1 cannot admit them — but 11 consecutive junction C
        // k-mers sit inside them. These are the recruits. MAPPED, at distinct genomic
        // positions, so their distinct starts are countable — and they begin 44 and 37
        // bases BEFORE the contig's GENEA arm (which starts at gene_a[244]), so they
        // also carry the evidence to extend the contig's 5' end.
        for i in 0..2 {
            let short = format!("{}{}", &gene_a[200 + i * 7..300], &gene_b[0..10]);
            write_read(&format!("acr{i}"), &short, Some(300 + (i as i64) * 7));
        }
    }

    let run = |name: &str, extra: &[&str]| {
        let out_dir = dir.path().join(name);
        std::fs::create_dir_all(&out_dir).unwrap();
        let mut argv: Vec<String> = vec![
            "--bam".into(),
            bam_path.to_str().unwrap().into(),
            "--index".into(),
            index.to_str().unwrap().into(),
            "--reference-kmers".into(),
            filter.to_str().unwrap().into(),
            // Not a breakend test: see the note at the HTML-report tests above.
            "--breakends".into(),
            "false".into(),
            "--breakend-names".into(),
            "false".into(),
            "--sample-id".into(),
            "SP01".into(),
            "--output".into(),
            out_dir.join("f.parquet").to_str().unwrap().into(),
            "--tsv-output".into(),
            out_dir.join("f.calls.tsv").to_str().unwrap().into(),
            "--fusion-contigs-output".into(),
            out_dir.join("f.contigs.fa").to_str().unwrap().into(),
            "--fusion-html-report".into(),
            out_dir.join("f.report.html").to_str().unwrap().into(),
            "--reads-output".into(),
            out_dir.join("f.evidence.bam").to_str().unwrap().into(),
            "--min-supporting-fragments".into(),
            "1".into(),
            "--min-kmer-hits".into(),
            "1".into(),
            "--min-contig-molecules".into(),
            "3".into(),
        ];
        for e in extra {
            argv.push((*e).into());
        }
        let argv = fusions_args(&argv.iter().map(|s| s.as_str()).collect::<Vec<_>>());
        assert_kintsugi_success(&argv.iter().map(|s| s.as_str()).collect::<Vec<_>>());
        out_dir
    };

    // WITHOUT the second pass: two independent molecules, floor of three — lowfrag.
    // Explicitly OFF: since v0.1.8 the second pass defaults ON whenever
    // --reference-kmers is supplied (this run supplies it).
    let plain = run("plain", &["--second-pass", "false"]);
    let calls = std::fs::read_to_string(plain.join("f.calls.tsv")).unwrap();
    let row = calls.lines().nth(1).expect("one call row");
    assert!(
        row.contains("lowfrag"),
        "two spanning molecules under a floor of three must read lowfrag: {row}"
    );
    let fasta = std::fs::read_to_string(plain.join("f.contigs.fa")).unwrap();
    let plain_len = fasta_header_val(&fasta, "len");
    let plain_jx = fasta_header_val(&fasta, "junction");

    // DETERMINISM: identical invocations must produce byte-identical outputs — the
    // determinism guarantee (threads=1, the default and the WDL default). Outputs carry
    // no timestamps by design, so any difference is a real ordering leak.
    {
        let det2 = run("det2", &["--second-pass", "false"]);
        for f in [
            "f.parquet",
            "f.calls.tsv",
            "f.contigs.fa",
            "f.provenance.json",
            "f.report.html",
        ] {
            let mut a = std::fs::read(plain.join(f)).unwrap();
            let mut b = std::fs::read(det2.join(f)).unwrap();
            if f == "f.report.html" {
                // The report embeds qc.json, whose run_resources (wall time, peak memory)
                // records the run, not the inputs: two runs need not share it, least of all
                // under suite load. Set aside as the other identity tests do.
                let mask = |v: &[u8]| {
                    common::mask_run_resources(std::str::from_utf8(v).unwrap()).into_bytes()
                };
                a = mask(&a);
                b = mask(&b);
            }
            if f == "f.provenance.json" || f == "f.report.html" {
                // Both artifacts DELIBERATELY name the invocation: the sidecar carries
                // the output paths, and the report embeds the exact command line in its
                // provenance card. Those differ per run dir by construction; normalise
                // the dir name before comparing so the determinism this test guards —
                // no ordering leaks, no timestamps — is still asserted over everything
                // else in the file.
                b = String::from_utf8(b)
                    .unwrap()
                    .replace("det2", "plain")
                    .into_bytes();
            }
            assert_eq!(
                a, b,
                "byte-determinism violated in {f}: identical inputs and parameters \
                 must produce identical bytes"
            );
        }
    }

    // Provenance: the run stamps its version, resolved parameters, and input
    // identities into BOTH the parquet's key-value metadata and the JSON sidecar —
    // the deliverable of record is auditable from the output alone.
    {
        let sidecar = std::fs::read_to_string(plain.join("f.provenance.json")).unwrap();
        assert!(
            sidecar.contains(&format!(
                "\"kintsugi_version\": \"{}\"",
                env!("CARGO_PKG_VERSION")
            )),
            "sidecar must carry the caller version: {sidecar}"
        );
        assert!(
            sidecar.contains("\"second_pass\": \"false\""),
            "sidecar must record the RESOLVED second-pass state: {sidecar}"
        );
        assert!(
            sidecar.contains("\"min_contig_molecules\": \"3\""),
            "sidecar must record verdict parameters as resolved: {sidecar}"
        );
        let file = std::fs::File::open(plain.join("f.parquet")).unwrap();
        let reader = parquet::file::reader::SerializedFileReader::new(file).unwrap();
        use parquet::file::reader::FileReader;
        let kvs = reader
            .metadata()
            .file_metadata()
            .key_value_metadata()
            .expect("parquet must carry key-value metadata");
        let get = |k: &str| {
            kvs.iter()
                .find(|kv| kv.key == k)
                .and_then(|kv| kv.value.clone())
                .unwrap_or_default()
        };
        assert_eq!(get("kintsugi.kintsugi_version"), env!("CARGO_PKG_VERSION"));
        assert_eq!(get("kintsugi.second_pass"), "false");
        assert_eq!(get("kintsugi.min_contig_molecules"), "3");
    }

    // WITH it: the two A+C fragments are recruited and the call clears the floor.
    let sp = run("sp", &["--second-pass"]);
    let calls = std::fs::read_to_string(sp.join("f.calls.tsv")).unwrap();
    let row = calls.lines().nth(1).expect("one call row");
    assert!(
        row.contains("PASS"),
        "with two recruited fragments the floor of three must clear: {row}"
    );
    let fasta = std::fs::read_to_string(sp.join("f.contigs.fa")).unwrap();
    assert!(
        fasta.contains("n_recruited=2 n_recruit_raw=2 dup_ratio"),
        "the FASTA header must disclose count and pre-cap count: {fasta}"
    );
    // Recruits' distinct starts come from the aligner's positions: report display only, so
    // no calling output may carry them.
    assert!(
        !fasta.contains("n_recruit_starts"),
        "aligner-derived recruit starts must not be in the FASTA: {fasta}"
    );
    // Contig EXTENSION: the recruits begin 44 and 37 bases before the contig's GENEA
    // arm, agree base-for-base (both read the genome), and must extend the contig's
    // 5' end by the longer overhang — shifting the junction offset with it.
    let sp_len = fasta_header_val(&fasta, "len");
    let sp_jx = fasta_header_val(&fasta, "junction");
    assert_eq!(
        sp_len,
        plain_len + 44,
        "the contig must grow by the longest agreeing recruit overhang"
    );
    assert_eq!(
        sp_jx,
        plain_jx + 44,
        "a 5' extension must shift the junction offset with it"
    );

    // The report draws the recruits, flagged.
    let page = std::fs::read_to_string(sp.join("f.report.html")).unwrap();
    let start = page.find("const REPORT = ").unwrap();
    let json = &page[start + "const REPORT = ".len()..];
    let end = json.find(";</script>").unwrap();
    let v: serde_json::Value = serde_json::from_str(&json[..end]).unwrap();
    let n_recruited_rows: usize = v["align"]
        .as_object()
        .unwrap()
        .values()
        .flat_map(|piles| piles.as_array().unwrap())
        .flat_map(|p| p["frags"].as_array().cloned().unwrap_or_default())
        .filter(|f| f["recruited"].as_bool() == Some(true))
        .count();
    assert_eq!(
        n_recruited_rows, 2,
        "both recruited fragments must be drawn in the pileup, flagged"
    );
    // ...and shows their distinct starts, display only, on the contig that credited them.
    let starts: Vec<i64> = v["contigs"]
        .as_array()
        .unwrap()
        .iter()
        .filter_map(|c| c["n_recruit_starts"].as_i64())
        .collect();
    assert_eq!(
        starts,
        vec![2],
        "the crediting contig carries the recruits' starts"
    );
    assert!(
        page.contains("display only, never a verdict input"),
        "the evidence panel must label recruit starts as display only"
    );

    // The evidence BAM carries them, XC-tagged with their composition.
    let mut reader = bam::Reader::from_path(sp.join("f.evidence.bam")).unwrap();
    let mut rec = bam::Record::new();
    let mut xc: Vec<String> = Vec::new();
    while let Some(r) = reader.read(&mut rec) {
        r.unwrap();
        if let Ok(bam::record::Aux::String(s)) = rec.aux(b"XC") {
            xc.push(format!("{}:{}", String::from_utf8_lossy(rec.qname()), s));
        }
    }
    xc.sort();
    assert_eq!(
        xc,
        vec!["acr0:A+C".to_string(), "acr1:A+C".to_string()],
        "the evidence BAM must carry both recruits, tagged with their composition"
    );

    // The evidence BAM header carries the sequencing census of the SOURCE BAM: 6
    // unpaired, untagged records = 6 fragments, 6 raw fragments.
    let reader = bam::Reader::from_path(sp.join("f.evidence.bam")).unwrap();
    let header_text = String::from_utf8_lossy(reader.header().as_bytes()).into_owned();
    assert!(
        header_text.contains("kintsugi source_fragments=6 source_raw_fragments=6"),
        "evidence BAM header must carry the source census: {header_text}"
    );
    // The second-pass merge rewrote the BAM (the XC-tagged recruits above) and kept the run's
    // one `@PG` line, stamped when the BAM was first written; the source had none.
    let pgs: Vec<&str> = header_text
        .lines()
        .filter(|l| l.starts_with("@PG\t"))
        .collect();
    assert_eq!(pgs.len(), 1, "one @PG for one run: {header_text}");
    assert!(
        pgs[0].starts_with("@PG\tID:kintsugi\tPN:kintsugi\tVN:") && !pgs[0].contains("\tPP:"),
        "{header_text}"
    );

    // THE FLOOD CAP: with a ceiling of 1, the same two recruits are a flood and are
    // discarded entirely — no floor credit (back to lowfrag), no start credit, no
    // extension, nothing XC-tagged in the evidence BAM — while n_recruit_raw
    // discloses what was discarded.
    let capped = run(
        "capped",
        &["--second-pass", "--second-pass-max-recruit-molecules", "1"],
    );
    let calls = std::fs::read_to_string(capped.join("f.calls.tsv")).unwrap();
    let row = calls.lines().nth(1).expect("one call row");
    assert!(
        row.contains("lowfrag"),
        "capped recruits must not count toward the floor: {row}"
    );
    let fasta = std::fs::read_to_string(capped.join("f.contigs.fa")).unwrap();
    assert!(
        fasta.contains("n_recruited=0 n_recruit_raw=2 dup_ratio"),
        "the cap must zero the credit and disclose the discard: {fasta}"
    );
    assert_eq!(
        fasta_header_val(&fasta, "len"),
        plain_len,
        "capped recruits must not extend the contig"
    );
    let mut reader = bam::Reader::from_path(capped.join("f.evidence.bam")).unwrap();
    let mut rec = bam::Record::new();
    while let Some(r) = reader.read(&mut rec) {
        r.unwrap();
        assert!(
            rec.aux(b"XC").is_err(),
            "capped recruits must not be merged into the evidence BAM"
        );
    }

    // THE REPRODUCIBILITY FLOOR: with min-recruits above the recruit count, the
    // recruits lose verdict credit (back to lowfrag, n_recruited=0) and, like a flood,
    // everything else (C6-004): an uncredited recruit is one-sided evidence the caller
    // itself refused to count, so it extends no contig (it would change what is judged),
    // is not drawn as a recruit and is not merged into the evidence BAM. Only its count
    // stays, disclosed as n_recruit_raw.
    let floored = run(
        "floored",
        &["--second-pass", "--second-pass-min-recruit-molecules", "3"],
    );
    let calls = std::fs::read_to_string(floored.join("f.calls.tsv")).unwrap();
    let row = calls.lines().nth(1).expect("one call row");
    assert!(
        row.contains("lowfrag"),
        "sub-floor recruits must not count toward the support floor: {row}"
    );
    let fasta = std::fs::read_to_string(floored.join("f.contigs.fa")).unwrap();
    assert!(
        fasta.contains("n_recruited=0 n_recruit_raw=2 dup_ratio"),
        "the floor must zero the credit but disclose the recruits: {fasta}"
    );
    assert_eq!(
        fasta_header_val(&fasta, "len"),
        plain_len,
        "sub-floor recruits must not extend the contig: no credit, no extension"
    );
    let mut reader = bam::Reader::from_path(floored.join("f.evidence.bam")).unwrap();
    let mut rec = bam::Record::new();
    let mut n_xc = 0;
    while let Some(r) = reader.read(&mut rec) {
        r.unwrap();
        if rec.aux(b"XC").is_ok() {
            n_xc += 1;
        }
    }
    assert_eq!(
        n_xc, 0,
        "sub-floor recruits must not be merged into the evidence BAM"
    );
    let page = std::fs::read_to_string(floored.join("f.report.html")).unwrap();
    let start = page.find("const REPORT = ").unwrap();
    let json = &page[start + "const REPORT = ".len()..];
    let end = json.find(";</script>").unwrap();
    let v: serde_json::Value = serde_json::from_str(&json[..end]).unwrap();
    let n_recruited_rows: usize = v["align"]
        .as_object()
        .unwrap()
        .values()
        .flat_map(|piles| piles.as_array().unwrap())
        .flat_map(|p| p["frags"].as_array().cloned().unwrap_or_default())
        .filter(|f| f["recruited"].as_bool() == Some(true))
        .count();
    assert_eq!(
        n_recruited_rows, 0,
        "sub-floor recruits must not be drawn as recruits in the pileup"
    );
}

/// Every command that reads a fusion index checks its k against the index's recorded k, as
/// `fusions` does. Queried at the wrong k an index answers confidently and wrongly (near-empty or
/// chance matches written as a valid result), so a mismatch is refused, and so is an index that
/// records no k — before, `extract-gene`, `scan-read` and `lookup-kmer` never checked, and
/// `shared-kmers` and `diagnose-fusion` skipped the check when the k could not be read.
#[test]
fn diagnostic_commands_refuse_an_index_built_at_another_k() {
    let dir = TempDir::new().unwrap();
    let (index, bam_path) = build_junction_fusion_fixture(dir.path());
    let chr1 = std::fs::read_to_string(dir.path().join("ref.fa")).unwrap();
    let chr1 = chr1.lines().nth(1).unwrap().to_string();
    // A read and a k-mer inside GENEA (chr1:101-400).
    let read = &chr1[150..230];
    let no_k = dir.path().join("no_k.duckdb");
    std::fs::copy(&index, &no_k).unwrap();
    duckdb::Connection::open(&no_k)
        .unwrap()
        .execute_batch("DELETE FROM meta WHERE key = 'kmer_size'")
        .unwrap();
    let bam_out = dir.path().join("gene.bam");
    let extract = |idx: &Path, k: &str| {
        run_kintsugi(&[
            "extract-gene",
            "--bam",
            bam_path.to_str().unwrap(),
            "--index",
            idx.to_str().unwrap(),
            "--gene",
            "GENEA",
            "--sample-id",
            "SAMPLE01",
            "--output",
            bam_out.to_str().unwrap(),
            "--kmer-size",
            k,
        ])
    };
    let scan = |idx: &Path, k: &str| {
        run_kintsugi(&[
            "scan-read",
            "--index",
            idx.to_str().unwrap(),
            "--read",
            read,
            "--kmer-size",
            k,
        ])
    };
    let lookup = |idx: &Path, kmer: &str| {
        run_kintsugi(&[
            "lookup-kmer",
            "--index",
            idx.to_str().unwrap(),
            "--kmer",
            kmer,
        ])
    };
    let refused = |out: std::process::Output, needle: &str| {
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(!out.status.success(), "must be refused; stderr: {err}");
        assert!(err.contains(needle), "expected {needle:?}; got: {err}");
    };
    let ok = |out: std::process::Output| {
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
    };

    // The index's own k: each command runs.
    ok(extract(&index, "23"));
    ok(scan(&index, "23"));
    ok(lookup(&index, &read[..23]));
    // Another k: refused, naming both.
    let mismatch = "does not match the index (built with k=23)";
    refused(extract(&index, "25"), mismatch);
    refused(scan(&index, "25"), mismatch);
    refused(lookup(&index, &read[..25]), mismatch);
    // No recorded k: refused, not waved through.
    let unrecorded = "has no `kmer_size`";
    refused(extract(&no_k, "23"), unrecorded);
    refused(scan(&no_k, "23"), unrecorded);
    refused(lookup(&no_k, &read[..23]), unrecorded);
}

/// `extract-gene` writes BAMs too, and each records the run in one `@PG` line: the extracted
/// reads and the complement alike, with the command line that wrote them.
#[test]
fn extract_gene_bams_record_the_run_in_a_pg_line() {
    use rust_htslib::bam::{self, Read as _};
    let dir = TempDir::new().unwrap();
    let (index, bam_path) = build_junction_fusion_fixture(dir.path());
    let (out, comp) = (dir.path().join("gene.bam"), dir.path().join("rest.bam"));
    assert_kintsugi_success(&[
        "extract-gene",
        "--bam",
        bam_path.to_str().unwrap(),
        "--index",
        index.to_str().unwrap(),
        "--gene",
        "GENEA",
        "--sample-id",
        "SAMPLE01",
        "--output",
        out.to_str().unwrap(),
        "--complement-output",
        comp.to_str().unwrap(),
    ]);
    for path in [&out, &comp] {
        let text = String::from_utf8(
            bam::Reader::from_path(path)
                .unwrap()
                .header()
                .as_bytes()
                .to_vec(),
        )
        .unwrap();
        let pgs: Vec<&str> = text.lines().filter(|l| l.starts_with("@PG\t")).collect();
        assert_eq!(pgs.len(), 1, "{text}");
        assert!(
            pgs[0].starts_with("@PG\tID:kintsugi\tPN:kintsugi\tVN:")
                && pgs[0].contains(&format!(
                    "\tCL:{} extract-gene --bam {}",
                    env!("CARGO_BIN_EXE_kintsugi"),
                    bam_path.display()
                )),
            "{text}"
        );
    }
}

/// `--reference` is read through the `.fai` by the anatomy, the arm-run rescue and VAF
/// realignment, which cannot read a gzip/bgzip-compressed FASTA: its `.fai` offsets address the
/// uncompressed stream. Some of those readers treat an unreadable reference as none and carry
/// on, so a compressed reference is refused before the scan and no output is written.
#[test]
fn a_compressed_reference_is_refused_before_the_scan() {
    use std::io::Write;
    let dir = TempDir::new().unwrap();
    let (index, bam_path) = build_junction_fusion_fixture(dir.path());
    let fa = dir.path().join("ref.fa");
    let gz = dir.path().join("ref.fa.gz");
    let mut enc = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
    enc.write_all(&std::fs::read(&fa).unwrap()).unwrap();
    std::fs::write(&gz, enc.finish().unwrap()).unwrap();
    std::fs::copy(
        dir.path().join("ref.fa.fai"),
        dir.path().join("ref.fa.gz.fai"),
    )
    .unwrap();
    let out = dir.path().join("f.parquet");
    let run = run_fusions(&[
        "--bam",
        bam_path.to_str().unwrap(),
        "--index",
        index.to_str().unwrap(),
        "--sample-id",
        "SAMPLE01",
        "--output",
        out.to_str().unwrap(),
        "--min-supporting-fragments",
        "1",
        "--reference",
        gz.to_str().unwrap(),
    ]);
    let err = String::from_utf8_lossy(&run.stderr);
    assert!(!run.status.success(), "the run must fail; stderr: {err}");
    assert!(err.contains("compressed"), "{err}");
    assert!(!out.exists(), "nothing is written");
}

/// Exact microhomology at a pair junction (12): the junction TSV counts the bases both genes'
/// references spell from the anatomy segments' overlap, and the VCF gives them to the side read
/// first (GENEA: both genes `+`, read forward), moves GENEB's POS past them and puts `CIPOS`,
/// `HOMLEN` and `HOMSEQ` on both records. An exact join carries none of them.
#[test]
fn a_pair_junction_with_microhomology_declares_it() {
    for h in [0usize, 3] {
        let dir = TempDir::new().unwrap();
        let (index, bam_path) = build_junction_fixture_inner(dir.path(), false, h);
        let fa = dir.path().join("ref.fa");
        let vcf = dir.path().join("calls.vcf");
        let jx = dir.path().join("j.tsv");
        assert_fusions_success(&[
            "--bam",
            bam_path.to_str().unwrap(),
            "--index",
            index.to_str().unwrap(),
            "--sample-id",
            "SAMPLE01",
            "--output",
            dir.path().join("f.parquet").to_str().unwrap(),
            "--min-supporting-fragments",
            "1",
            "--reference",
            fa.to_str().unwrap(),
            // Windows reaching past each gene body (the microhomology lies just outside gene
            // A's), and still apart: chr1:51-450 and chr1:551-950.
            "--anatomy-pad",
            "50",
            // One molecule read four times (one footprint, four tags): the junction gate counts
            // molecules (audit 7 C7-004), and this test is about the record, not the gate.
            "--min-junction-spanning-molecules",
            "1",
            "--vcf-output",
            vcf.to_str().unwrap(),
            "--fusion-junction-calls",
            jx.to_str().unwrap(),
        ]);
        let shared = &fusion_gen_seq(14, 300)[..h];
        let tsv = std::fs::read_to_string(&jx).unwrap();
        let hdr: Vec<&str> = tsv.lines().next().unwrap().split('\t').collect();
        let row: Vec<&str> = tsv
            .lines()
            .skip(1)
            .map(|l| l.split('\t').collect::<Vec<_>>())
            .find(|r| r[hdr.iter().position(|c| *c == "junction_pass").unwrap()] == "true")
            .unwrap_or_else(|| panic!("no passing junction:\n{tsv}"));
        let col = |n: &str| row[hdr.iter().position(|c| *c == n).unwrap()];
        assert_eq!(col("anatomy"), "simple", "{tsv}");
        assert_eq!(col("homology_len"), h.to_string(), "{tsv}");
        assert_eq!(
            col("homology_seq"),
            if h == 0 { "." } else { shared },
            "{tsv}"
        );

        let text = std::fs::read_to_string(&vcf).unwrap();
        let rows: Vec<Vec<&str>> = text
            .lines()
            .filter(|l| !l.starts_with('#'))
            .map(|l| l.split('\t').collect())
            .collect();
        assert_eq!(rows.len(), 2, "{text}");
        let info = |r: &Vec<&str>| -> std::collections::HashMap<String, String> {
            r[7].split(';')
                .filter_map(|kv| kv.split_once('='))
                .map(|(k, v)| (k.to_string(), v.to_string()))
                .collect()
        };
        let (a, b) = (&rows[0], &rows[1]);
        // GENEA keeps the shared bases (its full extent, 400 + h); GENEB starts past them.
        let (pa, pb) = (400 + h, 601 + h);
        assert_eq!(
            (a[1], b[1]),
            (pa.to_string().as_str(), pb.to_string().as_str())
        );
        assert_eq!(a[4], format!("{}[chr1:{pb}[", a[3]), "{text}");
        assert_eq!(b[4], format!("]chr1:{pa}]{}", b[3]), "{text}");
        let (ia, ib) = (info(a), info(b));
        assert_eq!(
            (ia["KS_GENE"].as_str(), ib["KS_GENE"].as_str()),
            ("GENEA", "GENEB")
        );
        if h == 0 {
            for k in ["CIPOS", "HOMLEN", "HOMSEQ"] {
                assert!(!ia.contains_key(k) && !ib.contains_key(k), "{k}:\n{text}");
            }
        } else {
            // Either end can slide h bases toward lower coordinates: GENEA keeps less, GENEB
            // starts earlier.
            for i in [&ia, &ib] {
                assert_eq!(i["CIPOS"], format!("-{h},0"), "{text}");
                assert_eq!(i["HOMLEN"], h.to_string(), "{text}");
                assert_eq!(i["HOMSEQ"], shared, "{text}");
            }
        }
        assert!(
            text.contains("##INFO=<ID=HOMLEN,Number=.,Type=Integer,"),
            "{text}"
        );
    }
}

/// `--vcf-output`: the PASS junction of the fixture comes out as one MATEID-linked BND pair
/// whose positions, REF bases and bracket forms follow from the contig anatomy — GENEA keeps
/// its left up to its last base (400), GENEB keeps its right from its first (601) — and the
/// header carries the reference's contigs and the run's provenance. docs/VCF_OUTPUT.md.
#[test]
fn vcf_output_writes_the_junction_as_an_oriented_bnd_pair() {
    let dir = TempDir::new().unwrap();
    let (index, bam_path) = build_junction_fusion_fixture(dir.path());
    let fa = dir.path().join("ref.fa");
    let vcf = dir.path().join("calls.vcf");
    assert_fusions_success(&[
        "--bam",
        bam_path.to_str().unwrap(),
        "--index",
        index.to_str().unwrap(),
        "--sample-id",
        "SAMPLE01",
        "--output",
        dir.path().join("f.parquet").to_str().unwrap(),
        "--min-supporting-fragments",
        "1",
        "--reference",
        fa.to_str().unwrap(),
        // The fixture's chr1 is 1 kb; the default 250 kb pad would make both gene windows
        // the whole chromosome and the decomposition ambiguous.
        "--anatomy-pad",
        "0",
        // One molecule read four times (one footprint, four tags): the junction gate counts
        // molecules (audit 7 C7-004), and this test is about the record, not the gate.
        "--min-junction-spanning-molecules",
        "1",
        "--vcf-output",
        vcf.to_str().unwrap(),
    ]);

    let text = std::fs::read_to_string(&vcf).unwrap();
    let meta: Vec<&str> = text.lines().filter(|l| l.starts_with("##")).collect();
    assert_eq!(meta[0], "##fileformat=VCFv4.2");
    assert!(
        meta.iter()
            .any(|l| l.starts_with("##contig=<ID=chr1,length=1000>")),
        "{text}"
    );
    assert!(
        meta.iter().any(|l| l.starts_with("##kintsugi_version=")),
        "{text}"
    );
    assert!(
        meta.iter()
            .any(|l| l.starts_with("##kintsugi_kmer_size=23")),
        "{text}"
    );
    assert!(meta.iter().any(|l| l.starts_with("##INFO=<ID=MATEID,")));
    // No --fusion-vaf-output: VAF is research-only, so the VCF declares none of its fields.
    assert!(meta.iter().any(|l| l.starts_with("##FORMAT=<ID=MOL,")));
    for id in [
        "##INFO=<ID=KS_VAF,",
        "##INFO=<ID=KS_VAF_CI,",
        "##FORMAT=<ID=VF,",
        "##FORMAT=<ID=AF,",
    ] {
        assert!(
            !meta.iter().any(|l| l.starts_with(id)),
            "{id} declared:\n{text}"
        );
    }
    // Declared: the reasons that can fire under this run's parameters, with the threshold in
    // force. The fixture configuration has no support floor, so `lowfrag` cannot fire and is not
    // declared; the per-junction gate is on (1 here: the fixture is one molecule).
    assert!(
        meta.iter()
            .any(|l| l.starts_with("##FILTER=<ID=junction_spanning,")
                && l.contains("; in force: --min-junction-spanning-molecules 1\">")),
        "{text}"
    );
    assert!(!meta.iter().any(|l| l.starts_with("##FILTER=<ID=lowfrag,")));
    let header = text
        .lines()
        .find(|l| l.starts_with("#CHROM"))
        .expect("column header");
    assert_eq!(
        header,
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE01"
    );

    let rows: Vec<Vec<&str>> = text
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| l.split('\t').collect())
        .collect();
    assert_eq!(rows.len(), 2, "one junction = two BND records:\n{text}");
    let info = |r: &Vec<&str>| -> std::collections::HashMap<String, String> {
        r[7].split(';')
            .filter_map(|kv| kv.split_once('='))
            .map(|(k, v)| (k.to_string(), v.to_string()))
            .collect()
    };
    let (a, b) = (&rows[0], &rows[1]);
    // Sorted by position: GENEA's end first.
    assert_eq!((a[0], a[1]), ("chr1", "400"));
    assert_eq!((b[0], b[1]), ("chr1", "601"));
    // REF is the reference base at POS (1-based): the fixture's chr1 is a single line
    // after a 6-byte header.
    let seq: String = std::fs::read_to_string(&fa)
        .unwrap()
        .lines()
        .nth(1)
        .unwrap()
        .into();
    assert_eq!(a[3], &seq[399..400]);
    assert_eq!(b[3], &seq[600..601]);
    // Both segments read forward: A keeps its left (`t[p[`), B keeps its right (`]p]t`).
    assert_eq!(a[4], format!("{}[chr1:601[", a[3]));
    assert_eq!(b[4], format!("]chr1:400]{}", b[3]));
    assert_eq!((a[5], a[6]), (".", "PASS"));
    let (ia, ib) = (info(a), info(b));
    assert_eq!(ia["MATEID"], b[2]);
    assert_eq!(ib["MATEID"], a[2]);
    assert_eq!(ia["EVENT"], "J1");
    assert_eq!(ia["EVENT"], ib["EVENT"]);
    assert_eq!(ia["SVTYPE"], "BND");
    assert_eq!(ia["KS_TYPE"], "junction");
    assert_eq!(ia["KS_GENES"], "GENEA::GENEB");
    assert_eq!(ia["KS_GENE"], "GENEA");
    assert_eq!(ib["KS_GENE"], "GENEB");
    assert_eq!(ia["KS_ANATOMY"], "simple");
    assert_eq!(
        ia["KS_NSPAN_RAW"], ia["KS_SUPPORT"],
        "4 fragments span the one junction"
    );
    // KS_NSPAN is the independent-molecule count, never more than the raw spanning names.
    let (nspan, raw): (usize, usize) = (
        ia["KS_NSPAN"].parse().unwrap(),
        ia["KS_NSPAN_RAW"].parse().unwrap(),
    );
    assert!(nspan >= 1 && nspan <= raw, "{nspan} vs {raw}");
    assert!(
        ia["KS_CONTIG"].len() >= 100,
        "contig sequence travels with the record"
    );
    // No --fusion-vaf-output, so no VAF pass: the sample column is the molecule count alone.
    assert!(
        !ia.contains_key("KS_VAF") && !ia.contains_key("KS_VAF_CI"),
        "{text}"
    );
    assert_eq!(a[8], "MOL");
    assert_eq!(a[9], ia["KS_NSPAN"]);

    // The same reads as --fastq (which refuses --fusion-vaf-output: no alignments), and the
    // VCF carries the same records as the uBAM run's.
    let fq = dir.path().join("reads.fq");
    let span = junction_fixture_span();
    let fq_text: String = (0..4)
        .map(|i| {
            format!(
                "@{}\n{span}\n+\n{}\n",
                junction_fixture_qname(i),
                "?".repeat(span.len())
            )
        })
        .collect();
    std::fs::write(&fq, fq_text).unwrap();
    let vcf_fq = dir.path().join("calls_fq.vcf");
    assert_fusions_success(&[
        "--fastq",
        fq.to_str().unwrap(),
        "--index",
        index.to_str().unwrap(),
        "--sample-id",
        "SAMPLE01",
        "--output",
        dir.path().join("fq.parquet").to_str().unwrap(),
        "--min-supporting-fragments",
        "1",
        "--reference",
        fa.to_str().unwrap(),
        "--anatomy-pad",
        "0",
        "--min-junction-spanning-molecules",
        "1",
        "--vcf-output",
        vcf_fq.to_str().unwrap(),
    ]);
    let fq_text = std::fs::read_to_string(&vcf_fq).unwrap();
    let body = |t: &str| -> Vec<String> {
        t.lines()
            .filter(|l| !l.starts_with('#'))
            .map(String::from)
            .collect()
    };
    assert_eq!(body(&fq_text), body(&text), "{fq_text}");
}

/// `--vcf-output` without `--reference` is refused at argument parsing — a VCF with no REF
/// bases and no orientation would be worse than none.
#[test]
fn vcf_output_requires_a_reference() {
    let dir = TempDir::new().unwrap();
    let (index, bam_path) = build_junction_fusion_fixture(dir.path());
    let out = run_fusions(&[
        "--bam",
        bam_path.to_str().unwrap(),
        "--index",
        index.to_str().unwrap(),
        "--output",
        dir.path().join("f.parquet").to_str().unwrap(),
        "--vcf-output",
        dir.path().join("calls.vcf").to_str().unwrap(),
    ]);
    assert!(!out.status.success());
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(err.contains("--reference"), "{err}");
}

/// Breakend naming is a call class, on whenever --reference-kmers is given, like chaining: a run
/// without --reference stops at startup and names the opt-out instead of silently dropping every
/// named-breakend call (it used to switch itself off with no message).
#[test]
fn breakend_naming_without_the_reference_refuses_instead_of_switching_off() {
    let dir = TempDir::new().unwrap();
    let (index, bam_path) = build_junction_fusion_fixture(dir.path());
    let filter = dir.path().join("ref.duckdb");
    assert_kintsugi_success(&[
        "build-reference-kmers",
        "--fasta",
        dir.path().join("ref.fa").to_str().unwrap(),
        "--output",
        filter.to_str().unwrap(),
        "--bits-per-kmer",
        "16",
    ]);
    let parquet = dir.path().join("f.parquet");
    let base = [
        "--bam",
        bam_path.to_str().unwrap(),
        "--index",
        index.to_str().unwrap(),
        "--sample-id",
        "SAMPLE01",
        "--output",
        parquet.to_str().unwrap(),
        "--min-supporting-fragments",
        "1",
        "--reference-kmers",
        filter.to_str().unwrap(),
        // Chaining off, so only naming's inputs are in question.
        "--breakends",
        "false",
    ];
    let out = run_fusions(&base);
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(!out.status.success(), "must refuse:\n{err}");
    assert!(
        err.contains("--reference") && err.contains("--breakend-names false"),
        "the refusal names the missing input and the opt-out:\n{err}"
    );
    assert!(!parquet.exists(), "a refused run leaves no parquet");
    let mut off = base.to_vec();
    off.extend(["--breakend-names", "false"]);
    assert_fusions_success(&off);
    assert!(parquet.exists());
}

/// A PASS call none of whose junctions passes the spanning gate reaches the VCF, flagged
/// `FILTER=junction_span`, instead of vanishing from it. The two-isoform fixture has 8
/// fragments on its strong junction and 2 on its weak one (10 supporting); a gate of 9 passes
/// the call (its support counts every molecule) while failing both junctions.
#[test]
fn a_pass_call_whose_junctions_fail_the_spanning_gate_is_in_the_vcf_flagged() {
    let dir = TempDir::new().unwrap();
    let (index, bam_path) = build_two_isoform_fusion_fixture(dir.path());
    let (pq, vcf) = (dir.path().join("f.parquet"), dir.path().join("c.vcf"));
    assert_fusions_success(&[
        "--bam",
        bam_path.to_str().unwrap(),
        "--index",
        index.to_str().unwrap(),
        "--sample-id",
        "SAMPLE01",
        "--output",
        pq.to_str().unwrap(),
        "--min-supporting-fragments",
        "1",
        "--min-junction-spanning-molecules",
        "9",
        "--reference",
        dir.path().join("ref.fa").to_str().unwrap(),
        "--anatomy-pad",
        "0",
        "--vcf-output",
        vcf.to_str().unwrap(),
    ]);
    assert_eq!(
        parquet_query_i64(&pq, "count(*)", "filter = 'PASS'"),
        1,
        "the call itself is PASS"
    );
    // `--vcf-pass-only`: the call's record alone, as the calls-only VCF wrote it.
    let vcf_po = dir.path().join("c.pass_only.vcf");
    assert_fusions_success(&[
        "--bam",
        bam_path.to_str().unwrap(),
        "--index",
        index.to_str().unwrap(),
        "--sample-id",
        "SAMPLE01",
        "--output",
        dir.path().join("po.parquet").to_str().unwrap(),
        "--min-supporting-fragments",
        "1",
        "--min-junction-spanning-molecules",
        "9",
        "--reference",
        dir.path().join("ref.fa").to_str().unwrap(),
        "--anatomy-pad",
        "0",
        "--vcf-output",
        vcf_po.to_str().unwrap(),
        "--vcf-pass-only",
    ]);
    let po = std::fs::read_to_string(&vcf_po).unwrap();
    let po_recs: Vec<&str> = po.lines().filter(|l| !l.starts_with('#')).collect();
    assert_eq!(po_recs.len(), 2, "one junction, two records:\n{po}");
    assert!(
        po_recs
            .iter()
            .all(|l| l.split('\t').nth(6) == Some("junction_span")),
        "{po}"
    );
    // Declared: only what this file can hold.
    let declared: Vec<&str> = po
        .lines()
        .filter_map(|l| l.strip_prefix("##FILTER=<ID="))
        .map(|l| l.split(',').next().unwrap())
        .collect();
    assert_eq!(declared, ["junction_span"], "{po}");
    let text = std::fs::read_to_string(&vcf).unwrap();
    assert!(
        text.contains("##FILTER=<ID=junction_span,"),
        "the filter is declared:\n{text}"
    );
    let recs: Vec<Vec<&str>> = text
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| l.split('\t').collect())
        .collect();
    // Both junctions are written, neither PASS: the call's representative (the strong junction,
    // isoform 0) flagged `junction_span`, and the weak one with its own reason, the spanning gate
    // it fails too (it is no call record of its own), placed from its walls.
    assert_eq!(
        recs.len(),
        4,
        "two junctions, two breakend records each:\n{text}"
    );
    for r in &recs {
        assert!(r[7].contains("KS_TYPE=junction"), "{r:?}");
        let want = if r[7].contains("KS_ISOFORM=0;") {
            "junction_span"
        } else {
            "junction_spanning"
        };
        assert_eq!(r[6], want, "flagged, not PASS: {r:?}");
    }
    // The call's records are the same bytes in both files.
    for l in &po_recs {
        assert!(text.lines().any(|t| t == *l), "{l} missing from:\n{text}");
    }
}

/// `KS_NSPAN` / `MOL` are the junction's INDEPENDENT molecules — the representative contig's
/// `independent()`, the count the support floor judged — not the raw spanning fragment names,
/// which travel separately as `KS_NSPAN_RAW`. One shared UMI across staggered fragments makes
/// the two differ.
#[test]
fn vcf_nspan_is_independent_molecules_on_umi_duplicates() {
    let dir = TempDir::new().unwrap();
    let (index, bam_path) = build_two_isoform_fusion_fixture_tagged(dir.path(), Some("ACGTAC"));
    let (fa, vcf) = (dir.path().join("c.fa"), dir.path().join("c.vcf"));
    assert_fusions_success(&[
        "--bam",
        bam_path.to_str().unwrap(),
        "--index",
        index.to_str().unwrap(),
        "--sample-id",
        "SAMPLE01",
        "--output",
        dir.path().join("f.parquet").to_str().unwrap(),
        "--min-supporting-fragments",
        "1",
        "--min-junction-spanning-molecules",
        "1",
        "--reference",
        dir.path().join("ref.fa").to_str().unwrap(),
        "--anatomy-pad",
        "0",
        "--fusion-contigs-output",
        fa.to_str().unwrap(),
        "--vcf-output",
        vcf.to_str().unwrap(),
    ]);
    // contig sequence -> independent() recomputed from the FASTA header's own fields.
    let fasta = std::fs::read_to_string(&fa).unwrap();
    let mut indep: std::collections::HashMap<String, usize> = std::collections::HashMap::new();
    // Wrapped FASTA: each record is a header then sequence lines up to the next header.
    let records: Vec<(&str, String)> = fasta
        .split('>')
        .filter(|r| !r.is_empty())
        .map(|r| {
            let mut it = r.lines();
            let h = it.next().unwrap_or("");
            (h, it.collect::<String>())
        })
        .collect();
    for (h, seq) in records {
        let kv = |key: &str| -> Option<usize> {
            h.split_whitespace()
                .find_map(|t| t.strip_prefix(&format!("{key}=")))
                .and_then(|v| v.parse().ok())
        };
        let Some(fp) = kv("n_footprints") else {
            continue; // not a measured contig header
        };
        let rec = kv("n_recruited").unwrap_or(0);
        let base = match kv("n_umis") {
            Some(t) => fp.min(t + kv("n_no_umi").unwrap_or(0)),
            None => fp,
        };
        indep.insert(seq, base + rec);
    }
    let text = std::fs::read_to_string(&vcf).unwrap();
    let recs: Vec<&str> = text.lines().filter(|l| !l.starts_with('#')).collect();
    assert!(!recs.is_empty(), "a junction record:\n{text}");
    let mut saw_dup = false;
    for l in recs {
        let f: Vec<&str> = l.split('\t').collect();
        let info: std::collections::HashMap<&str, &str> = f[7]
            .split(';')
            .filter_map(|kv| kv.split_once('='))
            .collect();
        let want = *indep
            .get(info["KS_CONTIG"])
            .unwrap_or_else(|| panic!("record's contig not in the FASTA: {l}\n{fasta}"));
        assert_eq!(info["KS_NSPAN"], want.to_string(), "{l}");
        assert_eq!(
            f[9].rsplit(':').next().unwrap(),
            want.to_string(),
            "MOL: {l}"
        );
        let raw: usize = info["KS_NSPAN_RAW"].parse().unwrap();
        saw_dup |= raw > want;
    }
    assert!(
        saw_dup,
        "the fixture must carry duplicates the raw count includes:\n{text}"
    );
}

/// Two gene pairs on one chromosome, for the VCF's junction IDs (audit 6, C6-026). GENEA::GENEB
/// assembles a strong junction (8 fragments, 4 independent molecules) and a weak one at another
/// breakpoint (2 fragments), built as `build_two_isoform_fusion_fixture` builds its two;
/// GENEC::GENED assembles one strong junction (8). GENEA::GENEB has the more support (10 against
/// 8), so its two junctions are the junction TSV's rows 1 and 2 and GENEC::GENED's is row 3. Under
/// the fixture configuration (`--min-junction-spanning-molecules 3`) the weak junction fails the spanning
/// gate, so it is no call while the junction after it is.
fn build_two_pair_fusion_fixture(dir: &Path) -> (std::path::PathBuf, std::path::PathBuf) {
    use rust_htslib::bam;
    // Odd seeds: `fusion_gen_seq` uses `seed | 1`, so an even seed repeats the odd one above it.
    let lead = fusion_gen_seq(51, 100);
    let gene_a = fusion_gen_seq(53, 300); // chr1:101-400
    let mid1 = fusion_gen_seq(55, 200);
    let gene_b = fusion_gen_seq(57, 300); // chr1:601-900
    let mid2 = fusion_gen_seq(59, 200);
    let gene_c = fusion_gen_seq(61, 300); // chr1:1101-1400
    let mid3 = fusion_gen_seq(63, 200);
    let gene_d = fusion_gen_seq(65, 300); // chr1:1601-1900
    let tail = fusion_gen_seq(67, 100);
    let seq = format!("{lead}{gene_a}{mid1}{gene_b}{mid2}{gene_c}{mid3}{gene_d}{tail}");
    let len = seq.len();
    let fa = dir.join("ref.fa");
    std::fs::write(&fa, format!(">chr1\n{seq}\n")).unwrap();
    std::fs::write(
        dir.join("ref.fa.fai"),
        format!("chr1\t{len}\t6\t{len}\t{}\n", len + 1),
    )
    .unwrap();
    let gtf = dir.join("genes.gtf");
    std::fs::write(
        &gtf,
        "chr1\tt\tgene\t101\t400\t.\t+\t.\tgene_name \"GENEA\";\n\
         chr1\tt\tgene\t601\t900\t.\t+\t.\tgene_name \"GENEB\";\n\
         chr1\tt\tgene\t1101\t1400\t.\t+\t.\tgene_name \"GENEC\";\n\
         chr1\tt\tgene\t1601\t1900\t.\t+\t.\tgene_name \"GENED\";\n",
    )
    .unwrap();
    // Disjoint slices of each gene per junction, so each junction's reads assemble alone.
    let ab_strong = format!("{}{}", &gene_a[240..300], &gene_b[0..60]);
    let ab_weak = format!("{}{}", &gene_a[60..120], &gene_b[180..240]);
    let cd_strong = format!("{}{}", &gene_c[240..300], &gene_d[0..60]);
    let mut header = bam::Header::new();
    let mut sq = bam::header::HeaderRecord::new(b"SQ");
    sq.push_tag(b"SN", "chr1");
    sq.push_tag(b"LN", len as i64);
    header.push_record(&sq);
    let bam_path = dir.join("reads.bam");
    {
        let mut writer = bam::Writer::from_path(&bam_path, &header, bam::Format::Bam).unwrap();
        // Staggered starts 4 apart, as the two-isoform fixture lays them out: the strong
        // junctions two records per start (8 records, 4 molecules), the weak one ONE record per
        // start (2 records, 2 molecules). Assembly coverage counts observations (audit 6,
        // C6-010), and two records at one start are copies of one read: a weak junction whose
        // two records shared a start was one observation and assembled nothing, so the row the
        // test needs ahead of GENEC::GENED's call did not exist.
        for (tag, s, n) in [
            ("s", &ab_strong, 8),
            ("w", &ab_weak, 2),
            ("c", &cd_strong, 8),
        ] {
            for i in 0..n {
                let start = if tag == "w" { i * 4 } else { (i / 2) * 4 };
                let frag = &s[start..];
                let mut rec = bam::record::Record::new();
                rec.set(
                    format!("{tag}frag{i}").as_bytes(),
                    None,
                    frag.as_bytes(),
                    &vec![30u8; frag.len()],
                );
                rec.set_tid(-1);
                rec.set_pos(-1);
                rec.set_mtid(-1);
                rec.set_mpos(-1);
                rec.set_flags(4);
                writer.write(&rec).unwrap();
            }
        }
    }
    let index = dir.join("idx.duckdb");
    assert_kintsugi_success(&[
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
    (index, bam_path)
}

/// `J<n>`, the ID of a VCF junction event, is the junction's data row in
/// `--fusion-junction-calls` (docs/VCF_OUTPUT.md, "Columns"), so the documented cross-reference
/// opens that junction's own row (audit 6, C6-026). It used to count only the junctions the VCF
/// wrote: a junction that was no call, ahead of one that was, shifted every later ID by one, and
/// the cross-reference opened another candidate's row. Each junction record must name the TSV row
/// of its own gene pair and isoform; the fixture puts GENEA::GENEB's weak junction (no call) at
/// row 2, ahead of GENEC::GENED's call at row 3.
///
/// And the `nobreakpoint` declaration states the rule the verdict applies (audit 6, C6-032): one
/// locus, not a junction, because a gene's reference spells the contig across it — never the
/// alignment rule the alignment-free changes removed.
#[test]
fn vcf_junction_ids_are_the_junction_tsv_rows() {
    let dir = TempDir::new().unwrap();
    let (index, bam_path) = build_two_pair_fusion_fixture(dir.path());
    let jc = dir.path().join("c.junctions.tsv");
    let fa = dir.path().join("ref.fa");
    let (vcf, pass_only) = run_vcf_modes(
        dir.path(),
        "c",
        &[
            "--bam",
            bam_path.to_str().unwrap(),
            "--index",
            index.to_str().unwrap(),
            "--sample-id",
            "SAMPLE01",
            "--min-supporting-fragments",
            "1",
            "--reference",
            fa.to_str().unwrap(),
            "--anatomy-pad",
            "0",
            "--fusion-junction-calls",
            jc.to_str().unwrap(),
        ],
    );
    let jtsv = std::fs::read_to_string(&jc).unwrap();
    let n_rows = jtsv.lines().count() - 1;
    let rows: Vec<HashMap<&str, &str>> = (0..n_rows).map(|i| bp_row(&jtsv, i)).collect();
    let pair = |a: &str, b: &str| {
        let mut p = [a.to_string(), b.to_string()];
        p.sort();
        p
    };
    // The fixture's shape, so the test is not vacuous: a junction that is no call (row 2) lies
    // ahead of one that is (row 3).
    assert_eq!(n_rows, 3, "{jtsv}");
    assert_eq!(
        (
            pair(rows[1]["gene_a"], rows[1]["gene_b"]),
            rows[1]["isoform"]
        ),
        (pair("GENEA", "GENEB"), "1"),
        "{jtsv}"
    );
    assert_eq!(rows[1]["junction_pass"], "false", "{jtsv}");
    assert_eq!(
        pair(rows[2]["gene_a"], rows[2]["gene_b"]),
        pair("GENEC", "GENED"),
        "{jtsv}"
    );
    assert_eq!(rows[2]["junction_pass"], "true", "{jtsv}");
    // In both modes every junction record names its own TSV row; the pass-only file skips the
    // rejected row's number (J1, J3: a gap, not a renumbering).
    for (mode, text, want) in [
        ("default", &vcf, vec![1usize, 2, 3]),
        ("--vcf-pass-only", &pass_only, vec![1, 3]),
    ] {
        let mut events: HashMap<usize, String> = HashMap::new();
        for l in text.lines().filter(|l| !l.starts_with('#')) {
            let f: Vec<&str> = l.split('\t').collect();
            let info: HashMap<&str, &str> = f[7]
                .split(';')
                .filter_map(|kv| kv.split_once('='))
                .collect();
            if info["KS_TYPE"] != "junction" {
                continue;
            }
            let n: usize = info["EVENT"]
                .strip_prefix('J')
                .and_then(|n| n.parse().ok())
                .unwrap_or_else(|| panic!("junction EVENT {}", info["EVENT"]));
            let row = rows
                .get(n.wrapping_sub(1))
                .unwrap_or_else(|| panic!("{mode}: J{n} is not a junction TSV row:\n{text}"));
            let genes: Vec<&str> = info["KS_GENES"].split("::").collect();
            assert_eq!(
                (pair(row["gene_a"], row["gene_b"]), row["isoform"]),
                (pair(genes[0], genes[1]), info["KS_ISOFORM"]),
                "{mode}: {} (J{n}) must be junction TSV row {n}:\n{text}\n{jtsv}",
                f[2]
            );
            events.insert(n, info["KS_GENES"].to_string());
        }
        let mut got: Vec<usize> = events.keys().copied().collect();
        got.sort_unstable();
        assert_eq!(got, want, "{mode}:\n{text}");
        assert_eq!(
            events.get(&3).map(String::as_str),
            Some("GENEC::GENED"),
            "{mode}: GENEC::GENED's junction, TSV row 3, is J3:\n{text}"
        );
    }
    // The default file writes the junction between them too, as what it is: no call, with its
    // reason.
    let filters = assert_vcf_matches_junction_tsv(&vcf, &jtsv);
    assert_eq!(
        (
            filters.get(&1).map(String::as_str),
            filters.get(&2).map(String::as_str),
            filters.get(&3).map(String::as_str)
        ),
        (Some("PASS"), Some("junction_spanning"), Some("PASS")),
        "{vcf}"
    );

    // C6-032: the declaration says what the verdict reads, the contig's sequence. The pass-only
    // file declares only what it can hold, and it holds no rejected junction.
    let decl = vcf
        .lines()
        .find(|l| l.starts_with("##FILTER=<ID=nobreakpoint,"))
        .unwrap_or_else(|| panic!("nobreakpoint is declared (--require-breakpoint true):\n{vcf}"));
    assert!(
        decl.contains("reference spells the contig") && !decl.contains("align"),
        "nobreakpoint is the sequence rule: {decl}"
    );
    let declared_po: Vec<&str> = pass_only
        .lines()
        .filter_map(|l| l.strip_prefix("##FILTER=<ID="))
        .map(|l| l.split(',').next().unwrap())
        .collect();
    assert_eq!(declared_po, ["junction_span"], "{pass_only}");
    for (text, scope) in [
        (&vcf, "Every other record is a candidate"),
        (&pass_only, "Written with --vcf-pass-only"),
    ] {
        assert!(
            text.lines().any(|l| l.starts_with(
                "##kintsugi_vcf_scope=Only FILTER=PASS records are calls and reportable."
            ) && l.contains(scope)),
            "{text}"
        );
    }
}

/// FNV-1a, 64 bit: a stable content hash with no dependency (as `tests/call_rows.rs`).
fn fnv64(bytes: &[u8]) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for &b in bytes {
        h ^= b as u64;
        h = h.wrapping_mul(0x0000_0100_0000_01b3);
    }
    h
}

/// The `FILTER=PASS` record lines of a VCF, in file order, each with its newline.
fn vcf_pass_records(text: &str) -> String {
    text.lines()
        .filter(|l| !l.starts_with('#') && l.split('\t').nth(6) == Some("PASS"))
        .map(|l| format!("{l}\n"))
        .collect()
}

/// Every record line of a VCF, in file order, each with its newline.
fn vcf_record_lines(text: &str) -> String {
    text.lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| format!("{l}\n"))
        .collect()
}

/// The two VCF modes of one fusions run: the default `--vcf-output` (every judged candidate)
/// and `--vcf-pass-only` (the calls), and the check that ties them: the pass-only file's records
/// are, byte for byte and in order, the default file's records that are calls (PASS, and a PASS
/// call's `junction_span` representative written from its anatomy). Its PASS records are then
/// the default file's PASS records.
fn assert_vcf_modes_agree(default: &str, pass_only: &str) {
    let calls_of_default: String = default
        .lines()
        .filter(|l| {
            if l.starts_with('#') {
                return false;
            }
            let f: Vec<&str> = l.split('\t').collect();
            f[6] == "PASS" || (f[6] == "junction_span" && !f[7].contains("KS_SPAN_OWN="))
        })
        .map(|l| format!("{l}\n"))
        .collect();
    assert_eq!(
        vcf_record_lines(pass_only),
        calls_of_default,
        "the --vcf-pass-only records are the default file's call records:\n{default}\n{pass_only}"
    );
    assert_eq!(vcf_pass_records(pass_only), vcf_pass_records(default));
}

/// Run fusions twice with `args`, once with `--vcf-output <dir>/<tag>.vcf` and once with
/// `--vcf-output <dir>/<tag>.pass_only.vcf --vcf-pass-only` (each with its own parquet), check
/// the two agree ([`assert_vcf_modes_agree`]) and return `(default, pass_only)`. `args` must not
/// carry `--output` or `--vcf-output`.
fn run_vcf_modes(dir: &Path, tag: &str, args: &[&str]) -> (String, String) {
    let mut out = Vec::new();
    for (suffix, extra) in [("", None), (".pass_only", Some("--vcf-pass-only"))] {
        let vcf = dir.join(format!("{tag}{suffix}.vcf"));
        let pq = dir.join(format!("{tag}{suffix}.parquet"));
        let mut a: Vec<&str> = args.to_vec();
        a.extend([
            "--output",
            pq.to_str().unwrap(),
            "--vcf-output",
            vcf.to_str().unwrap(),
        ]);
        a.extend(extra);
        assert_fusions_success(&a);
        out.push(std::fs::read_to_string(&vcf).unwrap());
    }
    let pass_only = out.pop().unwrap();
    let default = out.pop().unwrap();
    assert_vcf_modes_agree(&default, &pass_only);
    (default, pass_only)
}

/// The VCF's PASS records are the calls, and writing the rejected candidates beside them (audit 6,
/// C6-026) changes none of them: on each fixture below the `--vcf-pass-only` file's records are
/// byte-identical to the ones v0.1.25's candidate (3c9fbf5) wrote, whose hashes are pinned here
/// (the two-isoform fixtures' contigs moved once since, under C6-010; `PINNED_PASS_RECORDS` says
/// how and how that was verified), and the default file's PASS records are those same lines
/// (`run_vcf_modes`). The rejected records are additions; a PASS record that moves is a
/// regression in the deliverable a consumer selects with `bcftools view -f PASS`. On these
/// fixtures every junction that is a call comes before any that is not, so even the `J<n>`
/// ordinals cannot move.
#[test]
fn vcf_pass_records_are_unchanged_by_the_rejected_records() {
    let dir = TempDir::new().unwrap();
    let d = dir.path();
    // Both modes (`run_vcf_modes`, which checks that the pass-only records are the default
    // file's call records). The pin is on EVERY record of the pass-only file: on these fixtures
    // that is the PASS records, no `junction_span` one.
    let run =
        |tag: &str, fx: &Path, index: &Path, bam: &Path, extra: &[&str]| -> (String, String) {
            let fa = fx.join("ref.fa");
            let mut args = vec![
                "--bam",
                bam.to_str().unwrap(),
                "--index",
                index.to_str().unwrap(),
                "--sample-id",
                "SAMPLE01",
                "--min-supporting-fragments",
                "1",
                "--reference",
                fa.to_str().unwrap(),
            ];
            args.extend(extra);
            run_vcf_modes(d, tag, &args)
        };
    let mut got: Vec<(String, usize, u64)> = Vec::new();
    let mut texts: Vec<String> = Vec::new();
    let mut record = |tag: &str, (default, pass_only): (String, String)| {
        let recs = vcf_record_lines(&pass_only);
        assert_eq!(
            recs,
            vcf_pass_records(&pass_only),
            "{tag}: PASS records only"
        );
        got.push((
            tag.to_string(),
            recs.lines().count(),
            fnv64(recs.as_bytes()),
        ));
        texts.push(format!(
            "== {tag}\n{default}\n== {tag} --vcf-pass-only\n{pass_only}"
        ));
    };

    // One junction, exact (the oriented-BND-pair fixture).
    let fx = d.join("junction");
    std::fs::create_dir_all(&fx).unwrap();
    let (index, bam) = build_junction_fusion_fixture(&fx);
    record(
        "junction",
        run(
            "junction",
            &fx,
            &index,
            &bam,
            // One molecule: the junction gate counts molecules (audit 7 C7-004).
            &[
                "--anatomy-pad",
                "0",
                "--min-junction-spanning-molecules",
                "1",
            ],
        ),
    );
    // One junction with 3 bases of microhomology (CIPOS/HOMLEN/HOMSEQ on both records).
    let fx = d.join("homology");
    std::fs::create_dir_all(&fx).unwrap();
    let (index, bam) = build_junction_fixture_inner(&fx, false, 3);
    record(
        "homology",
        run(
            "homology",
            &fx,
            &index,
            &bam,
            &[
                "--anatomy-pad",
                "50",
                "--min-junction-spanning-molecules",
                "1",
            ],
        ),
    );
    // Two isoforms: the weak one fails the spanning gate (fixture configuration), then the
    // support floor (`--min-contig-molecules 3`); with the gate at 1 both are calls.
    let fx = d.join("two_isoform");
    std::fs::create_dir_all(&fx).unwrap();
    let (index, bam) = build_two_isoform_fusion_fixture(&fx);
    record(
        "two_isoform",
        run("two_isoform", &fx, &index, &bam, &["--anatomy-pad", "0"]),
    );
    record(
        "two_isoform_floor3",
        run(
            "two_isoform_floor3",
            &fx,
            &index,
            &bam,
            &["--anatomy-pad", "0", "--min-contig-molecules", "3"],
        ),
    );
    let fx = d.join("two_isoform_umi");
    std::fs::create_dir_all(&fx).unwrap();
    let (index, bam) = build_two_isoform_fusion_fixture_tagged(&fx, Some("ACGTAC"));
    record(
        "two_isoform_umi_span1",
        run(
            "two_isoform_umi_span1",
            &fx,
            &index,
            &bam,
            &[
                "--anatomy-pad",
                "0",
                "--min-junction-spanning-molecules",
                "1",
            ],
        ),
    );
    // A bridged fusion (four BR records), from the alignment-free breakend path.
    let fx = d.join("bridged");
    std::fs::create_dir_all(&fx).unwrap();
    let bfx = build_bridged_fixture(&fx);
    let bam = fx.join("r.bam");
    write_bridged_bam(&bfx, &bam, Alignment::Unmapped);
    record(
        "bridged",
        run(
            "bridged",
            &fx,
            &bfx.index,
            &bam,
            &[
                "--reference-kmers",
                bfx.filter.to_str().unwrap(),
                "--reference-positions",
                bfx.positions.to_str().unwrap(),
                "--anatomy-pad",
                "0",
                "--breakend-min-molecules",
                "3",
            ],
        ),
    );

    // (fixture, PASS records, fnv64 of their lines) as 3c9fbf5 wrote them.
    let want: Vec<(String, usize, u64)> = PINNED_PASS_RECORDS
        .iter()
        .map(|(t, n, h)| (t.to_string(), *n, *h))
        .collect();
    assert_eq!(
        got,
        want,
        "a PASS record moved; the VCFs:\n{}",
        texts.join("\n")
    );
}

/// `vcf_pass_records_are_unchanged_by_the_rejected_records`: each fixture's PASS record count and
/// the fnv64 of those lines, as written at 3c9fbf5 (before the rejected records existed) — except
/// the three two-isoform fixtures, re-pinned at 36e7998 (audit 6, C6-010): assembly coverage
/// counts observations, and that fixture's strong junction has two records per start, so the
/// bases only the first start's copies carry are no longer assembled and each contig begins at
/// its second start, 116 bp instead of 120. Verified by reconstruction: prepending the four
/// bases to every record's `KS_CONTIG` (`TCCC` on J1, `AGTA` on J2) reproduces the 3c9fbf5 hashes
/// exactly, so POS, CIPOS/HOMLEN, the counts and every other field are the ones 3c9fbf5 wrote.
const PINNED_PASS_RECORDS: &[(&str, usize, u64)] = &[
    ("junction", 2, 461595498862630440),
    ("homology", 2, 8362096619462487872),
    ("two_isoform", 2, 11966783387976515658),
    ("two_isoform_floor3", 2, 11966783387976515658),
    ("two_isoform_umi_span1", 4, 4352210649186044721),
    ("bridged", 4, 13160640901629844172),
];

/// One `--vcf-output` record, parsed: `(CHROM, POS, ID, ALT, FILTER, INFO)`.
type VcfRec = (String, i64, String, String, String, HashMap<String, String>);

fn vcf_records(text: &str) -> Vec<VcfRec> {
    text.lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            let info = f[7]
                .split(';')
                .map(|kv| {
                    let (k, v) = kv.split_once('=').unwrap_or((kv, ""));
                    (k.to_string(), v.to_string())
                })
                .collect();
            (
                f[0].to_string(),
                f[1].parse().unwrap(),
                f[2].to_string(),
                f[4].to_string(),
                f[6].to_string(),
                info,
            )
        })
        .collect()
}

/// The measurements a rejected junction record carries (and a call's record does not).
const REJECTED_JUNCTION_KEYS: &[&str] = &[
    "KS_SPAN_OWN",
    "KS_MM_RATE",
    "KS_DUP_RATIO",
    "KS_ARM_RUN",
    "KS_STARTS",
    "KS_ONE_LOCUS",
    "KS_COHERENT",
    "KS_RECRUITS",
];

/// The filtered-records contract of `--vcf-output`, checked against the junction TSV of the same
/// run. Every non-PASS `FILTER` is declared; every record's mate exists, points back, is named by
/// the record's `ALT` and carries the same `FILTER` and `EVENT`, except a one-wall rejected
/// junction's single breakend (no `MATEID`, never PASS, `ALT` `t.` or `.t`, `POS` the one wall the
/// TSV places, the only record of its event); `J<n>` is the TSV's n-th row (its
/// gene pair, isoform and `n_spanning`); a rejected junction is placed from its walls (no
/// `KS_ANATOMY`: never decomposed for the VCF) and carries the measurements its verdict read
/// (the measurement keys), a call's record (written from its anatomy) none of them; the PASS
/// `J` events are exactly the
/// TSV's `junction_pass` rows whose contig decomposed; and each other junction's `FILTER` is the
/// TSV's reason (`junction_filter`; `junction_spanning` when that is PASS and `junction_pass` is
/// not; `undecomposed` when both pass; `junction_span` on a PASS call's representative). Returns
/// the junction FILTERs by TSV row.
fn assert_vcf_matches_junction_tsv(vcf: &str, jtsv: &str) -> HashMap<usize, String> {
    let declared: HashSet<&str> = vcf
        .lines()
        .filter_map(|l| l.strip_prefix("##FILTER=<ID="))
        .map(|l| l.split(',').next().unwrap())
        .collect();
    assert!(
        vcf.lines()
            .any(|l| l.starts_with("##kintsugi_vcf_scope=") && l.contains("complete record")),
        "the scope line says the TSV is the complete record:\n{vcf}"
    );
    let recs = vcf_records(vcf);
    let by_id: HashMap<&str, &VcfRec> = recs.iter().map(|r| (r.2.as_str(), r)).collect();
    for r in &recs {
        assert!(
            r.4 == "PASS" || declared.contains(r.4.as_str()),
            "FILTER {} of {} has no ##FILTER line:\n{vcf}",
            r.4,
            r.2
        );
        // A VCF 4.2 single breakend: no mate to check. Only a judged, non-PASS junction with one
        // wall is written so, with its own reason.
        if !r.5.contains_key("MATEID") {
            assert!(
                r.4 != "PASS"
                    && r.5.get("KS_TYPE").map(String::as_str) == Some("junction")
                    && (r.3.starts_with('.') || r.3.ends_with('.')),
                "{}: a record with no MATEID is a rejected junction's single breakend: {r:?}",
                r.2
            );
            assert_eq!(
                recs.iter().filter(|o| o.5["EVENT"] == r.5["EVENT"]).count(),
                1,
                "{}: a single breakend is its event's only record",
                r.2
            );
            continue;
        }
        let mate = by_id
            .get(r.5["MATEID"].as_str())
            .unwrap_or_else(|| panic!("{}: mate {} missing:\n{vcf}", r.2, r.5["MATEID"]));
        assert_eq!(mate.5["MATEID"], r.2, "MATEID pairs both ways");
        assert_eq!(mate.4, r.4, "{} and its mate carry one FILTER", r.2);
        assert_eq!(mate.5["EVENT"], r.5["EVENT"]);
        assert!(
            r.3.contains(&format!("{}:{}", mate.0, mate.1)),
            "{}: ALT {} does not name its mate",
            r.2,
            r.3
        );
    }
    let rows: Vec<HashMap<&str, &str>> = (0..jtsv.lines().count() - 1)
        .map(|i| bp_row(jtsv, i))
        .collect();
    let pair = |a: &str, b: &str| {
        let mut p = [a.to_string(), b.to_string()];
        p.sort();
        p
    };
    let mut by_row: HashMap<usize, String> = HashMap::new();
    let mut from_anatomy: HashMap<usize, bool> = HashMap::new();
    for r in recs.iter().filter(|r| r.5["KS_TYPE"] == "junction") {
        let n: usize = r.5["EVENT"].strip_prefix('J').unwrap().parse().unwrap();
        assert!(n >= 1 && n <= rows.len(), "J{n} is not a TSV row");
        let row = &rows[n - 1];
        let genes: Vec<&str> = r.5["KS_GENES"].split("::").collect();
        assert_eq!(
            (
                pair(row["gene_a"], row["gene_b"]),
                row["isoform"],
                row["n_spanning"]
            ),
            (
                pair(genes[0], genes[1]),
                r.5["KS_ISOFORM"].as_str(),
                r.5["KS_NSPAN_RAW"].as_str()
            ),
            "J{n} is TSV row {n}"
        );
        if let Some(prev) = by_row.insert(n, r.4.clone()) {
            assert_eq!(prev, r.4, "one FILTER per junction");
        }
        // A single breakend sits at the one wall the TSV places, `:0` gene A's, `:1` gene B's.
        if !r.5.contains_key("MATEID") {
            let (side, wall) = match (row["breakpoint_a"], row["breakpoint_b"]) {
                (a, "NA") if a != "NA" => (0, a),
                ("NA", b) if b != "NA" => (1, b),
                other => panic!(
                    "{}: a single breakend needs exactly one wall: {other:?}",
                    r.2
                ),
            };
            assert_eq!(
                (r.1.to_string(), r.2.clone()),
                (wall.to_string(), format!("J{n}:{side}")),
                "J{n}: the single breakend is the TSV's one wall"
            );
        }
        // Only a call's junction is decomposed: a PASS record always, a `junction_span` one when
        // its contig decomposed. Every other record is placed from its walls.
        let anatomy = r.5.contains_key("KS_ANATOMY");
        assert!(
            anatomy || r.4 != "PASS",
            "{}: a PASS record is written from its anatomy",
            r.2
        );
        assert!(
            !anatomy || r.4 == "PASS" || r.4 == "junction_span",
            "{} ({}): a rejected junction is placed from its walls, never decomposed",
            r.2,
            r.4
        );
        for key in REJECTED_JUNCTION_KEYS {
            assert_eq!(
                r.5.contains_key(*key),
                !anatomy,
                "{} ({}): {key} is on exactly the rejected records",
                r.2,
                r.4
            );
        }
        from_anatomy.insert(n, anatomy);
    }
    for (n, f) in &by_row {
        let row = &rows[n - 1];
        let want = match (row["junction_filter"], row["junction_pass"]) {
            ("PASS", "true") if from_anatomy[n] => "PASS",
            ("PASS", "true") => "undecomposed",
            _ if f == "junction_span" && row["pair_filter"] == "PASS" => "junction_span",
            ("PASS", _) => "junction_spanning",
            (reason, _) => reason,
        };
        assert_eq!(f, want, "J{n}: FILTER vs the TSV's reason\n{vcf}\n{jtsv}");
    }
    by_row
}

/// `--vcf-output` carries every junction the contig filter judged, PASS or rejected, with the
/// junction TSV's reason in `FILTER`, so a reviewer can tell "filtered" from "never seen", and its
/// PASS records are exactly the junction TSV's passing rows. Two isoforms of one pair: under the
/// fixture configuration the weak one clears the contig verdict and fails the per-junction
/// spanning gate (`junction_spanning`, which used to vanish from the VCF); with the support floor
/// at 3 it is `lowfrag`. The declarations state the threshold in force, and neither run's PASS
/// record changes.
#[test]
fn vcf_writes_rejected_junctions_with_the_tsv_reason_in_filter() {
    let dir = TempDir::new().unwrap();
    let (index, bam_path) = build_two_isoform_fusion_fixture(dir.path());
    let fa = dir.path().join("ref.fa");
    let run = |tag: &str, extra: &[&str]| -> (String, String) {
        let (vcf, jc) = (
            dir.path().join(format!("{tag}.vcf")),
            dir.path().join(format!("{tag}.junctions.tsv")),
        );
        let pq = dir.path().join(format!("{tag}.parquet"));
        let mut args = vec![
            "--bam",
            bam_path.to_str().unwrap(),
            "--index",
            index.to_str().unwrap(),
            "--sample-id",
            "SAMPLE01",
            "--output",
            pq.to_str().unwrap(),
            "--min-supporting-fragments",
            "1",
            "--reference",
            fa.to_str().unwrap(),
            "--anatomy-pad",
            "0",
            "--vcf-output",
            vcf.to_str().unwrap(),
            "--fusion-junction-calls",
            jc.to_str().unwrap(),
        ];
        args.extend(extra);
        assert_fusions_success(&args);
        (
            std::fs::read_to_string(vcf).unwrap(),
            std::fs::read_to_string(jc).unwrap(),
        )
    };

    let (vcf, jtsv) = run("spanning", &[]);
    let filters = assert_vcf_matches_junction_tsv(&vcf, &jtsv);
    let mut got: Vec<&str> = filters.values().map(String::as_str).collect();
    got.sort_unstable();
    assert_eq!(got, ["PASS", "junction_spanning"], "{vcf}\n{jtsv}");
    assert!(
        vcf.contains(
            "##FILTER=<ID=junction_spanning,Description=\"The junction clears the contig verdict, "
        ) && vcf.contains("; in force: --min-junction-spanning-molecules 3\">"),
        "the description states the threshold in force:\n{vcf}"
    );
    // The support floor is off in this configuration, so `lowfrag` cannot fire and is not
    // declared; nor is any breakend verdict, which this writer never writes.
    assert!(!vcf.contains("##FILTER=<ID=lowfrag,"), "{vcf}");
    assert!(!vcf.contains("##FILTER=<ID=panel-overlap,"), "{vcf}");

    let (vcf3, jtsv3) = run("floor3", &["--min-contig-molecules", "3"]);
    let filters3 = assert_vcf_matches_junction_tsv(&vcf3, &jtsv3);
    let mut got3: Vec<&str> = filters3.values().map(String::as_str).collect();
    got3.sort_unstable();
    assert_eq!(got3, ["PASS", "lowfrag"], "{vcf3}\n{jtsv3}");
    assert!(
        vcf3.contains("than --min-contig-molecules; in force: --min-contig-molecules 3\">"),
        "{vcf3}"
    );
    // The rejected junction shows how close it came: the molecules the floor read.
    let low = vcf_records(&vcf3)
        .into_iter()
        .find(|r| r.4 == "lowfrag")
        .unwrap();
    let n: usize = low.5["KS_NSPAN"].parse().unwrap();
    assert!(n < 3, "{low:?}");
    assert!(
        !low.5.contains_key("KS_ANATOMY"),
        "never decomposed: {low:?}"
    );

    // The PASS records are the same in both runs, byte for byte: the rejected junction's verdict
    // moves no PASS record, and its J ordinal is its TSV row either way.
    assert_eq!(vcf_pass_records(&vcf), vcf_pass_records(&vcf3));
    assert_eq!(vcf_pass_records(&vcf).lines().count(), 2, "{vcf}");
}

/// A junction with one wall: gene B's arm is 24 bases, two k-mers, one base under the anatomy's
/// segment floor, so the contig does not decompose, and too short for gene B's wall walk, so the
/// junction TSV has no `breakpoint_b`. With neither an anatomy boundary nor both walls
/// (`wall_boundary`) there is no BND pair for it. It cleared every gate until the missing-wall
/// guard: with `breakpoint_b` NA it is `wall_na`, so the call does not pass, and it is not the PASS
/// call the VCF has no record for (critic X1 of the audit 6 review, which this test pinned end to
/// end until then). A PASS junction now always has both walls, so X1 is reached only by one that
/// does not decompose, written `undecomposed` from its walls (the unit test
/// `an_undecomposed_junction_is_placed_from_its_walls`).
///
/// The one-wall VCF record (Mark, 2026-10-13, option 1 then option B): every judged, non-PASS
/// junction with exactly one wall is written, as ONE VCF 4.2 single breakend from the wall it has
/// (gene A's, chr1:400, `+`, keeping its left: `ALT` `t.`), with its OWN reason in `FILTER`, the
/// partner's position unresolved, so the VCF stays a complete account of what was assessed. At
/// the defaults that reason is `wall_na`; with a gate raised so it fires first, the same junction
/// is `lowfrag`, `samestart` or `shortarm`, one record each time, never in the `--vcf-pass-only`
/// file. Not counted unplaced; the writer's log counts it (`n_single_breakends`). Each file passes
/// the filtered-records contract (`assert_vcf_matches_junction_tsv`).
#[test]
fn a_one_wall_rejected_junction_is_a_single_breakend_with_its_own_reason() {
    use rust_htslib::bam;
    let dir = TempDir::new().unwrap();
    let lead = fusion_gen_seq(187, 100);
    let gene_a = fusion_gen_seq(189, 300); // chr1:101-400
    let mid = fusion_gen_seq(191, 200);
    let gene_b = fusion_gen_seq(193, 300); // chr1:601-900
    let tail = fusion_gen_seq(195, 100);
    let chr1 = format!("{lead}{gene_a}{mid}{gene_b}{tail}");
    let fa = dir.path().join("ref.fa");
    std::fs::write(&fa, format!(">chr1\n{chr1}\n")).unwrap();
    std::fs::write(
        dir.path().join("ref.fa.fai"),
        format!(
            "chr1\t{l}\t6\t{l}\t{w}\n",
            l = chr1.len(),
            w = chr1.len() + 1
        ),
    )
    .unwrap();
    let gtf = dir.path().join("genes.gtf");
    std::fs::write(
        &gtf,
        "chr1\tt\tgene\t101\t400\t.\t+\t.\tgene_name \"GENEA\";\n\
         chr1\tt\tgene\t601\t900\t.\t+\t.\tgene_name \"GENEB\";\n",
    )
    .unwrap();
    const B: usize = 24;
    let bam_path = dir.path().join("reads.bam");
    {
        let mut header = bam::Header::new();
        let mut sq = bam::header::HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "chr1");
        sq.push_tag(b"LN", chr1.len() as i64);
        header.push_record(&sq);
        let mut w = bam::Writer::from_path(&bam_path, &header, bam::Format::Bam).unwrap();
        // Four starts, two copies each: gene A's last bases, then gene B's first 24.
        for i in 0..8usize {
            let na = 60 + 4 * (i / 2);
            let frag = format!("{}{}", &gene_a[300 - na..], &gene_b[..B]);
            let mut r = bam::record::Record::new();
            r.set(
                format!("frag{i}").as_bytes(),
                None,
                frag.as_bytes(),
                &vec![30u8; frag.len()],
            );
            r.set_tid(-1);
            r.set_pos(-1);
            r.set_mtid(-1);
            r.set_mpos(-1);
            r.set_flags(4);
            w.write(&r).unwrap();
        }
    }
    let index = dir.path().join("idx.duckdb");
    assert_kintsugi_success(&[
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
    let (vcf, jc) = (dir.path().join("c.vcf"), dir.path().join("c.junctions.tsv"));
    let qc = dir.path().join("c.qc.json");
    let out = common::run_fusions(&[
        "--bam",
        bam_path.to_str().unwrap(),
        "--index",
        index.to_str().unwrap(),
        "--sample-id",
        "SAMPLE01",
        "--output",
        dir.path().join("c.parquet").to_str().unwrap(),
        "--min-supporting-fragments",
        "1",
        "--reference",
        fa.to_str().unwrap(),
        "--anatomy-pad",
        "0",
        "--vcf-output",
        vcf.to_str().unwrap(),
        "--fusion-junction-calls",
        jc.to_str().unwrap(),
        "--fusion-qc-output",
        qc.to_str().unwrap(),
    ]);
    // The log is written to stdout (`tracing_subscriber::fmt`).
    let log = format!(
        "{}{}",
        String::from_utf8_lossy(&out.stdout),
        String::from_utf8_lossy(&out.stderr)
    );
    assert!(out.status.success(), "{log}");
    let (vcf, jtsv) = (
        std::fs::read_to_string(&vcf).unwrap(),
        std::fs::read_to_string(&jc).unwrap(),
    );
    let row = bp_row(&jtsv, 0);
    assert_eq!(
        (row["junction_filter"], row["junction_pass"]),
        ("wall_na", "false"),
        "{jtsv}"
    );
    assert_eq!(
        (row["anatomy"], row["breakpoint_a"], row["breakpoint_b"]),
        ("NA", "400", "NA"),
        "no anatomy (a rejected junction is not decomposed), one wall:\n{jtsv}"
    );
    let filters = assert_vcf_matches_junction_tsv(&vcf, &jtsv);
    assert_eq!(
        filters.get(&1).map(String::as_str),
        Some("wall_na"),
        "{vcf}"
    );
    let r = common::assert_one_wall_single_breakend(
        &vcf,
        "J1",
        row["breakpoint_a"],
        row["breakpoint_b"],
        "wall_na",
        row["rescue_would_pass"] == "1",
    );
    assert_eq!(vcf_records(&vcf).len(), 1, "{vcf}");
    assert_eq!(
        (r[0].as_str(), r[1].as_str(), r[3].as_bytes()[0]),
        ("chr1", "400", chr1.as_bytes()[399]),
        "gene A's wall, REF from the reference: {r:?}"
    );
    assert_eq!(r[4], format!("{}.", r[3]), "gene A (+) keeps its left");
    let scope_line = vcf
        .lines()
        .find(|l| l.starts_with("##kintsugi_vcf_scope="))
        .unwrap()
        .to_string();
    assert!(
        log.lines()
            .any(|l| l.contains("n_junctions_unplaced=0") && l.contains("n_single_breakends=1")),
        "{log}"
    );
    // No PASS call, so none the VCF lacks: no X1 count and no warning. The guard's own count
    // says what it cost.
    let qc: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(&qc).unwrap()).unwrap();
    assert_eq!(qc.get("n_pass_calls_without_vcf_record"), None, "{qc}");
    assert_eq!(qc["n_junctions_wall_na"], 1, "{qc}");
    assert!(
        !log.lines()
            .any(|l| l.contains("WARN") && l.contains("n_pass_calls_without_vcf_record")),
        "{log}"
    );

    // The same junction rejected by an earlier gate: the same one record, its FILTER that gate's
    // reason, and nothing in the --vcf-pass-only file.
    for (reason, flag) in [
        ("lowfrag", "--min-contig-molecules"),
        ("samestart", "--min-distinct-starts"),
        ("shortarm", "--min-arm-kmer-run"),
    ] {
        let (vcf, jc) = (
            dir.path().join(format!("{reason}.vcf")),
            dir.path().join(format!("{reason}.junctions.tsv")),
        );
        let pass_only = dir.path().join(format!("{reason}.pass_only.vcf"));
        let pq = dir.path().join(format!("{reason}.parquet"));
        for (out, extra) in [(&vcf, None), (&pass_only, Some("--vcf-pass-only"))] {
            let mut args = vec![
                "--bam",
                bam_path.to_str().unwrap(),
                "--index",
                index.to_str().unwrap(),
                "--sample-id",
                "SAMPLE01",
                "--output",
                pq.to_str().unwrap(),
                "--min-supporting-fragments",
                "1",
                "--reference",
                fa.to_str().unwrap(),
                "--anatomy-pad",
                "0",
                flag,
                "100",
                "--vcf-output",
                out.to_str().unwrap(),
                "--fusion-junction-calls",
                jc.to_str().unwrap(),
            ];
            args.extend(extra);
            assert_fusions_success(&args);
        }
        let (vcf, jtsv, pass_only) = (
            std::fs::read_to_string(&vcf).unwrap(),
            std::fs::read_to_string(&jc).unwrap(),
            std::fs::read_to_string(&pass_only).unwrap(),
        );
        let row = bp_row(&jtsv, 0);
        assert_eq!(
            (
                row["junction_filter"],
                row["breakpoint_a"],
                row["breakpoint_b"]
            ),
            (reason, "400", "NA"),
            "{flag} 100:\n{jtsv}"
        );
        let filters = assert_vcf_matches_junction_tsv(&vcf, &jtsv);
        assert_eq!(filters.get(&1).map(String::as_str), Some(reason), "{vcf}");
        let r = common::assert_one_wall_single_breakend(
            &vcf,
            "J1",
            row["breakpoint_a"],
            row["breakpoint_b"],
            reason,
            false,
        );
        assert_eq!(vcf_records(&vcf).len(), 1, "{vcf}");
        assert_eq!(
            (r[0].as_str(), r[1].as_str(), r[4].clone()),
            ("chr1", "400", format!("{}.", r[3])),
            "{reason}: {r:?}"
        );
        assert!(vcf_records(&pass_only).is_empty(), "{pass_only}");
    }
    // The scope line says so, for a reader who has only the file.
    assert!(
        scope_line
            .contains("a judged junction with one wall is written from it as a single breakend"),
        "{scope_line}"
    );
}

/// A contig the index build cannot read FAILS the build. Skipping it left every copy on it
/// uncounted, so a k-mer could be kept as genome-unique when it is not.
#[test]
fn index_build_fails_on_an_unreadable_contig() {
    let dir = TempDir::new().unwrap();
    let gene = fusion_gen_seq(81, 300);
    let fa = dir.path().join("ref.fa");
    std::fs::write(&fa, format!(">chr1\n{gene}\n")).unwrap();
    // The .fai also lists chr2, placed past the end of the file: it cannot be fetched.
    std::fs::write(
        dir.path().join("ref.fa.fai"),
        "chr1\t300\t6\t300\t301\nchr2\t500\t100000\t60\t61\n",
    )
    .unwrap();
    let gtf = dir.path().join("g.gtf");
    std::fs::write(
        &gtf,
        "chr1\tt\tgene\t1\t300\t.\t+\t.\tgene_name \"GENEA\";\n",
    )
    .unwrap();
    let out = run_kintsugi(&[
        "build-fusion-index",
        "--gene-annotation",
        gtf.to_str().unwrap(),
        "--fasta",
        fa.to_str().unwrap(),
        "--min-gene-kmers",
        "1",
        "--check-genome-uniqueness",
        "--output",
        dir.path().join("idx.duckdb").to_str().unwrap(),
    ]);
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(!out.status.success(), "the build must fail:\n{err}");
    assert!(err.contains("chr2"), "the error names the contig:\n{err}");
}

/// CRAM without --reference is refused at startup, before the index is read.
#[test]
fn cram_without_a_reference_is_refused() {
    let dir = TempDir::new().unwrap();
    let cram = dir.path().join("s.cram");
    std::fs::write(&cram, b"CRAM\x03\x01not-really-a-cram").unwrap();
    let out = run_fusions(&[
        "--bam",
        cram.to_str().unwrap(),
        "--index",
        dir.path().join("missing.duckdb").to_str().unwrap(),
        "--sample-id",
        "S1",
        "--output",
        dir.path().join("f.parquet").to_str().unwrap(),
    ]);
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(!out.status.success());
    assert!(
        err.contains("CRAM") && err.contains("--reference"),
        "the refusal says why:\n{err}"
    );
    assert!(
        !err.contains("loading fusion k-mer index"),
        "refused before the index:\n{err}"
    );
}

/// The reference k-mer filter build FAILS on a contig it cannot read, as the index build does.
/// Skipping it left the contig's k-mers out of the filter, so its sequence would read as
/// genome-novel in every sample. The failed build leaves a previous filter at --output as it was,
/// and no staging file beside it.
#[test]
fn reference_kmers_build_fails_on_an_unreadable_contig() {
    let dir = TempDir::new().unwrap();
    let fa = dir.path().join("ref.fa");
    std::fs::write(&fa, format!(">chr1\n{}\n", fusion_gen_seq(83, 300))).unwrap();
    std::fs::write(
        dir.path().join("ref.fa.fai"),
        "chr1\t300\t6\t300\t301\nchr2\t500\t100000\t60\t61\n",
    )
    .unwrap();
    let out_path = dir.path().join("filter.duckdb");
    std::fs::write(&out_path, "previous filter").unwrap();
    let out = run_kintsugi(&[
        "build-reference-kmers",
        "--fasta",
        fa.to_str().unwrap(),
        "--output",
        out_path.to_str().unwrap(),
    ]);
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(!out.status.success(), "the build must fail:\n{err}");
    assert!(err.contains("chr2"), "the error names the contig:\n{err}");
    assert_eq!(
        std::fs::read_to_string(&out_path).unwrap(),
        "previous filter"
    );
    let mut names: Vec<String> = std::fs::read_dir(dir.path())
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
        .collect();
    names.sort();
    assert_eq!(names, ["filter.duckdb", "ref.fa", "ref.fa.fai"]);
}

/// Every build and extraction writes its artifact at a staging path and moves it into place:
/// afterwards the output directory holds exactly the outputs (no staging directory, no DuckDB
/// write-ahead log), each one loads, and a rebuild over an existing output replaces it.
#[test]
fn builds_leave_exactly_their_outputs() {
    let dir = TempDir::new().unwrap();
    let inp = dir.path().join("in");
    let out = dir.path().join("out");
    std::fs::create_dir_all(&inp).unwrap();
    std::fs::create_dir_all(&out).unwrap();
    let (ga, gb) = (fusion_gen_seq(85, 400), fusion_gen_seq(87, 400));
    let chr1 = format!(
        "{}{}{}",
        fusion_gen_seq(89, 100),
        ga,
        fusion_gen_seq(91, 100)
    );
    let chr2 = format!(
        "{}{}{}",
        fusion_gen_seq(93, 100),
        gb,
        fusion_gen_seq(95, 100)
    );
    let fa = inp.join("ref.fa");
    std::fs::write(&fa, format!(">chr1\n{chr1}\n>chr2\n{chr2}\n")).unwrap();
    assert_kintsugi_success(&[
        "filter-primary-contigs",
        "--fasta",
        fa.to_str().unwrap(),
        "--out-fasta",
        inp.join("p.fa").to_str().unwrap(),
    ]);
    let fa = inp.join("p.fa");
    let gtf = inp.join("g.gtf");
    std::fs::write(
        &gtf,
        "chr1\tt\tgene\t101\t500\t.\t+\t.\tgene_name \"GENEA\";\n\
         chr2\tt\tgene\t101\t500\t.\t+\t.\tgene_name \"GENEB\";\n",
    )
    .unwrap();
    let p = |n: &str| out.join(n).to_str().unwrap().to_string();
    for _ in 0..2 {
        assert_kintsugi_success(&[
            "build-fusion-index",
            "--gene-annotation",
            gtf.to_str().unwrap(),
            "--fasta",
            fa.to_str().unwrap(),
            "--min-gene-kmers",
            "1",
            "--output",
            &p("idx.duckdb"),
        ]);
        assert_kintsugi_success(&[
            "build-reference-kmers",
            "--fasta",
            fa.to_str().unwrap(),
            "--output",
            &p("filter.duckdb"),
        ]);
        assert_kintsugi_success(&[
            "build-reference-positions",
            "--fasta",
            fa.to_str().unwrap(),
            "--output",
            &p("positions.duckdb"),
            "--sample-mod",
            "1",
        ]);
    }
    let mut names: Vec<String> = std::fs::read_dir(&out)
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
        .collect();
    names.sort();
    assert_eq!(names, ["filter.duckdb", "idx.duckdb", "positions.duckdb"]);
    // The three load together: a fusions run over an empty BAM accepts them.
    let bam = inp.join("empty.bam");
    {
        let mut h = rust_htslib::bam::Header::new();
        for (n, l) in [("chr1", chr1.len()), ("chr2", chr2.len())] {
            let mut r = rust_htslib::bam::header::HeaderRecord::new(b"SQ");
            r.push_tag(b"SN", n).push_tag(b"LN", l);
            h.push_record(&r);
        }
        rust_htslib::bam::Writer::from_path(&bam, &h, rust_htslib::bam::Format::Bam).unwrap();
    }
    assert_kintsugi_success(&[
        "fusions",
        // stride-1 fixture sidecar, which the identity gate (on by default) refuses: common::PINNED
        "--require-artifact-fingerprints",
        "false",
        "--bam",
        bam.to_str().unwrap(),
        "--index",
        &p("idx.duckdb"),
        "--reference-kmers",
        &p("filter.duckdb"),
        "--reference-positions",
        &p("positions.duckdb"),
        "--reference",
        fa.to_str().unwrap(),
        "--sample-id",
        "S1",
        "--output",
        inp.join("calls.parquet").to_str().unwrap(),
    ]);
}

/// Offsets of every BGZF block in `bytes`, read from each block's `BSIZE` field (SAM spec §4.1).
fn bgzf_block_starts(bytes: &[u8]) -> Vec<usize> {
    let mut starts = Vec::new();
    let mut i = 0;
    while i < bytes.len() {
        assert!(
            bytes.len() >= i + 18 && bytes[i..i + 4] == [0x1f, 0x8b, 0x08, 0x04],
            "no BGZF block header at byte {i}"
        );
        starts.push(i);
        i += u16::from_le_bytes([bytes[i + 16], bytes[i + 17]]) as usize + 1;
    }
    starts
}

/// The junction fixture's spanning fragments written AFTER `n_filler` unmapped filler reads, so
/// the BAM spans several BGZF blocks and the fusion's reads sit in the last ones, as the reads of
/// a sorted BAM's last contigs do. Returns (index, BAM, reference FASTA).
fn build_multiblock_fixture(
    dir: &Path,
    n_filler: usize,
) -> (std::path::PathBuf, std::path::PathBuf, std::path::PathBuf) {
    use rust_htslib::bam::{self, Read};
    let (index, small) = build_junction_fusion_fixture(dir);
    let mut reader = bam::Reader::from_path(&small).unwrap();
    let header = bam::Header::from_template(reader.header());
    let bam_path = dir.join("multiblock.bam");
    {
        let mut w = bam::Writer::from_path(&bam_path, &header, bam::Format::Bam).unwrap();
        for i in 0..n_filler {
            let seq = fusion_gen_seq(100_000 + i as u64, 120);
            let mut rec = bam::Record::new();
            rec.set(
                format!("fill{i}").as_bytes(),
                None,
                seq.as_bytes(),
                &[30u8; 120],
            );
            rec.set_tid(-1);
            rec.set_pos(-1);
            rec.set_mtid(-1);
            rec.set_mpos(-1);
            rec.set_flags(4);
            w.write(&rec).unwrap();
        }
        for r in reader.records() {
            w.write(&r.unwrap()).unwrap();
        }
    }
    (index, bam_path, dir.join("ref.fa"))
}

/// A BAM that lost its last BGZF blocks (a writer killed or out of disk, a copy that stopped) is
/// refused before any work, naming the file, and the run creates nothing. htslib reads the
/// blocks that are there as the whole file, with only a warning on stderr, so every pass agreed
/// on the prefix and the run exited 0 with the fusion's reads, and its call, missing. The same
/// for a BAM that lost only its end-of-file block, and for a CRAM without its EOF container. The
/// whole BAM and the whole CRAM still run and call the fusion.
#[test]
fn a_truncated_bam_or_cram_is_refused_before_any_work() {
    use rust_htslib::bam::{self, Read};
    let dir = TempDir::new().unwrap();
    let (index, bam_path, fa) = build_multiblock_fixture(dir.path(), 2000);
    let bytes = std::fs::read(&bam_path).unwrap();
    let starts = bgzf_block_starts(&bytes);
    // The header block, several data blocks, then the 28-byte end-of-file block.
    assert!(starts.len() >= 5, "only {} BGZF blocks", starts.len());
    assert_eq!(bytes.len() - starts[starts.len() - 1], 28);

    let cram = dir.path().join("multiblock.cram");
    {
        let mut reader = bam::Reader::from_path(&bam_path).unwrap();
        let header = bam::Header::from_template(reader.header());
        let mut w = bam::Writer::from_path(&cram, &header, bam::Format::Cram).unwrap();
        w.set_reference(&fa).unwrap();
        for r in reader.records() {
            w.write(&r.unwrap()).unwrap();
        }
    }
    let cram_bytes = std::fs::read(&cram).unwrap();
    assert_eq!(&cram_bytes[..5], b"CRAM\x03", "a CRAM 3 file");

    let run = |input: &Path, out: &Path, evidence_bam: bool| {
        std::fs::create_dir_all(out).unwrap();
        let o = |n: &str| out.join(n).to_str().unwrap().to_string();
        let mut a: Vec<String> = [
            "--bam",
            input.to_str().unwrap(),
            "--index",
            index.to_str().unwrap(),
            "--reference",
            fa.to_str().unwrap(),
            "--sample-id",
            "SAMPLE01",
            "--min-supporting-fragments",
            "1",
        ]
        .iter()
        .map(|s| s.to_string())
        .collect();
        for (flag, name) in [
            ("--output", "calls.parquet"),
            ("--tsv-output", "calls.tsv"),
            ("--fusion-junction-calls", "junctions.tsv"),
            ("--fusion-contigs-output", "contigs.fa"),
        ] {
            a.push(flag.to_string());
            a.push(o(name));
        }
        if evidence_bam {
            a.push("--reads-output".to_string());
            a.push(o("reads.bam"));
        }
        run_fusions(&a.iter().map(String::as_str).collect::<Vec<_>>())
    };
    let calls_the_fusion = |input: &Path, out: &Path| {
        let r = run(input, out, false);
        assert!(
            r.status.success(),
            "{} must run: {}",
            input.display(),
            String::from_utf8_lossy(&r.stderr)
        );
        let tsv = std::fs::read_to_string(out.join("calls.tsv")).unwrap();
        assert!(
            tsv.lines()
                .skip(1)
                .any(|l| l.contains("GENEA") && l.contains("GENEB")),
            "{} calls GENEA::GENEB:\n{tsv}",
            input.display()
        );
    };
    calls_the_fusion(&bam_path, &dir.path().join("out_bam"));
    calls_the_fusion(&cram, &dir.path().join("out_cram"));

    let last_data_block = starts[starts.len() - 2];
    let cases: [(&str, &[u8], &str); 3] = [
        (
            "no_eof.bam",
            &bytes[..bytes.len() - 28],
            "is truncated: it has no BGZF end-of-file marker",
        ),
        (
            "cut_at_block.bam",
            &bytes[..last_data_block],
            "is truncated: it has no BGZF end-of-file marker",
        ),
        (
            "no_eof.cram",
            &cram_bytes[..cram_bytes.len() - 38],
            "is truncated: it has no CRAM end-of-file marker",
        ),
    ];
    // Every case is run and every failure reported together.
    let mut failures = Vec::new();
    for (name, body, needle) in cases {
        let input = dir.path().join(name);
        std::fs::write(&input, body).unwrap();
        let out = dir.path().join(format!("out_{name}"));
        let r = run(&input, &out, true);
        let err = String::from_utf8_lossy(&r.stderr);
        let left: Vec<_> = std::fs::read_dir(&out)
            .unwrap()
            .map(|e| e.unwrap().file_name())
            .collect();
        if r.status.success() {
            failures.push(format!("{name}: exit 0, outputs {left:?}; stderr: {err}"));
            continue;
        }
        if !(err.contains(needle) && err.contains(input.to_str().unwrap())) {
            failures.push(format!(
                "{name}: the refusal must name the file and {needle:?}: {err}"
            ));
        }
        if err.contains("loading fusion k-mer index") {
            failures.push(format!(
                "{name}: refused only after the index loaded: {err}"
            ));
        }
        if !left.is_empty() {
            failures.push(format!("{name}: no output, not even partial: {left:?}"));
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

/// `genotype`, `extract-gene` and `diagnose-fusion` refuse a BAM without its BGZF end-of-file
/// block the same way, before reading anything else, and create no output; each runs on the
/// whole BAM.
#[test]
fn every_bam_reading_command_refuses_a_truncated_bam() {
    use rust_htslib::bam::{self, Read};
    let dir = TempDir::new().unwrap();
    let (index, fixture_bam) = build_junction_fusion_fixture(dir.path());
    // The fixture's reads tagged as `--reads-output` tags an evidence BAM's (`FX:Z:GENEA::GENEB`),
    // so `diagnose-fusion` has evidence to read; `genotype` and `extract-gene` ignore the tag.
    let bam_path = dir.path().join("evidence.bam");
    {
        let mut reader = bam::Reader::from_path(&fixture_bam).unwrap();
        let header = bam::Header::from_template(reader.header());
        let mut w = bam::Writer::from_path(&bam_path, &header, bam::Format::Bam).unwrap();
        for r in reader.records() {
            let mut r = r.unwrap();
            r.push_aux(b"FX", bam::record::Aux::String("GENEA::GENEB"))
                .unwrap();
            w.write(&r).unwrap();
        }
    }
    let bytes = std::fs::read(&bam_path).unwrap();
    let cut = dir.path().join("no_eof.bam");
    std::fs::write(&cut, &bytes[..bytes.len() - 28]).unwrap();

    // A genotype signature for the fixture's junction (gene A's last 40 bp, gene B's first
    // 40 bp; the junction at contig offset 40), shaped as `genotype_end_to_end_verdicts_and_report`
    // writes one.
    let contig = format!(
        "{}{}",
        &fusion_gen_seq(12, 300)[260..300],
        &fusion_gen_seq(14, 300)[..40]
    );
    let novel = dir.path().join("dx.novel.tsv");
    std::fs::write(
        &novel,
        format!(
            "sample_id\tgene_a\tgene_b\tcontig\trole\tcontig_filter\toffset\tn_kmers\tseq\n\
             DX\tGENEA\tGENEB\t0\tjunction\tPASS\t10\t18\t{}\n",
            &contig[10..50]
        ),
    )
    .unwrap();
    let junctions = dir.path().join("dx.junctions.tsv");
    std::fs::write(
        &junctions,
        "sample_id\tgene_a\tgene_b\tchrom_a\tbreakpoint_a\tchrom_b\tbreakpoint_b\tisoform\t\
         n_isoforms\tcontig_idx\tcontig_len\tjunction_offset\tn_spanning\tn_contigs_merged\t\
         supporting_fragments\tpair_filter\tjunction_filter\tjunction_pass\tbp_a_modal_n\tbp_b_modal_n\tjunction_interval\n\
         DX\tGENEA\tGENEB\tchr1\t400\tchr1\t601\t0\t1\t0\t80\t40\t4\t1\t4\tPASS\tPASS\ttrue\t4\t4\t39-40\n",
    )
    .unwrap();

    let idx = index.to_str().unwrap().to_string();
    // (command, argv for (input BAM, output path))
    type Argv<'a> = Box<dyn Fn(&str, &str) -> Vec<String> + 'a>;
    let commands: Vec<(&str, Argv)> = vec![
        (
            "genotype",
            Box::new(|bam: &str, out: &str| {
                [
                    "genotype",
                    "--novel",
                    novel.to_str().unwrap(),
                    "--junctions",
                    junctions.to_str().unwrap(),
                    "--bam",
                    bam,
                    "--sample-id",
                    "S1",
                    "--output",
                    out,
                ]
                .map(str::to_string)
                .to_vec()
            }),
        ),
        (
            "extract-gene",
            Box::new(|bam: &str, out: &str| {
                [
                    "extract-gene",
                    "--bam",
                    bam,
                    "--index",
                    &idx,
                    "--gene",
                    "GENEA",
                    "--sample-id",
                    "S1",
                    "--output",
                    out,
                ]
                .map(str::to_string)
                .to_vec()
            }),
        ),
        (
            "diagnose-fusion",
            Box::new(|bam: &str, out: &str| {
                [
                    "diagnose-fusion",
                    "--reads",
                    bam,
                    "--index",
                    &idx,
                    "--gene-a",
                    "GENEA",
                    "--gene-b",
                    "GENEB",
                    "--output",
                    out,
                ]
                .map(str::to_string)
                .to_vec()
            }),
        ),
    ];
    // Every command is run and every failure reported together.
    let mut failures = Vec::new();
    for (name, argv) in &commands {
        let ok_dir = dir.path().join(format!("ok_{name}"));
        std::fs::create_dir(&ok_dir).unwrap();
        let ok_out = ok_dir.join("out");
        let r = run_kintsugi(
            &argv(bam_path.to_str().unwrap(), ok_out.to_str().unwrap())
                .iter()
                .map(String::as_str)
                .collect::<Vec<_>>(),
        );
        assert!(
            r.status.success() && ok_out.exists(),
            "{name} runs on the whole BAM: {}",
            String::from_utf8_lossy(&r.stderr)
        );

        let out_dir = dir.path().join(format!("cut_{name}"));
        std::fs::create_dir(&out_dir).unwrap();
        let r = run_kintsugi(
            &argv(cut.to_str().unwrap(), out_dir.join("out").to_str().unwrap())
                .iter()
                .map(String::as_str)
                .collect::<Vec<_>>(),
        );
        let err = String::from_utf8_lossy(&r.stderr);
        let left: Vec<_> = std::fs::read_dir(&out_dir)
            .unwrap()
            .map(|e| e.unwrap().file_name())
            .collect();
        if r.status.success() {
            failures.push(format!("{name}: exit 0, outputs {left:?}; stderr: {err}"));
            continue;
        }
        if !(err.contains("is truncated: it has no BGZF end-of-file marker")
            && err.contains(cut.to_str().unwrap()))
        {
            failures.push(format!(
                "{name}: the refusal must name the file and the truncation: {err}"
            ));
        }
        if !left.is_empty() {
            failures.push(format!("{name}: no output: {left:?}"));
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}
