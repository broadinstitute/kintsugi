//! Tests for `src/extract_gene.rs`: the `extract-gene` command.
use std::path::{Path, PathBuf};

use super::fixtures::*;
use crate::cli::ExtractGeneArgs;

const K: usize = 15;
const SQ: [(&str, usize); 1] = [("chr1", 1000)];

fn extract(g: &Genome, index: &Path, bam: &Path, out: &Path, extra: &[&str]) -> anyhow::Result<()> {
    let mut args = vec![
        "--bam",
        s(bam),
        "--index",
        s(index),
        "--output",
        s(out),
        "--kmer-size",
        "15",
    ];
    args.extend_from_slice(extra);
    let _ = g;
    let a: ExtractGeneArgs = parse(&args);
    crate::extract_gene::extract_gene(&a)
}

/// Two fragments and two reads outside both genes, in coordinate order. Gene A is chr1:100..400
/// (0-based), gene B 600..900. fragA's mate lies in the spacer between them.
fn standard_bam(g: &Genome) -> PathBuf {
    let path = g.path("in.bam");
    let lead = g.at(10, 70);
    let a1 = g.at(120, 180);
    let a2 = g.at(450, 510);
    let b1 = g.at(750, 810);
    let tail = g.at(920, 980);
    let recs = [
        Rec::mapped("lead", 10, &lead),
        Rec {
            flags: 0x1 | 0x40,
            ..Rec::mapped("fragA", 120, &a1)
        },
        Rec {
            flags: 0x1 | 0x80,
            ..Rec::mapped("fragA", 450, &a2)
        },
        Rec::mapped("fragB", 750, &b1),
        Rec::mapped("tail", 920, &tail),
    ];
    write_bam(&path, &header(&SQ, Some("S1")), &recs);
    path
}

fn names(path: &Path) -> Vec<String> {
    read_bam(path).into_iter().map(|r| r.0).collect()
}

#[test]
fn matching_fragments_are_written_whole_and_the_rest_goes_to_the_complement() {
    let g = Genome::new();
    let idx = g.index(K as u8);
    let bam = standard_bam(&g);
    let out = g.path("out.bam");
    let comp = g.path("comp.bam");
    extract(
        &g,
        &idx,
        &bam,
        &out,
        &["--gene", "GENEA", "--complement-output", s(&comp)],
    )
    .unwrap();
    // fragA's R2 lies in the spacer and carries no k-mer, but travels with its mate.
    assert_eq!(names(&out), ["fragA", "fragA"]);
    assert_eq!(names(&comp), ["lead", "fragB", "tail"]);
    assert!(g.path("out.bam.bai").exists());
    assert!(g.path("comp.bam.bai").exists());
}

#[test]
fn several_gene_flags_extract_the_union() {
    let g = Genome::new();
    let idx = g.index(K as u8);
    let bam = standard_bam(&g);
    let out = g.path("out.bam");
    extract(
        &g,
        &idx,
        &bam,
        &out,
        &["--gene", "GENEA", "--gene", "GENEB"],
    )
    .unwrap();
    assert_eq!(names(&out), ["fragA", "fragA", "fragB"]);
    let out_b = g.path("out_b.bam");
    extract(&g, &idx, &bam, &out_b, &["--gene", "GENEB"]).unwrap();
    assert_eq!(names(&out_b), ["fragB"]);
}

#[test]
fn the_output_header_gains_this_runs_pg_record() {
    let g = Genome::new();
    let idx = g.index(K as u8);
    let bam = standard_bam(&g);
    let out = g.path("out.bam");
    extract(&g, &idx, &bam, &out, &["--gene", "GENEA"]).unwrap();
    let text = header_text(&out);
    assert!(text.contains("@SQ\tSN:chr1\tLN:1000"));
    let pg = text.lines().find(|l| l.starts_with("@PG")).unwrap();
    assert!(pg.contains("ID:kintsugi") && pg.contains("PN:kintsugi"));
}

#[test]
fn min_kmer_hits_counts_every_window_of_the_read() {
    let g = Genome::new();
    let idx = g.index(K as u8);
    // 17 bases = 3 windows of 15, all inside gene A.
    let short = g.at(120, 137);
    let bam = g.path("in.bam");
    write_bam(
        &bam,
        &header(&SQ, Some("S1")),
        &[Rec::mapped("r17", 120, &short)],
    );
    for (min, kept) in [("1", 1), ("3", 1), ("4", 0)] {
        let out = g.path(&format!("out{min}.bam"));
        extract(
            &g,
            &idx,
            &bam,
            &out,
            &["--gene", "GENEA", "--min-kmer-hits", min],
        )
        .unwrap();
        assert_eq!(read_bam(&out).len(), kept, "--min-kmer-hits {min}");
    }
}

#[test]
fn min_mapq_filters_mapped_reads_only_and_equal_mapq_passes() {
    let g = Genome::new();
    let idx = g.index(K as u8);
    let seq = g.at(120, 180);
    let seq2 = g.at(200, 260);
    let seq3 = g.at(300, 360);
    let bam = g.path("in.bam");
    write_bam(
        &bam,
        &header(&SQ, Some("S1")),
        &[
            Rec {
                mapq: 5,
                ..Rec::mapped("low", 120, &seq)
            },
            Rec {
                mapq: 10,
                ..Rec::mapped("edge", 200, &seq2)
            },
            Rec {
                mapq: 60,
                ..Rec::mapped("high", 300, &seq3)
            },
            Rec::unmapped("unmapped", &seq),
        ],
    );
    let out = g.path("out.bam");
    extract(
        &g,
        &idx,
        &bam,
        &out,
        &["--gene", "GENEA", "--min-mapq", "10"],
    )
    .unwrap();
    assert_eq!(names(&out), ["edge", "high", "unmapped"]);
}

#[test]
fn secondary_and_duplicate_records_do_not_match_but_supplementary_ones_do() {
    let g = Genome::new();
    let idx = g.index(K as u8);
    let seq = g.at(120, 180);
    let seq2 = g.at(200, 260);
    let seq3 = g.at(300, 360);
    let bam = g.path("in.bam");
    write_bam(
        &bam,
        &header(&SQ, Some("S1")),
        &[
            Rec {
                flags: 0x100,
                ..Rec::mapped("secondary", 120, &seq)
            },
            Rec {
                flags: 0x400,
                ..Rec::mapped("duplicate", 200, &seq2)
            },
            Rec {
                flags: 0x800,
                ..Rec::mapped("supplementary", 300, &seq3)
            },
        ],
    );
    let out = g.path("out.bam");
    let comp = g.path("comp.bam");
    extract(
        &g,
        &idx,
        &bam,
        &out,
        &["--gene", "GENEA", "--complement-output", s(&comp)],
    )
    .unwrap();
    assert_eq!(names(&out), ["supplementary"]);
    assert_eq!(names(&comp), ["secondary", "duplicate"]);
}

#[test]
fn kmer_hits_tsv_lists_each_window_hit_sorted_by_read_name() {
    let g = Genome::new();
    let idx = g.index(K as u8);
    let r1 = g.at(120, 137);
    let u = g.at(750, 765);
    let bam = g.path("in.bam");
    write_bam(
        &bam,
        &header(&SQ, Some("S1")),
        &[
            Rec {
                flags: 0x1 | 0x40,
                ..Rec::mapped("rd1", 120, &r1)
            },
            Rec::unmapped("rd0", &u),
        ],
    );
    let out = g.path("out.bam");
    let tsv = g.path("hits.tsv");
    extract(
        &g,
        &idx,
        &bam,
        &out,
        &[
            "--gene",
            "GENEA",
            "--gene",
            "GENEB",
            "--kmer-hits-output",
            s(&tsv),
        ],
    )
    .unwrap();
    let text = std::fs::read_to_string(&tsv).unwrap();
    let mut lines = text.lines();
    assert_eq!(
        lines.next().unwrap(),
        "gene_matched\tsample_id\tread_name\tread_end\tchrom\tpos\tkmer_hash\tkmer_seq"
    );
    let mut want = Vec::new();
    // rd0: unmapped, no 0x40 flag -> R2, chromosome "*", position -1 + 1 = 0.
    let c = canonical(&u);
    want.push(format!("GENEB\tS1\trd0\tR2\t*\t0\t{}\t{c}", hash_of(&c)));
    // rd1: mapped at 0-based 120 -> 121, R1, three windows in read order.
    for i in 0..3 {
        let c = canonical(&r1[i..i + K]);
        want.push(format!(
            "GENEA\tS1\trd1\tR1\tchr1\t121\t{}\t{c}",
            hash_of(&c)
        ));
    }
    let got: Vec<&str> = lines.collect();
    assert_eq!(got, want);
}

#[test]
fn sample_id_flag_labels_the_tsv() {
    let g = Genome::new();
    let idx = g.index(K as u8);
    let r1 = g.at(120, 135);
    let bam = g.path("in.bam");
    // No @RG at all: --sample-id is then required.
    write_bam(&bam, &header(&SQ, None), &[Rec::mapped("rd", 120, &r1)]);
    let out = g.path("out.bam");
    let tsv = g.path("hits.tsv");
    let err = extract(&g, &idx, &bam, &out, &["--gene", "GENEA"]).unwrap_err();
    assert!(err.to_string().contains("--sample-id not provided"));
    extract(
        &g,
        &idx,
        &bam,
        &out,
        &[
            "--gene",
            "GENEA",
            "--sample-id",
            "mine",
            "--kmer-hits-output",
            s(&tsv),
        ],
    )
    .unwrap();
    let text = std::fs::read_to_string(&tsv).unwrap();
    assert_eq!(text.lines().count(), 2);
    assert!(text
        .lines()
        .nth(1)
        .unwrap()
        .starts_with("GENEA\tmine\trd\t"));
}

#[test]
fn a_header_naming_two_samples_needs_sample_id() {
    let g = Genome::new();
    let idx = g.index(K as u8);
    let r1 = g.at(120, 135);
    let mut h = header(&SQ, Some("S1"));
    let mut rg = rust_htslib::bam::header::HeaderRecord::new(b"RG");
    rg.push_tag(b"ID", "rg2").push_tag(b"SM", "S2");
    h.push_record(&rg);
    let bam = g.path("in.bam");
    write_bam(&bam, &h, &[Rec::mapped("rd", 120, &r1)]);
    let out = g.path("out.bam");
    let err = extract(&g, &idx, &bam, &out, &["--gene", "GENEA"]).unwrap_err();
    assert!(err.to_string().contains("name 2 samples"), "{err}");
}

#[test]
fn debug_region_leaves_the_extraction_unchanged() {
    let g = Genome::new();
    let idx = g.index(K as u8);
    // A read with an N and an '=' inside the region exercises the base-class counts.
    let mut odd: Vec<u8> = g.at(130, 190).into_bytes();
    odd[3] = b'N';
    odd[4] = b'=';
    let odd = String::from_utf8(odd).unwrap();
    let a1 = g.at(120, 180);
    let tail = g.at(920, 980);
    let bam = g.path("in.bam");
    write_bam(
        &bam,
        &header(&SQ, Some("S1")),
        &[
            Rec::mapped("a1", 120, &a1),
            Rec::mapped("odd", 130, &odd),
            Rec::mapped("tail", 920, &tail),
            Rec::unmapped("un", &a1),
        ],
    );
    let plain = g.path("plain.bam");
    extract(&g, &idx, &bam, &plain, &["--gene", "GENEA"]).unwrap();
    for (i, region) in ["chr1:101-400", "chr1:1,01-4,00", "chrZ:1-10"]
        .iter()
        .enumerate()
    {
        let out = g.path(&format!("dbg{i}.bam"));
        extract(
            &g,
            &idx,
            &bam,
            &out,
            &["--gene", "GENEA", "--debug-region", region],
        )
        .unwrap();
        assert_eq!(read_bam(&out), read_bam(&plain), "region {region}");
    }
    assert_eq!(names(&plain), ["a1", "odd", "un"]);
}

#[test]
fn debug_region_logs_redacted_counts_for_reads_overlapping_it() {
    let g = Genome::new();
    let idx = g.index(K as u8);
    let mut odd: Vec<u8> = g.at(130, 190).into_bytes();
    odd[3] = b'N';
    odd[4] = b'=';
    let odd = String::from_utf8(odd).unwrap();
    let a1 = g.at(120, 180);
    let tail = g.at(920, 980);
    let bam = g.path("in.bam");
    write_bam(
        &bam,
        &header(&SQ, Some("S1")),
        &[
            Rec::mapped("a1", 120, &a1),
            Rec::mapped("odd", 130, &odd),
            Rec::mapped("tail", 920, &tail),
        ],
    );
    let out = g.path("out.bam");
    // The binary logs to stdout; the diagnostics are read from its output.
    let run = std::process::Command::new(env!("CARGO_BIN_EXE_kintsugi"))
        .args([
            "extract-gene",
            "--bam",
            s(&bam),
            "--index",
            s(&idx),
            "--output",
            s(&out),
            "--kmer-size",
            "15",
            "--gene",
            "GENEA",
            "--debug-region",
            "chr1:101-400",
        ])
        .output()
        .unwrap();
    assert!(run.status.success());
    let logs = format!(
        "{}{}",
        String::from_utf8_lossy(&run.stdout),
        String::from_utf8_lossy(&run.stderr)
    );
    assert!(logs.contains("debug-region active"), "{logs}");
    // Two of the three reads overlap chr1 0-based [100, 400).
    assert_eq!(logs.matches("debug-region read").count(), 2, "{logs}");
    // A read is named only by the low 8 hex digits of the FNV-1a hash of its name.
    for q in ["a1", "odd"] {
        assert!(
            logs.contains(&format!("qname_id={}", fnv_low8(q.as_bytes()))),
            "{logs}"
        );
    }
    assert!(!logs.contains("qname="), "{logs}");
    assert!(
        !logs.contains(&a1[..20]) && !logs.contains(&odd[10..30]),
        "{logs}"
    );
    // odd: 60 bases, one N and one '=', the rest ACGT.
    assert!(
        logs.contains("n_acgt=58 n_n=1 n_equals=1 n_other=0"),
        "{logs}"
    );
    assert!(logs.contains("debug_reads_in_region_total=2"), "{logs}");
    assert!(
        logs.contains("debug_reads_in_region_zero_kmers=0"),
        "{logs}"
    );
    assert!(
        logs.contains("debug_reads_in_region_zero_matches=0"),
        "{logs}"
    );
    assert!(
        logs.contains(
            "total_bases_acgt=118 total_bases_n=1 total_bases_equals=1 total_bases_other=0"
        ),
        "{logs}"
    );
}

#[test]
fn malformed_debug_regions_are_refused_with_the_reason() {
    let g = Genome::new();
    let idx = g.index(K as u8);
    let bam = standard_bam(&g);
    let cases = [
        ("chr1", "expected 'chr:start-end'"),
        ("chr1:100", "expected 'chr:start-end'"),
        ("chr1:x-5", "invalid start"),
        ("chr1:5-y", "invalid end"),
        ("chr1:0-5", "start must be"),
        ("chr1:10-5", "start must be"),
    ];
    for (i, (region, frag)) in cases.iter().enumerate() {
        let out = g.path(&format!("o{i}.bam"));
        let err = extract(
            &g,
            &idx,
            &bam,
            &out,
            &["--gene", "GENEA", "--debug-region", region],
        )
        .unwrap_err();
        let msg = format!("{err:#}");
        assert!(msg.contains(frag), "{region}: {msg}");
        assert!(msg.contains(region), "{region}: {msg}");
    }
}

#[test]
fn kmer_size_outside_one_to_thirty_one_is_refused_first() {
    let g = Genome::new();
    let bam = standard_bam(&g);
    let out = g.path("out.bam");
    for k in ["0", "32"] {
        let a: ExtractGeneArgs = parse(&[
            "--bam",
            s(&bam),
            "--index",
            "/nonexistent.duckdb",
            "--output",
            s(&out),
            "--gene",
            "GENEA",
            "--kmer-size",
            k,
        ]);
        let err = crate::extract_gene::extract_gene(&a).unwrap_err();
        assert!(err
            .to_string()
            .contains("--kmer-size must be between 1 and 31"));
    }
}

#[test]
fn a_gene_missing_from_the_index_is_named() {
    let g = Genome::new();
    let idx = g.index(K as u8);
    let bam = standard_bam(&g);
    let out = g.path("out.bam");
    let err = extract(
        &g,
        &idx,
        &bam,
        &out,
        &["--gene", "GENEA", "--gene", "NOSUCH"],
    )
    .unwrap_err();
    let msg = err.to_string();
    assert!(msg.contains("not found in the index: NOSUCH"), "{msg}");
    assert!(!out.exists());
}

#[test]
fn an_index_built_at_another_kmer_size_is_refused() {
    let g = Genome::new();
    let idx = g.index(13);
    let bam = standard_bam(&g);
    let out = g.path("out.bam");
    let err = extract(&g, &idx, &bam, &out, &["--gene", "GENEA"]).unwrap_err();
    assert!(format!("{err:#}").contains("does not match the index"));
}

#[test]
fn a_gene_with_no_indexed_kmers_is_an_error() {
    let g = Genome::new();
    // TINY is shorter than a k-mer, so it is empty in the index.
    write_gtf(
        &g.gtf,
        &[("chr1", "GENEA", 101, 400), ("chr1", "TINY", 1, 10)],
    );
    let out_idx = g.path("idx.duckdb");
    let a: crate::cli::BuildFusionIndexArgs = parse(&[
        "--gene-annotation",
        s(&g.gtf),
        "--fasta",
        s(&g.fasta),
        "--kmer-size",
        "15",
        "--min-gene-kmers",
        "1",
        "--allow-empty-genes",
        "TINY",
        "--output",
        s(&out_idx),
    ]);
    crate::build_fusion_index::build_fusion_index(&a).unwrap();
    let bam = standard_bam(&g);
    let out = g.path("out.bam");
    let err = extract(&g, &out_idx, &bam, &out, &["--gene", "TINY"]).unwrap_err();
    assert!(err.to_string().contains("no k-mers found"), "{err}");
}

#[test]
fn a_truncated_bam_is_refused_before_any_output() {
    let g = Genome::new();
    let idx = g.index(K as u8);
    let bam = standard_bam(&g);
    let bytes = std::fs::read(&bam).unwrap();
    let cut = g.path("cut.bam");
    std::fs::write(&cut, &bytes[..bytes.len() - 28]).unwrap();
    let out = g.path("out.bam");
    let err = extract(&g, &idx, &cut, &out, &["--gene", "GENEA"]).unwrap_err();
    assert!(err.to_string().contains("--bam"));
    assert!(err.to_string().contains("truncated"));
    assert!(!out.exists());
}
