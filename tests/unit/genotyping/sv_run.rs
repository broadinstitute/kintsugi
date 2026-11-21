//! Tests of `sv/mod.rs` (`run_sv`) and, through it, `sv/scan.rs`, `sv/events.rs`, `sv/af.rs`,
//! `sv/background.rs` and `sv/index.rs`: planted events in a synthetic gene, run in-process.

use super::fixture::*;
use super::sv_fixture::*;
use crate::sv::run_sv;
use std::path::Path;

const EXONS: [(usize, usize); 1] = [(300, 3900)];
const CDS: (usize, usize) = (600, 3600);

fn annot(dir: &Path) -> std::path::PathBuf {
    let p = dir.join("refseq.txt");
    std::fs::write(
        &p,
        refseq_line("NM_000001.1", "chr1", '+', CDS, &EXONS, "GENEA"),
    )
    .unwrap();
    p
}

fn run(fx: &SvFx, annot: &Path, name: &str, extra: &[&str]) -> (String, Vec<Row>) {
    let out = fx.dir.join(name);
    run_sv(&sv_args(fx, annot, &out, extra)).unwrap();
    read_events(&out)
}

/// The array planted for the periodic repeat rule: four copies of a 6-base unit.
const UNIT: &[u8; 6] = b"GATTCA";
const ARRAY: usize = 3200;

fn planted() -> Vec<Spec> {
    let mut dup60 = spec("dup60", Ev::Dup { s: 400, l: 60 });
    // Three molecules read the junction's first base wrongly.
    dup60.errors = 3;
    let mut single = spec("single", Ev::Dup { s: 2600, l: 40 });
    single.molecules = 1;
    // Duplicating the last three units of the array: it only lengthens an existing repeat.
    let mut array = spec(
        "array",
        Ev::Dup {
            s: ARRAY + 6,
            l: 18,
        },
    );
    array.tweak = false;
    vec![
        dup60,
        spec("del30", Ev::Del { s: 900, l: 30 }),
        spec(
            "ins10",
            Ev::Ins {
                s: 1400,
                seq: "TTAGCCGTAA",
            },
        ),
        spec(
            "ins5",
            Ev::Ins {
                s: 2300,
                seq: "TTAGC",
            },
        ),
        spec(
            "delins",
            Ev::Delins {
                s: 1900,
                l: 20,
                seq: "GGATC",
            },
        ),
        single,
        array,
    ]
}

fn shape(g: &mut [u8]) {
    for i in 0..24 {
        g[ARRAY + i] = UNIT[i % 6];
    }
    g[ARRAY - 1] = other(UNIT[5]);
    g[ARRAY + 24] = other(UNIT[0]);
}

/// Extra records the scanner must ignore or count apart: a secondary copy and a marked
/// duplicate of a junction read, a QC failure, a read too short to hold a k-mer and a read from
/// nowhere in the panel.
fn noise(g: &[u8]) -> Vec<Rec> {
    // An exact copy of the first dup60 molecule's read.
    let alt: Vec<u8> = [&g[460 - 200..460], &g[400..600]].concat();
    let read = alt[80..230].to_vec();
    vec![
        rec("e0_m0", &read, 0x4 | 0x100),
        rec("dupflag", &read, 0x4 | 0x400),
        rec("qcfail", &read, 0x4 | 0x200),
        rec("short", &read[..15], 0x4),
        rec("nowhere", &pseudo(150, 91), 0x4),
    ]
}

fn fixture(dir: &Path) -> SvFx {
    build(dir, &planted(), true, true, shape, noise)
}

fn row<'a>(rows: &'a [Row], name: &str) -> &'a Row {
    let sp = planted().into_iter().find(|s| s.name == name).unwrap();
    find(rows, &sp.ev.expect()).unwrap_or_else(|| panic!("{name} not found in {rows:#?}"))
}

#[test]
fn every_planted_event_is_reported_with_its_coordinates_class_call_and_support() {
    let dir = tempfile::tempdir().unwrap();
    let fx = fixture(dir.path());
    let annot = annot(dir.path());
    let (first, rows) = run(&fx, &annot, "sv.tsv", &[]);
    assert!(first.starts_with("# kintsugi experimental sv v"), "{first}");
    assert!(
        first.contains("Research use only. Not validated. PASS, coding"),
        "{first}"
    );
    for (name, class, call, len) in [
        ("dup60", "DUP", "PASS", "60"),
        ("del30", "DEL", "PASS", "30"),
        ("ins10", "INS", "PASS", "10"),
        ("delins", "COMPLEX", "PASS", "20"),
        ("single", "DUP", "below_floor", "40"),
    ] {
        let r = row(&rows, name);
        assert_eq!(r["class"], class, "{name}");
        assert_eq!(r["call"], call, "{name}");
        assert_eq!(r["sv_len"], len, "{name}");
        assert_eq!(r["sample_id"], "S1");
        assert_eq!(r["gene"], "GENEA");
        assert_eq!(r["chrom"], "chr1");
    }
    // The junction reads' own bases: the insertion keeps its inserted bases, the others none.
    assert_eq!(row(&rows, "ins10")["ins_seq"], "TTAGCCGTAA");
    assert_eq!(row(&rows, "delins")["ins_seq"], "GGATC");
    assert_eq!(row(&rows, "dup60")["ins_seq"], "");
    // 20 molecules, one read each, all distinct starts.
    let d = row(&rows, "dup60");
    assert_eq!(d["fragments"], "20");
    assert_eq!(d["footprints"], "20");
    assert_eq!(d["reads"], "20");
    assert_eq!(d["fragments_both_reads"], "0");
    // The three reads with an error at the junction join the event's cluster, and the most common
    // exact form (the clean 17) is the one reported, at the planted coordinates.
    assert_eq!(d["rep_reads"], "17");
    // A single molecule is one footprint, under the floor of four.
    assert_eq!(row(&rows, "single")["footprints"], "1");
    assert_eq!(row(&rows, "single")["tier"], "");
    // The breakpoints are the adjacency: sequence runs to b, then continues from a.
    let del = row(&rows, "del30");
    assert_eq!(del["bp1_pos"], del["b1"]);
    assert_eq!(del["bp2_pos"], del["a1"]);
    assert_eq!(
        (del["bp1_retained"].as_str(), del["bp2_retained"].as_str()),
        ("left", "right")
    );
    // The curated column is NA without a list.
    assert_eq!(del["curated"], "NA");
    // The two copies of an existing array: a repeat expansion, never a call.
    let arr: Vec<&Row> = rows
        .iter()
        .filter(|r| r["class"] == "DUP" && r["sv_len"] == "18")
        .collect();
    assert_eq!(arr.len(), 1, "{rows:#?}");
    assert_eq!(arr[0]["repeat_context"], "True");
    assert_eq!(arr[0]["call"], "repeat_expansion");
    assert_eq!(arr[0]["tier"], "");
}

#[test]
fn allele_fraction_columns_follow_the_class_rule_and_the_background_labels() {
    let dir = tempfile::tempdir().unwrap();
    let fx = fixture(dir.path());
    let annot = annot(dir.path());
    let (_, rows) = run(&fx, &annot, "sv.tsv", &[]);
    for name in ["dup60", "del30", "ins5", "delins"] {
        let r = row(&rows, name);
        let af: f64 = r["af"]
            .parse()
            .unwrap_or_else(|_| panic!("{name}: af {}", r["af"]));
        assert!(af > 0.0 && af < 1.0, "{name}: {af}");
        assert!(
            r["junction_fragments"].parse::<usize>().unwrap() > 0,
            "{name}"
        );
        assert!(
            r["n_junction_kmers"].parse::<usize>().unwrap() > 0,
            "{name}"
        );
        // An allele fraction under half the heterozygous fraction of a PASS event is labelled.
        let expect_flag = if r["call"] == "PASS" && af < 0.25 {
            "low_af"
        } else {
            ""
        };
        assert_eq!(r["af_flag"], expect_flag, "{name}");
    }
    assert_eq!(row(&rows, "dup60")["af_method"], "junction/boundary");
    for name in ["del30", "delins", "ins5"] {
        assert_eq!(
            row(&rows, name)["af_method"],
            "junction/(junction+reference)",
            "{name}"
        );
    }
    // A junction k-mer needs 8 bases either side of the join, so no 23-mer can hold an
    // insertion of 10 bases: its allele fraction is NA, with the reason.
    let long = row(&rows, "ins10");
    assert_eq!(long["n_junction_kmers"], "0");
    assert_eq!(long["af"], "NA");
    assert_eq!(long["af_note"], "no genome-absent junction k-mer");
    assert_eq!(
        long["call"], "PASS",
        "an insertion keeps its call without an allele fraction"
    );
    assert_eq!(long["af_flag"], "");
    // An insertion is not floored: no background columns. A deletion's are numbers.
    let ins = row(&rows, "ins5");
    assert_eq!(
        (
            ins["background_n"].as_str(),
            ins["background_mean_af"].as_str(),
            ins["background_floor"].as_str()
        ),
        ("NA", "NA", "NA")
    );
    let del = row(&rows, "del30");
    assert!(del["background_n"].parse::<usize>().is_ok());
    assert!(del["background_mean_af"].parse::<f64>().is_ok());
    // The one event of its class is judged against a background without itself: floor 0.
    assert_eq!(del["background_floor"], "0.0000");
}

#[test]
fn the_jumps_and_stats_files_count_every_record_by_what_became_of_it() {
    let dir = tempfile::tempdir().unwrap();
    let fx = fixture(dir.path());
    let annot = annot(dir.path());
    let jumps = dir.path().join("jumps.tsv");
    let stats = dir.path().join("stats.tsv");
    let (_, _) = run(
        &fx,
        &annot,
        "sv.tsv",
        &[
            "--jumps-output",
            jumps.to_str().unwrap(),
            "--stats-output",
            stats.to_str().unwrap(),
        ],
    );
    let counters: Vec<(String, u64)> = std::fs::read_to_string(&stats)
        .unwrap()
        .lines()
        .map(|l| {
            let (k, v) = l.split_once('\t').unwrap();
            (k.to_string(), v.parse().unwrap())
        })
        .collect();
    let names: Vec<&str> = counters.iter().map(|c| c.0.as_str()).collect();
    assert_eq!(
        names,
        [
            "records",
            "skipped_secondary_supplementary",
            "no_index_hit",
            "multi_gene",
            "reference_fast_path",
            "full_scanned",
            "reference_after_full_scan",
            "interleaved_runs",
            "mixed_orientation",
            "jump_rows",
            "tail_rows"
        ]
    );
    let get = |k: &str| counters.iter().find(|c| c.0 == k).unwrap().1;
    assert_eq!(get("records") as usize, fx.n_records);
    // One secondary record; a marked duplicate and a QC failure are dropped without a counter.
    assert_eq!(get("skipped_secondary_supplementary"), 1);
    // A 15-base read holds no 23-mer, and a random read none of the panel's.
    assert_eq!(get("no_index_hit"), 2);
    // 480 wild-type reads are exact copies of the gene: one diagonal, no mismatch.
    assert_eq!(get("reference_fast_path"), 480);
    assert_eq!(get("multi_gene"), 0);
    // Every row of the jumps file is one counted jump.
    let text = std::fs::read_to_string(&jumps).unwrap();
    let mut lines = text.lines();
    let head: Vec<&str> = lines.next().unwrap().split('\t').collect();
    assert_eq!(head.len(), 23);
    assert_eq!(
        &head[..8],
        ["qname", "read", "gene", "chrom", "orient", "class", "a1", "b1"]
    );
    let body: Vec<Vec<&str>> = lines.map(|l| l.split('\t').collect()).collect();
    assert_eq!(body.len() as u64, get("jump_rows"));
    assert!(body.iter().all(|r| r.len() == 23));
    // The reads alternate strands, so both orientations appear; dup_len is b1 - a1 + 1.
    assert!(body.iter().any(|r| r[4] == "+") && body.iter().any(|r| r[4] == "-"));
    for r in &body {
        let (a1, b1, dup): (i64, i64, i64) = (
            r[6].parse().unwrap(),
            r[7].parse().unwrap(),
            r[8].parse().unwrap(),
        );
        assert_eq!(dup, b1 - a1 + 1, "{r:?}");
        assert!(["TD", "DEL", "CPLX"].contains(&r[5]), "{r:?}");
        assert_eq!(
            r[9].parse::<usize>().unwrap(),
            r[10].len(),
            "ins_len is ins_seq's length"
        );
    }
    // The classes of the planted events all appear.
    for class in ["TD", "DEL", "CPLX"] {
        assert!(body.iter().any(|r| r[5] == class), "{class}");
    }
    // The marked copies are not molecules: the first dup60 molecule is counted once.
    let e0m0 = body.iter().filter(|r| r[0] == "e0_m0").count();
    assert_eq!(e0m0, 1);
    assert!(body.iter().all(|r| r[0] != "dupflag" && r[0] != "qcfail"));
}

#[test]
fn without_a_reference_filter_only_insertions_can_pass_and_af_reads_na() {
    let dir = tempfile::tempdir().unwrap();
    let mut fx = fixture(dir.path());
    fx.filter = None;
    let annot = annot(dir.path());
    let (_, rows) = run(&fx, &annot, "nofilter.tsv", &[]);
    assert_eq!(row(&rows, "ins10")["call"], "PASS");
    assert_eq!(row(&rows, "ins5")["call"], "PASS");
    for name in ["dup60", "del30", "delins"] {
        let r = row(&rows, name);
        assert_eq!(r["call"], "af_na", "{name}");
        assert_eq!(r["tier"], "", "{name}");
        assert_eq!(r["af"], "NA");
        assert_eq!(r["n_junction_kmers"], "NA");
        assert_eq!(r["af_method"], "");
    }
    // A floored class with no measured candidate still has a background row, empty.
    let d = row(&rows, "del30");
    assert_eq!(d["background_n"], "0");
    assert_eq!(d["background_floor"], "NA");
}

#[test]
fn the_w5_compat_mode_reports_duplications_only_and_skips_the_floor() {
    let dir = tempfile::tempdir().unwrap();
    let fx = fixture(dir.path());
    let annot = annot(dir.path());
    let (_, rows) = run(&fx, &annot, "compat.tsv", &["--w5-compat"]);
    assert!(rows.iter().all(|r| r["class"] == "DUP"), "{rows:#?}");
    assert_eq!(row(&rows, "dup60")["call"], "ITD");
    assert_eq!(row(&rows, "single")["call"], "below_floor");
    for r in &rows {
        assert_eq!(r["background_n"], "NA");
        assert_eq!(r["af_flag"], "");
    }
    // No minimum length in the prototype's mode: the 18-base array duplication is still a repeat.
    assert!(rows.iter().any(|r| r["call"] == "repeat_expansion"));
}

#[test]
fn a_curated_list_marks_the_listed_genes_true_and_the_rest_false() {
    let dir = tempfile::tempdir().unwrap();
    let fx = fixture(dir.path());
    let annot = annot(dir.path());
    let listed = dir.path().join("curated.txt");
    std::fs::write(&listed, "# genes\nGENEA # note\n\nOTHER\n").unwrap();
    let (_, rows) = run(
        &fx,
        &annot,
        "a.tsv",
        &["--curated-genes", listed.to_str().unwrap()],
    );
    assert!(rows.iter().all(|r| r["curated"] == "True"));
    let unlisted = dir.path().join("other.txt");
    std::fs::write(&unlisted, "OTHER\n").unwrap();
    let (_, rows) = run(
        &fx,
        &annot,
        "b.tsv",
        &["--curated-genes", unlisted.to_str().unwrap()],
    );
    assert!(rows.iter().all(|r| r["curated"] == "False"));
    // A missing list is an error naming the file.
    let missing = dir.path().join("none.txt");
    let out = dir.path().join("c.tsv");
    let args = sv_args(
        &fx,
        &annot,
        &out,
        &["--curated-genes", missing.to_str().unwrap()],
    );
    let msg = format!("{:#}", run_sv(&args).unwrap_err());
    assert!(msg.contains("cannot open curated gene list"), "{msg}");
}

#[test]
fn an_index_built_with_another_k_is_refused() {
    let dir = tempfile::tempdir().unwrap();
    let fx = fixture(dir.path());
    let annot = annot(dir.path());
    let gtf = dir.path().join("genes.gtf");
    let idx21 = dir.path().join("idx21.duckdb");
    build_index(&fx.fasta, &gtf, &idx21, 21);
    let mut fx21 = fixture_with_index(&fx, idx21);
    fx21.filter = None;
    let out = dir.path().join("k.tsv");
    let msg = format!(
        "{:#}",
        run_sv(&sv_args(&fx21, &annot, &out, &[])).unwrap_err()
    );
    assert!(msg.contains("experimental sv needs k = 23"), "{msg}");
    assert!(!out.exists());
}

fn fixture_with_index(fx: &SvFx, index: std::path::PathBuf) -> SvFx {
    SvFx {
        dir: fx.dir.clone(),
        fasta: fx.fasta.clone(),
        index,
        filter: fx.filter.clone(),
        bam: fx.bam.clone(),
        gene: fx.gene.clone(),
        n_records: fx.n_records,
    }
}

#[test]
fn a_reference_without_the_genes_chromosome_is_refused_naming_both() {
    let dir = tempfile::tempdir().unwrap();
    let fx = fixture(dir.path());
    let annot = annot(dir.path());
    let other_fa = write_fasta(dir.path(), "other.fa", &[("chrX", &pseudo(500, 3))]);
    let mut bad = fixture_with_index(&fx, fx.index.clone());
    bad.fasta = other_fa;
    bad.filter = None;
    let out = dir.path().join("x.tsv");
    let msg = format!(
        "{:#}",
        run_sv(&sv_args(&bad, &annot, &out, &[])).unwrap_err()
    );
    assert!(
        msg.contains("gene GENEA: chromosome chr1 is not in"),
        "{msg}"
    );
    assert!(msg.contains("other.fa"), "{msg}");
}
