//! What `kintsugi fusions` refuses before it reads anything heavy: malformed settings, a sample
//! name that would break the outputs, ambiguous sample identity, and output paths that would
//! overwrite an input or each other. Plus what the outputs say about the sample, and the evidence
//! BAM's order.

#[allow(dead_code)]
mod common;
use common::*;

use std::path::{Path, PathBuf};
use tempfile::TempDir;

/// A non-finite or negative ceiling is refused at parse time, naming the flag: `NaN` used to be
/// accepted and disabled the gate (every comparison with NaN is false) while provenance said
/// `NaN`, not `off`.
#[test]
fn a_ceiling_that_is_not_a_finite_non_negative_number_is_refused() {
    for flag in ["--max-contig-mm-rate", "--max-contig-dup-ratio"] {
        for bad in ["NaN", "nan", "inf", "-inf", "-0.5", "infinity"] {
            let arg = format!("{flag}={bad}");
            let o = run_kintsugi(&[
                "fusions",
                "--bam",
                "/nonexistent/in.bam",
                "--index",
                "/nonexistent/idx.duckdb",
                "--output",
                "/nonexistent/out.parquet",
                &arg,
            ]);
            let err = String::from_utf8_lossy(&o.stderr);
            assert_eq!(o.status.code(), Some(2), "{arg}: {err}");
            assert!(
                err.contains(flag) && err.contains("finite number >= 0"),
                "{arg}: {err}"
            );
        }
    }
}

// ─── A small fixture: two genes on chr1, junction reads, an index ─────────────────────────────

fn gen_seq(seed: u64, n: usize) -> String {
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

struct Fx {
    dir: TempDir,
    fasta: PathBuf,
    index: PathBuf,
    /// chr1's length.
    len: usize,
}

impl Fx {
    fn path(&self, name: &str) -> PathBuf {
        self.dir.path().join(name)
    }
}

/// chr1 = lead (100) + GENEA (300) + spacer (200) + GENEB (300) + tail (100), its `.fai`, a GTF
/// and a fusion index over the two genes.
fn fixture() -> Fx {
    let dir = TempDir::new().unwrap();
    let seq = format!(
        "{}{}{}{}{}",
        gen_seq(11, 100),
        gen_seq(12, 300),
        gen_seq(13, 200),
        gen_seq(14, 300),
        gen_seq(15, 100)
    );
    let len = seq.len();
    let fasta = dir.path().join("ref.fa");
    std::fs::write(&fasta, format!(">chr1\n{seq}\n")).unwrap();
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
    Fx {
        dir,
        fasta,
        index,
        len,
    }
}

/// The junction read: GENEA's last 60 bases then GENEB's first 60.
fn junction_read() -> String {
    format!(
        "{}{}",
        &gen_seq(12, 300)[240..300],
        &gen_seq(14, 300)[0..60]
    )
}

/// A BAM over chr1 with the given `@HD SO`, `@RG` (ID, SM) lines and junction reads, one per
/// entry of `positions`: `None` writes the read unmapped, `Some(p)` maps it at chr1:p (0-based)
/// with a full-length match. Records are written in the order given.
fn write_bam(
    fx: &Fx,
    name: &str,
    so: &str,
    read_groups: &[(&str, &str)],
    positions: &[Option<i64>],
) -> PathBuf {
    use rust_htslib::bam;
    let mut header = bam::Header::new();
    let mut hd = bam::header::HeaderRecord::new(b"HD");
    hd.push_tag(b"VN", "1.6").push_tag(b"SO", so);
    header.push_record(&hd);
    let mut sq = bam::header::HeaderRecord::new(b"SQ");
    sq.push_tag(b"SN", "chr1").push_tag(b"LN", fx.len as i64);
    header.push_record(&sq);
    for (id, sm) in read_groups {
        let mut rg = bam::header::HeaderRecord::new(b"RG");
        rg.push_tag(b"ID", *id).push_tag(b"SM", *sm);
        header.push_record(&rg);
    }
    let path = fx.path(name);
    let mut w = bam::Writer::from_path(&path, &header, bam::Format::Bam).unwrap();
    let span = junction_read();
    let qual = vec![30u8; span.len()];
    for (i, pos) in positions.iter().enumerate() {
        let mut rec = bam::Record::new();
        match pos {
            None => {
                rec.set(format!("frag{i}").as_bytes(), None, span.as_bytes(), &qual);
                rec.set_tid(-1);
                rec.set_pos(-1);
                rec.set_flags(4);
            }
            Some(p) => {
                let cigar =
                    bam::record::CigarString(vec![bam::record::Cigar::Match(span.len() as u32)]);
                rec.set(
                    format!("frag{i}").as_bytes(),
                    Some(&cigar),
                    span.as_bytes(),
                    &qual,
                );
                rec.set_tid(0);
                rec.set_pos(*p);
                rec.set_mapq(60);
                rec.set_flags(0);
            }
        }
        rec.set_mtid(-1);
        rec.set_mpos(-1);
        if let Some((id, _)) = read_groups.first() {
            rec.push_aux(b"RG", bam::record::Aux::String(id)).unwrap();
        }
        w.write(&rec).unwrap();
    }
    path
}

/// The fixture's inputs plus `extra`, under the suite's pinned configuration.
fn fusions(fx: &Fx, bam: &Path, out: &Path, extra: &[&str]) -> std::process::Output {
    let mut args = vec![
        "--bam",
        bam.to_str().unwrap(),
        "--index",
        fx.index.to_str().unwrap(),
        "--reference",
        fx.fasta.to_str().unwrap(),
        "--output",
        out.to_str().unwrap(),
        "--min-supporting-fragments",
        "1",
    ];
    args.extend_from_slice(extra);
    run_fusions(&args)
}

fn json(path: &Path) -> serde_json::Value {
    serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap()
}

fn parquet_kv(path: &Path, key: &str) -> String {
    duckdb::Connection::open_in_memory()
        .unwrap()
        .query_row(
            &format!(
                "SELECT decode(value) FROM parquet_kv_metadata('{}') WHERE decode(key) = '{key}'",
                path.display()
            ),
            [],
            |r| r.get(0),
        )
        .unwrap_or_else(|e| panic!("{key} in {}: {e}", path.display()))
}

// ─── Sample identity ──────────────────────────────────────────────────────────────────────────

/// The sample id is the first column of every TSV and the VCF's sample column: an empty one, or
/// one holding a tab or a line break, used to be written as given (ragged TSV rows, a VCF with
/// two sample columns), exit 0. Refused at parse time, naming the flag; nothing is written.
#[test]
fn a_sample_id_that_would_break_the_outputs_is_refused_before_anything_is_read() {
    let fx = fixture();
    let bam = write_bam(&fx, "in.bam", "unsorted", &[], &[None, None, None, None]);
    for bad in ["", " ", "S1\tX", "S1\nX", "S1\r"] {
        let out = fx.path("calls.parquet");
        let tsv = fx.path("calls.tsv");
        let o = fusions(
            &fx,
            &bam,
            &out,
            &["--sample-id", bad, "--tsv-output", tsv.to_str().unwrap()],
        );
        let err = String::from_utf8_lossy(&o.stderr);
        assert_eq!(o.status.code(), Some(2), "{bad:?}: {err}");
        assert!(err.contains("--sample-id"), "{bad:?}: {err}");
        assert!(
            !out.exists() && !tsv.exists(),
            "{bad:?}: nothing is written"
        );
    }
}

/// Decision 4 (2026-11-04): `--output` must end in `.parquet`, because the files written beside it
/// are named by replacing that ending. Before, `--output S1.fusions` wrote `S1.provenance.json`
/// (the extension after the last dot replaced), so two runs differing only there collided.
/// Refused before anything is read or written, with the rule in the message.
#[test]
fn an_output_without_the_parquet_ending_is_refused_before_anything_is_read() {
    let fx = fixture();
    let bam = write_bam(&fx, "in.bam", "unsorted", &[], &[None, None, None, None]);
    for bad in ["S1.fusions", "S1", "S1.parquet.tsv"] {
        let out = fx.path(bad);
        let tsv = fx.path("calls.tsv");
        let o = fusions(&fx, &bam, &out, &["--tsv-output", tsv.to_str().unwrap()]);
        let err = String::from_utf8_lossy(&o.stderr);
        assert!(!o.status.success(), "{bad}: {err}");
        assert!(
            err.contains("must end in .parquet") && err.contains("How output files are named"),
            "{bad}: {err}"
        );
        assert!(!out.exists() && !tsv.exists(), "{bad}: nothing is written");
        for stray in ["S1.provenance.json", "S1.fusions.provenance.json"] {
            assert!(!fx.path(stray).exists(), "{bad}: {stray} written");
        }
    }
}

/// `--fastq` has no read groups to name the sample, so it needs --sample-id: refused at parse
/// time rather than after the import.
#[test]
fn fastq_input_needs_a_sample_id() {
    let fx = fixture();
    let fq = fx.path("r.fq");
    let read = junction_read();
    std::fs::write(&fq, format!("@r1\n{read}\n+\n{}\n", "I".repeat(read.len()))).unwrap();
    let out = fx.path("calls.parquet");
    let o = run_fusions(&[
        "--fastq",
        fq.to_str().unwrap(),
        "--index",
        fx.index.to_str().unwrap(),
        "--output",
        out.to_str().unwrap(),
    ]);
    let err = String::from_utf8_lossy(&o.stderr);
    assert_eq!(o.status.code(), Some(2), "{err}");
    assert!(err.contains("--sample-id"), "{err}");
}

/// A misconfigured `--fastq` run is refused before the FASTQ is imported (audit 7 C7-088): the
/// argument checks used to run after the import, so a whole-library FASTQ was copied into a
/// temporary uBAM before a refusal that needs no reads.
#[test]
fn a_misconfigured_fastq_run_is_refused_before_the_import() {
    let fx = fixture();
    let fq = fx.path("r.fq");
    let read = junction_read();
    std::fs::write(&fq, format!("@r1\n{read}\n+\n{}\n", "I".repeat(read.len()))).unwrap();
    let out = fx.path("calls.parquet");
    let o = run_fusions(&[
        "--fastq",
        fq.to_str().unwrap(),
        "--index",
        fx.index.to_str().unwrap(),
        "--output",
        out.to_str().unwrap(),
        "--sample-id",
        "S1",
        "--breakends",
        "true",
    ]);
    let all = format!(
        "{}{}",
        String::from_utf8_lossy(&o.stdout),
        String::from_utf8_lossy(&o.stderr)
    );
    assert!(!o.status.success(), "{all}");
    assert!(all.contains("--breakends needs --reference-kmers"), "{all}");
    assert!(
        !all.contains("FASTQ imported to temporary uBAM"),
        "refused before the import: {all}"
    );
    assert!(!out.with_extension("fastq_import.tmp.bam").exists());
}

/// Two outputs whose paths differ only in letter case are refused on every filesystem (audit 7
/// C7-085): on a case-insensitive one (the macOS and Windows defaults) they are one file, and the
/// check compared not-yet-written outputs as path strings, so one replaced the other.
#[test]
fn outputs_that_differ_only_in_case_are_refused() {
    let fx = fixture();
    let bam = write_bam(&fx, "in.bam", "unsorted", &[], &[None]);
    let out = fx.path("calls.parquet");
    let a = fx.path("calls.tsv");
    let b = fx.path("CALLS.tsv");
    let o = fusions(
        &fx,
        &bam,
        &out,
        &[
            "--sample-id",
            "S1",
            "--tsv-output",
            a.to_str().unwrap(),
            "--fusion-junction-calls",
            b.to_str().unwrap(),
        ],
    );
    let err = String::from_utf8_lossy(&o.stderr);
    assert!(!o.status.success(), "{err}");
    assert!(
        err.contains("--tsv-output") && err.contains("--fusion-junction-calls"),
        "{err}"
    );
    assert!(err.contains("letter case"), "the message says why: {err}");
    assert!(!out.exists(), "nothing written");
}

/// Two `@RG SM` values used to resolve silently to the first: every output named SAMPLE_ONE and
/// SAMPLE_TWO appeared nowhere. Without --sample-id the run is refused before the scan, naming
/// both; with it the run goes ahead under that name and provenance records the header's names.
#[test]
fn two_read_group_samples_are_refused_unless_sample_id_names_the_sample() {
    let fx = fixture();
    let bam = write_bam(
        &fx,
        "in.bam",
        "unsorted",
        &[("rg1", "SAMPLE_ONE"), ("rg2", "SAMPLE_TWO")],
        &[None, None, None, None],
    );
    let out = fx.path("calls.parquet");
    let o = fusions(&fx, &bam, &out, &[]);
    let err = String::from_utf8_lossy(&o.stderr);
    assert!(!o.status.success(), "{err}");
    assert!(
        err.contains("SAMPLE_ONE, SAMPLE_TWO") && err.contains("--sample-id"),
        "{err}"
    );
    assert!(!out.exists(), "refused before anything is written");

    let o = fusions(&fx, &bam, &out, &["--sample-id", "S9"]);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let prov = json(&fx.path("calls.provenance.json"));
    assert_eq!(prov["sample_id"], "S9");
    assert_eq!(prov["sample_id_source"], "--sample-id");
    assert_eq!(prov["bam_sample_names"], "[\"SAMPLE_ONE\",\"SAMPLE_TWO\"]");
}

/// A run with no calls (here an empty BAM) still names its sample in the deliverable of record:
/// the parquet's metadata, the provenance sidecar and the QC JSON. Before, the parquet rows were
/// the only carrier, so a negative result named no sample, and qc.json's sample_id was "".
#[test]
fn a_run_with_no_calls_names_its_sample_in_every_output_of_record() {
    let fx = fixture();
    let bam = write_bam(&fx, "in.bam", "coordinate", &[("rg1", "SYNTH_Z")], &[]);
    let out = fx.path("calls.parquet");
    let qc = fx.path("qc.json");
    let o = fusions(
        &fx,
        &bam,
        &out,
        &["--fusion-qc-output", qc.to_str().unwrap()],
    );
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    assert_eq!(parquet_count(&out), 0);
    assert_eq!(parquet_kv(&out, "kintsugi.sample_id"), "SYNTH_Z");
    assert_eq!(parquet_kv(&out, "kintsugi.sample_id_source"), "@RG SM");
    let prov = json(&fx.path("calls.provenance.json"));
    assert_eq!(prov["sample_id"], "SYNTH_Z");
    assert_eq!(prov["bam_sample_names"], "[\"SYNTH_Z\"]");
    assert_eq!(json(&qc)["sample_id"], "SYNTH_Z");
}

// ─── Output paths ─────────────────────────────────────────────────────────────────────────────

fn bytes(p: &Path) -> Vec<u8> {
    std::fs::read(p).unwrap()
}

/// An output flag pointed at an input used to replace it when the run finished, exit 0 (the
/// BAM became a TSV beside a stale .bai; the .bai or the reference's .fai became a FASTA or a
/// breakends TSV). Refused before anything is read or written, naming both flags; the input is
/// untouched and no output appears.
#[test]
fn an_output_that_names_an_input_is_refused_and_the_input_is_untouched() {
    let fx = fixture();
    let bam = write_bam(
        &fx,
        "in.bam",
        "coordinate",
        &[("rg1", "S1")],
        &[Some(100), Some(110), Some(120), Some(130)],
    );
    rust_htslib::bam::index::build(&bam, None, rust_htslib::bam::index::Type::Bai, 1).unwrap();
    let bai = fx.path("in.bam.bai");
    let fai = fx.path("ref.fa.fai");
    let index = fx.index.clone();
    let fasta = fx.fasta.clone();
    // The same BAM through a relative path with a `..` in it.
    std::fs::create_dir(fx.path("sub")).unwrap();
    let dotted = fx.path("sub").join("..").join("in.bam");
    let cases: Vec<(&str, &Path, &str)> = vec![
        ("--tsv-output", &bam, "--bam"),
        ("--reads-output", &bam, "--bam"),
        ("--fusion-qc-output", &index, "--index"),
        ("--fusion-junction-calls", &fasta, "--reference"),
        ("--fusion-contigs-output", &fai, "--reference's .fai"),
        ("--fusion-breakends-output", &bai, "--bam's index"),
        ("--fusion-html-report", &dotted, "--bam"),
    ];
    for (flag, target, input) in cases {
        let before = bytes(target);
        let out = fx.path("calls.parquet");
        let o = fusions(&fx, &bam, &out, &[flag, target.to_str().unwrap()]);
        let err = String::from_utf8_lossy(&o.stderr);
        assert!(!o.status.success(), "{flag} = {input}: {err}");
        assert!(
            err.contains(flag) && err.contains(input) && err.contains("overwrite an input"),
            "{flag} = {input}: {err}"
        );
        assert!(bytes(target) == before, "{flag}: {input} untouched");
        assert!(!out.exists(), "{flag}: nothing written");
    }
    // --output itself, and its provenance sidecar landing on an input.
    let o = fusions(&fx, &bam, &bam, &[]);
    assert!(!o.status.success());
    let sidecar_victim = fx.path("x.provenance.json");
    std::fs::write(&sidecar_victim, "an input").unwrap();
    let o = fusions(
        &fx,
        &bam,
        &fx.path("x.parquet"),
        &["--gene-annotation", sidecar_victim.to_str().unwrap()],
    );
    let err = String::from_utf8_lossy(&o.stderr);
    assert!(
        !o.status.success() && err.contains("provenance sidecar"),
        "{err}"
    );
    assert_eq!(
        std::fs::read_to_string(&sidecar_victim).unwrap(),
        "an input"
    );
}

/// Two output flags naming one file used to leave only the later output there (a TSV where the
/// parquet should be), exit 0. Refused naming both flags, however the path is spelled. Outputs
/// sent to a device (`/dev/null`) are written in place and may share it.
#[test]
fn two_outputs_naming_one_file_are_refused() {
    let fx = fixture();
    let bam = write_bam(
        &fx,
        "in.bam",
        "unsorted",
        &[("rg1", "S1")],
        &[None, None, None, None],
    );
    std::fs::create_dir(fx.path("sub")).unwrap();
    let shared = fx.path("shared.out");
    let shared_dotted = fx.path("sub").join("..").join("shared.out");
    let out = fx.path("calls.parquet");
    for (a, b) in [
        ("--tsv-output", "--fusion-junction-calls"),
        (
            "--fusion-breakends-output",
            "--fusion-named-breakends-output",
        ),
        ("--vcf-output", "--fusion-html-report"),
        ("--reads-output", "--tsv-output"),
    ] {
        let o = fusions(
            &fx,
            &bam,
            &out,
            &[
                a,
                shared.to_str().unwrap(),
                b,
                shared_dotted.to_str().unwrap(),
            ],
        );
        let err = String::from_utf8_lossy(&o.stderr);
        assert!(!o.status.success(), "{a} = {b}: {err}");
        assert!(
            err.contains(a) && err.contains(b) && err.contains("the same file"),
            "{a} = {b}: {err}"
        );
        assert!(
            !shared.exists() && !out.exists(),
            "{a} = {b}: nothing written"
        );
    }
    let o = fusions(&fx, &bam, &out, &["--tsv-output", out.to_str().unwrap()]);
    let err = String::from_utf8_lossy(&o.stderr);
    assert!(
        !o.status.success() && err.contains("--output") && err.contains("--tsv-output"),
        "{err}"
    );
    // Several outputs to /dev/null: allowed, as before.
    if Path::new("/dev/null").exists() {
        let o = fusions(
            &fx,
            &bam,
            &out,
            &[
                "--tsv-output",
                "/dev/null",
                "--fusion-junction-calls",
                "/dev/null",
            ],
        );
        assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    }
}

/// A `.gz` `--vcf-output` also writes `<path>.tbi`: another output naming that index is refused
/// like any two outputs naming one file, so neither silently replaces the other.
#[test]
fn an_output_naming_the_vcfs_tabix_index_is_refused() {
    let fx = fixture();
    let bam = write_bam(
        &fx,
        "in.bam",
        "unsorted",
        &[("rg1", "S1")],
        &[None, None, None, None],
    );
    let (vcf, tbi, out) = (
        fx.path("c.vcf.gz"),
        fx.path("c.vcf.gz.tbi"),
        fx.path("calls.parquet"),
    );
    let o = fusions(
        &fx,
        &bam,
        &out,
        &[
            "--vcf-output",
            vcf.to_str().unwrap(),
            "--tsv-output",
            tbi.to_str().unwrap(),
        ],
    );
    let err = String::from_utf8_lossy(&o.stderr);
    assert!(
        !o.status.success()
            && err.contains("--vcf-output's tabix index")
            && err.contains("--tsv-output")
            && err.contains("the same file"),
        "{err}"
    );
    assert!(
        !vcf.exists() && !tbi.exists() && !out.exists(),
        "nothing written"
    );
}

// ─── The evidence BAM's order ─────────────────────────────────────────────────────────────────

/// `--reads-output` is coordinate-sorted and indexed whatever the input's order. It used to be
/// written in scan order and then indexed, which htslib refuses for out-of-order records: an
/// unsorted or name-sorted input failed the whole run after the scan ("failed to index output
/// BAM"), with no output of record. The header says `SO:coordinate`; the calls are the sorted
/// input's.
#[test]
fn the_evidence_bam_is_coordinate_sorted_whatever_the_input_order() {
    use rust_htslib::bam::{self, Read};
    let fx = fixture();
    let positions = [Some(130), Some(100), None, Some(120), Some(110)];
    let unsorted = write_bam(
        &fx,
        "unsorted.bam",
        "unsorted",
        &[("rg1", "S1")],
        &positions,
    );
    let sorted_positions = [Some(100), Some(110), Some(120), Some(130), None];
    let sorted = write_bam(
        &fx,
        "sorted.bam",
        "coordinate",
        &[("rg1", "S1")],
        &sorted_positions,
    );
    let mut calls = Vec::new();
    for (name, input) in [("u", &unsorted), ("s", &sorted)] {
        let out = fx.path(&format!("{name}.parquet"));
        let reads = fx.path(&format!("{name}.evidence.bam"));
        let tsv = fx.path(&format!("{name}.tsv"));
        let o = fusions(
            &fx,
            input,
            &out,
            &[
                "--reads-output",
                reads.to_str().unwrap(),
                "--tsv-output",
                tsv.to_str().unwrap(),
            ],
        );
        assert!(
            o.status.success(),
            "{name}: {}",
            String::from_utf8_lossy(&o.stderr)
        );
        assert!(
            fx.path(&format!("{name}.evidence.bam.bai")).exists(),
            "{name}: indexed"
        );
        let mut r = bam::Reader::from_path(&reads).unwrap();
        let hd = String::from_utf8_lossy(r.header().as_bytes())
            .lines()
            .find(|l| l.starts_with("@HD"))
            .unwrap()
            .to_string();
        assert!(
            hd.contains("SO:coordinate") && !hd.contains("SO:unsorted"),
            "{name}: {hd}"
        );
        let keys: Vec<(u32, i64)> = r
            .records()
            .map(|rec| {
                let rec = rec.unwrap();
                (
                    if rec.tid() < 0 {
                        u32::MAX
                    } else {
                        rec.tid() as u32
                    },
                    rec.pos(),
                )
            })
            .collect();
        assert_eq!(keys.len(), 5, "{name}: every read of the fragments");
        assert!(keys.windows(2).all(|w| w[0] <= w[1]), "{name}: {keys:?}");
        calls.push(std::fs::read_to_string(&tsv).unwrap());
    }
    assert_eq!(calls[0], calls[1], "the input's order changes no call");
}

// ─── The report's Sample QC ───────────────────────────────────────────────────────────────────

/// The `REPORT` object a report page embeds.
fn report_json(html: &Path) -> serde_json::Value {
    let text = std::fs::read_to_string(html).unwrap();
    let s = text.find("const REPORT = ").expect("embedded report") + "const REPORT = ".len();
    let e = s + text[s..].find("</script>").unwrap();
    serde_json::from_str(text[s..e].trim_end().trim_end_matches(';')).unwrap()
}

/// The report's Sample QC shows the QC JSON exactly: the UMI source (which decides every
/// molecule count) and the library's fragment length included. It used to embed only the
/// chimeric-noise summary, so a run without RX UMIs could not show it on the page.
#[test]
fn the_reports_sample_qc_is_the_qc_json() {
    let fx = fixture();
    let bam = write_bam(
        &fx,
        "in.bam",
        "unsorted",
        &[("rg1", "S1")],
        &[None, None, None, None],
    );
    let out = fx.path("calls.parquet");
    let qc = fx.path("qc.json");
    let html = fx.path("report.html");
    let o = fusions(
        &fx,
        &bam,
        &out,
        &[
            "--fusion-qc-output",
            qc.to_str().unwrap(),
            "--fusion-html-report",
            html.to_str().unwrap(),
        ],
    );
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let page = report_json(&html)["qc"]["noise"].clone();
    let file = json(&qc);
    assert_eq!(page, file, "the page's QC object is the QC JSON");
    assert_eq!(page["umi_source"]["source"], "none", "{page}");
    assert!(page["library_fragment_length"].is_object(), "{page}");
    // And the panel draws them.
    let t = std::fs::read_to_string(&html).unwrap();
    let draw = &t[t.find("function drawQC(").unwrap()..];
    let draw = &draw[..draw.find("\nfunction ").unwrap_or(draw.len())];
    for k in [
        "umi_source",
        "library_fragment_length",
        "n_records_rx",
        "read_name_barcode",
        "rx_constant",
        // C6-099-DUP: what the input filter did with duplicate-flagged records.
        "n_duplicate_flagged_skipped",
        "n_duplicate_flagged_kept",
        "keep_duplicate_flagged",
        // C6-047: primary records merged under the opt-in; D2-5: empty RX records.
        "n_duplicate_primary_records",
        "allow_duplicate_primary_records",
        "n_records_rx_empty",
    ] {
        assert!(draw.contains(k), "drawQC shows {k}");
    }
}

/// qc.json records what the run cost, in one block of its own (Mark 2026-10-24, option B):
/// `run_resources` = the process's peak resident memory, the scan's thread count as resolved, and
/// the wall time, measured once when the QC JSON is written. It is the only part of qc.json that
/// varies between reruns of one input, so it is one labelled object, written last, that a
/// determinism check can set aside whole; the report's Sample QC shows the same measurement.
/// Peak memory is read from the OS (`/proc/self/status` `VmHWM`): a number on Linux (Terra, CI),
/// null where the OS gives no reading.
/// Decisions 5 and 5a (2026-11-04, 2026-11-09): qc.json measures what the input held. Every
/// record is a calling read or not one for its first reason (aligner copy, QC-fail, duplicate);
/// the census counts source fragments with their family sizes; and every index gene gets the
/// calling reads, fragments and raw fragments pass 1 assigned to it, by k-mers alone (every
/// record here is unmapped). A UMI-carrying input with skipped duplicate-flagged records is
/// flagged.
#[test]
fn qc_json_records_the_census_and_every_genes_coverage() {
    use rust_htslib::bam;
    let fx = fixture();
    let gene_a = gen_seq(12, 300);
    let gene_b = gen_seq(14, 300);
    // Bases from nowhere in the reference: a calling read no gene can claim.
    let elsewhere = gen_seq(99, 200);
    let mut header = bam::Header::new();
    let mut hd = bam::header::HeaderRecord::new(b"HD");
    hd.push_tag(b"VN", "1.6").push_tag(b"SO", "unsorted");
    header.push_record(&hd);
    let mut sq = bam::header::HeaderRecord::new(b"SQ");
    sq.push_tag(b"SN", "chr1").push_tag(b"LN", fx.len as i64);
    header.push_record(&sq);
    let mut rg = bam::header::HeaderRecord::new(b"RG");
    rg.push_tag(b"ID", "rg1").push_tag(b"SM", "S1");
    header.push_record(&rg);
    let bam_path = fx.path("census.bam");
    {
        let mut w = bam::Writer::from_path(&bam_path, &header, bam::Format::Bam).unwrap();
        // (name, flags beyond unmapped, bases, XV family size, RX)
        let recs: [(&str, u16, &str, Option<i32>, &str); 7] = [
            ("pair", 0x1 | 0x8 | 0x40, &gene_a[50..150], Some(3), "AAAA"),
            ("pair", 0x1 | 0x8 | 0x80, &gene_b[50..150], Some(3), "AAAA"),
            ("solo", 0, &gene_a[150..250], None, "CCCC"),
            ("solo", 0x100, &gene_a[150..250], None, "CCCC"),
            ("dup", 0x400, &gene_a[100..200], None, "GGGG"),
            ("qcfail", 0x200, &gene_a[100..200], None, "TTTT"),
            ("offtarget", 0, &elsewhere[50..140], None, "ACGT"),
        ];
        for (name, flags, bases, xv, rx) in recs {
            let mut rec = bam::Record::new();
            rec.set(
                name.as_bytes(),
                None,
                bases.as_bytes(),
                &vec![30u8; bases.len()],
            );
            rec.set_tid(-1);
            rec.set_pos(-1);
            rec.set_mtid(-1);
            rec.set_mpos(-1);
            rec.set_flags(0x4 | flags);
            rec.push_aux(b"RG", bam::record::Aux::String("rg1"))
                .unwrap();
            rec.push_aux(b"RX", bam::record::Aux::String(rx)).unwrap();
            if let Some(v) = xv {
                rec.push_aux(b"XV", bam::record::Aux::I32(v)).unwrap();
            }
            w.write(&rec).unwrap();
        }
    }
    let out = fx.path("census.parquet");
    let qc = fx.path("census.qc.json");
    let o = fusions(
        &fx,
        &bam_path,
        &out,
        &["--fusion-qc-output", qc.to_str().unwrap()],
    );
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let file = json(&qc);
    let c = &file["census"];
    assert_eq!(c["records"], 7, "{c}");
    assert_eq!(c["calling_reads"], 4, "{c}");
    assert_eq!(c["not_calling"]["aligner_copy"], 1, "{c}");
    assert_eq!(c["not_calling"]["qc_fail"], 1, "{c}");
    assert_eq!(c["not_calling"]["duplicate"], 1, "{c}");
    assert_eq!(
        c["not_calling"]["duplicate"], file["n_duplicate_flagged_skipped"],
        "one duplicate count: {file}"
    );
    assert_eq!(c["on_target_reads"], 3, "{c}");
    // Primary R1-or-unpaired records, duplicate and QC-fail included: pair R1, solo, dup,
    // qcfail, offtarget; the pair's R1 carries XV 3.
    assert_eq!(c["source_fragments"], 5, "{c}");
    assert_eq!(c["source_raw_fragments"], 7, "{c}");
    assert_eq!(c["modal_read_length"], 100, "{c}");
    assert_eq!(c["umi_family_size"]["median"], 1, "{c}");
    assert_eq!(c["umi_family_size"]["n_singletons"], 4, "{c}");
    assert_eq!(c["umi_family_size"]["mean"], 1.4, "{c}");
    assert_eq!(
        c["duplicate_flags_on_consensus"], true,
        "RX input, a duplicate skipped: {c}"
    );
    let rows = file["gene_coverage"].as_array().expect("gene_coverage");
    let row = |g: &str| {
        rows.iter()
            .find(|r| r["gene"] == g)
            .unwrap_or_else(|| panic!("no {g} row: {rows:?}"))
            .clone()
    };
    let a = row("GENEA");
    assert_eq!(
        (
            &a["on_target_reads"],
            &a["on_target_fragments"],
            &a["on_target_raw_fragments"]
        ),
        (&2.into(), &2.into(), &4.into()),
        "{a}"
    );
    let b = row("GENEB");
    assert_eq!(
        (
            &b["on_target_reads"],
            &b["on_target_fragments"],
            &b["on_target_raw_fragments"]
        ),
        (&1.into(), &1.into(), &3.into()),
        "{b}"
    );
    assert_eq!(rows.len(), 2, "every index gene, no others: {rows:?}");
    // run_resources stays the last key.
    let text = std::fs::read_to_string(&qc).unwrap();
    assert!(text.find("\"gene_coverage\"").unwrap() < text.find("\"run_resources\"").unwrap());
}

#[test]
fn qc_json_records_the_runs_resources_in_one_block() {
    let fx = fixture();
    let bam = write_bam(
        &fx,
        "in.bam",
        "unsorted",
        &[("rg1", "S1")],
        &[None, None, None, None],
    );
    let out = fx.path("calls.parquet");
    let qc = fx.path("qc.json");
    let html = fx.path("report.html");
    let o = fusions(
        &fx,
        &bam,
        &out,
        &[
            "--fusion-qc-output",
            qc.to_str().unwrap(),
            "--fusion-html-report",
            html.to_str().unwrap(),
        ],
    );
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let file = json(&qc);
    let rr = file["run_resources"].as_object().unwrap_or_else(|| {
        panic!("qc.json has no run_resources object: {file}");
    });
    let keys: Vec<&str> = rr.keys().map(String::as_str).collect();
    assert_eq!(
        keys,
        ["peak_rss_mb", "threads", "wall_s"],
        "the block's fields: {file}"
    );
    // The default scan is single-threaded.
    assert_eq!(rr["threads"], 1, "{file}");
    assert!(rr["wall_s"].is_u64(), "wall_s is whole seconds: {file}");
    if cfg!(target_os = "linux") {
        assert!(
            rr["peak_rss_mb"].as_u64().is_some_and(|m| m > 0),
            "Linux reports peak memory: {file}"
        );
    } else {
        assert!(
            rr["peak_rss_mb"].is_null() || rr["peak_rss_mb"].as_u64().is_some_and(|m| m > 0),
            "{file}"
        );
    }
    // Written last, so the rest of the file reads as before and one block is set aside.
    let text = std::fs::read_to_string(&qc).unwrap();
    let at = text.find("\"run_resources\"").unwrap();
    let after = &text[at..];
    assert_eq!(
        after.matches('"').count(),
        2 + 2 * 3,
        "run_resources is the last key: {after}"
    );
    // The page shows the same measurement, not a second one.
    let page = report_json(&html)["qc"]["noise"].clone();
    assert_eq!(page["run_resources"], file["run_resources"], "{page}");
    let t = std::fs::read_to_string(&html).unwrap();
    let draw = &t[t.find("function drawQC(").unwrap()..];
    let draw = &draw[..draw.find("\nfunction ").unwrap_or(draw.len())];
    for k in ["run_resources", "peak_rss_mb", "wall_s"] {
        assert!(draw.contains(k), "drawQC shows {k}");
    }
}
