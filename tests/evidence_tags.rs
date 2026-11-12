//! The evidence BAM's (`--reads-output`) tags describe THIS run only.
//!
//! - `FX`/`FL`/`FM` are pass 1's labels and tracks, `XC` this run's second-pass recruits, and
//!   `BK` this run's breakend membership. The same tags on the input (a re-run over an earlier
//!   evidence BAM) are stripped wherever a source record is copied, so none survives as if this
//!   run had made it; every other input tag (`RX`) passes through.
//! - `BK` is set on every record of a member fragment, whichever step wrote the record: a
//!   breakend member the second pass also recruited carries `XC` and `BK`, and so does not
//!   change its `BK` when recruitment changes.
//!
//! The fixture: one junction, GENEA's end fused to GENEB's start, carried by
//! - two full-spanning molecules (pass 1), and
//! - four paired fragments whose first read reaches only 10 bases into GENEB: no GENEB k-mer, so
//!   pass 1 cannot admit them, but they carry the junction's genome-novel k-mers, so the second
//!   pass recruits them (`XC`), and they are one gene block followed by a novel straddle, so
//!   they are the members of a GENEA breakend (`BK`). Their second read is GENEA upstream: it
//!   carries no junction k-mer, so the second pass does not keep it, and only the breakend merge
//!   adds it.
#[allow(dead_code)]
mod common;
use common::assert_kintsugi_success;
use rust_htslib::bam::{self, record::Aux, Read};
use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};
use tempfile::TempDir;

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

/// GENEA (chr1:101-400) and GENEB (chr1:1401-1700).
fn genes() -> (Vec<u8>, Vec<u8>) {
    (gen_seq(501, 300), gen_seq(503, 300))
}

const GENE_A_AT: i64 = 100;
const N_RECRUITS: usize = 4;

/// The tags an earlier run wrote, as a re-run over its evidence BAM sees them on every record.
const STALE: &[(&[u8; 2], &str)] = &[
    (b"BK", "BE7 GENEB"),
    (b"XC", "C-only"),
    (b"FX", "GENEB::GENEA"),
    (b"FL", "BBBB...."),
    (b"FM", "....AAAA"),
];

struct Fixture {
    fasta: PathBuf,
    index: PathBuf,
    filter: PathBuf,
    positions: PathBuf,
}

fn reference(dir: &Path) -> Fixture {
    let (gene_a, gene_b) = genes();
    let genome = [
        gen_seq(505, 100),
        gene_a,
        gen_seq(507, 1000),
        gene_b,
        gen_seq(509, 100),
    ]
    .concat();
    let fasta = dir.join("ref.fa");
    std::fs::write(
        &fasta,
        format!(">chr1\n{}\n", String::from_utf8_lossy(&genome)),
    )
    .unwrap();
    std::fs::write(
        dir.join("ref.fa.fai"),
        format!("chr1\t{0}\t6\t{0}\t{1}\n", genome.len(), genome.len() + 1),
    )
    .unwrap();
    let gtf = dir.join("genes.gtf");
    std::fs::write(
        &gtf,
        "chr1\tt\tgene\t101\t400\t.\t+\t.\tgene_name \"GENEA\";\n\
         chr1\tt\tgene\t1401\t1700\t.\t+\t.\tgene_name \"GENEB\";\n",
    )
    .unwrap();
    let index = dir.join("idx.duckdb");
    assert_kintsugi_success(&[
        "build-fusion-index",
        "--gene-annotation",
        gtf.to_str().unwrap(),
        "--fasta",
        fasta.to_str().unwrap(),
        "--min-gene-kmers",
        "1",
        "--check-genome-uniqueness",
        "--edit-distance-filter",
        "1",
        "--gene-padding",
        "150",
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
    let positions = dir.join("positions.duckdb");
    assert_kintsugi_success(&[
        "build-reference-positions",
        "--fasta",
        fasta.to_str().unwrap(),
        "--output",
        positions.to_str().unwrap(),
        "--sample-mod",
        "1",
    ]);
    Fixture {
        fasta,
        index,
        filter,
        positions,
    }
}

/// The sample BAM (see the module doc), coordinate-sorted and indexed; with `stale`, every record
/// also carries [`STALE`].
fn write_sample(path: &Path, stale: bool) {
    let (gene_a, gene_b) = genes();
    let junction = [&gene_a[240..300], &gene_b[0..60]].concat();
    let mut header = bam::Header::new();
    let mut sq = bam::header::HeaderRecord::new(b"SQ");
    sq.push_tag(b"SN", "chr1");
    sq.push_tag(b"LN", 1800i64);
    header.push_record(&sq);
    let mut recs: Vec<bam::Record> = Vec::new();
    let mut push = |name: &str, seq: &[u8], flags: u16, pos: Option<i64>, mpos: i64, umi: &str| {
        let mut rec = bam::Record::new();
        let qual = vec![30u8; seq.len()];
        match pos {
            Some(p) => {
                let cigar =
                    bam::record::CigarString(vec![bam::record::Cigar::Match(seq.len() as u32)]);
                rec.set(name.as_bytes(), Some(&cigar), seq, &qual);
                rec.set_tid(0);
                rec.set_pos(p);
                rec.set_mapq(60);
                rec.set_mtid(0);
                rec.set_mpos(mpos);
            }
            None => {
                rec.set(name.as_bytes(), None, seq, &qual);
                rec.set_tid(-1);
                rec.set_pos(-1);
                rec.set_mtid(-1);
                rec.set_mpos(-1);
            }
        }
        rec.set_flags(flags);
        rec.push_aux(b"RX", Aux::String(umi)).unwrap();
        if stale {
            for (t, v) in STALE {
                rec.push_aux(*t, Aux::String(v)).unwrap();
            }
        }
        recs.push(rec);
    };
    // Pass 1: two molecules, two records each (two starts), unmapped as a FASTQ import is.
    for i in 0..4usize {
        let start = (i / 2) * 4;
        let umi = if i < 2 { "AAC-GGT" } else { "CAG-TTA" };
        push(&format!("span{i}"), &junction[start..], 0x4, None, -1, umi);
    }
    // The recruits that are breakend members: read 1 is GENEA then 10 bases of GENEB; read 2 is
    // GENEA upstream, on the reverse strand. Distinct starts and UMIs: four molecules.
    let umis = ["GTA-CCA", "TCA-GAC", "ACG-TGT", "CGT-ACA"];
    for (i, umi) in umis.iter().enumerate().take(N_RECRUITS) {
        let a1 = 150 + 8 * i;
        let r1 = [&gene_a[a1..300], &gene_b[0..10]].concat();
        let a2 = 20 + 5 * i;
        let r2 = gene_a[a2..a2 + 100].to_vec();
        let (p1, p2) = (GENE_A_AT + a1 as i64, GENE_A_AT + a2 as i64);
        let name = format!("rc{i}");
        push(&name, &r1, 0x1 | 0x2 | 0x20 | 0x40, Some(p1), p2, umi);
        push(&name, &r2, 0x1 | 0x2 | 0x10 | 0x80, Some(p2), p1, umi);
    }
    recs.sort_by_key(|r| {
        (
            if r.tid() < 0 { i32::MAX } else { r.tid() },
            r.pos(),
            r.qname().to_vec(),
        )
    });
    {
        let mut w = bam::Writer::from_path(path, &header, bam::Format::Bam).unwrap();
        for r in &recs {
            w.write(r).unwrap();
        }
    }
    bam::index::build(path, None, bam::index::Type::Bai, 1).unwrap();
}

/// `fusions` at the defaults (breakends and the second pass on unless `extra` says
/// otherwise), writing the evidence BAM and the breakends TSV under `<tag>.*`.
fn run(dir: &Path, fx: &Fixture, bam: &Path, tag: &str, extra: &[&str]) -> (PathBuf, PathBuf) {
    let p = |ext: &str| dir.join(format!("{tag}.{ext}"));
    let (ev, be) = (p("evidence.bam"), p("breakends.tsv"));
    let mut args = vec![
        "fusions",
        // stride-1 fixture sidecar, which the identity gate (on by default) refuses: common::PINNED
        "--require-artifact-fingerprints",
        "false",
        "--bam",
        bam.to_str().unwrap(),
        "--reference",
        fx.fasta.to_str().unwrap(),
        "--index",
        fx.index.to_str().unwrap(),
        "--reference-kmers",
        fx.filter.to_str().unwrap(),
        "--reference-positions",
        fx.positions.to_str().unwrap(),
        "--sample-id",
        "S1",
        "--breakend-names",
        "false",
    ];
    let (out, ev_s, be_s) = (
        p("parquet").to_str().unwrap().to_string(),
        ev.to_str().unwrap().to_string(),
        be.to_str().unwrap().to_string(),
    );
    args.extend([
        "--output",
        &out,
        "--reads-output",
        &ev_s,
        "--fusion-breakends-output",
        &be_s,
    ]);
    args.extend_from_slice(extra);
    assert_kintsugi_success(&args);
    (ev, be)
}

/// Every record of an evidence BAM: (qname, flags) -> every aux tag as `XX:value`.
type Records = BTreeMap<(String, u16), BTreeMap<String, String>>;

fn records(path: &Path) -> Records {
    let mut r = bam::Reader::from_path(path).unwrap();
    let mut out = Records::new();
    for rec in r.records() {
        let rec = rec.unwrap();
        let tags: BTreeMap<String, String> = rec
            .aux_iter()
            .map(|x| {
                let (t, v) = x.unwrap();
                let v = match v {
                    Aux::String(s) => s.to_string(),
                    other => format!("{other:?}"),
                };
                (String::from_utf8_lossy(t).into_owned(), v)
            })
            .collect();
        let key = (
            String::from_utf8_lossy(rec.qname()).into_owned(),
            rec.flags(),
        );
        assert!(out.insert(key.clone(), tags).is_none(), "{key:?} twice");
    }
    out
}

/// qname -> the `BK` value of each of its records (None for a record without one).
fn bk_by_qname(recs: &Records) -> BTreeMap<String, Vec<Option<String>>> {
    let mut out: BTreeMap<String, Vec<Option<String>>> = BTreeMap::new();
    for ((q, _), tags) in recs {
        out.entry(q.clone())
            .or_default()
            .push(tags.get("BK").cloned());
    }
    out
}

/// The breakends TSV's rows: (id, n_fragments).
fn breakend_rows(path: &Path) -> Vec<(String, usize)> {
    let text = std::fs::read_to_string(path).unwrap();
    let mut lines = text.lines();
    let cols: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let col = |n: &str| cols.iter().position(|c| *c == n).unwrap();
    let (rt, id, nf) = (col("row_type"), col("id"), col("n_fragments"));
    lines
        .map(|l| l.split('\t').collect::<Vec<_>>())
        .filter(|f| f[rt] == "breakend")
        .map(|f| (f[id].to_string(), f[nf].parse().unwrap()))
        .collect()
}

/// The fixture's precondition, so the tests below cannot pass on a run where nothing was
/// recruited or no breakend was written: every recruit's first read is `XC`-tagged, and one
/// breakend is written with the four recruits as its fragments.
fn assert_fixture_shape(recs: &Records, be_tsv: &Path) {
    for i in 0..N_RECRUITS {
        let r1 = recs
            .iter()
            .find(|((q, f), _)| *q == format!("rc{i}") && f & 0x40 != 0)
            .unwrap_or_else(|| panic!("rc{i} read 1 is in the evidence BAM: {recs:#?}"));
        assert!(r1.1.contains_key("XC"), "rc{i} is a recruit: {recs:#?}");
    }
    let rows = breakend_rows(be_tsv);
    assert_eq!(rows.len(), 1, "one breakend written: {rows:?}");
    assert_eq!(rows[0].1, N_RECRUITS, "its fragments are the recruits");
}

/// A re-run over an earlier evidence BAM sees that run's `BK`, `XC`, `FX`, `FL` and `FM` on every
/// record. None of them may reach this run's evidence BAM: its records and every tag on them
/// (`RX` included, which passes through) are those of a run over the same reads without them.
#[test]
fn stale_evidence_tags_in_the_input_do_not_reach_the_output() {
    let dir = TempDir::new().unwrap();
    let fx = reference(dir.path());
    let (clean, stale) = (dir.path().join("clean.bam"), dir.path().join("stale.bam"));
    write_sample(&clean, false);
    write_sample(&stale, true);
    let (ev_clean, be_clean) = run(dir.path(), &fx, &clean, "clean", &[]);
    let (ev_stale, _) = run(dir.path(), &fx, &stale, "stale", &[]);
    let (want, got) = (records(&ev_clean), records(&ev_stale));
    assert_fixture_shape(&want, &be_clean);
    assert!(
        want.values().all(|t| t.contains_key("RX")),
        "RX passes through: {want:#?}"
    );
    assert_eq!(
        got, want,
        "the evidence BAM's tags are this run's alone, whatever the input carried"
    );
}

/// A breakend member that the second pass also recruited carries both tags: `XC` (this run
/// recruited it) and `BK` (this run's breakend holds it). Its mate, which only the breakend merge
/// adds, carries the same `BK`.
#[test]
fn a_recruited_breakend_member_carries_xc_and_bk_and_so_does_its_mate() {
    let dir = TempDir::new().unwrap();
    let fx = reference(dir.path());
    let bam_path = dir.path().join("s.bam");
    write_sample(&bam_path, false);
    let (ev, be) = run(dir.path(), &fx, &bam_path, "on", &[]);
    let recs = records(&ev);
    assert_fixture_shape(&recs, &be);
    let id = &breakend_rows(&be)[0].0;
    let want_bk = format!("{id} GENEA");
    for i in 0..N_RECRUITS {
        let q = format!("rc{i}");
        let mates: Vec<_> = recs.iter().filter(|((n, _), _)| *n == q).collect();
        assert_eq!(mates.len(), 2, "both mates of {q}: {mates:#?}");
        for ((_, flags), tags) in &mates {
            assert_eq!(
                tags.get("BK"),
                Some(&want_bk),
                "{q} (flags {flags}) is a member of {id}: {tags:?}"
            );
            assert_eq!(
                tags.contains_key("XC"),
                flags & 0x40 != 0,
                "XC on the recruited read only: {q} {flags} {tags:?}"
            );
        }
    }
}

/// `BK` is breakend membership, whichever step wrote the record: the qnames tagged `BE<n>` are
/// exactly that breakend's fragments (the TSV's `n_fragments`, both mates agreeing), and the
/// tags are the same whether the second pass wrote the members' first reads (on) or the
/// breakend merge did (off).
#[test]
fn bk_is_breakend_membership_whichever_step_wrote_the_record() {
    let dir = TempDir::new().unwrap();
    let fx = reference(dir.path());
    let bam_path = dir.path().join("s.bam");
    write_sample(&bam_path, false);
    let (ev_on, be_on) = run(dir.path(), &fx, &bam_path, "on", &[]);
    let (ev_off, be_off) = run(
        dir.path(),
        &fx,
        &bam_path,
        "off",
        &["--second-pass", "false"],
    );
    let (on, off) = (records(&ev_on), records(&ev_off));
    assert_fixture_shape(&on, &be_on);
    assert!(
        off.values().all(|t| !t.contains_key("XC")),
        "no recruit with the second pass off"
    );
    assert_eq!(breakend_rows(&be_on), breakend_rows(&be_off));

    for recs in [&on, &off] {
        let by_q = bk_by_qname(recs);
        for (q, bks) in &by_q {
            assert!(
                bks.iter().all(|b| b == &bks[0]),
                "every record of {q} carries the same BK: {bks:?}"
            );
        }
        for (id, n) in breakend_rows(&be_on) {
            let tagged: BTreeSet<&String> = by_q
                .iter()
                .filter(|(_, b)| {
                    b[0].as_deref()
                        .is_some_and(|v| v.split(' ').next() == Some(id.as_str()))
                })
                .map(|(q, _)| q)
                .collect();
            assert_eq!(
                tagged.len(),
                n,
                "{id}'s fragments are BK-tagged: {tagged:?}"
            );
        }
    }
    assert_eq!(
        bk_by_qname(&on),
        bk_by_qname(&off),
        "BK does not move with recruitment"
    );
}

/// Which records the evidence BAM holds does not depend on tagging: pass 1's two molecules,
/// each recruit's first read (the second pass) and its second read (the breakend merge, into
/// the empty slot), and the same records from an input carrying stale tags.
#[test]
fn the_evidence_bam_holds_the_same_records() {
    let dir = TempDir::new().unwrap();
    let fx = reference(dir.path());
    let (clean, stale) = (dir.path().join("clean.bam"), dir.path().join("stale.bam"));
    write_sample(&clean, false);
    write_sample(&stale, true);
    let mut want: BTreeSet<(String, u16)> = (0..4).map(|i| (format!("span{i}"), 0x4)).collect();
    for i in 0..N_RECRUITS {
        want.insert((format!("rc{i}"), 0x1 | 0x2 | 0x20 | 0x40));
        want.insert((format!("rc{i}"), 0x1 | 0x2 | 0x10 | 0x80));
    }
    for (bam_path, tag) in [(&clean, "clean"), (&stale, "stale")] {
        for (sp, extra) in [("on", "true"), ("off", "false")] {
            let (ev, _) = run(
                dir.path(),
                &fx,
                bam_path,
                &format!("{tag}_{sp}"),
                &["--second-pass", extra],
            );
            let got: BTreeSet<(String, u16)> = records(&ev).into_keys().collect();
            assert_eq!(got, want, "{tag}, second pass {sp}");
        }
    }
}

/// `BK` is stripped from the input where the breakend merge does not run. The merge removes `BK`
/// from every record it rewrites, so with breakends on, a `BK` that pass 1 or the second pass
/// failed to strip would still be erased there; this run has breakends and naming off, so only
/// the copy steps' own stripping (`reads::EVIDENCE_TAGS`) stands between an earlier run's `BK`
/// and this run's evidence BAM. Its records and tags are those of the clean input's run.
#[test]
fn a_stale_bk_is_stripped_with_the_breakend_merge_off() {
    let dir = TempDir::new().unwrap();
    let fx = reference(dir.path());
    let (clean, stale) = (dir.path().join("clean.bam"), dir.path().join("stale.bam"));
    write_sample(&clean, false);
    write_sample(&stale, true);
    let off = ["--breakends", "false"];
    let (ev_clean, _) = run(dir.path(), &fx, &clean, "clean_nobe", &off);
    let (ev_stale, _) = run(dir.path(), &fx, &stale, "stale_nobe", &off);
    let (want, got) = (records(&ev_clean), records(&ev_stale));
    // Not vacuous: pass 1 wrote its molecules and the second pass its recruits' first reads.
    for i in 0..4 {
        assert!(
            got.keys().any(|(q, _)| *q == format!("span{i}")),
            "span{i} is a pass-1 record: {got:#?}"
        );
    }
    for i in 0..N_RECRUITS {
        assert!(
            got.iter()
                .any(|((q, _), t)| *q == format!("rc{i}") && t.contains_key("XC")),
            "rc{i} is a recruit: {got:#?}"
        );
    }
    assert!(
        got.values().all(|t| !t.contains_key("BK")),
        "no breakend was written, so no record carries BK: {got:#?}"
    );
    assert_eq!(
        got, want,
        "the stale input's run writes the clean input's records"
    );
}
