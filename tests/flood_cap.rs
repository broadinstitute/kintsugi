//! The second pass credits, and its flood cap counts, only fragments that carry the junction.
//!
//! The cap (`--second-pass-max-recruit-molecules`, default 50) discards every recruit of a contig whose
//! junction novelty is common in the sample. A germline variant within about k bases of a
//! junction makes novelty of its own beside the junction's: one run with it, or a run of its own
//! that reaches the wall interval. Every wild-type read of that gene carrying the variant holds a
//! long block of that run, so when it was counted toward the cap a gene covered by 51 or more
//! molecules discarded the junction's real recruits (FIXSPAN-1 at a microhomology, NEW-1 at any
//! junction). Those reads cannot spell a window holding a base gene A's reference does not spell
//! beside one gene B's does not: only a molecule carrying the junction can.
//!
//! The credit guard (CRIT-2) asks the same of every recruit: spanning the junction (its matched
//! footprint holds both ends of the wall interval) is decided by one base at the wall, which one
//! sequencing error can supply, so a recruit is credited only when one of its reads also holds a
//! block of `--second-pass-min-crossing-windows` (default 5) consecutive junction-crossing
//! windows. The cap counts exactly the fragments holding that block, spanning or not: one
//! threshold, so every credited recruit is counted (REV-2, VREV-N1).
//!
//! The fixture: GENEA's end joined to GENEB, `M` bases of microhomology (GENEB begins with
//! GENEA's last `M` bases), carried by
//! - two organic molecules (pass 1), one short of the default three-molecule floor;
//! - four recruits: GENEA through the junction and 10 bases of GENEB past the microhomology, no
//!   GENEB k-mer, each its own UMI: they span, and lift the call over the floor;
//! - optionally germline SNVs, carried by the fusion allele and by `n_wt` wild-type reads inside
//!   a gene, or `n_locus` wild-type reads of GENEB's locus reaching into its upstream flank
//!   (`n_err` of them with one sequencing error at the base before GENEB), each its own
//!   molecule;
//! - optionally germline insertions in a gene beside the junction, carried by the fusion allele
//!   and by the wild-type reads of that gene's locus (`n_locus` for GENEB, `n_locus_a` for
//!   GENEA: GENEA's last 90 bases into its downstream flank);
//! - optionally `n_flood` fragments that carry the junction itself, each its own molecule.
//!
//! Synthetic sequence throughout (xorshift); GENEA and GENEB are illustrative names.
#[allow(dead_code)]
mod common;
use common::assert_kintsugi_success;
use rust_htslib::bam;
use std::collections::HashMap;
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

/// The base a germline SNV puts in place of `b`.
fn alt(b: u8) -> u8 {
    match b {
        b'A' => b'C',
        b'C' => b'G',
        b'G' => b'T',
        _ => b'A',
    }
}

/// GENEA (chr1:101-400) and GENEB (chr1:1401-1700); GENEB's first `m` bases are GENEA's last.
fn genes(m: usize) -> (Vec<u8>, Vec<u8>) {
    let gene_a = gen_seq(801, 300);
    let gene_b = [&gene_a[300 - m..], &gen_seq(803, 300 - m)[..]].concat();
    (gene_a, gene_b)
}

/// The 1,000 bases between GENEA and GENEB (chr1:401-1400): GENEA's downstream flank and
/// GENEB's upstream flank. For every `m` used here its last base differs from GENEA's last base
/// before the microhomology, so a wild-type read of GENEB's locus shares no base with the
/// junction past GENEB's own (no chance-shared base).
fn between() -> Vec<u8> {
    gen_seq(809, 1000)
}

struct Reference {
    fasta: PathBuf,
    index: PathBuf,
    filter: PathBuf,
    positions: PathBuf,
}

/// The genome, its annotation, fusion index, reference k-mer filter and reference positions,
/// built as the recommended index is (genome-unique gene k-mers, edit-distance filter).
fn reference(dir: &Path, m: usize) -> Reference {
    let (gene_a, gene_b) = genes(m);
    let genome = [
        gen_seq(807, 100),
        gene_a,
        between(),
        gene_b,
        gen_seq(811, 100),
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
    Reference {
        fasta,
        index,
        filter,
        positions,
    }
}

/// A germline SNV the sample carries on both homologs: in GENEA or GENEB, at that gene's offset.
#[derive(Clone, Copy, Debug)]
enum Snv {
    None,
    A(usize),
    B(usize),
}

/// A germline insertion the sample carries on both homologs: these bases in GENEA or GENEB, with
/// `g` of that gene's own bases between them and the junction (GENEA's last `g`, GENEB's first `g`
/// past the microhomology).
#[derive(Clone, Copy, Debug)]
enum Ins {
    A(usize, &'static [u8]),
    B(usize, &'static [u8]),
}

/// One molecule's tag: distinct by construction for each (`salt`, `i`).
fn umi(i: usize, salt: usize) -> String {
    let b4 = |v: usize, n: usize| -> String {
        (0..n)
            .map(|t| b"ACGT"[(v >> (2 * t)) & 3] as char)
            .collect()
    };
    format!("T{}{}-G{}", b4(salt, 3), b4(i, 4), b4(i * 7 + salt, 7))
}

/// The sample (module doc), every field explicit.
#[derive(Clone, Debug)]
struct Sample {
    /// Bases of microhomology at the junction.
    m: usize,
    /// Untemplated bases between GENEA's end and GENEB's start (the organic molecules, the
    /// recruits and the flood fragments all carry them).
    ins: Vec<u8>,
    /// Germline SNVs, homozygous: the fusion allele and every wild-type read carry them.
    snvs: Vec<Snv>,
    /// Germline insertions, homozygous, likewise.
    gins: Vec<Ins>,
    /// Wild-type reads inside the first SNV's gene (offsets 2-127 of GENEB, or 174-299 of
    /// GENEA), each its own molecule.
    n_wt: usize,
    /// Wild-type reads of GENEB's LOCUS: 24-29 bases of its upstream flank, then GENEB's first
    /// 90 bases. Each its own molecule.
    n_locus: usize,
    /// How many of those `n_locus` reads carry one sequencing error at the base before GENEB
    /// that turns it into GENEA's last base before the microhomology.
    n_err: usize,
    /// Wild-type reads of GENEA's LOCUS: GENEA's last 90 bases, then 24-29 bases of its
    /// downstream flank. Each its own molecule.
    n_locus_a: usize,
    /// Recruits: GENEA through the junction and `recruit_past` bases of GENEB past the
    /// microhomology, no GENEB k-mer.
    n_recruits: usize,
    recruit_past: usize,
    /// Further fragments carrying the junction: GENEA's last 60 to 55 bases and `flood_past`
    /// bases of GENEB past the microhomology.
    n_flood: usize,
    flood_past: usize,
}

impl Sample {
    fn new(m: usize) -> Self {
        Sample {
            m,
            ins: Vec::new(),
            snvs: Vec::new(),
            gins: Vec::new(),
            n_wt: 0,
            n_locus: 0,
            n_err: 0,
            n_locus_a: 0,
            n_recruits: 4,
            recruit_past: 10,
            n_flood: 0,
            flood_past: 12,
        }
    }
}

/// The sample (module doc): `m` bases of microhomology, `snv` carried by `n_wt` wild-type reads
/// of its gene, and `n_flood` further fragments carrying the junction (GENEA's last 60 to 55
/// bases through 12 bases of GENEB past the microhomology). Unmapped and unpaired, as a FASTQ
/// import writes them.
fn write_sample(path: &Path, m: usize, snv: Snv, n_wt: usize, n_flood: usize) {
    let mut s = Sample::new(m);
    s.snvs = vec![snv];
    s.n_wt = n_wt;
    s.n_flood = n_flood;
    write(path, &s);
}

/// Write `s` as an unmapped, unpaired BAM, as a FASTQ import writes it.
fn write(path: &Path, s: &Sample) {
    let m = s.m;
    let (mut sa, mut sb) = genes(m);
    for snv in &s.snvs {
        match *snv {
            Snv::A(v) => sa[v] = alt(sa[v]),
            Snv::B(v) => sb[v] = alt(sb[v]),
            Snv::None => {}
        }
    }
    for ins in &s.gins {
        match *ins {
            Ins::A(g, bases) => {
                let at = sa.len() - g;
                sa.splice(at..at, bases.iter().copied());
            }
            Ins::B(g, bases) => {
                sb.splice(m + g..m + g, bases.iter().copied());
            }
        }
    }
    // GENEA's allele ends at `ea` (300 plus any insertion in it).
    let ea = sa.len();
    let flank = between();
    let mut recs: Vec<(String, Vec<u8>, String)> = Vec::new();
    for i in 0..2usize {
        recs.push((
            format!("org{i}"),
            [&sa[ea - 100 + 7 * i..ea], &s.ins[..], &sb[m..90]].concat(),
            umi(i, 1),
        ));
    }
    for i in 0..s.n_recruits {
        recs.push((
            format!("rc{i}"),
            [
                &sa[ea - 150 + 9 * i..ea],
                &s.ins[..],
                &sb[m..m + s.recruit_past],
            ]
            .concat(),
            umi(i, 2),
        ));
    }
    for i in 0..s.n_wt {
        let j = i % 6;
        let seq = match s.snvs.first() {
            Some(Snv::B(_)) => sb[2 + j..122 + j].to_vec(),
            Some(Snv::A(_)) => sa[ea - 120 - j..ea - j].to_vec(),
            _ => panic!("wild-type carriers need a variant"),
        };
        recs.push((format!("wt{i:03}"), seq, umi(i, 3)));
    }
    for i in 0..s.n_locus {
        let j = i % 6;
        let mut up = flank[1000 - 29 + j..].to_vec();
        if i < s.n_err {
            let last = up.len() - 1;
            assert_ne!(
                up[last],
                sa[ea - 1 - m],
                "the fixture's flank shares no base"
            );
            up[last] = sa[ea - 1 - m];
        }
        recs.push((
            format!("lc{i:03}"),
            [&up[..], &sb[..90]].concat(),
            umi(i, 5),
        ));
    }
    for i in 0..s.n_locus_a {
        let j = i % 6;
        recs.push((
            format!("la{i:03}"),
            [&sa[ea - 90..], &flank[..29 - j]].concat(),
            umi(i, 6),
        ));
    }
    for i in 0..s.n_flood {
        let st = ea - 60 + i % 6;
        recs.push((
            format!("fl{i:03}"),
            [&sa[st..ea], &s.ins[..], &sb[m..m + s.flood_past]].concat(),
            umi(i, 4),
        ));
    }
    recs.sort();
    let genome_len = 100 + 300 + 1000 + 300 + 100;
    let mut header = bam::Header::new();
    let mut sq = bam::header::HeaderRecord::new(b"SQ");
    sq.push_tag(b"SN", "chr1");
    sq.push_tag(b"LN", genome_len as i64);
    header.push_record(&sq);
    let mut w = bam::Writer::from_path(path, &header, bam::Format::Bam).unwrap();
    for (name, seq, u) in &recs {
        let mut rec = bam::Record::new();
        rec.set(name.as_bytes(), None, seq, &vec![30u8; seq.len()]);
        rec.set_tid(-1);
        rec.set_pos(-1);
        rec.set_mtid(-1);
        rec.set_mpos(-1);
        rec.set_flags(0x4);
        rec.push_aux(b"RX", bam::record::Aux::String(u)).unwrap();
        w.write(&rec).unwrap();
    }
}

/// What one run at the defaults says about the GENEA/GENEB junction.
#[derive(Debug, PartialEq, Eq)]
struct Outcome {
    /// The calls TSV's `filter`.
    filter: String,
    /// The junction contig's `n_recruited` and `n_recruit_raw` (contigs FASTA).
    n_recruited: usize,
    n_recruit_raw: usize,
}

fn run(dir: &Path, r: &Reference, bam_path: &Path, tag: &str) -> (Outcome, String) {
    run_with(dir, r, bam_path, tag, &[])
}

/// [`run`] with further command-line arguments.
fn run_with(
    dir: &Path,
    r: &Reference,
    bam_path: &Path,
    tag: &str,
    extra: &[&str],
) -> (Outcome, String) {
    let p = |ext: &str| dir.join(format!("{tag}.{ext}"));
    let s = |p: &PathBuf| p.to_str().unwrap().to_string();
    let (out, tsv, fa) = (p("parquet"), p("tsv"), p("fa"));
    let mut args: Vec<String> = [
        "fusions",
        // stride-1 fixture sidecar, which the identity gate (on by default) refuses: common::PINNED
        "--require-artifact-fingerprints",
        "false",
        "--bam",
        bam_path.to_str().unwrap(),
        "--reference",
        r.fasta.to_str().unwrap(),
        "--index",
        r.index.to_str().unwrap(),
        "--reference-kmers",
        r.filter.to_str().unwrap(),
        "--reference-positions",
        r.positions.to_str().unwrap(),
        "--sample-id",
        "S1",
        "--output",
        &s(&out),
        "--tsv-output",
        &s(&tsv),
        "--fusion-contigs-output",
        &s(&fa),
    ]
    .iter()
    .map(|a| a.to_string())
    .collect();
    args.extend(extra.iter().map(|a| a.to_string()));
    let argv: Vec<&str> = args.iter().map(String::as_str).collect();
    let o = common::run_kintsugi(&argv);
    let log = format!(
        "{}\n{}",
        String::from_utf8_lossy(&o.stdout),
        String::from_utf8_lossy(&o.stderr)
    );
    assert!(o.status.success(), "{log}");
    common::assert_credited_recruits_within_cap(&std::fs::read_to_string(&fa).unwrap());
    let text = std::fs::read_to_string(&tsv).unwrap();
    let mut lines = text.lines();
    let cols: Vec<&str> = lines.next().expect("a header").split('\t').collect();
    let rows: Vec<HashMap<&str, &str>> = lines
        .map(|l| cols.iter().copied().zip(l.split('\t')).collect())
        .collect();
    let call: Vec<_> = rows
        .iter()
        .filter(|r| r.values().any(|v| *v == "GENEA") && r.values().any(|v| *v == "GENEB"))
        .collect();
    assert_eq!(call.len(), 1, "one GENEA/GENEB call: {rows:?}\n{log}");
    let heads: Vec<HashMap<String, String>> = std::fs::read_to_string(&fa)
        .unwrap()
        .lines()
        .filter(|l| l.starts_with('>'))
        .map(|l| {
            l.split_whitespace()
                .filter_map(|t| t.split_once('='))
                .map(|(k, v)| (k.to_string(), v.to_string()))
                .collect()
        })
        .collect();
    let junction: Vec<_> = heads
        .iter()
        .filter(|h| h.get("role").map(String::as_str) == Some("junction"))
        .collect();
    assert_eq!(junction.len(), 1, "one junction contig: {heads:?}\n{log}");
    let num = |k: &str| -> usize { junction[0][k].parse().unwrap() };
    (
        Outcome {
            filter: call[0]["filter"].to_string(),
            n_recruited: num("n_recruited"),
            n_recruit_raw: num("n_recruit_raw"),
        },
        log,
    )
}

/// The four recruits credited and the call PASS, the cap's count holding only those four.
fn passes_with_its_recruits() -> Outcome {
    Outcome {
        filter: "PASS".to_string(),
        n_recruited: 4,
        n_recruit_raw: 4,
    }
}

/// Audit 7 C7-109: the second pass's floors at their DEFAULT boundaries (until now tested only at
/// other values). The cap, `--second-pass-max-recruit-molecules` 50, is "more than 50": the four recruits
/// and 46 further junction fragments (50) are all credited, one more (51) discards them all. The
/// floor, `--second-pass-min-recruit-molecules` 2, credits two recruit molecules and not one: with the two
/// organic molecules, two recruits lift the call to PASS and one leaves it lowfrag.
#[test]
fn the_recruit_floors_hold_at_their_default_boundaries() {
    let dir = TempDir::new().unwrap();
    let r = reference(dir.path(), 0);
    let run_sample = |tag: &str, n_recruits: usize, n_flood: usize| -> Outcome {
        let mut s = Sample::new(0);
        s.n_recruits = n_recruits;
        s.n_flood = n_flood;
        let bam_path = dir.path().join(format!("{tag}.bam"));
        write(&bam_path, &s);
        run(dir.path(), &r, &bam_path, tag).0
    };
    let at_cap = run_sample("cap50", 4, 46);
    assert_eq!(
        (at_cap.n_recruit_raw, at_cap.n_recruited),
        (50, 50),
        "{at_cap:?}"
    );
    let over_cap = run_sample("cap51", 4, 47);
    assert_eq!(
        (
            over_cap.filter.as_str(),
            over_cap.n_recruit_raw,
            over_cap.n_recruited
        ),
        ("lowfrag", 51, 0),
        "{over_cap:?}"
    );
    let two = run_sample("floor2", 2, 0);
    assert_eq!(
        (two.filter.as_str(), two.n_recruited),
        ("PASS", 2),
        "{two:?}"
    );
    let one = run_sample("floor1", 1, 0);
    assert_eq!(
        (one.filter.as_str(), one.n_recruited),
        ("lowfrag", 0),
        "{one:?}"
    );
}

/// FIXSPAN-1: a 5-base microhomology widens the wall interval to 7 bases, and a homozygous SNV at
/// GENEB offset 25 makes a novel run of its own that holds interval bases, so the C table admits
/// it. 47 wild-type GENEB reads carry it (with the four recruits, 51 molecules): before, each
/// counted toward the cap, which fired and discarded the four real recruits (lowfrag,
/// `n_recruited=0`, `n_recruit_raw=51`). They carry no window holding a base GENEB's reference
/// does not spell, so they no longer count. The GENEA-side mirror (SNV at GENEA offset 274, 70
/// wild-type GENEA reads) is the same.
#[test]
fn germline_variant_carriers_beside_a_microhomology_do_not_trip_the_flood_cap() {
    let dir = TempDir::new().unwrap();
    let r = reference(dir.path(), 5);
    let mut got = Vec::new();
    let mut logs = String::new();
    for (snv, n_wt) in [(Snv::B(25), 47usize), (Snv::B(25), 70), (Snv::A(274), 70)] {
        let tag = format!("{snv:?}_{n_wt}").replace(['(', ')'], "");
        let bam_path = dir.path().join(format!("{tag}.bam"));
        write_sample(&bam_path, 5, snv, n_wt, 0);
        let (o, log) = run(dir.path(), &r, &bam_path, &tag);
        got.push((snv, n_wt, o));
        logs.push_str(&log);
    }
    let want: Vec<_> = got
        .iter()
        .map(|&(snv, n, _)| (snv, n, passes_with_its_recruits()))
        .collect();
    assert_eq!(
        format!("{got:?}"),
        format!("{want:?}"),
        "(SNV, wild-type carriers, outcome)\n{logs}"
    );
}

/// NEW-1: at a clean junction (no microhomology), a homozygous SNV at GENEB offset 15 makes
/// novelty that merges with the junction's own run, so every version's C table admits it, and
/// 47 wild-type GENEB reads carrying it each held a block of 16 of its k-mers. They counted toward
/// the cap (51 > 50) and the junction's recruits were discarded. The same at GENEA offset 285.
#[test]
fn germline_variant_carriers_merged_with_a_clean_junction_run_do_not_trip_the_flood_cap() {
    let dir = TempDir::new().unwrap();
    let r = reference(dir.path(), 0);
    let mut got = Vec::new();
    let mut logs = String::new();
    for (snv, n_wt) in [(Snv::B(15), 47usize), (Snv::A(285), 70)] {
        let tag = format!("{snv:?}_{n_wt}").replace(['(', ')'], "");
        let bam_path = dir.path().join(format!("{tag}.bam"));
        write_sample(&bam_path, 0, snv, n_wt, 0);
        let (o, log) = run(dir.path(), &r, &bam_path, &tag);
        got.push((snv, n_wt, o));
        logs.push_str(&log);
    }
    let want: Vec<_> = got
        .iter()
        .map(|&(snv, n, _)| (snv, n, passes_with_its_recruits()))
        .collect();
    assert_eq!(
        format!("{got:?}"),
        format!("{want:?}"),
        "(SNV, wild-type carriers, outcome)\n{logs}"
    );
}

/// What the cap is for: a contig whose junction sequence is common in the sample. 60 further
/// fragments carry the junction itself (each its own molecule), clean and with a 5-base
/// microhomology: 64 molecules over a ceiling of 50, so every recruit is discarded (the call stays
/// lowfrag) and `n_recruit_raw` discloses all 64.
#[test]
fn a_flood_of_fragments_carrying_the_junction_is_still_capped() {
    let dir = TempDir::new().unwrap();
    let mut got = Vec::new();
    let mut logs = String::new();
    for m in [0usize, 5] {
        let sub = dir.path().join(format!("m{m}"));
        std::fs::create_dir_all(&sub).unwrap();
        let r = reference(&sub, m);
        let bam_path = sub.join("flood.bam");
        write_sample(&bam_path, m, Snv::None, 0, 60);
        let (o, log) = run(&sub, &r, &bam_path, "flood");
        got.push((m, o));
        logs.push_str(&log);
    }
    let want: Vec<_> = got
        .iter()
        .map(|&(m, _)| {
            (
                m,
                Outcome {
                    filter: "lowfrag".to_string(),
                    n_recruited: 0,
                    n_recruit_raw: 64,
                },
            )
        })
        .collect();
    assert_eq!(
        format!("{got:?}"),
        format!("{want:?}"),
        "(microhomology, outcome)\n{logs}"
    );
}

/// Runs each sample with `extra` arguments and returns (label, outcome) for every one, with the
/// logs.
fn outcomes(
    dir: &Path,
    samples: &[(String, Sample, Vec<&str>)],
) -> (Vec<(String, Outcome)>, String) {
    let mut refs: HashMap<usize, Reference> = HashMap::new();
    let mut got = Vec::new();
    let mut logs = String::new();
    for (label, sample, extra) in samples {
        let sub = dir.join(format!("m{}", sample.m));
        std::fs::create_dir_all(&sub).unwrap();
        let r = refs
            .entry(sample.m)
            .or_insert_with(|| reference(&sub, sample.m));
        let tag = label.replace(|c: char| !c.is_ascii_alphanumeric(), "_");
        let bam_path = sub.join(format!("{tag}.bam"));
        write(&bam_path, sample);
        let (o, log) = run_with(&sub, r, &bam_path, &tag, extra);
        got.push((label.clone(), o));
        logs.push_str(&log);
    }
    (got, logs)
}

fn outcome(filter: &str, n_recruited: usize, n_recruit_raw: usize) -> Outcome {
    Outcome {
        filter: filter.to_string(),
        n_recruited,
        n_recruit_raw,
    }
}

/// CRIT-2, the credit guard. Two organic molecules (one short of the floor) at a clean junction;
/// a homozygous SNV at GENEB offset 15 makes novelty that merges with the junction's run, so
/// every wild-type read of GENEB's locus holds a qualifying block of the C table (NEW-1's
/// geometry). Two of those reads carry ONE sequencing error at the base before GENEB, which turns
/// it into GENEA's last base: each then matches the one window starting there, its matched
/// footprint holds both ends of the wall interval, and the spanning test passed. Before: the two
/// were credited and the two-molecule contig PASSed (with 40 locus reads, under the cap; with 200
/// the cap fired on every locus read and hid it; with the four real recruits, six were credited).
/// Now a recruit must also hold a block of 5 junction-crossing windows on one read, and an error
/// at the wall base gives one: neither error read is credited or counted, nor is any other locus
/// read.
#[test]
fn one_error_at_the_wall_base_does_not_credit_a_wild_type_read() {
    let dir = TempDir::new().unwrap();
    let case = |n_locus: usize, n_recruits: usize| {
        let mut s = Sample::new(0);
        s.snvs = vec![Snv::B(15)];
        s.n_locus = n_locus;
        s.n_err = 2;
        s.n_recruits = n_recruits;
        (
            format!("locus{n_locus}_err2_recruits{n_recruits}"),
            s,
            Vec::new(),
        )
    };
    let (got, logs) = outcomes(dir.path(), &[case(40, 0), case(200, 0), case(40, 4)]);
    let want = vec![
        (
            "locus40_err2_recruits0".to_string(),
            outcome("lowfrag", 0, 0),
        ),
        (
            "locus200_err2_recruits0".to_string(),
            outcome("lowfrag", 0, 0),
        ),
        (
            "locus40_err2_recruits4".to_string(),
            passes_with_its_recruits(),
        ),
    ];
    assert_eq!(
        format!("{got:?}"),
        format!("{want:?}"),
        "(sample, outcome)\n{logs}"
    );
    assert!(
        logs.contains("n_no_crossing_block=2"),
        "the two error reads are the guard's refusals\n{logs}"
    );
}

/// REV-2 / VREV-N1: a germline variant cluster beside a junction with 2 bases of microhomology
/// (homozygous SNVs at GENEB offsets 3 and 8) moves GENEB's wall past the microhomology, so the
/// wall interval's low end is a microhomology base, which GENEB's own reads spell. Every
/// wild-type read of GENEB's locus carrying the cluster then holds a qualifying block of the C
/// table AND a footprint holding both ends of the interval: it spanned. Before: 20 such reads
/// were credited (the two-molecule contig PASSed on 24 recruits) and 70 tripped the cap (the
/// four real recruits discarded). They spell 4 windows that cross the junction (one per base
/// from GENEB's first to the variant that moved the wall), under the 5 the guard asks, so they
/// are neither credited nor counted: the call PASSes on its four real recruits, which read 10
/// bases past the wall.
#[test]
fn variant_carriers_that_span_through_a_shared_base_are_neither_counted_nor_credited() {
    let dir = TempDir::new().unwrap();
    let case = |n_locus: usize| {
        let mut s = Sample::new(2);
        s.snvs = vec![Snv::B(3), Snv::B(8)];
        s.n_locus = n_locus;
        (format!("mh2_B3_B8_locus{n_locus}"), s, Vec::new())
    };
    let (got, logs) = outcomes(dir.path(), &[case(20), case(70)]);
    let want = vec![
        ("mh2_B3_B8_locus20".to_string(), passes_with_its_recruits()),
        ("mh2_B3_B8_locus70".to_string(), passes_with_its_recruits()),
    ];
    assert_eq!(
        format!("{got:?}"),
        format!("{want:?}"),
        "(sample, outcome)\n{logs}"
    );
}

/// The one threshold, at its edge (default 5). A homozygous SNV at GENEA offset 285 makes novelty
/// that merges with the clean junction's run, so a recruit holds a qualifying block of the C table
/// however few bases it reads past the wall, and the crossing block alone decides. Recruits
/// reading 5 bases of GENEB hold 5 crossing windows: credited and counted (`n_recruit_raw` 4).
/// Reading 4 they hold 4: they still span, and before they were credited; now they are neither
/// credited nor counted. And what is credited is what the cap counts: 60 further fragments each
/// holding exactly 5 crossing windows trip it (64 over 50).
#[test]
fn a_recruit_with_five_crossing_windows_is_credited_and_counted() {
    let dir = TempDir::new().unwrap();
    let case = |past: usize, n_flood: usize, flood_past: usize| {
        let mut s = Sample::new(0);
        s.snvs = vec![Snv::A(285)];
        s.recruit_past = past;
        s.n_flood = n_flood;
        s.flood_past = flood_past;
        (
            format!("past{past}_flood{n_flood}x{flood_past}"),
            s,
            Vec::new(),
        )
    };
    let (got, logs) = outcomes(dir.path(), &[case(5, 0, 0), case(4, 0, 0), case(10, 60, 5)]);
    let want = vec![
        ("past5_flood0x0".to_string(), passes_with_its_recruits()),
        ("past4_flood0x0".to_string(), outcome("lowfrag", 0, 0)),
        ("past10_flood60x5".to_string(), outcome("lowfrag", 0, 64)),
    ];
    assert_eq!(
        format!("{got:?}"),
        format!("{want:?}"),
        "(sample, outcome)\n{logs}"
    );
}

/// `--second-pass-min-crossing-windows` is ONE parameter for the credit and the cap's count. The
/// SNV at GENEA offset 285 again, recruits reading 6 bases of GENEB (6 crossing windows): credited
/// at the default 5 and refused at 8 (neither credited nor counted). 60 further fragments reading
/// 6 bases trip the cap at 5 and count for nothing at 8, while recruits reading 10 bases are
/// credited and counted under both.
#[test]
fn the_crossing_window_threshold_moves_credit_and_cap_together() {
    let dir = TempDir::new().unwrap();
    let case = |past: usize, n_flood: usize, windows: Option<&'static str>| {
        let mut s = Sample::new(0);
        s.snvs = vec![Snv::A(285)];
        s.recruit_past = past;
        s.n_flood = n_flood;
        s.flood_past = 6;
        let extra = match windows {
            Some(w) => vec!["--second-pass-min-crossing-windows", w],
            None => Vec::new(),
        };
        (
            format!(
                "past{past}_flood{n_flood}_windows{}",
                windows.unwrap_or("default")
            ),
            s,
            extra,
        )
    };
    let (got, logs) = outcomes(
        dir.path(),
        &[
            case(6, 0, None),
            case(6, 0, Some("8")),
            case(10, 60, None),
            case(10, 60, Some("8")),
        ],
    );
    let want = vec![
        (
            "past6_flood0_windowsdefault".to_string(),
            passes_with_its_recruits(),
        ),
        (
            "past6_flood0_windows8".to_string(),
            outcome("lowfrag", 0, 0),
        ),
        (
            "past10_flood60_windowsdefault".to_string(),
            outcome("lowfrag", 0, 64),
        ),
        (
            "past10_flood60_windows8".to_string(),
            passes_with_its_recruits(),
        ),
    ];
    assert_eq!(
        format!("{got:?}"),
        format!("{want:?}"),
        "(sample, outcome)\n{logs}"
    );
}

/// The contigs FASTA's `junction_interval` (`lo-hi`) of the one junction contig a sample's run
/// wrote ([`outcomes`]' layout).
fn junction_interval(dir: &Path, sample: &Sample, label: &str) -> (usize, usize) {
    let tag = label.replace(|c: char| !c.is_ascii_alphanumeric(), "_");
    let fa = dir.join(format!("m{}", sample.m)).join(format!("{tag}.fa"));
    let text = std::fs::read_to_string(&fa).unwrap();
    let head = text
        .lines()
        .find(|l| l.starts_with('>') && l.contains("role=junction"))
        .expect("a junction contig");
    let iv = head
        .split_whitespace()
        .find_map(|t| t.strip_prefix("junction_interval="))
        .expect("junction_interval on the header");
    let (lo, hi) = iv.split_once('-').expect("lo-hi");
    (lo.parse().unwrap(), hi.parse().unwrap())
}

/// REV-2 and VREV-N1, the variant-cluster leak of the per-wall crossing test, closed by the
/// UNCERTAINTY-REGION rule. A germline SNV cluster in GENEB a few bases past the junction stops
/// GENEB's wall walk at its far change: "GENEB with the variants from its first base" and "GENEB
/// from past the cluster, the bases before it inserted" are nearly equally likely, and the walk
/// takes the second. Every wild-type read of GENEB's locus carrying the cluster spells the
/// windows holding the two bases of that wall, one per base from GENEB's first to the change
/// that stopped the walk: under the per-wall test each crossed, so with the change 5 or more
/// bases out they held the block.
/// - 2 bases of microhomology, SNVs at GENEB 5, 8 and 11 (the wall moves to 12): the interval's
///   low end is a microhomology base GENEB's reads spell, so 20 carriers also spanned and were
///   credited (PASS on 20 wild-type reads, VREV-N1), and 70 tripped the cap.
/// - a clean junction, SNVs at GENEB 3 and 7 (the wall moves to 8): 70 carriers tripped the cap
///   and discarded the junction's real recruits (REV-2).
///
/// GENEB's wall has an uncertainty region spanning the whole stretch (its first base through the
/// moved wall), and a window crosses a wall only when it covers the region with a confidently
/// placed base either side, here GENEA's last base: no read of GENEB's locus holds one, so the
/// carriers are neither counted nor credited. The real recruits cross GENEA's wall (a clean,
/// one-position region) with a window per base they read past it, so they count toward the cap
/// (`n_recruit_raw` 4) in every case; they are credited when they also span the wall interval
/// (the spanning test is unchanged): at the clean junction reading 10 or 20 bases of GENEB; with
/// the microhomology, whose interval runs to GENEB 12, only reading 20 (with 10 they stop short of
/// it: lowfrag, counted, not credited).
#[test]
fn variant_cluster_carriers_are_neither_counted_nor_credited() {
    let dir = TempDir::new().unwrap();
    let case = |m: usize, snvs: Vec<Snv>, n_locus: usize, past: usize| {
        let mut s = Sample::new(m);
        s.snvs = snvs;
        s.n_locus = n_locus;
        s.recruit_past = past;
        (format!("mh{m}_locus{n_locus}_past{past}"), s, Vec::new())
    };
    let vrev = || vec![Snv::B(5), Snv::B(8), Snv::B(11)];
    let rev2 = || vec![Snv::B(3), Snv::B(7)];
    let samples = [
        case(2, vrev(), 20, 10),
        case(2, vrev(), 70, 10),
        case(2, vrev(), 20, 20),
        case(0, rev2(), 70, 10),
        case(0, rev2(), 70, 20),
    ];
    let (got, logs) = outcomes(dir.path(), &samples);
    let want = vec![
        ("mh2_locus20_past10".to_string(), outcome("lowfrag", 0, 4)),
        ("mh2_locus70_past10".to_string(), outcome("lowfrag", 0, 4)),
        ("mh2_locus20_past20".to_string(), passes_with_its_recruits()),
        ("mh0_locus70_past10".to_string(), passes_with_its_recruits()),
        ("mh0_locus70_past20".to_string(), passes_with_its_recruits()),
    ];
    assert_eq!(
        format!("{got:?}"),
        format!("{want:?}"),
        "(sample, outcome)\n{logs}"
    );
    // The geometry the test is about: the walls cross, the interval running from GENEA's wall
    // base (the last microhomology base at m = 2) past the cluster to GENEB's first confirmed
    // base (GENEB 12, or 8), so `hi - lo` is that offset plus 1 - m.
    for ((label, sample, _), far) in samples.iter().zip([12usize, 12, 12, 8, 8]) {
        let (lo, hi) = junction_interval(dir.path(), sample, label);
        assert_eq!(hi - lo, far + 1 - sample.m, "{label}\n{logs}");
    }
}

/// A true recruit across an 8-base untemplated stretch. The wall interval runs from GENEA's last
/// base to GENEB's first, 10 bases (`hi - lo = 9`), wider than a crossing window needs: each wall
/// is confidently placed, so its uncertainty region is narrow, and a recruit reading from deep in
/// GENEA through the stretch crosses GENEA's wall with a window per base it reads past it (8 or
/// more here). Reading 4 bases of GENEB, or only GENEB's first, the four recruits span the
/// interval and are credited and counted. Reading none of GENEB they still cross GENEA's wall
/// (counted, `n_recruit_raw` 4) but do not span: not credited. (Under the whole-interval rule a
/// window had to cover all 10 bases, and the recruits reading 4 bases of GENEB were refused.)
#[test]
fn a_recruit_across_an_untemplated_stretch_is_credited_by_crossing_a_wall() {
    let dir = TempDir::new().unwrap();
    let ins = b"GACCATGA".to_vec();
    // No chance-shared base at either wall: GENEA's genome continues with T, and the base before
    // GENEB is C.
    assert_eq!(
        (between()[0], between()[999], ins[0], ins[7]),
        (b'T', b'C', b'G', b'A')
    );
    let case = |past: usize| {
        let mut s = Sample::new(0);
        s.ins = ins.clone();
        s.recruit_past = past;
        (format!("ins8_past{past}"), s, Vec::new())
    };
    let samples = [case(4), case(1), case(0)];
    let (got, logs) = outcomes(dir.path(), &samples);
    let want = vec![
        ("ins8_past4".to_string(), passes_with_its_recruits()),
        ("ins8_past1".to_string(), passes_with_its_recruits()),
        ("ins8_past0".to_string(), outcome("lowfrag", 0, 4)),
    ];
    assert_eq!(
        format!("{got:?}"),
        format!("{want:?}"),
        "(sample, outcome)\n{logs}"
    );
    for (label, sample, _) in &samples {
        let (lo, hi) = junction_interval(dir.path(), sample, label);
        assert_eq!(hi - lo, 9, "{label}\n{logs}");
    }
}

/// F1-2 (audit 7 fix review), closed by the indel readings (`kmer_wall` module doc, step 5). A
/// homozygous germline insertion of `L` bases in a gene beside a clean junction, with `g` of that
/// gene's own bases between it and the junction, carried by the fusion allele and by 70 wild-type
/// reads of that gene's locus (GENEB's upstream flank into GENEB, or GENEA into its downstream
/// flank). The gene's run starts past the insertion, and its wall walk toward the junction, its
/// look-ahead ending at the partner, refuses the shift the insertion needs (the window is mostly
/// inserted bases), so its wall stays past the insertion. Its region used to be that wall's two
/// bases: every carrier holds the `g + L` novel windows holding an inserted base (a C-table block
/// once `g + L >= 8`, `--second-pass-min-block`) and `g + L - 1` of them cover that region with a
/// base either side, so each was counted by the flood cap (not credited: they do not span),
/// 70 + 4 > 50, and the junction's four real recruits were discarded (lowfrag, `n_recruited` 0,
/// `n_recruit_raw` 74). The reading the walk refused (the gene with the insertion, its inserted
/// bases neither gene's) claims the `g` bases and is admitted, so the region reaches the
/// junction and a crossing window must hold the partner's base: no carrier spells one. PASS on
/// the four recruits, `n_recruit_raw` 4. Each case also runs without carriers (PASS, raw 4,
/// before and after). The inserted bases differ from what the gene's two diagonals predict there
/// (a chance match would let the walk take the shift itself).
#[test]
fn a_germline_insertion_beside_the_junction_does_not_trip_the_flood_cap() {
    let dir = TempDir::new().unwrap();
    let case = |ins: Ins, n: usize| {
        let mut s = Sample::new(0);
        s.gins = vec![ins];
        match ins {
            Ins::A(..) => s.n_locus_a = n,
            Ins::B(..) => s.n_locus = n,
        }
        (format!("{ins:?}_carriers{n}"), s, Vec::new())
    };
    let inss = [Ins::B(6, b"ACG"), Ins::B(4, b"AGCTG"), Ins::A(6, b"TGA")];
    let samples: Vec<_> = inss
        .iter()
        .flat_map(|&i| [case(i, 70), case(i, 0)])
        .collect();
    let (got, logs) = outcomes(dir.path(), &samples);
    let want: Vec<_> = samples
        .iter()
        .map(|(label, _, _)| (label.clone(), passes_with_its_recruits()))
        .collect();
    assert_eq!(
        format!("{got:?}"),
        format!("{want:?}"),
        "(sample, outcome)\n{logs}"
    );
}

/// The residual of F1-2, documented (FUSION_FILTER.md, "A germline insertion near the junction")
/// and pinned. With 3 or fewer gene bases between the insertion and the junction no reading can
/// claim them (one mismatch is outweighed only by four matches after it), and an insertion longer
/// than `DIAG_SLOP` (8) has no diagonal the walk scores: the region stays past the insertion and
/// the 70 carriers still trip the cap, before and after: GENEB `i:3:TTGCA` (5 bases, 3 in: a
/// block of 8), lowfrag with raw 70 (the four recruits, reading only 2 of GENEB's bases past the
/// insertion, hold too few crossing windows to be counted), and `i:6:ACGTTGCAT` (9 bases),
/// lowfrag with raw 74.
#[test]
fn a_germline_insertion_within_three_bases_of_the_junction_is_the_documented_residual() {
    let dir = TempDir::new().unwrap();
    let case = |ins: Ins| {
        let mut s = Sample::new(0);
        s.gins = vec![ins];
        s.n_locus = 70;
        (format!("{ins:?}_carriers70"), s, Vec::new())
    };
    let samples = [case(Ins::B(3, b"TTGCA")), case(Ins::B(6, b"ACGTTGCAT"))];
    let (got, logs) = outcomes(dir.path(), &samples);
    let want: Vec<_> = samples
        .iter()
        .zip([70, 74])
        .map(|((label, _, _), raw)| (label.clone(), outcome("lowfrag", 0, raw)))
        .collect();
    assert_eq!(
        format!("{got:?}"),
        format!("{want:?}"),
        "(sample, outcome)\n{logs}"
    );
}

/// The design's cost (R1 of the indel-reading design): a reading admitted by chance widens its
/// wall's region, and a true recruit that crosses only that wall loses a window per base of the
/// widening. GENEB `i:4:TTGCA` here: GENEA's downstream flank spells `CTTGC`, five of the
/// stretch's bases, on the diagonal two bases on, so "GENEA with a 2-base insertion, then its
/// flank" is a reading of GENEA's wall walk that claims them (+2.56 nats against the walk's
/// 0) and is admitted. GENEA's region then runs 8 bases into the stretch; the four recruits,
/// reading 10 bases of the GENEB allele past the junction, crossed GENEA's wall with 10 windows
/// and now with 2, and GENEB's region (its own insertion reading) is too wide for them to cross.
/// Before: the carriers flooded the cap (lowfrag, raw 74) and without them the call PASSed on its
/// four recruits; now neither the carriers nor the recruits carry the junction (lowfrag, raw 0,
/// with or without carriers). The run's `indel readings` log line counts every widened wall.
#[test]
fn a_chance_reading_beside_an_insertion_costs_the_recruits_that_cross_only_its_wall() {
    let dir = TempDir::new().unwrap();
    let case = |n: usize| {
        let mut s = Sample::new(0);
        s.gins = vec![Ins::B(4, b"TTGCA")];
        s.n_locus = n;
        (format!("B4_TTGCA_carriers{n}"), s, Vec::new())
    };
    let samples = [case(70), case(0)];
    let (got, logs) = outcomes(dir.path(), &samples);
    let want = vec![
        ("B4_TTGCA_carriers70".to_string(), outcome("lowfrag", 0, 0)),
        ("B4_TTGCA_carriers0".to_string(), outcome("lowfrag", 0, 0)),
    ];
    assert_eq!(
        format!("{got:?}"),
        format!("{want:?}"),
        "(sample, outcome)\n{logs}"
    );
}
