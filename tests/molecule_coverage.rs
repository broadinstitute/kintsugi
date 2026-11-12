//! Assembly coverage counts OBSERVATIONS, not reads (C6-010).
//!
//! An observation is one molecule read from one of its two ends. Copies of one read (an
//! unflagged duplicate, a same-UMI family member, an untagged copy at the same footprint, the
//! other duplex strand's read of the same end) are ONE observation. The two mates of one fragment
//! read the molecule from its two ends: they are two sequencing reads of the same bases, and they
//! are TWO observations, overlapping or not.
//!
//! A GENEA::GENEB fusion rests on three molecules whose GENEB parts are 24, 25 and 60 bases.
//! Only one molecule reaches far into GENEB. Read once, it leaves a 3-k-mer GENEB arm in the
//! assembled core (k-mers carried twice) and the contig is `shortarm`. The k-mer coverage the walk
//! reads used to count READS, so an unflagged copy of that one read lifted its private k-mers to
//! coverage 2, extended the arm past the floor and turned the contig `PASS`, while every molecule
//! count stayed at 3. Copies now collapse, so the verdict cannot depend on whether a duplicate was
//! flagged. A fragment read from both ends still carries its overlap twice, as it always did.
//!
//! Tagged reads collapse only when they also start within `DUP_WINDOW` at the same molecule end:
//! two fragments that share a UMI but start elsewhere are two observations (a UMI collision).
//!
//! The control is the same arm carried by TWO molecules: that is what coverage 2 is for, and the
//! contig must pass.

#[allow(dead_code)]
mod common;

use common::{assert_kintsugi_success, run_kintsugi};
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

fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            _ => b'A',
        })
        .collect()
}

struct Genome {
    gene_a: Vec<u8>,
    gene_b: Vec<u8>,
    index: PathBuf,
    filter: PathBuf,
}

/// chr1 = lead, GENEA (300 bp), spacer, GENEB (300 bp), tail; the index and the reference k-mer
/// filter built from it once, shared by every variant.
fn genome(dir: &Path) -> Genome {
    let lead = gen_seq(31, 100);
    let gene_a = gen_seq(33, 300);
    let mid = gen_seq(35, 200);
    let gene_b = gen_seq(37, 300);
    let tail = gen_seq(39, 100);
    let seq = [&lead[..], &gene_a, &mid, &gene_b, &tail].concat();
    let len = seq.len();
    let fa = dir.join("ref.fa");
    std::fs::write(&fa, format!(">chr1\n{}\n", String::from_utf8(seq).unwrap())).unwrap();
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
    let filter = dir.join("ref.duckdb");
    assert_kintsugi_success(&[
        "build-reference-kmers",
        "--fasta",
        fa.to_str().unwrap(),
        "--output",
        filter.to_str().unwrap(),
        "--bits-per-kmer",
        "16",
    ]);
    Genome {
        gene_a,
        gene_b,
        index,
        filter,
    }
}

/// One BAM record, unaligned and stored as sequenced. `mate` 0 = unpaired, 1/2 = first/last of
/// a pair (the other mate unaligned too).
struct Rec {
    name: String,
    seq: Vec<u8>,
    umi: Option<&'static str>,
    mate: u8,
}

/// The fusion molecule's bases: GENEA's `al` bases up to its offset 200, then GENEB's `bl` bases
/// from its offset 100.
fn fusion(g: &Genome, al: usize, bl: usize) -> Vec<u8> {
    [&g.gene_a[200 - al..200], &g.gene_b[100..100 + bl]].concat()
}

/// The three molecules every variant starts from: GENEB parts 24, 25 and 60.
fn base(g: &Genome, tagged: bool) -> Vec<Rec> {
    [
        (90usize, 24usize, "AACGT+CCATG"),
        (100, 25, "CAGTA+GGTCA"),
        (85, 60, "GTACC+TTGAC"),
    ]
    .iter()
    .enumerate()
    .map(|(m, &(al, bl, umi))| Rec {
        name: format!("mol{m}"),
        seq: fusion(g, al, bl),
        umi: tagged.then_some(umi),
        mate: 0,
    })
    .collect()
}

/// Runs `fusions` (default contig gates) on `recs`; returns the GENEA::GENEB calls TSV row and
/// the header of its junction contig.
fn run(dir: &Path, g: &Genome, tag: &str, recs: &[Rec]) -> (String, String) {
    use rust_htslib::bam;
    let mut header = bam::Header::new();
    let mut sq = bam::header::HeaderRecord::new(b"SQ");
    sq.push_tag(b"SN", "chr1");
    sq.push_tag(b"LN", 1000i64);
    header.push_record(&sq);
    let bam_path = dir.join(format!("{tag}.bam"));
    {
        let mut w = bam::Writer::from_path(&bam_path, &header, bam::Format::Bam).unwrap();
        for r in recs {
            let mut rec = bam::record::Record::new();
            rec.set(r.name.as_bytes(), None, &r.seq, &vec![30u8; r.seq.len()]);
            rec.set_tid(-1);
            rec.set_pos(-1);
            rec.set_mtid(-1);
            rec.set_mpos(-1);
            rec.set_flags(match r.mate {
                0 => 0x4,
                1 => 0x1 | 0x4 | 0x8 | 0x40,
                _ => 0x1 | 0x4 | 0x8 | 0x80,
            });
            if let Some(u) = r.umi {
                rec.push_aux(b"RX", bam::record::Aux::String(u)).unwrap();
            }
            w.write(&rec).unwrap();
        }
    }
    let tsv = dir.join(format!("{tag}.calls.tsv"));
    let contigs = dir.join(format!("{tag}.contigs.fa"));
    let out = run_kintsugi(&[
        "fusions",
        "--bam",
        bam_path.to_str().unwrap(),
        "--index",
        g.index.to_str().unwrap(),
        "--reference-kmers",
        g.filter.to_str().unwrap(),
        "--sample-id",
        "S1",
        "--output",
        dir.join(format!("{tag}.parquet")).to_str().unwrap(),
        "--tsv-output",
        tsv.to_str().unwrap(),
        "--fusion-contigs-output",
        contigs.to_str().unwrap(),
        "--min-supporting-fragments",
        "1",
        "--min-kmer-hits",
        "1",
        // Not a breakend test.
        "--breakends",
        "false",
        "--breakend-names",
        "false",
    ]);
    assert!(
        out.status.success(),
        "{tag}: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    let row = std::fs::read_to_string(&tsv)
        .unwrap()
        .lines()
        .find(|l| l.contains("GENEA\tGENEB"))
        .unwrap_or_else(|| panic!("{tag}: no GENEA::GENEB call"))
        .to_string();
    let hdr = std::fs::read_to_string(&contigs)
        .unwrap()
        .lines()
        .find(|l| l.contains("GENEA::GENEB") && l.contains("role=junction"))
        .unwrap_or_else(|| panic!("{tag}: no junction contig; call row:\n{row}"))
        .to_string();
    (row, hdr)
}

fn field<'a>(hdr: &'a str, key: &str) -> &'a str {
    hdr.split(' ')
        .find_map(|t| t.strip_prefix(&format!("{key}=")))
        .unwrap_or_else(|| panic!("no {key}= in {hdr}"))
}

/// What one run says about the junction: contig verdict, length, junction offset, GENEB arm run,
/// weakest k-mer coverage, footprints, UMIs, and whether the call passed.
fn summary(row: &str, hdr: &str) -> String {
    format!(
        "contig_filter={} len={} junction={} run_b={} min_kmer_cov={} n_footprints={} n_umis={} \
         call_pass={}",
        field(hdr, "contig_filter"),
        field(hdr, "len"),
        field(hdr, "junction"),
        field(hdr, "run_b"),
        field(hdr, "min_kmer_cov"),
        field(hdr, "n_footprints"),
        field(hdr, "n_umis"),
        row.contains("\tPASS\t")
    )
}

/// One tagged record of the long molecule.
fn long(name: &str, seq: Vec<u8>, umi: &'static str, mate: u8) -> Rec {
    Rec {
        name: name.into(),
        seq,
        umi: Some(umi),
        mate,
    }
}

/// Every encoding of the one long molecule judges by its observations. Copies of a read add
/// nothing: `shortarm`, a 3-k-mer GENEB arm, three molecules, as the base. A fragment read from
/// both ends carries its overlap on two observations, so its arm is what per-read counting gave
/// it. Two fragments that share a UMI but start 50 bases apart are two observations. The control
/// (the arm on two molecules) passes.
#[test]
fn copies_of_one_read_collapse_and_a_fragment_read_from_both_ends_counts_twice() {
    let dir = TempDir::new().unwrap();
    let g = genome(dir.path());
    const UMI: &str = "GTACC+TTGAC";
    // The same duplex UMI with its halves the other way round: the other strand's family.
    const UMI_SWAPPED: &str = "TTGAC+GTACC";
    // The long molecule: 145 bases, 85 of GENEA then 60 of GENEB.
    let frag = fusion(&g, 85, 60);
    // Its two mates, each reaching all 60 GENEB bases: R1 is the whole fragment, R2 reads 120
    // bases back from the other end.
    let r1 = frag.clone();
    let r2 = revcomp(&frag[25..]);
    // The two molecules that do not reach far into GENEB.
    let short = |tagged: bool| -> Vec<Rec> {
        let mut b = base(&g, tagged);
        b.pop();
        b
    };

    // An unflagged exact copy of the long read, same UMI, another read name.
    let mut copy = base(&g, true);
    copy.push(long("mol2copy", frag.clone(), UMI, 0));
    // The same copy with no UMI anywhere: the footprint (same ends) is the identity.
    let mut untagged = base(&g, false);
    untagged.push(Rec {
        name: "mol2copy".into(),
        seq: frag.clone(),
        umi: None,
        mate: 0,
    });
    // A copy of the same tag starting 2 bases further in: within DUP_WINDOW, the same start.
    let mut near_copy = base(&g, true);
    near_copy.push(long("mol2near", fusion(&g, 83, 60), UMI, 0));
    // The other duplex strand's read of the SAME end (its R2), under the swapped UMI.
    let mut duplex_same_end = short(true);
    duplex_same_end.push(long("mol2top", r1.clone(), UMI, 1));
    duplex_same_end.push(long("mol2bot", r1.clone(), UMI_SWAPPED, 2));

    // The long molecule as a 145-bp fragment read from both ends, R1 and R2 overlapping across
    // the whole GENEB part.
    let pair = || {
        let mut v = short(true);
        v.push(long("mol2", r1.clone(), UMI, 1));
        v.push(long("mol2", r2.clone(), UMI, 2));
        v
    };
    let overlap = pair();
    // The same pair plus an unflagged copy of R1: the copy adds nothing.
    let mut overlap_copy = pair();
    overlap_copy.push(long("mol2copy", r1.clone(), UMI, 0));
    // A 2x120 pair over the same fragment, overlapping across 95 bases (35 of them GENEB).
    let mut overlap35 = short(true);
    overlap35.push(long("mol2", frag[..120].to_vec(), UMI, 1));
    overlap35.push(long("mol2", revcomp(&frag[25..]), UMI, 2));
    // A fully overlapping pair: the reads run 15 bases past the 145-bp insert into adapter, so
    // after read-through clipping both mates cover exactly the same bases.
    let mut full_overlap = short(true);
    let adapter_1 = b"AGATCGGAAGAGCACACGTC";
    let adapter_2 = b"AGATCGGAAGAGCGTCGTGT";
    full_overlap.push(long("mol2", [&frag[..], &adapter_1[..15]].concat(), UMI, 1));
    full_overlap.push(long(
        "mol2",
        [&revcomp(&frag)[..], &adapter_2[..15]].concat(),
        UMI,
        2,
    ));
    // A split family: one UMI over two read names, each the same pair. One observation per end.
    let mut split = short(true);
    for name in ["mol2a", "mol2b"] {
        split.push(long(name, r1.clone(), UMI, 1));
        split.push(long(name, r2.clone(), UMI, 2));
    }
    // Duplex: both strands' families, each read from both ends. Top R1 and bottom R2 read the
    // same end; top R2 and bottom R1 the other.
    let mut duplex = short(true);
    duplex.push(long("mol2top", r1.clone(), UMI, 1));
    duplex.push(long("mol2top", r2.clone(), UMI, 2));
    duplex.push(long("mol2bot", r2.clone(), UMI_SWAPPED, 1));
    duplex.push(long("mol2bot", r1.clone(), UMI_SWAPPED, 2));
    // A UMI collision: another fragment with the long molecule's UMI, starting 50 bases earlier
    // in GENEA and covering the same 60 GENEB bases.
    let mut collision = base(&g, true);
    collision.push(long("mol2far", fusion(&g, 35, 60), UMI, 0));
    // Control: a fourth, independent molecule carries the same 60 GENEB bases. Two molecules
    // vouch for the arm.
    let mut two = base(&g, true);
    two.push(Rec {
        name: "mol3".into(),
        seq: fusion(&g, 70, 60),
        umi: Some("TTGCA+GACTA"),
        mate: 0,
    });

    let shortarm = "contig_filter=shortarm len=115 junction=90 run_b=3 min_kmer_cov=2 \
                    n_footprints=3 n_umis=3 call_pass=false";
    let pass = "contig_filter=PASS len=150 junction=90 run_b=38 min_kmer_cov=2 n_footprints=3 \
                n_umis=3 call_pass=true";
    let cases = [
        ("base", base(&g, true), shortarm.to_string()),
        ("copy", copy, shortarm.to_string()),
        (
            "untagged",
            untagged,
            shortarm.replace("n_umis=3", "n_umis=NA"),
        ),
        ("near_copy", near_copy, shortarm.to_string()),
        ("duplex_same_end", duplex_same_end, shortarm.to_string()),
        ("overlap", overlap, pass.to_string()),
        ("overlap_copy", overlap_copy, pass.to_string()),
        (
            "overlap35",
            overlap35,
            pass.replace("len=150", "len=125")
                .replace("run_b=38", "run_b=13"),
        ),
        ("full_overlap", full_overlap, pass.to_string()),
        ("split", split, pass.to_string()),
        ("duplex", duplex, pass.to_string()),
        (
            "collision",
            collision,
            pass.replace("n_footprints=3", "n_footprints=4"),
        ),
        (
            "two",
            two,
            pass.replace("n_footprints=3", "n_footprints=4")
                .replace("n_umis=3", "n_umis=4"),
        ),
    ];
    let mut want = String::new();
    let mut got = String::new();
    for (tag, recs, expect) in cases {
        let (row, hdr) = run(dir.path(), &g, tag, &recs);
        want.push_str(&format!("{tag}: {expect}\n"));
        got.push_str(&format!("{tag}: {}\n", summary(&row, &hdr)));
    }
    assert_eq!(
        got, want,
        "a copy of a read must not move its contig; a fragment's two ends are two observations"
    );
}
