//! A bridge arm's support is the molecules that carry the junction it reports (audit 7 C7-007).
//!
//! *Change after v0.1.27:* an arm's molecule count (the detection floor, the chaining floor, the
//! per-gene cap's rank, `KS_NSPAN`, `bridge_molecules`) was taken over every molecule of its
//! straddle cluster, while the junction it reports is the modal wall of those molecules (ties to
//! the smaller coordinate), checked only by 10% of reads sitting at it. Two junction families that
//! share a genome-novel stretch (a germline variant in the first foreign bases, a shared insert)
//! co-cluster, and every gate read the pooled count: two molecules at one wall and two at another,
//! or four molecules at four walls, made a bridged call that neither family could alone.
//!
//! Synthetic genome (the `call_rows.rs` bridge genome): GENEA (chr1) -> S (chr2) -> GENEB (chr1),
//! with no read reaching from one gene to the other, so only breakend chaining can call it. The
//! GENEB arm is eight molecules at one wall throughout; the GENEA arm varies by case.

#[allow(dead_code)]
mod common;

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

fn sub(b: u8) -> u8 {
    match b {
        b'A' => b'G',
        b'G' => b'T',
        b'T' => b'C',
        _ => b'A',
    }
}

const GENE_LEN: usize = 3_000;
const GAP: usize = 4_000;
const S_LEN: usize = 600;
const S_AT: usize = 5_000;

/// No microhomology at `w`: the six gene bases after the wall differ from the foreign's first six.
fn clean_wall(gene: &[u8], foreign: &[u8], w: usize) -> bool {
    (0..6).all(|i| gene[w + i] != foreign[i])
}

/// The clean wall nearest `target`, searching outward.
fn nearest_clean_wall(gene: &[u8], foreign: &[u8], target: usize) -> usize {
    for d in 0..6 {
        for w in [target - d, target + d] {
            if clean_wall(gene, foreign, w) {
                return w;
            }
        }
    }
    panic!("no clean wall near {target}");
}

fn wall_before(gene: &[u8], foreign: &[u8], range: std::ops::Range<usize>) -> usize {
    let n = foreign.len();
    range
        .clone()
        .find(|&b| (1..=6).all(|i| gene[b - i] != foreign[n - i]))
        .unwrap()
}

struct Fx {
    _dir: TempDir,
    dir: PathBuf,
    index: PathBuf,
    fasta: PathBuf,
    filter: PathBuf,
    positions: PathBuf,
}

struct Genome {
    chr1: Vec<u8>,
    chr2: Vec<u8>,
    ga: Vec<u8>,
    gb: Vec<u8>,
    starts: Vec<usize>,
    s_seg: Vec<u8>,
}

fn genome() -> Genome {
    let genes: Vec<Vec<u8>> = [201u64, 203, 205, 207]
        .iter()
        .map(|&s| gen_seq(s, GENE_LEN))
        .collect();
    let mut chr1 = gen_seq(209, 200);
    let mut starts = Vec::new();
    for (i, g) in genes.iter().enumerate() {
        starts.push(chr1.len());
        chr1.extend_from_slice(g);
        chr1.extend(gen_seq(211 + 2 * i as u64, GAP));
    }
    let chr2 = gen_seq(223, 20_000);
    let s_seg = chr2[S_AT..S_AT + S_LEN].to_vec();
    Genome {
        chr1,
        chr2,
        ga: genes[0].clone(),
        gb: genes[1].clone(),
        starts,
        s_seg,
    }
}

/// The reference, annotation and the three artifacts, built once per test.
fn artifacts(g: &Genome) -> Fx {
    let tmp = TempDir::new().unwrap();
    let dir = tmp.path().to_path_buf();
    let fasta = dir.join("ref.fa");
    {
        let mut body = String::new();
        let mut fai = String::new();
        let mut offset = 0usize;
        for (name, seq) in [("chr1", &g.chr1), ("chr2", &g.chr2)] {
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
    let mut gt = String::new();
    for (i, name) in ["GENEA", "GENEB", "GENEC", "GENED"].iter().enumerate() {
        gt.push_str(&format!(
            "chr1\tt\tgene\t{}\t{}\t.\t+\t.\tgene_name \"{name}\";\n",
            g.starts[i] + 1,
            g.starts[i] + GENE_LEN
        ));
    }
    std::fs::write(&gtf, gt).unwrap();
    let index = dir.join("idx.duckdb");
    common::assert_kintsugi_success(&[
        "build-fusion-index",
        "--gene-annotation",
        gtf.to_str().unwrap(),
        "--fasta",
        fasta.to_str().unwrap(),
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
    let filter = dir.join("ref.duckdb");
    common::assert_kintsugi_success(&[
        "build-reference-kmers",
        "--fasta",
        fasta.to_str().unwrap(),
        "--output",
        filter.to_str().unwrap(),
        "--bits-per-kmer",
        "16",
    ]);
    let positions = dir.join("ref.positions.duckdb");
    common::assert_kintsugi_success(&[
        "build-reference-positions",
        "--fasta",
        fasta.to_str().unwrap(),
        "--output",
        positions.to_str().unwrap(),
        "--sample-mod",
        "1",
    ]);
    Fx {
        _dir: tmp,
        dir,
        index,
        fasta,
        filter,
        positions,
    }
}

/// A GENEA-arm molecule: its wall's shift (bp) from the reference wall, and whether its foreign
/// bases carry the shared non-reference base at S[12] (a variant at the foreign locus). `gene`
/// fixes its read's gene bases (else 40 + 5 per molecule, so no two share a footprint); `mate`
/// gives the fragment a second junction read, its wall that many bp before the reference wall;
/// `copies` adds that many PCR copies of the molecule's read (same tag, same bases, own names).
#[derive(Clone, Copy)]
struct Arm {
    shift: usize,
    variant: bool,
    gene: Option<usize>,
    mate: Option<usize>,
    copies: usize,
}

/// One read to write: (name, umi, bases gene-left, flags, position, gene first, gene bases).
type ReadSpec = (String, String, Vec<u8>, u16, usize, bool, usize);

/// The BAM for one case: the GENEA-arm molecules as given, and eight GENEB-arm molecules at one
/// wall, stored as a split-read aligner writes them (gene part aligned, foreign part soft-clipped).
fn write_case(fx: &Fx, g: &Genome, case: &str, arms: &[Arm]) -> PathBuf {
    use rust_htslib::bam;
    use rust_htslib::bam::record::{Aux, Cigar, CigarString};
    let umis = [
        "AAC", "CAG", "GTA", "TTC", "ACG", "CGT", "GAT", "TGA", "ACT", "CTA", "GCA", "TAG",
    ];
    let a0 = (1_000..1_100)
        .find(|&w| clean_wall(&g.ga, &g.s_seg, w))
        .unwrap();
    let b = wall_before(&g.gb, &g.s_seg, 1_500..1_600);
    let mut reads: Vec<ReadSpec> = Vec::new();
    let wall_at = |shift: usize| {
        if shift == 0 {
            a0
        } else {
            nearest_clean_wall(&g.ga, &g.s_seg, a0 - shift)
        }
    };
    let gene_foreign = |w: usize, gl: usize, variant: bool| {
        let mut f = g.s_seg[..150 - gl].to_vec();
        if variant {
            f[12] = sub(f[12]);
        }
        [&g.ga[w - gl..w], &f[..]].concat()
    };
    for (i, arm) in arms.iter().enumerate() {
        let w = wall_at(arm.shift);
        let gl = arm.gene.unwrap_or(40 + 5 * i);
        let (umi, name) = (format!("{}+CCA", umis[i % umis.len()]), format!("ra{i}"));
        let flags = match (arm.gene, arm.mate) {
            (_, Some(_)) => 0x1 | 0x40 | 0x20,
            (Some(_), None) => 0,
            (None, None) => u16::from(i % 2 == 1) * 0x10,
        };
        let pos = g.starts[0] + w - gl;
        reads.push((
            name.clone(),
            umi.clone(),
            gene_foreign(w, gl, arm.variant),
            flags,
            pos,
            true,
            gl,
        ));
        for c in 0..arm.copies {
            let fwd = gene_foreign(w, gl, arm.variant);
            reads.push((format!("ra{i}c{c}"), umi.clone(), fwd, flags, pos, true, gl));
        }
        if let Some(m) = arm.mate {
            let (w, gl) = (wall_at(m), 70);
            let pos = g.starts[0] + w - gl;
            let fwd = gene_foreign(w, gl, arm.variant);
            reads.push((name, umi, fwd, 0x1 | 0x80 | 0x10, pos, true, gl));
        }
    }
    for i in 0..8usize {
        let gl = 40 + 5 * i;
        let fl = 150 - gl;
        reads.push((
            format!("rb{i}"),
            format!("{}+CCA", umis[i % 8]),
            [&g.s_seg[S_LEN - fl..], &g.gb[b..b + gl]].concat(),
            u16::from(i % 2 == 1) * 0x10,
            g.starts[1] + b,
            false,
            gl,
        ));
    }
    let path = fx.dir.join(format!("{case}.bam"));
    let mut header = bam::Header::new();
    for (name, len) in [("chr1", g.chr1.len()), ("chr2", g.chr2.len())] {
        let mut sq = bam::header::HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", name);
        sq.push_tag(b"LN", len as i64);
        header.push_record(&sq);
    }
    let mut recs = Vec::new();
    for (name, umi, fwd, flags, pos, gene_first, gl) in &reads {
        let fl = (fwd.len() - gl) as u32;
        let cig = if *gene_first {
            vec![Cigar::Match(*gl as u32), Cigar::SoftClip(fl)]
        } else {
            vec![Cigar::SoftClip(fl), Cigar::Match(*gl as u32)]
        };
        let mut rec = bam::Record::new();
        rec.set(
            name.as_bytes(),
            Some(&CigarString(cig)),
            fwd,
            &vec![35u8; fwd.len()],
        );
        rec.set_tid(0);
        rec.set_pos(*pos as i64);
        rec.set_mapq(60);
        rec.set_flags(*flags);
        rec.set_mtid(-1);
        rec.set_mpos(-1);
        rec.push_aux(b"RX", Aux::String(umi)).unwrap();
        recs.push(rec);
    }
    recs.sort_by_key(|r| (r.pos(), r.qname().to_vec()));
    {
        let mut w = bam::Writer::from_path(&path, &header, bam::Format::Bam).unwrap();
        for r in &recs {
            w.write(r).unwrap();
        }
    }
    bam::index::build(&path, None, bam::index::Type::Bai, 1).unwrap();
    path
}

/// Run fusions under the defaults (inputs and outputs only) and return the calls TSV.
fn calls(fx: &Fx, bam: &Path, case: &str) -> String {
    run(fx, bam, case).0
}

/// Run fusions under the defaults and return the calls TSV and the breakends TSV.
fn run(fx: &Fx, bam: &Path, case: &str) -> (String, String) {
    let tsv = fx.dir.join(format!("{case}.calls.tsv"));
    let pq = fx.dir.join(format!("{case}.parquet"));
    let be = fx.dir.join(format!("{case}.breakends.tsv"));
    common::assert_kintsugi_success(&[
        "fusions",
        // stride-1 fixture sidecar, which the identity gate (on by default) refuses: common::PINNED
        "--require-artifact-fingerprints",
        "false",
        "--bam",
        bam.to_str().unwrap(),
        "--index",
        fx.index.to_str().unwrap(),
        "--reference-kmers",
        fx.filter.to_str().unwrap(),
        "--reference-positions",
        fx.positions.to_str().unwrap(),
        "--reference",
        fx.fasta.to_str().unwrap(),
        "--sample-id",
        "S1",
        "--output",
        pq.to_str().unwrap(),
        "--tsv-output",
        tsv.to_str().unwrap(),
        "--fusion-breakends-output",
        be.to_str().unwrap(),
    ]);
    (
        std::fs::read_to_string(&tsv).unwrap(),
        std::fs::read_to_string(&be).unwrap(),
    )
}

/// The GENEA breakend rows of a breakends TSV: (n_fragments, n_molecules) each.
fn genea_rows(breakends: &str) -> Vec<(usize, usize)> {
    let mut lines = breakends.lines();
    let hdr: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let col = |n: &str| hdr.iter().position(|h| *h == n).unwrap();
    let (rt, gene, nf, nm) = (
        col("row_type"),
        col("gene"),
        col("n_fragments"),
        col("n_molecules"),
    );
    lines
        .map(|l| l.split('\t').collect::<Vec<_>>())
        .filter(|c| c[rt] == "breakend" && c[gene] == "GENEA")
        .map(|c| (c[nf].parse().unwrap(), c[nm].parse().unwrap()))
        .collect()
}

/// The PASS GENEA::GENEB bridged call's (supporting_fragments, bridge_molecules), if any.
fn bridge_support(tsv: &str) -> Option<(usize, usize)> {
    let mut lines = tsv.lines();
    let hdr: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let col = |n: &str| hdr.iter().position(|h| *h == n).unwrap();
    let (ga, gb, f, cc) = (
        col("gene_a"),
        col("gene_b"),
        col("filter"),
        col("call_class"),
    );
    let (sr, bm) = (col("supporting_fragments"), col("bridge_molecules"));
    lines
        .map(|l| l.split('\t').collect::<Vec<_>>())
        .find_map(|c| {
            let pair = [c[ga], c[gb]];
            (pair.contains(&"GENEA")
                && pair.contains(&"GENEB")
                && c[f] == "PASS"
                && c[cc] == "bridged")
                .then(|| (c[sr].parse().unwrap(), c[bm].parse().unwrap()))
        })
}

/// Whether the calls TSV holds a PASS GENEA::GENEB call.
fn passes(tsv: &str) -> bool {
    let mut lines = tsv.lines();
    let hdr: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let col = |n: &str| hdr.iter().position(|h| *h == n).unwrap();
    let (ga, gb, f) = (col("gene_a"), col("gene_b"), col("filter"));
    lines.any(|l| {
        let c: Vec<&str> = l.split('\t').collect();
        let pair = [c[ga], c[gb]];
        pair.contains(&"GENEA") && pair.contains(&"GENEB") && c[f] == "PASS"
    })
}

fn at(shift: usize) -> Arm {
    Arm {
        shift,
        variant: true,
        gene: None,
        mate: None,
        copies: 0,
    }
}

/// Four molecules at one wall (with the shared foreign variant) make the bridged call: the
/// control every case below is measured against, and what the fix must keep.
#[test]
fn four_molecules_at_one_wall_make_a_bridge() {
    let g = genome();
    let fx = artifacts(&g);
    let bam = write_case(&fx, &g, "one_wall", &[at(0), at(0), at(0), at(0)]);
    assert!(passes(&calls(&fx, &bam, "one_wall")));
}

/// Two molecules at one wall and two at a wall 20 bp away, sharing the foreign variant: neither
/// junction has more than two molecules, and the pooled four must not make a call.
#[test]
fn two_and_two_molecules_at_two_walls_make_no_bridge() {
    let g = genome();
    let fx = artifacts(&g);
    let bam = write_case(&fx, &g, "split20", &[at(0), at(0), at(20), at(20)]);
    assert!(
        !passes(&calls(&fx, &bam, "split20")),
        "2 + 2 molecules at two walls pooled into one arm"
    );
}

/// Four single-molecule junctions at four walls 20 bp apart: no junction has support.
#[test]
fn four_molecules_at_four_walls_make_no_bridge() {
    let g = genome();
    let fx = artifacts(&g);
    let bam = write_case(&fx, &g, "quad", &[at(0), at(20), at(40), at(60)]);
    assert!(
        !passes(&calls(&fx, &bam, "quad")),
        "four one-molecule junctions pooled into one arm"
    );
}

/// One molecule at one wall and three at a wall 30 bp away: the best-supported junction has three
/// molecules, under the four-molecule floor.
#[test]
fn one_and_three_molecules_at_two_walls_make_no_bridge() {
    let g = genome();
    let fx = artifacts(&g);
    let bam = write_case(&fx, &g, "one_plus3", &[at(0), at(30), at(30), at(30)]);
    assert!(
        !passes(&calls(&fx, &bam, "one_plus3")),
        "1 + 3 molecules at two walls pooled into one arm"
    );
}

/// Six fragments at one wall, six tags, on three read placements; three of them, one per
/// placement, carry a second junction read walled 20 bp away. That read is another wall family's
/// (three molecules: the cluster reports the six-molecule family), and a footprint is the whole
/// fragment's (RPT-5; fix review F5-2), so it still widens its own fragment's footprint here: six
/// footprints, six molecules.
/// (Dropping it, as the first C7-007 fix did, narrowed counted fragments and could raise a count.)
#[test]
fn a_counted_fragments_footprint_is_the_whole_fragment() {
    let g = genome();
    let fx = artifacts(&g);
    let one = |gene: usize, mate: Option<usize>| Arm {
        shift: 0,
        variant: true,
        gene: Some(gene),
        mate,
        copies: 0,
    };
    let mut arms: Vec<Arm> = [60, 65, 70].iter().map(|&gl| one(gl, Some(20))).collect();
    arms.extend([60, 65, 70].iter().map(|&gl| one(gl, None)));
    let bam = write_case(&fx, &g, "mates", &arms);
    let (_, be) = run(&fx, &bam, "mates");
    assert_eq!(genea_rows(&be), [(6, 6)]);
}

/// A wall family `shift` bp from the reference wall: `n` molecules, each read `1 + copies` times.
fn family(shift: usize, n: usize, copies: usize, mate: bool) -> Vec<Arm> {
    (0..n)
        .map(|_| Arm {
            shift,
            variant: true,
            gene: None,
            mate: mate.then_some(shift),
            copies,
        })
        .collect()
}

/// Audit 7 F5-1 (fix review of C7-007): a 4-molecule junction co-clustered with a 2-molecule
/// junction 8 bp away whose reads are PCR copies (3 reads per molecule: 6 reads against 4). Each
/// wall family is its own breakend, so the 4-molecule junction keeps its bridged call whatever
/// the other family's read count, and the 2-molecule family is under the floor on its own.
#[test]
fn a_family_with_fewer_molecules_but_more_reads_takes_nothing_from_the_bridge() {
    let g = genome();
    let fx = artifacts(&g);
    let mut arms = family(0, 4, 0, false);
    arms.extend(family(8, 2, 2, false));
    let bam = write_case(&fx, &g, "t2x3", &arms);
    let (tsv, be) = run(&fx, &bam, "t2x3");
    assert_eq!(bridge_support(&tsv), Some((4, 4)), "{tsv}");
    assert_eq!(genea_rows(&be), [(4, 4)]);
}

/// F5-1's coordinate tie: six molecules at the reference wall, three 8 bp upstream whose two
/// mates both cross the junction (6 reads = 6 reads, the upstream wall the smaller coordinate).
/// The six-molecule family is its own breakend and makes the bridged call.
#[test]
fn a_tie_on_reads_never_hands_a_six_molecule_junction_to_a_three_molecule_one() {
    let g = genome();
    let fx = artifacts(&g);
    let mut arms = family(0, 6, 0, false);
    arms.extend(family(8, 3, 0, true));
    let bam = write_case(&fx, &g, "s6t3", &arms);
    let (tsv, be) = run(&fx, &bam, "s6t3");
    assert_eq!(bridge_support(&tsv).map(|s| s.1), Some(6), "{tsv}");
    assert!(genea_rows(&be).contains(&(6, 6)), "{be}");
}

/// Two real junctions in one cluster, four molecules each, 8 bp apart: the cluster is ONE breakend,
/// its wall family with the most molecules (a tie: more fragments, distinct read names, then the smaller coordinate), and
/// the GENEB arm chains with it. The other junction is not reported (Mark 2026-10-15, option D: one
/// breakend per wall family put more arms into the per-gene cap than it was measured with and cost a
/// truth bridged call; a cluster split into its junctions with a chance model replacing the cap is
/// the v0.1.29 design).
#[test]
fn two_junctions_in_one_cluster_report_one_breakend() {
    let g = genome();
    let fx = artifacts(&g);
    let mut arms = family(0, 4, 0, false);
    arms.extend(family(8, 4, 0, false));
    let bam = write_case(&fx, &g, "s4t4", &arms);
    let (tsv, be) = run(&fx, &bam, "s4t4");
    assert_eq!(bridge_support(&tsv), Some((4, 4)), "{tsv}");
    assert_eq!(genea_rows(&be), [(4, 4)]);
}

/// F5-2: a bridged call's reads are its arms' own: four molecules at the reference wall and two
/// 8 bp away make the call with 4 molecules from 4 reads, not 4 molecules beside 6 reads.
#[test]
fn a_bridged_calls_reads_are_its_own_wall_familys() {
    let g = genome();
    let fx = artifacts(&g);
    let mut arms = family(0, 4, 0, false);
    arms.extend(family(8, 2, 0, false));
    let bam = write_case(&fx, &g, "t2x1", &arms);
    let (tsv, _) = run(&fx, &bam, "t2x1");
    assert_eq!(bridge_support(&tsv), Some((4, 4)), "{tsv}");
}

/// A lone breakend `--vcf-breakends` adds is a judged candidate, not a call: FILTER
/// `lone_breakend`, declared in the header, and absent from a `--vcf-pass-only` file. Its
/// breakends-TSV verdict PASS is structural (placed, at the floor, a consensus wall), and normal
/// samples carry such breakends too, so PASS in the VCF would label background as calls (docs
/// audit A4-10, Mark). Before, they were written FILTER=PASS. The GENEB arm alone (eight
/// molecules, no GENEA arm to chain with) is the lone breakend.
#[test]
fn a_lone_breakend_is_a_judged_candidate_not_a_call() {
    let g = genome();
    let fx = artifacts(&g);
    let bam = write_case(&fx, &g, "lone", &[]);
    let vcf_of = |tag: &str, extra: &[&str]| -> String {
        let vcf = fx.dir.join(format!("{tag}.vcf"));
        let pq = fx.dir.join(format!("{tag}.parquet"));
        let mut args = vec![
            "fusions",
            // stride-1 fixture sidecar, which the identity gate (on by default) refuses
            "--require-artifact-fingerprints",
            "false",
            "--bam",
            bam.to_str().unwrap(),
            "--index",
            fx.index.to_str().unwrap(),
            "--reference-kmers",
            fx.filter.to_str().unwrap(),
            "--reference-positions",
            fx.positions.to_str().unwrap(),
            "--reference",
            fx.fasta.to_str().unwrap(),
            "--sample-id",
            "S1",
            "--output",
            pq.to_str().unwrap(),
            "--vcf-output",
            vcf.to_str().unwrap(),
        ];
        args.extend_from_slice(extra);
        common::assert_kintsugi_success(&args);
        std::fs::read_to_string(&vcf).unwrap()
    };
    let judged = vcf_of("lone_judged", &["--vcf-breakends"]);
    let lone: Vec<&str> = judged
        .lines()
        .filter(|l| !l.starts_with('#') && l.contains("KS_TYPE=breakend;"))
        .collect();
    assert_eq!(
        lone.len(),
        2,
        "the GENEB lone breakend, both ends:\n{judged}"
    );
    for l in &lone {
        assert_eq!(l.split('\t').nth(6), Some("lone_breakend"), "{l}");
    }
    assert!(
        judged
            .lines()
            .any(|l| l.starts_with("##FILTER=<ID=lone_breakend,")),
        "lone_breakend is declared"
    );
    let calls = vcf_of("lone_calls", &["--vcf-breakends", "--vcf-pass-only"]);
    assert!(
        !calls.contains("KS_TYPE=breakend;"),
        "a lone breakend is not a call:\n{calls}"
    );
}

/// The GENEA breakend's reported wall, from a breakends TSV.
fn genea_wall(breakends: &str) -> String {
    let mut lines = breakends.lines();
    let hdr: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let col = |n: &str| hdr.iter().position(|h| *h == n).unwrap();
    let (rt, gene, wall) = (col("row_type"), col("gene"), col("gene_wall_pos"));
    let walls: Vec<String> = lines
        .map(|l| l.split('\t').collect::<Vec<_>>())
        .filter(|c| c[rt] == "breakend" && c[gene] == "GENEA")
        .map(|c| c[wall].to_string())
        .collect();
    assert_eq!(walls.len(), 1, "one GENEA breakend:\n{breakends}");
    walls[0].clone()
}

/// Two wall families tied on molecules (four each) are ranked by fragments, distinct read names,
/// not by records. The family 8 bp upstream has its two mates crossing the junction (8 records,
/// 4 names); the family at the reference wall has one PCR copy per molecule under its own name
/// (8 records, 8 names). By records they tie and the smaller coordinate, the upstream family,
/// won; by names the reference-wall family wins. Before v0.1.30 the breakend's `n_fragments`
/// counted records (both mates of a pair counted twice).
#[test]
fn a_molecule_tie_between_wall_families_goes_to_more_read_names_not_more_records() {
    let g = genome();
    let fx = artifacts(&g);
    let alone = write_case(&fx, &g, "ref_alone", &family(0, 4, 1, false));
    let want = genea_wall(&run(&fx, &alone, "ref_alone").1);
    let mut arms = family(8, 4, 0, true);
    arms.extend(family(0, 4, 1, false));
    let bam = write_case(&fx, &g, "tie_names", &arms);
    let (_, be) = run(&fx, &bam, "tie_names");
    assert_eq!(genea_wall(&be), want, "{be}");
    assert_eq!(genea_rows(&be), [(8, 4)], "{be}");
}
