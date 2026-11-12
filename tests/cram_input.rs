//! Audit 6 C6-029: CRAM input is decoded with the run's own `--reference`, at every place a
//! command reads it, and a CRAM the run could not decode that way is refused before any work.
//!
//! A CRAM stores most bases as differences from a reference, so whoever decodes it supplies one.
//! When a reader does not, htslib looks one up by itself: `REF_PATH` / `REF_CACHE`, the `@SQ UR:`
//! field, and by default a network service keyed by the contig's `M5`. Bases from a file nobody
//! named are not evidence. These fixtures write the CRAM against a copy of the FASTA that is then
//! deleted (so its `UR:` leads nowhere) and run with the lookup directories empty, so a run only
//! succeeds by decoding with the reference it was given. Synthetic sequence throughout.
#[allow(dead_code)]
mod common;
use rust_htslib::bam;
use std::path::{Path, PathBuf};
use tempfile::TempDir;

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

/// Write `contigs` as a FASTA with its `.fai` (one line per sequence).
fn write_fasta(path: &Path, contigs: &[(&str, &str)]) {
    let mut body = String::new();
    let mut fai = String::new();
    for (name, seq) in contigs {
        let hdr = format!(">{name}\n");
        let offset = body.len() + hdr.len();
        body.push_str(&hdr);
        body.push_str(seq);
        body.push('\n');
        fai.push_str(&format!(
            "{name}\t{}\t{offset}\t{}\t{}\n",
            seq.len(),
            seq.len(),
            seq.len() + 1
        ));
    }
    std::fs::write(path, body).unwrap();
    std::fs::write(format!("{}.fai", path.display()), fai).unwrap();
}

/// The genotype fixture (the same shape as the integration suite's reference-tier test): a
/// junction between two regions of chr1, its novel run and junction-calls row, and a follow-up
/// sample whose reads are ALIGNED (so a CRAM of them is reference-compressed): three junction
/// fragments, a gap-straddler and a wild-type pair.
struct Genotype {
    dir: TempDir,
    fasta: PathBuf,
    novel: PathBuf,
    junctions: PathBuf,
    bam: PathBuf,
}

fn genotype_fixture() -> Genotype {
    let dir = TempDir::new().unwrap();
    let genome = format!(
        "{}{}{}{}{}",
        gen_seq(61, 100),
        gen_seq(62, 600),
        gen_seq(63, 200),
        gen_seq(64, 600),
        gen_seq(65, 100)
    );
    let (bp_a, bp_b) = (700usize, 900usize);
    let fasta = dir.path().join("ref.fa");
    write_fasta(&fasta, &[("chr1", &genome)]);
    let junction_run = format!("{}{}", &genome[bp_a - 20..bp_a], &genome[bp_b..bp_b + 20]);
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

    // (name, bases, flags, aligned start, matched bases then soft-clipped)
    let junction_read = format!("{}{}", &genome[bp_a - 40..bp_a], &genome[bp_b..bp_b + 40]);
    const R1: u16 = 0x1 | 0x40;
    const R2: u16 = 0x1 | 0x80;
    let mut reads: Vec<(String, String, u16, i64, u32)> = Vec::new();
    for i in 0..3 {
        reads.push((
            format!("jx{i}"),
            junction_read.clone(),
            R1,
            (bp_a - 40) as i64,
            40,
        ));
        reads.push((
            format!("jx{i}"),
            genome[bp_b + 10..bp_b + 110].to_string(),
            R2,
            (bp_b + 10) as i64,
            100,
        ));
    }
    reads.push((
        "straddle".into(),
        genome[bp_a - 120..bp_a - 20].to_string(),
        R1,
        (bp_a - 120) as i64,
        100,
    ));
    reads.push((
        "straddle".into(),
        genome[bp_b + 20..bp_b + 120].to_string(),
        R2,
        (bp_b + 20) as i64,
        100,
    ));
    reads.push((
        "wildtype".into(),
        genome[bp_a - 300..bp_a - 200].to_string(),
        R1,
        (bp_a - 300) as i64,
        100,
    ));
    reads.push((
        "wildtype".into(),
        genome[bp_a - 180..bp_a - 80].to_string(),
        R2,
        (bp_a - 180) as i64,
        100,
    ));
    reads.sort_by_key(|r| r.3);
    let bam_path = dir.path().join("followup.bam");
    {
        use bam::record::{Cigar, CigarString};
        let mut header = bam::Header::new();
        let mut sq = bam::header::HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "chr1");
        sq.push_tag(b"LN", genome.len() as i64);
        header.push_record(&sq);
        let mut w = bam::Writer::from_path(&bam_path, &header, bam::Format::Bam).unwrap();
        for (name, seq, flags, pos, matched) in &reads {
            let mut cigar = vec![Cigar::Match(*matched)];
            if (*matched as usize) < seq.len() {
                cigar.push(Cigar::SoftClip((seq.len() - *matched as usize) as u32));
            }
            let mut rec = bam::Record::new();
            rec.set(
                name.as_bytes(),
                Some(&CigarString(cigar)),
                seq.as_bytes(),
                &vec![30u8; seq.len()],
            );
            rec.set_tid(0);
            rec.set_pos(*pos);
            rec.set_mapq(60);
            rec.set_mtid(-1);
            rec.set_mpos(-1);
            rec.set_flags(*flags);
            w.write(&rec).unwrap();
        }
    }
    Genotype {
        dir,
        fasta,
        novel,
        junctions,
        bam: bam_path,
    }
}

/// `genotype` on `input` (with `--reference` when `reference` is set), writing `<tag>.tsv`.
fn genotype(
    fx: &Genotype,
    input: &Path,
    reference: bool,
    tag: &str,
) -> (std::process::Output, PathBuf) {
    let out = fx.dir.path().join(format!("{tag}.tsv"));
    let mut args = vec![
        "genotype".to_string(),
        "--novel".into(),
        fx.novel.to_str().unwrap().into(),
        "--junctions".into(),
        fx.junctions.to_str().unwrap().into(),
        "--bam".into(),
        input.to_str().unwrap().into(),
        "--sample-id".into(),
        "S1".into(),
        "--output".into(),
        out.to_str().unwrap().into(),
    ];
    if reference {
        args.extend([
            "--reference".to_string(),
            fx.fasta.to_str().unwrap().into(),
            // Keep the two arms of the 1.6 kb genome apart (see the integration suite's test).
            "--arm-window".into(),
            "120".into(),
        ]);
    }
    let env = common::no_reference_lookup_env(fx.dir.path());
    let o = common::run_kintsugi_env(&args.iter().map(String::as_str).collect::<Vec<_>>(), &env);
    (o, out)
}

fn stderr(o: &std::process::Output) -> String {
    String::from_utf8_lossy(&o.stderr).into_owned()
}

/// The rows and the scan line of a genotype TSV: everything but the provenance comments, which
/// name the input file.
fn genotype_rows(path: &Path) -> Vec<String> {
    std::fs::read_to_string(path)
        .unwrap()
        .lines()
        .filter(|l| !l.starts_with('#') || l.starts_with("# scanned:"))
        .map(str::to_string)
        .collect()
}

/// `genotype --bam <cram> --reference` decodes the CRAM with that reference: the same rows as the
/// BAM of the same records, the junction detected.
#[test]
fn genotype_reads_a_cram_with_the_runs_reference_as_it_reads_the_bam() {
    let fx = genotype_fixture();
    let cram = fx.dir.path().join("followup.cram");
    common::bam_to_cram_with_an_unfindable_reference(&fx.bam, &fx.fasta, &cram);
    let (o, bam_tsv) = genotype(&fx, &fx.bam, true, "bam");
    assert!(o.status.success(), "BAM run: {}", stderr(&o));
    let (o, cram_tsv) = genotype(&fx, &cram, true, "cram");
    assert!(o.status.success(), "CRAM run: {}", stderr(&o));
    let rows = genotype_rows(&bam_tsv);
    assert_eq!(genotype_rows(&cram_tsv), rows);
    assert!(
        rows.iter()
            .any(|l| l.contains("GENEA::GENEB") && l.contains("\tdetected\t")),
        "{rows:?}"
    );
}

/// `genotype` refuses a CRAM without `--reference` at startup, saying why, and writes nothing.
#[test]
fn genotype_refuses_a_cram_without_a_reference_up_front() {
    let fx = genotype_fixture();
    let cram = fx.dir.path().join("followup.cram");
    common::bam_to_cram_with_an_unfindable_reference(&fx.bam, &fx.fasta, &cram);
    let (o, tsv) = genotype(&fx, &cram, false, "noref");
    let err = stderr(&o);
    assert!(!o.status.success(), "must be refused:\n{err}");
    assert!(
        err.contains("is CRAM") && err.contains("--reference"),
        "the refusal says why:\n{err}"
    );
    assert!(!tsv.exists(), "nothing written");
}

/// A CRAM whose header names a contig `--reference` lacks is refused before any work: htslib
/// would look that contig up by itself (by `M5`, possibly over the network) when it decoded a
/// record on it. The refusal names the contig.
#[test]
fn fusions_refuses_a_cram_naming_a_contig_the_reference_lacks() {
    let dir = TempDir::new().unwrap();
    let chr1 = gen_seq(71, 2_000);
    let chr2 = gen_seq(73, 1_500);
    let full = dir.path().join("full.fa");
    write_fasta(&full, &[("chr1", &chr1), ("chr2", &chr2)]);
    let part = dir.path().join("chr1_only.fa");
    write_fasta(&part, &[("chr1", &chr1)]);
    let bam_path = dir.path().join("r.bam");
    {
        use bam::record::{Cigar, CigarString};
        let mut header = bam::Header::new();
        for (n, l) in [("chr1", chr1.len()), ("chr2", chr2.len())] {
            let mut sq = bam::header::HeaderRecord::new(b"SQ");
            sq.push_tag(b"SN", n);
            sq.push_tag(b"LN", l as i64);
            header.push_record(&sq);
        }
        let mut w = bam::Writer::from_path(&bam_path, &header, bam::Format::Bam).unwrap();
        for (tid, seq) in [(0i32, &chr1), (1, &chr2)] {
            let mut rec = bam::Record::new();
            rec.set(
                b"r",
                Some(&CigarString(vec![Cigar::Match(100)])),
                &seq.as_bytes()[200..300],
                &[30u8; 100],
            );
            rec.set_tid(tid);
            rec.set_pos(200);
            rec.set_mtid(-1);
            rec.set_mpos(-1);
            w.write(&rec).unwrap();
        }
    }
    let cram = dir.path().join("r.cram");
    common::bam_to_cram_with_an_unfindable_reference(&bam_path, &full, &cram);
    let args = common::fusions_args(&[
        "--bam",
        cram.to_str().unwrap(),
        "--reference",
        part.to_str().unwrap(),
        "--index",
        dir.path().join("missing.duckdb").to_str().unwrap(),
        "--sample-id",
        "S1",
        "--output",
        dir.path().join("f.parquet").to_str().unwrap(),
    ]);
    let env = common::no_reference_lookup_env(dir.path());
    let o = common::run_kintsugi_env(&args.iter().map(String::as_str).collect::<Vec<_>>(), &env);
    let err = stderr(&o);
    assert!(!o.status.success(), "must be refused:\n{err}");
    assert!(
        err.contains("chr2") && err.contains("--reference"),
        "the refusal names the contig:\n{err}"
    );
    assert!(
        !err.contains("loading fusion k-mer index"),
        "refused before the index:\n{err}"
    );
}
