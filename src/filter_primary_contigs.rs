//! `filter-primary-contigs`: restrict a reference FASTA and a gene annotation to the primary
//! assembly before `build-fusion-index`.
//!
//! Why: `build-fusion-index` reads the annotation and the FASTA through the same contig list. When
//! an assembly carries ALT, FIX, patch or unplaced scaffolds, a gene annotated on both a primary
//! contig and a scaffold becomes two gene rows with distinct gene indices. Cross-gene deduplication
//! keys on the gene index, so the two rows annihilate each other's k-mers. Separately,
//! `--check-genome-uniqueness` counts a scaffold copy as a second genome occurrence, so
//! `--max-genome-copies 1` deletes whatever survived. An ALT haplotype is not an independent locus.
//! A FASTA without scaffolds is not enough: the annotation still carries the scaffold gene rows,
//! so both inputs are filtered.
//!
//! A primary contig is `1`-`22`, `X`, `Y`, `M` or `MT`, with or without a `chr` prefix
//! ([`is_primary_contig`], the same test the index fingerprint's `fasta_primary_contigs_only`
//! uses). Everything else (`*_alt`, `*_fix`, `*_random`, `chrUn_*`, `HLA-*`, `chrEBV`, bare
//! accessioned scaffolds) is dropped.
//!
//! The annotation's chromosome column is chosen by the index builder's own layout functions
//! (`annotation_is_gtf`, `gtf_row_chrom`, `genepred_row_columns`), so this filter and the builder
//! cannot disagree about which genes exist. Header and blank lines are kept; a row the builder
//! would skip for having too few columns is dropped. The output keeps gzip compression when its
//! name ends in `.gz`.
//!
//! The filtered FASTA is written uncompressed, rewrapped at [`FASTA_LINE_BASES`] bases per line,
//! with an exact `.fai` beside it (the byte offsets are only meaningful uncompressed). A kept
//! contig with no bases, a kept name that appears twice, or a FASTA with no primary contig is an
//! error rather than a FASTA and `.fai` that disagree. Every output is written complete or not at
//! all (`out_file`).

use std::collections::BTreeSet;
use std::io::{BufRead, BufReader, Write};
use std::path::Path;

use anyhow::{bail, Context, Result};
use flate2::read::MultiGzDecoder;
use flate2::write::GzEncoder;
use tracing::info;

use crate::build_fusion_index::{annotation_is_gtf, genepred_row_columns, gtf_row_chrom};
use crate::cli::FilterPrimaryContigsArgs;
use crate::out_file::OutFile;

/// Bases per line of the rewritten FASTA.
pub(crate) const FASTA_LINE_BASES: usize = 60;

/// `1`-`22`, `X`, `Y`, `M` or `MT`, optionally prefixed `chr`. Case-sensitive, and a number has
/// no sign or leading zero: `chr01` and `chrx` are not primary contigs.
///
/// The RECIPE's definition (primary contigs WITH the mitochondrion): `filter-primary-contigs`,
/// and through it the FASTA the fusion index and the reference k-mer filter are built over, and
/// the `fasta_primary_contigs_only` fingerprint field (`artifact_identity::primary_only`). The
/// positions sidecar and the named-tail certificate use a different one, the NUCLEAR primary
/// contigs (`fusions::is_primary_contig`: no `M`/`MT`); audit 6 C6-064. Pinned by
/// `the_recipe_keeps_the_mitochondrion_the_nuclear_definition_does_not`.
pub(crate) fn is_primary_contig(name: &str) -> bool {
    let c = name.strip_prefix("chr").unwrap_or(name);
    if matches!(c, "X" | "Y" | "M" | "MT") {
        return true;
    }
    !c.is_empty()
        && !c.starts_with('0')
        && c.bytes().all(|b| b.is_ascii_digit())
        && matches!(c.parse::<u8>(), Ok(1..=22))
}

fn open_maybe_gz(path: &Path) -> Result<Box<dyn BufRead>> {
    let f = std::fs::File::open(path).with_context(|| format!("cannot open {}", path.display()))?;
    let gz = path
        .file_name()
        .and_then(|n| n.to_str())
        .is_some_and(|n| n.to_lowercase().ends_with(".gz"));
    Ok(if gz {
        Box::new(BufReader::new(MultiGzDecoder::new(f)))
    } else {
        Box::new(BufReader::new(f))
    })
}

pub fn run(args: &FilterPrimaryContigsArgs) -> Result<()> {
    if args.fasta.is_none() && args.annotation.is_none() {
        bail!("nothing to do: pass --fasta/--out-fasta and/or --annotation/--out-annotation");
    }
    if let (Some(src), Some(dst)) = (&args.annotation, &args.out_annotation) {
        filter_annotation(src, dst)?;
    }
    if let (Some(src), Some(dst)) = (&args.fasta, &args.out_fasta) {
        filter_fasta(src, dst)?;
    }
    Ok(())
}

/// Copy the header lines and the rows on primary contigs of `src` to `dst`.
pub(crate) fn filter_annotation(src: &Path, dst: &Path) -> Result<()> {
    let is_gtf = annotation_is_gtf(src);
    if annotation_is_gtf(dst) != is_gtf {
        bail!(
            "{} would be read as {} by build-fusion-index, but {} is {}: give the output the \
             input's extension",
            dst.display(),
            if is_gtf { "a genePred table" } else { "GTF" },
            src.display(),
            if is_gtf { "GTF" } else { "a genePred table" },
        );
    }
    let gz_out = dst
        .file_name()
        .and_then(|n| n.to_str())
        .is_some_and(|n| n.to_lowercase().ends_with(".gz"));
    let out = OutFile::create(dst)?;
    let mut w = if gz_out {
        AnnotationOut::Gz(GzEncoder::new(out, flate2::Compression::default()))
    } else {
        AnnotationOut::Plain(out)
    };
    let (mut kept, mut dropped) = (0usize, 0usize);
    let mut dropped_contigs: BTreeSet<String> = BTreeSet::new();
    let mut reader = open_maybe_gz(src)?;
    let mut line = String::new();
    loop {
        line.clear();
        if reader
            .read_line(&mut line)
            .with_context(|| format!("failed to read {}", src.display()))?
            == 0
        {
            break;
        }
        let body = line.strip_suffix('\n').unwrap_or(&line);
        let body = body.strip_suffix('\r').unwrap_or(body);
        if body.starts_with('#') || body.trim().is_empty() {
            w.write_all(line.as_bytes())?;
            continue;
        }
        let chrom = if is_gtf {
            gtf_row_chrom(&body.splitn(9, '\t').collect::<Vec<_>>())
        } else {
            genepred_row_columns(&body.split('\t').collect::<Vec<_>>()).map(|c| c.1)
        };
        let Some(chrom) = chrom else { continue };
        if is_primary_contig(chrom) {
            w.write_all(line.as_bytes())?;
            kept += 1;
        } else {
            dropped += 1;
            dropped_contigs.insert(chrom.to_string());
        }
    }
    w.commit()?;
    info!(
        kept,
        dropped,
        non_primary_contigs = dropped_contigs.len(),
        output = %dst.display(),
        "annotation filtered to primary contigs"
    );
    Ok(())
}

/// The annotation output, plain or gzip.
enum AnnotationOut {
    Plain(OutFile),
    Gz(GzEncoder<OutFile>),
}

impl AnnotationOut {
    /// Finish the gzip stream (if any), then move the file into place.
    fn commit(self) -> Result<()> {
        match self {
            AnnotationOut::Plain(o) => o.commit(),
            AnnotationOut::Gz(g) => g.finish().context("failed to finish gzip stream")?.commit(),
        }
    }
}

impl Write for AnnotationOut {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        match self {
            AnnotationOut::Plain(o) => o.write(buf),
            AnnotationOut::Gz(g) => g.write(buf),
        }
    }
    fn flush(&mut self) -> std::io::Result<()> {
        match self {
            AnnotationOut::Plain(o) => o.flush(),
            AnnotationOut::Gz(g) => g.flush(),
        }
    }
}

/// Filter `src` to its primary contigs, rewrapped, with an exact `.fai` at `<dst>.fai`.
pub(crate) fn filter_fasta(src: &Path, dst: &Path) -> Result<()> {
    if dst
        .file_name()
        .and_then(|n| n.to_str())
        .is_some_and(|n| n.to_lowercase().ends_with(".gz"))
    {
        bail!(
            "--out-fasta {} ends in .gz, but the filtered FASTA is written uncompressed (its .fai \
             byte offsets need it)",
            dst.display()
        );
    }
    let mut out = OutFile::create(dst)?;
    let mut fai: Vec<(String, u64, u64, u64, u64)> = Vec::new();
    let mut names: BTreeSet<String> = BTreeSet::new();
    let (mut kept, mut dropped) = (0usize, 0usize);
    // Bytes written so far: the `.fai` offset of each contig's first base.
    let mut offset: u64 = 0;
    // The contig being copied: (name, offset of its first base, bases written), or None while
    // skipping a non-primary one.
    let mut cur: Option<(String, u64, u64)> = None;
    let mut seen_header = false;
    // Bases read but not yet written (fewer than FASTA_LINE_BASES).
    let mut carry: Vec<u8> = Vec::with_capacity(4 * FASTA_LINE_BASES);

    fn close(
        cur: &mut Option<(String, u64, u64)>,
        carry: &mut Vec<u8>,
        out: &mut OutFile,
        offset: &mut u64,
        fai: &mut Vec<(String, u64, u64, u64, u64)>,
    ) -> Result<()> {
        let Some((name, start, mut len)) = cur.take() else {
            return Ok(());
        };
        if !carry.is_empty() {
            out.write_all(carry)?;
            out.write_all(b"\n")?;
            *offset += carry.len() as u64 + 1;
            len += carry.len() as u64;
            carry.clear();
        }
        if len == 0 {
            bail!("primary contig {name} has no bases");
        }
        // samtools records the FIRST line's width, which for a contig that fits on one line is
        // its length.
        let line_bases = len.min(FASTA_LINE_BASES as u64);
        fai.push((name, len, start, line_bases, line_bases + 1));
        Ok(())
    }

    let mut reader = open_maybe_gz(src)?;
    let mut line: Vec<u8> = Vec::new();
    loop {
        line.clear();
        if reader
            .read_until(b'\n', &mut line)
            .with_context(|| format!("failed to read {}", src.display()))?
            == 0
        {
            break;
        }
        if let Some(h) = line.strip_prefix(b">") {
            close(&mut cur, &mut carry, &mut out, &mut offset, &mut fai)?;
            seen_header = true;
            let h = String::from_utf8_lossy(h);
            let Some(name) = h.split_whitespace().next() else {
                bail!("{}: a FASTA header has no name", src.display());
            };
            if is_primary_contig(name) {
                if !names.insert(name.to_string()) {
                    bail!("{}: contig {name} appears twice", src.display());
                }
                kept += 1;
                let header = format!(">{name}\n");
                out.write_all(header.as_bytes())?;
                offset += header.len() as u64;
                cur = Some((name.to_string(), offset, 0));
            } else {
                dropped += 1;
            }
            continue;
        }
        let seq = line.trim_ascii();
        if seq.is_empty() {
            continue;
        }
        if !seen_header {
            bail!("{}: sequence before the first FASTA header", src.display());
        }
        let Some((_, _, len)) = cur.as_mut() else {
            continue;
        };
        carry.extend_from_slice(seq);
        let mut at = 0;
        while carry.len() - at >= FASTA_LINE_BASES {
            out.write_all(&carry[at..at + FASTA_LINE_BASES])?;
            out.write_all(b"\n")?;
            at += FASTA_LINE_BASES;
            offset += FASTA_LINE_BASES as u64 + 1;
            *len += FASTA_LINE_BASES as u64;
        }
        carry.drain(..at);
    }
    close(&mut cur, &mut carry, &mut out, &mut offset, &mut fai)?;
    if fai.is_empty() {
        bail!(
            "{} has no primary contig (1-22, X, Y, M/MT, with or without chr)",
            src.display()
        );
    }
    let mut idx = String::new();
    for (n, l, o, b, w) in &fai {
        idx.push_str(&format!("{n}\t{l}\t{o}\t{b}\t{w}\n"));
    }
    // The FASTA first, then its index: a `.fai` never describes a FASTA that is not in place.
    out.commit()?;
    let mut fai_path = dst.as_os_str().to_owned();
    fai_path.push(".fai");
    crate::out_file::write_atomic(Path::new(&fai_path), idx)?;
    info!(kept, dropped, output = %dst.display(), "FASTA filtered to primary contigs");
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Read;

    /// C6-064: the two definitions of a primary contig, stated and pinned. The recipe's keeps the
    /// mitochondrion; the nuclear one (positions sidecar, named-tail certificate, placement
    /// trust) does not. On the standard names they otherwise agree.
    #[test]
    fn the_recipe_keeps_the_mitochondrion_the_nuclear_definition_does_not() {
        use crate::fusions::is_primary_contig as nuclear;
        for n in ["chrM", "M", "chrMT", "MT"] {
            assert!(is_primary_contig(n), "{n}: the recipe keeps it");
            assert!(!nuclear(n), "{n}: not a nuclear primary contig");
        }
        let standard = (1..=22)
            .map(|i| i.to_string())
            .chain(["X".to_string(), "Y".to_string()]);
        for c in standard {
            for n in [c.clone(), format!("chr{c}")] {
                assert!(is_primary_contig(&n) && nuclear(&n), "{n}: both");
            }
        }
        for n in [
            "chrEBV",
            "chrUn_GL000220v1",
            "chr6_GL000250v2_alt",
            "23",
            "chr",
        ] {
            assert!(!is_primary_contig(n) && !nuclear(n), "{n}: neither");
        }
    }

    #[test]
    fn primary_contig_names() {
        for n in [
            "1", "22", "X", "Y", "M", "MT", "chr1", "chr9", "chr22", "chrX", "chrM",
        ] {
            assert!(is_primary_contig(n), "{n}");
        }
        for n in [
            "0",
            "23",
            "01",
            "chr01",
            "+1",
            "chrx",
            "chr",
            "",
            "chr1_KI270706v1_random",
            "chrUn_GL000220v1",
            "chr6_GL000250v2_alt",
            "chrEBV",
            "HLA-A*01:01:01:01",
            "GL000192.1",
            "chr1_KN196472v1_fix",
        ] {
            assert!(!is_primary_contig(n), "{n}");
        }
    }

    /// 130 bases in uneven input lines, so the rewrap and the `.fai` offsets are exercised.
    fn seq(n: usize, seed: u8) -> String {
        (0..n)
            .map(|i| b"ACGTacgtN"[(i * 7 + seed as usize) % 9] as char)
            .collect()
    }

    #[test]
    fn fasta_keeps_primary_contigs_rewrapped_with_an_exact_fai() {
        let dir = tempfile::tempdir().unwrap();
        let src = dir.path().join("in.fa");
        let s1 = seq(130, 1);
        let s_alt = seq(40, 2);
        let sx = seq(10, 3);
        let sm = seq(120, 4);
        std::fs::write(
            &src,
            format!(
                ">chr1 AC:CM000663.2 description\n{}\n{}\n{}\n\
                 >chr1_KI270706v1_random\n{s_alt}\n\
                 >chrX\n{sx}\n\
                 >HLA-A*01:01:01:01\n{s_alt}\n\
                 >chrM\n{}\n{}\n",
                &s1[..50],
                &s1[50..125],
                &s1[125..],
                &sm[..60],
                &sm[60..]
            ),
        )
        .unwrap();
        let dst = dir.path().join("out.fa");
        filter_fasta(&src, &dst).unwrap();
        let out = std::fs::read_to_string(&dst).unwrap();
        assert_eq!(
            out,
            format!(
                ">chr1\n{}\n{}\n{}\n>chrX\n{sx}\n>chrM\n{}\n{}\n",
                &s1[..60],
                &s1[60..120],
                &s1[120..],
                &sm[..60],
                &sm[60..]
            )
        );
        let fai = std::fs::read_to_string(dir.path().join("out.fa.fai")).unwrap();
        assert_eq!(
            fai,
            "chr1\t130\t6\t60\t61\nchrX\t10\t145\t10\t11\nchrM\t120\t162\t60\t61\n"
        );
        // htslib reads every base back through the index.
        let r = rust_htslib::faidx::Reader::from_path(&dst).unwrap();
        for (name, s) in [("chr1", &s1), ("chrX", &sx), ("chrM", &sm)] {
            let got = r.fetch_seq_string(name, 0, s.len() - 1).unwrap();
            assert_eq!(&got, s, "{name}");
        }
        assert_eq!(
            crate::build_fusion_index::read_fai_sequences(&dst).unwrap(),
            vec![
                ("chr1".to_string(), 130),
                ("chrX".to_string(), 10),
                ("chrM".to_string(), 120)
            ]
        );
    }

    #[test]
    fn malformed_fasta_is_refused_and_writes_nothing() {
        let dir = tempfile::tempdir().unwrap();
        let dst = dir.path().join("out.fa");
        for (what, body) in [
            ("empty primary contig", ">chr1\n>chr2\nACGT\n"),
            ("duplicate name", ">chr1\nACGT\n>chr1\nACGT\n"),
            ("no primary contig", ">chrUn_x\nACGT\n"),
            ("sequence before header", "ACGT\n>chr1\nACGT\n"),
        ] {
            let src = dir.path().join("in.fa");
            std::fs::write(&src, body).unwrap();
            assert!(filter_fasta(&src, &dst).is_err(), "{what}");
            assert!(!dst.exists(), "{what}: no partial FASTA");
            assert!(!dir.path().join("out.fa.fai").exists(), "{what}: no .fai");
        }
        let src = dir.path().join("in.fa");
        std::fs::write(&src, ">chr1\nACGT\n").unwrap();
        assert!(filter_fasta(&src, &dir.path().join("out.fa.gz")).is_err());
    }

    /// genePredExt + bin, genePredExt without bin, and refFlat rows, each on a primary contig and
    /// on a scaffold; the kept rows are exactly the ones the index builder reads on primary
    /// contigs.
    #[test]
    fn annotation_keeps_rows_on_primary_contigs_in_every_layout() {
        let dir = tempfile::tempdir().unwrap();
        let rows = [
            // genePredExt + bin: chrom in column 2.
            ("585\tNM_1\tchr1\t+\t100\t900\t100\t900\t1\t100,\t900,\t0\tGENEA\tcmpl\tcmpl\t0,", true),
            ("585\tNM_2\tchr1_KI270706v1_random\t+\t100\t900\t100\t900\t1\t100,\t900,\t0\tGENEA\tcmpl\tcmpl\t0,", false),
            // genePredExt without bin: chrom in column 1.
            ("NM_3\tchrX\t-\t10\t500\t10\t500\t1\t10,\t500,\t0\tGENEB\tcmpl\tcmpl\t0,", true),
            ("NM_4\tchr6_GL000250v2_alt\t-\t10\t500\t10\t500\t1\t10,\t500,\t0\tGENEB\tcmpl\tcmpl\t0,", false),
            // refFlat: chrom in column 2.
            ("GENEC\tNM_5\tchr2\t+\t5\t50\t5\t50\t1\t5,\t50,", true),
            ("GENEC\tNM_6\tchrUn_GL000220v1\t+\t5\t50\t5\t50\t1\t5,\t50,", false),
        ];
        let mut body = String::from("#bin\tname\tchrom\n");
        for (r, _) in &rows {
            body.push_str(r);
            body.push('\n');
        }
        body.push_str("short\trow\n");
        for gz in [false, true] {
            let (src, dst) = if gz {
                let src = dir.path().join("ann.txt.gz");
                let mut e = GzEncoder::new(
                    std::fs::File::create(&src).unwrap(),
                    flate2::Compression::default(),
                );
                e.write_all(body.as_bytes()).unwrap();
                e.finish().unwrap();
                (src, dir.path().join("primary.ann.txt.gz"))
            } else {
                let src = dir.path().join("ann.txt");
                std::fs::write(&src, &body).unwrap();
                (src, dir.path().join("primary.ann.txt"))
            };
            filter_annotation(&src, &dst).unwrap();
            let mut got = String::new();
            open_maybe_gz(&dst)
                .unwrap()
                .read_to_string(&mut got)
                .unwrap();
            let mut want = String::from("#bin\tname\tchrom\n");
            for (r, keep) in &rows {
                if *keep {
                    want.push_str(r);
                    want.push('\n');
                }
            }
            assert_eq!(got, want, "gz={gz}");
            // The index builder reads one body per kept gene, and none from a scaffold.
            let genes = crate::build_fusion_index::parse_gene_bodies(&dst).unwrap();
            let got: Vec<(&str, &str)> = genes
                .iter()
                .map(|g| (g.gene_name.as_str(), g.chrom.as_str()))
                .collect();
            assert_eq!(
                got,
                vec![("GENEA", "chr1"), ("GENEB", "chrX"), ("GENEC", "chr2")]
            );
        }
    }

    #[test]
    fn gtf_rows_are_filtered_on_column_0() {
        let dir = tempfile::tempdir().unwrap();
        let src = dir.path().join("a.gtf");
        std::fs::write(
            &src,
            "#!genome-build\n\
             chr1\tsrc\tgene\t1\t100\t.\t+\t.\tgene_name \"GENEA\";\n\
             chr1_KI270706v1_random\tsrc\tgene\t1\t100\t.\t+\t.\tgene_name \"GENEA\";\n\
             chr7\tsrc\texon\t1\t100\t.\t-\t.\tgene_name \"GENED\";\n",
        )
        .unwrap();
        let dst = dir.path().join("primary.a.gtf");
        filter_annotation(&src, &dst).unwrap();
        assert_eq!(
            std::fs::read_to_string(&dst).unwrap(),
            "#!genome-build\n\
             chr1\tsrc\tgene\t1\t100\t.\t+\t.\tgene_name \"GENEA\";\n\
             chr7\tsrc\texon\t1\t100\t.\t-\t.\tgene_name \"GENED\";\n"
        );
        // An output name the builder would read as another format is refused.
        let bad = dir.path().join("primary.a.txt");
        assert!(filter_annotation(&src, &bad).is_err());
        assert!(!bad.exists());
    }
}
