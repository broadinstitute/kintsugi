//! Breakend chaining is refused on a fusion index without gene strand (audit 7 C7-067).
//!
//! *Change after v0.1.27:* a strandless (legacy) index silently switched off the panel-overlap
//! demotion that keeps a foreign arm inside another panel gene out of chaining (it needs the gene
//! spans only a stranded index loads), and the load warning said only that orientation was
//! disabled. A current builder always writes strand and the version check refuses older indexes,
//! so this needs --skip-version-check or an edited index, and breakend naming (on by default)
//! already refused such an index; chaining alone (`--breakend-names false`) did not. Chaining now
//! refuses it too, naming `--breakends false`.
#[allow(dead_code)]
mod common;
use common::*;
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

struct Fx {
    dir: TempDir,
    panel: PathBuf,
    index: PathBuf,
    filter: PathBuf,
    sidecar: PathBuf,
    bam: PathBuf,
}

/// chr1 carries GENEA and GENEB; the index, filter and positions sidecar are built from it (the
/// "full" chr1 + chr2 copy is unused here). The index then loses its `gene_strand` meta row.
fn fixture() -> Fx {
    let dir = TempDir::new().unwrap();
    let d = dir.path();
    let (gene_a, gene_b) = (gen_seq(101, 300), gen_seq(103, 300));
    let chr1 = format!(
        "{}{gene_a}{}{gene_b}{}",
        gen_seq(107, 100),
        gen_seq(109, 1000),
        gen_seq(111, 100)
    );
    let chr2 = gen_seq(113, 2000);
    let panel = d.join("panel.fa");
    write_fasta(&panel, &[("chr1", &chr1)]);
    let full = d.join("full.fa");
    write_fasta(&full, &[("chr1", &chr1), ("chr2", &chr2)]);
    let gtf = d.join("genes.gtf");
    std::fs::write(
        &gtf,
        "chr1\tt\tgene\t101\t400\t.\t+\t.\tgene_name \"GENEA\";\n\
         chr1\tt\tgene\t1401\t1700\t.\t+\t.\tgene_name \"GENEB\";\n",
    )
    .unwrap();
    let index = d.join("idx.duckdb");
    assert_kintsugi_success(&[
        "build-fusion-index",
        "--gene-annotation",
        gtf.to_str().unwrap(),
        "--fasta",
        panel.to_str().unwrap(),
        "--min-gene-kmers",
        "1",
        "--output",
        index.to_str().unwrap(),
    ]);
    let filter = d.join("ref.duckdb");
    assert_kintsugi_success(&[
        "build-reference-kmers",
        "--fasta",
        panel.to_str().unwrap(),
        "--output",
        filter.to_str().unwrap(),
        "--bits-per-kmer",
        "16",
    ]);
    let sidecar = d.join("full.positions.duckdb");
    assert_kintsugi_success(&[
        "build-reference-positions",
        "--fasta",
        panel.to_str().unwrap(),
        "--output",
        sidecar.to_str().unwrap(),
        "--sample-mod",
        "1",
    ]);
    let bam_path = d.join("reads.bam");
    {
        let mut header = bam::Header::new();
        let mut sq = bam::header::HeaderRecord::new(b"SQ");
        sq.push_tag(b"SN", "chr1");
        sq.push_tag(b"LN", chr1.len() as i64);
        header.push_record(&sq);
        let mut w = bam::Writer::from_path(&bam_path, &header, bam::Format::Bam).unwrap();
        let junction = format!("{}{}", &gene_a[180..300], &gene_b[0..100]);
        for i in 0..20 {
            let seq = &junction[i * 3..i * 3 + 150];
            let mut rec = bam::Record::new();
            rec.set(
                format!("m{i}").as_bytes(),
                None,
                seq.as_bytes(),
                &[30u8; 150],
            );
            rec.set_tid(-1);
            rec.set_pos(-1);
            rec.set_mtid(-1);
            rec.set_mpos(-1);
            rec.set_flags(0x4);
            w.write(&rec).unwrap();
        }
    }
    Fx {
        dir,
        panel,
        index,
        filter,
        sidecar,
        bam: bam_path,
    }
}

#[test]
fn chaining_is_refused_on_a_strandless_index() {
    let fx = fixture();
    {
        let c = duckdb::Connection::open(&fx.index).unwrap();
        c.execute("DELETE FROM meta WHERE key = 'gene_strand'", [])
            .unwrap();
    }
    let out = fx.dir.path().join("calls.parquet");
    let o = run_fusions(&[
        "--bam",
        fx.bam.to_str().unwrap(),
        "--index",
        fx.index.to_str().unwrap(),
        "--reference",
        fx.panel.to_str().unwrap(),
        "--reference-kmers",
        fx.filter.to_str().unwrap(),
        "--reference-positions",
        fx.sidecar.to_str().unwrap(),
        "--output",
        out.to_str().unwrap(),
        "--sample-id",
        "S1",
        // Naming already refuses a strandless index (it needs gene bodies); chaining alone did not.
        "--breakend-names",
        "false",
    ]);
    let err = String::from_utf8_lossy(&o.stderr);
    assert!(!o.status.success(), "{err}");
    assert!(
        err.contains("gene strand") && err.contains("--breakends false"),
        "{err}"
    );
    assert!(!out.exists());
}
