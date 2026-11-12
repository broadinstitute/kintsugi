//! An inversion with both of its junctions observed is drawn as one derivative (report RPT-3).
//!
//! A paracentric inversion on one chromosome between GENEA (+) and GENEB (-): the stretch between
//! a cut inside GENEA and a cut inside GENEB is turned round, and both junctions are sequenced.
//! Each junction's contig, read alone, joins two pieces of one chromosome read in opposite
//! directions; the report withholds such a junction's derivative because the inversion needs a
//! second junction. Here the second junction is observed, so the two are one derivative: the
//! chromosome up to the first cut, the inverted stretch, and the chromosome from the second cut.
//! At f7d38ea both derivatives were withheld as "the second junction is not observed".
//!
//! Synthetic: one 1 kb chromosome, six 110-base unaligned reads across each junction, half of
//! them reverse-complemented; defaults with the breakend passes off.

#[allow(dead_code)]
mod common;

use tempfile::TempDir;

/// Pseudo-random bases (xorshift).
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

#[test]
fn an_inversion_with_both_junctions_observed_is_one_derivative() {
    inversion_with_both_junctions(0, 0);
}

/// FIXREP-1: the same inversion with microhomology at its breaks. A balanced inversion's two joins
/// mirror the same bases, so `fwd` bases shared at the first join (the bases after the first cut
/// equal the complement of those before the second, read inward) are shared at the second too,
/// and both junction contigs' pieces claim them: both junctions report `homology_len`, and the
/// two junctions' break pairs coincide instead of nesting. At 3d04848 the strict nesting test
/// then withheld both derivatives as "the second junction is not observed".
#[test]
fn an_inversion_with_microhomology_at_its_breaks_is_one_derivative() {
    inversion_with_both_junctions(1, 0);
    inversion_with_both_junctions(2, 0);
}

/// FIXREP-1, the other side: the base before the first cut equals the complement of the base
/// after the second, so the shared base lies on the other side of each break.
#[test]
fn an_inversion_with_microhomology_on_the_other_side_is_one_derivative() {
    inversion_with_both_junctions(0, 1);
}

fn comp(b: u8) -> u8 {
    revcomp(&[b])[0]
}

/// A base other than `b`.
fn other(b: u8) -> u8 {
    match b {
        b'A' => b'C',
        b'C' => b'G',
        b'G' => b'T',
        _ => b'A',
    }
}

/// The fixture with exactly `fwd` bases of microhomology after the first cut and `back` before it
/// (module doc), run and checked: one derivative, nothing withheld.
fn inversion_with_both_junctions(fwd: usize, back: usize) {
    use rust_htslib::bam::{self, record::Aux};
    let dir = TempDir::new().unwrap();
    let d = dir.path();
    let mut seq: Vec<u8> = [
        gen_seq(41, 100),
        gen_seq(42, 300),
        gen_seq(43, 200),
        gen_seq(44, 300),
        gen_seq(45, 100),
    ]
    .concat();
    let len = seq.len();
    {
        // The inverted chromosome reads seq[b1 - 1], then comp(seq[b2 - 1]), comp(seq[b2 - 2]),
        // ...: the ascending piece reads on over inverted base i while it equals seq[b1 + i], the
        // descending piece back over seq[b1 - 1 - i] while it equals comp(seq[b2 + i]).
        let (b1, b2) = (350usize, 750usize);
        if fwd + back > 0 {
            for i in 0..fwd {
                seq[b2 - 1 - i] = comp(seq[b1 + i]);
            }
            if comp(seq[b2 - 1 - fwd]) == seq[b1 + fwd] {
                seq[b2 - 1 - fwd] = comp(other(seq[b1 + fwd]));
            }
            for i in 0..back {
                seq[b2 + i] = comp(seq[b1 - 1 - i]);
            }
            if seq[b1 - 1 - back] == comp(seq[b2 + back]) {
                seq[b2 + back] = other(seq[b2 + back]);
            }
        }
    }
    let fasta = d.join("ref.fa");
    std::fs::write(
        &fasta,
        format!(">chr1\n{}\n", std::str::from_utf8(&seq).unwrap()),
    )
    .unwrap();
    std::fs::write(
        d.join("ref.fa.fai"),
        format!("chr1\t{len}\t6\t{len}\t{}\n", len + 1),
    )
    .unwrap();
    let gtf = d.join("genes.gtf");
    std::fs::write(
        &gtf,
        "chr1\tt\tgene\t101\t400\t.\t+\t.\tgene_name \"GENEA\";\n\
         chr1\tt\tgene\t601\t900\t.\t-\t.\tgene_name \"GENEB\";\n",
    )
    .unwrap();
    // 0-based cut points inside GENEA and GENEB: the inverted chromosome is [0, 350), then
    // [350, 750) reverse-complemented, then [750, 1000).
    let (b1, b2) = (350usize, 750usize);
    let inv: Vec<u8> = [&seq[..b1], &revcomp(&seq[b1..b2])[..], &seq[b2..]].concat();
    let mut header = bam::Header::new();
    let mut sq = bam::header::HeaderRecord::new(b"SQ");
    sq.push_tag(b"SN", "chr1");
    sq.push_tag(b"LN", len as i64);
    header.push_record(&sq);
    let bam_path = d.join("reads.bam");
    {
        let mut w = bam::Writer::from_path(&bam_path, &header, bam::Format::Bam).unwrap();
        for (j, tag) in [(b1, "x"), (b2, "y")] {
            for i in 0..6usize {
                let s = j - 70 + i * 7;
                let mut f = inv[s..s + 110].to_vec();
                if i % 2 == 1 {
                    f = revcomp(&f);
                }
                let mut rec = bam::Record::new();
                let qual = vec![30u8; f.len()];
                rec.set(format!("{tag}frag{i}").as_bytes(), None, &f, &qual);
                rec.set_tid(-1);
                rec.set_pos(-1);
                rec.set_mtid(-1);
                rec.set_mpos(-1);
                rec.set_flags(0x4);
                rec.push_aux(b"RX", Aux::String(&format!("{tag}UMI{i}")))
                    .unwrap();
                w.write(&rec).unwrap();
            }
        }
    }
    let index = d.join("idx.duckdb");
    common::assert_kintsugi_success(&[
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
    let rk = d.join("ref.duckdb");
    common::assert_kintsugi_success(&[
        "build-reference-kmers",
        "--fasta",
        fasta.to_str().unwrap(),
        "--output",
        rk.to_str().unwrap(),
        "--bits-per-kmer",
        "16",
    ]);
    let p = |n: &str| d.join(n).to_str().unwrap().to_string();
    common::assert_kintsugi_success(&[
        "fusions",
        "--bam",
        bam_path.to_str().unwrap(),
        "--index",
        index.to_str().unwrap(),
        "--sample-id",
        "S1",
        "--reference",
        fasta.to_str().unwrap(),
        "--reference-kmers",
        rk.to_str().unwrap(),
        "--gene-annotation",
        gtf.to_str().unwrap(),
        "--breakends",
        "false",
        "--breakend-names",
        "false",
        "--output",
        &p("c.parquet"),
        "--tsv-output",
        &p("c.tsv"),
        "--fusion-junction-calls",
        &p("c.junctions.tsv"),
        "--fusion-html-report",
        &p("c.html"),
    ]);

    // The fixture's shape: one PASS call, both junctions past the gate.
    let jt = std::fs::read_to_string(d.join("c.junctions.tsv")).unwrap();
    let mut lines = jt.lines();
    let h: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let col = |n: &str| h.iter().position(|x| *x == n).unwrap();
    let rows: Vec<Vec<&str>> = lines.map(|l| l.split('\t').collect()).collect();
    let ctx = format!("fwd {fwd} back {back}");
    assert_eq!(rows.len(), 2, "{ctx}: {jt}");
    assert!(
        rows.iter().all(|r| r[col("junction_pass")] == "true"),
        "{ctx}: both junctions pass: {jt}"
    );
    assert!(
        rows.iter()
            .all(|r| r[col("homology_len")] == (fwd + back).to_string()),
        "{ctx}: the microhomology the fixture forces, at both joins: {jt}"
    );

    let html = std::fs::read_to_string(d.join("c.html")).unwrap();
    let s = html.find("const REPORT = ").unwrap() + "const REPORT = ".len();
    let e = s + html[s..].find(";</script>").unwrap();
    let r: serde_json::Value = serde_json::from_str(&html[s..e]).unwrap();
    let derivs = r["genome"]["derivs"]
        .as_object()
        .expect("the call has a derivative panel");
    assert_eq!(derivs.len(), 1, "{derivs:?}");
    let panel = derivs.values().next().unwrap();
    assert!(
        panel["withheld"].as_array().is_none_or(|w| w.is_empty()),
        "{ctx}: both junctions are observed, so nothing is withheld for want of a second: {panel}"
    );
    let ders = panel["ders"].as_array().unwrap();
    assert_eq!(
        ders.len(),
        1,
        "{ctx}: one derivative, the inverted chromosome: {panel}"
    );
    let x = &ders[0];
    assert_eq!(x["name"], "derivative chr1", "{x}");
    assert_eq!(
        x["carries"].as_array().unwrap().len(),
        2,
        "it carries both junctions: {x}"
    );
    // pter up to the first cut, ascending; from the second cut to qter, ascending; the inverted
    // stretch between them, read descending.
    let near = |v: &serde_json::Value, want: usize| {
        v.as_i64().is_some_and(|x| (x - want as i64).abs() <= 3)
    };
    let (l, rt) = (&x["arms"][0], &x["arms"][1]);
    assert_eq!(
        (l["lo"].as_i64(), l["dir"].as_i64()),
        (Some(1), Some(1)),
        "{x}"
    );
    assert!(near(&l["hi"], b1), "{x}");
    assert!(near(&rt["lo"], b2 + 1), "{x}");
    assert_eq!(
        (rt["hi"].as_i64(), rt["dir"].as_i64()),
        (Some(len as i64), Some(1)),
        "{x}"
    );
    let inner = x["inner"].as_array().unwrap();
    assert_eq!(inner.len(), 1, "{x}");
    assert!(near(&inner[0]["from"], b2), "{x}");
    assert!(near(&inner[0]["to"], b1 + 1), "{x}");
}
