//! Tests of `sv/annotate.rs` through `run_sv`: the transcript chosen per gene and each event's
//! exon numbers, region, coding bases, frame, c. coordinates and effect, on a gene with three
//! exons on either strand. (`annotate` is private to `sv`, so the events are planted in reads and
//! the whole command is run.)

use super::sv_fixture::*;
use crate::sv::run_sv;
use std::io::Write;
use std::path::{Path, PathBuf};

/// Gene coordinates (0-based, half-open): exons, and the coding span inside them. Exon 1 holds a
/// 300-base 5' UTR, exon 3 a 300-base 3' UTR, so the coding bases are 400 + 900 + 700 = 2000.
const EXONS: [(usize, usize); 3] = [(300, 1000), (1500, 2400), (2900, 3900)];
const CDS: (usize, usize) = (600, 3600);

/// (field values in output column order) region, exons, coding_bp, frame, cdot, effect.
type Want = (
    &'static str,
    &'static str,
    &'static str,
    &'static str,
    &'static str,
    &'static str,
);

const SPLICE_DUP: &str =
	"duplicates 100 coding bp with intronic sequence (splice-level effect; not predictable from DNA)";
const SPLICE_DEL: &str =
    "deletes 100 coding bp with intronic sequence (splice-level effect; not predictable from DNA)";

/// The planted events with the annotation each must receive on a plus-strand transcript, worked
/// by hand from the exon table above (c. positions count coding bases from the CDS start; p. is
/// ceil(c / 3)).
fn plus_events() -> Vec<(Spec, Want)> {
    vec![
        (
            spec("utr_dup", Ev::Dup { s: 350, l: 40 }),
            ("UTR", "exon 1", "0", "", "", "UTR"),
        ),
        // Bases 590..650 hold the start codon (600..602) and 50 coding bases.
        (
            spec("start_dup", Ev::Dup { s: 590, l: 60 }),
            (
                "exonic",
                "exon 1",
                "50",
                "frameshift",
                "c.1_50 (coding part)",
                "segment contains the start codon",
            ),
        ),
        // Bases 700..760: c.101 to c.160, p.34 to p.54.
        (
            spec("coding_dup", Ev::Dup { s: 700, l: 60 }),
            (
                "exonic",
                "exon 1",
                "60",
                "in-frame",
                "c.101_160dup",
                "in-frame coding duplication, 60 bp, p.~34-54",
            ),
        ),
        // Bases 900..1100 run 100 bases past exon 1's end.
        (
            spec("exon_intron_dup", Ev::Dup { s: 900, l: 200 }),
            (
                "exon+intron",
                "exon 1",
                "100",
                "frameshift",
                "c.301_400 (coding part)",
                SPLICE_DUP,
            ),
        ),
        (
            spec("intron_del", Ev::Del { s: 1100, l: 30 }),
            ("intronic", "intron", "0", "", "", "intronic"),
        ),
        // Between bases 1899 and 1900 of exon 2: c.800 and c.801.
        (
            spec(
                "coding_ins",
                Ev::Ins {
                    s: 1900,
                    seq: "TTAGCCGTAA",
                },
            ),
            (
                "exonic",
                "exon 2",
                "10",
                "frameshift",
                "c.800_801ins",
                "frameshift coding insertion, 10 bp, p.~267",
            ),
        ),
        // 30 bases deleted, 5 inserted: net 25, not a multiple of 3.
        (
            spec(
                "coding_delins",
                Ev::Delins {
                    s: 2000,
                    l: 30,
                    seq: "GGATC",
                },
            ),
            (
                "exonic",
                "exon 2",
                "30",
                "frameshift",
                "c.901_930delins",
                "frameshift coding deletion-insertion, 30 bp, p.~301-310",
            ),
        ),
        (
            spec("exon_intron_del", Ev::Del { s: 2300, l: 200 }),
            (
                "exon+intron",
                "exon 2",
                "100",
                "frameshift",
                "c.1201_1300 (coding part)",
                SPLICE_DEL,
            ),
        ),
        // 950..1550 takes the last 50 bases of exon 1 and the first 50 of exon 2.
        (
            spec("two_exon_del", Ev::Del { s: 950, l: 600 }),
            (
                "exon+intron",
                "exon 1-2",
                "100",
                "frameshift",
                "c.351_450 (coding part)",
                SPLICE_DEL,
            ),
        ),
        // 3550..3650 holds the stop codon (3597..3599) and 50 coding bases.
        (
            spec("stop_del", Ev::Del { s: 3550, l: 100 }),
            (
                "exonic",
                "exon 3",
                "50",
                "frameshift",
                "c.1951_2000 (coding part)",
                "removes the stop codon",
            ),
        ),
        (
            spec(
                "utr3_ins",
                Ev::Ins {
                    s: 3700,
                    seq: "CATTGGC",
                },
            ),
            ("UTR", "exon 3", "0", "", "", "UTR"),
        ),
        (
            spec(
                "intron_ins",
                Ev::Ins {
                    s: 2600,
                    seq: "CCATGGTA",
                },
            ),
            ("intronic", "intron", "0", "", "", "intronic"),
        ),
        // Between the last base of exon 1 and the first intronic base.
        (
            spec(
                "boundary_ins",
                Ev::Ins {
                    s: 1000,
                    seq: "GGTACCTA",
                },
            ),
            ("exon+intron", "intron", "0", "", "", "exon+intron"),
        ),
    ]
}

fn check(rows: &[Row], spec: &Spec, want: &Want, tx: &str) {
    let name = spec.name;
    let r = find(rows, &spec.ev.expect())
        .unwrap_or_else(|| panic!("{name}: no row at {:?} in {rows:#?}", spec.ev.expect()));
    assert_eq!(r["tx"], tx, "{name} tx");
    assert_eq!(r["region"], want.0, "{name} region");
    assert_eq!(r["exons"], want.1, "{name} exons");
    assert_eq!(r["coding_bp"], want.2, "{name} coding_bp");
    assert_eq!(r["frame"], want.3, "{name} frame");
    assert_eq!(r["cdot"], want.4, "{name} cdot");
    assert_eq!(r["effect"], want.5, "{name} effect");
}

fn run(fx: &SvFx, annot: &Path, extra: &[&str]) -> (String, Vec<Row>) {
    let out = fx.dir.join("sv.tsv");
    run_sv(&sv_args(fx, annot, &out, extra)).unwrap();
    read_events(&out)
}

fn write_gz(path: &Path, text: &str) {
    let f = std::fs::File::create(path).unwrap();
    let mut w = flate2::write::GzEncoder::new(f, flate2::Compression::default());
    w.write_all(text.as_bytes()).unwrap();
    w.finish().unwrap();
}

#[test]
fn a_plus_strand_transcript_annotates_each_class_of_event_from_its_exon_table() {
    let dir = tempfile::tempdir().unwrap();
    let events = plus_events();
    let specs: Vec<Spec> = events.iter().map(|(s, _)| s.clone()).collect();
    let fx = build(dir.path(), &specs, false, false, |_| {}, |_| Vec::new());
    // The panel gene's transcripts, plus lines the loader must set aside, in an order that
    // makes the tie-break matter: the lower accession arrives after the higher one.
    let main = |name: &str| refseq_line(name, "chr1", '+', CDS, &EXONS, "GENEA");
    let mut text = String::new();
    // fewer coding bases than the main transcript, though the lowest accession number
    text += &refseq_line("NM_000001.1", "chr1", '+', (700, 3000), &EXONS, "GENEA");
    text += &main("NM_000009.1");
    text += &main("NM_000003.1");
    // not an NM_ accession; on another chromosome; another gene; too few columns
    text += &refseq_line("NR_000010.1", "chr1", '+', CDS, &EXONS, "GENEA");
    text += &refseq_line("NM_000002.1", "chrOther", '+', CDS, &EXONS, "GENEA");
    text += &refseq_line("NM_000004.1", "chr1", '+', CDS, &EXONS, "OTHERGENE");
    text += "NM_000005.1\tchr1\n";
    let annot: PathBuf = dir.path().join("refseq.txt.gz");
    write_gz(&annot, &text);
    let (first, rows) = run(&fx, &annot, &[]);
    assert!(first.starts_with("# kintsugi experimental sv v"), "{first}");
    assert!(first.contains(crate::sv::RESEARCH_NOTICE));
    for (sp, want) in &events {
        // Most coding bases, then the lower accession number.
        check(&rows, sp, want, "NM_000003.1");
    }
    // An insertion is not floored, so it keeps its call; its tier follows the annotation.
    let tier = |name: &str| {
        let (sp, _) = events.iter().find(|(s, _)| s.name == name).unwrap();
        let r = find(&rows, &sp.ev.expect()).unwrap();
        (r["call"].clone(), r["tier"].clone())
    };
    assert_eq!(
        tier("coding_ins"),
        ("PASS".to_string(), "coding".to_string())
    );
    for n in ["utr3_ins", "intron_ins", "boundary_ins"] {
        assert_eq!(
            tier(n),
            ("PASS".to_string(), "noncoding".to_string()),
            "{n}"
        );
    }
}

#[test]
fn a_minus_strand_transcript_numbers_exons_and_coding_bases_from_the_other_end() {
    let dir = tempfile::tempdir().unwrap();
    let events = plus_events();
    let specs: Vec<Spec> = events.iter().map(|(s, _)| s.clone()).collect();
    let fx = build(dir.path(), &specs, false, false, |_| {}, |_| Vec::new());
    let annot = dir.path().join("refseq.txt");
    std::fs::write(
        &annot,
        refseq_line("NM_000001.1", "chr1", '-', CDS, &EXONS, "GENEA"),
    )
    .unwrap();
    let (_, rows) = run(&fx, &annot, &[]);
    // On the minus strand the coding bases count from the high end (exon 3 first), exon 1 is
    // the highest-numbered, the start codon is at 3597..3599 and the stop codon at 600..602.
    // Exon 1 holds the last 400 coding bases, so its bases 700..760 are c.1841 to c.1900.
    let by = |n: &str| {
        plus_events()
            .into_iter()
            .find(|(s, _)| s.name == n)
            .unwrap()
            .0
    };
    let cases: Vec<(&str, Want)> = vec![
		("utr_dup", ("UTR", "exon 3", "0", "", "", "UTR")),
		(
			"start_dup",
			(
				"exonic",
				"exon 3",
				"50",
				"frameshift",
				"c.1951_2000 (coding part)",
				"segment contains the stop codon: the first copy keeps the normal stop; protein unchanged, 3'UTR lengthened",
			),
		),
		(
			"coding_dup",
			(
				"exonic",
				"exon 3",
				"60",
				"in-frame",
				"c.1841_1900dup",
				"in-frame coding duplication, 60 bp, p.~614-634",
			),
		),
		(
			"coding_ins",
			(
				"exonic",
				"exon 2",
				"10",
				"frameshift",
				"c.1200_1201ins",
				"frameshift coding insertion, 10 bp, p.~401",
			),
		),
		(
			"stop_del",
			("exonic", "exon 1", "50", "frameshift", "c.1_50 (coding part)", "removes the start codon"),
		),
	];
    for (name, want) in &cases {
        check(&rows, &by(name), want, "NM_000001.1");
    }
}

#[test]
fn a_gene_with_no_transcript_in_the_annotation_is_reported_as_such() {
    let dir = tempfile::tempdir().unwrap();
    let specs = vec![
        spec("coding_dup", Ev::Dup { s: 700, l: 60 }),
        spec(
            "coding_ins",
            Ev::Ins {
                s: 1900,
                seq: "TTAGCCGTAA",
            },
        ),
    ];
    let fx = build(dir.path(), &specs, false, false, |_| {}, |_| Vec::new());
    let annot = dir.path().join("refseq.txt");
    std::fs::write(
        &annot,
        refseq_line("NM_000001.1", "chr1", '+', CDS, &EXONS, "OTHERGENE"),
    )
    .unwrap();
    let (_, rows) = run(&fx, &annot, &[]);
    for sp in &specs {
        let r = find(&rows, &sp.ev.expect()).unwrap();
        assert_eq!(r["region"], "no transcript", "{}", sp.name);
        assert_eq!(r["tx"], "");
        assert_eq!(r["effect"], "");
        assert_eq!(r["cdot"], "");
        assert_eq!(r["coding_bp"], "0");
    }
    // With no annotation the insertion is still called, as non-coding.
    let ins = find(&rows, &specs[1].ev.expect()).unwrap();
    assert_eq!(
        (ins["call"].as_str(), ins["tier"].as_str()),
        ("PASS", "noncoding")
    );
}

#[test]
fn w5_compat_keeps_the_prototypes_duplication_frame_and_wording() {
    let dir = tempfile::tempdir().unwrap();
    // An in-frame 60 bp duplication in exon 1 and a frameshifting 40 bp one in exon 2 (c.601 to
    // c.640, p.201 to p.214); a deletion, which the prototype did not call.
    let specs = vec![
        spec("dup60", Ev::Dup { s: 700, l: 60 }),
        spec("dup40", Ev::Dup { s: 1700, l: 40 }),
        spec("del_in_compat", Ev::Del { s: 2000, l: 30 }),
    ];
    let fx = build(dir.path(), &specs, false, false, |_| {}, |_| Vec::new());
    let annot = dir.path().join("refseq.txt");
    std::fs::write(
        &annot,
        refseq_line("NM_000001.1", "chr1", '+', CDS, &EXONS, "GENEA"),
    )
    .unwrap();
    let (_, rows) = run(&fx, &annot, &["--w5-compat"]);
    assert!(rows.iter().all(|r| r["class"] == "DUP"), "{rows:#?}");
    let r60 = find(&rows, &specs[0].ev.expect()).unwrap();
    assert_eq!(r60["call"], "ITD");
    assert_eq!(
        r60["effect"],
        "in-frame coding duplication, 60 bp, p.~34-54"
    );
    assert_eq!(r60["tier"], "coding");
    let r40 = find(&rows, &specs[1].ev.expect()).unwrap();
    assert_eq!(r40["frame"], "frameshift");
    assert_eq!(
        r40["effect"],
        "frameshift coding duplication, 40 bp, p.~201-214"
    );
    assert!(
        find(&rows, &specs[2].ev.expect()).is_none(),
        "no deletions in the prototype's mode"
    );
}
