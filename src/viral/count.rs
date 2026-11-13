//! `kintsugi experimental viral-count`: viral molecules per type in one sample, from a
//! `viral-index`. Research use only. Not validated.
//!
//! One read name is one molecule (the input is expected to be a consensus BAM, as for
//! `genotype`). Secondary, supplementary, duplicate-flagged and QC-fail records are skipped. Only
//! SEQ is read: no alignment field is evidence.
//!
//! - A molecule is **viral** when one of its reads carries an unbroken run of at least
//!   `--min-kmer-block` consecutive index k-mers (any type). A stray k-mer or two is a
//!   coincidental match and counts for nothing, as in `genotype`.
//! - A viral molecule is **typed** T when one of its reads carries an unbroken run of at least
//!   `--min-kmer-block` consecutive k-mers that T alone carries. A viral molecule typed by no
//!   type (only shared k-mers, or runs too short) is `unassigned`; one typed by several types is
//!   counted under each and in `multi_typed`.
//! - **Breadth**: the share of a type's own k-mers seen in its typed molecules, a coverage
//!   measure comparable to "genome covered".

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::io::{BufRead, Write};
use std::path::Path;

use anyhow::{bail, Context, Result};
use rust_htslib::bam::{self, Read};
use tracing::info;

use super::RESEARCH_NOTICE;
use crate::cli::ViralCountArgs;

/// A loaded index: k-mer -> the types that carry it (ids into `types`).
pub(crate) struct LoadedIndex {
    pub k: usize,
    pub types: Vec<String>,
    pub kmers: HashMap<u64, Vec<u16>>,
    /// Per type: how many index k-mers it alone carries.
    pub unique_per_type: Vec<usize>,
    /// Record names, and for each k-mer one type alone carries, the records that carry it.
    pub records: Vec<String>,
    pub record_type: Vec<u16>,
    pub kmer_records: HashMap<u64, Vec<u16>>,
    /// Per record: how many k-mers of its type's own it carries.
    pub record_unique: Vec<usize>,
}

pub(crate) fn load_index(path: &Path) -> Result<LoadedIndex> {
    let f =
        std::fs::File::open(path).with_context(|| format!("failed to open {}", path.display()))?;
    let mut k = None;
    let mut types: Vec<String> = Vec::new();
    let mut ids: HashMap<String, u16> = HashMap::new();
    let mut kmers = HashMap::new();
    let mut header = false;
    let mut records: Vec<String> = Vec::new();
    let mut record_type: Vec<u16> = Vec::new();
    let mut rids: HashMap<String, u16> = HashMap::new();
    let mut kmer_records: HashMap<u64, Vec<u16>> = HashMap::new();
    for (i, line) in std::io::BufReader::new(f).lines().enumerate() {
        let line = line.with_context(|| format!("failed to read {}", path.display()))?;
        if let Some(c) = line.strip_prefix('#') {
            if let Some(v) = c.split_whitespace().find_map(|t| t.strip_prefix("k=")) {
                k = Some(v.parse::<usize>().context("bad k= in the index header")?);
            }
            continue;
        }
        if !header {
            if line != "kmer\ttypes\tn_types\trecords" {
                bail!(
                    "{}: not a viral-index TSV (header {line:?})",
                    path.display()
                );
            }
            header = true;
            continue;
        }
        let mut f = line.split('\t');
        let (Some(seq), Some(ts), _, Some(rs)) = (f.next(), f.next(), f.next(), f.next()) else {
            bail!("{} line {}: too few columns", path.display(), i + 1);
        };
        let Some(k) = k else {
            bail!("{}: no k= line before the rows", path.display());
        };
        let mut it = crate::kmer::kmer_iter(seq.as_bytes(), k);
        let (Some((code, _)), None) = (it.next(), it.next()) else {
            bail!(
                "{} line {}: {seq:?} is not one {k}-mer",
                path.display(),
                i + 1
            );
        };
        let mut v = Vec::new();
        for t in ts.split(',') {
            let n = ids.len();
            let id = *ids.entry(t.to_string()).or_insert_with(|| {
                types.push(t.to_string());
                n as u16
            });
            v.push(id);
        }
        if let [t] = v.as_slice() {
            let mut rv = Vec::new();
            for r in rs.split(',') {
                let n = rids.len();
                let id = *rids.entry(r.to_string()).or_insert_with(|| {
                    records.push(r.to_string());
                    record_type.push(*t);
                    n as u16
                });
                if record_type[id as usize] != *t {
                    bail!("{}: record {r} is listed under two types", path.display());
                }
                rv.push(id);
            }
            kmer_records.insert(code, rv);
        }
        if kmers.insert(code, v).is_some() {
            bail!(
                "{} line {}: k-mer {seq} is listed twice",
                path.display(),
                i + 1
            );
        }
    }
    let Some(k) = k else {
        bail!("{}: no k= header line", path.display());
    };
    if kmers.is_empty() {
        bail!("{}: the index has no k-mers", path.display());
    }
    let mut unique_per_type = vec![0usize; types.len()];
    for v in kmers.values() {
        if let [t] = v.as_slice() {
            unique_per_type[*t as usize] += 1;
        }
    }
    let mut record_unique = vec![0usize; records.len()];
    for rv in kmer_records.values() {
        for r in rv {
            record_unique[*r as usize] += 1;
        }
    }
    Ok(LoadedIndex {
        k,
        types,
        kmers,
        unique_per_type,
        records,
        record_type,
        kmer_records,
        record_unique,
    })
}

/// What one read says: the longest unbroken run of index k-mers (any type), and per type the
/// longest unbroken run of k-mers that type alone carries, with those k-mers.
#[derive(Debug, Default, PartialEq, Eq)]
pub(crate) struct ReadHits {
    pub any_run: usize,
    pub type_run: BTreeMap<u16, usize>,
    pub type_kmers: BTreeMap<u16, BTreeSet<u64>>,
}

/// Runs are over consecutive k-mer START positions in the read: a non-ACGT base, or a k-mer
/// not in the index, ends a run.
pub(crate) fn read_hits(idx: &LoadedIndex, seq: &[u8]) -> ReadHits {
    let mut h = ReadHits::default();
    let (mut any, mut last_any) = (0usize, None::<usize>);
    let mut cur: HashMap<u16, (usize, usize)> = HashMap::new(); // type -> (run, last pos)
    for (km, pos) in crate::kmer::kmer_iter(seq, idx.k) {
        let Some(ts) = idx.kmers.get(&km) else {
            continue;
        };
        any = if last_any == Some(pos.wrapping_sub(1)) {
            any + 1
        } else {
            1
        };
        last_any = Some(pos);
        h.any_run = h.any_run.max(any);
        if let [t] = ts.as_slice() {
            let e = cur.entry(*t).or_insert((0, usize::MAX));
            e.0 = if e.1 == pos.wrapping_sub(1) {
                e.0 + 1
            } else {
                1
            };
            e.1 = pos;
            let best = h.type_run.entry(*t).or_insert(0);
            *best = (*best).max(e.0);
            h.type_kmers.entry(*t).or_default().insert(km);
        }
    }
    h
}

/// The record of type `t` that best explains the k-mers seen: the one whose own share of them
/// is highest (ties by record name). Returns (record, its own k-mers, how many were seen,
/// breadth). Breadth against the whole type would be diluted by its sub-lineages, of which a
/// sample carries one.
pub(crate) fn best_record(
    idx: &LoadedIndex,
    t: u16,
    seen: &BTreeSet<u64>,
) -> Option<(String, usize, usize, f64)> {
    let mut hit = vec![0usize; idx.records.len()];
    for km in seen {
        for r in idx.kmer_records.get(km).into_iter().flatten() {
            hit[*r as usize] += 1;
        }
    }
    (0..idx.records.len())
        .filter(|&r| idx.record_type[r] == t && idx.record_unique[r] > 0)
        .map(|r| {
            let tot = idx.record_unique[r];
            (
                idx.records[r].clone(),
                tot,
                hit[r],
                hit[r] as f64 / tot as f64,
            )
        })
        .max_by(|a, b| a.3.total_cmp(&b.3).then(b.0.cmp(&a.0)))
}

#[derive(Default)]
struct Molecule {
    viral: bool,
    typed: BTreeSet<u16>,
    kmers: BTreeMap<u16, BTreeSet<u64>>,
}

/// Run `kintsugi experimental viral-count`.
pub fn run_viral_count(args: &ViralCountArgs) -> Result<()> {
    tracing::warn!("kintsugi experimental viral-count: {RESEARCH_NOTICE}");
    crate::input_check::require_complete(&args.bam, "--bam")?;
    crate::reads_input::require_reference(&args.bam, "--bam", args.reference.as_deref())?;
    let idx = load_index(&args.index)?;
    info!(
        types = idx.types.len(),
        kmers = idx.kmers.len(),
        k = idx.k,
        "viral index loaded"
    );
    let block = args.min_kmer_block;

    let mut reader = crate::reads_input::open(&args.bam, args.reference.as_deref())?;
    let mut rec = bam::Record::new();
    let (mut records, mut fragments, mut skipped) = (0u64, 0u64, 0u64);
    let mut mols: HashMap<Vec<u8>, Molecule> = HashMap::new();
    while let Some(r) = reader.read(&mut rec) {
        r.context("BAM read failed")?;
        let flags = rec.flags();
        if flags & crate::read_policy::ALIGNER_COPY != 0 {
            continue;
        }
        if !crate::read_policy::ReadPolicy::default().is_calling_read(flags) {
            skipped += 1;
            continue;
        }
        records += 1;
        if flags & 0x1 == 0 || flags & 0x40 != 0 {
            fragments += 1;
        }
        let h = read_hits(&idx, &rec.seq().as_bytes());
        if h.any_run == 0 {
            continue;
        }
        let m = mols.entry(rec.qname().to_vec()).or_default();
        m.viral |= h.any_run >= block;
        for (t, run) in &h.type_run {
            if *run >= block {
                m.typed.insert(*t);
            }
        }
        for (t, ks) in h.type_kmers {
            m.kmers.entry(t).or_default().extend(ks);
        }
    }

    let nt = idx.types.len();
    let mut typed = vec![0u64; nt];
    let mut seen: Vec<BTreeSet<u64>> = vec![BTreeSet::new(); nt];
    let (mut viral, mut unassigned, mut multi) = (0u64, 0u64, 0u64);
    for m in mols.values().filter(|m| m.viral) {
        viral += 1;
        match m.typed.len() {
            0 => unassigned += 1,
            1 => {}
            _ => multi += 1,
        }
        for t in &m.typed {
            typed[*t as usize] += 1;
            if let Some(ks) = m.kmers.get(t) {
                seen[*t as usize].extend(ks);
            }
        }
    }
    info!(
        records,
        fragments, viral, unassigned, "viral molecules counted"
    );

    let mut w = crate::out_file::OutFile::create(&args.output)?;
    writeln!(
        w,
        "# kintsugi experimental viral-count v{}: {RESEARCH_NOTICE}",
        env!("CARGO_PKG_VERSION")
    )?;
    writeln!(
        w,
        "# sample={} records={records} fragments={fragments} skipped_flagged={skipped} \
         viral_molecules={viral} unassigned={unassigned} multi_typed={multi} min_kmer_block={block}",
        args.sample_id
    )?;
    writeln!(
        w,
        "sample_id\ttype\tmolecules\tper_million_fragments\ttype_kmers_seen\ttype_kmers\tbest_record\tbest_record_kmers\tbest_record_seen\tbreadth"
    )?;
    let mut order: Vec<usize> = (0..nt).collect();
    order.sort_by(|&a, &b| {
        typed[b]
            .cmp(&typed[a])
            .then(idx.types[a].cmp(&idx.types[b]))
    });
    for t in order {
        let per_m = if fragments > 0 {
            typed[t] as f64 * 1e6 / fragments as f64
        } else {
            0.0
        };
        let tot = idx.unique_per_type[t];
        let (rec, rtot, rseen, br) = best_record(&idx, t as u16, &seen[t])
            .map(|(r, a, b, c)| (r, a.to_string(), b.to_string(), format!("{c:.4}")))
            .unwrap_or(("NA".into(), "NA".into(), "NA".into(), "NA".into()));
        writeln!(
            w,
            "{}\t{}\t{}\t{per_m:.3}\t{}\t{tot}\t{rec}\t{rtot}\t{rseen}\t{br}",
            args.sample_id,
            idx.types[t],
            typed[t],
            seen[t].len()
        )?;
    }
    w.commit()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn index(k: usize, rows: &[(&str, &[u16])], types: &[&str]) -> LoadedIndex {
        let mut kmers = HashMap::new();
        for (s, ts) in rows {
            let (c, _) = crate::kmer::kmer_iter(s.as_bytes(), k).next().unwrap();
            kmers.insert(c, ts.to_vec());
        }
        let mut unique_per_type = vec![0; types.len()];
        for v in kmers.values() {
            if let [t] = v.as_slice() {
                unique_per_type[*t as usize] += 1;
            }
        }
        LoadedIndex {
            k,
            types: types.iter().map(|s| s.to_string()).collect(),
            kmers,
            unique_per_type,
            records: Vec::new(),
            record_type: Vec::new(),
            kmer_records: HashMap::new(),
            record_unique: Vec::new(),
        }
    }

    /// The k-windows of `s`, asserting they are distinct canonical k-mers: a window that is
    /// another's reverse complement would be one index entry and quietly change the fixture.
    fn windows(s: &str, k: usize) -> Vec<String> {
        let ws: Vec<String> = (0..=s.len() - k).map(|i| s[i..i + k].to_string()).collect();
        let canon: BTreeSet<u64> = crate::kmer::kmer_iter(s.as_bytes(), k)
            .map(|(c, _)| c)
            .collect();
        assert_eq!(
            canon.len(),
            ws.len(),
            "fixture {s} repeats a canonical {k}-mer"
        );
        ws
    }

    #[test]
    fn runs_count_consecutive_index_kmers_and_break_at_a_miss() {
        let k = 5;
        let viral = "ACCAGTCGATGGC"; // 9 windows
        let rows: Vec<(String, Vec<u16>)> = windows(viral, k)
            .into_iter()
            .map(|w| (w, vec![0]))
            .collect();
        let rows: Vec<(&str, &[u16])> = rows
            .iter()
            .map(|(s, v)| (s.as_str(), v.as_slice()))
            .collect();
        let idx = index(k, &rows, &["V1"]);
        let h = read_hits(&idx, viral.as_bytes());
        assert_eq!(h.any_run, 9);
        assert_eq!(h.type_run[&0], 9);
        // An N in the middle splits the run.
        let mut broken = viral.to_string();
        broken.replace_range(6..7, "N");
        let h = read_hits(&idx, broken.as_bytes());
        assert!(h.any_run < 9, "{}", h.any_run);
        // A read with no viral sequence has no hits.
        assert_eq!(read_hits(&idx, b"TTTTTTTTTTTT"), ReadHits::default());
    }

    #[test]
    fn breadth_is_against_the_best_matching_record_of_the_type() {
        // V1 has two records, V1_Ref and V1_B1; a sample carrying V1_B1 sees all of B1's own
        // k-mers but few of Ref's. Pooled breadth would be about half; best-record breadth is 1.
        let k = 5;
        let shared = windows("ACCAGTCGATGGC", k); // 9 k-mers carried by both records
        let ref_only = windows("TTGGACATCCGTA", k); // 9 carried by V1_Ref only
        let dir = std::env::temp_dir().join(format!("viral_breadth_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let p = dir.join("idx.tsv");
        let mut t = String::from("# k=5\nkmer\ttypes\tn_types\trecords\n");
        for w in &shared {
            t.push_str(&format!("{w}\tV1\t1\tV1_B1,V1_Ref\n"));
        }
        for w in &ref_only {
            t.push_str(&format!("{w}\tV1\t1\tV1_Ref\n"));
        }
        std::fs::write(&p, t).unwrap();
        let idx = load_index(&p).unwrap();
        std::fs::remove_dir_all(&dir).unwrap();
        let seen: BTreeSet<u64> = shared
            .iter()
            .map(|w| crate::kmer::kmer_iter(w.as_bytes(), k).next().unwrap().0)
            .collect();
        let (rec, tot, hit, br) = best_record(&idx, 0, &seen).unwrap();
        assert_eq!((rec.as_str(), tot, hit), ("V1_B1", 9, 9));
        assert!((br - 1.0).abs() < 1e-12);
        assert_eq!(idx.unique_per_type[0], 18);
    }

    #[test]
    fn a_shared_kmer_extends_the_viral_run_but_not_a_type_run() {
        let k = 5;
        let s = "ACCAGTCGATG"; // 7 windows
        let ws = windows(s, k);
        // windows 0-2 unique to V1, 3 shared by V1 and V2, 4-6 unique to V1
        let ts: Vec<Vec<u16>> = (0..ws.len())
            .map(|i| if i == 3 { vec![0, 1] } else { vec![0] })
            .collect();
        let rows: Vec<(&str, &[u16])> = ws
            .iter()
            .zip(&ts)
            .map(|(w, t)| (w.as_str(), t.as_slice()))
            .collect();
        let idx = index(k, &rows, &["V1", "V2"]);
        let h = read_hits(&idx, s.as_bytes());
        assert_eq!(h.any_run, 7);
        assert_eq!(h.type_run[&0], 3, "the shared k-mer breaks V1's own run");
        assert!(!h.type_run.contains_key(&1));
        assert_eq!(h.type_kmers[&0].len(), 6);
    }
}
