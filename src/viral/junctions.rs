//! `kintsugi experimental viral-junctions`: where viral sequence in a read stops and other DNA
//! begins. Research use only. Not validated. Step 1 of integration-site calling: it finds and
//! counts the joins; placing the other side in the human genome is a later step.
//!
//! Per read (only SEQ is read): the longest unbroken run of viral index k-mers (at least
//! `--min-kmer-block`) is the read's viral segment. The read is turned so that the segment reads
//! along the viral genome's forward strand. Each side of the segment with at least
//! `--min-foreign` bases and NO viral index k-mer at all is a candidate join: a stretch with any
//! viral k-mer is viral sequence the run broke on (a sequencing error, a lineage variant), not
//! another molecule's DNA.
//!
//! A join is named by its viral type, the viral base at its wall (1-based, in the type's position
//! record: its first record in --viral-fasta, normally its reference genome), and the side the
//! other DNA is on: `+` after the wall (higher viral positions), `-` before it. Bases the two
//! sides share at the join (microhomology) cannot be assigned by the read; they go to the viral
//! side, so the wall is the last base the viral genome explains. Joins are
//! clustered on those three, counting molecules (read names) and reads. For each cluster it also
//! counts the distinct partner sequences (the first --partner-prefix bases of the other side,
//! next to the wall): a real integration joins a viral wall to one human locus, so one wall with
//! many partners is the pattern of chimeras formed in the library, not integration.
//!
//! Not yet: placing the partner in the human genome, telling vector backbone from human, and a
//! molecule floor. Every join this finds is a candidate.

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::io::Write;

use anyhow::{bail, Context, Result};
use rust_htslib::bam::{self, Read};
use tracing::info;

use super::count::{load_index, LoadedIndex};
use super::RESEARCH_NOTICE;
use crate::cli::ViralJunctionsArgs;

fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|b| match b | 0x20 {
            b'a' => b'T',
            b'c' => b'G',
            b'g' => b'C',
            b't' => b'A',
            _ => b'N',
        })
        .collect()
}

/// Viral coordinates: canonical k-mer -> (type id, 0-based start in that type's position record,
/// genome length, forward). Only k-mers that occur once in the record are mapped.
pub(crate) struct Positions {
    pub map: HashMap<u64, (u16, u32, u32, bool)>,
    pub records: Vec<String>, // position record name per type id
}

pub(crate) fn positions(
    idx: &LoadedIndex,
    records: &[super::Record],
    type_map: Option<&HashMap<String, String>>,
) -> Positions {
    let mut first: BTreeMap<u16, &super::Record> = BTreeMap::new();
    for r in records {
        let t = super::type_of(&r.name, type_map);
        if let Some(id) = idx.types.iter().position(|x| *x == t) {
            first.entry(id as u16).or_insert(r);
        }
    }
    let mut names = vec![String::new(); idx.types.len()];
    let mut seen: HashMap<u64, Option<(u16, u32, u32, bool)>> = HashMap::new();
    for (t, r) in &first {
        names[*t as usize] = r.name.clone();
        let len = r.seq.len();
        let mut seq = r.seq.clone();
        if len >= idx.k {
            seq.extend_from_slice(&r.seq[..idx.k - 1]); // circular join, as the index
        }
        for (km, pos, fwd) in crate::kmer::kmer_iter_stranded(&seq, idx.k) {
            if !idx.kmers.contains_key(&km) {
                continue;
            }
            seen.entry(km)
                .and_modify(|e| *e = None)
                .or_insert(Some((*t, pos as u32, len as u32, fwd)));
        }
    }
    Positions {
        map: seen
            .into_iter()
            .filter_map(|(k, v)| v.map(|v| (k, v)))
            .collect(),
        records: names,
    }
}

/// One join seen in one read.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Join {
    pub ty: u16,
    /// 1-based viral base at the wall (the last viral base before the other DNA).
    pub wall: u32,
    /// `true`: the other DNA is after the wall (`+`, higher viral positions).
    pub after: bool,
    /// The other DNA as it lies on the viral genome's forward strand.
    pub partner: Vec<u8>,
}

impl Join {
    /// The `n` partner bases nearest the wall, or `None` when the partner is shorter.
    pub fn prefix(&self, n: usize) -> Option<&[u8]> {
        if self.partner.len() < n {
            None
        } else if self.after {
            Some(&self.partner[..n])
        } else {
            Some(&self.partner[self.partner.len() - n..])
        }
    }
}

/// The joins in one read: at most one per side of its longest viral run.
pub(crate) fn read_joins(
    idx: &LoadedIndex,
    pos: &Positions,
    seq: &[u8],
    min_block: usize,
    min_foreign: usize,
) -> Vec<Join> {
    let k = idx.k;
    let n = seq.len();
    // (read offset, canonical k-mer, read's own spelling is canonical)
    let hits: Vec<(usize, u64, bool)> = crate::kmer::kmer_iter_stranded(seq, k)
        .filter(|(km, _, _)| idx.kmers.contains_key(km))
        .map(|(km, p, f)| (p, km, f))
        .collect();
    let (mut best, mut cur) = ((0usize, 0usize), (0usize, 0usize));
    for i in 0..hits.len() {
        cur = if i > 0 && hits[i - 1].0 + 1 == hits[i].0 {
            (cur.0, i)
        } else {
            (i, i)
        };
        if cur.1 - cur.0 > best.1 - best.0 {
            best = cur;
        }
    }
    if hits.is_empty() || best.1 - best.0 + 1 < min_block {
        return Vec::new();
    }
    let run = &hits[best.0..=best.1];
    // Mapped k-mers of the run: (read offset, type, viral start, genome length, read runs along
    // the viral forward strand here).
    let mapped: Vec<(usize, u16, i64, i64, bool)> = run
        .iter()
        .filter_map(|(p, km, read_canon)| {
            let (t, vs, len, rec_canon) = pos.map.get(km)?;
            Some((*p, *t, *vs as i64, *len as i64, read_canon == rec_canon))
        })
        .collect();
    let Some(&(_, ty, _, len, _)) = mapped.first() else {
        return Vec::new();
    };
    let votes = |f: bool| mapped.iter().filter(|m| m.1 == ty && m.4 == f).count();
    let (fv, rv) = (votes(true), votes(false));
    if fv == rv {
        return Vec::new();
    }
    let read_fwd = fv > rv;
    // Viral 0-based coordinate of read base r, from the nearest consistent mapped k-mer.
    let coord = |r: usize| -> Option<i64> {
        let m = mapped
            .iter()
            .filter(|m| m.1 == ty && m.4 == read_fwd)
            .min_by_key(|m| (m.0 as i64 - r as i64).abs())?;
        let d = r as i64 - m.0 as i64;
        let c = if read_fwd {
            m.2 + d
        } else {
            m.2 + (k as i64 - 1) - d
        };
        Some(c.rem_euclid(len))
    };
    let a = run[0].0; // first read base of the viral segment
    let b = run[run.len() - 1].0 + k - 1; // last read base
    let clean = |lo: usize, hi: usize| -> bool {
        hi > lo && hi - lo >= min_foreign && !hits.iter().any(|(p, _, _)| *p + k > lo && *p < hi)
    };
    // On the viral forward strand: the part before the segment and the part after it, each with
    // the read base at its wall.
    let (before, after) = if read_fwd {
        (
            (clean(0, a), a, seq[..a].to_vec()),
            (clean(b + 1, n), b, seq[b + 1..].to_vec()),
        )
    } else {
        (
            (clean(b + 1, n), b, revcomp(&seq[b + 1..])),
            (clean(0, a), a, revcomp(&seq[..a])),
        )
    };
    let mut out = Vec::new();
    for (is_after, (ok, wall_base, partner)) in [(false, before), (true, after)] {
        if ok {
            if let Some(c) = coord(wall_base) {
                out.push(Join {
                    ty,
                    wall: (c + 1) as u32,
                    after: is_after,
                    partner,
                });
            }
        }
    }
    out
}

/// Run `kintsugi experimental viral-junctions`.
pub fn run_viral_junctions(args: &ViralJunctionsArgs) -> Result<()> {
    tracing::warn!("kintsugi experimental viral-junctions: {RESEARCH_NOTICE}");
    crate::input_check::require_complete(&args.bam, "--bam")?;
    crate::reads_input::require_reference(&args.bam, "--bam", args.reference.as_deref())?;
    let idx = load_index(&args.index)?;
    let records = super::read_fasta(&args.viral_fasta)?;
    let type_map = args
        .type_map
        .as_deref()
        .map(super::read_type_map)
        .transpose()?;
    let pos = positions(&idx, &records, type_map.as_ref());
    if pos.map.is_empty() {
        bail!("no index k-mer maps to a position in --viral-fasta: is it the FASTA the index was built from?");
    }
    info!(mapped_kmers = pos.map.len(), "viral positions loaded");

    // (type, wall, after) -> (molecules, reads, partner prefix -> molecules, longest partner)
    type Key = (u16, u32, bool);
    #[derive(Default)]
    struct Cluster {
        molecules: BTreeSet<Vec<u8>>,
        reads: u64,
        partners: BTreeMap<Vec<u8>, BTreeSet<Vec<u8>>>,
        longest: Vec<u8>,
    }
    let mut clusters: BTreeMap<Key, Cluster> = BTreeMap::new();
    let mut reader = crate::reads_input::open(&args.bam, args.reference.as_deref())?;
    let mut rec = bam::Record::new();
    let (mut records_n, mut joined_reads) = (0u64, 0u64);
    while let Some(r) = reader.read(&mut rec) {
        r.context("BAM read failed")?;
        let flags = rec.flags();
        if flags & crate::read_policy::ALIGNER_COPY != 0
            || !crate::read_policy::ReadPolicy::default().is_calling_read(flags)
        {
            continue;
        }
        records_n += 1;
        let seq = rec.seq().as_bytes();
        let joins = read_joins(&idx, &pos, &seq, args.min_kmer_block, args.min_foreign);
        if !joins.is_empty() {
            joined_reads += 1;
        }
        for j in joins {
            let c = clusters.entry((j.ty, j.wall, j.after)).or_default();
            c.molecules.insert(rec.qname().to_vec());
            c.reads += 1;
            if let Some(pre) = j.prefix(args.partner_prefix) {
                c.partners
                    .entry(pre.to_vec())
                    .or_default()
                    .insert(rec.qname().to_vec());
            }
            if j.partner.len() > c.longest.len() {
                c.longest = j.partner;
            }
        }
    }
    info!(
        records = records_n,
        joined_reads,
        clusters = clusters.len(),
        "viral joins found"
    );

    let mut rows: Vec<(&Key, &Cluster)> = clusters.iter().collect();
    rows.sort_by(|a, b| {
        b.1.molecules
            .len()
            .cmp(&a.1.molecules.len())
            .then(a.0.cmp(b.0))
    });
    let mut w = crate::out_file::OutFile::create(&args.output)?;
    writeln!(
        w,
        "# kintsugi experimental viral-junctions v{}: {RESEARCH_NOTICE} Candidates only: the partner \
         is not yet placed in the human genome.",
        env!("CARGO_PKG_VERSION")
    )?;
    writeln!(
        w,
        "# sample={} records={records_n} joined_reads={joined_reads} min_kmer_block={} \
         min_foreign={} partner_prefix={}",
        args.sample_id, args.min_kmer_block, args.min_foreign, args.partner_prefix
    )?;
    writeln!(
        w,
        "sample_id\ttype\tposition_record\tviral_wall\tpartner_side\tmolecules\treads\t\
         distinct_partners\ttop_partner_molecules\tpartner_seq"
    )?;
    for ((t, wall, after), c) in rows {
        let top = c.partners.values().map(|s| s.len()).max().unwrap_or(0);
        writeln!(
            w,
            "{}\t{}\t{}\t{wall}\t{}\t{}\t{}\t{}\t{top}\t{}",
            args.sample_id,
            idx.types[*t as usize],
            pos.records[*t as usize],
            if *after { "+" } else { "-" },
            c.molecules.len(),
            c.reads,
            c.partners.len(),
            String::from_utf8_lossy(&c.longest)
        )?;
    }
    w.commit()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A fixed pseudo-random sequence (no `rand` dependency in tests).
    fn seq(n: usize, seed: u64) -> Vec<u8> {
        let mut x = seed;
        (0..n)
            .map(|_| {
                x = x
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                b"ACGT"[(x >> 33) as usize % 4]
            })
            .collect()
    }

    const K: usize = 11;

    fn setup() -> (LoadedIndex, Positions, Vec<u8>, Vec<u8>) {
        let v = seq(160, 7);
        let mut h = seq(80, 99);
        // No accidental microhomology at the walls the tests build (h then v[40..], v[..100]
        // then h): a shared base there would rightly move the wall onto the viral side.
        let other = |b: u8| if b == b'A' { b'C' } else { b'A' };
        if h[39] == v[39] {
            h[39] = other(v[39]);
        }
        if h[0] == v[100] {
            h[0] = other(v[100]);
        }
        let rec = super::super::Record {
            name: "V1_Ref".into(),
            seq: v.clone(),
        };
        let built = super::super::build(std::slice::from_ref(&rec), K, true, None, |_| false);
        let kmers: HashMap<u64, Vec<u16>> =
            built.entries.keys().map(|km| (*km, vec![0u16])).collect();
        // the test needs the human stretch to share no k-mer with the virus
        assert!(crate::kmer::kmer_iter(&h, K).all(|(km, _)| !kmers.contains_key(&km)));
        let idx = LoadedIndex {
            k: K,
            types: vec!["V1".into()],
            kmers,
            unique_per_type: vec![0],
            records: Vec::new(),
            record_type: Vec::new(),
            kmer_records: HashMap::new(),
            record_unique: Vec::new(),
        };
        let pos = positions(&idx, &[rec], None);
        (idx, pos, v, h)
    }

    fn cat(a: &[u8], b: &[u8]) -> Vec<u8> {
        [a, b].concat()
    }

    #[test]
    fn a_join_after_the_wall_is_found_in_either_read_orientation() {
        let (idx, pos, v, h) = setup();
        let read = cat(&v[40..100], &h[..40]);
        let want = vec![Join {
            ty: 0,
            wall: 100,
            after: true,
            partner: h[..40].to_vec(),
        }];
        assert_eq!(read_joins(&idx, &pos, &read, 5, 30), want);
        assert_eq!(read_joins(&idx, &pos, &revcomp(&read), 5, 30), want);
    }

    #[test]
    fn a_join_before_the_wall_is_found_in_either_read_orientation() {
        let (idx, pos, v, h) = setup();
        let read = cat(&h[..40], &v[40..100]);
        let want = vec![Join {
            ty: 0,
            wall: 41,
            after: false,
            partner: h[..40].to_vec(),
        }];
        assert_eq!(read_joins(&idx, &pos, &read, 5, 30), want);
        assert_eq!(read_joins(&idx, &pos, &revcomp(&read), 5, 30), want);
        assert_eq!(want[0].prefix(20), Some(&h[20..40]), "nearest the wall");
    }

    #[test]
    fn viral_reads_short_tails_and_viral_deletions_are_not_joins() {
        let (idx, pos, v, h) = setup();
        // all viral, including across the circular start/end join
        assert!(read_joins(&idx, &pos, &v[10..110], 5, 30).is_empty());
        let wrap = cat(&v[130..], &v[..40]);
        assert!(read_joins(&idx, &pos, &wrap, 5, 30).is_empty());
        // a tail shorter than --min-foreign
        assert!(read_joins(&idx, &pos, &cat(&v[40..100], &h[..20]), 5, 30).is_empty());
        // a viral deletion: the far side is viral sequence, not another molecule's DNA
        assert!(read_joins(&idx, &pos, &cat(&v[20..80], &v[100..150]), 5, 30).is_empty());
    }
}
