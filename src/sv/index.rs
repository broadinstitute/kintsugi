//! The positional k-mer table the SV scanner reads: every genome-unique panel k-mer with its
//! genomic position and which strand of the reference spells its canonical form there, plus each
//! gene's body sequence (transcript span +- `BODY_PAD`) for base-level extension.
//!
//! Built from the fusion index's `kmers` / `kmer_positions` tables and the reference FASTA only.
//! A k-mer with `genome_copies > 1` is dropped: its stored position is one of several, so a
//! diagonal built on it would mean nothing. A k-mer whose position lies on another chromosome
//! than its gene, or whose recomputed code at that position does not match, is dropped and
//! counted.

use std::collections::HashMap;
use std::path::Path;

use anyhow::{Context, Result};
use duckdb::Connection;

use crate::build_fusion_index::IndexedFasta;

/// K-mer size. The fusion index is built at 23; the loader refuses anything else.
pub(crate) const K: usize = 23;
/// Bases of reference kept either side of a gene's transcript span for extension.
pub(crate) const BODY_PAD: i64 = 1000;

const EMPTY: u64 = u64::MAX;

fn mix(mut x: u64) -> u64 {
    x ^= x >> 33;
    x = x.wrapping_mul(0xff51afd7ed558ccd);
    x ^= x >> 33;
    x = x.wrapping_mul(0xc4ceb9fe1a85ec53);
    x ^ (x >> 33)
}

/// Open-addressing map canonical k-mer -> packed `pos0 | gene << 32 | ref_fwd_is_canonical << 48`.
/// About 16 bytes per slot at load factor <= 1/2; a HashMap would cost several times that.
pub(crate) struct Table {
    keys: Vec<u64>,
    vals: Vec<u64>,
    mask: usize,
}

impl Table {
    fn with_capacity(n: usize) -> Self {
        let cap = (n.max(1) * 2).next_power_of_two();
        Table {
            keys: vec![EMPTY; cap],
            vals: vec![0; cap],
            mask: cap - 1,
        }
    }
    fn insert(&mut self, k: u64, v: u64) {
        let mut i = mix(k) as usize & self.mask;
        loop {
            if self.keys[i] == EMPTY || self.keys[i] == k {
                self.keys[i] = k;
                self.vals[i] = v;
                return;
            }
            i = (i + 1) & self.mask;
        }
    }
    #[inline]
    pub(crate) fn get(&self, k: u64) -> Option<u64> {
        let mut i = mix(k) as usize & self.mask;
        loop {
            let kk = self.keys[i];
            if kk == k {
                return Some(self.vals[i]);
            }
            if kk == EMPTY {
                return None;
            }
            i = (i + 1) & self.mask;
        }
    }
}

/// One panel gene: its annotation span and its body sequence (uppercase reference).
pub(crate) struct Gene {
    pub name: String,
    pub chrom: String,
    /// 0-based genomic coordinate of `seq[0]`.
    pub body_start: i64,
    pub seq: Vec<u8>,
}

impl Gene {
    #[inline]
    pub(crate) fn base(&self, gpos: i64) -> Option<u8> {
        let o = gpos - self.body_start;
        if o < 0 || o as usize >= self.seq.len() {
            None
        } else {
            Some(self.seq[o as usize])
        }
    }
}

pub(crate) struct SvIndex {
    pub table: Table,
    pub genes: Vec<Gene>,
    pub n_kmers: usize,
    pub dropped_multi_copy: usize,
    pub dropped_other_chrom: usize,
    pub dropped_code_mismatch: usize,
}

/// 2-bit forward code of `s` (A=0..T=3, most significant first, the `kmer.rs` convention), or
/// `None` when it contains a non-ACGT base.
fn code(s: &[u8]) -> Option<u64> {
    let mut c = 0u64;
    for &b in s {
        let e = match b | 0x20 {
            b'a' => 0,
            b'c' => 1,
            b'g' => 2,
            b't' => 3,
            _ => return None,
        };
        c = (c << 2) | e;
    }
    Some(c)
}

fn revcomp_code(c: u64, k: usize) -> u64 {
    let mut r = 0u64;
    let mut x = c;
    for _ in 0..k {
        r = (r << 2) | (3 - (x & 3));
        x >>= 2;
    }
    r
}

pub(crate) fn load(index: &Path, fasta: &Path) -> Result<SvIndex> {
    let config = duckdb::Config::default()
        .access_mode(duckdb::AccessMode::ReadOnly)
        .context("duckdb config")?;
    let conn = Connection::open_with_flags(index, config)
        .with_context(|| format!("cannot open fusion index {}", index.display()))?;
    let k: Option<String> = conn
        .query_row("select value from meta where key = 'kmer_size'", [], |r| {
            r.get(0)
        })
        .ok();
    if let Some(k) = k {
        anyhow::ensure!(
            k.trim() == K.to_string(),
            "fusion index k = {k}; experimental sv needs k = {K}"
        );
    }
    let mut fa = IndexedFasta::open(fasta)?;

    // Genes, keyed by their index number (not assumed contiguous).
    let mut stmt = conn.prepare(
        "select gene_index, gene_name, chrom, tx_start, tx_end from genes order by gene_index",
    )?;
    let rows = stmt.query_map([], |r| {
        Ok((
            r.get::<_, u32>(0)?,
            r.get::<_, String>(1)?,
            r.get::<_, String>(2)?,
            r.get::<_, u64>(3)?,
            r.get::<_, u64>(4)?,
        ))
    })?;
    let lens: HashMap<String, usize> = fa.contigs().into_iter().collect();
    let mut genes = Vec::new();
    let mut slot: HashMap<u32, usize> = HashMap::new();
    for row in rows {
        let (gi, name, chrom, s, e) = row?;
        let clen = *lens.get(&chrom).with_context(|| {
            format!(
                "gene {name}: chromosome {chrom} is not in {}",
                fasta.display()
            )
        })? as i64;
        let lo = (s as i64 - BODY_PAD).max(0);
        let hi = (e as i64 + BODY_PAD).min(clen);
        let seq = fa
            .fetch(&chrom, lo as usize, (hi - 1) as usize)?
            .to_ascii_uppercase();
        slot.insert(gi, genes.len());
        genes.push(Gene {
            name,
            chrom,
            body_start: lo,
            seq,
        });
    }

    let n_rows: i64 = conn.query_row("select count(*) from kmers", [], |r| r.get(0))?;
    let mut table = Table::with_capacity(n_rows as usize);
    let mut stmt = conn.prepare(
        "select k.gene_index, k.kmer_hash, k.genome_copies, p.chrom, p.pos \
         from kmers k join kmer_positions p using (kmer_hash)",
    )?;
    let mut rows = stmt.query([])?;
    let (mut kept, mut multi, mut other, mut mismatch) = (0usize, 0usize, 0usize, 0usize);
    while let Some(r) = rows.next()? {
        let gi: u32 = r.get(0)?;
        let h = r.get::<_, i64>(1)? as u64;
        let copies: i32 = r.get(2)?;
        let chrom: String = r.get(3)?;
        let pos: i64 = r.get::<_, i32>(4)? as i64;
        if copies != 1 {
            multi += 1;
            continue;
        }
        let Some(&g) = slot.get(&gi) else { continue };
        let gene = &genes[g];
        if chrom != gene.chrom {
            other += 1;
            continue;
        }
        let o = pos - gene.body_start;
        let fwd = if o >= 0 && (o as usize) + K <= gene.seq.len() {
            code(&gene.seq[o as usize..o as usize + K])
        } else {
            None
        };
        let Some(f) = fwd else {
            mismatch += 1;
            continue;
        };
        let is_fwd = f == h;
        if !is_fwd && revcomp_code(f, K) != h {
            mismatch += 1;
            continue;
        }
        table.insert(h, pos as u64 | ((g as u64) << 32) | ((is_fwd as u64) << 48));
        kept += 1;
    }
    Ok(SvIndex {
        table,
        genes,
        n_kmers: kept,
        dropped_multi_copy: multi,
        dropped_other_chrom: other,
        dropped_code_mismatch: mismatch,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn revcomp_code_matches_the_kmer_convention() {
        let s = b"ACGTTGCAACGTTGCAACGTTGC";
        let rc: Vec<u8> = s
            .iter()
            .rev()
            .map(|b| match b {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                _ => b'A',
            })
            .collect();
        assert_eq!(revcomp_code(code(s).unwrap(), K), code(&rc).unwrap());
    }

    #[test]
    fn the_table_returns_what_was_inserted() {
        let mut t = Table::with_capacity(4);
        t.insert(7, 70);
        t.insert(9, 90);
        assert_eq!(t.get(7), Some(70));
        assert_eq!(t.get(9), Some(90));
        assert_eq!(t.get(8), None);
    }
}
