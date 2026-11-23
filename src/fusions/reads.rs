//! BAM-record utilities for the fusion caller: aux-tag readers, QNAME-UMI parsing,
//! soft-clip geometry, gene containment by alignment start, pool-FASTQ emission, and
//! reverse-complement. Everything here is record-level and stateless — the seam between
//! "what does this record say" and every pass that consumes records.

use std::collections::HashMap;

use anyhow::{bail, Context, Result};
use rust_htslib::bam;

use crate::cli::FusionsArgs;
use crate::fusion_index::FusionIndex;

/// The evidence-BAM tags this program writes (docs/OUTPUTS.md, "Evidence BAM"): pass 1's `FX`
/// (the pair), `FL` (the read's layout track) and `FM` (its mate's), the second pass's `XC`
/// (recruit composition) and the breakend merge's `BK` (breakend membership).
///
/// Each describes one run. An input can carry them (a re-run over an earlier evidence BAM), and a
/// copied record that kept them would present that run's labels, recruits and memberships as
/// this run's, so every step that copies a source record into the evidence BAM strips them
/// first ([`strip_evidence_tags`]) and then adds this run's own. Every other tag (`RX`, the
/// aligner's) passes through.
pub(crate) const EVIDENCE_TAGS: [&[u8; 2]; 5] = [b"FX", b"FL", b"FM", b"XC", b"BK"];

/// Remove every [`EVIDENCE_TAGS`] tag from a record copied out of the input.
pub(crate) fn strip_evidence_tags(record: &mut bam::Record) {
    for tag in EVIDENCE_TAGS {
        // Repeated: a malformed input could carry a tag twice, and `remove_aux` takes one.
        while record.remove_aux(tag).is_ok() {}
    }
}

/// A read's `SA:Z:` tag as an owned string, if present.
pub(super) fn read_sa_tag(record: &bam::Record) -> Option<String> {
    match record.aux(b"SA") {
        Ok(bam::record::Aux::String(s)) => Some(s.to_string()),
        _ => None,
    }
}

/// Read an integer-typed BAM aux tag (any of the six integer `Aux` variants) as `i64`, or
/// `None` if the tag is absent or a different type. Shared by `read_xv_tag` (which supplies
/// the XV-specific "1 means untouched" default) and the HTML-report/junction-caller
/// second-pass scan (which wants a real `None`, not a manufactured default, so it can
/// distinguish "no tag" from "tag present with value 1").
/// A string aux tag (`RX`, `MI`, ...), or `None` when absent or not a string.
/// The UMI a read carries in its NAME, for data whose pipeline never wrote an `RX` tag.
///
/// bcl-convert and umi_tools both append the UMI to the QNAME as a final colon-delimited
/// field; on such data every molecule-counting feature of this caller was silently inert
/// (`n_umis=NA`), and one PCR family spanning a chimeric junction scored as three independent
/// molecules -- 3 footprints, over the support floor, a false positive built out of one
/// physical fragment.
///
/// STRICT on purpose: only the duplex `BASES+BASES` form is accepted. A parsed "UMI" can only
/// ever LOWER `independent()`, so misreading a name field as a UMI deletes true positives --
/// the failure this caller cannot afford. Consensus-read names (`..._1+consensus_read_TGG`)
/// carry digits and underscores in the left part and are rejected; coordinates are numeric and
/// are rejected; a single-UMI suffix with no `+` is NOT accepted until data that needs it
/// shows up, because nothing proven needs it yet.
/// Whether a sample's QNAME-derived "UMIs" are actually a sample barcode: many records, one
/// value. A UMI's whole job is to vary; twenty-plus reads sharing one tag is an index sequence.
/// The two strand orders of a duplex UMI are two distinct RAW values, so real duplex data --
/// even a single-molecule sample -- does not trip this.
pub(super) fn qname_umi_is_barcode(n_records: usize, n_distinct: usize) -> bool {
    n_records >= 20 && n_distinct == 1
}

pub(super) fn qname_umi(qname: &[u8]) -> Option<String> {
    qname_umi_raw(qname).map(|u| String::from_utf8_lossy(u).into_owned())
}

/// [`qname_umi`] without the copy: the name's UMI field as it sits in the name. Pass 1 asks this
/// of every record it reads (`molecules::UmiCensus`), so it allocates nothing.
pub(super) fn qname_umi_raw(qname: &[u8]) -> Option<&[u8]> {
    let tail = qname.rsplit(|&b| b == b':').next()?;
    let (a, b) = {
        let mut it = tail.split(|&b| b == b'+');
        let (a, b, rest) = (it.next()?, it.next()?, it.next());
        if rest.is_some() {
            return None;
        }
        (a, b)
    };
    let base = |p: &[u8]| {
        !p.is_empty()
            && p.iter()
                .all(|c| matches!(c, b'A' | b'C' | b'G' | b'T' | b'N'))
    };
    if base(a) && base(b) {
        Some(tail)
    } else {
        None
    }
}

/// The record's `RX` UMI, `None` when the tag is absent OR EMPTY. An empty `RX:Z:` names no
/// molecule, so every UMI reader treats it as no tag: the read-name UMI is then used when the
/// name carries one, exactly as for an untagged record. *Change after v0.1.26 (audit 7 D2-5):*
/// an empty `RX` was read as a tag, so it blocked the read-name fallback and the census
/// reported the sample's tags as coming from `RX`.
pub(super) fn rx_umi(record: &bam::Record) -> Option<String> {
    aux_str(record, b"RX").filter(|u| !u.is_empty())
}

/// The record's molecule tag as observed (raw, not normalised): a non-empty `RX` ([`rx_umi`]),
/// else a sequenced UMI in the read name's last field ([`qname_umi`]).
pub(super) fn umi_tag(record: &bam::Record) -> Option<String> {
    rx_umi(record).or_else(|| qname_umi(record.qname()))
}

pub(super) fn aux_str(record: &bam::Record, tag: &[u8]) -> Option<String> {
    match record.aux(tag) {
        Ok(bam::record::Aux::String(v)) => Some(v.to_string()),
        _ => None,
    }
}

pub(super) fn aux_int(record: &bam::Record, tag: &[u8]) -> Option<i64> {
    match record.aux(tag) {
        Ok(bam::record::Aux::I32(v)) => Some(v as i64),
        Ok(bam::record::Aux::U32(v)) => Some(v as i64),
        Ok(bam::record::Aux::I16(v)) => Some(v as i64),
        Ok(bam::record::Aux::U16(v)) => Some(v as i64),
        Ok(bam::record::Aux::I8(v)) => Some(v as i64),
        Ok(bam::record::Aux::U8(v)) => Some(v as i64),
        _ => None,
    }
}

/// PCR/consensus duplicate-family size from the `XV` tag, or 1 when the tag is absent or
/// not an integer. This is the family size used by the chimeric-noise / singleton analysis.
pub(super) fn read_xv_tag(record: &bam::Record) -> i64 {
    aux_int(record, b"XV").unwrap_or(1)
}

/// True when read start `pos` (0-based) on `chrom` falls within gene `g`'s 0-based half-open
/// transcript body. False for a legacy index without tx coords (`has_strand == false`) or an
/// out-of-range gene index. Membership is by alignment start only (matches the existing
/// spanning-read gene containment logic).
pub(super) fn gene_contains<HS: std::hash::BuildHasher + Sync>(
    index: &FusionIndex<HS>,
    g: u32,
    chrom: &str,
    pos: i64,
) -> bool {
    let i = g as usize;
    index.has_strand
        && index.gene_chroms.get(i).is_some_and(|c| c == chrom)
        && index.gene_tx_start.get(i).is_some_and(|&s| pos >= s)
        && index.gene_tx_end.get(i).is_some_and(|&e| pos < e)
}

/// Which of a fragment's two genes this specific read aligns within (by chrom + tx bounds),
/// or "?" when it maps outside both (off-locus co-capture) or the index lacks tx coords.
pub(super) fn read_gene_name<HS: std::hash::BuildHasher + Sync>(
    record: &bam::Record,
    ga: u32,
    gb: u32,
    tnames: &[String],
    index: &FusionIndex<HS>,
) -> String {
    let tid = record.tid();
    if tid < 0 {
        return "?".to_string();
    }
    let Some(chrom) = tnames.get(tid as usize) else {
        return "?".to_string();
    };
    let pos = record.pos();
    if gene_contains(index, ga, chrom, pos) {
        index.gene_names[ga as usize].clone()
    } else if gene_contains(index, gb, chrom, pos) {
        index.gene_names[gb as usize].clone()
    } else {
        "?".to_string()
    }
}

/// Leading and trailing soft-clip lengths of a CIGAR.
pub(super) fn soft_clip_lengths(cig: &bam::record::CigarStringView) -> (u32, u32) {
    let n = cig.len();
    if n == 0 {
        return (0, 0); // mapped record with an absent CIGAR ('*') — no clips, avoid an index panic
    }
    let lead = match cig[0] {
        bam::record::Cigar::SoftClip(x) => x,
        _ => 0,
    };
    let trail = match cig[n - 1] {
        bam::record::Cigar::SoftClip(x) => x,
        _ => 0,
    };
    (lead, trail)
}

/// The clipped bases at the junction, ordered junction-adjacent-base FIRST (so an anchored
/// compare against a junction-anchored reference frame starts in phase). A leading clip's
/// junction base is its last base (reverse it); a trailing clip is already junction-first.
pub(super) fn junction_first_clip(seq: &[u8], lead_at: bool, lead: u32, trail: u32) -> Vec<u8> {
    if lead_at {
        let end = (lead as usize).min(seq.len());
        let mut v = seq[..end].to_vec();
        v.reverse();
        v
    } else {
        let start = seq.len().saturating_sub(trail as usize);
        seq[start..].to_vec()
    }
}

/// `--fusion-pool-pair` as gene indices, validated against the index.
///
/// Order-insensitive, because the pair key is an ordering the caller chose and a user naming a fusion
/// writes it 5'->3' or however the literature does.
pub(super) fn resolve_pool_pair<HS: std::hash::BuildHasher + Sync>(
    args: &FusionsArgs,
    index: &FusionIndex<HS>,
) -> Result<Option<(u32, u32)>> {
    match (&args.fusion_pool_fastq, &args.fusion_pool_pair) {
        (None, None) => Ok(None),
        (Some(_), None) => bail!("--fusion-pool-fastq needs --fusion-pool-pair GENE_A::GENE_B"),
        (None, Some(_)) => bail!("--fusion-pool-pair does nothing without --fusion-pool-fastq"),
        (Some(_), Some(spec)) => {
            let (a, b) = spec.split_once("::").with_context(|| {
                format!("--fusion-pool-pair must be GENE_A::GENE_B, got {spec}")
            })?;
            let find = |name: &str| -> Result<u32> {
                index
                    .gene_names
                    .iter()
                    .position(|g| g.eq_ignore_ascii_case(name))
                    .map(|i| i as u32)
                    .with_context(|| format!("gene {name} is not in this index"))
            };
            let (ia, ib) = (find(a)?, find(b)?);
            // PAIR_KEY order: the pool is keyed on the sorted pair, so both spellings of the
            // fusion find it.
            Ok(Some((ia.min(ib), ia.max(ib))))
        }
    }
}

/// One pool record as FASTQ, in the orientation it was sequenced in.
pub(super) fn write_pool_record(
    w: &mut impl std::io::Write,
    record: &bam::Record,
    mate: u8,
    seen: &mut HashMap<(Vec<u8>, u8), usize>,
) -> Result<()> {
    // BAM stores SEQ reference-forward. An assembler handed that is assembling a coordinate
    // system, not a molecule, so reverse-strand records go back to the read's own orientation --
    // and the qualities with them, or every base carries its neighbour's score.
    let (seq, qual) = if record.is_reverse() {
        let mut q = record.qual().to_vec();
        q.reverse();
        (revcomp(&record.seq().as_bytes()), q)
    } else {
        (record.seq().as_bytes(), record.qual().to_vec())
    };
    let n = seen.entry((record.qname().to_vec(), mate)).or_insert(0);
    *n += 1;
    let suffix = if *n > 1 {
        format!("_{n}")
    } else {
        String::new()
    };
    let name = String::from_utf8_lossy(record.qname());
    writeln!(w, "@{name}/{mate}{suffix}")?;
    w.write_all(&seq)?;
    // BAM quality is raw Phred; FASTQ wants it offset by 33.
    let ascii: Vec<u8> = qual.iter().map(|&q| q.saturating_add(33)).collect();
    writeln!(w, "\n+")?;
    w.write_all(&ascii)?;
    writeln!(w)?;
    Ok(())
}

pub(crate) fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|&b| match b.to_ascii_uppercase() {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            x => x,
        })
        .collect()
}

#[cfg(test)]
mod qname_umi_tests {
    use super::qname_umi;

    #[test]
    fn accepts_the_duplex_suffix_and_nothing_speculative() {
        // The shape that motivated this: bcl-convert's duplex UMI as the QNAME's last field.
        let q = b"LH00760:433:23TCWCLT4:7:2117:12415:14270:GGT+CAA";
        assert_eq!(qname_umi(q).as_deref(), Some("GGT+CAA"));
        // Coordinates are numeric: a name with no UMI must parse as no UMI, not as one.
        assert_eq!(qname_umi(b"LH00760:433:FC:7:2117:12415:14270"), None);
        // Consensus-read names carry digits and underscores around their '+'; a misparse here
        // would hand every consensus read a fake shared "UMI" and delete real calls.
        assert_eq!(
            qname_umi(b"X:AGG_12_40563747_12_40563866_1+consensus_read_TGG"),
            None
        );
        // Two '+' is not the duplex form.
        assert_eq!(qname_umi(b"x:y:AAA+CCC+GGG"), None);
        // N is a base call (a failed one), not a disqualifier.
        assert_eq!(qname_umi(b"x:y:GGN+CAA").as_deref(), Some("GGN+CAA"));
        // Empty halves are not UMIs.
        assert_eq!(qname_umi(b"x:y:+CAA"), None);
        assert_eq!(qname_umi(b"x:y:GGT+"), None);
    }
}

#[cfg(test)]
mod qname_barcode_guard_tests {
    use super::qname_umi_is_barcode;

    #[test]
    fn one_value_over_many_records_is_a_barcode_and_nothing_else_is() {
        assert!(qname_umi_is_barcode(20, 1));
        assert!(qname_umi_is_barcode(50000, 1));
        // A duplex UMI seen from both strands is TWO raw values -- one molecule, not a barcode.
        assert!(!qname_umi_is_barcode(50000, 2));
        // Too few records to say anything: a pair with three fragments sharing a real UMI is
        // exactly the false positive the UMI path exists to catch, and must stay caught.
        assert!(!qname_umi_is_barcode(19, 1));
    }
}
