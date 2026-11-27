//! Molecule identity for single-gene junction evidence: which reads are copies of one physical
//! molecule, and how many independent molecules a junction rests on.
//!
//! Used by the named-breakend support in `named.rs` and by breakend chaining's arm count
//! (`breakends::run`, which every breakend floor and the per-gene cap read). It is the pair
//! path's `ContigEvidence::independent` rule asked of a one-gene junction: the same two counts and
//! the same smaller of them, over the same footprint, the union of the projected extents of every
//! read of the fragment that places (there on the junction's contig, here on the junction's
//! [`Arm`]). The same tag
//! and footprint, applied as a partition (by exact tag, else by footprint, never across the two),
//! group a pair's assembly pool into molecules before assembly ([`assembly_molecules`]), and each
//! molecule into the ends it was read from ([`assembly_observations`]), so k-mer coverage counts
//! observations. The rule:
//!
//! - **tag** = the raw `RX` UMI as sequenced, with the halves of a duplex UMI sorted
//!   (`normalise_umi`) so both strands of one molecule agree. A bcl-convert style UMI in the
//!   read name's last colon field is accepted when there is no `RX` (a sequenced UMI either
//!   way). An empty `RX` is no `RX` (*change after v0.1.26, audit 7 D2-5:* it blocked the
//!   read-name fallback). Never the consensus caller's read name: it embeds the aligner's coordinates, and one
//!   chimeric molecule, having no stable alignment, arrives as several "consensus" reads with
//!   one UMI and different names.
//! - **footprint** = the WHOLE fragment's projected extent in junction-relative coordinates: a
//!   junction read oriented gene-left with its first foreign base at index `j` occupies
//!   `[-j, len - j)` (its own sequence places it), and each of the fragment's other reads that
//!   places on the junction's [`Arm`] by k-mers (at least `MIN_SPANNING_ANCHOR_KMERS` agreeing,
//!   either strand, as the pair path places a read on its contig) widens it to where that read
//!   sits. Two fragments could be one molecule when both ends agree within `DUP_WINDOW`; the
//!   count is of fragments no two of which could be (the pair path's `footprint_diversity`).
//!   From the junction reads alone, fixed-length reads that start within `DUP_WINDOW` of each
//!   other share one footprint whatever their mates say, so distinct molecules collapsed into one
//!   (*change after v0.1.26, audit 6 RPT-5:* breakend and named counts took the junction reads'
//!   extents only, which is NOT the pair path's rule). A mate that does not place (it lies past
//!   the arm, or the arm has no sequence there) adds nothing: the footprint is then the junction
//!   reads' alone, as before.
//! - **independent** = min(distinct footprints, distinct tags + untagged fragments); with no
//!   tag anywhere, footprints alone.
//!
//! Nothing here reads an alignment field. The fragment name groups a fragment's own reads
//! (both reads of a pair share it); it is never parsed.

use std::collections::HashMap;

use rust_htslib::bam;

use crate::fusion_junctions::{
    footprint_diversity, normalise_umi, umi_diversity, MoleculeFootprint,
};

/// The molecule tag of one record: a non-empty `RX` first, else a sequenced UMI in the read
/// name's last colon field (`reads::umi_tag`; an empty `RX` is no tag, audit 7 D2-5);
/// normalised; empty when the record carries none.
pub(crate) fn record_umi(record: &bam::Record) -> String {
    super::reads::umi_tag(record)
        .map(|u| normalise_umi(&u))
        .unwrap_or_default()
}

/// [`record_umi`], and whether it came from the read name (no non-empty `RX`).
pub(crate) fn record_umi_and_source(record: &bam::Record) -> (String, bool) {
    let from_name = super::reads::rx_umi(record).is_none();
    (record_umi(record), from_name)
}

/// Where a sample's molecule tags come from, counted over every calling record pass 1 reads, and
/// the ONE decision on whether a read-name "UMI" is really a sample barcode.
///
/// A sample barcode suffixed onto every read name has the `BASES+BASES` shape of a UMI; read as
/// one it collapses every molecule count to about one and fails every call on support. A UMI's
/// whole job is to vary, so a name value that never varies across many records is a barcode
/// (`reads::qname_umi_is_barcode`), and every name-derived tag is then ignored (those records
/// count as untagged, by footprint alone — the pre-UMI behaviour, strictly more permissive).
///
/// The decision is made ONCE, here, on RAW values, over the whole sample. It used to be re-made by
/// each counter on its own records, on NORMALISED values: breakends and naming over their candidate
/// subset, the second pass over its recruits. Normalising sorts a duplex UMI's halves so the two
/// strands of one molecule agree — which is exactly what made one molecule's family look like a
/// barcode: a cluster of 20+ records of a single molecule normalises to one value, the guard
/// fired, the tag was dropped, and the copies counted by footprint as many independent molecules.
/// On raw values the two strand orders of a real duplex UMI are two values, so real duplex data —
/// even a single-molecule sample — never trips it; and sample-wide, a cluster cannot decide for
/// itself what the sample's names mean.
///
/// Never a reason to refuse input: data without `RX` is supported, and qc.json discloses which
/// source the run's tags came from (`umi_source`).
///
/// **One `RX` value on every record** (audit 6 C6-048) is asked the same "one value or more than
/// one" question, on raw values, and is DISCLOSED, never acted on: a warning in the log and
/// `umi_source.rx_constant` in qc.json ([`UmiCensus::rx_constant`]). The tag is still every
/// counter's molecule identity — [`UmiCensus::ignores`] never ignores an `RX` value — so a
/// placeholder `RX` keeps collapsing every molecule count to at most one per tag, as it always
/// did; the run now says so instead of reporting low support silently. Why not ignore it as the
/// read-name barcode is ignored: which `RX` values count as one molecule decides second-pass
/// credit (`second_pass::fragment_umis`, the recount), so ignoring it would change the calls and
/// the evidence BAM on any input it fires on. Not a refusal either: a constant `RX` is unusual
/// input, not invalid SAM. (Several primary records under one read name and mate ARE invalid
/// SAM, and are refused by default since audit 6 C6-047: `read_policy::DuplicatePrimaries`.)
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub(crate) struct UmiCensus {
    /// Calling records carrying a non-empty `RX` tag (the tag every counter reads first).
    pub(crate) n_rx: u64,
    /// Calling records with no non-empty `RX` and a sequenced UMI in the read name.
    pub(crate) n_name: u64,
    /// Calling records with neither.
    pub(crate) n_none: u64,
    /// Calling records whose `RX` is present but empty (audit 7 D2-5). Not a tag: each is also
    /// counted under the source it falls back to, `n_name` or `n_none`.
    pub(crate) n_rx_empty: u64,
    /// The first raw name value seen, and whether any other raw value was seen. "One value or
    /// more than one" is the only question asked of them.
    first_name: Option<Vec<u8>>,
    name_varies: bool,
    /// The same for `RX`: the first raw value seen, and whether any other was seen. Disclosure
    /// only ([`UmiCensus::rx_constant`]); no counter reads it.
    first_rx: Option<Vec<u8>>,
    rx_varies: bool,
}

impl UmiCensus {
    /// Count one record. The caller passes calling records only (`read_policy`). An empty `RX`
    /// is no tag (audit 7 D2-5): counted in `n_rx_empty`, then under the source the record
    /// falls back to, as every molecule counter reads it.
    pub(crate) fn observe(&mut self, record: &bam::Record) {
        let rx = match record.aux(b"RX") {
            Ok(bam::record::Aux::String("")) => {
                self.n_rx_empty += 1;
                None
            }
            Ok(bam::record::Aux::String(rx)) => Some(rx),
            _ => None,
        };
        if let Some(rx) = rx {
            self.n_rx += 1;
            let u = rx.as_bytes();
            match &self.first_rx {
                None => self.first_rx = Some(u.to_vec()),
                Some(f) if !self.rx_varies && f.as_slice() != u => self.rx_varies = true,
                _ => {}
            }
        } else if let Some(u) = super::reads::qname_umi_raw(record.qname()) {
            self.n_name += 1;
            match &self.first_name {
                None => self.first_name = Some(u.to_vec()),
                Some(f) if !self.name_varies && f.as_slice() != u => self.name_varies = true,
                _ => {}
            }
        } else {
            self.n_none += 1;
        }
    }

    /// Fold another task's census into this one (pass 1 scans regions in parallel). Order-free:
    /// two tasks that each saw one value vary between them when the values differ.
    pub(crate) fn merge(&mut self, other: UmiCensus) {
        self.n_rx += other.n_rx;
        self.n_name += other.n_name;
        self.n_none += other.n_none;
        self.n_rx_empty += other.n_rx_empty;
        self.name_varies |= other.name_varies;
        match (&self.first_name, other.first_name) {
            (None, o) => self.first_name = o,
            (Some(a), Some(b)) if *a != b => self.name_varies = true,
            _ => {}
        }
        self.rx_varies |= other.rx_varies;
        match (&self.first_rx, other.first_rx) {
            (None, o) => self.first_rx = o,
            (Some(a), Some(b)) if *a != b => self.rx_varies = true,
            _ => {}
        }
    }

    /// The one raw `RX` value every `RX`-carrying calling record holds, when there is one and it
    /// is not empty: the read-name barcode's rule (`reads::qname_umi_is_barcode`: at least 20
    /// records, one raw value) asked of `RX`. DISCLOSURE ONLY (C6-048, see the type's doc):
    /// logged as a warning and written to qc.json as `umi_source.rx_constant`;
    /// [`UmiCensus::ignores`] and [`UmiCensus::source`] do not read it, and the tag still counts
    /// molecules.
    pub(crate) fn rx_constant(&self) -> Option<String> {
        let distinct = if self.rx_varies { 2 } else { 1 };
        super::reads::qname_umi_is_barcode(self.n_rx as usize, distinct)
            .then_some(self.first_rx.as_deref())
            .flatten()
            // An empty `RX` is no tag: every counter normalises it to untagged and counts those
            // records by footprint, so nothing is collapsed and there is nothing to disclose
            // (EVB-3).
            .filter(|v| !v.is_empty())
            .map(|v| String::from_utf8_lossy(v).into_owned())
    }

    /// The raw read-name value that is a sample barcode, when the read-name tags are one: at
    /// least 20 records and one raw value.
    pub(crate) fn name_barcode(&self) -> Option<String> {
        let distinct = if self.name_varies { 2 } else { 1 };
        super::reads::qname_umi_is_barcode(self.n_name as usize, distinct)
            .then_some(self.first_name.as_deref())
            .flatten()
            .map(|v| String::from_utf8_lossy(v).into_owned())
    }

    /// Whether a record's tag must be ignored: it came from the read name and the sample's name
    /// tags are a barcode. `umi` may be raw or normalised; a barcode is one raw value, so its
    /// normalised form is one value too, and no real name tag of the sample differs from it.
    pub(crate) fn ignores(&self, umi: &str, from_name: bool) -> bool {
        from_name
            && !umi.is_empty()
            && self
                .name_barcode()
                .is_some_and(|b| b == umi || normalise_umi(&b) == umi)
    }

    /// Which source the run's molecule tags came from: `RX`, `read_name`, `RX+read_name` (some
    /// records each), or `none` (no tag anywhere, or only a read-name barcode).
    pub(crate) fn source(&self) -> &'static str {
        let names = self.n_name > 0 && self.name_barcode().is_none();
        match (self.n_rx > 0, names) {
            (true, false) => "RX",
            (false, true) => "read_name",
            (true, true) => "RX+read_name",
            (false, false) => "none",
        }
    }
}

/// The census as qc.json writes it (`umi_source`).
#[derive(serde::Serialize, Clone, Debug, PartialEq, Eq)]
pub(crate) struct UmiSourceQc {
    pub(crate) source: &'static str,
    pub(crate) n_records_rx: u64,
    pub(crate) n_records_read_name: u64,
    pub(crate) n_records_none: u64,
    /// Calling records whose `RX` is present but empty: no tag, each also counted under
    /// `n_records_read_name` or `n_records_none` (audit 7 D2-5). Always written, 0 included.
    pub(crate) n_records_rx_empty: u64,
    /// The read-name value ignored as a sample barcode, if any.
    pub(crate) read_name_barcode: Option<String>,
    /// The one `RX` value every `RX`-carrying record holds (`UmiCensus::rx_constant`), disclosed,
    /// NOT ignored: molecules are still counted by it. Written only when there is one, so a
    /// sample whose `RX` varies has the same qc.json as before the key existed.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub(crate) rx_constant: Option<String>,
}

impl From<&UmiCensus> for UmiSourceQc {
    fn from(c: &UmiCensus) -> Self {
        UmiSourceQc {
            source: c.source(),
            n_records_rx: c.n_rx,
            n_records_read_name: c.n_name,
            n_records_none: c.n_none,
            n_records_rx_empty: c.n_rx_empty,
            read_name_barcode: c.name_barcode(),
            rx_constant: c.rx_constant(),
        }
    }
}

/// One junction read's contribution: its fragment, its tag, and where it sits relative to the
/// junction (gene-left orientation; `j` = index of its first foreign base).
#[derive(Clone, Debug)]
pub(crate) struct JunctionRead<'a> {
    pub fragment: &'a [u8],
    pub umi: &'a str,
    pub j: usize,
    pub len: usize,
}

/// The counts behind `independent`, disclosed with it.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct MoleculeCount {
    /// min(footprints, tags + untagged) — what a floor reads.
    pub independent: usize,
    pub footprints: usize,
    /// Distinct tags plus untagged fragments; `None` when no fragment carries a tag.
    pub tags: Option<usize>,
    pub fragments: usize,
}

/// Independent molecules among these junction reads, each fragment's footprint the junction
/// reads' extents alone (see the module doc). Breakend and named counts use
/// [`whole_fragment_molecules`]; this is that rule when no other read of a fragment places.
pub(crate) fn independent_molecules(reads: &[JunctionRead<'_>]) -> MoleculeCount {
    count_extents(
        reads
            .iter()
            .map(|r| (r.fragment, r.umi, -(r.j as i64), r.len as i64 - r.j as i64)),
    )
}

/// How far the arm reaches either side of its junction, in bases: past the farthest a fragment
/// crossing the junction can end. A fragment's far end lies within one fragment length of the
/// junction, and 1 kb is several capture-library inserts; a mate past it does not place and the
/// footprint keeps the junction reads' extent (the count as before RPT-5, never fewer bases).
/// Longer would only read more reference per breakend: a k-mer placement on 2 kb of sequence
/// does not find a chance match.
pub(crate) const ARM_REACH: usize = 1_000;

/// One one-gene junction's arm, gene on the left: the gene's sequence up to its wall, then the
/// foreign sequence from the junction on, in `JunctionRead`'s frame (`0` = the first foreign
/// base). A fragment's other reads are placed on it, as the pair path places a read on its
/// junction contig, so the footprint is the whole fragment's (module doc). Built from the
/// reference at the gene wall and at the foreign placement (`breakends`, `named`); nothing in it
/// comes from an alignment.
pub(crate) struct Arm {
    /// Index in the arm's bases of the first foreign base.
    junction: usize,
    k: usize,
    /// Forward k-mer -> first arm position (`fusion_report::contig_kmer_pos`).
    kpos: HashMap<u64, i64>,
}

impl Arm {
    /// The arm `gene ++ foreign` (both gene-left; `N` where nothing is known). `None` when it
    /// holds no k-mer to place a read by.
    pub(crate) fn new(gene: &[u8], foreign: &[u8], k: usize) -> Option<Arm> {
        let seq: Vec<u8> = [gene, foreign].concat();
        let kpos = crate::fusion_report::contig_kmer_pos(&seq, k);
        (!kpos.is_empty()).then_some(Arm {
            junction: gene.len(),
            k,
            kpos,
        })
    }

    /// Where `read` (bases as sequenced, either strand) sits relative to the junction,
    /// `[lo, hi)`, when at least `MIN_SPANNING_ANCHOR_KMERS` of its k-mers agree on one
    /// placement: the pair path's anchor floor (`fusion_junctions::MIN_SPANNING_ANCHOR_KMERS`).
    /// The extent is indel-corrected (`fusion_report::Placement::ext_lo`/`ext_hi`).
    fn place(&self, read: &[u8]) -> Option<(i64, i64)> {
        let p = crate::fusion_report::place_detailed(read, &self.kpos, self.k)?;
        (p.votes >= crate::fusion_junctions::MIN_SPANNING_ANCHOR_KMERS).then(|| {
            let j = self.junction as i64;
            (p.ext_lo - j, p.ext_hi - j)
        })
    }
}

/// One more read of a fragment with a junction read: not itself a junction read (a mate, or a
/// read of the fragment that does not carry the junction), its bases as sequenced.
pub(crate) struct OtherRead<'a> {
    pub fragment: &'a [u8],
    pub seq: &'a [u8],
}

/// Independent molecules among these junction reads with WHOLE-fragment footprints (module
/// doc): each fragment's junction reads' extents, widened by every one of its `others` that
/// places on `arm`. An `other` of a fragment with no junction read here is ignored: only the
/// junction reads say which fragments are counted. Without an arm, [`independent_molecules`].
pub(crate) fn whole_fragment_molecules(
    reads: &[JunctionRead<'_>],
    others: &[OtherRead<'_>],
    arm: Option<&Arm>,
) -> MoleculeCount {
    let own = reads
        .iter()
        .map(|r| (r.fragment, r.umi, -(r.j as i64), r.len as i64 - r.j as i64));
    let Some(arm) = arm else {
        return count_extents(own);
    };
    let counted: std::collections::HashSet<&[u8]> = reads.iter().map(|r| r.fragment).collect();
    let placed = others
        .iter()
        .filter(|o| counted.contains(o.fragment))
        .filter_map(|o| arm.place(o.seq).map(|(lo, hi)| (o.fragment, "", lo, hi)));
    count_extents(own.chain(placed))
}

/// The counts over fragments given as `(fragment, tag, lo, hi)` extents, a fragment's footprint
/// the union of its extents and its tag the first non-empty one.
fn count_extents<'a>(
    extents: impl Iterator<Item = (&'a [u8], &'a str, i64, i64)>,
) -> MoleculeCount {
    let mut by_frag: HashMap<&[u8], MoleculeFootprint> = HashMap::new();
    for (fragment, umi, lo, hi) in extents {
        let f = by_frag
            .entry(fragment)
            .or_insert_with(|| MoleculeFootprint {
                lo,
                hi,
                plo: lo,
                phi: hi,
                umi: umi.to_string(),
            });
        f.plo = f.plo.min(lo);
        f.phi = f.phi.max(hi);
        f.lo = f.plo;
        f.hi = f.phi;
        if f.umi.is_empty() {
            f.umi = umi.to_string();
        }
    }
    // Deterministic order for the grouping (HashMap order must not reach a count).
    let mut fps: Vec<(&[u8], MoleculeFootprint)> = by_frag.into_iter().collect();
    fps.sort_by(|a, b| a.0.cmp(b.0));
    let fps: Vec<MoleculeFootprint> = fps.into_iter().map(|(_, f)| f).collect();
    let (footprints, _) = footprint_diversity(&fps);
    let tags = match umi_diversity(&fps) {
        (Some(t), untagged) => Some(t + untagged),
        (None, _) => None,
    };
    MoleculeCount {
        independent: tags.map_or(footprints, |t| footprints.min(t)),
        footprints,
        tags,
        fragments: fps.len(),
    }
}

// ─── Molecule identity for assembly coverage ──────────────────────────────────────────────────

/// Which molecule each read of one pair's assembly pool is: ids parallel to `reads`, equal for
/// reads of one molecule. [`assembly_observations`] splits each molecule into the ends it was
/// read from, and the assembler counts a k-mer's coverage in those observations
/// (`fusion_assembly::MIN_KMER_COVERAGE`, C6-010).
///
/// The grouping is by EXACT tag, and it is not the identity the molecule counts use. The counts
/// (`independent_molecules` here, `ContigEvidence::independent` on the pair path) never
/// partition reads: they take the smaller of two counts, distinct footprints and distinct tags
/// plus untagged fragments. Here a tagged fragment is grouped by its tag alone and an untagged
/// one by its footprint alone, never across the two. So a copy of a read whose `RX` differs by
/// one base (a UMI sequencing error, a split family), or that carries no `RX` where the original
/// does, is its own molecule here, and its reads are another observation for assembly coverage,
/// while the counts, seeing its footprint repeated, can add nothing for it. Exact-tag grouping
/// is the current rule (it was kept, not revisited, in later releases); grouping by tag or
/// footprint would be a separate, call-changing change. The rules:
///
/// - a fragment's reads (one read name) are one molecule (its two mates are two observations
///   of it, [`assembly_observations`]);
/// - fragments carrying a tag (`AsmRead::umi`: normalised, so the two strands of a duplex
///   molecule agree; never a read-name value the census called a barcode) group by the tag,
///   exactly: two tags one base apart are two molecules;
/// - untagged fragments group by footprint, their outer ends agreeing within `DUP_WINDOW`, under
///   the representative rule `footprint_diversity` counts with: in read-name order, a fragment
///   joins the first representative it could be a copy of, else becomes one.
///
/// Nothing is assembled yet, so the footprint is read off the reads' own bases, not off contig
/// coordinates. A pair's outer ends are its two reads' 5' ends; a lone read's are its 5' and 3'
/// ends. Two reads' 5' ends agree when the first `k` bases of one are the other's at an offset of
/// at most `DUP_WINDOW` (3' ends likewise, by the last `k` bases); two pairs agree when their reads
/// match up so, either way round (the two strands of a duplex molecule read its ends in opposite
/// order). A sequencing error inside those `k + DUP_WINDOW` bases keeps two copies apart, which
/// is the per-read count for them: never a merge the bases do not show.
///
/// No threshold of its own: `DUP_WINDOW` is the window the counts use, `k` the index's. The ids
/// depend on read names and bases only, never on the order the reads arrived in.
pub(crate) fn assembly_molecules(reads: &[super::AsmRead], k: usize) -> Vec<usize> {
    let w = crate::fusion_junctions::DUP_WINDOW as usize;
    // Fragments by read name; each fragment's reads in (mate, bases) order, so nothing below
    // depends on input order.
    let mut frag_of: HashMap<&str, usize> = HashMap::new();
    let mut frags: Vec<(&str, Vec<usize>)> = Vec::new();
    for (i, r) in reads.iter().enumerate() {
        let f = *frag_of.entry(r.name.as_str()).or_insert_with(|| {
            frags.push((r.name.as_str(), Vec::new()));
            frags.len() - 1
        });
        frags[f].1.push(i);
    }
    for (_, rs) in &mut frags {
        rs.sort_by(|&a, &b| (reads[a].mate, &reads[a].seq).cmp(&(reads[b].mate, &reads[b].seq)));
    }
    let mut order: Vec<usize> = (0..frags.len()).collect();
    order.sort_by(|&a, &b| frags[a].0.cmp(frags[b].0));
    let tag = |f: usize| -> &str {
        frags[f]
            .1
            .iter()
            .map(|&i| reads[i].umi.as_str())
            .find(|u| !u.is_empty())
            .unwrap_or("")
    };
    let seq = |i: usize| reads[i].seq.as_slice();
    // `b`'s first k bases are `a`'s at offset d <= w, or the other way round.
    let start_agrees = |a: &[u8], b: &[u8]| {
        let at = |x: &[u8], y: &[u8], d: usize| {
            x.len() >= d + k && y.len() >= k && x[d..d + k] == y[..k]
        };
        (0..=w).any(|d| at(a, b, d) || at(b, a, d))
    };
    // The same for the last k bases.
    let end_agrees = |a: &[u8], b: &[u8]| {
        let at = |x: &[u8], y: &[u8], d: usize| {
            x.len() >= d + k && y.len() >= k && x[x.len() - d - k..x.len() - d] == y[y.len() - k..]
        };
        (0..=w).any(|d| at(a, b, d) || at(b, a, d))
    };
    let same_footprint = |f: usize, g: usize| match (frags[f].1.as_slice(), frags[g].1.as_slice()) {
        (&[a], &[b]) => start_agrees(seq(a), seq(b)) && end_agrees(seq(a), seq(b)),
        (&[a1, a2], &[b1, b2]) => {
            (start_agrees(seq(a1), seq(b1)) && start_agrees(seq(a2), seq(b2)))
                || (start_agrees(seq(a1), seq(b2)) && start_agrees(seq(a2), seq(b1)))
        }
        _ => false,
    };
    // Untagged fragments -> footprint representative. Candidates come from an index of the
    // representatives' 5' windows (offsets 0..=w): any two reads whose 5' ends agree share one.
    let mut foot_rep: Vec<usize> = (0..frags.len()).collect();
    let mut reps: Vec<usize> = Vec::new();
    let mut by_window: HashMap<&[u8], Vec<usize>> = HashMap::new();
    for &f in order.iter().filter(|&&f| tag(f).is_empty()) {
        let windows = |f: usize| {
            frags[f].1.iter().flat_map(move |&i| {
                let s = seq(i);
                (0..=w).filter_map(move |d| s.get(d..d + k))
            })
        };
        let mut cand: Vec<usize> = windows(f)
            .filter_map(|win| by_window.get(win))
            .flatten()
            .copied()
            .collect();
        cand.sort_unstable();
        cand.dedup();
        match cand.into_iter().find(|&ri| same_footprint(reps[ri], f)) {
            Some(ri) => foot_rep[f] = reps[ri],
            None => {
                let ri = reps.len();
                reps.push(f);
                for win in windows(f) {
                    by_window.entry(win).or_default().push(ri);
                }
            }
        }
    }
    // Fragment -> molecule id, numbered in read-name order: tagged by tag, untagged by footprint
    // representative.
    let mut key_of: HashMap<(bool, &str, usize), usize> = HashMap::new();
    let mut molecule_of = vec![0usize; frags.len()];
    for &f in &order {
        let t = tag(f);
        let key = if t.is_empty() {
            (false, "", foot_rep[f])
        } else {
            (true, t, 0)
        };
        let n = key_of.len();
        molecule_of[f] = *key_of.entry(key).or_insert(n);
    }
    let mut out = vec![0usize; reads.len()];
    for (f, (_, rs)) in frags.iter().enumerate() {
        for &i in rs {
            out[i] = molecule_of[f];
        }
    }
    out
}

/// Which OBSERVATION each read of one pair's assembly pool is: ids parallel to `reads`, equal
/// for reads of one observation. The assembler counts a k-mer's coverage in observations
/// (`fusion_assembly::MIN_KMER_COVERAGE`), so copies of one read never vouch for its bases twice,
/// while a fragment read from both ends does (C6-010).
///
/// An observation is one molecule ([`assembly_molecules`]) read from one of its two outer ends.
/// A read's 5' end sits at one end of its molecule and reads inward, so every read from that end
/// spells the molecule's k-mers the same way round, and at the same distance from its own 5'
/// end, give or take where the copy starts. Reads from the other end spell them reverse
/// complemented. So two reads of one molecule are one observation when they carry a k-mer
/// spelled the SAME way round at read offsets at most `DUP_WINDOW` apart: they read from the
/// same end and start within `DUP_WINDOW` of each other. Observations are the groups this
/// relation joins (its transitive closure), within one molecule only.
///
/// What follows from it:
///
/// - **Copies of one read are one observation**: an unflagged duplicate, a family member with
///   the same UMI, a split family's fragments (one tag, several read names, the same ends), an
///   untagged copy at the same footprint, and the other duplex strand's read of the same end.
/// - **A fragment's two mates are two observations**, overlapping or not, even when they cover
///   exactly the same bases: they read the molecule from its two ends, so every k-mer they
///   share is spelled opposite ways round. A lone (single-end) read has one end. The relation is
///   read on each read's insert (`AsmRead::clip`, the read-through clip inferred from mate
///   overlap), never on bases past the fragment's end: on a fragment shorter than its reads, both
///   mates read on into the same adapter or poly-G tail, spelled the same way round at the same
///   offsets, and that tail is not the molecule. Assembly itself still consumes whole reads.
/// - **A UMI collision is two observations.** [`assembly_molecules`] groups tagged fragments by
///   tag alone (as `n_umis` counts them). Two fragments that share a tag but start more than
///   `DUP_WINDOW` apart carry their shared k-mers at offsets that far apart, so they are not
///   joined. `n_umis` and every other count are unchanged.
/// - **Ambiguity falls back to one observation.** The relation needs only one shared k-mer, not
///   the first `k` bases, so a sequencing error near a copy's 5' end does not split it from its
///   original. Where the bases cannot tell two ends or two starts apart (a k-mer spelled both ways
///   round in one read, a repeat of period at most `DUP_WINDOW`, an inverted repeat), reads that
///   could be one observation are joined, and their k-mers count once. That errs toward
///   `shortarm`, never toward a second observation the bases do not show.
///
/// No threshold of its own: `DUP_WINDOW` is the window the counts use, `k` the index's. The
/// partition depends on read names and bases only, never on the order the reads arrived in.
pub(crate) fn assembly_observations(reads: &[super::AsmRead], k: usize) -> Vec<usize> {
    let w = crate::fusion_junctions::DUP_WINDOW as usize;
    let molecule = assembly_molecules(reads, k);
    let mut parent: Vec<usize> = (0..reads.len()).collect();
    fn root(parent: &mut [usize], mut x: usize) -> usize {
        while parent[x] != x {
            parent[x] = parent[parent[x]];
            x = parent[x];
        }
        x
    }
    // Reads by molecule; a molecule of one read is one observation and needs no k-mer pass.
    let mut by_molecule: HashMap<usize, Vec<usize>> = HashMap::new();
    for (i, &m) in molecule.iter().enumerate() {
        by_molecule.entry(m).or_default().push(i);
    }
    for members in by_molecule.values().filter(|v| v.len() > 1) {
        // (canonical k-mer, spelled forward?) -> (offset from the read's 5' end, read).
        let mut occ: HashMap<(u64, bool), Vec<(usize, usize)>> = HashMap::new();
        for &i in members {
            // On the insert (`AsmRead::clip`), not the whole read: on a fragment shorter than its
            // reads both mates read through into the same tail (adapter, poly-G), spelled the
            // same way round at the same offsets, which would join a fragment's two ends.
            // Clipping removes 3' bases only, so offsets from the 5' end are unchanged.
            let insert = reads[i].clip.apply(&reads[i].seq);
            for (canon, pos, fwd) in crate::kmer::kmer_iter_stranded(insert, k) {
                occ.entry((canon, fwd)).or_default().push((pos, i));
            }
        }
        for v in occ.values_mut().filter(|v| v.len() > 1) {
            v.sort_unstable();
            // Sorted by offset, every pair within `w` is linked through neighbours within `w`,
            // so joining neighbours is the transitive closure of the pairwise relation.
            for p in v.windows(2) {
                if p[1].0 - p[0].0 <= w {
                    let (a, b) = (root(&mut parent, p[0].1), root(&mut parent, p[1].1));
                    if a != b {
                        parent[a.max(b)] = a.min(b);
                    }
                }
            }
        }
    }
    (0..reads.len()).map(|i| root(&mut parent, i)).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn jr<'a>(f: &'a str, umi: &'a str, j: usize, len: usize) -> JunctionRead<'a> {
        JunctionRead {
            fragment: f.as_bytes(),
            umi,
            j,
            len,
        }
    }

    fn rec(name: &str, rx: Option<&str>) -> bam::Record {
        let mut r = bam::Record::new();
        r.set(name.as_bytes(), None, b"ACGT", &[30; 4]);
        if let Some(u) = rx {
            r.push_aux(b"RX", bam::record::Aux::String(u)).unwrap();
        }
        r
    }

    fn census(names: &[&str]) -> UmiCensus {
        let mut c = UmiCensus::default();
        for n in names {
            c.observe(&rec(n, None));
        }
        c
    }

    /// BE-2: a read-name "UMI" that is one value across 20+ records is a barcode; varying values,
    /// or too few records to tell, are UMIs.
    #[test]
    fn a_name_umi_that_never_varies_is_a_barcode() {
        let same = vec!["x:1:ACG+TTA"; 20];
        let c = census(&same);
        assert_eq!(c.name_barcode(), Some("ACG+TTA".to_string()));
        assert!(c.ignores("ACG+TTA", true));
        assert!(c.ignores(&normalise_umi("ACG+TTA"), true));
        assert!(
            !c.ignores("ACG+TTA", false),
            "an RX tag is never a name barcode"
        );
        assert_eq!(c.source(), "none");
        assert_eq!(census(&same[..19]).name_barcode(), None);
        let mut varied = same.clone();
        varied[3] = "x:1:GGA+CCT";
        assert_eq!(census(&varied).name_barcode(), None);
        assert_eq!(census(&varied).source(), "read_name");
        assert_eq!(census(&[]).name_barcode(), None);
    }

    /// X-2: the decision is on RAW values. The two strands of one duplex molecule carry its UMI
    /// halves in opposite order, so a family of one molecule's copies is TWO raw values, never a
    /// barcode — although it normalises to one, which is what made the old per-counter guard
    /// (normalised values, the counter's own subset) discard a real UMI and count one molecule's
    /// copies as independent molecules.
    #[test]
    fn one_duplex_molecule_is_two_raw_values_and_never_a_barcode() {
        let names: Vec<String> = (0..24)
            .map(|i| format!("copy{i}:{}", if i % 2 == 0 { "AAC+CCA" } else { "CCA+AAC" }))
            .collect();
        let c = census(&names.iter().map(String::as_str).collect::<Vec<_>>());
        assert_eq!(normalise_umi("AAC+CCA"), normalise_umi("CCA+AAC"));
        assert_eq!(c.name_barcode(), None);
        assert!(!c.ignores(&normalise_umi("AAC+CCA"), true));
    }

    /// The census counts every source, merges order-free across scan tasks, and names the source
    /// qc.json reports.
    #[test]
    fn the_census_counts_sources_and_merges_across_tasks() {
        let mut a = UmiCensus::default();
        a.observe(&rec("r1", Some("AAA-CCC")));
        a.observe(&rec("r2:GGG+TTT", None));
        a.observe(&rec("plain", None));
        assert_eq!((a.n_rx, a.n_name, a.n_none), (1, 1, 1));
        assert_eq!(a.source(), "RX+read_name");
        // Two tasks that each saw ONE value, different between them: the sample varies.
        let (mut x, mut y) = (census(&["q:ACG+TTA"; 10]), census(&["q:GGA+CCT"; 10]));
        x.merge(y.clone());
        assert_eq!(x.name_barcode(), None);
        y.merge(census(&["q:GGA+CCT"; 10]));
        assert_eq!(y.name_barcode(), Some("GGA+CCT".to_string()));
        let qc = UmiSourceQc::from(&a);
        assert_eq!(qc.source, "RX+read_name");
        assert_eq!(qc.read_name_barcode, None);
    }

    /// C6-048: one `RX` value on 20+ records is disclosed (`rx_constant`), and nothing else
    /// changes: the census never ignores an `RX` value, the source stays `RX`, and the read-name
    /// barcode decision is untouched. Too few records, or a second raw value anywhere (including
    /// in another scan task), is not a constant.
    #[test]
    fn one_rx_value_on_every_record_is_disclosed_not_ignored() {
        let rx_census = |vals: &[&str]| {
            let mut c = UmiCensus::default();
            for (i, v) in vals.iter().enumerate() {
                c.observe(&rec(&format!("r{i}"), Some(v)));
            }
            c
        };
        let same = vec!["NNNN-NNNN"; 20];
        let c = rx_census(&same);
        assert_eq!(c.rx_constant(), Some("NNNN-NNNN".to_string()));
        for u in ["NNNN-NNNN", &normalise_umi("NNNN-NNNN")] {
            assert!(!c.ignores(u, false), "an RX value is never ignored");
        }
        assert_eq!(c.source(), "RX");
        assert_eq!(c.name_barcode(), None);
        let qc = UmiSourceQc::from(&c);
        assert_eq!(qc.rx_constant.as_deref(), Some("NNNN-NNNN"));
        assert_eq!(qc.read_name_barcode, None);
        assert_eq!(
            serde_json::to_value(&qc).unwrap()["rx_constant"],
            "NNNN-NNNN"
        );
        // Not a constant: too few records; a second raw value (also the two strand orders of one
        // duplex value); two tasks that each saw one value, different between them.
        assert_eq!(rx_census(&same[..19]).rx_constant(), None);
        let mut varied = same.clone();
        varied[7] = "AAAA-CCCC";
        assert_eq!(rx_census(&varied).rx_constant(), None);
        let strands: Vec<&str> = (0..24)
            .map(|i| if i % 2 == 0 { "AAC-CCA" } else { "CCA-AAC" })
            .collect();
        assert_eq!(rx_census(&strands).rx_constant(), None);
        let (mut x, y) = (rx_census(&["ACG-TTA"; 10]), rx_census(&["GGA-CCT"; 10]));
        x.merge(y);
        assert_eq!(x.rx_constant(), None);
        let mut z = rx_census(&["ACG-TTA"; 10]);
        z.merge(rx_census(&["ACG-TTA"; 10]));
        assert_eq!(z.rx_constant(), Some("ACG-TTA".to_string()));
        // Absent from qc.json when RX varies: the key is written only when it fires.
        let qc = serde_json::to_value(UmiSourceQc::from(&rx_census(&varied))).unwrap();
        assert!(qc.get("rx_constant").is_none(), "{qc}");
    }

    /// Audit 7 D2-5: an `RX` tag that is present but empty is no tag. 24 records with `RX:Z:`
    /// and a sequenced UMI in the read name (the two strand orders of one duplex value, so not a
    /// barcode) take the read-name UMI exactly as untagged records do: the census reports
    /// `read_name`, every record's tag is its name UMI, and qc.json counts the empty `RX`
    /// records. They used to count as `RX` records, report `RX`, and carry an empty tag (counted
    /// by footprint alone), so the read-name fallback never ran.
    #[test]
    fn an_empty_rx_is_no_tag_and_the_read_name_umi_is_used() {
        let names: Vec<String> = (0..24)
            .map(|i| format!("r{i}:{}", if i % 2 == 0 { "AAC+CCA" } else { "CCA+AAC" }))
            .collect();
        let mut c = UmiCensus::default();
        for n in &names {
            c.observe(&rec(n, Some("")));
        }
        assert_eq!(c.source(), "read_name");
        assert_eq!((c.n_rx, c.n_name, c.n_none, c.n_rx_empty), (0, 24, 0, 24));
        assert_eq!(c.name_barcode(), None);
        assert_eq!(c.rx_constant(), None);
        for n in &names {
            let empty = rec(n, Some(""));
            assert_eq!(record_umi(&empty), normalise_umi("AAC+CCA"), "{n}");
            assert_eq!(record_umi(&empty), record_umi(&rec(n, None)), "{n}");
            assert_eq!(
                record_umi_and_source(&empty),
                (normalise_umi("AAC+CCA"), true),
                "{n}: the tag came from the read name"
            );
        }
        let qc = serde_json::to_value(UmiSourceQc::from(&c)).unwrap();
        assert_eq!(qc["source"], "read_name");
        assert_eq!(qc["n_records_rx"], 0);
        assert_eq!(qc["n_records_read_name"], 24);
        assert_eq!(qc["n_records_rx_empty"], 24);
        // A real RX still wins over the read name.
        assert_eq!(
            record_umi_and_source(&rec(&names[0], Some("GGT-TTA"))),
            (normalise_umi("GGT-TTA"), false)
        );
    }

    /// D2-5: an empty `RX` with no read-name UMI is an untagged record (source `none`, counted by
    /// footprint); the empty-`RX` count is in qc.json, and is written as 0 when there are none.
    #[test]
    fn an_empty_rx_without_a_name_umi_is_untagged_and_counted() {
        let mut c = UmiCensus::default();
        for i in 0..24 {
            c.observe(&rec(&format!("plain{i}"), Some("")));
        }
        assert_eq!(c.source(), "none");
        assert_eq!((c.n_rx, c.n_name, c.n_none, c.n_rx_empty), (0, 0, 24, 24));
        assert_eq!(record_umi(&rec("plain0", Some(""))), "");
        assert_eq!(record_umi_and_source(&rec("plain0", Some(""))).0, "");
        let qc = serde_json::to_value(UmiSourceQc::from(&c)).unwrap();
        assert_eq!(qc["source"], "none");
        assert_eq!(qc["n_records_rx_empty"], 24);
        assert_eq!(qc["n_records_none"], 24);
        // Mixed with real RX: the source is RX+read_name only if a name UMI exists; here RX.
        c.observe(&rec("tagged", Some("AAA-CCC")));
        assert_eq!(c.source(), "RX");
        // Merged across scan tasks.
        let mut m = UmiCensus::default();
        m.merge(c.clone());
        assert_eq!(m.n_rx_empty, 24);
        let clean = serde_json::to_value(UmiSourceQc::from(&census(&["a", "b"]))).unwrap();
        assert_eq!(clean["n_records_rx_empty"], 0, "always written: {clean}");
    }

    #[test]
    fn copies_of_one_molecule_under_different_names_count_once() {
        // One UMI, one footprint, three read names (the consensus caller's split families).
        let reads = [
            jr("a", "AAT-CCT", 60, 150),
            jr("b", "AAT-CCT", 60, 150),
            jr("c", "AAT-CCT", 61, 150),
        ];
        let c = independent_molecules(&reads);
        assert_eq!(c.independent, 1);
        assert_eq!(c.fragments, 3);
    }

    #[test]
    fn distinct_tags_at_one_footprint_count_once_and_vice_versa() {
        let same_place = [jr("a", "AAA-CCC", 60, 150), jr("b", "GGG-TTT", 60, 150)];
        assert_eq!(independent_molecules(&same_place).independent, 1);
        let same_tag = [jr("a", "AAA-CCC", 40, 150), jr("b", "AAA-CCC", 90, 150)];
        assert_eq!(independent_molecules(&same_tag).independent, 1);
        let both = [jr("a", "AAA-CCC", 40, 150), jr("b", "GGG-TTT", 90, 150)];
        assert_eq!(independent_molecules(&both).independent, 2);
    }

    fn asm(name: &str, mate: u8, umi: &str, seq: &[u8]) -> crate::fusions::AsmRead {
        crate::fusions::AsmRead {
            seq: seq.to_vec(),
            name: name.to_string(),
            mate,
            umi: umi.to_string(),
            clip: Default::default(),
        }
    }

    fn bases(seed: u64, n: usize) -> Vec<u8> {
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

    /// Partition of read indices, as sorted groups (ids themselves are arbitrary).
    fn groups(ids: &[usize]) -> Vec<Vec<usize>> {
        let mut by: HashMap<usize, Vec<usize>> = HashMap::new();
        for (i, &m) in ids.iter().enumerate() {
            by.entry(m).or_default().push(i);
        }
        let mut g: Vec<Vec<usize>> = by.into_values().collect();
        g.sort();
        g
    }

    /// C6-010: the assembly pool's molecules. Mates are one molecule; fragments group by tag
    /// (both duplex orders, normalised upstream); untagged fragments group by footprint, both
    /// outer ends within DUP_WINDOW, read off the reads' bases.
    #[test]
    fn the_assembly_pool_groups_reads_into_molecules_as_the_counts_do() {
        const K: usize = 23;
        let m = bases(41, 400);
        let rc = crate::fusions::revcomp;
        let tag = normalise_umi("AAC+CCA");
        assert_eq!(tag, normalise_umi("CCA+AAC"));
        let reads = vec![
            // 0, 1: one tagged fragment, overlapping mates.
            asm("p", 1, &tag, &m[0..120]),
            asm("p", 2, &tag, &rc(&m[25..145])),
            // 2: another read name, the same tag (a split consensus family): the same molecule.
            asm("q", 0, &tag, &m[0..145]),
            // 3: a different tag at the same place: another molecule.
            asm("r", 0, &normalise_umi("GGT+TTG"), &m[0..145]),
            // 4, 5: untagged, the same ends within 2 bases at both ends: one molecule.
            asm("u1", 0, "", &m[200..350]),
            asm("u2", 0, "", &m[202..351]),
            // 6: untagged, 5' end 3 bases away: another molecule.
            asm("u3", 0, "", &m[203..350]),
            // 7: untagged, same 5' end, 3' end 10 bases shorter (a trimmed copy reads as a
            // different footprint, as the counts read it): another molecule.
            asm("u4", 0, "", &m[200..340]),
            // 8, 9 and 10, 11: an untagged pair and the other strand's copy, its mates read in
            // the opposite order: one molecule.
            asm("v1", 1, "", &m[150..250]),
            asm("v1", 2, "", &rc(&m[300..400])),
            asm("v2", 1, "", &rc(&m[301..400])),
            asm("v2", 2, "", &m[150..250]),
            // 12, 13: an untagged pair sharing only one end with v1: another molecule.
            asm("v3", 1, "", &m[150..250]),
            asm("v3", 2, "", &rc(&m[280..380])),
        ];
        let ids = assembly_molecules(&reads, K);
        let want = vec![
            vec![0, 1, 2],
            vec![3],
            vec![4, 5],
            vec![6],
            vec![7],
            vec![8, 9, 10, 11],
            vec![12, 13],
        ];
        assert_eq!(groups(&ids), want);
        // Input order does not move the partition.
        let rev: Vec<crate::fusions::AsmRead> = reads
            .iter()
            .rev()
            .map(|r| asm(&r.name, r.mate, &r.umi, &r.seq))
            .collect();
        let ids_rev = assembly_molecules(&rev, K);
        let back: Vec<usize> = (0..reads.len())
            .map(|i| ids_rev[reads.len() - 1 - i])
            .collect();
        assert_eq!(groups(&back), want);
    }

    /// C6-010: the assembly pool's observations, one molecule read from one end. Copies of a
    /// read collapse: the same tag at the same start, the other duplex strand's read of the same
    /// end, a copy starting 2 bases in, a copy with an error in its first k bases, an untagged
    /// copy. A fragment's two mates stay two, even when they cover exactly the same bases. A
    /// shared tag at a start 5 or 50 bases away is another observation (a UMI collision).
    #[test]
    fn the_assembly_pool_groups_reads_into_observations_by_end_and_start() {
        const K: usize = 23;
        let m = bases(43, 400);
        let rc = crate::fusions::revcomp;
        let tag = normalise_umi("AAC+CCA");
        let tag_other_strand = normalise_umi("CCA+AAC");
        let mut erred = m[0..150].to_vec();
        erred[5] = if erred[5] == b'A' { b'C' } else { b'A' };
        let reads = vec![
            // 0, 1: one fragment, mates covering exactly the same 150 bases from its two ends.
            asm("p", 1, &tag, &m[0..150]),
            asm("p", 2, &tag, &rc(&m[0..150])),
            // 2: an unflagged copy of R1, same tag: R1's observation.
            asm("q", 0, &tag, &m[0..150]),
            // 3: the other duplex strand's R2, which reads the same end as R1.
            asm("d", 2, &tag_other_strand, &m[0..150]),
            // 4: a copy starting 2 bases in (within DUP_WINDOW).
            asm("e", 0, &tag, &m[2..150]),
            // 5: the same tag starting 5 bases in: another observation.
            asm("f", 0, &tag, &m[5..150]),
            // 6: the same tag 50 bases away: another observation.
            asm("g", 0, &tag, &m[50..200]),
            // 7: a copy of R1 with a substitution in its first k bases: still R1's.
            asm("h", 0, &tag, &erred),
            // 8, 9: untagged copies at one footprint: one observation.
            asm("u1", 0, "", &m[200..350]),
            asm("u2", 0, "", &m[200..350]),
        ];
        let want = vec![vec![0, 2, 3, 4, 7], vec![1], vec![5], vec![6], vec![8, 9]];
        assert_eq!(groups(&assembly_observations(&reads, K)), want);
        // Input order does not move the partition.
        let rev: Vec<crate::fusions::AsmRead> = reads
            .iter()
            .rev()
            .map(|r| asm(&r.name, r.mate, &r.umi, &r.seq))
            .collect();
        let ids_rev = assembly_observations(&rev, K);
        let back: Vec<usize> = (0..reads.len())
            .map(|i| ids_rev[reads.len() - 1 - i])
            .collect();
        assert_eq!(groups(&back), want);
    }

    /// C6-010: on a fragment shorter than its reads, both mates read through the insert into the
    /// same tail (here poly-G, as a two-colour sequencer reads past the fragment end), spelled
    /// the same way round at the same offsets. The tail is not the molecule: the relation is
    /// read on the insert (`AsmRead::clip`), so the two mates stay two observations, as
    /// overlapping mates do. A self-complementary stretch at the insert's centre is a k-mer the
    /// two mates do spell the same way round at the same offsets, so they stay joined there:
    /// ambiguity falls back to one observation.
    #[test]
    fn mates_reading_through_a_short_fragment_into_one_tail_are_two_observations() {
        const K: usize = 23;
        const INSERT: usize = 100;
        let rc = crate::fusions::revcomp;
        let tag = normalise_umi("AAC+CCA");
        let clip = crate::fusion_insert::Clip {
            lead: 0,
            trail: 50,
            insert: INSERT,
        };
        let pair = |insert: &[u8]| {
            let tail = vec![b'G'; 50];
            let mut r1 = asm("p", 1, &tag, &[insert, &tail].concat());
            let mut r2 = asm("p", 2, &tag, &[&rc(insert)[..], &tail].concat());
            r1.clip = clip;
            r2.clip = clip;
            vec![r1, r2]
        };
        let m = bases(47, INSERT);
        assert_eq!(
            groups(&assembly_observations(&pair(&m), K)),
            vec![vec![0], vec![1]],
            "the shared tail does not join the mates"
        );
        // (AT)15 over the insert's centre, bases 35..65: the two mates read it at the same
        // offsets, each window spelled both ways round within two bases.
        let mut pal = m.clone();
        for (i, b) in pal[35..65].iter_mut().enumerate() {
            *b = if i % 2 == 0 { b'A' } else { b'T' };
        }
        assert_eq!(
            groups(&assembly_observations(&pair(&pal), K)),
            vec![vec![0, 1]],
            "a self-complementary insert still joins them"
        );
    }

    /// EVB-3: an empty `RX` is no tag (every counter normalises it to untagged), so one empty
    /// value on every record is not a constant tag to disclose: no warning, no `rx_constant`.
    #[test]
    fn an_empty_rx_on_every_record_is_not_a_constant_tag() {
        let mut c = UmiCensus::default();
        for i in 0..24 {
            c.observe(&rec(&format!("r{i}"), Some("")));
        }
        assert_eq!(c.rx_constant(), None);
        let qc = serde_json::to_value(UmiSourceQc::from(&c)).unwrap();
        assert!(qc.get("rx_constant").is_none(), "{qc}");
    }

    #[test]
    fn untagged_reads_fall_back_to_footprints() {
        let reads = [
            jr("a", "", 40, 150),
            jr("b", "", 90, 150),
            jr("c", "", 91, 150),
        ];
        let c = independent_molecules(&reads);
        assert_eq!(c.tags, None);
        assert_eq!(c.independent, 2);
    }

    /// RPT-5. Fixed-length junction reads starting within the copy window share one footprint;
    /// their mates, placed on the arm, give each fragment its whole extent. Mates on the foreign
    /// side and on the gene side, either strand.
    #[test]
    fn mates_placed_on_the_arm_tell_fragments_apart() {
        let k = 23;
        let (gene, foreign) = (bases(11, 400), bases(13, 400));
        let arm = Arm::new(&gene, &foreign, k).unwrap();
        let names: Vec<String> = (0..8).map(|i| format!("f{i}")).collect();
        let tags: Vec<String> = (0..8).map(|i| format!("AC{i}-GT{i}")).collect();
        // Junction reads: 60, 61 or 62 gene bases, 150 long.
        let reads: Vec<JunctionRead> = (0..8)
            .map(|i| jr(&names[i], &tags[i], 60 + i % 3, 150))
            .collect();
        assert_eq!(independent_molecules(&reads).independent, 1);
        assert_eq!(
            whole_fragment_molecules(&reads, &[], Some(&arm)).independent,
            1
        );
        // Mates ending 9 bases apart: four in the foreign side (reverse strand), four in the gene
        // side (forward strand, as a gene-side mate reads towards the junction).
        let mates: Vec<Vec<u8>> = (0..8)
            .map(|i| {
                if i < 4 {
                    let e = 200 + 9 * i;
                    super::super::reads::revcomp(&foreign[e - 100..e])
                } else {
                    let s = 150 - 9 * i;
                    gene[s..s + 100].to_vec()
                }
            })
            .collect();
        let others: Vec<OtherRead> = (0..8)
            .map(|i| OtherRead {
                fragment: names[i].as_bytes(),
                seq: &mates[i],
            })
            .collect();
        let c = whole_fragment_molecules(&reads, &others, Some(&arm));
        assert_eq!((c.footprints, c.independent), (8, 8));
        // Without an arm the mates cannot be placed: the junction reads' rule.
        assert_eq!(
            whole_fragment_molecules(&reads, &others, None).independent,
            1
        );
    }

    /// Copies of one molecule stay one: identical mates place identically, so whole footprints
    /// agree; a mate that does not place (sequence the arm does not hold) adds nothing; and a
    /// read of a fragment with no junction read here is not counted.
    #[test]
    fn whole_fragment_footprints_keep_copies_together_and_count_only_junction_fragments() {
        let k = 23;
        let (gene, foreign) = (bases(17, 400), bases(19, 400));
        let arm = Arm::new(&gene, &foreign, k).unwrap();
        let reads = [jr("a", "", 60, 150), jr("b", "", 61, 150)];
        let mate = super::super::reads::revcomp(&foreign[150..250]);
        let elsewhere = bases(21, 100);
        fn o<'a>(f: &'a str, s: &'a [u8]) -> OtherRead<'a> {
            OtherRead {
                fragment: f.as_bytes(),
                seq: s,
            }
        }
        let (mate, elsewhere) = (mate.as_slice(), elsewhere.as_slice());
        let c = whole_fragment_molecules(&reads, &[o("a", mate), o("b", mate)], Some(&arm));
        assert_eq!((c.fragments, c.independent), (2, 1), "untagged copies");
        let c = whole_fragment_molecules(&reads, &[o("a", mate), o("b", elsewhere)], Some(&arm));
        assert_eq!(
            c.independent, 2,
            "b keeps its own read's extent, a reaches its mate"
        );
        let c = whole_fragment_molecules(&reads, &[o("z", mate)], Some(&arm));
        assert_eq!(
            (c.fragments, c.independent),
            (2, 1),
            "z carries no junction read"
        );
    }
}
