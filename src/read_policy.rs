//! Which BAM records are reads, for every calling step.
//!
//! Kintsugi reads a BAM as the reads that were sequenced: bases, qualities, name, molecule tags,
//! mate. A secondary or supplementary record is the aligner's second copy of part of a read
//! that has its own primary record, so it is never a read; a QC-fail record failed the
//! sequencer's own filter; a duplicate is another copy of a molecule already counted. None of
//! them enters any calling step. Every read site that feeds a call goes through
//! [`ReadPolicy::is_calling_read`], so the rule cannot drift between passes.
//!
//! This is the only use of the flags the calling steps make. Where a read aligned (position,
//! CIGAR, SA, mapping quality, mate placement) is never a calling input. It is shown in the HTML
//! report and used for VAF, and otherwise read only by emit-only outputs: the breakpoints TSV
//! (`--breakpoints-output`) and the junction calls TSV's `bp_*_modal_n` columns, both from the
//! breakpoint layer (`fusion_breakpoints.rs`); the k-mer hits TSV (`--kmer-hits-output`) and the
//! fragments TSV (`--fusion-fragments-output`), which report a record's alignment; the evidence
//! BAM (`--reads-output`), whose records are sorted by alignment coordinate so it can be
//! indexed; and qc.json's `n_hard_clipped_records`, a count of CIGARs with hard clips.
//!
//! **The duplicate flag is the one exception that is a choice** (C6-099-DUP). Upstream duplicate
//! marking is derived from the aligner's placements of each read and its mate, so honouring it
//! (the default, the default configuration) takes one alignment-derived fact into
//! calling. On UMI-consensus input every record is already one molecule, so such input must not
//! be duplicate-marked; a run counts what the flag made it skip (qc.json
//! `n_duplicate_flagged_skipped`) and warns when the input carries UMIs.
//! `--keep-duplicate-flagged` ([`ReadPolicy::keep_duplicate_flagged`]) makes duplicate-flagged
//! records calling reads instead, so copies of one molecule are grouped by Kintsugi's own
//! molecule identity (UMI tag and contig-space footprint) and nothing else.

/// Secondary (0x100) and supplementary (0x800) records: the aligner's copies, never reads.
pub(crate) const ALIGNER_COPY: u16 = 0x100 | 0x800;

/// The duplicate flag (0x400), set by upstream duplicate marking.
pub(crate) const DUPLICATE: u16 = 0x400;

/// Everything a calling step skips by default: the aligner's copies, QC-fail (0x200),
/// duplicates (0x400).
pub(crate) const NOT_A_CALLING_READ: u16 = ALIGNER_COPY | 0x200 | DUPLICATE;

/// The run's one rule for which records are calling reads. A value, carried from the run's
/// arguments to every read site, so one run applies one rule everywhere and the rule depends on
/// nothing but the flag that sets it. `Default` is the default configuration: duplicate marking
/// honoured.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct ReadPolicy {
    /// `--keep-duplicate-flagged`: a duplicate-flagged record is a calling read. Secondary,
    /// supplementary and QC-fail records are skipped either way.
    pub(crate) keep_duplicate_flagged: bool,
}

impl ReadPolicy {
    /// The flags that make a record not a calling read under this policy.
    fn skipped(self) -> u16 {
        if self.keep_duplicate_flagged {
            NOT_A_CALLING_READ & !DUPLICATE
        } else {
            NOT_A_CALLING_READ
        }
    }

    /// Whether a record with these flags is a read for calling.
    #[inline]
    pub(crate) fn is_calling_read(self, flags: u16) -> bool {
        flags & self.skipped() == 0
    }

    /// Whether this policy skips the record for its duplicate flag alone: a primary, non-QC-fail
    /// record that would be a calling read without the flag. What qc.json
    /// `n_duplicate_flagged_skipped` counts (a duplicate-flagged secondary copy is skipped as a
    /// copy, not counted).
    #[inline]
    pub(crate) fn skips_as_duplicate(self, flags: u16) -> bool {
        !self.keep_duplicate_flagged && flags & NOT_A_CALLING_READ == DUPLICATE
    }

    /// Whether this policy admits the record as a calling read only because it keeps
    /// duplicate-flagged records: the same records [`ReadPolicy::skips_as_duplicate`] names, under
    /// `--keep-duplicate-flagged`. What qc.json `n_duplicate_flagged_kept` counts.
    #[inline]
    pub(crate) fn keeps_as_duplicate(self, flags: u16) -> bool {
        self.keep_duplicate_flagged && flags & NOT_A_CALLING_READ == DUPLICATE
    }
}

/// Whether the aligner stored the record's bases reverse-complemented (0x10). The only
/// orientation fact a calling step takes from a record, and only to restore the bases as they
/// were sequenced ([`as_sequenced`]): an unaligned record of the same read is stored as
/// sequenced, so restoring makes both the same input.
#[inline]
pub(crate) fn stored_reversed(flags: u16) -> bool {
    flags & 0x10 != 0
}

/// A record's bases as sequenced.
pub(crate) fn as_sequenced(stored: &[u8], flags: u16) -> Vec<u8> {
    if stored_reversed(flags) {
        crate::fusions::revcomp(stored)
    } else {
        stored.to_vec()
    }
}

/// The mate side of a record for grouping by `(QNAME, mate)`: 1 (READ1, 0x40), 2 (READ2, 0x80),
/// 0 unpaired (or paired with neither flag).
#[inline]
pub(crate) fn mate_of(flags: u16) -> u8 {
    if flags & 0x1 == 0 {
        0
    } else if flags & 0x40 != 0 {
        1
    } else if flags & 0x80 != 0 {
        2
    } else {
        0
    }
}

fn mate_label(mate: u8) -> &'static str {
    match mate {
        1 => "read 1",
        2 => "read 2",
        _ => "an unpaired read",
    }
}

/// Several PRIMARY records under one read name for one mate (audit 6 C6-047).
///
/// The SAM specification requires exactly one primary line per read: a read's secondary (0x100)
/// and supplementary (0x800) lines are the aligner's other placements of it, and they stay legal
/// (they are never calling reads). Two primary read-1 records under one name are two reads that
/// upstream processing gave one name (lanes or files merged without unique read names, an input
/// concatenated with itself). Kintsugi groups a fragment's reads by name, so it would merge them
/// into one fragment and undercount support, which can turn a call at the floor.
///
/// Checked among the records the run collects, never over a whole-BAM name set (its memory
/// would grow with the input): pass 1's gene-assigned calling records, and every calling record
/// of a candidate fragment in the evidence pass. By default a collision stops the run
/// ([`DuplicatePrimaries::check`]); `--allow-duplicate-primary-records` restores the merge with
/// a warning, and qc.json counts the records merged (`n_duplicate_primary_records`).
///
/// Each `(QNAME, mate)` with `n` primary records counts `n - 1` (the records beyond the first,
/// the ones a merge absorbs); seen by two checks, a key counts the larger of the two.
#[derive(Clone, Debug, Default)]
pub(crate) struct DuplicatePrimaries {
    extra: std::collections::BTreeMap<(Vec<u8>, u8), u64>,
}

impl DuplicatePrimaries {
    /// Record that `(qname, mate)` carries `n` primary records among one check's collection.
    pub(crate) fn note(&mut self, qname: &[u8], mate: u8, n: u64) {
        if n > 1 {
            let e = self.extra.entry((qname.to_vec(), mate)).or_insert(0);
            *e = (*e).max(n - 1);
        }
    }

    /// Records beyond the first under one name and mate: what a merge absorbs.
    pub(crate) fn n_records(&self) -> u64 {
        self.extra.values().sum()
    }

    /// The first offending read (in read-name order, so the same whatever the scan order or
    /// thread count), its mate side and its primary-record count.
    fn first(&self) -> Option<(String, &'static str, u64)> {
        self.extra.iter().next().map(|((q, m), e)| {
            (
                String::from_utf8_lossy(q).into_owned(),
                mate_label(*m),
                e + 1,
            )
        })
    }

    /// Stop the run on any collision unless `allow` (`--allow-duplicate-primary-records`);
    /// with it, warn (the caller calls it once, when every check has been made). `stage` names
    /// what was checked.
    pub(crate) fn check(&self, allow: bool, stage: &str) -> anyhow::Result<()> {
        let Some((q, mate, n)) = self.first() else {
            return Ok(());
        };
        let total = self.n_records();
        if !allow {
            anyhow::bail!(
                "read name `{q}` has {n} primary records for {mate} (records that are neither \
                 secondary 0x100 nor supplementary 0x800), found {stage}; {total} such extra \
                 record{} so far. The SAM specification allows one primary record per read, and \
                 Kintsugi groups a fragment's reads by name, so these reads would be merged into \
                 one fragment and support undercounted. The usual cause is upstream: lanes or \
                 files merged without unique read names, or an input concatenated with itself; \
                 fix the input so every read has a unique name, or pass \
                 --allow-duplicate-primary-records to merge them (off by default; not the \
                 default configuration).",
                if total == 1 { "" } else { "s" },
            );
        }
        tracing::warn!(
            n_duplicate_primary_records = total,
            "{total} duplicate primary records merged ({stage}; the first: read name `{q}`, \
             {n} primary records for {mate}): reads sharing a name and mate are merged into one \
             fragment and support is undercounted (--allow-duplicate-primary-records)"
        );
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// C6-047: a key counts its records beyond the first, the larger of two checks' counts;
    /// the first offender is in read-name order; the check refuses unless allowed.
    #[test]
    fn duplicate_primaries_count_extra_records_and_refuse_by_default() {
        let mut d = DuplicatePrimaries::default();
        assert!(d.check(false, "test").is_ok(), "nothing seen");
        d.note(b"zz", 1, 1);
        assert_eq!(d.n_records(), 0, "one record is no collision");
        d.note(b"zz", 2, 3);
        d.note(b"aa", 1, 2);
        d.note(b"aa", 1, 2);
        assert_eq!(
            d.n_records(),
            3,
            "zz/2: 2 extra, aa/1: 1 extra (seen twice, counted once)"
        );
        let e = d.check(false, "in pass 1").unwrap_err().to_string();
        assert!(
            e.contains("`aa`") && e.contains("2 primary records for read 1"),
            "{e}"
        );
        assert!(d.check(true, "in pass 1").is_ok());
        assert_eq!(mate_of(0x1 | 0x40), 1);
        assert_eq!(mate_of(0x1 | 0x80), 2);
        assert_eq!(mate_of(0x4), 0);
    }

    const HONOUR: ReadPolicy = ReadPolicy {
        keep_duplicate_flagged: false,
    };
    const KEEP: ReadPolicy = ReadPolicy {
        keep_duplicate_flagged: true,
    };

    #[test]
    fn primary_reads_are_reads_and_nothing_else_is() {
        assert_eq!(
            ReadPolicy::default(),
            HONOUR,
            "the default honours duplicate marking"
        );
        // Primary, unpaired or either mate, either stored strand, mapped or not.
        for flags in [0u16, 0x1 | 0x40, 0x1 | 0x80 | 0x10, 0x4, 0x1 | 0x2 | 0x20] {
            assert!(HONOUR.is_calling_read(flags), "{flags:#x}");
            assert!(KEEP.is_calling_read(flags), "{flags:#x}");
            assert!(!HONOUR.skips_as_duplicate(flags), "{flags:#x}");
        }
        for flags in [
            0x100u16,
            0x800,
            0x800 | 0x10,
            0x200,
            0x400,
            0x400 | 0x1 | 0x40,
        ] {
            assert!(!HONOUR.is_calling_read(flags), "{flags:#x}");
        }
    }

    /// `--keep-duplicate-flagged` lets duplicate-flagged records in and nothing else: the
    /// aligner's copies and QC-fail records stay out, duplicate-flagged or not.
    #[test]
    fn keeping_duplicates_keeps_only_duplicates() {
        for flags in [0x400u16, 0x400 | 0x1 | 0x40, 0x400 | 0x4 | 0x10] {
            assert!(KEEP.is_calling_read(flags), "{flags:#x}");
            assert!(HONOUR.skips_as_duplicate(flags), "{flags:#x}");
            assert!(!KEEP.skips_as_duplicate(flags), "{flags:#x}");
            // One policy's skip is the other's keep, record for record.
            assert!(KEEP.keeps_as_duplicate(flags), "{flags:#x}");
            assert!(!HONOUR.keeps_as_duplicate(flags), "{flags:#x}");
        }
        for flags in [0u16, 0x1 | 0x40, 0x4] {
            assert!(!KEEP.keeps_as_duplicate(flags), "{flags:#x}");
        }
        for flags in [
            0x100u16,
            0x800,
            0x200,
            0x400 | 0x100,
            0x400 | 0x800,
            0x400 | 0x200,
        ] {
            assert!(!KEEP.is_calling_read(flags), "{flags:#x}");
            // Skipped for another reason first: not counted as a duplicate skip or keep.
            assert!(!HONOUR.skips_as_duplicate(flags), "{flags:#x}");
            assert!(!KEEP.keeps_as_duplicate(flags), "{flags:#x}");
        }
    }
}
