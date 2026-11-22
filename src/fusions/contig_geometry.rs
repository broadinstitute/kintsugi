//! What a junction contig's own sequence says about its junction, against the reference.
//!
//! A junction contig spells gene A's k-mers, then gene B's (`FusionContig::junction_pos` is an
//! A->B transition). For each gene, its run is placed on the reference by the gene k-mers' own
//! positions in the index and the reference bases there, and the contig's bases past the run are
//! compared with the reference on the same diagonal (`kmer_wall::read_ends`): no alignment. That
//! gives three facts per contig.
//!
//! - **Breakpoints.** Gene A's wall (its last base before the junction) and gene B's wall (its
//!   first base after it), 1-based reference coordinates: where each gene's reference stops
//!   spelling the contig. When both are found they are read against both genes' references
//!   (`kmer_wall::junction_walls`): an indel near the junction is crossed, and no wall runs into
//!   sequence the partner's reference spells better. Two contigs are one junction when both
//!   walls agree, each on the same side (junction calling, `fusion_junctions::Walls`). A
//!   junction contig with either wall NA cannot pass (`wall_na`, the missing-wall guard): a
//!   junction the genome-unique evidence does not place on both sides is not shown to be one,
//!   however `one_locus` reads. The shortarm rescue's reference-window placement never stands
//!   in for a wall (audit 7, D4-1).
//! - **One locus.** The contig is one locus's sequence with the other gene's k-mers spelled
//!   inside it (paralog homology), not a junction (`nobreakpoint`), when EITHER of two rules
//!   says so (`one_locus_either`):
//!   - a gene's reference spells the contig from its run to the contig's end (its walk toward
//!     the junction continues: v0.1.25's rule);
//!   - read against both references (`kmer_wall::one_locus`, audit 6 C6-014), a gene's
//!     reference explains the contig across the junction at least as well as the junction
//!     does: the gene's reference past its run, through the partner's run, up to its own change
//!     point, against the gene up to a change point and the partner from there through its run,
//!     up to the partner's change point. Each gene ends at its own change point under both
//!     readings, so a non-reference end of the contig does not weigh on this rule. It does on
//!     the first: a base the gene's reference does not spell (a paralogous variant, a sample
//!     SNP) in a short decisive end's last few bases stops the walk short of the end, and a
//!     contig only the first rule held one locus reads `no` with a wall NA: the missing-wall
//!     guard (`wall_na`, above) is what keeps it from passing (docs/FUSION_FILTER.md).
//!
//!   A junction needs both: the comparison says the partner explains its stretch strictly
//!   better, and neither gene's reference runs to the contig's end. The first rule alone keeps a
//!   paralog contig with little gene-B-only sequence on its decisive side one locus (the
//!   comparison has no cost for the junction hypothesis: SPAN-1 of the C6-014 review); it also
//!   reads a fusion to a close paralog of the gene's continuation as one locus, the known
//!   limitation in docs/FUSION_FILTER.md. With a gene's run not placed there is no partner to
//!   read against: the first rule alone, and both walks stopping says a junction.
//! - **5'->3' order.** Whether the contig reads each gene in its transcriptional sense (the run's
//!   reference strand against the gene's strand):
//!   - both in sense: reading the contig left to right follows A's transcript into B's, so A is 5';
//!   - both antisense: the reverse complement does the same with B first, so B is 5';
//!   - one in sense and one antisense: the two transcripts meet head to head or tail to tail, and
//!     there is no 5' partner to name;
//!   - a gene's run is not placed: nothing is named (audit 7, D4-1). One gene's sense cannot tell
//!     a sense join from a head-to-head one; that is what the other run says. The shortarm
//!     rescue's reference-window placement of an index-depleted arm does not stand in for it: a
//!     locality prior, not genome-unique evidence, disclosed (`run_ref_*`), never used for
//!     walls or order.
//!
//!   Every criterion is the same for a contig and its reverse complement, so the answer does not
//!   depend on which strand was assembled. A pair takes its PASS junctions' orientation when
//!   every oriented one agrees. When they name BOTH genes as the 5' partner — a balanced
//!   reciprocal translocation, whose two derivative junctions name opposite 5' partners, or one
//!   contig that carries a junction and its reciprocal (an `A::B::A'` anatomy no fragment links)
//!   — the pair is `reciprocal`: both orientations were observed, and it keeps gene-index order.
//!   No weight or margin picks one: the DNA does not say which derivative is the expressed one.
//!   With no oriented PASS junction it is undetermined, also in gene-index order.
//!
//! Needs `--reference` and a strand-annotated index; without them nothing is known (breakpoints
//! NA, the one-locus gate silent, gene-index order).

use std::collections::{HashMap, HashSet};
use std::path::Path;

use anyhow::Result;

use crate::fusion_assembly::FusionContig;
use crate::fusion_index::FusionIndex;
use crate::fusion_junctions::{FurtherBoundary, JunctionCall};
use crate::kmer::kmer_iter;

use super::kmer_wall::{self, End, GeneKmerPositions, RefBases};

/// Gene A is the 5' partner (`Some(true)`), gene B is (`Some(false)`), or undetermined.
pub(crate) type FivePrime = Option<bool>;

/// What one PASS junction says about its pair's 5'->3' order.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum JunctionOrder {
    /// Nothing: its contig reads one gene in sense and the other antisense, a run is not placed,
    /// its anatomy is `undetermined` (one molecule or two junctions), or it is a reciprocal twin
    /// whose anatomy is not `reciprocal` (audit 8 ACC-2).
    Undetermined,
    /// Gene A is the 5' partner (`true`) or gene B is.
    FivePrime(bool),
    /// Both: the contig carries a junction AND its reciprocal (a `reciprocal` anatomy).
    Both,
}

/// A pair's 5'->3' reading, when its PASS junctions give one.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum PairOrder {
    /// Gene A is the 5' partner (`true`) or gene B is.
    FivePrime(bool),
    /// Both genes are named as the 5' partner: the fusion and its reciprocal were observed.
    Reciprocal,
}

/// The orientation of every junction contig and of every pair that has one.
#[derive(Default, Debug)]
pub(crate) struct Orientations {
    /// Each junction's representative contig, read at its A->B transition (the walls the
    /// junction carries). A geometric fact about that transition; what the junction says about
    /// the PAIR can differ (`junction_order`).
    junction: HashMap<((u32, u32), usize), bool>,
    /// Junctions whose contig's anatomy says it carries both orientations (`reciprocal`), or
    /// neither (`undetermined`): `anatomy::Anatomy::verdict`.
    both: std::collections::HashSet<((u32, u32), usize)>,
    neither: std::collections::HashSet<((u32, u32), usize)>,
    pair: HashMap<(u32, u32), bool>,
    reciprocal: std::collections::HashSet<(u32, u32)>,
}

impl Orientations {
    /// Junction `ji` of `pair` (its index in the pair's `JunctionCall` list): its contig's A->B
    /// transition read in sense.
    pub(crate) fn junction(&self, pair: (u32, u32), ji: usize) -> FivePrime {
        self.junction.get(&(pair, ji)).copied()
    }

    /// What junction `ji` says about its pair's order: its transition's reading, unless its
    /// contig's anatomy says it carries both orientations or may carry either.
    pub(crate) fn junction_order(&self, pair: (u32, u32), ji: usize) -> JunctionOrder {
        let key = (pair, ji);
        match self.junction(pair, ji) {
            None => JunctionOrder::Undetermined,
            Some(_) if self.neither.contains(&key) => JunctionOrder::Undetermined,
            Some(_) if self.both.contains(&key) => JunctionOrder::Both,
            Some(o) => JunctionOrder::FivePrime(o),
        }
    }

    /// The pair's 5' partner, when its PASS junctions name exactly one.
    pub(crate) fn pair(&self, pair: (u32, u32)) -> FivePrime {
        self.pair.get(&pair).copied()
    }

    /// Whether the pair's PASS junctions name both genes as the 5' partner.
    pub(crate) fn is_reciprocal(&self, pair: (u32, u32)) -> bool {
        self.reciprocal.contains(&pair)
    }

    pub(crate) fn n_pairs(&self) -> usize {
        self.pair.len()
    }

    pub(crate) fn n_reciprocal(&self) -> usize {
        self.reciprocal.len()
    }

    /// Take each junction's anatomy (keyed (pair, junction index), as the caller builds it): a
    /// `reciprocal` contig names both orientations, an `undetermined` one names neither. Its
    /// first A->B transition alone was one of the two junctions it carries, chosen by which way
    /// the contig happened to be assembled.
    ///
    /// `twins`: the junctions whose contig is a reciprocal twin (`twin_of`, audit 7 C7-008), the
    /// original read backwards so its other join is the junction. A twin whose anatomy is not
    /// `reciprocal` names no order (audit 8 ACC-2; Mark: B): where one molecule carries both joins
    /// (`complex`), the original's A->B transition is the event's order and the twin's is the same
    /// event read from its other end, so its vote made a one-molecule event `reciprocal` and could
    /// put the inserted gene first.
    pub(crate) fn apply_anatomy(
        &mut self,
        anatomy: &HashMap<((u32, u32), usize), super::anatomy::Anatomy>,
        twins: &std::collections::HashSet<((u32, u32), usize)>,
    ) {
        for (key, a) in anatomy {
            match a.verdict() {
                "reciprocal" => {
                    self.both.insert(*key);
                }
                "undetermined" => {
                    self.neither.insert(*key);
                }
                _ if twins.contains(key) => {
                    self.neither.insert(*key);
                }
                _ => {}
            }
        }
    }

    /// How junction `ji` of `pair` names its genes in every per-junction output ([`JunctionFrame`]).
    pub(crate) fn frame(&self, pair: (u32, u32), ji: usize) -> JunctionFrame {
        JunctionFrame {
            five: self.junction(pair, ji),
        }
    }

    #[cfg(test)]
    pub(crate) fn with_pairs(pairs: &[((u32, u32), bool)]) -> Self {
        Orientations {
            pair: pairs.iter().copied().collect(),
            ..Default::default()
        }
    }

    /// Junction readings only (`junction`), keyed (pair, junction index).
    #[cfg(test)]
    pub(crate) fn with_junctions(junctions: &[(((u32, u32), usize), bool)]) -> Self {
        Orientations {
            junction: junctions.iter().copied().collect(),
            ..Default::default()
        }
    }
}

/// The ONE gene order of every per-junction output: the junction TSV row, the report's junction
/// row and call-card junction, and (through `KS_CHAIN`, already per junction) the VCF. A junction
/// names its genes in ITS OWN 5'->3' order, read off its representative contig at its A->B
/// transition ([`Orientations::junction`]); a junction that names no 5' partner reads in its
/// contig's own order, which is pair-key order (the stored contig always reads `pair_key.0`
/// first). Never the call's order: a call's order is a rollup over its junctions (undefined on a
/// reciprocal call, and changed by named calls), and it would label one junction of a reciprocal
/// call backwards.
///
/// Offsets and sequences into the contig (`junction_offset`, `junction_interval`, `homology_seq`,
/// `anatomy_detail`) index the contig AS WRITTEN ([`JunctionFrame::contig_frame`], audit 7
/// C7-062): 5'->3' in the row's own gene order when the junction names a 5' partner, so they move
/// with the genes; the contigs FASTA, the novel k-mer TSV and `kintsugi genotype` read the same
/// written contig. *Change after v0.1.28:* they indexed the contig as stored, and
/// `contig_strand` `-` warned that they counted from the row's second gene.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct JunctionFrame {
    five: FivePrime,
}

impl JunctionFrame {
    /// Pair-key-order values (`pair_key.0`'s, `pair_key.1`'s) in the junction's own order.
    pub(crate) fn order<T>(&self, pk0: T, pk1: T) -> (T, T) {
        if self.five == Some(false) {
            (pk1, pk0)
        } else {
            (pk0, pk1)
        }
    }

    /// Whether the junction names a 5' partner (its gene order is then 5'->3'; otherwise it is the
    /// contig's own order and claims none).
    pub(crate) fn oriented(&self) -> bool {
        self.five.is_some()
    }

    /// How the WRITTEN contig reads against the row's gene order: `+` it reads the row's first
    /// gene first, in sense (every junction that names a 5' partner, since the contig is written
    /// 5'->3', audit 7 C7-062); `.` the junction names no 5' partner, and the row and the contig
    /// are in the contig's own (pair-key) order. *Change after v0.1.28:* `-` meant the contig was
    /// written as stored, the reverse complement of the fusion's sense strand.
    pub(crate) fn contig_strand(&self) -> &'static str {
        match self.five {
            Some(_) => "+",
            None => ".",
        }
    }

    /// The frame this junction's representative contig (`len` bases) is written in: the same
    /// 5'->3' reading the row's gene order follows ([`super::frame::ContigFrame`]).
    pub(crate) fn contig_frame(&self, len: usize) -> super::frame::ContigFrame {
        super::frame::ContigFrame::new(self.five, len)
    }
}

/// The facts of one junction contig (module doc).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct ContigGeometry {
    pub five_prime: FivePrime,
    /// Gene A's last base before the junction, 1-based: read against both genes' references
    /// when `wall_b` is also found (`kmer_wall::junction_walls`), else gene A's own walk.
    pub wall_a: Option<i64>,
    /// Gene B's first base after the junction, 1-based, as `wall_a`.
    pub wall_b: Option<i64>,
    /// `Some(true)`: a gene's reference spells the contig from its run to the contig's end, or
    /// explains it across the junction at least as well as the junction does
    /// (`kmer_wall::one_locus`) ([`one_locus_either`]); `Some(false)`: the junction explains it
    /// strictly better for both genes and neither gene's reference runs to the end; `None`: not
    /// decidable (a run not placed, and the one-reference walks say nothing: [`one_locus_from`]).
    pub one_locus: Option<bool>,
    /// The strand each gene's run reads on the reference: `Some(true)` when the contig spells
    /// the forward strand, which says which side of its wall the contig's own bases lie on.
    /// Junction merging keys on it with the walls (`fusion_junctions::Walls`: a balanced
    /// reciprocal's two derivatives break each gene in the same place and differ only in the
    /// side they keep), named calls are matched to junctions on it, and the report's join plot
    /// cuts each gene's reference window by it. No verdict reads it.
    pub fwd_a: Option<bool>,
    pub fwd_b: Option<bool>,
    /// The junction as an interval of contig offsets (0-based, inclusive): the bases a k-mer
    /// window must cover to cross the junction. Read off the two walls' contig offsets: gene
    /// B's reference spells the contig from just past its wall, gene A's up to just before
    /// its wall, so a window is spelled by neither gene's reference exactly when it holds a base
    /// gene B does not spell and one gene A does not spell. At a clean junction that is the two
    /// bases either side of the break; with microhomology the shared bases lie between them,
    /// so the window spans the whole ambiguity. `None` without both walls. What a molecule's
    /// matched footprint must cover to span the junction, in every spanning count
    /// (`fusion_junctions::SpanTarget`, audit 6 C6-113; `junction_pos` when `None`), and emitted
    /// (the junction TSV's and the contigs FASTA's `junction_interval`) for `kintsugi genotype`.
    pub junction_interval: Option<(usize, usize)>,
    /// The bases inside `junction_interval` (offsets `lo+1 ..= hi-1`), by whose reference spells
    /// them: positive, that many both genes spell (exact microhomology, so the break can sit
    /// anywhere across them); negative, that many neither spells (inserted bases, or a variant
    /// next to the junction); 0, a clean join. Display only (the report's pileup draws it).
    pub junction_overlap: Option<i64>,
    /// Each wall's uncertainty region (`kmer_wall::WallRegions`): where the wall may be, by the
    /// walks' own change-point likelihoods (a 1/100 support interval). Read with the
    /// two-reference walls only (`kmer_wall::junction_walls`); `None` where they are not read.
    /// Only the second pass's crossing test reads it (CRIT-2); walls, intervals, breakpoints and
    /// merging read the walls.
    pub wall_regions: Option<kmer_wall::WallRegions>,
    /// Each wall's indel-reading interval (`kmer_wall::IndelReadings`, the `kmer_wall` module
    /// doc, step 5): where the wall lies under the indel readings its walk weighed and admitted,
    /// as reference-coordinate offsets from `wall_a`/`wall_b`, and whether a reading widened that
    /// wall's region. Read with the two-reference walls only; `None` where they are not read. The
    /// VCF's `CIPOS` reads the intervals; walls, intervals, breakpoints and merging never do.
    /// Reference coordinates, so contig extension does not move them.
    pub wall_readings: Option<kmer_wall::IndelReadings>,
}

impl ContigGeometry {
    /// The walls junction merging keys on (`fusion_junctions::Walls`): each wall with the side
    /// its gene's bases lie on, the side only where the wall is placed.
    pub(crate) fn walls(&self) -> crate::fusion_junctions::Walls {
        crate::fusion_junctions::Walls {
            a: self.wall_a,
            fwd_a: self.wall_a.and(self.fwd_a),
            b: self.wall_b,
            fwd_b: self.wall_b.and(self.fwd_b),
        }
    }
}

/// The bases a window must cover to cross a junction, from where each side's reference stops:
/// `last_not_b` is the last base the right-hand side's reference does not spell, `first_not_a`
/// the first base the left-hand side's reference does not spell. A window crosses when it holds
/// one of each: it starts at or before `last_not_b` and ends at or after `first_not_a`. When the
/// walls cross over (bases next to the junction that neither reference spells: untemplated bases,
/// or a variant within four bases of the junction, which spells the same contig), the junction
/// lies somewhere between them and only a window covering one base beyond each is sure to cross
/// it, so the interval widens to that. Returned as `(lo, hi)`, inclusive.
pub(crate) fn crossing_interval(last_not_b: usize, first_not_a: usize) -> (usize, usize) {
    (
        last_not_b.min(first_not_a.saturating_sub(1)),
        first_not_a.max(last_not_b + 1),
    )
}

/// Every junction contig's facts, keyed by (pair, contig ordinal in the pair's assembly).
#[derive(Default, Debug)]
pub(crate) struct Geometry {
    contigs: HashMap<((u32, u32), usize), ContigGeometry>,
    /// Each junction contig's further boundaries with their walls ([`further_boundaries`]);
    /// absent when it has none.
    further: HashMap<((u32, u32), usize), Vec<FurtherBoundary>>,
    /// Junction contigs whose walls or junction interval the second pass's extension would have
    /// moved, had they been read after it ([`Geometry::pre_extension`], EVB-4). Disclosed per
    /// contig and counted in qc.json; nothing reads it for a verdict.
    moved_by_extension: HashSet<((u32, u32), usize)>,
}

impl Geometry {
    pub(crate) fn contig(&self, pair: (u32, u32), contig_idx: usize) -> ContigGeometry {
        self.contigs
            .get(&(pair, contig_idx))
            .copied()
            .unwrap_or_default()
    }

    /// Whether either of the contig's two walls is NA (the missing-wall guard, `wall_na`):
    /// `None` when its walls were not read at all (no `--reference`, an index without gene
    /// strands, or not a junction contig), which is not a missing wall and never rejects.
    pub(crate) fn wall_na(&self, pair: (u32, u32), contig_idx: usize) -> Option<bool> {
        self.contigs
            .get(&(pair, contig_idx))
            .map(|g| g.wall_a.is_none() || g.wall_b.is_none())
    }

    /// The contig's further boundaries ([`further_boundaries`]), in contig order.
    pub(crate) fn further(&self, pair: (u32, u32), contig_idx: usize) -> &[FurtherBoundary] {
        self.further
            .get(&(pair, contig_idx))
            .map(Vec::as_slice)
            .unwrap_or(&[])
    }

    pub(crate) fn n_contigs(&self) -> usize {
        self.contigs.len()
    }

    /// Whether extension would have moved this contig's walls or junction interval
    /// ([`Geometry::pre_extension`]): `false` without the second pass.
    pub(crate) fn moved_by_extension(&self, pair: (u32, u32), contig_idx: usize) -> bool {
        self.moved_by_extension.contains(&(pair, contig_idx))
    }

    /// How many junction contigs [`Geometry::moved_by_extension`] holds.
    pub(crate) fn n_moved_by_extension(&self) -> usize {
        self.moved_by_extension.len()
    }

    /// How many junction-contig walls an admitted indel reading widened the uncertainty region
    /// of (`kmer_wall::IndelReadings`): the run's `indel readings` log line.
    pub(crate) fn n_walls_widened(&self) -> usize {
        self.contigs
            .values()
            .filter_map(|g| g.wall_readings)
            .map(|r| usize::from(r.widened_a) + usize::from(r.widened_b))
            .sum()
    }

    /// The one reading of every junction contig once the second pass has extended them (EVB-4):
    /// the walls, junction interval, one-locus reading, sides and 5'->3' sense read on the contigs
    /// AS ASSEMBLED (`early`, before extension), carried into the extended contigs' offsets by the
    /// bases extension prepended (`early_jp` holds each contig's junction offset before it, and
    /// `assembled` the contigs after it). `late` is the same contigs read after extension, used
    /// only to disclose where it would have differed ([`Geometry::moved_by_extension`]). Returns
    /// that reading and how many contigs' one-locus reading extension would have changed (logged).
    ///
    /// **Why the pre-extension reading.** The second pass decides recruit credit, the recount set
    /// and its junction k-mers on the walls of the contigs as assembled (it has to: the recruits
    /// are what extends them). The verdict, the breakpoints and the one-locus gate used to read
    /// them again after extension, so one contig could be credited against one interval and
    /// judged against another. The assembled contig is the sequence two molecules agree on, base
    /// by base (`fusion_assembly::MIN_KMER_COVERAGE`); an extension is a recruit tail, which one
    /// read can supply. So one interval everywhere, the assembled contig's: a wall only a tail
    /// places stays unplaced, and a tail cannot make a one-locus contig a junction (a gene's walk
    /// running to the assembled contig's end still says one locus). Extension still adds its
    /// bases to the contig (its sequence, length, anatomy and every read-to-contig measure).
    pub(crate) fn pre_extension(
        early: Geometry,
        early_jp: &HashMap<((u32, u32), usize), usize>,
        late: &Geometry,
        assembled: &HashMap<(u32, u32), Vec<FusionContig>>,
    ) -> (Geometry, usize) {
        let Geometry {
            contigs: mut early_contigs,
            further: mut early_further,
            ..
        } = early;
        let mut out = Geometry::default();
        let mut n_one_locus_changed = 0usize;
        for (&key, &jp0) in early_jp {
            let Some(jp1) = assembled
                .get(&key.0)
                .and_then(|v| v.get(key.1))
                .and_then(|c| c.junction_pos)
            else {
                continue;
            };
            // Extension only prepends and appends: every assembled base moved right by the bases
            // prepended, and the junction offset with them.
            let shift = jp1.saturating_sub(jp0);
            let mv = |(lo, hi): (usize, usize)| (lo + shift, hi + shift);
            let g = early_contigs.remove(&key).map(|mut g| {
                g.junction_interval = g.junction_interval.map(mv);
                // The walls' uncertainty regions are offsets too (the second pass reads them on
                // the contig as assembled; carried here so every later reader sees one reading).
                g.wall_regions = g.wall_regions.map(|r| kmer_wall::WallRegions {
                    a_last: mv(r.a_last),
                    b_first: mv(r.b_first),
                });
                g
            });
            let now = late.contig(key.0, key.1);
            let was = g.unwrap_or_default();
            if was.junction_interval != now.junction_interval || was.walls() != now.walls() {
                out.moved_by_extension.insert(key);
            }
            n_one_locus_changed += usize::from(was.one_locus != now.one_locus);
            if let Some(g) = g {
                out.contigs.insert(key, g);
            }
            if let Some(mut f) = early_further.remove(&key) {
                for b in &mut f {
                    b.pos += shift;
                    b.interval = b.interval.map(mv);
                }
                out.further.insert(key, f);
            }
        }
        (out, n_one_locus_changed)
    }

    #[cfg(test)]
    pub(crate) fn with_contigs(contigs: &[(((u32, u32), usize), ContigGeometry)]) -> Self {
        Geometry {
            contigs: contigs.iter().copied().collect(),
            ..Default::default()
        }
    }
}

/// One locus (audit 6, C6-014, and the review of its fix, SPAN-1): either of two rules.
///
/// - **v0.1.25's sufficient condition**: a gene's one-reference walk toward the junction
///   continuing to the contig's end (`End::Continues`) says one locus, whatever else is known.
/// - **The two-reference comparison** (`two_reference`, `kmer_wall::one_locus`, with both runs
///   placed): one locus when either gene's own reference explains the bases past its run at least
///   as well as the junction does.
///
/// The contig is one locus when EITHER says so, and a junction only when the comparison says
/// junction and neither walk runs to the contig's end. The comparison alone has no cost for the
/// junction hypothesis: on a paralog contig (gene B's locus carrying gene A's alleles at a few
/// paralogous sequence variants) it charges gene B's reading for every gene-A-allele variant and
/// earns that back only from bases gene B alone spells on the contig's decisive side, about 4.1
/// of them per variant, so a contig ending close to the variants read as a junction, though gene
/// B's reference spells it to its end. The sufficient condition keeps those one locus. The price
/// is v0.1.25's dependence on the contig's last base in that one direction: a true fusion whose
/// partner continues the gene's sequence closely enough (>~76% identical) for the gene's walk to
/// reach the contig's end is read as one locus (docs/FUSION_FILTER.md, "Known limitation").
/// A change-point charge on the comparison (`ln(m)`, audit 7 C7-018) does not replace the
/// sufficient condition: it is worth about three matches, the paralog's lead about four per
/// variant, so both rules stay until a model of paralog haplotypes is built (same section).
///
/// Without both runs placed (`two_reference` is `None`) there is no partner to read against, and
/// the one-reference rule decides alone ([`one_locus_from`]).
pub(crate) fn one_locus_either(
    two_reference: Option<bool>,
    a_toward_junction: Option<End>,
    b_toward_junction: Option<End>,
) -> Option<bool> {
    let reference_continues = matches!(a_toward_junction, Some(End::Continues))
        || matches!(b_toward_junction, Some(End::Continues));
    match two_reference {
        Some(comparison) => Some(reference_continues || comparison),
        None => one_locus_from(a_toward_junction, b_toward_junction),
    }
}

/// One locus from the one-reference walks toward the junction, the rule when a gene's run is not
/// placed (no partner to read against; with both placed, [`one_locus_either`] adds the
/// two-reference comparison): either gene's reference continuing to the contig's end says one
/// locus, both stopping says a junction, anything else says nothing.
pub(crate) fn one_locus_from(
    a_toward_junction: Option<End>,
    b_toward_junction: Option<End>,
) -> Option<bool> {
    match (a_toward_junction, b_toward_junction) {
        (Some(End::Continues), _) | (_, Some(End::Continues)) => Some(true),
        (Some(End::Wall(_)), Some(End::Wall(_))) => Some(false),
        _ => None,
    }
}

/// Whether the contig reads gene `g` in its transcriptional sense: the run's reference strand
/// against the gene's strand. `None` without a placed run or a known strand.
fn sense(forward: Option<bool>, strand: char) -> Option<bool> {
    match strand {
        '+' => forward,
        '-' => forward.map(|f| !f),
        _ => None,
    }
}

/// Gene A is 5' of gene B in a sequence that spells A's k-mers before B's, from whether each run
/// reads its gene in sense (`None` = run not placed or strand unknown): only when both are known
/// and agree.
pub(crate) fn five_prime_from_sense(sense_a: Option<bool>, sense_b: Option<bool>) -> FivePrime {
    match (sense_a, sense_b) {
        (Some(a), Some(b)) if a == b => Some(a),
        // One in sense and one antisense: head to head or tail to tail. One run not placed
        // (audit 7, D4-1): the placed gene's sense alone cannot tell a sense join from a
        // head-to-head one, which is exactly what the unplaced run would have said, so it names
        // nothing either. A reference-window placement (the shortarm rescue) does not stand in
        // for the run: it is a locality prior, not genome-unique evidence.
        _ => None,
    }
}

/// The facts of one A->B junction contig: gene A's run is on its left, gene B's on its right, so
/// A's walk toward the junction is its right end and B's its left. Each run is taken from its own
/// side of `junction_pos` (the first gene-B k-mer), so a second transition elsewhere in the
/// contig (A, B, then A again) cannot stand in for this junction's.
fn contig_geometry<HS: std::hash::BuildHasher + Sync>(
    seq: &[u8],
    junction_pos: usize,
    pair: (u32, u32),
    k: usize,
    index: &FusionIndex<HS>,
    positions: &GeneKmerPositions,
    refb: &mut RefBases,
) -> ContigGeometry {
    contig_geometry_within(
        seq,
        0..junction_pos,
        junction_pos..usize::MAX,
        pair,
        k,
        index,
        positions,
        refb,
    )
}

/// [`contig_geometry`] with each gene's run taken from k-mers starting in its own range: gene A's
/// from `a_starts` (left of the junction), gene B's from `b_starts` (right of it).
#[allow(clippy::too_many_arguments)]
fn contig_geometry_within<HS: std::hash::BuildHasher + Sync>(
    seq: &[u8],
    a_starts: std::ops::Range<usize>,
    b_starts: std::ops::Range<usize>,
    pair: (u32, u32),
    k: usize,
    index: &FusionIndex<HS>,
    positions: &GeneKmerPositions,
    refb: &mut RefBases,
) -> ContigGeometry {
    let strand = |g: u32| index.gene_strands.get(g as usize).copied().unwrap_or('.');
    let a = kmer_wall::read_ends_within(seq, pair.0, k, index, positions, refb, a_starts);
    let b = kmer_wall::read_ends_within(seq, pair.1, k, index, positions, refb, b_starts);
    let wall = |e: Option<End>| match e {
        Some(End::Wall(w)) => Some(w.g),
        _ => None,
    };
    // The walls (audit 6, C6-005). When both genes' walks toward the junction end in walls, the
    // partner is known, and both walls are read against both references
    // (`kmer_wall::junction_walls`): each is its gene's own change point from a walk whose indel
    // look-ahead stops at the partner's first base (partner sequence cannot veto an indel shift),
    // never past where the partner's reference explains the bases better than the gene's own
    // continuation; exact microhomology claimed by both walls, bases neither spells by neither.
    // Otherwise (a gene's run not placed, or its walk running to the contig's end) there is no
    // partner to read against, and a wall is its own gene's one-reference walk. The two-reference
    // read only places walls both of those walks found.
    let (wall_a, wall_b, ax, bx, wall_regions, wall_readings) =
        match kmer_wall::junction_walls(seq, k, &a, &b, refb) {
            Some(t) => (
                Some(t.a.g),
                Some(t.b.g),
                Some(t.a_x),
                Some(t.b_x),
                Some(t.regions),
                Some(t.readings),
            ),
            None => (wall(a.right), wall(b.left), a.right_x, b.left_x, None, None),
        };
    ContigGeometry {
        five_prime: five_prime_from_sense(
            sense(a.forward, strand(pair.0)),
            sense(b.forward, strand(pair.1)),
        ),
        wall_a,
        wall_b,
        // One locus (audit 6, C6-014; SPAN-1 of its review): either rule says so
        // (`one_locus_either`).
        // - v0.1.25's: a gene's one-reference walk toward the junction runs to the contig's
        //   end (`End::Continues`).
        // - The two-reference comparison, with both runs placed: either gene's own reference
        //   explains the bases past its run (across the junction and through the partner's run,
        //   up to its own change point) at least as well as the junction does (the gene up to a
        //   change point, the partner from there through its run, up to the partner's change
        //   point), scored by the walks' change-point model. It catches what the walk cannot:
        //   one non-reference base at the contig's end stops the walk short of it.
        // A junction needs the comparison's verdict AND neither walk running to the end. Without
        // both runs, the one-reference rule alone.
        one_locus: one_locus_either(kmer_wall::one_locus(seq, k, &a, &b, refb), a.right, b.left),
        fwd_a: a.forward,
        fwd_b: b.forward,
        // A's walk toward the junction ends at its wall (`ax`: the first base A does not spell);
        // B's at its wall (`bx`: the last base B does not spell).
        junction_interval: match (wall_a, ax, wall_b, bx) {
            (Some(_), Some(ax), Some(_), Some(bx)) => Some(crossing_interval(bx, ax)),
            _ => None,
        },
        // A spells up to `ax - 1` and B from `bx + 1`: the bases between are A's and B's both
        // when `ax - 1 > bx`, and neither's when the walls cross.
        junction_overlap: match (wall_a, ax, wall_b, bx) {
            (Some(_), Some(ax), Some(_), Some(bx)) => Some(ax as i64 - bx as i64 - 1),
            _ => None,
        },
        wall_regions,
        wall_readings,
    }
}

/// A junction contig's further boundaries (audit 6, C6-024): every gene-to-gene transition of its
/// k-mer label track (`fusion_assembly::boundaries`) other than its junction, each with the walls
/// a contig of that junction alone would carry.
///
/// **Rule.** A boundary's walls are read from the two label blocks that meet there and nothing
/// else (each gene's run from the k-mers starting between the neighbouring boundaries), by the
/// same wall walk as the junction's ([`contig_geometry_within`]), on the sequence oriented gene A
/// first: as stored when gene A's block is the left one, reverse complemented when gene B's is.
/// That is how the assembler stores a contig of that junction alone (A first), so the walls and
/// their sides compare directly with any other contig's. The reciprocal junction of an `A::B::A'`
/// contig (B into A again) reads, reverse complemented, A' then B, and its walls are those a
/// standalone contig of the other derivative's join carries.
///
/// Empty when the contig's junction is not one of its label track's boundaries (it always is, as
/// the assembler places `junction_pos`; the guard keeps a contig whose track says otherwise out
/// of merging rather than guessing which transition is its junction).
fn further_boundaries<HS: std::hash::BuildHasher + Sync>(
    contig: &FusionContig,
    pair: (u32, u32),
    k: usize,
    index: &FusionIndex<HS>,
    positions: &GeneKmerPositions,
    refb: &mut RefBases,
) -> Vec<FurtherBoundary> {
    use crate::fusion_assembly::KmerGene;
    let Some(jp) = contig.junction_pos else {
        return Vec::new();
    };
    let bs = crate::fusion_assembly::boundaries(&contig.kmer_genes);
    if !bs
        .iter()
        .any(|b| b.pos == jp && b.left == KmerGene::A && b.right == KmerGene::B)
    {
        return Vec::new();
    }
    let nk = contig.kmer_genes.len();
    let mut out = Vec::new();
    for (i, b) in bs.iter().enumerate() {
        if b.pos == jp {
            continue;
        }
        // The k-mer starts of the two blocks meeting here: from the previous boundary to this
        // one, and from this one to the next. Each range holds one block of each gene at most,
        // and only this boundary's block of the gene a run is read for.
        let left = if i == 0 { 0 } else { bs[i - 1].pos }..b.pos;
        let right = b.pos..bs.get(i + 1).map_or(nk, |n| n.pos);
        let (g, interval) = match (b.left, b.right) {
            (KmerGene::A, KmerGene::B) => {
                let g = contig_geometry_within(
                    &contig.seq,
                    left,
                    right,
                    pair,
                    k,
                    index,
                    positions,
                    refb,
                );
                (g, g.junction_interval)
            }
            (KmerGene::B, KmerGene::A) => {
                // Reverse complemented, the k-mer starting at `o` starts at `nk - 1 - o`.
                let flip = |r: std::ops::Range<usize>| nk - r.end..nk - r.start;
                let rc = super::reads::revcomp(&contig.seq);
                let g = contig_geometry_within(
                    &rc,
                    flip(right),
                    flip(left),
                    pair,
                    k,
                    index,
                    positions,
                    refb,
                );
                // The interval back on the contig as stored: base `o` of the reverse complement
                // is base `len - 1 - o` of the contig.
                let last = contig.seq.len() - 1;
                (
                    g,
                    g.junction_interval.map(|(lo, hi)| (last - hi, last - lo)),
                )
            }
            _ => continue,
        };
        out.push(FurtherBoundary {
            pos: b.pos,
            left_is_a: b.left == KmerGene::A,
            walls: g.walls(),
            interval,
        });
    }
    out
}

/// A pair's order from its junctions' (order, PASS): the 5' partner every PASS junction that
/// names one names; `Reciprocal` when they name both genes (two derivatives, or a contig carrying
/// both); `None` when none names either. Junctions that do not pass are not calls and say nothing
/// about the pair.
pub(crate) fn pair_order(junctions: &[(JunctionOrder, bool)]) -> Option<PairOrder> {
    let (mut a, mut b) = (false, false);
    for &(o, pass) in junctions {
        if !pass {
            continue;
        }
        match o {
            JunctionOrder::FivePrime(true) => a = true,
            JunctionOrder::FivePrime(false) => b = true,
            JunctionOrder::Both => (a, b) = (true, true),
            JunctionOrder::Undetermined => {}
        }
    }
    match (a, b) {
        (true, true) => Some(PairOrder::Reciprocal),
        (true, false) => Some(PairOrder::FivePrime(true)),
        (false, true) => Some(PairOrder::FivePrime(false)),
        (false, false) => None,
    }
}

/// The reference and the index's gene k-mer positions, kept open so one contig set can be read
/// twice (audit 6, C6-113): before the second pass, on the contigs as assembled, the reading
/// everything uses (the pass-1 molecules a recruit is checked against, and, carried into the
/// extended contigs' offsets, the verdict and every output: [`Geometry::pre_extension`], EVB-4);
/// and after it, on the extended contigs, only to disclose where extension would have moved a
/// contig's walls. Positions already loaded are not streamed again, so the second read streams
/// the index only for k-mers extension added. Without the second pass it reads once.
pub(crate) struct WallReader {
    index_path: std::path::PathBuf,
    reference: std::path::PathBuf,
    /// Opened at the first contig set with gene k-mers to read, as a one-time read always did.
    refb: Option<RefBases>,
    positions: GeneKmerPositions,
    /// Every k-mer a stream of the index has looked for, found or not.
    queried: HashSet<u64>,
}

impl WallReader {
    /// `None` without a reference or a strand-annotated index: nothing is known (module doc). Opens
    /// nothing yet: the reference is opened by the first read that has gene k-mers to place.
    pub(crate) fn open<HS: std::hash::BuildHasher + Sync>(
        index: &FusionIndex<HS>,
        index_path: &Path,
        reference: Option<&Path>,
    ) -> Result<Option<Self>> {
        let Some(reference) = reference else {
            return Ok(None);
        };
        if !index.has_strand {
            return Ok(None);
        }
        Ok(Some(WallReader {
            index_path: index_path.to_path_buf(),
            reference: reference.to_path_buf(),
            refb: None,
            positions: GeneKmerPositions::default(),
            queried: HashSet::new(),
        }))
    }

    /// The facts of every junction contig of `assembled`. The strand of each gene k-mer is read
    /// off the reference at the index's recorded position, and so is every base the walks
    /// compare.
    pub(crate) fn analyze<HS: std::hash::BuildHasher + Sync>(
        &mut self,
        index: &FusionIndex<HS>,
        assembled: &HashMap<(u32, u32), Vec<FusionContig>>,
        k: usize,
    ) -> Result<Geometry> {
        let mut out = Geometry::default();
        let junction_contigs = |pk: &(u32, u32)| -> Vec<(usize, &FusionContig)> {
            assembled[pk]
                .iter()
                .enumerate()
                .filter(|(_, c)| c.junction_pos.is_some() && c.seq.len() >= k)
                .collect()
        };
        let mut needed: HashSet<u64> = HashSet::new();
        for pk in assembled.keys() {
            for (_, contig) in junction_contigs(pk) {
                needed.extend(kmer_iter(&contig.seq, k).map(|(h, _)| h).filter(
                    |h| matches!(index.kmer_to_gene.get(h), Some(&g) if g == pk.0 || g == pk.1),
                ));
            }
        }
        if needed.is_empty() {
            return Ok(out);
        }
        // Taken for this read and put back after it (an error ends the run).
        let mut rb = match self.refb.take() {
            Some(r) => r,
            None => RefBases::open(&self.reference)?,
        };
        let refb = &mut rb;
        needed.retain(|h| !self.queried.contains(h));
        if !needed.is_empty() {
            let more = GeneKmerPositions::load(&self.index_path, &needed, refb, k)?;
            self.positions.absorb(more);
            self.queried.extend(needed);
        }
        let positions = &self.positions;
        // Sorted, so the reference reads (and any error they raise) happen in a fixed order.
        let mut pairs: Vec<&(u32, u32)> = assembled.keys().collect();
        pairs.sort_unstable();
        for pk in pairs {
            for (ci, contig) in junction_contigs(pk) {
                let Some(jp) = contig.junction_pos else {
                    continue; // `junction_contigs` keeps only contigs with one
                };
                let g = contig_geometry(&contig.seq, jp, *pk, k, index, positions, refb);
                out.contigs.insert((*pk, ci), g);
                let f = further_boundaries(contig, *pk, k, index, positions, refb);
                if !f.is_empty() {
                    out.further.insert((*pk, ci), f);
                }
            }
        }
        refb.take_error()?;
        self.refb = Some(rb);
        Ok(out)
    }
}

/// Each junction's orientation: its representative contig's. Pairs are oriented later, from
/// their junctions' verdicts ([`Orientations::orient_pairs`]).
pub(crate) fn orient(
    junctions: &HashMap<(u32, u32), Vec<JunctionCall>>,
    geometry: &Geometry,
) -> Orientations {
    let mut out = Orientations::default();
    for (pk, calls) in junctions {
        for (ji, c) in calls.iter().enumerate() {
            if let Some(o) = geometry.contig(*pk, c.contig_idx).five_prime {
                out.junction.insert((*pk, ji), o);
            }
        }
    }
    out
}

impl Orientations {
    /// Each pair's order from its junctions' and their verdicts (`pass[pair][ji]`, in the pair's
    /// `JunctionCall` order): [`pair_order`]. Run after [`Orientations::apply_anatomy`].
    pub(crate) fn orient_pairs(&mut self, pass: &HashMap<(u32, u32), Vec<bool>>) {
        // From scratch: it runs again once a gate-failed call's representative has its anatomy.
        self.pair.clear();
        self.reciprocal.clear();
        for (pk, verdicts) in pass {
            let votes: Vec<(JunctionOrder, bool)> = verdicts
                .iter()
                .enumerate()
                .map(|(ji, &p)| (self.junction_order(*pk, ji), p))
                .collect();
            match pair_order(&votes) {
                Some(PairOrder::FivePrime(o)) => {
                    self.pair.insert(*pk, o);
                }
                Some(PairOrder::Reciprocal) => {
                    self.reciprocal.insert(*pk);
                }
                None => {}
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn pseudo(n: usize, mut seed: u64) -> Vec<u8> {
        (0..n)
            .map(|_| {
                seed = seed
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                b"ACGT"[((seed >> 33) % 4) as usize]
            })
            .collect()
    }

    fn other(b: u8) -> u8 {
        match b {
            b'A' => b'C',
            b'C' => b'G',
            b'G' => b'T',
            _ => b'A',
        }
    }

    /// Two genes on one reference contig, every gene k-mer indexed at its own position:
    /// gene A = [200, 1000), gene B = [1800, 2600).
    fn two_gene_fixture(
        dir: &Path,
        reference: &[u8],
        k: usize,
    ) -> (FusionIndex, GeneKmerPositions, RefBases) {
        two_gene_fixture_with(dir, reference, k, [(200, 1000), (1800, 2600)], &|_| true)
    }

    /// [`two_gene_fixture`] with the genes' reference ranges given (gene 0 first), indexing only
    /// the k-mers whose 0-based reference start `indexed` keeps: an index gap is a range it drops,
    /// as a build drops k-mers it finds non-unique.
    fn two_gene_fixture_with(
        dir: &Path,
        reference: &[u8],
        k: usize,
        genes: [(usize, usize); 2],
        indexed: &dyn Fn(usize) -> bool,
    ) -> (FusionIndex, GeneKmerPositions, RefBases) {
        let mut kmer_to_gene = HashMap::new();
        let mut map = HashMap::new();
        for (g, (lo, hi)) in genes.into_iter().enumerate() {
            for (h, pos, fwd) in crate::kmer::kmer_iter_stranded(&reference[lo..hi], k) {
                if !indexed(lo + pos) {
                    continue;
                }
                kmer_to_gene.insert(h, g as u32);
                map.insert(h, (0u16, (lo + pos) as u32, fwd));
            }
        }
        let index = FusionIndex {
            kmer_to_gene,
            gene_names: vec!["GENEA".into(), "GENEB".into()],
            gene_chroms: vec!["chr1".into(), "chr1".into()],
            gene_strands: vec!['+', '+'],
            gene_tx_start: vec![genes[0].0 as i64, genes[1].0 as i64],
            gene_tx_end: vec![genes[0].1 as i64, genes[1].1 as i64],
            has_strand: true,
            unique_kmers: None,
            gene_unique_total: None,
            multi_copy_kmers: None,
        };
        let fa = dir.join("ref.fa");
        let mut body = b">chr1\n".to_vec();
        for chunk in reference.chunks(60) {
            body.extend_from_slice(chunk);
            body.push(b'\n');
        }
        std::fs::write(&fa, body).unwrap();
        std::fs::write(
            dir.join("ref.fa.fai"),
            format!("chr1\t{}\t6\t60\t61\n", reference.len()),
        )
        .unwrap();
        let mut refb = RefBases::open(&fa).unwrap();
        assert_eq!(refb.contig_id("chr1"), 0);
        (index, GeneKmerPositions::from_map(map), refb)
    }

    /// The junction interval comes from the two walls in contig coordinates, not from the k-mer
    /// labels: a clean junction is the two bases either side of the break; microhomology puts
    /// its shared bases between them; and a germline SNV a few bases from the junction on
    /// either side leaves the interval where it is, although an SNV on the gene-B side moves
    /// the first gene-B-labelled k-mer (`junction_pos`, the TSV's `junction_offset`) past it.
    ///
    /// The walls themselves (audit 6, C6-005), 1-based: gene A = `reference[700..800]` ends at
    /// 800, gene B = `reference[2000..]` starts at 2001. A 1-bp indel with at least four gene
    /// bases between it and the junction is the gene continuing (an indel shift the partner's
    /// sequence beyond the junction must not veto), so the walls are the true ones. A
    /// substitution within four bases of the junction is a stretch neither reference spells
    /// (one mismatch is outweighed only by four matches after it; a variant and untemplated
    /// bases spell the same contig): the walls stay at its edges and the interval spans it,
    /// with the true junction inside. Sequence the partner spells exactly and the gene only
    /// with mismatches is the partner's: exact shared bases stay microhomology (both walls).
    /// The geometry of `contig` against `reference` (gene A = `reference[200..1000)`, gene B =
    /// `reference[1800..2600)`), its junction at the first gene-B k-mer.
    fn geometry_of_contig(reference: &[u8], contig: &[u8], k: usize) -> ContigGeometry {
        let dir = tempfile::tempdir().unwrap();
        let (index, pos, mut refb) = two_gene_fixture(dir.path(), reference, k);
        let jp = labels_of(contig, k, &index)
            .iter()
            .position(|&g| g == crate::fusion_assembly::KmerGene::B)
            .unwrap();
        let g = contig_geometry(contig, jp, (0, 1), k, &index, &pos, &mut refb);
        refb.take_error().unwrap();
        g
    }

    /// Each wall's UNCERTAINTY REGION (`kmer_wall::WallRegions`, CRIT-2): the candidate positions
    /// of gene A's last base and gene B's first, within a factor of 100 of the best by the walks'
    /// own change-point likelihoods, read with the walls (which do not move). Contig offsets; the
    /// break between 99 and 100 (gene A = `reference[700..800]`, gene B = `reference[2000..]`).
    /// - A clean wall: one position. The bases of a gene's last run k-mer are its own (an indexed
    ///   k-mer spelled exactly), and the two-reference cut puts each wall's next base with the
    ///   partner, which spells it.
    /// - Microhomology (gene B starting with the four bases gene A continues with): the shared
    ///   bases, for both walls, beside each gene's own last base (A: 99..=103, B: 100..=104).
    /// - Two germline SNVs in gene B, its 4th and 8th bases: gene B with the variants from its
    ///   first base, or gene B from its 9th with the bases before it inserted, are within the
    ///   support interval of each other (gene B's walk scores them 0.4 nats apart), so gene B's
    ///   region is the whole stretch 100..=108, though its wall is at 108. Gene A's stays 99.
    /// - A long genuine insert (40 bases neither gene spells, 100..=139): each wall's region is
    ///   narrow and at its own wall, however wide the stretch between them. Gene A's: 99..=100
    ///   (one mismatch costs 4.32 nats, inside the 4.61 of ln(100), so the insert's first base
    ///   could still be gene A's with an error). Gene B's: 138..=141 (the same for the insert's
    ///   last two bases, one of them matching gene B's upstream by chance; and gene A's reference
    ///   spells gene B's first base by chance, a one-base tie of the cut).
    #[test]
    fn each_wall_carries_its_uncertainty_region() {
        let k = 23;
        let regions = |reference: &[u8], contig: &[u8]| {
            let g = geometry_of_contig(reference, contig, k);
            (
                g.junction_interval,
                g.wall_regions.map(|r| (r.a_last, r.b_first)),
            )
        };
        let mut reference = pseudo(3000, 41);
        reference[800] = other(reference[2000]);
        reference[1999] = other(reference[799]);
        let clean: Vec<u8> = [&reference[700..800], &reference[2000..2100]].concat();
        assert_eq!(
            regions(&reference, &clean),
            (Some((99, 100)), Some(((99, 99), (100, 100)))),
            "a clean wall: one position each"
        );
        let mut mh = reference.clone();
        mh[2000..2004].copy_from_slice(&reference[800..804]);
        mh[2004] = other(reference[804]);
        let contig: Vec<u8> = [&mh[700..800], &mh[2000..2100]].concat();
        assert_eq!(
            regions(&mh, &contig),
            (Some((99, 104)), Some(((99, 103), (100, 104)))),
            "microhomology: the shared bases 100..=103"
        );
        let mut cluster = clean.clone();
        for at in [103usize, 107] {
            cluster[at] = *b"ACGT"
                .iter()
                .find(|&&b| b != cluster[at] && b != reference[700 + at])
                .unwrap();
        }
        assert_eq!(
            regions(&reference, &cluster),
            (Some((99, 108)), Some(((99, 99), (100, 108)))),
            "a 2-SNV cluster: gene B's region spans the stretch"
        );
        let mut ins = pseudo(40, 97);
        ins[0] = other(reference[800]);
        ins[39] = other(reference[1999]);
        let contig: Vec<u8> = [&reference[700..800], &ins[..], &reference[2000..2100]].concat();
        assert_eq!(
            regions(&reference, &contig),
            (Some((99, 140)), Some(((99, 100), (138, 141)))),
            "a long insert: narrow regions at both walls"
        );
    }

    #[test]
    fn the_junction_interval_is_read_off_the_walls() {
        let k = 23;
        let geom = |reference: &[u8], contig: &[u8]| {
            let (jp, g) = geometry_of(reference, contig, k);
            (jp, g.junction_interval, g.junction_overlap)
        };
        let walls = |reference: &[u8], contig: &[u8]| {
            let (_, g) = geometry_of(reference, contig, k);
            (g.wall_a, g.wall_b, g.junction_interval, g.junction_overlap)
        };
        fn geometry_of(reference: &[u8], contig: &[u8], k: usize) -> (usize, ContigGeometry) {
            let dir = tempfile::tempdir().unwrap();
            let (index, pos, mut refb) = two_gene_fixture(dir.path(), reference, k);
            let labels: Vec<crate::fusion_assembly::KmerGene> = (0..=contig.len() - k)
                .map(|i| {
                    match crate::kmer::kmer_iter(&contig[i..i + k], k)
                        .next()
                        .and_then(|(h, _)| index.kmer_to_gene.get(&h).copied())
                    {
                        Some(0) => crate::fusion_assembly::KmerGene::A,
                        Some(1) => crate::fusion_assembly::KmerGene::B,
                        _ => crate::fusion_assembly::KmerGene::Neither,
                    }
                })
                .collect();
            let jp = labels
                .iter()
                .position(|&g| g == crate::fusion_assembly::KmerGene::B)
                .unwrap();
            let g = contig_geometry(contig, jp, (0, 1), k, &index, &pos, &mut refb);
            refb.take_error().unwrap();
            // Every contig here is a true junction, whatever lies next to it (audit 6, C6-014).
            assert_eq!(g.one_locus, Some(false), "a junction: {g:?}");
            (jp, g)
        }
        let mut reference = pseudo(3000, 41);
        // The bases either side of the break disagree with the other gene's continuation, so
        // no chance microhomology widens the clean case.
        reference[800] = other(reference[2000]);
        reference[1999] = other(reference[799]);
        let clean: Vec<u8> = [&reference[700..800], &reference[2000..2100]].concat();
        assert_eq!(geom(&reference, &clean), (100, Some((99, 100)), Some(0)));
        assert_eq!(
            walls(&reference, &clean),
            (Some(800), Some(2001), Some((99, 100)), Some(0))
        );

        // Microhomology: gene B's reference starts with the four bases gene A would have
        // continued with, so either gene may own them and a crossing window covers all four.
        let mut mh = reference.clone();
        mh[2000..2004].copy_from_slice(&reference[800..804]);
        mh[2004] = other(reference[804]);
        let contig: Vec<u8> = [&mh[700..800], &mh[2000..2100]].concat();
        let g = geom(&mh, &contig);
        assert_eq!(
            (g.1, g.2),
            (Some((99, 104)), Some(4)),
            "four bases both genes spell"
        );
        assert_eq!(
            walls(&mh, &contig),
            (Some(804), Some(2001), Some((99, 104)), Some(4)),
            "both walls claim the shared bases: the interval widens, no point moves"
        );

        // Eight inserted bases neither gene spells: the walls cross, so the interval covers
        // them with one base beyond each, and the overlap counts them negative.
        let mut ins = pseudo(8, 97);
        ins[0] = other(reference[800]);
        ins[7] = other(reference[1999]);
        let contig: Vec<u8> = [&reference[700..800], &ins[..], &reference[2000..2100]].concat();
        let g = geom(&reference, &contig);
        assert_eq!(
            (g.1, g.2),
            (Some((99, 108)), Some(-8)),
            "eight bases neither spells"
        );
        assert_eq!(
            walls(&reference, &contig),
            (Some(800), Some(2001), Some((99, 108)), Some(-8)),
            "untemplated bases: each wall at its gene's last spelled base"
        );

        // A germline SNV 5 to 22 bases from the break, on the gene A side (`d` bases before
        // it) or the gene B side (its `d`-th base).
        for d in 5..=22usize {
            for at in [100 - d, 100 + d - 1] {
                let mut snv = clean.clone();
                snv[at] = other(snv[at]);
                let (jp, iv, ov) = geom(&reference, &snv);
                assert_eq!(iv, Some((99, 100)), "SNV at contig offset {at}");
                assert_eq!(ov, Some(0), "SNV at contig offset {at}");
                if at >= 100 {
                    assert_eq!(jp, at + 1, "the first gene-B k-mer moves past the SNV");
                }
                assert_eq!(
                    walls(&reference, &snv),
                    (Some(800), Some(2001), Some((99, 100)), Some(0)),
                    "the walls cross the SNV at contig offset {at}"
                );
            }
        }

        // A base other than `orig` that also differs from `avoid` (so neither gene's
        // reference explains it by chance).
        let sub =
            |orig: u8, avoid: u8| *b"ACGT".iter().find(|&&b| b != orig && b != avoid).unwrap();
        // A substitution 1 to 4 bases from the junction: the bases from it to the junction are
        // spelled by neither reference as the model reads them (a variant there and an
        // untemplated insertion of that length are the same contig), so each wall stays at its
        // gene's last spelled base and the interval spans the stretch, the true junction
        // (offsets 99 | 100) inside it.
        for d in 1..=4usize {
            let at = 100 - d; // gene A side: its d-th base before the junction
            let mut snv = clean.clone();
            snv[at] = sub(snv[at], reference[1900 + at]);
            assert_eq!(
                walls(&reference, &snv),
                (
                    Some(800 - d as i64),
                    Some(2001),
                    Some((99 - d, 100)),
                    Some(-(d as i64))
                ),
                "gene-A-side substitution {d} bases before the junction"
            );
            let at = 99 + d; // gene B side: its d-th base
            let mut snv = clean.clone();
            snv[at] = sub(snv[at], reference[700 + at]);
            assert_eq!(
                walls(&reference, &snv),
                (
                    Some(800),
                    Some(2001 + d as i64),
                    Some((99, 100 + d)),
                    Some(-(d as i64))
                ),
                "gene-B-side substitution, its base {d}"
            );
        }

        // A substitution five bases before the junction with one base of chance microhomology
        // at it (gene B's reference before its first base spells gene A's last): the four gene
        // A bases after the substitution, the shared one included, carry gene A across it, as
        // they do with no partner. Gene B's reference spells nothing else there. The shared base
        // is the partner's too, but it is still gene A's evidence: both walls claim it.
        let mut sh = reference.clone();
        sh[1999] = reference[799];
        for p in 1995..1999 {
            sh[p] = sub(sh[p], reference[p - 1200]);
        }
        let mut snv = [&sh[700..800], &sh[2000..2100]].concat();
        snv[95] = sub(snv[95], sh[1995]);
        assert_eq!(
            walls(&sh, &snv),
            (Some(800), Some(2000), Some((98, 100)), Some(1)),
            "a substitution five bases out is crossed though the base next to the junction is shared"
        );

        // A 1-bp deletion or insertion with `d - 1` gene bases between it and the junction. Its
        // shifted diagonal explains the gene bases up to the partner's first base, and the
        // partner explains what follows: the gene continues, both walls are the true ones and
        // the junction is clean. Today's walk asked the shifted diagonal to explain 80% of the
        // next 20 bases, partner sequence included, which it cannot near a junction, and
        // stopped at the indel. Bases next to each indel are made to differ, so no homopolymer
        // moves it.
        let mut refi = reference.clone();
        for p in (780..800).chain(2000..2020) {
            if refi[p] == refi[p + 1] {
                refi[p + 1] = sub(refi[p + 1], refi[p + 2]);
            }
        }
        // Sequences neither homopolymer nor repeat at the junction ends, as `reference`.
        refi[800] = other(refi[2000]);
        refi[1999] = other(refi[799]);
        for d in 5..=15usize {
            // Gene A side: delete reference[800 - d]; d - 1 gene A bases follow it.
            let contig: Vec<u8> =
                [&refi[700..800 - d], &refi[801 - d..800], &refi[2000..2100]].concat();
            assert_eq!(
                walls(&refi, &contig),
                (Some(800), Some(2001), Some((98, 99)), Some(0)),
                "1-bp deletion {d} bases before the junction"
            );
            // Gene B side: delete its d-th base, reference[2000 + d - 1].
            let contig: Vec<u8> = [
                &refi[700..800],
                &refi[2000..2000 + d - 1],
                &refi[2000 + d..2100],
            ]
            .concat();
            assert_eq!(
                walls(&refi, &contig),
                (Some(800), Some(2001), Some((99, 100)), Some(0)),
                "1-bp deletion of gene B's base {d}"
            );
        }
        for d in 6..=15usize {
            // Gene A side: one base inserted before the last d - 1 gene A bases, differing
            // from the gene base at its place and the one before.
            let x = 800 - (d - 1);
            let ins = sub(refi[x], refi[x - 1]);
            let contig: Vec<u8> =
                [&refi[700..x], &[ins][..], &refi[x..800], &refi[2000..2100]].concat();
            assert_eq!(
                walls(&refi, &contig),
                (Some(800), Some(2001), Some((100, 101)), Some(0)),
                "1-bp insertion {d} bases before the junction"
            );
            // Gene B side: inserted after its first d - 1 bases.
            let y = 2000 + d - 1;
            let ins = sub(refi[y - 1], refi[y]);
            let contig: Vec<u8> =
                [&refi[700..800], &refi[2000..y], &[ins][..], &refi[y..2100]].concat();
            assert_eq!(
                walls(&refi, &contig),
                (Some(800), Some(2001), Some((99, 100)), Some(0)),
                "1-bp insertion with {} gene B bases before it",
                d - 1
            );
        }

        // Partner homology (the F-022 case at a contig): gene B's first 30 bases are gene A's
        // continuation with every sixth base changed (83% identical). Gene A's reference alone
        // keeps scoring there (five matches outweigh a mismatch), so a one-reference wall walks
        // 30 bases into gene B; gene B's reference spells them exactly, so they are B's. Only
        // the first five, which both spell exactly, are microhomology.
        let mut ph = reference.clone();
        for i in 0..30 {
            let b = reference[800 + i];
            ph[2000 + i] = if (i + 1) % 6 == 0 { other(b) } else { b };
        }
        let contig: Vec<u8> = [&ph[700..800], &ph[2000..2100]].concat();
        assert_eq!(
            walls(&ph, &contig),
            (Some(805), Some(2001), Some((99, 105)), Some(5)),
            "an 83%-identical partner stretch is the partner's; its exact head is microhomology"
        );
    }

    /// C6-024. A balanced translocation with a stretch D of gene B on both derivatives: der1 =
    /// A up to 800, then B from 2000; der2 = B up to 2000 + D, then A from 800. The `A::B::A'`
    /// contig the assembler walks through D (A, D, A') has der1's join as its junction and der2's
    /// as a further boundary, whose walls are exactly those of a standalone contig of der2's join
    /// as the assembler stores it (gene A first: reverse complemented), sides included: gene A's
    /// first base 801 with A's bases above it, gene B's last base 2000 + D with B's below.
    #[test]
    fn a_further_boundary_has_the_walls_of_a_contig_of_that_join_alone() {
        use crate::fusion_assembly::KmerGene;
        let k = 23;
        let d = 60;
        let mut reference = pseudo(3000, 43);
        // No chance microhomology at either join.
        reference[800] = other(reference[2000]);
        reference[1999] = other(reference[799]);
        reference[2000 + d] = other(reference[800]);
        reference[799] = other(reference[2000 + d - 1]);
        let dir = tempfile::tempdir().unwrap();
        let (index, pos, mut refb) = two_gene_fixture(dir.path(), &reference, k);
        let fusion_contig = |seq: Vec<u8>| {
            let kmer_genes: Vec<KmerGene> = (0..=seq.len() - k)
                .map(|i| {
                    match crate::kmer::kmer_iter(&seq[i..i + k], k)
                        .next()
                        .and_then(|(h, _)| index.kmer_to_gene.get(&h).copied())
                    {
                        Some(0) => KmerGene::A,
                        Some(1) => KmerGene::B,
                        _ => KmerGene::Neither,
                    }
                })
                .collect();
            let junction_pos = kmer_genes.iter().position(|&g| g == KmerGene::B);
            FusionContig {
                seq,
                min_coverage: 2,
                kmer_genes,
                junction_pos,
                core_len: None,
                twin_of: None,
                assembly_id: None,
            }
        };
        let aba = fusion_contig(
            [
                &reference[700..800],
                &reference[2000..2000 + d],
                &reference[800..900],
            ]
            .concat(),
        );
        let der2 = fusion_contig(super::super::reads::revcomp(
            &[&reference[2000 + d - 100..2000 + d], &reference[800..900]].concat(),
        ));
        assert_eq!(aba.junction_pos, Some(100));
        let own = contig_geometry(&aba.seq, 100, (0, 1), k, &index, &pos, &mut refb);
        let alone = contig_geometry(
            &der2.seq,
            der2.junction_pos.unwrap(),
            (0, 1),
            k,
            &index,
            &pos,
            &mut refb,
        );
        let further = further_boundaries(&aba, (0, 1), k, &index, &pos, &mut refb);
        refb.take_error().unwrap();
        // The contig's own junction is der1's, read as before.
        assert_eq!(
            (own.wall_a, own.fwd_a, own.wall_b, own.fwd_b),
            (Some(800), Some(true), Some(2001), Some(true))
        );
        assert_eq!(further.len(), 1, "{further:?}");
        let f = further[0];
        assert_eq!((f.pos, f.left_is_a), (100 + d, false));
        assert_eq!(f.walls, alone.walls());
        assert_eq!(
            (f.walls.a, f.walls.fwd_a, f.walls.b, f.walls.fwd_b),
            (Some(801), Some(false), Some(2000 + d as i64), Some(false))
        );
        // Its junction interval, read on the reverse complement, is given back in offsets of the
        // contig as stored: the bases either side of the second join, what a molecule must
        // cover to span it (C6-113).
        assert_eq!(f.interval, Some((99 + d, 100 + d)));
        // A contig with one transition has none.
        assert!(further_boundaries(&der2, (0, 1), k, &index, &pos, &mut refb).is_empty());
    }

    /// Audit 7 C7-108: both further-boundary arms. An `A::B::A::B` contig (A to 800, B 2000-2060,
    /// A 800-860, B from 2060) has its junction at the first A->B join and two further
    /// boundaries: a B->A (read on the reverse complement, its block ranges flipped) and an A->B
    /// (read as stored). Each has exactly the walls of a contig of that join alone.
    #[test]
    fn both_further_boundary_arms_have_the_walls_of_their_join_alone() {
        use crate::fusion_assembly::KmerGene;
        let k = 23;
        let mut reference = pseudo(3000, 47);
        // No chance microhomology at any join.
        reference[800] = other(reference[2000]);
        reference[1999] = other(reference[799]);
        reference[2060] = other(reference[800]);
        reference[799] = other(reference[2059]);
        reference[2060] = other(reference[860]);
        reference[859] = other(reference[2059]);
        let dir = tempfile::tempdir().unwrap();
        let (index, pos, mut refb) = two_gene_fixture(dir.path(), &reference, k);
        let fusion_contig = |seq: Vec<u8>| {
            let kmer_genes: Vec<KmerGene> = (0..=seq.len() - k)
                .map(|i| {
                    match crate::kmer::kmer_iter(&seq[i..i + k], k)
                        .next()
                        .and_then(|(h, _)| index.kmer_to_gene.get(&h).copied())
                    {
                        Some(0) => KmerGene::A,
                        Some(1) => KmerGene::B,
                        _ => KmerGene::Neither,
                    }
                })
                .collect();
            let junction_pos = kmer_genes.iter().position(|&g| g == KmerGene::B);
            FusionContig {
                seq,
                min_coverage: 2,
                kmer_genes,
                junction_pos,
                core_len: None,
                twin_of: None,
                assembly_id: None,
            }
        };
        let abab = fusion_contig(
            [
                &reference[700..800],
                &reference[2000..2060],
                &reference[800..860],
                &reference[2060..2160],
            ]
            .concat(),
        );
        // The joins alone, as the assembler stores a contig (gene A first).
        let ba = fusion_contig(super::super::reads::revcomp(
            &[&reference[2000..2060], &reference[800..860]].concat(),
        ));
        let ab = fusion_contig([&reference[800..860], &reference[2060..2160]].concat());
        let alone = |c: &FusionContig, refb: &mut RefBases| {
            contig_geometry(
                &c.seq,
                c.junction_pos.unwrap(),
                (0, 1),
                k,
                &index,
                &pos,
                refb,
            )
            .walls()
        };
        let (ba_walls, ab_walls) = (alone(&ba, &mut refb), alone(&ab, &mut refb));
        let further = further_boundaries(&abab, (0, 1), k, &index, &pos, &mut refb);
        refb.take_error().unwrap();
        assert_eq!(further.len(), 2, "{further:?}");
        let (f_ba, f_ab) = (further[0], further[1]);
        assert_eq!((f_ba.pos, f_ba.left_is_a), (160, false), "{further:?}");
        assert_eq!((f_ab.pos, f_ab.left_is_a), (220, true), "{further:?}");
        assert_eq!(f_ba.walls, ba_walls, "the B->A arm");
        assert_eq!(f_ab.walls, ab_walls, "the A->B arm");
        // Both arms place both walls: the right block of each gene was read.
        for f in [f_ba, f_ab] {
            assert!(f.walls.a.is_some() && f.walls.b.is_some(), "{f:?}");
        }
    }

    /// The crossing rule: a window must hold a base the right-hand side does not spell and one
    /// the left-hand side does not spell; when the walls cross, one base beyond each.
    #[test]
    fn crossing_interval_covers_both_walls() {
        assert_eq!(crossing_interval(99, 100), (99, 100));
        assert_eq!(crossing_interval(99, 104), (99, 104));
        assert_eq!(crossing_interval(99, 97), (96, 100));
        assert_eq!(crossing_interval(0, 0), (0, 1));
    }

    /// Both runs in sense: A is 5'. Both antisense (the reverse complement was assembled): B is.
    /// One of each: the transcripts meet head to head or tail to tail, and nothing is named.
    /// One run not placed: nothing is named either (audit 7, D4-1). One gene's sense cannot tell
    /// a sense join (the other gene in sense too) from a head-to-head one (the other antisense);
    /// that is exactly what the unplaced run would have said.
    #[test]
    fn the_five_prime_partner_follows_the_sense_of_both_runs() {
        assert_eq!(five_prime_from_sense(Some(true), Some(true)), Some(true));
        assert_eq!(five_prime_from_sense(Some(false), Some(false)), Some(false));
        assert_eq!(five_prime_from_sense(Some(true), Some(false)), None);
        assert_eq!(five_prime_from_sense(Some(false), Some(true)), None);
        assert_eq!(five_prime_from_sense(Some(true), None), None);
        assert_eq!(five_prime_from_sense(Some(false), None), None);
        assert_eq!(five_prime_from_sense(None, Some(true)), None);
        assert_eq!(five_prime_from_sense(None, Some(false)), None);
        assert_eq!(five_prime_from_sense(None, None), None);
    }

    /// Sense is the run's reference strand read against the gene's: a '-' gene is in sense when
    /// the contig spells the reverse strand.
    #[test]
    fn sense_reads_the_strand_against_the_gene() {
        assert_eq!(sense(Some(true), '+'), Some(true));
        assert_eq!(sense(Some(false), '+'), Some(false));
        assert_eq!(sense(Some(false), '-'), Some(true));
        assert_eq!(sense(Some(true), '-'), Some(false));
        assert_eq!(sense(Some(true), '.'), None);
        assert_eq!(sense(None, '+'), None);
    }

    /// The one-reference rule (a gene's run not placed): a gene's reference continuing across the
    /// junction is one locus, two walls are a junction, and a change point too near the end
    /// decides nothing.
    #[test]
    fn one_locus_needs_a_continuing_reference_and_a_junction_needs_two_walls() {
        let w = End::Wall(kmer_wall::WallObs {
            contig: 0,
            right: true,
            g: 100,
        });
        assert_eq!(one_locus_from(Some(End::Continues), Some(w)), Some(true));
        assert_eq!(one_locus_from(Some(w), Some(End::Continues)), Some(true));
        assert_eq!(one_locus_from(Some(w), Some(w)), Some(false));
        assert_eq!(one_locus_from(Some(w), Some(End::Short)), None);
        assert_eq!(one_locus_from(None, Some(w)), None);
        assert_eq!(one_locus_from(None, None), None);
    }

    /// One locus is EITHER rule (SPAN-1 of the C6-014 review): a gene's walk toward the junction
    /// running to the contig's end says one locus whatever the two-reference comparison says; a
    /// junction needs the comparison's junction and no walk running to the end. Without the
    /// comparison (a run not placed), the one-reference rule alone.
    #[test]
    fn one_locus_is_either_the_continuing_reference_or_the_comparison() {
        let w = Some(End::Wall(kmer_wall::WallObs {
            contig: 0,
            right: true,
            g: 100,
        }));
        let ends = [Some(End::Continues), w, Some(End::Short), None];
        for a in ends {
            for b in ends {
                let continues = a == Some(End::Continues) || b == Some(End::Continues);
                for comparison in [Some(true), Some(false)] {
                    assert_eq!(
                        one_locus_either(comparison, a, b),
                        Some(continues || comparison == Some(true)),
                        "{a:?} {b:?} {comparison:?}"
                    );
                }
                assert_eq!(one_locus_either(None, a, b), one_locus_from(a, b));
            }
        }
        // So `Some(false)` never stands beside a walk that runs to the contig's end.
        assert_eq!(
            one_locus_either(Some(false), Some(End::Continues), w),
            Some(true)
        );
        assert_eq!(
            one_locus_either(Some(false), w, Some(End::Continues)),
            Some(true)
        );
        assert_eq!(one_locus_either(Some(false), w, w), Some(false));
    }

    /// `contig`'s facts at its A->B transition: the first gene-B k-mer after the first gene-A
    /// one (a B..A..B contig's second transition), labels read off `two_gene_fixture`'s index.
    fn geometry_at_transition(reference: &[u8], contig: &[u8], k: usize) -> ContigGeometry {
        rules_at_transition(reference, contig, k).0
    }

    /// [`geometry_at_transition`], with the one-locus rule's two inputs read on their own: the
    /// two-reference comparison (`kmer_wall::one_locus`) and whether either gene's walk toward
    /// the junction runs to the contig's end (v0.1.25's sufficient condition).
    fn rules_at_transition(
        reference: &[u8],
        contig: &[u8],
        k: usize,
    ) -> (ContigGeometry, Option<bool>, bool) {
        let dir = tempfile::tempdir().unwrap();
        let (index, pos, mut refb) = two_gene_fixture(dir.path(), reference, k);
        let gene = |i: usize| {
            crate::kmer::kmer_iter(&contig[i..i + k], k)
                .next()
                .and_then(|(h, _)| index.kmer_to_gene.get(&h).copied())
        };
        let n = contig.len() - k + 1;
        let first_a = (0..n)
            .find(|&i| gene(i) == Some(0))
            .expect("a gene-A k-mer");
        let jp = (first_a..n)
            .find(|&i| gene(i) == Some(1))
            .expect("a gene-B k-mer after it");
        let g = contig_geometry(contig, jp, (0, 1), k, &index, &pos, &mut refb);
        let a = kmer_wall::read_ends_within(contig, 0, k, &index, &pos, &mut refb, 0..jp);
        let b = kmer_wall::read_ends_within(contig, 1, k, &index, &pos, &mut refb, jp..usize::MAX);
        let comparison = kmer_wall::one_locus(contig, k, &a, &b, &mut refb);
        let continues = a.right == Some(End::Continues) || b.left == Some(End::Continues);
        refb.take_error().unwrap();
        (g, comparison, continues)
    }

    /// One locus is decided by the two references over the junction region, not by whether a
    /// gene's reference spells the contig to its last base (audit 6, C6-014).
    ///
    /// (a) A paralog contig, no fusion: gene B's reference holds a 60-base stretch that is gene
    /// A's sequence but for three paralogous sequence variants (PSVs), and the sample's B locus
    /// carries gene A's alleles there, so the contig spells a run of gene A k-mers inside gene
    /// B. Gene B's reference spells the whole contig with three mismatches; gene A's spells only
    /// the stretch. It is one locus however its decisive end reads: plain, with one base at the
    /// end that is not the reference's (a sequencing error), or with 15 bases there that are not
    /// (adapter read-through). The same with the genes' roles swapped (a gene-B stretch inside
    /// gene A, its decisive end the contig's last base).
    ///
    /// (b) A true fusion whose partner is a close paralog of the 5' gene's continuation: gene
    /// A's reference keeps spelling the partner's bases with a mismatch every few bases, and
    /// gene B's spells them exactly. 30 partner bases 76.7% identical (the last a match), and
    /// 100 bases 90% identical. And the mirror, 30 bases of gene A that are 76.7% identical to
    /// gene B's sequence before its first base. The two-reference comparison reads each as a
    /// junction; but the gene's walk toward the junction runs to the contig's end, and that
    /// says one locus too (`one_locus_either`, SPAN-1 of the C6-014 review). Known limitation:
    /// a fusion to a close paralog is called one locus (`nobreakpoint`); see
    /// docs/FUSION_FILTER.md, "Known limitation". These asserted a junction from f5395e9 until
    /// the rule became either-or; flipped, not dropped, so the trade-off stays pinned.
    #[test]
    fn one_locus_is_the_two_reference_comparison_not_the_last_base() {
        let k = 23;
        let mut reference = pseudo(3000, 59);
        // No chance microhomology at the fusion junctions below.
        reference[800] = other(reference[2000]);
        reference[1999] = other(reference[799]);

        // (a) Gene B's [2100, 2160) is gene A's [500, 560) with PSVs at 15, 30 and 45.
        let mut para = reference.clone();
        para[2100..2160].copy_from_slice(&reference[500..560]);
        for p in [15, 30, 45] {
            para[2100 + p] = other(para[2100 + p]);
        }
        // The sample's gene B locus, gene A's alleles at the PSVs.
        let sample: Vec<u8> = [&para[2000..2100], &para[500..560], &para[2160..2260]].concat();
        assert_eq!(
            geometry_at_transition(&para, &sample, k).one_locus,
            Some(true),
            "plain paralog contig"
        );
        // Its A->B transition is at the stretch's right end, so gene B's walk toward it runs
        // to the contig's start: that is the decisive end.
        let mut err = sample.clone();
        err[0] = other(err[0]);
        assert_eq!(
            geometry_at_transition(&para, &err, k).one_locus,
            Some(true),
            "paralog contig, one non-reference base at the decisive end"
        );
        let mut adapter = sample.clone();
        for (i, b) in adapter.iter_mut().take(15).enumerate() {
            *b = other(other(para[2000 + i]));
        }
        assert_eq!(
            geometry_at_transition(&para, &adapter, k).one_locus,
            Some(true),
            "paralog contig, 15 non-reference bases at the decisive end"
        );
        // Roles swapped: gene A's [600, 660) is gene B's [2300, 2360) with PSVs; the contig is
        // gene A's locus with gene B's alleles, its A->B transition at the stretch's left end,
        // so gene A's walk toward it runs to the contig's last base.
        let mut para2 = reference.clone();
        para2[600..660].copy_from_slice(&reference[2300..2360]);
        for p in [15, 30, 45] {
            para2[600 + p] = other(para2[600 + p]);
        }
        let mut sample2: Vec<u8> =
            [&para2[500..600], &para2[2300..2360], &para2[660..760]].concat();
        assert_eq!(
            geometry_at_transition(&para2, &sample2, k).one_locus,
            Some(true),
            "plain paralog contig, gene B's stretch in gene A"
        );
        let last = sample2.len() - 1;
        sample2[last] = other(sample2[last]);
        assert_eq!(
            geometry_at_transition(&para2, &sample2, k).one_locus,
            Some(true),
            "gene B's stretch in gene A, one non-reference base at the decisive end"
        );

        // (b) Gene B's first 30 bases are gene A's continuation with seven substitutions: one
        // at the junction and one every fourth base, the last five bases matching, so gene A's
        // walk scores a strict maximum at the contig's last base.
        let mut fus = reference.clone();
        for i in 0..30 {
            let b = reference[800 + i];
            fus[2000 + i] = if i % 4 == 0 && i <= 24 { other(b) } else { b };
        }
        // Known limitation (SPAN-1 trade-off): the comparison says junction, gene A's walk runs
        // to the contig's end, so the contig is called one locus.
        let contig: Vec<u8> = [&fus[700..800], &fus[2000..2030]].concat();
        let (g, comparison, continues) = rules_at_transition(&fus, &contig, k);
        assert_eq!(
            (g.one_locus, comparison, continues),
            (Some(true), Some(false), true),
            "a fusion to a 76.7%-identical partner, 30 partner bases"
        );
        let mut fus90 = reference.clone();
        for i in 0..100 {
            let b = reference[800 + i];
            fus90[2000 + i] = if i % 10 == 5 { other(b) } else { b };
        }
        // Known limitation, as above.
        let contig: Vec<u8> = [&fus90[700..800], &fus90[2000..2100]].concat();
        let (g, comparison, continues) = rules_at_transition(&fus90, &contig, k);
        assert_eq!(
            (g.one_locus, comparison, continues),
            (Some(true), Some(false), true),
            "a fusion to a 90%-identical partner, 100 partner bases"
        );
        // The mirror: gene A's last 30 bases are gene B's sequence before its first base with
        // seven substitutions, the first five bases (the contig's start) matching.
        let mut fus3 = reference.clone();
        for i in 0..30 {
            let b = reference[1970 + i];
            fus3[770 + i] = if (29 - i) % 4 == 0 && i >= 5 {
                other(b)
            } else {
                b
            };
        }
        // Known limitation, as above: here gene B's walk runs to the contig's start.
        let contig: Vec<u8> = [&fus3[770..800], &fus3[2000..2100]].concat();
        let (g, comparison, continues) = rules_at_transition(&fus3, &contig, k);
        assert_eq!(
            (g.one_locus, comparison, continues),
            (Some(true), Some(false), true),
            "a fusion whose 5' part is 76.7% identical to the partner's preceding sequence"
        );

        // A clean junction, and one with untemplated bases: a junction, as before.
        let clean: Vec<u8> = [&reference[700..800], &reference[2000..2100]].concat();
        assert_eq!(
            geometry_at_transition(&reference, &clean, k).one_locus,
            Some(false)
        );
        let mut ins = pseudo(8, 97);
        ins[0] = other(reference[800]);
        ins[7] = other(reference[1999]);
        let contig: Vec<u8> = [&reference[700..800], &ins[..], &reference[2000..2100]].concat();
        assert_eq!(
            geometry_at_transition(&reference, &contig, k).one_locus,
            Some(false)
        );
    }

    /// The paralog contigs of [`one_locus_is_the_two_reference_comparison_not_the_last_base`]
    /// (a), with the decisive side (gene B's side of the stretch, which gene B's walk toward the
    /// junction reads to the contig's start) cut to `flank` gene-B-only bases, after `shared`
    /// bases that both genes' references spell (a paralogous region around the stretch). `psvs`:
    /// where the sample's gene B locus carries gene A's allele; gene B's reference carries its
    /// own at 15, 30 and 45.
    fn short_flank_paralog(psvs: &[usize], shared: usize, flank: usize) -> (Vec<u8>, Vec<u8>) {
        let mut reference = pseudo(3000, 59);
        reference[800] = other(reference[2000]);
        reference[1999] = other(reference[799]);
        let mut para = reference.clone();
        // Gene B's [2100 - shared, 2160 + shared) is gene A's [500 - shared, 560 + shared).
        para[2100 - shared..2160 + shared].copy_from_slice(&reference[500 - shared..560 + shared]);
        for p in [15, 30, 45] {
            para[2100 + p] = other(para[2100 + p]);
        }
        let mut locus = para.clone();
        for &p in psvs {
            locus[2100 + p] = reference[500 + p];
        }
        let sample = locus[2100 - shared - flank..2260 + shared].to_vec();
        (para, sample)
    }

    /// SPAN-1 (audit 6 review of f5395e9): the two-reference comparison alone charges gene B's
    /// reading of a paralog contig 4 + 1 one-mismatch scores per gene-A-allele PSV, and earns
    /// it back only from bases gene B alone spells on the decisive side, so a paralog contig
    /// with a short gene-B-only flank there read `one_locus = no` and passed. Gene B's walk
    /// toward the junction still runs to the contig's start: v0.1.25's sufficient condition,
    /// which the rule keeps. Swept over the decisive flank, 0 to 30 gene-B-only bases: three
    /// PSVs; two; and three behind 30 bases both genes' references spell.
    #[test]
    fn a_paralog_contig_is_one_locus_whatever_its_decisive_flank() {
        let k = 23;
        for (psvs, shared) in [
            (&[15, 30, 45][..], 0),
            (&[30, 45][..], 0),
            (&[15, 30, 45][..], 30),
        ] {
            for flank in 0..=30 {
                let (para, sample) = short_flank_paralog(psvs, shared, flank);
                let g = geometry_at_transition(&para, &sample, k);
                assert_eq!(
                    g.one_locus,
                    Some(true),
                    "PSVs {psvs:?}, {shared} shared bases, {flank} gene-B-only bases: {g:?}"
                );
            }
        }
    }

    /// The pair takes the orientation its oriented PASS junctions share. Two PASS junctions
    /// naming opposite 5' partners (a balanced reciprocal translocation) are `Reciprocal` — both
    /// orientations observed — however unequal their support, and so is one junction whose contig
    /// carries both; junctions that do not pass are not counted either way.
    #[test]
    fn a_pair_is_oriented_when_its_pass_junctions_agree_and_reciprocal_when_they_name_both() {
        use JunctionOrder::{Both, FivePrime as F, Undetermined as U};
        assert_eq!(
            pair_order(&[(F(true), true)]),
            Some(PairOrder::FivePrime(true))
        );
        assert_eq!(
            pair_order(&[(F(false), true), (F(false), true), (U, true)]),
            Some(PairOrder::FivePrime(false))
        );
        assert_eq!(
            pair_order(&[(F(true), true), (F(false), true)]),
            Some(PairOrder::Reciprocal)
        );
        assert_eq!(pair_order(&[(Both, true)]), Some(PairOrder::Reciprocal));
        assert_eq!(
            pair_order(&[(F(true), true), (F(false), false)]),
            Some(PairOrder::FivePrime(true)),
            "a failing junction does not make the pair reciprocal"
        );
        assert_eq!(pair_order(&[(F(true), false)]), None, "nor orient it");
        assert_eq!(pair_order(&[(U, true)]), None);
        assert_eq!(pair_order(&[]), None);
    }

    /// Pairs are oriented from the verdicts, per junction in `JunctionCall` order; a junction's
    /// anatomy can make it name both orientations, or neither.
    #[test]
    fn orient_pairs_reads_each_junctions_orientation_and_verdict() {
        let mut o = Orientations::default();
        o.junction.insert(((0, 1), 0), true);
        o.junction.insert(((0, 1), 1), false);
        o.junction.insert(((2, 3), 0), false);
        let pass: HashMap<(u32, u32), Vec<bool>> =
            [((0, 1), vec![true, true]), ((2, 3), vec![true])].into();
        o.orient_pairs(&pass);
        assert_eq!(o.pair((0, 1)), None);
        assert!(o.is_reciprocal((0, 1)), "two derivatives: reciprocal");
        assert_eq!(o.pair((2, 3)), Some(false));
        assert!(!o.is_reciprocal((2, 3)));
        // One contig carrying both (a `reciprocal` anatomy) / possibly either (`undetermined`).
        let mut o3 = Orientations::default();
        o3.junction.insert(((0, 1), 0), true);
        o3.junction.insert(((2, 3), 0), true);
        o3.both.insert(((0, 1), 0));
        o3.neither.insert(((2, 3), 0));
        o3.orient_pairs(&[((0, 1), vec![true]), ((2, 3), vec![true])].into());
        assert!(o3.is_reciprocal((0, 1)));
        assert_eq!(o3.pair((2, 3)), None);
        assert!(!o3.is_reciprocal((2, 3)), "undetermined orients nothing");
        let mut o2 = Orientations::default();
        o2.junction.insert(((0, 1), 0), true);
        o2.junction.insert(((0, 1), 1), false);
        o2.orient_pairs(&[((0, 1), vec![true, false])].into());
        assert_eq!(o2.pair((0, 1)), Some(true));
    }

    /// Audit 7 C7-045: `apply_anatomy` is what turns a contig's anatomy into its junction's
    /// order. A `reciprocal` anatomy (no linking fragment, from a library that could have shown
    /// one) makes its junction name both orientations, so the pair is reciprocal; an
    /// `undetermined` one (no linking fragment, a library that could not have shown one) names
    /// neither, so the pair takes no order from it. With `apply_anatomy` emptied both junctions
    /// would read their transitions, and both pairs would be oriented.
    #[test]
    fn apply_anatomy_makes_a_reciprocal_contig_both_and_an_undetermined_one_neither() {
        use super::super::anatomy::{Anatomy, LinkReach, Segment};
        let seg = |q: (usize, usize), chrom: &str, r: (i64, i64), gi: u32| Segment {
            q_start: q.0,
            q_end: q.1,
            chrom: chrom.into(),
            r_start: r.0,
            r_end: r.1,
            forward: true,
            gene: format!("G{gi}"),
            gene_idx: gi,
            dist_to_tx: 0,
            strand: '+',
            host: None,
            indels: Vec::new(),
            copies: 1,
        };
        let aba = |library: usize| Anatomy {
            segments: vec![
                seg((0, 200), "chr1", (1000, 1200), 0),
                seg((200, 260), "chr2", (1000, 1060), 1),
                seg((260, 460), "chr1", (1200, 1400), 0),
            ],
            unplaced: vec![],
            complexity: vec![],
            linking: Some(0),
            linking_reach: Some(LinkReach {
                needed: 110,
                library: Some(library),
                crossing: 10,
            }),
            walled: vec![],
            join_ci: Vec::new(),
            k: 23,
        };
        let (rec, und) = (aba(300), aba(100));
        assert_eq!(
            (rec.verdict(), und.verdict()),
            ("reciprocal", "undetermined")
        );
        let mut o = Orientations::default();
        o.junction.insert(((0, 1), 0), true);
        o.junction.insert(((2, 3), 0), true);
        let anatomy: HashMap<((u32, u32), usize), Anatomy> =
            [(((0, 1), 0), rec), (((2, 3), 0), und)].into();
        o.apply_anatomy(&anatomy, &std::collections::HashSet::new());
        o.orient_pairs(&[((0, 1), vec![true]), ((2, 3), vec![true])].into());
        assert!(o.is_reciprocal((0, 1)));
        assert_eq!(o.pair((0, 1)), None);
        assert!(!o.is_reciprocal((2, 3)));
        assert_eq!(o.pair((2, 3)), None, "undetermined orients nothing");
    }

    // ── Spanning is covering the wall interval (audit 6, C6-113) ─────────────────────────────

    const PK: (u32, u32) = (0, 1);

    /// Gene labels of `seq`'s k-mers under `index` (gene 0 = A, gene 1 = B).
    fn labels_of<HS: std::hash::BuildHasher + Sync>(
        seq: &[u8],
        k: usize,
        index: &FusionIndex<HS>,
    ) -> Vec<crate::fusion_assembly::KmerGene> {
        use crate::fusion_assembly::KmerGene;
        (0..=seq.len() - k)
            .map(|i| {
                match crate::kmer::kmer_iter(&seq[i..i + k], k)
                    .next()
                    .and_then(|(h, _)| index.kmer_to_gene.get(&h).copied())
                {
                    Some(0) => KmerGene::A,
                    Some(1) => KmerGene::B,
                    _ => KmerGene::Neither,
                }
            })
            .collect()
    }

    /// `seq` as an assembled junction contig: labelled by `index`, its junction at the first
    /// gene-B k-mer, as the assembler places it.
    fn junction_contig<HS: std::hash::BuildHasher + Sync>(
        seq: &[u8],
        k: usize,
        index: &FusionIndex<HS>,
    ) -> FusionContig {
        let kmer_genes = labels_of(seq, k, index);
        let jp = kmer_genes
            .iter()
            .position(|&g| g == crate::fusion_assembly::KmerGene::B)
            .unwrap();
        FusionContig {
            seq: seq.to_vec(),
            min_coverage: 2,
            kmer_genes,
            junction_pos: Some(jp),
            core_len: None,
            twin_of: None,
            assembly_id: None,
        }
    }

    /// The contig's geometry, read as the caller reads it.
    fn geometry_for<HS: std::hash::BuildHasher + Sync>(
        contig: &FusionContig,
        k: usize,
        index: &FusionIndex<HS>,
        pos: &GeneKmerPositions,
        refb: &mut RefBases,
    ) -> Geometry {
        let g = contig_geometry(
            &contig.seq,
            contig.junction_pos.unwrap(),
            PK,
            k,
            index,
            pos,
            refb,
        );
        refb.take_error().unwrap();
        Geometry::with_contigs(&[((PK, 0), g)])
    }

    fn read(name: &str, seq: &[u8]) -> crate::fusion_report::ReadMeta {
        crate::fusion_report::ReadMeta {
            seq: seq.to_vec(),
            name: name.to_string(),
            xv: None,
            rx: None,
            mate: 1,
            chrom: "chr1".to_string(),
            pos: 0,
            mapq: 60,
            flag: 0,
            cigar: String::new(),
            mate_chrom: "*".to_string(),
            mate_pos: 0,
            tlen: 0,
            nm: None,
            sa: None,
            clip: Default::default(),
            fl: String::new(),
        }
    }

    /// The spanning molecules every counter finds on the one junction contig: the verdict's
    /// support (`contig_evidence_from`'s `n_span`), the second pass's pass-1 molecules
    /// (`pass1_molecules`) and the junction row (`build_junctions`, its names). One rule: the
    /// three must agree, so this asserts that before returning the names.
    fn spanning<HS: std::hash::BuildHasher + Sync>(
        contig: &FusionContig,
        geometry: &Geometry,
        reads: Vec<crate::fusion_report::ReadMeta>,
        k: usize,
        index: &FusionIndex<HS>,
    ) -> Vec<String> {
        let assembled = HashMap::from([(PK, vec![contig.clone()])]);
        let report_reads = HashMap::from([(PK, reads)]);
        let ev = super::super::measure::contig_evidence_from(
            &assembled,
            &report_reads,
            &HashSet::new(),
            k,
            None,
            None,
            0,
            index,
            "S1",
            &HashMap::new(),
            false,
            geometry,
            &mut Default::default(),
            crate::fusion_junctions::DEFAULT_STRADDLE_MAX_INSERT as i64,
        )
        .unwrap();
        let verdict = ev[&PK][0].n_span.unwrap();
        let pass1 = super::super::second_pass::pass1_molecules(
            &assembled,
            &report_reads,
            &[(PK, 0)],
            k,
            geometry,
            crate::fusion_junctions::DEFAULT_STRADDLE_MAX_INSERT as i64,
        )[&(PK, 0)]
            .len();
        let calls = super::super::assemble::build_junctions(
            &assembled,
            &report_reads,
            geometry,
            &ev,
            k,
            crate::fusion_junctions::DEFAULT_STRADDLE_MAX_INSERT as i64,
            &std::collections::HashMap::new(),
            None,
        );
        let mut names: Vec<String> = calls[&PK][0].spanning.iter().cloned().collect();
        names.sort();
        assert_eq!(
            (verdict, pass1),
            (names.len(), names.len()),
            "the verdict, the pass-1 molecules and the junction row count one set: {names:?}"
        );
        names
    }

    /// Gene A = `reference[700..800]`, gene B = `reference[2000..2100]`: the walls 800 | 2001,
    /// the junction between contig offsets 99 and 100. The bases either side of the break
    /// disagree with the other gene's continuation, so no chance microhomology widens it.
    fn junction_reference() -> Vec<u8> {
        let mut reference = pseudo(3000, 41);
        reference[800] = other(reference[2000]);
        reference[1999] = other(reference[799]);
        reference
    }

    /// Gene B's index lacks its first `GAP` k-mers past the break (a build drops k-mers it
    /// finds non-unique), so its first labelled k-mer, `junction_pos`, sits `GAP` bases inside
    /// gene B while the walls, read from sequence, are exact.
    const GAP: usize = 15;
    fn b_side_gap(p: usize) -> bool {
        !(2000..2000 + GAP).contains(&p)
    }

    /// The molecules on the gap contig, by name, with their matched footprints in contig offsets:
    /// two cross the real junction and end before the displaced `junction_pos` (115); one crosses
    /// both; one holds gene A only; one holds gene B only, starting between the real junction and
    /// the displaced one.
    fn gap_molecules() -> Vec<(&'static str, std::ops::Range<usize>)> {
        vec![
            ("cross_short_1", 40..110),
            ("cross_short_2", 45..108),
            ("cross_long", 60..140),
            ("a_only", 10..99),
            ("b_only", 101..190),
        ]
    }

    /// A molecule whose matched footprint crosses the real junction counts as spanning however
    /// far into gene B an index gap pushes the first gene-B-labelled k-mer, and one holding
    /// gene B's bases alone does not, though it crosses that displaced point (audit 6, C6-113).
    /// Before, spanning was crossing `junction_pos` (`lo < 115 < hi`): the two short crossers
    /// were lost and the gene-B-only molecule was counted.
    #[test]
    fn an_index_gap_does_not_move_what_spans() {
        let k = 23;
        let reference = junction_reference();
        let dir = tempfile::tempdir().unwrap();
        let (index, pos, mut refb) = two_gene_fixture_with(
            dir.path(),
            &reference,
            k,
            [(200, 1000), (1800, 2600)],
            &b_side_gap,
        );
        let seq: Vec<u8> = [&reference[700..800], &reference[2000..2100]].concat();
        let contig = junction_contig(&seq, k, &index);
        assert_eq!(contig.junction_pos, Some(100 + GAP), "displaced by the gap");
        let geometry = geometry_for(&contig, k, &index, &pos, &mut refb);
        assert_eq!(
            geometry.contig(PK, 0).junction_interval,
            Some((99, 100)),
            "the walls are exact"
        );
        let reads = gap_molecules()
            .into_iter()
            .map(|(n, r)| read(n, &seq[r]))
            .collect();
        assert_eq!(
            spanning(&contig, &geometry, reads, k, &index),
            vec!["cross_long", "cross_short_1", "cross_short_2"]
        );
    }

    /// The same junction with the genes' roles swapped (the contig stored gene-B-region first,
    /// the gap now on gene A's side of the junction, `junction_pos` at the real junction) spans
    /// the same molecules. Under the old point test the two orders disagreed: three molecules one
    /// way, two the other.
    #[test]
    fn spanning_does_not_depend_on_gene_order() {
        let k = 23;
        let reference = junction_reference();
        let fwd: Vec<u8> = [&reference[700..800], &reference[2000..2100]].concat();
        let count = |genes: [(usize, usize); 2], seq: &[u8], mols: &[(&str, Vec<u8>)]| {
            let dir = tempfile::tempdir().unwrap();
            let (index, pos, mut refb) =
                two_gene_fixture_with(dir.path(), &reference, k, genes, &b_side_gap);
            let contig = junction_contig(seq, k, &index);
            let geometry = geometry_for(&contig, k, &index, &pos, &mut refb);
            let reads: Vec<_> = mols.iter().map(|(n, s)| read(n, s)).collect();
            let old = crate::fusion_junctions::spanning_molecules(
                seq,
                crate::fusion_junctions::SpanTarget::at(contig.junction_pos.unwrap()),
                &reads,
                k,
                crate::fusion_junctions::DEFAULT_STRADDLE_MAX_INSERT as i64,
            )
            .len();
            (
                contig.junction_pos.unwrap(),
                geometry.contig(PK, 0).junction_interval,
                spanning(&contig, &geometry, reads, k, &index),
                old,
            )
        };
        let mols: Vec<(&str, Vec<u8>)> = gap_molecules()
            .into_iter()
            .map(|(n, r)| (n, fwd[r].to_vec()))
            .collect();
        let as_stored = count([(200, 1000), (1800, 2600)], &fwd, &mols);
        // Swapped: gene 0 is the region the contig's second half comes from, so the assembler
        // stores the reverse complement, that gene first; the reads are the same molecules.
        let rc = super::super::reads::revcomp(&fwd);
        let mols_rc: Vec<(&str, Vec<u8>)> = mols
            .iter()
            .map(|(n, s)| (*n, super::super::reads::revcomp(s)))
            .collect();
        let swapped = count([(1800, 2600), (200, 1000)], &rc, &mols_rc);
        assert_eq!((as_stored.0, swapped.0), (100 + GAP, 100), "junction_pos");
        assert_eq!((as_stored.1, swapped.1), (Some((99, 100)), Some((99, 100))));
        assert_eq!(as_stored.2, swapped.2, "the same molecules span either way");
        assert_eq!(as_stored.2.len(), 3);
        // What the point at `junction_pos` counted: the order-dependence this removes.
        assert_eq!((as_stored.3, swapped.3), (2, 3));
    }

    /// With no interval read (no `--reference`: an empty geometry), spanning is crossing
    /// `junction_pos`, exactly the older test: on the gap contig the long crosser and the
    /// gene-B-only molecule that crosses the displaced point.
    #[test]
    fn without_an_interval_spanning_is_crossing_junction_pos() {
        let k = 23;
        let reference = junction_reference();
        let dir = tempfile::tempdir().unwrap();
        let (index, _, _) = two_gene_fixture_with(
            dir.path(),
            &reference,
            k,
            [(200, 1000), (1800, 2600)],
            &b_side_gap,
        );
        let seq: Vec<u8> = [&reference[700..800], &reference[2000..2100]].concat();
        let contig = junction_contig(&seq, k, &index);
        let jp = contig.junction_pos.unwrap() as i64;
        let mols = gap_molecules();
        let reads: Vec<_> = mols.iter().map(|(n, r)| read(n, &seq[r.clone()])).collect();
        let mut by_point: Vec<String> = mols
            .iter()
            .filter(|(_, r)| (r.start as i64) < jp && jp < r.end as i64)
            .map(|(n, _)| n.to_string())
            .collect();
        by_point.sort();
        assert_eq!(by_point, vec!["b_only", "cross_long"]);
        assert_eq!(
            spanning(&contig, &Geometry::default(), reads, k, &index),
            by_point
        );
    }

    /// With N bases of microhomology the interval spans them: a molecule must hold a base past
    /// each end of the shared stretch, one only gene A spells and one only gene B spells. One
    /// whose footprint ends inside the homology, or starts inside it, does not span.
    #[test]
    fn a_footprint_ending_in_the_microhomology_does_not_span() {
        let k = 23;
        let reference = junction_reference();
        let mut mh = reference.clone();
        mh[2000..2004].copy_from_slice(&reference[800..804]);
        mh[2004] = other(reference[804]);
        let dir = tempfile::tempdir().unwrap();
        let (index, pos, mut refb) = two_gene_fixture(dir.path(), &mh, k);
        let seq: Vec<u8> = [&mh[700..800], &mh[2000..2100]].concat();
        let contig = junction_contig(&seq, k, &index);
        let geometry = geometry_for(&contig, k, &index, &pos, &mut refb);
        assert_eq!(
            geometry.contig(PK, 0).junction_interval,
            Some((99, 104)),
            "the shared bases are offsets 100..=103"
        );
        let mols = [
            ("ends_in_homology", 30..103),
            ("ends_on_last_shared", 30..104),
            ("passes_both_ends", 30..105),
            ("starts_in_homology", 101..180),
            ("starts_before_homology", 99..180),
        ];
        let reads = mols.iter().map(|(n, r)| read(n, &seq[r.clone()])).collect();
        assert_eq!(
            spanning(&contig, &geometry, reads, k, &index),
            vec!["passes_both_ends", "starts_before_homology"]
        );
    }

    /// The walls are read on the contig as assembled, and every consumer after the second pass
    /// reads that reading in the extended contig's offsets (EVB-4, `Geometry::pre_extension`).
    /// Extension adds bases at a contig's ends, not at its junction, so on a clean junction, on
    /// the index-gap junction and on the microhomology one, extended at both ends by recruit
    /// reads exact-overlapping them, the carried reading is the one a read after extension gives,
    /// and nothing is disclosed as moved; a junction whose reading did move is.
    #[test]
    fn extension_leaves_the_junction_interval_where_it_was() {
        let k = 23;
        let reference = junction_reference();
        let mut mh = reference.clone();
        mh[2000..2004].copy_from_slice(&reference[800..804]);
        mh[2004] = other(reference[804]);
        let gap: &dyn Fn(usize) -> bool = &b_side_gap;
        let all: &dyn Fn(usize) -> bool = &|_| true;
        for (what, r, indexed, want) in [
            ("clean", &reference, all, (99, 100)),
            ("index gap", &reference, gap, (99, 100)),
            ("microhomology", &mh, all, (99, 104)),
        ] {
            let dir = tempfile::tempdir().unwrap();
            let (index, pos, mut refb) =
                two_gene_fixture_with(dir.path(), r, k, [(200, 1000), (1800, 2600)], indexed);
            let seq: Vec<u8> = [&r[700..800], &r[2000..2100]].concat();
            let mut contig = junction_contig(&seq, k, &index);
            let early = geometry_for(&contig, k, &index, &pos, &mut refb);
            assert_eq!(early.contig(PK, 0).junction_interval, Some(want), "{what}");
            let early_jp = HashMap::from([((PK, 0), contig.junction_pos.unwrap())]);
            // Recruit reads overlapping each end by 40 bases and carrying the molecule 60 past
            // it, one of them as its reverse complement.
            let recruits = vec![
                r[640..740].to_vec(),
                super::super::reads::revcomp(&r[2060..2160]),
            ];
            let lookup = |h: u64| index.kmer_to_gene.get(&h).copied();
            let (pre, post) = super::super::second_pass::extend_contig_ends(
                &mut contig,
                &recruits,
                k,
                0,
                1,
                &lookup,
            );
            assert_eq!((pre, post), (60, 60), "{what}: extended at both ends");
            let late = geometry_for(&contig, k, &index, &pos, &mut refb);
            assert_eq!(
                late.contig(PK, 0).junction_interval,
                Some((want.0 + 60, want.1 + 60)),
                "{what}"
            );
            let assembled = HashMap::from([(PK, vec![contig.clone()])]);
            let (carried, n_one_locus) =
                Geometry::pre_extension(early, &early_jp, &late, &assembled);
            assert_eq!(carried.contig(PK, 0), late.contig(PK, 0), "{what}");
            assert_eq!(
                (carried.n_moved_by_extension(), n_one_locus),
                (0, 0),
                "{what}"
            );
            // A junction whose reading did move is disclosed: here the early read placed none,
            // and none is carried.
            let (carried, _) =
                Geometry::pre_extension(Geometry::default(), &early_jp, &late, &assembled);
            assert!(carried.moved_by_extension(PK, 0), "{what}");
            assert_eq!(carried.contig(PK, 0), ContigGeometry::default(), "{what}");
        }
    }

    /// EVB-4: a wall only the extension places is not read. Gene A's arm as assembled is 24 bases
    /// (two gene-A k-mers, under the `MIN_RUN_KMERS` a run needs), so the contig as assembled
    /// places gene B's wall alone and no interval. Recruit reads carry gene A 76 bases further, and
    /// read after that extension the contig would place gene A's wall (800) and the interval. The
    /// carried reading is the assembled contig's: gene A's wall unplaced, no interval, gene B's
    /// wall where it was; the contig is disclosed as moved. Its sequence is the extended one.
    #[test]
    fn a_wall_only_extension_places_is_not_read() {
        let k = 23;
        let reference = junction_reference();
        let dir = tempfile::tempdir().unwrap();
        let (index, pos, mut refb) = two_gene_fixture_with(
            dir.path(),
            &reference,
            k,
            [(200, 1000), (1800, 2600)],
            &|_| true,
        );
        let seq: Vec<u8> = [&reference[776..800], &reference[2000..2100]].concat();
        let mut contig = junction_contig(&seq, k, &index);
        let early = geometry_for(&contig, k, &index, &pos, &mut refb);
        let e = early.contig(PK, 0);
        assert_eq!(
            (e.wall_a, e.wall_b, e.junction_interval),
            (None, Some(2001), None),
            "as assembled"
        );
        let early_jp = HashMap::from([((PK, 0), contig.junction_pos.unwrap())]);
        let recruits = vec![[&reference[700..800], &reference[2000..2010]].concat()];
        let lookup = |h: u64| index.kmer_to_gene.get(&h).copied();
        let ext =
            super::super::second_pass::extend_contig_ends(&mut contig, &recruits, k, 0, 1, &lookup);
        assert_eq!(ext, (76, 0), "extended at gene A's end");
        let late = geometry_for(&contig, k, &index, &pos, &mut refb);
        let l = late.contig(PK, 0);
        assert_eq!(
            (l.wall_a, l.wall_b, l.junction_interval),
            (Some(800), Some(2001), Some((99, 100))),
            "read after extension"
        );
        let assembled = HashMap::from([(PK, vec![contig.clone()])]);
        let (carried, _) = Geometry::pre_extension(early, &early_jp, &late, &assembled);
        let c = carried.contig(PK, 0);
        assert_eq!(
            (c.wall_a, c.wall_b, c.junction_interval),
            (None, Some(2001), None),
            "the verdict reads the contig as assembled"
        );
        assert!(carried.moved_by_extension(PK, 0));
        assert_eq!(carried.n_moved_by_extension(), 1);
        assert_eq!(
            contig.seq.len(),
            200,
            "the contig keeps the extended sequence"
        );
    }

    // ── The second pass reads the same wall interval (audit 6, C6-113) ──────────────────────

    /// A reference k-mer filter holding every k-mer of `seqs` except those `drop` names, plus
    /// `extra`: what the genome is made to contain.
    fn ref_kmers_of(
        seqs: &[&[u8]],
        k: usize,
        drop: &HashSet<u64>,
        extra: &[u64],
    ) -> crate::reference_kmers::ReferenceKmers {
        let b = crate::reference_kmers::Builder::new(k as u8, 8192, 32);
        let mut n = 0u64;
        for s in seqs {
            for (h, _) in crate::kmer::kmer_iter(s, k) {
                if !drop.contains(&h) {
                    b.insert(h);
                    n += 1;
                }
            }
        }
        for &h in extra {
            b.insert(h);
            n += 1;
        }
        b.finish(n)
    }

    /// The canonical k-mers of `seq`'s windows starting in `starts`.
    fn windows(seq: &[u8], k: usize, starts: std::ops::RangeInclusive<usize>) -> Vec<u64> {
        starts
            .map(|i| crate::kmer::kmer_iter(&seq[i..i + k], k).next().unwrap().0)
            .collect()
    }

    /// The second pass end to end over an unaligned BAM of `recruits` (none of them a pass-1
    /// fragment), with `geometry` as the wall read on the contig as assembled: the names it
    /// credits to the one junction contig (min block 8, as the default; floor 1; the credit
    /// guard off, so these tests pin the spanning rule alone: see [`recruited_guarded`]).
    fn recruited<HS: std::hash::BuildHasher + Sync>(
        contig: &FusionContig,
        geometry: &Geometry,
        rk: &crate::reference_kmers::ReferenceKmers,
        recruits: &[(&str, &[u8])],
        k: usize,
        index: &FusionIndex<HS>,
    ) -> Vec<String> {
        recruited_guarded(contig, geometry, rk, recruits, k, index, 0)
    }

    /// [`recruited`] with the credit guard (`--second-pass-min-crossing-windows`) at
    /// `min_crossing`.
    fn recruited_guarded<HS: std::hash::BuildHasher + Sync>(
        contig: &FusionContig,
        geometry: &Geometry,
        rk: &crate::reference_kmers::ReferenceKmers,
        recruits: &[(&str, &[u8])],
        k: usize,
        index: &FusionIndex<HS>,
        min_crossing: usize,
    ) -> Vec<String> {
        use rust_htslib::bam;
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("recruits.bam");
        {
            let header = bam::Header::new();
            let mut w = bam::Writer::from_path(&path, &header, bam::Format::Bam).unwrap();
            for (name, seq) in recruits {
                let mut r = bam::Record::new();
                r.set(name.as_bytes(), None, seq, &vec![30u8; seq.len()]);
                r.set_tid(-1);
                r.set_pos(-1);
                r.set_mtid(-1);
                r.set_mpos(-1);
                r.set_flags(0x4);
                w.write(&r).unwrap();
            }
        }
        let assembled = HashMap::from([(PK, vec![contig.clone()])]);
        let sp = super::super::second_pass::run(
            &path,
            None,
            index,
            k,
            &assembled,
            &HashMap::new(),
            &HashMap::from([(PK, "GENEA--GENEB".to_string())]),
            rk,
            8,
            min_crossing,
            1000,
            1,
            false,
            &HashMap::new(),
            &Default::default(),
            geometry,
            crate::fusion_junctions::DEFAULT_STRADDLE_MAX_INSERT as i64,
            Default::default(),
        )
        .unwrap();
        let mut names: Vec<String> = sp
            .recruits
            .get(&(PK, 0))
            .map(|v| {
                v.iter()
                    .map(|r| String::from_utf8_lossy(&r.qname).into_owned())
                    .collect()
            })
            .unwrap_or_default();
        names.sort();
        names
    }

    /// An index gap after the junction longer than `k - 1` puts `junction_pos` past the end of
    /// the junction's own novel run, so the point test (`offset < junction_pos < end`) refused
    /// the run and a fragment carrying it was never recruited. Read against the walls, the run
    /// covers the junction and the fragment is recruited; with no interval read (the fallback)
    /// the old rule holds and it is not.
    #[test]
    fn an_index_gap_does_not_move_the_straddle_rule() {
        const LONG_GAP: usize = 30;
        let k = 23;
        let reference = junction_reference();
        let dir = tempfile::tempdir().unwrap();
        let (index, pos, mut refb) = two_gene_fixture_with(
            dir.path(),
            &reference,
            k,
            [(200, 1000), (1800, 2600)],
            &|p| !(2000..2000 + LONG_GAP).contains(&p),
        );
        let seq: Vec<u8> = [&reference[700..800], &reference[2000..2100]].concat();
        let contig = junction_contig(&seq, k, &index);
        assert_eq!(contig.junction_pos, Some(100 + LONG_GAP));
        let geometry = geometry_for(&contig, k, &index, &pos, &mut refb);
        assert_eq!(geometry.contig(PK, 0).junction_interval, Some((99, 100)));
        // The genome holds both genes' sequence, so the junction's novel run is the windows
        // holding offsets 99 and 100: bases 78..122.
        let rk = ref_kmers_of(&[&reference], k, &HashSet::new(), &[]);
        let runs = crate::reference_kmers::novel_runs(&seq, k, &rk);
        assert_eq!(
            runs.iter()
                .map(|r| (r.offset, r.seq.len()))
                .collect::<Vec<_>>(),
            vec![(78, 44)]
        );
        let recruits = [("straddler", &seq[60..140])];
        assert_eq!(
            recruited(&contig, &geometry, &rk, &recruits, k, &index),
            vec!["straddler"]
        );
        assert!(
            recruited(&contig, &Geometry::default(), &rk, &recruits, k, &index).is_empty(),
            "the fallback is the point test, which the displaced junction_pos fails"
        );
    }

    /// With microhomology the interval spans the shared bases, so a fragment that ends inside
    /// them holds no base only gene B spells and is not credited, even when it carries a novel
    /// run that reaches the interval; a fragment reading past the homology is. The junction's own
    /// novel run (its windows hold a base past each end) is carried only by fragments that read
    /// past it. The fallback, the point test at `junction_pos` (the homology's first base),
    /// credits both.
    ///
    /// Before the recruit's own footprint was tested (C6-113, templated insertions), the rule was
    /// asked of the run: a run ending inside the homology entered no table, so the fragment
    /// reading past the homology was not recruited either.
    #[test]
    fn a_recruit_ending_in_the_microhomology_is_not_credited() {
        let k = 23;
        let reference = junction_reference();
        let mut mh = reference.clone();
        mh[2000..2004].copy_from_slice(&reference[800..804]);
        mh[2004] = other(reference[804]);
        let dir = tempfile::tempdir().unwrap();
        let (index, pos, mut refb) = two_gene_fixture(dir.path(), &mh, k);
        let seq: Vec<u8> = [&mh[700..800], &mh[2000..2100]].concat();
        let contig = junction_contig(&seq, k, &index);
        assert_eq!(contig.junction_pos, Some(100));
        let geometry = geometry_for(&contig, k, &index, &pos, &mut refb);
        assert_eq!(geometry.contig(PK, 0).junction_interval, Some((99, 104)));
        // "short" ends on the last shared base, 102.
        let recruits = [("carrier", &seq[50..125]), ("short", &seq[50..103])];

        // The junction's own novelty: windows 82..=99, each holding offsets 99 and 104.
        let rk = ref_kmers_of(&[&mh], k, &HashSet::new(), &[]);
        let runs = crate::reference_kmers::novel_runs(&seq, k, &rk);
        assert_eq!(
            runs.iter()
                .map(|r| (r.offset, r.seq.len()))
                .collect::<Vec<_>>(),
            vec![(82, 40)]
        );
        assert_eq!(
            recruited(&contig, &geometry, &rk, &recruits, k, &index),
            vec!["carrier"]
        );

        // A genome whose only novelty on the contig is windows 70..=80: bases 70..103, ending
        // on the last shared base.
        let drop: HashSet<u64> = windows(&seq, k, 70..=80).into_iter().collect();
        let rk = ref_kmers_of(&[&mh], k, &drop, &windows(&seq, k, 82..=99));
        let runs = crate::reference_kmers::novel_runs(&seq, k, &rk);
        assert_eq!(
            runs.iter()
                .map(|r| (r.offset, r.seq.len()))
                .collect::<Vec<_>>(),
            vec![(70, 33)]
        );
        assert_eq!(
            recruited(&contig, &geometry, &rk, &recruits, k, &index),
            vec!["carrier"],
            "the run reaches the interval; only the fragment reading past the homology spans it"
        );
        assert_eq!(
            recruited(&contig, &Geometry::default(), &rk, &recruits, k, &index),
            vec!["carrier", "short"],
            "the fallback is the point test at 100, which both footprints cover"
        );
        // With the credit guard (CRIT-2, default 5) nothing is credited in this genome: its
        // junction-crossing windows (82..=99) are genome sequence, so no table window crosses.
        assert!(
            recruited_guarded(&contig, &geometry, &rk, &recruits, k, &index, 5).is_empty(),
            "no crossing window in the table, no credit"
        );
        // In the first genome the carrier reads 20 bases past the homology: credited.
        let rk = ref_kmers_of(&[&mh], k, &HashSet::new(), &[]);
        assert_eq!(
            recruited_guarded(&contig, &geometry, &rk, &recruits, k, &index, 5),
            vec!["carrier"]
        );
    }

    /// With no interval read, the target is the older point test's: the bases either side of
    /// `junction_pos`. A run enters the C table when it holds one of them; a fragment reading
    /// the run's bases alone is credited exactly when it covers both, which for these runs is the
    /// older run test `offset < junction_pos < offset + len`. A run that merely ABUTS the
    /// junction enters the table, but a fragment holding only its bases does not span.
    #[test]
    fn without_an_interval_the_target_is_the_point_test() {
        let k = 23;
        let reference = junction_reference();
        let dir = tempfile::tempdir().unwrap();
        let (index, _, _) = two_gene_fixture(dir.path(), &reference, k);
        let seq: Vec<u8> = [&reference[700..800], &reference[2000..2100]].concat();
        let contig = junction_contig(&seq, k, &index);
        let jp = contig.junction_pos.unwrap();
        assert_eq!(jp, 100);
        let assembled = HashMap::from([(PK, vec![contig.clone()])]);
        // Novel runs placed by hand around the junction: abutting it from either side,
        // crossing it by one base each way, and wholly on one side.
        for (lo, hi) in [
            (70usize, 99usize),
            (70, 100),
            (100, 130),
            (99, 130),
            (70, 101),
        ] {
            let drop: HashSet<u64> = windows(&seq, k, lo..=hi - k).into_iter().collect();
            let junction = windows(&seq, k, 78..=99);
            let extra: Vec<u64> = junction.into_iter().filter(|h| !drop.contains(h)).collect();
            let rk = ref_kmers_of(&[&reference], k, &drop, &extra);
            let runs = crate::reference_kmers::novel_runs(&seq, k, &rk);
            assert_eq!(
                runs.iter()
                    .map(|r| (r.offset, r.offset + r.seq.len()))
                    .collect::<Vec<_>>(),
                vec![(lo, hi)],
                "the run placed"
            );
            let table =
                super::super::second_pass::c_table(&assembled, k, &rk, &Geometry::default());
            assert_eq!(
                !table.is_empty(),
                lo <= jp && jp - 1 < hi,
                "run {lo}..{hi}: holds a base either side of {jp}"
            );
            let recruits = [("run", &seq[lo..hi])];
            assert_eq!(
                !recruited(&contig, &Geometry::default(), &rk, &recruits, k, &index).is_empty(),
                lo < jp && jp < hi,
                "a fragment of run {lo}..{hi}: the point test at {jp}"
            );
        }
    }
}
