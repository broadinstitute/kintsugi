# Breakend chaining

**Status: IMPLEMENTED.** Shipped in v0.1.10 (`401e9cd`, 2026-09-05) and refined
since, as the *change after vX* notes below record; the code lives in
`src/fusions/breakends.rs` (detection and chaining) and `src/fusions/named.rs` (naming). This
page began as the design draft. It is now the description of current behaviour, with a
*change after vX* note where a rule changed, and it keeps the design's reasoning beside the
rules; a section that still carries design text says so in its first line (B3, Second-pass
credit, Outputs, CLI, Phasing and validation, Decisions and open questions). `docs/ALIGNMENT_FREE_BREAKENDS.md` is the
design history of the sequence-only wall and placement. The columns of the breakends TSV and
the named-breakends TSV are specified in `docs/OUTPUTS.md`; flags and defaults are in
`--help`; terms are defined in `docs/GLOSSARY.md`. The breakends TSV is written only when
`--fusion-breakends-output` names a file, and chaining runs whether or not it does
(`breakends::reduce_and_chain`; see "Decisions and open questions", where the design's
`--emit-breakends` question is closed).

**Sequence only.** No breakend verdict, coordinate or count reads anything the aligner
decided: the gene-side wall is a change point on the gene's own reference diagonal (B3a
below), the foreign arm is placed by its consensus's genome-unique k-mers (B4), and the
SA-based partner corroboration (B5b) and SA-split sub-breakends are gone. Two things still
touch the BAM record: records flagged secondary, supplementary, QC-fail or (by default,
unless `--keep-duplicate-flagged`) duplicate are skipped (one record per read;
`ReadPolicy::is_calling_read`; a record stored
reverse-complemented is turned back to its bases as sequenced, so the stored strand changes
nothing), and the HTML report's read pileups display the aligner's fields as it wrote them,
feeding nothing.
`docs/ALIGNMENT_FREE_BREAKENDS.md` is the design of both; the sections below that
described the aligner-based versions say so where they have been replaced.

**Terms.** A *breakend* on this page is narrower than the VCF's: a single-gene junction found
from its genome-novel k-mers (`BE<n>`), where the VCF means either end of any rearrangement
junction. A *named breakend* (`NB<n>`) is Kintsugi's own term: a breakend that starts as what
the VCF calls a single breakend (one placed side, VCF 4.2 §5.4.9) and whose foreign tail then
names its partner gene, after which both sides are placed (Named breakends, below).

## The miss class this fixes

Pass 1's recall unit is the gene pair (`src/fusions/pairs.rs`): a fragment enters the
pipeline only when its k-mers name two indexed genes. That unit is exactly right for a
direct gene::gene junction and exactly wrong for an **insertion-bridged fusion** — a
rearrangement where a fragment of extraneous genomic sequence (kilobase-scale, often
intergenic, arising naturally in chromoplexy-type events) is inserted between the two
partners. The RNA still reads partnerA::…::partnerB, but at the DNA level there are
two junctions, and each one is gene::non-gene:

```
   derivative:   ── gene A ──╖J1╓── inserted segment ──╖J2╓── gene B ──
                             ║  ║   (foreign, kb-scale) ║  ║
   junction J1:  gene A → foreign sequence     (one gene, no pair)
   junction J2:  foreign sequence → gene B     (one gene, no pair)
```

No fragment anywhere in the library carries k-mers of two genes: a fragment is
hundreds of bases and the insert is thousands. So no pair forms, nothing is
assembled, the second pass has no contig to build a C track from, and the event is
invisible **regardless of how much evidence exists** — this is a structural miss, not
a sensitivity miss. Widening `--gene-padding` does not help either: in the
motivating case both gene-side breakpoints sit inside the transcripts, squarely
covered by the standard index. The insert is the problem, not the window.

The evidence, meanwhile, is sitting in pass 1's discard pile: every fragment crossing
J1 was recruited by gene A's k-mers and then dropped as single-gene. Recovering the
call requires no new data and no index change — only a place for single-gene junction
evidence to land, and a rule for joining two such junctions into one fusion claim.

## The signal pass 1 already has

A read crossing J1 has a three-part k-mer profile:

```
   [ gene-A k-mers ][ ~k−1 genome-novel k-mers ][ reference non-gene k-mers | read end ]
                      (the junction straddle)      (the foreign side)
```

The straddle k-mers cross the junction, so they exist nowhere in the reference — the
same manufactured-by-the-breakpoint novelty the second pass and the genotype tool
already key on. The two confusable read shapes separate cleanly:

- **A sequencing error inside the gene** also produces a novel run (up to k k-mers),
  but it is bounded by gene k-mers on **both** sides. A junction straddle is bounded
  by gene k-mers on exactly one side.
- **An error near the read end** mimics the one-sided shape, but errors are
  positionally random: no two independent molecules manufacture the *same* novel
  k-mers. Junction straddles recur identically across every fragment crossing that
  junction. Clustering by shared novel k-mers with an independent-molecule floor
  removes error tails by construction — the same qualifying logic
  `src/fusions/second_pass.rs` applies to recruits, pointed at discovery instead of
  rescue.

Microhomology at the junction shortens the straddle (a run of k−1−h novel k-mers for
h homologous bases), so the shared-block requirement must sit comfortably below k−1;
the default below (`--breakend-min-straddle-block` 8, B1 and B2) tolerates up to 14 bases of
homology at k = 23: a run of k−1−h k-mers is at least 8 long while h is at most 14.

## Pipeline

The stages keep the design's labels (docs/GLOSSARY.md, "B1 to B5c"), and the sections below
take them in the order `breakends::run` runs them: B1 collects candidates and strikes
cross-gene technical novelty; B3a finds every candidate's gene-side wall; B2 groups the
candidates by shared straddle windows; B3b merges groups that are one junction seen from both
sides; B2 then takes each cluster's wall family; B3 piles it into a foreign consensus; B4 places
that consensus; B2's whole-fragment molecule count and floor follow, because a fragment's extent
is read on the placed arm; and `reduce_and_chain` gives each breakend its verdict, applies the
per-gene cap and chains (B5, with B5c when it is on). B5b was removed. The code's comments call
the wall step "B3" (`breakends::run`, "B3: every candidate's gene-side wall"); on this page B3 is
the foreign consensus and the wall is B3a. Requires `--reference-kmers` (novelty is the
discriminating signal), same as the second pass, and with it `--reference` (B3a reads the gene's
reference base by base) and `--reference-positions` (B4): a run given the filter but missing
either of them stops at startup and names `--breakends false` (`fusions::detect_fusions`).

### B1 — candidate collection (`breakends.rs`)

A sweep of its own over the BAM (not pass 1's), skipping every record of a fragment pass 1
claimed (`fusion_qnames`), decodes each calling record to its bases as sequenced. A read shorter
than k + `--breakend-min-straddle-block` bases (31 at the defaults) is skipped before any gene is
assigned; the code states no reason for this gate. A read is a **breakend candidate** when:

1. it has one anchored gene: at least `--min-anchor-kmers` k-mers of its top gene, and a
   second gene, if any, with fewer than `--min-anchor-kmers` (a sub-anchor second gene is
   tolerated as noise; two anchored genes are pass 1's unit);
2. the gene k-mer block does not cover the read — there is room for a tail of ≥
   `--breakend-min-straddle-block` k-mer positions on at least one side of the block;
3. a genome-novel run (checked against `--reference-kmers` via `novel_runs()`) sits
   adjacent to the gene block, outside it (`choose_straddle`). Adjacent means at most 25 k-mer
   positions lie between the run and the block: the run starts after the block's last gene
   k-mer, or ends before its first, with a gap of 0 to 25 positions (`ADJACENCY_SLOP` = 25).
   The code's reason: "index gaps (edit-distance-filtered or copy-excluded k-mers) can retreat
   the observed gene block a few positions from the true junction". The run must also be
   `--breakend-min-straddle-block` to 3k k-mers long (`MAX_STRADDLE_FACTOR` = 3, so at most 69
   k-mers at k = 23). In the code's words a longer
   run "is a long novel insertion, not a two-sided junction into reference sequence", and it is
   "collected nowhere, since its foreign side cannot be placed against the reference anyway":
   such a run makes no candidate. Of several qualifying runs the longest is the straddle;
   a tie goes to the run nearer the block, then to the smaller canonical sequence (the lesser
   of the run and its reverse complement), so the choice does not depend on the strand the
   record was stored on.

Rule 2 is the cost gate and comes free from data already in `ReadHit`
(`gene1_kmer_min`/`max`): the overwhelming majority of on-target reads are fully
covered by gene k-mers (the index spans the transcript plus padding) and never touch
the reference filter. Reads that merely run off the index window's edge fail rule 3
cheaply — the tail is reference sequence, not novel. What survives to candidacy is
junction-crossing reads plus error-at-read-end reads, and B2 exists to separate them.

After the sweep, **cross-gene technical novelty is struck**: a novel k-mer that occurs in the
candidates of more than 2 different genes (`CROSS_GENE_KMER_MAX` = 2) is removed from every
candidate, and a candidate left with fewer than `--breakend-min-straddle-block` novel k-mers is
dropped (`cross_gene_technical`; the log line "cross-gene technical novelty struck" gives the
counts). The code's reason: technical sequence (adapter read-through, ligation motifs)
"manufactures the SAME novel k-mers behind the gene block of read after read", in every gene,
while "a junction's straddle belongs to one locus"; adapter clusters "can carry many reads at
one recurrent wall in many panel genes at once", which a floor or a per-gene cap cannot
separate from junctions and "cross-gene recurrence separates them by construction". The named
route (below) collects its candidates by the same three rules: the 25-position adjacency, the
8-to-3k run length and the cross-gene strike (its 8 is `--breakend-min-straddle-block`), with one
difference: of two qualifying runs of one length it
takes the first in the read as sequenced (`named::best_straddle`), not the nearer one.

A candidate stores: qname (to group a fragment's own reads and for later fragment retrieval;
never parsed), its molecule tag (`RX`, else a sequenced UMI in the read name), gene index, the
novel-run k-mers and the straddle's sequence, which side of the gene block the run sits on,
where its gene block ends in its own bases, and the read's own bases, which the cluster's
foreign consensus is built from (B3) and B4 places.

### B3a — the gene-side wall

A bridge is a claim about two junction coordinates, so each arm needs the base where its
gene stops: the **wall**. It is found per read, from sequence (`kmer_wall.rs`): the read's
k-mers that the index assigns to the gene, with their indexed positions, fix the gene's
diagonal in the read; a walk from the outermost of them compares each further read base
with the reference base on that diagonal, and the wall is the maximum-likelihood change
point between "the gene continues" and "foreign sequence". The side of the junction comes
from the strand of the gene's k-mers and the read end, never from the orientation the BAM
stored the read in. Every candidate's wall is found here, before any clustering. Once B2 (next)
has grouped the candidates, a cluster's wall is the modal one over its reads: the wall with the
most reads' walls within 2 bases of it (`kmer_wall::modal_wall`), and it must be the consensus:
see "Chimera gates" below, 2b.

The walk's model and parameters (`kmer_wall.rs`):

- **Change-point model.** A base the gene explains matches with probability 0.99 (`delta` = 1%,
  "sequencing error plus a germline variant with margin"), a foreign base with probability 1/4
  (`p_foreign`, "a random base"); "neither is fitted". Each base adds the log-likelihood ratio,
  `ln(0.99 / 0.25)` for a match and `ln(0.01 / 0.75)` for a mismatch (`S_MATCH`, `S_MISMATCH`,
  in millionths so the walk is integer arithmetic). The wall, the gene's last base, is where the
  cumulative score peaks. One mismatch is outweighed by the four matches after it, not by
  three.
- **Anchor.** The gene's run in the read is its modal diagonal: the largest set of the gene's
  k-mers in the read that lie, on one contig and strand, within 8 bases of one k-mer's diagonal
  (`DIAG_SLOP` = 8). It needs at least 3 such collinear k-mers (`MIN_RUN_KMERS` = 3; the code's
  reason: "Two hits on one diagonal happen by chance; three are a run"). The walk starts from
  the run's outermost k-mer.
- **Small indels.** At a mismatch while the score is within one mismatch of its running best,
  when the current diagonal explains fewer than 80% of the called bases among the 20 after the
  mismatch (`LOOK_W` = 20) and some diagonal shifted by at most 8 bases from the run's
  (`DIAG_SLOP`) explains at least 80% of a window of the same size that starts at the mismatch
  itself, the walk moves to the diagonal that explains the most of that window, the one nearest
  the current diagonal on a tie, and charges one mismatch. Two diagonals that explain it equally
  well and lie equally near the current one, one on each side, are a tie (shifts of equal size
  and opposite sign when the walk is still on the run's own diagonal), and a tie is not taken, so
  a read and its reverse complement give the same wall.
- **Stopping.** The walk stops once the score falls three mismatches' worth below its running
  maximum (`X_DROP` = 3 × |`S_MISMATCH`|). The code's reason: "A true continuation at 1%
  divergence essentially never drops that far; foreign sequence drifts down by about 2.9 per
  base."
- **Observation.** A wall counts only with at least 10 called bases (A, C, G or T) past it
  (`WALL_MIN_TAIL` = 10, "the soft-clip wall's old minimum clip, kept so a wall means the same
  amount of foreign sequence as before").

So a read is **walled** when its gene run has at least 3 collinear k-mers (the anchor) and the
walk's change point leaves at least 10 called bases past it (the observation); any other
candidate is unwalled. A walled read counts *at* a cluster's wall when its own wall lies within
2 bases of it on the same contig and side (`MODE_TOL` = 2, "Observations within this many bases
of the modal wall count as "at" it"; the code gives no reason for 2). The reads at a wall form
its wall family (B2); the reported family's reads at its wall are the breakends TSV's `n_walled`
and, counted as molecules, the wall-share guard's `n_wall_molecules` (Chimera gates, 2b).

`DIAG_SLOP` is the foreign-arm placement's small-indel diagonal tolerance, reused: in the code's
words "the tolerance the foreign-arm placement already uses for small indels" (`kmer_wall.rs`),
where "Hits on one locus are collinear up to small indels; this is the diagonal tolerance"
(`breakends.rs`). The code gives no reason for 8 itself, nor for `LOOK_W` (20) or the 80% share.
The same walk, run against both genes' references at once, places a junction contig's two walls
(`kmer_wall::junction_walls`).

It used to be the aligner's soft-clip boundary, which made the wall a property of the
aligner's choices — when the aligner made the foreign piece the primary alignment there
was no junction-side clip and so no wall, and the side came from the stored orientation.

### B2 — breakend clustering

Per gene, candidates are grouped by shared novel k-mers: two candidates belong to the
same breakend when their novel runs share ≥ `--breakend-min-straddle-block`
consecutive k-mers (default 8 — the second pass's `min_block`, for the same reason it
was chosen there). Groups at one wall that are one junction seen from both sides are merged next
(B3b). A cluster's members are then grouped into wall families (the members within
2 bases of its modal k-mer wall, then of the modal wall of the rest, and so on, an unwalled member
joining the family whose novel k-mers it shares most), and the cluster is one breakend: its family
with the most molecules (ties: more fragments (distinct read names), then the smaller wall coordinate), whose consensus,
counts and members it reports (*change after v0.1.27, audit 7 C7-007 and its fix review:* every
member counted under the read-majority wall, so two junctions sharing a novel stretch pooled their
molecules). A second junction in the cluster is not reported: one breakend per family put more
arms into the per-gene cap than it was calibrated with and cost a real bridged call, so the split
waits for a chance model of bridging to replace the cap. The wall-share guard (below) still reads
the whole cluster, by molecules. Two edge cases (`wall_families`): a cluster with no walled member
is one family; and an unwalled member joins a family only when one family shares more of its
novel k-mers than every other and shares at least one, so on a tie, or when it shares none, it
joins no family and is left out of the breakend's counts, consensus and members, though the whole
cluster's counts (`n_cluster_molecules`, the guard's denominator) still include it. The molecules
that choose the family are each family's junction reads' count (the provisional count below), not
the whole-fragment count, which is taken only for the chosen family, after B4; a family whose reads
could not carry two independent molecules is not a candidate (`reduce_cluster`), and a cluster
with no candidate family is discarded. Molecules are counted as the named breakends and the pair path count them
(`molecules::whole_fragment_molecules`): the smaller of distinct sequenced UMIs (plus untagged
fragments) and distinct junction-relative fragment extents. A fragment's extent is the whole
fragment's: each junction read's extent taken from where its own gene block ends, widened by the
fragment's other reads (a mate, or a junction read of another wall family) where they place by
k-mers on the breakend's arm (the gene's
reference up to the wall, then the foreign consensus and the placed locus's reference), as the
pair path places a read on its contig; one more pass over the BAM collects those reads (*change
after v0.1.26, audit 6 RPT-5:* the junction reads' extents alone, so fixed-length reads of
distinct molecules starting within 2 bp counted as one). Never the read name, which a consensus caller fills with the aligner's
coordinates. This count is taken after B4, since the arm needs the placed consensus
(`whole_fragment_counts`); until then a cluster carries its junction reads' count. A cluster
with fewer than two independent molecules is discarded ("a single molecule is a read-end error
until proven otherwise", in the code's words). A cluster below `--breakend-min-molecules`
independent molecules (unset, the value of `--min-contig-molecules`, 3 by default) is not
discarded: it stays a breakend with verdict `lowfrag` and no consensus, placement or arm, it is
not written to the breakends TSV, and the number of such clusters is logged ("sub-floor clusters
counted but not written") only when `--fusion-breakends-output` is given (The verdict;
Determinism and cost). The chaining floors read the same count. This floor is the
error-tail filter: identical novel runs across independent molecules do not happen by
chance.

Clustering is deterministic: candidates sort by (gene index, smallest novel k-mer, the read's
bases turned gene-left, qname) before grouping, the discipline `fragment_top_pair` already
follows. The bases come before the name because, in the code's words, "a cluster's consensus
considers its first ASM_MAX_READS members, and which reads those are must not depend on what the
reads are called"; they are turned gene-left so the key is "the same whichever strand an aligner
stored it on" (*change after v0.1.19:* ties after the smallest novel k-mer went to the read
name).

### B3b — merging the two views of one junction

Straddle-window clustering (B2) unites reads that *share* novel k-mers. Two reads
crossing the same junction share none when they end on opposite sides of it: one
carries at most k−2 gene bases past the break, the other at most k−2 foreign bases,
and no k-mer fits in either overhang. Each becomes its own cluster at the same gene
wall, on the same side, with straddles that overlap by up to 2k−4 bases — and each is
judged alone against floors the junction as a whole clears. A real
arm at low input therefore splits into two small clusters at one wall — straddles
overlapping by twenty-odd bases with no shared k-mer, each below floors that the merged
arm clears, and each with less foreign sequence to build a consensus from.

So right after B2's window grouping, before its wall families and before any consensus (B3) or
placement (B4), clusters of one gene on the same junction side whose modal k-mer walls (B3a)
lie within 2 bases on the same contig, and whose straddle sequences (each cluster's longest
member straddle) have a
suffix/prefix overlap (or containment) of at least 15 bases with at most one mismatched
base (one a shifted view of the other), are one cluster. The overlap test is what keeps
two different chimeras at one fragile base apart: their foreign sequences disagree. For the
2-base wall distance (`WALL_MERGE_MAX_DIST` = 2) the code's reason is that the wall "is a change
point on the gene's own reference diagonal, exact up to the ambiguity a microhomology leaves". For
the 15-base overlap (`WALL_MERGE_MIN_OVERLAP` = 15) it states the case the merge is for, two views
that "overlap by up to 2k-4 bases" and, at low input, "by most of that", and gives no reason for 15
itself.

The one mismatch is one read's sequencing error (audit 7 C7-014). An error within a
window's reach of the junction changes every straddle k-mer that covers it, so that read
shares no window with its siblings and B2 leaves it a cluster of its own, below the floor;
at a chaining floor the arm then loses a molecule and its bridge with it. At one wall,
overlapping its siblings' straddle at every base but one, it is the same junction. Two
mismatches in one overlap are not one read's error and stay apart. qc.json counts the
merges only the tolerance made (`n_breakend_error_merges`).

### B3 — the cluster's foreign consensus (`breakends.rs`)

*The design assembled a breakend contig with `assemble_fusion_seeding_novel_first`; that was not
built.* No breakend contig is assembled: at real-junction depth the greedy walk ends at the
junction (docs/ALIGNMENT_FREE_BREAKENDS.md, implementation notes). Each surviving cluster's
members are oriented gene-left, placed at the offset their shared straddle k-mers dictate, and
piled up from the junction outward while at least two molecules cover a position, one vote per
molecule, the base a strict majority of them carry with at least two votes, else `N`
(`foreign_consensus`, at most 400 members). *Change after v0.1.27 (audit 7 C7-019):* reads voted,
a tie went to the alphabetically first base, and two reads were depth enough, so one molecule's PCR
copies or an even split could write a wrong base next to the junction and move the foreign
boundary.

Which members pile up, and where. The pileup is built around a representative: the member whose
straddle k-mers are carried by the most molecules in all (ties: the longer straddle, then the
earlier member). A member joins when it shares at least 3 straddle k-mers with the representative
(`CONSENSUS_MIN_SHARED` = 3; the code gives no reason for 3), at the median offset those k-mers
give; a member that shares fewer joins at the offset its own k-mer wall gives when both it and the
representative have a wall on the junction side, and is left out otherwise. A representative whose
pileup holds fewer than two molecules is replaced by the best-ranked member of a k-mer family not
yet tried (one sharing fewer than 3 straddle k-mers with every representative tried), at most 3
representatives in all (`CONSENSUS_MAX_REPRESENTATIVES`). *Change after v0.1.28 (audit 8 ACC-4,
ACC-5):* the representative was scored by reads, no other was tried, and a member sharing too few
straddle k-mers with it was left out, so PCR copies of one molecule carrying an error in the first
foreign bases could leave the pileup one molecule deep and the arm unplaced. A cluster of more than
400 members (`ASM_MAX_READS`; the code's reason: "a consensus does not get better past a few
hundred reads and the deep clusters run to thousands") piles the 400 whose reads carry the most
foreign bases past their own junction (ties: the bases turned gene-left, then the read name;
`consensus_members`). Trailing `N`s are trimmed, and a consensus shorter than k bases is none: the
arm has nothing to place, and a breakend at the floor is `unplaced` (B4).

The gene-side coordinate is the wall (B3a), not a
`fusion_breakpoints.rs` estimate, and no markers or fragment labels are computed for breakends.
No breakend contig is assembled *for calling*: the HTML report assembles a display-only contig
per bridge arm and named breakend from its members (`assemble_breakend_arm`) for its pileups. It
is the same greedy walk, so it can stop at the junction, and nothing judges it.

### B4 — foreign-arm placement

Chaining needs to know *where* the foreign arm lives. The cluster's members pile into one
foreign consensus (from the junction outward), and its sampled genome-unique k-mers vote
for a locus by diagonal (`docs/ALIGNMENT_FREE_BREAKENDS.md`). A placement is trusted when
at least 3 distinct k-mers lie on the modal diagonal (`PLACE_MIN_KMER_HITS` = 3) and they are at
least 80% of the distinct k-mers that hit anywhere (`PLACE_MIN_KMER_SHARE_PER` = 80;
`ModalDiag::trusted`). The code's reason for the share: "Hits scattered across diagonals are a
chimeric assembly or a repeat, not a placement"; for 3, the wall's anchor states the reason the
two share: "Two hits on one diagonal happen by chance; three are a run (the foreign-arm
placement asks the same)" (`kmer_wall::MIN_RUN_KMERS`). It gives none for 80.

**The foreign boundary** — the segment's junction-adjacent base, which `bridge_span`, the
VCF's foreign-end `POS` and the breakends TSV's `foreign_boundary` report — is measured, not
extrapolated. The placement's k-mers vouch for the bases from the first placed k-mer on; the
bases before it, between the gene wall and that k-mer, may be untemplated or may straddle an
indel, and the diagonal's image of the consensus's first base moves by their length when they
are (it did until audit 6, C6-007). So the consensus is compared with the placed locus's
reference from the first placed k-mer back to the wall, by the gene wall's own change point (a
base the reference explains matches with probability 0.99, an untemplated one is any base; an
indel shifts the diagonal and costs one mismatch, so it is crossed when at least four matching
bases lie between it and the junction): the boundary is the first base the reference spells,
and the bases before it are the arm's `untemplated_len` (`KS_UNTEMPLATED`), as a named
breakend's partner start and `untemplated_len` are found by the same scores. The gene's half of
that segmentation is the wall itself — the consensus starts at the members' k-mer wall, the
gene's own change point — and microhomology, bases both references spell, lies at or before the
wall and goes to the gene (`straddle_junction` discloses it). When the reference cannot be
compared (a contig absent from `--reference`, a base that is not A/C/G/T), the boundary is the
first placed k-mer's junction-side base and `untemplated_len` is NA.

The first version of this stage read the aligner's records instead: the clipped portion's
SA entries and the mates' coordinates. Both are gone. A breakend whose foreign arm cannot be
placed (repeat foreign sequence, too short a consensus) is still emitted — as an unplaced
breakend — but never chained. Placement carries an orientation: which direction along the
reference the derivative continues after leaving the gene.

### B5 — chaining

Two placed breakends chain into one **bridged fusion** when:

1. they belong to **different** genes;
2. their foreign loci are on the same chromosome within `--bridge-max-span`
   (default 25 kb — room for kb-scale inserts, kept small because the chance of two
   unrelated breakends bracketing an interval grows linearly with the ceiling);
3. their orientations are compatible with a single contiguous derivative traversal
   geneA → segment → geneB: each breakend's foreign arm enters the bracketed
   interval pointing *into* it, one from each boundary. The inserted segment may sit
   in either orientation; what must hold is that the two junctions describe the two
   ends of one segment, not two arms pointing away from each other or two claims on
   the same boundary.

   The two boundaries may cross by up to 50 bases and still count, because
   microhomology at the junction is a handful of bases and each boundary is a median
   with jitter of its own, so a very short insert can read as a slightly negative
   interval. Beyond that a negative interval is not a short insert: two clipped pieces
   facing outward from one stretch of genome is what a ligation chimera looks like, and
   there is nothing between them to be the segment. `BRACKET_TOLERANCE` is where that
   line sits: 50 bases (the signed span `bridge_span` may be as low as -50; `bracket`). It is a
   benchmark-guided value: in the code's words it "was set from internal measurement (private
   validation record)", and the derived rule planned to replace it is "the largest junction
   microhomology plus twice the boundary placement's uncertainty" (FUSION_FILTER.md,
   "Benchmark-guided thresholds"). *Change after v0.1.16:* it was 1,000, "which is not
   microhomology by any reading and let outward-facing chimera pairs through as if they bracketed
   something".

Each breakend chains at most once. Candidate bridges are taken greedily in this order:
self-placed before sequence-placed (B5c, next), then the weaker arm's independent molecules
(descending), then the bracket's distance (ascending), then the breakends' order, so a stronger
pair of arms is settled before a closer one. Same-gene breakend pairs are never fusions and are left as breakends.
Chains of more than one bridging segment (A → seg1 → seg2 → B) are out of scope for
v1: each additional hop multiplies the artifact-pairing surface, and the two-junction
case is the need that motivated this.

**Observed and inferred.** A bridged call is two read-supported breakends plus a
reference-based inference, and the two parts do not have the same standing:

- *Observed*, per arm: a gene-side junction (the consensus k-mer wall), the independent
  molecules carrying it, and where its foreign tail places and which way it runs — placed by
  the route `placement` names.
- *Inferred*: that one derivative carries the reference between the two placements. No read
  spans the segment (each read crosses one junction, gene to foreign), so its sequence and its
  length are the reference's; `bridge_span` is the length of the reference segment between the
  two placements (signed: 0 when the arms abut, negative when they cross), not a measured insert. The two arms are never
  observed on one molecule — chaining pairs two clusters by geometry and links no reads. No
  5'/3' order is computed for a bridged call. And a tail's uniqueness is only as wide as its
  route checked it: a k-mer-placed tail (`kmer`, the default route) rests on k-mers that each
  occur once in the genome, while a sequence-placed tail (`partner-seq`, B5c) was found unique
  only inside its partner's bracket window and never checked against the rest of the genome.

Every output says which is which: the HTML report states each bridge's observed and inferred
parts and draws the inferred segment dashed; the VCF's `KS_BRIDGE_SPAN` is described as the
length of an inferred segment, and the `##kintsugi_bridged=` header line states the assertion with the run's `--bridge-max-span`
(docs/VCF_OUTPUT.md, "What a bridged record asserts").

### B5c — sequence-corroborated placement (experimental, off by default)

An arm can end up unplaced beside a trusted partner because its foreign consensus is too
short, or its k-mers do not vote for one locus. Detected at the right wall with the right
straddle, floors cleared, and nothing placed.

The arm still carries its straddle sequence. It is
the novel run as spelled in the junction reads, and its foreign end is the first (up to
k−1 = 22) bases of the inserted segment. The partner's trusted placement says where that
segment lies to within `--bridge-max-span`. So chaining asks the reference (`--reference`)
directly: do the 18 bases at the straddle's foreign end (the core, `PARTNER_SEQ_MIN_MATCH` = 18)
occur **exactly once**, counting both strands, inside the window the partner brackets? The window
is the reference from the partner's foreign boundary minus (`--bridge-max-span` +
`BRACKET_TOLERANCE`) to the boundary plus the same, 2 × 25,050 + 1 = 50,101 bases at the defaults
(fewer at a contig end; `reduce_and_chain`; *change after v0.1.16:* about 52 kb, when
`BRACKET_TOLERANCE` was 1,000). A core
that is absent from the window, or occurs in it more than once, places nothing, even where a
longer piece of the foreign end would be unique there. A unique core is then extended base by
base toward the gene while the reference agrees, to at most k−1 = 22 bases and never the whole
straddle (`place_by_sequence`; a straddle of 18 bases or fewer is not tried). The code's reasons:
the straddle's foreign portion is at most k−1 bases, "so this asks for nearly all of it" (18);
and k−1 is "the longest foreign stretch a novel run can carry, so a gene-side base that happens
to agree with the reference flank cannot stretch the match past the insert's edge" (the cap). A
hit fixes the foreign boundary (the piece's junction-adjacent
base) and the direction the segment extends (from which strand matched and which end of
the straddle is foreign); the placement must then pass the same span, facing and
panel-exclusion tests as any bridge. The whole straddle is never accepted: if all of it
is reference sequence at the partner's locus, there is no junction with the gene there.

The case it is written for: an arm that sits at the true wall with a few molecules and
too little foreign sequence to place itself, while its straddle carries an exact match of
twenty-odd bases at the insert's edge. Its floor (`--bridge-min-verified-arm-molecules`)
is its own because the evidence is of a different kind: an exact, window-unique match of
the arm's own novel sequence at the one locus the partner already fixed. An 18-mer
occurring by chance in a ~50 kb window on either strand is a ~1e-6 event per (arm,
partner) test, before the geometry tests.

Guards: one arm must have placed itself; the arm placed by sequence must have a consensus
wall, so that once placed it is a PASS arm like any chained one; gene-capped arms are not
candidates;
self-placed bridges are settled first (rank 0, before these at rank 1). The breakends TSV
discloses the route as `placement` = `partner-seq`.

**Off by default** (`--bridge-min-verified-arm-molecules 0`). Run as a general search over
every unplaced arm it is not safe: it places background arms as well — clusters of
hundreds of molecules whose straddles are poly-A,
tetranucleotide-repeat or Alu fragments, matching once in a ~50 kb window by chance. It
would need a sequence-complexity gate on the foreign end before any default. Kept as an
opt-in for the case it does describe: a straddle whose foreign end is unique sequence.

### B5b — partner-corroborated placement (removed)

B5b placed an arm that could not place itself where at least two of its reads' SA
entries (at any mapping quality above zero), and at least one in twenty of them, agreed
with the segment a trusted partner bracketed. Its companion, the SA-split sub-breakend,
split an unplaceable cluster into groups of reads whose SA entries agreed. Both read
the aligner's split-read decisions, and both were removed with the rest of the
aligner's inputs. The cost is known and deliberate: an arm whose own foreign consensus
does not place, and whose partner could have corroborated it through low-quality split
alignments, is now unplaced. The replacement under consideration partitions such a
cluster by its members' own foreign sequence and places each part by its k-mers; it is
not implemented.

### Second-pass credit for breakends (design; NOT implemented)

**Not implemented.** No breakend or named-breakend path calls the second pass: it runs on
pair contigs only (`second_pass::run`, called once, from `fusions/mod.rs`), and
`breakends.rs` lists "second-pass recruit credit" among what is deliberately not there yet.
A breakend's support floor counts its own molecules and nothing recruited. What follows is
the design, kept as rationale.

A breakend contig has a junction and therefore a C track. The junction-run and spanning
rules, flood cap, min-block, dedup and disclosure machinery in `second_pass.rs` would
generalize from pair contigs to breakend contigs without modification of the rules — only of
the contig set handed in — and recruits would credit the breakend's support floor exactly as
they credit a pair contig's.

## The verdict

One function, `Breakend::verdict` in `breakends.rs` (the TSV, the report and the evidence BAM
all read it), checked in this order:

- `lowfrag`: fewer independent molecules than `--breakend-min-molecules` (not written to the
  TSV; the number of such clusters is logged only when `--fusion-breakends-output` is given,
  since the log line is written with the TSV; B2);
- `panel-overlap`: the foreign boundary lies in an indexed gene's transcript span ± 1 kb (the
  breakend's own gene included; see Chimera gates, 3);
- `local`: the foreign boundary within 2 kb of the breakend's own wall;
- `unplaced`: no trusted placement;
- `unwalled`: no consensus wall (Chimera gates, 2b);
- `gene-capped`: beyond the gene's `--breakend-max-per-gene`;
- otherwise `PASS`.

The two distances are fixed in the code (`annotate_place`). The ± 1 kb pad is written inline, with
no reason given for 1 kb. `LOCAL_MAX_DIST` = 2,000 bases is described, not justified: a boundary
"this close to the breakend's own gene wall is a local event (an insertion allele, a messy locus),
not a fusion breakend arm". The named path uses the same two values (Named breakends, The wall,
again).

There are no purity, marker or recruit terms: those were the design, not the code.

- A **bridged fusion** needs the B5 geometry and two arms at the detection floor. A
  self-placed arm must be eligible (placed by itself, consensus wall, not local, not in a panel
  gene, within its gene's cap) and carry at least `--bridge-min-arm-molecules` (default 4). With
  B5c on (`--bridge-min-verified-arm-molecules` > 0, off by default), one arm may instead be an
  arm that is not eligible, placed by sequence in its partner's window: that arm is held to
  `--bridge-min-verified-arm-molecules` instead of the arm floor, must have a consensus wall
  (*change after v0.1.29*, docs audit A3-21: it needed none), needs no cap rank, and its new placement must lie outside every indexed gene's span ± 1 kb; it is then
  marked not local without a distance test. Its verdict, once it chains: the sequence placement
  replaces its own and its `panel-overlap` is cleared with `local`, so `Breakend::verdict` gives
  `PASS` (before, an arm without a consensus wall chained and read `unwalled` beside its bridge's
  `bridge_id`); being ineligible it holds no cap rank and is never `gene-capped`.
  There is no evidence pooling across the two junctions: a strong J1 cannot drag a
  noise J2 over the floor. Two independently-passing junctions that bracket one
  segment is the claim; each half must stand alone.

## Chimera gates

These gates are why breakends do not reopen the chimera door. Recurrent chimera families — the
artifact class the pair-side gates exist for — also
produce gene::foreign junctions, so breakend *detection* will see them. Chaining is
gated to keep them out of fusion calls:

1. **The pairing requirement is the core mechanism.** A chimera junction is a lone
   edge; a bridged fusion needs two independent junctions, in two different genes,
   whose foreign ends land within a small interval in bracketing orientation. Two
   unrelated artifacts satisfying that jointly is geometrically rare, and each half
   still has to clear its own molecule floor.
2. **A per-gene breakend cap** (`--breakend-max-per-gene`): each gene enters
   chaining with at most N breakend clusters, ranked by independent molecules (ties
   in output order). Only eligible breakends are ranked (at the detection floor, placed, with a
   consensus wall, neither `local` nor `panel-overlap`; `reduce_and_chain`), so an ineligible
   breakend takes no slot. N is 6 by default, and `--breakend-max-per-gene 0` turns the cap off;
   neither the code nor `--help` gives a reason for 6. The rest stay in the breakend TSV as
   `gene-capped`, never fused. A rank rather than a veto: a hub's chimera residue
   is bounded to N pairing attempts, but the gene's real junction still chains
   when it ranks.
2b. **A consensus wall** (`unwalled`): a self-placed arm chains only if it has a gene-side wall
   (B3a) and at least half its straddle cluster's molecules have their own wall there (the breakends
   TSV's `n_wall_molecules` and `n_cluster_molecules`; an arm placed by B5c needs no consensus
   wall, and shows `unwalled` beside its bridge when it has none, The verdict;
   *change after v0.1.28, audit 8 G1-3*: the
   guard counted reads, so PCR copies of one molecule at another wall could void a family most
   molecules support; *change after v0.1.28, audit 7 C7-017*: the line was 10%, set between
   development cases, and is now 50%, the floor a true junction's molecules imply at the
   smallest arm a bridge takes; see "Benchmark-guided thresholds" in FUSION_FILTER.md). Repeat-family blocks
   carry the straddle k-mers by the hundred molecules while a handful of reads leave
   the gene at a common base; their
   wall is a minority report and their few-member consensus places somewhere
   random. They are a large fraction of the eligible arm surface, they filled the
   cap ahead of real arms at low input, and every false bridge seen had one for an
   arm, while no true-bridge arm sat anywhere near the threshold. The measurements
   that chose the 10% are in the private validation record, not here; the 50% that replaced it
   is the floor stated in FUSION_FILTER.md, "Benchmark-guided thresholds".
3. **Panel-overlap demotion**: a foreign boundary that lands inside an indexed gene's
   transcript span ± 1 kb is not chained. In another gene it means pass 1 should have formed
   the pair (the direct pair machinery, with its full filter stack, owns that claim); in the
   breakend's own gene it is an intragenic event. The breakend is reported as
   `panel-overlap`, the gene named. The test needs a strand-annotated fusion index (the
   transcript spans it records), and chaining refuses to start on an index without strands
   (`fusions::detect_fusions`; *change after v0.1.27, audit 7 C7-067:* on such an index no
   breakend was demoted this way, and nothing said so).
4. **Genotypability**: a breakend's straddle k-mers are a genome-novel signature, and the
   genotype tool monitors a bridged call by them (`genotype::signature::derive_bridges`). Only
   the breakends TSV's `bridged` rows are genotyped: a lone breakend is not ("not a fusion
   claim to monitor", in the code's words). Each arm of a bridge is a signature of its own,
   cut from the arm's molecule consensus (`arm_seq`, the k-mer windows covering
   `arm_junction`) or, when that has no usable window, from its representative straddle
   (`straddle_seq`, the windows covering `straddle_junction`) when a majority of its molecules
   confirmed it; an arm with neither leaves the bridge unassessable, with the reason. The two
   arms are scanned separately and never pooled, and the bridge reports the weaker arm
   (`genotype::weaker_arm`): "a bridged claim is only as strong as its weaker junction".
   Control subtraction applies to each arm unchanged.

## Named breakends (`--breakend-names`)

A bridge needs two breakends. A breakend whose foreign side is **another panel gene's repeat
sequence** — an Alu, say, inside the partner's intron — has one: the partner side carries no
indexed k-mer (the index keeps only genome-unique k-mers), so no read names two genes and the
pair path cannot see the fusion, and the placement routes above cannot place a repeat. The
breakend's own reads still carry the answer when the repeat copy at the partner is *different
enough* from every other copy in the genome. Naming asks exactly that question, from sequence
only, and names the partner when the answer is certain.

Before naming, such a breakend is what the VCF calls a single breakend: one placed side and an
unknown partner (VCF 4.2 §5.4.9). A named one has both sides placed, and the VCF writes it as a
mate pair (`NB<n>:0` at the gene wall, `NB<n>:1` at the partner), not as a single breakend.

**Candidates and clusters.** Naming makes a sweep of its own over the input (not B1's): every
calling record not claimed by the pair path, at least k + 8 bases long, is decoded to its
bases as sequenced and assigned to genes by its index k-mers. A read with one anchored gene (at
least 3 of that gene's index k-mers, and fewer than 3 of any other gene's) gets
a sequence-defined wall on each end that has bases past the gene: from the outermost k-mer of the
gene's modal collinear run, the read is compared with the gene's reference base by base, over
the rest of the read (*change after v0.1.28:* the walk stopped 160 bases past that k-mer, a
cap with no recorded reason, which on a longer read misplaced the wall), and the
wall is the maximum-likelihood change point between "gene continues" (a base matches with
probability 0.99) and "foreign" (0.25). A read is a candidate when a genome-novel straddle run
of 8 to 3k k-mers sits within 25 k-mer positions of the gene block on a side with at least 8
foreign bases past its wall (B1's run rules, with the tie difference B1 notes). The anchor (3)
and the block (8) are `--min-anchor-kmers` and `--breakend-min-straddle-block`, read by both
routes (*change after v0.1.29:* the named route fixed them at those values, so the two routes
differed as soon as either flag moved).

Cross-gene technical novelty is then struck as in B1: a novel k-mer in the named candidates of
more than 2 genes (`CROSS_GENE_MAX` = 2) is removed from every candidate, and a candidate left
with fewer than 8 novel k-mers is dropped (no log line counts this on the named path). The
candidates are sorted by (gene, smallest novel k-mer, the read's bases as sequenced, read name),
in the code's words because groups "are numbered, and their walls merged, in this order, which
must not depend on what the reads are called", and grouped by B2's window rule
(`union_by_straddle_windows`) with the window fixed at 8. There are no wall families on this
path. Groups are then merged as in B3b, but by a rule of their own (`named::build_clusters`): a
group's wall is the lower median of its members' walls on the contig and side most of them
share (ties: the greater contig and side), its straddle is its longest member straddle, turned
gene-left, and two groups of one gene, contig and side whose walls lie within 2 bases merge when
their straddles overlap (suffix/prefix, or containment) by at least 15 bases with at most one
mismatch: B3b's own test (`breakends::wall_merge_overlaps`, its constants; audit 7 C7-014), so a
read whose straddle carries one sequencing error near the junction joins its junction's group.
*Change after v0.1.29 (docs audit A3-26):* this path required an exact overlap, from its own
copies of the 2 and the 15, so such a read stayed a group of its own and could split a junction's
molecules below the naming floor.

**The tail.** Before any tail is built, a cluster whose members carry fewer distinct tags plus
untagged fragments than `--breakend-name-min-molecules` (default 4) is dropped: it could not
reach the support floor. It has no row in the named TSV; the log's `n_kept` counts the clusters
kept. In each kept cluster, the members at the modal wall (the wall the most molecules hold),
oriented gene-left, are piled up from the first foreign base while at least 2 molecules vote and one
base has the most votes (a molecule votes the base a strict majority of its reads carry; a tie
for the most stops it, audit 7 C7-056). A molecule is a read's tag, else its fragment, the key
the walk uses; before v0.1.29 each read voted, so two copies of one molecule could seed a base
(audit 8 G5-1). The gene-side pileup behind the wall refinement counts the same way. The seed
is then walked outward over every read of the
member fragments: a base is appended when its k-mer is in at least 2 molecules and in more than
the other three bases together. The 2 is one constant (`DEPTH` = 2, "Molecules that must vote for
a pileup base") for the seed, the walk and the coverage rule (Junction-consistent support, below);
the code gives no reason for 2.

When the members at the modal wall cannot seed a tail (no base shown by 2 molecules at one exact
wall: typically each wall is held by one member, as where reads end inside partner homology),
or the tail they seed is shorter than the placement floor (Placement, below), the members on the
side most of them leave the gene by are re-cut at the one of their walls whose re-cut keeps the
most of them (ties: nearest the gene) and piled up there (`recut_seed`), and the longer of the
two tails is kept (ties: the modal one). The junction's wall span (Junction-consistent support,
below) then reaches the farthest member wall the seed was piled from (*change after v0.1.27,
audit 7 C7-006:* such a cluster was skipped with no row, count or reason; the too-short case is
fix review F5-4). A kept cluster that yields no seed either way is a `no_seed` row of the named
TSV (`n_no_seed` in the log).

**Placement.** The tail is placed the way a breakend's foreign arm is: by the modal diagonal of
its k-mers, trusted when at least 3 k-mers lie on it and they are at least 80% of the k-mers
observed anywhere. First by its sampled genome-unique k-mers (`--reference-positions`); a tail
that rule cannot place — a repeat-derived tail, the case naming exists for, has no genome-unique
k-mer — by the same rule over the occurrences of ALL its k-mers in the panel's gene bodies
(transcript span ± 1 kb), repeats included, where the true locus is the one every k-mer agrees
with. Placement only proposes a locus; that nothing else in the genome is as close is the
certificate's question, below, and the certificate alone decides the name, whichever route
proposed it. In practice the panel route proposes the named tails: a tail carrying a panel
gene's genome-unique k-mers puts two genes in its read, which the pair path claims. Every
k-mer votes, not the first one, so a few untemplated bases at the junction or a mismatch in the
tail's first 23 bases no longer hide the event, and a tail that still cannot be placed is a
disclosed `unplaced` row of the named TSV — when it is long enough to have been placeable: a
trusted placement needs 3 k-mers, so a tail shorter than `k + 2` bases (the placement floor, 25
at k = 23; provenance records it as `breakend_name_placement_floor`) is a `short_tail` row of the
named TSV and is counted in the log and in qc.json (`breakend_name_short_tails_below_k`,
`breakend_name_short_tails_below_floor`) (*change after v0.1.27, fix review F5-4:* such a tail
was only counted, with no row).

**The wall, again, and the partner.** The sequence-defined wall compared the read with the
gene's continuation only, so partner sequence similar to that continuation (an Alu joined to an
Alu) kept it rising through the homology. With the tail placed, the junction is segmented
against both references at once: the gene's continuation, and the partner's reference along
the placed diagonal, base by base over the gene-side bases the wall model read (from the
outermost collinear gene k-mer) and the placed tail. The maximum-likelihood segmentation is
gene, then untemplated (any base), then partner (a base a reference explains matches it with
probability 0.99, the wall model's own scores). The gene's last base is the wall; bases both
references explain equally (exact microhomology) leave it anywhere in `wall_lo`..`wall_hi`, the
point at the end that gives them to the gene; the untemplated bases are `untemplated_len`; the
partner's first base is `P`. If the wall moved, the tail is re-cut there and everything after
this point — the partner gene, the junction test, the named stretch, the certificate — reads
the re-cut tail (two steps, in that order: the first wall finds and places the tail, the second
is the one reported). The partner locus `P` is that first base. A tail must not
sit within 2 kb of its own wall (a local event) and must not fall in its own gene's body (its
transcript span ± 1 kb, `BODY_PAD`); one whose `P` is in no panel gene names nothing. The 2 kb
(`LOCAL_MAX_DIST` = 2,000 in `named.rs`) and the 1 kb (`BODY_PAD` = 1,000) are the breakend
path's values (The verdict), and `named.rs` gives no reason for either. These
tails have no row in the named TSV: the log and qc.json count them
(`breakend_name_placed_local_or_own`, `breakend_name_placed_not_panel`). The named stretch is the
tail's longest exact stretch at `P` (an isolated mismatch splits it). The certificate (below)
cuts it into `m` disjoint 12-mer seeds (`m` = `--breakend-name-margin`), so it must be at least
max(24, 12 × `m`) bases long (`ell_min`:
24 at `--breakend-name-margin 2`, 36 at 3); a junction-consistent named tail `S` (below) shorter
than that is a `short` row, never scanned (*change after v0.1.27, audit 7 C7-057:* the floor was
24 at either margin, so at margin 3 a tail of 24 to 35 bases was reported `cert-fail`, though no
other locus had been looked for).

**Which gene.** The partner is decided by the annotation at `P`, body first: the gene whose
*unpadded* annotated body (its transcript span as the index records it) holds the tail's first
base at `P`; only when no body holds it, the gene whose 1 kb padding does. Two genes that both
hold it (overlapping bodies, or a position only in two paddings) are a tie the annotation cannot
break, and the call is named `GENE1/GENE2` in genomic order — never one of them by gene index.
Such a call has a 5'->3' order only when the tied genes share a strand; otherwise its order is
`strand_unknown`.

**Junction-consistent support.** A cluster is a union of reads that share novel k-mers, which is
not the same as sharing a junction: a sample variant beside the wall, or shared foreign
novelty, welds different junctions together. So support counts only fragments that **carry the
named junction**. The records that can carry it are those whose own sequence-defined wall lies
in the junction's wall span: from `wall_lo`..`wall_hi` to the farthest member one-sided wall on
the seed's contig and side, both ends included (*change after v0.1.27:* to the modal wall, so at a
few molecules one more read sharing a short read's wall made that the modal wall and left the
reads walled beyond it out: more evidence removed the call). Under partner homology the one-sided wall follows each read's own gene score,
so a read that ends inside the homology walls short of the modal wall; it is the same junction
and counts (C6-012; before, only records at the modal wall did). Each such record is re-cut at
the reported wall by its own distance to it, and is kept only when at least 8 bases lie past
that wall (`--breakend-min-straddle-block`, B1's rule for a qualifying side; `recut_at_named_wall`). Each kept record
is then extended by its fragment's other reads that place no wall here: where a mate, in either
orientation, starts with the record's last 30 or more bases exactly (`MATE_OVERLAP` = 30; the code
gives no reason for 30), the mate's bases past them are appended, because "the fragment is one
molecule, so its two reads are one sequence" (`extend_by_mates`); only the bases grow, and the
molecule count below still reads each record's own extent. The re-cut records are piled up again
from the wall, and a fragment carries the junction when one of them agrees with the tail for `n_i`
bases in the maximum-likelihood sense (match 0.99 against the chance agreement `p0_i` of two
unrelated sequences with these base compositions; a match scores `ln(0.99 / p0_i)`, a mismatch
`ln(0.01 / (1 - p0_i))`, an `N` nothing), or for its whole tail when shorter. `p0_i` is the sum over
the four bases of the product of the base's frequencies in the record's tail and in the tail's
longest exact stretch at `P` (the whole tail when it is unplaced or has no such stretch), held to
between 0.001 and 0.98 (`chance_agreement`; the code gives no reason for the bounds). `n_i = max(8, ceil(8 ln 4 / -ln
p0_i))` (`carry_min`: "`min_block` bases at the uniform null, re-derived under the
composition-matched null so the false-carry probability stays 4^-8") keeps the probability that an
unrelated tail passes at 4^-8, the level the 8-k-mer block floor stands for, under the null the
score actually uses, and never asks for fewer than 8 bases; low-complexity tails (where unrelated
sequences agree often) need proportionally more agreement. Support is the
number of independent molecules among the carrying fragments: the smaller of distinct sequenced
UMIs and distinct junction-relative whole-fragment extents (the carrying reads' extents widened
by the fragment's other reads where they place on the junction's arm, RPT-5) — never the read
name, which a consensus
caller fills with the aligner's coordinates. Every pileup base must also be shown by at least 2
carrying molecules whose own base agrees; the tail is cut where that fails. The named tail `S`
is the longest stretch of the (possibly cut) tail that is the reference at `P`.

**The certificate.** `S` is the reference at `P`. The partner is named only when every other
place on the nuclear primary contigs (1-22, X, Y; chrM is not scanned) is at least `m` edits (substitutions, insertions, deletions) from
`S` (`--breakend-name-margin`, 2 or 3). A molecule population whose true source is another copy
`Q` is then misnamed only if every molecule carries errors at `m` or more specific bases that
turn `Q`'s bases into `P`'s. The check is exact and exhaustive by pigeonhole: cut `S` into
disjoint pieces; one edit touches at most one piece, so a copy within `m - 1` edits carries
some pieces intact. If `m` disjoint pieces are genome-unique 23-mers listed AT `P` in the
positions sidecar, no other copy exists and `S` passes without further work. Otherwise (a
repeat-derived tail) the reference is scanned once for the `m` rarest disjoint seeds of every
remaining tail and each occurrence is verified by a banded edit distance of `S` against the
genome window it implies (band ± 3 bases, `BAND` = 3, "exact for up to 2 edits" in the code's
words). An occurrence on `P`'s own strand that starts within 2 bases of `P` is `P` itself and is
not checked (`SELF_SLOP` = 2; the code defines it and gives no reason for the value). A tail
whose `m` chosen seeds together occur more than 100,000 times is rejected unverified, as
`high_copy` (`MAX_HITS` = 100,000; the code's reason is that this "can only cost a name, never
add one", none for the value). Nothing is precomputed for this. Every name reports
the margin it holds, and a name that holds at 2 but not at 3 is flagged thin.

**What it is not.** A named breakend is not a bridge arm: it takes no per-gene cap slot and never
chains. It is a call of its own class (`named_breakend`), reported in the calls parquet and TSV
(one row per gene pair, merged with any pair-path row of the same pair) and the VCF with its
margin. The named-breakends TSV (`--fusion-named-breakends-output`) has a row for every tail
taken to a verdict, and a `no_seed` or `short_tail` row for a kept cluster without a placeable
tail, but not every cluster or tail has one: a cluster dropped at the tag pre-floor (The tail;
the log's `n_kept`), and a placed tail that is local, inside its own gene's body ± 1 kb or in no
panel gene (The wall, again; counted in the log and qc.json), have none. It
cannot name a partner whose repeat copy has a near-identical twin elsewhere: that is the limit of
what the reads can say, and the certificate is how the caller knows it.

## Outputs

*Design draft, not what was built.* The breakends TSV's columns, the calls parquet/TSV rows and
the VCF records are specified in docs/OUTPUTS.md. There are no breakend contigs in the contigs
FASTA (the HTML report's pileups draw a display-only assembly per bridge arm and named breakend),
no anatomy over a bridge, and the evidence BAM marks breakend and named-breakend members with
`BK`, not an extended `XC`. The draft's `breakends.tsv` is the breakends TSV, written only when
`--fusion-breakends-output` names a file; the genotype tool reads it as Chimera gates, 4
describes, not as the draft's last bullet says. The draft list follows for its rationale.

- **`breakends.tsv`** (new): gene, contig id, junction position in contig, gene-side
  breakpoint estimate, foreign placement (chrom/pos/orientation, sources, fragments
  placed) or `unplaced`, n_span / n_independent / n_recruited, flood status, verdict,
  and — when chained — the bridged-fusion id.
- **Calls parquet / TSV**: a bridged fusion is a call row with `bridged` in
  `call_classes` and its `BR<n>` id, weaker-arm molecules and span in the `bridge_*`
  columns (merged into the pair-path row when the pair path also saw the gene pair). On a
  row the pair path never saw, the support columns show the *minimum* of the two
  junctions' counts (the claim is only as strong as its weaker junction), with both
  halves' full counts in `breakends.tsv`. Schema: docs/OUTPUTS.md.
- **Contigs FASTA**: breakend contigs included, verdict-stamped like every contig.
- **Anatomy** (`anatomy.rs`): decomposition extends from two reference windows to
  three (gene A, bridge interval, gene B); `anatomy_chain`/`anatomy_detail` already
  render multi-segment chains.
- **Report**: a breakends section, and bridged calls rendered with the bridge segment
  explicit in the ribbon.
- **Parquet**: breakend records beside `FusionRecord`, and every new flag's value in
  the provenance key-value metadata.
- **Evidence BAM**: breakend supporting fragments tagged with the breakend id, the
  `XC` composition convention extended (`A+C`, `C-only`; there is no B).
- **genotype**: consumes bridged calls with no changes to its rules — a bridged
  fusion's signature is the union of its two junctions' straddle signatures, each
  derived exactly as today. (As built, the two junctions are two signatures, scanned
  separately and never pooled, each kept to its windows over its junction, and the weaker arm
  decides: Chimera gates, 4.)

## CLI

*Design draft.* The flags as built, with their defaults, are in `kintsugi fusions --help`
(`--breakends` takes `true`/`false` and is on by default when `--reference-kmers` is given;
the chaining floor `--bridge-min-arm-molecules` and the placement and naming flags are not
listed here).

```
--breakends <auto|true|false>        default auto: on when --reference-kmers is
                                     supplied (the second pass's tri-state pattern)
--breakend-min-molecules <N>         independent-molecule floor per junction
                                     (default: same value as --min-contig-molecules)
--breakend-min-straddle-block <N>    shared novel k-mers to co-cluster (default 8)
--breakend-max-per-gene <N>          chaining flood cap (default 6)
--bridge-max-span <BP>               foreign-loci bracket ceiling (default 25000)
```

All stamped into provenance; defaults doctrine applies — the defaults are
the configuration, and `auto` means the feature is part of the standard result the
moment its required input is present.

## Determinism and cost

- **Determinism.** The breakend and named-breakend outputs are under the promise of
  docs/CONFIGURATION.md, "Determinism", and its scope. Within the breakend path: the B1 sweep is one
  sequential pass in record order and candidacy is a per-read predicate; candidates sort before
  grouping (B2); a merged group is keyed by its smallest member and clusters are taken in that
  order; breakends are numbered after a sort by (independent molecules, descending; gene name;
  wall position); and chaining's proposals are sorted by (rank, the weaker arm's molecules
  descending, bracket distance, the two breakends' order) before the greedy pass. There is no
  sharded breakend scan (the design's "sharded scans merge candidate lists in shard order"
  describes nothing in the code). The cross-process byte-identity test requests both TSVs
  (`tests/call_rows.rs`, `every_output_is_byte_identical_across_processes_under_the_defaults`,
  at `--threads 4`).
- **Passes over the input.** Chaining reads the input (the BAM, or the unaligned BAM a `--fastq`
  run imports its reads to) twice: the B1 sweep, and, when there is any cluster, a pass that
  collects every calling read of the clusters' member fragments for the whole-fragment count
  (`whole_fragment_counts`). Naming reads it once for its own candidates and, when a cluster
  passes its tag pre-floor, once more for those clusters' fragments (`named::run`). With
  `--reads-output`, writing the members into the evidence BAM reads it once more
  (`write_evidence`). Within the B1 sweep the reference filter is consulted (`novel_runs`) only
  for a read with one anchored gene and room for a tail beside its gene block (rule 2), so a read
  the gene's k-mers cover costs a gene assignment and no filter lookup; the design's "Pass-1
  overhead is bounded by the rule-2 gate" put this sweep inside pass 1, which it is not. The
  named certificate scans the reference once for every tail that needs a scan (The certificate).
- **Inputs.** The breakend path needs no extra gene padding. It reads the k-mer positions and
  gene spans the fusion index stores, and chaining and naming refuse an index without gene
  strands (Chimera gates, 3). It needs two inputs the pair path does not: the positions sidecar
  (`--reference-positions`, built by `build-reference-positions`), a new artifact required
  whenever chaining runs since v0.1.17 (`aad08ee`; docs/ALIGNMENT_FREE_BREAKENDS.md) and by
  naming, and `--reference`, which the wall (B3a), the boundary (B4) and the certificate read.
- **Memory.** Every candidate carries its
  read's bases, its straddle k-mers and a qname from B1 to the end of the breakend pass (the
  foreign consensus needs the bases), and the whole-fragment count holds every read of the member
  fragments. Naming holds every record its sweep keeps (one anchored gene and a straddle-shaped
  novel run), with its bases, and the kept clusters' fragment reads. A single-molecule cluster is
  dropped at reduction; a
  cluster below `--breakend-min-molecules` is kept as a breakend with no consensus, placement
  or arm, and is counted in the log, not written (the count is logged only when
  `--fusion-breakends-output` is given). (The design had Phase 1 measure the candidate rate
  before anything defaulted on: Phasing and validation.)

## Scope limits

- **Insert shorter than a read**: the read reaches both genes → pass 1 forms the
  pair; the existing machinery owns it. Breakend mode targets inserts from read-scale
  up. In the overlap zone both mechanisms may fire; the direct pair wins (Chimera gates, 3).
- **Unplaceable foreign arms** (deep repeats, a foreign consensus with no trusted
  k-mer placement): breakend emitted, no fusion call. Honest under-call, disclosed in
  the TSV.
- **Multi-segment bridges**: v1 chains exactly two breakends. The breakend TSV
  contains everything a later multi-hop chainer needs.
- **Gene-internal novel junctions** (one gene both sides): out of scope — that is an
  intragenic SV, not a fusion; the cluster is visible in `breakends.tsv` as
  `panel-overlap` (its foreign boundary inside its own gene's span ± 1 kb) or `local`
  (within 2 kb of its wall), never chained. There is no `same-gene` verdict. The `panel-overlap`
  test reads the transcript spans a strand-annotated fusion index records, and chaining refuses to
  start on an index without them (Chimera gates, 3), so every run that chains applies it. A
  cluster whose foreign side does not place is `unplaced` instead. With B5c on, an ineligible arm,
  a `panel-overlap` one included, can still be placed by sequence in a partner's window and
  chained, but only at a placement outside every indexed gene's span ± 1 kb (The verdict).

## Phasing and validation

*Design plan, now history.* The phases did not ship one by one: detection and chaining shipped
together in v0.1.10 (`401e9cd`), on by default only when the reference k-mer filter and the
breakends TSV were both given. Since v0.1.18 (`97747b9`) chaining and naming are on whenever
`--reference-kmers` is given, whatever outputs are requested (`fusions::detect_fusions`), and
docs/CONFIGURATION.md states them as part of the default configuration. The cross-process
byte-identity test covers the breakend outputs (Determinism and cost). Phase 2's second-pass
credit was not built (Second-pass credit for breakends). The validation measurements are in the
private companion (docs/ALIGNMENT_FREE_BREAKENDS.md, "Validation"). The plan follows as written.

1. **Phase 1 — breakends only.** B1–B4 behind `--breakends`, `breakends.tsv` output,
   no chaining, no effect on calls. Measure candidate and cluster rates across the
   internal validation set; confirm the flood cap's default; unit tests on synthetic
   reads (constructed gene::foreign junctions with 0–12 bases of microhomology,
   error-tail negatives, index-edge negatives).
2. **Phase 2 — chaining.** B5 + verdict + outputs + second-pass credit. Integration
   test on a synthetic derivative built from reference segments (gene A + inserted
   segment + gene B) at several depths; and, in the private harness, a specimen
   carrying an independently confirmed insertion-bridged event, with every control
   required to produce zero bridged calls.
3. **Phase 3 — default-on.** After the determinism test extends to breakend outputs
   and the full internal matrix is clean, `auto` ships as the default, documented in
   CONFIGURATION.md with the same version-gate treatment as every default behavior.

## Decisions and open questions

Decided in the code (the design's questions, as asked, follow each answer):

- **Floors.** The detection floor `--breakend-min-molecules` defaults to the pair-contig floor
  (unset, the value of `--min-contig-molecules`, 3 by default; `fusions::detect_fusions`), and
  the chaining floor sits above it: each arm of a bridge needs `--bridge-min-arm-molecules`
  (default 4; v0.1.17, `0ddc9ae`, whose `--help` gives the reason: a false bridge is two arms
  "each at the thinnest evidence detection accepts"). A named breakend needs
  `--breakend-name-min-molecules` (default 4). The design asked: should breakend support floors
  sit above the pair-contig floor? A single junction
  is inherently one-sided evidence; the bridged verdict's both-halves rule may be
  sufficient, but Phase 1's measured cluster rates should decide.
- **The breakends TSV.** It is written only when `--fusion-breakends-output` names a file, and
  chaining runs whether or not it does; there is no `--emit-breakends`. The design asked
  whether `breakends.tsv` should always be emitted when the feature is on, or only
  under an `--emit-breakends` twin of the existing emit flags. Leaning always-on:
  the TSV is the disclosure surface for everything the chainer declined to fuse.

Open:

- `--bridge-max-span` default: 25 kb (the design's first guess was 100 kb). The right
  ceiling trades insert-size coverage against random-pairing surface, which grows linearly
  with it; it should keep coming out of the foreign-placement distributions.
