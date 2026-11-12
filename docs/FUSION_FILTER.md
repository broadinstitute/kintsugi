# How the fusion filter decides

`kintsugi fusions` assembles each candidate gene pair's supporting reads into contigs,
then judges **each contig**. A contig is what asserts a fusion; the gene pair is not.

The pair path's verdict for a gene pair, `pair_filter` in the calls parquet and TSV and in the
junction TSV, is a rollup of its junctions' contig verdicts: see "The pair verdict is a rollup"
below. The calls parquet's `filter` is the verdict of the CALL, across call classes: it equals
`pair_filter` when the pair path carries the call (`call_class` `pair`), and it is `PASS` when a
bridged or named-breakend call carries it, whatever `pair_filter` says ([OUTPUTS.md](OUTPUTS.md),
Calls parquet: `filter`, `call_class`, `pair_filter`). The VCF's `FILTER` is described in
[VCF_OUTPUT.md](VCF_OUTPUT.md).

Terms of art (claimant, observation, footprint, wall, recruit, marker and the rest) are defined in
[GLOSSARY.md](GLOSSARY.md); this page names the glossary entry where it first leans on one. Two
kinds of label recur in the change notes. Audit identifiers (`audit 7 C7-003`, `fix review F1-1`,
`CRIT-2`, `EVB-4` and the like) name findings in the project's review records, which are not part of
this repository; each note says what changed, so the record is not needed to follow it. Versions
numbered `v0.5.x` are versions of the code base Kintsugi was extracted from, before Kintsugi v0.1.0;
their history is not in this repository either.

Every contig position on this page (`junction_offset`, the walls, the wall interval) is on the
contig **as assembled**, which reads gene A (the index's lower-numbered gene) first: that is the
contig every measurement and verdict reads. The outputs write the contig 5'->3' where its
junction reads a 5' partner (OUTPUTS.md, the contigs FASTA's `orientation`; audit 7 C7-062), so
a written position can be the mirror of the one described here; nothing judged depends on the
written frame.

## The decision

Every contig goes through one function — `contig_verdict()` in `src/fusions/filters.rs`. The
contigs FASTA (`contig_filter=`), the junction TSV (`junction_filter`) and the HTML report all
call it, so they cannot disagree about which contigs are calls.

**Which molecules every gate reads.** Every count below is taken over one population per contig,
measured once (`contig_evidence_from` in `src/fusions/measure.rs`) and shared by the verdict, the
contigs FASTA, the junction TSV and the HTML report:

1. the pair's supporting reads, read-through clipped, are shared out among the pair's contigs by the
   read-to-contig competition, and each contig keeps the fragments it is awarded, its claimants (see
   `mismatch` below; [GLOSSARY.md](GLOSSARY.md), best-fit competition);
2. of those, the fragments that span the contig's junction (the spanning rule, under `lowfrag`);
3. less, under `--marker-support` (default on), the marker-`Foreign` fragments ("Known limitation:
   one called base can make a molecule foreign"), which `n_span_foreign` counts.

`n_span`, `n_footprints`, `n_umis`, `n_no_umi`, `n_starts`, `dup_ratio` and `n_coherent` are all
counted on that set. Second-pass recruits are fragments pass 1 did not gather: they are counted
apart and enter only the support floor's count (`n_recruited`, under `lowfrag`). The mismatch rate
reads the same competition's reads, with the marker-`Foreign` fragments left out under
`--marker-metrics` (default on).

```
contig
  │
  ├─ no A→B junction? ─────────────────────────────► "nojunction"
  │     no A→B transition, so no fusion claim
  │
  ├─ weaker arm's run < --min-arm-kmer-run ────────► "shortarm"
  │     each arm read at the better of its indexed run (run_a, run_b)
  │     and, when measured, its reference-window run (run_ref_a, run_ref_b)
  │
  ├─ the contig is one locus ──────────────────────► "nobreakpoint"
  │  (one_locus=yes)                (--require-breakpoint, on by default)
  │     a gene's reference spells the contig across the "junction"
  │
  ├─ independent() < --min-contig-molecules ───────► "lowfrag"
  │     independent molecules spanning THIS contig's junction, recruits
  │     included; NOT n_span, which counts copies
  │
  ├─ mm_rate > --max-contig-mm-rate ───────────────► "mismatch"
  │     reads that disagree with the consensus they built
  │
  ├─ dup_ratio > --max-contig-dup-ratio ───────────► "highdup"
  │     (off by default)
  │
  ├─ n_starts < --min-distinct-starts ─────────────► "samestart"
  │     support that occupies one position
  │
  ├─ n_coherent < --min-coherent-fragments ────────► "lowcoherence"
  │     (off by default)
  │
  ├─ a wall is NA ─────────────────────────────────► "wall_na"
  │  (breakpoint_a or breakpoint_b NA)   (no flag; with --reference)
  │     the contig's own sequence does not place both walls
  │
  └─ otherwise ────────────────────────────────────► "PASS"
```

The gates are checked in this order: `nojunction`, `shortarm`, `nobreakpoint`, `lowfrag`,
`mismatch`, `highdup`, `samestart`, `lowcoherence`, `wall_na`, the order of the chain above. The
order is fixed, and it is not by cost: every measurement is taken before `contig_verdict()` runs,
which only compares them with the thresholds. The statements that the contig makes no claim, or that
its junction is not real, come first (`nojunction`, `shortarm`, `nobreakpoint`: each says why
below), then the support and consistency gates, and `wall_na` last, so that it means "would
otherwise pass". **Only the first failed gate is reported**: a contig rejected for having no
evidence is not additionally interesting for its mismatch rate.

**Nothing drops rows** once the verdicts run. (`--min-supporting-fragments`, default 1, is a candidate
floor applied before assembly, not a filter: a gene pair with fewer supporting fragments is never
assembled and appears in no output. At the default it drops nothing, since a candidate has at least
one supporting fragment by construction, and `0` admits every pair as 1 does.) Every contig verdict
and junction verdict tags; every contig reaches the output with its measurements intact, so a
rejected contig can be inspected to find out why it was rejected. (`--min-coherent-fragments` used
to drop pair rows before v0.5.7 — see the history below.) The other pass-1 floor drops too when
raised: under `--min-kmer-hits` (default 1) a read whose best gene has fewer k-mer windows hitting
the index is assigned no gene, so it supports no pair. Raised above their defaults, both floors drop
before any verdict, leaving no row, contig or verdict to inspect; at their defaults neither drops
anything a lower value would keep ([ARCHITECTURE.md](ARCHITECTURE.md), Pass 1).

### The gates at a glance

Each row gives the gate's flag and default (`kintsugi fusions --help`), whether the gate can reject
anything in a default run, what it reads, and what it does when its measurement is NA. "Where the
value comes from" is the reason the source gives; where the source gives none, the row says so. The
benchmark-guided values among the parameters below are stated in "Benchmark-guided thresholds" and
not repeated here.

| verdict | flag (default) | in a default run | reads | when NA | where the value comes from |
|---|---|---|---|---|---|
| `nojunction` | none | always on | whether the contig has an A→B junction (`junction_pos`) | not applicable | not a threshold |
| `shortarm` | `--min-arm-kmer-run` (6; `0` = off) | on | the longest run of consecutive gene k-mers on the weaker arm, each arm at the better of its indexed and reference-window runs | a reference-window run that was not measured leaves that arm at its indexed run | no reason is recorded for 6 beyond "the default configuration" |
| `nobreakpoint` | `--require-breakpoint` (true) | on where walls are read (`--reference` and a strand-annotated fusion index) | `one_locus` | `one_locus` NA never rejects | a switch, not a threshold |
| `lowfrag` | `--min-contig-molecules` (3; `0` = off) | on | independent molecules, `independent()` | not reached: a junction contig always has the count (the code falls back to `n_span`) | no reason is recorded for 3 |
| `mismatch` | `--max-contig-mm-rate` (0.005; `off` = off, `0` strictest) | on | read-vs-contig mismatches per read base | `mm_rate` NA (no read placed) never rejects | the expectation that true contigs sit well below 0.005 and mixed ones far above it (`--help`); "Known limitation: the mismatch ceiling is a pooled rate" |
| `highdup` | `--max-contig-dup-ratio` (`off`) | off | the share of spanning molecules that collapse under duplicate grouping | `dup_ratio` NA never rejects | no value has been measured (*change after v0.1.28*, "Floors and ceilings use opposite zero conventions") |
| `samestart` | `--min-distinct-starts` (2; `0` = off) | on | distinct start positions among the spanning molecules (pass 1's only) | not reached | capture data concentrates endpoints, so genuine molecules can share a start, and the floor asks for only 2 |
| `lowcoherence` | `--min-coherent-fragments` (0 = off) | off | coherent spanning fragments | not applicable (always counted) | no reason is recorded for leaving it off |
| `wall_na` | none | on where walls are read | whether both walls are placed | no wall read at all (no `--reference`, an index without gene strands) never rejects | not a threshold |

The parameters that set the counts `lowfrag` reads:

| flag (default) | sets | where the value comes from |
|---|---|---|
| `--junction-straddle-max-insert` (1000) | the longest molecule a straddling pair may imply and still span | far above a cfDNA fragment and the insert of a sheared hybrid-capture library, so it removes only pairs no such library makes as one molecule (`--help`) |
| `--marker-support` (true) | whether marker-`Foreign` fragments leave the support counts | a switch; "Known limitation: one called base can make a molecule foreign" |
| `--second-pass-min-block` (8) | the block of junction k-mers a recruit candidate needs on one read | "Benchmark-guided thresholds" |
| `--second-pass-min-crossing-windows` (5) | the credit guard and the flood cap's count | no reason is recorded for 5; at most `k - 1` windows cross a clean junction, so a value above that credits nothing, and a chance match passes about one site in 4^5 |
| `--second-pass-max-recruit-molecules` (50; `0` disables) | the flood cap | "Known limitation: the flood cap is a fixed count" |
| `--second-pass-min-recruit-molecules` (2; `0` and `1` disable) | the reproducibility floor | "Benchmark-guided thresholds" |

The junction gate that sits after the verdict (`--min-junction-spanning-molecules`, default 3) is described in
"The junction gate" below.

### `nojunction`

A contig with no transition makes no fusion claim, so there is nothing for evidence to support.
Independent of every threshold. Whether a contig has a junction, and where, is decided when it is
assembled (`--junction-boundaries`, on by default: see "Default-on steps that shape what is
judged").

### `shortarm`

The weaker arm's longest run of CONSECUTIVE gene k-mers. Checked before the support floor because it
is the stronger statement: `lowfrag` says not enough molecules vouch for this junction, `shortarm`
says one of the two genes is barely on the contig, so there is no two-gene junction here for
molecules to vouch for. Reporting a support reason for a contig whose arm is one k-mer long sends a
reader looking for depth they do not need.

**The reference-window rescue.** The runs above are read against the index, whose k-mer set is
depleted at build time, so a real arm in a depleted stretch of its gene can carry almost no indexed
k-mers. With `--reference` (and `--min-arm-kmer-run` above 0), the representative contig of each
junction whose weaker indexed run, `min(run_a, run_b)`, is under the floor has both runs measured
again against the genes' reference windows (each gene's transcript bounds padded by `--anatomy-pad`,
default 250,000 bases; `anatomy::arm_ref_runs`): `run_ref_a` and `run_ref_b`, the longest run of
consecutive contig k-mers that occur exactly once in the gene's own window (either strand), never in
the partner's, and inside a placement of that window that survives the anatomy decomposition's
query-coverage competition. The gate then reads each arm at the better of its two measurements:

```
min(max(run_a, run_ref_a), max(run_b, run_ref_b)) < --min-arm-kmer-run   =>   shortarm
```

`run_ref_*` is NA where it was not measured (no `--reference`, an indexed run already at or over the
floor, a contig that represents no junction, an index without transcript coordinates, or a window
that could not be fetched), and an NA arm is read at its indexed run alone. The rescue answers only
whether the gene is on the contig: a rescued contig still faces every later gate, and its window
placement is a locality prior, never read for a wall or a 5'->3' order. A rescued contig with a wall
NA is therefore `wall_na`, with `rescue_would_pass` set on its junction row (see `wall_na`). The
contigs FASTA carries `run_a`, `run_b`, `run_ref_a` and `run_ref_b`, so a header with `run_b` under
the floor and `contig_filter=PASS` is reconciled by them ([GLOSSARY.md](GLOSSARY.md), shortarm
rescue).

The run is read off the contig after second-pass extension. Its assembled core (`len_core`) is made
of k-mers at least two OBSERVATIONS carry ([GLOSSARY.md](GLOSSARY.md), observation); bases extension
adds past the core can rest on one credited recruit read, and the run counts them too. Assembly
counts a k-mer's coverage per observation, one molecule read from one of its two ends, molecules
grouped by EXACT tag. Copies carrying the same tag (an unflagged duplicate, a UMI family's members)
read from the same end are one observation, and so are untagged copies of an untagged read at the
same footprint: they cannot extend the core's arm on their own. A copy whose tag differs by one base
(a UMI sequencing error), or that has no tag where the original has one, is another observation and
CAN lengthen it. A fragment's two mates read it from both ends and are two observations, overlapping
or not.

Why two (`MIN_KMER_COVERAGE` in `src/fusion_assembly.rs`): at one the walk would chase the error
tips of single reads, and "assembly" would be the transcription of one noisy read; the floor is
against singleton error k-mers, not a tuned specificity setting. Why observations and not reads:
counted per read, an unflagged copy lifted one read's private k-mers to two, so that read alone
extended an arm and cleared `shortarm` while every molecule count stayed the same: the verdict
depended on whether a duplicate was flagged (audit 6 C6-010).

### `nobreakpoint`

Does this junction exist in the GENOME, or only in k-mer space? At a real fusion junction the
partner's sequence does not continue either gene, so each gene's reference stops spelling the contig
there: the walls the junction TSV reports as `breakpoint_a`/`breakpoint_b`. When one gene's
reference instead goes on spelling the contig across the "junction", the contig is that locus's
sequence with the other gene's k-mers spelled inside it: a run of gene A's k-mers in gene B by
paralog homology, read with a few mismatches (two members of one gene family). Such a contig can
clear every support and consistency gate: real molecules, a clean consensus, and arms the
reference-window rescue admits because the paralog's sequence IS in the reference. Which later gate
it would otherwise meet depends on the rule that holds it (below). A contig held one locus by rule 1
would also be `wall_na`, so `--require-breakpoint false` does not make it a call: the gene whose
reference runs to the contig's end places no wall there (a wall is read only where a gene's walk
stops). One held by rule 2 alone can have both walls and pass every other gate, and then
`nobreakpoint` is the only gate that holds it. Read off the contig's own sequence against the
reference (`contig_geometry`), never off where its reads aligned, so aligned and unaligned input of
the same reads get the same verdict (when no record is duplicate-flagged: stripping the alignment
removes the flag, and by default a duplicate-flagged record is not a calling read). With the second
pass, the walls, the wall interval and this reading are taken on the contig as assembled, before
recruit extension: the walls recruit credit used, read from the core two observations carry, never
from a recruit tail (`interval_moved_by_extension` discloses a contig extension would have moved).
Changed after v0.1.26 (EVB-4): they were read after it.

One locus when EITHER rule says so (`contig_geometry::one_locus_either`):

1. a gene's reference spells the contig from its run to the contig's end (its walk toward the
   junction continues): v0.1.25's rule;
2. read against both references (`kmer_wall::one_locus`), a gene's reference explains the contig
   past its own run, through the partner's run, up to its change point, at least as well as the
   junction does (the gene up to a change point, the partner's reference from there through its run,
   up to the partner's change point).

A junction needs both: the partner explains its stretch strictly better (rule 2) and neither gene's
reference runs to the contig's end (rule 1). One exception: where rule 2 cannot be read because of
the degenerate stretch described below, both genes' walks ending in walls are enough for
`one_locus=no` (`contig_geometry::one_locus_from`). Rule 2 ends each gene at its own change point,
so a non-reference contig end (a sequencing error, adapter read-through) does not weigh on rule 2's
reading. It does on rule 1's, and where rule 1 alone holds a contig one locus (a paralog contig with
a short decisive side: the contig's end past the partner's run, toward which the gene's walk reads;
[GLOSSARY.md](GLOSSARY.md), decisive side) a non-reference end can hide it: a base the gene's
reference does not spell within the decisive end's last 4 bases (a paralogous variant: a paralogous
sequence variant, PSV in the test names below, a base at which the two paralogs differ; or a sample
SNP two or more observations carry, which the assembled core keeps) stops the gene's walk short of
the end with too few bases past it for a wall, rule 1 does not fire, and the contig reads
`one_locus=no` with that wall NA: `wall_na` below rejects it (see "Known limitation: a fusion to a
close paralog is called one locus"). Rule 1 is kept because rule 2 has no cost for the junction
hypothesis: on a paralog contig it charges the gene's reading for every paralogous-variant allele of
the other gene and earns that back only from bases the gene alone spells on the contig's decisive
side (about 4.1 per variant: a variant costs the gene's reading the gap between a match and a
mismatch score, `S_MATCH - S_MISMATCH`, about 5.69, and each base the gene alone spells earns back
`S_MATCH`, about 1.38; `kmer_wall.rs`), so a contig ending close to the variants read as a junction
and passed. Undecidable (`one_locus=NA`) holds the verdict open: no `--reference`, or a fusion index
without gene strands (no wall is read); or rule 2 cannot be read (a gene's run not placed, or a
degenerate stretch where gene A's last run k-mer starts at or after the end of gene B's first run
k-mer) and rule 1 alone does not decide (neither gene's reference runs to the contig's end, and the
two walls are not both read). Also a structural statement, so it is reported before the support
floor. See "Known limitation: a fusion to a close paralog is called one locus" below.

### `lowfrag`

Independent molecules spanning THIS contig's junction — NOT `n_span`, which counts copies
([GLOSSARY.md](GLOSSARY.md), independent molecules). The spanning molecules are reduced two ways and
the floor takes the smaller of them:

- **spanning**: a molecule whose matched k-mer footprint ([GLOSSARY.md](GLOSSARY.md), footprint)
  covers the junction's wall interval (`junction_interval`: a base only gene A's reference spells
  and one only gene B's, read from sequence against both references), or, with no interval read,
  crosses `junction_offset` (the first gene-B-labelled k-mer). A read adds to its molecule's
  footprint only when at least 2 of its k-mers agree on its place on the contig
  (`MIN_SPANNING_ANCHOR_KMERS`): the best offset exists even when one k-mer made it, and everything
  past that k-mer is projection, not observation, so one incidental match used to enrol a read as a
  spanning molecule. One test for every count: this floor, `n_span`, the junction rows' `n_spanning`
  and the second pass's pass-1 molecules. Changed after v0.1.25 (audit 6, C6-113): it was crossing
  `junction_offset` always, which an index gap or a variant moves into gene B, so support depended
  on which gene the index lists first. A molecule's footprint unions its reads'; a straddling pair
  (no read covering the interval itself) spans only as one molecule's two ends: mates on opposite
  strands, facing each other, the implied insert at most `--junction-straddle-max-insert`. Changed
  after v0.1.26 (audit 7, D1-2): any two reads of one name together covering it counted, same strand
  included.
- **`n_footprints`**: molecules whose projected extents pairwise differ by more than ±2 bp at either
  end (a certified lower bound; copies within ±2 bp of the first count once)
- **`n_umis`**: distinct tags among them, untagged molecules counting as themselves via `n_no_umi`

```
independent = (n_umis is None ? n_footprints
                              : min(n_footprints, n_umis + n_no_umi))
              + n_recruited
```

**`n_recruited`**: second-pass recruits (junction-crossing fragments pass 1 cannot see;
[GLOSSARY.md](GLOSSARY.md), recruit), counted as molecules by PLACE AND TAG, not by the `min()`
above: a recruit's footprint is the one read that carries the junction, pinned by its partner
overhang (under k bases, or pass 1 would have seen it), so distinct recruits share a footprint often
and the position term would count two at one footprint as one whatever their tags say (a pass-1
molecule's footprint is its whole fragment, where position does separate molecules). Tagged recruits
are one molecule per connected group of "the same exact tag, anywhere" (as the flood cap counts
them; audit 8 G3-6) and "the same place (both footprint ends within ±2 bp) and a tag equal or one
base off in all (a duplex tag's halves compared in the closer pairing)", chains included; an
untagged recruit at a tagged one's place is its copy and adds nothing; the other untagged recruits
count by place. Never more than the flood cap's count (`n_recruit_raw`). The count does not depend
on the order the recruits are read in (changed after v0.1.28, audit 8 G3-1: a greedy walk in
hash-map order over a copy test that is not transitive let one input PASS on one run and fail on the
next; CONFIGURATION.md, Determinism). Guarded by the flood cap and the min-recruits reproducibility
floor; added AFTER the pass-1 minimum and disclosed on the contigs FASTA.

A recruit that is a pass-1 molecule's second record (a tag equal or one base off on a footprint
overlapping the molecule's or within ±2 bp of it; either untagged, both ends within ±2 bp) is a
recount, not a recruit. Changed after v0.1.26 (audit 7 C7-003): recruits were deduplicated by exact
tag only, untagged ones counting as themselves, so one recruit molecule present as two records (two
untagged copies, or two UMIs one base apart) cleared the min-recruits floor; v0.1.27 counted them
instead by the pass-1 rule, min(their footprint diversity, their distinct tags + untagged). *Change
after v0.1.27 (fix review F1-1):* that rule's position term counted two distinct recruits at one
footprint as one whatever their tags said, so a call at the floor that rested on them could fail;
recruits have been counted by place and tag since v0.1.28.

0 when the second pass is off (no `--reference-kmers`, or `--second-pass false`), when the contig is
over the flood cap, and when its recruits number fewer molecules than the reproducibility floor
(`--second-pass-min-recruit-molecules`, default 2; `0` and `1` both turn the floor off). Over the flood cap
they are disclosed (`n_recruit_raw`) and do nothing else; under the reproducibility floor they are
not credited (no count, extension, report rows or evidence-BAM records), but those that pass the
credit's sequence test still feed the junction-VAF confirmation tier (OUTPUTS.md, VAF TSV).

A recruit carries a block of the junction's genome-novel k-mers, at least `--second-pass-min-block`
(default 8) consecutive ones on one read, from novel runs holding a base of the wall interval read
on the contig before extension (`junction_offset`'s two bases with none), and spans the junction by
the spanning rule above: its own matched footprint covers that interval. The rule is shared, the
inputs differ: only its reads that carry the junction's k-mers, unclipped, with no read-to-contig
competition, on the contig before extension. And one condition is not asked: a recruit's footprint
is the union of its junction-carrying reads' matched footprints (`second_pass::recruit_footprint`),
tested for coverage alone, so the straddling-pair test above (opposite strands, facing,
`--junction-straddle-max-insert`) is never applied to a recruit. Changed after v0.1.25 (audit 6,
C6-113): the run had to cross `junction_offset`, and nothing was asked of the fragment.

THE CREDIT GUARD (CRIT-2): a spanning recruit is credited only when one of its reads also holds
`--second-pass-min-crossing-windows` (default 5) consecutive windows that CROSS the junction. A
window crosses a wall when it covers the wall's UNCERTAINTY REGION with a confidently placed base
either side (a base of the gene before it, and the first base past it the gene confidently does not
spell); it crosses the junction when it crosses either wall. The region is every position the wall
may be at: those the walls' own change-point model (the walk's per-base scores, its indel shifts,
the two-reference cut) supports within a factor of 100 of the best, a standard 1/100 likelihood
support interval (`kmer_wall::SUPPORT_LN100`; not fitted). A clean wall's is the wall and the bases
before it that its gene's walk reads past the run's last indexed k-mer, up to three of them (moving
the change point back costs `S_MATCH`, about 1.38, per base: three cost 4.13, inside the ln(100) =
4.61 allowed, four 5.50): one position when the gene's k-mers up to the wall are in the index, so
that its run ends at the wall, and up to four where index depletion stopped the run short of it.
Microhomology's, the shared bases; a short stretch beside a germline variant cluster, equally well
read as "the gene with variants" or "inserted bases", the whole stretch; a confident wall beside a
long insert, a position or a few. Credit therefore never depends on where an uncertain wall's walk
stopped, and a recruit across either confident wall of a wide insert carries the junction. Where the
walls are not both read against both references there is no region: the point test at
`junction_offset`. Walls, breakpoints, the VCF and merging read the walls, unchanged. Spanning is
decided by one base at the wall: a wild-type read of one gene carrying a germline variant beside the
junction (which gives it a block of the junction's k-mers), with one sequencing error at the base
before its gene's wall, spans. One error gives it one crossing window; a molecule carrying the
junction holds one per base it reads past the region of the wall it crosses. Changed after v0.1.26:
credit read the spanning test alone.

THE FLOOD CAP (`--second-pass-max-recruit-molecules`, default 50; `0` disables it) counts with the same test:
the candidates holding that block of crossing windows, spanning or not, once the recounts are taken
out (`n_recruit_raw`). It counts molecules by exact normalised tag alone, an untagged fragment as itself (a coarser
copy rule than `n_recruited`'s): one molecule present as two records (two untagged copies, two tags one base apart) counts
twice here and once in `n_recruited`. One threshold, so every credited recruit is counted
([GLOSSARY.md](GLOSSARY.md), flood cap). A contig with more than the ceiling loses every recruit.
Changed after v0.1.26 (FIXSPAN-1, NEW-1, REV-2, VREV-N1): the cap counted every candidate, so the
wild-type carriers of a germline variant beside the junction, in a gene covered by more than the
ceiling's worth of molecules, discarded a real junction's recruits. The ceiling is a fixed count,
not scaled with depth: a deep true junction can still exceed it and lose its recruits (its pass-1
molecules still count). See "Known limitation: wild-type reads that carry crossing windows".

Position alone was the count until v0.5.14 (before Kintsugi v0.1.0: see the introduction). The
`min()` closes the failure class of contigs reading `n_footprints=3`, `n_umis=1` — one molecule
counted three times, because the aligner scattered its copies far enough apart that position
grouping missed them and the shared tag was the only remaining evidence they were one.

Per contig: a pair's dominant isoform cannot lend support to a weaker contig beside it.

### `mismatch`

A contig is assembled FROM its reads, so in a real fusion they are copies of one molecular species
and are expected to match the consensus they produced at about the sequencing error rate. Elevated
disagreement is then read as a read set that came from more than one locus. That is the expectation
the gate rests on; this page cites no measurement of either rate. A pooled rate with no error model
(see "Known limitation: the mismatch ceiling is a pooled rate"). Default 0.005 (`off` disables it,
`0` is the strictest setting); a contig with no read placed has no rate (`mm_rate` NA) and is never
rejected here.

WHICH READS the rate is taken over. A pair's contigs compete for its reads, read by read, before any
contig is scored. A read counts for the contig that explains it best (most anchor k-mer votes, then
the lower mismatch rate) and also for every other contig whose votes reach 90% of the winner's,
rounded up (`ASSIGN_VOTE_FRAC`), and whose mismatch rate is at most the winner's plus 0.01
(`ASSIGN_MM_SLACK`; both in `src/fusion_report.rs`). A margin rather than one owner: two isoform
contigs share most of their sequence and differ over a short stretch, so a read of the shared part
genuinely belongs to both, while a read sharing a k-mer or two with an unrelated contig fits it far
worse and falls outside the vote margin. The rate slack guards equal votes with unequal fits: a read
anchoring equally well on two contigs that differ in the bases BETWEEN the anchors. A pair with one
contig skips the competition (every read it places is its own). Before scoring, the adapter
read-through is clipped off each read, and with `--marker-metrics` (default on) the marker-`Foreign`
fragments are left out of the winners. A read no contig places is in no contig's rate.

### `highdup`

Support that is not independent. Copies of ONE physical molecule place at the same contig
coordinates; the aligner scattered them across the genome, so neither duplicate marking nor UMI
grouping — which keys on UMI AND position — collapsed them, and each counted as separate evidence. A
high fraction means the support is one molecule seen repeatedly rather than many independent
observations. Off by default (`--max-contig-dup-ratio off`; a value below 1 turns it on): see
"Floors and ceilings use opposite zero conventions" for why the old default of 1.0 never fired.
Copies of one molecule are handled where support is counted instead, by tag and contig-space
footprint (`lowfrag`).

### `samestart`

Support that occupies ONE position. The same question `highdup` asks, without the UMI: `highdup`
catches copies that carry the same tag, this catches copies whose tags differ. A fragment that
chimerised during library prep keeps the real molecule's tag at one end and picks up its partner's
at the other, so the tags look independent while every read still begins at the same base. Grouped
in the same ±2 bp window duplicate grouping uses, so jitter does not read as independence.

Default 2 (the default configuration): capture data concentrates endpoints through shearing and
probe tiling, so genuine molecules can share a start — which is why the floor asks for only 2.
Recruits' starts are shown in the HTML report (display only) but never counted here.

### `lowcoherence`

Off by default (`--min-coherent-fragments 0`). `n_coherent` counts the contig's spanning fragments
(the population every gate reads: fragments by read name, before duplicate grouping, after the
marker exclusion) that pass 1 found coherent: at least one read of the fragment carries index k-mers
of both genes of the pair, at least `--min-anchor-kmers` (default 3) of each, in two blocks that do
not overlap along the read, so the two genes' k-mers form one clean A→B (or B→A) transition
(`pairs::read_coherence`). Interleaved blocks are homology, not a cut. Counted over the contig's own
spanning claimants, so a clean isoform cannot vouch for the artifact beside it. Recruits never count
here. `--min-anchor-kmers` changes `n_coherent` on every run, and a contig verdict only when this floor
is above 0; it also selects breakend candidates on every run with `--reference-kmers`
(BREAKEND_CHAINING.md, B1), so it CHANGES CALLS ([GLOSSARY.md](GLOSSARY.md), coherent).

### `wall_na`

A wall is NA (`breakpoint_a` or `breakpoint_b` NA); no flag, read with `--reference`. The
missing-wall guard. A wall is where a gene's reference stops spelling the contig, read along the
gene's genome-unique k-mers (the junction TSV's `breakpoint_a`/`breakpoint_b`). A junction contig
whose own sequence does not place both is not shown to be a junction where its k-mer labels change,
and two holes go through that gap:

- `End::Short` (audit 6): a paralog contig whose decisive end lies within a few bases of a base the
  gene's reference does not spell has no wall there and is not one locus by rule 1 above, so
  `nobreakpoint` cannot hold it (see "Known limitation: a fusion to a close paralog is called one
  locus");
- an index-depleted arm (audit 7, D4-1): an arm in a repeat has no placed run, so no wall and no
  sense. The reference-window rescue clears `shortarm` for it, but its window placement is a
  locality prior, not genome-unique evidence: disclosed (`run_ref_*` on the contig,
  `rescue_would_pass` on the junction row), never read for a wall or a 5'->3' order.

Checked LAST, so `wall_na` means "would otherwise pass": qc.json's `n_junctions_wall_na` is exactly
what the guard costs, and `n_junctions_rescue_would_pass` how many of those the rescue passed
before. Walls are read on the contig as assembled, before recruit extension (the one interval every
output reads), so an end only a recruit's single read reaches never supplies a wall: a junction
whose wall only the extension would place is `wall_na` with `interval_moved_by_extension=1` on its
row (v0.1.26 read the extended wall and could pass it; `rescue_would_pass` does not mark it, fix
review F2-2). Silent when no wall is read at all (no `--reference`, or a fusion index without gene
strands), like `nobreakpoint`; it has no switch of its own (`--require-breakpoint false` turns off
`nobreakpoint` only). Bridged and named calls never reach the contig verdict: a bridged arm needs
its consensus wall and a placement (`unwalled`, `unplaced`; except, with B5c on, an arm placed by
sequence in its partner's window, which needs no consensus wall: BREAKEND_CHAINING.md, The
verdict), a named call its wall and a certified partner locus. In the VCF a `wall_na` junction is ONE record, `FILTER=wall_na`: a VCF 4.2 single
breakend (`ALT` `t.` or `.t`, no `MATEID`) from the wall it has, `KS_RESCUE_WOULD_PASS` on the ones
the rescue passed before; none when neither wall is placed (`docs/VCF_OUTPUT.md`).

### Known limitation: a fusion to a close paralog is called one locus

Rule 1 above makes `nobreakpoint` depend on the contig's last base in one direction: when a
gene's reference spells the contig to its end, the contig is one locus whatever the partner's
reference says. A true fusion whose partner continues the gene's own sequence closely (more than
~76% identical, so the gene's walk keeps a positive score through the partner's bases) to the
contig's end is therefore rejected as `nobreakpoint`, although the two-reference comparison
(rule 2) alone reads it as a junction. This is the accepted price of keeping paralog contigs
with a short decisive side one locus (a paralog false PASS against a close-paralog false
negative). The alternative weighed for v0.1.29 (audit 7 C7-018) was to charge rule 2's junction
hypothesis for its free choice of breakpoint, `ln(m)` for `m` candidate positions, and retire
rule 1. Tried on the paralog fixtures below, the charge does not replace rule 1: it is worth about
three matching bases in total, while a paralog contig misleads rule 2 by about four bases per
paralogous variant it carries, so with rule 1 retired a contig carrying three of the other
gene's alleles still reads as a junction until its decisive side holds about ten bases only
its own gene spells. Such a contig is a normal locus that every read of a carrier supports, so
the trade would be a rare close-paralog false negative for a recurrent, well-supported false
positive. Both rules stay. A principled replacement for rule 1 needs a model of paralog
haplotypes (a charge that grows with the variants the reading explains, or read-level evidence
that single molecules join one gene's alleles to the other gene's far sequence), planned for a
later version. The tests
that pin it (the unit test asserts the one-locus outcome and that rule 2 alone still reads a
junction; the end-to-end test asserts the outcome):

- `contig_geometry::tests::one_locus_is_the_two_reference_comparison_not_the_last_base`,
  part (b): a fusion to a 76.7%-identical partner (30 bases), to a 90%-identical partner
  (100 bases), and the 5'-side mirror;
- `tests/one_locus.rs` `a_fusion_to_a_close_paralog_is_called_one_locus`: 90% and 80% identical
  partners, end to end: `one_locus=yes`, `nobreakpoint`.

Not covered by either rule: a paralog contig whose decisive end's last 4 bases hold a paralogous
variant, or any other base the gene's reference does not spell (a sample SNP or haplotype variant
two or more observations carry, which the assembled contig keeps). The walk crosses a single
non-reference base only when at least four matching bases follow it (`kmer_wall.rs`, the
`S_MATCH`/`S_MISMATCH` assertion). Those are the walk's per-base scores: the log-likelihood ratio
of the gene continuing (a base matches with probability 1 - delta) against foreign sequence (a base
matches by chance, probability 1/4), with delta = 1% to cover a sequencing error plus a germline
variant with margin and 1/4 for a random base. Neither value is fitted; together they make a
mismatch cost about 3.1 matches (an aligner scoring +1/-4 needs five). The walk stops once its
score falls three mismatches' worth below its best (`X_DROP`): a true continuation at 1%
divergence essentially never drops that far, while foreign sequence drifts down by about 2.9 per
base. So a non-reference base within the decisive end's last 4 bases stops the gene's walk
there, with too few bases past it for a wall: rule 1 does not fire and rule 2 reads a junction. The
call passed with that wall NA until the missing-wall guard (`wall_na`, the chain's last check),
and the rule before rule 2 existed read the same contig as undecidable and passed it too. It is
now `wall_na`: not a call. Pinned by `tests/one_locus.rs`:
`one_locus_no_does_not_pass_without_both_walls` (the decisive end 1 to 3 bases before a
paralogous variant), `a_paralog_contig_ending_beside_a_psv_is_wall_na_not_two_pass_records` (the
case that wrote two PASS VCF records), `a_trimmed_prefix_that_lands_beside_a_psv_is_wall_na` (a
molecule read twice is one observation, so its prefix leaves the core and the contig's end lands
in the window) and `a_shared_error_at_the_decisive_end_is_wall_na` (an error two observations
share). The limitation that remains is the cost: such a contig is rejected, not read as one locus,
whether it is a paralog or a fusion whose wall the walk could not place.

### Known limitation: one called base can make a molecule foreign

Under `--marker-support` (default on) a spanning molecule that carries none of the contig's markers
exactly, and reads at least one marker's whole window with called bases that differ from it, is
`Foreign` and does not count toward the contig's support. A contig's markers are its k-mers the
reference genome does not contain anywhere that at least one of its own clipped reads carries
(`fusion_markers::supported_markers`): the `k - 1` junction-straddling k-mers of a clean junction,
and also the k-mers of any allele-private variant elsewhere on the contig. A fragment that carries
any marker is `Member`; one that never read a marker window with called bases is `Unknown` and
counts (`fusion_markers::label_fragment`; [GLOSSARY.md](GLOSSARY.md), marker). At a clean junction
every junction marker's window holds the two junction-flanking bases, so a single called base that
differs at either of them, whether a sequencing error on a true molecule or a molecule of another
structure, is enough, unless the molecule carries another marker (a variant's). A no-call (`N`)
there is not (it was not observed); a called base is, because a called base is a statement about the
molecule.

The rule is kept deliberately. Requiring the disagreement to involve more than one base would, by
the reasoning here, stop excluding almost all foreign molecules, and those are expected to lie
overwhelmingly on contigs that are not the sample's fusion: the exclusion keeps background chimeras
below the support floor. Neither expectation is backed by a measurement cited here. The cost is in
the conservative direction: a true call exactly at the support floor can lose a molecule that
carries one error at a junction-flanking base (`n_span_foreign` on the contigs FASTA and in the
report counts what was excluded).

### Known limitation: wild-type reads that carry crossing windows

The second pass's credit guard and flood cap (above, `n_recruited`) treat a fragment as carrying
the junction when one of its reads holds `--second-pass-min-crossing-windows` (default 5)
consecutive windows that cross a wall: each covering the wall's uncertainty region with a
confidently placed base either side. A read of one side only (a wild-type read of either gene,
carrying any germline variant, or of a templated insert's source locus: an insertion at the
join that neither partner gene spells but another locus of the reference does, as against an
untemplated insertion, which no locus spells) spells such a window only
where its own sequence matches the other side's past the region, one window per such base:

- **Chance-shared bases.** A wild-type read whose flank continues as the sequence across a wall
  does, for `h` bases past its region, spells `h` crossing windows (one chance in 4^h per site). At
  the default it gets through with 5 or more such bases, about one site in a thousand; it is then
  counted by the cap, and credited when it also spans.
- **No region read.** Where the two genes' walls are not both read against both references (a gene's
  run not placed, or its walk running to the contig's end), there is no region and the test is the
  point test at `junction_offset` (the first gene-B k-mer), which a germline variant cluster near
  the junction can move past itself: its carriers then spell the windows holding that point.
- **A germline insertion within 3 bases of the junction.** A germline insertion of `L` bases in a
  gene with `g` of that gene's bases between it and the junction leaves the gene's run starting
  past it, and the gene's wall walk, its look-ahead ending at the partner, sees mostly inserted
  bases and stops at the insertion. Each wall's region therefore also holds the readings its walk
  weighed and refused (the indel readings: the gene with the insertion, the inserted bases
  neither gene's), when such a reading claims the bases past the insertion and lies within the
  same factor of 100; the region then reaches the junction and a wild-type carrier, which never
  spells the partner's base, crosses no wall. A reading claims the `g` bases only with 4 or more
  of them (one mismatch is outweighed only by four matches after it), and only an insertion of up
  to `DIAG_SLOP` (8) bases is read at all. So an insertion with 3 or fewer gene bases between it
  and the junction, or longer than 8 bases, still leaves its wild-type carriers holding
  `g + L - 1` crossing windows: once they also hold a block of `--second-pass-min-block` (8) of
  the contig's novel k-mers (`g + L >= 8`) they are counted by the flood cap (not credited: they
  do not span), and at ordinary depth (tens of carriers) the cap discards a real junction's
  recruits, so a call at the support floor that needs them is `lowfrag`. Tests pin both sides of
  the boundary. *Change after v0.1.29 (audit 7 fix review F1-2):* the region held no indel
  reading, so any such insertion with `g + L >= 8` and fewer gene bases between it and the
  junction than the walk's own shift needed (about `4L` of them) flooded the cap. The readings
  have a cost too: a reading admitted by chance (another diagonal of the gene's own sequence
  that happens to explain four bases next to the join, most often where the bases past a wall
  are untemplated) widens that wall's region just the same, and a true recruit that crosses only
  that wall loses a crossing window per base of the widening (a test pins one such case). The
  run logs `indel readings: walls_widened=N`. Earlier text here and in the
  `--second-pass-max-recruit-molecules` help said a germline variant near the junction never counts; that
  holds for substitutions and substitution clusters only.

Raising `--second-pass-min-crossing-windows` narrows the first (and moves the credit and the cap
together), at the cost of recruits that read fewer bases past a wall's region.

### Known limitation: a recruit whose tag is one base from a pass-1 molecule's

A recruit is not credited when it is a second record of one of the contig's pass-1 molecules: its
tag is that molecule's (equal, or one base apart in all, halves compared in the closer pairing,
`umi_same_molecule`) and its footprint overlaps the molecule's or lies within `DUP_WINDOW` (2)
bases of it. Near the junction
every molecule's footprint overlaps every other's, so there the footprint test always holds and
the tag alone decides. A distinct recruit molecule whose tag happens to lie within one base of any
pass-1 molecule's tag is then taken for that molecule and not credited.

For a duplex tag of two 3-base halves, one tag's one-base neighbourhood is about 37 of the 4,096
values (both pairings of the halves), so a distinct recruit is dropped this way with probability
about 1 − (1 − 0.009)^n against n pass-1 molecules: about 3% at 3, 9% at 10, 36% at 50. The error
removes evidence from the support count: it can cost a call at the support floor a recruit. It is
not confined to that: the recount test comes before the flood cap's count, so the recruit taken for
a second record is also left out of `n_recruit_raw`, and a contig just over the cap can fall to it,
be no flood, and have its other recruits credited. Requiring the recruit's footprint to lie within
the molecule's, or both ends within `DUP_WINDOW`, would cut these collisions but turn a real second
record with a partial footprint back into fresh evidence (the double count audit 7 C7-003 closed),
so the rule keeps the error on the side of lost evidence, apart from that flood-cap edge (*audit 7
fix review F1-4*, accepted). Counting the recounts in the cap instead closes the edge but makes the
cap's verdict depend on how many records a pass-1 molecule has: a pass-1 molecule counts only when
the input also carries a one-sided second record of it, so the same molecules can flood under one
record layout and not under another, and a call held up by its recruits is lost (found by the
independent review of v0.1.30, which reverted that change before release). The recount test stays
before the count, so the cap reads only molecules the pass-1 evidence does not already hold.

### Known limitation: the flood cap is a fixed count

`--second-pass-max-recruit-molecules` (50) is a count of recruit molecules (by exact tag) that carry the junction, not a
rate, while a true junction's recruits grow with its depth: a recruit is a fragment whose read end
falls a few bases past the junction, a fixed share of the molecules crossing it. A deep enough true
junction can therefore exceed the cap and be treated as a flood: it keeps its call and its pass-1
molecules, and loses its recruits (no credit, no extension, no VAF recruit tier). The junction TSV
shows it: `n_recruit_raw` above the cap with `n_recruited` 0, beside `n_spanning` and
`n_independent` (the contigs FASTA carries `n_recruit_raw` and `n_recruited` beside `n_span` and the
parts of the independent count). A repeat flood shows many recruit fragments against few spanning
molecules; a true junction tripped by depth shows few against many. Since v0.1.27 the cap counts
only fragments that carry the junction, which leaves a true junction's count far smaller than
before.

Why a deep true junction keeps its verdict: recruits matter to a verdict only when a junction is
short of the support floor without them, and a junction deep enough to draw more than 50 true
recruits has many times the floor in pass-1 molecules. What it loses is counts (`n_recruited`,
recruit tags in the evidence BAM, the VAF recruit tier), not its call.

**Kept as a fixed count in v0.1.29 (audit 7 C7-011, option C).** The value is adjustable:
`--second-pass-max-recruit-molecules N` (default 50; `0` disables the cap). A statistical rule might be
better, for example flooding a contig only when its recruit fragments exceed an upper tail of the
count expected from its own molecules (recruits are a share of the crossing molecules set by the
library's fragment length, which the run already measures as `library_fragment_length`), with a
false-flood probability as its one parameter, and never below the fixed count so a thin junction
cannot lose recruits it needs. **No such rule has been measured**, and neither has the cap's own
effect under the current credit rules: it was introduced after repeat floods passed in an early
full-depth run, before the credit guard (CRIT-2: a recruit must hold a block of junction-crossing
windows) and most of today's gates existed, and no run since has compared calls with and without
it. Changing the default, or removing the cap, changes calls and needs that measurement first.

### Known limitation: the mismatch ceiling is a pooled rate

`--max-contig-mm-rate` (0.005) is one rate over every read base the contig owns, with no model
of how many disagreements sequencing errors alone produce (audit 7 C7-021). Two consequences:

- **At the support floor it is a count test.** A contig at the floor owns few read bases (three
  molecules, a few hundred bases each), so 0.005 means about five mismatches, and a library whose
  per-base error rate is a few tenths of a percent reaches five by chance now and then: a true
  contig at the floor is rejected `mismatch` with a probability that grows with the library's
  error rate (a binomial tail: for example, about 6% at an error rate of 0.25% over 840 bases). A
  deeper contig is not exposed this way.
- **Pooling dilutes local disagreement.** Mismatches concentrated at the junction, the signature
  of a contig assembled from two loci there, are averaged over every base the contig owns, so a
  deep contig can carry a cluster of them under the ceiling. The per-column statistics the
  report shows (`mm_hot`, `mm_conc`) and the per-read count (`mm_reads`) see such a cluster; no
  gate reads them.

**Kept in v0.1.29 (option C).** The value is adjustable (`--max-contig-mm-rate`; `off`
disables). Two replacements are planned for a later version, neither measured: (A) gate on the
binomial tail of the mismatch count given the library's own expected disagreement rate, which
adapts to each library's error rate, and (B) gate on where the disagreements lie (per read, per
column). A's expected rate is not simply the sequencing error rate: true contigs carry real
differences too (a heterozygous variant in an arm, reads crossing an indel), so a tail test
against the raw error rate would reject true contigs the pooled ceiling passes; that rate has
to be measured on true contigs first.

### Benchmark-guided thresholds (audit 7 C7-017)

Five thresholds that change calls were set where development cases fell, not derived from the
mechanism they guard. Their values are what Kintsugi validates, and each is stated here so a
reviewer can see which they are. **The intent is to replace each with a derived rule in a later
version**; until a derived rule is measured, the benchmark-guided value stands.

| threshold | value | what it guards | derived rule planned |
|---|---|---|---|
| wall share (`WALL_MIN_SUPPORT_PER`; breakends TSV `n_wall_molecules` / `n_cluster_molecules`) | 50% (10% until v0.1.28) | a breakend whose molecules do not agree on one gene wall is not one junction and must not chain | reject when the walled molecule count is improbably low for a true junction, `P(Binomial(n, p0) <= walled) < alpha`, `p0` (a true junction's walled share) from the library's read geometry; 50% is that floor at the smallest arm a bridge takes (4 molecules) |
| `--second-pass-min-recruit-molecules` | 2 | a contig lifted over the support floor by one chance recruit | credit recruits when their count is improbable under the chance-recruit rate of contigs that are not junctions (that rate is not yet measured) |
| `--second-pass-min-block` | 8 | a wild-type or related-chimera read credited as a recruit | the bases past the junction that make a chance match by a wild-type read unlikely at the gene's depth there, `log4(depth / alpha)`, plus the junction's microhomology; related-chimera reads, which are not random sequence, need their own measurement |
| `--bridge-min-arm-molecules` | 4 | a bridge built from two chance breakends | the arm size at which the expected number of chance bridges among a gene's breakends falls below a stated probability (with the chance model that would replace `--breakend-max-per-gene`) |
| `BRACKET_TOLERANCE` | 50 bp | an outward-facing chimera pair read as a bridge | the largest junction microhomology plus twice the boundary placement's uncertainty |

Raising the wall share to 50% in v0.1.29 is the one value moved toward its derivation: a true
junction's molecules nearly all show its wall, so the 10% line admitted clusters the mechanism
says are not one junction, and those clusters are what chance bridges are built from. The rest
are unchanged and labelled. A derived rule changes calls, so each is measured before it replaces
its value.

## The pair verdict is a rollup

The pair path's verdict for a gene pair is not a judgement of its own. It is written as
`pair_filter` (calls parquet and TSV, junction TSV). It is also the calls parquet's `filter` when
the pair path carries the call (`call_class` `pair`); when a bridged or named-breakend call carries
it, `filter` and `filter_reason` are `PASS` whatever the rollup says ([OUTPUTS.md](OUTPUTS.md),
Calls parquet, which gives the call-class rule). The rollup's values:

| value | meaning |
|---|---|
| `PASS` | at least one of the pair's junctions passed — admit if ANY, so one weak isoform beside a strong one cannot sink the pair. Each junction is judged on its representative contig's own verdict (of a merged junction, the complete member, both walls placed and sided, with the most independent molecules, the longer on a tie; the longest junction contig when no member is complete: see OUTPUTS.md, `contig_idx`, and [GLOSSARY.md](GLOSSARY.md), representative contig); the other contigs merged into a junction, and contigs with no junction, never enter the rollup, and the per-junction spanning gate (`--min-junction-spanning-molecules`) is not part of it (see "The junction gate" below) |
| `lowfrag` | junctions assembled, but none's representative contig cleared the thresholds |
| `nocontig` | no contig with an A→B junction assembled at all |

`lowfrag` is a rollup label, not a diagnosis: it covers every contig-level rejection. The calls
parquet/TSV's `filter_reason` column carries the specific one — the representative junction's own
verdict, e.g. `shortarm`, `mismatch`, `samestart`, `nobreakpoint`: the junction the row's other
per-junction columns describe — and equals `filter` on `PASS` and `nocontig` rows. With no
representative it is the dominant junction's (the junction TSV's `isoform` 0: the pair's junctions
are listed by spanning fragments, then contig length, then the lower contig ordinal). *Change after
v0.1.29 (docs audit A5-34):* it was always the dominant junction's ([GLOSSARY.md](GLOSSARY.md),
dominant junction). On a row a bridged or named-breakend call
carries, `filter_reason` is `PASS`.

## The junction gate

After the verdict, each junction faces one more floor. A junction passes the junction gate (the
junction TSV's `junction_pass`) when its own contig verdict is `PASS` and its representative
contig's independent molecules, the count `lowfrag` reads (`n_independent`, recruits included),
reach `--min-junction-spanning-molecules` (default 3; `fusion_junctions::junction_passes`; `0` leaves the
verdict alone). At the defaults the gate and the support floor read the same count at the same
value, so every junction whose verdict is `PASS` passes it; it can fail one only when
`--min-junction-spanning-molecules` is set above `--min-contig-molecules`.

It never changes the rollup or `filter`. It decides `n_pass_junctions` (calls TSV); which junction
represents the pair (junctions that pass it rank first: the call card, the breakpoints TSV rows, the
VAF anchor); which junctions get an anatomy, and so, since the anatomy can re-orient a pair,
`partner_order`; and two VCF `FILTER` values: `junction_spanning` on a junction whose verdict is
`PASS` but which fails the gate, and `junction_span` on the record of a `PASS` call none of whose
junctions passes it ([VCF_OUTPUT.md](VCF_OUTPUT.md); [GLOSSARY.md](GLOSSARY.md), junction gate).
*Change after v0.1.27 (audit 7 C7-004):* the gate read `n_spanning` (pass-1 fragment names), waived
when the pair had fewer supporting fragments than the floor, so one more fragment of the pair that
did not span the junction could fail a junction that had passed.

**`member_would_pass`.** A merged junction is judged on its representative contig alone. When that
verdict fails while another complete member of the same junction passes its own verdict under the
same rule, the shortarm reference-window rescue included, the junction TSV's `member_would_pass` is
1 and qc.json counts it (`n_junctions_member_would_pass`): a disclosure of what the representative
rule costs, never a verdict (audit 7 fix review F2-3; *change after v0.1.29:* the rescue was
measured on the representative only).

## Default-on steps that shape what is judged

The verdict judges the contigs assembly made, over the reads pass 1 gathered. The steps below run
before it, are on in a default run, and change calls; apart from what this page says of them,
`kintsugi fusions --help` is where each is described. A default run needs `--reference-kmers`:
`--seed-novel-first`, `--marker-metrics` and `--marker-support` are on by default and refuse to run
without it.

| step | flag (default) | what it decides |
|---|---|---|
| gene assignment and candidate pairs (pass 1) | `--min-kmer-hits` (1), `--min-supporting-fragments` (1), `--max-kmer-copies` (unset) | which reads name a gene and which gene pairs are assembled at all ([ARCHITECTURE.md](ARCHITECTURE.md), Pass 1; "Nothing drops rows" above) |
| junction location | `--junction-boundaries` (on) | where a contig's junction is, and so whether it has one (`nojunction`); the rule is below the table |
| assembly seeds | `--seed-novel-first` (on; needs `--reference-kmers`) | assembly seeds its walks at k-mers the reference genome does not contain before the best-covered ones, so a walk starts inside a junction rather than letting the better-covered wild-type allele claim the shared sequence first |
| repooling | `--fusion-repool-flips` (5), `--fusion-repool-mismatches` (8) | a junction contig whose pool holds fragments that contradict it (at least 5 gene-label flips, or at least 8 mismatches, against it) is split: rebuilt from a pool without them, and they are assembled into a contig of their own, after which each fragment goes to the rebuilt contig it fits better (`--help` has the full rule); `0` disables a seed, both `0` skip the step |
| reciprocal twins | with `--junction-boundaries` and `--reference` | a contig through both joins of a reciprocal translocation is emitted again for its second join when the reference reads that join as a junction, so each join has its own junction, row and verdict |
| second pass | `--second-pass` (on with `--reference-kmers`) | recruits junction-crossing fragments pass 1 could not see; credited recruits extend contigs and add to the support floor's count (`lowfrag`) |
| marker exclusion | `--marker-support`, `--marker-metrics` (both on) | marker-`Foreign` fragments leave the support counts and the mismatch rate ("Which molecules every gate reads" above) |
| reference windows | `--anatomy-pad` (250,000 bases) | the windows the `shortarm` rescue re-measures a short arm in, and the anatomy's windows |

Bridged and named-breakend calls (`--breakends`, `--breakend-names`, both on with
`--reference-kmers`) are other call classes, made without the contig verdict
([BREAKEND_CHAINING.md](BREAKEND_CHAINING.md)).

**The junction-location rule (`--junction-boundaries`, on by default).** Each contig k-mer is
labelled gene A, gene B or neither by the index (the label track). The track is grouped into
per-gene blocks, runs of one gene separated only by unlabelled windows counting as one block (a
substitution knocks out up to k consecutive k-mers), and every block-to-block transition is a
candidate junction. Among the A→B candidates the one that ranks highest wins, on, in order: the
weaker side's longest run, then its total k-mers; the stronger side's longest run, then its total;
the smaller unlabelled gap before it; its two flanking k-mers; the earlier position
(`fusion_assembly::boundary_rank`). The contig is reverse-complemented first when its best B→A
candidate outranks its best A→B one, so the junction always reads A→B on the contig as assembled. A
contig with no transition between the two genes has no junction (`nojunction`). Every key reads the
same on either strand, so the junction a contig reports does not depend on the strand its first read
was sequenced on. With `--junction-boundaries false` the whole-contig rule applies instead: the
contig is oriented by each gene's mean k-mer position, and it has a junction only when every gene A
k-mer lies before every gene B k-mer, so a contig that carries a second transition back into the
first gene is `nojunction` however clean its first transition is. The reciprocal twins above are
emitted only with the rule on.

## Floors and ceilings use opposite zero conventions

Deliberate, and the single most likely thing to get wrong:

- `--min-contig-molecules`, `--min-coherent-fragments`, `--min-arm-kmer-run` and
  `--min-distinct-starts` are **floors**. `0` means "no floor" — the filter is **off**. So are the
  junction gate's `--min-junction-spanning-molecules` (`0` leaves each junction its own verdict) and the
  second pass's reproducibility floor `--second-pass-min-recruit-molecules`, which `0` and `1` both turn off
  (with no recruit there is nothing to credit, so a floor of 1 changes nothing).
- `--max-contig-mm-rate` and `--max-contig-dup-ratio` are **ceilings**. `0` is the **strictest**
  setting ("reject any contig with a single mismatch"); **off is the literal value `off`**.
  `--max-contig-mm-rate` defaults on (0.005); `--max-contig-dup-ratio` defaults to `off` (*change
  after v0.1.28, audit 7 C7-104:* it defaulted to 1.0, which can never fire, since `dup_ratio = 1 -
  dedup/span` is strictly below 1: nominally on, in effect off).

Reusing 0-is-off for a ceiling would make its tightest setting unexpressible and would silently
disable a filter someone asked for in its strongest form. Unit tests in `filters.rs` pin both
conventions next to each other.

**The exception: the flood cap.** `--second-pass-max-recruit-molecules` (default 50) is a ceiling on a
contig's recruit count, and `0` DISABLES it, as for a floor: a contig is a flood only when the cap
is above 0 and its count exceeds it (`second_pass::run`). Its strictest setting, every contig with a
recruit carrying the junction treated as a flood, cannot be given; `--second-pass false` turns
recruitment off instead. Setting it to `0` expecting no recruits does the opposite.

## What is measured but not filtered

Breakpoint statistics are computed on every run, per junction (one accumulator per junction, over
the fragments that span it; a pair with no junction contig pools its evidence into one), from where
the reads aligned (each record's position and CIGAR: `fusion_breakpoints.rs`), and emitted in the
junction TSV (`bp_a_modal_n`, `bp_b_modal_n`) — plus the standalone `--breakpoints-output`.
**Nothing filters on them.** They are measurements. (`partner_order` does not read them: the 5'→3'
order comes from the junction contigs' own sequence, `contig_geometry::orient` and
`Orientations::orient_pairs`.)

The spread and concentration columns (`bp_*_std`, `bp_*_conc`) were **removed in v0.5.10** (before
Kintsugi v0.1.0). A side's spread is undefined below two estimates, and when a fusion's reads all
align to one gene the partner side has none — so the columns were routinely blank. Where they were
defined the support was frequently exactly two estimates, at which a standard deviation is
`|a-b|/√2` and a concentration can only be 0.5 or 1.0. Four columns, half blank and half degenerate,
that no decision consumed. `bp_*_std` survived as an internal field that picked the junction
representing a pair by smallest worst-side spread; after v0.1.25 (audit 6 C6-023) a pair's junctions
are listed by strength, without the alignment, and the spread is computed only for the estimator's
own unit tests.

They are also the remaining un-exploited per-junction signal. Contig-first evidence is what makes
them trustworthy: each accumulator holds only the fragments that span its junction (the junction's
`n_spanning` set, `assemble::claim_map_from`), so their spread is a measurement rather than a
consequence of how the reads were selected.

## History

`--min-coherent-fragments` became a CONTIG filter in v0.5.7 and stopped dropping rows. It was the
last pair-level filter and the last verdict that removed candidates from the output entirely — a
rejected call left no trace, so there was nothing to inspect. (The pass-1 floors
`--min-supporting-fragments` and `--min-kmer-hits` still drop before any verdict when raised above their
defaults: "Nothing drops rows".) It now tags `contig_filter=lowcoherence` like everything else.

Four PAIR-level stages were removed in v0.5.5 (v0.5.x: before Kintsugi v0.1.0, see the
introduction): `chimera` (breakpoint consensus with a five-tier rescue chain
`tight`/`concentrated`/`strong`/`asym`/`dominant`), `chimera_hub`, `samelocus` and
`no_unique_anchor`, together with `pass_tier` and 12 CLI flags.

They judged a gene pair. A pair routinely assembles several contigs — a clean junction plus two
ragged arms, or two isoforms — so one verdict covered several distinct claims and the pair's
aggregates let a dominant isoform lend evidence to whatever assembled beside it. Removing them was
expected to raise recall (a pair verdict no longer suppresses a good contig) at a precision cost,
which the contig-level filters above exist to recover; no measurement of either effect is cited
here. (The development log of that sequence is not part of this repository.)
