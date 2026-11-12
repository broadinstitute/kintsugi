# VCF output

**Status: IMPLEMENTED** — `--vcf-output`, `--vcf-pass-only` and `--vcf-breakends`,
`src/fusions/vcf.rs`.
This page is the design rationale and the worked examples the orientation rule was
checked against; the column-by-column reference is the "VCF" section of `OUTPUTS.md`.
The VCF carries rejected candidates as well as calls, each with its verdict in `FILTER`
(see "Filtered records"). **Only `FILTER=PASS` records are calls and reportable; every other
record is a candidate the caller judged, with its reason in `FILTER`. Select `FILTER=PASS`, as
for other callers' VCFs.** `--vcf-pass-only` writes the calls' records alone.
Every threshold this page states is a named constant or flag; why each has its value, and its
status, is in [CONSTANTS.md](CONSTANTS.md).

## Why

The parquet (`--output`) stays the deliverable of record. The VCF is a *projection* of
it for the world that speaks VCF: variant annotation and review tooling, LIMS import,
and every other structural-variant caller kintsugi is compared against. Today the
comparison harness reads DRAGEN's and SvABA's VCFs and normalises them into kintsugi's
gene-pair space; a VCF from kintsugi lets the comparison run in either direction and
lets a downstream consumer treat kintsugi as one more SV caller with no bespoke parser.

Emit-only. The VCF changes no call, so it can ship in a release without re-running
anything that was measured on that release's calls.

## Terms used below

Six terms run through this page before the sections that explain them; docs/GLOSSARY.md
has short entries for them (a gate-failed call under `junction_span`, judged under call
(candidate)).

- **Wall**: where a gene's reference stops spelling the junction contig, read from the contig's
  sequence by a change-point walk along the gene's k-mer diagonal. A junction's two walls are the
  junction TSV's `breakpoint_a`/`breakpoint_b` (1-based; `NA` where the contig does not place
  one), each with the side the gene's bases lie on (see "Direct junctions" below).
- **Anatomy**: the junction's contig decomposed against its genes' reference windows (needs
  `--reference`) into segments in contig order (`anatomy_detail`). A junction is *decomposed* when
  its contig yields at least two segments, so at least one boundary between consecutive segments.
  The anatomy is kept only for the junctions a PASS call is written through (below), never for
  a rejected junction (a gate-failed call's junctions tried before the one that decomposes are
  decomposed and passed over, and keep none).
- **Junction gate** (also *spanning gate*): a junction passes it (`junction_pass=true` in the
  junction TSV) when its own contig verdict is `PASS` (`junction_filter`, docs/FUSION_FILTER.md)
  and the independent molecules of its representative contig (the one of its merged contigs it
  is judged on), `KS_NSPAN` or the junction TSV's `n_independent`, reach
  `--min-junction-spanning-molecules`. That is the same count `lowfrag` holds to `--min-contig-molecules`
  (audit 7 C7-004), so the gate can fail a junction whose own verdict passed only when
  `--min-junction-spanning-molecules` is set above `--min-contig-molecules`. At the defaults (both 3) it
  cannot, and the `FILTER` values `junction_span` and `junction_spanning` do not occur.
- **Representative junction**: the one junction of a pair that every pair-level view reads (the
  call card, the breakpoints TSV, the VAF anchor): of the junctions eligible to represent the
  call, the first by the junction gate, then by whether it carries the pair's 5'->3' order, then by
  independent molecules, then by spanning fragments (`assemble::representative_junction`).
- **Gate-failed call**: a PASS call none of whose junctions passes the junction gate
  (`fusion_junctions::gate_failed`). It is written through its representative junction, with
  `FILTER=junction_span`.
- **Judged**: assessed by the contig filter, whatever the verdict. Every row of
  `--fusion-junction-calls` is a judged junction; one that is not a call is a judged candidate,
  written (not with `--vcf-pass-only`) with its reason in `FILTER` when its contig places at
  least one wall, and not written when it places none.

## Scope: what is a record

A VCF record needs a position, so **the unit is the junction, not the gene pair**. The
pair-level TSV keeps every pair with its verdict ("rows are never dropped"), but most
of those pairs have no breakpoint on one or both sides (`breakpoint_b = NA`) and cannot
be placed. The VCF is therefore necessarily a subset of the TSV, and the TSV stays the
disclosure surface.

Four kinds of event are placeable:

| event | source | VCF representation |
|---|---|---|
| direct junction | `--fusion-junction-calls` row (every row, PASS or not) with anatomy, or with both walls (or one wall: below) | 2 × `BND` per boundary (1 for a one-wall junction), one `EVENT` |
| bridged fusion | `bridged` row + its two arm breakends | 4 × `BND`, one `EVENT` |
| placed lone breakend | `breakend` row, `verdict=PASS`, not chained | 2 × `BND`, one `EVENT`, `FILTER=lone_breakend` |
| named breakend | named-breakends row (`--breakend-names`): `verdict=named` for the pair's call, or a placed tail that was not named | 2 × `BND`, one `EVENT` |

**The VCF emits the first two and, when `--breakend-names` is on, the fourth — rejected
junctions and unnamed tails with their verdict in `FILTER` (see "Filtered records"). The
third is opt-in (`--vcf-breakends`), the breakends TSV's PASS ones only, written as judged
candidates with `FILTER=lone_breakend`, never as calls.** Chaining and naming run whenever their inputs are given, whatever outputs
are requested, so a run asking only for `--output` and `--vcf-output` carries its bridged and
named events too: each event's ID (`BR<n>`, `NB<n>`) is the one the calls parquet's
`bridge_ids` / `named_id` columns name. A named breakend is a call, not a disclosure: its partner is a panel
gene named from a tail that matches it exactly and is unique genome-wide at the run's margin,
carried by at least `--breakend-name-min-molecules` independent molecules.

**Direct junctions in the VCF.**

- A direct junction that is a call gets orientation from its contig anatomy (below), which is
  computed only for the junctions a PASS call is written through: those that pass the junction
  gate and, for a gate-failed call, the one junction that represents it (next bullet;
  `fusions/mod.rs`, "contig anatomy"). A rejected junction is placed from its **walls** alone
  (`wall_boundary`, below), never decomposed for the VCF: writing it reads no reference window
  and costs no decomposition.
  *Change after v0.1.25 (audit 6, C6-026):* rejected junctions were not written. A junction with
  neither anatomy nor both walls is still not written, except a judged junction with one wall,
  written as a single breakend from it with its own reason (below).
- **A PASS call can have no call record.** A call is written through the junctions that pass
  the junction gate (a call none of whose junctions passes it, through its representative
  junction), and a call record needs that junction's anatomy. When none of them
  decomposed, the call is PASS in the calls parquet/TSV and absent from the VCF's PASS set: each
  of them with both walls is written from them as a judged candidate (not with
  `--vcf-pass-only`) with its reason in `FILTER` — `undecomposed` for a junction that passes the
  gate, `junction_span` for a gate-failed call's representative — and one with neither is not
  written. A gate-failed call has no junction that passes the gate, so none of its junctions was
  decomposed with the calls (only gate-passing junctions are): its junctions eligible to represent
  it are tried in the representative's order, strongest first, and the first that decomposes
  represents the call in every view (card, breakpoints TSV, VAF anchor, VCF); when none does, the
  strongest stays its representative and the call has no call record. Its other junctions with
  both walls are written as judged candidates, each with its own reason: `junction_spanning` when
  its own verdict passes, the contig verdict's reason otherwise (*change after the v0.1.26
  candidate 3d04848, critic X-1:* only the strongest was tried, so a call whose strongest
  junction did not decompose had no call record although another junction of it decomposed). The run counts these
  calls in qc.json (`n_pass_calls_without_vcf_record`, written when not 0), warns in its log,
  and both scope header lines say so. *Change after v0.1.25 (audit 6 review, critic X1):* only
  the writer's INFO log line (`n_junctions_unplaced`) counted the unwritten junctions, so a
  VCF-driven review never saw such a call.

**Reasons for the third** (lone breakends, opt-in):

- A lone placed breakend's `verdict=PASS` means "placed, at or above the breakend support floor
  (`--breakend-min-molecules` independent molecules; unset, the value of
  `--min-contig-molecules`), with a consensus wall, not local, not inside a panel gene (its own
  included), not capped" — a *structural* verdict, not a biological one. (Inside a panel gene
  means a foreign boundary within 1 kb of any panel gene's transcript span, `PANEL_OVERLAP_PAD`;
  it is checked only
  with a strand-annotated fusion index.) A sample carries
  many such breakends at the support floor, on normals as much as tumours, and some well above
  it, including events that recur across unrelated samples. Writing
  them as `PASS` records into a VCF would label background as calls. They earn `PASS`
  once there is a real verdict for a lone breakend, one that tells a somatic event from
  background (the plurality-margin work is the path to one); until then they are disclosed in
  the breakend TSV and, with `--vcf-breakends`, written as judged candidates, `FILTER=lone_breakend`
  (*change after v0.1.29, docs audit A4-10:* they were written `PASS`).

Placing a panel gene against intergenic sequence — the class a lone breakend
represents — is exactly the class that matters biologically when it is real (enhancer
hijacking, truncation of a tumour suppressor), which is why the opt-in exists rather
than the class being dropped.

In `wdl/kintsugi_fusions.wdl` the output is `fusions_vcf` (`<stem>.fusions.vcf.gz`, bgzipped)
with its tabix index `fusions_vcf_index`, toggled by `emit_vcf` (default true) and written only
when `reference_fasta` is supplied. *Change after v0.1.30: a plain `.fusions.vcf`, no index.*

## Requirements on the run

`--vcf-output` requires `--reference`. Three things need it and none has a fallback
worth writing:

1. **`REF`** is the reference base at `POS`.
2. **`##contig` header lines** come from the FASTA index.
3. **Orientation** (the bracket form of `ALT`) comes from contig anatomy, which only
   exists with `--reference`.

`--reference` is already part of the default configuration (`docs/CONFIGURATION.md`), so
this costs nothing there. A run without it and with `--vcf-output` is an error at
argument parsing, not a VCF with unoriented records.

## Coordinates and orientation

Every breakend has a **retained side**: whether the sequence kept on the derivative
chromosome lies to the left (lower coordinates) or right (higher) of `POS`. `POS` is
the last retained base, 1-based. Given the retained side of a breakend `X` and of its
mate `Y`, the bracket form follows from VCF 4.2 §5.4 with no further information:

| `X` retained | `Y` retained | `X`'s `ALT` |
|---|---|---|
| left | right | `N[chrY:posY[` |
| left | left | `N]chrY:posY]` |
| right | left | `]chrY:posY]N` |
| right | right | `[chrY:posY[N` |

The mate record uses the same table with the roles swapped; the four cases are
self-consistent (`t[p[` pairs with `]p]t`, `t]p]` with itself, `[p[t` with itself).

### Direct junctions: from anatomy segments and the junction's walls

A junction is the boundary between two consecutive anatomy segments in contig order,
`A` then `B`, each with a 0-based half-open reference range `[r_start, r_end)` and a
`forward` flag (the contig reads the genome forward here).

| segment | `forward` | `POS` (1-based) | retained |
|---|---|---|---|
| `A` (earlier) | true | `r_end` | left |
| `A` | false | `r_start + 1` | right |
| `B` (later) | true | `r_start + 1` | right |
| `B` | false | `r_end` | left |

Worked example — coordinates are illustrative, chosen round so the arithmetic is
visible. An `EWSR1::FLI1` junction whose contig, as stored (gene A = FLI1 first), decomposes as

    0-343=chr11:128800000-128800342:-(FLI1) | 343-713=chr22:29290000-29290369:-(EWSR1)

(the junction TSV's `anatomy_detail` prints the contig as written since audit 7 C7-062: both genes
read antisense here, so the written contig is the reverse complement and the row shows
`0-370=chr22:29290000-29290369:+(EWSR1) | 370-713=chr11:128800000-128800342:+(FLI1)`; the walls,
and so `POS`, are the same either way).

`anatomy_detail` prints each segment's reference range 1-based and inclusive (`r_start + 1` to
`r_end`), so FLI1's segment is `r_start` = 128799999, `r_end` = 128800342.
`A` = FLI1, reverse → `POS` = `r_start + 1` = chr11:128800000, retained right.
`B` = EWSR1, reverse → `POS` = `r_end` = chr22:29290369, retained left. Gene A's wall (the
first gene of `KS_GENES`, the stored contig's first) is the pair's first record (`:0`), gene B's
its second (`:1`), whichever segment the written `anatomy_detail` shows first. Records:

    chr11  128800000  <id>:0  N  ]chr22:29290369]N  .  PASS  SVTYPE=BND;MATEID=<id>:1;EVENT=<id>;...
    chr22  29290369   <id>:1  N  N[chr11:128800000[ .  PASS  SVTYPE=BND;MATEID=<id>:0;EVENT=<id>;...

Sanity check against biology: EWSR1 and FLI1 are both `+`-strand genes. The 5′ partner
keeps its low-coordinate side (retained left ✓) and the 3′ partner its high-coordinate
side (retained right ✓). This is the functional orientation. An independent structural
caller's record for the same fusion class carries the same bracket forms
(`T[chr11:…[` on chr22, `]chr22:…]T` on chr11), and generally also reports the
*reciprocal* junction nearby with the forms inverted — a useful reminder that a
junction's orientation is data, not something to infer from the gene labels.

**The junction's own boundary is written from its walls** (the breakpoint of record). A
junction is measured once: the junction TSV's `breakpoint_a`/`breakpoint_b` are the contig's
own walls, where each gene's reference stops spelling the contig, read by the change-point walk
along the gene k-mers' diagonal, and each wall comes with the side the gene's bases lie on (the
strand the contig reads the gene on). The boundary between consecutive segments that IS that
junction (gene A's segment then gene B's, each wall lying on its own side of the boundary on
the contig) takes both its records from the walls: `POS` is `breakpoint_a` / `breakpoint_b` as
the junction TSV writes them, and the retained side follows the wall's strand by the table
above (gene A read forward keeps its left, reverse its right; gene B read forward keeps its
right, reverse its left), so `POS` and `ALT` come from one source and describe the same base.
The anatomy segments come from exact-seed chaining and end where the last exact `k`-mer seed
ends: a base the contig carries that differs from the reference within `k - 1` bases of the
junction (a germline or somatic variant on the fusion allele, a consensus error) ends every
seed there, and a segment end would put `POS` up to `k` bases short of the junction, asserting
a deletion that is not there, with nothing flagged. The wall walk crosses such a base (it takes
four matching bases past a mismatch to outweigh it). *Change after v0.1.24 (audit 6, C6-002):* `POS` used
to be the segment end on every boundary.

**One rule for every boundary.** Every other boundary (a `complex` contig's further joins, the
reciprocal junction of an `A::B::A'` contig, a sliver of one gene before its own arm) is placed by
the same two-reference wall walk, run by the anatomy on the two segments' own diagonals (each
fixed by the segment's exact seeds at its end facing the join): each segment's reference is
walked toward the join with the walls' scores and indel shifts, the look-ahead ending at the
partner's first spelled base, and each end is bounded by the change point between the two
references. Each end's `POS` is its segment's last spelled base; bases both references spell are
microhomology and bases neither spells a crossed-wall stretch, written exactly as at the
junction's own boundary (below). The anatomy reads the same wall-placed joins, so its
`anatomy_detail` coordinates, its interior unplaced stretches (`insertion:<n>bp`) and the
`A::B::A'` shape test measure from them too. Where the walk cannot run at a boundary (either
segment's reference spells the contig to within 10 bases of its end, `WALL_MIN_TAIL`, so there
is no wall), that
boundary keeps its seed-bounded segment ends, exact, as before: no coordinate is invented. A
junction whose two walls are not both read has its own boundary placed the same way.
*Change after v0.1.26 (audit 6 DEC-7 (c), NF-1, C6-046):* every boundary but the junction's
own kept its seed-bounded segment ends, so a variant within `k - 1` bases of a further join moved
its `POS` by up to `k` bases with no `CIPOS`, the gene's own bases between the shortened segment
and the join were written into both `ALT`s as inserted bases, and the anatomy could read them as
an `insertion:<n>bp` (10 or more bases) while the junction's own records were exact. A further
boundary with genuinely untemplated bases keeps its positions and now carries `CIPOS` over them,
as the junction's own boundary does.

**Two readings of a short window: `POS` keeps one, `CIPOS` holds both** (*audit 7 fix review
F3-2; change after v0.1.29*). The walk's indel look-ahead ends at the partner's first spelled
base, which is what lets a real deletion a few bases before a junction be taken as a shift so the
wall lands at the junction. The same short window cannot tell that from an untemplated insertion
whose bases happen to match the gene's own sequence a few bases on (a shifted diagonal explains
them by chance), and with 6 or fewer bases after the indel the two readings are within a factor
of 100 of each other under the walk's model (4, 5, 6 bases: 1.19, 2.56, 3.94 nats apart). So
each walled boundary (the junction's own and every further join the anatomy's walk placed) also
carries the indel readings its walls' walks weighed (the walk module's "Indel readings"): every
other diagonal that passes the walk's own indel test on the look-ahead window (an insertion
reading's inserted bases taken out), claims a base past the indel (its inserted bases scoring as
neither gene's), and lies within a factor of 100 of the walk's reading; and, where the walk took
a shift on its way to its wall, the reading without it. Each end's `CIPOS` is widened to hold
the position each such reading puts that end at, and the bases a reading of the other end leaves
to neither gene (as a crossed-walls stretch would). `POS` and `ALT` keep the walk's own reading:
one record spells one reading. So in the review's case the end stays 9 bases past the true join,
with no inserted bases in `ALT`, and now carries `CIPOS=-9,0` (its partner `-5,0`, the five
bases that reading leaves to neither); a real 1-base deletion 5 bases before a junction keeps
both walls at the junction and carries the deletion-free reading in `CIPOS` (5 bases on the
deleted gene's end, 4 on its partner's). With 7 or more bases after the indel the readings are
told apart and `CIPOS` is unchanged. A diagonal that explains four bases next to the join by
chance is a reading too, so a boundary can carry such an interval where no indel is (the run
logs `indel readings: walls_widened=N boundaries_cipos=M`). Before: `CIPOS` held only
microhomology or a crossed-walls stretch, and did not reach the other reading.

**Repeats.** Where the contig's stretch of one gene matches several places in that gene's
window equally well (a tandem repeat such as DUX4 in the D4Z4 array, which fills its window),
the anatomy places it at the copy containing, else nearest, a junction wall on that
chromosome (the walls are placed by the index k-mers, which sit in the annotated copy), then at
a copy inside the gene's transcript, and only then by coordinate. A placement still tied after
the walls and the transcript is kept by coordinate and disclosed: `[placement_ambiguous:<GENE>:<n>]`
on that segment in `anatomy_detail`, and the `KS_PLACEMENT_AMBIGUOUS` flag on the record at that
end. *Change after v0.1.24 (audit 6, C6-003):* ties went to the lowest coordinate, so an arm in a tandem repeat
could land on a copy tens of kilobases from the transcript, `off_transcript` made a clean
two-gene join `complex`, and nothing said the copy was one of several.

**Microhomology.** Two consecutive segments that overlap on the contig both claim the bases
in the overlap: both references spell them (exact microhomology), so the break can sit
anywhere across them. At the junction's own boundary the bases both WALLS claim are the
microhomology (gene A's reference spelling the contig past where gene B's starts), as the
walls are the breakpoints; elsewhere the segments' overlap. The VCF follows the named-breakend convention: one side keeps the
shared bases, the other's `POS` moves past them, and both records carry `CIPOS` pointing into
them, plus `HOMLEN` (`h`, the junction TSV's `homology_len`) and `HOMSEQ` (the bases, on the
forward strand at the record's `POS`). The side that keeps them is the segment read first in the
anatomy chain's reading orientation (the 5' gene of a sense junction; on a tie in matched
bases read in sense, the chain starts at the end segment that sorts first by chromosome name,
compared as text, then by position: `chr10` sorts before `chr2`), as the report's genome path
gives them. *Change after v0.1.27 (audit 7 C7-047):* a tie kept the contig's stored
orientation, so the strand the assembler stored decided which `POS` moved. Its `POS` is its full extent and its `CIPOS` points back into them (`-h,0`
when it keeps its left side, `0,h` when its right); the other end's `POS` is its first base
past them and its `CIPOS` points toward them (`0,h` when it keeps its left, `-h,0` when its
right). Worked example with illustrative coordinates: the two forward segments
`0-102=chr1:1001-1102:+(G1) | 100-200=chr2:5001-5100:+(G2)` (both `+`-strand genes) overlap
by 2 contig bases. G1 keeps them: `chr1:1102` retained left, `CIPOS=-2,0`; G2's end is
`chr2:5003` retained right (its first base past the two), `CIPOS=-2,0`; both `HOMLEN=2`.
Sliding the break 2 bases toward G1 gives `chr1:1100` / `chr2:5001`, the other end of the
interval.

**A stretch neither reference spells.** Bases neither side claims are not shared. At the
junction's own boundary they lie between crossed walls: gene A's reference stops spelling the
contig before gene B's starts (the junction TSV's `junction_interval` spans them). They are
untemplated bases, or a variant too close to the junction for the wall walk to cross (a
substitution within 4 bases of it: one mismatch is outweighed only by four matching bases after
it, from the walk's per-base scores `S_MATCH` and `S_MISMATCH`), and the contig cannot tell the two apart. Both records stay at the walls, each gene's last
base its reference spells, and both carry `CIPOS` spanning the stretch: `0,g` on an end that
keeps its left side, `-g,0` on one that keeps its right, for `g` bases, so each end's interval
reaches across the stretch and holds the true junction whichever reading is right. They carry no
`HOMLEN`/`HOMSEQ` (nothing is shared). Both `ALT`s carry the stretch as inserted sequence
(VCF 4.2 §5.4: `tINS[p[`, `tINS]p]`, `]p]INSt`, `[p[INSt`), so the pair spells the contig across
the join whichever reading is right. Each record writes the bases on its own forward strand:
read from the first end toward the second, they are written as read on the first end's record
when it keeps its left and on the second's when it keeps its right, reverse-complemented
otherwise. Worked example: gene A (`+`) spells the contig through `chr1:1097`, gene B (`+`) from
`chr2:5001`, with `CGT` between them: `chr1:1097` retained left with `CIPOS=0,3` and
`ALT` `tCGT[chr2:5001[`, `chr2:5001` retained right with `CIPOS=-3,0` and `ALT`
`]chr1:1097]CGTt`. *Change after v0.1.24 (audit 6, C6-005 with C6-002):* both positions were
written exact, with no `CIPOS`. *Change after v0.1.26 (audit 6, C6-009):* `ALT` carried no
inserted bases. Every boundary the anatomy's wall walk placed reads its stretch the same way
(*change after v0.1.26, audit 6 DEC-7 (c), NF-1:* only the junction's own boundary did). Bases
between two segments at a boundary the walk could not place (no walls) are inserted, not shared:
they leave both positions exact and carry no `CIPOS`, and both `ALT`s carry them the same way.
Without the contig's sequence each such base is written `N`.

Where the anatomy has three or more segments (`complex` with `segments:<n>` in
`KS_ANATOMY_REASONS`), each consecutive segment boundary is its own `BND` pair sharing the
junction's `EVENT`; on a `reciprocal` anatomy the two boundaries are the junction and its
reciprocal, each pair with its own `KS_CHAIN`; on an `undetermined` one (an `A::B::A'` contig no
fragment links, from a library whose fragments are too short to have linked it) they are
written as for `complex`, the chain through both pieces kept as read. An `A::B::A'` contig's
second join is also a junction row of its own when the reference reads the junction of the
contig's reverse complement, its *twin*, as a join (this needs `--reference`, a strand-annotated
fusion index and `--junction-boundaries`, on by default): the twin is then a junction contig for
that join (*change after v0.1.27, audit 7 C7-008:* only the contig's first A->B transition was a
junction, so the second join had a row only when another contig carried it). A boundary that is
another written junction's join is written once, under that junction's `EVENT`, by the rules
in "Decisions taken at implementation" (one join, one `BND` pair; reciprocal anatomy), except as
those rules say (a call keeps a join it shares with a rejected junction, which then also writes
it without `--vcf-pass-only`; a junction never gives up its own boundary, nor every boundary),
so such an `EVENT` can hold fewer pairs than its anatomy has boundaries.

A junction whose contig does not decompose into two segments (an index without transcript
coordinates, a window that cannot be fetched, an arm shorter than the anatomy's segment floor)
has no boundary to write. It is placed from its **walls** instead, and never as PASS: each end
at its gene's wall, `POS` the junction TSV's `breakpoint_a` / `breakpoint_b` exactly, keeping the
side its gene's bases lie on (as the table above reads a walled boundary). With no anatomy chain
there is no read-first side to give shared bases to, so neither end is moved across them: bases
both walls claim give both records `CIPOS` toward the other wall (`-h,0` on an end keeping its
left, `0,h` on one keeping its right) with `HOMLEN`/`HOMSEQ`, and crossed walls give both `CIPOS`
into the stretch as above. Such a record carries no `KS_ANATOMY`/`KS_CHAIN`; a junction that passes every gate but is placed this way is
`FILTER=undecomposed`. Every rejected junction is placed the same way, from its walls: only a
call's junctions are decomposed. A junction with neither an anatomy boundary nor both walls is
not written (it keeps its `J<n>` ordinal) and is counted on the writer's log line
(`n_junctions_unplaced`), except a judged junction with one wall (next).

### One-wall junctions: a single breakend from the known wall

A judged junction whose contig places only one wall has neither an anatomy boundary nor a BND
pair: a pair needs two positions. Every such junction is rejected, by `wall_na` (the
missing-wall guard, docs/FUSION_FILTER.md) or by an earlier gate (`shortarm`, `lowfrag`,
`samestart`, …) that fired first; a junction whose own verdict passes has both walls or none. It is still written, so the VCF stays a complete
account of what was assessed and carries the would-have-been-rescued set (decided 2026-10-13):
ONE record, a VCF 4.2 single breakend (§5.4.9) at the wall it has, the partner's position
unresolved, with the junction's own reason in `FILTER` by the same rule as every junction record.
Kintsugi wrote no single breakend before; these are the only records of that shape it writes.

- **Which wall:** the one the junction TSV places, with its side: `breakpoint_a` (`ID`
  `J<n>:0`) or `breakpoint_b` (`J<n>:1`), the same `:0`/`:1` a pair's records carry. `POS` is that
  breakpoint exactly. A junction with neither wall (or a wall with no side) has no
  coordinate and is not written (`n_junctions_unplaced`), as no candidate without a coordinate
  is.
- **`ALT`:** `t.` when the gene keeps its left of `POS` (gene A read forward, gene B read
  reverse), `.t` when it keeps its right (gene A reverse, gene B forward): the retained side the
  bracket forms read, with the mate replaced by `.`. `t` is `REF`.
- **`INFO`:** `SVTYPE=BND`, `EVENT=J<n>`, no `MATEID`; the rejected-junction keys as any rejected
  junction record (`KS_TYPE=junction`, `KS_GENES`, `KS_NSPAN`, the measurement keys, `KS_CONTIG`,
  `KS_GENE` of the known wall), no `KS_ANATOMY`/`KS_CHAIN`, and no `CIPOS`/`HOMLEN`/`HOMSEQ`
  (shared or unspelled bases are measured between the two walls, and one is missing).
  `KS_RESCUE_WOULD_PASS` (a flag) when the junction TSV's `rescue_would_pass` is `1`: the junction
  cleared `shortarm` only through the reference-window rescue and v0.1.26 passed it (only a
  `wall_na` junction can carry it).
- Never a call, so never in a `--vcf-pass-only` file. The writer's log line counts them
  (`n_single_breakends`).

### Bridged fusions: from the breakend rows

Each arm of a bridge is already an oriented breakend pair — that is what the chainer
verified. For an arm, the gene-side end is the breakend's `gene_wall_pos` and the
foreign-side end is its `foreign_boundary`: the segment's first base past the gene wall that
its reference spells, measured against the reference from the first placed k-mer back to the
wall (docs/OUTPUTS.md, `kmer_boundary`). Bases between the wall and it that the segment's
reference does not spell (untemplated bases at the junction) are not in the segment; the arm's
two records carry their count as `KS_UNTEMPLATED`, as a named breakend's carry
`KS_NAME_UNTEMPLATED`, and both records' `ALT` carry the bases themselves, read from the gene
wall outward in the arm's foreign consensus and written on each record's forward strand as a
junction's are (*change after v0.1.26, audit 6 C6-009*: the same rule for every BND pair; a lone
breakend's records follow it too). Until audit 6 (C6-007) the foreign end was the placed diagonal
extrapolated to the junction, which put those bases inside the segment: 5 untemplated bases
moved `POS` and `KS_BRIDGE_SPAN` by 5.

| column | value | retained side of that end |
|---|---|---|
| `junction_side` | `left` (foreign continues left of the gene block) | gene end: **right** |
| `junction_side` | `right` | gene end: **left** |
| `foreign_extends` | `right` (segment occupies boundary and rightward) | foreign end: **right** |
| `foreign_extends` | `left` | foreign end: **left** |

Worked example — again with illustrative coordinates. `BR1 PAX3::FOXO1`, arms `BE80`
(PAX3, wall chr2:222200000, `junction_side=left`, foreign chr9:86600000
`extends=right`) and `BE46` (FOXO1, wall chr13:40600000, `junction_side=right`,
foreign chr9:86604000 `extends=left`), `bridge_span=4001` (both boundary bases are in the segment):

    chr2   222200000  BR1:A0  N  [chr9:86600000[N     .  PASS  SVTYPE=BND;MATEID=BR1:A1;EVENT=BR1;KS_TYPE=bridge_arm;KS_GENES=PAX3::FOXO1;KS_GENE=PAX3;...
    chr9   86600000   BR1:A1  N  [chr2:222200000[N    .  PASS  SVTYPE=BND;MATEID=BR1:A0;EVENT=BR1;...
    chr13  40600000   BR1:B0  N  N]chr9:86604000]     .  PASS  SVTYPE=BND;MATEID=BR1:B1;EVENT=BR1;KS_TYPE=bridge_arm;KS_GENES=PAX3::FOXO1;KS_GENE=FOXO1;...
    chr9   86604000   BR1:B1  N  N]chr13:40600000]    .  PASS  SVTYPE=BND;MATEID=BR1:B0;EVENT=BR1;...

Biology check: PAX3 and FOXO1 are both `−`-strand genes, so the 5′ partner keeps its
*high*-coordinate side (PAX3 retained right ✓) and the 3′ partner its *low* side
(FOXO1 retained left ✓); the 4,001 bases of chr9 from one foreign end to the other, both
included (`bridge_span=4001`, `KS_BRIDGE_SPAN`), are the inferred insertion, entered in the same
orientation from both arms. Functional PAX3::FOXO1
with an insertion bridge — if the inference holds (below).

A `partner-seq`-placed arm still has a `place`, so it orients the same way;
`KS_PLACEMENT` (`kmer` or `partner-seq`) discloses how the foreign end was decided.

**What a bridged record asserts.** Two things, of different standing. *Observed*: two
read-supported single-gene breakends of different genes — each a gene-side junction (`POS` of
`:A0`/`:B0`) carried by its own independent molecules (`KS_NSPAN`), and each with its foreign
tail placed (`POS` of `:A1`/`:B1`, the junction-adjacent foreign base, and the bracket's side)
by the route `KS_PLACEMENT` names — and the two placements on one chromosome within
`--bridge-max-span`, facing each other (each tail runs into the interval between them; they may
overlap by at most the chainer's bracket tolerance, `BRACKET_TOLERANCE`, 50 bases). *Inferred*: that one derivative carries the
reference sequence between the two placements. No read spans that segment — each read crosses
one junction, gene to foreign — so its content and length are the reference's, not the
sample's; the two arms were never observed on one molecule; the bridged route computes no
5′/3′ order (the bracket forms orient each junction, not the fusion); and a tail placed by the
`partner-seq` route was found unique only inside the window its partner brackets, never checked
against the rest of the genome (the `kmer` route's placing k-mers are genome-unique by
construction). `KS_BRIDGE_SPAN` is the length of that reference segment, signed as the
breakends TSV's `bridge_span` (0 when the arms abut, negative when their boundaries cross). Every
bridge-arm record (`KS_TYPE=bridge_arm`) asserts exactly this, and the header's
`##kintsugi_bridged=` line states it in one sentence with the run's `--bridge-max-span`. The HTML report shows the same split for each bridge, arm by arm
(docs/OUTPUTS.md, "HTML report").

### Named breakends: from the named row

A named breakend is one junction with both ends known: the gene-side wall (the last gene base,
sequence-defined) and the partner locus (the partner's first base, past any untemplated bases,
`KS_NAME_UNTEMPLATED`). Records `NB<n>:0` (gene end)
and `NB<n>:1` (partner end):

| column | value | retained side of that end |
|---|---|---|
| `junction_side` | `right` (foreign sequence follows the wall) | gene end: **left** |
| `junction_side` | `left` | gene end: **right** |
| `partner_strand` | `+` (the tail runs rightwards from `partner_pos`) | partner end: **right** |
| `partner_strand` | `-` (the tail runs leftwards, on the reverse strand) | partner end: **left** |

Worked example with illustrative coordinates: gene G1 (a `+`-strand gene) walled at chr5:1000
with `junction_side=right`, tail named at chr7:5000 in G2 (a `−`-strand gene) with
`partner_strand=-`, so the tail reads G2 in sense and the order is G1::G2:

    chr5  1000  NB1:0  N  N]chr7:5000]  .  PASS  SVTYPE=BND;MATEID=NB1:1;EVENT=NB1;KS_TYPE=named_breakend;KS_GENES=G1::G2;KS_NSPAN=12;KS_NAME_MARGIN=2;KS_NAME_LEN=120;KS_NAME_UNTEMPLATED=0;KS_NAME_ORDER=5to3;KS_NAME_FUSION=G1::G2;KS_NAME_THIN;KS_GENE=G1
    chr7  5000  NB1:1  N  N]chr5:1000]  .  PASS  SVTYPE=BND;MATEID=NB1:0;EVENT=NB1;...;KS_GENE=G2

Both ends keep their left side: G1's sequence up to 1000 continues into chr7 read downwards
from 5000 — the reverse strand, as `partner_strand=-` says. A partner that two genes tie for
(the named row's `partner` is `GENE1/GENE2`) carries that label in `KS_GENES`, in the partner
end's `KS_GENE` and in `KS_NAME_FUSION`. A junction with exact microhomology (`wall_lo` < `wall_hi` in
the named row) is placed at the end that gives the homology to the gene, and both records carry
`CIPOS`: the gene end `-h,0` when `junction_side=right` (`0,h` when `left`), the partner end
`-h,0` when `partner_strand=+` (`0,h` when `-`), for `h` = `wall_hi - wall_lo` bases. The
untemplated bases themselves (`KS_NAME_UNTEMPLATED` of them) are in both records' `ALT`, read
from the gene wall toward the partner and written on each record's forward strand as a
junction's are: in the example above, with `TCG` after the wall, `NTCG]chr7:5000]` on the gene
end and `NCGA]chr5:1000]` on the partner end (*change after v0.1.26, audit 6 C6-009*). `KS_NAME_THIN` marks a name that
holds at margin 2 but not at 3: some other locus in the genome is exactly two edits from the
tail.

**A named event can be a junction event too.** The named route and the pair path find the same
DNA junction independently, so one junction can be written twice: a `J<n>` event from its
contig and an `NB<m>` event from its named tail, at the same two positions (within 2 bp, `MERGE_WALL_TOL`, plus
the named call's microhomology on the partner side) with the same bracket forms. It is ONE
call: the calls TSV merges them into one row (`call_classes` lists both). The named records
then carry `KS_NAME_JUNCTION=J<n>`, naming the junction event they repeat; count fusions by
calls, or skip an `NB` event that carries it. The rule is the calls TSV's own same-junction
test (`orientation_conflict` in docs/OUTPUTS.md), decided once and read by both outputs.
`KS_NAME_FUSION` is the named record's own reading of that junction and stays. When it names a
different 5' partner from the one the junction's own contig reads (the calls TSV's
`orientation_conflict` = yes), the named records also carry the `KS_NAME_CONFLICT` flag, and the
call keeps the pair path's order (`KS_CHAIN` of the `J` event). A named breakend at a different
junction, such as the reciprocal derivative, carries neither key.

## The header

    ##fileformat=VCFv4.2
    ##source=kintsugi <version> (commit <git commit>, dirty: <yes|no|unknown>)   … as `kintsugi --version`
    ##reference=<--reference path>
    ##kintsugi_vcf_scope=Only FILTER=PASS records are calls and reportable. …   (see "Filtered records")
    ##kintsugi_bridged=A bridged call (KS_TYPE=bridge_arm) asserts two read-supported …   (when the breakend pass ran; see "What a bridged record asserts")
    ##contig=<ID=chr1,length=248956422>   … from the FASTA index, every contig, in index order
    ##kintsugi_<key>=<value>              … one line per provenance key (docs/OUTPUTS.md "Provenance"), same record as the parquet metadata
    ##INFO / ##FILTER / ##FORMAT           … below
    #CHROM POS ID REF ALT QUAL FILTER INFO FORMAT <sample_id>

Provenance in the header means a VCF alone identifies the binary, index, reference
and every resolved parameter that produced it — the same guarantee the parquet gives.

`##kintsugi_bridged=` (not a provenance key) is written whenever the breakend pass ran, so
whenever a bridged record could be present, bridged records or not. Its one sentence, with
the run's values filled in:

    ##kintsugi_bridged=A bridged call (KS_TYPE=bridge_arm) asserts two read-supported single-gene breakends of different genes whose foreign tails place on one chromosome within --bridge-max-span 25000 bases of each other, facing (each tail runs into the interval between the two placements, which may overlap by at most 50 bases), plus a reference-based inference that one derivative carries the reference segment between the two placements: no read spans that segment, the two arms were not observed on one molecule and 5'/3' order is not determined (KS_BRIDGE_SPAN is that segment's length in bases, signed: 0 when the arms abut, negative when they cross)

## Columns

**`ID`** — `J<n>:0` / `J<n>:1` for a direct junction, `n` = the junction's 1-based data row in
the `--fusion-junction-calls` TSV of the same run (records in their order, each record's
junctions in theirs: the TSV's own loop), counted over EVERY junction whether written or not,
so `J<n>` opens that junction's own TSV row and does not move with the filter set; with
`--vcf-pass-only` the IDs therefore have gaps (`J1`, `J3`) where a rejected junction is not
written (*change after v0.1.25, audit 6, C6-026:* `n` counted only the junctions the VCF wrote, so a junction that
was no call ahead of one that was shifted every later ID by one onto another candidate's row;
`KS_GENES` + `KS_ISOFORM` name the row too, and still do); `BR<n>:A0`,`:A1`,`:B0`,`:B1` for a
bridge, reusing the breakend TSV's `BR<n>` so the two outputs cross-reference; `NB<n>:0`/`:1`
for a named breakend (the calls' `named_id`) and `NR<n>:0`/`:1` for a placed named-breakend tail
that was not named (`n` = its data row in `--fusion-named-breakends-output`); `BE<n>:0`/`:1` for
an opt-in lone breakend. `EVENT` is the prefix without the suffix. Ordinal IDs are stable across a
re-run of the same inputs (outputs are deterministic) but not across versions; the
identity that survives versions is in `INFO`.

**`REF`** — the reference base at `POS`. **`QUAL`** — `.` in v1 (the Background TSV's
`support_score`, the contigs FASTA's `score` until v0.1.28, is a support score, not a Phred error
probability; do not dress it up as one).

**`FILTER`** — `PASS` on the calls, otherwise one reason: the reason the record's TSV row's
columns give, copied (`junction_filter`, the named-breakends `verdict`), or derived from them
for `junction_span`, `junction_spanning` and `undecomposed`, which no TSV writes as a verdict
(see "Filtered records"). Single-valued: the contig verdict checks its gates in a fixed order (`nojunction`, `shortarm`,
`nobreakpoint`, `lowfrag`, `mismatch`, `highdup`, `samestart`, `lowcoherence`, `wall_na`; the
order is not by cost) and reports the first that fails, and the VCF copies that rather than computing every failing gate,
so the parquet, the TSVs and the VCF never disagree about why. The `##FILTER` lines declare
each value the run's parameters do not switch off, with the threshold in force (and any value
written that the parameters did not predict). A declared value is not always one that can
occur: `junction_span` and `junction_spanning` are declared whenever `--min-junction-spanning-molecules`
is above 0, though at the defaults the junction gate cannot fail a junction (see "Terms used
below").

**`INFO`** — reserved keys as defined by the spec; kintsugi keys prefixed `KS_` so they
can never collide with another caller's when VCFs are merged.

| key | type | on | meaning |
|---|---|---|---|
| `SVTYPE` | String | all | always `BND` |
| `MATEID` | String | all but a single breakend | the other record of this pair |
| `EVENT` | String | all | groups the records of one event, a call or a judged candidate: two per boundary (so two for a simple junction, more for a complex contig), four for a bridge, one for a single breakend |
| `KS_TYPE` | String | all | `junction` / `bridge_arm` / `breakend` / `named_breakend` |
| `KS_GENES` | String | junction, bridge_arm, named_breakend | `GENE_A::GENE_B` in canonical (ascending gene-index) order — an identity key, never an orientation claim; absent on a lone `breakend` record, which has one gene (`KS_GENE`) |
| `KS_GENE` | String | all | the gene at THIS record's `POS`: the panel gene; on a junction record whose end the contig anatomy attributes to another gene's segment (an off-transcript segment inside another annotated gene, `--gene-annotation`), that host gene, whose side the VAF pass does not measure (`VF`/`AF` `.`); `.` on a foreign end |
| `KS_ISOFORM`, `KS_N_ISOFORMS` | Integer | junction | as the junction TSV |
| `KS_NSPAN` | Integer | all | independent molecules: a junction's representative-contig `independent()` (duplicate- and UMI-collapsed, plus recruits: the count the support floor judged); an arm's `n_molecules`; a named breakend's carrying molecules |
| `KS_NSPAN_RAW` | Integer | junction | raw spanning fragment names over the merged contigs (`n_spanning`), before collapsing; disclosed, not what the junction gate reads (independent molecules, `KS_NSPAN`, since audit 7 C7-004) |
| `KS_SUPPORT` | Integer | junction | the pair's `supporting_fragments` |
| `KS_PANEL_UNIQUE` | String | junction | the gene(s) of the junction identified by panel-unique k-mers only (the junction TSV's `panel_unique_arm`): the gene is certain; its `POS` is the annotated copy's coordinate and the bases could be any copy. Absent when every arm carries a genome-unique k-mer |
| `KS_ANATOMY` | String | junction | `simple` / `complex` / `reciprocal` / `undetermined`; `complex` = one or more reasons in `KS_ANATOMY_REASONS` |
| `KS_ANATOMY_REASONS` | String | junction | the anatomy's complexity reasons, comma-separated (on a `complex` record, why it is complex; a `reciprocal` or `undetermined` record carries the reasons its linking check read, `segments:3` and the linking evidence, beside its own verdict; *the header said any listed reason makes the anatomy complex until the audit 7 fix review, F3-1*): `insertion:<n>bp` (an interior contig stretch of at least 10 bases, `MIN_INSERTION`, no segment places), `unplaced_end:<n>bp` (a contig end of at least 25 bases, `MIN_END_UNPLACED`, no segment places), `inversion` (consecutive segments on one chromosome read in opposite directions, unless both read in their own genes' sense: two opposite-strand neighbours fused in sense, the EML4::ALK class, are `simple`), `antisense:<gene>` (a segment read antisense to its gene while others read sense), `segments:<n>` (more than two segments), `off_transcript:<gene>:<kb>` (a segment at least 10 kb outside its gene's transcript, `OFF_TX_FLAG`), `single_gene:<gene>` (both segments in one gene); on an `A::B::A'` contig the linking check's evidence, `linking_fragments:<n>`, with `junction_fragments:<n>` (fragments crossing either junction), `linking_needs:<bp>` and `library_fragment:<bp>` (or `NA`) when it is 0; absent when there is none (*added after v0.1.26, DEC-7*) |
| `KS_CHAIN` | String | junction | `anatomy_chain`; on `reciprocal`, this pair's own junction |
| `KS_CONTIG` | String | junction | the junction's representative contig, as DRAGEN's `CONTIG` — makes the record self-contained for review. As the contigs FASTA writes it: 5'->3' where its junction reads a 5' partner (*change after v0.1.28, audit 7 C7-062*: as assembled). Written on every junction record whose contig is known, rejected ones and single breakends included (since C6-026), so the cost is one contig per record (two per boundary written, one for a single breakend), not one per call; `--vcf-pass-only` keeps it to the calls' records |
| `KS_BRIDGE_SPAN` | Integer | bridge_arm | bracketed segment length, signed as the breakends TSV's `bridge_span` (docs/OUTPUTS.md): 0 when the arms abut, negative when their boundaries cross. The segment is inferred from the reference, not read-spanned (see "What a bridged record asserts") |
| `KS_PLACEMENT` | String | bridge_arm, breakend | `kmer` / `partner-seq` |
| `KS_PLACEMENT_AMBIGUOUS` | Flag | junction | the anatomy segment at this end matches several places in its gene's window equally well (a repeat), and neither the junction's walls nor the gene's transcript tell them apart; its coordinates are one copy, kept by coordinate (`anatomy_detail`: `placement_ambiguous`; see above) |
| `KS_UNTEMPLATED` | Integer | bridge_arm, breakend | `kmer`-placed arm: bases between the gene wall and the foreign end that the segment's reference does not spell (the breakends TSV's `untemplated_len`), on both records of the arm; absent when not measured |
| `KS_VAF`, `KS_VAF_CI` | Float | junction | combined junction allele fraction and its 95% interval, from the VAF pass, measured at THIS junction's own breakpoints: each passing junction of a call carries its own (*change after v0.1.25, audit 6 C6-023:* every junction carried the call's one VAF). **Research-only**: present, with its `##INFO` line, only when `--fusion-vaf-output` is given (see below); absent then when the `--bam` is not indexed (the VAF pass measures nothing; the `VF`/`AF` sample values are `.`), and on a junction whose breakpoints did not converge. Written on a call's records only: a rejected junction record carries no VAF field (`VF`/`AF` are `.`), even where the VAF pass measured that junction (a pair's representative; the VAF TSV has its row) |
| `KS_SPAN_OWN`, `KS_MM_RATE`, `KS_DUP_RATIO`, `KS_ARM_RUN`, `KS_STARTS`, `KS_ONE_LOCUS`, `KS_COHERENT`, `KS_RECRUITS` | Integer / Float / String | junction, rejected | the representative contig's measurements the contig verdict read, built by the verdict's own construction (`ContigMetrics::for_contig`); `.` when unmeasured. With `KS_NSPAN` (what `lowfrag` and the junction gate read) they show how close a rejected junction came to each gate; `KS_NSPAN_RAW` beside them is disclosure only |
| `KS_RESCUE_WOULD_PASS` | Flag | junction, `wall_na` | the junction TSV's `rescue_would_pass` is `1`: the would-have-been-rescued set, listed for review, never a call; on a `wall_na` junction's single breakend only (only such a junction can carry it) |
| `CIPOS` | Integer | junction, named_breakend, bridge_arm, breakend | the interval of equally likely positions of this end where exact microhomology leaves the break anywhere across `h` bases (`-h,0` or `0,h`; see "Microhomology" above and "Named breakends"; on a named breakend, the contiguous run of equally likely walls next to `POS`, not an equally likely wall cut off from it by a less likely one, audit 7 C7-020); on a junction whose walls cross, the stretch of `g` bases neither reference spells, into which this end may extend (`0,g` when it keeps its left, `-g,0` when its right; see "A stretch neither reference spells" above; both `ALT`s carry those bases, C6-009); at any walled junction boundary, also every position an indel reading of the wall walk within a factor of 100 puts this end at, and the stretch such a reading of the other end leaves to neither reference (the hull, so it only widens; see "Two readings of a short window" above; *change after v0.1.29*); on a bridge arm's or lone breakend's foreign end, `0,u` or `-u,0` where the molecules agreed on no base at the `u` positions next to the segment's first base and none voted the reference's: those bases are given to the segment (an undecided base is never written as inserted sequence) and the break may lie up to `u` bases further (audit 8 G1-1); absent when the position is exact |
| `HOMLEN`, `HOMSEQ` | Integer, String | junction | the microhomology at this boundary. At the junction's own boundary (the anatomy boundary its walls lie on), the bases both walls claim (gene A's reference spelling the contig past where gene B's starts); a junction written from its walls alone carries the same. At every other boundary (a complex contig's further joins, the reciprocal junction of an `A::B::A′` contig), the two segments' overlap, which at a boundary the anatomy's wall walk placed is the bases both its walls claim (*change after v0.1.26, audit 6 DEC-7 (c), NF-1*). Every boundary takes the overlap when the walls are not both read or lie on no boundary. On a decomposed junction these are the junction TSV's `homology_len`/`homology_seq` (NA there for a junction written from its walls alone). `HOMSEQ` is on the forward strand at this record's `POS`; both are absent when no bases are shared |
| `KS_PLACEMENT_AMBIGUOUS` | Flag | junction | the anatomy segment at this end matches several places in its gene's window equally well (a repeat) and neither the junction's walls nor the gene's transcript tell them apart: its coordinates are one copy, kept by coordinate (`anatomy_detail`'s `[placement_ambiguous:<GENE>:<n>]`; see "Repeats" above). On a record written from the anatomy only |

The named-breakend keys (`KS_NAME_*`) are listed in `OUTPUTS.md`.

`SVINSSEQ` is not used: the inserted bases are written in both `ALT`s (VCF 4.2 §5.4; see "A
stretch neither reference spells" above).

**`FORMAT` / sample column** — one sample, named by `sample_id`. No `GT`: this is a
somatic structural caller and a genotype would be an invention (Manta and DRAGEN
somatic omit it too).

| key | Number | meaning |
|---|---|---|
| `VF` | R | fragments for ref,alt at THIS breakend's side, from the VAF pass (the counts of the gene at this record's POS — `KS_GENE` — whichever of the pair it is, including on calls reoriented 5'→3') — DRAGEN's convention, so the harness's depth rules read it unchanged |
| `AF` | A | this side's VAF |
| `MOL` | 1 | `KS_NSPAN` again, per sample, for tools that only read the sample column |

**VAF is research-only; computed and written only with `--fusion-vaf-output`.** Without that
flag the VAF pass does not run and the VCF carries no VAF at all: no `KS_VAF`/`KS_VAF_CI` in
`INFO`, no `VF`/`AF` in `FORMAT` (the sample column is `MOL` alone), and none of their
`##INFO`/`##FORMAT` definitions. Every other field and header line is the same either way.
With the flag, `KS_VAF`, `KS_VAF_CI`, `VF` and `AF` are written as above, measured only for a
call's junction records: the VAF pass measures a call's junctions whose breakpoints converge
(the VAF TSV's rows), on the pair's two genes. `VF` and `AF` are `.` (and `KS_VAF`/`KS_VAF_CI`
absent) on every other record: a bridge arm, a lone breakend, a named breakend, a rejected
junction (judged, not a call), a call's junction the pass did not measure, and a junction end
whose `KS_GENE` is a host gene from the annotation rather than one of the pair's genes. (v0.1.21 ran the VAF
pass for `--vcf-output` alone and wrote VAF into the VCF; v0.1.22 restores v0.1.20's rule
that only `--fusion-vaf-output` runs it, and drops the fields entirely rather than writing `.`.)

## Acceptance

Three tests, and the feature is not done until all three hold. **All three held at
implementation** — results after each.

1. **`bcftools view` accepts it** and `bcftools sort` round-trips it. Records are
   written sorted by contig (index order) then `POS`, so the file is valid without a
   sort step. *(Structural validity is also pinned by the integration test
   `vcf_output_writes_the_junction_as_an_oriented_bnd_pair`.)*
2. **Normalisation round-trip.** A VCF consumer pairing the `FILTER=PASS` `BND` records by
   `MATEID` and reading `KS_GENES` must recover exactly the `PASS` pairs of the calls TSV
   plus the `bridged` rows of the breakends TSV. This is the test that the VCF says the same
   thing as the parquet. Checked on a bridged-only sample and on a two-junction direct
   sample: every record's `ALT` must name its mate's position, and every pair of forms
   must be a legal reciprocal.
3. **Orientation against an independent caller.** On a specimen where DRAGEN and
   kintsugi call the same junction, the bracket forms must agree record for record.
   This is the test that the retained-side table is right, and it also catches a `POS`
   off by one between the two coordinate sources. Where a position does differ, expect
   it to differ by the microhomology the other caller annotates there, within the
   records' `CIPOS`: kintsugi gives the shared bases to one side ("Microhomology" above),
   where a caller reporting the leftmost position lands at the other end of the interval.
   The results of this comparison are in the private validation record.

Two things the validation checks surfaced that are properties of the run, not of the
VCF, and worth knowing when reading one:

- **`KS_GENES` is an identity key, not an orientation.** The first cut wrote the
  pair's 5′→3′ label there. On a reciprocal translocation that vote — taken over both
  junctions' reads at once — lands on one order for both junctions, while each
  junction's own `KS_CHAIN` correctly reads the functional order on one and the
  reciprocal on the other. A pair-level order is undefined when a pair has two
  junctions, so `KS_GENES` is now canonical on every record type and the only fields
  that state orientation are the ones that know it per junction: `KS_CHAIN` and the
  brackets.
- **`VF`/`AF`/`KS_VAF` from an evidence-BAM run are not allele fractions.** An evidence
  BAM holds the fusion-supporting reads only, so the ref count at each breakend is
  near zero and the VAF reads ≈1. They mean what they say only on a run over the full
  BAM.

Plus the usual: `tests/outputs_doc.rs` checks that the `##INFO`, `##FORMAT` and `##FILTER` IDs
the code declares are exactly the ones the "VCF" section of `OUTPUTS.md` lists
(`vcf_header_ids_match`), and that its `FILTER` table's meanings are the code's
(`vcf_filter_meanings_match_the_doc_and_nobreakpoint_is_the_sequence_rule`). No test compares
this page's `INFO` or `FILTER` tables with the code (one reads a single phrase of its `KS_VAF`
row, `tests/report_template.rs`), so `OUTPUTS.md` is the reference when the two differ.

## Decisions taken at implementation

- **Plain text, or bgzipped and indexed for a `.gz` path.** A `--vcf-output` ending in `.gz`
  is written BGZF-compressed with a tabix index at `<path>.tbi`, through the htslib the binary
  already links (no new dependency); decompressed, it is the plain file byte for byte, and the
  file and its index are moved into place together (both or neither). Any other path is plain
  text, as before. *Change after v0.1.30: plain text only, a consumer that needed an index ran
  `bgzip` and `tabix`.* A tabix index places each record at its own `CHROM`/`POS`: a region
  query returns the breakends inside the region, not their mates elsewhere (a `BND` record
  names its mate in `ALT` and `MATEID`), as for any caller's breakend VCF.
- **`--help` heading.** Stays under "Diagnostic / emit-only outputs" with every other
  `--*-output` flag: that heading means "changes no call", which is exactly the
  guarantee this output makes, and `--tsv-output` lives there too.
- **`KS_GENES` is canonical on every record that carries it** (every record but a lone
  breakend's; ascending gene index, the breakend TSV's convention), so it matches across
  junctions of one pair, across samples and against the bridged rows. It deliberately does
  NOT carry 5′→3′; see below.
- **Complex anatomy.** Each consecutive segment boundary is its own `BND` pair,
  `J<n>.<b>:0`/`:1`, all sharing `EVENT=J<n>`; `KS_ANATOMY=complex` marks them.
- **One join, one `BND` pair.** A contig offers every gene-to-gene transition of its k-mer
  labels to junction merging, each with the walls a contig of that join alone would carry (read
  by the same wall walk over the two label blocks that meet there, oriented gene A first). A
  further boundary with another junction's walls, on the same sides, IS that junction: it joins
  that junction's row (`n_contigs_merged`, its spanning molecules in `n_spanning`) and is written
  once, as that junction's `BND` pair, when that junction is written; this contig's other
  boundaries keep their `J<n>.<b>` index. A further boundary joins a junction only on complete
  walls (never on shared molecules), joins at most one, and never merges two junctions, so which
  contigs represent junctions, and every verdict, is unchanged by it. The shape: a balanced
  translocation with a stretch of B on both derivatives assembles an `A::B::A'` contig and also
  a contig of one derivative's join alone; that join used to be written twice (*change after
  v0.1.24, audit 6 C6-024*). With rejected junctions written as well (C6-026), the join goes to
  the other junction only when that keeps a call's records where they were: a call's record
  (`PASS`, or a PASS call's `junction_span`) gives it up only to another call's record written
  from its anatomy, never to a rejected junction's. A junction that is no call gives a join up to
  any junction written as `BND` pairs (a single breakend writes no join, so nothing goes to one).
  That second branch only keeps the rule total: no rejected junction has a further boundary to
  give up, since only a call's junctions are decomposed and a junction written from its walls has
  one boundary, its own. A junction never gives up its own boundary (the one its walls lie on),
  and never every boundary: when all of them would go elsewhere (possible only when its walls lie
  on none), it keeps them all, and those joins are then written under both junctions. So the
  `PASS` records are those of the calls-only VCF, and a join a call shares with a rejected
  junction can appear under both, `PASS` once. **Except the contig's own reciprocal twin**
  (OUTPUTS.md `twin_of`, audit 7 C7-008): a join the twin is goes to the twin whatever the twin's
  verdict, so each join of an `A::B::A'` contig is written once, with its own verdict and
  `KS_NSPAN` (*change after v0.1.28, audit 8 ACC-1; Mark: B*: a failing twin's join stayed a
  `PASS` record of the call, carrying the other join's count, beside the twin's rejected record).
- **Reciprocal anatomy.** An `A::B::A'` contig no fragment links across (OUTPUTS.md, junction
  calls) is the fusion junction and its reciprocal, not one molecule. Each boundary written from
  its anatomy carries its own junction's `KS_CHAIN` (`A::B`, `B::A`) rather than a chain through
  both, under `KS_ANATOMY=reciprocal`: what the records do not claim is a molecule. The reading
  needs the zero to mean something: only when the library's median fragment could have spanned
  the inner piece with an anchor on each side; otherwise the anatomy is `undetermined` and the
  boundaries are written as for `complex` (OUTPUTS.md, junction calls).

  *Change after v0.1.27 (audit 7 C7-008):* such a contig is also emitted reverse-complemented,
  its *twin*, wherever the reference reads the twin's junction as a join, so its second join is
  a junction of its own, with its own junction-TSV row, verdict and `J<m>` (the contig and its
  twin count toward both joins' junctions, `n_contigs_merged`). One junction-TSV row is still one
  `EVENT`, so the two joins are normally two events, and which records each holds follows the
  shared-join rule above:
  - **Both joins are calls**: two `EVENT`s, `J<n>` and `J<m>`, each with one `BND` pair at its
    own join; each junction's other boundary is the other junction's, written once, there. A
    pair keeps its boundary index in its ID (`J<n>.<b>`) when its junction's representative
    contig is the `A::B::A'` contig or its twin.
  - **One join is a call, the other join's junction is rejected.** When the rejected junction is
    the call contig's own twin (or the call is the twin of the rejected junction's contig), the
    call's `EVENT=J<n>` holds one `PASS` pair at its own join and the second join is written once,
    under the twin's `J<m>` with the twin's reason in `FILTER` (not at all with `--vcf-pass-only`):
    each join of the contig is written once, with its own verdict (*change after v0.1.28, audit 8
    ACC-1*: the call kept both boundaries as `PASS` and the second join was in the file twice).
    Only when the rejected junction is represented by another contig of that join, not the twin,
    does the call keep both boundaries under `J<n>`, both `PASS`, with the rejected junction written
    again from its walls as `J<m>`; read that second `PASS` pair as a boundary of the call's contig,
    not a verdict on the join (its verdict is its junction-TSV row and `J<m>`'s `FILTER`), and count
    the call once, by its `EVENT`.
  - **The second join has no junction of its own** (no twin, because the reference does not
    read the twin's junction as a join, and no other contig of that join): the call's
    `EVENT=J<n>` holds both pairs, `J<n>.0` and `J<n>.1`. Before C7-008 this was the decision for
    every reciprocal contig whose second join no other contig's junction carried (a carried one
    has gone to that junction since audit 6 C6-024, above): one `EVENT` because VCF's `EVENT`
    groups the breakends of one rearrangement, and a balanced translocation is one rearrangement
    with two junctions.
- **Junctions with no decomposable anatomy are written from their walls**, with
  `FILTER=undecomposed` when they otherwise pass (they were dropped, with only a log count,
  before the rejected records existed). A judged junction with one wall is written as a single
  breakend from it, its own reason in `FILTER`. Only a junction with neither an anatomy boundary nor both walls, and no single
  breakend, is left out, counted on the log line (`n_junctions_unplaced`).

## Filtered records

**What appears.** Every candidate that has a junction coordinate, PASS or rejected, so a
reviewer can tell a candidate the caller saw and rejected from one it never saw:

- every junction the contig filter judged — every row of `--fusion-junction-calls` — as `J<n>`,
  `n` its row: a call's junction placed from its anatomy, every other from its walls (never
  decomposed for the VCF), a junction with one wall as a single breakend from it;
- every bridged fusion and named breakend (`BR<n>`, `NB<n>`), as before; and every placed
  named-breakend tail that was evaluated and not named (`NR<n>`; `short`, `lowsupport`,
  `cert-fail`). A `named` tail that is not its pair's call — a weaker tail of a pair already
  called — is represented by the pair's `NB` record and not written again.

**What does not**, because it has no junction coordinate to put in `POS`: gene pairs with no
assembled junction, junctions with neither an anatomy boundary nor both walls (but a junction
with one wall is a single breakend), bridge proposals
that lost the arm-exclusivity contest (chaining keeps only the winners, so a rejected bridge does
not exist as a candidate once chaining returns), sub-floor and non-PASS lone breakends (the
breakends TSV is their audit), `unplaced` named-breakend tails, and anything the calls TSV
carries without a breakpoint. A PASS call none of the junctions it is written through
decomposed is among them, or is written only as judged candidates from its walls
(`undecomposed`, or `junction_span` for a gate-failed call's representative; see "Scope");
qc.json counts such calls (`n_pass_calls_without_vcf_record`). The header says so, for a reader
who has only the file:

    ##kintsugi_vcf_scope=Only FILTER=PASS records are calls and reportable. Every other record is a candidate the caller judged, with its reason in FILTER. Select FILTER=PASS (bcftools view -f PASS), as for other callers' VCFs; --vcf-pass-only writes those records alone. A PASS call none of whose junctions passes the spanning gate is written as FILTER=junction_span, so a PASS-only filter drops it; the calls parquet/TSV lists it. Candidates with no junction coordinate - gene pairs with no assembled junction, junctions whose contig neither decomposed nor has both walls, bridge proposals that did not chain, lone breakends (unless --vcf-breakends, which writes the PASS ones as FILTER=lone_breakend), named-breakend tails that were not placed - are not written; the calls parquet/TSV is the complete record. Of those junctions, a judged junction with one wall is written from it as a single breakend (ALT t. or .t, no MATEID; the partner's position unresolved), its own reason in FILTER. A PASS call has no call record here when no junction it is written through decomposed against the reference (its junctions that pass the spanning gate; for a call none of whose junctions passes it, each junction eligible to represent it, tried strongest first, the first that decomposes representing it). Each such junction with both walls is written from them as a judged candidate with its reason in FILTER (undecomposed for one that passes the spanning gate, junction_span for the representative of a call none of whose junctions passes it); one whose contig neither decomposed nor has both walls is not written (its own verdict passed, so it has no wall: one wall fails wall_na). The call's other junctions are written as any judged candidate is (junction_spanning for one that clears its contig verdict but not the spanning gate). The run's qc.json counts these calls (n_pass_calls_without_vcf_record, written when not 0) and its log warns

With `--vcf-pass-only` the line reads instead:

    ##kintsugi_vcf_scope=Only FILTER=PASS records are calls and reportable. Written with --vcf-pass-only: the PASS records, plus a PASS call none of whose junctions passes the spanning gate, written through its representative junction (FILTER=junction_span), which a PASS-only filter drops; the calls parquet/TSV lists it. No other judged candidate is written (without --vcf-pass-only each is, with its reason in FILTER); the calls parquet/TSV is the complete record. A PASS call has no record here when no junction it is written through decomposed against the reference (its junctions that pass the spanning gate; for a call none of whose junctions passes it, each junction eligible to represent it, tried strongest first, the first that decomposes representing it). Without --vcf-pass-only each such junction with both walls is written from them as a judged candidate (FILTER=undecomposed, or junction_span for the representative of a call none of whose junctions passes the spanning gate); one whose contig neither decomposed nor has both walls is never written (its own verdict passed, so it has no wall: one wall fails wall_na). The run's qc.json counts these calls (n_pass_calls_without_vcf_record, written when not 0) and its log warns

**`FILTER` vocabulary.** Single-valued: the reason the record's TSV row gives, copied from its
columns or, for `junction_span`, `junction_spanning` and `undecomposed`, derived from them as the
"from" column says; no TSV writes those three as a verdict (OUTPUTS.md lists each id's meaning,
the text its `##FILTER` line is built from):

| `FILTER` | from | meaning |
|---|---|---|
| `PASS` | `junction_pass=true`, with anatomy, in a PASS call; a bridge; a named call | a call |
| `nojunction`, `shortarm`, `nobreakpoint`, `lowfrag`, `mismatch`, `highdup`, `samestart`, `lowcoherence`, `wall_na` | `junction_filter` | the contig verdict's first failed gate, checked in the fixed order the ids are listed here (`docs/FUSION_FILTER.md`, "checked in this order"; the order is not by cost); `nobreakpoint` is the sequence rule (`one_locus`: a gene's reference spells the contig across the junction); `wall_na`, checked last, the missing-wall guard (a wall NA). A rejected junction is written from its walls, as ONE single breakend (`ALT` `t.`/`.t`, no `MATEID`; see "One-wall junctions") when it has one, whatever its reason; `KS_RESCUE_WOULD_PASS` on the would-have-been-rescued `wall_na` ones; not written when no wall is placed. qc.json counts the `wall_na` junctions (`n_junctions_wall_na`) |
| `junction_span` | a PASS call none of whose junctions has `junction_pass=true` (possible only when `--min-junction-spanning-molecules` is set above `--min-contig-molecules`) | the junction the call is written through, rather than left out of the VCF (the call is `fusion_junctions::gate_failed`; the junction is its representative, `assemble::representative_junction`, or, when that does not decompose, the first junction after it in `assemble::ranked_junctions` that does); checked first. The call is PASS but this record is not, so a PASS-only filter drops it: the calls TSV/parquet (and, later, the sign-out record) is the deliverable that lists it |
| `junction_spanning` | `junction_filter=PASS`, `junction_pass=false` | cleared the contig verdict, but its representative contig's independent molecules (`KS_NSPAN`) are below `--min-junction-spanning-molecules`; possible only when that floor is set above `--min-contig-molecules` (at the defaults, both 3, every junction whose own verdict is PASS clears the gate) (these were not written) |
| `undecomposed` | `junction_pass=true`, no anatomy boundary | would be PASS; placed from its walls instead (these were dropped) |
| `short`, `lowsupport`, `cert-fail` | named-breakends `verdict` | a placed tail that was not named |
| `lone_breakend` | `--vcf-breakends`: a breakends-TSV `breakend` row with `verdict=PASS` and no `bridge_id` | a lone breakend, judged, not a call ("Reasons for the third"); *change after v0.1.29 (docs audit A4-10, Mark):* written `PASS` |

The header declares each value the run's parameters do not switch off, its `Description` the
meaning with the threshold in force read from the resolved parameters (`…; in force:
--min-contig-molecules 3`); a gate switched off is not declared, nor is one the parameters
leave unable to fire: `highdup` at a ceiling of 1 or more, and `junction_span` /
`junction_spanning` when `--min-junction-spanning-molecules` is at or below `--min-contig-molecules` (the
spanning gate reads the molecules the support floor reads, so it cannot fail a junction the
verdict passed; at the defaults, both 3, neither is declared: *change after v0.1.28*, docs audit).
A value written that the parameters did not predict is declared with its bare meaning, and no
value outside this list is ever written (`lone_breakend` is declared only under `--vcf-breakends`). A `--vcf-pass-only` file declares only `junction_span`,
the one value besides `PASS` it can hold, when it can fire. Each rejected junction record carries, as `INFO`, the
measurements its verdict read (`KS_SPAN_OWN`, `KS_MM_RATE`, `KS_DUP_RATIO`, `KS_ARM_RUN`,
`KS_STARTS`, `KS_ONE_LOCUS`, `KS_COHERENT`, `KS_RECRUITS`, `.` when unmeasured), beside the
`KS_NSPAN` (what `lowfrag` and the junction gate read) and `KS_NSPAN_RAW` (disclosure only) that
every junction record carries; a call's record (PASS, or a `junction_span` one written from its
anatomy) carries none of the measurement keys. Both records of a pair carry the same `FILTER`.
`KS_NAME_JUNCTION` still names only a junction a call is written through (PASS or
`junction_span`), so a named record never changes because a rejected junction is written beside
it.

**A join a call shares with a rejected junction** — a further boundary of a call's complex
contig that a rejected junction of the same pair is on its own — is written with the call, as
its PASS record, in both modes. The rejected junction's own record, placed from its walls, is its
own join only, and appears only without `--vcf-pass-only`; it never takes a boundary from the
call. **The one exception is the call's own reciprocal twin**: the twin is that join judged as a
junction of its own, so the join is the twin's record, with the twin's verdict, and a
`--vcf-pass-only` file leaves a failing twin's join out (*change after v0.1.28, audit 8 ACC-1*).
The trade-off of the twin design: the join's strand-independent verdict (C7-008) is reported, at
the cost of the `PASS` records no longer being exactly those of a calls-only VCF before the
twin, where the call's chain carried the join.

**The PASS-subset invariant.** Nothing about how PASS is decided changed: a junction is a PASS
record exactly when its junction-TSV row has `junction_pass=true`, its anatomy has a boundary and
its call is PASS, which is the set of junctions the writer always wrote (every boundary its event
writes is PASS, a join it shares with a rejected junction included, apart from a join a call's
own failing reciprocal twin is, which the twin writes with its own verdict, audit 8 ACC-1);
bridges and named calls
are PASS as before. And a call's record is written exactly as before: the measurement keys go on
rejected records only. Every record is built once and `--vcf-pass-only` keeps only the calls'
records, so, within one version:

- the `--vcf-pass-only` file's records are, record for record and byte for byte, the call
  records of the default file of the same run (its `PASS` records and any `junction_span` call
  record), with only the header differing;
- the default file's records include every record of the `--vcf-pass-only` file, the same bytes,
  so `bcftools view -f PASS` of the default file is the pass-only file's PASS records.

Across versions there is no such guarantee. On the pinned fixtures the `--vcf-pass-only` file's
records are byte for byte those the writer produced before rejected records existed (v0.1.25's
candidate, 3c9fbf5), apart from header text and the `KS_CONTIG` of three two-isoform fixtures,
re-pinned when C6-010 moved their contigs. In general a call's record has changed since v0.1.25
for other reasons (the inserted bases in `ALT`, C6-009; further-boundary `POS` and `CIPOS`,
DEC-7 (c); which `POS` moves on a microhomology tie, C7-047), and where a junction that is no
call precedes one that is in the junction TSV the call's `J<n>` (its `ID`, `MATEID`, `EVENT` and
a named record's `KS_NAME_JUNCTION`) now carries its TSV row, the C6-026 fix.

Pinned in the test suite on the pinned fixture and six integration fixtures
(`vcf_pass_records_are_unchanged_by_the_rejected_records`,
`a_named_pass_record_is_the_same_beside_a_rejected_junction`).

**The calls-only VCF** is `--vcf-pass-only` (WDL `vcf_pass_only`), or one command away:

    bcftools view -f PASS calls.vcf > calls.pass.vcf

The two differ only in a PASS call none of whose junctions passes the per-junction spanning
gate: it is written with `FILTER=junction_span`, not `PASS`, in both modes (as v0.1.25's VCF
wrote it), so `bcftools view -f PASS`, or any PASS-only filter, drops it. Such a call exists
only when `--min-junction-spanning-molecules` is set above `--min-contig-molecules`; at the defaults the
two hold the same records. The calls TSV/parquet (and, later, the sign-out record) is the
deliverable that lists it. Every downstream
consumer that treats a VCF record as a call must select `FILTER=PASS` (most SV tooling already
does; a script that counts records does not).
