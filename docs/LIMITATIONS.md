# Known limitations

What `kintsugi fusions` cannot detect, detects only under stated conditions, or can report in
error, on any input. Each limitation has a stable ID (`L1`, `L2`, ...), a one-line statement and
an explanation of the mechanism, with a pointer to where the rest of the documentation treats it.
An ID is never reused: if a limitation is ever removed, its number is retired with it.

These are properties of the method. Which genes a deployment covers, which reference it uses,
which artifacts it accepts and which call classes it reports are decisions of whoever runs
Kintsugi, and are documented there, not here.

Each run's own limits are in its run record: which call classes ran (a class that did not run is a
class that was not assessed), the value of every setting that decides calls, and the IDs below,
each with its one-line statement. A test keeps the record's list and this page identical.

Entries name the settings and constants that decide a limit rather than quoting their values, so
this page cannot drift from the code: each run record gives the settings' values in force, and
CONSTANTS.md the compiled constants' values and reasons.

The format of each entry is fixed, because the run record is built from it: a `### L<n>.` heading
with a short title, then a paragraph starting `**In one line:**`, then the explanation.

## What is never a call

### L1. Both partners must be panel genes

**In one line:** A fusion is called only when both of its partners are genes in the fusion index;
a junction from a panel gene to any other sequence is not a call.

Every call class starts from panel genes. A pair call needs reads assigned to both genes, a
bridged call needs a breakend at each of two panel genes, and a named call needs the breakend's
tail placed in a panel gene's body. A breakend whose partner lies in no panel gene is a lone
breakend: written to the breakends TSV and, with `--vcf-breakends`, to the VCF as
`FILTER=lone_breakend`, but not a call. See GLOSSARY.md, "lone breakend", and OUTPUTS.md, Named
breakends TSV.

### L2. Rearrangements within one gene, or partners close to a gene's own wall

**In one line:** A junction with the same gene on both sides is not a fusion call, and a breakend
whose partner lies close to its own wall, or inside its own gene's body plus a pad, is never
bridged or named.

Such a breakend is read as a local event (an insertion allele, a messy locus) or an intragenic
rearrangement, and stays visible in the breakends TSV (`local`, `panel-overlap`). The distances
are compiled constants: `LOCAL_MAX_DIST` (close to the wall), and `PANEL_OVERLAP_PAD` (bridged)
and `BODY_PAD` (named) for the gene-body pad, with their values in CONSTANTS.md. See
BREAKEND_CHAINING.md, Scope limits, and OUTPUTS.md, QC JSON (`breakend_name_placed_local_or_own`).

### L3. Bridges of more than two breakends

**In one line:** A fusion joined through more than one inserted segment is not called by the
bridged path, which chains exactly two breakends; each junction is still written to the breakends
TSV.

Where the inserted segments are short enough for one read to reach from one gene to the other, the
pair path can still call it. See BREAKEND_CHAINING.md, Scope limits.

## Sequence the method cannot see

### L4. Repeats without index k-mers

**In one line:** Where a breakpoint lies in sequence the fusion index holds no k-mers for (a
repeat such as an intronic Alu), the junction can be seen from one gene only, or not at all.

The recommended index keeps only k-mers that are unique in the genome and pass the edit-distance
filter (`--max-genome-copies`, `--edit-distance-filter`; docs/CONFIGURATION.md, The fusion index
recipe, gives the values), so repeated sequence inside a panel gene contributes no k-mers. A read
lying within such a stretch is assigned to no gene, and a junction inside one has no gene k-mers
on that side: only fragments whose other read reaches past the repeat can carry it. Those
fragments are a fixed fraction of the junction's molecules, set by fragment length and where the
breakpoint sits in the repeat, so more depth raises their number but not that fraction. The
per-gene coverage counts in qc.json (`gene_coverage`) count only reads with index k-mers, so they
do not show such a gap.

### L5. Foreign arms that cannot be placed

**In one line:** A breakend whose foreign arm cannot be placed on the reference (deep repeats, a
short arm) is written as a breakend but is not bridged or named.

A bridged call needs both arms placed close together on the reference, and a named call needs the
tail placed and certified unique. An arm in a deep repeat has no trusted placement. A short arm's
placement depends on which of its k-mers the positions sidecar's sampling stride kept: the stride
can withhold a placement but never moves one, so it can cost a bridged call and never misplace
one. How short is too short is set by the positions sidecar's sampling stride and the named path's
placement floor; each run record gives the values in force, and ALIGNMENT_FREE_BREAKENDS.md
explains the arithmetic ("Known limitation: short arms"). See also BREAKEND_CHAINING.md,
Scope limits.

### L6. Genes in tandem repeats are named, not placed

**In one line:** For a gene embedded in a tandem repeat and listed in the index's panel-unique
genes (`--panel-unique-genes`), a call names the gene but not the copy: the breakpoint written is
the annotated copy's coordinate.

Such a gene's k-mers are in no other panel gene but may occur many times in the genome, so reads
from any copy, including copies outside the panel gene's annotated locus, count as that gene. A
partner joined to a copy of the repeat outside the annotated gene is therefore reported as a
fusion of that gene. Every output marks such an arm (`panel_unique_arm`, `KS_PANEL_UNIQUE`, the
report's "locus ambiguous" flag), and an anatomy segment that matches several places equally well
is marked `placement_ambiguous`. See CONFIGURATION.md, The fusion index recipe, and VCF_OUTPUT.md.

### L7. The assembler stops at a repeat branch

**In one line:** A junction side embedded in a repeat can yield a short or truncated arm, because
the assembler stops at a branch it cannot resolve rather than guessing.

The contig assembler is a greedy de Bruijn walk that is deliberately not repeat-resolving: at a
branch it takes an edge only when that edge is strictly better covered than every other, and it
stops at an exact coverage tie, at a k-mer a walk has already used, or where no edge has coverage
of at least 2 (one tie, inside a junction straddle, is resolved toward the partner gene). A walk
that guessed through a repeat would fabricate sequence. A short arm can then be rejected as `shortarm` (too few consecutive gene k-mers) or
`wall_na` (no wall read), and the junction is not called. See the module documentation of
`fusion_assembly.rs`, and FUSION_FILTER.md for both gates.

## Evidence rules that can cost a true call or pass a false one

### L8. A fusion to a close paralog is read as one locus

**In one line:** A true fusion whose partner continues the gene's own sequence closely enough that
the gene's wall walk continues through the partner's bases to the contig's end is rejected as
`nobreakpoint`.

This is the accepted price of keeping paralog contigs one locus. A contig whose decisive end lies
within a few bases of a base the gene's reference does not spell (a paralogous variant or a sample
variant) is rejected as `wall_na`, whether it is a paralog or a true fusion. See FUSION_FILTER.md,
"Known limitation: a fusion to a close paralog is called one locus".

### L9. One called base can exclude a molecule

**In one line:** Under `--marker-support` (on by default), a molecule spanning the junction that
has one differing called base at either junction-flanking position, and carries none of the
contig's other markers (its k-mers absent from the reference), does not count toward support.

The marker rule keeps background chimeras below the support floor; its cost is that a true call
exactly at the floor can lose a molecule that carries one sequencing error at the junction. The
contigs FASTA and report count what was excluded (`n_span_foreign`). See FUSION_FILTER.md, "Known
limitation: one called base can make a molecule foreign".

### L10. The flood cap is a fixed count

**In one line:** A junction with more recruits than `--second-pass-max-recruit-molecules` is
treated as a flood and loses its recruits; a deep true junction keeps its call, but a call at the
support floor that needs its recruits can be lost when a germline insertion beside the junction
makes wild-type reads count toward the cap.

The cap is a count, not a rate, while a true junction's recruits grow with its depth: a junction
deep enough to exceed it has many times the support floor in pass-1 molecules, so it loses counts,
not its call. Separately, a germline insertion right beside the junction, too close or too long
for the wall walk to read past, can make wild-type reads count toward the cap, and a call at the
floor that needs its recruits then falls to `lowfrag`. See FUSION_FILTER.md, "Known limitation:
the flood cap is a fixed count" and "Known limitation: wild-type reads that carry crossing
windows".

### L11. A recruit whose tag is one base from a pass-1 molecule's

**In one line:** A distinct recruit molecule whose UMI lies within one base of a pass-1 molecule's
UMI, near the junction, is taken for that molecule and not credited.

The rule errs on the side of lost evidence, so it can cost a call at the support floor a recruit.
The chance grows with the number of pass-1 molecules at the junction and with shorter UMIs, since
fewer distinct UMI values means more near-collisions. See FUSION_FILTER.md, "Known limitation: a
recruit whose tag is one base from a pass-1 molecule's".

### L12. The mismatch ceiling is a pooled rate

**In one line:** `--max-contig-mm-rate` is one rate over all of a contig's read bases, so a true
contig at the support floor can be rejected as `mismatch` by sequencing errors alone, with a
probability that grows with the library's error rate.

Pooling also averages a cluster of mismatches at the junction over the whole contig, so a deep
contig assembled from two loci there can pass the ceiling: an error in the other direction, a call
that should have been rejected. See FUSION_FILTER.md, "Known limitation: the mismatch ceiling is a
pooled rate".

### L13. Thresholds set from development cases

**In one line:** Some call-deciding thresholds were set where development cases fell rather than
derived from the mechanism they guard; FUSION_FILTER.md, "Benchmark-guided thresholds", lists each
with the derived rule that could replace it (none is built).

How they behave on data unlike the development cases is not derived, and could err in either
direction.

## Inputs the method assumes

### L14. UMI-consensus input that is not duplicate-marked

**In one line:** The evidence rules assume UMI-consensus reads: on raw reads, more true contigs
fail the mismatch ceiling; on consensus input that was duplicate-marked, the marked molecules are
skipped and support is lost.

The mismatch ceiling and the molecule counters were chosen for consensus reads, whose error rate
is low; raw reads carry more errors and more copies of each molecule. On consensus input each
record is one molecule, so a duplicate-marked consensus record is a molecule no calling step sees:
the run counts such records and warns (qc.json `n_duplicate_flagged_skipped`,
`census.duplicate_flags_on_consensus`). `--keep-duplicate-flagged` admits them and groups copies
by Kintsugi's own molecule identity instead; it changes calls and is outside the default
configuration. See CONFIGURATION.md, Inputs the method assumes.

### L15. Primary records keep every base

**In one line:** Kintsugi assumes each read's main BAM record (its primary record) keeps every
sequenced base; bases an aligner hard-clipped out of it are not in the input and are never
scanned.

Kintsugi reads each record's bases as stored, and only primary records are calling reads
(GLOSSARY.md, "calling read"). Standard aligners hard-clip only supplementary records, which are
not calling reads, so on ordinary input nothing is lost; input whose primary records are
hard-clipped loses those bases. Each run counts such records (qc.json `n_hard_clipped_records`)
and warns when any are present.

### L16. Little germline divergence near the junction

**In one line:** Placing a gene's wall assumes divergence from the reference near the junction is
rare (sequencing errors, scattered germline variants); a cluster of germline variants or a
germline indel beside the junction can stop the wall walk early, and the contig is then `wall_na`,
not a call.

The wall walk scores each base as the gene continuing against foreign sequence matching by chance;
its scores are not fitted. The walk's scores and their reasons are in CONSTANTS.md (`S_MATCH`,
`S_MISMATCH`, `X_DROP`). L8 covers one case of this: a variant at a paralog contig's decisive end.
See also FUSION_FILTER.md, "Known limitation: a fusion to a close paralog is called one locus",
and `kmer_wall.rs`.

## Measurements reported beside the calls

### L17. Junction VAF is not tumour fraction

**In one line:** The junction VAF (`--fusion-vaf-output`) is the fraction of molecules at a
breakpoint that carry the fusion; it depends on the tumour's copy number at that breakpoint and is
not an estimate of tumour fraction.

At a breakpoint where the tumour carries one fused copy among two, VAF is about half the tumour's
share of the reads there; where the tumour has gained or lost copies of either partner gene, or
the fused chromosome is duplicated, it is a different fraction of it, and the two sides of one
junction can differ. VAF is a research-only estimate and decides no call. It measures the library
only when read from the full BAM: an evidence BAM (`--reads-output`) holds almost no wild-type
reads, so VAF read from one is inflated. See OUTPUTS.md, VAF TSV.

### L18. Junction VAF undercounts insertion-bridged fusions

**In one line:** At a junction where an inserted segment lies between the two genes, the junction
VAF counts few of the fusion's molecules and can read far below their true share; read it as a
lower bound for any call whose `call_classes` include `bridged`.

A fusion molecule counts toward VAF only when its read is clipped at the breakpoint and the clip
is confirmed to read into the partner gene (a supplementary alignment in the partner locus, a
match to the partner's reference, or a second-pass recruit), or when its mate lies in the partner
locus. At an insertion-bridged junction the clipped bases read into the inserted segment, not the
partner, and the mates of short fragments lie in that segment too, so most fusion molecules
confirm nothing and are not counted, while the wild-type molecules across the breakpoint are
counted in full. The two sides of the junction can then disagree (`sides_discordant`). See L17 and
OUTPUTS.md, VAF TSV.
