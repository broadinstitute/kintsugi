# Glossary

This page defines every term of art in Kintsugi's documents, `--help` text and outputs, once.
Each entry gives the meaning the code implements (v0.1.29), the unit where the term is a count,
the default where it is a threshold, and the document section that holds the fuller account
("defined here" when none does). An HTML comment after an entry names the code (a path under `src/`, with the function or
constant where one is named) that a maintainer can re-read to verify it; a comment beginning `audit:` records
a place where a source document says something the code does not do, so the documentation fix
can reconcile it. The entry always states the code's meaning.

Read the documentation in this order: this glossary; [ARCHITECTURE.md](ARCHITECTURE.md) (how
a BAM becomes calls); [FUSION_FILTER.md](FUSION_FILTER.md) (the verdict, check by check);
[CONFIGURATION.md](CONFIGURATION.md) (the default configuration and what it assumes);
[OUTPUTS.md](OUTPUTS.md) with [VCF_OUTPUT.md](VCF_OUTPUT.md) (every column, key and record);
[BREAKEND_CHAINING.md](BREAKEND_CHAINING.md) (the one-gene routes). `kintsugi fusions --help`
is the flag reference. Three vocabularies must be kept apart, and each has a section below.
Counting units: a read, a fragment, an observation and a molecule are different things, and a
count's name says which it counts (the rule under "Units in names"). Verdict words: a contig verdict, a
pair rollup, a junction gate, a VCF `FILTER`, a breakend verdict and a genotype verdict are
different functions whose values overlap (`PASS` and `lowfrag` each mean three things).
Coordinate words: a wall, a junction offset, a junction interval and a breakpoint are
different positions, and two outputs carry columns named `breakpoint_a` in different bases.

## Counting units

| unit | one of it is | floors that count it |
|---|---|---|
| read (record) | one BAM/CRAM record | none (`--min-kmer-hits` counts a read's k-mer windows) |
| calling read | a primary record, not QC-fail, not secondary or supplementary, and by default not duplicate-flagged | none; every calling stage reads only these |
| fragment | the calling records sharing one read name (a read pair's two mates) | `--min-supporting-fragments`, `--min-coherent-fragments`, genotype `--min-fragments` |
| observation | one molecule read from one of its two ends | the assembled core (2 per k-mer) |
| molecule | one physical DNA molecule, as tag and footprint identify it | `--min-contig-molecules`, `--min-junction-spanning-molecules`, `--breakend-min-molecules`, `--bridge-min-arm-molecules`, `--breakend-name-min-molecules`, `--second-pass-min-recruit-molecules` |

**Tag (UMI) and normalised UMI.** A record's tag is its non-empty `RX` value, else a sequenced
`BASES+BASES` UMI in the read name's last colon field, normalised: the parts of a duplex UMI
are split on any non-alphanumeric separator, sorted and rejoined with `-`, so both strands of
one molecule carry one value (a tag with fewer than two parts is kept as written). Compared
exactly by `n_umis`, the breakend and named `n_molecules`, assembly observations, the flood
cap's count and the credited recruit count's exact-tag rule. Compared within one base in total
(a duplex tag's halves in whichever pairing is closer; `umi_same_molecule`) by duplicate
grouping, the recount and the credited recruit count's same-place rule. A
read-name value constant across the sample is a barcode and is ignored.
<!-- fusion_junctions.rs; fusions/molecules.rs -->

**Duplicate.** A duplicate-flagged record (SAM 0x400, marked upstream from alignments) is not a
calling read by default (`--keep-duplicate-flagged` admits it). Kintsugi's own duplicate
grouping is a separate, contig-space step over unflagged copies: two spanning molecules are one
when their projected extents agree within 2 bases at both ends and their tags agree within one
base (`n_span_dedup`, `dup_ratio`).

**Footprint.** Where a fragment sits, in three frames: the matched k-mer footprint (the hull of
the contig positions its reads' matched k-mers cover, mates unioned), which the spanning test
reads; the projected extent (where its bases sit on the contig, indel-corrected), which
duplicate grouping, `n_footprints` and `n_starts` read; and the junction-relative whole-fragment
extent of the breakend and named routes.

**Organic and recruit.** Organic evidence is pass 1's molecules; recruits are the fragments the
second pass adds. Every contig metric is measured over organic molecules; credited recruits are
added only to `independent()` and to contig extension.

**Independent molecules.** Pair path: `min(n_footprints, n_umis + n_no_umi) + n_recruited`, or
`n_footprints + n_recruited` when no spanning molecule carries a tag. Breakend and named routes:
the same minimum over whole-fragment extents and exact tags, with no recruits.

**Units in names.** A flag or column that names a unit counts that unit: `reads` count records,
`fragments` count read names (copies of one molecule each count), and `molecules` count
fragments with copies collapsed, by each counter's own copy rule (the pair path's minimum above
plus credited recruits; the breakend and named routes' minimum; the named keep rule's exact
tags plus untagged read names). A molecule is an independent fragment; the help text and the
documents say "molecules" for it. (Rule decided after v0.1.29, documentation audit question 7d,
revised: the count flags that named another unit were renamed, for example
`--min-supporting-reads` was renamed `--min-supporting-fragments` and `--min-contig-fragments`
was renamed `--min-contig-molecules`, with no aliases; output columns likewise.)

**Spanning and straddling.** A fragment spans a junction when its matched k-mer footprint covers
both ends of `junction_interval` (crosses `junction_offset` when the interval is NA). A
straddling pair spans through two mates, one on each side, with no read crossing; it counts
only as one molecule's two ends (opposite strands, facing, implied insert at most
`--junction-straddle-max-insert`, default 1000). An older sense survives in the calls'
`n_spanning_reads`: reads carrying both genes' k-mers, with no position test.

| column | output | unit | copies collapsed | read by |
|---|---|---|---|---|
| `supporting_fragments` (`KS_SUPPORT`) | calls, junction TSV | fragments of the pair whose k-mers name both genes | no | `--min-supporting-fragments` (1), before assembly |
| `n_spanning_reads` | calls | reads carrying both genes' index k-mers, no position test | no | nothing |
| `n_spanning_reads` | breakpoints TSV | alignment-derived junction-spanning records | no | nothing |
| `n_spanning` (`KS_NSPAN_RAW`) | junction TSV | spanning fragments, union over merged contigs, straddling pairs included | no | isoform order only |
| `n_span` | contigs FASTA | as `n_spanning` on a junction's representative, else the contig's own spanning fragments | no | nothing |
| `KS_SPAN_OWN` | VCF | the contig's own spanning fragments | no | `nojunction` |
| `n_span_dedup` | contigs FASTA | spanning molecules after duplicate grouping | place and tag | `highdup` |
| `n_footprints`; `n_umis` + `n_no_umi` | contigs FASTA | distinct extents; distinct tags plus untagged | place; tag | `independent()` |
| `n_independent` (`KS_NSPAN`, `MOL`) | junction TSV, VCF | independent molecules, recruits included | yes | `lowfrag`, junction gate |
| `n_starts` (`KS_STARTS`) | contigs FASTA | distinct organic start positions | place | `samestart` |
| `n_recruited` (`KS_RECRUITS`) | contigs FASTA, junction TSV | credited recruit molecules | place and tag | `independent()`, reproducibility floor |
| `n_recruit_raw` | contigs FASTA, junction TSV | junction-carrying candidate molecules, by exact tag (an untagged fragment as itself) | exact tag only | flood cap |
| `n_molecules` | breakends, named TSVs | independent molecules of a one-gene junction | yes | breakend, bridge and naming floors |
| `n_fragments` | breakends TSV | fragments (read names) among the wall family's candidate reads | no | the wall-family tie-break after molecules |
| `frags_qualifying` | genotype TSV | fragments with a qualifying block | no | `--min-fragments` |

## Verdict words

A verdict is the value one function returns for one object. Only the first failed check is
reported, and nothing drops rows.

| surface | written as | values, in check order |
|---|---|---|
| contig verdict | `contig_filter` (FASTA), `junction_filter` (junction TSV) | `nojunction`, `shortarm`, `nobreakpoint`, `lowfrag`, `mismatch`, `highdup`, `samestart`, `lowcoherence`, `wall_na`, else `PASS` |
| pair rollup | calls `filter`, `pair_filter`, FASTA `filter` | `PASS` if any junction's representative contig passes, else `nocontig` (no junction contig) or `lowfrag` (every other case) |
| filter reason | calls `filter_reason` | `PASS`, `nocontig`, or the dominant junction's contig verdict |
| junction gate | `junction_pass` (`true`/`false`), `n_pass_junctions` | own verdict `PASS` and `n_independent` at least `--min-junction-spanning-molecules` (3) |
| VCF `FILTER` | VCF | `PASS`; a contig verdict; `junction_span`, `junction_spanning`, `undecomposed`; `short`, `lowsupport`, `cert-fail` |
| breakend verdict | breakends TSV `verdict` | `lowfrag` (never written), `panel-overlap`, `local`, `unplaced`, `unwalled`, `gene-capped`, else `PASS` |
| named verdict | named TSV `verdict` | `unplaced`, `short`, `lowsupport`, `cert-fail`, else `named`; also `short_tail`, `no_seed` rows |
| certificate | `cert_m2`, `cert_m3` | `pass`, `fail`, `high_copy`, `short_for_margin` |
| genotype verdict | genotype TSV `verdict` | `unassessable`, `detected`, `trace`, `not_detected` |
<!-- fusions/filters.rs; fusions/emit.rs; fusion_junctions.rs; fusions/breakends.rs; fusions/named.rs; genotype/mod.rs -->

`PASS` is a call only in the calls `filter` and VCF `FILTER`; a contig's or junction's own
`PASS` is one judged object, and a breakend's `PASS` is structural (placed, walled, not local),
never a call. `lowfrag` is a contig floor failure, the pair rollup for any contig-level
rejection, and the breakend floor failure. A gate is one check; "the junction gate" is
`junction_pass`, which reads `n_independent`, not the spanning fragment names `n_spanning`
(`KS_NSPAN_RAW`), since audit 7 C7-004. Floors (`--min-contig-molecules`, `--min-coherent-fragments`,
`--min-arm-kmer-run`, `--min-distinct-starts`) are off at `0`; ceilings (`--max-contig-mm-rate`,
`--max-contig-dup-ratio`) are strictest at `0` and off at the literal `off`. Defined in:
FUSION_FILTER.md, The decision; The pair verdict is a rollup; Floors and ceilings use opposite
zero conventions.

## Coordinate words

| word | what it is | frame |
|---|---|---|
| wall | where a gene's reference stops spelling the sequence: the 5' gene's last base before the junction, the 3' gene's first base after it, each including any microhomology | genomic, 1-based |
| k-mer wall | one read's wall, the change point walked from its gene k-mers | genomic, 1-based |
| modal wall | a breakend cluster's most common member wall (members within 2 bases) | genomic, 1-based |
| junction offset | the k-mer label transition on a contig: the first k-mer of the written contig's right-hand gene's block (`junction_offset`, FASTA `junction`); not the breakpoint | contig as written, 0-based |
| junction interval | `lo-hi`: `lo` the last base gene B's reference does not spell, `hi` the first base gene A's does not (`hi = lo + 1` at a clean junction); a k-mer window must cover it to cross | contig, 0-based inclusive |
| breakpoint, junction TSV | the two walls, read from sequence: the breakpoint of record | genomic, 1-based |
| breakpoint, breakpoints TSV | median of alignment-derived estimates in the dominant cluster; NA on FASTQ | genomic, 0-based |
| `POS` | the record's last retained base (below) | genomic, 1-based |

**Contig frames.** A junction contig is **stored** as assembled, gene A (the index's lower-numbered
gene) first; every measurement and verdict reads that frame. It is **written** 5'->3' where its
junction reads a 5' partner (the contigs FASTA's `orientation` = `5to3`, `five_prime_gene` on the
left), else as stored (`index`), and every contig position in the outputs (the junction TSV's
contig-frame columns, the contigs FASTA, the novel k-mers, molecules and seams TSVs, `KS_CONTIG`,
the report) indexes the written sequence (*change after v0.1.28, audit 7 C7-062*: as stored).
Defined in: OUTPUTS.md, Junction calls TSV; FUSION_FILTER.md, introduction.

**Microhomology** is bases at the join that both references spell exactly; both walls include
them (`homology_len`). **Untemplated** bases are bases at the join that no reference locus spells
(`untemplated_len`). A **templated insertion** is bases at the join that neither partner gene
spells but another reference locus does; the pair path does not label it apart from
untemplated bases (both lie inside `junction_interval`, and the anatomy reports either as
`insertion:<n>bp`, or as an extra segment when the source lies in a gene's window). **`CIPOS`** gives the equally likely positions of an end
as offsets from `POS`; **`HOMLEN`**/**`HOMSEQ`** give the shared bases.

`POS` per record: a junction's two records sit at its walls, except that with microhomology one
side keeps the shared bases and the mate's `POS` moves past them (both carry `CIPOS`); a
rejected junction with one wall is a single breakend at that wall; a bridge arm's records sit at
the gene wall and at `foreign_boundary`; a named breakend's at the gene wall (`NB<n>:0`) and
`partner_pos` (`NB<n>:1`).

5' and 3', and `partner_order`: `5to3` (the junction contigs read from sequence fix the order,
`gene_a` is 5'; also a row only naming found), `index` (no order; canonical gene order),
`reciprocal` (PASS junctions name both genes 5'), `named_5to3` (a pair row the pair path left
`index` that takes a merged named call's order). Defined in: OUTPUTS.md, Junction calls TSV
(Wall); Calls parquet (`partner_order`); VCF_OUTPUT.md, Coordinates and orientation.

## Terms A to Z

**5' and 3' partner** (sense, antisense; `JunctionOrder`)\
The 5' partner's promoter drives a transcript across the junction into the 3' partner, both
read in sense. Read from sequence: each gene's run is placed on its reference strand and
compared with its annotated strand; a mixed reading names no order. Defined in: OUTPUTS.md,
Calls parquet (`partner_order`).
<!-- fusions/contig_geometry.rs -->

**A::B::A' contig**\
Three segments, the outer two of one gene on one chromosome and direction within 100 bases on
the reference, the middle of the other gene: a balanced translocation's two joins, or an
insertion of B into A. Linking fragments tell them apart. Defined in: OUTPUTS.md, Junction calls
TSV.

**alignment-free** (alignment-free placement)\
No verdict, count or coordinate of calling reads an alignment field, except the duplicate flag
(by default) and the strand and mate bits; the breakpoints TSV, VAF and report display read
alignments. Alignment-free placement puts a foreign arm or tail by the modal diagonal of its
genome-unique k-mers. Defined in: ARCHITECTURE.md, Design rules; ALIGNMENT_FREE_BREAKENDS.md.

**anatomy** (`anatomy`, `KS_ANATOMY`)\
A junction contig decomposed against its genes' reference windows (needs `--reference`):
`simple` (two segments, no reason), `complex` (a reason), `reciprocal` (an A::B::A' contig no
fragment links though the library could), `undetermined` (fragments too short to tell),
`undecomposed`. Changes no verdict; sets `partner_order`, the representative junction and VCF
PASS records. Defined in: OUTPUTS.md, Junction calls TSV.
<!-- fusions/anatomy.rs -->

**anatomy_chain** (`KS_CHAIN`)\
The segments in transcriptional sense order, such as `GENE1(120bp)::GENE2`. Not breakend
chaining. Defined in: OUTPUTS.md, Junction calls TSV.

**anatomy reasons** (`KS_ANATOMY_REASONS`)\
`insertion:<n>bp` (interior stretch of 10 or more bases no segment places), `unplaced_end:<n>bp`
(25 or more), `inversion`, `antisense:<gene>`, `segments:<n>`, `off_transcript:<gene>:<kb>` (10 kb
or more), `single_gene:<gene>`, and the linking evidence (`DIAG_MERGE_GAP` 100 and `MAX_SEED_HITS` 50
bound the seeding). A `reciprocal` or `undetermined` record
carries its linking-check reasons too. Defined in: OUTPUTS.md, Junction calls TSV.
<!-- fusions/anatomy.rs (MIN_INSERTION, MIN_END_UNPLACED, OFF_TX_FLAG); vcf.rs -->

**anchor floor** (anchored; `--min-anchor-kmers`, `MIN_SPANNING_ANCHOR_KMERS`)\
A read is anchored on a gene with at least `--min-anchor-kmers` (3) of its k-mers (coherence,
breakend candidacy). A read places on a contig for spanning, footprints and linking with at
least 2 agreeing k-mers. Defined here.
<!-- fusion_junctions.rs -->

**arm**\
Three senses: a contig arm (one gene's stretch on a junction contig: `run_a`, `shortarm`); a
breakend arm (gene-to-foreign junction of a bridge, counted in molecules: `--bridge-min-arm-molecules`,
`arm_seq`; audit 8 ACC-5); a
genotype reference arm (`--arm-window`, `arm_a`). Defined here.

**arm_seq** (`arm_wall`, `arm_junction`, `arm_voting_umis`)\
A breakend's consensus sequence anchored at its gene wall, one vote per molecule, a base written
when a strict majority of at least 2 covering molecules agree; `arm_wall` is the wall's 0-based
offset in it. `arm_voting_umis` is a vote count, not support. Defined in: OUTPUTS.md, Breakends
TSV.
<!-- fusions/breakends.rs -->

**artifact identity** (build fingerprint, schema 1/2, assembly check, content check)\
Each `build-*` artifact carries a SHA-256 fingerprint over its kind, assembly (contig names,
lengths and, in schema 2, SAM `M5` digests) and build parameters. The run refuses mismatched
assemblies or bases across the artifacts, `--reference` and the BAM header. Here "assembly" is a
genome build. Defined in: CONFIGURATION.md, Artifact identity.

**B1 to B5c**\
Breakend stages: B1 candidates, B2 clustering, B3 foreign consensus, B3a gene-side wall, B3b
merge, B4 placement, B5 chaining, B5b (removed), B5c sequence-corroborated placement (off).
Defined in: BREAKEND_CHAINING.md, Pipeline.

**B3b merge** (error merge)\
Two straddle clusters of one gene merge when modal walls lie within 2 bases and straddles
overlap 15 or more bases with at most one mismatch. Defined in: BREAKEND_CHAINING.md, B3b.
<!-- fusions/breakends.rs -->

**Background TSV** (`--fusion-background-output`; `typical_background_fragments`, `fragment_ratio`, `typical_background_molecules`, `support_score`)\
Emit-only diagnostic, one row per pair candidate: the chimera-background fit's typical
(geometric-mean) counts for the pair's gene sizes in reads and in molecules, the ratio
`supporting_fragments / typical_background_fragments`, and the Poisson support score of the call contig's
`n_footprints` against the molecule line. No verdict reads them. *New after v0.1.28 (audit 7
C7-015):* they were the calls TSV's `expected_background` and `enrichment` and the contigs FASTA's
`score`. Defined in: OUTPUTS.md, Background TSV.
<!-- fusion_noise.rs NOISE_MODEL_MIN_POINTS support_score -->

**benchmark-guided threshold**\
A call-changing threshold set where development cases fell, not derived from the mechanism it
guards: the wall share (50%), `--second-pass-min-recruit-molecules` (2), `--second-pass-min-block` (8),
`--bridge-min-arm-molecules` (4) and `BRACKET_TOLERANCE` (50 bp), each labelled with the derived
rule planned to replace it. Defined in: FUSION_FILTER.md, Benchmark-guided thresholds (audit 7
C7-017).

**best-fit competition** (claimant)\
Before measurement the contigs of a pair compete for each fragment (mates together): it goes to
the contig with the most anchor votes, then the lowest mismatch rate, and to every contig within
90% of those votes and 0.01 of that rate. A contig's claimants are the molecules it was awarded.
Defined here.
<!-- fusion_report.rs -->

**bits-per-kmer**\
The reference k-mer filter's size per k-mer (default 9, about 1.3% false positives). A false
positive hides novelty; consumers need an intact run of 8 novel k-mers. Defined in:
`build-reference-kmers --help`.

**bracket** (facing; `BRACKET_TOLERANCE`)\
Two placed arms bracket a segment when on one chromosome within `--bridge-max-span` (25000),
each pointing into the interval; their boundaries may cross by up to 50 bases. Defined in:
BREAKEND_CHAINING.md, B5.
<!-- fusions/breakends.rs -->

**breakend**\
A single-gene junction found from its genome-novel straddle k-mers (`BE<n>`). Narrower than the
VCF's term, where a breakend is either end of any rearrangement junction; in Kintsugi's VCF it
also has that meaning, one end of any `BND` pair. Defined in: OUTPUTS.md, Breakends TSV.

**breakend candidate**\
A calling record of a fragment pass 1 did not claim, with one anchored gene, room for 8 k-mer
positions past the gene block, and a genome-novel run beside it. Defined in:
BREAKEND_CHAINING.md, B1.

**breakend constants**\
`ADJACENCY_SLOP` 25, `CROSS_GENE_KMER_MAX` 2, `MAX_STRADDLE_FACTOR` 3, `DIAG_SLOP` 8,
`ASM_MAX_READS` 400, `CONSENSUS_MIN_SHARED` 3; rationale in code only. Defined here.
<!-- fusions/breakends.rs -->

**breakpoint**\
Three positions: the junction TSV's 1-based walls (of record); the breakpoints TSV's 0-based
alignment estimates; the VCF `POS`. See Coordinate words. Defined in: OUTPUTS.md, introduction.

**breakpoint estimate windows**\
Estimates within 1000 bases of the median are kept (`BREAKPOINT_CLUSTER_WINDOW`);
`bp_*_modal_n` counts the densest cluster within 50 (`DOMINANT_JUNCTION_WINDOW`). Measured, not
filtered. Defined here.
<!-- fusion_breakpoints.rs -->

**bridged fusion** (bridge; `bridged`, `BR<n>`)\
Two PASS breakends of different genes whose foreign arms bracket one segment: two observed
junctions plus the inference that one derivative carries the reference between them. Evidence
is the weaker arm's molecules (`bridge_molecules`); no 5'/3' order. Defined in: CONFIGURATION.md, The
configuration is the defaults.

**bridge span** (`bridge_span`, `KS_BRIDGE_SPAN`)\
Signed length of a bridge's bracketed segment: positive is inserted bases, 0 abutting arms,
negative crossing boundaries. Inferred from the reference, never read across. Defined in:
OUTPUTS.md, Breakends TSV.

**call** (candidate)\
A call is a PASS row: a calls row whose `filter` is `PASS`, or a VCF record with `FILTER=PASS`. A
candidate is anything judged: the calls parquet, qc.json `n_calls` and the junction calls TSV
include rejected candidates. Defined here.

**call class** (`call_class`, `call_classes`)\
The route that found a gene pair: `pair`, `bridged`, `named_breakend`. `call_class` is the first
passing one in that order; `call_classes` lists all. Defined in: OUTPUTS.md, Calls parquet.
<!-- fusions/emit.rs -->

**cert-fail**\
Named verdict: the named stretch is not certified unique at `--breakend-name-margin` (another
nuclear primary-contig locus is nearer, or its seeds are too frequent to verify). Defined in:
OUTPUTS.md, Named breakends TSV.

**certificate** (margin, thin; `KS_NAME_MARGIN`, `KS_NAME_THIN`)\
A named stretch is certified when every other place on the nuclear primary contigs is at least
`--breakend-name-margin` (2) edits away. Thin: holds at 2, not 3. Defined in:
BREAKEND_CHAINING.md, Named breakends.
<!-- fusions/tail_cert.rs -->

**chaining**\
B5: pairing two placed breakends of different genes into a bridged fusion, each at most once.
Defined in: BREAKEND_CHAINING.md, B5.

**chaining floor** (detection floor)\
Detection floor: `--breakend-min-molecules` (default `--min-contig-molecules`, 3) molecules per
breakend. Chaining floor: `--bridge-min-arm-molecules` (4) per arm. Defined in: `fusions --help`.

**change point** (wall walk, four-matches rule)\
A wall is the most likely switch from "the gene continues" (a base matches 99 times in 100) to
"foreign" (one in four); the walk crosses one mismatch only with 4 matching bases after it.
Defined in: BREAKEND_CHAINING.md, B3a.
<!-- fusions/kmer_wall.rs -->

**CHANGES CALLS** (emit-only, non-default configuration)\
The help label of a flag that can move a verdict or create calls; changing one from its default
takes a run outside the default configuration. Emit-only flags only write outputs. Defined in: CONFIGURATION.md, The
non-default configurations.

**CIPOS, HOMLEN, HOMSEQ**\
`CIPOS`: an end's equally likely positions as offsets from `POS` (`-h,0` or `0,h` for `h` shared
bases; toward the bases neither reference spells where walls cross; on a named breakend, the
contiguous run of equally likely walls next to `POS`; on a bridge arm's or lone breakend's
foreign end, `0,u` or `-u,0` for the `u` bases next to the segment where the molecules agreed on
no base, audit 8 G1-1). `HOMLEN`/`HOMSEQ`: the shared bases at that boundary, on the forward
strand. Defined in: VCF_OUTPUT.md, Microhomology; INFO keys (`CIPOS`).

**default configuration**\
`--bam`, `--index`, `--reference-kmers`, `--reference-positions`, `--reference` and outputs,
every other parameter (`--require-artifact-fingerprints` included) at its default. Defined in:
CONFIGURATION.md, The configuration is the defaults.

**coherent** (`n_coherent_fragments`, `n_coherent`)\
A read whose two genes are the pair, with at least 3 k-mers of each and non-overlapping k-mer
blocks; interleaved blocks are homology. Read by `--min-coherent-fragments` (0, off). Defined in:
ARCHITECTURE.md, Pass 1.
<!-- fusions/pairs.rs -->

**complete** (complete member)\
A contig that places both walls, each with its side. Only a complete member can represent a
merged junction, and `member_would_pass` asks whether another complete member passes. Defined in:
OUTPUTS.md, Junction calls TSV (`member_would_pass`).
<!-- fusion_junctions.rs Walls::complete -->

**consensus record** (UMI-consensus input)\
A record a UMI consensus caller built from one UMI family: one molecule. Defined in:
CONFIGURATION.md, Inputs the method assumes.

**consensus wall** (wall-share guard; `unwalled`)\
A breakend's modal wall when at least half the straddle cluster's molecules have their own wall
there (`n_wall_molecules` / `n_cluster_molecules`; 10% of its reads until v0.1.28, audit 8 G1-3
and audit 7 C7-017); else the breakend is `unwalled` and never chained. Defined in: OUTPUTS.md,
Breakends TSV; FUSION_FILTER.md, Benchmark-guided thresholds.
<!-- fusions/breakends.rs WALL_MIN_SUPPORT_PER -->

**contig**\
Two meanings. An assembled contig: sequence the de Bruijn walk builds from one pair's pool (a
junction contig carries an A to B label transition). A reference sequence (chromosome) in
artifact identity, provenance and the VCF (`##contig`, `assembly_contigs`, primary contigs).
Defined here.

**contig extension**\
The second pass appends credited recruits' consensus where it overlaps a contig end by 30 or more
bases; the walls (and `one_locus`, the junction interval) are read on the contig before it; the arm
runs, spanning molecules and mismatch rate the verdict reads are measured on the extended contig. Defined in: OUTPUTS.md, Contigs FASTA
header (`len`).
<!-- fusions/second_pass.rs -->

**contig_strand**\
`+`: the contig as written reads `gene_a` first, both genes in sense (every row with a 5'
partner, since the contig is written 5'->3'); `.`: no 5' partner, the contig as stored. `-` (the
reverse complement) until v0.1.28, audit 7 C7-062. Defined in: OUTPUTS.md, Junction calls TSV.

**control subtraction** (`--control`)\
Every k-mer of an unrelated library's novel-runs TSV is removed from genotype signatures.
Defined in: OUTPUTS.md, Genotype results TSV.

**core** (`len_core`)\
The contig as assembled: every k-mer carried by at least 2 observations. Defined in:
OUTPUTS.md, Contigs FASTA header.
<!-- fusion_assembly.rs -->

**credit guard** (crossing window, uncertainty region)\
A spanning recruit is credited only when a read holds `--second-pass-min-crossing-windows` (5)
consecutive windows crossing a wall's uncertainty region (positions supported within a factor of
100 of the best). Defined in: FUSION_FILTER.md, The decision.
<!-- fusions/kmer_wall.rs -->

**decisive side** (decisive end)\
The contig end past the partner's run, toward which a gene's reference walk continues; one-locus
rule 1 reads it. Defined here.
<!-- fusions/contig_geometry.rs -->

**derivative** (genome path, implied derivative, ISCN title, dot plot)\
Report plots: the implied derivative chromosomes, titled in ISCN style, and a contig against a
simple join. Defined in:
OUTPUTS.md, HTML report.

**determinism**\
At `--threads 1`, identical inputs and parameters give byte-identical outputs, apart from
`run_resources` (the QC JSON's and the HTML report's copy) and the HTML report's timestamp unless
`SOURCE_DATE_EPOCH` is set. At v0.1.28 the second pass's recruit count could depend on hash-map
order (audit 8 G3-1, fixed). Defined in: CONFIGURATION.md, Determinism.

**dominant junction** (isoform 0)\
The pair's junction with the most spanning fragments. It can differ from the representative
junction, which `filter_reason` reads (*change after v0.1.29:* it read this one). Defined in: OUTPUTS.md, Calls parquet.
<!-- fusion_junctions.rs -->

**duplicate** (duplicate-flagged)\
See Counting units: the SAM flag versus Kintsugi's own duplicate grouping. Defined in:
CONFIGURATION.md, Inputs the method assumes.
<!-- read_policy.rs -->

**duplicate grouping** (dedup, `n_span_dedup`, `dup_ratio`)\
Spanning molecules group when projected extents agree within 2 bases at both ends
(`DUP_WINDOW`) and tags agree within one base; `dup_ratio = 1 - n_span_dedup/n_span` feeds
`highdup`. Defined in: FUSION_FILTER.md, The decision.
<!-- fusion_junctions.rs -->

**edit-distance filter**\
`--edit-distance-filter 1` drops a k-mer one substitution from a reference k-mer elsewhere: a
Hamming filter. Defined in: CONFIGURATION.md, The fusion index recipe.

**error variant**\
A contig equal to a longer sibling but for one base, folded in the report. Defined in:
OUTPUTS.md, HTML report.

**EVENT, MATEID, ID**\
`J<n>:0/:1` (`n` the junction TSV row), `J<n>.<b>`, `BR<n>:A0`..`:B1`, `NB<n>`, `NR<n>`, `BE<n>`;
`EVENT` groups a call's records. Defined in: OUTPUTS.md, VCF.

**evidence BAM** (`--reads-output`; `FX`, `FL`, `FM`, `XC`, `BK`)\
Every read of every supporting fragment, credited recruits and breakend members. Tags: pair,
label track, mate's track, recruit, breakend membership. Defined in: OUTPUTS.md, Evidence BAM.

**expected_background**, **enrichment** (until v0.1.28)\
Moved to the Background TSV as `typical_background_fragments` and `fragment_ratio` (audit 7 C7-015).
See Background TSV.

**experimental sv**\
Intragenic SV caller outside the fusion caller. Research use only. Not validated (the status wording decided after v0.1.28, documentation audit question 7e;
the events TSV's first line and the run's log carry that sentence). Defined in: OUTPUTS.md, Experimental SV
events TSV.

**filter** (pair rollup; `filter`, `pair_filter`)\
The pair's value: `PASS`, `nocontig` or `lowfrag`. "Filter" also names the reference k-mer
filter and the input read filter. Defined in: FUSION_FILTER.md, The pair verdict is a rollup.
<!-- fusions/emit.rs -->

**filter_reason**\
`PASS`, `nocontig`, or the representative junction's contig verdict. Defined in: OUTPUTS.md, Calls
parquet.
<!-- fusions/emit.rs -->

**five_prime_gene**\
See orientation.

**flip** (`n_flip`, `flip_rate`)\
A read base whose k-mers name the other gene than the contig's label there; `--fusion-repool-flips`
(5) flips make a fragment a contradiction. Defined in: OUTPUTS.md, Contigs FASTA header.

**flood cap** (`--second-pass-max-recruit-molecules`, `n_recruit_raw`)\
Default 50 (`0` disables): junction-carrying candidate records, counted by exact tag, spanning
or not; above it every recruit is discarded. A fixed count, kept in v0.1.29 (audit 7 C7-011): a
statistical rule is noted there, unmeasured. Defined in: FUSION_FILTER.md, The decision; Known
limitation: the flood cap is a fixed count.
<!-- fusions/second_pass.rs -->

**floor, ceiling**\
A floor rejects below it and is off at `0`; a ceiling rejects above it, is strictest at `0`,
and is off only at the literal `off`. See Verdict words. Defined in: FUSION_FILTER.md, Floors and
ceilings use opposite zero conventions.
<!-- fusions/filters.rs -->

**footprint** (`n_footprints`)\
See Counting units. `n_footprints` counts pairwise-distinguishable extents, a certified lower
bound. Defined in: FUSION_FILTER.md, The decision.
<!-- fusion_junctions.rs -->

**foreign**\
Two senses: a marker-`Foreign` fragment contradicts its contig (`n_foreign`, `n_span_foreign`);
in the breakend path, the non-gene side of a junction (foreign consensus, arm). Defined in:
OUTPUTS.md, Contigs FASTA header; BREAKEND_CHAINING.md, B3.

**foreign boundary** (`foreign_boundary`, `kmer_boundary`)\
The first base past the gene wall that the placed locus spells (1-based); the bases before it
are `untemplated_len`. Defined in: OUTPUTS.md, Breakends TSV.

**fragment**\
See Counting units: distinct read names, copies of one molecule each counted. Every count named
for fragments counts this. Defined in: OUTPUTS.md, introduction (count conventions).

**further boundary** (further join)\
Another gene-to-gene transition of a contig beyond its own junction, such as an A::B::A'
contig's reciprocal join. Defined in: VCF_OUTPUT.md, Direct junctions.
<!-- fusion_junctions.rs -->

**fusion index** (index; `--index`)\
The DuckDB of gene-unique k-mers. "Index" also means a BAM index, a gene number and index order.
A version mismatch is refused unless `--skip-version-check` (not the default configuration). Defined in:
README.md, How it works.

**gate**\
One check of a verdict. See junction gate. Defined here.

**gene_a, gene_b**\
Calls: 5' partner first when ordered, else index order. Junction TSV: that junction's own order.
Breakends TSV, `KS_GENES`: canonical order. Join junction rows to calls on the unordered pair.
Defined in: OUTPUTS.md, Junction calls TSV (Gene order).

**gene assignment** (top gene)\
A read's gene is the one most of its k-mer windows hit (at least `--min-kmer-hits`, 1), ties to
the lower gene index; a fragment's pair is its reads' top two genes. Defined in:
ARCHITECTURE.md, Pass 1.
<!-- fusions/pairs.rs -->

**gene-capped** (per-gene cap; `--breakend-max-per-gene`)\
Breakend verdict: beyond its gene's `--breakend-max-per-gene` (6) strongest breakends by
molecules; disclosed, never chained. Defined in: OUTPUTS.md, Breakends TSV.

**gene padding** (`--gene-padding`)\
Each gene's k-mer window widened by up to 150 bases (recipe; CLI 0), stopping at other genes.
Defined in: CONFIGURATION.md, The fusion index recipe.

**gene-unique k-mer**\
A k-mer in exactly one panel gene's window; also genome-unique only with
`--check-genome-uniqueness` (recipe on, CLI off). Defined in: CONFIGURATION.md, The fusion index
recipe.

**genome-novel** (novel, C, C track, C table)\
A k-mer the reference k-mer filter says is nowhere in the genome; C is its letter in the label
track. A novel run is consecutive novel k-mers; the C table holds a contig's runs touching the
junction interval. Defined in: README.md, How it works.

**genome-unique**\
Once in a scope: the index's (primary contigs) or the positions sidecar's (nuclear primary
contigs). Defined in: CONFIGURATION.md, The fusion index recipe.

**genotype** (`kintsugi genotype`)\
Searches a sample for a called junction's signature, below the caller's floor; no alignment,
index or assembly. Defined in: ARCHITECTURE.md, kintsugi genotype; OUTPUTS.md, Genotype results
TSV.
<!-- genotype/mod.rs -->

**genotype arms** (corroboration tiers; `mate_corroborated`, `gap_straddlers`, `recovered_frags`)\
With `--reference`: reference arms (`--arm-window` 500, `--min-arm-kmers` 8) give mate,
gap-straddler and error-recovery counts. Never the verdict. Defined in: OUTPUTS.md, Genotype
results TSV.

**genotype verdict**\
`detected` (at least `--min-fragments`, 3, qualifying fragments), `trace` (1 or more, fewer),
`not_detected`, `unassessable` (signature empty or shorter than the block). A bridge takes its
weaker arm's. Defined in: OUTPUTS.md, Genotype results TSV.
<!-- genotype/mod.rs -->

**hard-clipped records** (`n_hard_clipped_records`)\
Calling records whose CIGAR hard-clips bases, which were never scanned. Defined in: OUTPUTS.md,
QC JSON.

**highdup**\
Contig verdict: `dup_ratio` above `--max-contig-dup-ratio` (default `off`; 1.0 until v0.1.28,
which could never fire: audit 7 C7-104). Defined in:
FUSION_FILTER.md, The decision.

**hit** (k-mer hit)\
A read window matching a gene's index k-mer; breakends `n_kmer_hits` instead counts consensus
k-mers on the modal diagonal. Defined in: `fusions --help` (`--min-kmer-hits`).

**HTML report** (KPI, tile, call card, near-floor candidate)\
Tiles summarise the run (the PASS tile counts gene pairs); a call card per PASS row; a near-floor
candidate is within one molecule of the support floor. Defined in: OUTPUTS.md, HTML report.

**hub** (`n_hub_genes`)\
A gene with 10 or more distinct background partners. Defined in: OUTPUTS.md, QC JSON.
<!-- fusion_noise.rs -->

**independent molecules** (`n_independent`, `KS_NSPAN`, `MOL`)\
See Counting units. Defined in: FUSION_FILTER.md, The decision (`lowfrag`).
<!-- fusions/measure.rs; fusion_junctions.rs -->

**index order** (canonical order)\
Genes numbered by chromosome (1-22, X, Y, M, then by name), start, end, name. The lower number
wins ties and comes first in a stored contig. Defined in: CONFIGURATION.md, Determinism.

**isoform** (`KS_ISOFORM`, `n_isoforms`)\
A junction's ordinal among its pair's, by spanning fragments; 0 is dominant. DNA junctions, not
splice isoforms. Defined in: OUTPUTS.md, Junction calls TSV.

**junction**\
A contig's A to B label transition; the DNA junction a merged row stands for; a breakend's
single-gene junction; a VCF direct junction. Defined here.

**junction boundaries** (`--junction-boundaries`)\
Default true: a junction is found among gene-label block transitions. Defined in:
`fusions --help`.

**junction call** (`JunctionCall`)\
One junction calls TSV row, PASS or rejected. Defined in: OUTPUTS.md, Junction calls TSV.

**junction-consistent support** (`n_carry_fragments`, `n_at_wall`)\
A member fragment carries a named junction when a record, re-cut at the named wall, agrees with
the tail. Defined in: BREAKEND_CHAINING.md, Named breakends.

**junction gate** (`junction_pass`, spanning gate)\
Own verdict `PASS` and `n_independent` at least `--min-junction-spanning-molecules` (3); since audit 7
C7-004 it does not read the spanning fragment names `n_spanning`. Sets
`n_pass_junctions`, the representative, the anatomy and VCF `FILTER`; never the pair `filter`.
Defined in: OUTPUTS.md, Junction calls TSV.
<!-- fusion_junctions.rs junction_passes -->

**junction interval** (`junction_interval`, wall interval)\
See Coordinate words. Defined in: OUTPUTS.md, Junction calls TSV.

**junction_offset** (`junction`)\
See Coordinate words; in the contig as written (audit 7 C7-062). Defined in: OUTPUTS.md,
Junction calls TSV.
<!-- fusion_assembly.rs -->

**junction_span** (FILTER)\
The record of a PASS call none of whose junctions passes the junction gate, written through its
representative junction; a PASS-only filter drops it, and the calls parquet still lists the
call. Defined in: VCF_OUTPUT.md, Filtered records.

**junction_spanning** (FILTER)\
A junction whose own verdict is `PASS` but whose `n_independent` is under
`--min-junction-spanning-molecules`. Defined in: VCF_OUTPUT.md, Filtered records.

**junction-window rule**\
A genotype signature keeps only windows covering the junction interval. Defined in:
ARCHITECTURE.md, kintsugi genotype.

**k** (`--kmer-size`)\
The k-mer length, default 23, fixed by the index. Defined in: README.md, How it works.

**k-mer wall**\
One read's wall, from sequence: from the read's gene k-mers along the gene's diagonal, the walk
compares further bases with the reference and stops at the change point. Defined in:
BREAKEND_CHAINING.md, B3a.
<!-- fusions/kmer_wall.rs -->

**k-mer wall constants**\
`WALL_MIN_TAIL` 10 (bases past a wall), `MIN_RUN_KMERS` 3, `LOOK_W` 20, `MODE_TOL` 2, `X_DROP`. Rationale in
code only. Defined here.
<!-- fusions/kmer_wall.rs -->

**label track** (FL frame, `Neither`)\
Per-k-mer labels on a contig or read: A, B, `Neither` (no partner's k-mer), with C added in the
report. Defined in: OUTPUTS.md, Evidence BAM.
<!-- fusion_assembly.rs -->

**library_fragment_length**\
Median contig-space length of fragments both mates of which place on one junction contig; errs
short. Defined in: OUTPUTS.md, QC JSON.
<!-- fusions/measure.rs -->

**linking fragments** (`linking_needs`)\
Fragments that cross both joins of an A::B::A' contig. Defined in: OUTPUTS.md, Junction calls
TSV.
<!-- fusions/anatomy.rs -->

**local** (breakend verdict)\
Foreign boundary within 2 kb of the breakend's own wall. Defined in: BREAKEND_CHAINING.md, The
verdict.

**lone breakend**\
A PASS breakend not chained: structural, in the VCF only with `--vcf-breakends`. Defined in:
VCF_OUTPUT.md, Scope.

**lowcoherence**\
Contig verdict: fewer coherent fragments than `--min-coherent-fragments` (0, off). Defined in:
FUSION_FILTER.md, The decision.

**lowfrag**\
Contig verdict (independent molecules under `--min-contig-molecules`, 3), pair rollup, and
unwritten breakend verdict. Defined in: FUSION_FILTER.md, The decision.

**lowsupport**\
Named verdict: fewer carrying molecules than `--breakend-name-min-molecules` (4). Defined in:
OUTPUTS.md, Named breakends TSV.

**marker** (contig-private k-mer)\
A contig's genome-novel k-mer at least one clipped read of it carries. Labels fragments
`Member` (carries it), `Foreign` (reads its window with other called bases) or `Unknown`.
Defined in: `fusions --help` (`--marker-metrics`).
<!-- fusion_markers.rs -->

**measured but not filtered**\
Breakpoint statistics, anatomy and disclosure columns no verdict reads. Defined in:
FUSION_FILTER.md, What is measured but not filtered.

**membership filter** (reference k-mer filter, Bloom filter; `--reference-kmers`)\
Bloom filter of every reference k-mer: is a k-mer anywhere in the genome? Arms the second pass
and both breakend routes. Defined in: README.md, How it works.

**merged junction** (`n_contigs_merged`, `MERGE_WALL_TOL`, `MERGE_JACCARD`)\
Contigs whose walls agree within 2 bases on the same sides; with a wall missing, shared spanning
molecules (Jaccard 0.5 or more) decide. Defined in: OUTPUTS.md, Junction calls TSV.
<!-- fusion_junctions.rs -->

**microhomology** (`homology_len`, `HOMLEN`)\
See Coordinate words. "Homology" alone can mean paralog homology. Defined in: VCF_OUTPUT.md,
Microhomology.

**min-block** (qualifying block; `--second-pass-min-block`)\
A second-pass candidate needs 8 consecutive C-table k-mers on one read; genotype's own block floor
is 5. Defined in: `fusions --help`.

**mismatch**\
Contig verdict: `mm_rate` above `--max-contig-mm-rate` (0.005), a pooled rate with no error
model (at the support floor about five mismatches; known limitation, audit 7 C7-021). Defined
in: FUSION_FILTER.md, The decision; Known limitation: the mismatch ceiling is a pooled rate.

**modal diagonal** (`PLACE_MIN_KMER_HITS`)\
Placement by sampled genome-unique k-mers voting for a diagonal; trusted at 3 votes and 80%.
Defined in: ALIGNMENT_FREE_BREAKENDS.md, Placement from the cluster, not the read.
<!-- fusions/breakends.rs -->

**modal wall**\
A breakend cluster's most common member wall, members within 2 bases. Defined in: OUTPUTS.md,
Breakends TSV (`gene_wall_pos`).
<!-- fusions/kmer_wall.rs -->

**molecule**\
See Counting units. "Molecules" in some text means spanning fragments before grouping. Defined in:
FUSION_FILTER.md, The decision.

**named** (named verdict)\
A tail placed in a panel gene, long enough, carried by 4 or more molecules and certified: a named
call. Defined in: OUTPUTS.md, Named breakends TSV.

**named breakend** (`named_breakend`, `NB<n>`)\
A one-gene breakend whose tail names its partner: placed, certified unique, carried by 4 or more
molecules. Kintsugi's own term: it starts as what the VCF calls a single breakend (one placed
side, VCF 4.2 §5.4.9); once named, both sides are placed, and the VCF writes it as a mate pair
(`NB<n>:0`, `NB<n>:1`). Defined in: BREAKEND_CHAINING.md, Named breakends.

**named_orientation** (`named_5to3`, `KS_NAME_FUSION`, `KS_NAME_ORDER`)\
A named call's `5'::3'` pair, or why none (`antisense`, `strand_unknown`); a pair row the pair
path left `index` can take it (`named_5to3`). Defined in:
OUTPUTS.md, Calls parquet.

**named stretch** (`ell`, `ell_stage1`)\
The tail's longest exact stretch at the partner; `short` below `max(24, 12 x margin)`. Defined
in: OUTPUTS.md, Named breakends TSV.
<!-- fusions/named.rs -->

**nobreakpoint**\
Contig verdict: `one_locus` is yes (`--require-breakpoint`, default true). Defined in:
FUSION_FILTER.md, The decision.

**nocontig**\
Pair rollup: no junction contig assembled. Defined in: FUSION_FILTER.md, The pair verdict is a
rollup.

**noise model** (`model`)\
The background fit behind the Background TSV's `typical_background_*` columns (until v0.1.28,
`expected_background`); not fitted below 20 points. Defined in:
OUTPUTS.md, QC JSON.
<!-- fusion_noise.rs -->

**nojunction**\
Contig verdict: no junction. Defined in: FUSION_FILTER.md, The decision.

**normalised UMI**\
The tag with a duplex UMI's halves sorted so both strands agree. Counters that compare exactly and
counters that allow one base in total (`UMI_MAX_MISMATCH` 1; a duplex tag's halves in the closer
pairing) are listed under Counting units.
Defined here.
<!-- fusion_junctions.rs -->

**no_seed**\
Named row for a kept cluster with no seed. See seed. Defined in: OUTPUTS.md, Named breakends TSV.
<!-- fusions/named.rs -->

**n_span, n_spanning, n_spanning_reads** (`KS_NSPAN_RAW`)\
Spanning fragments with copies not collapsed (`n_spanning`, union over merged contigs; `n_span`,
the same on a representative, else the contig's own), and reads with both genes' k-mers. See
the count table. Defined in: OUTPUTS.md, Junction calls TSV; Contigs FASTA header.
<!-- fusions/emit.rs; fusions/emit.rs -->

**n_wall_molecules** (`n_cluster_molecules`)\
Breakends TSV: the independent molecules walled at the breakend's wall, over those of its whole
straddle cluster: the wall-share guard's ratio, `unwalled` below 50%. *Added after v0.1.28 (audit
8 G1-3, G1-4).* Defined in: OUTPUTS.md, Breakends TSV.

**nuclear primary contigs** (primary contigs)\
Primary: 1-22, X, Y, M. Nuclear primary: 1-22, X, Y, for the sidecar and certificate. Defined
in: CONFIGURATION.md, The fusion index recipe.

**observation**\
See Counting units. Defined in: OUTPUTS.md, Contigs FASTA header (`len_core`).
<!-- fusions/molecules.rs -->

**observed and inferred**\
A bridge's observed arms and inferred segment. Defined in: VCF_OUTPUT.md, What a bridged record
asserts.

**one_locus** (`KS_ONE_LOCUS`)\
Yes when a gene's reference spells the contig to its end, or explains it across the junction as
well as the junction does; NA when unreadable. Both rules stay in v0.1.29 (audit 7 C7-018).
Defined in: FUSION_FILTER.md, The decision.
<!-- fusions/contig_geometry.rs -->

**organic**\
Measured over pass-1 molecules only, second-pass recruits excluded: every contig metric, `n_starts`
and `KS_STARTS`; `independent()` adds credited recruits after. Defined here.
<!-- fusions/filters.rs; fusions/mod.rs -->

**orientation** (`orientation`, `five_prime_gene`; written contig)\
Contigs FASTA token and junction TSV column: `5to3`, the contig is written 5'->3' (its 5' gene,
`five_prime_gene`, on the left in sense; reverse-complemented from its assembled sequence where
that read both genes antisense); `index`, no 5' partner, written as assembled. Every contig
position in the outputs indexes the written sequence (Coordinate words, Contig frames). *Added
after v0.1.28 (audit 7 C7-062).* Defined in: OUTPUTS.md, Contigs FASTA header; Junction calls
TSV.

**orientation_conflict** (`KS_NAME_CONFLICT`)\
A named call that is a pair PASS junction reads the other 5' partner. Defined in: OUTPUTS.md,
Calls parquet.

**orphan** (`n_unassembled_fragments`)\
A fragment that claimed no contig. Defined in: OUTPUTS.md, Calls parquet.

**output of record** (projection, disclosure surface)\
The calls parquet; the VCF is a projection of it. Defined in: OUTPUTS.md, Calls parquet.

**pair**\
Two meanings: a gene pair (`A::B`, candidate pair, the unit of a calls row), and a read pair, a
fragment's two mates (`n_unassembled_fragments` and "straddling pair" count read pairs). A `BND`
pair is a VCF record and its mate. Defined here.

**pair path** (pair call)\
The two-gene route: fragments with both genes' k-mers, assembled and judged per contig. Defined
in: ARCHITECTURE.md, The pipeline.

**panel** (gene set)\
The `--genes` list. Defined in: CONFIGURATION.md, The fusion index recipe.

**panel-overlap**\
Breakend verdict: foreign boundary in an indexed gene ± 1 kb. Defined in: OUTPUTS.md,
Breakends TSV.

**panel-unique** (set-unique; `panel_unique_arm`, `KS_PANEL_UNIQUE`)\
In one panel gene only, possibly many genome copies. A `--panel-unique-genes` name not in the
index gene set is an error (audit 8 G4-3). Defined in: CONFIGURATION.md, The fusion index recipe.

**partner** (`n_tie`)\
The panel gene whose body holds the tail's first base; a tie is `GENE1/GENE2`. Defined in:
OUTPUTS.md, Named breakends TSV.

**partner_order**\
See Coordinate words. Defined in: OUTPUTS.md, Calls parquet.
<!-- fusions/filters.rs -->

**partner-seq** (B5c; `--bridge-min-verified-arm-molecules`)\
An arm that could not place itself, placed in chaining where its straddle's foreign end (18 or
more bases) occurs once in the window its partner arm brackets. Unique only inside that window.
Off by default (`0`). Defined in: BREAKEND_CHAINING.md, B5c.
<!-- fusions/breakends.rs -->

**PASS**\
A call in the calls `filter` and VCF `FILTER`; one passing object in a contig verdict or junction
row; a structural verdict, never a call, on a breakend. See Verdict words. Defined in:
FUSION_FILTER.md, The decision.

**pass 1** (the scan)\
The first streaming pass over the BAM/CRAM: each calling read gets a gene from its k-mers, and
fragments whose reads name two genes form candidate gene pairs. It reads no alignment field.
Defined in: ARCHITECTURE.md, Pass 1.
<!-- fusions/pairs.rs -->

**placed_by** (`unique_kmers`, `panel_kmers`)\
How a named tail was placed: by its genome-unique k-mers, else by every occurrence of its k-mers
in the panel's gene bodies. Placement proposes a partner; the certificate decides. Defined in:
OUTPUTS.md, Named breakends TSV.

**placement** (`placement`, `KS_PLACEMENT`)\
How a breakend's `foreign_*` was decided: `kmer` (foreign consensus placed by modal diagonal),
`partner-seq`, or NA (unplaced). "Placed" also means a read placed on a contig (molecules TSV)
and an anatomy segment's place. Defined in: OUTPUTS.md, Breakends TSV.

**placement_ambiguous** (`KS_PLACEMENT_AMBIGUOUS`)\
A disclosure on an anatomy segment that matches several places in its gene's window equally
well; its coordinates are one copy. Never a complexity reason. Defined in: OUTPUTS.md, Junction
calls TSV (`anatomy_detail`).

**placement floor** (`breakend_name_placement_floor`)\
The shortest tail placement can take: `k + 3 - 1` bases (25 at k = 23; BREAKEND_CHAINING.md
writes `k + 2`), since 3 k-mers must share the diagonal. Defined in: OUTPUTS.md, Named breakends
TSV.
<!-- fusions/breakends.rs -->

**POS** (retained side)\
A VCF record's last retained base, 1-based; the retained side is whether the kept sequence lies
left or right of it, and fixes the `ALT` bracket form. See Coordinate words. Defined in:
VCF_OUTPUT.md, Coordinates and orientation.

**positions sidecar** (`--reference-positions`, stride, `sample_mod`)\
A DuckDB of where each genome-unique k-mer of the nuclear primary contigs sits, sampled by hash
(stored when the hash modulo `sample_mod` is 0; default stride 4, which
`--require-artifact-fingerprints` enforces). Breakend placement and the certificate read it. The
stride withholds a short foreign arm's placement and never moves one (known limitation, audit 7
C7-005). "Sidecar" alone also names the provenance file and the k-mer filter.
Defined in: ALIGNMENT_FREE_BREAKENDS.md, The sidecar.

**primary record**\
SAM allows one primary record per read and mate; a collision stops the run unless
`--allow-duplicate-primary-records` (not the default configuration). Defined in: OUTPUTS.md, QC JSON.

**provenance** (`<stem>.provenance.json`, parquet `kintsugi.*` keys)\
The sidecar is `--output` with its `.parquet` ending replaced (`calls.parquet` gives `calls.provenance.json`;
OUTPUTS.md, "How output files are named"). The run's resolved settings, inputs and artifact identities, beside and inside the parquet; no
per-sample result beyond the sample keys. Defined in: OUTPUTS.md, Provenance.

**qc.json** (QC JSON)\
What the run measured about the sample (background, UMI source, duplicate counts, guard costs).
Nothing in it filters a call. Defined in: OUTPUTS.md, QC JSON.

**qualifying fragment** (`frags_qualifying`, `--min-kmer-block`)\
In genotype, a fragment carrying at least `--min-kmer-block` (5) consecutive signature k-mers
from one novel run. Defined in: OUTPUTS.md, Genotype results TSV.

**read** (record, calling read)\
See Counting units. Defined in: ARCHITECTURE.md, Design rules.
<!-- read_policy.rs -->

**read-through clip**\
Bases a read reads past its fragment's end into adapter, inferred from mate overlap and clipped
before placement, measurement and extension. Defined in: OUTPUTS.md, Molecules TSV.
<!-- fusion_insert.rs -->

**recount** (same molecule)\
A recruit that is one of the contig's pass-1 spanning molecules under another read name: a tag
equal or one base off in total, on an extent overlapping that molecule's or within 2 bases of
it; untagged, both ends within 2 bases. Never credited. Defined in: FUSION_FILTER.md, The
decision (`lowfrag`).
<!-- fusions/second_pass.rs -->

**recruit** (credited recruit; `n_recruited`, `KS_RECRUITS`)\
A fragment the second pass adds: a read carries `--second-pass-min-block` (8) consecutive C-table
k-mers and it is no pass-1 fragment or recount. Credited when it also spans, passes the credit
guard, and its contig is under the flood cap and at the reproducibility floor. Credited recruits
are counted by place and tag, in an order-free way: records with the same exact tag anywhere, or
with both ends within 2 bases and tags within one base, are one molecule (chains included); an
untagged record at a tagged one's place is its copy; never more than the flood cap's count
(audit 8 G3-1, G3-6). Defined in: FUSION_FILTER.md, The decision.
<!-- fusion_junctions.rs recruit_molecules; fusions/second_pass.rs -->

**reference window** (`--anatomy-pad`)\
A gene's transcript bounds padded by `--anatomy-pad` (250000): the anatomy decomposes against it
and the shortarm rescue measures in it, so the pad CHANGES CALLS. Defined in: CONFIGURATION.md, The
configuration is the defaults.

**refusal**\
The run stops with an error naming the cause instead of running a reduced method. Defined in:
CONFIGURATION.md, Artifact identity; Inputs the method assumes.

**repool** (split; `--fusion-repool-flips`, `--fusion-repool-mismatches`)\
Fragments with 5 or more flips or 8 or more mismatches against their contig seed a split; the
pool is re-divided by best-fit competition and each side reassembled (depth 3). A split that
rebuilds no junction contig is refused. Defined in: README.md, How it works.
<!-- fusions/assemble.rs -->

**representative contig** (`contig_idx`)\
The contig a merged junction is judged on: the member placing both walls with the most
independent molecules (longest on a tie), else the longest. Defined in: OUTPUTS.md, Junction
calls TSV.
<!-- fusion_junctions.rs -->

**representative junction**\
The junction every view of a pair reads (call card, first breakpoints TSV row, VAF anchor, VCF
call record): first by gate, then the pair's order, then independent molecules, then spanning
fragments, among own-PASS junctions not oriented against the pair. Defined in: OUTPUTS.md,
Breakpoints TSV.
<!-- fusions/assemble.rs -->

**reproducibility floor** (`--second-pass-min-recruit-molecules`)\
Default 2 credited recruit molecules per contig; below it recruits are disclosed and do nothing.
Defined in: `fusions --help`.

**rescue_would_pass** (`KS_RESCUE_WOULD_PASS`)\
1 on a `wall_na` junction whose weaker arm cleared `shortarm` only through the shortarm rescue.
Never a call. Defined in: OUTPUTS.md, Junction calls TSV.

**role**\
A contig's shape: `junction`, `both-nojxn`, `A-arm`, `B-arm`, `off-target`. Defined in:
OUTPUTS.md, Contigs FASTA header.

**run** (`run_a`, `run_b`, `novel_run`)\
Consecutive contig k-mers of one label; the weaker arm's longest feeds `shortarm`. Defined in:
OUTPUTS.md, Contigs FASTA header.

**run_resources**\
QC JSON block, written last: `peak_rss_mb`, `threads` (as resolved) and `wall_s`, what the run
cost; the one field that varies between reruns of one input, set aside by the byte-identity
tests. *Added after v0.1.28.* Defined in: OUTPUTS.md, QC JSON; CONFIGURATION.md, Determinism.

**same-junction rule**\
A named call IS a pair junction when its gene's wall is within 2 bases of that gene's contig wall
on the same side and its partner's first base within 2 plus its microhomology of the partner's
wall. Defined in: OUTPUTS.md, Calls parquet (`orientation_conflict`).
<!-- fusions/emit.rs -->

**samestart**\
Contig verdict: fewer distinct organic starts (within 2 bases) than `--min-distinct-starts` (2).
Defined in: FUSION_FILTER.md, The decision.

**sample_id** (SM)\
`--sample-id`, else the BAM header's one `@RG SM`. Defined in: CONFIGURATION.md, Inputs the method
assumes.

**score** (until v0.1.28)\
The contigs FASTA's Poisson support score; now the Background TSV's `support_score` (audit 7
C7-015). See Background TSV.

**seam**\
Two emitted contigs `k - 1` apart in the assembly graph. Emit-only; `seam_status` says whether
the row's contigs are as assembled, end-extended or rebuilt, and `left_rc`/`right_rc` which
written contig is reverse-complemented at the seam. Defined in: OUTPUTS.md, Seams TSV.

**seam_status** (`left_rc`)\
Seams TSV: `as_assembled`, `end_extended` (the second pass grew a contig past the join) or
`contig_rebuilt` (repooling split a contig of the seam; that side is `.`), the seam's contigs
resolved to the contigs FASTA's ordinals through their permanent assembly IDs; `left_rc` and
`right_rc` say which written contig is reverse-complemented at the seam. *Added after v0.1.28
(audit 8 G3-5, audit 7 C7-062).* Defined in: OUTPUTS.md, Seams TSV.

**second pass** (recruitment; `--second-pass`)\
After assembly, a re-scan for fragments crossing a junction with under k bases in the partner,
found by the junction's genome-novel k-mers. On by default with `--reference-kmers`; CHANGES
CALLS. Not the supporting-reads pass. Defined in: FUSION_FILTER.md, The decision.
<!-- fusions/second_pass.rs -->

**seed**\
Several senses: an assembly seed is where a de Bruijn walk starts (`--seed-novel-first`, default
true, starts at genome-novel k-mers), a repool seed is the flips or mismatches that start a
split, and certificate and anatomy seeds are exact matches. In naming, the seed is the pileup of
a cluster's members at one exact wall (piled up while 2 or more molecules vote and one base has the most votes, each
molecule voting its reads' strict-majority base, a tie for the most stopping it; reads voted until
v0.1.29, audit 8 G5-1), from which the tail is walked; when the modal wall's members give none, the
members on the side most of them leave the gene by are re-cut at the wall that keeps the most of
them. `no_seed`: no wall has two molecules voting a base past it with a base past it. Defined here.
<!-- fusions/named.rs -->

**segment**\
One gene's collinear stretch of reference on a contig. Defined in: OUTPUTS.md, Junction calls TSV.

**short** (named verdict)\
The named stretch is under 24 bases at margin 2, 36 at 3. Defined in: OUTPUTS.md, Named
breakends TSV.

**shortarm**\
Contig verdict: the weaker arm's longest run under `--min-arm-kmer-run` (6). Defined in:
FUSION_FILTER.md, The decision.

**shortarm rescue** (`run_ref_a`, `run_ref_b`)\
With `--reference`, a short indexed arm is re-measured in its gene's reference window; the better
measurement feeds `shortarm`. A locality prior, never a wall or order. Defined in: OUTPUTS.md,
Contigs FASTA header.

**short_tail**\
Named row for a tail under the placement floor. Defined in: OUTPUTS.md, Named breakends TSV.

**side**\
`junction_side` (`right` when foreign sequence follows the gene wall on the reference); a VCF
record's retained side; a wall's side (which side of it a gene's bases lie, `fwd_a`, compared in
merging); the decisive side. Defined here.
<!-- fusion_junctions.rs -->

**signature**\
In genotype, a junction's genome-novel k-mers from the novel-runs and junction TSVs, or a bridge
arm's `arm_seq` over `arm_junction` (its `straddle_seq`, when `confirmed`, as the fallback; audit
7 C7-029). Not a fingerprint. Defined in: ARCHITECTURE.md, kintsugi genotype.

**single breakend**\
A VCF record with `ALT` `t.` or `.t` and no mate, for a rejected junction with one wall. Defined
in: VCF_OUTPUT.md, One-wall junctions.

**spanning**\
See Counting units. Defined in: OUTPUTS.md, Junction calls TSV (`n_spanning`).
<!-- fusion_junctions.rs -->

**straddle** (`straddle_seq`)\
The genome-novel k-mers crossing a junction inside one read (up to `k - 1`, fewer by
microhomology); `straddle_seq` is one member read's junction sequence, genotype's fallback signature. Not a
straddling pair.
Defined in: BREAKEND_CHAINING.md, The signal pass 1 already has.

**straddle_junction** (`arm_junction`)\
The junction inside `straddle_seq`, `lo-hi`, 0-based. Defined in: OUTPUTS.md, Breakends TSV.

**straddle_source**\
`confirmed`, `unconfirmed` or `none`: which rule chose `straddle_seq`. Defined in: OUTPUTS.md,
Breakends TSV.

**straddling pair** (`n_straddling`)\
See Counting units. Defined in: OUTPUTS.md, Junction calls TSV.

**support_score**\
See Background TSV.

**supporting_fragments** (`KS_SUPPORT`)\
The pair's fragments whose k-mers name both genes; a pair under `--min-supporting-fragments` (1) is
never assembled. Defined in: OUTPUTS.md, Calls parquet.

**supporting-reads pass** (supporting-reads BAM pass)\
The scan collecting every read of every candidate fragment for the contigs, the report and the
evidence BAM (`collect_supporting_reads`; the log calls it the "second BAM pass"). The
breakpoint pass (`run_breakpoint_pass`, the breakpoints and k-mer hits TSVs) is a separate pass
over the records. Not the second pass (recruitment). Defined in: ARCHITECTURE.md, The pipeline.
<!-- fusions/scan.rs -->

**tail**\
A named breakend's sequence past its wall, piled from the seed (at least 2 molecules voting and
one base with the most votes; reads voted until v0.1.29, audit 8 G5-1) and walked outward.
Defined in: BREAKEND_CHAINING.md, Named breakends.

**templated insertion**\
See Coordinate words. Its k-mers are genome sequence, not novel; a bridged fusion is one read
from both ends. Defined here.

**twin** (`twin_of`)\
The second, reverse-complemented copy of a contig through both joins of a reciprocal
translocation, judged as a junction of its own. It names a 5' partner only through a
`reciprocal` anatomy, and its join is written in the VCF once, with its own verdict (audit 8
ACC-1, ACC-2). Defined in: OUTPUTS.md, Contigs FASTA header.
<!-- fusion_assembly.rs -->

**typical_background_fragments** (`fragment_ratio`, `typical_background_molecules`)\
See Background TSV.

**UMI** (tag; `umi_source`, `rx_constant`, `read_name_barcode`)\
See Counting units. qc.json `umi_source` says where tags came from, flags one `RX` value on every
record, and names a read-name value ignored as a barcode. Defined in: OUTPUTS.md, QC
JSON.
<!-- fusions/molecules.rs -->

**UMI family**\
The records an upstream grouper assigned to one molecule; a consensus caller makes one record of
them. Unflagged members count as separate fragments. Defined here.

**undecomposed**\
`FILTER` of a gate-passing junction whose contig did not decompose. Defined in: VCF_OUTPUT.md,
Filtered records.

**unplaced**\
Breakend verdict (no trusted placement of the foreign consensus); named verdict (a tail at the
placement floor or longer that neither route placed); also anatomy `unplaced_end` and the VCF
log's junctions with no coordinate. Defined in: OUTPUTS.md, Breakends TSV; Named breakends TSV.

**untemplated** (`untemplated_len`, `KS_UNTEMPLATED`, `KS_NAME_UNTEMPLATED`)\
See Coordinate words. Measured as the most likely change point to the partner's reference along
the placed diagonal; 0 for a direct join. Defined in: OUTPUTS.md, Breakends TSV.

**unwalled**\
Breakend verdict: placed, but no consensus wall (under half its cluster's molecules at the modal
wall). Never chained. Defined in: OUTPUTS.md,
Breakends TSV.

**VAF** (`vaf`, `KS_VAF`, `KS_VAF_CI`)\
Raw Clopper-Pearson junction allele fraction, not noise-corrected; research-only, computed only
with `--fusion-vaf-output` on an indexed BAM. Its thresholds (`VAF_MIN_BREAKPOINT_READS` 5,
`VAF_SPLIT_WINDOW` 10) are in code only. Defined in: OUTPUTS.md, Calls TSV.
<!-- fusions/vaf.rs -->

**VCF FORMAT** (`VF`, `AF`, `MOL`)\
One sample column, no `GT`: `VF` reference and alternate fragments and `AF` raw VAF (both only
with `--fusion-vaf-output`), `MOL` the record's `KS_NSPAN`. Defined in: OUTPUTS.md, VCF.
<!-- fusions/vcf.rs -->

**VCF INFO keys** (`KS_*`)\
Each repeats a quantity defined here: `KS_TYPE` (record kind), `KS_GENES` (canonical pair),
`KS_GENE` (the gene at this `POS`), `KS_CONTIG` (representative sequence), `KS_NSPAN`,
`KS_NSPAN_RAW`, `KS_SUPPORT`, and on rejected junction records only the gate inputs
`KS_SPAN_OWN`, `KS_MM_RATE`, `KS_DUP_RATIO`, `KS_ARM_RUN`, `KS_STARTS` (organic),
`KS_ONE_LOCUS`, `KS_COHERENT`, `KS_RECRUITS`. `KS_NAME_*` describe named breakends. Defined in:
OUTPUTS.md, VCF.
<!-- fusions/vcf.rs -->

**--vcf-pass-only** (calls-only VCF, PASS-subset invariant)\
Writes only the calls' records (PASS and `junction_span`), each byte-identical to its record in
the full VCF. Defined in: VCF_OUTPUT.md, Filtered records.

**VCF record** (`BND`, breakend pair)\
One end of an event: two per junction (one for a one-wall junction), four per bridge, two per
named breakend. Only `FILTER=PASS` records are calls. Defined in: VCF_OUTPUT.md, Scope.

**vcf scope line** (`##kintsugi_vcf_scope`, `##kintsugi_bridged`)\
Header lines stating which records are calls and what a bridged record asserts. Defined in:
VCF_OUTPUT.md, Filtered records.

**verdict**\
The value a judging function returns for one object. See Verdict words. Defined in:
FUSION_FILTER.md, The decision.

**walkthrough**\
Two animated HTML explainers stamped v0.1.8 (the caller and the index builder at read level)
were removed from this repository after the 2026-10 documentation audit: their text had gone
stale, and the current behaviour is in ARCHITECTURE.md and FUSION_FILTER.md. They are archived
in the private companion repository, with a list of their known errors.

**wall**\
See Coordinate words. A contig's walls are read on the contig as assembled, before extension,
against both genes' references at once; a wall needs 10 bases past it. Defined in: OUTPUTS.md,
Junction calls TSV (Wall).
<!-- fusion_junctions.rs; fusions/kmer_wall.rs -->

**wall family** (`n_walled`)\
A breakend cluster's members grouped by wall, within 2 bases; the cluster reports the family with
the most molecules. `n_walled` counts its reads walled at the modal wall; `n_wall_molecules` its molecules, the
wall-share guard's numerator. Defined in: OUTPUTS.md,
Breakends TSV.

**wall_lo, wall_hi** (wall span)\
A named breakend's equally likely walls across exact microhomology; the wall span runs from them
to the farthest member wall. Defined in: OUTPUTS.md, Named breakends TSV.

**wall_na**\
Contig verdict, checked last: the contig cleared every other check but its own sequence does not
place both walls. Defined in: FUSION_FILTER.md, The decision.

**weaker arm**\
A bridge's arm with less evidence (verdict tier, then qualifying fragments, then block); a
bridged call and its genotype row report its numbers. Defined in: ARCHITECTURE.md, kintsugi
genotype.
<!-- genotype/mod.rs -->

**written contig** (stored contig; contig frames)\
See Coordinate words, Contig frames.
