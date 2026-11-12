# Output schemas

Column-by-column reference for every structured output. **Guarded by
`tests/outputs_doc.rs`**, which extracts each header literal from the emit code and
asserts that this document's table for that output lists exactly those columns, in order, so a
column added, renamed or moved in code without updating this file fails CI. The calls TSV
interleaves the parquet's columns with its own, so its order is checked against the "Column order
in the file" list under Calls TSV. Besides the names, the guard compares the calls parquet's types
and nullability with its schema, the provenance keys with the code's (as a set, not in order), and
the VCF's FILTER meanings with the strings the VCF header is built from, word for word. It checks
names, not meanings: what a column counts, its units, its NA and zero conventions and its
vocabulary are this document's statements, pinned only where a behaviour test checks the output
itself (`tests/call_rows.rs` and the other integration tests).

Boolean columns use the vocabulary their row states, which differs by file: `true`/`false` (the
junction TSV's `junction_pass`, the contigs FASTA's `pair_has_junction`, the VAF TSV's
`sides_discordant`, the named breakends TSV's `walked`, the seams TSV's `right_rc`, `unitig_seam`
and `left_rc`), `yes`/`no` (the calls TSV's `named_thin_margin` and `orientation_conflict`,
which the parquet holds as booleans; the contigs FASTA's `one_locus`; the named breakends TSV's
`thin_margin`), `1`/`0` (the junction
TSV's `interval_moved_by_extension`, `rescue_would_pass` and `member_would_pass`, the contigs
FASTA's `interval_moved_by_extension`, the molecules TSV's `placed`) and `True`/`False` (the
experimental SV events TSV's `curated` and `repeat_context`).

Coordinate and count conventions: `--breakpoints-output` coordinates are 0-based;
the junction-calls TSV's independently derived `breakpoint_a/b` are 1-based. Counts
named `n_*_reads` count BAM records; counts named over fragments (`supporting_fragments`,
`n_coherent_fragments`, `n_unique_anchored`, `n_unassembled_fragments`) count read names after
duplicate-flagged records are excluded at input (by default; `--keep-duplicate-flagged` keeps
them, and qc.json says which), with no UMI or position deduplication; counts named over
molecules are deduplicated as their column says. The counting units (read, fragment,
observation, molecule), the verdict words and the coordinate words used below are defined in
docs/GLOSSARY.md.

Every output is complete or absent, except the experimental SV events TSV (its section says
why). A table, FASTA, JSON, VCF or HTML file is written to a
temporary file beside its destination, flushed and synced, and renamed into place. A DuckDB
artifact (the fusion index, the reference k-mer filter, the positions sidecar) and a BAM
(`--reads-output`, `extract-gene`) are written, closed and indexed inside a staging directory
beside the destination and moved into place, with their `.bai`, once complete; a BAM without its
BGZF end-of-file block is refused. A failed run leaves the destination absent or holding its
previous complete version, and removes its staging files.

Since the rename replaces whatever is at the destination, `fusions` refuses, before it reads or
writes anything, a run whose output path names one of its inputs (`--bam` and its `.bai`/`.csi`/
`.crai`, `--fastq`, `--index`, `--reference` and its `.fai`/`.gzi`, `--reference-kmers`,
`--reference-positions`, `--gene-annotation`, `--cytobands`, `--mane-summary`) or another output
(the provenance sidecar, the evidence BAM's `.bai` and the `--fastq` import's temporary BAM
included). Paths are compared canonicalised, and existing files by device and inode as well. An
output that exists and is not a regular file (`/dev/null`) is written in place and exempt.

## How output files are named

`kintsugi fusions` names every file it writes by one of three rules. Each rule applies to a different kind of file;
no file is named any other way.

1. **Flag.** A file with its own flag is written exactly where that flag says, under the name given. Every flag is
   optional except `--output`, the calls parquet.
2. **Index.** An index is its file's name with the standard suffix appended: `S1.fusions.bam` gives
   `S1.fusions.bam.bai`, `S1.fusions.vcf.gz` gives `S1.fusions.vcf.gz.tbi`. That is where samtools, tabix, IGV and
   htslib look for it.
3. **Sidecar.** A file written beside the calls parquet without a flag of its own is named from `--output` by
   replacing its `.parquet` ending, exactly that ending and nothing more: `S1.fusions.parquet` gives
   `S1.fusions.provenance.json`. Below, `<stem>` is `--output` without `.parquet` (`S1.fusions` here).

**`--output` must end in `.parquet`.** A run whose `--output` does not is refused before anything is read or written,
with this rule in the message, because its sidecars would have no well-defined name. *Change after v0.1.30:* the
sidecars replaced whatever followed the last dot, so `--output S1.fusions` wrote `S1.provenance.json`, and two runs
whose outputs differed only after the last dot wrote one sidecar.

Every file `kintsugi fusions` can write (guarded by `run_paths::naming_tests`: this table must list exactly the files
the run can write, each under the rule the code names it by, and each file's path must be what its rule gives):

| file | rule | written when |
|---|---|---|
| `--output` | flag | always: the calls parquet |
| `<stem>.provenance.json` | sidecar | always: the provenance sidecar (Provenance, below) |
| `<stem>.run_record.json` | sidecar | always, after every other output: the run record (Run record, below) |
| `<stem>.fastq_import.tmp.bam` | sidecar | with `--fastq`: the imported reads, temporary; removed before the run ends |
| `--reads-output` | flag | when given: the evidence BAM |
| `<--reads-output>.bai` | index | with `--reads-output` |
| `--vcf-output` | flag | when given: the VCF, bgzipped when the name ends in `.gz` |
| `<--vcf-output>.tbi` | index | with a `--vcf-output` ending in `.gz` |
| `--tsv-output` | flag | when given |
| `--fusion-qc-output` | flag | when given |
| `--fusion-vaf-output` | flag | when given |
| `--fusion-fragments-output` | flag | when given |
| `--kmer-hits-output` | flag | when given |
| `--fusion-named-breakends-output` | flag | when given |
| `--fusion-breakends-output` | flag | when given |
| `--fusion-novel-kmers-output` | flag | when given |
| `--fusion-seams-output` | flag | when given |
| `--fusion-background-output` | flag | when given |
| `--fusion-molecules-output` | flag | when given |
| `--breakpoints-output` | flag | when given |
| `--fusion-contigs-output` | flag | when given |
| `--fusion-pool-fastq` | flag | when given |
| `--fusion-html-report` | flag | when given |
| `--fusion-junction-calls` | flag | when given |

Temporary working files are not outputs: a file's temporary copy beside its destination, a BAM's staging
directory, and the evidence BAM's intermediate rewrites beside `--reads-output`. Each is renamed into place or
removed before the run ends, as described above. The Terra workflow
names every flagged output `<stem>.fusions.<kind>` from the input BAM's name (`wdl/kintsugi_fusions.wdl`), so a
sample's files share one stem there.

## Calls parquet (`--output`)

The deliverable of record. **One row per gene pair called by any route**: the pair path
(`pair`), breakend chaining (`bridged`, `--breakends`) and breakend naming (`named_breakend`,
`--breakend-names`). A gene pair found by several routes is ONE row; every route that found it is
listed in `call_classes`, and each route's own evidence keeps its own columns. The parquet and
the calls TSV are written from the same rows, so they list the same calls in the same order.
Carries `kintsugi.*` key-value metadata (see Provenance below). A pair-path candidate needs at
least `--min-supporting-fragments` supporting fragments (default 1, which drops no candidate); a gene
pair under that floor is not assembled and has no pair-path candidate (no `pair` class); a
bridged or named call can still give it a row.

Row order: the pair path's candidates (by `supporting_fragments`, descending; on a tie by the pair's
two gene indexes in the fusion index, the lower of the two first, ascending, then the higher),
then gene pairs only
bridging found, in bridge order (`BR<n>`), then gene pairs only naming found, in naming order
(`NB<n>`).

`type` is the column's parquet (Arrow) type. A nullable column holds null where its row below says
NA; the calls TSV writes `NA` there, and writes the two Boolean columns as `yes`/`no`. A column
that is not nullable always holds a value.

| column | type | meaning |
|---|---|---|
| `sample_id` | Utf8 | sample label (`--sample-id`, else the BAM SM tag) |
| `gene_a` | Utf8 | 5' partner when `partner_order` is `5to3` or `named_5to3`, else index-order first gene (`reciprocal` included: both orders were observed, and the first is not a claim). On a row only naming found whose partner is a tie of genes (the named breakends TSV's `partner`, `n_tie` 2 or more), the partner, here or in `gene_b`, is written as the tie label `GENE1/GENE2`, not as one gene; a row another class also found keeps that class's gene names, and only `named_orientation` shows the label |
| `gene_b` | Utf8 | the other partner |
| `chrom_a` | Utf8 | `gene_a`'s chromosome |
| `chrom_b` | Utf8 | `gene_b`'s chromosome |
| `supporting_fragments` | Int32 | fragments (read pairs) whose k-mers name both genes. Each fragment counts for one gene pair only, its reads' two most-voted genes: each read votes for the gene most of its k-mer windows hit, and when every read votes for one gene the partner is the gene with the most runner-up k-mers over the fragment's reads (ties go to the lower gene index), so a fragment whose k-mers name three genes counts for one pair. On a row the pair path never saw, the carrying class's junction fragments (bridged: the strongest of the pair's bridges, the one `bridge_molecules` and `bridge_span` describe, and the smaller of its two arms' fragment counts, read names since v0.1.30 (each straddling record counted before); every bridge is in `bridge_ids` with its own breakends-TSV row; *change after v0.1.29 (docs audit A5-16):* it was the first bridge's, the lowest `BR<n>`). **On a row a bridged or named call carries (`call_class` not `pair`) that also has a pair-path candidate (`pair_filter` not NA), this is the pair path's count for a gene pair it rejected: not the call's evidence.** That call's evidence is `bridge_molecules`, or `named_molecules` and `named_margin` |
| `n_spanning_reads` | Int32, nullable | reads carrying index k-mers of both genes of the pair (the read's two top-scoring genes are the pair; no order or position test, so interleaved blocks count; raw sensitivity signal; includes reads below the anchor floor); `NA` (null in the parquet) on a row the pair path never saw (*change after v0.1.27, audit 7 C7-048:* it repeated `supporting_fragments` there, a fragment count under a per-read name). Same caveat as `supporting_fragments`: on a bridged- or named-carried row with a pair-path candidate, the pair path's count, not the call's evidence. Not the breakpoints TSV's `n_spanning_reads`, a per-junction count of a different population (that row defines it) |
| `n_coherent_fragments` | Int32 | fragments with at least one clean A-block→B-block read (the quality-gated count); 0 on a row the pair path never saw |
| `filter` | Utf8 | the CALL's verdict, one value: `PASS` when any class passes, else the pair path's ROLLUP of its junctions' own contig verdicts (docs/FUSION_FILTER.md, "The pair verdict is a rollup"): `nocontig` when the pair assembled no junction contig, `lowfrag` when junctions assembled and none passed, whatever the reason (any contig-level rejection: `shortarm`, `nobreakpoint`, `mismatch`, `wall_na` and every other reason roll up to `lowfrag`, not only too few molecules). Never a list of reasons; the specific reason is `filter_reason`. Rows are never dropped. The pair path's own verdict is always in `pair_filter` |
| `partner_order` | Utf8 | `5to3` when the pair's junction contigs pinned the biological order, `index` when they could not. The order is read from sequence alone: in an A->B junction contig, each gene's run is placed on its reference strand by the index's k-mer positions and the reference (`--reference`), and read against the gene's transcription strand; both genes in sense make A the 5' partner, both antisense make B, a sense/antisense pair names neither, and so does a junction with either gene's run unplaced (one gene's sense cannot tell a sense join from a head-to-head one; the shortarm rescue's reference-window placement is never read for order). A pair takes the order its PASS junctions all share; when none of them is oriented it is `index`. `reciprocal`: the PASS junctions name BOTH genes as the 5' partner — a balanced reciprocal translocation's two derivative junctions, or one contig carrying a junction and its reciprocal (`anatomy` = `reciprocal`) — so both orientations were observed; the genes stay in gene-index order and nothing (support, length) picks a main derivative. A contig whose `anatomy` is `undetermined` (one molecule or two junctions) names no 5' partner, nor does a reciprocal twin (`twin_of`) whose anatomy is not `reciprocal` (audit 8 ACC-2): one molecule carrying both joins is one event, read in the order of the original's A->B transition. Junctions that do not pass do not count. Without `--reference` every row is `index`: the pair path reads no order without it, and breakend naming, the only other source of an order, needs it too (a run with naming on and no `--reference` stops at startup). A pair-path row's order is the pair path's; a row only naming found takes the named call's 5'->3' order (`named_orientation`) when it is determined; a row only bridging found is always `index`. `named_5to3`: a pair-path row the pair path left at `index`, whose merged named call determined the order (`named_orientation_reason` = `5to3`) and IS one of the pair path's PASS junctions (or the pair path has none): the row takes the named 5'->3' order (genes and chromosomes swapped as a unit) and this value says where the order came from. Such a row can still have `orientation_conflict` = yes: that column compares the named call with the junction's own A->B reading, which a junction with an `undetermined` anatomy, or a reciprocal twin whose anatomy is not `reciprocal`, keeps although the pair order does not count it. A `5to3` pair row whose named call is a DIFFERENT junction (its walls are not the pair junction's, see `orientation_conflict`) reading the opposite order is `reciprocal` too, back in gene-index order. It changes only which gene is `gene_a`; never which calls exist or their verdicts |
| `n_unique_anchored` | Int32, nullable | fragments anchored by a genome-unique k-mer on the higher-uniqueness partner: fragments with a read carrying at least one index k-mer of that gene whose genome copy count is 1. The higher-uniqueness partner is the pair's gene with more genome-unique index k-mers (the lower gene index on a tie). NA unless uniqueness tracking ran, and on a row the pair path never saw. Uniqueness tracking runs only with `--emit-unique-anchor`, which needs an index built with `--check-genome-uniqueness` (the run refuses an index without genome copy counts). Emit-only: no verdict reads it |
| `n_unassembled_fragments` | Int32 | this call's fragments (read PAIRS, not gene pairs) that claimed no contig — evidence the assembly could not place; 0 on a row the pair path never saw |
| `call_class` | Utf8 | the class that CARRIES the call: the first passing class in the order `pair`, `bridged`, `named_breakend`; `pair` on a row whose only class is a non-PASS pair candidate |
| `call_classes` | Utf8 | every class that found this gene pair, comma-joined in that order (e.g. `pair,bridged`). A `pair` entry is the pair path's candidate, PASS or not; `bridged` and `named_breakend` entries are passing calls of those routes |
| `pair_filter` | Utf8, nullable | the pair path's own verdict for this gene pair; NA when the pair path had no candidate |
| `bridge_ids` | Utf8, nullable | the bridged fusions of this gene pair, comma-joined (`BR<n>`, as in the breakends TSV, the VCF and the report); NA when none |
| `bridge_molecules` | Int32, nullable | the strongest bridge's weaker-arm independent molecules (the breakends TSV's bridged-row `n_molecules`); NA when none |
| `bridge_span` | Int64, nullable | the strongest bridge's bracketed segment length in bases (as the breakends TSV's `bridge_span`: 0 when the arms abut, negative when they cross). That segment is inferred from the reference between the two arms' placements: no read spans it (docs/VCF_OUTPUT.md, "What a bridged record asserts"); NA when none |
| `named_id` | Utf8, nullable | the named call's identifier (`NB<n>`, as in the VCF, the evidence BAM's `BK` tag and the report; the named breakends TSV prints no id, and its section says how the calls are numbered); NA when none |
| `named_margin` | Int32, nullable | named breakends: the genome-wide edit margin the tail holds — `2`, or `3` meaning at least 3; NA when none |
| `named_thin_margin` | Boolean, nullable | named breakends: true when the name holds at margin 2 but not at 3 (another locus is exactly 2 edits from the tail), else false (the TSV writes `yes`/`no`); NA when none |
| `named_molecules` | Int32, nullable | named breakends: independent molecules carrying the named junction (the smaller of distinct sequenced UMIs plus untagged fragments, and distinct junction-relative whole-fragment extents, two extents within 2 bases at both ends being one; the extents alone when no fragment carries a UMI; UMIs compared exactly), as the named breakends TSV's `n_molecules`; NA when none |
| `named_tail_len` | Int32, nullable | named breakends: bases of the tail that match the partner locus exactly; NA when none |
| `filter_reason` | Utf8 | the specific reason behind `filter`: `PASS` when the call passes, `nocontig` when nothing with a junction assembled, else — `filter` = `lowfrag`, junctions assembled but none passed — the REPRESENTATIVE junction's own contig-level verdict: `lowfrag`, `shortarm`, `mismatch`, `samestart`, `nobreakpoint`, `wall_na`, … (docs/FUSION_FILTER.md; per-junction verdicts are in the junction calls TSV), the same junction the row's `vaf`, `contig_mm_*` and `panel_unique_arm` (calls TSV) and the breakpoints TSV's first row describe; with no representative, the dominant junction's (isoform 0). `filter` keeps its rollup vocabulary. *Change after v0.1.29 (docs audit A5-34):* it was always the dominant junction's, which need not be the representative |
| `named_orientation` | Utf8, nullable | named breakends: the call's `5'::3'` gene pair, from sequence geometry (below), a tied partner written as its tie label `GENE1/GENE2`; NA when there is no named call or its order is undetermined. On a row another class also found, the row's own `gene_a`/`gene_b` stay the other class's, except a pair row the pair path left at `index`, which takes this order (`partner_order` = `named_5to3`) when the named call is one of its PASS junctions or it has none |
| `named_orientation_reason` | Utf8, nullable | named breakends: `5to3` when `named_orientation` is set, else why the order is undetermined — `antisense` (no strand reads both genes sense: a head-to-head or tail-to-tail arrangement) or `strand_unknown` (the breakend's gene or its partner has no annotated strand, the genes of a tied partner lie on opposite strands, or the strand the tail matches its locus on or the wall's direction is not known); NA when no named call |
| `orientation_conflict` | Boolean, nullable | on a row with both a pair-path candidate and a named call: true when the named call IS one of the pair path's PASS junctions and the two read that junction's 5' partner differently, else false (they agree, either makes no claim, or the named call is a different junction); NA otherwise. The junction's reading compared is its own A->B transition's (the order its junction TSV row is in), which a junction with an `undetermined` anatomy, or a reciprocal twin whose anatomy is not `reciprocal`, keeps although the pair order does not count it, so a `named_5to3` row can be true. The named call is a pair junction when its gene's wall is within 2 bp of that gene's wall on the junction contig, on the same side, and its partner's first base within 2 bp plus its own microhomology of the partner's wall, the partner's sequence running the same way. The 2 bp is the junction merge tolerance (`MERGE_WALL_TOL`, junction calls TSV `breakpoint_a`), which the code sets for a sequencing error at the wall itself. A named call at a different junction reading the opposite order is the reciprocal, not a conflict (`partner_order` = `reciprocal`). The TSV writes `yes`/`no` |

**Named-breakend orientation.** Read the junction molecule gene-left (the gene up to its wall,
then the tail): the gene is traversed along the reference `+` strand when the foreign sequence
follows it on the reference (`junction_side` = `right`) and along `-` otherwise, and the partner
along the strand the tail matches its locus on (`partner_strand`). A fusion transcript runs from
the 5' partner's promoter across the junction into the 3' partner, reading both genes sense. When
both genes read sense on that strand the breakend's gene is 5'; when both read antisense, the
other strand reads both sense and the partner is 5'; a mixed reading has no 5'->3' order and is
left `index`, never guessed. No alignment field is used. Bridged-only rows have the same gap:
they are reported in canonical order with `partner_order` = `index`.

The "strongest" bridge of a gene pair with several is the one with the most weaker-arm
molecules, then fragments, the first on a tie. Per-arm detail is in the breakends TSV, per-tail
detail in the named-breakends TSV.

**Schema history.** Before this change the parquet held the pair path's candidates only (its
first 12 columns): a bridged or named call was absent from it, and a named call reached only the
calls TSV, as a second row beside any pair row of the same gene pair. Pair rows keep their
values; the 11 class columns are appended, then `filter_reason`, then the three orientation
columns (`named_orientation`, `named_orientation_reason`, `orientation_conflict`).

## Calls TSV (`--tsv-output`)

The parquet's columns with the same meaning, plus the per-record measurements below (NA on a row
the pair path never saw):

| column | meaning |
|---|---|
| `vaf` | combined junction allele fraction (the VAF TSV's `vaf`: the inverse-variance-weighted mean of the two breakpoint sides' raw VAFs; NOT noise-corrected — still carries chimeric contamination), measured by the pair path at its representative junction (the breakpoints TSV's first row for the pair; every passing junction's own VAF is in the VAF TSV); NA on a row the pair path never saw, and on every row unless `--fusion-vaf-output` is given (over an indexed `--bam`): VAF is research-only; computed and written only with `--fusion-vaf-output`. On a bridged- or named-carried row with a pair-path candidate (`call_class` not `pair`, `pair_filter` not NA), it is measured on a junction the pair path rejected: the pair path's, not the call's evidence (as are `vaf_ci_lo`/`vaf_ci_hi`) |
| `vaf_ci_lo` | its lower 95% bound: the VAF TSV's `vaf_lo`, a normal interval about the weighted mean (`vaf - 1.96 x se`, floored at 0), not a Clopper-Pearson bound (only the VAF TSV's per-side bounds are) |
| `vaf_ci_hi` | its upper 95% bound: the VAF TSV's `vaf_hi` (`vaf + 1.96 x se`, capped at 1) |
| `contig_len` | longest assembled contig for the pair, 0 for a pair that assembled no contig (NA unless `--fusion-contigs-output` or `--fusion-novel-kmers-output` is given; the `contig_mm_*` columns likewise) |
| `contig_mm_rate` | read-vs-contig mismatch rate on the call's contig: its representative junction's contig (the junction TSV's `contig_idx` for that junction, the contig the call was judged on), or, for a pair with no representative junction, its longest junction-bearing contig, else its longest contig. The other `contig_mm_*` columns describe the same contig (the contigs FASTA's `mm_*` tokens for it, measured over the reads the read-to-contig competition awards it: the FASTA's `mm_reads`, whose row states the competition's rule), as does the Background TSV's `contig` (its `support_score` is scored on that contig's molecules; `typical_background_fragments` and `fragment_ratio` are counted in fragments and do not depend on the contig). *Change after v0.1.27 (audit 7 C7-013):* these read the longest junction-bearing contig for every pair, which need not be the representative junction's |
| `contig_mm_conc` | mismatch concentration (fraction of mismatches in hot columns) |
| `contig_mm_hot` | hot columns: contig columns with at least 3 compared read bases, at least 2 of them disagreeing with the contig, and a disagreeing share of at least 25% |
| `contig_mm_reads` | reads the mismatch rate was measured over (rates near 0 are expected at low counts) |
| `contig_mm_ambig` | read bases placed on the contig but not compared, because the read's or the contig's base there is a no-call (not A/C/G/T): left out of the rate's numerator and denominator. Bases, not reads |
| `n_pass_junctions` | how many of the pair's junctions pass the junction gate (the junction TSV's `junction_pass`), including any the VCF writes as `undecomposed` rather than PASS. The row is one per gene pair and stands for the pair's representative junction (see Breakpoints TSV); above 1, the call card and the breakpoints TSV list every passing junction. 0 on a pair-path row with none; NA on a row the pair path never saw (*new after v0.1.25, audit 6 C6-023*) |
| `panel_unique_arm` | the representative junction's `panel_unique_arm` (junction TSV), the genes named in gene-index order when both arms are flagged (the junction TSV names them in that junction's own order, so the two can list the same genes in opposite orders): the gene(s) whose arm is identified by panel-unique k-mers only, so the gene is certain and its locus is not; `none` when every arm carries a genome-unique k-mer; NA with no representative junction, no pair record, or an index without genome copy counts. A disclosure; no verdict reads it. *Added after v0.1.27.* |

Column order in the file: the shared 10 identity/evidence columns (`sample_id`, `gene_a`,
`gene_b`, `chrom_a`, `chrom_b`, `supporting_fragments`, `n_spanning_reads`, `n_coherent_fragments`,
`filter`, `partner_order`), then `n_unique_anchored`, the three VAF columns (`vaf`, `vaf_ci_lo`,
`vaf_ci_hi`), the six contig columns (`contig_len`, `contig_mm_rate`, `contig_mm_conc`,
`contig_mm_hot`, `contig_mm_reads`, `contig_mm_ambig`), `n_unassembled_fragments`, `call_class`, the
four `named_*` value columns (`named_margin`, `named_thin_margin`, `named_molecules`,
`named_tail_len`), and last `call_classes`, `pair_filter`, `bridge_ids`, `bridge_molecules`,
`bridge_span`, `named_id`, `filter_reason`, `named_orientation`, `named_orientation_reason`,
`orientation_conflict`, `n_pass_junctions`, `panel_unique_arm`; `tests/outputs_doc.rs` checks this
list against the file's header, in order. *Change after v0.1.28 (audit 7
C7-015):* `expected_background` and `enrichment` (after `n_unique_anchored`) left this file for
the emit-only Background TSV (`--fusion-background-output`), so every later column moved two
places left: a reader that takes columns by position must take them by name.

The per-side breakdown behind `vaf`, one row per measured junction, is the VAF TSV (below). VAF
is research-only: computed and written only with `--fusion-vaf-output`.

**Background model.** The chimera-background statistics (`typical_background_fragments`,
`fragment_ratio`, `support_score`) are the emit-only Background TSV's (`--fusion-background-output`,
below), which also states the fit; no verdict reads them. *Change after v0.1.28 (audit 7
C7-015):* they were this file's `expected_background` and `enrichment` and the contigs FASTA's
`score`.

A named call on a gene pair the pair path also saw no longer adds a second row: it fills the
`named_*` columns of the pair row. A row the pair path never saw has `filter` = `PASS` and
canonical (ascending gene-index) gene order with `partner_order` = `index`, except a row only
naming found whose 5'->3' order is determined: that row reads 5' partner first, `partner_order`
= `5to3`. A pair row the pair path left at `index` whose named call (one of its PASS junctions, or
with none) determined the order reads 5' partner first too, with `partner_order` = `named_5to3`.
A `reciprocal` row reads in gene-index order.

## Junction calls TSV (`--fusion-junction-calls`)

One row per merged junction (isoforms separate) — the authoritative per-junction
output.

**Wall**: where a gene's own reference sequence stops matching the assembled contig. For the 5'
gene it is that gene's last base before the junction; for the 3' gene, its first base after it
(for a bridged arm or a named breakend, the gene's last base before the foreign sequence). When
a few bases at the join match both genes exactly (microhomology), each gene's wall includes
them, so the two walls overlap by those bases (`homology_len`) and the break can sit anywhere
within them. Bases at the join that neither gene's reference spells (untemplated bases, or a
variant right next to the junction) belong to neither wall. The report's call-card breakpoints
and this TSV's `breakpoint_a`/`breakpoint_b` are walls; the VCF writes a junction's records from
them, except that with microhomology it gives the shared bases to one side (the other record's
`POS` moves past them) and marks the range with `CIPOS`/`HOMLEN` (see VCF below). The report's
call-card help states the same definition, and its breakpoint column help refers to it.

How a wall is read (`kmer_wall.rs`; the fuller account, with the code's stated reasons, is
docs/BREAKEND_CHAINING.md, B3a). A gene's run on the contig is anchored by at least 3 of its
index k-mers lying on one reference diagonal (at the positions the index records), collinear
within 8 bases (`MIN_RUN_KMERS` 3, `DIAG_SLOP` 8). From the run's outermost k-mer each further
contig base is compared with the reference base on that diagonal. The wall is the
maximum-likelihood change point between "the gene continues" (a base matches with probability
0.99) and "foreign sequence" (a base matches by chance, 1 in 4): each base scores `ln(0.99 /
0.25)` for a match and `ln(0.01 / 0.75)` for a mismatch, and the wall, the gene's last base, is
where the cumulative score peaks, so a mismatch is crossed only with four matching bases after
it. At
a mismatch while the score is within one mismatch of its running best, when the current diagonal
explains fewer than 80% of the called bases among the next 20 (`LOOK_W` 20) and a diagonal
shifted by at most 8 bases explains at least 80% of the mismatch base and the called bases among
the 19 after it, the walk takes the shift (a small indel) and charges it one mismatch; two
equally good shifts of opposite sign are a tie and neither is taken. The walk stops once its
score falls three mismatches' worth below its best (`X_DROP`), and a wall counts only with at
least 10 called bases (A/C/G/T) past it (`WALL_MIN_TAIL`). On a junction contig where both
genes' walks end in walls, both walls are then read against both genes' references at once
(`breakpoint_a`, below); otherwise each wall is its own gene's walk.

**Gene order.** Every row names its genes in THAT junction's own 5'->3' order: the 5' gene
its representative contig names, read at the walls the row prints (each gene's run on the
contig against its transcription strand, as `partner_order` describes; with no `--reference`
no junction is oriented). A junction that names no 5' partner (a sense/antisense contig, or
either gene's run not placed) reads in its contig's own order and claims none (`contig_strand` = `.`).
The row's reading is its representative contig's A->B transition read in sense, a fact about that
contig, not what the junction says about its pair's order: a junction whose anatomy is
`undetermined` or `reciprocal`, or a reciprocal twin (the contigs FASTA's `twin_of`) whose anatomy
is not `reciprocal`, still names its transition's 5' gene first here when the transition reads
one (`contig_strand` `+`, `orientation` `5to3`), although `partner_order` takes no order from it (`undetermined`, the twin)
or both orders (`reciprocal`), and the breakpoints TSV's rank reads the anatomy's order, not this
reading (*change after v0.1.28, audit 8 ACC-2:* the twin's reading voted in the pair's order). Never in
the call's order: a call's `gene_a`/`gene_b` are a rollup over its PASS junctions, and a
`reciprocal` call has one junction each way, so a junction row of a reciprocal call can read
the opposite way from its call row; a `named_5to3` or named-`reciprocal` re-ordering of the
call row is not carried here either. Join a junction row to its call on the unordered pair.
The chromosome, breakpoint and `bp_*_modal_n` columns follow the row's gene order.

**Contig frame.** `contig_len`, `junction_offset`, `junction_interval`, `homology_len`,
`homology_seq` and `anatomy_detail` index the representative contig AS WRITTEN: 5'->3' wherever
its junction reads a 5' partner, else as stored (`orientation` says which). The contigs FASTA,
the novel k-mer TSV, the molecules TSV, the VCF's `KS_CONTIG` and `kintsugi genotype` index the
same written sequence. *Change after v0.1.28 (audit 7 C7-062):* these indexed the contig as
stored, in gene-number order, and `contig_strand` said which way it read.

| column | meaning |
|---|---|
| `sample_id` | as above |
| `gene_a` | the 5' gene of THIS junction (its own reading, above); the contig's first gene when `contig_strand` is `.` |
| `gene_b` | the 3' gene of this junction; the contig's second gene when `contig_strand` is `.` |
| `chrom_a` | breakend A chromosome |
| `breakpoint_a` | gene A's wall (see Wall above) on the junction's representative contig: its last base before the junction, 1-based (not the breakpoints TSV's column of the same name, which is a 0-based estimate from the reads' alignments), read off the contig's own sequence against the reference (no alignment; NA without `--reference` or when the contig does not place it). When both walls are read, both are read against BOTH genes' references at once: a 1-bp indel with at least four gene bases between it and the junction is crossed as a shift (the partner's sequence past the junction no longer vetoes it), and sequence the partner's reference spells better than the gene's continuation is the partner's, so a wall never runs into a partner stretch that merely resembles its gene; bases both references spell exactly are microhomology, given to both walls. A wall whose partner's is NA is its own gene's one-reference change point (*change after v0.1.24, audit 6 C6-005*). Bases next to the junction that neither reference spells (untemplated bases, or a substitution within four bases of the junction, which spells the same contig) are claimed by neither wall: the wall is its gene's last spelled base before them and `junction_interval` spans them (wider than `homology_len + 1`). Two contigs whose walls agree within 2 bases on both sides, each on the same side, are one junction (`MERGE_WALL_TOL`; the code's reason: the walls are read off each contig's own sequence, so two contigs of one junction give the same walls, and the 2 bases, the tolerance a breakend's wall uses too (`MODE_TOL`), allow for a sequencing error at the wall itself). When one of them lacks a wall, a wall both place must still agree (or they are two junctions, however many molecules they share) and shared spanning molecules decide for the wall missing: the two contigs' sets of spanning fragment names (the `n_spanning` test, each contig on its own) must have a Jaccard index (shared names over names in either) of at least 0.5 with at least one name shared (`MERGE_JACCARD`; at 0.5 the shared names are at least as many as those only one contig has) (*change after v0.1.24, audit 6 C6-013:* molecules alone used to decide whenever either contig lacked a wall). A contig joins at most one junction: a contig with both walls joins the junction whose longest such contig it agrees with (never compared with that junction's other contigs, so walls do not chain), any other contig the junction of the one contig with both walls it shares the most spanning molecules with (the highest Jaccard of those at 0.5 or more, then the most names shared, then the lower contig ordinal), and a contig that no contig with both walls admits merges with other contigs lacking a wall on the same Jaccard rule, the strongest pairs first; contigs merging on shared molecules never put two walls that disagree into one junction (*change after v0.1.24, audit 6 C6-049:* the pairwise rule used to be closed transitively, so a contig without walls sharing molecules with two junctions joined them into one) |
| `chrom_b` | breakend B chromosome |
| `breakpoint_b` | gene B's wall: its first base after the junction, 1-based, as `breakpoint_a` |
| `isoform` | 0-based ordinal of this junction among the pair's junctions: most spanning fragments (`n_spanning`) first, then the longer representative contig (`contig_len`), then the lower `contig_idx` |
| `n_isoforms` | how many junctions the pair produced |
| `contig_idx` | representative contig's ordinal in the contigs FASTA. A merged junction is represented by its contig that places both walls with the most independent molecules (the contig's own `independent()`, the count its support floor reads), the longest on a tie, or by its longest contig when none places both walls; the walls, `junction_interval` and the junction's verdict (`junction_filter`) are that contig's (*change after v0.1.26, audit 6 SPAN-2:* the longest merged contig represented whatever its walls or molecules, so a longer contig merged on shared molecules without one gene's wall reported that wall NA, wrote no wall-derived VCF record and was judged on its own verdict, though the merged junction's complete contig placed both walls; and of two complete contigs of one junction, the longer was judged on its own share of the molecules though the other carried more) |
| `contig_len` | its length |
| `junction_offset` | the junction boundary in the representative contig as written (the contigs FASTA's sequence): the 0-based offset of the first k-mer of the written contig's right-hand gene's block after its left-hand gene's block, the transition in the index's labels (in a contig written as stored, the first gene-B-labelled k-mer after gene A's block). Read on the written contig, so it does not depend on which gene the contig was stored with first (the stored transition puts bases both genes spell, microhomology, on the stored left gene's side, so its plain mirror would). *Change after v0.1.28 (audit 7 C7-062):* contig positions and sequences index the contig AS WRITTEN (5'->3' where its junction reads a 5' partner; see the contigs FASTA's `orientation`), not as stored. Not the breakpoint (an index gap or a germline variant near the junction moves it); `junction_interval` is. Spanning molecules are counted across it only when `junction_interval` is NA |
| `n_spanning` | fragments (distinct read names) whose matched sequence crosses this junction, unioned over merged contigs (a contig carrying it as a further boundary contributes the fragments crossing that boundary); duplicate-flagged records are excluded at input, but unflagged copies (unflagged duplicates, UMI family members) are NOT collapsed. A fragment's footprint is the union of its reads' matched footprints, mates included, so a read pair whose mates sit on either side of the junction spans it without a split read: the count includes such straddling pairs, but only when the pair is consistent with one molecule (its two reads place on opposite strands of the contig, facing each other, and the insert they imply on the contig, from the forward read's start to the reverse read's end, is at most `--junction-straddle-max-insert`, default 1,000 bp); a fragment one of whose reads covers the junction on its own is not checked. `n_straddling` says how many are straddling pairs (*change after v0.1.26, audit 7 D1-2:* any two reads of one name whose footprints together covered the junction counted, two reads on the same strand included, though such a pair is not the two ends of one molecule). A fragment spans when its matched k-mer footprint covers `junction_interval` (`lo` and `hi` both inside the footprint; nothing beyond them is asked), or, when the interval is NA, crosses `junction_offset` (the bases either side of it). The same test counts the contigs FASTA's `n_span`, every verdict's support and the second pass's pass-1 spanning set (`n_recruited`). A read (read-through clipped) enters its fragment's footprint only when at least 2 of its k-mers agree on one placement on the contig, on either strand (`MIN_SPANNING_ANCHOR_KMERS`, a fixed floor; not `--min-anchor-kmers`, default 3, which in the pair path shapes only the coherence counts, and with `--breakends` also selects breakend-candidate reads): a read placed by one k-mer adds nothing, since everything past that one k-mer would be projection, not observation. *Change after v0.1.25 (audit 6, C6-113):* spanning was crossing `junction_offset` always, so an index gap or a variant on the gene-B side, which moves it into gene B, dropped fragments crossing the real junction and counted fragments holding gene B alone, and the count depended on which gene the index lists first. With microhomology the interval spans the shared bases, so a fragment ending inside them no longer spans |
| `n_contigs_merged` | contigs merged into this junction: assembly jitter of one junction, and contigs carrying it as a further boundary — the reciprocal join an `A::B::A'` contig walks into after its own junction, with the same walls on the same sides (*change after v0.1.24, audit 6 C6-024*). Such a contig counts in its own junction's row too, so the column can sum past the junction contigs |
| `supporting_fragments` | the PAIR's fragment count (repeated on each isoform row) |
| `pair_filter` | the pair rollup verdict |
| `junction_filter` | THIS junction's own contig verdict (docs/FUSION_FILTER.md): `PASS`, or the first gate it failed, `wall_na` last; `NA` for a junction with no verdict |
| `junction_pass` | the junction gate, `true` or `false`: its own verdict PASS and `n_independent` at least `--min-junction-spanning-molecules`. *Change after v0.1.27 (audit 7 C7-004):* the floor read `n_spanning`, waived when the pair had fewer supporting fragments than the floor, so one more fragment that did not span the junction could fail a passing junction; the gate now reads the junction's own molecules and only more evidence can pass it |
| `bp_a_modal_n` | the breakpoints TSV's `bp_a_modal_n` read from this junction's own alignment-derived estimates of breakend A (the size of their densest cluster; see Breakpoints TSV): a statistic of the reads' alignments, not of this row's `breakpoint_a`, which is read from the contig's sequence; NA when the breakpoint pass holds no record for the junction |
| `bp_b_modal_n` | same for breakend B |
| `anatomy` | `simple` / `complex` / `reciprocal` / `undetermined` / `undecomposed` (needs `--reference`). NA for a junction with no anatomy: the decomposition runs only on the junctions that pass the junction gate (`junction_pass`) and on the representative junction of a PASS call none of whose junctions does. `undecomposed`: fewer than two segments were placed (the code's comment names window overlap and a repeat-only contig as causes), so there is no join to read and `anatomy_chain` is NA. The VCF's `FILTER` value `undecomposed` is a different test: a junction that clears every gate and has no anatomy boundary to write a call record from (no anatomy for the junction, or this value). `simple`: two placed segments and no complexity reason. `complex`: one or more complexity reasons, listed after `; ` in `anatomy_detail` and in the VCF's `KS_ANATOMY_REASONS`. The reasons, and what triggers each: `insertion:<n>bp` (an interior contig stretch of at least 10 bases no segment places), `unplaced_end:<n>bp` (a contig end of at least 25 bases no segment places), `inversion` (consecutive segments on one chromosome read in opposite directions, unless both read in their own genes' sense: two opposite-strand neighbours fused in sense, the EML4::ALK class, are `simple`), `antisense:<gene>` (a segment read antisense to its gene while others read sense), `segments:<n>` (more than two segments), `off_transcript:<gene>:<kb>` (a segment at least 10 kb outside its gene's transcript), `single_gene:<gene>` (both segments in one gene); on an `A::B::A'` contig the linking check's evidence, `linking_fragments:<n>`, with `junction_fragments:<n>` (fragments crossing either junction), `linking_needs:<bp>` and `library_fragment:<bp>` (or `NA`) when it is 0. *Change after v0.1.26 (audit 6 DEC-7, C6-011/C6-025):* a sense fusion of opposite-strand neighbours on one chromosome read `complex` (`inversion`), and the VCF carried no reason |
| `anatomy_chain` | the contig's segments in transcriptional sense order, e.g. `GENE1(120bp)::GENE2`; on a `reciprocal` contig its two junctions' own chains, `GENE1::GENE2 \| GENE2::GENE1` |
| `anatomy_detail` | per-segment contig/reference coordinates and strands, each segment's end at a boundary placed by the two-reference wall walk on the segments' own diagonals where the walk runs (its last base its reference spells, a variant within `k - 1` bases of the join crossed), else at its last exact seed (*change after v0.1.26, audit 6 DEC-7 (c), NF-1:* every boundary ended at the last exact seeds, so a variant near a join shortened the segment and could read as an `insertion:<n>bp` of the gene's own sequence); a segment merged across a small indel carries `[indel q<pos>: <n>bp contig, <m>bp ref]`; a segment whose contig stretch matches several places in the gene's window equally well and that neither the junction's walls nor the transcript tell apart carries `[placement_ambiguous:<GENE>:<n>]` (`n` the tied placements, this one included; its coordinates are the lowest-coordinate one) — a disclosure, never a complexity reason. Its contig coordinates and segment strands are in the contig as written (segments in the written order; *change after v0.1.28, audit 7 C7-062*) |
| `n_recruited` | representative contig's credited second-pass recruits (the contigs FASTA's `n_recruited` gives the rule); 0, not NA, when the second pass did not run |
| `n_recruit_raw` | its flood-cap count, before the cap and the floor: fragments with a block of the contig's junction k-mers that are not one of its pass-1 molecules and that carry the junction (a read holding `--second-pass-min-crossing-windows` consecutive junction-crossing windows), deduplicated by exact UMI (an untagged fragment counting as itself), spanning the junction or not: molecules by exact tag alone, a coarser copy rule than `n_recruited`'s, so one recruit molecule present as two records (two untagged copies, UMIs one base apart) counts twice here and once in `n_recruited`. Not the credited recruits (`n_recruited`), which are a subset: it also counts fragments that carry the block without spanning, which are never credited (the contigs FASTA's `n_recruit_raw` gives the rule). 0, not NA, when the second pass did not run |
| `junction_interval` | the junction as an interval of the representative contig's 0-based offsets as written (the contigs FASTA's sequence), `lo-hi` inclusive: the bases a k-mer window must cover to cross the junction. Read off the contig's two walls (`breakpoint_a`/`breakpoint_b`) in contig coordinates, not the k-mer labels: `lo` is the last base gene B's reference does not spell, `hi` the first base gene A's reference does not spell, so at a clean junction `hi = lo + 1`, and with microhomology the shared bases lie between them. When a variant within a few bases of the junction stops one wall short of it (the walls cross), the interval widens by one base past each. NA without `--reference` or when either wall is not read. What a molecule must cover to span the junction (`n_spanning`; *change after v0.1.25, audit 6 C6-113*), and the signature `kintsugi genotype` derives keeps only windows that cover it. `junction_offset` (the first gene-B-labelled k-mer) is not the breakpoint: an index gap or a germline variant near the junction moves it |
| `homology_len` | per boundary between consecutive anatomy segments (contig order, comma-joined; one value on a `simple` anatomy), the bases both sides claim: exact microhomology, which both genes' references spell, so the break can sit anywhere across them. At the boundary that IS this junction (gene A's segment then gene B's, `breakpoint_a`'s wall and `breakpoint_b`'s each on its own side of it) the bases both walls claim — gene A's reference spelling the contig past where gene B's starts — so it describes the breakpoints this row writes; at any other boundary the segments' overlap on the contig, which where the anatomy's wall walk placed that boundary is the bases both its walls claim (*change after v0.1.26, audit 6 DEC-7 (c), NF-1:* the overlap of the seed-bounded segments, which a variant within `k` bases of the join empties). Never from `junction_interval`'s width (which also spans inserted bases, and on a complex contig whole inner runs). Bases neither side claims are inserted, not shared, and count 0 here. `breakpoint_a`/`breakpoint_b` give each gene the shared bases (both at full extent); the VCF gives them to one side and carries `CIPOS`/`HOMLEN`/`HOMSEQ`. NA without a decomposed anatomy (needs `--reference`; computed only where `anatomy` is, above, and NA on an `undecomposed` one). Emit-only. *Change after v0.1.24 (audit 6, C6-002):* the junction's boundary used the segments' overlap too, which a variant within `k` bases of the junction empties (the segment stops at its last exact seed) |
| `homology_seq` | those bases per boundary as the contig is written (comma-joined, in the written contig's order, `.` where there are none); NA as `homology_len`. On a row with a 5' partner that is the row's 5'->3' sense. The VCF's `HOMSEQ` is the same bases on the forward strand at each record. *Change after v0.1.28 (audit 7 C7-062):* contig positions and sequences index the contig AS WRITTEN (5'->3' where its junction reads a 5' partner; see the contigs FASTA's `orientation`), not as stored: it was on the stored contig's strand, to be reverse-complemented when `contig_strand` was `-` |
| `contig_strand` | how the contig as written reads against this row's gene order, read off both genes' placed runs: `+` it reads `gene_a` first, both genes in sense (every row with a 5' partner, since the contig is written 5'->3'; the row's own transition reading, so also a junction whose anatomy gives the pair no order, see Gene order above); `.` the junction names no 5' partner (one gene in sense and one antisense, or either gene's run not placed: audit 7, D4-1) and the row and the contig are in the contig's own (pair-key) order. *Change after v0.1.28 (audit 7 C7-062):* `-` meant the contig was written as stored, the reverse complement of the fusion's sense strand, with every contig-frame column counting from `gene_b`'s end |
| `n_straddling` | of `n_spanning`, the straddling pairs: fragments counted though no read of them covers the junction on its own (the union of a merged junction's contigs, a fragment with a read across any of its copies not counted here), each consistent with one molecule as `n_spanning` requires. A disclosure: no gate reads it (*new after v0.1.26, audit 7 D1-2*) |
| `interval_moved_by_extension` | `1` when the second pass's recruit extension would have moved the representative contig's walls or `junction_interval`, had they been read on the extended contig; `0` otherwise (always `0` without the second pass). With the second pass, `breakpoint_a`/`breakpoint_b`, `junction_interval`, the one-locus gate and the junction's 5'->3' reading are read on the contig AS ASSEMBLED (its core, every k-mer carried by at least two observations), before extension, and carried into the extended contig's offsets: the same reading recruit credit used. A wall only a recruit tail places stays NA. The contig keeps the extended sequence (`contig_len`, the FASTA's `len`). *Change after v0.1.26 (EVB-4):* the verdict and these columns read the walls after extension, so one contig could be credited against one interval and judged against another |
| `rescue_would_pass` | `1` when this junction is `wall_na` and its weaker arm cleared `shortarm` only through the reference-window rescue (its indexed run under `--min-arm-kmer-run`, its `run_ref_*` at or over it): a junction v0.1.26 passed, which the missing-wall guard now rejects because the rescue's window placement is a locality prior, not genome-unique evidence, and is never read for a wall or an order (audit 7, D4-1). Listed for review, not reportable; `0` otherwise; NA for a junction with no verdict. A disclosure, never a verdict. qc.json counts these (`n_junctions_rescue_would_pass`) |
| `member_would_pass` | `1` when this junction's verdict fails on its representative contig while another complete member of the same merged junction (a contig whose own junction it is, both walls placed and sided: `Walls::complete`) passes its own contig verdict under the same rule: the representative is the complete member with the most independent molecules, and a member with fewer can pass a gate its assembly fails (`shortarm` on a stubby arm). A disclosure measuring what the representative rule costs, never a verdict (audit 7 fix review F2-3); `0` otherwise; NA for a junction with no verdict. qc.json counts these (`n_junctions_member_would_pass`). A member is judged on its indexed arm runs alone: the reference-window rescue (`run_ref_*`, contigs FASTA) is measured on the representative only, so a member that would clear `shortarm` only through the rescue is not counted here |
| `n_independent` | the representative contig's independent molecules, second-pass recruits included: the count its own verdict's support floor reads and the count the junction gate (`junction_pass`) compares with `--min-junction-spanning-molecules` (audit 7 C7-004). Not unioned over the merged contigs, as `n_spanning` is: footprints are contig coordinates and cannot be unioned across different sequences. The VCF carries it as `KS_NSPAN` |
| `panel_unique_arm` | the gene(s), in this row's order and comma-separated, whose arm on the representative contig is identified by panel-unique k-mers only: the contig carries that gene's index k-mers and every one occurs more than once in the genome (a gene kept by `--panel-unique-genes`, e.g. one embedded in a tandem repeat). The gene is certain (its k-mers are in no other panel gene); its locus is not: its breakpoint is written at the annotated copy's coordinate, and the bases could be any copy. `none` when every arm carries a genome-unique k-mer; NA when the index records no genome copy counts (built without `--check-genome-uniqueness`). The VCF carries it as `KS_PANEL_UNIQUE`, the report as a "locus ambiguous" flag. A disclosure; no verdict reads it. *Added after v0.1.27.* |
| `orientation` | the frame the contig-frame columns are in: `5to3`, the representative contig written 5'->3' (its 5' gene, this row's `gene_a`, on the left in sense); `index`, no 5' partner, the contig as stored (pair-key order). *Added after v0.1.28 (audit 7 C7-062)* |
| `five_prime_gene` | the gene on the written contig's left when `orientation` is `5to3` (this row's `gene_a`); NA otherwise. *Added after v0.1.28* |

A segment is one gene's collinear stretch of reference, built from exact seeds: every contig
k-mer, on either strand, is looked up among the k-mers of the two genes' reference windows (each
gene's transcript span padded by `--anatomy-pad`), and a k-mer found there more than 50 times is
skipped as a repeat (`MAX_SEED_HITS`). Hits on one window, strand and diagonal form one seed run
while each next hit starts within 100 contig bases of the run's last (`DIAG_MERGE_GAP`); a run
is a candidate segment when it holds at least two seeds and spans at least `k + 2` contig bases.
Two consecutive seed runs of the same gene, chromosome and direction, the second continuing the
first, are ONE segment when both the contig gap and the reference gap between them are under
`k`: no seed fits in such a gap, so it
is the indel k-mer seeding cannot resolve, and splitting there read one simple junction as
`A::A::B`. The indel is annotated on the segment (the two gap sizes as the seeds measured them;
either can be negative where the flanking runs overlap, and their difference is the net length
change), never a reason. Gaps of `k` and over stay separate segments (real deletions,
duplications, insertions).

`anatomy_detail` ends, after `; `, with the reasons the contig is more than a two-gene
junction (none on a `simple` anatomy):

- `insertion:<n>bp` — an interior stretch of at least 10 bases matched by neither gene's window,
  read between the segments' wall-placed ends where the wall walk places the join (a variant on
  a gene near a join is crossed, not an insertion; *change after v0.1.26, audit 6 DEC-7 (c),
  NF-1*).
- `unplaced_end:<n>bp` — an unmatched contig end of at least 25 bases.
- `inversion` — two consecutive segments on the SAME chromosome read in opposite directions.
  Across chromosomes a direction change is not an inversion: a fusion of a `+` gene to a `-`
  gene must change direction to read both genes in sense.
- `antisense:<GENE>` — the segment reads antisense to its gene's transcription strand in the
  chain's reading orientation (the one with most matched bases in sense) while another segment
  reads in sense: the segment `anatomy_chain` marks `(inv)`.
- `segments:<n>` — more than two segments.
- `off_transcript:<GENE>:<n>kb` — a segment at least 10 kb outside its gene's transcript.
- `single_gene:<GENE>` — both segments are the same gene.
- `linking_fragments:<n>` — on an `A::B::A'` contig (below): how many fragments link its two
  junctions. `0` makes the anatomy `reciprocal` (and drops `segments:3`) when the library's
  fragments could have linked them, else `undetermined`; a `0` is followed by
  `junction_fragments:<n>` (the fragments that crossed either junction: a zero from 40 of them
  says more than a zero from 3; *change after v0.1.27, audit 7 C7-012:* not stated),
  `linking_needs:<n>bp` (the contig bases a linking fragment covers: the inner piece's span plus
  a k-mer on each side) and `library_fragment:<n>bp` (the library's median fragment length, or
  `NA` when none was measured).

An `A::B::A'` contig — three segments, the outer two the same gene on one chromosome in one
direction, within 100 bases of each other on the reference (either order: a gap is a loss at the
break, an overlap a duplication; tens of bases is the scale of either at a balanced
translocation's breaks; measured between the A pieces' wall-placed ends at the two joins, and
within `100 + 2k` where the wall walk could not place either join, since a seed-bounded end can
stop up to `k - 1` bases short of it: *change after v0.1.26, audit 6 DEC-7 (c), C6-046*), the
middle one the other gene — is the shape of a balanced translocation
whose break left a stretch of B longer than `k` on BOTH derivatives: the assembler walks the
fusion junction into the shared stretch and out through the reciprocal junction. It is also the
shape of a true insertion of B into A. What tells them apart is whether any fragment physically
links the two junctions: one mate crossing the first and the other the second, or one read
crossing both, each placed on this contig by sequence (its matched k-mers include a whole k-mer
on each side of the junction, at the spanning count's anchor floor) and not fitting a sibling
contig of the pair better (the report's best-fit test, below). Some: the chain stands, `complex`,
with the count. None proves two junctions only if the library's fragments could have linked them:
when the library's median fragment length (qc.json `library_fragment_length`: fragments whose two
mates both place on one junction contig, measured in contig space, so it errs short) reaches
`linking_needs`, the anatomy is `reciprocal` — the junction and its reciprocal, reported as two
junctions with their own chains, not one molecule; otherwise it is `undetermined` — a true
insertion read by fragments too short to span it shows none too — and the chain is kept as read.
Anatomy reads no verdict and changes no call. It does say which way a contig orients its pair
(`partner_order`): a `reciprocal` contig names both genes as the 5' partner, an `undetermined` one
names neither, and so does a reciprocal twin whose anatomy is not `reciprocal` (audit 8 ACC-2),
every other contig its A->B transition's reading. The junction row itself is in its transition's
reading whatever the anatomy (Gene order, above).

## Contigs FASTA header (`--fusion-contigs-output`)

`>{sample_id} {pair}` followed by `key=value` tokens (append-only format — parse by
key, not position). `{pair}` names the pair's genes in index order (`pair_key.0::pair_key.1`),
as do the per-gene tokens (`kmers_a`, `run_a`, ...). The sequence is written **5'->3'** where the
contig's junction reads a 5' partner (both genes' runs in sense on the written contig, the 5'
gene on the left), else as assembled; `orientation` says which, and every contig position here,
in the junction TSV, the novel k-mers TSV, the molecules TSV, the seams TSV and the report indexes
the sequence as written (*change after v0.1.28, audit 7 C7-062*: a contig was written as
assembled, which reads gene A, `pair_key.0`, first, so a fusion whose 5' gene is `pair_key.1`
was written as the reverse complement of its sense strand):

| token | meaning |
|---|---|
| `filter` | the PAIR's rollup verdict |
| `contig` | this contig's ordinal within the pair |
| `n_contigs_for_pair` | how many contigs the pair assembled |
| `pair_has_junction` | whether ANY contig of the pair has a junction: `true` or `false` |
| `role` | `junction` / `both-nojxn` (both genes' k-mers, but no clean A→B transition) / `A-arm` / `B-arm` / `off-target` |
| `contig_filter` | THIS contig's verdict — the scored value |
| `len` | contig length after any recruit extension (credited recruits only: a recount of a pass-1 molecule or a recruit of a contig over the flood cap or under the floor never extends a contig; extension reads each recruit's insert, read-through clipped by its own mate overlap as pass 1 clips, so adapter never enters a contig through a recruit) |
| `len_core` | the assembled core's length (`= len` when never extended): every core k-mer is carried by at least 2 observations (k-mer coverage counts OBSERVATIONS, one molecule read from one of its two ends, molecules grouped by EXACT tag: copies carrying the same tag (RX, else a read-name UMI) read from the same end are one observation, and so are untagged copies of an untagged read at the same footprint, so they never vouch for its bases twice; a copy whose tag differs by even one base (a UMI sequencing error), or that has none where the original has one, is another observation and vouches again; a fragment's two mates are two, overlapping or not) |
| `junction` | the k-mer label transition in the sequence as written: the 0-based offset of the first k-mer of its right-hand gene's block after its left-hand gene's block (the junction TSV's `junction_offset`; not the breakpoint, see `junction_interval`; spanning is counted across it only when `junction_interval` is NA), or `none` |
| `n_span` | spanning fragments (distinct read names, not deduplicated: unflagged copies and UMI family members each count) — displayed only. On the contig that represents a junction it is the junction's union over its merged contigs, the junction TSV's `n_spanning` (which also holds fragments other contigs won and fragments `--marker-support` excluded); on any other junction contig it is the contig's own count, the fragments the read-to-contig competition awards it that span its junction, less those `--marker-support` excludes; `none` on a contig with no junction. The per-junction spanning gate (`--min-junction-spanning-molecules`: the junction TSV's `junction_pass`, `n_pass_junctions`, the representative junction, the VCF's `junction_spanning` / `junction_span`) reads `n_independent`, the independent-molecule count the support floor reads (*change after v0.1.27, audit 7 C7-004:* it read this count), and the contig verdict does not read it either (it reads the contig's own spanning population: `ContigMetrics::for_contig`). A molecule spans when its matched k-mer footprint covers `junction_interval`, or crosses `junction` when that is NA, a straddling pair only when consistent with one molecule: the junction TSV's `n_spanning` test (*change after v0.1.25, audit 6 C6-113*; *after v0.1.26, audit 7 D1-2*) |
| `n_merged` | contigs merged into the junction this contig represents: 1 for an unmerged junction, 0 on a contig that represents no junction (a junction contig merged into another's junction, or a contig with no junction) |
| `n_span_dedup` | the contig's own spanning molecules (the population its own verdict reads) after contig-space duplicate grouping: two are grouped when their projected extents agree within 2 bases at both ends (`DUP_WINDOW`) and their tags could be one molecule's (equal, or one base apart in total, a duplex UMI's two halves compared in whichever pairing of them is closer; an untagged molecule vetoes nothing), and groups chain (single linkage). Tags compared within one base, unlike `n_umis`. `none` on a contig with no junction |
| `n_span_foreign` | spanning fragments (read names) excluded as marker-foreign (`--marker-support`); a no-call (`N`) base never makes a fragment foreign, while one called base differing at a junction-flanking position does (docs/FUSION_FILTER.md, "Known limitation: one called base can make a molecule foreign") |
| `n_recruited` | second-pass recruits credited to the support floor (post-cap, post-floor), counted as MOLECULES by place AND tag: tagged recruits are one molecule per connected group of "the same exact tag, anywhere" (as the flood cap counts them; audit 8 G3-6) and "the same place (contig-space projected extents within 2 bases at both ends, `DUP_WINDOW`) and normalised UMIs equal or one base apart in total (a duplex UMI's two halves compared in whichever pairing of them is closer)", chains of such tags included; an untagged recruit at a tagged one's place is its copy and adds nothing; the other untagged recruits count by place (extents within 2 bases at both ends are one). Never more than `n_recruit_raw`, the flood cap's count, which compares tags exactly. Not the pass-1 `min(n_footprints, n_umis + n_no_umi)`: a recruit's footprint is the one read that carries the junction, so distinct recruits share footprints and only the tag separates them. The count does not depend on the order the recruits are read in. *Change after v0.1.27 (fix review F1-1):* the pass-1 minimum counted two tags at one footprint as one. *Change after v0.1.28 (audit 8 G3-1):* a greedy grouping in hash-map order over a copy test that is not transitive let one BAM give PASS on one run and `lowfrag` on the next. A recruit carrying a UMI of one of this contig's pass-1 spanning molecules (equal, or one base apart in total, compared as above) on a contig-space extent (its reads' indel-corrected projected extent, k-mer placement, either strand) that overlaps that molecule's projected extent or lies within 2 bases of it, or, when either is untagged, an extent within 2 bases at both ends, IS that molecule under another read name and is never credited (the log's `n_recounts`). *Change after v0.1.26 (audit 7 C7-003):* recruits were deduplicated by exact UMI only, an untagged recruit counting as itself, and a recount needed the exact UMI, so one recruit molecule present as two records (two untagged copies, two UMIs one base apart, or a pass-1 molecule's second record with a misread UMI) cleared the reproducibility floor. The pass-1 spanning molecules are counted by `n_span`'s test on the contig before extension, against the `junction_interval` read on it then: the one interval the verdict and every output read too (`interval_moved_by_extension` discloses a contig whose interval extension would have moved; EVB-4). A recruit carries a block of the contig's junction k-mers (k-mers of a genome-novel run holding at least one base of that early `junction_interval`, or, when it is NA, of the bases either side of `junction`) AND spans the junction by `n_span`'s rule: its matched k-mer footprint on the contig covers the interval (both ends inside the footprint). The rule is shared, the inputs are the recruit's own: the footprint is that of its reads that carry those k-mers, unclipped, placed by k-mers on either strand with no read-to-contig competition, on the contig before extension. A fragment carrying the junction k-mers that does not span (it stops inside a microhomology, reads only one side of an insertion between the walls, or reads a variant's novelty beside the junction and nothing past it) is not credited (no floor credit, no extension, no `XC` record, no report row); the log counts such fragments as `n_not_spanning`. THE CREDIT GUARD (CRIT-2): a spanning recruit is credited only when one of its reads also holds `--second-pass-min-crossing-windows` (default 5) consecutive windows that CROSS the junction: a window crosses a wall when it covers the wall's uncertainty region (every position the walls' own change-point likelihoods support within a factor of 100 of the best: one position at a clean wall, the shared bases of microhomology, the whole stretch beside a germline variant cluster that leaves a wall's position uncertain) with a confidently placed base either side, and it crosses the junction when it crosses either wall, so no read of one side alone spells one, and a recruit across either confident wall of a wide insert carries the junction. Where the walls are not both read against both references (no region), the point test at `junction`. Spanning is decided by one base at the wall, which one sequencing error can supply: a wild-type read of one gene carrying a germline variant beside the junction, with one error at the base before its gene's wall, spans, and holds one crossing window; a molecule carrying the junction holds one per base it reads past the wall. The log counts the spanning fragments the guard refused as `n_no_crossing_block`. Known limitations: docs/FUSION_FILTER.md, "Known limitation: wild-type reads that carry crossing windows". *Change after v0.1.26 (CRIT-2):* credit read the spanning test alone. *Change after v0.1.25 (audit 6, C6-113):* the run had to cross `junction` and nothing was asked of the fragment, so an index gap after the junction longer than `k - 1` refused the junction's own novel run (no recruits), a run ending inside a microhomology was taken, and a fragment holding any block of a crossing run was a recruit whether or not it crossed the junction itself. An intermediate rule (the run must cover the whole interval) recruited nothing where a templated insertion of `k - 2` bases or more sits between the walls, its inner windows being genome sequence |
| `n_recruit_raw` | recruits before the flood cap / reproducibility floor — distinguishes "none found" from "found and discarded". Counted after removing the recruits that are pass-1 molecules (see `n_recruited`): it is the number the flood cap sees, every fragment carrying a block of the junction k-mers that CARRIES the junction, by the credit guard's own test (a read holding `--second-pass-min-crossing-windows` consecutive junction-crossing windows), whether or not it spans the junction, so a flood of fragments carrying the junction is still a flood. One threshold for the cap and the credit, so every credited recruit is counted here. A fragment whose block lies only in novelty beside the junction (a wild-type read of a gene carrying a germline variant near it, or of a templated insert's source locus) carries no crossing block and is not counted. The reproducibility floor and the credit count only the spanning ones (`n_recruited`), so `n_recruit_raw` can exceed a credited `n_recruited`. *Change after v0.1.26 (FIXSPAN-1, NEW-1, REV-2, VREV-N1):* every fragment with a block of the junction k-mers counted, so the wild-type carriers of a germline variant beside the junction in a gene covered by more than the ceiling's worth of molecules discarded a real junction's recruits |
| `dup_ratio` | `1 − n_span_dedup/m`, 4 decimals, `m` the contig's own spanning fragments before grouping (the set `n_span_dedup` groups; it is the printed `n_span` only on a junction contig that does not represent its junction); `NA` when `m` is 0 or the contig has no junction. On a junction's representative `n_span` prints the junction's union, which need not be `m`. What `--max-contig-dup-ratio` reads (`highdup`; off by default since v0.1.29, audit 7 C7-104, so emit-only unless the flag is set below 1) |
| `n_coherent` | spanning fragments (read names) with a clean A→B read layout |
| `min_kmer_cov` | weakest k-mer coverage along the assembled core, in observations (see `len_core`) |
| `kmers_a` | contig k-mers labelled gene A |
| `kmers_b` | same for gene B |
| `run_a` | longest CONSECUTIVE gene-A k-mer run |
| `run_b` | same for gene B (min of the two feeds the `shortarm` gate) |
| `n_footprints` | position-distinct spanning molecules: representatives, taken in projected-extent order, no two of which have projected extents agreeing within 2 bases at both ends (`DUP_WINDOW`). Tags are not compared (that is `n_umis`). With `n_umis` and `n_no_umi` it makes the support floor's count, `independent()`: the smaller of `n_footprints` and `n_umis + n_no_umi` (`n_footprints` when no molecule carries a tag), plus `n_recruited`. Also the count the Background TSV's `support_score` tests |
| `n_starts` | distinct start positions (the `samestart` gate input; organic only: pass-1 molecules, not second-pass recruits) |
| `n_umis` | distinct normalised UMIs among tagged spanning molecules (`NA` when none carry one). A normalised UMI is the `RX` tag (or, with no `RX`, a bcl-convert style UMI in the read name's last colon field) with the two halves of a duplex UMI sorted so both strands of one molecule agree; this count compares them exactly (one base of difference is a distinct UMI), unlike `n_span_dedup` and `n_recruited` (above), which allow one base |
| `n_no_umi` | spanning fragments (read names) carrying no UMI (each counts as itself) |
| `n_novel` | contig k-mers absent from the whole reference (needs `--reference-kmers`) |
| `novel_run` | longest consecutive novel-k-mer run |
| `n_marker` | novel k-mers carried by at least one clipped read — the contig's private markers. This and the three marker counts below are 0, not NA, without `--reference-kmers` (no marker is looked for), unlike `n_novel` |
| `n_member` | fragments a marker confirms as belonging |
| `n_foreign` | fragments a marker contradicts: placed across a marker's whole window, read with called (A/C/G/T) bases that are not the marker |
| `n_unknown` | fragments observing no marker window: reaching none, or reaching them only through no-call (non-ACGT, e.g. `N`) bases |
| `n_reads` | the PAIR's calling reads: every calling read (record) of the pair's candidate fragments, both mates, whatever k-mers they carry; the same value on every contig of the pair. Not this contig's reads: the reads this contig is measured over are `mm_reads` |
| `mm_rate` | read-vs-contig mismatch rate over the `mm_reads` reads, 5 decimals: placed read bases that disagree with the contig over placed read bases compared (both read and contig base A/C/G/T); `NA` when no base was compared. What `--max-contig-mm-rate` reads (`mismatch`) |
| `mm_conc` | mismatch concentration: the share of the mismatches that fall in hot columns (`mm_hot`), 3 decimals; `NA` with no mismatch |
| `mm_hot` | hot columns: contig columns with at least 3 compared read bases, at least 2 of them disagreeing with the contig, and a disagreeing share of at least 25% |
| `mm_reads` | reads measured: the pair's calling reads, read-through clipped, that the read-to-contig competition awards this contig, less (with `--marker-metrics`) the reads of fragments a marker shows foreign to it. The competition: each read is placed by its k-mers on every contig of the pair; the contig with the most anchor votes wins (on equal votes the lower mismatch rate), and the read counts for the winner and for every other contig on which it has at least 90% of the winner's votes, rounded up (`ASSIGN_VOTE_FRAC` 0.90), and a mismatch rate at most the winner's plus 0.01 (`ASSIGN_MM_SLACK`), so a read can count for several contigs; a read that places on none counts for none. Reads, not fragments: a fragment's two mates compete separately. A pair with one contig gives it every read that places on it. The code's reason for the margins: two isoform contigs share most of their sequence and a read can belong to both, while a read from another molecule fits one contig well and the other badly |
| `mm_ambig` | read bases placed on the contig but not compared, because the read's or the contig's base there is a no-call (not A/C/G/T): left out of `mm_rate`'s numerator and denominator. Bases, not reads |
| `n_flip` | gene-label flips across the contig's read pool (repool seed signal) |
| `flip_rate` | flips per comparable column |
| `flip_frags` | fragments carrying flips |
| `flip_compared` | comparable columns |
| `run_ref_a` | `run_a` re-measured against gene A's padded reference window: only k-mers occurring exactly once in that window (either strand), never in gene B's, and inside a window placement that survives the anatomy decomposition's query-coverage competition count (`--reference`, with `--min-arm-kmer-run` above 0). Measured on the contig that represents each junction of a pair-path candidate (the junction TSV's `contig_idx`) and on each complete member of that junction, and only when the contig's weaker indexed run is under the `shortarm` floor; `NA` on every other contig and when the gene windows cannot be read. So the junction TSV's `member_would_pass` judges a member by the same rule, rescue included (*change after v0.1.29*, docs audit: members were judged on their indexed runs alone). Each arm's BETTER measurement feeds the `shortarm` gate — a header reading `run_b` under the floor with `contig_filter=PASS` is reconciled by these two tokens. The window placement only clears `shortarm`: it is a locality prior, not genome-unique evidence, and never stands in for a wall or a 5'->3' order, so a rescued contig whose depleted arm has no placed run has no wall there and is `wall_na` (audit 7, D4-1; the junction TSV's `rescue_would_pass`) |
| `run_ref_b` | same for gene B |
| `one_locus` | whether the contig's own sequence is ONE locus rather than a junction, read against the reference (no alignment): `yes` when EITHER rule says so (the paralog-homology class): (1) a gene's reference spells the contig from its own run to the contig's end (its walk toward the junction continues: v0.1.25's rule), or (2) read against both genes' references, a gene's reference explains the contig across the junction at least as well as the junction does (the gene's reference past its own run, through the partner's run, up to its change point, against the gene up to a change point and the partner's reference from there through the partner's run, up to the partner's change point). `no` when the junction explains it strictly better for both genes AND neither gene's reference runs to the contig's end. Under rule (2) each gene ends at its own change point, so non-reference bases at the contig's end (a sequencing error, adapter read-through) do not weigh on rule (2)'s reading; rule (1) alone keeps a paralog contig with little gene-B-only sequence on its decisive side one locus, which rule (2) alone read as a junction. Known limitations (docs/FUSION_FILTER.md, "Known limitation"): a true fusion whose partner continues the gene's sequence closely (>~76% identical) to the contig's end is `yes` by rule (1); and such a paralog contig is not held one locus when a base the gene's reference does not spell (a paralogous variant, a sample SNP) lies within its decisive end's last 4 bases: rule (1) does not fire, and it can be `no` with that wall NA; such a contig is `contig_filter=wall_na` (the missing-wall guard), not a call. `NA` when it cannot be read: no `--reference`, or an index without gene strands. When a gene's run is not placed on the reference (there is then no partner to compare with), or the two runs are out of order (gene A's last run k-mer starts at or after the end of gene B's first), rule (2) cannot be read and only rule (1) decides: `yes` when a gene's reference spells the contig to its end, `no` when both walls are read, else `NA`. `contig_filter=nobreakpoint` when `yes` (`none` for a contig with no junction). `no` does not imply both `breakpoint_a`/`breakpoint_b` are found: a wall needs its gene's own reference to stop at the junction with at least 10 bases past it, so a contig whose end lies within a few bases of where a gene's reference stops has no wall there and is not one locus by rule (1) |
| `junction_interval` | the bases a k-mer window must cover to cross this contig's junction, `lo-hi` (0-based contig offsets, inclusive; the junction TSV's `junction_interval`, here for every junction contig, merged or not), and what a molecule's matched footprint must cover to span it (`n_span`); `NA` when the walls were not read (spanning then crosses `junction`), `none` for a contig with no junction |
| `interval_moved_by_extension` | `1` when recruit extension would have moved this contig's walls or `junction_interval` (the junction TSV's column, here for every junction contig), `0` otherwise, `none` for a contig with no junction. The interval above, `one_locus` and the verdict read the contig as assembled |
| `twin_of` | the `contig` this one is the reciprocal twin of: a contig through both joins of a reciprocal translocation (gene blocks `X|Y|X`, the `A::B::A'` shape) is emitted twice, the second time reverse-complemented so that its other join is its junction, and each join is judged and written as a junction of its own; the twins share their reads. The twin is emitted only where the reference reads its junction as a join (not one locus, the fact `nobreakpoint` reads), so a paralog contig whose gene k-mers alone read `X|Y|X` is not twinned, and without `--reference` nothing is. `none` on every other contig. *Change after v0.1.27 (audit 7 C7-008):* such a contig had one junction, chosen by the strand of its seed's first read, and its other join no row unless another contig carried it. **What the twin says about order:** the twin is twinned whatever the contig's anatomy, so both joins of a one-molecule (`complex`) event are reported too, but a twin names the pair's 5' partner only through a `reciprocal` anatomy (`partner_order`): where fragments show one molecule carrying both joins, the original's A->B transition is the event's order and the twin, the same event read from its other end, names none. Each join is written in the VCF once, with its own verdict (VCF_OUTPUT.md). *Change after v0.1.28 (audit 8 ACC-1, ACC-2; Mark: B):* the twin of a `complex` contig voted the opposite order, so the call read `reciprocal` and, when the inserted gene had the lower gene index, named it `gene_a`; and a failing twin's join stayed a `PASS` record of the call |
| `orientation` | `5to3`: the sequence is written 5'->3' (written reverse-complemented when its stored order read both genes antisense); `index`: no 5' partner (no junction, or not determined), written as assembled. *Added after v0.1.28 (audit 7 C7-062)* |
| `five_prime_gene` | the gene on the sequence's left when `orientation` is `5to3`; NA otherwise. *Added after v0.1.28* |

## Breakpoints TSV (`--breakpoints-output`)

0-based coordinates; per-record (not per-fragment) counts. This TSV's `breakpoint_a` /
`breakpoint_b` share a name with the junction calls TSV's and nothing else: these are medians of
estimates from the supporting reads' alignments (position and CIGAR), kept for comparison with
aligner-based callers; the junction TSV's are 1-based walls read from the contig's own sequence
against the reference, and are the ones the VCF and the report use. **One row per passing junction** of a
pair, keyed by `isoform` + `contig_idx` as in the junction TSV, each row read from that
junction's own estimates; a pair's rows are ordered with its representative junction first, then
strongest first, and pairs by their gene-index-order label (the lower-index gene first, as the
contigs FASTA's `{pair}`) compared as text, which is not the written `fusion` on a re-ordered
pair (`gene_a`, below). *Change after v0.1.25 (audit 6 C6-023):* one row per
pair; a reader that keys on `fusion` alone must now take the first row, or key on
`fusion`+`isoform`+`contig_idx`.

Which junctions: every junction that passes the junction gate (the junction TSV's
`junction_pass`; the VCF writes such a junction PASS, or `undecomposed` when its contig did not
decompose, and not at all when it has neither an anatomy nor both walls; `--vcf-pass-only` drops
`undecomposed`). Strongest is ONE rank: the junction gate first, then whether the junction
carries the pair's 5'->3' order (its own order, as its anatomy reads it, is the pair's), then the
contig's independent molecules, then spanning fragments; a tie keeps the lower `isoform`. The
**representative** junction, the first row, is the first by that rank among the junctions whose
own contig verdict is PASS and that are not oriented against the pair: a junction whose own 5'->3'
order is the pair's, or that has no order of its own, is eligible; only one reading the opposite
order is left out. A junction's own order is what its anatomy says: an `undetermined` anatomy (no
fragment links an `A::B::A'` contig's two joins) or a `reciprocal` one names no order, so it is
eligible, whichever way its contig happened to be assembled (*change after v0.1.26, FIXREP-2:*
its contig's first A->B transition was read as its order, which could leave a gated
`undetermined` junction out as "against the pair" while the VCF wrote it as the call's PASS
record). Eligible is not equal: among junctions that clear the gate, one carrying the pair's order
ranks above one that names none, however many molecules that one has (*change after v0.1.26,
CRIT-1:* the rank did not read the order, so with FIXREP-2 alone an `A::B::A'` contig's
`undetermined` junction would have displaced the order-carrying junction of every reciprocal call
whose junctions all clear the gate. No verdict reads the rank; the VCF reads it only for a PASS
call none of whose junctions clears the gate, whose call record is written through its
representative, so there the order tier can move that record to the junction carrying the
pair's order). Every own-PASS junction is eligible when the pair has no order (as on a
balanced reciprocal translocation) or when none of them carries the pair's order. It is chosen
once and handed to every view (*change after v0.1.25, D1-D3:* only own-PASS junctions carrying
the pair's order were eligible), with one exception: on a PASS call none of whose junctions
clears the gate, when the representative does not decompose against the reference (no anatomy
boundary to place the VCF's call record), the next eligible junction in this order that does
represents the call instead, in every view (*change after the v0.1.26 candidate 3d04848, critic
X-1:* the call then had no VCF call record). It is the one the calls TSV's single row per pair stands
for (its `vaf` columns are this junction's), and the report's pair-level breakpoint; each row
is also a VAF anchor (the VAF TSV has one row per measured junction). A PASS call none of whose junctions
clears the gate has one row, its representative; a pair that is not a call has one row from its
strongest junction (every junction competes when none passes), so it still has a row; a pair with
no junction contig keeps one row pooled over its reads (`isoform`/`contig_idx` NA). Nothing in the
choice or the order comes from an alignment, so the same reads aligned or not list the same
junctions in the same order (the breakpoint columns are NA when the input carries no alignments),
when no record is duplicate-flagged: stripping the alignment removes the flag, and by default a
duplicate-flagged record is not a calling read (`n_duplicate_flagged_skipped` in the QC JSON).
The HTML report's call card lists the same junctions in the same order, labelled with their VCF
events (`J<n>`). A junction that did not pass never sets a call's breakpoints. *Change in
v0.1.22:* earlier versions took the tightest junction over all of the pair's junctions, before any
was judged; until after v0.1.25 the row was the passing junction whose estimates spread least,
while the call card took the strongest.

| column | meaning |
|---|---|
| `fusion` | the pair label `gene_a::gene_b`, in this row's gene order: 5'::3' when the pair is `5to3` (`gene_a`, below), otherwise gene-index order, as the contigs FASTA's `{pair}`. The `::` is a separator, not by itself a 5'->3' claim |
| `gene_a` | the 5' gene when the pair path's own PASS junctions oriented the pair (the calls' `partner_order` `5to3`, or `reciprocal` read against a named call at another junction); otherwise the pair's lower-index gene (the pair path's own `index` or `reciprocal`, and `named_5to3`, whose named re-ordering is made later and only on the call rows, so there this `gene_a` can differ from the calls'). Every row of a pair takes the pair's order, not its own junction's (the junction TSV's rows are in each junction's own). This TSV has no `partner_order` column: join on the unordered pair |
| `chrom_a` | its chromosome |
| `breakpoint_a` | breakend A, 0-based: the median of the estimates kept for A (`bp_a_n`), written as an integer (the half of a median that falls between two estimates is dropped: an even number of kept estimates takes the mean of the middle two, so a median of 1000.5 is written 1000, while the VAF TSV starts from the same median rounded to the nearest base, 1001); NA with no estimate. Not the mode: the median and the densest cluster (`bp_a_modal_n`) coincide on a tight cluster, not on a skewed one |
| `bp_a_n` | estimates kept for A: of all the row's estimates for A, those within 1,000 bases of their median (`BREAKPOINT_CLUSTER_WINDOW`), so distant reads do not move `breakpoint_a` |
| `bp_a_modal_n` | the size of the densest cluster among the kept estimates: the most of them spanning at most 100 bases (largest minus smallest; `DOMINANT_JUNCTION_WINDOW` 50 either side of a centre) |
| `gene_b` | the other gene: the 3' gene when `gene_a` is the 5' |
| `chrom_b` | its chromosome |
| `breakpoint_b` | breakend B, 0-based, as `breakpoint_a` |
| `bp_b_n` | estimates kept for B, as `bp_a_n` |
| `bp_b_modal_n` | the densest cluster among them, as `bp_a_modal_n` |
| `n_spanning_reads` | BAM records (calling reads, both mates, not deduplicated) placed on a reference sequence (RNAME not `*`) that carry index k-mers of both genes, from the fragments this row's junction counts in the junction TSV's `n_spanning`; on a pooled row, from every fragment of the pair. 0 when the input carries no alignments. Not the calls parquet's `n_spanning_reads` of the same name, which counts every read of the pair's fragments whose two top-scoring genes are the pair, with no junction and no alignment |
| `isoform` | the row's junction's `isoform` in the junction TSV; NA for a pair with no junction contig (its estimates are pooled) |
| `contig_idx` | the row's junction's `contig_idx` in the junction TSV (and the contigs FASTA); NA as `isoform` |

## Background TSV (`--fusion-background-output`)

**Emit-only diagnostic** (*new after v0.1.28, audit 7 C7-015*): the chimera-background
statistics, which left the default outputs (the calls TSV's `expected_background` and
`enrichment`, the contigs FASTA's `score`) because no verdict reads them and their names claimed
more than the fit supports. One row per pair candidate (the calls parquet's population, in its
order). The fit is the QC JSON's `model`: least squares on log counts over the sample's non-PASS
pairs, so its line is a typical (geometric-mean) count for two genes of these sizes, not an
expected count, and how much it explains (`r_squared`) varies by sample. `NA` where the model did
not fit.

**The fit.** The sample's own pair-path candidates whose
`pair_filter` (the pair path's own rollup) is not `PASS` are its chimeric background, including
those a bridged or named call carries to `filter` = `PASS` (the code's model: chimeric read
count scales with the product of the two genes' captured territory, here their transcript
lengths, the transcript end minus start the fusion index records). Over the background
candidates with both lengths known, an ordinary least-squares line `log10(supporting_fragments) = a + b *
log10(len_a * len_b)` is fitted, only when there are at least 20 of them
(`NOISE_MODEL_MIN_POINTS`) and their length products differ; otherwise the model is not fitted
(the QC JSON's `model.fit` is false) and every value below is NA, as it is for a pair whose
gene has no transcript length (an index without transcript coordinates has none). Every
pair-path candidate is scored against the line: `typical_background_fragments = 10^(a + b *
log10(len_a * len_b))`, and `fragment_ratio = supporting_fragments / typical_background_fragments`. A second line,
the same fit with the response in molecules, is fitted over the background candidates whose
call contig (the contig `contig_mm_rate` describes, this file's `contig`) has at least 1 independent molecule
(`independent()`, the count the support floor reads), with the same 20-candidate minimum (the
QC JSON's `mol_fit`, `mol_intercept`, `mol_slope`); it gives the pair's molecule-scale rate
`typical_background_molecules = 10^(a_mol + b_mol * log10(len_a * len_b))`, set only when both
lines are fitted. `support_score`, on a contig with a junction, is `-log10 P(X >= n_footprints)`
for `X` Poisson with that mean, never below 0 and near 0 for a count at or below the background rate, larger the
more surprising the contig's position-distinct molecules are for a pair of that gene-length
product.

| column | meaning |
|---|---|
| `sample_id`, `gene_a`, `gene_b`, `filter`, `supporting_fragments` | as in the calls parquet |
| `typical_background_fragments` | the reads fit at this pair's gene sizes (was `expected_background`) |
| `fragment_ratio` | `supporting_fragments / typical_background_fragments` (was `enrichment`) |
| `contig` | the contig the call is described by: the calls TSV's `contig_mm_*` contig, a contigs FASTA ordinal; NA with no contig |
| `n_footprints` | that contig's molecules by position (the FASTA's `n_footprints`) |
| `typical_background_molecules` | the same fit in molecules (the QC JSON's `mol_*`) |
| `support_score` | -log10 P(at least `n_footprints` \| Poisson at `typical_background_molecules`), on a contig with a junction (was the FASTA's `score`, there on every contig). Chimera counts are overdispersed, so this is not a calibrated P; where the molecule fit explains little it is close to a fixed transform of `n_footprints` |

## VAF TSV (`--fusion-vaf-output`)

The per-side breakdown behind the calls TSV's `vaf` and the VCF's `KS_VAF`. Research-only:
computed and written only with `--fusion-vaf-output` (over an indexed `--bam`; `--fastq` refuses
the flag), and emit-only: no verdict reads it. Written by `write_fusion_vaf_tsv`
(`fusions/vaf.rs`) from the junction-VAF pass, the one measurement that reads the BAM's
alignments. **One row per measured junction**: each breakpoints TSV row of a pair-path candidate
(for a call, every passing junction, the representative first; for a pair that is not a call,
its one row) anchored at its own breakpoints, with `isoform` and `contig_idx` appended to name it
(NA for a pair's pooled row). Rows follow the pair-path candidates' order in the calls
(`supporting_fragments`, descending), then the breakpoints TSV's order within a pair. A junction
whose breakpoints did not converge on both sides has no row: fewer than 5 estimates kept on
either side (the breakpoints TSV's `bp_a_n`/`bp_b_n`, `VAF_MIN_BREAKPOINT_READS`). Nor does one
whose breakpoint chromosome is not in the BAM header, one with no fragment to count on either
side, or one whose records around a breakpoint cannot be fetched or read from the BAM. Bridged and named calls have no row. The file is header-only over an index without
transcript coordinates or an unindexed `--bam`. *Change after v0.1.25 (audit 6 C6-023):* one row
per call, at one junction.

**How a side is measured.** Side A is `gene_a`'s breakpoint, its clips read into `gene_b`; side
B the reverse. The side's anchor is the most common soft-clip boundary among the reads within
1,000 bases of the breakpoints TSV's breakpoint (its median rounded to the nearest base, a half
rounded up, where the breakpoints TSV drops the half, so the two can differ by one base) whose clip is at least 15 bases (`VAF_MIN_CLIP`)
and whose `SA` places a segment in the partner gene's transcript span padded by 2 kb (on a tie
the lower position; the breakpoint itself when no read qualifies). The records within 1,000
bases of the anchor are read, unmapped, secondary, supplementary, QC-fail and duplicate-flagged
ones skipped (duplicate-flagged ones even under `--keep-duplicate-flagged`), and counted by read
name, so the counts are fragments. Its `alt` counts are breakpoint-split fragments whose clip is
CONFIRMED to read into the partner: a read whose soft clip of at least 15 bases starts within 10
bases of the anchor (`VAF_SPLIT_WINDOW`), the clip confirmed by any of three tiers: an `SA` into
the partner locus (its padded transcript span); anchored realignment of the clip against the
partner reference (`--reference`, unless it lacks the BAM header's first contig name: the clip's
first 40 junction-side bases match one of the four partner-reference frames around the other
side's anchor at 85% identity or more, with at least 15 bases compared and an offset of at most
3); or membership in the second pass's recruit set (`--second-pass`). The pass already proved such a molecule carries the junction's genome-novel
k-mers, which matters most in no-`--reference` runs where short partner tails earn no SA. A clip
at the anchor that confirms nothing counts in neither term. `alt` also counts a fragment with a
read in the window that is neither clipped at the anchor nor aligned across it whose mate is
aligned in the partner's padded span (the junction lies in the unsequenced insert). `ref`
counts fragments with a read aligned from at least 20 bases before the anchor to at least 20
after it (`VAF_REF_MARGIN`). A fragment counted as a split is not also counted as a mate or in
`ref`, and a mate-straddling fragment is not counted in `ref`. A wild-type fragment whose two
mates straddle the anchor counts in neither term while a fusion fragment straddling it counts
in `alt`; the code's own comment records this as an open question (`fusion_vaf.rs`,
`side_vaf`: the two terms sit in different sampling frames, so the ratio leans high). The recruit
set is every recruit of a contig that is not a flood that passes the credit's sequence test
(`n_recruited`'s: its matched footprint spans the junction and one of its reads holds the block
of junction-crossing windows), credited or not: whether a read crosses the junction is a fact
about its sequence, so a recount or a recruit under the reproducibility floor, which extends no
contig and enters no evidence BAM, still confirms here, while a fragment carrying the junction's
k-mers without spanning it does not (*change after v0.1.25, audit 6 C6-113:* every recruit was in
the set), nor one that spans without the crossing block (*change after v0.1.26, CRIT-2:*
spanning alone confirmed, so a wild-type read with one error at the wall base could).
`alt_recruit_a`/`alt_recruit_b` disclose how many of each side's `alt` rest on the recruit tier
alone.

| column | meaning |
|---|---|
| `sample_id` | as above |
| `gene_a` | the pair path's gene A: the 5' partner when the pair path's junctions oriented the pair, else gene-index order. A calls row its named call re-orders (`partner_order` = `named_5to3`, or `reciprocal` read against a named call) keeps the pair path's order here; join on the unordered pair |
| `gene_b` | the other gene |
| `support` | the pair's `supporting_fragments` (fragments), repeated on each of its rows; not the VAF numerator (that is `alt_a`/`alt_b`) |
| `alt_a` | side A's fusion fragments: confirmed splits plus mate-straddling fragments (above) |
| `ref_a` | side A's wild-type fragments: a read aligned across the anchor with at least 20 bases either side |
| `depth_a` | `alt_a + ref_a`, fragments |
| `vaf_a` | `alt_a / depth_a`, 5 decimals; 0 when `depth_a` is 0. Raw: not noise-corrected, so it still carries chimeric contamination |
| `vaf_a_lo` | the exact (Clopper-Pearson) 95% interval's lower bound on `vaf_a`, 5 decimals; 0 when `depth_a` is 0 |
| `vaf_a_hi` | its upper bound; 1 when `depth_a` is 0 |
| `sanity_depth_a` | a cross-check, NOT the estimate: fragments covering the base 2 before the anchor or the base 2 after it, the larger of the two counts (`VAF_FLANK_OFFSET` 2), the unsequenced insert of a properly paired same-chromosome read pair counted as covered |
| `sanity_vaf_a` | `alt_a / sanity_depth_a`, 5 decimals; 0 when `sanity_depth_a` is 0. A cross-check, not the estimate |
| `alt_b` | as `alt_a`, at side B |
| `ref_b` | as `ref_a`, at side B |
| `depth_b` | `alt_b + ref_b` |
| `vaf_b` | as `vaf_a`, at side B |
| `vaf_b_lo` | as `vaf_a_lo` |
| `vaf_b_hi` | as `vaf_a_hi` |
| `sanity_depth_b` | as `sanity_depth_a`, at side B |
| `sanity_vaf_b` | as `sanity_vaf_a`, at side B |
| `vaf` | the combined junction VAF, 5 decimals: the mean of `vaf_a` and `vaf_b` weighted by the inverse of each side's variance, the variance read from its 95% interval's half-width (`(hi - lo) / (2 x 1.96)`, squared, floored at 1e-9); a side with `depth` 0 is left out, so with one side left it is that side's value. NOT noise-corrected. The calls TSV's `vaf` (for the pair's first row) and the VCF's `KS_VAF` (for this junction) are this value |
| `vaf_lo` | `vaf - 1.96 x se`, floored at 0, 5 decimals: `se` is the larger of the weighted combination's standard error and the better single side's, because the two sides count the same fusion fragments and are not independent. The calls TSV's `vaf_ci_lo` |
| `vaf_hi` | `vaf + 1.96 x se`, capped at 1. The calls TSV's `vaf_ci_hi` |
| `q_pvalue` | the p-value of Cochran's Q test of the two sides' disagreement (one degree of freedom), 4 decimals; `1.0000` when only one side has depth |
| `sides_discordant` | `true` when `q_pvalue` is below 0.05 (the sides disagree beyond sampling error, and the combined interval understates the uncertainty: read the per-side values), else `false` |
| `alt_recruit_a` | of `alt_a`, the confirmed splits whose only confirmation is the recruit tier (no `SA` into the partner, no anchored match); 0 without `--second-pass` |
| `alt_recruit_b` | the same at side B |
| `isoform` | the row's junction's `isoform` in the junction TSV, as the breakpoints TSV row's; NA on a pair's pooled row |
| `contig_idx` | the row's junction's `contig_idx` in the junction TSV (and the contigs FASTA); NA as `isoform` |

## Novel k-mers TSV (`--fusion-novel-kmers-output`)

One row per genome-novel run per contig (every contig, with its verdict alongside —
which runs to trust is the consumer's decision). Rows are written only with `--reference-kmers`,
which says what is genome-novel; without it the file holds its header alone. A run of fewer than
`--min-novel-run` k-mers (default 1, which drops none) has no row. Pairs come in gene-index order,
each pair's contigs by ordinal.

| column | meaning |
|---|---|
| `sample_id` | as above |
| `gene_a` | pair's gene A: the lower-index gene (gene-index order, as the contigs FASTA's `{pair}`; not a 5'->3' claim) |
| `gene_b` | pair's gene B |
| `contig` | contig ordinal |
| `role` | contig role |
| `contig_filter` | contig verdict |
| `offset` | run's 0-based offset in the contig as written (the contigs FASTA's sequence; *change after v0.1.28, audit 7 C7-062*: the contig as stored) |
| `n_kmers` | k-mers in the run |
| `seq` | the run's sequence |

## Molecules TSV (`--fusion-molecules-output`)

One row per read per contig — the audit trail behind the molecule counts. Which contigs: junction
contigs only (a contig with no junction has no rows), and of those only the ones with at least
`--molecules-min-span` (default 1) spanning molecules, counted after any `--marker-support`
exclusion (the contig's own spanning count, as the contigs FASTA's `n_span` on a contig that does
not represent a junction); a contig under that floor is left out whole, never cut part-way. Which
reads: every read the read-to-contig competition awards the contig (the contigs FASTA's
`mm_reads` row states the rule), spanning or not, placed or not. Every position is a 0-based offset
in the contig as written, extents half-open. A read whose fragment is not one of the contig's
counted spanning molecules (it does not span the junction, or `--marker-support` excluded it) has
`-` in `frag_plo`, `frag_phi`, `fp_group` and `start_group` (`-`, not 0, because 0 is a position)
and an empty `frag_umi`. `gene_a`/`gene_b` are the pair's genes in gene-index order.

| column | meaning |
|---|---|
| `sample_id` | as above |
| `gene_a` | pair's gene A |
| `gene_b` | pair's gene B |
| `contig` | contig ordinal |
| `qname` | read name |
| `umi` | its normalised UMI (the `RX` tag, else a read-name UMI, as the contigs FASTA's `n_umis` describes); empty when it carries none |
| `mate` | `1` (first in template), `2` (last in template) or `0` (neither flag set) |
| `placed` | `1` when at least 2 of its k-mers agree on one placement on the contig (the spanning count's anchor floor, `MIN_SPANNING_ANCHOR_KMERS`), else `0`; a `0` read adds nothing to a molecule |
| `votes` | placement votes (the k-mers agreeing on its placement); 0 when no k-mer places it |
| `off` | placement offset (of the read-through-clipped read, as every placement here): where the read's leading base, read in the written contig's direction, sits in the contig as written (the contigs FASTA's sequence; may be negative or past its end). A read no k-mer places has `off`, `ext_lo` and `ext_hi` 0; a read placed under the floor (`placed` 0) shows its placement. *Change after v0.1.28 (audit 7 C7-062):* the contig as stored |
| `ext_lo` | projected molecule extent low (this read's, half-open `[ext_lo, ext_hi)`, in the contig as written, as every position in this TSV) |
| `ext_hi` | projected molecule extent high (a read-through read ends at its fragment end, not its read end) |
| `frag_plo` | the fragment's (read name's) grouped extent low: the union of its placed reads' projected extents (`ext_lo`..`ext_hi`, reads with `placed` 1), the extent `fp_group` and `n_span_dedup` group on (`start_group` on its low end) |
| `frag_phi` | the fragment's grouped extent high |
| `frag_umi` | the fragment's normalised UMI: the first non-empty `umi` among its placed reads; empty when none carries one |
| `fp_group` | footprint group id (what `n_footprints` counts) |
| `start_group` | start group id (what `n_starts` counts) |

## Breakends TSV (`--fusion-breakends-output`)

Breakend chaining (`--breakends`; design: BREAKEND_CHAINING.md). One row per breakend
cluster — a single-gene junction found from its genome-novel straddle k-mers — and
one `bridged` row per chained pair of breakends asserting an insertion-bridged
fusion. The disclosure surface for everything the chainer declined to fuse as well
as for what it fused. Each `bridged` row is also a call: a calls parquet/TSV row
(`call_classes` contains `bridged`, `bridge_ids` names it), a VCF event and a report entry.
Chaining is on whenever `--reference-kmers` is given, whatever outputs are requested, and it
needs a fusion index with gene strands: a run with chaining on over an index without them stops
at startup (rebuild the index, or pass `--breakends false`). The one experimental part is the
`partner-seq` placement (`placement`, below; `--bridge-min-verified-arm-molecules`, off by
default), which its help marks EXPERIMENTAL. Breakend rows come first, in `id` order, then the
bridged rows in `BR<n>` order. A breakend has a row only at or above the floor: `n_molecules` at
least `--breakend-min-molecules` (unset, the `--min-contig-molecules` value); a cluster under it
is counted in the log, not written.

| column | meaning |
|---|---|
| `row_type` | `breakend` or `bridged` |
| `sample_id` | as above |
| `id` | `BE<n>` on a breakend row, `BR<n>` on a bridged row. Breakends are numbered from 1, strongest first: `n_molecules` descending, then the gene's name, then the wall position; a sub-floor cluster ranks after every written breakend, so the written ids run from `BE1` without gaps. Bridges are numbered from 1 in the order chaining accepts them, each breakend in at most one bridge: bridges whose two arms placed themselves before those with a `partner-seq` arm, then the weaker arm's `n_molecules`, descending, then the distance between the two arms' foreign boundaries, ascending, then the arms' breakend order |
| `gene` | the breakend's gene; `A::B` on bridged rows, in CANONICAL (ascending gene-index) order so the label is stable across samples — a consumer matching on it (a benchmark scorer, say) sees one ordering, never both |
| `gene_wall_chrom` / `gene_wall_pos` | the cluster's modal k-mer wall — the gene base next to the junction (1-based): the last gene base when `junction_side=right`, the first when `left`; NA when no member has a wall |
| `n_walled` | candidate reads of the breakend's wall family with a wall observation of their own within 2 bases of `gene_wall_pos` (`MODE_TOL`), on its contig and side; 0 when no member has a wall |
| `junction_side` | which side of the gene block the foreign sequence continues on, in reference-forward orientation |
| `n_fragments` | fragments (distinct read names) among the breakend's wall family's candidate reads; both mates of one pair straddling the junction are one fragment (bridged: min of the two halves). *Change after v0.1.29:* each straddling record counted, so overlapping mates counted twice |
| `n_molecules` | independent molecules carrying the breakend's junction: min(distinct sequenced UMIs + untagged fragments, distinct junction-relative footprints), never the read name — what the floors read (bridged: min of the two halves). Counted over the breakend's wall family: a straddle cluster's members are grouped by wall (within 2 bases of the cluster's modal wall, then of the modal wall of the rest, and so on; an unwalled member joins the family whose genome-novel k-mers it shares most, none on a tie or when it shares none), and the cluster is reported as ONE breakend, its family with the most molecules (ties: more fragments (distinct read names), then the smaller wall coordinate; the families' molecules are compared as counted over their members' junction reads alone, before the whole-fragment footprints below, which this column reports); `n_fragments`, `n_walled`, the consensus and the evidence BAM's `BK` tags cover that family, and the other families are not reported. A breakend under the floor (`--breakend-min-molecules`, unset the `--min-contig-molecules` value, compared with this column) is not written, as any sub-floor cluster (*change after v0.1.27, audit 7 C7-007 and its fix review F5-1/F5-2:* every member of the straddle cluster was counted under the modal wall, so two junction families sharing a novel stretch pooled their molecules, and choosing the reported wall by read count could hand a junction's call to a family with fewer molecules). A fragment's footprint is the whole fragment's: its junction reads' extents, widened by each of its other reads (a mate) that places by k-mers on the breakend's arm (the gene's reference up to the wall, then the foreign consensus and the placed locus's reference; the consensus alone when unplaced), as the pair path places a read on its contig. A mate that does not place adds nothing. *Change after v0.1.26 (audit 6 RPT-5):* the junction reads' extents alone, so fixed-length reads of distinct molecules starting within 2 bp counted as one |
| `max_straddle_kmers` | longest straddle run in the cluster |
| `foreign_chrom` / `foreign_boundary` / `foreign_extends` | foreign-arm placement: the segment's junction-adjacent base (1-based) and which direction the segment occupies from it. For a `kmer` placement the boundary is the first base past the gene wall that the placed locus's reference spells along the placed diagonal (as `kmer_boundary`); bases between the wall and it that the locus does not spell are `untemplated_len`, not part of the segment. On bridged rows the bracketed segment's chrom/start (the lower of the two arms' boundaries, also when they abut or cross). *Change after v0.1.24 (audit 6, C6-007):* the boundary was the placed diagonal's image of the consensus's first base, so untemplated bases at the junction, or an indel before the first placed k-mer, moved it (and `bridge_span`, and the VCF's foreign-end `POS`) by their length |
| `n_sa_placed` | always NA: it counted the aligner's SA entries, which nothing reads any more; the column is kept so positional readers do not shift |
| `n_mate_corroborated` | always NA: it counted mates near the placement by their alignment; kept as `n_sa_placed` is |
| `panel_overlap` | the indexed gene whose transcript span ± 1 kb contains the foreign boundary, the breakend's own gene included (another gene is the direct-pair machinery's claim, the own gene an intragenic event; never chained), the first in index order when several do, or NA. Breakend chaining refuses a fusion index without gene strands at startup, so the column is never NA for want of them (*change after v0.1.27, audit 7 C7-067:* over such an index it was always NA and the demotion silently off) |
| `verdict` | the first of these tests the breakend fails, in this order, else `PASS`: `panel-overlap` (foreign boundary inside an indexed gene — another gene is the direct-pair machinery's claim, the breakend's own gene an intragenic event), `local` (foreign boundary on the gene wall's chromosome within 2 kb of the wall, `LOCAL_MAX_DIST`, and, `panel-overlap` being tested first, in no indexed gene's span ± 1 kb: a local event, in the code's words an insertion allele or a messy locus, never chained on that placement and not counted toward the per-gene cap, local artefacts being common enough, the code says, that counting them would drown a gene's one real junction), `unplaced` (no trusted placement), `unwalled` (placed, but no consensus gene-side wall — either no member has a k-mer wall, or fewer than half the cluster's molecules have their own wall at the modal one (10% until v0.1.28, audit 7 C7-017) (`n_wall_molecules` of `n_cluster_molecules`), a repeat-family block with a few reads leaving the gene at one base rather than a junction; the gene end has no coordinate the cluster agrees on, so the arm is never chained), `gene-capped` (beyond the gene's --breakend-max-per-gene strongest by molecules; disclosed, never chained). Sub-floor clusters, which fail the floor before every test here, are counted in the log but not written. `PASS`: at or above the floor, placed, its wall the cluster's consensus, in no indexed gene's span, not local and within its gene's cap, so eligible to chain into a bridge (with `--bridge-min-arm-molecules` on top). A junction, not a call: only a `bridged` row is a call, and the report marks a `PASS` breakend "clears floor". A `PASS` breakend that chains names its bridge in `bridge_id`; one that does not is a lone breakend (docs/GLOSSARY.md), which the VCF writes only with `--vcf-breakends` |
| `bridge_id` | on a breakend row, the bridged row it chained into, or NA; on a bridged row, its own `BR<n>` |
| `breakend_ids` | bridged rows: `BE<a>+BE<b>` |
| `bridge_span` | bridged rows: bracketed segment length in bases, signed: `last - first + 1` over the segment's first base (the right-extending arm's foreign boundary) and last base (the left-extending arm's) — positive, the segment's bases with both boundaries included (the inserted bases); 0, the arms abut; negative, the boundaries cross by that many bases, which a gene and the segment must both spell (microhomology or placement jitter, tolerated to 50). This is `junction_overlap`'s convention with the sign turned to count inserted bases. The segment is inferred from the reference between the two placements, not read-spanned |
| `straddle_seq` | the cluster's junction signature: the longest member straddle whose every genome-novel k-mer is carried by at least half as many molecules as the cluster's best-supported k-mer, and by at least 2 (ties to the smallest sequence; when none qualifies, the longest straddle, ties again to the smallest; `straddle_source` says which), spelled on the gene's forward reference strand (as the read was sequenced when it has no placed gene run): one member read's junction sequence (`max_straddle_kmers` is the longest run's length). `kintsugi genotype` cuts a bridged arm's signature from `arm_seq` and uses this only when the arm has no usable `arm_junction`, and then only if `straddle_source` is `confirmed` (*change after v0.1.28, audit 7 C7-029*: this was always the signature) |
| `placement` | how `foreign_*` was decided: `kmer` — the cluster's foreign consensus (a pileup of its members) placed by its genome-unique k-mers (needs `--reference-positions`; docs/ALIGNMENT_FREE_BREAKENDS.md); `partner-seq` — the cluster could not place itself, and it was placed in chaining where the foreign end of its straddle sequence (18+ bases) occurs exactly once, on either strand, in the reference window its bridge partner brackets (`--bridge-min-verified-arm-molecules`, off by default; needs `--reference`); NA when unplaced. On bridged rows, `partner-seq` if either arm was so placed. (`sa` and `partner`, the aligner-based routes, were removed.) |
| `kmer_chrom` / `kmer_boundary` / `kmer_extends` | the k-mer route's placement of this cluster's foreign consensus (same geometry as `foreign_*`), disclosed whenever `--reference-positions` was given, whether or not it decided `foreign_*`; NA when no consensus assembled past the gene block or no sampled unique k-mer hit. The boundary is measured, not extrapolated: from the first placed k-mer (the consensus's first sampled genome-unique k-mer on the modal diagonal, an exact match) the consensus is compared with the placed locus's reference back to the gene wall, by the change point the gene wall's walk uses (a base the reference explains matches with probability 0.99, an untemplated base is any base; small indels shift the diagonal, each charged one mismatch), and the boundary is the first base past the wall that the reference spells. When the reference cannot be compared there (its contig is not in `--reference`, or a base is not A/C/G/T), it is the first placed k-mer's junction-side base (k-mer-anchored; `untemplated_len` NA) |
| `n_kmer_hits` / `n_kmer_total` | sampled genome-unique k-mers of the consensus on the modal diagonal / in total — trusted at >= 3 and >= 80% |
| `foreign_len` | bases of foreign consensus past the junction |
| `kmer_members` | `aligned/considered`: members that aligned into the consensus pileup (shared >= 3 straddle k-mers with the representative) over members considered (capped at 400) — the k-mer route's share-of-cluster disclosure; a welded novelty family aligns few |
| `straddle_junction` | the junction inside `straddle_seq` as written, `lo-hi` (0-based, inclusive): the bases a k-mer window must cover to cross it — one the foreign locus does not spell and one the gene does not spell. The gene side is the representative read's own k-mer wall; the foreign side is where the placed foreign locus starts spelling the straddle: the gene wall's change-point walk, run on the placement's diagonal from the straddle's far foreign end back toward the gene, so microhomology lies between the two, and bases next to the junction that neither side spells (a variant, an indel, a non-templated base) are inside the interval. NA when either side is not measured (no wall on the representative read inside its straddle, no placement, or the foreign locus does not spell the straddle on the placement's diagonal) and on bridged rows. Emit-only — the genotype signature of a bridged arm cut from `straddle_seq` (the fallback; see `arm_junction`) keeps only windows that cover it |
| `untemplated_len` | consensus bases between the gene wall and `kmer_boundary` that the placed locus's reference does not spell: untemplated bases at the junction (the named breakends TSV's column, same meaning and the same scores); `0` for a direct join, and when bases next to the junction are the segment's with a small indel the walk crosses (it crosses an indel with at least four matching bases between it and the junction; with fewer, those bases are counted here, as `straddle_junction` counts them). The k-mer route's measurement, beside `kmer_*`; it describes `foreign_boundary` when `placement` = `kmer`. NA when `kmer_*` is NA, when the boundary is k-mer-anchored (no reference comparison), and on bridged rows. *Added after v0.1.24 (audit 6, C6-007)* |
| `arm_seq` | the arm's consensus sequence — gene side, wall, foreign side — anchored at the gene wall alone: the foreign side is every base past the wall that two molecules reach, so bases next to the junction that the partner locus does not spell (`untemplated_len`) lie between the gene side and the partner's sequence, and nothing in it depends on the placement (`foreign_*`, `kmer_*`). Built from the cluster's own member reads, spelled on the gene's forward reference strand like `straddle_seq`: gene on the left when `junction_side=right`, on the right when `left`. Who votes: a member whose own k-mer wall on its straddle's side is exactly the breakend's modal wall (`gene_wall_chrom`/`gene_wall_pos`, same side), anchored at that wall — no alignment of any kind, and members whose wall lies elsewhere do not vote. One vote per molecule: a fragment's reads are one molecule; fragments group by sequenced UMI tag, untagged ones by junction-relative footprint (both ends within 2 bases); within a molecule a base needs a strict majority of its reads, else the molecule abstains there. Each side extends from the wall while at least 2 molecules cover the base and stops at the first that falls short; the base written is the one a strict majority of the covering molecules vote for, with at least 2 votes, else `N` (an unresolved base does not truncate the arm); `N`s at the outer ends are trimmed. Every member votes (the foreign consensus's 400-read cap does not apply). NA on bridged rows (their arms are their two breakend rows), without a gene wall, with fewer than 2 voting molecules, or with a side empty. Emit-only: nothing in calling, placement, chaining or genotyping reads it, and a `--breakends` re-run over the evidence BAM reproduces it |
| `arm_wall` | 0-based offset in `arm_seq` as written of the gene base at `gene_wall_pos`: the last gene base when `junction_side=right`, the first when `left`. NA with `arm_seq` |
| `arm_junction` | the junction inside `arm_seq` as written (`lo-hi`, 0-based, inclusive; `straddle_junction`'s meaning), measured on the consensus itself: the gene side is the arm's wall, the foreign side where the placed foreign locus starts spelling `arm_seq` (the same change-point walk `straddle_junction` uses, on the placement's diagonal). NA when the arm's foreign side is not measured (no k-mer placement, a placement by sequence in a partner's window, or the foreign locus does not spell the arm on its diagonal) — `arm_wall` still locates the gene side. `kintsugi genotype` cuts a bridged arm's signature from `arm_seq` over this interval, skipping windows over an `N`, so one read's error is outvoted (audit 7 C7-029). *Change after v0.1.28:* it was `straddle_junction` carried into the arm, written only when `straddle_seq` occurred in `arm_seq` exactly, so a straddle carrying its read's error left it NA |
| `arm_voting_umis` | molecules that voted for `arm_seq`, grouped by UMI (untagged fragments by footprint): a vote count, not the arm's molecule support, which is `n_molecules` (a different, more conservative definition). NA with `arm_seq` |
| `straddle_source` | which rule chose `straddle_seq`: `confirmed` (the longest straddle whose every genome-novel k-mer is carried by at least half as many molecules as the cluster's best-supported k-mer, and by at least 2), `unconfirmed` (no member qualifies, as when every molecule carries its own read error: the longest straddle is kept and written, but no molecule majority vouches for it, and `kintsugi genotype` does not use it: an arm without a usable `arm_junction` and with this straddle is unassessable, with the reason), `none` (no straddle). Ties in length go to the smaller sequence in both cases. NA on bridged rows. *Change after v0.1.27 (audit 7 C7-029):* the fallback was not disclosed and broke length ties the other way |
| `n_wall_molecules` | independent molecules (tags and junction-relative footprints, as `n_molecules`) among the members walled at `gene_wall_pos`: the wall-share guard's numerator. *Change after v0.1.28 (audit 8 G1-3, G1-4):* the guard counted reads, and the counts it read were not written |
| `n_cluster_molecules` | independent molecules in the whole straddle cluster the breakend's wall family was chosen from: the wall-share guard's denominator. The verdict is `unwalled` when `n_wall_molecules` is below 50% of it (10% until v0.1.28) |

## Named breakends TSV (`--fusion-named-breakends-output`)

`--breakend-names`; design: BREAKEND_CHAINING.md, "Named breakends". The fusions WDL delivers it as `fusions_named_breakends` (`<stem>.fusions.named.tsv`,
`emit_named_breakends`, on by default; *change after v0.1.30:* the WDL did not deliver it). One row per breakend tail
the naming path evaluated: every sequence-defined breakend cluster with a tail whose placement
lands in a panel gene other than its own, away from its own wall, and every tail that could
hold a placement but was not placed (`unplaced`, disclosed rather than dropped), then every
cluster kept for its molecules that yielded no tail at all (`no_seed`: the seed of a tail is
the first foreign bases past the gene wall on which at least two molecules piled at one exact
wall agree, each molecule (its tag, else its read name) voting its reads' majority base and a
tie for the most votes giving none (reads voted until v0.1.29, audit 8 G5-1); a cluster is
`no_seed` when no wall gives one, even after the members on the side most of them leave the
gene by are re-cut at the wall that keeps the most of them, or when no member has `k - 1` gene
bases before the wall)
or one too short to place (`short_tail`). A tail placed
outside every panel gene, near its own wall or in its own gene has no row (`n_not_panel`,
`n_local_or_own` in the log). A cluster is kept only when its members' distinct UMIs (compared
exactly) plus their untagged fragments (counted by read name) number at least
`--breakend-name-min-molecules` (default 4): no cluster under that count could reach the
molecule floor `lowsupport` applies (in the code's words, the clusters kept are those that
"could reach the support floor at all"), so it is dropped before any tail is built and has no row
of any kind (the log's `n_clusters` and `n_kept`). Rows come in this order: every evaluated tail,
cluster by cluster, then the `no_seed` rows, then the `short_tail` rows.

**Which unplaced tails get a row.** A placement is trusted only with at least 3 k-mers on its
diagonal (the breakend route's floor), and a sequence of `L` bases holds `L - k + 1` k-mers, so
no tail shorter than `k + 3 - 1` bases (25 at `k = 23`: `breakend_name_placement_floor`) can be
placed, whatever its sequence. Those tails are `short_tail` rows (partner columns `NA`, the
tail as far as it was walked; *change after v0.1.27, audit 7 fix review F5-4:* they had no row),
and they are counted in the log (`n_short_below_k`, `n_short_below_floor`) and in the QC JSON
(`breakend_name_short_tails_below_k`: shorter than `k`, no k-mer at all;
`breakend_name_short_tails_below_floor`: `k` bases up to one short of the floor). A tail at
the floor or longer that is still not placed is an `unplaced` row. The rows with
`verdict` = `named` are the named calls; the calls parquet and TSV take one per gene pair, the
best-supported (first on ties: `NameReport::calls`), so this TSV can hold more `named` rows for
one pair than the calls carry (`call_classes` contains `named_breakend`, `named_id` names the one
taken). The calls are numbered `NB<n>` from 1, in the order of each gene pair's first `named` row
in this file; the call is that pair's `named` row with the most molecules (`n_molecules`, the
first on a tie), so `NB<n>` need not be the pair's first row, and this TSV has no id column to
say which row it is. `NB<n>` is the calls' `named_id`, the VCF's two records of the call (none
for the pair's other `named` rows), the evidence BAM's `BK` and the report's key. A placed tail
that was not named is the VCF's `NR<n>`, `n` its data row here. Naming is on whenever
`--reference-kmers` is given (`--breakend-names false` turns it off), and a run missing
`--reference` or `--reference-positions` then stops at startup.

| column | meaning |
|---|---|
| `sample_id` | as above |
| `gene` | the breakend's gene (the one whose k-mers the reads carry) |
| `partner` | the panel gene whose annotated body holds the tail's first base at the partner locus: the gene whose unpadded body (its transcript span as the index records it: for a genePred annotation the union of its transcripts, min txStart to max txEnd; for a GTF its `gene` row) holds it, else the gene whose body padded by 1 kb does. A position two genes tie for (inside both bodies, or inside only the paddings of both) is named `GENE1/GENE2` in genomic order, the same label in the calls parquet and TSV, the VCF (`KS_GENES`, `KS_GENE`, `KS_NAME_FUSION`) and the HTML report; such a call has a 5'->3' order only when the tied genes share a strand (`strand_unknown` otherwise) |
| `verdict` | `named`; `unplaced` (a tail of at least `breakend_name_placement_floor` bases that neither placement route placed: the partner columns are `NA` and `tail` is the tail consensus); `short_tail` (a tail shorter than `breakend_name_placement_floor`, which no placement can take: partner columns `NA`, `n_molecules` over the members' junction reads alone); `no_seed` (a kept cluster whose members yield no tail: no two at one exact wall, and no wall on the side most of them leave the gene by to which two of them can be re-cut; the modal wall, `n_member_fragments`, and `n_molecules` over the members' junction reads alone (no junction test is possible); partner columns `NA`, `tail` empty; *change after v0.1.27, audit 7 C7-006:* such a cluster was dropped with no row); `short` (the junction-consistent tail's longest exact stretch at the partner is shorter than the certificate in force can scan: 24 bases at `--breakend-name-margin 2`, 36 at 3, `12 x margin`; *change after v0.1.27, audit 7 C7-057:* 24 at either margin, so at margin 3 a 24-35-base tail was reported `cert-fail` though never scanned); `lowsupport` (fewer carrying molecules than `--breakend-name-min-molecules`); `cert-fail` (the tail is not certified unique genome-wide at `--breakend-name-margin`: `cert_m2`/`cert_m3` say why). Tested in that order, so a tail both short and under-supported is `short` |
| `name_margin` | the margin the tail holds (`2`, or `3` meaning at least 3); `NA` unless certified |
| `thin_margin` | `yes` when it holds at 2 but not at 3; `NA` unless certified |
| `gene_wall_chrom` / `gene_wall_pos` | the gene-side wall: the last gene base (1-based). Found in two steps: the sequence-defined wall (modal over the cluster) builds and places the tail; then, with the partner placed, the wall is the maximum-likelihood change point between the gene's continuation and the partner's reference, both compared base by base (so partner sequence similar to the gene's continuation no longer drags the wall through the homology), and the tail, its junction test and its certificate are taken again from there |
| `wall_lo` / `wall_hi` | the equally likely walls next to `gene_wall_pos` (1-based, genomic order): the junction's bases that both references explain equally (exact microhomology) leave the wall anywhere in this interval, `wall_hi - wall_lo` bases wide; `gene_wall_pos` is the end that gives those bases to the gene. Equal to `gene_wall_pos` when the junction is exact or the tail is unplaced. *Change after v0.1.27 (audit 7 C7-020):* the interval ran from the first equally likely wall to the last even when walls between them were less likely (one mismatch on each side of a homologous stretch), overstating the microhomology and `CIPOS`; it is now the contiguous run of equally likely walls ending at `gene_wall_pos` |
| `junction_side` | `right` when the foreign sequence follows the wall on the reference, `left` when it precedes it |
| `partner_chrom` / `partner_pos` / `partner_strand` | the partner locus: the partner's first base (1-based) — the first tail base past any untemplated bases — on the placed diagonal, and the direction the tail runs from it (`+` rightwards, `-` leftwards on the reverse strand) |
| `untemplated_len` | tail bases between the gene wall and the partner's first base that the partner's reference does not explain: the maximum-likelihood change point along the placed diagonal (a base the partner explains matches with probability 0.99, an untemplated base is any base); `0` for a direct join |
| `placed_by` | how the tail was placed — the modal diagonal of its k-mers, trusted at >= 3 k-mers on it and >= 80% of those observed (the breakend route's rule): `unique_kmers` (its sampled genome-unique k-mers, `--reference-positions`) or, when those cannot place it (a repeat-derived tail), `panel_kmers` (every k-mer's occurrences in the panel's gene bodies, repeats included). Placement only proposes the partner locus; the certificate (`cert_m2` / `cert_m3`) alone decides whether it is named, whichever route proposed it. The code expects most named tails to be placed by `panel_kmers`, for this reason: a tail carrying a panel gene's genome-unique k-mers puts two genes' k-mers in its read, which the pair path claims (the naming path skips every fragment pass 1 assigned to a pair-path candidate). No measurement of the split is cited |
| `ell_stage1` | the longest exact stretch at the partner of the cluster's tail (past `untemplated_len`) before the junction-consistency test |
| `ell` | the longest exact stretch at the partner of the junction-consistent tail — the named tail's length |
| `tail_offset` | bases from the partner's first base to the named tail's first base: `0` unless a mismatch (a sample variant, say) splits the tail's agreement with the partner, in which case the longest stretch is named (first on ties) |
| `n_tie` | genes tied for the partner (`partner`): 1, or 2 or more for an A/B name; 0 on a row with no partner (`unplaced`, `short_tail`, `no_seed`) |
| `n_molecules` | independent molecules carrying the junction — what the floor reads |
| `n_footprints` | distinct junction-relative fragment extents among them, each the whole fragment's: its carrying reads' extents widened by each of its other reads that places by k-mers on the junction's arm (the gene's reference up to the named wall, then the tail up to the partner's first base and the partner's reference along the placed diagonal; the tail alone when unplaced). *Change after v0.1.26 (audit 6 RPT-5):* the carrying reads' extents alone, so fixed-length reads of distinct molecules starting within 2 bp counted as one |
| `n_umis` | distinct sequenced UMIs among them (untagged fragments count as themselves); `NA` when no read carries a UMI |
| `n_starts` | distinct gene-side 16-base starts among them (disclosure only) |
| `n_carry_fragments` | member fragments whose own tail agrees with the cluster's (the junction test) |
| `n_member_fragments` | the cluster's member fragments |
| `n_at_wall` | member records that stand for the junction, each re-cut at `gene_wall_pos` with at least 8 bases past it: the records (of the cluster's gene, on the wall's contig and side) whose own one-sided wall lies in the junction's wall span — from `wall_lo`..`wall_hi` to the farthest member one-sided wall on the seed's contig and side, ends included (*change after v0.1.27:* to the modal wall, so one more molecule could remove a call) — so a read that ends inside partner homology, its one-sided wall short of the modal one, is counted, re-cut and junction-tested like the rest. The pileup (`pileup_len`), the junction test (`n_carry_fragments`) and the support read these records. For an `unplaced` row (no two-reference wall) the span runs from the seed wall to that farthest member wall. *Before audit 6 (C6-012): the records at the modal wall only* *Change after v0.1.28 (audit 8 G2-1):* `short_tail` and `no_seed` rows counted `n_at_wall` and `n_molecules` at each member's own wall; they are now counted at the row's wall, as every other row is |
| `pileup_len` | bases of the depth-2 pileup past the wall: it stops at the first base fewer than 2 reads cover, or where two bases tie for the most votes (*change after v0.1.27, audit 7 C7-056:* a tie took the base first in A, C, G, T order) |
| `covered_len` | pileup bases shown by at least 2 carrying molecules whose own base agrees with the pileup's (the tail is cut there when shorter than the pileup). *Change after v0.1.27 (audit 7 C7-053):* agreement was read against the stage-1 tail, so a base the stage-2 pileup wrote differently could count as covered by molecules showing the other base |
| `walked` | `true` when the tail was extended by the k-mer walk over the member fragments' reads, else `false` (always `false` on a `short_tail` or `no_seed` row) |
| `cert_m2` / `cert_m3` | certificate verdict at margin 2 / 3: `pass`, `fail` (another nuclear primary-contig locus within margin-1 edits; chrM is not scanned), `high_copy` (the chosen seeds occur too often to verify; rejected), `short_for_margin`; `NA` when not evaluated |
| `tail` | the named tail: `ell` bases that are the partner's reference from `tail_offset` bases past `partner_pos`, in the tail's direction; on an `unplaced` row, the tail consensus that could not be placed |
| `partner_dist_to_tx` | bases from the partner's first base (`partner_pos`) to the named partner gene's annotated transcript span: `0` inside it; more when no annotated body holds the position and the partner was named by its body padded by 1 kb (the VCF's `KS_NAME_OFF_TX`); `NA` unplaced. *Change after v0.1.27 (audit 7 C7-051):* the padded-body fallback was not disclosed |

**Values on rows without a placed tail.** On an `unplaced` row the partner columns (`partner`,
`partner_chrom`, `partner_pos`, `partner_strand`, `untemplated_len`, `placed_by`, `ell_stage1`,
`ell`, `tail_offset`, `partner_dist_to_tx`) are `NA`, `n_tie` is 0, `wall_lo` and `wall_hi` equal
`gene_wall_pos`, `name_margin`, `thin_margin`, `cert_m2` and `cert_m3` are `NA` (no certificate
ran), and `tail` is the tail consensus; the support columns are measured as on any row. A
`short_tail` or `no_seed` row has the same, and no junction test, pileup or walk ran for it:
`n_starts`, `n_carry_fragments`, `pileup_len` and `covered_len` are 0, not `NA`, and `walked` is
`false`; `n_molecules`, `n_footprints` and `n_umis` are counted over the members' junction reads;
`n_at_wall` is the members re-cut at the row's wall (when none can be, the members at their modal
wall, the wall most of their molecules hold); `tail` is the tail as far as it was walked
(`short_tail`) or empty (`no_seed`). With `--breakend-name-margin 3` only margin 3 is scanned, so
`cert_m2` is `NA` on every row.

The HTML report's views of named and bridged calls (their call cards and read evidence, the
Review tables, the bridge disclosure, the PASS tile's split) are described under HTML report,
"Named and bridged calls in the report".

## VCF (`--vcf-output`)

VCF 4.2 of the candidates that have a genomic position, each with its verdict in `FILTER` — a
projection of the parquet for VCF-speaking consumers, not a second deliverable. Requires
`--reference`. A path ending in `.gz` is written bgzipped with a tabix index (`<path>.tbi`);
any other path, plain text (*change after v0.1.30: plain text only*). Design, orientation rules and worked examples: `VCF_OUTPUT.md` (its "Filtered
records" section for what a non-PASS record is). One `BND` record per breakend: two per
junction the contig filter judged, PASS or rejected (`ID` `J<n>:0`/`:1`, or `J<n>.<b>:0`/`:1` per
boundary of a `complex` or `reciprocal` anatomy, where `n` is the junction's data row in
`--fusion-junction-calls`, counted over every junction whether written or not), four per bridged
fusion (`BR<n>:A0`,`:A1`,`:B0`,`:B1`), two per named call (`--breakend-names`; one call per gene
pair, numbered `NB<n>` as the Named breakends TSV section states: `NB<n>:0` at the gene wall,
`NB<n>:1` at the partner locus; a pair's other `named` rows have no record) and two per placed
named-breakend tail that was not named (`NR<n>`, `n` its data row in
`--fusion-named-breakends-output`: a `short`, `lowsupport` or `cert-fail` row with a partner),
two per opt-in lone breakend (`--vcf-breakends`; `BE<n>:0`/`:1`: a breakends TSV row whose
`verdict` is `PASS` and that chained into no bridge), all sharing their call's `EVENT`.
*Change after
v0.1.25 (audit 6, C6-026):* `J<n>` counted only the junctions written (the PASS ones), so a
junction that was no call ahead of one that was shifted the later IDs off their junction-TSV rows.
A junction's own boundary (gene A's segment then gene B's, where its walls lie)
is written from its walls: `POS` is the junction TSV's `breakpoint_a`/`breakpoint_b` (moved
across microhomology as below) and each record keeps the side its gene's wall says, so the VCF
and the junction TSV give one breakpoint. A segment ends at its last exact `k`-mer seed, and a
variant within `k - 1` bases of the junction used to move `POS` by up to `k` bases (*change after
v0.1.24, audit 6 C6-002*). Other boundaries of a `complex` or `reciprocal` anatomy are placed by
the same wall walk, run by the anatomy on its two segments' diagonals: each end is its segment's
last base its reference spells, and the anatomy's segments end there. Where the walk cannot run
(no wall: a segment's reference spells the contig to within 10 bases of its end) a boundary keeps
its seed-bounded segment ends. *Change after v0.1.26 (audit 6 DEC-7 (c), NF-1, C6-046):* those
boundaries took their seed-bounded segment ends always, so a variant within `k - 1` bases of a
further join moved its `POS` by up to `k` bases and wrote the gene's own bases into `ALT` as
inserted. At a junction boundary with exact microhomology (`HOMLEN` = `h`
bases both sides claim: both walls at the junction's own boundary, both segments elsewhere),
one side keeps the shared bases: the segment read first in the anatomy chain's
reading orientation (the 5' gene of a sense junction; on a sense tie, the segment at the lower
chromosome, then position: *change after v0.1.27, audit 7 C7-047*, a tie kept the stored
orientation), as the report's genome path gives them.
Its record's `POS` is its full extent, the mate's `POS` is its first base past the shared bases,
and both records carry `CIPOS` pointing into them, as named breakends do (docs/VCF_OUTPUT.md).
*Change in v0.1.22:* both records used to sit at their segment's full extent, with no `CIPOS`.
Where a junction's walls cross (bases neither reference spells lie between them: untemplated
bases, or a variant within a few bases of the junction), both records stay at the walls and
carry `CIPOS` spanning those bases, each toward them (*change after v0.1.24, audit 6 C6-005*),
and both `ALT`s carry them as inserted sequence (`tINS[p[` and its mate), on each record's
forward strand. Every boundary the anatomy's wall walk placed carries its crossed-wall stretch the
same way (*change after v0.1.26, audit 6 DEC-7 (c), NF-1:* only the junction's own boundary carried
`CIPOS` for it); the bases between two segments where the walk could not run are inserted with both
positions exact. `ALT` also carries the bases between two segments elsewhere, and the untemplated bases of a
named breakend, a bridge arm or a lone breakend (*change after v0.1.26, audit 6 C6-009:* `ALT` carried none).
**Only `FILTER=PASS` records are calls and reportable; every other record is a candidate the
caller judged, with its reason in `FILTER`. Select `FILTER=PASS`, as for other callers' VCFs.**
A join is written once. A boundary of a `complex`, `reciprocal` or `undetermined` anatomy that
another written junction of the pair IS (the `A::B::A'` contig's reciprocal join, when a contig of
that join alone was also assembled: the same walls on the same sides, `n_contigs_merged`) is written
as that junction's `BND` pair and not again under this one's `EVENT`; the boundaries kept keep their
`J<n>.<b>` index, so such an `EVENT` can lack a `.<b>` (*change after v0.1.24, audit 6 C6-024:* the
join used to be written twice, once per contig). A call's record (`PASS`, or a PASS call's
`junction_span`) gives the shared join only to another call's record written from its anatomy, never
to a rejected junction's, so no `PASS` record moves; a rejected junction's record, written from its
walls alone, is its own join only.
A rejected junction, and a junction whose contig did not decompose, is written from its walls
alone, never as PASS (no `KS_ANATOMY`/`KS_CHAIN`; docs/VCF_OUTPUT.md); only a call's junctions are
decomposed. A rejected junction whose contig places one wall (`wall_na`, or any earlier reason)
is ONE record: a VCF 4.2 single breakend from that wall (`ID`
`J<n>:0` from `breakpoint_a`, `J<n>:1` from `breakpoint_b`; `ALT` `t.` when that gene keeps its
left, `.t` its right; no `MATEID`, the partner's position unresolved; its own reason in `FILTER`;
`KS_RESCUE_WOULD_PASS` when the junction TSV's `rescue_would_pass` is `1`), so every judged
junction with a wall has a record and the VCF carries the would-have-been-rescued set. A junction
with neither wall has no coordinate and is not written. The VCF is therefore not a complete
account of what was assessed: besides such junctions it holds no record for a gene pair with no
assembled junction, a bridge proposal that did not chain, a breakend that chained into no bridge
(other than the `PASS` ones `--vcf-breakends` adds), an `unplaced` named-breakend tail, a `named`
row that is not its pair's call, or a `short_tail` or `no_seed` row. The calls parquet/TSV and
the breakends and named breakends TSVs are the complete record, as the header's
`##kintsugi_vcf_scope=` line says. `QUAL` is `.`. `FILTER` is `PASS` on exactly the
records the calls are made of — the same records, byte for byte, the VCF carried before it
carried rejected ones — and otherwise the ONE reason the junction TSV (`junction_filter`, then
`junction_spanning` for a junction that cleared it and failed `junction_pass`, then
`undecomposed`; `junction_span` on a PASS call's representative junction) or the named-breakend
TSV (`verdict`) reports; both records of a pair carry the same value. `bcftools view -f PASS` is
the calls-only VCF (*change after v0.1.25, audit 6, C6-026:* rejected candidates were not
written). `--vcf-pass-only` writes only the calls' records — the PASS records and any
`junction_span` one — each the same bytes as in the full VCF, with `J<n>` still the TSV row
(so IDs may have gaps), and declares only the `FILTER` values it can hold (`junction_span`, when it can fire) and
no measurement key: v0.1.25's VCF apart from header text and the C6-026 renumbering. The header
carries `##contig` lines from the reference index, one
`##kintsugi_<key>` line per provenance key (`##kintsugi_version`, `##kintsugi_kmer_size`, …) and
one `##kintsugi_vcf_scope=` line (not a provenance key) saying that only `FILTER=PASS` records
are calls and reportable, every other record a judged candidate with its reason in `FILTER`,
which candidates are records (with `--vcf-pass-only`, the calls' records only), and that the
calls parquet/TSV is the complete record; when the
breakend pass ran, one `##kintsugi_bridged=` line (not a provenance key either) says in one
sentence what a bridged record (`KS_TYPE=bridge_arm`) asserts: two read-supported breakends plus
a reference-based inference of the segment between their placements, within the run's
`--bridge-max-span` and the facing test. Guarded by
`tests/outputs_doc.rs`: the three tables below must list exactly the IDs the writer can
declare, in order, and the FILTER table exactly the meanings the writer's `##FILTER` lines are
built from.

`INFO`:

| key | Number | Type | meaning |
|---|---|---|---|
| `SVTYPE` | 1 | String | always `BND` |
| `MATEID` | 1 | String | ID of the mate breakend |
| `EVENT` | 1 | String | the call's ID — groups the records of one junction (2 per boundary written, so 2 for a `simple` anatomy; 1 for a one-wall junction's single breakend), bridge (4), named call or unnamed placed tail (2: `NB<n>`, `NR<n>`) or lone breakend (2) |
| `KS_TYPE` | 1 | String | `junction` / `bridge_arm` / `breakend` / `named_breakend` |
| `KS_GENES` | 1 | String | `GENE_A::GENE_B` in CANONICAL (ascending gene-index) order — an identity key, not an orientation claim; orientation is `KS_CHAIN` and the brackets |
| `KS_GENE` | 1 | String | the gene at THIS record's `POS`: the panel gene, or, on a junction record whose end the contig anatomy attributes to another annotated gene (`--gene-annotation`), that host gene (`VF`/`AF` `.` there); `.` on a foreign end |
| `KS_ISOFORM` | 1 | Integer | as the junction TSV |
| `KS_N_ISOFORMS` | 1 | Integer | as the junction TSV |
| `KS_NSPAN` | 1 | Integer | independent molecules spanning this junction: the representative contig's `independent()` — duplicate- and UMI-collapsed, plus second-pass recruits, the count the support floor judged; an arm's `n_molecules` on a bridge; a named breakend's carrying molecules |
| `KS_NSPAN_RAW` | 1 | Integer | junction records: spanning fragment names over the junction's merged contigs before duplicate/UMI collapsing (the junction TSV's `n_spanning`; disclosed: `--min-junction-spanning-molecules` reads independent molecules, `KS_NSPAN`, since audit 7 C7-004) |
| `KS_SUPPORT` | 1 | Integer | the pair's `supporting_fragments` |
| `KS_PANEL_UNIQUE` | . | String | junction records: the gene(s) of this junction identified by panel-unique k-mers only (the junction TSV's `panel_unique_arm`): the gene is certain, its locus is not (the wall is the annotated copy's coordinate). Absent when every arm carries a genome-unique k-mer |
| `KS_ANATOMY` | 1 | String | `simple` / `complex` / `reciprocal` / `undetermined`, the junction TSV's `anatomy`; `complex` = one or more reasons in `KS_ANATOMY_REASONS` |
| `KS_ANATOMY_REASONS` | . | String | the anatomy's complexity reasons, comma-separated: on a `complex` record, why it is complex (the triggers are listed under the junction TSV's `anatomy`); a `reciprocal` or `undetermined` record carries the reasons its linking check read (`segments:3` and the linking evidence, `linking_fragments:<n>`) beside its own verdict, so a listed reason does not by itself make the record `complex` (VCF_OUTPUT.md states each reason); absent when there is none (*added after v0.1.26, DEC-7*) |
| `KS_CHAIN` | . | String | `anatomy_chain`; on a `reciprocal` anatomy, this BND pair's own junction's chain |
| `KS_CONTIG` | 1 | String | the representative junction contig sequence |
| `KS_VAF` | 1 | Float | combined junction VAF (raw), from the VAF pass, measured at THIS junction's own breakpoints (each passing junction its own; *change after v0.1.25, audit 6 C6-023:* every junction of a call carried the call's one VAF); only with `--fusion-vaf-output` (see below), absent on a junction whose breakpoints did not converge, on every rejected junction record (VAF is written on a call's records only, even where the VAF pass measured the junction), and over an unindexed `--bam` (the VAF pass measures nothing; only the `VF`/`AF` sample values are written, as `.`) |
| `KS_VAF_CI` | 2 | Float | its 95% interval |
| `KS_SPAN_OWN` | 1 | Integer | fragments (read names) spanning the representative contig's junction, copies not collapsed, the contig's own measured population (`.` is `nojunction`). The keys from here to `KS_RECRUITS` are the representative contig's measurements the contig verdict read (`ContigMetrics::for_contig`), on rejected junction records only (each placed from its walls, `POS` the junction TSV's `breakpoint_a`/`breakpoint_b`), so a reviewer sees how close a rejected junction came to each gate; a call's record (PASS, or `junction_span` written from its anatomy) is unchanged and carries none; not declared with `--vcf-pass-only`; `.` when unmeasured. *Change after v0.1.25 (audit 6, C6-026)* |
| `KS_MM_RATE` | 1 | Float | read-vs-contig mismatch rate, 6 decimals (what `--max-contig-mm-rate` reads) |
| `KS_DUP_RATIO` | 1 | Float | the duplicate ratio, 6 decimals (what `--max-contig-dup-ratio` reads; off by default since v0.1.29, audit 7 C7-104) |
| `KS_ARM_RUN` | 1 | Integer | the weaker arm's longest consecutive k-mer run, each arm at the better of indexed and reference-window (what `--min-arm-kmer-run` reads) |
| `KS_STARTS` | 1 | Integer | distinct organic (pass-1, not recruited) start positions among the spanning molecules (what `--min-distinct-starts` reads) |
| `KS_ONE_LOCUS` | 1 | String | `yes` when the contig is one locus, not a junction (what `nobreakpoint` reads; the contigs FASTA's `one_locus`): a gene's reference spells it from its run to the contig's end, or, read against both genes' references, explains it across the junction at least as well as the junction does; `no` when the junction explains it strictly better and neither gene's reference runs to the end; `.` when it cannot be read |
| `KS_COHERENT` | 1 | Integer | coherent A→B fragments (what `--min-coherent-fragments` reads) |
| `KS_RECRUITS` | 1 | Integer | second-pass recruits, counted into `KS_NSPAN` |
| `KS_RESCUE_WOULD_PASS` | 0 | Flag | on a `wall_na` junction's single breakend only: the junction TSV's `rescue_would_pass` is `1` (the weaker arm cleared `--min-arm-kmer-run` only through the reference-window rescue: a junction v0.1.26 passed). Listed for review, never a call; not declared with `--vcf-pass-only` |
| `KS_BRIDGE_SPAN` | 1 | Integer | bracketed segment length (the breakends TSV's signed `bridge_span`: 0 when the arms abut, negative when they cross), bridge arms only. The segment is inferred from the reference between the two placements, not read-spanned (`##kintsugi_bridged`) |
| `KS_PLACEMENT` | 1 | String | `kmer` / `partner-seq`, bridge arms and lone breakends |
| `KS_UNTEMPLATED` | 1 | Integer | bridge arms and lone breakends placed by `kmer`: bases between the gene wall and the foreign end that the foreign locus does not spell (the breakends TSV's `untemplated_len`), on both records of the arm's pair; absent when not measured (`partner-seq`, or a k-mer-anchored boundary). The foreign end's `POS` is the segment's own first base past them |
| `KS_NAME_MARGIN` | 1 | Integer | named breakends: the genome-wide edit margin the tail holds (2, or 3 meaning at least 3); `.` on an `NR<n>` record whose tail holds no certified margin (every `short` and `lowsupport` one) |
| `KS_NAME_THIN` | 0 | Flag | named breakends: the name holds at margin 2 but not at 3 |
| `KS_NAME_LEN` | 1 | Integer | named breakends: bases of the tail matching the partner locus exactly |
| `KS_NAME_OFF_TX` | 1 | Integer | named breakends: the partner's first base lies this many bases outside the named partner gene's annotated transcript span (no annotated body holds it, so the partner was named by its body padded by 1 kb); absent when inside (the named TSV's `partner_dist_to_tx`; audit 7 C7-051) |
| `CIPOS` | 2 | Integer | junctions and named breakends: the interval of equally likely positions of this end, as offsets from `POS` (`-h,0` or `0,h` for `h` bases of exact microhomology: on a named breakend `wall_hi - wall_lo`, the contiguous run of equally likely walls next to `POS` (an equally likely wall cut off from it by a less likely one is not covered, audit 7 C7-020), on a junction the boundary's `HOMLEN`; on a junction whose walls cross, `0,g` or `-g,0` for the `g` contig bases neither reference spells, toward them, with no `HOMLEN`: docs/VCF_OUTPUT.md); on a bridge arm's or lone breakend's foreign end, `0,u` or `-u,0` for `u` bases next to the segment's first base where the molecules agreed on no base and none voted the reference's: the break is at `POS` or up to `u` bases further along the segment (audit 8 G1-1); absent when the position is exact |
| `HOMLEN` | . | Integer | junctions: the bases both sides claim at this boundary (exact microhomology: both walls at the junction's own boundary, both segments elsewhere; the junction TSV's `homology_len`); absent when there are none |
| `HOMSEQ` | . | String | junctions: those bases, on the forward strand at this record's `POS` |
| `KS_PLACEMENT_AMBIGUOUS` | 0 | Flag | junctions: the anatomy segment at this end matches several places in its gene's window equally well (a repeat) and neither the junction's walls nor the gene's transcript tell them apart; its coordinates are one copy, kept by coordinate (`anatomy_detail`'s `[placement_ambiguous:<GENE>:<n>]`). Ties are broken toward the copy containing, else nearest, a junction wall, then a copy inside the transcript (audit 6, C6-003) |
| `KS_NAME_UNTEMPLATED` | 1 | Integer | named breakends: untemplated bases between the gene wall and the partner's first base (`untemplated_len`) |
| `KS_NAME_FUSION` | 1 | String | named breakends: the fusion in `5'::3'` order (the calls' `named_orientation`); absent when `KS_NAME_ORDER` is not `5to3`. `KS_GENES` stays canonical, as on every record type |
| `KS_NAME_ORDER` | 1 | String | named breakends: `5to3`, `antisense` or `strand_unknown` (the calls' `named_orientation_reason`) |
| `KS_NAME_JUNCTION` | 1 | String | named breakends: the `EVENT` (`J<n>`) of the pair junction this named breakend IS (the calls' same-junction rule, `orientation_conflict`): one DNA junction written twice, one call (the calls TSV merges them into one row), not two fusions. Absent when the named breakend is no junction a call is written through (a `PASS` or `junction_span` junction record; a rejected junction record is never linked) |
| `KS_NAME_CONFLICT` | 0 | Flag | named breakends: the calls' `orientation_conflict` = yes. It IS one of the pair path's PASS junctions and `KS_NAME_FUSION` names a different 5' partner from the one that junction's own contig reads; the call keeps the pair path's order |

`FORMAT` (one sample column, named by `sample_id`; no `GT` — a somatic structural caller
has no genotype to report):

| key | Number | meaning |
|---|---|---|
| `VF` | R | `ref,alt` fragments at THIS breakend's side, from the VAF pass at this junction's own breakpoints; only with `--fusion-vaf-output` (`.` then over an unindexed `--bam`, on a junction the VAF pass did not measure (no VAF TSV row), on rejected junction records, on an end whose gene is neither of the pair's, and on bridge-arm, named-breakend and lone-breakend records) |
| `AF` | A | this side's raw VAF (likewise) |
| `MOL` | 1 | `KS_NSPAN` again, per sample |

VAF is research-only; computed and written only with `--fusion-vaf-output`. Without it the VAF
pass does not run: the VCF has no `KS_VAF`/`KS_VAF_CI` values, no `VF`/`AF` (`FORMAT` is `MOL`
alone) and none of their `##INFO`/`##FORMAT` lines, and the calls TSV's `vaf`/`vaf_ci_lo`/
`vaf_ci_hi` are NA. Every other field, header line and column is the same either way.

*Change in v0.1.22:* v0.1.21 ran the VAF pass for `--vcf-output` alone, so a run with
`--tsv-output --vcf-output` and no `--fusion-vaf-output` had VAF in the VCF and in the calls
TSV's `vaf`/`vaf_ci_lo`/`vaf_ci_hi`. Those calls-TSV columns are NA again in that mode, as in
v0.1.20, and that VCF now omits the VAF fields and their definitions. Runs with
`--fusion-vaf-output` are unchanged.

`FILTER` vocabulary — every value other than `PASS` the writer can put in `FILTER`, in the order
the contig verdict checks its reasons, then the three a junction that cleared it can still carry,
then the named-breakend TSV's `verdict`s for a placed tail that was not named. A file declares the
ones that can fire under its run's parameters (a gate switched off is not declared, nor one
that cannot fire: the duplicate-ratio gate at a ceiling of 1 or more, a ratio being below 1, and
the spanning gate, `junction_span` / `junction_spanning`, at or below `--min-contig-molecules`,
whose molecules it reads; *change after v0.1.28*: those two were declared whenever the spanning
gate was on), each
`Description` this meaning with the threshold in force appended, e.g.
`Fewer independent molecules span the junction (KS_NSPAN) than --min-contig-molecules; in force:
--min-contig-molecules 3`. A `--vcf-pass-only` file declares only `junction_span` (when it can
fire). *Change after v0.1.25 (audit 6, C6-026, C6-032):* every verdict was
declared, with breakend verdicts and `nocontig` the writer never writes, and `nobreakpoint` still
described the alignment rule the alignment-free changes replaced (`one_locus`):

| id | meaning |
|---|---|
| `nojunction` | the representative contig has no measured spanning population (`KS_SPAN_OWN` is .), so there is no junction for the contig filter to judge |
| `shortarm` | the weaker arm's longest run of consecutive k-mers, indexed or reference-confirmed (`KS_ARM_RUN`), is under `--min-arm-kmer-run` |
| `nobreakpoint` | one locus, not a junction (`KS_ONE_LOCUS` is yes; the contigs FASTA's `one_locus`): a gene's reference spells the contig from its run to the contig's end, or, read against both genes' references, explains it across the junction at least as well as the junction does, where at a real junction both genes' references stop (`--require-breakpoint`) |
| `lowfrag` | fewer independent molecules span the junction (`KS_NSPAN`) than `--min-contig-molecules` |
| `mismatch` | the read-vs-contig mismatch rate (`KS_MM_RATE`) is above `--max-contig-mm-rate` |
| `highdup` | the duplicate ratio (`KS_DUP_RATIO`) is above `--max-contig-dup-ratio` |
| `samestart` | fewer distinct start positions among the spanning molecules (`KS_STARTS`) than `--min-distinct-starts` |
| `lowcoherence` | fewer coherent A->B fragments (`KS_COHERENT`) than `--min-coherent-fragments` |
| `wall_na` | the contig cleared every other gate, but its own sequence does not place both walls (the junction TSV's `breakpoint_a` or `breakpoint_b` is NA): a gene's run is not placed by genome-unique k-mers (the shortarm rescue's reference-window placement is never read for a wall), or its reference stops within a few bases of the contig's end with too few bases past it for a wall |
| `junction_span` | the call passed, but none of its junctions passes the junction gate (its own verdict PASS and at least `--min-junction-spanning-molecules` independent molecules on its representative contig, `KS_NSPAN`, second-pass recruits included; possible only when that floor is set above `--min-contig-molecules`): the call's representative junction, written so the call is not missing from the VCF |
| `junction_spanning` | the junction clears the contig verdict, but its representative contig has fewer independent molecules (`KS_NSPAN`) than `--min-junction-spanning-molecules` (possible only when that floor is set above `--min-contig-molecules`; at the defaults, both 3, every junction whose own verdict is PASS clears the gate): the junction TSV's `junction_filter` is PASS and `junction_pass` false |
| `undecomposed` | the junction clears every gate, but its contig did not decompose against the reference, and a call record is written from its anatomy: this one is placed from its walls, the junction TSV's `breakpoint_a`/`breakpoint_b` (no `KS_ANATOMY`) |
| `short` | named-breakend tail: it matches the partner locus exactly (`KS_NAME_LEN`) for fewer bases than naming requires |
| `lowsupport` | named-breakend tail: fewer independent molecules carry it (`KS_NSPAN`) than `--breakend-name-min-molecules` |
| `cert-fail` | named-breakend tail: it is not certified unique genome-wide at `--breakend-name-margin` (another nuclear primary-contig locus is fewer than that many edits from it, or its seeds occur too often to verify; a tail too short for the margin is short) |
| `lone_breakend` | lone breakend (`--vcf-breakends`): placed, at or above `--breakend-min-molecules` independent molecules, with a consensus wall, not local, not inside a panel gene and not capped, but chained to no partner; a structural verdict, not a call: normal samples carry such breakends too |

## QC JSON (`--fusion-qc-output`)

One JSON object per run: what the run measured about the sample, never a setting (settings
are in provenance), except the two read-policy flags `keep_duplicate_flagged` and
`allow_duplicate_primary_records`, repeated here for the reader beside the counts they explain,
and `run_resources`'s `threads`, the `--threads` setting as resolved. Descriptive only; nothing
here filters a call. The HTML report's Sample QC
panel draws on the same object. Every field but one is determined by the input and the
settings: the last, `run_resources`, records what the run cost and varies between reruns of one
input, so a comparison of two runs' QC JSON sets that object aside (*change after v0.1.28*).

| field | meaning |
|---|---|
| `sample_id` | the run's sample (`--sample-id`, else the BAM header's one `@RG SM`), on a run with no candidates too |
| `n_calls` | pair-path candidates (gene pairs the k-mer scan scored, any verdict; bridged and named calls are not counted) |
| `n_chimera_calls` | those the contig filter did not admit: the chimeric background |
| `n_pass_calls` | those it admitted |
| `total_fusion_fragments` | `supporting_fragments` summed over every candidate |
| `chimeric_fragments` | the same over the background candidates |
| `chimeric_fragment_fraction` | `chimeric_fragments / total_fusion_fragments`; null with no reads |
| `interchromosomal_fraction` | the share of background candidates whose genes lie on different chromosomes; null with none |
| `max_partners_gene` | the gene with the most distinct background partners (null with none) |
| `max_partners` | that gene's partner count |
| `n_hub_genes` | genes with at least 10 distinct background partners |
| `median_chimera_enrichment` | median `fragment_ratio` (Background TSV) over the background candidates; about 1 by construction; null when the model is not fitted |
| `p95_chimera_enrichment` | its 95th percentile (likewise) |
| `model` | the background model behind the Background TSV (`--fusion-background-output`): a least-squares fit of log10(count) on log10(len_a·len_b), so its line is a typical (geometric-mean) count, not an expected one; how much it explains is `r_squared`, which can be low. Diagnostic: no verdict reads it. Fields: `fit`, `intercept`, `slope`, `n_points`, `r_squared`, `residual_log10_rmse` (reads), and the same fit in molecules (`mol_fit`, `mol_intercept`, `mol_slope`, `mol_n_points`, `mol_r_squared`) |
| `breakend_name_short_tails_below_k` | named-breakend tails shorter than one k-mer (each a `short_tail` row in the Named breakends TSV); null when naming did not run |
| `breakend_name_short_tails_below_floor` | named-breakend tails of one k-mer up to one base short of `breakend_name_placement_floor` (likewise) |
| `breakend_name_placed_local_or_own` | placed named-breakend tails rejected before a row: the partner's first base within 2 kb of the gene wall, or inside the gene's own padded body (a local event); no row, no VCF record; `null` when naming did not run (audit 7 C7-050) |
| `breakend_name_placed_not_panel` | placed named-breakend tails whose partner's first base lies in no panel gene's padded body; no row, no VCF record; `null` when naming did not run |
| `panel_genes` | `gene`, `chrom`, `tx_start`, `tx_end`, `body_len` for every gene in a candidate (empty for an index without transcript coordinates) |
| `umi_source` | where the run's molecule tags came from, over every calling record pass 1 read: `source` (`RX`, `read_name` — a sequenced `BASES+BASES` UMI as the read name's last field, used only where a record has no `RX` —, `RX+read_name`, or `none`), the record counts `n_records_rx`, `n_records_read_name`, `n_records_none` (they sum to the calling records), `n_records_rx_empty` (records whose `RX` is present but empty, each also counted under `n_records_read_name` or `n_records_none`, as it falls back; always written, 0 included), and `read_name_barcode`: the read-name value ignored as a sample barcode (20 or more records, ONE raw value — the two strand orders of a duplex UMI are two values, so real UMIs never trip it), else `null`; and `rx_constant`, written only when every `RX`-carrying record holds one raw `RX` value (the same rule: 20 or more records, one value) and it is not empty: that value. An empty `RX` is no tag to any counter: such a record takes its read-name UMI when the name carries one, as an untagged record does, and otherwise counts by footprint; it is never disclosed as a constant. *Change after v0.1.26 (audit 7 D2-5):* an empty `RX` counted as an `RX` record (`source` read `RX`) and blocked the read-name fallback, so its records counted by footprint even when their names carried UMIs. `rx_constant` is disclosure only, with a warning in the log: the tag is not ignored and still counts molecules, so every molecule count is at most one per tag (a placeholder `RX` understates support on every call). Absent when `RX` varies or is too rare to tell. Decided once, by pass 1, for every molecule counter (pair path, second pass, breakends, naming). This decides where a record's tag comes from; how each counter compares the tags it takes is the counter's own rule: exactly (`n_umis`, the flood cap's `n_recruit_raw`, the breakend and named `n_molecules`), or within one base in total (`n_span_dedup`, `n_recruited` and the recruit recount), docs/GLOSSARY.md, "Tag (UMI) and normalised UMI". Input without `RX` is never refused |
| `n_duplicate_flagged_skipped` | records the run's input filter skipped for the duplicate flag (SAM 0x400) alone: primary, not QC-fail, and a calling read but for the flag (a duplicate-flagged secondary or supplementary record is skipped as the aligner's copy and not counted here). Counted by pass 1, which reads every record, so it costs no extra pass. By default upstream duplicate marking is honoured, and that marking is derived from aligned positions: this count is how much of the input it removed. On UMI-consensus input that was not duplicate-marked it is 0, and the calls then do not depend on alignment. When it is not 0 and the input carries UMIs the log warns that UMI-consensus input must not be duplicate-marked and names `--keep-duplicate-flagged`; on input without UMIs it is only logged, as skipping marked copies is then the point. Whether the input carries UMIs is asked of every record pass 1 read, these skipped records included (their tags are tallied in the same pass and merged with the calling records' census for this question only, the read-name barcode rule applying over the union), so the warning fires even when every UMI-tagged record is flagged and `umi_source` (calling records only, what every molecule counter reads) says `none`. 0 with `--keep-duplicate-flagged`, which skips none. Always written, 0 included (absent: the input was not scanned) |
| `n_duplicate_flagged_kept` | the same records under `--keep-duplicate-flagged`: admitted as calling reads only because the flag keeps duplicate-flagged records (primary, not QC-fail, the duplicate flag their only skip reason). So the QC JSON says what the flag did when it is on: with the flag, what `n_duplicate_flagged_skipped` would have been without it. 0 without the flag. Always written, 0 included (absent: the input was not scanned) |
| `keep_duplicate_flagged` | `true` when the run was given `--keep-duplicate-flagged`: duplicate-flagged records were calling reads, and copies of one molecule were grouped by Kintsugi's own molecule identity (UMI tag and contig-space footprint) instead. The VAF pass is the exception: it skips duplicate-flagged records either way, as it counts fragments by read name and has no molecule identity. Not the default configuration. Also in provenance. Always written |
| `n_duplicate_primary_records` | primary records (neither secondary 0x100 nor supplementary 0x800) beyond the first under one read name and mate, among the records the run collected: pass 1's gene-assigned calling records and every calling record of a candidate fragment (no whole-BAM name check). Two primary read-1 records under one name count 1. The SAM specification allows one primary record per read, so by default such a collision stops the run with an error naming the read and the mate; this counts what `--allow-duplicate-primary-records` merged (reads sharing a name and mate become one fragment, so support is undercounted), with a warning in the log. 0 without the flag (a run that would count one stops instead). Always written, 0 included. *Change after v0.1.26 (audit 6 C6-047):* such records were merged silently |
| `allow_duplicate_primary_records` | `true` when the run was given `--allow-duplicate-primary-records`: several primary records of one read were merged instead of refused. Not the default configuration. Also in provenance. Always written |
| `n_hard_clipped_records` | calling records whose CIGAR hard-clips bases (`H`): an aligner removed those bases from `SEQ`, so junction bases among them were never scanned and a fusion they carried can be missed (a warning is logged when it is above 0). Always written, 0 included. Standard aligners hard-clip supplementary records only, which are not calling records. `kintsugi genotype` writes the same count as `# hard_clipped:` in its TSV header and, when it is above 0, qualifies every `not_detected` verdict with a warning (audit 7 C7-097) |
| `library_fragment_length` | the library's fragment length the `A::B::A'` linking check weighs (`anatomy`): `n_fragments` measured (both mates placed by k-mers on one junction contig of their pair, on opposite strands, read-through clipped; their contig-space extent) and their `median` (`null` when none). Contig space censors long fragments, so it errs short |
| `n_pass_calls_without_vcf_record` | gene-pair PASS calls the VCF holds no call record for: none of the junctions the call is written through decomposed against the reference (its junctions that pass the spanning gate; for a call none of whose junctions passes it, each junction eligible to represent it, tried strongest first, the first that decomposes becoming its representative), so each of those junctions with both walls is written only as a judged candidate from its walls (not with `--vcf-pass-only`), its reason in `FILTER`: `undecomposed` for one that passes the spanning gate, `junction_span` for the representative of a call none of whose junctions passes it; one whose contig neither decomposed nor has both walls is not written. The call's other junctions are written as any judged candidate is (`junction_spanning` for one that clears its contig verdict but not the spanning gate). Such a call is PASS in the calls parquet/TSV and missing from the VCF's PASS set; the log warns on it, and the VCF's scope line says so. Counted whether or not `--vcf-output` is given (with `--reference`); written only when not 0 |
| `n_interval_moved_by_extension` | junction contigs whose walls or junction interval the second pass's recruit extension would have moved (the junction TSV's and contigs FASTA's `interval_moved_by_extension`): their verdict and breakpoints read the contig as assembled. Also logged with the second pass (`n_interval_moved_by_extension`, beside `n_one_locus_changed_by_extension`: contigs whose one-locus reading extension would have changed); written whenever the second pass ran, 0 included (absent: the second pass did not run) |
| `splits_lost_junction` | repool splits refused because neither side rebuilt a junction contig: the original contig was kept, so repooling never removes a pair's junction (*change after v0.1.26, audit A13:* the original was always discarded, and the pair could fall to `nocontig`). Also on the log's repool line, with a warning when not 0; written whenever repooling ran, 0 included (absent: repooling was off) |
| `splits_other_junction_only` | repool splits allowed (some side rebuilt a junction contig) whose sides rebuilt only junctions other than the original contig's: no rebuilt junction contig carries any of its junction-spanning k-mers (the windows holding both bases either side of its `junction_offset`). The split replaces the original junction with a different one, which is what breaking a chimera pile into its own junctions does; it is disclosed, not refused. Also on the log's repool line, with a warning when not 0; written whenever repooling ran, 0 included (absent: repooling was off) |
| `n_junctions_wall_na` | junction TSV rows whose own verdict is `wall_na` (`junction_filter`): junctions that clear every other gate but whose contig's own sequence does not place both walls. Those whose missing wall only recruit extension would place carry `interval_moved_by_extension=1` on the row. Each would otherwise pass (the guard is the contig verdict's last check), so this is what the guard costs the run. Written whenever walls are read (`--reference` with a strand-annotated fusion index), 0 included; absent otherwise, where the guard cannot fire |
| `n_junctions_rescue_would_pass` | of those, the junctions whose weaker arm cleared `shortarm` only through the reference-window rescue (the junction TSV's `rescue_would_pass`): v0.1.26 passed them (audit 7, D4-1). Written as `n_junctions_wall_na` |
| `n_junctions_member_would_pass` | junction TSV rows with `member_would_pass` 1: the representative fails while another complete member of the junction passes (audit 7 fix review F2-3). Written as `n_junctions_wall_na` |
| `n_breakend_error_merges` | breakend straddle-clusters at one gene wall merged only because their straddles' overlap was allowed one mismatched base: a read whose sequencing error near the junction split it off its siblings, joined back (audit 7 C7-014). Written when breakend detection ran |
| `census` | what the input held, as measured numbers, with no verdict (*change after v0.1.30*; whoever runs Kintsugi applies their own thresholds). Always written. `records`: every record pass 1 read. `calling_reads`: those that are calling reads under the run's read policy. `not_calling`: the rest, each record under the first reason it matches, in the order `aligner_copy` (secondary 0x100 or supplementary 0x800), `qc_fail` (0x200), `duplicate` (0x400, skipped by default; 0 with `--keep-duplicate-flagged`), so `calling_reads` and the three sum to `records`; `duplicate` equals `n_duplicate_flagged_skipped`. `on_target_reads`: calling reads the index assigned to a panel gene (pass 1's k-mer rule, never alignment). `source_fragments`: primary R1-or-unpaired records, duplicates and QC-fail included (the sequencing census); `source_raw_fragments`: the same weighted by family size (`XV`, else `AD`+`BD`, else 1). `modal_read_length`: the most common calling-read length in bases, ties to the shorter; null with no calling reads. `umi_family_size`: over the source fragments, `mean` (`source_raw_fragments / source_fragments`), `median` (the lower middle value) and `n_singletons` (family size 1; every fragment on input without family tags); `mean` and `median` null with no fragments. `duplicate_flags_on_consensus`: true when duplicate-flagged records were skipped and the input carries UMIs, the case the log warns about: UMI-consensus input that was duplicate-marked loses molecules to calling |
| `gene_coverage` | one object per gene in the fusion index, in index order, zeros included, so a gene with no coverage reads 0 rather than being absent (*change after v0.1.30*). Always written. `gene`; `on_target_reads`: calling reads pass 1 assigned to the gene, each read under its winning gene only (the gene with the most of its index k-mers); `on_target_fragments`: distinct read names with at least one read assigned to the gene, so a fragment whose mates land on two genes counts for both; `on_target_raw_fragments`: those fragments weighted by family size (the largest over the fragment's assigned reads), each read's family size **capped at 65,535**: a larger family (only a malformed `XV` or `AD`/`BD` tag makes one; real consensus families are tens to hundreds of reads) is weighted as 65,535, so the count is a lower bound when it binds. The cap keeps pass 1's per-read record at its size, which sets the run's peak memory (*change after v0.1.32:* uncapped, the field padded every gene-assigned read's record by 8 bytes, gigabytes of peak memory on a deep library). The census's `source_raw_fragments` and `umi_family_size` are not capped. No alignment is read. These count reads and fragments, not molecules: Kintsugi's molecule is a tag plus a contig-space footprint, pass 1 has no contig, and a tag alone is shared by many of a gene's molecules. On UMI-consensus input a fragment is one molecule; on non-consensus input that was not duplicate-marked, fragments overcount molecules (`umi_source` and `n_duplicate_flagged_skipped` say which case a run is). The counts are gene-wide, not depth at a breakpoint: sequence the index holds no k-mers for (some repeats, for example) contributes nothing |
| `run_resources` | what the run cost, measured once when this file is written, and the only field that varies between reruns of one input: `peak_rss_mb` (the process's peak resident memory so far in MiB, from `/proc/self/status` `VmHWM`; `null` where the OS gives no reading; the report and VCF written after it can raise the peak the run logs at exit a little), `threads` (`--threads` as resolved, 0 replaced by the logical CPUs), `wall_s` (whole seconds since the run started). Always written, last. For sizing a WDL's `memory_gb` from the sample itself (*change after v0.1.28*) |

*Change in v0.1.22:* the two short-tail counts moved here from provenance, where v0.1.21 wrote
them. Provenance holds settings and inputs only, so two samples run with the same settings
differ there only in the inputs that name them and in what their input headers say (Provenance,
below, lists those keys).

## Provenance (`<stem>.provenance.json` + parquet `kintsugi.*` metadata)

A sidecar of the calls parquet: `--output` with its `.parquet` ending replaced (`calls.parquet` gives
`calls.provenance.json`; "How output files are named", above). The fusions WDL delivers it as `fusions_provenance`
(`<stem>.fusions.provenance.json`), on every run (*change after v0.1.30:* the workflow did not deliver it).

Written on every run; the same record in both places (parquet keys carry a
`kintsugi.` prefix). All values are strings; parameters are RESOLVED values, not
as-typed. No timestamps by design — outputs are pure functions of inputs and
parameters. Settings and inputs only, never a per-sample result: two samples run with the
same settings and artifacts differ only in `input_bam` / `input_fastq`, the sample keys
(`sample_id`, `sample_id_source`, `bam_sample_names`) and, when their headers differ, the keys
read from the header and the checks that compare it (`bam_assembly`, `bam_content`,
`assembly_check`, `content_check`, `content_digest`). It is written
on a run with no calls too, so a negative result names its sample in the parquet itself.

Keys: `kintsugi_version`, `kintsugi_commit` (the git commit the binary was built from, as in
`kintsugi --version`), `kintsugi_dirty` (`yes` when tracked files had uncommitted changes at
build time, `no`, or `unknown`; both read `unknown` for a build without a `.git` unless the
builder set them), `kmer_size`, `min_kmer_hits`, `min_supporting_fragments`,
`max_kmer_copies`, `min_coherent_fragments`, `min_anchor_kmers`, `emit_unique_anchor`
(whether the calls' unique-anchor count is filled), `min_junction_spanning_molecules`, `junction_straddle_max_insert`, `min_contig_molecules`, `max_contig_mm_rate`,
`min_arm_kmer_run`, `anatomy_pad`, `require_breakpoint`, `min_distinct_starts`, `max_contig_dup_ratio`,
`junction_boundaries`, `seed_novel_first`, `fusion_repool_flips`,
`fusion_repool_mismatches`, `marker_metrics`, `marker_support`, `second_pass`
(the EFFECTIVE state), `second_pass_min_block`, `second_pass_min_crossing_windows`,
`second_pass_max_recruit_molecules`,
`second_pass_min_recruit_molecules`, `breakends` (the EFFECTIVE state),
`breakend_min_molecules` (resolved: the --min-contig-molecules value when unset),
`breakend_min_straddle_block`, `breakend_max_per_gene`, `breakend_placement`, `bridge_max_span`,
`bridge_min_arm_molecules`, `bridge_min_verified_arm_molecules`,
`breakend_names`, `breakend_name_margin`, `breakend_name_min_molecules`,
`breakend_name_placement_floor` (the shortest tail a placement can hold: k + 3 - 1 bases;
none when naming did not run), `vcf_breakends`
(whether the VCF carries lone breakends), `vcf_pass_only` (whether the VCF holds only the calls'
records, `--vcf-pass-only`, or every judged candidate), `keep_duplicate_flagged` (whether
duplicate-flagged records were calling reads, `--keep-duplicate-flagged`; off is the default
configuration), `allow_duplicate_primary_records` (whether several primary records of one read
were merged rather than refused, `--allow-duplicate-primary-records`; off is the default
configuration), `skip_version_check`, `threads`, `input_index`,
`input_reference`, `input_reference_kmers`, `input_reference_positions`, `input_gene_annotation`
(the `--gene-annotation` path that names anatomy segments, or `none`), `input_cytobands` (the
`--cytobands` table the report's genome path draws bands from, or `none`), `input_mane_summary`
(the `--mane-summary` file whose MANE Select transcripts the report's gene models use, or `none`),
`require_artifact_fingerprints`, and, per
artifact, `index_builder_version`, `index_builder_commit`, `index_builder_dirty`,
`index_fingerprint`, `index_assembly`, `index_content`, `index_build_params`,
`reference_kmers_builder_version`, `reference_kmers_builder_commit`,
`reference_kmers_builder_dirty`, `reference_kmers_fingerprint`, `reference_kmers_assembly`,
`reference_kmers_content`, `reference_kmers_build_params`, `reference_kmers_est_fpr` (the
filter's estimated false-positive rate from its fill, 6 decimals) and
`reference_kmers_clean_junction_run_miss` (the chance a clean junction, with no microhomology,
holds no intact run of `RUN_FLOOR` novel k-mers at that rate; microhomology raises it: 0.13% to
over 1% at 1-7 shared bases at the default size; the budget is 0.1%, and
`--require-artifact-fingerprints` refuses a filter over it, audit 8 G4-1; `none` without a
filter), `reference_positions_builder_version`,
`reference_positions_builder_commit`, `reference_positions_builder_dirty`,
`reference_positions_fingerprint`, `reference_positions_assembly`,
`reference_positions_content`, `reference_positions_build_params`,
`reference_positions_sample_mod` (the sidecar's sampling stride; `none` without one; the default
stride is 4, audit 7 C7-005), then `reference_assembly`,
`bam_assembly`, `assembly_check`, `reference_content`, `bam_content`, `content_check`,
`content_digest`, `sample_id` (the sample every output names), `sample_id_source`
(`--sample-id`, or `@RG SM` when the BAM header's one read-group sample named it),
`bam_sample_names` (a JSON array of the distinct `@RG SM` values of the BAM header, in header
order; `[]` without read groups, as for FASTQ input), and `input_bam` or `input_fastq`.

The artifact identity keys (docs/CONFIGURATION.md, Artifact identity): `*_builder_version` is the
version the artifact's `meta` records as having built it (`unrecorded` if none);
`*_builder_commit` and `*_builder_dirty` are the building binary's git commit and dirty flag, as
its `kintsugi --version` gave them (`unrecorded` for an artifact stamped before they were
recorded). They are disclosed, never checked: an artifact built by another commit of the same
version loads, and they sit outside the fingerprint, which names a build configuration;
`*_fingerprint` is its verified build fingerprint (`sha256:…`), or `unverified` for an artifact
built before fingerprints; `*_assembly` is `sha256:… (N contigs)` over the contig names and
lengths it was built on, or `unrecorded`; `*_content` is `sha256:… (N contigs)` over
`name\tlength\tmd5\n` of the contigs it was built on, each `md5` the contig's SAM `M5` (MD5 of
its sequence uppercased with whitespace removed, N and other IUPAC codes kept), or `unverified`
for an artifact that carries no per-contig digests (fingerprint schema 1, or built before
fingerprints); `*_build_params` is a JSON object of its build
parameters (for an unverified artifact, every `meta` row it carries). All seven read `none` for
an artifact the run was not given. `reference_assembly` and `bam_assembly` describe
`--reference`'s `.fai` and the BAM header's `@SQ` lines the same way, or say why there is nothing
to compare (`none`, no `.fai`, no `@SQ` for unaligned or FASTQ input). `assembly_check` names the
sides found consistent and those that could not be compared (only a BAM header against an
artifact, or the index against the filter: a pair sharing no contig name that involves the
positions sidecar, or an artifact against `--reference`, stops the run, *change after v0.1.26,
audit 7 D4-2*); a run whose sides disagree stops before writing anything. Sequence content (docs/CONFIGURATION.md, Artifact identity):
`reference_content` is `--reference` digested by this run the same way (`sha256:… (N contigs)`),
or why it is absent; `bam_content` is the same over the BAM header's `@SQ M5` tags when every
line carries one, how many carry one otherwise, or `not compared: no @SQ line carries M5`;
`content_check` names the sides whose per-contig digests were compared and agreed (`verified:
… (N contigs compared)`) and those with nothing to compare (an artifact with its content
unverified, `--reference` not given, a BAM header without `M5`); `content_digest` is
`sha256:… (N contigs)` over `name\tlength\tmd5\n` of every contig compared between at least two
sides, one value per run that is comparable across samples, or `none`. A contig two sides name
with the same length and different bases stops the run. In the VCF header each key is a `##kintsugi_<key>=` line (so
`##kintsugi_index_fingerprint=…`).

## Run record (`<stem>.run_record.json`)

One JSON object per run, written on every run after every other output (*change after v0.1.30*). It states what
the run read and what it found, as facts: it carries no verdict and no report wording, and whoever runs Kintsugi
decides what the facts mean. Every value is copied from a measurement the run made for another output, never
recomputed (`fusions/run_record.rs`; `tests/call_rows.rs`, `the_run_record_copies_what_the_other_outputs_say`).

| field | meaning |
|---|---|
| `record_format` | the record's format version, raised whenever a field is renamed, removed or changes meaning (1) |
| `kintsugi` | `version`, `commit` and `dirty` of the build that ran, as the provenance records them |
| `sample_id` | the run's sample, as the provenance records it |
| `inputs` | the input files as read, one object each (`--bam`, or each `--fastq`): `path` as given, `bytes` and `sha256` of the file's bytes as stored, measured by Kintsugi on a thread beside pass 1. The record does not say where a file came from or which image ran: whoever runs Kintsugi keeps those, keyed by `sha256` |
| `artifacts` | the provenance's artifact identities and identity checks, copied: every key starting `index_`, `reference_kmers_` or `reference_positions_` (fingerprints, builders, content digests, build parameters), and `input_index`, `input_reference`, `reference_content`, `bam_assembly`, `bam_content`, `assembly_check`, `content_check`, `content_digest` |
| `provenance` | the provenance sidecar's file name (`<stem>.provenance.json`) |
| `coverage` | the QC JSON's `census` and `gene_coverage`, the same values (QC JSON, above) |
| `n_calls` | PASS calls by the class that carries them: `pair`, `bridged`, `named_breakend` (0 included) |
| `calls` | one object per PASS row of the calls parquet, in row order (below) |
| `limits` | what the run could not have found (below) |
| `outputs` | the manifest: every other file the run wrote, measured once it was complete, one object each: `path` as given, `bytes` and `sha256`. The record is written last and does not list itself; the `--fastq` import's temporary BAM is removed and not listed; an output given but legitimately not written (the named breakends TSV when naming is off) and one written to a special file (`/dev/null`) are absent. Checking a set of files against it needs only `sha256sum`. The entries for the QC JSON and the HTML report differ between reruns of one input, as those files do (their `run_resources`, and the report's timestamp without `SOURCE_DATE_EPOCH`); every other entry is a function of the inputs and settings |

Each `calls` object:

| field | meaning |
|---|---|
| `row` | the call's row in the calls parquet, 0-based; the same position among the calls TSV's data rows |
| `gene_a`, `gene_b`, `chrom_a`, `chrom_b` | as the calls row has them |
| `call_class`, `call_classes` | the class that carries the call, and every class that found the pair, as the calls row has them |
| `partner_order` | as the calls row |
| `supporting_fragments` | as the calls row |
| `bridge_ids`, `bridge_molecules` | the pair's bridged fusions and the strongest one's weaker-arm molecules; `[]` and null when none |
| `named_id`, `named_molecules` | the named call's identifier and molecules; null when none |
| `panel_unique_arm` | the genes whose arm in the representative junction is identified by panel-unique k-mers only (docs/LIMITATIONS.md, L6); `[]` when none or not measured |
| `flags` | facts a reader should not miss, from the calls row: `reciprocal` (both orders observed), `named_thin_margin`, `orientation_conflict`, `panel_unique_arm` |
| `breakpoints` | every end of the call's PASS VCF records, as the VCF writes them, built whether or not `--vcf-output` is given: its junctions' records (by gene pair), its bridges' arms and its named record (by `EVENT`). Each end: `id` (the record's `ID`), `event` (`EVENT`), `type` (`KS_TYPE`), `chrom`, `pos` (1-based `POS`), `cipos` (`CIPOS` as `[lo, hi]` offsets from `pos`, null when the position is exact) and `gene` (`KS_GENE`, null on a foreign end). `null` when the run had no `--reference`, so no VCF records exist; `[]` for a PASS call the VCF holds no call record for (QC JSON `n_pass_calls_without_vcf_record`) |

`limits` (`fusions/limits.rs`):

| field | meaning |
|---|---|
| `call_classes` | `pair`, `bridged`, `named_breakend`: each with `ran` (from the provenance's effective switches; a class that did not run was not assessed) and `needs`, the inputs it needs |
| `settings` | every call-changing argument (the CLI's "CHANGES CALLS" heading) the provenance records, as `{key, value}` in the CLI's order, then the derived `breakend_name_placement_floor` and `reference_positions_sample_mod` when recorded. The input files `--reference`, `--reference-kmers`, `--reference-positions` are identified in `artifacts` instead |
| `limitations` | docs/LIMITATIONS.md's entries, `{id, title, statement}`, read from the page compiled into the binary |

## HTML report (`--fusion-html-report`)

A self-contained page (no external resources) for a human reviewer, top to bottom:

- **Header**: the sample, a one-line verdict ("N fusion call(s): A::B, …" or "No fusion called"),
  how many pairs carry read pileups, and — only when the provenance block flags something (an
  unknown build commit or a dirty build, an index built by another version, an UNVERIFIED
  fingerprint, an artifact with UNVERIFIED sequence content, that is with no per-contig digests
  (one whose fingerprint is UNVERIFIED is reported as that instead), or an assembly check that
  neither found its sides consistent nor had nothing to compare, or that names sides it could not
  compare) — one warning line pointing to it.
- **Calls**: one card per calls-TSV row whose `filter` is `PASS`, whatever class carries it
  (`pair`, `bridged`, `named_breakend`), in TSV order, never capped, with the TSV's own values:
  the fusion, its call classes, the order and its route, breakpoints per class (for a pair call
  the contig walls of every passing junction, one line each, in the breakpoints TSV's order — the
  representative junction first, then strongest first (see Breakpoints TSV) — each labelled with
  the event the VCF gives its records (`J<n>`, `n` its junction TSV row, so not always `J1`,
  `J2`, …; none where the VCF would write no call record for it, as without `--reference`), and
  with more than one, the representative marked "floor judged
  here" (*change after v0.1.25, audit 6 C6-023:* the card showed one junction); the junction
  TSV's `breakpoint_a`/`breakpoint_b`, named in
  that junction's own order as its junction TSV row is: `breakpoint_a` the 5' gene's last base
  before the junction, `breakpoint_b` the 3' gene's first base after it, both including
  microhomology — the card's help and the junction table's column help quote one string for
  this (*change after v0.1.25, audit 6 C6-022:* the card's help called both each gene's last
  base before the junction); for a bridged call each arm's gene wall and the inferred segment; for a named call the gene wall and the partner
  locus; a named breakend that IS one of the pair's passing junctions — the calls TSV's
  same-junction rule, the VCF's `KS_NAME_JUNCTION` — is marked "this named breakend is pair
  junction J<n>" on its line and "= named NB<n>, the same junction" on the junction's, one
  junction found by two routes, not two fusions; the named call keeps its own record, molecule
  count and evidence-BAM tags, and the embedded `named_is_pair_junction` / `named_junction_event`
  fields carry the link (*change after v0.1.25, audit 6 C6-111:* the two were listed as unlinked
  lines)), the independent molecules each class's floor judged (for a pair call
  `min(footprints, UMIs + untagged) + recruited` on each listed junction's contig), beside them
  the spanning fragments (distinct fragments crossing the junction, copies not collapsed: for a
  pair call the junction TSV's `n_spanning` of the junction the breakpoints come from, as the
  junction table and the derivative panel print it; for a named call the fragments carrying the
  named junction; none for a bridged call, which has no fragment count of its own), and flags
  (THIN, order undetermined, reciprocal — both orientations observed, the calls TSV's
  `partner_order` = `reciprocal` —, orientation conflict). The card's help defines the two
  support counts it shows and says that the calls TSV's `n_spanning_reads` (a raw first-pass read
  count, a sensitivity signal) is not on the card (*change after v0.1.25, audit 6 C6-021:* the
  card printed `n_spanning_reads` as "spanning reads" beside the molecules, and the derivative
  panel called `n_spanning` "spanning reads" too). The embedded `support_from` field says whose
  measurement the row's support columns are. (A card lists pair junctions only for a call the
  pair path passed, which the pair path then carries, so no pair-path number sits on a card a
  bridged or named call carries; the tag the card used to define for that case could never show
  and is gone.) The fusion is written `5'::3'` where some route determined the order
  (`5to3` or `named_5to3` from `partner_order`, or `named_breakend` when the row stays in
  gene-index order but its named call determined the order); a `reciprocal` row is written
  `A::B with reciprocal B::A`, in gene-index order (the first is not a claim); otherwise the genes
  are written `A / B`, unordered. Every other fusion label on the page uses the same label, so
  `A::B` anywhere on the page means 5'::3'. The one per-junction label is the junction table's:
  each row names THAT junction's own `5'::3'` (`A / B` when its contig names no 5' partner), as
  the junction TSV does, with the breakpoints in that order and the call's label as the cell's
  tooltip; on a reciprocal call its two junctions read opposite ways. Every junction offset is on
  the contig as written (5'->3' where the junction names a 5' partner), as in the junction TSV.
  The evidence panel's
  caption says whether the contig is drawn as written or reverse-complemented from the written
  sequence (the direction with more bases in gene sense).
- **Evidence**: the page opens on the first call's OWN evidence, chosen by the caller: a pair
  call on the contig of its passing junction, a bridged call on its arm pileups (with the bridge
  diagram), a named call on its named pileup (with its sequence evidence). Selecting another
  card switches to that call.
- **Sample QC**: the scan's read counts and the QC JSON itself (the page embeds the same object
  `--fusion-qc-output` writes): the UMI source (`umi_source`, flagged `not RX` when the molecule
  tags did not all come from RX), the duplicate-flagged records skipped and kept and the
  `--keep-duplicate-flagged` state (`n_duplicate_flagged_skipped`, flagged `duplicate-marked`
  when not 0; `n_duplicate_flagged_kept`; `keep_duplicate_flagged`, flagged `not the default
  configuration` when on), the records with an empty `RX` (`n_records_rx_empty`), the primary
  records merged under `--allow-duplicate-primary-records` (`n_duplicate_primary_records`,
  flagged `merged` when not 0; `allow_duplicate_primary_records`, flagged `not the default
  configuration` when on), the library's fragment length, call counts, chimeric background
  and the fitted background models, shown as measured, with no adequacy verdict. The section
  opens with five count tiles: **Pair candidates** (pair-path candidates, any verdict: the QC
  JSON's `n_calls`); **PASS calls** (the calls TSV's `PASS` rows, one per gene pair, every class,
  split as pair · bridged · named: PASS rows whose `pair_filter` is `PASS`, that carry a bridged
  fusion, that carry a named breakend; a call several classes found is one in the total and one
  in each of their splits); **PASS, no junction ≥ spanning floor** (pair-path candidates whose
  `pair_filter` is `PASS` and that have at least one junction, none of which passes the junction
  gate, the junction TSV's `junction_pass`: a diagnostic, still PASS in the calls TSV); **Contigs**
  (the contig table's rows, contigs of at least `k` bases: every junction contig, and the other
  contigs the pair's pileups keep. A pair's pileups keep at most 8 contigs (`MAX_REPORT_CONTIGS`),
  junction contigs before the others and, within each, error variants after the rest, then the
  longest first, but never drop a contig that represents a passing junction, so a pair with more
  than 8 of those keeps them all. Beneath, "of N assembled; past 8 per pair only junction contigs
  are shown" when the table holds fewer rows than the N contigs of at least `k` bases the pairs
  assembled; *change after v0.1.28, audit 8 G5-4:* the note read "at most 8 per pair are shown",
  which the passing-junction exemption contradicted); **Pairs with pileups** (pair-path
  candidates whose read pileups are embedded:
  PASS calls and near-floor candidates, below).
- **Review** (collapsed): candidates near the floor (best junction contig within one independent
  molecule of `--min-contig-molecules`), the junction calls, the named breakends, breakends and
  bridged fusions, all contigs, and the metric explorer. The junction and contig tables open on
  passing and near-floor rows, with a toggle to show all. A contig that is a longer sibling's own
  sequence with at most one base changed, on either strand and with no indel, is an **error
  variant**: a read error seen twice, walked by the assembler as a contig of its own (it carries
  no panel k-mer, so its `role` is `off-target`). The report names it "error variant of contig
  N" ("copy of part of contig N" when no base differs), folds a pair's error variants into one
  row of the contig table and one group of the
  contig selector, and gives them pileup slots after the real contigs. A contig representing a
  passing junction is never folded. Display only: no call, verdict or other output changes.
- **Provenance** and **Exact invocation** (collapsed).

The report carries no VAF (the calls TSV, the VAF TSV and the VCF do, with `--fusion-vaf-output`). Read pileups are embedded only for PASS
calls and near-floor candidates (and, for a near-floor candidate, at least
`--report-pileup-min-fragments` supporting fragments); every candidate keeps its table rows.

**Named and bridged calls in the report.** In the HTML report (`--fusion-html-report`) a named
call has its own call card and its own read evidence: the cluster's member reads are assembled
into a contig (the gene up to its wall, then
the foreign tail) and rendered in the pileup panel under its `NB<n> A::B` key, beside a panel with
the gene wall, partner locus, edit margin (THIN when it holds only at 2), molecules, the tail
sequence and the member fragments. The named calls are also listed in the Review section's "Named
breakends" table. The PASS tile counts every call class, split as pair · bridged · named. The
tile's total counts gene pairs, as the calls parquet does: a fusion found by two classes is one
call there and one in each class's split.

In the HTML report (`--fusion-html-report`), a bridged fusion also gets **read
evidence like any other call**: each arm's member reads are assembled into a
junction-spanning contig (gene block → foreign arm) and rendered in the pileup panel,
switchable between the two arms, under the bridge diagram. Its call card opens it; it can also
be opened from the bridge diagram or table (marked ◱) or picked from the pileup call selector
under its `BR<n> A::B` key. In the breakends table, a single-gene breakend that clears its own
floor is shown with a grey "clears floor" badge rather than PASS: it is a junction, not a call
(the breakends TSV keeps `PASS`).

Each bridge in the report's "Breakends & bridged fusions" section states its evidence and its
inference, under its diagram and as the diagram's tooltip: **Observed** — per arm, the gene,
independent molecules, the gene-side junction, where the tail placed and which way it runs, and
the placement route; **Inferred** — one derivative carrying the reference between the two
placements (`chrom:start–end`, the bridge span in bp of reference), with no read spanning the
segment, the two arms not observed on one molecule, 5'/3' order not determined by the bridged
route, and each tail's uniqueness as far as its route checked it (genome-wide by genome
positions for `kmer`; only inside the partner's bracket window for `partner-seq`). The diagram
draws the two arms solid and the inferred segment dashed, labelled `inferred (<span> bp of
reference)` (when the arms abut or overlap, the label says instead that no reference base lies
between them).

On a junction contig the pileup marks the junction from the two genes' walls
(`junction_interval`, and whether its inner bases are spelled by both genes or by neither): a line
at a clean join, a band over bases both genes spell (exact microhomology: the break can sit
anywhere across them), a dashed band over bases neither spells (inserted, or a variant next to the
junction). Without walls it marks `junction_offset`, the first base the index labels gene B, which
is not the breakpoint. Display only.

A pair contig's pileup draws every fragment that places on it, and a mate can place on a contig
it does not belong to (one derivative of a reciprocal translocation anchors on the other through
the stretch they share). Each drawn mate is therefore weighed against the pair's other contigs
BY SEQUENCE: when its mismatches on this contig are implausible at this contig's own measured
mismatch rate (the upper binomial tail at that rate, Laplace-smoothed, below 0.05 Bonferroni-
divided over the contig's placed mates) and a sibling contig explains at least as many of its
bases with fewer disagreements (mismatches plus indel bases), the mate is drawn faded, its row
gets a dotted outline, and the tooltip and fragment panel say `mate N fits contig M better`.
Display only: which reads a contig is measured over, every count and every verdict are unchanged.

Below a junction contig's pileup, **contig against a simple join** is a dot plot of the contig
(y) against the event as a simple translocation would make it (x): up to 700 bp of the first
gene's reference read toward its break, cut at the contig's own wall (`contig_geometry`), then up
to 700 bp of the second gene's reference read away from its wall, the junction dashed. The
contig is read in its genes' transcriptional sense (when its own sequence cannot say, the
pair's 5'->3' order puts the 5' gene first, and failing that gene-index order, which names no 5'
gene; the caption says which). The axis labels name 5' and 3' by the junction's own reading, as
its junction row does, and claim neither when nothing named a 5' gene. A contig that reads the
3' gene of a pair with one 5'->3' order first is a reciprocal-type junction and is drawn
against the reversed join; on a pair with no single order (none oriented, or both orders
observed, as on a balanced reciprocal translocation) no contig is reciprocal-type (*change after
v0.1.25, audit 6 C6-036:* such a pair was judged against gene-index order, so a junction whose
own 5' gene was the index-second gene was labelled with its 5' gene as 3'). A bin is coloured where a word (13 bp by default, or 11) matches
exactly, blue on the same strand and orange on the reverse complement, so a contig that is the
simple join is one diagonal and an inverted piece is an anti-diagonal. A strip lists the
contig's anatomy segments, flagging each whose 11-mers the join does not hold forward (at least
80%): `inverted copy of join sequence` when most match reverse-complemented, otherwise `not in
simple join`. Needs `--reference` (the windows are reference sequence, embedded per junction
contig; matching runs in the page); without it, or without both walls, the panel says why
instead. Beside the dot plot, a second plot shows the junction zoomed in at 1 bp per cell (10x,
or 40x with the bases on the axes), stating the contig bases both genes spell (microhomology),
the bases between them, or an exact meeting; at 1/10x it zooms out instead, to the whole
contig against up to 7 kb of each gene (each window's `far` bases, embedded when the reference
reaches that far), the main plot's window boxed. Display only: no read alignment is used and no
call depends on it.

Below it, **genome path** draws the selected call read 5'->3' as a path of pieces. A pair call's
path is its selected contig's anatomy segments after the small-indel merge, in contig order, read
in whichever orientation puts more of the contig's bases in their gene's sense (the caption says
whether that is the contig as written or reverse-complemented); a piece read against its gene's
strand is marked inverted and drawn pale, and any contig bases between two segments (even one) are
an unplaced piece, as is a ragged end of 10 bp and more. A passing junction contig uses the
caller's own anatomy (the one the junction outputs carry), any other contig is decomposed the same
way for the page only. A bridged
call's path is gene A from its 5' end to its wall, the foreign segment between the two arms'
foreign boundaries (read only at its ends: each arm's foreign length), then gene B from its wall to
its 3' end; a named breakend's is the gene to its wall, then the tail at the partner locus. Both
follow the call's 5'->3' order when it has one, otherwise gene-index order, and say so. Four tiers:
the path bar (pieces drawn equal width, real lengths labelled; junction marks dashed and numbered);
each junction at base scale, one per pair of consecutive placed pieces, two to a row (18 reference
bases either side of each piece's junction end, read in the path's direction, the bases the fusion
reads in colour and the reference it leaves faded, microhomology outlined, inserted contig bases
drawn in grey between the two windows; bases two segments both claim are given to the first and
counted in the title); every chromosome the path touches, full length and to one scale (`.fai` lengths; with
`--cytobands`, bands, hatched heterochromatin and a fixed-width centromere pinch at the p/q
boundary), consecutive pieces closer than 12 px grouped into one locus, each locus highlighted at
its position (under 12 px drawn enlarged, dashed, widened back from its junction end so that
coordinate stays exact; chevrons only when its pieces read one way) and the thread running from
locus to locus in path order (labelled the contig thread for a pair call, which follows its assembled
contig, and the breakend thread for a bridged or named call, which follows its breakend arms); and each placed piece in context, to scale: a gene's first or last
piece read in sense on its `--gene-annotation` transcript (MANE Select from `--mane-summary`, matched on the accession
without its version, or the annotation's own MANE tag; else MANE Plus Clinical when the gene has
no Select; else the longest coding transcript, curated before predicted `XM_`/`XR_`; else the
longest; exons numbered in transcription order, and the MANE release and any version difference
named in the caption) with its break and the part kept on the fusion, any other piece of a gene in
a close-up a fifth of its length (at least 150 bp) either side with the contig's other pieces
there, and a piece that is no gene's in a window a fifth of its length (at least 300 bp) either
side with its read ends and the annotation genes there. When a call has two or more PASS junction
contigs (a junction and its reciprocal), a breaks panel above the plot shows, for each gene, a
base-scale window over every wall and inner piece of that gene across all of them, one row per
contig, whichever contig is selected. Each junction window gives molecule counts, each named
for its rule. On the one edge that is the contig's junction (the path junction at the contig's
junction offset) it prints the caller's count, "N molecules (caller's count)": the contig's
independent molecules spanning its junction, the contigs table's `n_independent`. Every edge also
gets the page's own count, "N carry the edge window": fragments with a primary read that carries
the contig's k - 3 bases on each side of the edge exactly (as sequenced or reverse-complemented,
read-through clipped), grouped by the caller's molecule rule (the fewer of distinct footprints and
tags, never an alignment) over each fragment's footprint on the contig, the union of all its reads
placed there (the carrying read where it carries the window, the others by the caller's k-mer
placement), so it can differ from the caller's count; a run of inner pieces also gets the count
of molecules carrying all of it by the same rule.
A bridged call's two junction windows count each arm's member reads against the arm's own contig,
assembled from the reads as sequenced, across the arm's gene->foreign boundary: the first foreign
base on a gene-first arm, the first gene base on a foreign-first one (*change after v0.1.25, audit
6 C6-040:* a gene-first arm's window sat k - 1 bases inside the gene, and the arms were assembled
from the bases as the BAM stored them, so the count could differ by the storage strand; the arm
pileups' junction marker moves with it).
An inner piece of a PASS junction contig is checked for other exact copies on the nuclear primary
contigs (1-22, X, Y; not chrM), either strand (the named-breakend certificate at margin 1, with `--reference-positions`), and
labelled unique in genome or with the other copy; a piece that is not unique is not attributed to
its gene in the derivative panel. Breaks are shown as the interval microhomology leaves them in (or
a named breakend's wall interval), and joins are named as DNA junctions (a reciprocal is not
necessarily expressed). Under the derivatives, the call's genes' **other passing breakends** are
listed: PASS breakend rows on a gene the call carries that are not the call's own, each with its
two ends placed against the call's breaks, which are its junction ends only (a pair contig's
junction walls, a bridged call's gene walls and segment ends, a named breakend's wall and tail
start), never a contig's outer end. For a pair call with more than one PASS junction contig the
breaks are those of the contig the figure shows: the ends are measured
against the selected contig's breaks, not every contig's, so selecting another contig can move a
row between "inside", "near" and "elsewhere". An end inside a piece the call keeps reads "inside the GENEA
sequence this call keeps, N bp from its break (junction j)", measured from that piece's nearest
junction end; any other end within 10 kb of a junction end reads "N bp from this call's GENEA
break (junction j)". Rows with neither end so placed are grouped per gene as "elsewhere on GENEA"
(more than 10 kb from every break and outside the sequence the call keeps). They are rearrangement
ends Kintsugi observed that form no gene-pair call, so no derivative is drawn from them, and
whether one belongs to the call's event is not measured; two rows with the same ends are listed
once, and a row whose two ends sit on the call's own breaks is counted, not listed. Display only.

Colour follows the gene, never its side: each distinct gene label of the call (tie labels and
genes seen only as inner pieces included) gets one categorical colour, the call's 5'->3' genes
first and the rest in order of first appearance across its contigs, the same on every contig and
in every panel. A seventh gene and any piece that is no gene's are neutral; every piece carries its
label, so no identity rests on colour alone.

The chromosome tier and the derivatives are one **genome figure**: every chromosome the selected path or the call's derivatives touch is drawn once, in karyotype order, with the call's break lines (every PASS junction contig's walls, whichever contig is selected) and, on top, the selected contig's loci and thread; the **implied derivative chromosomes** (what the junction implies if nothing else rearranged) follow under the bars at the same scale, drawn only when the selected contig is a PASS junction contig (or for a bridged or named call):
a contig is one molecule, so each PASS junction contig is one derivative: its first piece says
which arm of its chromosome stays attached before the first join (read ascending: pter up to its
end; descending: qter down to it) and its last piece which arm follows the last; the derivative is
those arms through the contig's inner pieces (a bridged call's segment among them). The one
exception is a contig whose anatomy is `reciprocal` (no fragment links its two junctions though the
library could have): it is two junctions, so each adjacent pair of placed pieces is a derivative
of its own (A::B and B::A'), never one derivative with B drawn as an insertion; when B::A' is
another PASS junction contig's own junction, that contig draws it and it is not drawn twice. A
reciprocal is never invented (with one junction: "reciprocal not observed"). Under each derivative
is the contig it is read from and the spanning fragments (`n_spanning`) of each junction call it
carries, its own: a reciprocal contig's two derivatives print their two junctions' counts (*change
after v0.1.25:* both printed the contig's own junction's count); a join that is no junction call
has none. Each derivative names every DNA
junction it carries, each from its adjacent pair of pieces (a complex contig's inner junctions
included), and every junction end, inner pieces' too, is a break line on its chromosome. With
`--cytobands` each is read off for centromeres (the p/q boundary of the acen bands): one names it
`der(N)` and orients it pter on the left; with none or two, an end piece read against its gene's
sense makes it "unresolved at the contig end" (that piece may be an inserted fragment), and two end
pieces in sense keep "dicentric product" / "acentric product", noting that one simple two-break
join cannot make it; the same note applies when every piece lies on one chromosome ("derivative
chrN"). A derivative whose pieces all lie on one chromosome and whose end pieces read in opposite
directions (an inversion-type junction) is not drawn: read with nothing else rearranged it would
be a chromosome reading pter (or qter) at both ends, and the inversion a reader expects needs a
second junction that is not observed, so the panel says that instead of drawing either reading
(the junction's two ends stay break lines). When the call's PASS junction contigs carry BOTH
junctions of the inversion (one reading ascending then descending, the other descending then
ascending, on one chromosome, the first's lower break before the second's and the second's upper
break past the first's), the two are one derivative, drawn: the chromosome up to the first break,
the stretch between the breaks turned round, and the chromosome on from the last break, read off
both contigs, its centromeres counted on all three parts (*change after v0.1.25:* each junction
was drawn as a derivative of its own, a chromosome reading pter or qter at both ends). The breaks
are compared allowing the bases each join's pieces share (microhomology, across which a break can
sit anywhere): each piece runs through them, so a balanced inversion with even one shared base
reads its two breaks on each side equal rather than one apart (*change after the v0.1.26
candidate 3d04848, FIXREP-1:* the strict comparison withheld both junctions as "a second junction
... not observed"). A head pairs with the nearest such tail. The title is sequence-based ISCN, `seq[GRCh38] t(A;B)(bandA;bandB)` (the
assembly by chromosome 1's length), inferred from sequence and not a karyotype. It is withheld,
with the reason under the title, when a derivative carries an inner piece on a chromosome neither
of its arms is on (the t() would leave it out) or of one of the call's genes (the end pieces'
bands need not be the call's breaks'), or when one chromosome's breaks lie in more than one band;
the arms' bands are printed at the join only when the arms meet there directly. Only the contig is
observed; the arms assume no other rearrangement and copy
number is not measured. The strip under each normal row and derivative bar names the chromosome
each stretch comes from, by label and by colour: the call's chromosomes take the palette slots
after its genes (in karyotype order), so a chromosome never shares a colour with a gene, with a
legend and a tick at each join; past the palette they fall back to neutral ink. Without `--reference` or without anatomy for the contig the panel says why instead.
Display only: the segments are exact k-mer placements and the breakend data, no read alignment is
used, and no output or call depends on it.

Every rendering cap is disclosed where it applies: the junction table (at most 500 rows, with
the number of passing junctions not drawn in the current sort), the contig table (500), the
pileup picker (every PASS call is always listed; the cap trims only the rest), fragments per
contig pileup (120, `MAX_ALIGNED`) and contig pileups per pair (8, `MAX_REPORT_CONTIGS`; a
contig representing a passing junction is always kept, so a pair can show more: the Contigs
tile, above). The embedded data escapes every `<`, so no value can
end the page's script, and every value from the input data is HTML-escaped where it is drawn.
- **Provenance**: version, git commit and a dirty-build flag (from `build.rs`; `unknown` without
  a `.git` unless `KINTSUGI_GIT_COMMIT`/`KINTSUGI_GIT_DIRTY` are set at build time), the UTC time
  the report was written, the sample (`--sample-id`), the fusion index path with the builder
  version its `meta` table records and its size, the reference / reference k-mers / reference
  positions paths, each artifact's identity (builder version, the building binary's commit and
  dirty flag, build fingerprint or an UNVERIFIED flag, assembly, sequence content digest or a
  content UNVERIFIED flag, build parameters), the assembly check, the sequence-content check
  (`content_check`) with the run's content digest (`content_digest`) and the `--reference` and
  BAM-header content values (`reference_content`, `bam_content`), and every verdict-affecting
  parameter as resolved (the provenance record
  below). The report is the one output that carries a timestamp; set `SOURCE_DATE_EPOCH` to fix
  it when byte-identical reports are wanted.

## Evidence BAM (`--reads-output`)

Every record of every candidate fragment (a read name pass 1 assigned to a pair-path
candidate, whatever its verdict), coordinate-sorted and indexed, whatever the input's order (an
unsorted or name-sorted input is sorted here; a coordinate-sorted one keeps its order exactly).
Every record under the name is kept, secondary, supplementary, QC-fail and duplicate-flagged
records included, although calling reads only the calling reads among them (primary, not
QC-fail, and not duplicate-flagged unless `--keep-duplicate-flagged`): a fragment is complete for
inspection, and a record here is not necessarily one the call counted. The second pass's
credited recruits and, when breakend chaining or naming runs, breakend and named-call members
are merged in (below).
Tags: `FX:Z` = the pair a read supports, `GENE_A::GENE_B` in gene-index order (the lower
index first, as the contigs FASTA's `{pair}`; not a 5'->3' claim); `FL:Z` = the read's A/B k-mer
layout track (alphabet below); `FM:Z` = its mate's `FL` track (absent when pass 1 wrote no record
of the mate: a mate added later by a merge gives none); `XC:Z` (`A+C`/`B+C`/`A+B+C`/`C-only`)
marks the reads of a
fragment THIS run's second pass recruited that carry the junction's k-mers, and the fragment's
gene composition (credited recruits only: recounts of a pass-1 molecule and recruits of a contig
over the flood cap or under the reproducibility floor are not merged). Only those reads carry
it: a recruit's other read, when the breakend merge adds it as a member's mate, carries `BK`
alone, so counting `XC` records counts reads, not fragments. Which fragments are
recruits follows the contigs FASTA's `n_recruited` rule: the fragment's matched footprint must
cover the junction's wall interval (*change after v0.1.25, audit 6 C6-113*, which moves `XC`
membership), and one of its reads must hold the block of junction-crossing windows (*change after
v0.1.26, CRIT-2*: a recruit spanning without it no longer gains `XC`; and since the flood cap now
counts only fragments carrying that block, a contig the old count capped can now be credited and
its recruits gain `XC`, while one whose own junction-carrying fragments exceed the ceiling is
still capped); `BK:Z` =
this run's breakend membership (below). `FX` and `FL` are on every record pass 1 wrote; a
second-pass recruit's records carry `FX` and `XC` but no `FL` or `FM`; a record the breakend merge
adds carries `BK` alone. Header `@CO kintsugi source_fragments=N source_raw_fragments=M`
is the sequencing census of the INPUT (consensus fragments, and raw fragments via
UMI family-size tags): `N` counts its primary records (neither secondary nor supplementary) that
are read 1 or unpaired, over every record pass 1 reads, duplicate-flagged and QC-fail ones
included (in the code's words, a PCR copy was sequenced); `M` adds, for each of those records,
its consensus family size instead of 1: its `XV` tag, else its `AD` plus its `BD` (one missing
read as 0), else 1, and never less than 1.

**Every evidence tag is this run's alone** (*change after v0.1.25*). The tags this program
writes, `FX`, `FL`, `FM`, `XC` and `BK`, are stripped from a record wherever it is copied
from the input (pass 1's write, the second-pass merge, the breakend merge), and only then are
this run's added. So a run over an earlier evidence BAM (a documented use: the `--breakends`
re-run below) writes the tags a run over the same reads without them would, never the earlier
run's as if this run had made them. Every other input tag passes through unchanged (`RX` and
the aligner's). Which records the BAM holds does not depend on tags.

**The `FL` alphabet** (docs/GLOSSARY.md, "label track"). One character per k-mer window: `A` or `B`, the window's k-mer is an
index k-mer of `FX`'s first or second gene; `.`, of neither; `N`, the window holds a base other
than A/C/G/T. Two rescues then rewrite only `.` and `N` windows, never an exact `A`/`B`: a `.`
window one substitution away from an index k-mer of exactly one of the two genes is written
lowercase `a` or `b` (a sample variant under the window), and an `N` window holding exactly one
such base that, read as A, C, G or T, gives an index k-mer of exactly one of the two genes is
written capital `A` or `B` (the base is unknown, not different). A window either rescue finds in
both genes takes the lowercase letter of the nearest exact `A`/`B` window when the nearest ones on
its two sides agree, or only one side has one, and otherwise stays `.` or `N`. The report's `fl`
uses the same function, and `diagnose-fusion`'s layout track the same rendering and rescue.

**The frame of `FL` and `FM`.** `FL` has one character per k-mer window of the record's bases
**as stored** (BAM SEQ, the orientation IGV and `samtools view` show): character `i` is the
window starting at SEQ base `i`. `FM` is the mate's `FL` exactly as the mate's own record carries
it, so it is in the MATE's stored frame. The HTML report's `fl` (the clicked-read panel) is the
same track on the bases **as sequenced**. The two agree on a forward record; on a reverse-strand
record (flag `0x10`), whose SEQ the aligner stored reverse-complemented, the report's `fl` is the
BAM's `FL` read right to left: report window `j` is `FL` window `n - 1 - j`, for `n` windows. No
character is complemented, because a window's gene label does not depend on the strand it is
read on. The report then re-indexes `fl` into the orientation it draws each read in, so the track
on the page always lines up with the read drawn above it.

The header is the input's, with `@HD SO:coordinate` (an input's other sort order, `GO` and `SS`
replaced; an `@HD` line added when it has none), plus one standard `@PG` line for the run, so a
BAM moved on its own still names the build and the command that wrote it:

```
@PG  ID:kintsugi  PN:kintsugi  PP:<input's last @PG>  VN:<kintsugi --version>  CL:<command line>
```

- `ID:kintsugi`, or `kintsugi.1`, `kintsugi.2`, ... when the input already has that ID (a
  re-run over an evidence BAM keeps the earlier run's line and adds its own).
- `PP:` the end of the input's `@PG` chain: the record no other `@PG` names as its `PP`. An
  input with several chains gets the chain end that comes last in header order. No `PP` when
  the input has no `@PG` (a `--fastq` run: the temporary import adds none).
- `VN:` exactly the line `kintsugi --version` prints after `kintsugi `, commit and dirty flag
  included.
- `CL:` the arguments joined with spaces, an argument holding whitespace single-quoted (an
  embedded `'` written `'\''`). A tab, newline or carriage return is written `\t`, `\n`, `\r`
  and any other control character `\xHH`, since a header field cannot hold them.

One run gives one `@PG`: the second-pass and breakend merges rewrite the BAM from the header
the run already wrote. `extract-gene`'s BAMs (`--output`, `--complement-output`) carry the
same line.

When breakend chaining or naming runs (see below), the reads behind every written breakend
(its reported wall family's member fragments) are merged in too, and so are the member fragments
of the named CALLS (one per gene pair, `NB<n>`; a pair's other `named` rows and the tails that
were not named add none). Both mates of each member fragment are included, as calling reads
(secondary, supplementary, QC-fail and, by default, duplicate-flagged records are not added); a
mate is added only where the BAM has no record of that fragment's
read 1 or read 2 yet (the second pass may have written it; pass 1 never has, because breakend
and named members exclude every fragment pass 1 counted). This is meant to make the
evidence BAM self-sufficient for the breakend calls: a `kintsugi fusions --breakends` re-run over
the (small, indexed) evidence BAM, without the full-BAM sweep, reproduces the breakend TSV on the
fixture the tests run it on (`tests/bridge_coords.rs`), but it is not guaranteed in general. The
BAM holds each written breakend's reported wall family only, while two of the breakend tests read
more: the wall-share guard's denominator (`n_cluster_molecules`) counts the whole straddle
cluster, other wall families included, and the cross-gene strike (a genome-novel k-mer seen in
the candidates of more than 2 genes, `CROSS_GENE_KMER_MAX`, is struck from every candidate) counts
the candidates of every cluster, sub-floor ones included. Over the evidence BAM a breakend that
was `unwalled` can therefore count as walled, pass and chain, and a k-mer the full run struck can
survive.

`BK` is set by membership on EVERY record of the BAM, whichever step wrote it (*change after
v0.1.25*): `BK:Z:BE<n> [BR<m>] <gene>` — the breakend the fragment belongs to, the bridge
it chained into (if any), and its gene — or `BK:Z:NB<n> <gene>` for a member of the named
call `NB<n>`. A fragment in two breakends takes the stronger's (written breakends strongest first,
then named ones; the first match wins). A record of no member fragment carries no `BK`. So
both mates of a member carry the same `BK`, a member the second pass recruited carries `XC`
and `BK` together, and `BK` does not change when recruitment does. Earlier, a member record
pass 1 or the second pass had already written kept no `BK`.

## Fragments TSV (`--fusion-fragments-output`)

Emit-only, for chimeric-noise and family-size analysis; no verdict reads it. Written by
`collect_supporting_reads` (`fusions/scan.rs`) during the scan of the source that collects the
supporting reads, whether or not `--reads-output` is given. One row per primary record (neither
secondary nor supplementary) of every candidate fragment (a read name pass 1 assigned to a
pair-path candidate, whatever its verdict), in the input's order. Duplicate-flagged and QC-fail
records are rows too, so a row is not necessarily a calling read. The gene coordinates
`read_gene` reads are in the QC JSON's `panel_genes`.

| column | meaning |
|---|---|
| `sample_id` | as above |
| `gene_a` | the fragment's pair, gene A in gene-index order (not the calls' 5'->3' order) |
| `gene_b` | the other gene |
| `read_gene` | the pair gene whose transcript span (the index's `tx_start` to `tx_end`, 0-based, end excluded) holds this record's alignment start on its chromosome, `gene_a` tested first; `?` when neither does, when the record has no reference, or when the index records no transcript coordinates. From the alignment: calling never reads it |
| `chrom` | the record's reference name; `*` when it has none |
| `pos` | its alignment start, 0-based (the SAM `POS` minus 1; `-1` when the record has no position). The k-mer hits TSV's `pos` is 1-based |
| `mapq` | its mapping quality as stored (255: unavailable) |
| `xv` | its `XV` tag (consensus family size); 1 when the tag is absent or not an integer |
| `is_first` | `1` when the record is read 1 (flag 0x40), else `0` |
| `is_split` | `1` when its CIGAR soft-clips at least 15 bases (`VAF_MIN_CLIP`) at either end, else `0`. An alignment fact, not the VAF TSV's confirmed split |

## K-mer hits TSV (`--kmer-hits-output`)

Emit-only; no verdict reads it. Written by `run_breakpoint_pass` (`fusions/scan.rs`) during the
breakpoint pass, which then runs on one thread. One row per index k-mer hit: for every calling
read of a candidate fragment whose top gene clears `--min-kmer-hits` (pass 1's rule), one row
per k-mer window of its bases as stored (BAM `SEQ`) that the fusion index assigns to a gene,
whichever panel gene that is; a window holding a base other than A/C/G/T gives none.
(`kintsugi extract-gene --kmer-hits-output` writes a different table.)

| column | meaning |
|---|---|
| `fusion` | the fragment's pair, `GENE_A::GENE_B` in gene-index order |
| `sample_id` | as above |
| `read_name` | the record's read name |
| `read_end` | `R1` when the record is read 1 (flag 0x40), else `R2` (an unpaired read is `R2`) |
| `chrom` | the record's reference name; `*` when it has none |
| `pos` | its alignment start, 1-based (`0` when the record has no position). The fragments TSV's `pos` is 0-based |
| `gene_matched` | the index gene this k-mer belongs to |
| `kmer_pos_in_read` | 0-based offset of the k-mer window in the record's `SEQ` as stored, soft-clipped bases included (a reverse-strand record's `SEQ` is its read reverse-complemented) |
| `kmer_hash` | the canonical k-mer's 2-bit code (A=0, C=1, G=2, T=3, first base most significant; canonical: the smaller of the k-mer's code and its reverse complement's), written as a signed 64-bit integer |
| `kmer_seq` | that canonical k-mer, decoded: on about half the rows it is the reverse complement of the read's bases at `kmer_pos_in_read` |

## Seams TSV (`--fusion-seams-output`)

Emit-only: it computes no verdict, changes no contig, and no filter reads it. Written by
`write_fusion_seams` (`fusions/emit.rs`) from the seams found during assembly (`find_seams`,
`fusion_assembly.rs`). A seam is a place where two of a pair's contigs are consecutive in the
assembly graph: the left contig's last `k - 1` bases are the right contig's first `k - 1` (the
right contig as assembled or, when only that meets, reverse-complemented), so the sequence runs
on from one to the other. Two contigs come back there instead of one because the walk that
reached the shared node first consumed it. The file measures how many seams lie on a
non-branching path (`unitig_seam`: the walk split one sequence) against how many are branches
(several ways on or back, as a fusion allele beside the normal one reads). One row per seam
between two contigs of at least `k` bases, pairs in gene-index order, then by the seams'
as-assembled ordinals and `right_rc`.

Contig ordinals: `left_contig` and `right_contig` are the contigs FASTA's ordinals, so a row can
be taken straight to the sequence. A seam is recorded at assembly, naming its contigs by their
ordinals then, and later passes change the list (a reciprocal twin inserted beside its original,
repooling's split contigs, extension's longer ends): each seam is resolved, through the contigs'
permanent assembly IDs, to the ordinals its contigs have in the final list, and `seam_status`
says what the row can show after those passes. The role, length and `*_novel` columns are read
from the final list too. *Change after v0.1.28 (audit 8 G3-5):* the recorded ordinals were
written as they were, so after a twin a row could name the twin, or the next contig, in place of
the two that overlap, and a seam whose ordinal lay past the end of the final list was not
written (it is now a `contig_rebuilt` row). The contigs are those of the FASTA as written
(5'->3' where their junction reads a 5' partner, audit 7 C7-062): `left_rc` and `right_rc` say
which written contig is reverse-complemented for the left's tail to meet the right's head.

| column | meaning |
|---|---|
| `sample_id` | as above |
| `gene_a` | the pair's gene A, gene-index order |
| `gene_b` | the other gene |
| `left_contig` | ordinal of the contig whose last `k - 1` bases are the overlap (the contigs FASTA's numbering, above; `.` when `seam_status` is `contig_rebuilt` on that side) |
| `right_contig` | ordinal of the contig whose first `k - 1` bases are the overlap (likewise) |
| `right_rc` | `true` when the right contig as written meets only reverse-complemented, else `false`: the seam's turn as assembled plus the right contig's own written turn (`.` for a rebuilt side) |
| `overlap` | bases shared, always `k - 1` |
| `in_degree` | how many of the four one-base extensions of the overlap on its left are k-mers of the assembly's coverage-filtered set (k-mers carried by at least 2 observations): the right contig's first k-mer's predecessors; `1` means the only way back is the left contig |
| `out_degree` | the same on the right: the left contig's last k-mer's successors; `1` means the only way on is the right contig |
| `left_cov` | the left contig's last k-mer's coverage, in observations (see the contigs FASTA's `len_core`) |
| `right_cov` | the highest coverage, in observations, among the overlap's successors (the right contig's first k-mer when `out_degree` is 1) |
| `unitig_seam` | `true` when `in_degree` and `out_degree` are both 1 (a non-branching path the walk split), else `false` (a branch) |
| `left_role` | the left contig's `role`, as in the contigs FASTA |
| `right_role` | the right contig's `role` |
| `left_len` | the left contig's length, bases |
| `right_len` | the right contig's length |
| `left_novel` | the left contig's k-mers labelled neither of the pair's genes (k-mers of another gene, or not in the fusion index); not the contigs FASTA's reference-novel `n_novel` |
| `right_novel` | the same for the right contig |
| `seam_status` | what the row can show, its contigs resolved to their final ordinals (above): `as_assembled` (both contigs present, the left's last `overlap` bases are the right's first); `end_extended` (both present, but the second pass grew one past the join, so the overlap is no longer at their ends); `contig_rebuilt` (repooling split a contig of the seam; that side's ordinal and columns are `.`). *Added after v0.1.28 (audit 8 G3-5)* |
| `left_rc` | `true` when the left contig as written (the contigs FASTA's sequence) is reverse-complemented for its tail to meet the right contig's head: a contig written reverse-complemented from its assembled sequence turns its ends around; `.` for a rebuilt side. *Added after v0.1.28 (audit 7 C7-062)* |

## Pool FASTQ (`--fusion-pool-fastq`)

One pair's assembly pool as FASTQ, to assemble the same evidence with another assembler. Needs
`--fusion-pool-pair GENE_A::GENE_B` (gene names matched ignoring case, in either order); either
flag without the other, or a gene name not in the index, stops the run. Written by
`collect_supporting_reads` (`fusions/scan.rs`) as each record enters the pool, so the file holds
the records the pair's contigs are assembled from: every calling read of every candidate
fragment of that pair, both mates, in the input's order, at full length (assembly reads whole
reads; the read-through clip feeds measurement only). When no record reaches the pool the file
is empty and the log warns that the pair may not be a candidate in this sample. Four lines per record:

- `@<read name>/<mate>`, mate `1` (read 1), `2` (read 2) or `0` (neither flag), with `_2`,
  `_3`, ... appended to a second, third, ... record of one name and mate, which only an input
  holding several primary records of one read produces (refused unless
  `--allow-duplicate-primary-records`);
- the bases as sequenced: a reverse-strand record's `SEQ` reverse-complemented back;
- `+`;
- the qualities in the same orientation, Phred + 33.

## Genotype results TSV (`kintsugi genotype --output`)

One row per signature: a pair signature (derived from the diagnostic run's novel-runs and
junction-calls TSVs) or, with `--breakends`, ONE row per insertion-bridged fusion whose numbers
are the WEAKER arm's (a bridged claim is as strong as its weaker junction; both arms' numbers
ride in `arm_a` / `arm_b`). Provenance is written as `#` header comments. The verdict is tiered
by the physical failure mode genotyping expects: foreign junction material (carryover, index
hopping) presents as a contiguous k-mer block on one or two fragments, a coincidental match as
a stray k-mer. A fragment QUALIFIES only when it carries at least `--min-kmer-block` (default 5)
consecutive signature k-mers from one novel run; `detected` needs `--min-fragments` (default 3)
qualifying fragments; fewer, but at least one, is `trace` (real junction sequence at
carryover-level support); none is `not_detected`; `unassessable` means the signature could not
be tested (emptied by the junction-window rule or by `--control`, or shorter than the block
floor; for a bridge, either arm unassessable). Depth columns count READS (both mates and
repeated positions), not fragments (audit 7 C7-095).

| column | meaning |
|---|---|
| `sample_id` | the genotyped sample (the BAM header's one `@RG SM`, or `--sample-id`) |
| `pair` | the signature's gene pair label (`GENE_A::GENE_B`) |
| `verdict` | `detected`, `trace`, `not_detected` or `unassessable` (above) |
| `frags_qualifying` | fragments carrying a contiguous block of at least `--min-kmer-block` signature k-mers (what `--min-fragments` reads) |
| `frags_any_hit` | fragments carrying at least one signature k-mer, qualifying or not |
| `reads_hit` | reads carrying at least one signature k-mer |
| `kmers_seen` | distinct signature k-mers seen in the sample |
| `kmers_total` | distinct k-mers in the signature after the junction-window rule and any control subtraction |
| `max_block` | the longest contiguous run of signature k-mers on any one fragment |
| `rate_per_million` | qualifying fragments per million fragments scanned |
| `depth_min_reads` | reads carrying each signature k-mer (unseen ones as 0), over every k-mer: the minimum. Reads, not fragments: both mates and repeated positions count |
| `depth_median_reads` | the same depths' upper median (the element at n/2 of the sorted depths) |
| `depth_max_reads` | the same depths' maximum |
| `mate_corroborated` | with `--reference`: qualifying fragments with a mate that carries no signature k-mer but sits in a reconstructed junction arm; `NA` without a reference |
| `gap_straddlers` | with `--reference`: fragments with no signature k-mer whose two reads sit wholly in the two arms, straddling the junction; `NA` without a reference |
| `recovered_frags` | with `--reference`: error-broken junction fragments realigned across the boundary; `NA` without a reference |
| `source_contigs` | pair rows: the diagnostic run's contigs the signature came from, as `contig:verdict` joined by `;` (a rejected contig selected with `--contig` is disclosed here); bridge rows: `<bridge id>:<breakend ids>:bridged` |
| `dropped_runs` | novel runs of the source contigs with no k-mer window spanning the junction interval (reference-gap novelty), removed by the junction-window rule |
| `dropped_kmers` | distinct k-mers the junction-window rule removed |
| `subtracted_kmers` | distinct k-mers removed by `--control` subtraction |
| `arm_a` | bridge rows: the first arm's own numbers, `GENE:verdict:q=<qualifying>:block=<max_block>:kmers=<seen>/<total>:sub=<subtracted>`; `NA` on pair rows |
| `arm_b` | bridge rows: the second arm's own numbers, in the same form; `NA` on pair rows |

## Experimental SV events TSV (`kintsugi experimental sv --output`)

**Research use only. Not validated.** Not part of the fusion caller:
its `PASS`, `coding` and other labels are this module's own terms. The file's first line says so
in that sentence (a `#` comment with the version), as the run's log does at start, and the header
follows it (*change after v0.1.27, audit 7 C7-112:*
no marker, and the columns were documented nowhere). One row per event: an adjacency where the
sequence runs up to `b1` and, after any inserted bases, continues from `a1`. Rows come
most-supported first: `fragments` descending, then the gene's name, then `a1`, `b1` and
`ins_seq`. Unlike every other output here, the file is not written through a temporary file and
renamed into place: `--output` (and the diagnostic `--jumps-output` and `--stats-output`) is
created at its destination and written as the run goes, so a run that fails part-way can leave a
partial file. Its columns are guarded by `tests/outputs_doc.rs` as the other tables' are.

`fragments` and the four `*_fragments` columns count distinct read names, with no UMI or
position grouping, not the molecules the fusion outputs count; this module's position-grouped
count is `footprints`. *Change after v0.1.29:* these columns were named `molecules` and
`*_molecules`, and `fragments_both_reads` was `mols_both_reads`.

| Column | Meaning |
|---|---|
| `sample_id`, `gene`, `chrom` | the sample, the panel gene the event lies in, its chromosome |
| `a1`, `b1` | the adjacency (1-based): the sequence reads up to `b1`, then continues from `a1` |
| `dup_len` | `b1 - a1 + 1`: the duplicated stretch's length (non-positive for a deletion) |
| `ins_seq` | bases inserted at the join (empty when none) |
| `shift` | the diagonal difference of the two sides, exact whatever errors sit at the join |
| `fragments` | distinct read names (copies not collapsed) carrying the junction |
| `footprints` | distinct starts among those read names (a read name's start is the diagonal of its leftmost junction read, from its own k-mers): what `--min-footprints` reads |
| `reads` | junction reads |
| `fragments_both_reads` | read names whose two reads both carry the junction |
| `rep_reads` | reads showing the event's representative (most common) exact form |
| `min_flank_median` | the median, over the event's reads, of the shorter flank either side of the join |
| `curated` | `True`/`False` when `--curated-genes` lists the gene; `NA` without the list |
| `repeat_context` | the duplicated segment already sits next to a copy of itself in the reference (an expansion of an existing tandem array, never an ITD) |
| `tx`, `exons`, `region`, `coding_bp`, `frame`, `cdot`, `effect` | the annotation against the gene's transcript: transcript, exons touched, region (exonic, intronic, exon+intron, ...), coding bases affected, frame, HGVS-like c. notation, predicted effect; empty when not annotated |
| `call` | the first of these tests the event fails, in this order, else `PASS` (`ITD` in the hidden prototype-compatible mode, `--w5-compat`): `below_floor` (`footprints` under `--min-footprints`, default 4), `below_min_len` (`sv_len` under `--min-len`, default 3; not tested in the prototype-compatible mode), `repeat_expansion` (`repeat_context`), then, for a `DEL`, `COMPLEX` or `DUP` event that passed those (not an `INS`, and not in the prototype-compatible mode), the background floor (`background_*`, below): `af_na` (no allele fraction; in the code's words, an event that cannot be measured cannot be told from the background) or `below_background` (`af` under this event's `background_floor`). Without `--reference-kmers` no allele fraction is measured, so every such `DEL`, `COMPLEX` or `DUP` event is `af_na` and only an `INS` event can be `PASS` (`tests/sv.rs`) |
| `tier` | for a `PASS`/`ITD` event: `coding` (`region` `exonic` or `exon+intron`, with `coding_bp` above 0) or `noncoding`; empty otherwise |
| `class`, `sv_len` | `DUP`, `DEL`, `INS` or `COMPLEX`; the event's length (duplicated, deleted or inserted bases; for a deletion-insertion the larger) |
| `bp1_chrom`, `bp1_pos`, `bp1_retained` | the first breakend: chromosome, `b1`, and `left` (the sequence before it is retained) |
| `bp2_chrom`, `bp2_pos`, `bp2_retained` | the second breakend: chromosome, `a1`, and `right` |
| `n_junction_kmers`, `n_left_kmers`, `n_right_kmers`, `n_span_kmers` | k-mers chosen for the allele-fraction count: across the join (genome-absent), across each boundary (genome-unique), across the whole event (short DUP and INS only); NA when not measured |
| `junction_fragments`, `left_fragments`, `right_fragments`, `span_fragments` | distinct read names (copies not collapsed) among the calling reads that carry any k-mer of each set, from one more pass over the BAM; `NA` on an event that was not called before the background floor, and on every row without `--reference-kmers` |
| `af`, `af_method`, `af_note` | the allele fraction (DUP: junction / max(left, right); DEL, COMPLEX: junction / (junction + max(left, right)); INS: junction / (junction + span)), the estimator used, and why it is NA or flagged |
| `background_n`, `background_mean_af`, `background_floor` | the class's background floor, from this sample alone. Among the class's events that passed every other test, those with a measured AF below 0.25 (`GERMLINE_HALF`, half the heterozygous germline fraction, which in the code's words a diploid germline event does not reach except by noise) are its background: `background_n` is how many and `background_mean_af` their mean AF, on every row of the class (0 and `0.0000`, not NA, when there are none). With the background AF modelled as exponential, the floor is the AF above which fewer than 0.1 background events are expected (`EXPECTED_BACKGROUND`): `mean x ln(n / 0.1)`, never below 0, and 0 with no background; the mean, not the median, because (the code's reason) the background is heavier-tailed than an exponential, so a floor from its centre sits well below the tail it must clear. `background_floor` is the floor this event was compared with: when the event is itself background (AF below 0.25), the floor of the background without it, since otherwise a real event below that fraction in a thin background would raise its own floor over itself; else the class's floor. `background_floor` is NA on an event that was not compared (not a candidate, or `af_na`); all three are NA for `INS`, which is not floored, and on every row in the prototype-compatible mode |
| `af_flag` | `low_af` for a `PASS` event with a measured AF below half the heterozygous fraction (somatic, subclonal or a recurrent artefact), else empty |

