# The default configuration

This document names kintsugi's default configuration, what it assumes about its
inputs, and where the boundary sits between the default configuration and a non-default one. The terms of art it uses (the walls, the junction interval, the junction
gate, the representative junction, recruits, independent molecules, and verdict names such as
`shortarm`, `nobreakpoint` and `wall_na`) are defined once in [GLOSSARY.md](GLOSSARY.md); how a
BAM becomes calls is [ARCHITECTURE.md](ARCHITECTURE.md).

## The configuration is the defaults

A default invocation passes **inputs and outputs only**:

```
kintsugi fusions \
  --bam <sample.bam> \
  --index <fusion_index.duckdb> \
  --reference-kmers <reference_kmers.duckdb> \
  --reference-positions <reference_positions.duckdb> \
  --reference <reference.fasta> \
  --output <calls.parquet> [output flags...]
```

Every verdict-affecting parameter has its value as the built-in default.
There is no profile to select and no flag to remember (`--require-artifact-fingerprints`,
the artifact-identity gate, is on by default too: see the note below). **An argument list that changes a default is, by
definition, not the default configuration.** The WDL
(`wdl/kintsugi_fusions.wdl`) declares the same values as its own input defaults and
passes them explicitly (a duplicated-defaults design: if a binary default ever moves,
the WDL must move with it — its flag-scrape tests catch renames, and `src/wdl_drift.rs`
fails the test suite (`cargo test`, which CI runs) when a WDL default differs from the CLI
default of the flag it drives, or when a flag documented as CHANGES CALLS has no WDL input,
unless the difference is on its allowlist with a reason),
so leaving its inputs unset yields the default configuration.

Two tests hold the defaults, in different ways. `the_call_changing_defaults_are_pinned`
(tests/integration.rs) pins the default of each call-changing flag it lists, so changing one
fails it; the test's list is the authority. `wdl_defaults_match_the_cli_or_are_allowlisted`
(src/wdl_drift.rs) holds every input the fusions WDL drives equal to the CLI default of its
flag, or allowlists the difference with a reason (no call-changing difference may be
allowlisted), and fails when a flag documented as CHANGES CALLS has no WDL input (one
experimental flag is excepted, with its reason). A WDL-driven default changed in `src/cli.rs`
alone fails it; changed in both the CLI and the WDL it passes, and the change shows only in the
diff. `--require-breakpoint`, which no WDL input drives (it is allowlisted as unexposed, with
its reason), is held by the first test.

Notes on specific inputs:

- `--reference-kmers` is required in the default configuration. It is what arms the
  second pass (on by default whenever the filter is supplied), contig novelty
  disclosure, and the genome-novel k-mer machinery. At the defaults a run without it stops at
  startup: `--seed-novel-first`, `--marker-metrics` and `--marker-support`, each on by default,
  need the filter and refuse without it. A run that turns those three off proceeds without the
  second pass (off, said once in the log at INFO level), breakend chaining and breakend naming
  (both off with no message); provenance records each as resolved (`second_pass`, `breakends`,
  `breakend_names`). Such a run is a reduced caller and not the default one.
- `--reference-positions` is required whenever `--reference-kmers` is. Breakend chaining (the
  `bridged` call class) is on whenever the filter is supplied, and its default k-mer placement
  reads the positions sidecar; a run with the filter and without the sidecar stops at startup
  and names the sidecar and the `--breakends false` opt-out. It never skips a call class
  silently and never falls back to the aligner's split reads on its own.
- Every call class is on whenever its inputs are present, **whatever outputs are requested**:
  breakend chaining (`bridged`) and breakend naming (`named_breakend`) with
  `--reference-kmers`; each then also needs `--reference` and `--reference-positions`, and a
  run missing either stops at startup rather than drop the class. Which outputs a run
  asks for never changes which calls it makes. `--breakends false` and
  `--breakend-names false` change a default, so a run passing either is outside the default configuration.
- Every call of every class is a row of the calls parquet (and TSV), one row per gene pair;
  `call_classes` lists every class that found it (docs/OUTPUTS.md).
- **A bridged call is two read-supported breakends plus a reference-based inference.** What
  the reads establish is two single-gene junctions — one in each partner gene, each carried by
  its own independent molecules — whose foreign tails place on one chromosome within
  `--bridge-max-span`, facing each other. What the call adds is an inference: that one
  derivative carries the reference sequence between the two placements. No read spans that
  segment, so its sequence and length (`bridge_span`, `KS_BRIDGE_SPAN`) are the reference's,
  not observed in the sample; no molecule links the two arms; the bridged route does not
  determine 5'/3' order; and an arm placed by sequence (`placement` = `partner-seq`) was
  checked unique only inside its partner's window, not genome-wide. Such arms do not occur in
  the default configuration: the sequence route runs only when the experimental
  `--bridge-min-verified-arm-molecules` is set above its default, `0`, which its `--help` calls
  unsafe as a general search and the WDL does not expose. Sign-out language for a
  bridged call should say so — e.g. "two junctions observed (GENE_A, GENE_B), consistent with
  an insertion-bridged GENE_A/GENE_B fusion; the inserted segment is inferred from the
  reference and was not sequenced across" — rather than describe the bracketed segment as
  sequenced. The report states each bridge's observed and inferred parts, and the VCF's
  `##kintsugi_bridged=` header line states what every bridge-arm record (`KS_TYPE=bridge_arm`)
  asserts (docs/VCF_OUTPUT.md, "What a bridged record asserts").
- **In the VCF (`--vcf-output`), only `FILTER=PASS` records are calls and reportable.** Every
  other record is a candidate the caller judged, with its reason in `FILTER`: every rejected
  junction (placed from its walls) and every placed named-breakend tail that was not named is
  written beside the calls, so a reviewer can tell a candidate the caller saw and rejected from
  one it never saw. Except: a placed tail whose partner's first base lies within 2 kb of the
  wall or inside the gene's own padded body (a local event), or in no panel gene's body, gets no
  row and no record (the 2 kb is `LOCAL_MAX_DIST` in `src/fusions/named.rs`, the breakend
  path's value; the source comments call a placement that close a local event, in
  `breakends.rs` an insertion allele or a messy locus, and record no reason for the value 2,000,
  nor for the body's 1 kb pad, `BODY_PAD`); those are counted in qc.json
  (`breakend_name_placed_local_or_own`, `breakend_name_placed_not_panel`; audit 7 C7-050, they were logged only). **Select `FILTER=PASS` (`bcftools view -f PASS`), as for other callers'
  VCFs**: every downstream consumer — annotation, LIMS import, reporting — must, and one that
  treats every record as a call will report rejected candidates. The PASS records are the same
  bytes as the VCF carried before it carried rejected ones (docs/VCF_OUTPUT.md, "Filtered
  records"). `--vcf-pass-only` (WDL `vcf_pass_only`, default false) writes the calls' records
  alone. **A PASS call none of whose junctions passes the per-junction spanning gate
  (`--min-junction-spanning-molecules`) is written with `FILTER=junction_span`, not `PASS`**, through its
  representative junction, in both modes (as in v0.1.25). The gate counts the junction's
  independent molecules, second-pass recruits included (the junction TSV's `n_independent`),
  which is the count the contig verdict's support floor, `--min-contig-molecules`, reads
  ([GLOSSARY.md](GLOSSARY.md), junction gate). At the defaults, both 3, every junction
  whose own verdict is PASS clears the gate, so `junction_span` arises only when
  `--min-junction-spanning-molecules` is set above `--min-contig-molecules`. A PASS-only filter therefore
  drops such a call from the VCF: the calls TSV/parquet (and, later, the sign-out record) is the
  deliverable that lists it, and must be the one a report is built from. The parquet, the deliverable of record,
  is unchanged.
- `--reference` **CHANGES CALLS** and is part of the default invocation above. Breakend
  naming (the `named_breakend` class, on whenever `--reference-kmers` is given) and breakend
  chaining require it: a run without it stops at startup unless those classes are turned off.
  With `--min-arm-kmer-run` set (the default) it re-measures a junction contig whose weaker
  indexed arm run is under the floor against its two genes' reference windows, which can clear
  `shortarm`: the same run without `--reference` rejects that contig. It is also what each
  junction contig is read against: without it (or without a strand-annotated fusion index)
  `one_locus` is NA and `nobreakpoint` never fires, and no walls are read; the walls set the
  junction interval every spanning count is taken across and key the merging of one
  junction's contigs. It is also required for CRAM input and `--vcf-output`, and enables
  contig anatomy. The anatomy changes no verdict, but it is not output-only: it sets which
  way a contig orients its pair (`partner_order`, so which gene is `gene_a`), and with that
  which junction represents the pair, and a gate-passing junction is a VCF PASS record only
  when its contig decomposed: otherwise it is written as `undecomposed` from its walls, or not
  written at all when it has neither an anatomy nor both walls, and `--vcf-pass-only` drops
  `undecomposed` records.
- `--anatomy-pad` **CHANGES CALLS**: it sets those reference windows (transcript bounds ±
  the pad), so a different pad can clear or keep a `shortarm` verdict. It stays at its default
  (the WDL's `anatomy_pad`), and it is in the provenance record.
- Every flag whose `--help` says CHANGES CALLS is listed under the `--help` heading "Call
  classes and call-changing inputs (CHANGES CALLS)", never under "Diagnostic / emit-only
  outputs"; `src/wdl_drift.rs` enforces both and holds each such flag to a WDL input, but one
  it allowlists as unexposed (`UNEXPOSED`): `--bridge-min-verified-arm-molecules`,
  experimental and off by default, which the pipeline therefore always runs off, and
  `--require-breakpoint`, on by default (`false` turns the `nobreakpoint` rejection off), which
  the pipeline always runs at its default; its default is pinned by
  `the_call_changing_defaults_are_pinned` (*change after v0.1.29:* it was under "Options"
  without the CHANGES CALLS label, and no test held its default).
- `--skip-version-check` is not part of the default configuration. The flag exists for
  research use against historical indexes; the version gate exists precisely so a
  run cannot silently pair a binary with an index built by a different
  version's rules.
- `--threads` stays at its default of 1 (see Determinism).
- `--require-artifact-fingerprints` is part of the default configuration and ON by default,
  in the binary and in the fusions WDL (whose `require_artifact_fingerprints` input defaults to
  **true** and passes its value). `--require-artifact-fingerprints false` turns it off, for older
  artifacts; a run with it off, on the command line or in the pipeline, is outside the default configuration. It
  changes no call; it refuses a run whose artifacts cannot be identified, including one whose
  bases cannot be checked against `--reference` (see Artifact identity). Runs in the default configuration therefore
  need the index, the reference k-mer filter and the positions sidecar built by v0.1.24 or later
  (fingerprint schema 2).

## Artifact identity

Every artifact the `build-*` commands write carries a **build fingerprint** in its `meta`
table: SHA-256 over the artifact kind, the assembly it was built on and every build parameter,
with the
builder version (for the index: k, `--min-gene-kmers`, the `--genes` panel file and the
annotation by content digest, `--panel-unique-genes`, genome uniqueness and max copies, the
edit-distance filter, gene padding, whether the FASTA holds primary contigs only, a digest of
the gene table written, and any `--allow-empty-genes` waiver with the panel genes that ended
empty). The assembly is every contig of the FASTA's `.fai` by name, length and **sequence
digest**, kept in an `assembly_contigs` table: the SAM `M5` of the contig (MD5 of its sequence
uppercased, with whitespace and line breaks removed and N and the other IUPAC codes kept), the
digest Picard `.dict` files and CRAM headers record. Soft-masking is annotation and does not
change it; hard-masking (N) does; re-wrapping or re-heading a FASTA does not. This is fingerprint
schema 2; schema 1 (v0.1.18 to v0.1.23; v0.1.17 and earlier stamp no fingerprint) bound names
and lengths only. At load,
`kintsugi fusions`:

- recomputes each fingerprint from the stored contigs and parameters and refuses one that does
  not match: an edited or damaged parameter, meta row or contig list (and, for the filter and
  the positions sidecar, a free meta row that differs from the fingerprinted parameter, C7-080).
  It does not re-hash the gene or k-mer tables themselves, so an edit confined to a table row is
  not caught by this check (audit 7 C7-092);
- refuses a definite assembly mismatch between any two of the index, the filter, the positions
  sidecar, `--reference` (its `.fai`) and the BAM header's `@SQ` lines: a contig both name with
  different lengths, or, where the naming differs (`1` against `chr1`), a nuclear contig whose
  lengths differ once `chr` is removed. A primary-only artifact against a full header is
  consistent. FASTQ and unaligned input have no `@SQ` and are not compared;
- digests every contig of `--reference` on every run (in parallel per contig over `--threads`;
  no `.dict` and no digest cache is trusted in its place, since the point is the bases this run
  reads) and refuses a contig that two of the artifacts, `--reference` and the BAM header's
  `@SQ M5` tags name with the same length and different bases: an analysis set against a full
  set, a hard-masked, edited or substituted copy. A BAM header without `M5` is disclosed as not
  compared; reading it is identity, not alignment use;
- refuses inputs that name the same genome differently (`1` against `chr1`, lengths agreeing
  once `chr` is removed): every lookup joins on the contig name, so the named class, the VAF and
  the reference rescue would be silently empty;
- refuses inputs that share no contig name at all, even with `chr` removed, where the run joins
  them by name: the positions sidecar against any other input, and any artifact against
  `--reference`. A sidecar built from a differently named FASTA would place tails on contigs
  `--reference` does not hold, or leave the named-tail certificate nothing to scan. That includes a
  BAM header sharing no name with the positions sidecar. A BAM header sharing no name with the
  fusion index or the k-mer filter, and the index against the filter, are only warned about
  (`--reference`, when given, is compared with each of them), although the index's gene
  chromosomes must be in the BAM header, which a header of another naming fails. Earlier text here
  said a BAM header sharing no name with any artifact was only warned about (audit 7 fix review
  F3-3). *Change after v0.1.26 (audit 7
  D4-2):* every such pair was a warning. Separately, with breakend naming on, a `--reference`
  with no nuclear primary contig (chr1-22, X, Y or 1-22, X, Y) is refused at startup, and so is
  a positions sidecar whose contig table is empty: the certificate scans the primary contigs,
  and with none it would pass every tail on an empty search;
- refuses a BAM header or `--reference` that lacks, under the same name, a chromosome the
  index's gene table names. This covers an index built before contig lists were recorded. A
  primary-only index against a full header passes;
- with `--vcf-output`, refuses a positions sidecar that places tails on a nuclear primary contig
  `--reference` lacks: the VCF writes each record against `--reference`, so a placement there
  could not be written. Only the contigs the sidecar places on are compared (its build FASTA's
  nuclear primary contigs), so unplaced or decoy contigs in that FASTA are not a mismatch;
- refuses a reference k-mer filter or positions sidecar whose `meta` rows that configure every
  lookup (the filter's `kmer_size`, `n_hash` and `m_bits`; the sidecar's `kmer_size` and
  `sample_mod`) differ from the fingerprinted build parameters of the same name, and a filter
  whose `m_bits` is not a whole number of 64-bit words. These rows sit outside the fingerprint,
  so without the check an edited row would pass identity and change every answer;
- with `--require-artifact-fingerprints` (the default), refuses a positions sidecar built at any
  sampling stride but the default one (`sample_mod` 4, the default): which short foreign arms
  place depends on the stride. A run with the gate off warns once. Provenance records the stride
  (`reference_positions_sample_mod`). Even at stride 4 a short foreign arm (about 40 bases or
  fewer past the wall) can go unplaced and so cost a bridged call; the stride never misplaces
  an arm (known limitation: docs/ALIGNMENT_FREE_BREAKENDS.md, "Known limitation: short arms");
- refuses breakend naming and breakend chaining on a fusion index without gene strands (a legacy
  index, reachable only with `--skip-version-check` or an edited file): chaining's panel-overlap
  demotion needs the gene spans only a stranded index loads;
- refuses a missing fusion index by name, and opens the index read-only, so a read-only index
  file loads and two runs can share one index;
- keeps refusing a k-mer size mismatch, and a fusion index built by another version unless
  `--skip-version-check`;
- discloses, and never checks, the git commit and dirty flag of the binary that built each
  artifact (`builder_commit`, `builder_dirty` in its `meta`, stamped beside the fingerprint but
  outside it): an artifact built by another commit of the same version loads, and the run says
  which commit built it. An artifact stamped before these were recorded reads `unrecorded`;
- refuses an artifact built before fingerprints under the default gate; with
  `--require-artifact-fingerprints false` loads it with one warning per artifact ("has no build
  fingerprint; identity cannot be checked"), records it as `unverified` in provenance, and still
  compares a legacy positions sidecar's contig list;
- refuses an artifact fingerprinted under schema 1 under the default gate; with the gate off
  loads it with one warning ("carries no per-contig
  sequence digests"): its parameters and contig lengths verify, its bases cannot, and provenance
  records its content as `unverified`. An artifact
  is never given digests after the fact: a FASTA named today does not prove what it was built
  from, so the remedy is a rebuild.

`kintsugi genotype --reference` digests the reference the same way, records it in its TSV
header, and refuses a BAM header `@SQ` line that names one of its contigs at another length or
with another `M5`.

The builder version and commit, fingerprint (or `unverified`), assembly, sequence content (or
`unverified`) and build parameters of each artifact, `--reference`'s and the BAM header's
content, the outcome of the assembly and content checks, and one digest over every contig
compared, are in the provenance record (docs/OUTPUTS.md) and the HTML report's provenance block.

## The fusion index recipe

`wdl/kintsugi_build_fusion_index.wdl` builds this recipe by default. Its defaults differ from
the `build-fusion-index` CLI defaults, which build a minimal index with no genome scan;
`src/wdl_drift.rs` fails the test suite when an index-WDL default equals neither this table nor the
CLI default. The panel gene list and the panel-unique gene list are required inputs with no
default: a panel choice belongs to the deployment, not the tool, and this repository names none.
Pass `panel_unique_genes = ""` to exempt no gene from the genome filters.
`gene_padding` widens each gene's k-mer window by up to 150 bp on each side (one read length:
a read wholly in the flank still counts for the gene), stopping at any other annotated gene's
body, panel gene or not, so a neighbour's breakpoint is never reported as the panel gene's.
The build's gene-stats TSV reports each gene's pad per side and the genes that stopped it.
*Change after v0.1.27 (audit 7 C7-022):* the pad ignored the annotation and annexed
neighbouring gene bodies; indexes built before it carry no `gene_padding_clip` build parameter.

A gene in the panel-unique list is kept on panel-uniqueness alone: its k-mers are in no other
panel gene, but they may occur many times in the genome (a gene embedded in a tandem repeat).
A call on such a gene names the gene with the same certainty as any other, but its locus is not
placed: the breakpoint written for that arm is the annotated copy's coordinate, and the bases
could come from any copy of its sequence. Every output says so when a junction's arm carries no
genome-unique k-mer: the junction TSV's and calls TSV's `panel_unique_arm`, the VCF's
`KS_PANEL_UNIQUE`, and a "locus ambiguous" flag on the report's call card. Reads from copies of
that sequence outside the panel count as that gene, so a partner joined to another copy is
reported as a fusion of that gene. *Change after v0.1.27:* these calls were not marked.

| WDL input | `build-fusion-index` flag | value |
|---|---|---|
| `kmer_size` | `--kmer-size` | `23` |
| `min_gene_kmers` | `--min-gene-kmers` | `1` |
| `genes` | `--genes` | `required` |
| `check_genome_uniqueness` | `--check-genome-uniqueness` | `true` |
| `max_genome_copies` | `--max-genome-copies` | `1` |
| `edit_distance_filter` | `--edit-distance-filter` | `1` |
| `gene_padding` | `--gene-padding` | `150` |
| `panel_unique_genes` | `--panel-unique-genes` | `required` |
| `allow_empty_genes` | `--allow-empty-genes` | `""` |
| `filter_to_primary_contigs` | `—` | `true` |

`filter_to_primary_contigs` has no `build-fusion-index` flag: the workflow first restricts the
FASTA and the annotation to primary contigs (1-22, X, Y, M/MT, with or without `chr`) with
`kintsugi filter-primary-contigs`, from the same image and binary as the build, so the filter's
code is versioned with the caller. It picks each annotation row's chromosome column with the
index builder's own layout code. The resulting index's fingerprint records
`fasta_primary_contigs_only`, with the same definition of a primary contig. That definition
keeps chrM. The positions sidecar and the named-tail certificate use another one, the **nuclear
primary contigs** (1-22, X, Y; no chrM): the sidecar's k-mers are unique among those contigs,
and the certificate's "every other place in the genome" means those contigs, never chrM.
`allow_empty_genes` is empty in the recipe: no panel gene is waived.
`edit_distance_filter` is a Hamming filter despite its name: `1` removes a candidate k-mer one
base SUBSTITUTION from any reference k-mer, not one an insertion or deletion away, so a read
from a locus one indel from the candidate, carrying the opposite indel error, can still spell it
(audit 7 C7-081).

Every `--genes` panel gene must reach the index with at least one k-mer: a gene without one is
uncallable, and no output can tell it apart from a gene without supporting reads. A listed name
that no annotation record carries fails the build before any work. A gene that loses every k-mer
(to another panel gene sharing its sequence, as a gene annotated on both X and Y can, or to the
uniqueness, edit-distance or `--min-gene-kmers` filters) fails it at the end. Both errors name
the genes. `--allow-empty-genes G1,G2` waives exactly the genes it lists; the build then warns,
and its fingerprint records the waiver (`allow_empty_genes`) and the genes that did end empty
(`out_empty_panel_genes`).

## Determinism

With `--threads 1` (the default), identical inputs and parameters produce
**byte-identical outputs** — the calls parquet, calls TSV, junction TSV, contigs
FASTA, HTML report, and provenance sidecar — with one labelled exception: `run_resources`, the
record of what the run cost (wall time, peak memory, threads), in the QC JSON and the copy the
HTML report embeds, varies between reruns by design, and the byte-identity tests set it aside
(*change after v0.1.28*; docs/OUTPUTS.md, QC JSON). The run record's manifest hashes those two
files as written, so its entries for them inherit the same variation (*change after v0.1.30*). This is measured, not aspirational:

- Outputs deliberately contain no hostnames or other run-environment residue. The one
  timestamp is the HTML report's run time: the system clock's, unless `SOURCE_DATE_EPOCH` is
  set to an integer (seconds since 1970-01-01 UTC), which fixes it. The HTML report is
  byte-identical between runs only with that variable set, and then differs only in its embedded
  `run_resources` (above). Apart from the timestamp and `run_resources` an output is a function
  of inputs and parameters alone.
- The integration suite runs the caller twice, as two separate processes (the standard hash
  maps are seeded per process), under the defaults (every call class on: the
  reference, the k-mer filter and the positions sidecar given) with `--threads 4` and every
  output requested, on a fixture with pair, bridged and named calls, and asserts that every
  file it writes, the HTML report included, is byte-identical (`tests/call_rows.rs`,
  `every_output_is_byte_identical_across_processes_under_the_defaults`). A passing run
  shows identity on that fixture only: it passed at v0.1.28 with the recruit-order dependence
  below present. What it does not cover (audit 7 C7-092): it runs
  `--threads 4`, not the default `--threads 1`, and it requests `--kmer-hits-output`, which runs
  the breakpoint pass serially, so the parallel breakpoint scan is not compared there; it asserts
  only that the fixture makes at least one PASS call. `--threads 1` run-to-run identity is
  asserted by `outputs_are_byte_identical_run_to_run_and_across_threads` (two runs at
  `--threads 1`, every file it requests byte for byte), which does not request the HTML report;
  no test compares the HTML report at `--threads 1`.
- Serialized map structures use ordered containers; the one historical leak
  (report JSON map key order) was found by exactly this byte-diff and fixed.

*Change after v0.1.28 (audit 8 G3-1):* at v0.1.28 identical runs were not guaranteed
byte-identical, at `--threads 1` or at any other thread count. The second pass counted a
contig's credited recruits (FUSION_FILTER.md, `n_recruited`) as molecules by a greedy walk in
the iteration order of a standard hash map, whose seed changes with every process, over a copy
test that is not transitive (an untagged recruit matched any tag, and two tags one base apart
matched), so the count, and with it the min-recruits floor, the support count and, where
credited recruits extend the contig, the contig sequence, could differ between runs: ten
identical `--threads 1` runs of one synthetic fixture gave `PASS` five times and `lowfrag` five
times (documentation audit A1-3). The count is now order-free (`recruit_molecules`: connected
groups by exact tag anywhere and by place and tag), pinned by `tests/recruit_recount.rs`
(`tied_recruits_give_one_answer_on_every_run_and_in_any_order`).

`--threads` above 1 is not part of the default configuration. Assembly input is a serial stream at every thread
count, so threads do not reorder it. The one thread-dependent order is in the breakpoint pass, which feeds the
breakpoints TSV, the junction TSV's `bp_*_modal_n`, the VAF anchor and the report, and no
verdict. At `--threads 1` it reads the evidence in BAM order; above 1 it reads one evidence
shard per reference contig (longest contig first, then the unmapped records) and concatenates
them in that order, so a pair's reads reach it in a different order. The statistics it reports
are medians and counts (the breakpoints TSV's `breakpoint_a`/`breakpoint_b`, `bp_*_n`,
`bp_*_modal_n` and `n_spanning_reads`): each sorts or counts its inputs, so none depends on that
order. The per-side standard deviation is computed in test builds only and no output carries it.
One floating-point comparison is left: when a pair's 5'->3' orientation is unknown, two standard
deviations decide which edge of its single-gene reads (reads of its fragments that carry one
gene's k-mers) faces the junction, their alignment end when the spread of the ends is `<=` that
of the starts and their alignment start otherwise. It reads only the reads whose records lie on
one reference contig (the gene's chromosome), which lie in one shard and arrive in file order at
every thread count, so it is thread-count independent too. (Audit 7 C7-093, and this section
until the documentation audit, said this comparison could differ between `--threads 1` and a
higher thread count.) Equivalence with `--threads 1` is tested
on small synthetic fixtures only, not at scale: `tests/call_rows.rs`
(`outputs_are_byte_identical_run_to_run_and_across_threads`) runs `--threads 1` and
`--threads 4` with `--reference`, the reference k-mer filter and the positions sidecar on a
fixture with pair, bridged and named calls (so breakends, naming and the certificate run), and
asserts the calls TSV and contigs FASTA byte-identical, the VCF identical apart from its
`##kintsugi_threads=` line, and the parquet rows identical; `tests/integration.rs`
(`fusions_threads_byte_identical`) asserts the calls TSV and breakpoints TSV byte-identical on
a pair-path fixture.

`build-fusion-index` is deterministic too: two builds from the same inputs and parameters write
the same `genes`, `kmers`, `kmer_positions`, `meta` and `assembly_contigs` rows in the same order,
and so the same build fingerprint, whatever the `--threads` value. Genes are numbered by
chromosome in a fixed order (1-22, X, Y, M, then any other name by name; with or without `chr`),
then start, end and name, never by hash-map order, by the order of the annotation's rows, or by
the order the FASTA lists its chromosomes in. The gene number matters because it is the caller's
tie-breaker wherever two genes score equally, and a junction contig is stored with its
lower-numbered gene first. *Change after v0.1.28 (audit 7 C7-062):* the outputs no longer show
the stored order: a junction contig is written 5'->3' wherever its junction reads a 5' partner
(the contigs FASTA's `orientation`), so `contig_strand`, `junction_offset`, `KS_CONTIG` and the
contigs FASTA do not depend on gene numbering there; a contig with no 5' partner is written as
stored (`orientation=index`).
*Change after v0.1.27 (audit 7 C7-062):* chromosomes were taken in FASTA order, so the same genome
with its chromosomes reordered built an index that wrote the same junction on the other strand.
For a FASTA already in 1-22, X, Y, M order (GRCh38 as distributed) the numbering is unchanged.
The VCF's `##contig` lines, and so its record order, still follow the reference, as the VCF
specification requires. An index built before this rule numbered GenePred/refFlat genes in
hash-map order; it is read as it is, so calls made on it do not change, but a rebuild of it
numbers its genes in the canonical order and gets a new fingerprint.

## Provenance

Every run stamps its identity into the deliverable of record:

- The calls parquet carries `kintsugi.*` key-value metadata: caller version, every
  verdict-affecting parameter **as resolved** (not as typed), and the input file
  identities. Readable with any parquet tool.
- The same record is written as `<stem>.provenance.json` beside the parquet (`--output` with its
  `.parquet` ending replaced: `calls.parquet` gives `calls.provenance.json`; OUTPUTS.md, "How output files are
  named").
- Both name the sample (`sample_id`, where it came from, and every `@RG SM` the BAM header
  gives), on a run with no calls too, so a negative result is tied to its specimen by the
  deliverable of record; the QC JSON carries `sample_id` likewise.

An output file is therefore auditable without access to the invocation that
produced it.

## Non-default configurations

Flags other than input/output selection exist for research and development. They
are not part of the default configuration; the ones that can move verdicts say
"CHANGES CALLS" in `--help` and are listed under its heading "Call classes and call-changing
inputs (CHANGES CALLS)", the verdict thresholds (`--min-contig-molecules` and the others) among
them, `--require-breakpoint` included (*change after v0.1.29:* it was listed under "Options"
without the label). *Change after v0.1.28:* the verdict thresholds carried no label and sat
under "Options" (documentation audit A1-14). The rule is mechanical: if a flag changes a
verdict-affecting value away from its default, the run is outside the default configuration.

Two classes are safe to add to a default invocation:

- **Emit-only outputs** (additional TSVs, the HTML report, evidence BAM, etc.) —
  each is documented as emit-only and never moves a verdict.
- **`--sample-id`** — labeling only.

Capabilities that were built, measured to be unsafe, and REMOVED (rather than left
as flags) are documented where they lived; the codebase deliberately does not carry
switches whose only documented property is that they weaken a safety gate. One experimental
switch comes close: `--bridge-min-verified-arm-molecules` (off by default, `0`) turns on the
`partner-seq` placement route, which its `--help` calls unsafe as a general search (it also
places background arms whose straddles match a partner's window by chance) and keeps for a
straddle whose foreign end is unique sequence. And `--bridge-min-partner-molecules`, whose route
(partner corroboration from the aligner's `SA` tags) was removed, is still accepted so existing
workflows parse; it has no effect beyond a warning.

## Inputs the method assumes

- One sample per BAM/CRAM. A header whose read groups name more than one sample is refused
  unless `--sample-id` names the sample (provenance then records the header's names), and so is
  a header that names none (no `@RG` line with `SM`) unless `--sample-id` names it; a sample
  id that is empty or holds a tab, line break or other control character is refused.
  `kintsugi genotype` and `kintsugi extract-gene` follow the same rules (the sample is the
  header's one `@RG SM`, never the file name or the first of several); genotype's FASTQ input
  needs `--sample-id`, and the genotype WDL always passes it.
- Paths of one run's outputs that differ only in letter case are refused on every filesystem
  (on a case-insensitive one, the macOS and Windows defaults, one would replace the other).
  These argument checks, the artifact identity checks (see Artifact identity) and the loading
  of the fusion index, the reference k-mer filter and the positions sidecar run before a
  `--fastq` input is imported, so a run they refuse copies no reads (*change after v0.1.28,
  audit 8 G4-5:* the identity checks and the three loads ran after the import). `--second-pass
  true` and `--fusion-novel-kmers-output` without `--reference-kmers` are refused among them
  (*change after v0.1.29:* the first was refused only after pass 1 and assembly, and the second
  wrote an empty file).
- UMI-consensus BAM/CRAM (the duplicate/family semantics of the evidence counters
  are calibrated for consensus reads; raw-read input is outside the default configuration).
- **Consensus input that is not duplicate-marked.** Calling is alignment-free: k-mers and
  assembly only. By default the input filter honours upstream duplicate marking (SAM flag
  0x400), which is derived from aligned positions (the aligner's placements of each read and
  its mate); it is the one alignment-derived signal Kintsugi uses. On UMI-consensus input each
  record is already one molecule, so that input must not be duplicate-marked: a marked
  consensus record is a molecule no calling step sees. Each run reports how many records it
  skipped for the flag (qc.json `n_duplicate_flagged_skipped`, always written, 0 included); on
  UMI-consensus input that was not duplicate-marked the count is 0, so the calls do not depend
  on alignment. When the count is not 0 and the input carries UMIs (asked of every record pass
  1 read, the skipped duplicate-flagged ones included, so it holds even when every UMI-tagged
  record is flagged and qc.json `umi_source`, which counts calling records only, says `none`),
  the log warns, names the count and points to the flag below.
  The warning changes no call; a run that warns is outside this contract, and the fix is to
  rerun on input without duplicate marking. On input without UMIs the count is only logged
  (skipping marked copies is then the point).
  `--keep-duplicate-flagged` (OFF by default) removes the dependence: duplicate-flagged records
  are calling reads (secondary, supplementary and QC-fail records are still skipped), and
  copies are then grouped by Kintsugi's own molecule identity (UMI tag + contig-space
  footprint; [GLOSSARY.md](GLOSSARY.md), independent molecules). The support count takes the
  smaller of the footprint count, in which copies at one place (both ends within 2 bases) count
  once whatever their tags, and the count of distinct tags, compared exactly, plus untagged
  molecules; so copies at one place whose tags differ by one base still count once there. The
  duplicate ratio (`dup_ratio`) and the second pass's recruit count merge tags one base apart at
  one place. The VAF pass is the exception to the flag: it skips duplicate-flagged records with
  or without it, because it counts fragments by read name and has no molecule identity (admitting
  the copies would count one molecule several times in both support and depth). It CHANGES CALLS,
  so a run with it on is outside the default
  configuration; provenance and
  qc.json record it (`keep_duplicate_flagged`), and qc.json counts the duplicate-flagged records
  it admitted (`n_duplicate_flagged_kept`). The HTML report's Sample QC panel shows both counts
  and the flag.
- **Unmapped records are calling reads.** Calling reads no alignment field, so a primary record
  that is unmapped (flag 0x4) is scanned, assembled and counted like any other; only secondary,
  supplementary, QC-fail and (by default) duplicate-flagged records are not calling reads. FASTQ
  input is scanned the same way.
- **One primary record per read.** The SAM specification requires exactly one primary record
  per read; secondary (0x100) and supplementary (0x800) records are the aligner's other
  placements of it and are legal (never calling reads). Kintsugi groups a fragment's reads by
  name, so two primary records under one read name for the same mate (lanes or files merged
  without unique read names, an input concatenated with itself) would be merged into one
  fragment and support undercounted. Among the records the run collects (pass 1's
  gene-assigned reads, every calling record of a candidate fragment; there is no whole-BAM name
  check) such a collision stops the run with an error naming the read and the mate; fix the
  input upstream. `--allow-duplicate-primary-records` (OFF by default) merges them instead, with
  a warning, and qc.json counts the records merged (`n_duplicate_primary_records`, always
  written, 0 included); provenance and qc.json record the flag. Merging errs both ways: two
  different reads under one name become one fragment (fragment and molecule support
  undercounted), while a record present twice still counts twice wherever reads are counted
  (the calls TSV's `n_spanning_reads` counts the extra record; fragment counts such as the VCF's
  `KS_NSPAN_RAW` count its fragment once; fix review F3-4). A run with it on is
  outside the default configuration. *Change after v0.1.26 (audit 6 C6-047):*
  such records were merged silently.
- **Primary records that keep every base.** A calling record whose CIGAR hard-clips bases (`H`)
  lost those bases before Kintsugi read it, so junction bases among them are never scanned and
  a fusion they carried can be missed. The run counts such records (qc.json
  `n_hard_clipped_records`, always written, 0 included) and warns when there are any. Standard
  aligners hard-clip supplementary records only, which are not calling reads; the warning asks
  for input whose primary records keep every base ([GLOSSARY.md](GLOSSARY.md), hard-clipped
  records).
- **`RX` tags that are UMIs.** Every molecule count takes a record's `RX` tag as its molecule
  tag, so a placeholder `RX` (one value on every record) makes every molecule count at most one
  per tag and understates support on every call. When 20 or more `RX`-carrying calling records
  hold one non-empty value the run warns and qc.json writes the value
  (`umi_source.rx_constant`); the tag is not ignored, and the fix is to remove it from the input
  and rerun. (A read-name UMI that is one value across 20 or more records is taken for a sample
  barcode and ignored instead, `umi_source.read_name_barcode`.)
- **A `--reference` FASTA unchanged since it was indexed.** `--reference` must be a plain FASTA
  (a gzip- or bgzip-compressed one is refused) with its `.fai` beside it, checked at startup.
  The per-run digest (see Artifact identity) reads every contig at the offsets its `.fai`
  records and refuses a contig whose bases do not match them (the FASTA changed after
  `samtools faidx`), naming the contig and the remedy, re-indexing.
- A fusion index built by this binary's own `build-fusion-index` (its builder version and k are
  gated at load), and a reference k-mer filter and positions sidecar from `build-reference-kmers`
  / `build-reference-positions` (format version and k gated at load; the builder version is
  recorded, not gated). Assembly and sequence-content consistency across all of them,
  `--reference` and the BAM header is checked at load from their build fingerprints, which
  artifacts built before fingerprints lack and schema-1 fingerprints carry without per-contig
  digests (see Artifact identity).
- **A reference k-mer filter sized for its consumers.** The filter is built at
  `build-reference-kmers`' default `--bits-per-kmer` (9, also the build WDL's default): the
  smallest size at which a clean junction's novel straddle (22 k-mers at k = 23) keeps an intact
  run of 8 with probability over 99.9%. The 8 is `RUN_FLOOR` (`src/reference_kmers.rs`): the
  run of consecutive genome-novel k-mers the filter's run-reading consumers require before they
  read novelty: the second pass's block (`--second-pass-min-block`), the breakend straddle block
  (`--breakend-min-straddle-block`, which the named route reads too), both 8 (the markers and
  novel-first seeding read single novel k-mers). A smaller filter
  hides junction evidence (a false positive breaks a run); a run whose filter's estimated rate
  misses that budget warns at load, naming the rate, and with `--require-artifact-fingerprints`
  (the default configuration) is refused (*change after v0.1.28, audit 8 G4-1:* it was only
  warned about). *Change after v0.1.27 (audit 7
  C7-025):* the default was 4 bits per k-mer, justified by the chance that every k-mer of a
  stretch is a false positive; at 4 bits a clean
  junction lacks the run about a quarter of the time.
- **CRAM input decoded with `--reference` only.** A CRAM is decoded against a reference, and
  every command that reads one (`fusions`, `genotype`, `extract-gene`, `diagnose-fusion`,
  `experimental sv`) decodes it with the `--reference` it was given, at every place it reads
  the input. A CRAM without `--reference`, or whose header names a contig `--reference` does
  not hold, is refused at startup, before any work. Kintsugi never lets htslib find a reference
  by itself: its `REF_PATH` / `REF_CACHE` lookup is disabled for the whole process (it would
  otherwise reach the header's `UR:` file or, by default, a network service). Supply the FASTA
  the CRAM was written against. *Change after v0.1.26 (audit 6 C6-029):* the main scan used
  `--reference`, but the named-breakend pass, `genotype` and both passes of `experimental sv`
  opened the CRAM with no reference, so htslib looked one up by itself or failed late.
- A complete input file. A BAM that lost whole trailing BGZF blocks (a writer killed or out of
  disk, a copy that stopped at a block boundary) decodes cleanly as a shorter BAM, so every
  command that reads sequencing input (`fusions`, `genotype`, `extract-gene`,
  `diagnose-fusion`, `experimental sv`) checks the format's end-of-file marker before reading
  anything and refuses the file without it: the BGZF end-of-file block for BAM and bgzipped
  FASTQ, the end-of-file container for CRAM 2.1 and 3.x. Formats that define no marker (SAM,
  plain or plain-gzip FASTQ, CRAM before 2.1) are read as given.
- Full libraries when the second pass matters: fusion-evidence extractions cannot
  contain the single-gene junction-crossing fragments the second pass recruits, by
  construction.
