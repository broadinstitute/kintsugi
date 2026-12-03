# Architecture

How a BAM becomes fusion calls, and where each step lives. This is the module map for
`kintsugi fusions` (and the `genotype` follow-up tool); the filter's decision tree has its
own page ([FUSION_FILTER.md](FUSION_FILTER.md)). The terms the diagram uses before this page
explains them (junction-straddling C k-mers and the C table, recruits and their credit, walls
and the junction interval, independent molecules, a reciprocal contig's twin, foreign
fragments, the junction gate, the representative junction, and verdict names such as
`shortarm`, `nobreakpoint` and `wall_na`) are defined once in [GLOSSARY.md](GLOSSARY.md).

## The pipeline, module by module

The stages in the order `detect_fusions()` (`src/fusions/mod.rs`) runs them, with two exceptions:
breakend chaining and breakend naming run on threads of their own beside the stages from the
supporting-reads pass through the second pass, and the final writers are grouped by module (the
code calls them in another order; no output depends on it). A module named on the left holds the
stage; `mod.rs` calls each in turn.

```
                         BAM/CRAM (or --fastq, imported below)
                            │
   src/fusions/mod.rs       │  STARTUP, before any record is read: no output may name an
                            │  input or another output (`run_paths.rs`); the argument checks
                            │  (a call class that is on needs its inputs); the input's
                            │  end-of-file marker (`input_check.rs`); artifact identity
                            │  (`artifact_identity.rs`); the sample (`sample_identity.rs`);
                            │  the fusion index (`fusion_index.rs`), the k-mer filter
                            │  (`reference_kmers.rs`) and the positions sidecar
                            │  (`reference_positions.rs`). Then a --fastq input is imported
                            │  to a temporary unaligned BAM, the run's input from here on.
                            ▼
   src/fusions/scan.rs      │  pass 1: every record → gene assignment by k-mer lookup
                            │  (serial or sharded parallel; evidence spill to temp shards);
                            │  the UMI census and the duplicate-flag and hard-clip counts
                            │  ride the same pass
                            ▼
   src/fusions/pairs.rs     candidate gene pairs; per-read coherence/anchoring rules
                            │  (`measure.rs`, `fragment_support`); --min-supporting-fragments
                            │
   src/fusions/scan.rs      │  the SUPPORTING-READS pass (the "supporting-reads BAM pass"
                            │  of the output flags' help; the code's comments and logs call
                            │  it, and the breakpoint pass below, a "second BAM pass"):
                            │  collect every supporting read per candidate pair, and write
                            │  the evidence BAM (step one), the fragments TSV and the pool
                            │  FASTQ. Not the SECOND PASS below, which recruits.
   src/fusion_insert.rs     read-through clips inferred from mate overlap, applied to the
                            │  collected reads (`assemble.rs`, `apply_insert_clips`)
                            ▼
   src/fusions/assemble.rs  what enters assembly, and what the results mean: assembly
                            │  drivers (`assemble_all`; novel-first seeding with the
                            │  filter), foreign-fragment repooling, then each reciprocal
                            │  sandwich contig's twin, so each join is a junction contig of
                            │  its own (`add_reciprocal_twins`; with --reference)
   src/fusion_assembly.rs   the de Bruijn walk itself (greedy, coverage-resolved,
                            │  tandem-repeat self-loop guard)
                            ▼
   src/fusions/second_pass.rs  recruit junction-crossing fragments pass 1 cannot see
                            │  (junction-straddling C k-mers; credit guard and flood
                            │  cap, one junction-crossing block; min-recruits floor;
                            │  UMI-normalised dedup; credited recruits counted as molecules
                            │  by place and tag, `fusion_junctions::recruit_molecules`) and
                            │  EXTEND contigs with the CREDITED recruits' consensus
                            │  (recounts, floods and sub-floor recruits act nowhere). It
                            │  streams the input once more, and runs before anything
                            │  measures, so every consumer sees one contig set; the
                            │  evidence CREDIT is applied after measurement so organic
                            │  metrics (organic = pass-1 molecules, not recruits) stay
                            │  organic. Default ON with --reference-kmers.
                            ▼
   src/fusions/breakends.rs  breakend chaining, the `bridged` class, and
   src/fusions/named.rs     breakend naming, the `named_breakend` class: each on its own
                            │  thread, started before the supporting-reads pass and joined
                            │  here, after the second pass, with its own passes over the
                            │  input (neither reads anything those middle stages write).
                            │  Chaining clusters breakends, places each foreign arm and
                            │  chains arms into bridged calls (below; the breakends TSV);
                            │  naming places each tail and names its partner when the
                            │  certificate (`tail_cert.rs`) proves it (the named TSV)
                            ▼
   src/fusions/assemble.rs  contig-private markers + fragment labels (`label_all`,
                            │  `fusion_markers.rs`)
   src/fusion_report.rs     read-vs-contig agreement, once per contig and shared, called
                            │  from mod.rs: the reads compete for the pair's contigs
                            │  (`assign_reads_to_contigs`), then each contig's mismatch
                            │  rate (`contig_align_stats`, a verdict input) and flips
                            │  (`contig_flip_stats`, disclosure)
   src/fusions/contig_geometry.rs
                            │  each junction contig's walls, junction interval, `one_locus`
                            │  and `wall_na`, read from its own sequence against the
                            │  reference (`kmer_wall.rs` walks; needs --reference and a
                            │  stranded index). With the second pass, the walls read on the
                            │  contigs as assembled stand, and this reading only discloses
                            │  where extension would have moved them.
                            ▼
   src/fusions/measure.rs   ContigEvidence: everything measured over the molecules that
                            │  claimed a contig — spanning/dedup/footprints/starts/UMIs,
                            │  novelty, marker counts — measured ONCE, shared by every
                            │  consumer. `--marker-support` drops Foreign molecules here,
                            │  before any count is taken. Then the second pass's CREDIT:
                            │  each contig's credited recruits (`n_recruited`) on top.
                            ▼
   src/fusions/assemble.rs  junction calling (`build_junctions`, by the rules of
   src/fusion_junctions.rs  `fusion_junctions.rs`): a pair's junction contigs merged into
                            │  junctions by their walls (or, where a wall is missing, by
                            │  shared spanning molecules), each represented by its complete
                            │  contig with the most independent molecules (the longest when
                            │  none is complete). Then the evidence BAM gains the credited
                            │  recruits (`second_pass.rs`) and the breakend and named
                            │  members (`breakends.rs`), and each pair's fragments no
                            │  junction claimed are counted (`n_unassembled_fragments`).
                            ▼
   src/fusions/scan.rs      │  the BREAKPOINT pass, over the evidence shards: breakpoint
   src/fusion_breakpoints.rs   accumulation (k-mer positions mapped through each record's
                            │  alignment position and CIGAR → estimates; breakpoints TSV,
                            │  the junction TSV's bp_*_modal_n, VAF and report only, no
                            │  verdict) and the k-mer-hits TSV. Each junction's own 5'->3'
                            │  order (`contig_geometry.rs`, `orient`) is read just before.
                            ▼
   src/fusions/anatomy.rs   the shortarm rescue (--reference): a junction contig whose
                            │  weaker indexed arm run is under --min-arm-kmer-run is
                            │  re-measured against its two genes' padded reference windows
                            │  (`arm_ref_runs`), and the verdict takes the better run per arm
                            ▼
   src/fusions/filters.rs   THE verdict: contig_verdict(), one function read by the
                            │  FASTA, the junction TSV and the report, so the scored set
                            │  cannot drift between outputs. `judge_junctions` (mod.rs)
                            │  gives each junction its representative contig's verdict and
                            │  rolls a pair's junction verdicts up into the pair's `filter`
                            ▼
   src/fusions/anatomy.rs   decompose each junction that passes the junction gate against
                            │  its two genes' reference windows (--reference; the same
                            │  windows the shortarm rescue reads). The anatomy changes
                            │  no verdict but is not output-only: it sets partner_order
                            │  (so which gene is gene_a) and which junction represents the
                            │  pair, and a gate-passing junction is a VCF PASS record only
                            │  when it decomposed: anatomy/anatomy_chain/anatomy_detail +
                            │  the report ribbon
   src/fusions/contig_geometry.rs
                            │  each pair's 5'->3' order from its PASS junctions, as their
                            │  anatomies read them (`apply_anatomy`, `orient_pairs`)
   src/fusions/assemble.rs  each pair's representative junction (`representative_junction`,
                            │  ranked by `rank_key`), chosen once and handed to every view;
                            │  a PASS call none of whose junctions passes the gate has its
                            │  representative decomposed too, and the pairs are oriented
                            │  again with that anatomy
                            ▼
   src/fusions/filters.rs   partners relabelled into 5'->3' order
                            │  (`reorient_five_prime_three_prime`, not a filter); then the
                            │  breakpoints TSV (`scan.rs`), one row per listed junction
                            ▼
   src/fusions/emit.rs      one call row per gene pair for every call class (pair,
                            │  bridged, named), then the outputs, each from the numbers
                            │  above (the table below names every writer):
                            │  calls TSV, Parquet (FusionRecord/FilterSet + provenance
                            │  key-value metadata), contigs FASTA + novel-runs TSV (stamps
                            │  the per-contig verdict), seams TSV, Background TSV
   src/fusion_noise.rs      the chimera background (emit-only) and the QC JSON
   src/fusions/vaf.rs       junction VAF (only with --fusion-vaf-output): the one
                            │  measurement that needs an indexed BAM; --reference, when
                            │  given, adds anchored clip realignment (`fusion_vaf.rs`)
   src/fusion_junctions.rs  the junction TSV
   src/fusions/vcf.rs       the VCF: every judged candidate with a position, its verdict
                            │  in FILTER
   src/fusion_report.rs     the HTML report (pileups, markers, flips), reading the SAME
                            │  measurements — looked up, never recomputed
                            ▼
                     calls / contigs / junctions / novel / report, and the rest of the
                     outputs (table below)
```

`src/fusions/mod.rs` is the orchestrator: `detect_fusions()` sequences the passes above
and owns the core read types (`AsmRead`, `ReadHit`).

### What each module decides

| module (under `src/`) | what it decides or does |
|---|---|
| `fusions/mod.rs` | the stage order, the startup checks and the `--fastq` import; `judge_junctions` (each junction's verdict, the pair rollup) and the representative junction's hand-off to every view |
| `fusions/scan.rs` | the passes over records: pass 1, the supporting-reads pass and the breakpoint pass; no verdict |
| `fusions/pairs.rs` | a fragment's gene pair (`fragment_top_pair`) |
| `fusions/measure.rs` | each fragment's support facts (`fragment_support`) and `ContigEvidence`, the per-contig measurements the verdict reads |
| `fusion_insert.rs` | a read pair's read-through clip, from its mates' overlap |
| `fusions/assemble.rs`, `fusion_assembly.rs` | what enters assembly, the walk, repooling, reciprocal twins, markers, the junction-calling driver, and the representative junction's rank (`rank_key`) |
| `fusion_markers.rs` | contig-private marker k-mers and each fragment's label (`Member`, `Foreign`, `Unknown`) |
| `fusions/second_pass.rs` | which fragments are recruited and which are credited, and the extension |
| `fusions/molecules.rs` | molecule identity outside the junction contigs' counts: the UMI census (where tags come from), assembly molecules and observations, and the breakend and named molecule counts |
| `fusion_junctions.rs` | which contigs are one junction and which fragments span it; the counting rules (`independent_count`, `dedup_molecules`, `footprint_diversity`, `recruit_molecules`); the junction gate (`junction_passes`) |
| `fusions/contig_geometry.rs`, `fusions/kmer_wall.rs` | a junction contig's walls, junction interval, `one_locus`, `wall_na` and 5'->3' order, and a pair's order; `kmer_wall.rs` is the wall walk (where a gene's reference stops spelling a read or contig) |
| `fusions/frame.rs` | the frame a junction contig is written in (5'->3' where its junction reads a 5' partner) |
| `fusions/filters.rs` | the contig verdict (`contig_verdict`), asked of each junction (`junction_verdicts_for`); the 5'->3' relabelling |
| `fusions/anatomy.rs` | the shortarm rescue's reference-window runs and each decomposed junction's anatomy |
| `fusions/breakends.rs`, `fusions/named.rs`, `fusions/tail_cert.rs` | the one-gene routes (below): breakend verdicts, placement and chaining; named tails and the certificate |
| `fusion_breakpoints.rs` | breakpoint estimates; no verdict reads them |
| `fusions/emit.rs` | the call rows of every class and the pair rollup's values (`FilterSet::from_contigs`) |
| `fusions/vcf.rs` | which candidates have a VCF record, their `FILTER` and their event numbers (`junction_events`) |
| `fusions/vaf.rs`, `fusion_vaf.rs` | junction VAF (research-only) |
| `fusion_noise.rs` | the chimera background (emit-only) and the QC JSON |
| `fusion_report.rs`, `fusions/join_plot.rs`, `fusions/path_plot.rs` | the HTML report (the two plots display only); `fusion_report.rs` also holds the read-to-contig competition, the mismatch rate and the flips that `mod.rs` computes once |
| `read_policy.rs`, `fusions/reads.rs`, `reads_input.rs`, `input_check.rs`, `fastq.rs` | which records are calling reads; record utilities; opening a BAM/CRAM (with `--reference`); end-of-file markers; reading FASTQ |
| `run_paths.rs`, `out_file.rs`, `bam_header.rs` | output paths checked before any work; every output complete or absent; the `@PG` line of each BAM written |
| `artifact_identity.rs`, `sample_identity.rs` | build fingerprints and the one-assembly check at load; the sample every output names |
| `fusion_index.rs`, `reference_kmers.rs`, `reference_positions.rs` | loading the three artifacts (Inputs, below) |

### The outputs and their writers

| output | flag | written by (under `src/`) |
|---|---|---|
| calls parquet, with the provenance record as `kintsugi.*` key-value metadata | `--output` | `fusions/emit.rs` (`write_fusion_parquet`) |
| provenance JSON (the `--output` path, extension `.provenance.json`) | every run | `fusions/mod.rs` |
| calls TSV | `--tsv-output` | `fusions/emit.rs` (`write_fusion_tsv`) |
| contigs FASTA; novel-runs TSV | `--fusion-contigs-output`; `--fusion-novel-kmers-output` | `fusions/emit.rs` (`assemble_and_write_contigs`) |
| seams TSV | `--fusion-seams-output` | `fusions/emit.rs` (`write_fusion_seams`) |
| Background TSV | `--fusion-background-output` | `fusions/emit.rs` (`write_fusion_background`), from `fusion_noise.rs` |
| junction TSV | `--fusion-junction-calls` | `fusion_junctions.rs` (`write_fusion_junction_calls`) |
| VCF | `--vcf-output` | `fusions/vcf.rs` (`build_vcf`, `write_built`) |
| breakpoints TSV | `--breakpoints-output` | `fusions/scan.rs` (`write_breakpoints_tsv`) |
| k-mer-hits TSV | `--kmer-hits-output` | `fusions/scan.rs` (`run_breakpoint_pass`) |
| fragments TSV; pool FASTQ | `--fusion-fragments-output`; `--fusion-pool-fastq` | `fusions/scan.rs` (`collect_supporting_reads`) |
| evidence BAM | `--reads-output` | `fusions/scan.rs`, `fusions/second_pass.rs`, `fusions/breakends.rs` (three steps, below); moved into place by `fusions/mod.rs` |
| breakends TSV | `--fusion-breakends-output` | `fusions/breakends.rs` (`run`) |
| named-breakends TSV | `--fusion-named-breakends-output` | `fusions/named.rs` (`write_tsv`) |
| molecules TSV | `--fusion-molecules-output` | `fusions/measure.rs` (`contig_evidence_from`) |
| VAF TSV | `--fusion-vaf-output` | `fusions/vaf.rs` (`write_fusion_vaf_tsv`) |
| QC JSON | `--fusion-qc-output` | `fusion_noise.rs` (`write_fusion_qc_json`) |
| HTML report | `--fusion-html-report` | `fusion_report.rs` (`write_fusion_html_report`) |

Every column, key and record is in [OUTPUTS.md](OUTPUTS.md) and [VCF_OUTPUT.md](VCF_OUTPUT.md).

### Pass 1: gene assignment and pair formation (`src/fusions/pairs.rs`)

Pass 1 is where candidates are found; everything after it is judged per junction. The
rules, in the order they apply:

- **A read's gene.** Every k-mer window of the read (canonical k-mer, `--kmer-size` 23) is
  looked up in the index. Per gene the windows that hit are counted (every window counts,
  a k-mer seen twice in the read included). The read's gene is the one with the most hits;
  a tie goes to the lower gene index, so the choice never depends on hash order. A read
  whose best gene has fewer than `--min-kmer-hits` (default 1) windows is assigned no gene.
  The runner-up gene is kept beside the winner whenever even one window hit it, so a read
  whose junction lies near one end still records both genes. K-mers the index dropped for
  occurring in more than `--max-kmer-copies` places are absent from the lookup, so they
  never vote.
- **A fragment's pair.** Each read of a fragment (the records sharing a read name) casts
  one vote for its gene. When the votes name two or more genes, the pair is the top two by
  votes, ties to the lower gene index; a third gene is dropped. When every read voted for
  one gene, that gene is kept and its partner is the runner-up gene with the most summed
  k-mer hits across the fragment's reads, weighting so a junction read with many partner
  k-mers outweighs a single stray hit; a fragment with one gene and no runner-up is not a
  candidate. The pair is stored in gene-index order, so it is one key for the whole run.
- **Candidate pairs.** A gene pair with at least `--min-supporting-fragments` (default 1)
  supporting fragments is a candidate and is assembled; at the default nothing is dropped,
  since a candidate has at least one by construction. This floor acts before assembly and
  is not one of the verdict's filters.
- **Per-read coherence.** For a candidate pair, a read is *spanning* when its two recorded
  genes are the pair, and *coherent* when it is spanning, each gene's k-mers number at
  least `--min-anchor-kmers` (default 3), and the two genes' k-mer blocks do not overlap
  along the read (A-then-B or B-then-A, as a real junction reads). Interleaved blocks mean
  the same bases match both genes: paralog homology, not a junction. These flags feed
  `n_spanning_reads` and `n_coherent_fragments` in the calls table; the verdict itself is
  taken on the assembled contig.
- **What pass 1 never reads.** No alignment field decides a read's gene or a fragment's
  pair: position, CIGAR and MAPQ are not read for either, and an unmapped record (flag 0x4)
  is a calling read like any other. Pass 1 reads the CIGAR only to count hard-clipped
  records (qc.json `n_hard_clipped_records`), the position only for its progress log on CRAM
  input, and does not read the MAPQ at all (the supporting-reads pass stores it for the HTML
  report and the fragments TSV).

Before any pass, `src/input_check.rs` refuses a BAM/CRAM without its end-of-file marker,
which htslib would read as a complete, smaller file; every command that reads a BAM/CRAM
calls it first, and the FASTQ reader calls it as each bgzipped FASTQ opens, so no pass
checks again. `src/fusions/reads.rs` holds the
record-level utilities everything shares (aux tags, QNAME-UMI parsing, clip geometry,
revcomp). The optional evidence BAM (`--reads-output`) is written in three steps: the
supporting-reads pass in `src/fusions/scan.rs`, the second pass's recruits merged in by
`src/fusions/second_pass.rs`, and breakend and named-breakend members merged in by
`src/fusions/breakends.rs` (`write_evidence`).

Two one-gene routes, chaining and naming, run on threads of their own beside the stages from the
supporting-reads pass through the second pass and are joined after it, each with its own passes
over the input (a candidate sweep, then one for the kept clusters'
fragments); their calls join the pair path's as call rows (`emit::build_call_rows`), and their
member reads join the evidence BAM. `src/fusions/breakends.rs` clusters breakends,
places each foreign arm by the modal diagonal of its genome-unique k-mers (`modal_diagonal`)
and chains arms into bridged calls. `src/fusions/named.rs` names a breakend's partner from its
tail (`--breakend-names`), and separates two jobs. **Placement only proposes a locus**: the
tail is placed by the same modal-diagonal rule, first over its genome-unique k-mers, else over
every occurrence of its k-mers in the panel's gene bodies, repeats included (`placed_by`).
**The certificate proves it** (`src/fusions/tail_cert.rs`): the partner is named only when the
named stretch is the reference at the proposed locus and every other place on the nuclear
primary contigs (1-22, X, Y; chrM, alts and decoys are not scanned) is at least the edit margin
away, whichever route proposed it. In practice the panel route proposes
the named tails: a read whose tail carried a panel gene's genome-unique k-mers would carry two
genes' k-mers and belong to the pair path, so the tails left for naming are the repeat-derived
ones, which have no genome-unique k-mer to place by.

Inputs are built once per reference: `build_fusion_index.rs` (gene-unique k-mer index,
`fusion_index.rs` loads it), `reference_kmers.rs` (whole-genome k-mer membership
filter — novelty, markers, and novel-first seeding all ask it "is this k-mer anywhere
in the genome"; so do the second pass, the breakend straddle and the named route, whose
candidates are runs of k-mers it does not hold) and `reference_positions.rs` (the positions
sidecar, `build-reference-positions`: where each genome-unique k-mer sits on the nuclear
primary contigs, sampled at a stride, 4 by default; it places breakend arms and named tails,
and the certificate's first route proves a tail unique with it). Each artifact carries a
build fingerprint that `artifact_identity.rs` checks at load against the other artifacts,
`--reference` and the BAM header ([CONFIGURATION.md](CONFIGURATION.md), Artifact identity). Artifacts stamp `kintsugi_version`;
the loader also accepts the legacy `geac_version` key.

## Design rules the layout encodes

- **Measure once, look up everywhere.** Every number with more than one consumer is
  computed in one place and handed around. The failure this prevents:
  two derivations of "the same" number drifting until one output contradicts another. The
  verdict's inputs, and the one place each is computed: the support counts (`n_span`,
  independent molecules), `dup_ratio`, `n_coherent`, `n_starts` and the arm runs in
  `measure.rs` (`contig_evidence_from`), by the counting rules of `fusion_junctions.rs`; the
  credited recruits (`n_recruited`) in `second_pass.rs`; the walls, `one_locus` and `wall_na`
  in `contig_geometry.rs`; the shortarm rescue's reference-window runs in `anatomy.rs`
  (`arm_ref_runs`); and the mismatch rate in `fusion_report.rs` (`contig_align_stats`, over
  the reads the competition `assign_reads_to_contigs` gives the contig), called once by
  `mod.rs`'s read-vs-contig agreement stage. `filters.rs` reads them and decides.
- **The verdict is a single function.** `contig_verdict()` is the only place a contig
  passes or fails; outputs display its answer rather than re-deciding. Two decisions are
  taken from its answers, each in one place too. `judge_junctions` (`mod.rs`) gives each
  junction its representative contig's verdict and rolls a pair's junction verdicts up into
  the pair's `filter` (`FilterSet::from_contigs` in `emit.rs`: `PASS` when at least one
  junction passed, else `nocontig` when the pair has no junction contig, else `lowfrag`).
  `fusion_junctions::junction_passes` is the junction gate ([GLOSSARY.md](GLOSSARY.md),
  junction gate): the junction's own verdict is `PASS` and its independent molecules
  (`n_independent`) reach `--min-junction-spanning-molecules`. The gate sets the junction TSV's
  `junction_pass`, which junctions get an anatomy and which represents the pair, the calls
  TSV's `n_pass_junctions`, and the VCF's `FILTER` (`junction_spanning`, `junction_span`);
  the pair rollup does not read it. The one-gene routes judge their own candidates
  (`breakends.rs`, `named.rs`; [BREAKEND_CHAINING.md](BREAKEND_CHAINING.md)).
- **Alignment is optional almost everywhere.** Gene assignment, assembly, support
  counting, novelty and every verdict are k-mer/contig-space operations. Where a record
  aligned (position, CIGAR, MAPQ) is read only for VAF, the breakpoints TSV's estimates, the
  HTML report's display and the diagnostic fragments and k-mer-hits TSVs, and, none of them
  calling either, for the second pass's recruit start count (`n_recruit_starts`, shown in the
  report only), the evidence BAM's coordinate sort (it is indexed), pass 1's hard-clip count
  (a CIGAR read; qc.json `n_hard_clipped_records` and a warning) and its progress log on CRAM
  input. Above `--threads 1`, pass 1 is sharded by reference contig through the input's
  coordinate index (the unmapped records a shard of their own) and the breakpoint pass reads
  those shards in parallel (serially when the k-mer-hits TSV is asked for): that sets the
  order records arrive in, not which are read ([CONFIGURATION.md](CONFIGURATION.md), Determinism). In
  calling, record
  flags are read for three things (VAF also reads the unmapped and proper-pair bits): secondary, supplementary, QC-fail and duplicate records are not reads
  for any calling stage, while an unmapped (0x4) primary record is a calling read like any other (`src/read_policy.rs`; duplicate-flagged records only by default: the
  duplicate flag is upstream marking derived from aligned positions, the one alignment-derived
  signal calling uses, counted in qc.json `n_duplicate_flagged_skipped`, and
  `--keep-duplicate-flagged` makes them reads); the reverse-strand bit turns a stored read back
  to its bases as sequenced (`read_policy::as_sequenced`), so the stored strand changes
  nothing; and the first/last-in-template bits tell a fragment's two mates apart (two
  observations) in assembly and the second pass. This is what makes `genotype` and FASTQ
  input cheap.
- **Evidence against a contig is not evidence for it.** Marker-`Foreign` fragments are
  excluded from both the mismatch rate (`--marker-metrics`) and the support counts
  (`--marker-support`), each disclosed in the outputs rather than silently applied.

## Fixed thresholds and the reasons their source gives

Thresholds with no flag, so `--help` cannot explain them. Each row gives the value,
the rule it sets and the reason the comment beside it in the source gives (paths under `src/`).
A fixed threshold whose source states no reason is not listed here, and the `VAF_*` row's reason
covers the anchored realignment, not each `VAF_ANCHOR_*` value. A flag's reason, where its source
gives one, is in its `kintsugi fusions --help` text; for several flags (`--kmer-size` among them)
none is recorded. Terms (observation, footprint, wall, straddle, breakend, modal
diagonal, certificate) are defined in [GLOSSARY.md](GLOSSARY.md).
Every constant and flag default on the calling path, with its reason and status: [CONSTANTS.md](CONSTANTS.md).

| Constant (file) | Value | What it sets | Reason given in the source |
|---|---|---|---|
| `MIN_KMER_COVERAGE` (`fusion_assembly.rs`) | 2 observations | a k-mer is walkable in assembly only when two observations carry it (one molecule read from one end is one observation) | At 1 the walk would chase single-read error tips and assembly would transcribe one noisy read: a floor against singleton error k-mers, not a tuned specificity setting. Counted per observation, not per read: counted per read, an unflagged duplicate would lift one read's private k-mers to 2, and the verdict would depend on whether a duplicate was flagged. FUSION_FILTER.md, `shortarm`. |
| `MIN_SPANNING_ANCHOR_KMERS` (`fusion_junctions.rs`) | 2 k-mers | a read adds to its molecule's footprint only when at least 2 of its k-mers agree on its place (on a junction contig for the spanning counts, for a second-pass recruit's footprint, and on a breakend's arm for breakend and named-breakend molecules) | The placement returns a best offset even when one k-mer made it, and everything past that k-mer is projection, not observation: without the floor, one incidental match would enrol a read as a spanning molecule. |
| `UMI_MAX_MISMATCH` (`fusion_junctions.rs`) | 1 base in all | two normalised tags are one molecule when equal or one base apart in all (a duplex tag compared half to half, in whichever pairing of the halves is closer): the duplicate ratio (`n_dedup`, `dup_ratio`), the second pass's recount and its recruit molecules (not `n_umis`, which counts tags exactly) | A UMI base is as mis-sequenceable as any other, so one molecule's two reads can differ at a tag base; one base is the 1-edit adjacency fgbio and UMI-tools use. Not 2: for a duplex tag of two 3-base halves the source comment puts the one-mismatch neighbourhood at 19 of the 4,096 values under one pairing of the halves (up to 38 under the two pairings compared; FUSION_FILTER.md's recount limitation counts about 37) and the two-mismatch one at 154 (up to 308), so the merge would be driven by the neighbourhood's size rather than by evidence. |
| `ASSIGN_VOTE_FRAC`, `ASSIGN_MM_SLACK` (`fusion_report.rs`) | 0.90, 0.01 | which of a pair's contigs a read is scored on: the best and any within 90% of its anchor votes and 0.01 of its mismatch rate | Isoform contigs share most of their sequence, so a read of the shared part genuinely belongs to both; a read sharing a k-mer or two with an unrelated contig fits it far worse and falls outside. The rate slack separates equal votes with unequal fits. FUSION_FILTER.md, `mismatch`. |
| `MERGE_WALL_TOL` (`fusion_junctions.rs`) | 2 bases | two junction contigs are one junction when both walls agree within 2 bases, each on the same side | The walls are read off the contigs' own sequence, so two contigs of one junction give the same walls; the tolerance (the breakend wall's `MODE_TOL`) allows a sequencing error at the wall itself. |
| `MERGE_JACCARD` (`fusion_junctions.rs`) | 0.5 | a contig missing a wall joins a junction (or another such contig) when their spanning-molecule sets reach Jaccard 0.5, at least one shared | Jaccard >= 0.5 holds exactly when the shared molecules are at least as many as those only one contig has. Two contigs of one junction split its molecules by which contig each read assembled into, so most land in both; two junctions share a molecule only by chance, so the shared ones are the minority. |
| `MIN_EXTEND_OVERLAP` (`fusions/second_pass.rs`) | 30 bases | the exact overlap a credited recruit needs with a contig end to extend it | Long enough that a chance suffix/prefix match (about 4^-30) is effectively impossible, short enough that a read crossing well past the end still qualifies. |
| `S_MATCH`, `S_MISMATCH`, `X_DROP` (`fusions/kmer_wall.rs`) | match/mismatch log-likelihood ratios for delta = 1%, p_foreign = 1/4; stop 3 mismatches below the best | the per-base scores of every wall walk, and where a walk stops | delta covers a sequencing error plus a germline variant with margin; 1/4 is a random base; neither is fitted, and together they make one mismatch cost about 3.1 matches. A true continuation at 1% divergence essentially never falls 3 mismatches below its best; foreign sequence drifts down about 2.9 per base. FUSION_FILTER.md, close-paralog limitation. |
| `MIN_RUN_KMERS` (`fusions/kmer_wall.rs`), `PLACE_MIN_KMER_HITS` (`fusions/breakends.rs`) | 3 k-mers | collinear gene k-mers a read needs before its run anchors a wall walk; sampled genome-unique k-mers on one diagonal before a breakend's foreign consensus is placed | Two hits on one diagonal happen by chance; three are a run. The wall walk and the foreign-arm placement ask the same (`kmer_wall.rs`). |
| `MAX_STRADDLE_FACTOR` (`fusions/breakends.rs`, `fusions/named.rs`) | 3k novel k-mers | the longest straddle run (a read's genome-novel run beside its gene block) a breakend candidate may have | A longer run is a long novel insertion, not a two-sided junction into reference sequence, and its foreign side cannot be placed against the reference anyway. So such an insertion is never a breakend candidate. |
| `ADJACENCY_SLOP` (`fusions/breakends.rs`) | 25 k-mer positions | how far past the gene block a breakend's straddle run may start | Index gaps (k-mers dropped by the edit-distance filter or for copy number) can make the observed gene block stop a few positions short of the true junction. |
| `CROSS_GENE_KMER_MAX` (`fusions/breakends.rs`) | 2 genes | a novel k-mer found in breakend candidates of more than 2 genes is struck from every candidate | Technical sequence (adapter read-through, ligation motifs) makes the same novel k-mers behind the gene block in every gene, while a junction's novelty belongs to one locus. A floor or a per-gene cap cannot separate adapter clusters from junctions; cross-gene recurrence separates them by construction. |
| `WALL_MIN_SUPPORT_PER` (`fusions/breakends.rs`) | 50% of the cluster's molecules | a breakend's gene-side wall counts only when this share of its cluster's molecules place their own wall there (breakends TSV `n_wall_molecules` / `n_cluster_molecules`) | A true arm's molecules all cross the junction, so nearly all have their wall there; a repeat-family block carrying the straddle k-mers is dominated by reads that run straight through the gene, and those blocks would fill the per-gene cap and pair into chance bridges. 50% is the floor a true junction's molecules imply at the smallest arm a bridge takes (FUSION_FILTER.md, Benchmark-guided thresholds). |
| `ASM_MAX_READS` (`fusions/breakends.rs`) | 400 members | members piled into a breakend cluster's foreign consensus (those reaching farthest past the junction) | A consensus does not get better past a few hundred reads, and deep clusters run to thousands. |
| `CONSENSUS_MIN_DEPTH`, `ARM_MIN_MOLECULES` (`fusions/breakends.rs`) | 2 molecules | molecules that must cover a position (and vote for its base) for a breakend's foreign or arm consensus to extend through it | One molecule is a read-end error until proven otherwise (the cluster floor's rule). |
| `MAX_HITS` (`fusions/tail_cert.rs`) | 100,000 | a named tail whose chosen seeds occur more often than this is `high_copy`, rejected unverified | Rejecting it can only cost a name, never add one. |
| `BAND` (`fusions/tail_cert.rs`) | ±3 bases | the band of the certificate's edit-distance check | Exact for up to 2 edits, the most a certificate asks (`--breakend-name-margin` is 2 or 3, and copies within margin - 1 edits fail it). |
| `MIN_INSERTION`, `MIN_END_UNPLACED` (`fusions/anatomy.rs`) | 10, 25 bases | the smallest interior insertion and the smallest unmatched contig end the anatomy reports | Below them is assembly slop (interior) and ragged assembly (ends). |
| `RECIPROCAL_MAX_GAP` (`fusions/anatomy.rs`) | 100 bases | how close a contig's two pieces of one gene (`A::B::A'`) must lie on the reference to be offered to the linking check | Tens of bases is the scale of the losses and gains at a balanced translocation's breaks; 100 admits them with room and stays far below the scale at which two pieces of one gene read as two breaks. It only offers; the linking check decides. Widened by 2k where an end is not wall-placed. |
| `MAX_SEED_HITS` (`fusions/anatomy.rs`) | 50 | anatomy seeds hitting the reference windows more often than this are dropped | Such seeds are repeats and teach nothing. |
| `VAF_*` (`fusions/vaf.rs`) | `VAF_FETCH_PAD` 1,000; `VAF_MIN_CLIP` 15; `VAF_PARTNER_PAD` 2,000; `VAF_ANCHOR_*` 40, 15, 0.85, 3 | the junction VAF's fetch window, split-read clip floor, partner window and anchored clip realignment (research-only, emit-only: no verdict reads the VAF) | The fetch pad must exceed the largest insert, so a pair straddling the breakpoint is seen; shorter clips are adapter or quality trimming; gene-level localisation of a partner is all that is needed; the realignment is anchored at the junction base, so an out-of-phase repeat (a different Alu copy) cannot pass. |

## `kintsugi genotype` (src/genotype/)

The follow-up tool: derive a junction's genome-novel k-mer signature from a diagnostic
run's `novel.tsv` + `junctions.tsv` (`signature.rs` — junction-window rule: only k-mer
windows covering the junction interval the caller read off the contig's walls, so a germline
variant near the breakpoint contributes nothing; optional control subtraction), stream a new sample's reads against it (`mod.rs` — no alignment,
no index), verdict under a fragment floor plus a k-mer block-contiguity gate, and report
(`report.rs` + template). It reads the caller's outputs, not the fusion index or any calling
stage, and shares with the caller the k-mer code (`kmer.rs`), the record and input handling
(`read_policy.rs`, `reads_input.rs`, `input_check.rs`, `fastq.rs`), the sample and reference
identity checks (`sample_identity.rs`, `artifact_identity.rs`), the indexed FASTA reader
(`build_fusion_index.rs`), the output writer (`out_file.rs`) and the build stamp
(`fusion_report.rs`). `arms.rs` reconstructs a junction's two arms from the reference
(`genotype --reference`), so that fragments carrying no signature k-mer, the mate of a
junction-crossing read or a fragment with one read wholly in each arm, can corroborate it.

Insertion-bridged fusions genotype from the diagnostic run's breakends TSV instead
(`--breakends`; `signature::derive_bridges`): each `bridged` row derives one signature
per junction arm from that arm's molecule consensus (`arm_seq` over `arm_junction`, windows
over an `N` skipped), or, where it has none usable, from its representative read's
`straddle_seq` if a molecule majority confirmed it; the arms scan independently,
and the results TSV carries ONE row per bridge whose numbers are the WEAKER arm's —
the same no-evidence-pooling rule the bridge caller applies, because the arms share no
molecules and pooling them would count two one-junction observations as a two-junction
proof. Both arms' numbers ride in the `arm_a`/`arm_b` columns (NA on pair rows). The
junction-window rule applies per arm, against the junction of the sequence its signature is
cut from (the gene wall to where the foreign locus starts spelling it); an arm without one,
without a usable sequence, with only an unconfirmed straddle, or emptied by `--control`,
leaves the bridge `unassessable` (its row stays,
the reason in a warning). A pair signature emptied the same way (every run dropped by the
rule, or every k-mer control-subtracted) likewise keeps an `unassessable` row. An arm that
cannot be assessed outranks every other arm verdict as the weaker one, so a bridge with one
is `unassessable`, never `not_detected`, whichever arm it is. `--reference` arm tiers are
gated off for bridge arms (reconstruction is built for two-gene junction runs).
