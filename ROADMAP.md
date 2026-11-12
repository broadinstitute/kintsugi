# Roadmap

Planned work, one entry per item. An entry describes intent, not a design — the design
happens when the work starts. Work that has shipped, or was measured and closed, is under
"Shipped and closed" below, kept for the reasoning behind it; where a rule has changed since,
the entry says so or names the document that holds the current rule. Terms of art are defined
in [docs/GLOSSARY.md](docs/GLOSSARY.md).

## Planned

### `kintsugi genotype`: remaining evidence work

What shipped is under "Shipped and closed" below. Remaining:

- **Cohort screening mode**: many signatures x many samples in one pass, reporting the
  full matrix — the cross-sample contamination QC readout.
- **Recovered reads in the verdict**: error-broken junction reads are recovered and reported
  (shipped, below), but as corroboration only: the verdict counts qualifying fragments alone.
  The code's comment on `RecoveredFragment` (`src/genotype/mod.rs`) says that counting them
  toward the verdict floor deserves its own benchmark first.

## Shipped and closed

### `kintsugi genotype` — evidence tiers beyond the signature scan

The subcommand shipped, including the `--reference` corroboration tiers: junction arms
reconstruct from the reference at scan time (orientation pinned by the junction run's
own flanks — no strand columns needed, and the contig's arm order is resolved by trying
both breakpoint assignments), and the scan reports mates of junction reads landing in
the partner arm plus gap-straddling fragments, both corroboration-only.

- **Error-broken junction reads** (SHIPPED in v0.1.5): a read crossing the junction with one
  error near the breakpoint can lose every signature k-mer; mismatch-tolerant alignment against
  the junction neighbourhood (the arms `--reference` already reconstructs) recovers it. As
  shipped (`arms::recovery_check`): a read with no signature k-mer is compared, without gaps,
  with the fused junction template from the placement its arm k-mer nearest the boundary
  implies, and is recovered when it crosses the boundary by at least `--min-recovery-cross`
  (10) bases on its weaker side, counted past the junction's microhomology, with at most
  `--max-recovery-mm` (2) mismatches over the whole overlap. A fragment whose other read
  carries a signature k-mer is not counted as recovered. Recovered fragments are reported in
  the results TSV's `recovered_frags` column, as corroboration, like the other arm tiers.

### Fusions: `--second-pass` (SHIPPED; DEFAULT ON with --reference-kmers since v0.1.8)

After assembly, re-scan the BAM for junction-crossing fragments pass 1 could not admit:
a read reaching under k bases into the partner gene carries no partner k-mer, but it
carries the junction's own genome-novel C k-mers (the C table: the novel runs of junction
contigs that reach the junction's wall interval). The rule at v0.1.29, in full in the module
doc of `src/fusions/second_pass.rs` and in docs/FUSION_FILTER.md, "The decision":

- A fragment that is not one of pass 1's supporting fragments (those of the candidate pairs
  that cleared `--min-supporting-fragments`) is a candidate when one of its calling reads holds at least
  `--second-pass-min-block` (8) consecutive C k-mers: the qualifying-block rule `genotype`
  uses, with a higher floor than `genotype --min-kmer-block` (5). A candidate that is one of
  the contig's pass-1 spanning molecules under another read name (a recount) is never
  credited.
- A candidate is credited only when it also spans the junction interval, by the rule every
  spanning count uses, and one of its reads holds `--second-pass-min-crossing-windows` (5)
  consecutive windows crossing the junction (the credit guard), and only when its contig is
  under the flood cap and reaches the reproducibility floor (`--second-pass-min-recruit-molecules`,
  below that floor the recruits are disclosed and do nothing).
- Credited recruits are counted as molecules by place and tag, in an order-free way: records
  with the same exact tag anywhere are one molecule, as are tagged records at one place (both
  ends within 2 bases) whose tags are at most one base apart, chains included; an untagged
  record at a tagged one's place is that molecule's copy, and the other untagged records
  count by place. The count is never more than the flood cap's (`n_recruit_raw`). *Change
  after v0.1.26 (audit 7 C7-003):* recruits were deduplicated by exact tag alone. *Change
  after v0.1.28 (audit 8 G3-1, G3-6):* the grouping took the recruits in hash-map order, so
  the count at the floor could differ from one process to the next, and one tag at two places
  counted twice.
- Only credited recruits act. Their count is added to the contig's independent molecules,
  the count `--min-contig-molecules` reads; they are disclosed as `n_recruited` on the contigs
  FASTA and the junction calls TSV, drawn tinted in the report, merged XC-tagged into the
  evidence BAM, and they extend contigs (below). An uncredited candidate does none of these.

CHANGES CALLS. Default since v0.1.8: ON whenever
`--reference-kmers` is supplied (defaults: flood cap 50, min-recruits 2,
min-block 8, min-crossing-windows 5), off otherwise; `--second-pass false` disables. The
rationale: the recruits buy back the marginal molecules that reduced depth removes, while the
flood cap and the min-recruits floor bound what they can add to a false call. Note:
evidence-BAM-style inputs (fusion-fragment extractions) cannot contain recruits by
construction — the single-gene fragments were stripped at extraction; the pass needs full
libraries.

As first shipped, the entry described the rule as: recruited molecules (UMI-deduplicated,
junction-straddling C runs only, a consecutive-block floor per read — the same qualifying
rule `genotype` uses) count toward `--min-contig-molecules`. The spanning test, the
credit guard, the place-and-tag count and the rule that only credited recruits act came
after; the list above is the rule now.

v2 additions:
- **Flood cap** (`--second-pass-max-recruit-molecules`, default 50): a contig with more candidates
  carrying its junction than the cap is matching repeat/low-complexity sequence, not a
  junction; its recruits are discarded entirely and the discard is disclosed as
  `n_recruit_raw` beside `n_recruited=0`. Floods are gene-anchored, so composition rules
  cannot stop them; the frequency ceiling does. The cap counts the candidates that are not
  recounts and hold the credit guard's block of crossing windows on one read, spanning or not,
  deduplicated by exact tag (each untagged candidate counts once): one threshold for the cap
  and the credit, so every credited recruit is counted. It is a fixed count, not a share of
  the junction's molecules (docs/FUSION_FILTER.md, "Known limitation: the flood cap is a fixed
  count").
- **Contig extension**: a credited recruit read exact-overlapping a junction-contig end
  (>=30bp: long enough that a chance suffix/prefix match, about 4^-30, is effectively
  impossible, and short enough that a read crossing well past the end still qualifies;
  `MIN_EXTEND_OVERLAP` in `src/fusions/second_pass.rs`)
  carries the junction molecule past where pass-1 evidence ran out; the position-wise
  consensus of agreeing overhangs is grafted on, so reads that genuinely continue the
  contig stop rendering as soft-clipped.
- **Starts credit** (REMOVED): recruits' distinct genomic starts counting toward
  `--min-distinct-starts` was built and found UNSAFE as a blanket rule — recurrent-chimera
  contigs (one organic molecule plus a few sub-cap recruits of the same repeat family)
  are held back only by the samestart gate, and the credit dissolves it — and then
  removed rather than left as a switch. `n_recruit_starts` is disclosed in the HTML report's
  per-contig panel regardless; finding a within-sample discriminator for that junk class
  (anatomy gating, for example) is the open question. A cross-sample recurrence list (panel of
  normals) is not planned: false positives are fixed at their mechanism in the caller.

### Fusions: contig width — measured, closed

Contigs stay exactly as wide as the evidence. Single-read tail extension was
prototyped and abandoned (see `FusionContig::core_len`): it added little
— the cov>=2 contig already sits at the read-evidence envelope — while
inflating the second pass's C table enough to trip the flood cap on real recruit
sets. Aligner-style wide contigs are reference padding; if that context helps a
reader, the place for it is the report (reference flanks drawn as clearly-marked
non-evidence), not the contig record.

### Fusions: contig anatomy (DONE)

`fusions --reference` decomposes every PASSing junction contig against its two genes'
padded reference windows (self-contained seed-and-chain, no external aligner) and
reports whether the event is the simple two-gene junction the pair label implies or
carries an untemplated insertion, an inverted segment, a far-off-transcript breakend,
or extra pieces. The junctions decomposed are those that pass the junction gate, plus the
representative junction of a PASS call none of whose junctions does. Junction calls TSV
gains `anatomy` / `anatomy_chain` / `anatomy_detail`; the report draws the segment ribbon
under the contig pileup.

Not emit-only, although this entry first said so: the anatomy changes no verdict, but it sets
which way a contig orients its pair (`partner_order`, so which gene is `gene_a`) and with that
which junction represents the pair, and a junction that passes the junction gate is a VCF PASS
record only when its contig decomposed (`FILTER=undecomposed` otherwise; docs/VCF_OUTPUT.md).
