# Panic-surface audit

Every `.unwrap()` / `.expect()` / `panic!` / `unreachable!` outside test
modules, classified as INPUT-REACHABLE (could fire from malformed input:
BAM/CRAM/FASTQ contents, index/reference files, CLI values, filesystem) or
INVARIANT (locally provable). Method: a mechanical scan of every non-test `src/` file, each site then read in context
and classified. A line is a site when it is not a `//` comment, contains `.unwrap()`, `.expect(`,
`panic!(` or `unreachable!(`, and lies above its file's first `#[cfg(test)]` line that is directly
followed by a `mod` item, which is the rule `tests/panic_audit.rs` applies. Indexing, slicing and
arithmetic overflow can panic too; they are not scanned.

Regenerated for v0.1.29, after the documentation audit found the table stale again: the header said
60 sites while the table listed 57 (the count fell to 59, 58 and 57 over three commits and the
header did not follow), most line numbers had drifted, and two rows quoted code that had since
changed (`src/fusion_junctions.rs`, now `SpanTarget::of`; `src/genotype/mod.rs`, now `.boundary`).
An earlier regeneration followed an audit that found unlisted sites and drifted line numbers. The
header count below is the number of table rows.

What the guard checks: `tests/panic_audit.rs` matches every site to a row by its file and the
call text the row quotes (the site's line, trimmed; `\|` for `|`, and a quote ending `...` is a
prefix of a long line), so a new site, a removed one, or a site that replaces another in the same
file fails it, while an edit that only moves a site does not. Both tables below are read, the
`assert!` one included. Line numbers are as of the last refresh and are not checked. *Change after
v0.1.29 (documentation audit A1-16, A1-17):* it compared per-file counts only and did not count
`assert!`. Two limits of its scan rule: it does not count `todo!` or `unimplemented!` (none is
outside tests), and it stops reading a file at the first `#[cfg(test)]` + `mod` pair wherever that
sits. `src/main.rs` declares
the test-only `wdl_drift` module at line 44, so a site added to `main.rs` below that line would not
be counted (none is there now).

**Result: 64 sites, 64 INVARIANT, 0 INPUT-REACHABLE.** Input-facing paths
return `anyhow::Result` with context throughout, and none of the 64 sites can fire on malformed
input. The `assert!` in `kmer::kmer_iter` (`src/kmer.rs:92`) is unreachable from input: every
command that takes `--kmer-size` checks it on entry, `genotype` through clap's range 1..=31
(*change after v0.1.29:* `genotype` read it unchecked, and a value outside 1..=31 stopped the
run with `k must be 1..=31` instead of an error message). Any NEW panic site added to a
non-test path should be justified against this table in review.

| site | call | justification |
|---|---|---|
| src/build_fusion_index.rs:1332 | `let first = iter.next().unwrap();` | is_empty early return above |
| src/cli.rs:2585 | `.expect("bam is resolved at detect_fusions entry (clap: --bam or --fastq)")` | clap required_unless_present + fastq backfill before any call |
| src/diagnose_fusion.rs:26 | `String::from_utf8(bases).unwrap()` | bytes are ACGT |
| src/diagnose_fusion.rs:91 | `let a_min = *self.a_positions.iter().min().unwrap();` | spanning() guard |
| src/diagnose_fusion.rs:92 | `let a_max = *self.a_positions.iter().max().unwrap();` | spanning() guard |
| src/diagnose_fusion.rs:93 | `let b_min = *self.b_positions.iter().min().unwrap();` | spanning() guard |
| src/diagnose_fusion.rs:94 | `let b_max = *self.b_positions.iter().max().unwrap();` | spanning() guard |
| src/diagnose_fusion.rs:218 | `let layout_track = String::from_utf8(track).expect("layout track is ASCII");` | layout track ASCII |
| src/fusion_breakpoints.rs:351 | `let last_a = *a_positions.iter().max().unwrap();` | non-empty guard above |
| src/fusion_breakpoints.rs:352 | `let first_a = *a_positions.iter().min().unwrap();` | same guard |
| src/fusion_breakpoints.rs:353 | `let last_b = *b_positions.iter().max().unwrap();` | same guard |
| src/fusion_breakpoints.rs:354 | `let first_b = *b_positions.iter().min().unwrap();` | same guard |
| src/fusion_index.rs:379 | `unique_kmers.as_mut().unwrap().insert(kmer);` | Some iff track_unique, branch gated on it |
| src/fusion_junctions.rs:618 | `let umi = rows.last().expect("just pushed").umi.clone();` | push immediately above |
| src/fusion_junctions.rs:1073 | `let target = SpanTarget::of(contigs[i].junction_pos.unwrap(), interval(i).0);` | i is drawn from `jc`, which keeps only contigs with `junction_pos.is_some()` |
| src/fusion_junctions.rs:1300 | `.unwrap();` | only clusters holding a junction contig (`i < n`) are kept, so `members` is non-empty |
| src/fusion_junctions.rs:1318 | `junction: contigs[jc[rep]].junction_pos.unwrap(),` | rep drawn from the filtered junction contigs |
| src/fusion_noise.rs:327 | `mys.push((nm.unwrap() as f64).log10());` | guarded by is_some_and |
| src/fusion_report.rs:1851 | `let lead = near.iter().min_by_key(\|(r, _)\| *r).expect("modal hit");` | near non-empty: modal offset from offs built from hits |
| src/fusion_report.rs:1852 | `let trail = near.iter().max_by_key(\|(r, _)\| *r).expect("modal hit");` | same non-empty near |
| src/fusion_report.rs:1863 | `.expect("modal hit"),` | same non-empty near |
| src/fusion_report.rs:1868 | `.expect("modal hit"),` | same non-empty near |
| src/fusion_report.rs:3088 | `let start = aln_mates.iter().map(\|m\| m.start).min().unwrap();` | guarded by aln_mates.is_empty() continue |
| src/fusion_report.rs:3093 | `.unwrap();` | same guard |
| src/fusions/breakends.rs:310 | `.expect("revcomp of ASCII is ASCII");` | revcomp maps ASCII bases to ASCII bases, and the input is a `String` |
| src/fusions/breakends.rs:3120 | `breakends[i].place.as_ref().expect("chainable"),` | chainable() requires place.is_some() (eligible) |
| src/fusions/breakends.rs:3121 | `breakends[j].place.as_ref().expect("chainable"),` | same |
| src/fusions/breakends.rs:3176 | `let pa = breakends[i].place.clone().expect("chainable");` | same |
| src/fusions/breakends.rs:3207 | `let (lo, win) = window.as_ref().expect("set above");` | window set on the line above when None |
| src/fusions/breakends.rs:3789 | `let (a_min, a_max) = (a_pos[0], *a_pos.last().expect("non-empty"));` | is_empty early return above |
| src/fusions/emit.rs:1513 | `info!(fusions = contig_reads.len(), contigs = n_contigs, output = %contig_path.u...` | inside if-let Some(cw); cw Some iff path Some |
| src/fusions/emit.rs:1518 | `info!(rows = n_novel_rows, output = %novel_path.unwrap().display(), "fusion nove...` | inside if-let Some(nw) |
| src/fusions/limits.rs:73 | `parse_limitations(LIMITATIONS_MD).expect("docs/LIMITATIONS.md keeps its entry format")` | the page is compiled into the binary (`include_str!`), and `limits::tests::the_limitations_page_parses_into_consecutive_ids_with_one_liners` parses that same text, so a binary whose page breaks the format fails its own tests |
| src/fusions/limits.rs:106 | `.expect("the CLI has a fusions subcommand");` | `cli::Command::Fusions` is a fixed variant of the compiled CLI; `limits::tests` reach this line |
| src/fusions/kmer_wall.rs:537 | `let (n_run, (contig, forward, d0)) = best.expect("hits is non-empty");` | `hits.len() < MIN_RUN_KMERS` returns above, and the loop sets `best` on the first hit |
| src/fusions/kmer_wall.rs:546 | `let &(omin, pmin) = run.iter().min_by_key(\|(o, _)\| *o).expect("run");` | `run` holds at least the hit that defined the modal diagonal |
| src/fusions/kmer_wall.rs:547 | `let &(omax, pmax) = run.iter().max_by_key(\|(o, _)\| *o).expect("run");` | same non-empty `run` |
| src/fusions/measure.rs:59 | `String::from_utf8(track).unwrap()` | layout tracks write only ASCII |
| src/fusions/mod.rs:1321 | `output = %args.fusion_molecules_output.as_ref().expect("checked").display(),` | inside if-let Some(w) = mol_w, which is Some iff the flag is |
| src/fusions/mod.rs:1542 | `.expect("read above");` | the same entry was read (get) a few lines above |
| src/fusions/named.rs:913 | `.expect("non-empty");` | gh non-empty (early return above) feeds dcount |
| src/fusions/named.rs:1090 | `.expect("non-empty");` | every group has at least one member |
| src/fusions/named.rs:1143 | `.map(\|r\| out.remove(&r).expect("root"))` | out_order holds exactly the keys of out |
| src/fusions/named.rs:1902 | `let b = (a..=n).find(\|&b\| tie(g[a] + p[b])).expect("optimal");` | `a` is optimal, so `suf[a]` (the best `p[b]` over `b >= a`) is attained at some `b >= a` |
| src/fusions/named.rs:2569 | `(walk(ctx2.as_deref().expect("ctx"), &seed2, &rr, k), true)` | guarded by the ctx2.is_none() branch above |
| src/fusions/scan.rs:1305 | `let path = args.fusion_pool_fastq.as_ref().expect("checked above");` | pool writer Some only when the flag is Some |
| src/fusions/tail_cert.rs:361 | `return Ok(out.into_iter().map(\|v\| v.expect("set")).collect());` | route 1 set every entry (slow is empty) |
| src/fusions/tail_cert.rs:416 | `.map(\|w\| w.join().expect("certificate scan worker panicked"))` | re-raises a worker thread panic; workers return Result for data errors |
| src/fusions/tail_cert.rs:494 | `Ok(out.into_iter().map(\|v\| v.expect("set")).collect())` | route 2 sets every remaining entry |
| src/genotype/mod.rs:221 | `sig_arms[si].as_ref().unwrap().templates[loc.pair as usize].boundary;` | arm_owners built only from Some entries |
| src/genotype/mod.rs:252 | `let arms_si = sig_arms[si].as_ref().unwrap();` | arm_anchor keys derive from arm_owners |
| src/genotype/mod.rs:529 | `(depths[0], depths[depths.len() / 2], *depths.last().unwrap())` | else branch of is_empty check |
| src/genotype/mod.rs:613 | `_ => unreachable!("clap enforces exactly one of --bam / --fastq"),` | clap required_unless_present/conflicts_with |
| src/genotype/signature.rs:436 | `p.pair.unwrap()` | inside if-let Some guard |
| src/genotype/signature.rs:988 | `_ => unreachable!("two arms pushed above"),` | two arms pushed just above |
| src/kmer.rs:154 | `String::from_utf8(track).unwrap()` | track bytes are ASCII written by this fn |
| src/kmer.rs:271 | `let j = n_idx.unwrap();` | guarded by n_count != 1 continue |
| src/reference_kmers.rs:643 | `let st = open.take().expect("checked");` | broken true only when open.is_some() |
| src/shared_kmers.rs:32 | `String::from_utf8(bases).unwrap()` | bytes are ACGT |
| src/viral/graph.rs:206 | `Some(g) if cuts[i].0 - cuts[*g.last().unwrap()].0 <= CUT_MERGE => g.push(i),` | every group is created with one member (`vec![i]`) and only grows |
| src/viral/graph.rs:213 | `let last = cuts[*groups.last().unwrap().last().unwrap()].0;` | inside `groups.len() > 1`; every group is non-empty |
| src/viral/graph.rs:215 | `let tail = groups.pop().unwrap();` | inside `groups.len() > 1` |
| src/viral/graph.rs:229 | `.unwrap()` | `max_by_key` over a group's members; every group is non-empty |
| src/viral/graph.rs:346 | `let pb = partner_breakend(r).unwrap();` | in the `partner_breakend(r).is_some()` branch |
| src/viral/graph.rs:516 | `min_join_molecules: *joins.iter().min().unwrap(),` | `joins` starts with two elements (the path's first and last links) |
| src/viral/graph.rs:520 | `.min(*joins.iter().min().unwrap() as u64),` | as above: `joins` is never empty |

`assert!` sites outside test modules, paths under `src/` (the guard reads this table too):

| site | call | class |
|---|---|---|
| `kmer.rs:92` | `assert!(k > 0 && k <= 31, "k must be 1..=31");` | INVARIANT: every `--kmer-size` is range-checked on entry (above) |
| `fusions/kmer_wall.rs:108` | `const _: () = assert!(4 * S_MATCH + S_MISMATCH > 0 && 3 * S_MATCH + S_MISMATCH < 0);` | compile-time: a `const` assertion over constants, evaluated by the compiler, never at run time |
| `fusions/kmer_wall.rs:120` | `const _: () = assert!(SUPPORT_LN100 > 3 * S_MATCH && SUPPORT_LN100 < 4 * S_MATCH);` | compile-time, as above |

Not listed: the eight `debug_assert!` and `debug_assert_eq!` sites outside test modules (in
`build_fusion_index.rs`, `fusion_report.rs`, `kmer.rs`, `fusions/mod.rs`,
`fusions/second_pass.rs` and three in `fusions/vcf.rs`). They are checked only when debug
assertions are compiled in; the release profile in `Cargo.toml` does not turn them on, so a
release build never evaluates them.
