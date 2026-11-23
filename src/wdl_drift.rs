//! WDL default drift: the pipeline runs `wdl/kintsugi_fusions.wdl`, so a WDL input whose
//! default differs from the CLI default of the flag it drives changes what the pipeline does
//! without any CLI change showing it. The flag-name test in `tests/integration.rs` catches a
//! renamed flag; this one catches a changed default VALUE.
//!
//! For every input of the workflow's and the task's `input {}` blocks that drives a flag on the
//! task's command line, the WDL default (normalized: bool, number, string, or unset) must equal
//! the `fusions` subcommand's clap default, unless the difference is on `ALLOWED` with the reason
//! the pipeline deliberately differs. A clap flag whose help says it CHANGES CALLS must be driven
//! by some WDL input, unless it is on `UNEXPOSED` with a reason. Stale allowlist entries fail too,
//! so the list stays the current set of differences.
//!
//! The index workflow (`wdl/kintsugi_build_fusion_index.wdl`) is held to a different reference.
//! Its defaults are the INDEX RECIPE, which differs from the `build-fusion-index` CLI
//! defaults on purpose: the CLI's defaults build a minimal index with no genome scan (which needs
//! tens of GB), and moving them would silently change what every existing build script produces.
//! So the recipe is a table in docs/CONFIGURATION.md, and every index-WDL input that drives a build
//! flag must equal that table's value when the table lists it, and the CLI default otherwise.
//! Output switches and the thread count are exempt: they never change the index.

// Test-only (the module is declared `#[cfg(test)]` in main.rs); nested so the panic audit
// reads it as test code.
#[cfg(test)]
mod tests {
    use std::collections::BTreeMap;

    use clap::CommandFactory;

    const WDL: &str = include_str!("../wdl/kintsugi_fusions.wdl");

    /// (WDL input, flag, why the pipeline deliberately differs). `calls` marks a difference that
    /// changes calls when the pipeline runs with the WDL default.
    struct Allowed {
        input: &'static str,
        flag: &'static str,
        changes_calls: bool,
        why: &'static str,
    }

    /// The pipeline writes its deliverables by default; the CLI writes only what is asked for. Which
    /// outputs are requested never changes the calls (`tests/call_rows.rs`,
    /// `calls_are_identical_whatever_outputs_are_requested`).
    const OUTPUTS_ON: &str = "pipeline writes this output by default; outputs never change calls";

    const ALLOWED: &[Allowed] = &[
        Allowed {
            input: "emit_reads_bam",
            flag: "--reads-output",
            changes_calls: false,
            why: OUTPUTS_ON,
        },
        Allowed {
            input: "emit_tsv",
            flag: "--tsv-output",
            changes_calls: false,
            why: OUTPUTS_ON,
        },
        Allowed {
            input: "emit_breakpoints",
            flag: "--breakpoints-output",
            changes_calls: false,
            why: OUTPUTS_ON,
        },
        Allowed {
            input: "emit_qc",
            flag: "--fusion-qc-output",
            changes_calls: false,
            why: OUTPUTS_ON,
        },
        Allowed {
            input: "emit_fragments",
            flag: "--fusion-fragments-output",
            changes_calls: false,
            why: OUTPUTS_ON,
        },
        Allowed {
            input: "emit_contigs",
            flag: "--fusion-contigs-output",
            changes_calls: false,
            why: OUTPUTS_ON,
        },
        Allowed {
            input: "emit_html_report",
            flag: "--fusion-html-report",
            changes_calls: false,
            why: OUTPUTS_ON,
        },
        Allowed {
            input: "emit_junction_calls",
            flag: "--fusion-junction-calls",
            changes_calls: false,
            why: OUTPUTS_ON,
        },
        Allowed {
            input: "emit_vcf",
            flag: "--vcf-output",
            changes_calls: false,
            why: OUTPUTS_ON,
        },
        Allowed {
            input: "emit_breakends",
            flag: "--fusion-breakends-output",
            changes_calls: false,
            why: OUTPUTS_ON,
        },
        Allowed {
            input: "emit_named_breakends",
            flag: "--fusion-named-breakends-output",
            changes_calls: false,
            why: OUTPUTS_ON,
        },
        Allowed {
            input: "emit_vaf",
            flag: "--fusion-vaf-output",
            changes_calls: false,
            why: OUTPUTS_ON,
        },
        Allowed {
            input: "emit_novel_kmers",
            flag: "--fusion-novel-kmers-output",
            changes_calls: false,
            why: OUTPUTS_ON,
        },
        Allowed {
            input: "cpu",
            flag: "--threads",
            changes_calls: false,
            why: "the pipeline runs on a multi-core machine; outputs do not depend on the thread \
                  count (tests/call_rows.rs, outputs_are_byte_identical_run_to_run_and_across_threads)",
        },
    ];

    /// Call-changing flags the WDL deliberately does not expose: (flag, why). Every other flag
    /// documented as CHANGES CALLS has a WDL input whose default is checked above.
    const UNEXPOSED: &[(&str, &str)] = &[
        (
            "--bridge-min-verified-arm-molecules",
            "experimental and off by default (0): unsafe as a general search (its help says why), \
             so the pipeline always runs it off",
        ),
        (
            "--require-breakpoint",
            "on by default and part of the default configuration: turning it off readmits the \
             one-locus paralog class, which no default run may do, so the pipeline always runs \
             it at its default (docs audit A7-5)",
        ),
    ];

    #[derive(Clone, Debug)]
    enum Val {
        Unset,
        Bool(bool),
        Num(f64),
        Str(String),
    }

    impl Val {
        fn parse(raw: &str) -> Val {
            let s = raw.trim().trim_matches('"');
            match s {
                "true" => Val::Bool(true),
                "false" => Val::Bool(false),
                _ => s
                    .parse::<f64>()
                    .map(Val::Num)
                    .unwrap_or_else(|_| Val::Str(s.to_string())),
            }
        }
        fn same(&self, o: &Val) -> bool {
            match (self, o) {
                (Val::Unset, Val::Unset) => true,
                (Val::Bool(a), Val::Bool(b)) => a == b,
                (Val::Num(a), Val::Num(b)) => (a - b).abs() <= 1e-12 * a.abs().max(1.0),
                (Val::Str(a), Val::Str(b)) => a == b,
                _ => false,
            }
        }
        fn show(&self) -> String {
            match self {
                Val::Unset => "unset".into(),
                Val::Bool(b) => b.to_string(),
                Val::Num(n) => n.to_string(),
                Val::Str(s) => format!("{s:?}"),
            }
        }
    }

    /// How an input reaches a flag.
    #[derive(Clone, Copy, Debug, PartialEq, Eq)]
    enum Kind {
        /// `--flag ~{x}` or `~{"--flag " + x}` or `if select_first([x]) then "--flag true"`: the
        /// input's value is the flag's value; an unset optional passes nothing.
        Value,
        /// `~{true="--flag" false="" x}`: a switch; unset means false.
        Switch,
        /// `~{if x then "--flag " + output_path else ""}`: the input turns an output on.
        Gate,
    }

    /// The block after `header` up to the first line that is only `}`.
    fn block<'a>(text: &'a str, header: &str) -> &'a str {
        let s = text
            .find(header)
            .unwrap_or_else(|| panic!("{header} missing"))
            + header.len();
        let rest = &text[s..];
        let e = rest
            .lines()
            .scan(0usize, |off, l| {
                let at = *off;
                *off += l.len() + 1;
                Some((at, l))
            })
            .find(|(_, l)| l.trim() == "}")
            .map(|(at, _)| at)
            .expect("block end");
        &rest[..e]
    }

    /// `input {}` declarations: name -> default (`Unset` for an optional or required input without
    /// one).
    fn inputs(block: &str) -> BTreeMap<String, Val> {
        let mut out = BTreeMap::new();
        for line in block.lines() {
            let code = line.split('#').next().unwrap_or("").trim();
            let mut it = code.splitn(2, '=');
            let decl: Vec<&str> = it.next().unwrap_or("").split_whitespace().collect();
            if decl.len() != 2 {
                continue;
            }
            let v = it.next().map(Val::parse).unwrap_or(Val::Unset);
            out.insert(decl[1].to_string(), v);
        }
        out
    }

    fn ident(s: &str) -> &str {
        let e = s
            .find(|c: char| !(c.is_ascii_alphanumeric() || c == '_'))
            .unwrap_or(s.len());
        &s[..e]
    }

    fn flag_at(s: &str) -> &str {
        let e = s
            .find(|c: char| !(c.is_ascii_alphanumeric() || c == '-'))
            .unwrap_or(s.len());
        &s[..e]
    }

    /// (input, flag, kind) for every input the task's command block puts on the command line.
    fn mappings(cmd: &str, known: &BTreeMap<String, Val>) -> Vec<(String, String, Kind)> {
        let mut out = Vec::new();
        for line in cmd.lines() {
            let t = line.trim().trim_end_matches('\\').trim();
            if let Some(i) = t.find("true=\"--") {
                let flag = flag_at(&t[i + 6..]);
                let name = t
                    .trim_end_matches('}')
                    .split_whitespace()
                    .last()
                    .unwrap_or("");
                out.push((name.to_string(), flag.to_string(), Kind::Switch));
            } else if let Some(i) = t.find("select_first([") {
                let name = ident(&t[i + 14..]);
                let j = t.find("then \"--").expect("select_first maps to a flag") + 6;
                out.push((name.to_string(), flag_at(&t[j..]).to_string(), Kind::Value));
            } else if let Some(i) = t.find("\"--") {
                let flag = flag_at(&t[i + 1..]);
                let after = &t[i + 1..];
                let plus = after.find('+').map(|p| ident(after[p + 1..].trim_start()));
                match plus {
                    Some(name) if known.contains_key(name) => {
                        out.push((name.to_string(), flag.to_string(), Kind::Value));
                    }
                    _ => {
                        // An output path: the gate is the condition's first input.
                        if let Some(c) = t.find("~{if ") {
                            let cond = ident(t[c + 5..].trim_start_matches('('));
                            if known.contains_key(cond) {
                                out.push((cond.to_string(), flag.to_string(), Kind::Gate));
                            }
                        }
                    }
                }
            } else if t.starts_with("--") {
                let flag = flag_at(t);
                if let Some(i) = t.find("~{") {
                    let name = ident(&t[i + 2..]);
                    if known.contains_key(name) {
                        out.push((name.to_string(), flag.to_string(), Kind::Value));
                    }
                }
            }
        }
        out
    }

    /// The `fusions` subcommand's flags: long name -> (default, help says CHANGES CALLS, emit-only).
    fn clap_defaults() -> BTreeMap<String, (Val, bool, bool)> {
        let cmd = crate::cli::Cli::command();
        let fu = cmd.find_subcommand("fusions").expect("fusions subcommand");
        let mut out = BTreeMap::new();
        for a in fu.get_arguments() {
            let Some(long) = a.get_long() else { continue };
            let d = a
                .get_default_values()
                .first()
                .map(|v| Val::parse(&v.to_string_lossy()))
                .unwrap_or(Val::Unset);
            let help = format!(
                "{} {}",
                a.get_help().map(|h| h.to_string()).unwrap_or_default(),
                a.get_long_help().map(|h| h.to_string()).unwrap_or_default()
            );
            let emit_only = a.get_help_heading() == Some("Diagnostic / emit-only outputs");
            // A flag that changes calls is never presented as emit-only: its help says CHANGES
            // CALLS exactly when it sits under the call-changing heading.
            let says = help.contains("CHANGES CALLS");
            let heading = a.get_help_heading() == Some(crate::cli::CALL_CHANGING);
            assert!(
                says == heading && !(says && emit_only),
                "--{long}: help says CHANGES CALLS = {says}, under the call-changing heading = \
                 {heading}; the two must agree"
            );
            out.insert(
                format!("--{long}"),
                (d, help.contains("CHANGES CALLS"), emit_only),
            );
        }
        out
    }

    /// One difference: (block, input, flag, WDL default, CLI default).
    type Diff = (&'static str, String, String, String, String);

    fn differences() -> (Vec<Diff>, Vec<String>) {
        let clap = clap_defaults();
        let task = WDL.find("\ntask Fusions").expect("task Fusions");
        let task_inputs = inputs(block(&WDL[task..], "input {"));
        let wf = WDL.find("\nworkflow ").expect("workflow");
        let wf_inputs = inputs(block(&WDL[wf..], "input {"));
        let cmd = {
            let s = WDL.find("\n    command <<<").expect("command block");
            let r = &WDL[s..];
            &r[..r.find(">>>").expect("command block end")]
        };
        let maps = mappings(cmd, &task_inputs);
        let mut diffs = Vec::new();
        for (bname, decls) in [("workflow", &wf_inputs), ("task", &task_inputs)] {
            for (input, flag, kind) in &maps {
                let Some(w) = decls.get(input) else { continue };
                let (c, _, _) = clap
                    .get(flag)
                    .unwrap_or_else(|| panic!("the WDL passes {flag}, which `fusions` lacks"));
                let (w_eff, c_eff) = match kind {
                    Kind::Value if matches!(w, Val::Unset) => continue,
                    Kind::Value => (w.clone(), c.clone()),
                    Kind::Switch => (
                        match w {
                            Val::Unset => Val::Bool(false),
                            v => v.clone(),
                        },
                        c.clone(),
                    ),
                    // A gate passes the output flag when true: compare "output on" to the CLI's
                    // "no output" (the flag's default is unset).
                    Kind::Gate => (
                        Val::Bool(matches!(w, Val::Bool(true))),
                        Val::Bool(!matches!(c, Val::Unset)),
                    ),
                };
                if !w_eff.same(&c_eff) {
                    diffs.push((
                        bname,
                        input.clone(),
                        flag.clone(),
                        w_eff.show(),
                        c_eff.show(),
                    ));
                }
            }
        }
        let mapped: std::collections::HashSet<&str> =
            maps.iter().map(|(_, f, _)| f.as_str()).collect();
        let unexposed = clap
            .iter()
            .filter(|(f, (_, calls, _))| *calls && !mapped.contains(f.as_str()))
            .map(|(f, _)| f.clone())
            .collect();
        (diffs, unexposed)
    }

    /// The pipeline runs with the artifact-identity gate ON: its workflow input defaults
    /// to true, the task receives it, and the command passes its value (the binary's default is
    /// also on, so a switch could not turn it off). Left unset (as it once was) the gate was
    /// opt-in on both surfaces while docs/CONFIGURATION.md made it part of the default configuration.
    #[test]
    fn the_fusions_wdl_requires_artifact_fingerprints_by_default() {
        let wf = WDL.find("\nworkflow ").expect("workflow");
        let wf_inputs = inputs(block(&WDL[wf..], "input {"));
        assert!(
            matches!(
                wf_inputs.get("require_artifact_fingerprints"),
                Some(Val::Bool(true))
            ),
            "workflow default: {:?}",
            wf_inputs.get("require_artifact_fingerprints")
        );
        let task = WDL.find("\ntask Fusions").expect("task Fusions");
        let task_block = block(&WDL[task..], "input {");
        assert!(
            task_block
                .lines()
                .any(|l| l.split_whitespace().collect::<Vec<_>>()
                    == ["Boolean", "require_artifact_fingerprints"]),
            "the task takes it as a required Boolean, so the workflow value always arrives"
        );
        let task_inputs = inputs(task_block);
        let cmd = {
            let s = WDL.find("\n    command <<<").expect("command block");
            let r = &WDL[s..];
            &r[..r.find(">>>").expect("command block end")]
        };
        let maps = mappings(cmd, &task_inputs);
        assert!(
            maps.iter().any(|m| m.0 == "require_artifact_fingerprints"
                && m.1 == "--require-artifact-fingerprints"
                && m.2 == Kind::Value),
            "the command passes --require-artifact-fingerprints the input's value: a switch \
             passes nothing for false, and the binary's default (on) would then win"
        );
    }

    #[test]
    fn wdl_defaults_match_the_cli_or_are_allowlisted() {
        let (diffs, unexposed) = differences();
        let allowed = |i: &str, f: &str| ALLOWED.iter().any(|a| a.input == i && a.flag == f);
        let bad: Vec<&Diff> = diffs.iter().filter(|d| !allowed(&d.1, &d.2)).collect();
        let table = |rows: &[&Diff]| {
            rows.iter()
                .map(|(b, i, f, w, c)| format!("  {b:8} {i:32} {f:36} WDL {w:10} CLI {c}"))
                .collect::<Vec<_>>()
                .join("\n")
        };
        assert!(
            bad.is_empty(),
            "WDL defaults that differ from the CLI (fix one side, or allowlist with a reason):\n{}",
            table(&bad)
        );
        let stale: Vec<&str> = ALLOWED
            .iter()
            .filter(|a| !diffs.iter().any(|d| d.1 == a.input && d.2 == a.flag))
            .map(|a| a.input)
            .collect();
        assert!(
            stale.is_empty(),
            "allowlisted but no longer different: {stale:?}"
        );
        let bad_unexposed: Vec<&String> = unexposed
            .iter()
            .filter(|f| !UNEXPOSED.iter().any(|(u, _)| u == f))
            .collect();
        assert!(
            bad_unexposed.is_empty(),
            "flags that CHANGE CALLS but no WDL input drives: {bad_unexposed:?}"
        );
        let stale_u: Vec<&str> = UNEXPOSED
            .iter()
            .filter(|(u, _)| !unexposed.iter().any(|f| f == u))
            .map(|(u, _)| *u)
            .collect();
        assert!(stale_u.is_empty(), "UNEXPOSED but now exposed: {stale_u:?}");
        // Every allowlist entry says why. A call-changing difference must never be allowlisted
        // silently: it is listed here and fails until someone decides it (flip the flag knowingly).
        for a in ALLOWED {
            assert!(!a.why.is_empty(), "{} needs a reason", a.input);
            assert!(
                !a.changes_calls,
                "{} -> {} changes calls: resolve it, do not allowlist it",
                a.input, a.flag
            );
        }
    }

    /// Audit 7 C7-028: the assembly stages ON by default that rewrite contigs say CHANGES CALLS,
    /// so the drift rule holds the WDL inputs that drive them; and the default command line
    /// drives them (repool both seeds, novel-first seeding, the boundary scan).
    #[test]
    fn default_on_assembly_stages_are_call_changing_and_on() {
        let d = clap_defaults();
        for f in [
            "--fusion-repool-flips",
            "--fusion-repool-mismatches",
            "--seed-novel-first",
            "--junction-boundaries",
        ] {
            assert!(d[f].1, "{f}: its help must say CHANGES CALLS");
        }
        let cli = <crate::cli::Cli as clap::Parser>::parse_from([
            "kintsugi",
            "fusions",
            "--bam",
            "x.bam",
            "--index",
            "x.duckdb",
            "--sample-id",
            "S",
            "--output",
            "x.parquet",
        ]);
        let crate::cli::Command::Fusions(a) = cli.command else {
            panic!("fusions")
        };
        assert!(a.fusion_repool_flips > 0 && a.fusion_repool_mismatches > 0);
        assert!(a.seed_novel_first && a.junction_boundaries);
    }

    /// Audit 7 C7-104 (Mark: A): `--max-contig-dup-ratio` defaults to `off`, what its old 1.0
    /// default was in effect (`dup_ratio` is always below 1), so the setting says so.
    #[test]
    fn the_dup_ratio_ceiling_defaults_to_off() {
        let cli = <crate::cli::Cli as clap::Parser>::parse_from([
            "kintsugi",
            "fusions",
            "--bam",
            "x.bam",
            "--index",
            "x.duckdb",
            "--sample-id",
            "S",
            "--output",
            "x.parquet",
        ]);
        let crate::cli::Command::Fusions(a) = cli.command else {
            panic!("fusions")
        };
        assert_eq!(a.max_contig_dup_ratio.0, None);
    }

    const INDEX_WDL: &str = include_str!("../wdl/kintsugi_build_fusion_index.wdl");
    const CONFIGURATION: &str = include_str!("../docs/CONFIGURATION.md");
    const POSITIONS_WDL: &str = include_str!("../wdl/kintsugi_build_reference_positions.wdl");

    /// The positions sidecar's stride decides which short foreign arms place, and
    /// `fusions --require-artifact-fingerprints` refuses a sidecar built at any stride but the
    /// default one (`reference_positions::DEFAULT_SAMPLE_MOD`, audit 7 C7-005 a). The build
    /// WDL must default to that stride and pass it, or the pipeline builds a sidecar the default
    /// run refuses (fix review F5-6).
    #[test]
    fn the_positions_wdl_builds_at_the_validated_stride() {
        let wf = POSITIONS_WDL.find("\nworkflow ").expect("workflow");
        let wf_inputs = inputs(block(&POSITIONS_WDL[wf..], "input {"));
        let want = Val::parse(&crate::reference_positions::DEFAULT_SAMPLE_MOD.to_string());
        let got = wf_inputs
            .get("sample_mod")
            .expect("workflow input sample_mod");
        assert!(
            got.same(&want),
            "positions WDL sample_mod default {} is not the default stride {}",
            got.show(),
            want.show()
        );
        assert!(
            POSITIONS_WDL.contains("--sample-mod  ~{sample_mod}")
                || POSITIONS_WDL.contains("--sample-mod ~{sample_mod}"),
            "the positions WDL's command must pass --sample-mod ~{{sample_mod}}"
        );
    }

    /// The index recipe table: (WDL input, flag or `—`, value). A value of
    /// `required` means a required input with no default.
    fn recipe() -> Vec<(String, String, String)> {
        let start = CONFIGURATION
            .find("## The fusion index recipe")
            .expect("CONFIGURATION.md: recipe section");
        let sec = &CONFIGURATION[start..];
        let sec = &sec[..sec[3..].find("\n## ").map(|i| i + 3).unwrap_or(sec.len())];
        sec.lines()
            .filter(|l| l.starts_with("| `"))
            .map(|l| {
                let c: Vec<String> = l
                    .trim_matches('|')
                    .split('|')
                    .map(|c| c.trim().trim_matches('`').to_string())
                    .collect();
                assert!(c.len() >= 3, "recipe row needs input | flag | value: {l}");
                (c[0].clone(), c[1].clone(), c[2].clone())
            })
            .collect()
    }

    /// (input, flag) for every input the index task's command block puts on the command line,
    /// with whether it is an output switch (`if x then "--flag " + <output path>`).
    fn index_mappings(cmd: &str, known: &BTreeMap<String, Val>) -> Vec<(String, String, bool)> {
        let mut out = Vec::new();
        for line in cmd.lines() {
            let t = line.trim().trim_end_matches('\\').trim();
            if t.starts_with("--") {
                if let Some(i) = t.find("~{") {
                    let name = ident(&t[i + 2..]);
                    if known.contains_key(name) {
                        out.push((name.to_string(), flag_at(t).to_string(), false));
                    }
                }
                continue;
            }
            let Some(i) = t.find("\"--") else { continue };
            let flag = flag_at(&t[i + 1..]).to_string();
            let after = &t[i + 1..];
            let plus = after.find('+').map(|p| ident(after[p + 1..].trim_start()));
            let cond = t
                .find("~{if ")
                .map(|c| ident(t[c + 5..].trim_start_matches('(')));
            match (plus, cond) {
                (Some(n), _) if known.contains_key(n) => out.push((n.to_string(), flag, false)),
                (Some(_), Some(c)) if known.contains_key(c) => {
                    out.push((c.to_string(), flag, true))
                }
                (None, Some(c)) if known.contains_key(c) => out.push((c.to_string(), flag, false)),
                _ => {}
            }
        }
        out
    }

    fn build_index_clap() -> BTreeMap<String, Val> {
        let cmd = crate::cli::Cli::command();
        let b = cmd
            .find_subcommand("build-fusion-index")
            .expect("build-fusion-index subcommand");
        b.get_arguments()
            .filter_map(|a| {
                let long = a.get_long()?;
                let d = a
                    .get_default_values()
                    .first()
                    .map(|v| Val::parse(&v.to_string_lossy()))
                    .unwrap_or(Val::Unset);
                Some((format!("--{long}"), d))
            })
            .collect()
    }

    #[test]
    fn index_wdl_defaults_are_the_recipe_or_the_cli_default() {
        let wf = INDEX_WDL.find("\nworkflow ").expect("workflow");
        let wf_block = block(&INDEX_WDL[wf..], "input {");
        let wf_inputs = inputs(wf_block);
        let task = INDEX_WDL
            .find("\ntask BuildFusionIndex")
            .expect("task BuildFusionIndex");
        let task_inputs = inputs(block(&INDEX_WDL[task..], "input {"));
        let cmd = {
            let r = &INDEX_WDL[task..];
            let s = r.find("command <<<").expect("command block");
            &r[s..s + r[s..].find(">>>").expect("command end")]
        };
        let maps = index_mappings(cmd, &task_inputs);
        let clap = build_index_clap();
        let recipe = recipe();
        assert!(
            recipe.len() >= 8,
            "only {} recipe rows parsed",
            recipe.len()
        );
        let required = |name: &str| {
            wf_block.lines().any(|l| {
                let d: Vec<&str> = l
                    .split('#')
                    .next()
                    .unwrap_or("")
                    .split_whitespace()
                    .collect();
                d.len() == 2 && d[1] == name && !d[0].ends_with('?')
            })
        };
        let mut bad = Vec::new();
        // Every recipe row: the WDL declares it with exactly that default, and drives that flag.
        for (input, flag, value) in &recipe {
            let Some(w) = wf_inputs.get(input) else {
                bad.push(format!("recipe input {input} is not a workflow input"));
                continue;
            };
            if value == "required" {
                if !(matches!(w, Val::Unset) && required(input)) {
                    bad.push(format!("{input}: the recipe says required with no default"));
                }
            } else if !w.same(&Val::parse(value)) {
                bad.push(format!(
                    "{input}: WDL {} but the recipe says {value}",
                    w.show()
                ));
            }
            if flag != "—" {
                if !clap.contains_key(flag) {
                    bad.push(format!(
                        "recipe flag {flag} is not a build-fusion-index flag"
                    ));
                }
                if !maps.iter().any(|m| &m.0 == input && &m.1 == flag) {
                    bad.push(format!(
                        "{input} does not drive {flag} in the command block"
                    ));
                }
            }
        }
        // Every other flag-driving input: the CLI default, unless it is an output or threads.
        for (input, flag, output) in &maps {
            if *output || input == "threads" || recipe.iter().any(|r| &r.0 == input) {
                continue;
            }
            let Some(w) = wf_inputs.get(input) else {
                continue;
            };
            let c = clap
                .get(flag)
                .unwrap_or_else(|| panic!("the index WDL passes {flag}, which the CLI lacks"));
            if !matches!(w, Val::Unset) && !w.same(c) {
                bad.push(format!(
                    "{input} -> {flag}: WDL {} but CLI {} and not in the recipe table",
                    w.show(),
                    c.show()
                ));
            }
        }
        assert!(bad.is_empty(), "index WDL drift:\n  {}", bad.join("\n  "));
        // Guard the parser against a reformat that would silently map nothing.
        let has = |i: &str, f: &str| maps.iter().any(|m| m.0 == i && m.1 == f);
        assert!(has("kmer_size", "--kmer-size"));
        assert!(has("check_genome_uniqueness", "--check-genome-uniqueness"));
        assert!(has("max_genome_copies", "--max-genome-copies"));
        assert!(has("edit_distance_filter", "--edit-distance-filter"));
        assert!(has("panel_unique_genes", "--panel-unique-genes"));
        assert!(has("genes", "--genes"));
        assert!(maps.iter().any(|m| m.0 == "write_bed" && m.2));
    }

    /// The parser sees the command block's input-to-flag shapes (guards against a WDL reformat that
    /// would silently map nothing).
    #[test]
    fn the_parser_maps_every_command_shape() {
        let task = WDL.find("\ntask Fusions").expect("task Fusions");
        let ins = inputs(block(&WDL[task..], "input {"));
        let cmd = &WDL[WDL.find("\n    command <<<").unwrap()..];
        let maps = mappings(&cmd[..cmd.find(">>>").unwrap()], &ins);
        let has = |i: &str, f: &str, k: Kind| maps.iter().any(|m| m.0 == i && m.1 == f && m.2 == k);
        assert!(has("kmer_size", "--kmer-size", Kind::Value));
        assert!(has(
            "max_contig_mm_rate",
            "--max-contig-mm-rate",
            Kind::Value
        ));
        assert!(has(
            "emit_unique_anchor",
            "--emit-unique-anchor",
            Kind::Switch
        ));
        assert!(has("breakend_names", "--breakend-names", Kind::Value));
        assert!(has(
            "breakend_name_margin",
            "--breakend-name-margin",
            Kind::Value
        ));
        assert!(has(
            "breakend_name_min_molecules",
            "--breakend-name-min-molecules",
            Kind::Value
        ));
        assert!(has("emit_tsv", "--tsv-output", Kind::Gate));
        assert!(has("emit_vcf", "--vcf-output", Kind::Gate));
        assert!(has("vcf_pass_only", "--vcf-pass-only", Kind::Switch));
        assert!(has("min_novel_run", "--min-novel-run", Kind::Value));
        assert!(maps.len() >= 50, "only {} mappings parsed", maps.len());
        assert!(ins.len() >= 60, "only {} task inputs parsed", ins.len());
        let calls = clap_defaults().values().filter(|v| v.1).count();
        // 5 since --breakend-placement stopped changing calls (`kmer` is its only route).
        assert!(calls >= 5, "only {calls} flags say CHANGES CALLS");
    }

    /// The defaults a flag's help STATES, read from its long help: "`X` (default)", and "default"
    /// (any case) followed by "X", "is X", "of X" or "to X", where X is a number or a boolean.
    /// Other tokens after "default" (a word, a flag name) are prose, not a claim.
    fn stated_defaults(help: &str) -> Vec<Val> {
        let clean = |t: &str| -> Option<Val> {
            let t = t.trim_matches(|c: char| "`'\"(),;:.".contains(c));
            match Val::parse(t) {
                v @ (Val::Num(_) | Val::Bool(_)) => Some(v),
                _ => None,
            }
        };
        let words: Vec<&str> = help.split_whitespace().collect();
        let mut out = Vec::new();
        for (i, w) in words.iter().enumerate() {
            let lw = w.to_ascii_lowercase();
            if lw.starts_with("(default)") && i > 0 {
                out.extend(clean(words[i - 1]));
            }
            if lw.trim_matches(|c: char| !c.is_ascii_alphabetic()) == "default"
                && !lw.starts_with('(')
                && !lw.ends_with(')')
            {
                let mut j = i + 1;
                if matches!(words.get(j).copied(), Some("is" | "of" | "to")) {
                    j += 1;
                }
                if let Some(v) = words.get(j).and_then(|t| clean(t)) {
                    out.push(v);
                }
            }
        }
        out
    }

    /// Defaults a flag's help states for ANOTHER flag: (flag, stated value, whose default it is).
    /// Each entry must still match, so the list cannot go stale.
    const OTHER_FLAGS_DEFAULTS: &[(&str, &str, &str)] =
        &[("--min-anchor-kmers", "0", "--min-coherent-fragments")];

    /// `--help` must not state a default the flag does not have (F-063: `--min-distinct-starts`
    /// said "`0` (default) = off" while its default was 2). Every default a `fusions` flag's help
    /// states, in the shapes [`stated_defaults`] reads, must equal its clap default.
    #[test]
    fn help_states_only_the_defaults_the_flags_have() {
        let mut unused: Vec<&(&str, &str, &str)> = OTHER_FLAGS_DEFAULTS.iter().collect();
        let cmd = crate::cli::Cli::command();
        let fu = cmd.find_subcommand("fusions").expect("fusions subcommand");
        let mut wrong = Vec::new();
        let mut n_checked = 0;
        for a in fu.get_arguments() {
            let Some(long) = a.get_long() else { continue };
            let Some(d) = a.get_default_values().first() else {
                continue;
            };
            let d = Val::parse(&d.to_string_lossy());
            let help = a.get_long_help().or(a.get_help()).map(|h| h.to_string());
            for v in stated_defaults(&help.unwrap_or_default()) {
                n_checked += 1;
                let flag = format!("--{long}");
                if let Some(at) = unused
                    .iter()
                    .position(|(f, x, _)| *f == flag && v.same(&Val::parse(x)))
                {
                    let (_, _, other) = unused.remove(at);
                    let od = fu
                        .get_arguments()
                        .find(|o| o.get_long().map(|l| format!("--{l}")).as_deref() == Some(*other))
                        .and_then(|o| o.get_default_values().first())
                        .map(|x| Val::parse(&x.to_string_lossy()))
                        .unwrap_or(Val::Unset);
                    assert!(
                        v.same(&od),
                        "{flag} states {other}'s default as {}; it is {}",
                        v.show(),
                        od.show()
                    );
                    continue;
                }
                if !v.same(&d) {
                    wrong.push(format!(
                        "--{long}: help states default {}, clap default {}",
                        v.show(),
                        d.show()
                    ));
                }
            }
        }
        assert!(wrong.is_empty(), "{}", wrong.join("\n"));
        assert!(
            unused.is_empty(),
            "stale OTHER_FLAGS_DEFAULTS entries: {unused:?}"
        );
        assert!(n_checked >= 5, "only {n_checked} stated defaults found");
    }

    #[test]
    fn stated_defaults_reads_the_shapes_it_names() {
        let nums = |h: &str| -> Vec<String> { stated_defaults(h).iter().map(Val::show).collect() };
        assert_eq!(nums("`0` (default) = off."), ["0"]);
        assert_eq!(nums("Default 3 independent molecules"), ["3"]);
        assert_eq!(nums("the default is 6 (the default configuration)"), ["6"]);
        assert_eq!(
            nums("On by default; pass `--x false`"),
            Vec::<String>::new()
        );
        assert_eq!(nums("the default asks for only 2"), Vec::<String>::new());
    }

    /// Flags the provenance records that are not call-changing, and so may sit under the
    /// emit-only heading: (flag, why).
    const PROVENANCE_EMIT_ONLY: &[(&str, &str)] = &[
        (
            "--breakend-placement",
            "`kmer` is its only route (`sa` is refused), so it cannot move a call; recorded so a \
             command line naming it is auditable",
        ),
        (
            "--gene-annotation",
            "names anatomy segments in the outputs (KS_GENE, KS_CHAIN); changes what an output \
             says, not a call",
        ),
        (
            "--vcf-breakends",
            "adds lone-breakend records to the VCF; changes an output, not a call",
        ),
        (
            "--vcf-pass-only",
            "removes the judged candidates from the VCF, leaving the calls' records; changes an \
             output, not a call",
        ),
        (
            "--emit-unique-anchor",
            "fills the n_unique_anchored column; changes an output, not a call",
        ),
        (
            "--mane-summary",
            "chooses the transcript the HTML report's gene models and exon numbers use; changes \
             the report, not a call",
        ),
        (
            "--cytobands",
            "draws bands on the HTML report's genome-path chromosomes; changes the report, not \
             a call",
        ),
    ];

    /// The provenance keys `FusionsArgs::provenance` writes, read from its source.
    fn provenance_keys() -> Vec<String> {
        let t = include_str!("cli.rs");
        let start = t.find("pub fn provenance").expect("provenance fn");
        let end = start
            + t[start..]
                .find("\n    /// The BAM the run reads")
                .expect("end of provenance fn");
        // Every key is written `"key".into()`, on its line or the next one after `(`.
        let body = &t[start..end];
        let mut keys = Vec::new();
        let pieces: Vec<&str> = body.split("\".into()").collect();
        for piece in &pieces[..pieces.len() - 1] {
            let k = piece.rsplit('"').next().unwrap().to_string();
            if !k.is_empty()
                && k.chars().all(|c| c.is_ascii_lowercase() || c == '_')
                && !keys.contains(&k)
            {
                keys.push(k);
            }
        }
        keys
    }

    /// The provenance records every VERDICT-AFFECTING parameter, so a flag it records must not
    /// be presented under the emit-only heading (W9-4: ten call-changing flags,
    /// `--reference-kmers` among them, sat there), unless it is on `PROVENANCE_EMIT_ONLY` with a
    /// reason (the few emit-only inputs recorded because they change what an output says).
    #[test]
    fn no_flag_the_provenance_records_is_presented_as_emit_only() {
        let clap = clap_defaults();
        let keys = provenance_keys();
        let mut flags = Vec::new();
        for k in &keys {
            let name = k.strip_prefix("input_").unwrap_or(k);
            let flag = format!("--{}", name.replace('_', "-"));
            if clap.contains_key(&flag) {
                flags.push(flag);
            }
        }
        assert!(
            flags.len() >= 35,
            "only {} provenance flags found: {flags:?}",
            flags.len()
        );
        let allowed = |f: &str| PROVENANCE_EMIT_ONLY.iter().any(|(a, _)| *a == f);
        let bad: Vec<&String> = flags
            .iter()
            .filter(|f| clap[f.as_str()].2 && !allowed(f))
            .collect();
        assert!(
            bad.is_empty(),
            "recorded in provenance but under the emit-only heading: {bad:?}"
        );
        for (f, why) in PROVENANCE_EMIT_ONLY {
            assert!(!why.is_empty());
            assert!(
                flags.iter().any(|x| x == f) && clap[*f].2,
                "stale PROVENANCE_EMIT_ONLY entry: {f}"
            );
        }
    }

    /// The binary reads exactly `<fasta>.fai` at startup, and Terra Data Repo localises every
    /// file into its own directory, so the task links the FASTA and `reference_fasta_index`
    /// into one directory and passes the linked FASTA (as it does the BAM and its index, and as
    /// the genotype task does). The task once declared `reference_fasta_index` and never used
    /// it, so a TDR-sourced reference stopped the run ("cannot open FASTA index").
    #[test]
    fn the_reference_is_staged_beside_its_fai() {
        let task = WDL.find("\ntask Fusions").expect("task Fusions");
        let s = WDL[task..]
            .find("\n    command <<<")
            .expect("command block")
            + task;
        let cmd = &WDL[s..s + WDL[s..].find(">>>").expect("command block end")];
        let staging = cmd
            .lines()
            .filter(|l| !l.trim_start().starts_with('#'))
            .filter(|l| l.contains("ln -s"))
            .collect::<Vec<_>>()
            .join("\n");
        assert!(
            staging.contains("\"~{reference_fasta}\" \"staged_ref/")
                && staging.contains("\"~{reference_fasta_index}\" \"staged_ref/"),
            "the FASTA and its .fai are linked into staged_ref/:\n{staging}"
        );
        let reference_args: Vec<&str> = cmd
            .lines()
            .filter(|l| l.contains("\"--reference "))
            .collect();
        assert_eq!(reference_args.len(), 1, "{reference_args:?}");
        assert!(
            reference_args[0].contains(
                "\"--reference \\\"staged_ref/\" + basename(select_first([reference_fasta]))"
            ),
            "--reference is the staged FASTA: {}",
            reference_args[0]
        );
    }
}
