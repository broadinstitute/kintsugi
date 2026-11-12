//! The build WDLs stage the reference FASTA and its `.fai` side by side (audit 7 C7-087).
//!
//! *Change after v0.1.27:* the fusion-index, reference-k-mer and positions WDLs declared
//! `fasta_index` but never placed it next to the FASTA, so an input localised into its own
//! directory (Terra Data Repo gives every file one) left the builder without the `.fai` it opens.
//! Each builder task now links both into `staged_ref/` under the FASTA's basename, as the fusions
//! task does, and passes that link to `--fasta`.

fn task_commands(wdl: &str) -> Vec<&str> {
    let mut out = Vec::new();
    let mut rest = wdl;
    while let Some(s) = rest.find("command <<<") {
        let tail = &rest[s..];
        let e = tail.find(">>>").expect("command block end");
        out.push(&tail[..e]);
        rest = &tail[e..];
    }
    out
}

fn check(file: &str, subcommand: &str) {
    let wdl = std::fs::read_to_string(format!("{}/wdl/{file}", env!("CARGO_MANIFEST_DIR")))
        .expect("the WDL");
    let cmd = task_commands(&wdl)
        .into_iter()
        .find(|c| c.contains(&format!("kintsugi {subcommand}")))
        .unwrap_or_else(|| panic!("{file}: no command running kintsugi {subcommand}"));
    let code: String = cmd
        .lines()
        .filter(|l| !l.trim_start().starts_with('#'))
        .collect::<Vec<_>>()
        .join("\n");
    assert!(
        code.contains("ln -s \"~{fasta}\" \"staged_ref/$(basename \"~{fasta}\")\""),
        "{file}: the FASTA is linked into staged_ref/ under its basename:\n{code}"
    );
    assert!(
        code.contains("ln -s \"~{fasta_index}\" \"staged_ref/$(basename \"~{fasta}\").fai\""),
        "{file}: the .fai is linked beside it:\n{code}"
    );
    assert!(
        code.contains("--fasta") && code.contains("\"staged_ref/$(basename \"~{fasta}\")\""),
        "{file}: --fasta names the staged link:\n{code}"
    );
    assert!(
        !code.contains("--fasta           ~{fasta}") && !code.contains("~{fasta} \\"),
        "{file}: --fasta no longer names the localised FASTA directly:\n{code}"
    );
}

#[test]
fn the_index_build_stages_the_fasta_beside_its_fai() {
    check("kintsugi_build_fusion_index.wdl", "build-fusion-index");
}

#[test]
fn the_reference_kmer_build_stages_the_fasta_beside_its_fai() {
    check(
        "kintsugi_build_reference_kmers.wdl",
        "build-reference-kmers",
    );
}

#[test]
fn the_positions_build_stages_the_fasta_beside_its_fai() {
    check(
        "kintsugi_build_reference_positions.wdl",
        "build-reference-positions",
    );
}
