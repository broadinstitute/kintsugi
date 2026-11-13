//! `kintsugi experimental sv` is isolated from the fusion caller: nothing in the fusion or genotype
//! code may depend on `src/sv/`. The dependency runs one way, so an SV change cannot move a fusion
//! call through shared state. (The pinned fusion-output hashes in `call_rows.rs` check the same
//! thing from the outputs' side.) The same rule holds for `src/viral/`.

use std::path::Path;

fn rust_files(dir: &Path, out: &mut Vec<std::path::PathBuf>) {
    for e in std::fs::read_dir(dir).unwrap() {
        let p = e.unwrap().path();
        if p.is_dir() {
            rust_files(&p, out);
        } else if p.extension().is_some_and(|x| x == "rs") {
            out.push(p);
        }
    }
}

#[test]
fn fusion_and_genotype_code_never_names_sv() {
    let src = Path::new(env!("CARGO_MANIFEST_DIR")).join("src");
    let mut files = Vec::new();
    rust_files(&src, &mut files);
    let guarded = |p: &Path| {
        let rel = p
            .strip_prefix(&src)
            .unwrap()
            .to_string_lossy()
            .replace('\\', "/");
        rel.starts_with("fusions/")
            || rel.starts_with("genotype/")
            || (rel.starts_with("fusion_") && !rel.contains('/'))
    };
    let mut bad = Vec::new();
    for f in files.iter().filter(|f| guarded(f)) {
        for (i, line) in std::fs::read_to_string(f).unwrap().lines().enumerate() {
            let code = line.split("//").next().unwrap_or("");
            // `sv` as a whole path segment (`sv::x`, `crate::sv`), not `csv::` or `fsv`.
            let names_sv = code.match_indices("sv").any(|(at, _)| {
                let before = code[..at].chars().next_back();
                let after = &code[at + 2..];
                !before.is_some_and(|c| c.is_alphanumeric() || c == '_')
                    && (after.starts_with("::")
                        || (code[..at].ends_with("::")
                            && !after.starts_with(|c: char| c.is_alphanumeric() || c == '_')))
            });
            if names_sv {
                bad.push(format!("{}:{}: {}", f.display(), i + 1, line.trim()));
            }
        }
    }
    assert!(
        bad.is_empty(),
        "fusion code depends on sv:\n{}",
        bad.join("\n")
    );
}

/// `kintsugi experimental viral-index` is isolated the same way: nothing in the fusion or
/// genotype code may name `src/viral/`.
#[test]
fn fusion_and_genotype_code_never_names_viral() {
    let src = Path::new(env!("CARGO_MANIFEST_DIR")).join("src");
    let mut files = Vec::new();
    rust_files(&src, &mut files);
    let mut bad = Vec::new();
    for f in &files {
        let rel = f
            .strip_prefix(&src)
            .unwrap()
            .to_string_lossy()
            .replace('\\', "/");
        let guarded = rel.starts_with("fusions/")
            || rel.starts_with("genotype/")
            || (rel.starts_with("fusion_") && !rel.contains('/'));
        if !guarded {
            continue;
        }
        for (i, line) in std::fs::read_to_string(f).unwrap().lines().enumerate() {
            let code = line.split("//").next().unwrap_or("");
            if code.contains("viral::") {
                bad.push(format!("{}:{}: {}", f.display(), i + 1, line.trim()));
            }
        }
    }
    assert!(
        bad.is_empty(),
        "fusion code depends on viral:\n{}",
        bad.join("\n")
    );
}
