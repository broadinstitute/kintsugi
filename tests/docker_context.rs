//! The release image builds from a copy of only some of the repository (docker/Dockerfile's `COPY`
//! lines into the build stage), so a file the binary compiles in from outside `src/` must be
//! copied there too. v0.1.31's image failed to build because `src/fusions/limits.rs` compiles in
//! `docs/LIMITATIONS.md`, which the build stage did not have; every local and CI build had the
//! whole tree and passed.

use std::path::{Path, PathBuf};

/// Every `include_str!`/`include_bytes!` target in production code (before a file's first
/// `#[cfg(test)]`) that lies outside `src/`, as a repository-relative path.
fn production_includes_outside_src(root: &Path) -> Vec<(PathBuf, String)> {
    let mut out = Vec::new();
    let mut stack = vec![root.join("src")];
    while let Some(dir) = stack.pop() {
        for e in std::fs::read_dir(&dir).unwrap() {
            let p = e.unwrap().path();
            if p.is_dir() {
                stack.push(p);
                continue;
            }
            if p.extension().and_then(|x| x.to_str()) != Some("rs") {
                continue;
            }
            let text = std::fs::read_to_string(&p).unwrap();
            let prod = &text[..text.find("#[cfg(test)]").unwrap_or(text.len())];
            for mac in ["include_str!(\"", "include_bytes!(\""] {
                let mut rest = prod;
                while let Some(at) = rest.find(mac) {
                    let tail = &rest[at + mac.len()..];
                    let rel = &tail[..tail.find('"').unwrap()];
                    let target = p.parent().unwrap().join(rel);
                    let target = normalise(&target);
                    let rel_root = target.strip_prefix(root).unwrap().to_path_buf();
                    if !rel_root.starts_with("src") {
                        out.push((
                            p.strip_prefix(root).unwrap().to_path_buf(),
                            rel_root.display().to_string(),
                        ));
                    }
                    rest = &tail[1..];
                }
            }
        }
    }
    out.sort();
    out
}

/// `a/b/../c` as `a/c`, without touching the filesystem.
fn normalise(p: &Path) -> PathBuf {
    let mut out = PathBuf::new();
    for c in p.components() {
        match c {
            std::path::Component::ParentDir => {
                out.pop();
            }
            std::path::Component::CurDir => {}
            other => out.push(other),
        }
    }
    out
}

/// The sources the Dockerfile's build stage copies in: every `COPY` before the runtime stage, its
/// sources (all but the last argument), excluding `--from` copies.
fn builder_copies(dockerfile: &str) -> Vec<String> {
    let start = dockerfile.find("FROM ").expect("a FROM line");
    let rest = &dockerfile[start + 5..];
    let builder = &rest[..rest.find("\nFROM ").unwrap_or(rest.len())];
    builder
        .lines()
        .filter(|l| l.starts_with("COPY ") && !l.contains("--from"))
        .flat_map(|l| {
            let parts: Vec<&str> = l.split_whitespace().skip(1).collect();
            parts[..parts.len() - 1]
                .iter()
                .map(|s| s.trim_end_matches('/').to_string())
                .collect::<Vec<_>>()
        })
        .collect()
}

#[test]
fn every_file_the_binary_compiles_in_is_copied_into_the_image_build() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let dockerfile = std::fs::read_to_string(root.join("docker/Dockerfile")).unwrap();
    let copies = builder_copies(&dockerfile);
    assert!(
        copies.iter().any(|c| c == "src"),
        "the build stage copies src/: {copies:?}"
    );
    let includes = production_includes_outside_src(root);
    assert!(
        includes.iter().any(|(_, t)| t == "docs/LIMITATIONS.md"),
        "the scan finds limits.rs's include (else it is not scanning): {includes:?}"
    );
    let missing: Vec<&(PathBuf, String)> = includes
        .iter()
        .filter(|(_, t)| {
            !copies
                .iter()
                .any(|c| t == c || t.starts_with(&format!("{c}/")))
        })
        .collect();
    assert!(
        missing.is_empty(),
        "compiled-in files docker/Dockerfile's build stage does not copy (add a COPY line): {missing:?}"
    );
}
