//! Build identity for provenance: the git commit this binary was built from and whether tracked
//! files had uncommitted changes at build time. `CARGO_PKG_VERSION` alone names a release, and a
//! development build many commits past it reports the same string; a report or a copied metric
//! that cannot say which code produced it cannot be interpreted later.
//!
//! Exposed to the crate as `KINTSUGI_GIT_COMMIT` (a full hash, or `unknown`) and
//! `KINTSUGI_GIT_DIRTY` (`yes`, `no` or `unknown`). A build without a `.git` (a source archive,
//! a container context) reads `unknown` unless the builder sets both variables explicitly.

use std::process::Command;

fn git(args: &[&str]) -> Option<String> {
    let out = Command::new("git").args(args).output().ok()?;
    out.status
        .success()
        .then(|| String::from_utf8_lossy(&out.stdout).trim().to_string())
}

fn main() {
    println!("cargo:rerun-if-env-changed=KINTSUGI_GIT_COMMIT");
    println!("cargo:rerun-if-env-changed=KINTSUGI_GIT_DIRTY");
    let (commit, dirty) = match std::env::var("KINTSUGI_GIT_COMMIT") {
        Ok(c) if !c.is_empty() => (
            c,
            std::env::var("KINTSUGI_GIT_DIRTY").unwrap_or_else(|_| "unknown".into()),
        ),
        _ => match git(&["rev-parse", "HEAD"]) {
            Some(c) => {
                let dirty = git(&["status", "--porcelain", "--untracked-files=no"])
                    .map(|s| if s.is_empty() { "no" } else { "yes" }.to_string())
                    .unwrap_or_else(|| "unknown".into());
                (c, dirty)
            }
            None => ("unknown".into(), "unknown".into()),
        },
    };
    println!("cargo:rustc-env=KINTSUGI_GIT_COMMIT={commit}");
    println!("cargo:rustc-env=KINTSUGI_GIT_DIRTY={dirty}");

    // Re-run when the sources change (the dirty flag) or HEAD moves (the commit). Listing paths
    // replaces cargo's default of re-running on any file in the package, which would relink the
    // binary on every documentation edit. The dirty flag therefore reflects tracked changes as of
    // the last time one of these paths changed.
    for p in ["src", "Cargo.toml", "Cargo.lock", "build.rs"] {
        println!("cargo:rerun-if-changed={p}");
    }
    if let Some(gd) = git(&["rev-parse", "--git-dir"]) {
        println!("cargo:rerun-if-changed={gd}/HEAD");
        println!("cargo:rerun-if-changed={gd}/index");
    }
    if let (Some(cd), Some(head_ref)) = (
        git(&["rev-parse", "--git-common-dir"]),
        git(&["symbolic-ref", "-q", "HEAD"]),
    ) {
        println!("cargo:rerun-if-changed={cd}/{head_ref}");
        println!("cargo:rerun-if-changed={cd}/packed-refs");
    }
}
