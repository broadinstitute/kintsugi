//! Every output is complete or absent: each is written through `out_file::OutFile` (or
//! `write_atomic`), which writes a temporary file beside the destination and renames it into
//! place only when the content is complete, so a run that stops leaves no partial file under an
//! output's name (docs audit A6-13: the experimental SV outputs were written in place). This test
//! holds the rule for the source: no non-test code outside `src/out_file.rs` creates or writes a
//! file directly (`File::create`, `fs::write`, `OpenOptions::new`, `File::options`). BAMs are
//! written with `bam::Writer::from_path` on an `OutPath` staging path (or a temporary shard), which
//! this text test cannot tell from a final path; those sites are the staging rule's, not this one's.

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
fn no_output_is_created_in_place() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let mut files = Vec::new();
    rust_files(&root.join("src"), &mut files);
    let mut found = Vec::new();
    for f in files {
        if f.ends_with("src/out_file.rs") {
            continue;
        }
        let text = std::fs::read_to_string(&f).unwrap();
        // Test modules write fixtures; they sit after the file's first `#[cfg(test)]`.
        let code = text.split("#[cfg(test)]").next().unwrap_or("");
        for (i, line) in code.lines().enumerate() {
            // Each call not preceded by an identifier character (so not `OutFile::create`).
            let direct = [
                "File::create(",
                "fs::write(",
                "OpenOptions::new(",
                "File::options(",
            ]
            .iter()
            .any(|call| {
                line.match_indices(call).any(|(at, _)| {
                    !line[..at]
                        .chars()
                        .next_back()
                        .is_some_and(|c| c.is_ascii_alphanumeric() || c == '_')
                })
            });
            if direct && !line.trim_start().starts_with("//") {
                found.push(format!(
                    "{}:{}",
                    f.strip_prefix(root).unwrap().display(),
                    i + 1
                ));
            }
        }
    }
    assert!(
        found.is_empty(),
        "outputs created in place, not through out_file::OutFile: {found:?}"
    );
}
