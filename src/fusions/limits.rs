//! What a run could not have found, for the run record (decision 8, 2026-11-04): which call classes
//! ran, the value of every setting that decides calls, and the method's known limitations by ID.
//!
//! Everything is copied, never recomputed: the classes and settings from the run's provenance
//! (`FusionsArgs::provenance`), the limitations from docs/LIMITATIONS.md, which is compiled into
//! the binary and read in its fixed entry format (`### L<n>.` heading, then a paragraph starting
//! `**In one line:**`). So the record's list and the page are the same text by construction, and
//! the tests below fail when the page's format drifts.

use std::collections::BTreeMap;

use serde::Serialize;

/// docs/LIMITATIONS.md as compiled into this binary.
const LIMITATIONS_MD: &str = include_str!("../../docs/LIMITATIONS.md");

/// One known limitation: its stable ID, its title and its one-line statement, as the page has them.
#[derive(Serialize, Clone, Debug, PartialEq)]
pub(crate) struct Limitation {
    pub(crate) id: String,
    pub(crate) title: String,
    pub(crate) statement: String,
}

/// One call class: whether it ran in this run, and what it needs to run.
#[derive(Serialize, Clone, Debug, PartialEq)]
pub(crate) struct CallClass {
    class: &'static str,
    ran: bool,
    needs: &'static str,
}

/// One call-deciding setting as the run resolved it.
#[derive(Serialize, Clone, Debug, PartialEq)]
pub(crate) struct Setting {
    key: String,
    value: String,
}

/// The run record's `limits`.
#[derive(Serialize, Clone, Debug, PartialEq)]
pub(crate) struct Limits {
    /// The call classes; a class that did not run is a class this run did not assess.
    call_classes: Vec<CallClass>,
    /// Every call-deciding setting the provenance records, in the CLI's order, then the derived
    /// values docs/LIMITATIONS.md refers to.
    settings: Vec<Setting>,
    /// docs/LIMITATIONS.md's entries, in order.
    limitations: Vec<Limitation>,
}

/// Values the provenance derives rather than takes from a flag, which docs/LIMITATIONS.md names
/// as given by the run record (L5).
const DERIVED_SETTINGS: &[&str] = &[
    "breakend_name_placement_floor",
    "reference_positions_sample_mod",
];

/// Call-changing arguments that are input files, not settings: they change calls by being given
/// (which classes run, what is read against them), and the provenance records each one's identity
/// under other keys (`input_reference`, `reference_kmers_fingerprint`,
/// `reference_positions_fingerprint` and their content digests), which the run record's artifacts
/// carry. Not copied as settings; whether they were given shows in `call_classes`.
const INPUT_FILES: &[&str] = &["reference", "reference_kmers", "reference_positions"];

/// docs/LIMITATIONS.md's entries in its fixed format. Panics only if the compiled page breaks the
/// format, which the tests below rule out for this binary.
pub(crate) fn limitations() -> Vec<Limitation> {
    parse_limitations(LIMITATIONS_MD).expect("docs/LIMITATIONS.md keeps its entry format")
}

fn parse_limitations(md: &str) -> Result<Vec<Limitation>, String> {
    let mut out = Vec::new();
    let mut rest = md;
    while let Some(at) = rest.find("\n### L") {
        rest = &rest[at + "\n### ".len()..];
        let (heading, body) = rest.split_once('\n').ok_or("a heading with no body")?;
        let (id, title) = heading
            .split_once(". ")
            .ok_or_else(|| format!("heading `{heading}` is not `L<n>. Title`"))?;
        let body = body.trim_start_matches('\n');
        let para = body.split("\n\n").next().unwrap_or("");
        let statement = para.strip_prefix("**In one line:**").ok_or_else(|| {
            format!("{id}: the first paragraph does not start `**In one line:**`")
        })?;
        out.push(Limitation {
            id: id.to_string(),
            title: title.trim().to_string(),
            statement: statement.split_whitespace().collect::<Vec<_>>().join(" "),
        });
    }
    Ok(out)
}

/// The call-deciding flags: every `kintsugi fusions` argument under the CLI's call-changing help
/// heading, by clap id (the provenance key, where the provenance records the setting).
pub(crate) fn call_changing_ids() -> Vec<String> {
    use clap::CommandFactory;
    let cmd = crate::cli::Cli::command();
    let fusions = cmd
        .find_subcommand("fusions")
        .expect("the CLI has a fusions subcommand");
    fusions
        .get_arguments()
        .filter(|a| a.get_help_heading() == Some(crate::cli::CALL_CHANGING))
        .map(|a| a.get_id().to_string())
        .collect()
}

/// The run's limits, from its provenance (`FusionsArgs::provenance`, as written).
pub(crate) fn build(provenance: &[(String, String)]) -> Limits {
    let p: BTreeMap<&str, &str> = provenance
        .iter()
        .map(|(k, v)| (k.as_str(), v.as_str()))
        .collect();
    let on = |k: &str| p.get(k) == Some(&"true");
    let call_classes = vec![
        CallClass {
            class: "pair",
            ran: true,
            needs: "the fusion index; always runs",
        },
        CallClass {
            class: "bridged",
            ran: on("breakends"),
            needs: "--reference-kmers, --reference-positions and --reference",
        },
        CallClass {
            class: "named_breakend",
            ran: on("breakend_names"),
            needs:
                "--reference-kmers, --reference-positions and --reference, with --breakend-names on",
        },
    ];
    let mut settings = Vec::new();
    let ids = call_changing_ids();
    for k in ids
        .iter()
        .map(String::as_str)
        .filter(|k| !INPUT_FILES.contains(k))
        .chain(DERIVED_SETTINGS.iter().copied())
    {
        if let Some(v) = p.get(k) {
            settings.push(Setting {
                key: k.to_string(),
                value: v.to_string(),
            });
        }
    }
    Limits {
        call_classes,
        settings,
        limitations: limitations(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The compiled page parses: IDs run L1, L2, ... with no gap or repeat, there is one entry per
    /// `### L` heading, and every one-liner is a non-empty sentence.
    #[test]
    fn the_limitations_page_parses_into_consecutive_ids_with_one_liners() {
        let l = limitations();
        let headings = LIMITATIONS_MD.matches("\n### L").count();
        assert_eq!(l.len(), headings, "one entry per `### L` heading");
        assert!(l.len() >= 16, "{} entries", l.len());
        for (i, e) in l.iter().enumerate() {
            assert_eq!(e.id, format!("L{}", i + 1), "IDs are consecutive: {e:?}");
            assert!(!e.title.is_empty(), "{e:?}");
            assert!(
                e.statement.len() > 20 && !e.statement.contains("**"),
                "{e:?}"
            );
            assert!(
                e.statement.ends_with('.'),
                "a one-liner is a sentence: {e:?}"
            );
        }
    }

    /// A broken entry is refused with the entry named, not skipped.
    #[test]
    fn a_page_that_breaks_the_format_is_refused() {
        let bad = "# x\n\n### L1. Title\n\nNo one-liner here.\n";
        let e = parse_limitations(bad).unwrap_err();
        assert!(e.contains("L1") && e.contains("In one line"), "{e}");
        let bad = "# x\n\n### L1 Title\n\n**In one line:** x.\n";
        assert!(parse_limitations(bad).is_err());
    }

    /// Every provenance key `FusionsArgs::provenance` can write, read from its source: each
    /// `"key".into()` literal in the function (values such as `"none"` come along and are
    /// harmless here).
    fn provenance_keys() -> std::collections::BTreeSet<String> {
        let src = include_str!("../cli.rs");
        let start = src
            .find("pub fn provenance(")
            .expect("FusionsArgs::provenance");
        let body = &src[start..];
        let end = body.find("\n    }\n").expect("end of provenance");
        let body = &body[..end];
        let mut keys = std::collections::BTreeSet::new();
        let mut rest = body;
        while let Some(at) = rest.find("\".into()") {
            let head = &rest[..at];
            if let Some(q) = head.rfind('"') {
                let k = &head[q + 1..];
                if !k.is_empty()
                    && k.chars()
                        .all(|c| c.is_ascii_lowercase() || c.is_ascii_digit() || c == '_')
                {
                    keys.insert(k.to_string());
                }
            }
            rest = &rest[at + 1..];
        }
        keys
    }

    /// Every call-deciding flag reaches the limits: it is a provenance key, so `build` copies its
    /// value, or it is an input file whose identity the provenance records otherwise. A flag added
    /// under the call-changing heading without a provenance key fails here.
    #[test]
    fn every_call_changing_flag_is_a_provenance_key_or_an_input_file() {
        let keys = provenance_keys();
        let missing: Vec<String> = call_changing_ids()
            .into_iter()
            .filter(|id| !keys.contains(id) && !INPUT_FILES.contains(&id.as_str()))
            .collect();
        assert!(
            missing.is_empty(),
            "call-changing flags with no provenance key: {missing:?}"
        );
        for k in DERIVED_SETTINGS {
            assert!(keys.contains(*k), "derived setting {k} is a provenance key");
        }
    }

    /// The classes come from the provenance's effective switches, and every call-changing setting
    /// the provenance holds is copied with its value, in the CLI's order.
    #[test]
    fn build_copies_the_classes_and_settings_from_provenance() {
        let ids = call_changing_ids();
        let mut prov: Vec<(String, String)> =
            ids.iter().map(|k| (k.clone(), format!("v-{k}"))).collect();
        prov.push(("breakends".into(), "true".into()));
        prov.push(("breakend_names".into(), "false".into()));
        prov.push(("breakend_name_placement_floor".into(), "25".into()));
        prov.push(("kintsugi_version".into(), "x".into()));
        let l = build(&prov);
        let ran: Vec<(&str, bool)> = l.call_classes.iter().map(|c| (c.class, c.ran)).collect();
        assert_eq!(
            ran,
            [("pair", true), ("bridged", true), ("named_breakend", false)]
        );
        let keys: Vec<&str> = l.settings.iter().map(|s| s.key.as_str()).collect();
        let mut want: Vec<&str> = ids
            .iter()
            .map(String::as_str)
            .filter(|k| !INPUT_FILES.contains(k))
            .collect();
        want.push("breakend_name_placement_floor");
        assert!(
            !keys.contains(&"reference"),
            "an input file is not a setting"
        );
        assert_eq!(
            keys, want,
            "every call-changing setting, in the CLI's order, then the derived ones"
        );
        let v = |k: &str| {
            l.settings
                .iter()
                .find(|s| s.key == k)
                .map(|s| s.value.clone())
        };
        assert_eq!(
            v("breakends").as_deref(),
            Some("true"),
            "the provenance's value, copied"
        );
        assert!(
            !keys.contains(&"kintsugi_version"),
            "not a call-deciding setting"
        );
        assert_eq!(l.limitations, limitations());
    }
}
