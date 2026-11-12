//! The sample every fusions output names: its id, where the id came from, and the sample names
//! the BAM header's read groups give. Resolved once, before the heavy loads, and recorded in
//! provenance (so the parquet metadata, the provenance sidecar and the VCF header carry it on a
//! run with no calls too) and in the QC JSON.
//!
//! The id is the first column of every TSV and the VCF's sample column, so it must be one field:
//! an empty id or one holding a tab, newline or other control character is refused, from
//! `--sample-id` at parse time and from an `@RG SM` value before the index loads. A header whose
//! read groups name more than one sample is refused unless `--sample-id` names the sample: a BAM
//! merging two specimens must not be reported under the first one's name without a trace.

use anyhow::{bail, Context, Result};

/// The sample a run reports, and what the input said about it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct SampleIdentity {
    /// The id every output carries.
    pub id: String,
    /// Whether it came from `--sample-id` (else from the header's one `@RG SM`).
    pub from_flag: bool,
    /// Every distinct `SM` value of the header's `@RG` lines, in header order.
    pub bam_samples: Vec<String>,
}

impl SampleIdentity {
    /// Where the id came from, as provenance's `sample_id_source` writes it.
    pub(crate) fn source(&self) -> &'static str {
        if self.from_flag {
            "--sample-id"
        } else {
            "@RG SM"
        }
    }

    /// `bam_sample_names` as provenance writes it: a JSON array of the header's distinct
    /// `@RG SM` values (`[]` for a header without read groups: an unaligned import, FASTQ input).
    pub(crate) fn bam_samples_json(&self) -> String {
        let quoted: Vec<String> = self
            .bam_samples
            .iter()
            .map(|s| serde_json::Value::from(s.as_str()).to_string())
            .collect();
        format!("[{}]", quoted.join(","))
    }
}

/// Why `id` cannot name a sample, if it cannot: empty (or only whitespace), or holding a control
/// character (a tab or line break would split the TSV field and the VCF sample column).
pub(crate) fn problem(id: &str) -> Option<String> {
    if id.trim().is_empty() {
        return Some("it is empty".into());
    }
    id.chars().find(|c| c.is_control()).map(|c| {
        format!(
            "it contains a control character ({}), which would split the TSV field and the VCF \
             sample column it is written to",
            c.escape_default()
        )
    })
}

/// clap's parser for `--sample-id`.
pub(crate) fn parse_sample_id(s: &str) -> std::result::Result<String, String> {
    match problem(s) {
        Some(why) => Err(format!(
            "{why}; a sample id must be non-empty with no tab, newline, carriage return or other \
             control character"
        )),
        None => Ok(s.to_string()),
    }
}

/// Every distinct `SM` value of the `@RG` lines of a SAM header text, in header order.
pub(crate) fn bam_samples(header_text: &str) -> Vec<String> {
    let mut out: Vec<String> = Vec::new();
    for line in header_text.lines().filter(|l| l.starts_with("@RG\t")) {
        for sm in line.split('\t').filter_map(|f| f.strip_prefix("SM:")) {
            if !out.iter().any(|s| s == sm) {
                out.push(sm.to_string());
            }
        }
    }
    out
}

/// The sample from `--sample-id` (`given`, already checked by its parser) and the header text.
///
/// Without `--sample-id` the header must name exactly one sample, and a usable one. With it, the
/// header's names are recorded, and a header naming other samples only is warned about.
pub(crate) fn resolve(given: Option<&str>, header_text: &str) -> Result<SampleIdentity> {
    let bam_samples = bam_samples(header_text);
    let id = match given {
        Some(id) => {
            if let Some(why) = problem(id) {
                bail!("--sample-id {id:?} cannot name the sample: {why}");
            }
            if !bam_samples.is_empty() && !bam_samples.iter().any(|s| s == id) {
                tracing::warn!(
                    sample_id = %id,
                    bam_samples = %bam_samples.join(", "),
                    "--sample-id differs from every @RG SM in the BAM header; the outputs are \
                     labelled --sample-id, and provenance records both (bam_sample_names)"
                );
            }
            return Ok(SampleIdentity {
                id: id.to_string(),
                from_flag: true,
                bam_samples,
            });
        }
        None => match bam_samples.as_slice() {
            [] => bail!("--sample-id not provided and no SM tag found in BAM/CRAM @RG header"),
            [one] => one.clone(),
            many => bail!(
                "the BAM/CRAM header's read groups name {} samples ({}): one run reports one \
                 sample, and labelling every output with the first would hide the others. If \
                 the reads are one specimen under several names, pass --sample-id to name it \
                 (provenance then records the header's names); otherwise split the BAM by sample.",
                many.len(),
                many.join(", ")
            ),
        },
    };
    if let Some(why) = problem(&id) {
        bail!(
            "the BAM/CRAM header's @RG SM {id:?} cannot name the sample: {why}. Pass --sample-id \
             to name it."
        );
    }
    Ok(SampleIdentity {
        id,
        from_flag: false,
        bam_samples,
    })
}

/// [`resolve`] for a fusions run: reads the header of the run's BAM/CRAM (under `--fastq`, the
/// imported unaligned BAM, which has no read groups; clap requires `--sample-id` there).
pub(crate) fn resolve_for(args: &crate::cli::FusionsArgs) -> Result<SampleIdentity> {
    let header = crate::reads_input::header(args.bam())?;
    let header_text =
        std::str::from_utf8(header.as_bytes()).context("BAM header is not valid UTF-8")?;
    resolve(args.sample_id.as_deref(), header_text)
}

#[cfg(test)]
mod tests {
    use super::*;

    const ONE: &str = "@HD\tVN:1.6\n@RG\tID:a\tSM:S1\n@RG\tID:b\tSM:S1\tLB:x\n";
    const TWO: &str = "@HD\tVN:1.6\n@RG\tID:a\tSM:S1\n@RG\tID:b\tSM:S2\n";

    #[test]
    fn an_empty_or_control_character_id_is_refused() {
        for bad in ["", "  ", "S1\tX", "S1\nX", "S1\r", "\u{7}S1"] {
            assert!(parse_sample_id(bad).is_err(), "{bad:?}");
        }
        for ok in ["S1", "S 1", "S-1_a.b", "Ünïcode"] {
            assert_eq!(parse_sample_id(ok).unwrap(), ok);
        }
    }

    #[test]
    fn the_header_names_each_sample_once_in_order() {
        assert_eq!(bam_samples(ONE), vec!["S1"]);
        assert_eq!(bam_samples(TWO), vec!["S1", "S2"]);
        assert!(bam_samples("@HD\tVN:1.6\n@RG\tID:a\n").is_empty());
    }

    #[test]
    fn one_sample_resolves_from_the_header() {
        let s = resolve(None, ONE).unwrap();
        assert_eq!(s.id, "S1");
        assert!(!s.from_flag);
        assert_eq!(s.bam_samples_json(), "[\"S1\"]");
    }

    #[test]
    fn two_samples_without_sample_id_are_refused_naming_both() {
        let e = resolve(None, TWO).unwrap_err().to_string();
        assert!(
            e.contains("2 samples (S1, S2)") && e.contains("--sample-id"),
            "{e}"
        );
    }

    #[test]
    fn sample_id_names_the_run_and_the_header_is_recorded() {
        let s = resolve(Some("OTHER"), TWO).unwrap();
        assert_eq!(s.id, "OTHER");
        assert!(s.from_flag);
        assert_eq!(s.source(), "--sample-id");
        assert_eq!(s.bam_samples_json(), "[\"S1\",\"S2\"]");
    }

    #[test]
    fn a_header_sample_that_cannot_name_the_run_is_refused() {
        let e = resolve(None, "@RG\tID:a\tSM:\n").unwrap_err().to_string();
        assert!(e.contains("is empty"), "{e}");
        let e = resolve(None, "@RG\tID:a\tSM:S\u{1}1\n")
            .unwrap_err()
            .to_string();
        assert!(e.contains("control character"), "{e}");
    }

    #[test]
    fn no_read_group_and_no_sample_id_is_refused() {
        assert!(resolve(None, "@HD\tVN:1.6\n").is_err());
    }
}
