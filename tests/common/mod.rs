use std::collections::{HashMap, HashSet};
use std::path::Path;

/// Run `kintsugi` with the given arguments and return the process output.
///
/// `SOURCE_DATE_EPOCH` is fixed so the report's run time is reproducible: tests that compare
/// two runs byte for byte would otherwise pass only when both runs land in the same second.
pub fn run_kintsugi(args: &[&str]) -> std::process::Output {
    std::process::Command::new(env!("CARGO_BIN_EXE_kintsugi"))
        .env("SOURCE_DATE_EPOCH", "1700000000")
        .args(args)
        .output()
        .expect("failed to execute kintsugi")
}

#[allow(dead_code)] // used by some test crates, not all
/// [`run_kintsugi`] with extra environment variables for the child process.
pub fn run_kintsugi_env(args: &[&str], env: &[(String, String)]) -> std::process::Output {
    std::process::Command::new(env!("CARGO_BIN_EXE_kintsugi"))
        .env("SOURCE_DATE_EPOCH", "1700000000")
        .envs(env.iter().map(|(k, v)| (k.as_str(), v.as_str())))
        .args(args)
        .output()
        .expect("failed to execute kintsugi")
}

#[allow(dead_code)] // used by some test crates, not all
/// htslib's own reference lookup pointed at an empty local directory: `REF_PATH` and
/// `REF_CACHE` name `<dir>/no-refs`, so a CRAM decoded without an explicitly set reference finds
/// nothing there and, with `REF_PATH` set, never falls back to a network service. A run that
/// decodes a CRAM under this environment did so with the reference it was given (audit 6 C6-029).
pub fn no_reference_lookup_env(dir: &Path) -> Vec<(String, String)> {
    let empty = dir.join("no-refs");
    std::fs::create_dir_all(&empty).unwrap();
    vec![
        (
            "REF_PATH".to_string(),
            format!("{}/%s", empty.to_str().unwrap()),
        ),
        (
            "REF_CACHE".to_string(),
            format!("{}/%2s/%2s/%s", empty.to_str().unwrap()),
        ),
    ]
}

#[allow(dead_code)] // used by some test crates, not all
/// Write `bam`'s records to `cram`, reference-compressed against a COPY of `fasta` that is
/// deleted afterwards. The header's `@SQ` lines carry each contig's `M5` (so htslib needs no
/// reference to write the header, and does not fall back to embedding the reference in the
/// CRAM) and no `UR:`: nothing the CRAM itself names can supply the reference. A reader decodes
/// it only with a reference it sets explicitly, or one htslib looks up by `M5` — which
/// [`no_reference_lookup_env`] points at an empty directory. Mapped records only are
/// reference-compressed; the caller's BAM must hold some for the test to mean anything.
pub fn bam_to_cram_with_an_unfindable_reference(bam: &Path, fasta: &Path, cram: &Path) {
    use rust_htslib::bam::{self, Read};
    // name -> uppercased sequence, from the FASTA itself.
    let mut seqs: HashMap<String, String> = HashMap::new();
    let mut name = String::new();
    for line in std::fs::read_to_string(fasta).unwrap().lines() {
        if let Some(n) = line.strip_prefix('>') {
            name = n.split_whitespace().next().unwrap().to_string();
            seqs.insert(name.clone(), String::new());
        } else {
            seqs.get_mut(&name)
                .unwrap()
                .push_str(&line.trim().to_ascii_uppercase());
        }
    }
    let conn = duckdb::Connection::open_in_memory().unwrap();
    let md5 = |s: &str| -> String {
        conn.query_row("SELECT md5(?)", duckdb::params![s], |r| r.get(0))
            .unwrap()
    };
    let dir = cram.parent().unwrap();
    let copy = dir.join(format!(
        "{}.gone.fa",
        cram.file_stem().unwrap().to_str().unwrap()
    ));
    std::fs::copy(fasta, &copy).unwrap();
    let fai = |p: &Path| std::path::PathBuf::from(format!("{}.fai", p.display()));
    std::fs::copy(fai(fasta), fai(&copy)).unwrap();
    {
        let mut r = bam::Reader::from_path(bam).unwrap();
        let text = String::from_utf8_lossy(r.header().as_bytes()).into_owned();
        let with_m5: String = text
            .lines()
            .map(|l| {
                let sn = l
                    .split('\t')
                    .find_map(|f| f.strip_prefix("SN:"))
                    .filter(|_| l.starts_with("@SQ\t"));
                match sn {
                    Some(sn) => format!("{l}\tM5:{}\n", md5(&seqs[sn])),
                    None => format!("{l}\n"),
                }
            })
            .collect();
        let view = bam::HeaderView::from_bytes(with_m5.as_bytes());
        let header = bam::Header::from_template(&view);
        let mut w = bam::Writer::from_path(cram, &header, bam::Format::Cram).unwrap();
        w.set_reference(&copy).unwrap();
        for rec in r.records() {
            w.write(&rec.unwrap()).unwrap();
        }
    }
    std::fs::remove_file(&copy).unwrap();
    std::fs::remove_file(fai(&copy)).unwrap();
}

/// Run `kintsugi` and panic with stdout/stderr if it exits non-zero.
pub fn assert_kintsugi_success(args: &[&str]) {
    let out = run_kintsugi(args);
    if !out.status.success() {
        panic!(
            "kintsugi {:?} failed ({})\nstdout: {}\nstderr: {}",
            args,
            out.status,
            String::from_utf8_lossy(&out.stdout),
            String::from_utf8_lossy(&out.stderr),
        );
    }
}

/// Count rows in a Parquet file using an in-memory DuckDB connection.
pub fn parquet_count(path: &Path) -> i64 {
    let conn = duckdb::Connection::open_in_memory().unwrap();
    conn.query_row(
        &format!("SELECT COUNT(*) FROM read_parquet('{}')", path.display()),
        [],
        |row| row.get(0),
    )
    .unwrap()
}

/// Fetch a single integer column from a Parquet file with the given WHERE clause.
pub fn parquet_query_i32(path: &Path, column: &str, where_clause: &str) -> i32 {
    let conn = duckdb::Connection::open_in_memory().unwrap();
    conn.query_row(
        &format!(
            "SELECT {column} FROM read_parquet('{}') WHERE {where_clause} LIMIT 1",
            path.display()
        ),
        [],
        |row| row.get(0),
    )
    .unwrap()
}

/// Fetch a single i64 column from a Parquet file with the given WHERE clause.
pub fn parquet_query_i64(path: &Path, column: &str, where_clause: &str) -> i64 {
    let conn = duckdb::Connection::open_in_memory().unwrap();
    conn.query_row(
        &format!(
            "SELECT {column} FROM read_parquet('{}') WHERE {where_clause} LIMIT 1",
            path.display()
        ),
        [],
        |row| row.get(0),
    )
    .unwrap()
}

/// Fetch a single string column from a Parquet file with the given WHERE clause.
pub fn parquet_query_str(path: &Path, column: &str, where_clause: &str) -> String {
    let conn = duckdb::Connection::open_in_memory().unwrap();
    conn.query_row(
        &format!(
            "SELECT {column} FROM read_parquet('{}') WHERE {where_clause} LIMIT 1",
            path.display()
        ),
        [],
        |row| row.get(0),
    )
    .unwrap()
}

/// The fixture suite's pinned caller configuration.
///
/// The binary's defaults are the DEFAULT configuration; these fixtures were built against
/// the permissive pre-defaults (no support floors, no ceilings, no reference-kmer
/// features) and pin them EXPLICITLY so each test keeps measuring exactly what it measured.
/// A flag the test passes itself wins: `fusions_args` drops the pinned copy.
const PINNED: &[(&str, &str)] = &[
    // The junction gate counts the representative contig's independent molecules (audit 7
    // C7-004); it counted spanning fragment names, where this was 5. 3 keeps the separation the
    // fixtures were built for: the two-isoform pair's strong junction (8 fragments, 4 molecules)
    // passes and its weak one (2 fragments, 2 molecules) does not.
    ("--min-junction-spanning-molecules", "3"),
    ("--min-contig-molecules", "0"),
    ("--min-arm-kmer-run", "0"),
    ("--min-distinct-starts", "0"),
    ("--max-contig-mm-rate", "off"),
    ("--max-contig-dup-ratio", "off"),
    ("--junction-boundaries", "false"),
    ("--marker-metrics", "false"),
    ("--marker-support", "false"),
    ("--seed-novel-first", "false"),
    // The identity gate is on by default; the fixtures' positions sidecars are built at
    // stride 1 (every unique k-mer of a small synthetic genome), not the default 4, which the
    // gate refuses. Off here so each fixture keeps placing what it placed. The gate itself is
    // tested in tests/artifact_identity.rs, the default included.
    ("--require-artifact-fingerprints", "false"),
];

/// `fusions` + the pinned config (minus any flag `extra` sets itself) + `extra`.
pub fn fusions_args(extra: &[&str]) -> Vec<String> {
    let mut v = vec!["fusions".to_string()];
    for (flag, val) in PINNED {
        if !extra.contains(flag) {
            v.push(flag.to_string());
            v.push(val.to_string());
        }
    }
    v.extend(extra.iter().map(|s| s.to_string()));
    v
}

/// Run `kintsugi fusions` under the pinned fixture configuration.
pub fn run_fusions(extra: &[&str]) -> std::process::Output {
    let v = fusions_args(extra);
    run_kintsugi(&v.iter().map(String::as_str).collect::<Vec<_>>())
}

/// Run `kintsugi fusions` under the pinned fixture configuration; panic on failure.
pub fn assert_fusions_success(extra: &[&str]) {
    let v = fusions_args(extra);
    assert_kintsugi_success(&v.iter().map(String::as_str).collect::<Vec<_>>());
}

/// The `--vcf-output` record of a rejected junction with exactly one wall, checked as a VCF 4.2
/// single breakend with its own reason in `FILTER` (`filter`, the junction TSV's): event `event`
/// (`J<n>`) has exactly one record, written from the one wall the
/// junction TSV places (`breakpoint_a` or `breakpoint_b`; the other `NA`): `ID` `<event>:0` from
/// gene A's wall, `<event>:1` from gene B's, `POS` that wall, `ALT` `t.` or `.t` with `t` the
/// record's `REF`, `SVTYPE=BND` with no `MATEID` (the partner position is unresolved), no
/// anatomy, and the `KS_RESCUE_WOULD_PASS` flag exactly when `rescue`. Every `INFO` key it carries
/// and its `FILTER` are declared in the header, the flag as `Number=0,Type=Flag`. Returns the
/// record's fields, for the caller's orientation check.
pub fn assert_one_wall_single_breakend(
    vcf: &str,
    event: &str,
    breakpoint_a: &str,
    breakpoint_b: &str,
    filter: &str,
    rescue: bool,
) -> Vec<String> {
    let recs: Vec<Vec<String>> = vcf
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| l.split('\t').map(str::to_string).collect())
        .filter(|f: &Vec<String>| {
            f[7].split(';')
                .any(|kv| kv == format!("EVENT={event}").as_str())
        })
        .collect();
    assert_eq!(recs.len(), 1, "{event}: one record:\n{vcf}");
    let r = recs.into_iter().next().unwrap();
    assert_eq!(r.len(), 10, "{event}: ten columns: {r:?}");
    let (side, wall) = match (breakpoint_a, breakpoint_b) {
        (a, "NA") if a != "NA" => (0, a),
        ("NA", b) if b != "NA" => (1, b),
        other => panic!("{event}: exactly one wall is placed: {other:?}"),
    };
    assert_eq!(
        (r[1].as_str(), r[2].as_str(), r[6].as_str()),
        (wall, format!("{event}:{side}").as_str(), filter),
        "{event}: POS, ID, FILTER: {r:?}"
    );
    assert_eq!(r[3].len(), 1, "{event}: REF is one base: {r:?}");
    assert!(
        r[4] == format!("{}.", r[3]) || r[4] == format!(".{}", r[3]),
        "{event}: ALT {} is a single breakend on REF {}",
        r[4],
        r[3]
    );
    let info: HashMap<&str, &str> = r[7]
        .split(';')
        .map(|kv| kv.split_once('=').unwrap_or((kv, "")))
        .collect();
    assert_eq!(info.get("SVTYPE"), Some(&"BND"), "{r:?}");
    assert_eq!(info.get("KS_TYPE"), Some(&"junction"), "{r:?}");
    for absent in ["MATEID", "KS_ANATOMY", "KS_CHAIN"] {
        assert!(!info.contains_key(absent), "{event}: no {absent}: {r:?}");
    }
    assert_eq!(
        info.get("KS_RESCUE_WOULD_PASS"),
        rescue.then_some(&""),
        "{event}: the rescue flag: {r:?}"
    );
    let declared_info: HashSet<&str> = vcf
        .lines()
        .filter_map(|l| l.strip_prefix("##INFO=<ID="))
        .map(|l| l.split(',').next().unwrap())
        .collect();
    for k in info.keys() {
        assert!(
            declared_info.contains(k),
            "{event}: INFO {k} is declared:\n{vcf}"
        );
    }
    assert!(
        vcf.lines()
            .any(|l| l.starts_with("##INFO=<ID=KS_RESCUE_WOULD_PASS,Number=0,Type=Flag,")),
        "{vcf}"
    );
    assert!(
        vcf.lines()
            .any(|l| l.starts_with(&format!("##FILTER=<ID={filter},"))),
        "{event}: FILTER {filter} is declared:\n{vcf}"
    );
    r
}

#[allow(dead_code)] // used by some test crates, not all
/// `text` with every `"run_resources": {...}` object replaced by `"run_resources":<RUN>`: the QC
/// JSON's record of what the run cost (peak memory, threads, wall time), the one part of the
/// `fusions` outputs that varies between reruns of one input (OUTPUTS.md, QC JSON). It appears
/// pretty-printed in qc.json and compact in the report's embedded data; the object holds no
/// nested object, so it ends at the first `}`. Determinism and pinned-hash checks compare outputs
/// through this and nothing else.
pub fn mask_run_resources(text: &str) -> String {
    const KEY: &str = "\"run_resources\":";
    let mut out = String::with_capacity(text.len());
    let mut rest = text;
    while let Some(at) = rest.find(KEY) {
        let after = &rest[at + KEY.len()..];
        let body = after.trim_start();
        assert!(
            body.starts_with('{'),
            "run_resources is not an object: {body:.40}"
        );
        let end = body.find('}').expect("run_resources object closes");
        out.push_str(&rest[..at]);
        out.push_str("\"run_resources\":<RUN>");
        rest = &body[end + 1..];
    }
    out.push_str(rest);
    out
}

/// Every contig of a contigs FASTA keeps its credited second-pass recruits within the flood
/// cap's count: `n_recruited <= n_recruit_raw`. The run states the same invariant with a
/// `debug_assert!` (every credited recruit is counted by the cap), which a release build compiles
/// out; read from the output, it holds in every build. A contig with neither key is skipped.
#[allow(dead_code)]
pub fn assert_credited_recruits_within_cap(fasta: &str) {
    for head in fasta.lines().filter(|l| l.starts_with('>')) {
        let get = |k: &str| {
            head.split_whitespace()
                .find_map(|t| t.strip_prefix(k))
                .map(|v| v.parse::<usize>().unwrap())
        };
        if let (Some(credited), Some(raw)) = (get("n_recruited="), get("n_recruit_raw=")) {
            assert!(
                credited <= raw,
                "credited recruits beyond the flood cap's count: {head}"
            );
        }
    }
}
