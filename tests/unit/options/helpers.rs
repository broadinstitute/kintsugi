//! Shared helpers for the option tests: parsing through the real `Cli`, and the table of
//! one-option-at-a-time cases each subcommand's test file fills in.

use clap::{CommandFactory, Parser};

use crate::cli::Cli;

/// One accepted option: the flag it exercises, the arguments that set it, and the assertions on
/// the parsed struct.
pub struct Case<A> {
    pub flag: &'static str,
    pub args: &'static [&'static str],
    pub check: fn(&A),
}

/// Parse `kintsugi <args...>`.
pub fn try_parse(args: &[&str]) -> Result<Cli, clap::Error> {
    Cli::try_parse_from(std::iter::once("kintsugi").chain(args.iter().copied()))
}

/// Parse `kintsugi <args...>` and return the error it must produce, as rendered text.
pub fn refusal(args: &[&str]) -> String {
    match try_parse(args) {
        Ok(cli) => panic!("expected a parse error for {args:?}, parsed {cli:?}"),
        Err(e) => e.to_string(),
    }
}

/// The error kind of a refused parse.
pub fn refusal_kind(args: &[&str]) -> clap::error::ErrorKind {
    match try_parse(args) {
        Ok(cli) => panic!("expected a parse error for {args:?}, parsed {cli:?}"),
        Err(e) => e.kind(),
    }
}

/// The clap definition of the subcommand at `path` (`["experimental", "sv"]`).
pub fn subcommand(path: &[&str]) -> clap::Command {
    let mut cmd = Cli::command();
    for name in path {
        cmd = cmd
            .find_subcommand(name)
            .unwrap_or_else(|| panic!("no subcommand {name}"))
            .clone();
    }
    cmd
}

/// Every long option name a subcommand defines, hidden ones included, `help` and `version` not.
pub fn long_options(path: &[&str]) -> Vec<String> {
    let mut v: Vec<String> = subcommand(path)
        .get_arguments()
        .filter_map(|a| a.get_long().map(str::to_string))
        .filter(|l| l != "help" && l != "version")
        .collect();
    v.sort();
    v
}

/// `args` with each `(flag, value)` of `base` prepended unless `args` already names the flag.
pub fn with_base(prefix: &[&str], base: &[(&str, &str)], args: &[&str]) -> Vec<String> {
    let mut v: Vec<String> = prefix.iter().map(|s| s.to_string()).collect();
    for (flag, value) in base {
        if !args.contains(flag) {
            v.push(flag.to_string());
            v.push(value.to_string());
        }
    }
    v.extend(args.iter().map(|s| s.to_string()));
    v
}

/// Run every case: parse, then its assertions. Panics name the flag.
pub fn run_cases<A>(cases: &[Case<A>], parse: impl Fn(&[&str]) -> A) {
    for case in cases {
        eprintln!("case for {}: {:?}", case.flag, case.args);
        (case.check)(&parse(case.args));
    }
}

/// The flags the cases name, sorted and de-duplicated.
pub fn case_flags<A>(cases: &[Case<A>]) -> Vec<String> {
    let mut v: Vec<String> = cases
        .iter()
        .map(|c| c.flag.trim_start_matches("--").to_string())
        .collect();
    v.sort();
    v.dedup();
    v
}

/// `Case { flag, args, check }` with the check written as a closure over the parsed struct.
macro_rules! case {
    ($flag:expr, [$($arg:expr),* $(,)?], |$a:ident| $body:expr) => {
        $crate::options::helpers::Case {
            flag: $flag,
            args: &[$($arg),*],
            check: |$a| $body,
        }
    };
}
pub(crate) use case;

pub fn p(s: &str) -> std::path::PathBuf {
    std::path::PathBuf::from(s)
}
