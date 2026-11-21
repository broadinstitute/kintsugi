//! `Ceiling`, the value parser of `--max-contig-mm-rate` and `--max-contig-dup-ratio` (`src/cli.rs`).
//!
//! Rule (its doc comment): the value `off` turns the ceiling off, anything else parses as the
//! numeric ceiling, and `0` is the strictest setting, not "disabled". NaN, infinite and negative
//! values are refused.

use crate::cli::Ceiling;

fn parse(s: &str) -> Result<Ceiling, String> {
    s.parse::<Ceiling>()
}

#[test]
fn off_disables_the_ceiling() {
    assert_eq!(parse("off").unwrap().0, None);
}

#[test]
fn off_is_matched_without_regard_to_case() {
    for s in ["OFF", "Off", "oFf"] {
        assert_eq!(parse(s).unwrap().0, None, "{s}");
    }
}

#[test]
fn zero_is_the_strictest_ceiling_not_a_disabled_one() {
    assert_eq!(parse("0").unwrap().0, Some(0.0));
    assert_eq!(parse("0.0").unwrap().0, Some(0.0));
}

#[test]
fn a_finite_non_negative_number_is_the_ceiling() {
    assert_eq!(parse("0.005").unwrap().0, Some(0.005));
    assert_eq!(parse("1").unwrap().0, Some(1.0));
    assert_eq!(parse("2.5").unwrap().0, Some(2.5));
    assert_eq!(parse("1e-3").unwrap().0, Some(0.001));
}

#[test]
fn a_number_above_one_is_accepted() {
    assert_eq!(parse("100").unwrap().0, Some(100.0));
}

#[test]
fn nan_is_refused_because_it_would_never_fire() {
    for s in ["NaN", "nan"] {
        let e = parse(s).unwrap_err();
        assert!(e.contains("finite number >= 0"), "{s}: {e}");
    }
}

#[test]
fn infinity_is_refused_in_every_spelling() {
    for s in ["inf", "Infinity", "+inf", "-inf"] {
        let e = parse(s).unwrap_err();
        assert!(e.contains("finite number >= 0"), "{s}: {e}");
    }
}

#[test]
fn a_negative_number_is_refused() {
    for s in ["-1", "-0.001"] {
        let e = parse(s).unwrap_err();
        assert!(e.contains("'off'"), "{s}: {e}");
        assert!(e.contains(s), "the message names the value: {e}");
    }
}

#[test]
fn text_other_than_off_is_refused_and_the_message_says_what_is_expected() {
    for s in ["", "none", "false", "of", "off ", " off", "0.5x"] {
        let e = parse(s).unwrap_err();
        assert!(e.contains("expected a number or 'off'"), "{s:?}: {e}");
    }
}
