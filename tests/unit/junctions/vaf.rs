//! Unit tests for `src/fusion_vaf.rs`.

use crate::fusion_vaf::{
    binomial_sf, clopper_pearson, combine_sides, sa_maps_to_partner, side_vaf,
};

/// The two-sided 99% standard-normal quantile, from a normal table.
const Z_99: f64 = 2.575_829_303_548_9;

fn close(a: f64, b: f64, tol: f64) -> bool {
    (a - b).abs() <= tol
}

#[test]
fn binomial_sf_is_zero_at_p_zero_and_one_at_p_one() {
    // P(X >= 3) is 0 when every trial fails and 1 when every trial succeeds.
    assert_eq!(binomial_sf(3, 10, 0.0), 0.0);
    assert_eq!(binomial_sf(3, 10, 1.0), 1.0);
}

#[test]
fn binomial_sf_of_zero_successes_is_one_and_above_n_is_zero() {
    assert_eq!(binomial_sf(0, 10, 0.3), 1.0);
    assert_eq!(binomial_sf(11, 10, 0.9), 0.0);
}

#[test]
fn clopper_pearson_at_zero_alpha_is_the_whole_unit_interval() {
    // Confidence 1 - 0 = 100%: only (0, 1) is certain to contain the proportion.
    let (lo, hi) = clopper_pearson(3, 10, 0.0);
    assert_eq!((lo, hi), (0.0, 1.0));
}

#[test]
fn side_vaf_noise_interval_uses_the_normal_quantile_of_the_requested_confidence() {
    // 40 of 200 fragments, 10 expected chimeric fragments with sd 2, 99% confidence.
    // Interval subtraction: lower = raw lower - (E + z*sd)/depth, upper = raw upper - (E - z*sd)/depth.
    let v = side_vaf(40, 200, 10.0, 2.0, 0.01);
    let noise_hi = (10.0 + Z_99 * 2.0) / 200.0;
    let noise_lo = (10.0 - Z_99 * 2.0) / 200.0;
    assert!(close(v.vaf_raw, 0.2, 1e-12));
    assert!(close(v.vaf_corrected, 0.15, 1e-12));
    assert!(close(v.ci_corrected_lo, v.ci_raw_lo - noise_hi, 1e-6));
    assert!(close(v.ci_corrected_hi, v.ci_raw_hi - noise_lo, 1e-6));
}

#[test]
fn side_vaf_with_no_depth_has_zero_estimate_and_the_widest_raw_interval() {
    let v = side_vaf(0, 0, 3.0, 1.0, 0.05);
    assert_eq!(v.vaf_raw, 0.0);
    assert_eq!(v.vaf_corrected, 0.0);
    assert_eq!((v.ci_raw_lo, v.ci_raw_hi), (0.0, 1.0));
}

#[test]
fn combine_sides_without_a_side_that_has_depth_is_none_not_zero() {
    assert!(combine_sides(&[], 0.05).is_none());
    let empty = side_vaf(0, 0, 0.0, 0.0, 0.05);
    assert!(combine_sides(&[empty, empty], 0.05).is_none());
}

#[test]
fn sa_tag_entries_without_a_position_or_with_a_bad_one_are_skipped() {
    // First entry has no position field, second has a non-numeric position, third is in range.
    let tag = "chr7;chr7,abc,+,50M,60,0;chr7,150,+,50M,60,0;";
    assert!(sa_maps_to_partner(tag, "chr7", 100, 200));
    // Without the valid entry nothing maps, however the malformed ones are spelled.
    assert!(!sa_maps_to_partner(
        "chr7;chr7,abc,+,50M,60,0;",
        "chr7",
        100,
        200
    ));
}

#[test]
fn sa_tag_range_bounds_are_inclusive_and_the_chromosome_must_match() {
    let at = |pos: i64| format!("chr7,{pos},+,50M,60,0;");
    assert!(sa_maps_to_partner(&at(100), "chr7", 100, 200));
    assert!(sa_maps_to_partner(&at(200), "chr7", 100, 200));
    assert!(!sa_maps_to_partner(&at(99), "chr7", 100, 200));
    assert!(!sa_maps_to_partner(&at(201), "chr7", 100, 200));
    assert!(!sa_maps_to_partner(&at(150), "chr8", 100, 200));
}
