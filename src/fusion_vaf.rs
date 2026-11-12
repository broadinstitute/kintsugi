//! Junction allele-fraction (VAF) estimation for detected fusions.
//!
//! A fusion call's supporting fragments are a mixture of truly fused molecules and
//! library-prep chimeras. This module turns a breakpoint's `(support, depth)` fragment
//! counts into a VAF, subtracts the expected chimeric contribution (`E[C]`, from the
//! coverage-product background model `fusion_noise` fits), and reports intervals. Everything
//! here is pure arithmetic over counts — no BAM access — so it is exhaustively unit-tested.
//!
//! Per breakpoint side we emit three things:
//!   * **raw Clopper–Pearson** on `support/depth` — exact, assumption-free, and *includes*
//!     the chimeric contamination (an upper view of the true VAF);
//!   * a **noise-corrected point** `(support − E[C]) / depth`;
//!   * a **noise-corrected interval** that folds in BOTH the binomial sampling uncertainty
//!     AND the noise-model prediction uncertainty (`sd(E[C])`) by interval subtraction.
//!     This is deliberately conservative (interval arithmetic slightly over-covers); a full
//!     Bayesian convolution of the two densities is a documented refinement.
//!
//! The two sides (gene A, gene B) are then combined by inverse-variance weighting, with a
//! Cochran's-Q discordance flag — a real fusion fragment crosses both breakpoints, so the
//! sides are correlated and must not be pooled by summing counts.
//!
//! **The shipped pipeline does not currently apply the noise correction.** `vaf_for_call`
//! in `fusions/vaf.rs` calls `side_vaf` with `expected_noise = 0.0` and `noise_sd = 0.0`, so
//! every emitted `vaf`/`vaf_ci_lo`/`vaf_ci_hi` is the RAW Clopper-Pearson estimate and still
//! includes chimeric contamination. The machinery below is exercised only by its unit tests.
//! Wiring `E[C]` from the fitted background model into that call site is the remaining work;
//! until then, treat the headline VAF as an upper view of the true allele fraction.

/// Ln of the Gamma function (Lanczos approximation, g=7, n=9). Accurate to ~1e-13 for a>0.
fn ln_gamma(x: f64) -> f64 {
    const G: [f64; 9] = [
        0.999_999_999_999_809_9,
        676.520_368_121_885_1,
        -1_259.139_216_722_402_8,
        771.323_428_777_653_1,
        -176.615_029_162_140_6,
        12.507_343_278_686_905,
        -0.138_571_095_265_720_12,
        9.984_369_578_019_572e-6,
        1.505_632_735_149_311_6e-7,
    ];
    if x < 0.5 {
        // Reflection: Γ(x)Γ(1−x) = π / sin(πx)
        (std::f64::consts::PI / (std::f64::consts::PI * x).sin()).ln() - ln_gamma(1.0 - x)
    } else {
        let x = x - 1.0;
        let mut a = G[0];
        let t = x + 7.5;
        for (i, &g) in G.iter().enumerate().skip(1) {
            a += g / (x + i as f64);
        }
        0.5 * (2.0 * std::f64::consts::PI).ln() + (x + 0.5) * t.ln() - t + a.ln()
    }
}

/// Continued-fraction expansion for the incomplete beta (Numerical Recipes `betacf`).
fn beta_cf(a: f64, b: f64, x: f64) -> f64 {
    const MAXIT: usize = 300;
    const EPS: f64 = 1e-14;
    const FPMIN: f64 = 1e-300;
    let qab = a + b;
    let qap = a + 1.0;
    let qam = a - 1.0;
    let mut c = 1.0;
    let mut d = 1.0 - qab * x / qap;
    if d.abs() < FPMIN {
        d = FPMIN;
    }
    d = 1.0 / d;
    let mut h = d;
    for m in 1..=MAXIT {
        let m = m as f64;
        let m2 = 2.0 * m;
        let mut aa = m * (b - m) * x / ((qam + m2) * (a + m2));
        d = 1.0 + aa * d;
        if d.abs() < FPMIN {
            d = FPMIN;
        }
        c = 1.0 + aa / c;
        if c.abs() < FPMIN {
            c = FPMIN;
        }
        d = 1.0 / d;
        h *= d * c;
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
        d = 1.0 + aa * d;
        if d.abs() < FPMIN {
            d = FPMIN;
        }
        c = 1.0 + aa / c;
        if c.abs() < FPMIN {
            c = FPMIN;
        }
        d = 1.0 / d;
        let del = d * c;
        h *= del;
        if (del - 1.0).abs() < EPS {
            break;
        }
    }
    h
}

/// Regularized incomplete beta function I_x(a, b) ∈ [0, 1], monotone increasing in x.
fn reg_incomplete_beta(a: f64, b: f64, x: f64) -> f64 {
    if x <= 0.0 {
        return 0.0;
    }
    if x >= 1.0 {
        return 1.0;
    }
    let ln_beta = ln_gamma(a) + ln_gamma(b) - ln_gamma(a + b);
    let front = (a * x.ln() + b * (1.0 - x).ln() - ln_beta).exp();
    if x < (a + 1.0) / (a + b + 2.0) {
        front * beta_cf(a, b, x) / a
    } else {
        1.0 - front * beta_cf(b, a, 1.0 - x) / b
    }
}

/// `P(X >= x)` for `X ~ Binomial(n, p)`: the regularized incomplete beta `I_p(x, n - x + 1)`.
pub(crate) fn binomial_sf(x: usize, n: usize, p: f64) -> f64 {
    if x == 0 {
        return 1.0;
    }
    if x > n {
        return 0.0;
    }
    reg_incomplete_beta(x as f64, (n - x + 1) as f64, p)
}

/// Inverse of the regularized incomplete beta in x: the Beta(a, b) quantile for probability
/// `p`. Bisection (the CDF is monotone on [0, 1]); ~60 iterations reach f64 resolution.
fn beta_quantile(p: f64, a: f64, b: f64) -> f64 {
    if p <= 0.0 {
        return 0.0;
    }
    if p >= 1.0 {
        return 1.0;
    }
    let (mut lo, mut hi) = (0.0f64, 1.0f64);
    for _ in 0..100 {
        let mid = 0.5 * (lo + hi);
        if reg_incomplete_beta(a, b, mid) < p {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

/// Exact Clopper–Pearson (Beta) confidence interval for a binomial proportion: `k`
/// successes in `n` trials at confidence `1 − alpha`. Returns `(lower, upper)`.
/// `n == 0` yields the widest interval `(0, 1)`; `k` is clamped to `n`.
pub fn clopper_pearson(k: u64, n: u64, alpha: f64) -> (f64, f64) {
    if n == 0 {
        return (0.0, 1.0);
    }
    let k = k.min(n);
    let lo = if k == 0 {
        0.0
    } else {
        beta_quantile(alpha / 2.0, k as f64, (n - k + 1) as f64)
    };
    let hi = if k == n {
        1.0
    } else {
        beta_quantile(1.0 - alpha / 2.0, (k + 1) as f64, (n - k) as f64)
    };
    (lo, hi)
}

/// Standard-normal quantile Φ⁻¹(p) (Acklam's rational approximation; |error| < 1.2e-9).
fn normal_quantile(p: f64) -> f64 {
    const A: [f64; 6] = [
        -3.969_683_028_665_376e1,
        2.209_460_984_245_205e2,
        -2.759_285_104_469_687e2,
        1.383_577_518_672_69e2,
        -3.066_479_806_614_716e1,
        2.506_628_277_459_239,
    ];
    const B: [f64; 5] = [
        -5.447_609_879_822_406e1,
        1.615_858_368_580_409e2,
        -1.556_989_798_598_866e2,
        6.680_131_188_771_972e1,
        -1.328_068_155_288_572e1,
    ];
    const C: [f64; 6] = [
        -7.784_894_002_430_293e-3,
        -3.223_964_580_411_365e-1,
        -2.400_758_277_161_838,
        -2.549_732_539_343_734,
        4.374_664_141_464_968,
        2.938_163_982_698_783,
    ];
    const D: [f64; 4] = [
        7.784_695_709_041_462e-3,
        3.224_671_290_700_398e-1,
        2.445_134_137_142_996,
        3.754_408_661_907_416,
    ];
    const PLOW: f64 = 0.02425;
    const PHIGH: f64 = 1.0 - PLOW;
    if p <= 0.0 {
        return f64::NEG_INFINITY;
    }
    if p >= 1.0 {
        return f64::INFINITY;
    }
    if p < PLOW {
        let q = (-2.0 * p.ln()).sqrt();
        (((((C[0] * q + C[1]) * q + C[2]) * q + C[3]) * q + C[4]) * q + C[5])
            / ((((D[0] * q + D[1]) * q + D[2]) * q + D[3]) * q + 1.0)
    } else if p <= PHIGH {
        let q = p - 0.5;
        let r = q * q;
        (((((A[0] * r + A[1]) * r + A[2]) * r + A[3]) * r + A[4]) * r + A[5]) * q
            / (((((B[0] * r + B[1]) * r + B[2]) * r + B[3]) * r + B[4]) * r + 1.0)
    } else {
        let q = (-2.0 * (1.0 - p).ln()).sqrt();
        -(((((C[0] * q + C[1]) * q + C[2]) * q + C[3]) * q + C[4]) * q + C[5])
            / ((((D[0] * q + D[1]) * q + D[2]) * q + D[3]) * q + 1.0)
    }
}

/// Standard-normal CDF via erf (Abramowitz & Stegun 7.1.26).
fn normal_cdf(x: f64) -> f64 {
    // erf(z)
    let z = x / std::f64::consts::SQRT_2;
    let t = 1.0 / (1.0 + 0.327_591_1 * z.abs());
    let poly = t
        * (0.254_829_592
            + t * (-0.284_496_736
                + t * (1.421_413_741 + t * (-1.453_152_027 + t * 1.061_405_429))));
    let erf = 1.0 - poly * (-z * z).exp();
    let erf = if z >= 0.0 { erf } else { -erf };
    0.5 * (1.0 + erf)
}

/// Does a read's *fragment* cover genomic position `pos` (all coordinates 0-based)?
///
/// For a proper same-chromosome pair we count the full fragment span — from the leftmost
/// aligned base to leftmost + |insert| — so the unsequenced gap between the mates counts as
/// covered (per the agreed definition). Otherwise (single-end, mate unmapped, or mate on
/// another chromosome — e.g. an interchromosomal fusion read) we fall back to this read's own
/// aligned extent `[read_start, read_end)`. Dedup to one count per fragment is the caller's
/// job (collect qnames into a set); this predicate is per-read.
pub fn fragment_covers_position(
    pos: i64,
    read_start: i64,
    read_end: i64,
    proper_same_chrom_pair: bool,
    mate_start: i64,
    insert_size: i64,
) -> bool {
    if proper_same_chrom_pair && insert_size != 0 {
        let fstart = read_start.min(mate_start);
        let fend = fstart + insert_size.abs();
        pos >= fstart && pos < fend
    } else {
        pos >= read_start && pos < read_end
    }
}

/// Does a read's `SA:Z:` tag (its supplementary alignments) place any segment inside the
/// partner locus `[lo, hi]` on `partner_chrom`? A genuine fusion split read has its primary
/// in one gene and a supplementary in the partner — the aligner's own, MAPQ-aware statement
/// that the clipped tail maps there (more robust than k-mer content of the clip, which fails
/// on untiled-intron and repeat flanks). SA format: `rname,pos,strand,CIGAR,mapQ,NM;` repeated.
pub fn sa_maps_to_partner(sa_tag: &str, partner_chrom: &str, lo: i64, hi: i64) -> bool {
    for entry in sa_tag.split(';') {
        if entry.is_empty() {
            continue;
        }
        let mut it = entry.split(',');
        let (Some(rname), Some(pos)) = (it.next(), it.next()) else {
            continue;
        };
        if rname == partner_chrom {
            if let Ok(p) = pos.parse::<i64>() {
                if p >= lo && p <= hi {
                    return true;
                }
            }
        }
    }
    false
}

/// Best base-level identity of `probe` against `expected`, both oriented junction-first, over a
/// small offset window (tolerates ±1 junction-base ambiguity). Anchored at the junction: unlike
/// k-mer containment, an out-of-phase repeat (e.g. a different Alu copy) does not match, because
/// the compare starts at the junction base. `probe`/`expected` are uppercase ACGT byte slices.
/// Returns the fraction of matching bases over the compared length (0 if too short to judge).
pub fn anchored_identity(
    probe: &[u8],
    expected: &[u8],
    max_len: usize,
    min_inform: usize,
    max_offset: i64,
) -> f64 {
    let mut best = 0.0f64;
    let plen = probe.len().min(max_len);
    for off in -max_offset..=max_offset {
        let (mut m, mut n) = (0usize, 0usize);
        for (i, &base) in probe.iter().take(plen).enumerate() {
            let j = i as i64 + off;
            if j >= 0 && (j as usize) < expected.len() {
                n += 1;
                if base == expected[j as usize] {
                    m += 1;
                }
            }
        }
        if n >= min_inform {
            best = best.max(m as f64 / n as f64);
        }
    }
    best
}

/// VAF estimate at one breakpoint side.
///
/// `support` and `expected_noise` are the raw inputs to the noise correction. Callers
/// currently emit only the derived VAFs/intervals, so nothing reads them back — they are
/// retained because this struct is the complete per-side record of how a VAF was reached,
/// and dropping them would make `vaf_corrected` unauditable.
#[derive(Debug, Clone, Copy)]
pub struct SideVaf {
    #[allow(dead_code)]
    pub support: u64,
    pub depth: u64,
    /// Raw junction VAF = support / depth (includes chimeric contamination).
    pub vaf_raw: f64,
    /// Exact Clopper–Pearson interval on `vaf_raw`.
    pub ci_raw_lo: f64,
    pub ci_raw_hi: f64,
    /// Expected chimeric fragments at this pair (from the background model).
    #[allow(dead_code)]
    pub expected_noise: f64,
    /// Noise-corrected point estimate: max(0, (support − E[C]) / depth).
    pub vaf_corrected: f64,
    /// Noise-corrected interval (binomial sampling + noise-model uncertainty).
    pub ci_corrected_lo: f64,
    pub ci_corrected_hi: f64,
}

/// Estimate VAF at one breakpoint side.
///
/// `support` = fusion-supporting fragments crossing the breakpoint (subset of `depth`).
/// `depth`   = total fragments crossing the breakpoint (reference + alt), gap-inclusive.
///
/// **The production caller does not supply that.** `junction_evidence` builds the reference
/// term from reads that align continuously across `p`, so a wild-type fragment whose mates
/// straddle the breakpoint through the unsequenced insert gap is counted in NEITHER term —
/// while the alt term DOES admit gap-spanning fragments via `alt_mate`. Numerator and
/// denominator therefore sit in different sampling frames and the ratio is biased upward.
/// This function is correct for the `depth` it documents; the mismatch is at the call site
/// (audit §2.5, still open — it needs a decision on which frame to standardise on).
/// `expected_noise` = E[C], expected chimeric fragments for this pair.
/// `noise_sd` = sd(E[C]); pass 0.0 to treat E[C] as known (option (b)).
/// `alpha` = 1 − confidence (0.05 → 95%).
pub fn side_vaf(
    support: u64,
    depth: u64,
    expected_noise: f64,
    noise_sd: f64,
    alpha: f64,
) -> SideVaf {
    let k = support.min(depth);
    let (ci_raw_lo, ci_raw_hi) = clopper_pearson(k, depth, alpha);
    let vaf_raw = if depth > 0 {
        k as f64 / depth as f64
    } else {
        0.0
    };

    let z = normal_quantile(1.0 - alpha / 2.0);
    // Noise fraction and its uncertainty, expressed on the same depth denominator.
    let (p_noise_lo, p_noise_pt, p_noise_hi) = if depth > 0 {
        let d = depth as f64;
        let lo = ((expected_noise - z * noise_sd).max(0.0)) / d;
        let pt = expected_noise.max(0.0) / d;
        let hi = (expected_noise + z * noise_sd).max(0.0) / d;
        (lo, pt, hi)
    } else {
        (0.0, 0.0, 0.0)
    };

    let vaf_corrected = (vaf_raw - p_noise_pt).max(0.0);
    // Interval subtraction: widen the binomial CI by the noise-fraction uncertainty.
    let ci_corrected_lo = (ci_raw_lo - p_noise_hi).max(0.0);
    let ci_corrected_hi = (ci_raw_hi - p_noise_lo).max(0.0);

    SideVaf {
        support,
        depth,
        vaf_raw,
        ci_raw_lo,
        ci_raw_hi,
        expected_noise,
        vaf_corrected,
        ci_corrected_lo,
        ci_corrected_hi,
    }
}

/// Combined VAF across the two breakpoint sides.
#[derive(Debug, Clone, Copy)]
pub struct CombinedVaf {
    /// Inverse-variance-weighted noise-corrected VAF across the sides that have depth.
    pub vaf: f64,
    pub ci_lo: f64,
    pub ci_hi: f64,
    /// Cochran's Q heterogeneity statistic (df = n_sides − 1) and its p-value. Only the
    /// p-value is consumed (it decides `discordant`); Q itself is kept so the test is
    /// reportable/auditable rather than a bare boolean.
    #[allow(dead_code)]
    pub q_stat: f64,
    pub q_pvalue: f64,
    /// True when the two sides disagree beyond sampling error (q_pvalue < 0.05): the
    /// combined CI understates the real uncertainty and the per-side values should be read.
    ///
    /// Cochran's Q also assumes independent estimates, which these are not (see `combine_sides`).
    /// Positive correlation inflates Q, so this flag fires somewhat more readily than it should
    /// — it over-warns rather than under-warns, which is the safe direction for a flag whose
    /// only effect is "go read the per-side numbers", so it is left uncorrected.
    pub discordant: bool,
}

/// Combine the two breakpoint-side estimates by inverse-variance weighting on the
/// noise-corrected VAF, with a Cochran's-Q discordance test. Each side's variance is taken
/// from its corrected-interval half-width, so however the interval was built propagates in.
/// Sides with zero depth are ignored; with one usable side the combined value is that side.
/// Returns `None` when no side has evaluable depth — there is no estimate, which is NOT the
/// same as an estimate of zero.
pub fn combine_sides(sides: &[SideVaf], alpha: f64) -> Option<CombinedVaf> {
    let z = normal_quantile(1.0 - alpha / 2.0);
    // (point, weight) for each usable side; weight = 1/variance from the CI half-width.
    let mut pts = Vec::new();
    for s in sides.iter().filter(|s| s.depth > 0) {
        let half = (s.ci_corrected_hi - s.ci_corrected_lo) / (2.0 * z);
        // Floor the variance so a degenerate zero-width interval can't give infinite weight.
        let var = (half * half).max(1e-9);
        pts.push((s.vaf_corrected, 1.0 / var));
    }
    // No side had evaluable depth, so there is no estimate. This used to return `vaf = 0.0`
    // with a zero-width 95% CI, which reads exactly like a confidently-measured ABSENCE of
    // the fusion — and the compact TSV carries no depth column, so an unevaluable zero was
    // indistinguishable from a measured one. Every writer already renders `None` as the `NA`
    // sentinel; hand them that instead.
    if pts.is_empty() {
        return None;
    }
    let sum_w: f64 = pts.iter().map(|(_, w)| w).sum();
    let vaf = pts.iter().map(|(p, w)| p * w).sum::<f64>() / sum_w;
    // Inverse-variance weighting gives `1 / sum_w` only for INDEPENDENT estimates — and these two
    // are not. A fused molecule crosses both breakpoints, so the same fragments are counted on
    // both sides; the module doc already says they must not be pooled by summing counts, and the
    // same correlation invalidates the independence the IVW variance assumes. Under it, `1/sum_w`
    // understates the true variance (by up to ~2x for two equally-weighted, perfectly correlated
    // sides), so the reported CI would be narrower than the data support.
    //
    // Floor the combined standard error at the BEST single side's. That is the exact answer in the
    // perfectly-correlated limit — two looks at one quantity buy no precision over the better look
    // — and a conservative bound everywhere short of it. The point estimate is unaffected: IVW
    // remains unbiased under correlation, it is only the interval that was overconfident. A full
    // treatment needs the fragment-level overlap between the sides, which is not currently
    // measured; this errs wide instead of guessing at rho.
    let se_independent = (1.0 / sum_w).sqrt();
    let best_side_se = pts
        .iter()
        .map(|(_, w)| (1.0 / w).sqrt())
        .fold(f64::INFINITY, f64::min);
    let se = se_independent.max(best_side_se);
    let q_stat = pts.iter().map(|(p, w)| w * (p - vaf).powi(2)).sum::<f64>();
    // Cochran's Q ~ chi-square with (n_sides − 1) df. For df = 1, P(Q>q) = 2·(1 − Φ(√q)).
    let q_pvalue = if pts.len() > 1 {
        2.0 * (1.0 - normal_cdf(q_stat.sqrt()))
    } else {
        1.0
    };
    Some(CombinedVaf {
        vaf,
        ci_lo: (vaf - z * se).max(0.0),
        ci_hi: (vaf + z * se).min(1.0),
        q_stat,
        q_pvalue,
        discordant: q_pvalue < 0.05,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn approx(a: f64, b: f64, tol: f64) -> bool {
        (a - b).abs() <= tol
    }

    #[test]
    fn binomial_sf_matches_the_direct_sum() {
        let direct = |x: usize, n: usize, p: f64| -> f64 {
            (x..=n)
                .map(|i| {
                    let c = (0..i).fold(1.0f64, |c, j| c * (n - j) as f64 / (j + 1) as f64);
                    c * p.powi(i as i32) * (1.0 - p).powi((n - i) as i32)
                })
                .sum()
        };
        for &(x, n, p) in &[
            (10, 10, 0.5),
            (3, 150, 0.004),
            (12, 150, 0.004),
            (1, 20, 0.1),
        ] {
            assert!(
                approx(binomial_sf(x, n, p), direct(x, n, p), 1e-12),
                "{x} {n} {p}"
            );
        }
        assert_eq!(binomial_sf(0, 5, 0.3), 1.0);
        assert_eq!(binomial_sf(6, 5, 0.3), 0.0);
    }

    #[test]
    fn sa_maps_to_partner_parses_and_ranges() {
        let sa = "chr21,38394502,+,60S91M,60,2;";
        assert!(sa_maps_to_partner(sa, "chr21", 38_394_000, 38_395_000));
        assert!(!sa_maps_to_partner(sa, "chr22", 38_394_000, 38_395_000)); // wrong chrom
        assert!(!sa_maps_to_partner(sa, "chr21", 38_395_001, 38_396_000)); // out of range
                                                                           // multiple SA segments; only the second is in the partner window
        let sa2 = "chr5,1000,+,50S,60,0;chr11,128797610,-,40M,55,1;";
        assert!(sa_maps_to_partner(sa2, "chr11", 128_797_000, 128_798_000));
        assert!(!sa_maps_to_partner("", "chr11", 0, 1)); // empty tag
    }

    #[test]
    fn anchored_identity_matches_in_phase_rejects_out_of_phase() {
        let expected = b"ACGTACGTACGTACGTACGT";
        // identical, anchored at offset 0 -> 1.0
        assert!(approx(
            anchored_identity(b"ACGTACGTACGTACGT", expected, 40, 8, 3),
            1.0,
            1e-9
        ));
        // one mismatch in 16 -> 15/16
        assert!(approx(
            anchored_identity(b"AGGTACGTACGTACGT", expected, 40, 8, 3),
            15.0 / 16.0,
            1e-9
        ));
        // out of phase (shifted content that only matches with a large offset) stays low within +-3
        let unrelated = b"TTTTGGGGCCCCAAAATTTT";
        assert!(anchored_identity(unrelated, expected, 40, 8, 3) < 0.5);
        // too short to judge -> 0
        assert!(approx(
            anchored_identity(b"AC", expected, 40, 8, 3),
            0.0,
            1e-12
        ));
    }

    #[test]
    fn incomplete_beta_known_values() {
        // I_x(1,1) = x (uniform).
        assert!(approx(reg_incomplete_beta(1.0, 1.0, 0.37), 0.37, 1e-10));
        // Symmetry: I_0.5(2,2) = 0.5.
        assert!(approx(reg_incomplete_beta(2.0, 2.0, 0.5), 0.5, 1e-10));
        // I_x(a,b) = 1 − I_{1−x}(b,a).
        let x = 0.3;
        assert!(approx(
            reg_incomplete_beta(2.5, 4.0, x),
            1.0 - reg_incomplete_beta(4.0, 2.5, 1.0 - x),
            1e-10
        ));
    }

    #[test]
    fn beta_quantile_inverts() {
        for &(a, b, p) in &[(2.0, 5.0, 0.1), (2.0, 5.0, 0.9), (10.0, 3.0, 0.5)] {
            let x = beta_quantile(p, a, b);
            assert!(approx(reg_incomplete_beta(a, b, x), p, 1e-8));
        }
    }

    #[test]
    fn clopper_pearson_matches_reference() {
        // Closed-form endpoints: with k=0 the upper bound solves (1−p)^n = α/2, and by
        // symmetry k=n gives the lower bound (α/2)^{1/n}.
        let (lo, hi) = clopper_pearson(0, 10, 0.05);
        assert!(approx(lo, 0.0, 1e-12) && approx(hi, 1.0 - 0.025_f64.powf(0.1), 1e-6));
        let (lo, hi) = clopper_pearson(10, 10, 0.05);
        assert!(approx(lo, 0.025_f64.powf(0.1), 1e-6) && approx(hi, 1.0, 1e-12));
        // Interior cases: verify each bound satisfies its defining Beta-CDF equation,
        // I_lo(k, n−k+1) = α/2 and I_hi(k+1, n−k) = 1−α/2 — reference-free and exact.
        for &(k, n) in &[(1u64, 20u64), (2, 10), (7, 50)] {
            let (lo, hi) = clopper_pearson(k, n, 0.05);
            assert!(approx(
                reg_incomplete_beta(k as f64, (n - k + 1) as f64, lo),
                0.025,
                1e-6
            ));
            assert!(approx(
                reg_incomplete_beta((k + 1) as f64, (n - k) as f64, hi),
                0.975,
                1e-6
            ));
        }
    }

    #[test]
    fn clopper_pearson_edges() {
        assert_eq!(clopper_pearson(5, 0, 0.05), (0.0, 1.0)); // no depth → widest
                                                             // k clamped to n → same as (20,20); lower bound = (α/2)^{1/n}.
        let (lo, hi) = clopper_pearson(30, 20, 0.05);
        assert!(approx(lo, 0.025_f64.powf(0.05), 1e-6) && approx(hi, 1.0, 1e-12));
    }

    #[test]
    fn normal_quantile_and_cdf() {
        assert!(approx(normal_quantile(0.975), 1.959_964, 1e-5));
        assert!(approx(normal_quantile(0.5), 0.0, 1e-9));
        assert!(approx(normal_cdf(0.0), 0.5, 1e-6));
        assert!(approx(normal_cdf(1.959_964), 0.975, 1e-4));
    }

    #[test]
    fn side_vaf_no_noise_is_raw_cp() {
        // With zero expected noise, corrected == raw.
        let s = side_vaf(20, 200, 0.0, 0.0, 0.05);
        assert!(approx(s.vaf_raw, 0.1, 1e-12));
        assert!(approx(s.vaf_corrected, 0.1, 1e-12));
        assert!(approx(s.ci_corrected_lo, s.ci_raw_lo, 1e-12));
        assert!(approx(s.ci_corrected_hi, s.ci_raw_hi, 1e-12));
        // CP interval brackets the point.
        assert!(s.ci_raw_lo < s.vaf_raw && s.vaf_raw < s.ci_raw_hi);
    }

    #[test]
    fn side_vaf_noise_shifts_down_and_widens() {
        // 20/200 raw = 0.10; subtract E[C]=8 fragments (0.04) → corrected 0.06.
        let known = side_vaf(20, 200, 8.0, 0.0, 0.05);
        assert!(approx(known.vaf_corrected, 0.06, 1e-9));
        // Adding noise uncertainty widens the corrected interval vs the known-noise case.
        let uncertain = side_vaf(20, 200, 8.0, 4.0, 0.05);
        assert!(approx(uncertain.vaf_corrected, 0.06, 1e-9));
        let w_known = known.ci_corrected_hi - known.ci_corrected_lo;
        let w_unc = uncertain.ci_corrected_hi - uncertain.ci_corrected_lo;
        assert!(w_unc > w_known);
    }

    #[test]
    fn side_vaf_support_clamped_to_depth() {
        let s = side_vaf(250, 200, 0.0, 0.0, 0.05);
        assert!(approx(s.vaf_raw, 1.0, 1e-12));
        assert!(approx(s.ci_raw_hi, 1.0, 1e-12));
    }

    #[test]
    fn combine_concordant_tightens_discordant_flags() {
        // Two agreeing sides → combined near the shared value, not discordant.
        let a = side_vaf(40, 400, 0.0, 0.0, 0.05); // 0.10
        let b = side_vaf(30, 300, 0.0, 0.0, 0.05); // 0.10
        let c = combine_sides(&[a, b], 0.05).expect("both sides have depth");
        assert!(approx(c.vaf, 0.10, 5e-3));
        assert!(!c.discordant);
        // The combined CI is no WIDER than the best single side — combining cannot lose
        // information — but it is also not tighter than it. The sides share fragments (a fused
        // molecule crosses both breakpoints), so the independent `1/sum_w` variance IVW would
        // otherwise report is overconfident; the combined SE is floored at the best side's, the
        // exact answer in the perfectly-correlated limit. This assertion used to require the
        // combined interval be STRICTLY tighter, which is precisely the overconfidence.
        let best_side_w =
            (a.ci_corrected_hi - a.ci_corrected_lo).min(b.ci_corrected_hi - b.ci_corrected_lo);
        let comb_w = c.ci_hi - c.ci_lo;
        assert!(
            comb_w <= best_side_w + 1e-9,
            "combined {comb_w} must not exceed the best side {best_side_w}"
        );
        assert!(
            comb_w > 0.5 * best_side_w,
            "combined {comb_w} must not claim the precision of independent sides"
        );

        // Two strongly disagreeing sides at high depth → discordant.
        let a = side_vaf(200, 1000, 0.0, 0.0, 0.05); // 0.20
        let b = side_vaf(20, 1000, 0.0, 0.0, 0.05); // 0.02
        let c = combine_sides(&[a, b], 0.05).expect("both sides have depth");
        assert!(c.discordant);
    }

    #[test]
    fn fragment_coverage_direct_and_gap() {
        // Read aligned [100,150); mate aligned near [300,350); proper pair, insert 250 → span [100,350).
        // A position in the gap (200) is covered when treated as a proper pair...
        assert!(fragment_covers_position(200, 100, 150, true, 300, 250));
        // ...but NOT when the mate is elsewhere (discordant / interchromosomal): only [100,150) counts.
        assert!(!fragment_covers_position(200, 100, 150, false, 300, 0));
        // Direct coverage by this read's own alignment works in both modes.
        assert!(fragment_covers_position(120, 100, 150, false, 0, 0));
        assert!(fragment_covers_position(120, 100, 150, true, 300, 250));
        // Boundaries: start inclusive, end exclusive.
        assert!(fragment_covers_position(100, 100, 150, false, 0, 0));
        assert!(!fragment_covers_position(150, 100, 150, false, 0, 0));
        // Negative insert (mate to the left): span still spans the gap.
        assert!(fragment_covers_position(200, 300, 350, true, 100, -250));
        // Outside the whole fragment span → not covered.
        assert!(!fragment_covers_position(400, 100, 150, true, 300, 250));
    }

    #[test]
    fn combine_single_usable_side() {
        let a = side_vaf(40, 400, 0.0, 0.0, 0.05);
        let zero = side_vaf(0, 0, 0.0, 0.0, 0.05); // no depth → ignored
        let c = combine_sides(&[a, zero], 0.05).expect("side a has depth");
        assert!(approx(c.vaf, a.vaf_corrected, 1e-9));
        assert!(!c.discordant);
    }
}
