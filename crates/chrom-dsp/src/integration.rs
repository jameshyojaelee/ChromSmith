use std::collections::VecDeque;

use chrom_model::{ManualBaselineAnchor, ManualPeakMode, ManualPeakSpec, RunIntegrationOverrides};
use serde::{Deserialize, Serialize};

use crate::error::ChromDspError;

/// Baseline correction method.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(tag = "method", rename_all = "snake_case")]
pub enum BaselineMethod {
    /// Asymmetric reweighted penalized least squares (Baek et al. 2015), optionally void-masked.
    ArPls {
        lambda: f64,
        max_iter: usize,
        tol: f64,
    },
    /// Asymmetric least squares (Eilers & Boelens 2005).
    AsLs {
        lambda: f64,
        p: f64,
        max_iter: usize,
    },
    /// Morphological rolling-ball baseline.
    RollingBall { window_points: usize },
}

impl Default for BaselineMethod {
    fn default() -> Self {
        Self::ArPls {
            lambda: 1e5,
            max_iter: 40,
            tol: 1e-4,
        }
    }
}

/// Peak separation integration mode for fused clusters.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum SeparationMode {
    BaselineResolved,
    PerpendicularDrop,
    ExponentialTangentSkim,
}

/// Explicit Pharmacopeia / analytical efficiency & resolution convention.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum MethodConvention {
    /// `USP <621> Harmonized / Ph. Eur. [FWHM, T@5%]`
    Usp621Harmonized,
    /// `USP Legacy [Tangent, T@5%]`
    UspLegacyTangent,
    /// `Foley-Dorsey EMG [As@10%]`
    FoleyDorseyEmg,
}

impl MethodConvention {
    /// Explicit human-readable method convention badge attached to every peak and report.
    pub fn badge(self) -> &'static str {
        match self {
            Self::Usp621Harmonized => "USP <621> Harmonized / Ph. Eur. [FWHM, T@5%]",
            Self::UspLegacyTangent => "USP Legacy [Tangent, T@5%]",
            Self::FoleyDorseyEmg => "Foley-Dorsey EMG [As@10%]",
        }
    }
}

/// Parameters of an Exponentially Modified Gaussian (EMG) chromatographic peak.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct EmgParams {
    /// Total peak area.
    pub area: f64,
    /// Gaussian center (`mu`).
    pub mu: f64,
    /// Gaussian standard deviation (`sigma > 0`).
    pub sigma: f64,
    /// Exponential tail time constant (`tau > 0`).
    pub tau: f64,
}

/// Result of bounded Levenberg–Marquardt EMG fitting.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct EmgFit {
    pub params: EmgParams,
    pub r_squared: f64,
    pub rmse: f64,
    pub iterations: usize,
    pub converged: bool,
}

/// Configuration for chromatographic peak detection and integration.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct PeakDetectionConfig {
    /// Minimum apex height above baseline.
    pub min_height: f64,
    /// Minimum prominence above flanking valleys.
    pub min_prominence: f64,
    /// Minimum peak width in samples.
    pub min_width_pts: usize,
    /// If true, automatically apply Exponential Tangent Skim when rider criteria are met.
    pub auto_tangent_skim: bool,
    /// Pharmacopeia metric convention applied to plates (`N`), resolution (`Rs`), and asymmetry.
    pub convention: MethodConvention,
}

impl Default for PeakDetectionConfig {
    fn default() -> Self {
        Self {
            min_height: 0.005,
            min_prominence: 0.002,
            min_width_pts: 3,
            auto_tangent_skim: true,
            convention: MethodConvention::Usp621Harmonized,
        }
    }
}

/// One integrated chromatographic peak with explicit method convention metrics.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct IntegratedPeak {
    pub index: usize,
    pub retention_x: f64,
    pub start_x: f64,
    pub end_x: f64,
    pub apex_height: f64,
    pub area: f64,
    pub area_percent: f64,
    pub separation_mode: SeparationMode,
    /// True whenever `parent_area / rider_area > 10.0` and `valley_height > 0.05 * rider_apex`.
    pub rider_skim_recommended: bool,
    /// Perpendicular-drop area saved alongside when tangent skim was applied, for comparison.
    pub perp_drop_area: Option<f64>,
    /// Tangent-skim curve `(x, y_skim)` above baseline when `ExponentialTangentSkim` is used.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub skim_curve: Vec<(f64, f64)>,
    pub width_half_height: f64,
    pub width_10pct: f64,
    pub width_5pct: f64,
    pub width_tangent_base: f64,
    /// USP tailing factor at 5% height: `T = W_0.05 / (2 f)`.
    pub tailing_factor_5pct: f64,
    /// Asymmetry factor at 10% height: `As = b / a`.
    pub asymmetry_10pct: f64,
    /// Theoretical plates computed according to `convention`.
    pub theoretical_plates_n: f64,
    /// Resolution vs the preceding peak computed according to `convention`.
    pub resolution_vs_prev: Option<f64>,
    pub convention: MethodConvention,
    pub convention_badge: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub label: Option<String>,
    #[serde(default)]
    pub manual_edited: bool,
}

/// Complete peak integration report for a trace.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct IntegrationSummary {
    pub convention: MethodConvention,
    pub convention_badge: String,
    pub total_area: f64,
    pub peaks: Vec<IntegratedPeak>,
    pub warnings: Vec<String>,
}

/// Maximum iterations allowed for iterative baseline smoothers (`arPLS` / `AsLS`).
pub const MAX_BASELINE_ITER: usize = 500;
/// Maximum window length allowed for `RollingBall` morphological baselines.
pub const MAX_ROLLING_BALL_WINDOW: usize = 50_000;

/// Validate baseline estimator parameters to prevent non-finite math or CPU DoS.
pub fn validate_baseline_method(method: BaselineMethod) -> Result<(), ChromDspError> {
    match method {
        BaselineMethod::ArPls {
            lambda,
            max_iter,
            tol,
        } => {
            if !lambda.is_finite() || lambda <= 0.0 {
                return Err(ChromDspError::InvalidInput(
                    "arPLS lambda must be positive and finite".into(),
                ));
            }
            if max_iter == 0 || max_iter > MAX_BASELINE_ITER {
                return Err(ChromDspError::InvalidInput(format!(
                    "arPLS max_iter ({max_iter}) must be in 1..={MAX_BASELINE_ITER}"
                )));
            }
            if !tol.is_finite() || tol <= 0.0 {
                return Err(ChromDspError::InvalidInput(
                    "arPLS tol must be positive and finite".into(),
                ));
            }
        }
        BaselineMethod::AsLs {
            lambda,
            p,
            max_iter,
        } => {
            if !lambda.is_finite() || lambda <= 0.0 || !(0.0 < p && p < 1.0) {
                return Err(ChromDspError::InvalidInput(
                    "AsLS requires finite lambda > 0 and 0 < p < 1".into(),
                ));
            }
            if max_iter == 0 || max_iter > MAX_BASELINE_ITER {
                return Err(ChromDspError::InvalidInput(format!(
                    "AsLS max_iter ({max_iter}) must be in 1..={MAX_BASELINE_ITER}"
                )));
            }
        }
        BaselineMethod::RollingBall { window_points } => {
            if !(3..=MAX_ROLLING_BALL_WINDOW).contains(&window_points) {
                return Err(ChromDspError::InvalidInput(format!(
                    "rolling_ball window_points ({window_points}) must be in 3..={MAX_ROLLING_BALL_WINDOW}"
                )));
            }
        }
    }
    Ok(())
}

/// Compute baseline estimate for `y` with optional boolean mask (`mask[i] == true` forces zero
/// weight in `arPLS`/`AsLS`, bridging cleanly across void/excipient artifacts).
pub fn compute_baseline(
    y: &[f64],
    method: BaselineMethod,
    void_mask: Option<&[bool]>,
) -> Result<Vec<f64>, ChromDspError> {
    validate_baseline_method(method)?;
    let n = y.len();
    if n < 4 {
        return Err(ChromDspError::InsufficientPoints(
            "baseline estimation requires at least 4 points".into(),
        ));
    }
    for (i, &v) in y.iter().enumerate() {
        if !v.is_finite() {
            return Err(ChromDspError::NonFiniteValue(format!("y[{i}]")));
        }
    }
    if let Some(m) = void_mask
        && m.len() != n {
            return Err(ChromDspError::InvalidInput(format!(
                "void_mask len ({}) != signal len ({n})",
                m.len()
            )));
        }

    match method {
        BaselineMethod::ArPls {
            lambda,
            max_iter,
            tol,
        } => {
            if !lambda.is_finite() || lambda <= 0.0 {
                return Err(ChromDspError::InvalidInput(
                    "arPLS lambda must be positive and finite".into(),
                ));
            }
            let mut w = vec![1.0_f64; n];
            if let Some(mask) = void_mask {
                for (wi, &masked) in w.iter_mut().zip(mask.iter()) {
                    if masked {
                        *wi = 0.0;
                    }
                }
            }
            let mut z = vec![0.0_f64; n];
            for _ in 0..max_iter.max(1) {
                z = solve_whittaker_d2(y, &w, lambda);
                let mut neg_residuals = Vec::new();
                for i in 0..n {
                    if void_mask.is_some_and(|m| m[i]) {
                        continue;
                    }
                    let d = y[i] - z[i];
                    if d < 0.0 {
                        neg_residuals.push(d);
                    }
                }
                if neg_residuals.len() < 2 {
                    // Guard against degenerate variance when fewer than 2 negative residuals exist
                    let fallback_std = neg_residuals
                        .first()
                        .map(|d| d.abs().max(1e-12))
                        .unwrap_or(1e-12);
                    let mut w_new = vec![0.0_f64; n];
                    for i in 0..n {
                        if void_mask.is_some_and(|m| m[i]) {
                            w_new[i] = 0.0;
                        } else if y[i] - z[i] <= 0.0 {
                            w_new[i] = 1.0;
                        } else {
                            let arg = (2.0 * (y[i] - z[i]) / fallback_std).clamp(-60.0, 60.0);
                            w_new[i] = 1.0 / (1.0 + arg.exp());
                        }
                    }
                    z = solve_whittaker_d2(y, &w_new, lambda);
                    break;
                }
                let mean_neg = neg_residuals.iter().sum::<f64>() / neg_residuals.len() as f64;
                let var_neg = neg_residuals
                    .iter()
                    .map(|&d| (d - mean_neg).powi(2))
                    .sum::<f64>()
                    / neg_residuals.len() as f64;
                let std_neg = var_neg.sqrt().max(1e-12);

                let mut w_new = vec![0.0_f64; n];
                let mut diff_norm_sq = 0.0_f64;
                let mut w_norm_sq = 0.0_f64;
                for i in 0..n {
                    if void_mask.is_some_and(|m| m[i]) {
                        w_new[i] = 0.0;
                        continue;
                    }
                    let d = y[i] - z[i];
                    let wn = if d <= 0.0 {
                        1.0
                    } else {
                        let arg = (2.0 * (d - (2.0 * std_neg - mean_neg)) / std_neg)
                            .clamp(-60.0, 60.0);
                        1.0 / (1.0 + arg.exp())
                    };
                    w_new[i] = wn;
                    diff_norm_sq += (wn - w[i]).powi(2);
                    w_norm_sq += w[i].powi(2);
                }
                let rel_change = (diff_norm_sq / w_norm_sq.max(1e-18)).sqrt();
                w = w_new;
                if rel_change < tol {
                    break;
                }
            }
            Ok(z)
        }
        BaselineMethod::AsLs {
            lambda,
            p,
            max_iter,
        } => {
            if !lambda.is_finite() || lambda <= 0.0 || !(0.0 < p && p < 1.0) {
                return Err(ChromDspError::InvalidInput(
                    "AsLS requires lambda > 0 and 0 < p < 1".into(),
                ));
            }
            let mut w = vec![1.0_f64; n];
            if let Some(mask) = void_mask {
                for (wi, &masked) in w.iter_mut().zip(mask.iter()) {
                    if masked {
                        *wi = 0.0;
                    }
                }
            }
            let mut z = vec![0.0_f64; n];
            for _ in 0..max_iter.max(1) {
                z = solve_whittaker_d2(y, &w, lambda);
                for i in 0..n {
                    if void_mask.is_some_and(|m| m[i]) {
                        w[i] = 0.0;
                    } else if y[i] > z[i] {
                        w[i] = p;
                    } else {
                        w[i] = 1.0 - p;
                    }
                }
            }
            Ok(z)
        }
        BaselineMethod::RollingBall { window_points } => {
            let half = window_points.max(3) / 2;
            // Respect void_mask by linearly bridging across masked indices before morphology
            let work: Vec<f64> = if let Some(mask) = void_mask {
                bridge_masked_signal(y, mask)
            } else {
                y.to_vec()
            };
            // O(N) monotonic-deque morphological erosion (sliding min)
            let eroded = sliding_extrema_deque(&work, half, false);
            // O(N) monotonic-deque morphological dilation (sliding max)
            let opened = sliding_extrema_deque(&eroded, half, true);
            // O(N) prefix-sum boxcar smoothing
            let smooth_half = (half / 2).max(1);
            let mut prefix = Vec::with_capacity(n + 1);
            prefix.push(0.0_f64);
            for &v in &opened {
                prefix.push(prefix[prefix.len() - 1] + v);
            }
            let mut out = vec![0.0_f64; n];
            for (i, slot) in out.iter_mut().enumerate() {
                let lo = i.saturating_sub(smooth_half);
                let hi = (i + smooth_half).min(n - 1);
                *slot = (prefix[hi + 1] - prefix[lo]) / ((hi - lo + 1) as f64);
            }
            Ok(out)
        }
    }
}

/// Subtract an interpolated blank chromatogram from a sample trace.
pub fn subtract_blank(
    sample_x: &[f64],
    sample_y: &[f64],
    blank_x: &[f64],
    blank_y: &[f64],
) -> Result<Vec<f64>, ChromDspError> {
    if sample_x.len() != sample_y.len() || sample_x.is_empty() {
        return Err(ChromDspError::InvalidInput(
            "sample_x and sample_y must have equal non-zero length".into(),
        ));
    }
    if blank_x.len() != blank_y.len() || blank_x.len() < 2 {
        return Err(ChromDspError::InvalidInput(
            "blank_x and blank_y must have equal length >= 2".into(),
        ));
    }
    let mut out = Vec::with_capacity(sample_x.len());
    for (&x, &y) in sample_x.iter().zip(sample_y.iter()) {
        let b = linear_interp(blank_x, blank_y, x);
        out.push(y - b);
    }
    Ok(out)
}

/// Exact $O(n)$ pentadiagonal $LDL^T$ solver for $(W + \lambda D_2^T D_2) z = W y$.
fn solve_whittaker_d2(y: &[f64], w: &[f64], lambda: f64) -> Vec<f64> {
    let n = y.len();
    let mut d = vec![0.0_f64; n];
    let mut l1 = vec![0.0_f64; n];
    let mut l2 = vec![0.0_f64; n];

    // Banded LDL^T factorization
    for i in 0..n {
        let p_diag = if i == 0 || i == n - 1 {
            1.0
        } else if i == 1 || i == n - 2 {
            5.0
        } else {
            6.0
        };
        let a_ii = w[i] + 1e-12 + lambda * p_diag;

        let mut di = a_ii;
        if i >= 1 {
            di -= l1[i - 1] * l1[i - 1] * d[i - 1];
        }
        if i >= 2 {
            di -= l2[i - 2] * l2[i - 2] * d[i - 2];
        }
        d[i] = di.max(1e-15);

        if i + 1 < n {
            let p_sub1 = if i == 0 || i == n - 2 { -2.0 } else { -4.0 };
            let a_i1 = lambda * p_sub1;
            let mut num = a_i1;
            if i >= 1 {
                num -= l2[i - 1] * l1[i - 1] * d[i - 1];
            }
            l1[i] = num / d[i];
        }
        if i + 2 < n {
            l2[i] = lambda / d[i];
        }
    }

    // Forward solve L u = W y
    let mut u = vec![0.0_f64; n];
    for i in 0..n {
        let mut val = w[i] * y[i];
        if i >= 1 {
            val -= l1[i - 1] * u[i - 1];
        }
        if i >= 2 {
            val -= l2[i - 2] * u[i - 2];
        }
        u[i] = val;
    }

    // Backward solve L^T z = D^{-1} u
    let mut z = vec![0.0_f64; n];
    for i in (0..n).rev() {
        let mut val = u[i] / d[i];
        if i + 1 < n {
            val -= l1[i] * z[i + 1];
        }
        if i + 2 < n {
            val -= l2[i] * z[i + 2];
        }
        z[i] = val;
    }

    z
}

/// Overflow-proof scaled complementary error function:
///
/// $$\text{erfcx}(z) = e^{z^2}\,\text{erfc}(z)$$
///
/// Implements Cody's rational Chebyshev approximation (~1e-15 double precision across $z \ge 0$)
/// and asymptotic expansion for $z > 26.5$, never overflowing to `f64::INFINITY * 0.0 = NaN`.
pub fn erfcx(z: f64) -> f64 {
    if z.is_nan() {
        return f64::NAN;
    }
    if z < 0.0 {
        let pos = erfcx(-z);
        let z2 = z * z;
        if z2 > 709.0 {
            return f64::INFINITY;
        }
        return 2.0 * z2.exp() - pos;
    }
    if z < 0.46875 {
        eval_cody_erfcx_small(z)
    } else if z <= 4.0 {
        eval_cody_erfcx_0_to_4(z)
    } else if z <= 26.5 {
        eval_cody_erfcx_4_to_26(z)
    } else {
        // High-z asymptotic expansion: (1 / (sqrt(pi) * z)) * (1 - 1/(2z^2) + 3/(4z^4) - 15/(8z^6))
        const INV_SQRT_PI: f64 = 0.564_189_583_547_756_3;
        let inv_z = 1.0 / z;
        let inv_z2 = inv_z * inv_z;
        INV_SQRT_PI
            * inv_z
            * (1.0 - 0.5 * inv_z2 + 0.75 * inv_z2 * inv_z2 - 1.875 * inv_z2 * inv_z2 * inv_z2)
    }
}

fn eval_cody_erfcx_small(z: f64) -> f64 {
    // Cody (1969) SPECFUN rational Chebyshev approximation for erf(z) on |z| < 0.46875
    const A: [f64; 5] = [
        3.161_123_743_870_565_5,
        1.138_641_541_510_501_6e2,
        3.774_852_376_853_02e2,
        3.209_377_589_138_469_4e3,
        1.857_777_061_846_031_5e-1,
    ];
    const B: [f64; 4] = [
        2.360_129_095_234_412_2e1,
        2.440_246_379_344_441_7e2,
        1.282_616_526_077_372_3e3,
        2.844_236_833_439_171e3,
    ];
    let zsq = z * z;
    let mut xnum = A[4] * zsq;
    let mut xden = zsq;
    for i in 0..3 {
        xnum = (xnum + A[i]) * zsq;
        xden = (xden + B[i]) * zsq;
    }
    let erf_z = z * (xnum + A[3]) / (xden + B[3]);
    zsq.exp() * (1.0 - erf_z)
}

fn eval_cody_erfcx_0_to_4(z: f64) -> f64 {
    // Cody (1969) SPECFUN erfcx coefficients for 0.46875 <= z <= 4.0 (also accurate down to 0.0!)
    const C: [f64; 9] = [
        5.641_884_969_886_701e-1,
        8.883_149_794_388_377,
        6.611_919_063_714_163e1,
        2.986_351_381_974_001e2,
        8.819_522_212_417_69e2,
        1.712_047_612_634_070_7e3,
        2.051_078_377_826_071_6e3,
        1.230_339_354_797_997_2e3,
        2.153_115_354_744_038_3e-8,
    ];
    const D: [f64; 8] = [
        1.574_492_611_070_983_5e1,
        1.176_939_508_913_125e2,
        5.371_811_018_620_099e2,
        1.621_389_574_566_690_3e3,
        3.290_799_235_733_459_7e3,
        4.362_619_090_143_247e3,
        3.439_367_674_143_721_6e3,
        1.230_339_354_803_749_5e3,
    ];
    let mut xnum = C[8] * z;
    let mut xden = z;
    for i in 0..7 {
        xnum = (xnum + C[i]) * z;
        xden = (xden + D[i]) * z;
    }
    (xnum + C[7]) / (xden + D[7])
}

fn eval_cody_erfcx_4_to_26(z: f64) -> f64 {
    const P: [f64; 6] = [
        3.053_266_349_612_323_6e-1,
        3.603_448_999_498_044_5e-1,
        1.257_817_261_112_292_6e-1,
        1.608_378_514_874_227_5e-2,
        6.587_491_615_298_378e-4,
        1.631_538_713_730_209_7e-2,
    ];
    const Q: [f64; 5] = [
        2.568_520_192_289_822,
        1.872_952_849_923_460_4,
        5.279_051_029_514_285e-1,
        6.051_834_131_244_132e-2,
        2.335_204_976_268_691_8e-3,
    ];
    const INV_SQRT_PI: f64 = 0.564_189_583_547_756_3;

    let y = 1.0 / (z * z);
    let mut xnum = P[5] * y;
    let mut xden = y;
    for i in 0..4 {
        xnum = (xnum + P[i]) * y;
        xden = (xden + Q[i]) * y;
    }
    let ratio = y * (xnum + P[4]) / (xden + Q[4]);
    (INV_SQRT_PI - ratio) / z
}

/// Overflow-proof evaluation of the Exponentially Modified Gaussian (EMG) peak model
/// using `erfcx` across all $\sigma / \tau \in (10^{-6}, 10^{+6})$ without ever
/// producing `f64::INFINITY * 0.0 = NaN`.
pub fn eval_emg(x: f64, p: EmgParams) -> f64 {
    if p.area <= 0.0 || p.sigma <= 0.0 || p.tau <= 0.0 || !x.is_finite() {
        return 0.0;
    }
    let s_over_t = p.sigma / p.tau;
    let x_norm = (x - p.mu) / p.sigma;
    let z = std::f64::consts::FRAC_1_SQRT_2 * (s_over_t - x_norm);

    if z >= 0.0 {
        let g = (-0.5 * x_norm * x_norm).exp();
        if g == 0.0 {
            return 0.0;
        }
        (p.area / (2.0 * p.tau)) * g * erfcx(z)
    } else {
        // z < 0 implies exp_arg = 0.5*(sigma/tau)^2 - (x - mu)/tau < 0 strictly -> no overflow!
        let exp_arg = 0.5 * s_over_t * s_over_t - (x - p.mu) / p.tau;
        let e = exp_arg.exp();
        if e == 0.0 {
            return 0.0;
        }
        let erfc_z = 2.0 - (-z * z).exp() * erfcx(-z);
        (p.area / (2.0 * p.tau)) * e * erfc_z
    }
}

/// Fit an overflow-proof EMG peak model to `(x, y)` using bounded Levenberg–Marquardt.
pub fn fit_emg_peak(x: &[f64], y: &[f64]) -> Result<EmgFit, ChromDspError> {
    if x.len() != y.len() || x.len() < 5 {
        return Err(ChromDspError::InsufficientPoints(
            "EMG fitting requires at least 5 (x, y) points".into(),
        ));
    }
    for (i, (&xv, &yv)) in x.iter().zip(y.iter()).enumerate() {
        if !xv.is_finite() || !yv.is_finite() {
            return Err(ChromDspError::NonFiniteValue(format!("EMG input[{i}]")));
        }
    }

    // Moment-based initialization
    let mut area_est = 0.0_f64;
    let mut max_y = f64::NEG_INFINITY;
    let mut apex_idx = 0usize;
    for i in 0..x.len() {
        if y[i] > max_y {
            max_y = y[i];
            apex_idx = i;
        }
        if i > 0 {
            area_est += 0.5 * (y[i - 1].max(0.0) + y[i].max(0.0)) * (x[i] - x[i - 1]).abs();
        }
    }
    if max_y <= 0.0 || area_est <= 0.0 {
        return Err(ChromDspError::InvalidInput(
            "EMG fitting requires positive peak signal".into(),
        ));
    }

    let x_span = (x.last().unwrap() - x[0]).abs().max(1e-6);
    let apex_x = x[apex_idx];
    let half_h = 0.5 * max_y;
    let left_x = find_crossing_left(x, y, apex_idx, half_h).unwrap_or(apex_x - 0.05 * x_span);
    let right_x = find_crossing_right(x, y, apex_idx, half_h).unwrap_or(apex_x + 0.05 * x_span);
    let fwhm = (right_x - left_x).max(1e-5);
    let left_hw = (apex_x - left_x).max(1e-5);
    let right_hw = (right_x - apex_x).max(1e-5);

    let init_sigma = (left_hw / 1.1774).max(fwhm * 0.15).max(1e-5);
    let init_tau = ((right_hw - left_hw).max(0.05 * init_sigma)).max(1e-5);
    let init_mu = apex_x - 0.5 * init_tau.min(init_sigma);

    // Optimize in unconstrained/bounded parameter vector [area, mu, sigma, tau]
    let mut p = [area_est, init_mu, init_sigma, init_tau];
    let min_x = x[0] - x_span;
    let max_x = *x.last().unwrap() + x_span;

    let eval_cost = |pv: &[f64; 4]| -> f64 {
        let ep = EmgParams {
            area: pv[0],
            mu: pv[1],
            sigma: pv[2],
            tau: pv[3],
        };
        let mut s = 0.0;
        for (&xv, &yv) in x.iter().zip(y.iter()) {
            let r = eval_emg(xv, ep) - yv;
            s += r * r;
        }
        s
    };

    let mut cost = eval_cost(&p);
    let mut damping = 1e-3_f64;
    let max_iter = 80usize;
    let mut converged = false;
    let mut iters = 0usize;

    for iter in 0..max_iter {
        iters = iter + 1;
        let ep = EmgParams {
            area: p[0],
            mu: p[1],
            sigma: p[2],
            tau: p[3],
        };

        // Accumulate J^T J (4x4) and J^T r (4) via central finite differences
        let mut jtj = [[0.0_f64; 4]; 4];
        let mut jtr = [0.0_f64; 4];
        let steps = [
            (p[0].abs() * 1e-5).max(1e-8),
            (p[2].abs() * 1e-4).max(1e-7),
            (p[2].abs() * 1e-5).max(1e-8),
            (p[3].abs() * 1e-5).max(1e-8),
        ];

        for (&xv, &yv) in x.iter().zip(y.iter()) {
            let f0 = eval_emg(xv, ep);
            let r = f0 - yv;
            let mut jrow = [0.0_f64; 4];
            for k in 0..4 {
                let mut pp = p;
                let mut pm = p;
                pp[k] += steps[k];
                pm[k] = if k == 1 {
                    pm[k] - steps[k]
                } else {
                    (pm[k] - steps[k]).max(1e-9)
                };
                let fp = eval_emg(
                    xv,
                    EmgParams {
                        area: pp[0],
                        mu: pp[1],
                        sigma: pp[2],
                        tau: pp[3],
                    },
                );
                let fm = eval_emg(
                    xv,
                    EmgParams {
                        area: pm[0],
                        mu: pm[1],
                        sigma: pm[2],
                        tau: pm[3],
                    },
                );
                jrow[k] = (fp - fm) / (pp[k] - pm[k]).max(1e-12);
            }
            for a in 0..4 {
                jtr[a] += jrow[a] * r;
                for b in 0..4 {
                    jtj[a][b] += jrow[a] * jrow[b];
                }
            }
        }

        // Solve (J^T J + damping * diag(J^T J)) delta = -J^T r
        let mut mat = jtj;
        for (a, row) in mat.iter_mut().enumerate() {
            let diag = row[a].abs().max(1e-12);
            row[a] += damping * diag;
        }
        let rhs = [-jtr[0], -jtr[1], -jtr[2], -jtr[3]];
        let Some(delta) = solve_4x4(mat, rhs) else {
            damping *= 10.0;
            continue;
        };

        let mut cand = [
            (p[0] + delta[0]).clamp(1e-9, area_est * 100.0),
            (p[1] + delta[1]).clamp(min_x, max_x),
            (p[2] + delta[2]).clamp(1e-6, x_span * 2.0),
            (p[3] + delta[3]).clamp(1e-6, x_span * 5.0),
        ];
        // Guard against any non-finite candidate
        if cand.iter().any(|v| !v.is_finite()) {
            damping *= 10.0;
            continue;
        }

        let cand_cost = eval_cost(&cand);
        if cand_cost < cost {
            let rel_imp = (cost - cand_cost) / cost.max(1e-18);
            p = cand;
            cost = cand_cost;
            damping = (damping * 0.3).max(1e-10);
            if rel_imp < 1e-10 {
                converged = true;
                break;
            }
        } else {
            // Try half-step damping before increasing lambda
            for k in 0..4 {
                cand[k] = p[k] + 0.5 * (cand[k] - p[k]);
            }
            let half_cost = eval_cost(&cand);
            if half_cost < cost {
                p = cand;
                cost = half_cost;
            } else {
                damping = (damping * 5.0).min(1e12);
            }
        }
    }

    let mean_y = y.iter().sum::<f64>() / y.len() as f64;
    let ss_tot: f64 = y.iter().map(|&v| (v - mean_y).powi(2)).sum();
    let r_squared = if ss_tot > 1e-18 {
        (1.0 - cost / ss_tot).clamp(0.0, 1.0)
    } else {
        1.0
    };
    let rmse = (cost / y.len() as f64).sqrt();
    if r_squared > 0.99 {
        converged = true;
    }

    Ok(EmgFit {
        params: EmgParams {
            area: p[0],
            mu: p[1],
            sigma: p[2],
            tau: p[3],
        },
        r_squared,
        rmse,
        iterations: iters,
        converged,
    })
}

/// Detect peaks on baseline-subtracted signal `y_net` (with monotonically increasing `x`),
/// apply Perpendicular Drop or Exponential Tangent Skim on fused clusters, and compute
/// full Pharmacopeia metrics under `config.convention`.
pub fn detect_and_integrate_peaks(
    x: &[f64],
    y_net: &[f64],
    config: &PeakDetectionConfig,
) -> Result<IntegrationSummary, ChromDspError> {
    let n = x.len();
    if n != y_net.len() || n < 5 {
        return Err(ChromDspError::InsufficientPoints(
            "peak detection requires at least 5 points".into(),
        ));
    }
    for i in 0..n {
        if !x[i].is_finite() || !y_net[i].is_finite() {
            return Err(ChromDspError::NonFiniteValue(format!("trace[{i}]")));
        }
        if i > 0 && x[i] <= x[i - 1] {
            return Err(ChromDspError::InvalidInput(format!(
                "x-axis must be strictly increasing at index {i}"
            )));
        }
    }

    // 1. Find candidate local maxima above `min_height`, centering flat-top saturated plateaus
    let mut raw_maxima = Vec::new();
    let mut i = 1usize;
    while i < n - 1 {
        if y_net[i] >= config.min_height && y_net[i] > y_net[i - 1] {
            let mut plateau_end = i;
            while plateau_end + 1 < n - 1 && (y_net[plateau_end + 1] - y_net[i]).abs() <= 1e-15 {
                plateau_end += 1;
            }
            if y_net[plateau_end] > y_net[plateau_end + 1] {
                raw_maxima.push((i + plateau_end) / 2);
                i = plateau_end + 1;
                continue;
            }
        }
        i += 1;
    }

    // 2. Filter by prominence against flanking minima / baseline
    let mut apex_indices = Vec::new();
    for &idx in &raw_maxima {
        let h = y_net[idx];
        // Walk left to higher peak or start
        let mut left_min = h;
        let mut j = idx;
        while j > 0 {
            j -= 1;
            if y_net[j] < left_min {
                left_min = y_net[j];
            }
            if y_net[j] > h {
                break;
            }
        }
        // Walk right to higher peak or end
        let mut right_min = h;
        let mut k = idx;
        while k + 1 < n {
            k += 1;
            if y_net[k] < right_min {
                right_min = y_net[k];
            }
            if y_net[k] > h {
                break;
            }
        }
        let ref_base = left_min.max(right_min).max(0.0);
        let prominence = h - ref_base;
        if prominence >= config.min_prominence {
            apex_indices.push(idx);
        }
    }

    // Merge peaks that are closer than min_width_pts (keeping taller apex)
    let mut filtered: Vec<usize> = Vec::new();
    for idx in apex_indices {
        if let Some(&prev) = filtered.last()
            && idx - prev < config.min_width_pts {
                if y_net[idx] > y_net[prev] {
                    *filtered.last_mut().unwrap() = idx;
                }
                continue;
            }
        filtered.push(idx);
    }

    if filtered.is_empty() {
        return Ok(IntegrationSummary {
            convention: config.convention,
            convention_badge: config.convention.badge().to_string(),
            total_area: 0.0,
            peaks: Vec::new(),
            warnings: vec!["No peaks exceeded detection thresholds.".into()],
        });
    }

    // 3. Determine initial boundaries [start_i, end_i] for each peak
    let baseline_eps = (config.min_height * 0.05).max(1e-6);
    let m = filtered.len();
    let mut starts = vec![0usize; m];
    let mut ends = vec![n - 1; m];
    let mut valley_between: Vec<Option<usize>> = vec![None; m];

    // First peak start
    starts[0] = walk_left_to_baseline(y_net, filtered[0], 0, baseline_eps);
    // Last peak end
    ends[m - 1] = walk_right_to_baseline(y_net, filtered[m - 1], n - 1, baseline_eps);

    for p in 0..m - 1 {
        let a = filtered[p];
        let b = filtered[p + 1];
        // Find minimum between a and b
        let mut v_idx = a;
        let mut v_val = f64::INFINITY;
        for (i, &yi) in y_net.iter().enumerate().take(b + 1).skip(a) {
            if yi < v_val {
                v_val = yi;
                v_idx = i;
            }
        }
        if v_val <= baseline_eps {
            // Baseline resolved
            ends[p] = walk_right_to_baseline(y_net, a, v_idx, baseline_eps);
            starts[p + 1] = walk_left_to_baseline(y_net, b, v_idx, baseline_eps);
            valley_between[p + 1] = None;
        } else {
            // Fused cluster sharing valley v_idx
            ends[p] = v_idx;
            starts[p + 1] = v_idx;
            valley_between[p + 1] = Some(v_idx);
        }
    }

    // 4. Compute Perpendicular Drop areas first
    let mut areas = vec![0.0_f64; m];
    let mut perp_areas = vec![0.0_f64; m];
    let mut modes = vec![SeparationMode::BaselineResolved; m];
    let mut skim_recommended = vec![false; m];
    let mut skim_curves: Vec<Vec<(f64, f64)>> = vec![Vec::new(); m];
    let mut warnings = Vec::new();

    for p in 0..m {
        let a = trapezoid_pos(x, y_net, starts[p], ends[p]);
        areas[p] = a;
        perp_areas[p] = a;
        if valley_between[p].is_some() || (p + 1 < m && valley_between[p + 1].is_some()) {
            modes[p] = SeparationMode::PerpendicularDrop;
        }
    }

    // 5. Evaluate trailing rider criteria & apply Exponential Tangent Skim
    for p in 1..m {
        let Some(v_idx) = valley_between[p] else {
            continue;
        };
        let parent_area_perp = areas[p - 1];
        let rider_area_perp = areas[p];
        let rider_apex = y_net[filtered[p]];
        let valley_h = y_net[v_idx];

        let r_end = ends[p];
        if rider_area_perp <= 0.0 || y_net[filtered[p - 1]] <= rider_apex || r_end <= v_idx {
            continue;
        }

        // Compute candidate tangent skim to avoid circular under-reporting of parent/rider ratio
        // when the parent's exponential tail inflates the perpendicular-drop rider area.
        let (skimmed_rider_area, parent_reclaimed_area, curve) =
            compute_exponential_tangent_skim(x, y_net, v_idx, r_end);
        let eff_parent = parent_area_perp + parent_reclaimed_area;
        let eff_ratio = if skimmed_rider_area > 1e-15 {
            eff_parent / skimmed_rider_area
        } else {
            parent_area_perp / rider_area_perp
        };
        let perp_ratio = parent_area_perp / rider_area_perp;

        let is_trailing_rider =
            (perp_ratio > 10.0 || eff_ratio > 10.0) && valley_h > 0.05 * rider_apex;

        if is_trailing_rider {
            skim_recommended[p] = true;
            if config.auto_tangent_skim {
                areas[p] = skimmed_rider_area;
                areas[p - 1] += parent_reclaimed_area;
                modes[p] = SeparationMode::ExponentialTangentSkim;
                skim_curves[p] = curve;
                warnings.push(format!(
                    "Peak {} (x={:.3}) detected as rider on Peak {} (area ratio {:.1}:1, valley {:.1}% of rider apex): Exponential Tangent Skim applied.",
                    p + 1,
                    x[filtered[p]],
                    p,
                    eff_ratio,
                    100.0 * valley_h / rider_apex.max(1e-12)
                ));
            } else {
                warnings.push(format!(
                    "Peak {} (x={:.3}) meets rider skim criteria (area ratio {:.1}:1, valley {:.1}% of rider apex): rider_skim_recommended = true.",
                    p + 1,
                    x[filtered[p]],
                    eff_ratio,
                    100.0 * valley_h / rider_apex.max(1e-12)
                ));
            }
        }
    }

    let total_area: f64 = areas.iter().sum();

    // 6. Compute widths & Pharmacopeia metrics for every peak
    let mut peaks = Vec::with_capacity(m);
    for p in 0..m {
        let apex = filtered[p];
        let rt = x[apex];
        let s_i = starts[p];
        let e_i = ends[p];

        // If tangent-skimmed, measure peak height/widths relative to the skim curve!
        let (local_x, local_y): (Vec<f64>, Vec<f64>) = if !skim_curves[p].is_empty() {
            let mut lx = Vec::with_capacity(e_i - s_i + 1);
            let mut ly = Vec::with_capacity(e_i - s_i + 1);
            for (k, i) in (s_i..=e_i).enumerate() {
                let b_skim = skim_curves[p].get(k).map(|pt| pt.1).unwrap_or(0.0);
                lx.push(x[i]);
                ly.push((y_net[i] - b_skim).max(0.0));
            }
            (lx, ly)
        } else {
            (x[s_i..=e_i].to_vec(), y_net[s_i..=e_i].to_vec())
        };
        let local_apex = apex - s_i;
        let apex_h = local_y.get(local_apex).copied().unwrap_or(y_net[apex]);

        let (w50, _, _) = measure_width_at_fraction(&local_x, &local_y, local_apex, 0.50);
        let (w10, a10, b10) = measure_width_at_fraction(&local_x, &local_y, local_apex, 0.10);
        let (w05, a05, _) = measure_width_at_fraction(&local_x, &local_y, local_apex, 0.05);
        let wb = measure_tangent_baseline_width(&local_x, &local_y, local_apex, w50);

        let tailing_5pct = if a05 > 1e-12 { w05 / (2.0 * a05) } else { 1.0 };
        let asym_10pct = if a10 > 1e-12 { b10 / a10 } else { 1.0 };

        let n_plates = match config.convention {
            MethodConvention::Usp621Harmonized => {
                if w50 > 1e-12 {
                    5.54 * (rt / w50).powi(2)
                } else {
                    0.0
                }
            }
            MethodConvention::UspLegacyTangent => {
                if wb > 1e-12 {
                    16.0 * (rt / wb).powi(2)
                } else {
                    0.0
                }
            }
            MethodConvention::FoleyDorseyEmg => {
                if w10 > 1e-12 {
                    41.7 * (rt / w10).powi(2) / (asym_10pct + 1.25)
                } else {
                    0.0
                }
            }
        };

        let resolution_vs_prev = if p > 0 {
            let prev: &IntegratedPeak = &peaks[p - 1];
            let dt = (rt - prev.retention_x).abs();
            let rs = match config.convention {
                MethodConvention::Usp621Harmonized | MethodConvention::FoleyDorseyEmg => {
                    let denom = prev.width_half_height + w50;
                    if denom > 1e-12 {
                        1.18 * dt / denom
                    } else {
                        0.0
                    }
                }
                MethodConvention::UspLegacyTangent => {
                    let denom = prev.width_tangent_base + wb;
                    if denom > 1e-12 {
                        2.0 * dt / denom
                    } else {
                        0.0
                    }
                }
            };
            Some(rs)
        } else {
            None
        };

        let area_pct = if total_area > 1e-15 {
            100.0 * areas[p] / total_area
        } else {
            0.0
        };

        peaks.push(IntegratedPeak {
            index: p + 1,
            retention_x: rt,
            start_x: x[s_i],
            end_x: x[e_i],
            apex_height: apex_h,
            area: areas[p],
            area_percent: area_pct,
            separation_mode: modes[p],
            rider_skim_recommended: skim_recommended[p],
            perp_drop_area: if modes[p] == SeparationMode::ExponentialTangentSkim {
                Some(perp_areas[p])
            } else {
                None
            },
            skim_curve: std::mem::take(&mut skim_curves[p]),
            width_half_height: w50,
            width_10pct: w10,
            width_5pct: w05,
            width_tangent_base: wb,
            tailing_factor_5pct: tailing_5pct,
            asymmetry_10pct: asym_10pct,
            theoretical_plates_n: n_plates,
            resolution_vs_prev,
            convention: config.convention,
            convention_badge: config.convention.badge().to_string(),
            label: None,
            manual_edited: false,
        });
    }

    Ok(IntegrationSummary {
        convention: config.convention,
        convention_badge: config.convention.badge().to_string(),
        total_area,
        peaks,
        warnings,
    })
}

/// Apply manual baseline anchor points `(x, y)` onto an automatic baseline curve `base`.
///
/// - With 0 anchors: returns `base.to_vec()`.
/// - With 1 anchor `(ax, ay)`: linearly interpolates `(x[0], base[0]) -> (ax, ay) -> (x[last], base[last])`.
/// - With `>= 2` anchors: linearly interpolates between consecutive sorted anchors inside
///   `[first.x, last.x]`, preserving `base[i]` outside the manually anchored range.
pub fn apply_manual_baseline_anchors(
    x: &[f64],
    base: &[f64],
    anchors: &[ManualBaselineAnchor],
) -> Result<Vec<f64>, ChromDspError> {
    let n = x.len();
    if n != base.len() || n < 2 {
        return Err(ChromDspError::InsufficientPoints(
            "apply_manual_baseline_anchors requires equal x/base length >= 2".into(),
        ));
    }
    if anchors.len() > chrom_model::MAX_MANUAL_BASELINE_ANCHORS {
        return Err(ChromDspError::InvalidInput(format!(
            "baseline_anchors len {} exceeds maximum {}",
            anchors.len(),
            chrom_model::MAX_MANUAL_BASELINE_ANCHORS
        )));
    }
    for i in 0..n {
        if !x[i].is_finite() || !base[i].is_finite() {
            return Err(ChromDspError::NonFiniteValue(format!("baseline[{i}]")));
        }
        if i > 0 && x[i] <= x[i - 1] {
            return Err(ChromDspError::InvalidInput(format!(
                "x-axis must be strictly increasing at index {i}"
            )));
        }
    }
    for (i, a) in anchors.iter().enumerate() {
        if !a.x.is_finite() || !a.y.is_finite() {
            return Err(ChromDspError::NonFiniteValue(format!(
                "baseline_anchors[{i}]"
            )));
        }
    }
    if anchors.is_empty() {
        return Ok(base.to_vec());
    }

    let mut sorted: Vec<ManualBaselineAnchor> = anchors.to_vec();
    sorted.sort_by(|a, b| a.x.total_cmp(&b.x));
    // Deduplicate identical/near-identical x anchors, keeping the last supplied y
    let mut dedup: Vec<ManualBaselineAnchor> = Vec::with_capacity(sorted.len());
    for a in sorted {
        if let Some(last) = dedup.last_mut()
            && (a.x - last.x).abs() <= 1e-12
        {
            last.y = a.y;
            continue;
        }
        dedup.push(a);
    }

    if dedup.len() == 1 {
        let a = dedup[0];
        let mut pts_x = Vec::with_capacity(3);
        let mut pts_y = Vec::with_capacity(3);
        if a.x > x[0] + 1e-12 {
            pts_x.push(x[0]);
            pts_y.push(base[0]);
        }
        pts_x.push(a.x);
        pts_y.push(a.y);
        if a.x < x[n - 1] - 1e-12 {
            pts_x.push(x[n - 1]);
            pts_y.push(base[n - 1]);
        }
        if pts_x.len() == 1 {
            return Ok(vec![a.y; n]);
        }
        let out = x
            .iter()
            .map(|&xv| linear_interp(&pts_x, &pts_y, xv))
            .collect();
        return Ok(out);
    }

    let ax: Vec<f64> = dedup.iter().map(|a| a.x).collect();
    let ay: Vec<f64> = dedup.iter().map(|a| a.y).collect();
    let lo_x = ax[0];
    let hi_x = *ax.last().unwrap();

    let mut out = base.to_vec();
    for i in 0..n {
        if x[i] >= lo_x - 1e-12 && x[i] <= hi_x + 1e-12 {
            out[i] = linear_interp(&ax, &ay, x[i]);
        }
    }
    Ok(out)
}

/// Integrate chromatographic peaks honoring manual baseline anchors and optional explicit
/// peak boundaries, per-peak manual baselines, perpendicular drop, and exponential tangent skim.
pub fn integrate_with_manual_overrides(
    x: &[f64],
    y_raw: &[f64],
    auto_base: &[f64],
    overrides: &RunIntegrationOverrides,
    config: &PeakDetectionConfig,
) -> Result<(Vec<f64>, IntegrationSummary), ChromDspError> {
    let n = x.len();
    if n != y_raw.len() || n != auto_base.len() || n < 5 {
        return Err(ChromDspError::InsufficientPoints(
            "integrate_with_manual_overrides requires equal x/y_raw/auto_base length >= 5".into(),
        ));
    }
    for i in 0..n {
        if !x[i].is_finite() || !y_raw[i].is_finite() || !auto_base[i].is_finite() {
            return Err(ChromDspError::NonFiniteValue(format!("override_trace[{i}]")));
        }
        if i > 0 && x[i] <= x[i - 1] {
            return Err(ChromDspError::InvalidInput(format!(
                "x-axis must be strictly increasing at index {i}"
            )));
        }
    }
    overrides.validate_finite()?;

    let eff_base = apply_manual_baseline_anchors(x, auto_base, &overrides.baseline_anchors)?;
    let y_net_global: Vec<f64> = y_raw
        .iter()
        .zip(eff_base.iter())
        .map(|(&y, &b)| (y - b).max(0.0))
        .collect();

    if overrides.peaks.is_empty() {
        let summary = detect_and_integrate_peaks(x, &y_net_global, config)?;
        return Ok((eff_base, summary));
    }

    let mut specs = overrides.peaks.clone();
    specs.sort_by(|a, b| {
        a.start_x
            .total_cmp(&b.start_x)
            .then_with(|| a.end_x.total_cmp(&b.end_x))
    });

    let mut warnings = Vec::new();
    struct ResolvedSpec {
        spec: ManualPeakSpec,
        s_i: usize,
        e_i: usize,
        apex_i: usize,
        local_x: Vec<f64>,
        local_y: Vec<f64>,
        perp_area: f64,
    }

    let mut resolved: Vec<ResolvedSpec> = Vec::with_capacity(specs.len());
    for spec in specs {
        let s_i = nearest_index(x, spec.start_x);
        let e_i = nearest_index(x, spec.end_x);
        if s_i >= e_i {
            warnings.push(format!(
                "Skipped manual peak '{}' with collapsed span [{:.4}, {:.4}]",
                spec.id, spec.start_x, spec.end_x
            ));
            continue;
        }
        let use_local_line =
            spec.start_y.is_some() || spec.end_y.is_some() || spec.mode == ManualPeakMode::ManualBaseline;
        let y0 = spec.start_y.unwrap_or(eff_base[s_i]);
        let y1 = spec.end_y.unwrap_or(eff_base[e_i]);
        let span_x = (x[e_i] - x[s_i]).max(1e-12);

        let mut local_x = Vec::with_capacity(e_i - s_i + 1);
        let mut local_y = Vec::with_capacity(e_i - s_i + 1);
        let mut apex_i = s_i;
        let mut max_local = f64::NEG_INFINITY;
        for i in s_i..=e_i {
            let b_val = if use_local_line {
                let frac = ((x[i] - x[s_i]) / span_x).clamp(0.0, 1.0);
                y0 + frac * (y1 - y0)
            } else {
                eff_base[i]
            };
            let net = (y_raw[i] - b_val).max(0.0);
            if net > max_local {
                max_local = net;
                apex_i = i;
            }
            local_x.push(x[i]);
            local_y.push(net);
        }
        let perp_area = trapezoid_pos(&local_x, &local_y, 0, local_x.len() - 1);
        resolved.push(ResolvedSpec {
            spec,
            s_i,
            e_i,
            apex_i,
            local_x,
            local_y,
            perp_area,
        });
    }

    if resolved.is_empty() {
        warnings.push("No valid manual peak spans remained after snapping to trace grid.".into());
        return Ok((
            eff_base,
            IntegrationSummary {
                convention: config.convention,
                convention_badge: config.convention.badge().to_string(),
                total_area: 0.0,
                peaks: Vec::new(),
                warnings,
            },
        ));
    }

    let m = resolved.len();
    let mut areas: Vec<f64> = resolved.iter().map(|r| r.perp_area).collect();
    let mut modes = vec![SeparationMode::BaselineResolved; m];
    let mut perp_drop_areas: Vec<Option<f64>> = vec![None; m];
    let mut skim_curves: Vec<Vec<(f64, f64)>> = vec![Vec::new(); m];
    let mut skim_recommended = vec![false; m];

    for p in 0..m {
        let touches_prev = p > 0 && resolved[p].s_i <= resolved[p - 1].e_i.saturating_add(1);
        let touches_next = p + 1 < m && resolved[p].e_i.saturating_add(1) >= resolved[p + 1].s_i;
        match resolved[p].spec.mode {
            ManualPeakMode::BaselineResolved | ManualPeakMode::ManualBaseline => {
                modes[p] = SeparationMode::BaselineResolved;
            }
            ManualPeakMode::PerpendicularDrop => {
                modes[p] = SeparationMode::PerpendicularDrop;
            }
            ManualPeakMode::Auto => {
                modes[p] = if touches_prev || touches_next {
                    SeparationMode::PerpendicularDrop
                } else {
                    SeparationMode::BaselineResolved
                };
            }
            ManualPeakMode::ExponentialTangentSkim => {
                let s_i = resolved[p].s_i;
                let e_i = resolved[p].e_i;
                let (rider_area, parent_reclaimed, curve) =
                    compute_exponential_tangent_skim(x, &y_net_global, s_i, e_i);
                areas[p] = rider_area;
                if p > 0 && resolved[p].s_i <= resolved[p - 1].e_i.saturating_add(2) {
                    areas[p - 1] += parent_reclaimed;
                }
                modes[p] = SeparationMode::ExponentialTangentSkim;
                perp_drop_areas[p] = Some(resolved[p].perp_area);
                skim_curves[p] = curve;
                skim_recommended[p] = true;
            }
        }
    }

    let total_area: f64 = areas.iter().sum();
    let mut peaks = Vec::with_capacity(m);

    for p in 0..m {
        let r = &resolved[p];
        let rt = x[r.apex_i];
        let (meas_x, meas_y): (Vec<f64>, Vec<f64>) = if !skim_curves[p].is_empty() {
            let mut mx = Vec::with_capacity(r.e_i - r.s_i + 1);
            let mut my = Vec::with_capacity(r.e_i - r.s_i + 1);
            for (k, i) in (r.s_i..=r.e_i).enumerate() {
                let b_skim = skim_curves[p].get(k).map(|pt| pt.1).unwrap_or(0.0);
                mx.push(x[i]);
                my.push((y_net_global[i] - b_skim).max(0.0));
            }
            (mx, my)
        } else {
            (r.local_x.clone(), r.local_y.clone())
        };
        let local_apex = (r.apex_i - r.s_i).min(meas_y.len().saturating_sub(1));
        let apex_h = meas_y.get(local_apex).copied().unwrap_or(0.0);

        let (w50, _, _) = measure_width_at_fraction(&meas_x, &meas_y, local_apex, 0.50);
        let (w10, a10, b10) = measure_width_at_fraction(&meas_x, &meas_y, local_apex, 0.10);
        let (w05, a05, _) = measure_width_at_fraction(&meas_x, &meas_y, local_apex, 0.05);
        let wb = measure_tangent_baseline_width(&meas_x, &meas_y, local_apex, w50);

        let tailing_5pct = if a05 > 1e-12 { w05 / (2.0 * a05) } else { 1.0 };
        let asym_10pct = if a10 > 1e-12 { b10 / a10 } else { 1.0 };

        let n_plates = match config.convention {
            MethodConvention::Usp621Harmonized => {
                if w50 > 1e-12 {
                    5.54 * (rt / w50).powi(2)
                } else {
                    0.0
                }
            }
            MethodConvention::UspLegacyTangent => {
                if wb > 1e-12 {
                    16.0 * (rt / wb).powi(2)
                } else {
                    0.0
                }
            }
            MethodConvention::FoleyDorseyEmg => {
                if w10 > 1e-12 {
                    41.7 * (rt / w10).powi(2) / (asym_10pct + 1.25)
                } else {
                    0.0
                }
            }
        };

        let resolution_vs_prev = if p > 0 {
            let prev: &IntegratedPeak = &peaks[p - 1];
            let dt = (rt - prev.retention_x).abs();
            let rs = match config.convention {
                MethodConvention::Usp621Harmonized | MethodConvention::FoleyDorseyEmg => {
                    let denom = prev.width_half_height + w50;
                    if denom > 1e-12 {
                        1.18 * dt / denom
                    } else {
                        0.0
                    }
                }
                MethodConvention::UspLegacyTangent => {
                    let denom = prev.width_tangent_base + wb;
                    if denom > 1e-12 {
                        2.0 * dt / denom
                    } else {
                        0.0
                    }
                }
            };
            Some(rs)
        } else {
            None
        };

        let area_pct = if total_area > 1e-15 {
            100.0 * areas[p] / total_area
        } else {
            0.0
        };

        peaks.push(IntegratedPeak {
            index: p + 1,
            retention_x: rt,
            start_x: x[r.s_i],
            end_x: x[r.e_i],
            apex_height: apex_h,
            area: areas[p],
            area_percent: area_pct,
            separation_mode: modes[p],
            rider_skim_recommended: skim_recommended[p],
            perp_drop_area: perp_drop_areas[p],
            skim_curve: std::mem::take(&mut skim_curves[p]),
            width_half_height: w50,
            width_10pct: w10,
            width_5pct: w05,
            width_tangent_base: wb,
            tailing_factor_5pct: tailing_5pct,
            asymmetry_10pct: asym_10pct,
            theoretical_plates_n: n_plates,
            resolution_vs_prev,
            convention: config.convention,
            convention_badge: config.convention.badge().to_string(),
            label: r.spec.label.clone(),
            manual_edited: true,
        });
    }

    Ok((
        eff_base,
        IntegrationSummary {
            convention: config.convention,
            convention_badge: config.convention.badge().to_string(),
            total_area,
            peaks,
            warnings,
        },
    ))
}

/// Split an existing manual peak at `peak_index` into two adjacent perpendicular-drop peaks at `split_x`.
pub fn split_manual_peak(
    peaks: &[ManualPeakSpec],
    peak_index: usize,
    split_x: f64,
) -> Result<Vec<ManualPeakSpec>, ChromDspError> {
    if peak_index >= peaks.len() {
        return Err(ChromDspError::InvalidInput(format!(
            "peak_index {peak_index} out of bounds (len={})",
            peaks.len()
        )));
    }
    if !split_x.is_finite() {
        return Err(ChromDspError::NonFiniteValue("split_x".into()));
    }
    let target = &peaks[peak_index];
    if !(target.start_x < split_x && split_x < target.end_x) {
        return Err(ChromDspError::InvalidInput(format!(
            "split_x ({split_x}) must lie strictly inside peak span ({}, {})",
            target.start_x, target.end_x
        )));
    }
    let left = ManualPeakSpec {
        id: format!("{}_a", target.id),
        label: target.label.clone(),
        start_x: target.start_x,
        end_x: split_x,
        start_y: target.start_y,
        end_y: None,
        mode: ManualPeakMode::PerpendicularDrop,
    };
    let right = ManualPeakSpec {
        id: format!("{}_b", target.id),
        label: None,
        start_x: split_x,
        end_x: target.end_x,
        start_y: None,
        end_y: target.end_y,
        mode: ManualPeakMode::PerpendicularDrop,
    };
    let mut out = Vec::with_capacity(peaks.len() + 1);
    out.extend_from_slice(&peaks[..peak_index]);
    out.push(left);
    out.push(right);
    out.extend_from_slice(&peaks[peak_index + 1..]);
    Ok(out)
}

/// Merge two adjacent manual peaks (`first_index`, `second_index`) into a single peak spanning
/// `[min(start_x), max(end_x)]`.
pub fn merge_manual_peaks(
    peaks: &[ManualPeakSpec],
    first_index: usize,
    second_index: usize,
) -> Result<Vec<ManualPeakSpec>, ChromDspError> {
    if first_index >= peaks.len() || second_index >= peaks.len() {
        return Err(ChromDspError::InvalidInput(format!(
            "merge indices ({first_index}, {second_index}) out of bounds (len={})",
            peaks.len()
        )));
    }
    if first_index == second_index {
        return Err(ChromDspError::InvalidInput(
            "cannot merge a peak with itself".into(),
        ));
    }
    let lo = first_index.min(second_index);
    let hi = first_index.max(second_index);
    if hi != lo + 1 {
        return Err(ChromDspError::InvalidInput(format!(
            "merge_manual_peaks requires adjacent indices, got ({first_index}, {second_index})"
        )));
    }
    let a = &peaks[lo];
    let b = &peaks[hi];
    let merged = ManualPeakSpec {
        id: format!("{}_merged", a.id),
        label: a.label.clone().or_else(|| b.label.clone()),
        start_x: a.start_x.min(b.start_x),
        end_x: a.end_x.max(b.end_x),
        start_y: if a.start_x <= b.start_x { a.start_y } else { b.start_y },
        end_y: if b.end_x >= a.end_x { b.end_y } else { a.end_y },
        mode: ManualPeakMode::Auto,
    };
    let mut out = Vec::with_capacity(peaks.len() - 1);
    out.extend_from_slice(&peaks[..lo]);
    out.push(merged);
    out.extend_from_slice(&peaks[hi + 1..]);
    Ok(out)
}

/// Convert an automatic [`IntegrationSummary`] into editable [`ManualPeakSpec`] entries.
pub fn peaks_to_manual_specs(summary: &IntegrationSummary) -> Vec<ManualPeakSpec> {
    summary
        .peaks
        .iter()
        .map(|p| ManualPeakSpec {
            id: format!("peak_{}", p.index),
            label: p.label.clone(),
            start_x: p.start_x,
            end_x: p.end_x,
            start_y: None,
            end_y: None,
            mode: match p.separation_mode {
                SeparationMode::BaselineResolved => ManualPeakMode::BaselineResolved,
                SeparationMode::PerpendicularDrop => ManualPeakMode::PerpendicularDrop,
                SeparationMode::ExponentialTangentSkim => ManualPeakMode::ExponentialTangentSkim,
            },
        })
        .collect()
}

fn nearest_index(x: &[f64], target: f64) -> usize {
    if x.is_empty() {
        return 0;
    }
    let pos = x.partition_point(|&v| v < target);
    if pos == 0 {
        0
    } else if pos >= x.len() {
        x.len() - 1
    } else if (x[pos] - target).abs() < (target - x[pos - 1]).abs() {
        pos
    } else {
        pos - 1
    }
}

/// Compute exact Exponential Tangent Skim curve between valley index `v_idx` and rider end `r_end`.
///
/// Fits $b_{\text{skim}}(x) = y_v \exp(-k (x - x_v))$ through $(x_v, y_v)$ and $(x_e, y_e)$
/// (anchored to parent's local exponential tail decay rate when $y_e$ approaches zero),
/// clipped so $b_{\text{skim}}(x) \le y(x)$. Returns `(rider_area, parent_reclaimed_area, curve)`.
fn compute_exponential_tangent_skim(
    x: &[f64],
    y: &[f64],
    v_idx: usize,
    r_end: usize,
) -> (f64, f64, Vec<(f64, f64)>) {
    let xv = x[v_idx];
    let yv = y[v_idx].max(1e-12);

    // Estimate parent exponential decay constant k_parent just left of the valley (tangent match!)
    let mut k_parent: Option<f64> = None;
    if v_idx >= 2 {
        let mut slopes = Vec::new();
        let lookback = v_idx.saturating_sub(6);
        for i in lookback..v_idx {
            let y1 = y[i];
            let y2 = y[i + 1];
            let dx = x[i + 1] - x[i];
            if y1 > y2 && y2 > 1e-12 && dx > 1e-12 {
                let k_local = (y1 / y2).ln() / dx;
                if k_local.is_finite() && k_local > 0.0 {
                    slopes.push(k_local);
                }
            }
        }
        if !slopes.is_empty() {
            // Median decay rate for robustness against noise
            slopes.sort_by(|a, b| a.total_cmp(b));
            k_parent = Some(slopes[slopes.len() / 2]);
        }
    }

    // Refine tangent endpoint on the trailing side of the rider: pick the point where the
    // exponential curve is tangent from below (i.e. maximum decay rate k needed so curve <= y)
    let xe = x[r_end];
    let ye = y[r_end].max(0.0);
    let span = (xe - xv).max(1e-12);

    let k_endpoint = if ye > 1e-6 * yv && ye < yv {
        (yv / ye).ln() / span
    } else {
        // Decay down to 0.5% of yv across the rider span if end hit baseline
        (1.0 / 0.005_f64).ln() / span
    };

    // Use parent's actual exponential tail rate when available and physically consistent
    // (guaranteed not to cut above the signal by clamping per point, and ensuring decay >= tangent)
    let k = match k_parent {
        Some(kp) if kp > 0.05 * k_endpoint && kp < 5.0 * k_endpoint => kp,
        _ => k_endpoint,
    };

    // Enforce exact lower tangent: increase k slightly if exponential exceeds signal in the tail
    // past the rider apex (ensuring smooth non-intersecting tangent touch!)
    let mut apex_in_rider = v_idx;
    let mut max_rider_y = y[v_idx];
    for (i, &yi) in y.iter().enumerate().take(r_end + 1).skip(v_idx) {
        if yi > max_rider_y {
            max_rider_y = yi;
            apex_in_rider = i;
        }
    }
    let mut k_tangent = k;
    for i in (apex_in_rider + 1)..=r_end {
        let dx = x[i] - xv;
        if dx > 1e-12 && y[i] > 1e-9 * yv && y[i] < yv {
            let k_req = (yv / y[i]).ln() / dx;
            if k_req > k_tangent && k_req < 20.0 * k_endpoint {
                k_tangent = k_req;
            }
        }
    }

    let mut curve = Vec::with_capacity(r_end - v_idx + 1);
    let mut rider_y = Vec::with_capacity(r_end - v_idx + 1);
    let mut parent_y = Vec::with_capacity(r_end - v_idx + 1);

    for i in v_idx..=r_end {
        let dx = x[i] - xv;
        let b_exp = (yv * (-k_tangent * dx).exp()).min(y[i].max(0.0));
        curve.push((x[i], b_exp));
        rider_y.push((y[i] - b_exp).max(0.0));
        parent_y.push(b_exp.max(0.0));
    }

    let mut rider_area = 0.0;
    let mut parent_reclaimed = 0.0;
    for k_i in 1..curve.len() {
        let dx = curve[k_i].0 - curve[k_i - 1].0;
        rider_area += 0.5 * (rider_y[k_i - 1] + rider_y[k_i]) * dx;
        parent_reclaimed += 0.5 * (parent_y[k_i - 1] + parent_y[k_i]) * dx;
    }

    (rider_area, parent_reclaimed, curve)
}

fn bridge_masked_signal(y: &[f64], mask: &[bool]) -> Vec<f64> {
    let n = y.len();
    let mut out = y.to_vec();
    let mut i = 0usize;
    while i < n {
        if !mask[i] {
            i += 1;
            continue;
        }
        let start = i;
        while i < n && mask[i] {
            i += 1;
        }
        let end = i; // exclusive
        let left_val = if start > 0 { Some(out[start - 1]) } else { None };
        let right_val = if end < n { Some(out[end]) } else { None };
        match (left_val, right_val) {
            (Some(lv), Some(rv)) => {
                let span = (end - start + 1) as f64;
                for (k, slot) in out[start..end].iter_mut().enumerate() {
                    let frac = (k + 1) as f64 / span;
                    *slot = lv + frac * (rv - lv);
                }
            }
            (Some(lv), None) => out[start..end].fill(lv),
            (None, Some(rv)) => out[start..end].fill(rv),
            (None, None) => {}
        }
    }
    out
}

/// Exact O(N) monotonic-deque sliding min (`is_max = false`) or sliding max (`is_max = true`)
/// over centered window `[i.saturating_sub(half) ..= (i + half).min(n - 1)]`.
fn sliding_extrema_deque(data: &[f64], half: usize, is_max: bool) -> Vec<f64> {
    let n = data.len();
    if n == 0 {
        return Vec::new();
    }
    let mut dq: VecDeque<usize> = VecDeque::with_capacity(2 * half + 2);
    let mut out = vec![0.0_f64; n];
    let mut r = 0usize;

    for (i, slot) in out.iter_mut().enumerate() {
        let hi = (i + half).min(n - 1);
        while r <= hi {
            let v = data[r];
            while let Some(&back) = dq.back() {
                let pop = if is_max {
                    data[back] <= v
                } else {
                    data[back] >= v
                };
                if pop {
                    dq.pop_back();
                } else {
                    break;
                }
            }
            dq.push_back(r);
            r += 1;
        }
        let lo = i.saturating_sub(half);
        while let Some(&front) = dq.front() {
            if front < lo {
                dq.pop_front();
            } else {
                break;
            }
        }
        *slot = data[*dq.front().unwrap()];
    }
    out
}

fn walk_left_to_baseline(y: &[f64], apex: usize, limit: usize, eps: f64) -> usize {
    let mut i = apex;
    while i > limit && y[i] > eps {
        if y[i] < 0.25 * y[apex] && i > limit {
            // Require sustained rise over 2 consecutive steps (or boundary) to ignore 1-sample noise
            let rise1 = y[i - 1] > y[i];
            let sustained = if i >= limit + 2 {
                rise1 && y[i - 2] > y[i - 1]
            } else {
                rise1
            };
            if sustained {
                break;
            }
        }
        i -= 1;
    }
    i
}

fn walk_right_to_baseline(y: &[f64], apex: usize, limit: usize, eps: f64) -> usize {
    let mut i = apex;
    while i < limit && y[i] > eps {
        if y[i] < 0.25 * y[apex] && i < limit {
            let rise1 = y[i + 1] > y[i];
            let sustained = if i + 2 <= limit {
                rise1 && y[i + 2] > y[i + 1]
            } else {
                rise1
            };
            if sustained {
                break;
            }
        }
        i += 1;
    }
    i
}

fn trapezoid_pos(x: &[f64], y: &[f64], start: usize, end: usize) -> f64 {
    if end <= start {
        return 0.0;
    }
    let mut area = 0.0;
    for i in (start + 1)..=end {
        let y0 = y[i - 1].max(0.0);
        let y1 = y[i].max(0.0);
        area += 0.5 * (y0 + y1) * (x[i] - x[i - 1]);
    }
    area
}

/// Measure peak width `(W, a_left, b_right)` at `frac * apex_height` using exact linear interpolation.
fn measure_width_at_fraction(x: &[f64], y: &[f64], apex: usize, frac: f64) -> (f64, f64, f64) {
    let h = y[apex] * frac;
    let rt = x[apex];
    let left_x = find_crossing_left(x, y, apex, h).unwrap_or(x[0]);
    let right_x = find_crossing_right(x, y, apex, h).unwrap_or(*x.last().unwrap());
    let a = (rt - left_x).max(0.0);
    let b = (right_x - rt).max(0.0);
    (a + b, a, b)
}

/// Measure inflection-point tangent baseline width `W_b` (USP Legacy convention).
fn measure_tangent_baseline_width(x: &[f64], y: &[f64], apex: usize, fwhm: f64) -> f64 {
    let n = x.len();
    if n < 3 || apex == 0 || apex >= n - 1 {
        return fwhm * 1.6986; // Gaussian 4*sigma / (2.3548*sigma) fallback
    }
    // Max positive slope on left flank
    let mut best_ls = 0.0_f64;
    let mut ls_x = x[apex];
    let mut ls_y = y[apex];
    for i in 0..apex {
        let dx = x[i + 1] - x[i];
        if dx > 1e-12 {
            let s = (y[i + 1] - y[i]) / dx;
            if s > best_ls {
                best_ls = s;
                ls_x = 0.5 * (x[i] + x[i + 1]);
                ls_y = 0.5 * (y[i] + y[i + 1]);
            }
        }
    }
    // Most negative slope on right flank
    let mut best_rs = 0.0_f64;
    let mut rs_x = x[apex];
    let mut rs_y = y[apex];
    for i in apex..n - 1 {
        let dx = x[i + 1] - x[i];
        if dx > 1e-12 {
            let s = (y[i + 1] - y[i]) / dx;
            if s < best_rs {
                best_rs = s;
                rs_x = 0.5 * (x[i] + x[i + 1]);
                rs_y = 0.5 * (y[i] + y[i + 1]);
            }
        }
    }

    if best_ls > 1e-12 && best_rs < -1e-12 {
        let x_left_base = ls_x - ls_y / best_ls;
        let x_right_base = rs_x - rs_y / best_rs;
        let wb = x_right_base - x_left_base;
        if wb.is_finite() && wb > fwhm * 0.8 && wb < fwhm * 5.0 {
            return wb;
        }
    }
    fwhm * 1.6986
}

fn find_crossing_left(x: &[f64], y: &[f64], apex: usize, level: f64) -> Option<f64> {
    for i in (1..=apex).rev() {
        if y[i - 1] <= level && y[i] >= level {
            let dy = y[i] - y[i - 1];
            if dy.abs() <= 1e-15 {
                return Some(x[i]);
            }
            let t = (level - y[i - 1]) / dy;
            return Some(x[i - 1] + t * (x[i] - x[i - 1]));
        }
    }
    None
}

fn find_crossing_right(x: &[f64], y: &[f64], apex: usize, level: f64) -> Option<f64> {
    for i in apex..x.len().saturating_sub(1) {
        if y[i] >= level && y[i + 1] <= level {
            let dy = y[i] - y[i + 1];
            if dy.abs() <= 1e-15 {
                return Some(x[i]);
            }
            let t = (y[i] - level) / dy;
            return Some(x[i] + t * (x[i + 1] - x[i]));
        }
    }
    None
}

fn linear_interp(x: &[f64], y: &[f64], target: f64) -> f64 {
    if target <= x[0] {
        return y[0];
    }
    let last = x.len() - 1;
    if target >= x[last] {
        return y[last];
    }
    let pos = x.partition_point(|&v| v < target);
    let i = pos.saturating_sub(1).min(last - 1);
    let dx = x[i + 1] - x[i];
    if dx.abs() <= 1e-15 {
        return y[i];
    }
    let frac = (target - x[i]) / dx;
    y[i] + frac * (y[i + 1] - y[i])
}

/// Small 4x4 Gaussian elimination with partial pivoting for LM step solve.
fn solve_4x4(mut a: [[f64; 4]; 4], mut b: [f64; 4]) -> Option<[f64; 4]> {
    for col in 0..4 {
        let mut pivot = col;
        let mut max_val = a[col][col].abs();
        for (r, row) in a.iter().enumerate().skip(col + 1) {
            if row[col].abs() > max_val {
                max_val = row[col].abs();
                pivot = r;
            }
        }
        if max_val < 1e-18 || !max_val.is_finite() {
            return None;
        }
        if pivot != col {
            a.swap(col, pivot);
            b.swap(col, pivot);
        }
        let diag = a[col][col];
        for r in (col + 1)..4 {
            let factor = a[r][col] / diag;
            a[r][col] = 0.0;
            for c in (col + 1)..4 {
                a[r][c] -= factor * a[col][c];
            }
            b[r] -= factor * b[col];
        }
    }
    let mut x = [0.0_f64; 4];
    for i in (0..4).rev() {
        let mut sum = b[i];
        for c in (i + 1)..4 {
            sum -= a[i][c] * x[c];
        }
        x[i] = sum / a[i][i];
        if !x[i].is_finite() {
            return None;
        }
    }
    Some(x)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn erfcx_accuracy_and_large_z_stability() {
        assert!((erfcx(0.0) - 1.0).abs() < 1e-14);
        // Reference: erfcx(1.0) = e * erfc(1) = 0.427583576155807
        assert!((erfcx(1.0) - 0.427583576155807).abs() < 1e-12);
        // Reference: erfcx(5.0) = 0.1107046377330687
        assert!((erfcx(5.0) - 0.1107046377330687).abs() < 1e-12);
        // Huge z never overflows or produces NaN!
        let big = erfcx(1e5);
        assert!(big.is_finite() && big > 0.0);
        let emg_huge_ratio = eval_emg(
            5.0,
            EmgParams {
                area: 10.0,
                mu: 5.0,
                sigma: 0.2,
                tau: 1e-5,
            },
        );
        assert!(emg_huge_ratio.is_finite() && emg_huge_ratio > 0.0);
    }
}
