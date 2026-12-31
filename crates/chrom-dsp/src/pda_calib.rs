use chrom_model::PdaMatrixData;
use serde::{Deserialize, Serialize};

use crate::error::ChromDspError;

/// Honest metric label for 3D PDA homogeneity analysis.
pub const PDA_HOMOGENEITY_LABEL: &str = "PDA Spectral Homogeneity (Chromophore Similarity)";

/// Permanent scientific caveat attached to every PDA spectral homogeneity result.
pub const PDA_PERMANENT_CAVEAT: &str = "Permanent caveat: PDA chromophore similarity cannot distinguish co-eluting isomers or impurities that share an identical UV-Vis chromophore.";

/// Result of 3D PDA spectral homogeneity analysis across a chromatographic peak window.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PdaHomogeneityResult {
    pub label: String,
    pub window_start_min: f64,
    pub window_end_min: f64,
    pub apex_time_min: f64,
    pub max_absorbance_au: f64,
    /// True whenever `max_absorbance_au > 1.2 AU` (Beer-Lambert saturation / nonlinearity zone).
    pub saturation_guard_triggered: bool,
    /// Minimum cosine similarity across slices above 10% apex height (`-1..=1`).
    pub min_similarity: f64,
    /// Mean cosine similarity across peak slices (`-1..=1`).
    pub mean_similarity: f64,
    /// Maximum spectral angle in degrees (`0..=180`) for signed baseline-subtracted spectra.
    pub max_spectral_angle_deg: f64,
    /// True when `min_similarity >= 0.995` and saturation guard is not triggered.
    pub homogeneous_pass: bool,
    /// True when spectral divergence indicates a co-eluting distinct chromophore.
    pub coeluting_impurity_suspected: bool,
    pub permanent_caveat: String,
    pub warnings: Vec<String>,
}

/// Calibration regression weighting scheme.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum CalibrationWeighting {
    /// Ordinary Least Squares (`w = 1`).
    Ols,
    /// Weighted Least Squares (`w = 1 / x`).
    InvX,
    /// Weighted Least Squares (`w = 1 / x^2`) — preferred for heteroscedastic bioanalytical ranges.
    InvX2,
}

/// One calibration standard level.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CalibrationLevel {
    pub concentration: f64,
    pub analyte_area: f64,
    /// Optional internal standard (ISTD) peak area; when provided, response is `analyte_area / istd_area`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub istd_area: Option<f64>,
}

/// Back-calculated accuracy residual for a single calibration level.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CalibrationPointResidual {
    pub nominal_concentration: f64,
    pub response: f64,
    pub back_calculated_concentration: f64,
    pub relative_error_percent: f64,
}

/// Fitted WLS/OLS calibration curve with ICH Q2(R2) LOD & LOQ.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CalibrationResult {
    pub weighting: CalibrationWeighting,
    pub uses_istd_ratio: bool,
    pub slope: f64,
    pub intercept: f64,
    pub r_squared_weighted: f64,
    /// ICH Q2(R2) WLS y-intercept standard error used for LOD/LOQ:
    /// $s_{b_0} = \hat{\sigma}_0 \sqrt{\frac{1}{\sum w_i} + \frac{\bar{x}_w^2}{S_{xx,w}}}$,
    /// where $\hat{\sigma}_0 = \sqrt{\frac{\sum w_i (y_i - \hat{y}_i)^2}{n - 2}}$.
    /// Strictly invariant to weight scaling and immune to high-concentration leverage inflation.
    pub residual_sigma: f64,
    /// ICH Q2(R2) Limit of Detection: `3.3 * s_b0 / slope`.
    pub lod: f64,
    /// ICH Q2(R2) Limit of Quantitation: `10.0 * s_b0 / slope`.
    pub loq: f64,
    pub max_abs_relative_error_pct: f64,
    pub lowest_level_abs_relative_error_pct: f64,
    pub point_residuals: Vec<CalibrationPointResidual>,
}

impl CalibrationResult {
    /// Predict unknown sample concentration from analyte area and optional ISTD area.
    pub fn predict_concentration(
        &self,
        analyte_area: f64,
        istd_area: Option<f64>,
    ) -> Result<f64, ChromDspError> {
        if !analyte_area.is_finite() {
            return Err(ChromDspError::NonFiniteValue("analyte_area".into()));
        }
        let resp = if self.uses_istd_ratio {
            let istd = istd_area
                .filter(|&v| v.is_finite() && v > 0.0)
                .ok_or_else(|| {
                    ChromDspError::InvalidInput(
                        "calibration uses ISTD ratio but valid positive istd_area was not provided"
                            .into(),
                    )
                })?;
            analyte_area / istd
        } else {
            analyte_area
        };
        if self.slope.abs() <= 1e-15 {
            return Err(ChromDspError::InvalidInput(
                "calibration slope is near zero".into(),
            ));
        }
        Ok((resp - self.intercept) / self.slope)
    }
}

/// Evaluate 3D PDA spectral homogeneity across `[window_start_min, window_end_min]`
/// with automatic `> 1.2 AU` Beer–Lambert linearity/saturation guard and permanent co-eluting
/// isomer caveat.
pub fn analyze_pda_homogeneity(
    pda: &PdaMatrixData,
    window_start_min: f64,
    window_end_min: f64,
) -> Result<PdaHomogeneityResult, ChromDspError> {
    if pda.retention_times_min.len() < 3 || pda.wavelengths_nm.len() < 3 {
        return Err(ChromDspError::InsufficientPoints(
            "PDA homogeneity requires >= 3 time points and >= 3 wavelengths".into(),
        ));
    }
    if pda.absorbance_au.len() != pda.retention_times_min.len() {
        return Err(ChromDspError::InvalidInput(
            "PDA absorbance matrix row count does not match retention_times_min".into(),
        ));
    }

    // Validate all axes, row lengths, and values are finite up front (prevents ragged-row panics)
    let n_wl = pda.wavelengths_nm.len();
    for (i, &t) in pda.retention_times_min.iter().enumerate() {
        if !t.is_finite() {
            return Err(ChromDspError::NonFiniteValue(format!(
                "pda.retention_times_min[{i}]"
            )));
        }
    }
    for (w, &wl) in pda.wavelengths_nm.iter().enumerate() {
        if !wl.is_finite() {
            return Err(ChromDspError::NonFiniteValue(format!(
                "pda.wavelengths_nm[{w}]"
            )));
        }
    }
    for (r, row) in pda.absorbance_au.iter().enumerate() {
        if row.len() != n_wl {
            return Err(ChromDspError::InvalidInput(format!(
                "PDA absorbance row {r} length ({}) != wavelengths length ({n_wl})",
                row.len()
            )));
        }
        for (c, &val) in row.iter().enumerate() {
            if !val.is_finite() {
                return Err(ChromDspError::NonFiniteValue(format!(
                    "pda.absorbance_au[{r}][{c}]"
                )));
            }
        }
    }

    // Collect indices inside window
    let indices: Vec<usize> = pda
        .retention_times_min
        .iter()
        .enumerate()
        .filter_map(|(i, &t)| {
            if t >= window_start_min && t <= window_end_min {
                Some(i)
            } else {
                None
            }
        })
        .collect();
    if indices.len() < 3 {
        return Err(ChromDspError::InsufficientPoints(
            "fewer than 3 PDA scans fall inside the requested peak window".into(),
        ));
    }

    // Linearly interpolate baseline spectrum between window endpoints [i_first, i_last]
    // at each scan's retention time t_i (prevents false heterogeneity under LC gradient drift).
    let i_first = indices[0];
    let i_last = *indices.last().unwrap();
    let t_first = pda.retention_times_min[i_first];
    let t_last = pda.retention_times_min[i_last];
    let t_span = t_last - t_first;

    let baseline_at = |i: usize, w: usize| -> f64 {
        let alpha = if t_span.abs() > 1e-12 {
            ((pda.retention_times_min[i] - t_first) / t_span).clamp(0.0, 1.0)
        } else {
            0.5
        };
        (1.0 - alpha) * pda.absorbance_au[i_first][w] + alpha * pda.absorbance_au[i_last][w]
    };

    // Locate apex scan (maximum net spectral norm) and peak max raw absorbance AU
    let mut apex_i = indices[0];
    let mut apex_norm = 0.0_f64;
    let mut max_abs_au = f64::NEG_INFINITY;

    for &i in &indices {
        let mut sq = 0.0_f64;
        for (w, &raw) in pda.absorbance_au[i].iter().enumerate().take(n_wl) {
            if raw > max_abs_au {
                max_abs_au = raw;
            }
            let net = raw - baseline_at(i, w);
            sq += net * net;
        }
        let norm = sq.sqrt();
        if norm > apex_norm {
            apex_norm = norm;
            apex_i = i;
        }
    }

    if apex_norm <= 1e-12 {
        return Err(ChromDspError::InvalidInput(
            "PDA peak window has negligible signal above baseline".into(),
        ));
    }

    let apex_spec: Vec<f64> = (0..n_wl)
        .map(|w| pda.absorbance_au[apex_i][w] - baseline_at(apex_i, w))
        .collect();

    // Compare every scan above 10% of apex norm against the apex spectrum (unbiased signed residuals)
    let mut sims = Vec::new();
    for &i in &indices {
        let mut dot = 0.0_f64;
        let mut sq = 0.0_f64;
        for w in 0..n_wl {
            let v = pda.absorbance_au[i][w] - baseline_at(i, w);
            dot += v * apex_spec[w];
            sq += v * v;
        }
        let norm = sq.sqrt();
        if norm >= 0.10 * apex_norm {
            let cos_sim = (dot / (norm * apex_norm)).clamp(-1.0, 1.0);
            sims.push(cos_sim);
        }
    }

    let min_similarity = sims.iter().copied().fold(1.0_f64, f64::min);
    let mean_similarity = if sims.is_empty() {
        1.0
    } else {
        sims.iter().sum::<f64>() / sims.len() as f64
    };
    let max_spectral_angle_deg = min_similarity.clamp(-1.0, 1.0).acos().to_degrees();

    let mut warnings = Vec::new();
    let (max_abs_au_reported, saturation_guard_triggered) =
        if let Some(scale) = pda.absorbance_scale_to_au() {
            let scaled = max_abs_au * scale;
            let sat = scaled > 1.2;
            if sat {
                warnings.push(format!(
                    "Beer-Lambert saturation guard triggered: peak max absorbance = {scaled:.2} AU (> 1.2 AU nonlinear regime); spectral flattening can create false heterogeneity or mask co-elution. Dilute and re-inject."
                ));
            }
            (scaled, sat)
        } else {
            warnings.push(format!(
                "Note: PDA intensity is reported in '{}' rather than absorbance units (AU); Beer-Lambert > 1.2 AU optical saturation guard does not apply to raw detector counts.",
                pda.intensity_unit
            ));
            (max_abs_au, false)
        };

    let coeluting_impurity_suspected = min_similarity < 0.995;
    let homogeneous_pass = !saturation_guard_triggered && !coeluting_impurity_suspected;

    if coeluting_impurity_suspected {
        warnings.push(format!(
            "Co-eluting chromophore suspected: minimum spectral similarity = {min_similarity:.4} (max spectral angle = {max_spectral_angle_deg:.2} deg)."
        ));
    }

    Ok(PdaHomogeneityResult {
        label: PDA_HOMOGENEITY_LABEL.to_string(),
        window_start_min,
        window_end_min,
        apex_time_min: pda.retention_times_min[apex_i],
        max_absorbance_au: max_abs_au_reported,
        saturation_guard_triggered,
        min_similarity,
        mean_similarity,
        max_spectral_angle_deg,
        homogeneous_pass,
        coeluting_impurity_suspected,
        permanent_caveat: PDA_PERMANENT_CAVEAT.to_string(),
        warnings,
    })
}

/// Fit an OLS, `1/x`, or `1/x^2` Weighted Least Squares calibration curve with optional
/// internal standard (ISTD) response normalization and ICH Q2(R2) `LOD` (`3.3 σ/S`) &
/// `LOQ` (`10 σ/S`).
pub fn fit_calibration_curve(
    levels: &[CalibrationLevel],
    weighting: CalibrationWeighting,
) -> Result<CalibrationResult, ChromDspError> {
    if levels.len() < 3 {
        return Err(ChromDspError::InsufficientPoints(
            "calibration curve requires at least 3 standard levels".into(),
        ));
    }

    let uses_istd = levels.iter().any(|l| l.istd_area.is_some());
    let mut xs = Vec::with_capacity(levels.len());
    let mut ys = Vec::with_capacity(levels.len());
    let mut ws = Vec::with_capacity(levels.len());

    for (i, lvl) in levels.iter().enumerate() {
        if !lvl.concentration.is_finite() || lvl.concentration <= 0.0 {
            return Err(ChromDspError::InvalidInput(format!(
                "calibration level {i} concentration must be positive and finite"
            )));
        }
        if !lvl.analyte_area.is_finite() {
            return Err(ChromDspError::NonFiniteValue(format!(
                "level[{i}].analyte_area"
            )));
        }
        let resp = if uses_istd {
            let istd = lvl
                .istd_area
                .filter(|&v| v.is_finite() && v > 0.0)
                .ok_or_else(|| {
                    ChromDspError::InvalidInput(format!(
                        "level {i} missing positive istd_area when ISTD mode is active"
                    ))
                })?;
            lvl.analyte_area / istd
        } else {
            lvl.analyte_area
        };
        let w = match weighting {
            CalibrationWeighting::Ols => 1.0,
            CalibrationWeighting::InvX => 1.0 / lvl.concentration,
            CalibrationWeighting::InvX2 => 1.0 / (lvl.concentration * lvl.concentration),
        };
        xs.push(lvl.concentration);
        ys.push(resp);
        ws.push(w);
    }

    let sum_w: f64 = ws.iter().sum();
    let mean_xw = ws
        .iter()
        .zip(xs.iter())
        .map(|(&w, &x)| w * x)
        .sum::<f64>()
        / sum_w;
    let mean_yw = ws
        .iter()
        .zip(ys.iter())
        .map(|(&w, &y)| w * y)
        .sum::<f64>()
        / sum_w;

    let mut sxx_w = 0.0;
    let mut sxy_w = 0.0;
    let mut syy_w = 0.0;
    for i in 0..xs.len() {
        let dx = xs[i] - mean_xw;
        let dy = ys[i] - mean_yw;
        sxx_w += ws[i] * dx * dx;
        sxy_w += ws[i] * dx * dy;
        syy_w += ws[i] * dy * dy;
    }
    if sxx_w <= 1e-18 {
        return Err(ChromDspError::InvalidInput(
            "calibration standards have zero concentration spread".into(),
        ));
    }

    let slope = sxy_w / sxx_w;
    if slope <= 0.0 || !slope.is_finite() {
        return Err(ChromDspError::InvalidInput(format!(
            "non-positive calibration slope ({slope})"
        )));
    }
    let intercept = mean_yw - slope * mean_xw;

    let lowest_conc = xs.iter().copied().fold(f64::INFINITY, f64::min);
    let mut ss_res_w = 0.0;
    let mut residuals = Vec::with_capacity(xs.len());
    let mut max_abs_rel_err = 0.0_f64;
    let mut lowest_err = 0.0_f64;

    for i in 0..xs.len() {
        let pred_y = intercept + slope * xs[i];
        let res = ys[i] - pred_y;
        ss_res_w += ws[i] * res * res;

        let back_conc = (ys[i] - intercept) / slope;
        let rel_err_pct = 100.0 * (back_conc - xs[i]) / xs[i];
        let abs_err = rel_err_pct.abs();
        if abs_err > max_abs_rel_err {
            max_abs_rel_err = abs_err;
        }
        // Check ALL replicates at the lowest nominal concentration
        if (xs[i] - lowest_conc).abs() <= 1e-12 * lowest_conc.max(1.0) && abs_err > lowest_err {
            lowest_err = abs_err;
        }
        residuals.push(CalibrationPointResidual {
            nominal_concentration: xs[i],
            response: ys[i],
            back_calculated_concentration: back_conc,
            relative_error_percent: rel_err_pct,
        });
    }

    let r_squared_weighted = if syy_w > 1e-18 {
        (1.0 - ss_res_w / syy_w).clamp(0.0, 1.0)
    } else {
        1.0
    };

    // ICH Q2(R2) WLS y-intercept standard error:
    //   s_{b0} = sigma_0 * sqrt(1 / sum(w_i) + mean_xw^2 / S_xx,w)
    // where sigma_0 = sqrt(SS_res,w / (n - 2)) is the unit-weight residual SE.
    // This is exact for OLS and WLS, scale-invariant in weights, and guarantees
    // adding high-concentration standards never artificially inflates LOD/LOQ.
    let dof = (xs.len() - 2) as f64;
    let sigma0_sq = ss_res_w / dof;
    let var_b0 = sigma0_sq * (1.0 / sum_w + (mean_xw * mean_xw) / sxx_w);
    let sigma = var_b0.max(0.0).sqrt();
    let lod = 3.3 * sigma / slope;
    let loq = 10.0 * sigma / slope;

    Ok(CalibrationResult {
        weighting,
        uses_istd_ratio: uses_istd,
        slope,
        intercept,
        r_squared_weighted,
        residual_sigma: sigma,
        lod,
        loq,
        max_abs_relative_error_pct: max_abs_rel_err,
        lowest_level_abs_relative_error_pct: lowest_err,
        point_residuals: residuals,
    })
}
