use chrom_model::{AxisUnit, ChromChannel, ChromRun, ColumnMetadata};
use serde::{Deserialize, Serialize};

use crate::error::ChromDspError;

/// Mandatory honest label returned on every SEC molecular-weight estimate.
pub const SEC_MW_LABEL: &str = "Apparent Globular MW (SEC-UV, Stokes-equivalent)";

/// Known buffer components that strongly absorb at 260/280 nm and confound A260/A280 purity ratios.
const BUFFER_INTERFERENTS: &[(&str, &str)] = &[
    (
        "imidazole",
        "Imidazole absorbs below 280 nm and elevates baseline/A260 if oxidized or concentrated.",
    ),
    (
        "dtt",
        "Oxidized DTT absorbs strongly around 260-283 nm and can distort A260/A280 ratios.",
    ),
    (
        "triton",
        "Triton X-100 contains an aromatic ring with strong UV absorbance at 275-280 nm.",
    ),
    (
        "nucleotide",
        "Free nucleotides strongly elevate A260/A280 independently of protein nucleic-acid contamination.",
    ),
    (
        "atp",
        "Free ATP absorbs strongly at 259 nm and confounds A260/A280 nucleic-acid assessment.",
    ),
    (
        "gtp",
        "Free GTP absorbs strongly at 253-260 nm and confounds A260/A280 nucleic-acid assessment.",
    ),
    (
        "ntp",
        "Free NTPs absorb strongly near 260 nm and confound A260/A280 nucleic-acid assessment.",
    ),
    (
        "dntp",
        "Free dNTPs absorb strongly near 260 nm and confound A260/A280 nucleic-acid assessment.",
    ),
];

/// Fraction window aligned onto the injection-zeroed UV volume axis after accounting
/// for the UV-to-fraction-collector tubing delay volume (`delay_ml`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ShiftedFraction {
    pub id: String,
    pub label: String,
    /// Original collector tube start volume relative to injection (mL).
    pub collector_start_ml: f64,
    /// Original collector tube end volume relative to injection (mL).
    pub collector_end_ml: f64,
    /// Corresponding UV detector elution volume start (`collector_start_ml - delay_ml`).
    pub uv_window_start_ml: f64,
    /// Corresponding UV detector elution volume end (`collector_end_ml - delay_ml`).
    pub uv_window_end_ml: f64,
    pub tube_index: usize,
}

/// Injection-zeroed volume axis view with delay-compensated fraction boundaries.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PurificationAxisView {
    pub injection_time_min: f64,
    pub delay_volume_ml: f64,
    /// Injection-zeroed volume coordinates (mL) for the primary UV channel.
    pub uv_volumes_ml: Vec<f64>,
    pub fractions: Vec<ShiftedFraction>,
}

/// Beer-Lambert pooled protein mass and concentration result.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PoolYieldResult {
    pub pooled_fraction_ids: Vec<String>,
    pub uv_window_start_ml: f64,
    pub uv_window_end_ml: f64,
    pub pool_volume_ml: f64,
    pub integrated_au_ml: f64,
    pub protein_mass_mg: f64,
    pub mean_concentration_mg_ml: f64,
    pub flow_cell_pathlength_mm: f64,
    pub extinction_coeff_m_inv_cm_inv: f64,
    pub molecular_weight_da: f64,
    pub warnings: Vec<String>,
}

/// Baseline-subtracted `A260/A280` nucleic-acid contamination assessment.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct A260A280Result {
    pub window_start_ml: f64,
    pub window_end_ml: f64,
    pub uv260_net_au_ml: f64,
    pub uv280_net_au_ml: f64,
    pub uv260_baseline_au: f64,
    pub uv280_baseline_au: f64,
    pub ratio: f64,
    pub nucleic_acid_contamination_flag: bool,
    pub interference_warnings: Vec<String>,
}

/// Calibration point for globular SEC molecular-weight estimation.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SecStandardPoint {
    pub name: String,
    pub elution_volume_ml: f64,
    pub molecular_weight_kda: f64,
}

/// Physical SEC elution regime enforced to prevent out-of-range extrapolation.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum SecRegime {
    CalibratedGlobular,
    VoidExcludedAggregate,
    DelayedElutionMatrixInteraction,
}

/// Apparent globular molecular-weight estimate from SEC `K_av` calibration.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SecMwEstimate {
    /// Always `Apparent Globular MW (SEC-UV, Stokes-equivalent)`.
    pub label: String,
    pub kav: f64,
    pub regime: SecRegime,
    /// `None` when clamped to `VoidExcludedAggregate` or `DelayedElutionMatrixInteraction`.
    pub apparent_mw_kda: Option<f64>,
    pub calibration_r_squared: f64,
    pub slope: f64,
    pub intercept: f64,
    pub warnings: Vec<String>,
}

/// Map a channel's x-axis to injection-zeroed elution volume (mL) using the run's
/// dynamic `TimeVolumeMap`.
pub fn channel_volumes_ml(run: &ChromRun, ch: &ChromChannel) -> Result<Vec<f64>, ChromDspError> {
    let inj_t = run
        .injection_time_min()
        .unwrap_or(run.time_volume_map.injection_time_min);
    let tv_map = if (run.time_volume_map.injection_time_min - inj_t).abs() > 1e-12 {
        run.time_volume_map.with_injection_zero(inj_t)?
    } else {
        run.time_volume_map.clone()
    };

    let mut vols = Vec::with_capacity(ch.x.len());
    match ch.x_unit {
        AxisUnit::Minutes => {
            for &t in &ch.x {
                vols.push(tv_map.time_to_volume_ml(t)?);
            }
        }
        AxisUnit::Seconds => {
            for &s in &ch.x {
                vols.push(tv_map.time_to_volume_ml(s / 60.0)?);
            }
        }
        AxisUnit::Milliliters => {
            // If channel is already in mL, shift by pre_injection_volume if injection event specifies volume
            let v_offset = run
                .events
                .iter()
                .find_map(|e| {
                    if e.kind == chrom_model::RunEventKind::Injection {
                        e.volume_ml
                    } else {
                        None
                    }
                })
                .unwrap_or(0.0);
            for &v in &ch.x {
                vols.push(v - v_offset);
            }
        }
        AxisUnit::ColumnVolumes => {
            let cv = run
                .column
                .column_volume_ml
                .filter(|&v| v.is_finite() && v > 0.0)
                .ok_or(ChromDspError::MissingColumnVolume)?;
            for &c in &ch.x {
                vols.push(c * cv);
            }
        }
    }
    Ok(vols)
}

/// Zero elution volume at the `Injection` marker and shift fraction tube intervals by the
/// interactive UV-to-fraction tubing delay volume (`delay_ml`).
///
/// Physics convention: fluid passes the UV flow cell *first*, then travels through
/// tubing of volume `delay_ml` before dripping into the fraction collector tube.
/// Therefore, a fraction tube collected over `[V_a, V_b]` on the collector volume axis
/// contains analyte that passed the UV detector during `[V_a - delay_ml, V_b - delay_ml]`.
pub fn apply_injection_zero_and_delay(
    run: &ChromRun,
    delay_ml: f64,
) -> Result<PurificationAxisView, ChromDspError> {
    if !delay_ml.is_finite() || delay_ml < 0.0 {
        return Err(ChromDspError::InvalidInput(format!(
            "delay_ml must be finite and >= 0, got {delay_ml}"
        )));
    }
    let primary = run
        .primary_signal_channel()
        .ok_or_else(|| ChromDspError::MissingChannel("primary UV signal".into()))?;
    let uv_volumes_ml = channel_volumes_ml(run, primary)?;
    let inj_t = run
        .injection_time_min()
        .unwrap_or(run.time_volume_map.injection_time_min);
    let tv_map = if (run.time_volume_map.injection_time_min - inj_t).abs() > 1e-12 {
        Some(run.time_volume_map.with_injection_zero(inj_t)?)
    } else {
        None
    };
    let map_ref = tv_map.as_ref().unwrap_or(&run.time_volume_map);

    let fractions = run
        .fractions
        .iter()
        .map(|f| {
            // If start_time_min/end_time_min are recorded, compute exact dynamic-flow volume!
            let c_start = if let Some(t) = f.start_time_min {
                map_ref.time_to_volume_ml(t).unwrap_or(f.start_volume_ml)
            } else {
                f.start_volume_ml
            };
            let c_end = if let Some(t) = f.end_time_min {
                map_ref.time_to_volume_ml(t).unwrap_or(f.end_volume_ml)
            } else {
                f.end_volume_ml
            };
            ShiftedFraction {
                id: f.id.clone(),
                label: f.label.clone(),
                collector_start_ml: c_start,
                collector_end_ml: c_end,
                uv_window_start_ml: c_start - delay_ml,
                uv_window_end_ml: c_end - delay_ml,
                tube_index: f.tube_index,
            }
        })
        .collect();

    Ok(PurificationAxisView {
        injection_time_min: inj_t,
        delay_volume_ml: delay_ml,
        uv_volumes_ml,
        fractions,
    })
}

/// Normalize elution volumes (mL) to Column Volumes (`CV`).
///
/// **Hard-refuses** with `ChromDspError::MissingColumnVolume` whenever
/// `column.column_volume_ml` is `None`, non-finite, or `<= 0.0`.
pub fn normalize_to_cv(
    volumes_ml: &[f64],
    column: &ColumnMetadata,
) -> Result<Vec<f64>, ChromDspError> {
    let cv = column
        .column_volume_ml
        .filter(|&v| v.is_finite() && v > 0.0)
        .ok_or(ChromDspError::MissingColumnVolume)?;
    let mut out = Vec::with_capacity(volumes_ml.len());
    for &v in volumes_ml {
        if !v.is_finite() {
            return Err(ChromDspError::NonFiniteValue("volume_ml".into()));
        }
        out.push(v / cv);
    }
    Ok(out)
}

/// Integrate baseline-subtracted `UV 280` across selected pooled fractions using the
/// Beer–Lambert law:
///
/// $$m_{\text{mg}} = \frac{MW_{\text{Da}}}{\varepsilon_{280} \cdot (\ell_{\text{mm}}/10)} \int_{V_1}^{V_2} A_{280,\text{net}}(V)\,dV$$
///
/// **Hard-refuses** unless `flow_cell_pathlength_mm`, `extinction_coeff_m_inv_cm_inv`,
/// and `molecular_weight_da` are all explicitly confirmed and positive.
pub fn compute_pool_yield(
    run: &ChromRun,
    pooled_fraction_ids: &[String],
    delay_ml: f64,
    baseline_au: Option<&[f64]>,
) -> Result<PoolYieldResult, ChromDspError> {
    let pathlength_mm = run
        .column
        .flow_cell_pathlength_mm
        .filter(|&v| v.is_finite() && v > 0.0)
        .ok_or(ChromDspError::UnconfirmedFlowCellPathlength)?;
    let eps = run
        .column
        .extinction_coeff_m_inv_cm_inv
        .filter(|&v| v.is_finite() && v > 0.0)
        .ok_or(ChromDspError::MissingExtinctionCoeff)?;
    let mw_da = run
        .column
        .molecular_weight_da
        .filter(|&v| v.is_finite() && v > 0.0)
        .ok_or(ChromDspError::MissingMolecularWeight)?;

    if pooled_fraction_ids.is_empty() {
        return Err(ChromDspError::InvalidInput(
            "pooled_fraction_ids cannot be empty".into(),
        ));
    }

    let uv280 = run
        .uv_channel(280.0, 2.0)
        .ok_or_else(|| ChromDspError::MissingChannel("UV 280 nm".into()))?;
    let axis_view = apply_injection_zero_and_delay(run, delay_ml)?;
    let vols = channel_volumes_ml(run, uv280)?;
    let y_au = uv280.y_in_au();

    if let Some(base) = baseline_au
        && base.len() != y_au.len() {
            return Err(ChromDspError::InvalidInput(format!(
                "baseline_au length ({}) != UV 280 length ({})",
                base.len(),
                y_au.len()
            )));
        }

    let selected: Vec<&ShiftedFraction> = axis_view
        .fractions
        .iter()
        .filter(|f| {
            pooled_fraction_ids
                .iter()
                .any(|id| id == &f.id || id == &f.label)
        })
        .collect();
    if selected.is_empty() {
        return Err(ChromDspError::InvalidInput(
            "none of the requested pooled_fraction_ids exist in run".into(),
        ));
    }

    let uv_start = selected
        .iter()
        .map(|f| f.uv_window_start_ml)
        .fold(f64::INFINITY, f64::min);
    let uv_end = selected
        .iter()
        .map(|f| f.uv_window_end_ml)
        .fold(f64::NEG_INFINITY, f64::max);

    let mut pool_volume_ml = 0.0_f64;
    let mut integrated_au_ml = 0.0_f64;
    let mut max_au = 0.0_f64;

    // Estimate local buffer baseline anchored across the full pool endpoints [uv_start, uv_end]
    // so every fraction uses the single continuous pool baseline (no per-fraction sawtooth reset!).
    let auto_base = if baseline_au.is_none() {
        let (b0, b1) = estimate_local_linear_baseline(&vols, &y_au, uv_start, uv_end);
        Some(LinearBaselineSpan {
            x0: uv_start,
            x1: uv_end,
            y0: b0,
            y1: b1,
        })
    } else {
        None
    };

    for frac in &selected {
        let fv = (frac.collector_end_ml - frac.collector_start_ml).max(0.0);
        pool_volume_ml += fv;

        let (area, peak_max) = integrate_window_trapezoid(
            &vols,
            &y_au,
            baseline_au,
            auto_base,
            frac.uv_window_start_ml,
            frac.uv_window_end_ml,
        );
        integrated_au_ml += area;
        max_au = max_au.max(peak_max);
    }

    if pool_volume_ml <= 0.0 {
        return Err(ChromDspError::InvalidInput(
            "selected pooled fractions have zero total volume".into(),
        ));
    }

    let pathlength_cm = pathlength_mm / 10.0;
    let protein_mass_mg = (mw_da / (eps * pathlength_cm)) * integrated_au_ml;
    let mean_concentration_mg_ml = protein_mass_mg / pool_volume_ml;

    let mut warnings = Vec::new();
    if max_au > 1.2 {
        warnings.push(format!(
            "Peak UV 280 absorbance ({max_au:.2} AU) exceeds 1.2 AU Beer-Lambert linear regime; yield may be underestimated due to detector saturation."
        ));
    }
    if ![2.0, 5.0, 10.0]
        .iter()
        .any(|&std_mm| (pathlength_mm - std_mm).abs() < 1e-6)
    {
        warnings.push(format!(
            "Custom confirmed flow-cell pathlength ({pathlength_mm:.2} mm) used for Beer-Lambert integration."
        ));
    }

    Ok(PoolYieldResult {
        pooled_fraction_ids: selected.iter().map(|f| f.id.clone()).collect(),
        uv_window_start_ml: uv_start,
        uv_window_end_ml: uv_end,
        pool_volume_ml,
        integrated_au_ml,
        protein_mass_mg,
        mean_concentration_mg_ml,
        flow_cell_pathlength_mm: pathlength_mm,
        extinction_coeff_m_inv_cm_inv: eps,
        molecular_weight_da: mw_da,
        warnings,
    })
}

/// Compute local-baseline-subtracted `A260/A280` ratio across a volume window
/// `[window_start_ml, window_end_ml]` (on collector axis, automatically shifted by `delay_ml`
/// onto UV coordinates).
///
/// Subtracts local buffer baseline on BOTH `UV 260` and `UV 280` before computing the ratio,
/// flags nucleic-acid contamination when `ratio > 0.70`, and emits explicit interference
/// warnings for imidazole, DTT, Triton X-100, and free nucleotides.
pub fn compute_a260_a280_ratio(
    run: &ChromRun,
    window_start_ml: f64,
    window_end_ml: f64,
    delay_ml: f64,
) -> Result<A260A280Result, ChromDspError> {
    if window_end_ml <= window_start_ml {
        return Err(ChromDspError::InvalidInput(
            "window_end_ml must be strictly greater than window_start_ml".into(),
        ));
    }
    let uv280 = run
        .uv_channel(280.0, 2.0)
        .ok_or_else(|| ChromDspError::MissingChannel("UV 280 nm".into()))?;
    let uv260 = run
        .uv_channel(260.0, 2.0)
        .ok_or_else(|| ChromDspError::MissingChannel("UV 260 nm".into()))?;

    let v280 = channel_volumes_ml(run, uv280)?;
    let y280 = uv280.y_in_au();
    let v260 = channel_volumes_ml(run, uv260)?;
    let y260 = uv260.y_in_au();

    let uv_start = window_start_ml - delay_ml;
    let uv_end = window_end_ml - delay_ml;

    let base280 = estimate_local_linear_baseline(&v280, &y280, uv_start, uv_end);
    let base260 = estimate_local_linear_baseline(&v260, &y260, uv_start, uv_end);

    let span280 = LinearBaselineSpan {
        x0: uv_start,
        x1: uv_end,
        y0: base280.0,
        y1: base280.1,
    };
    let span260 = LinearBaselineSpan {
        x0: uv_start,
        x1: uv_end,
        y0: base260.0,
        y1: base260.1,
    };
    let (net280, _) =
        integrate_window_trapezoid(&v280, &y280, None, Some(span280), uv_start, uv_end);
    let (net260, _) =
        integrate_window_trapezoid(&v260, &y260, None, Some(span260), uv_start, uv_end);

    if net280 <= 1e-12 {
        return Err(ChromDspError::InvalidInput(
            "net baseline-subtracted UV 280 area is <= 0; cannot compute A260/A280 ratio".into(),
        ));
    }

    let ratio = net260 / net280;
    let nucleic_acid_contamination_flag = ratio > 0.70;

    let mut interference_warnings = Vec::new();
    for comp in &run.sample.buffer_components {
        let lower = comp.to_ascii_lowercase();
        for &(kw, msg) in BUFFER_INTERFERENTS {
            if lower.contains(kw) {
                let note = format!("Buffer interferent detected ({comp}): {msg}");
                if !interference_warnings.contains(&note) {
                    interference_warnings.push(note);
                }
            }
        }
    }
    if nucleic_acid_contamination_flag {
        interference_warnings.push(format!(
            "Nucleic-acid contamination flag: baseline-subtracted A260/A280 = {ratio:.2} (> 0.70 threshold)."
        ));
    }

    Ok(A260A280Result {
        window_start_ml: uv_start,
        window_end_ml: uv_end,
        uv260_net_au_ml: net260,
        uv280_net_au_ml: net280,
        uv260_baseline_au: 0.5 * (base260.0 + base260.1),
        uv280_baseline_au: 0.5 * (base280.0 + base280.1),
        ratio,
        nucleic_acid_contamination_flag,
        interference_warnings,
    })
}

/// Estimate apparent globular molecular weight from SEC elution volume via
/// $K_{av} = (V_e - V_0)/(V_t - V_0)$ regressed against log-linear globular standards.
///
/// - Always labels output `"Apparent Globular MW (SEC-UV, Stokes-equivalent)"`.
/// - Hard-clamps $K_{av} \le 0.02$ as `SecRegime::VoidExcludedAggregate` (`apparent_mw_kda = None`).
/// - Hard-clamps $K_{av} > 1.02$ as `SecRegime::DelayedElutionMatrixInteraction` (`apparent_mw_kda = None`).
pub fn estimate_apparent_sec_mw(
    elution_volume_ml: f64,
    void_volume_ml: f64,
    total_included_volume_ml: f64,
    standards: &[SecStandardPoint],
) -> Result<SecMwEstimate, ChromDspError> {
    if !elution_volume_ml.is_finite()
        || !void_volume_ml.is_finite()
        || !total_included_volume_ml.is_finite()
    {
        return Err(ChromDspError::NonFiniteValue("SEC volume".into()));
    }
    if void_volume_ml <= 0.0 || total_included_volume_ml <= void_volume_ml {
        return Err(ChromDspError::InvalidInput(
            "require 0 < void_volume_ml < total_included_volume_ml".into(),
        ));
    }
    if standards.len() < 2 {
        return Err(ChromDspError::InsufficientPoints(
            "SEC calibration requires at least 2 globular standards".into(),
        ));
    }

    let denom = total_included_volume_ml - void_volume_ml;
    let mut xs = Vec::with_capacity(standards.len());
    let mut ys = Vec::with_capacity(standards.len());
    for st in standards {
        if !st.elution_volume_ml.is_finite()
            || !st.molecular_weight_kda.is_finite()
            || st.molecular_weight_kda <= 0.0
        {
            return Err(ChromDspError::InvalidInput(format!(
                "invalid SEC standard '{}'",
                st.name
            )));
        }
        let k = (st.elution_volume_ml - void_volume_ml) / denom;
        xs.push(k);
        ys.push(st.molecular_weight_kda.log10());
    }

    // OLS regression: log10(MW_kDa) = intercept + slope * K_av
    let n = xs.len() as f64;
    let mean_x = xs.iter().sum::<f64>() / n;
    let mean_y = ys.iter().sum::<f64>() / n;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mean_x;
        let dy = y - mean_y;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    if sxx <= 1e-15 {
        return Err(ChromDspError::InvalidInput(
            "SEC standards have identical elution volumes".into(),
        ));
    }
    let slope = sxy / sxx;
    if !slope.is_finite() || slope >= 0.0 {
        return Err(ChromDspError::InvalidInput(format!(
            "SEC calibration slope must be strictly negative (larger globular MW elutes earlier); got {slope:.4}"
        )));
    }
    let intercept = mean_y - slope * mean_x;
    let ss_res: f64 = xs
        .iter()
        .zip(ys.iter())
        .map(|(&x, &y)| {
            let pred = intercept + slope * x;
            (y - pred).powi(2)
        })
        .sum();
    let r2 = if syy > 1e-15 {
        (1.0 - ss_res / syy).clamp(0.0, 1.0)
    } else {
        1.0
    };

    let kav = (elution_volume_ml - void_volume_ml) / denom;
    let mut warnings = Vec::new();

    if kav <= 0.02 {
        warnings.push(format!(
            "Peak elutes in column void volume (K_av = {kav:.3} <= 0.02); clamped as VoidExcludedAggregate without extrapolating MW."
        ));
        return Ok(SecMwEstimate {
            label: SEC_MW_LABEL.to_string(),
            kav,
            regime: SecRegime::VoidExcludedAggregate,
            apparent_mw_kda: None,
            calibration_r_squared: r2,
            slope,
            intercept,
            warnings,
        });
    }

    if kav > 1.02 {
        warnings.push(format!(
            "Peak elutes beyond total included volume (K_av = {kav:.3} > 1.02); clamped as DelayedElutionMatrixInteraction without extrapolating MW."
        ));
        return Ok(SecMwEstimate {
            label: SEC_MW_LABEL.to_string(),
            kav,
            regime: SecRegime::DelayedElutionMatrixInteraction,
            apparent_mw_kda: None,
            calibration_r_squared: r2,
            slope,
            intercept,
            warnings,
        });
    }

    let apparent_mw_kda = 10.0_f64.powf(intercept + slope * kav);

    Ok(SecMwEstimate {
        label: SEC_MW_LABEL.to_string(),
        kav,
        regime: SecRegime::CalibratedGlobular,
        apparent_mw_kda: Some(apparent_mw_kda),
        calibration_r_squared: r2,
        slope,
        intercept,
        warnings,
    })
}

#[derive(Debug, Clone, Copy)]
struct LinearBaselineSpan {
    x0: f64,
    x1: f64,
    y0: f64,
    y1: f64,
}

impl LinearBaselineSpan {
    fn eval(&self, x: f64) -> f64 {
        let span = self.x1 - self.x0;
        if span.abs() <= 1e-15 {
            return 0.5 * (self.y0 + self.y1);
        }
        let t = ((x - self.x0) / span).clamp(0.0, 1.0);
        self.y0 + t * (self.y1 - self.y0)
    }
}

/// Estimate linear local buffer baseline `(y_left, y_right)` across `[v_start, v_end]`
/// using the robust 10th-percentile of flanking baseline samples (avoids single-point min bias).
fn estimate_local_linear_baseline(x: &[f64], y: &[f64], v_start: f64, v_end: f64) -> (f64, f64) {
    let span = (v_end - v_start).max(0.5);
    let left_flank = sample_quantile_in_range(x, y, v_start - 0.5 * span, v_start, 0.10)
        .unwrap_or_else(|| interp_at(x, y, v_start));
    let right_flank = sample_quantile_in_range(x, y, v_end, v_end + 0.5 * span, 0.10)
        .unwrap_or_else(|| interp_at(x, y, v_end));
    (left_flank, right_flank)
}

fn sample_quantile_in_range(x: &[f64], y: &[f64], a: f64, b: f64, q: f64) -> Option<f64> {
    let mut vals: Vec<f64> = x
        .iter()
        .zip(y.iter())
        .filter_map(|(&xv, &yv)| (xv >= a && xv <= b && yv.is_finite()).then_some(yv))
        .collect();
    if vals.is_empty() {
        return None;
    }
    vals.sort_by(|u, v| u.total_cmp(v));
    let idx = (((vals.len() - 1) as f64) * q.clamp(0.0, 1.0)).round() as usize;
    Some(vals[idx.min(vals.len() - 1)])
}

fn interp_at(x: &[f64], y: &[f64], target: f64) -> f64 {
    if x.is_empty() {
        return 0.0;
    }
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

/// Integrate `max(0, y - baseline)` over `[win_start, win_end]` using exact linear-endpoint
/// trapezoid quadrature. Returns `(integrated_area, max_raw_y)`.
fn integrate_window_trapezoid(
    x: &[f64],
    y: &[f64],
    explicit_baseline: Option<&[f64]>,
    linear_baseline: Option<LinearBaselineSpan>,
    win_start: f64,
    win_end: f64,
) -> (f64, f64) {
    if x.len() < 2 || win_end <= win_start {
        return (0.0, 0.0);
    }

    let base_at = |xv: f64| -> f64 {
        if let Some(b) = explicit_baseline {
            interp_at(x, b, xv)
        } else if let Some(span) = linear_baseline {
            span.eval(xv)
        } else {
            0.0
        }
    };

    // Build clipped sample points [win_start, ...interior..., win_end]
    let mut xs = Vec::new();
    let mut ys = Vec::new();
    let mut max_raw = 0.0_f64;

    let y_s = interp_at(x, y, win_start);
    max_raw = max_raw.max(y_s);
    xs.push(win_start);
    ys.push((y_s - base_at(win_start)).max(0.0));

    for (&xv, &yv) in x.iter().zip(y.iter()) {
        if xv > win_start && xv < win_end {
            max_raw = max_raw.max(yv);
            xs.push(xv);
            ys.push((yv - base_at(xv)).max(0.0));
        }
    }

    let y_e = interp_at(x, y, win_end);
    max_raw = max_raw.max(y_e);
    xs.push(win_end);
    ys.push((y_e - base_at(win_end)).max(0.0));

    let mut area = 0.0_f64;
    for i in 1..xs.len() {
        area += 0.5 * (ys[i - 1] + ys[i]) * (xs[i] - xs[i - 1]);
    }
    (area, max_raw)
}
