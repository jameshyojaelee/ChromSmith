use chrom_model::{AxisUnit, ChromChannel, ChromRun};
use serde::{Deserialize, Serialize};

use crate::error::ChromDspError;
use crate::integration::{
    BaselineMethod, IntegratedPeak, MethodConvention, PeakDetectionConfig, SeparationMode,
    compute_baseline, detect_and_integrate_peaks, subtract_blank,
};

/// Result of racemate-verified Chiral HPLC `%ee` & enantiomeric ratio (`er`) analysis.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ChiralEeResult {
    pub major_retention_min: f64,
    pub minor_retention_min: f64,
    pub major_area: f64,
    pub minor_area: f64,
    /// Enantiomeric excess in percent (`0..=100%`).
    pub ee_percent: f64,
    /// Perpendicular-drop `%ee` comparison (highlighting bias on tailing riders).
    pub perp_drop_ee_percent: f64,
    /// Enantiomeric ratio major percentage (`50..=100%`).
    pub er_major_percent: f64,
    /// Enantiomeric ratio minor percentage (`0..=50%`).
    pub er_minor_percent: f64,
    /// Resolution `Rs` between the two enantiomer peaks under `convention`.
    pub resolution_rs: f64,
    pub separation_mode_used: SeparationMode,
    pub rider_skim_applied: bool,
    /// Racemate reference `%ee` if paired racemate trace was provided.
    pub racemate_ee_percent: Option<f64>,
    pub racemate_resolution_rs: Option<f64>,
    /// True ONLY when a paired racemate is verified (`|racemate_ee| <= 2.0%`) AND `Rs >= 1.5`.
    pub certified: bool,
    pub convention: MethodConvention,
    pub convention_badge: String,
    pub sample_peaks: Vec<IntegratedPeak>,
    pub warnings: Vec<String>,
}

/// Configuration for multi-run biologics SEC stress-overlay integration.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SecOverlayConfig {
    /// Locked HMW (High-Molecular-Weight aggregate) integration window `[start, end]`.
    pub hmw_window: (f64, f64),
    /// Locked Monomer integration window `[start, end]`.
    pub monomer_window: (f64, f64),
    /// Locked LMW (Low-Molecular-Weight clip/fragment) integration window `[start, end]`.
    pub lmw_window: (f64, f64),
    /// Optional excipient zone `[start, end]` (e.g. histidine/polysorbate) masked out of baseline & area.
    pub excipient_mask_window: Option<(f64, f64)>,
    /// Alert threshold for `Total Area Recovery (% vs. T0)` (default `90.0%`).
    pub recovery_alert_threshold_pct: f64,
}

impl Default for SecOverlayConfig {
    fn default() -> Self {
        Self {
            hmw_window: (5.5, 7.3),
            monomer_window: (7.3, 9.2),
            lmw_window: (9.2, 11.2),
            excipient_mask_window: Some((11.2, 14.0)),
            recovery_alert_threshold_pct: 90.0,
        }
    }
}

/// Per-run quantified SEC metrics in a stress-study overlay.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SecRunMetrics {
    pub run_id: String,
    pub title: String,
    pub timepoint_label: String,
    pub biological_replicate_id: Option<String>,
    pub technical_injection_id: Option<String>,
    pub hmw_area: f64,
    pub monomer_area: f64,
    pub lmw_area: f64,
    pub total_area: f64,
    pub hmw_percent: f64,
    pub monomer_percent: f64,
    pub lmw_percent: f64,
    /// `100.0 * total_area / t0_total_area` — catches insoluble column-frit precipitation!
    pub total_area_recovery_pct: f64,
    /// True whenever `total_area_recovery_pct < recovery_alert_threshold_pct` (default `< 90%`).
    pub insoluble_frit_loss_flag: bool,
    pub retention_shift_min: f64,
}

/// Multi-run biologics SEC stress-overlay analysis result.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SecStressOverlayResult {
    pub t0_run_id: String,
    pub t0_total_area: f64,
    pub blank_subtracted: bool,
    pub excipient_zone_masked: bool,
    pub runs: Vec<SecRunMetrics>,
    pub warnings: Vec<String>,
}

fn axis_in_minutes(ch: &ChromChannel) -> Vec<f64> {
    match ch.x_unit {
        AxisUnit::Seconds => ch.x.iter().map(|&s| s / 60.0).collect(),
        AxisUnit::Minutes | AxisUnit::Milliliters | AxisUnit::ColumnVolumes => ch.x.clone(),
    }
}

fn axis_units_compatible(a: AxisUnit, b: AxisUnit) -> bool {
    a == b
        || matches!(
            (a, b),
            (AxisUnit::Minutes, AxisUnit::Seconds) | (AxisUnit::Seconds, AxisUnit::Minutes)
        )
}

/// Analyze chiral enantiomeric excess (`%ee`), enantiomeric ratio (`er`), and resolution (`Rs`)
/// with automatic Exponential Tangent Skim on tailing riders and racemate certification guardrails.
///
/// Guardrails:
/// - `certified = true` requires a paired `racemate_run`, `|racemate_ee| <= 2.0%`,
///   sample peaks matched to both racemate enantiomer RTs within tolerance, and `Rs >= 1.5`.
/// - Emits explicit warnings when racemate is missing, racemate asymmetry exceeds `2.0%` (`49:51`),
///   sample peak RTs fail to match the paired racemate, or chromatographic resolution falls below `1.5`.
pub fn analyze_chiral_ee(
    sample_run: &ChromRun,
    racemate_run: Option<&ChromRun>,
    convention: MethodConvention,
    auto_tangent_skim: bool,
) -> Result<ChiralEeResult, ChromDspError> {
    let sample_ch = sample_run
        .primary_signal_channel()
        .ok_or_else(|| ChromDspError::MissingChannel("chiral sample signal".into()))?;
    let sx = axis_in_minutes(sample_ch);
    let sy_raw = sample_ch.y_in_au();
    let base = compute_baseline(&sy_raw, BaselineMethod::default(), None)?;
    let sy_net: Vec<f64> = sy_raw.iter().zip(base.iter()).map(|(&y, &b)| (y - b).max(0.0)).collect();

    let max_sig = sy_net.iter().copied().fold(0.0_f64, f64::max);
    let det_cfg = PeakDetectionConfig {
        min_height: (max_sig * 0.004).max(1e-5),
        min_prominence: (max_sig * 0.002).max(1e-5),
        min_width_pts: 3,
        auto_tangent_skim,
        convention,
    };

    let summary = detect_and_integrate_peaks(&sx, &sy_net, &det_cfg)?;
    if summary.peaks.len() < 2 {
        return Err(ChromDspError::InsufficientPoints(format!(
            "chiral %ee requires 2 resolved or partially resolved enantiomer peaks, found {}",
            summary.peaks.len()
        )));
    }

    let mut warnings = summary.warnings.clone();
    let mut racemate_ee_percent = None;
    let mut racemate_resolution_rs = None;
    let mut racemate_ok = false;
    let mut racemate_rts: Option<(f64, f64)> = None;

    if let Some(rac_run) = racemate_run {
        let rac_ch = rac_run
            .primary_signal_channel()
            .ok_or_else(|| ChromDspError::MissingChannel("racemate signal".into()))?;
        if !axis_units_compatible(sample_ch.x_unit, rac_ch.x_unit) {
            return Err(ChromDspError::InvalidInput(format!(
                "chiral sample axis unit ({:?}) incompatible with racemate axis unit ({:?})",
                sample_ch.x_unit, rac_ch.x_unit
            )));
        }
        let rx = axis_in_minutes(rac_ch);
        let ry_raw = rac_ch.y_in_au();
        let rbase = compute_baseline(&ry_raw, BaselineMethod::default(), None)?;
        let ry_net: Vec<f64> = ry_raw
            .iter()
            .zip(rbase.iter())
            .map(|(&y, &b)| (y - b).max(0.0))
            .collect();
        let rmax = ry_net.iter().copied().fold(0.0_f64, f64::max);
        let rac_cfg = PeakDetectionConfig {
            min_height: (rmax * 0.05).max(1e-5),
            min_prominence: (rmax * 0.02).max(1e-5),
            min_width_pts: 3,
            auto_tangent_skim: false,
            convention,
        };
        let rac_sum = detect_and_integrate_peaks(&rx, &ry_net, &rac_cfg)?;
        if rac_sum.peaks.len() < 2 {
            warnings.push(
                "Paired racemate reference did not resolve 2 enantiomer peaks; certification denied."
                    .into(),
            );
        } else {
            let mut rr: Vec<&IntegratedPeak> = rac_sum.peaks.iter().collect();
            rr.sort_by(|a, b| b.area.total_cmp(&a.area));
            let (rp1, rp2) = if rr[0].retention_x <= rr[1].retention_x {
                (rr[0], rr[1])
            } else {
                (rr[1], rr[0])
            };
            racemate_rts = Some((rp1.retention_x, rp2.retention_x));
            let rtot = rp1.area + rp2.area;
            let r_ee = if rtot > 1e-15 {
                100.0 * (rp1.area - rp2.area).abs() / rtot
            } else {
                100.0
            };
            let r_rs = match convention {
                MethodConvention::Usp621Harmonized | MethodConvention::FoleyDorseyEmg => {
                    1.18 * (rp2.retention_x - rp1.retention_x).abs()
                        / (rp1.width_half_height + rp2.width_half_height).max(1e-12)
                }
                MethodConvention::UspLegacyTangent => {
                    2.0 * (rp2.retention_x - rp1.retention_x).abs()
                        / (rp1.width_tangent_base + rp2.width_tangent_base).max(1e-12)
                }
            };
            racemate_ee_percent = Some(r_ee);
            racemate_resolution_rs = Some(r_rs);

            if r_ee > 2.0 {
                warnings.push(format!(
                    "Racemate asymmetry QC failure: paired racemate shows {r_ee:.2}% ee (> 2.0% / 49:51 tolerance); inspect detector linearity or co-eluting impurity."
                ));
            } else {
                racemate_ok = true;
            }
        }
    } else {
        warnings.push(
            "Unverified chiral %ee: no paired racemate reference trace supplied (certified = false)."
                .into(),
        );
    }

    // Select the enantiomer peak pair: when a paired racemate is supplied, match sample peaks
    // to the two racemate enantiomer RTs within max(0.25 min, 5% of RT); refuse certification
    // with an explicit warning if sample peaks do not match racemate RTs.
    let (p1, p2) = if let Some((rt_r1, rt_r2)) = racemate_rts {
        let tol1 = (0.25_f64).max(0.05 * rt_r1.abs());
        let tol2 = (0.25_f64).max(0.05 * rt_r2.abs());
        let match1 = summary
            .peaks
            .iter()
            .enumerate()
            .filter(|(_, pk)| (pk.retention_x - rt_r1).abs() <= tol1)
            .min_by(|(_, a), (_, b)| {
                (a.retention_x - rt_r1)
                    .abs()
                    .total_cmp(&(b.retention_x - rt_r1).abs())
            });
        let match2 = summary
            .peaks
            .iter()
            .enumerate()
            .filter(|(idx, pk)| {
                Some(*idx) != match1.map(|(i, _)| i) && (pk.retention_x - rt_r2).abs() <= tol2
            })
            .min_by(|(_, a), (_, b)| {
                (a.retention_x - rt_r2)
                    .abs()
                    .total_cmp(&(b.retention_x - rt_r2).abs())
            });

        if let (Some((_, m1)), Some((_, m2))) = (match1, match2) {
            if m1.retention_x <= m2.retention_x {
                (m1, m2)
            } else {
                (m2, m1)
            }
        } else {
            racemate_ok = false;
            warnings.push(format!(
                "Racemate RT mismatch: sample peaks do not match paired racemate enantiomer RTs ({rt_r1:.2} min, {rt_r2:.2} min within +/-max(0.25 min, 5%)); certification denied."
            ));
            let mut ranked: Vec<&IntegratedPeak> = summary.peaks.iter().collect();
            ranked.sort_by(|a, b| b.area.total_cmp(&a.area));
            if ranked[0].retention_x <= ranked[1].retention_x {
                (ranked[0], ranked[1])
            } else {
                (ranked[1], ranked[0])
            }
        }
    } else {
        let mut ranked: Vec<&IntegratedPeak> = summary.peaks.iter().collect();
        ranked.sort_by(|a, b| b.area.total_cmp(&a.area));
        if ranked[0].retention_x <= ranked[1].retention_x {
            (ranked[0], ranked[1])
        } else {
            (ranked[1], ranked[0])
        }
    };

    let (major, minor) = if p1.area >= p2.area { (p1, p2) } else { (p2, p1) };
    let total = major.area + minor.area;
    if total <= 1e-15 {
        return Err(ChromDspError::InvalidInput("zero total enantiomer peak area".into()));
    }

    let ee_percent = 100.0 * (major.area - minor.area) / total;
    let er_major_percent = 100.0 * major.area / total;
    let er_minor_percent = 100.0 * minor.area / total;

    // Also compute perpendicular-drop %ee for honest diagnostic comparison
    let perp_cfg = PeakDetectionConfig {
        auto_tangent_skim: false,
        ..det_cfg
    };
    let perp_summary = detect_and_integrate_peaks(&sx, &sy_net, &perp_cfg)?;
    let perp_drop_ee_percent = if perp_summary.peaks.len() >= 2 {
        let mut pr: Vec<&IntegratedPeak> = perp_summary.peaks.iter().collect();
        pr.sort_by(|a, b| b.area.total_cmp(&a.area));
        let pt = pr[0].area + pr[1].area;
        if pt > 1e-15 {
            100.0 * (pr[0].area - pr[1].area).abs() / pt
        } else {
            ee_percent
        }
    } else {
        ee_percent
    };

    let resolution_rs = match convention {
        MethodConvention::Usp621Harmonized | MethodConvention::FoleyDorseyEmg => {
            let denom = p1.width_half_height + p2.width_half_height;
            if denom > 1e-12 {
                1.18 * (p2.retention_x - p1.retention_x).abs() / denom
            } else {
                0.0
            }
        }
        MethodConvention::UspLegacyTangent => {
            let denom = p1.width_tangent_base + p2.width_tangent_base;
            if denom > 1e-12 {
                2.0 * (p2.retention_x - p1.retention_x).abs() / denom
            } else {
                0.0
            }
        }
    };

    let rider_skim_applied = major.separation_mode == SeparationMode::ExponentialTangentSkim
        || minor.separation_mode == SeparationMode::ExponentialTangentSkim;
    let separation_mode_used = if rider_skim_applied {
        SeparationMode::ExponentialTangentSkim
    } else if major.separation_mode == SeparationMode::PerpendicularDrop
        || minor.separation_mode == SeparationMode::PerpendicularDrop
    {
        SeparationMode::PerpendicularDrop
    } else {
        SeparationMode::BaselineResolved
    };

    if resolution_rs < 1.5 {
        warnings.push(format!(
            "Insufficient chiral resolution: Rs = {resolution_rs:.2} (< 1.5 pharmacopeia baseline-separation threshold)."
        ));
    }

    let certified = racemate_ok && resolution_rs >= 1.5;

    Ok(ChiralEeResult {
        major_retention_min: major.retention_x,
        minor_retention_min: minor.retention_x,
        major_area: major.area,
        minor_area: minor.area,
        ee_percent,
        perp_drop_ee_percent,
        er_major_percent,
        er_minor_percent,
        resolution_rs,
        separation_mode_used,
        rider_skim_applied,
        racemate_ee_percent,
        racemate_resolution_rs,
        certified,
        convention,
        convention_badge: convention.badge().to_string(),
        sample_peaks: summary.peaks,
        warnings,
    })
}

/// Analyze a multi-run biologics SEC stress overlay with formulation blank subtraction,
/// excipient-zone masking, locked `% HMW / % Monomer / % LMW` windows, and
/// `Total Area Recovery (% vs. T0)` insoluble column-frit precipitation detection.
pub fn analyze_sec_stress_overlay(
    runs: &[ChromRun],
    blank_run: Option<&ChromRun>,
    config: &SecOverlayConfig,
) -> Result<SecStressOverlayResult, ChromDspError> {
    if runs.is_empty() {
        return Err(ChromDspError::InsufficientPoints(
            "SEC stress overlay requires at least 1 run (T0 reference)".into(),
        ));
    }

    let blank_xy = if let Some(br) = blank_run {
        let ch = br
            .primary_signal_channel()
            .ok_or_else(|| ChromDspError::MissingChannel("SEC formulation blank".into()))?;
        Some((ch.x_unit, axis_in_minutes(ch), ch.y_in_au()))
    } else {
        None
    };

    let mut per_run = Vec::with_capacity(runs.len());
    let mut warnings = Vec::new();
    let mut t0_total_area = 0.0_f64;
    let mut t0_monomer_apex = 0.0_f64;

    for (idx, run) in runs.iter().enumerate() {
        let ch = run
            .primary_signal_channel()
            .ok_or_else(|| ChromDspError::MissingChannel(format!("SEC signal in '{}'", run.id)))?;
        let x = axis_in_minutes(ch);
        let y_raw = ch.y_in_au();

        // Optional formulation blank subtraction (with strict axis-unit compatibility check)
        let y_sub = if let Some((b_unit, ref bx, ref by)) = blank_xy {
            if !axis_units_compatible(ch.x_unit, b_unit) {
                return Err(ChromDspError::InvalidInput(format!(
                    "SEC sample '{}' axis unit ({:?}) incompatible with blank axis unit ({:?})",
                    run.id, ch.x_unit, b_unit
                )));
            }
            subtract_blank(&x, &y_raw, bx, by)?
        } else {
            y_raw
        };

        // Mask histidine/polysorbate excipient zone during baseline fitting
        let mask: Option<Vec<bool>> = config.excipient_mask_window.map(|(ms, me)| {
            x.iter().map(|&xv| xv >= ms && xv <= me).collect()
        });
        let base = compute_baseline(
            &y_sub,
            BaselineMethod::ArPls {
                lambda: 1e6,
                max_iter: 30,
                tol: 1e-4,
            },
            mask.as_deref(),
        )?;
        let y_net: Vec<f64> = y_sub
            .iter()
            .zip(base.iter())
            .enumerate()
            .map(|(i, (&yv, &bv))| {
                if mask.as_ref().is_some_and(|m| m[i]) {
                    0.0
                } else {
                    (yv - bv).max(0.0)
                }
            })
            .collect();

        // Find monomer apex inside locked monomer window to report retention drift
        let mono_apex =
            find_apex_in_window(&x, &y_net, config.monomer_window.0, config.monomer_window.1);
        if idx == 0 {
            t0_monomer_apex = mono_apex;
        }
        let retention_shift_min = mono_apex - t0_monomer_apex;

        let hmw_area = integrate_window(&x, &y_net, config.hmw_window.0, config.hmw_window.1);
        let monomer_area =
            integrate_window(&x, &y_net, config.monomer_window.0, config.monomer_window.1);
        let lmw_area = integrate_window(&x, &y_net, config.lmw_window.0, config.lmw_window.1);
        let total_area = hmw_area + monomer_area + lmw_area;

        if idx == 0 {
            if total_area <= 1e-12 {
                return Err(ChromDspError::InvalidInput(
                    "T0 reference SEC run has zero total integrated protein area".into(),
                ));
            }
            t0_total_area = total_area;
        }

        let (hmw_pct, mono_pct, lmw_pct) = if total_area > 1e-12 {
            (
                100.0 * hmw_area / total_area,
                100.0 * monomer_area / total_area,
                100.0 * lmw_area / total_area,
            )
        } else {
            (0.0, 0.0, 0.0)
        };

        let recovery_pct = 100.0 * total_area / t0_total_area;
        let frit_loss = recovery_pct < config.recovery_alert_threshold_pct;
        if frit_loss {
            warnings.push(format!(
                "Insoluble column-frit precipitation alert in '{}' ({}): Total Area Recovery = {:.1}% vs. T0 (< {:.1}% threshold); relative % HMW underestimates true aggregation loss!",
                run.id,
                run.sample
                    .timepoint_label
                    .as_deref()
                    .unwrap_or(&run.title),
                recovery_pct,
                config.recovery_alert_threshold_pct
            ));
        }

        per_run.push(SecRunMetrics {
            run_id: run.id.clone(),
            title: run.title.clone(),
            timepoint_label: run
                .sample
                .timepoint_label
                .clone()
                .unwrap_or_else(|| format!("Run {}", idx + 1)),
            biological_replicate_id: run.sample.biological_replicate_id.clone(),
            technical_injection_id: run.sample.technical_injection_id.clone(),
            hmw_area,
            monomer_area,
            lmw_area,
            total_area,
            hmw_percent: hmw_pct,
            monomer_percent: mono_pct,
            lmw_percent: lmw_pct,
            total_area_recovery_pct: recovery_pct,
            insoluble_frit_loss_flag: frit_loss,
            retention_shift_min,
        });
    }

    Ok(SecStressOverlayResult {
        t0_run_id: runs[0].id.clone(),
        t0_total_area,
        blank_subtracted: blank_run.is_some(),
        excipient_zone_masked: config.excipient_mask_window.is_some(),
        runs: per_run,
        warnings,
    })
}

fn find_apex_in_window(x: &[f64], y: &[f64], start: f64, end: f64) -> f64 {
    let mut best_x = 0.5 * (start + end);
    let mut best_y = f64::NEG_INFINITY;
    for (&xv, &yv) in x.iter().zip(y.iter()) {
        if xv >= start && xv <= end && yv > best_y {
            best_y = yv;
            best_x = xv;
        }
    }
    best_x
}

fn integrate_window(x: &[f64], y: &[f64], start: f64, end: f64) -> f64 {
    if x.len() < 2 || end <= start {
        return 0.0;
    }
    let interp = |target: f64| -> f64 {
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
            y[i]
        } else {
            y[i] + ((target - x[i]) / dx) * (y[i + 1] - y[i])
        }
    };

    let mut xs = vec![start];
    let mut ys = vec![interp(start).max(0.0)];
    for (&xv, &yv) in x.iter().zip(y.iter()) {
        if xv > start && xv < end {
            xs.push(xv);
            ys.push(yv.max(0.0));
        }
    }
    xs.push(end);
    ys.push(interp(end).max(0.0));

    let mut area = 0.0;
    for i in 1..xs.len() {
        area += 0.5 * (ys[i - 1] + ys[i]) * (xs[i] - xs[i - 1]);
    }
    area
}
