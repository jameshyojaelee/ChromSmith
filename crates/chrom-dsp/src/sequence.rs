use std::collections::{BTreeMap, HashMap, HashSet};
use std::fmt::Write as _;

use chrom_model::{ChromRun, POSTURE_NOTICE, RunIntegrationOverrides};
use serde::{Deserialize, Serialize};

use crate::error::ChromDspError;
use crate::integration::{
    BaselineMethod, IntegratedPeak, MethodConvention, PeakDetectionConfig, compute_baseline,
    detect_and_integrate_peaks, integrate_with_manual_overrides, validate_baseline_method,
};
use crate::pda_calib::{
    CalibrationLevel, CalibrationResult, CalibrationWeighting, fit_calibration_curve,
};

/// Schema version tag for portable `.chrommethod.json` processing method templates.
pub const CHROM_METHOD_FORMAT_VERSION: &str = "chromsmith-method.v1";

fn default_method_version() -> String {
    CHROM_METHOD_FORMAT_VERSION.to_string()
}

fn default_convention() -> MethodConvention {
    MethodConvention::Usp621Harmonized
}

fn default_true() -> bool {
    true
}

fn default_one() -> f64 {
    1.0
}

fn default_weighting() -> CalibrationWeighting {
    CalibrationWeighting::InvX2
}

fn default_qc_acceptance_pct() -> f64 {
    15.0
}

fn default_lloq_acceptance_pct() -> f64 {
    20.0
}

fn default_carryover_pct() -> f64 {
    20.0
}

fn default_conc_unit() -> String {
    "ng/mL".to_string()
}

fn default_posture() -> String {
    POSTURE_NOTICE.to_string()
}

/// Target analyte or internal standard (ISTD) retention window specification inside a [`ProcessingMethod`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct TargetCompoundSpec {
    pub name: String,
    pub expected_rt_min: f64,
    pub rt_tolerance_min: f64,
    #[serde(default)]
    pub is_istd: bool,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub istd_name: Option<String>,
    #[serde(default = "default_conc_unit")]
    pub concentration_unit: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub channel_id: Option<String>,
}

/// Portable `.chrommethod.json` chromatographic processing method template.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ProcessingMethod {
    #[serde(default = "default_method_version")]
    pub format_version: String,
    pub name: String,
    #[serde(default)]
    pub description: String,
    #[serde(default)]
    pub baseline_method: BaselineMethod,
    #[serde(default = "default_convention")]
    pub convention: MethodConvention,
    #[serde(default = "default_true")]
    pub auto_tangent_skim: bool,
    #[serde(default = "default_weighting")]
    pub calibration_weighting: CalibrationWeighting,
    pub targets: Vec<TargetCompoundSpec>,
    #[serde(default = "default_qc_acceptance_pct")]
    pub qc_acceptance_pct: f64,
    #[serde(default = "default_lloq_acceptance_pct")]
    pub lloq_acceptance_pct: f64,
    #[serde(default = "default_carryover_pct")]
    pub max_carryover_pct_of_lloq: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub min_resolution_rs: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub max_tailing_5pct: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub min_plates_n: Option<f64>,
    #[serde(default = "default_posture")]
    pub posture_notice: String,
}

impl ProcessingMethod {
    /// Validate method schema version, target specs, ISTD references, and numerical bounds.
    pub fn validate(&self) -> Result<(), ChromDspError> {
        if self.format_version != CHROM_METHOD_FORMAT_VERSION {
            return Err(ChromDspError::InvalidInput(format!(
                "unsupported processing method format_version '{}', expected '{CHROM_METHOD_FORMAT_VERSION}'",
                self.format_version
            )));
        }
        if self.name.trim().is_empty() {
            return Err(ChromDspError::InvalidInput(
                "processing method name must not be empty".into(),
            ));
        }
        validate_baseline_method(self.baseline_method)?;
        if self.targets.is_empty() {
            return Err(ChromDspError::InvalidInput(
                "processing method must define at least one target compound".into(),
            ));
        }
        if !self.targets.iter().any(|t| !t.is_istd) {
            return Err(ChromDspError::InvalidInput(
                "processing method must define at least one non-ISTD analyte target".into(),
            ));
        }
        if self.targets.len() > 200 {
            return Err(ChromDspError::InvalidInput(format!(
                "processing method target count {} exceeds maximum 200",
                self.targets.len()
            )));
        }
        if !self.qc_acceptance_pct.is_finite() || self.qc_acceptance_pct <= 0.0 {
            return Err(ChromDspError::InvalidInput(
                "qc_acceptance_pct must be finite and > 0".into(),
            ));
        }
        if !self.lloq_acceptance_pct.is_finite() || self.lloq_acceptance_pct <= 0.0 {
            return Err(ChromDspError::InvalidInput(
                "lloq_acceptance_pct must be finite and > 0".into(),
            ));
        }
        if !self.max_carryover_pct_of_lloq.is_finite() || self.max_carryover_pct_of_lloq < 0.0 {
            return Err(ChromDspError::InvalidInput(
                "max_carryover_pct_of_lloq must be finite and >= 0".into(),
            ));
        }
        for (label, opt_v) in [
            ("min_resolution_rs", self.min_resolution_rs),
            ("max_tailing_5pct", self.max_tailing_5pct),
            ("min_plates_n", self.min_plates_n),
        ] {
            if let Some(v) = opt_v
                && (!v.is_finite() || v <= 0.0)
            {
                return Err(ChromDspError::InvalidInput(format!(
                    "{label} must be finite and > 0, got {v}"
                )));
            }
        }

        let mut seen = HashSet::new();
        let mut istd_names = HashSet::new();
        for t in &self.targets {
            let trimmed = t.name.trim();
            if trimmed.is_empty() {
                return Err(ChromDspError::InvalidInput(
                    "target compound name must not be empty".into(),
                ));
            }
            if !seen.insert(trimmed.to_string()) {
                return Err(ChromDspError::InvalidInput(format!(
                    "duplicate target compound name '{trimmed}'"
                )));
            }
            if !t.expected_rt_min.is_finite() || t.expected_rt_min < 0.0 {
                return Err(ChromDspError::InvalidInput(format!(
                    "target '{trimmed}' expected_rt_min must be finite and >= 0"
                )));
            }
            if !t.rt_tolerance_min.is_finite() || t.rt_tolerance_min <= 0.0 {
                return Err(ChromDspError::InvalidInput(format!(
                    "target '{trimmed}' rt_tolerance_min must be finite and > 0"
                )));
            }
            if t.is_istd {
                istd_names.insert(trimmed.to_string());
            }
        }
        for t in &self.targets {
            if let Some(ref istd) = t.istd_name {
                if t.is_istd {
                    return Err(ChromDspError::InvalidInput(format!(
                        "ISTD target '{}' cannot reference another ISTD",
                        t.name
                    )));
                }
                if !istd_names.contains(istd.trim()) {
                    return Err(ChromDspError::InvalidInput(format!(
                        "target '{}' references unknown or non-ISTD internal standard '{istd}'",
                        t.name
                    )));
                }
            }
        }
        Ok(())
    }

    /// Serialize this method template to pretty-printed `.chrommethod.json`.
    pub fn to_json(&self) -> Result<String, ChromDspError> {
        self.validate()?;
        serde_json::to_string_pretty(self)
            .map_err(|e| ChromDspError::InvalidInput(format!("serialize processing method: {e}")))
    }

    /// Parse and validate a `.chrommethod.json` method template.
    pub fn from_json(json: &str) -> Result<Self, ChromDspError> {
        let method: Self = serde_json::from_str(json)
            .map_err(|e| ChromDspError::InvalidInput(format!("parse processing method: {e}")))?;
        method.validate()?;
        Ok(method)
    }
}

/// Role of an injection in a multi-injection analytical sequence batch.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum InjectionRole {
    Blank,
    Calibrant,
    Qc,
    Unknown,
    SystemSuitability,
}

impl InjectionRole {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Blank => "blank",
            Self::Calibrant => "calibrant",
            Self::Qc => "qc",
            Self::Unknown => "unknown",
            Self::SystemSuitability => "system_suitability",
        }
    }
}

/// Input sequence table row mapping a loaded `ChromRun` to its analytical role, nominal
/// concentration, dilution factor, and replicate group label.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SequenceInjectionRow {
    pub run_id: String,
    pub sample_name: String,
    pub role: InjectionRole,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub group_label: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub nominal_conc: Option<f64>,
    #[serde(default, skip_serializing_if = "HashMap::is_empty")]
    pub nominal_conc_by_compound: HashMap<String, f64>,
    #[serde(default = "default_one")]
    pub dilution_factor: f64,
    #[serde(default)]
    pub is_lloq: bool,
    #[serde(default = "default_true")]
    pub enabled: bool,
}

impl SequenceInjectionRow {
    fn nominal_for(&self, compound: &str) -> Option<f64> {
        self.nominal_conc_by_compound
            .get(compound)
            .copied()
            .or(self.nominal_conc)
    }

    fn effective_group_label(&self) -> String {
        self.group_label
            .as_deref()
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(ToString::to_string)
            .unwrap_or_else(|| self.role.as_str().to_string())
    }
}

/// Per-compound analytical quantitation and system suitability measurement on one injection.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SequencePeakMeasurement {
    pub compound_name: String,
    pub found: bool,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub observed_rt_min: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub rt_shift_min: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub area: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub istd_area: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub response: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub raw_conc: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub dilution_corrected_conc: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub nominal_conc: Option<f64>,
    /// Back-calculated accuracy as `% of nominal` (`100 * measured / nominal`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub accuracy_pct: Option<f64>,
    /// Signed relative error as `%` (`100 * (measured - nominal) / nominal`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub relative_error_pct: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub plates_n: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tailing_5pct: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub resolution_rs: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub carryover_pct_of_lloq: Option<f64>,
    pub passed: bool,
    pub status_note: String,
}

/// Evaluated results for a single injection row in a sequence batch.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SequenceRowResult {
    pub run_id: String,
    pub sample_name: String,
    pub role: InjectionRole,
    pub group_label: String,
    pub dilution_factor: f64,
    pub is_lloq: bool,
    pub enabled: bool,
    pub manual_override_applied: bool,
    pub measurements: Vec<SequencePeakMeasurement>,
    pub row_passed: bool,
}

/// Fitted calibration curve and blank carryover summary for one target analyte in a sequence batch.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SequenceCompoundCalibration {
    pub compound_name: String,
    pub concentration_unit: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub istd_name: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub lloq_nominal: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub lloq_mean_area: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub max_blank_carryover_pct_of_lloq: Option<f64>,
    pub carryover_passed: bool,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub calibration: Option<CalibrationResult>,
    pub warnings: Vec<String>,
}

/// Per-group replicate precision and accuracy statistics (`Mean`, `SD`, `%RSD`, `N`, `Pass/Fail`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SequenceGroupSummary {
    pub group_label: String,
    pub compound_name: String,
    pub n: usize,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mean_conc: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub sd_conc: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub rsd_pct: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mean_accuracy_pct: Option<f64>,
    pub passed_count: usize,
    pub failed_count: usize,
    pub group_passed: bool,
}

/// Complete multi-injection sequence batch evaluation report.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SequenceBatchReport {
    pub method_name: String,
    pub convention: MethodConvention,
    pub convention_badge: String,
    pub posture_notice: String,
    pub calibrations: Vec<SequenceCompoundCalibration>,
    pub rows: Vec<SequenceRowResult>,
    pub group_summaries: Vec<SequenceGroupSummary>,
    pub overall_passed: bool,
    pub warnings: Vec<String>,
}

/// Evaluate a multi-injection sequence batch across `runs` using `method`, `rows`, and optional
/// per-run manual integration overrides.
pub fn evaluate_sequence_batch(
    runs: &[ChromRun],
    method: &ProcessingMethod,
    rows: &[SequenceInjectionRow],
    overrides_by_run: &HashMap<String, RunIntegrationOverrides>,
) -> Result<SequenceBatchReport, ChromDspError> {
    method.validate()?;
    if rows.is_empty() {
        return Err(ChromDspError::InvalidInput(
            "sequence batch requires at least one injection row".into(),
        ));
    }

    let run_map: HashMap<&str, &ChromRun> = runs.iter().map(|r| (r.id.as_str(), r)).collect();

    for (idx, row) in rows.iter().enumerate() {
        if !row.dilution_factor.is_finite() || row.dilution_factor <= 0.0 {
            return Err(ChromDspError::InvalidInput(format!(
                "sequence row {idx} ('{}') dilution_factor must be finite and > 0",
                row.run_id
            )));
        }
        if let Some(nc) = row.nominal_conc
            && (!nc.is_finite() || nc < 0.0)
        {
            return Err(ChromDspError::InvalidInput(format!(
                "sequence row {idx} ('{}') nominal_conc must be finite and >= 0",
                row.run_id
            )));
        }
        for (comp, &nc) in &row.nominal_conc_by_compound {
            if !nc.is_finite() || nc < 0.0 {
                return Err(ChromDspError::InvalidInput(format!(
                    "sequence row {idx} ('{}') nominal_conc_by_compound['{comp}'] must be finite and >= 0",
                    row.run_id
                )));
            }
        }
    }

    // 1. Integrate every enabled run (honoring overrides_by_run or run.integration_overrides).
    struct IntegratedRunCache {
        peaks_by_channel: HashMap<String, Vec<IntegratedPeak>>,
        primary_peaks: Vec<IntegratedPeak>,
        manual_applied: bool,
    }

    let mut run_integrations: HashMap<String, IntegratedRunCache> = HashMap::new();
    let mut global_warnings: Vec<String> = Vec::new();

    for row in rows {
        if !row.enabled || run_integrations.contains_key(&row.run_id) {
            continue;
        }
        let Some(&run) = run_map.get(row.run_id.as_str()) else {
            return Err(ChromDspError::InvalidInput(format!(
                "sequence row references missing run_id '{}'",
                row.run_id
            )));
        };
        let eff_override = overrides_by_run
            .get(&row.run_id)
            .or(run.integration_overrides.as_ref());

        let primary_ch = run.primary_signal_channel().ok_or_else(|| {
            ChromDspError::MissingChannel(format!("run '{}' has no signal channel", run.id))
        })?;
        let mut peaks_by_channel: HashMap<String, Vec<IntegratedPeak>> = HashMap::new();

        // Collect unique channel IDs needed by targets (plus primary channel)
        let mut needed_ids: Vec<String> = vec![primary_ch.id.clone()];
        for t in &method.targets {
            if let Some(ref cid) = t.channel_id
                && !needed_ids.contains(cid)
            {
                needed_ids.push(cid.clone());
            }
        }

        let mut manual_applied = false;
        for cid in needed_ids {
            let ch = run
                .channels
                .iter()
                .find(|c| c.id == cid)
                .unwrap_or(primary_ch);
            let y_au = ch.y_in_au();
            let base_method = match (method.baseline_method, eff_override.and_then(|o| o.baseline_lambda)) {
                (BaselineMethod::ArPls { max_iter, tol, .. }, Some(lam)) => BaselineMethod::ArPls {
                    lambda: lam,
                    max_iter,
                    tol,
                },
                (BaselineMethod::AsLs { p, max_iter, .. }, Some(lam)) => BaselineMethod::AsLs {
                    lambda: lam,
                    p,
                    max_iter,
                },
                (m, _) => m,
            };
            let auto_base = compute_baseline(&y_au, base_method, None)?;
            let y_net_est: Vec<f64> = y_au
                .iter()
                .zip(auto_base.iter())
                .map(|(&y, &b)| (y - b).max(0.0))
                .collect();
            let max_y = y_net_est.iter().copied().fold(0.0_f64, f64::max);
            let cfg = PeakDetectionConfig {
                min_height: (max_y * 0.004).max(1e-5),
                min_prominence: (max_y * 0.002).max(1e-5),
                min_width_pts: 3,
                auto_tangent_skim: method.auto_tangent_skim,
                convention: method.convention,
            };

            let summary = if let Some(ov) = eff_override
                && ov.channel_id.as_deref().is_none_or(|c| c == ch.id)
            {
                manual_applied = true;
                let (_, s) =
                    integrate_with_manual_overrides(&ch.x, &y_au, &auto_base, ov, &cfg)?;
                s
            } else {
                detect_and_integrate_peaks(&ch.x, &y_net_est, &cfg)?
            };
            peaks_by_channel.insert(ch.id.clone(), summary.peaks);
        }

        let primary_peaks = peaks_by_channel
            .get(&primary_ch.id)
            .cloned()
            .unwrap_or_default();

        run_integrations.insert(
            row.run_id.clone(),
            IntegratedRunCache {
                peaks_by_channel,
                primary_peaks,
                manual_applied,
            },
        );
    }

    // Helper: match target peak in `[expected_rt - tol, expected_rt + tol]`
    let match_peak = |row_id: &str, target: &TargetCompoundSpec| -> Option<IntegratedPeak> {
        let cache = run_integrations.get(row_id)?;
        let peaks = target
            .channel_id
            .as_deref()
            .and_then(|cid| cache.peaks_by_channel.get(cid))
            .unwrap_or(&cache.primary_peaks);
        let lo = target.expected_rt_min - target.rt_tolerance_min;
        let hi = target.expected_rt_min + target.rt_tolerance_min;
        peaks
            .iter()
            .filter(|p| p.retention_x >= lo && p.retention_x <= hi)
            .min_by(|a, b| {
                let da = (a.retention_x - target.expected_rt_min).abs();
                let db = (b.retention_x - target.expected_rt_min).abs();
                if (da - db).abs() <= 0.02 * target.rt_tolerance_min {
                    b.area.total_cmp(&a.area)
                } else {
                    da.total_cmp(&db)
                }
            })
            .cloned()
    };

    let target_by_name: HashMap<&str, &TargetCompoundSpec> = method
        .targets
        .iter()
        .map(|t| (t.name.as_str(), t))
        .collect();
    let analytes: Vec<&TargetCompoundSpec> =
        method.targets.iter().filter(|t| !t.is_istd).collect();

    // 2. Fit calibration curve and determine LLOQ nominal & LLOQ mean area for each analyte
    let mut cal_map: HashMap<String, SequenceCompoundCalibration> = HashMap::new();
    for target in &analytes {
        let istd_spec = target
            .istd_name
            .as_deref()
            .and_then(|n| target_by_name.get(n).copied());

        let mut levels: Vec<CalibrationLevel> = Vec::new();
        let mut cal_areas: Vec<(f64, bool, f64)> = Vec::new(); // (nominal, is_lloq_flag, area)
        let mut cal_warnings: Vec<String> = Vec::new();

        for row in rows {
            if !row.enabled || row.role != InjectionRole::Calibrant {
                continue;
            }
            let Some(nom) = row.nominal_for(&target.name).filter(|&v| v > 0.0) else {
                continue;
            };
            let Some(pk) = match_peak(&row.run_id, target) else {
                cal_warnings.push(format!(
                    "Calibrant '{}' missing peak for '{}' near {:.2} min",
                    row.sample_name, target.name, target.expected_rt_min
                ));
                continue;
            };
            let istd_area = if let Some(ispec) = istd_spec {
                match match_peak(&row.run_id, ispec) {
                    Some(ipk) if ipk.area > 0.0 => Some(ipk.area),
                    _ => {
                        cal_warnings.push(format!(
                            "Calibrant '{}' missing ISTD '{}' for '{}'",
                            row.sample_name, ispec.name, target.name
                        ));
                        continue;
                    }
                }
            } else {
                None
            };
            cal_areas.push((nom, row.is_lloq, pk.area));
            levels.push(CalibrationLevel {
                concentration: nom,
                analyte_area: pk.area,
                istd_area,
            });
        }

        let lloq_nominal = cal_areas
            .iter()
            .find(|(_, is_l, _)| *is_l)
            .map(|(n, _, _)| *n)
            .or_else(|| {
                cal_areas
                    .iter()
                    .map(|(n, _, _)| *n)
                    .fold(None, |acc: Option<f64>, v| {
                        Some(acc.map_or(v, |a| a.min(v)))
                    })
            });

        let lloq_mean_area = lloq_nominal.and_then(|lloq_nom| {
            let matching: Vec<f64> = cal_areas
                .iter()
                .filter(|(n, is_l, _)| {
                    *is_l || (*n - lloq_nom).abs() <= 1e-12 * lloq_nom.max(1.0)
                })
                .map(|(_, _, a)| *a)
                .collect();
            if matching.is_empty() {
                None
            } else {
                Some(matching.iter().sum::<f64>() / matching.len() as f64)
            }
        });

        let calibration = if levels.len() >= 3 {
            match fit_calibration_curve(&levels, method.calibration_weighting) {
                Ok(c) => Some(c),
                Err(e) => {
                    cal_warnings.push(format!(
                        "Calibration fit failed for '{}': {e}",
                        target.name
                    ));
                    None
                }
            }
        } else {
            cal_warnings.push(format!(
                "Fewer than 3 valid calibrants ({}) for '{}'; quantitation skipped.",
                levels.len(),
                target.name
            ));
            None
        };

        cal_map.insert(
            target.name.clone(),
            SequenceCompoundCalibration {
                compound_name: target.name.clone(),
                concentration_unit: target.concentration_unit.clone(),
                istd_name: target.istd_name.clone(),
                lloq_nominal,
                lloq_mean_area,
                max_blank_carryover_pct_of_lloq: None,
                carryover_passed: true,
                calibration,
                warnings: cal_warnings,
            },
        );
    }

    // 3. Evaluate every row
    let mut row_results: Vec<SequenceRowResult> = Vec::with_capacity(rows.len());

    for row in rows {
        let group_label = row.effective_group_label();
        if !row.enabled {
            row_results.push(SequenceRowResult {
                run_id: row.run_id.clone(),
                sample_name: row.sample_name.clone(),
                role: row.role,
                group_label,
                dilution_factor: row.dilution_factor,
                is_lloq: row.is_lloq,
                enabled: false,
                manual_override_applied: false,
                measurements: Vec::new(),
                row_passed: true,
            });
            continue;
        }

        let manual_override_applied = run_integrations
            .get(&row.run_id)
            .is_some_and(|c| c.manual_applied);
        let mut measurements = Vec::with_capacity(analytes.len());
        let mut row_passed = true;

        for target in &analytes {
            let cal_entry = cal_map.get_mut(&target.name).unwrap();
            let istd_spec = target
                .istd_name
                .as_deref()
                .and_then(|n| target_by_name.get(n).copied());
            let pk_opt = match_peak(&row.run_id, target);
            let istd_pk_opt = istd_spec.and_then(|is| match_peak(&row.run_id, is));
            let istd_area = istd_pk_opt.as_ref().map(|p| p.area);

            let (found, obs_rt, rt_shift, area, plates_n, tailing_5pct, resolution_rs) =
                if let Some(ref pk) = pk_opt {
                    (
                        true,
                        Some(pk.retention_x),
                        Some(pk.retention_x - target.expected_rt_min),
                        Some(pk.area),
                        Some(pk.theoretical_plates_n),
                        Some(pk.tailing_factor_5pct),
                        pk.resolution_vs_prev,
                    )
                } else {
                    (false, None, None, None, None, None, None)
                };

            let response = match (area, istd_area, istd_spec.is_some()) {
                (Some(a), Some(ia), true) if ia > 0.0 => Some(a / ia),
                (Some(a), _, false) => Some(a),
                _ => None,
            };

            let nominal_conc = row.nominal_for(&target.name);
            let mut raw_conc = None;
            let mut dilution_corrected_conc = None;
            let mut accuracy_pct = None;
            let mut relative_error_pct = None;
            let mut carryover_pct_of_lloq = None;
            let mut passed = true;
            let mut notes: Vec<String> = Vec::new();

            match row.role {
                InjectionRole::Blank => {
                    let blank_area = area.unwrap_or(0.0);
                    if let Some(lloq_a) = cal_entry.lloq_mean_area.filter(|&v| v > 1e-15) {
                        let co_pct = 100.0 * blank_area / lloq_a;
                        carryover_pct_of_lloq = Some(co_pct);
                        cal_entry.max_blank_carryover_pct_of_lloq = Some(
                            cal_entry
                                .max_blank_carryover_pct_of_lloq
                                .map_or(co_pct, |prev| prev.max(co_pct)),
                        );
                        if co_pct > method.max_carryover_pct_of_lloq {
                            passed = false;
                            cal_entry.carryover_passed = false;
                            notes.push(format!(
                                "Carryover {:.1}% of LLOQ exceeds {:.1}% limit",
                                co_pct, method.max_carryover_pct_of_lloq
                            ));
                        } else {
                            notes.push(format!("Blank carryover {:.1}% of LLOQ (PASS)", co_pct));
                        }
                    } else if blank_area == 0.0 {
                        carryover_pct_of_lloq = Some(0.0);
                        notes.push("Clean blank (no peak detected)".into());
                    } else {
                        notes.push(format!("Blank peak area {:.4} (LLOQ reference unavailable)", blank_area));
                    }
                }
                InjectionRole::Calibrant | InjectionRole::Qc => {
                    if let (Some(a), Some(cal)) = (area, cal_entry.calibration.as_ref()) {
                        match cal.predict_concentration(a, istd_area) {
                            Ok(rc) => {
                                let dc = rc * row.dilution_factor;
                                raw_conc = Some(rc);
                                dilution_corrected_conc = Some(dc);
                                if let Some(nom) = nominal_conc.filter(|&v| v > 0.0) {
                                    let acc = 100.0 * dc / nom;
                                    let rel_err = 100.0 * (dc - nom) / nom;
                                    accuracy_pct = Some(acc);
                                    relative_error_pct = Some(rel_err);
                                    let is_lloq_row = row.is_lloq
                                        || cal_entry.lloq_nominal.is_some_and(|ln| {
                                            (nom - ln).abs() <= 1e-12 * ln.max(1.0)
                                        });
                                    let limit = if is_lloq_row {
                                        method.lloq_acceptance_pct
                                    } else {
                                        method.qc_acceptance_pct
                                    };
                                    if rel_err.abs() > limit {
                                        passed = false;
                                        notes.push(format!(
                                            "Accuracy {acc:.1}% outside +/-{limit:.0}% window"
                                        ));
                                    } else {
                                        notes.push(format!("Accuracy {acc:.1}% (PASS)"));
                                    }
                                }
                            }
                            Err(e) => {
                                passed = false;
                                notes.push(format!("Back-calculation failed: {e}"));
                            }
                        }
                    } else {
                        passed = false;
                        notes.push(if !found {
                            "Target peak not found in RT window".into()
                        } else {
                            "Calibration curve unavailable".into()
                        });
                    }
                }
                InjectionRole::Unknown => {
                    if let (Some(a), Some(cal)) = (area, cal_entry.calibration.as_ref()) {
                        match cal.predict_concentration(a, istd_area) {
                            Ok(rc) => {
                                let dc = rc * row.dilution_factor;
                                raw_conc = Some(rc);
                                dilution_corrected_conc = Some(dc);
                                if (row.dilution_factor - 1.0).abs() > 1e-9 {
                                    notes.push(format!(
                                        "Quantified {:.3} {} ({}x dilution)",
                                        dc, target.concentration_unit, row.dilution_factor
                                    ));
                                } else {
                                    notes.push(format!(
                                        "Quantified {:.3} {}",
                                        dc, target.concentration_unit
                                    ));
                                }
                            }
                            Err(e) => {
                                passed = false;
                                notes.push(format!("Quantitation failed: {e}"));
                            }
                        }
                    } else {
                        passed = false;
                        notes.push(if !found {
                            "Target peak not found in RT window".into()
                        } else {
                            "Calibration curve unavailable".into()
                        });
                    }
                }
                InjectionRole::SystemSuitability => {
                    if !found {
                        passed = false;
                        notes.push("SST target peak not found".into());
                    } else {
                        notes.push("SST peak matched".into());
                    }
                }
            }

            // Optional system suitability checks on non-Blank rows
            if row.role != InjectionRole::Blank && found {
                if let (Some(min_n), Some(n_val)) = (method.min_plates_n, plates_n)
                    && n_val < min_n
                {
                    passed = false;
                    notes.push(format!("N={n_val:.0} < {min_n:.0}"));
                }
                if let (Some(max_t), Some(t_val)) = (method.max_tailing_5pct, tailing_5pct)
                    && t_val > max_t
                {
                    passed = false;
                    notes.push(format!("T@5%={t_val:.2} > {max_t:.2}"));
                }
                if let (Some(min_rs), Some(rs_val)) = (method.min_resolution_rs, resolution_rs)
                    && rs_val < min_rs
                {
                    passed = false;
                    notes.push(format!("Rs={rs_val:.2} < {min_rs:.2}"));
                }
            }

            if !passed {
                row_passed = false;
            }
            measurements.push(SequencePeakMeasurement {
                compound_name: target.name.clone(),
                found,
                observed_rt_min: obs_rt,
                rt_shift_min: rt_shift,
                area,
                istd_area,
                response,
                raw_conc,
                dilution_corrected_conc,
                nominal_conc,
                accuracy_pct,
                relative_error_pct,
                plates_n,
                tailing_5pct,
                resolution_rs,
                carryover_pct_of_lloq,
                passed,
                status_note: notes.join("; "),
            });
        }

        row_results.push(SequenceRowResult {
            run_id: row.run_id.clone(),
            sample_name: row.sample_name.clone(),
            role: row.role,
            group_label,
            dilution_factor: row.dilution_factor,
            is_lloq: row.is_lloq,
            enabled: true,
            manual_override_applied,
            measurements,
            row_passed,
        });
    }

    // 4. Per-group summary statistics (`Mean`, `SD`, `%RSD`, `N`, `Pass/Fail`)
    let mut group_buckets: BTreeMap<(String, String), Vec<&SequencePeakMeasurement>> =
        BTreeMap::new();
    for rr in &row_results {
        if !rr.enabled {
            continue;
        }
        for m in &rr.measurements {
            group_buckets
                .entry((rr.group_label.clone(), m.compound_name.clone()))
                .or_default()
                .push(m);
        }
    }

    let mut group_summaries = Vec::with_capacity(group_buckets.len());
    for ((group_label, compound_name), items) in group_buckets {
        let concs: Vec<f64> = items
            .iter()
            .filter_map(|m| m.dilution_corrected_conc)
            .collect();
        let accs: Vec<f64> = items.iter().filter_map(|m| m.accuracy_pct).collect();
        let (mean_conc, sd_conc, rsd_pct) = compute_mean_sd_rsd(&concs);
        let mean_accuracy_pct = if accs.is_empty() {
            None
        } else {
            Some(accs.iter().sum::<f64>() / accs.len() as f64)
        };
        let passed_count = items.iter().filter(|m| m.passed).count();
        let failed_count = items.len() - passed_count;
        group_summaries.push(SequenceGroupSummary {
            group_label,
            compound_name,
            n: items.len(),
            mean_conc,
            sd_conc,
            rsd_pct,
            mean_accuracy_pct,
            passed_count,
            failed_count,
            group_passed: failed_count == 0,
        });
    }

    let calibrations: Vec<SequenceCompoundCalibration> = analytes
        .iter()
        .filter_map(|t| cal_map.remove(&t.name))
        .collect();
    for cal in &calibrations {
        for w in &cal.warnings {
            global_warnings.push(w.clone());
        }
    }

    let overall_passed = row_results.iter().all(|r| r.row_passed)
        && calibrations
            .iter()
            .all(|c| c.carryover_passed && c.calibration.is_some());

    Ok(SequenceBatchReport {
        method_name: method.name.clone(),
        convention: method.convention,
        convention_badge: method.convention.badge().to_string(),
        posture_notice: POSTURE_NOTICE.to_string(),
        calibrations,
        rows: row_results,
        group_summaries,
        overall_passed,
        warnings: global_warnings,
    })
}

fn compute_mean_sd_rsd(vals: &[f64]) -> (Option<f64>, Option<f64>, Option<f64>) {
    if vals.is_empty() {
        return (None, None, None);
    }
    let n = vals.len() as f64;
    let mean = vals.iter().sum::<f64>() / n;
    if vals.len() < 2 {
        return (Some(mean), None, None);
    }
    let var = vals.iter().map(|&v| (v - mean).powi(2)).sum::<f64>() / (n - 1.0);
    let sd = var.max(0.0).sqrt();
    let rsd = if mean.abs() > 1e-12 {
        Some(100.0 * sd / mean.abs())
    } else {
        None
    };
    (Some(mean), Some(sd), rsd)
}

impl SequenceBatchReport {
    /// Export the evaluated sequence batch table as an RFC-4180 CSV with permanent Non-GMP posture notice.
    pub fn to_csv(&self) -> String {
        let mut out = String::with_capacity(2048);
        let _ = writeln!(
            &mut out,
            "# ChromSmith Sequence Batch Report | Method: {} | Convention: {} | {}",
            self.method_name, self.convention_badge, self.posture_notice
        );
        out.push_str(
            "run_id,sample_name,role,group_label,compound,dilution_factor,found,rt_min,rt_shift_min,area,istd_area,response,raw_conc,dilution_corrected_conc,nominal_conc,accuracy_pct,plates_n,tailing_5pct,resolution_rs,carryover_pct_of_lloq,pass,status_note\r\n",
        );

        let fmt_opt = |v: Option<f64>, prec: usize| -> String {
            match v {
                Some(x) if x.is_finite() => format!("{x:.prec$}"),
                _ => String::new(),
            }
        };

        for row in &self.rows {
            if !row.enabled {
                continue;
            }
            for m in &row.measurements {
                let _ = write!(
                    &mut out,
                    "{},{},{},{},{},{:.4},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{},{}\r\n",
                    csv_escape(&row.run_id),
                    csv_escape(&row.sample_name),
                    csv_escape(row.role.as_str()),
                    csv_escape(&row.group_label),
                    csv_escape(&m.compound_name),
                    row.dilution_factor,
                    m.found,
                    fmt_opt(m.observed_rt_min, 4),
                    fmt_opt(m.rt_shift_min, 4),
                    fmt_opt(m.area, 6),
                    fmt_opt(m.istd_area, 6),
                    fmt_opt(m.response, 6),
                    fmt_opt(m.raw_conc, 4),
                    fmt_opt(m.dilution_corrected_conc, 4),
                    fmt_opt(m.nominal_conc, 4),
                    fmt_opt(m.accuracy_pct, 2),
                    fmt_opt(m.plates_n, 1),
                    fmt_opt(m.tailing_5pct, 3),
                    fmt_opt(m.resolution_rs, 3),
                    fmt_opt(m.carryover_pct_of_lloq, 2),
                    if m.passed { "PASS" } else { "FAIL" },
                    csv_escape(&m.status_note),
                );
            }
        }
        out
    }
}

fn csv_escape(s: &str) -> String {
    if s.contains(',') || s.contains('"') || s.contains('\n') || s.contains('\r') {
        format!("\"{}\"", s.replace('"', "\"\""))
    } else {
        s.to_string()
    }
}
