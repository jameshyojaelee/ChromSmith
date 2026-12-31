use serde::{Deserialize, Serialize};

use crate::edits::RunIntegrationOverrides;
use crate::error::ChromModelError;
use crate::time_volume::TimeVolumeMap;

/// Permanent scientific posture notice attached to every ChromSmith run and report.
pub const POSTURE_NOTICE: &str = "Research & Process-Development Use Only (Non-GMP Release)";

/// Primary chromatographic modality of a run.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Modality {
    Purification,
    AnalyticalHplc,
    BiologicsSec,
    ChiralHplc,
    LcMs,
}

/// Physical unit of a channel's independent axis.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum AxisUnit {
    Minutes,
    Seconds,
    Milliliters,
    ColumnVolumes,
}

/// Detector or telemetry channel type.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case")]
pub enum ChannelKind {
    UvAbsorbance { wavelength_nm: f64 },
    ConductivityMsCm,
    PercentBufferB,
    PressureMpa,
    FlowRateMlMin,
    Ph,
    Tic,
    Bpc,
    Eic { target_mz: f64, ppm_tol: f64 },
    Srm { transition: String },
    PdaMatrix,
    Other { label: String },
}

fn default_au_unit() -> String {
    "AU".to_string()
}

/// 3D Photodiode Array (PDA) spectrochromatogram matrix.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PdaMatrixData {
    /// Retention times in minutes (length `N_t`).
    pub retention_times_min: Vec<f64>,
    /// Wavelength grid in nanometers (length `N_wl`).
    pub wavelengths_nm: Vec<f64>,
    /// Matrix intensities, row-major `[time_idx][wavelength_idx]`.
    pub absorbance_au: Vec<Vec<f64>>,
    /// Physical unit of matrix intensities (defaults to `"AU"` for backwards compatibility;
    /// e.g. `"AU"`, `"mAU"`, or `"number of detector counts"` from `MS:1000131`).
    #[serde(default = "default_au_unit")]
    pub intensity_unit: String,
}

impl PdaMatrixData {
    /// Return the multiplicative scale factor converting `absorbance_au` values into true
    /// absorbance units (`AU`), or `None` when the PDA matrix is stored in non-absorbance units
    /// (such as raw detector counts `MS:1000131`).
    pub fn absorbance_scale_to_au(&self) -> Option<f64> {
        let norm = self.intensity_unit.trim().to_ascii_lowercase();
        match norm.as_str() {
            "au" | "abs" | "absorbance" | "absorbance unit" | "absorbance units" | "uo:0000269" => {
                Some(1.0)
            }
            "mau" | "mabs" | "mod" | "milliau" => Some(1e-3),
            "uau" | "µau" | "μau" | "microau" => Some(1e-6),
            _ if norm.contains("uo:0000269") || norm.contains("absorbance unit") => Some(1.0),
            _ => None,
        }
    }
}

/// One chromatographic detector or pump telemetry channel.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ChromChannel {
    pub id: String,
    pub name: String,
    pub kind: ChannelKind,
    pub x_unit: AxisUnit,
    pub y_unit: String,
    pub x: Vec<f64>,
    pub y: Vec<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pda: Option<PdaMatrixData>,
}

impl ChromChannel {
    /// Convert y-values to absorbance units (AU), scaling `mAU`/`mAbs`/`mOD` by `1e-3`
    /// and `uAU`/`µAU` by `1e-6` if applicable.
    pub fn y_in_au(&self) -> Vec<f64> {
        let norm = self.y_unit.trim().to_ascii_lowercase();
        let scale = match norm.as_str() {
            "mau" | "mabs" | "mod" | "milliau" => 1e-3,
            "uau" | "µau" | "μau" | "microau" => 1e-6,
            _ => return self.y.clone(),
        };
        self.y.iter().map(|&v| v * scale).collect()
    }

    /// Validate that all axis, intensity, and channel-parameter values are finite and lengths match.
    pub fn validate_finite(&self) -> Result<(), ChromModelError> {
        match self.kind {
            ChannelKind::UvAbsorbance { wavelength_nm } if !wavelength_nm.is_finite() => {
                return Err(ChromModelError::NonFiniteValue {
                    field: format!("{}.kind.wavelength_nm", self.id),
                    index: 0,
                });
            }
            ChannelKind::Eic { target_mz, ppm_tol } => {
                if !target_mz.is_finite() {
                    return Err(ChromModelError::NonFiniteValue {
                        field: format!("{}.kind.target_mz", self.id),
                        index: 0,
                    });
                }
                if !ppm_tol.is_finite() {
                    return Err(ChromModelError::NonFiniteValue {
                        field: format!("{}.kind.ppm_tol", self.id),
                        index: 0,
                    });
                }
            }
            _ => {}
        }
        if self.x.len() != self.y.len() {
            return Err(ChromModelError::InvalidSeriesLength(format!(
                "channel '{}' x ({}) != y ({})",
                self.id,
                self.x.len(),
                self.y.len()
            )));
        }
        for (i, (&xv, &yv)) in self.x.iter().zip(self.y.iter()).enumerate() {
            if !xv.is_finite() {
                return Err(ChromModelError::NonFiniteValue {
                    field: format!("{}.x", self.id),
                    index: i,
                });
            }
            if !yv.is_finite() {
                return Err(ChromModelError::NonFiniteValue {
                    field: format!("{}.y", self.id),
                    index: i,
                });
            }
        }
        if let Some(pda) = &self.pda {
            for (i, &t) in pda.retention_times_min.iter().enumerate() {
                if !t.is_finite() {
                    return Err(ChromModelError::NonFiniteValue {
                        field: format!("{}.pda.retention_times_min", self.id),
                        index: i,
                    });
                }
            }
            for (i, &wl) in pda.wavelengths_nm.iter().enumerate() {
                if !wl.is_finite() {
                    return Err(ChromModelError::NonFiniteValue {
                        field: format!("{}.pda.wavelengths_nm", self.id),
                        index: i,
                    });
                }
            }
            if pda.absorbance_au.len() != pda.retention_times_min.len() {
                return Err(ChromModelError::InvalidSeriesLength(format!(
                    "channel '{}' PDA rows ({}) != time len ({})",
                    self.id,
                    pda.absorbance_au.len(),
                    pda.retention_times_min.len()
                )));
            }
            for (r, row) in pda.absorbance_au.iter().enumerate() {
                if row.len() != pda.wavelengths_nm.len() {
                    return Err(ChromModelError::InvalidSeriesLength(format!(
                        "channel '{}' PDA row {} len ({}) != wavelength len ({})",
                        self.id,
                        r,
                        row.len(),
                        pda.wavelengths_nm.len()
                    )));
                }
                for (c, &val) in row.iter().enumerate() {
                    if !val.is_finite() {
                        return Err(ChromModelError::NonFiniteValue {
                            field: format!("{}.pda.absorbance_au[{}]", self.id, r),
                            index: c,
                        });
                    }
                }
            }
        }
        Ok(())
    }
}

/// Fraction collector tube/well boundary mark.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct FractionMark {
    pub id: String,
    pub label: String,
    pub start_volume_ml: f64,
    pub end_volume_ml: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub start_time_min: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub end_time_min: Option<f64>,
    pub tube_index: usize,
}

/// Kind of run logbook event.
#[derive(Debug, Clone, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum RunEventKind {
    Injection,
    MethodStart,
    GradientStart,
    FractionCollectionStart,
    FractionCollectionEnd,
    PoolMarker,
    Alarm,
    Custom(String),
}

/// Timestamped or volume-stamped run logbook event.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct RunEvent {
    pub kind: RunEventKind,
    pub label: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub time_min: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub volume_ml: Option<f64>,
}

/// Tubing delay volumes between sequential detectors and the fraction collector.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize, Default)]
pub struct DelayVolumeConfig {
    /// Tubing volume from the UV flow cell to the fraction collector nozzle (mL).
    pub uv_to_fraction_ml: f64,
    /// Tubing volume from the UV flow cell to the conductivity cell (mL).
    pub uv_to_conductivity_ml: f64,
}

/// Column & flow-cell physical metadata.
///
/// **Honesty rule:** Missing `column_volume_ml` is NEVER silently defaulted to `1.0`,
/// and missing `flow_cell_pathlength_mm` is NEVER silently defaulted to `10.0`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct ColumnMetadata {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub name: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub chemistry: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub column_volume_ml: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub void_volume_ml: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub total_included_volume_ml: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub flow_cell_pathlength_mm: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub extinction_coeff_m_inv_cm_inv: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub molecular_weight_da: Option<f64>,
}

/// Sample, buffer, and replicate metadata.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct SampleMetadata {
    pub sample_id: String,
    pub name: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub construct_id: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub injection_volume_ul: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub concentration_mg_ml: Option<f64>,
    #[serde(default)]
    pub buffer_components: Vec<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub biological_replicate_id: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub technical_injection_id: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub timepoint_label: Option<String>,
    #[serde(default)]
    pub is_blank: bool,
    #[serde(default)]
    pub is_racemate: bool,
}

/// Immutable raw chromatographic run record.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ChromRun {
    pub id: String,
    pub title: String,
    pub raw_sha256: String,
    pub modality: Modality,
    pub channels: Vec<ChromChannel>,
    pub fractions: Vec<FractionMark>,
    pub events: Vec<RunEvent>,
    pub time_volume_map: TimeVolumeMap,
    pub delay_config: DelayVolumeConfig,
    pub column: ColumnMetadata,
    pub sample: SampleMetadata,
    pub posture_notice: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub integration_overrides: Option<RunIntegrationOverrides>,
}

impl ChromRun {
    /// Locate the first UV absorbance channel matching `wavelength_nm` within `tolerance_nm`.
    pub fn uv_channel(&self, wavelength_nm: f64, tolerance_nm: f64) -> Option<&ChromChannel> {
        self.channels.iter().find(|c| match c.kind {
            ChannelKind::UvAbsorbance { wavelength_nm: wl } => {
                (wl - wavelength_nm).abs() <= tolerance_nm
            }
            _ => false,
        })
    }

    /// Locate the first channel matching a predicate on `ChannelKind`.
    pub fn channel_by_pred<F>(&self, pred: F) -> Option<&ChromChannel>
    where
        F: Fn(&ChannelKind) -> bool,
    {
        self.channels.iter().find(|c| pred(&c.kind))
    }

    /// Return the primary UV or TIC/BPC signal channel for general peak integration.
    pub fn primary_signal_channel(&self) -> Option<&ChromChannel> {
        self.uv_channel(280.0, 2.0)
            .or_else(|| {
                self.channels
                    .iter()
                    .find(|c| matches!(c.kind, ChannelKind::UvAbsorbance { .. }))
            })
            .or_else(|| {
                self.channels.iter().find(|c| {
                    matches!(
                        c.kind,
                        ChannelKind::Tic
                            | ChannelKind::Bpc
                            | ChannelKind::Eic { .. }
                            | ChannelKind::Srm { .. }
                    )
                })
            })
            .or_else(|| self.channels.first())
    }

    /// Return the `Injection` event time (minutes) if recorded in the logbook.
    pub fn injection_time_min(&self) -> Option<f64> {
        self.events.iter().find_map(|e| {
            if e.kind == RunEventKind::Injection {
                e.time_min
            } else {
                None
            }
        })
    }

    /// Validate that all channels and optional manual integration overrides in the run contain
    /// finite, well-formed data.
    pub fn validate_finite(&self) -> Result<(), ChromModelError> {
        for ch in &self.channels {
            ch.validate_finite()?;
        }
        if let Some(ov) = &self.integration_overrides {
            ov.validate_finite()?;
        }
        Ok(())
    }
}
