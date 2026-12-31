use serde::{Deserialize, Serialize};

use crate::error::ChromModelError;

/// Maximum number of manual baseline anchor points allowed per run override.
pub const MAX_MANUAL_BASELINE_ANCHORS: usize = 500;
/// Maximum number of manual peak specifications allowed per run override.
pub const MAX_MANUAL_PEAK_SPECS: usize = 2_000;

/// Peak separation / baseline integration mode selected for a manual peak specification.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum ManualPeakMode {
    #[default]
    Auto,
    BaselineResolved,
    PerpendicularDrop,
    ExponentialTangentSkim,
    ManualBaseline,
}

/// User-placed baseline anchor point `(x, y)` overriding the automatic baseline curve.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct ManualBaselineAnchor {
    pub x: f64,
    pub y: f64,
}

/// Explicit manual peak integration boundary and separation mode specification.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ManualPeakSpec {
    pub id: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub label: Option<String>,
    pub start_x: f64,
    pub end_x: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub start_y: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub end_y: Option<f64>,
    #[serde(default)]
    pub mode: ManualPeakMode,
}

/// Persistable per-run manual peak & baseline integration overrides.
#[derive(Debug, Clone, PartialEq, Default, Serialize, Deserialize)]
pub struct RunIntegrationOverrides {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub channel_id: Option<String>,
    #[serde(default)]
    pub baseline_anchors: Vec<ManualBaselineAnchor>,
    #[serde(default)]
    pub peaks: Vec<ManualPeakSpec>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub baseline_lambda: Option<f64>,
}

impl RunIntegrationOverrides {
    /// Validate finiteness, ordering, and safety caps on all manual peak and baseline overrides.
    pub fn validate_finite(&self) -> Result<(), ChromModelError> {
        if self.baseline_anchors.len() > MAX_MANUAL_BASELINE_ANCHORS {
            return Err(ChromModelError::InvalidSeriesLength(format!(
                "manual baseline_anchors len {} exceeds maximum {MAX_MANUAL_BASELINE_ANCHORS}",
                self.baseline_anchors.len()
            )));
        }
        if self.peaks.len() > MAX_MANUAL_PEAK_SPECS {
            return Err(ChromModelError::InvalidSeriesLength(format!(
                "manual peaks len {} exceeds maximum {MAX_MANUAL_PEAK_SPECS}",
                self.peaks.len()
            )));
        }
        if let Some(lambda) = self.baseline_lambda
            && (!lambda.is_finite() || lambda <= 0.0)
        {
            return Err(ChromModelError::NonFiniteValue {
                field: "integration_overrides.baseline_lambda".into(),
                index: 0,
            });
        }
        for (i, a) in self.baseline_anchors.iter().enumerate() {
            if !a.x.is_finite() {
                return Err(ChromModelError::NonFiniteValue {
                    field: "integration_overrides.baseline_anchors.x".into(),
                    index: i,
                });
            }
            if !a.y.is_finite() {
                return Err(ChromModelError::NonFiniteValue {
                    field: "integration_overrides.baseline_anchors.y".into(),
                    index: i,
                });
            }
        }
        for (i, p) in self.peaks.iter().enumerate() {
            if !p.start_x.is_finite() {
                return Err(ChromModelError::NonFiniteValue {
                    field: "integration_overrides.peaks.start_x".into(),
                    index: i,
                });
            }
            if !p.end_x.is_finite() {
                return Err(ChromModelError::NonFiniteValue {
                    field: "integration_overrides.peaks.end_x".into(),
                    index: i,
                });
            }
            if p.start_x >= p.end_x {
                return Err(ChromModelError::InvalidSeriesLength(format!(
                    "manual peak[{i}] ('{}') has start_x ({}) >= end_x ({})",
                    p.id, p.start_x, p.end_x
                )));
            }
            if let Some(sy) = p.start_y
                && !sy.is_finite()
            {
                return Err(ChromModelError::NonFiniteValue {
                    field: "integration_overrides.peaks.start_y".into(),
                    index: i,
                });
            }
            if let Some(ey) = p.end_y
                && !ey.is_finite()
            {
                return Err(ChromModelError::NonFiniteValue {
                    field: "integration_overrides.peaks.end_y".into(),
                    index: i,
                });
            }
        }
        Ok(())
    }
}
