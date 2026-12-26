use chrom_model::ChromModelError;
use thiserror::Error;

/// Typed errors returned by `chrom-dsp` analytical algorithms.
#[derive(Debug, Error, Clone, PartialEq)]
pub enum ChromDspError {
    /// Column volume (`CV`) was missing or non-positive when CV normalization was requested.
    #[error(
        "column_volume_ml is missing or <= 0; refusing to silently default CV to 1.0 mL"
    )]
    MissingColumnVolume,

    /// Flow-cell optical pathlength was unconfirmed when Beer-Lambert yield was requested.
    #[error(
        "flow_cell_pathlength_mm is unconfirmed or <= 0; confirm physical pathlength (e.g., 2.0, 5.0, or 10.0 mm) before computing Beer-Lambert yield"
    )]
    UnconfirmedFlowCellPathlength,

    /// Molar extinction coefficient missing or non-positive.
    #[error("extinction_coeff_m_inv_cm_inv is missing or <= 0; required for Beer-Lambert yield")]
    MissingExtinctionCoeff,

    /// Construct molecular weight missing or non-positive.
    #[error("molecular_weight_da is missing or <= 0; required for Beer-Lambert mass yield")]
    MissingMolecularWeight,

    /// Required channel (e.g., UV 280 or UV 260) missing from run.
    #[error("missing required detector channel: {0}")]
    MissingChannel(String),

    /// Insufficient data points for requested operation.
    #[error("insufficient data points: {0}")]
    InsufficientPoints(String),

    /// Invalid input parameter or domain violation.
    #[error("invalid input: {0}")]
    InvalidInput(String),

    /// Non-finite value encountered during computation.
    #[error("non-finite value encountered: {0}")]
    NonFiniteValue(String),

    /// Iterative optimization did not converge cleanly.
    #[error("solver failed to converge: {0}")]
    ConvergenceFailure(String),

    /// Underlying `chrom-model` error.
    #[error("model error: {0}")]
    ModelError(#[from] ChromModelError),
}
