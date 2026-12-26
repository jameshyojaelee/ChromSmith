use thiserror::Error;

/// Errors returned by `chrom-model` operations.
#[derive(Debug, Error, Clone, PartialEq)]
pub enum ChromModelError {
    /// Input vectors had mismatched lengths or too few points.
    #[error("invalid series length: {0}")]
    InvalidSeriesLength(String),

    /// Time axis was not strictly monotonically increasing.
    #[error("time axis must be strictly monotonic increasing at index {index}")]
    NonMonotonicTime { index: usize },

    /// Non-finite (`NaN` or `Inf`) value encountered.
    #[error("non-finite value encountered in {field} at index {index}")]
    NonFiniteValue { field: String, index: usize },

    /// Negative flow rate encountered.
    #[error("negative flow rate {value} mL/min at index {index}")]
    NegativeFlow { value: f64, index: usize },

    /// Entire flow profile is identically zero (no elution progress).
    #[error("flow profile is identically zero; cannot construct time-volume mapping")]
    ZeroFlow,

    /// Query out of valid range.
    #[error("{axis} value {value} is outside mapped range [{min}, {max}]")]
    OutOfRange {
        axis: String,
        value: f64,
        min: f64,
        max: f64,
    },

    /// Archive integrity or SHA-256 verification failed.
    #[error("archive integrity mismatch: {0}")]
    IntegrityError(String),

    /// Archive format or serialization error.
    #[error("archive format error: {0}")]
    ArchiveFormat(String),

    /// ZIP decompression bomb or structural safety violation.
    #[error("zip safety limit exceeded: {0}")]
    ZipSafetyLimit(String),

    /// ZIP path traversal attempt (`..` or absolute path).
    #[error("unsafe zip entry path rejected: {0}")]
    ZipPathTraversal(String),
}
