use chrom_model::ChromModelError;
use thiserror::Error;

/// Typed errors returned by clean-room parsers in `chrom-io`.
#[derive(Debug, Error)]
pub enum ChromIoError {
    #[error("decompression or expansion bomb limit exceeded: {0}")]
    DecompressionBomb(String),

    #[error("unsafe archive path traversal rejected: {0}")]
    ZipPathTraversal(String),

    #[error("invalid archive structure: {0}")]
    InvalidArchive(String),

    #[error("CFB sector chain cycle detected at sector {sector}")]
    CfbCycleDetected { sector: u32 },

    #[error("CFB bounds violation: {0}")]
    CfbBoundsError(String),

    #[error("truncated input: {0}")]
    TruncatedInput(String),

    #[error("invalid NetCDF-3 / ANDI-Chrom file: {0}")]
    InvalidNetCdf(String),

    #[error("invalid XML document: {0}")]
    InvalidXml(String),

    #[error("XML nesting depth exceeded maximum {max_depth}")]
    XmlDepthExceeded { max_depth: usize },

    #[error("non-finite floating point value in {field} at index {index}")]
    NonFiniteData { field: String, index: usize },

    #[error("missing required chromatographic series: {0}")]
    MissingRequiredSeries(String),

    #[error(
        "closed vendor mass-spectrometry binary format '{format}' cannot be decoded natively; convert externally to '{recommended_open_format}' ({external_converter_hint})"
    )]
    ClosedVendorFormat {
        format: String,
        recommended_open_format: String,
        external_converter_hint: String,
    },

    #[error("model error: {0}")]
    ModelError(#[from] ChromModelError),

    #[error("I/O error: {0}")]
    Io(#[from] std::io::Error),
}
