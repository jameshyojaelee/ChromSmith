use chrom_dsp::ChromDspError;
use thiserror::Error;

/// Errors returned by `chrom-render`.
#[derive(Debug, Error, Clone, PartialEq)]
pub enum ChromRenderError {
    #[error("SVG firewall rejected unsafe construct: {0}")]
    SvgFirewallViolation(String),

    #[error("missing required trace data for rendering: {0}")]
    MissingData(String),

    #[error("DSP error while preparing render data: {0}")]
    DspError(#[from] ChromDspError),
}
