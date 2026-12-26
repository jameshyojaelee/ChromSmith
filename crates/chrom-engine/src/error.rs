use chrom_dsp::ChromDspError;
use chrom_io::ChromIoError;
use chrom_model::ChromModelError;
use chrom_render::ChromRenderError;
use thiserror::Error;

/// Top-level errors returned by `chrom-engine`.
#[derive(Debug, Error)]
pub enum ChromEngineError {
    #[error("no active run selected in session")]
    NoActiveRun,

    #[error("run '{0}' not found in session")]
    RunNotFound(String),

    #[error("unknown demo dataset id '{0}'")]
    UnknownDemo(String),

    #[error("invalid handoff payload: {0}")]
    InvalidHandoff(String),

    #[error("session lock poisoned")]
    LockPoisoned,

    #[error("model error: {0}")]
    Model(#[from] ChromModelError),

    #[error("I/O error: {0}")]
    Io(#[from] ChromIoError),

    #[error("DSP error: {0}")]
    Dsp(#[from] ChromDspError),

    #[error("render error: {0}")]
    Render(#[from] ChromRenderError),
}
