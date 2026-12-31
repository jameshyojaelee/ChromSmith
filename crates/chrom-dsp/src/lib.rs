#![forbid(unsafe_code)]

//! Clean-room chromatographic DSP engine covering:
//! - Liquid purification physics (injection zeroing, UV->fraction delay, Beer-Lambert pool yield,
//!   baseline-subtracted A260/A280 with buffer guards, and SEC K_av apparent globular MW),
//! - Void-masked arPLS/AsLS/rolling-ball/blank baselines,
//! - Perpendicular drop & exponential tangent skim peak integration,
//! - Overflow-proof `erfcx`-based EMG peak fitting & Pharmacopeia method conventions,
//! - Racemate-verified chiral `%ee` and multi-run biologics SEC stress overlay,
//! - 3D PDA chromophore homogeneity and WLS (`1/x`, `1/x^2`, OLS) ICH Q2(R2) calibration.

pub mod chiral_sec;
pub mod error;
pub mod integration;
pub mod pda_calib;
pub mod purification;
pub mod sequence;

pub use chiral_sec::{
    ChiralEeResult, SecOverlayConfig, SecRunMetrics, SecStressOverlayResult, analyze_chiral_ee,
    analyze_sec_stress_overlay,
};
pub use error::ChromDspError;
pub use integration::{
    BaselineMethod, EmgFit, EmgParams, IntegratedPeak, IntegrationSummary, MAX_BASELINE_ITER,
    MAX_ROLLING_BALL_WINDOW, MethodConvention, PeakDetectionConfig, SeparationMode,
    apply_manual_baseline_anchors, compute_baseline, detect_and_integrate_peaks, erfcx, eval_emg,
    fit_emg_peak, integrate_with_manual_overrides, merge_manual_peaks, peaks_to_manual_specs,
    split_manual_peak, subtract_blank, validate_baseline_method,
};
pub use pda_calib::{
    CalibrationLevel, CalibrationPointResidual, CalibrationResult, CalibrationWeighting,
    PdaHomogeneityResult, analyze_pda_homogeneity, fit_calibration_curve,
};
pub use purification::{
    A260A280Result, PoolYieldResult, PurificationAxisView, SEC_MW_LABEL, SecMwEstimate, SecRegime,
    SecStandardPoint, ShiftedFraction, apply_injection_zero_and_delay, channel_volumes_ml,
    compute_a260_a280_ratio, compute_pool_yield, estimate_apparent_sec_mw, normalize_to_cv,
};
pub use sequence::{
    CHROM_METHOD_FORMAT_VERSION, InjectionRole, ProcessingMethod, SequenceBatchReport,
    SequenceCompoundCalibration, SequenceGroupSummary, SequenceInjectionRow,
    SequencePeakMeasurement, SequenceRowResult, TargetCompoundSpec, evaluate_sequence_batch,
};
