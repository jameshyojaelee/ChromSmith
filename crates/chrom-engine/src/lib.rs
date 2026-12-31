#![forbid(unsafe_code)]

//! High-level ChromSmith application engine ready for Wave 2 Desktop/CLI UI wiring:
//! - Thread-safe `ChromSession` with multi-run workspace, interactive delay volume,
//!   pool selection, method convention switching, and undo/redo,
//! - Power-of-2 lossless `MinMaxPyramid` for 120 Hz Canvas2D rendering of 10M+ point traces,
//! - 5 deterministic dirty wet-lab demo datasets,
//! - OSI Handoff v2 exporters (`pStash`, `Pixelogy`, `SigCurve`, `FigSmith`) and `osi-app.v2.json` manifest.

pub mod demos;
pub mod error;
pub mod handoff;
pub mod manifest;
pub mod pyramid;
pub mod session;

pub use demos::{
    AnalyticalSequenceDemoBundle, ChiralDemoBundle, DemoDatasetId, DemoDescriptor, PdaDemoBundle,
    PurificationDemoBundle, SecStressDemoBundle, WlsDemoBundle, default_analytical_sequence_bundle,
    demo_chiral_rider_butterfly, demo_his_sec_protein_purification, demo_igg_sec_6run_stress,
    demo_pda_coeluting_saturation, demo_pda_hrms_spectra, demo_wls_6point_calibration, list_demos,
    load_demo_runs,
};
pub use error::ChromEngineError;
pub use handoff::{
    HandoffBundle, OsiHandoffProvenance, OsiHandoffV2Envelope, PStashConstructImport,
    PixelogyGelLane, PixelogyGelManifest, SigCurveKineticsRow, SigCurveKineticsTable,
    export_figsmith_panel, export_pixelogy_gel_manifest, export_sigcurve_kinetics,
    import_pstash_construct,
};
pub use manifest::{
    CHROMSMITH_CLI_PORT, CHROMSMITH_DESKTOP_PORT, CHROMSMITH_URI_SCHEME, osi_app_v2_manifest,
};
pub use pyramid::{MinMaxBucket, MinMaxPyramid, ViewportSample};
pub use session::{ChromSession, RunIntegrationReport, SessionSnapshot};
