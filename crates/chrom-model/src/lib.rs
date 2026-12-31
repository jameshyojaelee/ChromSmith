#![forbid(unsafe_code)]

//! Core chromatography domain model, monotonic dynamic-flow time/volume mapping,
//! guarded ZIP codec, and `.chrom`/`.chromz` archival bundles.

pub mod archive;
pub mod edits;
pub mod error;
pub mod run;
pub mod time_volume;
pub mod zip_guard;

pub use archive::{
    ArchiveLimits, ArchiveManifest, CHROM_ARCHIVE_FORMAT_VERSION, ChromArchive, sha256_hex,
};
pub use edits::{
    MAX_MANUAL_BASELINE_ANCHORS, MAX_MANUAL_PEAK_SPECS, ManualBaselineAnchor, ManualPeakMode,
    ManualPeakSpec, RunIntegrationOverrides,
};
pub use error::ChromModelError;
pub use run::{
    AxisUnit, ChannelKind, ChromChannel, ChromRun, ColumnMetadata, DelayVolumeConfig,
    FractionMark, Modality, POSTURE_NOTICE, PdaMatrixData, RunEvent, RunEventKind, SampleMetadata,
};
pub use time_volume::TimeVolumeMap;
pub use zip_guard::{ZipEntryInput, ZipGuardLimits, read_zip_guarded, write_zip_entries};
