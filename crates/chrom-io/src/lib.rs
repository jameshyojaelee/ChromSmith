#![forbid(unsafe_code)]

//! Clean-room pure-Rust parsers for liquid purification, HPLC, SEC, and LC-MS
//! chromatography formats, with strict bomb, bounds, cycle, and NaN/Inf guards.

pub mod andi_cdf;
pub mod error;
pub mod legacy_res;
pub mod limits;
pub mod mzml_adapter;
pub mod purification_zip;
pub mod tabular_and_asm;
pub mod vendor_detect;
pub mod xml_guard;

pub use andi_cdf::{
    AndiChromCdf, AndiParsedRun, AndiPeakRecord, SyntheticAndiCdfSpec, write_synthetic_andi_cdf,
};
pub use error::ChromIoError;
pub use legacy_res::{
    LegacyResCompound, SyntheticLegacyCurve, SyntheticLegacyResSpec, build_synthetic_legacy_res,
};
pub use limits::IoLimits;
pub use mzml_adapter::{
    MzmlAdapter, NativeWave1MzmlAdapter, OsiIndexedMzmlAdapter, SyntheticMzmlChrom,
    build_synthetic_mzml,
};
pub use purification_zip::{
    PurificationZipArchive, SyntheticZipCurve, SyntheticZipEncoding, SyntheticZipPurificationSpec,
    build_synthetic_purification_zip,
};
pub use tabular_and_asm::{AllotropeAsm, parse_allotrope_asm, parse_tabular_chromatogram};
pub use vendor_detect::{ClosedVendorBridge, VendorFormatKind};
