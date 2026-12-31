use std::collections::HashMap;
use std::fmt::Write as _;
use std::fs::File;
use std::io::{BufRead, BufReader, Cursor, Read, Seek, SeekFrom};
use std::path::Path;

use base64::Engine as _;
use base64::engine::general_purpose::STANDARD as BASE64;
use chrom_model::{
    AxisUnit, ChannelKind, ChromChannel, ChromRun, ColumnMetadata, DelayVolumeConfig, Modality,
    POSTURE_NOTICE, PdaMatrixData, SampleMetadata, TimeVolumeMap, sha256_hex,
};
use flate2::Compression;
use flate2::read::ZlibDecoder;
use flate2::write::ZlibEncoder;
use osi_ms_core::{
    ChromatogramKind, ChromatogramTrace, ELECTRON_MASS_DA, Element, ElementalFormula,
    EsiChargeState, HrmsMatchReport, IndexedMzmlReader, MsCoreError, MsSpectrum, PROTON_MASS_DA,
    Polarity, SODIUM_ION_MASS_DA, SpectrumRepresentation, average_molecular_weight,
    exact_monoisotopic_mass, format_formula_hill, isotope_envelope_to_mzml_pairs,
    match_hrms_isotope_envelope, parse_formula, simulate_isotope_envelope,
};
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};

use crate::error::ChromIoError;
use crate::limits::IoLimits;
use crate::mzml_zstd::{contains_zstd_cv_param, transcode_zstd_mzml_if_needed};

/// Clean `.mzML` adapter boundary for ChromSmith, backed by `osi_ms_core::IndexedMzmlReader`.
pub trait MzmlAdapter {
    fn parse_mzml(&self, bytes: &[u8], limits: &IoLimits) -> Result<ChromRun, ChromIoError>;
}

/// Streaming `<indexedmzML>` / `.mzML` adapter powered by `osi_ms_core::IndexedMzmlReader`.
///
/// Supports lazy-streaming `500 MiB–2 GiB+` LC-MS runs, combined `zlib + Numpress` codecs
/// (`MS:1002746..1002748`), streaming EIC extraction, automatic broken-`<indexedmzML>`-offset
/// recovery, and 3D PDA/DAD UV-Vis matrix import (`MS:1000806` & `MS:1000804`/`MS:1000617`).
#[derive(Debug, Default, Clone, Copy)]
pub struct OsiIndexedMzmlAdapter;

/// Backward-compatible alias type delegating directly to [`OsiIndexedMzmlAdapter`].
#[derive(Debug, Default, Clone, Copy)]
pub struct NativeWave1MzmlAdapter;

impl MzmlAdapter for OsiIndexedMzmlAdapter {
    fn parse_mzml(&self, bytes: &[u8], limits: &IoLimits) -> Result<ChromRun, ChromIoError> {
        self.parse_bytes_with_eics(bytes, &[], limits)
    }
}

impl MzmlAdapter for NativeWave1MzmlAdapter {
    fn parse_mzml(&self, bytes: &[u8], limits: &IoLimits) -> Result<ChromRun, ChromIoError> {
        OsiIndexedMzmlAdapter.parse_mzml(bytes, limits)
    }
}

enum PdaFallbackSource<'a> {
    None,
    Bytes(&'a [u8]),
    FilePath(&'a Path),
}

/// Lightweight MS1/MS2 scan header metadata indexed without decoding binary peak arrays.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct MsScanHeader {
    pub index: usize,
    pub id: String,
    pub ms_level: u8,
    pub retention_time_min: f64,
    pub polarity: String,
    pub representation: String,
    pub tic: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub base_peak_mz: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub base_peak_intensity: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub precursor_mz: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub isolation_window_target_mz: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub collision_energy_ev: Option<f64>,
}

/// Decoded MS1 or MS2 spectrum with optional top-N intensity truncation for UI rendering.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct MsSpectrumView {
    pub header: MsScanHeader,
    pub mz: Vec<f64>,
    pub intensities: Vec<f64>,
    pub total_peaks: usize,
    pub truncated: bool,
}

/// Theoretical ESI+ / ESI- adduct ion derived from a neutral molecular formula.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct EsiAdductIon {
    pub name: String,
    pub polarity: String,
    pub charge: i8,
    pub theoretical_mz: f64,
    pub formula: String,
}

/// Exact-mass, ESI adduct table, theoretical isotope envelope (M0..M+4), and optional live
/// HRMS isotope match against an observed MS spectrum.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct FormulaAdductReport {
    pub input_formula: String,
    pub normalized_hill: String,
    pub exact_monoisotopic_mass: f64,
    pub average_mw: f64,
    pub adducts: Vec<EsiAdductIon>,
    pub isotope_envelope: Vec<(f64, f64)>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub matched_adduct: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub hrms_match: Option<HrmsMatchReport>,
}

impl OsiIndexedMzmlAdapter {
    /// Parse an in-memory `.mzML` / `<indexedmzML>` buffer via `osi_ms_core::IndexedMzmlReader`,
    /// transparently transcoding Zstandard (`MS:1003780..1003785`) arrays when present,
    /// optionally extracting additional EIC traces `(target_mz, ppm_tol)` from MS1 scans and
    /// importing any 3D PDA matrix (`MS:1000806` or `MS:1000804`/`MS:1000617`).
    pub fn parse_bytes_with_eics(
        &self,
        bytes: &[u8],
        eic_targets: &[(f64, f64)],
        limits: &IoLimits,
    ) -> Result<ChromRun, ChromIoError> {
        if bytes.len() > limits.max_file_bytes {
            return Err(ChromIoError::DecompressionBomb(format!(
                "mzML size {} exceeds max_file_bytes {}",
                bytes.len(),
                limits.max_file_bytes
            )));
        }
        let raw_sha256 = sha256_hex(bytes);
        let transcoded = transcode_zstd_mzml_if_needed(bytes, limits)?;
        let active_bytes: &[u8] = transcoded.as_deref().unwrap_or(bytes);

        let first_attempt = IndexedMzmlReader::new(Cursor::new(active_bytes))
            .map_err(map_ms_core_err)
            .and_then(|idx| {
                build_run_from_indexed_reader(
                    idx,
                    PdaFallbackSource::Bytes(active_bytes),
                    raw_sha256.clone(),
                    eic_targets,
                    limits,
                )
            });

        match first_attempt {
            Ok(run) => Ok(run),
            Err(err) if is_broken_index_error(&err) => {
                if let Some(stripped) = strip_indexed_mzml_wrapper(active_bytes) {
                    let idx = IndexedMzmlReader::new(Cursor::new(stripped))
                        .map_err(map_ms_core_err)?;
                    build_run_from_indexed_reader(
                        idx,
                        PdaFallbackSource::Bytes(stripped),
                        raw_sha256,
                        eic_targets,
                        limits,
                    )
                } else {
                    Err(err)
                }
            }
            Err(err) => Err(err),
        }
    }

    /// Lazily stream an `.mzML` / `<indexedmzML>` file directly from disk using
    /// `osi_ms_core::IndexedMzmlReader::open` without loading the entire file into RAM
    /// (falling back to bounded in-memory Zstandard transcoding only when `MS:100378*` is detected).
    /// Computes SHA-256 provenance in bounded 64 KiB streaming chunks.
    pub fn parse_file(
        &self,
        path: &Path,
        eic_targets: &[(f64, f64)],
        limits: &IoLimits,
    ) -> Result<ChromRun, ChromIoError> {
        let meta = std::fs::metadata(path).map_err(ChromIoError::Io)?;
        let file_len = meta.len();
        let (raw_sha256, has_zstd) = stream_file_sha256_and_detect_zstd(path)?;

        if has_zstd {
            if file_len > limits.max_file_bytes as u64 {
                return Err(ChromIoError::DecompressionBomb(format!(
                    "Zstd mzML size {file_len} exceeds max_file_bytes {}",
                    limits.max_file_bytes
                )));
            }
            let raw = std::fs::read(path).map_err(ChromIoError::Io)?;
            return self.parse_bytes_with_eics(&raw, eic_targets, limits);
        }

        let first_attempt = IndexedMzmlReader::open(path)
            .map_err(map_ms_core_err)
            .and_then(|idx| {
                build_run_from_indexed_reader(
                    idx,
                    PdaFallbackSource::FilePath(path),
                    raw_sha256.clone(),
                    eic_targets,
                    limits,
                )
            });

        match first_attempt {
            Ok(run) => Ok(run),
            Err(err) if is_broken_index_error(&err) && file_len <= limits.max_file_bytes as u64 => {
                let bytes = std::fs::read(path).map_err(ChromIoError::Io)?;
                if let Some(stripped) = strip_indexed_mzml_wrapper(&bytes) {
                    let idx = IndexedMzmlReader::new(Cursor::new(stripped))
                        .map_err(map_ms_core_err)?;
                    build_run_from_indexed_reader(
                        idx,
                        PdaFallbackSource::Bytes(stripped),
                        raw_sha256,
                        eic_targets,
                        limits,
                    )
                } else {
                    Err(err)
                }
            }
            Err(err) => Err(err),
        }
    }

    /// Lazily stream any `Read + Seek` `.mzML` / `<indexedmzML>` source via
    /// `osi_ms_core::IndexedMzmlReader::new`.
    pub fn parse_reader<R: Read + Seek>(
        &self,
        reader: R,
        raw_sha256: String,
        eic_targets: &[(f64, f64)],
        limits: &IoLimits,
    ) -> Result<ChromRun, ChromIoError> {
        let idx = IndexedMzmlReader::new(reader).map_err(map_ms_core_err)?;
        build_run_from_indexed_reader(idx, PdaFallbackSource::None, raw_sha256, eic_targets, limits)
    }

    /// Fast bounded XML streaming scan-header indexer for `.mzML` files on disk.
    /// Skips decoding `<binary>` base64/zlib payloads and skips PDA spectra (`MS:1000804`/`MS:1000806`).
    pub fn list_ms_scans_from_file(
        &self,
        path: &Path,
        limits: &IoLimits,
    ) -> Result<Vec<MsScanHeader>, ChromIoError> {
        let file = File::open(path).map_err(ChromIoError::Io)?;
        let reader = BufReader::with_capacity(64 * 1024, file);
        list_ms_scans_from_bufread(reader, limits)
    }

    /// Fast bounded XML streaming scan-header indexer for in-memory `.mzML` bytes.
    /// Skips decoding `<binary>` base64/zlib payloads and skips PDA spectra (`MS:1000804`/`MS:1000806`).
    pub fn list_ms_scans_from_bytes(
        &self,
        bytes: &[u8],
        limits: &IoLimits,
    ) -> Result<Vec<MsScanHeader>, ChromIoError> {
        if bytes.len() > limits.max_file_bytes {
            return Err(ChromIoError::DecompressionBomb(format!(
                "mzML size {} exceeds max_file_bytes {}",
                bytes.len(),
                limits.max_file_bytes
            )));
        }
        let reader = BufReader::new(Cursor::new(bytes));
        list_ms_scans_from_bufread(reader, limits)
    }

    /// Decode a single MS1 or MS2 spectrum by 0-based `<spectrum>` index from a file on disk,
    /// supporting Zstandard transcoding, broken-index stripping fallback, precursor isolation
    /// target / collision energy extraction, and top-`max_peaks` truncation.
    pub fn read_ms_spectrum_from_file(
        &self,
        path: &Path,
        scan_index: usize,
        max_peaks: usize,
        limits: &IoLimits,
    ) -> Result<MsSpectrumView, ChromIoError> {
        let meta = std::fs::metadata(path).map_err(ChromIoError::Io)?;
        let file_len = meta.len();
        let has_zstd = file_contains_zstd(path)?;
        if has_zstd {
            if file_len > limits.max_file_bytes as u64 {
                return Err(ChromIoError::DecompressionBomb(format!(
                    "Zstd mzML size {file_len} exceeds max_file_bytes {}",
                    limits.max_file_bytes
                )));
            }
            let bytes = std::fs::read(path).map_err(ChromIoError::Io)?;
            return self.read_ms_spectrum_from_bytes(&bytes, scan_index, max_peaks, limits);
        }

        let first = IndexedMzmlReader::open(path)
            .map_err(map_ms_core_err)
            .and_then(|mut idx| idx.read_spectrum_by_index(scan_index).map_err(map_ms_core_err));

        let spec = match first {
            Ok(s) => s,
            Err(err) if is_broken_index_error(&err) && file_len <= limits.max_file_bytes as u64 => {
                let bytes = std::fs::read(path).map_err(ChromIoError::Io)?;
                if let Some(stripped) = strip_indexed_mzml_wrapper(&bytes) {
                    let mut idx =
                        IndexedMzmlReader::new(Cursor::new(stripped)).map_err(map_ms_core_err)?;
                    idx.read_spectrum_by_index(scan_index)
                        .map_err(map_ms_core_err)?
                } else {
                    return Err(err);
                }
            }
            Err(err) => return Err(err),
        };

        let (iso_mz, ce_ev) = if spec.ms_level >= 2 || spec.precursor_mz.is_some() {
            extract_ms2_extras_from_file(path, scan_index).unwrap_or((None, None))
        } else {
            (None, None)
        };

        build_spectrum_view(spec, scan_index, iso_mz, ce_ev, max_peaks)
    }

    /// Decode a single MS1 or MS2 spectrum by 0-based `<spectrum>` index from in-memory bytes,
    /// supporting Zstandard transcoding, broken-index stripping fallback, precursor isolation
    /// target / collision energy extraction, and top-`max_peaks` truncation.
    pub fn read_ms_spectrum_from_bytes(
        &self,
        bytes: &[u8],
        scan_index: usize,
        max_peaks: usize,
        limits: &IoLimits,
    ) -> Result<MsSpectrumView, ChromIoError> {
        if bytes.len() > limits.max_file_bytes {
            return Err(ChromIoError::DecompressionBomb(format!(
                "mzML size {} exceeds max_file_bytes {}",
                bytes.len(),
                limits.max_file_bytes
            )));
        }
        let transcoded = transcode_zstd_mzml_if_needed(bytes, limits)?;
        let active: &[u8] = transcoded.as_deref().unwrap_or(bytes);

        let first = IndexedMzmlReader::new(Cursor::new(active))
            .map_err(map_ms_core_err)
            .and_then(|mut idx| idx.read_spectrum_by_index(scan_index).map_err(map_ms_core_err));

        let spec = match first {
            Ok(s) => s,
            Err(err) if is_broken_index_error(&err) => {
                if let Some(stripped) = strip_indexed_mzml_wrapper(active) {
                    let mut idx =
                        IndexedMzmlReader::new(Cursor::new(stripped)).map_err(map_ms_core_err)?;
                    idx.read_spectrum_by_index(scan_index)
                        .map_err(map_ms_core_err)?
                } else {
                    return Err(err);
                }
            }
            Err(err) => return Err(err),
        };

        let (iso_mz, ce_ev) = if spec.ms_level >= 2 || spec.precursor_mz.is_some() {
            extract_ms2_extras_from_bufread(BufReader::new(Cursor::new(active)), scan_index)
                .unwrap_or((None, None))
        } else {
            (None, None)
        };

        build_spectrum_view(spec, scan_index, iso_mz, ce_ev, max_peaks)
    }

    /// Dynamically extract an MS1 Extracted Ion Chromatogram (EIC) at `target_mz +/- ppm_tol`
    /// from an `.mzML` file on disk (supporting Zstandard transcoding and broken-index fallback).
    pub fn extract_eic_channel_from_file(
        &self,
        path: &Path,
        target_mz: f64,
        ppm_tol: f64,
        limits: &IoLimits,
    ) -> Result<ChromChannel, ChromIoError> {
        validate_eic_params(target_mz, ppm_tol)?;
        let meta = std::fs::metadata(path).map_err(ChromIoError::Io)?;
        let file_len = meta.len();
        if file_contains_zstd(path)? {
            if file_len > limits.max_file_bytes as u64 {
                return Err(ChromIoError::DecompressionBomb(format!(
                    "Zstd mzML size {file_len} exceeds max_file_bytes {}",
                    limits.max_file_bytes
                )));
            }
            let bytes = std::fs::read(path).map_err(ChromIoError::Io)?;
            return self.extract_eic_channel_from_bytes(&bytes, target_mz, ppm_tol, limits);
        }

        let first = IndexedMzmlReader::open(path)
            .map_err(map_ms_core_err)
            .and_then(|mut idx| match idx.extract_eic(target_mz, ppm_tol) {
                Ok(t) => Ok((t.rt_min, t.intensities)),
                Err(e) if is_mixed_pda_eic_error(&e) => {
                    let scans = self.list_ms_scans_from_file(path, limits)?;
                    extract_eic_for_ms1_scans(&mut idx, &scans, target_mz, ppm_tol, limits)
                }
                Err(e) => Err(map_ms_core_err(e)),
            });

        let (rt_min, intensities) = match first {
            Ok(pair) => pair,
            Err(err) if is_broken_index_error(&err) && file_len <= limits.max_file_bytes as u64 => {
                let bytes = std::fs::read(path).map_err(ChromIoError::Io)?;
                if let Some(stripped) = strip_indexed_mzml_wrapper(&bytes) {
                    let mut idx =
                        IndexedMzmlReader::new(Cursor::new(stripped)).map_err(map_ms_core_err)?;
                    match idx.extract_eic(target_mz, ppm_tol) {
                        Ok(t) => (t.rt_min, t.intensities),
                        Err(e) if is_mixed_pda_eic_error(&e) => {
                            let scans = self.list_ms_scans_from_bytes(stripped, limits)?;
                            extract_eic_for_ms1_scans(&mut idx, &scans, target_mz, ppm_tol, limits)?
                        }
                        Err(e) => return Err(map_ms_core_err(e)),
                    }
                } else {
                    return Err(err);
                }
            }
            Err(err) => return Err(err),
        };

        eic_pairs_to_channel(rt_min, intensities, target_mz, ppm_tol, limits)
    }

    /// Dynamically extract an MS1 Extracted Ion Chromatogram (EIC) at `target_mz +/- ppm_tol`
    /// from in-memory `.mzML` bytes (supporting Zstandard transcoding and broken-index fallback).
    pub fn extract_eic_channel_from_bytes(
        &self,
        bytes: &[u8],
        target_mz: f64,
        ppm_tol: f64,
        limits: &IoLimits,
    ) -> Result<ChromChannel, ChromIoError> {
        validate_eic_params(target_mz, ppm_tol)?;
        if bytes.len() > limits.max_file_bytes {
            return Err(ChromIoError::DecompressionBomb(format!(
                "mzML size {} exceeds max_file_bytes {}",
                bytes.len(),
                limits.max_file_bytes
            )));
        }
        let transcoded = transcode_zstd_mzml_if_needed(bytes, limits)?;
        let active: &[u8] = transcoded.as_deref().unwrap_or(bytes);

        let first = IndexedMzmlReader::new(Cursor::new(active))
            .map_err(map_ms_core_err)
            .and_then(|mut idx| match idx.extract_eic(target_mz, ppm_tol) {
                Ok(t) => Ok((t.rt_min, t.intensities)),
                Err(e) if is_mixed_pda_eic_error(&e) => {
                    let scans = self.list_ms_scans_from_bytes(active, limits)?;
                    extract_eic_for_ms1_scans(&mut idx, &scans, target_mz, ppm_tol, limits)
                }
                Err(e) => Err(map_ms_core_err(e)),
            });

        let (rt_min, intensities) = match first {
            Ok(pair) => pair,
            Err(err) if is_broken_index_error(&err) => {
                if let Some(stripped) = strip_indexed_mzml_wrapper(active) {
                    let mut idx =
                        IndexedMzmlReader::new(Cursor::new(stripped)).map_err(map_ms_core_err)?;
                    match idx.extract_eic(target_mz, ppm_tol) {
                        Ok(t) => (t.rt_min, t.intensities),
                        Err(e) if is_mixed_pda_eic_error(&e) => {
                            let scans = self.list_ms_scans_from_bytes(stripped, limits)?;
                            extract_eic_for_ms1_scans(&mut idx, &scans, target_mz, ppm_tol, limits)?
                        }
                        Err(e) => return Err(map_ms_core_err(e)),
                    }
                } else {
                    return Err(err);
                }
            }
            Err(err) => return Err(err),
        };

        eic_pairs_to_channel(rt_min, intensities, target_mz, ppm_tol, limits)
    }
}

/// Parse a neutral elemental formula, compute exact monoisotopic & average molecular weights,
/// generate standard ESI+ (`[M+H]+`, `[M+Na]+`, `[M+NH4]+`, `[M+K]+`, `[M+2H]2+`) and ESI-
/// (`[M-H]-`, `[M+Cl]-`, `[M+HCOO]-`, `[M-2H]2-`) adduct tables, simulate the M0..M+4 theoretical
/// isotope envelope for the chosen adduct (default `[M+H]+`), and optionally score the live HRMS
/// match against an observed [`MsSpectrumView`] within `+/- tol_ppm`.
pub fn analyze_formula_and_match_spectrum(
    formula: &str,
    adduct_name: Option<&str>,
    spectrum: Option<&MsSpectrumView>,
    tol_ppm: f64,
) -> Result<FormulaAdductReport, ChromIoError> {
    if !tol_ppm.is_finite() || tol_ppm <= 0.0 || tol_ppm > 5000.0 {
        return Err(ChromIoError::InvalidXml(format!(
            "tol_ppm must be finite in (0, 5000], got {tol_ppm}"
        )));
    }
    let parsed = parse_formula(formula)
        .map_err(|e| ChromIoError::InvalidXml(format!("invalid chemical formula '{formula}': {e}")))?;
    if parsed.is_empty() {
        return Err(ChromIoError::InvalidXml(
            "chemical formula must contain at least one atom".into(),
        ));
    }

    let normalized_hill = format_formula_hill(&parsed);
    let exact_mass = exact_monoisotopic_mass(&parsed);
    let avg_mw = average_molecular_weight(&parsed);

    let mut adducts: Vec<EsiAdductIon> = Vec::with_capacity(9);

    // Helper for ion formula construction
    let add_form = |base: &ElementalFormula, extra: &str| -> Result<ElementalFormula, ChromIoError> {
        let delta = parse_formula(extra).map_err(|e| ChromIoError::InvalidXml(e.to_string()))?;
        base.checked_add(&delta)
            .map_err(|e| ChromIoError::InvalidXml(e.to_string()))
    };
    let sub_form = |base: &ElementalFormula, drop: &str| -> Option<ElementalFormula> {
        let delta = parse_formula(drop).ok()?;
        base.checked_sub(&delta).ok()
    };

    // ESI+ adducts
    if let Ok(f_mh) = add_form(&parsed, "H") {
        adducts.push(EsiAdductIon {
            name: "[M+H]+".into(),
            polarity: "positive".into(),
            charge: 1,
            theoretical_mz: exact_mass + PROTON_MASS_DA,
            formula: format_formula_hill(&f_mh),
        });
    }
    if let Ok(f_mna) = add_form(&parsed, "Na") {
        adducts.push(EsiAdductIon {
            name: "[M+Na]+".into(),
            polarity: "positive".into(),
            charge: 1,
            theoretical_mz: exact_mass + SODIUM_ION_MASS_DA,
            formula: format_formula_hill(&f_mna),
        });
    }
    if let Ok(f_nh4) = add_form(&parsed, "NH4") {
        adducts.push(EsiAdductIon {
            name: "[M+NH4]+".into(),
            polarity: "positive".into(),
            charge: 1,
            theoretical_mz: exact_monoisotopic_mass(&f_nh4) - ELECTRON_MASS_DA,
            formula: format_formula_hill(&f_nh4),
        });
    }
    if let Ok(f_k) = add_form(&parsed, "K") {
        adducts.push(EsiAdductIon {
            name: "[M+K]+".into(),
            polarity: "positive".into(),
            charge: 1,
            theoretical_mz: exact_monoisotopic_mass(&f_k) - ELECTRON_MASS_DA,
            formula: format_formula_hill(&f_k),
        });
    }
    if let Ok(f_m2h) = add_form(&parsed, "H2") {
        adducts.push(EsiAdductIon {
            name: "[M+2H]2+".into(),
            polarity: "positive".into(),
            charge: 2,
            theoretical_mz: (exact_mass + 2.0 * PROTON_MASS_DA) / 2.0,
            formula: format_formula_hill(&f_m2h),
        });
    }

    // ESI- adducts
    if parsed.count(Element::H) >= 1
        && let Some(f_mh_neg) = sub_form(&parsed, "H")
    {
        adducts.push(EsiAdductIon {
            name: "[M-H]-".into(),
            polarity: "negative".into(),
            charge: -1,
            theoretical_mz: exact_mass - PROTON_MASS_DA,
            formula: format_formula_hill(&f_mh_neg),
        });
    }
    if let Ok(f_cl) = add_form(&parsed, "Cl") {
        adducts.push(EsiAdductIon {
            name: "[M+Cl]-".into(),
            polarity: "negative".into(),
            charge: -1,
            theoretical_mz: exact_monoisotopic_mass(&f_cl) + ELECTRON_MASS_DA,
            formula: format_formula_hill(&f_cl),
        });
    }
    if let Ok(f_hcoo) = add_form(&parsed, "CHO2") {
        adducts.push(EsiAdductIon {
            name: "[M+HCOO]-".into(),
            polarity: "negative".into(),
            charge: -1,
            theoretical_mz: exact_monoisotopic_mass(&f_hcoo) + ELECTRON_MASS_DA,
            formula: format_formula_hill(&f_hcoo),
        });
    }
    if parsed.count(Element::H) >= 2
        && let Some(f_m2h_neg) = sub_form(&parsed, "H2")
    {
        adducts.push(EsiAdductIon {
            name: "[M-2H]2-".into(),
            polarity: "negative".into(),
            charge: -2,
            theoretical_mz: (exact_mass - 2.0 * PROTON_MASS_DA) / 2.0,
            formula: format_formula_hill(&f_m2h_neg),
        });
    }

    let requested = adduct_name.map(str::trim).filter(|s| !s.is_empty()).unwrap_or("[M+H]+");
    let selected = adducts
        .iter()
        .find(|a| a.name.eq_ignore_ascii_case(requested))
        .ok_or_else(|| {
            ChromIoError::InvalidXml(format!(
                "unsupported or chemically invalid adduct '{requested}' for formula '{normalized_hill}'"
            ))
        })?;

    let isotope_envelope = simulate_adduct_isotope_envelope(&parsed, &selected.name)?;

    let (matched_adduct, hrms_match) = if let Some(view) = spectrum {
        let pol = match view.header.polarity.to_ascii_lowercase().as_str() {
            "positive" => Polarity::Positive,
            "negative" => Polarity::Negative,
            _ => Polarity::Unknown,
        };
        let repr = match view.header.representation.to_ascii_lowercase().as_str() {
            "centroid" => SpectrumRepresentation::Centroid,
            "profile" => SpectrumRepresentation::Profile,
            _ => SpectrumRepresentation::Unknown,
        };
        let ms_spec = MsSpectrum {
            id: view.header.id.clone(),
            index: view.header.index,
            ms_level: view.header.ms_level,
            retention_time_min: view.header.retention_time_min,
            polarity: pol,
            representation: repr,
            tic: view.header.tic,
            base_peak_mz: view.header.base_peak_mz,
            base_peak_intensity: view.header.base_peak_intensity,
            precursor_mz: view.header.precursor_mz,
            mz: view.mz.clone(),
            intensities: view.intensities.clone(),
        };
        let report = match_hrms_isotope_envelope(&ms_spec, &isotope_envelope, tol_ppm);
        (Some(selected.name.clone()), Some(report))
    } else {
        (Some(selected.name.clone()), None)
    };

    Ok(FormulaAdductReport {
        input_formula: formula.to_string(),
        normalized_hill,
        exact_monoisotopic_mass: exact_mass,
        average_mw: avg_mw,
        adducts,
        isotope_envelope,
        matched_adduct,
        hrms_match,
    })
}

fn simulate_adduct_isotope_envelope(
    neutral: &ElementalFormula,
    adduct_name: &str,
) -> Result<Vec<(f64, f64)>, ChromIoError> {
    let map_err = |e: osi_ms_core::AdductomeError| ChromIoError::InvalidXml(e.to_string());
    match adduct_name {
        "[M+H]+" => {
            let peaks =
                simulate_isotope_envelope(neutral, EsiChargeState::Protonated(1), 4).map_err(map_err)?;
            Ok(isotope_envelope_to_mzml_pairs(&peaks))
        }
        "[M+Na]+" => {
            let peaks =
                simulate_isotope_envelope(neutral, EsiChargeState::Sodiated, 4).map_err(map_err)?;
            Ok(isotope_envelope_to_mzml_pairs(&peaks))
        }
        "[M+2H]2+" => {
            let peaks =
                simulate_isotope_envelope(neutral, EsiChargeState::Protonated(2), 4).map_err(map_err)?;
            Ok(isotope_envelope_to_mzml_pairs(&peaks))
        }
        "[M-H]-" => {
            let peaks =
                simulate_isotope_envelope(neutral, EsiChargeState::Deprotonated, 4).map_err(map_err)?;
            Ok(isotope_envelope_to_mzml_pairs(&peaks))
        }
        "[M+NH4]+" => {
            let ion_f = neutral
                .checked_add(&parse_formula("NH4").map_err(map_err)?)
                .map_err(map_err)?;
            let peaks =
                simulate_isotope_envelope(&ion_f, EsiChargeState::Neutral, 4).map_err(map_err)?;
            Ok(peaks
                .into_iter()
                .map(|p| (p.mz - ELECTRON_MASS_DA, p.relative_intensity))
                .collect())
        }
        "[M+K]+" => {
            let ion_f = neutral
                .checked_add(&parse_formula("K").map_err(map_err)?)
                .map_err(map_err)?;
            let peaks =
                simulate_isotope_envelope(&ion_f, EsiChargeState::Neutral, 4).map_err(map_err)?;
            Ok(peaks
                .into_iter()
                .map(|p| (p.mz - ELECTRON_MASS_DA, p.relative_intensity))
                .collect())
        }
        "[M+Cl]-" => {
            let ion_f = neutral
                .checked_add(&parse_formula("Cl").map_err(map_err)?)
                .map_err(map_err)?;
            let peaks =
                simulate_isotope_envelope(&ion_f, EsiChargeState::Neutral, 4).map_err(map_err)?;
            Ok(peaks
                .into_iter()
                .map(|p| (p.mz + ELECTRON_MASS_DA, p.relative_intensity))
                .collect())
        }
        "[M+HCOO]-" => {
            let ion_f = neutral
                .checked_add(&parse_formula("CHO2").map_err(map_err)?)
                .map_err(map_err)?;
            let peaks =
                simulate_isotope_envelope(&ion_f, EsiChargeState::Neutral, 4).map_err(map_err)?;
            Ok(peaks
                .into_iter()
                .map(|p| (p.mz + ELECTRON_MASS_DA, p.relative_intensity))
                .collect())
        }
        "[M-2H]2-" => {
            let ion_f = neutral
                .checked_sub(&parse_formula("H2").map_err(map_err)?)
                .map_err(map_err)?;
            let peaks =
                simulate_isotope_envelope(&ion_f, EsiChargeState::Neutral, 4).map_err(map_err)?;
            Ok(peaks
                .into_iter()
                .map(|p| ((p.mz + 2.0 * ELECTRON_MASS_DA) / 2.0, p.relative_intensity))
                .collect())
        }
        other => Err(ChromIoError::InvalidXml(format!(
            "unsupported adduct '{other}'"
        ))),
    }
}

fn is_mixed_pda_eic_error(err: &MsCoreError) -> bool {
    let msg = err.to_string().to_ascii_lowercase();
    msg.contains("mismatched m/z (0)") || msg.contains("pda") || msg.contains("wavelength")
}

/// Extract an MS1 EIC strictly over MS1 scan indices from `list_ms_scans` (skipping `MS:1000804`
/// PDA electromagnetic radiation spectra that lack an `m/z` array).
fn extract_eic_for_ms1_scans<R: Read + Seek>(
    idx: &mut IndexedMzmlReader<R>,
    scans: &[MsScanHeader],
    target_mz: f64,
    ppm_tol: f64,
    limits: &IoLimits,
) -> Result<(Vec<f64>, Vec<f64>), ChromIoError> {
    let half_da = target_mz * ppm_tol * 1e-6;
    let lo = target_mz - half_da;
    let hi = target_mz + half_da;
    let mut rt_min = Vec::new();
    let mut intensities = Vec::new();

    for hdr in scans.iter().filter(|s| s.ms_level == 1) {
        if rt_min.len() >= limits.max_points_per_channel {
            return Err(ChromIoError::DecompressionBomb(format!(
                "extracted EIC length exceeds limit {}",
                limits.max_points_per_channel
            )));
        }
        let spec = idx
            .read_spectrum_by_index(hdr.index)
            .map_err(map_ms_core_err)?;
        let n = spec.mz.len().min(spec.intensities.len());
        let mut sum = 0.0_f64;
        for i in 0..n {
            let m = spec.mz[i];
            let v = spec.intensities[i];
            if m >= lo && m <= hi && v.is_finite() && v >= 0.0 {
                sum += v;
            }
        }
        rt_min.push(if spec.retention_time_min.is_finite() {
            spec.retention_time_min
        } else {
            hdr.retention_time_min
        });
        intensities.push(sum);
    }

    Ok((rt_min, intensities))
}

fn validate_eic_params(target_mz: f64, ppm_tol: f64) -> Result<(), ChromIoError> {
    if !target_mz.is_finite() || target_mz <= 0.0 {
        return Err(ChromIoError::InvalidXml(format!(
            "EIC target_mz must be finite and > 0, got {target_mz}"
        )));
    }
    if !ppm_tol.is_finite() || ppm_tol <= 0.0 || ppm_tol > 5000.0 {
        return Err(ChromIoError::InvalidXml(format!(
            "EIC ppm_tol must be finite in (0, 5000], got {ppm_tol}"
        )));
    }
    Ok(())
}

fn eic_pairs_to_channel(
    rt_min: Vec<f64>,
    intensities: Vec<f64>,
    target_mz: f64,
    ppm_tol: f64,
    limits: &IoLimits,
) -> Result<ChromChannel, ChromIoError> {
    if rt_min.len() != intensities.len() {
        return Err(ChromIoError::InvalidXml(format!(
            "extracted EIC time len ({}) != intensity len ({})",
            rt_min.len(),
            intensities.len()
        )));
    }
    if rt_min.len() > limits.max_points_per_channel {
        return Err(ChromIoError::DecompressionBomb(format!(
            "extracted EIC length {} exceeds limit {}",
            rt_min.len(),
            limits.max_points_per_channel
        )));
    }
    let ch = ChromChannel {
        id: format!("eic_{target_mz:.4}"),
        name: format!("EIC m/z {target_mz:.4} (+/- {ppm_tol:.1} ppm)"),
        kind: ChannelKind::Eic { target_mz, ppm_tol },
        x_unit: AxisUnit::Minutes,
        y_unit: "counts".into(),
        x: rt_min,
        y: intensities,
        pda: None,
    };
    ch.validate_finite()?;
    Ok(ch)
}

fn build_spectrum_view(
    spec: MsSpectrum,
    scan_index: usize,
    isolation_window_target_mz: Option<f64>,
    collision_energy_ev: Option<f64>,
    max_peaks: usize,
) -> Result<MsSpectrumView, ChromIoError> {
    let n = spec.mz.len().min(spec.intensities.len());
    for i in 0..n {
        if !spec.mz[i].is_finite() {
            return Err(ChromIoError::NonFiniteData {
                field: format!("spectrum[{scan_index}].mz"),
                index: i,
            });
        }
        if !spec.intensities[i].is_finite() {
            return Err(ChromIoError::NonFiniteData {
                field: format!("spectrum[{scan_index}].intensities"),
                index: i,
            });
        }
    }

    let polarity = match spec.polarity {
        Polarity::Positive => "positive".to_string(),
        Polarity::Negative => "negative".to_string(),
        Polarity::Unknown => "unknown".to_string(),
    };
    let representation = match spec.representation {
        SpectrumRepresentation::Centroid => "centroid".to_string(),
        SpectrumRepresentation::Profile => "profile".to_string(),
        SpectrumRepresentation::Unknown => "unknown".to_string(),
    };

    let tic = if spec.tic.is_finite() && spec.tic > 0.0 {
        spec.tic
    } else {
        spec.intensities[..n]
            .iter()
            .copied()
            .filter(|v| *v >= 0.0)
            .sum()
    };

    let (base_peak_mz, base_peak_intensity) = match (spec.base_peak_mz, spec.base_peak_intensity) {
        (Some(mz), Some(inten)) if mz.is_finite() && inten.is_finite() => (Some(mz), Some(inten)),
        _ => {
            let mut best_i: Option<usize> = None;
            let mut best_v = f64::NEG_INFINITY;
            for (i, &val) in spec.intensities.iter().enumerate().take(n) {
                if val > best_v {
                    best_v = val;
                    best_i = Some(i);
                }
            }
            match best_i {
                Some(i) => (Some(spec.mz[i]), Some(spec.intensities[i])),
                None => (None, None),
            }
        }
    };

    let header = MsScanHeader {
        index: scan_index,
        id: spec.id,
        ms_level: spec.ms_level,
        retention_time_min: if spec.retention_time_min.is_finite() {
            spec.retention_time_min
        } else {
            0.0
        },
        polarity,
        representation,
        tic,
        base_peak_mz,
        base_peak_intensity,
        precursor_mz: spec.precursor_mz.filter(|v| v.is_finite()),
        isolation_window_target_mz: isolation_window_target_mz.filter(|v| v.is_finite()),
        collision_energy_ev: collision_energy_ev.filter(|v| v.is_finite()),
    };

    let truncated = n > max_peaks;
    let (mz, intensities) = if !truncated {
        (spec.mz[..n].to_vec(), spec.intensities[..n].to_vec())
    } else if max_peaks == 0 {
        (Vec::new(), Vec::new())
    } else {
        let mut indices: Vec<usize> = (0..n).collect();
        indices.select_nth_unstable_by(max_peaks - 1, |&a, &b| {
            spec.intensities[b]
                .total_cmp(&spec.intensities[a])
                .then_with(|| spec.mz[a].total_cmp(&spec.mz[b]))
        });
        indices.truncate(max_peaks);
        indices.sort_unstable_by(|&a, &b| spec.mz[a].total_cmp(&spec.mz[b]));
        let mut out_mz = Vec::with_capacity(indices.len());
        let mut out_int = Vec::with_capacity(indices.len());
        for i in indices {
            out_mz.push(spec.mz[i]);
            out_int.push(spec.intensities[i]);
        }
        (out_mz, out_int)
    };

    Ok(MsSpectrumView {
        header,
        mz,
        intensities,
        total_peaks: n,
        truncated,
    })
}

/// Fast bounded streaming XML scan-header indexer that skips `<binary>...</binary>` payloads
/// without decoding base64/zlib and skips PDA spectra (`MS:1000804`/`MS:1000806`/`MS:1000617`).
fn list_ms_scans_from_bufread<R: BufRead>(
    mut reader: R,
    limits: &IoLimits,
) -> Result<Vec<MsScanHeader>, ChromIoError> {
    let max_scans = limits.max_points_per_channel.min(osi_ms_core::MAX_SPECTRA);
    let mut headers: Vec<MsScanHeader> = Vec::new();
    let mut param_groups: HashMap<String, String> = HashMap::new();

    let mut in_param_group = false;
    let mut pg_id = String::new();
    let mut pg_buf = String::new();

    let mut in_spectrum = false;
    let mut in_binary = false;
    let mut seq_idx: usize = 0;
    let mut spec_buf = String::with_capacity(2048);

    let mut tag_buf = Vec::<u8>::with_capacity(512);
    let mut read_buf = Vec::<u8>::with_capacity(4096);

    loop {
        read_buf.clear();
        let n = reader.read_until(b'>', &mut read_buf).map_err(ChromIoError::Io)?;
        if n == 0 {
            break;
        }
        // Only inspect tag slice starting from `<` if present; skip raw binary text before `</binary>`
        if in_binary {
            if ends_with_bytes(&read_buf, b"</binary>") {
                in_binary = false;
            }
            continue;
        }

        let Some(lt_pos) = read_buf.iter().rposition(|&b| b == b'<') else {
            continue;
        };
        tag_buf.clear();
        tag_buf.extend_from_slice(&read_buf[lt_pos..]);
        let Ok(tag) = std::str::from_utf8(&tag_buf) else {
            continue;
        };

        if in_param_group {
            if tag.starts_with("</referenceableParamGroup") {
                param_groups.insert(pg_id.clone(), pg_buf.clone());
                pg_id.clear();
                pg_buf.clear();
                in_param_group = false;
            } else if pg_buf.len() < 16 * 1024 {
                pg_buf.push_str(tag);
            }
            continue;
        }

        if !in_spectrum {
            if let Some(rest) = tag.strip_prefix("<referenceableParamGroup")
                && rest.as_bytes().first().is_some_and(|b| matches!(b, b' ' | b'\t' | b'\r' | b'\n'))
                && !tag.trim_end().ends_with("/>")
            {
                if let Some(id) = extract_xml_attr(tag, "id") {
                    pg_id.clear();
                    pg_id.push_str(id);
                    pg_buf.clear();
                    in_param_group = true;
                }
            } else if tag.starts_with("<spectrum ") || tag == "<spectrum>" {
                if seq_idx >= max_scans {
                    return Err(ChromIoError::DecompressionBomb(format!(
                        "mzML spectrum count exceeded limit {max_scans}"
                    )));
                }
                in_spectrum = true;
                spec_buf.clear();
                spec_buf.push_str(tag);
            }
            continue;
        }

        // Inside `<spectrum ...> ... </spectrum>`
        if tag.starts_with("<binary")
            && !tag.starts_with("<binaryDataArray")
            && !tag.ends_with("/>")
        {
            in_binary = true;
            continue;
        }
        if tag.starts_with("</spectrum>") {
            if let Some(hdr) = parse_ms_scan_header(&spec_buf, seq_idx, &param_groups) {
                headers.push(hdr);
            }
            seq_idx += 1;
            in_spectrum = false;
            spec_buf.clear();
            continue;
        }
        if spec_buf.len() < 64 * 1024 {
            spec_buf.push_str(tag);
        }
    }

    Ok(headers)
}

fn ends_with_bytes(haystack: &[u8], suffix: &[u8]) -> bool {
    haystack.len() >= suffix.len() && &haystack[haystack.len() - suffix.len()..] == suffix
}

fn parse_ms_scan_header(
    block: &str,
    seq_idx: usize,
    param_groups: &HashMap<String, String>,
) -> Option<MsScanHeader> {
    // Expand any <referenceableParamGroupRef> tags inside this spectrum header
    let mut expanded = String::new();
    let mut rpos = 0usize;
    while let Some(rel) = block[rpos..].find("<referenceableParamGroupRef") {
        let s = rpos + rel;
        let Some(gt) = block[s..].find('>') else {
            break;
        };
        let tag = &block[s..=s + gt];
        if let Some(ref_id) = extract_xml_attr(tag, "ref")
            && let Some(pg) = param_groups.get(ref_id)
        {
            expanded.push_str(pg);
        }
        rpos = s + gt + 1;
    }

    let combined = if expanded.is_empty() {
        None
    } else {
        Some(format!("{block}{expanded}"))
    };
    let text = combined.as_deref().unwrap_or(block);

    // Skip PDA / electromagnetic radiation / wavelength spectra
    if text.contains("MS:1000804") || text.contains("MS:1000806") || text.contains("MS:1000617") {
        return None;
    }

    let open_end = block.find('>').unwrap_or(block.len());
    let open_tag = &block[..open_end];
    let id = extract_xml_attr(open_tag, "id")
        .filter(|s| !s.trim().is_empty())
        .map(ToString::to_string)
        .unwrap_or_else(|| format!("scan={}", seq_idx + 1));

    let ms_level = extract_cv_value_u8(text, "MS:1000511").unwrap_or_else(|| {
        if text.contains("MS:1000580") || text.contains("MS:1000744") {
            2
        } else {
            1
        }
    });
    let retention_time_min = extract_scan_start_time_min(text).unwrap_or(0.0);
    let polarity = if text.contains("MS:1000130") {
        "positive"
    } else if text.contains("MS:1000129") {
        "negative"
    } else {
        "unknown"
    }
    .to_string();
    let representation = if text.contains("MS:1000127") {
        "centroid"
    } else if text.contains("MS:1000128") {
        "profile"
    } else {
        "unknown"
    }
    .to_string();

    let tic = extract_cv_value_f64(text, "MS:1000285").unwrap_or(0.0);
    let base_peak_mz = extract_cv_value_f64(text, "MS:1000504");
    let base_peak_intensity = extract_cv_value_f64(text, "MS:1000505");
    let precursor_mz = extract_cv_value_f64(text, "MS:1000744");
    let isolation_window_target_mz = extract_cv_value_f64(text, "MS:1000827");
    let collision_energy_ev = extract_cv_value_f64(text, "MS:1000045");

    Some(MsScanHeader {
        index: seq_idx,
        id,
        ms_level,
        retention_time_min,
        polarity,
        representation,
        tic,
        base_peak_mz,
        base_peak_intensity,
        precursor_mz,
        isolation_window_target_mz,
        collision_energy_ev,
    })
}

fn extract_cv_value_f64(block: &str, accession: &str) -> Option<f64> {
    let idx = block.find(accession)?;
    let start = block[..idx].rfind('<')?;
    let end = idx + block[idx..].find('>')?;
    let tag = &block[start..=end];
    let val: f64 = extract_xml_attr(tag, "value")?.trim().parse().ok()?;
    val.is_finite().then_some(val)
}

fn extract_cv_value_u8(block: &str, accession: &str) -> Option<u8> {
    let idx = block.find(accession)?;
    let start = block[..idx].rfind('<')?;
    let end = idx + block[idx..].find('>')?;
    let tag = &block[start..=end];
    extract_xml_attr(tag, "value")?.trim().parse::<u8>().ok()
}

fn extract_ms2_extras_from_file(
    path: &Path,
    scan_index: usize,
) -> Result<(Option<f64>, Option<f64>), ChromIoError> {
    let file = File::open(path).map_err(ChromIoError::Io)?;
    extract_ms2_extras_from_bufread(BufReader::with_capacity(64 * 1024, file), scan_index)
}

fn extract_ms2_extras_from_bufread<R: BufRead>(
    mut reader: R,
    target_index: usize,
) -> Result<(Option<f64>, Option<f64>), ChromIoError> {
    let mut seq_idx = 0usize;
    let mut in_target = false;
    let mut in_binary = false;
    let mut spec_buf = String::with_capacity(2048);
    let mut read_buf = Vec::<u8>::with_capacity(4096);

    loop {
        read_buf.clear();
        let n = reader.read_until(b'>', &mut read_buf).map_err(ChromIoError::Io)?;
        if n == 0 {
            break;
        }
        if in_binary {
            if ends_with_bytes(&read_buf, b"</binary>") {
                in_binary = false;
            }
            continue;
        }
        let Some(lt_pos) = read_buf.iter().rposition(|&b| b == b'<') else {
            continue;
        };
        let Ok(tag) = std::str::from_utf8(&read_buf[lt_pos..]) else {
            continue;
        };
        if !in_target {
            if tag.starts_with("<spectrum ") || tag == "<spectrum>" {
                if seq_idx == target_index {
                    in_target = true;
                    spec_buf.push_str(tag);
                } else {
                    seq_idx += 1;
                }
            } else if tag.starts_with("<binary")
                && !tag.starts_with("<binaryDataArray")
                && !tag.ends_with("/>")
            {
                in_binary = true;
            }
            continue;
        }
        if tag.starts_with("<binaryDataArrayList") || tag.starts_with("</spectrum>") {
            let iso = extract_cv_value_f64(&spec_buf, "MS:1000827");
            let ce = extract_cv_value_f64(&spec_buf, "MS:1000045");
            return Ok((iso, ce));
        }
        if spec_buf.len() < 64 * 1024 {
            spec_buf.push_str(tag);
        }
    }
    Ok((None, None))
}

fn file_contains_zstd(path: &Path) -> Result<bool, ChromIoError> {
    let mut file = File::open(path).map_err(ChromIoError::Io)?;
    let mut buf = [0u8; 64 * 1024];
    let mut tail = [0u8; 16];
    let mut tail_len = 0usize;
    loop {
        let n = file.read(&mut buf).map_err(ChromIoError::Io)?;
        if n == 0 {
            break;
        }
        if contains_zstd_cv_param(&buf[..n]) {
            return Ok(true);
        }
        if tail_len > 0 {
            let mut bridge = [0u8; 32];
            let head_n = n.min(16);
            bridge[..tail_len].copy_from_slice(&tail[..tail_len]);
            bridge[tail_len..tail_len + head_n].copy_from_slice(&buf[..head_n]);
            if contains_zstd_cv_param(&bridge[..tail_len + head_n]) {
                return Ok(true);
            }
        }
        tail_len = n.min(16);
        tail[..tail_len].copy_from_slice(&buf[n - tail_len..n]);
    }
    Ok(false)
}

fn is_broken_index_error(err: &ChromIoError) -> bool {
    match err {
        ChromIoError::InvalidXml(msg) => {
            let l = msg.to_ascii_lowercase();
            l.contains("at offset")
                || l.contains("indexlist")
                || l.contains("expected <chromatogram>")
                || l.contains("expected <spectrum>")
        }
        _ => false,
    }
}

/// Strip outer `<indexedmzML>` / `<indexList>` wrapper so `osi-ms-core` falls back to
/// sequential scanning of the inner `<mzML ...>...</mzML>` document.
fn strip_indexed_mzml_wrapper(bytes: &[u8]) -> Option<&[u8]> {
    let start = find_subslice(bytes, b"<mzML")?;
    let end_tag = b"</mzML>";
    let rel_end = find_subslice(&bytes[start..], end_tag)?;
    let end = start + rel_end + end_tag.len();
    if start == 0 && end == bytes.len() {
        return None;
    }
    Some(&bytes[start..end])
}

fn find_subslice(haystack: &[u8], needle: &[u8]) -> Option<usize> {
    if needle.is_empty() || needle.len() > haystack.len() {
        return None;
    }
    haystack.windows(needle.len()).position(|w| w == needle)
}

fn stream_file_sha256_and_detect_zstd(path: &Path) -> Result<(String, bool), ChromIoError> {
    let mut file = File::open(path).map_err(ChromIoError::Io)?;
    let mut hasher = Sha256::new();
    let mut buf = [0u8; 64 * 1024];
    let mut tail = [0u8; 16];
    let mut tail_len = 0usize;
    let mut has_zstd = false;
    loop {
        let n = file.read(&mut buf).map_err(ChromIoError::Io)?;
        if n == 0 {
            break;
        }
        hasher.update(&buf[..n]);
        if !has_zstd {
            if contains_zstd_cv_param(&buf[..n]) {
                has_zstd = true;
            } else if tail_len > 0 {
                let mut bridge = [0u8; 32];
                let head_n = n.min(16);
                bridge[..tail_len].copy_from_slice(&tail[..tail_len]);
                bridge[tail_len..tail_len + head_n].copy_from_slice(&buf[..head_n]);
                if contains_zstd_cv_param(&bridge[..tail_len + head_n]) {
                    has_zstd = true;
                }
            }
            tail_len = n.min(16);
            tail[..tail_len].copy_from_slice(&buf[n - tail_len..n]);
        }
    }
    let digest = hasher.finalize();
    let mut hex = String::with_capacity(64);
    for b in digest {
        let _ = write!(&mut hex, "{b:02x}");
    }
    Ok((hex, has_zstd))
}

fn build_run_from_indexed_reader<R: Read + Seek>(
    mut idx: IndexedMzmlReader<R>,
    pda_fallback: PdaFallbackSource<'_>,
    raw_sha256: String,
    eic_targets: &[(f64, f64)],
    limits: &IoLimits,
) -> Result<ChromRun, ChromIoError> {
    let mut channels: Vec<ChromChannel> = Vec::new();

    // 1. Lazily decode each indexed <chromatogram> record on demand (skipping zero-length traces).
    let chrom_ids: Vec<String> = idx
        .list_chromatogram_ids()
        .into_iter()
        .map(ToString::to_string)
        .collect();
    for (c_idx, cid) in chrom_ids.into_iter().enumerate() {
        let trace = idx.read_chromatogram_by_id(&cid).map_err(map_ms_core_err)?;
        if trace.rt_min.is_empty() {
            continue;
        }
        channels.push(trace_to_channel(trace, c_idx, limits)?);
    }

    // 2. Stream MS1 spectra to extract requested EICs without loading all spectra into RAM.
    if idx.spectrum_count() > 0 {
        for &(target_mz, ppm_tol) in eic_targets {
            let eic = idx
                .extract_eic(target_mz, ppm_tol)
                .map_err(map_ms_core_err)?;
            if !eic.rt_min.is_empty() {
                if eic.rt_min.len() > limits.max_points_per_channel {
                    return Err(ChromIoError::DecompressionBomb(format!(
                        "mzML EIC length {} exceeds limit {}",
                        eic.rt_min.len(),
                        limits.max_points_per_channel
                    )));
                }
                channels.push(ChromChannel {
                    id: format!("eic_{target_mz:.4}"),
                    name: eic.id,
                    kind: ChannelKind::Eic { target_mz, ppm_tol },
                    x_unit: AxisUnit::Minutes,
                    y_unit: "counts".into(),
                    x: eic.rt_min,
                    y: eic.intensities,
                    pda: None,
                });
            }
        }

        // 3. Stream PDA absorption spectra (MS:1000806) into a 3D PDA matrix channel if present.
        let pda = idx.extract_pda_matrix().map_err(map_ms_core_err)?;
        if !pda.retention_times_min.is_empty() && !pda.wavelengths_nm.is_empty() {
            let n_t = pda.retention_times_min.len();
            let n_wl = pda.wavelengths_nm.len();
            if n_t > limits.max_points_per_channel {
                return Err(ChromIoError::DecompressionBomb(format!(
                    "mzML PDA scan count {n_t} exceeds limit {}",
                    limits.max_points_per_channel
                )));
            }
            let total_cells = n_t.checked_mul(n_wl).ok_or_else(|| {
                ChromIoError::DecompressionBomb("mzML PDA matrix cell count overflow".into())
            })?;
            if total_cells > limits.max_uncompressed_bytes / 8 {
                return Err(ChromIoError::DecompressionBomb(format!(
                    "mzML PDA matrix cells {total_cells} exceed memory limit {}",
                    limits.max_uncompressed_bytes / 8
                )));
            }
            if pda.absorbance_au.len() != total_cells {
                return Err(ChromIoError::InvalidXml(format!(
                    "mzML PDA absorbance len {} != {n_t} * {n_wl}",
                    pda.absorbance_au.len()
                )));
            }
            let mut rows = Vec::with_capacity(n_t);
            for t_idx in 0..n_t {
                let start = t_idx * n_wl;
                let end = start + n_wl;
                rows.push(pda.absorbance_au[start..end].to_vec());
            }
            channels.push(build_pda_channel(
                pda.retention_times_min,
                pda.wavelengths_nm,
                rows,
                "AU".to_string(),
            ));
        } else {
            let pda_opt = match pda_fallback {
                PdaFallbackSource::Bytes(raw) => extract_ms1000804_pda_from_bytes(raw, limits)?,
                PdaFallbackSource::FilePath(path) => {
                    let file_len = std::fs::metadata(path).map_err(ChromIoError::Io)?.len();
                    if file_len <= limits.max_file_bytes as u64 {
                        let mut file = File::open(path).map_err(ChromIoError::Io)?;
                        extract_ms1000804_pda_from_reader(&mut file, limits)?
                    } else {
                        None
                    }
                }
                PdaFallbackSource::None => None,
            };
            if let Some(pda_ch) = pda_opt {
                channels.push(pda_ch);
            }
        }
    }

    // 4. If no <chromatogram> or PDA/EIC traces existed, synthesize a streaming TIC from MS scans.
    // Prefer MS1 scans; fall back to all MS levels only if no MS1 scans exist. Allow negative RT.
    if channels.is_empty() && idx.spectrum_count() > 0 {
        let mut ms1_rt = Vec::new();
        let mut ms1_tic = Vec::new();
        let mut all_rt = Vec::new();
        let mut all_tic = Vec::new();
        for spec_res in idx.stream_spectra_in_rt_range(-1e9, 1e9) {
            let spec = spec_res.map_err(map_ms_core_err)?;
            if spec.retention_time_min.is_finite() {
                if all_rt.len() >= limits.max_points_per_channel {
                    return Err(ChromIoError::DecompressionBomb(format!(
                        "streamed mzML TIC length exceeds limit {}",
                        limits.max_points_per_channel
                    )));
                }
                let sum: f64 = spec
                    .intensities
                    .iter()
                    .copied()
                    .filter(|v| v.is_finite() && *v >= 0.0)
                    .sum();
                all_rt.push(spec.retention_time_min);
                all_tic.push(sum);
                if spec.ms_level == 1 {
                    ms1_rt.push(spec.retention_time_min);
                    ms1_tic.push(sum);
                }
            }
        }
        let (rt_min, tic) = if !ms1_rt.is_empty() {
            (ms1_rt, ms1_tic)
        } else {
            (all_rt, all_tic)
        };
        if !rt_min.is_empty() {
            channels.push(ChromChannel {
                id: "TIC_streamed".into(),
                name: "TIC (Streamed MS Scans)".into(),
                kind: ChannelKind::Tic,
                x_unit: AxisUnit::Minutes,
                y_unit: "counts".into(),
                x: rt_min,
                y: tic,
                pda: None,
            });
        }
    }

    if channels.is_empty() {
        return Err(ChromIoError::MissingRequiredSeries(
            "mzML contains no <chromatogram>, EIC, MS scan, or 3D PDA series".into(),
        ));
    }

    let first = &channels[0];
    let t0 = *first.x.first().unwrap_or(&0.0);
    let t1 = *first.x.last().unwrap_or(&(t0 + 1.0));
    let header_run_id = idx.run_id().trim();
    let run_id = if !header_run_id.is_empty() {
        header_run_id.to_string()
    } else {
        format!("mzml-{}", &raw_sha256[..8])
    };
    let has_only_pda = channels
        .iter()
        .all(|c| matches!(c.kind, ChannelKind::PdaMatrix | ChannelKind::UvAbsorbance { .. }));
    let modality = if has_only_pda {
        Modality::AnalyticalHplc
    } else {
        Modality::LcMs
    };

    let run = ChromRun {
        id: run_id.clone(),
        title: format!("LC-MS Run ({run_id})"),
        raw_sha256,
        modality,
        channels,
        fractions: Vec::new(),
        events: Vec::new(),
        time_volume_map: TimeVolumeMap::from_constant_flow(
            t0,
            if t1 > t0 { t1 } else { t0 + 1.0 },
            0.3,
            t0,
        )?,
        delay_config: DelayVolumeConfig::default(),
        column: ColumnMetadata::default(),
        sample: SampleMetadata {
            sample_id: run_id.clone(),
            name: run_id,
            ..SampleMetadata::default()
        },
        posture_notice: POSTURE_NOTICE.to_string(),
        integration_overrides: None,
    };
    run.validate_finite()?;
    Ok(run)
}

fn build_pda_channel(
    retention_times_min: Vec<f64>,
    wavelengths_nm: Vec<f64>,
    rows: Vec<Vec<f64>>,
    intensity_unit: String,
) -> ChromChannel {
    let rep_wl_idx = wavelengths_nm
        .iter()
        .enumerate()
        .min_by(|(_, a), (_, b)| (*a - 254.0).abs().total_cmp(&(*b - 254.0).abs()))
        .map(|(i, _)| i)
        .unwrap_or(0);
    let rep_wl = wavelengths_nm[rep_wl_idx];
    let rep_y: Vec<f64> = rows.iter().map(|r| r[rep_wl_idx]).collect();

    ChromChannel {
        id: "pda_3d".into(),
        name: format!(
            "3D PDA Matrix ({:.0}-{:.0} nm, slice {:.0} nm)",
            wavelengths_nm.first().copied().unwrap_or(200.0),
            wavelengths_nm.last().copied().unwrap_or(400.0),
            rep_wl
        ),
        kind: ChannelKind::PdaMatrix,
        x_unit: AxisUnit::Minutes,
        y_unit: intensity_unit.clone(),
        x: retention_times_min.clone(),
        y: rep_y,
        pda: Some(PdaMatrixData {
            retention_times_min,
            wavelengths_nm,
            absorbance_au: rows,
            intensity_unit,
        }),
    }
}

fn extract_ms1000804_pda_from_reader<R: Read + Seek>(
    reader: &mut R,
    limits: &IoLimits,
) -> Result<Option<ChromChannel>, ChromIoError> {
    reader.seek(SeekFrom::Start(0)).map_err(ChromIoError::Io)?;
    let mut buf = Vec::new();
    let mut limited = reader.take((limits.max_file_bytes as u64).saturating_add(1));
    limited.read_to_end(&mut buf).map_err(ChromIoError::Io)?;
    if buf.len() > limits.max_file_bytes {
        return Ok(None);
    }
    extract_ms1000804_pda_from_bytes(&buf, limits)
}

/// Extract the `MS:1000515` intensity unit from a `<binaryDataArray>` XML block.
fn extract_intensity_unit_from_bda(bda: &str) -> Option<String> {
    let idx = bda.find("MS:1000515")?;
    let tag_start = bda[..idx].rfind('<')?;
    let tag_end = idx + bda[idx..].find('>')?;
    let tag = &bda[tag_start..=tag_end];
    let unit_acc = extract_xml_attr(tag, "unitAccession").unwrap_or("");
    let unit_name = extract_xml_attr(tag, "unitName").unwrap_or("").trim();
    if unit_acc == "MS:1000131" || unit_name.to_ascii_lowercase().contains("count") {
        Some(if unit_name.is_empty() {
            "number of detector counts".to_string()
        } else {
            unit_name.to_string()
        })
    } else if unit_acc == "UO:0000269" {
        Some("AU".to_string())
    } else if !unit_name.is_empty() {
        Some(unit_name.to_string())
    } else if !unit_acc.is_empty() {
        Some(unit_acc.to_string())
    } else {
        None
    }
}

/// Extract 3D PDA / UV-Vis matrices from `MS:1000804` ("electromagnetic radiation spectrum")
/// spectra containing `MS:1000617` ("wavelength array") + `MS:1000515` ("intensity array").
/// Enforces cumulative decompressed bytes and compression ratio caps across all `<binaryDataArray>`
/// elements and preserves the authentic `MS:1000515` physical unit (`AU` vs `MS:1000131` counts).
fn extract_ms1000804_pda_from_bytes(
    bytes: &[u8],
    limits: &IoLimits,
) -> Result<Option<ChromChannel>, ChromIoError> {
    let transcoded = transcode_zstd_mzml_if_needed(bytes, limits)?;
    let bytes: &[u8] = transcoded.as_deref().unwrap_or(bytes);
    if find_subslice(bytes, b"MS:1000804").is_none() || find_subslice(bytes, b"MS:1000617").is_none()
    {
        return Ok(None);
    }

    let mut rt_min: Vec<f64> = Vec::new();
    let mut wl_grid: Option<Vec<f64>> = None;
    let mut rows: Vec<Vec<f64>> = Vec::new();
    let mut detected_intensity_unit: Option<String> = None;
    let mut cumulative_decompressed: usize = 0;
    let mut cumulative_compressed: usize = 0;
    let max_cells = limits.max_uncompressed_bytes / 8;

    let mut pos = 0usize;
    while let Some(rel_804) = find_subslice(&bytes[pos..], b"MS:1000804") {
        let hit = pos + rel_804;
        // Locate enclosing `<spectrum ` and `</spectrum>`
        let spec_start = bytes[pos..hit]
            .windows(10)
            .rposition(|w| w == b"<spectrum ")
            .map(|rel| pos + rel);
        let spec_end = find_subslice(&bytes[hit..], b"</spectrum>")
            .map(|rel| hit + rel + b"</spectrum>".len());
        let (Some(s_start), Some(s_end)) = (spec_start, spec_end) else {
            pos = hit + 10;
            continue;
        };
        pos = s_end;

        let Ok(block) = std::str::from_utf8(&bytes[s_start..s_end]) else {
            continue;
        };
        if !block.contains("MS:1000617") {
            continue;
        }
        let Some(rt) = extract_scan_start_time_min(block) else {
            continue;
        };
        if !rt.is_finite() {
            continue;
        }

        let mut scan_wl: Option<Vec<f64>> = None;
        let mut scan_int: Option<Vec<f64>> = None;
        let mut bpos = 0usize;
        while let Some(rel_bda) = block[bpos..].find("<binaryDataArray") {
            let bda_start = bpos + rel_bda;
            let Some(rel_end) = block[bda_start..].find("</binaryDataArray>") else {
                break;
            };
            let bda_end = bda_start + rel_end + "</binaryDataArray>".len();
            let bda = &block[bda_start..bda_end];
            bpos = bda_end;

            let is_wl = bda.contains("MS:1000617");
            let is_int = bda.contains("MS:1000515");
            if !is_wl && !is_int {
                continue;
            }
            if is_int && detected_intensity_unit.is_none() {
                detected_intensity_unit = extract_intensity_unit_from_bda(bda);
            }
            let is_f64 = bda.contains("MS:1000523");
            let is_f32 = bda.contains("MS:1000521");
            if !is_f64 && !is_f32 {
                continue;
            }
            let is_zlib = bda.contains("MS:1000574");
            let Some(b64_start) = bda.find("<binary>") else {
                continue;
            };
            let content_start = b64_start + "<binary>".len();
            let Some(b64_end) = bda[content_start..].find("</binary>") else {
                continue;
            };
            let b64_str = bda[content_start..content_start + b64_end].trim();
            let Ok(decoded) = BASE64.decode(b64_str) else {
                continue;
            };
            let remaining_budget = limits
                .max_uncompressed_bytes
                .saturating_sub(cumulative_decompressed);
            if remaining_budget == 0 {
                return Err(ChromIoError::DecompressionBomb(format!(
                    "mzML MS:1000804 PDA cumulative decompressed bytes exceeded limit {}",
                    limits.max_uncompressed_bytes
                )));
            }
            let raw_floats = if is_zlib {
                let comp_len = decoded.len();
                let mut dec = ZlibDecoder::new(&decoded[..]);
                let mut out = Vec::new();
                let mut lim = dec
                    .by_ref()
                    .take((remaining_budget as u64).saturating_add(1));
                if lim.read_to_end(&mut out).is_err() || out.len() > remaining_budget {
                    return Err(ChromIoError::DecompressionBomb(
                        "mzML MS:1000804 PDA binaryDataArray exceeded decompression limit".into(),
                    ));
                }
                if comp_len > 0 && out.len() > 64 * 1024 {
                    let ratio = out.len() as f64 / comp_len as f64;
                    if ratio > limits.max_compression_ratio {
                        return Err(ChromIoError::DecompressionBomb(format!(
                            "mzML MS:1000804 PDA binaryDataArray ratio {ratio:.1}x exceeds limit {:.1}x",
                            limits.max_compression_ratio
                        )));
                    }
                }
                cumulative_compressed = cumulative_compressed.saturating_add(comp_len);
                cumulative_decompressed = cumulative_decompressed.saturating_add(out.len());
                if cumulative_compressed > 0 && cumulative_decompressed > 64 * 1024 {
                    let cum_ratio =
                        cumulative_decompressed as f64 / cumulative_compressed as f64;
                    if cum_ratio > limits.max_compression_ratio {
                        return Err(ChromIoError::DecompressionBomb(format!(
                            "mzML MS:1000804 PDA cumulative ratio {cum_ratio:.1}x exceeds limit {:.1}x",
                            limits.max_compression_ratio
                        )));
                    }
                }
                out
            } else {
                if decoded.len() > remaining_budget {
                    return Err(ChromIoError::DecompressionBomb(
                        "mzML MS:1000804 PDA uncompressed array exceeded limit".into(),
                    ));
                }
                cumulative_decompressed = cumulative_decompressed.saturating_add(decoded.len());
                decoded
            };
            let vals: Vec<f64> = if is_f64 {
                raw_floats
                    .as_chunks::<8>()
                    .0
                    .iter()
                    .map(|c| f64::from_le_bytes(*c))
                    .collect()
            } else {
                raw_floats
                    .as_chunks::<4>()
                    .0
                    .iter()
                    .map(|c| f32::from_le_bytes(*c) as f64)
                    .collect()
            };
            if is_wl {
                scan_wl = Some(vals);
            } else if is_int {
                scan_int = Some(vals);
            }
        }

        let (Some(wls), Some(ints)) = (scan_wl, scan_int) else {
            continue;
        };
        if wls.is_empty() || wls.len() != ints.len() {
            continue;
        }
        if !wls.iter().all(|v| v.is_finite()) || !ints.iter().all(|v| v.is_finite()) {
            continue;
        }
        if let Some(ref grid) = wl_grid {
            if grid.len() != wls.len() {
                continue;
            }
        } else {
            wl_grid = Some(wls);
        }

        if rt_min.len() >= limits.max_points_per_channel {
            return Err(ChromIoError::DecompressionBomb(format!(
                "mzML MS:1000804 PDA scan count exceeds limit {}",
                limits.max_points_per_channel
            )));
        }
        let next_cells = (rt_min.len() + 1)
            .checked_mul(ints.len())
            .ok_or_else(|| ChromIoError::DecompressionBomb("PDA matrix cell overflow".into()))?;
        if next_cells > max_cells {
            return Err(ChromIoError::DecompressionBomb(format!(
                "mzML MS:1000804 PDA matrix cells {next_cells} exceed memory limit {max_cells}"
            )));
        }

        rt_min.push(rt);
        rows.push(ints);
    }

    let intensity_unit = detected_intensity_unit.unwrap_or_else(|| "AU".to_string());
    match wl_grid {
        Some(wls) if !rt_min.is_empty() => {
            Ok(Some(build_pda_channel(rt_min, wls, rows, intensity_unit)))
        }
        _ => Ok(None),
    }
}

fn extract_scan_start_time_min(block: &str) -> Option<f64> {
    let idx = block.find("MS:1000016")?;
    let line_start = block[..idx].rfind('<')?;
    let line_end = idx + block[idx..].find('>')?;
    let tag = &block[line_start..=line_end];
    let val_str = extract_xml_attr(tag, "value")?;
    let val: f64 = val_str.trim().parse().ok()?;
    if !val.is_finite() {
        return None;
    }
    let unit_acc = extract_xml_attr(tag, "unitAccession").unwrap_or("");
    let unit_name = extract_xml_attr(tag, "unitName").unwrap_or("").trim().to_ascii_lowercase();
    if unit_acc == "UO:0000010" || unit_name.starts_with("sec") || unit_name == "s" {
        Some(val / 60.0)
    } else if unit_acc == "UO:0000028" || unit_name.starts_with("millisec") || unit_name == "ms" {
        Some(val / 60_000.0)
    } else if unit_acc == "UO:0000032" || unit_name.starts_with("hour") || unit_name == "hr" || unit_name == "h" {
        Some(val * 60.0)
    } else {
        Some(val)
    }
}

fn extract_xml_attr<'a>(tag: &'a str, key: &str) -> Option<&'a str> {
    let pat_dq = format!(r#"{key}=""#);
    if let Some(pos) = tag.find(&pat_dq) {
        let start = pos + pat_dq.len();
        let end = tag[start..].find('"')?;
        return Some(&tag[start..start + end]);
    }
    let pat_sq = format!("{key}='");
    if let Some(pos) = tag.find(&pat_sq) {
        let start = pos + pat_sq.len();
        let end = tag[start..].find('\'')?;
        return Some(&tag[start..start + end]);
    }
    None
}

fn trace_to_channel(
    trace: ChromatogramTrace,
    idx: usize,
    limits: &IoLimits,
) -> Result<ChromChannel, ChromIoError> {
    if trace.rt_min.len() != trace.intensities.len() {
        return Err(ChromIoError::InvalidXml(format!(
            "mzML chromatogram '{}' time len ({}) != intensity len ({})",
            trace.id,
            trace.rt_min.len(),
            trace.intensities.len()
        )));
    }
    if trace.rt_min.len() > limits.max_points_per_channel {
        return Err(ChromIoError::DecompressionBomb(format!(
            "mzML chromatogram '{}' length {} exceeds limit {}",
            trace.id,
            trace.rt_min.len(),
            limits.max_points_per_channel
        )));
    }

    let clean_id = if trace.id.trim().is_empty() {
        format!("chromatogram_{idx}")
    } else {
        trace.id.clone()
    };
    let lower = clean_id.to_ascii_lowercase();

    let (kind, y_unit) = match trace.kind {
        ChromatogramKind::Tic => (ChannelKind::Tic, "counts"),
        ChromatogramKind::Bpc => (ChannelKind::Bpc, "counts"),
        ChromatogramKind::Eic | ChromatogramKind::Sic => {
            if let Some(mz) = trace.target_mz.filter(|v| v.is_finite() && *v > 0.0) {
                (
                    ChannelKind::Eic {
                        target_mz: mz,
                        ppm_tol: 10.0,
                    },
                    "counts",
                )
            } else {
                (
                    ChannelKind::Srm {
                        transition: clean_id.clone(),
                    },
                    "counts",
                )
            }
        }
        ChromatogramKind::UvAbsorbance => (
            ChannelKind::UvAbsorbance {
                wavelength_nm: trace.wavelength_nm.unwrap_or(280.0),
            },
            "AU",
        ),
        ChromatogramKind::Elsd | ChromatogramKind::Other => {
            if lower.contains("tic") {
                (ChannelKind::Tic, "counts")
            } else if lower.contains("bpc") {
                (ChannelKind::Bpc, "counts")
            } else if (lower.contains("eic") || lower.contains("xic"))
                && let Some(mz) = trace.target_mz.filter(|v| v.is_finite() && *v > 0.0)
            {
                (
                    ChannelKind::Eic {
                        target_mz: mz,
                        ppm_tol: 10.0,
                    },
                    "counts",
                )
            } else if lower.contains("srm")
                || lower.contains("mrm")
                || lower.contains("q1=")
                || lower.contains("decoy")
                || lower.contains("transition")
                || lower.contains("chromatogram=spectrum=")
            {
                (
                    ChannelKind::Srm {
                        transition: clean_id.clone(),
                    },
                    "counts",
                )
            } else {
                (
                    ChannelKind::Other {
                        label: clean_id.clone(),
                    },
                    "counts",
                )
            }
        }
    };

    Ok(ChromChannel {
        id: clean_id.clone(),
        name: clean_id,
        kind,
        x_unit: AxisUnit::Minutes,
        y_unit: y_unit.into(),
        x: trace.rt_min,
        y: trace.intensities,
        pda: None,
    })
}

fn map_ms_core_err(err: MsCoreError) -> ChromIoError {
    match err {
        MsCoreError::Io { source, .. } => ChromIoError::Io(source),
        MsCoreError::TooLarge {
            actual_bytes,
            max_bytes,
            ..
        } => ChromIoError::DecompressionBomb(format!(
            "osi-ms-core payload {actual_bytes} bytes exceeded limit {max_bytes}"
        )),
        other => ChromIoError::InvalidXml(other.to_string()),
    }
}

fn xml_escape(s: &str) -> String {
    s.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
        .replace('\'', "&apos;")
}

/// Synthetic `.mzML` chromatogram entry for unit tests and benchmarks.
#[derive(Debug, Clone)]
pub struct SyntheticMzmlChrom {
    pub id: String,
    pub kind: ChannelKind,
    pub times_min: Vec<f64>,
    pub intensities: Vec<f64>,
    pub zlib_compress: bool,
    pub use_64bit: bool,
}

/// Build a clean-room synthetic `.mzML` XML document containing `<chromatogramList>`.
pub fn build_synthetic_mzml(
    title: &str,
    chroms: &[SyntheticMzmlChrom],
) -> Result<Vec<u8>, ChromIoError> {
    use std::io::Write as _;

    let esc_title = xml_escape(title);
    let mut xml = String::new();
    let _ = writeln!(&mut xml, r#"<?xml version="1.0" encoding="UTF-8"?>"#);
    let _ = writeln!(
        &mut xml,
        r#"<mzML xmlns="http://psi.hupo.org/ms/mzml" version="1.1.0" id="{esc_title}">"#
    );
    let _ = writeln!(&mut xml, r#"  <run id="{esc_title}">"#);
    let _ = writeln!(
        &mut xml,
        r#"    <chromatogramList count="{}">"#,
        chroms.len()
    );

    for (idx, c) in chroms.iter().enumerate() {
        let len = c.times_min.len().min(c.intensities.len());
        let esc_id = xml_escape(&c.id);
        let _ = writeln!(
            &mut xml,
            r#"      <chromatogram index="{idx}" id="{esc_id}" defaultArrayLength="{len}">"#
        );
        match c.kind {
            ChannelKind::Tic => {
                let _ = writeln!(
                    &mut xml,
                    r#"        <cvParam cvRef="MS" accession="MS:1000235" name="total ion current chromatogram"/>"#
                );
            }
            ChannelKind::Bpc => {
                let _ = writeln!(
                    &mut xml,
                    r#"        <cvParam cvRef="MS" accession="MS:1000628" name="basepeak chromatogram"/>"#
                );
            }
            ChannelKind::Eic { target_mz, .. } => {
                let _ = writeln!(
                    &mut xml,
                    r#"        <cvParam cvRef="MS" accession="MS:1000627" name="selected ion current chromatogram" value="{target_mz}"/>"#
                );
            }
            ChannelKind::Srm { .. } => {
                let _ = writeln!(
                    &mut xml,
                    r#"        <cvParam cvRef="MS" accession="MS:1001473" name="selected reaction monitoring chromatogram"/>"#
                );
            }
            _ => {
                let _ = writeln!(
                    &mut xml,
                    r#"        <cvParam cvRef="MS" accession="MS:1000235" name="total ion current chromatogram"/>"#
                );
            }
        }
        let _ = writeln!(&mut xml, r#"        <binaryDataArrayList count="2">"#);

        for (is_time, values) in [(true, &c.times_min[..len]), (false, &c.intensities[..len])] {
            let mut raw = Vec::new();
            if c.use_64bit {
                for &v in values {
                    raw.extend_from_slice(&v.to_le_bytes());
                }
            } else {
                for &v in values {
                    raw.extend_from_slice(&(v as f32).to_le_bytes());
                }
            }
            let payload = if c.zlib_compress {
                let mut enc = ZlibEncoder::new(Vec::new(), Compression::default());
                enc.write_all(&raw).map_err(ChromIoError::Io)?;
                enc.finish().map_err(ChromIoError::Io)?
            } else {
                raw
            };
            let b64 = BASE64.encode(&payload);
            let _ = writeln!(
                &mut xml,
                r#"          <binaryDataArray encodedLength="{}">"#,
                b64.len()
            );
            if c.use_64bit {
                let _ = writeln!(
                    &mut xml,
                    r#"            <cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/>"#
                );
            } else {
                let _ = writeln!(
                    &mut xml,
                    r#"            <cvParam cvRef="MS" accession="MS:1000521" name="32-bit float"/>"#
                );
            }
            if c.zlib_compress {
                let _ = writeln!(
                    &mut xml,
                    r#"            <cvParam cvRef="MS" accession="MS:1000574" name="zlib compression"/>"#
                );
            } else {
                let _ = writeln!(
                    &mut xml,
                    r#"            <cvParam cvRef="MS" accession="MS:1000576" name="no compression"/>"#
                );
            }
            if is_time {
                let _ = writeln!(
                    &mut xml,
                    r#"            <cvParam cvRef="MS" accession="MS:1000595" name="time array" unitAccession="UO:0000031" unitName="minute"/>"#
                );
            } else {
                let _ = writeln!(
                    &mut xml,
                    r#"            <cvParam cvRef="MS" accession="MS:1000515" name="intensity array"/>"#
                );
            }
            let _ = writeln!(&mut xml, "            <binary>{b64}</binary>");
            let _ = writeln!(&mut xml, "          </binaryDataArray>");
        }

        let _ = writeln!(&mut xml, "        </binaryDataArrayList>");
        let _ = writeln!(&mut xml, "      </chromatogram>");
    }

    let _ = writeln!(&mut xml, "    </chromatogramList>");
    let _ = writeln!(&mut xml, "  </run>");
    let _ = writeln!(&mut xml, "</mzML>");
    Ok(xml.into_bytes())
}

#[cfg(test)]
mod tests {
    use std::io::Write as _;

    use osi_ms_core::{
        encode_numpress_linear, encode_numpress_slof, optimal_linear_fixed_point,
        optimal_slof_fixed_point,
    };

    use super::*;

    fn zlib_b64(raw: &[u8]) -> String {
        let mut enc = ZlibEncoder::new(Vec::new(), Compression::default());
        enc.write_all(raw).expect("zlib write");
        let compressed = enc.finish().expect("zlib finish");
        BASE64.encode(compressed)
    }

    fn f64_le_b64(vals: &[f64]) -> String {
        let mut raw = Vec::with_capacity(vals.len() * 8);
        for &v in vals {
            raw.extend_from_slice(&v.to_le_bytes());
        }
        zlib_b64(&raw)
    }

    /// Build a complete `<indexedmzML>` document containing:
    /// - 3 MS1 spectra encoded with combined `zlib + Numpress Linear` (`MS:1002746`) & `zlib + Numpress Slof` (`MS:1002748`),
    /// - 3 3D PDA UV-Vis absorption spectra (`MS:1000806`),
    /// - 1 TIC `<chromatogram>`, and
    /// - exact byte-offset `<indexList>` + `<indexListOffset>`.
    fn build_streaming_indexed_mzml_with_numpress_eic_and_pda() -> Vec<u8> {
        let mut doc = String::new();
        doc.push_str(r#"<?xml version="1.0" encoding="UTF-8"?>"#);
        doc.push('\n');
        doc.push_str(r#"<indexedmzML xmlns="http://psi.hupo.org/ms/mzml">"#);
        doc.push('\n');
        doc.push_str(r#"<mzML xmlns="http://psi.hupo.org/ms/mzml" version="1.1.0" id="osi-stream-run">"#);
        doc.push('\n');
        doc.push_str(r#"  <run id="osi-stream-run">"#);
        doc.push('\n');
        doc.push_str(r#"    <spectrumList count="6">"#);
        doc.push('\n');

        let mut spec_offsets: Vec<(String, usize)> = Vec::new();
        let ms_scans: [(&str, f64, &[f64], &[f64]); 3] = [
            ("scan=1", 1.0, &[300.1, 524.265, 650.4], &[1_200.0, 5_000.0, 800.0]),
            ("scan=2", 2.0, &[300.1, 524.266, 650.4], &[1_100.0, 92_500.0, 900.0]),
            ("scan=3", 3.0, &[300.1, 524.264, 650.4], &[1_050.0, 12_000.0, 750.0]),
        ];

        for (i, (id, rt_min, mzs, ints)) in ms_scans.iter().enumerate() {
            let fp_lin = optimal_linear_fixed_point(mzs);
            let fp_slof = optimal_slof_fixed_point(ints);
            let mz_nump = encode_numpress_linear(mzs, fp_lin).expect("numpress linear");
            let int_nump = encode_numpress_slof(ints, fp_slof).expect("numpress slof");
            let mz_b64 = zlib_b64(&mz_nump);
            let int_b64 = zlib_b64(&int_nump);

            let offset = doc.len();
            spec_offsets.push(((*id).to_string(), offset));
            let _ = writeln!(
                &mut doc,
                r#"      <spectrum index="{i}" id="{id}" defaultArrayLength="{}">
        <cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="1"/>
        <cvParam cvRef="MS" accession="MS:1000579" name="MS1 spectrum"/>
        <scanList count="1"><scan>
          <cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="{rt_min}" unitAccession="UO:0000031" unitName="minute"/>
        </scan></scanList>
        <binaryDataArrayList count="2">
          <binaryDataArray encodedLength="{}">
            <cvParam cvRef="MS" accession="MS:1002746" name="MS-Numpress linear prediction compression followed by zlib compression"/>
            <cvParam cvRef="MS" accession="MS:1000514" name="m/z array"/>
            <binary>{mz_b64}</binary>
          </binaryDataArray>
          <binaryDataArray encodedLength="{}">
            <cvParam cvRef="MS" accession="MS:1002748" name="MS-Numpress short logged float compression followed by zlib compression"/>
            <cvParam cvRef="MS" accession="MS:1000515" name="intensity array"/>
            <binary>{int_b64}</binary>
          </binaryDataArray>
        </binaryDataArrayList>
      </spectrum>"#,
                mzs.len(),
                mz_b64.len(),
                int_b64.len()
            );
        }

        let wls = [220.0_f64, 254.0, 280.0, 310.0];
        let pda_scans: [(&str, f64, [f64; 4]); 3] = [
            ("pda=1", 1.0, [0.05, 0.12, 0.08, 0.01]),
            ("pda=2", 2.0, [0.22, 0.68, 0.41, 0.04]),
            ("pda=3", 3.0, [0.06, 0.15, 0.10, 0.01]),
        ];
        for (k, (id, rt_min, abs)) in pda_scans.iter().enumerate() {
            let idx = 3 + k;
            let wl_b64 = f64_le_b64(&wls);
            let abs_b64 = f64_le_b64(abs);
            let offset = doc.len();
            spec_offsets.push(((*id).to_string(), offset));
            let _ = writeln!(
                &mut doc,
                r#"      <spectrum index="{idx}" id="{id}" defaultArrayLength="{}">
        <cvParam cvRef="MS" accession="MS:1000806" name="absorption spectrum"/>
        <scanList count="1"><scan>
          <cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="{rt_min}" unitAccession="UO:0000031" unitName="minute"/>
        </scan></scanList>
        <binaryDataArrayList count="2">
          <binaryDataArray encodedLength="{}">
            <cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/>
            <cvParam cvRef="MS" accession="MS:1000574" name="zlib compression"/>
            <cvParam cvRef="MS" accession="MS:1000617" name="wavelength array"/>
            <binary>{wl_b64}</binary>
          </binaryDataArray>
          <binaryDataArray encodedLength="{}">
            <cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/>
            <cvParam cvRef="MS" accession="MS:1000574" name="zlib compression"/>
            <cvParam cvRef="MS" accession="MS:1000618" name="highest observed wavelength"/>
            <cvParam cvRef="MS" accession="MS:1000515" name="intensity array"/>
            <binary>{abs_b64}</binary>
          </binaryDataArray>
        </binaryDataArrayList>
      </spectrum>"#,
                wls.len(),
                wl_b64.len(),
                abs_b64.len()
            );
        }

        doc.push_str("    </spectrumList>\n");
        doc.push_str("    <chromatogramList count=\"1\">\n");

        let tic_t = [1.0_f64, 2.0, 3.0];
        let tic_y = [7_000.0_f64, 94_500.0, 13_800.0];
        let t_b64 = f64_le_b64(&tic_t);
        let y_b64 = f64_le_b64(&tic_y);
        let chrom_offset = doc.len();
        let _ = writeln!(
            &mut doc,
            r#"      <chromatogram index="0" id="TIC" defaultArrayLength="3">
        <cvParam cvRef="MS" accession="MS:1000235" name="total ion current chromatogram"/>
        <binaryDataArrayList count="2">
          <binaryDataArray encodedLength="{}">
            <cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/>
            <cvParam cvRef="MS" accession="MS:1000574" name="zlib compression"/>
            <cvParam cvRef="MS" accession="MS:1000595" name="time array" unitAccession="UO:0000031" unitName="minute"/>
            <binary>{t_b64}</binary>
          </binaryDataArray>
          <binaryDataArray encodedLength="{}">
            <cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/>
            <cvParam cvRef="MS" accession="MS:1000574" name="zlib compression"/>
            <cvParam cvRef="MS" accession="MS:1000515" name="intensity array"/>
            <binary>{y_b64}</binary>
          </binaryDataArray>
        </binaryDataArrayList>
      </chromatogram>"#,
            t_b64.len(),
            y_b64.len()
        );
        doc.push_str("    </chromatogramList>\n");
        doc.push_str("  </run>\n");
        doc.push_str("</mzML>\n");

        let index_list_offset = doc.len();
        doc.push_str("<indexList count=\"2\">\n");
        doc.push_str("  <index name=\"spectrum\">\n");
        for (id, off) in &spec_offsets {
            let _ = writeln!(&mut doc, r#"    <offset idRef="{id}">{off}</offset>"#);
        }
        doc.push_str("  </index>\n");
        doc.push_str("  <index name=\"chromatogram\">\n");
        let _ = writeln!(&mut doc, r#"    <offset idRef="TIC">{chrom_offset}</offset>"#);
        doc.push_str("  </index>\n");
        doc.push_str("</indexList>\n");
        let _ = writeln!(&mut doc, "<indexListOffset>{index_list_offset}</indexListOffset>");
        doc.push_str("</indexedmzML>\n");
        doc.into_bytes()
    }

    #[test]
    fn osi_indexed_mzml_streams_chromatograms_numpress_eic_and_3d_pda() {
        let bytes = build_streaming_indexed_mzml_with_numpress_eic_and_pda();

        // Confirm native <indexedmzML> byte-offset index is actively used by osi-ms-core
        let reader = IndexedMzmlReader::new(Cursor::new(&bytes)).expect("open indexed mzML");
        assert!(reader.is_indexed(), "expected native <indexedmzML> index");
        assert_eq!(reader.spectrum_count(), 6);
        assert_eq!(reader.chromatogram_count(), 1);
        drop(reader);

        let limits = IoLimits::default();
        let run = OsiIndexedMzmlAdapter
            .parse_bytes_with_eics(&bytes, &[(524.265, 15.0)], &limits)
            .expect("parse indexed mzML via osi-ms-core");

        assert_eq!(run.id, "osi-stream-run");
        assert_eq!(run.modality, Modality::LcMs);
        assert_eq!(run.channels.len(), 3, "expected TIC + EIC + 3D PDA channels");

        // 1. TIC chromatogram
        let tic = run
            .channels
            .iter()
            .find(|c| matches!(c.kind, ChannelKind::Tic))
            .expect("TIC channel");
        assert!((tic.y[1] - 94_500.0).abs() < 1e-6);

        // 2. Combined zlib+Numpress MS1 EIC extraction
        let eic = run
            .channels
            .iter()
            .find(|c| matches!(c.kind, ChannelKind::Eic { .. }))
            .expect("EIC channel");
        assert_eq!(eic.x.len(), 3);
        // Numpress slof has ~0.01% relative precision
        assert!(
            (eic.y[1] - 92_500.0).abs() / 92_500.0 < 1e-3,
            "EIC apex mismatch: got {}",
            eic.y[1]
        );

        // 3. 3D PDA matrix import
        let pda_ch = run
            .channels
            .iter()
            .find(|c| matches!(c.kind, ChannelKind::PdaMatrix))
            .expect("3D PDA channel");
        let pda = pda_ch.pda.as_ref().expect("PdaMatrixData present");
        assert_eq!(pda.retention_times_min, vec![1.0, 2.0, 3.0]);
        assert_eq!(pda.wavelengths_nm, vec![220.0, 254.0, 280.0, 310.0]);
        assert!((pda.absorbance_au[1][1] - 0.68).abs() < 1e-9);
    }
}
