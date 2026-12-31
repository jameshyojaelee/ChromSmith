use std::fmt::Write as _;
use std::fs::File;
use std::io::{Cursor, Read, Seek, SeekFrom};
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
use osi_ms_core::{ChromatogramKind, ChromatogramTrace, IndexedMzmlReader, MsCoreError};
use sha2::{Digest, Sha256};

use crate::error::ChromIoError;
use crate::limits::IoLimits;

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

impl OsiIndexedMzmlAdapter {
    /// Parse an in-memory `.mzML` / `<indexedmzML>` buffer via `osi_ms_core::IndexedMzmlReader`,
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
        let first_attempt = IndexedMzmlReader::new(Cursor::new(bytes))
            .map_err(map_ms_core_err)
            .and_then(|idx| {
                build_run_from_indexed_reader(
                    idx,
                    PdaFallbackSource::Bytes(bytes),
                    raw_sha256.clone(),
                    eic_targets,
                    limits,
                )
            });

        match first_attempt {
            Ok(run) => Ok(run),
            Err(err) if is_broken_index_error(&err) => {
                if let Some(stripped) = strip_indexed_mzml_wrapper(bytes) {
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
    /// `osi_ms_core::IndexedMzmlReader::open` without loading the entire file into RAM.
    /// Computes SHA-256 provenance in bounded 64 KiB streaming chunks.
    pub fn parse_file(
        &self,
        path: &Path,
        eic_targets: &[(f64, f64)],
        limits: &IoLimits,
    ) -> Result<ChromRun, ChromIoError> {
        let meta = std::fs::metadata(path).map_err(ChromIoError::Io)?;
        let file_len = meta.len();
        let raw_sha256 = stream_file_sha256(path)?;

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

fn stream_file_sha256(path: &Path) -> Result<String, ChromIoError> {
    let mut file = File::open(path).map_err(ChromIoError::Io)?;
    let mut hasher = Sha256::new();
    let mut buf = [0u8; 64 * 1024];
    loop {
        let n = file.read(&mut buf).map_err(ChromIoError::Io)?;
        if n == 0 {
            break;
        }
        hasher.update(&buf[..n]);
    }
    let digest = hasher.finalize();
    let mut hex = String::with_capacity(64);
    for b in digest {
        let _ = write!(&mut hex, "{b:02x}");
    }
    Ok(hex)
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
    let unit_acc = extract_xml_attr(tag, "unitAccession").unwrap_or("");
    let unit_name = extract_xml_attr(tag, "unitName").unwrap_or("");
    if unit_acc == "UO:0000010" || unit_name.to_ascii_lowercase().starts_with("sec") {
        Some(val / 60.0)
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
