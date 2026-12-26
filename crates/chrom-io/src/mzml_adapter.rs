use std::fmt::Write as _;
use std::fs::File;
use std::io::{Cursor, Read, Seek};
use std::path::Path;

use base64::Engine as _;
use base64::engine::general_purpose::STANDARD as BASE64;
use chrom_model::{
    AxisUnit, ChannelKind, ChromChannel, ChromRun, ColumnMetadata, DelayVolumeConfig, Modality,
    POSTURE_NOTICE, PdaMatrixData, SampleMetadata, TimeVolumeMap, sha256_hex,
};
use flate2::Compression;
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
/// (`MS:1002746..1002748`), streaming EIC extraction, and 3D PDA/DAD UV-Vis matrix import
/// (`MS:1000806`).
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

impl OsiIndexedMzmlAdapter {
    /// Parse an in-memory `.mzML` / `<indexedmzML>` buffer via `osi_ms_core::IndexedMzmlReader`,
    /// optionally extracting additional EIC traces `(target_mz, ppm_tol)` from MS1 scans and
    /// importing any 3D PDA matrix (`MS:1000806`).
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
        let cursor = Cursor::new(bytes);
        self.parse_reader(cursor, raw_sha256, eic_targets, limits)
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
        let raw_sha256 = stream_file_sha256(path)?;
        let idx = IndexedMzmlReader::open(path).map_err(map_ms_core_err)?;
        build_run_from_indexed_reader(idx, raw_sha256, eic_targets, limits)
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
        build_run_from_indexed_reader(idx, raw_sha256, eic_targets, limits)
    }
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
    raw_sha256: String,
    eic_targets: &[(f64, f64)],
    limits: &IoLimits,
) -> Result<ChromRun, ChromIoError> {
    let mut channels: Vec<ChromChannel> = Vec::new();

    // 1. Lazily decode each indexed <chromatogram> record on demand.
    let chrom_ids: Vec<String> = idx
        .list_chromatogram_ids()
        .into_iter()
        .map(ToString::to_string)
        .collect();
    for cid in chrom_ids {
        let trace = idx.read_chromatogram_by_id(&cid).map_err(map_ms_core_err)?;
        channels.push(trace_to_channel(trace, limits)?);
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
            let mut rows = Vec::with_capacity(n_t);
            for t_idx in 0..n_t {
                let start = t_idx * n_wl;
                let end = start + n_wl;
                rows.push(pda.absorbance_au[start..end].to_vec());
            }
            // Pick representative UV wavelength closest to 254 nm for 1D overview trace
            let rep_wl_idx = pda
                .wavelengths_nm
                .iter()
                .enumerate()
                .min_by(|(_, a), (_, b)| (*a - 254.0).abs().total_cmp(&(*b - 254.0).abs()))
                .map(|(i, _)| i)
                .unwrap_or(0);
            let rep_wl = pda.wavelengths_nm[rep_wl_idx];
            let rep_y: Vec<f64> = rows.iter().map(|r| r[rep_wl_idx]).collect();

            channels.push(ChromChannel {
                id: "pda_3d".into(),
                name: format!(
                    "3D PDA Matrix ({:.0}-{:.0} nm, slice {:.0} nm)",
                    pda.wavelengths_nm.first().copied().unwrap_or(200.0),
                    pda.wavelengths_nm.last().copied().unwrap_or(400.0),
                    rep_wl
                ),
                kind: ChannelKind::PdaMatrix,
                x_unit: AxisUnit::Minutes,
                y_unit: "AU".into(),
                x: pda.retention_times_min.clone(),
                y: rep_y,
                pda: Some(PdaMatrixData {
                    retention_times_min: pda.retention_times_min,
                    wavelengths_nm: pda.wavelengths_nm,
                    absorbance_au: rows,
                }),
            });
        }
    }

    // 4. If no <chromatogram> or PDA/EIC traces existed, synthesize a streaming TIC from MS scans.
    if channels.is_empty() && idx.spectrum_count() > 0 {
        let mut rt_min = Vec::new();
        let mut tic = Vec::new();
        for spec_res in idx.stream_spectra_in_rt_range(0.0, 1e9) {
            let spec = spec_res.map_err(map_ms_core_err)?;
            if spec.retention_time_min.is_finite() {
                let sum: f64 = spec
                    .intensities
                    .iter()
                    .copied()
                    .filter(|v| v.is_finite() && *v >= 0.0)
                    .sum();
                rt_min.push(spec.retention_time_min);
                tic.push(sum);
            }
        }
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
        time_volume_map: TimeVolumeMap::from_constant_flow(t0, t1.max(t0 + 1.0), 0.3, t0)?,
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

fn trace_to_channel(
    trace: ChromatogramTrace,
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

    let (kind, y_unit) = match trace.kind {
        ChromatogramKind::Tic => (ChannelKind::Tic, "counts"),
        ChromatogramKind::Bpc => (ChannelKind::Bpc, "counts"),
        ChromatogramKind::Eic | ChromatogramKind::Sic => (
            ChannelKind::Eic {
                target_mz: trace.target_mz.unwrap_or(500.0),
                ppm_tol: 10.0,
            },
            "counts",
        ),
        ChromatogramKind::UvAbsorbance => (
            ChannelKind::UvAbsorbance {
                wavelength_nm: trace.wavelength_nm.unwrap_or(280.0),
            },
            "AU",
        ),
        ChromatogramKind::Elsd | ChromatogramKind::Other => {
            let lower = trace.id.to_ascii_lowercase();
            if lower.contains("bpc") {
                (ChannelKind::Bpc, "counts")
            } else if lower.contains("eic") || lower.contains("xic") {
                (
                    ChannelKind::Eic {
                        target_mz: trace.target_mz.unwrap_or(500.0),
                        ppm_tol: 10.0,
                    },
                    "counts",
                )
            } else {
                (ChannelKind::Tic, "counts")
            }
        }
    };

    Ok(ChromChannel {
        id: trace.id.clone(),
        name: trace.id,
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

    let mut xml = String::new();
    let _ = writeln!(&mut xml, r#"<?xml version="1.0" encoding="UTF-8"?>"#);
    let _ = writeln!(
        &mut xml,
        r#"<mzML xmlns="http://psi.hupo.org/ms/mzml" version="1.1.0" id="{}">"#,
        title.replace('"', "")
    );
    let _ = writeln!(&mut xml, r#"  <run id="{}">"#, title.replace('"', ""));
    let _ = writeln!(
        &mut xml,
        r#"    <chromatogramList count="{}">"#,
        chroms.len()
    );

    for (idx, c) in chroms.iter().enumerate() {
        let len = c.times_min.len().min(c.intensities.len());
        let _ = writeln!(
            &mut xml,
            r#"      <chromatogram index="{idx}" id="{}" defaultArrayLength="{len}">"#,
            c.id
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
