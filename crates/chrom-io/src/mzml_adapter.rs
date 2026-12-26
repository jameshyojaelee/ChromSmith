use std::fmt::Write as _;
use std::io::Read;

use base64::Engine as _;
use base64::engine::general_purpose::STANDARD as BASE64;
use chrom_model::{
    AxisUnit, ChannelKind, ChromChannel, ChromRun, ColumnMetadata, DelayVolumeConfig, Modality,
    POSTURE_NOTICE, SampleMetadata, TimeVolumeMap, sha256_hex,
};
use flate2::Compression;
use flate2::read::ZlibDecoder;
use flate2::write::ZlibEncoder;

use crate::error::ChromIoError;
use crate::limits::IoLimits;
use crate::xml_guard::{XmlNode, parse_xml_guarded};

/// Clean `.mzML` adapter boundary for ChromSmith.
///
/// // WAVE2: delegate directly to osi-ms-core::IndexedMzmlReader
pub trait MzmlAdapter {
    fn parse_mzml(&self, bytes: &[u8], limits: &IoLimits) -> Result<ChromRun, ChromIoError>;
}

/// Lightweight clean-room pure-Rust `.mzML` chromatogram reader used in Wave 1.
///
/// // WAVE2: delegate directly to osi-ms-core::IndexedMzmlReader
#[derive(Debug, Default, Clone, Copy)]
pub struct NativeWave1MzmlAdapter;

impl MzmlAdapter for NativeWave1MzmlAdapter {
    fn parse_mzml(&self, bytes: &[u8], limits: &IoLimits) -> Result<ChromRun, ChromIoError> {
        // WAVE2: delegate directly to osi-ms-core::IndexedMzmlReader
        parse_mzml_native(bytes, limits)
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

fn parse_mzml_native(bytes: &[u8], limits: &IoLimits) -> Result<ChromRun, ChromIoError> {
    if bytes.len() > limits.max_file_bytes {
        return Err(ChromIoError::DecompressionBomb(format!(
            "mzML size {} exceeds max_file_bytes {}",
            bytes.len(),
            limits.max_file_bytes
        )));
    }
    let xml_str = std::str::from_utf8(bytes)
        .map_err(|_| ChromIoError::InvalidXml("mzML file is not valid UTF-8".into()))?;
    let root = parse_xml_guarded(xml_str, limits.max_xml_depth)?;

    let mut chrom_nodes = Vec::new();
    root.find_all("chromatogram", &mut chrom_nodes);
    if chrom_nodes.is_empty() {
        return Err(ChromIoError::MissingRequiredSeries(
            "mzML contains no <chromatogram> elements".into(),
        ));
    }

    let mut channels = Vec::new();
    for cnode in chrom_nodes {
        let id = cnode.attr("id").unwrap_or("chromatogram").to_string();
        let kind = classify_mzml_chromatogram(cnode, &id);

        let mut bda_nodes = Vec::new();
        cnode.find_all("binaryDataArray", &mut bda_nodes);

        let mut times_min: Option<Vec<f64>> = None;
        let mut intensities: Option<Vec<f64>> = None;
        let mut x_unit = AxisUnit::Minutes;

        for bda in bda_nodes {
            let mut is_64bit = true;
            let mut is_zlib = false;
            let mut is_time = false;
            let mut is_intensity = false;

            for cv in bda.children_named("cvParam") {
                match cv.attr("accession").unwrap_or("") {
                    "MS:1000523" => is_64bit = true,
                    "MS:1000521" => is_64bit = false,
                    "MS:1000574" => is_zlib = true,
                    "MS:1000576" => is_zlib = false,
                    "MS:1000595" => {
                        is_time = true;
                        if let Some(u) = cv.attr("unitName")
                            && u.to_ascii_lowercase().starts_with("sec") {
                                x_unit = AxisUnit::Seconds;
                            }
                    }
                    "MS:1000515" => is_intensity = true,
                    _ => {}
                }
            }

            let bin_node = bda.first_child("binary").ok_or_else(|| {
                ChromIoError::InvalidXml(format!("mzML chromatogram '{id}' missing <binary>"))
            })?;
            let vals = decode_mzml_binary(
                bin_node.text.trim(),
                is_64bit,
                is_zlib,
                limits,
                &id,
            )?;
            if is_time {
                times_min = Some(vals);
            } else if is_intensity {
                intensities = Some(vals);
            }
        }

        let x = times_min.ok_or_else(|| {
            ChromIoError::MissingRequiredSeries(format!("mzML chromatogram '{id}' missing time array"))
        })?;
        let y = intensities.ok_or_else(|| {
            ChromIoError::MissingRequiredSeries(format!(
                "mzML chromatogram '{id}' missing intensity array"
            ))
        })?;
        if x.len() != y.len() {
            return Err(ChromIoError::InvalidXml(format!(
                "mzML chromatogram '{id}' time len ({}) != intensity len ({})",
                x.len(),
                y.len()
            )));
        }

        channels.push(ChromChannel {
            id: id.clone(),
            name: id,
            kind,
            x_unit,
            y_unit: "counts".into(),
            x,
            y,
            pda: None,
        });
    }

    let first = &channels[0];
    let t0 = *first.x.first().unwrap_or(&0.0);
    let t1 = *first.x.last().unwrap_or(&(t0 + 1.0));
    let raw_sha256 = sha256_hex(bytes);
    let run_id = root
        .attr("id")
        .map(ToString::to_string)
        .unwrap_or_else(|| format!("mzml-{}", &raw_sha256[..8]));

    let run = ChromRun {
        id: run_id.clone(),
        title: format!("LC-MS Run ({run_id})"),
        raw_sha256,
        modality: Modality::LcMs,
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

fn classify_mzml_chromatogram(node: &XmlNode, id: &str) -> ChannelKind {
    for cv in node.children_named("cvParam") {
        match cv.attr("accession").unwrap_or("") {
            "MS:1000235" => return ChannelKind::Tic,
            "MS:1000628" => return ChannelKind::Bpc,
            "MS:1000627" | "MS:1001473" => {
                let mz = cv
                    .attr("value")
                    .and_then(|s| s.parse::<f64>().ok())
                    .unwrap_or(500.0);
                return ChannelKind::Eic {
                    target_mz: mz,
                    ppm_tol: 10.0,
                };
            }
            _ => {}
        }
    }
    let lower = id.to_ascii_lowercase();
    if lower.contains("bpc") {
        ChannelKind::Bpc
    } else if lower.contains("eic") || lower.contains("xic") {
        ChannelKind::Eic {
            target_mz: 500.0,
            ppm_tol: 10.0,
        }
    } else {
        ChannelKind::Tic
    }
}

fn decode_mzml_binary(
    b64: &str,
    is_64bit: bool,
    is_zlib: bool,
    limits: &IoLimits,
    chrom_id: &str,
) -> Result<Vec<f64>, ChromIoError> {
    let cleaned: String = b64.chars().filter(|c| !c.is_ascii_whitespace()).collect();
    let decoded = BASE64
        .decode(cleaned.as_bytes())
        .map_err(|e| ChromIoError::InvalidXml(format!("base64 error in '{chrom_id}': {e}")))?;

    let raw = if is_zlib {
        let mut decoder = ZlibDecoder::new(decoded.as_slice());
        let mut limited = decoder
            .by_ref()
            .take((limits.max_uncompressed_bytes as u64) + 1);
        let mut buf = Vec::new();
        limited
            .read_to_end(&mut buf)
            .map_err(|e| ChromIoError::InvalidXml(format!("zlib error in '{chrom_id}': {e}")))?;
        if buf.len() > limits.max_uncompressed_bytes {
            return Err(ChromIoError::DecompressionBomb(format!(
                "mzML zlib array in '{chrom_id}' exceeded max_uncompressed_bytes {}",
                limits.max_uncompressed_bytes
            )));
        }
        if !decoded.is_empty() && buf.len() > 1024 {
            let ratio = buf.len() as f64 / decoded.len() as f64;
            if ratio > limits.max_compression_ratio {
                return Err(ChromIoError::DecompressionBomb(format!(
                    "mzML zlib ratio {ratio:.1}x in '{chrom_id}' exceeded limit {:.1}x",
                    limits.max_compression_ratio
                )));
            }
        }
        buf
    } else {
        decoded
    };

    let elem_size = if is_64bit { 8 } else { 4 };
    if !raw.len().is_multiple_of(elem_size) {
        return Err(ChromIoError::TruncatedInput(format!(
            "mzML binary length {} not divisible by {elem_size}",
            raw.len()
        )));
    }
    let n = raw.len() / elem_size;
    if n > limits.max_points_per_channel {
        return Err(ChromIoError::DecompressionBomb(format!(
            "mzML array length {n} exceeds limit {}",
            limits.max_points_per_channel
        )));
    }

    let mut out = Vec::with_capacity(n);
    for (i, chunk) in raw.chunks_exact(elem_size).enumerate() {
        let val = if is_64bit {
            f64::from_le_bytes(chunk.try_into().unwrap())
        } else {
            f32::from_le_bytes(chunk.try_into().unwrap()) as f64
        };
        if !val.is_finite() {
            return Err(ChromIoError::NonFiniteData {
                field: format!("mzml.{chrom_id}"),
                index: i,
            });
        }
        out.push(val);
    }
    Ok(out)
}
