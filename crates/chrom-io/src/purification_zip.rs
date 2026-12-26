use std::fmt::Write as _;

use chrom_model::{
    AxisUnit, ChannelKind, ChromChannel, ChromModelError, ChromRun, ColumnMetadata,
    DelayVolumeConfig, FractionMark, Modality, POSTURE_NOTICE, RunEvent, RunEventKind,
    SampleMetadata, TimeVolumeMap, ZipEntryInput, read_zip_guarded, sha256_hex, write_zip_entries,
};

use crate::error::ChromIoError;
use crate::limits::IoLimits;
use crate::xml_guard::parse_xml_guarded;

/// Binary float encoding used inside a purification ZIP archive curve stream.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SyntheticZipEncoding {
    F32Le,
    F64Le,
}

/// Curve descriptor for building clean-room synthetic purification ZIP archives.
#[derive(Debug, Clone)]
pub struct SyntheticZipCurve {
    pub id: String,
    pub name: String,
    pub kind: ChannelKind,
    pub x_unit: AxisUnit,
    pub y_unit: String,
    pub x: Vec<f64>,
    pub y: Vec<f64>,
    pub encoding: SyntheticZipEncoding,
}

/// Specification for generating a clean-room synthetic purification ZIP archive.
#[derive(Debug, Clone)]
pub struct SyntheticZipPurificationSpec {
    pub run_id: String,
    pub title: String,
    pub curves: Vec<SyntheticZipCurve>,
    pub fractions: Vec<FractionMark>,
    pub events: Vec<RunEvent>,
    pub column: ColumnMetadata,
    pub delay_config: DelayVolumeConfig,
    pub sample: SampleMetadata,
}

/// Clean-room parser for modern ZIP-bundled liquid purification run archives
/// containing an XML curve manifest (`Chrom.1.Xml`) and binary `f32`/`f64` XY arrays.
#[derive(Debug, Default)]
pub struct PurificationZipArchive;

impl PurificationZipArchive {
    /// Parse a purification ZIP archive from bytes under strict `IoLimits`.
    pub fn parse_bytes(bytes: &[u8], limits: &IoLimits) -> Result<ChromRun, ChromIoError> {
        let raw_sha256 = sha256_hex(bytes);
        let entries = read_zip_guarded(bytes, &limits.as_zip_limits()).map_err(|e| match e {
            ChromModelError::ZipSafetyLimit(msg) => ChromIoError::DecompressionBomb(msg),
            ChromModelError::ZipPathTraversal(p) => ChromIoError::ZipPathTraversal(p),
            other => ChromIoError::InvalidArchive(other.to_string()),
        })?;

        let (_, manifest_bytes) = entries
            .iter()
            .find(|(k, _)| {
                let lower = k.to_ascii_lowercase();
                lower == "chrom.1.xml" || lower.ends_with("/chrom.1.xml") || lower.ends_with(".xml")
            })
            .ok_or_else(|| {
                ChromIoError::InvalidArchive("purification ZIP missing Chrom.1.Xml manifest".into())
            })?;

        let xml_str = std::str::from_utf8(manifest_bytes).map_err(|_| {
            ChromIoError::InvalidXml("Chrom.1.Xml manifest is not valid UTF-8".into())
        })?;
        let root = parse_xml_guarded(xml_str, limits.max_xml_depth)?;

        let run_id = root
            .attr("id")
            .unwrap_or("purification-zip-run")
            .to_string();
        let title = root
            .attr("title")
            .unwrap_or("Purification Run")
            .to_string();

        // Parse ColumnMetadata (NEVER silently defaulting CV or flow-cell pathlength!)
        let mut column = ColumnMetadata::default();
        if let Some(col_node) = root.first_child("Column") {
            column.name = col_node.attr("name").map(ToString::to_string);
            column.chemistry = col_node.attr("chemistry").map(ToString::to_string);
            column.column_volume_ml = parse_opt_f64(col_node.attr("column_volume_ml"))?;
            column.void_volume_ml = parse_opt_f64(col_node.attr("void_volume_ml"))?;
            column.total_included_volume_ml =
                parse_opt_f64(col_node.attr("total_included_volume_ml"))?;
            column.flow_cell_pathlength_mm =
                parse_opt_f64(col_node.attr("flow_cell_pathlength_mm"))?;
            column.extinction_coeff_m_inv_cm_inv =
                parse_opt_f64(col_node.attr("extinction_coeff"))?;
            column.molecular_weight_da = parse_opt_f64(col_node.attr("molecular_weight_da"))?;
        }

        let mut delay_config = DelayVolumeConfig::default();
        if let Some(d_node) = root.first_child("Delay") {
            if let Some(v) = parse_opt_f64(d_node.attr("uv_to_fraction_ml"))? {
                delay_config.uv_to_fraction_ml = v;
            }
            if let Some(v) = parse_opt_f64(d_node.attr("uv_to_conductivity_ml"))? {
                delay_config.uv_to_conductivity_ml = v;
            }
        }

        let mut sample = SampleMetadata {
            sample_id: run_id.clone(),
            name: title.clone(),
            ..SampleMetadata::default()
        };
        if let Some(s_node) = root.first_child("Sample") {
            if let Some(v) = s_node.attr("sample_id") {
                sample.sample_id = v.to_string();
            }
            if let Some(v) = s_node.attr("name") {
                sample.name = v.to_string();
            }
            sample.construct_id = s_node.attr("construct_id").map(ToString::to_string);
            if let Some(buf) = s_node.attr("buffer_components") {
                sample.buffer_components = buf
                    .split(';')
                    .map(str::trim)
                    .filter(|s| !s.is_empty())
                    .map(ToString::to_string)
                    .collect();
            }
        }

        // Parse curves
        let mut channels = Vec::new();
        let mut curve_nodes = Vec::new();
        root.find_all("Curve", &mut curve_nodes);
        for cnode in curve_nodes {
            let id = cnode
                .attr("id")
                .ok_or_else(|| ChromIoError::InvalidXml("Curve missing 'id' attribute".into()))?
                .to_string();
            let name = cnode.attr("name").unwrap_or(&id).to_string();
            let kind_str = cnode.attr("kind").unwrap_or("uv");
            let wl = parse_opt_f64(cnode.attr("wavelength_nm"))?;
            let kind = parse_channel_kind(kind_str, wl)?;
            let x_unit = parse_axis_unit(cnode.attr("x_unit").unwrap_or("minutes"));
            let y_unit = cnode.attr("y_unit").unwrap_or("AU").to_string();
            let encoding = cnode.attr("encoding").unwrap_or("f64le");
            let data_file = cnode.attr("file").ok_or_else(|| {
                ChromIoError::InvalidXml(format!("Curve '{id}' missing 'file' attribute"))
            })?;

            let bin = entries.get(data_file).ok_or_else(|| {
                ChromIoError::InvalidArchive(format!(
                    "Curve '{id}' references missing binary entry '{data_file}'"
                ))
            })?;
            let (x, y) = decode_xy_binary(bin, encoding, &id, limits.max_points_per_channel)?;
            channels.push(ChromChannel {
                id,
                name,
                kind,
                x_unit,
                y_unit,
                x,
                y,
                pda: None,
            });
        }

        if channels.is_empty() {
            return Err(ChromIoError::MissingRequiredSeries(
                "purification ZIP contained no valid curves".into(),
            ));
        }

        // Parse logbook events (including Injection marker)
        let mut events = Vec::new();
        let mut event_nodes = Vec::new();
        root.find_all("Event", &mut event_nodes);
        for enode in event_nodes {
            let kind_str = enode.attr("kind").unwrap_or("custom");
            let label = enode.attr("label").unwrap_or(kind_str).to_string();
            let kind = match kind_str.to_ascii_lowercase().as_str() {
                "injection" => RunEventKind::Injection,
                "method_start" => RunEventKind::MethodStart,
                "gradient_start" => RunEventKind::GradientStart,
                "fraction_collection_start" => RunEventKind::FractionCollectionStart,
                "fraction_collection_end" => RunEventKind::FractionCollectionEnd,
                "pool_marker" => RunEventKind::PoolMarker,
                "alarm" => RunEventKind::Alarm,
                other => RunEventKind::Custom(other.to_string()),
            };
            let time_min = parse_opt_f64(enode.attr("time_min"))?;
            let volume_ml = parse_opt_f64(enode.attr("volume_ml"))?;
            events.push(RunEvent {
                kind,
                label,
                time_min,
                volume_ml,
            });
        }

        // Parse fractions
        let mut fractions = Vec::new();
        let mut frac_nodes = Vec::new();
        root.find_all("Fraction", &mut frac_nodes);
        for (idx, fnode) in frac_nodes.into_iter().enumerate() {
            let id = fnode
                .attr("id")
                .map(ToString::to_string)
                .unwrap_or_else(|| format!("F{}", idx + 1));
            let label = fnode.attr("label").unwrap_or(&id).to_string();
            let start_volume_ml = parse_opt_f64(fnode.attr("start_volume_ml"))?.ok_or_else(|| {
                ChromIoError::InvalidXml(format!("Fraction '{id}' missing start_volume_ml"))
            })?;
            let end_volume_ml = parse_opt_f64(fnode.attr("end_volume_ml"))?.ok_or_else(|| {
                ChromIoError::InvalidXml(format!("Fraction '{id}' missing end_volume_ml"))
            })?;
            let start_time_min = parse_opt_f64(fnode.attr("start_time_min"))?;
            let end_time_min = parse_opt_f64(fnode.attr("end_time_min"))?;
            let tube_index = fnode
                .attr("tube_index")
                .and_then(|s| s.parse::<usize>().ok())
                .unwrap_or(idx);
            fractions.push(FractionMark {
                id,
                label,
                start_volume_ml,
                end_volume_ml,
                start_time_min,
                end_time_min,
                tube_index,
            });
        }

        // Build TimeVolumeMap from dynamic Flow channel if present, zeroed at Injection event
        let injection_time_min = events
            .iter()
            .find_map(|e| {
                if e.kind == RunEventKind::Injection {
                    e.time_min
                } else {
                    None
                }
            })
            .unwrap_or(0.0);

        let time_volume_map = if let Some(flow_ch) = channels
            .iter()
            .find(|c| matches!(c.kind, ChannelKind::FlowRateMlMin))
        {
            let times_min: Vec<f64> = match flow_ch.x_unit {
                AxisUnit::Seconds => flow_ch.x.iter().map(|&s| s / 60.0).collect(),
                _ => flow_ch.x.clone(),
            };
            TimeVolumeMap::from_flow_profile(&times_min, &flow_ch.y, injection_time_min)?
        } else {
            // Fallback constant 1.0 mL/min map spanning primary channel x-range
            let primary = &channels[0];
            let t0 = *primary.x.first().unwrap_or(&0.0);
            let t1 = *primary.x.last().unwrap_or(&1.0);
            let end = if t1 > t0 { t1 } else { t0 + 1.0 };
            TimeVolumeMap::from_constant_flow(t0, end, 1.0, injection_time_min)?
        };

        let run = ChromRun {
            id: run_id,
            title,
            raw_sha256,
            modality: Modality::Purification,
            channels,
            fractions,
            events,
            time_volume_map,
            delay_config,
            column,
            sample,
            posture_notice: POSTURE_NOTICE.to_string(),
        };
        run.validate_finite()?;
        Ok(run)
    }
}

/// Build a clean-room synthetic purification ZIP archive (`Chrom.1.Xml` + binary XY arrays)
/// for deterministic tests and benchmarks.
pub fn build_synthetic_purification_zip(
    spec: &SyntheticZipPurificationSpec,
) -> Result<Vec<u8>, ChromIoError> {
    let mut xml = String::new();
    let _ = writeln!(&mut xml, r#"<?xml version="1.0" encoding="UTF-8"?>"#);
    let _ = writeln!(
        &mut xml,
        r#"<PurificationChromatogram version="1" id="{}" title="{}">"#,
        escape_xml(&spec.run_id),
        escape_xml(&spec.title)
    );

    // Column element
    let mut col_attrs = String::new();
    if let Some(ref n) = spec.column.name {
        let _ = write!(&mut col_attrs, r#" name="{}""#, escape_xml(n));
    }
    if let Some(ref c) = spec.column.chemistry {
        let _ = write!(&mut col_attrs, r#" chemistry="{}""#, escape_xml(c));
    }
    if let Some(v) = spec.column.column_volume_ml {
        let _ = write!(&mut col_attrs, r#" column_volume_ml="{v}""#);
    }
    if let Some(v) = spec.column.void_volume_ml {
        let _ = write!(&mut col_attrs, r#" void_volume_ml="{v}""#);
    }
    if let Some(v) = spec.column.total_included_volume_ml {
        let _ = write!(&mut col_attrs, r#" total_included_volume_ml="{v}""#);
    }
    if let Some(v) = spec.column.flow_cell_pathlength_mm {
        let _ = write!(&mut col_attrs, r#" flow_cell_pathlength_mm="{v}""#);
    }
    if let Some(v) = spec.column.extinction_coeff_m_inv_cm_inv {
        let _ = write!(&mut col_attrs, r#" extinction_coeff="{v}""#);
    }
    if let Some(v) = spec.column.molecular_weight_da {
        let _ = write!(&mut col_attrs, r#" molecular_weight_da="{v}""#);
    }
    let _ = writeln!(&mut xml, "  <Column{col_attrs}/>");
    let _ = writeln!(
        &mut xml,
        r#"  <Delay uv_to_fraction_ml="{}" uv_to_conductivity_ml="{}"/>"#,
        spec.delay_config.uv_to_fraction_ml, spec.delay_config.uv_to_conductivity_ml
    );
    let buf_joined = spec.sample.buffer_components.join(";");
    let _ = writeln!(
        &mut xml,
        r#"  <Sample sample_id="{}" name="{}" buffer_components="{}"/>"#,
        escape_xml(&spec.sample.sample_id),
        escape_xml(&spec.sample.name),
        escape_xml(&buf_joined)
    );

    let mut entries = Vec::new();
    let _ = writeln!(&mut xml, "  <Curves>");
    for curve in &spec.curves {
        if curve.x.len() != curve.y.len() {
            return Err(ChromIoError::InvalidArchive(format!(
                "curve '{}' x/y length mismatch",
                curve.id
            )));
        }
        let fname = format!("curves/{}.bin", curve.id);
        let enc_str = match curve.encoding {
            SyntheticZipEncoding::F32Le => "f32le",
            SyntheticZipEncoding::F64Le => "f64le",
        };
        let (kind_str, wl_attr) = match curve.kind {
            ChannelKind::UvAbsorbance { wavelength_nm } => {
                ("uv", format!(r#" wavelength_nm="{wavelength_nm}""#))
            }
            ChannelKind::ConductivityMsCm => ("conductivity", String::new()),
            ChannelKind::PercentBufferB => ("percent_b", String::new()),
            ChannelKind::PressureMpa => ("pressure", String::new()),
            ChannelKind::FlowRateMlMin => ("flow", String::new()),
            ChannelKind::Ph => ("ph", String::new()),
            ChannelKind::Tic => ("tic", String::new()),
            ChannelKind::Bpc => ("bpc", String::new()),
            ChannelKind::Eic { .. } => ("eic", String::new()),
            ChannelKind::PdaMatrix => ("pda", String::new()),
        };
        let x_unit_str = match curve.x_unit {
            AxisUnit::Minutes => "minutes",
            AxisUnit::Seconds => "seconds",
            AxisUnit::Milliliters => "milliliters",
            AxisUnit::ColumnVolumes => "column_volumes",
        };

        let _ = writeln!(
            &mut xml,
            r#"    <Curve id="{}" name="{}" kind="{}"{} x_unit="{}" y_unit="{}" encoding="{}" file="{}"/>"#,
            escape_xml(&curve.id),
            escape_xml(&curve.name),
            kind_str,
            wl_attr,
            x_unit_str,
            escape_xml(&curve.y_unit),
            enc_str,
            escape_xml(&fname),
        );

        let mut bin = Vec::new();
        let count = curve.x.len() as u32;
        bin.extend_from_slice(&count.to_le_bytes());
        match curve.encoding {
            SyntheticZipEncoding::F32Le => {
                for (&xv, &yv) in curve.x.iter().zip(curve.y.iter()) {
                    bin.extend_from_slice(&(xv as f32).to_le_bytes());
                    bin.extend_from_slice(&(yv as f32).to_le_bytes());
                }
            }
            SyntheticZipEncoding::F64Le => {
                for (&xv, &yv) in curve.x.iter().zip(curve.y.iter()) {
                    bin.extend_from_slice(&xv.to_le_bytes());
                    bin.extend_from_slice(&yv.to_le_bytes());
                }
            }
        }
        entries.push(ZipEntryInput {
            name: fname,
            data: bin,
            compress: true,
        });
    }
    let _ = writeln!(&mut xml, "  </Curves>");

    let _ = writeln!(&mut xml, "  <Events>");
    for ev in &spec.events {
        let kind_str = match &ev.kind {
            RunEventKind::Injection => "injection",
            RunEventKind::MethodStart => "method_start",
            RunEventKind::GradientStart => "gradient_start",
            RunEventKind::FractionCollectionStart => "fraction_collection_start",
            RunEventKind::FractionCollectionEnd => "fraction_collection_end",
            RunEventKind::PoolMarker => "pool_marker",
            RunEventKind::Alarm => "alarm",
            RunEventKind::Custom(s) => s.as_str(),
        };
        let mut extra = String::new();
        if let Some(t) = ev.time_min {
            let _ = write!(&mut extra, r#" time_min="{t}""#);
        }
        if let Some(v) = ev.volume_ml {
            let _ = write!(&mut extra, r#" volume_ml="{v}""#);
        }
        let _ = writeln!(
            &mut xml,
            r#"    <Event kind="{}" label="{}"{}/>"#,
            escape_xml(kind_str),
            escape_xml(&ev.label),
            extra
        );
    }
    let _ = writeln!(&mut xml, "  </Events>");

    let _ = writeln!(&mut xml, "  <Fractions>");
    for fr in &spec.fractions {
        let mut extra = String::new();
        if let Some(t) = fr.start_time_min {
            let _ = write!(&mut extra, r#" start_time_min="{t}""#);
        }
        if let Some(t) = fr.end_time_min {
            let _ = write!(&mut extra, r#" end_time_min="{t}""#);
        }
        let _ = writeln!(
            &mut xml,
            r#"    <Fraction id="{}" label="{}" start_volume_ml="{}" end_volume_ml="{}" tube_index="{}"{}/>"#,
            escape_xml(&fr.id),
            escape_xml(&fr.label),
            fr.start_volume_ml,
            fr.end_volume_ml,
            fr.tube_index,
            extra
        );
    }
    let _ = writeln!(&mut xml, "  </Fractions>");
    let _ = writeln!(&mut xml, "</PurificationChromatogram>");

    entries.insert(
        0,
        ZipEntryInput {
            name: "Chrom.1.Xml".into(),
            data: xml.into_bytes(),
            compress: true,
        },
    );

    Ok(write_zip_entries(&entries)?)
}

fn decode_xy_binary(
    bin: &[u8],
    encoding: &str,
    curve_id: &str,
    max_points: usize,
) -> Result<(Vec<f64>, Vec<f64>), ChromIoError> {
    if bin.len() < 4 {
        return Err(ChromIoError::TruncatedInput(format!(
            "binary curve '{curve_id}' shorter than 4-byte point count"
        )));
    }
    let count = u32::from_le_bytes([bin[0], bin[1], bin[2], bin[3]]) as usize;
    if count > max_points {
        return Err(ChromIoError::DecompressionBomb(format!(
            "curve '{curve_id}' count {count} exceeds max_points_per_channel {max_points}"
        )));
    }

    let stride = match encoding {
        "f32le" => 8usize,
        "f64le" => 16usize,
        other => {
            return Err(ChromIoError::InvalidArchive(format!(
                "unsupported binary curve encoding '{other}'"
            )));
        }
    };
    let expected_len = 4usize
        .checked_add(count.checked_mul(stride).ok_or_else(|| {
            ChromIoError::DecompressionBomb("binary curve byte size overflow".into())
        })?)
        .ok_or_else(|| ChromIoError::DecompressionBomb("binary curve byte size overflow".into()))?;
    if bin.len() < expected_len {
        return Err(ChromIoError::TruncatedInput(format!(
            "binary curve '{curve_id}' expected {expected_len} bytes, found {}",
            bin.len()
        )));
    }

    let mut x = Vec::with_capacity(count);
    let mut y = Vec::with_capacity(count);
    let mut off = 4usize;

    for i in 0..count {
        let (xv, yv) = if stride == 8 {
            let xb = [bin[off], bin[off + 1], bin[off + 2], bin[off + 3]];
            let yb = [bin[off + 4], bin[off + 5], bin[off + 6], bin[off + 7]];
            (f32::from_le_bytes(xb) as f64, f32::from_le_bytes(yb) as f64)
        } else {
            let xb: [u8; 8] = bin[off..off + 8].try_into().unwrap();
            let yb: [u8; 8] = bin[off + 8..off + 16].try_into().unwrap();
            (f64::from_le_bytes(xb), f64::from_le_bytes(yb))
        };
        off += stride;

        if !xv.is_finite() {
            return Err(ChromIoError::NonFiniteData {
                field: format!("{curve_id}.x"),
                index: i,
            });
        }
        if !yv.is_finite() {
            return Err(ChromIoError::NonFiniteData {
                field: format!("{curve_id}.y"),
                index: i,
            });
        }
        x.push(xv);
        y.push(yv);
    }

    Ok((x, y))
}

fn parse_channel_kind(kind: &str, wl: Option<f64>) -> Result<ChannelKind, ChromIoError> {
    match kind.to_ascii_lowercase().as_str() {
        "uv" | "uv_absorbance" => Ok(ChannelKind::UvAbsorbance {
            wavelength_nm: wl.unwrap_or(280.0),
        }),
        "conductivity" | "cond" => Ok(ChannelKind::ConductivityMsCm),
        "percent_b" | "pct_b" | "conc_b" => Ok(ChannelKind::PercentBufferB),
        "pressure" => Ok(ChannelKind::PressureMpa),
        "flow" | "flow_rate" => Ok(ChannelKind::FlowRateMlMin),
        "ph" => Ok(ChannelKind::Ph),
        "tic" => Ok(ChannelKind::Tic),
        "bpc" => Ok(ChannelKind::Bpc),
        other => Err(ChromIoError::InvalidXml(format!(
            "unrecognized curve kind '{other}'"
        ))),
    }
}

fn parse_axis_unit(s: &str) -> AxisUnit {
    match s.to_ascii_lowercase().as_str() {
        "seconds" | "s" | "sec" => AxisUnit::Seconds,
        "milliliters" | "ml" => AxisUnit::Milliliters,
        "column_volumes" | "cv" => AxisUnit::ColumnVolumes,
        _ => AxisUnit::Minutes,
    }
}

fn parse_opt_f64(opt: Option<&str>) -> Result<Option<f64>, ChromIoError> {
    match opt {
        None => Ok(None),
        Some(s) => {
            let v: f64 = s
                .trim()
                .parse()
                .map_err(|_| ChromIoError::InvalidXml(format!("invalid float '{s}'")))?;
            if !v.is_finite() {
                return Err(ChromIoError::NonFiniteData {
                    field: "xml_attr".into(),
                    index: 0,
                });
            }
            Ok(Some(v))
        }
    }
}

fn escape_xml(s: &str) -> String {
    s.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
}
