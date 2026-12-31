use std::collections::BTreeMap;
use std::fmt::Write as _;

use chrom_model::{
    AxisUnit, ChannelKind, ChromChannel, ChromModelError, ChromRun, ColumnMetadata,
    DelayVolumeConfig, FractionMark, Modality, POSTURE_NOTICE, RunEvent, RunEventKind,
    SampleMetadata, TimeVolumeMap, ZipEntryInput, ZipGuardLimits, read_zip_guarded, sha256_hex,
    write_zip_entries,
};

use crate::error::ChromIoError;
use crate::limits::IoLimits;
use crate::xml_guard::{XmlNode, parse_xml_guarded};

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
/// containing an XML curve manifest (`Chrom.1.Xml`) and binary `f32`/`f64` or
/// nested-ZIP `.NET` NRBF / raw-float curve arrays.
#[derive(Debug, Default)]
pub struct PurificationZipArchive;

impl PurificationZipArchive {
    /// Parse a purification ZIP archive from bytes under strict `IoLimits`.
    /// Supports both single- and multi-chromatogram FPLC `<Chromatogram>` XML bundles
    /// (e.g. `Chrom.1.Xml` + `Column Performance Test.Xml`) as well as synthetic
    /// `<PurificationChromatogram>` manifests.
    pub fn parse_bytes(bytes: &[u8], limits: &IoLimits) -> Result<ChromRun, ChromIoError> {
        let raw_sha256 = sha256_hex(bytes);
        let entries = read_zip_guarded(bytes, &limits.as_zip_limits()).map_err(map_zip_err)?;

        // Collect all candidate `.xml` manifests (Chrom.1.Xml prioritized first)
        let candidate_xmls = collect_candidate_manifest_entries(&entries);
        if candidate_xmls.is_empty() {
            return Err(ChromIoError::InvalidArchive(
                "purification ZIP missing Chrom.1.Xml manifest".into(),
            ));
        }

        // Parse any `<Chromatogram>` XML manifests (supports multi-chromatogram FPLC bundles!)
        let mut fplc_manifests: Vec<(&str, XmlNode)> = Vec::new();
        let mut first_non_fplc: Option<XmlNode> = None;
        let mut first_xml_err: Option<ChromIoError> = None;

        for (name, raw_xml) in &candidate_xmls {
            match decode_xml_text(raw_xml)
                .and_then(|s| parse_xml_guarded(&s, limits.max_xml_depth))
            {
                Ok(root) => {
                    if root.tag == "Chromatogram" {
                        fplc_manifests.push((*name, root));
                    } else if first_non_fplc.is_none() {
                        first_non_fplc = Some(root);
                    }
                }
                Err(e) => {
                    if first_xml_err.is_none() {
                        first_xml_err = Some(e);
                    }
                }
            }
        }

        if !fplc_manifests.is_empty() {
            return parse_fplc_chromatogram_xmls(
                &fplc_manifests,
                &entries,
                bytes.len(),
                raw_sha256,
                limits,
            );
        }

        if let Some(root) = first_non_fplc {
            return parse_synthetic_purification_xml(&root, &entries, raw_sha256, limits);
        }

        Err(first_xml_err.unwrap_or_else(|| {
            ChromIoError::InvalidArchive("purification ZIP missing Chrom.1.Xml manifest".into())
        }))
    }
}

fn map_zip_err(e: ChromModelError) -> ChromIoError {
    match e {
        ChromModelError::ZipSafetyLimit(msg) => ChromIoError::DecompressionBomb(msg),
        ChromModelError::ZipPathTraversal(p) => ChromIoError::ZipPathTraversal(p),
        other => ChromIoError::InvalidArchive(other.to_string()),
    }
}

fn collect_candidate_manifest_entries(entries: &BTreeMap<String, Vec<u8>>) -> Vec<(&str, &[u8])> {
    let base_lower = |k: &str| -> String {
        k.replace('\\', "/")
            .rsplit('/')
            .next()
            .unwrap_or(k)
            .to_ascii_lowercase()
    };

    let mut ranked: Vec<(u8, &str, &[u8])> = Vec::new();
    for (k, v) in entries {
        let b = base_lower(k);
        if !b.ends_with(".xml") {
            continue;
        }
        if b == "manifest.xml" || b == "result.xml" || b == "evaluationlog.xml" {
            continue;
        }
        let prio = if b == "chrom.1.xml" {
            0
        } else if b.ends_with("chrom.1.xml") {
            1
        } else if b.contains("chrom.") {
            2
        } else {
            3
        };
        ranked.push((prio, k.as_str(), v.as_slice()));
    }
    ranked.sort_by(|a, b| a.0.cmp(&b.0).then_with(|| a.1.cmp(b.1)));
    if ranked.is_empty() {
        return entries
            .iter()
            .filter(|(k, _)| k.to_ascii_lowercase().ends_with(".xml"))
            .map(|(k, v)| (k.as_str(), v.as_slice()))
            .collect();
    }
    ranked.into_iter().map(|(_, k, v)| (k, v)).collect()
}

fn decode_xml_text(bytes: &[u8]) -> Result<String, ChromIoError> {
    if bytes.starts_with(&[0xFF, 0xFE]) {
        let payload = &bytes[2..];
        let mut u16s = Vec::with_capacity(payload.len() / 2);
        for chunk in payload.as_chunks::<2>().0 {
            u16s.push(u16::from_le_bytes(*chunk));
        }
        return String::from_utf16(&u16s)
            .map_err(|_| ChromIoError::InvalidXml("manifest is invalid UTF-16LE".into()));
    }
    if bytes.starts_with(&[0xFE, 0xFF]) {
        let payload = &bytes[2..];
        let mut u16s = Vec::with_capacity(payload.len() / 2);
        for chunk in payload.as_chunks::<2>().0 {
            u16s.push(u16::from_be_bytes(*chunk));
        }
        return String::from_utf16(&u16s)
            .map_err(|_| ChromIoError::InvalidXml("manifest is invalid UTF-16BE".into()));
    }
    let slice = bytes.strip_prefix(&[0xEF, 0xBB, 0xBF]).unwrap_or(bytes);
    let s = std::str::from_utf8(slice).map_err(|_| {
        ChromIoError::InvalidXml("Chrom.1.Xml manifest is not valid UTF-8".into())
    })?;
    Ok(s.to_string())
}

fn parse_synthetic_purification_xml(
    root: &XmlNode,
    entries: &BTreeMap<String, Vec<u8>>,
    raw_sha256: String,
    limits: &IoLimits,
) -> Result<ChromRun, ChromIoError> {
    let run_id = root
        .attr("id")
        .unwrap_or("purification-zip-run")
        .to_string();
    let title = root.attr("title").unwrap_or("Purification Run").to_string();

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

    let mut channels = Vec::new();
    let mut curve_nodes = Vec::new();
    root.find_all("Curve", &mut curve_nodes);
    if curve_nodes.len() > limits.max_entries {
        return Err(ChromIoError::DecompressionBomb(format!(
            "purification XML curve count {} exceeds max_entries {}",
            curve_nodes.len(),
            limits.max_entries
        )));
    }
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

    let time_volume_map = build_time_volume_map(&channels, &events)?;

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
        integration_overrides: None,
    };
    run.validate_finite()?;
    Ok(run)
}

/// Clean-room parser for one or more real FPLC `<Chromatogram>` XML manifests with nested
/// curve `.zip` entries storing `.NET` NRBF `ArraySinglePrimitive` or packed IEEE-754 floats.
/// Enforces `<Curve>` count cap (`limits.max_entries`) and cumulative decompression ratio
/// across outer + nested depth-2 ZIP layers.
fn parse_fplc_chromatogram_xmls(
    manifests: &[(&str, XmlNode)],
    entries: &BTreeMap<String, Vec<u8>>,
    outer_compressed_bytes: usize,
    raw_sha256: String,
    limits: &IoLimits,
) -> Result<ChromRun, ChromIoError> {
    let (_primary_name, primary_root) = &manifests[0];
    let primary_chrom_name = child_text(primary_root, "ChromatogramName")
        .filter(|s| !s.is_empty())
        .unwrap_or("Chrom.1");
    let run_id = child_text(primary_root, "ChromatogramID")
        .filter(|s| !s.is_empty())
        .map(ToString::to_string)
        .unwrap_or_else(|| format!("fplc-{}", &raw_sha256[..8]));
    let title = if manifests.len() > 1 {
        format!(
            "FPLC Purification ({primary_chrom_name}, {} chromatograms)",
            manifests.len()
        )
    } else {
        format!("FPLC Purification ({primary_chrom_name})")
    };

    let mut column = ColumnMetadata::default();

    // Track total bytes decompressed across outer + nested curve ZIPs (recursion depth <= 2)
    let outer_total: usize = entries.values().map(Vec::len).sum();
    let mut nested_bytes_used: usize = outer_total;
    let mut total_curves_seen: usize = 0;

    let mut channels = Vec::new();
    let mut events = Vec::new();
    let mut frac_marks_raw: Vec<(Option<f64>, Option<f64>, String)> = Vec::new();

    for (m_idx, (manifest_name, root)) in manifests.iter().enumerate() {
        let chrom_name: String = child_text(root, "ChromatogramName")
            .filter(|s| !s.is_empty())
            .map(ToString::to_string)
            .unwrap_or_else(|| {
                manifest_name
                    .rsplit(['/', '\\'])
                    .next()
                    .unwrap_or("Chrom")
                    .trim_end_matches(".Xml")
                    .trim_end_matches(".xml")
                    .to_string()
            });
        let global_vol_unit = child_text(root, "VolumeUnit").unwrap_or("ml");
        let global_time_unit = child_text(root, "TimeUnit").unwrap_or("min");

        if column.column_volume_ml.is_none()
            && let Some(cv_str) = child_text(root, "ColumnVolume")
            && let Ok(cv) = cv_str.parse::<f64>()
            && cv.is_finite()
            && cv > 0.0
        {
            column.column_volume_ml = Some(cv);
        }

        let mut curve_nodes = Vec::new();
        if let Some(curves_parent) = root.first_child("Curves") {
            curves_parent.find_all("Curve", &mut curve_nodes);
        } else {
            root.find_all("Curve", &mut curve_nodes);
        }

        total_curves_seen = total_curves_seen.saturating_add(curve_nodes.len());
        if total_curves_seen > limits.max_entries {
            return Err(ChromIoError::DecompressionBomb(format!(
                "FPLC XML curve count {total_curves_seen} exceeds max_entries {}",
                limits.max_entries
            )));
        }

        for cnode in curve_nodes {
            let base_name = child_text(cnode, "Name")
                .or_else(|| cnode.attr("Name"))
                .filter(|s| !s.is_empty())
                .unwrap_or("Curve")
                .to_string();
            let display_name = if m_idx == 0 {
                base_name.clone()
            } else {
                format!("{chrom_name}: {base_name}")
            };
            let data_type = cnode.attr("CurveDataType").unwrap_or("");
            let vol_unit = child_text(cnode, "VolumeUnit").unwrap_or(global_vol_unit);
            let time_unit = child_text(cnode, "TimeUnit").unwrap_or(global_time_unit);
            let amp_unit = child_text(cnode, "AmplitudeUnit")
                .filter(|s| !s.is_empty())
                .unwrap_or_else(|| default_unit_for_fplc_curve(&base_name, data_type))
                .to_string();

            if column.column_volume_ml.is_none()
                && let Some(cv_str) = child_text(cnode, "ColumnVolume")
                && let Ok(cv) = cv_str.parse::<f64>()
                && cv.is_finite()
                && cv > 0.0
            {
                column.column_volume_ml = Some(cv);
            }

            // Locate <BinaryCurvePointsFileName> inside <CurvePoints><CurvePoint>
            let mut bin_ref_nodes = Vec::new();
            cnode.find_all("BinaryCurvePointsFileName", &mut bin_ref_nodes);
            let Some(bin_ref) = bin_ref_nodes
                .into_iter()
                .map(|n| n.text.trim())
                .find(|s| !s.is_empty())
            else {
                continue;
            };

            let Some(nested_bytes) = find_nested_curve_entry(entries, bin_ref, manifest_name) else {
                continue;
            };
            if nested_bytes.is_empty() {
                continue;
            }

            // Remaining decompression budget across all nested curve ZIPs (depth = 2, no deeper)
            let remaining_budget = limits
                .max_uncompressed_bytes
                .saturating_sub(nested_bytes_used);
            if remaining_budget == 0 {
                return Err(ChromIoError::DecompressionBomb(format!(
                    "nested curve ZIP budget exceeded max_uncompressed_bytes {}",
                    limits.max_uncompressed_bytes
                )));
            }
            let nested_limits = ZipGuardLimits {
                max_compressed_bytes: limits.max_file_bytes,
                max_uncompressed_bytes: remaining_budget,
                max_entries: limits.max_entries,
                max_compression_ratio: limits.max_compression_ratio,
            };

            let nested_entries = match read_zip_guarded(nested_bytes, &nested_limits) {
                Ok(m) => m,
                Err(ChromModelError::ZipSafetyLimit(msg)) => {
                    return Err(ChromIoError::DecompressionBomb(msg));
                }
                Err(ChromModelError::ZipPathTraversal(p)) => {
                    return Err(ChromIoError::ZipPathTraversal(p));
                }
                Err(_) => continue,
            };
            let extracted_here: usize = nested_entries.values().map(Vec::len).sum();
            nested_bytes_used = nested_bytes_used.saturating_add(extracted_here);

            // Enforce cumulative compression ratio across nested depth-2 ZIPs vs outer archive size
            if outer_compressed_bytes > 0 && nested_bytes_used > 64 * 1024 {
                let cum_ratio = nested_bytes_used as f64 / outer_compressed_bytes as f64;
                if cum_ratio > limits.max_compression_ratio {
                    return Err(ChromIoError::DecompressionBomb(format!(
                        "cumulative nested ZIP compression ratio {cum_ratio:.1}x exceeds limit {:.1}x",
                        limits.max_compression_ratio
                    )));
                }
            }

            let vol_bytes = nested_entries
                .iter()
                .find(|(k, _)| k.eq_ignore_ascii_case("CoordinateData.Volumes"))
                .map(|(_, v)| v.as_slice());
            let amp_bytes = nested_entries
                .iter()
                .find(|(k, _)| k.eq_ignore_ascii_case("CoordinateData.Amplitudes"))
                .map(|(_, v)| v.as_slice());
            let vol_dtype = nested_entries
                .iter()
                .find(|(k, _)| k.eq_ignore_ascii_case("CoordinateData.VolumesDataType"))
                .map(|(_, v)| String::from_utf8_lossy(v).to_string());
            let amp_dtype = nested_entries
                .iter()
                .find(|(k, _)| k.eq_ignore_ascii_case("CoordinateData.AmplitudesDataType"))
                .map(|(_, v)| String::from_utf8_lossy(v).to_string());

            let (Some(vb), Some(ab)) = (vol_bytes, amp_bytes) else {
                continue;
            };
            if vb.is_empty() || ab.is_empty() {
                continue;
            }

            let x_raw =
                decode_nrbf_or_raw_floats(vb, vol_dtype.as_deref(), limits.max_points_per_channel)?;
            let y_raw =
                decode_nrbf_or_raw_floats(ab, amp_dtype.as_deref(), limits.max_points_per_channel)?;
            let n = x_raw.len().min(y_raw.len());
            if n == 0 {
                continue;
            }
            let mut x = Vec::with_capacity(n);
            let mut y = Vec::with_capacity(n);
            for (&xv, &yv) in x_raw[..n].iter().zip(y_raw[..n].iter()) {
                if xv.is_finite() && yv.is_finite() {
                    x.push(xv);
                    y.push(yv);
                }
            }
            if x.is_empty() {
                continue;
            }

            let x_unit = if !vol_unit.is_empty() {
                parse_axis_unit(vol_unit)
            } else {
                parse_axis_unit(time_unit)
            };
            let kind = infer_fplc_curve_kind(&base_name, data_type);
            let id = make_unique_id(&display_name, channels.len(), &channels);

            channels.push(ChromChannel {
                id,
                name: display_name,
                kind,
                x_unit,
                y_unit: amp_unit,
                x,
                y,
                pda: None,
            });
        }

        // Parse <EventCurves> (Fraction, Injection, Logbook/Method)
        let mut ec_nodes = Vec::new();
        root.find_all("EventCurve", &mut ec_nodes);
        for ec in ec_nodes {
            let ec_type = ec
                .attr("EventCurveType")
                .or_else(|| child_text(ec, "EventCurveType"))
                .unwrap_or("")
                .to_ascii_lowercase();
            let mut ev_nodes = Vec::new();
            ec.find_all("Event", &mut ev_nodes);
            for ev in ev_nodes {
                let ev_type = ev.attr("EventType").unwrap_or("").to_ascii_lowercase();
                let ev_sub = ev.attr("EventSubType").unwrap_or("");
                let time_min = child_text(ev, "EventTime")
                    .and_then(|s| s.parse::<f64>().ok())
                    .filter(|v| v.is_finite());
                let volume_ml = child_text(ev, "EventVolume")
                    .and_then(|s| s.parse::<f64>().ok())
                    .filter(|v| v.is_finite());
                let text = child_text(ev, "EventText").unwrap_or("").trim().to_string();

                if ec_type == "fraction" || ev_type == "fraction" {
                    let lbl = if text.is_empty() {
                        format!("F{}", frac_marks_raw.len() + 1)
                    } else {
                        text
                    };
                    frac_marks_raw.push((volume_ml, time_min, lbl));
                } else if ec_type == "injection" || ev_type == "injection" {
                    events.push(RunEvent {
                        kind: RunEventKind::Injection,
                        label: if text.is_empty() {
                            "Injection".into()
                        } else {
                            text
                        },
                        time_min,
                        volume_ml,
                    });
                } else {
                    let label = if !text.is_empty() {
                        text
                    } else if !ev_sub.is_empty() {
                        ev_sub.to_string()
                    } else if !ev_type.is_empty() {
                        ev_type.clone()
                    } else {
                        "Method".into()
                    };
                    let lower_lbl = label.to_ascii_lowercase();
                    let kind = if lower_lbl.contains("injection") {
                        RunEventKind::Injection
                    } else if lower_lbl.contains("gradient") {
                        RunEventKind::GradientStart
                    } else if lower_lbl.contains("alarm") || lower_lbl.contains("error") {
                        RunEventKind::Alarm
                    } else if lower_lbl.contains("method")
                        || ev_sub.eq_ignore_ascii_case("BlockStart")
                    {
                        RunEventKind::MethodStart
                    } else {
                        RunEventKind::Custom(if ev_type.is_empty() {
                            "logbook".into()
                        } else {
                            ev_type
                        })
                    };
                    events.push(RunEvent {
                        kind,
                        label,
                        time_min,
                        volume_ml,
                    });
                }
            }
        }
    }

    if channels.is_empty() {
        return Err(ChromIoError::MissingRequiredSeries(
            "FPLC purification ZIP contained no non-empty binary curves".into(),
        ));
    }

    let max_vol = channels
        .iter()
        .filter_map(|c| c.x.last().copied())
        .fold(0.0_f64, f64::max);
    let mut fractions = Vec::new();
    for (idx, (v_opt, t_opt, lbl)) in frac_marks_raw.iter().enumerate() {
        let Some(start_v) = *v_opt else {
            continue;
        };
        let end_v = frac_marks_raw
            .get(idx + 1)
            .and_then(|(nv, _, _)| *nv)
            .unwrap_or(max_vol.max(start_v));
        let end_t = frac_marks_raw.get(idx + 1).and_then(|(_, nt, _)| *nt);
        fractions.push(FractionMark {
            id: format!("frac_{}", idx + 1),
            label: lbl.clone(),
            start_volume_ml: start_v,
            end_volume_ml: end_v.max(start_v),
            start_time_min: *t_opt,
            end_time_min: end_t,
            tube_index: idx,
        });
    }

    let time_volume_map = build_time_volume_map(&channels, &events)?;

    let run = ChromRun {
        id: run_id.clone(),
        title: title.clone(),
        raw_sha256,
        modality: Modality::Purification,
        channels,
        fractions,
        events,
        time_volume_map,
        delay_config: DelayVolumeConfig::default(),
        column,
        sample: SampleMetadata {
            sample_id: run_id,
            name: title,
            ..SampleMetadata::default()
        },
        posture_notice: POSTURE_NOTICE.to_string(),
        integration_overrides: None,
    };
    run.validate_finite()?;
    Ok(run)
}

fn find_nested_curve_entry<'a>(
    entries: &'a BTreeMap<String, Vec<u8>>,
    bin_ref: &str,
    manifest_name: &str,
) -> Option<&'a [u8]> {
    let norm_ref = bin_ref.replace('\\', "/");
    let ref_leaf = norm_ref
        .rsplit('/')
        .next()
        .unwrap_or(&norm_ref)
        .to_ascii_lowercase();
    let ref_leaf_zip = if ref_leaf.ends_with(".zip") {
        ref_leaf.clone()
    } else {
        format!("{ref_leaf}.zip")
    };
    let manifest_dir = manifest_name
        .replace('\\', "/")
        .rsplit_once('/')
        .map(|(d, _)| d.to_ascii_lowercase())
        .unwrap_or_default();

    // 1. Exact path match (case-insensitive)
    if let Some((_, v)) = entries.iter().find(|(k, _)| {
        let kl = k.replace('\\', "/").to_ascii_lowercase();
        kl == norm_ref.to_ascii_lowercase() || kl == format!("{}.zip", norm_ref.to_ascii_lowercase())
    }) {
        return Some(v.as_slice());
    }
    // 2. Same directory exact basename or `Copy of <leaf>` match
    if !manifest_dir.is_empty()
        && let Some((_, v)) = entries.iter().find(|(k, _)| {
            let kl = k.replace('\\', "/").to_ascii_lowercase();
            let (dir, leaf) = kl.rsplit_once('/').unwrap_or(("", &kl));
            dir == manifest_dir
                && (leaf == ref_leaf
                    || leaf == ref_leaf_zip
                    || leaf.ends_with(&format!(" {ref_leaf}"))
                    || leaf.ends_with(&format!(" {ref_leaf_zip}")))
        })
    {
        return Some(v.as_slice());
    }
    // 3. Any-directory basename / `Copy of <leaf>` match
    entries
        .iter()
        .find(|(k, _)| {
            let kl = k.replace('\\', "/").to_ascii_lowercase();
            let leaf = kl.rsplit('/').next().unwrap_or(&kl);
            leaf == ref_leaf
                || leaf == ref_leaf_zip
                || leaf.ends_with(&format!(" {ref_leaf}"))
                || leaf.ends_with(&format!(" {ref_leaf_zip}"))
        })
        .map(|(_, v)| v.as_slice())
}

/// Decode a `.NET` NRBF `ArraySinglePrimitive` (`0x0F`, `0x0B`=`f32le`, `0x06`=`f64le`)
/// OR raw packed little-endian `f32`/`f64` array guided by `*DataType`.
/// Handles truncated/trimmed test arrays gracefully without panicking.
fn decode_nrbf_or_raw_floats(
    bytes: &[u8],
    dtype_hint: Option<&str>,
    max_points: usize,
) -> Result<Vec<f64>, ChromIoError> {
    if bytes.is_empty() {
        return Ok(Vec::new());
    }

    // Check for .NET BinaryFormatter (NRBF) SerializedStreamHeader magic:
    // recordType=0x00, headerId=-1i32 ([5..9]), majorVersion=1i32 ([9..13])
    let looks_like_nrbf = bytes.len() >= 17
        && bytes[0] == 0x00
        && bytes[5..9] == [0xFF, 0xFF, 0xFF, 0xFF]
        && bytes[9..13] == [0x01, 0x00, 0x00, 0x00];
    if looks_like_nrbf {
        if bytes.len() < 27 || bytes[17] != 0x0F {
            return Err(ChromIoError::InvalidArchive(format!(
                "unsupported or truncated NRBF curve record layout (len={}, record_type={})",
                bytes.len(),
                bytes.get(17).map(|b| format!("0x{b:02x}")).unwrap_or_else(|| "eof".into())
            )));
        }
        // ArraySinglePrimitive: [17]=0x0F, [18..22]=objectId, [22..26]=length, [26]=primitiveType
        let declared_len = u32::from_le_bytes([bytes[22], bytes[23], bytes[24], bytes[25]]) as usize;
        let prim_type = bytes[26];
        let payload = &bytes[27..];

        // Strip optional trailing NRBF MessageEnd (0x0B) byte if present beyond exact count
        match prim_type {
            0x0B => {
                // Single (f32le)
                let avail = payload.len() / 4;
                let n = declared_len.min(avail);
                if n > max_points {
                    return Err(ChromIoError::DecompressionBomb(format!(
                        "NRBF f32 array length {n} exceeds max_points_per_channel {max_points}"
                    )));
                }
                let mut out = Vec::with_capacity(n);
                for chunk in payload[..n * 4].as_chunks::<4>().0 {
                    out.push(f32::from_le_bytes(*chunk) as f64);
                }
                return Ok(out);
            }
            0x06 => {
                // Double (f64le)
                let avail = payload.len() / 8;
                let n = declared_len.min(avail);
                if n > max_points {
                    return Err(ChromIoError::DecompressionBomb(format!(
                        "NRBF f64 array length {n} exceeds max_points_per_channel {max_points}"
                    )));
                }
                let mut out = Vec::with_capacity(n);
                for chunk in payload[..n * 8].as_chunks::<8>().0 {
                    out.push(f64::from_le_bytes(*chunk));
                }
                return Ok(out);
            }
            other => {
                return Err(ChromIoError::InvalidArchive(format!(
                    "unsupported NRBF primitive array type 0x{other:02x}"
                )));
            }
        }
    }

    // Raw packed little-endian IEEE-754 floats (System.Single[] or System.Double[])
    let is_f64 = dtype_hint
        .map(|s| s.to_ascii_lowercase().contains("double"))
        .unwrap_or(false);
    if is_f64 {
        let n = bytes.len() / 8;
        if n > max_points {
            return Err(ChromIoError::DecompressionBomb(format!(
                "raw f64 curve length {n} exceeds max_points_per_channel {max_points}"
            )));
        }
        let mut out = Vec::with_capacity(n);
        for chunk in bytes[..n * 8].as_chunks::<8>().0 {
            out.push(f64::from_le_bytes(*chunk));
        }
        Ok(out)
    } else {
        let n = bytes.len() / 4;
        if n > max_points {
            return Err(ChromIoError::DecompressionBomb(format!(
                "raw f32 curve length {n} exceeds max_points_per_channel {max_points}"
            )));
        }
        let mut out = Vec::with_capacity(n);
        for chunk in bytes[..n * 4].as_chunks::<4>().0 {
            out.push(f32::from_le_bytes(*chunk) as f64);
        }
        Ok(out)
    }
}

fn build_time_volume_map(
    channels: &[ChromChannel],
    events: &[RunEvent],
) -> Result<TimeVolumeMap, ChromIoError> {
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

    if let Some(flow_ch) = channels
        .iter()
        .find(|c| matches!(c.kind, ChannelKind::FlowRateMlMin))
        && flow_ch.x.len() >= 2
    {
        let times_min: Vec<f64> = match flow_ch.x_unit {
            AxisUnit::Seconds => flow_ch.x.iter().map(|&s| s / 60.0).collect(),
            _ => flow_ch.x.clone(),
        };
        if let Ok(map) = TimeVolumeMap::from_flow_profile(&times_min, &flow_ch.y, injection_time_min)
        {
            return Ok(map);
        }
    }

    // Fallback constant 1.0 mL/min map spanning primary channel x-range (converting Seconds -> Minutes)
    let primary = &channels[0];
    let to_min = |v: f64| match primary.x_unit {
        AxisUnit::Seconds => v / 60.0,
        AxisUnit::Minutes | AxisUnit::Milliliters | AxisUnit::ColumnVolumes => v,
    };
    let t0 = primary
        .x
        .first()
        .copied()
        .map(to_min)
        .filter(|v| v.is_finite())
        .unwrap_or(0.0);
    let t1 = primary
        .x
        .last()
        .copied()
        .map(to_min)
        .filter(|v| v.is_finite())
        .unwrap_or(t0 + 1.0);
    let end = if t1 > t0 { t1 } else { t0 + 1.0 };
    Ok(TimeVolumeMap::from_constant_flow(
        t0,
        end,
        1.0,
        injection_time_min,
    )?)
}

fn child_text<'a>(node: &'a XmlNode, tag: &str) -> Option<&'a str> {
    node.first_child(tag).map(|c| c.text.trim())
}

fn infer_fplc_curve_kind(name: &str, data_type: &str) -> ChannelKind {
    let ln = name.to_ascii_lowercase();
    let lt = data_type.to_ascii_lowercase();
    if lt == "uv" || ln.starts_with("uv") {
        let wl = extract_wavelength_from_name(&ln).unwrap_or(280.0);
        ChannelKind::UvAbsorbance { wavelength_nm: wl }
    } else if lt == "conductivity" || ln.contains("cond") {
        ChannelKind::ConductivityMsCm
    } else if lt == "concentration" || ln.contains("conc b") || ln.contains("%b") {
        ChannelKind::PercentBufferB
    } else if lt == "pressure" || ln.contains("press") {
        ChannelKind::PressureMpa
    } else if lt == "flow" || ln.contains("flow") {
        ChannelKind::FlowRateMlMin
    } else if lt == "ph" || ln == "ph" || ln.starts_with("ph ") {
        ChannelKind::Ph
    } else {
        ChannelKind::Other {
            label: name.to_string(),
        }
    }
}

fn extract_wavelength_from_name(lower: &str) -> Option<f64> {
    // e.g. "uv 1_280", "uv 2_260", "uv 214", "uv254"
    for token in lower.split(|c: char| !c.is_ascii_digit()) {
        if token.len() == 3
            && let Ok(v) = token.parse::<f64>()
            && (190.0..=900.0).contains(&v)
        {
            return Some(v);
        }
    }
    None
}

fn default_unit_for_fplc_curve(name: &str, data_type: &str) -> &'static str {
    let ln = name.to_ascii_lowercase();
    let lt = data_type.to_ascii_lowercase();
    if lt == "uv" || ln.starts_with("uv") {
        "mAU"
    } else if lt == "conductivity" || ln.contains("cond") {
        "mS/cm"
    } else if lt == "concentration" || ln.contains("conc") {
        "%"
    } else if lt == "pressure" || ln.contains("press") {
        "MPa"
    } else if lt == "flow" || ln.contains("flow") {
        "mL/min"
    } else if lt == "ph" || ln == "ph" {
        "pH"
    } else {
        "AU"
    }
}

fn make_unique_id(name: &str, idx: usize, existing: &[ChromChannel]) -> String {
    let mut base = String::with_capacity(name.len());
    for c in name.chars() {
        if c.is_ascii_alphanumeric() {
            base.push(c.to_ascii_lowercase());
        } else if !base.ends_with('_') {
            base.push('_');
        }
    }
    let clean = base.trim_matches('_');
    let candidate = if clean.is_empty() {
        format!("curve_{idx}")
    } else {
        clean.to_string()
    };
    if existing.iter().any(|c| c.id == candidate) {
        format!("{candidate}_{idx}")
    } else {
        candidate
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
        let (kind_str, wl_attr) = match &curve.kind {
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
            ChannelKind::Srm { .. } => ("srm", String::new()),
            ChannelKind::PdaMatrix => ("pda", String::new()),
            ChannelKind::Other { .. } => ("other", String::new()),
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
        "other" => Ok(ChannelKind::Other {
            label: "other".into(),
        }),
        other => Err(ChromIoError::InvalidXml(format!(
            "unrecognized curve kind '{other}'"
        ))),
    }
}

fn parse_axis_unit(s: &str) -> AxisUnit {
    match s.trim().to_ascii_lowercase().as_str() {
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
