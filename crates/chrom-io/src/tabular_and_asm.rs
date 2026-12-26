use chrom_model::{
    AxisUnit, ChannelKind, ChromChannel, ChromRun, ColumnMetadata, DelayVolumeConfig, FractionMark,
    Modality, POSTURE_NOTICE, SampleMetadata, TimeVolumeMap, sha256_hex,
};
use serde_json::Value;

use crate::error::ChromIoError;
use crate::limits::IoLimits;

/// Clean-room Allotrope-style JSON chromatogram reader.
#[derive(Debug, Default)]
pub struct AllotropeAsm;

impl AllotropeAsm {
    /// Parse an Allotrope-style ASM JSON liquid chromatography payload into a `ChromRun`.
    pub fn parse_bytes(bytes: &[u8], limits: &IoLimits) -> Result<ChromRun, ChromIoError> {
        parse_allotrope_asm(bytes, limits)
    }
}

/// Auto-detecting CSV/TSV/ASCII multi-column chromatogram importer supporting
/// time or volume axes, multiple detector traces (`UV_280`, `UV_260`, `Cond`, `%B`, `Flow`,
/// `Pressure`, `pH`), and optional fraction annotation columns.
pub fn parse_tabular_chromatogram(
    bytes: &[u8],
    title: &str,
    limits: &IoLimits,
) -> Result<ChromRun, ChromIoError> {
    if bytes.len() > limits.max_file_bytes {
        return Err(ChromIoError::DecompressionBomb(format!(
            "tabular input size {} exceeds max_file_bytes {}",
            bytes.len(),
            limits.max_file_bytes
        )));
    }
    let text = std::str::from_utf8(bytes)
        .map_err(|_| ChromIoError::InvalidArchive("tabular input is not valid UTF-8".into()))?;

    let mut non_empty_lines = text
        .lines()
        .map(str::trim)
        .filter(|l| !l.is_empty() && !l.starts_with('#'));

    let header_line = non_empty_lines
        .next()
        .ok_or_else(|| ChromIoError::MissingRequiredSeries("empty tabular chromatogram".into()))?;

    // Auto-detect delimiter
    let delim = if header_line.contains('\t') {
        '\t'
    } else if header_line.contains(',') {
        ','
    } else if header_line.contains(';') {
        ';'
    } else {
        ' '
    };

    let split_row = |line: &str| -> Vec<String> {
        if delim == ' ' {
            line.split_whitespace().map(ToString::to_string).collect()
        } else {
            line.split(delim)
                .map(|s| s.trim().trim_matches('"').to_string())
                .collect()
        }
    };

    let headers = split_row(header_line);
    if headers.len() < 2 {
        return Err(ChromIoError::InvalidArchive(
            "tabular chromatogram requires at least 2 columns (axis + detector)".into(),
        ));
    }

    // Identify x-axis column and optional fraction annotation column
    let mut x_col = 0usize;
    let mut x_unit = AxisUnit::Minutes;
    let mut frac_col: Option<usize> = None;

    for (i, h) in headers.iter().enumerate() {
        let lower = h.to_ascii_lowercase();
        if lower.contains("fraction") || lower == "frac" || lower == "tube" {
            frac_col = Some(i);
        } else if i == 0
            || lower.contains("time")
            || lower.contains("volume")
            || lower.contains("ml")
            || lower.contains("min")
        {
            if lower.contains("vol") || lower.ends_with("_ml") || lower.contains("(ml)") {
                x_col = i;
                x_unit = AxisUnit::Milliliters;
            } else if lower.contains("sec") {
                x_col = i;
                x_unit = AxisUnit::Seconds;
            } else if lower.contains("cv") {
                x_col = i;
                x_unit = AxisUnit::ColumnVolumes;
            } else if i == 0 || lower.contains("time") || lower.contains("min") {
                x_col = i;
                x_unit = AxisUnit::Minutes;
            }
        }
    }

    let y_cols: Vec<usize> = (0..headers.len())
        .filter(|&i| i != x_col && Some(i) != frac_col)
        .collect();
    if y_cols.is_empty() {
        return Err(ChromIoError::MissingRequiredSeries(
            "no numeric detector columns found in tabular chromatogram".into(),
        ));
    }

    let mut x_vals: Vec<f64> = Vec::new();
    let mut y_series: Vec<Vec<f64>> = vec![Vec::new(); y_cols.len()];
    let mut frac_labels: Vec<(f64, String)> = Vec::new();

    for (row_idx, line) in non_empty_lines.enumerate() {
        if row_idx >= limits.max_points_per_channel {
            return Err(ChromIoError::DecompressionBomb(format!(
                "tabular row count exceeds max_points_per_channel {}",
                limits.max_points_per_channel
            )));
        }
        let cols = split_row(line);
        if cols.len() <= x_col {
            continue;
        }
        let xv: f64 = cols[x_col].parse().map_err(|_| {
            ChromIoError::InvalidArchive(format!(
                "non-numeric axis value '{}' at row {}",
                cols[x_col],
                row_idx + 2
            ))
        })?;
        if !xv.is_finite() {
            return Err(ChromIoError::NonFiniteData {
                field: headers[x_col].clone(),
                index: row_idx,
            });
        }
        x_vals.push(xv);

        for (slot, &ci) in y_cols.iter().enumerate() {
            let cell = cols.get(ci).map(String::as_str).unwrap_or("");
            let yv: f64 = cell.parse().map_err(|_| {
                ChromIoError::InvalidArchive(format!(
                    "non-numeric signal value '{}' in column '{}' at row {}",
                    cell,
                    headers[ci],
                    row_idx + 2
                ))
            })?;
            if !yv.is_finite() {
                return Err(ChromIoError::NonFiniteData {
                    field: headers[ci].clone(),
                    index: row_idx,
                });
            }
            y_series[slot].push(yv);
        }

        if let Some(fc) = frac_col
            && let Some(lbl) = cols.get(fc) {
                let clean = lbl.trim();
                if !clean.is_empty() {
                    frac_labels.push((xv, clean.to_string()));
                }
            }
    }

    if x_vals.len() < 2 {
        return Err(ChromIoError::MissingRequiredSeries(
            "tabular chromatogram requires at least 2 data rows".into(),
        ));
    }

    let mut channels = Vec::with_capacity(y_cols.len());
    for (slot, &ci) in y_cols.iter().enumerate() {
        let h = &headers[ci];
        let (kind, y_unit) = infer_column_kind_and_unit(h);
        channels.push(ChromChannel {
            id: sanitize_id(h),
            name: h.clone(),
            kind,
            x_unit,
            y_unit,
            x: x_vals.clone(),
            y: std::mem::take(&mut y_series[slot]),
            pda: None,
        });
    }

    // Build FractionMarks from contiguous identical fraction annotations
    let mut fractions = Vec::new();
    let mut i = 0usize;
    let mut tube_idx = 0usize;
    while i < frac_labels.len() {
        let start_x = frac_labels[i].0;
        let lbl = frac_labels[i].1.clone();
        let mut end_x = start_x;
        let mut j = i + 1;
        while j < frac_labels.len() && frac_labels[j].1 == lbl {
            end_x = frac_labels[j].0;
            j += 1;
        }
        if j < frac_labels.len() && end_x <= start_x {
            end_x = frac_labels[j].0;
        }
        fractions.push(FractionMark {
            id: lbl.clone(),
            label: lbl,
            start_volume_ml: start_x,
            end_volume_ml: end_x.max(start_x),
            start_time_min: None,
            end_time_min: None,
            tube_index: tube_idx,
        });
        tube_idx += 1;
        i = j;
    }

    let time_volume_map = if let Some(flow_ch) = channels
        .iter()
        .find(|c| matches!(c.kind, ChannelKind::FlowRateMlMin))
    {
        let times = match x_unit {
            AxisUnit::Seconds => flow_ch.x.iter().map(|&s| s / 60.0).collect(),
            _ => flow_ch.x.clone(),
        };
        TimeVolumeMap::from_flow_profile(&times, &flow_ch.y, times[0])?
    } else {
        let t0 = x_vals[0];
        let t1 = *x_vals.last().unwrap_or(&(t0 + 1.0));
        TimeVolumeMap::from_constant_flow(t0, t1.max(t0 + 1.0), 1.0, t0)?
    };

    let raw_sha256 = sha256_hex(bytes);
    let modality = if !fractions.is_empty()
        || channels
            .iter()
            .any(|c| matches!(c.kind, ChannelKind::ConductivityMsCm | ChannelKind::PercentBufferB))
    {
        Modality::Purification
    } else {
        Modality::AnalyticalHplc
    };

    let run = ChromRun {
        id: format!("tabular-{}", &raw_sha256[..8]),
        title: title.to_string(),
        raw_sha256,
        modality,
        channels,
        fractions,
        events: Vec::new(),
        time_volume_map,
        delay_config: DelayVolumeConfig::default(),
        column: ColumnMetadata::default(),
        sample: SampleMetadata {
            sample_id: "tabular-sample".into(),
            name: title.to_string(),
            ..SampleMetadata::default()
        },
        posture_notice: POSTURE_NOTICE.to_string(),
    };
    run.validate_finite()?;
    Ok(run)
}

/// Parse an Allotrope-style ASM JSON liquid chromatography document into a `ChromRun`.
pub fn parse_allotrope_asm(bytes: &[u8], limits: &IoLimits) -> Result<ChromRun, ChromIoError> {
    if bytes.len() > limits.max_file_bytes {
        return Err(ChromIoError::DecompressionBomb(format!(
            "ASM JSON size {} exceeds max_file_bytes {}",
            bytes.len(),
            limits.max_file_bytes
        )));
    }
    let root: Value = serde_json::from_slice(bytes)
        .map_err(|e| ChromIoError::InvalidArchive(format!("invalid ASM JSON: {e}")))?;

    let title = root
        .pointer("/liquid chromatography aggregate document/liquid chromatography document/0/analyst")
        .or_else(|| root.get("title"))
        .and_then(Value::as_str)
        .unwrap_or("Allotrope ASM Run")
        .to_string();

    // Locate chromatogram data cube (supports standard ASM nested path or flat `chromatogram data cube`)
    let data_cube = root
        .pointer("/liquid chromatography aggregate document/liquid chromatography document/0/measurement aggregate document/measurement document/0/chromatogram data cube")
        .or_else(|| root.get("chromatogram data cube"))
        .ok_or_else(|| {
            ChromIoError::MissingRequiredSeries("ASM JSON missing 'chromatogram data cube'".into())
        })?;

    let dimensions = data_cube
        .pointer("/data/dimensions/0")
        .and_then(Value::as_array)
        .ok_or_else(|| {
            ChromIoError::MissingRequiredSeries("ASM datacube missing data.dimensions[0]".into())
        })?;
    if dimensions.len() > limits.max_points_per_channel {
        return Err(ChromIoError::DecompressionBomb(format!(
            "ASM datacube length {} exceeds limit {}",
            dimensions.len(),
            limits.max_points_per_channel
        )));
    }

    let mut x = Vec::with_capacity(dimensions.len());
    for (i, v) in dimensions.iter().enumerate() {
        let f = v.as_f64().ok_or_else(|| {
            ChromIoError::InvalidArchive(format!("ASM dimension value at {i} is not numeric"))
        })?;
        if !f.is_finite() {
            return Err(ChromIoError::NonFiniteData {
                field: "asm.dimensions[0]".into(),
                index: i,
            });
        }
        x.push(f);
    }

    let x_unit_str = data_cube
        .pointer("/cube-structure/dimensions/0/unit")
        .and_then(Value::as_str)
        .unwrap_or("min");
    let x_unit = match x_unit_str.to_ascii_lowercase().as_str() {
        "s" | "sec" | "seconds" => AxisUnit::Seconds,
        "ml" | "milliliters" => AxisUnit::Milliliters,
        _ => AxisUnit::Minutes,
    };

    let measures_arr = data_cube
        .pointer("/data/measures")
        .and_then(Value::as_array)
        .ok_or_else(|| {
            ChromIoError::MissingRequiredSeries("ASM datacube missing data.measures".into())
        })?;
    let measure_defs = data_cube
        .pointer("/cube-structure/measures")
        .and_then(Value::as_array);

    let mut channels = Vec::new();
    for (m_idx, m_val) in measures_arr.iter().enumerate() {
        let arr = m_val.as_array().ok_or_else(|| {
            ChromIoError::InvalidArchive(format!("ASM measures[{m_idx}] is not an array"))
        })?;
        if arr.len() != x.len() {
            return Err(ChromIoError::InvalidArchive(format!(
                "ASM measures[{m_idx}] length {} != dimensions length {}",
                arr.len(),
                x.len()
            )));
        }
        let mut y = Vec::with_capacity(arr.len());
        for (i, v) in arr.iter().enumerate() {
            let f = v.as_f64().ok_or_else(|| {
                ChromIoError::InvalidArchive(format!("ASM measure[{m_idx}][{i}] not numeric"))
            })?;
            if !f.is_finite() {
                return Err(ChromIoError::NonFiniteData {
                    field: format!("asm.measures[{m_idx}]"),
                    index: i,
                });
            }
            y.push(f);
        }

        let m_name = measure_defs
            .and_then(|defs| defs.get(m_idx))
            .and_then(|d| d.get("concept"))
            .and_then(Value::as_str)
            .unwrap_or("absorbance");
        let m_unit = measure_defs
            .and_then(|defs| defs.get(m_idx))
            .and_then(|d| d.get("unit"))
            .and_then(Value::as_str)
            .unwrap_or("mAU");
        let (kind, default_unit) = infer_column_kind_and_unit(m_name);
        channels.push(ChromChannel {
            id: sanitize_id(m_name),
            name: m_name.to_string(),
            kind,
            x_unit,
            y_unit: if m_unit.is_empty() {
                default_unit
            } else {
                m_unit.to_string()
            },
            x: x.clone(),
            y,
            pda: None,
        });
    }

    if channels.is_empty() {
        return Err(ChromIoError::MissingRequiredSeries(
            "ASM JSON had zero measure traces".into(),
        ));
    }

    let t0 = *x.first().unwrap_or(&0.0);
    let t1 = *x.last().unwrap_or(&(t0 + 1.0));
    let raw_sha256 = sha256_hex(bytes);

    let run = ChromRun {
        id: format!("asm-{}", &raw_sha256[..8]),
        title: title.clone(),
        raw_sha256,
        modality: Modality::AnalyticalHplc,
        channels,
        fractions: Vec::new(),
        events: Vec::new(),
        time_volume_map: TimeVolumeMap::from_constant_flow(t0, t1.max(t0 + 1.0), 1.0, t0)?,
        delay_config: DelayVolumeConfig::default(),
        column: ColumnMetadata::default(),
        sample: SampleMetadata {
            sample_id: "asm-sample".into(),
            name: title,
            ..SampleMetadata::default()
        },
        posture_notice: POSTURE_NOTICE.to_string(),
    };
    run.validate_finite()?;
    Ok(run)
}

fn infer_column_kind_and_unit(header: &str) -> (ChannelKind, String) {
    let lower = header.to_ascii_lowercase();
    if lower.contains("cond") {
        (ChannelKind::ConductivityMsCm, "mS/cm".into())
    } else if lower.contains("%b") || lower.contains("pct_b") || lower.contains("buffer b") || lower.contains("percent_b") {
        (ChannelKind::PercentBufferB, "%B".into())
    } else if lower.contains("flow") {
        (ChannelKind::FlowRateMlMin, "mL/min".into())
    } else if lower.contains("press") {
        (ChannelKind::PressureMpa, "MPa".into())
    } else if lower == "ph" || lower.contains("_ph") {
        (ChannelKind::Ph, "pH".into())
    } else if lower.contains("tic") {
        (ChannelKind::Tic, "counts".into())
    } else if lower.contains("bpc") {
        (ChannelKind::Bpc, "counts".into())
    } else if lower.contains("260") {
        let unit = if lower.contains("mau") { "mAU" } else { "AU" };
        (
            ChannelKind::UvAbsorbance {
                wavelength_nm: 260.0,
            },
            unit.into(),
        )
    } else if lower.contains("254") {
        let unit = if lower.contains("mau") { "mAU" } else { "AU" };
        (
            ChannelKind::UvAbsorbance {
                wavelength_nm: 254.0,
            },
            unit.into(),
        )
    } else if lower.contains("214") {
        let unit = if lower.contains("mau") { "mAU" } else { "AU" };
        (
            ChannelKind::UvAbsorbance {
                wavelength_nm: 214.0,
            },
            unit.into(),
        )
    } else {
        let unit = if lower.contains("mau") { "mAU" } else { "AU" };
        (
            ChannelKind::UvAbsorbance {
                wavelength_nm: 280.0,
            },
            unit.into(),
        )
    }
}

fn sanitize_id(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for c in s.chars() {
        if c.is_ascii_alphanumeric() {
            out.push(c.to_ascii_lowercase());
        } else if !out.ends_with('_') {
            out.push('_');
        }
    }
    let trimmed = out.trim_matches('_');
    if trimmed.is_empty() {
        "ch".into()
    } else {
        trimmed.to_string()
    }
}
