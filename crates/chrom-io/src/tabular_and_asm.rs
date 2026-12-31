use chrom_model::{
    AxisUnit, ChannelKind, ChromChannel, ChromRun, ColumnMetadata, DelayVolumeConfig, FractionMark,
    Modality, POSTURE_NOTICE, RunEvent, RunEventKind, SampleMetadata, TimeVolumeMap, sha256_hex,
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

/// Auto-detecting CSV/TSV/ASCII multi-column chromatogram importer supporting:
/// - UTF-8 (with or without BOM), UTF-16LE, and UTF-16BE encodings,
/// - 3-row ragged FPLC/SEC paired `(ml, signal)` exports with `Injection`/`Run Log`/`Fraction`,
/// - `#`-prefixed header lines (skipping `Point`/`Index` columns in favor of explicit X axes),
/// - quote-aware splitting and European decimal commas (`;` or `\t` delimiter),
/// - headerless all-numeric 2+ column traces, and
/// - skipping non-numeric categorical metadata columns while still rejecting NaN/Inf.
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
    let text = decode_tabular_text(bytes)?;
    let raw_lines: Vec<&str> = text
        .lines()
        .map(|l| l.trim_end_matches('\r'))
        .filter(|l| !l.trim().is_empty())
        .collect();
    if raw_lines.is_empty() {
        return Err(ChromIoError::MissingRequiredSeries(
            "empty tabular chromatogram".into(),
        ));
    }

    // Check for 3-row ragged FPLC/SEC paired-column export (e.g. `Chrom.1` / channel names / units)
    if let Some(run) = try_parse_ragged_fplc_export(&raw_lines, bytes, title, limits)? {
        return Ok(run);
    }

    // Find the first non-comment line and keep track of the immediately preceding `#` line
    let mut first_non_comment_idx: Option<usize> = None;
    for (idx, line) in raw_lines.iter().enumerate() {
        if !line.trim_start().starts_with('#') {
            first_non_comment_idx = Some(idx);
            break;
        }
    }
    let first_idx = first_non_comment_idx.ok_or_else(|| {
        ChromIoError::MissingRequiredSeries("empty tabular chromatogram".into())
    })?;

    let first_line = raw_lines[first_idx].trim();
    let delim = detect_delimiter(first_line);
    let allow_euro_comma = delim == ';' || delim == '\t';

    let first_cells = split_row_quoted(first_line, delim);
    if first_cells.len() < 2 {
        return Err(ChromIoError::InvalidArchive(
            "tabular chromatogram requires at least 2 columns (axis + detector)".into(),
        ));
    }

    // Decide whether `first_line` is a header row OR already data (headerless / `#`-prefixed header)
    let first_all_numeric = first_cells
        .iter()
        .all(|c| parse_tabular_f64(c, allow_euro_comma).is_some());

    let (headers, data_start_idx) = if first_all_numeric {
        // Check if the immediately preceding `#`-prefixed line is an actual column header!
        let hash_header = if first_idx > 0 {
            let prev = raw_lines[first_idx - 1].trim();
            let stripped = prev.trim_start_matches('#').trim();
            let candidate_delim = detect_delimiter(stripped);
            let candidate_cells = split_row_quoted(stripped, candidate_delim);
            if candidate_cells.len() == first_cells.len()
                && !candidate_cells
                    .iter()
                    .all(|c| parse_tabular_f64(c, allow_euro_comma).is_some())
            {
                Some(candidate_cells)
            } else {
                None
            }
        } else {
            None
        };

        if let Some(h) = hash_header {
            (h, first_idx)
        } else {
            // Headerless all-numeric CSV/TSV: keep row 0 as data!
            let mut synth = Vec::with_capacity(first_cells.len());
            synth.push("Time (min)".to_string());
            for k in 1..first_cells.len() {
                synth.push(format!("Signal_{k}"));
            }
            (synth, first_idx)
        }
    } else {
        (first_cells, first_idx + 1)
    };

    // Collect non-comment data rows
    let data_lines: Vec<&str> = raw_lines[data_start_idx..]
        .iter()
        .copied()
        .filter(|l| !l.trim_start().starts_with('#'))
        .collect();
    if data_lines.len() > limits.max_points_per_channel {
        return Err(ChromIoError::DecompressionBomb(format!(
            "tabular row count {} exceeds max_points_per_channel {}",
            data_lines.len(),
            limits.max_points_per_channel
        )));
    }
    if data_lines.len() < 2 {
        return Err(ChromIoError::MissingRequiredSeries(
            "tabular chromatogram requires at least 2 data rows".into(),
        ));
    }

    // Identify x-axis column (stop after first valid axis column; exclude detector/flow/index columns)
    let mut frac_col: Option<usize> = None;
    let mut index_cols: Vec<usize> = Vec::new();
    for (i, h) in headers.iter().enumerate() {
        let lower = h.trim().to_ascii_lowercase();
        if lower.contains("fraction") || lower == "frac" || lower == "tube" {
            if frac_col.is_none() {
                frac_col = Some(i);
            }
        } else if lower == "point" || lower == "index" || lower == "row" || lower == "#" {
            index_cols.push(i);
        }
    }

    let (x_col, x_unit) = select_x_axis_column(&headers, frac_col, &index_cols);

    // Peek up to 8 sample rows to detect categorical/metadata text columns vs numeric columns
    let sample_rows: Vec<Vec<String>> = data_lines
        .iter()
        .take(8)
        .map(|l| split_row_quoted(l.trim(), delim))
        .collect();

    let mut y_cols: Vec<usize> = Vec::new();
    let mut cat_cols: Vec<usize> = Vec::new();
    for i in 0..headers.len() {
        if i == x_col || Some(i) == frac_col || index_cols.contains(&i) {
            continue;
        }
        // Check if this column is a categorical/text metadata column (e.g. `rna = "noRNA"`)
        let mut saw_numeric = false;
        let mut saw_non_special_alpha = false;
        let mut saw_special_nonfinite = false;
        for row in &sample_rows {
            if let Some(cell) = row.get(i) {
                let t = cell.trim();
                if t.is_empty() {
                    continue;
                }
                if parse_tabular_f64(t, allow_euro_comma).is_some() {
                    saw_numeric = true;
                } else if is_nonfinite_token(t) {
                    saw_special_nonfinite = true;
                } else if t.chars().any(|c| c.is_ascii_alphabetic()) {
                    saw_non_special_alpha = true;
                }
            }
        }
        // Track purely categorical text columns for stacked tidy CSV group splitting
        if saw_non_special_alpha && !saw_numeric && !saw_special_nonfinite {
            cat_cols.push(i);
            continue;
        }
        y_cols.push(i);
    }

    if y_cols.is_empty() {
        return Err(ChromIoError::MissingRequiredSeries(
            "no numeric detector columns found in tabular chromatogram".into(),
        ));
    }

    let mut x_vals: Vec<f64> = Vec::with_capacity(data_lines.len());
    let mut y_series: Vec<Vec<f64>> = vec![Vec::with_capacity(data_lines.len()); y_cols.len()];
    let mut frac_labels: Vec<(f64, String)> = Vec::new();
    let mut row_cat_keys: Vec<String> = if cat_cols.is_empty() {
        Vec::new()
    } else {
        Vec::with_capacity(data_lines.len())
    };

    for (row_idx, line) in data_lines.iter().enumerate() {
        let cols = split_row_quoted(line.trim(), delim);
        if cols.len() <= x_col {
            continue;
        }
        let raw_x = cols[x_col].trim();
        let xv = parse_tabular_f64_strict(raw_x, allow_euro_comma, &headers[x_col], row_idx)?;
        x_vals.push(xv);

        for (slot, &ci) in y_cols.iter().enumerate() {
            let cell = cols.get(ci).map(String::as_str).unwrap_or("").trim();
            let yv = parse_tabular_f64_strict(cell, allow_euro_comma, &headers[ci], row_idx)?;
            y_series[slot].push(yv);
        }

        if !cat_cols.is_empty() {
            let key = cat_cols
                .iter()
                .map(|&ci| cols.get(ci).map(String::as_str).unwrap_or("").trim())
                .collect::<Vec<_>>()
                .join("/");
            row_cat_keys.push(key);
        }

        if let Some(fc) = frac_col
            && let Some(lbl) = cols.get(fc)
        {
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

    // Detect stacked non-monotonic tidy CSV grouped by a categorical column
    // (e.g. `rna = "noRNA"` followed by `rna = "RNA01"` where `x` resets back to 0).
    let has_x_reset = x_vals.windows(2).any(|w| w[1] < w[0]);
    let mut events: Vec<RunEvent> = Vec::new();
    let mut channels = Vec::new();
    let tv_x_ref: Vec<f64>;

    if has_x_reset && !cat_cols.is_empty() {
        let mut group_order: Vec<String> = Vec::new();
        let mut group_indices: Vec<Vec<usize>> = Vec::new();
        for (r_idx, key) in row_cat_keys.iter().enumerate() {
            if let Some(pos) = group_order.iter().position(|k| k == key) {
                group_indices[pos].push(r_idx);
            } else {
                group_order.push(key.clone());
                group_indices.push(vec![r_idx]);
            }
        }
        let all_groups_monotonic = group_order.len() >= 2
            && group_indices.iter().all(|idxs| {
                idxs.len() >= 2
                    && idxs
                        .windows(2)
                        .all(|w| x_vals[w[1]] >= x_vals[w[0]])
            });

        if all_groups_monotonic {
            let group_col_names: Vec<&str> = cat_cols.iter().map(|&ci| headers[ci].as_str()).collect();
            events.push(RunEvent {
                kind: RunEventKind::Custom("tidy_group_split".into()),
                label: format!(
                    "Split stacked tidy CSV by '{}' into {} monotonic runs: {}",
                    group_col_names.join("+"),
                    group_order.len(),
                    group_order.join(", ")
                ),
                time_min: None,
                volume_ml: None,
            });
            for (g_name, idxs) in group_order.iter().zip(group_indices.iter()) {
                let gx: Vec<f64> = idxs.iter().map(|&ri| x_vals[ri]).collect();
                for (slot, &ci) in y_cols.iter().enumerate() {
                    let h = &headers[ci];
                    let (kind, y_unit) = infer_column_kind_and_unit(h);
                    let gy: Vec<f64> = idxs.iter().map(|&ri| y_series[slot][ri]).collect();
                    let label_name = format!("{h} [{g_name}]");
                    let id = unique_channel_id(
                        &format!("{h}_{g_name}"),
                        channels.len(),
                        &channels,
                    );
                    channels.push(ChromChannel {
                        id,
                        name: label_name,
                        kind,
                        x_unit,
                        y_unit,
                        x: gx.clone(),
                        y: gy,
                        pda: None,
                    });
                }
            }
            tv_x_ref = group_indices[0].iter().map(|&ri| x_vals[ri]).collect();
        } else {
            for (slot, &ci) in y_cols.iter().enumerate() {
                let h = &headers[ci];
                let (kind, y_unit) = infer_column_kind_and_unit(h);
                channels.push(ChromChannel {
                    id: unique_channel_id(h, slot, &channels),
                    name: h.clone(),
                    kind,
                    x_unit,
                    y_unit,
                    x: x_vals.clone(),
                    y: std::mem::take(&mut y_series[slot]),
                    pda: None,
                });
            }
            tv_x_ref = x_vals;
        }
    } else {
        for (slot, &ci) in y_cols.iter().enumerate() {
            let h = &headers[ci];
            let (kind, y_unit) = infer_column_kind_and_unit(h);
            channels.push(ChromChannel {
                id: unique_channel_id(h, slot, &channels),
                name: h.clone(),
                kind,
                x_unit,
                y_unit,
                x: x_vals.clone(),
                y: std::mem::take(&mut y_series[slot]),
                pda: None,
            });
        }
        tv_x_ref = x_vals;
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
        let (start_v, end_v, start_t, end_t) = match x_unit {
            AxisUnit::Seconds => (start_x / 60.0, end_x.max(start_x) / 60.0, Some(start_x / 60.0), Some(end_x.max(start_x) / 60.0)),
            AxisUnit::Minutes => (start_x, end_x.max(start_x), Some(start_x), Some(end_x.max(start_x))),
            AxisUnit::Milliliters | AxisUnit::ColumnVolumes => (start_x, end_x.max(start_x), None, None),
        };
        fractions.push(FractionMark {
            id: lbl.clone(),
            label: lbl,
            start_volume_ml: start_v,
            end_volume_ml: end_v,
            start_time_min: start_t,
            end_time_min: end_t,
            tube_index: tube_idx,
        });
        tube_idx += 1;
        i = j;
    }

    let time_volume_map = build_tabular_tv_map(&channels, x_unit, &tv_x_ref)?;

    let raw_sha256 = sha256_hex(bytes);
    let modality = if !fractions.is_empty()
        || channels.iter().any(|c| {
            matches!(
                c.kind,
                ChannelKind::ConductivityMsCm | ChannelKind::PercentBufferB
            )
        }) {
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
        events,
        time_volume_map,
        delay_config: DelayVolumeConfig::default(),
        column: ColumnMetadata::default(),
        sample: SampleMetadata {
            sample_id: "tabular-sample".into(),
            name: title.to_string(),
            ..SampleMetadata::default()
        },
        posture_notice: POSTURE_NOTICE.to_string(),
        integration_overrides: None,
    };
    run.validate_finite()?;
    Ok(run)
}

/// Detect and parse 3-row ragged FPLC/SEC paired `(axis, value)` exports such as:
/// Row 0: `Chrom.1\t\tChrom.1\t\t...`
/// Row 1: `UV 1_280\t\tCond\t\tConc B\t\tInjection\t\tRun Log\t\tFraction\t`
/// Row 2: `ml\tmAU\tml\tmS/cm\tml\t%\tml\tInjection\tml\tLogbook\tml\tFraction`
fn try_parse_ragged_fplc_export(
    raw_lines: &[&str],
    raw_bytes: &[u8],
    title: &str,
    limits: &IoLimits,
) -> Result<Option<ChromRun>, ChromIoError> {
    if raw_lines.len() < 5 {
        return Ok(None);
    }
    let delim = if raw_lines[0].contains('\t') && raw_lines[2].contains('\t') {
        '\t'
    } else if raw_lines[0].contains(',') && raw_lines[2].contains(',') {
        ','
    } else {
        return Ok(None);
    };

    let r0 = split_row_quoted(raw_lines[0], delim);
    let r1 = split_row_quoted(raw_lines[1], delim);
    let r2 = split_row_quoted(raw_lines[2], delim);
    if r2.len() < 4 || !r2.len().is_multiple_of(2) {
        return Ok(None);
    }
    let n_pairs = r2.len() / 2;

    // Verify Row 2 has axis units (`ml`, `min`, `s`, `cv`) in even slots
    let even_axis_count = (0..n_pairs)
        .filter(|&p| {
            let u = r2[p * 2].trim().to_ascii_lowercase();
            matches!(u.as_str(), "ml" | "min" | "minutes" | "s" | "sec" | "seconds" | "cv")
        })
        .count();
    let r0_has_chrom = r0
        .iter()
        .any(|s| s.trim().to_ascii_lowercase().starts_with("chrom"));
    if even_axis_count < n_pairs.min(2) || (!r0_has_chrom && even_axis_count != n_pairs) {
        return Ok(None);
    }

    let allow_euro_comma = delim == '\t';
    let data_rows = &raw_lines[3..];
    if data_rows.len() > limits.max_points_per_channel {
        return Err(ChromIoError::DecompressionBomb(format!(
            "ragged FPLC tabular row count {} exceeds limit {}",
            data_rows.len(),
            limits.max_points_per_channel
        )));
    }

    #[derive(Clone, Copy, PartialEq, Eq)]
    enum PairRole {
        NumericChannel,
        Injection,
        Logbook,
        Fraction,
    }

    struct PairSpec {
        name: String,
        x_unit: AxisUnit,
        y_unit: String,
        role: PairRole,
    }

    let mut pairs = Vec::with_capacity(n_pairs);
    for p in 0..n_pairs {
        let cname = r1
            .get(p * 2)
            .map(|s| s.trim())
            .filter(|s| !s.is_empty())
            .unwrap_or("Curve")
            .to_string();
        let x_unit = match r2[p * 2].trim().to_ascii_lowercase().as_str() {
            "ml" => AxisUnit::Milliliters,
            "s" | "sec" | "seconds" => AxisUnit::Seconds,
            "cv" => AxisUnit::ColumnVolumes,
            _ => AxisUnit::Minutes,
        };
        let y_unit = r2[p * 2 + 1].trim().to_string();
        let cl = cname.to_ascii_lowercase();
        let yl = y_unit.to_ascii_lowercase();
        let role = if cl.contains("fraction") || yl.contains("fraction") {
            PairRole::Fraction
        } else if cl.contains("injection") || yl.contains("injection") {
            PairRole::Injection
        } else if cl.contains("log") || yl.contains("logbook") {
            PairRole::Logbook
        } else {
            PairRole::NumericChannel
        };
        pairs.push(PairSpec {
            name: cname,
            x_unit,
            y_unit,
            role,
        });
    }

    let mut xs: Vec<Vec<f64>> = vec![Vec::new(); n_pairs];
    let mut ys: Vec<Vec<f64>> = vec![Vec::new(); n_pairs];
    let mut events: Vec<RunEvent> = Vec::new();
    let mut raw_fracs: Vec<(f64, String)> = Vec::new();

    for line in data_rows {
        let cols = split_row_quoted(line, delim);
        for (p, spec) in pairs.iter().enumerate() {
            let x_str = cols.get(p * 2).map(String::as_str).unwrap_or("").trim();
            let y_str = cols.get(p * 2 + 1).map(String::as_str).unwrap_or("").trim();
            if x_str.is_empty() {
                continue;
            }
            let Some(xv) = parse_tabular_f64(x_str, allow_euro_comma) else {
                continue;
            };
            match spec.role {
                PairRole::NumericChannel => {
                    if y_str.is_empty() {
                        continue;
                    }
                    if let Some(yv) = parse_tabular_f64(y_str, allow_euro_comma) {
                        xs[p].push(xv);
                        ys[p].push(yv);
                    }
                }
                PairRole::Injection => {
                    let (t_opt, v_opt) = match spec.x_unit {
                        AxisUnit::Minutes => (Some(xv), None),
                        AxisUnit::Seconds => (Some(xv / 60.0), None),
                        AxisUnit::Milliliters | AxisUnit::ColumnVolumes => (None, Some(xv)),
                    };
                    events.push(RunEvent {
                        kind: RunEventKind::Injection,
                        label: if y_str.is_empty() {
                            "Injection".into()
                        } else {
                            y_str.to_string()
                        },
                        time_min: t_opt,
                        volume_ml: v_opt,
                    });
                }
                PairRole::Logbook => {
                    if y_str.is_empty() {
                        continue;
                    }
                    let (t_opt, v_opt) = match spec.x_unit {
                        AxisUnit::Minutes => (Some(xv), None),
                        AxisUnit::Seconds => (Some(xv / 60.0), None),
                        AxisUnit::Milliliters | AxisUnit::ColumnVolumes => (None, Some(xv)),
                    };
                    let lower = y_str.to_ascii_lowercase();
                    let kind = if lower.contains("injection") {
                        RunEventKind::Injection
                    } else if lower.contains("gradient") {
                        RunEventKind::GradientStart
                    } else if lower.contains("method") {
                        RunEventKind::MethodStart
                    } else {
                        RunEventKind::Custom("logbook".into())
                    };
                    events.push(RunEvent {
                        kind,
                        label: y_str.to_string(),
                        time_min: t_opt,
                        volume_ml: v_opt,
                    });
                }
                PairRole::Fraction => {
                    if !y_str.is_empty() {
                        raw_fracs.push((xv, y_str.to_string()));
                    }
                }
            }
        }
    }

    let mut channels = Vec::new();
    for (p, spec) in pairs.iter().enumerate() {
        if spec.role != PairRole::NumericChannel || xs[p].len() < 2 {
            continue;
        }
        let (kind, default_unit) = infer_column_kind_and_unit(&spec.name);
        let y_unit = if spec.y_unit.is_empty() {
            default_unit
        } else {
            spec.y_unit.clone()
        };
        channels.push(ChromChannel {
            id: unique_channel_id(&spec.name, p, &channels),
            name: spec.name.clone(),
            kind,
            x_unit: spec.x_unit,
            y_unit,
            x: std::mem::take(&mut xs[p]),
            y: std::mem::take(&mut ys[p]),
            pda: None,
        });
    }

    if channels.is_empty() {
        return Ok(None);
    }

    let max_vol = channels
        .iter()
        .filter_map(|c| c.x.last().copied())
        .fold(0.0_f64, f64::max);
    let mut fractions = Vec::with_capacity(raw_fracs.len());
    for (idx, (start_v, lbl)) in raw_fracs.iter().enumerate() {
        let end_v = raw_fracs
            .get(idx + 1)
            .map(|(nv, _)| *nv)
            .unwrap_or(max_vol.max(*start_v));
        fractions.push(FractionMark {
            id: format!("frac_{}", idx + 1),
            label: lbl.clone(),
            start_volume_ml: *start_v,
            end_volume_ml: end_v.max(*start_v),
            start_time_min: None,
            end_time_min: None,
            tube_index: idx,
        });
    }

    let primary = &channels[0];
    let time_volume_map = build_tabular_tv_map(&channels, primary.x_unit, &primary.x)?;
    let raw_sha256 = sha256_hex(raw_bytes);

    let run = ChromRun {
        id: format!("tabular-{}", &raw_sha256[..8]),
        title: title.to_string(),
        raw_sha256,
        modality: Modality::Purification,
        channels,
        fractions,
        events,
        time_volume_map,
        delay_config: DelayVolumeConfig::default(),
        column: ColumnMetadata::default(),
        sample: SampleMetadata {
            sample_id: "tabular-sample".into(),
            name: title.to_string(),
            ..SampleMetadata::default()
        },
        posture_notice: POSTURE_NOTICE.to_string(),
        integration_overrides: None,
    };
    run.validate_finite()?;
    Ok(Some(run))
}

fn decode_tabular_text(bytes: &[u8]) -> Result<String, ChromIoError> {
    if bytes.starts_with(&[0xFF, 0xFE]) {
        let payload = &bytes[2..];
        let mut u16s = Vec::with_capacity(payload.len() / 2);
        for chunk in payload.as_chunks::<2>().0 {
            u16s.push(u16::from_le_bytes(*chunk));
        }
        return String::from_utf16(&u16s)
            .map_err(|_| ChromIoError::InvalidArchive("tabular input is invalid UTF-16LE".into()));
    }
    if bytes.starts_with(&[0xFE, 0xFF]) {
        let payload = &bytes[2..];
        let mut u16s = Vec::with_capacity(payload.len() / 2);
        for chunk in payload.as_chunks::<2>().0 {
            u16s.push(u16::from_be_bytes(*chunk));
        }
        return String::from_utf16(&u16s)
            .map_err(|_| ChromIoError::InvalidArchive("tabular input is invalid UTF-16BE".into()));
    }
    let slice = bytes.strip_prefix(&[0xEF, 0xBB, 0xBF]).unwrap_or(bytes);
    let s = std::str::from_utf8(slice)
        .map_err(|_| ChromIoError::InvalidArchive("tabular input is not valid UTF-8".into()))?;
    Ok(s.trim_start_matches('\u{feff}').to_string())
}

fn detect_delimiter(line: &str) -> char {
    if line.contains('\t') {
        '\t'
    } else if line.contains(';') {
        ';'
    } else if line.contains(',') {
        ','
    } else {
        ' '
    }
}

fn split_row_quoted(line: &str, delim: char) -> Vec<String> {
    if delim == ' ' {
        return line.split_whitespace().map(ToString::to_string).collect();
    }
    let mut out = Vec::new();
    let mut cur = String::new();
    let mut in_quotes = false;
    let mut chars = line.chars().peekable();
    while let Some(c) = chars.next() {
        if c == '"' {
            if in_quotes && chars.peek() == Some(&'"') {
                cur.push('"');
                chars.next();
            } else {
                in_quotes = !in_quotes;
            }
        } else if c == delim && !in_quotes {
            out.push(cur.trim().to_string());
            cur.clear();
        } else {
            cur.push(c);
        }
    }
    out.push(cur.trim().to_string());
    out
}

fn is_nonfinite_token(s: &str) -> bool {
    let lower = s.trim().to_ascii_lowercase();
    matches!(
        lower.as_str(),
        "nan" | "+nan" | "-nan" | "inf" | "+inf" | "-inf" | "infinity" | "+infinity" | "-infinity"
    )
}

fn parse_tabular_f64(cell: &str, allow_euro_comma: bool) -> Option<f64> {
    let s = cell.trim();
    if s.is_empty() {
        return None;
    }
    if let Ok(v) = s.parse::<f64>() {
        return v.is_finite().then_some(v);
    }
    if allow_euro_comma && s.contains(',') && !s.contains('.') {
        let normalized = s.replace(',', ".");
        if let Ok(v) = normalized.parse::<f64>() {
            return v.is_finite().then_some(v);
        }
    }
    None
}

fn parse_tabular_f64_strict(
    cell: &str,
    allow_euro_comma: bool,
    field: &str,
    row_idx: usize,
) -> Result<f64, ChromIoError> {
    let s = cell.trim();
    if is_nonfinite_token(s) {
        return Err(ChromIoError::NonFiniteData {
            field: field.to_string(),
            index: row_idx,
        });
    }
    if let Ok(v) = s.parse::<f64>() {
        if !v.is_finite() {
            return Err(ChromIoError::NonFiniteData {
                field: field.to_string(),
                index: row_idx,
            });
        }
        return Ok(v);
    }
    if allow_euro_comma && s.contains(',') && !s.contains('.') {
        let normalized = s.replace(',', ".");
        if let Ok(v) = normalized.parse::<f64>() {
            if !v.is_finite() {
                return Err(ChromIoError::NonFiniteData {
                    field: field.to_string(),
                    index: row_idx,
                });
            }
            return Ok(v);
        }
    }
    Err(ChromIoError::InvalidArchive(format!(
        "non-numeric value '{s}' in column '{field}' at row {}",
        row_idx + 2
    )))
}

fn is_detector_or_pump_header(lower: &str) -> bool {
    lower.contains("flow")
        || lower.contains("cond")
        || lower.contains("press")
        || lower.contains("uv")
        || lower.contains("%b")
        || lower.contains("temp")
        || lower == "ph"
        || lower.contains("_ph")
        || lower.contains("a280")
        || lower.contains("a260")
        || lower.contains("absorb")
        || lower.contains("intens")
        || lower.contains("response")
        || lower.contains("signal")
        || lower.contains("mau")
}

fn select_x_axis_column(
    headers: &[String],
    frac_col: Option<usize>,
    index_cols: &[usize],
) -> (usize, AxisUnit) {
    // First pass: look for an explicit axis header (stopping on the FIRST valid match!)
    for (i, h) in headers.iter().enumerate() {
        if Some(i) == frac_col || index_cols.contains(&i) {
            continue;
        }
        let lower = h.trim().to_ascii_lowercase();
        if is_detector_or_pump_header(&lower) {
            continue;
        }
        if lower.contains("vol") || lower == "ml" || lower.ends_with("_ml") || lower.contains("(ml)")
        {
            return (i, AxisUnit::Milliliters);
        }
        if lower.contains("sec") || lower == "s" || lower.contains("(s)") {
            return (i, AxisUnit::Seconds);
        }
        if lower == "cv" || lower.contains("column_vol") || lower.contains("(cv)") {
            return (i, AxisUnit::ColumnVolumes);
        }
        if lower.contains("time")
            || lower.contains("min")
            || lower.starts_with("x(")
            || lower == "x"
            || lower == "rt"
        {
            return (i, AxisUnit::Minutes);
        }
    }
    // Fallback: first non-index, non-fraction column
    for i in 0..headers.len() {
        if Some(i) != frac_col && !index_cols.contains(&i) {
            return (i, AxisUnit::Minutes);
        }
    }
    (0, AxisUnit::Minutes)
}

fn build_tabular_tv_map(
    channels: &[ChromChannel],
    x_unit: AxisUnit,
    x_vals: &[f64],
) -> Result<TimeVolumeMap, ChromIoError> {
    if let Some(flow_ch) = channels
        .iter()
        .find(|c| matches!(c.kind, ChannelKind::FlowRateMlMin))
        && flow_ch.x.len() >= 2
    {
        let times: Vec<f64> = match flow_ch.x_unit {
            AxisUnit::Seconds => flow_ch.x.iter().map(|&s| s / 60.0).collect(),
            _ => flow_ch.x.clone(),
        };
        if let Ok(map) = TimeVolumeMap::from_flow_profile(&times, &flow_ch.y, times[0]) {
            return Ok(map);
        }
    }
    let scale = match x_unit {
        AxisUnit::Seconds => 1.0 / 60.0,
        _ => 1.0,
    };
    let t0 = x_vals.first().copied().unwrap_or(0.0) * scale;
    let t1 = x_vals.last().copied().unwrap_or(t0 + 1.0) * scale;
    Ok(TimeVolumeMap::from_constant_flow(
        t0,
        if t1 > t0 { t1 } else { t0 + 1.0 },
        1.0,
        t0,
    )?)
}

/// Parse an Allotrope-style ASM JSON liquid chromatography document into a `ChromRun`.
/// Iterates ALL `liquid chromatography document` entries, ALL `measurement document` entries,
/// and ALL chromatographic / spectroscopic / pump data cubes (`chromatogram data cube`,
/// `system pressure data cube`, `absorption spectrum data cube`,
/// `three-dimensional ultraviolet spectrum data cube`, etc.).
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

    let mut channels: Vec<ChromChannel> = Vec::new();
    let mut title_candidate: Option<String> = None;

    // 1. Standard Allotrope LC aggregate document traversal
    if let Some(lc_docs) = root
        .pointer("/liquid chromatography aggregate document/liquid chromatography document")
        .and_then(Value::as_array)
    {
        for (doc_idx, lc_doc) in lc_docs.iter().enumerate() {
            if let Some(m_docs) = lc_doc
                .pointer("/measurement aggregate document/measurement document")
                .and_then(Value::as_array)
            {
                for (m_idx, m_doc) in m_docs.iter().enumerate() {
                    if title_candidate.is_none() {
                        title_candidate = m_doc
                            .pointer("/sample document/written name")
                            .or_else(|| m_doc.pointer("/sample document/sample identifier"))
                            .and_then(Value::as_str)
                            .filter(|s| !s.trim().is_empty())
                            .map(ToString::to_string);
                    }
                    let meas_id = m_doc
                        .get("measurement identifier")
                        .and_then(Value::as_str)
                        .unwrap_or("");
                    let wavelength_nm = m_doc
                        .pointer("/device control aggregate document/device control document/0/detector wavelength setting/value")
                        .and_then(Value::as_f64)
                        .filter(|v| v.is_finite());

                    let mut found_cubes: Vec<(String, &Value)> = Vec::new();
                    collect_data_cubes_in_measurement(m_doc, &mut found_cubes);
                    for (key, val) in found_cubes {
                        if title_candidate.is_none() {
                            title_candidate = val
                                .get("label")
                                .and_then(Value::as_str)
                                .filter(|s| !s.trim().is_empty())
                                .map(ToString::to_string);
                        }
                        extract_asm_data_cube(
                            val,
                            &key,
                            meas_id,
                            wavelength_nm,
                            doc_idx,
                            m_idx,
                            limits,
                            &mut channels,
                        )?;
                    }
                }
            }
        }
    }

    // 2. Fallback for flat minimal ASM test fixtures with top-level `chromatogram data cube`
    if channels.is_empty()
        && let Some(cube) = root.get("chromatogram data cube")
        && cube.is_object()
    {
        if title_candidate.is_none() {
            title_candidate = root
                .get("title")
                .or_else(|| cube.get("label"))
                .and_then(Value::as_str)
                .filter(|s| !s.trim().is_empty())
                .map(ToString::to_string);
        }
        extract_asm_data_cube(
            cube,
            "chromatogram data cube",
            "",
            None,
            0,
            0,
            limits,
            &mut channels,
        )?;
    }

    if channels.is_empty() {
        return Err(ChromIoError::MissingRequiredSeries(
            "ASM JSON missing 'chromatogram data cube'".into(),
        ));
    }

    let title = title_candidate
        .or_else(|| {
            root.get("title")
                .and_then(Value::as_str)
                .map(ToString::to_string)
        })
        .unwrap_or_else(|| "Allotrope ASM Run".to_string());

    let primary = &channels[0];
    let scale = match primary.x_unit {
        AxisUnit::Seconds => 1.0 / 60.0,
        _ => 1.0,
    };
    let t0 = primary.x.first().copied().unwrap_or(0.0) * scale;
    let t1 = primary.x.last().copied().unwrap_or(t0 + 1.0) * scale;
    let raw_sha256 = sha256_hex(bytes);

    let run = ChromRun {
        id: format!("asm-{}", &raw_sha256[..8]),
        title: title.clone(),
        raw_sha256,
        modality: Modality::AnalyticalHplc,
        channels,
        fractions: Vec::new(),
        events: Vec::new(),
        time_volume_map: TimeVolumeMap::from_constant_flow(
            t0,
            if t1 > t0 { t1 } else { t0 + 1.0 },
            1.0,
            t0,
        )?,
        delay_config: DelayVolumeConfig::default(),
        column: ColumnMetadata::default(),
        sample: SampleMetadata {
            sample_id: "asm-sample".into(),
            name: title,
            ..SampleMetadata::default()
        },
        posture_notice: POSTURE_NOTICE.to_string(),
        integration_overrides: None,
    };
    run.validate_finite()?;
    Ok(run)
}

fn collect_data_cubes_in_measurement<'a>(val: &'a Value, out: &mut Vec<(String, &'a Value)>) {
    fn walk<'a>(v: &'a Value, depth: usize, out: &mut Vec<(String, &'a Value)>) {
        if depth > 16 {
            return;
        }
        match v {
            Value::Object(map) => {
                for (k, child) in map {
                    if k.ends_with("data cube") && child.is_object() {
                        out.push((k.clone(), child));
                    } else {
                        walk(child, depth + 1, out);
                    }
                }
            }
            Value::Array(arr) => {
                for item in arr {
                    walk(item, depth + 1, out);
                }
            }
            _ => {}
        }
    }
    walk(val, 0, out);
}

#[allow(clippy::too_many_arguments)]
fn extract_asm_data_cube(
    data_cube: &Value,
    cube_key: &str,
    meas_id: &str,
    wavelength_nm: Option<f64>,
    doc_idx: usize,
    m_idx: usize,
    limits: &IoLimits,
    out_channels: &mut Vec<ChromChannel>,
) -> Result<(), ChromIoError> {
    let Some(dimensions) = data_cube
        .pointer("/data/dimensions/0")
        .and_then(Value::as_array)
    else {
        return Ok(());
    };
    if dimensions.is_empty() {
        return Ok(());
    }
    if dimensions.len() > limits.max_points_per_channel {
        return Err(ChromIoError::DecompressionBomb(format!(
            "ASM datacube length {} exceeds limit {}",
            dimensions.len(),
            limits.max_points_per_channel
        )));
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

    let Some(measures_arr) = data_cube
        .pointer("/data/measures")
        .and_then(Value::as_array)
    else {
        return Ok(());
    };
    let measure_defs = data_cube
        .pointer("/cube-structure/measures")
        .and_then(Value::as_array);
    let cube_label = data_cube
        .get("label")
        .and_then(Value::as_str)
        .unwrap_or("");

    for (k, m_val) in measures_arr.iter().enumerate() {
        let Some(arr) = m_val.as_array() else {
            continue;
        };
        if arr.len() != dimensions.len() {
            return Err(ChromIoError::InvalidArchive(format!(
                "ASM measures[{k}] length {} != dimensions length {}",
                arr.len(),
                dimensions.len()
            )));
        }
        // Skip rows where either dimension or measure is JSON null; reject non-finite or bad types
        let mut x = Vec::with_capacity(arr.len());
        let mut y = Vec::with_capacity(arr.len());
        for (i, (dv, mv)) in dimensions.iter().zip(arr.iter()).enumerate() {
            if dv.is_null() || mv.is_null() {
                continue;
            }
            let xf = dv.as_f64().ok_or_else(|| {
                ChromIoError::InvalidArchive(format!("ASM dimension value at {i} is not numeric"))
            })?;
            let yf = mv.as_f64().ok_or_else(|| {
                ChromIoError::InvalidArchive(format!("ASM measure[{k}][{i}] not numeric"))
            })?;
            if !xf.is_finite() {
                return Err(ChromIoError::NonFiniteData {
                    field: "asm.dimensions[0]".into(),
                    index: i,
                });
            }
            if !yf.is_finite() {
                return Err(ChromIoError::NonFiniteData {
                    field: format!("asm.measures[{k}]"),
                    index: i,
                });
            }
            x.push(xf);
            y.push(yf);
        }
        if x.is_empty() {
            continue;
        }

        let m_concept = measure_defs
            .and_then(|defs| defs.get(k))
            .and_then(|d| d.get("concept"))
            .and_then(Value::as_str)
            .unwrap_or("absorbance");
        let m_unit = measure_defs
            .and_then(|defs| defs.get(k))
            .and_then(|d| d.get("unit"))
            .and_then(Value::as_str)
            .unwrap_or("");

        // Construct descriptive channel name using label, wavelength, and measurement id
        let base_label = if !cube_label.is_empty() {
            cube_label.to_string()
        } else {
            m_concept.to_string()
        };
        let display_name = match (wavelength_nm, meas_id.is_empty()) {
            (Some(wl), false) if !cube_key.contains("pressure") => {
                format!("{base_label} ({wl:.0} nm) [{meas_id}]")
            }
            (Some(wl), true) if !cube_key.contains("pressure") => {
                format!("{base_label} ({wl:.0} nm)")
            }
            (_, false) => format!("{base_label} [{meas_id}]"),
            _ => base_label.clone(),
        };

        let (mut kind, default_unit) = if cube_key.contains("pressure") {
            (ChannelKind::PressureMpa, "MPa".into())
        } else {
            infer_column_kind_and_unit(&format!("{m_concept} {cube_label}"))
        };
        if let Some(wl) = wavelength_nm
            && matches!(kind, ChannelKind::UvAbsorbance { .. })
        {
            kind = ChannelKind::UvAbsorbance { wavelength_nm: wl };
        }

        let raw_id_hint = if !meas_id.is_empty() {
            format!("{}_{}_{}", base_label, meas_id, k)
        } else if doc_idx > 0 || m_idx > 0 {
            format!("{}_{}_{}_{}", base_label, doc_idx, m_idx, k)
        } else {
            m_concept.to_string()
        };
        let id = unique_channel_id(&raw_id_hint, out_channels.len(), out_channels);

        out_channels.push(ChromChannel {
            id,
            name: display_name,
            kind,
            x_unit,
            y_unit: if m_unit.is_empty() {
                default_unit
            } else {
                m_unit.to_string()
            },
            x,
            y,
            pda: None,
        });
    }
    Ok(())
}

fn unique_channel_id(raw: &str, idx: usize, existing: &[ChromChannel]) -> String {
    let base = sanitize_id(raw);
    if existing.iter().any(|c| c.id == base) {
        format!("{base}_{idx}")
    } else {
        base
    }
}

fn infer_column_kind_and_unit(header: &str) -> (ChannelKind, String) {
    let lower = header.to_ascii_lowercase();
    if lower.contains("cond") {
        (ChannelKind::ConductivityMsCm, "mS/cm".into())
    } else if lower.contains("%b")
        || lower.contains("pct_b")
        || lower.contains("buffer b")
        || lower.contains("percent_b")
        || lower.contains("conc b")
    {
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
    } else if lower.contains("210") {
        let unit = if lower.contains("mau") { "mAU" } else { "AU" };
        (
            ChannelKind::UvAbsorbance {
                wavelength_nm: 210.0,
            },
            unit.into(),
        )
    } else if !is_detector_or_pump_header(&lower)
        && (lower.contains("volume")
            || lower == "vol"
            || lower.contains("time")
            || lower == "ml"
            || lower.ends_with("_ml")
            || lower.contains("(ml)")
            || lower == "min"
            || lower.ends_with("_min")
            || lower.contains("(min)")
            || lower == "sec"
            || lower.contains("seconds")
            || lower.contains("retention")
            || lower.contains("elution")
            || lower == "cv")
    {
        let unit = if lower.contains("vol") || lower.contains("ml") {
            "mL"
        } else if lower.contains("sec") {
            "s"
        } else if lower == "cv" {
            "CV"
        } else {
            "min"
        };
        (
            ChannelKind::Other {
                label: header.trim().to_string(),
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
