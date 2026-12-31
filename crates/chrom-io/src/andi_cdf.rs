use std::collections::BTreeMap;

use chrom_model::{
    AxisUnit, ChannelKind, ChromChannel, ChromRun, ColumnMetadata, DelayVolumeConfig, Modality,
    POSTURE_NOTICE, SampleMetadata, TimeVolumeMap, sha256_hex,
};
use serde::{Deserialize, Serialize};

use crate::error::ChromIoError;
use crate::limits::IoLimits;

const NC_DIMENSION: u32 = 10;
const NC_VARIABLE: u32 = 11;
const NC_ATTRIBUTE: u32 = 12;

const NC_BYTE: u32 = 1;
const NC_CHAR: u32 = 2;
const NC_SHORT: u32 = 3;
const NC_INT: u32 = 4;
const NC_FLOAT: u32 = 5;
const NC_DOUBLE: u32 = 6;

/// Integrated peak record stored in an ASTM E1947 / ANDI-Chrom `.cdf` file.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct AndiPeakRecord {
    pub retention_time: f64,
    pub area: f64,
}

/// Parsed ASTM E1947 / ANDI-Chrom `.cdf` dataset alongside its normalized `ChromRun`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct AndiParsedRun {
    pub cdf_version: u8,
    pub detector_unit: String,
    pub retention_unit: String,
    pub actual_delay_time: f64,
    pub actual_sampling_interval: f64,
    pub actual_run_time_length: f64,
    pub peaks: Vec<AndiPeakRecord>,
    pub run: ChromRun,
}

/// Specification for writing a clean-room synthetic ANDI-Chrom NetCDF-3 (`.cdf`) fixture.
#[derive(Debug, Clone)]
pub struct SyntheticAndiCdfSpec {
    pub title: String,
    pub detector_unit: String,
    pub retention_unit: String,
    pub actual_delay_time: f64,
    pub actual_sampling_interval: f64,
    pub ordinate_values: Vec<f32>,
    pub peak_retention_time: Vec<f32>,
    pub peak_area: Vec<f32>,
}

/// Clean-room pure-Rust NetCDF-3 (CDF-1 classic 32-bit & CDF-2 64-bit offset) parser
/// for ASTM E1947 / ANDI-Chrom `.cdf` chromatography files.
#[derive(Debug, Default)]
pub struct AndiChromCdf;

#[derive(Debug, Clone)]
enum NcAttr {
    Str(String),
    Num(Vec<f64>),
}

impl NcAttr {
    fn as_str(&self) -> Option<&str> {
        match self {
            Self::Str(s) => Some(s.as_str()),
            Self::Num(_) => None,
        }
    }

    fn first_f64(&self) -> Option<f64> {
        match self {
            Self::Num(v) => v.first().copied(),
            Self::Str(_) => None,
        }
    }
}

#[derive(Debug, Clone)]
struct NcVar {
    name: String,
    dim_ids: Vec<usize>,
    attrs: BTreeMap<String, NcAttr>,
    nc_type: u32,
    vsize: u32,
    begin: u64,
}

impl AndiChromCdf {
    /// Parse a NetCDF-3 (`.cdf`) byte buffer under strict `IoLimits`.
    /// Supports both ASTM E1947 (ANDI-Chrom) and ASTM E1948 (ANDI-MS TIC), including
    /// unlimited/record dimensions, non-uniform retention arrays, and numeric
    /// `scale_factor`/`add_offset`/`_FillValue` variable attributes.
    pub fn parse_bytes(bytes: &[u8], limits: &IoLimits) -> Result<AndiParsedRun, ChromIoError> {
        if bytes.len() > limits.max_file_bytes {
            return Err(ChromIoError::DecompressionBomb(format!(
                "CDF size {} exceeds max_file_bytes {}",
                bytes.len(),
                limits.max_file_bytes
            )));
        }
        if bytes.len() < 8 {
            return Err(ChromIoError::TruncatedInput(
                "NetCDF-3 header shorter than 8 bytes".into(),
            ));
        }
        if &bytes[0..3] != b"CDF" {
            return Err(ChromIoError::InvalidNetCdf(
                "missing 'CDF' magic signature".into(),
            ));
        }
        let version = bytes[3];
        if version != 1 && version != 2 {
            return Err(ChromIoError::InvalidNetCdf(format!(
                "unsupported NetCDF version byte {version} (expected 1 or 2)"
            )));
        }

        let mut cur = 4usize;
        let numrecs = read_u32_be(bytes, &mut cur)?;

        // Dimension list
        let mut dims: Vec<(String, u32)> = Vec::new();
        let dim_tag = read_u32_be(bytes, &mut cur)?;
        if dim_tag == NC_DIMENSION {
            let n_dims = read_u32_be(bytes, &mut cur)? as usize;
            if n_dims > 4096 {
                return Err(ChromIoError::InvalidNetCdf("excessive dimension count".into()));
            }
            for _ in 0..n_dims {
                let name = read_nc_string(bytes, &mut cur)?;
                let len = read_u32_be(bytes, &mut cur)?;
                dims.push((name, len));
            }
        } else if dim_tag == 0 {
            let _zero = read_u32_be(bytes, &mut cur)?;
        } else {
            return Err(ChromIoError::InvalidNetCdf(format!(
                "unexpected dimension list tag {dim_tag}"
            )));
        }

        // Global attribute list
        let global_attrs = read_attr_list(bytes, &mut cur)?;

        // Variable list
        let mut vars: BTreeMap<String, NcVar> = BTreeMap::new();
        let mut record_slabs: Vec<(u64, u64)> = Vec::new();
        let var_tag = read_u32_be(bytes, &mut cur)?;
        if var_tag == NC_VARIABLE {
            let n_vars = read_u32_be(bytes, &mut cur)? as usize;
            if n_vars > 4096 {
                return Err(ChromIoError::InvalidNetCdf("excessive variable count".into()));
            }
            for _ in 0..n_vars {
                let name = read_nc_string(bytes, &mut cur)?;
                let n_vdims = read_u32_be(bytes, &mut cur)? as usize;
                // Security guard: bound rank before allocating to prevent OOM DoS
                if n_vdims > 64 {
                    return Err(ChromIoError::InvalidNetCdf(format!(
                        "variable '{name}' rank {n_vdims} exceeds maximum 64"
                    )));
                }
                let mut dim_ids = Vec::with_capacity(n_vdims);
                for dim_pos in 0..n_vdims {
                    let did = read_u32_be(bytes, &mut cur)? as usize;
                    if did >= dims.len() {
                        return Err(ChromIoError::InvalidNetCdf(format!(
                            "variable '{name}' references out-of-range dim {did}"
                        )));
                    }
                    // Per NetCDF-3 spec, only the leading dimension (dim_pos == 0) may be unlimited (len == 0)
                    if dim_pos > 0 && dims[did].1 == 0 {
                        return Err(ChromIoError::InvalidNetCdf(format!(
                            "variable '{name}' has unlimited dimension '{}' at non-leading position {dim_pos}",
                            dims[did].0
                        )));
                    }
                    dim_ids.push(did);
                }
                let vattrs = read_attr_list(bytes, &mut cur)?;
                let nc_type = read_u32_be(bytes, &mut cur)?;
                let vsize = read_u32_be(bytes, &mut cur)?;
                let begin = if version == 2 {
                    read_u64_be(bytes, &mut cur)?
                } else {
                    read_u32_be(bytes, &mut cur)? as u64
                };

                let is_record = dim_ids
                    .first()
                    .map(|&d| dims[d].1 == 0)
                    .unwrap_or(false);
                if is_record {
                    let slab_pair = record_var_slab_sizes(&dim_ids[1..], nc_type, vsize, &dims)?;
                    record_slabs.push(slab_pair);
                }

                vars.insert(
                    name.clone(),
                    NcVar {
                        name,
                        dim_ids,
                        attrs: vattrs,
                        nc_type,
                        vsize,
                        begin,
                    },
                );
            }
        } else if var_tag == 0 {
            let _zero = read_u32_be(bytes, &mut cur)?;
        } else {
            return Err(ChromIoError::InvalidNetCdf(format!(
                "unexpected variable list tag {var_tag}"
            )));
        }

        // NetCDF-3 spec special case:
        // - Exactly 1 record variable -> unpadded exact slab size (no 4-byte inter-record padding).
        // - >1 record variables -> each slab padded to 4 bytes, summed and 4-byte aligned.
        let effective_recsize = if record_slabs.len() == 1 {
            record_slabs[0].0
        } else if record_slabs.len() > 1 {
            let mut sum: u64 = 0;
            for &(_unpadded, padded) in &record_slabs {
                sum = sum.checked_add(padded).ok_or_else(|| {
                    ChromIoError::InvalidNetCdf("NetCDF record stride overflow".into())
                })?;
            }
            pad4_u64(sum)?
        } else {
            0
        };

        let ctx = NcReadCtx {
            bytes,
            dims: &dims,
            numrecs,
            recsize: effective_recsize,
        };

        let title = global_attrs
            .get("experiment_title")
            .and_then(NcAttr::as_str)
            .filter(|s| !s.trim().is_empty())
            .map(ToString::to_string)
            .unwrap_or_else(|| "ANDI Chromatography Run".into());

        // Branch 1: ASTM E1947 / ANDI-Chrom (`ordinate_values` present)
        if let Some(ord_var) = vars.get("ordinate_values") {
            let ordinate = read_var_f64_vec(&ctx, ord_var, limits.max_points_per_channel)?;
            if ordinate.is_empty() {
                return Err(ChromIoError::MissingRequiredSeries(
                    "ANDI-Chrom 'ordinate_values' is empty".into(),
                ));
            }

            let raw_retention = vars
                .get("raw_data_retention")
                .map(|v| read_var_f64_vec(&ctx, v, limits.max_points_per_channel))
                .transpose()?
                .filter(|r| r.len() == ordinate.len());

            let actual_delay_time = vars
                .get("actual_delay_time")
                .map(|v| read_var_f64_vec(&ctx, v, 16))
                .transpose()?
                .and_then(|v| v.first().copied())
                .or_else(|| raw_retention.as_ref().and_then(|r| r.first().copied()))
                .unwrap_or(0.0);

            let raw_sampling_interval = vars
                .get("actual_sampling_interval")
                .map(|v| read_var_f64_vec(&ctx, v, 16))
                .transpose()?
                .and_then(|v| v.first().copied());

            let (x, actual_sampling_interval) = if let Some(ret) = raw_retention {
                let dt = if let Some(si) = raw_sampling_interval.filter(|&v| v > 0.0 && v.is_finite()) {
                    si
                } else if ret.len() >= 2 {
                    let span = ret[ret.len() - 1] - ret[0];
                    if span > 0.0 {
                        span / ((ret.len() - 1) as f64)
                    } else {
                        1.0
                    }
                } else {
                    1.0
                };
                (ret, dt)
            } else {
                let si = raw_sampling_interval.unwrap_or(1.0);
                if si <= 0.0 || !si.is_finite() {
                    return Err(ChromIoError::InvalidNetCdf(
                        "actual_sampling_interval must be positive and finite".into(),
                    ));
                }
                let x_grid: Vec<f64> = (0..ordinate.len())
                    .map(|i| actual_delay_time + (i as f64) * si)
                    .collect();
                (x_grid, si)
            };

            let actual_run_time_length = vars
                .get("actual_run_time_length")
                .map(|v| read_var_f64_vec(&ctx, v, 16))
                .transpose()?
                .and_then(|v| v.first().copied())
                .filter(|&v| v.is_finite() && v > 0.0)
                .unwrap_or_else(|| *x.last().unwrap_or(&actual_delay_time));

            let detector_unit = ord_var
                .attrs
                .get("units")
                .and_then(NcAttr::as_str)
                .or_else(|| global_attrs.get("detector_unit").and_then(NcAttr::as_str))
                .filter(|s| !s.trim().is_empty())
                .map(ToString::to_string)
                .unwrap_or_else(|| "mAU".into());
            let retention_unit = vars
                .get("raw_data_retention")
                .and_then(|v| v.attrs.get("units"))
                .and_then(NcAttr::as_str)
                .or_else(|| global_attrs.get("retention_unit").and_then(NcAttr::as_str))
                .filter(|s| !s.trim().is_empty())
                .map(ToString::to_string)
                .unwrap_or_else(|| "seconds".into());

            // Optional peak table
            let peak_rts = vars
                .get("peak_retention_time")
                .map(|v| read_var_f64_vec(&ctx, v, 100_000))
                .transpose()?
                .unwrap_or_default();
            let peak_areas = vars
                .get("peak_area")
                .map(|v| read_var_f64_vec(&ctx, v, 100_000))
                .transpose()?
                .unwrap_or_default();
            let mut peaks = Vec::new();
            for (&rt, &area) in peak_rts.iter().zip(peak_areas.iter()) {
                peaks.push(AndiPeakRecord {
                    retention_time: rt,
                    area,
                });
            }

            let is_seconds = retention_unit.to_ascii_lowercase().starts_with("sec");
            let x_unit = if is_seconds {
                AxisUnit::Seconds
            } else {
                AxisUnit::Minutes
            };

            let x_first = x.first().copied().unwrap_or(actual_delay_time);
            let x_last = x.last().copied().unwrap_or(actual_run_time_length);
            let t0_min = if is_seconds { x_first / 60.0 } else { x_first };
            let t1_min = if is_seconds { x_last / 60.0 } else { x_last };

            let raw_sha256 = sha256_hex(bytes);
            let run = ChromRun {
                id: format!("andi-{}", &raw_sha256[..8]),
                title: title.clone(),
                raw_sha256,
                modality: Modality::AnalyticalHplc,
                channels: vec![ChromChannel {
                    id: "andi_detector".into(),
                    name: format!("ANDI Detector ({detector_unit})"),
                    kind: ChannelKind::UvAbsorbance {
                        wavelength_nm: 254.0,
                    },
                    x_unit,
                    y_unit: detector_unit.clone(),
                    x,
                    y: ordinate,
                    pda: None,
                }],
                fractions: Vec::new(),
                events: Vec::new(),
                time_volume_map: TimeVolumeMap::from_constant_flow(
                    t0_min,
                    t1_min.max(t0_min + 1.0),
                    1.0,
                    t0_min,
                )?,
                delay_config: DelayVolumeConfig::default(),
                column: ColumnMetadata::default(),
                sample: SampleMetadata {
                    sample_id: "andi-sample".into(),
                    name: title,
                    ..SampleMetadata::default()
                },
                posture_notice: POSTURE_NOTICE.to_string(),
                integration_overrides: None,
            };
            run.validate_finite()?;

            return Ok(AndiParsedRun {
                cdf_version: version,
                detector_unit,
                retention_unit,
                actual_delay_time,
                actual_sampling_interval,
                actual_run_time_length,
                peaks,
                run,
            });
        }

        // Branch 2: ASTM E1948 / ANDI-MS (`scan_acquisition_time` + `total_intensity`)
        if let (Some(time_var), Some(tic_var)) = (
            vars.get("scan_acquisition_time"),
            vars.get("total_intensity"),
        ) {
            let x = read_var_f64_vec(&ctx, time_var, limits.max_points_per_channel)?;
            let y = read_var_f64_vec(&ctx, tic_var, limits.max_points_per_channel)?;
            if x.is_empty() || x.len() != y.len() {
                return Err(ChromIoError::InvalidNetCdf(format!(
                    "ANDI-MS scan_acquisition_time ({}) and total_intensity ({}) length mismatch or empty",
                    x.len(),
                    y.len()
                )));
            }

            let retention_unit = time_var
                .attrs
                .get("units")
                .and_then(NcAttr::as_str)
                .or_else(|| global_attrs.get("retention_unit").and_then(NcAttr::as_str))
                .filter(|s| !s.trim().is_empty())
                .map(ToString::to_string)
                .unwrap_or_else(|| "seconds".into());
            let detector_unit = tic_var
                .attrs
                .get("units")
                .and_then(NcAttr::as_str)
                .filter(|s| !s.trim().is_empty())
                .map(ToString::to_string)
                .unwrap_or_else(|| "counts".into());

            let is_seconds = !retention_unit.to_ascii_lowercase().starts_with("min");
            let x_unit = if is_seconds {
                AxisUnit::Seconds
            } else {
                AxisUnit::Minutes
            };

            let actual_delay_time = x[0];
            let actual_run_time_length = *x.last().unwrap_or(&actual_delay_time);
            let actual_sampling_interval = if x.len() >= 2 && actual_run_time_length > actual_delay_time {
                (actual_run_time_length - actual_delay_time) / ((x.len() - 1) as f64)
            } else {
                1.0
            };

            let t0_min = if is_seconds {
                actual_delay_time / 60.0
            } else {
                actual_delay_time
            };
            let t1_min = if is_seconds {
                actual_run_time_length / 60.0
            } else {
                actual_run_time_length
            };

            let raw_sha256 = sha256_hex(bytes);
            let run = ChromRun {
                id: format!("andims-{}", &raw_sha256[..8]),
                title: title.clone(),
                raw_sha256,
                modality: Modality::LcMs,
                channels: vec![ChromChannel {
                    id: "andi_ms_tic".into(),
                    name: format!("ANDI-MS TIC ({detector_unit})"),
                    kind: ChannelKind::Tic,
                    x_unit,
                    y_unit: detector_unit.clone(),
                    x,
                    y,
                    pda: None,
                }],
                fractions: Vec::new(),
                events: Vec::new(),
                time_volume_map: TimeVolumeMap::from_constant_flow(
                    t0_min,
                    t1_min.max(t0_min + 1.0),
                    1.0,
                    t0_min,
                )?,
                delay_config: DelayVolumeConfig::default(),
                column: ColumnMetadata::default(),
                sample: SampleMetadata {
                    sample_id: "andims-sample".into(),
                    name: title,
                    ..SampleMetadata::default()
                },
                posture_notice: POSTURE_NOTICE.to_string(),
                integration_overrides: None,
            };
            run.validate_finite()?;

            return Ok(AndiParsedRun {
                cdf_version: version,
                detector_unit,
                retention_unit,
                actual_delay_time,
                actual_sampling_interval,
                actual_run_time_length,
                peaks: Vec::new(),
                run,
            });
        }

        Err(ChromIoError::MissingRequiredSeries(
            "NetCDF-3 file contains neither ANDI-Chrom 'ordinate_values' nor ANDI-MS 'scan_acquisition_time'/'total_intensity'".into(),
        ))
    }
}

/// Write a clean-room synthetic NetCDF-3 (`.cdf`) file in either CDF-1 (classic 32-bit)
/// or CDF-2 (64-bit offset) format.
pub fn write_synthetic_andi_cdf(
    spec: &SyntheticAndiCdfSpec,
    version_64bit: bool,
) -> Result<Vec<u8>, ChromIoError> {
    let n_pts = spec.ordinate_values.len() as u32;
    let n_peaks = spec.peak_retention_time.len().min(spec.peak_area.len()) as u32;
    let run_len = spec.actual_delay_time
        + (spec.ordinate_values.len().saturating_sub(1) as f64) * spec.actual_sampling_interval;

    // Assemble variable raw payloads
    struct VarPayload {
        name: &'static str,
        dim_ids: Vec<u32>,
        nc_type: u32,
        data: Vec<u8>,
    }

    let mut payloads = vec![
        VarPayload {
            name: "actual_delay_time",
            dim_ids: vec![],
            nc_type: NC_FLOAT,
            data: (spec.actual_delay_time as f32).to_be_bytes().to_vec(),
        },
        VarPayload {
            name: "actual_sampling_interval",
            dim_ids: vec![],
            nc_type: NC_FLOAT,
            data: (spec.actual_sampling_interval as f32).to_be_bytes().to_vec(),
        },
        VarPayload {
            name: "actual_run_time_length",
            dim_ids: vec![],
            nc_type: NC_FLOAT,
            data: (run_len as f32).to_be_bytes().to_vec(),
        },
        VarPayload {
            name: "ordinate_values",
            dim_ids: vec![0],
            nc_type: NC_FLOAT,
            data: spec
                .ordinate_values
                .iter()
                .flat_map(|v| v.to_be_bytes())
                .collect(),
        },
    ];
    if n_peaks > 0 {
        payloads.push(VarPayload {
            name: "peak_retention_time",
            dim_ids: vec![1],
            nc_type: NC_FLOAT,
            data: spec
                .peak_retention_time
                .iter()
                .take(n_peaks as usize)
                .flat_map(|v| v.to_be_bytes())
                .collect(),
        });
        payloads.push(VarPayload {
            name: "peak_area",
            dim_ids: vec![1],
            nc_type: NC_FLOAT,
            data: spec
                .peak_area
                .iter()
                .take(n_peaks as usize)
                .flat_map(|v| v.to_be_bytes())
                .collect(),
        });
    }

    // Two-pass header encoding so variable `begin` offsets are exact!
    let mut header = Vec::new();
    header.extend_from_slice(b"CDF");
    header.push(if version_64bit { 2 } else { 1 });
    header.extend_from_slice(&0u32.to_be_bytes()); // numrecs = 0

    // Dimensions
    header.extend_from_slice(&NC_DIMENSION.to_be_bytes());
    let dim_count = if n_peaks > 0 { 2u32 } else { 1u32 };
    header.extend_from_slice(&dim_count.to_be_bytes());
    write_nc_string(&mut header, "point_number");
    header.extend_from_slice(&n_pts.to_be_bytes());
    if n_peaks > 0 {
        write_nc_string(&mut header, "peak_number");
        header.extend_from_slice(&n_peaks.to_be_bytes());
    }

    // Global attributes
    header.extend_from_slice(&NC_ATTRIBUTE.to_be_bytes());
    header.extend_from_slice(&3u32.to_be_bytes());
    write_nc_char_attr(&mut header, "experiment_title", &spec.title);
    write_nc_char_attr(&mut header, "detector_unit", &spec.detector_unit);
    write_nc_char_attr(&mut header, "retention_unit", &spec.retention_unit);

    // Variable headers with placeholder offsets
    header.extend_from_slice(&NC_VARIABLE.to_be_bytes());
    header.extend_from_slice(&(payloads.len() as u32).to_be_bytes());
    let mut begin_patch_positions = Vec::new();
    for vp in &payloads {
        write_nc_string(&mut header, vp.name);
        header.extend_from_slice(&(vp.dim_ids.len() as u32).to_be_bytes());
        for &d in &vp.dim_ids {
            header.extend_from_slice(&d.to_be_bytes());
        }
        // Empty variable attributes
        header.extend_from_slice(&0u32.to_be_bytes());
        header.extend_from_slice(&0u32.to_be_bytes());
        header.extend_from_slice(&vp.nc_type.to_be_bytes());
        let padded_vsize = pad4_checked(vp.data.len())? as u32;
        header.extend_from_slice(&padded_vsize.to_be_bytes());
        begin_patch_positions.push(header.len());
        if version_64bit {
            header.extend_from_slice(&0u64.to_be_bytes());
        } else {
            header.extend_from_slice(&0u32.to_be_bytes());
        }
    }

    // Append data payloads and patch exact offsets
    for (vp, patch_pos) in payloads.iter().zip(begin_patch_positions) {
        let begin = header.len() as u64;
        if version_64bit {
            header[patch_pos..patch_pos + 8].copy_from_slice(&begin.to_be_bytes());
        } else {
            header[patch_pos..patch_pos + 4].copy_from_slice(&(begin as u32).to_be_bytes());
        }
        header.extend_from_slice(&vp.data);
        while !header.len().is_multiple_of(4) {
            header.push(0);
        }
    }

    Ok(header)
}

struct NcReadCtx<'a> {
    bytes: &'a [u8],
    dims: &'a [(String, u32)],
    numrecs: u32,
    recsize: u64,
}

/// Return `(unpadded_slab_bytes, padded_slab_bytes)` for a NetCDF-3 record variable.
fn record_var_slab_sizes(
    sub_dim_ids: &[usize],
    nc_type: u32,
    vsize: u32,
    dims: &[(String, u32)],
) -> Result<(u64, u64), ChromIoError> {
    let elem_size = nc_type_size(nc_type)? as u64;
    let mut elems: u64 = 1;
    for &did in sub_dim_ids {
        elems = elems
            .checked_mul(dims[did].1 as u64)
            .ok_or_else(|| ChromIoError::InvalidNetCdf("record slab dim product overflow".into()))?;
    }
    let unpadded = elems
        .checked_mul(elem_size)
        .ok_or_else(|| ChromIoError::InvalidNetCdf("record slab byte size overflow".into()))?;
    let padded = if vsize != u32::MAX {
        let vp = pad4_u64(vsize as u64)?;
        if unpadded > vp {
            return Err(ChromIoError::InvalidNetCdf(format!(
                "record slab unpadded size {unpadded} exceeds vsize {vsize}"
            )));
        }
        vp
    } else {
        pad4_u64(unpadded)?
    };
    Ok((unpadded, padded))
}

fn decode_nc_scalar(slice: &[u8], nc_type: u32, var_name: &str) -> Result<f64, ChromIoError> {
    match nc_type {
        NC_BYTE => Ok(slice[0] as i8 as f64),
        NC_SHORT => Ok(i16::from_be_bytes([slice[0], slice[1]]) as f64),
        NC_INT => Ok(i32::from_be_bytes(slice[0..4].try_into().unwrap()) as f64),
        NC_FLOAT => Ok(f32::from_be_bytes(slice[0..4].try_into().unwrap()) as f64),
        NC_DOUBLE => Ok(f64::from_be_bytes(slice[0..8].try_into().unwrap())),
        other => Err(ChromIoError::InvalidNetCdf(format!(
            "variable '{var_name}' has non-numeric nc_type {other}"
        ))),
    }
}

fn read_var_f64_vec(
    ctx: &NcReadCtx<'_>,
    var: &NcVar,
    max_elements: usize,
) -> Result<Vec<f64>, ChromIoError> {
    let is_record = var
        .dim_ids
        .first()
        .map(|&did| ctx.dims[did].1 == 0)
        .unwrap_or(false);

    let elem_size = nc_type_size(var.nc_type)?;
    let scale_factor = var
        .attrs
        .get("scale_factor")
        .and_then(NcAttr::first_f64)
        .filter(|v| v.is_finite());
    let add_offset = var
        .attrs
        .get("add_offset")
        .and_then(NcAttr::first_f64)
        .filter(|v| v.is_finite());
    let fill_value = var.attrs.get("_FillValue").and_then(NcAttr::first_f64);

    let apply_scaling = |raw: f64, idx: usize| -> Result<f64, ChromIoError> {
        // `_FillValue` samples stay exactly `0.0` (never shifted by `scale_factor` or `add_offset`).
        if let Some(fv) = fill_value
            && (raw - fv).abs() == 0.0
        {
            return Ok(0.0);
        }
        let mut val = raw;
        if let Some(sf) = scale_factor {
            val *= sf;
        }
        if let Some(ao) = add_offset {
            val += ao;
        }
        if !val.is_finite() {
            return Err(ChromIoError::NonFiniteData {
                field: var.name.clone(),
                index: idx,
            });
        }
        Ok(val)
    };

    if is_record {
        if ctx.numrecs == u32::MAX {
            return Err(ChromIoError::InvalidNetCdf(
                "streaming NetCDF numrecs (u32::MAX) is not supported".into(),
            ));
        }
        let n_recs = ctx.numrecs as usize;
        let mut per_rec_elems: usize = 1;
        for &did in &var.dim_ids[1..] {
            let dlen = ctx.dims[did].1 as usize;
            if dlen == 0 {
                return Err(ChromIoError::InvalidNetCdf(format!(
                    "record variable '{}' has invalid non-leading unlimited dimension",
                    var.name
                )));
            }
            per_rec_elems = per_rec_elems
                .checked_mul(dlen)
                .ok_or_else(|| ChromIoError::InvalidNetCdf("dimension product overflow".into()))?;
        }
        let total_elems = n_recs
            .checked_mul(per_rec_elems)
            .ok_or_else(|| ChromIoError::InvalidNetCdf("record element count overflow".into()))?;
        if total_elems == 0 {
            return Ok(Vec::new());
        }
        if total_elems > max_elements {
            return Err(ChromIoError::DecompressionBomb(format!(
                "NetCDF record variable '{}' element count {total_elems} exceeds limit {max_elements}",
                var.name
            )));
        }
        let slab_raw_bytes = per_rec_elems
            .checked_mul(elem_size)
            .ok_or_else(|| ChromIoError::InvalidNetCdf("record slab byte overflow".into()))?;
        if var.vsize != u32::MAX && slab_raw_bytes > var.vsize as usize {
            return Err(ChromIoError::InvalidNetCdf(format!(
                "record variable '{}' slab size {slab_raw_bytes} exceeds vsize {}",
                var.name, var.vsize
            )));
        }

        // Validate end-of-record offset against file length BEFORE allocating `Vec::with_capacity`
        if n_recs > 0 {
            let last_rec_off_u64 = var
                .begin
                .checked_add(
                    ((n_recs - 1) as u64)
                        .checked_mul(ctx.recsize)
                        .ok_or_else(|| {
                            ChromIoError::InvalidNetCdf("record offset multiplication overflow".into())
                        })?,
                )
                .ok_or_else(|| ChromIoError::InvalidNetCdf("record offset overflow".into()))?;
            let last_start = usize::try_from(last_rec_off_u64)
                .map_err(|_| ChromIoError::InvalidNetCdf("record offset exceeds usize".into()))?;
            let last_end = last_start
                .checked_add(slab_raw_bytes)
                .ok_or_else(|| ChromIoError::InvalidNetCdf("record end overflow".into()))?;
            if last_end > ctx.bytes.len() {
                return Err(ChromIoError::TruncatedInput(format!(
                    "NetCDF record variable '{}' extends to {last_end} past EOF ({})",
                    var.name,
                    ctx.bytes.len()
                )));
            }
        }

        let mut out = Vec::with_capacity(total_elems);
        for rec_idx in 0..n_recs {
            let rec_off_u64 = var
                .begin
                .checked_add((rec_idx as u64).checked_mul(ctx.recsize).ok_or_else(|| {
                    ChromIoError::InvalidNetCdf("record offset multiplication overflow".into())
                })?)
                .ok_or_else(|| ChromIoError::InvalidNetCdf("record offset overflow".into()))?;
            let start = usize::try_from(rec_off_u64)
                .map_err(|_| ChromIoError::InvalidNetCdf("record offset exceeds usize".into()))?;
            let end = start
                .checked_add(slab_raw_bytes)
                .ok_or_else(|| ChromIoError::InvalidNetCdf("record end overflow".into()))?;
            let slice = ctx.bytes.get(start..end).ok_or_else(|| {
                ChromIoError::TruncatedInput(format!(
                    "NetCDF record variable '{}' rec {rec_idx} [{start}..{end}] past EOF ({})",
                    var.name,
                    ctx.bytes.len()
                ))
            })?;
            for j in 0..per_rec_elems {
                let base = j * elem_size;
                let raw = decode_nc_scalar(&slice[base..base + elem_size], var.nc_type, &var.name)?;
                out.push(apply_scaling(raw, out.len())?);
            }
        }
        return Ok(out);
    }

    // Non-record (fixed-size) variable
    let mut count: usize = 1;
    for &did in &var.dim_ids {
        let dlen = ctx.dims[did].1 as usize;
        count = count
            .checked_mul(dlen)
            .ok_or_else(|| ChromIoError::InvalidNetCdf("dimension product overflow".into()))?;
    }
    if count > max_elements {
        return Err(ChromIoError::DecompressionBomb(format!(
            "NetCDF variable '{}' element count {count} exceeds limit {max_elements}",
            var.name
        )));
    }
    let byte_len = count
        .checked_mul(elem_size)
        .ok_or_else(|| ChromIoError::InvalidNetCdf("variable byte size overflow".into()))?;
    if var.vsize != u32::MAX && byte_len > var.vsize as usize {
        return Err(ChromIoError::InvalidNetCdf(format!(
            "variable '{}' computed size {byte_len} exceeds vsize {}",
            var.name, var.vsize
        )));
    }
    let start = usize::try_from(var.begin)
        .map_err(|_| ChromIoError::InvalidNetCdf("variable offset exceeds usize".into()))?;
    let end = start
        .checked_add(byte_len)
        .ok_or_else(|| ChromIoError::InvalidNetCdf("variable end overflow".into()))?;
    let slice = ctx.bytes.get(start..end).ok_or_else(|| {
        ChromIoError::TruncatedInput(format!(
            "NetCDF variable '{}' payload [{start}..{end}] extends past EOF ({})",
            var.name,
            ctx.bytes.len()
        ))
    })?;

    let mut out = Vec::with_capacity(count);
    for i in 0..count {
        let base = i * elem_size;
        let raw = decode_nc_scalar(&slice[base..base + elem_size], var.nc_type, &var.name)?;
        out.push(apply_scaling(raw, i)?);
    }
    Ok(out)
}

fn read_attr_list(bytes: &[u8], cur: &mut usize) -> Result<BTreeMap<String, NcAttr>, ChromIoError> {
    let mut attrs = BTreeMap::new();
    let tag = read_u32_be(bytes, cur)?;
    if tag == 0 {
        let _zero = read_u32_be(bytes, cur)?;
        return Ok(attrs);
    }
    if tag != NC_ATTRIBUTE {
        return Err(ChromIoError::InvalidNetCdf(format!(
            "unexpected attribute list tag {tag}"
        )));
    }
    let count = read_u32_be(bytes, cur)? as usize;
    if count > 4096 {
        return Err(ChromIoError::InvalidNetCdf("excessive attribute count".into()));
    }
    for _ in 0..count {
        let name = read_nc_string(bytes, cur)?;
        let nc_type = read_u32_be(bytes, cur)?;
        let nelems = read_u32_be(bytes, cur)? as usize;
        let elem_size = nc_type_size(nc_type)?;
        let raw_len = nelems
            .checked_mul(elem_size)
            .ok_or_else(|| ChromIoError::InvalidNetCdf("attribute length overflow".into()))?;
        let padded = pad4_checked(raw_len)?;
        let end = cur
            .checked_add(padded)
            .ok_or_else(|| ChromIoError::InvalidNetCdf("attribute offset overflow".into()))?;
        let slice = bytes
            .get(*cur..end)
            .ok_or_else(|| ChromIoError::TruncatedInput("truncated NetCDF attribute".into()))?;
        if nc_type == NC_CHAR {
            let s = String::from_utf8_lossy(&slice[..raw_len])
                .trim_end_matches('\0')
                .to_string();
            attrs.insert(name, NcAttr::Str(s));
        } else if nelems <= 64 {
            let mut vals = Vec::with_capacity(nelems);
            for i in 0..nelems {
                let base = i * elem_size;
                if let Ok(v) = decode_nc_scalar(&slice[base..base + elem_size], nc_type, &name) {
                    vals.push(v);
                }
            }
            attrs.insert(name, NcAttr::Num(vals));
        }
        *cur = end;
    }
    Ok(attrs)
}

fn read_nc_string(bytes: &[u8], cur: &mut usize) -> Result<String, ChromIoError> {
    let len = read_u32_be(bytes, cur)? as usize;
    if len > 65_536 {
        return Err(ChromIoError::InvalidNetCdf("NetCDF name too long".into()));
    }
    let padded = pad4_checked(len)?;
    let end = cur
        .checked_add(padded)
        .ok_or_else(|| ChromIoError::InvalidNetCdf("string offset overflow".into()))?;
    let slice = bytes
        .get(*cur..end)
        .ok_or_else(|| ChromIoError::TruncatedInput("truncated NetCDF string".into()))?;
    *cur = end;
    Ok(String::from_utf8_lossy(&slice[..len]).to_string())
}

fn write_nc_string(out: &mut Vec<u8>, s: &str) {
    let b = s.as_bytes();
    out.extend_from_slice(&(b.len() as u32).to_be_bytes());
    out.extend_from_slice(b);
    while !out.len().is_multiple_of(4) {
        out.push(0);
    }
}

fn write_nc_char_attr(out: &mut Vec<u8>, name: &str, value: &str) {
    write_nc_string(out, name);
    out.extend_from_slice(&NC_CHAR.to_be_bytes());
    let b = value.as_bytes();
    out.extend_from_slice(&(b.len() as u32).to_be_bytes());
    out.extend_from_slice(b);
    while !out.len().is_multiple_of(4) {
        out.push(0);
    }
}

fn nc_type_size(nc_type: u32) -> Result<usize, ChromIoError> {
    match nc_type {
        NC_BYTE | NC_CHAR => Ok(1),
        NC_SHORT => Ok(2),
        NC_INT | NC_FLOAT => Ok(4),
        NC_DOUBLE => Ok(8),
        other => Err(ChromIoError::InvalidNetCdf(format!(
            "unknown NetCDF type code {other}"
        ))),
    }
}

fn pad4_checked(n: usize) -> Result<usize, ChromIoError> {
    n.checked_add(3)
        .map(|v| v & !3)
        .ok_or_else(|| ChromIoError::InvalidNetCdf("NetCDF 4-byte alignment overflow".into()))
}

fn pad4_u64(n: u64) -> Result<u64, ChromIoError> {
    n.checked_add(3)
        .map(|v| v & !3)
        .ok_or_else(|| ChromIoError::InvalidNetCdf("NetCDF 4-byte alignment overflow".into()))
}

fn read_u32_be(bytes: &[u8], cur: &mut usize) -> Result<u32, ChromIoError> {
    let end = cur
        .checked_add(4)
        .ok_or_else(|| ChromIoError::TruncatedInput("cursor overflow".into()))?;
    let s = bytes
        .get(*cur..end)
        .ok_or_else(|| ChromIoError::TruncatedInput("unexpected EOF reading u32".into()))?;
    *cur = end;
    Ok(u32::from_be_bytes([s[0], s[1], s[2], s[3]]))
}

fn read_u64_be(bytes: &[u8], cur: &mut usize) -> Result<u64, ChromIoError> {
    let end = cur
        .checked_add(8)
        .ok_or_else(|| ChromIoError::TruncatedInput("cursor overflow".into()))?;
    let s = bytes
        .get(*cur..end)
        .ok_or_else(|| ChromIoError::TruncatedInput("unexpected EOF reading u64".into()))?;
    *cur = end;
    Ok(u64::from_be_bytes(s.try_into().unwrap()))
}
