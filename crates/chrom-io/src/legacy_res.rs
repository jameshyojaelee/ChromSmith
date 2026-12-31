use std::collections::{BTreeMap, HashSet};

use chrom_model::{
    AxisUnit, ChannelKind, ChromChannel, ChromRun, ColumnMetadata, DelayVolumeConfig, FractionMark,
    Modality, POSTURE_NOTICE, RunEvent, RunEventKind, SampleMetadata, TimeVolumeMap, sha256_hex,
};

use crate::error::ChromIoError;
use crate::limits::IoLimits;

const CFB_MAGIC: [u8; 8] = [0xD0, 0xCF, 0x11, 0xE0, 0xA1, 0xB1, 0x1A, 0xE1];
const ENDOFCHAIN: u32 = 0xFFFF_FFFE;
const FREESECT: u32 = 0xFFFF_FFFF;
const FATSECT: u32 = 0xFFFF_FFFD;
const DIFSECT: u32 = 0xFFFF_FFFC;
const MAXREGSECT: u32 = 0xFFFF_FFFA;

/// Curve stream input for constructing a clean-room synthetic legacy `.res` CFB archive.
#[derive(Debug, Clone)]
pub struct SyntheticLegacyCurve {
    pub stream_name: String,
    pub kind: ChannelKind,
    pub y_unit: String,
    pub times_min: Vec<f64>,
    pub values: Vec<f64>,
}

/// Specification for constructing a clean-room synthetic legacy `.res` OLE2/CFB file.
#[derive(Debug, Clone)]
pub struct SyntheticLegacyResSpec {
    pub run_id: String,
    pub title: String,
    pub injection_time_min: f64,
    pub curves: Vec<SyntheticLegacyCurve>,
    pub fractions: Vec<FractionMark>,
    pub column: ColumnMetadata,
}

/// Clean-room pure-Rust OLE2/CFB (Compound File Binary) structural container reader
/// and curve stream extractor for legacy `.res` liquid purification files.
///
/// Enforces strict sector-chain cycle detection, FAT/MiniFAT bounds checks,
/// and extraction byte caps.
#[derive(Debug, Default)]
pub struct LegacyResCompound;

impl LegacyResCompound {
    /// Extract all named streams from a CFB/OLE2 binary container with strict cycle & bounds checks.
    pub fn read_cfb_streams(
        bytes: &[u8],
        limits: &IoLimits,
    ) -> Result<BTreeMap<String, Vec<u8>>, ChromIoError> {
        if bytes.len() > limits.max_file_bytes {
            return Err(ChromIoError::DecompressionBomb(format!(
                "CFB size {} exceeds max_file_bytes {}",
                bytes.len(),
                limits.max_file_bytes
            )));
        }
        if bytes.len() < 512 {
            return Err(ChromIoError::TruncatedInput(
                "CFB header truncated (< 512 bytes)".into(),
            ));
        }
        if bytes[0..8] != CFB_MAGIC {
            return Err(ChromIoError::InvalidArchive(
                "invalid OLE2/CFB magic signature".into(),
            ));
        }

        let major_ver = read_u16_le(bytes, 26)?;
        let sector_shift = read_u16_le(bytes, 30)?;
        let mini_sector_shift = read_u16_le(bytes, 32)?;
        if !matches!((major_ver, sector_shift), (3, 9) | (4, 12)) {
            return Err(ChromIoError::CfbBoundsError(format!(
                "unsupported CFB version {major_ver} / sector shift {sector_shift}"
            )));
        }
        if mini_sector_shift != 6 {
            return Err(ChromIoError::CfbBoundsError(format!(
                "unsupported CFB mini-sector shift {mini_sector_shift}"
            )));
        }

        let sector_size = 1usize << sector_shift;
        let mini_sector_size = 1usize << mini_sector_shift;
        if bytes.len() < sector_size {
            return Err(ChromIoError::TruncatedInput(
                "CFB shorter than one header sector".into(),
            ));
        }

        let num_fat_sectors = read_u32_le(bytes, 44)? as usize;
        let first_dir_sector = read_u32_le(bytes, 48)?;
        let mini_cutoff = read_u32_le(bytes, 56)? as usize;
        let first_minifat_sector = read_u32_le(bytes, 60)?;
        let num_minifat_sectors = read_u32_le(bytes, 64)? as usize;
        let first_difat_sector = read_u32_le(bytes, 68)?;
        let num_difat_sectors = read_u32_le(bytes, 72)? as usize;

        let total_file_sectors = (bytes.len().saturating_sub(sector_size)) / sector_size;
        if total_file_sectors > limits.max_cfb_sectors {
            return Err(ChromIoError::CfbBoundsError(format!(
                "CFB sector count {total_file_sectors} exceeds limit {}",
                limits.max_cfb_sectors
            )));
        }

        if num_fat_sectors > limits.max_cfb_sectors || num_fat_sectors > total_file_sectors {
            return Err(ChromIoError::CfbBoundsError(format!(
                "declared FAT sector count {num_fat_sectors} exceeds bounds (file sectors {total_file_sectors}, limit {})",
                limits.max_cfb_sectors
            )));
        }
        let max_fat_sectors = num_fat_sectors.min(limits.max_cfb_sectors);

        // Gather deduplicated FAT sector indices from header DIFAT (109 entries at offset 76) + DIFAT chain
        let mut fat_sector_ids = Vec::with_capacity(max_fat_sectors.min(109));
        let mut seen_fat_sids = HashSet::new();
        for i in 0..109 {
            if fat_sector_ids.len() >= max_fat_sectors {
                break;
            }
            let sid = read_u32_le(bytes, 76 + i * 4)?;
            if sid == FREESECT || sid == ENDOFCHAIN {
                continue;
            }
            if (sid as usize) >= total_file_sectors {
                return Err(ChromIoError::CfbBoundsError(format!(
                    "DIFAT FAT sector {sid} out of bounds (total {total_file_sectors})"
                )));
            }
            if seen_fat_sids.insert(sid) {
                fat_sector_ids.push(sid);
            }
        }

        // Follow extra DIFAT sectors if any (with cycle detection & bounded count!)
        let mut difat_cur = first_difat_sector;
        let mut visited_difat = HashSet::new();
        let max_difat_steps = num_difat_sectors.min(total_file_sectors);
        for _ in 0..max_difat_steps {
            if fat_sector_ids.len() >= max_fat_sectors {
                break;
            }
            if difat_cur == ENDOFCHAIN || difat_cur == FREESECT {
                break;
            }
            if !visited_difat.insert(difat_cur) {
                return Err(ChromIoError::CfbCycleDetected { sector: difat_cur });
            }
            let sec = sector_slice(bytes, sector_size, difat_cur)?;
            let entries_per_difat = sector_size / 4 - 1;
            for j in 0..entries_per_difat {
                if fat_sector_ids.len() >= max_fat_sectors {
                    break;
                }
                let sid = read_u32_le(sec, j * 4)?;
                if sid != FREESECT && sid != ENDOFCHAIN {
                    if (sid as usize) >= total_file_sectors {
                        return Err(ChromIoError::CfbBoundsError(format!(
                            "extended DIFAT sector {sid} out of bounds"
                        )));
                    }
                    if seen_fat_sids.insert(sid) {
                        fat_sector_ids.push(sid);
                    }
                }
            }
            difat_cur = read_u32_le(sec, entries_per_difat * 4)?;
        }

        if fat_sector_ids.len() < num_fat_sectors {
            return Err(ChromIoError::CfbBoundsError(format!(
                "declared {num_fat_sectors} FAT sectors but only {} unique sectors found",
                fat_sector_ids.len()
            )));
        }

        // Build complete FAT table strictly bounded by num_fat_sectors
        let mut fat: Vec<u32> = Vec::with_capacity(num_fat_sectors * (sector_size / 4));
        for &fsid in fat_sector_ids.iter().take(num_fat_sectors) {
            let sec = sector_slice(bytes, sector_size, fsid)?;
            for chunk in sec.as_chunks::<4>().0 {
                fat.push(u32::from_le_bytes([chunk[0], chunk[1], chunk[2], chunk[3]]));
            }
        }

        // Read directory chain with strict cycle detection
        let dir_bytes = read_fat_chain(
            bytes,
            sector_size,
            &fat,
            first_dir_sector,
            limits.max_uncompressed_bytes,
            total_file_sectors,
        )?;
        if dir_bytes.len() < 128 {
            return Err(ChromIoError::TruncatedInput(
                "CFB directory stream shorter than 128 bytes".into(),
            ));
        }

        // Parse directory entries preserving original directory indices for tree traversal
        const NOSTREAM: u32 = 0xFFFF_FFFF;
        struct DirEntry {
            name: String,
            obj_type: u8,
            left_sibling: u32,
            right_sibling: u32,
            child_id: u32,
            start_sector: u32,
            stream_size: usize,
        }
        let mut dir_entries: Vec<Option<DirEntry>> = Vec::new();
        for chunk in dir_bytes.as_chunks::<128>().0 {
            let obj_type = chunk[66];
            if obj_type == 0 {
                dir_entries.push(None);
                continue;
            }
            let name_byte_len = (read_u16_le(chunk, 64)? as usize).min(64);
            let mut u16s = Vec::with_capacity(name_byte_len / 2);
            for pair in chunk[..name_byte_len].as_chunks::<2>().0 {
                let code = u16::from_le_bytes([pair[0], pair[1]]);
                if code == 0 {
                    break;
                }
                u16s.push(code);
            }
            let name = String::from_utf16_lossy(&u16s);
            let left_sibling = read_u32_le(chunk, 68)?;
            let right_sibling = read_u32_le(chunk, 72)?;
            let child_id = read_u32_le(chunk, 76)?;
            let start_sector = read_u32_le(chunk, 116)?;
            let size_lo = read_u32_le(chunk, 120)? as u64;
            let size_hi = if major_ver == 4 {
                read_u32_le(chunk, 124)? as u64
            } else {
                0
            };
            let stream_size_u64 = (size_hi << 32) | size_lo;
            if stream_size_u64 > limits.max_uncompressed_bytes as u64 {
                return Err(ChromIoError::DecompressionBomb(format!(
                    "CFB stream '{name}' size {stream_size_u64} exceeds limit {}",
                    limits.max_uncompressed_bytes
                )));
            }
            dir_entries.push(Some(DirEntry {
                name,
                obj_type,
                left_sibling,
                right_sibling,
                child_id,
                start_sector,
                stream_size: stream_size_u64 as usize,
            }));
        }

        // Build MiniFAT & MiniStream if root entry has one
        let mut minifat: Vec<u32> = Vec::new();
        if num_minifat_sectors > 0 && first_minifat_sector <= MAXREGSECT {
            let mf_bytes = read_fat_chain(
                bytes,
                sector_size,
                &fat,
                first_minifat_sector,
                limits.max_uncompressed_bytes,
                total_file_sectors,
            )?;
            for chunk in mf_bytes.as_chunks::<4>().0 {
                minifat.push(u32::from_le_bytes([chunk[0], chunk[1], chunk[2], chunk[3]]));
            }
        }

        let root_entry_opt = dir_entries
            .iter()
            .flatten()
            .find(|d| d.obj_type == 5);
        let mini_stream = if let Some(root_entry) = root_entry_opt {
            if root_entry.stream_size > 0 && root_entry.start_sector <= MAXREGSECT {
                let mut raw = read_fat_chain(
                    bytes,
                    sector_size,
                    &fat,
                    root_entry.start_sector,
                    limits.max_uncompressed_bytes,
                    total_file_sectors,
                )?;
                raw.truncate(root_entry.stream_size);
                raw
            } else {
                Vec::new()
            }
        } else {
            Vec::new()
        };

        // Traverse CFB red-black directory tree preserving full Storage/Stream paths;
        // enforce strict depth (<= 32), entry caps, and cycle detection.
        // Fall back to flat scan when Root Entry has NOSTREAM child (minimal synthetic CFB).
        const MAX_DIR_DEPTH: usize = 32;
        let mut ordered_streams: Vec<(String, usize)> = Vec::new();
        if let Some(root_entry) = root_entry_opt
            && root_entry.child_id != NOSTREAM
        {
            let mut visited_nodes: HashSet<usize> = HashSet::new();
            let max_visited = limits.max_entries.saturating_mul(4).max(4096);
            let mut stack: Vec<(usize, String, usize)> =
                vec![(root_entry.child_id as usize, String::new(), 0usize)];
            while let Some((node_idx, prefix, depth)) = stack.pop() {
                if depth > MAX_DIR_DEPTH {
                    return Err(ChromIoError::CfbBoundsError(format!(
                        "CFB directory depth {depth} exceeds maximum {MAX_DIR_DEPTH}"
                    )));
                }
                if !visited_nodes.insert(node_idx) {
                    return Err(ChromIoError::CfbCycleDetected {
                        sector: node_idx as u32,
                    });
                }
                if visited_nodes.len() > max_visited {
                    return Err(ChromIoError::DecompressionBomb(format!(
                        "CFB directory node count exceeds limit {max_visited}"
                    )));
                }
                let Some(Some(entry)) = dir_entries.get(node_idx) else {
                    continue;
                };
                if entry.right_sibling != NOSTREAM {
                    stack.push((entry.right_sibling as usize, prefix.clone(), depth));
                }
                if entry.left_sibling != NOSTREAM {
                    stack.push((entry.left_sibling as usize, prefix.clone(), depth));
                }
                let full_path = if prefix.is_empty() {
                    entry.name.clone()
                } else {
                    format!("{prefix}/{}", entry.name)
                };
                if entry.obj_type == 1 && entry.child_id != NOSTREAM {
                    if depth + 1 > MAX_DIR_DEPTH {
                        return Err(ChromIoError::CfbBoundsError(format!(
                            "CFB storage nesting depth exceeds maximum {MAX_DIR_DEPTH}"
                        )));
                    }
                    // Storage directory node
                    stack.push((entry.child_id as usize, full_path, depth + 1));
                } else if entry.obj_type == 2 {
                    if ordered_streams.len() >= limits.max_entries {
                        return Err(ChromIoError::DecompressionBomb(format!(
                            "CFB stream count exceeds max_entries {}",
                            limits.max_entries
                        )));
                    }
                    ordered_streams.push((full_path, node_idx));
                }
            }
        } else {
            for (idx, opt) in dir_entries.iter().enumerate() {
                if let Some(entry) = opt
                    && entry.obj_type == 2
                {
                    if ordered_streams.len() >= limits.max_entries {
                        return Err(ChromIoError::DecompressionBomb(format!(
                            "CFB stream count exceeds max_entries {}",
                            limits.max_entries
                        )));
                    }
                    ordered_streams.push((entry.name.clone(), idx));
                }
            }
        }

        // Extract user streams (obj_type == 2)
        let mut streams = BTreeMap::new();
        let mut total_extracted: usize = 0;

        for (full_path, node_idx) in ordered_streams {
            let Some(Some(entry)) = dir_entries.get(node_idx) else {
                continue;
            };
            if streams.len() >= limits.max_entries {
                return Err(ChromIoError::DecompressionBomb(format!(
                    "CFB stream count exceeds max_entries {}",
                    limits.max_entries
                )));
            }
            let remaining = limits.max_uncompressed_bytes.saturating_sub(total_extracted);
            if entry.stream_size > remaining {
                return Err(ChromIoError::DecompressionBomb(format!(
                    "CFB total extracted bytes exceeds limit {}",
                    limits.max_uncompressed_bytes
                )));
            }

            let data = if entry.stream_size == 0 {
                Vec::new()
            } else if entry.stream_size < mini_cutoff && !minifat.is_empty() {
                read_minifat_chain(
                    &mini_stream,
                    mini_sector_size,
                    &minifat,
                    entry.start_sector,
                    entry.stream_size,
                )?
            } else {
                let mut raw = read_fat_chain(
                    bytes,
                    sector_size,
                    &fat,
                    entry.start_sector,
                    remaining,
                    total_file_sectors,
                )?;
                if raw.len() < entry.stream_size {
                    return Err(ChromIoError::TruncatedInput(format!(
                        "CFB stream '{full_path}' shorter than declared size {}",
                        entry.stream_size
                    )));
                }
                raw.truncate(entry.stream_size);
                raw
            };

            total_extracted = total_extracted.saturating_add(data.len());
            streams.insert(full_path, data);
        }

        Ok(streams)
    }

    /// Parse a legacy `.res` OLE2/CFB purification file into an immutable `ChromRun`.
    pub fn parse_bytes(bytes: &[u8], limits: &IoLimits) -> Result<ChromRun, ChromIoError> {
        let raw_sha256 = sha256_hex(bytes);
        let streams = Self::read_cfb_streams(bytes, limits)?;

        let find_stream = |leaf: &str| -> Option<&Vec<u8>> {
            streams.get(leaf).or_else(|| {
                streams
                    .iter()
                    .find(|(k, _)| k.rsplit('/').next() == Some(leaf))
                    .map(|(_, v)| v)
            })
        };

        // Read optional Metadata JSON stream
        let mut run_id = "legacy-res-run".to_string();
        let mut title = "Legacy Purification Run".to_string();
        let mut injection_time_min = 0.0_f64;
        let mut column = ColumnMetadata::default();
        let mut fractions = Vec::new();

        if let Some(meta_bytes) = find_stream("Metadata") {
            let meta: serde_json::Value = serde_json::from_slice(meta_bytes).map_err(|e| {
                ChromIoError::InvalidArchive(format!("legacy .res Metadata JSON error: {e}"))
            })?;
            if let Some(id) = meta.get("run_id").and_then(|v| v.as_str()) {
                run_id = id.to_string();
            }
            if let Some(t) = meta.get("title").and_then(|v| v.as_str()) {
                title = t.to_string();
            }
            if let Some(inj) = meta.get("injection_time_min").and_then(|v| v.as_f64()) {
                if !inj.is_finite() {
                    return Err(ChromIoError::NonFiniteData {
                        field: "injection_time_min".into(),
                        index: 0,
                    });
                }
                injection_time_min = inj;
            }
            if let Some(col_val) = meta.get("column")
                && let Ok(parsed_col) = serde_json::from_value::<ColumnMetadata>(col_val.clone()) {
                    column = parsed_col;
                }
        }

        if let Some(frac_bytes) = find_stream("Fractions") {
            fractions = serde_json::from_slice(frac_bytes).map_err(|e| {
                ChromIoError::InvalidArchive(format!("legacy .res Fractions JSON error: {e}"))
            })?;
        }

        // Decode curve streams prefixed with `Curve_` (flat or inside a storage)
        let mut channels = Vec::new();
        for (name, data) in &streams {
            let leaf = name.rsplit('/').next().unwrap_or(name);
            if !leaf.starts_with("Curve_") {
                continue;
            }
            let ch = decode_legacy_curve_stream(leaf, data, limits.max_points_per_channel)?;
            channels.push(ch);
        }

        if channels.is_empty() {
            return Err(ChromIoError::MissingRequiredSeries(
                "legacy .res CFB archive contained no curve streams".into(),
            ));
        }

        let events = vec![RunEvent {
            kind: RunEventKind::Injection,
            label: "Injection".into(),
            time_min: Some(injection_time_min),
            volume_ml: Some(0.0),
        }];

        let time_volume_map = if let Some(flow_ch) = channels
            .iter()
            .find(|c| matches!(c.kind, ChannelKind::FlowRateMlMin))
        {
            TimeVolumeMap::from_flow_profile(&flow_ch.x, &flow_ch.y, injection_time_min)?
        } else {
            let p = &channels[0];
            let t0 = *p.x.first().unwrap_or(&0.0);
            let t1 = *p.x.last().unwrap_or(&1.0);
            TimeVolumeMap::from_constant_flow(t0, t1.max(t0 + 1.0), 1.0, injection_time_min)?
        };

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
}

/// Build a clean-room synthetic OLE2/CFB v3 (512-byte sector) `.res` file for tests and benchmarks.
pub fn build_synthetic_legacy_res(spec: &SyntheticLegacyResSpec) -> Result<Vec<u8>, ChromIoError> {
    let mut stream_blobs: Vec<(String, Vec<u8>)> = Vec::new();

    let meta = serde_json::json!({
        "run_id": spec.run_id,
        "title": spec.title,
        "injection_time_min": spec.injection_time_min,
        "column": spec.column,
    });
    stream_blobs.push((
        "Metadata".into(),
        serde_json::to_vec(&meta).map_err(|e| ChromIoError::InvalidArchive(e.to_string()))?,
    ));

    if !spec.fractions.is_empty() {
        stream_blobs.push((
            "Fractions".into(),
            serde_json::to_vec(&spec.fractions)
                .map_err(|e| ChromIoError::InvalidArchive(e.to_string()))?,
        ));
    }

    for curve in &spec.curves {
        let mut blob = Vec::new();
        let (kind_tag, wl): (u8, f64) = match curve.kind {
            ChannelKind::UvAbsorbance { wavelength_nm } => (1, wavelength_nm),
            ChannelKind::ConductivityMsCm => (2, 0.0),
            ChannelKind::PercentBufferB => (3, 0.0),
            ChannelKind::PressureMpa => (4, 0.0),
            ChannelKind::FlowRateMlMin => (5, 0.0),
            ChannelKind::Ph => (6, 0.0),
            _ => (1, 280.0),
        };
        blob.push(kind_tag);
        blob.extend_from_slice(&wl.to_le_bytes());
        let unit_bytes = curve.y_unit.as_bytes();
        blob.extend_from_slice(&(unit_bytes.len() as u16).to_le_bytes());
        blob.extend_from_slice(unit_bytes);
        let n = curve.times_min.len().min(curve.values.len()) as u32;
        blob.extend_from_slice(&n.to_le_bytes());
        for i in 0..n as usize {
            blob.extend_from_slice(&curve.times_min[i].to_le_bytes());
            blob.extend_from_slice(&curve.values[i].to_le_bytes());
        }
        let sname = if curve.stream_name.starts_with("Curve_") {
            curve.stream_name.clone()
        } else {
            format!("Curve_{}", curve.stream_name)
        };
        stream_blobs.push((sname, blob));
    }

    write_cfb_v3(&stream_blobs)
}

/// Write a valid CFB v3 container (512-byte sectors, mini_cutoff=0 so all streams use regular FAT
/// for crystal-clear deterministic layout).
pub fn write_cfb_v3(streams: &[(String, Vec<u8>)]) -> Result<Vec<u8>, ChromIoError> {
    const SEC: usize = 512;

    // Allocate regular sectors for streams first, then directory sectors, then FAT sectors.
    let mut sector_data: Vec<[u8; SEC]> = Vec::new();
    let mut fat: Vec<u32> = Vec::new();

    struct DirMeta {
        name: String,
        start_sector: u32,
        size: u32,
    }
    let mut metas = Vec::new();

    for (name, data) in streams {
        if data.is_empty() {
            metas.push(DirMeta {
                name: name.clone(),
                start_sector: ENDOFCHAIN,
                size: 0,
            });
            continue;
        }
        let start = sector_data.len() as u32;
        let chunks: Vec<&[u8]> = data.chunks(SEC).collect();
        for (idx, chunk) in chunks.iter().enumerate() {
            let mut buf = [0u8; SEC];
            buf[..chunk.len()].copy_from_slice(chunk);
            let cur_sid = sector_data.len() as u32;
            sector_data.push(buf);
            if idx + 1 < chunks.len() {
                fat.push(cur_sid + 1);
            } else {
                fat.push(ENDOFCHAIN);
            }
        }
        metas.push(DirMeta {
            name: name.clone(),
            start_sector: start,
            size: data.len() as u32,
        });
    }

    // Build directory entries (Root Entry + stream entries), 4 entries per 512-byte sector
    let total_dir_entries = 1 + metas.len();
    let dir_sectors = total_dir_entries.div_ceil(4);
    let first_dir_sector = sector_data.len() as u32;

    let mut dir_buf = vec![0u8; dir_sectors * SEC];
    // Root Entry (index 0)
    write_dir_entry(&mut dir_buf[0..128], "Root Entry", 5, ENDOFCHAIN, 0);
    for (i, m) in metas.iter().enumerate() {
        let off = (i + 1) * 128;
        write_dir_entry(&mut dir_buf[off..off + 128], &m.name, 2, m.start_sector, m.size);
    }

    for s in 0..dir_sectors {
        let mut sec = [0u8; SEC];
        sec.copy_from_slice(&dir_buf[s * SEC..(s + 1) * SEC]);
        let cur_sid = sector_data.len() as u32;
        sector_data.push(sec);
        if s + 1 < dir_sectors {
            fat.push(cur_sid + 1);
        } else {
            fat.push(ENDOFCHAIN);
        }
    }

    // Determine how many FAT sectors we need (each holds 128 u32 entries)
    let mut num_fat_sectors = 1usize;
    loop {
        let total_sectors = sector_data.len() + num_fat_sectors;
        let needed = total_sectors.div_ceil(128);
        if needed <= num_fat_sectors {
            break;
        }
        num_fat_sectors = needed;
    }
    if num_fat_sectors > 109 {
        return Err(ChromIoError::CfbBoundsError(
            "synthetic CFB exceeds 109 header DIFAT FAT sectors".into(),
        ));
    }

    let first_fat_sector = sector_data.len() as u32;
    let mut fat_sids = Vec::new();
    for i in 0..num_fat_sectors {
        fat_sids.push(first_fat_sector + i as u32);
        fat.push(FATSECT);
    }
    while fat.len() < num_fat_sectors * 128 {
        fat.push(FREESECT);
    }

    for i in 0..num_fat_sectors {
        let mut sec = [0u8; SEC];
        for j in 0..128 {
            let entry = fat[i * 128 + j];
            sec[j * 4..j * 4 + 4].copy_from_slice(&entry.to_le_bytes());
        }
        sector_data.push(sec);
    }

    // Build 512-byte CFB v3 header
    let mut header = [0u8; SEC];
    header[0..8].copy_from_slice(&CFB_MAGIC);
    header[24..26].copy_from_slice(&0x003Eu16.to_le_bytes()); // minor version
    header[26..28].copy_from_slice(&0x0003u16.to_le_bytes()); // major version 3
    header[28..30].copy_from_slice(&0xFFFEu16.to_le_bytes()); // little-endian BOM
    header[30..32].copy_from_slice(&9u16.to_le_bytes()); // sector shift 512
    header[32..34].copy_from_slice(&6u16.to_le_bytes()); // mini sector shift 64
    header[44..48].copy_from_slice(&(num_fat_sectors as u32).to_le_bytes());
    header[48..52].copy_from_slice(&first_dir_sector.to_le_bytes());
    header[56..60].copy_from_slice(&0u32.to_le_bytes()); // mini cutoff = 0 (all regular FAT)
    header[60..64].copy_from_slice(&ENDOFCHAIN.to_le_bytes()); // first minifat
    header[64..68].copy_from_slice(&0u32.to_le_bytes()); // num minifat
    header[68..72].copy_from_slice(&ENDOFCHAIN.to_le_bytes()); // first difat
    header[72..76].copy_from_slice(&0u32.to_le_bytes()); // num difat
    for i in 0..109 {
        let val = fat_sids.get(i).copied().unwrap_or(FREESECT);
        header[76 + i * 4..76 + i * 4 + 4].copy_from_slice(&val.to_le_bytes());
    }

    let mut out = Vec::with_capacity((1 + sector_data.len()) * SEC);
    out.extend_from_slice(&header);
    for sec in &sector_data {
        out.extend_from_slice(sec);
    }
    Ok(out)
}

/// Inject a self-looping FAT cycle on sector 0 of a valid CFB v3 buffer (for security tests).
pub fn inject_cfb_fat_cycle(mut cfb_bytes: Vec<u8>) -> Vec<u8> {
    if cfb_bytes.len() >= 1024 {
        let fat_sid = u32::from_le_bytes([
            cfb_bytes[76],
            cfb_bytes[77],
            cfb_bytes[78],
            cfb_bytes[79],
        ]) as usize;
        let fat_offset = (1 + fat_sid) * 512;
        if fat_offset + 4 <= cfb_bytes.len() {
            // Point sector 0 -> sector 0 (immediate cycle!)
            cfb_bytes[fat_offset..fat_offset + 4].copy_from_slice(&0u32.to_le_bytes());
        }
    }
    cfb_bytes
}

fn write_dir_entry(slot: &mut [u8], name: &str, obj_type: u8, start_sector: u32, size: u32) {
    let utf16: Vec<u16> = name.encode_utf16().take(31).collect();
    for (i, &u) in utf16.iter().enumerate() {
        slot[i * 2..i * 2 + 2].copy_from_slice(&u.to_le_bytes());
    }
    let byte_len = ((utf16.len() + 1) * 2) as u16;
    slot[64..66].copy_from_slice(&byte_len.to_le_bytes());
    slot[66] = obj_type;
    slot[67] = 1; // black color
    slot[68..72].copy_from_slice(&0xFFFF_FFFFu32.to_le_bytes()); // left sibling
    slot[72..76].copy_from_slice(&0xFFFF_FFFFu32.to_le_bytes()); // right sibling
    slot[76..80].copy_from_slice(&0xFFFF_FFFFu32.to_le_bytes()); // child
    slot[116..120].copy_from_slice(&start_sector.to_le_bytes());
    slot[120..124].copy_from_slice(&size.to_le_bytes());
}

fn decode_legacy_curve_stream(
    stream_name: &str,
    data: &[u8],
    max_points: usize,
) -> Result<ChromChannel, ChromIoError> {
    if data.len() < 15 {
        return Err(ChromIoError::TruncatedInput(format!(
            "legacy curve stream '{stream_name}' too short"
        )));
    }
    let kind_tag = data[0];
    let wl = f64::from_le_bytes(data[1..9].try_into().unwrap());
    let unit_len = u16::from_le_bytes([data[9], data[10]]) as usize;
    if 11 + unit_len + 4 > data.len() {
        return Err(ChromIoError::TruncatedInput(format!(
            "legacy curve stream '{stream_name}' unit header truncated"
        )));
    }
    let y_unit = std::str::from_utf8(&data[11..11 + unit_len])
        .unwrap_or("AU")
        .to_string();
    let count_off = 11 + unit_len;
    let count = u32::from_le_bytes(data[count_off..count_off + 4].try_into().unwrap()) as usize;
    if count > max_points {
        return Err(ChromIoError::DecompressionBomb(format!(
            "legacy curve '{stream_name}' count {count} exceeds limit {max_points}"
        )));
    }
    let payload_off = count_off + 4;
    let needed = payload_off
        .checked_add(count.checked_mul(16).ok_or_else(|| {
            ChromIoError::DecompressionBomb("legacy curve size overflow".into())
        })?)
        .ok_or_else(|| ChromIoError::DecompressionBomb("legacy curve size overflow".into()))?;
    if data.len() < needed {
        return Err(ChromIoError::TruncatedInput(format!(
            "legacy curve '{stream_name}' truncated"
        )));
    }

    let mut x = Vec::with_capacity(count);
    let mut y = Vec::with_capacity(count);
    for i in 0..count {
        let base = payload_off + i * 16;
        let xv = f64::from_le_bytes(data[base..base + 8].try_into().unwrap());
        let yv = f64::from_le_bytes(data[base + 8..base + 16].try_into().unwrap());
        if !xv.is_finite() {
            return Err(ChromIoError::NonFiniteData {
                field: format!("{stream_name}.x"),
                index: i,
            });
        }
        if !yv.is_finite() {
            return Err(ChromIoError::NonFiniteData {
                field: format!("{stream_name}.y"),
                index: i,
            });
        }
        x.push(xv);
        y.push(yv);
    }

    let kind = match kind_tag {
        1 => ChannelKind::UvAbsorbance { wavelength_nm: wl },
        2 => ChannelKind::ConductivityMsCm,
        3 => ChannelKind::PercentBufferB,
        4 => ChannelKind::PressureMpa,
        5 => ChannelKind::FlowRateMlMin,
        6 => ChannelKind::Ph,
        _ => ChannelKind::UvAbsorbance { wavelength_nm: 280.0 },
    };

    let clean_name = stream_name
        .strip_prefix("Curve_")
        .unwrap_or(stream_name)
        .to_string();

    Ok(ChromChannel {
        id: clean_name.to_ascii_lowercase(),
        name: clean_name,
        kind,
        x_unit: AxisUnit::Minutes,
        y_unit,
        x,
        y,
        pda: None,
    })
}

fn sector_slice(
    bytes: &[u8],
    sector_size: usize,
    sid: u32,
) -> Result<&[u8], ChromIoError> {
    let start = (sid as usize + 1)
        .checked_mul(sector_size)
        .ok_or_else(|| ChromIoError::CfbBoundsError("sector offset overflow".into()))?;
    let end = start
        .checked_add(sector_size)
        .ok_or_else(|| ChromIoError::CfbBoundsError("sector end overflow".into()))?;
    bytes.get(start..end).ok_or_else(|| {
        ChromIoError::CfbBoundsError(format!("sector {sid} extends beyond end of CFB file"))
    })
}

fn read_fat_chain(
    bytes: &[u8],
    sector_size: usize,
    fat: &[u32],
    start_sector: u32,
    max_bytes: usize,
    total_file_sectors: usize,
) -> Result<Vec<u8>, ChromIoError> {
    let mut out = Vec::new();
    let mut visited = HashSet::new();
    let mut cur = start_sector;

    while cur != ENDOFCHAIN && cur != FREESECT {
        if cur == FATSECT || cur == DIFSECT || (cur as usize) >= total_file_sectors {
            return Err(ChromIoError::CfbBoundsError(format!(
                "FAT chain references invalid sector {cur}"
            )));
        }
        if !visited.insert(cur) {
            return Err(ChromIoError::CfbCycleDetected { sector: cur });
        }
        if out.len() + sector_size > max_bytes {
            return Err(ChromIoError::DecompressionBomb(format!(
                "CFB FAT chain exceeded max_uncompressed_bytes {max_bytes}"
            )));
        }
        let sec = sector_slice(bytes, sector_size, cur)?;
        out.extend_from_slice(sec);
        cur = *fat.get(cur as usize).ok_or_else(|| {
            ChromIoError::CfbBoundsError(format!("FAT index {cur} out of bounds"))
        })?;
    }

    Ok(out)
}

fn read_minifat_chain(
    mini_stream: &[u8],
    mini_sector_size: usize,
    minifat: &[u32],
    start_sector: u32,
    stream_size: usize,
) -> Result<Vec<u8>, ChromIoError> {
    if stream_size > mini_stream.len() {
        return Err(ChromIoError::TruncatedInput(format!(
            "MiniFAT stream size {stream_size} exceeds mini-stream length {}",
            mini_stream.len()
        )));
    }
    let mut out = Vec::with_capacity(stream_size.min(mini_stream.len()));
    let mut visited = HashSet::new();
    let mut cur = start_sector;

    while cur != ENDOFCHAIN && cur != FREESECT && out.len() < stream_size {
        if !visited.insert(cur) {
            return Err(ChromIoError::CfbCycleDetected { sector: cur });
        }
        let start = (cur as usize)
            .checked_mul(mini_sector_size)
            .ok_or_else(|| ChromIoError::CfbBoundsError("mini-sector offset overflow".into()))?;
        let end = start + mini_sector_size;
        let slice = mini_stream.get(start..end).ok_or_else(|| {
            ChromIoError::CfbBoundsError(format!("mini-sector {cur} out of bounds"))
        })?;
        out.extend_from_slice(slice);
        cur = *minifat.get(cur as usize).ok_or_else(|| {
            ChromIoError::CfbBoundsError(format!("MiniFAT index {cur} out of bounds"))
        })?;
    }
    if out.len() < stream_size {
        return Err(ChromIoError::TruncatedInput(
            "MiniFAT stream shorter than declared length".into(),
        ));
    }
    out.truncate(stream_size);
    Ok(out)
}

fn read_u16_le(buf: &[u8], off: usize) -> Result<u16, ChromIoError> {
    let s = buf
        .get(off..off + 2)
        .ok_or_else(|| ChromIoError::TruncatedInput("unexpected EOF reading u16".into()))?;
    Ok(u16::from_le_bytes([s[0], s[1]]))
}

fn read_u32_le(buf: &[u8], off: usize) -> Result<u32, ChromIoError> {
    let s = buf
        .get(off..off + 4)
        .ok_or_else(|| ChromIoError::TruncatedInput("unexpected EOF reading u32".into()))?;
    Ok(u32::from_le_bytes([s[0], s[1], s[2], s[3]]))
}
