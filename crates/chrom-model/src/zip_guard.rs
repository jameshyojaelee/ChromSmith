use std::collections::BTreeMap;
use std::io::{Read, Write};

use flate2::Compression;
use flate2::read::DeflateDecoder;
use flate2::write::DeflateEncoder;

use crate::error::ChromModelError;

const LFH_SIG: u32 = 0x0403_4b50;
const CDH_SIG: u32 = 0x0201_4b50;
const EOCD_SIG: u32 = 0x0605_4b50;
const ZIP64_EOCD_SIG: u32 = 0x0606_4b50;
const ZIP64_EOCD_LOCATOR_SIG: u32 = 0x0706_4b50;

/// Strict safety caps applied to every ZIP archive read across ChromSmith.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ZipGuardLimits {
    pub max_compressed_bytes: usize,
    pub max_uncompressed_bytes: usize,
    pub max_entries: usize,
    pub max_compression_ratio: f64,
}

impl Default for ZipGuardLimits {
    fn default() -> Self {
        Self {
            max_compressed_bytes: 64 * 1024 * 1024,
            max_uncompressed_bytes: 256 * 1024 * 1024,
            max_entries: 1024,
            max_compression_ratio: 100.0,
        }
    }
}

/// Entry descriptor for creating clean-room deterministic ZIP archives.
#[derive(Debug, Clone)]
pub struct ZipEntryInput {
    pub name: String,
    pub data: Vec<u8>,
    pub compress: bool,
}

/// Validate a ZIP entry path against directory traversal and absolute path attacks.
pub fn validate_zip_path(name: &str) -> Result<(), ChromModelError> {
    if name.is_empty()
        || name.starts_with('/')
        || name.starts_with('\\')
        || name.contains('\0')
        || name.contains(':')
    {
        return Err(ChromModelError::ZipPathTraversal(name.to_string()));
    }
    for segment in name.split(['/', '\\']) {
        if segment == ".." {
            return Err(ChromModelError::ZipPathTraversal(name.to_string()));
        }
    }
    Ok(())
}

/// Clean-room pure-Rust ZIP reader with central-directory verification, CRC32 check,
/// path-traversal blocking, and streaming decompression-bomb enforcement.
pub fn read_zip_guarded(
    bytes: &[u8],
    limits: &ZipGuardLimits,
) -> Result<BTreeMap<String, Vec<u8>>, ChromModelError> {
    if bytes.len() > limits.max_compressed_bytes {
        return Err(ChromModelError::ZipSafetyLimit(format!(
            "archive size {} exceeds max_compressed_bytes {}",
            bytes.len(),
            limits.max_compressed_bytes
        )));
    }
    if bytes.len() < 22 {
        return Err(ChromModelError::ArchiveFormat(
            "ZIP archive truncated (< 22 bytes)".into(),
        ));
    }

    // Locate End of Central Directory (EOCD) scanning backward within last 65557 bytes.
    // Accept exact EOF match first; fall back to trailing NUL-padded block-aligned ZIPs
    // (used by real FPLC instrument curve containers) while verifying CD bounds.
    let search_start = bytes.len().saturating_sub(65_557);
    let mut eocd_pos = None;
    for pos in (search_start..=bytes.len() - 22).rev() {
        if read_u32_le(bytes, pos)? == EOCD_SIG {
            let comment_len = read_u16_le(bytes, pos + 20)? as usize;
            if let Some(after) = pos.checked_add(22).and_then(|v| v.checked_add(comment_len))
                && after == bytes.len()
            {
                eocd_pos = Some(pos);
                break;
            }
        }
    }
    if eocd_pos.is_none() {
        for pos in (search_start..=bytes.len() - 22).rev() {
            if read_u32_le(bytes, pos)? == EOCD_SIG {
                let comment_len = read_u16_le(bytes, pos + 20)? as usize;
                let cd_size = read_u32_le(bytes, pos + 12)? as usize;
                let cd_offset = read_u32_le(bytes, pos + 16)? as usize;
                if let Some(after) = pos.checked_add(22).and_then(|v| v.checked_add(comment_len))
                    && after <= bytes.len()
                    && cd_offset.checked_add(cd_size).is_some_and(|end| end <= pos)
                    && bytes[after..].iter().all(|&b| b == 0)
                {
                    eocd_pos = Some(pos);
                    break;
                }
            }
        }
    }
    let eocd_pos = eocd_pos.ok_or_else(|| {
        ChromModelError::ArchiveFormat("ZIP End-of-Central-Directory record not found".into())
    })?;

    let raw_entry_count = read_u16_le(bytes, eocd_pos + 10)?;
    let raw_cd_size = read_u32_le(bytes, eocd_pos + 12)?;
    let raw_cd_offset = read_u32_le(bytes, eocd_pos + 16)?;

    let mut entry_count_u64 = raw_entry_count as u64;
    let mut cd_size_u64 = raw_cd_size as u64;
    let mut cd_offset_u64 = raw_cd_offset as u64;

    let needs_zip64_eocd = raw_entry_count == u16::MAX
        || raw_cd_size == u32::MAX
        || raw_cd_offset == u32::MAX;

    if eocd_pos >= 20 && read_u32_le(bytes, eocd_pos - 20)? == ZIP64_EOCD_LOCATOR_SIG {
        let loc_pos = eocd_pos - 20;
        let eocd64_off_u64 = read_u64_le(bytes, loc_pos + 8)?;
        let eocd64_off = usize::try_from(eocd64_off_u64).map_err(|_| {
            ChromModelError::ArchiveFormat("ZIP64 EOCD offset exceeds usize".into())
        })?;
        let eocd64_min_end = eocd64_off
            .checked_add(56)
            .ok_or_else(|| ChromModelError::ArchiveFormat("ZIP64 EOCD offset overflow".into()))?;
        if eocd64_min_end > loc_pos {
            return Err(ChromModelError::ArchiveFormat(
                "ZIP64 EOCD record out of bounds".into(),
            ));
        }
        if read_u32_le(bytes, eocd64_off)? != ZIP64_EOCD_SIG {
            return Err(ChromModelError::ArchiveFormat(
                "invalid ZIP64 EOCD record signature".into(),
            ));
        }
        let z64_entries = read_u64_le(bytes, eocd64_off + 32)?;
        let z64_cd_size = read_u64_le(bytes, eocd64_off + 40)?;
        let z64_cd_offset = read_u64_le(bytes, eocd64_off + 48)?;
        if raw_entry_count == u16::MAX {
            entry_count_u64 = z64_entries;
        }
        if raw_cd_size == u32::MAX {
            cd_size_u64 = z64_cd_size;
        }
        if raw_cd_offset == u32::MAX {
            cd_offset_u64 = z64_cd_offset;
        }
    } else if needs_zip64_eocd {
        return Err(ChromModelError::ArchiveFormat(
            "ZIP64 EOCD sentinel present without ZIP64 EOCD locator".into(),
        ));
    }

    let entry_count = usize::try_from(entry_count_u64).map_err(|_| {
        ChromModelError::ZipSafetyLimit("ZIP64 entry count exceeds usize".into())
    })?;
    let cd_size = usize::try_from(cd_size_u64).map_err(|_| {
        ChromModelError::ArchiveFormat("ZIP64 central directory size exceeds usize".into())
    })?;
    let cd_offset = usize::try_from(cd_offset_u64).map_err(|_| {
        ChromModelError::ArchiveFormat("ZIP64 central directory offset exceeds usize".into())
    })?;

    if entry_count > limits.max_entries {
        return Err(ChromModelError::ZipSafetyLimit(format!(
            "entry count {entry_count} exceeds max_entries {}",
            limits.max_entries
        )));
    }
    let cd_end = cd_offset
        .checked_add(cd_size)
        .ok_or_else(|| ChromModelError::ArchiveFormat("central directory offset overflow".into()))?;
    if cd_end > bytes.len() {
        return Err(ChromModelError::ArchiveFormat(
            "central directory extends past end of file".into(),
        ));
    }

    let mut result = BTreeMap::new();
    let mut total_uncompressed: usize = 0;
    let mut cursor = cd_offset;

    for _ in 0..entry_count {
        let name_start = cursor
            .checked_add(46)
            .ok_or_else(|| ChromModelError::ArchiveFormat("central directory offset overflow".into()))?;
        if name_start > cd_end {
            return Err(ChromModelError::ArchiveFormat(
                "truncated central directory header".into(),
            ));
        }
        if read_u32_le(bytes, cursor)? != CDH_SIG {
            return Err(ChromModelError::ArchiveFormat(
                "invalid central directory header signature".into(),
            ));
        }

        let method = read_u16_le(bytes, cursor + 10)?;
        let expected_crc = read_u32_le(bytes, cursor + 16)?;
        let raw_comp_size = read_u32_le(bytes, cursor + 20)?;
        let raw_uncomp_size = read_u32_le(bytes, cursor + 24)?;
        let name_len = read_u16_le(bytes, cursor + 28)? as usize;
        let extra_len = read_u16_le(bytes, cursor + 30)? as usize;
        let comment_len = read_u16_le(bytes, cursor + 32)? as usize;
        let raw_lfh_offset = read_u32_le(bytes, cursor + 42)?;

        let name_end = name_start
            .checked_add(name_len)
            .ok_or_else(|| ChromModelError::ArchiveFormat("entry name length overflow".into()))?;
        let extra_end = name_end
            .checked_add(extra_len)
            .ok_or_else(|| ChromModelError::ArchiveFormat("entry extra length overflow".into()))?;
        let next_cursor = extra_end
            .checked_add(comment_len)
            .ok_or_else(|| ChromModelError::ArchiveFormat("entry comment length overflow".into()))?;
        if next_cursor > cd_end {
            return Err(ChromModelError::ArchiveFormat(
                "central directory entry exceeds directory bounds".into(),
            ));
        }

        let raw_name = std::str::from_utf8(&bytes[name_start..name_end])
            .map_err(|_| ChromModelError::ArchiveFormat("non-UTF8 ZIP entry name".into()))?;
        validate_zip_path(raw_name)?;
        let name = raw_name.replace('\\', "/");
        validate_zip_path(&name)?;

        // Parse optional ZIP64 extended information extra field (header ID 0x0001)
        let mut comp_size_u64 = raw_comp_size as u64;
        let mut uncomp_size_u64 = raw_uncomp_size as u64;
        let mut lfh_offset_u64 = raw_lfh_offset as u64;
        if raw_uncomp_size == u32::MAX || raw_comp_size == u32::MAX || raw_lfh_offset == u32::MAX {
            parse_zip64_extra(
                &bytes[name_end..extra_end],
                raw_uncomp_size == u32::MAX,
                raw_comp_size == u32::MAX,
                raw_lfh_offset == u32::MAX,
                &mut uncomp_size_u64,
                &mut comp_size_u64,
                &mut lfh_offset_u64,
            )?;
        }

        let comp_size = usize::try_from(comp_size_u64)
            .map_err(|_| ChromModelError::ZipSafetyLimit("ZIP64 compressed size exceeds usize".into()))?;
        let declared_uncomp_size = usize::try_from(uncomp_size_u64)
            .map_err(|_| ChromModelError::ZipSafetyLimit("ZIP64 uncompressed size exceeds usize".into()))?;
        let lfh_offset = usize::try_from(lfh_offset_u64)
            .map_err(|_| ChromModelError::ArchiveFormat("ZIP64 local header offset exceeds usize".into()))?;

        cursor = next_cursor;

        // Skip directory placeholders
        if name.ends_with('/') {
            continue;
        }
        if result.contains_key(&name) {
            return Err(ChromModelError::ArchiveFormat(format!(
                "duplicate ZIP entry '{name}' rejected"
            )));
        }

        // Pre-check declared uncompressed size & ratio against bomb limits
        if declared_uncomp_size > limits.max_uncompressed_bytes {
            return Err(ChromModelError::ZipSafetyLimit(format!(
                "entry '{name}' declared uncompressed size {declared_uncomp_size} exceeds limit {}",
                limits.max_uncompressed_bytes
            )));
        }
        if comp_size > 0 && declared_uncomp_size > 64 * 1024 {
            let ratio = declared_uncomp_size as f64 / comp_size as f64;
            if ratio > limits.max_compression_ratio {
                return Err(ChromModelError::ZipSafetyLimit(format!(
                    "entry '{name}' declared compression ratio {ratio:.1}x exceeds limit {:.1}x",
                    limits.max_compression_ratio
                )));
            }
        }

        // Parse Local File Header
        let lfh_hdr_end = lfh_offset
            .checked_add(30)
            .ok_or_else(|| ChromModelError::ArchiveFormat("local header offset overflow".into()))?;
        if lfh_hdr_end > bytes.len() {
            return Err(ChromModelError::ArchiveFormat(
                "truncated local file header".into(),
            ));
        }
        if read_u32_le(bytes, lfh_offset)? != LFH_SIG {
            return Err(ChromModelError::ArchiveFormat(
                "invalid local file header signature".into(),
            ));
        }
        let lfh_name_len = read_u16_le(bytes, lfh_offset + 26)? as usize;
        let lfh_extra_len = read_u16_le(bytes, lfh_offset + 28)? as usize;
        let data_start = lfh_offset
            .checked_add(30)
            .and_then(|v| v.checked_add(lfh_name_len))
            .and_then(|v| v.checked_add(lfh_extra_len))
            .ok_or_else(|| ChromModelError::ArchiveFormat("local header offset overflow".into()))?;
        let data_end = data_start
            .checked_add(comp_size)
            .ok_or_else(|| ChromModelError::ArchiveFormat("compressed data overflow".into()))?;
        if data_end > bytes.len() {
            return Err(ChromModelError::ArchiveFormat(format!(
                "entry '{name}' compressed payload truncated"
            )));
        }
        let comp_slice = &bytes[data_start..data_end];

        let remaining_budget = limits.max_uncompressed_bytes.saturating_sub(total_uncompressed);

        let extracted = match method {
            0 => {
                if comp_slice.len() > remaining_budget {
                    return Err(ChromModelError::ZipSafetyLimit(format!(
                        "total uncompressed size exceeds limit {}",
                        limits.max_uncompressed_bytes
                    )));
                }
                comp_slice.to_vec()
            }
            8 => {
                // Stream-inflate with hard byte cap (+1 sentinel byte to detect bomb overflow!)
                let mut decoder = DeflateDecoder::new(comp_slice);
                let mut limited = decoder
                    .by_ref()
                    .take((remaining_budget as u64).saturating_add(1));
                let mut out = Vec::new();
                limited.read_to_end(&mut out).map_err(|e| {
                    ChromModelError::ArchiveFormat(format!("deflate error in '{name}': {e}"))
                })?;
                if out.len() > remaining_budget {
                    return Err(ChromModelError::ZipSafetyLimit(format!(
                        "decompression bomb detected in '{name}': exceeded max_uncompressed_bytes {}",
                        limits.max_uncompressed_bytes
                    )));
                }
                if comp_size > 0 && out.len() > 64 * 1024 {
                    let actual_ratio = out.len() as f64 / comp_size as f64;
                    if actual_ratio > limits.max_compression_ratio {
                        return Err(ChromModelError::ZipSafetyLimit(format!(
                            "decompression bomb detected in '{name}': ratio {actual_ratio:.1}x exceeds {:.1}x",
                            limits.max_compression_ratio
                        )));
                    }
                }
                out
            }
            other => {
                return Err(ChromModelError::ArchiveFormat(format!(
                    "unsupported ZIP compression method {other} in '{name}'"
                )));
            }
        };

        let actual_crc = crc32fast::hash(&extracted);
        if actual_crc != expected_crc {
            return Err(ChromModelError::IntegrityError(format!(
                "CRC32 mismatch for '{name}': expected {expected_crc:#010x}, got {actual_crc:#010x}"
            )));
        }

        total_uncompressed = total_uncompressed.saturating_add(extracted.len());
        result.insert(name, extracted);
    }

    Ok(result)
}

/// Write deterministic ZIP bytes from a list of entries (STORE or DEFLATE).
pub fn write_zip_entries(entries: &[ZipEntryInput]) -> Result<Vec<u8>, ChromModelError> {
    let mut out = Vec::new();
    let mut central_dir = Vec::new();

    for entry in entries {
        validate_zip_path(&entry.name)?;
        let crc = crc32fast::hash(&entry.data);
        let uncomp_len = u32::try_from(entry.data.len())
            .map_err(|_| ChromModelError::ArchiveFormat("entry exceeds 4 GiB ZIP32 limit".into()))?;

        let (method, payload): (u16, Vec<u8>) = if entry.compress {
            let mut enc = DeflateEncoder::new(Vec::new(), Compression::default());
            enc.write_all(&entry.data).map_err(|e| {
                ChromModelError::ArchiveFormat(format!("deflate write failed: {e}"))
            })?;
            let compressed = enc.finish().map_err(|e| {
                ChromModelError::ArchiveFormat(format!("deflate finish failed: {e}"))
            })?;
            (8, compressed)
        } else {
            (0, entry.data.clone())
        };

        let comp_len = u32::try_from(payload.len())
            .map_err(|_| ChromModelError::ArchiveFormat("compressed entry exceeds ZIP32 limit".into()))?;
        let name_bytes = entry.name.as_bytes();
        let name_len = u16::try_from(name_bytes.len())
            .map_err(|_| ChromModelError::ArchiveFormat("entry name too long".into()))?;
        let lfh_offset = u32::try_from(out.len())
            .map_err(|_| ChromModelError::ArchiveFormat("archive offset exceeds ZIP32 limit".into()))?;

        // Local File Header
        out.extend_from_slice(&LFH_SIG.to_le_bytes());
        out.extend_from_slice(&20u16.to_le_bytes()); // version needed
        out.extend_from_slice(&0u16.to_le_bytes()); // flags
        out.extend_from_slice(&method.to_le_bytes());
        out.extend_from_slice(&0u16.to_le_bytes()); // mod time
        out.extend_from_slice(&0u16.to_le_bytes()); // mod date
        out.extend_from_slice(&crc.to_le_bytes());
        out.extend_from_slice(&comp_len.to_le_bytes());
        out.extend_from_slice(&uncomp_len.to_le_bytes());
        out.extend_from_slice(&name_len.to_le_bytes());
        out.extend_from_slice(&0u16.to_le_bytes()); // extra len
        out.extend_from_slice(name_bytes);
        out.extend_from_slice(&payload);

        // Central Directory Header
        central_dir.extend_from_slice(&CDH_SIG.to_le_bytes());
        central_dir.extend_from_slice(&20u16.to_le_bytes()); // version made by
        central_dir.extend_from_slice(&20u16.to_le_bytes()); // version needed
        central_dir.extend_from_slice(&0u16.to_le_bytes()); // flags
        central_dir.extend_from_slice(&method.to_le_bytes());
        central_dir.extend_from_slice(&0u16.to_le_bytes()); // mod time
        central_dir.extend_from_slice(&0u16.to_le_bytes()); // mod date
        central_dir.extend_from_slice(&crc.to_le_bytes());
        central_dir.extend_from_slice(&comp_len.to_le_bytes());
        central_dir.extend_from_slice(&uncomp_len.to_le_bytes());
        central_dir.extend_from_slice(&name_len.to_le_bytes());
        central_dir.extend_from_slice(&0u16.to_le_bytes()); // extra len
        central_dir.extend_from_slice(&0u16.to_le_bytes()); // comment len
        central_dir.extend_from_slice(&0u16.to_le_bytes()); // disk start
        central_dir.extend_from_slice(&0u16.to_le_bytes()); // internal attrs
        central_dir.extend_from_slice(&0u32.to_le_bytes()); // external attrs
        central_dir.extend_from_slice(&lfh_offset.to_le_bytes());
        central_dir.extend_from_slice(name_bytes);
    }

    let cd_offset = u32::try_from(out.len())
        .map_err(|_| ChromModelError::ArchiveFormat("CD offset exceeds ZIP32 limit".into()))?;
    let cd_size = u32::try_from(central_dir.len())
        .map_err(|_| ChromModelError::ArchiveFormat("CD size exceeds ZIP32 limit".into()))?;
    let count = u16::try_from(entries.len())
        .map_err(|_| ChromModelError::ArchiveFormat("too many ZIP entries".into()))?;

    out.extend_from_slice(&central_dir);

    // End of Central Directory
    out.extend_from_slice(&EOCD_SIG.to_le_bytes());
    out.extend_from_slice(&0u16.to_le_bytes()); // disk number
    out.extend_from_slice(&0u16.to_le_bytes()); // cd start disk
    out.extend_from_slice(&count.to_le_bytes());
    out.extend_from_slice(&count.to_le_bytes());
    out.extend_from_slice(&cd_size.to_le_bytes());
    out.extend_from_slice(&cd_offset.to_le_bytes());
    out.extend_from_slice(&0u16.to_le_bytes()); // comment len

    Ok(out)
}

fn parse_zip64_extra(
    extra: &[u8],
    need_uncomp: bool,
    need_comp: bool,
    need_offset: bool,
    uncomp_out: &mut u64,
    comp_out: &mut u64,
    offset_out: &mut u64,
) -> Result<(), ChromModelError> {
    let mut pos = 0usize;
    while pos + 4 <= extra.len() {
        let header_id = read_u16_le(extra, pos)?;
        let data_size = read_u16_le(extra, pos + 2)? as usize;
        let data_start = pos + 4;
        let data_end = data_start
            .checked_add(data_size)
            .ok_or_else(|| ChromModelError::ArchiveFormat("ZIP64 extra field overflow".into()))?;
        if data_end > extra.len() {
            return Err(ChromModelError::ArchiveFormat(
                "truncated ZIP extra field".into(),
            ));
        }
        if header_id == 0x0001 {
            let field = &extra[data_start..data_end];
            let mut fpos = 0usize;
            if need_uncomp {
                *uncomp_out = read_u64_le(field, fpos)?;
                fpos += 8;
            }
            if need_comp {
                *comp_out = read_u64_le(field, fpos)?;
                fpos += 8;
            }
            if need_offset {
                *offset_out = read_u64_le(field, fpos)?;
            }
            return Ok(());
        }
        pos = data_end;
    }
    Err(ChromModelError::ArchiveFormat(
        "ZIP64 sentinel present without ZIP64 extra field (0x0001)".into(),
    ))
}

fn read_u16_le(buf: &[u8], off: usize) -> Result<u16, ChromModelError> {
    let slice = buf
        .get(off..off + 2)
        .ok_or_else(|| ChromModelError::ArchiveFormat("unexpected EOF reading u16".into()))?;
    Ok(u16::from_le_bytes([slice[0], slice[1]]))
}

fn read_u32_le(buf: &[u8], off: usize) -> Result<u32, ChromModelError> {
    let slice = buf
        .get(off..off + 4)
        .ok_or_else(|| ChromModelError::ArchiveFormat("unexpected EOF reading u32".into()))?;
    Ok(u32::from_le_bytes([slice[0], slice[1], slice[2], slice[3]]))
}

fn read_u64_le(buf: &[u8], off: usize) -> Result<u64, ChromModelError> {
    let slice = buf
        .get(off..off + 8)
        .ok_or_else(|| ChromModelError::ArchiveFormat("unexpected EOF reading u64".into()))?;
    Ok(u64::from_le_bytes(slice.try_into().unwrap()))
}
