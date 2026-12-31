use std::collections::HashMap;
use std::io::{Read, Write};

use base64::Engine as _;
use base64::engine::general_purpose::STANDARD as BASE64;
use flate2::Compression;
use flate2::write::ZlibEncoder;
use ruzstd::decoding::StreamingDecoder;

use crate::error::ChromIoError;
use crate::limits::IoLimits;

/// PSI-MS accession for plain Zstandard compression (`MS:1003780`).
pub const ACC_ZSTD_PLAIN: &str = "MS:1003780";
/// PSI-MS accession for byte-shuffled Zstandard compression (`MS:1003781`).
pub const ACC_ZSTD_SHUFFLED: &str = "MS:1003781";
/// PSI-MS accession for dictionary-encoded Zstandard compression (`MS:1003782`).
pub const ACC_ZSTD_DICT: &str = "MS:1003782";
/// PSI-MS accession for MS-Numpress linear prediction followed by Zstandard (`MS:1003783`).
pub const ACC_ZSTD_NUMPRESS_LINEAR: &str = "MS:1003783";
/// PSI-MS accession for MS-Numpress positive integer compression followed by Zstandard (`MS:1003784`).
pub const ACC_ZSTD_NUMPRESS_PIC: &str = "MS:1003784";
/// PSI-MS accession for MS-Numpress short logged float followed by Zstandard (`MS:1003785`).
pub const ACC_ZSTD_NUMPRESS_SLOF: &str = "MS:1003785";

/// Fast-path check: returns `true` iff raw bytes contain the PSI-MS Zstandard prefix `MS:100378`.
#[inline]
pub fn contains_zstd_cv_param(bytes: &[u8]) -> bool {
    find_subslice(bytes, b"MS:100378").is_some()
}

/// Byte-unshuffle an array encoded with `MS:1003781` (byte-shuffled Zstandard).
///
/// Layout verified against ProteoWizard `testBinaryArraysWithZstd` (`pwiz_zstd_io.mzML`):
/// `shuffled` stores `elem_width` contiguous byte planes of length `n_elems = shuffled.len() / elem_width`,
/// such that `unshuffled[i * elem_width + b] = shuffled[b * n_elems + i]`.
pub fn unshuffle_bytes(shuffled: &[u8], elem_width: usize) -> Result<Vec<u8>, ChromIoError> {
    if elem_width == 0 {
        return Err(ChromIoError::InvalidXml(
            "MS:1003781 byte-unshuffle element width must be > 0".into(),
        ));
    }
    if !shuffled.len().is_multiple_of(elem_width) {
        return Err(ChromIoError::InvalidXml(format!(
            "MS:1003781 decompressed length {} is not divisible by element width {elem_width}",
            shuffled.len()
        )));
    }
    let n_elems = shuffled.len() / elem_width;
    let mut unshuffled = vec![0u8; shuffled.len()];
    for b in 0..elem_width {
        let plane = &shuffled[b * n_elems..(b + 1) * n_elems];
        for (i, &byte) in plane.iter().enumerate() {
            unshuffled[i * elem_width + b] = byte;
        }
    }
    Ok(unshuffled)
}

/// Byte-shuffle raw little-endian element bytes into `elem_width` byte planes
/// (`shuffled[b * n_elems + i] = raw[i * elem_width + b]`), matching PSI-MS `MS:1003781`.
pub fn shuffle_bytes(raw: &[u8], elem_width: usize) -> Result<Vec<u8>, ChromIoError> {
    if elem_width == 0 {
        return Err(ChromIoError::InvalidXml(
            "MS:1003781 byte-shuffle element width must be > 0".into(),
        ));
    }
    if !raw.len().is_multiple_of(elem_width) {
        return Err(ChromIoError::InvalidXml(format!(
            "MS:1003781 raw length {} is not divisible by element width {elem_width}",
            raw.len()
        )));
    }
    let n_elems = raw.len() / elem_width;
    let mut shuffled = vec![0u8; raw.len()];
    for b in 0..elem_width {
        let plane = &mut shuffled[b * n_elems..(b + 1) * n_elems];
        for (i, slot) in plane.iter_mut().enumerate() {
            *slot = raw[i * elem_width + b];
        }
    }
    Ok(shuffled)
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum ZstdCodecKind {
    Plain,
    ByteShuffled,
    Dictionary,
    NumpressLinear,
    NumpressPic,
    NumpressSlof,
}

/// Transcode Zstandard-compressed `<binaryDataArray>` elements in an `.mzML` document into
/// `osi-ms-core`-compatible zlib (`MS:1000574`) or plain MS-Numpress (`MS:1002312..1002314`)
/// encoding, stripping any outer `<indexedmzML>` wrapper so byte offsets are rebuilt cleanly.
///
/// Fast path: returns `Ok(None)` immediately with zero allocation if `bytes` does not contain
/// `b"MS:100378"`.
pub fn transcode_zstd_mzml_if_needed(
    bytes: &[u8],
    limits: &IoLimits,
) -> Result<Option<Vec<u8>>, ChromIoError> {
    if !contains_zstd_cv_param(bytes) {
        return Ok(None);
    }
    if bytes.len() > limits.max_file_bytes {
        return Err(ChromIoError::DecompressionBomb(format!(
            "mzML size {} exceeds max_file_bytes {}",
            bytes.len(),
            limits.max_file_bytes
        )));
    }

    let xml_full = std::str::from_utf8(bytes)
        .map_err(|e| ChromIoError::InvalidXml(format!("mzML is not valid UTF-8: {e}")))?;

    // Extract inner <mzML ...>...</mzML> (stripping outer <indexedmzML> wrapper if present)
    let xml_body = match strip_indexed_wrapper_str(xml_full) {
        Some(inner) => inner,
        None => xml_full,
    };

    // Parse optional <referenceableParamGroup id="..."> blocks so ref-based Zstd CVs work too.
    let param_groups = extract_referenceable_param_groups(xml_body);

    let mut out = String::with_capacity(xml_body.len().saturating_add(4096));
    if !xml_body.trim_start().starts_with("<?xml") {
        out.push_str("<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n");
    }

    let mut cumulative_compressed: usize = 0;
    let mut cumulative_decompressed: usize = 0;
    let mut transcoded_any = false;

    let mut cursor = 0usize;
    while let Some(rel_start) = xml_body[cursor..].find("<binaryDataArray") {
        let bda_start = cursor + rel_start;
        // Guard against `<binaryDataArrayList` matching `<binaryDataArray`
        let after_name = bda_start + "<binaryDataArray".len();
        if let Some(next_b) = xml_body.as_bytes().get(after_name)
            && !matches!(*next_b, b' ' | b'\t' | b'\r' | b'\n' | b'>' | b'/')
        {
            out.push_str(&xml_body[cursor..after_name]);
            cursor = after_name;
            continue;
        }

        let Some(open_gt_rel) = xml_body[bda_start..].find('>') else {
            return Err(ChromIoError::InvalidXml(
                "unterminated <binaryDataArray> opening tag in Zstd mzML".into(),
            ));
        };
        let open_gt = bda_start + open_gt_rel;
        if xml_body[bda_start..=open_gt].trim_end().ends_with("/>") {
            let bda_end = open_gt + 1;
            out.push_str(&xml_body[cursor..bda_end]);
            cursor = bda_end;
            continue;
        }

        let Some(rel_end) = xml_body[bda_start..].find("</binaryDataArray>") else {
            return Err(ChromIoError::InvalidXml(
                "unterminated <binaryDataArray> element in Zstd mzML".into(),
            ));
        };
        let bda_end = bda_start + rel_end + "</binaryDataArray>".len();

        out.push_str(&xml_body[cursor..bda_start]);
        let bda_block = &xml_body[bda_start..bda_end];

        if let Some(rewritten) = transcode_binary_data_array(
            bda_block,
            &param_groups,
            limits,
            &mut cumulative_compressed,
            &mut cumulative_decompressed,
        )? {
            out.push_str(&rewritten);
            transcoded_any = true;
        } else {
            out.push_str(bda_block);
        }

        cursor = bda_end;
    }

    out.push_str(&xml_body[cursor..]);

    if !transcoded_any {
        return Ok(None);
    }

    Ok(Some(out.into_bytes()))
}

fn transcode_binary_data_array(
    bda: &str,
    param_groups: &HashMap<String, String>,
    limits: &IoLimits,
    cumulative_compressed: &mut usize,
    cumulative_decompressed: &mut usize,
) -> Result<Option<String>, ChromIoError> {
    // Collect any referenced param group XML so we can inspect CVs from both inline & groups
    let mut expanded_refs = String::new();
    let mut rpos = 0usize;
    while let Some(rel) = bda[rpos..].find("<referenceableParamGroupRef") {
        let s = rpos + rel;
        let Some(rel_e) = bda[s..].find('>') else {
            break;
        };
        let tag = &bda[s..=s + rel_e];
        if let Some(ref_id) = extract_xml_attr(tag, "ref")
            && let Some(group_body) = param_groups.get(ref_id)
        {
            expanded_refs.push_str(group_body);
        }
        rpos = s + rel_e + 1;
    }

    let combined_check = if expanded_refs.is_empty() {
        None
    } else {
        Some(format!("{bda}\n{expanded_refs}"))
    };
    let inspect_str = combined_check.as_deref().unwrap_or(bda);

    let Some(codec) = detect_zstd_codec(inspect_str) else {
        return Ok(None);
    };

    if codec == ZstdCodecKind::Dictionary {
        return Err(ChromIoError::InvalidXml(
            "dictionary-encoded zstd MS:1003782 requires external dictionary".into(),
        ));
    }

    let elem_width = if codec == ZstdCodecKind::ByteShuffled {
        Some(detect_element_width(inspect_str)?)
    } else {
        None
    };

    // Locate `<binary>...</binary>` (searching after `<binaryDataArray ...>` opening tag)
    let Some(open_gt) = bda.find('>') else {
        return Err(ChromIoError::InvalidXml(
            "malformed <binaryDataArray> opening tag".into(),
        ));
    };
    let Some(bin_open_rel) = find_binary_open_tag(bda, open_gt + 1) else {
        return Err(ChromIoError::InvalidXml(
            "Zstd <binaryDataArray> missing <binary> element".into(),
        ));
    };
    let Some(bin_gt_rel) = bda[bin_open_rel..].find('>') else {
        return Err(ChromIoError::InvalidXml(
            "malformed <binary> opening tag in Zstd mzML".into(),
        ));
    };
    let bin_open_tag = &bda[bin_open_rel..=bin_open_rel + bin_gt_rel];
    // Handle self-closing empty `<binary/>`
    let (content_start, content_end, b64_clean) = if bin_open_tag.ends_with("/>") {
        (
            bin_open_rel + bin_gt_rel + 1,
            bin_open_rel + bin_gt_rel + 1,
            String::new(),
        )
    } else {
        let c_start = bin_open_rel + bin_gt_rel + 1;
        let Some(c_end_rel) = bda[c_start..].find("</binary>") else {
            return Err(ChromIoError::InvalidXml(
                "unterminated <binary> element in Zstd mzML".into(),
            ));
        };
        let raw_b64 = &bda[c_start..c_start + c_end_rel];
        let clean: String = raw_b64
            .bytes()
            .filter(|b| !b.is_ascii_whitespace())
            .map(char::from)
            .collect();
        (c_start, c_start + c_end_rel, clean)
    };

    // Bound base64 size BEFORE decoding
    let est_decoded_len = (b64_clean.len() / 4).saturating_mul(3);
    if est_decoded_len > limits.max_file_bytes || est_decoded_len > limits.max_uncompressed_bytes {
        return Err(ChromIoError::DecompressionBomb(format!(
            "Zstd <binary> base64 decoded estimate {est_decoded_len} exceeds safety limits"
        )));
    }

    let compressed = if b64_clean.is_empty() {
        Vec::new()
    } else {
        BASE64.decode(&b64_clean).map_err(|e| {
            ChromIoError::InvalidXml(format!("invalid base64 in Zstd <binaryDataArray>: {e}"))
        })?
    };

    let decompressed = if compressed.is_empty() {
        Vec::new()
    } else {
        decompress_zstd_bounded(
            &compressed,
            limits,
            cumulative_compressed,
            cumulative_decompressed,
        )?
    };

    // Apply codec-specific transform and choose replacement PSI-MS CV param
    let (new_payload, replacement_cv) = match codec {
        ZstdCodecKind::Plain => {
            let zlib_bytes = zlib_compress(&decompressed)?;
            (
                zlib_bytes,
                r#"<cvParam cvRef="MS" accession="MS:1000574" name="zlib compression"/>"#,
            )
        }
        ZstdCodecKind::ByteShuffled => {
            let width = elem_width.unwrap_or(8);
            // Validate width divisibility before allocating unshuffled output buffer
            if !decompressed.len().is_multiple_of(width) {
                return Err(ChromIoError::InvalidXml(format!(
                    "MS:1003781 decompressed length {} is not divisible by element width {width}",
                    decompressed.len()
                )));
            }
            let unshuffled = unshuffle_bytes(&decompressed, width)?;
            let zlib_bytes = zlib_compress(&unshuffled)?;
            (
                zlib_bytes,
                r#"<cvParam cvRef="MS" accession="MS:1000574" name="zlib compression"/>"#,
            )
        }
        ZstdCodecKind::NumpressLinear => (
            decompressed,
            r#"<cvParam cvRef="MS" accession="MS:1002312" name="MS-Numpress linear prediction compression"/>"#,
        ),
        ZstdCodecKind::NumpressPic => (
            decompressed,
            r#"<cvParam cvRef="MS" accession="MS:1002313" name="MS-Numpress positive integer compression"/>"#,
        ),
        ZstdCodecKind::NumpressSlof => (
            decompressed,
            r#"<cvParam cvRef="MS" accession="MS:1002314" name="MS-Numpress short logged float compression"/>"#,
        ),
        ZstdCodecKind::Dictionary => unreachable!(),
    };

    let new_b64 = BASE64.encode(&new_payload);

    // Rebuild `<binaryDataArray ...> ... <binary>{new_b64}</binary></binaryDataArray>`
    let open_tag = update_encoded_length_attr(&bda[..=open_gt], new_b64.len());

    // Rewrite inner header (between opening tag and `<binary`)
    let header_slice = &bda[open_gt + 1..bin_open_rel];
    let mut header_rewritten = if expanded_refs.is_empty() {
        strip_zstd_cv_params(header_slice)
    } else {
        // Inline referenced param group params and strip refs + zstd cvParams so downstream
        // does not see the original zstd accession through a shared param group.
        let stripped_refs = strip_param_group_refs(header_slice);
        let merged = format!("{expanded_refs}\n{stripped_refs}");
        strip_zstd_cv_params(&merged)
    };
    header_rewritten.push_str(replacement_cv);
    header_rewritten.push('\n');

    let mut rebuilt = String::with_capacity(open_tag.len() + header_rewritten.len() + new_b64.len() + 48);
    rebuilt.push_str(&open_tag);
    rebuilt.push_str(&header_rewritten);
    if bin_open_tag.ends_with("/>") {
        rebuilt.push_str("<binary>");
        rebuilt.push_str(&new_b64);
        rebuilt.push_str("</binary>");
        rebuilt.push_str(&bda[content_end..]);
    } else {
        rebuilt.push_str(&bda[bin_open_rel..content_start]);
        rebuilt.push_str(&new_b64);
        rebuilt.push_str(&bda[content_end..]);
    }

    Ok(Some(rebuilt))
}

fn decompress_zstd_bounded(
    compressed: &[u8],
    limits: &IoLimits,
    cumulative_compressed: &mut usize,
    cumulative_decompressed: &mut usize,
) -> Result<Vec<u8>, ChromIoError> {
    let remaining_budget = limits
        .max_uncompressed_bytes
        .saturating_sub(*cumulative_decompressed);
    if remaining_budget == 0 {
        return Err(ChromIoError::DecompressionBomb(format!(
            "mzML Zstd cumulative decompressed bytes exceeded limit {}",
            limits.max_uncompressed_bytes
        )));
    }

    let mut out = Vec::new();
    let mut src: &[u8] = compressed;
    loop {
        let rem = remaining_budget.saturating_sub(out.len());
        let mut dec = StreamingDecoder::new(&mut src).map_err(|e| {
            ChromIoError::InvalidXml(format!("failed to initialize Zstd decoder: {e}"))
        })?;
        let mut limited = (&mut dec).take((rem as u64).saturating_add(1));
        limited.read_to_end(&mut out).map_err(|e| {
            ChromIoError::InvalidXml(format!("failed to decompress Zstd binaryDataArray: {e}"))
        })?;
        if out.len() > remaining_budget {
            return Err(ChromIoError::DecompressionBomb(format!(
                "mzML Zstd binaryDataArray exceeded max_uncompressed_bytes limit {}",
                limits.max_uncompressed_bytes
            )));
        }
        // Continue decoding if another standard Zstandard frame follows in the same stream.
        if src.len() >= 4 && src[..4] == [0x28, 0xB5, 0x2F, 0xFD] {
            continue;
        }
        break;
    }

    let comp_len = compressed.len();
    if comp_len > 0 && out.len() > 64 * 1024 {
        let ratio = out.len() as f64 / comp_len as f64;
        if ratio > limits.max_compression_ratio {
            return Err(ChromIoError::DecompressionBomb(format!(
                "mzML Zstd binaryDataArray ratio {ratio:.1}x exceeds limit {:.1}x",
                limits.max_compression_ratio
            )));
        }
    }

    *cumulative_compressed = cumulative_compressed.saturating_add(comp_len);
    *cumulative_decompressed = cumulative_decompressed.saturating_add(out.len());

    if *cumulative_compressed > 0 && *cumulative_decompressed > 64 * 1024 {
        let cum_ratio = *cumulative_decompressed as f64 / *cumulative_compressed as f64;
        if cum_ratio > limits.max_compression_ratio {
            return Err(ChromIoError::DecompressionBomb(format!(
                "mzML Zstd cumulative compression ratio {cum_ratio:.1}x exceeds limit {:.1}x",
                limits.max_compression_ratio
            )));
        }
    }

    Ok(out)
}

fn zlib_compress(raw: &[u8]) -> Result<Vec<u8>, ChromIoError> {
    let mut enc = ZlibEncoder::new(Vec::new(), Compression::fast());
    enc.write_all(raw).map_err(ChromIoError::Io)?;
    enc.finish().map_err(ChromIoError::Io)
}

fn detect_zstd_codec(xml_fragment: &str) -> Option<ZstdCodecKind> {
    if xml_fragment.contains(ACC_ZSTD_DICT) {
        Some(ZstdCodecKind::Dictionary)
    } else if xml_fragment.contains(ACC_ZSTD_SHUFFLED) {
        Some(ZstdCodecKind::ByteShuffled)
    } else if xml_fragment.contains(ACC_ZSTD_NUMPRESS_LINEAR) {
        Some(ZstdCodecKind::NumpressLinear)
    } else if xml_fragment.contains(ACC_ZSTD_NUMPRESS_PIC) {
        Some(ZstdCodecKind::NumpressPic)
    } else if xml_fragment.contains(ACC_ZSTD_NUMPRESS_SLOF) {
        Some(ZstdCodecKind::NumpressSlof)
    } else if xml_fragment.contains(ACC_ZSTD_PLAIN) {
        Some(ZstdCodecKind::Plain)
    } else {
        None
    }
}

fn detect_element_width(xml_fragment: &str) -> Result<usize, ChromIoError> {
    if xml_fragment.contains("MS:1000523") || xml_fragment.contains("MS:1000522") {
        Ok(8)
    } else if xml_fragment.contains("MS:1000521") || xml_fragment.contains("MS:1000519") {
        Ok(4)
    } else {
        Err(ChromIoError::InvalidXml(
            "MS:1003781 byte-shuffled zstd array missing numeric width cvParam (MS:1000523/MS:1000522/MS:1000521/MS:1000519)".into(),
        ))
    }
}

fn strip_indexed_wrapper_str(xml: &str) -> Option<&str> {
    let start = xml.find("<mzML")?;
    let end_tag = "</mzML>";
    let rel_end = xml[start..].find(end_tag)?;
    let end = start + rel_end + end_tag.len();
    if start == 0 && end == xml.len() {
        return None;
    }
    Some(&xml[start..end])
}

fn extract_referenceable_param_groups(xml: &str) -> HashMap<String, String> {
    let mut groups = HashMap::new();
    let needle = "<referenceableParamGroup";
    let mut pos = 0usize;
    while let Some(rel) = xml[pos..].find(needle) {
        let s = pos + rel;
        let after = s + needle.len();
        if let Some(&next_b) = xml.as_bytes().get(after)
            && !matches!(next_b, b' ' | b'\t' | b'\r' | b'\n')
        {
            pos = after;
            continue;
        }
        let Some(open_end_rel) = xml[s..].find('>') else {
            break;
        };
        let open_tag = &xml[s..=s + open_end_rel];
        if open_tag.trim_end().ends_with("/>") {
            pos = s + open_end_rel + 1;
            continue;
        }
        let body_start = s + open_end_rel + 1;
        let Some(close_rel) = xml[body_start..].find("</referenceableParamGroup>") else {
            break;
        };
        if let Some(id) = extract_xml_attr(open_tag, "id") {
            groups.insert(
                id.to_string(),
                xml[body_start..body_start + close_rel].to_string(),
            );
        }
        pos = body_start + close_rel + "</referenceableParamGroup>".len();
    }
    groups
}

fn strip_zstd_cv_params(fragment: &str) -> String {
    let mut out = String::with_capacity(fragment.len());
    let mut pos = 0usize;
    while let Some(rel) = fragment[pos..].find("<cvParam") {
        let tag_start = pos + rel;
        let Some(gt_rel) = fragment[tag_start..].find('>') else {
            out.push_str(&fragment[pos..]);
            return out;
        };
        let mut tag_end = tag_start + gt_rel + 1;
        let open_tag = &fragment[tag_start..tag_end];
        if !open_tag.ends_with("/>")
            && let Some(close_rel) = fragment[tag_end..].find("</cvParam>")
        {
            tag_end += close_rel + "</cvParam>".len();
        }
        let full_tag = &fragment[tag_start..tag_end];
        out.push_str(&fragment[pos..tag_start]);
        if !full_tag.contains("MS:100378") {
            out.push_str(full_tag);
        }
        pos = tag_end;
    }
    out.push_str(&fragment[pos..]);
    out
}

fn strip_param_group_refs(fragment: &str) -> String {
    let mut out = String::with_capacity(fragment.len());
    let mut pos = 0usize;
    while let Some(rel) = fragment[pos..].find("<referenceableParamGroupRef") {
        let tag_start = pos + rel;
        let Some(gt_rel) = fragment[tag_start..].find('>') else {
            out.push_str(&fragment[pos..]);
            return out;
        };
        let mut tag_end = tag_start + gt_rel + 1;
        let open_tag = &fragment[tag_start..tag_end];
        if !open_tag.ends_with("/>")
            && let Some(close_rel) = fragment[tag_end..].find("</referenceableParamGroupRef>")
        {
            tag_end += close_rel + "</referenceableParamGroupRef>".len();
        }
        out.push_str(&fragment[pos..tag_start]);
        pos = tag_end;
    }
    out.push_str(&fragment[pos..]);
    out
}

fn update_encoded_length_attr(open_tag: &str, new_len: usize) -> String {
    for (pat, quote) in [(r#"encodedLength=""#, '"'), ("encodedLength='", '\'')] {
        if let Some(pos) = open_tag.find(pat) {
            let val_start = pos + pat.len();
            if let Some(val_end_rel) = open_tag[val_start..].find(quote) {
                let mut s = String::with_capacity(open_tag.len() + 16);
                s.push_str(&open_tag[..val_start]);
                s.push_str(&new_len.to_string());
                s.push_str(&open_tag[val_start + val_end_rel..]);
                return s;
            }
        }
    }
    // Insert attribute before `>`
    if let Some(gt) = open_tag.rfind('>') {
        let mut s = String::with_capacity(open_tag.len() + 32);
        s.push_str(&open_tag[..gt]);
        s.push_str(&format!(r#" encodedLength="{new_len}""#));
        s.push_str(&open_tag[gt..]);
        return s;
    }
    open_tag.to_string()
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

fn find_binary_open_tag(bda: &str, start_from: usize) -> Option<usize> {
    let mut pos = start_from;
    while let Some(rel) = bda[pos..].find("<binary") {
        let abs = pos + rel;
        let after = abs + "<binary".len();
        if let Some(&b) = bda.as_bytes().get(after)
            && matches!(b, b'>' | b'/' | b' ' | b'\t' | b'\r' | b'\n')
        {
            return Some(abs);
        }
        pos = after;
    }
    None
}

fn find_subslice(haystack: &[u8], needle: &[u8]) -> Option<usize> {
    if needle.is_empty() || needle.len() > haystack.len() {
        return None;
    }
    haystack.windows(needle.len()).position(|w| w == needle)
}
