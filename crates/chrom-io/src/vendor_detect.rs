use std::path::Path;

use crate::error::ChromIoError;

/// Recognized closed vendor chromatography / mass-spectrometry binary formats that
/// ChromSmith honestly refuses to decode natively (zero bundled vendor DLLs).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum VendorFormatKind {
    ClosedMsRaw,
    ClosedMsWiff,
    ClosedMsWiff2,
    ClosedMsDotD,
    ClosedVendorLcd,
    ClosedVendorQgd,
    ClosedVendorCh,
    ClosedVendorBaf,
    ClosedVendorTdf,
}

impl VendorFormatKind {
    /// Clean technical format descriptor.
    pub fn format_label(self) -> &'static str {
        match self {
            Self::ClosedMsRaw => "closed-vendor-raw (.raw)",
            Self::ClosedMsWiff => "closed-vendor-wiff (.wiff)",
            Self::ClosedMsWiff2 => "closed-vendor-wiff2 (.wiff2)",
            Self::ClosedMsDotD => "closed-vendor-directory (.d)",
            Self::ClosedVendorLcd => "closed-vendor-lcd (.lcd)",
            Self::ClosedVendorQgd => "closed-vendor-qgd (.qgd)",
            Self::ClosedVendorCh => "closed-vendor-ch (.ch)",
            Self::ClosedVendorBaf => "closed-vendor-baf (.baf)",
            Self::ClosedVendorTdf => "closed-vendor-tdf (.tdf)",
        }
    }
}

/// UTF-16LE magic header for legacy binary MS raw files (`0x01 0xA1` + UTF-16LE `"Finnigan"`).
const RAW_UTF16LE_MAGIC: [u8; 18] = [
    0x01, 0xA1, b'F', 0x00, b'i', 0x00, b'n', 0x00, b'n', 0x00, b'i', 0x00, b'g', 0x00, b'a',
    0x00, b'n', 0x00,
];

/// Honest detector for closed vendor chromatography and mass-spectrometry binary formats
/// (`.raw`, `.wiff`, `.wiff2`, `.d`, `.lcd`, `.qgd`, `.ch`, `.baf`, `.tdf`), returning a
/// structured `ChromIoError::ClosedVendorFormat` recommending open `mzML` conversion with
/// zero proprietary DLLs.
#[derive(Debug, Default)]
pub struct ClosedVendorBridge;

impl ClosedVendorBridge {
    /// Inspect file path extension and optional leading header bytes to detect
    /// closed vendor mass-spec binaries.
    pub fn detect(path: &Path, header_bytes: Option<&[u8]>) -> Option<VendorFormatKind> {
        // Check extension first
        if let Some(ext) = path.extension().and_then(|s| s.to_str()) {
            match ext.to_ascii_lowercase().as_str() {
                "raw" => return Some(VendorFormatKind::ClosedMsRaw),
                "wiff" => return Some(VendorFormatKind::ClosedMsWiff),
                "wiff2" => return Some(VendorFormatKind::ClosedMsWiff2),
                "d" => return Some(VendorFormatKind::ClosedMsDotD),
                "lcd" => return Some(VendorFormatKind::ClosedVendorLcd),
                "qgd" => return Some(VendorFormatKind::ClosedVendorQgd),
                "ch" => return Some(VendorFormatKind::ClosedVendorCh),
                "baf" => return Some(VendorFormatKind::ClosedVendorBaf),
                "tdf" => return Some(VendorFormatKind::ClosedVendorTdf),
                _ => {}
            }
        }

        // Check full 18-byte UTF-16LE binary MS raw magic header
        if let Some(hdr) = header_bytes
            && hdr.len() >= RAW_UTF16LE_MAGIC.len()
            && hdr[..RAW_UTF16LE_MAGIC.len()] == RAW_UTF16LE_MAGIC
        {
            return Some(VendorFormatKind::ClosedMsRaw);
        }

        None
    }

    /// Enforce honest refusal for closed vendor mass-spec binaries.
    pub fn reject_if_closed_vendor(
        path: &Path,
        header_bytes: Option<&[u8]>,
    ) -> Result<(), ChromIoError> {
        if let Some(kind) = Self::detect(path, header_bytes) {
            return Err(ChromIoError::ClosedVendorFormat {
                format: kind.format_label().to_string(),
                recommended_open_format: "mzML".to_string(),
                external_converter_hint:
                    "Convert externally using an open-source converter (e.g., msconvert to 64-bit zlib mzML) and import the resulting .mzML file.".to_string(),
            });
        }
        Ok(())
    }
}
