use std::path::Path;

use crate::error::ChromIoError;

/// Recognized closed vendor mass-spectrometry binary formats that ChromSmith
/// honestly refuses to decode natively (zero bundled vendor DLLs).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum VendorFormatKind {
    ClosedMsRaw,
    ClosedMsWiff,
    ClosedMsWiff2,
    ClosedMsDotD,
}

impl VendorFormatKind {
    /// Clean technical format descriptor.
    pub fn format_label(self) -> &'static str {
        match self {
            Self::ClosedMsRaw => "closed-vendor-raw (.raw)",
            Self::ClosedMsWiff => "closed-vendor-wiff (.wiff)",
            Self::ClosedMsWiff2 => "closed-vendor-wiff2 (.wiff2)",
            Self::ClosedMsDotD => "closed-vendor-directory (.d)",
        }
    }
}

/// Honest detector for closed vendor mass-spectrometry binary formats (`.raw`, `.wiff`,
/// `.wiff2`, `.d`), returning a structured `ChromIoError::ClosedVendorFormat` recommending
/// open `mzML` conversion with zero proprietary DLLs.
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
                _ => {}
            }
        }

        // Check known closed MS raw binary magic header (UTF-16LE "Finnigan" header `0x01 0xA1` prefix)
        if let Some(hdr) = header_bytes
            && hdr.len() >= 18 && hdr[0] == 0x01 && hdr[1] == 0xA1 {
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
