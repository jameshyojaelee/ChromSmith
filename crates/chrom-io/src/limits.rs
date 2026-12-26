use chrom_model::ZipGuardLimits;

/// Global parser safety limits guarding against decompression bombs, deeply nested XML,
/// malformed OLE2/CFB chains, and excessive point allocations.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct IoLimits {
    pub max_file_bytes: usize,
    pub max_uncompressed_bytes: usize,
    pub max_entries: usize,
    pub max_compression_ratio: f64,
    pub max_xml_depth: usize,
    pub max_points_per_channel: usize,
    pub max_cfb_sectors: usize,
}

impl Default for IoLimits {
    fn default() -> Self {
        Self {
            max_file_bytes: 64 * 1024 * 1024,
            max_uncompressed_bytes: 256 * 1024 * 1024,
            max_entries: 1024,
            max_compression_ratio: 100.0,
            max_xml_depth: 64,
            max_points_per_channel: 20_000_000,
            max_cfb_sectors: 262_144,
        }
    }
}

impl IoLimits {
    /// Convert to `ZipGuardLimits` for `chrom_model::zip_guard`.
    pub fn as_zip_limits(&self) -> ZipGuardLimits {
        ZipGuardLimits {
            max_compressed_bytes: self.max_file_bytes,
            max_uncompressed_bytes: self.max_uncompressed_bytes,
            max_entries: self.max_entries,
            max_compression_ratio: self.max_compression_ratio,
        }
    }
}
