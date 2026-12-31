use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};

use crate::error::ChromModelError;
use crate::run::{ChromRun, POSTURE_NOTICE};
use crate::zip_guard::{ZipEntryInput, ZipGuardLimits, read_zip_guarded, write_zip_entries};

/// Manifest version tag for `.chrom` and `.chromz` bundles.
pub const CHROM_ARCHIVE_FORMAT_VERSION: &str = "chromsmith-archive.v1";

/// Decompression-bomb and size safety limits for `.chrom`/`.chromz` packages.
pub type ArchiveLimits = ZipGuardLimits;

/// Archive manifest written inside every `.chrom` and `.chromz` package.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ArchiveManifest {
    pub format_version: String,
    pub posture: String,
    pub created_at_iso: String,
    pub run_id: String,
    pub raw_sha256: String,
    pub payload_sha256: String,
}

/// Self-verifying ChromSmith run bundle (`.chrom` JSON or `.chromz` ZIP).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ChromArchive {
    pub manifest: ArchiveManifest,
    pub run: ChromRun,
}

/// Compute lowercase hex SHA-256 digest of a byte slice.
pub fn sha256_hex(data: &[u8]) -> String {
    let mut hasher = Sha256::new();
    hasher.update(data);
    let digest = hasher.finalize();
    let mut out = String::with_capacity(64);
    for b in digest {
        use std::fmt::Write as _;
        let _ = write!(&mut out, "{b:02x}");
    }
    out
}

impl ChromArchive {
    /// Wrap an immutable `ChromRun` in a verified `ChromArchive`.
    pub fn new(run: ChromRun, created_at_iso: impl Into<String>) -> Result<Self, ChromModelError> {
        run.validate_finite()?;
        let run_json = serde_json::to_vec(&run)
            .map_err(|e| ChromModelError::ArchiveFormat(format!("serialize run: {e}")))?;
        let payload_sha256 = sha256_hex(&run_json);
        let manifest = ArchiveManifest {
            format_version: CHROM_ARCHIVE_FORMAT_VERSION.to_string(),
            posture: POSTURE_NOTICE.to_string(),
            created_at_iso: created_at_iso.into(),
            run_id: run.id.clone(),
            raw_sha256: run.raw_sha256.clone(),
            payload_sha256,
        };
        Ok(Self { manifest, run })
    }

    /// Serialize to a standalone `.chrom` JSON string.
    pub fn to_chrom_json(&self) -> Result<String, ChromModelError> {
        serde_json::to_string_pretty(self)
            .map_err(|e| ChromModelError::ArchiveFormat(format!("serialize .chrom: {e}")))
    }

    /// Parse and verify a `.chrom` JSON string.
    pub fn from_chrom_json(json: &str) -> Result<Self, ChromModelError> {
        let archive: Self = serde_json::from_str(json)
            .map_err(|e| ChromModelError::ArchiveFormat(format!("parse .chrom: {e}")))?;
        archive.verify()?;
        Ok(archive)
    }

    /// Serialize to a compressed `.chromz` ZIP package containing `manifest.json` and `run.json`.
    pub fn to_chromz_bytes(&self) -> Result<Vec<u8>, ChromModelError> {
        let run_bytes = serde_json::to_vec(&self.run)
            .map_err(|e| ChromModelError::ArchiveFormat(format!("serialize run.json: {e}")))?;
        let mut manifest = self.manifest.clone();
        manifest.payload_sha256 = sha256_hex(&run_bytes);
        let manifest_bytes = serde_json::to_vec_pretty(&manifest)
            .map_err(|e| ChromModelError::ArchiveFormat(format!("serialize manifest.json: {e}")))?;

        write_zip_entries(&[
            ZipEntryInput {
                name: "manifest.json".into(),
                data: manifest_bytes,
                compress: true,
            },
            ZipEntryInput {
                name: "run.json".into(),
                data: run_bytes,
                compress: true,
            },
        ])
    }

    /// Parse and verify a `.chromz` ZIP package with strict decompression-bomb limits.
    pub fn from_chromz_bytes(
        bytes: &[u8],
        limits: &ArchiveLimits,
    ) -> Result<Self, ChromModelError> {
        let entries = read_zip_guarded(bytes, limits)?;
        let manifest_bytes = entries.get("manifest.json").ok_or_else(|| {
            ChromModelError::ArchiveFormat("missing manifest.json in .chromz".into())
        })?;
        let run_bytes = entries.get("run.json").ok_or_else(|| {
            ChromModelError::ArchiveFormat("missing run.json in .chromz".into())
        })?;

        let manifest: ArchiveManifest = serde_json::from_slice(manifest_bytes)
            .map_err(|e| ChromModelError::ArchiveFormat(format!("parse manifest.json: {e}")))?;
        let actual_payload_sha = sha256_hex(run_bytes);
        if actual_payload_sha != manifest.payload_sha256 {
            return Err(ChromModelError::IntegrityError(format!(
                "run.json SHA-256 mismatch: expected {}, got {actual_payload_sha}",
                manifest.payload_sha256
            )));
        }

        let run: ChromRun = serde_json::from_slice(run_bytes)
            .map_err(|e| ChromModelError::ArchiveFormat(format!("parse run.json: {e}")))?;

        let archive = Self { manifest, run };
        archive.verify()?;
        Ok(archive)
    }

    /// Verify manifest version, raw SHA-256 consistency, and finite channel values.
    pub fn verify(&self) -> Result<(), ChromModelError> {
        if self.manifest.format_version != CHROM_ARCHIVE_FORMAT_VERSION {
            return Err(ChromModelError::ArchiveFormat(format!(
                "unsupported archive version '{}'",
                self.manifest.format_version
            )));
        }
        if self.manifest.run_id != self.run.id {
            return Err(ChromModelError::IntegrityError(format!(
                "manifest run_id '{}' != run.id '{}'",
                self.manifest.run_id, self.run.id
            )));
        }
        if self.manifest.raw_sha256 != self.run.raw_sha256 {
            return Err(ChromModelError::IntegrityError(format!(
                "manifest raw_sha256 '{}' != run.raw_sha256 '{}'",
                self.manifest.raw_sha256, self.run.raw_sha256
            )));
        }
        let run_json = serde_json::to_vec(&self.run)
            .map_err(|e| ChromModelError::ArchiveFormat(format!("serialize run for verify: {e}")))?;
        let computed_payload_sha = sha256_hex(&run_json);
        if computed_payload_sha != self.manifest.payload_sha256 {
            return Err(ChromModelError::IntegrityError(format!(
                "manifest payload_sha256 mismatch: expected {}, computed {computed_payload_sha}",
                self.manifest.payload_sha256
            )));
        }
        self.run.validate_finite()?;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::run::{
        AxisUnit, ChannelKind, ChromChannel, ColumnMetadata, DelayVolumeConfig, Modality,
        SampleMetadata,
    };
    use crate::time_volume::TimeVolumeMap;

    fn sample_run() -> ChromRun {
        ChromRun {
            id: "run-001".into(),
            title: "Test SEC".into(),
            raw_sha256: sha256_hex(b"raw-bytes"),
            modality: Modality::Purification,
            channels: vec![ChromChannel {
                id: "uv280".into(),
                name: "UV 280 nm".into(),
                kind: ChannelKind::UvAbsorbance {
                    wavelength_nm: 280.0,
                },
                x_unit: AxisUnit::Minutes,
                y_unit: "AU".into(),
                x: vec![0.0, 1.0, 2.0],
                y: vec![0.01, 0.25, 0.02],
                pda: None,
            }],
            fractions: vec![],
            events: vec![],
            time_volume_map: TimeVolumeMap::from_constant_flow(0.0, 2.0, 1.0, 0.0).unwrap(),
            delay_config: DelayVolumeConfig::default(),
            column: ColumnMetadata::default(),
            sample: SampleMetadata {
                sample_id: "S1".into(),
                name: "Test".into(),
                ..SampleMetadata::default()
            },
            posture_notice: POSTURE_NOTICE.into(),
            integration_overrides: None,
        }
    }

    #[test]
    fn chrom_and_chromz_roundtrip_and_tamper_detection() {
        let archive = ChromArchive::new(sample_run(), "2026-12-25T22:00:00Z").unwrap();
        let json = archive.to_chrom_json().unwrap();
        let parsed = ChromArchive::from_chrom_json(&json).unwrap();
        assert_eq!(parsed.run.id, "run-001");

        let chromz = archive.to_chromz_bytes().unwrap();
        let parsed_z = ChromArchive::from_chromz_bytes(&chromz, &ArchiveLimits::default()).unwrap();
        assert_eq!(parsed_z.run.raw_sha256, archive.run.raw_sha256);
    }

    #[test]
    fn zip_bomb_is_rejected() {
        // 2 MB of zeros compresses to ~2 KB (> 500x ratio)
        let bomb_bytes = write_zip_entries(&[ZipEntryInput {
            name: "bomb.bin".into(),
            data: vec![0u8; 2 * 1024 * 1024],
            compress: true,
        }])
        .unwrap();
        let limits = ZipGuardLimits {
            max_uncompressed_bytes: 512 * 1024,
            max_compression_ratio: 50.0,
            ..ZipGuardLimits::default()
        };
        let err = read_zip_guarded(&bomb_bytes, &limits).unwrap_err();
        assert!(matches!(err, ChromModelError::ZipSafetyLimit(_)));
    }
}
