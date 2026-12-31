#![forbid(unsafe_code)]

use chrom_model::{
    AxisUnit, ChannelKind, ChromArchive, ChromChannel, ChromModelError, ChromRun, ColumnMetadata,
    DelayVolumeConfig, Modality, POSTURE_NOTICE, SampleMetadata, TimeVolumeMap, ZipEntryInput,
    ZipGuardLimits, read_zip_guarded, sha256_hex, write_zip_entries,
};

fn base_run() -> ChromRun {
    ChromRun {
        id: "sec-test-run".into(),
        title: "Security Regression Run".into(),
        raw_sha256: sha256_hex(b"raw"),
        modality: Modality::AnalyticalHplc,
        channels: vec![ChromChannel {
            id: "uv280".into(),
            name: "UV 280".into(),
            kind: ChannelKind::UvAbsorbance {
                wavelength_nm: 280.0,
            },
            x_unit: AxisUnit::Minutes,
            y_unit: "mAU".into(),
            x: vec![0.0, 1.0, 2.0],
            y: vec![10.0, 250.0, 20.0],
            pda: None,
        }],
        fractions: vec![],
        events: vec![],
        time_volume_map: TimeVolumeMap::from_constant_flow(0.0, 2.0, 1.0, 0.0).unwrap(),
        delay_config: DelayVolumeConfig::default(),
        column: ColumnMetadata::default(),
        sample: SampleMetadata::default(),
        posture_notice: POSTURE_NOTICE.into(),
        integration_overrides: None,
    }
}

#[test]
fn chrom_json_tamper_is_rejected_by_verify() {
    let archive = ChromArchive::new(base_run(), "2026-12-30T00:00:00Z").unwrap();
    let json = archive.to_chrom_json().unwrap();
    assert!(ChromArchive::from_chrom_json(&json).is_ok());

    // Tamper a single numeric sample in the .chrom JSON payload
    let tampered = json.replacen("250.0", "999.0", 1);
    let err = ChromArchive::from_chrom_json(&tampered).unwrap_err();
    assert!(
        matches!(err, ChromModelError::IntegrityError(_)),
        "expected IntegrityError, got {err:?}"
    );
}

#[test]
fn y_in_au_normalizes_mau_mabs_mod_and_uau() {
    let mut ch = base_run().channels.pop().unwrap();
    for (unit, expected_scale) in [
        (" mAU ", 1e-3),
        ("mAbs", 1e-3),
        ("mOD", 1e-3),
        ("milliAU", 1e-3),
        ("uAU", 1e-6),
        ("µAU", 1e-6),
        ("AU", 1.0),
    ] {
        ch.y_unit = unit.into();
        let au = ch.y_in_au();
        assert!(
            (au[1] - 250.0 * expected_scale).abs() < 1e-12,
            "unit={unit}, got {}",
            au[1]
        );
    }
}

#[test]
fn validate_finite_rejects_nan_channel_parameters() {
    let mut ch = base_run().channels.pop().unwrap();
    ch.kind = ChannelKind::UvAbsorbance {
        wavelength_nm: f64::NAN,
    };
    assert!(matches!(
        ch.validate_finite(),
        Err(ChromModelError::NonFiniteValue { .. })
    ));

    ch.kind = ChannelKind::Eic {
        target_mz: 500.0,
        ppm_tol: f64::INFINITY,
    };
    assert!(matches!(
        ch.validate_finite(),
        Err(ChromModelError::NonFiniteValue { .. })
    ));
}

#[test]
fn time_volume_citardauq_near_zero_slope_is_accurate() {
    // Tiny flow ramp 1.0 -> 1.0 + 1e-10 over 10 min (previously catastrophic cancellation!)
    let map = TimeVolumeMap::from_flow_profile(&[0.0, 10.0], &[1.0, 1.0 + 1e-10], 0.0).unwrap();
    let v = map.time_to_volume_ml(5.0).unwrap();
    let t = map.volume_to_time_min(v).unwrap();
    assert!((t - 5.0).abs() < 1e-12, "t={t}");
}

#[test]
fn zip_guard_rejects_duplicate_entries_and_normalizes_backslashes() {
    let dup = write_zip_entries(&[
        ZipEntryInput {
            name: "a.txt".into(),
            data: b"first".to_vec(),
            compress: false,
        },
        ZipEntryInput {
            name: "a.txt".into(),
            data: b"second".to_vec(),
            compress: false,
        },
    ])
    .unwrap();
    let err = read_zip_guarded(&dup, &ZipGuardLimits::default()).unwrap_err();
    assert!(matches!(err, ChromModelError::ArchiveFormat(_)));

    let bs = write_zip_entries(&[ZipEntryInput {
        name: "dir\\curve.bin".into(),
        data: b"ok".to_vec(),
        compress: false,
    }])
    .unwrap();
    let map = read_zip_guarded(&bs, &ZipGuardLimits::default()).unwrap();
    assert!(map.contains_key("dir/curve.bin"));
}

#[test]
fn zip_guard_parses_zip64_eocd64_locator_and_rejects_missing_locator() {
    // Build a valid ZIP, then rewrite its EOCD to use ZIP64 EOCD64 record + locator
    let base = write_zip_entries(&[ZipEntryInput {
        name: "hello.txt".into(),
        data: b"zip64-ok".to_vec(),
        compress: false,
    }])
    .unwrap();
    // Base ends with 22-byte EOCD
    let eocd_pos = base.len() - 22;
    let cd_size = u32::from_le_bytes(base[eocd_pos + 12..eocd_pos + 16].try_into().unwrap()) as u64;
    let cd_offset = u32::from_le_bytes(base[eocd_pos + 16..eocd_pos + 20].try_into().unwrap()) as u64;

    let mut z64 = base[..eocd_pos].to_vec();
    let eocd64_off = z64.len() as u64;
    // ZIP64 End of Central Directory Record (56 bytes)
    z64.extend_from_slice(&0x0606_4b50u32.to_le_bytes());
    z64.extend_from_slice(&44u64.to_le_bytes()); // remaining size
    z64.extend_from_slice(&45u16.to_le_bytes()); // version made by
    z64.extend_from_slice(&45u16.to_le_bytes()); // version needed
    z64.extend_from_slice(&0u32.to_le_bytes()); // disk
    z64.extend_from_slice(&0u32.to_le_bytes()); // cd disk
    z64.extend_from_slice(&1u64.to_le_bytes()); // entries on disk
    z64.extend_from_slice(&1u64.to_le_bytes()); // total entries
    z64.extend_from_slice(&cd_size.to_le_bytes());
    z64.extend_from_slice(&cd_offset.to_le_bytes());

    // ZIP64 End of Central Directory Locator (20 bytes)
    z64.extend_from_slice(&0x0706_4b50u32.to_le_bytes());
    z64.extend_from_slice(&0u32.to_le_bytes());
    z64.extend_from_slice(&eocd64_off.to_le_bytes());
    z64.extend_from_slice(&1u32.to_le_bytes());

    // Classic EOCD with sentinels (0xFFFF / 0xFFFFFFFF)
    z64.extend_from_slice(&0x0605_4b50u32.to_le_bytes());
    z64.extend_from_slice(&0u16.to_le_bytes());
    z64.extend_from_slice(&0u16.to_le_bytes());
    z64.extend_from_slice(&0xFFFFu16.to_le_bytes());
    z64.extend_from_slice(&0xFFFFu16.to_le_bytes());
    z64.extend_from_slice(&0xFFFF_FFFFu32.to_le_bytes());
    z64.extend_from_slice(&0xFFFF_FFFFu32.to_le_bytes());
    z64.extend_from_slice(&0u16.to_le_bytes());

    let parsed = read_zip_guarded(&z64, &ZipGuardLimits::default()).expect("valid ZIP64 EOCD64");
    assert_eq!(parsed.get("hello.txt").unwrap(), b"zip64-ok");

    // EOCD sentinel without locator must fail cleanly
    let mut bad = base.clone();
    bad[eocd_pos + 10..eocd_pos + 12].copy_from_slice(&0xFFFFu16.to_le_bytes());
    assert!(matches!(
        read_zip_guarded(&bad, &ZipGuardLimits::default()),
        Err(ChromModelError::ArchiveFormat(_))
    ));
}
