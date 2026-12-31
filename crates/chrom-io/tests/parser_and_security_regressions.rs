#![forbid(unsafe_code)]

use std::path::Path;

use chrom_io::{
    AndiChromCdf, ChromIoError, ClosedVendorBridge, IoLimits, LegacyResCompound, MzmlAdapter,
    OsiIndexedMzmlAdapter, PurificationZipArchive, VendorFormatKind, parse_allotrope_asm,
    parse_tabular_chromatogram,
};
use chrom_io::xml_guard::parse_xml_guarded;
use chrom_model::{AxisUnit, ChannelKind, Modality, ZipEntryInput, write_zip_entries};

#[test]
fn cdf_malicious_huge_n_vdims_rejected_without_oom() {
    // 64-byte malicious NetCDF-3 header with 1 variable claiming n_vdims = 0xFFFF_FFFF
    let mut buf = Vec::new();
    buf.extend_from_slice(b"CDF\x01");
    buf.extend_from_slice(&0u32.to_be_bytes()); // numrecs
    buf.extend_from_slice(&0u32.to_be_bytes()); // dims absent
    buf.extend_from_slice(&0u32.to_be_bytes());
    buf.extend_from_slice(&0u32.to_be_bytes()); // gattrs absent
    buf.extend_from_slice(&0u32.to_be_bytes());
    buf.extend_from_slice(&11u32.to_be_bytes()); // NC_VARIABLE
    buf.extend_from_slice(&1u32.to_be_bytes()); // 1 var
    buf.extend_from_slice(&4u32.to_be_bytes()); // name len
    buf.extend_from_slice(b"evil");
    buf.extend_from_slice(&0xFFFF_FFFFu32.to_be_bytes()); // malicious rank!

    let err = AndiChromCdf::parse_bytes(&buf, &IoLimits::default()).unwrap_err();
    assert!(
        matches!(err, ChromIoError::InvalidNetCdf(_)),
        "expected InvalidNetCdf, got {err:?}"
    );
}

#[test]
fn cfb_malicious_difat_fat_count_rejected_without_oom() {
    let mut hdr = vec![0u8; 1024];
    hdr[0..8].copy_from_slice(&[0xD0, 0xCF, 0x11, 0xE0, 0xA1, 0xB1, 0x1A, 0xE1]);
    hdr[26..28].copy_from_slice(&3u16.to_le_bytes()); // v3
    hdr[30..32].copy_from_slice(&9u16.to_le_bytes()); // 512B sector
    hdr[32..34].copy_from_slice(&6u16.to_le_bytes()); // 64B mini
    hdr[44..48].copy_from_slice(&999_999u32.to_le_bytes()); // absurd num_fat_sectors
    let err = LegacyResCompound::read_cfb_streams(&hdr, &IoLimits::default()).unwrap_err();
    assert!(
        matches!(err, ChromIoError::CfbBoundsError(_)),
        "expected CfbBoundsError, got {err:?}"
    );
}

#[test]
fn xml_guard_single_pass_entities_numeric_and_single_root() {
    let node = parse_xml_guarded(r#"<root a="&amp;lt;tag&amp;gt;">&#65;&#x42;</root>"#, 16)
        .expect("parse clean xml");
    assert_eq!(node.attr("a"), Some("&lt;tag&gt;"));
    assert_eq!(node.text, "AB");

    // Multiple roots must be rejected
    let err = parse_xml_guarded("<a/><b/>", 16).unwrap_err();
    assert!(matches!(err, ChromIoError::InvalidXml(_)));
}

#[test]
fn vendor_detect_covers_extended_closed_formats_and_exact_utf16_magic() {
    for (name, expected) in [
        ("run.lcd", VendorFormatKind::ClosedVendorLcd),
        ("run.qgd", VendorFormatKind::ClosedVendorQgd),
        ("run.ch", VendorFormatKind::ClosedVendorCh),
        ("run.baf", VendorFormatKind::ClosedVendorBaf),
        ("run.tdf", VendorFormatKind::ClosedVendorTdf),
    ] {
        assert_eq!(ClosedVendorBridge::detect(Path::new(name), None), Some(expected));
    }

    // Random 0x01 0xA1 without UTF-16LE header must NOT false-positive
    let bogus = [0x01u8, 0xA1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0];
    assert_eq!(
        ClosedVendorBridge::detect(Path::new("unknown.bin"), Some(&bogus)),
        None
    );
}

#[test]
fn tabular_csv_edge_cases_utf16_eu_comma_headerless_hash_header_and_axis_hijack() {
    let limits = IoLimits::default();

    // 1. X-axis hijack guard: `Time (min),Flow (mL/min),UV_280` must pick col 0 (Minutes), NOT Flow!
    let csv_flow = "Time (min),Flow (mL/min),UV_280 (mAU)\n0.0,1.0,5.0\n1.0,1.0,120.0\n2.0,1.0,10.0\n";
    let r = parse_tabular_chromatogram(csv_flow.as_bytes(), "flow-test", &limits).unwrap();
    assert_eq!(r.channels[0].x_unit, AxisUnit::Minutes);
    assert_eq!(r.channels.len(), 2);

    // 2. European decimal comma with semicolon delimiter
    let csv_eu = "min;Intensity\n0,00;10,5\n0,50;250,25\n1,00;12,0\n";
    let r_eu = parse_tabular_chromatogram(csv_eu.as_bytes(), "eu", &limits).unwrap();
    assert!((r_eu.channels[0].x[1] - 0.50).abs() < 1e-12);
    assert!((r_eu.channels[0].y[1] - 250.25).abs() < 1e-12);

    // 3. Headerless all-numeric 2-column CSV keeps row 0 as data
    let csv_nohdr = "0.0,1.5\n0.5,2.5\n1.0,3.5\n";
    let r_nh = parse_tabular_chromatogram(csv_nohdr.as_bytes(), "nohdr", &limits).unwrap();
    assert_eq!(r_nh.channels[0].x.len(), 3);
    assert!((r_nh.channels[0].x[0] - 0.0).abs() < 1e-12);

    // 4. `#`-prefixed header skips Point index column in favor of X(Minutes)
    let csv_hash = "#\"Detector trace\"\n#Point,X(Minutes),Y(Response Units)\n0,0.00,14.1\n1,0.50,88.2\n2,1.00,12.0\n";
    let r_hash = parse_tabular_chromatogram(csv_hash.as_bytes(), "hash", &limits).unwrap();
    assert_eq!(r_hash.channels.len(), 1);
    assert_eq!(r_hash.channels[0].x_unit, AxisUnit::Minutes);
    assert!((r_hash.channels[0].x[1] - 0.50).abs() < 1e-12);
    assert!((r_hash.channels[0].y[1] - 88.2).abs() < 1e-12);

    // 5. UTF-16LE BOM ragged 3-row FPLC export
    let utf16_txt = "Chrom.1\t\tChrom.1\t\tChrom.1\t\nUV 1_280\t\tInjection\t\tFraction\t\nml\tmAU\tml\t(Injections)\tml\t(Fractions)\n0.0\t1.0\t0.0\t1\t2.0\tA1\n1.0\t50.0\t\t\t4.0\tA2\n2.0\t5.0\t\t\t\t\n";
    let mut u16_bytes = vec![0xFFu8, 0xFE];
    for cu in utf16_txt.encode_utf16() {
        u16_bytes.extend_from_slice(&cu.to_le_bytes());
    }
    let r_u16 = parse_tabular_chromatogram(&u16_bytes, "fplc-u16", &limits).unwrap();
    assert_eq!(r_u16.channels.len(), 1);
    assert_eq!(r_u16.fractions.len(), 2);
    assert_eq!(r_u16.events.len(), 1);

    // 6. Categorical metadata column skipped cleanly, while NaN in numeric column still fails
    let csv_cat = "time,rna,a280\n0.0,noRNA,0.1\n1.0,noRNA,0.5\n2.0,noRNA,0.2\n";
    let r_cat = parse_tabular_chromatogram(csv_cat.as_bytes(), "cat", &limits).unwrap();
    assert_eq!(r_cat.channels.len(), 1);

    let csv_nan = "time,a280\n0.0,0.1\n1.0,NaN\n2.0,0.2\n";
    assert!(matches!(
        parse_tabular_chromatogram(csv_nan.as_bytes(), "nan", &limits),
        Err(ChromIoError::NonFiniteData { .. })
    ));
}

#[test]
fn andi_cdf_unlimited_record_scale_offset_and_andi_ms() {
    // Build a minimal NetCDF-3 ANDI-MS file with record dimension `scan_number` (unlimited, numrecs=3)
    // and scale_factor=0.5, add_offset=10.0 on total_intensity!
    fn pad4(v: &mut Vec<u8>) {
        while !v.len().is_multiple_of(4) {
            v.push(0);
        }
    }
    fn w_str(v: &mut Vec<u8>, s: &str) {
        v.extend_from_slice(&(s.len() as u32).to_be_bytes());
        v.extend_from_slice(s.as_bytes());
        pad4(v);
    }

    let mut hdr = Vec::new();
    hdr.extend_from_slice(b"CDF\x01");
    hdr.extend_from_slice(&3u32.to_be_bytes()); // numrecs = 3

    // 1 unlimited dim: scan_number = 0
    hdr.extend_from_slice(&10u32.to_be_bytes());
    hdr.extend_from_slice(&1u32.to_be_bytes());
    w_str(&mut hdr, "scan_number");
    hdr.extend_from_slice(&0u32.to_be_bytes());

    // No global attrs
    hdr.extend_from_slice(&0u32.to_be_bytes());
    hdr.extend_from_slice(&0u32.to_be_bytes());

    // 2 record variables: scan_acquisition_time (f64, vsize=8) & total_intensity (f64, vsize=8)
    hdr.extend_from_slice(&11u32.to_be_bytes());
    hdr.extend_from_slice(&2u32.to_be_bytes());

    // Var 0: scan_acquisition_time
    w_str(&mut hdr, "scan_acquisition_time");
    hdr.extend_from_slice(&1u32.to_be_bytes());
    hdr.extend_from_slice(&0u32.to_be_bytes());
    hdr.extend_from_slice(&0u32.to_be_bytes());
    hdr.extend_from_slice(&0u32.to_be_bytes());
    hdr.extend_from_slice(&6u32.to_be_bytes()); // NC_DOUBLE
    hdr.extend_from_slice(&8u32.to_be_bytes()); // vsize
    let pos0 = hdr.len();
    hdr.extend_from_slice(&0u32.to_be_bytes());

    // Var 1: total_intensity with scale_factor=0.5, add_offset=10.0
    w_str(&mut hdr, "total_intensity");
    hdr.extend_from_slice(&1u32.to_be_bytes());
    hdr.extend_from_slice(&0u32.to_be_bytes());
    hdr.extend_from_slice(&12u32.to_be_bytes()); // NC_ATTRIBUTE
    hdr.extend_from_slice(&2u32.to_be_bytes());
    w_str(&mut hdr, "scale_factor");
    hdr.extend_from_slice(&6u32.to_be_bytes());
    hdr.extend_from_slice(&1u32.to_be_bytes());
    hdr.extend_from_slice(&0.5_f64.to_be_bytes());
    w_str(&mut hdr, "add_offset");
    hdr.extend_from_slice(&6u32.to_be_bytes());
    hdr.extend_from_slice(&1u32.to_be_bytes());
    hdr.extend_from_slice(&10.0_f64.to_be_bytes());
    hdr.extend_from_slice(&6u32.to_be_bytes()); // NC_DOUBLE
    hdr.extend_from_slice(&8u32.to_be_bytes()); // vsize
    let pos1 = hdr.len();
    hdr.extend_from_slice(&0u32.to_be_bytes());

    // Patch offsets: interleaved records of 16 bytes each (8 + 8)
    let data_base = hdr.len() as u32;
    hdr[pos0..pos0 + 4].copy_from_slice(&data_base.to_be_bytes());
    hdr[pos1..pos1 + 4].copy_from_slice(&(data_base + 8).to_be_bytes());

    for (t, raw_y) in [(60.0_f64, 100.0_f64), (120.0, 400.0), (180.0, 200.0)] {
        hdr.extend_from_slice(&t.to_be_bytes());
        hdr.extend_from_slice(&raw_y.to_be_bytes());
    }

    let parsed = AndiChromCdf::parse_bytes(&hdr, &IoLimits::default()).unwrap();
    assert_eq!(parsed.run.modality, Modality::LcMs);
    assert_eq!(parsed.run.channels[0].kind, ChannelKind::Tic);
    assert_eq!(parsed.run.channels[0].x_unit, AxisUnit::Seconds);
    assert_eq!(parsed.run.channels[0].x, vec![60.0, 120.0, 180.0]);
    // 100*0.5+10=60, 400*0.5+10=210, 200*0.5+10=110
    assert_eq!(parsed.run.channels[0].y, vec![60.0, 210.0, 110.0]);
}

#[test]
fn allotrope_asm_extracts_all_nested_data_cubes_and_converts_seconds() {
    let asm = serde_json::json!({
        "liquid chromatography aggregate document": {
            "liquid chromatography document": [{
                "analyst": "DoNotUseAnalystAsTitle",
                "measurement aggregate document": {
                    "measurement document": [
                        {
                            "measurement identifier": "M1",
                            "sample document": { "written name": "Standard Sample A" },
                            "device control aggregate document": {
                                "device control document": [{
                                    "detector wavelength setting": { "value": 210.0, "unit": "nm" },
                                    "system pressure data cube": {
                                        "label": "pump pressure",
                                        "cube-structure": {
                                            "dimensions": [{ "concept": "retention time", "unit": "s" }],
                                            "measures": [{ "concept": "pressure", "unit": "MPa" }]
                                        },
                                        "data": {
                                            "dimensions": [[0.0, 60.0, 120.0]],
                                            "measures": [[10.0, 12.0, 11.0]]
                                        }
                                    }
                                }]
                            },
                            "chromatogram data cube": {
                                "label": "DAD1B",
                                "cube-structure": {
                                    "dimensions": [{ "concept": "retention time", "unit": "s" }],
                                    "measures": [{ "concept": "absorbance", "unit": "mAU" }]
                                },
                                "data": {
                                    "dimensions": [[0.0, 60.0, 120.0]],
                                    "measures": [[1.0, 25.0, 2.0]]
                                }
                            }
                        }
                    ]
                }
            }]
        }
    });
    let bytes = serde_json::to_vec(&asm).unwrap();
    let run = parse_allotrope_asm(&bytes, &IoLimits::default()).unwrap();
    assert_eq!(run.title, "Standard Sample A");
    assert_eq!(run.channels.len(), 2);
    // Seconds (0..120 s) converted to minutes (0..2 min) in TimeVolumeMap
    assert!((run.time_volume_map.total_volume_ml() - 2.0).abs() < 1e-9);
}

#[test]
fn fplc_nested_zip_nrbf_and_event_curves() {
    // Build NRBF ArraySinglePrimitive (f32le, 0x0B)
    let make_nrbf = |vals: &[f32]| -> Vec<u8> {
        let mut b = vec![
            0x00, 0x01, 0x00, 0x00, 0x00, 0xFF, 0xFF, 0xFF, 0xFF, 0x01, 0x00, 0x00, 0x00, 0x00,
            0x00, 0x00, 0x00, 0x0F, 0x01, 0x00, 0x00, 0x00,
        ];
        b.extend_from_slice(&(vals.len() as u32).to_le_bytes());
        b.push(0x0B);
        for &v in vals {
            b.extend_from_slice(&v.to_le_bytes());
        }
        b.push(0x0B);
        b
    };

    let nested_zip = write_zip_entries(&[
        ZipEntryInput {
            name: "CoordinateData.Volumes".into(),
            data: make_nrbf(&[0.0, 1.0, 2.0]),
            compress: true,
        },
        ZipEntryInput {
            name: "CoordinateData.Amplitudes".into(),
            data: make_nrbf(&[5.0, 125.0, 10.0]),
            compress: true,
        },
    ])
    .unwrap();

    let xml = r#"<?xml version="1.0" encoding="utf-8"?>
<Chromatogram FormatVersion="9">
  <ChromatogramName>Chrom.1</ChromatogramName>
  <VolumeUnit>ml</VolumeUnit>
  <TimeUnit>min</TimeUnit>
  <Curves>
    <Curve CurveDataType="UV">
      <Name>UV 1_280</Name>
      <AmplitudeUnit>mAU</AmplitudeUnit>
      <CurvePoints><CurvePoint><BinaryCurvePointsFileName>Chrom.1_1_True</BinaryCurvePointsFileName></CurvePoint></CurvePoints>
    </Curve>
  </Curves>
  <EventCurves>
    <EventCurve EventCurveType="Injection">
      <Events><Event EventType="Injection"><EventTime>0.5</EventTime><EventVolume>0.5</EventVolume><EventText>Inj</EventText></Event></Events>
    </EventCurve>
    <EventCurve EventCurveType="Fraction">
      <Events>
        <Event EventType="Fraction"><EventTime>1.0</EventTime><EventVolume>1.0</EventVolume><EventText>A1</EventText></Event>
        <Event EventType="Fraction"><EventTime>2.0</EventTime><EventVolume>2.0</EventVolume><EventText>A2</EventText></Event>
      </Events>
    </EventCurve>
  </EventCurves>
</Chromatogram>"#;

    let outer = write_zip_entries(&[
        ZipEntryInput {
            name: "Results/Copy of Chrom.1.Xml".into(),
            data: xml.as_bytes().to_vec(),
            compress: true,
        },
        ZipEntryInput {
            name: "Results/Copy of Chrom.1_1_True.zip".into(),
            data: nested_zip,
            compress: false,
        },
    ])
    .unwrap();

    let run = PurificationZipArchive::parse_bytes(&outer, &IoLimits::default()).unwrap();
    assert_eq!(run.channels.len(), 1);
    assert_eq!(run.channels[0].y, vec![5.0, 125.0, 10.0]);
    assert_eq!(run.fractions.len(), 2);
    assert_eq!(run.events.len(), 1);
}

#[test]
fn mzml_broken_index_offset_falls_back_cleanly() {
    use base64::Engine as _;
    use base64::engine::general_purpose::STANDARD as BASE64;

    let t_raw: Vec<u8> = [0.5_f64, 1.0, 1.5]
        .iter()
        .flat_map(|v| v.to_le_bytes())
        .collect();
    let y_raw: Vec<u8> = [100.0_f64, 5000.0, 200.0]
        .iter()
        .flat_map(|v| v.to_le_bytes())
        .collect();
    let tb64 = BASE64.encode(t_raw);
    let yb64 = BASE64.encode(y_raw);

    // Deliberately corrupted <offset idRef="TIC">12</offset> pointing inside header!
    let doc = format!(
        r#"<?xml version="1.0" encoding="UTF-8"?>
<indexedmzML xmlns="http://psi.hupo.org/ms/mzml">
<mzML xmlns="http://psi.hupo.org/ms/mzml" version="1.1.0" id="broken-idx-run">
  <run id="broken-idx-run">
    <chromatogramList count="1">
      <chromatogram index="0" id="TIC" defaultArrayLength="3">
        <cvParam cvRef="MS" accession="MS:1000235" name="total ion current chromatogram"/>
        <binaryDataArrayList count="2">
          <binaryDataArray encodedLength="{}">
            <cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/>
            <cvParam cvRef="MS" accession="MS:1000576" name="no compression"/>
            <cvParam cvRef="MS" accession="MS:1000595" name="time array" unitAccession="UO:0000031" unitName="minute"/>
            <binary>{tb64}</binary>
          </binaryDataArray>
          <binaryDataArray encodedLength="{}">
            <cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/>
            <cvParam cvRef="MS" accession="MS:1000576" name="no compression"/>
            <cvParam cvRef="MS" accession="MS:1000515" name="intensity array"/>
            <binary>{yb64}</binary>
          </binaryDataArray>
        </binaryDataArrayList>
      </chromatogram>
    </chromatogramList>
  </run>
</mzML>
<indexList count="1">
  <index name="chromatogram">
    <offset idRef="TIC">12</offset>
  </index>
</indexList>
<indexListOffset>999999</indexListOffset>
</indexedmzML>"#,
        tb64.len(),
        yb64.len()
    );

    let run = OsiIndexedMzmlAdapter
        .parse_mzml(doc.as_bytes(), &IoLimits::default())
        .expect("broken index must recover cleanly");
    assert_eq!(run.channels.len(), 1);
    assert_eq!(run.channels[0].y, vec![100.0, 5000.0, 200.0]);
}

#[test]
fn mzml_ms1000804_only_parse_file_parity_and_detector_counts_unit() {
    use base64::Engine as _;
    use base64::engine::general_purpose::STANDARD as BASE64;

    let wl_raw: Vec<u8> = [220.0_f32, 254.0, 280.0]
        .iter()
        .flat_map(|v| v.to_le_bytes())
        .collect();
    let int_raw: Vec<u8> = [1000.0_f32, 18_500.0, 4200.0]
        .iter()
        .flat_map(|v| v.to_le_bytes())
        .collect();
    let wb64 = BASE64.encode(wl_raw);
    let ib64 = BASE64.encode(int_raw);

    let mut spectra_xml = String::new();
    for (idx, rt) in [1.0_f64, 1.5, 2.0].iter().enumerate() {
        spectra_xml.push_str(&format!(
            r#"
      <spectrum index="{idx}" id="scan={idx}" defaultArrayLength="3">
        <cvParam cvRef="MS" accession="MS:1000804" name="electromagnetic radiation spectrum" value=""/>
        <scanList count="1"><scan><cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="{rt}" unitCvRef="UO" unitAccession="UO:0000031" unitName="minute"/></scan></scanList>
        <binaryDataArrayList count="2">
          <binaryDataArray encodedLength="{}">
            <cvParam cvRef="MS" accession="MS:1000521" name="32-bit float"/>
            <cvParam cvRef="MS" accession="MS:1000576" name="no compression"/>
            <cvParam cvRef="MS" accession="MS:1000617" name="wavelength array" unitAccession="UO:0000018" unitName="nanometer"/>
            <binary>{wb64}</binary>
          </binaryDataArray>
          <binaryDataArray encodedLength="{}">
            <cvParam cvRef="MS" accession="MS:1000521" name="32-bit float"/>
            <cvParam cvRef="MS" accession="MS:1000576" name="no compression"/>
            <cvParam cvRef="MS" accession="MS:1000515" name="intensity array" unitCvRef="MS" unitAccession="MS:1000131" unitName="number of detector counts"/>
            <binary>{ib64}</binary>
          </binaryDataArray>
        </binaryDataArrayList>
      </spectrum>"#,
            wb64.len(),
            ib64.len()
        ));
    }
    let doc = format!(
        r#"<?xml version="1.0" encoding="UTF-8"?>
<mzML xmlns="http://psi.hupo.org/ms/mzml" version="1.1.0" id="pda-only-804">
  <run id="pda-only-804">
    <spectrumList count="3">{spectra_xml}
    </spectrumList>
  </run>
</mzML>"#
    );

    let limits = IoLimits::default();
    let run_bytes = OsiIndexedMzmlAdapter
        .parse_bytes_with_eics(doc.as_bytes(), &[], &limits)
        .expect("parse_bytes_with_eics on MS:1000804-only mzML");

    let tmp_path = std::env::temp_dir().join("chromsmith_test_pda804_only.mzML");
    std::fs::write(&tmp_path, doc.as_bytes()).unwrap();
    let run_file = OsiIndexedMzmlAdapter
        .parse_file(&tmp_path, &[], &limits)
        .expect("parse_file on MS:1000804-only mzML");
    let _ = std::fs::remove_file(&tmp_path);

    // Exact parity: both return 1 PDA channel (no bogus TIC_streamed!) with detector counts unit
    assert_eq!(run_bytes.channels.len(), 1);
    assert_eq!(run_file.channels.len(), 1);
    assert_eq!(run_bytes.channels[0].id, "pda_3d");
    assert_eq!(run_file.channels[0].id, "pda_3d");
    assert_eq!(run_file.channels[0].y_unit, "number of detector counts");
    assert_eq!(
        run_file.channels[0].pda.as_ref().unwrap().intensity_unit,
        "number of detector counts"
    );
    assert_eq!(run_bytes.modality, Modality::AnalyticalHplc);
    assert_eq!(run_file.modality, Modality::AnalyticalHplc);
}

#[test]
fn tabular_dual_axis_and_stacked_tidy_csv_splits_cleanly() {
    let csv = concat!(
        "time,volume,rna,a280,a260\n",
        "0.0,0.00,noRNA,0.01,0.005\n",
        "1.0,0.50,noRNA,0.05,0.025\n",
        "2.0,1.00,noRNA,0.80,0.400\n",
        "3.0,1.50,noRNA,0.04,0.020\n",
        "4.0,2.00,noRNA,0.01,0.005\n",
        "0.0,0.00,plusRNA,0.01,0.008\n",
        "1.0,0.50,plusRNA,0.06,0.090\n",
        "2.0,1.00,plusRNA,0.90,1.350\n",
        "3.0,1.50,plusRNA,0.05,0.075\n",
        "4.0,2.00,plusRNA,0.01,0.008\n",
    );
    let run = parse_tabular_chromatogram(csv.as_bytes(), "tidy-sec", &IoLimits::default()).unwrap();
    // 2 groups x 3 numeric cols (volume, a280, a260) = 6 channels
    assert_eq!(run.channels.len(), 6);
    // `volume` must NEVER default to UvAbsorbance
    let vol_ch = run.channels.iter().find(|c| c.name.starts_with("volume")).unwrap();
    assert!(matches!(vol_ch.kind, ChannelKind::Other { .. }));
    // Primary signal channel must be `a280 [noRNA]` with strictly increasing x
    let prim = run.primary_signal_channel().unwrap();
    assert!(prim.name.starts_with("a280"));
    assert_eq!(prim.x.len(), 5);
    assert!(prim.x.windows(2).all(|w| w[1] > w[0]));
    // Split note recorded in events
    assert!(run.events.iter().any(|e| e.label.contains("noRNA") && e.label.contains("plusRNA")));
}

#[test]
fn andi_cdf_single_record_short_unpadded_fillvalue_and_truncated_oom_guard() {
    fn pad4(v: &mut Vec<u8>) {
        while !v.len().is_multiple_of(4) {
            v.push(0);
        }
    }
    fn w_str(v: &mut Vec<u8>, s: &str) {
        v.extend_from_slice(&(s.len() as u32).to_be_bytes());
        v.extend_from_slice(s.as_bytes());
        pad4(v);
    }

    // Build a NetCDF-3 file with a SINGLE NC_SHORT record variable `ordinate_values`
    // (unpadded 2-byte record stride!), _FillValue = -999, scale_factor = 2.0, add_offset = 100.0
    let mut hdr = Vec::new();
    hdr.extend_from_slice(b"CDF\x01");
    hdr.extend_from_slice(&3u32.to_be_bytes()); // numrecs = 3
    hdr.extend_from_slice(&10u32.to_be_bytes());
    hdr.extend_from_slice(&1u32.to_be_bytes());
    w_str(&mut hdr, "point_number");
    hdr.extend_from_slice(&0u32.to_be_bytes()); // unlimited!
    hdr.extend_from_slice(&0u32.to_be_bytes());
    hdr.extend_from_slice(&0u32.to_be_bytes());
    hdr.extend_from_slice(&11u32.to_be_bytes());
    hdr.extend_from_slice(&1u32.to_be_bytes());

    w_str(&mut hdr, "ordinate_values");
    hdr.extend_from_slice(&1u32.to_be_bytes());
    hdr.extend_from_slice(&0u32.to_be_bytes());
    hdr.extend_from_slice(&12u32.to_be_bytes());
    hdr.extend_from_slice(&3u32.to_be_bytes());
    w_str(&mut hdr, "_FillValue");
    hdr.extend_from_slice(&3u32.to_be_bytes()); // NC_SHORT
    hdr.extend_from_slice(&1u32.to_be_bytes());
    hdr.extend_from_slice(&(-999i16).to_be_bytes());
    pad4(&mut hdr);
    w_str(&mut hdr, "scale_factor");
    hdr.extend_from_slice(&6u32.to_be_bytes());
    hdr.extend_from_slice(&1u32.to_be_bytes());
    hdr.extend_from_slice(&2.0_f64.to_be_bytes());
    w_str(&mut hdr, "add_offset");
    hdr.extend_from_slice(&6u32.to_be_bytes());
    hdr.extend_from_slice(&1u32.to_be_bytes());
    hdr.extend_from_slice(&100.0_f64.to_be_bytes());
    hdr.extend_from_slice(&3u32.to_be_bytes()); // NC_SHORT
    hdr.extend_from_slice(&4u32.to_be_bytes()); // header vsize padded to 4, but single record var is unpadded 2B on disk!
    let pos0 = hdr.len();
    hdr.extend_from_slice(&0u32.to_be_bytes());

    let data_base = hdr.len() as u32;
    hdr[pos0..pos0 + 4].copy_from_slice(&data_base.to_be_bytes());
    // 3 packed 2-byte shorts (6 bytes total): 10, -999 (_FillValue), 20
    hdr.extend_from_slice(&10i16.to_be_bytes());
    hdr.extend_from_slice(&(-999i16).to_be_bytes());
    hdr.extend_from_slice(&20i16.to_be_bytes());

    let parsed = AndiChromCdf::parse_bytes(&hdr, &IoLimits::default()).unwrap();
    // 10*2+100 = 120; _FillValue stays EXACTLY 0.0 (NOT 100.0!); 20*2+100 = 140
    assert_eq!(parsed.run.channels[0].y, vec![120.0, 0.0, 140.0]);

    // Now forge numrecs = 5_000_000 on this tiny file -> must reject cleanly as TruncatedInput without OOM!
    let mut bad = hdr.clone();
    bad[4..8].copy_from_slice(&5_000_000u32.to_be_bytes());
    let err = AndiChromCdf::parse_bytes(&bad, &IoLimits::default()).unwrap_err();
    assert!(matches!(err, ChromIoError::TruncatedInput(_)), "got {err:?}");
}

#[test]
fn cfb_directory_cycle_returns_cycle_error_and_nrbf_bad_layout_rejected() {
    // 1. CFB directory cycle: root -> child 1 -> left_sibling 1 (self-cycle)
    let mut cfb = chrom_io::legacy_res::write_cfb_v3(&[("Metadata".into(), b"{}".to_vec())]).unwrap();
    // Locate first_dir_sector from header [48..52]
    let dir_sid = u32::from_le_bytes(cfb[48..52].try_into().unwrap()) as usize;
    let dir_off = (1 + dir_sid) * 512;
    // Root Entry child_id = 1
    cfb[dir_off + 76..dir_off + 80].copy_from_slice(&1u32.to_le_bytes());
    // Dir entry 1 left_sibling = 1 (self-cycle!)
    cfb[dir_off + 128 + 68..dir_off + 128 + 72].copy_from_slice(&1u32.to_le_bytes());
    let err = LegacyResCompound::read_cfb_streams(&cfb, &IoLimits::default()).unwrap_err();
    assert!(matches!(err, ChromIoError::CfbCycleDetected { .. }), "got {err:?}");

    // 2. NRBF magic with unsupported record layout (0x05 instead of 0x0F) must return InvalidArchive
    let bad_nrbf = vec![
        0x00, 0x01, 0x00, 0x00, 0x00, 0xFF, 0xFF, 0xFF, 0xFF, 0x01, 0x00, 0x00, 0x00, 0x00, 0x00,
        0x00, 0x00, 0x05, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    ];
    let nested = write_zip_entries(&[
        ZipEntryInput {
            name: "CoordinateData.Volumes".into(),
            data: bad_nrbf.clone(),
            compress: false,
        },
        ZipEntryInput {
            name: "CoordinateData.Amplitudes".into(),
            data: bad_nrbf,
            compress: false,
        },
    ])
    .unwrap();
    let xml = r#"<?xml version="1.0" encoding="utf-8"?><Chromatogram><Curves><Curve><Name>UV</Name><CurvePoints><CurvePoint><BinaryCurvePointsFileName>c1</BinaryCurvePointsFileName></CurvePoint></CurvePoints></Curve></Curves></Chromatogram>"#;
    let outer = write_zip_entries(&[
        ZipEntryInput { name: "Chrom.1.Xml".into(), data: xml.as_bytes().to_vec(), compress: false },
        ZipEntryInput { name: "c1".into(), data: nested, compress: false },
    ])
    .unwrap();
    let err2 = PurificationZipArchive::parse_bytes(&outer, &IoLimits::default()).unwrap_err();
    assert!(matches!(err2, ChromIoError::InvalidArchive(_)), "got {err2:?}");

    // 3. Multi-chromatogram FPLC ZIP extracts curves from ALL <Chromatogram> XML manifests
    let raw_xy: Vec<u8> = [0.0_f32, 1.0, 2.0].iter().flat_map(|v| v.to_le_bytes()).collect();
    let c1_zip = write_zip_entries(&[
        ZipEntryInput { name: "CoordinateData.Volumes".into(), data: raw_xy.clone(), compress: false },
        ZipEntryInput { name: "CoordinateData.Amplitudes".into(), data: raw_xy.clone(), compress: false },
    ])
    .unwrap();
    let c2_zip = write_zip_entries(&[
        ZipEntryInput { name: "CoordinateData.Volumes".into(), data: raw_xy.clone(), compress: false },
        ZipEntryInput { name: "CoordinateData.Amplitudes".into(), data: raw_xy, compress: false },
    ])
    .unwrap();
    let xml1 = r#"<?xml version="1.0" encoding="utf-8"?><Chromatogram><ChromatogramName>Chrom.1</ChromatogramName><Curves><Curve CurveDataType="UV"><Name>UV 1_280</Name><CurvePoints><CurvePoint><BinaryCurvePointsFileName>c1</BinaryCurvePointsFileName></CurvePoint></CurvePoints></Curve></Curves></Chromatogram>"#;
    let xml2 = r#"<?xml version="1.0" encoding="utf-8"?><Chromatogram><ChromatogramName>Column Performance Test</ChromatogramName><Curves><Curve CurveDataType="Conductivity"><Name>Cond</Name><CurvePoints><CurvePoint><BinaryCurvePointsFileName>c2</BinaryCurvePointsFileName></CurvePoint></CurvePoints></Curve></Curves></Chromatogram>"#;
    let multi = write_zip_entries(&[
        ZipEntryInput { name: "Chrom.1.Xml".into(), data: xml1.as_bytes().to_vec(), compress: false },
        ZipEntryInput { name: "Column Performance Test.Xml".into(), data: xml2.as_bytes().to_vec(), compress: false },
        ZipEntryInput { name: "c1".into(), data: c1_zip, compress: false },
        ZipEntryInput { name: "c2".into(), data: c2_zip, compress: false },
    ])
    .unwrap();
    let run_multi = PurificationZipArchive::parse_bytes(&multi, &IoLimits::default()).unwrap();
    assert_eq!(run_multi.channels.len(), 2, "must extract curves from ALL <Chromatogram> XMLs");
}

#[test]
fn cdf_non_leading_unlimited_dim_dos_rejected_fast() {
    use std::time::Instant;

    // Crafted 104-byte NetCDF-3 file with dim_ids = [0, 0] (unlimited dim in non-leading slot)
    // and numrecs = 50_000_000: previously bypassed element cap and spun 4.4s+ in record loop.
    let mut buf = Vec::new();
    buf.extend_from_slice(b"CDF\x01");
    buf.extend_from_slice(&50_000_000u32.to_be_bytes()); // numrecs
    buf.extend_from_slice(&10u32.to_be_bytes()); // NC_DIMENSION
    buf.extend_from_slice(&1u32.to_be_bytes()); // 1 dim
    buf.extend_from_slice(&4u32.to_be_bytes());
    buf.extend_from_slice(b"recs");
    buf.extend_from_slice(&0u32.to_be_bytes()); // unlimited (len == 0)
    buf.extend_from_slice(&0u32.to_be_bytes()); // gattrs absent
    buf.extend_from_slice(&0u32.to_be_bytes());
    buf.extend_from_slice(&11u32.to_be_bytes()); // NC_VARIABLE
    buf.extend_from_slice(&1u32.to_be_bytes()); // 1 var
    buf.extend_from_slice(&15u32.to_be_bytes()); // "ordinate_values"
    buf.extend_from_slice(b"ordinate_values\0");
    buf.extend_from_slice(&2u32.to_be_bytes()); // rank = 2
    buf.extend_from_slice(&0u32.to_be_bytes()); // dim 0 (unlimited)
    buf.extend_from_slice(&0u32.to_be_bytes()); // dim 0 again (INVALID non-leading unlimited!)
    buf.extend_from_slice(&0u32.to_be_bytes()); // vattrs absent
    buf.extend_from_slice(&0u32.to_be_bytes());
    buf.extend_from_slice(&5u32.to_be_bytes()); // NC_FLOAT
    buf.extend_from_slice(&0u32.to_be_bytes()); // vsize = 0
    buf.extend_from_slice(&104u32.to_be_bytes()); // begin

    let t0 = Instant::now();
    let err = AndiChromCdf::parse_bytes(&buf, &IoLimits::default()).unwrap_err();
    let elapsed_ms = t0.elapsed().as_millis();
    assert!(
        matches!(err, ChromIoError::InvalidNetCdf(_)),
        "expected InvalidNetCdf, got {err:?}"
    );
    assert!(
        elapsed_ms < 50,
        "NetCDF-3 non-leading unlimited dim took {elapsed_ms} ms (>= 50 ms DoS threshold)"
    );
}
