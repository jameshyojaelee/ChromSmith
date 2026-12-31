#![forbid(unsafe_code)]

use std::fmt::Write as _;

use base64::Engine as _;
use base64::engine::general_purpose::STANDARD as BASE64;
use chrom_io::{
    ChromIoError, IoLimits, MzmlAdapter, OsiIndexedMzmlAdapter, analyze_formula_and_match_spectrum,
    contains_zstd_cv_param, shuffle_bytes, transcode_zstd_mzml_if_needed, unshuffle_bytes,
};
use chrom_model::ChannelKind;
use osi_ms_core::{
    encode_numpress_linear, encode_numpress_pic, encode_numpress_slof, optimal_linear_fixed_point,
    optimal_slof_fixed_point,
};
use ruzstd::encoding::{CompressionLevel, compress_to_vec};

fn zstd_b64(raw: &[u8]) -> String {
    let comp = compress_to_vec(raw, CompressionLevel::Fastest);
    BASE64.encode(comp)
}

fn build_zstd_spectrum_mzml(
    mz_cv_acc: &str,
    mz_type_acc: &str,
    mz_b64: &str,
    int_cv_acc: &str,
    int_type_acc: &str,
    int_b64: &str,
    n_pts: usize,
) -> Vec<u8> {
    let mut xml = String::new();
    let _ = writeln!(
        &mut xml,
        r#"<?xml version="1.0" encoding="UTF-8"?>
<mzML xmlns="http://psi.hupo.org/ms/mzml" version="1.1.0" id="zstd-test-run">
  <run id="zstd-test-run">
    <spectrumList count="1">
      <spectrum index="0" id="scan=1" defaultArrayLength="{n_pts}">
        <cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="1"/>
        <cvParam cvRef="MS" accession="MS:1000130" name="positive scan"/>
        <cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum"/>
        <scanList count="1"><scan>
          <cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="90.0" unitAccession="UO:0000010" unitName="second"/>
        </scan></scanList>
        <binaryDataArrayList count="2">
          <binaryDataArray encodedLength="{}">
            {mz_type_acc}
            <cvParam cvRef="MS" accession="{mz_cv_acc}" name="zstd"/>
            <cvParam cvRef="MS" accession="MS:1000514" name="m/z array"/>
            <binary>{mz_b64}</binary>
          </binaryDataArray>
          <binaryDataArray encodedLength="{}">
            {int_type_acc}
            <cvParam cvRef="MS" accession="{int_cv_acc}" name="zstd"/>
            <cvParam cvRef="MS" accession="MS:1000515" name="intensity array"/>
            <binary>{int_b64}</binary>
          </binaryDataArray>
        </binaryDataArrayList>
      </spectrum>
    </spectrumList>
  </run>
</mzML>"#,
        mz_b64.len(),
        int_b64.len()
    );
    xml.into_bytes()
}

#[test]
fn zstd_plain_and_byte_shuffled_roundtrip_and_fast_path() {
    let mzs = [195.0877_f64, 196.0906, 197.0928, 300.1234, 524.2651];
    let ints = [100_000.0_f32, 10_320.0, 910.0, 4_500.0, 82_100.0];

    let mut mz_raw = Vec::new();
    for &v in &mzs {
        mz_raw.extend_from_slice(&v.to_le_bytes());
    }
    let mz_shuf = shuffle_bytes(&mz_raw, 8).expect("shuffle 64-bit");
    assert_eq!(unshuffle_bytes(&mz_shuf, 8).unwrap(), mz_raw);

    let mut int_raw = Vec::new();
    for &v in &ints {
        int_raw.extend_from_slice(&v.to_le_bytes());
    }

    let doc = build_zstd_spectrum_mzml(
        "MS:1003781",
        r#"<cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/>"#,
        &zstd_b64(&mz_shuf),
        "MS:1003780",
        r#"<cvParam cvRef="MS" accession="MS:1000521" name="32-bit float"/>"#,
        &zstd_b64(&int_raw),
        mzs.len(),
    );
    assert!(contains_zstd_cv_param(&doc));

    let limits = IoLimits::default();
    let run = OsiIndexedMzmlAdapter
        .parse_mzml(&doc, &limits)
        .expect("parse Zstd mzML");
    assert_eq!(run.id, "zstd-test-run");
    assert_eq!(run.channels.len(), 1);
    let expected_tic: f64 = ints.iter().map(|&v| v as f64).sum();
    assert!((run.channels[0].y[0] - expected_tic).abs() < 1e-3);
    assert!((run.channels[0].x[0] - 1.5).abs() < 1e-9);

    // Spectrum decode matches exact floats bit-for-bit
    let spec = OsiIndexedMzmlAdapter
        .read_ms_spectrum_from_bytes(&doc, 0, 8000, &limits)
        .expect("read Zstd spectrum");
    assert_eq!(spec.total_peaks, mzs.len());
    assert!(!spec.truncated);
    for (a, b) in spec.mz.iter().zip(mzs.iter()) {
        assert_eq!(a.to_bits(), b.to_bits());
    }
    for (a, b) in spec.intensities.iter().zip(ints.iter()) {
        assert!((*a - (*b as f64)).abs() < 1e-6);
    }

    // Dynamic EIC extraction on Zstd mzML
    let eic = OsiIndexedMzmlAdapter
        .extract_eic_channel_from_bytes(&doc, 195.0877, 10.0, &limits)
        .expect("extract EIC from Zstd mzML");
    assert!(matches!(eic.kind, ChannelKind::Eic { .. }));
    assert_eq!(eic.x.len(), 1);
    assert!((eic.y[0] - 100_000.0).abs() < 1e-3);

    // Non-Zstd fast path returns None with zero transcoding
    assert!(!contains_zstd_cv_param(b"<mzML><run id=\"x\"/></mzML>"));
    assert!(
        transcode_zstd_mzml_if_needed(b"<mzML><run id=\"x\"/></mzML>", &limits)
            .unwrap()
            .is_none()
    );
}

#[test]
fn zstd_numpress_linear_pic_slof_roundtrip() {
    let mzs = [200.1000_f64, 300.2000, 400.3000, 500.4000];
    let ints_pic = [120.0_f64, 8500.0, 420.0, 99_000.0];
    let ints_slof = [120.0_f64, 8500.0, 420.0, 99_000.0];

    let fp_lin = optimal_linear_fixed_point(&mzs);
    let mz_nump = encode_numpress_linear(&mzs, fp_lin).expect("numpress linear");
    let pic_nump = encode_numpress_pic(&ints_pic).expect("numpress pic");
    let fp_slof = optimal_slof_fixed_point(&ints_slof);
    let slof_nump = encode_numpress_slof(&ints_slof, fp_slof).expect("numpress slof");

    let limits = IoLimits::default();

    // MS:1003783 (Numpress Linear + Zstd) + MS:1003784 (Numpress PIC + Zstd)
    let doc_pic = build_zstd_spectrum_mzml(
        "MS:1003783",
        "",
        &zstd_b64(&mz_nump),
        "MS:1003784",
        "",
        &zstd_b64(&pic_nump),
        mzs.len(),
    );
    let spec_pic = OsiIndexedMzmlAdapter
        .read_ms_spectrum_from_bytes(&doc_pic, 0, 8000, &limits)
        .expect("decode MS:1003783 + MS:1003784");
    for (a, b) in spec_pic.mz.iter().zip(mzs.iter()) {
        assert!((a - b).abs() < 1e-4, "mz mismatch {a} vs {b}");
    }
    for (a, b) in spec_pic.intensities.iter().zip(ints_pic.iter()) {
        assert!((a - b).abs() <= 1.0, "pic intensity mismatch {a} vs {b}");
    }

    // MS:1003783 (Numpress Linear + Zstd) + MS:1003785 (Numpress SLOF + Zstd)
    let doc_slof = build_zstd_spectrum_mzml(
        "MS:1003783",
        "",
        &zstd_b64(&mz_nump),
        "MS:1003785",
        "",
        &zstd_b64(&slof_nump),
        mzs.len(),
    );
    let spec_slof = OsiIndexedMzmlAdapter
        .read_ms_spectrum_from_bytes(&doc_slof, 0, 8000, &limits)
        .expect("decode MS:1003783 + MS:1003785");
    for (a, b) in spec_slof.intensities.iter().zip(ints_slof.iter()) {
        assert!(
            (a - b).abs() / b.max(1.0) < 1e-3,
            "slof intensity mismatch {a} vs {b}"
        );
    }
}

#[test]
fn zstd_bomb_bad_alignment_and_dictionary_rejected_cleanly() {
    // 1. Decompression bomb (512 KiB of zeros compresses to < 100 bytes -> huge ratio & size cap)
    let bomb_raw = vec![0u8; 512 * 1024];
    let bomb_b64 = zstd_b64(&bomb_raw);
    let bomb_doc = build_zstd_spectrum_mzml(
        "MS:1003780",
        r#"<cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/>"#,
        &bomb_b64,
        "MS:1003780",
        r#"<cvParam cvRef="MS" accession="MS:1000521" name="32-bit float"/>"#,
        &zstd_b64(&[0u8; 8]),
        1,
    );
    let tight_limits = IoLimits {
        max_uncompressed_bytes: 128 * 1024,
        max_compression_ratio: 50.0,
        ..IoLimits::default()
    };
    let err = transcode_zstd_mzml_if_needed(&bomb_doc, &tight_limits).unwrap_err();
    assert!(
        matches!(err, ChromIoError::DecompressionBomb(_)),
        "expected DecompressionBomb, got {err:?}"
    );

    // Ratio bomb even under high uncompressed limit
    let ratio_limits = IoLimits {
        max_uncompressed_bytes: 16 * 1024 * 1024,
        max_compression_ratio: 50.0,
        ..IoLimits::default()
    };
    let err_ratio = transcode_zstd_mzml_if_needed(&bomb_doc, &ratio_limits).unwrap_err();
    assert!(
        matches!(err_ratio, ChromIoError::DecompressionBomb(_)),
        "expected ratio DecompressionBomb, got {err_ratio:?}"
    );

    // 2. MS:1003781 invalid element-width alignment (13 bytes not divisible by 8)
    let bad_align_doc = build_zstd_spectrum_mzml(
        "MS:1003781",
        r#"<cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/>"#,
        &zstd_b64(&[1u8; 13]),
        "MS:1003780",
        r#"<cvParam cvRef="MS" accession="MS:1000521" name="32-bit float"/>"#,
        &zstd_b64(&[0u8; 4]),
        1,
    );
    let err_align = transcode_zstd_mzml_if_needed(&bad_align_doc, &IoLimits::default()).unwrap_err();
    assert!(
        matches!(err_align, ChromIoError::InvalidXml(ref s) if s.contains("not divisible")),
        "expected alignment InvalidXml, got {err_align:?}"
    );

    // 3. MS:1003782 dictionary-encoded zstd clean error
    let dict_doc = build_zstd_spectrum_mzml(
        "MS:1003782",
        r#"<cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/>"#,
        &zstd_b64(&[0u8; 8]),
        "MS:1003780",
        r#"<cvParam cvRef="MS" accession="MS:1000521" name="32-bit float"/>"#,
        &zstd_b64(&[0u8; 4]),
        1,
    );
    let err_dict = transcode_zstd_mzml_if_needed(&dict_doc, &IoLimits::default()).unwrap_err();
    assert!(
        matches!(err_dict, ChromIoError::InvalidXml(ref s) if s.contains("MS:1003782")),
        "expected MS:1003782 InvalidXml, got {err_dict:?}"
    );
}

#[test]
fn ms_scan_listing_ms2_metadata_truncation_and_formula_hrms_matching() {
    // Build a multi-spectrum mzML containing:
    // - index 0: MS1 centroid scan (RT 120 sec = 2.0 min, Caffeine [M+H]+ exact envelope + distractors)
    // - index 1: PDA MS:1000806 absorption spectrum (MUST be skipped by list_ms_scans!)
    // - index 2: MS2 centroid scan (RT 2.05 min, precursor 195.0877, iso 195.09, CE 30 eV)
    let caff = analyze_formula_and_match_spectrum("C8H10N4O2", Some("[M+H]+"), None, 10.0)
        .expect("caffeine formula report");
    assert_eq!(caff.normalized_hill, "C8H10N4O2");
    assert!(caff.adducts.iter().any(|a| a.name == "[M+H]+"));
    assert!(caff.adducts.iter().any(|a| a.name == "[M+Na]+"));
    assert!(caff.adducts.iter().any(|a| a.name == "[M+NH4]+"));
    assert!(caff.adducts.iter().any(|a| a.name == "[M+K]+"));
    assert!(caff.adducts.iter().any(|a| a.name == "[M+2H]2+"));
    assert!(caff.adducts.iter().any(|a| a.name == "[M-H]-"));
    assert!(caff.adducts.iter().any(|a| a.name == "[M+Cl]-"));
    assert!(caff.adducts.iter().any(|a| a.name == "[M+HCOO]-"));
    assert!(caff.adducts.iter().any(|a| a.name == "[M-2H]2-"));

    // Verify [M+Cl]- has characteristic ~32% M+2 chlorine isotope peak
    let cl_rep = analyze_formula_and_match_spectrum("C8H10N4O2", Some("[M+Cl]-"), None, 10.0)
        .expect("chlorine adduct");
    assert!(cl_rep.isotope_envelope.len() >= 3);
    assert!(
        cl_rep.isotope_envelope[2].1 > 28.0 && cl_rep.isotope_envelope[2].1 < 40.0,
        "expected ~32% 37Cl M+2 peak, got {:?}",
        cl_rep.isotope_envelope
    );

    let mut s0_mz = Vec::new();
    let mut s0_int = Vec::new();
    for &(m, r) in &caff.isotope_envelope {
        s0_mz.push(m);
        s0_int.push(r * 1000.0);
    }
    s0_mz.extend_from_slice(&[250.1, 310.2, 412.3]);
    s0_int.extend_from_slice(&[500.0, 200.0, 100.0]);

    let encode_f64 = |vals: &[f64]| -> String {
        let mut raw = Vec::with_capacity(vals.len() * 8);
        for &v in vals {
            raw.extend_from_slice(&v.to_le_bytes());
        }
        BASE64.encode(raw)
    };

    let s0_mz_b64 = encode_f64(&s0_mz);
    let s0_int_b64 = encode_f64(&s0_int);
    let pda_wl_b64 = encode_f64(&[220.0, 254.0, 280.0]);
    let pda_abs_b64 = encode_f64(&[0.1, 0.5, 0.2]);
    let s2_mz_b64 = encode_f64(&[110.0713, 138.0662, 195.0877]);
    let s2_int_b64 = encode_f64(&[45_000.0, 120_000.0, 22_000.0]);

    let xml = format!(
        r#"<?xml version="1.0" encoding="UTF-8"?>
<mzML xmlns="http://psi.hupo.org/ms/mzml" version="1.1.0" id="ms-inspect-test">
  <run id="ms-inspect-test">
    <spectrumList count="3">
      <spectrum index="0" id="scan=1" defaultArrayLength="{}">
        <cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="1"/>
        <cvParam cvRef="MS" accession="MS:1000130" name="positive scan"/>
        <cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum"/>
        <cvParam cvRef="MS" accession="MS:1000285" name="total ion current" value="112000"/>
        <cvParam cvRef="MS" accession="MS:1000504" name="base peak m/z" value="195.0877"/>
        <cvParam cvRef="MS" accession="MS:1000505" name="base peak intensity" value="100000"/>
        <scanList count="1"><scan>
          <cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="120.0" unitAccession="UO:0000010" unitName="second"/>
        </scan></scanList>
        <binaryDataArrayList count="2">
          <binaryDataArray encodedLength="{}">
            <cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/>
            <cvParam cvRef="MS" accession="MS:1000576" name="no compression"/>
            <cvParam cvRef="MS" accession="MS:1000514" name="m/z array"/>
            <binary>{s0_mz_b64}</binary>
          </binaryDataArray>
          <binaryDataArray encodedLength="{}">
            <cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/>
            <cvParam cvRef="MS" accession="MS:1000576" name="no compression"/>
            <cvParam cvRef="MS" accession="MS:1000515" name="intensity array"/>
            <binary>{s0_int_b64}</binary>
          </binaryDataArray>
        </binaryDataArrayList>
      </spectrum>
      <spectrum index="1" id="pda=1" defaultArrayLength="3">
        <cvParam cvRef="MS" accession="MS:1000806" name="absorption spectrum"/>
        <scanList count="1"><scan>
          <cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="2.0" unitAccession="UO:0000031" unitName="minute"/>
        </scan></scanList>
        <binaryDataArrayList count="2">
          <binaryDataArray encodedLength="{}">
            <cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/>
            <cvParam cvRef="MS" accession="MS:1000576" name="no compression"/>
            <cvParam cvRef="MS" accession="MS:1000617" name="wavelength array"/>
            <binary>{pda_wl_b64}</binary>
          </binaryDataArray>
          <binaryDataArray encodedLength="{}">
            <cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/>
            <cvParam cvRef="MS" accession="MS:1000576" name="no compression"/>
            <cvParam cvRef="MS" accession="MS:1000515" name="intensity array"/>
            <binary>{pda_abs_b64}</binary>
          </binaryDataArray>
        </binaryDataArrayList>
      </spectrum>
      <spectrum index="2" id="scan=2" defaultArrayLength="3">
        <cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="2"/>
        <cvParam cvRef="MS" accession="MS:1000130" name="positive scan"/>
        <cvParam cvRef="MS" accession="MS:1000127" name="centroid spectrum"/>
        <scanList count="1"><scan>
          <cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="2.05" unitAccession="UO:0000031" unitName="minute"/>
        </scan></scanList>
        <precursorList count="1"><precursor>
          <isolationWindow>
            <cvParam cvRef="MS" accession="MS:1000827" name="isolation window target m/z" value="195.09"/>
          </isolationWindow>
          <selectedIonList count="1"><selectedIon>
            <cvParam cvRef="MS" accession="MS:1000744" name="selected ion m/z" value="195.0877"/>
          </selectedIon></selectedIonList>
          <activation>
            <cvParam cvRef="MS" accession="MS:1000045" name="collision energy" value="30.0"/>
          </activation>
        </precursor></precursorList>
        <binaryDataArrayList count="2">
          <binaryDataArray encodedLength="{}">
            <cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/>
            <cvParam cvRef="MS" accession="MS:1000576" name="no compression"/>
            <cvParam cvRef="MS" accession="MS:1000514" name="m/z array"/>
            <binary>{s2_mz_b64}</binary>
          </binaryDataArray>
          <binaryDataArray encodedLength="{}">
            <cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/>
            <cvParam cvRef="MS" accession="MS:1000576" name="no compression"/>
            <cvParam cvRef="MS" accession="MS:1000515" name="intensity array"/>
            <binary>{s2_int_b64}</binary>
          </binaryDataArray>
        </binaryDataArrayList>
      </spectrum>
    </spectrumList>
  </run>
</mzML>"#,
        s0_mz.len(),
        s0_mz_b64.len(),
        s0_int_b64.len(),
        pda_wl_b64.len(),
        pda_abs_b64.len(),
        s2_mz_b64.len(),
        s2_int_b64.len(),
    );

    let limits = IoLimits::default();
    let scans = OsiIndexedMzmlAdapter
        .list_ms_scans_from_bytes(xml.as_bytes(), &limits)
        .expect("list MS scans");
    assert_eq!(scans.len(), 2, "PDA spectrum must be skipped");
    assert_eq!(scans[0].index, 0);
    assert_eq!(scans[0].ms_level, 1);
    assert!((scans[0].retention_time_min - 2.0).abs() < 1e-9);
    assert_eq!(scans[1].index, 2);
    assert_eq!(scans[1].ms_level, 2);
    assert_eq!(scans[1].precursor_mz, Some(195.0877));
    assert_eq!(scans[1].isolation_window_target_mz, Some(195.09));
    assert_eq!(scans[1].collision_energy_ev, Some(30.0));

    // Read full MS1 spectrum and match Caffeine formula
    let full_s0 = OsiIndexedMzmlAdapter
        .read_ms_spectrum_from_bytes(xml.as_bytes(), 0, 8000, &limits)
        .expect("read MS1 spectrum");
    assert!(!full_s0.truncated);
    let matched = analyze_formula_and_match_spectrum("C8H10N4O2", Some("[M+H]+"), Some(&full_s0), 5.0)
        .expect("HRMS match");
    let hrms = matched.hrms_match.expect("HRMS report present");
    assert!(hrms.passed, "expected HRMS match to pass: {:?}", hrms);
    assert!(hrms.isotope_cosine > 0.9999);
    assert!(hrms.monoisotopic_error_ppm.unwrap().abs() < 0.5);

    // Truncated read keeps top-2 peaks by intensity in ascending m/z order
    let trunc_s0 = OsiIndexedMzmlAdapter
        .read_ms_spectrum_from_bytes(xml.as_bytes(), 0, 2, &limits)
        .expect("read truncated spectrum");
    assert!(trunc_s0.truncated);
    assert_eq!(trunc_s0.mz.len(), 2);
    assert!(trunc_s0.mz[0] < trunc_s0.mz[1]);
    assert!((trunc_s0.mz[0] - caff.isotope_envelope[0].0).abs() < 1e-6);

    // Read MS2 spectrum with supplemented isolation target & collision energy
    let ms2 = OsiIndexedMzmlAdapter
        .read_ms_spectrum_from_bytes(xml.as_bytes(), 2, 8000, &limits)
        .expect("read MS2 spectrum");
    assert_eq!(ms2.header.ms_level, 2);
    assert_eq!(ms2.header.isolation_window_target_mz, Some(195.09));
    assert_eq!(ms2.header.collision_energy_ev, Some(30.0));

    // Invalid EIC params rejected cleanly
    assert!(
        OsiIndexedMzmlAdapter
            .extract_eic_channel_from_bytes(xml.as_bytes(), -5.0, 10.0, &limits)
            .is_err()
    );
    assert!(
        OsiIndexedMzmlAdapter
            .extract_eic_channel_from_bytes(xml.as_bytes(), 195.0877, 10_000.0, &limits)
            .is_err()
    );
}

#[test]
fn hrms_match_report_serde_contract_matches_desktop_dto() {
    let base = analyze_formula_and_match_spectrum("C8H10N4O2", Some("[M+H]+"), None, 10.0)
        .expect("formula report");
    let mz: Vec<f64> = base.isotope_envelope.iter().map(|&(m, _)| m).collect();
    let intensities: Vec<f64> = base.isotope_envelope.iter().map(|&(_, r)| r * 100.0).collect();
    let spec = chrom_io::MsSpectrumView {
        header: chrom_io::MsScanHeader {
            index: 0,
            id: "scan=1".into(),
            ms_level: 1,
            retention_time_min: 1.0,
            polarity: "positive".into(),
            representation: "centroid".into(),
            tic: intensities.iter().sum(),
            base_peak_mz: Some(mz[0]),
            base_peak_intensity: Some(intensities[0]),
            precursor_mz: None,
            isolation_window_target_mz: None,
            collision_energy_ev: None,
        },
        total_peaks: mz.len(),
        truncated: false,
        mz,
        intensities,
    };
    let report =
        analyze_formula_and_match_spectrum("C8H10N4O2", Some("[M+H]+"), Some(&spec), 10.0)
            .expect("matched report");
    let val = serde_json::to_value(&report).expect("serialize");
    let hrms = val.get("hrms_match").expect("hrms_match field").as_object().unwrap();
    let mut keys: Vec<&str> = hrms.keys().map(String::as_str).collect();
    keys.sort_unstable();
    assert_eq!(
        keys,
        vec![
            "isotope_cosine",
            "matched_peaks",
            "max_abs_error_ppm",
            "mean_abs_error_ppm",
            "monoisotopic_error_ppm",
            "passed",
            "peak_matches",
            "summary",
            "tolerance_ppm",
            "total_peaks",
        ]
    );
    let pk0 = hrms["peak_matches"][0].as_object().unwrap();
    let mut pk_keys: Vec<&str> = pk0.keys().map(String::as_str).collect();
    pk_keys.sort_unstable();
    assert_eq!(
        pk_keys,
        vec![
            "mass_error_mda",
            "mass_error_ppm",
            "observed_intensity",
            "observed_mz",
            "theoretical_intensity",
            "theoretical_mz",
        ]
    );
}

#[test]
fn zstd_transcoder_handles_multiline_param_group_and_self_closing_bda() {
    let mzs = [100.0_f64, 200.0_f64];
    let ints = [10.0_f32, 20.0_f32];
    let mut mz_raw = Vec::new();
    for v in mzs {
        mz_raw.extend_from_slice(&v.to_le_bytes());
    }
    let shuffled_mz = shuffle_bytes(&mz_raw, 8).unwrap();
    let mut int_raw = Vec::new();
    for v in ints {
        int_raw.extend_from_slice(&v.to_le_bytes());
    }
    let mz_b64 = zstd_b64(&shuffled_mz);
    let int_b64 = zstd_b64(&int_raw);

    let xml = format!(
        r#"<?xml version="1.0" encoding="UTF-8"?>
<mzML xmlns="http://psi.hupo.org/ms/mzml" version="1.1.0" id="zstd-xml-edge">
  <referenceableParamGroupList count="2">
    <referenceableParamGroup
      id="pg_zstd">
      <cvParam cvRef="MS" accession="MS:1003781" name="byte-shuffled zstd compression" value=""/>
    </referenceableParamGroup>
    <referenceableParamGroup
      id="pg_ms1">
      <cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="1"/>
    </referenceableParamGroup>
  </referenceableParamGroupList>
  <run id="zstd-xml-edge">
    <spectrumList count="1">
      <spectrum index="0" id="scan=1" defaultArrayLength="2">
        <referenceableParamGroupRef ref="pg_ms1"/>
        <scanList count="1"><scan>
          <cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="1.0" unitAccession="UO:0000031" unitName="minute"/>
        </scan></scanList>
        <binaryDataArrayList count="4">
          <binaryDataArray encodedLength="0"/>
          <binaryDataArray encodedLength="{}">
            <referenceableParamGroupRef ref="pg_zstd"/>
            <cvParam cvRef="MS" accession="MS:1000523" name="64-bit float"/>
            <cvParam cvRef="MS" accession="MS:1000514" name="m/z array"/>
            <binary>{mz_b64}</binary>
          </binaryDataArray>
          <binaryDataArray encodedLength="{}">
            <cvParam cvRef="MS" accession="MS:1003780" name="zstd compression"/>
            <cvParam cvRef="MS" accession="MS:1000521" name="32-bit float"/>
            <cvParam cvRef="MS" accession="MS:1000515" name="intensity array"/>
            <binary>{int_b64}</binary>
          </binaryDataArray>
          <binaryDataArray encodedLength="0"/>
        </binaryDataArrayList>
      </spectrum>
    </spectrumList>
  </run>
</mzML>"#,
        mz_b64.len(),
        int_b64.len(),
    );

    let limits = IoLimits::default();
    let transcoded = transcode_zstd_mzml_if_needed(xml.as_bytes(), &limits)
        .expect("transcode multiline paramGroup + self-closing bda")
        .expect("should transcode");
    let transcoded_str = std::str::from_utf8(&transcoded).unwrap();
    assert!(transcoded_str.contains(r#"<binaryDataArray encodedLength="0"/>"#));
    let bda_list = &transcoded_str[transcoded_str.find("<binaryDataArrayList").unwrap()..];
    assert!(
        !bda_list.contains("MS:1003781") && !bda_list.contains(r#"ref="pg_zstd""#),
        "transcoded binaryDataArrayList should not retain Zstd CV/ref: {bda_list}"
    );

    let scans = OsiIndexedMzmlAdapter
        .list_ms_scans_from_bytes(xml.as_bytes(), &limits)
        .expect("list_ms_scans multiline paramGroup");
    assert_eq!(scans.len(), 1);
    assert_eq!(scans[0].ms_level, 1);

    let spec = OsiIndexedMzmlAdapter
        .read_ms_spectrum_from_bytes(xml.as_bytes(), 0, 100, &limits)
        .expect("read_ms_spectrum multiline paramGroup + self-closing bda");
    assert_eq!(spec.mz, vec![100.0, 200.0]);
    assert_eq!(spec.intensities, vec![10.0, 20.0]);
}
