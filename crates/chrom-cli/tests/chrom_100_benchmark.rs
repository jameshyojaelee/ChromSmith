#![forbid(unsafe_code)]

use std::fmt::Write as _;
use std::fs;
use std::path::{Path, PathBuf};
use std::thread;
use std::time::Instant;

use chrom_dsp::{
    BaselineMethod, CalibrationLevel, CalibrationWeighting, ChromDspError, EmgParams,
    MethodConvention, PeakDetectionConfig, SecRegime, SeparationMode,
    analyze_chiral_ee, analyze_pda_homogeneity, analyze_sec_stress_overlay,
    apply_injection_zero_and_delay, compute_a260_a280_ratio, compute_baseline, compute_pool_yield,
    detect_and_integrate_peaks, erfcx, estimate_apparent_sec_mw, eval_emg, fit_calibration_curve,
    fit_emg_peak, normalize_to_cv, subtract_blank,
};
use chrom_engine::{
    CHROMSMITH_CLI_PORT, CHROMSMITH_DESKTOP_PORT, CHROMSMITH_URI_SCHEME, ChromSession,
    DemoDatasetId, MinMaxPyramid, demo_chiral_rider_butterfly, demo_his_sec_protein_purification,
    demo_igg_sec_6run_stress, demo_pda_coeluting_saturation, demo_wls_6point_calibration,
    export_figsmith_panel, export_pixelogy_gel_manifest, export_sigcurve_kinetics,
    import_pstash_construct, osi_app_v2_manifest,
};
use chrom_io::legacy_res::inject_cfb_fat_cycle;
use chrom_io::xml_guard::parse_xml_guarded;
use chrom_io::{
    AndiChromCdf, ChromIoError, ClosedVendorBridge, IoLimits, LegacyResCompound, MzmlAdapter,
    NativeWave1MzmlAdapter, PurificationZipArchive, SyntheticAndiCdfSpec, SyntheticLegacyCurve,
    SyntheticLegacyResSpec, SyntheticMzmlChrom, SyntheticZipCurve, SyntheticZipEncoding,
    SyntheticZipPurificationSpec, build_synthetic_legacy_res, build_synthetic_mzml,
    build_synthetic_purification_zip, parse_allotrope_asm, parse_tabular_chromatogram,
    write_synthetic_andi_cdf,
};
use chrom_model::{
    ArchiveLimits, AxisUnit, ChannelKind, ChromArchive, ChromChannel, ChromModelError, ChromRun,
    ColumnMetadata, DelayVolumeConfig, FractionMark, Modality, POSTURE_NOTICE, RunEvent,
    RunEventKind, SampleMetadata, TimeVolumeMap, ZipEntryInput, sha256_hex, write_zip_entries,
};
use chrom_render::{
    ChromRenderError, assert_svg_firewall_clean, export_osi_panel_svg, render_chiral_butterfly,
    render_chiral_butterfly_pdf, render_purification_figure_1a, render_purification_pdf,
    render_sec_overlay_pdf, render_sec_stress_overlay,
};
use serde::Serialize;

#[derive(Debug, Clone, Serialize)]
struct CaseRecord {
    id: String,
    category: usize,
    category_name: String,
    name: String,
    passed: bool,
    latency_us: u128,
    detail: String,
}

#[derive(Debug, Clone, Serialize)]
struct CategoryScore {
    category: usize,
    name: String,
    passed: usize,
    total: usize,
    latency_ms: f64,
}

#[derive(Debug, Clone, Serialize)]
struct Chrom100Report {
    suite: String,
    version: String,
    posture: String,
    total_cases: usize,
    passed_cases: usize,
    failed_cases: usize,
    total_latency_ms: f64,
    categories: Vec<CategoryScore>,
    cases: Vec<CaseRecord>,
}

const CAT_NAMES: [&str; 10] = [
    "Purification ZIP/.res & Dynamic Flow Integral + Injection Auto-Zero",
    "UV->Fraction Delay Volume, Pathlength/CV Hard-Refusal & Beer-Lambert Yield",
    "SEC K_av Apparent Globular MW + Void/Delayed Clamps + A260/A280 Buffer Guards",
    "Baselines (arPLS/AsLS/Blank) & Exponential Tangent Skim vs Perpendicular Drop",
    "Overflow-Proof erfcx EMG Fitting & Pharmacopeia Conventions",
    "Racemate-Verified Chiral %ee & QC Guardrails",
    "Multi-Run Biologics SEC Stress Overlay & Total Area Recovery Frit-Loss Catch",
    "3D PDA Spectral Homogeneity, >1.2 AU Saturation Guard & WLS Calibration",
    "ANDI-Chrom .cdf, Min-Max Pyramid, Vector SVG/PDF & OSI Handoffs",
    "Decompression-Bomb, Truncated CFB/ZIP/CDF, NaN/Inf, Zero-Flow & Closed-Vendor Security",
];

fn run_case<F>(
    records: &mut Vec<CaseRecord>,
    id: &str,
    cat: usize,
    name: &str,
    f: F,
) where
    F: FnOnce() -> Result<String, String>,
{
    let t0 = Instant::now();
    let res = f();
    let elapsed_us = t0.elapsed().as_micros();
    match res {
        Ok(detail) => records.push(CaseRecord {
            id: id.into(),
            category: cat,
            category_name: CAT_NAMES[cat - 1].into(),
            name: name.into(),
            passed: true,
            latency_us: elapsed_us,
            detail,
        }),
        Err(err) => records.push(CaseRecord {
            id: id.into(),
            category: cat,
            category_name: CAT_NAMES[cat - 1].into(),
            name: name.into(),
            passed: false,
            latency_us: elapsed_us,
            detail: format!("FAIL: {err}"),
        }),
    }
}

fn check(cond: bool, msg: impl Into<String>) -> Result<(), String> {
    if cond { Ok(()) } else { Err(msg.into()) }
}

fn make_simple_run(x: Vec<f64>, y: Vec<f64>, id: &str) -> ChromRun {
    let t0 = *x.first().unwrap_or(&0.0);
    let t1 = *x.last().unwrap_or(&10.0);
    ChromRun {
        id: id.into(),
        title: id.into(),
        raw_sha256: sha256_hex(id.as_bytes()),
        modality: Modality::AnalyticalHplc,
        channels: vec![ChromChannel {
            id: "uv254".into(),
            name: "UV 254 nm".into(),
            kind: ChannelKind::UvAbsorbance {
                wavelength_nm: 254.0,
            },
            x_unit: AxisUnit::Minutes,
            y_unit: "AU".into(),
            x,
            y,
            pda: None,
        }],
        fractions: Vec::new(),
        events: Vec::new(),
        time_volume_map: TimeVolumeMap::from_constant_flow(t0, t1.max(t0 + 1.0), 1.0, t0).unwrap(),
        delay_config: DelayVolumeConfig::default(),
        column: ColumnMetadata::default(),
        sample: SampleMetadata {
            sample_id: id.into(),
            name: id.into(),
            ..SampleMetadata::default()
        },
        posture_notice: POSTURE_NOTICE.into(),
        integration_overrides: None,
    }
}

#[test]
fn chrom_100_analytical_and_security_suite() {
    let suite_t0 = Instant::now();
    let mut records: Vec<CaseRecord> = Vec::with_capacity(100);
    let limits = IoLimits::default();

    // =========================================================================
    // CATEGORY 1 (C001..C010): Purification ZIP/.res & Dynamic Flow Integral + Injection Auto-Zero
    // =========================================================================
    run_case(&mut records, "C001", 1, "PurificationZipArchive f64le 6-channel + fractions", || {
        let demo = demo_his_sec_protein_purification();
        let curves: Vec<SyntheticZipCurve> = demo
            .run
            .channels
            .iter()
            .map(|c| SyntheticZipCurve {
                id: c.id.clone(),
                name: c.name.clone(),
                kind: c.kind.clone(),
                x_unit: c.x_unit,
                y_unit: c.y_unit.clone(),
                x: c.x.clone(),
                y: c.y.clone(),
                encoding: SyntheticZipEncoding::F64Le,
            })
            .collect();
        let spec = SyntheticZipPurificationSpec {
            run_id: "zip-f64-01".into(),
            title: "Purification ZIP f64".into(),
            curves,
            fractions: demo.run.fractions.clone(),
            events: demo.run.events.clone(),
            column: demo.run.column.clone(),
            delay_config: demo.run.delay_config,
            sample: demo.run.sample.clone(),
        };
        let bytes = build_synthetic_purification_zip(&spec).map_err(|e| e.to_string())?;
        let parsed = PurificationZipArchive::parse_bytes(&bytes, &limits).map_err(|e| e.to_string())?;
        check(parsed.channels.len() == 6, "expected 6 channels")?;
        check(parsed.fractions.len() == 48, "expected 48 fractions")?;
        check(parsed.injection_time_min() == Some(2.0), "injection time mismatch")?;
        Ok(format!("parsed {} bytes, 6 curves, 48 fractions", bytes.len()))
    });

    run_case(&mut records, "C002", 1, "PurificationZipArchive f32le binary precision", || {
        let x: Vec<f64> = (0..101).map(|i| i as f64 * 0.1).collect();
        let y: Vec<f64> = x.iter().map(|&t| (-0.5 * ((t - 5.0) / 0.4).powi(2)).exp()).collect();
        let spec = SyntheticZipPurificationSpec {
            run_id: "zip-f32-02".into(),
            title: "Purification ZIP f32".into(),
            curves: vec![SyntheticZipCurve {
                id: "uv280".into(),
                name: "UV 280".into(),
                kind: ChannelKind::UvAbsorbance { wavelength_nm: 280.0 },
                x_unit: AxisUnit::Minutes,
                y_unit: "AU".into(),
                x: x.clone(),
                y: y.clone(),
                encoding: SyntheticZipEncoding::F32Le,
            }],
            fractions: vec![],
            events: vec![RunEvent {
                kind: RunEventKind::Injection,
                label: "Inj".into(),
                time_min: Some(1.0),
                volume_ml: Some(0.0),
            }],
            column: ColumnMetadata::default(),
            delay_config: DelayVolumeConfig::default(),
            sample: SampleMetadata::default(),
        };
        let bytes = build_synthetic_purification_zip(&spec).map_err(|e| e.to_string())?;
        let parsed = PurificationZipArchive::parse_bytes(&bytes, &limits).map_err(|e| e.to_string())?;
        let max_err = parsed.channels[0]
            .y
            .iter()
            .zip(y.iter())
            .map(|(a, b)| (a - b).abs())
            .fold(0.0_f64, f64::max);
        check(max_err < 1e-5, format!("f32 error {max_err} too large"))?;
        Ok(format!("max f32le roundtrip error = {max_err:.2e}"))
    });

    run_case(&mut records, "C003", 1, "Dynamic pressure-throttled flow integral V(t)=int F dt", || {
        let times = [0.0, 2.0, 5.0, 8.0, 12.0];
        let flows = [1.0, 1.0, 0.4, 0.4, 1.0];
        let tv = TimeVolumeMap::from_flow_profile(&times, &flows, 2.0).map_err(|e| e.to_string())?;
        // [2..5]: avg 0.7 * 3 = 2.1; [5..8]: 0.4 * 3 = 1.2 -> 3.3; [8..12]: 0.7 * 4 = 2.8 -> 6.1
        let v12 = tv.time_to_volume_ml(12.0).map_err(|e| e.to_string())?;
        check((v12 - 6.1).abs() < 1e-12, format!("expected 6.1 mL, got {v12}"))?;
        // Contrast against naive constant 1.0 mL/min (which would erroneously say 10.0 mL!)
        check((10.0 - v12) > 3.8, "throttled integral must diverge from naive F*t")?;
        Ok(format!("throttled V(12) = {v12:.4} mL vs naive 10.0 mL"))
    });

    run_case(&mut records, "C004", 1, "Injection auto-zero maps t_inj -> 0.0 and pre-inj < 0", || {
        let tv = TimeVolumeMap::from_flow_profile(&[0.0, 2.5, 10.0], &[0.8, 0.8, 1.2], 2.5)
            .map_err(|e| e.to_string())?;
        let v_inj = tv.time_to_volume_ml(2.5).map_err(|e| e.to_string())?;
        let v_pre = tv.time_to_volume_ml(0.0).map_err(|e| e.to_string())?;
        check(v_inj.abs() < 1e-12, format!("V(t_inj) = {v_inj}"))?;
        check((v_pre + 2.0).abs() < 1e-12, format!("V(0) = {v_pre}, expected -2.0"))?;
        Ok(format!("V(t_inj)={v_inj:.1e}, V(0)={v_pre:.2} mL"))
    });

    run_case(&mut records, "C005", 1, "Monotonic volume_to_time_min exact quadratic inversion", || {
        let demo = demo_his_sec_protein_purification();
        let tv = &demo.run.time_volume_map;
        let mut max_err = 0.0_f64;
        for &t in &[0.5, 2.0, 6.7, 9.1, 13.4, 21.8, 29.5] {
            let v = tv.time_to_volume_ml(t).map_err(|e| e.to_string())?;
            let t_back = tv.volume_to_time_min(v).map_err(|e| e.to_string())?;
            max_err = max_err.max((t - t_back).abs());
        }
        check(max_err < 1e-9, format!("inverse error {max_err}"))?;
        Ok(format!("max round-trip error = {max_err:.2e} min"))
    });

    run_case(&mut records, "C006", 1, "TimeVolumeMap::with_injection_zero re-zeroing", || {
        let tv = TimeVolumeMap::from_constant_flow(0.0, 20.0, 1.5, 1.0).map_err(|e| e.to_string())?;
        let re = tv.with_injection_zero(4.0).map_err(|e| e.to_string())?;
        check(re.time_to_volume_ml(4.0).unwrap().abs() < 1e-12, "not zeroed at 4.0")?;
        check((re.time_to_volume_ml(6.0).unwrap() - 3.0).abs() < 1e-12, "wrong delta")?;
        Ok("re-zeroed cleanly from 1.0 to 4.0 min".into())
    });

    run_case(&mut records, "C007", 1, "LegacyResCompound OLE2/CFB v3 parse & stream extraction", || {
        let times: Vec<f64> = (0..120).map(|i| i as f64 * 0.2).collect();
        let uv: Vec<f64> = times.iter().map(|&t| 0.01 + 0.4 * (-0.5 * ((t - 10.0) / 0.8).powi(2)).exp()).collect();
        let flow: Vec<f64> = times.iter().map(|&t| if t > 4.0 && t < 8.0 { 0.6 } else { 1.0 }).collect();
        let spec = SyntheticLegacyResSpec {
            run_id: "res-cfb-01".into(),
            title: "Legacy CFB Purification".into(),
            injection_time_min: 1.5,
            curves: vec![
                SyntheticLegacyCurve {
                    stream_name: "UV_280".into(),
                    kind: ChannelKind::UvAbsorbance { wavelength_nm: 280.0 },
                    y_unit: "AU".into(),
                    times_min: times.clone(),
                    values: uv,
                },
                SyntheticLegacyCurve {
                    stream_name: "Flow".into(),
                    kind: ChannelKind::FlowRateMlMin,
                    y_unit: "mL/min".into(),
                    times_min: times,
                    values: flow,
                },
            ],
            fractions: vec![FractionMark {
                id: "A1".into(),
                label: "A1".into(),
                start_volume_ml: 2.0,
                end_volume_ml: 3.0,
                start_time_min: None,
                end_time_min: None,
                tube_index: 0,
            }],
            column: ColumnMetadata {
                column_volume_ml: Some(24.0),
                ..ColumnMetadata::default()
            },
        };
        let bytes = build_synthetic_legacy_res(&spec).map_err(|e| e.to_string())?;
        let parsed = LegacyResCompound::parse_bytes(&bytes, &limits).map_err(|e| e.to_string())?;
        check(parsed.channels.len() == 2, "expected 2 curves from CFB")?;
        check(parsed.fractions.len() == 1, "expected 1 fraction from CFB")?;
        check(parsed.time_volume_map.time_to_volume_ml(1.5).unwrap().abs() < 1e-12, "inj zero failed")?;
        Ok(format!("parsed {} byte CFB v3 .res archive", bytes.len()))
    });

    run_case(&mut records, "C008", 1, "Tabular TSV multi-column + fraction annotation importer", || {
        let tsv = "Volume_mL\tUV_280_AU\tCond_mS_cm\tPct_B\tFraction\n\
                   0.0\t0.01\t15.0\t5.0\tA1\n\
                   0.5\t0.15\t18.0\t15.0\tA1\n\
                   1.0\t0.42\t22.0\t30.0\tA2\n\
                   1.5\t0.08\t28.0\t45.0\tA2\n";
        let run = parse_tabular_chromatogram(tsv.as_bytes(), "TSV Import", &limits)
            .map_err(|e| e.to_string())?;
        check(run.channels.len() == 3, format!("expected 3 channels, got {}", run.channels.len()))?;
        check(run.fractions.len() == 2, format!("expected 2 fractions, got {}", run.fractions.len()))?;
        check(run.modality == Modality::Purification, "expected Purification modality")?;
        Ok("auto-detected TSV delimiter, 3 channels, 2 fractions".into())
    });

    run_case(&mut records, "C009", 1, "AllotropeAsm JSON chromatogram reader", || {
        let asm = serde_json::json!({
            "title": "ASM Analytical Test",
            "chromatogram data cube": {
                "cube-structure": {
                    "dimensions": [{"concept": "retention time", "unit": "min"}],
                    "measures": [{"concept": "absorbance 280 nm", "unit": "mAU"}]
                },
                "data": {
                    "dimensions": [[0.0, 1.0, 2.0, 3.0]],
                    "measures": [[1.2, 45.8, 12.4, 1.1]]
                }
            }
        });
        let bytes = serde_json::to_vec(&asm).unwrap();
        let run = parse_allotrope_asm(&bytes, &limits).map_err(|e| e.to_string())?;
        check(run.channels.len() == 1 && run.channels[0].y.len() == 4, "ASM points mismatch")?;
        Ok("parsed Allotrope ASM datacube cleanly".into())
    });

    run_case(&mut records, "C010", 1, ".chrom JSON & .chromz ZIP round-trip + SHA-256 tamper catch", || {
        let demo = demo_his_sec_protein_purification();
        let arch = ChromArchive::new(demo.run.clone(), "2026-12-25T22:00:00Z")
            .map_err(|e| e.to_string())?;
        let json = arch.to_chrom_json().map_err(|e| e.to_string())?;
        let back_json = ChromArchive::from_chrom_json(&json).map_err(|e| e.to_string())?;
        check(back_json.run.id == demo.run.id, ".chrom id mismatch")?;

        let chromz = arch.to_chromz_bytes().map_err(|e| e.to_string())?;
        let back_z = ChromArchive::from_chromz_bytes(&chromz, &ArchiveLimits::default())
            .map_err(|e| e.to_string())?;
        check(back_z.manifest.raw_sha256 == demo.run.raw_sha256, ".chromz sha mismatch")?;

        // Tamper test: modify raw_sha256 in JSON -> must fail verify()
        let tampered = json.replace(&demo.run.raw_sha256, &"0".repeat(64));
        // Only manifest or run changed if unique, so build explicitly mismatched archive
        let mut bad = arch.clone();
        bad.manifest.raw_sha256 = "f".repeat(64);
        check(bad.verify().is_err(), "tampered manifest must fail verify()")?;
        let _ = tampered;
        Ok(format!(".chromz size = {} bytes, SHA-256 verified", chromz.len()))
    });

    // =========================================================================
    // CATEGORY 2 (C011..C020): UV->Fraction Delay, Pathlength/CV Hard-Refusal & Beer-Lambert Yield
    // =========================================================================
    run_case(&mut records, "C011", 2, "normalize_to_cv hard-refuses None column_volume_ml", || {
        let col = ColumnMetadata::default();
        let err = normalize_to_cv(&[1.0, 2.0], &col).unwrap_err();
        check(err == ChromDspError::MissingColumnVolume, format!("unexpected err: {err}"))?;
        Ok("hard-refused None CV (never defaulted to 1.0)".into())
    });

    run_case(&mut records, "C012", 2, "normalize_to_cv hard-refuses <= 0 column_volume_ml", || {
        let col = ColumnMetadata {
            column_volume_ml: Some(0.0),
            ..ColumnMetadata::default()
        };
        let err = normalize_to_cv(&[1.0, 2.0], &col).unwrap_err();
        check(err == ChromDspError::MissingColumnVolume, format!("unexpected err: {err}"))?;
        Ok("hard-refused 0.0 mL CV".into())
    });

    run_case(&mut records, "C013", 2, "normalize_to_cv exact division by confirmed CV", || {
        let col = ColumnMetadata {
            column_volume_ml: Some(24.0),
            ..ColumnMetadata::default()
        };
        let cvs = normalize_to_cv(&[0.0, 12.0, 24.0, 36.0], &col).map_err(|e| e.to_string())?;
        check((cvs[1] - 0.5).abs() < 1e-12 && (cvs[3] - 1.5).abs() < 1e-12, "wrong CV scaling")?;
        Ok("24 mL column normalized exactly to [0.0, 0.5, 1.0, 1.5] CV".into())
    });

    run_case(&mut records, "C014", 2, "compute_pool_yield hard-refuses unconfirmed flow-cell pathlength", || {
        let mut demo = demo_his_sec_protein_purification();
        demo.run.column.flow_cell_pathlength_mm = None;
        let err = compute_pool_yield(&demo.run, &demo.recommended_pool_fractions, 0.45, None)
            .unwrap_err();
        check(err == ChromDspError::UnconfirmedFlowCellPathlength, format!("unexpected err: {err}"))?;
        Ok("hard-refused missing pathlength (never defaulted to 10.0 mm)".into())
    });

    run_case(&mut records, "C015", 2, "compute_pool_yield hard-refuses missing eps280 or MW", || {
        let mut demo = demo_his_sec_protein_purification();
        demo.run.column.extinction_coeff_m_inv_cm_inv = None;
        let err1 = compute_pool_yield(&demo.run, &demo.recommended_pool_fractions, 0.45, None)
            .unwrap_err();
        check(err1 == ChromDspError::MissingExtinctionCoeff, "expected MissingExtinctionCoeff")?;

        demo.run.column.extinction_coeff_m_inv_cm_inv = Some(54_200.0);
        demo.run.column.molecular_weight_da = None;
        let err2 = compute_pool_yield(&demo.run, &demo.recommended_pool_fractions, 0.45, None)
            .unwrap_err();
        check(err2 == ChromDspError::MissingMolecularWeight, "expected MissingMolecularWeight")?;
        Ok("hard-refused missing eps280 and missing MW".into())
    });

    run_case(&mut records, "C016", 2, "Beer-Lambert exact analytical yield recovery (2.0 mm cell)", || {
        // BSA-like: MW=66430 Da, eps=43824, path=2.0 mm (0.2 cm), exact c=1.0 mg/mL over 2.0 mL => mass = 2.000 mg
        let mw = 66_430.0_f64;
        let eps = 43_824.0_f64;
        let a_const = eps * 0.2 / mw; // absorbance for 1.0 mg/mL
        let v: Vec<f64> = (0..=200).map(|i| i as f64 * 0.05).collect(); // 0..10 mL
        let y: Vec<f64> = v.iter().map(|&x| if (4.0..=6.0).contains(&x) { a_const } else { 0.0 }).collect();
        let mut run = make_simple_run(v.clone(), y, "beer-lambert-exact");
        run.channels[0].kind = ChannelKind::UvAbsorbance { wavelength_nm: 280.0 };
        run.channels[0].x_unit = AxisUnit::Milliliters;
        run.column.flow_cell_pathlength_mm = Some(2.0);
        run.column.extinction_coeff_m_inv_cm_inv = Some(eps);
        run.column.molecular_weight_da = Some(mw);
        run.fractions = vec![FractionMark {
            id: "P1".into(),
            label: "P1".into(),
            start_volume_ml: 4.0,
            end_volume_ml: 6.0,
            start_time_min: None,
            end_time_min: None,
            tube_index: 0,
        }];
        let res = compute_pool_yield(&run, &["P1".into()], 0.0, Some(&vec![0.0; v.len()]))
            .map_err(|e| e.to_string())?;
        let rel_err = (res.protein_mass_mg - 2.0).abs() / 2.0;
        check(rel_err < 1e-4, format!("mass {} != 2.0 mg", res.protein_mass_mg))?;
        Ok(format!("recovered {:.6} mg vs 2.000000 mg exact", res.protein_mass_mg))
    });

    run_case(&mut records, "C017", 2, "Beer-Lambert pathlength scaling (2 mm vs 5 mm vs 10 mm)", || {
        let mut demo = demo_his_sec_protein_purification();
        demo.run.column.flow_cell_pathlength_mm = Some(2.0);
        let m2 = compute_pool_yield(&demo.run, &demo.recommended_pool_fractions, 0.45, None)
            .map_err(|e| e.to_string())?
            .protein_mass_mg;
        demo.run.column.flow_cell_pathlength_mm = Some(5.0);
        let m5 = compute_pool_yield(&demo.run, &demo.recommended_pool_fractions, 0.45, None)
            .map_err(|e| e.to_string())?
            .protein_mass_mg;
        demo.run.column.flow_cell_pathlength_mm = Some(10.0);
        let m10 = compute_pool_yield(&demo.run, &demo.recommended_pool_fractions, 0.45, None)
            .map_err(|e| e.to_string())?
            .protein_mass_mg;
        check(((m2 / m10) - 5.0).abs() < 1e-9, "2mm/10mm ratio must be 5.0")?;
        check(((m2 / m5) - 2.5).abs() < 1e-9, "2mm/5mm ratio must be 2.5")?;
        Ok(format!("m(2mm)={m2:.3} mg, m(5mm)={m5:.3} mg, m(10mm)={m10:.3} mg"))
    });

    run_case(&mut records, "C018", 2, "Interactive UV->Fraction delay shifts fraction UV windows", || {
        let demo = demo_his_sec_protein_purification();
        let v0 = apply_injection_zero_and_delay(&demo.run, 0.0).map_err(|e| e.to_string())?;
        let v45 = apply_injection_zero_and_delay(&demo.run, 0.45).map_err(|e| e.to_string())?;
        let f0 = &v0.fractions[0];
        let f45 = &v45.fractions[0];
        check(
            ((f0.uv_window_start_ml - f45.uv_window_start_ml) - 0.45).abs() < 1e-12,
            "UV window did not shift by exact 0.45 mL",
        )?;
        Ok(format!(
            "A1 UV start: {:.2} mL (0 delay) -> {:.2} mL (0.45 mL delay)",
            f0.uv_window_start_ml, f45.uv_window_start_ml
        ))
    });

    run_case(&mut records, "C019", 2, "Demo 1 monomer pool C1-C4 delay-compensated yield", || {
        let demo = demo_his_sec_protein_purification();
        let res = compute_pool_yield(&demo.run, &demo.recommended_pool_fractions, 0.45, None)
            .map_err(|e| e.to_string())?;
        check(
            res.protein_mass_mg > 4.5 && res.protein_mass_mg < 8.5,
            format!("unexpected demo pool mass: {} mg", res.protein_mass_mg),
        )?;
        check((res.pool_volume_ml - 2.0).abs() < 1e-6, "4 x 0.5 mL should equal 2.0 mL")?;
        Ok(format!(
            "C1-C4 yield = {:.2} mg ({:.2} mg/mL in {:.1} mL)",
            res.protein_mass_mg, res.mean_concentration_mg_ml, res.pool_volume_ml
        ))
    });

    run_case(&mut records, "C020", 2, "mAU unit scaling & >1.2 AU saturation warning in pool yield", || {
        let mut demo = demo_his_sec_protein_purification();
        let res_au = compute_pool_yield(&demo.run, &demo.recommended_pool_fractions, 0.45, None)
            .map_err(|e| e.to_string())?;
        // Scale UV280 to mAU (*1000) -> must yield identical mg!
        if let Some(ch) = demo.run.channels.iter_mut().find(|c| c.id == "uv280") {
            ch.y_unit = "mAU".into();
            for v in &mut ch.y {
                *v *= 1000.0;
            }
        }
        let res_mau = compute_pool_yield(&demo.run, &demo.recommended_pool_fractions, 0.45, None)
            .map_err(|e| e.to_string())?;
        check(
            (res_au.protein_mass_mg - res_mau.protein_mass_mg).abs() < 1e-6,
            "mAU scaling mismatch",
        )?;
        // Boost UV280 > 1.5 AU -> must emit saturation warning
        if let Some(ch) = demo.run.channels.iter_mut().find(|c| c.id == "uv280") {
            for v in &mut ch.y {
                *v *= 2.5;
            }
        }
        let res_sat = compute_pool_yield(&demo.run, &demo.recommended_pool_fractions, 0.45, None)
            .map_err(|e| e.to_string())?;
        check(
            res_sat.warnings.iter().any(|w| w.contains("1.2 AU")),
            "expected >1.2 AU saturation warning",
        )?;
        Ok("mAU identity verified and >1.2 AU saturation warning emitted".into())
    });

    // =========================================================================
    // CATEGORY 3 (C021..C030): SEC K_av Apparent Globular MW + Void/Delayed Clamps + A260/A280
    // =========================================================================
    run_case(&mut records, "C021", 3, "SEC K_av globular MW calibration + mandatory honest label", || {
        let demo = demo_his_sec_protein_purification();
        let est = estimate_apparent_sec_mw(14.35, 8.2, 21.6, &demo.sec_standards)
            .map_err(|e| e.to_string())?;
        check(
            est.label == "Apparent Globular MW (SEC-UV, Stokes-equivalent)",
            format!("wrong SEC label: {}", est.label),
        )?;
        check(est.regime == SecRegime::CalibratedGlobular, "expected CalibratedGlobular")?;
        let mw = est.apparent_mw_kda.ok_or("expected Some(mw)")?;
        check(mw > 38.0 && mw < 60.0, format!("apparent MW {mw} kDa outside expected ~48.5 kDa"))?;
        check(est.calibration_r_squared > 0.99, "R^2 too low")?;
        Ok(format!("{}: {mw:.1} kDa (K_av={:.3}, R2={:.4})", est.label, est.kav, est.calibration_r_squared))
    });

    run_case(&mut records, "C022", 3, "SEC hard-clamp K_av <= 0.02 -> VoidExcludedAggregate", || {
        let demo = demo_his_sec_protein_purification();
        let ve = 8.2 + 0.01 * (21.6 - 8.2);
        let est = estimate_apparent_sec_mw(ve, 8.2, 21.6, &demo.sec_standards)
            .map_err(|e| e.to_string())?;
        check(est.regime == SecRegime::VoidExcludedAggregate, "expected VoidExcludedAggregate")?;
        check(est.apparent_mw_kda.is_none(), "must NOT extrapolate MW in void")?;
        Ok(format!("K_av={:.3} clamped to VoidExcludedAggregate (MW=None)", est.kav))
    });

    run_case(&mut records, "C023", 3, "SEC hard-clamp negative K_av -> VoidExcludedAggregate", || {
        let demo = demo_his_sec_protein_purification();
        let est = estimate_apparent_sec_mw(7.8, 8.2, 21.6, &demo.sec_standards)
            .map_err(|e| e.to_string())?;
        check(est.regime == SecRegime::VoidExcludedAggregate && est.apparent_mw_kda.is_none(), "expected void clamp")?;
        Ok(format!("K_av={:.3} clamped to VoidExcludedAggregate", est.kav))
    });

    run_case(&mut records, "C024", 3, "SEC hard-clamp K_av > 1.02 -> DelayedElutionMatrixInteraction", || {
        let demo = demo_his_sec_protein_purification();
        let ve = 8.2 + 1.06 * (21.6 - 8.2);
        let est = estimate_apparent_sec_mw(ve, 8.2, 21.6, &demo.sec_standards)
            .map_err(|e| e.to_string())?;
        check(
            est.regime == SecRegime::DelayedElutionMatrixInteraction && est.apparent_mw_kda.is_none(),
            "expected DelayedElutionMatrixInteraction clamp",
        )?;
        Ok(format!("K_av={:.3} clamped to DelayedElutionMatrixInteraction (MW=None)", est.kav))
    });

    run_case(&mut records, "C025", 3, "SEC exact boundary K_av = 0.025 stays CalibratedGlobular", || {
        let demo = demo_his_sec_protein_purification();
        let ve = 8.2 + 0.025 * (21.6 - 8.2);
        let est = estimate_apparent_sec_mw(ve, 8.2, 21.6, &demo.sec_standards)
            .map_err(|e| e.to_string())?;
        check(est.regime == SecRegime::CalibratedGlobular && est.apparent_mw_kda.is_some(), "expected CalibratedGlobular")?;
        Ok(format!("K_av={:.3} -> {:.1} kDa", est.kav, est.apparent_mw_kda.unwrap()))
    });

    run_case(&mut records, "C026", 3, "Demo 1 monomer A260/A280 ~0.54 (clean protein)", || {
        let demo = demo_his_sec_protein_purification();
        let res = compute_a260_a280_ratio(&demo.run, 14.0, 16.0, 0.45).map_err(|e| e.to_string())?;
        check((res.ratio - 0.54).abs() < 0.04, format!("monomer ratio {} != ~0.54", res.ratio))?;
        check(!res.nucleic_acid_contamination_flag, "monomer must not flag NA contamination")?;
        Ok(format!("monomer A260/A280 = {:.3} (NA flag=false)", res.ratio))
    });

    run_case(&mut records, "C027", 3, "Demo 1 void aggregate A260/A280 ~1.86 (NA flag true)", || {
        let demo = demo_his_sec_protein_purification();
        let res = compute_a260_a280_ratio(&demo.run, 7.6, 10.2, 0.45).map_err(|e| e.to_string())?;
        check(res.ratio > 1.70, format!("void ratio {} too low", res.ratio))?;
        check(res.nucleic_acid_contamination_flag, "void aggregate must flag NA contamination")?;
        Ok(format!("void aggregate A260/A280 = {:.3} (NA flag=true)", res.ratio))
    });

    run_case(&mut records, "C028", 3, "A260/A280 subtracts asymmetric buffer baselines on BOTH channels", || {
        let mut demo = demo_his_sec_protein_purification();
        // Add +0.25 AU constant buffer offset to UV260 and +0.05 AU to UV280
        for ch in &mut demo.run.channels {
            if ch.id == "uv260" {
                for v in &mut ch.y {
                    *v += 0.25;
                }
            } else if ch.id == "uv280" {
                for v in &mut ch.y {
                    *v += 0.05;
                }
            }
        }
        let res = compute_a260_a280_ratio(&demo.run, 14.0, 16.0, 0.45).map_err(|e| e.to_string())?;
        check((res.ratio - 0.54).abs() < 0.05, format!("baseline offset biased ratio to {}", res.ratio))?;
        Ok(format!("baseline-corrected ratio = {:.3} despite +0.25/+0.05 AU offset", res.ratio))
    });

    run_case(&mut records, "C029", 3, "A260/A280 buffer interferent warnings (Imidazole, DTT, Triton, ATP)", || {
        let mut demo = demo_his_sec_protein_purification();
        demo.run.sample.buffer_components = vec![
            "250 mM Imidazole".into(),
            "2 mM DTT".into(),
            "0.1% Triton X-100".into(),
            "1 mM ATP".into(),
        ];
        let res = compute_a260_a280_ratio(&demo.run, 14.0, 16.0, 0.45).map_err(|e| e.to_string())?;
        check(res.interference_warnings.len() >= 4, format!("expected 4 warnings, got {}", res.interference_warnings.len()))?;
        Ok(format!("emitted {} explicit buffer interferent warnings", res.interference_warnings.len()))
    });

    run_case(&mut records, "C030", 3, "Clean PBS buffer produces zero A260/A280 warnings on pure protein", || {
        let mut demo = demo_his_sec_protein_purification();
        demo.run.sample.buffer_components = vec!["1x PBS pH 7.4".into()];
        let res = compute_a260_a280_ratio(&demo.run, 14.0, 16.0, 0.45).map_err(|e| e.to_string())?;
        check(res.interference_warnings.is_empty(), format!("unexpected warnings: {:?}", res.interference_warnings))?;
        Ok("0 warnings on clean PBS pure monomer".into())
    });

    // =========================================================================
    // CATEGORY 4 (C031..C040): Baselines (arPLS/AsLS/Blank) & Exponential Tangent Skim vs Perp Drop
    // =========================================================================
    run_case(&mut records, "C031", 4, "arPLS baseline recovers curved drift beneath multi-peak trace", || {
        let x: Vec<f64> = (0..400).map(|i| i as f64 * 0.05).collect();
        let true_base: Vec<f64> = x.iter().map(|&t| 0.05 + 0.004 * t + 0.0003 * t * t).collect();
        let sig: Vec<f64> = x
            .iter()
            .zip(true_base.iter())
            .map(|(&t, &b)| {
                b + 0.8 * (-0.5 * ((t - 6.0) / 0.35).powi(2)).exp()
                    + 0.5 * (-0.5 * ((t - 13.0) / 0.45).powi(2)).exp()
            })
            .collect();
        let est = compute_baseline(&sig, BaselineMethod::ArPls { lambda: 1e3, max_iter: 40, tol: 1e-4 }, None)
            .map_err(|e| e.to_string())?;
        let rmse = (est
            .iter()
            .zip(true_base.iter())
            .map(|(a, b)| (a - b).powi(2))
            .sum::<f64>()
            / est.len() as f64)
            .sqrt();
        check(rmse < 0.01, format!("arPLS RMSE {rmse} too high"))?;
        Ok(format!("arPLS curved baseline RMSE = {rmse:.5} AU"))
    });

    run_case(&mut records, "C032", 4, "Void-masked arPLS bridges cleanly across excipient artifact", || {
        let x: Vec<f64> = (0..300).map(|i| i as f64 * 0.05).collect();
        let mut sig = vec![0.02_f64; 300];
        let mut mask = vec![false; 300];
        for i in 0..300 {
            if x[i] >= 10.0 && x[i] <= 12.5 {
                // Huge negative+positive buffer-dip/excipient artifact
                sig[i] = 0.02 - 0.15 * ((x[i] - 11.25) * 2.0).sin() + 0.4;
                mask[i] = true;
            }
        }
        let est = compute_baseline(&sig, BaselineMethod::ArPls { lambda: 1e5, max_iter: 30, tol: 1e-4 }, Some(&mask))
            .map_err(|e| e.to_string())?;
        let max_dev = est.iter().map(|&b| (b - 0.02).abs()).fold(0.0_f64, f64::max);
        check(max_dev < 0.005, format!("masked baseline deviated by {max_dev}"))?;
        Ok(format!("void-masked arPLS max deviation = {max_dev:.5} AU"))
    });

    run_case(&mut records, "C033", 4, "AsLS baseline removes linear drift beneath sharp peaks", || {
        let x: Vec<f64> = (0..300).map(|i| i as f64 * 0.05).collect();
        let true_b: Vec<f64> = x.iter().map(|&t| 0.02 + 0.01 * t).collect();
        let sig: Vec<f64> = x
            .iter()
            .zip(true_b.iter())
            .map(|(&t, &b)| b + 0.9 * (-0.5 * ((t - 7.5) / 0.3).powi(2)).exp())
            .collect();
        let est = compute_baseline(&sig, BaselineMethod::AsLs { lambda: 1e6, p: 0.005, max_iter: 15 }, None)
            .map_err(|e| e.to_string())?;
        let rmse = (est.iter().zip(true_b.iter()).map(|(a, b)| (a - b).powi(2)).sum::<f64>() / 300.0).sqrt();
        check(rmse < 0.015, format!("AsLS RMSE {rmse}"))?;
        Ok(format!("AsLS baseline RMSE = {rmse:.5} AU"))
    });

    run_case(&mut records, "C034", 4, "RollingBall baseline tracks broad hump under narrow peak", || {
        let x: Vec<f64> = (0..300).map(|i| i as f64 * 0.05).collect();
        let hump: Vec<f64> = x.iter().map(|&t| 0.1 * (-0.5 * ((t - 7.5) / 4.0).powi(2)).exp()).collect();
        let sig: Vec<f64> = x
            .iter()
            .zip(hump.iter())
            .map(|(&t, &h)| h + 0.8 * (-0.5 * ((t - 7.5) / 0.25).powi(2)).exp())
            .collect();
        let est = compute_baseline(&sig, BaselineMethod::RollingBall { window_points: 35 }, None)
            .map_err(|e| e.to_string())?;
        let apex_base = est[150];
        check((apex_base - 0.1).abs() < 0.025, format!("rolling ball at apex = {apex_base}"))?;
        Ok(format!("RollingBall at peak apex = {apex_base:.4} AU (true hump 0.100)"))
    });

    run_case(&mut records, "C035", 4, "subtract_blank interpolates mismatched-grid blank cleanly", || {
        let sx: Vec<f64> = (0..101).map(|i| i as f64 * 0.1).collect();
        let bx: Vec<f64> = (0..21).map(|i| i as f64 * 0.5).collect();
        let by: Vec<f64> = bx.iter().map(|&t| 0.03 + 0.005 * t).collect();
        let sy: Vec<f64> = sx.iter().map(|&t| 0.03 + 0.005 * t + (-0.5 * ((t - 5.0) / 0.3).powi(2)).exp()).collect();
        let net = subtract_blank(&sx, &sy, &bx, &by).map_err(|e| e.to_string())?;
        check(net[0].abs() < 1e-12 && (net[50] - 1.0).abs() < 1e-12, "blank subtraction residual too large")?;
        Ok("exact mismatched-grid blank subtraction".into())
    });

    // Helper for rider benchmarks (15:1, 50:1, 100:1)
    let eval_rider = |parent_area: f64, rider_area: f64, tau_parent: f64, rider_mu: f64| -> Result<(f64, f64, f64, bool), String> {
        let x: Vec<f64> = (0..1201).map(|i| 4.0 + i as f64 * 0.01).collect();
        let p_parent = EmgParams { area: parent_area, mu: 8.0, sigma: 0.10, tau: tau_parent };
        let p_rider = EmgParams { area: rider_area, mu: rider_mu, sigma: 0.055, tau: 0.02 };
        let y: Vec<f64> = x.iter().map(|&t| eval_emg(t, p_parent) + eval_emg(t, p_rider)).collect();

        let cfg_skim = PeakDetectionConfig {
            min_height: 0.0005,
            min_prominence: 0.0003,
            min_width_pts: 3,
            auto_tangent_skim: true,
            convention: MethodConvention::Usp621Harmonized,
        };
        let cfg_perp = PeakDetectionConfig { auto_tangent_skim: false, ..cfg_skim };
        let s_skim = detect_and_integrate_peaks(&x, &y, &cfg_skim).map_err(|e| e.to_string())?;
        let s_perp = detect_and_integrate_peaks(&x, &y, &cfg_perp).map_err(|e| e.to_string())?;
        if s_skim.peaks.len() < 2 || s_perp.peaks.len() < 2 {
            return Err(format!("expected 2 peaks, got skim={} perp={}", s_skim.peaks.len(), s_perp.peaks.len()));
        }
        let skim_rider = s_skim.peaks[1].area;
        let perp_rider = s_perp.peaks[1].area;
        let total_diff = (s_skim.total_area - s_perp.total_area).abs();
        Ok((skim_rider, perp_rider, total_diff, s_skim.peaks[1].rider_skim_recommended))
    };

    run_case(&mut records, "C036", 4, "15:1 trailing rider: Exponential Tangent Skim vs Perp Drop", || {
        let (skim_a, perp_a, _, rec) = eval_rider(0.9375, 0.0625, 0.26, 9.05)?;
        let err_skim = (skim_a - 0.0625).abs();
        let err_perp = (perp_a - 0.0625).abs();
        check(rec, "rider_skim_recommended must be true")?;
        check(err_skim < err_perp * 0.5, format!("skim err {err_skim:.4} not << perp err {err_perp:.4}"))?;
        Ok(format!("true=0.0625, skim={skim_a:.4} (err {err_skim:.4}) vs perp={perp_a:.4} (err {err_perp:.4})"))
    });

    run_case(&mut records, "C037", 4, "50:1 trailing rider: Exponential Tangent Skim accuracy", || {
        let (skim_a, perp_a, _, rec) = eval_rider(0.98, 0.02, 0.27, 9.25)?;
        let err_skim = (skim_a - 0.02).abs();
        let err_perp = (perp_a - 0.02).abs();
        check(rec && err_skim < err_perp * 0.4, format!("skim={skim_a:.5}, perp={perp_a:.5}"))?;
        Ok(format!("true=0.0200, skim={skim_a:.4} vs perp={perp_a:.4}"))
    });

    run_case(&mut records, "C038", 4, "100:1 trace rider: Tangent Skim & total area conservation", || {
        let (skim_a, perp_a, tot_diff, rec) = eval_rider(0.99, 0.01, 0.27, 9.40)?;
        let err_skim = (skim_a - 0.01).abs();
        let err_perp = (perp_a - 0.01).abs();
        check(rec && err_skim < err_perp * 0.4, format!("skim={skim_a:.5}, perp={perp_a:.5}"))?;
        check(tot_diff < 1e-9, format!("cluster area not conserved: diff={tot_diff}"))?;
        Ok(format!("100:1 true=0.0100, skim={skim_a:.4} vs perp={perp_a:.4}, area conservation diff={tot_diff:.1e}"))
    });

    run_case(&mut records, "C039", 4, "auto_tangent_skim=false still sets rider_skim_recommended=true", || {
        let x: Vec<f64> = (0..1201).map(|i| 4.0 + i as f64 * 0.01).collect();
        let y: Vec<f64> = x
            .iter()
            .map(|&t| {
                eval_emg(t, EmgParams { area: 0.98, mu: 8.0, sigma: 0.10, tau: 0.27 })
                    + eval_emg(t, EmgParams { area: 0.02, mu: 9.25, sigma: 0.055, tau: 0.02 })
            })
            .collect();
        let cfg = PeakDetectionConfig {
            min_height: 0.0005,
            min_prominence: 0.0003,
            min_width_pts: 3,
            auto_tangent_skim: false,
            convention: MethodConvention::Usp621Harmonized,
        };
        let sum = detect_and_integrate_peaks(&x, &y, &cfg).map_err(|e| e.to_string())?;
        check(sum.peaks[1].separation_mode == SeparationMode::PerpendicularDrop, "expected PerpDrop")?;
        check(sum.peaks[1].rider_skim_recommended, "must warn rider_skim_recommended=true")?;
        Ok("PerpDrop emitted rider_skim_recommended=true warning".into())
    });

    run_case(&mut records, "C040", 4, "Baseline-resolved peaks stay BaselineResolved with 0 skim warnings", || {
        let x: Vec<f64> = (0..601).map(|i| i as f64 * 0.02).collect();
        let y: Vec<f64> = x
            .iter()
            .map(|&t| {
                0.8 * (-0.5 * ((t - 3.0) / 0.15).powi(2)).exp()
                    + 0.05 * (-0.5 * ((t - 8.0) / 0.15).powi(2)).exp()
            })
            .collect();
        let sum = detect_and_integrate_peaks(&x, &y, &PeakDetectionConfig::default())
            .map_err(|e| e.to_string())?;
        check(sum.peaks.len() == 2, "expected 2 peaks")?;
        check(
            sum.peaks.iter().all(|p| p.separation_mode == SeparationMode::BaselineResolved && !p.rider_skim_recommended),
            "baseline-resolved peaks should not trigger skim",
        )?;
        Ok("2 baseline-resolved peaks, 0 spurious skim triggers".into())
    });

    // =========================================================================
    // CATEGORY 5 (C041..C050): Overflow-Proof erfcx EMG Fitting & Pharmacopeia Conventions
    // =========================================================================
    run_case(&mut records, "C041", 5, "erfcx(z) accuracy across [0, 50] to < 1e-13", || {
        let refs = [
            (0.0, 1.0000000000000000_f64),
            (0.25, 0.7703465477309966),
            (0.5, 0.6156903441929259),
            (1.0, 0.427_583_576_155_807),
            (2.0, 0.2553956763105057),
            (5.0, 0.1107046377330687),
            (10.0, 0.0561409927438226),
            (50.0, 0.0112815362653238),
        ];
        let mut max_err = 0.0_f64;
        for (z, expected) in refs {
            let err = (erfcx(z) - expected).abs();
            max_err = max_err.max(err);
        }
        check(max_err < 1e-13, format!("erfcx max err = {max_err}"))?;
        Ok(format!("erfcx max abs error = {max_err:.2e}"))
    });

    run_case(&mut records, "C042", 5, "eval_emg overflow-proof at extreme Gaussian limit sigma/tau=1e5", || {
        let p = EmgParams { area: 5.0, mu: 10.0, sigma: 0.2, tau: 2e-6 };
        let val = eval_emg(10.0, p);
        let gauss = 5.0 / (0.2 * (2.0 * std::f64::consts::PI).sqrt());
        check(val.is_finite() && (val - gauss).abs() / gauss < 1e-4, format!("val={val}, gauss={gauss}"))?;
        Ok(format!("sigma/tau=1e5 EMG={val:.6} matches Gaussian={gauss:.6} (0 NaN/Inf)"))
    });

    run_case(&mut records, "C043", 5, "eval_emg overflow-proof at extreme tailing & far tails", || {
        let p = EmgParams { area: 2.0, mu: 5.0, sigma: 0.02, tau: 2.0 };
        for &x in &[-50.0, 0.0, 4.9, 5.0, 10.0, 100.0, 1000.0] {
            let v = eval_emg(x, p);
            check(v.is_finite() && v >= 0.0, format!("non-finite or negative at x={x}: {v}"))?;
        }
        Ok("zero NaN/Inf across x in [-50, 1000] with tau/sigma=100".into())
    });

    run_case(&mut records, "C044", 5, "fit_emg_peak recovers asymmetric EMG params (R2 > 0.999)", || {
        let truth = EmgParams { area: 1.8, mu: 6.5, sigma: 0.14, tau: 0.22 };
        let x: Vec<f64> = (0..201).map(|i| 5.0 + i as f64 * 0.02).collect();
        let y: Vec<f64> = x.iter().map(|&t| eval_emg(t, truth)).collect();
        let fit = fit_emg_peak(&x, &y).map_err(|e| e.to_string())?;
        check(fit.r_squared > 0.999, format!("R2={}", fit.r_squared))?;
        let area_err = (fit.params.area - truth.area).abs() / truth.area;
        check(area_err < 0.01, format!("area err {area_err}"))?;
        Ok(format!("R2={:.6}, area={:.4} (true 1.8), tau={:.4} (true 0.22)", fit.r_squared, fit.params.area, fit.params.tau))
    });

    run_case(&mut records, "C045", 5, "fit_emg_peak recovers nearly symmetric Gaussian peak", || {
        let truth = EmgParams { area: 1.0, mu: 8.0, sigma: 0.15, tau: 0.015 };
        let x: Vec<f64> = (0..161).map(|i| 7.0 + i as f64 * 0.0125).collect();
        let y: Vec<f64> = x.iter().map(|&t| eval_emg(t, truth)).collect();
        let fit = fit_emg_peak(&x, &y).map_err(|e| e.to_string())?;
        check(fit.r_squared > 0.999, format!("R2={}", fit.r_squared))?;
        Ok(format!("Gaussian-limit EMG fit R2={:.6}, area={:.4}", fit.r_squared, fit.params.area))
    });

    run_case(&mut records, "C046", 5, "USP <621> Harmonized N=5.54(tR/W0.5)^2 & explicit badge", || {
        let x: Vec<f64> = (0..1001).map(|i| i as f64 * 0.01).collect();
        let y: Vec<f64> = x.iter().map(|&t| (-0.5 * ((t - 5.0) / 0.1).powi(2)).exp()).collect();
        let cfg = PeakDetectionConfig { convention: MethodConvention::Usp621Harmonized, ..PeakDetectionConfig::default() };
        let sum = detect_and_integrate_peaks(&x, &y, &cfg).map_err(|e| e.to_string())?;
        let pk = &sum.peaks[0];
        let expected_n = 5.54 * (5.0_f64 / (2.35482 * 0.1)).powi(2); // ~2497.7
        check((pk.theoretical_plates_n - expected_n).abs() / expected_n < 0.01, "N mismatch")?;
        check(pk.convention_badge == "USP <621> Harmonized / Ph. Eur. [FWHM, T@5%]", "badge mismatch")?;
        Ok(format!("N={:.1} (exact {:.1}), badge verified", pk.theoretical_plates_n, expected_n))
    });

    run_case(&mut records, "C047", 5, "USP Legacy Tangent N=16(tR/Wb)^2 & Rs=2dt/(Wb1+Wb2)", || {
        let x: Vec<f64> = (0..1201).map(|i| i as f64 * 0.01).collect();
        let y: Vec<f64> = x
            .iter()
            .map(|&t| (-0.5 * ((t - 5.0) / 0.1).powi(2)).exp() + (-0.5 * ((t - 6.0) / 0.1).powi(2)).exp())
            .collect();
        let cfg = PeakDetectionConfig { convention: MethodConvention::UspLegacyTangent, ..PeakDetectionConfig::default() };
        let sum = detect_and_integrate_peaks(&x, &y, &cfg).map_err(|e| e.to_string())?;
        let rs = sum.peaks[1].resolution_vs_prev.unwrap();
        // Exact Gaussian Wb = 4*sigma = 0.4 -> Rs = 2 * 1.0 / (0.4 + 0.4) = 2.50
        check((rs - 2.5).abs() < 0.08, format!("Rs={rs} != ~2.5"))?;
        check(sum.convention_badge == "USP Legacy [Tangent, T@5%]", "badge mismatch")?;
        Ok(format!("USP Legacy Rs={rs:.3} (exact 2.500), N={:.1}", sum.peaks[0].theoretical_plates_n))
    });

    run_case(&mut records, "C048", 5, "Foley-Dorsey EMG N_FD=41.7(tR/W0.1)^2/(As+1.25)", || {
        let x: Vec<f64> = (0..1001).map(|i| i as f64 * 0.01).collect();
        let y: Vec<f64> = x.iter().map(|&t| (-0.5 * ((t - 5.0) / 0.1).powi(2)).exp()).collect();
        let cfg = PeakDetectionConfig { convention: MethodConvention::FoleyDorseyEmg, ..PeakDetectionConfig::default() };
        let sum = detect_and_integrate_peaks(&x, &y, &cfg).map_err(|e| e.to_string())?;
        let pk = &sum.peaks[0];
        let manual = 41.7 * (pk.retention_x / pk.width_10pct).powi(2) / (pk.asymmetry_10pct + 1.25);
        check((pk.theoretical_plates_n - manual).abs() < 1e-6, "Foley-Dorsey formula mismatch")?;
        check(pk.convention_badge == "Foley-Dorsey EMG [As@10%]", "badge mismatch")?;
        Ok(format!("N_FD={:.1}, As@10%={:.3}", pk.theoretical_plates_n, pk.asymmetry_10pct))
    });

    run_case(&mut records, "C049", 5, "Symmetric Gaussian yields T@5%~1.00, As@10%~1.00 & aligned N", || {
        let x: Vec<f64> = (0..1001).map(|i| i as f64 * 0.01).collect();
        let y: Vec<f64> = x.iter().map(|&t| (-0.5 * ((t - 5.0) / 0.1).powi(2)).exp()).collect();
        let s621 = detect_and_integrate_peaks(&x, &y, &PeakDetectionConfig { convention: MethodConvention::Usp621Harmonized, ..Default::default() }).unwrap();
        let sleg = detect_and_integrate_peaks(&x, &y, &PeakDetectionConfig { convention: MethodConvention::UspLegacyTangent, ..Default::default() }).unwrap();
        let sfd = detect_and_integrate_peaks(&x, &y, &PeakDetectionConfig { convention: MethodConvention::FoleyDorseyEmg, ..Default::default() }).unwrap();
        check((s621.peaks[0].tailing_factor_5pct - 1.0).abs() < 0.02, "T@5% != 1")?;
        check((s621.peaks[0].asymmetry_10pct - 1.0).abs() < 0.02, "As@10% != 1")?;
        let n1 = s621.peaks[0].theoretical_plates_n;
        let n2 = sleg.peaks[0].theoretical_plates_n;
        let n3 = sfd.peaks[0].theoretical_plates_n;
        check((n1 - n2).abs() / n1 < 0.05 && (n1 - n3).abs() / n1 < 0.05, "Gaussian N divergence")?;
        Ok(format!("Gaussian N: USP621={n1:.0}, Legacy={n2:.0}, FD={n3:.0}"))
    });

    run_case(&mut records, "C050", 5, "Tailing EMG peak has T@5%>1.3, As@10%>1.5 and N_FD < N_621", || {
        let x: Vec<f64> = (0..1001).map(|i| i as f64 * 0.01).collect();
        let y: Vec<f64> = x.iter().map(|&t| eval_emg(t, EmgParams { area: 1.0, mu: 5.0, sigma: 0.08, tau: 0.22 })).collect();
        let s621 = detect_and_integrate_peaks(&x, &y, &PeakDetectionConfig { convention: MethodConvention::Usp621Harmonized, ..Default::default() }).unwrap();
        let sfd = detect_and_integrate_peaks(&x, &y, &PeakDetectionConfig { convention: MethodConvention::FoleyDorseyEmg, ..Default::default() }).unwrap();
        let pk = &s621.peaks[0];
        check(pk.tailing_factor_5pct > 1.3 && pk.asymmetry_10pct > 1.5, format!("T={}, As={}", pk.tailing_factor_5pct, pk.asymmetry_10pct))?;
        check(sfd.peaks[0].theoretical_plates_n < pk.theoretical_plates_n, "Foley-Dorsey should penalize tailing")?;
        Ok(format!("T@5%={:.2}, As@10%={:.2}, N_621={:.0} vs N_FD={:.0}", pk.tailing_factor_5pct, pk.asymmetry_10pct, pk.theoretical_plates_n, sfd.peaks[0].theoretical_plates_n))
    });

    // =========================================================================
    // CATEGORY 6 (C051..C060): Racemate-Verified Chiral %ee & QC Guardrails
    // =========================================================================
    run_case(&mut records, "C051", 6, "Demo 2 chiral_rider_butterfly recovers 97.2% ee & certified=true", || {
        let b = demo_chiral_rider_butterfly();
        let res = analyze_chiral_ee(&b.sample, Some(&b.racemate), MethodConvention::Usp621Harmonized, true)
            .map_err(|e| e.to_string())?;
        check(res.certified, format!("expected certified=true, warnings={:?}", res.warnings))?;
        check(res.rider_skim_applied, "expected Exponential Tangent Skim applied")?;
        check((res.ee_percent - 97.2).abs() < 0.7, format!("ee={} != ~97.2%", res.ee_percent))?;
        Ok(format!("ee={:.2}% (true 97.2%), Rs={:.2}, certified=true", res.ee_percent, res.resolution_rs))
    });

    run_case(&mut records, "C052", 6, "Demo 2 proves Perp Drop errs > 2.5% ee while Tangent Skim recovers truth", || {
        let b = demo_chiral_rider_butterfly();
        let res = analyze_chiral_ee(&b.sample, Some(&b.racemate), MethodConvention::Usp621Harmonized, true)
            .map_err(|e| e.to_string())?;
        let perp_err = (97.2 - res.perp_drop_ee_percent).abs();
        let skim_err = (97.2 - res.ee_percent).abs();
        check(perp_err > 2.5, format!("expected perp_drop error > 2.5%, got {perp_err:.2}%"))?;
        check(skim_err < 0.7, format!("skim error {skim_err:.2}% too high"))?;
        Ok(format!("Perp-drop={:.2}% (err {perp_err:.2}%) vs Skim={:.2}% (err {skim_err:.2}%)", res.perp_drop_ee_percent, res.ee_percent))
    });

    run_case(&mut records, "C053", 6, "Missing racemate sets certified=false with warning", || {
        let b = demo_chiral_rider_butterfly();
        let res = analyze_chiral_ee(&b.sample, None, MethodConvention::Usp621Harmonized, true)
            .map_err(|e| e.to_string())?;
        check(!res.certified, "cannot certify without racemate")?;
        check(res.warnings.iter().any(|w| w.contains("racemate")), "missing racemate warning")?;
        Ok("certified=false when racemate absent".into())
    });

    run_case(&mut records, "C054", 6, "Racemate asymmetry > 2.0% (52:48) fails QC guardrail", || {
        let b = demo_chiral_rider_butterfly();
        let x: Vec<f64> = (0..1201).map(|i| 4.0 + i as f64 * 0.01).collect();
        let y_bad_rac: Vec<f64> = x
            .iter()
            .map(|&t| {
                0.002
                    + eval_emg(t, EmgParams { area: 0.52, mu: 8.0, sigma: 0.11, tau: 0.06 })
                    + eval_emg(t, EmgParams { area: 0.48, mu: 9.35, sigma: 0.11, tau: 0.06 })
            })
            .collect();
        let bad_rac = make_simple_run(x, y_bad_rac, "bad-rac-52-48");
        let res = analyze_chiral_ee(&b.sample, Some(&bad_rac), MethodConvention::Usp621Harmonized, true)
            .map_err(|e| e.to_string())?;
        check(!res.certified, "52:48 racemate must NOT certify")?;
        check(res.racemate_ee_percent.unwrap_or(0.0) > 2.0, "expected racemate ee > 2%")?;
        check(res.warnings.iter().any(|w| w.contains("Racemate asymmetry")), "missing asymmetry warning")?;
        Ok(format!("52:48 racemate ({:.2}% ee) blocked certification", res.racemate_ee_percent.unwrap()))
    });

    run_case(&mut records, "C055", 6, "Borderline 50.5:49.5 (1.0% ee) racemate passes QC", || {
        let b = demo_chiral_rider_butterfly();
        let x: Vec<f64> = (0..1201).map(|i| 4.0 + i as f64 * 0.01).collect();
        let y_ok_rac: Vec<f64> = x
            .iter()
            .map(|&t| {
                0.002
                    + eval_emg(t, EmgParams { area: 0.505, mu: 8.0, sigma: 0.11, tau: 0.06 })
                    + eval_emg(t, EmgParams { area: 0.495, mu: 9.35, sigma: 0.11, tau: 0.06 })
            })
            .collect();
        let ok_rac = make_simple_run(x, y_ok_rac, "ok-rac-505-495");
        let res = analyze_chiral_ee(&b.sample, Some(&ok_rac), MethodConvention::Usp621Harmonized, true)
            .map_err(|e| e.to_string())?;
        check(res.certified, "1.0% ee racemate should pass <= 2.0% threshold")?;
        Ok(format!("racemate ee={:.2}% passed certification", res.racemate_ee_percent.unwrap()))
    });

    run_case(&mut records, "C056", 6, "Low resolution Rs < 1.5 blocks certification with warning", || {
        let x: Vec<f64> = (0..1201).map(|i| 4.0 + i as f64 * 0.01).collect();
        // Close peaks: dt = 0.40, sigma = 0.14 => FWHM = 0.33 => Rs = 1.18 * 0.40 / 0.66 = 0.72 < 1.5
        let y_sam: Vec<f64> = x
            .iter()
            .map(|&t| {
                0.002
                    + 0.8 * (-0.5 * ((t - 8.0) / 0.14).powi(2)).exp()
                    + 0.2 * (-0.5 * ((t - 8.45) / 0.14).powi(2)).exp()
            })
            .collect();
        let y_rac: Vec<f64> = x
            .iter()
            .map(|&t| {
                0.002
                    + 0.5 * (-0.5 * ((t - 8.0) / 0.14).powi(2)).exp()
                    + 0.5 * (-0.5 * ((t - 8.45) / 0.14).powi(2)).exp()
            })
            .collect();
        let sam = make_simple_run(x.clone(), y_sam, "low-rs-sample");
        let rac = make_simple_run(x, y_rac, "low-rs-rac");
        let res = analyze_chiral_ee(&sam, Some(&rac), MethodConvention::Usp621Harmonized, true)
            .map_err(|e| e.to_string())?;
        check(!res.certified && res.resolution_rs < 1.5, format!("Rs={} must fail", res.resolution_rs))?;
        check(res.warnings.iter().any(|w| w.contains("Rs")), "missing Rs < 1.5 warning")?;
        Ok(format!("Rs={:.2} < 1.5 blocked certification", res.resolution_rs))
    });

    run_case(&mut records, "C057", 6, "Exact chiral identity er_major + er_minor = 100 & er_major - er_minor = ee", || {
        let b = demo_chiral_rider_butterfly();
        let res = analyze_chiral_ee(&b.sample, Some(&b.racemate), MethodConvention::Usp621Harmonized, true)
            .map_err(|e| e.to_string())?;
        check((res.er_major_percent + res.er_minor_percent - 100.0).abs() < 1e-12, "er sum != 100")?;
        check(((res.er_major_percent - res.er_minor_percent) - res.ee_percent).abs() < 1e-12, "ee != er diff")?;
        Ok("er and ee algebraic identities exact to 1e-12".into())
    });

    run_case(&mut records, "C058", 6, "Chiral convention switching propagates explicit badge", || {
        let b = demo_chiral_rider_butterfly();
        for conv in [
            MethodConvention::Usp621Harmonized,
            MethodConvention::UspLegacyTangent,
            MethodConvention::FoleyDorseyEmg,
        ] {
            let r = analyze_chiral_ee(&b.sample, Some(&b.racemate), conv, true)
                .map_err(|e| e.to_string())?;
            check(r.convention == conv && r.convention_badge == conv.badge(), "badge mismatch")?;
        }
        Ok("all 3 Pharmacopeia badges propagate cleanly".into())
    });

    run_case(&mut records, "C059", 6, "Reversed elution order (minor first, major second) yields exact %ee", || {
        let x: Vec<f64> = (0..1001).map(|i| 4.0 + i as f64 * 0.01).collect();
        let y: Vec<f64> = x
            .iter()
            .map(|&t| {
                0.002
                    + 0.1 * (-0.5 * ((t - 7.0) / 0.10).powi(2)).exp()
                    + 0.9 * (-0.5 * ((t - 9.0) / 0.10).powi(2)).exp()
            })
            .collect();
        let run = make_simple_run(x, y, "rev-chiral");
        let res = analyze_chiral_ee(&run, None, MethodConvention::Usp621Harmonized, true)
            .map_err(|e| e.to_string())?;
        check((res.ee_percent - 80.0).abs() < 0.5, format!("ee={} != 80.0%", res.ee_percent))?;
        check(res.minor_retention_min < res.major_retention_min, "minor should elute first")?;
        Ok(format!("reversed enantiomers ee={:.2}% (true 80.0%)", res.ee_percent))
    });

    run_case(&mut records, "C060", 6, "50:50 racemate analyzed as sample gives ~0% ee", || {
        let x: Vec<f64> = (0..1001).map(|i| 4.0 + i as f64 * 0.01).collect();
        let y: Vec<f64> = x
            .iter()
            .map(|&t| {
                0.002
                    + 0.5 * (-0.5 * ((t - 7.0) / 0.10).powi(2)).exp()
                    + 0.5 * (-0.5 * ((t - 9.0) / 0.10).powi(2)).exp()
            })
            .collect();
        let run = make_simple_run(x, y, "pure-rac");
        let res = analyze_chiral_ee(&run, Some(&run), MethodConvention::Usp621Harmonized, true)
            .map_err(|e| e.to_string())?;
        check(res.ee_percent < 0.1 && res.certified, format!("ee={}", res.ee_percent))?;
        Ok(format!("50:50 racemate ee={:.4}%, certified=true", res.ee_percent))
    });

    // =========================================================================
    // CATEGORY 7 (C061..C070): Multi-Run Biologics SEC Stress Overlay & Frit-Loss Catch
    // =========================================================================
    let sec_demo = demo_igg_sec_6run_stress();
    let sec_res = analyze_sec_stress_overlay(
        &sec_demo.runs,
        Some(&sec_demo.formulation_blank),
        &sec_demo.config,
    )
    .unwrap();

    run_case(&mut records, "C061", 7, "Demo 3 T0 reference has 100% area recovery and >95% monomer", || {
        let t0 = &sec_res.runs[0];
        check((t0.total_area_recovery_pct - 100.0).abs() < 1e-9, "T0 recovery != 100%")?;
        check(t0.monomer_percent > 95.0, format!("T0 monomer {}% too low", t0.monomer_percent))?;
        Ok(format!("T0 Monomer={:.2}%, HMW={:.2}%, Recovery=100.0%", t0.monomer_percent, t0.hmw_percent))
    });

    run_case(&mut records, "C062", 7, "Demo 3 Run 6 catches 18% insoluble column-frit precipitation (<90%)", || {
        let r6 = &sec_res.runs[5];
        check(r6.insoluble_frit_loss_flag, "Run 6 MUST flag insoluble_frit_loss_flag")?;
        check(
            (r6.total_area_recovery_pct - 82.0).abs() < 1.5,
            format!("Run 6 recovery {}% != ~82%", r6.total_area_recovery_pct),
        )?;
        check(!sec_res.warnings.is_empty(), "expected frit-loss warning")?;
        Ok(format!("Run 6 Total Area Recovery = {:.2}% vs T0 (frit-loss flag=true)", r6.total_area_recovery_pct))
    });

    run_case(&mut records, "C063", 7, "Demo 3 Runs 1-5 remain >= 90% recovery without false alarm", || {
        for r in &sec_res.runs[..5] {
            check(!r.insoluble_frit_loss_flag && r.total_area_recovery_pct >= 90.0, format!("false alarm in {}", r.run_id))?;
        }
        Ok("Runs 1-5 cleanly >= 90% recovery".into())
    });

    run_case(&mut records, "C064", 7, "Blank subtraction + excipient masking eliminates histidine/PS80 peak", || {
        check(sec_res.blank_subtracted && sec_res.excipient_zone_masked, "flags not set")?;
        // T0 true LMW is 1.0% of total (0.010 / 1.000); excipient area was 0.28 (28%!)
        let t0_lmw = sec_res.runs[0].lmw_percent;
        check(t0_lmw < 2.0, format!("excipient bled into LMW: {t0_lmw}%"))?;
        Ok(format!("T0 LMW = {t0_lmw:.2}% (0.28 AU excipient cleanly masked)"))
    });

    run_case(&mut records, "C065", 7, "Progressive HMW growth tracked from T0 through Day 21", || {
        let hmws: Vec<f64> = sec_res.runs[..5].iter().map(|r| r.hmw_percent).collect();
        for w in hmws.windows(2) {
            check(w[1] > w[0], format!("HMW not monotonically growing: {hmws:?}"))?;
        }
        Ok(format!("HMW trajectory: {:.1}% -> {:.1}% -> {:.1}% -> {:.1}% -> {:.1}%", hmws[0], hmws[1], hmws[2], hmws[3], hmws[4]))
    });

    run_case(&mut records, "C066", 7, "%HMW + %Monomer + %LMW == 100.0% across all 6 SEC runs", || {
        for r in &sec_res.runs {
            let sum = r.hmw_percent + r.monomer_percent + r.lmw_percent;
            check((sum - 100.0).abs() < 1e-9, format!("sum={sum} in {}", r.run_id))?;
        }
        Ok("mass-balance sum == 100.0% across all 6 runs".into())
    });

    run_case(&mut records, "C067", 7, "SEC retention drift tracks progressive +0.04 min shift", || {
        let d6 = sec_res.runs[5].retention_shift_min;
        check(d6 > 0.02 && d6 < 0.06, format!("unexpected shift {d6} min"))?;
        Ok(format!("Run 6 retention drift = +{d6:.3} min vs T0"))
    });

    run_case(&mut records, "C068", 7, "Custom recovery alert threshold (96%) catches Run 5 (95%)", || {
        let mut cfg = sec_demo.config.clone();
        cfg.recovery_alert_threshold_pct = 96.0;
        let r = analyze_sec_stress_overlay(&sec_demo.runs, Some(&sec_demo.formulation_blank), &cfg)
            .map_err(|e| e.to_string())?;
        check(r.runs[4].insoluble_frit_loss_flag && r.runs[5].insoluble_frit_loss_flag, "expected Run 5 & 6 flagged")?;
        Ok(format!("Run 5 ({:.1}%) flagged under 96% threshold", r.runs[4].total_area_recovery_pct))
    });

    run_case(&mut records, "C069", 7, "Excipient mask works even when formulation blank is omitted", || {
        let r = analyze_sec_stress_overlay(&sec_demo.runs, None, &sec_demo.config)
            .map_err(|e| e.to_string())?;
        check(!r.blank_subtracted && r.excipient_zone_masked, "mask flag mismatch")?;
        check(r.runs[5].insoluble_frit_loss_flag, "Run 6 frit loss must still trigger")?;
        Ok(format!("Run 6 recovery without blank = {:.1}%", r.runs[5].total_area_recovery_pct))
    });

    run_case(&mut records, "C070", 7, "Biological vs technical replicate IDs preserved across SEC overlay", || {
        check(sec_res.runs[0].biological_replicate_id.as_deref() == Some("lot-A"), "lot-A missing")?;
        check(sec_res.runs[3].biological_replicate_id.as_deref() == Some("lot-B"), "lot-B missing")?;
        check(sec_res.runs[5].technical_injection_id.as_deref() == Some("inj-06"), "inj-06 missing")?;
        Ok("lot-A/lot-B bio replicates & inj-01..06 tech IDs preserved".into())
    });

    // =========================================================================
    // CATEGORY 8 (C071..C080): 3D PDA Spectral Homogeneity, >1.2 AU Guard & WLS Calibration
    // =========================================================================
    let pda_demo = demo_pda_coeluting_saturation();
    let pda_data = pda_demo
        .run
        .channels
        .iter()
        .find_map(|c| c.pda.as_ref())
        .unwrap();

    run_case(&mut records, "C071", 8, "3D PDA >1.2 AU saturation guard triggers on 1.45+ AU apex", || {
        let r = analyze_pda_homogeneity(pda_data, pda_demo.saturated_peak_window.0, pda_demo.saturated_peak_window.1)
            .map_err(|e| e.to_string())?;
        check(r.max_absorbance_au > 1.2 && r.saturation_guard_triggered, "saturation guard did not fire")?;
        check(!r.homogeneous_pass, "saturated peak must not pass homogeneity")?;
        Ok(format!("max_abs={:.2} AU triggered saturation guard", r.max_absorbance_au))
    });

    run_case(&mut records, "C072", 8, "3D PDA catches co-eluting shifted-chromophore impurity", || {
        let r = analyze_pda_homogeneity(pda_data, pda_demo.impure_peak_window.0, pda_demo.impure_peak_window.1)
            .map_err(|e| e.to_string())?;
        check(r.coeluting_impurity_suspected && !r.homogeneous_pass, "co-eluting impurity missed")?;
        check(r.min_similarity < 0.99, format!("min_sim={} too high", r.min_similarity))?;
        Ok(format!("min_sim={:.4}, max_angle={:.2} deg -> impurity flagged", r.min_similarity, r.max_spectral_angle_deg))
    });

    run_case(&mut records, "C073", 8, "3D PDA clean unsaturated reference peak passes homogeneity", || {
        let r = analyze_pda_homogeneity(pda_data, pda_demo.clean_peak_window.0, pda_demo.clean_peak_window.1)
            .map_err(|e| e.to_string())?;
        check(r.homogeneous_pass && !r.saturation_guard_triggered && !r.coeluting_impurity_suspected, "clean peak failed")?;
        check(r.min_similarity > 0.9999, format!("min_sim={}", r.min_similarity))?;
        Ok(format!("clean peak min_sim={:.6}, max_abs={:.2} AU -> PASS", r.min_similarity, r.max_absorbance_au))
    });

    run_case(&mut records, "C074", 8, "PDA carries honest label & permanent co-eluting isomer caveat", || {
        let r = analyze_pda_homogeneity(pda_data, pda_demo.clean_peak_window.0, pda_demo.clean_peak_window.1)
            .map_err(|e| e.to_string())?;
        check(r.label == "PDA Spectral Homogeneity (Chromophore Similarity)", "wrong PDA label")?;
        check(r.permanent_caveat.contains("co-eluting isomers"), "missing permanent isomer caveat")?;
        Ok("mandatory PDA label and permanent isomer caveat verified".into())
    });

    let wls_demo = demo_wls_6point_calibration();

    run_case(&mut records, "C075", 8, "1/x^2 WLS beats OLS dramatically at low 0.5 ng/mL LOQ", || {
        let ols = fit_calibration_curve(&wls_demo.levels, CalibrationWeighting::Ols)
            .map_err(|e| e.to_string())?;
        let w2 = fit_calibration_curve(&wls_demo.levels, CalibrationWeighting::InvX2)
            .map_err(|e| e.to_string())?;
        check(
            w2.lowest_level_abs_relative_error_pct < 5.0,
            format!("1/x^2 LOQ err {:.2}% >= 5%", w2.lowest_level_abs_relative_error_pct),
        )?;
        check(
            w2.lowest_level_abs_relative_error_pct < ols.lowest_level_abs_relative_error_pct * 0.1,
            format!("1/x^2 ({:.1}%) did not crush OLS ({:.1}%)", w2.lowest_level_abs_relative_error_pct, ols.lowest_level_abs_relative_error_pct),
        )?;
        Ok(format!(
            "0.5 ng/mL LOQ abs rel err: 1/x^2={:.2}% vs OLS={:.1}%",
            w2.lowest_level_abs_relative_error_pct, ols.lowest_level_abs_relative_error_pct
        ))
    });

    run_case(&mut records, "C076", 8, "1/x WLS improves low-end accuracy over OLS", || {
        let ols = fit_calibration_curve(&wls_demo.levels, CalibrationWeighting::Ols)
            .map_err(|e| e.to_string())?;
        let w1 = fit_calibration_curve(&wls_demo.levels, CalibrationWeighting::InvX)
            .map_err(|e| e.to_string())?;
        check(
            w1.lowest_level_abs_relative_error_pct < ols.lowest_level_abs_relative_error_pct,
            "1/x WLS should beat OLS at LOQ",
        )?;
        Ok(format!(
            "1/x LOQ err={:.2}% vs OLS={:.1}%",
            w1.lowest_level_abs_relative_error_pct, ols.lowest_level_abs_relative_error_pct
        ))
    });

    run_case(&mut records, "C077", 8, "ISTD response ratio compensates for +/-15% injection volume drift", || {
        // Without ISTD, injection volume errors of +/-15% ruin linearity; with ISTD ratio, exact R2=1.0!
        let concs = [1.0, 5.0, 20.0, 100.0];
        let inj_factors = [0.85, 1.15, 0.90, 1.12];
        let levels: Vec<CalibrationLevel> = concs
            .iter()
            .zip(inj_factors.iter())
            .map(|(&c, &f)| CalibrationLevel {
                concentration: c,
                analyte_area: (0.05 * c) * 1000.0 * f,
                istd_area: Some(1000.0 * f),
            })
            .collect();
        let cal = fit_calibration_curve(&levels, CalibrationWeighting::InvX2)
            .map_err(|e| e.to_string())?;
        check(cal.uses_istd_ratio && cal.r_squared_weighted > 0.999999, "ISTD normalization failed")?;
        check((cal.slope - 0.05).abs() < 1e-12, "slope mismatch")?;
        Ok("ISTD ratio eliminated +/-15% injection volume drift (R2=1.000000)".into())
    });

    run_case(&mut records, "C078", 8, "ICH Q2(R2) exact LOQ/LOD = 10/3.3 ratio & finite positive values", || {
        let w2 = fit_calibration_curve(&wls_demo.levels, CalibrationWeighting::InvX2)
            .map_err(|e| e.to_string())?;
        check(w2.lod > 0.0 && w2.loq > w2.lod && w2.lod.is_finite(), "invalid LOD/LOQ")?;
        let ratio = w2.loq / w2.lod;
        check((ratio - (10.0 / 3.3)).abs() < 1e-12, format!("LOQ/LOD ratio {ratio} != 10/3.3"))?;
        Ok(format!("LOD={:.4} ng/mL, LOQ={:.4} ng/mL (ratio={ratio:.6})", w2.lod, w2.loq))
    });

    run_case(&mut records, "C079", 8, "predict_concentration recovers unknown QC sample within <3%", || {
        let w2 = fit_calibration_curve(&wls_demo.levels, CalibrationWeighting::InvX2)
            .map_err(|e| e.to_string())?;
        let true_c = 25.0_f64;
        let istd = 1000.0_f64;
        let resp = wls_demo.true_intercept + wls_demo.true_slope * true_c;
        let pred = w2.predict_concentration(resp * istd, Some(istd)).map_err(|e| e.to_string())?;
        let err_pct = 100.0 * (pred - true_c).abs() / true_c;
        check(err_pct < 3.0, format!("QC prediction error {err_pct:.2}%"))?;
        Ok(format!("predicted {pred:.3} ng/mL vs 25.000 ng/mL ({err_pct:.2}% err)"))
    });

    run_case(&mut records, "C080", 8, "Calibration rejects <3 levels or non-positive concentrations", || {
        let two = &wls_demo.levels[..2];
        check(fit_calibration_curve(two, CalibrationWeighting::InvX2).is_err(), "must reject <3 levels")?;
        let bad = vec![
            CalibrationLevel { concentration: 0.0, analyte_area: 1.0, istd_area: None },
            CalibrationLevel { concentration: 1.0, analyte_area: 10.0, istd_area: None },
            CalibrationLevel { concentration: 5.0, analyte_area: 50.0, istd_area: None },
        ];
        check(fit_calibration_curve(&bad, CalibrationWeighting::InvX2).is_err(), "must reject conc <= 0")?;
        Ok("rejected <3 levels and conc=0 cleanly".into())
    });

    // =========================================================================
    // CATEGORY 9 (C081..C090): ANDI-Chrom .cdf, Min-Max Pyramid, SVG/PDF & OSI Handoffs
    // =========================================================================
    let cdf_spec = SyntheticAndiCdfSpec {
        title: "ASTM E1947 Analytical Run".into(),
        detector_unit: "mAU".into(),
        retention_unit: "seconds".into(),
        actual_delay_time: 12.0,
        actual_sampling_interval: 0.5,
        ordinate_values: (0..200).map(|i| 2.0 + 150.0 * (-0.5 * ((i as f32 - 80.0) / 8.0).powi(2)).exp()).collect(),
        peak_retention_time: vec![52.0],
        peak_area: vec![1502.5],
    };

    run_case(&mut records, "C081", 9, "AndiChromCdf NetCDF-3 CDF-1 (classic 32-bit) round-trip", || {
        let bytes = write_synthetic_andi_cdf(&cdf_spec, false).map_err(|e| e.to_string())?;
        let parsed = AndiChromCdf::parse_bytes(&bytes, &limits).map_err(|e| e.to_string())?;
        check(parsed.cdf_version == 1 && parsed.run.channels[0].y.len() == 200, "CDF-1 mismatch")?;
        check(parsed.detector_unit == "mAU" && parsed.retention_unit == "seconds", "units mismatch")?;
        check(parsed.peaks.len() == 1 && (parsed.peaks[0].area - 1502.5).abs() < 1e-2, "peak table mismatch")?;
        Ok(format!("CDF-1 parsed {} bytes, 200 pts, 1 peak", bytes.len()))
    });

    run_case(&mut records, "C082", 9, "AndiChromCdf NetCDF-3 CDF-2 (64-bit offset) round-trip", || {
        let bytes = write_synthetic_andi_cdf(&cdf_spec, true).map_err(|e| e.to_string())?;
        let parsed = AndiChromCdf::parse_bytes(&bytes, &limits).map_err(|e| e.to_string())?;
        check(parsed.cdf_version == 2 && parsed.run.channels[0].y.len() == 200, "CDF-2 mismatch")?;
        Ok(format!("CDF-2 (64-bit) parsed {} bytes cleanly", bytes.len()))
    });

    run_case(&mut records, "C083", 9, "NativeWave1MzmlAdapter parses zlib 64-bit & raw 32-bit mzML", || {
        let mzml_bytes = build_synthetic_mzml(
            "lcms-01",
            &[
                SyntheticMzmlChrom {
                    id: "TIC".into(),
                    kind: ChannelKind::Tic,
                    times_min: vec![0.0, 1.0, 2.0, 3.0],
                    intensities: vec![1e4, 5e5, 2e5, 1e4],
                    zlib_compress: true,
                    use_64bit: true,
                },
                SyntheticMzmlChrom {
                    id: "EIC_524.2".into(),
                    kind: ChannelKind::Eic { target_mz: 524.2, ppm_tol: 10.0 },
                    times_min: vec![0.0, 1.0, 2.0, 3.0],
                    intensities: vec![100.0, 42_000.0, 8_000.0, 100.0],
                    zlib_compress: false,
                    use_64bit: false,
                },
            ],
        )
        .map_err(|e| e.to_string())?;
        let run = NativeWave1MzmlAdapter
            .parse_mzml(&mzml_bytes, &limits)
            .map_err(|e| e.to_string())?;
        check(run.channels.len() == 2 && run.modality == Modality::LcMs, "mzML channels mismatch")?;
        check((run.channels[0].y[1] - 5e5).abs() < 1e-6, "zlib 64-bit decode mismatch")?;
        check((run.channels[1].y[1] - 42_000.0).abs() < 1e-2, "raw 32-bit decode mismatch")?;
        Ok("parsed zlib-64bit TIC & raw-32bit EIC from mzML".into())
    });

    run_case(&mut records, "C084", 9, "MinMaxPyramid lossless spike preservation over 200k points", || {
        let n = 200_000usize;
        let x: Vec<f64> = (0..n).map(|i| i as f64 * 0.0001).collect();
        let mut y = vec![0.05_f64; n];
        y[123_456] = 9.99; // 1-sample ultra-narrow spike
        y[77_777] = -0.42; // 1-sample negative dip
        let pyr = MinMaxPyramid::build(x, y);
        let view = pyr.query_viewport(0.0, 20.0, 800);
        let vmax = view.iter().map(|p| p.y).fold(f64::NEG_INFINITY, f64::max);
        let vmin = view.iter().map(|p| p.y).fold(f64::INFINITY, f64::min);
        check(view.len() <= 2048, format!("too many viewport pts: {}", view.len()))?;
        check((vmax - 9.99).abs() < 1e-12 && (vmin + 0.42).abs() < 1e-12, "pyramid lost 1-sample extrema!")?;
        Ok(format!("200k pts -> {} viewport pts, exact max=9.99 & min=-0.42 preserved", view.len()))
    });

    run_case(&mut records, "C085", 9, "Semantic osi.panel.svg/1 layers + firewall pass for all 3 figure types", || {
        let pur = demo_his_sec_protein_purification();
        let pool = compute_pool_yield(&pur.run, &pur.recommended_pool_fractions, 0.45, None).unwrap();
        let svg1 = render_purification_figure_1a(&pur.run, Some(&pool), None, None, 0.45)
            .map_err(|e| e.to_string())?;

        let chi = demo_chiral_rider_butterfly();
        let chi_res = analyze_chiral_ee(&chi.sample, Some(&chi.racemate), MethodConvention::Usp621Harmonized, true).unwrap();
        let svg2 = render_chiral_butterfly(Some(&chi.racemate), &chi.sample, &chi_res)
            .map_err(|e| e.to_string())?;

        let svg3 = render_sec_stress_overlay(&sec_demo.runs, &sec_res, false)
            .map_err(|e| e.to_string())?;

        for (label, s) in [("purif", &svg1), ("chiral", &svg2), ("sec", &svg3)] {
            for layer in ["layer-axes", "layer-traces", "layer-fractions", "layer-annotations"] {
                check(s.contains(layer), format!("{label} SVG missing {layer}"))?;
            }
            let panel = export_osi_panel_svg(s, label, 920, 520).map_err(|e| e.to_string())?;
            check(panel.contract == "osi.panel.svg/1", "wrong contract")?;
        }
        Ok(format!("all 3 semantic SVGs ({}, {}, {} bytes) passed firewall", svg1.len(), svg2.len(), svg3.len()))
    });

    run_case(&mut records, "C086", 9, "Deterministic pure-Rust Vector PDF 1.4 structural validity", || {
        let pur = demo_his_sec_protein_purification();
        let pool = compute_pool_yield(&pur.run, &pur.recommended_pool_fractions, 0.45, None).unwrap();
        let p1 = render_purification_pdf(&pur.run, Some(&pool)).map_err(|e| e.to_string())?;
        let chi = demo_chiral_rider_butterfly();
        let chi_res = analyze_chiral_ee(&chi.sample, Some(&chi.racemate), MethodConvention::Usp621Harmonized, true).unwrap();
        let p2 = render_chiral_butterfly_pdf(Some(&chi.racemate), &chi.sample, &chi_res).map_err(|e| e.to_string())?;
        let p3 = render_sec_overlay_pdf(&sec_demo.runs, &sec_res).map_err(|e| e.to_string())?;

        for (name, bytes) in [("purif", &p1), ("chiral", &p2), ("sec", &p3)] {
            let text = String::from_utf8_lossy(bytes);
            check(text.starts_with("%PDF-1.4"), format!("{name} missing %PDF-1.4"))?;
            check(text.contains("xref") && text.contains("trailer") && text.contains("startxref") && text.ends_with("%%EOF\n"), format!("{name} invalid PDF trailer"))?;
        }
        Ok(format!("3 valid Vector PDF 1.4 documents ({}, {}, {} bytes)", p1.len(), p2.len(), p3.len()))
    });

    run_case(&mut records, "C087", 9, "OSI Handoff: import_pstash_construct preserves unconfirmed pathlength", || {
        let mut pur = demo_his_sec_protein_purification();
        pur.run.column.flow_cell_pathlength_mm = None;
        pur.run.column.molecular_weight_da = None;
        pur.run.column.extinction_coeff_m_inv_cm_inv = None;
        let imported = import_pstash_construct(&pur.pstash_construct_json, Some(&mut pur.run))
            .map_err(|e| e.to_string())?;
        check((imported.molecular_weight_da - 48_500.0).abs() < 1e-6, "MW not imported")?;
        check(pur.run.column.extinction_coeff_m_inv_cm_inv == Some(54_200.0), "eps280 not applied")?;
        check(pur.run.column.flow_cell_pathlength_mm.is_none(), "must NEVER auto-fill pathlength")?;
        Ok("pStash MW/eps280/sequenceId imported; pathlength stayed honestly None".into())
    });

    run_case(&mut records, "C088", 9, "OSI Handoff v2: export_pixelogy_gel_manifest", || {
        let pur = demo_his_sec_protein_purification();
        let pool = compute_pool_yield(&pur.run, &pur.recommended_pool_fractions, 0.45, None).unwrap();
        let h = export_pixelogy_gel_manifest(&pur.run, &pool, Some(48.5), 15.0)
            .map_err(|e| e.to_string())?;
        check(h.envelope.schema_version == "osi-handoff-v2" && h.envelope.to_app == "pixelogy", "envelope mismatch")?;
        check(h.payload.lanes.len() == 7, "expected Load|FT|Wash|C1..C4 (7 lanes)")?;
        check(h.payload.lanes[0].lane_label == "Load" && h.payload.lanes[3].lane_label == "C1", "lane labels wrong")?;
        check(h.payload.lanes[3].estimated_ug_per_lane.unwrap_or(0.0) > 10.0, "ug/lane estimate missing")?;
        Ok(format!("Pixelogy handoff: 7 lanes, C1 est={:.1} ug/lane", h.payload.lanes[3].estimated_ug_per_lane.unwrap()))
    });

    run_case(&mut records, "C089", 9, "OSI Handoff v2: SigCurve kinetics & FigSmith panel envelopes", || {
        let sig_h = export_sigcurve_kinetics(&sec_res, &sec_demo.runs).map_err(|e| e.to_string())?;
        check(sig_h.envelope.to_app == "sigcurve" && sig_h.payload.rows.len() == 6, "SigCurve rows wrong")?;
        check(sig_h.payload.rows[0].biological_replicate_id == "lot-A" && sig_h.payload.rows[0].technical_injection_id == "inj-01", "replicate IDs wrong")?;

        let svg = render_sec_stress_overlay(&sec_demo.runs, &sec_res, false).unwrap();
        let fig_h = export_figsmith_panel(
            &svg,
            "IgG SEC Stress",
            "igg_sec_stress.svg",
            sec_demo.runs[0].raw_sha256.clone(),
            vec![sec_demo.runs[0].raw_sha256.clone()],
        )
        .map_err(|e| e.to_string())?;
        check(fig_h.envelope.payload_contract == "osi.panel.svg/1", "wrong FigSmith contract")?;
        check(fig_h.envelope.clean_sha256.as_ref().is_some_and(|s| s.len() == 64), "missing cleanSha256")?;
        // Verify UUID v7 nibble (`7` at index 14 of canonical hyphenated UUID)
        check(fig_h.envelope.artifact_id.as_bytes().get(14) == Some(&b'7'), "artifactId must be UUID v7")?;
        Ok("SigCurve & FigSmith osi-handoff-v2 envelopes verified".into())
    });

    run_case(&mut records, "C090", 9, "ChromSession thread-safety, undo/redo & osi-app.v2 manifest", || {
        let sess = ChromSession::new();
        sess.load_demo(DemoDatasetId::HisSecProteinPurification).map_err(|e| e.to_string())?;
        sess.set_delay_volume(0.85).map_err(|e| e.to_string())?;
        sess.set_convention(MethodConvention::FoleyDorseyEmg).map_err(|e| e.to_string())?;
        check(sess.snapshot().unwrap().convention == MethodConvention::FoleyDorseyEmg, "convention not updated")?;
        check(sess.undo().unwrap(), "undo failed")?;
        check(sess.snapshot().unwrap().convention == MethodConvention::Usp621Harmonized, "undo did not restore")?;
        check(sess.redo().unwrap(), "redo failed")?;
        check(sess.snapshot().unwrap().convention == MethodConvention::FoleyDorseyEmg, "redo did not restore")?;

        // Concurrent reader threads
        let handles: Vec<_> = (0..4)
            .map(|_| {
                let s = sess.clone();
                thread::spawn(move || s.query_channel_viewport("demo-his-sec-01", "uv280", 0.0, 30.0, 200).unwrap().len())
            })
            .collect();
        for h in handles {
            check(h.join().unwrap() > 10, "concurrent pyramid query failed")?;
        }

        let m = osi_app_v2_manifest();
        check(m["schemaVersion"] == "osi-app.v2" && m["discipline"] == "analysis", "manifest schema/discipline wrong")?;
        check(m["v1Compat"]["urlScheme"] == CHROMSMITH_URI_SCHEME, "URI scheme mismatch")?;
        let desktop_str = CHROMSMITH_DESKTOP_PORT.to_string();
        let cli_str = CHROMSMITH_CLI_PORT.to_string();
        check(
            m["entrypoint"]["env"]["CHROMSMITH_DESKTOP_PORT"].as_str() == Some(desktop_str.as_str()),
            "desktop port mismatch",
        )?;
        check(
            m["entrypoint"]["env"]["CHROMSMITH_CLI_PORT"].as_str() == Some(cli_str.as_str()),
            "CLI port mismatch",
        )?;
        Ok("ChromSession undo/redo, 4-thread concurrency, and osi-app.v2.json verified".into())
    });

    // =========================================================================
    // CATEGORY 10 (C091..C100): Security, Decompression Bombs, Truncated Files, NaN/Inf, Closed-Vendor
    // =========================================================================
    run_case(&mut records, "C091", 10, "ZIP decompression bomb rejected with DecompressionBomb", || {
        let bomb = write_zip_entries(&[ZipEntryInput {
            name: "Chrom.1.Xml".into(),
            data: vec![b'A'; 4 * 1024 * 1024],
            compress: true,
        }])
        .unwrap();
        let tight = IoLimits {
            max_uncompressed_bytes: 512 * 1024,
            max_compression_ratio: 50.0,
            ..IoLimits::default()
        };
        let err = PurificationZipArchive::parse_bytes(&bomb, &tight).unwrap_err();
        check(matches!(err, ChromIoError::DecompressionBomb(_)), format!("unexpected err: {err}"))?;
        Ok("4 MB high-ratio ZIP bomb blocked cleanly".into())
    });

    run_case(&mut records, "C092", 10, "ZIP path traversal (../../etc/passwd) rejected", || {
        // Construct a raw ZIP with path traversal by bypassing writer validation via valid zip + byte patch
        let mut raw = write_zip_entries(&[ZipEntryInput {
            name: "aa/bb/passwd".into(),
            data: b"x".to_vec(),
            compress: false,
        }])
        .unwrap();
        // Patch both LFH and CDH occurrences of "aa/bb/passwd" -> "../../passwd"
        let needle = b"aa/bb/passwd";
        let repl = b"../../passwd";
        let mut patched = 0usize;
        for i in 0..raw.len().saturating_sub(needle.len()) {
            if &raw[i..i + needle.len()] == needle {
                raw[i..i + needle.len()].copy_from_slice(repl);
                patched += 1;
            }
        }
        check(patched == 2, "test setup failed to patch LFH+CDH")?;
        let err = PurificationZipArchive::parse_bytes(&raw, &limits).unwrap_err();
        check(matches!(err, ChromIoError::ZipPathTraversal(_)), format!("unexpected err: {err}"))?;
        Ok("ZIP path traversal '../../passwd' blocked".into())
    });

    run_case(&mut records, "C093", 10, "Truncated ZIP archive returns typed error (zero panic)", || {
        let err = PurificationZipArchive::parse_bytes(b"PK\x03\x04truncated", &limits).unwrap_err();
        check(matches!(err, ChromIoError::InvalidArchive(_)), format!("unexpected err: {err}"))?;
        Ok("truncated ZIP rejected cleanly".into())
    });

    run_case(&mut records, "C094", 10, "OLE2/CFB cyclic FAT sector chain triggers CfbCycleDetected", || {
        let spec = SyntheticLegacyResSpec {
            run_id: "cyc".into(),
            title: "Cycle Test".into(),
            injection_time_min: 0.0,
            curves: vec![SyntheticLegacyCurve {
                stream_name: "UV_280".into(),
                kind: ChannelKind::UvAbsorbance { wavelength_nm: 280.0 },
                y_unit: "AU".into(),
                times_min: vec![0.0, 1.0],
                values: vec![0.1, 0.2],
            }],
            fractions: vec![],
            column: ColumnMetadata::default(),
        };
        let valid = build_synthetic_legacy_res(&spec).unwrap();
        let cyclic = inject_cfb_fat_cycle(valid);
        let err = LegacyResCompound::parse_bytes(&cyclic, &limits).unwrap_err();
        check(matches!(err, ChromIoError::CfbCycleDetected { .. }), format!("unexpected err: {err}"))?;
        Ok("CFB self-looping FAT cycle caught immediately without infinite loop".into())
    });

    run_case(&mut records, "C095", 10, "Truncated OLE2/CFB .res archive rejected safely", || {
        let mut trunc = vec![0u8; 600];
        trunc[0..8].copy_from_slice(&[0xD0, 0xCF, 0x11, 0xE0, 0xA1, 0xB1, 0x1A, 0xE1]);
        trunc[26..28].copy_from_slice(&3u16.to_le_bytes());
        trunc[30..32].copy_from_slice(&9u16.to_le_bytes());
        trunc[32..34].copy_from_slice(&6u16.to_le_bytes());
        trunc[44..48].copy_from_slice(&1u32.to_le_bytes());
        let err = LegacyResCompound::parse_bytes(&trunc, &limits).unwrap_err();
        check(matches!(err, ChromIoError::CfbBoundsError(_) | ChromIoError::TruncatedInput(_)), format!("unexpected err: {err}"))?;
        Ok("truncated CFB rejected cleanly".into())
    });

    run_case(&mut records, "C096", 10, "Truncated NetCDF-3 .cdf archive rejected safely", || {
        let mut bytes = write_synthetic_andi_cdf(&cdf_spec, false).unwrap();
        bytes.truncate(bytes.len() / 2);
        let err = AndiChromCdf::parse_bytes(&bytes, &limits).unwrap_err();
        check(matches!(err, ChromIoError::TruncatedInput(_)), format!("unexpected err: {err}"))?;
        Ok("truncated ANDI-Chrom .cdf rejected cleanly".into())
    });

    run_case(&mut records, "C097", 10, "XML DTD/ENTITY bomb and excessive depth blocked", || {
        let dtd_xml = r#"<?xml version="1.0"?><!DOCTYPE foo [<!ENTITY lol "lol">]><root>&lol;</root>"#;
        let err1 = parse_xml_guarded(dtd_xml, 32).unwrap_err();
        check(matches!(err1, ChromIoError::InvalidXml(_)), "DTD/ENTITY must be rejected")?;

        let mut deep = String::new();
        for _ in 0..80 {
            deep.push_str("<a>");
        }
        for _ in 0..80 {
            deep.push_str("</a>");
        }
        let err2 = parse_xml_guarded(&deep, 32).unwrap_err();
        check(matches!(err2, ChromIoError::XmlDepthExceeded { max_depth: 32 }), "depth bomb must fail")?;
        Ok("XML DTD/ENTITY and 80-deep nesting bombs blocked".into())
    });

    run_case(&mut records, "C098", 10, "NaN and Inf rejected in binary curves and CSV tables", || {
        let csv_nan = "Time_min,UV_280\n0.0,0.1\n1.0,NaN\n2.0,0.2\n";
        let err1 = parse_tabular_chromatogram(csv_nan.as_bytes(), "bad", &limits).unwrap_err();
        check(matches!(err1, ChromIoError::NonFiniteData { .. }), format!("unexpected err: {err1}"))?;

        let csv_inf = "Time_min,UV_280\n0.0,0.1\n1.0,inf\n2.0,0.2\n";
        let err2 = parse_tabular_chromatogram(csv_inf.as_bytes(), "bad", &limits).unwrap_err();
        check(matches!(err2, ChromIoError::NonFiniteData { .. }), format!("unexpected err: {err2}"))?;
        Ok("NaN and Inf rejected with ChromIoError::NonFiniteData".into())
    });

    run_case(&mut records, "C099", 10, "Zero-flow profile rejected & SVG firewall blocks XSS/external images", || {
        let err_flow = TimeVolumeMap::from_flow_profile(&[0.0, 5.0, 10.0], &[0.0, 0.0, 0.0], 0.0)
            .unwrap_err();
        check(err_flow == ChromModelError::ZeroFlow, "expected ZeroFlow error")?;

        for bad_svg in [
            "<svg><script>alert(1)</script></svg>",
            "<svg onload=\"evil()\"></svg>",
            "<svg><image href=\"https://evil.example/x.png\"/></svg>",
        ] {
            let e = assert_svg_firewall_clean(bad_svg).unwrap_err();
            check(matches!(e, ChromRenderError::SvgFirewallViolation(_)), "firewall missed XSS")?;
        }
        Ok("ZeroFlow rejected and 3 SVG firewall XSS/image payloads blocked".into())
    });

    run_case(&mut records, "C100", 10, "ClosedVendorBridge detects .raw, .wiff, .wiff2, .d & magic header", || {
        for name in ["run.raw", "run.wiff", "run.wiff2", "run.d"] {
            let err = ClosedVendorBridge::reject_if_closed_vendor(Path::new(name), None).unwrap_err();
            match err {
                ChromIoError::ClosedVendorFormat { recommended_open_format, .. } => {
                    check(recommended_open_format == "mzML", "must recommend mzML")?;
                }
                other => return Err(format!("unexpected error for {name}: {other}")),
            }
        }
        let mut magic = [0u8; 24];
        magic[0..18].copy_from_slice(&[
            0x01, 0xA1, b'F', 0, b'i', 0, b'n', 0, b'n', 0, b'i', 0, b'g', 0, b'a', 0, b'n', 0,
        ]);
        let err_magic = ClosedVendorBridge::reject_if_closed_vendor(Path::new("mystery.bin"), Some(&magic))
            .unwrap_err();
        check(matches!(err_magic, ChromIoError::ClosedVendorFormat { .. }), "magic detection failed")?;
        Ok("all 4 closed vendor extensions + binary magic rejected with mzML guidance".into())
    });

    // =========================================================================
    // Aggregate scorecard & write docs/benchmarks/CHROM-100.{json,md}
    // =========================================================================
    assert_eq!(records.len(), 100, "CHROM-100 must execute exactly 100 cases");

    let total_latency_ms = suite_t0.elapsed().as_secs_f64() * 1000.0;
    let passed_cases = records.iter().filter(|r| r.passed).count();
    let failed_cases = records.len() - passed_cases;

    let mut categories = Vec::with_capacity(10);
    for cat in 1..=10 {
        let cat_cases: Vec<&CaseRecord> = records.iter().filter(|r| r.category == cat).collect();
        let cat_passed = cat_cases.iter().filter(|r| r.passed).count();
        let cat_ms = cat_cases.iter().map(|r| r.latency_us as f64).sum::<f64>() / 1000.0;
        categories.push(CategoryScore {
            category: cat,
            name: CAT_NAMES[cat - 1].into(),
            passed: cat_passed,
            total: cat_cases.len(),
            latency_ms: (cat_ms * 1000.0).round() / 1000.0,
        });
    }

    let report = Chrom100Report {
        suite: "CHROM-100".into(),
        version: env!("CARGO_PKG_VERSION").into(),
        posture: POSTURE_NOTICE.into(),
        total_cases: records.len(),
        passed_cases,
        failed_cases,
        total_latency_ms: (total_latency_ms * 1000.0).round() / 1000.0,
        categories: categories.clone(),
        cases: records.clone(),
    };

    // Locate repo root from CARGO_MANIFEST_DIR (crates/chrom-cli -> ../..)
    let manifest_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    let repo_root = manifest_dir
        .parent()
        .and_then(|p| p.parent())
        .expect("workspace root");
    let bench_dir = repo_root.join("docs").join("benchmarks");
    fs::create_dir_all(&bench_dir).expect("create docs/benchmarks");

    let json_path = bench_dir.join("CHROM-100.json");
    let json_text = serde_json::to_string_pretty(&report).expect("serialize CHROM-100.json");
    fs::write(&json_path, json_text).expect("write CHROM-100.json");

    let mut md = String::new();
    let _ = writeln!(&mut md, "# CHROM-100 Analytical & Security Benchmark Report\n");
    let _ = writeln!(&mut md, "- **Version:** `ChromSmith v{}`", report.version);
    let _ = writeln!(&mut md, "- **Posture:** {}", report.posture);
    let _ = writeln!(
        &mut md,
        "- **Overall Score:** **{}/{} PASS** ({} failed)",
        report.passed_cases, report.total_cases, report.failed_cases
    );
    let _ = writeln!(
        &mut md,
        "- **Total Suite Latency:** `{:.2} ms`\n",
        report.total_latency_ms
    );
    let _ = writeln!(&mut md, "## Category Scorecard\n");
    let _ = writeln!(&mut md, "| Cat | Category | Pass / Total | Latency (ms) |");
    let _ = writeln!(&mut md, "|---:|---|---:|---:|");
    for c in &categories {
        let _ = writeln!(
            &mut md,
            "| {} | {} | {}/{} | {:.3} |",
            c.category, c.name, c.passed, c.total, c.latency_ms
        );
    }
    let _ = writeln!(&mut md, "\n## All 100 Cases\n");
    let _ = writeln!(&mut md, "| ID | Cat | Status | Latency (us) | Case | Verification Detail |");
    let _ = writeln!(&mut md, "|---|---:|---|---:|---|---|");
    for r in &records {
        let status = if r.passed { "PASS" } else { "FAIL" };
        let _ = writeln!(
            &mut md,
            "| {} | {} | {} | {} | {} | {} |",
            r.id, r.category, status, r.latency_us, r.name, r.detail
        );
    }

    let md_path = bench_dir.join("CHROM-100.md");
    fs::write(&md_path, &md).expect("write CHROM-100.md");

    println!("\n=== CHROM-100 BENCHMARK SCORECARD ===");
    for c in &categories {
        println!(
            "Cat {:02}: {:2}/{:2} PASS ({:6.3} ms) — {}",
            c.category, c.passed, c.total, c.latency_ms, c.name
        );
    }
    println!(
        "TOTAL: {}/{} PASS in {:.2} ms (written to {} and {})",
        report.passed_cases,
        report.total_cases,
        report.total_latency_ms,
        json_path.display(),
        md_path.display()
    );

    if failed_cases > 0 {
        for r in records.iter().filter(|r| !r.passed) {
            eprintln!("FAILED {}: {} -> {}", r.id, r.name, r.detail);
        }
        panic!("CHROM-100 had {failed_cases} failing case(s)");
    }
}
