#![forbid(unsafe_code)]

use chrom_dsp::{
    BaselineMethod, CalibrationLevel, CalibrationWeighting, MethodConvention, PeakDetectionConfig,
    SecStandardPoint, analyze_chiral_ee, analyze_pda_homogeneity, compute_baseline,
    compute_pool_yield, detect_and_integrate_peaks, estimate_apparent_sec_mw,
    fit_calibration_curve,
};
use chrom_model::{
    AxisUnit, ChannelKind, ChromChannel, ChromRun, ColumnMetadata, DelayVolumeConfig, FractionMark,
    Modality, POSTURE_NOTICE, PdaMatrixData, SampleMetadata, TimeVolumeMap,
};

#[test]
fn wls_lod_loq_not_inflated_by_adding_high_concentration_standards() {
    // Proportional 2% heteroscedastic noise across low-to-mid range
    let base_concs = [0.5, 1.0, 2.0, 5.0, 10.0, 25.0, 50.0];
    let errs = [0.02, -0.02, 0.02, -0.02, 0.02, -0.02, 0.02];
    let make_lvls = |cs: &[f64], es: &[f64]| -> Vec<CalibrationLevel> {
        cs.iter()
            .zip(es.iter())
            .map(|(&c, &e)| CalibrationLevel {
                concentration: c,
                analyte_area: 100.0 * c * (1.0 + e),
                istd_area: None,
            })
            .collect()
    };

    let narrow = fit_calibration_curve(&make_lvls(&base_concs, &errs), CalibrationWeighting::InvX2)
        .unwrap();

    let mut wide_concs = base_concs.to_vec();
    wide_concs.extend_from_slice(&[500.0, 1000.0, 5000.0, 10_000.0]);
    let mut wide_errs = errs.to_vec();
    wide_errs.extend_from_slice(&[-0.02, 0.02, -0.02, 0.02]);
    let wide = fit_calibration_curve(&make_lvls(&wide_concs, &wide_errs), CalibrationWeighting::InvX2)
        .unwrap();

    assert!(
        wide.lod <= narrow.lod * 1.05,
        "adding high-conc standards must NOT inflate WLS LOD: narrow={}, wide={}",
        narrow.lod,
        wide.lod
    );
    assert!(((wide.loq / wide.lod) - (10.0 / 3.3)).abs() < 1e-12);
}

#[test]
fn wls_lowest_level_error_checks_all_replicates() {
    let lvls = vec![
        CalibrationLevel { concentration: 1.0, analyte_area: 100.0, istd_area: None },
        CalibrationLevel { concentration: 1.0, analyte_area: 118.0, istd_area: None }, // bad replicate!
        CalibrationLevel { concentration: 10.0, analyte_area: 1000.0, istd_area: None },
        CalibrationLevel { concentration: 50.0, analyte_area: 5000.0, istd_area: None },
    ];
    let cal = fit_calibration_curve(&lvls, CalibrationWeighting::InvX2).unwrap();
    assert!(
        cal.lowest_level_abs_relative_error_pct > 5.0,
        "must capture worst replicate at lowest conc, got {}",
        cal.lowest_level_abs_relative_error_pct
    );
}

#[test]
fn pda_linear_gradient_baseline_no_false_heterogeneity_and_ragged_rejected() {
    let rt: Vec<f64> = (0..41).map(|i| 4.0 + i as f64 * 0.05).collect();
    let wl: Vec<f64> = (0..15).map(|i| 220.0 + i as f64 * 10.0).collect();
    // Single pure chromophore sitting on a steep linearly drifting mobile-phase UV gradient
    let mut mat = Vec::new();
    for &t in &rt {
        let env = 0.6 * (-0.5 * ((t - 5.0) / 0.18).powi(2)).exp();
        let drift = 0.05 * (t - 4.0); // strong linear gradient baseline drift!
        let row: Vec<f64> = wl
            .iter()
            .map(|&w| {
                let spec = (-0.5 * ((w - 260.0) / 18.0).powi(2)).exp();
                let grad_spec = (-0.015 * (w - 220.0)).exp();
                env * spec + drift * grad_spec
            })
            .collect();
        mat.push(row);
    }
    let pda = PdaMatrixData {
        retention_times_min: rt.clone(),
        wavelengths_nm: wl.clone(),
        absorbance_au: mat,
        intensity_unit: "AU".into(),
    };
    let res = analyze_pda_homogeneity(&pda, 4.0, 6.0).unwrap();
    assert!(
        res.homogeneous_pass && res.min_similarity > 0.999,
        "linear gradient drift caused false heterogeneity: min_sim={}",
        res.min_similarity
    );

    // PDA matrix in raw detector counts (MS:1000131) with amplitude ~20,000 must NOT
    // trigger the Beer-Lambert > 1.2 AU optical saturation guard, and must emit an info note.
    let counts_mat: Vec<Vec<f64>> = pda
        .absorbance_au
        .iter()
        .map(|row| row.iter().map(|&v| v * 25_000.0).collect())
        .collect();
    let pda_counts = PdaMatrixData {
        retention_times_min: rt.clone(),
        wavelengths_nm: wl.clone(),
        absorbance_au: counts_mat,
        intensity_unit: "number of detector counts".into(),
    };
    let counts_res = analyze_pda_homogeneity(&pda_counts, 4.0, 6.0).unwrap();
    assert!(
        !counts_res.saturation_guard_triggered,
        "detector-counts PDA must NOT trigger Beer-Lambert > 1.2 AU guard"
    );
    assert!(
        counts_res.homogeneous_pass,
        "pure detector-counts PDA should pass homogeneity"
    );
    assert!(
        counts_res
            .warnings
            .iter()
            .any(|w| w.contains("number of detector counts")),
        "missing informational unit note in warnings: {:?}",
        counts_res.warnings
    );

    // Ragged row must return Err instead of panicking
    let mut ragged = pda;
    ragged.absorbance_au[5].pop();
    assert!(analyze_pda_homogeneity(&ragged, 4.0, 6.0).is_err());
}

#[test]
fn chiral_racemate_rt_mismatch_refuses_certification_and_seconds_supported() {
    let make_run = |id: &str, r1: f64, r2: f64, a1: f64, a2: f64, unit: AxisUnit| -> ChromRun {
        let scale = if unit == AxisUnit::Seconds { 60.0 } else { 1.0 };
        let x: Vec<f64> = (0..1001).map(|i| (4.0 + i as f64 * 0.01) * scale).collect();
        let y: Vec<f64> = x
            .iter()
            .map(|&xv| {
                let t = xv / scale;
                0.002
                    + a1 * (-0.5 * ((t - r1) / 0.10).powi(2)).exp()
                    + a2 * (-0.5 * ((t - r2) / 0.10).powi(2)).exp()
            })
            .collect();
        ChromRun {
            id: id.into(),
            title: id.into(),
            raw_sha256: "0".repeat(64),
            modality: Modality::ChiralHplc,
            channels: vec![ChromChannel {
                id: "uv".into(),
                name: "UV 254".into(),
                kind: ChannelKind::UvAbsorbance {
                    wavelength_nm: 254.0,
                },
                x_unit: unit,
                y_unit: "AU".into(),
                x,
                y,
                pda: None,
            }],
            fractions: vec![],
            events: vec![],
            time_volume_map: TimeVolumeMap::from_constant_flow(4.0, 14.0, 1.0, 0.0).unwrap(),
            delay_config: DelayVolumeConfig::default(),
            column: ColumnMetadata::default(),
            sample: SampleMetadata::default(),
            posture_notice: POSTURE_NOTICE.into(),
            integration_overrides: None,
        }
    };

    // Matched sample in Seconds vs racemate in Minutes -> MUST certify!
    let rac = make_run("rac", 7.0, 9.0, 0.5, 0.5, AxisUnit::Minutes);
    let sam_sec = make_run("sam-sec", 7.0, 9.0, 0.9, 0.1, AxisUnit::Seconds);
    let ok = analyze_chiral_ee(&sam_sec, Some(&rac), MethodConvention::Usp621Harmonized, true)
        .unwrap();
    assert!(ok.certified && (ok.ee_percent - 80.0).abs() < 1.0);

    // Mismatched sample RTs (6.0 & 11.5 vs racemate 7.0 & 9.0) -> MUST refuse certification!
    let sam_bad = make_run("sam-bad", 6.0, 11.5, 0.9, 0.1, AxisUnit::Minutes);
    let bad = analyze_chiral_ee(&sam_bad, Some(&rac), MethodConvention::Usp621Harmonized, true)
        .unwrap();
    assert!(!bad.certified, "mismatched racemate RTs must refuse certification");
    assert!(bad.warnings.iter().any(|w| w.contains("mismatch")));

    // Solvent-front / large impurity peak at RT=4.8 min must NOT corrupt perp_drop_ee_percent
    // when paired racemate anchors enantiomers at 7.0 & 9.0 min!
    let mut sam_with_solvent = make_run("sam-solv", 7.0, 9.0, 0.9, 0.1, AxisUnit::Minutes);
    let sx = sam_with_solvent.channels[0].x.clone();
    for (i, &t) in sx.iter().enumerate() {
        sam_with_solvent.channels[0].y[i] += 2.5 * (-0.5 * ((t - 4.8) / 0.12).powi(2)).exp();
    }
    let res_solv = analyze_chiral_ee(
        &sam_with_solvent,
        Some(&rac),
        MethodConvention::Usp621Harmonized,
        true,
    )
    .unwrap();
    assert!(res_solv.certified);
    assert!(
        (res_solv.ee_percent - 80.0).abs() < 1.0,
        "ee_percent corrupted by solvent front: {}",
        res_solv.ee_percent
    );
    assert!(
        (res_solv.perp_drop_ee_percent - 80.0).abs() < 1.0,
        "perp_drop_ee_percent compared against solvent front instead of racemate RTs: {}",
        res_solv.perp_drop_ee_percent
    );
}

#[test]
fn sec_non_negative_calibration_slope_is_rejected() {
    let bad_stds = vec![
        SecStandardPoint { name: "Small".into(), elution_volume_ml: 10.0, molecular_weight_kda: 15.0 },
        SecStandardPoint { name: "Large".into(), elution_volume_ml: 16.0, molecular_weight_kda: 600.0 },
    ];
    assert!(estimate_apparent_sec_mw(13.0, 8.0, 22.0, &bad_stds).is_err());
}

#[test]
fn pool_yield_continuous_baseline_no_sawtooth_across_multi_fractions() {
    // Sloping buffer baseline 0.02 + 0.01*V plus Gaussian peak at V=14.0
    let x: Vec<f64> = (0..2501).map(|i| i as f64 * 0.01).collect();
    let y: Vec<f64> = x
        .iter()
        .map(|&v| 0.02 + 0.01 * v + 0.5 * (-0.5 * ((v - 14.0) / 0.5).powi(2)).exp())
        .collect();
    let make_run = |fracs: Vec<FractionMark>| ChromRun {
        id: "saw".into(),
        title: "saw".into(),
        raw_sha256: "0".repeat(64),
        modality: Modality::Purification,
        channels: vec![ChromChannel {
            id: "uv280".into(),
            name: "UV 280".into(),
            kind: ChannelKind::UvAbsorbance {
                wavelength_nm: 280.0,
            },
            x_unit: AxisUnit::Milliliters,
            y_unit: "AU".into(),
            x: x.clone(),
            y: y.clone(),
            pda: None,
        }],
        fractions: fracs,
        events: vec![],
        time_volume_map: TimeVolumeMap::from_constant_flow(0.0, 25.0, 1.0, 0.0).unwrap(),
        delay_config: DelayVolumeConfig::default(),
        column: ColumnMetadata {
            flow_cell_pathlength_mm: Some(2.0),
            extinction_coeff_m_inv_cm_inv: Some(50_000.0),
            molecular_weight_da: Some(50_000.0),
            ..ColumnMetadata::default()
        },
        sample: SampleMetadata::default(),
        posture_notice: POSTURE_NOTICE.into(),
        integration_overrides: None,
    };

    // Splitting [12, 16] into 4 sub-fractions must give the EXACT same integrated area as 1 fraction!
    let r1 = make_run(vec![FractionMark {
        id: "F1".into(),
        label: "F1".into(),
        start_volume_ml: 12.0,
        end_volume_ml: 16.0,
        start_time_min: None,
        end_time_min: None,
        tube_index: 0,
    }]);
    let r4 = make_run((0..4).map(|k| FractionMark {
        id: format!("F{}", k + 1),
        label: format!("F{}", k + 1),
        start_volume_ml: 12.0 + k as f64,
        end_volume_ml: 13.0 + k as f64,
        start_time_min: None,
        end_time_min: None,
        tube_index: k,
    }).collect());

    let y1 = compute_pool_yield(&r1, &["F1".into()], 0.0, None).unwrap();
    let y4 = compute_pool_yield(
        &r4,
        &["F1".into(), "F2".into(), "F3".into(), "F4".into()],
        0.0,
        None,
    )
    .unwrap();
    assert!(
        (y1.integrated_au_ml - y4.integrated_au_ml).abs() < 1e-6,
        "per-fraction sawtooth bias detected: 1-frac={} vs 4-frac={}",
        y1.integrated_au_ml,
        y4.integrated_au_ml
    );
}

#[test]
fn rolling_ball_deque_respects_void_mask_and_flattop_apex_centered() {
    let x: Vec<f64> = (0..201).map(|i| i as f64 * 0.1).collect();
    let mut y: Vec<f64> = x.iter().map(|&t| 0.05 + 0.002 * t).collect();
    // Large negative dip inside masked void region [2.0, 3.0]
    let mut mask = vec![false; x.len()];
    for i in 20..=30 {
        y[i] = -2.0;
        mask[i] = true;
    }
    let rb = compute_baseline(&y, BaselineMethod::RollingBall { window_points: 21 }, Some(&mask))
        .unwrap();
    assert!(rb[25] > 0.0, "masked void dip should not pull rolling ball negative: {}", rb[25]);

    // Flat-top saturated peak spanning indices 95..=105 (center = 100 -> x = 10.0)
    let mut y_flat = vec![0.0_f64; x.len()];
    for i in 0..x.len() {
        let g = 2.0 * (-0.5 * ((x[i] - 10.0) / 0.8).powi(2)).exp();
        y_flat[i] = g.min(1.5);
    }
    let sum = detect_and_integrate_peaks(&x, &y_flat, &PeakDetectionConfig::default()).unwrap();
    assert_eq!(sum.peaks.len(), 1);
    assert!(
        (sum.peaks[0].retention_x - 10.0).abs() <= 0.11,
        "flat-top apex not centered: got {}",
        sum.peaks[0].retention_x
    );
}
