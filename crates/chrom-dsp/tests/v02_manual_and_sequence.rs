#![forbid(unsafe_code)]

use std::collections::HashMap;

use chrom_dsp::{
    BaselineMethod, CHROM_METHOD_FORMAT_VERSION, CalibrationWeighting, EmgParams, InjectionRole,
    MethodConvention, PeakDetectionConfig, ProcessingMethod, SeparationMode, SequenceInjectionRow,
    TargetCompoundSpec, apply_manual_baseline_anchors, compute_baseline, detect_and_integrate_peaks,
    eval_emg, evaluate_sequence_batch, integrate_with_manual_overrides, merge_manual_peaks,
    peaks_to_manual_specs, split_manual_peak,
};
use chrom_model::{
    AxisUnit, ChannelKind, ChromChannel, ChromRun, ColumnMetadata, DelayVolumeConfig,
    ManualBaselineAnchor, ManualPeakMode, ManualPeakSpec, Modality, POSTURE_NOTICE,
    RunIntegrationOverrides, SampleMetadata, TimeVolumeMap, sha256_hex,
};

#[test]
fn manual_baseline_anchors_boundaries_skim_and_split_merge() {
    let n = 1001usize;
    let x: Vec<f64> = (0..n).map(|i| 4.0 + (i as f64) * 10.0 / ((n - 1) as f64)).collect();
    // Tailed major peak at 8.0 + small rider peak at 9.35 on sloping baseline
    let y_raw: Vec<f64> = x
        .iter()
        .map(|&t| {
            let base = 0.01 + 0.002 * (t - 4.0);
            let major = eval_emg(
                t,
                EmgParams {
                    area: 0.986,
                    mu: 8.0,
                    sigma: 0.10,
                    tau: 0.28,
                },
            );
            let minor = eval_emg(
                t,
                EmgParams {
                    area: 0.014,
                    mu: 9.35,
                    sigma: 0.055,
                    tau: 0.02,
                },
            );
            base + major + minor
        })
        .collect();
    let auto_base = compute_baseline(&y_raw, BaselineMethod::default(), None).unwrap();

    // 1. Baseline anchors pass straight through user anchor points
    let anchors = vec![
        ManualBaselineAnchor { x: 7.0, y: 0.016 },
        ManualBaselineAnchor { x: 11.0, y: 0.024 },
    ];
    let anchored_base = apply_manual_baseline_anchors(&x, &auto_base, &anchors).unwrap();
    let mid_i = x.partition_point(|&v| v < 9.0);
    assert!((anchored_base[mid_i] - 0.020).abs() < 1e-4);

    // 2. Manual peak integration: ExponentialTangentSkim vs PerpendicularDrop
    let cfg = PeakDetectionConfig {
        convention: MethodConvention::Usp621Harmonized,
        ..PeakDetectionConfig::default()
    };
    let ov_perp = RunIntegrationOverrides {
        channel_id: Some("uv".into()),
        baseline_anchors: anchors.clone(),
        peaks: vec![
            ManualPeakSpec {
                id: "p1".into(),
                label: Some("Major".into()),
                start_x: 7.4,
                end_x: 9.18,
                start_y: None,
                end_y: None,
                mode: ManualPeakMode::PerpendicularDrop,
            },
            ManualPeakSpec {
                id: "p2".into(),
                label: Some("Minor".into()),
                start_x: 9.18,
                end_x: 9.80,
                start_y: None,
                end_y: None,
                mode: ManualPeakMode::PerpendicularDrop,
            },
        ],
        baseline_lambda: None,
    };
    let (_, sum_perp) =
        integrate_with_manual_overrides(&x, &y_raw, &auto_base, &ov_perp, &cfg).unwrap();
    assert_eq!(sum_perp.peaks.len(), 2);
    assert!(sum_perp.peaks.iter().all(|p| p.manual_edited));
    assert_eq!(sum_perp.peaks[0].label.as_deref(), Some("Major"));
    assert_eq!(sum_perp.peaks[1].separation_mode, SeparationMode::PerpendicularDrop);

    let mut ov_skim = ov_perp.clone();
    ov_skim.peaks[1].mode = ManualPeakMode::ExponentialTangentSkim;
    let (_, sum_skim) =
        integrate_with_manual_overrides(&x, &y_raw, &auto_base, &ov_skim, &cfg).unwrap();
    assert_eq!(
        sum_skim.peaks[1].separation_mode,
        SeparationMode::ExponentialTangentSkim
    );
    assert!(sum_skim.peaks[1].perp_drop_area.is_some());
    assert!(!sum_skim.peaks[1].skim_curve.is_empty());
    // Skimmed rider area must be strictly smaller than perpendicular-drop area, with area transferred to Major
    assert!(sum_skim.peaks[1].area < sum_perp.peaks[1].area);
    assert!(sum_skim.peaks[0].area > sum_perp.peaks[0].area);
    assert!(
        (sum_skim.total_area - sum_perp.total_area).abs() < 1e-6,
        "tangent skim must conserve total area"
    );

    // 3. Split and merge manual peaks roundtrip
    let y_net: Vec<f64> = y_raw
        .iter()
        .zip(auto_base.iter())
        .map(|(&y, &b)| (y - b).max(0.0))
        .collect();
    let auto_sum = detect_and_integrate_peaks(&x, &y_net, &cfg).unwrap();
    let specs = peaks_to_manual_specs(&auto_sum);
    assert!(!specs.is_empty());
    let first = &specs[0];
    let mid_split = 0.5 * (first.start_x + first.end_x);
    let split = split_manual_peak(&specs, 0, mid_split).unwrap();
    assert_eq!(split.len(), specs.len() + 1);
    assert!((split[0].end_x - mid_split).abs() < 1e-12);
    assert!((split[1].start_x - mid_split).abs() < 1e-12);

    let merged = merge_manual_peaks(&split, 0, 1).unwrap();
    assert_eq!(merged.len(), specs.len());
    assert!((merged[0].start_x - first.start_x).abs() < 1e-12);
    assert!((merged[0].end_x - first.end_x).abs() < 1e-12);

    // Invalid split/merge rejected
    assert!(split_manual_peak(&specs, 0, first.start_x).is_err());
    assert!(merge_manual_peaks(&split, 0, 0).is_err());
    assert!(merge_manual_peaks(&split, 0, 99).is_err());
}

fn make_seq_run(id: &str, analyte_area: f64, istd_area: f64, rt_shift: f64) -> ChromRun {
    let n = 401usize;
    let x: Vec<f64> = (0..n).map(|i| (i as f64) * 10.0 / ((n - 1) as f64)).collect();
    let y: Vec<f64> = x
        .iter()
        .map(|&t| {
            let mut v = 0.002 + 0.0003 * t;
            if analyte_area > 0.0 {
                v += eval_emg(
                    t,
                    EmgParams {
                        area: analyte_area,
                        mu: 4.5 + rt_shift,
                        sigma: 0.09,
                        tau: 0.03,
                    },
                );
            }
            if istd_area > 0.0 {
                v += eval_emg(
                    t,
                    EmgParams {
                        area: istd_area,
                        mu: 6.8 + rt_shift,
                        sigma: 0.09,
                        tau: 0.03,
                    },
                );
            }
            v
        })
        .collect();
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
        time_volume_map: TimeVolumeMap::from_constant_flow(0.0, 10.0, 1.0, 0.0).unwrap(),
        delay_config: DelayVolumeConfig::default(),
        column: ColumnMetadata::default(),
        sample: SampleMetadata::default(),
        posture_notice: POSTURE_NOTICE.into(),
        integration_overrides: None,
    }
}

#[test]
fn sequence_batch_wls_istd_dilution_qc_carryover_and_method_json() {
    let method = ProcessingMethod {
        format_version: CHROM_METHOD_FORMAT_VERSION.into(),
        name: "Test Sequence Method".into(),
        description: "WLS 1/x^2 + ISTD".into(),
        baseline_method: BaselineMethod::default(),
        convention: MethodConvention::Usp621Harmonized,
        auto_tangent_skim: true,
        calibration_weighting: CalibrationWeighting::InvX2,
        targets: vec![
            TargetCompoundSpec {
                name: "DrugX".into(),
                expected_rt_min: 4.53,
                rt_tolerance_min: 0.25,
                is_istd: false,
                istd_name: Some("DrugX-D5".into()),
                concentration_unit: "ng/mL".into(),
                channel_id: Some("uv254".into()),
            },
            TargetCompoundSpec {
                name: "DrugX-D5".into(),
                expected_rt_min: 6.83,
                rt_tolerance_min: 0.25,
                is_istd: true,
                istd_name: None,
                concentration_unit: "ng/mL".into(),
                channel_id: Some("uv254".into()),
            },
        ],
        qc_acceptance_pct: 15.0,
        lloq_acceptance_pct: 20.0,
        max_carryover_pct_of_lloq: 20.0,
        min_resolution_rs: None,
        max_tailing_5pct: None,
        min_plates_n: None,
        posture_notice: POSTURE_NOTICE.into(),
    };

    // Method JSON roundtrip + invalid rejection
    let json = method.to_json().expect("serialize method");
    let parsed_method = ProcessingMethod::from_json(&json).expect("deserialize method");
    assert_eq!(parsed_method, method);

    let mut bad_method = method.clone();
    bad_method.targets[0].istd_name = Some("MISSING_ISTD".into());
    assert!(bad_method.validate().is_err());

    let slope = 0.025;
    let istd = 0.15;
    let runs = vec![
        make_seq_run("blank_pre", 0.0, 0.0, 0.0),
        make_seq_run("cal_05", slope * 0.5 * istd, istd, -0.02),
        make_seq_run("cal_2", slope * 2.0 * istd, istd, -0.01),
        make_seq_run("cal_10", slope * 10.0 * istd, istd, 0.0),
        make_seq_run("cal_50", slope * 50.0 * istd, istd, 0.01),
        make_seq_run("cal_200", slope * 200.0 * istd, istd, 0.02),
        make_seq_run("qc_low", slope * 1.5 * istd * 1.03, istd, 0.01),
        make_seq_run("unk_1", slope * 25.0 * istd, istd, 0.0),
        make_seq_run("unk_5x", slope * 5.0 * istd, istd, 0.0),
        make_seq_run("blank_post", slope * 0.05 * istd, 0.0, 0.0), // 10% of LLOQ (<20% PASS)
    ];
    let mk_row = |id: &str, role: InjectionRole, grp: &str, nom: Option<f64>, dil: f64, lloq: bool| {
        SequenceInjectionRow {
            run_id: id.into(),
            sample_name: id.into(),
            role,
            group_label: Some(grp.into()),
            nominal_conc: nom,
            nominal_conc_by_compound: HashMap::new(),
            dilution_factor: dil,
            is_lloq: lloq,
            enabled: true,
        }
    };
    let rows = vec![
        mk_row("blank_pre", InjectionRole::Blank, "Blanks", None, 1.0, false),
        mk_row("cal_05", InjectionRole::Calibrant, "Cal", Some(0.5), 1.0, true),
        mk_row("cal_2", InjectionRole::Calibrant, "Cal", Some(2.0), 1.0, false),
        mk_row("cal_10", InjectionRole::Calibrant, "Cal", Some(10.0), 1.0, false),
        mk_row("cal_50", InjectionRole::Calibrant, "Cal", Some(50.0), 1.0, false),
        mk_row("cal_200", InjectionRole::Calibrant, "Cal", Some(200.0), 1.0, false),
        mk_row("qc_low", InjectionRole::Qc, "QC_Low", Some(1.5), 1.0, false),
        mk_row("unk_1", InjectionRole::Unknown, "Unknown_A", None, 1.0, false),
        mk_row("unk_5x", InjectionRole::Unknown, "Unknown_A", None, 5.0, false),
        mk_row("blank_post", InjectionRole::Blank, "Blanks", None, 1.0, false),
    ];

    for weighting in [
        CalibrationWeighting::Ols,
        CalibrationWeighting::InvX,
        CalibrationWeighting::InvX2,
    ] {
        let mut m = method.clone();
        m.calibration_weighting = weighting;
        let report = evaluate_sequence_batch(&runs, &m, &rows, &HashMap::new()).unwrap();
        assert!(report.overall_passed, "weighting {weighting:?} should pass: {:?}", report.warnings);
        assert_eq!(report.calibrations.len(), 1);
        assert!(report.calibrations[0].carryover_passed);
        let co = report.calibrations[0].max_blank_carryover_pct_of_lloq.unwrap();
        assert!(co > 5.0 && co < 15.0, "expected ~10% LLOQ carryover, got {co}");

        // 5x diluted unknown matches undiluted 25 ng/mL unknown with tight %RSD
        let unk_grp = report
            .group_summaries
            .iter()
            .find(|g| g.group_label == "Unknown_A")
            .unwrap();
        assert_eq!(unk_grp.n, 2);
        assert!((unk_grp.mean_conc.unwrap() - 25.0).abs() < 0.6);
        assert!(unk_grp.rsd_pct.unwrap() < 2.5);

        // RFC-4180 CSV includes permanent Non-GMP posture notice
        let csv = report.to_csv();
        assert!(csv.contains(POSTURE_NOTICE));
        assert!(csv.contains("unk_5x"));
    }

    // Excessive blank carryover (>20% of LLOQ) must FAIL batch!
    let mut bad_runs = runs.clone();
    bad_runs[9] = make_seq_run("blank_post", slope * 0.20 * istd, 0.0, 0.0); // 40% of LLOQ
    let bad_rep = evaluate_sequence_batch(&bad_runs, &method, &rows, &HashMap::new()).unwrap();
    assert!(!bad_rep.overall_passed);
    assert!(!bad_rep.calibrations[0].carryover_passed);
}

#[test]
fn processing_method_and_sequence_reject_dos_and_malformed_inputs() {
    let base_target = r#"[{"name":"A","expected_rt_min":4.0,"rt_tolerance_min":0.2,"is_istd":false}]"#;
    let bad_methods = [
        // negative lambda
        format!(r#"{{"format_version":"chromsmith-method.v1","name":"m","baseline_method":{{"method":"ar_pls","lambda":-10.0,"max_iter":40,"tol":1e-4}},"targets":{base_target}}}"#),
        // negative tol
        format!(r#"{{"format_version":"chromsmith-method.v1","name":"m","baseline_method":{{"method":"ar_pls","lambda":1e5,"max_iter":40,"tol":-1.0}},"targets":{base_target}}}"#),
        // huge ar_pls max_iter DoS
        format!(r#"{{"format_version":"chromsmith-method.v1","name":"m","baseline_method":{{"method":"ar_pls","lambda":1e5,"max_iter":100000000,"tol":1e-4}},"targets":{base_target}}}"#),
        // huge as_ls max_iter DoS
        format!(r#"{{"format_version":"chromsmith-method.v1","name":"m","baseline_method":{{"method":"as_ls","lambda":1e5,"p":0.01,"max_iter":100000000}},"targets":{base_target}}}"#),
        // invalid as_ls p
        format!(r#"{{"format_version":"chromsmith-method.v1","name":"m","baseline_method":{{"method":"as_ls","lambda":1e5,"p":1.5,"max_iter":20}},"targets":{base_target}}}"#),
        // rolling_ball window_points = 0
        format!(r#"{{"format_version":"chromsmith-method.v1","name":"m","baseline_method":{{"method":"rolling_ball","window_points":0}},"targets":{base_target}}}"#),
        // ISTD-only targets (0 analytes)
        r#"{"format_version":"chromsmith-method.v1","name":"m","targets":[{"name":"IS","expected_rt_min":6.0,"rt_tolerance_min":0.2,"is_istd":true}]}"#.to_string(),
    ];
    for (i, payload) in bad_methods.iter().enumerate() {
        assert!(
            ProcessingMethod::from_json(payload).is_err(),
            "malformed method payload #{i} should be rejected: {payload}"
        );
    }

    // compute_baseline enforces hard caps directly too
    let y = vec![1.0, 1.0, 1.0, 1.0, 1.0];
    assert!(
        chrom_dsp::compute_baseline(
            &y,
            BaselineMethod::AsLs {
                lambda: 1e5,
                p: 0.01,
                max_iter: 100_000_000
            },
            None
        )
        .is_err()
    );
    assert!(
        chrom_dsp::compute_baseline(&y, BaselineMethod::RollingBall { window_points: 2 }, None)
            .is_err()
    );

    // evaluate_sequence_batch rejects negative nominal_conc_by_compound
    let valid_method = ProcessingMethod::from_json(&format!(
        r#"{{"format_version":"chromsmith-method.v1","name":"ok","targets":{base_target}}}"#
    ))
    .unwrap();
    let run = make_seq_run("r1", 0.1, 0.0, 0.0);
    let mut nom_map = HashMap::new();
    nom_map.insert("A".to_string(), -5.0);
    let bad_row = SequenceInjectionRow {
        run_id: "r1".into(),
        sample_name: "r1".into(),
        role: InjectionRole::Calibrant,
        group_label: None,
        nominal_conc: None,
        nominal_conc_by_compound: nom_map,
        dilution_factor: 1.0,
        is_lloq: false,
        enabled: true,
    };
    assert!(evaluate_sequence_batch(&[run], &valid_method, &[bad_row], &HashMap::new()).is_err());
}
