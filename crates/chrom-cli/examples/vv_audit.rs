#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::panic::{AssertUnwindSafe, catch_unwind};
use std::path::{Path, PathBuf};
use std::process::ExitCode;

use chrom_dsp::{
    BaselineMethod, CalibrationLevel, CalibrationWeighting, EmgParams, MethodConvention,
    PeakDetectionConfig, SecStandardPoint, analyze_chiral_ee, analyze_pda_homogeneity,
    compute_a260_a280_ratio, compute_baseline, compute_pool_yield, detect_and_integrate_peaks,
    erfcx, estimate_apparent_sec_mw, eval_emg, fit_calibration_curve, fit_emg_peak,
};
use chrom_io::{
    AndiChromCdf, IoLimits, LegacyResCompound, OsiIndexedMzmlAdapter, PurificationZipArchive,
    parse_allotrope_asm, parse_tabular_chromatogram,
};
use chrom_model::{
    AxisUnit, ChannelKind, ChromChannel, ChromRun, ColumnMetadata, DelayVolumeConfig, FractionMark,
    Modality, POSTURE_NOTICE, PdaMatrixData, RunEvent, RunEventKind, SampleMetadata, TimeVolumeMap,
};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

#[derive(Debug, Deserialize)]
struct Manifest {
    datasets: Vec<ManifestEntry>,
}

#[derive(Debug, Deserialize)]
struct ManifestEntry {
    id: String,
    family: String,
    rel_path: String,
    #[serde(default)]
    expected_parser: Option<String>,
}

#[derive(Debug, Serialize)]
struct ChannelSummary {
    id: String,
    name: String,
    kind: String,
    x_unit: String,
    y_unit: String,
    n_points: usize,
    x_min: f64,
    x_max: f64,
    x_first_5: Vec<f64>,
    x_last_5: Vec<f64>,
    y_min: f64,
    y_max: f64,
    y_sum: f64,
    y_first_5: Vec<f64>,
    y_last_5: Vec<f64>,
    has_pda: bool,
    pda_shape: Option<(usize, usize)>,
    pda_intensity_unit: Option<String>,
}

#[derive(Debug, Serialize)]
struct FileAuditRecord {
    id: String,
    family: String,
    parser_used: String,
    rel_path: String,
    parse_ok: bool,
    panicked: bool,
    error: Option<String>,
    run_id: Option<String>,
    title: Option<String>,
    modality: Option<String>,
    n_channels: usize,
    n_fractions: usize,
    n_events: usize,
    channels: Vec<ChannelSummary>,
    peak_count: Option<usize>,
    peak_total_area: Option<f64>,
    peak_error: Option<String>,
    cfb_streams_ok: Option<bool>,
    cfb_stream_names: Option<Vec<String>>,
    andi_meta: Option<Value>,
}

fn main() -> ExitCode {
    let args: Vec<String> = env::args().collect();
    if args.len() < 2 {
        eprintln!("Usage: vv_audit <parse-manifest <manifest.json> <cache_dir> | dsp-oracle <cases.json>>");
        return ExitCode::FAILURE;
    }
    let res = match args[1].as_str() {
        "parse-manifest" => {
            if args.len() < 4 {
                Err("parse-manifest requires <manifest.json> <cache_dir>".to_string())
            } else {
                cmd_parse_manifest(Path::new(&args[2]), Path::new(&args[3]))
            }
        }
        "dsp-oracle" => {
            if args.len() < 3 {
                Err("dsp-oracle requires <cases.json>".to_string())
            } else {
                cmd_dsp_oracle(Path::new(&args[2]))
            }
        }
        "real-trace-dsp" => {
            if args.len() < 3 {
                Err("real-trace-dsp requires <real_cases.json>".to_string())
            } else {
                cmd_real_trace_dsp(Path::new(&args[2]))
            }
        }
        "ms-oracle" => {
            if args.len() < 3 {
                Err("ms-oracle requires <ms_cases.json>".to_string())
            } else {
                cmd_ms_oracle(Path::new(&args[2]))
            }
        }
        other => Err(format!("unknown command: {other}")),
    };
    match res {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("vv_audit error: {e}");
            ExitCode::FAILURE
        }
    }
}

fn summarize_channel(ch: &ChromChannel) -> ChannelSummary {
    let n = ch.x.len();
    let x_min = ch.x.iter().copied().fold(f64::INFINITY, f64::min);
    let x_max = ch.x.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let y_min = ch.y.iter().copied().fold(f64::INFINITY, f64::min);
    let y_max = ch.y.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let y_sum: f64 = ch.y.iter().copied().sum();
    let k5 = n.min(5);
    let x_first_5 = ch.x[..k5].to_vec();
    let x_last_5 = ch.x[n - k5..].to_vec();
    let y_first_5 = ch.y[..k5].to_vec();
    let y_last_5 = ch.y[n - k5..].to_vec();
    let pda_shape = ch
        .pda
        .as_ref()
        .map(|p| (p.retention_times_min.len(), p.wavelengths_nm.len()));
    let pda_intensity_unit = ch.pda.as_ref().map(|p| p.intensity_unit.clone());

    ChannelSummary {
        id: ch.id.clone(),
        name: ch.name.clone(),
        kind: format!("{:?}", ch.kind),
        x_unit: format!("{:?}", ch.x_unit),
        y_unit: ch.y_unit.clone(),
        n_points: n,
        x_min: if x_min.is_finite() { x_min } else { 0.0 },
        x_max: if x_max.is_finite() { x_max } else { 0.0 },
        x_first_5,
        x_last_5,
        y_min: if y_min.is_finite() { y_min } else { 0.0 },
        y_max: if y_max.is_finite() { y_max } else { 0.0 },
        y_sum: if y_sum.is_finite() { y_sum } else { 0.0 },
        y_first_5,
        y_last_5,
        has_pda: ch.pda.is_some(),
        pda_shape,
        pda_intensity_unit,
    }
}

fn try_peak_detect(run: &ChromRun) -> Result<(usize, f64), String> {
    let ch = run
        .primary_signal_channel()
        .ok_or_else(|| "no primary signal channel".to_string())?;
    if ch.x.len() < 5 {
        return Err(format!("too few points ({})", ch.x.len()));
    }
    let y_au = ch.y_in_au();
    let y_net: Vec<f64> = if y_au.len() <= 20_000 {
        let base = compute_baseline(&y_au, BaselineMethod::default(), None)
            .map_err(|e| e.to_string())?;
        y_au.iter()
            .zip(base.iter())
            .map(|(&y, &b)| (y - b).max(0.0))
            .collect()
    } else {
        let min_y = y_au.iter().copied().fold(f64::INFINITY, f64::min);
        y_au.iter().map(|&y| (y - min_y).max(0.0)).collect()
    };
    let max_y = y_net.iter().copied().fold(0.0_f64, f64::max);
    let cfg = PeakDetectionConfig {
        min_height: (max_y * 0.01).max(1e-5),
        min_prominence: (max_y * 0.005).max(1e-5),
        min_width_pts: 3,
        auto_tangent_skim: true,
        convention: MethodConvention::Usp621Harmonized,
    };
    let summary = detect_and_integrate_peaks(&ch.x, &y_net, &cfg).map_err(|e| e.to_string())?;
    Ok((summary.peaks.len(), summary.total_area))
}

fn cmd_parse_manifest(manifest_path: &Path, cache_dir: &Path) -> Result<(), String> {
    let raw = fs::read_to_string(manifest_path).map_err(|e| e.to_string())?;
    let manifest: Manifest = serde_json::from_str(&raw).map_err(|e| e.to_string())?;
    let limits = IoLimits::default();
    let mut records = Vec::with_capacity(manifest.datasets.len());

    for entry in &manifest.datasets {
        let full_path: PathBuf = cache_dir.join(&entry.rel_path);
        let parser_used = entry
            .expected_parser
            .clone()
            .unwrap_or_else(|| entry.family.clone());

        let mut cfb_streams_ok = None;
        let mut cfb_stream_names = None;
        let mut andi_meta = None;

        let parse_attempt = catch_unwind(AssertUnwindSafe(|| -> Result<ChromRun, String> {
            match parser_used.as_str() {
                "mzml" => OsiIndexedMzmlAdapter
                    .parse_file(&full_path, &[], &limits)
                    .map_err(|e| e.to_string()),
                "andi_cdf" => {
                    let bytes = fs::read(&full_path).map_err(|e| e.to_string())?;
                    let parsed =
                        AndiChromCdf::parse_bytes(&bytes, &limits).map_err(|e| e.to_string())?;
                    andi_meta = Some(json!({
                        "cdf_version": parsed.cdf_version,
                        "detector_unit": parsed.detector_unit,
                        "retention_unit": parsed.retention_unit,
                        "actual_delay_time": parsed.actual_delay_time,
                        "actual_sampling_interval": parsed.actual_sampling_interval,
                        "actual_run_time_length": parsed.actual_run_time_length,
                        "stored_peaks_count": parsed.peaks.len(),
                    }));
                    Ok(parsed.run)
                }
                "allotrope_asm" => {
                    let bytes = fs::read(&full_path).map_err(|e| e.to_string())?;
                    parse_allotrope_asm(&bytes, &limits).map_err(|e| e.to_string())
                }
                "fplc_zip" => {
                    let bytes = fs::read(&full_path).map_err(|e| e.to_string())?;
                    PurificationZipArchive::parse_bytes(&bytes, &limits).map_err(|e| e.to_string())
                }
                "legacy_res" => {
                    let bytes = fs::read(&full_path).map_err(|e| e.to_string())?;
                    match LegacyResCompound::read_cfb_streams(&bytes, &limits) {
                        Ok(streams) => {
                            cfb_streams_ok = Some(true);
                            cfb_stream_names = Some(streams.keys().cloned().collect());
                        }
                        Err(_) => {
                            cfb_streams_ok = Some(false);
                        }
                    }
                    LegacyResCompound::parse_bytes(&bytes, &limits).map_err(|e| e.to_string())
                }
                _ => {
                    let bytes = fs::read(&full_path).map_err(|e| e.to_string())?;
                    parse_tabular_chromatogram(&bytes, &entry.id, &limits)
                        .map_err(|e| e.to_string())
                }
            }
        }));

        let rec = match parse_attempt {
            Err(_) => FileAuditRecord {
                id: entry.id.clone(),
                family: entry.family.clone(),
                parser_used,
                rel_path: entry.rel_path.clone(),
                parse_ok: false,
                panicked: true,
                error: Some("PANIC during parsing".into()),
                run_id: None,
                title: None,
                modality: None,
                n_channels: 0,
                n_fractions: 0,
                n_events: 0,
                channels: Vec::new(),
                peak_count: None,
                peak_total_area: None,
                peak_error: None,
                cfb_streams_ok,
                cfb_stream_names,
                andi_meta,
            },
            Ok(Err(err)) => FileAuditRecord {
                id: entry.id.clone(),
                family: entry.family.clone(),
                parser_used,
                rel_path: entry.rel_path.clone(),
                parse_ok: false,
                panicked: false,
                error: Some(err),
                run_id: None,
                title: None,
                modality: None,
                n_channels: 0,
                n_fractions: 0,
                n_events: 0,
                channels: Vec::new(),
                peak_count: None,
                peak_total_area: None,
                peak_error: None,
                cfb_streams_ok,
                cfb_stream_names,
                andi_meta,
            },
            Ok(Ok(run)) => {
                let channels: Vec<ChannelSummary> =
                    run.channels.iter().map(summarize_channel).collect();
                let (peak_count, peak_total_area, peak_error) = match try_peak_detect(&run) {
                    Ok((c, a)) => (Some(c), Some(a), None),
                    Err(e) => (None, None, Some(e)),
                };
                FileAuditRecord {
                    id: entry.id.clone(),
                    family: entry.family.clone(),
                    parser_used,
                    rel_path: entry.rel_path.clone(),
                    parse_ok: true,
                    panicked: false,
                    error: None,
                    run_id: Some(run.id),
                    title: Some(run.title),
                    modality: Some(format!("{:?}", run.modality)),
                    n_channels: channels.len(),
                    n_fractions: run.fractions.len(),
                    n_events: run.events.len(),
                    channels,
                    peak_count,
                    peak_total_area,
                    peak_error,
                    cfb_streams_ok,
                    cfb_stream_names,
                    andi_meta,
                }
            }
        };
        records.push(rec);
    }

    println!(
        "{}",
        serde_json::to_string_pretty(&records).map_err(|e| e.to_string())?
    );
    Ok(())
}

#[derive(Debug, Deserialize)]
struct DspOracleInput {
    erfcx_zs: Vec<f64>,
    emg_eval_cases: Vec<EmgEvalCase>,
    emg_fit_cases: Vec<EmgFitCase>,
    baseline_signal: Vec<f64>,
    baseline_mask: Vec<bool>,
    peak_trace_x: Vec<f64>,
    peak_trace_y: Vec<f64>,
    calib_levels: Vec<CalibrationLevel>,
    calib_levels_istd: Vec<CalibrationLevel>,
    sec_standards: Vec<SecStandardPoint>,
    sec_v0: f64,
    sec_vt: f64,
    sec_query_ve: Vec<f64>,
    pda_rt: Vec<f64>,
    pda_wl: Vec<f64>,
    pda_abs_pure: Vec<Vec<f64>>,
    pda_abs_impure: Vec<Vec<f64>>,
    purif_x: Vec<f64>,
    purif_uv280_mau: Vec<f64>,
    purif_uv260_mau: Vec<f64>,
    purif_delay_ml: f64,
    chiral_x: Vec<f64>,
    chiral_sample_y: Vec<f64>,
    chiral_racemate_y: Vec<f64>,
}

#[derive(Debug, Deserialize)]
struct EmgEvalCase {
    x: f64,
    area: f64,
    mu: f64,
    sigma: f64,
    tau: f64,
}

#[derive(Debug, Deserialize)]
struct EmgFitCase {
    name: String,
    x: Vec<f64>,
    y: Vec<f64>,
}

fn cmd_dsp_oracle(cases_path: &Path) -> Result<(), String> {
    let raw = fs::read_to_string(cases_path).map_err(|e| e.to_string())?;
    let inp: DspOracleInput = serde_json::from_str(&raw).map_err(|e| e.to_string())?;

    // 1. erfcx
    let erfcx_out: Vec<f64> = inp.erfcx_zs.iter().map(|&z| erfcx(z)).collect();

    // 2. eval_emg
    let emg_eval_out: Vec<f64> = inp
        .emg_eval_cases
        .iter()
        .map(|c| {
            eval_emg(
                c.x,
                EmgParams {
                    area: c.area,
                    mu: c.mu,
                    sigma: c.sigma,
                    tau: c.tau,
                },
            )
        })
        .collect();

    // 3. fit_emg_peak
    let mut emg_fit_out = Vec::new();
    for c in &inp.emg_fit_cases {
        let fit = fit_emg_peak(&c.x, &c.y).map_err(|e| format!("emg fit {}: {e}", c.name))?;
        emg_fit_out.push(json!({ "name": c.name, "fit": fit }));
    }

    // 4. Baselines: arPLS (unmasked + masked) and AsLS
    let arpls_unmasked = compute_baseline(
        &inp.baseline_signal,
        BaselineMethod::ArPls {
            lambda: 1e5,
            max_iter: 50,
            tol: 1e-6,
        },
        None,
    )
    .map_err(|e| e.to_string())?;
    let arpls_masked = compute_baseline(
        &inp.baseline_signal,
        BaselineMethod::ArPls {
            lambda: 1e5,
            max_iter: 50,
            tol: 1e-6,
        },
        Some(&inp.baseline_mask),
    )
    .map_err(|e| e.to_string())?;
    let asls_unmasked = compute_baseline(
        &inp.baseline_signal,
        BaselineMethod::AsLs {
            lambda: 1e5,
            p: 0.01,
            max_iter: 50,
        },
        None,
    )
    .map_err(|e| e.to_string())?;

    // 5. Peak integration under all 3 pharmacopeia conventions
    let mut peaks_by_conv = serde_json::Map::new();
    for (name, conv) in [
        ("usp621", MethodConvention::Usp621Harmonized),
        ("usp_legacy", MethodConvention::UspLegacyTangent),
        ("foley_dorsey", MethodConvention::FoleyDorseyEmg),
    ] {
        let cfg = PeakDetectionConfig {
            min_height: 0.01,
            min_prominence: 0.005,
            min_width_pts: 3,
            auto_tangent_skim: false,
            convention: conv,
        };
        let sum = detect_and_integrate_peaks(&inp.peak_trace_x, &inp.peak_trace_y, &cfg)
            .map_err(|e| e.to_string())?;
        peaks_by_conv.insert(name.into(), serde_json::to_value(sum).unwrap());
    }

    // 6. WLS Calibration (OLS, 1/x, 1/x^2, and ISTD 1/x^2)
    let calib_ols =
        fit_calibration_curve(&inp.calib_levels, CalibrationWeighting::Ols).map_err(|e| e.to_string())?;
    let calib_invx =
        fit_calibration_curve(&inp.calib_levels, CalibrationWeighting::InvX).map_err(|e| e.to_string())?;
    let calib_invx2 =
        fit_calibration_curve(&inp.calib_levels, CalibrationWeighting::InvX2).map_err(|e| e.to_string())?;
    let calib_istd =
        fit_calibration_curve(&inp.calib_levels_istd, CalibrationWeighting::InvX2).map_err(|e| e.to_string())?;

    // 7. SEC K_av MW across calibrated, void-clamped, and delayed-clamped regimes
    let mut sec_out = Vec::new();
    for &ve in &inp.sec_query_ve {
        let est = estimate_apparent_sec_mw(ve, inp.sec_v0, inp.sec_vt, &inp.sec_standards)
            .map_err(|e| e.to_string())?;
        sec_out.push(json!({ "ve": ve, "estimate": est }));
    }

    // 8. 3D PDA homogeneity (pure vs co-eluting distinct chromophore)
    let pda_pure = analyze_pda_homogeneity(
        &PdaMatrixData {
            retention_times_min: inp.pda_rt.clone(),
            wavelengths_nm: inp.pda_wl.clone(),
            absorbance_au: inp.pda_abs_pure.clone(),
            intensity_unit: "AU".into(),
        },
        inp.pda_rt[0],
        *inp.pda_rt.last().unwrap(),
    )
    .map_err(|e| e.to_string())?;
    let pda_impure = analyze_pda_homogeneity(
        &PdaMatrixData {
            retention_times_min: inp.pda_rt.clone(),
            wavelengths_nm: inp.pda_wl.clone(),
            absorbance_au: inp.pda_abs_impure.clone(),
            intensity_unit: "AU".into(),
        },
        inp.pda_rt[0],
        *inp.pda_rt.last().unwrap(),
    )
    .map_err(|e| e.to_string())?;

    // 9. Beer-Lambert pool yield + A260/A280 ratio
    let purif_run = ChromRun {
        id: "oracle-purif".into(),
        title: "Oracle Purification Run".into(),
        raw_sha256: "0".repeat(64),
        modality: Modality::Purification,
        channels: vec![
            ChromChannel {
                id: "uv280".into(),
                name: "UV 280".into(),
                kind: ChannelKind::UvAbsorbance {
                    wavelength_nm: 280.0,
                },
                x_unit: AxisUnit::Milliliters,
                y_unit: "mAU".into(),
                x: inp.purif_x.clone(),
                y: inp.purif_uv280_mau.clone(),
                pda: None,
            },
            ChromChannel {
                id: "uv260".into(),
                name: "UV 260".into(),
                kind: ChannelKind::UvAbsorbance {
                    wavelength_nm: 260.0,
                },
                x_unit: AxisUnit::Milliliters,
                y_unit: "mAU".into(),
                x: inp.purif_x.clone(),
                y: inp.purif_uv260_mau.clone(),
                pda: None,
            },
        ],
        fractions: vec![
            FractionMark {
                id: "F1".into(),
                label: "F1".into(),
                start_volume_ml: 12.0,
                end_volume_ml: 14.0,
                start_time_min: None,
                end_time_min: None,
                tube_index: 0,
            },
            FractionMark {
                id: "F2".into(),
                label: "F2".into(),
                start_volume_ml: 14.0,
                end_volume_ml: 16.0,
                start_time_min: None,
                end_time_min: None,
                tube_index: 1,
            },
        ],
        events: vec![RunEvent {
            kind: RunEventKind::Injection,
            label: "Injection".into(),
            time_min: Some(0.0),
            volume_ml: Some(0.0),
        }],
        time_volume_map: TimeVolumeMap::from_constant_flow(0.0, 25.0, 1.0, 0.0)
            .map_err(|e| e.to_string())?,
        delay_config: DelayVolumeConfig {
            uv_to_fraction_ml: inp.purif_delay_ml,
            uv_to_conductivity_ml: 0.0,
        },
        column: ColumnMetadata {
            name: Some("Oracle SEC".into()),
            chemistry: Some("SEC".into()),
            column_volume_ml: Some(24.0),
            void_volume_ml: Some(8.0),
            total_included_volume_ml: Some(22.0),
            flow_cell_pathlength_mm: Some(2.0),
            extinction_coeff_m_inv_cm_inv: Some(55_000.0),
            molecular_weight_da: Some(45_000.0),
        },
        sample: SampleMetadata {
            sample_id: "oracle-s1".into(),
            name: "Oracle Protein".into(),
            buffer_components: vec!["20 mM Tris pH 7.5".into(), "150 mM NaCl".into()],
            ..SampleMetadata::default()
        },
        posture_notice: POSTURE_NOTICE.to_string(),
        integration_overrides: None,
    };
    let zero_base = vec![0.0_f64; inp.purif_x.len()];
    let pool_yield_explicit = compute_pool_yield(
        &purif_run,
        &["F1".into(), "F2".into()],
        inp.purif_delay_ml,
        Some(&zero_base),
    )
    .map_err(|e| e.to_string())?;
    let pool_yield_auto = compute_pool_yield(
        &purif_run,
        &["F1".into(), "F2".into()],
        inp.purif_delay_ml,
        None,
    )
    .map_err(|e| e.to_string())?;
    let a260_a280 = compute_a260_a280_ratio(&purif_run, 12.0, 16.0, inp.purif_delay_ml)
        .map_err(|e| e.to_string())?;

    // 10. Chiral %ee
    let make_chiral = |id: &str, y: Vec<f64>| -> Result<ChromRun, String> {
        Ok(ChromRun {
            id: id.into(),
            title: id.into(),
            raw_sha256: "0".repeat(64),
            modality: Modality::ChiralHplc,
            channels: vec![ChromChannel {
                id: "uv254".into(),
                name: "UV 254".into(),
                kind: ChannelKind::UvAbsorbance {
                    wavelength_nm: 254.0,
                },
                x_unit: AxisUnit::Minutes,
                y_unit: "AU".into(),
                x: inp.chiral_x.clone(),
                y,
                pda: None,
            }],
            fractions: Vec::new(),
            events: Vec::new(),
            time_volume_map: TimeVolumeMap::from_constant_flow(0.0, 20.0, 1.0, 0.0)
                .map_err(|e| e.to_string())?,
            delay_config: DelayVolumeConfig::default(),
            column: ColumnMetadata::default(),
            sample: SampleMetadata::default(),
            posture_notice: POSTURE_NOTICE.to_string(),
            integration_overrides: None,
        })
    };
    let chiral_sample = make_chiral("chiral-sample", inp.chiral_sample_y.clone())?;
    let chiral_rac = make_chiral("chiral-rac", inp.chiral_racemate_y.clone())?;
    let chiral_res = analyze_chiral_ee(
        &chiral_sample,
        Some(&chiral_rac),
        MethodConvention::Usp621Harmonized,
        true,
    )
    .map_err(|e| e.to_string())?;

    let out = json!({
        "erfcx": erfcx_out,
        "emg_eval": emg_eval_out,
        "emg_fit": emg_fit_out,
        "arpls_unmasked": arpls_unmasked,
        "arpls_masked": arpls_masked,
        "asls_unmasked": asls_unmasked,
        "peaks_by_conv": peaks_by_conv,
        "calib_ols": calib_ols,
        "calib_invx": calib_invx,
        "calib_invx2": calib_invx2,
        "calib_istd": calib_istd,
        "sec_mw": sec_out,
        "pda_pure": pda_pure,
        "pda_impure": pda_impure,
        "pool_yield_explicit": pool_yield_explicit,
        "pool_yield_auto": pool_yield_auto,
        "a260_a280": a260_a280,
        "chiral_ee": chiral_res,
    });
    println!("{}", serde_json::to_string(&out).map_err(|e| e.to_string())?);
    Ok(())
}

#[derive(Debug, Deserialize)]
struct RealTraceCase {
    id: String,
    parser: String,
    path: String,
    #[serde(default)]
    pda_window: Option<(f64, f64)>,
    #[serde(default)]
    prefer_tic: bool,
}

fn cmd_real_trace_dsp(cases_path: &Path) -> Result<(), String> {
    let raw = fs::read_to_string(cases_path).map_err(|e| e.to_string())?;
    let cases: Vec<RealTraceCase> = serde_json::from_str(&raw).map_err(|e| e.to_string())?;
    let limits = IoLimits::default();
    let mut out = Vec::new();

    for c in &cases {
        let p = Path::new(&c.path);
        let run = match c.parser.as_str() {
            "mzml" => OsiIndexedMzmlAdapter
                .parse_file(p, &[], &limits)
                .map_err(|e| e.to_string())?,
            "andi_cdf" => {
                let bytes = fs::read(p).map_err(|e| e.to_string())?;
                AndiChromCdf::parse_bytes(&bytes, &limits)
                    .map_err(|e| e.to_string())?
                    .run
            }
            "fplc_zip" => {
                let bytes = fs::read(p).map_err(|e| e.to_string())?;
                PurificationZipArchive::parse_bytes(&bytes, &limits).map_err(|e| e.to_string())?
            }
            _ => {
                let bytes = fs::read(p).map_err(|e| e.to_string())?;
                parse_tabular_chromatogram(&bytes, &c.id, &limits).map_err(|e| e.to_string())?
            }
        };

        let ch = if c.prefer_tic {
            run.channel_by_pred(|k| matches!(k, ChannelKind::Tic))
                .or_else(|| run.primary_signal_channel())
        } else {
            run.primary_signal_channel()
        }
        .ok_or_else(|| format!("{}: no primary channel", c.id))?;
        // Subsample uniformly if > 6000 pts so arPLS oracle stays crisp and fast
        let stride = (ch.x.len() / 4000).max(1);
        let x: Vec<f64> = ch.x.iter().step_by(stride).copied().collect();
        let y_au_all = ch.y_in_au();
        let y: Vec<f64> = y_au_all.iter().step_by(stride).copied().collect();

        let base = compute_baseline(
            &y,
            BaselineMethod::ArPls {
                lambda: 1e5,
                max_iter: 40,
                tol: 1e-6,
            },
            None,
        )
        .map_err(|e| format!("{}: arPLS: {e}", c.id))?;
        let y_net: Vec<f64> = y
            .iter()
            .zip(base.iter())
            .map(|(&yv, &bv)| (yv - bv).max(0.0))
            .collect();
        let max_y = y_net.iter().copied().fold(0.0_f64, f64::max);
        let cfg = PeakDetectionConfig {
            min_height: (max_y * 0.03).max(1e-5),
            min_prominence: (max_y * 0.015).max(1e-5),
            min_width_pts: 3,
            auto_tangent_skim: false,
            convention: MethodConvention::Usp621Harmonized,
        };
        let summary =
            detect_and_integrate_peaks(&x, &y_net, &cfg).map_err(|e| format!("{}: {e}", c.id))?;

        let pda_res = if let Some((ws, we)) = c.pda_window {
            if let Some(pda) = run.channels.iter().find_map(|ch| ch.pda.as_ref()) {
                Some(
                    analyze_pda_homogeneity(pda, ws, we)
                        .map_err(|e| format!("{}: pda: {e}", c.id))?,
                )
            } else {
                None
            }
        } else {
            None
        };

        // Pick top peak for detailed area/width/RT/EMG oracle cross-check
        let top_peak = summary
            .peaks
            .iter()
            .max_by(|a, b| a.area.total_cmp(&b.area))
            .cloned();

        out.push(json!({
            "id": c.id,
            "channel_id": ch.id,
            "channel_name": ch.name,
            "n_points": x.len(),
            "x_unit": format!("{:?}", ch.x_unit),
            "y_unit": ch.y_unit,
            "x": x,
            "y": y,
            "arpls_baseline": base,
            "peak_count": summary.peaks.len(),
            "total_area": summary.total_area,
            "top_peak": top_peak,
            "pda_homogeneity": pda_res,
        }));
    }

    println!("{}", serde_json::to_string(&out).map_err(|e| e.to_string())?);
    Ok(())
}

#[derive(Debug, Deserialize)]
struct MsOracleInput {
    zstd_path: String,
    ms_files: Vec<MsOracleFileCase>,
}

#[derive(Debug, Deserialize)]
struct MsOracleFileCase {
    id: String,
    path: String,
    ms1_scan: usize,
    ms2_scan: usize,
    eic_mz: f64,
    eic_ppm: f64,
}

fn cmd_ms_oracle(cases_path: &Path) -> Result<(), String> {
    let raw = fs::read_to_string(cases_path).map_err(|e| e.to_string())?;
    let inp: MsOracleInput = serde_json::from_str(&raw).map_err(|e| e.to_string())?;
    let limits = IoLimits::default();

    let zstd_spec = OsiIndexedMzmlAdapter
        .read_ms_spectrum_from_file(Path::new(&inp.zstd_path), 0, usize::MAX, &limits)
        .map_err(|e| format!("zstd spectrum decode failed: {e}"))?;

    let mut ms_files_out = Vec::with_capacity(inp.ms_files.len());
    for c in &inp.ms_files {
        let p = Path::new(&c.path);
        let scans = OsiIndexedMzmlAdapter
            .list_ms_scans_from_file(p, &limits)
            .map_err(|e| format!("{}: list_ms_scans: {e}", c.id))?;
        let ms1_count = scans.iter().filter(|s| s.ms_level == 1).count();
        let ms2_count = scans.iter().filter(|s| s.ms_level == 2).count();

        let ms1_spec = OsiIndexedMzmlAdapter
            .read_ms_spectrum_from_file(p, c.ms1_scan, usize::MAX, &limits)
            .map_err(|e| format!("{}: read_ms_spectrum({}): {e}", c.id, c.ms1_scan))?;
        let ms1_int_sum: f64 = ms1_spec.intensities.iter().copied().sum();

        let ms2_spec = OsiIndexedMzmlAdapter
            .read_ms_spectrum_from_file(p, c.ms2_scan, usize::MAX, &limits)
            .map_err(|e| format!("{}: read_ms_spectrum({}): {e}", c.id, c.ms2_scan))?;

        let eic = OsiIndexedMzmlAdapter
            .extract_eic_channel_from_file(p, c.eic_mz, c.eic_ppm, &limits)
            .map_err(|e| format!("{}: extract_eic: {e}", c.id))?;
        let eic_y_sum: f64 = eic.y.iter().copied().sum();

        ms_files_out.push(json!({
            "id": c.id,
            "total_ms_scans": scans.len(),
            "ms1_count": ms1_count,
            "ms2_count": ms2_count,
            "ms1_total_peaks": ms1_spec.total_peaks,
            "ms1_int_sum": ms1_int_sum,
            "ms2_precursor_mz": ms2_spec.header.precursor_mz,
            "ms2_isolation_window_target_mz": ms2_spec.header.isolation_window_target_mz,
            "ms2_collision_energy_ev": ms2_spec.header.collision_energy_ev,
            "eic_n_points": eic.x.len(),
            "eic_y_sum": eic_y_sum,
        }));
    }

    let out = json!({
        "zstd_spectrum": zstd_spec,
        "ms_files": ms_files_out,
    });
    println!("{}", serde_json::to_string(&out).map_err(|e| e.to_string())?);
    Ok(())
}
