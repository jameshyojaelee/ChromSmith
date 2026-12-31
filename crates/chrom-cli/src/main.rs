#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::fs;
use std::path::PathBuf;
use std::process::ExitCode;

use chrom_dsp::{
    BaselineMethod, MethodConvention, PeakDetectionConfig, ProcessingMethod, analyze_chiral_ee,
    analyze_sec_stress_overlay, compute_a260_a280_ratio, compute_baseline, compute_pool_yield,
    detect_and_integrate_peaks, estimate_apparent_sec_mw, evaluate_sequence_batch,
};
use chrom_engine::{
    DemoDatasetId, default_analytical_sequence_bundle, demo_chiral_rider_butterfly,
    demo_his_sec_protein_purification, demo_igg_sec_6run_stress, export_figsmith_panel,
    export_pixelogy_gel_manifest, export_sigcurve_kinetics, list_demos, load_demo_runs,
    osi_app_v2_manifest,
};
use chrom_io::{
    AndiChromCdf, ClosedVendorBridge, IoLimits, LegacyResCompound, OsiIndexedMzmlAdapter,
    PurificationZipArchive, analyze_formula_and_match_spectrum, parse_allotrope_asm,
    parse_tabular_chromatogram,
};
use chrom_model::{ArchiveLimits, ChromArchive, ChromRun};
use chrom_render::{
    render_chiral_butterfly, render_chiral_butterfly_pdf, render_purification_figure_1a,
    render_purification_pdf, render_sec_overlay_pdf, render_sec_stress_overlay,
    render_sequence_batch_pdf,
};
use clap::{Parser, Subcommand, ValueEnum};

#[derive(Debug, Parser)]
#[command(
    name = "chromsmith",
    version,
    about = "ChromSmith headless chromatography engine (Research & Process-Development Use Only - Non-GMP Release)"
)]
struct Cli {
    #[command(subcommand)]
    command: Commands,
}

#[derive(Debug, Clone, Copy, ValueEnum)]
enum ConventionArg {
    Usp621,
    UspLegacy,
    FoleyDorsey,
}

impl From<ConventionArg> for MethodConvention {
    fn from(value: ConventionArg) -> Self {
        match value {
            ConventionArg::Usp621 => MethodConvention::Usp621Harmonized,
            ConventionArg::UspLegacy => MethodConvention::UspLegacyTangent,
            ConventionArg::FoleyDorsey => MethodConvention::FoleyDorseyEmg,
        }
    }
}

#[derive(Debug, Clone, Copy, ValueEnum)]
enum SvgKindArg {
    Purification,
    Chiral,
    Sec,
}

#[derive(Debug, Clone, Copy, ValueEnum)]
enum HandoffTargetArg {
    Pixelogy,
    Sigcurve,
    Figsmith,
}

#[derive(Debug, Subcommand)]
enum Commands {
    /// List the 6 built-in deterministic dirty wet-lab demo datasets.
    DemoList,

    /// Detect and integrate peaks on a demo dataset or chromatogram file.
    Analyze {
        #[arg(long)]
        demo: Option<String>,
        #[arg(long)]
        input: Option<PathBuf>,
        #[arg(long, value_enum, default_value_t = ConventionArg::Usp621)]
        convention: ConventionArg,
        #[arg(long)]
        no_skim: bool,
    },

    /// Compute delay-compensated Beer-Lambert pooled protein yield and A260/A280 purity.
    PoolYield {
        #[arg(long, default_value = "his_sec_protein_purification")]
        demo: String,
        #[arg(long, default_value = "C1,C2,C3,C4")]
        fractions: String,
        #[arg(long)]
        delay_ml: Option<f64>,
        #[arg(long)]
        pathlength_mm: Option<f64>,
        #[arg(long)]
        mw_da: Option<f64>,
        #[arg(long)]
        eps280: Option<f64>,
    },

    /// Run racemate-verified Chiral HPLC %ee analysis with exponential tangent skim.
    ChiralEe {
        #[arg(long, default_value = "chiral_rider_butterfly")]
        demo: String,
        #[arg(long, value_enum, default_value_t = ConventionArg::Usp621)]
        convention: ConventionArg,
        #[arg(long)]
        no_skim: bool,
    },

    /// Run multi-run biologics SEC stress overlay with Total Area Recovery (% vs T0) frit-loss check.
    SecOverlay {
        #[arg(long, default_value = "igg_sec_6run_stress")]
        demo: String,
    },

    /// Export publication SVG (osi.panel.svg/1) and optional Vector PDF 1.4.
    ExportSvg {
        #[arg(long, value_enum, default_value_t = SvgKindArg::Purification)]
        kind: SvgKindArg,
        #[arg(long)]
        output: PathBuf,
        #[arg(long)]
        pdf: Option<PathBuf>,
        #[arg(long)]
        stacked: bool,
    },

    /// Export OSI Handoff v2 bundle for Pixelogy, SigCurve, or FigSmith.
    ExportHandoff {
        #[arg(long, value_enum)]
        target: HandoffTargetArg,
        #[arg(long)]
        output: Option<PathBuf>,
    },

    /// Emit schema-compliant osi-app.v2.json manifest.
    OsiManifest {
        #[arg(long)]
        output: Option<PathBuf>,
    },

    /// Index MS1/MS2 scan headers from an .mzML file without decoding binary peak arrays.
    MsScans {
        #[arg(long)]
        input: PathBuf,
    },

    /// Decode a single MS1 or MS2 spectrum by scan index, with optional HRMS formula/isotope matching.
    MsSpectrum {
        #[arg(long)]
        input: PathBuf,
        #[arg(long)]
        scan: usize,
        #[arg(long)]
        formula: Option<String>,
        #[arg(long)]
        adduct: Option<String>,
        #[arg(long, default_value_t = 10.0)]
        ppm: f64,
        #[arg(long, default_value_t = 8000)]
        max_peaks: usize,
    },

    /// Extract a dynamic MS1 Extracted Ion Chromatogram (EIC) at target m/z +/- ppm tolerance.
    ExtractEic {
        #[arg(long)]
        input: PathBuf,
        #[arg(long)]
        mz: f64,
        #[arg(long, default_value_t = 10.0)]
        ppm: f64,
    },

    /// Run a multi-injection analytical sequence batch with optional .chrommethod.json, CSV, and PDF export.
    Sequence {
        #[arg(long, default_value = "analytical_sequence_batch")]
        demo: String,
        #[arg(long)]
        method: Option<PathBuf>,
        #[arg(long)]
        csv: Option<PathBuf>,
        #[arg(long)]
        pdf: Option<PathBuf>,
    },
}

fn main() -> ExitCode {
    let cli = Cli::parse();
    match run_cli(cli) {
        Ok(()) => ExitCode::SUCCESS,
        Err(msg) => {
            eprintln!("chromsmith error: {msg}");
            ExitCode::FAILURE
        }
    }
}

fn run_cli(cli: Cli) -> Result<(), String> {
    match cli.command {
        Commands::DemoList => {
            let demos = list_demos();
            println!(
                "{}",
                serde_json::to_string_pretty(&demos).map_err(|e| e.to_string())?
            );
        }
        Commands::Analyze {
            demo,
            input,
            convention,
            no_skim,
        } => {
            let run = if let Some(path) = input {
                load_run_from_path(&path)?
            } else {
                let id_str = demo.as_deref().unwrap_or("his_sec_protein_purification");
                let id = DemoDatasetId::parse(id_str).map_err(|e| e.to_string())?;
                load_demo_runs(id)
                    .into_iter()
                    .next()
                    .ok_or_else(|| "demo produced no runs".to_string())?
            };
            let ch = run
                .primary_signal_channel()
                .ok_or_else(|| "run has no primary signal channel".to_string())?;
            let y_au = ch.y_in_au();
            let base = compute_baseline(&y_au, BaselineMethod::default(), None)
                .map_err(|e| e.to_string())?;
            let y_net: Vec<f64> = y_au
                .iter()
                .zip(base.iter())
                .map(|(&y, &b)| (y - b).max(0.0))
                .collect();
            let max_y = y_net.iter().copied().fold(0.0_f64, f64::max);
            let cfg = PeakDetectionConfig {
                min_height: (max_y * 0.005).max(1e-5),
                min_prominence: (max_y * 0.002).max(1e-5),
                min_width_pts: 3,
                auto_tangent_skim: !no_skim,
                convention: convention.into(),
            };
            let summary =
                detect_and_integrate_peaks(&ch.x, &y_net, &cfg).map_err(|e| e.to_string())?;
            println!(
                "{}",
                serde_json::to_string_pretty(&summary).map_err(|e| e.to_string())?
            );
        }
        Commands::PoolYield {
            demo,
            fractions,
            delay_ml,
            pathlength_mm,
            mw_da,
            eps280,
        } => {
            let _ = DemoDatasetId::parse(&demo).map_err(|e| e.to_string())?;
            let mut bundle = demo_his_sec_protein_purification();
            if let Some(pl) = pathlength_mm {
                bundle.run.column.flow_cell_pathlength_mm = Some(pl);
            }
            if let Some(mw) = mw_da {
                bundle.run.column.molecular_weight_da = Some(mw);
            }
            if let Some(e280) = eps280 {
                bundle.run.column.extinction_coeff_m_inv_cm_inv = Some(e280);
            }
            let frac_ids: Vec<String> = fractions
                .split(',')
                .map(str::trim)
                .filter(|s| !s.is_empty())
                .map(ToString::to_string)
                .collect();
            let delay = delay_ml.unwrap_or(bundle.run.delay_config.uv_to_fraction_ml);
            let yield_res = compute_pool_yield(&bundle.run, &frac_ids, delay, None)
                .map_err(|e| e.to_string())?;
            let a260 = compute_a260_a280_ratio(
                &bundle.run,
                yield_res.uv_window_start_ml + delay,
                yield_res.uv_window_end_ml + delay,
                delay,
            )
            .ok();
            let payload = serde_json::json!({
                "pool_yield": yield_res,
                "a260_a280": a260,
            });
            println!(
                "{}",
                serde_json::to_string_pretty(&payload).map_err(|e| e.to_string())?
            );
        }
        Commands::ChiralEe {
            demo,
            convention,
            no_skim,
        } => {
            let _ = DemoDatasetId::parse(&demo).map_err(|e| e.to_string())?;
            let bundle = demo_chiral_rider_butterfly();
            let res = analyze_chiral_ee(
                &bundle.sample,
                Some(&bundle.racemate),
                convention.into(),
                !no_skim,
            )
            .map_err(|e| e.to_string())?;
            println!(
                "{}",
                serde_json::to_string_pretty(&res).map_err(|e| e.to_string())?
            );
        }
        Commands::SecOverlay { demo } => {
            let _ = DemoDatasetId::parse(&demo).map_err(|e| e.to_string())?;
            let bundle = demo_igg_sec_6run_stress();
            let res = analyze_sec_stress_overlay(
                &bundle.runs,
                Some(&bundle.formulation_blank),
                &bundle.config,
            )
            .map_err(|e| e.to_string())?;
            println!(
                "{}",
                serde_json::to_string_pretty(&res).map_err(|e| e.to_string())?
            );
        }
        Commands::ExportSvg {
            kind,
            output,
            pdf,
            stacked,
        } => {
            let (svg, pdf_bytes) = match kind {
                SvgKindArg::Purification => {
                    let b = demo_his_sec_protein_purification();
                    let delay = b.run.delay_config.uv_to_fraction_ml;
                    let pool = compute_pool_yield(
                        &b.run,
                        &b.recommended_pool_fractions,
                        delay,
                        None,
                    )
                    .map_err(|e| e.to_string())?;
                    let a260 = compute_a260_a280_ratio(
                        &b.run,
                        pool.uv_window_start_ml + delay,
                        pool.uv_window_end_ml + delay,
                        delay,
                    )
                    .ok();
                    let sec_mw = estimate_apparent_sec_mw(
                        14.3,
                        b.run.column.void_volume_ml.unwrap_or(8.2),
                        b.run.column.total_included_volume_ml.unwrap_or(21.6),
                        &b.sec_standards,
                    )
                    .ok();
                    let svg = render_purification_figure_1a(
                        &b.run,
                        Some(&pool),
                        a260.as_ref(),
                        sec_mw.as_ref(),
                        delay,
                    )
                    .map_err(|e| e.to_string())?;
                    let pdf_b = if pdf.is_some() {
                        Some(render_purification_pdf(&b.run, Some(&pool)).map_err(|e| e.to_string())?)
                    } else {
                        None
                    };
                    (svg, pdf_b)
                }
                SvgKindArg::Chiral => {
                    let b = demo_chiral_rider_butterfly();
                    let res = analyze_chiral_ee(
                        &b.sample,
                        Some(&b.racemate),
                        MethodConvention::Usp621Harmonized,
                        true,
                    )
                    .map_err(|e| e.to_string())?;
                    let svg = render_chiral_butterfly(Some(&b.racemate), &b.sample, &res)
                        .map_err(|e| e.to_string())?;
                    let pdf_b = if pdf.is_some() {
                        Some(
                            render_chiral_butterfly_pdf(Some(&b.racemate), &b.sample, &res)
                                .map_err(|e| e.to_string())?,
                        )
                    } else {
                        None
                    };
                    (svg, pdf_b)
                }
                SvgKindArg::Sec => {
                    let b = demo_igg_sec_6run_stress();
                    let res = analyze_sec_stress_overlay(
                        &b.runs,
                        Some(&b.formulation_blank),
                        &b.config,
                    )
                    .map_err(|e| e.to_string())?;
                    let svg = render_sec_stress_overlay(&b.runs, &res, stacked)
                        .map_err(|e| e.to_string())?;
                    let pdf_b = if pdf.is_some() {
                        Some(
                            render_sec_overlay_pdf(&b.runs, &res).map_err(|e| e.to_string())?,
                        )
                    } else {
                        None
                    };
                    (svg, pdf_b)
                }
            };
            fs::write(&output, svg.as_bytes()).map_err(|e| e.to_string())?;
            if let (Some(pdf_path), Some(bytes)) = (pdf, pdf_bytes) {
                fs::write(&pdf_path, &bytes).map_err(|e| e.to_string())?;
            }
            println!(
                "{}",
                serde_json::json!({
                    "ok": true,
                    "svg_path": output,
                    "svg_bytes": svg.len()
                })
            );
        }
        Commands::ExportHandoff { target, output } => {
            let json_out = match target {
                HandoffTargetArg::Pixelogy => {
                    let b = demo_his_sec_protein_purification();
                    let delay = b.run.delay_config.uv_to_fraction_ml;
                    let pool = compute_pool_yield(
                        &b.run,
                        &b.recommended_pool_fractions,
                        delay,
                        None,
                    )
                    .map_err(|e| e.to_string())?;
                    let bundle = export_pixelogy_gel_manifest(&b.run, &pool, Some(48.5), 15.0)
                        .map_err(|e| e.to_string())?;
                    serde_json::to_string_pretty(&bundle).map_err(|e| e.to_string())?
                }
                HandoffTargetArg::Sigcurve => {
                    let b = demo_igg_sec_6run_stress();
                    let overlay = analyze_sec_stress_overlay(
                        &b.runs,
                        Some(&b.formulation_blank),
                        &b.config,
                    )
                    .map_err(|e| e.to_string())?;
                    let bundle =
                        export_sigcurve_kinetics(&overlay, &b.runs).map_err(|e| e.to_string())?;
                    serde_json::to_string_pretty(&bundle).map_err(|e| e.to_string())?
                }
                HandoffTargetArg::Figsmith => {
                    let b = demo_his_sec_protein_purification();
                    let delay = b.run.delay_config.uv_to_fraction_ml;
                    let pool = compute_pool_yield(
                        &b.run,
                        &b.recommended_pool_fractions,
                        delay,
                        None,
                    )
                    .map_err(|e| e.to_string())?;
                    let svg = render_purification_figure_1a(&b.run, Some(&pool), None, None, delay)
                        .map_err(|e| e.to_string())?;
                    let bundle = export_figsmith_panel(
                        &svg,
                        "Purification Figure 1A",
                        "purification_fig1a.svg",
                        b.run.raw_sha256.clone(),
                        vec![b.run.raw_sha256.clone()],
                    )
                    .map_err(|e| e.to_string())?;
                    serde_json::to_string_pretty(&bundle).map_err(|e| e.to_string())?
                }
            };
            if let Some(path) = output {
                fs::write(&path, json_out.as_bytes()).map_err(|e| e.to_string())?;
            } else {
                println!("{json_out}");
            }
        }
        Commands::OsiManifest { output } => {
            let manifest = osi_app_v2_manifest();
            let text = serde_json::to_string_pretty(&manifest).map_err(|e| e.to_string())?;
            if let Some(path) = output {
                fs::write(&path, text.as_bytes()).map_err(|e| e.to_string())?;
            } else {
                println!("{text}");
            }
        }
        Commands::MsScans { input } => {
            let limits = IoLimits::default();
            ClosedVendorBridge::reject_if_closed_vendor(&input, None).map_err(|e| e.to_string())?;
            let scans = OsiIndexedMzmlAdapter
                .list_ms_scans_from_file(&input, &limits)
                .map_err(|e| e.to_string())?;
            println!(
                "{}",
                serde_json::to_string_pretty(&scans).map_err(|e| e.to_string())?
            );
        }
        Commands::MsSpectrum {
            input,
            scan,
            formula,
            adduct,
            ppm,
            max_peaks,
        } => {
            let limits = IoLimits::default();
            ClosedVendorBridge::reject_if_closed_vendor(&input, None).map_err(|e| e.to_string())?;
            let spectrum = OsiIndexedMzmlAdapter
                .read_ms_spectrum_from_file(&input, scan, max_peaks, &limits)
                .map_err(|e| e.to_string())?;
            let formula_report = if let Some(ref form) = formula {
                Some(
                    analyze_formula_and_match_spectrum(
                        form,
                        adduct.as_deref(),
                        Some(&spectrum),
                        ppm,
                    )
                    .map_err(|e| e.to_string())?,
                )
            } else {
                None
            };
            let payload = serde_json::json!({
                "spectrum": spectrum,
                "formula_match": formula_report,
            });
            println!(
                "{}",
                serde_json::to_string_pretty(&payload).map_err(|e| e.to_string())?
            );
        }
        Commands::ExtractEic { input, mz, ppm } => {
            let limits = IoLimits::default();
            ClosedVendorBridge::reject_if_closed_vendor(&input, None).map_err(|e| e.to_string())?;
            let eic = OsiIndexedMzmlAdapter
                .extract_eic_channel_from_file(&input, mz, ppm, &limits)
                .map_err(|e| e.to_string())?;
            println!(
                "{}",
                serde_json::to_string_pretty(&eic).map_err(|e| e.to_string())?
            );
        }
        Commands::Sequence {
            demo,
            method,
            csv,
            pdf,
        } => {
            let _ = DemoDatasetId::parse(&demo).map_err(|e| e.to_string())?;
            let bundle = default_analytical_sequence_bundle();
            let active_method = if let Some(mpath) = method {
                let raw = fs::read_to_string(&mpath)
                    .map_err(|e| format!("failed reading method {}: {e}", mpath.display()))?;
                ProcessingMethod::from_json(&raw).map_err(|e| e.to_string())?
            } else {
                bundle.method
            };
            let report =
                evaluate_sequence_batch(&bundle.runs, &active_method, &bundle.rows, &HashMap::new())
                    .map_err(|e| e.to_string())?;
            if let Some(csv_path) = csv {
                fs::write(&csv_path, report.to_csv().as_bytes()).map_err(|e| e.to_string())?;
            }
            if let Some(pdf_path) = pdf {
                let bytes = render_sequence_batch_pdf(&report).map_err(|e| e.to_string())?;
                fs::write(&pdf_path, &bytes).map_err(|e| e.to_string())?;
            }
            println!(
                "{}",
                serde_json::to_string_pretty(&report).map_err(|e| e.to_string())?
            );
        }
    }
    Ok(())
}

fn load_run_from_path(path: &PathBuf) -> Result<ChromRun, String> {
    let limits = IoLimits::default();
    let ext = path
        .extension()
        .and_then(|s| s.to_str())
        .unwrap_or("")
        .to_ascii_lowercase();

    // Stream .mzML directly from disk via osi-ms-core::IndexedMzmlReader without loading full file into RAM
    if ext == "mzml" {
        ClosedVendorBridge::reject_if_closed_vendor(path, None).map_err(|e| e.to_string())?;
        return OsiIndexedMzmlAdapter
            .parse_file(path, &[], &limits)
            .map_err(|e| e.to_string());
    }

    let bytes = fs::read(path).map_err(|e| format!("failed reading {}: {e}", path.display()))?;
    ClosedVendorBridge::reject_if_closed_vendor(path, Some(&bytes)).map_err(|e| e.to_string())?;

    match ext.as_str() {
        "chrom" => {
            let s = std::str::from_utf8(&bytes).map_err(|e| e.to_string())?;
            Ok(ChromArchive::from_chrom_json(s)
                .map_err(|e| e.to_string())?
                .run)
        }
        "chromz" => Ok(
            ChromArchive::from_chromz_bytes(&bytes, &ArchiveLimits::default())
                .map_err(|e| e.to_string())?
                .run,
        ),
        "zip" => PurificationZipArchive::parse_bytes(&bytes, &limits).map_err(|e| e.to_string()),
        "res" => LegacyResCompound::parse_bytes(&bytes, &limits).map_err(|e| e.to_string()),
        "cdf" => Ok(AndiChromCdf::parse_bytes(&bytes, &limits)
            .map_err(|e| e.to_string())?
            .run),
        "json" => parse_allotrope_asm(&bytes, &limits).map_err(|e| e.to_string()),
        _ => parse_tabular_chromatogram(
            &bytes,
            path.file_stem()
                .and_then(|s| s.to_str())
                .unwrap_or("Chromatogram"),
            &limits,
        )
        .map_err(|e| e.to_string()),
    }
}
