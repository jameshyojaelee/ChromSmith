use std::fs;
use std::path::PathBuf;

use chrom_dsp::{
    A260A280Result, BaselineMethod, CalibrationLevel, CalibrationResult, CalibrationWeighting,
    ChiralEeResult, EmgFit, IntegrationSummary, MethodConvention,
    PdaHomogeneityResult, PoolYieldResult, ProcessingMethod, SecMwEstimate, SecOverlayConfig,
    SecStandardPoint, SecStressOverlayResult, SequenceBatchReport, SequenceInjectionRow,
    ShiftedFraction, TargetCompoundSpec, analyze_chiral_ee, analyze_pda_homogeneity,
    analyze_sec_stress_overlay, apply_injection_zero_and_delay, compute_a260_a280_ratio,
    compute_pool_yield, estimate_apparent_sec_mw, evaluate_sequence_batch, fit_calibration_curve,
    fit_emg_peak,
};
use chrom_engine::{
    ChromSession, DemoDatasetId, DemoDescriptor, PStashConstructImport, RunIntegrationReport,
    SessionSnapshot, ViewportSample, default_analytical_sequence_bundle,
    demo_his_sec_protein_purification, demo_igg_sec_6run_stress, export_figsmith_panel,
    export_pixelogy_gel_manifest, export_sigcurve_kinetics, list_demos, osi_app_v2_manifest,
};
use chrom_io::{
    AndiChromCdf, ClosedVendorBridge, FormulaAdductReport, IoLimits, LegacyResCompound,
    MsScanHeader, MsSpectrumView, OsiIndexedMzmlAdapter, PurificationZipArchive,
    analyze_formula_and_match_spectrum, parse_allotrope_asm, parse_tabular_chromatogram,
};
use chrom_model::{
    ArchiveLimits, ChromArchive, ChromRun, ColumnMetadata, Modality, POSTURE_NOTICE,
    RunIntegrationOverrides,
};
use chrom_render::{
    render_analytical_peaks_pdf, render_analytical_peaks_svg, render_chiral_butterfly,
    render_chiral_butterfly_pdf, render_purification_figure_1a, render_purification_pdf,
    render_sec_overlay_pdf, render_sec_stress_overlay, render_sequence_batch_pdf,
};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use tauri::State;

/// Shared Tauri desktop state wrapping thread-safe `ChromSession`.
#[derive(Debug, Default)]
pub struct DesktopState {
    pub session: ChromSession,
}

#[derive(Debug, Clone, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct RunSummaryDto {
    pub id: String,
    pub title: String,
    pub modality: Modality,
    pub channel_count: usize,
    pub fraction_count: usize,
    pub is_blank: bool,
    pub is_racemate: bool,
    pub timepoint_label: Option<String>,
}

#[derive(Debug, Clone, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct DesktopSnapshotDto {
    pub snapshot: SessionSnapshot,
    pub runs: Vec<RunSummaryDto>,
    pub active_run: Option<ChromRun>,
    pub posture_notice: String,
    pub can_undo: bool,
    pub can_redo: bool,
}

#[derive(Debug, Clone, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct PoolYieldReportDto {
    pub pool_yield: PoolYieldResult,
    pub a260_a280: Option<A260A280Result>,
    pub sec_mw: Option<SecMwEstimate>,
    pub shifted_fractions: Vec<ShiftedFraction>,
    pub posture_notice: String,
}

#[derive(Debug, Clone, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct DefaultSequenceBundleDto {
    pub method: ProcessingMethod,
    pub rows: Vec<SequenceInjectionRow>,
}

/// Maximum number of files accepted in a single multi-file open dialog selection.
const MAX_MULTI_OPEN_FILES: usize = 64;
/// Maximum `.chrommethod.json` size accepted from disk (2 MiB).
const MAX_METHOD_FILE_BYTES: u64 = 2 * 1024 * 1024;
/// Maximum number of points accepted by `chrom_fit_emg_peak`.
const MAX_EMG_FIT_POINTS: usize = 100_000;
/// Maximum number of MS peaks returned to the UI per spectrum read.
const MAX_SPECTRUM_PEAKS_CAP: usize = 50_000;
#[derive(Debug, Clone, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct ChiralAnalyzeRequest {
    pub sample_run_id: Option<String>,
    pub racemate_run_id: Option<String>,
    pub convention: Option<MethodConvention>,
    pub auto_tangent_skim: Option<bool>,
}

#[derive(Debug, Clone, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct PdaHomogeneityRequest {
    pub run_id: Option<String>,
    pub window_start_min: f64,
    pub window_end_min: f64,
}

#[derive(Debug, Clone, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct WlsCalibrationRequest {
    pub levels: Vec<CalibrationLevel>,
    pub weighting: CalibrationWeighting,
}

#[derive(Debug, Clone, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct RenderSvgRequest {
    pub kind: Option<String>,
    pub auto_tangent_skim: Option<bool>,
    #[serde(default)]
    pub sec_config: Option<SecOverlayConfig>,
}

#[derive(Debug, Clone, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct ExportHandoffRequest {
    pub target: String,
    pub load_volume_ul: Option<f64>,
    pub figure_kind: Option<String>,
    #[serde(default)]
    pub sec_config: Option<SecOverlayConfig>,
}

fn build_snapshot(session: &ChromSession) -> Result<DesktopSnapshotDto, String> {
    let snapshot = session.snapshot().map_err(|e| e.to_string())?;
    let all_runs = session.all_runs().map_err(|e| e.to_string())?;
    let runs: Vec<RunSummaryDto> = all_runs
        .iter()
        .map(|r| RunSummaryDto {
            id: r.id.clone(),
            title: r.title.clone(),
            modality: r.modality,
            channel_count: r.channels.len(),
            fraction_count: r.fractions.len(),
            is_blank: r.sample.is_blank,
            is_racemate: r.sample.is_racemate,
            timepoint_label: r.sample.timepoint_label.clone(),
        })
        .collect();
    let active_run = session.active_run().ok();
    let can_undo = session.can_undo().unwrap_or(false);
    let can_redo = session.can_redo().unwrap_or(false);
    Ok(DesktopSnapshotDto {
        snapshot,
        runs,
        active_run,
        posture_notice: POSTURE_NOTICE.to_string(),
        can_undo,
        can_redo,
    })
}

fn utc_now_iso() -> String {
    let secs = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap_or_default()
        .as_secs();
    let days = (secs / 86_400) as i64;
    let sod = secs % 86_400;
    let hour = sod / 3_600;
    let min = (sod % 3_600) / 60;
    let sec = sod % 60;
    // Howard Hinnant's civil-from-days algorithm
    let z = days + 719_468;
    let era = if z >= 0 { z } else { z - 146_096 } / 146_097;
    let doe = (z - era * 146_097) as u64;
    let yoe = (doe - doe / 1_460 + doe / 36_524 - doe / 146_096) / 365;
    let y = (yoe as i64) + era * 400;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let m = if mp < 10 { mp + 3 } else { mp - 9 };
    let year = if m <= 2 { y + 1 } else { y };
    format!("{year:04}-{m:02}-{d:02}T{hour:02}:{min:02}:{sec:02}Z")
}

fn open_file_into_session(
    session: &ChromSession,
    path: &str,
    eic_targets: Option<Vec<(f64, f64)>>,
) -> Result<DesktopSnapshotDto, String> {
    let pb = PathBuf::from(path);
    let limits = IoLimits::default();
    let ext = pb
        .extension()
        .and_then(|s| s.to_str())
        .unwrap_or("")
        .to_ascii_lowercase();

    // Honest refusal for closed vendor binaries (.raw, .wiff, .wiff2, .d, .lcd, .qgd, .ch, .baf, .tdf)
    ClosedVendorBridge::reject_if_closed_vendor(&pb, None).map_err(|e| e.to_string())?;

    let run: ChromRun = if ext == "mzml" {
        // Lazy streaming directly from disk via osi-ms-core::IndexedMzmlReader
        let targets = eic_targets.unwrap_or_default();
        OsiIndexedMzmlAdapter
            .parse_file(&pb, &targets, &limits)
            .map_err(|e| e.to_string())?
    } else {
        // Security OOM guard: check file metadata size BEFORE loading into RAM
        let file_len = fs::metadata(&pb)
            .map_err(|e| format!("failed inspecting {}: {e}", pb.display()))?
            .len();
        if file_len > limits.max_file_bytes as u64 {
            return Err(format!(
                "file {} size ({file_len} bytes) exceeds maximum allowed limit ({} bytes)",
                pb.display(),
                limits.max_file_bytes
            ));
        }
        let bytes = fs::read(&pb).map_err(|e| format!("failed reading {}: {e}", pb.display()))?;
        ClosedVendorBridge::reject_if_closed_vendor(&pb, Some(&bytes))
            .map_err(|e| e.to_string())?;
        match ext.as_str() {
            "chrom" => {
                let s = std::str::from_utf8(&bytes).map_err(|e| e.to_string())?;
                ChromArchive::from_chrom_json(s)
                    .map_err(|e| e.to_string())?
                    .run
            }
            "chromz" => {
                ChromArchive::from_chromz_bytes(&bytes, &ArchiveLimits::default())
                    .map_err(|e| e.to_string())?
                    .run
            }
            "zip" => PurificationZipArchive::parse_bytes(&bytes, &limits)
                .map_err(|e| e.to_string())?,
            "res" => {
                LegacyResCompound::parse_bytes(&bytes, &limits).map_err(|e| e.to_string())?
            }
            "cdf" => AndiChromCdf::parse_bytes(&bytes, &limits)
                .map_err(|e| e.to_string())?
                .run,
            "json" => parse_allotrope_asm(&bytes, &limits).map_err(|e| e.to_string())?,
            _ => parse_tabular_chromatogram(
                &bytes,
                pb.file_stem()
                    .and_then(|s| s.to_str())
                    .unwrap_or("Chromatogram"),
                &limits,
            )
            .map_err(|e| e.to_string())?,
        }
    };

    let id = session.add_run(run).map_err(|e| e.to_string())?;
    if ext == "mzml" {
        session
            .register_mzml_file_source(&id, pb)
            .map_err(|e| e.to_string())?;
    }
    session.set_active_run(&id).map_err(|e| e.to_string())?;
    build_snapshot(session)
}

fn sanitize_filename_stem(raw: &str) -> String {
    let cleaned: String = raw
        .chars()
        .map(|c| {
            if c.is_ascii_alphanumeric() || matches!(c, '-' | '_') {
                c
            } else {
                '_'
            }
        })
        .collect();
    let trimmed = cleaned.trim_matches('_');
    if trimmed.is_empty() {
        "chromsmith_run".to_string()
    } else {
        trimmed.chars().take(64).collect()
    }
}

fn ensure_extension(path: PathBuf, required_ext: &str) -> PathBuf {
    let current = path
        .extension()
        .and_then(|s| s.to_str())
        .map(|s| s.to_ascii_lowercase());
    if current.as_deref() == Some(required_ext) {
        path
    } else {
        let mut os = path.into_os_string();
        os.push(".");
        os.push(required_ext);
        PathBuf::from(os)
    }
}

fn render_figure_bytes(
    session: &ChromSession,
    kind: &str,
    format: &str,
    auto_tangent_skim: Option<bool>,
    sec_config: Option<SecOverlayConfig>,
) -> Result<Vec<u8>, String> {
    if format != "pdf" && format != "svg" {
        return Err(format!(
            "unsupported figure format '{format}' (expected pdf or svg)"
        ));
    }
    if !matches!(kind, "purification" | "chiral" | "sec" | "analytical") {
        return Err(format!(
            "unsupported figure kind '{kind}' (expected purification, chiral, sec, or analytical)"
        ));
    }

    match (kind, format) {
        ("analytical", fmt) => {
            let run = session.active_run().map_err(|e| e.to_string())?;
            let skim = auto_tangent_skim.unwrap_or(true);
            let report = session
                .analyze_run_integration(Some(&run.id), None, None, skim)
                .map_err(|e| e.to_string())?;
            if fmt == "svg" {
                render_analytical_peaks_svg(
                    &run,
                    &report.x,
                    &report.y_raw,
                    &report.baseline,
                    &report.summary,
                )
                .map(String::into_bytes)
                .map_err(|e| e.to_string())
            } else {
                render_analytical_peaks_pdf(
                    &run,
                    &report.x,
                    &report.y_raw,
                    &report.baseline,
                    &report.summary,
                )
                .map_err(|e| e.to_string())
            }
        }
        ("chiral", fmt) => {
            let all_runs = session.all_runs().map_err(|e| e.to_string())?;
            let snap = session.snapshot().map_err(|e| e.to_string())?;
            let sample = all_runs
                .iter()
                .find(|r| r.modality == Modality::ChiralHplc && !r.sample.is_racemate)
                .cloned()
                .ok_or_else(|| "no chiral sample run loaded".to_string())?;
            let racemate = all_runs
                .iter()
                .find(|r| r.modality == Modality::ChiralHplc && r.sample.is_racemate);
            let skim = auto_tangent_skim.unwrap_or(true);
            let res = analyze_chiral_ee(&sample, racemate, snap.convention, skim)
                .map_err(|e| e.to_string())?;
            if fmt == "svg" {
                render_chiral_butterfly(racemate, &sample, &res)
                    .map(String::into_bytes)
                    .map_err(|e| e.to_string())
            } else {
                render_chiral_butterfly_pdf(racemate, &sample, &res).map_err(|e| e.to_string())
            }
        }
        ("sec", fmt) => {
            let all_runs = session.all_runs().map_err(|e| e.to_string())?;
            let blank = all_runs
                .iter()
                .find(|r| r.modality == Modality::BiologicsSec && r.sample.is_blank);
            let samples: Vec<ChromRun> = all_runs
                .iter()
                .filter(|r| r.modality == Modality::BiologicsSec && !r.sample.is_blank)
                .cloned()
                .collect();
            if samples.is_empty() {
                return Err(
                    "no biologics SEC runs loaded; load the 6-Run IgG SEC Stress demo first".into(),
                );
            }
            let cfg = resolve_sec_overlay_config(&samples, sec_config)?;
            let res =
                analyze_sec_stress_overlay(&samples, blank, &cfg).map_err(|e| e.to_string())?;
            if fmt == "svg" {
                render_sec_stress_overlay(&samples, &res, false)
                    .map(String::into_bytes)
                    .map_err(|e| e.to_string())
            } else {
                render_sec_overlay_pdf(&samples, &res).map_err(|e| e.to_string())
            }
        }
        (_, fmt) => {
            let run = session.active_run().map_err(|e| e.to_string())?;
            let snap = session.snapshot().map_err(|e| e.to_string())?;
            let pool = if !snap.selected_pool_fractions.is_empty() {
                compute_pool_yield(
                    &run,
                    &snap.selected_pool_fractions,
                    snap.delay_volume_ml,
                    None,
                )
                .ok()
            } else {
                None
            };
            if fmt == "svg" {
                let a260 = pool.as_ref().and_then(|p| {
                    compute_a260_a280_ratio(&run, p.uv_window_start_ml, p.uv_window_end_ml, 0.0)
                        .ok()
                });
                render_purification_figure_1a(
                    &run,
                    pool.as_ref(),
                    a260.as_ref(),
                    None,
                    snap.delay_volume_ml,
                )
                .map(String::into_bytes)
                .map_err(|e| e.to_string())
            } else {
                render_purification_pdf(&run, pool.as_ref()).map_err(|e| e.to_string())
            }
        }
    }
}

#[tauri::command]
pub fn chrom_list_demos() -> Vec<DemoDescriptor> {
    list_demos()
}

#[tauri::command]
pub fn chrom_load_demo(
    state: State<'_, DesktopState>,
    demo_slug: String,
) -> Result<DesktopSnapshotDto, String> {
    let id = DemoDatasetId::parse(&demo_slug).map_err(|e| e.to_string())?;
    let loaded_ids = state.session.load_demo(id).map_err(|e| e.to_string())?;

    // Set sensible initial defaults for purification & chiral demos
    if id == DemoDatasetId::HisSecProteinPurification {
        let bundle = demo_his_sec_protein_purification();
        let _ = state.session.set_pool_fractions(bundle.recommended_pool_fractions);
    } else if id == DemoDatasetId::ChiralRiderButterfly && loaded_ids.len() >= 2 {
        let _ = state.session.set_active_run(&loaded_ids[1]);
    }
    build_snapshot(&state.session)
}

#[tauri::command]
pub fn chrom_open_file(
    state: State<'_, DesktopState>,
    path: String,
    eic_targets: Option<Vec<(f64, f64)>>,
) -> Result<DesktopSnapshotDto, String> {
    open_file_into_session(&state.session, &path, eic_targets)
}

#[tauri::command]
pub async fn chrom_pick_and_open_file(
    state: State<'_, DesktopState>,
) -> Result<Option<DesktopSnapshotDto>, String> {
    #[allow(unused_mut)]
    let mut dialog = rfd::AsyncFileDialog::new().set_title("Open Chromatography Data");
    // Omit filters on macOS because NSOpenPanel merges filters into a single literal extension
    // list and treats "*" literally, preventing users from picking closed-vendor files (.raw/.d).
    #[cfg(not(target_os = "macos"))]
    {
        dialog = dialog
            .add_filter(
                "Chromatography Files",
                &[
                    "chrom", "chromz", "mzML", "mzml", "cdf", "zip", "res", "csv", "tsv", "json",
                ],
            )
            .add_filter("All Files", &["*"]);
    }

    let Some(handle) = dialog.pick_file().await else {
        return Ok(None);
    };
    let path_str = handle
        .path()
        .to_str()
        .ok_or_else(|| "selected path contains invalid UTF-8".to_string())?
        .to_string();
    let session = state.session.clone();
    tauri::async_runtime::spawn_blocking(move || open_file_into_session(&session, &path_str, None))
        .await
        .map_err(|e| format!("file open worker failed: {e}"))?
        .map(Some)
}

#[tauri::command]
pub async fn chrom_pick_and_open_files(
    state: State<'_, DesktopState>,
) -> Result<Option<DesktopSnapshotDto>, String> {
    #[allow(unused_mut)]
    let mut dialog = rfd::AsyncFileDialog::new().set_title("Open Chromatography Data (Single or Batch)");
    #[cfg(not(target_os = "macos"))]
    {
        dialog = dialog
            .add_filter(
                "Chromatography Files",
                &[
                    "chrom", "chromz", "mzML", "mzml", "cdf", "zip", "res", "csv", "tsv", "json",
                ],
            )
            .add_filter("All Files", &["*"]);
    }

    let Some(handles) = dialog.pick_files().await else {
        return Ok(None);
    };
    if handles.is_empty() {
        return Ok(None);
    }
    if handles.len() > MAX_MULTI_OPEN_FILES {
        return Err(format!(
            "selected {} files, exceeding maximum batch open limit of {MAX_MULTI_OPEN_FILES}",
            handles.len()
        ));
    }

    let mut paths = Vec::with_capacity(handles.len());
    for h in handles {
        let p = h
            .path()
            .to_str()
            .ok_or_else(|| "selected path contains invalid UTF-8".to_string())?
            .to_string();
        paths.push(p);
    }

    let session = state.session.clone();
    tauri::async_runtime::spawn_blocking(move || {
        let mut last_snap = None;
        for p in paths {
            last_snap = Some(
                open_file_into_session(&session, &p, None)
                    .map_err(|e| format!("{p}: {e}"))?,
            );
        }
        Ok(last_snap)
    })
    .await
    .map_err(|e| format!("batch file open worker failed: {e}"))?
}

#[tauri::command]
pub async fn chrom_save_archive_dialog(
    state: State<'_, DesktopState>,
    format: Option<String>,
) -> Result<Option<String>, String> {
    let active_id = state.session.active_run().map_err(|e| e.to_string())?.id;
    let active_run = state
        .session
        .export_run_with_overrides(&active_id)
        .map_err(|e| e.to_string())?;
    let default_ext = match format
        .as_deref()
        .unwrap_or("chromz")
        .to_ascii_lowercase()
        .as_str()
    {
        "chrom" => "chrom",
        _ => "chromz",
    };
    let stem = sanitize_filename_stem(&active_run.id);
    let dialog = rfd::AsyncFileDialog::new()
        .set_title("Save ChromSmith Archive")
        .set_file_name(format!("{stem}.{default_ext}"))
        .add_filter("ChromSmith Archive (.chromz)", &["chromz"])
        .add_filter("ChromSmith Study JSON (.chrom)", &["chrom"]);

    let Some(handle) = dialog.save_file().await else {
        return Ok(None);
    };
    let raw_path = handle.path().to_path_buf();

    let chosen_ext = raw_path
        .extension()
        .and_then(|s| s.to_str())
        .map(|s| s.to_ascii_lowercase())
        .filter(|e| e == "chrom" || e == "chromz")
        .unwrap_or_else(|| default_ext.to_string());
    let out_path = ensure_extension(raw_path, &chosen_ext);

    tauri::async_runtime::spawn_blocking(move || {
        let archive = ChromArchive::new(active_run, utc_now_iso()).map_err(|e| e.to_string())?;
        if chosen_ext == "chrom" {
            let json = archive.to_chrom_json().map_err(|e| e.to_string())?;
            fs::write(&out_path, json.as_bytes())
                .map_err(|e| format!("failed saving {}: {e}", out_path.display()))?;
        } else {
            let bytes = archive.to_chromz_bytes().map_err(|e| e.to_string())?;
            fs::write(&out_path, &bytes)
                .map_err(|e| format!("failed saving {}: {e}", out_path.display()))?;
        }
        Ok(Some(out_path.to_string_lossy().into_owned()))
    })
    .await
    .map_err(|e| format!("archive save worker failed: {e}"))?
}

#[tauri::command]
pub async fn chrom_export_figure_dialog(
    state: State<'_, DesktopState>,
    kind: String,
    format: String,
    auto_tangent_skim: Option<bool>,
    sec_config: Option<SecOverlayConfig>,
) -> Result<Option<String>, String> {
    let norm_fmt = format.to_ascii_lowercase();
    let norm_kind = kind.to_ascii_lowercase();
    let session = state.session.clone();
    let kind_for_render = norm_kind.clone();
    let fmt_for_render = norm_fmt.clone();

    // Render & validate BEFORE opening the Save dialog so errors fail fast cleanly
    let rendered_bytes = tauri::async_runtime::spawn_blocking(move || {
        render_figure_bytes(
            &session,
            &kind_for_render,
            &fmt_for_render,
            auto_tangent_skim,
            sec_config,
        )
    })
    .await
    .map_err(|e| format!("figure render worker failed: {e}"))??;

    let filter_label = if norm_fmt == "pdf" {
        "Vector PDF 1.4 (.pdf)"
    } else {
        "Publication SVG (.svg)"
    };
    let default_name = format!(
        "chromsmith_{}_figure.{}",
        sanitize_filename_stem(&norm_kind),
        norm_fmt
    );
    let dialog = rfd::AsyncFileDialog::new()
        .set_title("Export Publication Figure")
        .set_file_name(default_name)
        .add_filter(filter_label, &[norm_fmt.as_str()]);

    let Some(handle) = dialog.save_file().await else {
        return Ok(None);
    };
    let out_path = ensure_extension(handle.path().to_path_buf(), &norm_fmt);

    tauri::async_runtime::spawn_blocking(move || {
        fs::write(&out_path, &rendered_bytes)
            .map_err(|e| format!("failed writing {}: {e}", out_path.display()))?;
        Ok(Some(out_path.to_string_lossy().into_owned()))
    })
    .await
    .map_err(|e| format!("figure write worker failed: {e}"))?
}

#[tauri::command]
pub fn chrom_undo(state: State<'_, DesktopState>) -> Result<DesktopSnapshotDto, String> {
    let _ = state.session.undo().map_err(|e| e.to_string())?;
    build_snapshot(&state.session)
}

#[tauri::command]
pub fn chrom_redo(state: State<'_, DesktopState>) -> Result<DesktopSnapshotDto, String> {
    let _ = state.session.redo().map_err(|e| e.to_string())?;
    build_snapshot(&state.session)
}

#[tauri::command]
pub fn chrom_set_run_metadata(
    state: State<'_, DesktopState>,
    run_id: Option<String>,
    modality: Option<Modality>,
    is_blank: Option<bool>,
    is_racemate: Option<bool>,
    timepoint_label: Option<String>,
    clear_timepoint_label: Option<bool>,
) -> Result<DesktopSnapshotDto, String> {
    let tp_update = if clear_timepoint_label.unwrap_or(false) {
        Some(None)
    } else {
        timepoint_label.map(Some)
    };
    state
        .session
        .set_run_metadata(
            run_id.as_deref(),
            modality,
            is_blank,
            is_racemate,
            tp_update,
        )
        .map_err(|e| e.to_string())?;
    build_snapshot(&state.session)
}

#[tauri::command]
pub fn chrom_get_snapshot(state: State<'_, DesktopState>) -> Result<DesktopSnapshotDto, String> {
    build_snapshot(&state.session)
}

#[tauri::command]
pub fn chrom_get_run(
    state: State<'_, DesktopState>,
    run_id: String,
) -> Result<ChromRun, String> {
    state.session.get_run(&run_id).map_err(|e| e.to_string())
}

#[tauri::command]
pub fn chrom_set_active_run(
    state: State<'_, DesktopState>,
    run_id: String,
) -> Result<DesktopSnapshotDto, String> {
    state
        .session
        .set_active_run(&run_id)
        .map_err(|e| e.to_string())?;
    build_snapshot(&state.session)
}

#[tauri::command]
pub fn chrom_query_viewport(
    state: State<'_, DesktopState>,
    run_id: String,
    channel_id: String,
    x_start: f64,
    x_end: f64,
    target_pixels: usize,
) -> Result<Vec<ViewportSample>, String> {
    state
        .session
        .query_channel_viewport(&run_id, &channel_id, x_start, x_end, target_pixels)
        .map_err(|e| e.to_string())
}

#[tauri::command]
pub fn chrom_set_delay_volume(
    state: State<'_, DesktopState>,
    delay_ml: f64,
) -> Result<DesktopSnapshotDto, String> {
    state
        .session
        .set_delay_volume(delay_ml)
        .map_err(|e| e.to_string())?;
    build_snapshot(&state.session)
}

#[tauri::command]
pub fn chrom_set_pool_fractions(
    state: State<'_, DesktopState>,
    fraction_ids: Vec<String>,
) -> Result<DesktopSnapshotDto, String> {
    state
        .session
        .set_pool_fractions(fraction_ids)
        .map_err(|e| e.to_string())?;
    build_snapshot(&state.session)
}

#[tauri::command]
pub fn chrom_set_convention(
    state: State<'_, DesktopState>,
    convention: MethodConvention,
) -> Result<DesktopSnapshotDto, String> {
    state
        .session
        .set_convention(convention)
        .map_err(|e| e.to_string())?;
    build_snapshot(&state.session)
}

#[tauri::command]
pub fn chrom_set_column_metadata(
    state: State<'_, DesktopState>,
    run_id: Option<String>,
    column: ColumnMetadata,
) -> Result<DesktopSnapshotDto, String> {
    state
        .session
        .set_column_metadata(run_id.as_deref(), column)
        .map_err(|e| e.to_string())?;
    build_snapshot(&state.session)
}

#[tauri::command]
pub fn chrom_analyze_peaks(state: State<'_, DesktopState>) -> Result<IntegrationSummary, String> {
    state
        .session
        .analyze_active_peaks()
        .map_err(|e| e.to_string())
}

#[tauri::command]
pub fn chrom_compute_pool_yield(
    state: State<'_, DesktopState>,
    override_fraction_ids: Option<Vec<String>>,
    override_delay_ml: Option<f64>,
    sec_standards: Option<Vec<SecStandardPoint>>,
) -> Result<PoolYieldReportDto, String> {
    let run = state.session.active_run().map_err(|e| e.to_string())?;
    let snap = state.session.snapshot().map_err(|e| e.to_string())?;
    let frac_ids = override_fraction_ids.unwrap_or(snap.selected_pool_fractions);
    let delay_ml = override_delay_ml.unwrap_or(snap.delay_volume_ml);

    let axis_view = apply_injection_zero_and_delay(&run, delay_ml).map_err(|e| e.to_string())?;
    let pool_yield =
        compute_pool_yield(&run, &frac_ids, delay_ml, None).map_err(|e| e.to_string())?;

    // `pool_yield.uv_window_*` is already delay-shifted onto UV detector coordinates, so pass `0.0`.
    let a260_a280 = compute_a260_a280_ratio(
        &run,
        pool_yield.uv_window_start_ml,
        pool_yield.uv_window_end_ml,
        0.0,
    )
    .ok();

    // Only apply built-in demo SEC calibration standards when the active run is actually the
    // built-in purification demo; never silently inject demo standards onto user-imported runs!
    let user_supplied_stds = sec_standards.as_ref().is_some_and(|s| !s.is_empty());
    let effective_stds = match sec_standards {
        Some(s) if !s.is_empty() => Some(s),
        _ => {
            let demo = demo_his_sec_protein_purification();
            if run.id == demo.run.id && run.raw_sha256 == demo.run.raw_sha256 {
                Some(demo.sec_standards)
            } else {
                None
            }
        }
    };

    let mid_vol = 0.5 * (pool_yield.uv_window_start_ml + pool_yield.uv_window_end_ml);
    let sec_mw = if let (Some(v0), Some(vt), Some(stds)) = (
        run.column.void_volume_ml,
        run.column.total_included_volume_ml,
        effective_stds.as_deref(),
    ) {
        match estimate_apparent_sec_mw(mid_vol, v0, vt, stds) {
            Ok(est) => Some(est),
            Err(e) if user_supplied_stds => {
                return Err(format!("invalid custom SEC standards: {e}"));
            }
            Err(_) => None,
        }
    } else {
        None
    };

    Ok(PoolYieldReportDto {
        pool_yield,
        a260_a280,
        sec_mw,
        shifted_fractions: axis_view.fractions,
        posture_notice: POSTURE_NOTICE.to_string(),
    })
}

#[tauri::command]
pub fn chrom_analyze_chiral_ee(
    state: State<'_, DesktopState>,
    request: Option<ChiralAnalyzeRequest>,
) -> Result<ChiralEeResult, String> {
    let req = request.unwrap_or(ChiralAnalyzeRequest {
        sample_run_id: None,
        racemate_run_id: None,
        convention: None,
        auto_tangent_skim: Some(true),
    });
    let snap = state.session.snapshot().map_err(|e| e.to_string())?;
    let all_runs = state.session.all_runs().map_err(|e| e.to_string())?;

    let sample = match req.sample_run_id.as_deref() {
        Some(id) => state.session.get_run(id).map_err(|e| e.to_string())?,
        None => all_runs
            .iter()
            .find(|r| r.modality == Modality::ChiralHplc && !r.sample.is_racemate)
            .cloned()
            .or_else(|| state.session.active_run().ok())
            .ok_or_else(|| "no chiral sample run loaded".to_string())?,
    };

    let racemate = match req.racemate_run_id.as_deref() {
        Some(id) => state.session.get_run(id).ok(),
        None => all_runs
            .iter()
            .find(|r| r.modality == Modality::ChiralHplc && r.sample.is_racemate)
            .cloned(),
    };

    let conv = req.convention.unwrap_or(snap.convention);
    let skim = req.auto_tangent_skim.unwrap_or(true);
    analyze_chiral_ee(&sample, racemate.as_ref(), conv, skim).map_err(|e| e.to_string())
}

fn resolve_sec_overlay_config(
    sample_runs: &[ChromRun],
    user_config: Option<SecOverlayConfig>,
) -> Result<SecOverlayConfig, String> {
    if let Some(cfg) = user_config {
        return Ok(cfg);
    }
    let demo = demo_igg_sec_6run_stress();
    let is_demo = !sample_runs.is_empty()
        && sample_runs
            .iter()
            .all(|r| demo.runs.iter().any(|dr| dr.id == r.id && dr.raw_sha256 == r.raw_sha256));
    if is_demo {
        Ok(demo.config)
    } else {
        Err("SEC overlay windows (SecOverlayConfig: hmw_window, monomer_window, lmw_window) must be supplied explicitly for user-imported runs.".into())
    }
}

#[tauri::command]
pub fn chrom_analyze_sec_overlay(
    state: State<'_, DesktopState>,
    config: Option<SecOverlayConfig>,
) -> Result<SecStressOverlayResult, String> {
    let all_runs = state.session.all_runs().map_err(|e| e.to_string())?;
    let blank = all_runs
        .iter()
        .find(|r| r.modality == Modality::BiologicsSec && r.sample.is_blank);
    let sample_runs: Vec<ChromRun> = all_runs
        .iter()
        .filter(|r| r.modality == Modality::BiologicsSec && !r.sample.is_blank)
        .cloned()
        .collect();
    if sample_runs.is_empty() {
        return Err("no biologics SEC runs loaded; load the 6-Run IgG SEC Stress demo first".into());
    }
    let cfg = resolve_sec_overlay_config(&sample_runs, config)?;
    analyze_sec_stress_overlay(&sample_runs, blank, &cfg).map_err(|e| e.to_string())
}

#[tauri::command]
pub fn chrom_analyze_pda_homogeneity(
    state: State<'_, DesktopState>,
    request: PdaHomogeneityRequest,
) -> Result<PdaHomogeneityResult, String> {
    let run = match request.run_id.as_deref() {
        Some(id) => state.session.get_run(id).map_err(|e| e.to_string())?,
        None => state.session.active_run().map_err(|e| e.to_string())?,
    };
    let pda = run
        .channels
        .iter()
        .find_map(|c| c.pda.as_ref())
        .ok_or_else(|| "active run does not contain a 3D PDA matrix".to_string())?;
    analyze_pda_homogeneity(pda, request.window_start_min, request.window_end_min)
        .map_err(|e| e.to_string())
}

#[tauri::command]
pub fn chrom_fit_wls_calibration(
    request: WlsCalibrationRequest,
) -> Result<CalibrationResult, String> {
    fit_calibration_curve(&request.levels, request.weighting).map_err(|e| e.to_string())
}

#[tauri::command]
pub fn chrom_render_svg(
    state: State<'_, DesktopState>,
    request: Option<RenderSvgRequest>,
) -> Result<String, String> {
    let kind = request
        .as_ref()
        .and_then(|r| r.kind.as_deref())
        .unwrap_or("purification")
        .to_ascii_lowercase();
    let auto_tangent_skim = request.as_ref().and_then(|r| r.auto_tangent_skim);
    let sec_config = request.and_then(|r| r.sec_config);
    let bytes = render_figure_bytes(&state.session, &kind, "svg", auto_tangent_skim, sec_config)?;
    String::from_utf8(bytes).map_err(|e| format!("rendered SVG is invalid UTF-8: {e}"))
}

#[tauri::command]
pub fn chrom_export_handoff(
    state: State<'_, DesktopState>,
    request: ExportHandoffRequest,
) -> Result<Value, String> {
    match request.target.to_ascii_lowercase().as_str() {
        "pixelogy" => {
            let run = state.session.active_run().map_err(|e| e.to_string())?;
            let snap = state.session.snapshot().map_err(|e| e.to_string())?;
            let pool = compute_pool_yield(
                &run,
                &snap.selected_pool_fractions,
                snap.delay_volume_ml,
                None,
            )
            .map_err(|e| e.to_string())?;
            let bundle = export_pixelogy_gel_manifest(
                &run,
                &pool,
                run.column.molecular_weight_da.map(|mw| mw / 1000.0),
                request.load_volume_ul.unwrap_or(10.0),
            )
            .map_err(|e| e.to_string())?;
            serde_json::to_value(bundle).map_err(|e| e.to_string())
        }
        "sigcurve" => {
            let all_runs = state.session.all_runs().map_err(|e| e.to_string())?;
            let blank = all_runs
                .iter()
                .find(|r| r.modality == Modality::BiologicsSec && r.sample.is_blank);
            let samples: Vec<ChromRun> = all_runs
                .iter()
                .filter(|r| r.modality == Modality::BiologicsSec && !r.sample.is_blank)
                .cloned()
                .collect();
            if samples.is_empty() {
                return Err(
                    "no biologics SEC runs loaded; load the 6-Run IgG SEC Stress demo first".into(),
                );
            }
            let cfg = resolve_sec_overlay_config(&samples, request.sec_config)?;
            let overlay = analyze_sec_stress_overlay(&samples, blank, &cfg)
                .map_err(|e| e.to_string())?;
            let bundle =
                export_sigcurve_kinetics(&overlay, &samples).map_err(|e| e.to_string())?;
            serde_json::to_value(bundle).map_err(|e| e.to_string())
        }
        "figsmith" => {
            let fig_kind = request.figure_kind.as_deref().unwrap_or("purification");
            let svg = chrom_render_svg(
                state.clone(),
                Some(RenderSvgRequest {
                    kind: Some(fig_kind.to_string()),
                    auto_tangent_skim: Some(true),
                    sec_config: request.sec_config,
                }),
            )?;
            let run = state.session.active_run().map_err(|e| e.to_string())?;
            let bundle = export_figsmith_panel(
                &svg,
                format!("ChromSmith Publication Panel ({fig_kind})"),
                format!("chromsmith_{fig_kind}.svg"),
                run.raw_sha256.clone(),
                vec![run.raw_sha256],
            )
            .map_err(|e| e.to_string())?;
            serde_json::to_value(bundle).map_err(|e| e.to_string())
        }
        other => Err(format!(
            "unsupported handoff target '{other}' (expected pixelogy, sigcurve, or figsmith)"
        )),
    }
}

#[tauri::command]
pub fn chrom_import_pstash(
    state: State<'_, DesktopState>,
    payload_json: String,
) -> Result<Value, String> {
    let imported: PStashConstructImport = state
        .session
        .import_pstash_to_active(&payload_json)
        .map_err(|e| e.to_string())?;
    let snap = build_snapshot(&state.session)?;
    Ok(json!({
        "imported": imported,
        "snapshot": snap,
    }))
}

#[tauri::command]
pub fn chrom_get_osi_manifest() -> Value {
    osi_app_v2_manifest()
}

// ---------- Wave 2: Manual Peak & Baseline Editing ----------

#[tauri::command]
pub fn chrom_analyze_run_integration(
    state: State<'_, DesktopState>,
    run_id: Option<String>,
    channel_id: Option<String>,
    baseline_method: Option<BaselineMethod>,
    auto_tangent_skim: Option<bool>,
) -> Result<RunIntegrationReport, String> {
    state
        .session
        .analyze_run_integration(
            run_id.as_deref(),
            channel_id.as_deref(),
            baseline_method,
            auto_tangent_skim.unwrap_or(true),
        )
        .map_err(|e| e.to_string())
}

#[tauri::command]
pub fn chrom_set_integration_overrides(
    state: State<'_, DesktopState>,
    run_id: String,
    overrides: RunIntegrationOverrides,
) -> Result<DesktopSnapshotDto, String> {
    state
        .session
        .set_integration_overrides(&run_id, overrides)
        .map_err(|e| e.to_string())?;
    build_snapshot(&state.session)
}

#[tauri::command]
pub fn chrom_reset_integration_overrides(
    state: State<'_, DesktopState>,
    run_id: String,
) -> Result<DesktopSnapshotDto, String> {
    state
        .session
        .reset_integration_overrides(&run_id)
        .map_err(|e| e.to_string())?;
    build_snapshot(&state.session)
}

#[tauri::command]
pub fn chrom_split_peak(
    state: State<'_, DesktopState>,
    run_id: String,
    peak_index: usize,
    split_x: f64,
) -> Result<DesktopSnapshotDto, String> {
    state
        .session
        .split_peak(&run_id, peak_index, split_x)
        .map_err(|e| e.to_string())?;
    build_snapshot(&state.session)
}

#[tauri::command]
pub fn chrom_merge_peaks(
    state: State<'_, DesktopState>,
    run_id: String,
    first_index: usize,
    second_index: usize,
) -> Result<DesktopSnapshotDto, String> {
    state
        .session
        .merge_peaks(&run_id, first_index, second_index)
        .map_err(|e| e.to_string())?;
    build_snapshot(&state.session)
}

#[tauri::command]
pub fn chrom_fit_emg_peak(x: Vec<f64>, y: Vec<f64>) -> Result<EmgFit, String> {
    if x.len() > MAX_EMG_FIT_POINTS || y.len() > MAX_EMG_FIT_POINTS {
        return Err(format!(
            "EMG fit slice length exceeds maximum {MAX_EMG_FIT_POINTS}"
        ));
    }
    fit_emg_peak(&x, &y).map_err(|e| e.to_string())
}

// ---------- Wave 2: Sequence Batch Table & Processing Methods ----------

fn build_default_sequence_bundle(session: &ChromSession) -> Result<DefaultSequenceBundleDto, String> {
    let all_runs = session.all_runs().map_err(|e| e.to_string())?;
    let demo = default_analytical_sequence_bundle();
    let is_demo_loaded = !all_runs.is_empty()
        && demo
            .runs
            .iter()
            .all(|dr| all_runs.iter().any(|r| r.id == dr.id && r.raw_sha256 == dr.raw_sha256));
    if is_demo_loaded {
        return Ok(DefaultSequenceBundleDto {
            method: demo.method,
            rows: demo.rows,
        });
    }

    // Build a clean editable scaffold from whatever runs are currently loaded
    let snap = session.snapshot().map_err(|e| e.to_string())?;
    let mut expected_rt = 5.0_f64;
    if let Ok(report) = session.analyze_run_integration(None, None, None, true)
        && let Some(top) = report
            .summary
            .peaks
            .iter()
            .max_by(|a, b| a.area.total_cmp(&b.area))
    {
        expected_rt = top.retention_x;
    }

    let method = ProcessingMethod {
        format_version: chrom_dsp::CHROM_METHOD_FORMAT_VERSION.to_string(),
        name: "Custom Sequence Method".to_string(),
        description: "Editable processing method template for loaded workspace runs.".to_string(),
        baseline_method: BaselineMethod::default(),
        convention: snap.convention,
        auto_tangent_skim: true,
        calibration_weighting: CalibrationWeighting::InvX2,
        targets: vec![TargetCompoundSpec {
            name: "Analyte_1".to_string(),
            expected_rt_min: expected_rt,
            rt_tolerance_min: 0.35,
            is_istd: false,
            istd_name: None,
            concentration_unit: "ng/mL".to_string(),
            channel_id: None,
        }],
        qc_acceptance_pct: 15.0,
        lloq_acceptance_pct: 20.0,
        max_carryover_pct_of_lloq: 20.0,
        min_resolution_rs: Some(1.5),
        max_tailing_5pct: Some(2.0),
        min_plates_n: Some(2000.0),
        posture_notice: POSTURE_NOTICE.to_string(),
    };

    let rows = all_runs
        .into_iter()
        .map(|r| chrom_dsp::SequenceInjectionRow {
            run_id: r.id,
            sample_name: r.title,
            role: if r.sample.is_blank {
                chrom_dsp::InjectionRole::Blank
            } else {
                chrom_dsp::InjectionRole::Unknown
            },
            group_label: None,
            nominal_conc: None,
            nominal_conc_by_compound: std::collections::HashMap::new(),
            dilution_factor: 1.0,
            is_lloq: false,
            enabled: true,
        })
        .collect();

    Ok(DefaultSequenceBundleDto { method, rows })
}

#[tauri::command]
pub fn chrom_get_default_sequence_bundle(
    state: State<'_, DesktopState>,
) -> Result<DefaultSequenceBundleDto, String> {
    build_default_sequence_bundle(&state.session)
}

#[tauri::command]
pub fn chrom_evaluate_sequence_batch(
    state: State<'_, DesktopState>,
    method: ProcessingMethod,
    rows: Vec<SequenceInjectionRow>,
) -> Result<SequenceBatchReport, String> {
    let runs = state.session.all_runs().map_err(|e| e.to_string())?;
    let snap = state.session.snapshot().map_err(|e| e.to_string())?;
    evaluate_sequence_batch(&runs, &method, &rows, &snap.integration_overrides)
        .map_err(|e| e.to_string())
}

#[tauri::command]
pub async fn chrom_save_method_dialog(method: ProcessingMethod) -> Result<Option<String>, String> {
    // Validate and serialize BEFORE opening the Save dialog
    let json = method.to_json().map_err(|e| e.to_string())?;
    let stem = sanitize_filename_stem(&method.name);
    let dialog = rfd::AsyncFileDialog::new()
        .set_title("Save Processing Method (.chrommethod.json)")
        .set_file_name(format!("{stem}.chrommethod.json"))
        .add_filter("ChromSmith Method (.json)", &["json"]);

    let Some(handle) = dialog.save_file().await else {
        return Ok(None);
    };
    let out_path = ensure_extension(handle.path().to_path_buf(), "json");
    tauri::async_runtime::spawn_blocking(move || {
        fs::write(&out_path, json.as_bytes())
            .map_err(|e| format!("failed saving {}: {e}", out_path.display()))?;
        Ok(Some(out_path.to_string_lossy().into_owned()))
    })
    .await
    .map_err(|e| format!("method save worker failed: {e}"))?
}

#[tauri::command]
pub async fn chrom_load_method_dialog() -> Result<Option<ProcessingMethod>, String> {
    #[allow(unused_mut)]
    let mut dialog = rfd::AsyncFileDialog::new().set_title("Load Processing Method (.chrommethod.json)");
    #[cfg(not(target_os = "macos"))]
    {
        dialog = dialog.add_filter("ChromSmith Method (.json)", &["json"]);
    }

    let Some(handle) = dialog.pick_file().await else {
        return Ok(None);
    };
    let path = handle.path().to_path_buf();
    tauri::async_runtime::spawn_blocking(move || {
        let len = fs::metadata(&path)
            .map_err(|e| format!("failed inspecting {}: {e}", path.display()))?
            .len();
        if len > MAX_METHOD_FILE_BYTES {
            return Err(format!(
                "method file {} ({len} bytes) exceeds max limit {MAX_METHOD_FILE_BYTES} bytes",
                path.display()
            ));
        }
        let s = fs::read_to_string(&path)
            .map_err(|e| format!("failed reading {}: {e}", path.display()))?;
        ProcessingMethod::from_json(&s)
            .map(Some)
            .map_err(|e| e.to_string())
    })
    .await
    .map_err(|e| format!("method load worker failed: {e}"))?
}

#[tauri::command]
pub async fn chrom_export_sequence_report_dialog(
    state: State<'_, DesktopState>,
    method: ProcessingMethod,
    rows: Vec<SequenceInjectionRow>,
    format: String,
) -> Result<Option<String>, String> {
    let norm_fmt = format.to_ascii_lowercase();
    if !matches!(norm_fmt.as_str(), "csv" | "json" | "pdf") {
        return Err(format!(
            "unsupported sequence report format '{format}' (expected csv, json, or pdf)"
        ));
    }

    let session = state.session.clone();
    let fmt_for_render = norm_fmt.clone();
    let method_name = method.name.clone();
    // Evaluate & render BEFORE opening Save dialog so errors fail fast cleanly
    let bytes = tauri::async_runtime::spawn_blocking(move || {
        let runs = session.all_runs().map_err(|e| e.to_string())?;
        let snap = session.snapshot().map_err(|e| e.to_string())?;
        let report = evaluate_sequence_batch(&runs, &method, &rows, &snap.integration_overrides)
            .map_err(|e| e.to_string())?;
        match fmt_for_render.as_str() {
            "csv" => Ok(report.to_csv().into_bytes()),
            "json" => serde_json::to_vec_pretty(&report).map_err(|e| e.to_string()),
            "pdf" => render_sequence_batch_pdf(&report).map_err(|e| e.to_string()),
            _ => unreachable!(),
        }
    })
    .await
    .map_err(|e| format!("sequence report render worker failed: {e}"))??;

    let filter_label = match norm_fmt.as_str() {
        "csv" => "CSV Table (.csv)",
        "json" => "JSON Report (.json)",
        _ => "Vector PDF 1.4 (.pdf)",
    };
    let stem = sanitize_filename_stem(&method_name);
    let dialog = rfd::AsyncFileDialog::new()
        .set_title("Export Sequence Batch Report")
        .set_file_name(format!("chromsmith_sequence_{stem}.{norm_fmt}"))
        .add_filter(filter_label, &[norm_fmt.as_str()]);

    let Some(handle) = dialog.save_file().await else {
        return Ok(None);
    };
    let out_path = ensure_extension(handle.path().to_path_buf(), &norm_fmt);
    tauri::async_runtime::spawn_blocking(move || {
        fs::write(&out_path, &bytes)
            .map_err(|e| format!("failed writing {}: {e}", out_path.display()))?;
        Ok(Some(out_path.to_string_lossy().into_owned()))
    })
    .await
    .map_err(|e| format!("sequence report write worker failed: {e}"))?
}

// ---------- Wave 2: MS1/MS2 Inspection, Dynamic EIC & Exact-Mass / Adduct Matching ----------

#[tauri::command]
pub async fn chrom_list_ms_scans(
    state: State<'_, DesktopState>,
    run_id: String,
) -> Result<Vec<MsScanHeader>, String> {
    let session = state.session.clone();
    tauri::async_runtime::spawn_blocking(move || {
        session.list_ms_scans(&run_id).map_err(|e| e.to_string())
    })
    .await
    .map_err(|e| format!("MS scan index worker failed: {e}"))?
}

#[tauri::command]
pub async fn chrom_read_ms_spectrum(
    state: State<'_, DesktopState>,
    run_id: String,
    scan_index: usize,
    max_peaks: Option<usize>,
) -> Result<MsSpectrumView, String> {
    let capped = max_peaks.unwrap_or(8_000).clamp(1, MAX_SPECTRUM_PEAKS_CAP);
    let session = state.session.clone();
    tauri::async_runtime::spawn_blocking(move || {
        session
            .read_ms_spectrum(&run_id, scan_index, capped)
            .map_err(|e| e.to_string())
    })
    .await
    .map_err(|e| format!("MS spectrum read worker failed: {e}"))?
}

#[tauri::command]
pub async fn chrom_extract_eic(
    state: State<'_, DesktopState>,
    run_id: String,
    target_mz: f64,
    ppm_tol: f64,
) -> Result<DesktopSnapshotDto, String> {
    let session = state.session.clone();
    tauri::async_runtime::spawn_blocking(move || {
        session
            .extract_and_add_eic(&run_id, target_mz, ppm_tol)
            .map_err(|e| e.to_string())?;
        build_snapshot(&session)
    })
    .await
    .map_err(|e| format!("EIC extraction worker failed: {e}"))?
}

#[tauri::command]
pub async fn chrom_analyze_formula_adducts(
    state: State<'_, DesktopState>,
    formula: String,
    adduct_name: Option<String>,
    run_id: Option<String>,
    scan_index: Option<usize>,
    tol_ppm: Option<f64>,
) -> Result<FormulaAdductReport, String> {
    let tol = tol_ppm.unwrap_or(10.0);
    if !tol.is_finite() || tol <= 0.0 || tol > 5000.0 {
        return Err(format!("tol_ppm must be finite and in (0, 5000], got {tol}"));
    }
    let session = state.session.clone();
    tauri::async_runtime::spawn_blocking(move || {
        let spec = if let (Some(rid), Some(sidx)) = (run_id.as_deref(), scan_index) {
            Some(
                session
                    .read_ms_spectrum(rid, sidx, MAX_SPECTRUM_PEAKS_CAP)
                    .map_err(|e| e.to_string())?,
            )
        } else {
            None
        };
        analyze_formula_and_match_spectrum(&formula, adduct_name.as_deref(), spec.as_ref(), tol)
            .map_err(|e| e.to_string())
    })
    .await
    .map_err(|e| format!("formula adduct matcher worker failed: {e}"))?
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ensure_extension_preserves_dotted_stems() {
        assert_eq!(
            ensure_extension(PathBuf::from("pCS-48.5kDa"), "chromz"),
            PathBuf::from("pCS-48.5kDa.chromz")
        );
        assert_eq!(
            ensure_extension(PathBuf::from("igg_t0.5"), "pdf"),
            PathBuf::from("igg_t0.5.pdf")
        );
        assert_eq!(
            ensure_extension(PathBuf::from("study.chromz"), "chromz"),
            PathBuf::from("study.chromz")
        );
        assert_eq!(
            ensure_extension(PathBuf::from("study.CHROMZ"), "chromz"),
            PathBuf::from("study.CHROMZ")
        );
    }

    #[test]
    fn utc_now_iso_matches_rfc3339_format() {
        let ts = utc_now_iso();
        assert_eq!(ts.len(), 20, "unexpected timestamp: {ts}");
        assert!(ts.ends_with('Z'));
        assert_eq!(&ts[4..5], "-");
        assert_eq!(&ts[7..8], "-");
        assert_eq!(&ts[10..11], "T");
        assert_eq!(&ts[13..14], ":");
        assert_eq!(&ts[16..17], ":");
    }

    #[test]
    fn analytical_sequence_and_manual_override_commands_roundtrip() {
        let session = ChromSession::new();
        session.load_demo(DemoDatasetId::AnalyticalSequenceBatch).unwrap();
        let bundle = build_default_sequence_bundle(&session).unwrap();
        assert_eq!(bundle.rows.len(), 12);

        let runs = session.all_runs().unwrap();
        let snap = session.snapshot().unwrap();
        let report = evaluate_sequence_batch(
            &runs,
            &bundle.method,
            &bundle.rows,
            &snap.integration_overrides,
        )
        .unwrap();
        assert!(report.overall_passed);

        // Manual override persists into exported run and restores via add_run
        let target_id = bundle.rows[0].run_id.clone();
        let ov = RunIntegrationOverrides {
            channel_id: None,
            baseline_anchors: vec![chrom_model::ManualBaselineAnchor { x: 1.0, y: 0.001 }],
            peaks: vec![],
            baseline_lambda: Some(1e6),
        };
        session.set_integration_overrides(&target_id, ov.clone()).unwrap();
        let exported = session.export_run_with_overrides(&target_id).unwrap();
        assert_eq!(exported.integration_overrides, Some(ov));
        assert!(session.can_undo().unwrap());
    }

    #[test]
    fn render_figure_bytes_rejects_unknown_kind() {
        let session = ChromSession::new();
        let err = render_figure_bytes(&session, "bogus", "pdf", None, None).unwrap_err();
        assert!(err.contains("unsupported figure kind"));
    }
}
