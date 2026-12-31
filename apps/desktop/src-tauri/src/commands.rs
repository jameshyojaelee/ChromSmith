use std::fs;
use std::path::PathBuf;

use chrom_dsp::{
    A260A280Result, CalibrationLevel, CalibrationResult, CalibrationWeighting, ChiralEeResult,
    IntegrationSummary, MethodConvention, PdaHomogeneityResult, PoolYieldResult, SecMwEstimate,
    SecOverlayConfig, SecStandardPoint, SecStressOverlayResult, ShiftedFraction, analyze_chiral_ee,
    analyze_pda_homogeneity, analyze_sec_stress_overlay, apply_injection_zero_and_delay,
    compute_a260_a280_ratio, compute_pool_yield, estimate_apparent_sec_mw, fit_calibration_curve,
};
use chrom_engine::{
    ChromSession, DemoDatasetId, DemoDescriptor, PStashConstructImport, SessionSnapshot,
    ViewportSample, demo_his_sec_protein_purification, demo_igg_sec_6run_stress,
    export_figsmith_panel, export_pixelogy_gel_manifest, export_sigcurve_kinetics, list_demos,
    osi_app_v2_manifest,
};
use chrom_io::{
    AndiChromCdf, ClosedVendorBridge, IoLimits, LegacyResCompound, OsiIndexedMzmlAdapter,
    PurificationZipArchive, parse_allotrope_asm, parse_tabular_chromatogram,
};
use chrom_model::{ArchiveLimits, ChromArchive, ChromRun, ColumnMetadata, Modality, POSTURE_NOTICE};
use chrom_render::{
    render_chiral_butterfly, render_chiral_butterfly_pdf, render_purification_figure_1a,
    render_purification_pdf, render_sec_overlay_pdf, render_sec_stress_overlay,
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
    if !matches!(kind, "purification" | "chiral" | "sec") {
        return Err(format!(
            "unsupported figure kind '{kind}' (expected purification, chiral, or sec)"
        ));
    }

    match (kind, format) {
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
pub async fn chrom_save_archive_dialog(
    state: State<'_, DesktopState>,
    format: Option<String>,
) -> Result<Option<String>, String> {
    let active_run = state.session.active_run().map_err(|e| e.to_string())?;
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
}
