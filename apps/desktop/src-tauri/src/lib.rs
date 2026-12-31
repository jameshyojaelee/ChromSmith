#![forbid(unsafe_code)]

//! ChromSmith Tauri v2 Desktop Host library wiring `chrom-engine`, `chrom-io` (`osi-ms-core`),
//! `chrom-dsp`, `chrom-render`, OSI v2 handoffs, local loopback companion (`:47871`),
//! native file dialogs, and live-streaming AI Copilot.

pub mod ai_stream;
pub mod commands;
pub mod loopback;

use crate::ai_stream::chrom_ai_chat_stream;
use crate::commands::{
    DesktopState, chrom_analyze_chiral_ee, chrom_analyze_formula_adducts,
    chrom_analyze_pda_homogeneity, chrom_analyze_peaks, chrom_analyze_run_integration,
    chrom_analyze_sec_overlay, chrom_compute_pool_yield, chrom_evaluate_sequence_batch,
    chrom_export_figure_dialog, chrom_export_handoff, chrom_export_sequence_report_dialog,
    chrom_extract_eic, chrom_fit_emg_peak, chrom_fit_wls_calibration,
    chrom_get_default_sequence_bundle, chrom_get_osi_manifest, chrom_get_run, chrom_get_snapshot,
    chrom_import_pstash, chrom_list_demos, chrom_list_ms_scans, chrom_load_demo,
    chrom_load_method_dialog, chrom_merge_peaks, chrom_open_file, chrom_pick_and_open_file,
    chrom_pick_and_open_files, chrom_query_viewport, chrom_read_ms_spectrum, chrom_redo,
    chrom_render_svg, chrom_reset_integration_overrides, chrom_save_archive_dialog,
    chrom_save_method_dialog, chrom_set_active_run, chrom_set_column_metadata,
    chrom_set_convention, chrom_set_delay_volume, chrom_set_integration_overrides,
    chrom_set_pool_fractions, chrom_set_run_metadata, chrom_split_peak, chrom_undo,
};

#[cfg_attr(mobile, tauri::mobile_entry_point)]
pub fn run() {
    let state = DesktopState::default();
    let loopback_session = state.session.clone();

    tauri::Builder::default()
        .manage(state)
        .setup(move |_app| {
            loopback::spawn_loopback_server(loopback_session.clone());
            Ok(())
        })
        .invoke_handler(tauri::generate_handler![
            chrom_list_demos,
            chrom_load_demo,
            chrom_open_file,
            chrom_pick_and_open_file,
            chrom_pick_and_open_files,
            chrom_save_archive_dialog,
            chrom_export_figure_dialog,
            chrom_get_snapshot,
            chrom_get_run,
            chrom_set_active_run,
            chrom_set_run_metadata,
            chrom_undo,
            chrom_redo,
            chrom_query_viewport,
            chrom_set_delay_volume,
            chrom_set_pool_fractions,
            chrom_set_convention,
            chrom_set_column_metadata,
            chrom_analyze_peaks,
            chrom_analyze_run_integration,
            chrom_set_integration_overrides,
            chrom_reset_integration_overrides,
            chrom_split_peak,
            chrom_merge_peaks,
            chrom_fit_emg_peak,
            chrom_get_default_sequence_bundle,
            chrom_evaluate_sequence_batch,
            chrom_save_method_dialog,
            chrom_load_method_dialog,
            chrom_export_sequence_report_dialog,
            chrom_list_ms_scans,
            chrom_read_ms_spectrum,
            chrom_extract_eic,
            chrom_analyze_formula_adducts,
            chrom_compute_pool_yield,
            chrom_analyze_chiral_ee,
            chrom_analyze_sec_overlay,
            chrom_analyze_pda_homogeneity,
            chrom_fit_wls_calibration,
            chrom_render_svg,
            chrom_export_handoff,
            chrom_import_pstash,
            chrom_get_osi_manifest,
            chrom_ai_chat_stream,
        ])
        .run(tauri::generate_context!())
        .expect("error while running ChromSmith desktop application");
}
