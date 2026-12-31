#![forbid(unsafe_code)]

use std::collections::HashMap;

use chrom_dsp::evaluate_sequence_batch;
use chrom_engine::{ChromSession, DemoDatasetId, default_analytical_sequence_bundle};
use chrom_io::analyze_formula_and_match_spectrum;
use chrom_model::{
    ArchiveLimits, ChromArchive, ManualBaselineAnchor, ManualPeakMode, ManualPeakSpec,
    POSTURE_NOTICE, RunIntegrationOverrides,
};
use chrom_render::{
    assert_svg_firewall_clean, render_analytical_peaks_pdf, render_analytical_peaks_svg,
    render_sequence_batch_pdf,
};

#[test]
fn session_manual_edits_undo_redo_and_chrom_archive_roundtrip() {
    let sess = ChromSession::new();
    let ids = sess.load_demo(DemoDatasetId::ChiralRiderButterfly).unwrap();
    let sample_id = ids[1].clone();
    sess.set_active_run(&sample_id).unwrap();

    let auto_report = sess
        .analyze_run_integration(Some(&sample_id), None, None, true)
        .unwrap();
    assert!(!auto_report.is_manual);
    assert_eq!(auto_report.summary.peaks.len(), 2);

    // Split peak 0 -> now 3 manual peaks, and undo restores automatic 2-peak state!
    let split_x = 0.5 * (auto_report.summary.peaks[0].start_x + auto_report.summary.peaks[0].end_x);
    let ov_after_split = sess.split_peak(&sample_id, 0, split_x).unwrap();
    assert_eq!(ov_after_split.peaks.len(), 3);
    let after_split = sess
        .analyze_run_integration(Some(&sample_id), None, None, true)
        .unwrap();
    assert!(after_split.is_manual);
    assert_eq!(after_split.summary.peaks.len(), 3);

    // Merge peaks 0 and 1 back into 2 manual peaks
    let ov_after_merge = sess.merge_peaks(&sample_id, 0, 1).unwrap();
    assert_eq!(ov_after_merge.peaks.len(), 2);

    // Undo merge -> back to 3 peaks; redo -> back to 2 peaks
    assert!(sess.undo().unwrap());
    let undone = sess
        .analyze_run_integration(Some(&sample_id), None, None, true)
        .unwrap();
    assert_eq!(undone.summary.peaks.len(), 3);
    assert!(sess.redo().unwrap());
    let redone = sess
        .analyze_run_integration(Some(&sample_id), None, None, true)
        .unwrap();
    assert_eq!(redone.summary.peaks.len(), 2);

    // Persist overrides into .chrom & .chromz and reload into a brand-new session
    let custom_ov = RunIntegrationOverrides {
        channel_id: Some("uv254".into()),
        baseline_anchors: vec![
            ManualBaselineAnchor { x: 7.0, y: 0.005 },
            ManualBaselineAnchor { x: 11.0, y: 0.006 },
        ],
        peaks: vec![ManualPeakSpec {
            id: "manual_1".into(),
            label: Some("Enantiomer_A".into()),
            start_x: 7.5,
            end_x: 9.15,
            start_y: None,
            end_y: None,
            mode: ManualPeakMode::BaselineResolved,
        }],
        baseline_lambda: Some(5e4),
    };
    sess.set_integration_overrides(&sample_id, custom_ov.clone())
        .unwrap();
    let exported = sess.export_run_with_overrides(&sample_id).unwrap();
    assert_eq!(exported.integration_overrides.as_ref(), Some(&custom_ov));

    let archive = ChromArchive::new(exported, "2026-12-31T00:00:00Z").unwrap();
    let chromz = archive.to_chromz_bytes().unwrap();
    let reloaded = ChromArchive::from_chromz_bytes(&chromz, &ArchiveLimits::default()).unwrap();

    let sess2 = ChromSession::new();
    sess2.add_run(reloaded.run).unwrap();
    let rep2 = sess2
        .analyze_run_integration(Some(&sample_id), None, None, true)
        .unwrap();
    assert!(rep2.is_manual);
    assert_eq!(rep2.summary.peaks.len(), 1);
    assert_eq!(rep2.summary.peaks[0].label.as_deref(), Some("Enantiomer_A"));
    assert_eq!(rep2.baseline_lambda, Some(5e4));

    // Reset overrides is also undoable
    sess2.reset_integration_overrides(&sample_id).unwrap();
    assert!(
        !sess2
            .analyze_run_integration(Some(&sample_id), None, None, true)
            .unwrap()
            .is_manual
    );
    assert!(sess2.undo().unwrap());
    assert!(
        sess2
            .analyze_run_integration(Some(&sample_id), None, None, true)
            .unwrap()
            .is_manual
    );
}

#[test]
fn v010_chrom_archive_backward_compatibility_preserves_sha256() {
    // A run with `integration_overrides: None` must serialize WITHOUT the field so v0.1.0
    // SHA-256 verification remains 100% identical!
    let sess = ChromSession::new();
    let ids = sess.load_demo(DemoDatasetId::HisSecProteinPurification).unwrap();
    let run = sess.get_run(&ids[0]).unwrap();
    assert!(run.integration_overrides.is_none());
    let run_json = serde_json::to_string(&run).unwrap();
    assert!(
        !run_json.contains("integration_overrides"),
        "None integration_overrides must be omitted from JSON for v0.1.0 SHA-256 compatibility"
    );
    let archive = ChromArchive::new(run, "2026-12-30T00:00:00Z").unwrap();
    let chrom_str = archive.to_chrom_json().unwrap();
    let parsed = ChromArchive::from_chrom_json(&chrom_str).unwrap();
    assert!(parsed.run.integration_overrides.is_none());
}

#[test]
fn demo_pda_hrms_spectra_dynamic_eic_and_caffeine_match() {
    let sess = ChromSession::new();
    let ids = sess.load_demo(DemoDatasetId::PdaCoelutingSaturation).unwrap();
    let run_id = &ids[0];

    let scans = sess.list_ms_scans(run_id).unwrap();
    assert_eq!(scans.len(), 5);
    assert!(scans.iter().any(|s| s.ms_level == 1));
    assert!(scans.iter().any(|s| s.ms_level == 2 && s.collision_energy_ev.is_some()));

    let ms1 = sess.read_ms_spectrum(run_id, 0, 8000).unwrap();
    let caff = analyze_formula_and_match_spectrum("C8H10N4O2", Some("[M+H]+"), Some(&ms1), 5.0)
        .unwrap();
    let hrms = caff.hrms_match.unwrap();
    assert!(hrms.passed, "Caffeine HRMS match must pass: {:?}", hrms);
    assert!(hrms.isotope_cosine > 0.999);
    assert!(hrms.monoisotopic_error_ppm.unwrap().abs() < 1.0);

    // Dynamic EIC extraction adds channel + MinMaxPyramid viewport query works
    let eic = sess.extract_and_add_eic(run_id, 195.0877, 10.0).unwrap();
    assert_eq!(eic.x.len(), 3);
    assert!(eic.y[0] > 1_000_000.0);
    let samples = sess
        .query_channel_viewport(run_id, &eic.id, 0.0, 12.0, 200)
        .unwrap();
    assert!(!samples.is_empty());
}

#[test]
fn demo_analytical_sequence_batch_and_vector_renderers() {
    let bundle = default_analytical_sequence_bundle();
    assert_eq!(bundle.runs.len(), 12);
    assert_eq!(bundle.rows.len(), 12);

    let report =
        evaluate_sequence_batch(&bundle.runs, &bundle.method, &bundle.rows, &HashMap::new())
            .unwrap();
    assert!(
        report.overall_passed,
        "12-injection demo sequence must pass all QC/LLOQ/carryover criteria: {:?}",
        report.warnings
    );
    let unk = report
        .group_summaries
        .iter()
        .find(|g| g.group_label == "Unknown_A")
        .unwrap();
    assert_eq!(unk.n, 3);
    assert!(unk.rsd_pct.unwrap() < 5.0);

    // Analytical peaks SVG (firewall clean) & PDF (valid PDF 1.4)
    let sess = ChromSession::new();
    let ids = sess.load_demo(DemoDatasetId::AnalyticalSequenceBatch).unwrap();
    assert_eq!(ids.len(), 12);
    let cal4_id = "seq-05-cal-4";
    let cal4_run = sess.get_run(cal4_id).unwrap();
    let int_rep = sess
        .analyze_run_integration(Some(cal4_id), None, None, true)
        .unwrap();
    let svg = render_analytical_peaks_svg(
        &cal4_run,
        &int_rep.x,
        &int_rep.y_raw,
        &int_rep.baseline,
        &int_rep.summary,
    )
    .unwrap();
    assert_svg_firewall_clean(&svg).expect("analytical peaks SVG must pass firewall");
    assert!(svg.contains(&POSTURE_NOTICE.replace('&', "&amp;")));

    let peaks_pdf = render_analytical_peaks_pdf(
        &cal4_run,
        &int_rep.x,
        &int_rep.y_raw,
        &int_rep.baseline,
        &int_rep.summary,
    )
    .unwrap();
    assert!(peaks_pdf.starts_with(b"%PDF-1.4\n"));
    assert!(peaks_pdf.ends_with(b"%%EOF\n"));

    let seq_pdf = render_sequence_batch_pdf(&report).unwrap();
    assert!(seq_pdf.starts_with(b"%PDF-1.4\n"));
    assert!(seq_pdf.ends_with(b"%%EOF\n"));
    let seq_pdf_str = String::from_utf8_lossy(&seq_pdf);
    assert!(seq_pdf_str.contains("Research & Process-Development Use Only"));
    assert!(seq_pdf_str.contains("BATCH: PASS"));
}
