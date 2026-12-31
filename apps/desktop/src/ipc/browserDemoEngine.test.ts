import test from "node:test";
import assert from "node:assert/strict";

// Node 25 native type-stripping test covering ChromSmith browser preview engine & IPC guards.
import {
  browserDemoEngine,
  DEMO_DESCRIPTORS,
  DEFAULT_WLS_LEVELS,
} from "./browserDemoEngine";
import { openFilePath } from "./client";

test("all 6 built-in dirty wet-lab demos load cleanly", () => {
  assert.equal(DEMO_DESCRIPTORS.length, 6);
  for (const demo of DEMO_DESCRIPTORS) {
    const snap = browserDemoEngine.loadDemo(demo.slug);
    assert.ok(snap.activeRun, `demo ${demo.slug} should activate a run`);
    assert.ok(snap.runs.length >= 1, `demo ${demo.slug} should populate runs`);
  }
});

test("undo and redo restore interactive delay volume and convention", () => {
  browserDemoEngine.loadDemo("his_sec_protein_purification");
  const base = browserDemoEngine.getSnapshot();
  const baseDelay = base.snapshot.delay_volume_ml;

  const updated = browserDemoEngine.setDelayVolume(1.25);
  assert.equal(updated.snapshot.delay_volume_ml, 1.25);
  assert.equal(updated.canUndo, true);
  assert.equal(updated.canRedo, false);

  const undone = browserDemoEngine.undo();
  assert.equal(undone.snapshot.delay_volume_ml, baseDelay);
  assert.equal(undone.canRedo, true);

  const redone = browserDemoEngine.redo();
  assert.equal(redone.snapshot.delay_volume_ml, 1.25);
});

test("setRunMetadata updates modality, blank, and racemate flags", () => {
  const snap = browserDemoEngine.loadDemo("his_sec_protein_purification");
  const id = snap.activeRun!.id;
  const tagged = browserDemoEngine.setRunMetadata({
    runId: id,
    modality: "biologics_sec",
    isBlank: true,
    isRacemate: false,
    timepointLabel: "T0",
  });
  assert.equal(tagged.activeRun?.modality, "biologics_sec");
  assert.equal(tagged.activeRun?.sample.is_blank, true);
  assert.equal(tagged.activeRun?.sample.is_racemate, false);
  assert.equal(tagged.activeRun?.sample.timepoint_label, "T0");
});

test("Beer-Lambert pool yield hard-refuses unset flow-cell pathlength", () => {
  const snap = browserDemoEngine.loadDemo("his_sec_protein_purification");
  const run = snap.activeRun!;
  browserDemoEngine.setColumnMetadata({
    ...run.column,
    flow_cell_pathlength_mm: null,
  });
  assert.throws(
    () => browserDemoEngine.computePoolYield(),
    /pathlength/i
  );
});

test("WLS 1/x^2 calibration beats OLS dramatically at low LOQ", () => {
  const wls = browserDemoEngine.fitCalibration(DEFAULT_WLS_LEVELS, "inv_x2");
  const ols = browserDemoEngine.fitCalibration(DEFAULT_WLS_LEVELS, "ols");
  assert.ok(wls.lowest_level_abs_relative_error_pct < 5);
  assert.ok(
    ols.lowest_level_abs_relative_error_pct > wls.lowest_level_abs_relative_error_pct * 5,
    `expected OLS LOQ err (${ols.lowest_level_abs_relative_error_pct}) >> WLS (${wls.lowest_level_abs_relative_error_pct})`
  );
  assert.ok(Math.abs(wls.loq / wls.lod - 10 / 3.3) < 1e-12);
});

test("closed vendor binary formats return honest open-converter refusal", async () => {
  for (const ext of [".raw", ".wiff", ".wiff2", ".d", ".lcd", ".qgd", ".ch", ".baf", ".tdf"]) {
    await assert.rejects(
      () => openFilePath(`/tmp/sample${ext}`),
      /mzML/i,
      `expected honest mzML guidance for ${ext}`
    );
  }
});

test("browser archive export emits chromsmith-archive.v1 with SHA-256 payload_sha256", async () => {
  browserDemoEngine.loadDemo("his_sec_protein_purification");
  const json = await browserDemoEngine.exportArchiveJson();
  const parsed = JSON.parse(json);
  assert.equal(parsed.manifest.format_version, "chromsmith-archive.v1");
  assert.match(parsed.manifest.payload_sha256, /^[0-9a-f]{64}$/);
});

test("analyzeSecOverlay honors custom recovery_alert_threshold_pct", () => {
  browserDemoEngine.loadDemo("igg_sec_6run_stress");
  const strict = browserDemoEngine.analyzeSecOverlay({
    hmw_window: [5.5, 7.3],
    monomer_window: [7.3, 9.2],
    lmw_window: [9.2, 11.2],
    excipient_mask_window: [11.2, 14.0],
    recovery_alert_threshold_pct: 99.5,
  });
  const loose = browserDemoEngine.analyzeSecOverlay({
    hmw_window: [5.5, 7.3],
    monomer_window: [7.3, 9.2],
    lmw_window: [9.2, 11.2],
    excipient_mask_window: [11.2, 14.0],
    recovery_alert_threshold_pct: 50.0,
  });
  assert.ok(
    strict.runs.filter((r) => r.insoluble_frit_loss_flag).length >
      loose.runs.filter((r) => r.insoluble_frit_loss_flag).length
  );
});

test("manual peak editing supports boundary overrides, split, merge, anchors, and undo/redo", () => {
  const snap = browserDemoEngine.loadDemo("his_sec_protein_purification");
  const runId = snap.activeRun!.id;
  const autoRep = browserDemoEngine.analyzeRunIntegration(runId);
  assert.ok(autoRep.summary.peaks.length >= 1);
  assert.equal(autoRep.is_manual, false);

  const p0 = autoRep.summary.peaks[0];
  const midX = 0.5 * (p0.start_x + p0.end_x);
  const splitSnap = browserDemoEngine.splitPeak(runId, 0, midX);
  assert.equal(splitSnap.canUndo, true);
  const splitRep = browserDemoEngine.analyzeRunIntegration(runId);
  assert.equal(splitRep.is_manual, true);
  assert.equal(splitRep.summary.peaks.length, autoRep.summary.peaks.length + 1);

  browserDemoEngine.mergePeaks(runId, 0, 1);
  const mergedRep = browserDemoEngine.analyzeRunIntegration(runId);
  assert.equal(mergedRep.summary.peaks.length, autoRep.summary.peaks.length);

  // Undo merge -> back to split count
  browserDemoEngine.undo();
  assert.equal(
    browserDemoEngine.analyzeRunIntegration(runId).summary.peaks.length,
    autoRep.summary.peaks.length + 1
  );

  // Reset returns to automatic
  browserDemoEngine.resetIntegrationOverrides(runId);
  assert.equal(browserDemoEngine.analyzeRunIntegration(runId).is_manual, false);
});

test("12-injection analytical sequence batch evaluates WLS, dilution, QCs, and carryover", () => {
  browserDemoEngine.loadDemo("analytical_sequence_batch");
  const bundle = browserDemoEngine.getDefaultSequenceBundle();
  assert.equal(bundle.rows.length, 12);

  const report = browserDemoEngine.evaluateSequenceBatch(bundle.method, bundle.rows);
  assert.equal(report.rows.length, 12);
  assert.equal(report.calibrations.length, 1);
  const cal = report.calibrations[0];
  assert.ok(cal.calibration);
  assert.ok(cal.calibration.r_squared_weighted > 0.99);
  assert.equal(cal.carryover_passed, true);
  assert.equal(report.overall_passed, true);

  // 5x dilution sample should scale raw concentration by 5
  const dilRow = report.rows.find((r) => r.sample_name === "Unknown_5x_Dil");
  assert.ok(dilRow);
  const m = dilRow.measurements[0];
  assert.ok(m.raw_conc != null && m.dilution_corrected_conc != null);
  assert.ok(Math.abs(m.dilution_corrected_conc / m.raw_conc - 5.0) < 1e-9);
});

test("PDA HRMS demo supports MS1/MS2 inspection, dynamic EIC, and caffeine isotope match", () => {
  const snap = browserDemoEngine.loadDemo("pda_coeluting_saturation");
  const runId = snap.activeRun!.id;
  const scans = browserDemoEngine.listMsScans(runId);
  assert.equal(scans.length, 5);
  assert.ok(scans.some((s) => s.ms_level === 1));
  assert.ok(scans.some((s) => s.ms_level === 2 && Math.abs((s.precursor_mz ?? 0) - 195.0877) < 0.01));

  const spec0 = browserDemoEngine.readMsSpectrum(runId, 0);
  assert.ok(spec0.mz.length > 0);

  const match = browserDemoEngine.analyzeFormulaAdducts(
    "C8H10N4O2",
    "[M+H]+",
    runId,
    0,
    10
  );
  assert.equal(match.normalized_hill, "C8H10N4O2");
  assert.ok(match.hrms_match);
  assert.ok(match.hrms_match.isotope_cosine > 0.99);
  assert.ok(match.hrms_match.total_peaks >= 3);
  assert.ok(Array.isArray(match.hrms_match.peak_matches));
  assert.equal(match.hrms_match.passed, true);

  const withEic = browserDemoEngine.extractAndAddEic(runId, 195.0877, 10);
  const eicCh = withEic.activeRun?.channels.find((c) => c.kind.type === "eic");
  assert.ok(eicCh);
  assert.ok(eicCh.x.length >= 3);
  assert.ok(Math.max(...eicCh.y) > 0);
});
