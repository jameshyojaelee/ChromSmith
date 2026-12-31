import test from "node:test";
import assert from "node:assert/strict";

// Node 25 native type-stripping test covering ChromSmith browser preview engine & IPC guards.
import {
  browserDemoEngine,
  DEMO_DESCRIPTORS,
  DEFAULT_WLS_LEVELS,
} from "./browserDemoEngine";
import { openFilePath } from "./client";

test("all 5 built-in dirty wet-lab demos load cleanly", () => {
  assert.equal(DEMO_DESCRIPTORS.length, 5);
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
