import { invoke } from "@tauri-apps/api/core";
import { listen, type UnlistenFn } from "@tauri-apps/api/event";
import type {
  AiStreamPayload,
  BaselineMethod,
  CalibrationLevel,
  CalibrationResult,
  CalibrationWeighting,
  ChiralEeResult,
  ChromRun,
  ColumnMetadata,
  DefaultSequenceBundleDto,
  DemoDescriptor,
  DesktopSnapshotDto,
  EmgFit,
  FormulaAdductReport,
  MethodConvention,
  Modality,
  MsScanHeader,
  MsSpectrumView,
  PdaHomogeneityResult,
  PoolYieldReportDto,
  ProcessingMethod,
  RunIntegrationOverrides,
  RunIntegrationReport,
  SecOverlayConfig,
  SecStandardPoint,
  SecStressOverlayResult,
  SequenceBatchReport,
  SequenceInjectionRow,
  ViewportSample,
} from "@chromsmith/ui";
import {
  browserDemoEngine,
  DEMO_DESCRIPTORS,
} from "./browserDemoEngine";
import { sequenceReportToCsv } from "./browserV02Helpers";

export function isTauriRuntime(): boolean {
  return (
    typeof window !== "undefined" &&
    "__TAURI_INTERNALS__" in (window as unknown as Record<string, unknown>)
  );
}

const CLOSED_VENDOR_EXTS = [
  ".raw",
  ".wiff",
  ".wiff2",
  ".d",
  ".lcd",
  ".qgd",
  ".ch",
  ".baf",
  ".tdf",
];

export async function listDemos(): Promise<DemoDescriptor[]> {
  if (isTauriRuntime()) {
    return invoke<DemoDescriptor[]>("chrom_list_demos");
  }
  return DEMO_DESCRIPTORS;
}

export async function loadDemo(demoSlug: string): Promise<DesktopSnapshotDto> {
  if (isTauriRuntime()) {
    return invoke<DesktopSnapshotDto>("chrom_load_demo", { demoSlug });
  }
  return browserDemoEngine.loadDemo(demoSlug);
}

export async function openFilePath(
  path: string,
  eicTargets?: [number, number][]
): Promise<DesktopSnapshotDto> {
  const lower = path.toLowerCase();
  for (const ext of CLOSED_VENDOR_EXTS) {
    if (lower.endsWith(ext)) {
      throw new Error(
        `Closed vendor binary format (${ext}) is not natively decoded (zero proprietary DLLs). Convert externally using an open-source converter (e.g., msconvert to 64-bit zlib .mzML) and import the resulting .mzML file.`
      );
    }
  }
  if (isTauriRuntime()) {
    return invoke<DesktopSnapshotDto>("chrom_open_file", {
      path,
      eicTargets: eicTargets ?? null,
    });
  }
  throw new Error(
    `Browser preview mode cannot read local filesystem path "${path}". Launch the ChromSmith Tauri desktop app to stream .mzML, .zip, .res, .cdf, .csv, or .json files directly from disk.`
  );
}

export async function getSnapshot(): Promise<DesktopSnapshotDto> {
  if (isTauriRuntime()) {
    return invoke<DesktopSnapshotDto>("chrom_get_snapshot");
  }
  return browserDemoEngine.getSnapshot();
}

export async function getRun(runId: string): Promise<ChromRun | null> {
  if (isTauriRuntime()) {
    return invoke<ChromRun>("chrom_get_run", { runId });
  }
  return browserDemoEngine.getRun(runId);
}

export async function setActiveRun(runId: string): Promise<DesktopSnapshotDto> {
  if (isTauriRuntime()) {
    return invoke<DesktopSnapshotDto>("chrom_set_active_run", { runId });
  }
  return browserDemoEngine.setActiveRun(runId);
}

export async function undo(): Promise<DesktopSnapshotDto> {
  if (isTauriRuntime()) {
    return invoke<DesktopSnapshotDto>("chrom_undo");
  }
  return browserDemoEngine.undo();
}

export async function redo(): Promise<DesktopSnapshotDto> {
  if (isTauriRuntime()) {
    return invoke<DesktopSnapshotDto>("chrom_redo");
  }
  return browserDemoEngine.redo();
}

export async function setRunMetadata(params: {
  runId?: string;
  modality?: Modality;
  isBlank?: boolean;
  isRacemate?: boolean;
  timepointLabel?: string | null;
}): Promise<DesktopSnapshotDto> {
  if (isTauriRuntime()) {
    return invoke<DesktopSnapshotDto>("chrom_set_run_metadata", {
      runId: params.runId ?? null,
      modality: params.modality ?? null,
      isBlank: params.isBlank ?? null,
      isRacemate: params.isRacemate ?? null,
      timepointLabel: params.timepointLabel ?? null,
      clearTimepointLabel: params.timepointLabel === null,
    });
  }
  return browserDemoEngine.setRunMetadata(params);
}

function triggerBrowserDownload(content: string, fileName: string, mimeType: string): void {
  const blob = new Blob([content], { type: mimeType });
  const url = URL.createObjectURL(blob);
  const a = document.createElement("a");
  a.href = url;
  a.download = fileName;
  a.click();
  URL.revokeObjectURL(url);
}

export async function pickAndOpenFile(): Promise<DesktopSnapshotDto | null> {
  if (isTauriRuntime()) {
    return invoke<DesktopSnapshotDto | null>("chrom_pick_and_open_file");
  }
  throw new Error(
    "Native file dialog requires the ChromSmith Desktop app. Use the built-in demos in browser preview mode."
  );
}

export async function pickAndOpenFiles(): Promise<DesktopSnapshotDto | null> {
  if (isTauriRuntime()) {
    return invoke<DesktopSnapshotDto | null>("chrom_pick_and_open_files");
  }
  throw new Error(
    "Native multi-file open dialog requires the ChromSmith Desktop app. Load the 12-Injection Sequence Batch demo in browser preview mode."
  );
}

export async function saveArchiveDialog(
  format: "chromz" | "chrom" = "chromz"
): Promise<string | null> {
  if (isTauriRuntime()) {
    return invoke<string | null>("chrom_save_archive_dialog", { format });
  }
  const json = await browserDemoEngine.exportArchiveJson();
  const snap = browserDemoEngine.getSnapshot();
  const fname = `${snap.activeRun?.id ?? "chromsmith_run"}.chrom`;
  triggerBrowserDownload(json, fname, "application/json");
  return fname;
}

export async function exportFigureDialog(
  kind: "purification" | "chiral" | "sec" | "analytical",
  format: "pdf" | "svg",
  options?: { autoTangentSkim?: boolean; secConfig?: SecOverlayConfig }
): Promise<string | null> {
  if (isTauriRuntime()) {
    return invoke<string | null>("chrom_export_figure_dialog", {
      kind,
      format,
      autoTangentSkim: options?.autoTangentSkim ?? null,
      secConfig: options?.secConfig ?? null,
    });
  }
  if (format === "svg") {
    const svg = browserDemoEngine.renderSvg(kind);
    const fname = `chromsmith_${kind}_figure.svg`;
    triggerBrowserDownload(svg, fname, "image/svg+xml");
    return fname;
  }
  throw new Error(
    "Vector PDF 1.4 export is generated natively by the pure-Rust engine in the ChromSmith Desktop app (or via `chromsmith export-svg --pdf`). Use SVG export in browser preview mode."
  );
}

export async function queryViewport(
  runId: string,
  channelId: string,
  xStart: number,
  xEnd: number,
  targetPixels: number
): Promise<ViewportSample[]> {
  if (isTauriRuntime()) {
    return invoke<ViewportSample[]>("chrom_query_viewport", {
      runId,
      channelId,
      xStart,
      xEnd,
      targetPixels,
    });
  }
  const run = browserDemoEngine.getRun(runId);
  const ch = run?.channels.find((c) => c.id === channelId);
  if (!ch) return [];
  const out: ViewportSample[] = [];
  for (let i = 0; i < ch.x.length; i++) {
    if (ch.x[i] >= xStart && ch.x[i] <= xEnd) {
      out.push({ x: ch.x[i], y: ch.y[i] });
    }
  }
  return out;
}

export async function setDelayVolume(delayMl: number): Promise<DesktopSnapshotDto> {
  if (isTauriRuntime()) {
    return invoke<DesktopSnapshotDto>("chrom_set_delay_volume", { delayMl });
  }
  return browserDemoEngine.setDelayVolume(delayMl);
}

export async function setPoolFractions(
  fractionIds: string[]
): Promise<DesktopSnapshotDto> {
  if (isTauriRuntime()) {
    return invoke<DesktopSnapshotDto>("chrom_set_pool_fractions", {
      fractionIds,
    });
  }
  return browserDemoEngine.setPoolFractions(fractionIds);
}

export async function setConvention(
  convention: MethodConvention
): Promise<DesktopSnapshotDto> {
  if (isTauriRuntime()) {
    return invoke<DesktopSnapshotDto>("chrom_set_convention", { convention });
  }
  return browserDemoEngine.setConvention(convention);
}

export async function setColumnMetadata(
  column: ColumnMetadata,
  runId?: string
): Promise<DesktopSnapshotDto> {
  if (isTauriRuntime()) {
    return invoke<DesktopSnapshotDto>("chrom_set_column_metadata", {
      runId: runId ?? null,
      column,
    });
  }
  return browserDemoEngine.setColumnMetadata(column);
}

export async function computePoolYield(options?: {
  overrideFractionIds?: string[];
  overrideDelayMl?: number;
  secStandards?: SecStandardPoint[];
}): Promise<PoolYieldReportDto> {
  if (isTauriRuntime()) {
    return invoke<PoolYieldReportDto>("chrom_compute_pool_yield", {
      overrideFractionIds: options?.overrideFractionIds ?? null,
      overrideDelayMl: options?.overrideDelayMl ?? null,
      secStandards: options?.secStandards ?? null,
    });
  }
  return browserDemoEngine.computePoolYield(options?.secStandards);
}

export async function analyzeChiralEe(
  autoTangentSkim: boolean,
  convention?: MethodConvention
): Promise<ChiralEeResult> {
  if (isTauriRuntime()) {
    return invoke<ChiralEeResult>("chrom_analyze_chiral_ee", {
      request: {
        autoTangentSkim,
        convention: convention ?? null,
      },
    });
  }
  return browserDemoEngine.analyzeChiralEe(autoTangentSkim, convention);
}

export async function analyzeSecOverlay(
  secConfig?: SecOverlayConfig
): Promise<SecStressOverlayResult> {
  if (isTauriRuntime()) {
    return invoke<SecStressOverlayResult>("chrom_analyze_sec_overlay", {
      config: secConfig ?? null,
    });
  }
  return browserDemoEngine.analyzeSecOverlay(secConfig);
}

export async function analyzePdaHomogeneity(
  windowStartMin: number,
  windowEndMin: number
): Promise<PdaHomogeneityResult> {
  if (isTauriRuntime()) {
    return invoke<PdaHomogeneityResult>("chrom_analyze_pda_homogeneity", {
      request: { windowStartMin, windowEndMin },
    });
  }
  return browserDemoEngine.analyzePdaHomogeneity(windowStartMin, windowEndMin);
}

export async function fitWlsCalibration(
  levels: CalibrationLevel[],
  weighting: CalibrationWeighting
): Promise<CalibrationResult> {
  if (isTauriRuntime()) {
    return invoke<CalibrationResult>("chrom_fit_wls_calibration", {
      request: { levels, weighting },
    });
  }
  return browserDemoEngine.fitCalibration(levels, weighting);
}

export async function renderSvg(
  kind: string,
  options?: { autoTangentSkim?: boolean; secConfig?: SecOverlayConfig }
): Promise<string> {
  if (isTauriRuntime()) {
    return invoke<string>("chrom_render_svg", {
      request: {
        kind,
        autoTangentSkim: options?.autoTangentSkim ?? null,
        secConfig: options?.secConfig ?? null,
      },
    });
  }
  return browserDemoEngine.renderSvg(kind);
}

export async function exportHandoff(
  target: "pixelogy" | "sigcurve" | "figsmith",
  options?: {
    loadVolumeUl?: number;
    figureKind?: string;
    secConfig?: SecOverlayConfig;
  }
): Promise<Record<string, unknown>> {
  if (isTauriRuntime()) {
    return invoke<Record<string, unknown>>("chrom_export_handoff", {
      request: {
        target,
        loadVolumeUl: options?.loadVolumeUl ?? null,
        figureKind: options?.figureKind ?? null,
        secConfig: options?.secConfig ?? null,
      },
    });
  }
  return browserDemoEngine.exportHandoff(
    target,
    options?.loadVolumeUl,
    options?.figureKind
  );
}

export async function importPstash(
  payloadJson: string
): Promise<{ imported: unknown; snapshot: DesktopSnapshotDto }> {
  if (isTauriRuntime()) {
    return invoke<{ imported: unknown; snapshot: DesktopSnapshotDto }>(
      "chrom_import_pstash",
      { payloadJson }
    );
  }
  return browserDemoEngine.importPstash(payloadJson);
}

// ---------- Wave 2: Manual Peak & Baseline Editing ----------

export async function analyzeRunIntegration(options?: {
  runId?: string;
  channelId?: string;
  baselineMethod?: BaselineMethod;
  autoTangentSkim?: boolean;
}): Promise<RunIntegrationReport> {
  if (isTauriRuntime()) {
    return invoke<RunIntegrationReport>("chrom_analyze_run_integration", {
      runId: options?.runId ?? null,
      channelId: options?.channelId ?? null,
      baselineMethod: options?.baselineMethod ?? null,
      autoTangentSkim: options?.autoTangentSkim ?? true,
    });
  }
  return browserDemoEngine.analyzeRunIntegration(
    options?.runId,
    options?.channelId,
    options?.baselineMethod
  );
}

export async function setIntegrationOverrides(
  runId: string,
  overrides: RunIntegrationOverrides
): Promise<DesktopSnapshotDto> {
  if (isTauriRuntime()) {
    return invoke<DesktopSnapshotDto>("chrom_set_integration_overrides", {
      runId,
      overrides,
    });
  }
  return browserDemoEngine.setIntegrationOverrides(runId, overrides);
}

export async function resetIntegrationOverrides(
  runId: string
): Promise<DesktopSnapshotDto> {
  if (isTauriRuntime()) {
    return invoke<DesktopSnapshotDto>("chrom_reset_integration_overrides", {
      runId,
    });
  }
  return browserDemoEngine.resetIntegrationOverrides(runId);
}

export async function splitPeak(
  runId: string,
  peakIndex: number,
  splitX: number
): Promise<DesktopSnapshotDto> {
  if (isTauriRuntime()) {
    return invoke<DesktopSnapshotDto>("chrom_split_peak", {
      runId,
      peakIndex,
      splitX,
    });
  }
  return browserDemoEngine.splitPeak(runId, peakIndex, splitX);
}

export async function mergePeaks(
  runId: string,
  firstIndex: number,
  secondIndex: number
): Promise<DesktopSnapshotDto> {
  if (isTauriRuntime()) {
    return invoke<DesktopSnapshotDto>("chrom_merge_peaks", {
      runId,
      firstIndex,
      secondIndex,
    });
  }
  return browserDemoEngine.mergePeaks(runId, firstIndex, secondIndex);
}

export async function fitEmgPeak(x: number[], y: number[]): Promise<EmgFit> {
  if (isTauriRuntime()) {
    return invoke<EmgFit>("chrom_fit_emg_peak", { x, y });
  }
  return browserDemoEngine.fitEmgPeak(x, y);
}

// ---------- Wave 2: Sequence Batch Table & Processing Methods ----------

export async function getDefaultSequenceBundle(): Promise<DefaultSequenceBundleDto> {
  if (isTauriRuntime()) {
    return invoke<DefaultSequenceBundleDto>("chrom_get_default_sequence_bundle");
  }
  return browserDemoEngine.getDefaultSequenceBundle();
}

export async function evaluateSequenceBatch(
  method: ProcessingMethod,
  rows: SequenceInjectionRow[]
): Promise<SequenceBatchReport> {
  if (isTauriRuntime()) {
    return invoke<SequenceBatchReport>("chrom_evaluate_sequence_batch", {
      method,
      rows,
    });
  }
  return browserDemoEngine.evaluateSequenceBatch(method, rows);
}

export async function saveMethodDialog(
  method: ProcessingMethod
): Promise<string | null> {
  if (isTauriRuntime()) {
    return invoke<string | null>("chrom_save_method_dialog", { method });
  }
  const fname = `${method.name.replace(/[^a-zA-Z0-9_-]+/g, "_")}.chrommethod.json`;
  triggerBrowserDownload(JSON.stringify(method, null, 2), fname, "application/json");
  return fname;
}

export async function loadMethodDialog(): Promise<ProcessingMethod | null> {
  if (isTauriRuntime()) {
    return invoke<ProcessingMethod | null>("chrom_load_method_dialog");
  }
  throw new Error("Loading .chrommethod.json from disk requires the ChromSmith Desktop app.");
}

export async function exportSequenceReportDialog(
  method: ProcessingMethod,
  rows: SequenceInjectionRow[],
  format: "csv" | "json" | "pdf"
): Promise<string | null> {
  if (isTauriRuntime()) {
    return invoke<string | null>("chrom_export_sequence_report_dialog", {
      method,
      rows,
      format,
    });
  }
  const report = browserDemoEngine.evaluateSequenceBatch(method, rows);
  if (format === "csv") {
    const fname = `chromsmith_sequence_${method.name}.csv`;
    triggerBrowserDownload(sequenceReportToCsv(report), fname, "text/csv");
    return fname;
  }
  if (format === "json") {
    const fname = `chromsmith_sequence_${method.name}.json`;
    triggerBrowserDownload(JSON.stringify(report, null, 2), fname, "application/json");
    return fname;
  }
  throw new Error("Vector PDF 1.4 sequence reports are generated natively in the ChromSmith Desktop app.");
}

export function downloadTextFile(content: string, fileName: string, mimeType: string): void {
  triggerBrowserDownload(content, fileName, mimeType);
}

// ---------- Wave 2: MS1/MS2 Inspection, Dynamic EIC & Formula/Adduct Matcher ----------

export async function listMsScans(runId: string): Promise<MsScanHeader[]> {
  if (isTauriRuntime()) {
    return invoke<MsScanHeader[]>("chrom_list_ms_scans", { runId });
  }
  return browserDemoEngine.listMsScans(runId);
}

export async function readMsSpectrum(
  runId: string,
  scanIndex: number,
  maxPeaks = 8000
): Promise<MsSpectrumView> {
  if (isTauriRuntime()) {
    return invoke<MsSpectrumView>("chrom_read_ms_spectrum", {
      runId,
      scanIndex,
      maxPeaks,
    });
  }
  return browserDemoEngine.readMsSpectrum(runId, scanIndex);
}

export async function extractEic(
  runId: string,
  targetMz: number,
  ppmTol: number
): Promise<DesktopSnapshotDto> {
  if (isTauriRuntime()) {
    return invoke<DesktopSnapshotDto>("chrom_extract_eic", {
      runId,
      targetMz,
      ppmTol,
    });
  }
  return browserDemoEngine.extractAndAddEic(runId, targetMz, ppmTol);
}

export async function analyzeFormulaAdducts(params: {
  formula: string;
  adductName?: string;
  runId?: string;
  scanIndex?: number;
  tolPpm?: number;
}): Promise<FormulaAdductReport> {
  if (isTauriRuntime()) {
    return invoke<FormulaAdductReport>("chrom_analyze_formula_adducts", {
      formula: params.formula,
      adductName: params.adductName ?? null,
      runId: params.runId ?? null,
      scanIndex: params.scanIndex ?? null,
      tolPpm: params.tolPpm ?? 10,
    });
  }
  return browserDemoEngine.analyzeFormulaAdducts(
    params.formula,
    params.adductName,
    params.runId,
    params.scanIndex,
    params.tolPpm
  );
}

export async function streamAiChat(
  params: {
    requestId: string;
    provider: "claude_cli" | "ollama";
    prompt: string;
    systemContext?: string;
    model?: string;
    strictOffline: boolean;
  },
  onEvent: (ev: AiStreamPayload) => void
): Promise<void> {
  if (params.strictOffline) {
    const message =
      "StrictOffline air-gap lock is active: AI Copilot streaming is disabled to guarantee zero data egress.";
    onEvent({ kind: "error", request_id: params.requestId, message });
    return;
  }

  if (isTauriRuntime()) {
    let unlisten: UnlistenFn | null = null;
    try {
      unlisten = await listen<AiStreamPayload>("chromsmith://ai-stream", (e) => {
        if (e.payload.request_id === params.requestId) {
          onEvent(e.payload);
        }
      });
      await invoke<string>("chrom_ai_chat_stream", {
        request: {
          requestId: params.requestId,
          provider: params.provider,
          prompt: params.prompt,
          systemContext: params.systemContext ?? null,
          model: params.model ?? null,
          strictOffline: params.strictOffline,
        },
      });
    } catch (err) {
      onEvent({
        kind: "error",
        request_id: params.requestId,
        message: err instanceof Error ? err.message : String(err),
      });
    } finally {
      unlisten?.();
    }
    return;
  }

  // Browser preview streaming simulation showing live OSI streaming UX
  onEvent({
    kind: "status",
    request_id: params.requestId,
    phase: "Thinking…",
  });
  await new Promise((r) => setTimeout(r, 320));
  onEvent({
    kind: "status",
    request_id: params.requestId,
    phase: "Responding…",
  });

  const reply = [
    "[Browser Preview Copilot — Desktop Tauri builds stream live via Claude Code CLI or local Ollama]",
    "",
    `Context Summary: ${params.systemContext ?? "Active ChromSmith studio run."}`,
    "",
    "Key Physical Checks:",
    "1. Verify flow-cell pathlength (2 / 5 / 10 mm) and column volume (CV mL) explicitly before interpreting Beer-Lambert mass yields.",
    "2. Inspect baseline-subtracted A260/A280 alongside buffer UV interferents (DTT, imidazole, nucleotides).",
    "3. For minor chiral riders on tailing peaks, prefer Exponential Tangent Skim over Perpendicular Drop and require a paired racemate (|ee| <= 2%, Rs >= 1.5).",
    "4. Always check Total Area Recovery (% vs. T0) in biologics SEC to rule out insoluble column-frit precipitation.",
  ].join("\n");

  let full = "";
  const chunks = reply.match(/.{1,18}/gs) ?? [reply];
  for (const chunk of chunks) {
    full += chunk;
    onEvent({ kind: "delta", request_id: params.requestId, text: chunk });
    await new Promise((r) => setTimeout(r, 22));
  }
  onEvent({ kind: "done", request_id: params.requestId, full_text: full });
}
