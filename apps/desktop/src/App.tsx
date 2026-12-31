import React, { useCallback, useEffect, useMemo, useRef, useState } from "react";
import {
  POSTURE_NOTICE,
  type DemoDescriptor,
  type DesktopSnapshotDto,
} from "@chromsmith/ui";
import {
  exportFigureDialog,
  getSnapshot,
  isTauriRuntime,
  listDemos,
  loadDemo,
  openFilePath,
  pickAndOpenFiles,
  redo,
  saveArchiveDialog,
  setActiveRun,
  setRunMetadata,
  undo,
} from "./ipc/client";
import type { Modality, SecOverlayConfig } from "@chromsmith/ui";
import { PurificationView } from "./components/PurificationView";
import { ChiralHplcView } from "./components/ChiralHplcView";
import { SequenceBatchView } from "./components/SequenceBatchView";
import { SecBatchView } from "./components/SecBatchView";
import { PdaLcMsView } from "./components/PdaLcMsView";
import { AiCopilotDrawer } from "./components/AiCopilotDrawer";
import { HandoffModal } from "./components/HandoffModal";

type StudioTab = "purification" | "chiral" | "sequence" | "sec" | "pda";

export const App: React.FC = () => {
  const [tab, setTab] = useState<StudioTab>("purification");
  const [demos, setDemos] = useState<DemoDescriptor[]>([]);
  const [snapshot, setSnapshot] = useState<DesktopSnapshotDto | null>(null);
  const [darkMode, setDarkMode] = useState(false);
  const [strictOffline, setStrictOffline] = useState(true);
  const [aiOpen, setAiOpen] = useState(true);
  const [autoTangentSkim, setAutoTangentSkim] = useState(true);
  const [secConfig, setSecConfig] = useState<SecOverlayConfig>({
    hmw_window: [5.5, 7.3],
    monomer_window: [7.3, 9.2],
    lmw_window: [9.2, 11.2],
    excipient_mask_window: [11.2, 14.0],
    recovery_alert_threshold_pct: 90.0,
  });
  const [leftWidth, setLeftWidth] = useState(258);
  const [rightWidth, setRightWidth] = useState(318);
  const [fileAlert, setFileAlert] = useState<string | null>(null);
  const [statusNotice, setStatusNotice] = useState<string | null>(null);
  const [handoffModal, setHandoffModal] = useState<{
    title: string;
    data: Record<string, unknown>;
    svg?: string;
  } | null>(null);

  const draggingSideRef = useRef<"left" | "right" | null>(null);

  useEffect(() => {
    document.documentElement.setAttribute("data-theme", darkMode ? "dark" : "light");
  }, [darkMode]);

  useEffect(() => {
    Promise.all([listDemos(), getSnapshot()]).then(async ([d, s]) => {
      setDemos(d);
      if (s.runs.length === 0) {
        const loaded = await loadDemo("his_sec_protein_purification");
        setSnapshot(loaded);
      } else {
        setSnapshot(s);
      }
    });
  }, []);

  // Resizable split-pane mouse listeners
  useEffect(() => {
    const onMove = (e: MouseEvent) => {
      if (!draggingSideRef.current) return;
      if (draggingSideRef.current === "left") {
        setLeftWidth(Math.max(200, Math.min(400, e.clientX)));
      } else {
        setRightWidth(Math.max(240, Math.min(480, window.innerWidth - e.clientX)));
      }
    };
    const onUp = () => {
      draggingSideRef.current = null;
      document.body.style.cursor = "";
    };
    window.addEventListener("mousemove", onMove);
    window.addEventListener("mouseup", onUp);
    return () => {
      window.removeEventListener("mousemove", onMove);
      window.removeEventListener("mouseup", onUp);
    };
  }, []);

  const handleLoadDemoAndSwitch = useCallback(async (slug: string) => {
    setFileAlert(null);
    const snap = await loadDemo(slug);
    setSnapshot(snap);
    if (slug === "his_sec_protein_purification") setTab("purification");
    else if (slug === "chiral_rider_butterfly") setTab("chiral");
    else if (slug === "analytical_sequence_batch") setTab("sequence");
    else if (slug === "igg_sec_6run_stress" || slug === "wls_6point_calibration")
      setTab("sec");
    else if (slug === "pda_coeluting_saturation") setTab("pda");
  }, []);

  const handleDropFile = useCallback(async (e: React.DragEvent<HTMLDivElement>) => {
    e.preventDefault();
    const file = e.dataTransfer.files?.[0];
    if (!file) return;
    const fpath = (file as File & { path?: string }).path ?? file.name;
    try {
      const snap = await openFilePath(fpath);
      setSnapshot(snap);
      setFileAlert(null);
      if (snap.activeRun?.modality === "lc_ms") setTab("pda");
      else if (snap.activeRun?.modality === "purification") setTab("purification");
    } catch (err) {
      setFileAlert(err instanceof Error ? err.message : String(err));
    }
  }, []);

  const handleOpenDialog = useCallback(async () => {
    try {
      const prevCount = snapshot?.runs.length ?? 0;
      const snap = await pickAndOpenFiles();
      if (!snap) return;
      setSnapshot(snap);
      setFileAlert(null);
      const added = Math.max(1, snap.runs.length - prevCount);
      setStatusNotice(
        added > 1
          ? `Opened batch of ${added} runs (${snap.runs.length} total)`
          : `Opened ${snap.activeRun?.title ?? "run"}`
      );
      if (added >= 3) setTab("sequence");
      else if (snap.activeRun?.modality === "lc_ms") setTab("pda");
      else if (snap.activeRun?.modality === "chiral_hplc") setTab("chiral");
      else if (snap.activeRun?.modality === "biologics_sec") setTab("sec");
      else setTab("purification");
    } catch (err) {
      setFileAlert(err instanceof Error ? err.message : String(err));
    }
  }, [snapshot?.runs.length]);

  const handleSaveArchive = useCallback(async () => {
    try {
      const saved = await saveArchiveDialog("chromz");
      if (saved) {
        setFileAlert(null);
        setStatusNotice(`Saved archive: ${saved}`);
      }
    } catch (err) {
      setFileAlert(err instanceof Error ? err.message : String(err));
    }
  }, []);

  const handleExportPdf = useCallback(async () => {
    if (tab === "pda" || tab === "sequence") {
      setFileAlert(
        tab === "sequence"
          ? "Use 'Export Vector PDF' inside the Sequence Batch tab to export the batch report with your edited method & rows."
          : "Vector PDF 1.4 export is available for Purification, Analytical/Chiral HPLC, Sequence Batch, and Biologics SEC tabs."
      );
      return;
    }
    const kind =
      tab === "chiral"
        ? snapshot?.activeRun?.modality === "chiral_hplc"
          ? "chiral"
          : "analytical"
        : tab === "sec"
          ? "sec"
          : "purification";
    try {
      const saved = await exportFigureDialog(kind, "pdf", {
        autoTangentSkim: tab === "chiral" ? autoTangentSkim : undefined,
        secConfig: tab === "sec" ? secConfig : undefined,
      });
      if (saved) {
        setFileAlert(null);
        setStatusNotice(`Exported PDF: ${saved}`);
      }
    } catch (err) {
      setFileAlert(err instanceof Error ? err.message : String(err));
    }
  }, [tab, snapshot?.activeRun?.modality, autoTangentSkim, secConfig]);

  const handleUndo = useCallback(async () => {
    const snap = await undo();
    setSnapshot(snap);
  }, []);

  const handleRedo = useCallback(async () => {
    const snap = await redo();
    setSnapshot(snap);
  }, []);

  // Global keyboard shortcuts (Cmd/Ctrl + O, S, Z, Shift+Z)
  useEffect(() => {
    const onKeyDown = (e: KeyboardEvent) => {
      const target = e.target as HTMLElement | null;
      if (
        target &&
        (target.tagName === "INPUT" ||
          target.tagName === "TEXTAREA" ||
          target.tagName === "SELECT" ||
          target.isContentEditable)
      ) {
        return;
      }
      if (!(e.metaKey || e.ctrlKey)) return;
      const key = e.key.toLowerCase();
      if (key === "o") {
        e.preventDefault();
        void handleOpenDialog();
      } else if (key === "s") {
        e.preventDefault();
        void handleSaveArchive();
      } else if (key === "z" && !e.shiftKey) {
        e.preventDefault();
        void handleUndo();
      } else if (key === "z" && e.shiftKey) {
        e.preventDefault();
        void handleRedo();
      }
    };
    window.addEventListener("keydown", onKeyDown);
    return () => window.removeEventListener("keydown", onKeyDown);
  }, [handleOpenDialog, handleSaveArchive, handleUndo, handleRedo]);

  const activeContextSummary = useMemo(() => {
    if (!snapshot?.activeRun) return "No active run loaded.";
    const r = snapshot.activeRun;
    return [
      `Active Tab: ${tab}`,
      `Run: ${r.title} (${r.modality})`,
      `Delay Volume: ${snapshot.snapshot.delay_volume_ml.toFixed(2)} mL`,
      `Pooled Fractions: ${snapshot.snapshot.selected_pool_fractions.join(", ") || "none"}`,
      `Convention: ${snapshot.snapshot.convention}`,
      `Pathlength: ${r.column.flow_cell_pathlength_mm ?? "UNSET"} mm`,
      `Column Volume: ${r.column.column_volume_ml ?? "UNSET"} mL`,
    ].join(" | ");
  }, [snapshot, tab]);

  return (
    <div
      className="studio-shell"
      onDragOver={(e) => e.preventDefault()}
      onDrop={(e) => void handleDropFile(e)}
    >
      {/* Top Studio Bar */}
      <header className="studio-header">
        <div className="brand-group">
          <div className="brand-mark">CS</div>
          <div>
            <div className="brand-title">ChromSmith v0.2-dev</div>
            <div className="brand-sub">
              {isTauriRuntime() ? "Native Rust + osi-ms-core + ruzstd" : "120 Hz Browser Studio Preview"}
            </div>
          </div>
        </div>

        <nav className="mode-tabs" role="tablist" aria-label="ChromSmith Studio Modes">
          {(
            [
              ["purification", "1. Purification"],
              ["chiral", "2. Analytical & Chiral"],
              ["sequence", "3. Sequence Batch"],
              ["sec", "4. Biologics SEC"],
              ["pda", "5. 3D PDA & LC-MS"],
            ] as [StudioTab, string][]
          ).map(([id, label]) => (
            <button
              key={id}
              type="button"
              role="tab"
              aria-selected={tab === id}
              className={`mode-tab ${tab === id ? "is-active" : ""}`}
              onClick={() => setTab(id)}
            >
              {label}
            </button>
          ))}
        </nav>

        <div className="header-actions">
          <button
            type="button"
            className="btn btn-sm"
            title="Open single or batch chromatograms (Cmd/Ctrl+O)"
            onClick={() => void handleOpenDialog()}
          >
            Open Files
          </button>
          <button
            type="button"
            className="btn btn-sm"
            title="Save .chromz archive (Cmd/Ctrl+S)"
            disabled={!snapshot?.activeRun}
            onClick={() => void handleSaveArchive()}
          >
            Save
          </button>
          <button
            type="button"
            className="btn btn-sm"
            title={
              tab === "pda"
                ? "Vector PDF export supports Purification, Chiral HPLC, and Biologics SEC"
                : "Export Vector PDF 1.4"
            }
            disabled={!snapshot?.activeRun || tab === "pda"}
            onClick={() => void handleExportPdf()}
          >
            PDF
          </button>
          <button
            type="button"
            className="btn btn-sm"
            title="Undo (Cmd/Ctrl+Z)"
            disabled={!snapshot?.canUndo}
            onClick={() => void handleUndo()}
          >
            ↶
          </button>
          <button
            type="button"
            className="btn btn-sm"
            title="Redo (Cmd/Ctrl+Shift+Z)"
            disabled={!snapshot?.canRedo}
            onClick={() => void handleRedo()}
          >
            ↷
          </button>
          <button
            type="button"
            className="btn btn-sm"
            onClick={() => setDarkMode((v) => !v)}
          >
            {darkMode ? "☀ Light" : "☾ Dark"}
          </button>
          <button
            type="button"
            className={`btn btn-sm ${aiOpen ? "btn-primary" : ""}`}
            onClick={() => setAiOpen((v) => !v)}
          >
            {aiOpen ? "Hide AI" : "AI Copilot"}
          </button>
        </div>
      </header>

      {/* Resizable 3-Pane Studio Body */}
      <div className="studio-body">
        {/* Left Sidebar: Dirty Wet-Lab Demos & Loaded Runs */}
        <aside className="sidebar-pane" style={{ width: leftWidth }}>
          <div>
            <div className="section-label">{demos.length} Dirty Wet-Lab Demos</div>
            <div style={{ display: "flex", flexDirection: "column", gap: 7 }}>
              {demos.map((d) => (
                <button
                  key={d.slug}
                  type="button"
                  className="demo-card"
                  onClick={() => void handleLoadDemoAndSwitch(d.slug)}
                >
                  <div className="demo-card-title">{d.title}</div>
                  <div className="demo-card-meta">{d.highlights}</div>
                </button>
              ))}
            </div>
          </div>

          <div>
            <div className="section-label">
              Loaded Workspace Runs ({snapshot?.runs.length ?? 0})
            </div>
            <div style={{ display: "flex", flexDirection: "column", gap: 4 }}>
              {snapshot?.runs.map((r) => (
                <button
                  key={r.id}
                  type="button"
                  className={`run-item ${
                    snapshot.snapshot.active_run_id === r.id ? "is-active" : ""
                  }`}
                  onClick={() => void setActiveRun(r.id).then(setSnapshot)}
                >
                  <span style={{ fontWeight: 600, fontSize: 11.8 }}>{r.title}</span>
                  <span style={{ fontSize: 10.5, color: "var(--ink-muted)" }}>
                    {r.modality} · {r.channelCount} ch
                    {r.fractionCount > 0 ? ` · ${r.fractionCount} fracs` : ""}
                  </span>
                </button>
              ))}
            </div>
          </div>

          {snapshot?.activeRun && (
            <div
              style={{
                padding: 9,
                borderRadius: 8,
                border: "1px solid var(--border-subtle)",
                background: "var(--bg-elevated)",
                display: "flex",
                flexDirection: "column",
                gap: 6,
              }}
            >
              <div className="section-label" style={{ marginBottom: 0 }}>
                Active Run Metadata
              </div>
              <label className="field">
                <span>Modality</span>
                <select
                  value={snapshot.activeRun.modality}
                  onChange={(e) =>
                    void setRunMetadata({
                      runId: snapshot.activeRun!.id,
                      modality: e.target.value as Modality,
                    }).then(setSnapshot)
                  }
                >
                  <option value="purification">Purification</option>
                  <option value="analytical_hplc">Analytical HPLC</option>
                  <option value="chiral_hplc">Chiral HPLC</option>
                  <option value="biologics_sec">Biologics SEC</option>
                  <option value="lc_ms">LC-MS / PDA</option>
                </select>
              </label>
              <div style={{ display: "flex", gap: 10, fontSize: 11.5 }}>
                <label style={{ display: "inline-flex", alignItems: "center", gap: 4 }}>
                  <input
                    type="checkbox"
                    checked={snapshot.activeRun.sample.is_blank}
                    onChange={(e) =>
                      void setRunMetadata({
                        runId: snapshot.activeRun!.id,
                        isBlank: e.target.checked,
                      }).then(setSnapshot)
                    }
                  />
                  Blank
                </label>
                <label style={{ display: "inline-flex", alignItems: "center", gap: 4 }}>
                  <input
                    type="checkbox"
                    checked={snapshot.activeRun.sample.is_racemate}
                    onChange={(e) =>
                      void setRunMetadata({
                        runId: snapshot.activeRun!.id,
                        isRacemate: e.target.checked,
                      }).then(setSnapshot)
                    }
                  />
                  Racemate
                </label>
              </div>
            </div>
          )}

          <div
            style={{
              marginTop: "auto",
              padding: 9,
              borderRadius: 8,
              border: "1px dashed var(--border-strong)",
              fontSize: 11,
              color: "var(--ink-muted)",
              lineHeight: 1.4,
            }}
          >
            <strong>Drop files here:</strong> <code>.zip</code>, <code>.res</code>,{" "}
            <code>.mzML</code> (lazy-streamed via <code>osi-ms-core</code>), <code>.cdf</code>,{" "}
            <code>.csv</code>, <code>.json</code>. Closed <code>.raw</code> / <code>.wiff2</code> /{" "}
            <code>.d</code> return open-converter guidance.
          </div>
        </aside>

        {/* Left Resize Gutter */}
        <div
          className="resize-gutter"
          onMouseDown={() => {
            draggingSideRef.current = "left";
            document.body.style.cursor = "col-resize";
          }}
        />

        {/* Center Active Studio Viewport */}
        <main className="workspace-center">
          {statusNotice && (
            <div className="alert-banner alert-ok">
              <div style={{ display: "flex", justifyContent: "space-between", gap: 8 }}>
                <span>{statusNotice}</span>
                <button
                  type="button"
                  className="btn btn-sm"
                  onClick={() => setStatusNotice(null)}
                >
                  Dismiss
                </button>
              </div>
            </div>
          )}

          {fileAlert && (
            <div className="alert-banner alert-warn">
              <div style={{ display: "flex", justifyContent: "space-between", gap: 8 }}>
                <strong>File Import Notice:</strong>
                <button
                  type="button"
                  className="btn btn-sm"
                  onClick={() => setFileAlert(null)}
                >
                  Dismiss
                </button>
              </div>
              <div>{fileAlert}</div>
            </div>
          )}

          {snapshot && tab === "purification" && (
            <PurificationView
              snapshot={snapshot}
              onSnapshotUpdate={setSnapshot}
              onOpenHandoff={(title, data, svg) =>
                setHandoffModal({ title, data, svg })
              }
              darkMode={darkMode}
            />
          )}
          {snapshot && tab === "chiral" && (
            <ChiralHplcView
              snapshot={snapshot}
              onSnapshotUpdate={setSnapshot}
              onOpenHandoff={(title, data, svg) =>
                setHandoffModal({ title, data, svg })
              }
              autoTangentSkim={autoTangentSkim}
              onAutoTangentSkimChange={setAutoTangentSkim}
              darkMode={darkMode}
            />
          )}
          {snapshot && tab === "sequence" && (
            <SequenceBatchView
              snapshot={snapshot}
              onSnapshotUpdate={setSnapshot}
              darkMode={darkMode}
            />
          )}
          {snapshot && tab === "sec" && (
            <SecBatchView
              snapshot={snapshot}
              onSnapshotUpdate={setSnapshot}
              onOpenHandoff={(title, data, svg) =>
                setHandoffModal({ title, data, svg })
              }
              secConfig={secConfig}
              onSecConfigChange={setSecConfig}
              darkMode={darkMode}
            />
          )}
          {snapshot && tab === "pda" && (
            <PdaLcMsView
              snapshot={snapshot}
              onSnapshotUpdate={setSnapshot}
              darkMode={darkMode}
            />
          )}
        </main>

        {/* Right Resize Gutter + Collapsible AI Copilot Drawer */}
        {aiOpen && (
          <>
            <div
              className="resize-gutter"
              onMouseDown={() => {
                draggingSideRef.current = "right";
                document.body.style.cursor = "col-resize";
              }}
            />
            <aside className="inspector-pane" style={{ width: rightWidth }}>
              <AiCopilotDrawer
                activeContextSummary={activeContextSummary}
                strictOffline={strictOffline}
                onToggleStrictOffline={setStrictOffline}
                onCollapse={() => setAiOpen(false)}
              />
            </aside>
          </>
        )}
      </div>

      {/* Permanent Honest Scientific Posture Footer */}
      <footer className="studio-footer">
        <span className="posture-badge">{POSTURE_NOTICE}</span>
        <span>
          ChromSmith v0.2-dev · MIT Clean-Room · OSI Handoffs (pStash :47821 · SigCurve :47841 ·
          Pixelogy :47851 · FigSmith :47861)
        </span>
      </footer>

      {handoffModal && (
        <HandoffModal
          title={handoffModal.title}
          data={handoffModal.data}
          svg={handoffModal.svg}
          onClose={() => setHandoffModal(null)}
        />
      )}
    </div>
  );
};
