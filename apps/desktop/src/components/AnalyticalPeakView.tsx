import React, { useCallback, useEffect, useMemo, useState } from "react";
import {
  ChromCanvas,
  METHOD_CONVENTION_BADGES,
  type BaselineMethod,
  type CanvasEditTool,
  type CanvasTrace,
  type DesktopSnapshotDto,
  type EditablePeakOverlay,
  type EmgFit,
  type ManualBaselineAnchor,
  type ManualPeakMode,
  type ManualPeakSpec,
  type MethodConvention,
  type RunIntegrationOverrides,
  type RunIntegrationReport,
} from "@chromsmith/ui";
import {
  analyzeRunIntegration,
  downloadTextFile,
  exportFigureDialog,
  fitEmgPeak,
  mergePeaks,
  resetIntegrationOverrides,
  setConvention,
  setIntegrationOverrides,
  splitPeak,
} from "../ipc/client";

interface AnalyticalPeakViewProps {
  snapshot: DesktopSnapshotDto;
  onSnapshotUpdate: (snap: DesktopSnapshotDto) => void;
  darkMode: boolean;
}

const CONVENTIONS: MethodConvention[] = [
  "usp621_harmonized",
  "usp_legacy_tangent",
  "foley_dorsey_emg",
];

function baselinePreset(kind: "ar_pls" | "as_ls" | "rolling_ball"): BaselineMethod {
  if (kind === "as_ls") return { method: "as_ls", lambda: 1e5, p: 0.01, max_iter: 20 };
  if (kind === "rolling_ball") return { method: "rolling_ball", window_points: 45 };
  return { method: "ar_pls", lambda: 1e5, max_iter: 40, tol: 1e-4 };
}

function toManualSpecs(report: RunIntegrationReport): ManualPeakSpec[] {
  return report.summary.peaks.map((p) => ({
    id: `peak_${p.index}`,
    label: p.label ?? null,
    start_x: p.start_x,
    end_x: p.end_x,
    start_y: null,
    end_y: null,
    mode:
      p.separation_mode === "perpendicular_drop"
        ? "perpendicular_drop"
        : p.separation_mode === "exponential_tangent_skim"
          ? "exponential_tangent_skim"
          : "baseline_resolved",
  }));
}

export const AnalyticalPeakView: React.FC<AnalyticalPeakViewProps> = ({
  snapshot,
  onSnapshotUpdate,
  darkMode,
}) => {
  const activeRun = snapshot.activeRun;
  const convention = snapshot.snapshot.convention;
  const [selectedChannelId, setSelectedChannelId] = useState<string | undefined>(undefined);
  const [baselineKind, setBaselineKind] = useState<"ar_pls" | "as_ls" | "rolling_ball">("ar_pls");
  const [autoTangentSkim, setAutoTangentSkim] = useState(true);
  const [editTool, setEditTool] = useState<CanvasEditTool>("edit_peaks");
  const [report, setReport] = useState<RunIntegrationReport | null>(null);
  const [selectedPeakIndex, setSelectedPeakIndex] = useState<number | null>(null);
  const [emgFitResult, setEmgFitResult] = useState<{ peakIndex: number; fit: EmgFit } | null>(null);
  const [error, setError] = useState<string | null>(null);
  const [notice, setNotice] = useState<string | null>(null);

  useEffect(() => {
    setSelectedChannelId(undefined);
    setSelectedPeakIndex(null);
    setEmgFitResult(null);
  }, [activeRun?.id]);

  const activeOverride = activeRun
    ? snapshot.snapshot.integration_overrides?.[activeRun.id]
    : undefined;

  useEffect(() => {
    if (!activeRun) {
      setReport(null);
      return;
    }
    let cancelled = false;
    analyzeRunIntegration({
      runId: activeRun.id,
      channelId: selectedChannelId,
      baselineMethod: baselinePreset(baselineKind),
      autoTangentSkim,
    })
      .then((res) => {
        if (!cancelled) {
          setReport(res);
          setError(null);
        }
      })
      .catch((err) => {
        if (!cancelled) {
          setError(err instanceof Error ? err.message : String(err));
        }
      });
    return () => {
      cancelled = true;
    };
  }, [activeRun?.id, selectedChannelId, baselineKind, autoTangentSkim, convention, activeOverride]);

  const ensureOverrides = useCallback((): RunIntegrationOverrides => {
    if (!report) return { baseline_anchors: [], peaks: [] };
    if (activeOverride && activeOverride.peaks.length > 0) {
      return {
        channel_id: activeOverride.channel_id ?? report.channel_id,
        baseline_anchors: [...activeOverride.baseline_anchors],
        peaks: activeOverride.peaks.map((p) => ({ ...p })),
        baseline_lambda: activeOverride.baseline_lambda ?? null,
      };
    }
    return {
      channel_id: report.channel_id,
      baseline_anchors: [...(report.baseline_anchors ?? [])],
      peaks: toManualSpecs(report),
      baseline_lambda: report.baseline_lambda ?? null,
    };
  }, [report, activeOverride]);

  const handleBoundaryChange = useCallback(
    async (peakIndex: number, startX: number, endX: number, commit: boolean) => {
      if (!commit || !activeRun || !report) return;
      try {
        const ov = ensureOverrides();
        const i = peakIndex - 1;
        if (!ov.peaks[i]) return;
        ov.peaks[i] = { ...ov.peaks[i], start_x: startX, end_x: endX };
        const nextSnap = await setIntegrationOverrides(activeRun.id, ov);
        onSnapshotUpdate(nextSnap);
        setNotice(`Updated Peak #${peakIndex} bounds to [${startX.toFixed(3)}, ${endX.toFixed(3)}]`);
      } catch (err) {
        setError(err instanceof Error ? err.message : String(err));
      }
    },
    [activeRun, report, ensureOverrides, onSnapshotUpdate]
  );

  const handleAddPeak = useCallback(
    async (startX: number, endX: number) => {
      if (!activeRun || !report) return;
      try {
        const ov = ensureOverrides();
        ov.peaks.push({
          id: `manual_${Date.now()}`,
          label: `Manual ${ov.peaks.length + 1}`,
          start_x: startX,
          end_x: endX,
          mode: "baseline_resolved",
        });
        ov.peaks.sort((a, b) => a.start_x - b.start_x);
        const nextSnap = await setIntegrationOverrides(activeRun.id, ov);
        onSnapshotUpdate(nextSnap);
        setNotice(`Added manual peak [${startX.toFixed(3)}, ${endX.toFixed(3)}]`);
      } catch (err) {
        setError(err instanceof Error ? err.message : String(err));
      }
    },
    [activeRun, report, ensureOverrides, onSnapshotUpdate]
  );

  const handleSplitPeak = useCallback(
    async (peakIndex: number, splitX: number) => {
      if (!activeRun) return;
      try {
        const nextSnap = await splitPeak(activeRun.id, peakIndex - 1, splitX);
        onSnapshotUpdate(nextSnap);
        setNotice(`Split Peak #${peakIndex} at X=${splitX.toFixed(3)}`);
      } catch (err) {
        setError(err instanceof Error ? err.message : String(err));
      }
    },
    [activeRun, onSnapshotUpdate]
  );

  const handleMergeWithNext = async (peakIndex: number) => {
    if (!activeRun || !report || peakIndex >= report.summary.peaks.length) return;
    try {
      const nextSnap = await mergePeaks(activeRun.id, peakIndex - 1, peakIndex);
      onSnapshotUpdate(nextSnap);
      setNotice(`Merged Peak #${peakIndex} and #${peakIndex + 1}`);
    } catch (err) {
      setError(err instanceof Error ? err.message : String(err));
    }
  };

  const handleDeletePeak = async (peakIndex: number) => {
    if (!activeRun || !report) return;
    try {
      const ov = ensureOverrides();
      ov.peaks.splice(peakIndex - 1, 1);
      const nextSnap = await setIntegrationOverrides(activeRun.id, ov);
      onSnapshotUpdate(nextSnap);
      setSelectedPeakIndex(null);
      setNotice(`Deleted Peak #${peakIndex}`);
    } catch (err) {
      setError(err instanceof Error ? err.message : String(err));
    }
  };

  const handlePeakFieldChange = async (
    peakIndex: number,
    patch: Partial<Pick<ManualPeakSpec, "label" | "mode">>
  ) => {
    if (!activeRun || !report) return;
    try {
      const ov = ensureOverrides();
      const i = peakIndex - 1;
      if (!ov.peaks[i]) return;
      ov.peaks[i] = { ...ov.peaks[i], ...patch };
      const nextSnap = await setIntegrationOverrides(activeRun.id, ov);
      onSnapshotUpdate(nextSnap);
    } catch (err) {
      setError(err instanceof Error ? err.message : String(err));
    }
  };

  const handleAnchorsChange = useCallback(
    async (anchors: ManualBaselineAnchor[], commit: boolean) => {
      if (!commit || !activeRun || !report) return;
      try {
        const ov: RunIntegrationOverrides = activeOverride
          ? {
              channel_id: activeOverride.channel_id ?? report.channel_id,
              baseline_anchors: anchors,
              peaks: [...activeOverride.peaks],
              baseline_lambda: activeOverride.baseline_lambda ?? null,
            }
          : {
              channel_id: report.channel_id,
              baseline_anchors: anchors,
              peaks: [],
              baseline_lambda: null,
            };
        const nextSnap = await setIntegrationOverrides(activeRun.id, ov);
        onSnapshotUpdate(nextSnap);
        setNotice(`Updated ${anchors.length} manual baseline anchor(s)`);
      } catch (err) {
        setError(err instanceof Error ? err.message : String(err));
      }
    },
    [activeRun, report, activeOverride, onSnapshotUpdate]
  );

  const handleResetAuto = async () => {
    if (!activeRun) return;
    try {
      const nextSnap = await resetIntegrationOverrides(activeRun.id);
      onSnapshotUpdate(nextSnap);
      setSelectedPeakIndex(null);
      setEmgFitResult(null);
      setNotice("Reset to automatic peak detection and baseline.");
    } catch (err) {
      setError(err instanceof Error ? err.message : String(err));
    }
  };

  const handleFitEmg = async (peakIndex: number) => {
    if (!report) return;
    const pk = report.summary.peaks.find((p) => p.index === peakIndex);
    if (!pk) return;
    const xs: number[] = [];
    const ys: number[] = [];
    for (let i = 0; i < report.x.length; i++) {
      if (report.x[i] >= pk.start_x && report.x[i] <= pk.end_x) {
        xs.push(report.x[i]);
        ys.push(Math.max(0, report.y_raw[i] - report.baseline[i]));
      }
    }
    try {
      const fit = await fitEmgPeak(xs, ys);
      setEmgFitResult({ peakIndex, fit });
      setError(null);
    } catch (err) {
      setError(err instanceof Error ? err.message : String(err));
    }
  };

  const handleExportCsv = () => {
    if (!report || !activeRun) return;
    const lines = [
      `# ${snapshot.postureNotice}`,
      `# Run: ${activeRun.title} | Channel: ${report.channel_id} | Convention: ${report.summary.convention_badge}`,
      "index,label,rt_x,start_x,end_x,apex_height,area,area_pct,w50,plates_n,rs,tailing_5pct,asymmetry_10pct,mode,manual_edited",
      ...report.summary.peaks.map((p) =>
        [
          p.index,
          `"${(p.label ?? "").replace(/"/g, '""')}"`,
          p.retention_x.toFixed(4),
          p.start_x.toFixed(4),
          p.end_x.toFixed(4),
          p.apex_height.toFixed(6),
          p.area.toFixed(6),
          p.area_percent.toFixed(3),
          p.width_half_height.toFixed(4),
          p.theoretical_plates_n.toFixed(1),
          p.resolution_vs_prev?.toFixed(3) ?? "",
          p.tailing_factor_5pct.toFixed(3),
          p.asymmetry_10pct.toFixed(3),
          p.separation_mode,
          p.manual_edited ? "true" : "false",
        ].join(",")
      ),
    ];
    downloadTextFile(lines.join("\n"), `${activeRun.id}_peaks.csv`, "text/csv");
  };

  const handleExportJson = () => {
    if (!report || !activeRun) return;
    downloadTextFile(
      JSON.stringify(report.summary, null, 2),
      `${activeRun.id}_peaks.json`,
      "application/json"
    );
  };

  const traces: CanvasTrace[] = useMemo(() => {
    if (!report || !activeRun) return [];
    const ch = activeRun.channels.find((c) => c.id === report.channel_id);
    return [
      {
        id: report.channel_id,
        label: ch?.name ?? report.channel_id,
        color: "#1f4e79",
        axis: "primary",
        unit: ch?.y_unit ?? "AU",
        samples: report.x.map((xv, i) => ({ x: xv, y: report.y_raw[i] })),
      },
    ];
  }, [report, activeRun]);

  const baselineSamples = useMemo(
    () => (report ? report.x.map((xv, i) => ({ x: xv, y: report.baseline[i] })) : undefined),
    [report]
  );

  const editablePeaks: EditablePeakOverlay[] = useMemo(
    () =>
      report
        ? report.summary.peaks.map((p) => ({
            index: p.index,
            label: p.label,
            retentionX: p.retention_x,
            startX: p.start_x,
            endX: p.end_x,
            areaPercent: p.area_percent,
            separationMode: p.separation_mode,
            manualEdited: p.manual_edited,
            skimCurve: p.skim_curve,
          }))
        : [],
    [report]
  );

  if (!activeRun) {
    return (
      <div className="card">
        <div className="card-title">Analytical Peak &amp; Baseline Editor</div>
        <p style={{ color: "var(--ink-secondary)", margin: "8px 0 0" }}>
          Open any chromatogram or load a demo to interactively drag peak boundaries, split/merge
          fused clusters, pin manual baseline anchors, and export USP &lt;621&gt; peak tables.
        </p>
      </div>
    );
  }

  return (
    <>
      <div className="card">
        <div className="card-header">
          <div>
            <div className="card-title">
              Interactive Peak &amp; Baseline Workbench — {activeRun.title}
            </div>
            <div style={{ fontSize: 11.5, color: "var(--ink-muted)" }}>
              {METHOD_CONVENTION_BADGES[convention]} ·{" "}
              {report?.is_manual ? "Manual Overrides Active (Undoable)" : "Automatic Integration"}
            </div>
          </div>
          <div className="controls-row">
            <button type="button" className="btn btn-sm" onClick={handleExportCsv}>
              CSV
            </button>
            <button type="button" className="btn btn-sm" onClick={handleExportJson}>
              JSON
            </button>
            <button
              type="button"
              className="btn btn-sm"
              onClick={() => void exportFigureDialog("analytical", "svg", { autoTangentSkim })}
            >
              SVG
            </button>
            <button
              type="button"
              className="btn btn-sm btn-primary"
              onClick={() => void exportFigureDialog("analytical", "pdf", { autoTangentSkim })}
            >
              Export PDF
            </button>
          </div>
        </div>

        {/* Editing Tool Strip */}
        <div
          className="controls-row"
          style={{
            marginBottom: 10,
            padding: "8px 10px",
            borderRadius: 8,
            background: "var(--bg-panel)",
            border: "1px solid var(--border-subtle)",
            justifyContent: "space-between",
          }}
        >
          <div className="segmented-pills">
            {(
              [
                ["pan", "Pan / Zoom"],
                ["edit_peaks", "Edit Peaks"],
                ["add_peak", "+ Add Peak"],
                ["split_peak", "Split Peak"],
                ["baseline_anchors", "Baseline Anchors"],
              ] as [CanvasEditTool, string][]
            ).map(([t, label]) => (
              <button
                key={t}
                type="button"
                className={`seg-pill ${editTool === t ? "is-active" : ""}`}
                onClick={() => setEditTool(t)}
              >
                {label}
              </button>
            ))}
          </div>

          <div className="controls-row">
            {activeRun.channels.length > 1 && (
              <select
                value={report?.channel_id ?? ""}
                onChange={(e) => setSelectedChannelId(e.target.value)}
                style={{ fontSize: 11.5, padding: "4px 6px", borderRadius: 6 }}
              >
                {activeRun.channels.map((c) => (
                  <option key={c.id} value={c.id}>
                    {c.name}
                  </option>
                ))}
              </select>
            )}
            <select
              value={baselineKind}
              onChange={(e) =>
                setBaselineKind(e.target.value as "ar_pls" | "as_ls" | "rolling_ball")
              }
              style={{ fontSize: 11.5, padding: "4px 6px", borderRadius: 6 }}
            >
              <option value="ar_pls">Baseline: arPLS</option>
              <option value="as_ls">Baseline: AsLS</option>
              <option value="rolling_ball">Baseline: Rolling Ball</option>
            </select>
            <label style={{ fontSize: 11.5, display: "inline-flex", gap: 4, alignItems: "center" }}>
              <input
                type="checkbox"
                checked={autoTangentSkim}
                onChange={(e) => setAutoTangentSkim(e.target.checked)}
              />
              Auto Skim
            </label>
            <button type="button" className="btn btn-sm" onClick={() => void handleResetAuto()}>
              Reset Auto
            </button>
          </div>
        </div>

        {/* Convention Switcher */}
        <div className="segmented-pills" style={{ marginBottom: 8 }}>
          {CONVENTIONS.map((c) => (
            <button
              key={c}
              type="button"
              className={`seg-pill ${convention === c ? "is-active" : ""}`}
              onClick={() => void setConvention(c).then(onSnapshotUpdate)}
            >
              {METHOD_CONVENTION_BADGES[c]}
            </button>
          ))}
        </div>

        {error && <div className="alert-banner alert-danger" style={{ marginBottom: 8 }}>{error}</div>}
        {notice && (
          <div className="alert-banner alert-ok" style={{ marginBottom: 8, padding: "6px 10px" }}>
            <div style={{ display: "flex", justifyContent: "space-between", alignItems: "center" }}>
              <span>{notice}</span>
              <button type="button" className="btn btn-sm" onClick={() => setNotice(null)}>
                ×
              </button>
            </div>
          </div>
        )}

        <ChromCanvas
          traces={traces}
          baselineSamples={baselineSamples}
          editablePeaks={editablePeaks}
          selectedPeakIndex={selectedPeakIndex}
          onSelectPeak={setSelectedPeakIndex}
          onPeakBoundaryChange={(idx, sx, ex, commit) =>
            void handleBoundaryChange(idx, sx, ex, commit)
          }
          baselineAnchors={report?.baseline_anchors ?? []}
          onBaselineAnchorsChange={(anchors, commit) =>
            void handleAnchorsChange(anchors, commit)
          }
          editTool={editTool}
          onAddPeak={(sx, ex) => void handleAddPeak(sx, ex)}
          onSplitPeak={(idx, sx) => void handleSplitPeak(idx, sx)}
          xLabel="Retention / Elution Axis"
          primaryYLabel="Signal (AU / counts)"
          height={350}
          darkMode={darkMode}
        />

        <div style={{ fontSize: 11, color: "var(--ink-muted)", marginTop: 6 }}>
          Tip: In <strong>Edit Peaks</strong>, drag circular peak start/end handles directly on the
          baseline. In <strong>+ Add Peak</strong>, drag across any region. In{" "}
          <strong>Split Peak</strong>, click inside a fused peak to divide it. In{" "}
          <strong>Baseline Anchors</strong>, click to add or double-click a diamond anchor to
          remove. All edits support <code>Cmd/Ctrl+Z</code> Undo &amp; persist inside{" "}
          <code>.chromz</code>.
        </div>
      </div>

      {emgFitResult && (
        <div className="card">
          <div className="card-header">
            <div className="card-title">
              Overflow-Proof EMG Peak Fit — Peak #{emgFitResult.peakIndex}
            </div>
            <button type="button" className="btn btn-sm" onClick={() => setEmgFitResult(null)}>
              Close
            </button>
          </div>
          <div className="metric-grid">
            <div className="metric-tile">
              <div className="metric-label">R² (Goodness of Fit)</div>
              <div className="metric-value">{emgFitResult.fit.r_squared.toFixed(5)}</div>
              <div className="metric-sub">
                {emgFitResult.fit.converged ? "Converged" : "Did not converge"} (
                {emgFitResult.fit.iterations} iter)
              </div>
            </div>
            <div className="metric-tile">
              <div className="metric-label">Gaussian μ / σ</div>
              <div className="metric-value">{emgFitResult.fit.params.mu.toFixed(4)}</div>
              <div className="metric-sub">σ = {emgFitResult.fit.params.sigma.toFixed(4)}</div>
            </div>
            <div className="metric-tile">
              <div className="metric-label">Tail Constant τ</div>
              <div className="metric-value">{emgFitResult.fit.params.tau.toFixed(4)}</div>
              <div className="metric-sub">RMSE = {emgFitResult.fit.rmse.toExponential(2)}</div>
            </div>
          </div>
        </div>
      )}

      {/* Live Editable Peak Integration Table */}
      {report && (
        <div className="card">
          <div className="card-header">
            <div className="card-title">
              Integrated Peak Table ({report.summary.peaks.length} peaks · Total Area{" "}
              {report.summary.total_area.toFixed(4)})
            </div>
          </div>
          <div style={{ overflowX: "auto" }}>
            <table className="data-table">
              <thead>
                <tr>
                  <th>#</th>
                  <th>Label</th>
                  <th>RT</th>
                  <th>Start</th>
                  <th>End</th>
                  <th>Area</th>
                  <th>%Area</th>
                  <th>W50</th>
                  <th>N</th>
                  <th>R<sub>s</sub></th>
                  <th>T@5%</th>
                  <th>Mode</th>
                  <th>Actions</th>
                </tr>
              </thead>
              <tbody>
                {report.summary.peaks.map((p) => (
                  <tr
                    key={p.index}
                    style={{
                      background:
                        selectedPeakIndex === p.index ? "var(--accent-soft)" : undefined,
                    }}
                    onClick={() => setSelectedPeakIndex(p.index)}
                  >
                    <td>
                      {p.index}
                      {p.manual_edited && (
                        <span
                          title="Manually edited"
                          style={{ color: "var(--warn)", marginLeft: 3 }}
                        >
                          *
                        </span>
                      )}
                    </td>
                    <td>
                      <input
                        type="text"
                        value={p.label ?? ""}
                        placeholder={`Peak ${p.index}`}
                        style={{ width: 92, fontSize: 11, padding: "2px 4px" }}
                        onChange={(e) =>
                          void handlePeakFieldChange(p.index, { label: e.target.value })
                        }
                      />
                    </td>
                    <td>{p.retention_x.toFixed(3)}</td>
                    <td>{p.start_x.toFixed(3)}</td>
                    <td>{p.end_x.toFixed(3)}</td>
                    <td>{p.area.toFixed(5)}</td>
                    <td>{p.area_percent.toFixed(2)}%</td>
                    <td>{p.width_half_height.toFixed(3)}</td>
                    <td>{Math.round(p.theoretical_plates_n).toLocaleString()}</td>
                    <td>{p.resolution_vs_prev?.toFixed(2) ?? "—"}</td>
                    <td>{p.tailing_factor_5pct.toFixed(2)}</td>
                    <td>
                      <select
                        value={
                          activeOverride?.peaks[p.index - 1]?.mode ??
                          (p.separation_mode === "perpendicular_drop"
                            ? "perpendicular_drop"
                            : p.separation_mode === "exponential_tangent_skim"
                              ? "exponential_tangent_skim"
                              : "baseline_resolved")
                        }
                        style={{ fontSize: 10.5, padding: "2px 4px" }}
                        onChange={(e) =>
                          void handlePeakFieldChange(p.index, {
                            mode: e.target.value as ManualPeakMode,
                          })
                        }
                      >
                        <option value="baseline_resolved">Baseline</option>
                        <option value="perpendicular_drop">Perp Drop</option>
                        <option value="exponential_tangent_skim">Tangent Skim</option>
                        <option value="manual_baseline">Manual Chord</option>
                      </select>
                    </td>
                    <td style={{ whiteSpace: "nowrap" }}>
                      <button
                        type="button"
                        className="btn btn-sm"
                        style={{ padding: "2px 5px", fontSize: 10, marginRight: 3 }}
                        onClick={() => void handleFitEmg(p.index)}
                      >
                        EMG
                      </button>
                      {p.index < report.summary.peaks.length && (
                        <button
                          type="button"
                          className="btn btn-sm"
                          style={{ padding: "2px 5px", fontSize: 10, marginRight: 3 }}
                          onClick={() => void handleMergeWithNext(p.index)}
                        >
                          Merge ↓
                        </button>
                      )}
                      <button
                        type="button"
                        className="btn btn-sm"
                        style={{ padding: "2px 5px", fontSize: 10, color: "var(--danger)" }}
                        onClick={() => void handleDeletePeak(p.index)}
                      >
                        ×
                      </button>
                    </td>
                  </tr>
                ))}
              </tbody>
            </table>
          </div>
        </div>
      )}
    </>
  );
};
