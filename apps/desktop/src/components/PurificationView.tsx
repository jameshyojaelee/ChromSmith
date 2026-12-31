import React, { useEffect, useMemo, useState } from "react";
import {
  ChromCanvas,
  type CanvasTrace,
  type ChromRun,
  type DesktopSnapshotDto,
  type PoolYieldReportDto,
  type ShiftedFraction,
} from "@chromsmith/ui";
import {
  computePoolYield,
  exportFigureDialog,
  exportHandoff,
  importPstash,
  loadDemo,
  renderSvg,
  setColumnMetadata,
  setDelayVolume,
  setPoolFractions,
} from "../ipc/client";
import type { SecStandardPoint } from "@chromsmith/ui";
import { DEMO_PSTASH_JSON } from "../ipc/browserDemoEngine";

interface PurificationViewProps {
  snapshot: DesktopSnapshotDto;
  onSnapshotUpdate: (snap: DesktopSnapshotDto) => void;
  onOpenHandoff: (title: string, data: Record<string, unknown>, svg?: string) => void;
  darkMode: boolean;
}

export const PurificationView: React.FC<PurificationViewProps> = ({
  snapshot,
  onSnapshotUpdate,
  onOpenHandoff,
  darkMode,
}) => {
  const run: ChromRun | null =
    snapshot.activeRun?.modality === "purification" ? snapshot.activeRun : null;

  const [axisMode, setAxisMode] = useState<"ml" | "cv">("ml");
  const [poolReport, setPoolReport] = useState<PoolYieldReportDto | null>(null);
  const [guardError, setGuardError] = useState<string | null>(null);
  const [pstashNotice, setPstashNotice] = useState<string | null>(null);
  const [busy, setBusy] = useState(false);
  const [showSecStds, setShowSecStds] = useState(false);
  const [secStdText, setSecStdText] = useState(
    "Thyroglobulin, 8.2, 669\nAldolase, 11.4, 158\nOvalbumin, 14.3, 44\nRNase A, 17.5, 13.7"
  );
  const [customSecStandards, setCustomSecStandards] = useState<SecStandardPoint[] | null>(
    null
  );

  const delayMl = snapshot.snapshot.delay_volume_ml;
  const selectedFractions = snapshot.snapshot.selected_pool_fractions;

  // Recompute pool yield whenever active purification run, delay, fractions, or column metadata changes
  useEffect(() => {
    if (!run) {
      setPoolReport(null);
      setGuardError(null);
      return;
    }
    let cancelled = false;
    computePoolYield(
      customSecStandards ? { secStandards: customSecStandards } : undefined
    )
      .then((res) => {
        if (!cancelled) {
          setPoolReport(res);
          setGuardError(null);
        }
      })
      .catch((err) => {
        if (!cancelled) {
          setPoolReport(null);
          setGuardError(err instanceof Error ? err.message : String(err));
        }
      });
    return () => {
      cancelled = true;
    };
  }, [
    run?.id,
    delayMl,
    selectedFractions.join(","),
    run?.column.flow_cell_pathlength_mm,
    run?.column.column_volume_ml,
    run?.column.extinction_coeff_m_inv_cm_inv,
    run?.column.molecular_weight_da,
    customSecStandards,
  ]);

  const cvMl = run?.column.column_volume_ml ?? null;
  const cvGuardBlocked = axisMode === "cv" && (!cvMl || cvMl <= 0);
  const xScale = axisMode === "cv" && cvMl && cvMl > 0 ? 1 / cvMl : 1;

  const shiftedFractions: ShiftedFraction[] = useMemo(() => {
    if (!run) return [];
    if (poolReport?.shiftedFractions?.length) {
      return poolReport.shiftedFractions.map((f) => ({
        ...f,
        uv_window_start_ml: f.uv_window_start_ml * xScale,
        uv_window_end_ml: f.uv_window_end_ml * xScale,
      }));
    }
    return run.fractions.map((f) => ({
      id: f.id,
      label: f.label,
      collector_start_ml: f.start_volume_ml,
      collector_end_ml: f.end_volume_ml,
      uv_window_start_ml: (f.start_volume_ml - delayMl) * xScale,
      uv_window_end_ml: (f.end_volume_ml - delayMl) * xScale,
      tube_index: f.tube_index,
    }));
  }, [run, poolReport, delayMl, xScale]);

  const traces: CanvasTrace[] = useMemo(() => {
    if (!run) return [];
    const out: CanvasTrace[] = [];
    for (const ch of run.channels) {
      if (ch.kind.type === "uv_absorbance") {
        const is280 = Math.abs(ch.kind.wavelength_nm - 280) < 2;
        out.push({
          id: ch.id,
          label: ch.name,
          color: is280 ? "#1f4e79" : "#b45309",
          axis: "primary",
          unit: "mAU",
          lineWidth: is280 ? 2.1 : 1.5,
          dashed: !is280,
          samples: ch.x.map((xv, i) => ({
            x: xv * xScale,
            y: ch.y_unit.toLowerCase() === "au" ? ch.y[i] * 1000 : ch.y[i],
          })),
        });
      } else if (ch.kind.type === "conductivity_ms_cm") {
        out.push({
          id: ch.id,
          label: "Conductivity",
          color: "#0f766e",
          axis: "secondary",
          unit: "mS/cm",
          lineWidth: 1.35,
          dashed: true,
          samples: ch.x.map((xv, i) => ({ x: xv * xScale, y: ch.y[i] })),
        });
      } else if (ch.kind.type === "percent_buffer_b") {
        out.push({
          id: ch.id,
          label: "%B Gradient",
          color: "#6d28d9",
          axis: "secondary",
          unit: "%B",
          lineWidth: 1.25,
          dashed: true,
          samples: ch.x.map((xv, i) => ({ x: xv * xScale, y: ch.y[i] })),
        });
      }
    }
    return out;
  }, [run, xScale]);

  const handleLoadPurifDemo = async () => {
    setBusy(true);
    try {
      const snap = await loadDemo("his_sec_protein_purification");
      onSnapshotUpdate(snap);
    } finally {
      setBusy(false);
    }
  };

  const handlePathlengthChange = async (mm: number | null) => {
    if (!run) return;
    const snap = await setColumnMetadata({
      ...run.column,
      flow_cell_pathlength_mm: mm,
    });
    onSnapshotUpdate(snap);
  };

  const handleCvChange = async (raw: string) => {
    if (!run) return;
    const val = raw.trim() === "" ? null : Number(raw);
    const snap = await setColumnMetadata({
      ...run.column,
      column_volume_ml: val !== null && Number.isFinite(val) && val > 0 ? val : null,
    });
    onSnapshotUpdate(snap);
  };

  const handlePstashQuickImport = async () => {
    const res = await importPstash(DEMO_PSTASH_JSON);
    onSnapshotUpdate(res.snapshot);
    setPstashNotice("Imported pStash construct: His6-TEV-Kinase48 (48.5 kDa, ε280 = 54,200 M⁻¹cm⁻¹, pI 6.42)");
  };

  const handleExportPixelogy = async () => {
    const bundle = await exportHandoff("pixelogy", { loadVolumeUl: 10 });
    onOpenHandoff("OSI Handoff v2 → Pixelogy (SDS-PAGE Gel Lanes)", bundle);
  };

  const handleExportSvg = async () => {
    const svg = await renderSvg("purification");
    onOpenHandoff(
      "Publication Figure-1A SVG (osi.panel.svg/1)",
      { format: "osi.panel.svg/1", firewallVerified: true },
      svg
    );
  };

  const handleExportPdf = async () => {
    try {
      const saved = await exportFigureDialog("purification", "pdf");
      if (saved) setPstashNotice(`Exported Vector PDF: ${saved}`);
    } catch (err) {
      setGuardError(err instanceof Error ? err.message : String(err));
    }
  };

  const handleApplySecStandards = () => {
    const parsed: SecStandardPoint[] = [];
    for (const line of secStdText.split(/\r?\n/)) {
      const trimmed = line.trim();
      if (!trimmed) continue;
      const parts = trimmed.split(",").map((s) => s.trim());
      if (parts.length !== 3) continue;
      const ve = Number(parts[1]);
      const mw = Number(parts[2]);
      if (Number.isFinite(ve) && ve > 0 && Number.isFinite(mw) && mw > 0) {
        parsed.push({ name: parts[0], elution_volume_ml: ve, molecular_weight_kda: mw });
      }
    }
    if (parsed.length >= 2) {
      setCustomSecStandards(parsed);
      setPstashNotice(`Applied ${parsed.length} custom SEC MW calibration standards.`);
    } else {
      setGuardError("SEC calibration requires at least 2 valid lines: Name, Ve_mL, MW_kDa");
    }
  };

  const handleSendFigsmith = async () => {
    const bundle = await exportHandoff("figsmith", { figureKind: "purification" });
    onOpenHandoff(
      "OSI Handoff v2 → FigSmith (Publication Panel)",
      bundle,
      typeof bundle.payload === "string" ? bundle.payload : undefined
    );
  };

  if (!run) {
    return (
      <div className="card">
        <div className="card-header">
          <div className="card-title">Mode 1 — Protein Purification (IMAC / IEX / SEC)</div>
          <button
            type="button"
            className="btn btn-primary"
            disabled={busy}
            onClick={() => void handleLoadPurifDemo()}
          >
            Load HisTrap + SEC Demo
          </button>
        </div>
        <p style={{ color: "var(--ink-secondary)", margin: 0 }}>
          Load the built-in pressure-throttled Ni-NTA IMAC + SEC purification dataset or drag-drop a
          <code> .zip</code>, <code>.res</code>, or <code>.csv</code> chromatogram to begin.
        </p>
      </div>
    );
  }

  return (
    <>
      <div className="card">
        <div className="card-header">
          <div>
            <div className="card-title">{run.title}</div>
            <div style={{ fontSize: 11.5, color: "var(--ink-muted)" }}>
              Construct: <strong>{run.sample.name}</strong> · Delay ΔV ={" "}
              <strong>{delayMl.toFixed(2)} mL</strong> · Pooled:{" "}
              <strong>{selectedFractions.join(", ") || "None"}</strong>
            </div>
          </div>
          <div className="controls-row">
            <button
              type="button"
              className="btn btn-sm"
              onClick={() => void handleLoadPurifDemo()}
            >
              Reload Demo
            </button>
            <button
              type="button"
              className="btn btn-sm"
              onClick={() => void handlePstashQuickImport()}
            >
              pStash Import
            </button>
            <button
              type="button"
              className="btn btn-sm"
              disabled={!poolReport}
              onClick={() => void handleExportPixelogy()}
            >
              Send Lane Map to Pixelogy
            </button>
            <button
              type="button"
              className="btn btn-sm"
              onClick={() => void handleExportSvg()}
            >
              Export SVG
            </button>
            <button
              type="button"
              className="btn btn-sm"
              onClick={() => void handleExportPdf()}
            >
              Export PDF
            </button>
            <button
              type="button"
              className="btn btn-sm btn-primary"
              onClick={() => void handleSendFigsmith()}
            >
              Send to FigSmith
            </button>
          </div>
        </div>

        {pstashNotice && (
          <div className="alert-banner alert-ok" style={{ marginBottom: 10 }}>
            {pstashNotice}
          </div>
        )}

        {/* Interactive Delay Slider + Axis Toggle + Quick Pool Presets */}
        <div
          className="controls-row"
          style={{
            marginBottom: 10,
            padding: "8px 10px",
            borderRadius: 8,
            background: "var(--bg-panel)",
            border: "1px solid var(--border-subtle)",
          }}
        >
          <label className="field" style={{ minWidth: 230 }}>
            <span>
              UV → Fraction Delay Volume (ΔV<sub>delay</sub>):{" "}
              <strong>{delayMl.toFixed(2)} mL</strong>
            </span>
            <input
              type="range"
              min={0}
              max={2.0}
              step={0.05}
              value={delayMl}
              onChange={(e) => {
                const v = Number(e.target.value);
                void setDelayVolume(v).then(onSnapshotUpdate);
              }}
            />
          </label>

          <div className="field">
            <span>X-Axis Units</span>
            <div className="segmented-pills">
              <button
                type="button"
                className={`seg-pill ${axisMode === "ml" ? "is-active" : ""}`}
                onClick={() => setAxisMode("ml")}
              >
                Elution Volume (mL)
              </button>
              <button
                type="button"
                className={`seg-pill ${axisMode === "cv" ? "is-active" : ""}`}
                onClick={() => setAxisMode("cv")}
              >
                Column Volumes (CV)
              </button>
            </div>
          </div>

          <div className="field">
            <span>Quick Fraction Pools</span>
            <div className="segmented-pills">
              <button
                type="button"
                className="seg-pill"
                onClick={() =>
                  void setPoolFractions(["C1", "C2", "C3", "C4"]).then(onSnapshotUpdate)
                }
              >
                Monomer (C1–C4)
              </button>
              <button
                type="button"
                className="seg-pill"
                onClick={() =>
                  void setPoolFractions(["B1", "B2", "B3"]).then(onSnapshotUpdate)
                }
              >
                Void Agg. (B1–B3)
              </button>
            </div>
          </div>
        </div>

        {cvGuardBlocked && (
          <div className="alert-banner alert-danger" style={{ marginBottom: 10 }}>
            <strong>Hard Refusal — Missing Column Volume (CV mL):</strong> ChromSmith refuses to
            silently assume <code>1.0 mL</code> for Column Volume normalization. Confirm an explicit
            column volume (mL) below to enable CV axis scaling.
          </div>
        )}

        <ChromCanvas
          traces={traces}
          xLabel={
            axisMode === "cv" && !cvGuardBlocked
              ? "Elution Volume (Column Volumes, CV)"
              : "Injection-Zeroed Elution Volume (mL)"
          }
          primaryYLabel="Absorbance (mAU)"
          secondaryYLabel="Cond (mS/cm) / %B"
          height={360}
          fractions={shiftedFractions}
          selectedFractionIds={selectedFractions}
          onPoolSelectionChange={(ids) => {
            void setPoolFractions(ids).then(onSnapshotUpdate);
          }}
          darkMode={darkMode}
        />
      </div>

      {/* Explicit Physical Confirmation Guardrails (Pathlength & Column Volume) */}
      <div className="card">
        <div className="card-header">
          <div className="card-title">
            Physical Confirmation Guardrails (No Silent Defaults)
          </div>
          <span
            className={`pill ${
              run.column.flow_cell_pathlength_mm && run.column.column_volume_ml
                ? "pill-ok"
                : "pill-danger"
            }`}
          >
            {run.column.flow_cell_pathlength_mm && run.column.column_volume_ml
              ? "Pathlength & CV Confirmed"
              : "Confirmation Required"}
          </span>
        </div>

        <div className="controls-row">
          <div className="field">
            <span>Flow-Cell Pathlength (mm) — Required for Beer–Lambert mg</span>
            <div className="segmented-pills">
              {[2, 5, 10].map((mm) => (
                <button
                  key={mm}
                  type="button"
                  className={`seg-pill ${
                    run.column.flow_cell_pathlength_mm === mm ? "is-active" : ""
                  }`}
                  onClick={() => void handlePathlengthChange(mm)}
                >
                  {mm} mm
                </button>
              ))}
              <button
                type="button"
                className={`seg-pill ${
                  !run.column.flow_cell_pathlength_mm ? "is-active" : ""
                }`}
                onClick={() => void handlePathlengthChange(null)}
              >
                Unset (Test Guard)
              </button>
            </div>
          </div>

          <label className="field">
            <span>Column Volume (CV mL)</span>
            <input
              type="number"
              step="0.5"
              min="0"
              placeholder="Unset"
              value={run.column.column_volume_ml ?? ""}
              onChange={(e) => void handleCvChange(e.target.value)}
              style={{ width: 120 }}
            />
          </label>

          <div className="field">
            <span>Construct (from pStash)</span>
            <div style={{ fontFamily: "var(--font-mono)", fontSize: 12, paddingTop: 5 }}>
              MW ={" "}
              {run.column.molecular_weight_da
                ? `${(run.column.molecular_weight_da / 1000).toFixed(1)} kDa`
                : "Unset"}{" "}
              · ε<sub>280</sub> ={" "}
              {run.column.extinction_coeff_m_inv_cm_inv
                ? `${run.column.extinction_coeff_m_inv_cm_inv.toLocaleString()} M⁻¹cm⁻¹`
                : "Unset"}
            </div>
          </div>
        </div>

        {guardError && (
          <div className="alert-banner alert-danger" style={{ marginTop: 10 }}>
            <strong>Hard Refusal Triggered:</strong> {guardError}
          </div>
        )}

        <div style={{ marginTop: 10 }}>
          <button
            type="button"
            className="btn btn-sm"
            onClick={() => setShowSecStds((v) => !v)}
          >
            {showSecStds ? "Hide SEC MW Standards" : "Edit SEC MW Standards"}
          </button>
          {showSecStds && (
            <div style={{ marginTop: 8, display: "flex", flexDirection: "column", gap: 6 }}>
              <label className="field">
                <span>Standards (one per line: Name, Elution Volume mL, MW kDa)</span>
                <textarea
                  rows={4}
                  value={secStdText}
                  onChange={(e) => setSecStdText(e.target.value)}
                />
              </label>
              <div className="controls-row">
                <button
                  type="button"
                  className="btn btn-sm btn-primary"
                  onClick={handleApplySecStandards}
                >
                  Apply Standards
                </button>
                {customSecStandards && (
                  <button
                    type="button"
                    className="btn btn-sm"
                    onClick={() => setCustomSecStandards(null)}
                  >
                    Clear Custom Standards
                  </button>
                )}
              </div>
            </div>
          )}
        </div>
      </div>

      {/* Live Beer-Lambert Yield, A260/A280 Purity & SEC Apparent Globular MW */}
      {poolReport && (
        <div className="metric-grid">
          <div className="metric-tile">
            <div className="metric-label">Beer–Lambert Pooled Protein Mass</div>
            <div className="metric-value">
              {poolReport.poolYield.protein_mass_mg.toFixed(2)} mg
            </div>
            <div className="metric-sub">
              Mean conc: {poolReport.poolYield.mean_concentration_mg_ml.toFixed(2)} mg/mL · Pool{" "}
              {poolReport.poolYield.pool_volume_ml.toFixed(1)} mL (
              {poolReport.poolYield.flow_cell_pathlength_mm} mm cell)
            </div>
          </div>

          {poolReport.a260A280 && (
            <div className="metric-tile">
              <div className="metric-label">Baseline-Subtracted A260 / A280</div>
              <div
                className="metric-value"
                style={{
                  color: poolReport.a260A280.nucleic_acid_contamination_flag
                    ? "var(--danger)"
                    : "var(--ok)",
                }}
              >
                {poolReport.a260A280.ratio.toFixed(2)}
              </div>
              <div className="metric-sub">
                {poolReport.a260A280.nucleic_acid_contamination_flag ? (
                  <span className="pill pill-danger">Nucleic-Acid Flag (&gt; 0.70)</span>
                ) : (
                  <span className="pill pill-ok">Pure Protein Range</span>
                )}
              </div>
            </div>
          )}

          {poolReport.secMw && (
            <div className="metric-tile">
              <div className="metric-label">{poolReport.secMw.label}</div>
              <div className="metric-value">
                {poolReport.secMw.apparent_mw_kda !== null &&
                poolReport.secMw.apparent_mw_kda !== undefined
                  ? `${poolReport.secMw.apparent_mw_kda.toFixed(1)} kDa`
                  : "Clamped"}
              </div>
              <div className="metric-sub">
                K<sub>av</sub> = {poolReport.secMw.kav.toFixed(3)} ·{" "}
                {poolReport.secMw.regime === "void_excluded_aggregate" ? (
                  <span className="pill pill-danger">Void / Excluded Aggregate</span>
                ) : poolReport.secMw.regime === "delayed_elution_matrix_interaction" ? (
                  <span className="pill pill-warn">Delayed Elution / Matrix Interaction</span>
                ) : (
                  <span className="pill pill-ok">Calibrated Globular</span>
                )}
              </div>
            </div>
          )}
        </div>
      )}

      {poolReport?.a260A280 && poolReport.a260A280.interference_warnings.length > 0 && (
        <div className="alert-banner alert-warn">
          <strong>Buffer UV Interference Advisory:</strong>
          {poolReport.a260A280.interference_warnings.map((w, idx) => (
            <div key={idx}>• {w}</div>
          ))}
        </div>
      )}

      {poolReport?.secMw && poolReport.secMw.warnings.length > 0 && (
        <div className="alert-banner alert-danger">
          {poolReport.secMw.warnings.map((w, idx) => (
            <div key={idx}>{w}</div>
          ))}
        </div>
      )}
    </>
  );
};
