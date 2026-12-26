import React, { useEffect, useMemo, useState } from "react";
import {
  ChromCanvas,
  type CalibrationResult,
  type CalibrationWeighting,
  type CanvasTrace,
  type CanvasWindowHighlight,
  type ChromRun,
  type DesktopSnapshotDto,
  type SecStressOverlayResult,
} from "@chromsmith/ui";
import {
  analyzeSecOverlay,
  exportHandoff,
  fitWlsCalibration,
  getRun,
  loadDemo,
} from "../ipc/client";
import { DEFAULT_WLS_LEVELS } from "../ipc/browserDemoEngine";

interface SecBatchViewProps {
  snapshot: DesktopSnapshotDto;
  onSnapshotUpdate: (snap: DesktopSnapshotDto) => void;
  onOpenHandoff: (title: string, data: Record<string, unknown>, svg?: string) => void;
  darkMode: boolean;
}

const SEC_PALETTE = [
  "#1f4e79",
  "#2e7d32",
  "#0284c7",
  "#7c3aed",
  "#d97706",
  "#dc2626",
];

export const SecBatchView: React.FC<SecBatchViewProps> = ({
  snapshot,
  onSnapshotUpdate,
  onOpenHandoff,
  darkMode,
}) => {
  const [secResult, setSecResult] = useState<SecStressOverlayResult | null>(null);
  const [secRuns, setSecRuns] = useState<ChromRun[]>([]);
  const [weighting, setWeighting] = useState<CalibrationWeighting>("inv_x2");
  const [calibWls, setCalibWls] = useState<CalibrationResult | null>(null);
  const [calibOls, setCalibOls] = useState<CalibrationResult | null>(null);
  const [subtractBlankView, setSubtractBlankView] = useState(true);

  const secSummaries = snapshot.runs.filter(
    (r) => r.modality === "biologics_sec" && !r.isBlank
  );
  const blankSummary = snapshot.runs.find(
    (r) => r.modality === "biologics_sec" && r.isBlank
  );

  useEffect(() => {
    let cancelled = false;
    Promise.all([
      fitWlsCalibration(DEFAULT_WLS_LEVELS, weighting),
      fitWlsCalibration(DEFAULT_WLS_LEVELS, "ols"),
    ]).then(([w, o]) => {
      if (!cancelled) {
        setCalibWls(w);
        setCalibOls(o);
      }
    });
    return () => {
      cancelled = true;
    };
  }, [weighting]);

  useEffect(() => {
    if (secSummaries.length === 0) {
      setSecRuns([]);
      setSecResult(null);
      return;
    }
    let cancelled = false;
    Promise.all([
      Promise.all(secSummaries.map((s) => getRun(s.id))),
      blankSummary ? getRun(blankSummary.id) : Promise.resolve(null),
      analyzeSecOverlay(),
    ]).then(([loaded, blankRun, overlay]) => {
      if (!cancelled) {
        const clean = loaded.filter((r): r is ChromRun => r !== null);
        if (blankRun) clean.push(blankRun);
        setSecRuns(clean);
        setSecResult(overlay);
      }
    });
    return () => {
      cancelled = true;
    };
  }, [secSummaries.length, blankSummary?.id]);

  const handleLoadSecDemo = async () => {
    const snap = await loadDemo("igg_sec_6run_stress");
    onSnapshotUpdate(snap);
  };

  const handleSendSigCurve = async () => {
    const bundle = await exportHandoff("sigcurve");
    onOpenHandoff("OSI Handoff v2 → SigCurve (SEC Replicate Kinetics)", bundle);
  };

  const handleSendFigsmith = async () => {
    const bundle = await exportHandoff("figsmith", { figureKind: "sec" });
    onOpenHandoff(
      "OSI Handoff v2 → FigSmith (Biologics SEC Overlay)",
      bundle,
      typeof bundle.payload === "string" ? bundle.payload : undefined
    );
  };

  const blankY = useMemo(
    () => secRuns.find((r) => r.sample.is_blank)?.channels[0]?.y ?? null,
    [secRuns]
  );

  const traces: CanvasTrace[] = useMemo(() => {
    return secRuns
      .filter((r) => !r.sample.is_blank)
      .map((r, idx) => {
        const ch = r.channels[0];
        return {
          id: r.id,
          label: r.sample.timepoint_label ?? r.id,
          color: SEC_PALETTE[idx % SEC_PALETTE.length],
          axis: "primary" as const,
          unit: "AU",
          samples: ch.x.map((x, i) => ({
            x,
            y:
              subtractBlankView && blankY
                ? Math.max(0, ch.y[i] - (blankY[i] ?? 0))
                : ch.y[i],
          })),
        };
      });
  }, [secRuns, subtractBlankView, blankY]);

  const windows: CanvasWindowHighlight[] = [
    { id: "hmw", label: "HMW", startX: 5.5, endX: 7.3, color: "rgba(220, 38, 38, 0.08)" },
    { id: "mono", label: "Monomer", startX: 7.3, endX: 9.2, color: "rgba(31, 78, 121, 0.08)" },
    { id: "lmw", label: "LMW", startX: 9.2, endX: 11.2, color: "rgba(217, 119, 6, 0.08)" },
    {
      id: "excip",
      label: "Formulation Excipient Mask (His/PS80)",
      startX: 11.2,
      endX: 14.0,
      color: "rgba(100, 116, 139, 0.14)",
    },
  ];

  const flaggedRuns = secResult?.runs.filter((r) => r.insoluble_frit_loss_flag) ?? [];

  return (
    <>
      <div className="card">
        <div className="card-header">
          <div>
            <div className="card-title">
              Mode 3 — Biologics SEC Thermal Stress Overlay (6 Runs + Blank Mask)
            </div>
            <div style={{ fontSize: 11.5, color: "var(--ink-muted)" }}>
              Locked HMW / Monomer / LMW windows · Total Area Recovery (% vs. T0) column-frit
              precipitation guard
            </div>
          </div>
          <div className="controls-row">
            <button
              type="button"
              className="btn btn-sm"
              onClick={() => void handleLoadSecDemo()}
            >
              Load 6-Run IgG SEC Demo
            </button>
            <button
              type="button"
              className="btn btn-sm"
              disabled={!secResult}
              onClick={() => void handleSendSigCurve()}
            >
              Send Replicate Kinetics to SigCurve
            </button>
            <button
              type="button"
              className="btn btn-sm btn-primary"
              disabled={!secResult}
              onClick={() => void handleSendFigsmith()}
            >
              Send to FigSmith
            </button>
          </div>
        </div>

        {secResult ? (
          <>
            <div className="controls-row" style={{ marginBottom: 10 }}>
              <label style={{ display: "inline-flex", alignItems: "center", gap: 6, fontSize: 12 }}>
                <input
                  type="checkbox"
                  checked={subtractBlankView}
                  onChange={(e) => setSubtractBlankView(e.target.checked)}
                />
                Subtract Formulation Blank (20 mM Histidine + 0.02% PS80)
              </label>

              {flaggedRuns.length > 0 ? (
                <span className="pill pill-danger">
                  ⚠ Total Area Recovery Alert ({flaggedRuns[0].timepoint_label}:{" "}
                  {flaggedRuns[0].total_area_recovery_pct.toFixed(1)}% &lt; 90% — Insoluble Frit
                  Precipitation)
                </span>
              ) : (
                <span className="pill pill-ok">All Runs Recovery ≥ 90% vs. T0</span>
              )}
            </div>

            <ChromCanvas
              traces={traces}
              windowHighlights={windows}
              xLabel="Retention Time (min)"
              primaryYLabel="UV 280 nm (AU)"
              height={310}
              darkMode={darkMode}
            />

            <div style={{ marginTop: 12, overflowX: "auto" }}>
              <table className="data-table">
                <thead>
                  <tr>
                    <th>Timepoint</th>
                    <th>Bio Rep / Tech Inj</th>
                    <th>% HMW</th>
                    <th>% Monomer</th>
                    <th>% LMW</th>
                    <th>Total Area Recovery (% vs. T0)</th>
                    <th>Status</th>
                  </tr>
                </thead>
                <tbody>
                  {secResult.runs.map((m) => (
                    <tr
                      key={m.run_id}
                      className={m.insoluble_frit_loss_flag ? "is-flagged" : ""}
                    >
                      <td>{m.timepoint_label}</td>
                      <td>
                        {m.biological_replicate_id ?? "—"} / {m.technical_injection_id ?? "—"}
                      </td>
                      <td>{m.hmw_percent.toFixed(2)}%</td>
                      <td>{m.monomer_percent.toFixed(2)}%</td>
                      <td>{m.lmw_percent.toFixed(2)}%</td>
                      <td>
                        <strong>{m.total_area_recovery_pct.toFixed(1)}%</strong>
                      </td>
                      <td>
                        {m.insoluble_frit_loss_flag ? (
                          <span className="pill pill-danger">Frit Loss (&lt;90%)</span>
                        ) : (
                          <span className="pill pill-ok">OK</span>
                        )}
                      </td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>
          </>
        ) : (
          <p style={{ color: "var(--ink-secondary)", margin: 0 }}>
            Click <strong>Load 6-Run IgG SEC Demo</strong> to inspect formulation-blank masking,
            HMW/Monomer/LMW kinetics, and insoluble column-frit precipitation alerts.
          </p>
        )}
      </div>

      {/* WLS 1/x^2 vs OLS Calibration Curve Card */}
      <div className="card">
        <div className="card-header">
          <div>
            <div className="card-title">
              Heteroscedastic Bioanalytical Calibration — WLS (1/x²) vs. OLS + ICH Q2(R2) LOD/LOQ
            </div>
            <div style={{ fontSize: 11.5, color: "var(--ink-muted)" }}>
              6-point ISTD ratio series (0.5 – 1000 ng/mL, constant %RSD)
            </div>
          </div>
          <div className="segmented-pills">
            {(
              [
                ["inv_x2", "WLS 1/x² (Recommended)"],
                ["inv_x", "WLS 1/x"],
                ["ols", "OLS (Unweighted)"],
              ] as [CalibrationWeighting, string][]
            ).map(([w, label]) => (
              <button
                key={w}
                type="button"
                className={`seg-pill ${weighting === w ? "is-active" : ""}`}
                onClick={() => setWeighting(w)}
              >
                {label}
              </button>
            ))}
          </div>
        </div>

        {calibWls && calibOls && (
          <>
            <div className="metric-grid" style={{ marginBottom: 10 }}>
              <div className="metric-tile">
                <div className="metric-label">Weighted R² &amp; Slope</div>
                <div className="metric-value">{calibWls.r_squared_weighted.toFixed(5)}</div>
                <div className="metric-sub">
                  y = {calibWls.slope.toFixed(4)}x + {calibWls.intercept.toFixed(4)}
                </div>
              </div>
              <div className="metric-tile">
                <div className="metric-label">LOQ Level (0.5 ng/mL) Error</div>
                <div
                  className="metric-value"
                  style={{
                    color:
                      calibWls.lowest_level_abs_relative_error_pct < 10
                        ? "var(--ok)"
                        : "var(--danger)",
                  }}
                >
                  {calibWls.lowest_level_abs_relative_error_pct.toFixed(2)}%
                </div>
                <div className="metric-sub">
                  OLS LOQ error: {calibOls.lowest_level_abs_relative_error_pct.toFixed(1)}%
                </div>
              </div>
              <div className="metric-tile">
                <div className="metric-label">ICH Q2(R2) LOD / LOQ</div>
                <div className="metric-value">
                  {calibWls.lod.toFixed(2)} / {calibWls.loq.toFixed(2)}
                </div>
                <div className="metric-sub">ng/mL (3.3σ/S &amp; 10σ/S)</div>
              </div>
            </div>

            <div style={{ overflowX: "auto" }}>
              <table className="data-table">
                <thead>
                  <tr>
                    <th>Nominal (ng/mL)</th>
                    <th>Analyte / ISTD Ratio</th>
                    <th>Back-Calculated ({weighting})</th>
                    <th>Rel. Error % ({weighting})</th>
                    <th>OLS Rel. Error %</th>
                  </tr>
                </thead>
                <tbody>
                  {calibWls.point_residuals.map((pt, i) => (
                    <tr key={pt.nominal_concentration}>
                      <td>{pt.nominal_concentration.toFixed(1)}</td>
                      <td>{pt.response.toFixed(4)}</td>
                      <td>{pt.back_calculated_concentration.toFixed(3)}</td>
                      <td
                        style={{
                          color:
                            Math.abs(pt.relative_error_percent) <= 10
                              ? "var(--ok)"
                              : "var(--danger)",
                        }}
                      >
                        {pt.relative_error_percent >= 0 ? "+" : ""}
                        {pt.relative_error_percent.toFixed(2)}%
                      </td>
                      <td style={{ color: "var(--ink-muted)" }}>
                        {(calibOls.point_residuals[i]?.relative_error_percent ?? 0) >= 0
                          ? "+"
                          : ""}
                        {(calibOls.point_residuals[i]?.relative_error_percent ?? 0).toFixed(2)}%
                      </td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>
          </>
        )}
      </div>
    </>
  );
};
