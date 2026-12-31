import React, { useCallback, useEffect, useState } from "react";
import {
  type CalibrationWeighting,
  type DesktopSnapshotDto,
  type InjectionRole,
  type ProcessingMethod,
  type SequenceBatchReport,
  type SequenceInjectionRow,
} from "@chromsmith/ui";
import {
  evaluateSequenceBatch,
  exportSequenceReportDialog,
  getDefaultSequenceBundle,
  loadDemo,
  loadMethodDialog,
  pickAndOpenFiles,
  saveMethodDialog,
} from "../ipc/client";

interface SequenceBatchViewProps {
  snapshot: DesktopSnapshotDto;
  onSnapshotUpdate: (snap: DesktopSnapshotDto) => void;
  darkMode: boolean;
}

const ROLES: InjectionRole[] = [
  "blank",
  "calibrant",
  "qc",
  "unknown",
  "system_suitability",
];

export const SequenceBatchView: React.FC<SequenceBatchViewProps> = ({
  snapshot,
  onSnapshotUpdate,
}) => {
  const [method, setMethod] = useState<ProcessingMethod | null>(null);
  const [rows, setRows] = useState<SequenceInjectionRow[]>([]);
  const [report, setReport] = useState<SequenceBatchReport | null>(null);
  const [error, setError] = useState<string | null>(null);
  const [notice, setNotice] = useState<string | null>(null);

  const loadDefaultBundle = useCallback(async () => {
    try {
      const b = await getDefaultSequenceBundle();
      setMethod(b.method);
      setRows(b.rows);
      setError(null);
    } catch (err) {
      setError(err instanceof Error ? err.message : String(err));
    }
  }, []);

  useEffect(() => {
    void loadDefaultBundle();
  }, [snapshot.runs.length, loadDefaultBundle]);

  useEffect(() => {
    if (!method || rows.length === 0) {
      setReport(null);
      return;
    }
    let cancelled = false;
    evaluateSequenceBatch(method, rows)
      .then((rep) => {
        if (!cancelled) {
          setReport(rep);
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
  }, [method, rows, snapshot.snapshot.integration_overrides]);

  const handleLoadSequenceDemo = async () => {
    const snap = await loadDemo("analytical_sequence_batch");
    onSnapshotUpdate(snap);
    const b = await getDefaultSequenceBundle();
    setMethod(b.method);
    setRows(b.rows);
    setNotice("Loaded 12-injection analytical HPLC-UV + ISTD sequence batch demo.");
  };

  const handleOpenMultiFiles = async () => {
    try {
      const snap = await pickAndOpenFiles();
      if (snap) {
        onSnapshotUpdate(snap);
        setNotice(`Workspace now holds ${snap.runs.length} runs.`);
      }
    } catch (err) {
      setError(err instanceof Error ? err.message : String(err));
    }
  };

  const handleSaveMethod = async () => {
    if (!method) return;
    try {
      const path = await saveMethodDialog(method);
      if (path) setNotice(`Saved method: ${path}`);
    } catch (err) {
      setError(err instanceof Error ? err.message : String(err));
    }
  };

  const handleLoadMethod = async () => {
    try {
      const loaded = await loadMethodDialog();
      if (loaded) {
        setMethod(loaded);
        setNotice(`Loaded processing method: ${loaded.name}`);
      }
    } catch (err) {
      setError(err instanceof Error ? err.message : String(err));
    }
  };

  const handleExport = async (format: "csv" | "json" | "pdf") => {
    if (!method || rows.length === 0) return;
    try {
      const saved = await exportSequenceReportDialog(method, rows, format);
      if (saved) setNotice(`Exported ${format.toUpperCase()} report: ${saved}`);
    } catch (err) {
      setError(err instanceof Error ? err.message : String(err));
    }
  };

  const updateRow = (idx: number, patch: Partial<SequenceInjectionRow>) => {
    setRows((prev) => prev.map((r, i) => (i === idx ? { ...r, ...patch } : r)));
  };

  const updateTarget = (
    idx: number,
    patch: Partial<ProcessingMethod["targets"][number]>
  ) => {
    setMethod((prev) =>
      prev
        ? {
            ...prev,
            targets: prev.targets.map((t, i) => (i === idx ? { ...t, ...patch } : t)),
          }
        : prev
    );
  };

  return (
    <>
      <div className="card">
        <div className="card-header">
          <div>
            <div className="card-title">
              Mode 3 — Multi-Injection Sequence Batch &amp; Processing Methods
            </div>
            <div style={{ fontSize: 11.5, color: "var(--ink-muted)" }}>
              Calibrants + QCs (±15% / LLOQ ±20%) + Blanks (carryover &lt; 20% LLOQ) + Unknowns
              with dilution &amp; ISTD correction
            </div>
          </div>
          <div className="controls-row">
            {report && (
              <span className={`pill ${report.overall_passed ? "pill-ok" : "pill-danger"}`}>
                {report.overall_passed ? "Batch PASS" : "Batch ALERT / FAIL"}
              </span>
            )}
            <button
              type="button"
              className="btn btn-sm"
              onClick={() => void handleOpenMultiFiles()}
            >
              Open Files…
            </button>
            <button
              type="button"
              className="btn btn-sm btn-primary"
              onClick={() => void handleLoadSequenceDemo()}
            >
              Load 12-Inj Sequence Demo
            </button>
          </div>
        </div>

        <div className="controls-row" style={{ marginBottom: 8 }}>
          <button type="button" className="btn btn-sm" onClick={() => void handleLoadMethod()}>
            Load .chrommethod.json
          </button>
          <button
            type="button"
            className="btn btn-sm"
            disabled={!method}
            onClick={() => void handleSaveMethod()}
          >
            Save .chrommethod.json
          </button>
          <button
            type="button"
            className="btn btn-sm"
            disabled={!report}
            onClick={() => void handleExport("csv")}
          >
            Export CSV
          </button>
          <button
            type="button"
            className="btn btn-sm"
            disabled={!report}
            onClick={() => void handleExport("json")}
          >
            Export JSON
          </button>
          <button
            type="button"
            className="btn btn-sm btn-primary"
            disabled={!report}
            onClick={() => void handleExport("pdf")}
          >
            Export Vector PDF
          </button>
        </div>

        {notice && <div className="alert-banner alert-ok" style={{ marginBottom: 8 }}>{notice}</div>}
        {error && <div className="alert-banner alert-danger" style={{ marginBottom: 8 }}>{error}</div>}
      </div>

      {/* Editable Processing Method Card */}
      {method && (
        <div className="card">
          <div className="card-header">
            <div className="card-title">Processing Method — {method.name}</div>
            <span className="pill">{method.format_version}</span>
          </div>

          <div
            style={{
              display: "grid",
              gridTemplateColumns: "repeat(auto-fit, minmax(150px, 1fr))",
              gap: 10,
              marginBottom: 10,
            }}
          >
            <label className="field">
              <span>Method Name</span>
              <input
                type="text"
                value={method.name}
                onChange={(e) => setMethod({ ...method, name: e.target.value })}
              />
            </label>
            <label className="field">
              <span>Calibration Weighting</span>
              <select
                value={method.calibration_weighting}
                onChange={(e) =>
                  setMethod({
                    ...method,
                    calibration_weighting: e.target.value as CalibrationWeighting,
                  })
                }
              >
                <option value="inv_x2">1 / x² (Bioanalytical WLS)</option>
                <option value="inv_x">1 / x (WLS)</option>
                <option value="ols">OLS (Unweighted)</option>
              </select>
            </label>
            <label className="field">
              <span>QC Tol (±%)</span>
              <input
                type="number"
                step="0.5"
                value={method.qc_acceptance_pct}
                onChange={(e) =>
                  setMethod({
                    ...method,
                    qc_acceptance_pct: Math.max(0.5, Number(e.target.value) || 15),
                  })
                }
              />
            </label>
            <label className="field">
              <span>LLOQ Tol (±%)</span>
              <input
                type="number"
                step="0.5"
                value={method.lloq_acceptance_pct}
                onChange={(e) =>
                  setMethod({
                    ...method,
                    lloq_acceptance_pct: Math.max(0.5, Number(e.target.value) || 20),
                  })
                }
              />
            </label>
            <label className="field">
              <span>Max Carryover (% LLOQ)</span>
              <input
                type="number"
                step="1"
                value={method.max_carryover_pct_of_lloq}
                onChange={(e) =>
                  setMethod({
                    ...method,
                    max_carryover_pct_of_lloq: Math.max(0, Number(e.target.value) || 20),
                  })
                }
              />
            </label>
          </div>

          <div style={{ overflowX: "auto" }}>
            <table className="data-table">
              <thead>
                <tr>
                  <th>Target Compound</th>
                  <th>Expected RT (min)</th>
                  <th>RT Tol (±min)</th>
                  <th>ISTD?</th>
                  <th>Ref ISTD</th>
                  <th>Unit</th>
                </tr>
              </thead>
              <tbody>
                {method.targets.map((t, idx) => (
                  <tr key={idx}>
                    <td>
                      <input
                        type="text"
                        value={t.name}
                        style={{ width: 130, fontSize: 11.5 }}
                        onChange={(e) => updateTarget(idx, { name: e.target.value })}
                      />
                    </td>
                    <td>
                      <input
                        type="number"
                        step="0.05"
                        value={t.expected_rt_min}
                        style={{ width: 80, fontSize: 11.5 }}
                        onChange={(e) =>
                          updateTarget(idx, {
                            expected_rt_min: Number(e.target.value) || 0,
                          })
                        }
                      />
                    </td>
                    <td>
                      <input
                        type="number"
                        step="0.05"
                        value={t.rt_tolerance_min}
                        style={{ width: 70, fontSize: 11.5 }}
                        onChange={(e) =>
                          updateTarget(idx, {
                            rt_tolerance_min: Math.max(0.01, Number(e.target.value) || 0.25),
                          })
                        }
                      />
                    </td>
                    <td>{t.is_istd ? "ISTD" : "Analyte"}</td>
                    <td>{t.istd_name ?? "—"}</td>
                    <td>{t.concentration_unit}</td>
                  </tr>
                ))}
              </tbody>
            </table>
          </div>
        </div>
      )}

      {/* Calibration Summary Cards */}
      {report &&
        report.calibrations.map((cal) => (
          <div key={cal.compound_name} className="card">
            <div className="card-header">
              <div className="card-title">
                Calibration &amp; Carryover — {cal.compound_name}
                {cal.istd_name ? ` (ISTD: ${cal.istd_name})` : ""}
              </div>
              <span className={`pill ${cal.carryover_passed ? "pill-ok" : "pill-danger"}`}>
                Blank Carryover:{" "}
                {cal.max_blank_carryover_pct_of_lloq != null
                  ? `${cal.max_blank_carryover_pct_of_lloq.toFixed(1)}% of LLOQ`
                  : "N/A"}
              </span>
            </div>
            {cal.calibration && (
              <div className="metric-grid">
                <div className="metric-tile">
                  <div className="metric-label">Weighted R²</div>
                  <div className="metric-value">
                    {cal.calibration.r_squared_weighted.toFixed(5)}
                  </div>
                  <div className="metric-sub">Scheme: {cal.calibration.weighting}</div>
                </div>
                <div className="metric-tile">
                  <div className="metric-label">Slope / Intercept</div>
                  <div className="metric-value">{cal.calibration.slope.toFixed(5)}</div>
                  <div className="metric-sub">b = {cal.calibration.intercept.toFixed(5)}</div>
                </div>
                <div className="metric-tile">
                  <div className="metric-label">ICH Q2(R2) LOD / LOQ</div>
                  <div className="metric-value">
                    {cal.calibration.lod.toFixed(3)} {cal.concentration_unit}
                  </div>
                  <div className="metric-sub">
                    LOQ = {cal.calibration.loq.toFixed(3)} {cal.concentration_unit}
                  </div>
                </div>
                <div className="metric-tile">
                  <div className="metric-label">Max / LLOQ |Err|</div>
                  <div className="metric-value">
                    {cal.calibration.max_abs_relative_error_pct.toFixed(2)}%
                  </div>
                  <div className="metric-sub">
                    Lowest lvl: {cal.calibration.lowest_level_abs_relative_error_pct.toFixed(2)}%
                  </div>
                </div>
              </div>
            )}
            {cal.warnings.length > 0 && (
              <div className="alert-banner alert-warn" style={{ marginTop: 8 }}>
                {cal.warnings.join(" ")}
              </div>
            )}
          </div>
        ))}

      {/* Editable Sequence Injection Table */}
      <div className="card">
        <div className="card-header">
          <div className="card-title">Sequence Injection Table ({rows.length} injections)</div>
        </div>
        <div style={{ overflowX: "auto" }}>
          <table className="data-table">
            <thead>
              <tr>
                <th>On</th>
                <th>Sample Name</th>
                <th>Role</th>
                <th>Nominal</th>
                <th>Dil</th>
                <th>LLOQ</th>
                <th>RT (ΔRT)</th>
                <th>Area</th>
                <th>Resp (A/IS)</th>
                <th>Back-Calc</th>
                <th>Dil-Corr</th>
                <th>Acc %</th>
                <th>Status</th>
              </tr>
            </thead>
            <tbody>
              {rows.map((row, idx) => {
                const resRow = report?.rows[idx];
                const m = resRow?.measurements[0];
                return (
                  <tr key={row.run_id}>
                    <td>
                      <input
                        type="checkbox"
                        checked={row.enabled}
                        onChange={(e) => updateRow(idx, { enabled: e.target.checked })}
                      />
                    </td>
                    <td style={{ fontWeight: 600 }}>
                      {row.sample_name}
                      {resRow?.manual_override_applied && (
                        <span style={{ color: "var(--warn)", marginLeft: 4 }} title="Manual override">*</span>
                      )}
                    </td>
                    <td>
                      <select
                        value={row.role}
                        style={{ fontSize: 11, padding: "2px 4px" }}
                        onChange={(e) =>
                          updateRow(idx, { role: e.target.value as InjectionRole })
                        }
                      >
                        {ROLES.map((r) => (
                          <option key={r} value={r}>
                            {r}
                          </option>
                        ))}
                      </select>
                    </td>
                    <td>
                      <input
                        type="number"
                        step="0.5"
                        value={row.nominal_conc ?? ""}
                        placeholder="—"
                        style={{ width: 64, fontSize: 11 }}
                        onChange={(e) =>
                          updateRow(idx, {
                            nominal_conc:
                              e.target.value === "" ? null : Number(e.target.value),
                          })
                        }
                      />
                    </td>
                    <td>
                      <input
                        type="number"
                        step="1"
                        min="0.1"
                        value={row.dilution_factor}
                        style={{ width: 48, fontSize: 11 }}
                        onChange={(e) =>
                          updateRow(idx, {
                            dilution_factor: Math.max(0.01, Number(e.target.value) || 1),
                          })
                        }
                      />
                    </td>
                    <td>
                      <input
                        type="checkbox"
                        checked={row.is_lloq}
                        onChange={(e) => updateRow(idx, { is_lloq: e.target.checked })}
                      />
                    </td>
                    <td>
                      {m?.observed_rt_min != null
                        ? `${m.observed_rt_min.toFixed(2)} (${(m.rt_shift_min ?? 0) >= 0 ? "+" : ""}${(m.rt_shift_min ?? 0).toFixed(2)})`
                        : "—"}
                    </td>
                    <td>{m?.area != null ? m.area.toFixed(5) : "—"}</td>
                    <td>{m?.response != null ? m.response.toFixed(4) : "—"}</td>
                    <td>{m?.raw_conc != null ? m.raw_conc.toFixed(2) : "—"}</td>
                    <td style={{ fontWeight: 600 }}>
                      {m?.dilution_corrected_conc != null
                        ? m.dilution_corrected_conc.toFixed(2)
                        : "—"}
                    </td>
                    <td>{m?.accuracy_pct != null ? `${m.accuracy_pct.toFixed(1)}%` : "—"}</td>
                    <td>
                      {m ? (
                        <span className={`pill ${m.passed ? "pill-ok" : "pill-danger"}`}>
                          {m.passed ? "PASS" : m.status_note}
                        </span>
                      ) : (
                        "—"
                      )}
                    </td>
                  </tr>
                );
              })}
            </tbody>
          </table>
        </div>
      </div>

      {/* Group Precision / %RSD Summary */}
      {report && report.group_summaries.length > 0 && (
        <div className="card">
          <div className="card-header">
            <div className="card-title">Replicate Precision &amp; Accuracy Summary (%RSD)</div>
          </div>
          <div style={{ overflowX: "auto" }}>
            <table className="data-table">
              <thead>
                <tr>
                  <th>Group</th>
                  <th>Compound</th>
                  <th>N</th>
                  <th>Mean Conc</th>
                  <th>SD</th>
                  <th>%RSD</th>
                  <th>Mean Acc %</th>
                  <th>Pass / Fail</th>
                </tr>
              </thead>
              <tbody>
                {report.group_summaries.map((g) => (
                  <tr key={`${g.group_label}-${g.compound_name}`}>
                    <td style={{ fontWeight: 600 }}>{g.group_label}</td>
                    <td>{g.compound_name}</td>
                    <td>{g.n}</td>
                    <td>{g.mean_conc != null ? g.mean_conc.toFixed(3) : "—"}</td>
                    <td>{g.sd_conc != null ? g.sd_conc.toFixed(3) : "—"}</td>
                    <td>{g.rsd_pct != null ? `${g.rsd_pct.toFixed(2)}%` : "—"}</td>
                    <td>{g.mean_accuracy_pct != null ? `${g.mean_accuracy_pct.toFixed(1)}%` : "—"}</td>
                    <td>
                      <span className={`pill ${g.group_passed ? "pill-ok" : "pill-danger"}`}>
                        {g.passed_count}/{g.n} PASS
                      </span>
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
