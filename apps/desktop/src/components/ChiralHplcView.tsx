import React, { useEffect, useMemo, useState } from "react";
import {
  ChromCanvas,
  METHOD_CONVENTION_BADGES,
  type CanvasSkimOverlay,
  type CanvasTrace,
  type ChiralEeResult,
  type ChromRun,
  type DesktopSnapshotDto,
  type MethodConvention,
} from "@chromsmith/ui";
import {
  analyzeChiralEe,
  exportFigureDialog,
  exportHandoff,
  getRun,
  loadDemo,
  setConvention,
} from "../ipc/client";
import { AnalyticalPeakView } from "./AnalyticalPeakView";

interface ChiralHplcViewProps {
  snapshot: DesktopSnapshotDto;
  onSnapshotUpdate: (snap: DesktopSnapshotDto) => void;
  onOpenHandoff: (title: string, data: Record<string, unknown>, svg?: string) => void;
  autoTangentSkim: boolean;
  onAutoTangentSkimChange: (value: boolean) => void;
  darkMode: boolean;
}

const CONVENTIONS: MethodConvention[] = [
  "usp621_harmonized",
  "usp_legacy_tangent",
  "foley_dorsey_emg",
];

export const ChiralHplcView: React.FC<ChiralHplcViewProps> = ({
  snapshot,
  onSnapshotUpdate,
  onOpenHandoff,
  autoTangentSkim,
  onAutoTangentSkimChange,
  darkMode,
}) => {
  const [result, setResult] = useState<ChiralEeResult | null>(null);
  const [racemateRun, setRacemateRun] = useState<ChromRun | null>(null);
  const [sampleRun, setSampleRun] = useState<ChromRun | null>(null);
  const [error, setError] = useState<string | null>(null);
  const convention = snapshot.snapshot.convention;

  const hasChiralRuns = snapshot.runs.some((r) => r.modality === "chiral_hplc");
  const [subMode, setSubMode] = useState<"analytical" | "butterfly">(
    hasChiralRuns ? "butterfly" : "analytical"
  );

  useEffect(() => {
    if (snapshot.activeRun?.modality === "chiral_hplc") {
      setSubMode("butterfly");
    }
  }, [snapshot.activeRun?.id, snapshot.activeRun?.modality]);

  useEffect(() => {
    if (!hasChiralRuns) {
      setRacemateRun(null);
      setSampleRun(null);
      setResult(null);
      return;
    }
    let cancelled = false;
    const racSummary = snapshot.runs.find(
      (r) => r.modality === "chiral_hplc" && r.isRacemate
    );
    const samSummary = snapshot.runs.find(
      (r) => r.modality === "chiral_hplc" && !r.isRacemate
    );
    Promise.all([
      racSummary ? getRun(racSummary.id) : Promise.resolve(null),
      samSummary ? getRun(samSummary.id) : Promise.resolve(null),
      analyzeChiralEe(autoTangentSkim, convention),
    ])
      .then(([rac, sam, res]) => {
        if (!cancelled) {
          setRacemateRun(rac);
          setSampleRun(sam);
          setResult(res);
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
  }, [hasChiralRuns, snapshot.runs.length, autoTangentSkim, convention]);

  const handleLoadChiralDemo = async () => {
    const snap = await loadDemo("chiral_rider_butterfly");
    onSnapshotUpdate(snap);
  };

  const handleExportFigsmith = async () => {
    const bundle = await exportHandoff("figsmith", { figureKind: "chiral" });
    onOpenHandoff(
      "OSI Handoff v2 → FigSmith (Chiral Butterfly Panel)",
      bundle,
      typeof bundle.payload === "string" ? bundle.payload : undefined
    );
  };

  const handleExportPdf = async () => {
    try {
      await exportFigureDialog("chiral", "pdf", { autoTangentSkim });
    } catch (err) {
      setError(err instanceof Error ? err.message : String(err));
    }
  };

  const racTrace: CanvasTrace | undefined = useMemo(() => {
    const ch = racemateRun?.channels[0];
    if (!ch) return undefined;
    return {
      id: "racemate",
      label: "Racemate Reference (50.2:49.8)",
      color: "#64748b",
      axis: "primary",
      unit: "AU",
      samples: ch.x.map((x, i) => ({ x, y: ch.y[i] })),
    };
  }, [racemateRun]);

  const sampleTraces: CanvasTrace[] = useMemo(() => {
    const ch = sampleRun?.channels[0];
    if (!ch) return [];
    return [
      {
        id: "chiral-sample",
        label: "Enantioenriched Product (UV 254 nm)",
        color: "#1f4e79",
        axis: "primary",
        unit: "AU",
        samples: ch.x.map((x, i) => ({ x, y: ch.y[i] })),
      },
    ];
  }, [sampleRun]);

  const skimOverlays: CanvasSkimOverlay[] = useMemo(() => {
    if (!result) return [];
    const minor = result.sample_peaks[1];
    if (!minor) return [];
    return [
      {
        peakLabel: "Minor Enantiomer Rider",
        points: minor.skim_curve ?? [],
        dropX: minor.start_x,
        mode: autoTangentSkim ? "exponential_tangent_skim" : "perpendicular_drop",
      },
    ];
  }, [result, autoTangentSkim]);

  if (subMode === "analytical") {
    return (
      <>
        <div
          style={{
            display: "flex",
            justifyContent: "space-between",
            alignItems: "center",
            marginBottom: 10,
          }}
        >
          <div className="segmented-pills">
            <button
              type="button"
              className="seg-pill is-active"
              onClick={() => setSubMode("analytical")}
            >
              Interactive Peak &amp; Baseline Editor
            </button>
            <button
              type="button"
              className="seg-pill"
              onClick={() => setSubMode("butterfly")}
            >
              Chiral Butterfly Mirror
            </button>
          </div>
          {!hasChiralRuns && (
            <button
              type="button"
              className="btn btn-sm"
              onClick={() => void handleLoadChiralDemo()}
            >
              Load Chiral Rider Demo
            </button>
          )}
        </div>
        <AnalyticalPeakView
          snapshot={snapshot}
          onSnapshotUpdate={onSnapshotUpdate}
          darkMode={darkMode}
        />
      </>
    );
  }

  if (!hasChiralRuns) {
    return (
      <>
        <div className="segmented-pills" style={{ marginBottom: 10 }}>
          <button
            type="button"
            className="seg-pill"
            onClick={() => setSubMode("analytical")}
          >
            Interactive Peak &amp; Baseline Editor
          </button>
          <button
            type="button"
            className="seg-pill is-active"
            onClick={() => setSubMode("butterfly")}
          >
            Chiral Butterfly Mirror
          </button>
        </div>
        <div className="card">
          <div className="card-header">
            <div className="card-title">Chiral Enantiomer Butterfly Mirror</div>
            <button
              type="button"
              className="btn btn-primary"
              onClick={() => void handleLoadChiralDemo()}
            >
              Load Chiral Rider Butterfly Demo
            </button>
          </div>
          <p style={{ color: "var(--ink-secondary)", margin: 0 }}>
            Compare Exponential Tangent Skim vs. Perpendicular Drop on a paired racemate + 97.2% ee
            tailing enantiomer rider across USP &lt;621&gt; Harmonized, USP Legacy, and Foley-Dorsey
            EMG conventions.
          </p>
        </div>
      </>
    );
  }

  const eeDelta = result ? result.ee_percent - result.perp_drop_ee_percent : 0;

  return (
    <>
      <div className="segmented-pills" style={{ marginBottom: 10 }}>
        <button
          type="button"
          className="seg-pill"
          onClick={() => setSubMode("analytical")}
        >
          Interactive Peak &amp; Baseline Editor
        </button>
        <button
          type="button"
          className="seg-pill is-active"
          onClick={() => setSubMode("butterfly")}
        >
          Chiral Butterfly Mirror
        </button>
      </div>
      <div className="card">
        <div className="card-header">
          <div>
            <div className="card-title">Chiral Enantiomer Butterfly Mirror Viewport</div>
            <div style={{ fontSize: 11.5, color: "var(--ink-muted)" }}>
              {METHOD_CONVENTION_BADGES[convention]}
            </div>
          </div>
          <div className="controls-row">
            {result && (
              <span className={`pill ${result.certified ? "pill-ok" : "pill-warn"}`}>
                {result.certified
                  ? "Certified (Racemate Verified)"
                  : "Uncertified (Racemate / Rs < 1.5)"}
              </span>
            )}
            <button
              type="button"
              className="btn btn-sm"
              onClick={() => void handleLoadChiralDemo()}
            >
              Reload Demo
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
              onClick={() => void handleExportFigsmith()}
            >
              Send Butterfly to FigSmith
            </button>
          </div>
        </div>

        {/* Pharmacopeia Convention Pill + Tangent Skim vs Perpendicular Drop Toggle */}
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
          <div className="field">
            <span>Pharmacopeia Method Convention</span>
            <div className="segmented-pills">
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
          </div>

          <div className="field">
            <span>Rider Separation Mode</span>
            <div className="segmented-pills">
              <button
                type="button"
                className={`seg-pill ${autoTangentSkim ? "is-active" : ""}`}
                onClick={() => onAutoTangentSkimChange(true)}
              >
                Exponential Tangent Skim
              </button>
              <button
                type="button"
                className={`seg-pill ${!autoTangentSkim ? "is-active" : ""}`}
                onClick={() => onAutoTangentSkimChange(false)}
              >
                Perpendicular Drop
              </button>
            </div>
          </div>
        </div>

        {error && <div className="alert-banner alert-danger">{error}</div>}

        <ChromCanvas
          traces={sampleTraces}
          butterflyMode={true}
          butterflyTopTrace={racTrace}
          skimOverlays={skimOverlays}
          xLabel="Retention Time (min)"
          primaryYLabel="UV 254 nm (AU)"
          height={370}
          darkMode={darkMode}
        />
      </div>

      {result && (
        <>
          <div className="metric-grid">
            <div className="metric-tile">
              <div className="metric-label">Reported Enantiomeric Excess (%ee)</div>
              <div className="metric-value">{result.ee_percent.toFixed(2)}%</div>
              <div className="metric-sub">
                er = {result.er_major_percent.toFixed(2)} : {result.er_minor_percent.toFixed(2)}
              </div>
            </div>

            <div className="metric-tile">
              <div className="metric-label">Perpendicular Drop Comparison</div>
              <div className="metric-value" style={{ color: "var(--warn)" }}>
                {result.perp_drop_ee_percent.toFixed(2)}%
              </div>
              <div className="metric-sub">
                Δ vs. Skim:{" "}
                <strong>
                  {eeDelta >= 0 ? "+" : ""}
                  {eeDelta.toFixed(2)}% ee
                </strong>
              </div>
            </div>

            <div className="metric-tile">
              <div className="metric-label">Resolution (R<sub>s</sub>)</div>
              <div className="metric-value">{result.resolution_rs.toFixed(2)}</div>
              <div className="metric-sub">
                Racemate R<sub>s</sub>: {result.racemate_resolution_rs?.toFixed(2) ?? "—"} ·
                Racemate ee: {result.racemate_ee_percent?.toFixed(2) ?? "—"}%
              </div>
            </div>

            <div className="metric-tile">
              <div className="metric-label">Major Plates (N) &amp; Asymmetry</div>
              <div className="metric-value">
                {Math.round(result.sample_peaks[0]?.theoretical_plates_n ?? 0).toLocaleString()}
              </div>
              <div className="metric-sub">
                T@5% = {(result.sample_peaks[0]?.tailing_factor_5pct ?? 0).toFixed(2)} · As@10% ={" "}
                {(result.sample_peaks[0]?.asymmetry_10pct ?? 0).toFixed(2)}
              </div>
            </div>
          </div>

          {result.warnings.length > 0 && (
            <div
              className={`alert-banner ${autoTangentSkim ? "alert-ok" : "alert-warn"}`}
            >
              {result.warnings.map((w, i) => (
                <div key={i}>{w}</div>
              ))}
            </div>
          )}
        </>
      )}
    </>
  );
};
