import React, { useEffect, useMemo, useState } from "react";
import {
  ChromCanvas,
  PdaHeatmapCanvas,
  type CanvasTrace,
  type CanvasWindowHighlight,
  type DesktopSnapshotDto,
  type PdaHomogeneityResult,
} from "@chromsmith/ui";
import { analyzePdaHomogeneity, loadDemo } from "../ipc/client";

interface PdaLcMsViewProps {
  snapshot: DesktopSnapshotDto;
  onSnapshotUpdate: (snap: DesktopSnapshotDto) => void;
  darkMode: boolean;
}

const PEAK_PRESETS: { label: string; range: [number, number] }[] = [
  { label: "Peak 1: Saturated (>1.45 AU)", range: [3.0, 4.5] },
  { label: "Peak 2: Co-eluting Impurity", range: [5.5, 7.2] },
  { label: "Peak 3: Clean Reference", range: [8.0, 9.5] },
];

export const PdaLcMsView: React.FC<PdaLcMsViewProps> = ({
  snapshot,
  onSnapshotUpdate,
  darkMode,
}) => {
  const activeRun = snapshot.activeRun;
  const pdaChannel = activeRun?.channels.find((c) => c.pda != null) ?? null;
  const pda = pdaChannel?.pda ?? null;

  const [selectedWl, setSelectedWl] = useState(255);
  const [windowRange, setWindowRange] = useState<[number, number]>([3.0, 4.5]);
  const [homogeneity, setHomogeneity] = useState<PdaHomogeneityResult | null>(null);
  const [error, setError] = useState<string | null>(null);

  useEffect(() => {
    if (!pda) {
      setHomogeneity(null);
      return;
    }
    let cancelled = false;
    analyzePdaHomogeneity(windowRange[0], windowRange[1])
      .then((res) => {
        if (!cancelled) {
          setHomogeneity(res);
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
  }, [pda, windowRange[0], windowRange[1]]);

  const handleLoadPdaDemo = async () => {
    const snap = await loadDemo("pda_coeluting_saturation");
    onSnapshotUpdate(snap);
  };

  const slicedTraces: CanvasTrace[] = useMemo(() => {
    if (pda) {
      let bestIdx = 0;
      let bestDiff = Infinity;
      pda.wavelengths_nm.forEach((wl, idx) => {
        const d = Math.abs(wl - selectedWl);
        if (d < bestDiff) {
          bestDiff = d;
          bestIdx = idx;
        }
      });
      const actualWl = pda.wavelengths_nm[bestIdx];
      return [
        {
          id: "pda-slice",
          label: `Extracted UV ${actualWl.toFixed(0)} nm`,
          color: "#1f4e79",
          axis: "primary",
          unit: "AU",
          samples: pda.retention_times_min.map((t, i) => ({
            x: t,
            y: pda.absorbance_au[i]?.[bestIdx] ?? 0,
          })),
        },
      ];
    }
    if (activeRun && activeRun.modality === "lc_ms") {
      return activeRun.channels.map((ch, idx) => ({
        id: ch.id,
        label: ch.name,
        color: idx === 0 ? "#1f4e79" : "#b45309",
        axis: "primary" as const,
        unit: ch.y_unit,
        samples: ch.x.map((x, i) => ({ x, y: ch.y[i] })),
      }));
    }
    return [];
  }, [pda, selectedWl, activeRun]);

  const highlights: CanvasWindowHighlight[] = pda
    ? [
        {
          id: "pda-win",
          label: `Evaluated Window (${windowRange[0].toFixed(1)}–${windowRange[1].toFixed(1)} min)`,
          startX: windowRange[0],
          endX: windowRange[1],
          color: homogeneity?.saturation_guard_triggered
            ? "rgba(185, 28, 28, 0.14)"
            : homogeneity?.coeluting_impurity_suspected
              ? "rgba(180, 83, 9, 0.14)"
              : "rgba(21, 128, 61, 0.12)",
        },
      ]
    : [];

  if (!pda && activeRun?.modality !== "lc_ms") {
    return (
      <div className="card">
        <div className="card-header">
          <div className="card-title">Mode 4 — 3D PDA &amp; Streaming LC-MS (.mzML)</div>
          <button
            type="button"
            className="btn btn-primary"
            onClick={() => void handleLoadPdaDemo()}
          >
            Load PDA Co-eluting Saturation Demo
          </button>
        </div>
        <p style={{ color: "var(--ink-secondary)", margin: 0 }}>
          Load the 200–360 nm 3D PDA matrix demo or open an indexed <code>.mzML</code> /{" "}
          <code>.cdf</code> run streamed lazily via <code>osi-ms-core::IndexedMzmlReader</code>.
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
              {pda
                ? "Mode 4 — 3D PDA Wavelength × Time Heatmap & UV Slicer"
                : `LC-MS Streamed Run — ${activeRun?.title}`}
            </div>
            <div style={{ fontSize: 11.5, color: "var(--ink-muted)" }}>
              Click any wavelength row on the heatmap to slice the 1D UV trace below · Crimson
              regions exceed 1.2 AU Beer–Lambert linearity
            </div>
          </div>
          <div className="controls-row">
            <button
              type="button"
              className="btn btn-sm"
              onClick={() => void handleLoadPdaDemo()}
            >
              Reload PDA Demo
            </button>
          </div>
        </div>

        {pda && (
          <>
            <div className="controls-row" style={{ marginBottom: 10 }}>
              <div className="segmented-pills">
                {PEAK_PRESETS.map((p) => {
                  const active =
                    Math.abs(windowRange[0] - p.range[0]) < 0.05 &&
                    Math.abs(windowRange[1] - p.range[1]) < 0.05;
                  return (
                    <button
                      key={p.label}
                      type="button"
                      className={`seg-pill ${active ? "is-active" : ""}`}
                      onClick={() => setWindowRange(p.range)}
                    >
                      {p.label}
                    </button>
                  );
                })}
              </div>
              <label className="field" style={{ flexDirection: "row", alignItems: "center", gap: 8 }}>
                <span>Slice λ:</span>
                <input
                  type="range"
                  min={pda.wavelengths_nm[0]}
                  max={pda.wavelengths_nm[pda.wavelengths_nm.length - 1]}
                  step={5}
                  value={selectedWl}
                  onChange={(e) => setSelectedWl(Number(e.target.value))}
                />
                <strong style={{ fontFamily: "var(--font-mono)" }}>{selectedWl} nm</strong>
              </label>
            </div>

            <PdaHeatmapCanvas
              pda={pda}
              selectedWavelengthNm={selectedWl}
              selectedWindow={windowRange}
              onSelectWavelength={setSelectedWl}
              onSelectWindow={(a, b) => setWindowRange([a, b])}
              height={220}
              darkMode={darkMode}
            />
          </>
        )}

        <div style={{ marginTop: 12 }}>
          <ChromCanvas
            traces={slicedTraces}
            windowHighlights={highlights}
            xLabel="Retention Time (min)"
            primaryYLabel={pda ? `UV ${selectedWl} nm (AU)` : "Intensity (counts)"}
            height={250}
            darkMode={darkMode}
          />
        </div>
      </div>

      {error && <div className="alert-banner alert-danger">{error}</div>}

      {homogeneity && (
        <div className="card">
          <div className="card-header">
            <div className="card-title">{homogeneity.label}</div>
            {homogeneity.saturation_guard_triggered ? (
              <span className="pill pill-danger">
                ⚠ &gt; 1.2 AU Beer–Lambert Saturation ({homogeneity.max_absorbance_au.toFixed(2)}{" "}
                AU)
              </span>
            ) : homogeneity.coeluting_impurity_suspected ? (
              <span className="pill pill-warn">Co-Eluting Chromophore Impurity Suspected</span>
            ) : (
              <span className="pill pill-ok">Chromophore Homogeneous</span>
            )}
          </div>

          {homogeneity.saturation_guard_triggered && (
            <div className="alert-banner alert-danger" style={{ marginBottom: 10 }}>
              <strong>Beer–Lambert Saturation Guard (&gt; 1.2 AU):</strong> Apex absorbance reached{" "}
              <strong>{homogeneity.max_absorbance_au.toFixed(2)} AU</strong>. Detector
              nonlinearity invalidates spectral homogeneity — dilute and re-inject before claiming
              peak purity.
            </div>
          )}

          <div className="metric-grid" style={{ marginBottom: 10 }}>
            <div className="metric-tile">
              <div className="metric-label">Max Absorbance</div>
              <div
                className="metric-value"
                style={{
                  color: homogeneity.saturation_guard_triggered
                    ? "var(--danger)"
                    : "var(--ink-primary)",
                }}
              >
                {homogeneity.max_absorbance_au.toFixed(3)} AU
              </div>
              <div className="metric-sub">Apex RT: {homogeneity.apex_time_min.toFixed(2)} min</div>
            </div>
            <div className="metric-tile">
              <div className="metric-label">Min Cosine Similarity</div>
              <div className="metric-value">{homogeneity.min_similarity.toFixed(5)}</div>
              <div className="metric-sub">Threshold: ≥ 0.99500</div>
            </div>
            <div className="metric-tile">
              <div className="metric-label">Max Spectral Angle</div>
              <div className="metric-value">{homogeneity.max_spectral_angle_deg.toFixed(2)}°</div>
              <div className="metric-sub">
                Mean similarity: {homogeneity.mean_similarity.toFixed(5)}
              </div>
            </div>
          </div>

          <div className="alert-banner alert-info">
            <strong>Scientific Boundary:</strong> {homogeneity.permanent_caveat}
          </div>
        </div>
      )}
    </>
  );
};
