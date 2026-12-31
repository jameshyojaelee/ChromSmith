import React, { useEffect, useMemo, useState } from "react";
import {
  ChromCanvas,
  MsSpectrumCanvas,
  PdaHeatmapCanvas,
  type CanvasTrace,
  type CanvasWindowHighlight,
  type DesktopSnapshotDto,
  type FormulaAdductReport,
  type MsScanHeader,
  type MsSpectrumView,
  type PdaHomogeneityResult,
} from "@chromsmith/ui";
import {
  analyzeFormulaAdducts,
  analyzePdaHomogeneity,
  extractEic,
  listMsScans,
  loadDemo,
  readMsSpectrum,
} from "../ipc/client";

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
  const [scans, setScans] = useState<MsScanHeader[]>([]);
  const [scanFilter, setScanFilter] = useState<"all" | "ms1" | "ms2">("all");
  const [activeScanIndex, setActiveScanIndex] = useState<number | null>(null);
  const [activeSpectrum, setActiveSpectrum] = useState<MsSpectrumView | null>(null);
  const [eicMzInput, setEicMzInput] = useState("195.0877");
  const [eicPpmInput, setEicPpmInput] = useState("10");
  const [formulaInput, setFormulaInput] = useState("C8H10N4O2");
  const [selectedAdduct, setSelectedAdduct] = useState("[M+H]+");
  const [formulaReport, setFormulaReport] = useState<FormulaAdductReport | null>(null);
  const [error, setError] = useState<string | null>(null);
  const [notice, setNotice] = useState<string | null>(null);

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

  // Load MS1/MS2 scan index whenever active run changes
  useEffect(() => {
    if (!activeRun) {
      setScans([]);
      setActiveScanIndex(null);
      setActiveSpectrum(null);
      return;
    }
    let cancelled = false;
    listMsScans(activeRun.id)
      .then((hdrs) => {
        if (!cancelled) {
          setScans(hdrs);
          setActiveScanIndex(hdrs.length > 0 ? hdrs[0].index : null);
        }
      })
      .catch(() => {
        if (!cancelled) {
          setScans([]);
          setActiveScanIndex(null);
          setActiveSpectrum(null);
        }
      });
    return () => {
      cancelled = true;
    };
  }, [activeRun?.id]);

  // Read active MS spectrum whenever scan index changes
  useEffect(() => {
    if (!activeRun || activeScanIndex === null) {
      setActiveSpectrum(null);
      return;
    }
    let cancelled = false;
    readMsSpectrum(activeRun.id, activeScanIndex, 8000)
      .then((spec) => {
        if (!cancelled) {
          setActiveSpectrum(spec);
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
  }, [activeRun?.id, activeScanIndex]);

  // Live exact-mass adduct & HRMS isotope envelope match
  useEffect(() => {
    if (!formulaInput.trim()) {
      setFormulaReport(null);
      return;
    }
    const tol = Math.max(0.1, Number(eicPpmInput) || 10);
    let cancelled = false;
    analyzeFormulaAdducts({
      formula: formulaInput.trim(),
      adductName: selectedAdduct,
      runId: activeSpectrum ? activeRun?.id : undefined,
      scanIndex: activeSpectrum ? activeSpectrum.header.index : undefined,
      tolPpm: tol,
    })
      .then((rep) => {
        if (!cancelled) setFormulaReport(rep);
      })
      .catch(() => {
        if (!cancelled) setFormulaReport(null);
      });
    return () => {
      cancelled = true;
    };
  }, [formulaInput, selectedAdduct, eicPpmInput, activeRun?.id, activeSpectrum?.header.index]);

  const handleLoadPdaDemo = async () => {
    const snap = await loadDemo("pda_coeluting_saturation");
    onSnapshotUpdate(snap);
    setNotice("Loaded 3D PDA + Caffeine/Theobromine HRMS MS1/MS2 demo.");
  };

  const handleExtractEic = async (targetMz?: number) => {
    if (!activeRun) return;
    const mz = targetMz ?? Number(eicMzInput);
    const ppm = Number(eicPpmInput);
    if (!Number.isFinite(mz) || mz <= 0 || !Number.isFinite(ppm) || ppm <= 0) {
      setError("Enter valid positive m/z and ppm tolerance.");
      return;
    }
    try {
      const nextSnap = await extractEic(activeRun.id, mz, ppm);
      onSnapshotUpdate(nextSnap);
      setEicMzInput(mz.toFixed(4));
      setNotice(`Extracted EIC m/z ${mz.toFixed(4)} ± ${ppm.toFixed(1)} ppm onto chromatogram.`);
      setError(null);
    } catch (err) {
      setError(err instanceof Error ? err.message : String(err));
    }
  };

  const handleChromClickX = (rt: number) => {
    if (scans.length === 0) return;
    const pool = scans.filter((s) => s.ms_level === 1);
    const list = pool.length > 0 ? pool : scans;
    let best = list[0];
    let bestDist = Math.abs(best.retention_time_min - rt);
    for (const s of list) {
      const d = Math.abs(s.retention_time_min - rt);
      if (d < bestDist) {
        best = s;
        bestDist = d;
      }
    }
    setActiveScanIndex(best.index);
  };

  const filteredScans = useMemo(() => {
    if (scanFilter === "ms1") return scans.filter((s) => s.ms_level === 1);
    if (scanFilter === "ms2") return scans.filter((s) => s.ms_level >= 2);
    return scans;
  }, [scans, scanFilter]);

  const linkedMs2 = useMemo(() => {
    if (!activeSpectrum || activeSpectrum.header.ms_level !== 1) return [];
    const rt = activeSpectrum.header.retention_time_min;
    return scans
      .filter((s) => s.ms_level >= 2 && Math.abs(s.retention_time_min - rt) <= 0.25)
      .slice(0, 8);
  }, [activeSpectrum, scans]);

  const slicedTraces: CanvasTrace[] = useMemo(() => {
    const out: CanvasTrace[] = [];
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
      out.push({
        id: "pda-slice",
        label: `Extracted UV ${actualWl.toFixed(0)} nm`,
        color: "#1f4e79",
        axis: "primary",
        unit: pda.intensity_unit ?? "AU",
        samples: pda.retention_times_min.map((t, i) => ({
          x: t,
          y: pda.absorbance_au[i]?.[bestIdx] ?? 0,
        })),
      });
    }
    if (activeRun) {
      const eicPalette = ["#b45309", "#0891b2", "#7c3aed", "#15803d", "#dc2626"];
      let eicIdx = 0;
      for (const ch of activeRun.channels) {
        if (ch.kind.type === "eic") {
          out.push({
            id: ch.id,
            label: ch.name,
            color: eicPalette[eicIdx++ % eicPalette.length],
            axis: pda ? "secondary" : "primary",
            unit: ch.y_unit,
            samples: ch.x.map((x, i) => ({ x, y: ch.y[i] })),
          });
        } else if (!pda && activeRun.modality === "lc_ms") {
          out.push({
            id: ch.id,
            label: ch.name,
            color: ch.id.toLowerCase().includes("bpc") ? "#b45309" : "#1f4e79",
            axis: "primary",
            unit: ch.y_unit,
            samples: ch.x.map((x, i) => ({ x, y: ch.y[i] })),
          });
        }
      }
    }
    return out;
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

  if (!pda && activeRun?.modality !== "lc_ms" && scans.length === 0) {
    return (
      <div className="card">
        <div className="card-header">
          <div className="card-title">Mode 5 — 3D PDA &amp; Streaming LC-MS (.mzML)</div>
          <button
            type="button"
            className="btn btn-primary"
            onClick={() => void handleLoadPdaDemo()}
          >
            Load PDA + HRMS MS1/MS2 Demo
          </button>
        </div>
        <p style={{ color: "var(--ink-secondary)", margin: 0 }}>
          Inspect 3D PDA heatmaps, stream indexed/Zstd <code>.mzML</code> MS1 &amp; MS2 spectra,
          build dynamic EICs (<code>m/z ± ppm</code>), and verify exact-mass adduct &amp; isotope
          envelopes.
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
                ? "Mode 5 — 3D PDA Heatmap, UV Slicer & HRMS LC-MS"
                : `LC-MS Streamed Run — ${activeRun?.title}`}
            </div>
            <div style={{ fontSize: 11.5, color: "var(--ink-muted)" }}>
              Click the chromatogram to jump to the nearest MS1 scan · Zstd{" "}
              <code>MS:1003780..3785</code> &amp; Numpress supported natively
            </div>
          </div>
          <button
            type="button"
            className="btn btn-sm"
            onClick={() => void handleLoadPdaDemo()}
          >
            Load PDA + MS Demo
          </button>
        </div>

        {notice && <div className="alert-banner alert-ok" style={{ marginBottom: 8 }}>{notice}</div>}
        {error && <div className="alert-banner alert-danger" style={{ marginBottom: 8 }}>{error}</div>}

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
              height={200}
              darkMode={darkMode}
            />
          </>
        )}

        <div style={{ marginTop: 10 }}>
          <ChromCanvas
            traces={slicedTraces}
            windowHighlights={highlights}
            cursorX={activeSpectrum?.header.retention_time_min ?? null}
            onClickX={handleChromClickX}
            xLabel="Retention Time (min)"
            primaryYLabel={pda ? `UV ${selectedWl} nm (${pda.intensity_unit ?? "AU"})` : "Intensity (counts)"}
            secondaryYLabel={pda && slicedTraces.some((t) => t.axis === "secondary") ? "EIC (counts)" : undefined}
            height={230}
            darkMode={darkMode}
          />
        </div>
      </div>

      {/* MS1/MS2 Spectrum Inspector + Dynamic EIC Builder */}
      {scans.length > 0 && (
        <div className="card">
          <div className="card-header">
            <div>
              <div className="card-title">MS1 / MS2 Spectrum Inspector ({scans.length} scans)</div>
              <div style={{ fontSize: 11.5, color: "var(--ink-muted)" }}>
                {activeSpectrum?.header.precursor_mz != null
                  ? `Precursor m/z ${activeSpectrum.header.precursor_mz.toFixed(4)} · CE ${activeSpectrum.header.collision_energy_ev ?? "—"} eV`
                  : "MS1 survey spectrum"}
              </div>
            </div>
            <div className="controls-row">
              <div className="segmented-pills">
                {(["all", "ms1", "ms2"] as const).map((f) => (
                  <button
                    key={f}
                    type="button"
                    className={`seg-pill ${scanFilter === f ? "is-active" : ""}`}
                    onClick={() => setScanFilter(f)}
                  >
                    {f.toUpperCase()}
                  </button>
                ))}
              </div>
              <select
                value={activeScanIndex ?? ""}
                style={{ fontSize: 11.5, padding: "4px 6px", borderRadius: 6 }}
                onChange={(e) => setActiveScanIndex(Number(e.target.value))}
              >
                {filteredScans.slice(0, 500).map((s) => (
                  <option key={s.index} value={s.index}>
                    #{s.index} MS{s.ms_level} · {s.retention_time_min.toFixed(2)}m
                    {s.precursor_mz != null ? ` (pre ${s.precursor_mz.toFixed(2)})` : ""}
                  </option>
                ))}
              </select>
            </div>
          </div>

          {linkedMs2.length > 0 && (
            <div className="controls-row" style={{ marginBottom: 8 }}>
              <span style={{ fontSize: 11, color: "var(--ink-muted)" }}>Nearby MS2 scans:</span>
              {linkedMs2.map((s) => (
                <button
                  key={s.index}
                  type="button"
                  className="btn btn-sm"
                  style={{ fontSize: 10.5, padding: "2px 6px" }}
                  onClick={() => setActiveScanIndex(s.index)}
                >
                  MS2 #{s.index} · pre {s.precursor_mz?.toFixed(4) ?? "—"}
                  {s.collision_energy_ev != null ? ` · ${s.collision_energy_ev}eV` : ""}
                </button>
              ))}
            </div>
          )}

          <MsSpectrumCanvas
            spectrum={activeSpectrum}
            isotopeOverlay={
              activeSpectrum?.header.ms_level === 1
                ? formulaReport?.isotope_envelope
                : undefined
            }
            precursorMz={activeSpectrum?.header.precursor_mz ?? null}
            highlightMz={Number(eicMzInput) || null}
            highlightPpm={Number(eicPpmInput) || 10}
            onSelectMz={(mz) => setEicMzInput(mz.toFixed(4))}
            height={280}
            darkMode={darkMode}
          />

          {/* Dynamic EIC Builder */}
          <div
            className="controls-row"
            style={{
              marginTop: 10,
              padding: "8px 10px",
              borderRadius: 8,
              background: "var(--bg-panel)",
              border: "1px solid var(--border-subtle)",
            }}
          >
            <label className="field" style={{ flexDirection: "row", alignItems: "center", gap: 6 }}>
              <span>Target m/z</span>
              <input
                type="number"
                step="0.0001"
                value={eicMzInput}
                style={{ width: 110, fontFamily: "var(--font-mono)" }}
                onChange={(e) => setEicMzInput(e.target.value)}
              />
            </label>
            <label className="field" style={{ flexDirection: "row", alignItems: "center", gap: 6 }}>
              <span>± ppm</span>
              <input
                type="number"
                step="1"
                value={eicPpmInput}
                style={{ width: 64, fontFamily: "var(--font-mono)" }}
                onChange={(e) => setEicPpmInput(e.target.value)}
              />
            </label>
            <button
              type="button"
              className="btn btn-sm btn-primary"
              onClick={() => void handleExtractEic()}
            >
              Extract EIC Overlay
            </button>
          </div>
        </div>
      )}

      {/* Exact Mass, ESI Adduct & HRMS Isotope Envelope Matcher */}
      <div className="card">
        <div className="card-header">
          <div className="card-title">Exact Mass, ESI Adduct &amp; HRMS Isotope Matcher</div>
          {formulaReport?.hrms_match && (
            <span
              className={`pill ${
                formulaReport.hrms_match.passed
                  ? "pill-ok"
                  : "pill-warn"
              }`}
              title={formulaReport.hrms_match.summary}
            >
              Cosine {formulaReport.hrms_match.isotope_cosine.toFixed(4)} ·{" "}
              {formulaReport.hrms_match.matched_peaks}/
              {formulaReport.hrms_match.total_peaks} matched
              {formulaReport.hrms_match.monoisotopic_error_ppm != null
                ? ` · Δ ${formulaReport.hrms_match.monoisotopic_error_ppm.toFixed(2)} ppm`
                : ""}
            </span>
          )}
        </div>

        <div className="controls-row" style={{ marginBottom: 10 }}>
          <label className="field" style={{ flexDirection: "row", alignItems: "center", gap: 6 }}>
            <span>Formula</span>
            <input
              type="text"
              value={formulaInput}
              placeholder="e.g. C8H10N4O2"
              style={{ width: 150, fontFamily: "var(--font-mono)" }}
              onChange={(e) => setFormulaInput(e.target.value)}
            />
          </label>
          {formulaReport && (
            <span style={{ fontSize: 12, color: "var(--ink-secondary)", fontFamily: "var(--font-mono)" }}>
              Hill: <strong>{formulaReport.normalized_hill}</strong> · Exact:{" "}
              <strong>{formulaReport.exact_monoisotopic_mass.toFixed(5)} Da</strong> · Avg:{" "}
              {formulaReport.average_mw.toFixed(4)} Da
            </span>
          )}
        </div>

        {formulaReport && (
          <div style={{ display: "flex", flexWrap: "wrap", gap: 6 }}>
            {formulaReport.adducts.map((a) => (
              <button
                key={a.name}
                type="button"
                className={`btn btn-sm ${selectedAdduct === a.name ? "btn-primary" : ""}`}
                style={{ fontFamily: "var(--font-mono)", fontSize: 11 }}
                onClick={() => {
                  setSelectedAdduct(a.name);
                  setEicMzInput(a.theoretical_mz.toFixed(4));
                }}
              >
                {a.name}: {a.theoretical_mz.toFixed(4)}
              </button>
            ))}
            <button
              type="button"
              className="btn btn-sm"
              onClick={() => {
                const ad = formulaReport.adducts.find((a) => a.name === selectedAdduct);
                if (ad) void handleExtractEic(ad.theoretical_mz);
              }}
            >
              Extract {selectedAdduct} EIC
            </button>
          </div>
        )}
      </div>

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
              <div className="metric-label">Max Absorbance / Intensity</div>
              <div
                className="metric-value"
                style={{
                  color: homogeneity.saturation_guard_triggered
                    ? "var(--danger)"
                    : "var(--ink-primary)",
                }}
              >
                {homogeneity.max_absorbance_au.toFixed(3)} {pda?.intensity_unit ?? "AU"}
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
