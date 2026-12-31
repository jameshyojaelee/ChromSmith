import React, { useCallback, useEffect, useMemo, useRef, useState } from "react";
import type { MsSpectrumView } from "./types";

export interface MsSpectrumCanvasProps {
  spectrum: MsSpectrumView | null;
  /** Optional theoretical isotope envelope `[mz, rel_intensity_0_to_100]` overlaid as green dashed bars. */
  isotopeOverlay?: [number, number][];
  /** Highlighted precursor m/z marker (drawn as an inverted triangle / diamond on MS2 scans). */
  precursorMz?: number | null;
  /** Optional target m/z vertical marker band (e.g., active EIC extraction window). */
  highlightMz?: number | null;
  highlightPpm?: number;
  /** Click callback when the user clicks a peak (used for one-click EIC extraction). */
  onSelectMz?: (mz: number) => void;
  height?: number;
  darkMode?: boolean;
}

interface MzRange {
  min: number;
  max: number;
}

const PAD_LEFT = 62;
const PAD_RIGHT = 24;
const PAD_TOP = 26;
const PAD_BOTTOM = 42;

function niceTicks(min: number, max: number, count: number): number[] {
  if (!Number.isFinite(min) || !Number.isFinite(max) || max <= min) return [0];
  const span = max - min;
  const rawStep = span / Math.max(1, count);
  const mag = Math.pow(10, Math.floor(Math.log10(rawStep)));
  const norm = rawStep / mag;
  const niceNorm = norm < 1.5 ? 1 : norm < 3 ? 2 : norm < 7 ? 5 : 10;
  const step = niceNorm * mag;
  const start = Math.ceil(min / step) * step;
  const out: number[] = [];
  for (let v = start; v <= max + step * 1e-6; v += step) {
    out.push(Number(v.toPrecision(10)));
    if (out.length > 24) break;
  }
  return out;
}

export const MsSpectrumCanvas: React.FC<MsSpectrumCanvasProps> = ({
  spectrum,
  isotopeOverlay,
  precursorMz,
  highlightMz,
  highlightPpm = 10,
  onSelectMz,
  height = 290,
  darkMode = false,
}) => {
  const containerRef = useRef<HTMLDivElement | null>(null);
  const canvasRef = useRef<HTMLCanvasElement | null>(null);
  const [width, setWidth] = useState(840);
  const [hoverMz, setHoverMz] = useState<number | null>(null);
  const [hoverPeak, setHoverPeak] = useState<{ mz: number; intensity: number } | null>(null);
  const [rulerAnchorMz, setRulerAnchorMz] = useState<number | null>(null);

  const fullRange = useMemo<MzRange>(() => {
    if (!spectrum || spectrum.mz.length === 0) return { min: 50, max: 500 };
    let min = spectrum.mz[0];
    let max = spectrum.mz[spectrum.mz.length - 1];
    for (let i = 1; i < spectrum.mz.length; i++) {
      const m = spectrum.mz[i];
      if (m < min) min = m;
      if (m > max) max = m;
    }
    const pad = Math.max(5, (max - min) * 0.06);
    return { min: Math.max(0, min - pad), max: max + pad };
  }, [spectrum]);

  const [view, setView] = useState<MzRange>(fullRange);

  useEffect(() => {
    setView(fullRange);
    setRulerAnchorMz(null);
  }, [spectrum?.header.index, fullRange.min, fullRange.max]);

  useEffect(() => {
    const el = containerRef.current;
    if (!el) return;
    const ro = new ResizeObserver((entries) => {
      for (const entry of entries) {
        setWidth(Math.max(300, Math.floor(entry.contentRect.width)));
      }
    });
    ro.observe(el);
    return () => ro.disconnect();
  }, []);

  const plotW = Math.max(120, width - PAD_LEFT - PAD_RIGHT);
  const plotH = Math.max(100, height - PAD_TOP - PAD_BOTTOM);

  const mzToPx = useCallback(
    (mz: number) =>
      PAD_LEFT + ((mz - view.min) / Math.max(1e-12, view.max - view.min)) * plotW,
    [view.min, view.max, plotW]
  );

  const pxToMz = useCallback(
    (px: number) =>
      view.min + ((px - PAD_LEFT) / Math.max(1, plotW)) * (view.max - view.min),
    [view.min, view.max, plotW]
  );

  const panRef = useRef<{ active: boolean; startClientX: number; startView: MzRange }>({
    active: false,
    startClientX: 0,
    startView: fullRange,
  });

  useEffect(() => {
    const canvas = canvasRef.current;
    if (!canvas) return;
    const raf = window.requestAnimationFrame(() => {
      const dpr = Math.min(window.devicePixelRatio || 1, 3);
      canvas.width = Math.round(width * dpr);
      canvas.height = Math.round(height * dpr);
      canvas.style.width = `${width}px`;
      canvas.style.height = `${height}px`;

      const ctx = canvas.getContext("2d");
      if (!ctx) return;
      ctx.setTransform(dpr, 0, 0, dpr, 0, 0);

      const bg = darkMode ? "#12151c" : "#ffffff";
      const grid = darkMode ? "#232834" : "#eceae4";
      const axis = darkMode ? "#8b92a3" : "#4b5563";
      const text = darkMode ? "#d5d9e2" : "#1f2937";
      const muted = darkMode ? "#7f8798" : "#6b7280";
      const stickColor =
        spectrum?.header.ms_level === 2
          ? darkMode
            ? "#f59e0b"
            : "#b45309"
          : darkMode
            ? "#60a5fa"
            : "#1f4e79";

      ctx.fillStyle = bg;
      ctx.fillRect(0, 0, width, height);

      if (!spectrum || spectrum.mz.length === 0) {
        ctx.fillStyle = muted;
        ctx.font = "500 12.5px Inter, system-ui, sans-serif";
        ctx.textAlign = "center";
        ctx.fillText("Select an MS1 or MS2 scan to inspect its spectrum.", width * 0.5, height * 0.5);
        return;
      }

      // Compute visible Y max
      let maxInt = 0;
      for (let i = 0; i < spectrum.mz.length; i++) {
        const m = spectrum.mz[i];
        if (m >= view.min && m <= view.max) {
          if (spectrum.intensities[i] > maxInt) maxInt = spectrum.intensities[i];
        }
      }
      if (maxInt <= 0) {
        maxInt = spectrum.header.base_peak_intensity ?? 1;
      }
      const yMax = Math.max(1e-9, maxInt * 1.18);
      const yToPx = (y: number) => PAD_TOP + plotH - (y / yMax) * plotH;

      // Grid
      ctx.save();
      ctx.beginPath();
      ctx.rect(PAD_LEFT, PAD_TOP, plotW, plotH);
      ctx.clip();

      ctx.strokeStyle = grid;
      ctx.lineWidth = 1;
      const xTicks = niceTicks(view.min, view.max, 8);
      for (const xt of xTicks) {
        const px = mzToPx(xt);
        ctx.beginPath();
        ctx.moveTo(px, PAD_TOP);
        ctx.lineTo(px, PAD_TOP + plotH);
        ctx.stroke();
      }
      for (const frac of [0.25, 0.5, 0.75, 1.0]) {
        const py = yToPx(maxInt * frac);
        ctx.beginPath();
        ctx.moveTo(PAD_LEFT, py);
        ctx.lineTo(PAD_LEFT + plotW, py);
        ctx.stroke();
      }

      // Optional EIC window band highlight
      if (highlightMz && highlightMz > 0) {
        const halfDa = Math.max(0.02, highlightMz * highlightPpm * 1e-6);
        const x1 = mzToPx(highlightMz - halfDa);
        const x2 = mzToPx(highlightMz + halfDa);
        ctx.fillStyle = "rgba(31, 78, 121, 0.14)";
        ctx.fillRect(x1, PAD_TOP, Math.max(2, x2 - x1), plotH);
      }

      const isProfile = spectrum.header.representation.toLowerCase().includes("profile");
      if (isProfile) {
        ctx.strokeStyle = stickColor;
        ctx.lineWidth = 1.6;
        ctx.beginPath();
        let started = false;
        for (let i = 0; i < spectrum.mz.length; i++) {
          const m = spectrum.mz[i];
          if (m < view.min - 1 || m > view.max + 1) continue;
          const px = mzToPx(m);
          const py = yToPx(spectrum.intensities[i]);
          if (!started) {
            ctx.moveTo(px, py);
            started = true;
          } else {
            ctx.lineTo(px, py);
          }
        }
        ctx.stroke();
      } else {
        ctx.strokeStyle = stickColor;
        ctx.lineWidth = 1.7;
        for (let i = 0; i < spectrum.mz.length; i++) {
          const m = spectrum.mz[i];
          if (m < view.min || m > view.max) continue;
          const px = mzToPx(m);
          const py = yToPx(spectrum.intensities[i]);
          ctx.beginPath();
          ctx.moveTo(px, PAD_TOP + plotH);
          ctx.lineTo(px, py);
          ctx.stroke();
        }
      }

      // Highlight hovered peak
      if (hoverPeak && hoverPeak.mz >= view.min && hoverPeak.mz <= view.max) {
        const px = mzToPx(hoverPeak.mz);
        const py = yToPx(hoverPeak.intensity);
        ctx.strokeStyle = "#dc2626";
        ctx.lineWidth = 2.4;
        ctx.beginPath();
        ctx.moveTo(px, PAD_TOP + plotH);
        ctx.lineTo(px, py);
        ctx.stroke();
        ctx.fillStyle = "#dc2626";
        ctx.beginPath();
        ctx.arc(px, py, 3.5, 0, Math.PI * 2);
        ctx.fill();
      }

      // Theoretical isotope envelope overlay (dashed emerald bars scaled to local max)
      if (isotopeOverlay && isotopeOverlay.length > 0) {
        let isoMax = 0;
        for (const [, rel] of isotopeOverlay) {
          if (rel > isoMax) isoMax = rel;
        }
        const scale = isoMax > 0 ? maxInt / isoMax : 1;
        ctx.save();
        ctx.strokeStyle = darkMode ? "#4ade80" : "#15803d";
        ctx.lineWidth = 1.8;
        ctx.setLineDash([4, 3]);
        for (const [m, rel] of isotopeOverlay) {
          if (m < view.min || m > view.max) continue;
          const px = mzToPx(m);
          const py = yToPx(rel * scale);
          ctx.beginPath();
          ctx.moveTo(px, PAD_TOP + plotH);
          ctx.lineTo(px, py);
          ctx.stroke();
          ctx.beginPath();
          ctx.setLineDash([]);
          ctx.fillStyle = darkMode ? "#4ade80" : "#15803d";
          ctx.arc(px, py, 3, 0, Math.PI * 2);
          ctx.fill();
          ctx.setLineDash([4, 3]);
        }
        ctx.restore();
      }

      // Precursor m/z diamond marker
      if (precursorMz && precursorMz >= view.min && precursorMz <= view.max) {
        const px = mzToPx(precursorMz);
        const py = PAD_TOP + 12;
        ctx.fillStyle = "#7c3aed";
        ctx.beginPath();
        ctx.moveTo(px, py - 5);
        ctx.lineTo(px + 5, py);
        ctx.lineTo(px, py + 5);
        ctx.lineTo(px - 5, py);
        ctx.closePath();
        ctx.fill();
        ctx.font = "600 9.5px 'JetBrains Mono', monospace";
        ctx.textAlign = "center";
        ctx.fillText(`Pre ${precursorMz.toFixed(4)}`, px, py + 15);
      }

      // Interactive Delta m/z neutral-loss ruler
      if (rulerAnchorMz !== null && hoverMz !== null) {
        const ax = mzToPx(rulerAnchorMz);
        const hx = hoverPeak ? mzToPx(hoverPeak.mz) : mzToPx(hoverMz);
        const targetMz = hoverPeak ? hoverPeak.mz : hoverMz;
        const dmz = targetMz - rulerAnchorMz;
        const ry = PAD_TOP + 22;
        ctx.save();
        ctx.strokeStyle = "#0891b2";
        ctx.lineWidth = 1.5;
        ctx.setLineDash([4, 2]);
        ctx.beginPath();
        ctx.moveTo(ax, PAD_TOP);
        ctx.lineTo(ax, PAD_TOP + plotH);
        ctx.stroke();
        ctx.setLineDash([]);
        ctx.beginPath();
        ctx.moveTo(ax, ry);
        ctx.lineTo(hx, ry);
        ctx.stroke();
        const midX = (ax + hx) * 0.5;
        ctx.fillStyle = darkMode ? "#0e1726" : "#ecfeff";
        const label = `Δm/z = ${dmz >= 0 ? "+" : ""}${dmz.toFixed(4)} Da`;
        ctx.font = "600 10px 'JetBrains Mono', monospace";
        const tw = ctx.measureText(label).width + 8;
        ctx.fillRect(midX - tw * 0.5, ry - 15, tw, 14);
        ctx.fillStyle = darkMode ? "#67e8f9" : "#0e7490";
        ctx.textAlign = "center";
        ctx.fillText(label, midX, ry - 5);
        ctx.restore();
      }

      // Non-overlapping top-peak m/z labels
      const candidates: { mz: number; intensity: number }[] = [];
      for (let i = 0; i < spectrum.mz.length; i++) {
        const m = spectrum.mz[i];
        if (m >= view.min && m <= view.max && spectrum.intensities[i] > maxInt * 0.03) {
          candidates.push({ mz: m, intensity: spectrum.intensities[i] });
        }
      }
      candidates.sort((a, b) => b.intensity - a.intensity);
      const placedBoxes: [number, number][] = [];
      ctx.font = "600 9.5px 'JetBrains Mono', monospace";
      ctx.textAlign = "center";
      ctx.fillStyle = text;
      for (const pk of candidates.slice(0, 14)) {
        const px = mzToPx(pk.mz);
        const py = Math.max(PAD_TOP + 12, yToPx(pk.intensity) - 5);
        const lbl = pk.mz.toFixed(4);
        const hw = ctx.measureText(lbl).width * 0.5 + 4;
        if (placedBoxes.some(([l, r]) => px - hw < r && px + hw > l)) continue;
        placedBoxes.push([px - hw, px + hw]);
        ctx.fillText(lbl, px, py);
      }

      ctx.restore();

      // Frame & Axes
      ctx.strokeStyle = axis;
      ctx.lineWidth = 1.1;
      ctx.beginPath();
      ctx.moveTo(PAD_LEFT, PAD_TOP);
      ctx.lineTo(PAD_LEFT, PAD_TOP + plotH);
      ctx.lineTo(PAD_LEFT + plotW, PAD_TOP + plotH);
      ctx.stroke();

      ctx.fillStyle = text;
      ctx.font = "500 10px 'JetBrains Mono', monospace";
      ctx.textAlign = "center";
      for (const xt of xTicks) {
        const px = mzToPx(xt);
        if (px < PAD_LEFT - 1 || px > PAD_LEFT + plotW + 1) continue;
        ctx.beginPath();
        ctx.moveTo(px, PAD_TOP + plotH);
        ctx.lineTo(px, PAD_TOP + plotH + 4);
        ctx.stroke();
        ctx.fillText(Number(xt.toFixed(2)).toString(), px, PAD_TOP + plotH + 15);
      }
      ctx.font = "600 11px Inter, system-ui, sans-serif";
      ctx.fillText("m/z", PAD_LEFT + plotW * 0.5, height - 7);

      // Left Y relative intensity (%)
      ctx.textAlign = "right";
      ctx.font = "500 10px 'JetBrains Mono', monospace";
      for (const frac of [0, 0.25, 0.5, 0.75, 1.0]) {
        const py = yToPx(maxInt * frac);
        ctx.fillText(`${Math.round(frac * 100)}%`, PAD_LEFT - 8, py + 3);
      }
      ctx.save();
      ctx.translate(15, PAD_TOP + plotH * 0.5);
      ctx.rotate(-Math.PI / 2);
      ctx.textAlign = "center";
      ctx.font = "600 10.5px Inter, system-ui, sans-serif";
      ctx.fillText("Relative Intensity (%)", 0, 0);
      ctx.restore();

      // Header annotation inside top margin
      ctx.textAlign = "left";
      ctx.font = "600 10.5px 'JetBrains Mono', monospace";
      ctx.fillStyle = muted;
      const hdr = `Scan #${spectrum.header.index} · MS${spectrum.header.ms_level} · RT ${spectrum.header.retention_time_min.toFixed(3)} min · ${spectrum.header.polarity} · ${spectrum.header.representation}`;
      ctx.fillText(hdr, PAD_LEFT, 16);
    });
    return () => window.cancelAnimationFrame(raf);
  }, [
    spectrum,
    isotopeOverlay,
    precursorMz,
    highlightMz,
    highlightPpm,
    hoverPeak,
    hoverMz,
    rulerAnchorMz,
    width,
    height,
    plotW,
    plotH,
    view,
    darkMode,
    mzToPx,
  ]);

  const findNearestPeak = useCallback(
    (mx: number) => {
      if (!spectrum || spectrum.mz.length === 0) return null;
      const mzSpan = view.max - view.min;
      const tolDa = (10 / Math.max(1, plotW)) * mzSpan;
      let best: { mz: number; intensity: number } | null = null;
      let bestDist = tolDa;
      for (let i = 0; i < spectrum.mz.length; i++) {
        const m = spectrum.mz[i];
        const d = Math.abs(m - pxToMz(mx));
        if (d <= bestDist) {
          if (!best || spectrum.intensities[i] > best.intensity) {
            best = { mz: m, intensity: spectrum.intensities[i] };
            bestDist = d;
          }
        }
      }
      return best;
    },
    [spectrum, view, plotW, pxToMz]
  );

  const handleWheel = useCallback(
    (e: React.WheelEvent<HTMLCanvasElement>) => {
      e.preventDefault();
      const rect = e.currentTarget.getBoundingClientRect();
      const anchorMz = pxToMz(e.clientX - rect.left);
      const factor = e.deltaY < 0 ? 0.8 : 1.25;
      const span = view.max - view.min;
      const fullSpan = fullRange.max - fullRange.min;
      const nextSpan = Math.min(fullSpan, Math.max(0.05, span * factor));
      const ratio = (anchorMz - view.min) / Math.max(1e-12, span);
      let nextMin = anchorMz - ratio * nextSpan;
      let nextMax = nextMin + nextSpan;
      if (nextMin < fullRange.min) {
        nextMin = fullRange.min;
        nextMax = Math.min(fullRange.max, nextMin + nextSpan);
      }
      if (nextMax > fullRange.max) {
        nextMax = fullRange.max;
        nextMin = Math.max(fullRange.min, nextMax - nextSpan);
      }
      setView({ min: nextMin, max: nextMax });
    },
    [pxToMz, view, fullRange]
  );

  const handleMouseDown = useCallback(
    (e: React.MouseEvent<HTMLCanvasElement>) => {
      panRef.current = { active: true, startClientX: e.clientX, startView: view };
    },
    [view]
  );

  const handleMouseMove = useCallback(
    (e: React.MouseEvent<HTMLCanvasElement>) => {
      const rect = e.currentTarget.getBoundingClientRect();
      const mx = e.clientX - rect.left;
      if (panRef.current.active) {
        const dxPx = e.clientX - panRef.current.startClientX;
        const span = panRef.current.startView.max - panRef.current.startView.min;
        const dxMz = -(dxPx / Math.max(1, plotW)) * span;
        let nextMin = panRef.current.startView.min + dxMz;
        let nextMax = panRef.current.startView.max + dxMz;
        if (nextMin < fullRange.min) {
          nextMin = fullRange.min;
          nextMax = nextMin + span;
        }
        if (nextMax > fullRange.max) {
          nextMax = fullRange.max;
          nextMin = nextMax - span;
        }
        setView({ min: nextMin, max: nextMax });
      }
      if (mx >= PAD_LEFT && mx <= PAD_LEFT + plotW) {
        setHoverMz(pxToMz(mx));
        setHoverPeak(findNearestPeak(mx));
      } else {
        setHoverMz(null);
        setHoverPeak(null);
      }
    },
    [plotW, fullRange, pxToMz, findNearestPeak]
  );

  const handleMouseUp = useCallback(
    (e: React.MouseEvent<HTMLCanvasElement>) => {
      const movedPx = Math.abs(e.clientX - panRef.current.startClientX);
      panRef.current.active = false;
      if (movedPx < 4) {
        const rect = e.currentTarget.getBoundingClientRect();
        const peak = findNearestPeak(e.clientX - rect.left);
        if (e.shiftKey && peak) {
          setRulerAnchorMz((prev) => (prev !== null && Math.abs(prev - peak.mz) < 1e-4 ? null : peak.mz));
        } else if (peak && onSelectMz) {
          onSelectMz(peak.mz);
        }
      }
    },
    [findNearestPeak, onSelectMz]
  );

  return (
    <div ref={containerRef} style={{ width: "100%", userSelect: "none" }}>
      <canvas
        ref={canvasRef}
        onWheel={handleWheel}
        onMouseDown={handleMouseDown}
        onMouseMove={handleMouseMove}
        onMouseUp={handleMouseUp}
        onMouseLeave={() => {
          panRef.current.active = false;
          setHoverMz(null);
          setHoverPeak(null);
        }}
        onDoubleClick={() => {
          setView(fullRange);
          setRulerAnchorMz(null);
        }}
        style={{
          display: "block",
          width: "100%",
          height: `${height}px`,
          cursor: hoverPeak ? "pointer" : "crosshair",
          borderRadius: 8,
        }}
      />
      <div
        style={{
          display: "flex",
          flexWrap: "wrap",
          justifyContent: "space-between",
          gap: 10,
          marginTop: 5,
          padding: "4px 10px",
          borderRadius: 6,
          background: darkMode ? "#171b24" : "#f7f6f2",
          border: `1px solid ${darkMode ? "#262c3a" : "#e5e3dc"}`,
          fontSize: 11,
          fontFamily: "'JetBrains Mono', ui-monospace, monospace",
        }}
      >
        <span>
          Click peak → set EIC m/z · Shift+click peak → Δm/z neutral-loss ruler · Scroll zoom ·
          Double-click reset
        </span>
        <span>
          {hoverPeak ? (
            <>
              <strong>m/z {hoverPeak.mz.toFixed(5)}</strong> · Int {hoverPeak.intensity.toExponential(2)}
            </>
          ) : spectrum ? (
            `${spectrum.total_peaks.toLocaleString()} peaks${spectrum.truncated ? " (top-N shown)" : ""}`
          ) : (
            "—"
          )}
          {rulerAnchorMz !== null && (
            <button
              type="button"
              className="btn btn-sm"
              style={{ marginLeft: 8, padding: "1px 6px", fontSize: 10 }}
              onClick={() => setRulerAnchorMz(null)}
            >
              Clear Ruler
            </button>
          )}
        </span>
      </div>
    </div>
  );
};
