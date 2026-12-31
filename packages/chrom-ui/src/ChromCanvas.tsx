import React, { useCallback, useEffect, useMemo, useRef, useState } from "react";
import type {
  CanvasEditTool,
  CanvasSkimOverlay,
  CanvasTrace,
  CanvasWindowHighlight,
  EditablePeakOverlay,
  ManualBaselineAnchor,
  ShiftedFraction,
  ViewportSample,
} from "./types";

export interface ChromCanvasProps {
  traces: CanvasTrace[];
  xLabel: string;
  primaryYLabel: string;
  secondaryYLabel?: string;
  height?: number;
  /** Optional delay-shifted fractions for purification mode. */
  fractions?: ShiftedFraction[];
  selectedFractionIds?: string[];
  onPoolSelectionChange?: (fractionIds: string[]) => void;
  /** Optional baseline polyline matching primary axis. */
  baselineSamples?: ViewportSample[];
  /** Optional Exponential Tangent Skim or perpendicular-drop overlays. */
  skimOverlays?: CanvasSkimOverlay[];
  /** Optional vertical window highlights (HMW/Monomer/LMW or PDA peak windows). */
  windowHighlights?: CanvasWindowHighlight[];
  /** Interactive manual peak overlays with draggable start/end handles. */
  editablePeaks?: EditablePeakOverlay[];
  selectedPeakIndex?: number | null;
  onSelectPeak?: (index: number | null) => void;
  onPeakBoundaryChange?: (
    peakIndex: number,
    startX: number,
    endX: number,
    commit: boolean
  ) => void;
  /** Interactive baseline anchor nodes overriding automatic baseline. */
  baselineAnchors?: ManualBaselineAnchor[];
  onBaselineAnchorsChange?: (anchors: ManualBaselineAnchor[], commit: boolean) => void;
  /** Active canvas editing mode (defaults to "pan"). */
  editTool?: CanvasEditTool;
  onAddPeak?: (startX: number, endX: number) => void;
  onSplitPeak?: (peakIndex: number, splitX: number) => void;
  /** Synchronized vertical retention-time cursor (e.g., LC-MS scan inspection). */
  cursorX?: number | null;
  /** When enabled, renders `butterflyTopTrace` upward on top half and primary trace mirrored downward on bottom half. */
  butterflyMode?: boolean;
  butterflyTopTrace?: CanvasTrace;
  /** Optional callback whenever the visible X range changes (e.g., to query native MinMaxPyramid). */
  onViewportChange?: (xMin: number, xMax: number, pixelWidth: number) => void;
  /** Optional click callback for selecting an X coordinate (e.g., peak window center). */
  onClickX?: (x: number) => void;
  darkMode?: boolean;
}

interface ViewRange {
  xMin: number;
  xMax: number;
}

interface HoverTelemetry {
  canvasX: number;
  canvasY: number;
  dataX: number;
  values: { label: string; value: number; unit: string; color: string }[];
  fractionLabel?: string;
}

const PAD_LEFT = 64;
const PAD_RIGHT = 62;
const PAD_TOP = 24;
const PAD_BOTTOM = 44;

function niceTicks(min: number, max: number, count: number): number[] {
  if (!Number.isFinite(min) || !Number.isFinite(max) || max <= min) {
    return [0];
  }
  const span = max - min;
  const rawStep = span / Math.max(1, count);
  const mag = Math.pow(10, Math.floor(Math.log10(rawStep)));
  const norm = rawStep / mag;
  const niceNorm = norm < 1.5 ? 1 : norm < 3 ? 2 : norm < 7 ? 5 : 10;
  const step = niceNorm * mag;
  const start = Math.ceil(min / step) * step;
  const ticks: number[] = [];
  for (let v = start; v <= max + step * 1e-6; v += step) {
    ticks.push(Number(v.toPrecision(10)));
    if (ticks.length > 24) break;
  }
  return ticks;
}

function interpolateY(samples: ViewportSample[], targetX: number): number | null {
  if (samples.length === 0) return null;
  if (targetX <= samples[0].x) return samples[0].y;
  if (targetX >= samples[samples.length - 1].x) {
    return samples[samples.length - 1].y;
  }
  let lo = 0;
  let hi = samples.length - 1;
  while (hi - lo > 1) {
    const mid = (lo + hi) >> 1;
    if (samples[mid].x <= targetX) lo = mid;
    else hi = mid;
  }
  const a = samples[lo];
  const b = samples[hi];
  const dx = b.x - a.x;
  if (Math.abs(dx) < 1e-12) return a.y;
  const t = (targetX - a.x) / dx;
  return a.y + t * (b.y - a.y);
}

/**
 * Lossless min-max decimation per pixel column so Canvas2D stays locked at 120 Hz
 * even if a browser-fallback trace has 50k+ points.
 */
function decimateForPixels(
  samples: ViewportSample[],
  xMin: number,
  xMax: number,
  pixelWidth: number
): ViewportSample[] {
  if (samples.length === 0 || pixelWidth <= 0) return [];
  // Binary search start/end
  let lo = 0;
  let hi = samples.length;
  while (lo < hi) {
    const mid = (lo + hi) >> 1;
    if (samples[mid].x < xMin) lo = mid + 1;
    else hi = mid;
  }
  const start = Math.max(0, lo - 1);

  lo = start;
  hi = samples.length;
  while (lo < hi) {
    const mid = (lo + hi) >> 1;
    if (samples[mid].x <= xMax) lo = mid + 1;
    else hi = mid;
  }
  const end = Math.min(samples.length, lo + 1);
  const count = end - start;
  if (count <= pixelWidth * 2) {
    return samples.slice(start, end);
  }

  const out: ViewportSample[] = [];
  const span = Math.max(1e-12, xMax - xMin);
  const buckets = Math.max(64, Math.floor(pixelWidth));
  const step = Math.max(1, Math.floor(count / buckets));
  for (let i = start; i < end; i += step) {
    const lim = Math.min(end, i + step);
    let minS = samples[i];
    let maxS = samples[i];
    for (let j = i + 1; j < lim; j++) {
      const s = samples[j];
      if (s.y < minS.y) minS = s;
      if (s.y > maxS.y) maxS = s;
    }
    if (minS.x <= maxS.x) {
      out.push(minS);
      if (maxS !== minS) out.push(maxS);
    } else {
      out.push(maxS);
      out.push(minS);
    }
  }
  void span;
  return out;
}

export const ChromCanvas: React.FC<ChromCanvasProps> = ({
  traces,
  xLabel,
  primaryYLabel,
  secondaryYLabel,
  height = 380,
  fractions,
  selectedFractionIds = [],
  onPoolSelectionChange,
  baselineSamples,
  skimOverlays,
  windowHighlights,
  editablePeaks,
  selectedPeakIndex = null,
  onSelectPeak,
  onPeakBoundaryChange,
  baselineAnchors,
  onBaselineAnchorsChange,
  editTool = "pan",
  onAddPeak,
  onSplitPeak,
  cursorX = null,
  butterflyMode = false,
  butterflyTopTrace,
  onViewportChange,
  onClickX,
  darkMode = false,
}) => {
  const containerRef = useRef<HTMLDivElement | null>(null);
  const canvasRef = useRef<HTMLCanvasElement | null>(null);
  const [width, setWidth] = useState(860);
  const [hover, setHover] = useState<HoverTelemetry | null>(null);
  const [dragPoolSpan, setDragPoolSpan] = useState<[number, number] | null>(null);
  const [dragAddSpan, setDragAddSpan] = useState<[number, number] | null>(null);
  const [draftPeakBounds, setDraftPeakBounds] = useState<{
    index: number;
    startX: number;
    endX: number;
  } | null>(null);
  const [draftAnchors, setDraftAnchors] = useState<ManualBaselineAnchor[] | null>(null);
  const [hoverCursor, setHoverCursor] = useState<string>("crosshair");
  const yScaleRef = useRef<{ pMin: number; pMax: number }>({ pMin: 0, pMax: 1 });

  // Full X extent across all traces
  const fullRange = useMemo<ViewRange>(() => {
    let minX = Number.POSITIVE_INFINITY;
    let maxX = Number.NEGATIVE_INFINITY;
    const all = butterflyTopTrace ? [...traces, butterflyTopTrace] : traces;
    for (const tr of all) {
      if (tr.samples.length > 0) {
        if (tr.samples[0].x < minX) minX = tr.samples[0].x;
        const last = tr.samples[tr.samples.length - 1].x;
        if (last > maxX) maxX = last;
      }
    }
    if (!Number.isFinite(minX) || !Number.isFinite(maxX) || maxX <= minX) {
      return { xMin: 0, xMax: 10 };
    }
    return { xMin: minX, xMax: maxX };
  }, [traces, butterflyTopTrace]);

  const [view, setView] = useState<ViewRange>(fullRange);

  // Reset zoom when full data range changes appreciably
  useEffect(() => {
    setView(fullRange);
  }, [fullRange.xMin, fullRange.xMax]);

  // Responsive ResizeObserver
  useEffect(() => {
    const el = containerRef.current;
    if (!el) return;
    const ro = new ResizeObserver((entries) => {
      for (const entry of entries) {
        const w = Math.max(320, Math.floor(entry.contentRect.width));
        setWidth(w);
      }
    });
    ro.observe(el);
    return () => ro.disconnect();
  }, []);

  // Notify parent when viewport range changes
  useEffect(() => {
    const plotW = Math.max(100, width - PAD_LEFT - PAD_RIGHT);
    onViewportChange?.(view.xMin, view.xMax, plotW);
  }, [view.xMin, view.xMax, width, onViewportChange]);

  const panRef = useRef<{
    active: boolean;
    mode: "pan" | "pool" | "peak_start" | "peak_end" | "add_peak" | "anchor";
    peakIndex?: number;
    anchorIndex?: number;
    startClientX: number;
    startDataX: number;
    startView: ViewRange;
  }>({
    active: false,
    mode: "pan",
    startClientX: 0,
    startDataX: 0,
    startView: fullRange,
  });

  const plotW = Math.max(120, width - PAD_LEFT - PAD_RIGHT);
  const plotH = Math.max(120, height - PAD_TOP - PAD_BOTTOM);

  const xToPx = useCallback(
    (x: number) =>
      PAD_LEFT + ((x - view.xMin) / Math.max(1e-12, view.xMax - view.xMin)) * plotW,
    [view.xMin, view.xMax, plotW]
  );

  const pxToX = useCallback(
    (px: number) =>
      view.xMin + ((px - PAD_LEFT) / Math.max(1, plotW)) * (view.xMax - view.xMin),
    [view.xMin, view.xMax, plotW]
  );

  // 120 Hz requestAnimationFrame Canvas2D render pass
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

      ctx.fillStyle = bg;
      ctx.fillRect(0, 0, width, height);

      // Compute visible Y bounds for primary & secondary axes
      const primaryTraces = traces.filter((t) => t.axis === "primary");
      const secondaryTraces = traces.filter((t) => t.axis === "secondary");

      let pMin = 0;
      let pMax = 0.05;
      for (const tr of primaryTraces) {
        for (const s of tr.samples) {
          if (s.x >= view.xMin && s.x <= view.xMax) {
            if (s.y < pMin) pMin = s.y;
            if (s.y > pMax) pMax = s.y;
          }
        }
      }
      if (butterflyMode && butterflyTopTrace) {
        for (const s of butterflyTopTrace.samples) {
          if (s.x >= view.xMin && s.x <= view.xMax) {
            if (s.y > pMax) pMax = s.y;
          }
        }
      }
      pMax *= 1.1;
      if (pMin < 0) pMin *= 1.08;

      let sMin = 0;
      let sMax = 100;
      if (secondaryTraces.length > 0) {
        sMin = Number.POSITIVE_INFINITY;
        sMax = Number.NEGATIVE_INFINITY;
        for (const tr of secondaryTraces) {
          for (const s of tr.samples) {
            if (s.x >= view.xMin && s.x <= view.xMax) {
              if (s.y < sMin) sMin = s.y;
              if (s.y > sMax) sMax = s.y;
            }
          }
        }
        if (!Number.isFinite(sMin) || !Number.isFinite(sMax) || sMax <= sMin) {
          sMin = 0;
          sMax = 100;
        } else {
          const pad = (sMax - sMin) * 0.1;
          sMin = Math.max(0, sMin - pad * 0.5);
          sMax += pad;
        }
      }

      const yPrimaryToPx = (y: number) =>
        PAD_TOP + plotH - ((y - pMin) / Math.max(1e-12, pMax - pMin)) * plotH;
      yScaleRef.current = { pMin, pMax };
      const ySecondaryToPx = (y: number) =>
        PAD_TOP + plotH - ((y - sMin) / Math.max(1e-12, sMax - sMin)) * plotH;

      // Clip to plot region for data elements
      ctx.save();
      ctx.beginPath();
      ctx.rect(PAD_LEFT, PAD_TOP, plotW, plotH);
      ctx.clip();

      // 1. Window highlights (HMW / Monomer / LMW / Excipient mask / PDA windows)
      if (windowHighlights) {
        for (const win of windowHighlights) {
          const x1 = xToPx(win.startX);
          const x2 = xToPx(win.endX);
          if (x2 < PAD_LEFT || x1 > PAD_LEFT + plotW) continue;
          ctx.fillStyle = win.color;
          ctx.fillRect(x1, PAD_TOP, Math.max(1, x2 - x1), plotH);
          ctx.fillStyle = muted;
          ctx.font = "600 10px Inter, system-ui, sans-serif";
          ctx.fillText(win.label, Math.max(PAD_LEFT + 4, x1 + 4), PAD_TOP + 13);
        }
      }

      // 2. Delay-compensated fraction ticks + pooled fraction shading
      if (fractions && fractions.length > 0) {
        const selectedSet = new Set(selectedFractionIds);
        for (const f of fractions) {
          const fx1 = xToPx(f.uv_window_start_ml);
          const fx2 = xToPx(f.uv_window_end_ml);
          if (fx2 < PAD_LEFT || fx1 > PAD_LEFT + plotW) continue;

          if (selectedSet.has(f.id)) {
            ctx.fillStyle = darkMode
              ? "rgba(34, 197, 94, 0.18)"
              : "rgba(21, 128, 61, 0.14)";
            ctx.fillRect(fx1, PAD_TOP, Math.max(1, fx2 - fx1), plotH);
          }

          // Vertical subtle fraction boundary ticks
          ctx.strokeStyle = darkMode
            ? "rgba(148, 163, 184, 0.22)"
            : "rgba(100, 116, 139, 0.24)";
          ctx.lineWidth = 1;
          ctx.beginPath();
          ctx.moveTo(fx1, PAD_TOP + plotH - 18);
          ctx.lineTo(fx1, PAD_TOP + plotH);
          ctx.stroke();

          if (fx2 - fx1 >= 18) {
            ctx.fillStyle = selectedSet.has(f.id)
              ? darkMode
                ? "#4ade80"
                : "#15803d"
              : muted;
            ctx.font = selectedSet.has(f.id)
              ? "600 9.5px 'JetBrains Mono', monospace"
              : "500 9px 'JetBrains Mono', monospace";
            ctx.textAlign = "center";
            ctx.fillText(f.label, (fx1 + fx2) * 0.5, PAD_TOP + plotH - 5);
            ctx.textAlign = "left";
          }
        }
      }

      // Live drag-pool selection preview band
      if (dragPoolSpan) {
        const a = xToPx(Math.min(dragPoolSpan[0], dragPoolSpan[1]));
        const b = xToPx(Math.max(dragPoolSpan[0], dragPoolSpan[1]));
        ctx.fillStyle = "rgba(31, 78, 121, 0.18)";
        ctx.fillRect(a, PAD_TOP, Math.max(2, b - a), plotH);
      }

      // Live drag-to-add peak preview band
      if (dragAddSpan) {
        const a = xToPx(Math.min(dragAddSpan[0], dragAddSpan[1]));
        const b = xToPx(Math.max(dragAddSpan[0], dragAddSpan[1]));
        ctx.fillStyle = "rgba(21, 128, 61, 0.18)";
        ctx.fillRect(a, PAD_TOP, Math.max(2, b - a), plotH);
        ctx.strokeStyle = "#15803d";
        ctx.lineWidth = 1.5;
        ctx.setLineDash([4, 2]);
        ctx.strokeRect(a, PAD_TOP + 1, Math.max(2, b - a), plotH - 2);
        ctx.setLineDash([]);
      }

      // 3. Grid lines
      ctx.strokeStyle = grid;
      ctx.lineWidth = 1;
      const xTicks = niceTicks(view.xMin, view.xMax, 8);
      for (const xt of xTicks) {
        const px = xToPx(xt);
        ctx.beginPath();
        ctx.moveTo(px, PAD_TOP);
        ctx.lineTo(px, PAD_TOP + plotH);
        ctx.stroke();
      }

      if (butterflyMode) {
        const midY = PAD_TOP + plotH * 0.5;
        ctx.strokeStyle = axis;
        ctx.lineWidth = 1.2;
        ctx.beginPath();
        ctx.moveTo(PAD_LEFT, midY);
        ctx.lineTo(PAD_LEFT + plotW, midY);
        ctx.stroke();

        // Subtle horizontal mirror gridlines
        ctx.strokeStyle = grid;
        ctx.lineWidth = 1;
        for (const frac of [0.25, 0.75]) {
          const gy = PAD_TOP + plotH * frac;
          ctx.beginPath();
          ctx.moveTo(PAD_LEFT, gy);
          ctx.lineTo(PAD_LEFT + plotW, gy);
          ctx.stroke();
        }

        const halfH = plotH * 0.46;
        const yTop = (y: number) => midY - (y / Math.max(1e-12, pMax)) * halfH;
        const yBot = (y: number) => midY + (y / Math.max(1e-12, pMax)) * halfH;

        // Top (Racemate) trace upward
        if (butterflyTopTrace) {
          const pts = decimateForPixels(
            butterflyTopTrace.samples,
            view.xMin,
            view.xMax,
            plotW
          );
          if (pts.length > 1) {
            ctx.beginPath();
            ctx.moveTo(xToPx(pts[0].x), yTop(pts[0].y));
            for (let i = 1; i < pts.length; i++) {
              ctx.lineTo(xToPx(pts[i].x), yTop(pts[i].y));
            }
            ctx.strokeStyle = butterflyTopTrace.color;
            ctx.lineWidth = butterflyTopTrace.lineWidth ?? 1.9;
            ctx.stroke();

            // Soft fill under racemate curve
            ctx.lineTo(xToPx(pts[pts.length - 1].x), midY);
            ctx.lineTo(xToPx(pts[0].x), midY);
            ctx.closePath();
            ctx.fillStyle = darkMode
              ? "rgba(148, 163, 184, 0.12)"
              : "rgba(100, 116, 139, 0.10)";
            ctx.fill();
          }
        }

        // Bottom (Enantioenriched Product) trace downward
        for (const tr of primaryTraces) {
          const pts = decimateForPixels(tr.samples, view.xMin, view.xMax, plotW);
          if (pts.length > 1) {
            ctx.beginPath();
            ctx.moveTo(xToPx(pts[0].x), yBot(pts[0].y));
            for (let i = 1; i < pts.length; i++) {
              ctx.lineTo(xToPx(pts[i].x), yBot(pts[i].y));
            }
            ctx.strokeStyle = tr.color;
            ctx.lineWidth = tr.lineWidth ?? 2.0;
            ctx.stroke();

            ctx.lineTo(xToPx(pts[pts.length - 1].x), midY);
            ctx.lineTo(xToPx(pts[0].x), midY);
            ctx.closePath();
            ctx.fillStyle = darkMode
              ? "rgba(59, 130, 246, 0.14)"
              : "rgba(31, 78, 121, 0.11)";
            ctx.fill();
          }
        }

        // Skim / perpendicular drop overlays mirrored onto bottom half
        if (skimOverlays) {
          for (const ov of skimOverlays) {
            if (ov.mode === "exponential_tangent_skim" && ov.points.length >= 2) {
              ctx.save();
              ctx.setLineDash([5, 3]);
              ctx.strokeStyle = "#d97706";
              ctx.lineWidth = 2.0;
              ctx.beginPath();
              ctx.moveTo(xToPx(ov.points[0][0]), yBot(ov.points[0][1]));
              for (let i = 1; i < ov.points.length; i++) {
                ctx.lineTo(xToPx(ov.points[i][0]), yBot(ov.points[i][1]));
              }
              ctx.stroke();
              ctx.restore();
            } else if (ov.dropX !== undefined) {
              const dx = xToPx(ov.dropX);
              ctx.save();
              ctx.setLineDash([4, 3]);
              ctx.strokeStyle = "#dc2626";
              ctx.lineWidth = 1.6;
              ctx.beginPath();
              ctx.moveTo(dx, midY);
              ctx.lineTo(dx, PAD_TOP + plotH - 4);
              ctx.stroke();
              ctx.restore();
            }
          }
        }

        // Butterfly orientation labels
        ctx.fillStyle = muted;
        ctx.font = "600 10.5px Inter, system-ui, sans-serif";
        ctx.fillText(
          `▲ ${butterflyTopTrace?.label ?? "Racemate Reference"}`,
          PAD_LEFT + 10,
          PAD_TOP + 16
        );
        ctx.fillText(
          `▼ ${primaryTraces[0]?.label ?? "Enantioenriched Sample"} (Mirrored)`,
          PAD_LEFT + 10,
          PAD_TOP + plotH - 10
        );
      } else {
        const yTicks = niceTicks(pMin, pMax, 5);
        for (const yt of yTicks) {
          const py = yPrimaryToPx(yt);
          ctx.beginPath();
          ctx.moveTo(PAD_LEFT, py);
          ctx.lineTo(PAD_LEFT + plotW, py);
          ctx.stroke();
        }

        // Baseline curve if provided
        if (baselineSamples && baselineSamples.length > 1) {
          const bpts = decimateForPixels(baselineSamples, view.xMin, view.xMax, plotW);
          if (bpts.length > 1) {
            ctx.save();
            ctx.setLineDash([4, 4]);
            ctx.strokeStyle = darkMode ? "#64748b" : "#94a3b8";
            ctx.lineWidth = 1.2;
            ctx.beginPath();
            ctx.moveTo(xToPx(bpts[0].x), yPrimaryToPx(bpts[0].y));
            for (let i = 1; i < bpts.length; i++) {
              ctx.lineTo(xToPx(bpts[i].x), yPrimaryToPx(bpts[i].y));
            }
            ctx.stroke();
            ctx.restore();
          }
        }

        // Secondary traces first (behind primary signal)
        for (const tr of secondaryTraces) {
          const pts = decimateForPixels(tr.samples, view.xMin, view.xMax, plotW);
          if (pts.length < 2) continue;
          ctx.save();
          if (tr.dashed) ctx.setLineDash([5, 4]);
          ctx.strokeStyle = tr.color;
          ctx.lineWidth = tr.lineWidth ?? 1.4;
          ctx.beginPath();
          ctx.moveTo(xToPx(pts[0].x), ySecondaryToPx(pts[0].y));
          for (let i = 1; i < pts.length; i++) {
            ctx.lineTo(xToPx(pts[i].x), ySecondaryToPx(pts[i].y));
          }
          ctx.stroke();
          ctx.restore();
        }

        // Primary traces
        for (const tr of primaryTraces) {
          const pts = decimateForPixels(tr.samples, view.xMin, view.xMax, plotW);
          if (pts.length < 2) continue;
          ctx.save();
          if (tr.dashed) ctx.setLineDash([4, 3]);
          ctx.strokeStyle = tr.color;
          ctx.lineWidth = tr.lineWidth ?? 1.9;
          ctx.beginPath();
          ctx.moveTo(xToPx(pts[0].x), yPrimaryToPx(pts[0].y));
          for (let i = 1; i < pts.length; i++) {
            ctx.lineTo(xToPx(pts[i].x), yPrimaryToPx(pts[i].y));
          }
          ctx.stroke();
          ctx.restore();
        }

        // Exponential Tangent Skim overlays
        if (skimOverlays) {
          for (const ov of skimOverlays) {
            if (ov.mode === "exponential_tangent_skim" && ov.points.length >= 2) {
              ctx.save();
              ctx.setLineDash([5, 3]);
              ctx.strokeStyle = "#d97706";
              ctx.lineWidth = 2.0;
              ctx.beginPath();
              ctx.moveTo(xToPx(ov.points[0][0]), yPrimaryToPx(ov.points[0][1]));
              for (let i = 1; i < ov.points.length; i++) {
                ctx.lineTo(xToPx(ov.points[i][0]), yPrimaryToPx(ov.points[i][1]));
              }
              ctx.stroke();
              ctx.restore();
            }
          }
        }

        // Interactive Manual Peak Editing overlays (shaded fill, drop lines, draggable handles, labels)
        if (editablePeaks && editablePeaks.length > 0 && primaryTraces.length > 0) {
          const trace0 = primaryTraces[0];
          const baseRef = baselineSamples && baselineSamples.length > 1 ? baselineSamples : null;
          for (const pk of editablePeaks) {
            const effStart =
              draftPeakBounds && draftPeakBounds.index === pk.index
                ? draftPeakBounds.startX
                : pk.startX;
            const effEnd =
              draftPeakBounds && draftPeakBounds.index === pk.index
                ? draftPeakBounds.endX
                : pk.endX;
            if (effEnd < view.xMin || effStart > view.xMax) continue;
            const isSel = selectedPeakIndex === pk.index;
            const fillColor = isSel
              ? darkMode
                ? "rgba(59, 130, 246, 0.30)"
                : "rgba(31, 78, 121, 0.24)"
              : pk.manualEdited
                ? darkMode
                  ? "rgba(245, 158, 11, 0.22)"
                  : "rgba(217, 119, 6, 0.16)"
                : darkMode
                  ? "rgba(59, 130, 246, 0.16)"
                  : "rgba(31, 78, 121, 0.11)";

            // Shaded integration polygon bounded by signal above baseline
            ctx.beginPath();
            const sx1 = xToPx(effStart);
            const yBaseStart = baseRef ? (interpolateY(baseRef, effStart) ?? 0) : 0;
            const yBaseEnd = baseRef ? (interpolateY(baseRef, effEnd) ?? 0) : 0;
            ctx.moveTo(sx1, yPrimaryToPx(yBaseStart));
            for (let i = 0; i < trace0.samples.length; i++) {
              const s = trace0.samples[i];
              if (s.x < effStart) continue;
              if (s.x > effEnd) break;
              ctx.lineTo(xToPx(s.x), yPrimaryToPx(s.y));
            }
            const sx2 = xToPx(effEnd);
            ctx.lineTo(sx2, yPrimaryToPx(yBaseEnd));
            ctx.closePath();
            ctx.fillStyle = fillColor;
            ctx.fill();

            // Vertical baseline drop lines at peak start/end
            const ySigStart = interpolateY(trace0.samples, effStart) ?? yBaseStart;
            const ySigEnd = interpolateY(trace0.samples, effEnd) ?? yBaseEnd;
            ctx.save();
            ctx.strokeStyle = isSel ? "#2563eb" : pk.manualEdited ? "#d97706" : "#475569";
            ctx.lineWidth = isSel ? 1.8 : 1.1;
            ctx.setLineDash(pk.separationMode === "perpendicular_drop" ? [4, 2] : [2, 2]);
            ctx.beginPath();
            ctx.moveTo(sx1, yPrimaryToPx(yBaseStart));
            ctx.lineTo(sx1, yPrimaryToPx(ySigStart));
            ctx.moveTo(sx2, yPrimaryToPx(yBaseEnd));
            ctx.lineTo(sx2, yPrimaryToPx(ySigEnd));
            ctx.stroke();
            ctx.restore();

            // Peak tangent-skim overlay line
            if (pk.skimCurve && pk.skimCurve.length >= 2) {
              ctx.save();
              ctx.strokeStyle = "#d97706";
              ctx.lineWidth = 1.8;
              ctx.setLineDash([5, 3]);
              ctx.beginPath();
              ctx.moveTo(
                xToPx(pk.skimCurve[0][0]),
                yPrimaryToPx(pk.skimCurve[0][1] + (baseRef ? (interpolateY(baseRef, pk.skimCurve[0][0]) ?? 0) : 0))
              );
              for (let k = 1; k < pk.skimCurve.length; k++) {
                const bx = pk.skimCurve[k][0];
                const by = pk.skimCurve[k][1] + (baseRef ? (interpolateY(baseRef, bx) ?? 0) : 0);
                ctx.lineTo(xToPx(bx), yPrimaryToPx(by));
              }
              ctx.stroke();
              ctx.restore();
            }

            // Draggable start/end circular handles
            if (editTool === "edit_peaks" || isSel) {
              for (const [hx, hy] of [
                [sx1, yPrimaryToPx(yBaseStart)],
                [sx2, yPrimaryToPx(yBaseEnd)],
              ]) {
                ctx.fillStyle = isSel ? "#2563eb" : "#d97706";
                ctx.strokeStyle = bg;
                ctx.lineWidth = 1.6;
                ctx.beginPath();
                ctx.arc(hx, hy, 5.2, 0, Math.PI * 2);
                ctx.fill();
                ctx.stroke();
              }
            }

            // Apex peak label
            const ax = xToPx(pk.retentionX);
            const ay = yPrimaryToPx(interpolateY(trace0.samples, pk.retentionX) ?? 0);
            if (ax >= PAD_LEFT + 8 && ax <= PAD_LEFT + plotW - 8) {
              ctx.fillStyle = isSel ? (darkMode ? "#93c5fd" : "#1d4ed8") : text;
              ctx.font = isSel
                ? "700 9.5px 'JetBrains Mono', monospace"
                : "600 9px 'JetBrains Mono', monospace";
              ctx.textAlign = "center";
              const shortLbl = pk.label
                ? `${pk.label} (${pk.areaPercent.toFixed(1)}%)`
                : `#${pk.index} ${pk.retentionX.toFixed(2)}m · ${pk.areaPercent.toFixed(1)}%`;
              ctx.fillText(shortLbl, ax, Math.max(PAD_TOP + 11, ay - 8));
              ctx.textAlign = "left";
            }
          }
        }

        // Draggable Baseline Anchor diamonds
        const shownAnchors = draftAnchors ?? baselineAnchors;
        if (shownAnchors && shownAnchors.length > 0) {
          for (const a of shownAnchors) {
            if (a.x < view.xMin || a.x > view.xMax) continue;
            const ax = xToPx(a.x);
            const ay = yPrimaryToPx(a.y);
            ctx.fillStyle = "#0891b2";
            ctx.strokeStyle = bg;
            ctx.lineWidth = 1.5;
            ctx.beginPath();
            ctx.moveTo(ax, ay - 6);
            ctx.lineTo(ax + 6, ay);
            ctx.lineTo(ax, ay + 6);
            ctx.lineTo(ax - 6, ay);
            ctx.closePath();
            ctx.fill();
            ctx.stroke();
          }
        }
      }

      // Synchronized RT cursor (e.g., LC-MS MS1/MS2 scan inspection)
      if (cursorX !== null && Number.isFinite(cursorX) && cursorX >= view.xMin && cursorX <= view.xMax) {
        const cx = xToPx(cursorX);
        ctx.save();
        ctx.strokeStyle = "#dc2626";
        ctx.lineWidth = 1.6;
        ctx.setLineDash([4, 2]);
        ctx.beginPath();
        ctx.moveTo(cx, PAD_TOP);
        ctx.lineTo(cx, PAD_TOP + plotH);
        ctx.stroke();
        ctx.restore();
      }

      // Split guide line in split_peak tool
      if (editTool === "split_peak" && hover) {
        ctx.save();
        ctx.strokeStyle = "#7c3aed";
        ctx.lineWidth = 1.5;
        ctx.setLineDash([3, 3]);
        ctx.beginPath();
        ctx.moveTo(hover.canvasX, PAD_TOP);
        ctx.lineTo(hover.canvasX, PAD_TOP + plotH);
        ctx.stroke();
        ctx.restore();
      }

      // Crosshair
      if (hover) {
        ctx.save();
        ctx.strokeStyle = darkMode
          ? "rgba(148, 163, 184, 0.55)"
          : "rgba(31, 78, 121, 0.45)";
        ctx.setLineDash([3, 3]);
        ctx.lineWidth = 1;
        ctx.beginPath();
        ctx.moveTo(hover.canvasX, PAD_TOP);
        ctx.lineTo(hover.canvasX, PAD_TOP + plotH);
        ctx.stroke();
        ctx.restore();
      }

      ctx.restore(); // end plot clip

      // 4. Outer axes frame & tick labels
      ctx.strokeStyle = axis;
      ctx.lineWidth = 1.1;
      ctx.beginPath();
      ctx.moveTo(PAD_LEFT, PAD_TOP);
      ctx.lineTo(PAD_LEFT, PAD_TOP + plotH);
      ctx.lineTo(PAD_LEFT + plotW, PAD_TOP + plotH);
      if (secondaryTraces.length > 0 && !butterflyMode) {
        ctx.moveTo(PAD_LEFT + plotW, PAD_TOP);
        ctx.lineTo(PAD_LEFT + plotW, PAD_TOP + plotH);
      }
      ctx.stroke();

      // X ticks & label
      ctx.fillStyle = text;
      ctx.font = "500 10.5px 'JetBrains Mono', monospace";
      ctx.textAlign = "center";
      for (const xt of xTicks) {
        const px = xToPx(xt);
        if (px < PAD_LEFT - 1 || px > PAD_LEFT + plotW + 1) continue;
        ctx.beginPath();
        ctx.moveTo(px, PAD_TOP + plotH);
        ctx.lineTo(px, PAD_TOP + plotH + 4);
        ctx.stroke();
        ctx.fillText(Number(xt.toFixed(2)).toString(), px, PAD_TOP + plotH + 16);
      }
      ctx.font = "600 11px Inter, system-ui, sans-serif";
      ctx.fillText(xLabel, PAD_LEFT + plotW * 0.5, height - 8);

      // Left Y ticks & label
      ctx.textAlign = "right";
      ctx.font = "500 10px 'JetBrains Mono', monospace";
      if (butterflyMode) {
        const midY = PAD_TOP + plotH * 0.5;
        ctx.fillText("0", PAD_LEFT - 8, midY + 3);
        ctx.fillText(pMax.toFixed(2), PAD_LEFT - 8, PAD_TOP + 12);
        ctx.fillText(pMax.toFixed(2), PAD_LEFT - 8, PAD_TOP + plotH - 4);
      } else {
        const yTicks = niceTicks(pMin, pMax, 5);
        for (const yt of yTicks) {
          const py = yPrimaryToPx(yt);
          if (py < PAD_TOP - 2 || py > PAD_TOP + plotH + 2) continue;
          ctx.fillText(
            Math.abs(yt) >= 1000
              ? yt.toExponential(1)
              : Number(yt.toFixed(3)).toString(),
            PAD_LEFT - 8,
            py + 3
          );
        }
      }

      ctx.save();
      ctx.translate(15, PAD_TOP + plotH * 0.5);
      ctx.rotate(-Math.PI / 2);
      ctx.textAlign = "center";
      ctx.font = "600 11px Inter, system-ui, sans-serif";
      ctx.fillStyle = text;
      ctx.fillText(primaryYLabel, 0, 0);
      ctx.restore();

      // Right Y ticks & label (secondary axis)
      if (secondaryTraces.length > 0 && !butterflyMode) {
        ctx.textAlign = "left";
        ctx.font = "500 10px 'JetBrains Mono', monospace";
        ctx.fillStyle = secondaryTraces[0].color;
        const sTicks = niceTicks(sMin, sMax, 4);
        for (const st of sTicks) {
          const py = ySecondaryToPx(st);
          if (py < PAD_TOP - 2 || py > PAD_TOP + plotH + 2) continue;
          ctx.fillText(Number(st.toFixed(1)).toString(), PAD_LEFT + plotW + 7, py + 3);
        }
        if (secondaryYLabel) {
          ctx.save();
          ctx.translate(width - 13, PAD_TOP + plotH * 0.5);
          ctx.rotate(Math.PI / 2);
          ctx.textAlign = "center";
          ctx.font = "600 10.5px Inter, system-ui, sans-serif";
          ctx.fillText(secondaryYLabel, 0, 0);
          ctx.restore();
        }
      }
    });
    return () => window.cancelAnimationFrame(raf);
  }, [
    width,
    height,
    plotW,
    plotH,
    traces,
    view,
    fractions,
    selectedFractionIds,
    baselineSamples,
    skimOverlays,
    windowHighlights,
    butterflyMode,
    butterflyTopTrace,
    hover,
    dragPoolSpan,
    dragAddSpan,
    editablePeaks,
    draftPeakBounds,
    selectedPeakIndex,
    baselineAnchors,
    draftAnchors,
    editTool,
    cursorX,
    xLabel,
    primaryYLabel,
    secondaryYLabel,
    darkMode,
    xToPx,
  ]);

  const handleWheel = useCallback(
    (e: React.WheelEvent<HTMLCanvasElement>) => {
      e.preventDefault();
      const rect = e.currentTarget.getBoundingClientRect();
      const mx = e.clientX - rect.left;
      const anchorX = pxToX(mx);
      const factor = e.deltaY < 0 ? 0.84 : 1.18;
      const span = view.xMax - view.xMin;
      const fullSpan = fullRange.xMax - fullRange.xMin;
      const nextSpan = Math.min(fullSpan, Math.max(fullSpan * 0.005, span * factor));
      const ratio = (anchorX - view.xMin) / Math.max(1e-12, span);
      let nextMin = anchorX - ratio * nextSpan;
      let nextMax = nextMin + nextSpan;
      if (nextMin < fullRange.xMin) {
        nextMin = fullRange.xMin;
        nextMax = Math.min(fullRange.xMax, nextMin + nextSpan);
      }
      if (nextMax > fullRange.xMax) {
        nextMax = fullRange.xMax;
        nextMin = Math.max(fullRange.xMin, nextMax - nextSpan);
      }
      setView({ xMin: nextMin, xMax: nextMax });
    },
    [pxToX, view, fullRange]
  );

  const hitTestHandle = useCallback(
    (mx: number, my: number): { kind: "peak_start" | "peak_end"; peakIndex: number } | { kind: "anchor"; anchorIndex: number } | null => {
      if (butterflyMode) return null;
      const { pMin, pMax } = yScaleRef.current;
      const yToPx = (y: number) => PAD_TOP + plotH - ((y - pMin) / Math.max(1e-12, pMax - pMin)) * plotH;
      const activeAnchors = draftAnchors ?? baselineAnchors;
      if (activeAnchors && (editTool === "baseline_anchors" || editTool === "edit_peaks")) {
        for (let i = 0; i < activeAnchors.length; i++) {
          const ax = xToPx(activeAnchors[i].x);
          const ay = yToPx(activeAnchors[i].y);
          if (Math.hypot(mx - ax, my - ay) <= 9) {
            return { kind: "anchor", anchorIndex: i };
          }
        }
      }
      if (editablePeaks && onPeakBoundaryChange && (editTool === "edit_peaks" || editTool === "pan")) {
        const baseRef = baselineSamples && baselineSamples.length > 1 ? baselineSamples : null;
        for (const pk of editablePeaks) {
          if (editTool === "pan" && selectedPeakIndex !== pk.index) continue;
          const sx1 = xToPx(pk.startX);
          const sx2 = xToPx(pk.endX);
          const sy1 = yToPx(baseRef ? (interpolateY(baseRef, pk.startX) ?? 0) : 0);
          const sy2 = yToPx(baseRef ? (interpolateY(baseRef, pk.endX) ?? 0) : 0);
          if (Math.hypot(mx - sx1, my - sy1) <= 10 || (editTool === "edit_peaks" && Math.abs(mx - sx1) <= 6)) {
            return { kind: "peak_start", peakIndex: pk.index };
          }
          if (Math.hypot(mx - sx2, my - sy2) <= 10 || (editTool === "edit_peaks" && Math.abs(mx - sx2) <= 6)) {
            return { kind: "peak_end", peakIndex: pk.index };
          }
        }
      }
      return null;
    },
    [butterflyMode, plotH, xToPx, draftAnchors, baselineAnchors, editablePeaks, onPeakBoundaryChange, baselineSamples, editTool, selectedPeakIndex]
  );

  const handleMouseDown = useCallback(
    (e: React.MouseEvent<HTMLCanvasElement>) => {
      const rect = e.currentTarget.getBoundingClientRect();
      const mx = e.clientX - rect.left;
      const my = e.clientY - rect.top;
      const dataX = pxToX(mx);

      const handle = hitTestHandle(mx, my);
      if (handle?.kind === "anchor") {
        panRef.current = {
          active: true,
          mode: "anchor",
          anchorIndex: handle.anchorIndex,
          startClientX: e.clientX,
          startDataX: dataX,
          startView: view,
        };
        setDraftAnchors([...(baselineAnchors ?? [])]);
        return;
      }
      if (handle && (handle.kind === "peak_start" || handle.kind === "peak_end")) {
        const pk = editablePeaks?.find((p) => p.index === handle.peakIndex);
        if (pk) {
          onSelectPeak?.(pk.index);
          setDraftPeakBounds({ index: pk.index, startX: pk.startX, endX: pk.endX });
          panRef.current = {
            active: true,
            mode: handle.kind,
            peakIndex: pk.index,
            startClientX: e.clientX,
            startDataX: dataX,
            startView: view,
          };
          return;
        }
      }

      if (editTool === "add_peak" && onAddPeak) {
        panRef.current = {
          active: true,
          mode: "add_peak",
          startClientX: e.clientX,
          startDataX: dataX,
          startView: view,
        };
        setDragAddSpan([dataX, dataX]);
      } else if (editTool === "baseline_anchors" && onBaselineAnchorsChange) {
        const { pMin, pMax } = yScaleRef.current;
        const dataY = pMin + ((PAD_TOP + plotH - my) / Math.max(1, plotH)) * (pMax - pMin);
        const next = [...(baselineAnchors ?? []), { x: dataX, y: dataY }].sort(
          (a, b) => a.x - b.x
        );
        onBaselineAnchorsChange(next, true);
      } else if (editTool === "split_peak" && onSplitPeak && editablePeaks) {
        const hit = editablePeaks.find((pk) => dataX > pk.startX && dataX < pk.endX);
        if (hit) {
          onSplitPeak(hit.index, dataX);
        }
      } else if (e.shiftKey && fractions && fractions.length > 0 && onPoolSelectionChange) {
        panRef.current = {
          active: true,
          mode: "pool",
          startClientX: e.clientX,
          startDataX: dataX,
          startView: view,
        };
        setDragPoolSpan([dataX, dataX]);
      } else {
        panRef.current = {
          active: true,
          mode: "pan",
          startClientX: e.clientX,
          startDataX: dataX,
          startView: view,
        };
      }
    },
    [
      pxToX,
      hitTestHandle,
      baselineAnchors,
      editablePeaks,
      onSelectPeak,
      editTool,
      onAddPeak,
      onBaselineAnchorsChange,
      onSplitPeak,
      plotH,
      fractions,
      onPoolSelectionChange,
      view,
    ]
  );

  const handleMouseMove = useCallback(
    (e: React.MouseEvent<HTMLCanvasElement>) => {
      const rect = e.currentTarget.getBoundingClientRect();
      const mx = e.clientX - rect.left;
      const my = e.clientY - rect.top;
      const dataX = pxToX(mx);

      if (panRef.current.active) {
        if (panRef.current.mode === "pool") {
          setDragPoolSpan([panRef.current.startDataX, dataX]);
        } else if (panRef.current.mode === "add_peak") {
          setDragAddSpan([panRef.current.startDataX, dataX]);
        } else if (panRef.current.mode === "peak_start" && panRef.current.peakIndex != null) {
          const pk = editablePeaks?.find((p) => p.index === panRef.current.peakIndex);
          if (pk) {
            const clamped = Math.max(fullRange.xMin, Math.min(dataX, pk.endX - 1e-4));
            setDraftPeakBounds({ index: pk.index, startX: clamped, endX: pk.endX });
            onPeakBoundaryChange?.(pk.index, clamped, pk.endX, false);
          }
        } else if (panRef.current.mode === "peak_end" && panRef.current.peakIndex != null) {
          const pk = editablePeaks?.find((p) => p.index === panRef.current.peakIndex);
          if (pk) {
            const clamped = Math.min(fullRange.xMax, Math.max(dataX, pk.startX + 1e-4));
            setDraftPeakBounds({ index: pk.index, startX: pk.startX, endX: clamped });
            onPeakBoundaryChange?.(pk.index, pk.startX, clamped, false);
          }
        } else if (panRef.current.mode === "anchor" && panRef.current.anchorIndex != null) {
          const { pMin, pMax } = yScaleRef.current;
          const dataY = pMin + ((PAD_TOP + plotH - my) / Math.max(1, plotH)) * (pMax - pMin);
          setDraftAnchors((prev) => {
            if (!prev) return prev;
            const copy = [...prev];
            if (copy[panRef.current.anchorIndex!]) {
              copy[panRef.current.anchorIndex!] = {
                x: Math.max(fullRange.xMin, Math.min(fullRange.xMax, dataX)),
                y: dataY,
              };
            }
            return copy;
          });
        } else {
          const dxPx = e.clientX - panRef.current.startClientX;
          const span = panRef.current.startView.xMax - panRef.current.startView.xMin;
          const dxData = -(dxPx / Math.max(1, plotW)) * span;
          let nextMin = panRef.current.startView.xMin + dxData;
          let nextMax = panRef.current.startView.xMax + dxData;
          if (nextMin < fullRange.xMin) {
            nextMin = fullRange.xMin;
            nextMax = nextMin + span;
          }
          if (nextMax > fullRange.xMax) {
            nextMax = fullRange.xMax;
            nextMin = nextMax - span;
          }
          setView({ xMin: nextMin, xMax: nextMax });
        }
      } else {
        const hit = hitTestHandle(mx, my);
        if (hit?.kind === "peak_start" || hit?.kind === "peak_end") setHoverCursor("ew-resize");
        else if (hit?.kind === "anchor") setHoverCursor("move");
        else if (editTool === "split_peak") setHoverCursor("col-resize");
        else if (editTool === "add_peak" || editTool === "baseline_anchors") setHoverCursor("cell");
        else setHoverCursor("crosshair");
      }

      if (mx >= PAD_LEFT && mx <= PAD_LEFT + plotW && my >= PAD_TOP && my <= PAD_TOP + plotH) {
        const values: HoverTelemetry["values"] = [];
        const all = butterflyTopTrace ? [butterflyTopTrace, ...traces] : traces;
        for (const tr of all) {
          const v = interpolateY(tr.samples, dataX);
          if (v !== null) {
            values.push({
              label: tr.label,
              value: v,
              unit: tr.unit ?? "",
              color: tr.color,
            });
          }
        }
        const frac = fractions?.find(
          (f) => dataX >= f.uv_window_start_ml && dataX <= f.uv_window_end_ml
        );
        setHover({
          canvasX: mx,
          canvasY: my,
          dataX,
          values,
          fractionLabel: frac?.label,
        });
      } else {
        setHover(null);
      }
    },
    [
      pxToX,
      plotW,
      plotH,
      fullRange,
      traces,
      butterflyTopTrace,
      fractions,
      editablePeaks,
      onPeakBoundaryChange,
      hitTestHandle,
      editTool,
    ]
  );

  const handleMouseUp = useCallback(
    (e: React.MouseEvent<HTMLCanvasElement>) => {
      if (!panRef.current.active) return;
      const movedPx = Math.abs(e.clientX - panRef.current.startClientX);
      const rect = e.currentTarget.getBoundingClientRect();
      const dataX = pxToX(e.clientX - rect.left);

      if (panRef.current.mode === "peak_start" || panRef.current.mode === "peak_end") {
        if (draftPeakBounds && onPeakBoundaryChange) {
          onPeakBoundaryChange(
            draftPeakBounds.index,
            draftPeakBounds.startX,
            draftPeakBounds.endX,
            true
          );
        }
        setDraftPeakBounds(null);
      } else if (panRef.current.mode === "anchor") {
        if (draftAnchors && onBaselineAnchorsChange) {
          const sorted = [...draftAnchors].sort((a, b) => a.x - b.x);
          onBaselineAnchorsChange(sorted, true);
        }
        setDraftAnchors(null);
      } else if (panRef.current.mode === "add_peak" && dragAddSpan && onAddPeak) {
        const lo = Math.min(dragAddSpan[0], dragAddSpan[1]);
        const hi = Math.max(dragAddSpan[0], dragAddSpan[1]);
        if (hi - lo > (view.xMax - view.xMin) * 0.004) {
          onAddPeak(lo, hi);
        }
        setDragAddSpan(null);
      } else if (panRef.current.mode === "pool" && fractions && onPoolSelectionChange) {
        const lo = Math.min(panRef.current.startDataX, dataX);
        const hi = Math.max(panRef.current.startDataX, dataX);
        const picked = fractions
          .filter((f) => f.uv_window_end_ml >= lo && f.uv_window_start_ml <= hi)
          .map((f) => f.id);
        if (picked.length > 0) {
          onPoolSelectionChange(picked);
        }
        setDragPoolSpan(null);
      } else if (movedPx < 4) {
        if (editablePeaks && onSelectPeak && editTool !== "split_peak") {
          const hitPk = editablePeaks.find((pk) => dataX >= pk.startX && dataX <= pk.endX);
          if (hitPk) onSelectPeak(hitPk.index);
        }
        // Click on a fraction tube toggles it in/out of the pool!
        if (fractions && onPoolSelectionChange) {
          const hit = fractions.find(
            (f) => dataX >= f.uv_window_start_ml && dataX <= f.uv_window_end_ml
          );
          if (hit) {
            const set = new Set(selectedFractionIds);
            if (set.has(hit.id)) set.delete(hit.id);
            else set.add(hit.id);
            const ordered = fractions
              .filter((f) => set.has(f.id))
              .map((f) => f.id);
            onPoolSelectionChange(ordered);
          }
        }
        onClickX?.(dataX);
      }
      panRef.current.active = false;
    },
    [
      pxToX,
      draftPeakBounds,
      onPeakBoundaryChange,
      draftAnchors,
      onBaselineAnchorsChange,
      dragAddSpan,
      onAddPeak,
      view,
      fractions,
      onPoolSelectionChange,
      editablePeaks,
      onSelectPeak,
      editTool,
      selectedFractionIds,
      onClickX,
    ]
  );

  const handleDoubleClick = useCallback(
    (e: React.MouseEvent<HTMLCanvasElement>) => {
      if (baselineAnchors && onBaselineAnchorsChange) {
        const rect = e.currentTarget.getBoundingClientRect();
        const hit = hitTestHandle(e.clientX - rect.left, e.clientY - rect.top);
        if (hit?.kind === "anchor") {
          const next = baselineAnchors.filter((_, idx) => idx !== hit.anchorIndex);
          onBaselineAnchorsChange(next, true);
          return;
        }
      }
      setView(fullRange);
    },
    [baselineAnchors, onBaselineAnchorsChange, hitTestHandle, fullRange]
  );

  return (
    <div
      ref={containerRef}
      style={{ position: "relative", width: "100%", userSelect: "none" }}
    >
      <canvas
        ref={canvasRef}
        onWheel={handleWheel}
        onMouseDown={handleMouseDown}
        onMouseMove={handleMouseMove}
        onMouseUp={handleMouseUp}
        onMouseLeave={() => {
          panRef.current.active = false;
          setDragPoolSpan(null);
          setDragAddSpan(null);
          setDraftPeakBounds(null);
          setDraftAnchors(null);
          setHover(null);
        }}
        onDoubleClick={handleDoubleClick}
        style={{
          display: "block",
          width: "100%",
          height: `${height}px`,
          cursor: panRef.current.active ? "grabbing" : hoverCursor,
          borderRadius: 8,
        }}
      />

      {/* Legend + live crosshair telemetry bar */}
      <div
        style={{
          display: "flex",
          flexWrap: "wrap",
          alignItems: "center",
          justifyContent: "space-between",
          gap: 10,
          marginTop: 6,
          padding: "5px 10px",
          borderRadius: 6,
          background: darkMode ? "#171b24" : "#f7f6f2",
          border: `1px solid ${darkMode ? "#262c3a" : "#e5e3dc"}`,
          fontSize: 11.5,
          fontFamily: "'JetBrains Mono', ui-monospace, monospace",
        }}
      >
        <div style={{ display: "flex", flexWrap: "wrap", gap: 12, alignItems: "center" }}>
          {(butterflyTopTrace ? [butterflyTopTrace, ...traces] : traces).map((tr) => (
            <span
              key={tr.id}
              style={{ display: "inline-flex", alignItems: "center", gap: 5 }}
            >
              <span
                style={{
                  width: 12,
                  height: 3,
                  background: tr.color,
                  borderRadius: 2,
                  display: "inline-block",
                }}
              />
              <span>{tr.label}</span>
            </span>
          ))}
        </div>

        <div style={{ display: "flex", flexWrap: "wrap", gap: 12, alignItems: "center" }}>
          {hover ? (
            <>
              <span>
                <strong>X:</strong> {hover.dataX.toFixed(2)}
              </span>
              {hover.fractionLabel && (
                <span style={{ color: "#15803d", fontWeight: 600 }}>
                  Tube {hover.fractionLabel}
                </span>
              )}
              {hover.values.slice(0, 3).map((v) => (
                <span key={v.label} style={{ color: v.color }}>
                  {v.label.split(" ")[0]}: {v.value.toFixed(3)} {v.unit}
                </span>
              ))}
            </>
          ) : (
            <span style={{ opacity: 0.72 }}>
              Wheel: zoom · Drag: pan · Double-click: reset
              {fractions && fractions.length > 0
                ? " · Click or Shift+Drag: pool fractions"
                : ""}
            </span>
          )}
        </div>
      </div>
    </div>
  );
};
