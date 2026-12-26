import React, { useEffect, useRef, useState } from "react";
import type { PdaMatrixData } from "./types";

export interface PdaHeatmapCanvasProps {
  pda: PdaMatrixData;
  selectedWavelengthNm: number;
  selectedWindow?: [number, number];
  onSelectWavelength: (wlNm: number) => void;
  onSelectWindow?: (startMin: number, endMin: number) => void;
  height?: number;
  darkMode?: boolean;
}

const PAD_L = 56;
const PAD_R = 54;
const PAD_T = 18;
const PAD_B = 34;

/** Smooth perceptual scientific colormap (deep slate -> teal -> amber -> crimson saturation). */
function colorForAbsorbance(au: number, maxAu: number): [number, number, number] {
  if (au > 1.2) {
    // Explicit crimson highlight for Beer-Lambert saturation (> 1.2 AU)
    return [214, 39, 40];
  }
  const t = Math.max(0, Math.min(1, au / Math.max(0.15, Math.min(1.2, maxAu))));
  if (t < 0.35) {
    const u = t / 0.35;
    return [
      Math.round(15 + u * 16),
      Math.round(23 + u * 82),
      Math.round(42 + u * 86),
    ];
  }
  if (t < 0.7) {
    const u = (t - 0.35) / 0.35;
    return [
      Math.round(31 + u * 185),
      Math.round(105 + u * 65),
      Math.round(128 - u * 78),
    ];
  }
  const u = (t - 0.7) / 0.3;
  return [
    Math.round(216 + u * 35),
    Math.round(170 - u * 45),
    Math.round(50 - u * 26),
  ];
}

export const PdaHeatmapCanvas: React.FC<PdaHeatmapCanvasProps> = ({
  pda,
  selectedWavelengthNm,
  selectedWindow,
  onSelectWavelength,
  onSelectWindow,
  height = 240,
  darkMode = false,
}) => {
  const containerRef = useRef<HTMLDivElement | null>(null);
  const canvasRef = useRef<HTMLCanvasElement | null>(null);
  const [width, setWidth] = useState(760);

  useEffect(() => {
    const el = containerRef.current;
    if (!el) return;
    const ro = new ResizeObserver((entries) => {
      for (const entry of entries) {
        setWidth(Math.max(320, Math.floor(entry.contentRect.width)));
      }
    });
    ro.observe(el);
    return () => ro.disconnect();
  }, []);

  const plotW = Math.max(100, width - PAD_L - PAD_R);
  const plotH = Math.max(80, height - PAD_T - PAD_B);

  useEffect(() => {
    const canvas = canvasRef.current;
    if (!canvas) return;
    const dpr = Math.min(window.devicePixelRatio || 1, 3);
    canvas.width = Math.round(width * dpr);
    canvas.height = Math.round(height * dpr);
    canvas.style.width = `${width}px`;
    canvas.style.height = `${height}px`;

    const ctx = canvas.getContext("2d");
    if (!ctx) return;
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);

    const bg = darkMode ? "#12151c" : "#ffffff";
    const text = darkMode ? "#d5d9e2" : "#1f2937";
    ctx.fillStyle = bg;
    ctx.fillRect(0, 0, width, height);

    const nT = pda.retention_times_min.length;
    const nW = pda.wavelengths_nm.length;
    if (nT < 2 || nW < 2) return;

    let maxAu = 0.2;
    for (let i = 0; i < nT; i++) {
      for (let j = 0; j < nW; j++) {
        const v = pda.absorbance_au[i]?.[j] ?? 0;
        if (v > maxAu) maxAu = v;
      }
    }

    const cellW = plotW / nT;
    const cellH = plotH / nW;
    for (let i = 0; i < nT; i++) {
      for (let j = 0; j < nW; j++) {
        const au = pda.absorbance_au[i]?.[j] ?? 0;
        const [r, g, b] = colorForAbsorbance(au, maxAu);
        ctx.fillStyle = `rgb(${r},${g},${b})`;
        const px = PAD_L + i * cellW;
        // High wavelength at top, low at bottom
        const py = PAD_T + (nW - 1 - j) * cellH;
        ctx.fillRect(px, py, Math.ceil(cellW + 0.5), Math.ceil(cellH + 0.5));
      }
    }

    const tMin = pda.retention_times_min[0];
    const tMax = pda.retention_times_min[nT - 1];
    const wlMin = pda.wavelengths_nm[0];
    const wlMax = pda.wavelengths_nm[nW - 1];

    // Selected peak window vertical brackets
    if (selectedWindow) {
      const x1 =
        PAD_L + ((selectedWindow[0] - tMin) / Math.max(1e-9, tMax - tMin)) * plotW;
      const x2 =
        PAD_L + ((selectedWindow[1] - tMin) / Math.max(1e-9, tMax - tMin)) * plotW;
      ctx.save();
      ctx.strokeStyle = "#ffffff";
      ctx.lineWidth = 1.6;
      ctx.setLineDash([4, 3]);
      ctx.strokeRect(x1, PAD_T, Math.max(2, x2 - x1), plotH);
      ctx.restore();
    }

    // Selected wavelength slice horizontal line
    const wlY =
      PAD_T +
      plotH -
      ((selectedWavelengthNm - wlMin) / Math.max(1e-9, wlMax - wlMin)) * plotH;
    ctx.save();
    ctx.strokeStyle = "#facc15";
    ctx.lineWidth = 1.8;
    ctx.beginPath();
    ctx.moveTo(PAD_L, wlY);
    ctx.lineTo(PAD_L + plotW, wlY);
    ctx.stroke();
    ctx.fillStyle = "#facc15";
    ctx.font = "600 10px 'JetBrains Mono', monospace";
    ctx.fillText(`${selectedWavelengthNm.toFixed(0)} nm`, PAD_L + plotW + 5, wlY + 3);
    ctx.restore();

    // Axes labels
    ctx.fillStyle = text;
    ctx.font = "500 10px 'JetBrains Mono', monospace";
    ctx.textAlign = "right";
    for (const wl of [wlMin, (wlMin + wlMax) * 0.5, wlMax]) {
      const py = PAD_T + plotH - ((wl - wlMin) / Math.max(1e-9, wlMax - wlMin)) * plotH;
      ctx.fillText(`${wl.toFixed(0)}`, PAD_L - 6, py + 3);
    }
    ctx.textAlign = "center";
    for (let k = 0; k <= 5; k++) {
      const t = tMin + (k / 5) * (tMax - tMin);
      const px = PAD_L + (k / 5) * plotW;
      ctx.fillText(t.toFixed(1), px, PAD_T + plotH + 14);
    }
    ctx.font = "600 10.5px Inter, system-ui, sans-serif";
    ctx.fillText("Retention Time (min) — Click heatmap to slice wavelength", PAD_L + plotW * 0.5, height - 4);
  }, [pda, selectedWavelengthNm, selectedWindow, width, height, plotW, plotH, darkMode]);

  const handleClick = (e: React.MouseEvent<HTMLCanvasElement>) => {
    const rect = e.currentTarget.getBoundingClientRect();
    const mx = e.clientX - rect.left;
    const my = e.clientY - rect.top;
    if (mx < PAD_L || mx > PAD_L + plotW || my < PAD_T || my > PAD_T + plotH) return;

    const wlMin = pda.wavelengths_nm[0];
    const wlMax = pda.wavelengths_nm[pda.wavelengths_nm.length - 1];
    const fracY = 1 - (my - PAD_T) / plotH;
    const targetWl = wlMin + fracY * (wlMax - wlMin);

    let closest = pda.wavelengths_nm[0];
    let bestD = Math.abs(closest - targetWl);
    for (const wl of pda.wavelengths_nm) {
      const d = Math.abs(wl - targetWl);
      if (d < bestD) {
        bestD = d;
        closest = wl;
      }
    }
    onSelectWavelength(closest);

    if (onSelectWindow && e.shiftKey) {
      const tMin = pda.retention_times_min[0];
      const tMax = pda.retention_times_min[pda.retention_times_min.length - 1];
      const clickT = tMin + ((mx - PAD_L) / plotW) * (tMax - tMin);
      onSelectWindow(Math.max(tMin, clickT - 0.75), Math.min(tMax, clickT + 0.75));
    }
  };

  return (
    <div ref={containerRef} style={{ width: "100%" }}>
      <canvas
        ref={canvasRef}
        onClick={handleClick}
        style={{
          display: "block",
          width: "100%",
          height: `${height}px`,
          cursor: "pointer",
          borderRadius: 8,
        }}
      />
    </div>
  );
};
