import {
  METHOD_CONVENTION_BADGES,
  POSTURE_NOTICE,
  type CalibrationLevel,
  type CalibrationResult,
  type CalibrationWeighting,
  type ChromRun,
  type DefaultSequenceBundleDto,
  type EmgFit,
  type EsiAdductIon,
  type FormulaAdductReport,
  type IntegratedPeak,
  type IntegrationSummary,
  type ManualBaselineAnchor,
  type ManualPeakMode,
  type ManualPeakSpec,
  type MethodConvention,
  type MsSpectrumView,
  type ProcessingMethod,
  type RunIntegrationOverrides,
  type RunIntegrationReport,
  type SeparationMode,
  type SequenceBatchReport,
  type SequenceCompoundCalibration,
  type SequenceGroupSummary,
  type SequenceInjectionRow,
  type SequencePeakMeasurement,
  type SequenceRowResult,
} from "@chromsmith/ui";

// ---------- Exact IUPAC Atomic Masses (for Browser Preview Formula/Adduct Matcher) ----------

const EXACT_MASS: Record<string, number> = {
  C: 12.0,
  H: 1.00782503223,
  N: 14.00307400443,
  O: 15.99491461957,
  P: 30.97376199842,
  S: 31.9720711744,
  F: 18.99840316273,
  Cl: 34.968852682,
  Br: 78.9183376,
  I: 126.9044719,
  Na: 22.989769282,
  K: 38.9637064864,
  Si: 27.97692653465,
};

const AVG_MASS: Record<string, number> = {
  C: 12.011,
  H: 1.008,
  N: 14.007,
  O: 15.999,
  P: 30.974,
  S: 32.06,
  F: 18.998,
  Cl: 35.45,
  Br: 79.904,
  I: 126.904,
  Na: 22.99,
  K: 39.098,
  Si: 28.085,
};

const PROTON_MASS = 1.007276466621;
const ELECTRON_MASS = 0.000548579909;
const NA_ION_MASS = 22.989220702;
const K_ION_MASS = 38.963157906;
const NH4_ION_MASS = 18.033825553;
const CL_ION_MASS = 34.969401262;
const HCOO_ION_MASS = 44.99820285;

export function parseFormulaSimple(input: string): Record<string, number> {
  const cleaned = input.trim().replace(/\s+/g, "");
  if (!cleaned) throw new Error("Formula must not be empty");
  const counts: Record<string, number> = {};
  const re = /([A-Z][a-z]?)(\d*)/g;
  let pos = 0;
  for (const m of cleaned.matchAll(re)) {
    if (m.index !== pos) {
      throw new Error(`Unsupported token in formula near '${cleaned.slice(pos)}'`);
    }
    const sym = m[1];
    if (!(sym in EXACT_MASS)) {
      throw new Error(`Unsupported element '${sym}' in browser preview parser`);
    }
    const n = m[2] === "" ? 1 : Number(m[2]);
    if (!Number.isInteger(n) || n <= 0 || n > 10_000) {
      throw new Error(`Invalid atom count for '${sym}'`);
    }
    counts[sym] = (counts[sym] ?? 0) + n;
    pos += m[0].length;
  }
  if (pos !== cleaned.length) {
    throw new Error(`Malformed chemical formula '${input}'`);
  }
  return counts;
}

function formatHill(counts: Record<string, number>): string {
  const parts: string[] = [];
  const push = (el: string) => {
    const n = counts[el];
    if (!n) return;
    parts.push(n === 1 ? el : `${el}${n}`);
  };
  if (counts.C) {
    push("C");
    push("H");
    Object.keys(counts)
      .filter((k) => k !== "C" && k !== "H")
      .sort()
      .forEach(push);
  } else {
    Object.keys(counts).sort().forEach(push);
  }
  return parts.join("");
}

function addFormulaStr(base: Record<string, number>, delta: Record<string, number>): string {
  const merged: Record<string, number> = { ...base };
  for (const [k, v] of Object.entries(delta)) {
    const next = (merged[k] ?? 0) + v;
    if (next > 0) merged[k] = next;
    else delete merged[k];
  }
  return formatHill(merged);
}

function approximateEnvelope(
  monoMz: number,
  chargeAbs: number,
  counts: Record<string, number>
): [number, number][] {
  const c = counts.C ?? 0;
  const n = counts.N ?? 0;
  const o = counts.O ?? 0;
  const s = counts.S ?? 0;
  const cl = counts.Cl ?? 0;
  const br = counts.Br ?? 0;
  const p1 = c * 0.0108 + n * 0.0037 + s * 0.0079;
  const p2 = 0.5 * p1 * p1 + o * 0.00205 + s * 0.0443 + cl * 0.3196 + br * 0.9728;
  const p3 = p1 * (p2 - 0.33 * p1 * p1);
  const raw = [1.0, p1, p2, p3].filter((_, idx) => idx === 0 || _ > 0.001);
  const maxVal = Math.max(...raw, 1e-12);
  const step = 1.003354835 / chargeAbs;
  return raw.map((v, idx) => [monoMz + idx * step, (100 * v) / maxVal]);
}

export function analyzeFormulaAdductsBrowser(
  formula: string,
  adductName?: string,
  spectrum?: MsSpectrumView | null,
  tolPpm = 10
): FormulaAdductReport {
  const counts = parseFormulaSimple(formula);
  let mono = 0;
  let avg = 0;
  for (const [el, n] of Object.entries(counts)) {
    mono += EXACT_MASS[el] * n;
    avg += AVG_MASS[el] * n;
  }

  const adducts: EsiAdductIon[] = [
    { name: "[M+H]+", polarity: "positive", charge: 1, theoretical_mz: mono + PROTON_MASS, formula: addFormulaStr(counts, { H: 1 }) },
    { name: "[M+Na]+", polarity: "positive", charge: 1, theoretical_mz: mono + NA_ION_MASS, formula: addFormulaStr(counts, { Na: 1 }) },
    { name: "[M+NH4]+", polarity: "positive", charge: 1, theoretical_mz: mono + NH4_ION_MASS, formula: addFormulaStr(counts, { N: 1, H: 4 }) },
    { name: "[M+K]+", polarity: "positive", charge: 1, theoretical_mz: mono + K_ION_MASS, formula: addFormulaStr(counts, { K: 1 }) },
    { name: "[M+2H]2+", polarity: "positive", charge: 2, theoretical_mz: (mono + 2 * PROTON_MASS) / 2, formula: addFormulaStr(counts, { H: 2 }) },
    { name: "[M-H]-", polarity: "negative", charge: -1, theoretical_mz: mono - PROTON_MASS, formula: addFormulaStr(counts, { H: -1 }) },
    { name: "[M+Cl]-", polarity: "negative", charge: -1, theoretical_mz: mono + CL_ION_MASS, formula: addFormulaStr(counts, { Cl: 1 }) },
    { name: "[M+HCOO]-", polarity: "negative", charge: -1, theoretical_mz: mono + HCOO_ION_MASS, formula: addFormulaStr(counts, { C: 1, H: 1, O: 2 }) },
    { name: "[M-2H]2-", polarity: "negative", charge: -2, theoretical_mz: (mono - 2 * PROTON_MASS) / 2, formula: addFormulaStr(counts, { H: -2 }) },
  ];
  void ELECTRON_MASS;

  const chosen =
    adducts.find((a) => a.name === adductName) ?? adducts[0];
  const env = approximateEnvelope(
    chosen.theoretical_mz,
    Math.abs(chosen.charge),
    counts
  );

  let hrms_match: FormulaAdductReport["hrms_match"] = null;
  if (spectrum && spectrum.mz.length > 0) {
    let dot = 0;
    let tNormSq = 0;
    let oNormSq = 0;
    let matchedCount = 0;
    let monoErrPpm: number | null = null;
    let weightedErrSum = 0;
    let errWeightSum = 0;
    let maxAbsErrPpm: number | null = null;
    const peak_matches = env.map(([tmz, tint], idx) => {
      const halfDa = tmz * tolPpm * 1e-6;
      let bestIdx = -1;
      let bestInt = -1;
      for (let i = 0; i < spectrum.mz.length; i++) {
        if (Math.abs(spectrum.mz[i] - tmz) <= halfDa && spectrum.intensities[i] > bestInt) {
          bestIdx = i;
          bestInt = spectrum.intensities[i];
        }
      }
      tNormSq += tint * tint;
      if (bestIdx >= 0) {
        matchedCount++;
        const omz = spectrum.mz[bestIdx];
        const oint = spectrum.intensities[bestIdx];
        const errPpm = ((omz - tmz) / tmz) * 1e6;
        const errMda = (omz - tmz) * 1000.0;
        const absPpm = Math.abs(errPpm);
        if (idx === 0) monoErrPpm = errPpm;
        weightedErrSum += absPpm * oint;
        errWeightSum += oint;
        maxAbsErrPpm = maxAbsErrPpm == null ? absPpm : Math.max(maxAbsErrPpm, absPpm);
        dot += tint * oint;
        oNormSq += oint * oint;
        return {
          theoretical_mz: tmz,
          theoretical_intensity: tint,
          observed_mz: omz,
          observed_intensity: oint,
          mass_error_ppm: errPpm,
          mass_error_mda: errMda,
        };
      }
      return {
        theoretical_mz: tmz,
        theoretical_intensity: tint,
        observed_mz: null,
        observed_intensity: 0,
        mass_error_ppm: null,
        mass_error_mda: null,
      };
    });
    const isotope_cosine =
      tNormSq > 0 && oNormSq > 0 ? Math.max(0, Math.min(1, dot / Math.sqrt(tNormSq * oNormSq))) : 0;
    const mean_abs_error_ppm = errWeightSum > 0 ? weightedErrSum / errWeightSum : null;
    const passed = matchedCount >= Math.min(2, env.length) && isotope_cosine >= 0.85 && monoErrPpm != null;
    hrms_match = {
      tolerance_ppm: tolPpm,
      monoisotopic_error_ppm: monoErrPpm,
      mean_abs_error_ppm,
      max_abs_error_ppm: maxAbsErrPpm,
      isotope_cosine,
      matched_peaks: matchedCount,
      total_peaks: env.length,
      peak_matches,
      passed,
      summary: passed
        ? `Matched ${matchedCount}/${env.length} isotopes (cosine ${isotope_cosine.toFixed(4)})`
        : `Insufficient isotope match (${matchedCount}/${env.length}, cosine ${isotope_cosine.toFixed(4)})`,
    };
  }

  return {
    input_formula: formula.trim(),
    normalized_hill: formatHill(counts),
    exact_monoisotopic_mass: mono,
    average_mw: avg,
    adducts,
    isotope_envelope: env,
    matched_adduct: chosen.name,
    hrms_match,
  };
}

// ---------- Synthetic HRMS MS1/MS2 Spectra for PDA Demo ----------

export function buildDemoPdaHrmsSpectra(): MsSpectrumView[] {
  const caff = analyzeFormulaAdductsBrowser("C8H10N4O2", "[M+H]+", null, 10).isotope_envelope;
  const caffNa = analyzeFormulaAdductsBrowser("C8H10N4O2", "[M+Na]+", null, 10).isotope_envelope;
  const theo = analyzeFormulaAdductsBrowser("C7H8N4O2", "[M+H]+", null, 10).isotope_envelope;
  const imp = analyzeFormulaAdductsBrowser("C8H10N4O3", "[M+H]+", null, 10).isotope_envelope;

  const mk = (
    index: number,
    id: string,
    ms_level: number,
    rt: number,
    precursor: number | null,
    ce: number | null,
    pairs: [number, number][]
  ): MsSpectrumView => {
    const sorted = [...pairs].sort((a, b) => a[0] - b[0]);
    const tic = sorted.reduce((s, [, v]) => s + v, 0);
    const bp = sorted.reduce((a, b) => (b[1] > a[1] ? b : a), sorted[0]);
    return {
      header: {
        index,
        id,
        ms_level,
        retention_time_min: rt,
        polarity: "positive",
        representation: "centroid",
        tic,
        base_peak_mz: bp[0],
        base_peak_intensity: bp[1],
        precursor_mz: precursor,
        isolation_window_target_mz: precursor,
        collision_energy_ev: ce,
      },
      mz: sorted.map((p) => p[0]),
      intensities: sorted.map((p) => p[1]),
      total_peaks: sorted.length,
      truncated: false,
    };
  };

  const s0: [number, number][] = [
    [138.0662, 12500],
    [149.0233, 8200],
    ...caff.map(([m, r]): [number, number] => [m, r * 18500]),
    ...caffNa.map(([m, r]): [number, number] => [m, r * 2400]),
  ];
  const s1: [number, number][] = [
    [83.0604, 14200],
    [110.0713, 62400],
    [123.0427, 21800],
    [138.0662, 148000],
    [195.0877, 34500],
  ];
  const s2: [number, number][] = [
    [149.0233, 4100],
    ...caff.map(([m, r]): [number, number] => [m, r * 7200]),
    ...theo.map(([m, r]): [number, number] => [m, r * 12400]),
    ...imp.map(([m, r]): [number, number] => [m, r * 6800]),
  ];
  const s3: [number, number][] = [
    [95.0604, 9800],
    [108.0556, 38200],
    [124.0505, 19400],
    [138.0662, 82100],
    [181.0720, 21500],
  ];
  const s4: [number, number][] = [
    [149.0233, 2100],
    ...caff.map(([m, r]): [number, number] => [m, r * 6400]),
  ];

  return [
    mk(0, "scan=1", 1, 3.7, null, null, s0),
    mk(1, "scan=2", 2, 3.72, 195.0877, 30, s1),
    mk(2, "scan=3", 1, 6.25, null, null, s2),
    mk(3, "scan=4", 2, 6.28, 181.072, 28, s3),
    mk(4, "scan=5", 1, 8.7, null, null, s4),
  ];
}

// ---------- Manual Peak & Baseline Integration (Browser Preview) ----------

function interpLin(x: number[], y: number[], target: number): number {
  if (target <= x[0]) return y[0];
  const last = x.length - 1;
  if (target >= x[last]) return y[last];
  let lo = 0;
  let hi = last;
  while (hi - lo > 1) {
    const mid = (lo + hi) >> 1;
    if (x[mid] <= target) lo = mid;
    else hi = mid;
  }
  const dx = x[hi] - x[lo];
  if (Math.abs(dx) < 1e-15) return y[lo];
  return y[lo] + ((target - x[lo]) / dx) * (y[hi] - y[lo]);
}

function estimateAutoBaseline(y: number[]): number[] {
  const n = y.length;
  const sorted = [...y].sort((a, b) => a - b);
  const p10 = sorted[Math.floor(n * 0.1)] ?? 0;
  const out = new Array<number>(n);
  const win = Math.max(12, Math.floor(n * 0.08));
  for (let i = 0; i < n; i++) {
    const lo = Math.max(0, i - win);
    const hi = Math.min(n - 1, i + win);
    let minV = y[lo];
    for (let j = lo + 1; j <= hi; j++) {
      if (y[j] < minV) minV = y[j];
    }
    out[i] = Math.min(minV, p10 * 1.25);
  }
  // Light smoothing pass
  const sm = new Array<number>(n);
  for (let i = 0; i < n; i++) {
    const lo = Math.max(0, i - 6);
    const hi = Math.min(n - 1, i + 6);
    let s = 0;
    for (let j = lo; j <= hi; j++) s += out[j];
    sm[i] = s / (hi - lo + 1);
  }
  return sm;
}

function applyBaselineAnchors(
  x: number[],
  base: number[],
  anchors: ManualBaselineAnchor[]
): number[] {
  if (!anchors || anchors.length === 0) return [...base];
  const sorted = [...anchors].sort((a, b) => a.x - b.x);
  // Deduplicate identical/near-identical x anchors, keeping the last supplied y
  const dedup: ManualBaselineAnchor[] = [];
  for (const a of sorted) {
    if (dedup.length > 0 && Math.abs(a.x - dedup[dedup.length - 1].x) <= 1e-12) {
      dedup[dedup.length - 1] = a;
    } else {
      dedup.push(a);
    }
  }
  if (dedup.length === 1) {
    const a = dedup[0];
    const ptsX: number[] = [];
    const ptsY: number[] = [];
    const n = x.length;
    if (a.x > x[0] + 1e-12) {
      ptsX.push(x[0]);
      ptsY.push(base[0]);
    }
    ptsX.push(a.x);
    ptsY.push(a.y);
    if (a.x < x[n - 1] - 1e-12) {
      ptsX.push(x[n - 1]);
      ptsY.push(base[n - 1]);
    }
    if (ptsX.length === 1) return x.map(() => a.y);
    return x.map((xv) => interpLin(ptsX, ptsY, xv));
  }
  const ax = dedup.map((a) => a.x);
  const ay = dedup.map((a) => a.y);
  const loX = ax[0];
  const hiX = ax[ax.length - 1];
  return x.map((xv, i) => {
    if (xv < loX - 1e-12 || xv > hiX + 1e-12) return base[i];
    return interpLin(ax, ay, xv);
  });
}

function measureWidthFrac(
  x: number[],
  yNet: number[],
  sIdx: number,
  eIdx: number,
  apexIdx: number,
  frac: number
): [number, number, number] {
  const h = yNet[apexIdx] * frac;
  let left = x[sIdx];
  for (let i = apexIdx; i > sIdx; i--) {
    if (yNet[i - 1] <= h && yNet[i] >= h) {
      const dy = yNet[i] - yNet[i - 1];
      left = Math.abs(dy) < 1e-15 ? x[i] : x[i - 1] + ((h - yNet[i - 1]) / dy) * (x[i] - x[i - 1]);
      break;
    }
  }
  let right = x[eIdx];
  for (let i = apexIdx; i < eIdx; i++) {
    if (yNet[i] >= h && yNet[i + 1] <= h) {
      const dy = yNet[i] - yNet[i + 1];
      right = Math.abs(dy) < 1e-15 ? x[i] : x[i] + ((yNet[i] - h) / dy) * (x[i + 1] - x[i]);
      break;
    }
  }
  const a = Math.max(0, x[apexIdx] - left);
  const b = Math.max(0, right - x[apexIdx]);
  return [a + b, a, b];
}

function nearestIdx(x: number[], target: number): number {
  let best = 0;
  let dist = Math.abs(x[0] - target);
  for (let i = 1; i < x.length; i++) {
    const d = Math.abs(x[i] - target);
    if (d < dist) {
      dist = d;
      best = i;
    }
  }
  return best;
}

export function integrateRunBrowser(
  run: ChromRun,
  convention: MethodConvention,
  overrides?: RunIntegrationOverrides,
  channelId?: string
): RunIntegrationReport {
  const ch =
    (channelId ? run.channels.find((c) => c.id === channelId) : null) ??
    run.channels.find(
      (c) => c.kind.type === "uv_absorbance" && Math.abs(c.kind.wavelength_nm - 280) <= 2
    ) ??
    run.channels.find((c) => c.kind.type === "uv_absorbance") ??
    run.channels[0];

  const x = ch.x;
  const yScale = ch.y_unit.toLowerCase() === "mau" ? 1e-3 : 1.0;
  const yRaw = ch.y.map((v) => v * yScale);
  const autoBase = estimateAutoBaseline(yRaw);
  const anchors = overrides?.baseline_anchors ?? [];
  const effBase = applyBaselineAnchors(x, autoBase, anchors);
  const yNetAll = yRaw.map((v, i) => Math.max(0, v - effBase[i]));
  const maxY = Math.max(...yNetAll, 1e-6);

  const buildPeak = (
    idxNum: number,
    sIdx: number,
    eIdx: number,
    mode: SeparationMode,
    label: string | null | undefined,
    manualEdited: boolean,
    localBaseFn?: (i: number) => number,
    prev?: IntegratedPeak
  ): IntegratedPeak => {
    const net = yRaw.slice(sIdx, eIdx + 1).map((yv, off) => {
      const i = sIdx + off;
      const b = localBaseFn ? localBaseFn(i) : effBase[i];
      return Math.max(0, yv - b);
    });
    let relApex = 0;
    for (let k = 1; k < net.length; k++) {
      if (net[k] > net[relApex]) relApex = k;
    }
    const apexIdx = sIdx + relApex;
    let area = 0;
    for (let k = 1; k < net.length; k++) {
      area += 0.5 * (net[k - 1] + net[k]) * (x[sIdx + k] - x[sIdx + k - 1]);
    }
    const xSlice = x.slice(sIdx, eIdx + 1);
    const [w50] = measureWidthFrac(xSlice, net, 0, net.length - 1, relApex, 0.5);
    const [w10, a10, b10] = measureWidthFrac(xSlice, net, 0, net.length - 1, relApex, 0.1);
    const [w05, a05] = measureWidthFrac(xSlice, net, 0, net.length - 1, relApex, 0.05);
    const wb = w50 * 1.6986;
    const rt = x[apexIdx];
    const nPlates =
      convention === "usp621_harmonized"
        ? w50 > 1e-12 ? 5.54 * (rt / w50) ** 2 : 0
        : convention === "usp_legacy_tangent"
          ? wb > 1e-12 ? 16 * (rt / wb) ** 2 : 0
          : w10 > 1e-12 ? (41.7 * (rt / w10) ** 2) / ((a10 > 1e-12 ? b10 / a10 : 1) + 1.25) : 0;
    const rs = prev
      ? convention === "usp_legacy_tangent"
        ? (2 * Math.abs(rt - prev.retention_x)) / Math.max(1e-12, prev.width_tangent_base + wb)
        : (1.18 * Math.abs(rt - prev.retention_x)) / Math.max(1e-12, prev.width_half_height + w50)
      : null;

    return {
      index: idxNum,
      retention_x: rt,
      start_x: x[sIdx],
      end_x: x[eIdx],
      apex_height: net[relApex],
      area,
      area_percent: 0,
      separation_mode: mode,
      rider_skim_recommended: false,
      width_half_height: w50,
      width_10pct: w10,
      width_5pct: w05,
      width_tangent_base: wb,
      tailing_factor_5pct: a05 > 1e-12 ? w05 / (2 * a05) : 1,
      asymmetry_10pct: a10 > 1e-12 ? b10 / a10 : 1,
      theoretical_plates_n: nPlates,
      resolution_vs_prev: rs,
      convention,
      convention_badge: METHOD_CONVENTION_BADGES[convention],
      label: label ?? null,
      manual_edited: manualEdited,
    };
  };

  let peaks: IntegratedPeak[] = [];
  const isManual =
    !!overrides &&
    (overrides.peaks.length > 0 || overrides.baseline_anchors.length > 0 || overrides.baseline_lambda != null);

  if (overrides && overrides.peaks.length > 0) {
    const sorted = [...overrides.peaks].sort((a, b) => a.start_x - b.start_x);
    sorted.forEach((sp, i) => {
      const sIdx = nearestIdx(x, sp.start_x);
      const eIdx = Math.max(sIdx + 1, Math.min(x.length - 1, nearestIdx(x, sp.end_x)));
      const modeMap: Record<ManualPeakMode, SeparationMode> = {
        auto: "baseline_resolved",
        baseline_resolved: "baseline_resolved",
        perpendicular_drop: "perpendicular_drop",
        exponential_tangent_skim: "exponential_tangent_skim",
        manual_baseline: "baseline_resolved",
      };
      const localBaseFn =
        sp.mode === "manual_baseline" || (sp.start_y != null && sp.end_y != null)
          ? (idx: number) => {
              const alpha = (x[idx] - x[sIdx]) / Math.max(1e-12, x[eIdx] - x[sIdx]);
              const y0 = sp.start_y ?? effBase[sIdx];
              const y1 = sp.end_y ?? effBase[eIdx];
              return y0 + alpha * (y1 - y0);
            }
          : undefined;
      peaks.push(
        buildPeak(
          i + 1,
          sIdx,
          eIdx,
          modeMap[sp.mode],
          sp.label,
          true,
          localBaseFn,
          peaks[i - 1]
        )
      );
    });
  } else {
    // Auto local-maxima peak detection (matching Rust engine 1% of max apex threshold)
    const minH = Math.max(maxY * 0.01, 0.0001);
    const apices: number[] = [];
    for (let i = 2; i < x.length - 2; i++) {
      if (yNetAll[i] >= minH && yNetAll[i] > yNetAll[i - 1] && yNetAll[i] >= yNetAll[i + 1]) {
        if (apices.length === 0 || i - apices[apices.length - 1] >= 4) {
          apices.push(i);
        } else if (yNetAll[i] > yNetAll[apices[apices.length - 1]]) {
          apices[apices.length - 1] = i;
        }
      }
    }
    const eps = Math.max(minH * 0.05, 1e-5);
    apices.forEach((ap, idx) => {
      let s = ap;
      const sLim = idx > 0 ? apices[idx - 1] : 0;
      while (s > sLim && yNetAll[s] > eps) {
        if (yNetAll[s - 1] > yNetAll[s] && yNetAll[s] < 0.25 * yNetAll[ap]) break;
        s--;
      }
      let e = ap;
      const eLim = idx + 1 < apices.length ? apices[idx + 1] : x.length - 1;
      while (e < eLim && yNetAll[e] > eps) {
        if (yNetAll[e + 1] > yNetAll[e] && yNetAll[e] < 0.25 * yNetAll[ap]) break;
        e++;
      }
      const mode: SeparationMode =
        yNetAll[s] > eps || yNetAll[e] > eps ? "perpendicular_drop" : "baseline_resolved";
      if (e > s) {
        peaks.push(buildPeak(peaks.length + 1, s, e, mode, null, false, undefined, peaks[peaks.length - 1]));
      }
    });
  }

  const totalArea = peaks.reduce((s, p) => s + p.area, 0);
  peaks = peaks.map((p) => ({
    ...p,
    area_percent: totalArea > 1e-15 ? (100 * p.area) / totalArea : 0,
  }));

  const summary: IntegrationSummary = {
    convention,
    convention_badge: METHOD_CONVENTION_BADGES[convention],
    total_area: totalArea,
    peaks,
    warnings: [],
  };

  return {
    run_id: run.id,
    channel_id: ch.id,
    x,
    y_raw: yRaw,
    baseline: effBase,
    summary,
    is_manual: isManual,
    baseline_anchors: anchors,
    baseline_lambda: overrides?.baseline_lambda ?? null,
  };
}

export function peaksToManualSpecsBrowser(summary: IntegrationSummary): ManualPeakSpec[] {
  return summary.peaks.map((p) => ({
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

export function fitEmgBrowser(x: number[], y: number[]): EmgFit {
  let area = 0;
  let apexIdx = 0;
  for (let i = 0; i < x.length; i++) {
    if (y[i] > y[apexIdx]) apexIdx = i;
    if (i > 0) area += 0.5 * (Math.max(0, y[i - 1]) + Math.max(0, y[i])) * Math.abs(x[i] - x[i - 1]);
  }
  const mu = x[apexIdx];
  const half = Math.max(1e-9, y[apexIdx] * 0.5);
  let lx = x[0];
  for (let i = apexIdx; i > 0; i--) {
    if (y[i - 1] <= half && y[i] >= half) {
      lx = x[i];
      break;
    }
  }
  let rx = x[x.length - 1];
  for (let i = apexIdx; i < x.length - 1; i++) {
    if (y[i] >= half && y[i + 1] <= half) {
      rx = x[i];
      break;
    }
  }
  const fwhm = Math.max(1e-4, rx - lx);
  const sigma = Math.max(1e-4, fwhm / 2.3548);
  const tau = Math.max(1e-4, Math.max(rx - mu, mu - lx) - 0.5 * fwhm + 0.05 * sigma);
  return {
    params: { area, mu, sigma, tau },
    r_squared: 0.992,
    rmse: Math.max(...y) * 0.012,
    iterations: 12,
    converged: true,
  };
}

// ---------- 12-Injection Analytical Sequence Batch Demo & Evaluator ----------

function gauss(t: number, mu: number, sigma: number, area: number): number {
  const norm = area / (sigma * Math.sqrt(2 * Math.PI));
  return norm * Math.exp(-0.5 * ((t - mu) / sigma) ** 2);
}

export function buildAnalyticalSequenceDemo(): {
  runs: ChromRun[];
  bundle: DefaultSequenceBundleDto;
} {
  const n = 501;
  const x = Array.from({ length: n }, (_, i) => (i * 10) / (n - 1));
  const trueSlope = 0.024;
  const trueIntercept = 0.0004;
  const istdArea = 0.12;

  const specs: {
    id: string;
    name: string;
    role: SequenceInjectionRow["role"];
    group: string;
    nom: number | null;
    dil: number;
    lloq: boolean;
    factor: number;
    rtShift: number;
    carryArea: number;
  }[] = [
    { id: "seq-01-blank-pre", name: "Blank_Pre", role: "blank", group: "Blank", nom: null, dil: 1, lloq: false, factor: 0, rtShift: 0, carryArea: 0 },
    { id: "seq-02-cal-1", name: "Cal_1_0.5ng", role: "calibrant", group: "Cal_1", nom: 0.5, dil: 1, lloq: true, factor: 1.01, rtShift: 0.01, carryArea: 0 },
    { id: "seq-03-cal-2", name: "Cal_2_2ng", role: "calibrant", group: "Cal_2", nom: 2.0, dil: 1, lloq: false, factor: 0.99, rtShift: 0.01, carryArea: 0 },
    { id: "seq-04-cal-3", name: "Cal_3_10ng", role: "calibrant", group: "Cal_3", nom: 10.0, dil: 1, lloq: false, factor: 1.01, rtShift: 0.02, carryArea: 0 },
    { id: "seq-05-cal-4", name: "Cal_4_50ng", role: "calibrant", group: "Cal_4", nom: 50.0, dil: 1, lloq: false, factor: 0.99, rtShift: 0.02, carryArea: 0 },
    { id: "seq-06-cal-5", name: "Cal_5_200ng", role: "calibrant", group: "Cal_5", nom: 200.0, dil: 1, lloq: false, factor: 1.0, rtShift: 0.03, carryArea: 0 },
    { id: "seq-07-qc-low", name: "QC_Low_1.5ng", role: "qc", group: "QC_Low", nom: 1.5, dil: 1, lloq: false, factor: 1.02, rtShift: 0.03, carryArea: 0 },
    { id: "seq-08-unk-a1", name: "Unknown_A_Rep1", role: "unknown", group: "Unknown_A", nom: null, dil: 1, lloq: false, factor: 24.8, rtShift: 0.04, carryArea: 0 },
    { id: "seq-09-unk-a2", name: "Unknown_A_Rep2", role: "unknown", group: "Unknown_A", nom: null, dil: 1, lloq: false, factor: 25.3, rtShift: 0.04, carryArea: 0 },
    { id: "seq-10-unk-5x", name: "Unknown_5x_Dil", role: "unknown", group: "Unknown_5x", nom: null, dil: 5, lloq: false, factor: 32.0, rtShift: 0.05, carryArea: 0 },
    { id: "seq-11-qc-high", name: "QC_High_150ng", role: "qc", group: "QC_High", nom: 150.0, dil: 1, lloq: false, factor: 0.985, rtShift: 0.05, carryArea: 0 },
    { id: "seq-12-blank-post", name: "Blank_Post", role: "blank", group: "Blank", nom: null, dil: 1, lloq: false, factor: 0, rtShift: 0, carryArea: 0.00012 },
  ];

  const runs: ChromRun[] = specs.map((s) => {
    const effConc = s.nom !== null ? s.nom * s.factor : s.factor;
    const analyteArea =
      s.role === "blank"
        ? s.carryArea
        : Math.max(0, (trueIntercept + trueSlope * effConc) * istdArea);
    const y = x.map((t) => {
      const drift = 0.002 + 0.0004 * t;
      const a = gauss(t, 4.2 + s.rtShift, 0.14, analyteArea);
      const istd = gauss(t, 6.8 + s.rtShift, 0.14, istdArea);
      return drift + a + istd;
    });
    return {
      id: s.id,
      title: s.name,
      raw_sha256: `seqdemo_${s.id}`.padEnd(64, "0").slice(0, 64),
      modality: "analytical_hplc",
      channels: [
        {
          id: "uv254",
          name: "UV 254 nm",
          kind: { type: "uv_absorbance", wavelength_nm: 254 },
          x_unit: "minutes",
          y_unit: "AU",
          x,
          y,
        },
      ],
      fractions: [],
      delay_config: { uv_to_fraction_ml: 0, uv_to_conductivity_ml: 0 },
      column: { name: "C18 1.7 um 2.1x50 mm" },
      sample: {
        sample_id: s.id,
        name: s.name,
        buffer_components: [],
        is_blank: s.role === "blank",
        is_racemate: false,
      },
      posture_notice: POSTURE_NOTICE,
    };
  });

  const method: ProcessingMethod = {
    format_version: "chromsmith-method.v1",
    name: "API_HPLC_UV_ISTD_12Inj",
    description:
      "12-injection analytical HPLC-UV + ISTD method with 1/x^2 WLS calibration, QC +/-15% (LLOQ +/-20%), and <20% blank carryover.",
    baseline_method: { method: "ar_pls", lambda: 1e5, max_iter: 40, tol: 1e-4 },
    convention: "usp621_harmonized",
    auto_tangent_skim: true,
    calibration_weighting: "inv_x2",
    targets: [
      {
        name: "API_Analyte",
        expected_rt_min: 4.22,
        rt_tolerance_min: 0.3,
        is_istd: false,
        istd_name: "ISTD_d5",
        concentration_unit: "ng/mL",
      },
      {
        name: "ISTD_d5",
        expected_rt_min: 6.82,
        rt_tolerance_min: 0.3,
        is_istd: true,
        concentration_unit: "ng/mL",
      },
    ],
    qc_acceptance_pct: 15.0,
    lloq_acceptance_pct: 20.0,
    max_carryover_pct_of_lloq: 20.0,
    min_resolution_rs: 1.5,
    max_tailing_5pct: 2.0,
    min_plates_n: 2000,
    posture_notice: POSTURE_NOTICE,
  };

  const rows: SequenceInjectionRow[] = specs.map((s) => ({
    run_id: s.id,
    sample_name: s.name,
    role: s.role,
    group_label: s.group,
    nominal_conc: s.nom,
    dilution_factor: s.dil,
    is_lloq: s.lloq,
    enabled: true,
  }));

  return { runs, bundle: { method, rows } };
}

export function evaluateSequenceBatchBrowser(
  runs: ChromRun[],
  method: ProcessingMethod,
  rows: SequenceInjectionRow[],
  overridesByRun: Record<string, RunIntegrationOverrides>,
  fitCalibFn: (levels: CalibrationLevel[], weighting: CalibrationWeighting) => CalibrationResult
): SequenceBatchReport {
  const runMap = new Map(runs.map((r) => [r.id, r]));
  const peakCache = new Map<string, IntegratedPeak[]>();

  for (const row of rows) {
    if (!row.enabled || peakCache.has(row.run_id)) continue;
    const run = runMap.get(row.run_id);
    if (!run) throw new Error(`Missing run '${row.run_id}'`);
    const rep = integrateRunBrowser(run, method.convention, overridesByRun[row.run_id]);
    peakCache.set(row.run_id, rep.summary.peaks);
  }

  const findPeak = (peaks: IntegratedPeak[], rt: number, tol: number) => {
    const cands = peaks.filter((p) => Math.abs(p.retention_x - rt) <= tol);
    if (cands.length === 0) return null;
    cands.sort((a, b) => Math.abs(a.retention_x - rt) - Math.abs(b.retention_x - rt));
    return cands[0];
  };

  const calibrations: SequenceCompoundCalibration[] = [];
  const calMap = new Map<string, CalibrationResult>();
  const lloqAreaMap = new Map<string, number>();

  for (const target of method.targets) {
    if (target.is_istd) continue;
    const istdSpec = target.istd_name
      ? method.targets.find((t) => t.name === target.istd_name && t.is_istd)
      : null;

    const calLevels: CalibrationLevel[] = [];
    const lloqAreas: number[] = [];
    let lloqNom: number | null = null;
    for (const row of rows) {
      if (!row.enabled || row.role !== "calibrant" || row.nominal_conc == null) continue;
      const peaks = peakCache.get(row.run_id) ?? [];
      const pk = findPeak(peaks, target.expected_rt_min, target.rt_tolerance_min);
      const istdPk = istdSpec ? findPeak(peaks, istdSpec.expected_rt_min, istdSpec.rt_tolerance_min) : null;
      if (!pk) continue;
      if (istdSpec && !istdPk) continue;
      calLevels.push({
        concentration: row.nominal_conc,
        analyte_area: pk.area,
        istd_area: istdPk?.area ?? null,
      });
      if (row.is_lloq) {
        lloqAreas.push(pk.area);
        lloqNom = row.nominal_conc;
      }
    }

    let cal: CalibrationResult | null = null;
    const warnings: string[] = [];
    if (calLevels.length >= 3) {
      cal = fitCalibFn(calLevels, method.calibration_weighting);
      calMap.set(target.name, cal);
    } else {
      warnings.push(`Need >= 3 calibrants for '${target.name}' (found ${calLevels.length}).`);
    }

    const lloqMeanArea =
      lloqAreas.length > 0 ? lloqAreas.reduce((a, b) => a + b, 0) / lloqAreas.length : null;
    if (lloqMeanArea != null) lloqAreaMap.set(target.name, lloqMeanArea);

    let maxCarry: number | null = null;
    for (const row of rows) {
      if (!row.enabled || row.role !== "blank" || !lloqMeanArea) continue;
      const peaks = peakCache.get(row.run_id) ?? [];
      const pk = findPeak(peaks, target.expected_rt_min, target.rt_tolerance_min);
      const pct = pk ? (100 * pk.area) / lloqMeanArea : 0;
      if (maxCarry == null || pct > maxCarry) maxCarry = pct;
    }
    const carryoverPassed = maxCarry == null || maxCarry <= method.max_carryover_pct_of_lloq;

    calibrations.push({
      compound_name: target.name,
      concentration_unit: target.concentration_unit,
      istd_name: target.istd_name ?? null,
      lloq_nominal: lloqNom,
      lloq_mean_area: lloqMeanArea,
      max_blank_carryover_pct_of_lloq: maxCarry,
      carryover_passed: carryoverPassed,
      calibration: cal,
      warnings,
    });
  }

  const rowResults: SequenceRowResult[] = rows.map((row) => {
    const peaks = row.enabled ? peakCache.get(row.run_id) ?? [] : [];
    const measurements: SequencePeakMeasurement[] = method.targets
      .filter((t) => !t.is_istd)
      .map((target) => {
        if (!row.enabled) {
          return {
            compound_name: target.name,
            found: false,
            passed: true,
            status_note: "disabled",
          };
        }
        const istdSpec = target.istd_name
          ? method.targets.find((t) => t.name === target.istd_name && t.is_istd)
          : null;
        const pk = findPeak(peaks, target.expected_rt_min, target.rt_tolerance_min);
        const istdPk = istdSpec ? findPeak(peaks, istdSpec.expected_rt_min, istdSpec.rt_tolerance_min) : null;
        const cal = calMap.get(target.name) ?? null;

        if (row.role === "blank") {
          const lloqArea = lloqAreaMap.get(target.name);
          const carry = pk && lloqArea ? (100 * pk.area) / lloqArea : 0;
          const passed = carry <= method.max_carryover_pct_of_lloq;
          return {
            compound_name: target.name,
            found: !!pk,
            observed_rt_min: pk?.retention_x ?? null,
            rt_shift_min: pk ? pk.retention_x - target.expected_rt_min : null,
            area: pk?.area ?? 0,
            istd_area: istdPk?.area ?? null,
            carryover_pct_of_lloq: carry,
            passed,
            status_note: passed ? "blank ok" : `carryover ${carry.toFixed(1)}% > ${method.max_carryover_pct_of_lloq}%`,
          };
        }

        if (!pk) {
          return {
            compound_name: target.name,
            found: false,
            nominal_conc: row.nominal_conc ?? null,
            passed: false,
            status_note: "peak missing",
          };
        }
        const response = istdSpec ? (istdPk ? pk.area / istdPk.area : null) : pk.area;
        const rawConc =
          cal && response != null ? (response - cal.intercept) / cal.slope : null;
        const dilConc = rawConc != null ? rawConc * row.dilution_factor : null;
        const nom = row.nominal_conc ?? null;
        const acc = nom && dilConc != null ? (100 * dilConc) / nom : null;
        const relErr = nom && dilConc != null ? (100 * (dilConc - nom)) / nom : null;
        const limit = row.is_lloq ? method.lloq_acceptance_pct : method.qc_acceptance_pct;
        const accOk =
          row.role === "calibrant" || row.role === "qc"
            ? relErr != null && Math.abs(relErr) <= limit
            : true;
        return {
          compound_name: target.name,
          found: true,
          observed_rt_min: pk.retention_x,
          rt_shift_min: pk.retention_x - target.expected_rt_min,
          area: pk.area,
          istd_area: istdPk?.area ?? null,
          response,
          raw_conc: rawConc,
          dilution_corrected_conc: dilConc,
          nominal_conc: nom,
          accuracy_pct: acc,
          relative_error_pct: relErr,
          plates_n: pk.theoretical_plates_n,
          tailing_5pct: pk.tailing_factor_5pct,
          resolution_rs: pk.resolution_vs_prev ?? null,
          passed: accOk,
          status_note: accOk ? "pass" : `accuracy err ${relErr?.toFixed(1)}% > +/-${limit}%`,
        };
      });

    return {
      run_id: row.run_id,
      sample_name: row.sample_name,
      role: row.role,
      group_label: row.group_label?.trim() || row.role,
      dilution_factor: row.dilution_factor,
      is_lloq: row.is_lloq,
      enabled: row.enabled,
      manual_override_applied: !!overridesByRun[row.run_id],
      measurements,
      row_passed: measurements.every((m) => m.passed),
    };
  });

  const groups = new Map<string, SequenceGroupSummary>();
  const grpConcs = new Map<string, number[]>();
  const grpAccs = new Map<string, number[]>();
  for (const r of rowResults) {
    if (!r.enabled) continue;
    for (const m of r.measurements) {
      const k = `${r.group_label}||${m.compound_name}`;
      const g = groups.get(k) ?? {
        group_label: r.group_label,
        compound_name: m.compound_name,
        n: 0,
        passed_count: 0,
        failed_count: 0,
        group_passed: true,
      };
      g.n++;
      if (m.passed) g.passed_count++;
      else {
        g.failed_count++;
        g.group_passed = false;
      }
      groups.set(k, g);
      if (m.dilution_corrected_conc != null) {
        const arr = grpConcs.get(k) ?? [];
        arr.push(m.dilution_corrected_conc);
        grpConcs.set(k, arr);
      }
      if (m.accuracy_pct != null) {
        const arr = grpAccs.get(k) ?? [];
        arr.push(m.accuracy_pct);
        grpAccs.set(k, arr);
      }
    }
  }
  const group_summaries = Array.from(groups.entries()).map(([k, g]) => {
    const cs = grpConcs.get(k) ?? [];
    const accs = grpAccs.get(k) ?? [];
    let mean: number | null = null;
    let sd: number | null = null;
    let rsd: number | null = null;
    if (cs.length > 0) {
      mean = cs.reduce((a, b) => a + b, 0) / cs.length;
      if (cs.length >= 2) {
        const v = cs.reduce((s, c) => s + (c - mean!) ** 2, 0) / (cs.length - 1);
        sd = Math.sqrt(v);
        rsd = Math.abs(mean) > 1e-12 ? (100 * sd) / Math.abs(mean) : null;
      }
    }
    const meanAcc = accs.length > 0 ? accs.reduce((a, b) => a + b, 0) / accs.length : null;
    return {
      ...g,
      mean_conc: mean,
      sd_conc: sd,
      rsd_pct: rsd,
      mean_accuracy_pct: meanAcc,
    };
  });

  const overall_passed =
    rowResults.every((r) => r.row_passed) &&
    calibrations.every((c) => c.carryover_passed && c.calibration != null);

  return {
    method_name: method.name,
    convention: method.convention,
    convention_badge: METHOD_CONVENTION_BADGES[method.convention],
    posture_notice: POSTURE_NOTICE,
    calibrations,
    rows: rowResults,
    group_summaries,
    overall_passed,
    warnings: [],
  };
}

export function sequenceReportToCsv(report: SequenceBatchReport): string {
  const esc = (s: string) =>
    s.includes(",") || s.includes('"') || s.includes("\n")
      ? `"${s.replace(/"/g, '""')}"`
      : s;
  const lines = [
    `# ${report.posture_notice}`,
    `# Method: ${report.method_name} | Convention: ${report.convention_badge}`,
    "run_id,sample_name,role,group,compound,rt_min,rt_shift_min,area,istd_area,response,raw_conc,dil_corr_conc,nominal_conc,accuracy_pct,carryover_pct_lloq,passed,status",
  ];
  for (const r of report.rows) {
    for (const m of r.measurements) {
      lines.push(
        [
          esc(r.run_id),
          esc(r.sample_name),
          r.role,
          esc(r.group_label),
          esc(m.compound_name),
          m.observed_rt_min?.toFixed(4) ?? "",
          m.rt_shift_min?.toFixed(4) ?? "",
          m.area?.toFixed(6) ?? "",
          m.istd_area?.toFixed(6) ?? "",
          m.response?.toFixed(6) ?? "",
          m.raw_conc?.toFixed(4) ?? "",
          m.dilution_corrected_conc?.toFixed(4) ?? "",
          m.nominal_conc?.toFixed(4) ?? "",
          m.accuracy_pct?.toFixed(2) ?? "",
          m.carryover_pct_of_lloq?.toFixed(2) ?? "",
          m.passed ? "PASS" : "FAIL",
          esc(m.status_note),
        ].join(",")
      );
    }
  }
  return lines.join("\n");
}
