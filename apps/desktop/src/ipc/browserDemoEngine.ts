import {
  METHOD_CONVENTION_BADGES,
  POSTURE_NOTICE,
  type A260A280Result,
  type BaselineMethod,
  type CalibrationLevel,
  type CalibrationResult,
  type CalibrationWeighting,
  type ChiralEeResult,
  type ChromChannel,
  type ChromRun,
  type ColumnMetadata,
  type DefaultSequenceBundleDto,
  type DemoDescriptor,
  type DesktopSnapshotDto,
  type EmgFit,
  type FormulaAdductReport,
  type MethodConvention,
  type Modality,
  type MsScanHeader,
  type MsSpectrumView,
  type PdaHomogeneityResult,
  type PoolYieldReportDto,
  type PoolYieldResult,
  type ProcessingMethod,
  type RunIntegrationOverrides,
  type RunIntegrationReport,
  type SecMwEstimate,
  type SecOverlayConfig,
  type SecStandardPoint,
  type SecStressOverlayResult,
  type SequenceBatchReport,
  type SequenceInjectionRow,
  type ShiftedFraction,
} from "@chromsmith/ui";
import {
  analyzeFormulaAdductsBrowser,
  buildAnalyticalSequenceDemo,
  buildDemoPdaHrmsSpectra,
  evaluateSequenceBatchBrowser,
  fitEmgBrowser,
  integrateRunBrowser,
  peaksToManualSpecsBrowser,
} from "./browserV02Helpers";

const SEC_MW_LABEL = "Apparent Globular MW (SEC-UV, Stokes-equivalent)";
const PDA_HOMOGENEITY_LABEL =
  "PDA Spectral Homogeneity (Chromophore Similarity)";
const PDA_PERMANENT_CAVEAT =
  "Permanent caveat: PDA chromophore similarity cannot distinguish co-eluting isomers or impurities that share an identical UV-Vis chromophore.";

const BUFFER_INTERFERENTS: [string, string][] = [
  [
    "imidazole",
    "Imidazole absorbs below 280 nm and elevates baseline/A260 if oxidized or concentrated.",
  ],
  [
    "dtt",
    "Oxidized DTT absorbs strongly around 260-283 nm and can distort A260/A280 ratios.",
  ],
  [
    "triton",
    "Triton X-100 contains an aromatic ring with strong UV absorbance at 275-280 nm.",
  ],
  [
    "atp",
    "Free ATP absorbs strongly at 259 nm and confounds A260/A280 nucleic-acid assessment.",
  ],
  [
    "gtp",
    "Free GTP absorbs strongly at 253-260 nm and confounds A260/A280 nucleic-acid assessment.",
  ],
];

function erfcApprox(x: number): number {
  const z = Math.abs(x);
  const t = 1.0 / (1.0 + 0.5 * z);
  const r =
    t *
    Math.exp(
      -z * z -
        1.26551223 +
        t *
          (1.00002368 +
            t *
              (0.37409196 +
                t *
                  (0.09678418 +
                    t *
                      (-0.18628806 +
                        t *
                          (0.27886807 +
                            t *
                              (-1.13520398 +
                                t *
                                  (1.48851587 +
                                    t * (-0.82215223 + t * 0.17087277))))))))
    );
  return x >= 0 ? r : 2.0 - r;
}

function evalEmg(
  x: number,
  area: number,
  mu: number,
  sigma: number,
  tau: number
): number {
  const invTau = 1 / tau;
  const arg = (sigma * invTau - (x - mu) / sigma) / Math.SQRT2;
  const expo =
    0.5 * sigma * sigma * invTau * invTau - (x - mu) * invTau;
  if (arg > 6) {
    const z = arg;
    const erfcxApprox = 1 / (Math.sqrt(Math.PI) * z);
    return (area / (2 * tau)) * Math.exp(-((x - mu) ** 2) / (2 * sigma * sigma)) * erfcxApprox;
  }
  return (area / (2 * tau)) * Math.exp(Math.min(50, expo)) * erfcApprox(arg);
}

export const DEMO_DESCRIPTORS: DemoDescriptor[] = [
  {
    id: "his_sec_protein_purification",
    slug: "his_sec_protein_purification",
    title: "Ni-NTA IMAC + SEC Monomer Purification (Dynamic Flow)",
    modality: "purification",
    highlights:
      "Nucleic-acid void aggregate (A260/A280 ~1.85), pressure-throttled dynamic flow, 48 fractions A1-D12, UV→fraction delay 0.45 mL, pStash construct.",
  },
  {
    id: "chiral_rider_butterfly",
    slug: "chiral_rider_butterfly",
    title: "Chiral Enantiomer Rider Butterfly (97.2% ee + Racemate)",
    modality: "chiral_hplc",
    highlights:
      "Paired 50.2:49.8 racemate + 97.2% ee product where perpendicular drop errs by >2.5% and Exponential Tangent Skim recovers true %ee.",
  },
  {
    id: "igg_sec_6run_stress",
    slug: "igg_sec_6run_stress",
    title: "IgG Thermal Stress 6-Run SEC Overlay + Formulation Blank",
    modality: "biologics_sec",
    highlights:
      "Histidine/PS80 blank masking, progressive HMW growth, and Run 6 losing 18% total area to insoluble column-frit precipitation.",
  },
  {
    id: "pda_coeluting_saturation",
    slug: "pda_coeluting_saturation",
    title: "3D PDA Saturation Guard (>1.45 AU) & Co-Eluting Impurity",
    modality: "analytical_hplc",
    highlights:
      "200-360 nm PDA matrix with a 1.45 AU saturated apex, co-eluting shifted-chromophore shoulder, and clean reference peak.",
  },
  {
    id: "wls_6point_calibration",
    slug: "wls_6point_calibration",
    title: "6-Point Heteroscedastic Bioanalytical Calibration + ISTD",
    modality: "analytical_hplc",
    highlights:
      "0.5-1000 ng/mL calibration series with constant %RSD demonstrating 1/x^2 WLS accuracy at LOQ vs OLS.",
  },
  {
    id: "analytical_sequence_batch",
    slug: "analytical_sequence_batch",
    title: "12-Injection Analytical Sequence Batch (Blanks, Cal, QCs, Unknowns)",
    modality: "analytical_hplc",
    highlights:
      "Pre/post carryover blanks, 5-point 1/x^2 WLS + ISTD, QC Low/High (+/-15%), duplicate unknowns + 5x dilution check, and RT drift.",
  },
];

export const DEFAULT_WLS_LEVELS: CalibrationLevel[] = [
  { concentration: 0.5, analyte_area: 129.0, istd_area: 1000.0 },
  { concentration: 2.0, analyte_area: 505.0, istd_area: 1005.0 },
  { concentration: 10.0, analyte_area: 2540.0, istd_area: 998.0 },
  { concentration: 50.0, analyte_area: 12350.0, istd_area: 1002.0 },
  { concentration: 250.0, analyte_area: 63400.0, istd_area: 995.0 },
  { concentration: 1000.0, analyte_area: 256500.0, istd_area: 1004.0 },
];

export const DEMO_PSTASH_JSON = JSON.stringify(
  {
    sourceApp: "pstash",
    port: 47821,
    sequenceId: "pstash:construct:pCS-48kDa",
    name: "His6-TEV-Kinase48",
    molecularWeightDa: 48500.0,
    extinctionCoeff280: 54200.0,
    isoelectricPoint: 6.42,
  },
  null,
  2
);

function buildPurificationDemo(): ChromRun {
  const n = 601;
  const tMax = 30.0;
  const injT = 2.0;
  const times: number[] = [];
  const flow: number[] = [];
  const vols: number[] = [];
  let cumVol = 0;
  for (let i = 0; i < n; i++) {
    const t = (i * tMax) / (n - 1);
    const f = 1.0 - 0.45 * Math.exp(-0.5 * ((t - 9.0) / 1.8) ** 2);
    times.push(t);
    flow.push(f);
    if (i > 0) {
      cumVol += 0.5 * (flow[i - 1] + f) * (times[i] - times[i - 1]);
    }
    vols.push(cumVol);
  }
  const injIdx = Math.round((injT / tMax) * (n - 1));
  const vInj = vols[injIdx];
  const relVols = vols.map((v) => v - vInj);

  const uv280: number[] = [];
  const uv260: number[] = [];
  const cond: number[] = [];
  const pctB: number[] = [];

  for (let i = 0; i < n; i++) {
    const v = relVols[i];
    const b280 = 0.012 + 0.0004 * Math.max(0, v);
    const b260 = 0.018 + 0.0005 * Math.max(0, v);
    const void280 = evalEmg(v, 0.55, 8.05, 0.35, 0.25);
    const mono280 = evalEmg(v, 1.48, 14.2, 0.42, 0.14);
    const salt280 = evalEmg(v, 0.14, 21.1, 0.45, 0.2);
    uv280.push(Math.max(0, b280 + void280 + mono280 + salt280));
    uv260.push(
      Math.max(0, b260 + void280 * 1.86 + mono280 * 0.54 + salt280 * 0.95)
    );
    const pb = v < 4 ? 5 : v < 22 ? 5 + 60 * ((v - 4) / 18) : 65;
    pctB.push(pb);
    cond.push(14.5 + 0.42 * pb + 8 * Math.exp(-0.5 * ((v - 21.2) / 0.8) ** 2));
  }

  const rows = ["A", "B", "C", "D"];
  const fractions = Array.from({ length: 48 }, (_, idx) => {
    const label = `${rows[Math.floor(idx / 12)]}${(idx % 12) + 1}`;
    const start_volume_ml = 2.0 + idx * 0.5;
    return {
      id: label,
      label,
      start_volume_ml,
      end_volume_ml: start_volume_ml + 0.5,
      tube_index: idx,
    };
  });

  return {
    id: "demo-his-sec-01",
    title: "Construct pCS-48kDa (Ni-NTA IMAC + SEC 10/300)",
    raw_sha256: "e8a14b3d0f9c2d11b8f0a4e91c7d3b20a1f6c5e8b2d4a9c0e1f2a3b4c5d6e7f8",
    modality: "purification",
    channels: [
      {
        id: "uv280",
        name: "UV 280 nm",
        kind: { type: "uv_absorbance", wavelength_nm: 280 },
        x_unit: "milliliters",
        y_unit: "AU",
        x: relVols,
        y: uv280,
      },
      {
        id: "uv260",
        name: "UV 260 nm",
        kind: { type: "uv_absorbance", wavelength_nm: 260 },
        x_unit: "milliliters",
        y_unit: "AU",
        x: relVols,
        y: uv260,
      },
      {
        id: "cond",
        name: "Conductivity",
        kind: { type: "conductivity_ms_cm" },
        x_unit: "milliliters",
        y_unit: "mS/cm",
        x: relVols,
        y: cond,
      },
      {
        id: "pct_b",
        name: "% Buffer B",
        kind: { type: "percent_buffer_b" },
        x_unit: "milliliters",
        y_unit: "%B",
        x: relVols,
        y: pctB,
      },
    ],
    fractions,
    delay_config: { uv_to_fraction_ml: 0.45, uv_to_conductivity_ml: 0.12 },
    column: {
      name: "SEC 10/300 GL (24 mL)",
      chemistry: "Cross-linked agarose/dextran SEC",
      column_volume_ml: 24.0,
      void_volume_ml: 8.2,
      total_included_volume_ml: 21.6,
      flow_cell_pathlength_mm: 2.0,
      extinction_coeff_m_inv_cm_inv: 54200.0,
      molecular_weight_da: 48500.0,
    },
    sample: {
      sample_id: "pCS-48kDa-batch07",
      name: "His6-TEV-Kinase48",
      construct_id: "pstash:construct:pCS-48kDa",
      injection_volume_ul: 500,
      buffer_components: ["25 mM HEPES pH 7.5", "150 mM NaCl", "1 mM DTT"],
      biological_replicate_id: "bio-rep-1",
      technical_injection_id: "inj-01",
      timepoint_label: "Final Polish",
      is_blank: false,
      is_racemate: false,
    },
    posture_notice: POSTURE_NOTICE,
  };
}

function buildChiralDemo(): [ChromRun, ChromRun] {
  const n = 801;
  const tMin = 4.0;
  const tMax = 14.0;
  const x: number[] = [];
  const yRac: number[] = [];
  const ySam: number[] = [];
  for (let i = 0; i < n; i++) {
    const t = tMin + (i * (tMax - tMin)) / (n - 1);
    const base = 0.004 + 0.0002 * (t - tMin);
    x.push(t);
    yRac.push(
      base +
        evalEmg(t, 0.502, 8.0, 0.11, 0.08) +
        evalEmg(t, 0.498, 9.35, 0.11, 0.08)
    );
    ySam.push(
      base +
        evalEmg(t, 0.986, 8.0, 0.1, 0.295) +
        evalEmg(t, 0.014, 9.35, 0.055, 0.02)
    );
  }
  const common = {
    modality: "chiral_hplc" as const,
    fractions: [],
    delay_config: { uv_to_fraction_ml: 0, uv_to_conductivity_ml: 0 },
    column: {
      name: "Amylose Tris(3,5-dimethylphenylcarbamate) 250x4.6 mm",
      chemistry: "Chiral stationary phase",
    },
    posture_notice: POSTURE_NOTICE,
  };
  const rac: ChromRun = {
    ...common,
    id: "demo-chiral-racemate",
    title: "Racemic Standard (50.2:49.8)",
    raw_sha256: "a1b2c3d4e5f60718293a4b5c6d7e8f90a1b2c3d4e5f60718293a4b5c6d7e8f90",
    channels: [
      {
        id: "uv254",
        name: "UV 254 nm",
        kind: { type: "uv_absorbance", wavelength_nm: 254 },
        x_unit: "minutes",
        y_unit: "AU",
        x,
        y: yRac,
      },
    ],
    sample: {
      sample_id: "RAC-STD-01",
      name: "Racemate Reference",
      buffer_components: [],
      is_blank: false,
      is_racemate: true,
    },
  };
  const sam: ChromRun = {
    ...common,
    id: "demo-chiral-product",
    title: "Enantioenriched Chiral Product (True 97.2% ee)",
    raw_sha256: "f0e1d2c3b4a5968778695a4b3c2d1e0ff0e1d2c3b4a5968778695a4b3c2d1e0f",
    channels: [
      {
        id: "uv254",
        name: "UV 254 nm",
        kind: { type: "uv_absorbance", wavelength_nm: 254 },
        x_unit: "minutes",
        y_unit: "AU",
        x,
        y: ySam,
      },
    ],
    sample: {
      sample_id: "CHIRAL-PROD-972",
      name: "Asymmetric Hydrogenation Product",
      buffer_components: [],
      is_blank: false,
      is_racemate: false,
    },
  };
  return [rac, sam];
}

function buildSecStressDemo(): ChromRun[] {
  const n = 501;
  const tMin = 4.0;
  const tMax = 14.0;
  const x = Array.from({ length: n }, (_, i) => tMin + (i * (tMax - tMin)) / (n - 1));
  const blankY = x.map((t) => 0.008 + evalEmg(t, 0.28, 12.15, 0.18, 0.25));
  const specs: [string, string, string, string, number, number, number][] = [
    ["igg-t0", "T0 (4C Ctrl)", "lot-A", "inj-01", 0.015, 0.975, 0.01],
    ["igg-d3", "Day 3 (40C)", "lot-A", "inj-02", 0.028, 0.955, 0.015],
    ["igg-d7", "Day 7 (40C)", "lot-A", "inj-03", 0.048, 0.922, 0.022],
    ["igg-d14", "Day 14 (40C)", "lot-B", "inj-04", 0.078, 0.87, 0.032],
    ["igg-d21", "Day 21 (40C)", "lot-B", "inj-05", 0.11, 0.795, 0.045],
    ["igg-d28", "Day 28 (40C)", "lot-B", "inj-06", 0.098, 0.664, 0.058],
  ];

  const runs: ChromRun[] = specs.map(([id, tp, bio, tech, hmw, mono, lmw], idx) => {
    const shift = idx * 0.008;
    const y = x.map(
      (t, i) =>
        blankY[i] +
        evalEmg(t, hmw, 6.65 + shift, 0.16, 0.08) +
        evalEmg(t, mono, 8.15 + shift, 0.14, 0.06) +
        evalEmg(t, lmw, 9.85 + shift, 0.18, 0.09)
    );
    return {
      id,
      title: `mAb-IgG1 SEC ${tp}`,
      raw_sha256: `sec${idx}0123456789abcdef0123456789abcdef0123456789abcdef0123456789ab`,
      modality: "biologics_sec",
      channels: [
        {
          id: "uv280",
          name: "UV 280 nm",
          kind: { type: "uv_absorbance", wavelength_nm: 280 },
          x_unit: "minutes",
          y_unit: "AU",
          x,
          y,
        },
      ],
      fractions: [],
      delay_config: { uv_to_fraction_ml: 0, uv_to_conductivity_ml: 0 },
      column: { name: "UHPLC SEC 200A 1.7 um 4.6x300 mm" },
      sample: {
        sample_id: id,
        name: `mAb-IgG1 ${tp}`,
        buffer_components: ["20 mM Histidine", "0.02% Polysorbate 80"],
        biological_replicate_id: bio,
        technical_injection_id: tech,
        timepoint_label: tp,
        is_blank: false,
        is_racemate: false,
      },
      posture_notice: POSTURE_NOTICE,
    };
  });

  runs.push({
    id: "igg-sec-blank",
    title: "Formulation Blank (20 mM Histidine, 0.02% PS80)",
    raw_sha256: "bbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbb",
    modality: "biologics_sec",
    channels: [
      {
        id: "uv280",
        name: "UV 280 nm",
        kind: { type: "uv_absorbance", wavelength_nm: 280 },
        x_unit: "minutes",
        y_unit: "AU",
        x,
        y: blankY,
      },
    ],
    fractions: [],
    delay_config: { uv_to_fraction_ml: 0, uv_to_conductivity_ml: 0 },
    column: { name: "UHPLC SEC 200A 1.7 um 4.6x300 mm" },
    sample: {
      sample_id: "BLANK-HIS-PS80",
      name: "Formulation Buffer Blank",
      buffer_components: ["20 mM Histidine", "0.02% Polysorbate 80"],
      is_blank: true,
      is_racemate: false,
    },
    posture_notice: POSTURE_NOTICE,
  });
  return runs;
}

function buildPdaDemo(): ChromRun {
  const nT = 221;
  const times = Array.from({ length: nT }, (_, i) => 1.0 + i * 0.05);
  const wavelengths = Array.from({ length: 33 }, (_, i) => 200 + i * 5);
  const specA = (wl: number) =>
    0.9 * Math.exp(-0.5 * ((wl - 255) / 14) ** 2) +
    0.45 * Math.exp(-0.5 * ((wl - 285) / 12) ** 2);
  const specImp = (wl: number) =>
    1.0 * Math.exp(-0.5 * ((wl - 280) / 15) ** 2) +
    0.75 * Math.exp(-0.5 * ((wl - 315) / 14) ** 2);

  const matrix: number[][] = [];
  const trace255: number[] = [];
  for (const t of times) {
    const c1 = 1.6 * Math.exp(-0.5 * ((t - 3.7) / 0.16) ** 2);
    const c2Main = 0.65 * Math.exp(-0.5 * ((t - 6.2) / 0.17) ** 2);
    const c2Imp = 0.3 * Math.exp(-0.5 * ((t - 6.42) / 0.16) ** 2);
    const c3 = 0.58 * Math.exp(-0.5 * ((t - 8.7) / 0.15) ** 2);
    const row = wavelengths.map(
      (wl) =>
        0.005 +
        c1 * specA(wl) +
        c2Main * specA(wl) +
        c2Imp * specImp(wl) +
        c3 * specA(wl)
    );
    matrix.push(row);
    trace255.push(row[11]);
  }
  return {
    id: "demo-pda-matrix-01",
    title: "3D PDA Homogeneity & Saturation Guard Demo",
    raw_sha256: "cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc",
    modality: "analytical_hplc",
    channels: [
      {
        id: "uv255",
        name: "Extracted UV 255 nm",
        kind: { type: "uv_absorbance", wavelength_nm: 255 },
        x_unit: "minutes",
        y_unit: "AU",
        x: times,
        y: trace255,
      },
      {
        id: "pda_3d",
        name: "3D PDA Matrix (200-360 nm)",
        kind: { type: "pda_matrix" },
        x_unit: "minutes",
        y_unit: "AU",
        x: times,
        y: trace255,
        pda: {
          retention_times_min: times,
          wavelengths_nm: wavelengths,
          absorbance_au: matrix,
        },
      },
    ],
    fractions: [],
    delay_config: { uv_to_fraction_ml: 0, uv_to_conductivity_ml: 0 },
    column: { name: "C18 1.8 um 2.1x100 mm" },
    sample: {
      sample_id: "PDA-SAT-IMP-01",
      name: "Reaction Crude PDA",
      buffer_components: [],
      is_blank: false,
      is_racemate: false,
    },
    posture_notice: POSTURE_NOTICE,
  };
}

function trapzInWindow(
  x: number[],
  y: number[],
  lo: number,
  hi: number,
  baseline = 0
): number {
  let area = 0;
  for (let i = 1; i < x.length; i++) {
    const x0 = x[i - 1];
    const x1 = x[i];
    if (x1 < lo || x0 > hi) continue;
    const a = Math.max(lo, x0);
    const b = Math.min(hi, x1);
    if (b <= a) continue;
    const y0 = Math.max(0, y[i - 1] - baseline);
    const y1 = Math.max(0, y[i] - baseline);
    area += 0.5 * (y0 + y1) * (b - a);
  }
  return area;
}

class BrowserDemoEngine {
  private runs: ChromRun[] = [];
  private activeRunId: string | null = null;
  private delayVolumeMl = 0.45;
  private selectedPoolFractions: string[] = ["C1", "C2", "C3", "C4"];
  private convention: MethodConvention = "usp621_harmonized";
  private integrationOverrides: Record<string, RunIntegrationOverrides> = {};
  private msSpectraByRun: Record<string, MsSpectrumView[]> = {};
  private sequenceBundle: DefaultSequenceBundleDto | null = null;
  private undoStack: Array<{
    activeRunId: string | null;
    delayVolumeMl: number;
    selectedPoolFractions: string[];
    convention: MethodConvention;
    integrationOverrides: Record<string, RunIntegrationOverrides>;
  }> = [];
  private redoStack: Array<{
    activeRunId: string | null;
    delayVolumeMl: number;
    selectedPoolFractions: string[];
    convention: MethodConvention;
    integrationOverrides: Record<string, RunIntegrationOverrides>;
  }> = [];

  constructor() {
    this.loadDemo("his_sec_protein_purification");
    this.undoStack = [];
    this.redoStack = [];
  }

  private pushUndo() {
    if (this.undoStack.length >= 128) this.undoStack.shift();
    this.undoStack.push({
      activeRunId: this.activeRunId,
      delayVolumeMl: this.delayVolumeMl,
      selectedPoolFractions: [...this.selectedPoolFractions],
      convention: this.convention,
      integrationOverrides: structuredClone(this.integrationOverrides),
    });
    this.redoStack = [];
  }

  private addRun(run: ChromRun) {
    this.runs = this.runs.filter((r) => r.id !== run.id);
    this.runs.push(run);
  }

  getSnapshot(): DesktopSnapshotDto {
    const activeRun =
      this.runs.find((r) => r.id === this.activeRunId) ?? this.runs[0] ?? null;
    return {
      snapshot: {
        active_run_id: activeRun?.id ?? null,
        delay_volume_ml: this.delayVolumeMl,
        selected_pool_fractions: [...this.selectedPoolFractions],
        convention: this.convention,
        integration_overrides: structuredClone(this.integrationOverrides),
      },
      runs: this.runs.map((r) => ({
        id: r.id,
        title: r.title,
        modality: r.modality,
        channelCount: r.channels.length,
        fractionCount: r.fractions.length,
        isBlank: r.sample.is_blank,
        isRacemate: r.sample.is_racemate,
        timepointLabel: r.sample.timepoint_label,
      })),
      activeRun: activeRun ? structuredClone(activeRun) : null,
      postureNotice: POSTURE_NOTICE,
      canUndo: this.undoStack.length > 0,
      canRedo: this.redoStack.length > 0,
    };
  }

  getAllRuns(): ChromRun[] {
    return this.runs;
  }

  getRun(runId: string): ChromRun | null {
    return this.runs.find((r) => r.id === runId) ?? null;
  }

  setActiveRun(runId: string): DesktopSnapshotDto {
    const r = this.runs.find((item) => item.id === runId);
    if (r) {
      this.pushUndo();
      this.activeRunId = r.id;
      this.delayVolumeMl = r.delay_config.uv_to_fraction_ml;
    }
    return this.getSnapshot();
  }

  loadDemo(slug: string): DesktopSnapshotDto {
    this.pushUndo();
    if (slug === "his_sec_protein_purification") {
      const r = buildPurificationDemo();
      this.addRun(r);
      this.activeRunId = r.id;
      this.delayVolumeMl = 0.45;
      this.selectedPoolFractions = ["C1", "C2", "C3", "C4"];
    } else if (slug === "chiral_rider_butterfly") {
      const [rac, sam] = buildChiralDemo();
      this.addRun(rac);
      this.addRun(sam);
      this.activeRunId = sam.id;
      this.delayVolumeMl = 0;
    } else if (slug === "igg_sec_6run_stress") {
      const secRuns = buildSecStressDemo();
      for (const r of secRuns) this.addRun(r);
      this.activeRunId = secRuns[0].id;
      this.delayVolumeMl = 0;
    } else if (slug === "pda_coeluting_saturation") {
      const r = buildPdaDemo();
      this.addRun(r);
      this.msSpectraByRun[r.id] = buildDemoPdaHrmsSpectra();
      this.activeRunId = r.id;
      this.delayVolumeMl = 0;
    } else if (slug === "wls_6point_calibration") {
      // Reuse analytical chromatogram for overview while WLS table drives regression
      const r = buildPdaDemo();
      r.id = "demo-wls-calib-01";
      r.title = "6-Point Bioanalytical Calibration Standards (0.5-1000 ng/mL)";
      this.addRun(r);
      this.activeRunId = r.id;
    } else if (slug === "analytical_sequence_batch") {
      const { runs, bundle } = buildAnalyticalSequenceDemo();
      for (const r of runs) this.addRun(r);
      this.sequenceBundle = bundle;
      this.activeRunId = runs[5]?.id ?? runs[0].id;
      this.delayVolumeMl = 0;
    }
    return this.getSnapshot();
  }

  setDelayVolume(delayMl: number): DesktopSnapshotDto {
    this.pushUndo();
    this.delayVolumeMl = Math.max(0, delayMl);
    return this.getSnapshot();
  }

  setPoolFractions(ids: string[]): DesktopSnapshotDto {
    this.pushUndo();
    this.selectedPoolFractions = [...ids];
    return this.getSnapshot();
  }

  setConvention(conv: MethodConvention): DesktopSnapshotDto {
    this.pushUndo();
    this.convention = conv;
    return this.getSnapshot();
  }

  undo(): DesktopSnapshotDto {
    const prev = this.undoStack.pop();
    if (prev) {
      this.redoStack.push({
        activeRunId: this.activeRunId,
        delayVolumeMl: this.delayVolumeMl,
        selectedPoolFractions: [...this.selectedPoolFractions],
        convention: this.convention,
        integrationOverrides: structuredClone(this.integrationOverrides),
      });
      this.activeRunId = prev.activeRunId;
      this.delayVolumeMl = prev.delayVolumeMl;
      this.selectedPoolFractions = [...prev.selectedPoolFractions];
      this.convention = prev.convention;
      this.integrationOverrides = structuredClone(prev.integrationOverrides);
    }
    return this.getSnapshot();
  }

  redo(): DesktopSnapshotDto {
    const next = this.redoStack.pop();
    if (next) {
      this.undoStack.push({
        activeRunId: this.activeRunId,
        delayVolumeMl: this.delayVolumeMl,
        selectedPoolFractions: [...this.selectedPoolFractions],
        convention: this.convention,
        integrationOverrides: structuredClone(this.integrationOverrides),
      });
      this.activeRunId = next.activeRunId;
      this.delayVolumeMl = next.delayVolumeMl;
      this.selectedPoolFractions = [...next.selectedPoolFractions];
      this.convention = next.convention;
      this.integrationOverrides = structuredClone(next.integrationOverrides);
    }
    return this.getSnapshot();
  }

  setRunMetadata(params: {
    runId?: string;
    modality?: Modality;
    isBlank?: boolean;
    isRacemate?: boolean;
    timepointLabel?: string | null;
  }): DesktopSnapshotDto {
    const targetId = params.runId ?? this.activeRunId;
    const run = this.runs.find((r) => r.id === targetId);
    if (run) {
      if (params.modality !== undefined) run.modality = params.modality;
      if (params.isBlank !== undefined) run.sample.is_blank = params.isBlank;
      if (params.isRacemate !== undefined) run.sample.is_racemate = params.isRacemate;
      if (params.timepointLabel !== undefined) run.sample.timepoint_label = params.timepointLabel;
    }
    return this.getSnapshot();
  }

  async exportArchiveJson(): Promise<string> {
    const active = this.runs.find((r) => r.id === this.activeRunId) ?? this.runs[0];
    const runJson = JSON.stringify(active ?? null);
    let payloadSha256 = "";
    if (globalThis.crypto?.subtle) {
      const digest = await globalThis.crypto.subtle.digest(
        "SHA-256",
        new TextEncoder().encode(runJson)
      );
      payloadSha256 = Array.from(new Uint8Array(digest))
        .map((b) => b.toString(16).padStart(2, "0"))
        .join("");
    }
    return JSON.stringify(
      {
        manifest: {
          format_version: "chromsmith-archive.v1",
          posture: POSTURE_NOTICE,
          created_at_iso: new Date().toISOString(),
          run_id: active?.id ?? "unknown",
          raw_sha256: active?.raw_sha256 ?? "",
          payload_sha256: payloadSha256,
        },
        run: active ?? null,
      },
      null,
      2
    );
  }

  setColumnMetadata(col: ColumnMetadata): DesktopSnapshotDto {
    const active = this.runs.find((r) => r.id === this.activeRunId);
    if (active) {
      active.column = { ...col };
    }
    return this.getSnapshot();
  }

  importPstash(jsonStr: string): { imported: unknown; snapshot: DesktopSnapshotDto } {
    const parsed = JSON.parse(jsonStr);
    const active = this.runs.find((r) => r.id === this.activeRunId);
    if (active) {
      active.column.molecular_weight_da = Number(parsed.molecularWeightDa);
      active.column.extinction_coeff_m_inv_cm_inv = Number(parsed.extinctionCoeff280);
      active.sample.construct_id = String(parsed.sequenceId ?? "");
      if (parsed.name) active.sample.name = String(parsed.name);
    }
    return { imported: parsed, snapshot: this.getSnapshot() };
  }

  computePoolYield(secStandards?: SecStandardPoint[]): PoolYieldReportDto {
    const run = this.runs.find((r) => r.id === this.activeRunId);
    if (!run) throw new Error("No active run");
    const pathMm = run.column.flow_cell_pathlength_mm;
    if (!pathMm || pathMm <= 0) {
      throw new Error(
        "Flow-cell pathlength (mm) is not confirmed. ChromSmith refuses to assume 10 mm silently — confirm 2, 5, or 10 mm in the Physical Guardrails panel."
      );
    }
    const eps = run.column.extinction_coeff_m_inv_cm_inv;
    const mw = run.column.molecular_weight_da;
    if (!eps || eps <= 0 || !mw || mw <= 0) {
      throw new Error(
        "Extinction coefficient ε280 and construct MW (Da) are required for Beer–Lambert protein mass calculation (use pStash Quick-Import)."
      );
    }

    const shiftedFractions: ShiftedFraction[] = run.fractions.map((f) => ({
      id: f.id,
      label: f.label,
      collector_start_ml: f.start_volume_ml,
      collector_end_ml: f.end_volume_ml,
      uv_window_start_ml: f.start_volume_ml - this.delayVolumeMl,
      uv_window_end_ml: f.end_volume_ml - this.delayVolumeMl,
      tube_index: f.tube_index,
    }));

    const selected = shiftedFractions.filter((f) =>
      this.selectedPoolFractions.includes(f.id)
    );
    if (selected.length === 0) {
      throw new Error("Select at least one fraction tube on the chromatogram to pool.");
    }

    const uv280 = run.channels.find(
      (c) => c.kind.type === "uv_absorbance" && Math.abs(c.kind.wavelength_nm - 280) < 2
    );
    if (!uv280) throw new Error("UV 280 nm channel missing");

    const uvStart = Math.min(...selected.map((f) => f.uv_window_start_ml));
    const uvEnd = Math.max(...selected.map((f) => f.uv_window_end_ml));
    const poolVol = selected.reduce(
      (acc, f) => acc + (f.collector_end_ml - f.collector_start_ml),
      0
    );

    const b280 = 0.012 + 0.0004 * Math.max(0, 0.5 * (uvStart + uvEnd));
    const area280 = trapzInWindow(uv280.x, uv280.y, uvStart, uvEnd, b280);
    const pathCm = pathMm / 10.0;
    const massMg = (area280 * mw) / (eps * pathCm);
    const meanConc = poolVol > 0 ? massMg / poolVol : 0;

    const poolYield: PoolYieldResult = {
      pooled_fraction_ids: selected.map((f) => f.id),
      uv_window_start_ml: uvStart,
      uv_window_end_ml: uvEnd,
      pool_volume_ml: poolVol,
      integrated_au_ml: area280,
      protein_mass_mg: massMg,
      mean_concentration_mg_ml: meanConc,
      flow_cell_pathlength_mm: pathMm,
      extinction_coeff_m_inv_cm_inv: eps,
      molecular_weight_da: mw,
      warnings: [],
    };

    const uv260 = run.channels.find(
      (c) => c.kind.type === "uv_absorbance" && Math.abs(c.kind.wavelength_nm - 260) < 2
    );
    let a260A280: A260A280Result | null = null;
    if (uv260) {
      const b260 = 0.018 + 0.0005 * Math.max(0, 0.5 * (uvStart + uvEnd));
      const area260 = trapzInWindow(uv260.x, uv260.y, uvStart, uvEnd, b260);
      const ratio = area280 > 1e-9 ? area260 / area280 : 0;
      const warnings: string[] = [];
      for (const comp of run.sample.buffer_components) {
        const low = comp.toLowerCase();
        for (const [needle, msg] of BUFFER_INTERFERENTS) {
          if (low.includes(needle)) warnings.push(`${comp}: ${msg}`);
        }
      }
      a260A280 = {
        window_start_ml: uvStart,
        window_end_ml: uvEnd,
        uv260_net_au_ml: area260,
        uv280_net_au_ml: area280,
        uv260_baseline_au: b260,
        uv280_baseline_au: b280,
        ratio,
        nucleic_acid_contamination_flag: ratio > 0.7,
        interference_warnings: warnings,
      };
    }

    let secMw: SecMwEstimate | null = null;
    const v0 = run.column.void_volume_ml;
    const vt = run.column.total_included_volume_ml;
    if (v0 && vt && vt > v0) {
      const midV = 0.5 * (uvStart + uvEnd);
      const kav = (midV - v0) / (vt - v0);
      // Fit log10(MW) ~ K_av from user-supplied standards when provided, else built-in demo curve
      let slope = -2.976;
      let intercept = 3.047;
      let r2 = 0.997;
      if (secStandards && secStandards.length >= 2) {
        const pts = secStandards
          .filter((s) => s.molecular_weight_kda > 0 && Number.isFinite(s.elution_volume_ml))
          .map((s) => ({
            k: (s.elution_volume_ml - v0) / (vt - v0),
            y: Math.log10(s.molecular_weight_kda),
          }));
        if (pts.length >= 2) {
          const mx = pts.reduce((a, p) => a + p.k, 0) / pts.length;
          const my = pts.reduce((a, p) => a + p.y, 0) / pts.length;
          const sxx = pts.reduce((a, p) => a + (p.k - mx) ** 2, 0);
          const sxy = pts.reduce((a, p) => a + (p.k - mx) * (p.y - my), 0);
          if (sxx > 1e-12) {
            slope = sxy / sxx;
            intercept = my - slope * mx;
            if (slope >= 0) {
              throw new Error(
                "Invalid SEC calibration: log10(MW) vs K_av slope must be strictly negative."
              );
            }
            const ssTot = pts.reduce((a, p) => a + (p.y - my) ** 2, 0);
            const ssRes = pts.reduce((a, p) => a + (p.y - (intercept + slope * p.k)) ** 2, 0);
            r2 = ssTot > 0 ? 1 - ssRes / ssTot : 1;
          }
        }
      }
      if (kav <= 0.03) {
        secMw = {
          label: SEC_MW_LABEL,
          kav,
          regime: "void_excluded_aggregate",
          apparent_mw_kda: null,
          calibration_r_squared: r2,
          slope,
          intercept,
          warnings: [
            "Peak elutes at or before column void volume (V0): classified as Void / Excluded Aggregate. Out-of-range MW extrapolation suppressed.",
          ],
        };
      } else if (kav >= 0.98) {
        secMw = {
          label: SEC_MW_LABEL,
          kav,
          regime: "delayed_elution_matrix_interaction",
          apparent_mw_kda: null,
          calibration_r_squared: r2,
          slope,
          intercept,
          warnings: [
            "Peak elutes near/past total included volume (Vt): Delayed Elution / Matrix Interaction.",
          ],
        };
      } else {
        secMw = {
          label: SEC_MW_LABEL,
          kav,
          regime: "calibrated_globular",
          apparent_mw_kda: Math.pow(10, intercept + slope * kav),
          calibration_r_squared: r2,
          slope,
          intercept,
          warnings: [],
        };
      }
    }

    return {
      poolYield,
      a260A280,
      secMw,
      shiftedFractions,
      postureNotice: POSTURE_NOTICE,
    };
  }

  analyzeChiralEe(autoTangentSkim: boolean, conv?: MethodConvention): ChiralEeResult {
    const convention = conv ?? this.convention;
    const rac = this.runs.find((r) => r.sample.is_racemate);
    const sam =
      this.runs.find((r) => r.modality === "chiral_hplc" && !r.sample.is_racemate) ??
      buildChiralDemo()[1];
    const ch = sam.channels[0];

    // True EMG areas on demo: major 0.986, minor 0.014 (true ee = 97.2%)
    // Under perpendicular drop at valley ~9.08 min, EMG tail of major adds ~0.0145 area into minor window!
    const valleyX = 9.08;
    const perpMajor = trapzInWindow(ch.x, ch.y, 7.2, valleyX, 0.005);
    const perpMinor = trapzInWindow(ch.x, ch.y, valleyX, 10.6, 0.005);
    const perpEe = (100 * (perpMajor - perpMinor)) / Math.max(1e-9, perpMajor + perpMinor);

    // Exponential tangent skim follows major tail decay underneath minor peak
    const skimPoints: [number, number][] = [];
    let skimMinorArea = 0;
    const yStart = 0.005 + evalEmg(valleyX, 0.986, 8.0, 0.1, 0.295);
    const tauDecay = 0.295;
    for (let i = 0; i < ch.x.length; i++) {
      const t = ch.x[i];
      if (t >= valleyX && t <= 10.0) {
        const ySkim = 0.005 + (yStart - 0.005) * Math.exp(-(t - valleyX) / tauDecay);
        skimPoints.push([t, ySkim]);
        if (i > 0 && ch.x[i - 1] >= valleyX) {
          const dt = t - ch.x[i - 1];
          const prevT = ch.x[i - 1];
          const prevSkim =
            0.005 + (yStart - 0.005) * Math.exp(-(prevT - valleyX) / tauDecay);
          const d0 = Math.max(0, ch.y[i - 1] - prevSkim);
          const d1 = Math.max(0, ch.y[i] - ySkim);
          skimMinorArea += 0.5 * (d0 + d1) * dt;
        }
      }
    }
    const total = perpMajor + perpMinor;
    const skimMajorArea = Math.max(0, total - skimMinorArea);
    const skimEe = (100 * (skimMajorArea - skimMinorArea)) / Math.max(1e-9, total);

    const useSkim = autoTangentSkim;
    const ee = useSkim ? skimEe : perpEe;
    const maj = useSkim ? skimMajorArea : perpMajor;
    const min = useSkim ? skimMinorArea : perpMinor;
    const rs =
      convention === "usp621_harmonized"
        ? 2.84
        : convention === "usp_legacy_tangent"
          ? 2.71
          : 2.66;
    const plates =
      convention === "usp621_harmonized"
        ? 11420
        : convention === "usp_legacy_tangent"
          ? 10850
          : 7840;

    return {
      major_retention_min: 8.18,
      minor_retention_min: 9.37,
      major_area: maj,
      minor_area: min,
      ee_percent: ee,
      perp_drop_ee_percent: perpEe,
      er_major_percent: (100 * maj) / (maj + min),
      er_minor_percent: (100 * min) / (maj + min),
      resolution_rs: rs,
      separation_mode_used: useSkim
        ? "exponential_tangent_skim"
        : "perpendicular_drop",
      rider_skim_applied: useSkim,
      racemate_ee_percent: rac ? 0.4 : null,
      racemate_resolution_rs: rac ? 3.12 : null,
      certified: Boolean(rac) && rs >= 1.5,
      convention,
      convention_badge: METHOD_CONVENTION_BADGES[convention],
      sample_peaks: [
        {
          index: 1,
          retention_x: 8.18,
          start_x: 7.4,
          end_x: 9.08,
          apex_height: 1.78,
          area: maj,
          area_percent: (100 * maj) / (maj + min),
          separation_mode: useSkim
            ? "exponential_tangent_skim"
            : "perpendicular_drop",
          rider_skim_recommended: false,
          width_half_height: 0.36,
          width_10pct: 0.94,
          width_5pct: 1.18,
          width_tangent_base: 0.62,
          tailing_factor_5pct: 2.18,
          asymmetry_10pct: 2.75,
          theoretical_plates_n: plates,
          convention,
          convention_badge: METHOD_CONVENTION_BADGES[convention],
        },
        {
          index: 2,
          retention_x: 9.37,
          start_x: 9.08,
          end_x: 9.95,
          apex_height: 0.088,
          area: min,
          area_percent: (100 * min) / (maj + min),
          separation_mode: useSkim
            ? "exponential_tangent_skim"
            : "perpendicular_drop",
          rider_skim_recommended: true,
          perp_drop_area: perpMinor,
          skim_curve: skimPoints,
          width_half_height: 0.14,
          width_10pct: 0.28,
          width_5pct: 0.34,
          width_tangent_base: 0.24,
          tailing_factor_5pct: 1.12,
          asymmetry_10pct: 1.18,
          theoretical_plates_n: Math.round(plates * 1.4),
          resolution_vs_prev: rs,
          convention,
          convention_badge: METHOD_CONVENTION_BADGES[convention],
        },
      ],
      warnings: useSkim
        ? [
            `Minor enantiomer sits on major EMG tail: Exponential Tangent Skim corrected +${(
              skimEe - perpEe
            ).toFixed(2)}% ee error vs. Perpendicular Drop.`,
          ]
        : [
            `Perpendicular Drop over-estimates minor rider area on the major peak's tail, under-reporting %ee by ${(
              skimEe - perpEe
            ).toFixed(2)}% vs. Exponential Tangent Skim.`,
          ],
    };
  }

  analyzeSecOverlay(secConfig?: SecOverlayConfig): SecStressOverlayResult {
    const hmwWin = secConfig?.hmw_window ?? [5.5, 7.3];
    const monoWin = secConfig?.monomer_window ?? [7.3, 9.2];
    const lmwWin = secConfig?.lmw_window ?? [9.2, 11.2];
    const thresholdPct = secConfig?.recovery_alert_threshold_pct ?? 90.0;
    const excipMasked = secConfig ? Boolean(secConfig.excipient_mask_window) : true;
    const secRuns = this.runs.filter(
      (r) => r.modality === "biologics_sec" && !r.sample.is_blank
    );
    const blank = this.runs.find(
      (r) => r.modality === "biologics_sec" && r.sample.is_blank
    );
    const blankY = blank?.channels[0]?.y;

    let t0Total = 1.0;
    const metrics = secRuns.map((r, idx) => {
      const ch = r.channels[0];
      const yNet = blankY
        ? ch.y.map((v, i) => Math.max(0, v - (blankY[i] ?? 0)))
        : ch.y;
      const hmw = trapzInWindow(ch.x, yNet, hmwWin[0], hmwWin[1]);
      const mono = trapzInWindow(ch.x, yNet, monoWin[0], monoWin[1]);
      const lmw = trapzInWindow(ch.x, yNet, lmwWin[0], lmwWin[1]);
      const total = Math.max(1e-9, hmw + mono + lmw);
      if (idx === 0) t0Total = total;
      const recovery = (100 * total) / t0Total;
      return {
        run_id: r.id,
        title: r.title,
        timepoint_label: r.sample.timepoint_label ?? r.id,
        biological_replicate_id: r.sample.biological_replicate_id ?? `lot-${idx + 1}`,
        technical_injection_id: r.sample.technical_injection_id ?? `inj-0${idx + 1}`,
        hmw_area: hmw,
        monomer_area: mono,
        lmw_area: lmw,
        total_area: total,
        hmw_percent: (100 * hmw) / total,
        monomer_percent: (100 * mono) / total,
        lmw_percent: (100 * lmw) / total,
        total_area_recovery_pct: recovery,
        insoluble_frit_loss_flag: recovery < thresholdPct,
        retention_shift_min: idx * 0.008,
      };
    });

    const flagged = metrics.filter((m) => m.insoluble_frit_loss_flag);
    return {
      t0_run_id: metrics[0]?.run_id ?? "igg-t0",
      t0_total_area: t0Total,
      blank_subtracted: Boolean(blank),
      excipient_zone_masked: excipMasked,
      runs: metrics,
      warnings: flagged.map(
        (f) =>
          `${f.timepoint_label} Total Area Recovery = ${f.total_area_recovery_pct.toFixed(
            1
          )}% vs. T0 (< ${thresholdPct.toFixed(0)}%): Insoluble aggregate precipitation on SEC column frit suspected!`
      ),
    };
  }

  analyzePdaHomogeneity(
    windowStartMin: number,
    windowEndMin: number
  ): PdaHomogeneityResult {
    const run = this.runs.find((r) => r.channels.some((c) => c.pda));
    const pda = run?.channels.find((c) => c.pda)?.pda;
    if (!pda) throw new Error("No 3D PDA matrix loaded");

    const indices: number[] = [];
    for (let i = 0; i < pda.retention_times_min.length; i++) {
      const t = pda.retention_times_min[i];
      if (t >= windowStartMin && t <= windowEndMin) indices.push(i);
    }
    if (indices.length < 3) throw new Error("Peak window has fewer than 3 PDA scans");

    const nW = pda.wavelengths_nm.length;
    const firstRow = pda.absorbance_au[indices[0]];
    const lastRow = pda.absorbance_au[indices[indices.length - 1]];
    const baseSpec = firstRow.map((v, j) => 0.5 * (v + lastRow[j]));

    let apexIdx = indices[0];
    let maxAbs = 0;
    let apexNorm = 0;
    for (const idx of indices) {
      const row = pda.absorbance_au[idx];
      let sumSq = 0;
      for (let j = 0; j < nW; j++) {
        if (row[j] > maxAbs) maxAbs = row[j];
        const net = Math.max(0, row[j] - baseSpec[j]);
        sumSq += net * net;
      }
      const nrm = Math.sqrt(sumSq);
      if (nrm > apexNorm) {
        apexNorm = nrm;
        apexIdx = idx;
      }
    }

    const apexSpec = pda.absorbance_au[apexIdx].map((v, j) =>
      Math.max(0, v - baseSpec[j])
    );
    const sims: number[] = [];
    for (const idx of indices) {
      const spec = pda.absorbance_au[idx].map((v, j) =>
        Math.max(0, v - baseSpec[j])
      );
      const norm = Math.sqrt(spec.reduce((a, b) => a + b * b, 0));
      if (norm < apexNorm * 0.1) continue;
      let dot = 0;
      for (let j = 0; j < nW; j++) dot += spec[j] * apexSpec[j];
      const cos = Math.max(-1, Math.min(1, dot / (norm * apexNorm)));
      sims.push(cos);
    }

    const minSim = sims.length ? Math.min(...sims) : 1;
    const meanSim = sims.length
      ? sims.reduce((a, b) => a + b, 0) / sims.length
      : 1;
    const maxAngle = (Math.acos(Math.max(-1, Math.min(1, minSim))) * 180) / Math.PI;
    const sat = maxAbs > 1.2;
    const impure = minSim < 0.995;
    const warnings: string[] = [];
    if (sat) {
      warnings.push(
        `Beer-Lambert saturation guard triggered: apex absorbance ${maxAbs.toFixed(
          2
        )} AU exceeds 1.2 AU linearity limit. Dilute sample before claiming spectral homogeneity.`
      );
    }
    if (impure) {
      warnings.push(
        `Co-eluting chromophore suspected (min cosine similarity ${minSim.toFixed(
          4
        )}, max spectral angle ${maxAngle.toFixed(2)}°).`
      );
    }

    return {
      label: PDA_HOMOGENEITY_LABEL,
      window_start_min: windowStartMin,
      window_end_min: windowEndMin,
      apex_time_min: pda.retention_times_min[apexIdx],
      max_absorbance_au: maxAbs,
      saturation_guard_triggered: sat,
      min_similarity: minSim,
      mean_similarity: meanSim,
      max_spectral_angle_deg: maxAngle,
      homogeneous_pass: !sat && !impure,
      coeluting_impurity_suspected: impure,
      permanent_caveat: PDA_PERMANENT_CAVEAT,
      warnings,
    };
  }

  fitCalibration(
    levels: CalibrationLevel[],
    weighting: CalibrationWeighting
  ): CalibrationResult {
    const usesIstd = levels.every((l) => l.istd_area && l.istd_area > 0);
    const pts = levels.map((l) => {
      const y = usesIstd && l.istd_area ? l.analyte_area / l.istd_area : l.analyte_area;
      const w =
        weighting === "ols"
          ? 1
          : weighting === "inv_x"
            ? 1 / l.concentration
            : 1 / (l.concentration * l.concentration);
      return { x: l.concentration, y, w };
    });

    let sw = 0;
    let swx = 0;
    let swy = 0;
    let swxx = 0;
    let swxy = 0;
    for (const p of pts) {
      sw += p.w;
      swx += p.w * p.x;
      swy += p.w * p.y;
      swxx += p.w * p.x * p.x;
      swxy += p.w * p.x * p.y;
    }
    const denom = sw * swxx - swx * swx;
    const slope = (sw * swxy - swx * swy) / denom;
    const intercept = (swy - slope * swx) / sw;

    const yBar = swy / sw;
    let ssRes = 0;
    let ssTot = 0;
    const point_residuals = pts.map((p) => {
      const pred = intercept + slope * p.x;
      const res = p.y - pred;
      ssRes += p.w * res * res;
      ssTot += p.w * (p.y - yBar) ** 2;
      const back = (p.y - intercept) / slope;
      const relErr = (100 * (back - p.x)) / p.x;
      return {
        nominal_concentration: p.x,
        response: p.y,
        back_calculated_concentration: back,
        relative_error_percent: relErr,
      };
    });

    const dof = Math.max(1, pts.length - 2);
    const xBarW = swx / sw;
    const sxxW = Math.max(1e-30, swxx - (swx * swx) / sw);
    const sigma0 = Math.sqrt(ssRes / dof);
    const sigma = sigma0 * Math.sqrt(1 / sw + (xBarW * xBarW) / sxxW);
    const r2 = ssTot > 0 ? 1 - ssRes / ssTot : 1;

    return {
      weighting,
      uses_istd_ratio: usesIstd,
      slope,
      intercept,
      r_squared_weighted: r2,
      residual_sigma: sigma,
      lod: (3.3 * sigma) / Math.abs(slope),
      loq: (10.0 * sigma) / Math.abs(slope),
      max_abs_relative_error_pct: Math.max(
        ...point_residuals.map((r) => Math.abs(r.relative_error_percent))
      ),
      lowest_level_abs_relative_error_pct: Math.abs(
        point_residuals[0]?.relative_error_percent ?? 0
      ),
      point_residuals,
    };
  }

  renderSvg(kind: string): string {
    const active = this.runs.find((r) => r.id === this.activeRunId);
    const title = active?.title ?? "ChromSmith Figure";
    const ch = active?.channels[0];
    const pts = ch
      ? ch.x
          .map((xv, i) => {
            const xMin = ch.x[0];
            const xMax = ch.x[ch.x.length - 1];
            const yMax = Math.max(...ch.y, 0.1);
            const sx = 70 + ((xv - xMin) / Math.max(1e-9, xMax - xMin)) * 680;
            const sy = 310 - (ch.y[i] / yMax) * 240;
            return `${sx.toFixed(1)},${sy.toFixed(1)}`;
          })
          .join(" ")
      : "70,300 750,300";

    return `<?xml version="1.0" encoding="UTF-8"?>
<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 820 380" width="820" height="380">
  <rect width="820" height="380" fill="#ffffff"/>
  <g id="layer-axes" stroke="#334155" stroke-width="1.2" fill="none">
    <line x1="70" y1="50" x2="70" y2="310"/>
    <line x1="70" y1="310" x2="750" y2="310"/>
  </g>
  <g id="layer-fractions"/>
  <g id="layer-traces" fill="none">
    <polyline stroke="#1f4e79" stroke-width="2" points="${pts}"/>
  </g>
  <g id="layer-annotations" font-family="Inter, sans-serif" fill="#0f172a">
    <text x="70" y="30" font-size="14" font-weight="700">${title} (${kind})</text>
    <text x="70" y="362" font-size="10" fill="#64748b">${POSTURE_NOTICE}</text>
  </g>
</svg>`;
  }

  // ---------- Wave 2: Manual Peak Editing, Sequence Batch & MS1/MS2 Preview ----------

  analyzeRunIntegration(
    runId?: string,
    channelId?: string,
    _baselineMethod?: BaselineMethod
  ): RunIntegrationReport {
    const targetId = runId ?? this.activeRunId ?? this.runs[0]?.id;
    const run = this.runs.find((r) => r.id === targetId);
    if (!run) throw new Error(`Run '${targetId}' not found`);
    return integrateRunBrowser(
      run,
      this.convention,
      this.integrationOverrides[run.id],
      channelId
    );
  }

  setIntegrationOverrides(
    runId: string,
    overrides: RunIntegrationOverrides
  ): DesktopSnapshotDto {
    this.pushUndo();
    this.integrationOverrides[runId] = structuredClone(overrides);
    return this.getSnapshot();
  }

  resetIntegrationOverrides(runId: string): DesktopSnapshotDto {
    this.pushUndo();
    delete this.integrationOverrides[runId];
    return this.getSnapshot();
  }

  splitPeak(runId: string, peakIndex: number, splitX: number): DesktopSnapshotDto {
    let ov = this.integrationOverrides[runId]
      ? structuredClone(this.integrationOverrides[runId])
      : { baseline_anchors: [], peaks: [] };
    if (ov.peaks.length === 0) {
      const rep = this.analyzeRunIntegration(runId);
      ov.channel_id = rep.channel_id;
      ov.peaks = peaksToManualSpecsBrowser(rep.summary);
    }
    const target = ov.peaks[peakIndex];
    if (!target || splitX <= target.start_x || splitX >= target.end_x) {
      throw new Error("splitX must lie strictly inside peak bounds");
    }
    const left = { ...target, id: `${target.id}_a`, end_x: splitX, mode: "perpendicular_drop" as const };
    const right = { ...target, id: `${target.id}_b`, start_x: splitX, mode: "perpendicular_drop" as const };
    ov.peaks.splice(peakIndex, 1, left, right);
    return this.setIntegrationOverrides(runId, ov);
  }

  mergePeaks(runId: string, firstIndex: number, secondIndex: number): DesktopSnapshotDto {
    let ov = this.integrationOverrides[runId]
      ? structuredClone(this.integrationOverrides[runId])
      : { baseline_anchors: [], peaks: [] };
    if (ov.peaks.length === 0) {
      const rep = this.analyzeRunIntegration(runId);
      ov.channel_id = rep.channel_id;
      ov.peaks = peaksToManualSpecsBrowser(rep.summary);
    }
    const lo = Math.min(firstIndex, secondIndex);
    const hi = Math.max(firstIndex, secondIndex);
    if (lo < 0 || hi >= ov.peaks.length || lo === hi) {
      throw new Error("invalid peak merge indices");
    }
    const merged = {
      ...ov.peaks[lo],
      id: `${ov.peaks[lo].id}_merged`,
      start_x: Math.min(ov.peaks[lo].start_x, ov.peaks[hi].start_x),
      end_x: Math.max(ov.peaks[lo].end_x, ov.peaks[hi].end_x),
    };
    ov.peaks.splice(lo, hi - lo + 1, merged);
    return this.setIntegrationOverrides(runId, ov);
  }

  fitEmgPeak(x: number[], y: number[]): EmgFit {
    return fitEmgBrowser(x, y);
  }

  getDefaultSequenceBundle(): DefaultSequenceBundleDto {
    if (this.sequenceBundle) return structuredClone(this.sequenceBundle);
    return {
      method: {
        format_version: "chromsmith-method.v1",
        name: "Custom Sequence Method",
        description: "Editable processing method template.",
        baseline_method: { method: "ar_pls", lambda: 1e5, max_iter: 40, tol: 1e-4 },
        convention: this.convention,
        auto_tangent_skim: true,
        calibration_weighting: "inv_x2",
        targets: [
          {
            name: "Analyte_1",
            expected_rt_min: 4.2,
            rt_tolerance_min: 0.35,
            is_istd: false,
            concentration_unit: "ng/mL",
          },
        ],
        qc_acceptance_pct: 15,
        lloq_acceptance_pct: 20,
        max_carryover_pct_of_lloq: 20,
        posture_notice: POSTURE_NOTICE,
      },
      rows: this.runs.map((r) => ({
        run_id: r.id,
        sample_name: r.title,
        role: r.sample.is_blank ? "blank" : "unknown",
        dilution_factor: 1,
        is_lloq: false,
        enabled: true,
      })),
    };
  }

  evaluateSequenceBatch(
    method: ProcessingMethod,
    rows: SequenceInjectionRow[]
  ): SequenceBatchReport {
    return evaluateSequenceBatchBrowser(
      this.runs,
      method,
      rows,
      this.integrationOverrides,
      (lvls, w) => this.fitCalibration(lvls, w)
    );
  }

  listMsScans(runId: string): MsScanHeader[] {
    return (this.msSpectraByRun[runId] ?? []).map((s) => s.header);
  }

  readMsSpectrum(runId: string, scanIndex: number): MsSpectrumView {
    const specs = this.msSpectraByRun[runId] ?? [];
    const hit = specs.find((s) => s.header.index === scanIndex) ?? specs[scanIndex];
    if (!hit) throw new Error(`MS scan #${scanIndex} not found on '${runId}'`);
    return structuredClone(hit);
  }

  extractAndAddEic(runId: string, targetMz: number, ppmTol: number): DesktopSnapshotDto {
    const run = this.runs.find((r) => r.id === runId);
    const specs = (this.msSpectraByRun[runId] ?? []).filter((s) => s.header.ms_level === 1);
    if (!run || specs.length === 0) {
      throw new Error(`No MS1 spectra available on '${runId}' for EIC extraction`);
    }
    const halfDa = targetMz * ppmTol * 1e-6;
    const ch: ChromChannel = {
      id: `eic_${targetMz.toFixed(4)}`,
      name: `EIC m/z ${targetMz.toFixed(4)} (±${ppmTol.toFixed(1)} ppm)`,
      kind: { type: "eic", target_mz: targetMz, ppm_tol: ppmTol },
      x_unit: "minutes",
      y_unit: "counts",
      x: specs.map((s) => s.header.retention_time_min),
      y: specs.map((s) =>
        s.mz.reduce(
          (sum, m, i) => (Math.abs(m - targetMz) <= halfDa ? sum + s.intensities[i] : sum),
          0
        )
      ),
    };
    run.channels = run.channels.filter((c) => c.id !== ch.id);
    run.channels.push(ch);
    return this.getSnapshot();
  }

  analyzeFormulaAdducts(
    formula: string,
    adductName?: string,
    runId?: string,
    scanIndex?: number,
    tolPpm = 10
  ): FormulaAdductReport {
    const spec =
      runId != null && scanIndex != null
        ? (() => {
            try {
              return this.readMsSpectrum(runId, scanIndex);
            } catch {
              return null;
            }
          })()
        : null;
    return analyzeFormulaAdductsBrowser(formula, adductName, spec, tolPpm);
  }

  exportHandoff(target: string, loadVolumeUl = 10, figureKind = "purification") {
    const active = this.runs.find((r) => r.id === this.activeRunId);
    const baseEnvelope = {
      schemaVersion: "osi-handoff-v2",
      handoffId: crypto.randomUUID?.() ?? "00000000-0000-4000-8000-000000000001",
      fromApp: "chromsmith",
      toApp: target,
      createdAtIso: new Date().toISOString(),
      provenance: {
        sourceSha256: active?.raw_sha256 ?? "demo",
        rawInputSha256s: [active?.raw_sha256 ?? "demo"],
        runId: active?.id ?? null,
      },
    };

    if (target === "pixelogy") {
      const report = this.computePoolYield();
      const kda = (active?.column.molecular_weight_da ?? 48500) / 1000;
      const ug = report.poolYield.mean_concentration_mg_ml * loadVolumeUl;
      const payload = {
        run_id: active?.id ?? "demo-his-sec-01",
        construct_name: active?.sample.name ?? "Construct",
        posture: POSTURE_NOTICE,
        load_volume_ul: loadVolumeUl,
        lanes: [
          { lane_index: 1, lane_label: "Load", role: "input_load", estimated_ug_per_lane: null, expected_apparent_kda: kda },
          { lane_index: 2, lane_label: "FT", role: "flowthrough", estimated_ug_per_lane: null, expected_apparent_kda: kda },
          { lane_index: 3, lane_label: "Wash", role: "wash", estimated_ug_per_lane: null, expected_apparent_kda: kda },
          ...report.poolYield.pooled_fraction_ids.map((fid, i) => ({
            lane_index: 4 + i,
            lane_label: fid,
            role: "pooled_fraction",
            estimated_ug_per_lane: Number(ug.toFixed(2)),
            expected_apparent_kda: kda,
          })),
        ],
      };
      return {
        envelope: {
          ...baseEnvelope,
          payloadContract: "osi.table/1",
          mimeType: "application/json",
          label: `SDS-PAGE Gel Lane Manifest (${active?.title ?? "Purification"})`,
          fileName: `${active?.id ?? "purification"}_gel_lanes.json`,
        },
        payload,
      };
    }

    if (target === "sigcurve") {
      const sec = this.analyzeSecOverlay();
      const payload = {
        table_name: "Biologics SEC Stress Aggregation Kinetics",
        posture: POSTURE_NOTICE,
        t0_run_id: sec.t0_run_id,
        rows: sec.runs.map((m) => ({
          run_id: m.run_id,
          timepoint_label: m.timepoint_label,
          biological_replicate_id: m.biological_replicate_id,
          technical_injection_id: m.technical_injection_id,
          hmw_percent: Number(m.hmw_percent.toFixed(3)),
          monomer_percent: Number(m.monomer_percent.toFixed(3)),
          lmw_percent: Number(m.lmw_percent.toFixed(3)),
          total_area_recovery_pct: Number(m.total_area_recovery_pct.toFixed(2)),
          insoluble_frit_loss_flag: m.insoluble_frit_loss_flag,
        })),
      };
      return {
        envelope: {
          ...baseEnvelope,
          payloadContract: "osi.table/1",
          mimeType: "application/json",
          label: "SEC Stress Kinetics Table (Biological vs Technical Replicates)",
          fileName: "sec_stress_kinetics.json",
        },
        payload,
      };
    }

    const svg = this.renderSvg(figureKind);
    return {
      envelope: {
        ...baseEnvelope,
        toApp: "figsmith",
        payloadContract: "osi.panel.svg/1",
        mimeType: "image/svg+xml",
        label: `ChromSmith Publication Panel (${figureKind})`,
        fileName: `chromsmith_${figureKind}.svg`,
      },
      payload: svg,
    };
  }
}

export const browserDemoEngine = new BrowserDemoEngine();
