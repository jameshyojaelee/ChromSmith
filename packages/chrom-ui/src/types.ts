export const POSTURE_NOTICE =
  "Research & Process-Development Use Only (Non-GMP Release)";

export type Modality =
  | "purification"
  | "analytical_hplc"
  | "biologics_sec"
  | "chiral_hplc"
  | "lc_ms";

export type AxisUnit = "minutes" | "seconds" | "milliliters" | "column_volumes";

export type MethodConvention =
  | "usp621_harmonized"
  | "usp_legacy_tangent"
  | "foley_dorsey_emg";

export const METHOD_CONVENTION_BADGES: Record<MethodConvention, string> = {
  usp621_harmonized: "USP <621> Harmonized / Ph. Eur. [FWHM, T@5%]",
  usp_legacy_tangent: "USP Legacy [Tangent, T@5%]",
  foley_dorsey_emg: "Foley-Dorsey EMG [As@10%]",
};

export type SeparationMode =
  | "baseline_resolved"
  | "perpendicular_drop"
  | "exponential_tangent_skim";

export interface ViewportSample {
  x: number;
  y: number;
}

export type ChannelKind =
  | { type: "uv_absorbance"; wavelength_nm: number }
  | { type: "conductivity_ms_cm" }
  | { type: "percent_buffer_b" }
  | { type: "pressure_mpa" }
  | { type: "flow_rate_ml_min" }
  | { type: "ph" }
  | { type: "tic" }
  | { type: "bpc" }
  | { type: "eic"; target_mz: number; ppm_tol: number }
  | { type: "srm"; transition: string }
  | { type: "pda_matrix" }
  | { type: "other"; label: string };

export interface PdaMatrixData {
  retention_times_min: number[];
  wavelengths_nm: number[];
  absorbance_au: number[][];
  intensity_unit?: string;
}

export interface SecStandardPoint {
  name: string;
  elution_volume_ml: number;
  molecular_weight_kda: number;
}

export interface SecOverlayConfig {
  hmw_window: [number, number];
  monomer_window: [number, number];
  lmw_window: [number, number];
  excipient_mask_window?: [number, number] | null;
  recovery_alert_threshold_pct: number;
}

export interface ChromChannel {
  id: string;
  name: string;
  kind: ChannelKind;
  x_unit: AxisUnit;
  y_unit: string;
  x: number[];
  y: number[];
  pda?: PdaMatrixData | null;
}

export interface FractionMark {
  id: string;
  label: string;
  start_volume_ml: number;
  end_volume_ml: number;
  start_time_min?: number | null;
  end_time_min?: number | null;
  tube_index: number;
}

export interface ColumnMetadata {
  name?: string | null;
  chemistry?: string | null;
  column_volume_ml?: number | null;
  void_volume_ml?: number | null;
  total_included_volume_ml?: number | null;
  flow_cell_pathlength_mm?: number | null;
  extinction_coeff_m_inv_cm_inv?: number | null;
  molecular_weight_da?: number | null;
}

export interface SampleMetadata {
  sample_id: string;
  name: string;
  construct_id?: string | null;
  injection_volume_ul?: number | null;
  concentration_mg_ml?: number | null;
  buffer_components: string[];
  biological_replicate_id?: string | null;
  technical_injection_id?: string | null;
  timepoint_label?: string | null;
  is_blank: boolean;
  is_racemate: boolean;
}

export interface ChromRun {
  id: string;
  title: string;
  raw_sha256: string;
  modality: Modality;
  channels: ChromChannel[];
  fractions: FractionMark[];
  delay_config: {
    uv_to_fraction_ml: number;
    uv_to_conductivity_ml: number;
  };
  column: ColumnMetadata;
  sample: SampleMetadata;
  posture_notice: string;
}

export interface SessionSnapshot {
  active_run_id: string | null;
  delay_volume_ml: number;
  selected_pool_fractions: string[];
  convention: MethodConvention;
  integration_overrides?: Record<string, RunIntegrationOverrides>;
}

export interface RunSummaryDto {
  id: string;
  title: string;
  modality: Modality;
  channelCount: number;
  fractionCount: number;
  isBlank: boolean;
  isRacemate: boolean;
  timepointLabel?: string | null;
}

export interface DesktopSnapshotDto {
  snapshot: SessionSnapshot;
  runs: RunSummaryDto[];
  activeRun: ChromRun | null;
  postureNotice: string;
  canUndo?: boolean;
  canRedo?: boolean;
}

export interface DemoDescriptor {
  id: string;
  slug: string;
  title: string;
  modality: Modality;
  highlights: string;
}

export interface ShiftedFraction {
  id: string;
  label: string;
  collector_start_ml: number;
  collector_end_ml: number;
  uv_window_start_ml: number;
  uv_window_end_ml: number;
  tube_index: number;
}

export interface PoolYieldResult {
  pooled_fraction_ids: string[];
  uv_window_start_ml: number;
  uv_window_end_ml: number;
  pool_volume_ml: number;
  integrated_au_ml: number;
  protein_mass_mg: number;
  mean_concentration_mg_ml: number;
  flow_cell_pathlength_mm: number;
  extinction_coeff_m_inv_cm_inv: number;
  molecular_weight_da: number;
  warnings: string[];
}

export interface A260A280Result {
  window_start_ml: number;
  window_end_ml: number;
  uv260_net_au_ml: number;
  uv280_net_au_ml: number;
  uv260_baseline_au: number;
  uv280_baseline_au: number;
  ratio: number;
  nucleic_acid_contamination_flag: boolean;
  interference_warnings: string[];
}

export interface SecMwEstimate {
  label: string;
  kav: number;
  regime:
    | "calibrated_globular"
    | "void_excluded_aggregate"
    | "delayed_elution_matrix_interaction";
  apparent_mw_kda?: number | null;
  calibration_r_squared: number;
  slope: number;
  intercept: number;
  warnings: string[];
}

export interface PoolYieldReportDto {
  poolYield: PoolYieldResult;
  a260A280?: A260A280Result | null;
  secMw?: SecMwEstimate | null;
  shiftedFractions: ShiftedFraction[];
  postureNotice: string;
}

export interface IntegratedPeak {
  index: number;
  retention_x: number;
  start_x: number;
  end_x: number;
  apex_height: number;
  area: number;
  area_percent: number;
  separation_mode: SeparationMode;
  rider_skim_recommended: boolean;
  perp_drop_area?: number | null;
  skim_curve?: [number, number][];
  width_half_height: number;
  width_10pct: number;
  width_5pct: number;
  width_tangent_base: number;
  tailing_factor_5pct: number;
  asymmetry_10pct: number;
  theoretical_plates_n: number;
  resolution_vs_prev?: number | null;
  convention: MethodConvention;
  convention_badge: string;
  label?: string | null;
  manual_edited?: boolean;
}

export interface IntegrationSummary {
  convention: MethodConvention;
  convention_badge: string;
  total_area: number;
  peaks: IntegratedPeak[];
  warnings: string[];
}

export interface ChiralEeResult {
  major_retention_min: number;
  minor_retention_min: number;
  major_area: number;
  minor_area: number;
  ee_percent: number;
  perp_drop_ee_percent: number;
  er_major_percent: number;
  er_minor_percent: number;
  resolution_rs: number;
  separation_mode_used: SeparationMode;
  rider_skim_applied: boolean;
  racemate_ee_percent?: number | null;
  racemate_resolution_rs?: number | null;
  certified: boolean;
  convention: MethodConvention;
  convention_badge: string;
  sample_peaks: IntegratedPeak[];
  warnings: string[];
}

export interface SecRunMetrics {
  run_id: string;
  title: string;
  timepoint_label: string;
  biological_replicate_id?: string | null;
  technical_injection_id?: string | null;
  hmw_area: number;
  monomer_area: number;
  lmw_area: number;
  total_area: number;
  hmw_percent: number;
  monomer_percent: number;
  lmw_percent: number;
  total_area_recovery_pct: number;
  insoluble_frit_loss_flag: boolean;
  retention_shift_min: number;
}

export interface SecStressOverlayResult {
  t0_run_id: string;
  t0_total_area: number;
  blank_subtracted: boolean;
  excipient_zone_masked: boolean;
  runs: SecRunMetrics[];
  warnings: string[];
}

export interface PdaHomogeneityResult {
  label: string;
  window_start_min: number;
  window_end_min: number;
  apex_time_min: number;
  max_absorbance_au: number;
  saturation_guard_triggered: boolean;
  min_similarity: number;
  mean_similarity: number;
  max_spectral_angle_deg: number;
  homogeneous_pass: boolean;
  coeluting_impurity_suspected: boolean;
  permanent_caveat: string;
  warnings: string[];
}

export type CalibrationWeighting = "ols" | "inv_x" | "inv_x2";

export interface CalibrationLevel {
  concentration: number;
  analyte_area: number;
  istd_area?: number | null;
}

export interface CalibrationPointResidual {
  nominal_concentration: number;
  response: number;
  back_calculated_concentration: number;
  relative_error_percent: number;
}

export interface CalibrationResult {
  weighting: CalibrationWeighting;
  uses_istd_ratio: boolean;
  slope: number;
  intercept: number;
  r_squared_weighted: number;
  residual_sigma: number;
  lod: number;
  loq: number;
  max_abs_relative_error_pct: number;
  lowest_level_abs_relative_error_pct: number;
  point_residuals: CalibrationPointResidual[];
}

export interface CanvasTrace {
  id: string;
  label: string;
  color: string;
  axis: "primary" | "secondary";
  samples: ViewportSample[];
  lineWidth?: number;
  dashed?: boolean;
  fillAlpha?: number;
  unit?: string;
}

export interface CanvasWindowHighlight {
  id: string;
  label: string;
  startX: number;
  endX: number;
  color: string;
}

export interface CanvasSkimOverlay {
  peakLabel: string;
  points: [number, number][];
  dropX?: number;
  mode: SeparationMode;
}

export interface AiStreamPayload {
  kind: "status" | "delta" | "done" | "error";
  request_id: string;
  phase?: string;
  text?: string;
  full_text?: string;
  message?: string;
}

// ---------- Wave 2: Manual Peak & Baseline Editing ----------

export type ManualPeakMode =
  | "auto"
  | "baseline_resolved"
  | "perpendicular_drop"
  | "exponential_tangent_skim"
  | "manual_baseline";

export interface ManualBaselineAnchor {
  x: number;
  y: number;
}

export interface ManualPeakSpec {
  id: string;
  label?: string | null;
  start_x: number;
  end_x: number;
  start_y?: number | null;
  end_y?: number | null;
  mode: ManualPeakMode;
}

export interface RunIntegrationOverrides {
  channel_id?: string | null;
  baseline_anchors: ManualBaselineAnchor[];
  peaks: ManualPeakSpec[];
  baseline_lambda?: number | null;
}

export interface RunIntegrationReport {
  run_id: string;
  channel_id: string;
  x: number[];
  y_raw: number[];
  baseline: number[];
  summary: IntegrationSummary;
  is_manual: boolean;
  baseline_anchors: ManualBaselineAnchor[];
  baseline_lambda?: number | null;
}

export type BaselineMethod =
  | { method: "ar_pls"; lambda: number; max_iter: number; tol: number }
  | { method: "as_ls"; lambda: number; p: number; max_iter: number }
  | { method: "rolling_ball"; window_points: number };

export interface EmgParams {
  area: number;
  mu: number;
  sigma: number;
  tau: number;
}

export interface EmgFit {
  params: EmgParams;
  r_squared: number;
  rmse: number;
  iterations: number;
  converged: boolean;
}

export interface EditablePeakOverlay {
  index: number;
  label?: string | null;
  retentionX: number;
  startX: number;
  endX: number;
  areaPercent: number;
  separationMode: SeparationMode;
  manualEdited?: boolean;
  skimCurve?: [number, number][];
}

export type CanvasEditTool =
  | "pan"
  | "edit_peaks"
  | "add_peak"
  | "split_peak"
  | "baseline_anchors";

// ---------- Wave 2: Sequence Batch Table & Processing Methods ----------

export type InjectionRole =
  | "blank"
  | "calibrant"
  | "qc"
  | "unknown"
  | "system_suitability";

export interface TargetCompoundSpec {
  name: string;
  expected_rt_min: number;
  rt_tolerance_min: number;
  is_istd: boolean;
  istd_name?: string | null;
  concentration_unit: string;
  channel_id?: string | null;
}

export interface ProcessingMethod {
  format_version: string;
  name: string;
  description: string;
  baseline_method: BaselineMethod;
  convention: MethodConvention;
  auto_tangent_skim: boolean;
  calibration_weighting: CalibrationWeighting;
  targets: TargetCompoundSpec[];
  qc_acceptance_pct: number;
  lloq_acceptance_pct: number;
  max_carryover_pct_of_lloq: number;
  min_resolution_rs?: number | null;
  max_tailing_5pct?: number | null;
  min_plates_n?: number | null;
  posture_notice: string;
}

export interface SequenceInjectionRow {
  run_id: string;
  sample_name: string;
  role: InjectionRole;
  group_label?: string | null;
  nominal_conc?: number | null;
  nominal_conc_by_compound?: Record<string, number>;
  dilution_factor: number;
  is_lloq: boolean;
  enabled: boolean;
}

export interface SequencePeakMeasurement {
  compound_name: string;
  found: boolean;
  observed_rt_min?: number | null;
  rt_shift_min?: number | null;
  area?: number | null;
  istd_area?: number | null;
  response?: number | null;
  raw_conc?: number | null;
  dilution_corrected_conc?: number | null;
  nominal_conc?: number | null;
  accuracy_pct?: number | null;
  relative_error_pct?: number | null;
  plates_n?: number | null;
  tailing_5pct?: number | null;
  resolution_rs?: number | null;
  carryover_pct_of_lloq?: number | null;
  passed: boolean;
  status_note: string;
}

export interface SequenceRowResult {
  run_id: string;
  sample_name: string;
  role: InjectionRole;
  group_label: string;
  dilution_factor: number;
  is_lloq: boolean;
  enabled: boolean;
  manual_override_applied: boolean;
  measurements: SequencePeakMeasurement[];
  row_passed: boolean;
}

export interface SequenceCompoundCalibration {
  compound_name: string;
  concentration_unit: string;
  istd_name?: string | null;
  lloq_nominal?: number | null;
  lloq_mean_area?: number | null;
  max_blank_carryover_pct_of_lloq?: number | null;
  carryover_passed: boolean;
  calibration?: CalibrationResult | null;
  warnings: string[];
}

export interface SequenceGroupSummary {
  group_label: string;
  compound_name: string;
  n: number;
  mean_conc?: number | null;
  sd_conc?: number | null;
  rsd_pct?: number | null;
  mean_accuracy_pct?: number | null;
  passed_count: number;
  failed_count: number;
  group_passed: boolean;
}

export interface SequenceBatchReport {
  method_name: string;
  convention: MethodConvention;
  convention_badge: string;
  posture_notice: string;
  calibrations: SequenceCompoundCalibration[];
  rows: SequenceRowResult[];
  group_summaries: SequenceGroupSummary[];
  overall_passed: boolean;
  warnings: string[];
}

export interface DefaultSequenceBundleDto {
  method: ProcessingMethod;
  rows: SequenceInjectionRow[];
}

// ---------- Wave 2: MS1/MS2 Spectrum Inspection & Adduct / Isotope Matching ----------

export interface MsScanHeader {
  index: number;
  id: string;
  ms_level: number;
  retention_time_min: number;
  polarity: string;
  representation: string;
  tic: number;
  base_peak_mz?: number | null;
  base_peak_intensity?: number | null;
  precursor_mz?: number | null;
  isolation_window_target_mz?: number | null;
  collision_energy_ev?: number | null;
}

export interface MsSpectrumView {
  header: MsScanHeader;
  mz: number[];
  intensities: number[];
  total_peaks: number;
  truncated: boolean;
}

export interface EsiAdductIon {
  name: string;
  polarity: string;
  charge: number;
  theoretical_mz: number;
  formula: string;
}

export interface IsotopePeakMatch {
  theoretical_mz: number;
  theoretical_intensity: number;
  observed_mz: number | null;
  observed_intensity: number;
  mass_error_ppm: number | null;
  mass_error_mda: number | null;
}

export interface HrmsMatchReport {
  tolerance_ppm: number;
  monoisotopic_error_ppm: number | null;
  mean_abs_error_ppm: number | null;
  max_abs_error_ppm: number | null;
  isotope_cosine: number;
  matched_peaks: number;
  total_peaks: number;
  peak_matches: IsotopePeakMatch[];
  passed: boolean;
  summary: string;
}

export interface FormulaAdductReport {
  input_formula: string;
  normalized_hill: string;
  exact_monoisotopic_mass: number;
  average_mw: number;
  adducts: EsiAdductIon[];
  isotope_envelope: [number, number][];
  matched_adduct?: string | null;
  hrms_match?: HrmsMatchReport | null;
}
