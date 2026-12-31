use std::collections::HashMap;
use std::path::PathBuf;
use std::sync::{Arc, RwLock};

use chrom_dsp::{
    BaselineMethod, IntegrationSummary, MethodConvention, PeakDetectionConfig, PoolYieldResult,
    compute_baseline, compute_pool_yield, detect_and_integrate_peaks,
    integrate_with_manual_overrides, merge_manual_peaks, peaks_to_manual_specs, split_manual_peak,
};
use chrom_io::{IoLimits, MsScanHeader, MsSpectrumView, OsiIndexedMzmlAdapter};
use chrom_model::{
    AxisUnit, ChannelKind, ChromChannel, ChromRun, ColumnMetadata, ManualBaselineAnchor, Modality,
    RunIntegrationOverrides,
};
use chrom_render::render_purification_figure_1a;
use serde::{Deserialize, Serialize};

use crate::demos::{DemoDatasetId, demo_pda_hrms_spectra, load_demo_runs};
use crate::error::ChromEngineError;
use crate::handoff::{PStashConstructImport, import_pstash_construct};
use crate::pyramid::{MinMaxPyramid, ViewportSample};

/// Serializable snapshot of mutable UI/session state for undo/redo and Desktop/CLI UI sync.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SessionSnapshot {
    pub active_run_id: Option<String>,
    pub delay_volume_ml: f64,
    pub selected_pool_fractions: Vec<String>,
    pub convention: MethodConvention,
    #[serde(default)]
    pub integration_overrides: HashMap<String, RunIntegrationOverrides>,
}

/// Backing MS spectrum source for a loaded run (intentionally excluded from undo snapshots).
#[derive(Debug, Clone)]
enum MzmlSource {
    FilePath(PathBuf),
    InMemorySpectra(Vec<MsSpectrumView>),
}

/// Full analytical integration report for one run/channel including effective baseline & manual state.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct RunIntegrationReport {
    pub run_id: String,
    pub channel_id: String,
    pub x: Vec<f64>,
    pub y_raw: Vec<f64>,
    pub baseline: Vec<f64>,
    pub summary: IntegrationSummary,
    pub is_manual: bool,
    pub baseline_anchors: Vec<ManualBaselineAnchor>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub baseline_lambda: Option<f64>,
}

#[derive(Debug)]
struct SessionInner {
    runs: Vec<ChromRun>,
    pyramids: HashMap<(String, String), MinMaxPyramid>,
    mzml_sources: HashMap<String, MzmlSource>,
    state: SessionSnapshot,
    undo_stack: Vec<SessionSnapshot>,
    redo_stack: Vec<SessionSnapshot>,
}

/// Thread-safe ChromSmith application session managing multi-run workspace,
/// interactive UV→fraction delay volume (`delay_volume_ml`), pool fraction selection,
/// Pharmacopeia method convention switching, undo/redo, and 120 Hz `MinMaxPyramid` caches.
#[derive(Debug, Clone)]
pub struct ChromSession {
    inner: Arc<RwLock<SessionInner>>,
}

impl Default for ChromSession {
    fn default() -> Self {
        Self::new()
    }
}

impl ChromSession {
    /// Create an empty thread-safe session defaulting to `USP <621> Harmonized`.
    pub fn new() -> Self {
        Self {
            inner: Arc::new(RwLock::new(SessionInner {
                runs: Vec::new(),
                pyramids: HashMap::new(),
                mzml_sources: HashMap::new(),
                state: SessionSnapshot {
                    active_run_id: None,
                    delay_volume_ml: 0.0,
                    selected_pool_fractions: Vec::new(),
                    convention: MethodConvention::Usp621Harmonized,
                    integration_overrides: HashMap::new(),
                },
                undo_stack: Vec::new(),
                redo_stack: Vec::new(),
            })),
        }
    }

    /// Add an immutable `ChromRun` into the workspace, pre-building its `MinMaxPyramid`s.
    pub fn add_run(&self, run: ChromRun) -> Result<String, ChromEngineError> {
        run.validate_finite()?;
        let id = run.id.clone();
        let delay = run.delay_config.uv_to_fraction_ml;
        let mut guard = self
            .inner
            .write()
            .map_err(|_| ChromEngineError::LockPoisoned)?;

        // Clear any stale pyramid entries for this run ID before inserting updated channels
        guard.pyramids.retain(|(rid, _), _| rid != &id);
        for ch in &run.channels {
            let pyr = MinMaxPyramid::build(ch.x.clone(), ch.y_in_au());
            guard.pyramids.insert((id.clone(), ch.id.clone()), pyr);
        }
        if let Some(ov) = run.integration_overrides.clone() {
            guard.state.integration_overrides.insert(id.clone(), ov);
        } else {
            guard.state.integration_overrides.remove(&id);
        }
        guard.runs.retain(|r| r.id != id);
        guard.runs.push(run);
        if guard.state.active_run_id.is_none() {
            guard.state.active_run_id = Some(id.clone());
            guard.state.delay_volume_ml = delay;
        }
        Ok(id)
    }

    /// Load one of the 6 built-in deterministic dirty wet-lab demo datasets.
    pub fn load_demo(&self, id: DemoDatasetId) -> Result<Vec<String>, ChromEngineError> {
        let demo_runs = load_demo_runs(id);
        let mut ids = Vec::with_capacity(demo_runs.len());
        for r in demo_runs {
            ids.push(self.add_run(r)?);
        }
        if id == DemoDatasetId::PdaCoelutingSaturation
            && let Some(first_id) = ids.first()
        {
            self.register_in_memory_ms_spectra(first_id, demo_pda_hrms_spectra())?;
        }
        if let Some(first_id) = ids.first() {
            self.set_active_run(first_id)?;
        }
        Ok(ids)
    }

    /// Return a cloned snapshot of current session controls.
    pub fn snapshot(&self) -> Result<SessionSnapshot, ChromEngineError> {
        let guard = self
            .inner
            .read()
            .map_err(|_| ChromEngineError::LockPoisoned)?;
        Ok(guard.state.clone())
    }

    /// List all run IDs currently loaded in the workspace.
    pub fn run_ids(&self) -> Result<Vec<String>, ChromEngineError> {
        let guard = self
            .inner
            .read()
            .map_err(|_| ChromEngineError::LockPoisoned)?;
        Ok(guard.runs.iter().map(|r| r.id.clone()).collect())
    }

    /// Fetch a cloned `ChromRun` by ID.
    pub fn get_run(&self, run_id: &str) -> Result<ChromRun, ChromEngineError> {
        let guard = self
            .inner
            .read()
            .map_err(|_| ChromEngineError::LockPoisoned)?;
        guard
            .runs
            .iter()
            .find(|r| r.id == run_id)
            .cloned()
            .ok_or_else(|| ChromEngineError::RunNotFound(run_id.to_string()))
    }

    /// Fetch a cloned copy of the currently active `ChromRun`.
    pub fn active_run(&self) -> Result<ChromRun, ChromEngineError> {
        let guard = self
            .inner
            .read()
            .map_err(|_| ChromEngineError::LockPoisoned)?;
        let active_id = guard
            .state
            .active_run_id
            .as_deref()
            .ok_or(ChromEngineError::NoActiveRun)?;
        guard
            .runs
            .iter()
            .find(|r| r.id == active_id)
            .cloned()
            .ok_or_else(|| ChromEngineError::RunNotFound(active_id.to_string()))
    }

    /// Switch the active run (pushes undo checkpoint).
    pub fn set_active_run(&self, run_id: &str) -> Result<(), ChromEngineError> {
        let mut guard = self
            .inner
            .write()
            .map_err(|_| ChromEngineError::LockPoisoned)?;
        let delay = guard
            .runs
            .iter()
            .find(|r| r.id == run_id)
            .map(|r| r.delay_config.uv_to_fraction_ml)
            .ok_or_else(|| ChromEngineError::RunNotFound(run_id.to_string()))?;
        push_undo(&mut guard);
        guard.state.active_run_id = Some(run_id.to_string());
        guard.state.delay_volume_ml = delay;
        guard.state.selected_pool_fractions.clear();
        Ok(())
    }

    /// Update interactive UV-to-fraction tubing delay volume (`mL`) with undo tracking.
    pub fn set_delay_volume(&self, delay_ml: f64) -> Result<(), ChromEngineError> {
        if !delay_ml.is_finite() || delay_ml < 0.0 {
            return Err(ChromEngineError::Dsp(chrom_dsp::ChromDspError::InvalidInput(
                format!("delay_ml must be finite and >= 0, got {delay_ml}"),
            )));
        }
        let mut guard = self
            .inner
            .write()
            .map_err(|_| ChromEngineError::LockPoisoned)?;
        push_undo(&mut guard);
        guard.state.delay_volume_ml = delay_ml;
        Ok(())
    }

    /// Update selected pooled fraction IDs with undo tracking.
    pub fn set_pool_fractions(&self, fraction_ids: Vec<String>) -> Result<(), ChromEngineError> {
        let mut guard = self
            .inner
            .write()
            .map_err(|_| ChromEngineError::LockPoisoned)?;
        push_undo(&mut guard);
        guard.state.selected_pool_fractions = fraction_ids;
        Ok(())
    }

    /// Switch active Pharmacopeia method convention with undo tracking.
    pub fn set_convention(&self, convention: MethodConvention) -> Result<(), ChromEngineError> {
        let mut guard = self
            .inner
            .write()
            .map_err(|_| ChromEngineError::LockPoisoned)?;
        push_undo(&mut guard);
        guard.state.convention = convention;
        Ok(())
    }

    /// Return cloned copies of all runs currently loaded in the workspace.
    pub fn all_runs(&self) -> Result<Vec<ChromRun>, ChromEngineError> {
        let guard = self
            .inner
            .read()
            .map_err(|_| ChromEngineError::LockPoisoned)?;
        Ok(guard.runs.clone())
    }

    /// Explicitly update column & flow-cell physical metadata on the active run (or named run).
    /// Never silently defaults `column_volume_ml` or `flow_cell_pathlength_mm`.
    /// Validates that any supplied physical values are finite and strictly positive.
    pub fn set_column_metadata(
        &self,
        run_id: Option<&str>,
        column: ColumnMetadata,
    ) -> Result<ColumnMetadata, ChromEngineError> {
        let checks = [
            ("column_volume_ml", column.column_volume_ml),
            ("void_volume_ml", column.void_volume_ml),
            ("total_included_volume_ml", column.total_included_volume_ml),
            ("flow_cell_pathlength_mm", column.flow_cell_pathlength_mm),
            (
                "extinction_coeff_m_inv_cm_inv",
                column.extinction_coeff_m_inv_cm_inv,
            ),
            ("molecular_weight_da", column.molecular_weight_da),
        ];
        for (name, val) in checks {
            if let Some(v) = val
                && (!v.is_finite() || v <= 0.0)
            {
                return Err(ChromEngineError::Dsp(chrom_dsp::ChromDspError::InvalidInput(
                    format!("{name} must be finite and > 0, got {v}"),
                )));
            }
        }
        let mut guard = self
            .inner
            .write()
            .map_err(|_| ChromEngineError::LockPoisoned)?;
        let target_id = match run_id {
            Some(id) => id.to_string(),
            None => guard
                .state
                .active_run_id
                .clone()
                .ok_or(ChromEngineError::NoActiveRun)?,
        };
        let run = guard
            .runs
            .iter_mut()
            .find(|r| r.id == target_id)
            .ok_or_else(|| ChromEngineError::RunNotFound(target_id.clone()))?;
        run.column = column.clone();
        Ok(column)
    }

    /// Update classification/sample flags on a run so user-imported files can be tagged for
    /// Chiral HPLC (`is_racemate`), Biologics SEC (`is_blank`, `timepoint_label`), Purification, or LC-MS.
    pub fn set_run_metadata(
        &self,
        run_id: Option<&str>,
        modality: Option<Modality>,
        is_blank: Option<bool>,
        is_racemate: Option<bool>,
        timepoint_label: Option<Option<String>>,
    ) -> Result<(), ChromEngineError> {
        let mut guard = self
            .inner
            .write()
            .map_err(|_| ChromEngineError::LockPoisoned)?;
        let target_id = match run_id {
            Some(id) => id.to_string(),
            None => guard
                .state
                .active_run_id
                .clone()
                .ok_or(ChromEngineError::NoActiveRun)?,
        };
        let run = guard
            .runs
            .iter_mut()
            .find(|r| r.id == target_id)
            .ok_or(ChromEngineError::RunNotFound(target_id))?;
        if let Some(m) = modality {
            run.modality = m;
        }
        if let Some(b) = is_blank {
            run.sample.is_blank = b;
        }
        if let Some(r) = is_racemate {
            run.sample.is_racemate = r;
        }
        if let Some(tp) = timepoint_label {
            run.sample.timepoint_label = tp;
        }
        Ok(())
    }

    /// Return whether an undo checkpoint is available.
    pub fn can_undo(&self) -> Result<bool, ChromEngineError> {
        let guard = self
            .inner
            .read()
            .map_err(|_| ChromEngineError::LockPoisoned)?;
        Ok(!guard.undo_stack.is_empty())
    }

    /// Return whether a redo checkpoint is available.
    pub fn can_redo(&self) -> Result<bool, ChromEngineError> {
        let guard = self
            .inner
            .read()
            .map_err(|_| ChromEngineError::LockPoisoned)?;
        Ok(!guard.redo_stack.is_empty())
    }

    /// Import a `pStash` construct JSON payload onto the active run without touching flow-cell pathlength.
    pub fn import_pstash_to_active(
        &self,
        json_str: &str,
    ) -> Result<PStashConstructImport, ChromEngineError> {
        let mut guard = self
            .inner
            .write()
            .map_err(|_| ChromEngineError::LockPoisoned)?;
        let active_id = guard
            .state
            .active_run_id
            .clone()
            .ok_or(ChromEngineError::NoActiveRun)?;
        let run = guard
            .runs
            .iter_mut()
            .find(|r| r.id == active_id)
            .ok_or_else(|| ChromEngineError::RunNotFound(active_id.clone()))?;
        import_pstash_construct(json_str, Some(run))
    }

    /// Undo the most recent session control change. Returns `true` if a state was restored.
    pub fn undo(&self) -> Result<bool, ChromEngineError> {
        let mut guard = self
            .inner
            .write()
            .map_err(|_| ChromEngineError::LockPoisoned)?;
        if let Some(prev) = guard.undo_stack.pop() {
            let cur = guard.state.clone();
            guard.redo_stack.push(cur);
            guard.state = prev;
            Ok(true)
        } else {
            Ok(false)
        }
    }

    /// Redo a previously undone session control change. Returns `true` if a state was restored.
    pub fn redo(&self) -> Result<bool, ChromEngineError> {
        let mut guard = self
            .inner
            .write()
            .map_err(|_| ChromEngineError::LockPoisoned)?;
        if let Some(next) = guard.redo_stack.pop() {
            let cur = guard.state.clone();
            guard.undo_stack.push(cur);
            guard.state = next;
            Ok(true)
        } else {
            Ok(false)
        }
    }

    /// Query the lossless `MinMaxPyramid` for a channel viewport `[x_start, x_end]`.
    pub fn query_channel_viewport(
        &self,
        run_id: &str,
        channel_id: &str,
        x_start: f64,
        x_end: f64,
        target_pixels: usize,
    ) -> Result<Vec<ViewportSample>, ChromEngineError> {
        let guard = self
            .inner
            .read()
            .map_err(|_| ChromEngineError::LockPoisoned)?;
        let pyr = guard
            .pyramids
            .get(&(run_id.to_string(), channel_id.to_string()))
            .ok_or_else(|| {
                ChromEngineError::RunNotFound(format!("{run_id}:{channel_id}"))
            })?;
        Ok(pyr.query_viewport(x_start, x_end, target_pixels))
    }

    /// Run peak detection and integration on the active run's primary channel using
    /// the session's active Pharmacopeia `MethodConvention`.
    pub fn analyze_active_peaks(&self) -> Result<IntegrationSummary, ChromEngineError> {
        let run = self.active_run()?;
        let snap = self.snapshot()?;
        let ch = run
            .primary_signal_channel()
            .ok_or_else(|| {
                ChromEngineError::Dsp(chrom_dsp::ChromDspError::MissingChannel(
                    "primary signal".into(),
                ))
            })?;
        let y_au = ch.y_in_au();
        let base = compute_baseline(&y_au, BaselineMethod::default(), None)?;
        let y_net: Vec<f64> = y_au
            .iter()
            .zip(base.iter())
            .map(|(&y, &b)| (y - b).max(0.0))
            .collect();
        let max_y = y_net.iter().copied().fold(0.0_f64, f64::max);
        let cfg = PeakDetectionConfig {
            min_height: (max_y * 0.01).max(1e-5),
            min_prominence: (max_y * 0.005).max(1e-5),
            min_width_pts: 3,
            auto_tangent_skim: true,
            convention: snap.convention,
        };
        Ok(detect_and_integrate_peaks(&ch.x, &y_net, &cfg)?)
    }

    /// Compute Beer–Lambert pool yield for the active run's selected pooled fractions.
    pub fn compute_active_pool_yield(&self) -> Result<PoolYieldResult, ChromEngineError> {
        let run = self.active_run()?;
        let snap = self.snapshot()?;
        Ok(compute_pool_yield(
            &run,
            &snap.selected_pool_fractions,
            snap.delay_volume_ml,
            None,
        )?)
    }

    /// Render the active run's purification SVG with current delay and pool yield.
    pub fn render_active_purification_svg(&self) -> Result<String, ChromEngineError> {
        let run = self.active_run()?;
        let snap = self.snapshot()?;
        let pool = if !snap.selected_pool_fractions.is_empty() {
            compute_pool_yield(&run, &snap.selected_pool_fractions, snap.delay_volume_ml, None).ok()
        } else {
            None
        };
        Ok(render_purification_figure_1a(
            &run,
            pool.as_ref(),
            None,
            None,
            snap.delay_volume_ml,
        )?)
    }

    /// Associate a backing `.mzML` file path with a loaded run for on-demand MS1/MS2 scan
    /// inspection and dynamic EIC extraction.
    pub fn register_mzml_file_source(
        &self,
        run_id: &str,
        path: PathBuf,
    ) -> Result<(), ChromEngineError> {
        let mut guard = self
            .inner
            .write()
            .map_err(|_| ChromEngineError::LockPoisoned)?;
        if !guard.runs.iter().any(|r| r.id == run_id) {
            return Err(ChromEngineError::RunNotFound(run_id.to_string()));
        }
        guard
            .mzml_sources
            .insert(run_id.to_string(), MzmlSource::FilePath(path));
        Ok(())
    }

    /// Associate synthetic or pre-decoded in-memory MS1/MS2 spectra with a loaded run.
    pub fn register_in_memory_ms_spectra(
        &self,
        run_id: &str,
        spectra: Vec<MsSpectrumView>,
    ) -> Result<(), ChromEngineError> {
        let mut guard = self
            .inner
            .write()
            .map_err(|_| ChromEngineError::LockPoisoned)?;
        if !guard.runs.iter().any(|r| r.id == run_id) {
            return Err(ChromEngineError::RunNotFound(run_id.to_string()));
        }
        guard
            .mzml_sources
            .insert(run_id.to_string(), MzmlSource::InMemorySpectra(spectra));
        Ok(())
    }

    /// List MS1/MS2 scan headers for a run backed by an `.mzML` file or in-memory spectra.
    pub fn list_ms_scans(&self, run_id: &str) -> Result<Vec<MsScanHeader>, ChromEngineError> {
        let source = {
            let guard = self
                .inner
                .read()
                .map_err(|_| ChromEngineError::LockPoisoned)?;
            if !guard.runs.iter().any(|r| r.id == run_id) {
                return Err(ChromEngineError::RunNotFound(run_id.to_string()));
            }
            guard.mzml_sources.get(run_id).cloned()
        };
        match source {
            Some(MzmlSource::FilePath(path)) => Ok(OsiIndexedMzmlAdapter
                .list_ms_scans_from_file(&path, &IoLimits::default())?),
            Some(MzmlSource::InMemorySpectra(specs)) => {
                Ok(specs.into_iter().map(|s| s.header).collect())
            }
            None => Ok(Vec::new()),
        }
    }

    /// Read a single MS1 or MS2 spectrum by scan index from a run's backing MS source.
    pub fn read_ms_spectrum(
        &self,
        run_id: &str,
        scan_index: usize,
        max_peaks: usize,
    ) -> Result<MsSpectrumView, ChromEngineError> {
        let source = {
            let guard = self
                .inner
                .read()
                .map_err(|_| ChromEngineError::LockPoisoned)?;
            if !guard.runs.iter().any(|r| r.id == run_id) {
                return Err(ChromEngineError::RunNotFound(run_id.to_string()));
            }
            guard.mzml_sources.get(run_id).cloned()
        };
        match source {
            Some(MzmlSource::FilePath(path)) => Ok(OsiIndexedMzmlAdapter
                .read_ms_spectrum_from_file(&path, scan_index, max_peaks, &IoLimits::default())?),
            Some(MzmlSource::InMemorySpectra(specs)) => {
                let spec = specs
                    .iter()
                    .find(|s| s.header.index == scan_index)
                    .or_else(|| specs.get(scan_index))
                    .cloned()
                    .ok_or_else(|| {
                        ChromEngineError::Io(chrom_io::ChromIoError::InvalidXml(format!(
                            "MS spectrum index {scan_index} not found on run '{run_id}'"
                        )))
                    })?;
                Ok(truncate_spectrum_view(spec, max_peaks))
            }
            None => Err(ChromEngineError::Io(
                chrom_io::ChromIoError::MissingRequiredSeries(format!(
                    "run '{run_id}' has no registered MS spectrum source"
                )),
            )),
        }
    }

    /// Dynamically extract an MS1 EIC at `target_mz +/- ppm_tol`, append (or replace) it on
    /// `run_id`, and build its lossless `MinMaxPyramid` for 120 Hz viewport queries.
    pub fn extract_and_add_eic(
        &self,
        run_id: &str,
        target_mz: f64,
        ppm_tol: f64,
    ) -> Result<ChromChannel, ChromEngineError> {
        if !target_mz.is_finite() || target_mz <= 0.0 || !ppm_tol.is_finite() || ppm_tol <= 0.0 || ppm_tol > 5000.0 {
            return Err(ChromEngineError::Dsp(chrom_dsp::ChromDspError::InvalidInput(
                format!("invalid EIC parameters: target_mz={target_mz}, ppm_tol={ppm_tol}"),
            )));
        }
        let source = {
            let guard = self
                .inner
                .read()
                .map_err(|_| ChromEngineError::LockPoisoned)?;
            if !guard.runs.iter().any(|r| r.id == run_id) {
                return Err(ChromEngineError::RunNotFound(run_id.to_string()));
            }
            guard.mzml_sources.get(run_id).cloned()
        };

        let channel = match source {
            Some(MzmlSource::FilePath(path)) => OsiIndexedMzmlAdapter
                .extract_eic_channel_from_file(&path, target_mz, ppm_tol, &IoLimits::default())?,
            Some(MzmlSource::InMemorySpectra(specs)) => {
                let half_da = target_mz * ppm_tol * 1e-6;
                let lo = target_mz - half_da;
                let hi = target_mz + half_da;
                let mut rt = Vec::new();
                let mut y = Vec::new();
                for s in specs.iter().filter(|s| s.header.ms_level == 1) {
                    let sum: f64 = s
                        .mz
                        .iter()
                        .zip(s.intensities.iter())
                        .filter(|&(&m, &v)| m >= lo && m <= hi && v.is_finite() && v >= 0.0)
                        .map(|(_, &v)| v)
                        .sum();
                    rt.push(s.header.retention_time_min);
                    y.push(sum);
                }
                if rt.is_empty() {
                    return Err(ChromEngineError::Io(
                        chrom_io::ChromIoError::MissingRequiredSeries(
                            "no MS1 spectra available for EIC extraction".into(),
                        ),
                    ));
                }
                ChromChannel {
                    id: format!("eic_{target_mz:.4}"),
                    name: format!("EIC m/z {target_mz:.4} (+/- {ppm_tol:.1} ppm)"),
                    kind: ChannelKind::Eic { target_mz, ppm_tol },
                    x_unit: AxisUnit::Minutes,
                    y_unit: "counts".into(),
                    x: rt,
                    y,
                    pda: None,
                }
            }
            None => {
                return Err(ChromEngineError::Io(
                    chrom_io::ChromIoError::MissingRequiredSeries(format!(
                        "run '{run_id}' has no registered MS spectrum source"
                    )),
                ));
            }
        };

        channel.validate_finite()?;
        let pyr = MinMaxPyramid::build(channel.x.clone(), channel.y_in_au());
        let mut guard = self
            .inner
            .write()
            .map_err(|_| ChromEngineError::LockPoisoned)?;
        let run = guard
            .runs
            .iter_mut()
            .find(|r| r.id == run_id)
            .ok_or_else(|| ChromEngineError::RunNotFound(run_id.to_string()))?;
        run.channels.retain(|c| c.id != channel.id);
        run.channels.push(channel.clone());
        guard
            .pyramids
            .insert((run_id.to_string(), channel.id.clone()), pyr);
        Ok(channel)
    }

    /// Analyze peak integration for a run and channel, honoring any active manual baseline
    /// anchors, smoothing lambda, and manual peak boundary overrides.
    pub fn analyze_run_integration(
        &self,
        run_id: Option<&str>,
        channel_id: Option<&str>,
        baseline_method: Option<BaselineMethod>,
        auto_tangent_skim: bool,
    ) -> Result<RunIntegrationReport, ChromEngineError> {
        let (run, snap) = {
            let guard = self
                .inner
                .read()
                .map_err(|_| ChromEngineError::LockPoisoned)?;
            let target_id = match run_id {
                Some(id) => id.to_string(),
                None => guard
                    .state
                    .active_run_id
                    .clone()
                    .ok_or(ChromEngineError::NoActiveRun)?,
            };
            let run = guard
                .runs
                .iter()
                .find(|r| r.id == target_id)
                .cloned()
                .ok_or(ChromEngineError::RunNotFound(target_id))?;
            (run, guard.state.clone())
        };

        let ch = match channel_id {
            Some(cid) => run
                .channels
                .iter()
                .find(|c| c.id == cid)
                .ok_or_else(|| ChromEngineError::Dsp(chrom_dsp::ChromDspError::MissingChannel(cid.into())))?,
            None => run.primary_signal_channel().ok_or_else(|| {
                ChromEngineError::Dsp(chrom_dsp::ChromDspError::MissingChannel(
                    "primary signal".into(),
                ))
            })?,
        };

        let y_raw = ch.y_in_au();
        let override_opt = snap
            .integration_overrides
            .get(&run.id)
            .filter(|ov| ov.channel_id.as_deref().is_none_or(|cid| cid == ch.id));

        let eff_method = match (
            baseline_method.unwrap_or_default(),
            override_opt.and_then(|o| o.baseline_lambda),
        ) {
            (BaselineMethod::ArPls { max_iter, tol, .. }, Some(lam)) => BaselineMethod::ArPls {
                lambda: lam,
                max_iter,
                tol,
            },
            (BaselineMethod::AsLs { p, max_iter, .. }, Some(lam)) => BaselineMethod::AsLs {
                lambda: lam,
                p,
                max_iter,
            },
            (m, _) => m,
        };

        let auto_base = compute_baseline(&y_raw, eff_method, None)?;
        let y_net_est: Vec<f64> = y_raw
            .iter()
            .zip(auto_base.iter())
            .map(|(&y, &b)| (y - b).max(0.0))
            .collect();
        let max_y = y_net_est.iter().copied().fold(0.0_f64, f64::max);
        let cfg = PeakDetectionConfig {
            min_height: (max_y * 0.01).max(1e-5),
            min_prominence: (max_y * 0.005).max(1e-5),
            min_width_pts: 3,
            auto_tangent_skim,
            convention: snap.convention,
        };

        let (baseline, summary, is_manual, baseline_anchors, baseline_lambda) =
            if let Some(ov) = override_opt {
                let (eff_b, sum) =
                    integrate_with_manual_overrides(&ch.x, &y_raw, &auto_base, ov, &cfg)?;
                let has_manual = !ov.peaks.is_empty()
                    || !ov.baseline_anchors.is_empty()
                    || ov.baseline_lambda.is_some();
                (
                    eff_b,
                    sum,
                    has_manual,
                    ov.baseline_anchors.clone(),
                    ov.baseline_lambda,
                )
            } else {
                let sum = detect_and_integrate_peaks(&ch.x, &y_net_est, &cfg)?;
                (auto_base, sum, false, Vec::new(), None)
            };

        Ok(RunIntegrationReport {
            run_id: run.id.clone(),
            channel_id: ch.id.clone(),
            x: ch.x.clone(),
            y_raw,
            baseline,
            summary,
            is_manual,
            baseline_anchors,
            baseline_lambda,
        })
    }

    /// Set manual peak & baseline integration overrides for `run_id` with undo/redo tracking.
    pub fn set_integration_overrides(
        &self,
        run_id: &str,
        overrides: RunIntegrationOverrides,
    ) -> Result<(), ChromEngineError> {
        overrides.validate_finite()?;
        let mut guard = self
            .inner
            .write()
            .map_err(|_| ChromEngineError::LockPoisoned)?;
        if !guard.runs.iter().any(|r| r.id == run_id) {
            return Err(ChromEngineError::RunNotFound(run_id.to_string()));
        }
        push_undo(&mut guard);
        guard
            .state
            .integration_overrides
            .insert(run_id.to_string(), overrides);
        Ok(())
    }

    /// Clear manual peak & baseline integration overrides for `run_id` with undo/redo tracking.
    pub fn reset_integration_overrides(&self, run_id: &str) -> Result<(), ChromEngineError> {
        let mut guard = self
            .inner
            .write()
            .map_err(|_| ChromEngineError::LockPoisoned)?;
        if !guard.runs.iter().any(|r| r.id == run_id) {
            return Err(ChromEngineError::RunNotFound(run_id.to_string()));
        }
        push_undo(&mut guard);
        guard.state.integration_overrides.remove(run_id);
        Ok(())
    }

    /// Split peak `peak_index` at `split_x` (materializing automatic peaks into manual specs
    /// if needed) with full undo/redo tracking.
    pub fn split_peak(
        &self,
        run_id: &str,
        peak_index: usize,
        split_x: f64,
    ) -> Result<RunIntegrationOverrides, ChromEngineError> {
        let mut ov = self
            .snapshot()?
            .integration_overrides
            .get(run_id)
            .cloned()
            .unwrap_or_default();
        if ov.peaks.is_empty() {
            let report =
                self.analyze_run_integration(Some(run_id), ov.channel_id.as_deref(), None, true)?;
            ov.channel_id = Some(report.channel_id);
            ov.peaks = peaks_to_manual_specs(&report.summary);
        }
        ov.peaks = split_manual_peak(&ov.peaks, peak_index, split_x)?;
        self.set_integration_overrides(run_id, ov.clone())?;
        Ok(ov)
    }

    /// Merge adjacent peaks `(first_index, second_index)` (materializing automatic peaks into
    /// manual specs if needed) with full undo/redo tracking.
    pub fn merge_peaks(
        &self,
        run_id: &str,
        first_index: usize,
        second_index: usize,
    ) -> Result<RunIntegrationOverrides, ChromEngineError> {
        let mut ov = self
            .snapshot()?
            .integration_overrides
            .get(run_id)
            .cloned()
            .unwrap_or_default();
        if ov.peaks.is_empty() {
            let report =
                self.analyze_run_integration(Some(run_id), ov.channel_id.as_deref(), None, true)?;
            ov.channel_id = Some(report.channel_id);
            ov.peaks = peaks_to_manual_specs(&report.summary);
        }
        ov.peaks = merge_manual_peaks(&ov.peaks, first_index, second_index)?;
        self.set_integration_overrides(run_id, ov.clone())?;
        Ok(ov)
    }

    /// Export a cloned `ChromRun` populated with the session's current manual integration overrides
    /// (for `.chrom`/`.chromz` roundtrip persistence).
    pub fn export_run_with_overrides(&self, run_id: &str) -> Result<ChromRun, ChromEngineError> {
        let guard = self
            .inner
            .read()
            .map_err(|_| ChromEngineError::LockPoisoned)?;
        let mut run = guard
            .runs
            .iter()
            .find(|r| r.id == run_id)
            .cloned()
            .ok_or_else(|| ChromEngineError::RunNotFound(run_id.to_string()))?;
        run.integration_overrides = guard.state.integration_overrides.get(run_id).cloned();
        Ok(run)
    }
}

fn truncate_spectrum_view(mut spec: MsSpectrumView, max_peaks: usize) -> MsSpectrumView {
    let n = spec.mz.len().min(spec.intensities.len());
    spec.total_peaks = n;
    if n <= max_peaks {
        spec.truncated = false;
        return spec;
    }
    spec.truncated = true;
    if max_peaks == 0 {
        spec.mz.clear();
        spec.intensities.clear();
        return spec;
    }
    let mut idxs: Vec<usize> = (0..n).collect();
    idxs.select_nth_unstable_by(max_peaks - 1, |&a, &b| {
        spec.intensities[b]
            .total_cmp(&spec.intensities[a])
            .then_with(|| spec.mz[a].total_cmp(&spec.mz[b]))
    });
    idxs.truncate(max_peaks);
    idxs.sort_unstable_by(|&a, &b| spec.mz[a].total_cmp(&spec.mz[b]));
    let new_mz: Vec<f64> = idxs.iter().map(|&i| spec.mz[i]).collect();
    let new_int: Vec<f64> = idxs.iter().map(|&i| spec.intensities[i]).collect();
    spec.mz = new_mz;
    spec.intensities = new_int;
    spec
}

fn push_undo(inner: &mut SessionInner) {
    if inner.undo_stack.len() >= 128 {
        inner.undo_stack.remove(0);
    }
    inner.undo_stack.push(inner.state.clone());
    inner.redo_stack.clear();
}
