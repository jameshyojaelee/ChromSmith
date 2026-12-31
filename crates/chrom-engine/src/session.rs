use std::collections::HashMap;
use std::sync::{Arc, RwLock};

use chrom_dsp::{
    BaselineMethod, IntegrationSummary, MethodConvention, PeakDetectionConfig, PoolYieldResult,
    compute_baseline, compute_pool_yield, detect_and_integrate_peaks,
};
use chrom_model::{ChromRun, ColumnMetadata, Modality};
use chrom_render::render_purification_figure_1a;
use serde::{Deserialize, Serialize};

use crate::demos::{DemoDatasetId, load_demo_runs};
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
}

#[derive(Debug)]
struct SessionInner {
    runs: Vec<ChromRun>,
    pyramids: HashMap<(String, String), MinMaxPyramid>,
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
                state: SessionSnapshot {
                    active_run_id: None,
                    delay_volume_ml: 0.0,
                    selected_pool_fractions: Vec::new(),
                    convention: MethodConvention::Usp621Harmonized,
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
        guard.runs.retain(|r| r.id != id);
        guard.runs.push(run);
        if guard.state.active_run_id.is_none() {
            guard.state.active_run_id = Some(id.clone());
            guard.state.delay_volume_ml = delay;
        }
        Ok(id)
    }

    /// Load one of the 5 built-in deterministic dirty wet-lab demo datasets.
    pub fn load_demo(&self, id: DemoDatasetId) -> Result<Vec<String>, ChromEngineError> {
        let demo_runs = load_demo_runs(id);
        let mut ids = Vec::with_capacity(demo_runs.len());
        for r in demo_runs {
            ids.push(self.add_run(r)?);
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
}

fn push_undo(inner: &mut SessionInner) {
    if inner.undo_stack.len() >= 128 {
        inner.undo_stack.remove(0);
    }
    inner.undo_stack.push(inner.state.clone());
    inner.redo_stack.clear();
}
