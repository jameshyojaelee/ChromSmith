use chrom_dsp::{
    PoolYieldResult, SecStressOverlayResult, apply_injection_zero_and_delay, channel_volumes_ml,
    compute_pool_yield,
};
use chrom_model::{ChromRun, POSTURE_NOTICE, sha256_hex};
use chrom_render::sanitize_svg_firewall;
use serde::{Deserialize, Serialize};
use uuid::Uuid;

use crate::error::ChromEngineError;

/// Provenance block conforming to `handoff.v2.schema.json`.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct OsiHandoffProvenance {
    pub source_sha256: String,
    pub raw_input_sha256s: Vec<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub run_id: Option<String>,
}

/// Strictly schema-compliant `osi-handoff-v2` envelope (`OpenScienceInfra/schemas/handoff.v2.schema.json`).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct OsiHandoffV2Envelope {
    pub schema_version: String,
    pub handoff_id: String,
    pub from_app: String,
    pub to_app: String,
    pub payload_contract: String,
    pub mime_type: String,
    pub label: String,
    pub artifact_id: String,
    pub file_name: String,
    pub size_bytes: usize,
    pub raw_sha256: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub clean_sha256: Option<String>,
    pub provenance: OsiHandoffProvenance,
    pub created_at_iso: String,
}

/// Paired `osi-handoff-v2` envelope + typed payload.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct HandoffBundle<T> {
    pub envelope: OsiHandoffV2Envelope,
    pub payload: T,
}

/// Construct parameters imported from `pStash` (`:47821`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct PStashConstructImport {
    pub sequence_id: String,
    pub name: String,
    pub molecular_weight_da: f64,
    pub extinction_coeff280: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub isoelectric_point: Option<f64>,
}

/// One SDS-PAGE gel lane entry exported to `Pixelogy` (`:47851`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PixelogyGelLane {
    pub lane_index: usize,
    pub lane_label: String,
    pub role: String,
    pub estimated_ug_per_lane: Option<f64>,
    pub expected_apparent_kda: Option<f64>,
}

/// SDS-PAGE lane manifest (`Load | FT | Wash | <pooled fractions>`) exported to `Pixelogy`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PixelogyGelManifest {
    pub run_id: String,
    pub construct_name: String,
    pub posture: String,
    pub load_volume_ul: f64,
    pub lanes: Vec<PixelogyGelLane>,
}

/// One row of SEC kinetics / aggregation table exported to `SigCurve` (`:47841`),
/// preserving explicit `biological_replicate_id` vs `technical_injection_id` provenance.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SigCurveKineticsRow {
    pub run_id: String,
    pub timepoint_label: String,
    pub biological_replicate_id: String,
    pub technical_injection_id: String,
    pub hmw_percent: f64,
    pub monomer_percent: f64,
    pub lmw_percent: f64,
    pub total_area_recovery_pct: f64,
    pub insoluble_frit_loss_flag: bool,
    pub concentration_mg_ml: Option<f64>,
}

/// Structured kinetics table (`osi.table/1`) exported to `SigCurve`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SigCurveKineticsTable {
    pub table_name: String,
    pub posture: String,
    pub t0_run_id: String,
    pub rows: Vec<SigCurveKineticsRow>,
}

/// Import protein construct parameters (`MW Da`, `eps280`, `pI`, `sequenceId`) from a `pStash`
/// (`:47821`) JSON payload and apply them onto a `ChromRun` without overwriting flow-cell pathlength.
pub fn import_pstash_construct(
    json_str: &str,
    target_run: Option<&mut ChromRun>,
) -> Result<PStashConstructImport, ChromEngineError> {
    let parsed: PStashConstructImport = serde_json::from_str(json_str)
        .map_err(|e| ChromEngineError::InvalidHandoff(format!("invalid pStash payload: {e}")))?;

    if !parsed.molecular_weight_da.is_finite() || parsed.molecular_weight_da <= 0.0 {
        return Err(ChromEngineError::InvalidHandoff(
            "pStash molecularWeightDa must be positive and finite".into(),
        ));
    }
    if !parsed.extinction_coeff280.is_finite() || parsed.extinction_coeff280 <= 0.0 {
        return Err(ChromEngineError::InvalidHandoff(
            "pStash extinctionCoeff280 must be positive and finite".into(),
        ));
    }

    if let Some(run) = target_run {
        run.column.molecular_weight_da = Some(parsed.molecular_weight_da);
        run.column.extinction_coeff_m_inv_cm_inv = Some(parsed.extinction_coeff280);
        run.sample.construct_id = Some(parsed.sequence_id.clone());
        if run.sample.name.is_empty() {
            run.sample.name = parsed.name.clone();
        }
    }

    Ok(parsed)
}

/// Export an SDS-PAGE gel lane manifest (`Load | FT | Wash | <pooled fractions>`) with
/// estimated `ug/lane` and `expected_apparent_kda` for `Pixelogy` (`:47851`).
pub fn export_pixelogy_gel_manifest(
    run: &ChromRun,
    pool: &PoolYieldResult,
    apparent_kda: Option<f64>,
    load_volume_ul: f64,
) -> Result<HandoffBundle<PixelogyGelManifest>, ChromEngineError> {
    if !load_volume_ul.is_finite() || load_volume_ul <= 0.0 {
        return Err(ChromEngineError::InvalidHandoff(
            "load_volume_ul must be positive and finite".into(),
        ));
    }

    let expected_kda = apparent_kda.or_else(|| run.column.molecular_weight_da.map(|mw| mw / 1000.0));
    let mut lanes = vec![
        PixelogyGelLane {
            lane_index: 1,
            lane_label: "Load".into(),
            role: "input_load".into(),
            estimated_ug_per_lane: run.sample.concentration_mg_ml.map(|c| c * load_volume_ul),
            expected_apparent_kda: expected_kda,
        },
        PixelogyGelLane {
            lane_index: 2,
            lane_label: "FT".into(),
            role: "flowthrough".into(),
            estimated_ug_per_lane: None,
            expected_apparent_kda: expected_kda,
        },
        PixelogyGelLane {
            lane_index: 3,
            lane_label: "Wash".into(),
            role: "wash".into(),
            estimated_ug_per_lane: None,
            expected_apparent_kda: expected_kda,
        },
    ];

    // Per-fraction concentration: anchor a single continuous linear baseline across the full
    // pool window [pool.uv_window_start_ml, pool.uv_window_end_ml] (so flank fractions are not
    // distorted by adjacent peak apexes), then integrate each individual fraction!
    // (1 mg/mL = 1 ug/uL)
    let pool_est_ug = pool.mean_concentration_mg_ml * load_volume_ul;
    let pool_baseline: Option<Vec<f64>> = run.uv_channel(280.0, 2.0).and_then(|uv280| {
        let vols = channel_volumes_ml(run, uv280).ok()?;
        let y_au = uv280.y_in_au();
        let v0 = pool.uv_window_start_ml;
        let v1 = pool.uv_window_end_ml;
        let span = (v1 - v0).max(0.5);
        let q10 = |a: f64, b: f64| -> Option<f64> {
            let mut vals: Vec<f64> = vols
                .iter()
                .zip(y_au.iter())
                .filter_map(|(&xv, &yv)| (xv >= a && xv <= b && yv.is_finite()).then_some(yv))
                .collect();
            if vals.is_empty() {
                return None;
            }
            vals.sort_by(|u, v| u.total_cmp(v));
            let idx = (((vals.len() - 1) as f64) * 0.10).round() as usize;
            Some(vals[idx.min(vals.len() - 1)])
        };
        let b0 = q10(v0 - 0.5 * span, v0).unwrap_or(0.0);
        let b1 = q10(v1, v1 + 0.5 * span).unwrap_or(b0);
        let denom = (v1 - v0).max(1e-12);
        Some(
            vols.iter()
                .map(|&v| {
                    let t = ((v - v0) / denom).clamp(0.0, 1.0);
                    b0 + t * (b1 - b0)
                })
                .collect(),
        )
    });

    // Derive the exact interactive delay_ml used to compute `pool` by comparing the unshifted
    // collector window start of the selected fractions against `pool.uv_window_start_ml`
    // (honors interactive desktop/session delay slider overrides instead of only run.delay_config).
    let effective_delay_ml = apply_injection_zero_and_delay(run, 0.0)
        .ok()
        .and_then(|zero_view| {
            let min_collector_start = zero_view
                .fractions
                .iter()
                .filter(|f| {
                    pool.pooled_fraction_ids
                        .iter()
                        .any(|id| id == &f.id || id == &f.label)
                })
                .map(|f| f.collector_start_ml)
                .fold(f64::INFINITY, f64::min);
            if min_collector_start.is_finite() && pool.uv_window_start_ml.is_finite() {
                Some(min_collector_start - pool.uv_window_start_ml)
            } else {
                None
            }
        })
        .unwrap_or(run.delay_config.uv_to_fraction_ml);

    for frac_id in &pool.pooled_fraction_ids {
        let single_ids = [frac_id.clone()];
        let frac_ug = compute_pool_yield(
            run,
            &single_ids,
            effective_delay_ml,
            pool_baseline.as_deref(),
        )
        .ok()
        .filter(|r| r.mean_concentration_mg_ml.is_finite() && r.mean_concentration_mg_ml >= 0.0)
        .map(|r| r.mean_concentration_mg_ml * load_volume_ul)
        .unwrap_or(pool_est_ug);
        lanes.push(PixelogyGelLane {
            lane_index: lanes.len() + 1,
            lane_label: frac_id.clone(),
            role: "pooled_fraction".into(),
            estimated_ug_per_lane: Some(frac_ug),
            expected_apparent_kda: expected_kda,
        });
    }

    let manifest = PixelogyGelManifest {
        run_id: run.id.clone(),
        construct_name: run.sample.name.clone(),
        posture: POSTURE_NOTICE.to_string(),
        load_volume_ul,
        lanes,
    };

    let bytes = serde_json::to_vec_pretty(&manifest)
        .map_err(|e| ChromEngineError::InvalidHandoff(e.to_string()))?;
    let sha = sha256_hex(&bytes);

    let envelope = OsiHandoffV2Envelope {
        schema_version: "osi-handoff-v2".into(),
        handoff_id: Uuid::new_v4().to_string(),
        from_app: "chromsmith".into(),
        to_app: "pixelogy".into(),
        payload_contract: "osi.table/1".into(),
        mime_type: "application/json".into(),
        label: format!("SDS-PAGE Gel Lane Manifest ({})", run.title),
        artifact_id: Uuid::now_v7().to_string(),
        file_name: format!("{}_gel_lanes.json", sanitize_filename(&run.id)),
        size_bytes: bytes.len(),
        raw_sha256: sha,
        clean_sha256: None,
        provenance: OsiHandoffProvenance {
            source_sha256: run.raw_sha256.clone(),
            raw_input_sha256s: vec![run.raw_sha256.clone()],
            run_id: Some(run.id.clone()),
        },
        created_at_iso: "2026-12-25T22:00:00Z".into(),
    };

    Ok(HandoffBundle {
        envelope,
        payload: manifest,
    })
}

/// Export multi-run SEC stress kinetics (`% HMW`, `% Monomer`, `% LMW`, `Total Area Recovery %`)
/// with explicit `biological_replicate_id` vs `technical_injection_id` for `SigCurve` (`:47841`).
pub fn export_sigcurve_kinetics(
    overlay: &SecStressOverlayResult,
    runs: &[ChromRun],
) -> Result<HandoffBundle<SigCurveKineticsTable>, ChromEngineError> {
    if overlay.runs.is_empty() {
        return Err(ChromEngineError::InvalidHandoff(
            "cannot export empty SEC overlay to SigCurve".into(),
        ));
    }

    let mut rows = Vec::with_capacity(overlay.runs.len());
    for (idx, m) in overlay.runs.iter().enumerate() {
        let conc = runs
            .iter()
            .find(|r| r.id == m.run_id)
            .and_then(|r| r.sample.concentration_mg_ml);
        rows.push(SigCurveKineticsRow {
            run_id: m.run_id.clone(),
            timepoint_label: m.timepoint_label.clone(),
            // Never fabricate distinct biological replicate IDs (which would falsely imply
            // independent biological replication); preserve explicit metadata or mark unassigned.
            biological_replicate_id: m
                .biological_replicate_id
                .clone()
                .unwrap_or_else(|| "unassigned".to_string()),
            technical_injection_id: m
                .technical_injection_id
                .clone()
                .unwrap_or_else(|| format!("tech-inj-{}", idx + 1)),
            hmw_percent: m.hmw_percent,
            monomer_percent: m.monomer_percent,
            lmw_percent: m.lmw_percent,
            total_area_recovery_pct: m.total_area_recovery_pct,
            insoluble_frit_loss_flag: m.insoluble_frit_loss_flag,
            concentration_mg_ml: conc,
        });
    }

    let table = SigCurveKineticsTable {
        table_name: "Biologics SEC Stress Aggregation Kinetics".into(),
        posture: POSTURE_NOTICE.to_string(),
        t0_run_id: overlay.t0_run_id.clone(),
        rows,
    };

    let bytes = serde_json::to_vec_pretty(&table)
        .map_err(|e| ChromEngineError::InvalidHandoff(e.to_string()))?;
    let sha = sha256_hex(&bytes);
    let raw_inputs: Vec<String> = runs.iter().map(|r| r.raw_sha256.clone()).collect();
    let source_sha = raw_inputs
        .first()
        .cloned()
        .unwrap_or_else(|| sha.clone());

    let envelope = OsiHandoffV2Envelope {
        schema_version: "osi-handoff-v2".into(),
        handoff_id: Uuid::new_v4().to_string(),
        from_app: "chromsmith".into(),
        to_app: "sigcurve".into(),
        payload_contract: "osi.table/1".into(),
        mime_type: "application/json".into(),
        label: "SEC Stress Kinetics Table (Biological vs Technical Replicates)".into(),
        artifact_id: Uuid::now_v7().to_string(),
        file_name: "sec_stress_kinetics.json".into(),
        size_bytes: bytes.len(),
        raw_sha256: sha,
        clean_sha256: None,
        provenance: OsiHandoffProvenance {
            source_sha256: source_sha,
            raw_input_sha256s: raw_inputs,
            run_id: Some(overlay.t0_run_id.clone()),
        },
        created_at_iso: "2026-12-25T22:00:00Z".into(),
    };

    Ok(HandoffBundle {
        envelope,
        payload: table,
    })
}

/// Export a firewall-verified `osi.panel.svg/1` panel handoff bundle for `FigSmith` (`:47861`).
pub fn export_figsmith_panel(
    svg: &str,
    label: impl Into<String>,
    file_name: impl Into<String>,
    source_sha256: impl Into<String>,
    raw_input_sha256s: Vec<String>,
) -> Result<HandoffBundle<String>, ChromEngineError> {
    let clean_svg = sanitize_svg_firewall(svg)?;
    let raw_sha = sha256_hex(svg.as_bytes());
    let clean_sha = sha256_hex(clean_svg.as_bytes());

    let envelope = OsiHandoffV2Envelope {
        schema_version: "osi-handoff-v2".into(),
        handoff_id: Uuid::new_v4().to_string(),
        from_app: "chromsmith".into(),
        to_app: "figsmith".into(),
        payload_contract: "osi.panel.svg/1".into(),
        mime_type: "image/svg+xml".into(),
        label: label.into(),
        artifact_id: Uuid::now_v7().to_string(),
        file_name: file_name.into(),
        size_bytes: clean_svg.len(),
        raw_sha256: raw_sha,
        clean_sha256: Some(clean_sha),
        provenance: OsiHandoffProvenance {
            source_sha256: source_sha256.into(),
            raw_input_sha256s,
            run_id: None,
        },
        created_at_iso: "2026-12-25T22:00:00Z".into(),
    };

    Ok(HandoffBundle {
        envelope,
        payload: clean_svg,
    })
}

fn sanitize_filename(s: &str) -> String {
    let out: String = s
        .chars()
        .map(|c| {
            if c.is_ascii_alphanumeric() || c == '-' || c == '_' {
                c
            } else {
                '_'
            }
        })
        .collect();
    if out.is_empty() {
        "chrom_run".into()
    } else {
        out
    }
}
