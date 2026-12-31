use chrom_dsp::{CalibrationLevel, EmgParams, SecOverlayConfig, SecStandardPoint, eval_emg};
use chrom_model::{
    AxisUnit, ChannelKind, ChromChannel, ChromRun, ColumnMetadata, DelayVolumeConfig, FractionMark,
    Modality, POSTURE_NOTICE, PdaMatrixData, RunEvent, RunEventKind, SampleMetadata, TimeVolumeMap,
    sha256_hex,
};
use serde::{Deserialize, Serialize};

use crate::error::ChromEngineError;

/// Identifiers for the 5 built-in deterministic dirty wet-lab demo datasets.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum DemoDatasetId {
    HisSecProteinPurification,
    ChiralRiderButterfly,
    IggSec6RunStress,
    PdaCoelutingSaturation,
    Wls6PointCalibration,
}

impl DemoDatasetId {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::HisSecProteinPurification => "his_sec_protein_purification",
            Self::ChiralRiderButterfly => "chiral_rider_butterfly",
            Self::IggSec6RunStress => "igg_sec_6run_stress",
            Self::PdaCoelutingSaturation => "pda_coeluting_saturation",
            Self::Wls6PointCalibration => "wls_6point_calibration",
        }
    }

    pub fn parse(s: &str) -> Result<Self, ChromEngineError> {
        match s.trim().to_ascii_lowercase().as_str() {
            "his_sec_protein_purification" => Ok(Self::HisSecProteinPurification),
            "chiral_rider_butterfly" => Ok(Self::ChiralRiderButterfly),
            "igg_sec_6run_stress" => Ok(Self::IggSec6RunStress),
            "pda_coeluting_saturation" => Ok(Self::PdaCoelutingSaturation),
            "wls_6point_calibration" => Ok(Self::Wls6PointCalibration),
            other => Err(ChromEngineError::UnknownDemo(other.to_string())),
        }
    }
}

/// Summary descriptor returned by `list_demos()`.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct DemoDescriptor {
    pub id: DemoDatasetId,
    pub slug: String,
    pub title: String,
    pub modality: Modality,
    pub highlights: String,
}

/// Complete bundle for Demo 1 (`his_sec_protein_purification`).
#[derive(Debug, Clone)]
pub struct PurificationDemoBundle {
    pub run: ChromRun,
    pub sec_standards: Vec<SecStandardPoint>,
    pub recommended_pool_fractions: Vec<String>,
    pub pstash_construct_json: String,
}

/// Complete bundle for Demo 2 (`chiral_rider_butterfly`).
#[derive(Debug, Clone)]
pub struct ChiralDemoBundle {
    pub racemate: ChromRun,
    pub sample: ChromRun,
    pub ground_truth_ee_percent: f64,
}

/// Complete bundle for Demo 3 (`igg_sec_6run_stress`).
#[derive(Debug, Clone)]
pub struct SecStressDemoBundle {
    pub runs: Vec<ChromRun>,
    pub formulation_blank: ChromRun,
    pub config: SecOverlayConfig,
}

/// Complete bundle for Demo 4 (`pda_coeluting_saturation`).
#[derive(Debug, Clone)]
pub struct PdaDemoBundle {
    pub run: ChromRun,
    pub saturated_peak_window: (f64, f64),
    pub impure_peak_window: (f64, f64),
    pub clean_peak_window: (f64, f64),
}

/// Complete bundle for Demo 5 (`wls_6point_calibration`).
#[derive(Debug, Clone)]
pub struct WlsDemoBundle {
    pub run: ChromRun,
    pub levels: Vec<CalibrationLevel>,
    pub true_slope: f64,
    pub true_intercept: f64,
}

/// List all 5 built-in deterministic dirty wet-lab demo datasets.
pub fn list_demos() -> Vec<DemoDescriptor> {
    vec![
        DemoDescriptor {
            id: DemoDatasetId::HisSecProteinPurification,
            slug: DemoDatasetId::HisSecProteinPurification.as_str().into(),
            title: "Ni-NTA IMAC + SEC Monomer Purification (Pressure-Throttled Dynamic Flow)".into(),
            modality: Modality::Purification,
            highlights: "Nucleic-acid void aggregate (A260/A280 ~1.85), pressure-throttled dynamic flow, 48 fractions A1-D12, UV->fraction delay 0.45 mL, pStash construct metadata".into(),
        },
        DemoDescriptor {
            id: DemoDatasetId::ChiralRiderButterfly,
            slug: DemoDatasetId::ChiralRiderButterfly.as_str().into(),
            title: "Chiral Enantiomer Rider Butterfly (97.2% ee + Racemate)".into(),
            modality: Modality::ChiralHplc,
            highlights: "Paired 50.2:49.8 racemate + 97.2% ee product where perpendicular drop errs by >2.5% and Exponential Tangent Skim recovers true %ee".into(),
        },
        DemoDescriptor {
            id: DemoDatasetId::IggSec6RunStress,
            slug: DemoDatasetId::IggSec6RunStress.as_str().into(),
            title: "IgG Thermal Stress 6-Run SEC Overlay + Formulation Blank".into(),
            modality: Modality::BiologicsSec,
            highlights: "Histidine/polysorbate blank masking, progressive HMW growth, and Run 6 losing 18% total area to insoluble column-frit precipitation".into(),
        },
        DemoDescriptor {
            id: DemoDatasetId::PdaCoelutingSaturation,
            slug: DemoDatasetId::PdaCoelutingSaturation.as_str().into(),
            title: "3D PDA Saturation Guard (>1.45 AU) & Co-Eluting Chromophore Impurity".into(),
            modality: Modality::AnalyticalHplc,
            highlights: "200-360 nm PDA matrix with a 1.45 AU saturated apex, a co-eluting shifted-chromophore shoulder, and a clean reference peak".into(),
        },
        DemoDescriptor {
            id: DemoDatasetId::Wls6PointCalibration,
            slug: DemoDatasetId::Wls6PointCalibration.as_str().into(),
            title: "6-Point Heteroscedastic Bioanalytical Calibration + ISTD".into(),
            modality: Modality::AnalyticalHplc,
            highlights: "0.5-1000 ng/mL calibration series with constant %RSD demonstrating 1/x^2 WLS accuracy at LOQ vs OLS".into(),
        },
    ]
}

/// Load the primary `ChromRun`(s) for any demo dataset into a `ChromSession`.
pub fn load_demo_runs(id: DemoDatasetId) -> Vec<ChromRun> {
    match id {
        DemoDatasetId::HisSecProteinPurification => vec![demo_his_sec_protein_purification().run],
        DemoDatasetId::ChiralRiderButterfly => {
            let b = demo_chiral_rider_butterfly();
            vec![b.racemate, b.sample]
        }
        DemoDatasetId::IggSec6RunStress => {
            let mut b = demo_igg_sec_6run_stress();
            b.runs.push(b.formulation_blank);
            b.runs
        }
        DemoDatasetId::PdaCoelutingSaturation => vec![demo_pda_coeluting_saturation().run],
        DemoDatasetId::Wls6PointCalibration => vec![demo_wls_6point_calibration().run],
    }
}

/// Demo 1: Ni-NTA IMAC / SEC Protein Purification with nucleic-acid void aggregate,
/// pressure-throttled dynamic flow, 48 fractions `A1-D12`, `0.45 mL` UV→fraction delay,
/// and `pStash` construct parameters (`MW = 48.5 kDa`, `eps280 = 54,200 M^-1 cm^-1`).
pub fn demo_his_sec_protein_purification() -> PurificationDemoBundle {
    let n = 1201usize;
    let t_max = 30.0_f64;
    let inj_t = 2.0_f64;

    let mut times = Vec::with_capacity(n);
    let mut flow = Vec::with_capacity(n);
    let mut pressure = Vec::with_capacity(n);

    // Pressure-throttled dynamic flow: drops from 1.0 to 0.55 mL/min between 6 and 12 min
    // as viscous nucleic-acid aggregate passes the column, then recovers smoothly to 1.0 mL/min.
    for i in 0..n {
        let t = (i as f64) * t_max / ((n - 1) as f64);
        let throttle = 0.45 * (-0.5 * ((t - 9.0) / 1.8).powi(2)).exp();
        let f = 1.0 - throttle;
        let p = 0.42 + 0.55 * (-0.5 * ((t - 9.0) / 1.8).powi(2)).exp();
        times.push(t);
        flow.push(f);
        pressure.push(p);
    }

    let tv_map = TimeVolumeMap::from_flow_profile(&times, &flow, inj_t).unwrap();

    let mut uv280 = Vec::with_capacity(n);
    let mut uv260 = Vec::with_capacity(n);
    let mut cond = Vec::with_capacity(n);
    let mut pct_b = Vec::with_capacity(n);

    // Construct peaks on injection-zeroed elution volume V (mL):
    // - Void aggregate at V_0 = 8.2 mL: high nucleic-acid content (A260/A280 ~ 1.85)
    // - Target globular monomer at V_e = 14.3 mL (~48.5 kDa): pure protein (A260/A280 ~ 0.54)
    // - Small degradation / salt shoulder at V = 20.8 mL
    for &t in &times {
        let v = tv_map.time_to_volume_ml(t).unwrap();
        let b280 = 0.012 + 0.0004 * v.max(0.0);
        let b260 = 0.018 + 0.0005 * v.max(0.0);

        let void_280 = eval_emg(
            v,
            EmgParams {
                area: 0.55,
                mu: 8.05,
                sigma: 0.35,
                tau: 0.25,
            },
        );
        let void_260 = void_280 * 1.86;

        let mono_280 = eval_emg(
            v,
            EmgParams {
                area: 1.48,
                mu: 14.20,
                sigma: 0.42,
                tau: 0.14,
            },
        );
        let mono_260 = mono_280 * 0.54;

        let salt_280 = eval_emg(
            v,
            EmgParams {
                area: 0.14,
                mu: 21.1,
                sigma: 0.45,
                tau: 0.20,
            },
        );
        let salt_260 = salt_280 * 0.95;

        let noise = deterministic_noise(t, 0.0004);
        uv280.push((b280 + void_280 + mono_280 + salt_280 + noise).max(0.0));
        uv260.push((b260 + void_260 + mono_260 + salt_260 + noise).max(0.0));

        // Linear elution buffer ramp from 5% to 65% B after 4 mL, plus salt conductivity
        let pb = if v < 4.0 {
            5.0
        } else if v < 22.0 {
            5.0 + 60.0 * ((v - 4.0) / 18.0)
        } else {
            65.0
        };
        pct_b.push(pb);
        cond.push(14.5 + 0.42 * pb + 8.0 * (-0.5 * ((v - 21.2) / 0.8).powi(2)).exp());
    }

    // 48 fractions A1..D12 at 0.5 mL per fraction starting at collector volume 2.0 mL
    let rows = ['A', 'B', 'C', 'D'];
    let mut fractions = Vec::with_capacity(48);
    for idx in 0..48 {
        let r = rows[idx / 12];
        let col = (idx % 12) + 1;
        let label = format!("{r}{col}");
        let start_v = 2.0 + (idx as f64) * 0.5;
        let end_v = start_v + 0.5;
        let start_t = tv_map.volume_to_time_min(start_v).ok();
        let end_t = tv_map.volume_to_time_min(end_v).ok();
        fractions.push(FractionMark {
            id: label.clone(),
            label,
            start_volume_ml: start_v,
            end_volume_ml: end_v,
            start_time_min: start_t,
            end_time_min: end_t,
            tube_index: idx,
        });
    }

    let delay_ml = 0.45;
    // Monomer elutes at UV 13.5..15.5 mL -> collector volume 13.95..15.95 mL -> tubes C1..C4 (14.0..16.0 mL)
    let recommended_pool_fractions = vec![
        "C1".into(),
        "C2".into(),
        "C3".into(),
        "C4".into(),
    ];

    let events = vec![
        RunEvent {
            kind: RunEventKind::MethodStart,
            label: "Equilibration".into(),
            time_min: Some(0.0),
            volume_ml: Some(-2.0),
        },
        RunEvent {
            kind: RunEventKind::Injection,
            label: "Sample Loop Injection (500 uL)".into(),
            time_min: Some(inj_t),
            volume_ml: Some(0.0),
        },
        RunEvent {
            kind: RunEventKind::FractionCollectionStart,
            label: "Fraction Collector Start (A1)".into(),
            time_min: tv_map.volume_to_time_min(2.0).ok(),
            volume_ml: Some(2.0),
        },
    ];

    let run = ChromRun {
        id: "demo-his-sec-01".into(),
        title: "Construct pCS-48kDa (Ni-NTA IMAC + SEC 10/300)".into(),
        raw_sha256: sha256_hex(b"chromsmith-demo-his-sec-protein-purification-v1"),
        modality: Modality::Purification,
        channels: vec![
            ChromChannel {
                id: "uv280".into(),
                name: "UV 280 nm".into(),
                kind: ChannelKind::UvAbsorbance {
                    wavelength_nm: 280.0,
                },
                x_unit: AxisUnit::Minutes,
                y_unit: "AU".into(),
                x: times.clone(),
                y: uv280,
                pda: None,
            },
            ChromChannel {
                id: "uv260".into(),
                name: "UV 260 nm".into(),
                kind: ChannelKind::UvAbsorbance {
                    wavelength_nm: 260.0,
                },
                x_unit: AxisUnit::Minutes,
                y_unit: "AU".into(),
                x: times.clone(),
                y: uv260,
                pda: None,
            },
            ChromChannel {
                id: "cond".into(),
                name: "Conductivity".into(),
                kind: ChannelKind::ConductivityMsCm,
                x_unit: AxisUnit::Minutes,
                y_unit: "mS/cm".into(),
                x: times.clone(),
                y: cond,
                pda: None,
            },
            ChromChannel {
                id: "pct_b".into(),
                name: "% Buffer B".into(),
                kind: ChannelKind::PercentBufferB,
                x_unit: AxisUnit::Minutes,
                y_unit: "%B".into(),
                x: times.clone(),
                y: pct_b,
                pda: None,
            },
            ChromChannel {
                id: "flow".into(),
                name: "Pump Flow Rate".into(),
                kind: ChannelKind::FlowRateMlMin,
                x_unit: AxisUnit::Minutes,
                y_unit: "mL/min".into(),
                x: times.clone(),
                y: flow,
                pda: None,
            },
            ChromChannel {
                id: "pressure".into(),
                name: "Pre-Column Pressure".into(),
                kind: ChannelKind::PressureMpa,
                x_unit: AxisUnit::Minutes,
                y_unit: "MPa".into(),
                x: times,
                y: pressure,
                pda: None,
            },
        ],
        fractions,
        events,
        time_volume_map: tv_map,
        delay_config: DelayVolumeConfig {
            uv_to_fraction_ml: delay_ml,
            uv_to_conductivity_ml: 0.12,
        },
        column: ColumnMetadata {
            name: Some("SEC 10/300 GL (24 mL)".into()),
            chemistry: Some("Cross-linked agarose/dextran SEC".into()),
            column_volume_ml: Some(24.0),
            void_volume_ml: Some(8.2),
            total_included_volume_ml: Some(21.6),
            flow_cell_pathlength_mm: Some(2.0),
            extinction_coeff_m_inv_cm_inv: Some(54_200.0),
            molecular_weight_da: Some(48_500.0),
        },
        sample: SampleMetadata {
            sample_id: "pCS-48kDa-batch07".into(),
            name: "His6-TEV-Kinase48".into(),
            construct_id: Some("pstash:construct:pCS-48kDa".into()),
            injection_volume_ul: Some(500.0),
            concentration_mg_ml: None,
            buffer_components: vec![
                "25 mM HEPES pH 7.5".into(),
                "150 mM NaCl".into(),
                "1 mM DTT".into(),
            ],
            biological_replicate_id: Some("bio-rep-1".into()),
            technical_injection_id: Some("inj-01".into()),
            timepoint_label: Some("Final Polish".into()),
            is_blank: false,
            is_racemate: false,
        },
        posture_notice: POSTURE_NOTICE.to_string(),
    };

    let sec_standards = vec![
        SecStandardPoint {
            name: "Thyroglobulin (669 kDa)".into(),
            elution_volume_ml: 9.25,
            molecular_weight_kda: 669.0,
        },
        SecStandardPoint {
            name: "Aldolase (158 kDa)".into(),
            elution_volume_ml: 12.10,
            molecular_weight_kda: 158.0,
        },
        SecStandardPoint {
            name: "Ovalbumin (44 kDa)".into(),
            elution_volume_ml: 14.55,
            molecular_weight_kda: 44.0,
        },
        SecStandardPoint {
            name: "Ribonuclease A (13.7 kDa)".into(),
            elution_volume_ml: 16.85,
            molecular_weight_kda: 13.7,
        },
    ];

    let pstash_construct_json = serde_json::json!({
        "sourceApp": "pstash",
        "port": 47821,
        "sequenceId": "pstash:construct:pCS-48kDa",
        "name": "His6-TEV-Kinase48",
        "molecularWeightDa": 48500.0,
        "extinctionCoeff280": 54200.0,
        "isoelectricPoint": 6.42
    })
    .to_string();

    PurificationDemoBundle {
        run,
        sec_standards,
        recommended_pool_fractions,
        pstash_construct_json,
    }
}

/// Demo 2: Chiral Rider Butterfly (`50.2:49.8` Racemate + `97.2% ee` chiral product)
/// where perpendicular drop errs by `> 2.5% ee` due to the major enantiomer's EMG tail,
/// and Exponential Tangent Skim recovers true `97.2% ee`.
pub fn demo_chiral_rider_butterfly() -> ChiralDemoBundle {
    let n = 1601usize;
    let t_min = 4.0_f64;
    let t_max = 14.0_f64;
    let mut times = Vec::with_capacity(n);
    let mut y_rac = Vec::with_capacity(n);
    let mut y_sample = Vec::with_capacity(n);

    // Major enantiomer at 8.0 min, minor enantiomer at 9.35 min
    // In overloaded chiral product (98.6 : 1.4 => 97.2% ee), major peak exhibits strong Langmuir/EMG tail (tau=0.28)
    let p_rac_1 = EmgParams {
        area: 50.2 * 0.01,
        mu: 8.00,
        sigma: 0.11,
        tau: 0.08,
    };
    let p_rac_2 = EmgParams {
        area: 49.8 * 0.01,
        mu: 9.35,
        sigma: 0.11,
        tau: 0.08,
    };

    let p_sam_major = EmgParams {
        area: 98.6 * 0.01,
        mu: 8.00,
        sigma: 0.10,
        tau: 0.295,
    };
    let p_sam_minor = EmgParams {
        area: 1.4 * 0.01,
        mu: 9.35,
        sigma: 0.055,
        tau: 0.02,
    };

    for i in 0..n {
        let t = t_min + (i as f64) * (t_max - t_min) / ((n - 1) as f64);
        times.push(t);
        let base = 0.004 + 0.0002 * (t - t_min);
        y_rac.push(base + eval_emg(t, p_rac_1) + eval_emg(t, p_rac_2));
        y_sample.push(base + eval_emg(t, p_sam_major) + eval_emg(t, p_sam_minor));
    }

    let tv = TimeVolumeMap::from_constant_flow(t_min, t_max, 1.0, t_min).unwrap();
    let racemate = ChromRun {
        id: "demo-chiral-racemate".into(),
        title: "Racemic Standard (50.2:49.8)".into(),
        raw_sha256: sha256_hex(b"chromsmith-demo-chiral-racemate-v1"),
        modality: Modality::ChiralHplc,
        channels: vec![ChromChannel {
            id: "uv254".into(),
            name: "UV 254 nm".into(),
            kind: ChannelKind::UvAbsorbance {
                wavelength_nm: 254.0,
            },
            x_unit: AxisUnit::Minutes,
            y_unit: "AU".into(),
            x: times.clone(),
            y: y_rac,
            pda: None,
        }],
        fractions: Vec::new(),
        events: Vec::new(),
        time_volume_map: tv.clone(),
        delay_config: DelayVolumeConfig::default(),
        column: ColumnMetadata {
            name: Some("Amylose Tris(3,5-dimethylphenylcarbamate) 250x4.6 mm".into()),
            chemistry: Some("Chiral stationary phase".into()),
            ..ColumnMetadata::default()
        },
        sample: SampleMetadata {
            sample_id: "RAC-STD-01".into(),
            name: "Racemate Reference".into(),
            is_racemate: true,
            ..SampleMetadata::default()
        },
        posture_notice: POSTURE_NOTICE.to_string(),
    };

    let sample = ChromRun {
        id: "demo-chiral-product".into(),
        title: "Enantioenriched Chiral Product (True 97.2% ee)".into(),
        raw_sha256: sha256_hex(b"chromsmith-demo-chiral-product-v1"),
        modality: Modality::ChiralHplc,
        channels: vec![ChromChannel {
            id: "uv254".into(),
            name: "UV 254 nm".into(),
            kind: ChannelKind::UvAbsorbance {
                wavelength_nm: 254.0,
            },
            x_unit: AxisUnit::Minutes,
            y_unit: "AU".into(),
            x: times,
            y: y_sample,
            pda: None,
        }],
        fractions: Vec::new(),
        events: Vec::new(),
        time_volume_map: tv,
        delay_config: DelayVolumeConfig::default(),
        column: racemate.column.clone(),
        sample: SampleMetadata {
            sample_id: "CHIRAL-PROD-972".into(),
            name: "Asymmetric Hydrogenation Product".into(),
            is_racemate: false,
            ..SampleMetadata::default()
        },
        posture_notice: POSTURE_NOTICE.to_string(),
    };

    ChiralDemoBundle {
        racemate,
        sample,
        ground_truth_ee_percent: 97.2,
    }
}

/// Demo 3: 6-Run Biologics IgG Thermal Stress SEC Overlay + Histidine/Polysorbate Blank.
/// Run 6 (`Day 28 40C`) loses **18% total area** (`Total Area Recovery = 82.0% vs T0`)
/// due to insoluble aggregate precipitation on the SEC column frit!
pub fn demo_igg_sec_6run_stress() -> SecStressDemoBundle {
    let n = 1001usize;
    let t_min = 4.0_f64;
    let t_max = 14.0_f64;
    let times: Vec<f64> = (0..n)
        .map(|i| t_min + (i as f64) * (t_max - t_min) / ((n - 1) as f64))
        .collect();
    let tv = TimeVolumeMap::from_constant_flow(t_min, t_max, 0.5, t_min).unwrap();

    // Formulation blank: 20 mM Histidine + 0.02% Polysorbate 80 excipient peak at 11.8-13.2 min
    let blank_y: Vec<f64> = times
        .iter()
        .map(|&t| {
            0.008
                + eval_emg(
                    t,
                    EmgParams {
                        area: 0.28,
                        mu: 12.15,
                        sigma: 0.18,
                        tau: 0.25,
                    },
                )
        })
        .collect();

    let formulation_blank = ChromRun {
        id: "igg-sec-blank".into(),
        title: "Formulation Blank (20 mM Histidine, 0.02% PS80)".into(),
        raw_sha256: sha256_hex(b"chromsmith-demo-igg-sec-blank-v1"),
        modality: Modality::BiologicsSec,
        channels: vec![ChromChannel {
            id: "uv280".into(),
            name: "UV 280 nm".into(),
            kind: ChannelKind::UvAbsorbance {
                wavelength_nm: 280.0,
            },
            x_unit: AxisUnit::Minutes,
            y_unit: "AU".into(),
            x: times.clone(),
            y: blank_y.clone(),
            pda: None,
        }],
        fractions: Vec::new(),
        events: Vec::new(),
        time_volume_map: tv.clone(),
        delay_config: DelayVolumeConfig::default(),
        column: ColumnMetadata {
            name: Some("UHPLC SEC 200A 1.7 um 4.6x300 mm".into()),
            chemistry: Some("Diol-bonded silica SEC".into()),
            ..ColumnMetadata::default()
        },
        sample: SampleMetadata {
            sample_id: "BLANK-HIS-PS80".into(),
            name: "Formulation Buffer Blank".into(),
            buffer_components: vec!["20 mM Histidine".into(), "0.02% Polysorbate 80".into()],
            is_blank: true,
            ..SampleMetadata::default()
        },
        posture_notice: POSTURE_NOTICE.to_string(),
    };

    // (id, label, bio_rep, tech_inj, hmw_area, mono_area, lmw_area)
    // T0 total = 1.000; Run 6 total = 0.820 (18% lost to insoluble column-frit precipitation!)
    let specs: [(&str, &str, &str, &str, f64, f64, f64); 6] = [
        ("igg-t0", "T0 (4C Ctrl)", "lot-A", "inj-01", 0.015, 0.975, 0.010),
        ("igg-d3", "Day 3 (40C)", "lot-A", "inj-02", 0.028, 0.955, 0.015),
        ("igg-d7", "Day 7 (40C)", "lot-A", "inj-03", 0.048, 0.922, 0.022),
        ("igg-d14", "Day 14 (40C)", "lot-B", "inj-04", 0.078, 0.870, 0.032),
        ("igg-d21", "Day 21 (40C)", "lot-B", "inj-05", 0.110, 0.795, 0.045),
        ("igg-d28", "Day 28 (40C)", "lot-B", "inj-06", 0.098, 0.664, 0.058),
    ];

    let mut runs = Vec::with_capacity(6);
    for (idx, (id, tp, bio, tech, hmw_a, mono_a, lmw_a)) in specs.into_iter().enumerate() {
        let shift = (idx as f64) * 0.008; // realistic minor RT drift
        let y: Vec<f64> = times
            .iter()
            .zip(blank_y.iter())
            .map(|(&t, &by)| {
                let hmw = eval_emg(
                    t,
                    EmgParams {
                        area: hmw_a,
                        mu: 6.65 + shift,
                        sigma: 0.16,
                        tau: 0.08,
                    },
                );
                let mono = eval_emg(
                    t,
                    EmgParams {
                        area: mono_a,
                        mu: 8.15 + shift,
                        sigma: 0.14,
                        tau: 0.06,
                    },
                );
                let lmw = eval_emg(
                    t,
                    EmgParams {
                        area: lmw_a,
                        mu: 9.85 + shift,
                        sigma: 0.18,
                        tau: 0.09,
                    },
                );
                by + hmw + mono + lmw
            })
            .collect();

        runs.push(ChromRun {
            id: id.into(),
            title: format!("mAb-IgG1 SEC {tp}"),
            raw_sha256: sha256_hex(format!("chromsmith-demo-{id}-v1").as_bytes()),
            modality: Modality::BiologicsSec,
            channels: vec![ChromChannel {
                id: "uv280".into(),
                name: "UV 280 nm".into(),
                kind: ChannelKind::UvAbsorbance {
                    wavelength_nm: 280.0,
                },
                x_unit: AxisUnit::Minutes,
                y_unit: "AU".into(),
                x: times.clone(),
                y,
                pda: None,
            }],
            fractions: Vec::new(),
            events: Vec::new(),
            time_volume_map: tv.clone(),
            delay_config: DelayVolumeConfig::default(),
            column: formulation_blank.column.clone(),
            sample: SampleMetadata {
                sample_id: id.into(),
                name: format!("mAb-IgG1 {tp}"),
                buffer_components: vec!["20 mM Histidine".into(), "0.02% Polysorbate 80".into()],
                biological_replicate_id: Some(bio.into()),
                technical_injection_id: Some(tech.into()),
                timepoint_label: Some(tp.into()),
                is_blank: false,
                is_racemate: false,
                ..SampleMetadata::default()
            },
            posture_notice: POSTURE_NOTICE.to_string(),
        });
    }

    SecStressDemoBundle {
        runs,
        formulation_blank,
        config: SecOverlayConfig {
            hmw_window: (5.5, 7.3),
            monomer_window: (7.3, 9.2),
            lmw_window: (9.2, 11.2),
            excipient_mask_window: Some((11.2, 14.0)),
            recovery_alert_threshold_pct: 90.0,
        },
    }
}

/// Demo 4: 3D PDA Spectrochromatogram with:
/// - Peak 1 (`3.0..4.5 min`): `1.45 AU` saturated apex triggering Beer–Lambert `> 1.2 AU` guard
/// - Peak 2 (`5.5..7.2 min`): co-eluting spectral impurity shoulder (`lambda_max` shifted by 25 nm)
/// - Peak 3 (`8.0..9.5 min`): clean, unsaturated homogeneous reference peak (`0.55 AU`)
pub fn demo_pda_coeluting_saturation() -> PdaDemoBundle {
    let n_t = 221usize;
    let times: Vec<f64> = (0..n_t).map(|i| 1.0 + (i as f64) * 0.05).collect(); // 1.0..12.0 min
    let wavelengths: Vec<f64> = (0..33).map(|i| 200.0 + (i as f64) * 5.0).collect(); // 200..360 nm

    let spec_a = |wl: f64| -> f64 {
        0.9 * (-0.5 * ((wl - 255.0) / 14.0).powi(2)).exp()
            + 0.45 * (-0.5 * ((wl - 285.0) / 12.0).powi(2)).exp()
    };
    let spec_imp = |wl: f64| -> f64 {
        1.0 * (-0.5 * ((wl - 280.0) / 15.0).powi(2)).exp()
            + 0.75 * (-0.5 * ((wl - 315.0) / 14.0).powi(2)).exp()
    };

    let mut matrix = Vec::with_capacity(n_t);
    let mut trace_255 = Vec::with_capacity(n_t);
    let wl255_idx = 11usize; // 200 + 11*5 = 255 nm

    for &t in &times {
        let c1 = 1.60 * (-0.5 * ((t - 3.70) / 0.16).powi(2)).exp(); // saturated peak (>1.45 AU)
        let c2_main = 0.65 * (-0.5 * ((t - 6.20) / 0.17).powi(2)).exp();
        let c2_imp = 0.30 * (-0.5 * ((t - 6.42) / 0.16).powi(2)).exp(); // co-eluting shifted chromophore
        let c3_clean = 0.58 * (-0.5 * ((t - 8.70) / 0.15).powi(2)).exp();

        let mut row = Vec::with_capacity(wavelengths.len());
        for &wl in &wavelengths {
            let abs_val = 0.005
                + c1 * spec_a(wl)
                + c2_main * spec_a(wl)
                + c2_imp * spec_imp(wl)
                + c3_clean * spec_a(wl);
            row.push(abs_val);
        }
        trace_255.push(row[wl255_idx]);
        matrix.push(row);
    }

    let tv = TimeVolumeMap::from_constant_flow(1.0, 12.0, 1.0, 1.0).unwrap();
    let run = ChromRun {
        id: "demo-pda-matrix-01".into(),
        title: "3D PDA Homogeneity & Saturation Guard Demo".into(),
        raw_sha256: sha256_hex(b"chromsmith-demo-pda-coeluting-saturation-v1"),
        modality: Modality::AnalyticalHplc,
        channels: vec![
            ChromChannel {
                id: "uv255".into(),
                name: "Extracted UV 255 nm".into(),
                kind: ChannelKind::UvAbsorbance {
                    wavelength_nm: 255.0,
                },
                x_unit: AxisUnit::Minutes,
                y_unit: "AU".into(),
                x: times.clone(),
                y: trace_255.clone(),
                pda: None,
            },
            ChromChannel {
                id: "pda_3d".into(),
                name: "3D PDA Matrix (200-360 nm)".into(),
                kind: ChannelKind::PdaMatrix,
                x_unit: AxisUnit::Minutes,
                y_unit: "AU".into(),
                x: times.clone(),
                y: trace_255,
                pda: Some(PdaMatrixData {
                    retention_times_min: times,
                    wavelengths_nm: wavelengths,
                    absorbance_au: matrix,
                    intensity_unit: "AU".into(),
                }),
            },
        ],
        fractions: Vec::new(),
        events: Vec::new(),
        time_volume_map: tv,
        delay_config: DelayVolumeConfig::default(),
        column: ColumnMetadata {
            name: Some("C18 150x4.6 mm 3 um".into()),
            chemistry: Some("Reversed-phase C18".into()),
            ..ColumnMetadata::default()
        },
        sample: SampleMetadata {
            sample_id: "PDA-IMPURITY-01".into(),
            name: "API Stress Sample (3D PDA)".into(),
            ..SampleMetadata::default()
        },
        posture_notice: POSTURE_NOTICE.to_string(),
    };

    PdaDemoBundle {
        run,
        saturated_peak_window: (3.0, 4.5),
        impure_peak_window: (5.5, 7.2),
        clean_peak_window: (8.0, 9.5),
    }
}

/// Demo 5: 6-Point Heteroscedastic Bioanalytical Calibration Series + ISTD
/// (`0.5, 2.0, 10.0, 50.0, 200.0, 1000.0 ng/mL`) where `1/x^2` WLS dramatically outperforms
/// OLS at the low `0.5 ng/mL` LOQ standard!
pub fn demo_wls_6point_calibration() -> WlsDemoBundle {
    let true_slope = 0.042_f64;
    let true_intercept = 0.0015_f64;

    // Constant ~2.5% relative RSD heteroscedastic error across 3+ orders of magnitude.
    // Because the 1000 ng/mL point has ~25 ng/mL absolute error (~1.05 response units),
    // unweighted OLS tilts the intercept by ~0.5 response units (causing >1000% error at 0.5 ng/mL!),
    // whereas 1/x^2 WLS maintains <4% relative error at the 0.5 ng/mL LOQ!
    let specs: [(f64, f64, f64); 6] = [
        (0.5, 1.015, 1000.0),
        (2.0, 0.988, 1005.0),
        (10.0, 1.012, 995.0),
        (50.0, 0.985, 1010.0),
        (200.0, 1.022, 990.0),
        (1000.0, 0.968, 1002.0),
    ];

    let mut levels = Vec::with_capacity(6);
    for (conc, rel_factor, istd_area) in specs {
        let ratio = (true_intercept + true_slope * conc) * rel_factor;
        levels.push(CalibrationLevel {
            concentration: conc,
            analyte_area: ratio * istd_area,
            istd_area: Some(istd_area),
        });
    }

    // Representative chromatogram showing analyte + ISTD peaks for the mid-level calibrator
    let n = 401usize;
    let times: Vec<f64> = (0..n).map(|i| (i as f64) * 10.0 / ((n - 1) as f64)).collect();
    let y: Vec<f64> = times
        .iter()
        .map(|&t| {
            0.002
                + eval_emg(
                    t,
                    EmgParams {
                        area: 2.1,
                        mu: 4.2,
                        sigma: 0.12,
                        tau: 0.05,
                    },
                )
                + eval_emg(
                    t,
                    EmgParams {
                        area: 1.0,
                        mu: 6.8,
                        sigma: 0.12,
                        tau: 0.05,
                    },
                )
        })
        .collect();

    let tv = TimeVolumeMap::from_constant_flow(0.0, 10.0, 0.5, 0.0).unwrap();
    let run = ChromRun {
        id: "demo-wls-calib-mid".into(),
        title: "6-Point WLS Calibration Series (Mid-Level 50 ng/mL + ISTD)".into(),
        raw_sha256: sha256_hex(b"chromsmith-demo-wls-6point-calibration-v1"),
        modality: Modality::AnalyticalHplc,
        channels: vec![ChromChannel {
            id: "uv254".into(),
            name: "UV 254 nm".into(),
            kind: ChannelKind::UvAbsorbance {
                wavelength_nm: 254.0,
            },
            x_unit: AxisUnit::Minutes,
            y_unit: "AU".into(),
            x: times,
            y,
            pda: None,
        }],
        fractions: Vec::new(),
        events: Vec::new(),
        time_volume_map: tv,
        delay_config: DelayVolumeConfig::default(),
        column: ColumnMetadata {
            name: Some("C18 Bioanalytical 100x2.1 mm 1.8 um".into()),
            chemistry: Some("Reversed-phase C18".into()),
            ..ColumnMetadata::default()
        },
        sample: SampleMetadata {
            sample_id: "CAL-50NGML".into(),
            name: "Calibrator Level 4 (50 ng/mL + ISTD)".into(),
            ..SampleMetadata::default()
        },
        posture_notice: POSTURE_NOTICE.to_string(),
    };

    WlsDemoBundle {
        run,
        levels,
        true_slope,
        true_intercept,
    }
}

fn deterministic_noise(t: f64, amp: f64) -> f64 {
    amp * ((t * 37.3).sin() * 0.6 + (t * 89.7).cos() * 0.4)
}
