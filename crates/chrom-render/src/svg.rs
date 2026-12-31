use std::fmt::Write as _;

use chrom_dsp::{
    A260A280Result, ChiralEeResult, IntegrationSummary, PoolYieldResult, SecMwEstimate,
    SecStressOverlayResult, apply_injection_zero_and_delay, channel_volumes_ml,
};
use chrom_model::{ChannelKind, ChromRun, POSTURE_NOTICE};
use serde::{Deserialize, Serialize};

use crate::error::ChromRenderError;
use crate::firewall::sanitize_svg_firewall;

/// Verified `osi.panel.svg/1` semantic SVG payload ready for FigSmith handoff.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct OsiPanelSvg {
    pub contract: String,
    pub title: String,
    pub width_px: u32,
    pub height_px: u32,
    pub svg: String,
}

const OKABE_ITO: &[&str] = &[
    "#1F4E79", // deep navy
    "#2E8B8B", // slate teal
    "#D97706", // amber
    "#9333EA", // purple
    "#059669", // emerald
    "#DC2626", // crimson
];

/// Render a publication-grade **Protein Purification Figure-1A** SVG:
/// - Left Y-axis: `UV 280` (solid navy) and optional `UV 260` (dashed teal)
/// - Right Y-axis: `%B` gradient (amber) and/or Conductivity (slate)
/// - Vertical fraction ticks (`A1..`) and shaded pool window
/// - Verified caption box with yield (`mg`), `MW`, `pathlength_mm`, `A260/A280`, and Non-GMP posture notice
pub fn render_purification_figure_1a(
    run: &ChromRun,
    pool_yield: Option<&PoolYieldResult>,
    a260_a280: Option<&A260A280Result>,
    sec_mw: Option<&SecMwEstimate>,
    delay_ml: f64,
) -> Result<String, ChromRenderError> {
    let uv280 = run
        .uv_channel(280.0, 2.0)
        .or_else(|| run.primary_signal_channel())
        .ok_or_else(|| ChromRenderError::MissingData("no UV channel in run".into()))?;
    let axis_view = apply_injection_zero_and_delay(run, delay_ml)?;
    let x280 = channel_volumes_ml(run, uv280)?;
    let y280 = uv280.y_in_au();
    if x280.len() < 2 {
        return Err(ChromRenderError::MissingData("UV channel has < 2 points".into()));
    }

    let width = 920.0_f64;
    let height = 520.0_f64;
    let ml = 76.0_f64;
    let mr = 86.0_f64;
    let mt = 52.0_f64;
    let mb = 118.0_f64;
    let pw = width - ml - mr;
    let ph = height - mt - mb;

    let x_min = x280.iter().copied().fold(f64::INFINITY, f64::min);
    let x_max = x280.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let x_span = (x_max - x_min).max(1e-6);

    let mut y_max = y280.iter().copied().fold(0.05_f64, f64::max);
    let uv260_pair = if let Some(ch260) = run.uv_channel(260.0, 2.0) {
        let vx = channel_volumes_ml(run, ch260)?;
        let vy = ch260.y_in_au();
        for &v in &vy {
            y_max = y_max.max(v);
        }
        Some((vx, vy))
    } else {
        None
    };
    let y_min = 0.0_f64;
    let y_top = y_max * 1.12;

    let sx = |xv: f64| ml + ((xv - x_min) / x_span) * pw;
    let sy_left = |yv: f64| mt + ph - ((yv - y_min) / (y_top - y_min).max(1e-9)) * ph;

    let mut svg = String::with_capacity(8192);
    let _ = writeln!(
        &mut svg,
        r##"<svg xmlns="http://www.w3.org/2000/svg" width="920" height="520" viewBox="0 0 920 520" font-family="Helvetica, Arial, sans-serif">"##
    );
    let _ = writeln!(&mut svg, r##"  <rect x="0" y="0" width="920" height="520" fill="#FFFFFF"/>"##);

    // Layer 1: Fractions & shaded pool window
    let _ = writeln!(&mut svg, r##"  <g id="layer-fractions">"##);
    if let Some(pool) = pool_yield {
        let px0 = sx(pool.uv_window_start_ml).clamp(ml, ml + pw);
        let px1 = sx(pool.uv_window_end_ml).clamp(ml, ml + pw);
        if px1 > px0 {
            let _ = writeln!(
                &mut svg,
                r##"    <rect x="{px0:.2}" y="{mt:.2}" width="{:.2}" height="{ph:.2}" fill="#DBEAFE" fill-opacity="0.55"/>"##,
                px1 - px0
            );
        }
    }
    let step = (axis_view.fractions.len() / 16).max(1);
    for (idx, fr) in axis_view.fractions.iter().enumerate() {
        let fx = sx(fr.uv_window_start_ml);
        if fx >= ml && fx <= ml + pw {
            let _ = writeln!(
                &mut svg,
                r##"    <line x1="{fx:.2}" y1="{:.2}" x2="{fx:.2}" y2="{:.2}" stroke="#CBD5E1" stroke-width="0.8"/>"##,
                mt + ph - 12.0,
                mt + ph
            );
            if idx % step == 0 {
                let _ = writeln!(
                    &mut svg,
                    r##"    <text x="{:.2}" y="{:.2}" font-size="8.5" fill="#475569" text-anchor="middle">{}</text>"##,
                    fx + 4.0,
                    mt + ph + 13.0,
                    esc(&fr.label)
                );
            }
        }
    }
    let _ = writeln!(&mut svg, "  </g>");

    // Layer 2: Axes & gridlines
    let _ = writeln!(&mut svg, r##"  <g id="layer-axes">"##);
    let _ = writeln!(
        &mut svg,
        r##"    <rect x="{ml:.2}" y="{mt:.2}" width="{pw:.2}" height="{ph:.2}" fill="none" stroke="#1E293B" stroke-width="1.2"/>"##
    );
    for i in 0..=5 {
        let frac = i as f64 / 5.0;
        let yv = y_min + frac * (y_top - y_min);
        let py = sy_left(yv);
        let _ = writeln!(
            &mut svg,
            r##"    <line x1="{ml:.2}" y1="{py:.2}" x2="{:.2}" y2="{py:.2}" stroke="#E2E8F0" stroke-width="0.7"/>"##,
            ml + pw
        );
        let _ = writeln!(
            &mut svg,
            r##"    <text x="{:.2}" y="{:.2}" font-size="10" fill="#1F4E79" text-anchor="end">{yv:.2}</text>"##,
            ml - 8.0,
            py + 3.5
        );
    }
    for i in 0..=6 {
        let frac = i as f64 / 6.0;
        let xv = x_min + frac * x_span;
        let px = sx(xv);
        let _ = writeln!(
            &mut svg,
            r##"    <line x1="{px:.2}" y1="{:.2}" x2="{px:.2}" y2="{:.2}" stroke="#1E293B" stroke-width="1.0"/>"##,
            mt + ph,
            mt + ph + 5.0
        );
        let _ = writeln!(
            &mut svg,
            r##"    <text x="{px:.2}" y="{:.2}" font-size="10" fill="#1E293B" text-anchor="middle">{xv:.1}</text>"##,
            mt + ph + 26.0
        );
    }
    let _ = writeln!(
        &mut svg,
        r##"    <text x="{:.2}" y="{:.2}" font-size="11" font-weight="bold" fill="#0F172A" text-anchor="middle">Elution Volume (mL, injection-zeroed; delay = {delay_ml:.2} mL)</text>"##,
        ml + pw * 0.5,
        mt + ph + 44.0
    );
    let _ = writeln!(
        &mut svg,
        r##"    <text x="20" y="{:.2}" font-size="11" font-weight="bold" fill="#1F4E79" text-anchor="middle" transform="rotate(-90 20 {:.2})">Absorbance (AU)</text>"##,
        mt + ph * 0.5,
        mt + ph * 0.5
    );
    let _ = writeln!(
        &mut svg,
        r##"    <text x="{:.2}" y="{:.2}" font-size="11" font-weight="bold" fill="#D97706" text-anchor="middle" transform="rotate(90 {:.2} {:.2})">% Buffer B / Cond</text>"##,
        width - 18.0,
        mt + ph * 0.5,
        width - 18.0,
        mt + ph * 0.5
    );
    let _ = writeln!(&mut svg, "  </g>");

    // Layer 3: Traces
    let _ = writeln!(&mut svg, r##"  <g id="layer-traces">"##);
    // Optional %B right-axis trace (0..100%)
    if let Some(pb) = run.channel_by_pred(|k| matches!(k, ChannelKind::PercentBufferB)) {
        let vx = channel_volumes_ml(run, pb)?;
        let sy_b = |v: f64| mt + ph - (v.clamp(0.0, 100.0) / 100.0) * ph;
        let pts = build_polyline_points(&vx, &pb.y, sx, sy_b, 600);
        let _ = writeln!(
            &mut svg,
            r##"    <polyline fill="none" stroke="#D97706" stroke-width="1.4" stroke-dasharray="6,3" points="{pts}"/>"##
        );
        for pct in [0, 50, 100] {
            let py = sy_b(pct as f64);
            let _ = writeln!(
                &mut svg,
                r##"    <text x="{:.2}" y="{:.2}" font-size="9.5" fill="#D97706">{pct}%</text>"##,
                ml + pw + 8.0,
                py + 3.5
            );
        }
    }
    // Optional Conductivity trace scaled to right axis
    if let Some(cond) = run.channel_by_pred(|k| matches!(k, ChannelKind::ConductivityMsCm)) {
        let vx = channel_volumes_ml(run, cond)?;
        let cmax = cond.y.iter().copied().fold(1.0_f64, f64::max) * 1.1;
        let sy_c = |v: f64| mt + ph - (v.clamp(0.0, cmax) / cmax) * ph;
        let pts = build_polyline_points(&vx, &cond.y, sx, sy_c, 600);
        let _ = writeln!(
            &mut svg,
            r##"    <polyline fill="none" stroke="#64748B" stroke-width="1.2" stroke-dasharray="2,3" points="{pts}"/>"##
        );
    }
    // UV 260 dashed teal
    if let Some((ref vx260, ref vy260)) = uv260_pair {
        let pts = build_polyline_points(vx260, vy260, sx, sy_left, 800);
        let _ = writeln!(
            &mut svg,
            r##"    <polyline fill="none" stroke="#2E8B8B" stroke-width="1.4" stroke-dasharray="4,2" points="{pts}"/>"##
        );
    }
    // UV 280 primary navy
    let pts280 = build_polyline_points(&x280, &y280, sx, sy_left, 800);
    let _ = writeln!(
        &mut svg,
        r##"    <polyline fill="none" stroke="#1F4E79" stroke-width="2.0" points="{pts280}"/>"##
    );
    let _ = writeln!(&mut svg, "  </g>");

    // Layer 4: Title, legend, verified caption box & Non-GMP posture
    let _ = writeln!(&mut svg, r##"  <g id="layer-annotations">"##);
    let _ = writeln!(
        &mut svg,
        r##"    <text x="{ml:.2}" y="28" font-size="14" font-weight="bold" fill="#0F172A">{} — Protein Purification Figure 1A</text>"##,
        esc(&run.title)
    );
    let _ = writeln!(
        &mut svg,
        r##"    <text x="{:.2}" y="28" font-size="9.5" fill="#64748B" text-anchor="end">{}</text>"##,
        ml + pw,
        esc(POSTURE_NOTICE)
    );

    // Legend bar
    let _ = writeln!(
        &mut svg,
        r##"    <text x="{ml:.2}" y="44" font-size="9.5" fill="#1F4E79">━━ UV 280 nm</text>"##
    );
    let _ = writeln!(
        &mut svg,
        r##"    <text x="{:.2}" y="44" font-size="9.5" fill="#2E8B8B">┄┄ UV 260 nm</text>"##,
        ml + 100.0
    );
    let _ = writeln!(
        &mut svg,
        r##"    <text x="{:.2}" y="44" font-size="9.5" fill="#D97706">┅┅ % Buffer B</text>"##,
        ml + 200.0
    );
    let _ = writeln!(
        &mut svg,
        r##"    <text x="{:.2}" y="44" font-size="9.5" fill="#64748B">··· Conductivity</text>"##,
        ml + 305.0
    );

    // Verified caption box at bottom
    let cap_y = height - 58.0;
    let _ = writeln!(
        &mut svg,
        r##"    <rect x="{ml:.2}" y="{cap_y:.2}" width="{pw:.2}" height="46" rx="4" fill="#F8FAFC" stroke="#CBD5E1" stroke-width="1"/>"##
    );
    let yield_str = if let Some(p) = pool_yield {
        format!(
            "Pool [{}]: {:.2} mg ({:.2} mg/mL in {:.1} mL) | pathlength = {:.1} mm | MW = {:.1} kDa | eps280 = {:.0}",
            p.pooled_fraction_ids.join(","),
            p.protein_mass_mg,
            p.mean_concentration_mg_ml,
            p.pool_volume_ml,
            p.flow_cell_pathlength_mm,
            p.molecular_weight_da / 1000.0,
            p.extinction_coeff_m_inv_cm_inv
        )
    } else {
        "Pool Yield: pending confirmed flow-cell pathlength and construct parameters".into()
    };
    let purity_str = match (a260_a280, sec_mw) {
        (Some(a), Some(m)) => format!(
            "A260/A280 = {:.2} (NA flag: {}) | {}: {}",
            a.ratio,
            a.nucleic_acid_contamination_flag,
            m.label,
            m.apparent_mw_kda
                .map(|v| format!("{v:.1} kDa"))
                .unwrap_or_else(|| format!("{:?}", m.regime))
        ),
        (Some(a), None) => format!(
            "A260/A280 = {:.2} (NA flag: {})",
            a.ratio, a.nucleic_acid_contamination_flag
        ),
        (None, Some(m)) => format!(
            "{}: {}",
            m.label,
            m.apparent_mw_kda
                .map(|v| format!("{v:.1} kDa"))
                .unwrap_or_else(|| format!("{:?}", m.regime))
        ),
        (None, None) => "A260/A280 & SEC MW: not computed".into(),
    };
    let _ = writeln!(
        &mut svg,
        r##"    <text x="{:.2}" y="{:.2}" font-size="9.5" font-weight="bold" fill="#0F172A">{}</text>"##,
        ml + 10.0,
        cap_y + 17.0,
        esc(&yield_str)
    );
    let _ = writeln!(
        &mut svg,
        r##"    <text x="{:.2}" y="{:.2}" font-size="9.5" fill="#334155">{}</text>"##,
        ml + 10.0,
        cap_y + 35.0,
        esc(&purity_str)
    );
    let _ = writeln!(&mut svg, "  </g>");
    let _ = writeln!(&mut svg, "</svg>");

    sanitize_svg_firewall(&svg)
}

/// Render a **Chiral Butterfly Mirror Plot** SVG:
/// - Top half: Racemate reference pointing UP
/// - Bottom half: Enantioenriched sample pointing DOWN (mirrored)
/// - Tangent-skim baseline overlay on minor rider peak
/// - Callout pill with `%ee`, `er`, `Rs`, certification badge, and Pharmacopeia `MethodConvention`
pub fn render_chiral_butterfly(
    racemate: Option<&ChromRun>,
    sample: &ChromRun,
    chiral: &ChiralEeResult,
) -> Result<String, ChromRenderError> {
    let sch = sample
        .primary_signal_channel()
        .ok_or_else(|| ChromRenderError::MissingData("chiral sample channel missing".into()))?;
    let sx_data = &sch.x;
    let sy_data = sch.y_in_au();
    if sx_data.len() < 2 {
        return Err(ChromRenderError::MissingData("chiral sample < 2 points".into()));
    }

    let width = 900.0_f64;
    let height = 500.0_f64;
    let ml = 72.0_f64;
    let mr = 36.0_f64;
    let mt = 56.0_f64;
    let mb = 84.0_f64;
    let pw = width - ml - mr;
    let ph = height - mt - mb;
    let mid_y = mt + ph * 0.5;
    let half_h = ph * 0.45;

    let x_min = sx_data.iter().copied().fold(f64::INFINITY, f64::min);
    let x_max = sx_data.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let x_span = (x_max - x_min).max(1e-6);

    let s_max = sy_data.iter().copied().fold(0.01_f64, f64::max);
    let r_max = racemate
        .and_then(|r| r.primary_signal_channel())
        .map(|c| c.y_in_au().into_iter().fold(0.01_f64, f64::max))
        .unwrap_or(s_max);

    let sx = |v: f64| ml + ((v - x_min) / x_span) * pw;
    let sy_top = |v: f64| mid_y - (v.max(0.0) / r_max) * half_h;
    let sy_bot = |v: f64| mid_y + (v.max(0.0) / s_max) * half_h;

    let mut svg = String::with_capacity(8192);
    let _ = writeln!(
        &mut svg,
        r##"<svg xmlns="http://www.w3.org/2000/svg" width="900" height="500" viewBox="0 0 900 500" font-family="Helvetica, Arial, sans-serif">"##
    );
    let _ = writeln!(&mut svg, r##"  <rect x="0" y="0" width="900" height="500" fill="#FFFFFF"/>"##);

    let _ = writeln!(&mut svg, r##"  <g id="layer-axes">"##);
    let _ = writeln!(
        &mut svg,
        r##"    <rect x="{ml:.2}" y="{mt:.2}" width="{pw:.2}" height="{ph:.2}" fill="none" stroke="#1E293B" stroke-width="1.2"/>"##
    );
    let _ = writeln!(
        &mut svg,
        r##"    <line x1="{ml:.2}" y1="{mid_y:.2}" x2="{:.2}" y2="{mid_y:.2}" stroke="#334155" stroke-width="1.2"/>"##,
        ml + pw
    );
    for i in 0..=6 {
        let xv = x_min + (i as f64 / 6.0) * x_span;
        let px = sx(xv);
        let _ = writeln!(
            &mut svg,
            r##"    <text x="{px:.2}" y="{:.2}" font-size="10" fill="#1E293B" text-anchor="middle">{xv:.1}</text>"##,
            mt + ph + 18.0
        );
    }
    let _ = writeln!(
        &mut svg,
        r##"    <text x="{:.2}" y="{:.2}" font-size="11" font-weight="bold" fill="#0F172A" text-anchor="middle">Retention Time (min)</text>"##,
        ml + pw * 0.5,
        mt + ph + 38.0
    );
    let _ = writeln!(
        &mut svg,
        r##"    <text x="{:.2}" y="{:.2}" font-size="10" font-weight="bold" fill="#475569">Racemate Reference (+)</text>"##,
        ml + 10.0,
        mt + 18.0
    );
    let _ = writeln!(
        &mut svg,
        r##"    <text x="{:.2}" y="{:.2}" font-size="10" font-weight="bold" fill="#1F4E79">Enantioenriched Sample (inverted)</text>"##,
        ml + 10.0,
        mt + ph - 10.0
    );
    let _ = writeln!(&mut svg, "  </g>");

    let _ = writeln!(&mut svg, r##"  <g id="layer-fractions"></g>"##);

    let _ = writeln!(&mut svg, r##"  <g id="layer-traces">"##);
    if let Some(rac) = racemate
        && let Some(rch) = rac.primary_signal_channel() {
            let ry = rch.y_in_au();
            let rpts = build_polyline_points(&rch.x, &ry, sx, sy_top, 800);
            let _ = writeln!(
                &mut svg,
                r##"    <polyline fill="none" stroke="#64748B" stroke-width="1.8" points="{rpts}"/>"##
            );
        }
    let spts = build_polyline_points(sx_data, &sy_data, sx, sy_bot, 800);
    let _ = writeln!(
        &mut svg,
        r##"    <polyline fill="none" stroke="#1F4E79" stroke-width="2.0" points="{spts}"/>"##
    );

    // Overlay exponential tangent-skim baseline curve on inverted sample if present
    for pk in &chiral.sample_peaks {
        if !pk.skim_curve.is_empty() {
            let mut kpts = String::new();
            for &(kx, ky) in &pk.skim_curve {
                let _ = write!(&mut kpts, "{:.2},{:.2} ", sx(kx), sy_bot(ky));
            }
            let _ = writeln!(
                &mut svg,
                r##"    <polyline fill="none" stroke="#DC2626" stroke-width="1.6" stroke-dasharray="4,2" points="{}"/>"##,
                kpts.trim()
            );
        }
    }
    let _ = writeln!(&mut svg, "  </g>");

    let _ = writeln!(&mut svg, r##"  <g id="layer-annotations">"##);
    let _ = writeln!(
        &mut svg,
        r##"    <text x="{ml:.2}" y="26" font-size="14" font-weight="bold" fill="#0F172A">{} — Chiral Butterfly Mirror Plot</text>"##,
        esc(&sample.title)
    );
    let _ = writeln!(
        &mut svg,
        r##"    <text x="{:.2}" y="26" font-size="9.5" fill="#64748B" text-anchor="end">{}</text>"##,
        ml + pw,
        esc(POSTURE_NOTICE)
    );
    // Method convention pill
    let _ = writeln!(
        &mut svg,
        r##"    <rect x="{ml:.2}" y="34" width="330" height="18" rx="9" fill="#EEF2FF" stroke="#6366F1" stroke-width="0.8"/>"##
    );
    let _ = writeln!(
        &mut svg,
        r##"    <text x="{:.2}" y="46.5" font-size="9.5" font-weight="bold" fill="#3730A3">{}</text>"##,
        ml + 10.0,
        esc(&chiral.convention_badge)
    );

    // Metrics callout pill
    let cert_color = if chiral.certified { "#059669" } else { "#DC2626" };
    let cert_label = if chiral.certified {
        "CERTIFIED (Racemate Verified)"
    } else {
        "UNVERIFIED / QC FLAGGED"
    };
    let pill_x = ml + pw - 340.0;
    let _ = writeln!(
        &mut svg,
        r##"    <rect x="{pill_x:.2}" y="{:.2}" width="332" height="58" rx="6" fill="#F8FAFC" stroke="{cert_color}" stroke-width="1.2"/>"##,
        mt + 10.0
    );
    let _ = writeln!(
        &mut svg,
        r##"    <text x="{:.2}" y="{:.2}" font-size="11" font-weight="bold" fill="#0F172A">ee = {:.2}%  |  er = {:.1}:{:.1}  |  Rs = {:.2}</text>"##,
        pill_x + 10.0,
        mt + 28.0,
        chiral.ee_percent,
        chiral.er_major_percent,
        chiral.er_minor_percent,
        chiral.resolution_rs
    );
    let _ = writeln!(
        &mut svg,
        r##"    <text x="{:.2}" y="{:.2}" font-size="9.5" fill="{cert_color}" font-weight="bold">{cert_label}</text>"##,
        pill_x + 10.0,
        mt + 44.0
    );
    let _ = writeln!(
        &mut svg,
        r##"    <text x="{:.2}" y="{:.2}" font-size="9" fill="#475569">Mode: {:?} (Perp-drop comparison: {:.2}% ee)</text>"##,
        pill_x + 10.0,
        mt + 59.0,
        chiral.separation_mode_used,
        chiral.perp_drop_ee_percent
    );
    let _ = writeln!(&mut svg, "  </g>");
    let _ = writeln!(&mut svg, "</svg>");

    sanitize_svg_firewall(&svg)
}

/// Render a **Multi-Run Biologics SEC Stress Overlay** SVG (overlaid or stacked)
/// with locked `% HMW / % Monomer / % LMW` & `Total Area Recovery (% vs. T0)` callout table.
pub fn render_sec_stress_overlay(
    runs: &[ChromRun],
    overlay: &SecStressOverlayResult,
    stacked: bool,
) -> Result<String, ChromRenderError> {
    if runs.is_empty() {
        return Err(ChromRenderError::MissingData("no SEC runs to render".into()));
    }
    let width = 960.0_f64;
    let height = 540.0_f64;
    let ml = 68.0_f64;
    let mr = 315.0_f64; // room for crisp callout table on right
    let mt = 52.0_f64;
    let mb = 64.0_f64;
    let pw = width - ml - mr;
    let ph = height - mt - mb;

    let mut x_min = f64::INFINITY;
    let mut x_max = f64::NEG_INFINITY;
    let mut y_max = 0.01_f64;

    let mut traces = Vec::new();
    for r in runs {
        let ch = r
            .primary_signal_channel()
            .ok_or_else(|| ChromRenderError::MissingData(format!("missing channel in {}", r.id)))?;
        let y = ch.y_in_au();
        for &xv in &ch.x {
            x_min = x_min.min(xv);
            x_max = x_max.max(xv);
        }
        for &yv in &y {
            y_max = y_max.max(yv);
        }
        traces.push((ch.x.as_slice(), y));
    }
    let x_span = (x_max - x_min).max(1e-6);
    let sx = |v: f64| ml + ((v - x_min) / x_span) * pw;

    let mut svg = String::with_capacity(10_240);
    let _ = writeln!(
        &mut svg,
        r##"<svg xmlns="http://www.w3.org/2000/svg" width="960" height="540" viewBox="0 0 960 540" font-family="Helvetica, Arial, sans-serif">"##
    );
    let _ = writeln!(&mut svg, r##"  <rect x="0" y="0" width="960" height="540" fill="#FFFFFF"/>"##);

    let _ = writeln!(&mut svg, r##"  <g id="layer-axes">"##);
    let _ = writeln!(
        &mut svg,
        r##"    <rect x="{ml:.2}" y="{mt:.2}" width="{pw:.2}" height="{ph:.2}" fill="none" stroke="#1E293B" stroke-width="1.2"/>"##
    );
    for i in 0..=6 {
        let xv = x_min + (i as f64 / 6.0) * x_span;
        let px = sx(xv);
        let _ = writeln!(
            &mut svg,
            r##"    <text x="{px:.2}" y="{:.2}" font-size="10" fill="#1E293B" text-anchor="middle">{xv:.1}</text>"##,
            mt + ph + 18.0
        );
    }
    let _ = writeln!(
        &mut svg,
        r##"    <text x="{:.2}" y="{:.2}" font-size="11" font-weight="bold" fill="#0F172A" text-anchor="middle">Retention Time (min)</text>"##,
        ml + pw * 0.5,
        mt + ph + 40.0
    );
    let _ = writeln!(
        &mut svg,
        r##"    <text x="18" y="{:.2}" font-size="11" font-weight="bold" fill="#0F172A" text-anchor="middle" transform="rotate(-90 18 {:.2})">UV 280 Absorbance (AU)</text>"##,
        mt + ph * 0.5,
        mt + ph * 0.5
    );
    let _ = writeln!(&mut svg, "  </g>");
    let _ = writeln!(&mut svg, r##"  <g id="layer-fractions"></g>"##);

    let _ = writeln!(&mut svg, r##"  <g id="layer-traces">"##);
    let n_runs = traces.len().max(1);
    for (idx, (tx, ty)) in traces.iter().enumerate() {
        let color = OKABE_ITO[idx % OKABE_ITO.len()];
        let sy = |v: f64| -> f64 {
            if stacked {
                let slot_h = ph / (n_runs as f64);
                let base_y = mt + ph - (idx as f64) * slot_h - 4.0;
                base_y - (v.max(0.0) / (y_max * 1.08)) * (slot_h * 0.88)
            } else {
                mt + ph - (v.max(0.0) / (y_max * 1.12)) * ph
            }
        };
        let pts = build_polyline_points(tx, ty, sx, sy, 700);
        let _ = writeln!(
            &mut svg,
            r##"    <polyline fill="none" stroke="{color}" stroke-width="1.7" points="{pts}"/>"##
        );
    }
    let _ = writeln!(&mut svg, "  </g>");

    // Right-hand callout table
    let _ = writeln!(&mut svg, r##"  <g id="layer-annotations">"##);
    let _ = writeln!(
        &mut svg,
        r##"    <text x="{ml:.2}" y="28" font-size="14" font-weight="bold" fill="#0F172A">Biologics SEC Stress Overlay ({} Runs)</text>"##,
        runs.len()
    );
    let _ = writeln!(
        &mut svg,
        r##"    <text x="{:.2}" y="28" font-size="9.5" fill="#64748B" text-anchor="end">{}</text>"##,
        width - 16.0,
        esc(POSTURE_NOTICE)
    );

    let tx0 = ml + pw + 16.0;
    let tw = mr - 28.0;
    let th = 42.0 + (overlay.runs.len() as f64) * 26.0 + 18.0;
    let _ = writeln!(
        &mut svg,
        r##"    <rect x="{tx0:.2}" y="{mt:.2}" width="{tw:.2}" height="{th:.2}" rx="5" fill="#F8FAFC" stroke="#CBD5E1" stroke-width="1"/>"##
    );
    let _ = writeln!(
        &mut svg,
        r##"    <text x="{:.2}" y="{:.2}" font-size="10" font-weight="bold" fill="#0F172A">Run / Timepoint</text>"##,
        tx0 + 8.0,
        mt + 20.0
    );
    let _ = writeln!(
        &mut svg,
        r##"    <text x="{:.2}" y="{:.2}" font-size="9.5" font-weight="bold" fill="#0F172A" text-anchor="end">%HMW  %Mono  Rec%</text>"##,
        tx0 + tw - 8.0,
        mt + 20.0
    );
    let _ = writeln!(
        &mut svg,
        r##"    <line x1="{:.2}" y1="{:.2}" x2="{:.2}" y2="{:.2}" stroke="#CBD5E1" stroke-width="0.9"/>"##,
        tx0 + 6.0,
        mt + 28.0,
        tx0 + tw - 6.0,
        mt + 28.0
    );

    for (idx, rm) in overlay.runs.iter().enumerate() {
        let color = OKABE_ITO[idx % OKABE_ITO.len()];
        let ry = mt + 48.0 + (idx as f64) * 26.0;
        let _ = writeln!(
            &mut svg,
            r##"    <rect x="{:.2}" y="{:.2}" width="8" height="8" rx="2" fill="{color}"/>"##,
            tx0 + 8.0,
            ry - 7.5
        );
        let _ = writeln!(
            &mut svg,
            r##"    <text x="{:.2}" y="{ry:.2}" font-size="9.5" fill="#0F172A">{}</text>"##,
            tx0 + 21.0,
            esc(&rm.timepoint_label)
        );
        let rec_fill = if rm.insoluble_frit_loss_flag {
            "#DC2626"
        } else {
            "#0F172A"
        };
        let flag_suffix = if rm.insoluble_frit_loss_flag { "!" } else { "" };
        let _ = writeln!(
            &mut svg,
            r##"    <text x="{:.2}" y="{ry:.2}" font-size="9.5" font-weight="bold" fill="{rec_fill}" text-anchor="end">{:.1}%  {:.1}%  {:.1}%{flag_suffix}</text>"##,
            tx0 + tw - 8.0,
            rm.hmw_percent,
            rm.monomer_percent,
            rm.total_area_recovery_pct
        );
    }

    let _ = writeln!(
        &mut svg,
        r##"    <text x="{:.2}" y="{:.2}" font-size="8.5" fill="#64748B">Rec% = Total Area Recovery vs T0 (&lt;90% = frit-loss alert)</text>"##,
        tx0 + 8.0,
        mt + th - 6.0
    );
    let _ = writeln!(&mut svg, "  </g>");
    let _ = writeln!(&mut svg, "</svg>");

    sanitize_svg_firewall(&svg)
}

/// Render an **Analytical Chromatogram with Integrated Peaks & Baseline** SVG:
/// - Baseline curve (dashed slate), shaded integrated peak areas (honoring tangent-skim curves),
///   primary signal trace (solid navy), peak apex labels, Pharmacopeia convention pill, and
///   permanent Non-GMP posture notice.
pub fn render_analytical_peaks_svg(
    run: &ChromRun,
    x: &[f64],
    y: &[f64],
    baseline: &[f64],
    summary: &IntegrationSummary,
) -> Result<String, ChromRenderError> {
    let n = x.len();
    if n != y.len() || n != baseline.len() || n < 2 {
        return Err(ChromRenderError::MissingData(
            "render_analytical_peaks_svg requires equal x/y/baseline length >= 2".into(),
        ));
    }

    let width = 920.0_f64;
    let height = 500.0_f64;
    let ml = 72.0_f64;
    let mr = 32.0_f64;
    let mt = 60.0_f64;
    let mb = 96.0_f64;
    let pw = width - ml - mr;
    let ph = height - mt - mb;

    let x_min = x.iter().copied().fold(f64::INFINITY, f64::min);
    let x_max = x.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let x_span = (x_max - x_min).max(1e-6);

    let mut y_min = 0.0_f64;
    let mut y_max = 0.01_f64;
    for (&yv, &bv) in y.iter().zip(baseline.iter()) {
        if yv.is_finite() {
            y_min = y_min.min(yv);
            y_max = y_max.max(yv);
        }
        if bv.is_finite() {
            y_min = y_min.min(bv);
            y_max = y_max.max(bv);
        }
    }
    let y_span = (y_max - y_min).max(1e-6);
    let y_lo = y_min - 0.04 * y_span;
    let y_hi = y_max + 0.14 * y_span;
    let y_range = (y_hi - y_lo).max(1e-9);

    let sx = |xv: f64| ml + ((xv - x_min) / x_span) * pw;
    let sy = |yv: f64| mt + ph - ((yv - y_lo) / y_range) * ph;

    let mut svg = String::with_capacity(8192);
    let _ = writeln!(
        &mut svg,
        r##"<svg xmlns="http://www.w3.org/2000/svg" width="920" height="500" viewBox="0 0 920 500" font-family="Helvetica, Arial, sans-serif">"##
    );
    let _ = writeln!(
        &mut svg,
        r##"  <rect x="0" y="0" width="920" height="500" fill="#FFFFFF"/>"##
    );

    // Layer 1: Axes & gridlines
    let _ = writeln!(&mut svg, r##"  <g id="layer-axes">"##);
    let _ = writeln!(
        &mut svg,
        r##"    <rect x="{ml:.2}" y="{mt:.2}" width="{pw:.2}" height="{ph:.2}" fill="none" stroke="#1E293B" stroke-width="1.2"/>"##
    );
    for i in 0..=5 {
        let frac = i as f64 / 5.0;
        let yv = y_lo + frac * y_range;
        let py = sy(yv);
        let _ = writeln!(
            &mut svg,
            r##"    <line x1="{ml:.2}" y1="{py:.2}" x2="{:.2}" y2="{py:.2}" stroke="#E2E8F0" stroke-width="0.7"/>"##,
            ml + pw
        );
        let _ = writeln!(
            &mut svg,
            r##"    <text x="{:.2}" y="{:.2}" font-size="9.5" fill="#1E293B" text-anchor="end">{yv:.3}</text>"##,
            ml - 8.0,
            py + 3.5
        );
    }
    for i in 0..=6 {
        let frac = i as f64 / 6.0;
        let xv = x_min + frac * x_span;
        let px = sx(xv);
        let _ = writeln!(
            &mut svg,
            r##"    <line x1="{px:.2}" y1="{:.2}" x2="{px:.2}" y2="{:.2}" stroke="#1E293B" stroke-width="1.0"/>"##,
            mt + ph,
            mt + ph + 4.5
        );
        let _ = writeln!(
            &mut svg,
            r##"    <text x="{px:.2}" y="{:.2}" font-size="9.5" fill="#1E293B" text-anchor="middle">{xv:.2}</text>"##,
            mt + ph + 18.0
        );
    }
    let _ = writeln!(
        &mut svg,
        r##"    <text x="{:.2}" y="{:.2}" font-size="11" font-weight="bold" fill="#0F172A" text-anchor="middle">Retention Time / Axis</text>"##,
        ml + pw * 0.5,
        mt + ph + 36.0
    );
    let _ = writeln!(
        &mut svg,
        r##"    <text x="18" y="{:.2}" font-size="11" font-weight="bold" fill="#0F172A" text-anchor="middle" transform="rotate(-90 18 {:.2})">Signal Response</text>"##,
        mt + ph * 0.5,
        mt + ph * 0.5
    );
    let _ = writeln!(&mut svg, "  </g>");

    // Layer 2: Shaded integrated peak polygons
    let _ = writeln!(&mut svg, r##"  <g id="layer-peaks">"##);
    let peak_fills = ["#BFDBFE", "#CCFBF1", "#FDE68A", "#E9D5FF", "#A7F3D0", "#FECACA"];
    for (p_idx, pk) in summary.peaks.iter().enumerate() {
        let s_i = x.partition_point(|&v| v < pk.start_x).min(n - 1);
        let e_i = x.partition_point(|&v| v <= pk.end_x).saturating_sub(1).min(n - 1);
        if e_i > s_i {
            let fill = peak_fills[p_idx % peak_fills.len()];
            let mut poly = String::with_capacity((e_i - s_i + 4) * 16);
            let step = ((e_i - s_i) / 160).max(1);
            let mut i = s_i;
            while i <= e_i {
                let _ = write!(&mut poly, "{:.2},{:.2} ", sx(x[i]), sy(y[i]));
                if i == e_i {
                    break;
                }
                i = (i + step).min(e_i);
            }
            let mut j = e_i;
            loop {
                let _ = write!(&mut poly, "{:.2},{:.2} ", sx(x[j]), sy(baseline[j]));
                if j <= s_i {
                    break;
                }
                j = j.saturating_sub(step).max(s_i);
            }
            let _ = writeln!(
                &mut svg,
                r##"    <polygon points="{}" fill="{fill}" fill-opacity="0.45" stroke="none"/>"##,
                poly.trim()
            );
            // Boundary drop ticks
            let px_s = sx(x[s_i]);
            let px_e = sx(x[e_i]);
            let _ = writeln!(
                &mut svg,
                r##"    <line x1="{px_s:.2}" y1="{:.2}" x2="{px_s:.2}" y2="{:.2}" stroke="#475569" stroke-width="0.9" stroke-dasharray="2,2"/>"##,
                sy(baseline[s_i]),
                sy(y[s_i])
            );
            let _ = writeln!(
                &mut svg,
                r##"    <line x1="{px_e:.2}" y1="{:.2}" x2="{px_e:.2}" y2="{:.2}" stroke="#475569" stroke-width="0.9" stroke-dasharray="2,2"/>"##,
                sy(baseline[e_i]),
                sy(y[e_i])
            );
        }
        // Exponential tangent skim curve if present
        if !pk.skim_curve.is_empty() {
            let mut kpts = String::new();
            for &(kx, ky_net) in &pk.skim_curve {
                let idx = x.partition_point(|&v| v < kx).min(n - 1);
                let _ = write!(&mut kpts, "{:.2},{:.2} ", sx(kx), sy(baseline[idx] + ky_net));
            }
            let _ = writeln!(
                &mut svg,
                r##"    <polyline fill="none" stroke="#DC2626" stroke-width="1.5" stroke-dasharray="4,2" points="{}"/>"##,
                kpts.trim()
            );
        }
    }
    let _ = writeln!(&mut svg, "  </g>");

    // Layer 3: Baseline & primary chromatogram trace
    let _ = writeln!(&mut svg, r##"  <g id="layer-traces">"##);
    let base_pts = build_polyline_points(x, baseline, sx, sy, 800);
    let _ = writeln!(
        &mut svg,
        r##"    <polyline fill="none" stroke="#64748B" stroke-width="1.3" stroke-dasharray="5,3" points="{base_pts}"/>"##
    );
    let sig_pts = build_polyline_points(x, y, sx, sy, 900);
    let _ = writeln!(
        &mut svg,
        r##"    <polyline fill="none" stroke="#1F4E79" stroke-width="1.9" points="{sig_pts}"/>"##
    );
    let _ = writeln!(&mut svg, "  </g>");

    // Layer 4: Title, convention pill, peak apex callouts, and footer
    let _ = writeln!(&mut svg, r##"  <g id="layer-annotations">"##);
    let _ = writeln!(
        &mut svg,
        r##"    <text x="{ml:.2}" y="26" font-size="14" font-weight="bold" fill="#0F172A">{} — Analytical Peak Integration</text>"##,
        esc(&run.title)
    );
    let _ = writeln!(
        &mut svg,
        r##"    <text x="{:.2}" y="26" font-size="9.5" fill="#64748B" text-anchor="end">{}</text>"##,
        ml + pw,
        esc(POSTURE_NOTICE)
    );
    let _ = writeln!(
        &mut svg,
        r##"    <rect x="{ml:.2}" y="35" width="350" height="18" rx="9" fill="#EEF2FF" stroke="#6366F1" stroke-width="0.8"/>"##
    );
    let _ = writeln!(
        &mut svg,
        r##"    <text x="{:.2}" y="47.5" font-size="9.2" font-weight="bold" fill="#3730A3">{}</text>"##,
        ml + 10.0,
        esc(&summary.convention_badge)
    );

    // Label up to 12 largest peaks at apex
    let mut labeled: Vec<&chrom_dsp::IntegratedPeak> = summary.peaks.iter().collect();
    labeled.sort_by(|a, b| b.area.total_cmp(&a.area));
    labeled.truncate(12);
    for pk in labeled {
        let apex_i = x.partition_point(|&v| v < pk.retention_x).min(n - 1);
        let px = sx(pk.retention_x).clamp(ml + 12.0, ml + pw - 12.0);
        let py = (sy(y[apex_i]) - 8.0).max(mt + 12.0);
        let tag = match pk.label.as_deref() {
            Some(l) if !l.trim().is_empty() => format!("{l} ({:.2})", pk.retention_x),
            _ => format!("#{} {:.2} ({:.1}%)", pk.index, pk.retention_x, pk.area_percent),
        };
        let _ = writeln!(
            &mut svg,
            r##"    <text x="{px:.2}" y="{py:.2}" font-size="8.5" font-weight="bold" fill="#0F172A" text-anchor="middle">{}</text>"##,
            esc(&tag)
        );
    }

    let manual_flag = summary.peaks.iter().any(|p| p.manual_edited);
    let foot_y = height - 38.0;
    let _ = writeln!(
        &mut svg,
        r##"    <rect x="{ml:.2}" y="{foot_y:.2}" width="{pw:.2}" height="28" rx="4" fill="#F8FAFC" stroke="#CBD5E1" stroke-width="0.9"/>"##
    );
    let foot_text = format!(
        "Peaks: {} | Total Area: {:.5} | Manual Overrides: {}",
        summary.peaks.len(),
        summary.total_area,
        if manual_flag { "Active" } else { "Auto" }
    );
    let _ = writeln!(
        &mut svg,
        r##"    <text x="{:.2}" y="{:.2}" font-size="9.5" fill="#334155">{}</text>"##,
        ml + 10.0,
        foot_y + 18.0,
        esc(&foot_text)
    );
    let _ = writeln!(&mut svg, "  </g>");
    let _ = writeln!(&mut svg, "</svg>");

    sanitize_svg_firewall(&svg)
}

/// Package a rendered SVG into a verified `osi.panel.svg/1` semantic SVG object.
pub fn export_osi_panel_svg(
    svg: &str,
    title: impl Into<String>,
    width_px: u32,
    height_px: u32,
) -> Result<OsiPanelSvg, ChromRenderError> {
    let clean = sanitize_svg_firewall(svg)?;
    Ok(OsiPanelSvg {
        contract: "osi.panel.svg/1".to_string(),
        title: title.into(),
        width_px,
        height_px,
        svg: clean,
    })
}

/// Min-max bucket decimation preserving every narrow peak apex and valley within `max_pts`.
fn build_polyline_points<Fx, Fy>(
    x: &[f64],
    y: &[f64],
    sx: Fx,
    sy: Fy,
    max_pts: usize,
) -> String
where
    Fx: Fn(f64) -> f64,
    Fy: Fn(f64) -> f64,
{
    let n = x.len().min(y.len());
    if n == 0 {
        return String::new();
    }
    let cap = max_pts.max(4);
    let mut out = String::with_capacity(n.min(cap) * 14);
    if n <= cap {
        for i in 0..n {
            let _ = write!(&mut out, "{:.2},{:.2} ", sx(x[i]), sy(y[i]));
        }
        return out.trim().to_string();
    }

    // Min-max bucket decimation: divide interior into buckets emitting (min, max) in x-order
    let buckets = (cap / 2).max(2);
    let _ = write!(&mut out, "{:.2},{:.2} ", sx(x[0]), sy(y[0]));
    for b in 0..buckets {
        let start = 1 + (b * (n - 2)) / buckets;
        let end = 1 + ((b + 1) * (n - 2)) / buckets;
        if start >= end {
            continue;
        }
        let mut min_i = start;
        let mut max_i = start;
        for i in (start + 1)..end {
            if y[i] < y[min_i] {
                min_i = i;
            }
            if y[i] > y[max_i] {
                max_i = i;
            }
        }
        if min_i == max_i {
            let _ = write!(&mut out, "{:.2},{:.2} ", sx(x[min_i]), sy(y[min_i]));
        } else if min_i < max_i {
            let _ = write!(
                &mut out,
                "{:.2},{:.2} {:.2},{:.2} ",
                sx(x[min_i]),
                sy(y[min_i]),
                sx(x[max_i]),
                sy(y[max_i])
            );
        } else {
            let _ = write!(
                &mut out,
                "{:.2},{:.2} {:.2},{:.2} ",
                sx(x[max_i]),
                sy(y[max_i]),
                sx(x[min_i]),
                sy(y[min_i])
            );
        }
    }
    let _ = write!(&mut out, "{:.2},{:.2}", sx(x[n - 1]), sy(y[n - 1]));
    out.trim().to_string()
}

fn esc(s: &str) -> String {
    s.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
}
