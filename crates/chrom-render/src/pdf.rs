use std::fmt::Write as _;

use chrom_dsp::{
    ChiralEeResult, IntegrationSummary, PoolYieldResult, SecStressOverlayResult,
    SequenceBatchReport, channel_volumes_ml,
};
use chrom_model::{ChromRun, POSTURE_NOTICE};

use crate::error::ChromRenderError;

type RgbColor = (f64, f64, f64);
type OwnedPdfTrace<'a> = (&'a [f64], Vec<f64>, RgbColor);
type PdfTraceRef<'a> = (&'a [f64], &'a [f64], RgbColor, bool);

/// Render a deterministic clean-room Vector PDF 1.4 for a protein purification chromatogram.
pub fn render_purification_pdf(
    run: &ChromRun,
    pool_yield: Option<&PoolYieldResult>,
) -> Result<Vec<u8>, ChromRenderError> {
    let uv280 = run
        .uv_channel(280.0, 2.0)
        .or_else(|| run.primary_signal_channel())
        .ok_or_else(|| ChromRenderError::MissingData("no UV channel for PDF".into()))?;
    let x = channel_volumes_ml(run, uv280)?;
    let y = uv280.y_in_au();

    let subtitle = match pool_yield {
        Some(p) => format!(
            "Pool yield: {:.2} mg ({:.2} mg/mL, pathlength {:.1} mm, MW {:.1} kDa)",
            p.protein_mass_mg,
            p.mean_concentration_mg_ml,
            p.flow_cell_pathlength_mm,
            p.molecular_weight_da / 1000.0
        ),
        None => "Pool yield: not confirmed".to_string(),
    };

    Ok(build_vector_pdf_14(
        &format!("{} - Purification Figure 1A", run.title),
        &subtitle,
        &[(&x, &y, (0.12, 0.31, 0.47), false)],
        "Elution Volume (mL)",
        "UV 280 Absorbance (AU)",
        false,
    ))
}

/// Render a deterministic Vector PDF 1.4 for a Chiral Butterfly mirror plot:
/// racemate reference pointing UP above centerline, enantioenriched sample mirrored DOWN below.
pub fn render_chiral_butterfly_pdf(
    racemate: Option<&ChromRun>,
    sample: &ChromRun,
    chiral: &ChiralEeResult,
) -> Result<Vec<u8>, ChromRenderError> {
    let sch = sample
        .primary_signal_channel()
        .ok_or_else(|| ChromRenderError::MissingData("missing chiral sample channel".into()))?;
    let sy = sch.y_in_au();
    let mut series: Vec<(OwnedPdfTrace<'_>, bool)> = Vec::new();
    if let Some(rac) = racemate
        && let Some(rch) = rac.primary_signal_channel()
    {
        series.push(((&rch.x, rch.y_in_au(), (0.40, 0.45, 0.55)), false));
    }
    // Mirror enantioenriched sample downward in butterfly mode
    series.push(((&sch.x, sy, (0.12, 0.31, 0.47)), true));
    let refs: Vec<PdfTraceRef<'_>> = series
        .iter()
        .map(|((x, y, c), inv)| (*x, y.as_slice(), *c, *inv))
        .collect();
    let subtitle = format!(
        "ee = {:.2}% | er = {:.1}:{:.1} | Rs = {:.2} | {} | Certified: {}",
        chiral.ee_percent,
        chiral.er_major_percent,
        chiral.er_minor_percent,
        chiral.resolution_rs,
        chiral.convention_badge,
        chiral.certified
    );
    Ok(build_vector_pdf_14(
        &format!("{} - Chiral HPLC Butterfly Mirror Plot", sample.title),
        &subtitle,
        &refs,
        "Retention Time (min)",
        "Normalized UV Absorbance (AU)",
        true,
    ))
}

/// Render a deterministic Vector PDF 1.4 for a multi-run Biologics SEC Stress Overlay.
pub fn render_sec_overlay_pdf(
    runs: &[ChromRun],
    overlay: &SecStressOverlayResult,
) -> Result<Vec<u8>, ChromRenderError> {
    let palette = [
        (0.12, 0.31, 0.47),
        (0.18, 0.55, 0.55),
        (0.85, 0.47, 0.02),
        (0.58, 0.20, 0.92),
        (0.02, 0.59, 0.41),
        (0.86, 0.15, 0.15),
    ];
    let mut owned = Vec::new();
    for (i, r) in runs.iter().enumerate() {
        let ch = r
            .primary_signal_channel()
            .ok_or_else(|| ChromRenderError::MissingData(format!("missing channel in {}", r.id)))?;
        owned.push((ch.x.as_slice(), ch.y_in_au(), palette[i % palette.len()]));
    }
    let refs: Vec<PdfTraceRef<'_>> = owned
        .iter()
        .map(|(x, y, c)| (*x, y.as_slice(), *c, false))
        .collect();
    let min_rec = overlay
        .runs
        .iter()
        .map(|r| r.total_area_recovery_pct)
        .fold(100.0_f64, f64::min);
    let subtitle = format!(
        "{} SEC runs | T0 ref: {} | Min Total Area Recovery vs T0: {:.1}%",
        overlay.runs.len(),
        overlay.t0_run_id,
        min_rec
    );
    Ok(build_vector_pdf_14(
        "Biologics SEC Stress Overlay",
        &subtitle,
        &refs,
        "Retention Time (min)",
        "UV 280 Absorbance (AU)",
        false,
    ))
}

/// Render a deterministic Vector PDF 1.4 for an analytical chromatogram with baseline and peaks.
pub fn render_analytical_peaks_pdf(
    run: &ChromRun,
    x: &[f64],
    y: &[f64],
    baseline: &[f64],
    summary: &IntegrationSummary,
) -> Result<Vec<u8>, ChromRenderError> {
    if x.len() != y.len() || x.len() != baseline.len() || x.len() < 2 {
        return Err(ChromRenderError::MissingData(
            "render_analytical_peaks_pdf requires equal x/y/baseline length >= 2".into(),
        ));
    }
    let subtitle = format!(
        "Peaks: {} | Total Area: {:.5} | {}",
        summary.peaks.len(),
        summary.total_area,
        summary.convention_badge
    );
    Ok(build_vector_pdf_14(
        &format!("{} - Analytical Peak Integration", run.title),
        &subtitle,
        &[
            (x, baseline, (0.45, 0.50, 0.58), false),
            (x, y, (0.12, 0.31, 0.47), false),
        ],
        "Retention Time / Axis",
        "Signal Response",
        false,
    ))
}

/// Render a deterministic Vector PDF 1.4 summary report for a multi-injection sequence batch
/// (calibration WLS metrics, QC/Unknown pass/fail table, carryover badge, and Non-GMP posture notice).
pub fn render_sequence_batch_pdf(report: &SequenceBatchReport) -> Result<Vec<u8>, ChromRenderError> {
    let w = 792.0_f64;
    let h = 612.0_f64;
    let ml = 42.0_f64;
    let mr = 42.0_f64;
    let cw = w - ml - mr;

    let mut content = String::with_capacity(8192);
    // White page background
    let _ = writeln!(&mut content, "1 1 1 rg 0 0 {w:.1} {h:.1} re f");

    // Header band
    let _ = writeln!(&mut content, "0.06 0.09 0.16 rg");
    let _ = writeln!(
        &mut content,
        "BT /F1 14 Tf {ml:.1} {:.1} Td ({}) Tj ET",
        h - 36.0,
        pdf_escape(&format!("ChromSmith Sequence Batch Report - {}", report.method_name))
    );
    let _ = writeln!(&mut content, "0.28 0.33 0.41 rg");
    let _ = writeln!(
        &mut content,
        "BT /F1 8.5 Tf {ml:.1} {:.1} Td ({}) Tj ET",
        h - 51.0,
        pdf_escape(&format!("{}  |  {}", report.convention_badge, report.posture_notice))
    );

    // Overall PASS/FAIL pill
    let (br, bg, bb, badge_txt) = if report.overall_passed {
        (0.02, 0.59, 0.41, "BATCH: PASS")
    } else {
        (0.86, 0.15, 0.15, "BATCH: FAIL")
    };
    let bx = w - mr - 102.0;
    let by = h - 46.0;
    let _ = writeln!(&mut content, "{br:.2} {bg:.2} {bb:.2} rg {bx:.1} {by:.1} 102 20 re f");
    let _ = writeln!(
        &mut content,
        "1 1 1 rg BT /F1 9.5 Tf {:.1} {:.1} Td ({badge_txt}) Tj ET",
        bx + 14.0,
        by + 6.5
    );

    // Calibration & carryover summary cards
    let mut cur_y = h - 74.0;
    for cal in report.calibrations.iter().take(3) {
        let _ = writeln!(
            &mut content,
            "0.97 0.98 0.99 rg 0.80 0.84 0.89 RG 0.8 w {ml:.1} {:.1} {cw:.1} 34 re B",
            cur_y - 26.0
        );
        let cal_line = if let Some(ref c) = cal.calibration {
            format!(
                "{} ({}) | Weighting: {:?} | Slope: {:.5} | Int: {:.5} | R2w: {:.5} | LOD/LOQ: {:.3}/{:.3}",
                cal.compound_name,
                cal.concentration_unit,
                c.weighting,
                c.slope,
                c.intercept,
                c.r_squared_weighted,
                c.lod,
                c.loq
            )
        } else {
            format!("{} | Calibration curve unavailable", cal.compound_name)
        };
        let co_str = match cal.max_blank_carryover_pct_of_lloq {
            Some(v) => format!(
                "Max Blank Carryover: {:.2}% of LLOQ ({})",
                v,
                if cal.carryover_passed { "PASS" } else { "FAIL" }
            ),
            None => "Blank Carryover: N/A".to_string(),
        };
        let _ = writeln!(
            &mut content,
            "0.06 0.09 0.16 rg BT /F1 8.5 Tf {:.1} {:.1} Td ({}) Tj ET",
            ml + 8.0,
            cur_y - 8.0,
            pdf_escape(&cal_line)
        );
        let (cr, cg, cb) = if cal.carryover_passed {
            (0.02, 0.48, 0.33)
        } else {
            (0.78, 0.12, 0.12)
        };
        let _ = writeln!(
            &mut content,
            "{cr:.2} {cg:.2} {cb:.2} rg BT /F1 8.2 Tf {:.1} {:.1} Td ({}) Tj ET",
            ml + 8.0,
            cur_y - 20.5,
            pdf_escape(&co_str)
        );
        cur_y -= 42.0;
    }

    // Injection results table header
    cur_y -= 6.0;
    let _ = writeln!(
        &mut content,
        "0.12 0.31 0.47 rg {ml:.1} {:.1} {cw:.1} 18 re f",
        cur_y - 14.0
    );
    let cols = [
        (ml + 6.0, "Sample"),
        (ml + 128.0, "Role"),
        (ml + 196.0, "Compound"),
        (ml + 286.0, "RT"),
        (ml + 332.0, "Area"),
        (ml + 398.0, "Dil"),
        (ml + 432.0, "Calc Conc"),
        (ml + 504.0, "Nominal"),
        (ml + 566.0, "Acc %"),
        (ml + 620.0, "Carry%"),
        (ml + 668.0, "Status"),
    ];
    let _ = writeln!(&mut content, "1 1 1 rg");
    for &(cx, label) in &cols {
        let _ = writeln!(
            &mut content,
            "BT /F1 8.0 Tf {cx:.1} {:.1} Td ({label}) Tj ET",
            cur_y - 10.0
        );
    }
    cur_y -= 24.0;

    let mut row_idx = 0usize;
    for rr in &report.rows {
        if !rr.enabled {
            continue;
        }
        for m in &rr.measurements {
            if cur_y < 120.0 {
                break;
            }
            if row_idx % 2 == 1 {
                let _ = writeln!(
                    &mut content,
                    "0.96 0.97 0.99 rg {ml:.1} {:.1} {cw:.1} 15 re f",
                    cur_y - 4.0
                );
            }
            let fmt_f = |o: Option<f64>, p: usize| -> String {
                o.map(|v| format!("{v:.p$}")).unwrap_or_else(|| "-".into())
            };
            let vals = [
                truncate_chars(&rr.sample_name, 20),
                rr.role.as_str().to_string(),
                truncate_chars(&m.compound_name, 14),
                fmt_f(m.observed_rt_min, 2),
                fmt_f(m.area, 4),
                format!("{:.1}x", rr.dilution_factor),
                fmt_f(m.dilution_corrected_conc, 2),
                fmt_f(m.nominal_conc, 2),
                fmt_f(m.accuracy_pct, 1),
                fmt_f(m.carryover_pct_of_lloq, 1),
            ];
            let _ = writeln!(&mut content, "0.09 0.13 0.20 rg");
            for (k, val) in vals.iter().enumerate() {
                let _ = writeln!(
                    &mut content,
                    "BT /F1 7.8 Tf {:.1} {cur_y:.1} Td ({}) Tj ET",
                    cols[k].0,
                    pdf_escape(val)
                );
            }
            let (sr, sg, sb, stxt) = if m.passed {
                (0.02, 0.55, 0.36, "PASS")
            } else {
                (0.82, 0.12, 0.12, "FAIL")
            };
            let _ = writeln!(
                &mut content,
                "{sr:.2} {sg:.2} {sb:.2} rg BT /F1 7.8 Tf {:.1} {cur_y:.1} Td ({stxt}) Tj ET",
                cols[10].0
            );
            cur_y -= 15.0;
            row_idx += 1;
        }
    }

    // Group precision summary box at bottom
    if !report.group_summaries.is_empty() && cur_y > 60.0 {
        cur_y -= 8.0;
        let _ = writeln!(
            &mut content,
            "0.12 0.16 0.23 rg BT /F1 9.0 Tf {ml:.1} {cur_y:.1} Td (Group Replicate Precision Summary) Tj ET"
        );
        cur_y -= 13.0;
        for gs in report.group_summaries.iter().take(6) {
            if cur_y < 24.0 {
                break;
            }
            let line = format!(
                "{} [{}] | N={} | Mean={} | SD={} | %RSD={} | Pass={}/{}",
                gs.group_label,
                gs.compound_name,
                gs.n,
                gs.mean_conc.map(|v| format!("{v:.2}")).unwrap_or_else(|| "-".into()),
                gs.sd_conc.map(|v| format!("{v:.3}")).unwrap_or_else(|| "-".into()),
                gs.rsd_pct.map(|v| format!("{v:.2}%")).unwrap_or_else(|| "-".into()),
                gs.passed_count,
                gs.n
            );
            let _ = writeln!(
                &mut content,
                "0.22 0.27 0.35 rg BT /F1 7.8 Tf {ml:.1} {cur_y:.1} Td ({}) Tj ET",
                pdf_escape(&line)
            );
            cur_y -= 12.0;
        }
    }

    // Assemble PDF 1.4 objects
    let mut pdf = Vec::with_capacity(content.len() + 1024);
    pdf.extend_from_slice(b"%PDF-1.4\n%\xE2\xE3\xCF\xD3\n");
    let mut offsets: Vec<usize> = Vec::new();
    let push_obj = |pdf: &mut Vec<u8>, offsets: &mut Vec<usize>, num: usize, body: &str| {
        offsets.push(pdf.len());
        let header = format!("{num} 0 obj\n{body}\nendobj\n");
        pdf.extend_from_slice(header.as_bytes());
    };
    push_obj(&mut pdf, &mut offsets, 1, "<< /Type /Catalog /Pages 2 0 R >>");
    push_obj(&mut pdf, &mut offsets, 2, "<< /Type /Pages /Kids [3 0 R] /Count 1 >>");
    push_obj(
        &mut pdf,
        &mut offsets,
        3,
        &format!(
            "<< /Type /Page /Parent 2 0 R /MediaBox [0 0 {w:.0} {h:.0}] /Resources << /Font << /F1 4 0 R >> >> /Contents 5 0 R >>"
        ),
    );
    push_obj(
        &mut pdf,
        &mut offsets,
        4,
        "<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica >>",
    );
    push_obj(
        &mut pdf,
        &mut offsets,
        5,
        &format!(
            "<< /Length {} >>\nstream\n{}endstream",
            content.len(),
            content
        ),
    );
    let xref_offset = pdf.len();
    let mut xref = format!("xref\n0 {}\n0000000000 65535 f \n", offsets.len() + 1);
    for off in &offsets {
        let _ = writeln!(&mut xref, "{off:010} 00000 n ");
    }
    let _ = write!(
        &mut xref,
        "trailer\n<< /Size {} /Root 1 0 R >>\nstartxref\n{xref_offset}\n%%EOF\n",
        offsets.len() + 1
    );
    pdf.extend_from_slice(xref.as_bytes());
    Ok(pdf)
}

fn truncate_chars(s: &str, max_chars: usize) -> String {
    let mut out = String::new();
    for (i, ch) in s.chars().enumerate() {
        if i >= max_chars {
            break;
        }
        out.push(ch);
    }
    out
}

/// Min-max bucket decimation returning ordered `(x, y)` indices preserving every narrow peak.
fn decimate_min_max_indices(y: &[f64], max_pts: usize) -> Vec<usize> {
    let n = y.len();
    if n == 0 {
        return Vec::new();
    }
    let cap = max_pts.max(4);
    if n <= cap {
        return (0..n).collect();
    }
    let buckets = (cap / 2).max(2);
    let mut idxs = Vec::with_capacity(cap + 2);
    idxs.push(0);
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
            idxs.push(min_i);
        } else if min_i < max_i {
            idxs.push(min_i);
            idxs.push(max_i);
        } else {
            idxs.push(max_i);
            idxs.push(min_i);
        }
    }
    idxs.push(n - 1);
    idxs
}

/// Pure-Rust minimal Vector PDF 1.4 generator with exact xref table, numeric X/Y ticks,
/// rotated Y-axis label, min-max peak-preserving decimation, and vector paths.
fn build_vector_pdf_14(
    title: &str,
    subtitle: &str,
    traces: &[PdfTraceRef<'_>],
    x_label: &str,
    y_label: &str,
    butterfly_mirror: bool,
) -> Vec<u8> {
    // Landscape US Letter-ish vector canvas: 792 x 504 pt
    let w = 792.0_f64;
    let h = 504.0_f64;
    let ml = 76.0_f64;
    let mr = 36.0_f64;
    let mb = 64.0_f64;
    let mt = 76.0_f64;
    let pw = w - ml - mr;
    let ph = h - mt - mb;

    let mut x_min = f64::INFINITY;
    let mut x_max = f64::NEG_INFINITY;
    let mut y_max_up = 0.01_f64;
    let mut y_max_down = 0.01_f64;
    for &(tx, ty, _, inverted) in traces {
        for &xv in tx {
            x_min = x_min.min(xv);
            x_max = x_max.max(xv);
        }
        for &yv in ty {
            if inverted {
                y_max_down = y_max_down.max(yv);
            } else {
                y_max_up = y_max_up.max(yv);
            }
        }
    }
    if !x_min.is_finite() || !x_max.is_finite() {
        x_min = 0.0;
        x_max = 1.0;
    }
    let x_span = (x_max - x_min).max(1e-6);
    let y_top = y_max_up * 1.12;
    let mid_y = mb + ph * 0.5;
    let half_h = ph * 0.45;

    let mut content = String::with_capacity(6144);
    // White page background
    let _ = writeln!(&mut content, "1 1 1 rg 0 0 {w:.1} {h:.1} re f");
    // Plot frame
    let _ = writeln!(
        &mut content,
        "0.12 0.16 0.23 RG 1.0 w {ml:.2} {mb:.2} {pw:.2} {ph:.2} re S"
    );

    // X-axis numeric ticks & labels
    let _ = writeln!(&mut content, "0.12 0.16 0.23 RG 0.8 w");
    for i in 0..=6 {
        let frac = i as f64 / 6.0;
        let xv = x_min + frac * x_span;
        let px = ml + frac * pw;
        let _ = writeln!(
            &mut content,
            "{px:.2} {mb:.2} m {px:.2} {:.2} l S",
            mb - 4.5
        );
        let _ = writeln!(
            &mut content,
            "0.12 0.16 0.23 rg BT /F1 8.5 Tf {:.2} {:.2} Td ({:.1}) Tj ET",
            px - 10.0,
            mb - 15.0,
            xv
        );
    }

    // Y-axis numeric ticks & labels (and butterfly mirror centerline if active)
    if butterfly_mirror {
        let _ = writeln!(
            &mut content,
            "0.25 0.30 0.38 RG 0.9 w {ml:.2} {mid_y:.2} m {:.2} {mid_y:.2} l S",
            ml + pw
        );
        for &(label, py) in &[
            ("+1.0", mid_y + half_h),
            ("0.0", mid_y),
            ("-1.0", mid_y - half_h),
        ] {
            let _ = writeln!(
                &mut content,
                "0.12 0.16 0.23 RG 0.8 w {:.2} {py:.2} m {ml:.2} {py:.2} l S",
                ml - 4.5
            );
            let _ = writeln!(
                &mut content,
                "0.12 0.16 0.23 rg BT /F1 8.5 Tf {:.2} {:.2} Td ({label}) Tj ET",
                ml - 32.0,
                py - 3.0
            );
        }
    } else {
        for i in 0..=5 {
            let frac = i as f64 / 5.0;
            let yv = frac * y_top;
            let py = mb + frac * ph;
            let _ = writeln!(
                &mut content,
                "0.86 0.89 0.93 RG 0.5 w {ml:.2} {py:.2} m {:.2} {py:.2} l S",
                ml + pw
            );
            let _ = writeln!(
                &mut content,
                "0.12 0.16 0.23 RG 0.8 w {:.2} {py:.2} m {ml:.2} {py:.2} l S",
                ml - 4.5
            );
            let _ = writeln!(
                &mut content,
                "0.12 0.16 0.23 rg BT /F1 8.5 Tf {:.2} {:.2} Td ({yv:.2}) Tj ET",
                ml - 36.0,
                py - 3.0
            );
        }
    }

    // Draw vector polyline traces using min-max peak-preserving decimation
    for &(tx, ty, (r, g, b), inverted) in traces {
        let n = tx.len().min(ty.len());
        if n < 2 {
            continue;
        }
        let idxs = decimate_min_max_indices(&ty[..n], 800);
        let map_y = |yv: f64| -> f64 {
            if butterfly_mirror {
                if inverted {
                    mid_y - (yv.max(0.0) / y_max_down) * half_h
                } else {
                    mid_y + (yv.max(0.0) / y_max_up) * half_h
                }
            } else {
                mb + (yv.max(0.0) / y_top) * ph
            }
        };
        let _ = writeln!(&mut content, "{r:.3} {g:.3} {b:.3} RG 1.4 w");
        for (pos, &i) in idxs.iter().enumerate() {
            let px = ml + ((tx[i] - x_min) / x_span) * pw;
            let py = map_y(ty[i]);
            if pos == 0 {
                let _ = writeln!(&mut content, "{px:.2} {py:.2} m");
            } else {
                let _ = writeln!(&mut content, "{px:.2} {py:.2} l");
            }
        }
        let _ = writeln!(&mut content, "S");
    }

    // Text annotations
    let _ = writeln!(&mut content, "0.06 0.09 0.16 rg");
    let _ = writeln!(
        &mut content,
        "BT /F1 13 Tf {ml:.2} {:.2} Td ({}) Tj ET",
        h - 32.0,
        pdf_escape(title)
    );
    let _ = writeln!(
        &mut content,
        "BT /F1 9 Tf {ml:.2} {:.2} Td ({}) Tj ET",
        h - 48.0,
        pdf_escape(subtitle)
    );
    let _ = writeln!(
        &mut content,
        "BT /F1 8 Tf {ml:.2} {:.2} Td ({}) Tj ET",
        h - 62.0,
        pdf_escape(POSTURE_NOTICE)
    );
    let _ = writeln!(
        &mut content,
        "BT /F1 10 Tf {:.2} 22.00 Td ({}) Tj ET",
        ml + pw * 0.42,
        pdf_escape(x_label)
    );
    // Rotated 90-deg counter-clockwise Y-axis label using PDF text matrix (0 1 -1 0 x y Tm)
    let _ = writeln!(
        &mut content,
        "BT /F1 10 Tf 0 1 -1 0 22.00 {:.2} Tm ({}) Tj ET",
        mb + ph * 0.32,
        pdf_escape(y_label)
    );

    // Assemble PDF 1.4 objects with exact byte offsets
    let mut pdf = Vec::with_capacity(content.len() + 1024);
    pdf.extend_from_slice(b"%PDF-1.4\n%\xE2\xE3\xCF\xD3\n");

    let mut offsets: Vec<usize> = Vec::new();
    let push_obj = |pdf: &mut Vec<u8>, offsets: &mut Vec<usize>, num: usize, body: &str| {
        offsets.push(pdf.len());
        let header = format!("{num} 0 obj\n{body}\nendobj\n");
        pdf.extend_from_slice(header.as_bytes());
    };

    push_obj(&mut pdf, &mut offsets, 1, "<< /Type /Catalog /Pages 2 0 R >>");
    push_obj(
        &mut pdf,
        &mut offsets,
        2,
        "<< /Type /Pages /Kids [3 0 R] /Count 1 >>",
    );
    push_obj(
        &mut pdf,
        &mut offsets,
        3,
        &format!(
            "<< /Type /Page /Parent 2 0 R /MediaBox [0 0 {w:.0} {h:.0}] /Resources << /Font << /F1 4 0 R >> >> /Contents 5 0 R >>"
        ),
    );
    push_obj(
        &mut pdf,
        &mut offsets,
        4,
        "<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica >>",
    );
    push_obj(
        &mut pdf,
        &mut offsets,
        5,
        &format!(
            "<< /Length {} >>\nstream\n{}endstream",
            content.len(),
            content
        ),
    );

    let xref_offset = pdf.len();
    let mut xref = format!("xref\n0 {}\n0000000000 65535 f \n", offsets.len() + 1);
    for off in &offsets {
        let _ = writeln!(&mut xref, "{off:010} 00000 n ");
    }
    let _ = write!(
        &mut xref,
        "trailer\n<< /Size {} /Root 1 0 R >>\nstartxref\n{xref_offset}\n%%EOF\n",
        offsets.len() + 1
    );
    pdf.extend_from_slice(xref.as_bytes());
    pdf
}

/// Escape PDF literal string bytes and ASCII-transliterate common scientific Unicode glyphs
/// so Type1 Helvetica renders cleanly without blank spaces or broken encoding.
fn pdf_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for c in s.chars() {
        match c {
            '\\' => out.push_str("\\\\"),
            '(' => out.push_str("\\("),
            ')' => out.push_str("\\)"),
            'µ' | 'μ' => out.push('u'),
            'ε' | 'ϵ' => out.push_str("eps"),
            '±' => out.push_str("+/-"),
            '—' | '–' | '−' => out.push('-'),
            '°' => out.push_str(" deg"),
            '≤' => out.push_str("<="),
            '≥' => out.push_str(">="),
            '×' => out.push('x'),
            'α' => out.push_str("alpha"),
            'β' => out.push_str("beta"),
            'σ' => out.push_str("sigma"),
            'τ' => out.push_str("tau"),
            c if c.is_ascii() && !c.is_ascii_control() => out.push(c),
            _ => out.push(' '),
        }
    }
    out
}
