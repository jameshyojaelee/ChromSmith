use std::fmt::Write as _;

use chrom_dsp::{
    ChiralEeResult, PoolYieldResult, SecStressOverlayResult, channel_volumes_ml,
};
use chrom_model::{ChromRun, POSTURE_NOTICE};

use crate::error::ChromRenderError;

type RgbColor = (f64, f64, f64);
type OwnedPdfTrace<'a> = (&'a [f64], Vec<f64>, RgbColor);
type PdfTraceRef<'a> = (&'a [f64], &'a [f64], RgbColor);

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
        &[(&x, &y, (0.12, 0.31, 0.47))],
        "Elution Volume (mL)",
        "UV 280 Absorbance (AU)",
    ))
}

/// Render a deterministic Vector PDF 1.4 for a Chiral Butterfly comparison.
pub fn render_chiral_butterfly_pdf(
    racemate: Option<&ChromRun>,
    sample: &ChromRun,
    chiral: &ChiralEeResult,
) -> Result<Vec<u8>, ChromRenderError> {
    let sch = sample
        .primary_signal_channel()
        .ok_or_else(|| ChromRenderError::MissingData("missing chiral sample channel".into()))?;
    let sy = sch.y_in_au();
    let mut series: Vec<OwnedPdfTrace<'_>> = Vec::new();
    series.push((&sch.x, sy, (0.12, 0.31, 0.47)));
    if let Some(rac) = racemate
        && let Some(rch) = rac.primary_signal_channel()
    {
        series.push((&rch.x, rch.y_in_au(), (0.40, 0.45, 0.55)));
    }
    let refs: Vec<PdfTraceRef<'_>> = series
        .iter()
        .map(|(x, y, c)| (*x, y.as_slice(), *c))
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
        &format!("{} - Chiral HPLC Analysis", sample.title),
        &subtitle,
        &refs,
        "Retention Time (min)",
        "UV Absorbance (AU)",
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
        .map(|(x, y, c)| (*x, y.as_slice(), *c))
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
    ))
}

/// Pure-Rust minimal Vector PDF 1.4 generator with exact xref table and vector paths.
fn build_vector_pdf_14(
    title: &str,
    subtitle: &str,
    traces: &[PdfTraceRef<'_>],
    x_label: &str,
    y_label: &str,
) -> Vec<u8> {
    // Landscape US Letter-ish vector canvas: 792 x 504 pt
    let w = 792.0_f64;
    let h = 504.0_f64;
    let ml = 68.0_f64;
    let mr = 36.0_f64;
    let mb = 64.0_f64;
    let mt = 76.0_f64;
    let pw = w - ml - mr;
    let ph = h - mt - mb;

    let mut x_min = f64::INFINITY;
    let mut x_max = f64::NEG_INFINITY;
    let mut y_max = 0.01_f64;
    for &(tx, ty, _) in traces {
        for &xv in tx {
            x_min = x_min.min(xv);
            x_max = x_max.max(xv);
        }
        for &yv in ty {
            y_max = y_max.max(yv);
        }
    }
    if !x_min.is_finite() || !x_max.is_finite() {
        x_min = 0.0;
        x_max = 1.0;
    }
    let x_span = (x_max - x_min).max(1e-6);
    let y_top = y_max * 1.12;

    let mut content = String::with_capacity(4096);
    // White page background
    let _ = writeln!(&mut content, "1 1 1 rg 0 0 {w:.1} {h:.1} re f");
    // Plot frame
    let _ = writeln!(
        &mut content,
        "0.12 0.16 0.23 RG 1.0 w {ml:.2} {mb:.2} {pw:.2} {ph:.2} re S"
    );

    // Draw vector polyline traces
    for &(tx, ty, (r, g, b)) in traces {
        let n = tx.len().min(ty.len());
        if n < 2 {
            continue;
        }
        let stride = (n / 600).max(1);
        let _ = writeln!(&mut content, "{r:.3} {g:.3} {b:.3} RG 1.4 w");
        let px0 = ml + ((tx[0] - x_min) / x_span) * pw;
        let py0 = mb + (ty[0].max(0.0) / y_top) * ph;
        let _ = writeln!(&mut content, "{px0:.2} {py0:.2} m");
        let mut i = stride;
        while i < n {
            let px = ml + ((tx[i] - x_min) / x_span) * pw;
            let py = mb + (ty[i].max(0.0) / y_top) * ph;
            let _ = writeln!(&mut content, "{px:.2} {py:.2} l");
            i += stride;
        }
        let px_last = ml + ((tx[n - 1] - x_min) / x_span) * pw;
        let py_last = mb + (ty[n - 1].max(0.0) / y_top) * ph;
        let _ = writeln!(&mut content, "{px_last:.2} {py_last:.2} l S");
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
        "BT /F1 10 Tf {:.2} 28.00 Td ({}) Tj ET",
        ml + pw * 0.42,
        pdf_escape(x_label)
    );
    let _ = writeln!(
        &mut content,
        "BT /F1 9 Tf 16.00 {:.2} Td ({}) Tj ET",
        mb + ph * 0.5,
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

fn pdf_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for c in s.chars() {
        match c {
            '\\' => out.push_str("\\\\"),
            '(' => out.push_str("\\("),
            ')' => out.push_str("\\)"),
            c if c.is_ascii() && !c.is_ascii_control() => out.push(c),
            _ => out.push(' '),
        }
    }
    out
}
