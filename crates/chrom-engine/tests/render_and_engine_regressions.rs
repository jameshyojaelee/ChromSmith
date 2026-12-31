#![forbid(unsafe_code)]

use chrom_dsp::{
    MethodConvention, analyze_chiral_ee, analyze_sec_stress_overlay, compute_a260_a280_ratio,
    compute_pool_yield,
};
use chrom_engine::{
    MinMaxPyramid, demo_chiral_rider_butterfly, demo_his_sec_protein_purification,
    demo_igg_sec_6run_stress, export_pixelogy_gel_manifest, export_sigcurve_kinetics,
};
use chrom_render::{
    assert_svg_firewall_clean, render_chiral_butterfly, render_chiral_butterfly_pdf,
    render_purification_figure_1a, render_purification_pdf, render_sec_stress_overlay,
};

#[test]
fn svg_outputs_have_zero_double_hash_hex_colors() {
    let purif = demo_his_sec_protein_purification();
    let pool = compute_pool_yield(
        &purif.run,
        &purif.recommended_pool_fractions,
        purif.run.delay_config.uv_to_fraction_ml,
        None,
    )
    .unwrap();
    let a260 = compute_a260_a280_ratio(
        &purif.run,
        pool.uv_window_start_ml,
        pool.uv_window_end_ml,
        0.0,
    )
    .unwrap();
    let s1 = render_purification_figure_1a(&purif.run, Some(&pool), Some(&a260), None, 0.5).unwrap();
    assert!(!s1.contains("##"), "purification SVG contains invalid ## hex");

    let chiral = demo_chiral_rider_butterfly();
    let cres = analyze_chiral_ee(
        &chiral.sample,
        Some(&chiral.racemate),
        MethodConvention::Usp621Harmonized,
        true,
    )
    .unwrap();
    let s2 = render_chiral_butterfly(Some(&chiral.racemate), &chiral.sample, &cres).unwrap();
    assert!(!s2.contains("##"), "chiral SVG contains invalid ## hex");

    let sec = demo_igg_sec_6run_stress();
    let sres = analyze_sec_stress_overlay(&sec.runs, Some(&sec.formulation_blank), &sec.config)
        .unwrap();
    let s3 = render_sec_stress_overlay(&sec.runs, &sres, false).unwrap();
    assert!(!s3.contains("##"), "SEC overlay SVG contains invalid ## hex");
}

#[test]
fn svg_firewall_blocks_bypass_payloads_and_allows_benign_text() {
    let malicious = [
        r#"<svg/onload=alert(1)></svg>"#,
        "<svg><rect\ronclick=\"alert(1)\"/></svg>",
        r#"<svg><style>body{background:url(http://evil.test/x)}</style></svg>"#,
        r#"<svg><foreignObject><div>hi</div></foreignObject></svg>"#,
        r##"<svg><use href="#x"/></svg>"##,
        r#"<svg><animate onbegin="alert(1)"/></svg>"#,
        r#"<svg><svg:script>alert(1)</svg:script></svg>"#,
        r#"<svg><text href="&#x6a;avascript:alert(1)">click</text></svg>"#,
        r#"<svg><rect style="fill:url(http://evil.test/p)"/></svg>"#,
        r#"<svg><rect style="width:expression(alert(1))"/></svg>"#,
        r#"<!DOCTYPE svg><svg></svg>"#,
    ];
    for payload in malicious {
        assert!(
            assert_svg_firewall_clean(payload).is_err(),
            "firewall FAILED to block malicious payload: {payload}"
        );
    }

    // Benign text containing `onset=5.2` must NOT false-positive!
    let benign = r#"<svg xmlns="http://www.w3.org/2000/svg"><text x="10" y="20">Peak onset=5.2 min</text></svg>"#;
    assert!(
        assert_svg_firewall_clean(benign).is_ok(),
        "firewall false-positived on benign <text>"
    );
}

#[test]
fn pdf_renders_ticks_rotated_y_label_and_chiral_mirror() {
    let purif = demo_his_sec_protein_purification();
    let pdf = render_purification_pdf(&purif.run, None).unwrap();
    let pdf_str = String::from_utf8_lossy(&pdf);
    assert!(pdf_str.starts_with("%PDF-1.4"));
    assert!(pdf_str.contains("0 1 -1 0"), "missing rotated Y-axis label Tm");

    let chiral = demo_chiral_rider_butterfly();
    let cres = analyze_chiral_ee(
        &chiral.sample,
        Some(&chiral.racemate),
        MethodConvention::Usp621Harmonized,
        true,
    )
    .unwrap();
    let cpdf = render_chiral_butterfly_pdf(Some(&chiral.racemate), &chiral.sample, &cres).unwrap();
    let cpdf_str = String::from_utf8_lossy(&cpdf);
    assert!(cpdf_str.contains("(-1.0)"), "butterfly PDF must mirror sample downward");
}

#[test]
fn pyramid_out_of_range_and_handoff_honesty() {
    let pyr = MinMaxPyramid::build(vec![0.0, 1.0, 2.0, 3.0], vec![1.0, 2.0, 3.0, 4.0]);
    assert!(pyr.query_viewport(5.0, 10.0, 100).is_empty());
    assert!(pyr.query_viewport(-10.0, -1.0, 100).is_empty());

    // Pixelogy gel manifest should compute per-fraction concentrations (not identical across peak vs flank)
    let purif = demo_his_sec_protein_purification();
    let pool = compute_pool_yield(
        &purif.run,
        &purif.recommended_pool_fractions,
        purif.run.delay_config.uv_to_fraction_ml,
        None,
    )
    .unwrap();
    let gel = export_pixelogy_gel_manifest(&purif.run, &pool, Some(45.0), 10.0).unwrap();
    let frac_ugs: Vec<f64> = gel
        .payload
        .lanes
        .iter()
        .filter(|l| l.role == "pooled_fraction")
        .filter_map(|l| l.estimated_ug_per_lane)
        .collect();
    assert!(frac_ugs.len() >= 2);
    let min_u = frac_ugs.iter().copied().fold(f64::INFINITY, f64::min);
    let max_u = frac_ugs.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    assert!(
        (max_u - min_u).abs() > 1e-3,
        "per-fraction gel concentrations should vary across peak fractions: {frac_ugs:?}"
    );

    // SigCurve export must NOT fabricate distinct bio-rep-1..N when biological_replicate_id is None
    let mut sec = demo_igg_sec_6run_stress();
    for r in &mut sec.runs {
        r.sample.biological_replicate_id = None;
    }
    let sres = analyze_sec_stress_overlay(&sec.runs, Some(&sec.formulation_blank), &sec.config)
        .unwrap();
    let table = export_sigcurve_kinetics(&sres, &sec.runs).unwrap();
    for row in &table.payload.rows {
        assert_eq!(row.biological_replicate_id, "unassigned");
    }
}
