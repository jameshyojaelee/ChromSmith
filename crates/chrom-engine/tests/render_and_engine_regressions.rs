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
    use std::time::Instant;

    let malicious = [
        // Classic event / element / style / DTD bypasses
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
        // Adversarial Finding 1: ALL 7 XSS/exfil bypasses + infinite-loop DoS
        // 1. Stray `=` infinite-loop DoS
        r#"<svg =a></svg>"#,
        r#"<svg a="1" =b></svg>"#,
        // 2. Quote-desync XSS (`<` inside tag body / unquoted value with quote)
        r#"<svg a=x" ><script>alert(1)</script><g b="></svg>"#,
        r#"<svg id=unquoted></svg>"#,
        // 3. Abrupt HTML5 comments (`<!--><script>`, `<!---><script>`)
        r#"<svg><!--><script>alert(1)</script>--></svg>"#,
        r#"<svg><!---><script>alert(1)</script>--></svg>"#,
        r#"<svg><!-- normal comment --></svg>"#,
        // 4. Processing instruction breakout after byte 0 or with `>` inside
        r#"<svg><?xml ><script>alert(1)</script>?></svg>"#,
        r#"<?xml version="1.0" ><script>alert(1)</script>?><svg></svg>"#,
        // 5. CSS/style obfuscation (`\`, `/*`, `behavior`, `binding`, any `style`)
        r#"<svg><rect style="fill:red"/></svg>"#,
        r#"<svg><rect style="fill:\75rl(https://evil.test/x)"/></svg>"#,
        // 6. External `url(...)` exfiltration on `fill`/`stroke`/`clip-path`/`mask`/`filter`
        r#"<svg><rect fill="url('https://evil.test/exfil.svg#g')"/></svg>"#,
        r#"<svg><rect clip-path="url(https://evil.test/exfil.svg#c)"/></svg>"#,
        r#"<svg><rect stroke="url(&#x27;https://evil.test/x.svg#s&#x27;)"/></svg>"#,
        r#"<svg><rect filter="url(//evil.test/f.svg#x)"/></svg>"#,
        // 7. Unknown HTML5 named entities (`&colon;`, `&NewLine;`) & forbidden `href`
        r#"<svg><text fill="javascript&colon;alert(1)">x</text></svg>"#,
        r#"<svg><text id="a&NewLine;b">x</text></svg>"#,
        r##"<svg><g xlink:href="#local"></g></svg>"##,
        r#"<svg xmlns="http://evil.test/ns"></svg>"#,
        // Phase 5 Adversarial Re-Review Findings:
        // 8. Multi-byte UTF-8 char-boundary panic DoS in `validate_local_url_value`
        "<svg><rect fill=\"\u{20ac}\u{20ac}url(#a)\"/></svg>",
        "<svg><rect clip-path=\"\u{20ac}\u{20ac}url(#a)\"/></svg>",
        r#"<svg><rect fill="ab&#x20ac;url(#a)"/></svg>"#,
        // 9. CSS backslash-escaped external `url(...)` on `fill` and `stroke`
        r#"<svg><rect fill="\75\72\6c('exfil.svg#g')"/></svg>"#,
        r#"<svg><rect fill="\75\72\6c('\68\74\74\70\73\3a\2f\2f example.test/exfil.svg#g')"/></svg>"#,
        r#"<svg><rect stroke="u\72l('\68\74\74\70\73\3a\2f\2f example.test/exfil.svg#g')"/></svg>"#,
        r#"<svg><rect fill="&#x5c;75&#x5c;72&#x5c;6c('exfil.svg#g')"/></svg>"#,
        // 10. Ill-formed spaced self-closing tag
        r#"<svg><rect id="a" / ></svg>"#,
    ];
    for payload in malicious {
        let t0 = Instant::now();
        let res = assert_svg_firewall_clean(payload);
        let elapsed_ms = t0.elapsed().as_millis();
        assert!(
            res.is_err(),
            "firewall FAILED to block malicious payload: {payload}"
        );
        assert!(
            elapsed_ms < 50,
            "firewall took {elapsed_ms} ms (>= 50 ms DoS threshold) on payload: {payload}"
        );
    }

    // Benign text containing `onset=5.2`, valid byte-0 XML decl, and local `url(#clip_1)` MUST pass!
    let benign = r#"<?xml version="1.0" encoding="UTF-8"?><svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 100 50"><defs><clipPath id="clip_1"><rect x="0" y="0" width="100" height="50"/></clipPath></defs><g clip-path="url(#clip_1)"><text x="10" y="20">Peak onset=5.2 min</text></g></svg>"#;
    assert!(
        assert_svg_firewall_clean(benign).is_ok(),
        "firewall false-positived on benign SVG with local clip-path and onset=5.2 text"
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

    // Interactive delay_ml override (different from run.delay_config.uv_to_fraction_ml) must be
    // honored when computing per-fraction ug/lane in export_pixelogy_gel_manifest!
    let interactive_delay = purif.run.delay_config.uv_to_fraction_ml + 1.0;
    let pool_shifted = compute_pool_yield(
        &purif.run,
        &purif.recommended_pool_fractions,
        interactive_delay,
        None,
    )
    .unwrap();
    let gel_shifted =
        export_pixelogy_gel_manifest(&purif.run, &pool_shifted, Some(45.0), 10.0).unwrap();
    let frac_ugs_shifted: Vec<f64> = gel_shifted
        .payload
        .lanes
        .iter()
        .filter(|l| l.role == "pooled_fraction")
        .filter_map(|l| l.estimated_ug_per_lane)
        .collect();
    assert!(
        frac_ugs
            .iter()
            .zip(frac_ugs_shifted.iter())
            .any(|(a, b)| (a - b).abs() > 0.1),
        "export_pixelogy_gel_manifest ignored interactive delay_ml: orig={frac_ugs:?}, shifted={frac_ugs_shifted:?}"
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

#[test]
fn session_undo_redo_metadata_and_column_validation() {
    use chrom_engine::ChromSession;
    use chrom_model::{ColumnMetadata, Modality};

    let session = ChromSession::new();
    let purif = demo_his_sec_protein_purification();
    let run_id = session.add_run(purif.run).unwrap();
    assert!(!session.can_undo().unwrap());
    assert!(!session.can_redo().unwrap());

    session.set_delay_volume(0.85).unwrap();
    assert!(session.can_undo().unwrap());
    assert!((session.snapshot().unwrap().delay_volume_ml - 0.85).abs() < 1e-12);
    assert!(session.undo().unwrap());
    assert!(!session.can_undo().unwrap());
    assert!(session.can_redo().unwrap());
    assert!(session.redo().unwrap());
    assert!((session.snapshot().unwrap().delay_volume_ml - 0.85).abs() < 1e-12);

    // Run metadata tagging works for imported runs
    session
        .set_run_metadata(
            Some(&run_id),
            Some(Modality::BiologicsSec),
            Some(true),
            Some(false),
            Some(Some("T0".to_string())),
        )
        .unwrap();
    let updated = session.get_run(&run_id).unwrap();
    assert_eq!(updated.modality, Modality::BiologicsSec);
    assert!(updated.sample.is_blank);
    assert!(!updated.sample.is_racemate);
    assert_eq!(updated.sample.timepoint_label.as_deref(), Some("T0"));

    // Reject zero/negative/NaN column metadata
    let bad_col = ColumnMetadata {
        column_volume_ml: Some(-5.0),
        ..ColumnMetadata::default()
    };
    assert!(session.set_column_metadata(Some(&run_id), bad_col).is_err());

    let bad_nan = ColumnMetadata {
        flow_cell_pathlength_mm: Some(f64::NAN),
        ..ColumnMetadata::default()
    };
    assert!(session.set_column_metadata(Some(&run_id), bad_nan).is_err());
}
