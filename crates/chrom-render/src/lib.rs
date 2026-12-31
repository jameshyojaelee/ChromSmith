#![forbid(unsafe_code)]

//! Deterministic pure-Rust SVG (`osi.panel.svg/1`) and Vector PDF 1.4 publication renderer
//! with strict SVG firewall sanitization.

pub mod error;
pub mod firewall;
pub mod pdf;
pub mod svg;

pub use error::ChromRenderError;
pub use firewall::{assert_svg_firewall_clean, sanitize_svg_firewall};
pub use pdf::{
    render_analytical_peaks_pdf, render_chiral_butterfly_pdf, render_purification_pdf,
    render_sec_overlay_pdf, render_sequence_batch_pdf,
};
pub use svg::{
    OsiPanelSvg, export_osi_panel_svg, render_analytical_peaks_svg, render_chiral_butterfly,
    render_purification_figure_1a, render_sec_stress_overlay,
};
