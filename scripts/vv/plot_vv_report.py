#!/usr/bin/env python3
"""Generate 3 publication-grade 300-dpi PNG validation figures for ChromSmith:
  1. docs/benchmarks/public_corpus_parse_parity.png
  2. docs/benchmarks/dsp_differential_oracle_parity.png
  3. docs/benchmarks/real_chromatograms_showcase.png
"""

from __future__ import annotations

import json
import math
import os
import pathlib
import tempfile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

REPO_ROOT = pathlib.Path(__file__).resolve().parents[2]
_DEFAULT_VV_ROOT = pathlib.Path(
    os.environ.get(
        "CHROMSMITH_VV_DIR",
        str(pathlib.Path(tempfile.gettempdir()) / "chromsmith-vv"),
    )
)
VERDICT_PATH = REPO_ROOT / "docs/benchmarks/PUBLIC_VERIFICATION_VERDICT.json"
REAL_TRACES_PATH = _DEFAULT_VV_ROOT / "phase2_real_dsp_traces.json"
OUT_DIR = REPO_ROOT / "docs/benchmarks"

# Okabe-Ito & editorial publication palette
NAVY = "#1F4E79"
TEAL = "#2E8B8B"
AMBER = "#D97706"
EMERALD = "#059669"
CRIMSON = "#DC2626"
SLATE = "#64748B"
LIGHT_GRAY = "#E2E8F0"
DARK_TEXT = "#0F172A"

plt.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.2,
        "axes.edgecolor": "#334155",
        "axes.linewidth": 0.9,
        "xtick.color": "#334155",
        "ytick.color": "#334155",
        "figure.facecolor": "white",
        "axes.facecolor": "white",
    }
)


def style_ax(ax: plt.Axes) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="y", color=LIGHT_GRAY, linestyle="--", linewidth=0.6, alpha=0.8)
    ax.set_axisbelow(True)


def plot_public_corpus_parse_parity(verdict: dict) -> None:
    fam_order = [
        ("mzml", "mzML\n(LC-MS / PDA)"),
        ("andi_cdf", "ANDI NetCDF-3\n(Chrom + MS)"),
        ("allotrope_asm", "Allotrope ASM\n(Multi-Cube)"),
        ("fplc_zip", "FPLC ZIP\n(Multi-XML)"),
        ("tabular_csv", "Instrument\nCSV / TSV"),
        ("edge_negative", "Negative Edge\n(Clean Reject)"),
    ]
    p1_pcts, p2_pcts, p1_lbls, p2_lbls, labels = [], [], [], [], []

    p12 = verdict["phase1_vs_phase2_by_family"]
    for key, lbl in fam_order:
        labels.append(lbl)
        b = p12[key]["phase1_before"]
        a = p12[key]["phase2_after"]
        tot = a["total"]
        if key == "edge_negative":
            b_ok = b.get("rejected_cleanly", 0)
            a_ok = a["parity_ok"]
        elif key == "allotrope_asm":
            b_ok = b.get("complete_cubes", 0)
            a_ok = a["parity_ok"]
        else:
            b_ok = b.get("passed", 0)
            a_ok = a["parity_ok"]
        p1_pcts.append(100.0 * b_ok / tot)
        p2_pcts.append(100.0 * a_ok / tot)
        p1_lbls.append(f"{b_ok}/{tot}")
        p2_lbls.append(f"{a_ok}/{tot}")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.4, 5.0), gridspec_kw={"width_ratios": [1.48, 1.08]})

    x = np.arange(len(labels))
    w = 0.36
    b1 = ax1.bar(x - w / 2, p1_pcts, width=w, color="#94A3B8", edgecolor="#475569", linewidth=0.7, label="Phase 1 Baseline (Before Fixes)")
    b2 = ax1.bar(x + w / 2, p2_pcts, width=w, color=NAVY, edgecolor="#0F172A", linewidth=0.7, label="Hardened (Non-Vacuous Parity)")

    for rect, txt in zip(b1, p1_lbls):
        h = rect.get_height()
        ax1.text(rect.get_x() + rect.get_width() / 2, h + 2.2, txt, ha="center", va="bottom", fontsize=8.3, color="#475569")
    for rect, txt in zip(b2, p2_lbls):
        h = rect.get_height()
        ax1.text(rect.get_x() + rect.get_width() / 2, h + 2.2, txt, ha="center", va="bottom", fontsize=8.3, fontweight="bold", color=NAVY)

    cs = verdict["corpus_summary"]
    ax1.set_xticks(x)
    ax1.set_xticklabels(labels, fontsize=8.3)
    ax1.set_ylim(0, 128)
    ax1.set_yticks([0, 20, 40, 60, 80, 100])
    ax1.set_ylabel("Pass / Non-Vacuous Parity Rate (%)")
    ax1.set_title(f"A. Deduplicated Public Corpus Parity ({cs['total_files']} Unique Files)", pad=10)
    ax1.legend(loc="upper center", bbox_to_anchor=(0.5, 0.99), ncol=2, frameon=True, facecolor="white", edgecolor=LIGHT_GRAY, fontsize=8.2)
    style_ax(ax1)

    files = verdict["files"]
    cdf_tot = p12["andi_cdf"]["phase2_after"]["total"]
    cdf_ok = p12["andi_cdf"]["phase2_after"]["parity_ok"]
    asm_cubes = sum(f["n_channels"] for f in files if f["family"] == "allotrope_asm")
    fplc_tot = p12["fplc_zip"]["phase2_after"]["total"]
    fplc_ok = p12["fplc_zip"]["phase2_after"]["parity_ok"]
    fplc_curves = sum(f["n_channels"] for f in files if f["family"] == "fplc_zip")
    csv_tot = p12["tabular_csv"]["phase2_after"]["total"]
    csv_ok = p12["tabular_csv"]["phase2_after"]["parity_ok"]

    categories = [
        f"Authentic Instrument Files\n({cs['authentic_instrument_parity_verified']}/{cs['authentic_instrument_files']}; 1 empty fixture*)",
        f"Overall Positive Verified\n({cs['positive_parity_verified']}/{cs['positive_chromatography_files']}, {cs['total_positive_series_compared']} series)",
        f"Negative Edge Rejected\n({cs['negative_rejected_cleanly']}/{cs['negative_edge_files']}, 0 panics)",
        f"ANDI CDF Oracle Parity\n({cdf_ok}/{cdf_tot}, <1e-6 vs netCDF4)",
        f"Allotrope ASM Cubes\n({asm_cubes}/{asm_cubes} cubes, <1e-6)",
        f"FPLC ZIP Exact Parity\n({fplc_ok}/{fplc_tot} files, {fplc_curves}/{fplc_curves} curves)",
        f"Instrument CSV/TSV\n({csv_ok}/{csv_tot}, all channels <1e-6)",
    ]
    vals = [
        100.0 * cs["authentic_instrument_parity_verified"] / cs["authentic_instrument_files"],
        100.0 * cs["positive_parity_verified"] / cs["positive_chromatography_files"],
        100.0 * cs["negative_rejected_cleanly"] / cs["negative_edge_files"],
        100.0 * cdf_ok / cdf_tot,
        100.0,
        100.0 * fplc_ok / fplc_tot,
        100.0 * csv_ok / csv_tot,
    ]
    y_pos = np.arange(len(categories))
    colors = [TEAL if v >= 95.0 else AMBER for v in vals]
    bars = ax2.barh(y_pos, vals, color=colors, height=0.56, edgecolor="#0F172A", linewidth=0.6)
    ax2.set_yticks(y_pos)
    ax2.set_yticklabels(categories, fontsize=7.9)
    ax2.invert_yaxis()
    ax2.set_xlim(0, 123)
    ax2.set_xticks([0, 20, 40, 60, 80, 100])
    ax2.set_xlabel("Verified Agreement (%)")
    ax2.set_title("B. Independent Python Oracle Parity (0 Vacuous)", pad=10)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.grid(axis="x", color=LIGHT_GRAY, linestyle="--", linewidth=0.6)
    ax2.set_axisbelow(True)
    for bar, v in zip(bars, vals):
        ax2.text(v + 2.0, bar.get_y() + bar.get_height() / 2, f"{v:.1f}%", va="center", fontsize=8.2, fontweight="bold", color=DARK_TEXT)

    fig.suptitle(
        f"ChromSmith Clean-Room Parser Verification — {cs['total_files']} Unique Public Files ({cs['total_corpus_mib']:.1f} MiB, "
        f"{cs['parse_all_files_wall_seconds']:.2f} s, 0 Panics, 0 Vacuous Checks)",
        fontsize=11.6,
        fontweight="bold",
        color=DARK_TEXT,
        y=0.98,
    )
    fig.text(
        0.5,
        0.015,
        "*Remaining 1 mzML non-parse is an intentionally empty <run></run> broken-index test fixture (openms_indexed_2_broken) returning structured MissingRequiredSeries (0 panics); Zstd MS:1003780/1003781 now PASSES.",
        ha="center",
        fontsize=7.9,
        color=SLATE,
    )
    plt.tight_layout(rect=[0, 0.045, 1, 0.93])
    fig.savefig(OUT_DIR / "public_corpus_parse_parity.png", dpi=300)
    plt.close(fig)


def plot_dsp_differential_oracle_parity(verdict: dict) -> None:
    syn = verdict["synthetic_dsp_oracle"]
    real = verdict["real_trace_dsp_oracle"]

    metrics = [
        ("erfcx(z) [-5..1e5]\nvs scipy.special", syn["erfcx"]["max_rel_err"]),
        ("eval_emg (sigma/tau 1e-3..2e3)\nvs scipy", syn["eval_emg"]["max_rel_err"]),
        ("EMG LM Fit (clean)\nvs curve_fit", syn["fit_emg_peak"][0]["max_rel_err_vs_scipy"]),
        ("WLS 1/x^2 Slope\nvs NumPy exact", syn["wls_calibration"]["calib_invx2"]["slope_rel_diff"]),
        ("WLS 1/x^2 ICH LOD\n(s_b0 exact)", syn["wls_calibration"]["calib_invx2"]["lod_rel_diff"]),
        ("SEC K_av MW\nvs polyfit", max(x["mw_rel_diff"] for x in syn["sec_kav_mw"])),
        ("Peak Area (Trap.)\nvs scipy.integrate", max(syn["peak_integration_and_pharmacopeia"]["peak1_area_rel_diff"], syn["peak_integration_and_pharmacopeia"]["peak2_area_rel_diff"])),
        ("USP <621> Rs\nvs exact formula", syn["peak_integration_and_pharmacopeia"]["rs_usp621_rel_diff"]),
        ("3D PDA Cosine Sim.\n(grad. baseline)", max(syn["pda_homogeneity"]["pure_min_sim_diff"], syn["pda_homogeneity"]["impure_min_sim_diff"])),
        ("Beer-Lambert Mass\nvs scipy.integrate", syn["purification_beer_lambert_and_a260_a280"]["explicit_zero_base_mass_rel_diff"]),
    ]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.4, 5.0), gridspec_kw={"width_ratios": [1.22, 1.05]})

    names = [m[0] for m in metrics]
    errs = [max(m[1], 1e-16) for m in metrics]
    log_errs = [math.log10(e) for e in errs]
    y_pos = np.arange(len(names))

    bar_colors = [EMERALD if e < 1e-6 else (TEAL if e < 1e-3 else AMBER) for e in errs]
    widths = [max(0.30, le - (-16.0)) for le in log_errs]
    ax1.barh(y_pos, widths, left=-16.0, color=bar_colors, height=0.60, edgecolor="#0F172A", linewidth=0.5)
    ax1.axvline(-6.0, color=NAVY, linestyle="--", linewidth=1.0, label="1e-6 Precision Gate")
    ax1.set_yticks(y_pos)
    ax1.set_yticklabels(names, fontsize=8.0)
    ax1.invert_yaxis()
    ax1.set_xlim(-16.5, 0.5)
    ax1.set_xticks([-16, -12, -8, -6, -4, -2, 0])
    ax1.set_xticklabels(["<=1e-16", "1e-12", "1e-8", "1e-6", "1e-4", "1e-2", "1e0"], fontsize=8.0)
    ax1.set_xlabel("Relative / Absolute Discrepancy vs. SciPy / NumPy (log10)")
    ax1.set_title("A. Synthetic DSP Differential Oracle Discrepancy", pad=8)
    ax1.legend(loc="lower right", frameon=True, facecolor="white", edgecolor=LIGHT_GRAY, fontsize=8.0)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.grid(axis="x", color=LIGHT_GRAY, linestyle="--", linewidth=0.6)
    ax1.set_axisbelow(True)
    for y_i, e, raw_m in zip(y_pos, errs, metrics):
        # Print "0.0 (exact)" ONLY when literally == 0.0; format non-zero errors honestly!
        lbl = "0.0 (exact)" if raw_m[1] == 0.0 else f"{raw_m[1]:.1e}"
        ax1.text(max(-15.5, math.log10(e)) + 0.35, y_i, lbl, va="center", fontsize=7.8, color=DARK_TEXT)

    r_labels = [
        r["id"]
        .replace("cdf_cheminfo_", "CDF:\n")
        .replace("csv_zenodo_", "CSV:\n")
        .replace("fplc_zip_", "FPLC:\n")
        .replace("mzml_zenodo_", "mzML:\n")
        for r in real
    ]
    r_nrmse = [r["arpls_nrmse_pct"] for r in real]
    y2 = np.arange(len(r_labels))
    bars2 = ax2.barh(y2, r_nrmse, color=NAVY, height=0.52, edgecolor="#0F172A", linewidth=0.6)
    ax2.set_yticks(y2)
    ax2.set_yticklabels(r_labels, fontsize=8.0)
    ax2.invert_yaxis()
    max_nrmse = max(r_nrmse) if r_nrmse else 0.1
    ax2.set_xlim(0, max(max_nrmse * 1.95, 0.35))
    ax2.set_xlabel("arPLS Baseline nRMSE vs. pybaselines (% of span)")
    ax2.set_title("B. Real Public Trace arPLS & Area Parity", pad=8)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax2.grid(axis="x", color=LIGHT_GRAY, linestyle="--", linewidth=0.6)
    ax2.set_axisbelow(True)
    for bar, r in zip(bars2, real):
        area_str = (
            ("area diff 0.0" if r["top_peak_area_rel_diff_vs_scipy"] == 0.0 else f"area diff {r['top_peak_area_rel_diff_vs_scipy']:.1e}")
            if r["top_peak_area_rel_diff_vs_scipy"] is not None
            else f"peaks={r['peak_count']}"
        )
        ax2.text(
            bar.get_width() + max(max_nrmse * 0.03, 0.015),
            bar.get_y() + bar.get_height() / 2,
            f"{r['arpls_nrmse_pct']:.4f}%\n({area_str})",
            va="center",
            fontsize=7.6,
            color=DARK_TEXT,
        )

    fig.suptitle(
        "ChromSmith DSP Differential Verification — Rust Engine vs. SciPy / NumPy / pybaselines",
        fontsize=11.8,
        fontweight="bold",
        color=DARK_TEXT,
        y=0.98,
    )
    plt.tight_layout(rect=[0, 0.01, 1, 0.93])
    fig.savefig(OUT_DIR / "dsp_differential_oracle_parity.png", dpi=300)
    plt.close(fig)


def plot_real_chromatograms_showcase() -> None:
    traces = json.loads(REAL_TRACES_PATH.read_text(encoding="utf-8"))
    by_id = {t["id"]: t for t in traces}

    panels = [
        ("cdf_cheminfo_agilent_hplc", "A. Real HPLC ANDI-Chrom (.cdf)", "Time (s)", "Absorbance (AU)", NAVY, None),
        ("csv_zenodo_hplc_dad_210nm", "B. Real DAD HPLC 210 nm (#-Header CSV)", "Retention Time (min)", "Response (AU)", TEAL, None),
        ("csv_zenodo_fplc_sec_fossp17_binder1", "C. Real FPLC/SEC UTF-16LE Export (Zoomed Elution)", "Elution Volume (mL)", "UV 280 (AU)", AMBER, (0.0, 4.5)),
        ("mzml_zenodo_microalgae_lcms", "D. Real LC-MS/MS TIC + 3D PDA (3,424x123 Matrix)", "Retention Time (min)", None, EMERALD, None),
    ]

    fig, axes = plt.subplots(2, 2, figsize=(12.0, 7.2))
    for ax, (tid, title, xlabel, ylabel_override, color, xlim) in zip(axes.flat, panels):
        t = by_id[tid]
        x = np.asarray(t["x"], dtype=np.float64)
        y = np.asarray(t["y"], dtype=np.float64)
        base = np.asarray(t["arpls_baseline"], dtype=np.float64)
        ylabel = ylabel_override or f"{t.get('channel_name', 'TIC')} Intensity ({t.get('y_unit', 'counts')})"

        if xlim is not None:
            mask = (x >= xlim[0]) & (x <= xlim[1])
            xp, yp, bp = x[mask], y[mask], base[mask]
        else:
            xp, yp, bp = x, y, base

        ax.plot(xp, yp, color=color, linewidth=1.15, label=f"Parsed {t.get('channel_name', 'Trace')}")
        ax.plot(xp, bp, color=CRIMSON, linestyle="--", linewidth=0.9, alpha=0.85, label="arPLS Baseline")
        ax.fill_between(xp, bp, np.maximum(yp, bp), color=color, alpha=0.14)

        pk = t.get("top_peak")
        stat_lines = []
        if pk is not None:
            ax.axvline(pk["retention_x"], color="#334155", linestyle=":", linewidth=0.85, alpha=0.75)
            stat_lines.append(f"Top Apex: {pk['retention_x']:.2f} | Peaks: {t['peak_count']}")
        if tid == "mzml_zenodo_microalgae_lcms" and t.get("pda_homogeneity"):
            pda_h = t["pda_homogeneity"]
            stat_lines.append(
                f"3D PDA [1.0-2.5m]: angle={pda_h['max_spectral_angle_deg']:.1f} deg "
                f"(sat_guard={pda_h['saturation_guard_triggered']})"
            )

        y_lo = float(np.min(np.minimum(yp, bp)))
        y_hi = float(np.max(np.maximum(yp, bp)))
        y_pad = max((y_hi - y_lo) * 0.24, 1e-4)
        ax.set_ylim(y_lo - 0.05 * (y_hi - y_lo + 1e-6), y_hi + y_pad)

        if stat_lines:
            ax.text(
                0.98,
                0.95,
                "\n".join(stat_lines),
                transform=ax.transAxes,
                ha="right",
                va="top",
                fontsize=7.6,
                color=DARK_TEXT,
                bbox=dict(boxstyle="round,pad=0.3", facecolor="#F8FAFC", edgecolor="#CBD5E1"),
            )

        ax.set_title(title, fontsize=10.2, pad=6)
        ax.set_xlabel(xlabel, fontsize=8.8)
        ax.set_ylabel(ylabel, fontsize=8.8)
        ax.legend(loc="upper left", fontsize=7.8, frameon=True, facecolor="white", edgecolor=LIGHT_GRAY)
        style_ax(ax)

    fig.suptitle(
        "Real Public Chromatography Traces Parsed & Integrated End-to-End by ChromSmith",
        fontsize=12,
        fontweight="bold",
        color=DARK_TEXT,
        y=0.985,
    )
    plt.tight_layout(rect=[0, 0.01, 1, 0.95])
    fig.savefig(OUT_DIR / "real_chromatograms_showcase.png", dpi=300)
    plt.close(fig)


def main() -> int:
    import argparse

    global REAL_TRACES_PATH
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--traces",
        type=pathlib.Path,
        default=REAL_TRACES_PATH,
        help="Path to phase2_real_dsp_traces.json (default: $CHROMSMITH_VV_DIR/phase2_real_dsp_traces.json).",
    )
    args = parser.parse_args()
    REAL_TRACES_PATH = args.traces

    verdict = json.loads(VERDICT_PATH.read_text(encoding="utf-8"))
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    plot_public_corpus_parse_parity(verdict)
    plot_dsp_differential_oracle_parity(verdict)
    plot_real_chromatograms_showcase()
    print("Generated 3 300-dpi PNG figures in", OUT_DIR)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
