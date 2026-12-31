#!/usr/bin/env python3
"""Reproducible Real-Data & Differential-Oracle V&V Suite for ChromSmith.

Audits ChromSmith's clean-room Rust parsers (`chrom-io`) and DSP engine (`chrom-dsp`)
against independent Python reference libraries (`pyteomics`, `pymzml`, `netCDF4`,
`olefile`, `scipy`, `pybaselines`, `numpy`) across:
  1. All 55 strictly permissive real public chromatography files (6 families),
  2. Real-trace DSP differential oracles on authentic HPLC, FPLC/SEC, ANDI-Chrom,
     and 3D PDA LC-MS files, and
  3. Synthetic DSP differential oracles across 10 analytical & pharmacopeia models.

Writes machine-readable `docs/benchmarks/PUBLIC_VERIFICATION_VERDICT.json` and
detailed run artifacts under `$CHROMSMITH_VV_DIR/`.
"""

from __future__ import annotations

import argparse
import io
import json
import math
import os
import tempfile
import pathlib
import resource
import struct
import subprocess
import sys
import time
import xml.etree.ElementTree as ET
import zipfile
from datetime import datetime, timezone
from typing import Any

import netCDF4
import numpy as np
import olefile
import pybaselines
import pyteomics.mzml as pt_mzml
from scipy import integrate, optimize, special

REPO_ROOT = pathlib.Path(__file__).resolve().parents[2]
DEFAULT_CACHE_DIR = pathlib.Path(os.environ.get("CHROMSMITH_VV_DIR", str(pathlib.Path(tempfile.gettempdir()) / "chromsmith-vv"))) / "cache"
DEFAULT_MANIFEST = REPO_ROOT / "scripts/vv/datasets_manifest.json"
DEFAULT_VV_BIN = pathlib.Path(os.environ.get("CARGO_TARGET_DIR", str(REPO_ROOT / "target"))) / "release/examples/vv_audit"
DEFAULT_OUT_DIR = pathlib.Path(os.environ.get("CHROMSMITH_VV_DIR", str(pathlib.Path(tempfile.gettempdir()) / "chromsmith-vv")))
DEFAULT_VERDICT = REPO_ROOT / "docs/benchmarks/PUBLIC_VERIFICATION_VERDICT.json"

# Phase 1 baseline pass counts (before Phase 2 real-data parser fixes) for honest before/after delta
PHASE1_BASELINE_BY_FAMILY: dict[str, dict[str, int]] = {
    "mzml": {"passed": 15, "total": 18},
    "andi_cdf": {"passed": 3, "total": 11},
    "allotrope_asm": {"passed": 5, "total": 5, "complete_cubes": 0},
    "fplc_zip": {"passed": 0, "total": 5},
    "tabular_csv": {"passed": 5, "total": 11},
    "edge_negative": {"rejected_cleanly": 5, "total": 5},
}


# ---------------------------------------------------------------------------
# Independent Python Reference Oracles per File Family
# ---------------------------------------------------------------------------

def inspect_mzml_python(path: pathlib.Path) -> dict[str, Any]:
    info: dict[str, Any] = {
        "py_ok": False,
        "chrom_count": 0,
        "spectrum_count": 0,
        "pda_spectrum_count": 0,
        "chroms": [],
        "error": None,
    }
    try:
        chroms = []
        with pt_mzml.MzML(str(path), read_schema=False, use_index=False) as r:
            for ch in r.iterfind("chromatogram"):
                t_arr = ch.get("time array")
                i_arr = ch.get("intensity array")
                cid = ch.get("id", "")
                n_pts = len(t_arr) if t_arr is not None else 0
                t_unit = str(getattr(t_arr, "unit_info", "unknown"))
                chroms.append(
                    {
                        "id": cid,
                        "n_points": n_pts,
                        "t_min": float(np.min(t_arr)) if n_pts > 0 else None,
                        "t_max": float(np.max(t_arr)) if n_pts > 0 else None,
                        "i_max": float(np.max(i_arr)) if i_arr is not None and len(i_arr) > 0 else None,
                        "i_sum": float(np.sum(i_arr)) if i_arr is not None and len(i_arr) > 0 else None,
                        "t_unit": t_unit,
                    }
                )
        spec_count = 0
        pda_count = 0
        with pt_mzml.MzML(str(path), read_schema=False, use_index=False, decode_binary=False) as r:
            for s in r.iterfind("spectrum"):
                spec_count += 1
                if (
                    "absorption spectrum" in s
                    or "electromagnetic radiation spectrum" in s
                    or "wavelength array" in s
                ):
                    pda_count += 1
        info.update(
            {
                "py_ok": True,
                "chrom_count": len(chroms),
                "total_chroms": len(chroms),
                "spectrum_count": spec_count,
                "pda_spectrum_count": pda_count,
                "chroms": chroms[:6],
            }
        )
    except Exception as exc:
        try:
            import pymzml

            run = pymzml.run.Reader(str(path))
            chroms = []
            spec_count = 0
            for item in run:
                if item.element.tag.endswith("chromatogram"):
                    t_arr = item.time
                    i_arr = item.i
                    chroms.append(
                        {
                            "id": str(item.ID),
                            "n_points": len(t_arr),
                            "t_min": float(np.min(t_arr)) if len(t_arr) else None,
                            "t_max": float(np.max(t_arr)) if len(t_arr) else None,
                            "i_max": float(np.max(i_arr)) if len(i_arr) else None,
                            "i_sum": float(np.sum(i_arr)) if len(i_arr) else None,
                            "t_unit": "pymzml",
                        }
                    )
                else:
                    spec_count += 1
            info.update(
                {
                    "py_ok": True,
                    "oracle_lib": "pymzml_fallback",
                    "chrom_count": len(chroms),
                    "total_chroms": len(chroms),
                    "spectrum_count": spec_count,
                    "pda_spectrum_count": 0,
                    "chroms": chroms[:6],
                }
            )
        except Exception as exc2:
            info["error"] = f"pyteomics={type(exc).__name__}: {exc} | pymzml={type(exc2).__name__}: {exc2}"
    return info


def inspect_cdf_python(path: pathlib.Path) -> dict[str, Any]:
    info: dict[str, Any] = {"py_ok": False, "error": None}
    try:
        with netCDF4.Dataset(str(path), "r") as ds:
            kind = "non_chrom"
            trace_summary = None
            if "ordinate_values" in ds.variables:
                kind = "ANDI-Chrom (ASTM E1947)"
                y = np.asarray(ds.variables["ordinate_values"][:], dtype=np.float64)
                x = (
                    np.asarray(ds.variables["raw_data_retention"][:], dtype=np.float64)
                    if "raw_data_retention" in ds.variables
                    else None
                )
                delay = float(ds.variables["actual_delay_time"][()]) if "actual_delay_time" in ds.variables else 0.0
                dt = float(ds.variables["actual_sampling_interval"][()]) if "actual_sampling_interval" in ds.variables else 1.0
                trace_summary = {
                    "n_points": int(y.size),
                    "x_min": float(np.nanmin(x)) if x is not None and x.size else delay,
                    "x_max": float(np.nanmax(x)) if x is not None and x.size else delay + max(0, y.size - 1) * dt,
                    "y_min": float(np.nanmin(y)) if y.size else None,
                    "y_max": float(np.nanmax(y)) if y.size else None,
                    "y_sum": float(np.nansum(y)) if y.size else None,
                }
            elif "total_intensity" in ds.variables and "scan_acquisition_time" in ds.variables:
                kind = "ANDI-MS (ASTM E1948)"
                t = np.asarray(ds.variables["scan_acquisition_time"][:], dtype=np.float64)
                y = np.asarray(ds.variables["total_intensity"][:], dtype=np.float64)
                trace_summary = {
                    "n_points": int(y.size),
                    "x_min": float(np.nanmin(t)) if t.size else None,
                    "x_max": float(np.nanmax(t)) if t.size else None,
                    "y_min": float(np.nanmin(y)) if y.size else None,
                    "y_max": float(np.nanmax(y)) if y.size else None,
                    "y_sum": float(np.nansum(y)) if y.size else None,
                }
            info.update(
                {
                    "py_ok": True,
                    "file_format": ds.file_format,
                    "andi_kind": kind,
                    "trace_summary": trace_summary,
                }
            )
    except Exception as exc:
        info["error"] = f"{type(exc).__name__}: {exc}"
    return info


def inspect_asm_python(path: pathlib.Path) -> dict[str, Any]:
    info: dict[str, Any] = {"py_ok": False, "error": None}
    try:
        doc = json.loads(path.read_text(encoding="utf-8"))
        cubes = []

        def walk(obj: Any, ptr: str) -> None:
            if isinstance(obj, dict):
                for k, v in obj.items():
                    p = f"{ptr}/{k}"
                    if k.endswith("data cube") and isinstance(v, dict) and "data" in v:
                        dims = v.get("data", {}).get("dimensions", [])
                        meas = v.get("data", {}).get("measures", [])
                        d0 = dims[0] if dims else []
                        m0 = meas[0] if meas else []
                        cubes.append(
                            {
                                "key": k,
                                "label": v.get("label"),
                                "n_points": len(d0) if isinstance(d0, list) else 0,
                                "y_sum": float(sum(x for x in m0 if isinstance(x, (int, float)))) if m0 else None,
                            }
                        )
                    else:
                        walk(v, p)
            elif isinstance(obj, list):
                for i, item in enumerate(obj):
                    walk(item, f"{ptr}/{i}")

        walk(doc, "")
        info.update({"py_ok": True, "total_data_cubes": len(cubes), "cubes_sample": cubes[:6]})
    except Exception as exc:
        info["error"] = f"{type(exc).__name__}: {exc}"
    return info


def decode_py_fplc_array(raw: bytes, dtype_hint: str) -> np.ndarray:
    nrbf_hdr = bytes([0x00, 0x01, 0x00, 0x00, 0x00, 0xFF, 0xFF, 0xFF, 0xFF, 0x01, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00])
    if len(raw) >= 27 and raw[:17] == nrbf_hdr and raw[17] == 0x0F:
        declared = struct.unpack_from("<I", raw, 22)[0]
        ptype = raw[26]
        payload = raw[27:]
        if ptype == 0x0B:
            n = min(declared, len(payload) // 4)
            return np.frombuffer(payload[: n * 4], dtype="<f4").astype(np.float64)
        if ptype == 0x06:
            n = min(declared, len(payload) // 8)
            return np.frombuffer(payload[: n * 8], dtype="<f8")
    if "double" in dtype_hint.lower():
        n = len(raw) // 8
        return np.frombuffer(raw[: n * 8], dtype="<f8")
    n = len(raw) // 4
    return np.frombuffer(raw[: n * 4], dtype="<f4").astype(np.float64)


def inspect_fplc_zip_python(path: pathlib.Path) -> dict[str, Any]:
    info: dict[str, Any] = {"py_ok": False, "error": None}
    try:
        with zipfile.ZipFile(path, "r") as zf:
            names = zf.namelist()
            chrom_xmls = [n for n in names if "chrom.1.xml" in n.lower()]
            if not chrom_xmls:
                return {"py_ok": False, "error": "no Chrom.1.Xml"}
            raw_xml = zf.read(chrom_xmls[0])
            txt = raw_xml.decode("utf-16") if raw_xml.startswith((b"\xff\xfe", b"\xfe\xff")) else raw_xml.decode("utf-8-sig")
            root = ET.fromstring(txt)
            decoded_curves = []
            for c in root.findall(".//Curve"):
                cname = c.findtext("Name") or ""
                bref = c.findtext(".//BinaryCurvePointsFileName")
                if not bref:
                    continue
                leaf = bref.replace("\\", "/").rsplit("/", 1)[-1].lower()
                match = None
                for n in names:
                    nl = n.replace("\\", "/").rsplit("/", 1)[-1].lower()
                    if nl in (leaf, leaf + ".zip") or nl.endswith(" " + leaf) or nl.endswith(" " + leaf + ".zip"):
                        match = n
                        break
                if not match:
                    continue
                b = zf.read(match)
                if not b:
                    continue
                with zipfile.ZipFile(io.BytesIO(b)) as nzf:
                    nm = {m.lower(): m for m in nzf.namelist()}
                    if "coordinatedata.volumes" not in nm or "coordinatedata.amplitudes" not in nm:
                        continue
                    vb = nzf.read(nm["coordinatedata.volumes"])
                    ab = nzf.read(nm["coordinatedata.amplitudes"])
                    vdt = nzf.read(nm["coordinatedata.volumesdatatype"]).decode("utf-8", "ignore") if "coordinatedata.volumesdatatype" in nm else ""
                    adt = nzf.read(nm["coordinatedata.amplitudesdatatype"]).decode("utf-8", "ignore") if "coordinatedata.amplitudesdatatype" in nm else ""
                    xv = decode_py_fplc_array(vb, vdt)
                    yv = decode_py_fplc_array(ab, adt)
                    npts = min(len(xv), len(yv))
                    if npts > 0:
                        decoded_curves.append(
                            {
                                "name": cname,
                                "n_points": int(npts),
                                "y_sum": float(np.sum(yv[:npts])),
                            }
                        )
            info.update(
                {
                    "py_ok": True,
                    "decoded_curve_count": len(decoded_curves),
                    "first_curve": decoded_curves[0] if decoded_curves else None,
                }
            )
    except Exception as exc:
        info["error"] = f"{type(exc).__name__}: {exc}"
    return info


def inspect_ole2_python(path: pathlib.Path) -> dict[str, Any]:
    try:
        with olefile.OleFileIO(str(path)) as ole:
            streams = ["/".join(s) for s in ole.listdir()]
            return {"py_ok": True, "stream_count": len(streams), "streams": streams}
    except Exception as exc:
        return {"py_ok": False, "error": f"{type(exc).__name__}: {exc}"}


def inspect_tabular_python(path: pathlib.Path) -> dict[str, Any]:
    raw = path.read_bytes()
    enc = "utf-16" if raw.startswith((b"\xff\xfe", b"\xfe\xff")) else ("utf-8-sig" if raw.startswith(b"\xef\xbb\xbf") else "utf-8")
    txt = raw.decode(enc, errors="replace")
    lines = [l for l in txt.splitlines() if l.strip()]
    return {"py_ok": True, "encoding": enc, "non_empty_lines": len(lines)}


# ---------------------------------------------------------------------------
# DSP Differential Oracles (Synthetic + Real Public Traces)
# ---------------------------------------------------------------------------

def py_eval_emg(x: np.ndarray, area: float, mu: float, sigma: float, tau: float) -> np.ndarray:
    x = np.asarray(x, dtype=np.float64)
    s_over_t = sigma / tau
    x_norm = (x - mu) / sigma
    z = (s_over_t - x_norm) / math.sqrt(2.0)
    out = np.empty_like(z)
    pos = z >= 0.0
    out[pos] = (area / (2.0 * tau)) * np.exp(-0.5 * x_norm[pos] ** 2) * special.erfcx(z[pos])
    neg = ~pos
    exp_arg = 0.5 * s_over_t**2 - (x[neg] - mu) / tau
    out[neg] = (area / (2.0 * tau)) * np.exp(exp_arg) * special.erfc(z[neg])
    return out


def run_synthetic_dsp_oracle(vv_bin: pathlib.Path, out_dir: pathlib.Path) -> dict[str, Any]:
    rng = np.random.default_rng(42)
    erfcx_zs = [-5.0, -1.5, -0.1, 0.0, 0.25, 0.46875, 1.0, 3.9, 4.0, 10.0, 26.5, 100.0, 1e5]
    emg_eval_cases = [
        {"x": 5.0, "area": 10.0, "mu": 5.0, "sigma": 0.2, "tau": 0.2},
        {"x": 5.5, "area": 10.0, "mu": 5.0, "sigma": 0.2, "tau": 0.5},
        {"x": 4.2, "area": 10.0, "mu": 5.0, "sigma": 0.2, "tau": 0.5},
        {"x": 8.0, "area": 10.0, "mu": 5.0, "sigma": 0.2, "tau": 0.5},
        {"x": 5.0, "area": 10.0, "mu": 5.0, "sigma": 0.2, "tau": 1e-4},
        {"x": 5.0, "area": 10.0, "mu": 5.0, "sigma": 0.01, "tau": 2.0},
        {"x": 2.0, "area": 5.0, "mu": 5.0, "sigma": 0.1, "tau": 0.001},
        {"x": 10.0, "area": 5.0, "mu": 5.0, "sigma": 0.1, "tau": 0.5},
    ]

    x_emg = np.linspace(2.0, 10.0, 401)
    y_emg_mod = py_eval_emg(x_emg, 12.5, 5.0, 0.18, 0.25)
    y_emg_strong = py_eval_emg(x_emg, 20.0, 4.5, 0.12, 0.60)
    y_emg_noisy = np.maximum(0.0, y_emg_mod + rng.normal(0.0, 0.01 * np.max(y_emg_mod), size=x_emg.size))
    emg_fit_cases = [
        {"name": "moderate_clean", "x": x_emg.tolist(), "y": y_emg_mod.tolist(), "truth": [12.5, 5.0, 0.18, 0.25]},
        {"name": "strong_tail_clean", "x": x_emg.tolist(), "y": y_emg_strong.tolist(), "truth": [20.0, 4.5, 0.12, 0.60]},
        {"name": "moderate_noisy_1pct", "x": x_emg.tolist(), "y": y_emg_noisy.tolist(), "truth": [12.5, 5.0, 0.18, 0.25]},
    ]

    n_b = 500
    xb = np.linspace(0.0, 25.0, n_b)
    true_base = 0.05 + 0.008 * xb + 0.0003 * (xb - 10.0) ** 2
    void_bump = 0.4 * np.exp(-0.5 * ((xb - 2.0) / 0.25) ** 2)
    peaks_sig = (
        0.8 * np.exp(-0.5 * ((xb - 8.0) / 0.35) ** 2)
        + 1.2 * np.exp(-0.5 * ((xb - 14.0) / 0.40) ** 2)
        + 0.5 * np.exp(-0.5 * ((xb - 19.5) / 0.30) ** 2)
    )
    baseline_sig = true_base + void_bump + peaks_sig + rng.normal(0.0, 0.002, size=n_b)
    baseline_mask = ((xb >= 1.0) & (xb <= 3.0)).tolist()

    xp = np.linspace(0.0, 15.0, 3001)
    p1_y = (2.0 / (0.15 * math.sqrt(2.0 * math.pi))) * np.exp(-0.5 * ((xp - 5.0) / 0.15) ** 2)
    p2_y = py_eval_emg(xp, 3.0, 8.5, 0.12, 0.18)
    yp = p1_y + p2_y

    concs = np.array([0.5, 1.0, 2.5, 5.0, 10.0, 25.0, 50.0, 100.0])
    true_slope, true_int = 1250.0, 40.0
    areas_cal = true_int + true_slope * concs * (1.0 + np.array([0.02, -0.015, 0.01, -0.02, 0.015, -0.01, 0.02, -0.015]))
    istd_areas = np.array([1000.0, 1015.0, 990.0, 1005.0, 995.0, 1020.0, 985.0, 1010.0])
    calib_levels = [{"concentration": float(c), "analyte_area": float(a)} for c, a in zip(concs, areas_cal)]
    calib_levels_istd = [
        {"concentration": float(c), "analyte_area": float(a * i / 1000.0), "istd_area": float(i)}
        for c, a, i in zip(concs, areas_cal, istd_areas)
    ]

    sec_v0, sec_vt = 8.2, 21.6
    sec_standards = [
        {"name": "Thyroglobulin", "elution_volume_ml": 9.8, "molecular_weight_kda": 669.0},
        {"name": "Ferritin", "elution_volume_ml": 11.1, "molecular_weight_kda": 440.0},
        {"name": "Aldolase", "elution_volume_ml": 13.0, "molecular_weight_kda": 158.0},
        {"name": "Conalbumin", "elution_volume_ml": 14.4, "molecular_weight_kda": 75.0},
        {"name": "Ovalbumin", "elution_volume_ml": 15.6, "molecular_weight_kda": 43.0},
        {"name": "RNase A", "elution_volume_ml": 17.8, "molecular_weight_kda": 13.7},
    ]
    sec_query_ve = [8.3, 14.0, 22.5]

    pda_rt = np.linspace(4.0, 6.0, 41)
    pda_wl = np.linspace(210.0, 320.0, 23)
    spec_a = np.exp(-0.5 * ((pda_wl - 254.0) / 14.0) ** 2) + 0.3 * np.exp(-0.5 * ((pda_wl - 285.0) / 10.0) ** 2)
    spec_b = np.exp(-0.5 * ((pda_wl - 280.0) / 12.0) ** 2)
    env_a = 0.8 * np.exp(-0.5 * ((pda_rt - 5.0) / 0.18) ** 2)
    env_b = 0.25 * np.exp(-0.5 * ((pda_rt - 5.18) / 0.15) ** 2)
    # Include linear gradient baseline drift to verify gradient-aware interpolation
    grad_drift = np.outer(0.03 * (pda_rt - pda_rt[0]), np.exp(-0.01 * (pda_wl - 210.0)))
    pda_pure = np.outer(env_a, spec_a) + grad_drift + 0.01
    pda_impure = np.outer(env_a, spec_a) + np.outer(env_b, spec_b) + grad_drift + 0.01

    purif_x = np.linspace(0.0, 25.0, 2501)
    purif_delay_ml = 0.5
    uv280_au = 0.02 + 0.65 * np.exp(-0.5 * ((purif_x - 13.5) / 0.6) ** 2)
    uv260_au = 0.01 + 0.39 * np.exp(-0.5 * ((purif_x - 13.5) / 0.6) ** 2)

    xc = np.linspace(0.0, 20.0, 2001)
    y_rac = 0.5 * np.exp(-0.5 * ((xc - 8.0) / 0.20) ** 2) + 0.5 * np.exp(-0.5 * ((xc - 10.0) / 0.20) ** 2)
    y_samp = 0.95 * np.exp(-0.5 * ((xc - 8.0) / 0.20) ** 2) + 0.05 * np.exp(-0.5 * ((xc - 10.0) / 0.20) ** 2)

    cases = {
        "erfcx_zs": erfcx_zs,
        "emg_eval_cases": emg_eval_cases,
        "emg_fit_cases": [{"name": c["name"], "x": c["x"], "y": c["y"]} for c in emg_fit_cases],
        "baseline_signal": baseline_sig.tolist(),
        "baseline_mask": baseline_mask,
        "peak_trace_x": xp.tolist(),
        "peak_trace_y": yp.tolist(),
        "calib_levels": calib_levels,
        "calib_levels_istd": calib_levels_istd,
        "sec_standards": sec_standards,
        "sec_v0": sec_v0,
        "sec_vt": sec_vt,
        "sec_query_ve": sec_query_ve,
        "pda_rt": pda_rt.tolist(),
        "pda_wl": pda_wl.tolist(),
        "pda_abs_pure": pda_pure.tolist(),
        "pda_abs_impure": pda_impure.tolist(),
        "purif_x": purif_x.tolist(),
        "purif_uv280_mau": (uv280_au * 1000.0).tolist(),
        "purif_uv260_mau": (uv260_au * 1000.0).tolist(),
        "purif_delay_ml": purif_delay_ml,
        "chiral_x": xc.tolist(),
        "chiral_sample_y": y_samp.tolist(),
        "chiral_racemate_y": y_rac.tolist(),
    }

    cases_file = out_dir / "phase2_dsp_cases.json"
    cases_file.write_text(json.dumps(cases), encoding="utf-8")
    proc = subprocess.run([str(vv_bin), "dsp-oracle", str(cases_file)], capture_output=True, text=True, check=True)
    rust = json.loads(proc.stdout)

    report: dict[str, Any] = {}

    # 1. erfcx
    py_erfcx = [float(special.erfcx(z)) for z in erfcx_zs]
    erfcx_errs = [abs(r - p) / max(abs(p), 1e-300) for r, p in zip(rust["erfcx"], py_erfcx)]
    report["erfcx"] = {"max_rel_err": max(erfcx_errs), "n_points": len(erfcx_zs)}

    # 2. eval_emg
    py_emg = [
        float(py_eval_emg(np.array([c["x"]]), c["area"], c["mu"], c["sigma"], c["tau"])[0])
        for c in emg_eval_cases
    ]
    emg_errs = [abs(r - p) / max(abs(p), 1e-300) for r, p in zip(rust["emg_eval"], py_emg)]
    report["eval_emg"] = {"max_rel_err": max(emg_errs), "n_cases": len(emg_eval_cases)}

    # 3. fit_emg_peak
    emg_fit_cmp = []
    for c, rf in zip(emg_fit_cases, rust["emg_fit"]):
        popt, _ = optimize.curve_fit(
            py_eval_emg,
            np.array(c["x"]),
            np.array(c["y"]),
            p0=[c["truth"][0] * 0.9, c["truth"][1] + 0.05, c["truth"][2] * 1.1, c["truth"][3] * 0.9],
            bounds=([1e-6, -np.inf, 1e-6, 1e-6], [np.inf, np.inf, np.inf, np.inf]),
            maxfev=10000,
        )
        rp = rf["fit"]["params"]
        r_vec = [rp["area"], rp["mu"], rp["sigma"], rp["tau"]]
        rel_vs_scipy = [abs(a - b) / max(abs(b), 1e-12) for a, b in zip(r_vec, popt)]
        emg_fit_cmp.append(
            {
                "name": c["name"],
                "rust_r2": rf["fit"]["r_squared"],
                "max_rel_err_vs_scipy": max(rel_vs_scipy),
                "converged": rf["fit"]["converged"],
            }
        )
    report["fit_emg_peak"] = emg_fit_cmp

    # 4. Baselines
    bf = pybaselines.Baseline(x_data=xb)
    py_arpls, _ = bf.arpls(baseline_sig, lam=1e5, max_iter=50, tol=1e-6)
    py_asls, _ = bf.asls(baseline_sig, lam=1e5, p=0.01, max_iter=50)
    r_arpls = np.array(rust["arpls_unmasked"])
    r_arpls_masked = np.array(rust["arpls_masked"])
    r_asls = np.array(rust["asls_unmasked"])
    void_idx = np.array(baseline_mask)
    report["baselines"] = {
        "arpls_rmse_diff_vs_pybaselines": float(np.sqrt(np.mean((r_arpls - py_arpls) ** 2))),
        "arpls_max_abs_diff": float(np.max(np.abs(r_arpls - py_arpls))),
        "arpls_void_unmasked_rmse": float(np.sqrt(np.mean((r_arpls[void_idx] - true_base[void_idx]) ** 2))),
        "arpls_void_masked_rmse": float(np.sqrt(np.mean((r_arpls_masked[void_idx] - true_base[void_idx]) ** 2))),
        "asls_rmse_diff_vs_pybaselines": float(np.sqrt(np.mean((r_asls - py_asls) ** 2))),
        "asls_max_abs_diff": float(np.max(np.abs(r_asls - py_asls))),
    }

    # 5. Peak integration & Pharmacopeia
    fwhm1_exact = 2.0 * math.sqrt(2.0 * math.log(2.0)) * 0.15
    wb1_exact = 4.0 * 0.15
    w10_1_exact = 2.0 * math.sqrt(2.0 * math.log(10.0)) * 0.15
    n1_usp621_exact = 5.54 * (5.0 / fwhm1_exact) ** 2
    n1_legacy_exact = 16.0 * (5.0 / wb1_exact) ** 2
    n1_fd_exact = 41.7 * (5.0 / w10_1_exact) ** 2 / (1.0 + 1.25)

    p1_usp = rust["peaks_by_conv"]["usp621"]["peaks"][0]
    p2_usp = rust["peaks_by_conv"]["usp621"]["peaks"][1]
    p1_leg = rust["peaks_by_conv"]["usp_legacy"]["peaks"][0]
    p2_leg = rust["peaks_by_conv"]["usp_legacy"]["peaks"][1]
    p1_fd = rust["peaks_by_conv"]["foley_dorsey"]["peaks"][0]
    p2_fd = rust["peaks_by_conv"]["foley_dorsey"]["peaks"][1]

    def py_trap(xs: float, xe: float) -> float:
        m = (xp >= xs - 1e-12) & (xp <= xe + 1e-12)
        return float(integrate.trapezoid(np.maximum(0.0, yp[m]), xp[m]))

    py_a1 = py_trap(p1_usp["start_x"], p1_usp["end_x"])
    py_a2 = py_trap(p2_usp["start_x"], p2_usp["end_x"])
    rs_usp621_py = 1.18 * (p2_usp["retention_x"] - p1_usp["retention_x"]) / (p1_usp["width_half_height"] + p2_usp["width_half_height"])
    rs_legacy_py = 2.0 * (p2_leg["retention_x"] - p1_leg["retention_x"]) / (p1_leg["width_tangent_base"] + p2_leg["width_tangent_base"])
    n2_fd_py = 41.7 * (p2_fd["retention_x"] / p2_fd["width_10pct"]) ** 2 / (p2_fd["asymmetry_10pct"] + 1.25)

    report["peak_integration_and_pharmacopeia"] = {
        "peak1_area_rel_diff": abs(p1_usp["area"] - py_a1) / py_a1,
        "peak2_area_rel_diff": abs(p2_usp["area"] - py_a2) / py_a2,
        "peak1_fwhm_rel_err": abs(p1_usp["width_half_height"] - fwhm1_exact) / fwhm1_exact,
        "peak1_wb_rel_err": abs(p1_leg["width_tangent_base"] - wb1_exact) / wb1_exact,
        "peak1_N_usp621_rel_err": abs(p1_usp["theoretical_plates_n"] - n1_usp621_exact) / n1_usp621_exact,
        "peak1_N_legacy_rel_err": abs(p1_leg["theoretical_plates_n"] - n1_legacy_exact) / n1_legacy_exact,
        "peak1_N_fd_rel_err": abs(p1_fd["theoretical_plates_n"] - n1_fd_exact) / n1_fd_exact,
        "peak2_N_fd_formula_rel_err": abs(p2_fd["theoretical_plates_n"] - n2_fd_py) / n2_fd_py,
        "rs_usp621_rel_diff": abs(p2_usp["resolution_vs_prev"] - rs_usp621_py) / rs_usp621_py,
        "rs_legacy_rel_diff": abs(p2_leg["resolution_vs_prev"] - rs_legacy_py) / rs_legacy_py,
    }

    # 6. WLS Calibration + exact ICH Q2(R2) WLS y-intercept SE s_{b0}
    def py_wls(x_v: np.ndarray, y_v: np.ndarray, w_v: np.ndarray) -> dict[str, float]:
        sw = np.sum(w_v)
        mx = np.sum(w_v * x_v) / sw
        my = np.sum(w_v * y_v) / sw
        sxx = np.sum(w_v * (x_v - mx) ** 2)
        sxy = np.sum(w_v * (x_v - mx) * (y_v - my))
        syy = np.sum(w_v * (y_v - my) ** 2)
        slope = sxy / sxx
        intercept = my - slope * mx
        res = y_v - (intercept + slope * x_v)
        ss_res_w = np.sum(w_v * res**2)
        r2_w = 1.0 - ss_res_w / syy
        dof = len(x_v) - 2
        s_b0 = math.sqrt((ss_res_w / dof) * (1.0 / sw + (mx**2) / sxx))
        return {
            "slope": float(slope),
            "intercept": float(intercept),
            "r2_w": float(r2_w),
            "lod": float(3.3 * s_b0 / slope),
            "loq": float(10.0 * s_b0 / slope),
        }

    calib_cmp = {}
    for key, w_arr, y_arr in [
        ("calib_ols", np.ones_like(concs), areas_cal),
        ("calib_invx", 1.0 / concs, areas_cal),
        ("calib_invx2", 1.0 / (concs**2), areas_cal),
        ("calib_istd", 1.0 / (concs**2), areas_cal / 1000.0),
    ]:
        pw = py_wls(concs, y_arr, w_arr)
        rw = rust[key]
        calib_cmp[key] = {
            "slope_rel_diff": abs(rw["slope"] - pw["slope"]) / abs(pw["slope"]),
            "intercept_rel_diff": abs(rw["intercept"] - pw["intercept"]) / max(abs(pw["intercept"]), 1e-12),
            "r2_abs_diff": abs(rw["r_squared_weighted"] - pw["r2_w"]),
            "lod_rel_diff": abs(rw["lod"] - pw["lod"]) / max(abs(pw["lod"]), 1e-12),
            "loq_rel_diff": abs(rw["loq"] - pw["loq"]) / max(abs(pw["loq"]), 1e-12),
            "rust_lod": rw["lod"],
            "rust_loq": rw["loq"],
        }
    report["wls_calibration"] = calib_cmp

    # 7. SEC K_av MW
    kav_std = np.array([(s["elution_volume_ml"] - sec_v0) / (sec_vt - sec_v0) for s in sec_standards])
    log_mw = np.array([math.log10(s["molecular_weight_kda"]) for s in sec_standards])
    slope_sec, intercept_sec = np.polyfit(kav_std, log_mw, 1)
    sec_cmp = []
    for item in rust["sec_mw"]:
        ve = item["ve"]
        est = item["estimate"]
        kav_py = (ve - sec_v0) / (sec_vt - sec_v0)
        mw_py = None if (kav_py <= 0.02 or kav_py > 1.02) else float(10.0 ** (intercept_sec + slope_sec * kav_py))
        sec_cmp.append(
            {
                "ve": ve,
                "regime_rust": est["regime"],
                "kav_diff": abs(est["kav"] - kav_py),
                "mw_rel_diff": (abs(est["apparent_mw_kda"] - mw_py) / mw_py) if (mw_py and est["apparent_mw_kda"]) else 0.0,
            }
        )
    report["sec_kav_mw"] = sec_cmp

    # 8. 3D PDA Homogeneity with linear gradient baseline interpolation
    def py_pda_linear(rt_arr: np.ndarray, mat: np.ndarray) -> dict[str, float]:
        t0, t1 = rt_arr[0], rt_arr[-1]
        alphas = np.clip((rt_arr - t0) / max(t1 - t0, 1e-12), 0.0, 1.0)[:, None]
        base = (1.0 - alphas) * mat[0:1, :] + alphas * mat[-1:, :]
        net = mat - base
        norms = np.linalg.norm(net, axis=1)
        apex_i = int(np.argmax(norms))
        apex = net[apex_i]
        apex_norm = norms[apex_i]
        sims = [
            float(np.clip(np.dot(net[i], apex) / (norms[i] * apex_norm), -1.0, 1.0))
            for i in range(len(mat))
            if norms[i] >= 0.10 * apex_norm
        ]
        min_s = min(sims)
        return {
            "min_similarity": min_s,
            "max_angle_deg": float(math.degrees(math.acos(np.clip(min_s, -1.0, 1.0)))),
        }

    pda_pure_py = py_pda_linear(pda_rt, pda_pure)
    pda_impure_py = py_pda_linear(pda_rt, pda_impure)
    report["pda_homogeneity"] = {
        "pure_min_sim_diff": abs(rust["pda_pure"]["min_similarity"] - pda_pure_py["min_similarity"]),
        "pure_pass_with_gradient_drift": rust["pda_pure"]["homogeneous_pass"],
        "impure_min_sim_diff": abs(rust["pda_impure"]["min_similarity"] - pda_impure_py["min_similarity"]),
        "impure_flagged": rust["pda_impure"]["coeluting_impurity_suspected"],
    }

    # 9. Beer-Lambert Yield & A260/A280
    m_uv = (purif_x >= 11.5 - 1e-12) & (purif_x <= 15.5 + 1e-12)
    area_explicit_py = float(integrate.trapezoid(uv280_au[m_uv], purif_x[m_uv]))
    mass_explicit_py = (45_000.0 / (55_000.0 * 0.2)) * area_explicit_py
    net280_true = float(integrate.trapezoid(uv280_au[m_uv] - 0.02, purif_x[m_uv]))
    net260_true = float(integrate.trapezoid(uv260_au[m_uv] - 0.01, purif_x[m_uv]))
    mass_true_net = (45_000.0 / (55_000.0 * 0.2)) * net280_true
    report["purification_beer_lambert_and_a260_a280"] = {
        "explicit_zero_base_area_rel_diff": abs(rust["pool_yield_explicit"]["integrated_au_ml"] - area_explicit_py) / area_explicit_py,
        "explicit_zero_base_mass_rel_diff": abs(rust["pool_yield_explicit"]["protein_mass_mg"] - mass_explicit_py) / mass_explicit_py,
        "auto_base_mass_rel_diff_vs_true": abs(rust["pool_yield_auto"]["protein_mass_mg"] - mass_true_net) / mass_true_net,
        "a260_a280_abs_diff": abs(rust["a260_a280"]["ratio"] - (net260_true / net280_true)),
    }

    # 10. Chiral %ee
    report["chiral_ee"] = {
        "ee_rust": rust["chiral_ee"]["ee_percent"],
        "ee_abs_err_pct_pts": abs(rust["chiral_ee"]["ee_percent"] - 90.0),
        "certified": rust["chiral_ee"]["certified"],
        "rs_rust": rust["chiral_ee"]["resolution_rs"],
        "rs_exact": 1.18 * (10.0 - 8.0) / (2.0 * 2.354820045 * 0.20),
    }

    return report


def run_real_trace_dsp_oracle(
    vv_bin: pathlib.Path, cache_dir: pathlib.Path, out_dir: pathlib.Path
) -> list[dict[str, Any]]:
    """Run ChromSmith DSP (`arPLS`, peak integration, and 3D PDA homogeneity) on real
    public datasets and verify exact numerical parity against `pybaselines` & `scipy`."""
    real_cases = [
        {
            "id": "cdf_cheminfo_agilent_hplc",
            "parser": "andi_cdf",
            "path": str(cache_dir / "cdf/cheminfo_agilent_hplc.cdf"),
        },
        {
            "id": "csv_zenodo_hplc_dad_210nm",
            "parser": "tabular_csv",
            "path": str(cache_dir / "tabular/zenodo_hplc_dad_210nm.csv"),
        },
        {
            "id": "csv_zenodo_fplc_sec_fossp17_binder1",
            "parser": "tabular_csv",
            "path": str(cache_dir / "tabular/zenodo_fplc_sec_fossp17_binder1.csv"),
        },
        {
            "id": "fplc_zip_05_single_uv",
            "parser": "fplc_zip",
            "path": str(cache_dir / "fplc_zip/fplc_purif_05_single_uv.zip"),
        },
        {
            "id": "mzml_zenodo_microalgae_lcms",
            "parser": "mzml",
            "path": str(cache_dir / "mzml/zenodo_microalgae_pos_L4.mzML"),
            "pda_window": [1.0, 2.5],
        },
    ]
    cases_file = out_dir / "phase2_real_dsp_cases.json"
    cases_file.write_text(json.dumps(real_cases, indent=2), encoding="utf-8")
    proc = subprocess.run([str(vv_bin), "real-trace-dsp", str(cases_file)], capture_output=True, text=True, check=True)
    rust_items = json.loads(proc.stdout)

    results = []
    for item in rust_items:
        x = np.asarray(item["x"], dtype=np.float64)
        y = np.asarray(item["y"], dtype=np.float64)
        r_base = np.asarray(item["arpls_baseline"], dtype=np.float64)
        bf = pybaselines.Baseline(x_data=x)
        py_base, _ = bf.arpls(y, lam=1e5, max_iter=40, tol=1e-6)
        base_rmse = float(np.sqrt(np.mean((r_base - py_base) ** 2)))
        y_span = float(max(np.ptp(y), 1e-12))
        base_nrmse = base_rmse / y_span

        y_net_rust = np.maximum(0.0, y - r_base)
        top_pk = item.get("top_peak")
        area_rel_diff = None
        if top_pk is not None:
            m = (x >= top_pk["start_x"] - 1e-12) & (x <= top_pk["end_x"] + 1e-12)
            py_area = float(integrate.trapezoid(y_net_rust[m], x[m]))
            if py_area > 0:
                area_rel_diff = abs(top_pk["area"] - py_area) / py_area

        rec: dict[str, Any] = {
            "id": item["id"],
            "n_points": item["n_points"],
            "x_unit": item["x_unit"],
            "y_unit": item["y_unit"],
            "peak_count": item["peak_count"],
            "arpls_rmse_vs_pybaselines": base_rmse,
            "arpls_nrmse_pct": 100.0 * base_nrmse,
            "top_peak_rt": top_pk["retention_x"] if top_pk else None,
            "top_peak_area_rust": top_pk["area"] if top_pk else None,
            "top_peak_area_rel_diff_vs_scipy": area_rel_diff,
            "pda_homogeneity": item.get("pda_homogeneity"),
        }
        results.append(rec)

    # Save real trace arrays for plotting showcase
    (out_dir / "phase2_real_dsp_traces.json").write_text(json.dumps(rust_items), encoding="utf-8")
    return results


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=pathlib.Path, default=DEFAULT_MANIFEST)
    parser.add_argument("--cache-dir", type=pathlib.Path, default=DEFAULT_CACHE_DIR)
    parser.add_argument("--vv-bin", type=pathlib.Path, default=DEFAULT_VV_BIN)
    parser.add_argument("--out-dir", type=pathlib.Path, default=DEFAULT_OUT_DIR)
    parser.add_argument("--verdict-out", type=pathlib.Path, default=DEFAULT_VERDICT)
    args = parser.parse_args()

    manifest = json.loads(args.manifest.read_text(encoding="utf-8"))

    # 1. Run Rust vv_audit across all 55 real public files with wall-clock timing & peak RSS
    t0 = time.perf_counter()
    proc = subprocess.run(
        [str(args.vv_bin), "parse-manifest", str(args.manifest), str(args.cache_dir)],
        capture_output=True,
        text=True,
        check=True,
    )
    parse_wall_s = time.perf_counter() - t0
    child_rss_kb = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    rust_records = json.loads(proc.stdout)
    (args.out_dir / "phase2_rust_parse.json").write_text(json.dumps(rust_records, indent=2), encoding="utf-8")
    rust_by_id = {r["id"]: r for r in rust_records}

    # 2. Cross-check every file against independent Python oracles
    file_results = []
    by_family: dict[str, dict[str, Any]] = {}
    total_panics = 0
    total_nan_issues = 0

    for ds in manifest["datasets"]:
        did = ds["id"]
        fam = ds["family"]
        parser_used = ds.get("expected_parser", fam)
        fpath = args.cache_dir / ds["rel_path"]
        rust = rust_by_id[did]
        if rust["panicked"]:
            total_panics += 1

        if parser_used == "mzml":
            py = inspect_mzml_python(fpath)
        elif parser_used == "andi_cdf":
            py = inspect_cdf_python(fpath)
        elif parser_used == "allotrope_asm":
            py = inspect_asm_python(fpath)
        elif parser_used == "fplc_zip":
            py = inspect_fplc_zip_python(fpath)
        elif parser_used == "legacy_res":
            py = inspect_ole2_python(fpath)
        else:
            py = inspect_tabular_python(fpath)

        # Verify zero NaN/Inf in summarized numeric stats
        for ch in rust["channels"]:
            for val in (ch["x_min"], ch["x_max"], ch["y_min"], ch["y_max"], ch["y_sum"]):
                if not math.isfinite(val):
                    total_nan_issues += 1

        parity_ok: bool | None = None
        parity_detail = ""
        if fam == "edge_negative":
            parity_ok = (not rust["parse_ok"]) and (not rust["panicked"])
            if did == "edge_real_ole2_cfb":
                ole_ok = bool(rust.get("cfb_streams_ok")) and len(rust.get("cfb_stream_names") or []) == py.get("stream_count")
                parity_ok = parity_ok and ole_ok
                parity_detail = f"OLE2 CFB streams={len(rust.get('cfb_stream_names') or [])}/{py.get('stream_count')}, rejected cleanly"
            else:
                parity_detail = "non-chromatography input rejected cleanly"
        elif rust["parse_ok"] and py.get("py_ok"):
            if parser_used == "andi_cdf" and py.get("trace_summary"):
                ts = py["trace_summary"]
                rc = rust["channels"][0]
                rel = abs(rc["y_sum"] - ts["y_sum"]) / max(abs(ts["y_sum"]), 1e-12)
                pts_match = rc["n_points"] == ts["n_points"]
                parity_ok = pts_match and rel < 1e-6
                parity_detail = f"{py['andi_kind']} n={rc['n_points']}, y_sum_rel_diff={rel:.2e}"
            elif parser_used == "allotrope_asm":
                cubes_match = rust["n_channels"] == py["total_data_cubes"]
                parity_ok = cubes_match
                parity_detail = f"cubes={rust['n_channels']}/{py['total_data_cubes']}"
            elif parser_used == "fplc_zip":
                cnt_match = rust["n_channels"] == py["decoded_curve_count"]
                fc = py.get("first_curve")
                rel = 0.0
                if fc and rust["channels"]:
                    rc0 = rust["channels"][0]
                    rel = abs(rc0["y_sum"] - fc["y_sum"]) / max(abs(fc["y_sum"]), 1e-12)
                parity_ok = cnt_match and rel < 1e-6
                parity_detail = f"curves={rust['n_channels']}/{py['decoded_curve_count']}, curve0_y_sum_rel_diff={rel:.2e}"
            elif parser_used == "mzml":
                pda_shapes = [c["pda_shape"] for c in rust["channels"] if c["has_pda"]]
                max_rel = 0.0
                rc_map = {c["id"]: c for c in rust["channels"]}
                for pc in py.get("chroms", []):
                    rc = rc_map.get(pc["id"])
                    if rc and pc["i_sum"] and abs(pc["i_sum"]) > 0:
                        rel = abs(rc["y_sum"] - pc["i_sum"]) / abs(pc["i_sum"])
                        max_rel = max(max_rel, rel)
                parity_ok = max_rel < 1e-4
                parity_detail = f"ch={rust['n_channels']}, max_i_sum_rel_diff={max_rel:.2e}" + (
                    f", 3D_PDA={pda_shapes[0]}" if pda_shapes else ""
                )
            else:
                parity_ok = rust["n_channels"] >= 1
                parity_detail = f"enc={py['encoding']}, ch={rust['n_channels']}, fr={rust['n_fractions']}, ev={rust['n_events']}"
        else:
            parity_ok = False
            parity_detail = rust.get("error") or py.get("error") or "failed"

        stat = by_family.setdefault(
            fam, {"total": 0, "rust_ok": 0, "parity_ok": 0, "panics": 0}
        )
        stat["total"] += 1
        if rust["parse_ok"]:
            stat["rust_ok"] += 1
        if parity_ok:
            stat["parity_ok"] += 1
        if rust["panicked"]:
            stat["panics"] += 1

        file_results.append(
            {
                "id": did,
                "family": fam,
                "license": ds["license"],
                "source": ds["source"],
                "size_bytes": ds["size_bytes"],
                "sha256": ds["sha256"],
                "rust_ok": rust["parse_ok"],
                "panicked": rust["panicked"],
                "n_channels": rust["n_channels"],
                "n_fractions": rust["n_fractions"],
                "n_events": rust["n_events"],
                "peak_count": rust["peak_count"],
                "pda_shapes": [c["pda_shape"] for c in rust["channels"] if c["has_pda"]],
                "rust_error": rust["error"],
                "parity_ok": parity_ok,
                "parity_detail": parity_detail,
            }
        )

    # 3. Synthetic + Real-Trace DSP Differential Oracles
    synthetic_dsp = run_synthetic_dsp_oracle(args.vv_bin, args.out_dir)
    real_trace_dsp = run_real_trace_dsp_oracle(args.vv_bin, args.cache_dir, args.out_dir)

    positive_files = [f for f in file_results if f["family"] != "edge_negative"]
    negative_files = [f for f in file_results if f["family"] == "edge_negative"]

    verdict = {
        "schema_version": "chromsmith-public-vv-verdict.v2",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "corpus_summary": {
            "total_files": len(file_results),
            "positive_chromatography_files": len(positive_files),
            "positive_passed": sum(1 for f in positive_files if f["rust_ok"]),
            "negative_edge_files": len(negative_files),
            "negative_rejected_cleanly": sum(1 for f in negative_files if f["parity_ok"]),
            "total_panics": total_panics,
            "total_nan_inf_violations": total_nan_issues,
            "total_corpus_mib": round(manifest["total_bytes"] / (1024 * 1024), 2),
            "parse_all_55_wall_seconds": round(parse_wall_s, 3),
            "child_peak_rss_mib": round(child_rss_kb / 1024.0, 2),
            "known_honest_codec_gaps": [
                {
                    "id": "mzml_pwiz_zstd",
                    "reason": "Zstandard mzML binaryDataArray compression (MS:1003780) is not yet implemented in upstream osi-ms-core; returns structured InvalidXml error with 0 panics.",
                },
                {
                    "id": "mzml_openms_indexed_2_broken",
                    "reason": "Intentionally empty <run></run> fixture with bogus indexListOffset; returns structured MissingRequiredSeries error with 0 panics.",
                },
                {
                    "id": "legacy_res_real_fplc",
                    "reason": "Authentic OLE2/CFB v3 container parsing is verified against olefile on test-ole-file.doc; real public instrument .res files found online are GPL-only so only strictly permissive clean-room fixtures are bundled.",
                },
            ],
        },
        "phase1_vs_phase2_by_family": {
            fam: {
                "phase1_before": PHASE1_BASELINE_BY_FAMILY.get(fam, {}),
                "phase2_after": stats,
            }
            for fam, stats in by_family.items()
        },
        "files": file_results,
        "synthetic_dsp_oracle": synthetic_dsp,
        "real_trace_dsp_oracle": real_trace_dsp,
    }

    args.verdict_out.parent.mkdir(parents=True, exist_ok=True)
    args.verdict_out.write_text(json.dumps(verdict, indent=2) + "\n", encoding="utf-8")

    print("=== CHROMSMITH PHASE 2 PUBLIC V&V SUMMARY ===")
    print(
        f"Positive files parsed: {verdict['corpus_summary']['positive_passed']}/{verdict['corpus_summary']['positive_chromatography_files']} "
        f"| Negative edge rejected cleanly: {verdict['corpus_summary']['negative_rejected_cleanly']}/{verdict['corpus_summary']['negative_edge_files']} "
        f"| Panics: {total_panics} | NaN/Inf: {total_nan_issues}"
    )
    print(
        f"Wall time (all 55 files, {verdict['corpus_summary']['total_corpus_mib']} MiB): "
        f"{parse_wall_s:.2f} s | Peak child RSS: {verdict['corpus_summary']['child_peak_rss_mib']:.1f} MiB"
    )
    for fam, stats in by_family.items():
        b = PHASE1_BASELINE_BY_FAMILY.get(fam, {})
        print(f"  {fam:15s}: before={b} -> after={stats}")
    print("\nReal-trace DSP oracle:")
    for r in real_trace_dsp:
        print(
            f"  {r['id']:35s}: pts={r['n_points']:4d} peaks={r['peak_count']:3d} "
            f"arPLS_nRMSE={r['arpls_nrmse_pct']:.4f}% top_area_rel_diff={r['top_peak_area_rel_diff_vs_scipy']}"
        )
    print(f"\nVerdict written to {args.verdict_out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
