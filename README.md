# ChromSmith

**Standalone Open Science Infra sister application for Protein Purification, Analytical & Biologics HPLC, and LC-MS Chromatography.**

> **Posture:** Research & Process-Development Use Only (Non-GMP Release).

## Highlights
- **Pure-Rust Clean-Room Engine (`edition = "2024"`, MIT, `#![forbid(unsafe_code)]`)** with strict `deny.toml` license & dependency gate (zero GPL/LGPL/AGPL/ODbL, zero vendor DLLs).
- **OSI Integration:** Loopback ports `:47871` (Desktop) / `:47872` (CLI), URI `chromsmith://`, bundles `.chrom`/`.chromz`, discipline `"analysis"`, OSI Handoff v2 (`pStash`, `Pixelogy`, `SigCurve`, `FigSmith`).
- **Workspace Crates:**
  - `crates/chrom-model`: Immutable `ChromRun`, monotonic dynamic-flow `TimeVolumeMap` ($V(t)=\int F(\tau)\,d\tau$), honest `ColumnMetadata` (never defaulting missing CV or flow-cell pathlength), and SHA-256 verified `.chrom`/`.chromz` bundles.
  - `crates/chrom-io`: Guarded clean-room parsers for `PurificationZipArchive`, `LegacyResCompound` (OLE2/CFB with cycle detection), `AndiChromCdf` (NetCDF-3 CDF-1 & CDF-2), CSV/TSV, `AllotropeAsm`, `.mzML` adapter (`NativeWave1MzmlAdapter`), and `ClosedVendorBridge`.
  - `crates/chrom-dsp`: Injection zeroing & UV→fraction delay, Beer–Lambert pool yield, baseline-subtracted $A_{260}/A_{280}$ with buffer interferent guards, SEC $K_{av}$ apparent globular MW with void/delayed clamps, void-masked `arPLS`/AsLS/rolling-ball/blank baselines, Perpendicular Drop & Exponential Tangent Skim, overflow-proof `erfcx` EMG fitting, explicit Pharmacopeia method conventions (`USP <621> Harmonized`, `USP Legacy`, `Foley-Dorsey EMG`), racemate-verified Chiral `%ee`, multi-run Biologics SEC Stress Overlay with `Total Area Recovery (% vs. T0)` frit-loss catch, 3D PDA spectral homogeneity with `>1.2 AU` saturation guard, and WLS (`1/x`, `1/x^2`, OLS) ICH Q2(R2) calibration.
  - `crates/chrom-render`: Deterministic `osi.panel.svg/1` publication renderer with strict SVG firewall + pure-Rust Vector PDF 1.4 generator.
  - `crates/chrom-engine`: Thread-safe `ChromSession`, lossless power-of-2 `MinMaxPyramid`, 5 dirty wet-lab demo datasets, OSI Handoff v2 exporters, and `osi-app.v2.json` manifest.
  - `crates/chrom-cli`: Headless `chromsmith` CLI + **`CHROM-100`** 100-case analytical & security benchmark suite (`docs/benchmarks/CHROM-100.md`).
