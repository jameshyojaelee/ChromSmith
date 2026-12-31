# Changelog

All notable changes to ChromSmith are documented in this file.

## [0.2.0] — 2026-12-31

### Added
- **Pure-Rust Zstandard `.mzML` codec (`MS:1003780..1003785`)** in `chrom-io/src/mzml_zstd.rs` powered by MIT `ruzstd v0.9.1` (`#![forbid(unsafe_code)]`), including byte-unshuffle decoding (`MS:1003781`), multiline `<referenceableParamGroup>` handling, self-closing `<binaryDataArray/>` passthrough, and cumulative decompression-bomb / ratio guards (`pwiz_zstd_io.mzML` verified at `0.00e+00` diff vs. Python `zstandard` + NumPy).
- **MS1/MS2 spectrum inspection, dynamic EIC & exact-mass ESI adduct / HRMS isotope matching** (`chrom-io`, CLI `ms-scans` / `ms-spectrum` / `extract-eic`, `MsSpectrumCanvas`, upgraded `PdaLcMsView`) verified against `pyteomics` (`mzml_pwiz_small_1_1` `14/14` MS1 / `34/34` MS2 / `19,914`-peak scan, `mzml_zenodo_microalgae_lcms` `904/904` MS1 / `269/269` MS2, dynamic EIC `0.0` rel. diff).
- **Interactive manual peak & baseline editing** (`chrom-model/src/edits.rs`, `chrom-dsp/src/integration.rs`, interactive `ChromCanvas` handles, add/split/merge peaks, manual baseline anchors, RT crosshair cursor, SVG/PDF rendering, and undo/redo integration).
- **Multi-injection sequence batch tables & reusable `.chrommethod.json` templates** (`chrom-dsp/src/sequence.rs`, CLI `sequence`, `SequenceBatchView`, Vector PDF 1.4 batch report, RFC-4180 CSV export, 6th deterministic wet-lab demo `analytical_sequence_batch` with 12 injections).
- **Desktop IPC & UI parity:** 5 studio workflows (`Purification`, `Analytical & Chiral`, `Sequence Batch`, `Biologics SEC`, `3D PDA & LC-MS`), multi-file open/batch import, and strict `HrmsMatchReport` / `IsotopePeakMatch` Rust↔TS serde contract parity.

### Security & Hardening
- Hard validation caps on untrusted `.chrommethod.json` and `compute_baseline()` (`MAX_BASELINE_ITER = 500`, `MAX_ROLLING_BALL_WINDOW = 50_000`, positive finite `lambda`/`tol`, `0 < p < 1`), non-ISTD target enforcement, and finite non-negative checks on `nominal_conc_by_compound`.
- Multiline XML `<referenceableParamGroup>` whitespace handling and self-closing `<binaryDataArray/>` preservation in the Zstd `.mzML` transcoder.

## [0.1.0] — 2026-12-30

### Added
- Pure-Rust clean-room chromatography engine (`chrom-model`, `chrom-io`, `chrom-dsp`, `chrom-render`, `chrom-engine`, `chrom-cli`) with `#![forbid(unsafe_code)]`, MIT license, and strict `deny.toml` license/vendor gate.
- Tauri v2 desktop application with 4 studio modes (`Protein Purification`, `Chiral & Analytical HPLC`, `Biologics SEC & Calibration`, `3D PDA & LC-MS`), 120 Hz Canvas2D rendering, 5 deterministic dirty wet-lab demos, and fail-closed `StrictOffline` AI Copilot drawer.
- Native Open/Save `.chromz`/`.chrom` and Vector PDF 1.4 / SVG export dialogs (`rfd`), Undo/Redo (`⌘Z` / `⇧⌘Z`), active-run metadata editor, editable SEC MW standards, and editable SEC HMW/Monomer/LMW integration windows.
- Local OSI loopback companion server (`127.0.0.1:47871`: `/health`, `/manifest`, `/status`).
- Public real-data V&V harness (`scripts/vv/*`) verifying 54 unique strictly permissive public files (`47/49` positive, `175/175` series, `5/5` negative rejections, `0` panics), 300-dpi benchmark figures, and `docs/PUBLIC_DATA_VALIDATION_REPORT.md`.
- Cross-platform GitHub Actions release workflow (`release.yml`), GitHub Pages portal (`pages.yml`, `docs/site/index.html`, `scripts/build_portal.mjs`), frontend unit tests (`pnpm test:ui`), User Guide, Format Spec, Third-Party Notices, `CITATION.cff`, `CONTRIBUTING.md`, and `SECURITY.md`.

### Security & Hardening
- Strict XML/paint/entity allowlist SVG firewall eliminating XSS, CSS backslash-escape exfiltration, HTML5 abrupt comment bypasses, infinite-loop DoS, and multi-byte UTF-8 char-boundary panics.
- NetCDF-3 rank, EOF, and non-leading unlimited-dimension DoS guards; CFB DIFAT/cycle/MiniFAT OOM guards; ZIP64 EOCD64, duplicate-entry, and cumulative nested-ZIP ratio guards; `.chrom` JSON `payload_sha256` verification.
- Exact ICH Q2(R2) WLS y-intercept SE $s_{b_0}$ LOD/LOQ formula, unit-aware PDA optical saturation guards (`AU` vs. raw detector counts), racemate RT matching across both tangent skim and perpendicular drop, and continuous pool-endpoint Beer–Lambert baselines.
