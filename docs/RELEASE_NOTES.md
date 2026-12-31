## ChromSmith v0.2.0 — Analytical Suite, Sequence Batch, MS1/MS2 & Zstd mzML Release

> **Posture:** Research & Process-Development Use Only (Non-GMP Release).

### Highlights
- **Pure-Rust Zstandard `.mzML` Support (`MS:1003780..1003785`):** Added clean-room pure-Rust decoding via MIT `ruzstd v0.9.1` (`#![forbid(unsafe_code)]`) with byte-unshuffle (`MS:1003781`), multiline `<referenceableParamGroup>` support, self-closing `<binaryDataArray/>` handling, and decompression-bomb / ratio guards. Verified on `pwiz_zstd_io.mzML` (1,006 points) at **`0.00e+00`** max abs diff vs. Python `zstandard` + NumPy transpose.
- **MS1/MS2 Spectrum Inspection, Dynamic EIC & Exact-Mass ESI Adduct / HRMS Isotope Matching:** Streaming scan metadata listing, MS1/MS2 peak table and canvas (`MsSpectrumCanvas`), ppm-window dynamic EIC extraction, and exact-mass adduct / isotope-envelope matching (`osi-ms-core` `HrmsMatchReport`). Verified against `pyteomics` on `mzml_pwiz_small_1_1` (`14/14` MS1, `34/34` MS2, `19,914`-peak scan, EIC `0.0` rel. diff) and `mzml_zenodo_microalgae_lcms` (`904/904` MS1, `269/269` MS2, EIC `0.0` rel. diff).
- **Interactive Manual Peak & Baseline Editing:** Drag peak start/end boundaries, switch integration modes (`baseline`, `drop`, `tangent_skim`, `manual_baseline`), add/split/merge peaks, place manual baseline anchors, and persist non-destructive overrides with full undo/redo and Vector PDF 1.4 / SVG export.
- **Multi-Injection Sequence Batch Tables & `.chrommethod.json` Methods:** Evaluate standards, blanks, QC injections, and unknowns with heteroscedastic WLS calibration, dilution factors, carryover checks, reusable processing method files (hard-capped against untrusted CPU DoS), RFC-4180 CSV export, Vector PDF 1.4 batch reports, and a 6th built-in demo (`analytical_sequence_batch`, 12 injections).
- **Expanded Real-Data Validation & Benchmarks:**
  - **54 deduplicated strictly permissive public files** (`126.84 MiB`, 0 duplicate SHA-256) parsed in **`2.42 s`** (`138.6 MiB` peak RSS) with **0 panics** and **0 NaN/Inf**.
  - **48 / 49 (98.0%)** positive files parsed & numerically verified (**42 / 43 (97.7%)** authentic instrument exports, **6 / 6** open synthetic fixtures), **17 / 18** `.mzML`, **176 / 176** series verified (0 vacuous checks), **5 / 5** negative/edge rejections.
  - **100 / 100 PASS** on `CHROM-100` (`71.8 ms` release benchmark; `v0.2.0` scorecard in `docs/benchmarks/CHROM-100.json`).
  - Independent Python differential parity vs. SciPy / NumPy / `pybaselines`: `erfcx` **`6.15e-16`**, `eval_emg` **`1.21e-15`**, WLS `1/x²` ICH Q2(R2) $s_{b_0}$ LOD/LOQ **`<= 8.73e-16`**, real-trace top-peak areas **`<= 9.13e-16`**.
- **Hardened Security & Contract Parity:** Enforced strict `HrmsMatchReport` / `IsotopePeakMatch` Rust↔TS serde schema parity, `validate_baseline_method` hard caps (`MAX_BASELINE_ITER = 500`, `MAX_ROLLING_BALL_WINDOW = 50_000`), non-ISTD target checks, finite non-negative `nominal_conc_by_compound` validation, plus all `v0.1.0` SVG firewall, NetCDF-3, CFB, ZIP64, and async `xdg-portal` dialog protections.

### Known Limitations (Honest Scope)
- **`mzml_openms_indexed_2_broken`** is an intentionally empty `<run></run>` fixture with an invalid index offset; ChromSmith cleanly returns `ChromIoError::MissingRequiredSeries` with 0 panics.
- **Closed vendor binary formats** (`.raw`, `.wiff`, `.wiff2`, `.d`, `.lcd`, `.qgd`, `.ch`, `.baf`, `.tdf`) are intentionally refused without proprietary DLLs; convert to `.mzML` externally.
- **Real legacy OLE2 `.res` files** available publicly are GPL-only and excluded from the permissive V&V corpus; OLE2/CFB v3 container extraction is verified against `olefile` on a BSD-2-Clause fixture.
- **Installers are unsigned** in `v0.2.0`; macOS Gatekeeper / Windows SmartScreen warnings may appear until code-signing certificates are configured.

### SHA-256 Verification
Verify downloaded release binaries against `SHA256SUMS.txt` attached to the release.

---

## ChromSmith v0.1.0 — First Public Release Candidate

> **Posture:** Research & Process-Development Use Only (Non-GMP Release).

### Highlights
- **Pure-Rust Clean-Room Core (`edition = "2024"`, MIT, `#![forbid(unsafe_code)]`):** 6 workspace crates covering protein purification, chiral HPLC, biologics SEC stress overlays, heteroscedastic WLS calibration, 3D PDA/LC-MS, deterministic SVG (`osi.panel.svg/1`) & Vector PDF 1.4 rendering, and headless CLI.
- **Verified Against Real Public Chromatography Data:**
  - **54 deduplicated strictly permissive public files** (`126.84 MiB`, 0 duplicate SHA-256) parsed in `1.83 s` with **0 panics** and **0 NaN/Inf**.
  - **47 / 49 (95.9%)** positive files parsed & numerically verified (**41 / 43** authentic instrument exports, **6 / 6** open synthetic fixtures), **175 / 175** series verified (0 vacuous checks), **5 / 5** negative/edge containers cleanly rejected.
  - **100 / 100 PASS** on `CHROM-100` (`176.5 ms`).
  - Independent Python differential parity vs. SciPy / NumPy / `pybaselines`: `erfcx` **`6.15e-16`**, `eval_emg` **`1.21e-15`**, WLS `1/x²` ICH Q2(R2) $s_{b_0}$ LOD/LOQ **`<= 8.73e-16`**, real-trace top-peak areas **`<= 9.13e-16`**.
- **Security & Robustness Hardening (Multi-Round Security Verification):**
  - Strict XML/paint/entity allowlist SVG firewall (0 bypasses / 0 panics across 36 tracked adversarial XSS, CSS-escape, and multi-byte UTF-8 payloads in `render_and_engine_regressions.rs` and `CHROM-100` C099).
  - NetCDF-3 non-leading unlimited dim DoS & rank OOM guards; CFB DIFAT/directory-cycle/MiniFAT OOM guards; nested ZIP depth/ratio caps & ZIP64 EOCD64 parsing; `.chrom` JSON `payload_sha256` tamper checks.
  - Pre-read file-size OOM check, fail-closed `StrictOffline` default, and `--tools ""` + bounded concurrent `stderr` drain in AI Copilot subprocesses.
- **Desktop MVP & Release Engineering:**
  - Native Open (`⌘O`), Save `.chromz`/`.chrom` (`⌘S`), Vector PDF 1.4 / SVG export dialogs, Undo/Redo (`⌘Z` / `⇧⌘Z`), active-run metadata tagging (modality, blank, racemate), editable SEC MW standards & SEC integration windows.
  - Local OSI loopback companion server (`127.0.0.1:47871`: `/health`, `/manifest`, `/status`).
  - Cross-platform release workflow (macOS arm64/x64 `.dmg`, Windows x64 `Setup.exe`/`.msi`, Linux x64 `.deb`/`.AppImage`, and headless CLI including `manylinux_2_28`) plus GitHub Pages portal with interactive browser preview.

### Known Limitations (Honest Scope)
- **`MS:1003780` (Zstandard) `.mzML` compression** was not yet implemented in `v0.1.0` (resolved in `v0.2.0`).
- **Closed vendor binary formats** (`.raw`, `.wiff`, `.wiff2`, `.d`, `.lcd`, `.qgd`, `.ch`, `.baf`, `.tdf`) are intentionally refused without proprietary DLLs; convert to `.mzML` externally.
- **Real legacy OLE2 `.res` files** available publicly are GPL-only and excluded from the permissive V&V corpus; OLE2/CFB v3 container extraction is verified against `olefile` on a BSD-2-Clause fixture.
- **Installers are unsigned** in `v0.1.0`; macOS Gatekeeper / Windows SmartScreen warnings may appear until code-signing certificates are configured.

### SHA-256 Verification
Verify downloaded release binaries against `SHA256SUMS.txt` attached to the release.
