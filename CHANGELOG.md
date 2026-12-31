# Changelog

All notable changes to ChromSmith are documented in this file.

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
