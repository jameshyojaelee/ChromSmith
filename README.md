<div align="center">
  <img src="apps/desktop/src-tauri/icons/128x128@2x.png" alt="ChromSmith" width="88" height="88" />
  <h1>ChromSmith</h1>
  <p><strong>Open-source desktop &amp; CLI studio for protein purification, chiral HPLC, biologics SEC, and 3D PDA / LC-MS chromatography.</strong><br/>
  Pure-Rust clean-room analytical engine (<code>#![forbid(unsafe_code)]</code>), 120 Hz Canvas2D Studio, strict physical guardrails, and offline-first Open Science Infra handoffs.</p>

  <p>
    <img src="https://img.shields.io/badge/license-MIT-1f4e79?style=flat-square&labelColor=111318" alt="License: MIT" />
    <img src="https://img.shields.io/badge/copyleft-0%25%20GPL%2FLGPL%2FODbL-15803d?style=flat-square&labelColor=111318" alt="No GPL, LGPL, or ODbL code" />
    <img src="https://img.shields.io/badge/v0.2.0-Non--GMP%20RUO-b45309?style=flat-square&labelColor=111318" alt="v0.2.0 Research & Process-Development Use Only" />
    <img src="https://img.shields.io/badge/CHROM--100-100%2F100%20PASS-15803d?style=flat-square&labelColor=111318" alt="CHROM-100 100/100 PASS" />
  </p>
  <p>
    <sub><a href="docs/USER_GUIDE.md">User Guide</a> · <a href="docs/PUBLIC_DATA_VALIDATION_REPORT.md">Real-Data Validation</a> · <a href="docs/FORMAT_SPEC.md">Format Spec</a> · <a href="docs/RELEASE_NOTES.md">Release Notes</a> · <a href="https://github.com/jameshyojaelee/ChromSmith/releases">Releases</a></sub>
  </p>
</div>

> **Scientific Posture:** Research &amp; Process-Development Use Only (Non-GMP Release).

## Five Studio Workflows

1. **Protein Purification (IMAC / IEX / SEC):** Dynamic-flow volume integration ($V(t)=\int F(\tau)\,d\tau$), injection auto-zero, interactive UV&rarr;fraction delay slider, Beer&ndash;Lambert pool mass with **hard refusal** on unset flow-cell pathlength or column volume (never silently defaulting to `10 mm` or `1.0 mL`), baseline-subtracted $A_{260}/A_{280}$ with buffer-interferent advisories, and SEC $K_{av}$ apparent globular MW with void/delayed clamps and editable calibration standards.
2. **Chiral &amp; Analytical HPLC:** Interactive manual peak boundary dragging, add/split/merge peak editing, manual baseline anchors, racemate-verified `%ee`, `er`, and `Rs` with retention-time window matching, Butterfly mirror view, Exponential Tangent Skim vs. Perpendicular Drop comparison, overflow-proof `erfcx` EMG fitting, and explicit **USP &lt;621&gt; Harmonized**, **USP Legacy Tangent**, and **Foley&ndash;Dorsey EMG** method badges.
3. **Sequence Batch Tables:** Multi-injection sequence evaluation across standards, blanks, QC samples, and unknowns with reusable `.chrommethod.json` templates (hard-capped against untrusted CPU DoS), heteroscedastic WLS (`1/x`, `1/x²`, `OLS`, ISTD ratio) regression, dilution and carryover checks, RFC-4180 CSV export, and deterministic Vector PDF 1.4 batch reports.
4. **Biologics SEC &amp; Bioanalytical Calibration:** Multi-run thermal stress overlays with formulation blank subtraction, excipient masking, editable HMW/Monomer/LMW windows, `Total Area Recovery (% vs. T0)` column-frit precipitation catch, and heteroscedastic WLS (`1/x`, `1/x²`, `OLS`, ISTD ratio) regression with exact ICH Q2(R2) $s_{b_0}$ LOD/LOQ.
5. **3D PDA &amp; LC-MS:** Lazy-streaming indexed `.mzML` (`zlib`, `MS-Numpress`, pure-Rust Zstandard `MS:1003780..1003785`, `MS:1000804` 3D PDA) via public [`osi-ms-core`](https://github.com/jameshyojaelee/osi), fast MS1/MS2 scan inspection, ppm-window dynamic EIC extraction, exact-mass ESI adduct / HRMS isotope matching, unit-aware optical saturation guard (`>1.2 AU` triggered only on absorbance units, never raw detector counts), gradient-interpolated cosine similarity, and permanent co-eluting isomer caveats.

## Desktop Usability &amp; OSI Integration

- Native **Open (`⌘O` / `Ctrl+O`)**, **Save `.chromz`/`.chrom` (`⌘S` / `Ctrl+S`)**, **Vector PDF 1.4 / SVG Export**, and **Undo/Redo (`⌘Z` / `⇧⌘Z`)** with active-run modality, blank, and racemate tagging.
- Local companion loopback HTTP server on `127.0.0.1:47871` (`/health`, `/manifest`, `/status`, disable via `CHROMSMITH_DISABLE_LOOPBACK=1`), CLI port `:47872`, URI scheme `chromsmith://`, and schema-valid `osi-app.v2.json`.
- **OSI Handoff v2** export/import envelopes for **pStash** (construct MW/$\varepsilon_{280}$ without inventing pathlength), **Pixelogy** (SDS-PAGE gel lane concentrations), **SigCurve** (longitudinal SEC kinetics preserving biological vs. technical replicates), and **FigSmith** (firewall-verified `osi.panel.svg/1` panels).
- Optional **AI Copilot drawer** (local Ollama loopback or Claude CLI) initialized to **`StrictOffline` (`true`)** fail-closed mode by default.

## Supported File Formats

| Family | Mode | Details |
| :--- | :--- | :--- |
| `.chrom` / `.chromz` | Read &amp; Write | SHA-256 verified JSON &amp; portable ZIP archives with zip-bomb and path-traversal guards |
| `.mzML` (`<indexedmzML>`) | Streaming Read | `zlib`, `MS-Numpress`, pure-Rust Zstandard (`MS:1003780..1003785`), MS1/MS2 scan &amp; dynamic EIC extraction, `MS:1000804` 3D PDA, stale-index recovery |
| ANDI `.cdf` (NetCDF-3) | Read | ASTM E1947 (ANDI-Chrom) &amp; ASTM E1948 (ANDI-MS), CDF-1/CDF-2, unlimited dims, `scale_factor`/`add_offset` |
| Allotrope ASM `.json` | Read | Multi-document, multi-cube LC &amp; detector traversal (51/51 real cubes verified) |
| Modern FPLC `.zip` | Read | Multi-`<Chromatogram>` XML, `<EventCurves>`, nested ZIPs (depth &le; 2), `.NET` NRBF float decoding |
| CSV / TSV / ASCII | Read | UTF-16LE/BE &amp; UTF-8 BOM, 3-row ragged FPLC exports, EU decimal comma, `#`-headers, headerless numeric, stacked tidy runs |
| `.raw`, `.wiff`, `.wiff2`, `.d`, `.lcd`, `.qgd`, `.ch`, `.baf`, `.tdf` | Refused Cleanly | Zero proprietary DLLs; prints open-source `.mzML` conversion guidance |

## Validation Benchmarks

Verified against **54 deduplicated strictly permissive public files (`126.84 MiB`, 0 duplicate SHA-256, 0 panics, 0 NaN/Inf in 2.42 s, 138.6 MiB peak RSS)** with **0 vacuous checks (176/176 series numerically verified)** and **100/100 PASS** on `CHROM-100` (`71.8 ms`).

- **Positive files parsed &amp; verified:** **48 / 49 (98.0%)** — **42 / 43 (97.7%)** authentic instrument exports + **6 / 6** open synthetic fixtures; **5 / 5** negative/edge containers cleanly rejected.
- **100% oracle parity** on ANDI NetCDF-3 (`10/10`), Allotrope ASM (`5/5`, `51/51` cubes), modern FPLC `.zip` (`5/5`, `50/50` curves), and Instrument CSV/TSV (`11/11`, `24/24` channels), plus **17/18 `.mzML`** including pure-Rust Zstandard **`pwiz_zstd_io.mzML` (`0.00e+00` diff vs. Python `zstandard` + NumPy)**.
- **MS1/MS2 &amp; dynamic EIC oracle vs. `pyteomics`:** `mzml_pwiz_small_1_1` (`14/14` MS1, `34/34` MS2, `19,914`-peak scan, EIC `0.0` rel. diff) and `mzml_zenodo_microalgae_lcms` (`904/904` MS1, `269/269` MS2, EIC `0.0` rel. diff).
- **Sole remaining non-parse in corpus:** `mzml_openms_indexed_2_broken` (intentionally empty `<run/>` with invalid index offset), returning a structured error with 0 panics.
- **DSP differential parity vs. SciPy / NumPy / `pybaselines`:** `erfcx` **`6.15e-16`**, `eval_emg` **`1.21e-15`**, WLS `1/x²` slope **`0.0`** &amp; ICH Q2(R2) $s_{b_0}$ LOD/LOQ **`<= 8.73e-16`**, real-trace top-peak areas **`<= 9.13e-16`**.

<p align="center">
  <img src="docs/benchmarks/public_corpus_parse_parity.png" alt="ChromSmith public corpus parse parity across 54 unique permissive files" width="100%" />
</p>
<p align="center">
  <img src="docs/benchmarks/real_chromatograms_showcase.png" alt="Real public chromatography traces parsed and integrated end-to-end by ChromSmith" width="100%" />
</p>

See [`docs/PUBLIC_DATA_VALIDATION_REPORT.md`](docs/PUBLIC_DATA_VALIDATION_REPORT.md) and [`docs/benchmarks/CHROM-100.md`](docs/benchmarks/CHROM-100.md) for full tables and reproduction commands.

## Headless CLI Quickstart

```bash
cargo build --release -p chrom-cli --bin chromsmith
./target/release/chromsmith demo-list
./target/release/chromsmith pool-yield --demo his_sec_protein_purification
./target/release/chromsmith chiral-ee --demo chiral_rider_butterfly --convention usp621
./target/release/chromsmith sec-overlay --demo igg_sec_6run_stress
./target/release/chromsmith sequence --demo analytical_sequence_batch --csv batch.csv --pdf batch.pdf
./target/release/chromsmith ms-scans --file sample.mzML
./target/release/chromsmith ms-spectrum --file sample.mzML --scan 0
./target/release/chromsmith extract-eic --file sample.mzML --mz 810.4153 --ppm 25
./target/release/chromsmith export-svg --kind purification --output fig1a.svg --pdf fig1a.pdf
./target/release/chromsmith osi-manifest
```

## Build from Source

Requires Rust `1.96+` (`edition = "2024"`), Node `22+`, and pnpm `10+` (plus `libwebkit2gtk-4.1-dev libgtk-3-dev libayatana-appindicator3-dev librsvg2-dev` on Debian/Ubuntu Linux).

```bash
pnpm install
cargo test --workspace
cargo test -p chrom-cli --release --test chrom_100_benchmark -- --nocapture
cargo clippy --workspace --tests -- -D warnings
cargo deny check licenses bans sources
pnpm test:ui
pnpm --filter @chromsmith/desktop build
# Launch desktop app:
(cd apps/desktop && pnpm dlx @tauri-apps/cli@2 dev)
```

## Citation

See [`CITATION.cff`](CITATION.cff) for machine-readable metadata.

> Lee, J. H., &amp; ChromSmith Contributors. (2026). *ChromSmith* (v0.2.0) [Computer software]. Bio for Humanity / Open Science Infra. https://github.com/jameshyojaelee/ChromSmith

## License &amp; Clean-Room Notice

[MIT](LICENSE). See [`THIRD_PARTY_NOTICES.md`](THIRD_PARTY_NOTICES.md), [`.github/CONTRIBUTING.md`](.github/CONTRIBUTING.md), and [`.github/SECURITY.md`](.github/SECURITY.md).

<sub>ChromSmith is an independent clean-room open-source project and is not affiliated with, endorsed by, or sponsored by any commercial chromatography software or analytical instrument vendor.</sub>
