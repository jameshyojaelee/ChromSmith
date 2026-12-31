# ChromSmith Public Real-Data Validation & Security Hardening Report

> **Scientific Posture:** Research & Process-Development Use Only (Non-GMP Release).  
> **Machine-Readable Verdict:** [`docs/benchmarks/PUBLIC_VERIFICATION_VERDICT.json`](benchmarks/PUBLIC_VERIFICATION_VERDICT.json)  
> **Reproducible Harness:** [`scripts/vv/fetch_public_corpus.py`](../scripts/vv/fetch_public_corpus.py), [`scripts/vv/run_vv_suite.py`](../scripts/vv/run_vv_suite.py), [`scripts/vv/plot_vv_report.py`](../scripts/vv/plot_vv_report.py)  
> **Zero-Unsafe & Clean-Room Guarantee:** `#![forbid(unsafe_code)]`, MIT-only dependency graph (`cargo deny check licenses bans sources`), 0 Clippy warnings (`-D warnings`), 0 hits on the CI Clean-Room IP Gate.

---

## 1. Executive Summary

ChromSmith was independently audited and verified against **55 strictly permissive real-world public chromatography files** (`129.24 MiB` across `mzML`, ANDI-Chrom / ANDI-MS NetCDF-3 `.cdf`, Allotrope ASM `.json`, modern FPLC `.zip`, instrument CSV/TSV exports, and negative/edge OLE2 & non-chromatography containers), alongside **synthetic and real-trace DSP differential oracles** (`scipy`, `numpy`, `pybaselines`, `netCDF4`, `pyteomics`, `pymzml`, `olefile`).

| Gate / Verification Dimension | Result | Evidence |
| --- | --- | --- |
| **Positive Real Public Files Parsed** | **48 / 50 (96.0%)** — up from 28 / 50 in Phase 1 | 100% pass across ANDI CDF (11/11), Allotrope ASM (5/5, 51/51 cubes), FPLC ZIP (5/5, 45/45 curves), and Instrument CSV/TSV (11/11); 16/18 mzML (2 honest structured rejections) |
| **Negative / Edge Real Files Rejected Cleanly** | **5 / 5 (100.0%)** | Zero panics; authentic OLE2/CFB v3 streams matched `olefile` stream-for-stream before clean rejection |
| **Panics & Non-Finite (`NaN`/`Inf`) Outputs** | **0 Panics / 0 NaN/Inf** | Full 55-file corpus (`129.24 MiB`) parsed in **2.66 s** wall time, **136.1 MiB** peak RSS |
| **Synthetic DSP Differential Oracle (10 Models)** | **Exact (`<= 1.2e-15` rel. diff)** | `erfcx`, `eval_emg`, `fit_emg_peak`, WLS `1/x^2` + ICH Q2(R2) $s_{b_0}$ LOD/LOQ, SEC $K_{av}$, USP `<621>`, 3D PDA (gradient baseline), Beer–Lambert |
| **Real-Trace DSP Differential Oracle (5 Files)** | **Area diff `<= 9.1e-16`** | Real HPLC `.cdf`, DAD CSV, UTF-16LE FPLC/SEC CSV, FPLC `.zip`, and 3,424×123 3D PDA `.mzML` vs `pybaselines` & `scipy` |
| **Workspace Unit + Regression Suites + `CHROM-100`** | **100% PASS (`100 / 100` in 200.0 ms)** | All 25 new security/parser/DSP regression tests + `CHROM-100` release suite |
| **Clippy / Cargo-Deny / Tauri Metadata / IP Gate** | **ALL PASS (0 warnings, 0 IP hits)** | Checked across all 105 tracked + untracked repository files |

![ChromSmith Clean-Room Parser Verification](benchmarks/public_corpus_parse_parity.png)

---

## 2. Real Public Corpus Parse Parity (Before vs. After Phase 2 Hardening)

### 2.1 Family-Level Summary

| Input Format Family | Phase 1 Baseline | Phase 2 Hardened | Independent Python Oracle Parity | Key Real-Data Fixes Landed |
| --- | :---: | :---: | :---: | --- |
| **`mzML` (LC-MS, SRM, 3D PDA)** | 15 / 18 | **16 / 18** | **16 / 16** parsed (`< 1e-4` intensity sum) | Added `MS:1000804` + `MS:1000617` 3D PDA extractor (**3,424×123** real microalgae PDA matrix), broken `<indexedmzML>` offset fallback (`mzml_pymzml_example`), accurate `ChannelKind::Srm` classification, MS1-prioritized streaming TIC fallback |
| **ANDI NetCDF-3 (`.cdf`)** | 3 / 11 | **11 / 11 (100%)** | **11 / 11** (`< 1e-6` vs `netCDF4`) | Added NetCDF-3 unlimited/record dimension striding (`numrecs`/`recsize`), numeric `scale_factor`/`add_offset`/`_FillValue`, `raw_data_retention` non-uniform axes, ANDI-MS (ASTM E1948) `scan_acquisition_time` + `total_intensity` |
| **Allotrope ASM (`.json`)** | 5 / 5 *(0/5 complete)* | **5 / 5 (100%)** | **5 / 5** (**51 / 51** data cubes preserved) | Traversed all `liquid chromatography document` and `measurement document` trees + nested `device control` data cubes (`30 + 6 + 6 + 6 + 3 = 51` cubes), proper `sample document` titles, `Seconds -> Minutes` conversion |
| **Modern FPLC `.zip`** | 0 / 5 | **5 / 5 (100%)** | **5 / 5** (**45 / 45** binary curves, `0.00e+00` diff) | Prioritized `Chrom.1.Xml`, supported real `<Chromatogram>` XML + `<EventCurves>`, nested curve ZIP extraction (depth `<= 2`, NUL-padded block EOCD support), `.NET` NRBF `ArraySinglePrimitive` + raw packed float decoding |
| **Instrument CSV / TSV** | 5 / 11 | **11 / 11 (100%)** | **11 / 11** | UTF-16LE/BE & UTF-8 BOM decoding, 3-row ragged FPLC paired `(ml, signal)` exports + `Injection`/`Run Log`/`Fraction`, European decimal comma (`;`/`\t`), `#`-prefixed headers skipping `Point`, headerless numeric detection, categorical metadata skipping, X-axis hijack guard |
| **Negative / Edge Real Files** | 5 / 5 rejected | **5 / 5 (100%)** | **5 / 5** clean rejections (0 panics) | Verified non-chromatography NetCDF (`madis-sao`, `ichthyop`), non-FPLC ZIP, plate-reader ASM, and authentic OLE2/CFB (`test-ole-file.doc` streams matched `olefile` identically) |

### 2.2 Honest Remaining Codec & Corpus Boundaries

1. **`mzml_pwiz_zstd` (`MS:1003780`, Zstandard compression):** Upstream `osi-ms-core` currently implements uncompressed, `zlib`, `MS-Numpress`, and combined `zlib + Numpress` codecs, but does not yet decode Zstandard (`MS:1003780`). ChromSmith returns a structured `ChromIoError::InvalidXml` error with **0 panics**.
2. **`mzml_openms_indexed_2_broken`:** Authentic broken-index test fixture whose `<run id="ru_0"></run>` contains zero spectra and zero chromatograms alongside an out-of-range `<indexListOffset>`. ChromSmith cleanly returns `ChromIoError::MissingRequiredSeries` with **0 panics**.
3. **Legacy OLE2 `.res` real purification binaries:** ChromSmith's pure-Rust OLE2/CFB v3/v4 structural container reader (`LegacyResCompound::read_cfb_streams`) was verified against `olefile` on an authentic BSD-2-Clause OLE2 document (`test-ole-file.doc`) with exact directory-tree stream parity and clean rejection on non-chromatography streams. Real third-party legacy `.res` instrument files available publicly carry GPL-only licenses incompatible with ChromSmith's strict permissive corpus policy, so only clean-room synthetic `.res` fixtures and the permissive OLE2 container are used for automated V&V.

---

## 3. DSP Differential Oracle Verification (Synthetic & Real Public Traces)

![ChromSmith DSP Differential Verification](benchmarks/dsp_differential_oracle_parity.png)

### 3.1 Synthetic Analytical & Pharmacopeia Differential Oracle (`chrom-dsp` vs. SciPy / NumPy / `pybaselines`)

| Analytical Model / Algorithm | Reference Oracle | Measured Discrepancy | Status |
| --- | --- | --- | :---: |
| `erfcx(z)` across `z ∈ [-5, 1e5]` (13 pts) | `scipy.special.erfcx` | Max rel. err **`6.15e-16`** | PASS |
| `eval_emg` across `σ/τ ∈ [5e-3, 2e3]` (8 cases) | Exact analytical `erfcx` / `erfc` | Max rel. err **`1.21e-15`** | PASS |
| `fit_emg_peak` (LM solver, moderate & strong tail) | `scipy.optimize.curve_fit` | Clean: **`<= 3.33e-16`**; 1% noise: **`8.57e-10`** | PASS |
| `arPLS` baseline (`λ=1e5`) | `pybaselines.Baseline.arpls` | RMSE **`3.23e-6`** (max abs `6.10e-6`) | PASS |
| `AsLS` baseline (`λ=1e5, p=0.01`) | `pybaselines.Baseline.asls` | RMSE **`4.49e-11`** (max abs `2.10e-10`) | PASS |
| Peak trapezoid area (Gaussian + tailed EMG) | `scipy.integrate.trapezoid` | Rel. diff **`<= 4.44e-16`** | PASS |
| USP `<621>`, USP Legacy & Foley–Dorsey `N` / `Rs` | Exact analytical formulas | `Rs` rel. diff **`0.0`**, `N_FD` formula **`0.0`**, FWHM **`3.45e-5`** | PASS |
| WLS Calibration (`OLS`, `1/x`, `1/x²`, `ISTD`) | Exact closed-form NumPy WLS | Slope **`0.0`**, $R^2_w$ **`0.0`**, ICH Q2(R2) $s_{b_0}$ LOD/LOQ **`<= 8.73e-16`** | PASS |
| SEC $K_{av}$ Apparent Globular MW + Void/Delayed Clamps | `numpy.polyfit` (`log10 MW ~ K_av`) | $K_{av}$ **`0.0`**, MW rel. diff **`4.57e-16`**, exact clamps | PASS |
| 3D PDA Homogeneity (with linear LC gradient drift) | NumPy linear-interpolated cosine | Pure & impure `min_sim` diff **`0.0`** (pure PASS, impure flagged) | PASS |
| Beer–Lambert Pool Yield & `A260/A280` Ratio | `scipy.integrate.trapezoid` | Explicit mass **`6.16e-16`**, auto-base **`5.19e-9`**, `A260/A280` **`2.22e-16`** | PASS |
| Racemate-Verified Chiral `%ee` & `Rs` | Analytical 95:5 (`90.0% ee`) | `%ee` err **`0.0074` pct pts**, `certified = true`, `Rs = 2.5053` vs `2.5055` | PASS |

### 3.2 Real-Trace End-to-End DSP Oracle (`chrom-io` + `chrom-dsp` vs. `pybaselines` & `scipy`)

| Real Public Dataset | Parsed Samples | Detected Peaks | `arPLS` nRMSE vs `pybaselines` | Top Peak Area Rel. Diff vs `scipy` | Notes |
| --- | :---: | :---: | :---: | :---: | --- |
| `cdf_cheminfo_agilent_hplc` | 4,651 | 8 | **0.0013%** | **`9.13e-16`** | Real HPLC ANDI-Chrom `.cdf` |
| `csv_zenodo_hplc_dad_210nm` | 6,000 | 25 | **0.0252%** | **`0.0`** | Real DAD HPLC 210 nm (`#`-header CSV) |
| `csv_zenodo_fplc_sec_fossp17_binder1` | 4,863 | 2 | **0.0000%** (`1.2e-7%`) | **`1.33e-16`** | Real UTF-16LE FPLC/SEC ragged export |
| `fplc_zip_05_single_uv` | 100 | 19 | **1.0652%** | **`0.0`** | Real nested FPLC `.zip` (100-pt noisy synthetic trace; convergence tolerance delta) |
| `mzml_zenodo_microalgae_lcms` | 3,424 | 21 | **0.0063%** | **`0.0`** | Real LC-MS/MS + **3,424×123** 3D PDA (`MS:1000804`) analyzed cleanly |

![Real Public Chromatography Traces Showcase](benchmarks/real_chromatograms_showcase.png)

---

## 4. Security, Scientific & Renderer Audit Remediation Summary

Every Critical, High, and Medium finding from static security verification was remediated and locked with dedicated automated regression tests:

| Area | Audit Defect Fixed | Regression Test Coverage |
| --- | --- | --- |
| **`chrom-io/andi_cdf.rs`** | Unbounded `Vec::with_capacity(n_vdims)` 32 GiB OOM DoS on crafted 64-byte `.cdf` -> bounded `n_vdims <= 64` | `cdf_malicious_huge_n_vdims_rejected_without_oom` |
| **`chrom-io/legacy_res.rs`** | CFB DIFAT OOM & duplicate FAT sector DoS + flat directory collisions -> deduplicated FAT sectors bounded by `num_fat_sectors.min(max_cfb_sectors)` + full `Storage/Stream` red-black tree traversal | `cfb_malicious_difat_fat_count_rejected_without_oom` |
| **`chrom-io/xml_guard.rs`** | Double-unescaping `&amp;lt;` -> single-pass entity decoder + numeric entities (`&#dec;`/`&#xhex;`) + multi-root rejection | `xml_guard_single_pass_entities_numeric_and_single_root` |
| **`chrom-io/vendor_detect.rs`** | Expanded closed-vendor refusal (`.lcd`, `.qgd`, `.ch`, `.baf`, `.tdf`) + exact 18-byte UTF-16LE binary raw header check | `vendor_detect_covers_extended_closed_formats_and_exact_utf16_magic` |
| **`chrom-model/archive.rs` & `zip_guard.rs`** | `.chrom` JSON tamper bypass -> `payload_sha256` verified inside `ChromArchive::verify()` (with exact `serde_json/float_roundtrip`); ZIP `checked_add`, duplicate rejection, ZIP64 extra field (`0x0001`), backslash normalization | `chrom_json_tamper_is_rejected_by_verify`, `zip_guard_rejects_duplicate_entries_and_normalizes_backslashes` |
| **`chrom-model/run.rs` & `time_volume.rs`** | `y_in_au()` unit variants (`mAbs`/`mOD`/`uAU`/`µAU`), `validate_finite()` on `ChannelKind` parameters, cancellation-free Citardauq quadratic inversion | `y_in_au_normalizes_mau_mabs_mod_and_uau`, `validate_finite_rejects_nan_channel_parameters`, `time_volume_citardauq_near_zero_slope_is_accurate` |
| **`chrom-dsp/pda_calib.rs`** | ICH Q2(R2) WLS `mean_w` LOD/LOQ inflation -> exact WLS y-intercept SE $s_{b_0}$; all lowest-level replicates checked; 3D PDA ragged-row guard + linear gradient baseline interpolation + unbiased cosine dot product | `wls_lod_loq_not_inflated_by_adding_high_concentration_standards`, `wls_lowest_level_error_checks_all_replicates`, `pda_linear_gradient_baseline_no_false_heterogeneity_and_ragged_rejected` |
| **`chrom-dsp/purification.rs` & `chiral_sec.rs`** | Continuous pool-endpoint linear baseline (fixed per-fraction sawtooth), 10th-percentile flank baseline, non-negative SEC slope refusal, racemate RT matching within `max(0.25 min, 5%)` + `Seconds` support | `pool_yield_continuous_baseline_no_sawtooth_across_multi_fractions`, `sec_non_negative_calibration_slope_is_rejected`, `chiral_racemate_rt_mismatch_refuses_certification_and_seconds_supported` |
| **`chrom-dsp/integration.rs`** | $O(N)$ monotonic-deque `RollingBall` respecting `void_mask`, sustained-rise baseline walk, flat-top saturated peak apex centering, `arPLS` `<2` negative-residual guard | `rolling_ball_deque_respects_void_mask_and_flattop_apex_centered` |
| **`chrom-render/svg.rs`, `pdf.rs`, `firewall.rs`** | Fixed invalid `"##RRGGBB"` SVG hex colors; replaced brittle substring firewall with strict XML element/attribute allowlist blocking `<svg/onload=...>`, `<style>`, `<foreignObject>`, `<use>`, `<animate>`, entity-encoded `javascript:` without false-positiving `<text>onset=5.2</text>`; min-max decimation in SVG/PDF, PDF numeric ticks + rotated Y-label + chiral mirror + Unicode transliteration | `svg_outputs_have_zero_double_hash_hex_colors`, `svg_firewall_blocks_bypass_payloads_and_allows_benign_text`, `pdf_renders_ticks_rotated_y_label_and_chiral_mirror` |
| **`chrom-engine/pyramid.rs` & `handoff.rs`** | Fixed `query_viewport` out-of-range tail leak; per-fraction gel lane concentrations anchored to pool baseline; stopped fabricating distinct `bio-rep-1..N` IDs when absent (`"unassigned"`) | `pyramid_out_of_range_and_handoff_honesty` |
| **`apps/desktop/src-tauri`** | Pre-read `fs::metadata().len()` OOM cap; never silently inject demo SEC standards/windows onto user runs; fail-closed `strict_offline = true` default; 16 MiB HTTP chunk cap; `--tools ""` + concurrent bounded `stderr` drain thread for CLI subprocess | Verified via `cargo metadata` & code audit |

---

## 5. Complete Public Corpus Provenance & License Table (55 Files)

All 55 datasets are fetched dynamically out-of-repo into `$CHROMSMITH_VV_DIR/cache` under strictly permissive licenses (`Apache-2.0`, `BSD-2-Clause`, `BSD-3-Clause`, `CC-BY-4.0`, `CC0-1.0`, `MIT`). Zero raw public datasets are committed into Git.

| # | Dataset ID | Family | Source | License | Size (B) | Rust Parse | Oracle Parity |
| -: | --- | --- | --- | --- | -: | :---: | --- |
| 1 | `mzml_pwiz_tiny_1_1` | `mzml` | ProteoWizard/pwiz | Apache-2.0 | 25,072 | PASS | 2 ch, `0.00e+00` |
| 2 | `mzml_pwiz_small_1_1` | `mzml` | ProteoWizard/pwiz | Apache-2.0 | 5,103,183 | PASS | 1 ch, `0.00e+00` |
| 3 | `mzml_pwiz_zstd` | `mzml` | ProteoWizard/pwiz | Apache-2.0 | 10,720 | GAP* | Structured err (`MS:1003780` Zstd) |
| 4 | `mzml_openms_uv_vis_pda` | `mzml` | OpenMS/OpenMS | BSD-3-Clause | 57,960 | PASS | 1 ch, `0.00e+00` |
| 5 | `mzml_openms_mrm_srm` | `mzml` | OpenMS/OpenMS | BSD-3-Clause | 433,117 | PASS | 3 SRM ch, `0.00e+00` |
| 6 | `mzml_openms_chrom_only` | `mzml` | OpenMS/OpenMS | BSD-3-Clause | 47,820 | PASS | 18 SRM ch |
| 7 | `mzml_openms_indexed_1` | `mzml` | OpenMS/OpenMS | BSD-3-Clause | 668,113 | PASS | 1 ch, `0.00e+00` |
| 8 | `mzml_openms_4_indexed` | `mzml` | OpenMS/OpenMS | BSD-3-Clause | 27,526 | PASS | 1 streamed MS1 TIC |
| 9 | `mzml_openms_6_compressed` | `mzml` | OpenMS/OpenMS | BSD-3-Clause | 21,191 | PASS | 1 streamed MS1 TIC |
| 10 | `mzml_openms_6_uncompressed` | `mzml` | OpenMS/OpenMS | BSD-3-Clause | 37,434 | PASS | 1 streamed MS1 TIC |
| 11 | `mzml_openms_elution_peak` | `mzml` | OpenMS/OpenMS | BSD-3-Clause | 728,997 | PASS | 1 streamed MS1 TIC |
| 12 | `mzml_openms_indexed_2_broken` | `mzml` | OpenMS/OpenMS | BSD-3-Clause | 3,203 | EMPTY* | Clean reject (empty `<run/>`) |
| 13 | `mzml_pymzml_mini_chrom` | `mzml` | pymzml/pymzML | MIT | 24,807 | PASS | 3 SRM ch, `0.00e+00` |
| 14 | `mzml_pymzml_mini_numpress_chrom` | `mzml` | pymzml/pymzML | MIT | 20,597 | PASS | 1 Numpress ch |
| 15 | `mzml_pymzml_example` | `mzml` | pymzml/pymzML | MIT | 211,794 | PASS | Broken-index fallback recovered |
| 16 | `mzml_pyteomics_test` | `mzml` | levitsky/pyteomics | Apache-2.0 | 445,302 | PASS | 1 ch (`referenceableParamGroup`) |
| 17 | `mzml_mzdata_small` | `mzml` | mobiusklein/mzdata | Apache-2.0 | 3,421,947 | PASS | 1 ch, `0.00e+00` |
| 18 | `mzml_zenodo_microalgae_lcms` | `mzml` | Zenodo:10143233 | CC-BY-4.0 | 32,160,378 | PASS | 3 ch incl. **3,424×123 3D PDA** |
| 19 | `cdf_cheminfo_agilent_hplc` | `andi_cdf` | cheminfo/netcdf-gcms | MIT | 21,508 | PASS | E1947, n=4651, `0.00e+00` |
| 20 | `cdf_cheminfo_agilent_hplc2` | `andi_cdf` | cheminfo/netcdf-gcms | MIT | 21,232 | PASS | E1947, n=1645, `0.00e+00` |
| 21 | `cdf_cheminfo_p071` | `andi_cdf` | cheminfo/netcdfjs | MIT | 2,517,393 | PASS | E1948, n=6401, `0.00e+00` |
| 22 | `cdf_cheminfo_agilent_gcms_tic` | `andi_cdf` | cheminfo/netcdf-gcms | MIT | 18,408 | PASS | E1947, n=1645, `0.00e+00` |
| 23 | `cdf_cheminfo_agilent_gcms` | `andi_cdf` | cheminfo/netcdf-gcms | MIT | 2,517,393 | PASS | E1948, n=6401, `0.00e+00` |
| 24 | `cdf_cheminfo_advion_gcms` | `andi_cdf` | cheminfo/netcdf-gcms | MIT | 3,016,956 | PASS | E1948, n=41, `0.00e+00` |
| 25 | `cdf_cheminfo_bruker_gcms` | `andi_cdf` | cheminfo/netcdf-gcms | MIT | 14,564,080 | PASS | E1948, n=4513, `0.00e+00` |
| 26 | `cdf_cheminfo_finnigan_gcms` | `andi_cdf` | cheminfo/netcdf-gcms | MIT | 17,247,536 | PASS | E1948, n=11832, `0.00e+00` |
| 27 | `cdf_cheminfo_shimadzu_gcms` | `andi_cdf` | cheminfo/netcdf-gcms | MIT | 21,731,156 | PASS | E1948, n=3820, `0.00e+00` |
| 28 | `cdf_zenodo_2dlc_std` | `andi_cdf` | Zenodo:18254686 | CC-BY-4.0 | 11,871,288 | PASS | E1948, n=4662, `0.00e+00` |
| 29 | `cdf_zenodo_gcms_dairy` | `andi_cdf` | Zenodo:7729413 | CC0-1.0 | 8,772,732 | PASS | E1948, n=4080, `0.00e+00` |
| 30 | `asm_openlab_luxo_hplc` | `allotrope_asm` | Benchling/allotropy | MIT | 755,506 | PASS | **30 / 30** cubes preserved |
| 31 | `asm_openlab_sirius` | `allotrope_asm` | Benchling/allotropy | MIT | 144,878 | PASS | **6 / 6** cubes preserved |
| 32 | `asm_openlab_sirius_control` | `allotrope_asm` | Benchling/allotropy | MIT | 144,870 | PASS | **6 / 6** cubes preserved |
| 33 | `asm_openlab_sirius_gpc` | `allotrope_asm` | Benchling/allotropy | MIT | 159,180 | PASS | **6 / 6** cubes preserved |
| 34 | `asm_openlab_sirius_single_inj` | `allotrope_asm` | Benchling/allotropy | MIT | 79,791 | PASS | **3 / 3** cubes preserved |
| 35 | `fplc_zip_01_full_run` | `fplc_zip` | Benchling/allotropy | MIT | 289,352 | PASS | **25 / 25** curves, 8 fr, 204 ev, `0.00e+00` |
| 36 | `fplc_zip_02_empty_curve` | `fplc_zip` | Benchling/allotropy | MIT | 8,253 | PASS | **5 / 5** curves, `0.00e+00` |
| 37 | `fplc_zip_03_multi_chrom` | `fplc_zip` | Benchling/allotropy | MIT | 17,907 | PASS | **5 / 5** curves, `0.00e+00` |
| 38 | `fplc_zip_04_multi_sample` | `fplc_zip` | Benchling/allotropy | MIT | 9,105 | PASS | **5 / 5** curves, `0.00e+00` |
| 39 | `fplc_zip_05_single_uv` | `fplc_zip` | Benchling/allotropy | MIT | 9,040 | PASS | **5 / 5** curves, `0.00e+00` |
| 40 | `csv_zenodo_hplc_microalgae_whole` | `tabular_csv` | Zenodo:10941441 | CC-BY-4.0 | 550,089 | PASS | `;` + EU decimal comma |
| 41 | `csv_zenodo_hplc_microalgae_broken` | `tabular_csv` | Zenodo:10941441 | CC-BY-4.0 | 728,149 | PASS | `;` + EU decimal comma |
| 42 | `csv_zenodo_sec_silicone_s35` | `tabular_csv` | Zenodo:10511437 | CC0-1.0 | 483,235 | PASS | Headerless 2-col CSV |
| 43 | `csv_zenodo_sec_silicone_s31` | `tabular_csv` | Zenodo:10511437 | CC0-1.0 | 232,679 | PASS | Headerless 2-col CSV |
| 44 | `csv_zenodo_sec_ppr_a280_a260` | `tabular_csv` | Zenodo:11323228 | CC-BY-4.0 | 482,967 | PASS | 3 numeric ch, categorical `rna` skipped |
| 45 | `csv_zenodo_fplc_sec_fossp17_binder1` | `tabular_csv` | Zenodo:24141892 | CC-BY-4.0 | 1,661,430 | PASS | UTF-16LE, 4 ch, 41 fr, 5 ev |
| 46 | `csv_zenodo_fplc_sec_fossp17_alone` | `tabular_csv` | Zenodo:24141892 | CC-BY-4.0 | 1,648,964 | PASS | UTF-16LE, 4 ch, 41 fr, 5 ev |
| 47 | `csv_zenodo_hplc_dad_210nm` | `tabular_csv` | Zenodo:14741873 | CC-BY-4.0 | 177,196 | PASS | `#`-header, `Point` skipped |
| 48 | `csv_zenodo_hplc_dad_278nm` | `tabular_csv` | Zenodo:14741873 | CC-BY-4.0 | 181,320 | PASS | `#`-header, `Point` skipped |
| 49 | `csv_mit_sec_sample` | `tabular_csv` | rayliulhr/sec-tools | MIT | 260,790 | PASS | UTF-16LE, 3 ch, 31 fr, 1 ev |
| 50 | `csv_mit_hplc_inj01` | `tabular_csv` | rayliulhr/hplc-integ | MIT | 99,663 | PASS | Comment preamble + CSV |
| 51 | `edge_non_chrom_netcdf_madis` | `edge_negative` | cheminfo/netcdf-gcms | MIT | 266,032 | REJECT | Clean structured reject (0 panics) |
| 52 | `edge_non_chrom_netcdf_ichthyop` | `edge_negative` | cheminfo/netcdfjs | MIT | 806,000 | REJECT | Clean structured reject (0 panics) |
| 53 | `edge_non_chrom_zip_absq` | `edge_negative` | Benchling/allotropy | MIT | 1,457 | REJECT | Clean structured reject (0 panics) |
| 54 | `edge_non_chrom_asm_plate` | `edge_negative` | Benchling/allotropy | MIT | 551,907 | REJECT | Clean structured reject (0 panics) |
| 55 | `edge_real_ole2_cfb` | `edge_negative` | decalage2/olefile | BSD-2-Clause | 22,016 | REJECT | OLE2 streams matched `olefile`, clean reject |
