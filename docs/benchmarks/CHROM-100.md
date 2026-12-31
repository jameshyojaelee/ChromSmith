# CHROM-100 Analytical & Security Benchmark Report

- **Version:** `ChromSmith v0.1.0`
- **Posture:** Research & Process-Development Use Only (Non-GMP Release)
- **Overall Score:** **100/100 PASS** (0 failed)
- **Total Suite Latency:** `2064.48 ms`

## Category Scorecard

| Cat | Category | Pass / Total | Latency (ms) |
|---:|---|---:|---:|
| 1 | Purification ZIP/.res & Dynamic Flow Integral + Injection Auto-Zero | 10/10 | 512.725 |
| 2 | UV->Fraction Delay Volume, Pathlength/CV Hard-Refusal & Beer-Lambert Yield | 10/10 | 19.602 |
| 3 | SEC K_av Apparent Globular MW + Void/Delayed Clamps + A260/A280 Buffer Guards | 10/10 | 23.326 |
| 4 | Baselines (arPLS/AsLS/Blank) & Exponential Tangent Skim vs Perpendicular Drop | 10/10 | 14.945 |
| 5 | Overflow-Proof erfcx EMG Fitting & Pharmacopeia Conventions | 10/10 | 13.145 |
| 6 | Racemate-Verified Chiral %ee & QC Guardrails | 10/10 | 637.737 |
| 7 | Multi-Run Biologics SEC Stress Overlay & Total Area Recovery Frit-Loss Catch | 10/10 | 252.840 |
| 8 | 3D PDA Spectral Homogeneity, >1.2 AU Saturation Guard & WLS Calibration | 10/10 | 1.341 |
| 9 | ANDI-Chrom .cdf, Min-Max Pyramid, Vector SVG/PDF & OSI Handoffs | 10/10 | 310.314 |
| 10 | Decompression-Bomb, Truncated CFB/ZIP/CDF, NaN/Inf, Zero-Flow & Closed-Vendor Security | 10/10 | 160.141 |

## All 100 Cases

| ID | Cat | Status | Latency (us) | Case | Verification Detail |
|---|---:|---|---:|---|---|
| C001 | 1 | PASS | 149682 | PurificationZipArchive f64le 6-channel + fractions | parsed 61781 bytes, 6 curves, 48 fractions |
| C002 | 1 | PASS | 1512 | PurificationZipArchive f32le binary precision | max f32le roundtrip error = 1.96e-8 |
| C003 | 1 | PASS | 12 | Dynamic pressure-throttled flow integral V(t)=int F dt | throttled V(12) = 6.1000 mL vs naive 10.0 mL |
| C004 | 1 | PASS | 6 | Injection auto-zero maps t_inj -> 0.0 and pre-inj < 0 | V(t_inj)=0.0e0, V(0)=-2.00 mL |
| C005 | 1 | PASS | 1690 | Monotonic volume_to_time_min exact quadratic inversion | max round-trip error = 1.11e-16 min |
| C006 | 1 | PASS | 7 | TimeVolumeMap::with_injection_zero re-zeroing | re-zeroed cleanly from 1.0 to 4.0 min |
| C007 | 1 | PASS | 1090 | LegacyResCompound OLE2/CFB v3 parse & stream extraction | parsed 7168 byte CFB v3 .res archive |
| C008 | 1 | PASS | 210 | Tabular TSV multi-column + fraction annotation importer | auto-detected TSV delimiter, 3 channels, 2 fractions |
| C009 | 1 | PASS | 211 | AllotropeAsm JSON chromatogram reader | parsed Allotrope ASM datacube cleanly |
| C010 | 1 | PASS | 358305 | .chrom JSON & .chromz ZIP round-trip + SHA-256 tamper catch | .chromz size = 71932 bytes, SHA-256 verified |
| C011 | 2 | PASS | 5 | normalize_to_cv hard-refuses None column_volume_ml | hard-refused None CV (never defaulted to 1.0) |
| C012 | 2 | PASS | 2 | normalize_to_cv hard-refuses <= 0 column_volume_ml | hard-refused 0.0 mL CV |
| C013 | 2 | PASS | 4 | normalize_to_cv exact division by confirmed CV | 24 mL column normalized exactly to [0.0, 0.5, 1.0, 1.5] CV |
| C014 | 2 | PASS | 1837 | compute_pool_yield hard-refuses unconfirmed flow-cell pathlength | hard-refused missing pathlength (never defaulted to 10.0 mm) |
| C015 | 2 | PASS | 1718 | compute_pool_yield hard-refuses missing eps280 or MW | hard-refused missing eps280 and missing MW |
| C016 | 2 | PASS | 170 | Beer-Lambert exact analytical yield recovery (2.0 mm cell) | recovered 2.000000 mg vs 2.000000 mg exact |
| C017 | 2 | PASS | 4887 | Beer-Lambert pathlength scaling (2 mm vs 5 mm vs 10 mm) | m(2mm)=6.355 mg, m(5mm)=2.542 mg, m(10mm)=1.271 mg |
| C018 | 2 | PASS | 2811 | Interactive UV->Fraction delay shifts fraction UV windows | A1 UV start: 2.00 mL (0 delay) -> 1.55 mL (0.45 mL delay) |
| C019 | 2 | PASS | 2843 | Demo 1 monomer pool C1-C4 delay-compensated yield | C1-C4 yield = 6.36 mg (3.18 mg/mL in 2.0 mL) |
| C020 | 2 | PASS | 5325 | mAU unit scaling & >1.2 AU saturation warning in pool yield | mAU identity verified and >1.2 AU saturation warning emitted |
| C021 | 3 | PASS | 1888 | SEC K_av globular MW calibration + mandatory honest label | Apparent Globular MW (SEC-UV, Stokes-equivalent): 49.2 kDa (K_av=0.459, R2=1.0000) |
| C022 | 3 | PASS | 1820 | SEC hard-clamp K_av <= 0.02 -> VoidExcludedAggregate | K_av=0.010 clamped to VoidExcludedAggregate (MW=None) |
| C023 | 3 | PASS | 1775 | SEC hard-clamp negative K_av -> VoidExcludedAggregate | K_av=-0.030 clamped to VoidExcludedAggregate |
| C024 | 3 | PASS | 1762 | SEC hard-clamp K_av > 1.02 -> DelayedElutionMatrixInteraction | K_av=1.060 clamped to DelayedElutionMatrixInteraction (MW=None) |
| C025 | 3 | PASS | 1729 | SEC exact boundary K_av = 0.025 stays CalibratedGlobular | K_av=0.025 -> 969.9 kDa |
| C026 | 3 | PASS | 2968 | Demo 1 monomer A260/A280 ~0.54 (clean protein) | monomer A260/A280 = 0.540 (NA flag=false) |
| C027 | 3 | PASS | 2910 | Demo 1 void aggregate A260/A280 ~1.86 (NA flag true) | void aggregate A260/A280 = 1.859 (NA flag=true) |
| C028 | 3 | PASS | 2824 | A260/A280 subtracts asymmetric buffer baselines on BOTH channels | baseline-corrected ratio = 0.540 despite +0.25/+0.05 AU offset |
| C029 | 3 | PASS | 2815 | A260/A280 buffer interferent warnings (Imidazole, DTT, Triton, ATP) | emitted 4 explicit buffer interferent warnings |
| C030 | 3 | PASS | 2835 | Clean PBS buffer produces zero A260/A280 warnings on pure protein | 0 warnings on clean PBS pure monomer |
| C031 | 4 | PASS | 6866 | arPLS baseline recovers curved drift beneath multi-peak trace | arPLS curved baseline RMSE = 0.00296 AU |
| C032 | 4 | PASS | 3864 | Void-masked arPLS bridges cleanly across excipient artifact | void-masked arPLS max deviation = 0.00000 AU |
| C033 | 4 | PASS | 1526 | AsLS baseline removes linear drift beneath sharp peaks | AsLS baseline RMSE = 0.00111 AU |
| C034 | 4 | PASS | 147 | RollingBall baseline tracks broad hump under narrow peak | RollingBall at peak apex = 0.1002 AU (true hump 0.100) |
| C035 | 4 | PASS | 37 | subtract_blank interpolates mismatched-grid blank cleanly | exact mismatched-grid blank subtraction |
| C036 | 4 | PASS | 668 | 15:1 trailing rider: Exponential Tangent Skim vs Perp Drop | true=0.0625, skim=0.0613 (err 0.0012) vs perp=0.0928 (err 0.0303) |
| C037 | 4 | PASS | 628 | 50:1 trailing rider: Exponential Tangent Skim accuracy | true=0.0200, skim=0.0194 vs perp=0.0365 |
| C038 | 4 | PASS | 626 | 100:1 trace rider: Tangent Skim & total area conservation | 100:1 true=0.0100, skim=0.0097 vs perp=0.0196, area conservation diff=1.1e-16 |
| C039 | 4 | PASS | 474 | auto_tangent_skim=false still sets rider_skim_recommended=true | PerpDrop emitted rider_skim_recommended=true warning |
| C040 | 4 | PASS | 109 | Baseline-resolved peaks stay BaselineResolved with 0 skim warnings | 2 baseline-resolved peaks, 0 spurious skim triggers |
| C041 | 5 | PASS | 6 | erfcx(z) accuracy across [0, 50] to < 1e-13 | erfcx max abs error = 1.92e-15 |
| C042 | 5 | PASS | 3 | eval_emg overflow-proof at extreme Gaussian limit sigma/tau=1e5 | sigma/tau=1e5 EMG=9.973557 matches Gaussian=9.973557 (0 NaN/Inf) |
| C043 | 5 | PASS | 7 | eval_emg overflow-proof at extreme tailing & far tails | zero NaN/Inf across x in [-50, 1000] with tau/sigma=100 |
| C044 | 5 | PASS | 4477 | fit_emg_peak recovers asymmetric EMG params (R2 > 0.999) | R2=1.000000, area=1.8000 (true 1.8), tau=0.2200 (true 0.22) |
| C045 | 5 | PASS | 7592 | fit_emg_peak recovers nearly symmetric Gaussian peak | Gaussian-limit EMG fit R2=1.000000, area=1.0000 |
| C046 | 5 | PASS | 187 | USP <621> Harmonized N=5.54(tR/W0.5)^2 & explicit badge | N=2496.6 (exact 2497.7), badge verified |
| C047 | 5 | PASS | 199 | USP Legacy Tangent N=16(tR/Wb)^2 & Rs=2dt/(Wb1+Wb2) | USP Legacy Rs=2.496 (exact 2.500), N=2491.9 |
| C048 | 5 | PASS | 118 | Foley-Dorsey EMG N_FD=41.7(tR/W0.1)^2/(As+1.25) | N_FD=2510.4, As@10%=1.000 |
| C049 | 5 | PASS | 221 | Symmetric Gaussian yields T@5%~1.00, As@10%~1.00 & aligned N | Gaussian N: USP621=2497, Legacy=2492, FD=2510 |
| C050 | 5 | PASS | 335 | Tailing EMG peak has T@5%>1.3, As@10%>1.5 and N_FD < N_621 | T@5%=2.00, As@10%=2.65, N_621=1319 vs N_FD=462 |
| C051 | 6 | PASS | 57502 | Demo 2 chiral_rider_butterfly recovers 97.2% ee & certified=true | ee=97.30% (true 97.2%), Rs=2.61, certified=true |
| C052 | 6 | PASS | 54258 | Demo 2 proves Perp Drop errs > 2.5% ee while Tangent Skim recovers truth | Perp-drop=93.97% (err 3.23%) vs Skim=97.30% (err 0.10%) |
| C053 | 6 | PASS | 29581 | Missing racemate sets certified=false with warning | certified=false when racemate absent |
| C054 | 6 | PASS | 53018 | Racemate asymmetry > 2.0% (52:48) fails QC guardrail | 52:48 racemate (4.00% ee) blocked certification |
| C055 | 6 | PASS | 55723 | Borderline 50.5:49.5 (1.0% ee) racemate passes QC | racemate ee=1.00% passed certification |
| C056 | 6 | PASS | 87042 | Low resolution Rs < 1.5 blocks certification with warning | Rs=0.84 < 1.5 blocked certification |
| C057 | 6 | PASS | 54195 | Exact chiral identity er_major + er_minor = 100 & er_major - er_minor = ee | er and ee algebraic identities exact to 1e-12 |
| C058 | 6 | PASS | 195911 | Chiral convention switching propagates explicit badge | all 3 Pharmacopeia badges propagate cleanly |
| C059 | 6 | PASS | 16489 | Reversed elution order (minor first, major second) yields exact %ee | reversed enantiomers ee=80.01% (true 80.0%) |
| C060 | 6 | PASS | 34018 | 50:50 racemate analyzed as sample gives ~0% ee | 50:50 racemate ee=0.0000%, certified=true |
| C061 | 7 | PASS | 7 | Demo 3 T0 reference has 100% area recovery and >95% monomer | T0 Monomer=97.50%, HMW=1.50%, Recovery=100.0% |
| C062 | 7 | PASS | 2 | Demo 3 Run 6 catches 18% insoluble column-frit precipitation (<90%) | Run 6 Total Area Recovery = 82.00% vs T0 (frit-loss flag=true) |
| C063 | 7 | PASS | 19 | Demo 3 Runs 1-5 remain >= 90% recovery without false alarm | Runs 1-5 cleanly >= 90% recovery |
| C064 | 7 | PASS | 2 | Blank subtraction + excipient masking eliminates histidine/PS80 peak | T0 LMW = 1.00% (0.28 AU excipient cleanly masked) |
| C065 | 7 | PASS | 20 | Progressive HMW growth tracked from T0 through Day 21 | HMW trajectory: 1.5% -> 2.8% -> 4.8% -> 7.9% -> 11.5% |
| C066 | 7 | PASS | 5 | %HMW + %Monomer + %LMW == 100.0% across all 6 SEC runs | mass-balance sum == 100.0% across all 6 runs |
| C067 | 7 | PASS | 1 | SEC retention drift tracks progressive +0.04 min shift | Run 6 retention drift = +0.040 min vs T0 |
| C068 | 7 | PASS | 171060 | Custom recovery alert threshold (96%) catches Run 5 (95%) | Run 5 (95.0%) flagged under 96% threshold |
| C069 | 7 | PASS | 81723 | Excipient mask works even when formulation blank is omitted | Run 6 recovery without blank = 82.0% |
| C070 | 7 | PASS | 1 | Biological vs technical replicate IDs preserved across SEC overlay | lot-A/lot-B bio replicates & inj-01..06 tech IDs preserved |
| C071 | 8 | PASS | 327 | 3D PDA >1.2 AU saturation guard triggers on 1.45+ AU apex | max_abs=1.48 AU triggered saturation guard |
| C072 | 8 | PASS | 339 | 3D PDA catches co-eluting shifted-chromophore impurity | min_sim=0.8214, max_angle=34.78 deg -> impurity flagged |
| C073 | 8 | PASS | 302 | 3D PDA clean unsaturated reference peak passes homogeneity | clean peak min_sim=1.000000, max_abs=0.54 AU -> PASS |
| C074 | 8 | PASS | 301 | PDA carries honest label & permanent co-eluting isomer caveat | mandatory PDA label and permanent isomer caveat verified |
| C075 | 8 | PASS | 19 | 1/x^2 WLS beats OLS dramatically at low 0.5 ng/mL LOQ | 0.5 ng/mL LOQ abs rel err: 1/x^2=0.20% vs OLS=433.3% |
| C076 | 8 | PASS | 7 | 1/x WLS improves low-end accuracy over OLS | 1/x LOQ err=5.90% vs OLS=433.3% |
| C077 | 8 | PASS | 26 | ISTD response ratio compensates for +/-15% injection volume drift | ISTD ratio eliminated +/-15% injection volume drift (R2=1.000000) |
| C078 | 8 | PASS | 10 | ICH Q2(R2) exact LOQ/LOD = 10/3.3 ratio & finite positive values | LOD=0.0417 ng/mL, LOQ=0.1263 ng/mL (ratio=3.030303) |
| C079 | 8 | PASS | 6 | predict_concentration recovers unknown QC sample within <3% | predicted 25.138 ng/mL vs 25.000 ng/mL (0.55% err) |
| C080 | 8 | PASS | 4 | Calibration rejects <3 levels or non-positive concentrations | rejected <3 levels and conc=0 cleanly |
| C081 | 9 | PASS | 405 | AndiChromCdf NetCDF-3 CDF-1 (classic 32-bit) round-trip | CDF-1 parsed 1312 bytes, 200 pts, 1 peak |
| C082 | 9 | PASS | 283 | AndiChromCdf NetCDF-3 CDF-2 (64-bit offset) round-trip | CDF-2 (64-bit) parsed 1336 bytes cleanly |
| C083 | 9 | PASS | 2353 | NativeWave1MzmlAdapter parses zlib 64-bit & raw 32-bit mzML | parsed zlib-64bit TIC & raw-32bit EIC from mzML |
| C084 | 9 | PASS | 37612 | MinMaxPyramid lossless spike preservation over 200k points | 200k pts -> 784 viewport pts, exact max=9.99 & min=-0.42 preserved |
| C085 | 9 | PASS | 135721 | Semantic osi.panel.svg/1 layers + firewall pass for all 3 figure types | all 3 semantic SVGs (48181, 28454, 59499 bytes) passed firewall |
| C086 | 9 | PASS | 64954 | Deterministic pure-Rust Vector PDF 1.4 structural validity | 3 valid Vector PDF 1.4 documents (14929, 27876, 70880 bytes) |
| C087 | 9 | PASS | 1831 | OSI Handoff: import_pstash_construct preserves unconfirmed pathlength | pStash MW/eps280/sequenceId imported; pathlength stayed honestly None |
| C088 | 9 | PASS | 7868 | OSI Handoff v2: export_pixelogy_gel_manifest | Pixelogy handoff: 7 lanes, C1 est=44.0 ug/lane |
| C089 | 9 | PASS | 28935 | OSI Handoff v2: SigCurve kinetics & FigSmith panel envelopes | SigCurve & FigSmith osi-handoff-v2 envelopes verified |
| C090 | 9 | PASS | 30352 | ChromSession thread-safety, undo/redo & osi-app.v2 manifest | ChromSession undo/redo, 4-thread concurrency, and osi-app.v2.json verified |
| C091 | 10 | PASS | 159158 | ZIP decompression bomb rejected with DecompressionBomb | 4 MB high-ratio ZIP bomb blocked cleanly |
| C092 | 10 | PASS | 63 | ZIP path traversal (../../etc/passwd) rejected | ZIP path traversal '../../passwd' blocked |
| C093 | 10 | PASS | 23 | Truncated ZIP archive returns typed error (zero panic) | truncated ZIP rejected cleanly |
| C094 | 10 | PASS | 439 | OLE2/CFB cyclic FAT sector chain triggers CfbCycleDetected | CFB self-looping FAT cycle caught immediately without infinite loop |
| C095 | 10 | PASS | 73 | Truncated OLE2/CFB .res archive rejected safely | truncated CFB rejected cleanly |
| C096 | 10 | PASS | 141 | Truncated NetCDF-3 .cdf archive rejected safely | truncated ANDI-Chrom .cdf rejected cleanly |
| C097 | 10 | PASS | 85 | XML DTD/ENTITY bomb and excessive depth blocked | XML DTD/ENTITY and 80-deep nesting bombs blocked |
| C098 | 10 | PASS | 110 | NaN and Inf rejected in binary curves and CSV tables | NaN and Inf rejected with ChromIoError::NonFiniteData |
| C099 | 10 | PASS | 39 | Zero-flow profile rejected & SVG firewall blocks XSS/external images | ZeroFlow rejected and 3 SVG firewall XSS/image payloads blocked |
| C100 | 10 | PASS | 10 | ClosedVendorBridge detects .raw, .wiff, .wiff2, .d & magic header | all 4 closed vendor extensions + binary magic rejected with mzML guidance |
