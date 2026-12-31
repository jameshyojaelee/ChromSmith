# ChromSmith User Guide (`v0.1.0`)

> **Posture:** Research & Process-Development Use Only (Non-GMP Release).

## 1. Quick Tour of the Studio

ChromSmith organizes everyday chromatography analysis into four modes inside a resizable 3-pane workspace (left sidebar for demos, loaded runs, and active-run metadata; center 120 Hz Canvas2D viewport; collapsible right AI Copilot drawer).

### Keyboard Shortcuts

| Shortcut | Action |
| :--- | :--- |
| `Cmd/Ctrl + O` | Open chromatogram file (native dialog in Desktop app) |
| `Cmd/Ctrl + S` | Save active run as `.chromz` (or `.chrom` via format filter) |
| `Cmd/Ctrl + Z` | Undo session control change (delay, pool selection, convention, active run) |
| `Cmd/Ctrl + Shift + Z` | Redo session control change |

### Tagging User-Imported Runs

When importing files from disk (`.mzML`, `.cdf`, `.zip`, `.res`, `.csv`, `.tsv`, `.json`, `.chrom`, `.chromz`), use **Active Run Metadata** in the left sidebar to assign:

- **Modality:** `Purification`, `Analytical HPLC`, `Chiral HPLC`, `Biologics SEC`, or `LC-MS / PDA`.
- **Blank:** Marks a run as a formulation blank for SEC blank subtraction.
- **Racemate:** Marks a run as the paired racemate reference for Chiral `%ee` verification.

---

## 2. Mode 1 — Protein Purification (IMAC / IEX / SEC)

1. Load a purification dataset or drop a modern FPLC `.zip` / UTF-16LE export / `.csv`.
2. Adjust **UV → Fraction Delay Volume ($\Delta V_{\text{delay}}$)** interactively to shift collector tube boundaries onto UV detector coordinates.
3. Click fraction tubes (or use quick pool presets) to inspect **Beer–Lambert pooled mass (mg)** and **baseline-subtracted $A_{260}/A_{280}$**.
4. **Hard Physical Guardrails:** ChromSmith never defaults missing flow-cell pathlength to `10 mm` or missing column volume (CV) to `1.0 mL`. Confirm both explicitly in the *Physical Confirmation Guardrails* card.
5. **Custom SEC MW Standards:** Click **Edit SEC MW Standards** to supply your own column calibration curve (`Name, Elution Volume mL, MW kDa`, one per line). Built-in demo standards are never applied silently to user-imported runs.
6. Export **Figure-1A SVG**, **Vector PDF 1.4**, **Pixelogy SDS-PAGE gel lane manifest**, or **FigSmith panel**.

---

## 3. Mode 2 — Chiral & Analytical HPLC

1. Load both a paired **Racemate** and **Sample** run (or click *Load Chiral Rider Butterfly Demo*).
2. Toggle between **USP `<621>` Harmonized / Ph. Eur. `[FWHM, T@5%]`**, **USP Legacy `[Tangent, T@5%]`**, and **Foley–Dorsey EMG `[As@10%]`**.
3. Switch **Rider Separation Mode** between **Exponential Tangent Skim** and **Perpendicular Drop** to inspect how perpendicular drop biases trace minor enantiomer riders.
4. Certification requires both a verified racemate (asymmetry within QC tolerance + retention-time window match) and resolution $R_s \ge 1.5$.

---

## 4. Mode 3 — Biologics SEC & WLS Calibration

1. Load a multi-run SEC stress series and optional formulation blank.
2. Click **Edit SEC Windows** to adjust **HMW**, **Monomer**, and **LMW** retention windows (min) and the **Recovery Alert (%)** threshold (default `90%`).
3. Monitor **Total Area Recovery (% vs. T0)** to catch insoluble column-frit precipitation that pure `%HMW/%Monomer/%LMW` normalization would hide.
4. Use the **Heteroscedastic Calibration** card to compare **WLS `1/x²`**, **WLS `1/x`**, and **OLS** with exact ICH Q2(R2) $s_{b_0}$ LOD/LOQ reporting.

---

## 5. Mode 4 — 3D PDA & LC-MS

1. Open an `.mzML` / `<indexedmzML>` run (lazy-streamed directly from disk via `osi-ms-core`) or load the built-in PDA saturation demo.
2. Inspect the 2D RT × Wavelength absorbance heatmap and test any peak window for spectral homogeneity (cosine similarity & spectral angle).
3. **Unit-Aware Saturation Guard:** The `> 1.2 AU` Beer–Lambert saturation alert activates only when intensity is stored in true absorbance units (`AU`, `mAU`, `uAU`), never on raw detector counts (`MS:1000131`).
4. **Permanent Caveat:** PDA chromophore similarity cannot distinguish co-eluting isomers or impurities sharing identical UV-Vis chromophores.

---

## 6. Converting Closed Vendor Raw Files to `.mzML`

ChromSmith ships **zero proprietary vendor DLLs**. Files ending in `.raw`, `.wiff`, `.wiff2`, `.d`, `.lcd`, `.qgd`, `.ch`, `.baf`, or `.tdf` are cleanly refused with conversion guidance. Convert them externally using open-source tools (for example, `msconvert` to 64-bit `zlib` `<indexedmzML>` `.mzML`) and drag-drop the resulting `.mzML` file into ChromSmith.

---

## 7. Local OSI Loopback Companion & Privacy Controls

- Desktop companion server binds strictly to loopback **`127.0.0.1:47871`** (override port with `CHROMSMITH_DESKTOP_PORT`, or disable completely with `CHROMSMITH_DISABLE_LOOPBACK=1`).
- Read-only `GET` endpoints: `/health`, `/manifest` (`osi-app.v2.json`), and `/status`.
- **AI Copilot Privacy Floor:** Defaults to **`StrictOffline` (`true`)** fail-closed mode. Set `CHROMSMITH_ZERO_EGRESS=1` in the environment to hard-lock zero egress permanently.

---

## 8. Headless CLI Reference

```bash
chromsmith demo-list
chromsmith analyze --input run.mzML --convention usp621
chromsmith pool-yield --demo his_sec_protein_purification --fractions C1,C2,C3,C4 --pathlength-mm 2.0
chromsmith chiral-ee --demo chiral_rider_butterfly --convention foley-dorsey
chromsmith sec-overlay --demo igg_sec_6run_stress
chromsmith export-svg --kind chiral --output chiral.svg --pdf chiral.pdf
chromsmith export-handoff --target sigcurve --output sec_kinetics.json
chromsmith osi-manifest
```
