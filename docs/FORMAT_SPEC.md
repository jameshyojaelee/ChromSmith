# ChromSmith Format & Security Contract Specification (`v0.1.0`)

## 1. Native Archive Formats (`.chrom` & `.chromz`)

### `.chrom` (JSON Study Archive)
UTF-8 JSON document wrapping `manifest` and `run`:
- `manifest.format_version`: `"chromsmith-archive.v1"`
- `manifest.posture`: `"Research & Process-Development Use Only (Non-GMP Release)"`
- `manifest.created_at_iso`: RFC 3339 UTC timestamp
- `manifest.run_id`: immutable run identifier
- `manifest.raw_sha256`: lowercase hex SHA-256 of the source instrument file
- `manifest.payload_sha256`: lowercase hex SHA-256 of canonical serialized `run` JSON (verified inside `ChromArchive::verify()` on every load via `serde_json/float_roundtrip`)
- `run`: immutable `ChromRun` containing finite channels, optional `PdaMatrixData` (with explicit `intensity_unit`, default `"AU"`), dynamic-flow `TimeVolumeMap`, fractions, events, `ColumnMetadata` (nullable physical parameters — never silently defaulted), and `SampleMetadata`.

### `.chromz` (Portable ZIP Archive)
Compressed ZIP package containing:
- `manifest.json`
- `run.json`

Validated by `zip_guard.rs` with strict limits: path-traversal rejection, duplicate entry rejection, `checked_add` offset arithmetic, ZIP64 extra field & EOCD64 support, cumulative decompressed byte cap, and compression-ratio guard.

---

## 2. Publication SVG (`osi.panel.svg/1`) & Firewall Contract

All exported SVGs pass `chrom_render::assert_svg_firewall_clean` before return:
- **Grammar:** Strict XML tag/quoted-attribute syntax; rejects stray `=`, unquoted attribute values, `<` inside tag bodies, spaced self-closing tags, duplicate attributes, all `<!...>` comments/declarations, and `<?xml ...?>` anywhere other than byte 0.
- **Element Allowlist:** Only static SVG vector/text elements (`svg`, `g`, `rect`, `line`, `polyline`, `path`, `circle`, `text`, `tspan`, `defs`, `clipPath`). Blocks `<script>`, `<style>`, `<foreignObject>`, `<image>`, `<use>`, `<feImage>`, `<animate*>`, `<set>`, `<a>`, and namespaced tags.
- **Attribute & Paint Allowlist:** Only explicit presentation/geometry/text attributes (`style`, `on*`, `href`, `xlink:href` blocked). `fill`/`stroke` accept only static paint tokens (`none`, `currentColor`, `transparent`, `#hex`, ASCII color keywords, numeric `rgb`/`rgba`/`hsl`/`hsla`) or validated local `url(#^[A-Za-z_][A-Za-z0-9_.-]*$)`. CSS backslash escapes (`\`) and comments (`/*`) are rejected.
- **Entities:** Strict single-pass decoder permitting only the 5 XML entities (`&amp;`, `&lt;`, `&gt;`, `&quot;`, `&apos;`) and bounded numeric entities; unknown named entities (`&colon;`, `&NewLine;`) are rejected.

---

## 3. Vector PDF 1.4 Export

Generated in pure Rust (`crates/chrom-render/src/pdf.rs`) with zero external PDF dependencies:
- Min-max bucket decimation preserving narrow UHPLC/LC-MS peaks.
- Numeric X/Y axes, tick marks, and rotated Y-axis labels.
- Mirrored butterfly orientation for Chiral HPLC (`racemate` up, `sample` down).
- ASCII transliteration of Unicode scientific symbols (`µ`, `ε`, `±`, `—`) and strict PDF string escaping.

---

## 4. OSI Handoff v2 Envelopes & App Manifest

- **App Manifest (`osi-app.v2.json`):** `id = "chromsmith"`, `discipline = "analysis"`, desktop loopback `:47871`, CLI `:47872`, URI scheme `chromsmith://`, `privacyFloor = "strict_offline"`.
- **Handoff Targets:**
  - **`pStash` import:** populates construct MW, $\varepsilon_{280}$, and sequence ID without overwriting unconfirmed `flow_cell_pathlength_mm`.
  - **`Pixelogy` export (`osi.table/1`):** SDS-PAGE gel lane manifest with per-fraction concentrations anchored to the interactive UV delay and continuous pool baseline.
  - **`SigCurve` export (`osi.table/1`):** longitudinal SEC stress kinetics preserving biological vs. technical replicate IDs (`"unassigned"` when absent, never fabricating fake distinct replicates).
  - **`FigSmith` export (`osi.panel.svg/1`):** firewall-verified vector panel with raw input SHA-256 provenance.
