# Third-Party Notices

ChromSmith is distributed under the **MIT License** ([`LICENSE`](LICENSE)). Its Rust workspace dependency graph is enforced by [`deny.toml`](deny.toml) to contain only permissive licenses (zero GPL, LGPL, AGPL, ODbL, or proprietary vendor SDKs/DLLs).

## Core Software Dependencies

| Dependency | License | Role |
| :--- | :--- | :--- |
| `osi-ms-core` ([`jameshyojaelee/osi`](https://github.com/jameshyojaelee/osi)) | MIT / Apache-2.0 | Streaming `<indexedmzML>` / `.mzML` parser (`zlib` + `MS-Numpress`) |
| `serde`, `serde_json`, `thiserror`, `clap`, `uuid`, `base64` | MIT OR Apache-2.0 | Serialization, errors, CLI, identifiers, codecs |
| `sha2`, `crc32fast`, `flate2`, `ruzstd` | MIT OR Apache-2.0 (`ruzstd`: MIT) | Integrity hashing, CRC-32, Deflate/zlib, pure-Rust Zstandard `.mzML` decoding |
| `tauri`, `rfd` (desktop host only) | MIT / Apache-2.0 | Native window shell & OS file dialogs |
| `react`, `react-dom`, `vite`, `typescript` (UI only) | MIT / Apache-2.0 | Studio frontend & build toolchain |

## Public Validation Corpus Licenses (Out-of-Repo Fetch Only)

No downloaded raw public chromatography files are redistributed inside this repository. The reproducible fetcher ([`scripts/vv/fetch_public_corpus.py`](scripts/vv/fetch_public_corpus.py)) and manifest ([`scripts/vv/datasets_manifest.json`](scripts/vv/datasets_manifest.json)) reference exclusively permissive datasets across `Apache-2.0`, `BSD-2-Clause`, `BSD-3-Clause`, `CC-BY-4.0`, `CC0-1.0`, and `MIT`, including files from ProteoWizard, OpenMS, pymzML, pyteomics, mzdata, Benchling `allotropy`, `cheminfo/netcdf-gcms`, `cheminfo/netcdfjs`, `decalage2/olefile`, `rayliulhr` open tools, and public Zenodo CC-BY/CC0 depositions. Full per-file provenance and SHA-256 digests are recorded in [`docs/PUBLIC_DATA_VALIDATION_REPORT.md`](docs/PUBLIC_DATA_VALIDATION_REPORT.md).

## Clean-Room Notice

ChromSmith contains zero proprietary vendor binaries, DLLs, or reverse-engineered copyleft implementations. All trademarks belong to their respective owners and are not endorsed by or affiliated with ChromSmith.
