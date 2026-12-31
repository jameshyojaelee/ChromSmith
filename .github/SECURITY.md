# Security Policy

## Reporting a Vulnerability

Please report security issues (parser OOM/DoS, zip bombs, SVG firewall bypasses, archive integrity bypasses, or AI subprocess issues) privately via **GitHub Security Advisories** on `https://github.com/jameshyojaelee/ChromSmith/security/advisories/new` rather than opening a public issue.

## Security Design Guarantees

- **Zero `unsafe` Rust** across all core and desktop crates (`#![forbid(unsafe_code)]`).
- **Guarded Parsing:** Bounded decompression ratios, cumulative nested-ZIP limits, path-traversal and duplicate-entry rejection, XML entity expansion limits, NetCDF-3 rank/dimension/EOF guards, CFB FAT/directory cycle detection, and pre-read file-size caps.
- **Strict SVG Firewall:** Element, attribute, paint, and entity allowlist sanitizing all `osi.panel.svg/1` exports before rendering or handoff.
- **Loopback & Air-Gap Posture:** Companion HTTP server binds strictly to `127.0.0.1` (8 KiB max request, 2 s timeouts, read-only `GET`). AI Copilot defaults to fail-closed `StrictOffline` mode (`CHROMSMITH_ZERO_EGRESS=1` hard-locks zero egress).

## Scope Note

ChromSmith `v0.1.0` is **Research & Process-Development Use Only (Non-GMP Release)**. It is not validated for clinical diagnostics or regulated GMP batch release.
