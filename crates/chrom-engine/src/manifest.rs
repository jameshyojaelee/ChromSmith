use chrom_model::POSTURE_NOTICE;
use serde_json::{Value, json};

/// Loopback port reserved for ChromSmith Desktop companion server.
pub const CHROMSMITH_DESKTOP_PORT: u16 = 47871;
/// Loopback port reserved for ChromSmith headless CLI / daemon bridge.
pub const CHROMSMITH_CLI_PORT: u16 = 47872;
/// Registered deep-link URI scheme.
pub const CHROMSMITH_URI_SCHEME: &str = "chromsmith://";

/// Emit the schema-valid `osi-app.v2.json` manifest for ChromSmith.
pub fn osi_app_v2_manifest() -> Value {
    json!({
        "schemaVersion": "osi-app.v2",
        "id": "chromsmith",
        "name": "ChromSmith",
        "version": env!("CARGO_PKG_VERSION"),
        "tier": "A",
        "discipline": "analysis",
        "engineOwner": "chromsmith",
        "runtime": "cli",
        "entrypoint": {
            "command": "{projects_root}/ChromSmith/target/release/chromsmith",
            "args": [],
            "env": {
                "CHROMSMITH_DESKTOP_PORT": CHROMSMITH_DESKTOP_PORT.to_string(),
                "CHROMSMITH_CLI_PORT": CHROMSMITH_CLI_PORT.to_string(),
                "CHROMSMITH_POSTURE": POSTURE_NOTICE
            },
            "cwdMode": "vault"
        },
        "consumes": [
            { "type": "application/vnd.chromsmith.chrom+json", "requires": [] },
            { "type": "application/vnd.chromsmith.chromz+zip", "requires": [] },
            { "type": "application/x-netcdf", "requires": [] },
            { "type": "application/xml+mzml", "requires": [] },
            { "type": "text/csv", "requires": [] },
            { "type": "text/tab-separated-values", "requires": [] }
        ],
        "produces": [
            "osi.panel.svg/1",
            "osi.table/1"
        ],
        "capabilities": [
            {
                "id": "chromsmith.analyze",
                "tool": "analyze",
                "description": "Detect and integrate peaks with arPLS/AsLS baselines, exponential tangent skim, overflow-proof EMG fitting, and explicit Pharmacopeia method conventions.",
                "effect": "compute",
                "batchMode": "per_file",
                "replaysNative": true,
                "exitMap": { "0": "ok", "1": "failed", "2": "qc_flagged" },
                "inputSchema": {
                    "type": "object",
                    "additionalProperties": false,
                    "properties": {
                        "input": { "type": "string" },
                        "demo": { "type": "string" },
                        "convention": { "type": "string" }
                    }
                }
            },
            {
                "id": "chromsmith.pool_yield",
                "tool": "pool-yield",
                "description": "Compute delay-compensated Beer-Lambert pooled protein yield and A260/A280 purity with mandatory pathlength and buffer-interferent guards.",
                "effect": "compute",
                "batchMode": "single",
                "replaysNative": true,
                "exitMap": { "0": "ok", "1": "failed", "2": "qc_flagged" },
                "inputSchema": {
                    "type": "object",
                    "additionalProperties": false,
                    "properties": {
                        "demo": { "type": "string" },
                        "fractions": { "type": "string" },
                        "delay_ml": { "type": "number" },
                        "pathlength_mm": { "type": "number" }
                    }
                }
            },
            {
                "id": "chromsmith.chiral_ee",
                "tool": "chiral-ee",
                "description": "Compute racemate-verified chiral %ee, er, and Rs with automatic exponential tangent skim on tailing riders.",
                "effect": "compute",
                "batchMode": "single",
                "replaysNative": true,
                "exitMap": { "0": "ok", "1": "failed", "2": "qc_flagged" },
                "inputSchema": {
                    "type": "object",
                    "additionalProperties": false,
                    "properties": {
                        "demo": { "type": "string" },
                        "convention": { "type": "string" }
                    }
                }
            },
            {
                "id": "chromsmith.sec_overlay",
                "tool": "sec-overlay",
                "description": "Analyze multi-run biologics SEC stress overlays with excipient masking, %HMW/%Monomer/%LMW, and Total Area Recovery (% vs T0) frit-loss detection.",
                "effect": "compute",
                "batchMode": "pooled",
                "replaysNative": true,
                "exitMap": { "0": "ok", "1": "failed", "2": "qc_flagged" },
                "inputSchema": {
                    "type": "object",
                    "additionalProperties": false,
                    "properties": {
                        "demo": { "type": "string" }
                    }
                }
            },
            {
                "id": "chromsmith.export_svg",
                "tool": "export-svg",
                "description": "Render firewall-verified osi.panel.svg/1 publication figures and Vector PDF 1.4 reports.",
                "effect": "write",
                "batchMode": "single",
                "replaysNative": true,
                "exitMap": { "0": "ok", "1": "failed" },
                "inputSchema": {
                    "type": "object",
                    "additionalProperties": false,
                    "properties": {
                        "demo": { "type": "string" },
                        "kind": { "type": "string" },
                        "output": { "type": "string" }
                    }
                }
            }
        ],
        "permissions": {
            "vaultRead": ["**/*.chrom", "**/*.chromz", "**/*.zip", "**/*.res", "**/*.cdf", "**/*.csv", "**/*.tsv", "**/*.mzML", "**/*.json"],
            "vaultWrite": ["**/*.chrom", "**/*.chromz", "**/*.svg", "**/*.pdf", "**/*.json"],
            "networkAllowlist": [
                format!("http://127.0.0.1:{CHROMSMITH_DESKTOP_PORT}"),
                format!("http://127.0.0.1:{CHROMSMITH_CLI_PORT}")
            ],
            "subprocess": false
        },
        "privacyFloor": "strict_offline",
        "supportedExtensions": [
            ".chrom",
            ".chromz",
            ".zip",
            ".res",
            ".cdf",
            ".csv",
            ".tsv",
            ".mzML",
            ".json"
        ],
        "v1Compat": {
            "accentHex": "#1F4E79",
            "tagline": "Liquid Purification, Analytical/Biologics HPLC & LC-MS Chromatography (Research & Process-Development Use Only)",
            "urlScheme": CHROMSMITH_URI_SCHEME
        }
    })
}
