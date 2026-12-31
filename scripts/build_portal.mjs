#!/usr/bin/env node
/**
 * Build unified ChromSmith GitHub Pages portal into `dist-portal/`:
 *   - `/`                -> docs/site/index.html + icon + benchmark images & verdict JSONs
 *   - `/app/`            -> interactive 120 Hz Browser Studio Preview built with Vite
 */
import { execSync } from "node:child_process";
import fs from "node:fs";
import path from "node:path";
import url from "node:url";

const root = path.resolve(path.dirname(url.fileURLToPath(import.meta.url)), "..");
const outDir = path.join(root, "dist-portal");
const siteDir = path.join(root, "docs", "site");
const benchDir = path.join(root, "docs", "benchmarks");
const appDist = path.join(root, "apps", "desktop", "dist");
const iconSrc = path.join(root, "apps", "desktop", "src-tauri", "icons", "128x128@2x.png");

fs.rmSync(outDir, { recursive: true, force: true });
fs.mkdirSync(path.join(outDir, "app"), { recursive: true });
fs.mkdirSync(path.join(outDir, "benchmarks"), { recursive: true });

// 1. Copy static landing site assets
if (!fs.existsSync(path.join(siteDir, "index.html"))) {
  throw new Error(`Missing portal landing page at ${path.join(siteDir, "index.html")}`);
}
fs.cpSync(siteDir, outDir, { recursive: true });

// 2. Copy app icon and benchmark artifacts
if (fs.existsSync(iconSrc)) {
  fs.copyFileSync(iconSrc, path.join(outDir, "chromsmith-icon.png"));
}
for (const fname of [
  "public_corpus_parse_parity.png",
  "dsp_differential_oracle_parity.png",
  "real_chromatograms_showcase.png",
  "PUBLIC_VERIFICATION_VERDICT.json",
  "CHROM-100.json",
]) {
  const src = path.join(benchDir, fname);
  if (fs.existsSync(src)) {
    fs.copyFileSync(src, path.join(outDir, "benchmarks", fname));
  } else {
    console.warn(`[warn] missing benchmark artifact: ${src}`);
  }
}

// 3. Build interactive browser preview studio under /ChromSmith/app/
const siteBase = process.env.SITE_BASE || "/ChromSmith/app/";
execSync("pnpm --filter @chromsmith/desktop build", {
  cwd: root,
  stdio: "inherit",
  env: { ...process.env, SITE_BASE: siteBase },
});
fs.cpSync(appDist, path.join(outDir, "app"), { recursive: true });

// Prevent Jekyll from stripping nested assets
fs.writeFileSync(path.join(outDir, ".nojekyll"), "");

console.log(`Built ChromSmith portal in ${outDir} (studio base: ${siteBase})`);
