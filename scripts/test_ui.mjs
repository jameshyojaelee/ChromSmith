#!/usr/bin/env node
/**
 * Bundle `apps/desktop/src/ipc/browserDemoEngine.test.ts` via Vite (zero extra deps)
 * into a temporary directory, execute it with `node --test`, and clean up.
 */
import { execFileSync, spawnSync } from "node:child_process";
import fs from "node:fs";
import os from "node:os";
import path from "node:path";
import url from "node:url";

const root = path.resolve(path.dirname(url.fileURLToPath(import.meta.url)), "..");
const tmpDir = fs.mkdtempSync(path.join(os.tmpdir(), "chromsmith-ui-test-"));
const outFile = path.join(tmpDir, "browserDemoEngine.test.mjs");
const configFile = path.join(tmpDir, "vite.test.config.mjs");

try {
  // Build inside apps/desktop so strict pnpm resolution finds vite & @chromsmith/ui
  const cfg = `
export default {
  logLevel: "error",
  ssr: { noExternal: true, external: ["node:test", "node:assert", "node:assert/strict"] },
  build: {
    ssr: ${JSON.stringify(path.join(root, "apps", "desktop", "src", "ipc", "browserDemoEngine.test.ts"))},
    outDir: ${JSON.stringify(tmpDir)},
    emptyOutDir: false,
    target: "node20",
    rollupOptions: {
      external: ["node:test", "node:assert", "node:assert/strict"],
      output: { format: "esm", entryFileNames: "browserDemoEngine.test.mjs" }
    }
  }
};
`;
  fs.writeFileSync(configFile, cfg, "utf8");
  execFileSync("pnpm", ["--filter", "@chromsmith/desktop", "exec", "vite", "build", "--config", configFile], {
    cwd: root,
    stdio: "inherit",
  });
  const res = spawnSync(process.execPath, ["--test", outFile], { stdio: "inherit" });
  if (res.status !== 0) {
    process.exit(res.status ?? 1);
  }
} finally {
  fs.rmSync(tmpDir, { recursive: true, force: true });
}
