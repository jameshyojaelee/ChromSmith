# Contributing to ChromSmith

Thank you for contributing to ChromSmith! Please follow these core rules so every PR stays fast, safe, and clean-room:

1. **License & Clean-Room IP Gate:** ChromSmith is strictly **MIT-licensed** with zero GPL/LGPL/AGPL/ODbL dependencies and zero proprietary vendor DLLs or trademark references. Do not copy code from copyleft projects or add restricted dependencies.
2. **Zero `unsafe`:** All Rust crates enforce `#![forbid(unsafe_code)]`.
3. **Scientific Honesty:** Never silently invent physical constants (e.g., flow-cell pathlength or column volume), never label raw detector counts as Beer–Lambert AU, and preserve explicit Pharmacopeia method convention badges.
4. **Before Opening a PR:**
   ```bash
   cargo test --workspace
   cargo test -p chrom-cli --release --test chrom_100_benchmark -- --nocapture
   cargo clippy --workspace --tests -- -D warnings
   cargo deny check licenses bans sources
   pnpm --filter @chromsmith/ui typecheck
   pnpm --filter @chromsmith/desktop typecheck
   pnpm test:ui
   pnpm --filter @chromsmith/desktop build
   ```
5. **Real-Data Verification:** Parser or DSP changes should be checked with `scripts/vv/run_vv_suite.py` against the permissive public corpus and accompanied by a regression test.
