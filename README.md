# Lottery Integrity Lab

An interactive statistical auditing and sanity-check toolkit for lottery draw histories, pairing an **R / Shiny** interface (`app.R`, `theory.R`) with a zero-dependency **Rust** native statistics engine (`lottery_engine.rs`, `Cargo.toml`) loaded via R's `.C()` FFI interface.

> **Disclaimer:** Diagnostics test compatibility with a specified fair-draw model. They **do not** prove fraud, detect hardware/RNG compromise, or certify fairness.

---

## Project Layout

* `app.R` — Shiny UI, CSV/XLS/XLSX/paste ingestion, validation guards, `.C()` wrappers, and `ggplot2` diagnostics (including Hellenic lottery presets such as TZOKER, LOTTO, and PROTO, plus Eurojackpot and custom pools).
* `theory.R` — MathJax theory blocks, formulas, and reference notes (with fallback defaults in `app.R`).
* `Cargo.toml` — Release `cdylib` configuration for the native Rust library.
* `lottery_engine.rs` — Native Rust statistical routines, bounded RNG, exact reference laws, Monte Carlo simulators, and `catch_unwind` FFI entry points.

---

## Prerequisites

* **Rust toolchain** (`cargo`, `rustc`) for building the native library.
* **R** with packages:
  ```r
  install.packages(c("shiny", "bslib", "readxl", "ggplot2", "DT"))
  ```

---

## Build & Run

1. Build the native Rust library from the project root:
   ```bash
   cargo build --release
   ```
   This produces `target/release/liblottery_engine.so` (Linux), `liblottery_engine.dylib` (macOS), or `lottery_engine.dll` (Windows).

2. Launch the Shiny app:
   ```r
   shiny::runApp("app.R")
   ```

---

## Supported Games & Diagnostics

* **Pool games** (e.g., TZOKER `5/45 + 1/20`, Eurojackpot `5/50 + 2/12`, LOTTO `6/49 + extra`, or custom pools):
  * Main-number uniformity, minimum/maximum adjacent gap laws, rolling scan statistics, cumulative $Z(n)$ CLT paths, Student-$t$ and centered bootstrap checks, bonus uniformity, and two-bonus gap diagnostics.
* **PROTO (7-digit `0–9` draws)**:
  * Digit-sum distribution against the exact convolution PMF and normal CLT approximation, quantile comparisons, per-position residuals/chi-square, adjacent correlations, distinct-digit/step/parity/high-digit patterns, MC trial-mean paths, and whole-path supremum envelopes.

---

## Statistical & Engineering Caveats

* **Exploratory screening only:** Multiple tests inspect overlapping functions of the same draws. Benjamini-Hochberg (BH) adjustments are exploratory triage, not calibrated family-wise error guarantees.
* **Draw ordering matters:** Rolling scans, autocorrelation, and cumulative paths assume draws are ordered chronologically.
* **FFI & runtime scope:** Designed as a single-process local/research lab rather than a multi-tenant compliance service. Raw `.C()` buffers, process-wide status reporting, and server work caps (`lottery_limits`) should be reviewed before any wider deployment.
* **Distribution note:** Prefer publishing source files and CI-built GitHub Releases (with checksums) rather than committing compiled binaries directly into Git.

---

## Licensing & Distribution

Check the header comments in `lottery_engine.rs` before redistributing. If you intend to publish as open source or share with academic/civic-tech reviewers, replace any non-commercial restriction header with a standard OSI-compatible license (such as MIT, Apache-2.0, or EUPL) and pair it with synthetic planted-bias benchmarks.