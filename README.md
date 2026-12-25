# Lottery Integrity Lab v0.3

**License:** Educational & Non-Commercial Use Only. Commercialization, resale, or use in paid services is prohibited without written permission.

Lottery Integrity Lab is an R/Shiny application backed by a native Rust statistics engine for running fair-draw compatibility diagnostics on historical lottery datasets.

## Supported Games

- **TZOKER:** 5/45 + 1/20
- **Eurojackpot:** 5/50 + 2/12
- **LOTTO:** 6/49 + Extra
- **PROTO:** 7 ordered digits (0–9, with replacement)
- **Custom:** Configurable main and bonus pools

## Install and Run

1. Install **Rust** (`cargo`) and **R**.
2. From the project root folder, build the native Rust engine:
   ```sh
   cargo build --release
   ```
   The release profile uses `panic = "abort"`, `lto = true`, `codegen-units = 1`, `opt-level = 3`, and `strip = "symbols"`.
3. Install the required R packages:
   ```r
   install.packages(c("shiny", "bslib", "readxl", "ggplot2", "DT"))
   ```
4. Launch the Shiny app from the project root:
   ```r
   shiny::runApp(".")
   ```

Do not move `app.R` away from the Cargo project root, as it dynamically loads the compiled `lottery_engine` shared library from `target/release/`.

## Data and Assumptions

- Upload CSV, XLS, or XLSX files and select the appropriate main and bonus columns.
- Upload rows in **chronological order (oldest first)** for rolling scan and autocorrelation tests. The app does not silently guess row order.
- Main-number gap models assume uniform sampling **without replacement**.
- **PROTO** models seven independent digits $D_1, \dots, D_7 \in \{0, \dots, 9\}$ sampled **with replacement**.
- **Bonus balls:** a single bonus ball (TZOKER joker, LOTTO extra) uses a Pearson uniformity test. Two or more bonus balls (Eurojackpot stars) are drawn without replacement, so they use the Drakakis minimum-gap test (exact law from `lottery_min_gap_probs`, Monte Carlo p-value from `lottery_gap_tests`) plus a rolling scan, not a uniformity test. Summary rows are `bonus_min_gap` and `bonus_rolling_scan`; `bonus_uniformity` appears only for one bonus ball.
- The **LOTTO** extra number assumption depends on the game's historical rules; verify them before interpreting bonus diagnostics.
- Monte Carlo $p$-values have resolution $p_{\text{MC}} = \frac{\text{exceedances} + 1}{\text{reps} + 1}$.
- Benjamini–Hochberg (BH) adjusted $p$-values are provided for exploratory multiple-testing control.
- Diagnostics test compatibility with a specified fair-draw model; a significant result does **not** prove fraud or tampering, and a non-significant result does not certify fairness.

## PROTO CLT Explanation

For each PROTO draw, let $S = D_1 + \dots + D_7$ be the sum of the seven digits. Under the fair model:

$$E[S] = 7 \times 4.5 = 31.5, \quad \mathrm{Var}(S) = 7 \times 8.25 = 57.75, \quad \mathrm{SD}(S) = \sqrt{57.75} \approx 7.5993$$

- **Within a draw:** The Central Limit Theorem (CLT) approximates the distribution of $S$ by $\mathcal{N}(31.5, 57.75)$. The app overlays this normal curve alongside the exact discrete probability mass function computed by convolution.
- **Across $N$ draws:** The sample mean of the sums is tested using:
  $$Z_{\text{mean}} = \frac{\bar{S} - 31.5}{\sqrt{57.75 / N}}$$
  Both the asymptotic two-sided CLT $p$-value and a finite-sample Monte Carlo $p$-value are reported.
- The cumulative $Z$ path plot is descriptive; its dashed $\pm 1.96$ reference lines are pointwise, not simultaneous confidence bands for the full path.

## Native Engine & Safety

- R communicates with the Rust `cdylib` (`src/lib.rs`) via the `.C()` interface.
- All four FFI entry points (`lottery_min_gap_probs`, `lottery_uniformity`, `lottery_gap_tests`, and `lottery_proto_tests`) are wrapped in `std::panic::catch_unwind(AssertUnwindSafe(...))` in addition to the release `panic = "abort"` policy.
- Sampling uses rejection sampling (`next_bounded`) to eliminate modulo bias, with independent RNG streams where required.
- Input buffers undergo overflow (`checked_mul`) and range checks (`1..=n` and `0..=9`) before slicing and indexing.

## Known Limitations

- The `.C()` interface does not pass output buffer lengths from R into Rust, so `app.R` must maintain exact vector-size alignment with `src/lib.rs`.
- PROTO maximum-gap category `8+` combines gaps 8 and 9.
- Expected maximum-gap frequencies for main-number games and PROTO are estimated using auxiliary Monte Carlo calibration.
- The PROTO overall digit-uniformity test is not included in the multiple-testing summary table; per-position uniformity and pattern diagnostics are provided instead.
- Build and smoke-test locally (`cargo build --release`, data loading, FFI calls, CSV export, and HTML report generation) before distributing.