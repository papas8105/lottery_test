# Lottery Integrity Lab v0.3 | Shiny interface -> native Rust engine
# R handles file import, validation and plotting only. EVERY statistic is computed in lottery_engine.rs.
# Build once:  cargo build --release     (Cargo.toml + lottery_engine.rs in the same folder)
# install.packages(c("shiny", "bslib", "readxl", "ggplot2", "DT"))
suppressPackageStartupMessages({
  library(shiny); library(bslib); library(readxl); library(ggplot2); library(DT)
})

ext <- if (.Platform$OS.type == "windows") "dll" else if (Sys.info()[["sysname"]] == "Darwin") "dylib" else "so"
lib <- file.path("target", "release", paste0(if (.Platform$OS.type == "windows") "" else "lib", "lottery_engine.", ext))
if (!file.exists(lib)) stop("Build the native engine first (cargo build --release). Missing ", lib)
dyn.load(normalizePath(lib))

if (file.exists("theory.R")) source("theory.R", local = TRUE)
if (!exists("THEORY_HTML", inherits = TRUE)) {
  THEORY_HTML <- list(
    overview = "<p>Monte Carlo p-values compare observed statistics against simulated fair draws; BH values are exploratory.</p>",
    gaps = "<p>Minimum adjacent gap against its exact combinatorial law.</p>",
    proto_clt = "<p>PROTO 7-digit sum against its exact convolution PMF and CLT normal approximation.</p>",
    clt_all = "<p>Cumulative Z(n) path of draw sums with finite-population correction.</p>",
    clt_corrected = "<p>Student-t and centered bootstrap checks for the mean sum.</p>",
    proto_mc_trials = "<p>Observed Z(n) path compared against averaged simulated paths.</p>",
    path_mc = "<p>Whole-path supremum statistic with simultaneous 95% bound.</p>",
    max = "<p>Maximum adjacent gap against its exact/simulated law.</p>",
    rolling = "<p>Sliding-window scan statistic across ordered draws.</p>",
    uniform = "<p>Descriptive ball/digit counts with expected E = N*m/n reference (no classical chi-square test for without-replacement draws).</p>",
    bonus = "<p>Bonus/extra number uniformity test.</p>",
    euro_gap = "<p>Exact distribution of |B2 - B1| for two bonus numbers.</p>",
    positions = "<p>PROTO per-position digit counts, chi-square, and adjacent correlations.</p>",
    patterns = "<p>PROTO distinct-digit counts, step sizes, even counts, and high-digit counts.</p>"
  )
}
if (!exists("mk_theory", inherits = TRUE)) {
  mk_theory <- function(title, html) tags$details(class = "math-block", tags$summary(tags$b(title)), HTML(html))
}
if (!exists("THEORY", inherits = TRUE)) {
  THEORY <- lapply(THEORY_HTML, function(html) mk_theory("Theory: how this tab works", html))
}
if (!exists("THEORY_REFERENCES", inherits = TRUE)) {
  THEORY_REFERENCES <- tags$div(class = "math-block", HTML("<p>Diagnostics test compatibility with a fair-draw model.</p>"))
}
if (!exists("GAME_GUIDE_UI", inherits = TRUE)) {
  GAME_GUIDE_UI <- function() tags$p("TZOKER 5/45+1/20, Eurojackpot 5/50+2/12, LOTTO 6/49+extra (or 6/49 after October 2023), PROTO 7 digits (0-9).")
}

# ---- public-deployment guards -------------------------------------------------------------
options(shiny.maxRequestSize = 5 * 1024^2, shiny.reactlog = FALSE)
MAX_ROWS <- 20000L; MAX_COLS <- 200L; MAX_FILES <- 10L; MAX_PASTE_CHARS <- 200000L
LIM <- local({
  o <- .C("lottery_limits", out = double(5))$out
  list(max_draws = o[1], max_reps = o[2], max_trials = o[3], max_trial_cells = o[4], max_work = o[5])
})
STATUS_MSG <- c("Internal pointer error.", "Invalid parameters.", "Data value out of range.",
                "Request exceeds the server's computation limits; lower repetitions, trials or rows.",
                "Internal engine error.")
engine_check <- function() {
  st <- .C("lottery_last_status", out = integer(1))$out
  if (st != 0L) stop(STATUS_MSG[min(st, length(STATUS_MSG))], call. = FALSE)
  invisible(TRUE)
}
within_budget <- function(draws, reps, per_draw) {
  draws <= LIM$max_draws && reps <= LIM$max_reps && draws * reps * per_draw <= LIM$max_work
}
clamp_int <- function(x, lo, hi) {
  x <- suppressWarnings(as.numeric(x))
  if (!is.finite(x)) x <- lo
  as.integer(min(max(x, lo), hi))
}

LAB_COLORS <- list(observed = "#1d4ed8", ideal = "#0d9488", exact = "#a21caf", clt = "#ea580c", alert = "#b91c1c", border = "#0f172a")
BINOM7_THEORY <- choose(7, 0:7) / 128

theme_lab <- function(base_size = 14) {
  theme_minimal(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", size = rel(1.18), colour = "#0f172a"),
      plot.subtitle = element_text(size = rel(0.95), colour = "#475569", margin = margin(b = 8)),
      axis.title = element_text(face = "bold", colour = "#1e293b"),
      axis.text = element_text(colour = "#334155"),
      legend.position = "top", legend.box = "horizontal",
      legend.text = element_text(size = rel(0.95)),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(colour = "#e2e8f0", linewidth = 0.45),
      plot.margin = margin(10, 14, 10, 10)
    )
}

GAMES <- list(
  tzoker = c(n = 45, m = 5, bn = 20, bm = 1),
  euro   = c(n = 50, m = 5, bn = 12, bm = 2),
  lotto  = c(n = 49, m = 6, bn = 49, bm = 1),
  proto  = c(n = 10, m = 7, bn = 0,  bm = 0)
)

# ------------------------------------------------------------------ data import and validation (no statistics)
num <- function(x) suppressWarnings(as.numeric(trimws(as.character(x))))
mat <- function(d, cols) as.matrix(as.data.frame(lapply(d[cols], num)))

valid <- function(x, n, m) {
  if (ncol(x) != m) return(rep(FALSE, nrow(x)))
  apply(x, 1, function(v) all(is.finite(v)) && all(v == floor(v)) && all(v >= 1 & v <= n) && length(unique(v)) == m)
}
valid_proto <- function(x) apply(x, 1, function(v) all(is.finite(v)) && all(v == floor(v)) && all(v >= 0 & v <= 9))

proto_split <- function(x) {
  s <- gsub("[^0-9]", "", trimws(as.character(x)))
  ok <- !is.na(s) & nchar(s) > 0 & nchar(s) <= 7
  s[ok] <- sprintf("%07d", as.integer(s[ok]))
  out <- matrix(NA_real_, length(s), 7)
  for (j in 1:7) out[ok, j] <- as.numeric(substr(s[ok], j, j))
  out
}

read_data <- function(path, name) {
  e <- tolower(tools::file_ext(name))
  if (e %in% c("xls", "xlsx")) {
    probe <- readxl::read_excel(path, col_names = FALSE, n_max = 2, .name_repair = "minimal")
    head <- paste(unlist(probe), collapse = " ")
    if (grepl("ΑΠΟΤΕΛΕΣΜΑΤΑ", head, fixed = TRUE)) {
      d <- as.data.frame(readxl::read_excel(path, skip = 3, col_names = FALSE, n_max = MAX_ROWS + 1L, .name_repair = "unique"))
      game <- if (grepl("EUROJACKPOT", head, ignore.case = TRUE) || grepl("euro", name, ignore.case = TRUE)) "euro"
      else if (grepl("ΤΖΟΚΕΡ|JOKER", head, ignore.case = TRUE) || grepl("joker|tzoker", name, ignore.case = TRUE)) "tzoker"
      else if (grepl("ΛΟΤΤΟ|LOTTO", head, ignore.case = TRUE) || grepl("lotto", name, ignore.case = TRUE)) "lotto"
      else if (grepl("ΠΡΟΤΟ|PROTO", head, ignore.case = TRUE) || grepl("proto", name, ignore.case = TRUE)) "proto" else ""
      if (game == "tzoker" && ncol(d) >= 8) {
        d <- d[, 1:8, drop = FALSE]
        names(d) <- c("Draw", "Date", paste0("N", 1:5), "Joker")
      }
      if (game == "lotto" && ncol(d) >= 9) {
        d <- d[, 1:9, drop = FALSE]
        names(d) <- c("Draw", "Date", paste0("N", 1:6), "Extra")
      }
      if (game == "euro" && ncol(d) >= 9) {
        d <- d[, 1:9, drop = FALSE]
        names(d) <- c("Draw", "Date", paste0("N", 1:5), "E1", "E2")
      }
      if (game == "euro" && ncol(d) == 8) {
        parts <- regmatches(as.character(d[[8]]), gregexpr("[0-9]+", as.character(d[[8]])))
        names(d)[1:7] <- c("Draw", "Date", paste0("N", 1:5))
        d$E1 <- vapply(parts, function(v) if (length(v) >= 1) as.numeric(v[1]) else NA_real_, numeric(1))
        d$E2 <- vapply(parts, function(v) if (length(v) >= 2) as.numeric(v[2]) else NA_real_, numeric(1))
      }
      if (game == "proto" && ncol(d) >= 9) {
        d <- d[, 1:9, drop = FALSE]
        names(d) <- c("Draw", "Date", paste0("D", 1:7))
      }
      if (game == "proto" && ncol(d) >= 3 && ncol(d) < 9) {
        names(d)[1:3] <- c("Draw", "Date", "Proto")
        d <- cbind(d, as.data.frame(proto_split(d$Proto)))
        names(d)[(ncol(d) - 6):ncol(d)] <- paste0("D", 1:7)
      }
    } else {
      d <- as.data.frame(readxl::read_excel(path, n_max = MAX_ROWS + 1L))
    }
  } else if (e == "csv") {
    d <- read.csv(path, check.names = FALSE, fileEncoding = "UTF-8-BOM", nrows = MAX_ROWS + 1L)
    if (ncol(d) == 1) d <- read.csv2(path, check.names = FALSE, fileEncoding = "UTF-8-BOM", nrows = MAX_ROWS + 1L)
  } else {
    stop("Only CSV/XLS/XLSX supported")
  }
  keep_rows <- apply(d, 1, function(v) any(!is.na(v) & nzchar(trimws(as.character(v)))))
  d <- d[keep_rows, , drop = FALSE]
  keep_cols <- apply(d, 2, function(v) any(!is.na(v) & nzchar(trimws(as.character(v)))))
  d <- d[, keep_cols, drop = FALSE]
  if (nrow(d) > MAX_ROWS) stop(sprintf("'%s' has more than %d rows.", name, MAX_ROWS), call. = FALSE)
  if (ncol(d) > MAX_COLS) stop(sprintf("'%s' has more than %d non-empty columns.", name, MAX_COLS), call. = FALSE)
  d$.source_file <- name
  d
}

bind_batches <- function(batches, dedup = FALSE) {
  if (!length(batches)) return(data.frame())
  batches <- lapply(batches, function(d) {
    nm <- names(d)
    if (!all(paste0("D", 1:7) %in% nm)) {
      cand <- grep("^proto$", nm, value = TRUE, ignore.case = TRUE)
      if (length(cand) == 1) {
        sp <- as.data.frame(proto_split(d[[cand[1]]]))
        names(sp) <- paste0("D", 1:7)
        d <- cbind(d, sp)
      }
    }
    d
  })
  all_cols <- unique(unlist(lapply(batches, names)))
  aligned <- lapply(batches, function(d) {
    for (col in setdiff(all_cols, names(d))) d[[col]] <- NA
    d <- d[, all_cols, drop = FALSE]
    for (col in all_cols) d[[col]] <- as.character(d[[col]])
    d
  })
  out <- do.call(rbind, aligned)
  rownames(out) <- NULL
  if (isTRUE(dedup)) {
    ids <- grep("^Draw$|^draw.id$", names(out), value = TRUE, ignore.case = TRUE)
    if (length(ids)) {
      key <- trimws(out[[ids[1]]])
      keep <- is.na(key) | !nzchar(key) | !duplicated(key)
      out <- out[keep, , drop = FALSE]
      rownames(out) <- NULL
    }
  }
  out
}

# ------------------------------------------------------------------ thin wrappers around the Rust engine
engine_bh_adjust <- function(p) {
  .C("lottery_bh_adjust", p_values = as.double(p), len = as.integer(length(p)), out_adj = double(length(p)))$out_adj
}
engine_quantiles <- function(v, probs) {
  .C("lottery_quantiles", values = as.double(v), len = as.integer(length(v)), probs = as.double(probs),
     nprobs = as.integer(length(probs)), out = double(length(probs)))$out
}
engine_props <- function(counts, denom) {
  .C("lottery_proportions", counts = as.double(counts), len = as.integer(length(counts)),
     denom = as.double(denom), out = double(length(counts)))$out
}
engine_resid <- function(counts, expected, p0) {
  .C("lottery_std_residuals", counts = as.double(counts), len = as.integer(length(counts)),
     expected = as.double(expected), p0 = as.double(p0), out = double(length(counts)))$out
}
engine_band <- function(p0, w) {
  .C("lottery_binomial_band", p0 = as.double(p0), window = as.integer(w), out = double(3))$out
}
engine_moments <- function(n, m, replacement, base) {
  o <- .C("lottery_sum_moments", n = as.integer(n), m = as.integer(m), replacement = as.integer(replacement),
          base = as.double(base), out = double(3))$out
  list(mu = o[1], var_s = o[2], fpc = o[3])
}
engine_clt <- function(sums, mom, reps, seed) {
  N <- length(sums)
  o <- .C("lottery_clt_summary", sums = as.double(sums), draws = as.integer(N), mu = as.double(mom$mu),
          var_s = as.double(mom$var_s), reps = as.integer(reps), seed = as.integer(seed),
          out_z_path = double(N), out_scalars = double(9))
  engine_check()
  s <- o$out_scalars
  list(N = N, mu = mom$mu, var_s = mom$var_s, sd_draw = sqrt(mom$var_s), fpc = mom$fpc,
       obs_mean = s[1], obs_sd = s[2], z_clt = s[3], p_clt = s[4], t_stat = s[5], p_t = s[6],
       p_boot_centered = s[7], kurt_ex = s[8], z_path = o$out_z_path, small_n = N < 100)
}
engine_proto_ref <- function() {
  o <- .C("lottery_proto_reference", out_distinct = double(7), out_steps = double(10))
  list(distinct = o$out_distinct, steps = o$out_steps)
}
PROTO_REF <- engine_proto_ref()

engine_proto_trial_means <- function(obs_path, trials, seed) {
  N <- length(obs_path); t_cnt <- max(2L, as.integer(trials))
  o <- .C("lottery_proto_trial_means", obs_path = as.double(obs_path), draws = as.integer(N), trials = t_cnt,
          seed = as.integer(seed), out_mc_mean_path = double(N), out_mc_sd_path = double(N),
          out_diff_path = double(N), out_scalars = double(4))
  engine_check()
  list(trials = t_cnt, mc_mean_path = o$out_mc_mean_path, mc_sd_path = o$out_mc_sd_path, diff_path = o$out_diff_path,
       d_l2 = o$out_scalars[1], d_sup = o$out_scalars[2], p_l2 = o$out_scalars[3], p_sup = o$out_scalars[4])
}

engine_proto_stats <- function(x, reps, trials, seed, w) {
  N <- nrow(x)
  full <- .C("lottery_proto_full", data = as.integer(t(x)), draws = as.integer(N), reps = as.integer(reps),
             seed = as.integer(seed), window = as.integer(w), out_sums = double(N), out_digit_counts = integer(10),
             out_rolling = double(N), out_obs_path = double(N), out_clt_lo = double(N), out_clt_hi = double(N),
             out_exact_pmf = double(64), out_norm_quantiles = double(9), out_scalars = double(13))
  engine_check()
  rp <- .C("lottery_proto_tests", data = as.integer(t(x)), draws = as.integer(N), reps = as.integer(reps),
           seed = as.integer(seed + 7L), out_stats = double(12), out_pos_counts = integer(70), out_pos_chisq = double(7),
           out_adj_cors = double(6), out_exp_min = double(2), out_obs_min = integer(2), out_exp_max = double(9),
           out_obs_max = integer(9), out_seq_counts = integer(10), out_obs_distinct = integer(7),
           out_obs_even = integer(8), out_obs_high = integer(8))
  engine_check()
  tm <- engine_proto_trial_means(full$out_obs_path, trials = trials, seed = seed + 19L)
  sc <- full$out_scalars
  p <- c(mean = sc[5], variance = sc[6], shape = sc[7], acf = sc[8], roll = sc[9], position = sc[10],
         path_sup = sc[13], mc_trial_l2 = tm$p_l2, mc_trial_sup = tm$p_sup,
         min_gap = rp$out_stats[1], max_gap = rp$out_stats[2], sequential_gap = rp$out_stats[4],
         distinct = rp$out_stats[8], even = rp$out_stats[9], high = rp$out_stats[10])
  clt_corr <- engine_clt(full$out_sums, engine_moments(10, 7, 1, 0), min(reps, 5000L), seed + 23L)
  list(p = p, N = N, reps = as.integer(reps), sums = full$out_sums, counts = full$out_digit_counts,
       rolling = full$out_rolling, obs_path = full$out_obs_path, clt_lo = full$out_clt_lo, clt_hi = full$out_clt_hi,
       exact_pmf = data.frame(sum = 0:63, probability = full$out_exact_pmf), norm_quantiles = full$out_norm_quantiles,
       obs_mean = sc[1], obs_sd = sc[2], z_mean = sc[3], clt_p = sc[4], obs_sup = sc[11], clt_c95 = sc[12],
       clt_sup_p = sc[13], trial_means = tm, clt_corr = clt_corr, rp = rp, window = w,
       pos_counts = matrix(rp$out_pos_counts, nrow = 7, byrow = TRUE))
}

engine_lottery_stats <- function(x, b, r, reps, seed, w) {
  N <- nrow(x); n <- as.integer(r["n"]); m <- as.integer(r["m"])
  bm <- if (is.null(b)) 0L else as.integer(r["bm"])
  bn <- if (bm > 0L) as.integer(r["bn"]) else 1L
  gl <- n - 1L
  o <- .C("lottery_pool_analyze",
          data = as.integer(t(x)), bonus = as.integer(if (bm > 0L) t(b) else 0L),
          pool = n, picked = m, bpool = bn, bpicked = bm, draws = as.integer(N), reps = as.integer(reps),
          seed = as.integer(seed), window = as.integer(w),
          out_p = double(7), out_main_counts = double(n), out_min_counts = double(gl), out_max_counts = double(gl),
          out_min_exp = double(gl), out_max_exp = double(gl), out_bonus_counts = double(max(bn, 1L)),
          out_bgap_counts = double(max(bn - 1L, 1L)), out_bgap_exp = double(max(bn - 1L, 1L)),
          out_rolling = double(N), out_scalars = double(8))
  engine_check()
  pv <- o$out_p
  p <- c(min_gap = pv[2], max_gap = pv[3], mean_max_gap = pv[4], rolling_scan = pv[5])
  if (bm == 1L) p <- c(p, bonus_uniformity = pv[6])
  if (bm == 2L) p <- c(p, bonus_min_gap = pv[7])
  sums <- rowSums(x)
  clt_corr <- engine_clt(sums, engine_moments(n, m, 0, 1), min(reps, 5000L), seed + 23L)
  sc <- o$out_scalars
  list(p = p, N = N, reps = as.integer(reps), bonus_pool = bn, x = x, bonus = b, sums = sums,
       maincounts = o$out_main_counts, bonuscounts = if (bm > 0L) o$out_bonus_counts[seq_len(bn)] else NULL,
       min_counts = o$out_min_counts, min_props = engine_props(o$out_min_counts, N), min_exp = o$out_min_exp,
       max_counts = o$out_max_counts, max_props = engine_props(o$out_max_counts, N), max_exp = o$out_max_exp,
       consec_rate = sc[1], bonus_expected = sc[2], bonus_mean_gap = sc[3],
       obs_mean_max = sc[4], null_mean_max = sc[5], null_sd_mean_max = sc[6],
       bonusgap = if (bm == 2L) engine_props(o$out_bgap_counts[seq_len(bn - 1L)], N) else NULL,
       bonus_exp_gap = if (bm == 2L) o$out_bgap_exp[seq_len(bn - 1L)] else NULL,
       clt_corr = clt_corr, window = w, rolling = o$out_rolling)
}

README_HTML <- paste(
  "<div class='math-block'>",
  "<h4>README — LOTTO Rule Change &amp; App Notes</h4>",
  "<p><b>LOTTO 6/49 regime change:</b> After <b>October 2023</b>, the game does not have an extra ball. Check <b>Omit LOTTO extra ball (after October 2023 &mdash; 6/49 only; press if data is after that)</b> when analyzing post-October 2023 draws so bonus columns and bonus diagnostics are excluded; leave it unchecked for earlier historical batches that include the extra ball.</p>",
  "<p><b>Uniformity tab:</b> Kept as a descriptive frequency plot across <i>N</i> draws. For without-replacement pool games (such as LOTTO 6/49), the dashed line shows expected marginal count <i>E = N &middot; m / n</i>; classical &chi;<sup>2</sup> tests are omitted in favor of the gap and scan diagnostics.</p>",
  "<p><b>Engine boundary:</b> <code>lottery_engine.rs</code> and <code>theory.R</code> remain unchanged; all updates live in <code>app.R</code>.</p>",
  "</div>"
)

# ------------------------------------------------------------------ UI
ui <- page_sidebar(
  title = "Lottery Integrity Lab",
  theme = bs_theme(version = 5, bootswatch = "united", primary = "#e95420"),
  tags$head(
    tags$style(HTML(".tab-pane.active { overflow-y: auto; } .math-block { margin: 0.75rem 0; padding: 0.65rem 0.85rem; background: #f8fafc; border-left: 3px solid #e95420; border-radius: 4px; }")),
    tags$script(src = "https://cdn.jsdelivr.net/npm/mathjax@3/es5/tex-mml-chtml.js", async = NA),
    tags$script(HTML("Shiny.addCustomMessageHandler('typeset_math', function(msg) { if (window.MathJax && MathJax.typesetPromise) MathJax.typesetPromise(); });"))
  ),
  sidebar = sidebar(
    width = 320,
    selectInput("game", "Game", c(
      "TZOKER 5/45 + 1/20" = "tzoker", "Eurojackpot 5/50 + 2/12" = "euro",
      "LOTTO 6/49 + extra" = "lotto", "PROTO 7 digits" = "proto", "Custom" = "custom")),
    conditionalPanel("input.game == 'lotto'",
                     checkboxInput(
                       "lotto_omit_extra",
                       "Omit LOTTO extra ball (after October 2023 — 6/49 only; press if data is after that)",
                       FALSE
                     )),
    conditionalPanel("input.game == 'custom'",
                     numericInput("n", "Main pool", 49, min = 2, max = 200),
                     numericInput("m", "Main picks", 6, min = 2, max = 20),
                     numericInput("bn", "Bonus pool", 0, min = 0, max = 200),
                     numericInput("bm", "Bonus picks", 0, min = 0, max = 2)),
    fileInput("upload", "Choose CSV, XLS or XLSX", accept = c(".csv", ".xls", ".xlsx"), multiple = TRUE),
    checkboxInput("auto_append", "Append uploads to existing dataset", TRUE),
    layout_columns(col_widths = c(6, 6),
                   actionButton("open_paste", "Paste rows", class = "btn-outline-primary w-100"),
                   actionButton("undo_batch", "Undo last", class = "btn-outline-secondary w-100")),
    layout_columns(col_widths = c(6, 6),
                   actionButton("replace_data", "Replace", class = "btn-outline-warning w-100"),
                   actionButton("clear_files", "Clear all", class = "btn-outline-danger w-100")),
    checkboxInput("dedup", "Deduplicate by Draw ID", TRUE),
    uiOutput("stack_info"), uiOutput("main_ui"), uiOutput("bonus_ui"),
    numericInput("reps", "Monte Carlo repetitions", 2000, min = 100, max = LIM$max_reps),
    numericInput("trials", "PROTO MC mean trials", 500, min = 50, max = LIM$max_trials),
    numericInput("seed", "Random seed", 12345, min = 1, max = 2000000000),
    numericInput("window", "Rolling window", 50, min = 2, max = LIM$max_draws),
    checkboxInput("adjust", "BH-adjusted p-values", TRUE),
    actionButton("run", "Analyze", class = "btn-primary w-100"), hr(),
    downloadButton("csv", "Download CSV", class = "w-100 mb-2"),
    downloadButton("report", "Download HTML report", class = "w-100")
  ),
  tags$div(class = "alert alert-warning", "Diagnostics test compatibility with a specified fair-draw model; they do not prove fraud or certify fairness."),
  navset_card_tab(id = "tabs",
                  nav_panel("Overview", value = "overview", uiOutput("metrics"), DTOutput("summary"), THEORY$overview),
                  nav_panel("Data", value = "data", verbatimTextOutput("status"), DTOutput("preview")),
                  nav_panel("Main gaps", value = "gaps", verbatimTextOutput("gap_text"), plotOutput("gap_plot", height = "420px"), THEORY$gaps),
                  nav_panel("PROTO CLT", value = "proto_clt", verbatimTextOutput("proto_gap_text"), plotOutput("proto_gap_plot", height = "420px"), DTOutput("clt_quantiles"), THEORY$proto_clt),
                  nav_panel("CLT (all games)", value = "clt_all", verbatimTextOutput("clt_all_text"), plotOutput("clt_all_plot", height = "420px"), THEORY$clt_all),
                  nav_panel("Small-N & corrected CLT", value = "clt_corrected", verbatimTextOutput("clt_corr_text"), DTOutput("clt_corr_table"), THEORY$clt_corrected),
                  nav_panel("PROTO MC mean trials", value = "proto_mc_trials", verbatimTextOutput("proto_trials_text"), plotOutput("proto_trials_plot", height = "420px"), THEORY$proto_mc_trials),
                  nav_panel("Whole-path MC envelope", value = "path_mc", verbatimTextOutput("path_mc_text"), plotOutput("path_mc_plot", height = "420px"), THEORY$path_mc),
                  nav_panel("Maximum gaps", value = "max", verbatimTextOutput("max_text"), plotOutput("max_plot", height = "420px"), THEORY$max),
                  nav_panel("Rolling scan", value = "rolling", verbatimTextOutput("roll_text"), plotOutput("roll_plot", height = "420px"), THEORY$rolling),
                  nav_panel("Uniformity", value = "uniform", plotOutput("uniform_plot", height = "420px"), THEORY$uniform),
                  nav_panel("Bonus diagnostics", value = "bonus", verbatimTextOutput("bonus_explain"), plotOutput("bonus_plot", height = "420px"), THEORY$bonus),
                  nav_panel("Eurojackpot star gap", value = "euro_gap", verbatimTextOutput("euro_explain"), plotOutput("euro_plot", height = "420px"), THEORY$euro_gap),
                  nav_panel("PROTO positions", value = "positions", plotOutput("position_plot", height = "420px"), DTOutput("positions"), THEORY$positions),
                  nav_panel("PROTO patterns", value = "patterns", plotOutput("patterns_plot", height = "420px"), plotOutput("step_plot", height = "360px"), plotOutput("even_plot", height = "360px"), plotOutput("high_plot", height = "360px"), THEORY$patterns),
                  nav_panel("Data quality", value = "quality", verbatimTextOutput("quality")),
                  nav_panel("Game test guide", value = "guide", GAME_GUIDE_UI()),
                  nav_panel("Theory & references", value = "theory", THEORY_REFERENCES),
                  nav_panel("README", value = "readme", HTML(README_HTML))
  )
)

# ------------------------------------------------------------------ server
server <- function(input, output, session) {
  rv <- reactiveValues(batches = list(), files = character(), last_upload_sig = NULL)
  
  push_batches <- function(new_batches, labels, append = TRUE) {
    if (isTRUE(append)) {
      rv$batches <- c(rv$batches, new_batches)
      rv$files <- c(rv$files, labels)
    } else {
      rv$batches <- new_batches
      rv$files <- labels
    }
  }
  read_uploads <- function() {
    req(input$upload)
    if (nrow(input$upload) > MAX_FILES) stop(sprintf("At most %d files per upload.", MAX_FILES), call. = FALSE)
    lapply(seq_len(nrow(input$upload)), function(i) read_data(input$upload$datapath[i], input$upload$name[i]))
  }
  safe_read <- function() tryCatch(read_uploads(), error = function(e) { showNotification(conditionMessage(e), type = "error"); NULL })
  
  observeEvent(input$upload, {
    req(input$upload)
    sig <- paste(input$upload$name, input$upload$size, collapse = "|")
    if (identical(sig, rv$last_upload_sig)) return()
    rv$last_upload_sig <- sig
    b <- safe_read(); req(b)
    push_batches(b, input$upload$name, append = isTRUE(input$auto_append))
  })
  
  observeEvent(input$open_paste, {
    showModal(modalDialog(title = "Append rows to dataset",
                          textAreaInput("pasted_rows", NULL, rows = 8, width = "100%", placeholder = "2801,2026-01-04,3,14,22,31,40,9"),
                          footer = tagList(modalButton("Cancel"), actionButton("confirm_paste", "Append rows", class = "btn-primary"))))
  })
  
  observeEvent(input$confirm_paste, {
    txt <- trimws(input$pasted_rows); req(nzchar(txt))
    if (nchar(txt) > MAX_PASTE_CHARS) { showNotification("Pasted text is too large.", type = "error"); return() }
    sep <- if (grepl("\t", txt)) "\t" else if (grepl(";", txt)) ";" else ","
    has_header <- grepl("[A-Za-zΑ-Ωα-ω]", strsplit(txt, "\n")[[1]][1])
    d <- tryCatch(read.table(text = txt, sep = sep, header = has_header, stringsAsFactors = FALSE, strip.white = TRUE), error = function(e) NULL)
    if (is.null(d) || nrow(d) == 0) { showNotification("Could not parse pasted rows.", type = "error"); return() }
    if (!has_header && length(rv$batches) > 0) {
      base_cols <- setdiff(names(rv$batches[[length(rv$batches)]]), ".source_file")
      if (ncol(d) <= length(base_cols)) names(d) <- base_cols[seq_len(ncol(d))]
    }
    d$.source_file <- "pasted_rows"
    push_batches(list(d), "pasted_rows", append = TRUE)
    removeModal()
  })
  
  observeEvent(input$undo_batch, {
    if (length(rv$batches) > 0) {
      idx <- length(rv$batches)
      rv$batches <- rv$batches[-idx]
      rv$files <- rv$files[-idx]
    }
  })
  observeEvent(input$replace_data, {
    if (!is.null(input$upload)) {
      b <- safe_read(); req(b)
      push_batches(b, input$upload$name, append = FALSE)
    } else if (length(rv$batches) > 1) {
      idx <- length(rv$batches)
      push_batches(rv$batches[idx], rv$files[idx], append = FALSE)
    } else {
      showNotification("Upload a file first to replace the dataset.", type = "message")
    }
  })
  observeEvent(input$clear_files, {
    rv$batches <- list()
    rv$files <- character()
    rv$last_upload_sig <- NULL
  })
  
  raw <- reactive({
    req(length(rv$batches) > 0)
    d <- bind_batches(rv$batches, dedup = isTRUE(input$dedup))
    validate(need(nrow(d) <= MAX_ROWS, sprintf("The stacked dataset exceeds %d rows.", MAX_ROWS)))
    d
  })
  output$stack_info <- renderUI({
    if (!length(rv$files)) return(tags$small(class = "text-muted", "No files loaded."))
    tags$div(class = "small text-muted mb-2", tags$strong(paste0(length(rv$files), " batch(es) · ", nrow(raw()), " rows")), tags$br(), paste(rv$files, collapse = " + "))
  })
  rules <- reactive({
    if (input$game != "custom") {
      r <- GAMES[[input$game]]
      if (identical(input$game, "lotto") && isTRUE(input$lotto_omit_extra)) {
        r["bn"] <- 0L
        r["bm"] <- 0L
      }
      return(r)
    }
    n <- clamp_int(input$n, 2, 200); m <- clamp_int(input$m, 2, min(20, n))
    bn <- clamp_int(input$bn, 0, 200); bm <- clamp_int(input$bm, 0, min(2, bn))
    c(n = n, m = m, bn = bn, bm = bm)
  })
  
  sync_game_tabs <- function(r, reset_overview = FALSE) {
    is_proto <- identical(input$game, "proto")
    has_bonus <- !is_proto && isTRUE(r["bm"] > 0)
    has_euro_gap <- !is_proto && isTRUE(r["bm"] == 2)
    if (is_proto) {
      nav_hide("tabs", "gaps"); nav_show("tabs", "proto_clt")
      for (id in c("proto_mc_trials", "path_mc", "positions", "patterns")) nav_show("tabs", id)
    } else {
      nav_hide("tabs", "proto_clt")
      for (id in c("proto_mc_trials", "path_mc", "positions", "patterns")) nav_hide("tabs", id)
      nav_show("tabs", "gaps")
    }
    for (id in c("clt_all", "clt_corrected", "max")) nav_show("tabs", id)
    if (has_bonus) nav_show("tabs", "bonus") else nav_hide("tabs", "bonus")
    if (has_euro_gap) nav_show("tabs", "euro_gap") else nav_hide("tabs", "euro_gap")
    if (isTRUE(reset_overview)) nav_select("tabs", "overview")
  }
  observeEvent(input$game, {
    r <- rules()
    sync_game_tabs(r, reset_overview = TRUE)
    if (length(rv$batches) > 0) {
      d <- tryCatch(raw(), error = function(e) NULL)
      if (!is.null(d)) {
        nm <- setdiff(names(d), ".source_file")
        if (r["bm"] > 0) {
          if (identical(input$game, "euro") || r["bm"] == 2L) {
            g <- grep("^E[12]$|star|bonus", nm, value = TRUE, ignore.case = TRUE)
          } else {
            g <- grep("joker|bonus|extra|star|^E[12]$", nm, value = TRUE, ignore.case = TRUE)
          }
          updateSelectInput(session, "bonus", choices = nm, selected = head(g, r["bm"]))
        }
      }
    }
  }, ignoreInit = FALSE)
  observeEvent(input$lotto_omit_extra, {
    if (identical(input$game, "lotto")) sync_game_tabs(rules(), FALSE)
  }, ignoreInit = TRUE)
  observeEvent(list(input$n, input$m, input$bn, input$bm), { if (identical(input$game, "custom")) sync_game_tabs(rules(), FALSE) }, ignoreInit = TRUE)
  
  observeEvent(input$tabs, {
    session$sendCustomMessage("typeset_math", list())
  }, ignoreInit = FALSE)
  
  output$main_ui <- renderUI({
    d <- raw(); nm <- setdiff(names(d), ".source_file"); r <- rules()
    if (input$game == "proto") {
      g <- grep("^D[1-7]$", nm, value = TRUE, ignore.case = TRUE)
      if (length(g) < 7) g <- nm[seq_len(min(7, length(nm)))]
      selectInput("main", "PROTO: 7 digit columns or one combined", nm, selected = head(g, if (length(g) >= 7) 7 else 1), multiple = TRUE)
    } else {
      g <- grep("^N[0-9]+$|^num[0-9]+$", nm, value = TRUE, ignore.case = TRUE)
      if (length(g) < r["m"]) g <- setdiff(nm, c("Draw", "Date", "Joker", "Extra", "E1", "E2"))
      selectInput("main", "Main number columns", nm, selected = head(g, r["m"]), multiple = TRUE)
    }
  })
  output$bonus_ui <- renderUI({
    req(input$game != "proto")
    d <- raw()
    nm <- setdiff(names(d), ".source_file")
    r <- rules()
    if (r["bm"] <= 0) return(NULL)
    if (identical(input$game, "euro") || r["bm"] == 2L) {
      g <- grep("^E[12]$|star|bonus", nm, value = TRUE, ignore.case = TRUE)
      if (length(g) < r["bm"]) {
        extra <- setdiff(grep("joker|extra", nm, value = TRUE, ignore.case = TRUE), g)
        g <- c(g, extra)
      }
    } else {
      g <- grep("joker|bonus|extra|star|^E[12]$", nm, value = TRUE, ignore.case = TRUE)
    }
    sel <- head(g, r["bm"])
    if (length(sel) < r["bm"]) {
      rem <- setdiff(nm, c("Draw", "Date", paste0("N", 1:20), sel))
      sel <- head(c(sel, rem), r["bm"])
    }
    selectInput("bonus", "Bonus columns", nm, selected = sel, multiple = TRUE)
  })
  outputOptions(output, "main_ui", suspendWhenHidden = FALSE)
  outputOptions(output, "bonus_ui", suspendWhenHidden = FALSE)
  
  res <- eventReactive(input$run, {
    d <- raw(); r <- rules(); req(input$main)
    reps <- clamp_int(input$reps, 100, LIM$max_reps); seed <- clamp_int(input$seed, 1, 2000000000)
    trials <- clamp_int(input$trials, 50, LIM$max_trials)
    win_in <- clamp_int(input$window, 2, LIM$max_draws)
    if (input$game == "proto") {
      x <- if (length(input$main) == 1) proto_split(d[[input$main]]) else mat(d, input$main)
      good <- valid_proto(x); validate(need(any(good), "No valid PROTO rows"))
      x <- x[good, , drop = FALSE]
      w <- min(nrow(x), win_in)
      validate(need(nrow(x) <= LIM$max_draws, sprintf("At most %d valid draws per analysis.", LIM$max_draws)),
               need(within_budget(nrow(x), reps, 7), "Too many draws x repetitions; lower the repetitions."),
               need(as.numeric(trials) * nrow(x) <= LIM$max_trial_cells, "Too many draws x PROTO trials; lower the trials."))
      z <- withProgress(message = "Running PROTO diagnostics", engine_proto_stats(x, reps, trials, seed, w))
    } else {
      x <- mat(d, input$main); good <- valid(x, r["n"], r["m"]); b <- NULL
      if (r["bm"] > 0) {
        validate(need(!is.null(input$bonus) && length(input$bonus) == r["bm"], "Select the bonus columns"))
        b <- mat(d, input$bonus); good <- good & valid(b, r["bn"], r["bm"])
        if (r["bn"] == r["n"] && r["bm"] == 1) {
          good <- good & !vapply(seq_len(nrow(x)), function(i) isTRUE(b[i, 1] %in% x[i, ]), logical(1))
        }
      }
      validate(need(any(good), "No valid draws"))
      x <- x[good, , drop = FALSE]; if (!is.null(b)) b <- b[good, , drop = FALSE]
      w <- min(nrow(x), win_in)
      validate(need(nrow(x) <= LIM$max_draws, sprintf("At most %d valid draws per analysis.", LIM$max_draws)),
               need(within_budget(nrow(x), reps, r[["m"]] + r[["bm"]]), "Too many draws x repetitions; lower the repetitions."))
      z <- withProgress(message = "Running Monte Carlo diagnostics", engine_lottery_stats(x, b, r, reps, seed, w))
    }
    ids <- grep("^Draw$|^draw.id$", names(d), value = TRUE, ignore.case = TRUE)
    z$order_warning <- "Rows are analyzed in uploaded/stacked order. For rolling and autocorrelation tests, stack oldest to newest."
    z$duplicates <- if (length(ids)) sum(duplicated(d[[ids[1]]][good])) else NA_integer_
    z$total <- nrow(d); z$rejected <- sum(!good); z$is_proto <- input$game == "proto"
    z$game <- input$game; z$rules <- r; z$files <- rv$files; z$seed <- seed
    src_files <- unique(as.character(d$.source_file))
    mixed_sources <- length(src_files) > 1 && (
      (input$game == "tzoker" && any(grepl("euro", src_files, ignore.case = TRUE))) ||
        (input$game == "euro" && any(grepl("joker|tzoker", src_files, ignore.case = TRUE)))
    )
    if (isTRUE(mixed_sources)) {
      showNotification("Stacked files appear to mix different games; verify your game selection and column mapping.", type = "warning")
    }
    if (!z$is_proto && !is.null(b) && r["bn"] > 0 && max(b, na.rm = TRUE) < r["bn"] * 0.65) {
      showNotification(sprintf("Bonus column values max at %d (pool 1..%d); check bonus column mapping.", as.integer(max(b, na.rm = TRUE)), as.integer(r["bn"])), type = "warning")
    }
    z
  })
  
  tbl <- reactive({
    p <- res()$p
    data.frame(Test = names(p), `Monte Carlo p` = unname(p), `BH-adjusted p` = engine_bh_adjust(p), check.names = FALSE)
  })
  output$summary <- renderDT({
    d <- tbl(); if (!isTRUE(input$adjust)) d <- d[, 1:2]
    datatable(d, rownames = FALSE, options = list(dom = "tip", scrollX = TRUE)) |>
      formatSignif(columns = intersect(c("Monte Carlo p", "BH-adjusted p"), names(d)), digits = 4)
  })
  output$metrics <- renderUI({
    z <- res(); d <- tbl()
    bh_sig <- if (isTRUE(input$adjust)) sum(d[["BH-adjusted p"]] < 0.05, na.rm = TRUE) else NA_integer_
    layout_columns(col_widths = c(4, 4, 4),
                   value_box("Valid draws", z$N, theme = "primary"),
                   value_box("Rejected rows", z$rejected, theme = "secondary"),
                   value_box("BH p < 0.05", if (is.na(bh_sig)) "Off" else bh_sig, theme = "success"))
  })
  output$status <- renderPrint({
    if (!length(rv$files)) cat("Upload files, paste rows, then click Analyze")
    else cat("Accumulated", nrow(raw()), "rows across", length(rv$files), "batch(es):", paste(rv$files, collapse = ", "))
  })
  output$preview <- renderDT({ datatable(head(raw(), 50), options = list(scrollX = TRUE)) })
  output$quality <- renderPrint({
    z <- res()
    cat("Batches:", paste(z$files, collapse = " -> "), "\nImported:", z$total, " Valid:", z$N, " Rejected:", z$rejected,
        "\nDuplicate draw IDs:", if (is.na(z$duplicates)) "No recognized ID" else z$duplicates, "\n", z$order_warning, "\n")
  })
  
  plot_compare <- function(labels, obs, expected, title, xlab) {
    lbl <- as.character(labels)
    obs <- as.numeric(obs)
    expected <- as.numeric(expected)
    d <- data.frame(
      label = factor(rep(lbl, 2), levels = lbl),
      rate = c(obs, expected),
      series = factor(
        rep(c("Observed", "Theoretical (fair model)"), each = length(lbl)),
        levels = c("Observed", "Theoretical (fair model)")
      )
    )
    ggplot(d, aes(x = label, y = rate, fill = series)) +
      geom_col(position = position_dodge(width = 0.8), width = 0.74, colour = LAB_COLORS$border, linewidth = 0.35) +
      scale_fill_manual(
        values = c("Observed" = LAB_COLORS$observed, "Theoretical (fair model)" = LAB_COLORS$ideal),
        drop = FALSE
      ) +
      labs(title = title, x = xlab, y = "Proportion", fill = NULL) +
      theme_lab(base_size = 14)
  }
  
  output$gap_text <- renderPrint({
    z <- res(); req(!z$is_proto)
    cat("Minimum gap p =", signif(z$p["min_gap"], 4), "| consecutive-pair draw rate =", round(100 * z$consec_rate, 2), "%\n")
  })
  output$gap_plot <- renderPlot({
    z <- res(); req(!z$is_proto)
    k <- min(length(z$min_props), 12L)
    exp_p <- as.numeric(z$min_exp)[seq_len(k)]
    if (sum(exp_p, na.rm = TRUE) > 1.5) exp_p <- exp_p / z$N
    plot_compare(seq_len(k), z$min_props[seq_len(k)], exp_p, "Minimum adjacent gap", "Minimum gap")
  })
  
  output$max_text <- renderPrint({
    z <- res()
    cat("Max gap p =", signif(z$p["max_gap"], 4), "| mean max-gap p =", signif(z$p["mean_max_gap"], 4),
        "| observed mean =", round(z$obs_mean_max, 3), "| null mean =", round(z$null_mean_max, 3), "\n")
  })
  output$max_plot <- renderPlot({
    z <- res()
    if (z$is_proto) {
      rp <- z$rp
      exp_p <- as.numeric(rp$out_exp_max)
      if (sum(exp_p, na.rm = TRUE) > 1.5) exp_p <- exp_p / z$N
      plot_compare(0:8, engine_props(rp$out_obs_max, z$N), exp_p, "PROTO maximum digit gap", "Max gap")
    } else {
      k <- min(length(z$max_props), 20L)
      exp_p <- as.numeric(z$max_exp)[seq_len(k)]
      if (sum(exp_p, na.rm = TRUE) > 1.5) exp_p <- exp_p / z$N
      plot_compare(seq_len(k), z$max_props[seq_len(k)], exp_p, "Maximum adjacent gap", "Max gap")
    }
  })
  
  output$proto_gap_text <- renderPrint({
    z <- res(); req(z$is_proto)
    cat("Mean =", round(z$obs_mean, 3), "| SD =", round(z$obs_sd, 3), "| Z =", round(z$z_mean, 3), "| CLT p =", signif(z$clt_p, 4), "\n")
  })
  output$proto_gap_plot <- renderPlot({
    z <- res(); req(z$is_proto)
    pmf <- z$exact_pmf
    norm_df <- data.frame(sum = pmf$sum, density = dnorm(pmf$sum, mean = 31.5, sd = sqrt(57.75)))
    ggplot(data.frame(sum = z$sums), aes(x = sum)) +
      geom_histogram(aes(y = after_stat(density), fill = "Observed"), binwidth = 1, colour = LAB_COLORS$border, alpha = 0.75) +
      geom_line(data = pmf, aes(x = sum, y = probability, colour = "Exact PMF"), linewidth = 1.2) +
      geom_line(data = norm_df, aes(x = sum, y = density, colour = "Normal CLT"), linewidth = 1.0, linetype = "dashed") +
      scale_fill_manual(values = c("Observed" = LAB_COLORS$observed)) +
      scale_colour_manual(values = c("Exact PMF" = LAB_COLORS$exact, "Normal CLT" = LAB_COLORS$clt)) +
      labs(title = "PROTO 7-digit sum vs exact convolution PMF & CLT", x = "Sum", y = "Density", fill = NULL, colour = NULL) +
      theme_lab()
  })
  output$clt_quantiles <- renderDT({
    z <- res(); req(z$is_proto)
    probs <- c(0.01, 0.05, 0.1, 0.25, 0.5, 0.75, 0.9, 0.95, 0.99)
    d <- data.frame(Quantile = probs, Observed = engine_quantiles(z$sums, probs), Normal_approx = z$norm_quantiles)
    datatable(d, rownames = FALSE, options = list(dom = "t")) |> formatRound(c("Observed", "Normal_approx"), 2)
  })
  
  output$clt_all_text <- renderPrint({
    c_res <- res()$clt_corr
    cat("N =", c_res$N, "| mu =", round(c_res$mu, 3), "| var_S =", round(c_res$var_s, 3), "| FPC =", round(c_res$fpc, 4),
        "\nObs mean =", round(c_res$obs_mean, 3), "| Z_CLT =", round(c_res$z_clt, 3), "| p_CLT =", signif(c_res$p_clt, 4), "\n")
  })
  output$clt_all_plot <- renderPlot({
    zp <- res()$clt_corr$z_path
    d <- data.frame(n = seq_along(zp), z = zp)
    ggplot(d, aes(n, z)) + geom_line(colour = LAB_COLORS$observed, linewidth = 0.9) +
      geom_hline(yintercept = c(-1.96, 1.96), linetype = "dashed", colour = LAB_COLORS$alert) +
      labs(title = "Cumulative Z(n) path", x = "Draw index n", y = "Z(n)") + theme_lab()
  })
  
  output$clt_corr_text <- renderPrint({
    c_res <- res()$clt_corr
    cat("t-stat =", round(c_res$t_stat, 3), "| p_t =", signif(c_res$p_t, 4),
        "| centered bootstrap p =", signif(c_res$p_boot_centered, 4),
        "| excess kurtosis =", round(c_res$kurt_ex, 3),
        "| Small-N:", c_res$small_n, "\n")
  })
  output$clt_corr_table <- renderDT({
    c_res <- res()$clt_corr
    d <- data.frame(
      Check = c("CLT Z", "Student-t", "Centered bootstrap"),
      Statistic = c(c_res$z_clt, c_res$t_stat, NA_real_),
      p_value = c(c_res$p_clt, c_res$p_t, c_res$p_boot_centered)
    )
    datatable(d, rownames = FALSE, options = list(dom = "t")) |> formatSignif(c("Statistic", "p_value"), 4)
  })
  
  output$proto_trials_text <- renderPrint({
    tm <- res()$trial_means
    cat("Trials =", tm$trials, "| D_L2 =", signif(tm$d_l2, 4), " (p =", signif(tm$p_l2, 4), ")",
        "| D_sup =", signif(tm$d_sup, 4), " (p =", signif(tm$p_sup, 4), ")\n")
  })
  output$proto_trials_plot <- renderPlot({
    z <- res(); req(z$is_proto); tm <- z$trial_means
    d <- data.frame(n = seq_len(z$N), obs = z$obs_path, mc = tm$mc_mean_path)
    ggplot(d, aes(n)) +
      geom_line(aes(y = mc, colour = "MC mean"), linewidth = 1) +
      geom_line(aes(y = obs, colour = "Observed"), linewidth = 0.9) +
      scale_colour_manual(values = c("Observed" = LAB_COLORS$observed, "MC mean" = LAB_COLORS$ideal)) +
      labs(title = "PROTO cumulative Z path vs MC trial mean", x = "Draw index n", y = "Z(n)", colour = NULL) + theme_lab()
  })
  
  output$path_mc_text <- renderPrint({
    z <- res(); req(z$is_proto)
    cat("Observed sup |Z(n)| =", round(z$obs_sup, 3), "| 95% bound =", round(z$clt_c95, 3), "| p =", signif(z$clt_sup_p, 4), "\n")
  })
  output$path_mc_plot <- renderPlot({
    z <- res(); req(z$is_proto)
    d <- data.frame(n = seq_len(z$N), obs = z$obs_path, lo = z$clt_lo, hi = z$clt_hi)
    ggplot(d, aes(n)) +
      geom_ribbon(aes(ymin = lo, ymax = hi), fill = LAB_COLORS$ideal, alpha = 0.2) +
      geom_hline(yintercept = c(-z$clt_c95, z$clt_c95), linetype = "dashed", colour = LAB_COLORS$alert) +
      geom_line(aes(y = obs), colour = LAB_COLORS$observed, linewidth = 0.9) +
      labs(title = "Whole-path supremum envelope", x = "Draw index n", y = "Z(n)") + theme_lab()
  })
  
  output$roll_text <- renderPrint({
    z <- res()
    cat("Rolling scan p =", signif(z$p[if (z$is_proto) "roll" else "rolling_scan"], 4), "| window =", z$window, "\n")
  })
  output$roll_plot <- renderPlot({
    z <- res()
    d <- data.frame(n = seq_along(z$rolling), val = z$rolling)
    ggplot(d, aes(n, val)) + geom_line(colour = LAB_COLORS$observed, linewidth = 0.9) +
      labs(title = paste0("Rolling statistic (window = ", z$window, ")"), x = "Draw index", y = "Value") + theme_lab()
  })
  
  output$uniform_plot <- renderPlot({
    z <- res()
    if (z$is_proto) {
      lbl <- as.character(0:9)
      obs_c <- as.numeric(z$counts)
      exp_c <- z$N * 7 / 10
      d <- data.frame(item = factor(lbl, levels = lbl), count = obs_c)
      ggplot(d, aes(x = item, y = count)) +
        geom_col(width = 0.74, fill = LAB_COLORS$observed, colour = LAB_COLORS$border, linewidth = 0.35) +
        geom_hline(yintercept = exp_c, linetype = "dashed", colour = LAB_COLORS$ideal, linewidth = 0.9) +
        labs(title = "PROTO digit frequencies", subtitle = sprintf("Observed counts (dashed line: expected E = %.1f)", exp_c), x = "Digit", y = "Count") + theme_lab()
    } else {
      r <- z$rules
      n_pool <- as.integer(r["n"])
      m_pick <- as.integer(r["m"])
      exp_c <- z$N * m_pick / n_pool
      lbl <- as.character(seq_len(n_pool))
      obs_c <- as.numeric(z$maincounts)[seq_len(n_pool)]
      d <- data.frame(item = factor(lbl, levels = lbl), count = obs_c)
      ggplot(d, aes(x = item, y = count)) +
        geom_col(width = 0.74, fill = LAB_COLORS$observed, colour = LAB_COLORS$border, linewidth = 0.35) +
        geom_hline(yintercept = exp_c, linetype = "dashed", colour = LAB_COLORS$ideal, linewidth = 0.9) +
        labs(
          title = "Main number frequencies (without replacement)",
          subtitle = sprintf("Observed counts (dashed line: expected E = %.1f; descriptive QA plot)", exp_c),
          x = "Number", y = "Count"
        ) +
        theme_lab()
    }
  })
  
  output$bonus_explain <- renderPrint({
    z <- res(); req(!z$is_proto, !is.null(z$bonuscounts))
    b_picks <- as.integer(z$rules["bm"])
    bu <- if ("bonus_uniformity" %in% names(z$p)) z$p[["bonus_uniformity"]] else NA_real_
    if (identical(b_picks, 1L) && is.finite(bu)) {
      cat("Single-ball bonus draw: uniformity p =", signif(bu, 4),
          "| expected per value =", round(z$bonus_expected, 2), "\n")
    } else {
      cat("Multi-ball bonus draw: observed counts only (uniformity tests apply only to single-ball draws).\n",
          "Total bonus draws =", z$N * max(1L, b_picks), "| mean gap =", round(z$bonus_mean_gap, 3), "\n")
    }
  })
  output$bonus_plot <- renderPlot({
    z <- res(); req(!z$is_proto, !is.null(z$bonuscounts), length(z$bonuscounts) > 0)
    obs_c <- as.numeric(z$bonuscounts)
    lbl <- as.character(seq_along(obs_c))
    b_picks <- as.integer(z$rules["bm"])
    if (b_picks == 1L) {
      exp_c <- rep(as.numeric(z$bonus_expected), length(obs_c))
      d <- data.frame(
        val = factor(rep(lbl, 2), levels = lbl),
        count = c(obs_c, exp_c),
        series = factor(rep(c("Observed", "Theoretical (single-ball uniform)"), each = length(lbl)),
                        levels = c("Observed", "Theoretical (single-ball uniform)"))
      )
      ggplot(d, aes(x = val, y = count, fill = series)) +
        geom_col(position = position_dodge(width = 0.8), width = 0.74, colour = LAB_COLORS$border, linewidth = 0.35) +
        scale_fill_manual(values = c("Observed" = LAB_COLORS$observed, "Theoretical (single-ball uniform)" = LAB_COLORS$ideal), drop = FALSE) +
        labs(title = "Single-ball bonus counts vs uniform reference", x = "Bonus value", y = "Count", fill = NULL) + theme_lab()
    } else {
      d <- data.frame(val = factor(lbl, levels = lbl), count = obs_c)
      ggplot(d, aes(x = val, y = count)) +
        geom_col(width = 0.74, fill = LAB_COLORS$observed, colour = LAB_COLORS$border, linewidth = 0.35) +
        labs(title = "Bonus counts (observed only; multi-ball draw)", x = "Bonus value", y = "Count") + theme_lab()
    }
  })
  
  output$euro_explain <- renderPrint({
    z <- res(); req(!z$is_proto, !is.null(z$bonusgap))
    cat("Two-bonus gap p =", signif(z$p["bonus_min_gap"], 4), "| mean gap =", round(z$bonus_mean_gap, 3), "\n")
  })
  output$euro_plot <- renderPlot({
    z <- res(); req(!z$is_proto, !is.null(z$bonusgap))
    bn_max_gap <- max(1L, as.integer(z$bonus_pool) - 1L)
    k <- min(length(z$bonusgap), length(z$bonus_exp_gap), bn_max_gap)
    exp_p <- as.numeric(z$bonus_exp_gap)[seq_len(k)]
    if (sum(exp_p, na.rm = TRUE) > 1.5) exp_p <- exp_p / z$N
    plot_compare(seq_len(k), z$bonusgap[seq_len(k)], exp_p, "Bonus star gap |B2 - B1|", "Gap")
  })
  
  output$position_plot <- renderPlot({
    z <- res(); req(z$is_proto)
    exp_v <- z$N / 10
    res_mat <- engine_resid(as.numeric(z$pos_counts), exp_v, 0.1)
    pos_mat <- matrix(res_mat, nrow = 7, ncol = 10, byrow = TRUE)
    d <- expand.grid(digit = 0:9, pos = paste0("D", 1:7))
    d$resid <- as.numeric(t(pos_mat))
    ggplot(d, aes(pos, factor(digit), fill = resid)) +
      geom_tile(colour = "white") +
      scale_fill_gradient2(low = LAB_COLORS$observed, mid = "white", high = LAB_COLORS$alert, midpoint = 0) +
      labs(title = "PROTO per-position standardised residuals", x = "Position", y = "Digit", fill = "r") + theme_lab()
  })
  output$positions <- renderDT({
    z <- res(); req(z$is_proto)
    d <- data.frame(Position = paste0("D", 1:7), Chisq = z$rp$out_pos_chisq, Adj_Corr_Next = c(z$rp$out_adj_cors, NA_real_))
    datatable(d, rownames = FALSE, options = list(dom = "t")) |> formatRound(c("Chisq", "Adj_Corr_Next"), 3)
  })
  
  output$patterns_plot <- renderPlot({
    z <- res(); req(z$is_proto)
    plot_compare(1:7, engine_props(z$rp$out_obs_distinct, z$N), PROTO_REF$distinct, "Distinct digits per draw", "Distinct digits")
  })
  output$step_plot <- renderPlot({
    z <- res(); req(z$is_proto)
    obs_s <- engine_props(z$rp$out_seq_counts, max(1, z$N * 6))
    plot_compare(0:9, obs_s, PROTO_REF$steps, "Adjacent digit step sizes", "|D_{j+1} - D_j|")
  })
  output$even_plot <- renderPlot({
    z <- res(); req(z$is_proto)
    plot_compare(0:7, engine_props(z$rp$out_obs_even, z$N), BINOM7_THEORY, "Even digits per draw", "Count")
  })
  output$high_plot <- renderPlot({
    z <- res(); req(z$is_proto)
    plot_compare(0:7, engine_props(z$rp$out_obs_high, z$N), BINOM7_THEORY, "High digits (5-9) per draw", "Count")
  })
  
  # --- downloads
  output$csv <- downloadHandler(filename = function() paste0("lottery_", Sys.Date(), ".csv"),
                                content = function(file) write.csv(tbl(), file, row.names = FALSE))
  output$report <- downloadHandler(
    filename = function() paste0("lottery_", Sys.Date(), ".html"),
    content = function(file) {
      z <- res(); d <- tbl()
      rows <- paste(apply(d, 1, function(v) paste0("<tr>", paste0("<td>", htmltools::htmlEscape(as.character(v)), "</td>", collapse = ""), "</tr>")), collapse = "")
      head <- paste0("<tr>", paste0("<th>", htmltools::htmlEscape(names(d)), "</th>", collapse = ""), "</tr>")
      meta <- sprintf("<p>Game: %s | valid draws: %d | rejected: %d | repetitions: %d | seed: %d | files: %s</p>",
                      htmltools::htmlEscape(z$game), z$N, z$rejected, z$reps, z$seed, htmltools::htmlEscape(paste(z$files, collapse = ", ")))
      writeLines(paste0("<!doctype html><meta charset='utf-8'><title>Lottery audit</title><h2>Lottery audit</h2>", meta,
                        "<table border='1' cellpadding='4'>", head, rows, "</table>",
                        "<p><i>Diagnostics test compatibility with a fair-draw model; they do not prove fraud or certify fairness. ",
                        "Monte Carlo p = (1 + exceedances)/(B + 1). BH-adjusted values are exploratory because the tests overlap.</i></p>"),
                 file, useBytes = TRUE)
    })
}

shinyApp(ui, server)