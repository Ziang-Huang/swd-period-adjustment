# ==============================================================================
# swd_figures.R - Stage 2: results summary + publication-quality figures
#                 (results_v2 CSVs -> tables/figures)
# Usage: place one level above results_v2/ and source; figures (800 dpi TIFF) go to figures_v2/
# Style switch: theme_swd(style = "stata")  -> full box, inward ticks, no grid
#                                               (STATA-like academic look)
#               theme_swd(style = "classic") -> replicates the thesis' theme_classic look
#
# v2.2 changes (2026-09-20): FIXED critical bug introduced in v2 -- the four plot
#   functions called theme_swd(style) POSITIONALLY, sending "stata" into the
#   first formal argument base_size (professor's v1.2 used the named form
#   theme_swd(style = style), which is why v1.2 ran and v2/v2.1 crashed with
#   "base_size/2 non-numeric" / "element_text @size ... not <character>").
#   All four plot functions now pass style by name; theme_swd() gains a guard.
# v2.1 changes (2026-09-20): theme_swd() no longer passes base_size to
#   theme_bw()/theme_classic(); font sizes set directly through theme() elements
#   (kept: harmless on all ggplot2 versions).
# v2 changes (2026-09-20):
#   [1] plot_dose_response() carries bootstrap 95% CIs (helper boot_inflation_ci)
#   [2] inflation_summary.csv gains infl_lo / infl_hi columns (new Table 4.5 source)
#   [3] legends of power-curve / cross-outcome / dose-response figures moved to
#       the bottom (width reduced 8 -> 7 in); ICC-sensitivity figure unchanged
# ==============================================================================

suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2); library(gridExtra) })
source("swd_core.R")   # only for helpers; comment out if unnecessary

dir.create("figures_v2", showWarnings = FALSE)

COL_CORRECT <- "steelblue"   # matches the thesis figures
COL_OVERFIT <- "maroon"
COL_BIN     <- "#B22222"     # binary (red)
COL_CONT    <- "#1f77b4"     # continuous (blue)

# --------------------------- Theme --------------------------------------------
theme_swd <- function(base_size = 10, style = c("stata", "classic")) {
  # guard: catch the classic misuse theme_swd("stata") (positional arg -> base_size)
  if (!is.numeric(base_size))
    stop("base_size must be numeric. Did you mean theme_swd(style = \"stata\")?")
  style <- match.arg(style)
  if (style == "classic") {
    return(theme_classic() + theme(
      text          = element_text(size = base_size),
      axis.text     = element_text(size = base_size - 1),
      axis.title    = element_text(size = base_size),
      legend.position = "right", legend.title = element_blank(),
      plot.title    = element_text(size = base_size + 2, hjust = 0),
      plot.subtitle = element_text(size = base_size, hjust = 0)))
  }
  # --- STATA-like academic style: full box + inward ticks + no grid ---
  theme_bw() + theme(
    text              = element_text(size = base_size),
    panel.grid        = element_blank(),
    panel.border      = element_rect(fill = NA, colour = "black", linewidth = 0.6),
    axis.ticks        = element_line(colour = "black", linewidth = 0.4),
    axis.ticks.length = unit(-0.12, "cm"),                      # inward ticks
    axis.text.x       = element_text(margin = margin(t = 0.30, unit = "cm"), size = base_size - 1),
    axis.text.y       = element_text(margin = margin(r = 0.30, unit = "cm"), size = base_size - 1),
    axis.title        = element_text(size = base_size),
    legend.position   = "right", legend.title = element_blank(),
    legend.background = element_blank(),
    plot.title        = element_text(size = base_size + 2, hjust = 0),
    plot.subtitle     = element_text(size = base_size, hjust = 0),
    plot.margin       = margin(8, 12, 8, 8))
}

# --------------------------- Data ingestion ------------------------------------
read_results <- function(dir = "results_v2") {
  files <- list.files(dir, pattern = "^power_.*\\.csv$", full.names = TRUE)
  bind_rows(lapply(files, function(f) {
    # power_<outcome>_<Jp>_icc<x>.csv -- the icc value may contain a decimal
    # point (e.g. icc0.05), so split on "_" and strip the ".csv" suffix
    # instead of splitting on "." (the old split truncated "0.1" -> "0")
    nm <- sub("\\.csv$", "", basename(f))
    parts <- strsplit(nm, "_")[[1]]
    read.csv(f) %>% mutate(outcome = parts[2], J = as.integer(sub("p", "", parts[3])),
                           icc = as.numeric(sub("icc", "", parts[4])))
  })) %>% mutate(outcome = factor(outcome, levels = c("binary", "continuous"),
                                  labels = c("Binary (Cohen's h)", "Continuous (Cohen's d)")))
}

# --------------------------- Derived quantities: 80% thresholds, inflation -----
#' Linear interpolation of the effect size giving 80% power
es_at_80 <- function(es, power) {
  if (max(power, na.rm = TRUE) < 80) return(NA_real_)          # never reaches 80%
  if (min(power, na.rm = TRUE) >= 80) {                        # already >=80% at first point
    warning("curve already >=80% at the smallest effect size"); return(min(es))
  }
  approx(power, es, xout = 80, ties = "ordered", rule = 1)$y
}

summarise_cell <- function(df) {
  df %>% group_by(outcome, J, icc) %>% summarise(
    es80_correct  = es_at_80(es, power_correct),
    es80_overfit  = es_at_80(es, power_overfit),
    inflation     = es80_overfit / es80_correct,
    max_power_loss = max(power_correct - power_overfit, na.rm = TRUE),
    conv_min      = min(conv_correct, conv_overfit), .groups = "drop")
}

# --------------------------- [v2-1/2] Bootstrap CI for inflation factors -------
#' Parametric bootstrap: at each grid point resample simulated power as
#' Binomial(n_sims, p_hat)/n_sims, re-interpolate es80 for both models, rebuild
#' the inflation factor; percentile CI from B replicates. Fixed seed -> reproducible.
boot_inflation_ci <- function(dat, B = 20000, seed = 20260920, n_sims = 1000) {
  set.seed(seed)
  dat %>% group_by(outcome, J, icc) %>% group_modify(~{
    g  <- .x %>% arrange(es)
    es <- g$es
    pc <- g$power_correct / 100
    po <- g$power_overfit / 100
    infl <- replicate(B, {
      e_c <- es_at_80(es, rbinom(length(es), n_sims, pc) / n_sims * 100)
      e_o <- es_at_80(es, rbinom(length(es), n_sims, po) / n_sims * 100)
      if (is.na(e_c) || is.na(e_o) || e_c <= 0) NA_real_ else e_o / e_c
    })
    infl <- infl[is.finite(infl)]
    tibble(infl_lo = unname(quantile(infl, 0.025)),
           infl_hi = unname(quantile(infl, 0.975)))
  }) %>% ungroup()
}

# --------------------------- Figure 1: power curves (cf. thesis Figs 4.1/4.2) --
plot_power_curve <- function(df, style = "stata", save = TRUE) {
  cfg <- df %>% distinct(outcome, J, icc)
  lab <- sprintf("%s | %d periods | I=24 | ICC=%.2f | n=140/cell", cfg$outcome, cfg$J, cfg$icc)
  p <- ggplot(df, aes(es)) +
    geom_hline(yintercept = 80, linetype = "dashed", linewidth = 0.5) +
    geom_line(aes(y = power_correct, colour = "Correct model"), linewidth = 0.8) +
    geom_point(aes(y = power_correct, colour = "Correct model"), size = 2.2) +
    geom_line(aes(y = power_overfit, colour = "Over-fitted model"), linewidth = 0.8) +
    geom_point(aes(y = power_overfit, colour = "Over-fitted model"), size = 2.2) +
    scale_colour_manual(values = c("Correct model" = COL_CORRECT,
                                   "Over-fitted model" = COL_OVERFIT)) +
    scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 20)) +
    labs(title = sprintf("Simulated Power: %d-Period Stepped Wedge Design", cfg$J),
         subtitle = lab, x = "Standardized effect size (h / d)", y = "Power (%)") +
    theme_swd(style = style) + theme(legend.position = "bottom")  # [v2.2] named arg
  if (save) ggsave(sprintf("figures_v2/power_%s_%dp_icc%.2f.tiff",
                           tolower(cfg$outcome), cfg$J, cfg$icc),
                   p, width = 7, height = 6, dpi = 800,
                   device = "tiff", compression = "lzw")
  p
}

# --------------------------- Figure 2: cross-outcome panel (cf. Fig 4.3) -------
plot_cross_outcome <- function(dat, J_val, icc_val = 0.10, style = "stata", save = TRUE) {
  sub <- dat %>% filter(J == J_val, icc == icc_val)
  p <- ggplot(sub, aes(es, power_overfit)) +
    geom_hline(yintercept = 80, linetype = "dashed", linewidth = 0.5) +
    geom_line(aes(colour = outcome), linewidth = 0.9) +
    geom_point(aes(colour = outcome), size = 2.2) +
    scale_colour_manual(values = c("Binary (Cohen's h)" = COL_BIN,
                                   "Continuous (Cohen's d)" = COL_CONT)) +
    scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 20)) +
    labs(title = sprintf("Standardized Cross-Outcome Comparison: %d-Period Design", J_val),
         subtitle = sprintf("Over-fitted model | I=24 | ICC=%.2f | n=140/cell | comparable scales", icc_val),
         x = "Standardized effect size (h / d)", y = "Power (%)") +
    theme_swd(style = style) + theme(legend.position = "bottom")  # [v2.2] named arg
  if (save) ggsave(sprintf("figures_v2/cross_outcome_%dp_icc%.2f.tiff", J_val, icc_val),
                   p, width = 7, height = 6, dpi = 800,
                   device = "tiff", compression = "lzw")
  p
}

# --------------------------- Figure 3: dose-response curve (new; replaces the
#                            "six-period sweet spot" narrative) -----------------
#' summ must contain infl_lo / infl_hi (from boot_inflation_ci); otherwise the
#' function degrades gracefully to the CI-free plot.
plot_dose_response <- function(summ, style = "stata", save = TRUE) {
  d <- summ %>% filter(icc == 0.10)
  has_ci <- all(c("infl_lo", "infl_hi") %in% names(d))
  p <- ggplot(d, aes(J, inflation)) +
    geom_hline(yintercept = 1, linetype = "dotted", linewidth = 0.5) +
    { if (has_ci) geom_errorbar(aes(ymin = infl_lo, ymax = infl_hi, colour = outcome),
                                width = 0.12, linewidth = 0.7) } +   # [v2-1] bootstrap CI
    geom_line(aes(colour = outcome), linewidth = 0.9) +
    geom_point(aes(colour = outcome), size = 2.6) +
    scale_colour_manual(values = c("Binary (Cohen's h)" = COL_BIN,
                                   "Continuous (Cohen's d)" = COL_CONT)) +
    scale_x_continuous(breaks = sort(unique(d$J))) +
    labs(title = "Over-Adjustment Penalty vs. Number of Periods",
         subtitle = "Inflation factor at 80% power (bootstrap 95% CI) | I=24 | ICC=0.10 | canonical SWD",
         x = "Number of periods (J)", y = "Effect-size inflation factor (x)") +
    theme_swd(style = style) + theme(legend.position = "bottom")  # [v2.2] named arg
  if (save) ggsave("figures_v2/dose_response.tiff", p, width = 7, height = 6,
                   dpi = 800, device = "tiff", compression = "lzw")
  p
}

# --------------------------- Figure 4: ICC sensitivity (cf. Fig 4.4) -----------
plot_icc_sensitivity <- function(summ, style = "stata", save = TRUE) {
  d <- summ %>% mutate(icc_f = factor(sprintf("ICC=%.2f", icc), levels = sprintf("ICC=%.2f", c(0.05, 0.10, 0.20))))
  p <- ggplot(d, aes(factor(J), inflation, fill = icc_f)) +
    geom_col(position = "dodge", width = 0.75, colour = "black", linewidth = 0.3) +
    facet_wrap(~outcome, nrow = 1) +
    geom_hline(yintercept = 1, linetype = "dotted", linewidth = 0.5) +
    labs(title = "ICC Sensitivity of the Over-Adjustment Penalty",
         subtitle = "Inflation factor at 80% power | I=24 | full simulation (no extrapolation)",
         x = "Number of periods (J)", y = "Inflation factor (x)", fill = NULL) +
    theme_swd(style = style) + theme(legend.position = "bottom")  # [v2.2] named arg
  if (save) ggsave("figures_v2/icc_sensitivity.tiff", p, width = 9, height = 5.5,
                   dpi = 800, device = "tiff", compression = "lzw")
  p
}

# --------------------------- One-call generation --------------------------------
make_all_figures <- function(dir = "results_v2", style = "stata") {
  dat  <- read_results(dir)
  summ <- summarise_cell(dat) %>%
    left_join(boot_inflation_ci(dat), by = c("outcome", "J", "icc"))   # [v2-2] attach CIs
  write.csv(summ, "figures_v2/inflation_summary.csv", row.names = FALSE)  # incl. infl_lo/infl_hi

  for (jv in sort(unique(dat$J))) for (oc in levels(dat$outcome))
    plot_power_curve(dat %>% filter(J == jv, icc == 0.10, outcome == oc), style = style)
  for (jv in sort(unique(dat$J)))
    plot_cross_outcome(dat, jv, 0.10, style = style)
  plot_dose_response(summ, style = style)
  plot_icc_sensitivity(summ, style = style)
  cat("=== figures written to figures_v2/ ===\n")
  print(summ)
}
# --------------------------- Auto-run when sourced ------------------------------
# Generate all figures directly with:
#   source("swd_figures_800dpi_tiff.R")
# Uses results_v2/ and the STATA-like style by default; change "stata" to
# "classic" below to replicate the thesis look.
make_all_figures(dir = "results_v2", style = "stata")
