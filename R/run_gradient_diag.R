# ==============================================================================
# run_gradient_diag.R — convergence-diagnostic rerun (internal pre-submission
#   reviewer comment 2.5(c))
# Background: the main study's run_point kept only the reject/conv booleans;
#   g_correct / g_overfit (per-rep maximum absolute gradient component)
#   returned by power_step_* were discarded, so the existing result files
#   cannot yield gradient distributions. This script refits both models on
#   the 24 main cells x es in {0, es80} (two representative points) x 1000
#   reps and retains the gradient diagnostics, producing per-cell P50/P95/max
#   summary tables (Supplement Table S2). Compute is about 6% of the main
#   study (a few hours).
# Usage: place in D:\swd_manuscript_revision1\ (same level as swd_core.R, with
#   results_v2/ present); open this file in RStudio and click Source.
#   Checkpoint resume: results_rev/GRAD/.
# ==============================================================================

suppressPackageStartupMessages({ library(future); library(furrr); library(progressr)
                                 library(dplyr); library(tidyr) })
source("swd_core.R")

MASTER_SEED <- 20261123
N_WORKERS   <- 6
OUT_ROOT    <- file.path("results_rev", "GRAD"); dir.create(OUT_ROOT, showWarnings = FALSE, recursive = TRUE)

p2_from_h <- function(es, P1 = 0.09177) sin(asin(sqrt(P1)) + es / 2)^2

lookup_es80 <- function(results_dir = "results_v2", outcome, J, icc) {
  d <- read.csv(file.path(results_dir, sprintf("power_%s_%dp_icc%s.csv", outcome, J, icc)))
  ok <- !duplicated(d$power_correct)
  approx(d$power_correct[ok], d$es[ok], xout = 80, rule = 1)$y
}

# single-point diagnostic: keep per-rep max gradient and convergence flags
diag_point <- function(outcome, J, icc, es_val, n_sims = 1000) {
  design <- create_swd_design(24, J, 140, 2)
  fn <- function(i) {
    if (outcome == "binary") {
      r <- power_step_binary(P1 = 0.09177, P2 = p2_from_h(es_val),
                             tau2 = icc_to_tau2_binary(icc), design_data = design)
    } else {
      r <- power_step_continuous(d = es_val, sigma2_u = icc_to_sigma2_cont(icc),
                                 design_data = design)
    }
    c(g_correct = r$g_correct, g_overfit = r$g_overfit,
      conv_correct = r$conv_correct, conv_overfit = r$conv_overfit)
  }
  set.seed(MASTER_SEED, kind = "L'Ecuyer-CMRG")
  reps <- future_map_dfr(1:n_sims, fn, .options = furrr_options(seed = TRUE))
  qs <- function(x) quantile(x, c(.5, .95), na.rm = TRUE)
  tibble(
    outcome = outcome, J = J, icc = icc, es = es_val, n = n_sims,
    g_correct_p50   = qs(reps$g_correct)[1],  g_correct_p95   = qs(reps$g_correct)[2],
    g_correct_max   = max(reps$g_correct, na.rm = TRUE),
    g_overfit_p50   = qs(reps$g_overfit)[1],  g_overfit_p95   = qs(reps$g_overfit)[2],
    g_overfit_max   = max(reps$g_overfit, na.rm = TRUE),
    share_correct_gt_0.01   = mean(reps$g_correct > 0.01, na.rm = TRUE) * 100,
    share_overfit_gt_0.01   = mean(reps$g_overfit > 0.01, na.rm = TRUE) * 100,
    share_correct_gt_0.1    = mean(reps$g_correct > 0.1, na.rm = TRUE) * 100,
    share_overfit_gt_0.1    = mean(reps$g_overfit > 0.1, na.rm = TRUE) * 100,
    conv_correct  = mean(reps$conv_correct) * 100,
    conv_overfit  = mean(reps$conv_overfit) * 100
  )
}

plan(multisession, workers = max(1, min(N_WORKERS, availableCores() - 2)))
handlers(global = TRUE); handlers("progress")

grid <- tidyr::crossing(outcome = c("binary", "continuous"), J = c(4, 5, 7, 9),
                        icc = c(0.05, 0.10, 0.20))
for (k in seq_len(nrow(grid))) {
  cfg <- grid[k, ]
  es80 <- lookup_es80("results_v2", cfg$outcome, cfg$J, cfg$icc)
  for (es_val in c(0, es80)) {
    tag <- sprintf("%s_%dp_icc%g_es%.4f", cfg$outcome, cfg$J, cfg$icc, es_val)
    ckpt <- file.path(OUT_ROOT, paste0("grad_", tag, ".rds"))
    if (file.exists(ckpt)) next
    summ <- diag_point(cfg$outcome, cfg$J, cfg$icc, es_val)
    saveRDS(summ, ckpt)
    write.csv(summ, file.path(OUT_ROOT, paste0("grad_", tag, ".csv")), row.names = FALSE)
    cat(sprintf("[GRAD %d/%d] %s done\n", k, nrow(grid), tag))
  }
}
plan(sequential)
cat("\n=== GRADIENT DIAGNOSTICS COMPLETE (results_rev/GRAD/) ===\n")
cat("merge: bind_rows(lapply(list.files('results_rev/GRAD', '*.csv', full.names=TRUE), read.csv))\n")
