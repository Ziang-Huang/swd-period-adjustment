# ==============================================================================
# run_revisions_scan.R - Driver for revision-round modules (2026-11-22)
#   run_B3R()  interaction-model rerun, estimand = mean effect over periods 2..J-1
#   run_FE()   cluster FE + treatment-by-period under control-only trend
#   run_BR()   binary baseline-rate sensitivity at fixed standardized h
# Checkpoints: results_rev/{B3R,FE,BR}. Seed re-anchored per cell (reproducible
# in isolation). Run AFTER results_v2/ exists (es80 lookup).
# ==============================================================================

suppressPackageStartupMessages({ library(future); library(furrr); library(progressr)
                                 library(dplyr); library(tidyr) })
source("swd_core.R"); source("swd_extensions.R"); source("swd_revisions.R")

MASTER_SEED <- 20261122
N_WORKERS   <- 6
ICC_MAIN    <- 0.10
OUT_ROOT    <- "results_rev"; dir.create(OUT_ROOT, showWarnings = FALSE, recursive = TRUE)

p2_from_h <- function(es, P1 = 0.09177) sin(asin(sqrt(P1)) + es / 2)^2

lookup_es80 <- function(results_dir = "results_v2", outcome, J, icc = ICC_MAIN) {
  d <- read.csv(file.path(results_dir, sprintf("power_%s_%dp_icc%s.csv", outcome, J, icc)))
  if (max(d$power_correct) < 80) return(NA_real_)
  ok <- !duplicated(d$power_correct)   # collapse the 100%-power plateau
  approx(d$power_correct[ok], d$es[ok], xout = 80, rule = 1)$y
}

# ==============================================================================
# B3R: control-only scenario, three models, common estimand
# ==============================================================================
run_B3R <- function(n_sims = 2000, J_vals = c(4, 9), mags = c(0.1, 0.2)) {
  outdir <- file.path(OUT_ROOT, "B3R"); dir.create(outdir, showWarnings = FALSE)
  grid <- tidyr::crossing(outcome = c("binary", "continuous"), J = J_vals, magnitude = mags) %>%
    mutate(cell_id = sprintf("%s_%dp_m%04.2f", outcome, J, magnitude))
  es80 <- c(binary_4  = lookup_es80(outcome = "binary",  J = 4),
            binary_9  = lookup_es80(outcome = "binary",  J = 9),
            continuous_4 = lookup_es80(outcome = "continuous", J = 4),
            continuous_9 = lookup_es80(outcome = "continuous", J = 9))
  for (k in seq_len(nrow(grid))) {
    cfg <- grid[k, ]; ckpt <- file.path(outdir, paste0("ckpt_", cfg$cell_id, ".rds"))
    if (file.exists(ckpt)) next
    design <- create_swd_design(24, cfg$J, 140, 2)
    es <- unname(es80[paste(cfg$outcome, cfg$J, sep = "_")])
    tf <- sc_control_only(cfg$magnitude)
    fn <- if (cfg$outcome == "binary") {
      P2 <- p2_from_h(es)
      function(i) b3r_step_binary(0.09177, P2, tf, icc_to_tau2_binary(ICC_MAIN), design)
    } else {
      function(i) b3r_step_continuous(es, tf, icc_to_sigma2_cont(ICC_MAIN), design)
    }
    set.seed(MASTER_SEED, kind = "L'Ecuyer-CMRG")
    reps <- future_map(1:n_sims, fn, .options = furrr_options(seed = TRUE))
    summ <- summarise_b3r_cell(reps) %>% mutate(outcome = cfg$outcome, J = cfg$J,
                                                magnitude = cfg$magnitude, es_fixed = es, .before = 1)
    saveRDS(summ, ckpt)
    write.csv(summ, file.path(outdir, paste0("b3r_", cfg$cell_id, ".csv")), row.names = FALSE)
    cat(sprintf("[B3R %d/%d] %s done | bias2=%.3f mse2=%.4f\n",
                k, nrow(grid), cfg$cell_id, summ$bias2, summ$mse2))
  }
}

# ==============================================================================
# FE: cluster FE + treatment-by-period, same estimand (targets precomputed to
# keep the L'Ecuyer stream clean)
# ==============================================================================
run_FE <- function(n_sims = 2000, J_vals = c(4, 9), mags = c(0.1, 0.2)) {
  outdir <- file.path(OUT_ROOT, "FE"); dir.create(outdir, showWarnings = FALSE)
  grid <- tidyr::crossing(is_bin = c(FALSE, TRUE), J = J_vals, magnitude = mags) %>%
    mutate(outcome = ifelse(is_bin, "binary", "continuous"),
           cell_id = sprintf("%s_%dp_m%04.2f", outcome, J, magnitude))
  es80 <- c(binary_4  = lookup_es80(outcome = "binary",  J = 4),
            binary_9  = lookup_es80(outcome = "binary",  J = 9),
            continuous_4 = lookup_es80(outcome = "continuous", J = 4),
            continuous_9 = lookup_es80(outcome = "continuous", J = 9))
  for (k in seq_len(nrow(grid))) {
    cfg <- grid[k, ]; ckpt <- file.path(outdir, paste0("ckpt_", cfg$cell_id, ".rds"))
    if (file.exists(ckpt)) next
    design <- create_swd_design(24, cfg$J, 140, 2)
    es <- unname(es80[paste(cfg$outcome, cfg$J, sep = "_")])
    tf <- sc_control_only(cfg$magnitude)
    if (cfg$is_bin) {
      P2 <- p2_from_h(es)
      bt <- pd_target_binary(0.09177, P2, cfg$magnitude, icc_to_tau2_binary(ICC_MAIN), cfg$J)
      fn <- function(i) fe_step(TRUE, P1 = 0.09177, P2 = P2, trend_fn = tf, beta_true = bt,
                                tau2 = icc_to_tau2_binary(ICC_MAIN), design_data = design)
    } else {
      bt <- es * sqrt(icc_to_sigma2_cont(ICC_MAIN) + 1)
      fn <- function(i) fe_step(FALSE, d = es, trend_fn = tf, beta_true = bt,
                                sigma2_u = icc_to_sigma2_cont(ICC_MAIN), design_data = design)
    }
    set.seed(MASTER_SEED, kind = "L'Ecuyer-CMRG")
    reps <- future_map(1:n_sims, fn, .options = furrr_options(seed = TRUE))
    summ <- summarise_fe_cell(reps) %>% mutate(outcome = cfg$outcome, J = cfg$J,
                                               magnitude = cfg$magnitude, es_fixed = es,
                                               beta_target = bt, .before = 1)
    saveRDS(summ, ckpt)
    write.csv(summ, file.path(outdir, paste0("fe_", cfg$cell_id, ".csv")), row.names = FALSE)
    cat(sprintf("[FE %d/%d] %s done | biasF=%.4f (target %.4f)\n",
                k, nrow(grid), cfg$cell_id, summ$biasF, bt))
  }
}

# ==============================================================================
# BR: binary baseline-rate sensitivity, fixed standardized h (the main-study
# es80 values), scanning gamma on the logit scale
# ==============================================================================
run_BR <- function(n_sims = 2000, J_vals = c(4, 9), P1s = c(0.05, 0.20),
                   gammas = c(0, .05, .10, .15, .20, .30)) {
  outdir <- file.path(OUT_ROOT, "BR"); dir.create(outdir, showWarnings = FALSE)
  es80 <- c(`4` = lookup_es80(outcome = "binary", J = 4), `9` = lookup_es80(outcome = "binary", J = 9))
  grid <- tidyr::crossing(J = J_vals, P1 = P1s, magnitude = gammas) %>%
    mutate(cell_id = sprintf("binary_%dp_P1%03.0f_m%04.2f", J, P1 * 100, magnitude))
  for (k in seq_len(nrow(grid))) {
    cfg <- grid[k, ]; ckpt <- file.path(outdir, paste0("ckpt_", cfg$cell_id, ".rds"))
    if (file.exists(ckpt)) next
    design <- create_swd_design(24, cfg$J, 140, 2)
    es <- unname(es80[as.character(cfg$J)])
    fn <- function(i) trend_step_binary(cfg$P1, p2_from_h(es, cfg$P1), sc_linear(cfg$magnitude),
                                        icc_to_tau2_binary(ICC_MAIN), design)
    set.seed(MASTER_SEED, kind = "L'Ecuyer-CMRG")
    reps <- future_map(1:n_sims, fn, .options = furrr_options(seed = TRUE))
    summ <- summarise_trend_cell(reps) %>% mutate(outcome = "binary", J = cfg$J, P1 = cfg$P1,
                                                  scenario = "linear", magnitude = cfg$magnitude,
                                                  es_fixed = es, .before = 1)
    saveRDS(summ, ckpt)
    write.csv(summ, file.path(outdir, paste0("br_", cfg$cell_id, ".csv")), row.names = FALSE)
    cat(sprintf("[BR %d/%d] %s done\n", k, nrow(grid), cfg$cell_id))
  }
}

plan(multisession, workers = max(1, min(N_WORKERS, availableCores() - 2)))
handlers(global = TRUE); handlers("progress")
run_B3R(); run_FE(); run_BR()
plan(sequential)
cat("\n=== REVISION SIMULATIONS COMPLETE (results_rev/) ===\n")
