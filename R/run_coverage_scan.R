# ==============================================================================
# run_coverage_scan.R - Extension B1C: Wald 95% coverage under linear trends
# (added 2026-11-28 for revision 2; complements extension B1)
#
# Design: identical to B1 (I = 24, K = 140, ICC = 0.10, effect fixed at the
# unadjusted es80; linear trend sc_linear(gamma); 2,000 replications per cell;
# same convergence rule; same replicate engines trend_step_binary /
# trend_step_continuous from swd_extensions.R).
# Cells: the 24 original B1 cells (outcome x J in {4,9} x gamma in
# {0, 0.05, 0.10, 0.15, 0.20, 0.30}) plus 4 cells at the closed-form break-even
# magnitude gamma* of main-text Table 3 (binary: 0.0443 at J=4, 0.0115 at J=9;
# continuous: 0.0136 at J=4, 0.0033 at J=9; scenario label "linear_star").
# Coverage: share of converged replicates with
# |beta_hat - beta_true| <= qnorm(0.975) * se_hat (two-sided Wald 95%).
# Reproducibility: L'Ecuyer-CMRG master seed below; per-task subseeds via
# furrr_options(seed = TRUE); worker count does not affect results.
# Software: R 4.5.2, lme4 1.1-38 (main study used R 4.4.3, lme4 1.1-35).
# ==============================================================================

suppressPackageStartupMessages({
  library(future); library(furrr); library(dplyr); library(tidyr)
})
source("R/swd_core.R")
source("R/swd_extensions.R")

COV_MASTER_SEED <- 88712309
N_SIMS   <- 2000L
N_WORKERS <- 18
OUT_DIR  <- "Results/coverage"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# Exact es80 values used in the original B1 cells (from the deposited
# trend_*_m0.00.csv files, column es_fixed)
es80 <- list(
  binary      = c(`4` = 0.0496521739130435, `9` = 0.0358910891089109),
  continuous  = c(`4` = 0.0506043956043956, `9` = 0.0359183673469388)
)
# Closed-form break-even magnitudes (main-text Table 3 / Supplement Table S5B)
gamma_star <- list(
  binary     = c(`4` = 0.0443, `9` = 0.0115),
  continuous = c(`4` = 0.0136, `9` = 0.0033)
)

cells <- crossing(outcome = c("binary", "continuous"), J = c(4L, 9L),
                  magnitude = c(0, 0.05, 0.10, 0.15, 0.20, 0.30)) %>%
  mutate(scenario = "linear") %>%
  bind_rows(
    crossing(outcome = c("binary", "continuous"), J = c(4L, 9L)) %>%
      mutate(magnitude = unlist(mapply(function(o, jj) gamma_star[[o]][as.character(jj)],
                                       outcome, J)),
             scenario = "linear_star")
  )

run_cov_cell <- function(outcome, J, magnitude, scenario, n_sims = N_SIMS) {
  tag <- sprintf("%s_%dp_m%.4f", outcome, J, magnitude)
  ckpt <- file.path(OUT_DIR, paste0("cov_", tag, ".rds"))
  if (file.exists(ckpt)) return(readRDS(ckpt))
  design <- create_swd_design(numsites = 24, quarters = J, numcell = 140, start = 2)
  tf <- sc_linear(magnitude)
  if (outcome == "binary") {
    es <- es80$binary[as.character(J)]
    P2 <- sin(asin(sqrt(0.09177)) + es / 2)^2
    one_rep <- function(i) trend_step_binary(P1 = 0.09177, P2 = P2, trend_fn = tf,
                                             tau2 = icc_to_tau2_binary(0.10),
                                             design_data = design)
  } else {
    es <- es80$continuous[as.character(J)]
    one_rep <- function(i) trend_step_continuous(d = es, trend_fn = tf,
                                                 sigma2_u = icc_to_sigma2_cont(0.10),
                                                 design_data = design)
  }
  reps <- future_map(seq_len(n_sims), one_rep, .options = furrr_options(seed = TRUE),
                     .progress = FALSE)
  df <- bind_rows(lapply(reps, as_tibble))
  bt <- df$beta_true[1]
  z  <- qnorm(0.975)
  summ_one <- function(b, s, p) {
    ok <- !is.na(df[[b]])
    tibble(n = sum(ok),
           bias  = mean(df[[b]][ok]) - bt,
           empse = sd(df[[b]][ok]),
           mse   = mean((df[[b]][ok] - bt)^2),
           power = mean(df[[p]][ok] < 0.05) * 100,
           cov   = mean(abs(df[[b]][ok] - bt) <= z * df[[s]][ok]) * 100)
  }
  e0 <- summ_one("beta0", "se0", "p0"); e1 <- summ_one("beta1", "se1", "p1")
  res <- tibble(outcome = outcome, J = J, scenario = scenario,
                magnitude = magnitude, es_fixed = es,
                n0 = e0$n, bias0 = e0$bias, empse0 = e0$empse, mse0 = e0$mse,
                power0 = e0$power, cov0 = e0$cov,
                n1 = e1$n, bias1 = e1$bias, empse1 = e1$empse, mse1 = e1$mse,
                power1 = e1$power, cov1 = e1$cov,
                conv0 = mean(df$conv0) * 100, conv1 = mean(df$conv1) * 100)
  saveRDS(res, ckpt)
  write.csv(res, file.path(OUT_DIR, paste0("cov_", tag, ".csv")), row.names = FALSE)
  res
}

set.seed(COV_MASTER_SEED, kind = "L'Ecuyer-CMRG")
plan(multisession, workers = N_WORKERS)

all_res <- list()
for (k in seq_len(nrow(cells))) {
  cfg <- cells[k, ]
  t0 <- Sys.time()
  all_res[[k]] <- run_cov_cell(cfg$outcome, cfg$J, cfg$magnitude, cfg$scenario)
  cat(sprintf("[%02d/%02d] %-10s J=%d mag=%.4f (%s) done in %.1f min | cov0=%.1f cov1=%.1f conv=%.0f/%.0f\n",
              k, nrow(cells), cfg$outcome, cfg$J, cfg$magnitude, cfg$scenario,
              as.numeric(difftime(Sys.time(), t0, units = "mins")),
              all_res[[k]]$cov0, all_res[[k]]$cov1,
              all_res[[k]]$conv0, all_res[[k]]$conv1))
}
plan(sequential)

final <- bind_rows(all_res) %>% arrange(outcome, J, scenario, magnitude)
saveRDS(final, file.path(OUT_DIR, "coverage_all.rds"))
write.csv(final, file.path(OUT_DIR, "coverage_all.csv"), row.names = FALSE)
cat("\n=== COVERAGE SCAN COMPLETE:", nrow(final), "cells ===\n")

# ---- Cross-validation against the deposited B1 summaries --------------------
cat("\n--- Cross-validation vs original B1 (24 linear cells) ---\n")
for (k in seq_len(nrow(cells))) {
  cfg <- cells[k, ]
  if (cfg$scenario != "linear") next
  orig_file <- sprintf("Results/trend_%s_%dp_m%.2f.csv", cfg$outcome, cfg$J, cfg$magnitude)
  orig <- read.csv(orig_file)
  new  <- all_res[[k]]
  cat(sprintf("%-10s J=%d m=%.2f | bias0: %.4f vs %.4f | empse0: %.4f vs %.4f | power0: %.1f vs %.1f | power1: %.1f vs %.1f\n",
              cfg$outcome, cfg$J, cfg$magnitude,
              new$bias0, orig$bias0, new$empse0, orig$empse0,
              new$power0, orig$power0, new$power1, orig$power1))
}
