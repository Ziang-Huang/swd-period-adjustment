# ==============================================================================
# run_unequalK_scan.R — unequal cluster size (unequal-K) robustness-check
#   driver (2026-11-23)
#
# Internal pre-submission reviewer comment 2.4(c): is the closed-form
# inflation-factor conclusion robust under non-canonical designs (unequal
# cluster sizes)?
#
# Design:
#   - skeleton identical to the main study (I=24, start=2, J in {4,9},
#     ICC=0.10); only the K_c differ:
#     K_c ~ DiscreteUniform(60,220), independent of sequence allocation, one
#     fixed instance per cell;
#   - 4 cells: binary/continuous x J in {4,9};
#   - es grid: the 21 dense low points of make_es_grid_low() (both models'
#     es80 lie in this region);
#   - 1000 reps per point; checkpoints are per-cell rds files supporting
#     interrupted resume (the design seed is fixed on resume, so the K_c
#     instance does not change).
#
# Outputs (results_rev/UKEQ/):
#   power_<cell>.csv    — es / power_correct / power_overfit (same convention
#                         as module C)
#   design_<cell>.csv   — the cell's K_c instance (centerID, K), for
#                         reporting in the paper
#   ukeq_summary.csv    — per cell: es80_correct, es80_overfit, simulated
#                         inflation factor IF_es80 = es80_overfit/es80_correct,
#                         closed-form value, deviation, type I error at es=0
#                         with Clopper-Pearson bounds, PASS flags
#
# Acceptance criteria (theory: K_c independent of sequence allocation =>
#   the cluster-period-level R^2_x structure is unchanged):
#   |IF_es80 - sqrt(2(J-1)/(J-2))| <= 0.10, and es=0 type I error within the
#   CP bounds.
#
# Runtime: about 84k reps (~40% of module C); about half a day to a day on
#   6 workers, with checkpoint resume.
# Usage: same directory as swd_core.R / swd_extensions.R / swd_unequalK.R;
#   open this file in RStudio and click Source.
# ==============================================================================

suppressPackageStartupMessages({ library(future); library(furrr); library(progressr)
                                 library(dplyr); library(tidyr) })
source("swd_core.R"); source("swd_extensions.R"); source("swd_unequalK.R")

MASTER_SEED <- 20261124            # independent of main study / extensions / revisions / GRAD
N_WORKERS   <- 6
ICC_MAIN    <- 0.10
OUT_ROOT    <- file.path("results_rev", "UKEQ"); dir.create(OUT_ROOT, showWarnings = FALSE, recursive = TRUE)

run_UKEQ <- function(n_sims = 1000, J_vals = c(4, 9)) {
  grid <- tidyr::crossing(outcome = c("binary", "continuous"), J = J_vals) %>%
    mutate(cell_id = sprintf("%s_%dp", outcome, J))
  g_low <- make_es_grid_low()
  for (k in seq_len(nrow(grid))) {
    cfg <- grid[k, ]
    ckpt <- file.path(OUT_ROOT, paste0("ckpt_", cfg$cell_id, ".rds"))
    # draw this cell's K_c instance with a fixed seed (unchanged on resume)
    design <- create_swd_design_unequalK(24, cfg$J, K_range = c(60, 220), start = 2,
                                         seed = MASTER_SEED + k)
    write.csv(attr(design, "K_per_cluster"),
              file.path(OUT_ROOT, paste0("design_", cfg$cell_id, ".csv")), row.names = FALSE)

    done <- if (file.exists(ckpt)) readRDS(ckpt) else tibble(es = numeric(0))
    todo <- g_low %>% anti_join(done, by = "es")
    if (nrow(todo) == 0) { cat(sprintf("[UKEQ %d/%d] %s already complete, skipping\n", k, nrow(grid), cfg$cell_id)); next }

    run_point <- function(es_val) {
      pc <- po <- logical(n_sims)
      for (i in seq_len(n_sims)) {
        r <- if (cfg$outcome == "binary")
          power_step_binary(0.09177, g_low$P2[g_low$es == es_val],
                            icc_to_tau2_binary(ICC_MAIN), design_data = design)
        else
          power_step_continuous(es_val, icc_to_sigma2_cont(ICC_MAIN), design_data = design)
        pc[i] <- !is.na(r$p_correct) && r$p_correct < .05
        po[i] <- !is.na(r$p_overfit)  && r$p_overfit  < .05
      }
      tibble(es = es_val, power_correct = mean(pc) * 100, power_overfit = mean(po) * 100)
    }
    set.seed(MASTER_SEED, kind = "L'Ecuyer-CMRG")
    new_res <- future_map(todo$es, run_point, .options = furrr_options(seed = TRUE)) %>% bind_rows()
    cell <- bind_rows(done, new_res) %>% arrange(es)
    saveRDS(cell, ckpt)
    write.csv(cell, file.path(OUT_ROOT, paste0("power_", cfg$cell_id, ".csv")), row.names = FALSE)
    cat(sprintf("[UKEQ %d/%d] %s done (%d points)\n", k, nrow(grid), cfg$cell_id, nrow(todo)))
  }
}

# ---- Summary and acceptance -----------------------------------------------------
summarise_UKEQ <- function(n_sims = 1000, J_vals = c(4, 9)) {
  grid <- tidyr::crossing(outcome = c("binary", "continuous"), J = J_vals) %>%
    mutate(cell_id = sprintf("%s_%dp", outcome, J))
  rows <- lapply(seq_len(nrow(grid)), function(k) {
    cfg <- grid[k, ]
    d <- read.csv(file.path(OUT_ROOT, paste0("power_", cfg$cell_id, ".csv")))
    e_c <- es80_from_curve(d, "power_correct")
    e_o <- es80_from_curve(d, "power_overfit")
    t1  <- d$power_correct[d$es == 0] / 100
    # exact Clopper-Pearson interval (n = n_sims, x = number of rejections)
    x  <- round(t1 * n_sims)
    lo <- if (x == 0) 0 else qbeta(.025, x, n_sims - x + 1)
    hi <- if (x == n_sims) 1 else qbeta(.975, x + 1, n_sims - x)
    IF_sim <- e_o / e_c; IF_cf <- if_closed_form(cfg$J)   # IF = es80_overfit / es80_correct
    tibble(cell_id = cfg$cell_id, outcome = cfg$outcome, J = cfg$J,
           es80_correct = e_c, es80_overfit = e_o,
           IF_es80 = IF_sim, IF_closed_form = IF_cf, diff = IF_sim - IF_cf,
           typeI_pct = t1 * 100, CP_lo_pct = lo * 100, CP_hi_pct = hi * 100,
           pass_IF   = abs(IF_sim - IF_cf) <= 0.10,
           pass_typeI = lo <= .05 && .05 <= hi)
  }) %>% bind_rows()
  write.csv(rows, file.path(OUT_ROOT, "ukeq_summary.csv"), row.names = FALSE)
  print(rows, width = 140)
  cat(if (all(rows$pass_IF, rows$pass_typeI, na.rm = TRUE))
    "\n=== ACCEPTED: simulated inflation factors under unequal K agree with the closed form; type I error nominal ===\n" else
    "\n!!! Some checks failed -- please send ukeq_summary.csv back for diagnosis !!!\n")
  invisible(rows)
}

plan(multisession, workers = max(1, min(N_WORKERS, availableCores() - 2)))
handlers(global = TRUE); handlers("progress")
run_UKEQ()
plan(sequential)
summarise_UKEQ()
cat("\n=== UNEQUAL-K CHECK COMPLETE (results_rev/UKEQ/) ===\n")
