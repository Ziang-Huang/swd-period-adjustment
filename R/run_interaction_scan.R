# ==============================================================================
# run_interaction_scan.R - Driver for extension B3: treatment x period
# interaction model under the control-only trend (FINAL, rev 1)
#
# Run AFTER results_v2/ exists (needs es80 of the correctly specified model at
# ICC = 0.10). Checkpoints: results_ext/B3 -- interruption/resume safe.
#
# Grid (as agreed): outcome x J in {4, 9} x magnitude in {0.1, 0.2}, control-only
# trend sc_control_only(magnitude), 2,000 replications per cell, 8 cells total.
#
# Seed discipline: MASTER_SEED is re-anchored at the start of EVERY cell, so each
# cell's L'Ecuyer substreams are identical regardless of execution order, worker
# count, or resume history.
#
# Requires: swd_core.R, swd_extensions.R (for sc_control_only / icc mappers /
# get_trt / p_z), swd_interaction.R -- all sourced below.
# ==============================================================================

suppressPackageStartupMessages({ library(future); library(furrr); library(progressr)
                                 library(dplyr); library(tidyr) })
source("swd_core.R"); source("swd_extensions.R"); source("swd_interaction.R")

MASTER_SEED <- 20261024          # new stream, independent of the main run and B1/B2
N_WORKERS   <- 6                 # same memory-safe setting as run_extensions_scan.R
ICC_MAIN    <- 0.10
OUT_ROOT    <- "results_ext"; dir.create(OUT_ROOT, showWarnings = FALSE, recursive = TRUE)

# --------------------------- es80 lookup (same convention as extensions) -------
lookup_es80 <- function(results_dir = "results_v2", outcome, J, icc = ICC_MAIN) {
  f <- file.path(results_dir, sprintf("power_%s_%dp_icc%s.csv", outcome, J, icc))  # one-decimal name
  d <- read.csv(f)
  if (max(d$power_correct) < 80) return(NA_real_)
  approx(d$power_correct, d$es, xout = 80, rule = 1)$y
}
p2_from_h <- function(es, P1 = 0.09177) sin(asin(sqrt(P1)) + es / 2)^2

run_B3 <- function(n_sims = 2000, J_vals = c(4, 9), mags = c(0.1, 0.2)) {
  outdir <- file.path(OUT_ROOT, "B3"); dir.create(outdir, showWarnings = FALSE)
  grid <- tidyr::crossing(outcome = c("binary", "continuous"), J = J_vals, magnitude = mags) %>%
    mutate(cell_id = sprintf("%s_%dp_control_inter_m%04.2f", outcome, J, magnitude))
  for (k in seq_len(nrow(grid))) {
    cfg <- grid[k, ]; ckpt <- file.path(outdir, paste0("ckpt_", cfg$cell_id, ".rds"))
    if (file.exists(ckpt)) next
    design <- create_swd_design(24, cfg$J, 140, 2)
    es     <- lookup_es80(outcome = cfg$outcome, J = cfg$J)
    tf     <- sc_control_only(cfg$magnitude)
    fn <- if (cfg$outcome == "binary") {
      P2 <- p2_from_h(es)
      function(i) trend_step_binary_inter(0.09177, P2, tf, icc_to_tau2_binary(ICC_MAIN), design)
    } else {
      function(i) trend_step_continuous_inter(es, tf, icc_to_sigma2_cont(ICC_MAIN), design)
    }
    set.seed(MASTER_SEED, kind = "L'Ecuyer-CMRG")
    reps <- future_map(1:n_sims, fn, .options = furrr_options(seed = TRUE))
    summ <- summarise_inter_cell(reps) %>% mutate(outcome = cfg$outcome, J = cfg$J,
                                                  scenario = "control_only", magnitude = cfg$magnitude,
                                                  es_fixed = es, .before = 1)
    saveRDS(summ, ckpt)
    write.csv(summ, file.path(outdir, paste0("trend_", cfg$cell_id, ".csv")), row.names = FALSE)
    cat(sprintf("[B3 %d/%d] %s done\n", k, nrow(grid), cfg$cell_id))
  }
}

plan(multisession, workers = max(1, min(N_WORKERS, availableCores() - 2)))
handlers(global = TRUE); handlers("progress")
run_B3()
plan(sequential)
cat("\n=== B3 (interaction model) COMPLETE (results_ext/B3/) ===\n")
