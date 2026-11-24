# ==============================================================================
# run_swd_scan.R - Master driver: full re-simulation (Plan C: J in {4,5,7,9}, I=24)
# Configuration matrix: 2 outcomes x 4 period counts x 3 ICC levels = 24 cells,
# all by full simulation (includes M2; proportional scaling abandoned)
# Per cell: 21 effect-size points x n_sims iterations x 2 models
# v1.1 (2026-09-11): explicit priority column; parameterized worker count;
#                   BLAS oversubscription note added
# ==============================================================================

suppressPackageStartupMessages({
  library(future); library(furrr); library(progressr); library(dplyr)
})
source("swd_core.R")

# --------------------------- Global settings ----------------------------------
MASTER_SEED <- 339487731
N_SIMS      <- 1000        # full run; use 50 for the smoke test
N_WORKERS   <- 10          # parallel workers; recommended min(10, availableCores()-2)
                           # Rationale: only 21 parallel tasks per cell, so beyond
                           # ~10 workers the tail-idle loss dominates; L'Ecuyer seeds
                           # are derived per task, so the worker count does not
                           # affect reproducibility
OUT_DIR     <- "results_v2"
dir.create(OUT_DIR, showWarnings = FALSE)

# BLAS oversubscription guard: uncomment the next two lines if your BLAS is
# multithreaded (limits each worker to 1 thread, preventing
# N_WORKERS x BLAS-threads oversubscription slowdowns)
# suppressPackageStartupMessages(library(RhpcBLASctl))
# blas_set_num_threads(1)

config_grid <- tidyr::crossing(
  outcome = c("binary", "continuous"),
  J       = c(4, 5, 7, 9),
  icc     = c(0.05, 0.10, 0.20)
) %>%
  mutate(
    cell_id  = paste(outcome, paste0(J, "p"), paste0("icc", icc), sep = "_"),
    priority = ifelse(icc == 0.10, 1L, 2L)          # primary analysis (ICC=0.10) first
  ) %>%
  arrange(priority, J, outcome) %>%                   # explicit priority ordering
  select(-priority)

# --------------------------- Cell executor ------------------------------------
run_cell <- function(outcome, J, icc, n_sims = N_SIMS) {
  design <- create_swd_design(numsites = 24, quarters = J, numcell = 140, start = 2)
  grid   <- make_es_grid()                       # es (h or d): 0..0.30, 21 points
  ckpt   <- file.path(OUT_DIR, sprintf("ckpt_%s_%dp_icc%.2f.rds", outcome, J, icc))
  done   <- if (file.exists(ckpt)) readRDS(ckpt) else tibble(es = numeric(0))  # must carry the join key: anti_join(tibble(), by="es") errors on 0-col input
  todo   <- grid %>% anti_join(done, by = "es")
  if (nrow(todo) == 0) return(done)

  run_point <- function(es_val) {
    reject_c <- reject_o <- conv_c <- conv_o <- logical(n_sims)
    for (i in seq_len(n_sims)) {
      if (outcome == "binary") {
        r <- power_step_binary(P1 = 0.09177, P2 = grid$P2[grid$es == es_val],
                               tau2 = icc_to_tau2_binary(icc), design_data = design)
      } else {
        r <- power_step_continuous(d = es_val,
                                   sigma2_u = icc_to_sigma2_cont(icc), design_data = design)
      }
      reject_c[i] <- !is.na(r$p_correct) && r$p_correct < 0.05
      reject_o[i] <- !is.na(r$p_overfit)  && r$p_overfit  < 0.05
      conv_c[i]   <- r$conv_correct
      conv_o[i]   <- r$conv_overfit
    }
    tibble(es = es_val,
           power_correct = mean(reject_c) * 100, power_overfit = mean(reject_o) * 100,
           se_correct = calculate_mc_se(mean(reject_c), n_sims) * 100,
           se_overfit = calculate_mc_se(mean(reject_o), n_sims) * 100,
           conv_correct = mean(conv_c) * 100, conv_overfit = mean(conv_o) * 100)
  }

  new_res  <- future_map(todo$es, run_point, .options = furrr_options(seed = TRUE))
  cell_res <- bind_rows(done, new_res) %>% arrange(es)
  saveRDS(cell_res, ckpt)
  cell_res
}

# --------------------------- Main loop ----------------------------------------
set.seed(MASTER_SEED, kind = "L'Ecuyer-CMRG")
plan(multisession, workers = max(1, min(N_WORKERS, availableCores() - 2)))  # guard: never 0 workers on low-core machines
handlers(global = TRUE); handlers("progress")

for (k in seq_len(nrow(config_grid))) {
  cfg <- config_grid[k, ]
  cat(sprintf("[%d/%d] %s | J=%d | ICC=%.2f | %s\n",
              k, nrow(config_grid), cfg$outcome, cfg$J, cfg$icc,
              format(Sys.time(), "%H:%M")))
  t0  <- Sys.time()
  res <- run_cell(cfg$outcome, cfg$J, cfg$icc)
  write.csv(res, file.path(OUT_DIR, paste0("power_", cfg$cell_id, ".csv")),
            row.names = FALSE)
  cat(sprintf("    done in %.1f min | conv: correct %.0f%%, overfit %.0f%%\n",
              as.numeric(difftime(Sys.time(), t0, units = "mins")),
              mean(res$conv_correct), mean(res$conv_overfit)))
}
plan(sequential)
cat("\n=== ALL 24 CELLS COMPLETE ===\n")
