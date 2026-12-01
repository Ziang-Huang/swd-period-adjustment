# ==============================================================================
# rerun_fe_binary.R — rerun only the 4 binary cells of the FE module (2026-11-23)
#
# Why this driver exists:
#   run_revisions_scan.R re-sources "swd_revisions.R" at its line 12, which
#   reloads the buggy fe_step (overwriting a manually sourced fe_step_fixed.R),
#   and at its line 133 automatically executes run_B3R(); run_FE(); run_BR() —
#   the order is not controllable and work is easily wasted.
#   This script is self-contained: it sources the files explicitly in the
#   correct order (fe_step_fixed.R loaded last, so the override takes effect),
#   and calls only the binary subset of run_FE, leaving B3R / BR / continuous
#   FE untouched.
#
# Usage:
#   1. Place this file in the same directory as swd_core.R / swd_extensions.R /
#      swd_revisions.R / fe_step_fixed.R (D:\swd_manuscript_revision1\), with
#      results_v2/ and results_rev/FE/ already present;
#   2. Open this file in RStudio and click Source (or Ctrl+Shift+S);
#   3. The script first verifies that fe_step is the fixed version,
#      automatically deletes the 4 bad binary checkpoints by the bug
#      signature (empseF bit-identical to the continuous twin), then reruns —
#      about 1-2 hours;
#   4. On completion it prints an acceptance table (biasF vs target; empseF
#      vs the continuous twin).
# ==============================================================================

suppressPackageStartupMessages({ library(future); library(furrr); library(progressr)
                                 library(dplyr); library(tidyr) })
source("swd_core.R"); source("swd_extensions.R"); source("swd_revisions.R")
source("fe_step_fixed.R")          # must be loaded last: overrides fe_step from swd_revisions.R

MASTER_SEED <- 20261122            # same as run_revisions_scan.R: checkpoint convention unchanged
N_WORKERS   <- 6
ICC_MAIN    <- 0.10
OUT_ROOT    <- "results_rev"

# ---- 0. Pre-flight check -----------------------------------------------------
body_txt <- paste(deparse(body(fe_step)), collapse = "")
stopifnot(grepl("rbinom", body_txt, fixed = TRUE))
cat("[check] fe_step is the fixed version (binary branch contains rbinom) -- OK\n")

p2_from_h <- function(es, P1 = 0.09177) sin(asin(sqrt(P1)) + es / 2)^2
lookup_es80 <- function(results_dir = "results_v2", outcome, J, icc = ICC_MAIN) {
  d <- read.csv(file.path(results_dir, sprintf("power_%s_%dp_icc%s.csv", outcome, J, icc)))
  if (max(d$power_correct) < 80) return(NA_real_)
  ok <- !duplicated(d$power_correct)
  approx(d$power_correct[ok], d$es[ok], xout = 80, rule = 1)$y
}

# ---- 1. Delete the 4 bad binary checkpoints by bug signature -------------------
fe_dir <- file.path(OUT_ROOT, "FE")
pairs <- tibble(J = rep(c(4, 9), each = 2), magnitude = rep(c(0.1, 0.2), 2)) %>%
  mutate(bin  = sprintf("binary_%dp_m%04.2f", J, magnitude),
         cont = sprintf("continuous_%dp_m%04.2f", J, magnitude))
for (k in seq_len(nrow(pairs))) {
  bck  <- file.path(fe_dir, paste0("ckpt_", pairs$bin[k],  ".rds"))
  cck  <- file.path(fe_dir, paste0("ckpt_", pairs$cont[k], ".rds"))
  if (!file.exists(bck)) { cat(sprintf("[skip] %s does not exist (never run or already deleted)\n", basename(bck))); next }
  bugged <- TRUE
  if (file.exists(cck)) {
    b <- readRDS(bck); cc <- readRDS(cck)
    bugged <- isTRUE(all.equal(b$empseF, cc$empseF))   # bug signature: bit-identical to the continuous twin
  }
  if (bugged) {
    file.remove(bck, file.path(fe_dir, paste0("fe_", pairs$bin[k], ".csv")))
    cat(sprintf("[del]  %s (bug signature detected; deleted, will rerun)\n", basename(bck)))
  } else {
    cat(sprintf("[keep] %s (empseF differs from continuous; already fixed-version results, skipping)\n", basename(bck)))
  }
}

# ---- 2. Run binary FE only (binary subset of run_FE, same logic as run_revisions_scan.R)
run_FE_binary <- function(n_sims = 2000, J_vals = c(4, 9), mags = c(0.1, 0.2)) {
  outdir <- file.path(OUT_ROOT, "FE"); dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  grid <- tidyr::crossing(J = J_vals, magnitude = mags) %>%
    mutate(cell_id = sprintf("binary_%dp_m%04.2f", J, magnitude))
  es80 <- c(`4` = lookup_es80(outcome = "binary", J = 4),
            `9` = lookup_es80(outcome = "binary", J = 9))
  for (k in seq_len(nrow(grid))) {
    cfg <- grid[k, ]; ckpt <- file.path(outdir, paste0("ckpt_", cfg$cell_id, ".rds"))
    if (file.exists(ckpt)) next
    design <- create_swd_design(24, cfg$J, 140, 2)
    es <- unname(es80[as.character(cfg$J)])
    tf <- sc_control_only(cfg$magnitude)
    P2 <- p2_from_h(es)
    bt <- pd_target_binary(0.09177, P2, cfg$magnitude, icc_to_tau2_binary(ICC_MAIN), cfg$J)
    fn <- function(i) fe_step(TRUE, P1 = 0.09177, P2 = P2, trend_fn = tf, beta_true = bt,
                              tau2 = icc_to_tau2_binary(ICC_MAIN), design_data = design)
    set.seed(MASTER_SEED, kind = "L'Ecuyer-CMRG")
    reps <- future_map(1:n_sims, fn, .options = furrr_options(seed = TRUE))
    summ <- summarise_fe_cell(reps) %>% mutate(outcome = "binary", J = cfg$J,
                                               magnitude = cfg$magnitude, es_fixed = es,
                                               beta_target = bt, .before = 1)
    saveRDS(summ, ckpt)
    write.csv(summ, file.path(outdir, paste0("fe_", cfg$cell_id, ".csv")), row.names = FALSE)
    cat(sprintf("[FE-bin %d/%d] %s done | biasF=%.4f (target %.4f) empseF=%.4f\n",
                k, nrow(grid), cfg$cell_id, summ$biasF, bt, summ$empseF))
  }
}

plan(multisession, workers = max(1, min(N_WORKERS, availableCores() - 2)))
handlers(global = TRUE); handlers("progress")
run_FE_binary()
plan(sequential)

# ---- 3. Acceptance table -------------------------------------------------------
targets <- c(`4_0.1` = 0.0023, `4_0.2` = -0.0123, `9_0.1` = -0.0281, `9_0.2` = -0.0824)
verdict <- lapply(seq_len(nrow(pairs)), function(k) {
  b <- readRDS(file.path(fe_dir, paste0("ckpt_", pairs$bin[k], ".rds")))
  cc <- readRDS(file.path(fe_dir, paste0("ckpt_", pairs$cont[k], ".rds")))
  tg <- targets[paste(pairs$J[k], pairs$magnitude[k], sep = "_")]
  tibble(cell = pairs$bin[k], target = unname(tg), betaF = b$beta_target + b$biasF,
         biasF = b$biasF, empseF = b$empseF, empseF_continuous_twin = cc$empseF,
         pass_bias  = abs(b$biasF) < 0.005,
         pass_se    = abs(b$empseF - cc$empseF) > 1e-6,
         pass_range = b$empseF > 0.004 && b$empseF < 0.012)
}) %>% bind_rows()
print(verdict, width = 120)
cat(if (all(verdict$pass_bias, verdict$pass_se, verdict$pass_range))
  "\n=== ACCEPTED: binary FE fix in effect (LPM unbiased on the probability scale, SE of expected magnitude) ===\n" else
  "\n!!! Not all acceptance checks passed -- please send the table above back for diagnosis !!!\n")
