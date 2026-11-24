# ==============================================================================
# run_extensions_scan.R - Driver for MVP-plus extensions B1 / B2 / C / D  (FINAL, rev 2)
# Run AFTER results_v2/ exists (B1/B2/D need es80 of the correctly specified model).
# Checkpoints: results_ext/B1, B2, C, D -- interruption/resume safe.
#
# Changelog vs. the initial release:
#   [fix-1] library(progressr) added (handlers() requires it)
#   [fix-2] lookup_es80 uses icc%s to match the one-decimal result filenames
#           (main run writes power_*_icc0.1.csv, not icc0.10)
#   [fix-3] binary P2 is back-solved from the interpolated h
#           (es80 is an interpolation, not a grid point; es=0 yields P2=P1)
#   [fix-4] run_C: I=12 is incompatible with J=9 (12 %% 8 != 0); small-I cell for
#           J=9 uses I=16, and the grid is guarded by filter(I %% (J-1) == 0)
#
# rev 2 (2026-10-21, robustness for the final D cell):
#   [fix-5] N_WORKERS 10 -> 6: ten concurrent lmer/glmer processes on 30k-row
#           designs pushed memory to the edge and the R session was terminated
#           by the OS mid-run; 6 workers keep a safe headroom (time cost ~ +60%).
#   [fix-6] run_D now checkpoints at VARIANT level: each variant's result is
#           saved to ckpt_<cell>_<variant>.rds immediately after it finishes.
#           A crash mid-cell therefore loses at most one variant (~2.5 h for
#           the heavy J=9 continuous cells) instead of the whole cell (~10 h).
#           The original cell-level ckpt_<cell>.rds is still written at the end
#           and remains the skip-criterion for fully completed cells, so the
#           7 cells already on disk are untouched and skipped as before.
#
# rev 3 (2026-10-22): D-variant summary delegates to summarise_variant()
#   (swd_extensions.R rev 5, na.rm semantics; numerically identical on all
#   deposited cells, which have zero failed replicates).
#
# Seed discipline: MASTER_SEED is re-anchored at the start of EVERY cell (and
# every D variant), so each unit's L'Ecuyer substreams are identical regardless
# of execution order, worker count, or resume history (results are exactly
# reproducible in isolation).
# ==============================================================================

suppressPackageStartupMessages({ library(future); library(furrr); library(progressr)
                                 library(dplyr); library(tidyr) })
source("swd_core.R"); source("swd_extensions.R")

MASTER_SEED <- 20261012          # independent stream from the main run; fixed for reproducibility
N_WORKERS   <- 6                 # fix-5: reduced from 10 (memory safety); see changelog
ICC_MAIN    <- 0.10              # all extensions run at the primary ICC
OUT_ROOT    <- "results_ext"; dir.create(OUT_ROOT, showWarnings = FALSE, recursive = TRUE)

# --------------------------- es80 lookup (from existing main results) ----------
lookup_es80 <- function(results_dir = "results_v2", outcome, J, icc = ICC_MAIN) {
  f <- file.path(results_dir, sprintf("power_%s_%dp_icc%s.csv", outcome, J, icc))  # fix-2
  d <- read.csv(f)
  if (max(d$power_correct) < 80) return(NA_real_)
  approx(d$power_correct, d$es, xout = 80, rule = 1)$y
}
es80_table <- function(J_vals = c(4, 9)) {
  v <- c(sapply(c("binary", "continuous"),
                function(o) sapply(J_vals, function(j) lookup_es80(outcome = o, J = j))))
  names(v) <- paste(rep(c("binary", "continuous"), each = length(J_vals)),
                    rep(J_vals, 2), sep = "_")
  v
}
# binary intervention rate back-solved from h (fix-3: works for interpolated es, incl. 0)
p2_from_h <- function(es, P1 = 0.09177) sin(asin(sqrt(P1)) + es / 2)^2

# ==============================================================================
# B1: linear-trend break-even scan
# ==============================================================================
run_B1 <- function(n_sims = 2000, J_vals = c(4, 9), lambdas = c(0, .05, .10, .15, .20, .30)) {
  outdir <- file.path(OUT_ROOT, "B1"); dir.create(outdir, showWarnings = FALSE)
  es80 <- es80_table(J_vals)
  grid <- tidyr::crossing(outcome = c("binary", "continuous"), J = J_vals, magnitude = lambdas) %>%
    mutate(cell_id = sprintf("%s_%dp_m%04.2f", outcome, J, magnitude))
  for (k in seq_len(nrow(grid))) {
    cfg <- grid[k, ]; ckpt <- file.path(outdir, paste0("ckpt_", cfg$cell_id, ".rds"))
    if (file.exists(ckpt)) next
    design <- create_swd_design(24, cfg$J, 140, 2)
    es     <- unname(es80[paste(cfg$outcome, cfg$J, sep = "_")])
    fn <- if (cfg$outcome == "binary") {
      P2 <- p2_from_h(es)                                      # fix-3
      function(i) trend_step_binary(0.09177, P2, sc_linear(cfg$magnitude),
                                    icc_to_tau2_binary(ICC_MAIN), design)
    } else {
      function(i) trend_step_continuous(es, sc_linear(cfg$magnitude),
                                        icc_to_sigma2_cont(ICC_MAIN), design)
    }
    set.seed(MASTER_SEED, kind = "L'Ecuyer-CMRG")
    reps <- future_map(1:n_sims, fn, .options = furrr_options(seed = TRUE))
    summ <- summarise_trend_cell(reps) %>% mutate(outcome = cfg$outcome, J = cfg$J,
                                                  scenario = "linear", magnitude = cfg$magnitude,
                                                  es_fixed = es, .before = 1)
    saveRDS(summ, ckpt)
    write.csv(summ, file.path(outdir, paste0("trend_", cfg$cell_id, ".csv")), row.names = FALSE)
    cat(sprintf("[B1 %d/%d] %s done\n", k, nrow(grid), cfg$cell_id))
  }
}

# ==============================================================================
# B2: scenario library (step / seasonal / quadratic / control-only)
# ==============================================================================
run_B2 <- function(n_sims = 2000, J_vals = c(4, 9)) {
  outdir <- file.path(OUT_ROOT, "B2"); dir.create(outdir, showWarnings = FALSE)
  # explicit list columns (robust on all tidyr versions); step_early = sensitivity at period 2
  scen <- tibble(
    scenario = c("step", "step_early", "seasonal", "quadratic", "control_only"),
    mags     = list(c(0.2, 0.4), 0.4, c(0.15, 0.3), c(0.2, 0.4), c(0.1, 0.2)))
  grid <- tidyr::crossing(outcome = c("binary", "continuous"), J = J_vals,
                          scen_id = seq_len(nrow(scen))) %>%
    mutate(scenario = scen$scenario[scen_id], mags = scen$mags[scen_id]) %>%
    select(-scen_id) %>% tidyr::unnest(mags) %>%
    filter(!(scenario == "step_early" & J == 4)) %>%                 # identical to step at J=4
    mutate(cell_id = sprintf("%s_%dp_%s_m%04.2f", outcome, J, scenario, mags))
  es80 <- es80_table(J_vals)
  for (k in seq_len(nrow(grid))) {
    cfg <- grid[k, ]; ckpt <- file.path(outdir, paste0("ckpt_", cfg$cell_id, ".rds"))
    if (file.exists(ckpt)) next
    design <- create_swd_design(24, cfg$J, 140, 2)
    es     <- unname(es80[paste(cfg$outcome, cfg$J, sep = "_")])
    tf <- switch(cfg$scenario,
                 step         = sc_step(cfg$mags, cfg$J),
                 step_early   = sc_step(cfg$mags, cfg$J, c = 2),
                 seasonal     = sc_seasonal(cfg$mags),
                 quadratic    = sc_quadratic(cfg$mags, cfg$J),
                 control_only = sc_control_only(cfg$mags))
    fn <- if (cfg$outcome == "binary") {
      P2 <- p2_from_h(es)                                      # fix-3
      function(i) trend_step_binary(0.09177, P2, tf, icc_to_tau2_binary(ICC_MAIN), design)
    } else {
      function(i) trend_step_continuous(es, tf, icc_to_sigma2_cont(ICC_MAIN), design)
    }
    set.seed(MASTER_SEED, kind = "L'Ecuyer-CMRG")
    reps <- future_map(1:n_sims, fn, .options = furrr_options(seed = TRUE))
    summ <- summarise_trend_cell(reps) %>% mutate(outcome = cfg$outcome, J = cfg$J,
                                                  scenario = cfg$scenario, magnitude = cfg$mags,
                                                  es_fixed = es, .before = 1)
    saveRDS(summ, ckpt)
    write.csv(summ, file.path(outdir, paste0("trend_", cfg$cell_id, ".csv")), row.names = FALSE)
    cat(sprintf("[B2 %d/%d] %s done\n", k, nrow(grid), cfg$cell_id))
  }
}

# ==============================================================================
# C: design-space sensitivity (I, K) at ICC = 0.10, low-only grid (21 points)
# ==============================================================================
run_C <- function(n_sims = 1000, J_vals = c(4, 9),
                  IK = list(c(12, 140), c(48, 140), c(24, 20), c(24, 50), c(16, 140))) {
  outdir <- file.path(OUT_ROOT, "C"); dir.create(outdir, showWarnings = FALSE)
  grid <- tidyr::crossing(outcome = c("binary", "continuous"), J = J_vals,
                          ik_id = seq_along(IK)) %>%
    mutate(I = vapply(ik_id, function(i) IK[[i]][1], numeric(1)),
           K = vapply(ik_id, function(i) IK[[i]][2], numeric(1))) %>%
    filter(I %% (J - 1) == 0) %>%                              # fix-4: canonical guard
    mutate(cell_id = sprintf("%s_%dp_I%d_K%d", outcome, J, I, K))
  g_low <- make_es_grid_low()
  for (k in seq_len(nrow(grid))) {
    cfg <- grid[k, ]; ckpt <- file.path(outdir, paste0("ckpt_", cfg$cell_id, ".rds"))
    done <- if (file.exists(ckpt)) readRDS(ckpt) else tibble(es = numeric(0))
    todo <- g_low %>% anti_join(done, by = "es")
    if (nrow(todo) == 0) next
    design <- create_swd_design(cfg$I, cfg$J, cfg$K, 2)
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
    write.csv(cell, file.path(outdir, paste0("power_", cfg$cell_id, ".csv")), row.names = FALSE)
    cat(sprintf("[C %d/%d] %s done (%d points)\n", k, nrow(grid), cfg$cell_id, nrow(todo)))
  }
}

# ==============================================================================
# D: inference sensitivity at ICC = 0.10, es in {0, es80}, over-fitted model
#    fix-6: variant-level checkpoints -- each variant's result is written to
#    ckpt_<cell>_<variant>.rds the moment it finishes, so a crash mid-cell
#    loses at most one variant. The cell-level ckpt_<cell>.rds is still written
#    at the end; fully completed cells (old or new format) are skipped as before.
# ==============================================================================
run_D <- function(n_sims = 1000, J_vals = c(4, 9)) {
  outdir <- file.path(OUT_ROOT, "D"); dir.create(outdir, showWarnings = FALSE)
  grid <- tidyr::crossing(outcome = c("binary", "continuous"), J = J_vals,
                          es_type = c("null", "es80")) %>%
    mutate(cell_id = sprintf("%s_%dp_%s", outcome, J, es_type))
  es80 <- es80_table(J_vals)
  vlist <- list(binary = c("nagq1_z", "nagq7_z", "nagq1_t"),
                continuous = c("reml_z", "ml_z", "reml_t", "reml_kr"))
  for (k in seq_len(nrow(grid))) {
    cfg <- grid[k, ]
    ckpt <- file.path(outdir, paste0("ckpt_", cfg$cell_id, ".rds"))
    if (file.exists(ckpt)) next                                   # whole cell already done
    design <- create_swd_design(24, cfg$J, 140, 2)
    es <- if (cfg$es_type == "null") 0 else unname(es80[paste(cfg$outcome, cfg$J, sep = "_")])
    res_list <- vector("list", length(vlist[[cfg$outcome]]))
    names(res_list) <- vlist[[cfg$outcome]]
    for (v in vlist[[cfg$outcome]]) {                             # variant-level loop
      vck <- file.path(outdir, paste0("ckpt_", cfg$cell_id, "_", v, ".rds"))
      if (file.exists(vck)) { res_list[[v]] <- readRDS(vck); next }  # resume at variant level
      fn <- if (cfg$outcome == "binary") {
        P2 <- p2_from_h(es)                                       # fix-3 (es=0 -> P2=P1)
        function(i) power_step_binary_D(0.09177, P2, icc_to_tau2_binary(ICC_MAIN), design, v)
      } else {
        function(i) power_step_continuous_D(es, icc_to_sigma2_cont(ICC_MAIN), design, v)
      }
      set.seed(MASTER_SEED, kind = "L'Ecuyer-CMRG")               # re-anchored per variant
      reps <- future_map(1:n_sims, fn, .options = furrr_options(seed = TRUE))
      rr <- bind_rows(lapply(reps, as_tibble))
      res <- summarise_variant(reps, v)   # rev 5: canonical na.rm semantics
      saveRDS(res, vck)                                           # persist immediately
      res_list[[v]] <- res
      cat(sprintf("[D %d/%d] %s / %s done\n", k, nrow(grid), cfg$cell_id, v))
    }
    summ <- bind_rows(res_list) %>% mutate(outcome = cfg$outcome, J = cfg$J, es = es,
                                           es_type = cfg$es_type, .before = 1)
    saveRDS(summ, ckpt)
    write.csv(summ, file.path(outdir, paste0("infer_", cfg$cell_id, ".csv")), row.names = FALSE)
    cat(sprintf("[D %d/%d] %s COMPLETE\n", k, nrow(grid), cfg$cell_id))
  }
}

# --------------------------- Main ----------------------------------------------
plan(multisession, workers = max(1, min(N_WORKERS, availableCores() - 2)))
handlers(global = TRUE); handlers("progress")
run_B1(); run_B2(); run_C(); run_D()
plan(sequential)
cat("\n=== EXTENSIONS COMPLETE (results_ext/) ===\n")
