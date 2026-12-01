# ==============================================================================
# run_gradient_diag_v2.R — convergence-diagnostic rerun v2 (internal
#   pre-submission reviewer comment 2.5(c)), 2026-11-23
#
# Why v1 returned all NA (root cause identified):
#   lme4's calc.derivs defaults to NULL, meaning "compute gradients/Hessian
#   only when a derivative-based convergence check will actually be
#   evaluated"; one of the check conditions is nobs(model) <
#   check.conv.nobsmax (default 1e4). Every cell in this study has
#   nobs = 24 x J x 140 >= 13,440 > 1e4, so lme4 never computed
#   optinfo$derivs after fitting and grad_max() could only return NA.
#   (This also means the gradient branch of the main study's is_converged
#     was never active — the main study's convergence verdict was effectively
#     "no optimizer message + clean termination code", consistent with lme4's
#     large-sample default behaviour; this diagnostic rerun supplies the
#     missing gradient-magnitude evidence.)
#
# v2 fix: two patched power_step_* functions are defined in this file
#   (sourced after swd_core.R, overriding the originals); the only change is
#   the explicit control argument calc.derivs = TRUE, which forces lme4 to
#   compute gradients/Hessian at the optimum by finite differences
#   (2n^2 - n + 1 extra deviance evaluations, about 30-60% longer per fit).
#   swd_core.R itself is untouched.
#
# Checkpoint resume: results_rev/GRAD/. All-NA checkpoints left by v1 are
#   detected and deleted automatically, then rerun.
# Usage: place in D:\swd_manuscript_revision1\ (same level as swd_core.R, with
#   results_v2/ and results_rev/GRAD/ present); open this file in RStudio and
#   click Source.
# ==============================================================================

suppressPackageStartupMessages({ library(future); library(furrr); library(progressr)
                                 library(dplyr); library(tidyr) })
source("swd_core.R")

# ---- patch: the only change is calc.derivs = TRUE ------------------------------
power_step_binary <- function(P1, P2, tau2, design_data, nAGQ = 1,
                              maxfun = ifelse(max(design_data$quarter) >= 9, 3e5, 2e5)) {
  data <- design_data
  c_z <- 16 * sqrt(3) / (15 * pi)
  corr <- sqrt(1 + c_z^2 * tau2)
  B0 <- qlogis(P1) * corr
  B1 <- qlogis(P2) * corr - B0
  site_eff <- data %>% distinct(centerID) %>% mutate(u = rnorm(n(), 0, sqrt(tau2)))
  data <- data %>% left_join(site_eff, by = "centerID") %>%
    mutate(eta = B0 + B1 * Intervention + u, Y = rbinom(n(), 1, plogis(eta)))
  out <- list(p_correct = NA, p_overfit = NA, conv_correct = FALSE, conv_overfit = FALSE,
              g_correct = NA, g_overfit = NA)
  fit_c <- tryCatch(glmer(Y ~ Intervention + (1 | centerID), data = data,
                          family = binomial, nAGQ = nAGQ,
                          control = glmerControl(optimizer = "bobyqa", calc.derivs = TRUE,
                                                 optCtrl = list(maxfun = maxfun))),
                    error = function(e) NULL)
  if (!is.null(fit_c)) {
    out$conv_correct <- is_converged(fit_c); out$g_correct <- grad_max(fit_c)
    if (out$conv_correct) out$p_correct <- 2 * (1 - pnorm(abs(summary(fit_c)$coefficients[2, 3])))
  }
  fit_o <- tryCatch(glmer(Y ~ Intervention + factor(quarter) + (1 | centerID), data = data,
                          family = binomial, nAGQ = nAGQ,
                          control = glmerControl(optimizer = "bobyqa", calc.derivs = TRUE,
                                                 optCtrl = list(maxfun = maxfun))),
                    error = function(e) NULL)
  if (!is.null(fit_o)) {
    out$conv_overfit <- is_converged(fit_o); out$g_overfit <- grad_max(fit_o)
    if (out$conv_overfit) out$p_overfit <- 2 * (1 - pnorm(abs(summary(fit_o)$coefficients["Intervention", 3])))
  }
  out
}

power_step_continuous <- function(d, sigma2_u, design_data, sigma2_e = 1,
                                  maxfun = ifelse(max(design_data$quarter) >= 9, 3e5, 2e5)) {
  data <- design_data
  beta1 <- d * sqrt(sigma2_u + sigma2_e)
  site_eff <- data %>% distinct(centerID) %>% mutate(u = rnorm(n(), 0, sqrt(sigma2_u)))
  data <- data %>% left_join(site_eff, by = "centerID") %>%
    mutate(Y = beta1 * Intervention + u + rnorm(n(), 0, sqrt(sigma2_e)))
  out <- list(p_correct = NA, p_overfit = NA, conv_correct = FALSE, conv_overfit = FALSE,
              g_correct = NA, g_overfit = NA)
  fit_c <- tryCatch(lmer(Y ~ Intervention + (1 | centerID), data = data, REML = TRUE,
                         control = lmerControl(optimizer = "bobyqa", calc.derivs = TRUE,
                                               optCtrl = list(maxfun = maxfun))),
                    error = function(e) NULL)
  if (!is.null(fit_c)) {
    out$conv_correct <- is_converged(fit_c); out$g_correct <- grad_max(fit_c)
    if (out$conv_correct) out$p_correct <- 2 * (1 - pnorm(abs(summary(fit_c)$coefficients[2, 3])))
  }
  fit_o <- tryCatch(lmer(Y ~ Intervention + factor(quarter) + (1 | centerID), data = data,
                         REML = TRUE,
                         control = lmerControl(optimizer = "bobyqa", calc.derivs = TRUE,
                                               optCtrl = list(maxfun = maxfun))),
                    error = function(e) NULL)
  if (!is.null(fit_o)) {
    out$conv_overfit <- is_converged(fit_o); out$g_overfit <- grad_max(fit_o)
    if (out$conv_overfit) out$p_overfit <- 2 * (1 - pnorm(abs(summary(fit_o)$coefficients["Intervention", 3])))
  }
  out
}

MASTER_SEED <- 20261123            # same as v1: same L'Ecuyer stream, same convention
N_WORKERS   <- 6
OUT_ROOT    <- file.path("results_rev", "GRAD"); dir.create(OUT_ROOT, showWarnings = FALSE, recursive = TRUE)

p2_from_h <- function(es, P1 = 0.09177) sin(asin(sqrt(P1)) + es / 2)^2

lookup_es80 <- function(results_dir = "results_v2", outcome, J, icc) {
  d <- read.csv(file.path(results_dir, sprintf("power_%s_%dp_icc%s.csv", outcome, J, icc)))
  ok <- !duplicated(d$power_correct)
  approx(d$power_correct[ok], d$es[ok], xout = 80, rule = 1)$y
}

# ---- 0. Quick self-check: fit each model once; gradients must exist (fail fast, no wasted runs) ----
{
  set.seed(1)
  dd <- create_swd_design(24, 4, 140, 2)
  rb <- power_step_binary(0.09177, 0.09177, icc_to_tau2_binary(0.1), dd)
  rc <- power_step_continuous(0, icc_to_sigma2_cont(0.1), dd)
  if (is.na(rb$g_correct) || is.na(rb$g_overfit) || is.na(rc$g_correct) || is.na(rc$g_overfit))
    stop("[FATAL] optinfo$derivs still empty with calc.derivs = TRUE -- report the lme4 version for diagnosis; do not continue.")
  cat(sprintf("[check] gradients computable: binary max|grad| = %.2e / %.2e, continuous = %.2e / %.2e -- OK\n",
              rb$g_correct, rb$g_overfit, rc$g_correct, rc$g_overfit))
}

# ---- single-point diagnostic (same as v1) ---------------------------------------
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

# ---- 1. Remove v1's all-NA checkpoints ------------------------------------------
old <- list.files(OUT_ROOT, pattern = "^grad_.*\\.rds$", full.names = TRUE)
n_stale <- 0L
for (f in old) {
  s <- readRDS(f)
  if (is.na(s$g_correct_p50) || !is.finite(s$g_correct_max)) {
    file.remove(f, sub("\\.rds$", ".csv", f)); n_stale <- n_stale + 1L
  }
}
if (n_stale > 0) cat(sprintf("[clean] removed %d all-NA v1 checkpoints; will rerun\n", n_stale))

# ---- 2. Main loop ---------------------------------------------------------------
plan(multisession, workers = max(1, min(N_WORKERS, availableCores() - 2)))
handlers(global = TRUE); handlers("progress")

grid <- tidyr::crossing(outcome = c("binary", "continuous"), J = c(4, 5, 7, 9),
                        icc = c(0.05, 0.10, 0.20))
total <- nrow(grid) * 2; done_n <- 0L
for (k in seq_len(nrow(grid))) {
  cfg <- grid[k, ]
  es80 <- lookup_es80("results_v2", cfg$outcome, cfg$J, cfg$icc)
  for (es_val in c(0, es80)) {
    tag <- sprintf("%s_%dp_icc%g_es%.4f", cfg$outcome, cfg$J, cfg$icc, es_val)
    ckpt <- file.path(OUT_ROOT, paste0("grad_", tag, ".rds"))
    done_n <- done_n + 1L
    if (file.exists(ckpt)) next
    summ <- diag_point(cfg$outcome, cfg$J, cfg$icc, es_val)
    saveRDS(summ, ckpt)
    write.csv(summ, file.path(OUT_ROOT, paste0("grad_", tag, ".csv")), row.names = FALSE)
    cat(sprintf("[GRAD %d/%d] %s done | g_overfit p95=%.2e conv=%.1f%%\n",
                done_n, total, tag, summ$g_overfit_p95, summ$conv_overfit))
  }
}
plan(sequential)
cat("\n=== GRADIENT DIAGNOSTICS v2 COMPLETE (results_rev/GRAD/) ===\n")
cat("merge: bind_rows(lapply(list.files('results_rev/GRAD', '*.csv', full.names=TRUE), read.csv))\n")
