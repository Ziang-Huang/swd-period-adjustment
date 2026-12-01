# ==============================================================================
# swd_core.R - Unified core function library (revision, September 2026)
#
# Change log vs. the thesis-version code:
#   [M1] Design generator rewritten: explicit batch allocation + stop() checks,
#        eliminating never-treated batches
#   [Reproducibility] Removed set.seed(NULL) from power_step; the L'Ecuyer
#        parallel seed stream is now fully deterministic
#   [Convergence] Single unified convergence criterion across all configurations
#        (previously relaxed further for 8-period models)
#   [Grid] Effect sizes are defined on the h/d grid; binary P2 values are
#        back-solved from h, so the grid genuinely covers [0, 0.30]
#
# v1.2 (2026-09-12, reviewer-approved): densified effect-size grid.
#        The 80%-power thresholds (es80) fall in [0, 0.10] where power curves
#        are steep, so the low region now uses step 0.005 (was 0.015),
#        reducing the bracketing width for es80 interpolation from 0.015 to
#        0.005. Total: 34 points (21 dense + 13 regular). Compute +62%.
#
# Design: I = 24 clusters fixed, J in {4, 5, 7, 9}, R = 24/(J-1);
#         every cluster transitions to intervention by the final period.
# ==============================================================================

suppressPackageStartupMessages({
  library(lme4)
  library(dplyr)
  library(tidyr)
})

# ------------------------------------------------------------------------------
# 1. Design generator (core of the M1 fix)
# ------------------------------------------------------------------------------
#' Generate a canonical stepped wedge design matrix
#' @param numsites Number of clusters (fixed at 24 in this study)
#' @param quarters Number of periods J in {4,5,7,9} (requires numsites %% (J-1) == 0)
#' @param numcell Observations per cluster-period (140)
#' @param start First intervention period (2, guaranteeing one pure control period)
#' @return Individual-level design data frame
create_swd_design <- function(numsites = 24, quarters, numcell = 140, start = 2) {

  J_minus_1 <- quarters - start + 1          # number of transition sequences
  if (numsites %% J_minus_1 != 0) {
    stop("[DESIGN] Not a canonical SWD: numsites=", numsites,
         " is not divisible by the number of sequences J-1=",
         J_minus_1, ". Adjust J or I (this study fixes I=24, hence J in {4,5,7,9}).")
  }
  R <- numsites / J_minus_1

  design <- expand.grid(centerID = 1:numsites, quarter = 1:quarters) %>%
    arrange(centerID, quarter)
  design$Intervention <- 0L

  # Explicit batch allocation: batch s (clusters (s-1)R+1 through sR) receives
  # the intervention from period (start+s-1) onward
  for (s in seq_len(J_minus_1)) {
    batch_ids <- ((s - 1) * R + 1):(s * R)
    design$Intervention[design$centerID %in% batch_ids &
                          design$quarter >= (start + s - 1)] <- 1L
  }

  # ---- Mandatory validation (any violation aborts immediately) ----
  final_status <- design$Intervention[design$quarter == quarters]
  if (!all(final_status == 1L))
    stop("[DESIGN] Some clusters never receive the intervention - invalid design, aborting.")

  if (any(design$Intervention[design$quarter == 1] == 1L))
    stop("[DESIGN] Intervention present in period 1 - check the 'start' parameter.")

  entry_n <- design[design$Intervention == 1, ] %>%
    group_by(centerID) %>% summarise(e = min(quarter), .groups = "drop") %>%
    count(e) %>% pull(n)
  if (length(unique(entry_n)) != 1L)
    stop("[DESIGN] Unbalanced batches: ", paste(entry_n, collapse = ", "))

  # Expand to individual level
  design %>% uncount(numcell) %>% mutate(obs_id = row_number())
}

# ------------------------------------------------------------------------------
# 2. Unified convergence criterion (single version for all configurations)
# ------------------------------------------------------------------------------
#' Unified criterion: no optimizer warnings AND (gradient criterion met OR
#' optimizer terminated normally).
#' Gradient criterion: >50% of components < tol AND maximum < 10*tol (tol = 0.01)
is_converged <- function(fit, grad_tol = 0.01) {
  no_messages <- length(fit@optinfo$conv$lme4$messages) == 0
  has_grads <- !is.null(fit@optinfo$derivs) && !is.null(fit@optinfo$derivs$gradient)
  if (has_grads) {
    gm <- abs(fit@optinfo$derivs$gradient)
    grad_ok <- (mean(gm < grad_tol, na.rm = TRUE) > 0.5) &&
               (max(gm, na.rm = TRUE) < 10 * grad_tol)
  } else grad_ok <- TRUE
  opt_ok <- !is.null(fit@optinfo$conv$opt) && fit@optinfo$conv$opt == 0
  no_messages && (grad_ok || opt_ok)
}

grad_max <- function(fit) {
  if (!is.null(fit@optinfo$derivs$gradient)) max(abs(fit@optinfo$derivs$gradient), na.rm = TRUE) else NA_real_
}

calculate_mc_se <- function(p, n) sqrt(p * (1 - p) / n)

# ------------------------------------------------------------------------------
# 3. ICC -> variance-component mapping
# ------------------------------------------------------------------------------
icc_to_tau2_binary  <- function(icc) icc * (pi^2 / 3) / (1 - icc)  # latent scale
icc_to_sigma2_cont  <- function(icc, sigma2_e = 1) icc / (1 - icc) * sigma2_e

# ------------------------------------------------------------------------------
# 4. Effect-size grid: h/d in [0, 0.30], 34 points (v1.2 densified).
#    The 80%-power thresholds fall in the steep region [0, 0.10], so this
#    region uses step 0.005; the remainder uses step 0.015.
#    Binary P2 values are back-solved from h (strictly one-to-one and monotone).
# ------------------------------------------------------------------------------
make_es_grid <- function(P1 = 0.09177) {
  es <- round(c(seq(0, 0.10, by = 0.005),      # 21 dense points: es80 lives here
                seq(0.12, 0.30, by = 0.015)),  # 13 regular points
              4)
  P2 <- sin(asin(sqrt(P1)) + es / 2)^2         # intervention rate back-solved from h
  tibble(es = es, P2 = P2)                     # es=0 is the null (type I error)
}

# ------------------------------------------------------------------------------
# 5. Single simulation replicate - binary outcome
# ------------------------------------------------------------------------------
power_step_binary <- function(P1, P2, tau2, design_data, nAGQ = 1,
                              maxfun = ifelse(max(design_data$quarter) >= 9, 3e5, 2e5)) {

  data <- design_data
  # Zeger marginalization correction (logit link non-collapsibility)
  c_z <- 16 * sqrt(3) / (15 * pi)
  corr <- sqrt(1 + c_z^2 * tau2)
  B0 <- qlogis(P1) * corr
  B1 <- qlogis(P2) * corr - B0

  # Random effects (note: no set.seed(NULL) here; the current parallel
  # seed stream is used, preserving strict reproducibility)
  site_eff <- data %>% distinct(centerID) %>%
    mutate(u = rnorm(n(), 0, sqrt(tau2)))
  data <- data %>% left_join(site_eff, by = "centerID") %>%
    mutate(eta = B0 + B1 * Intervention + u,
           Y = rbinom(n(), 1, plogis(eta)))

  out <- list(p_correct = NA, p_overfit = NA, conv_correct = FALSE, conv_overfit = FALSE,
              g_correct = NA, g_overfit = NA)

  # Correctly specified model
  fit_c <- tryCatch(glmer(Y ~ Intervention + (1 | centerID), data = data,
                          family = binomial, nAGQ = nAGQ,
                          control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = maxfun))),
                    error = function(e) NULL)
  if (!is.null(fit_c)) {
    out$conv_correct <- is_converged(fit_c); out$g_correct <- grad_max(fit_c)
    if (out$conv_correct) out$p_correct <- 2 * (1 - pnorm(abs(summary(fit_c)$coefficients[2, 3])))
  }
  # Over-fitted model (adds J-1 period indicators)
  fit_o <- tryCatch(glmer(Y ~ Intervention + factor(quarter) + (1 | centerID), data = data,
                          family = binomial, nAGQ = nAGQ,
                          control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = maxfun))),
                    error = function(e) NULL)
  if (!is.null(fit_o)) {
    out$conv_overfit <- is_converged(fit_o); out$g_overfit <- grad_max(fit_o)
    if (out$conv_overfit) out$p_overfit <- 2 * (1 - pnorm(abs(summary(fit_o)$coefficients["Intervention", 3])))
  }
  out
}

# ------------------------------------------------------------------------------
# 6. Single simulation replicate - continuous outcome
# ------------------------------------------------------------------------------
power_step_continuous <- function(d, sigma2_u, design_data, sigma2_e = 1,
                                  maxfun = ifelse(max(design_data$quarter) >= 9, 3e5, 2e5)) {

  data <- design_data
  beta1 <- d * sqrt(sigma2_u + sigma2_e)   # d = beta1 / sqrt(sigma_u^2 + sigma_e^2)
  site_eff <- data %>% distinct(centerID) %>%
    mutate(u = rnorm(n(), 0, sqrt(sigma2_u)))
  data <- data %>% left_join(site_eff, by = "centerID") %>%
    mutate(Y = beta1 * Intervention + u + rnorm(n(), 0, sqrt(sigma2_e)))

  out <- list(p_correct = NA, p_overfit = NA, conv_correct = FALSE, conv_overfit = FALSE,
              g_correct = NA, g_overfit = NA)

  fit_c <- tryCatch(lmer(Y ~ Intervention + (1 | centerID), data = data, REML = TRUE,
                         control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = maxfun))),
                    error = function(e) NULL)
  if (!is.null(fit_c)) {
    out$conv_correct <- is_converged(fit_c); out$g_correct <- grad_max(fit_c)
    if (out$conv_correct) out$p_correct <- 2 * (1 - pnorm(abs(summary(fit_c)$coefficients[2, 3])))
  }
  fit_o <- tryCatch(lmer(Y ~ Intervention + factor(quarter) + (1 | centerID), data = data, REML = TRUE,
                         control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = maxfun))),
                    error = function(e) NULL)
  if (!is.null(fit_o)) {
    out$conv_overfit <- is_converged(fit_o); out$g_overfit <- grad_max(fit_o)
    if (out$conv_overfit) out$p_overfit <- 2 * (1 - pnorm(abs(summary(fit_o)$coefficients["Intervention", 3])))
  }
  out
}
