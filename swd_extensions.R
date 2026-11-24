# ==============================================================================
# swd_extensions.R - MVP-plus extension modules (2026-10-12, rev 4)
#   B1  systematic linear-trend break-even scan
#   B2  scenario library (step / seasonal / quadratic / control-only)
#   C   design-space sensitivity (I, K) using the original power_step_* engines
#   D   inference sensitivity (REML/ML, KR/Satterthwaite/t, nAGQ)
#
# rev 5 (2026-10-22): canonical variant-level summary summarise_variant()
#   uses na.rm semantics - a failed replicate (p = NA, see rev 4) is excluded
#   from BOTH numerator and denominator. The driver's previous inline summary
#   counted failures as non-rejections. All deposited D cells have n = 1000
#   (zero failures), so the two conventions give identical numbers; rev 5 is
#   the canonical form for future reruns.
#
# rev 4 fix [2026-10-20]: the D-module replicate functions wrapped their model
#   FIT in tryCatch but left the p-value computation unprotected. When
#   lmerTest's Kenward-Roger path failed on an individual replicate
#   (.asTMBHessianMer / .as_lmerModLmerTest: "unable to extract covariance
#   matrix / deviance function from model fit" - singular or boundary fits),
#   the error propagated through future_map and aborted the entire scan,
#   losing the whole cell. The inference block is now inside tryCatch:
#   a failed replicate is recorded as p = NA (excluded from the power mean)
#   instead of killing the run. Same protection added to the binary variant.
#
# rev 3 fix: Kenward-Roger branch now passes ddf = "Kenward-Roger" explicitly
#   (contest1D defaults to Satterthwaite) and extracts the p-value column by
#   position, since the 'Pr(>F)' name is not guaranteed across lmerTest versions.
#
# Conventions match swd_core.R: L'Ecuyer seeds come from the DRIVER (future_map
# seed = TRUE); no set.seed() inside replicate functions; unified convergence
# criterion via is_converged(); coefficient extraction by NAME with hard stops.
# Requires: swd_core.R sourced first.
#
# rev 2 fixes: (i) Kenward-Roger contrast vector now spans all J+1 fixed effects;
# (ii) t degrees of freedom = I - (J+1) for the over-fitted model, independent
# of REML/ML; (iii) scenario table uses explicit list columns.
# ==============================================================================

suppressPackageStartupMessages({ library(dplyr); library(tidyr) })

# ------------------------------------------------------------------------------
# 0. Robust coefficient extraction (audit item: unify named indexing)
# ------------------------------------------------------------------------------
get_trt <- function(fit, term = "Intervention") {
  cf <- coef(summary(fit))
  if (!term %in% rownames(cf))
    stop("[EXTRACT] term '", term, "' not found in model coefficients.")
  zcol <- if ("z value" %in% colnames(cf)) "z value" else "t value"
  list(beta = unname(cf[term, "Estimate"]),
       se   = unname(cf[term, "Std. Error"]),
       z    = unname(cf[term, zcol]))
}
p_z <- function(z) 2 * (1 - pnorm(abs(z)))
p_t <- function(z, df) 2 * pt(-abs(z), df = df)

# ==============================================================================
# B. Temporal-effect scenarios
# ==============================================================================

# ---- B.0 scenario builders: each returns f(period, x) -> additive offset ----
# Continuous: offset in SD units (sigma2_e = 1). Binary: offset on the logit scale.
sc_linear       <- function(lambda) function(t, x) lambda * (t - 1)
sc_step         <- function(delta, J, c = NULL) { if (is.null(c)) c <- ceiling(J / 2)
                                                  function(t, x) delta * as.integer(t >= c) }
sc_seasonal     <- function(delta, cycle = 4) function(t, x) delta * sin(2 * pi * (t - 1) / cycle)
sc_quadratic    <- function(delta, J) { z <- (1:J) - (J + 1) / 2
                                        s <- z^2 / mean(z^2) - 1   # centered, typical size ~delta
                                        function(t, x) delta * s[t] }
sc_control_only <- function(gamma) function(t, x) gamma * (t - 1) * (1 - x)  # control periods only

# ---- B.1 replicate engines (return estimates, not only p-values) -------------

#' Continuous outcome under an arbitrary temporal scenario.
#' DGM: y = beta_true*x + trend_fn(period, x) + u + e
trend_step_continuous <- function(d, trend_fn, sigma2_u, design_data, sigma2_e = 1,
                                  maxfun = ifelse(max(design_data$quarter) >= 9, 3e5, 2e5)) {
  data <- design_data
  beta_true <- d * sqrt(sigma2_u + sigma2_e)
  site_eff <- data %>% distinct(centerID) %>% mutate(u = rnorm(n(), 0, sqrt(sigma2_u)))
  data <- data %>% left_join(site_eff, by = "centerID") %>%
    mutate(tr = trend_fn(quarter, Intervention),
           Y  = beta_true * Intervention + tr + u + rnorm(n(), 0, sqrt(sigma2_e)))
  out <- list(beta_true = beta_true,
              beta0 = NA, se0 = NA, p0 = NA, conv0 = FALSE,
              beta1 = NA, se1 = NA, p1 = NA, conv1 = FALSE)
  f0 <- tryCatch(lmer(Y ~ Intervention + (1 | centerID), data = data, REML = TRUE,
                      control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = maxfun))),
                 error = function(e) NULL)
  if (!is.null(f0)) { e0 <- get_trt(f0); out$conv0 <- is_converged(f0)
                      if (out$conv0) { out$beta0 <- e0$beta; out$se0 <- e0$se; out$p0 <- p_z(e0$z) } }
  f1 <- tryCatch(lmer(Y ~ Intervention + factor(quarter) + (1 | centerID), data = data, REML = TRUE,
                      control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = maxfun))),
                 error = function(e) NULL)
  if (!is.null(f1)) { e1 <- get_trt(f1); out$conv1 <- is_converged(f1)
                      if (out$conv1) { out$beta1 <- e1$beta; out$se1 <- e1$se; out$p1 <- p_z(e1$z) } }
  out
}

#' Binary outcome under an arbitrary temporal scenario.
#' DGM: logit P(Y=1) = B0 + B1*x + trend_fn(period, x) + u  (Zeger-corrected B0, B1)
#' beta_true = B1 is the conditional log-OR; marginal log-OR ~= B1 / sqrt(1+c^2*tau2).
trend_step_binary <- function(P1, P2, trend_fn, tau2, design_data, nAGQ = 1,
                              maxfun = ifelse(max(design_data$quarter) >= 9, 3e5, 2e5)) {
  c_z  <- 16 * sqrt(3) / (15 * pi)
  corr <- sqrt(1 + c_z^2 * tau2)
  B0 <- qlogis(P1) * corr
  B1 <- qlogis(P2) * corr - B0
  data <- design_data
  site_eff <- data %>% distinct(centerID) %>% mutate(u = rnorm(n(), 0, sqrt(tau2)))
  data <- data %>% left_join(site_eff, by = "centerID") %>%
    mutate(tr = trend_fn(quarter, Intervention),
           eta = B0 + B1 * Intervention + tr + u,
           Y = rbinom(n(), 1, plogis(eta)))
  out <- list(beta_true = B1,                       # conditional log-OR target
              beta0 = NA, se0 = NA, p0 = NA, conv0 = FALSE,
              beta1 = NA, se1 = NA, p1 = NA, conv1 = FALSE)
  f0 <- tryCatch(glmer(Y ~ Intervention + (1 | centerID), data = data, family = binomial,
                       nAGQ = nAGQ, control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = maxfun))),
                 error = function(e) NULL)
  if (!is.null(f0)) { e0 <- get_trt(f0); out$conv0 <- is_converged(f0)
                      if (out$conv0) { out$beta0 <- e0$beta; out$se0 <- e0$se; out$p0 <- p_z(e0$z) } }
  f1 <- tryCatch(glmer(Y ~ Intervention + factor(quarter) + (1 | centerID), data = data, family = binomial,
                       nAGQ = nAGQ, control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = maxfun))),
                 error = function(e) NULL)
  if (!is.null(f1)) { e1 <- get_trt(f1); out$conv1 <- is_converged(f1)
                      if (out$conv1) { out$beta1 <- e1$beta; out$se1 <- e1$se; out$p1 <- p_z(e1$z) } }
  out
}

# ---- B.2 cell summariser ------------------------------------------------------
summarise_trend_cell <- function(reps) {          # reps: list of replicate outputs
  df <- bind_rows(lapply(reps, as_tibble))
  bt <- df$beta_true[1]
  est <- function(b) {
    ok <- !is.na(df[[b]]); pk <- sub("^beta", "p", b)
    c(n = sum(ok),
      bias = mean(df[[b]][ok]) - bt,
      empse = sd(df[[b]][ok]),
      mse = mean((df[[b]][ok] - bt)^2),
      power = mean(df[[pk]][ok] < 0.05) * 100)
  }
  e0 <- est("beta0"); e1 <- est("beta1")
  tibble(bias0 = unname(e0["bias"]), empse0 = unname(e0["empse"]),
         mse0 = unname(e0["mse"]), power0 = unname(e0["power"]),
         bias1 = unname(e1["bias"]), empse1 = unname(e1["empse"]),
         mse1 = unname(e1["mse"]), power1 = unname(e1["power"]),
         conv0 = mean(df$conv0) * 100, conv1 = mean(df$conv1) * 100)
}

# ==============================================================================
# C. Design-space sensitivity (reuses power_step_* from swd_core.R)
# ==============================================================================
make_es_grid_low <- function(P1 = 0.09177) {       # dense low region only (es80 lives here)
  es <- round(seq(0, 0.10, by = 0.005), 4)
  tibble(es = es, P2 = sin(asin(sqrt(P1)) + es / 2)^2)
}

# ==============================================================================
# D. Inference sensitivity (over-fitted model; df = I - (J+1) throughout)
# ==============================================================================

#' D variants, continuous: reml_z (baseline), ml_z, reml_t (t, df = I-(J+1)), reml_kr (Kenward-Roger)
#'
#' rev 4: the inference block (KR contrast or z/t extraction) is evaluated
#' inside tryCatch. lmerTest's Kenward-Roger machinery can throw on individual
#' replicates (singular/boundary fits: "unable to extract covariance matrix /
#' deviance function from model fit"); such replicates now return p = NA and
#' are excluded from the cell summary instead of aborting the parallel scan.
power_step_continuous_D <- function(d, sigma2_u, design_data, variant = "reml_z",
                                    sigma2_e = 1, maxfun = 2e5) {
  if (variant %in% c("reml_kr", "reml_sat") && !requireNamespace("lmerTest", quietly = TRUE))
    return(list(p = NA_real_, conv = FALSE, variant = variant))
  data <- design_data
  J <- max(data$quarter); I <- n_distinct(data$centerID); dfree <- I - (J + 1)
  beta1 <- d * sqrt(sigma2_u + sigma2_e)
  site_eff <- data %>% distinct(centerID) %>% mutate(u = rnorm(n(), 0, sqrt(sigma2_u)))
  data <- data %>% left_join(site_eff, by = "centerID") %>%
    mutate(Y = beta1 * Intervention + u + rnorm(n(), 0, sqrt(sigma2_e)))
  p <- NA_real_; conv <- FALSE
  fit <- tryCatch(lmer(Y ~ Intervention + factor(quarter) + (1 | centerID), data = data,
                       REML = (variant != "ml_z"),
                       control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = maxfun))),
                  error = function(e) NULL)
  if (!is.null(fit)) {
    conv <- is_converged(fit)
    if (conv) {
      p <- tryCatch({
        if (variant == "reml_kr") {
          L <- numeric(J + 1); L[2] <- 1                     # Intervention is column 2 of X
          ct <- lmerTest::contest1D(fit, L = L, ddf = "Kenward-Roger")  # explicit KR (default is Satterthwaite)
          ct[[ncol(ct)]][1]                                  # p-value column, robust to lmerTest version naming
        } else {
          e <- get_trt(fit)
          if (variant == "reml_t") p_t(e$z, dfree) else p_z(e$z)
        }
      }, error = function(e) NA_real_)
    }
  }
  list(p = p, conv = conv, variant = variant)
}

#' D variants, binary: nagq1_z (baseline), nagq7_z, nagq1_t (t, df = I-(J+1))
#'
#' rev 4: coefficient extraction wrapped in tryCatch for defensive consistency
#' with the continuous variant (a failed extraction now yields p = NA).
power_step_binary_D <- function(P1, P2, tau2, design_data, variant = "nagq1_z", maxfun = 2e5) {
  c_z <- 16 * sqrt(3) / (15 * pi); corr <- sqrt(1 + c_z^2 * tau2)
  B0 <- qlogis(P1) * corr; B1 <- qlogis(P2) * corr - B0
  data <- design_data
  J <- max(data$quarter); I <- n_distinct(data$centerID); dfree <- I - (J + 1)
  site_eff <- data %>% distinct(centerID) %>% mutate(u = rnorm(n(), 0, sqrt(tau2)))
  data <- data %>% left_join(site_eff, by = "centerID") %>%
    mutate(eta = B0 + B1 * Intervention + u, Y = rbinom(n(), 1, plogis(eta)))
  nAGQ <- if (variant == "nagq7_z") 7L else 1L
  p <- NA_real_; conv <- FALSE
  fit <- tryCatch(glmer(Y ~ Intervention + factor(quarter) + (1 | centerID), data = data,
                        family = binomial, nAGQ = nAGQ,
                        control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = maxfun))),
                  error = function(e) NULL)
  if (!is.null(fit)) {
    conv <- is_converged(fit)
    if (conv) {
      p <- tryCatch({
        e <- get_trt(fit)
        if (variant == "nagq1_t") p_t(e$z, dfree) else p_z(e$z)
      }, error = function(e) NA_real_)
    }
  }
  list(p = p, conv = conv, variant = variant)
}

# ==============================================================================
# Variant-level summary (rev 5) - canonical na.rm semantics
# ==============================================================================
#' Summarize one D-variant: failed replicates (p = NA, rev 4) are excluded from
#' both numerator and denominator; conv keeps the full-replicate denominator.
summarise_variant <- function(reps, v) {
  rr <- bind_rows(lapply(reps, as_tibble))
  tibble(variant = v,
         power = mean(rr$p < 0.05, na.rm = TRUE) * 100,
         conv  = mean(rr$conv) * 100,
         n     = sum(!is.na(rr$p)))
}

# ==============================================================================
# Analytic design metrics (Appendix A validation, no simulation needed)
# ==============================================================================
#' Closed-form collinearity R2 and inflation for the canonical balanced SWD (start=2)
theory_inflation <- function(J) sqrt(2 * (J - 1) / (J - 2))
theory_R2        <- function(J) J / (2 * (J - 1))
