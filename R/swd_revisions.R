# ==============================================================================
# swd_revisions.R - Revision-round simulation modules (2026-11-22, rev 2)
#   B3R  interaction model rerun: estimand = equal-weight mean of period effects
#        over periods 2..J-1, explicitly identifiable parameterisation (period J
#        enters through the period main effect only -> full rank by construction,
#        no optimizer column dropping). Reviewer 2.3(b), Minor 6/9.
#   FE   cluster fixed effects + treatment-by-period under the control-only
#        trend, same estimand (continuous: LSDV-OLS; binary: linear probability
#        model, declared sensitivity; target for binary is the probability
#        difference, computed by numerical integration in the driver). Reviewer
#        2.3(e).
#   BR   binary baseline-rate sensitivity of the break-even threshold at fixed
#        standardized h (driver scans gamma; reuses trend_step_binary). Reviewer
#        2.2(c).
#
# rev 3 (2026-11-23): BUGFIX in fe_step() binary branch -- Y was generated as a
#   continuous latent variable (linear predictor + N(0,1) noise) and analysed
#   by lm(), i.e. LSDV-OLS on the latent scale instead of the declared LPM on
#   Bernoulli outcomes. Detected via (i) estimates matching the logit-scale
#   contrast B1 - gamma*mean(t-1) rather than the probability-scale
#   pd_target_binary() target, and (ii) empseF byte-identical to the continuous
#   twin cells. Fixed below: Y now drawn as rbinom(1, plogis(eta)). Rerun of the
#   4 binary cells confirms |biasF| <= 0.0006 vs the integration targets
#   (+0.0023/-0.0123/-0.0281/-0.0824) with empseF 0.008-0.011, no longer
#   identical to the continuous twins.
#
# Requires: swd_core.R + swd_extensions.R sourced (get_trt, p_z, is_converged,
# sc_control_only, trend_step_binary, p2_from_h).
# ==============================================================================

suppressPackageStartupMessages({ library(dplyr); library(tidyr) })

# ------------------------------------------------------------------------------
# Identifiable interaction columns + contrast (shared by B3R and FE)
# ------------------------------------------------------------------------------
add_inter_cols <- function(data) {
  J <- max(data$quarter)
  for (t in 2:(J - 1))
    data[[paste0("X_", t)]] <- as.integer(data$Intervention == 1 & data$quarter == t)
  data
}
inter_rhs <- function(J) paste(paste0("X_", 2:(J - 1)), collapse = " + ")

#' Equal-weight contrast over X_2..X_{J-1}: beta = mean period effect, se from vcov.
#' fix 2026-11-22: coef() on merMod objects returns per-cluster coefficients (a
#' list); fixed effects must be extracted with fixef(). Plain lm keeps coef().
contrast_w <- function(fit, J) {
  terms <- paste0("X_", 2:(J - 1))
  V <- vcov(fit)
  if (!all(terms %in% rownames(V)))
    stop("[CONTRAST] interaction columns missing from model (rank problem?).")
  fe <- if (inherits(fit, "merMod")) lme4::fixef(fit) else coef(fit)
  w <- setNames(rep(1 / (J - 2), J - 2), terms)
  list(beta = sum(w * fe[terms]), se = sqrt(drop(t(w) %*% V[terms, terms] %*% w)))
}

# ------------------------------------------------------------------------------
# B3R: three models on a common DGM (trend on control periods only by default)
#   model 0 unadjusted | model 1 categorical | model 2 treatment x period
#   target = beta_true (homogeneous effect; trend acts on control periods only,
#   so the period-specific effect equals beta_true for every period)
# ------------------------------------------------------------------------------
b3r_engine <- function(out, data, J, family, nAGQ, maxfun) {
  f0 <- tryCatch(
    if (family == "binomial")
      glmer(Y ~ Intervention + (1 | centerID), data = data, family = binomial, nAGQ = nAGQ,
            control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = maxfun)))
    else
      lmer(Y ~ Intervention + (1 | centerID), data = data, REML = TRUE,
           control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = maxfun))),
    error = function(e) NULL)
  if (!is.null(f0)) { e <- get_trt(f0); out$conv0 <- is_converged(f0)
                      if (out$conv0) { out$beta0 <- e$beta; out$se0 <- e$se; out$p0 <- p_z(e$z) } }
  f1 <- tryCatch(
    if (family == "binomial")
      glmer(Y ~ Intervention + factor(quarter) + (1 | centerID), data = data, family = binomial,
            nAGQ = nAGQ, control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = maxfun)))
    else
      lmer(Y ~ Intervention + factor(quarter) + (1 | centerID), data = data, REML = TRUE,
           control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = maxfun))),
    error = function(e) NULL)
  if (!is.null(f1)) { e <- get_trt(f1); out$conv1 <- is_converged(f1)
                      if (out$conv1) { out$beta1 <- e$beta; out$se1 <- e$se; out$p1 <- p_z(e$z) } }
  f2 <- tryCatch(
    if (family == "binomial")
      glmer(as.formula(paste("Y ~ factor(quarter) +", inter_rhs(J), "+ (1 | centerID)")),
            data = data, family = binomial, nAGQ = nAGQ,
            control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = maxfun)))
    else
      lmer(as.formula(paste("Y ~ factor(quarter) +", inter_rhs(J), "+ (1 | centerID)")),
           data = data, REML = TRUE,
           control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = maxfun))),
    error = function(e) NULL)
  if (!is.null(f2)) { out$conv2 <- is_converged(f2)
                      if (out$conv2) { cc <- contrast_w(f2, J); out$beta2 <- cc$beta
                                       out$se2 <- cc$se; out$p2 <- p_z(cc$beta / cc$se) } }
  out
}

b3r_step_continuous <- function(d, trend_fn, sigma2_u, design_data, sigma2_e = 1,
                                maxfun = ifelse(max(design_data$quarter) >= 9, 3e5, 2e5)) {
  data <- add_inter_cols(design_data); J <- max(data$quarter)
  beta_true <- d * sqrt(sigma2_u + sigma2_e)
  site_eff <- data %>% distinct(centerID) %>% mutate(u = rnorm(n(), 0, sqrt(sigma2_u)))
  data <- data %>% left_join(site_eff, by = "centerID") %>%
    mutate(tr = trend_fn(quarter, Intervention),
           Y  = beta_true * Intervention + tr + u + rnorm(n(), 0, sqrt(sigma2_e)))
  b3r_engine(list(beta_true = beta_true,
                  beta0 = NA, se0 = NA, p0 = NA, conv0 = FALSE,
                  beta1 = NA, se1 = NA, p1 = NA, conv1 = FALSE,
                  beta2 = NA, se2 = NA, p2 = NA, conv2 = FALSE),
             data, J, "gaussian", 1L, maxfun)
}

b3r_step_binary <- function(P1, P2, trend_fn, tau2, design_data, nAGQ = 1,
                            maxfun = ifelse(max(design_data$quarter) >= 9, 3e5, 2e5)) {
  data <- add_inter_cols(design_data); J <- max(data$quarter)
  c_z <- 16 * sqrt(3) / (15 * pi); corr <- sqrt(1 + c_z^2 * tau2)
  B0 <- qlogis(P1) * corr; B1 <- qlogis(P2) * corr - B0
  site_eff <- data %>% distinct(centerID) %>% mutate(u = rnorm(n(), 0, sqrt(tau2)))
  data <- data %>% left_join(site_eff, by = "centerID") %>%
    mutate(tr = trend_fn(quarter, Intervention),
           eta = B0 + B1 * Intervention + tr + u, Y = rbinom(n(), 1, plogis(eta)))
  b3r_engine(list(beta_true = B1,
                  beta0 = NA, se0 = NA, p0 = NA, conv0 = FALSE,
                  beta1 = NA, se1 = NA, p1 = NA, conv1 = FALSE,
                  beta2 = NA, se2 = NA, p2 = NA, conv2 = FALSE),
             data, J, "binomial", nAGQ, maxfun)
}

# ------------------------------------------------------------------------------
# FE: cluster FE + treatment-by-period (same estimand; target passed in for
# binary = probability difference from numerical integration)
# ------------------------------------------------------------------------------
fe_step <- function(is_binary, d = NULL, P1 = NULL, P2 = NULL, trend_fn,
                    beta_true, sigma2_u = 0.1111, tau2 = 0.3655,
                    design_data, sigma2_e = 1) {
  data <- add_inter_cols(design_data); J <- max(data$quarter)
  s2 <- if (is_binary) tau2 else sigma2_u
  site_eff <- data %>% distinct(centerID) %>% mutate(u = rnorm(n(), 0, sqrt(s2)))
  data <- data %>% left_join(site_eff, by = "centerID")
  if (is_binary) {
    c_z <- 16 * sqrt(3) / (15 * pi); corr <- sqrt(1 + c_z^2 * tau2)
    B0 <- qlogis(P1) * corr; B1 <- qlogis(P2) * corr - B0
    data <- data %>% mutate(
      tr = trend_fn(quarter, Intervention),
      Y  = rbinom(n(), 1, plogis(B0 + B1 * Intervention + tr + u))   # rev 3 fix: Bernoulli LPM, was latent-scale OLS
    )
  } else {
    data <- data %>% mutate(tr = trend_fn(quarter, Intervention),
                            Y = beta_true * Intervention + tr + u + rnorm(n(), 0, sqrt(sigma2_e)))
  }
  out <- list(beta_true = beta_true, betaF = NA, seF = NA, pF = NA, convF = TRUE)
  fF <- tryCatch(lm(as.formula(paste("Y ~ factor(centerID) + factor(quarter) +", inter_rhs(J))),
                    data = data), error = function(e) NULL)
  if (!is.null(fF)) { cc <- contrast_w(fF, J); out$betaF <- cc$beta
                      out$seF <- cc$se; out$pF <- p_z(cc$beta / cc$se) }
  out
}

#' Numerical-integration target for the FE/LPM binary cells: probability
#' difference averaged over periods 2..J-1, integrating over u ~ N(0, tau2).
pd_target_binary <- function(P1, P2, gamma, tau2, J, n_mc = 50000, seed = 1) {
  set.seed(seed)
  c_z <- 16 * sqrt(3) / (15 * pi); corr <- sqrt(1 + c_z^2 * tau2)
  B0 <- qlogis(P1) * corr; B1 <- qlogis(P2) * corr - B0
  u  <- rnorm(n_mc, 0, sqrt(tau2))
  p1 <- plogis(B0 + B1 + u)
  mean(sapply(2:(J - 1), function(t) mean(p1 - plogis(B0 + gamma * (t - 1) + u))))
}

# ------------------------------------------------------------------------------
# Summarisers
# ------------------------------------------------------------------------------
summarise_b3r_cell <- function(reps) {
  df <- bind_rows(lapply(reps, as_tibble)); bt <- df$beta_true[1]
  est <- function(b, p) { ok <- !is.na(df[[b]])
    c(bias = mean(df[[b]][ok]) - bt, empse = sd(df[[b]][ok]),
      mse = mean((df[[b]][ok] - bt)^2), power = mean(df[[p]][ok] < 0.05) * 100) }
  e0 <- est("beta0","p0"); e1 <- est("beta1","p1"); e2 <- est("beta2","p2")
  tibble(bias0 = unname(e0["bias"]), mse0 = unname(e0["mse"]), power0 = unname(e0["power"]),
         bias1 = unname(e1["bias"]), mse1 = unname(e1["mse"]), power1 = unname(e1["power"]),
         bias2 = unname(e2["bias"]), mse2 = unname(e2["mse"]), power2 = unname(e2["power"]),
         empse2 = unname(e2["empse"]),
         conv0 = mean(df$conv0)*100, conv1 = mean(df$conv1)*100, conv2 = mean(df$conv2)*100)
}
summarise_fe_cell <- function(reps) {
  df <- bind_rows(lapply(reps, as_tibble)); bt <- df$beta_true[1]
  ok <- !is.na(df$betaF)
  tibble(biasF = mean(df$betaF[ok]) - bt, empseF = sd(df$betaF[ok]),
         mseF = mean((df$betaF[ok] - bt)^2), powerF = mean(df$pF[ok] < 0.05) * 100,
         convF = mean(df$convF) * 100, n = sum(ok))
}
