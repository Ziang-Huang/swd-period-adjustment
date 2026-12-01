# ==============================================================================
# swd_interaction.R - Extension B3: treatment x period interaction model under
# the control-only trend (audit follow-up to the B2 control_only finding).
#
# Motivation (manuscript 3.7 / 4.3(iii)): for trends confined to control periods,
# categorical period main effects leave a treatment-confounded remainder (adjusted
# bias ~2.3x the unadjusted bias). The recommended remedy - explicit
# treatment-by-period interaction modelling - is tested here against the same DGM.
#
# Estimand: the AVERAGE intervention effect over post-baseline periods 2..J.
# In the interaction model (treatment coding), the period-t treatment effect is
# beta_Intervention + beta_Intervention:quarter_t (t >= 2); we average these J-1
# contrasts with equal weights. For models without interaction this reduces to
# the Intervention coefficient, so all three models are compared on the same
# estimand. Under the homogeneous-effect DGM (beta_true constant over periods)
# the average effect equals beta_true for every model.
#
# Conventions match swd_extensions.R: L'Ecuyer seeds come from the DRIVER
# (future_map seed = TRUE); no set.seed() inside replicate functions; unified
# convergence criterion via is_converged(); extraction by NAME with hard stops.
# Requires: swd_core.R sourced first.
# ==============================================================================

suppressPackageStartupMessages({ library(dplyr); library(tidyr) })

# ------------------------------------------------------------------------------
# Average-effect contrast extractor (all three models, same estimand)
# ------------------------------------------------------------------------------
#' Extract the average post-baseline treatment effect from a fitted model.
#' L[Intervention] = 1; L[Intervention:quarter_t] = 1/(J-1) for each interaction
#' term; all other entries 0. SE via the delta method on the fixed-effect
#' covariance: se = sqrt(L' V L).
get_trt_avg <- function(fit) {
  cf <- coef(summary(fit))
  fe <- rownames(cf)
  iv <- grep("Intervention:", fe, value = TRUE, fixed = TRUE)
  if (!"Intervention" %in% fe || length(iv) == 0L)
    stop("[EXTRACT] 'Intervention' or its interaction terms not found; ",
         "cannot form the average-effect contrast.")
  k <- length(iv)                                   # number of post-baseline periods
  L <- setNames(rep(0, length(fe)), fe)
  L["Intervention"] <- 1
  L[iv] <- 1 / k
  V <- vcov(fit)[fe, fe]                            # align covariance to coef order
  est <- sum(L * cf[, "Estimate"])
  se  <- sqrt(drop(t(L) %*% V %*% L))
  list(beta = unname(est), se = unname(se), z = unname(est / se), k = k)
}

# ------------------------------------------------------------------------------
# Continuous replicate: control-only trend + three competing models
#   m0: Y ~ Intervention + (1|cluster)                  [unadjusted]
#   m1: Y ~ Intervention + factor(quarter) + (1|cluster)  [categorical]
#   m2: Y ~ Intervention * factor(quarter) + (1|cluster)  [interaction]
# ------------------------------------------------------------------------------
trend_step_continuous_inter <- function(d, trend_fn, sigma2_u, design_data,
                                        sigma2_e = 1,
                                        maxfun = ifelse(max(design_data$quarter) >= 9, 3e5, 2e5)) {
  data <- design_data
  beta_true <- d * sqrt(sigma2_u + sigma2_e)
  site_eff <- data %>% distinct(centerID) %>% mutate(u = rnorm(n(), 0, sqrt(sigma2_u)))
  data <- data %>% left_join(site_eff, by = "centerID") %>%
    mutate(tr = trend_fn(quarter, Intervention),
           Y  = beta_true * Intervention + tr + u + rnorm(n(), 0, sqrt(sigma2_e)))
  out <- list(beta_true = beta_true,
              beta0 = NA, se0 = NA, p0 = NA, conv0 = FALSE,
              beta1 = NA, se1 = NA, p1 = NA, conv1 = FALSE,
              beta2 = NA, se2 = NA, p2 = NA, conv2 = FALSE)

  f0 <- tryCatch(lmer(Y ~ Intervention + (1 | centerID), data = data, REML = TRUE,
                      control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = maxfun))),
                 error = function(e) NULL)
  if (!is.null(f0)) { e <- get_trt(f0); out$conv0 <- is_converged(f0)
                      if (out$conv0) { out$beta0 <- e$beta; out$se0 <- e$se; out$p0 <- p_z(e$z) } }

  f1 <- tryCatch(lmer(Y ~ Intervention + factor(quarter) + (1 | centerID), data = data, REML = TRUE,
                      control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = maxfun))),
                 error = function(e) NULL)
  if (!is.null(f1)) { e <- get_trt(f1); out$conv1 <- is_converged(f1)
                      if (out$conv1) { out$beta1 <- e$beta; out$se1 <- e$se; out$p1 <- p_z(e$z) } }

  f2 <- tryCatch(lmer(Y ~ Intervention * factor(quarter) + (1 | centerID), data = data, REML = TRUE,
                      control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = maxfun))),
                 error = function(e) NULL)
  if (!is.null(f2)) { e <- get_trt_avg(f2); out$conv2 <- is_converged(f2)
                      if (out$conv2) { out$beta2 <- e$beta; out$se2 <- e$se; out$p2 <- p_z(e$z) } }
  out
}

# ------------------------------------------------------------------------------
# Binary replicate (Zeger-corrected B0, B1; nAGQ = 1 throughout)
# ------------------------------------------------------------------------------
trend_step_binary_inter <- function(P1, P2, trend_fn, tau2, design_data, nAGQ = 1,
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
  out <- list(beta_true = B1,
              beta0 = NA, se0 = NA, p0 = NA, conv0 = FALSE,
              beta1 = NA, se1 = NA, p1 = NA, conv1 = FALSE,
              beta2 = NA, se2 = NA, p2 = NA, conv2 = FALSE)

  f0 <- tryCatch(glmer(Y ~ Intervention + (1 | centerID), data = data, family = binomial,
                       nAGQ = nAGQ, control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = maxfun))),
                 error = function(e) NULL)
  if (!is.null(f0)) { e <- get_trt(f0); out$conv0 <- is_converged(f0)
                      if (out$conv0) { out$beta0 <- e$beta; out$se0 <- e$se; out$p0 <- p_z(e$z) } }

  f1 <- tryCatch(glmer(Y ~ Intervention + factor(quarter) + (1 | centerID), data = data, family = binomial,
                       nAGQ = nAGQ, control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = maxfun))),
                 error = function(e) NULL)
  if (!is.null(f1)) { e <- get_trt(f1); out$conv1 <- is_converged(f1)
                      if (out$conv1) { out$beta1 <- e$beta; out$se1 <- e$se; out$p1 <- p_z(e$z) } }

  f2 <- tryCatch(glmer(Y ~ Intervention * factor(quarter) + (1 | centerID), data = data, family = binomial,
                       nAGQ = nAGQ, control = glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = maxfun))),
                 error = function(e) NULL)
  if (!is.null(f2)) { e <- get_trt_avg(f2); out$conv2 <- is_converged(f2)
                      if (out$conv2) { out$beta2 <- e$beta; out$se2 <- e$se; out$p2 <- p_z(e$z) } }
  out
}

# ------------------------------------------------------------------------------
# Cell summariser: bias / empse / mse / power for all three models
# ------------------------------------------------------------------------------
summarise_inter_cell <- function(reps) {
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
  e0 <- est("beta0"); e1 <- est("beta1"); e2 <- est("beta2")
  tibble(bias0 = unname(e0["bias"]), empse0 = unname(e0["empse"]),
         mse0 = unname(e0["mse"]), power0 = unname(e0["power"]),
         bias1 = unname(e1["bias"]), empse1 = unname(e1["empse"]),
         mse1 = unname(e1["mse"]), power1 = unname(e1["power"]),
         bias2 = unname(e2["bias"]), empse2 = unname(e2["empse"]),
         mse2 = unname(e2["mse"]), power2 = unname(e2["power"]),
         conv0 = mean(df$conv0) * 100, conv1 = mean(df$conv1) * 100, conv2 = mean(df$conv2) * 100)
}
