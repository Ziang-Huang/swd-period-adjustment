# ==============================================================================
# fe_step_fixed.R — fix for the binary FE branch (2026-11-23)
#
# Diagnosis: lines 134-135 of the binary branch of fe_step() in swd_revisions.R
#   generated Y as a continuous latent variable (linear predictor + N(0,1)
#   noise) and then called lm() — i.e., LSDV-OLS on the latent scale rather
#   than the intended LPM (linear probability model for the Bernoulli 0/1
#   outcome). This explains two anomalies in the result files:
#   (1) the binary FE estimate approximated the average contrast on the logit
#       scale (B1 - gamma * mean(t-1)), which does not match the probability-
#       scale target (pd_target_binary, independently verified as correct by
#       numerical integration);
#   (2) binary and continuous empseF were bit-identical — both were same-
#       design OLS fits of a sigma^2 = 1 continuous outcome, whose SE is
#       determined by the design matrix.
#
# Fix: one line — the binary branch now draws Y from a Bernoulli distribution.
#
# Usage:
#   1. Overwrite the fe_step in swd_revisions.R with the one in this file
#      (all other code unchanged);
#   2. Delete the 4 binary checkpoints under results_rev/FE/:
#        ckpt_binary_4p_m0.10.rds, ckpt_binary_4p_m0.20.rds,
#        ckpt_binary_9p_m0.10.rds, ckpt_binary_9p_m0.20.rds
#      (and the corresponding fe_binary_*.csv, which the rerun overwrites);
#   3. Re-source run_FE() in run_revisions_scan.R (existing B3R/BR checkpoints
#      are skipped automatically, and the continuous FE checkpoints are still
#      present so they are skipped too — only the 4 binary cells rerun,
#      about 1-2 hours).
#
# Acceptance criteria (the rerun results should satisfy):
#   - estimates approximately equal the target (probability scale), i.e.
#     biasF approximately 0 (|biasF| < 0.005):
#       J=4,m=0.1: target +0.0023 ; J=4,m=0.2: target -0.0123
#       J=9,m=0.1: target -0.0281 ; J=9,m=0.2: target -0.0824
#   - empseF drops to about 0.006-0.010 (sqrt(p(1-p)) approx 0.3 x the
#     latent-scale 0.021-0.032);
#   - empseF no longer identical to continuous;
#   - interpretation: LPM + cluster FE unbiasedly estimates the average cell
#     contrast on the probability scale (the binary analogue of unbiased cell
#     means), paralleling the continuous -gamma * mean(t-1) conclusion, each
#     on its own scale.
# ==============================================================================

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
      Y  = rbinom(n(), 1, plogis(B0 + B1 * Intervention + tr + u))   # <<< the fix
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
