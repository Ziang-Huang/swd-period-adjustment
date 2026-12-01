# ==============================================================================
# swd_unequalK.R — unequal cluster size (unequal-K) design generator
#   (2026-11-23)
#
# Purpose (internal pre-submission reviewer comment 2.4(c)): verify whether
# the closed-form inflation-factor conclusion is robust under non-canonical
# designs. The canonical design is I=24, K=140, J in {4,9}; this module keeps
# the canonical skeleton — sequence allocation and exact per-period balance —
# unchanged and only makes the per-period cluster sizes K_c unequal:
#
#   K_c ~ DiscreteUniform(60, 220), independent of sequence allocation
#
# Theoretical expectation: the closed-form inflation factor
# IF = sqrt(2(J-1)/(J-2)) is determined by R^2_x of the cluster-period-level
# design matrix; K_c only rescales the information in each cell. When K_c is
# independent of sequence allocation, information weighting does not change
# the expected structure of R^2_x, so the simulated es80 inflation factor
# should stay close to the closed form (J=4: 1.732; J=9: 1.512), up to
# deviations of the order of the particular design instance and Monte Carlo
# noise.
#
# Design decision: one fixed K_c instance per cell (drawn with a fixed seed
# and archived with the results), consistent with the "one fixed design per
# cell" convention of module C in run_extensions_scan.R; K_c is not redrawn
# per rep (that would average out instance effects and could not answer
# "does the conclusion hold for this instance").
# ==============================================================================

suppressPackageStartupMessages({ library(dplyr); library(tidyr) })

#' Same canonical skeleton as create_swd_design(), expanded to unequal per-cluster K.
#' @param numsites, quarters, start  as in create_swd_design()
#' @param K_range  integer range, K_c ~ DiscreteUniform(K_range[1], K_range[2])
#' @param seed     fixed seed (one per cell), so the design is unchanged across resume/rerun
#' @return individual-level design frame with attribute attr(., "K_per_cluster") (tibble: centerID, K)
create_swd_design_unequalK <- function(numsites = 24, quarters, K_range = c(60, 220),
                                       start = 2, seed = NULL) {
  J_minus_1 <- quarters - start + 1
  if (numsites %% J_minus_1 != 0)
    stop("[DESIGN] Not a canonical SWD: numsites=", numsites,
         " is not divisible by J-1=", J_minus_1, ".")
  R <- numsites / J_minus_1

  design <- expand.grid(centerID = 1:numsites, quarter = 1:quarters) %>%
    arrange(centerID, quarter)
  design$Intervention <- 0L
  for (s in seq_len(J_minus_1)) {
    batch_ids <- ((s - 1) * R + 1):(s * R)
    design$Intervention[design$centerID %in% batch_ids &
                          design$quarter >= (start + s - 1)] <- 1L
  }

  # ---- same mandatory checks as the canonical version (skeleton unchanged, all should pass) ----
  final_status <- design$Intervention[design$quarter == quarters]
  if (!all(final_status == 1L))
    stop("[DESIGN] Some clusters never receive the intervention - aborting.")
  if (any(design$Intervention[design$quarter == 1] == 1L))
    stop("[DESIGN] Intervention present in period 1 - check 'start'.")
  entry_n <- design[design$Intervention == 1, ] %>%
    group_by(centerID) %>% summarise(e = min(quarter), .groups = "drop") %>%
    count(e) %>% pull(n)
  if (length(unique(entry_n)) != 1L)
    stop("[DESIGN] Unbalanced batches: ", paste(entry_n, collapse = ", "))

  # ---- draw K_c per cluster (independent of sequence allocation), then expand to individual level ----
  if (!is.null(seed)) set.seed(seed)
  Kc <- tibble(centerID = 1:numsites,
               K = sample(seq.int(K_range[1], K_range[2]), numsites, replace = TRUE))
  out <- design %>% left_join(Kc, by = "centerID") %>%
    tidyr::uncount(K) %>% mutate(obs_id = row_number())
  attr(out, "K_per_cluster") <- Kc
  out
}

#' interpolate es80 from a power curve (percent scale); plateau folding as in run_revisions_scan.R
es80_from_curve <- function(d, col) {
  if (max(d[[col]]) < 80) return(NA_real_)
  ok <- !duplicated(d[[col]])
  approx(d[[col]][ok], d$es[ok], xout = 80, rule = 1)$y
}

#' closed-form inflation factor IF = sqrt(2(J-1)/(J-2))
if_closed_form <- function(J) sqrt(2 * (J - 1) / (J - 2))
