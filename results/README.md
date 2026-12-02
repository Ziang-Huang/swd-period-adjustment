[README.md](https://github.com/user-attachments/files/35729187/README.md)
# results/ — file map

All files are simulation outputs; CSVs are per-cell summaries, `.rds` files are
raw per-replication checkpoints (used for interruption-safe resume) or the
per-replication records of the gradient diagnostic. Drivers live in `../R/`;
master seeds are listed in the root `README.md` (§3.2).

| Subdirectory | Contents | Rows per file | Generating driver |
|---|---|---|---|
| `main_24cells/` | `power_<outcome>_<J>p_icc<level>.csv` — power curves of the 24 main cells (es, power_correct, power_overfit) | 34 es grid points | `run_swd_scan.R` |
| `ext_B1_trend/` | `trend_<outcome>_<J>p_m<mag>.csv` — linear-trend break-even scan: bias, empSE, MSE and power of both models per magnitude (γ = 0.00–0.30) | 1 summary row | `run_extensions_scan.R` (module B1) |
| `ext_B1C_coverage/` | `cov_<outcome>_<J>p_m<mag>.csv/.rds` — extension B1C: same metrics plus Wald 95% coverage, 2,000 reps per cell; `coverage_all.csv/.rds` — merged 28-cell table (24 grid + 4 break-even cells); `coverage_run.log` — run log | 1 summary row; merged table 28 rows | `run_coverage_scan.R` |
| `ext_B2_shapes/` | `trend_*_{step,step_early,seasonal,quadratic,control_only}_m<mag>.csv` — non-linear and arm-specific trend scenarios | 1 summary row | `run_extensions_scan.R` (module B2) |
| `ext_B3R_interaction/` | `b3r_*.csv` — control-only scenario reanalysed with interaction and cluster-FE models, common estimand (mean effect over periods 2..J−1) | 1 summary row | `run_revisions_scan.R` (run_B3R), `run_interaction_scan.R`, `fe_step_fixed.R` + `rerun_fe_binary.R` |
| `ext_BR_baseline/` | `br_binary_<J>p_P10{05,20}_m<mag>.csv` — baseline-risk sensitivity (P1 = 0.05, 0.20) for binary outcomes | 1 summary row | `run_revisions_scan.R` (run_BR) |
| `ext_C_design_size/` | `power_*_I<I>_K<K>.csv` — design-size cells (I ∈ {12,16,24,48}, K ∈ {20,50,140}) | es grid | `run_extensions_scan.R` (module C) |
| `ext_D_inference/` | `infer_*.csv` — inference-rule variants (REML/ML, Wald z/t, Kenward-Roger, nAGQ) at es = 0 and es80 | 1 summary row | `run_extensions_scan.R` (module D) |
| `ext_FE_fixed_period/` | `fe_*.csv` — cluster fixed-effects + treatment-by-period model under control-only trend | 1 summary row | `run_revisions_scan.R` (run_FE), `rerun_fe_binary.R` |
| `ext_GRAD_gradient/` | `grad_*.csv/.rds` — per-replication convergence-gradient diagnostics (24 main cells × es ∈ {0, es80}); `grad_tableS_merged.csv` — merged summary (Supplement Table S2) | 1 summary row per csv | `run_gradient_diag_v2.R` |
| `ext_UKEQ_unequal_k/` | `design_*.csv` — the fixed K_c instance per cell (centerID, K); `ukeq_summary.csv` — es80, inflation factors vs closed form, type I with CP bounds | 24 rows (design), 4 rows (summary) | `run_unequalK_scan.R` |
| `checkpoints/` | `ckpt_*.rds` — raw per-replication checkpoints for all scans (120 files); enable exact resume and re-summarisation | — | all drivers |
| (root) | `interpolation_sensitivity.xlsx` — spline vs linear re-interpolation of es80 (Supplement F) | — | `swd_figures.R` |

## Naming conventions

- `<outcome>` ∈ {binary, continuous}; `<J>p` = number of periods (4, 5, 7, 9);
  `icc<level>` ∈ {icc0.05, icc0.1, icc0.2}; `m<mag>` = trend magnitude per period
  (logit scale for binary, residual-SD scale for continuous).
- `power_correct` / `power_overfit` = power (%) of the unadjusted and the
  categorically adjusted model; in coverage files `cov0`/`cov1` are the
  corresponding Wald 95% interval coverages (%).

## Notes

- Four legacy files `power_{binary,continuous}_{4,9}p.csv` (21-point early grid)
  were superseded by the 34-point v2 grid (`*_icc0.1.csv`, same cells) and are
  **not** part of this repository; all reported numbers derive from the
  34-point grid.
- Extension B1C was run under R 4.5.2 + lme4 1.1-38; everything else under
  R 4.4.3 + lme4 1.1-35 (see root README §3.1).
