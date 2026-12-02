# Code and results: When should stepped-wedge trials adjust for period effects?

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24742900.svg)](https://doi.org/10.5281/zenodo.24742900)

Analysis code, simulation results and figures accompanying the manuscript:

> Huang Z, Shults J. *When should stepped-wedge trials adjust for period
> effects? A design-based inflation factor and break-even rule.* Manuscript
> in preparation.

Corresponding author: Justine Shults, PhD
(jshults@mail.med.upenn.edu), Department of Biostatistics, Epidemiology and
Informatics, University of Pennsylvania, Philadelphia, PA, USA.

---

## 1. Overview

This repository contains the R analysis code, archived simulation
outputs, and figures associated with the manuscript.

The included scripts and archived outputs support inspection
and reproduction of selected analyses, tables, and figures.
A complete end-to-end rerun of all Monte Carlo simulations
and reported interval estimates has not yet been independently
verified for this release.

- a 24-cell main simulation (canonical balanced stepped-wedge designs;
  J ∈ {4, 5, 7, 9} periods; ICC ∈ {0.05, 0.10, 0.20}; binary and continuous
  outcomes on Cohen's h/d scales; 1,000 replications per point);
- the es80 inflation factor for unnecessary categorical period adjustment and
  its design-only closed form 1/√(1 − R²), R² = J / {2(J − 1)};
- the break-even linear trend at which adjustment starts to reduce mean
  squared error (extension B1), together with Wald 95% interval coverage on
  the same grid (extension B1C);
- shape, baseline-risk, design-size, inference-rule, fixed-period, interaction
  and unequal-cluster-size extensions (B2, BR, C, D, FE, B3/B3R, UKEQ);
- a derivative-based convergence diagnostic (GRAD).

## 2. Repository layout

```
R/          analysis code (core libraries, scan drivers, figure scripts)
results/    simulation summaries (CSV) and raw checkpoints (.rds)
figures/    publication figures (TIFF, 800 dpi; revision PNGs, 2100×1800)
```

See `results/README.md` for the full result-file map, and the table below
for the correspondence between files and manuscript tables/figures.

## 3. Reproducing the results

### 3.1 Software

| Component | Version used | Notes |
|---|---|---|
| R | 4.4.3 (main study and all extensions except B1C) | |
| R | 4.5.2 (extension B1C coverage scan only) | |
| lme4 | 1.1-35 (main), 1.1-38 (B1C) | |
| other packages | dplyr, tidyr, future, furrr, progressr, ggplot2, gridExtra, RhpcBLASctl | |

### 3.2 Random seeds

Each simulation driver uses fixed random seeds, as documented
in the table below.

The listed seeds describe the intended simulation setup.
Exact reproduction of all reported numerical results,
including bootstrap confidence-interval endpoints, has not
yet been independently verified across every analysis module.

| Driver | Master seed |
|---|---|
| `run_swd_scan.R` (main 24-cell grid) | 339487731 |
| `run_extensions_scan.R` (extensions B1, B2, C, D) | 20261012 |
| `run_revisions_scan.R` / `rerun_fe_binary.R` (B3R, FE, BR) | 20261122 |
| `run_interaction_scan.R` (extension B3) | 20261024 |
| `run_gradient_diag.R` / `run_gradient_diag_v2.R` (GRAD) | 20261123 |
| `run_unequalK_scan.R` (UKEQ) | 20261124 |
| `run_coverage_scan.R` (extension B1C) | 88712309 |
| bootstrap inflation CIs in `swd_figures.R` | 20260920 |

### 3.3 Running

Run drivers from the `R/` directory (inter-script `source()` calls use
relative paths). Each driver writes its own output directory relative to the
working directory (`results_v2/` for the main grid, `results_ext/` for
extensions B1/B2/C/D, `results_rev/` for the revision-round modules and
GRAD/UKEQ) and resumes automatically from per-cell checkpoints if restarted;
the curated `results/` tree in this repository was assembled from those
outputs. Run `run_swd_scan.R` first — all other drivers look up the es80 of
the correctly specified model from `results_v2/` — the remaining drivers can
then be run in any order. The full main grid takes roughly 740 CPU-hours (about 
3 days of wall time with the default N_WORKERS = 10; benchmarked single-core on 
an Intel Core i9-13900H (Windows), R 4.5.2 + lme4 1.1-38, binary GLMM fits 
dominate at ~97% of the total); the B1C coverage scan was measured at 8.1 
wall-hours on 18 workers (~146 CPU-hours) from coverage_run.log. Parallelism is 
controlled by the N_WORKERS constant at the top of each driver.

> **Note on file headers.** Comments such as "internal pre-submission
> reviewer comment 2.4(c) / 2.5(c)" in script headers refer to the authors'
> internal pre-submission review of the manuscript, not to the journal's
> peer-review process.

## 4. File map

| Manuscript item | Generating script(s) | Result file(s) |
|---|---|---|
| Table 1 (es80, inflation factors) | `run_swd_scan.R` → `swd_figures.R` | `results/main_24cells/power_*_icc*.csv` |
| Table 2 (inflation across ICC) | same | same |
| Table 3 (break-even, coverage at γ*) | `run_coverage_scan.R` | `results/ext_B1C_coverage/coverage_all.csv` |
| Figure 1 (power curves) | `make_figure2_revision.R` | `results/main_24cells/power_binary_4p_icc0.1.csv` |
| Figure 2 (dose-response + closed form) | `make_figure2_revision.R` | `figures/tiff/inflation_summary.csv` |
| Figure 3 (MSE break-even) | `make_figures_56*.R` | `results/ext_B1_trend/trend_*_m*.csv` |
| Suppl. Tables B1.1–B1.4 | `run_coverage_scan.R` | `results/ext_B1_trend/` and `results/ext_B1C_coverage/` |
| Suppl. Table S7 | `run_coverage_scan.R` | `results/ext_B1C_coverage/coverage_all.csv` |
| Suppl. Tables S1, S2 (type I error, convergence) | `run_swd_scan.R`, `run_gradient_diag_v2.R` | `results/main_24cells/`, `results/ext_GRAD_gradient/` |
| Suppl. Tables S3–S6 | shape / baseline / inference / unequal-K drivers | `results/ext_B2_shapes/`, `ext_BR_baseline/`, `ext_D_inference/`, `ext_UKEQ_unequal_k/` |

## 5. License and reuse

- Code is released under the [MIT License](LICENSE).
- Result files (CSV/RDS/XLSX) and figures are released under
  [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/); please cite the
  manuscript when reusing them.

## 6. Citation

If you use this code or these results, please cite:

> Huang Z, Shults J. When should stepped-wedge trials adjust for period
> effects? A design-based inflation factor and break-even rule. *Clinical
> Trials* (under review), 2026. Code and results:
> https://doi.org/10.5281/zenodo.24742900
