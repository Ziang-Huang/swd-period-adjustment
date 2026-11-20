# The price of unnecessary period adjustment in stepped-wedge cluster randomised trials

**Authors:** Ziang Huang and Justine Shults  
**Affiliation:** Department of Biostatistics, Epidemiology and Informatics, University of Pennsylvania

Research code, simulated results, design-based theory, supplementary tables, and figures accompanying the manuscript *The price of unnecessary period adjustment in stepped-wedge cluster randomised trials: a period-count dose-response, a design-based explanation, and a break-even rule for when to adjust*.

## Study overview

This simulation study examines the variance and power costs of unnecessary categorical period adjustment in canonical balanced stepped-wedge cluster randomised trials. It evaluates binary and continuous outcomes, four period counts (J = 4, 5, 7, 9), three intracluster correlations (ICC = 0.05, 0.10, 0.20), and temporal-trend, design, and inference sensitivity analyses. Appendix A presents the design-based argument; the remaining appendices document extensions and supplementary results.

**Data type:** Simulated data and summary results; no patient-level clinical dataset is included.

## Repository contents

| Path | Description |
| --- | --- |
| `supplement/Supporting_Information.pdf` | Reader-friendly supporting information, including Appendices A–F and supplementary tables. |
| `supplement/Supporting_Information.docx` | Editable source document for supporting information. |
| `supplementary_figures/pdf/` | Supplementary Figures S1–S12 as individual PDF files. |
| `supplementary_figures/tiff/` | Supplementary Figures S1–S12 as high-resolution TIFF files. |
| `swd_core.R`, `run_swd_scan.R` | Simulation functions and driver for the 24 main design cells. |
| `swd_extensions.R`, `run_extensions_scan.R` | Extensions B1 (linear trend), B2 (scenario library), C (design sensitivity), and D (inference sensitivity). |
| `swd_interaction.R`, `run_interaction_scan.R` | Extension B3: treatment-by-period interaction model. |
| `swd_figures_800dpi_tiff.R`, `make_figures_56_800dpi_tiff.R` | Scripts that generate the manuscript's figures from result files. |
| `results_v2/` | Saved main-cell result summaries and checkpoints. |
| `results_ext/B1/`–`results_ext/D/` | Saved extension summaries and checkpoints, including the B3 folder. |
| `results_ext/interpolation_sensitivity.xlsx` | Interpolation-sensitivity analysis (Appendix F). |
| `figures_v2/` | Main-manuscript figures and the inflation-factor summary. |

## Reproducing the analysis

The manuscript specifies **R 4.4.3** and **lme4 1.1-35**. Code also uses packages including `future`, `furrr`, `progressr`, `dplyr`, `tidyr`, `ggplot2`, and `gridExtra`, with `lmerTest` and `pbkrtest` for selected sensitivity analyses. Package installation and numerical results may depend on platform and versions; no complete environment lockfile is supplied.

Run these scripts **from the repository root**, where `swd_core.R`, `results_v2/`, and `results_ext/` reside:

```r
source("run_swd_scan.R")          # Main 24-cell simulations
source("run_extensions_scan.R")   # B1, B2, C, D; requires results_v2/
source("run_interaction_scan.R")  # B3; requires results_v2/
source("swd_figures_800dpi_tiff.R")
source("make_figures_56_800dpi_tiff.R")
```

The driver scripts automatically execute when sourced. Running all simulations from scratch is computationally intensive; supplied CSV and RDS files can be used to inspect saved outcomes without rerunning them. Before starting a new full run, adjust `N_WORKERS` and available resources as needed. Master seeds are specified in the scripts; the workflow uses L'Ecuyer-CMRG random streams. Individual script comments describe resumption using saved checkpoints.

## Availability and attribution

This repository accompanies a co-authored research manuscript. Before changing the repository from private to public, confirm the release of manuscript-related code and supplementary files with the corresponding author. No license is granted by the presence of these files in this repository.

**Corresponding author:** Justine Shults, University of Pennsylvania (see manuscript for contact information).
