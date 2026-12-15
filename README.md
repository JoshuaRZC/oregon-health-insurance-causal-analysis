# Causal Analysis of Medicaid's Effects in the Oregon Health Insurance Experiment

[![Tests](https://github.com/JoshuaRZC/oregon-health-insurance-causal-analysis/actions/workflows/tests.yml/badge.svg)](https://github.com/JoshuaRZC/oregon-health-insurance-causal-analysis/actions/workflows/tests.yml) [![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**Author:** Joshua Ren<br>
**Affiliation:** University of California, Berkeley<br>
**Course:** STAT 256 Causal Inference

## Overview

This project investigates the causal effects of Medicaid coverage on financial insecurity and healthcare utilization using publicly available data from the Oregon Health Insurance Experiment (OHIE).

The study integrates multiple causal inference frameworks to examine how different identification assumptions and estimation strategies influence empirical conclusions, with particular attention to unmeasured confounding, treatment noncompliance, and partial identification.

## Research Objectives

- Evaluate conventional observational estimators and covariate balancing methods.
- Assess the sensitivity of observational estimates to unmeasured confounding and limited overlap.
- Exploit randomized lottery assignment as an instrumental variable to identify local average treatment effects.
- Investigate compliance types and the testable implications of instrumental variable assumptions.
- Examine population-level treatment effects through partial identification and sensitivity analysis.

## Data Source

The analysis uses the [Oregon Health Insurance Experiment public-use data](https://doi.org/10.7910/DVN/SJG1ED) from Harvard Dataverse. The experiment used a lottery to offer eligible adults the opportunity to apply for Medicaid. The public-use files include lottery and demographic information, state program participation, survey responses, codebooks, and replication code for published studies.

This project uses **version 1.2**, released on April 2, 2020. The first-year analysis uses three Stata files:

- `oregonhie_descriptive_vars.dta`: lottery assignment and characteristics reported at sign-up.
- `oregonhie_stateprograms_vars.dta`: administrative measures of Medicaid enrollment and other state programs.
- `oregonhie_survey12m_vars.dta`: twelve-month survey responses, sampling information, and weights.

To obtain the data:

1. Open the [Harvard Dataverse dataset page](https://doi.org/10.7910/DVN/SJG1ED).
2. Review the data-use conditions, complete the required guestbook, and download `oregon_puf.zip` or the archive containing it.
3. Extract `oregon_puf.zip` and place the extracted files in `data/raw/`. The extracted `OHIE_Public_Use_Files/` directory contains `OHIE_Data/`, `OHIE_Documentation/`, and `OHIE_QJE_Replication_Code/`.

## Methodology

- Outcome Regression (OR)
- Inverse Probability Weighting (IPW)
- Covariate Balancing Propensity Score (CBPS)
- Augmented Inverse Probability Weighting (AIPW)
- Sensitivity Analysis
- Instrumental Variables (IV) and Two-Stage Least Squares (2SLS)
- Principal Stratification
- Partial Identification

## Repository Structure

The repository separates data, analysis scripts, results, and project documents.

```text
oregon-health-insurance-causal-analysis/
├── .github/workflows/       # Automated tests
├── configs/                 # Analysis settings and variable definitions
├── data/
│   ├── raw/                 # Original data files, ignored by Git
│   └── processed/           # Processed data, ignored by Git
├── documents/
│   ├── presentation/        # Presentation materials
│   └── report/              # Report materials
├── references/              # Local reference materials, ignored by Git
├── renv/                    # R environment configuration
├── results/
│   ├── figures/             # Generated figures
│   └── tables/              # Generated summary and analysis tables
├── scripts/                 # Data preparation and analysis scripts
├── tests/                   # Tests for analysis code
├── .Rprofile                # Activates the project R environment
├── .gitignore               # Files excluded from version control
├── LICENSE                  # Project license
├── Makefile                 # Workflow and test commands
├── README.md                # Project overview and reproduction guide
└── renv.lock                # Recorded R package versions
```

## Reproducibility

The project uses R 4.4.1 and `renv` to manage package versions. From the repository root, restore the environment with:

```sh
Rscript -e 'renv::restore()'
```

Run the workflow and tests from the repository root:

```sh
make
make test
```

`make` runs data preparation, published benchmark replication, observational estimation, balance diagnostics, sensitivity analysis, the lottery-based IV analysis, principal stratification, partial identification, and research extensions in order. The development-only `make pilot` and `make sensitivity-pilot` targets run the existing small bootstrap checks.

The household bootstrap is a separate, long-running task. After `make` has produced the prerequisite data and point estimates, run:

```sh
make inference B=999 WORKERS=4 SEED=20261214
```

The default checkpoint directory is `results/cache/m9-bootstrap/` and is ignored by Git. Monitor `results/cache/m9-bootstrap/progress.log` while it runs; successful completion requires the requested number of checkpoint files and the completion message. After an interruption, use `make inference B=999 WORKERS=6 SEED=20261214 RESUME=true`; increasing `B` continues the existing deterministic replicate streams. Workers may be changed on resume; increasing `B` is also supported. Do not change the manifest-tracked scripts, inputs, analysis tables, package versions, or thread settings while a run is active or before resuming. The Makefile limits BLAS, OpenMP, and vecLib threads to one per worker. Run only one inference or summary process against a checkpoint directory at a time; there is no automatic concurrency lock. Once computation is complete, `make inference-summary B=999 SEED=20261214` writes tables and figures inside the checkpoint directory without refitting models. Summaries retain raw diagnostics but withhold formal intervals and tests for incomplete or ineligible results. At least 100 valid draws is a minimum eligibility rule, not a guarantee of Monte Carlo precision. Review failure rates and valid replicate counts before interpreting intervals. A computable replicate may still carry an empirical IV-compatibility or out-of-range diagnostic; inspect the status table as well as the counts.

`renv.lock` records the R package versions. Some packages may require additional build tools if a precompiled binary is unavailable.
