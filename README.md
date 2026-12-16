# Causal Analysis of Medicaid Effects in the Oregon Health Insurance Experiment

*From Observational Adjustment to Instrumental Variables*

[Full research report](documents/report/main.pdf)

[![Tests](https://github.com/JoshuaRZC/oregon-health-insurance-causal-analysis/actions/workflows/tests.yml/badge.svg)](https://github.com/JoshuaRZC/oregon-health-insurance-causal-analysis/actions/workflows/tests.yml) [![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**Author:** Joshua Ren<br>
**Affiliation:** University of California, Berkeley<br>
**Course:** STAT 256 Causal Inference

## Overview

This project investigates the causal effects of Medicaid coverage on financial insecurity and healthcare utilization using publicly available data from the Oregon Health Insurance Experiment (OHIE).

The study compares observational and lottery-based evidence, connects local and population identification, and examines what can and cannot explain differences between the estimates.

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

`make` runs data preparation, published benchmark replication, observational estimation, balance diagnostics, sensitivity analysis, the lottery-based IV analysis, principal stratification, partial identification, and research extensions in order.

The household bootstrap is a separate, long-running task. After running `make`, start a new run in an empty checkpoint directory:

```sh
make inference B=999 WORKERS=4 SEED=20261214 BOOTSTRAP_OUT=results/cache/m9-new
```

To resume an interrupted run, use the same directory and seed with `RESUME=true`. You may change the number of workers:

```sh
make inference B=999 WORKERS=6 SEED=20261214 BOOTSTRAP_OUT=results/cache/m9-new RESUME=true
```

To regenerate tables and figures from the completed run without refitting models:

```sh
make inference-summary B=999 SEED=20261214 BOOTSTRAP_OUT=results/cache/m9-new
```

- Checkpoints and computation provenance are stored in the Git-ignored directory specified by `BOOTSTRAP_OUT`, which defaults to `results/cache/m9-bootstrap/`. The summary command verifies them against the original manifest.
- Keep the code, inputs, packages, and thread settings unchanged during a run and when resuming. Use only one process per checkpoint directory.
- Review valid replicate counts and diagnostic statuses before interpreting intervals.

`renv.lock` records the R package versions. Some packages may require additional build tools if a precompiled binary is unavailable.

## Manuscript

The [complete report](documents/report/main.pdf) and LaTeX source are in `documents/report/`. Compile in place with a LaTeX installation containing the packages listed in `preamble.tex`:

```sh
cd documents/report
latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex
```
