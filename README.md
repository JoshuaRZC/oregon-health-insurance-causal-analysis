# Causal Analysis of Medicaid Effects in the Oregon Health Insurance Experiment

*From Observational Adjustment to Instrumental Variables*

[![Tests](https://github.com/JoshuaRZC/oregon-health-insurance-causal-analysis/actions/workflows/tests.yml/badge.svg)](https://github.com/JoshuaRZC/oregon-health-insurance-causal-analysis/actions/workflows/tests.yml) [![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**Author:** Joshua Ren<br>
**Affiliation:** University of California, Berkeley<br>
**Course:** STAT 256 Causal Inference

[Research Report (PDF)](documents/report/main.pdf) | [Presentation (PDF)](documents/presentation/main.pdf)

## Overview

This project investigates the causal effects of Medicaid enrollment on financial hardship and health care utilization using publicly available data from the Oregon Health Insurance Experiment (OHIE).

Building on the first-year study by [Finkelstein et al. (2012)](https://doi.org/10.1093/qje/qjs020), the analysis compares observational and lottery-based estimates, examines possible explanations for their discrepancy, and studies what the lottery can identify about population-level treatment effects.

## Data Source

The analysis uses the [Oregon Health Insurance Experiment public-use data](https://doi.org/10.7910/DVN/SJG1ED) (version 1.2) from Harvard Dataverse. The experiment used a lottery to offer individuals the opportunity to apply for Medicaid.

The first-year analysis uses three Stata files:

- `oregonhie_descriptive_vars.dta`: lottery assignment and registration characteristics.
- `oregonhie_stateprograms_vars.dta`: administrative measures of enrollment and other state programs.
- `oregonhie_survey12m_vars.dta`: twelve-month survey responses and sampling weights.

To obtain the data:

1. Open the [Harvard Dataverse dataset page](https://doi.org/10.7910/DVN/SJG1ED).
2. Review the data-use conditions, complete the required guestbook, and download `oregon_puf.zip` or the archive containing it.
3. Extract the files into `data/raw/`. The data preparation script searches this directory recursively for the three required files.

Raw and processed data are excluded from version control.

## Methodology

- Outcome Regression (OR)
- Inverse Probability Weighting (IPW)
- Covariate Balancing Propensity Score (CBPS)
- Augmented Inverse Probability Weighting (AIPW)
- Covariate Balance and Overlap Diagnostics
- Sensitivity Analysis for Unmeasured Confounding and IV Assumptions
- Instrumental Variables (IV) and Two-Stage Least Squares (2SLS)
- Principal Stratification and Complier Profiling
- Partial Identification and Treatment-Effect Heterogeneity
- Household Bootstrap Inference

## Key Findings

Medical debt is the primary outcome, with an analytical sample of 23,450 respondents.

| Outcome | Observational (AIPW) | Lottery-based (IV) |
| --- | ---: | ---: |
| Medical debt | −7.93 | −17.87 |
| Borrowing or late bill payments | −11.79 | −15.20 |
| Primary care utilization | +18.24 | +20.83 |

Estimates are in percentage points. Under their respective identifying assumptions, AIPW and IV target the average treatment effect (ATE) in the survey-weighted analytical population and the local average treatment effect (LATE) among compliers, respectively.

- The medical-debt estimates differ by 9.95 percentage points (95% paired bootstrap CI: [5.22, 14.33]).
- The estimated marginal IV bounds for the medical-debt ATE remain wide ([−42.48, 27.95] percentage points), despite relatively precise endpoint estimates.
- Standardizing the fitted outcome-regression contrast to the complier covariate distribution makes the contrast only 0.92 percentage points more negative.

See the [report](documents/report/main.pdf) for interpretation and identifying assumptions, and [results/](results/) for tables, figures, and uncertainty estimates.

## Repository Structure

```text
├── .github/workflows/       # Automated tests
├── configs/                 # Analysis settings and variable definitions
├── data/                    # Raw and processed data (local, Git-ignored)
├── documents/
│   ├── presentation/        # Presentation
│   └── report/              # Research report
├── results/
│   ├── figures/             # Generated figures (PDF and PNG)
│   └── tables/              # Analysis tables (CSV)
├── scripts/                 # Analysis scripts and helper functions
├── tests/                   # Tests for analysis code
├── Makefile                 # Workflow and test commands
├── LICENSE                  # Project license
└── renv.lock                # Recorded R package versions
```

## Reproducibility

### Environment Setup and Workflow

The project uses R 4.4.1 and `renv` to manage package versions. After downloading the data, run the following commands from the repository root:

```sh
Rscript -e 'renv::restore()'
make
make test
```

The default workflow runs scripts 01–09 in order, from data preparation through research extensions. The household bootstrap runs separately. A macOS or Linux environment is recommended for parallel execution.

### Statistical Inference

To reproduce the 999-replicate household bootstrap, start a run in a new checkpoint directory:

```sh
make inference B=999 WORKERS=4 SEED=20261214 BOOTSTRAP_OUT=results/cache/m9-new
make inference-summary B=999 SEED=20261214 BOOTSTRAP_OUT=results/cache/m9-new
```

To resume an interrupted run, add `RESUME=true` to the inference command. Keep the seed, code, inputs, packages, and thread settings unchanged. The number of workers may be changed. Use only one process per checkpoint directory. The summary command regenerates the inference tables and figures from saved checkpoints without refitting models.

## License

The analysis code is released under the [MIT License](LICENSE). The original OHIE data are subject to the data provider's terms of use.

## References

- Finkelstein, A., et al. (2012). [The Oregon Health Insurance Experiment: Evidence from the First Year](https://doi.org/10.1093/qje/qjs020). *The Quarterly Journal of Economics*, 127(3), 1057–1106.
- Ding, P. (2024). [A First Course in Causal Inference](https://doi.org/10.1201/9781003484080). Chapman and Hall/CRC.

For the full bibliography and details of the identifying assumptions, estimators, and inference procedures, see the [research report](documents/report/main.pdf).
