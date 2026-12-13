# From Observational Adjustment to Instrumental Variables: Causal Analysis of Medicaid's Effects in the Oregon Health Insurance Experiment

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

The analysis uses publicly available data from the [Oregon Health Insurance Experiment](https://www.nber.org/research/data/oregon-health-insurance-experiment-data), with a primary focus on first-year survey outcomes.

## Methodology

- Outcome Regression (OR)
- Inverse Probability Weighting (IPW)
- Covariate Balancing Propensity Score (CBPS)
- Augmented Inverse Probability Weighting (AIPW)
- Sensitivity Analysis
- Instrumental Variables (IV) and Two-Stage Least Squares (2SLS)
- Principal Stratification
- Partial Identification

## Reproducibility

The project is implemented in R, with modular analysis scripts, documented configurations, and reproducible statistical workflows. Data acquisition and execution instructions will be provided as the analysis progresses.

## Project Status

Work in progress.