# OpenMMWS

An open-source program for marginal mean weighting through stratification (MMWS; Hong, 2010),
to become an updated version of the MMWS 2.4 program (`mmws24.exe`), built with Rust and other
open-source tools.

## Where things stand

- **The method in R:** the R package `mmwsteps` (in `mmwsteps/`, also kept in
  [HLMSteps-r-package](https://github.com/erweinstein/HLMSteps-r-package)) reproduces MMWS 2.4's
  steps and output (strata, weights, balance checks and status lights, common support,
  descriptive tables, backward removal, the weighted outcome model, the sensitivity analysis),
  checked against MMWS's own numbers. It uses the correct methods by default; `compat = TRUE`
  reproduces MMWS where MMWS 2.4 differs.
- **How MMWS 2.4 computes what it prints:** `docs/MMWS-program-internals.md`, worked out by
  decompiling `mmws24.exe` and reproducing its output, with the places where MMWS 2.4 is wrong.
- **This repository** will also hold the new program: a Rust core, with the R package as its
  reference, and a step-by-step interface like MMWS's.

## Plan

1. A Rust crate for the computations (propensity model, strata, MMW weights, balance
   statistics, weighted outcome models, sensitivity analysis), checked against `mmwsteps`.
2. A desktop and web interface that walks through MMWS's steps in order.
3. Extensions MMWS 2.4 doesn't have: multivalued treatments, ATT and ATC weights, and multiple
   imputation of missing covariates.

## Reference

Hong, G. (2010). Marginal mean weighting through stratification: Adjustment for selection bias
in multilevel data. *Journal of Educational and Behavioral Statistics, 35*(5), 499–531.
https://doi.org/10.3102/1076998609359785
