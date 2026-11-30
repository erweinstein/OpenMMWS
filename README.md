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
- **The Rust core** (`core/`, crate `openmmws-core`, no dependencies) carries out MMWS's steps:
  - the propensity model (maximum likelihood, or MMWS 2.4's clipped IRLS)
  - common support
  - strata of ceiling(n/k) cases, or strata at given cut points
  - balance within strata and the F test
  - ATE and ATT weights
  - balance after weighting (continuous and discrete covariates)
  - the weighted outcome model with model-based and robust SEs
  - the sensitivity analysis
  - the descriptive tables (descriptives, treated-control differences before weighting, tolerance,
    full-sample and common-support descriptives) and backward removal of covariates from the
    outcome model

  It has a `compat` switch for MMWS 2.4's conventions. Its tests compare it with `mmwsteps` on
  the nsw_cps data in three set-ups (default methods and MMWS-compatible ones); everything agrees
  to 1e-6 relative or better. The one exception is the propensity model's SEs, which differ by
  about 1e-5 because `mmwsteps` takes the IRLS weights from the step before the last.
  `cargo run --release --bin openmmws -- DATA.csv --outcome Y --treatment Z --covariates X1,X2,...`
  runs an analysis from the command line (`--describe` adds the descriptive tables).
- **Still to come:** the step-by-step interface.

## Plan

1. A Rust crate for the computations (done: `core/`), checked against `mmwsteps`. Still to port:
   multiple imputation.
2. A desktop and web interface that walks through MMWS's steps in order.
3. Extensions MMWS 2.4 doesn't have: multivalued treatments, ATT and ATC weights, and multiple
   imputation of missing covariates.

## Reference

Hong, G. (2010). Marginal mean weighting through stratification: Adjustment for selection bias
in multilevel data. *Journal of Educational and Behavioral Statistics, 35*(5), 499–531.
https://doi.org/10.3102/1076998609359785
