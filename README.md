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
  - ATE, ATT and ATC weights
  - balance after weighting (continuous and discrete covariates)
  - the weighted outcome model with model-based and robust SEs
  - the sensitivity analysis
  - the descriptive tables (descriptives, treated-control differences before weighting, tolerance,
    full-sample and common-support descriptives) and backward removal of covariates from the
    outcome model
  - the balance-checking tables with their summary counts (MMWS's second status light)
  - reading Stata (.dta, Stata 8 and later) and SPSS (.sav) files, and writing .sav and .csv files
  - treatments with three or more categories (Hong, 2012): a multinomial propensity model, strata
    and weights for each category, balance within strata and after weighting, and each category's
    effect against the first, with covariance adjustment and multiple imputation
    (`core/src/multi.rs`, as `mmwsteps::mmws_multi` and `mmws_multi_impute` do it)
  - multiple imputation of missing values (a multivariate normal model fitted by EM; each
    imputation draws the mean and covariance matrix from their approximate posterior, then the
    missing values), with the steps run on each completed data set and the results pooled by
    Rubin's rules, as `mmwsteps::mmws_impute` does

  It has a `compat` switch for MMWS 2.4's conventions. Its tests compare it with `mmwsteps` on
  the nsw_cps data in three set-ups (default methods and MMWS-compatible ones); everything agrees
  to 1e-6 relative or better. The one exception is the propensity model's SEs, which differ by
  about 1e-5 because `mmwsteps` takes the IRLS weights from the step before the last.
  `cargo run --release --bin openmmws -- DATA.csv --outcome Y --treatment Z --covariates X1,X2,...`
  runs an analysis from the command line (`--describe` adds the descriptive tables;
  `--att` or `--atc` chooses the estimand; a treatment with three or more categories gets the
  multivalued analysis (with `--support full|overlap`, `--strata` and `--adjust X1,X2`); `--impute 20 --seed 1` imputes the missing values 20 times and pools the results). The
  imputation test checks the EM estimates against `mmwsteps` (1e-8) and the pooled effect from
  200 imputations against R's within Monte Carlo error.
- **The app** (`app/`, Nov 30): MMWS's steps in a window like the HLMSteps app's (data and
  variables, propensity score, common support, strata, weights and balance, treatment effect,
  sensitivity analysis), with MMWS's tables, graphs and status lights, Stata/SPSS/CSV files, and
  results saved as one HTML file. It runs in the browser (WebAssembly; nothing leaves the
  computer): on a web server, or on Windows with `OpenMMWS.exe`. Its numbers match `mmwsteps`,
  and with MMWS 2.4 compatibility on, MMWS 2.4's own output. See `app/README.md` (build, checks,
  and serving it from the Lightsail server).

## Plan

1. A Rust crate for the computations (done: `core/`), checked against `mmwsteps`.
2. A desktop and web interface that walks through MMWS's steps in order (done: `app/`).
3. Extensions MMWS 2.4 doesn't have (done, in `mmwsteps`, the core, the command line and the
   app): ATT and ATC weights, treatments with three or more categories, and multiple imputation
   of missing values.

## References

Hong, G. (2010). Marginal mean weighting through stratification: Adjustment for selection bias
in multilevel data. *Journal of Educational and Behavioral Statistics, 35*(5), 499–531.
https://doi.org/10.3102/1076998609359785

Hong, G. (2012). Marginal mean weighting through stratification: A generalized method for
evaluating multivalued and multiple treatments with nonexperimental data. *Psychological
Methods, 17*(1), 44–60. https://doi.org/10.1037/a0024918
