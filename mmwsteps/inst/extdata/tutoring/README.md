# Made-up tutoring data and MMWS 2.4's output for it

`tutoring_practice.csv`: 500 simulated students (made up on Nov 23, 2026, seed 2026; no real data).
Treatment `tutor` depends on `pretest` and `urban`; covariates `pretest`, `female`, `urban`, `age`;
outcome `posttest`.

MMWS 2.4 was run on it on Windows 11 (Nov 24, 2026) with id = ID, posttest = outcome,
tutor = treatment and the four covariates as precov (MMWS's own propensity fit):

- `mmws_strata_2strata.html`: Display Stratum and F statistics, 2 strata.
- `mmws_balance_2strata.html`, `mmws_balance_5strata.html`: Balance Checking Tables, 2 and 5 strata.

`tests/testthat/test-tutoring-mmws.R` checks `balance(compat = TRUE)`, the weights and
`balance_check(compat = TRUE)` against every number in these files.
