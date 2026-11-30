# Made-up data for MMWS's variable selection, common support and bivariate tables

All three data sets were simulated on Nov 23–24, 2026 (no real data) and run through MMWS 2.4 under Wine.

- `bw.csv` (n = 1,000; seed 111): treatment `z` depends strongly on `b` (z-statistic about 9.9) and weakly on
  `cc` (about 1.65); `a`, `e`, `f` are noise; outcome `y` depends on `a` and `z`.
- `bw2.csv` (n = 1,000): `z` depends on `b` (about 9.4) and `g` (about 6.1), weakly on `cc` (about 1.6);
  `a`, `e`, `f` are noise.
- `bv.csv` (20 treated, 200 controls): `x1` has very different SDs in the two groups, which separates
  the possible d.f. for the bivariate t-tests.

## MMWS's backward removal ("Other covariates", Type of backward removal)

What MMWS 2.4 did (`bw_logistic.html`, `bw2_linear_all.html` are its "Show Results" tables):

| Data | Other covariates | Removal | MMWS removed | Kept |
|---|---|---|---|---|
| bw | a, b, cc, e, f | logistic | b, cc, e, f | a |
| bw | b, e | logistic | b, e | |
| bw | b | logistic | b | |
| bw2 | each one alone | logistic | b, cc, e, f, g (each removed when alone) | a (kept when alone) |
| bw2 | b; cc; e | linear | each removed | |
| bw2 | all six | linear | b, cc, e, f, g | a |
| bw2 | b (after a full fit in a fresh session) | logistic | b | |

**Explained Nov 25** (MMWS stopped in a debugger at its decision): the removal is backward
elimination on an ordinary least-squares regression of the *outcome* `y` on the treatment and the
covariates; the candidate with the largest p-value (normal approximation of |t|) goes while that p is
at least 0.05. `b` and `g` predict the treatment, not `y`, so they go; `a` predicts `y`, so it stays;
the term never removed is the treatment. "logistic regression" made no difference.
`backward_removal(compat = TRUE)` reproduces the steps (tests/testthat/test-backward.R).

## Common support

`reldesc_*.html`: MMWS's Relative Descriptives on `bw2` with Full range, Common support and Common
support with calipers. MMWS keeps the cases whose score is within the treated group's range
(986 of 1,000), widened by 0.2 SD of the score for calipers (993); the overlap of the two groups'
ranges would keep 976. `common_support(compat = TRUE)` and `relative_descriptives(compat = TRUE)`
reproduce the tables (tests/testthat/test-descriptives.R).

`bv_bivariate.html`: Show Bivariate Stats on `bv`; MMWS's p-value is t on n1 + n0 - 2 d.f. with
Welch's SE.
