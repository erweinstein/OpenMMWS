# mmwsteps

Marginal mean weighting through stratification (Hong, 2010), step by step, following the MMWS program.

**Status: early development (0.0.1). Not yet released.**

MMWS takes students through a fixed sequence of decisions, and this package keeps it:
1. Assign each variable a role.
2. Fit the propensity model.
3. Decide on the region of common support.
4. Form strata on the logit of the propensity score.
5. Check balance within strata, and re-stratify if needed.
6. Compute the weights.
7. Estimate the treatment effect.
8. Run MMWS's sensitivity analysis for omitted covariates.

Each step is a function, and printing the object shows MMWS's tables.

```r
library(mmwsteps)
x <- mmws_data(nsw, outcome = "re78", treatment = "treat",
               covariates = c("education", "age", "hispanic", "married", "nodegree", "re75", "black", "re74")) |>
  propensity() |>                         # maximum-likelihood logit; the balancing score is its linear predictor
  common_support("caliper", 0.2) |>       # or "full" (MMWS's Full range) or "overlap"
  stratify(k = 5)                         # MMWS's rule: blocks of ceiling(n/k) cases on the score
balance(x)                                # stratum-specific descriptives and MMWS's F-statistic
x <- x |> mmws_weights() |> estimate_effect()
x                                         # propensity table, strata, MMWS table of weights, estimates
estimate_effect(x, covariates = c("age", "re75"))$estimate
sensitivity(x)
covariate_balance(x)
mmws_impute(data_with_missing, "re78", "treat", covariates, m = 5, k = 5)   # multiple imputation, pooled
mmws_guide(nsw)                           # the same steps, one question at a time (for students new to R)
```

`vignette("mmwsteps")` walks through a full example.

## How results compare with MMWS 2.4

These were compared with MMWS's own saved output.

**Reproduced exactly:**
- Stratum assignment: blocks of ⌈n/k⌉ cases sorted by the score. All 1,038 STAR cases matched, and the nsw stratum sizes matched as well.
- The weights, nₛ·Pr(Z = z)/n_z,ₛ (to 10⁻¹⁵).
- The balance F-statistic and its p-value (1.156851, p = 0.328582 on STAR; 142.462 on nsw).
- The sensitivity-analysis table:
  - ζ is the covariate's coefficient in an unweighted OLS regression of the outcome on the treatment and all covariates;
  - λ is the unweighted treated-minus-control difference;
  - the adjusted effect is the estimate minus ζλ, with 95% CIs from both standard errors.

**Differences from MMWS:**
- **Deliberately different, to avoid MMWS 2.4's problems:**
  - The propensity model is fit by maximum likelihood. MMWS clips fitted probabilities, which can stop it converging. `propensity(method = "mmws")` reproduces MMWS's algorithm for comparison.
  - The propensity table's p-values use z, not z².
  - Common support works on the right cases.
  - Strata are cut after trimming.
  - Strata with nobody in one group are flagged, and their cases get weight 0 by default (`empty = "keep"` gives MMWS's behavior).
- **Other estimands:** `mmws_weights(x, "ATT")` and `mmws_weights(x, "ATC")` give the effect on the treated (controls weighted n₁ₛ·Pr(Z = 0)/(n₀ₛ·Pr(Z = 1)), treated cases 1) and on the controls (treated cases weighted n₀ₛ·Pr(Z = 1)/(n₁ₛ·Pr(Z = 0)), controls 1). MMWS 2.4 offers the ATE only.
- **Standard errors (confirmed Nov 10 by decompiling MMWS and checking against its output):**
  - Weighted outcome model: model-based SE = s² (X′WX)⁻¹ X′W²X (X′WX)⁻¹ with s² = Σe²/(n − p − 2) (unweighted residuals); robust SE = HC0 sandwich. `estimate_effect(compat = TRUE)` reproduces MMWS's table to all printed digits on the class's nsw data, with and without covariates. The default uses n − p.
  - Per-stratum t-tests in the balance table: MMWS measures each group's spread around the *other* group's mean, SE² = Σ_T (x − x̄_C)²/((n₁ − 1)n₁) + Σ_C (x − x̄_T)²/((n₀ − 1)n₀). This inflates the SE by roughly the squared mean difference, so the t-tests are conservative when the groups differ. `balance(compat = TRUE)` reproduces it exactly (STAR, all five strata); the default is Welch's SE.
  - MMWS's p-values for these tables are two-sided normal p-values with the Abramowitz & Stegun 26.2.18 approximation (correct here, unlike the propensity table).
- **Treatments with three or more categories:** `mmws_multi()` (Hong, 2012) fits a multinomial logistic model, stratifies the cases on the logit of each category's score, weights the cases that received category z by n_s·Pr(Z = z)/n_zs from their stratum on z's score, checks balance (MMWS's F-test for each category's score; weighted group means against the sample mean) and estimates each category's effect against the first. `mmws_multi_impute()` imputes missing values (with indicators of the treatment categories in the imputation model), runs `mmws_multi()` on each completed data set and pools the effects. `inst/extdata/multi/multi_sim.csv` is made-up data for it.
- **Imputation:** `mmws_impute()` does multiple imputation under a multivariate normal model (EM, then data augmentation), runs the MMWS steps on each completed data set (any estimand) and pools the treatment effect by Rubin's rules (both SE types, with the fraction of missing information). MMWS's imputations are random draws too, so they can be matched only in distribution.

## License

GPL (≥ 3).
