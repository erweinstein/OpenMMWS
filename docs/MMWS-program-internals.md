# MMWS 2.4: program internals

*How MMWS 2.4 (marginal mean weighting through stratification) computes what it prints, found by inspecting and decompiling `mmws24.exe` and by reproducing its output exactly. November 9–10, 2026; citations checked November 16; status lights November 19; balance-checking tables November 23; common support, variable selection and the descriptive tables November 24, 2026. Companion documents (not in this repository): "HLM 8.2: program internals", "MMWS-testing-findings" and the open-source R roadmap.*

## 1. How this was worked out

- **Program file.** Headers, version information, imported libraries, dialog templates and embedded text of `mmws24.exe`. Selected functions were decompiled (angr, radare2). Function addresses below are those in `mmws24.exe`.
- **Re-implementation.** Each procedure was re-implemented in Python or R and checked against MMWS's printed numbers and saved files (since Nov 9, with the R package `mmwsteps`, written to reproduce MMWS).
- **Data.**
  - The nsw_cps data (16,177 complete cases; treatment on education, age, hispanic, married, nodegree, re75, black, re74).
  - STAR (1,038 children, 5 strata), including its missing-data patterns.
  - Simulated ECLS-K-style data (1,500 cases).
- **The same approach was used for HLM** (see the HLM document), with the same decompilation tools.

## 2. The program file (`mmws24.exe`, 340 KB)

- A single 32-bit C/C++ program written directly against the Win32 API (no framework). Built with Visual Studio 2013, May 30, 2016. Build path `C:\src\mmws\Release`. (HLM's engines were built with Visual Studio 2019 in 2020–2022, with the same `C:\src\<name>\Release` layout.)
- Its About text says "Version 0.06".
- The interface is 12 dialog templates inside the file.
- About 1.8 MB of fixed-size memory is reserved at startup (static arrays), which suggests hard limits on cases, variables or categories ("Too many categories" is one of its messages).
- Reads Stata and SPSS files with its own code, and writes SPSS files. An unknown SPSS layout produces "probably due to a new version of SPSS that MMWS does not know about yet." (HLM uses the commercial Stat/Transfer library instead.)
- Writes results as HTML and opens them in Word, falling back to Notepad.
- **Messages matching the problems found in testing:**
  - "Weighted estimation not computable. Please try restratification" (common support);
  - "Unable to impute data (Omega)" (STAR imputation);
  - "Unable to impute data";
  - "inv[X'X] ... is not computable".
- An internal sanity check is visible to users: "Hmm. The treatment variable(s) should be known at this point."
- Has a mediator option ("You have to choose one of each outcome, treatment, mediator").
- **Running under Wine.** The HLM program files on the course server were checked byte-for-byte against a Windows 11 installation. Every MMWS problem traced so far is in MMWS's own code (sections 4–5), not in Wine.

## 3. Properties worth knowing

These apply to HLM as well.

- **Not digitally signed** (MMWS, HLM and HLM's installer). Windows shows "unknown publisher" warnings.
- **No high-DPI declaration** in the manifest. Text is scaled up and blurry on high-resolution Windows screens. Not an issue on the course server (fixed 1280×800 desktop). MMWS's Graph screen (common support and strata) is about 700 pixels tall, so the server's desktop shouldn't go below 1200×750.

## 4. How MMWS computes each step

### 4.1 Propensity model (function 0x4209d0)

Iteratively reweighted least squares, the standard algorithm for logistic regression, with three additions:

- starting values from a linear regression of treatment on the covariates;
- during the first 8 iterations, linear predictors beyond ±30 are reset to ±2;
- **on every iteration, fitted probabilities below 0.01 are set to 0.01 (linear predictor −3) and above 0.99 to 0.99 (linear predictor +3).**

It stops when the log-likelihood changes by at most 0.00001% between iterations, or after 1,000 iterations ("Did 1000 iterations. Stopping").

**The clipping changes the function being maximized, so the fit can fail to converge.** On the nsw_cps data 63% of cases are clipped, and the estimates alternate forever between two states (black = 2.120 and 2.497), so the fit hits the 1,000-iteration cap and reports the current state. The replication reproduces all nine coefficients MMWS displayed to four decimals (intercept −4.5560, black 2.4973, …). Without the clipping, the same procedure converges in 10 iterations to the maximum-likelihood estimates that Stata gives (black 4.2069). On STAR the fit was exact, because few probabilities are extreme. Suggested fix: drop the clipping, or clip only at a tiny bound such as 1e-10 for numerical safety.

Replication (Python; `X` = intercept plus covariates, `y` = treat):

```
b = np.linalg.solve(X.T @ X, X.T @ y)            # MMWS's starting values
for k in range(1001):
    eta = X @ b
    if k < 8: eta = np.where(eta < -30, -2.0, np.where(eta > 30, 2.0, eta))
    p = 1 / (1 + np.exp(-eta))
    lo, hi = p < 0.01, p > 0.99                  # MMWS's clipping
    p = np.where(lo, 0.01, np.where(hi, 0.99, p)); eta = np.where(lo, -3.0, np.where(hi, 3.0, eta))
    w = p * (1 - p); z = eta + (y - p) / w
    b = np.linalg.solve(X.T @ (X * w[:, None]), X.T @ (w * z))
```

### 4.2 The propensity table's p column

The table computes `g = coefficient² / variance` (the Wald chi-square, z²) and then p = 2 × (1 − Φ(g)), with Φ from the Abramowitz & Stegun 26.2.18 approximation (coefficients 0.196854, 0.115194, 0.000344, 0.019527; error up to about 0.00025). This reproduces every printed p-value on the nsw_cps table (education: printed 0.0510; correct 0.1628). The correct value is p = 2 × (1 − Φ(|z|)), or the chi-square(1) tail of z². p-values are too small when |z| > 1 and too large when |z| < 1. The "Wald" column shows the signed z for covariates but z² for the intercept.

### 4.2a Variable selection: backward removal (Nov 24; corrected Nov 25)

On the covariates page, covariates moved to "Other covariates" are candidates for backward removal (by "linear regression" or "logistic regression"); "Do regression" removes them one at a time and refits.

- **What it does (found Nov 25).** MMWS fits an ordinary least-squares regression of the **outcome** on an intercept, the treatment, the important covariates and the candidates. In the handler (0x41df60; decision at 0x41e494–0x41e4e4) it takes, among the candidates, the one with the largest p-value (the array at 0x44e680, filled by the fit) and removes it if that p is at least 0.05 (the constant at 0x43c578), then posts the command again, refits and repeats. The p-values are 2(1 − Φ(|t|)) with Φ from Abramowitz & Stegun 26.2.18 and the classic OLS t. The search starts at the third term, after the intercept and the treatment, so the treatment is never removed.
- **How this was found.** MMWS was stopped in a debugger (winedbg's gdb proxy) at the decision on the made-up `bw2` data, with all six covariates as candidates, and the p-values, flags and term names read at each step. The p-values equal the OLS ones to every digit (e.g. f 0.815424, g 0.790935, b 0.572739, e 0.347211, cc 0.160786, removed in that order; `a`, which predicts the outcome, kept). With the outcome dichotomized at its median and "logistic regression" chosen, MMWS still fitted least squares (the p-values equal the linear-probability model's). `backward_removal(compat = TRUE)` in `mmwsteps` reproduces both runs.
- **So the Nov 24 reading was wrong.** The covariates with z of 6 to 10 that were removed are strong predictors of the *treatment* but unrelated to the outcome, and the "first covariate" that was never removed was the treatment itself. The selection keeps outcome predictors (given the treatment), not treatment predictors. That is a defensible way to choose confounders, but students using a propensity-score program may not expect it, and it looks at the outcome before the design is settled.
- **Advice for students:** choose the covariates yourself and put them all in "Important variables"; if "Other covariates" is used, know that it selects on the outcome.

### 4.3 Strata and weights

- **Stratum cut rule.** MMWS sorts by the balance score (the logit of the propensity score) and fills strata in blocks of ⌈n/k⌉, so the last stratum gets the remainder (exact on STAR: 208, 208, 208, 208, 206). Users can edit the cut points. Default strata are cut before Common support trimming, so some strata can come out empty.
- **Common support (Nov 24; function 0x403220).** MMWS's "Common support" keeps the cases whose balance score lies within the **treated group's** range, [min, max] of the treated scores, and "Common support with calipers" widens that range by 0.2 standard deviations of the score (all cases, n − 1). The bounds are those of the last histogram MMWS draws, the treated group's. So every treated case is kept, including treated cases with no comparable controls, and only controls are trimmed; the usual overlap region, [larger of the two minimums, smaller of the two maximums], would trim both groups. Checked on made-up data (986 kept with Common support and 993 with calipers, where the overlap rule keeps 976) and on the nsw_cps data with the class's Stata logit as the Bal. score (6,785 kept with calipers, as MMWS did). MMWS's saved common-support sample from the simulated ECLS-K-style data fits too: all 115 treated children kept, 146 of the 1,385 controls trimmed, and every kept control within the treated children's range.
- **Weights are exactly the standard MMW formula** (Hong, 2010): w = nₛ · Pr(Z = z) / n_z,ₛ, for the ATE (the only estimand MMWS offers). On MMWS's saved STAR results the saved `mmws_wgt` equals this formula to 10⁻¹⁵.

### 4.4 Balance check

- **F-statistic:** F = [Σₛ n₀ₛn₁ₛ/(n₀ₛ + n₁ₛ)·(ȳ₁ₛ − ȳ₀ₛ)² / k] / [within-cell sum of squares / (N − 2k)], on (k, N − 2k) d.f. Here k is the number of strata **including empty ones**. Reproduced exactly: 1.156851 (STAR, 5 strata) and 142.462 (nsw_cps after common support, 10 strata of which 5 were empty). Counting empty strata dilutes the F-statistic; that's worth mentioning to the authors.
- **Per-stratum t-tests (function 0x407920):** SE² = Σ_T (x − x̄_C)²/((n₁ − 1)n₁) + Σ_C (x − x̄_T)²/((n₀ − 1)n₀). Each group's spread is measured around the **other** group's mean; the usual formulas use the group's own mean. Exact on all five STAR strata (e.g. stratum 5: 0.3338, where Welch's SE would be 0.2238). This adds roughly the squared mean difference to the variance, so the t-tests understate imbalance whenever the groups differ, which is exactly when the check matters. The F-statistic is not affected. p = 2(1 − Φ(|t|)) with Φ from Abramowitz & Stegun 26.2.18. With one case in a group the variance is not a number and MMWS prints SE 0, t 0, p 1.
- **Status lights** (paint routine near 0x405fd0; red is RGB(240, 0, 0), green RGB(0, 240, 0)):
  - *"Status of critical criterion"* is green when the F-test's p-value (above) is greater than 0.05. That p is computed in function 0x406dd0 as the upper tail of F(k, N − 2k) via the incomplete beta function. With an empty stratum the p isn't a number and the light is red, which is the only sign MMWS gives of a stratum with no one in one treatment group.
  - *"Status of critical criteria"* is green only when all three counts in the summary of the balance-checking tables (below) are zero: "Standardized Bias > 0.2", "Imbalanced (model-based SE)" and "Imbalanced (robust SE)". The counts are set by the Balance Checking Tables button (handler at 0x404864). The light is painted when the page opens, before the tables are computed, and the button doesn't repaint it, so it can still show green after the tables report imbalance: under Wine on STAR it stayed green with 3 covariates over 0.2. On Windows 11 (Nov 24, Eliot's PC, a made-up tutoring data set) the light followed the counts once MMWS was minimized and restored: green at first, red after the tables with 2 strata (counts 2, 3, 3), green again after the tables with 5 strata (0, 0, 0). Both tables matched `balance_check(compat = TRUE)` to every printed digit. Switching back from Word didn't change it; only minimizing and restoring did. So the light keeps its old colour until the window is redrawn, on Windows as under Wine.

### 4.5 Balance-checking tables (Nov 23)

MMWS was run under Wine on STAR through the Balance Checking Tables button with 5 strata and again with 1 stratum, and the code was read from functions 0x40e440 (continuous covariates and the logit), 0x407340 (weighted means and the SD) and the discrete routine around 0x40ee60. `mmwsteps`'s `balance_check(compat = TRUE)` reproduces every printed number of both runs.

- **Weighted mean difference:** treated minus control, with the MMW weights.
- **Standardized bias = difference / the control group's SD (unweighted).** A slip: the SD is centered at Σx/(n₀ − 1) instead of the mean (the sum of squares around that value, divided by n₀ − 1). With 67 STAR controls this gives 0.6254 instead of 0.6191 for age at entry; with many controls the difference vanishes. For a discrete covariate the SD is √|p(1 − p)| with p = count/(n₀ − 1). A binary covariate's two category rows both use the second category's p; with more than two categories each category uses its own p, and the differences are printed as control minus treated (everywhere else treated minus control).
- **t-tests** (the logit and continuous covariates): weighted regression of the covariate on the treatment. Model-based SE = s²(X′WX)⁻¹X′W²X(X′WX)⁻¹ with s² = Σe²/(n − 2), unweighted residuals; robust SE = HC0. p = 2(1 − Φ(|t|)), Abramowitz & Stegun 26.2.18.
- **Discrete covariates: chi-square.** Pearson's chi-square on the table of weighted counts (exact for binary covariates). With more than two categories the last category's cells are left out (gksurban, 4 categories: printed 0.0537, the full statistic 0.1103). **Its p-value treats the chi-square as a z-statistic**, p = 2(1 − Φ(χ²)), the propensity table's slip again (section 4.2): any chi-square above 1.96 gets p < 0.05. STAR, 5 strata: gkrepeat χ² = 3.9456, printed p 0.0002, correct (1 d.f.) 0.047; 1 stratum: ssex χ² = 1.9762, printed 0.0477, correct 0.16.
- **The summary counts:**
  - the logit row is counted (bias > 0.2, one-sided; and each test with p < 0.05);
  - a continuous covariate counts toward the bias row when |bias| > 0.2, and **twice** in each test row when its p < 0.05 (once when the test is computed, in 0x40e440, and again when the table is written);
  - a discrete covariate counts toward the bias row only when its first category's bias is above +0.2 (no absolute value), toward the model-based row through the faulty p above, and never toward the robust row;
  - each proportion is count / (number of covariates), although the counts include the logit and the double counts.

  STAR, 1 stratum: the table reports 3 over 0.2 (the logit, gktreadss, gktmathss; gksurban's −0.25 and −0.52 aren't counted), and 5 of 9 imbalanced by each test. By the model-based test the logit and gktreadss are imbalanced, plus ssex and gksurban through the faulty p; by the robust test, the logit, gktreadss and gktmathss.

### 4.6 Weighted outcome model (function 0x40fe30, and 0x408720 for the model without covariates)

- **Estimates:** weighted least squares of the outcome on the treatment indicator (and covariates, if chosen) with the MMW weights.
- **Model-based SE** = s²(X′WX)⁻¹X′W²X(X′WX)⁻¹ with s² = Σe²/(n − p − 2), using unweighted residuals.
- **Robust SE** = (X′WX)⁻¹ Σ w²e²xx′ (X′WX)⁻¹ (HC0).
- Exact on nsw_cps with and without covariates (e.g. treat SEs 1822.0687 and 1642.1914). The "− 2" in the divisor is unusual (n − p is standard) but makes almost no difference in large samples. The p-values in this table use z correctly (normal approximation), unlike the propensity table. (The balance tables' t-tests use n − 2, section 4.5.)
- Whenever X′WX can't be inverted, a diagonal element is negative, or the matrix is close to singular, this function shows "Weighted estimation not computable. Please try restratification."

### 4.7 After Common support, covariates are paired with the wrong people

The weighted outcome model loops over the kept people through a list of their row numbers. For each kept person k, the outcome and the weight (from the person's stratum and treatment group) are read through that list, correctly. Every covariate, including the treatment indicator, is read at position k of the full, untrimmed data, so the k-th kept person gets the covariates of row k. With no trimming the two coincide, which is why every full-sample run matched.

- **Simulated ECLS-K-style data** (1,354 of 1,500 kept): fitting the weighted regression with the outcome and weights from MMWS's saved sample and the covariates from the first 1,354 rows of the original file reproduces MMWS's table exactly (intercept 3.4105, treatment 0.0645, P1AGEENT −0.0065, T1LEARN 0.0266). The correct pairing gives 1.2173, 0.1902, −0.0057, 0.6892.
- **The nsw_cps data:** Common support with calipers keeps 6,785 people (185 treated). All treated people are at the end of the file (rows 15,993 onward), so the treatment column read from the first 6,785 rows is all zeros. X′WX then can't be inverted, which produces "Weighted estimation not computable."
- **Suggested fix:** read covariates through the same row list as the outcome. **Workaround:** keep support==1 before loading the data, then use the Full range, so MMWS trims nothing.

### 4.8 Sensitivity analysis

Exact on nsw_cps:

- ζ = the covariate's coefficient in an unweighted OLS regression of the outcome on the treatment and all covariates;
- λ = the unweighted treated-minus-control mean difference;
- bias = ζλ; δ* = estimate − ζλ;
- 95% CIs = δ* ± 1.96 × (model-based or robust SE);
- "Retain the null" when the CI contains 0.

The MMWS manual describes the table (selection bias ζλ from hypothetical omitted confounders like the observed ones) but cites no published source for it.

### 4.9 Imputation (function 0x4110c0)

- The imputation is an EM algorithm with conditional means and covariances for each missing-data pattern, followed by multiple imputation with random draws (each imputation gives different values, so it can be matched only in distribution).
- **Its starting values (found Nov 25).** Before the first iteration MMWS regresses each incomplete continuous variable on the other variables in the analysis (outcome, treatment and covariates, with an intercept), using the cases where that variable is observed, and inverts the cross-product matrix of that regression (call to 0x40bf70 at 0x411988; "Unable to impute" if it fails). The starting covariance of the incomplete variables ("Omega") has their squared SDs on the diagonal and 0.25 off it. Categorical covariates enter as indicators: a complete one with its first category left out, but **an incomplete one with an indicator for every observed category**, so that a missing value acts as the reference category. This was seen directly: with MMWS stopped in a debugger (winedbg's gdb proxy) at that call, the 8 × 8 matrix for the made-up file `w10` has columns for the intercept, y, z, b1 = 0, b1 = 1, b2 = 0, b2 = 1 and c2, over the 531 cases with c1 observed.
- **Why it fails.** When two incomplete categorical covariates are missing in exactly the same cases, their indicators add up to the same column (1 minus the missing indicator), so the matrix is singular (rank 7 of 8 above). The same happens when an incomplete categorical covariate is missing only in cases where the continuous variable is also missing (its indicators then add up to the intercept). Whether MMWS's inversion reports the singularity is decided by rounding: the matrix for `w5`, also of rank 7, passed the check (the routine returned 0) and `w10`'s failed. That explains every run in the table of `validation/mmws_impute`: all the failing files have b1 and b2 missing together while c1 is incomplete; the files with 5 or 30 such cases have the same singular matrix and happened to pass. On STAR, free lunch and grade repetition are missing for the same 3 children; there the setup passed and the singular design surfaced later, at the Omega check ("Unable to impute data (Omega)"). Rescaling can't help, since the dependency is exact.
- **Check and workaround.** `mmws_impute_check()` in `mmwsteps` builds the same regressions and reports which are rank deficient and which categorical covariates share a missing-data pattern (it flags every failing file and STAR combination above, and none of the ones without the shared pattern). Impute outside MMWS (`mmws_impute()`, or Stata or R) and load the completed data.
- Imputed values can fall outside the observed range. That is usually acceptable: in a simulation study of limited-range variables, imputation without rounding or truncation performed well (Rodwell, Lee, Romaniuk & Carlin, 2014).

### 4.10 Descriptive tables (Nov 24)

Run under Wine on made-up data and reproduced to every printed digit (`mmwsteps`: `descriptives()`, `bivariate()`, `tolerance()`, `relative_descriptives()`):

- **Show Descriptives** ("Original Descriptive Statistics"): N, minimum ("Mininum" in MMWS's header), maximum, mean and SD (n − 1) of the outcome, treatment and covariates.
- **Show Bivariate Stats** (before weighting): for continuous covariates each group's mean and SD, the difference, Welch's SE √(s₁²/n₁ + s₀²/n₀), t, and p from a t distribution on n₁ + n₀ − 2 d.f. (Welch's SE with pooled d.f.; with 20 treated and 200 controls of very different SDs, MMWS printed 0.0076 where Welch's d.f. give 0.014). For discrete covariates, the proportion of each category's cases that are treated and that are controls (row proportions), and Pearson's chi-square with a Wilson–Hilferty p-value (as in HLM; correct to about two decimals).
- **Tolerance Table:** R² from the regression of each covariate on all the others (with an intercept), and 1 − R².
- **Relative Descriptives** (common-support page): n, mean and SD of each covariate in the full data and, with a support option chosen, in the kept cases. The kept cases' SD divides their sum of squares by the **full** sample's n − 1, so it is understated (by a factor √((n_kept − 1)/(N − 1))).

### 4.11 Other details seen in the code

A matrix routine (0x40d0a0) runs at most 50 sweeps with tolerance 2⁻²³ and treats eigenvalues below 10⁻¹³/n as singular.

## 5. p-values compared with HLM

- Both programs use the same Abramowitz & Stegun 26.2.18 normal approximation (the same four coefficients) for normal-theory p-values; its error is at most about 0.00025.
- HLM applies it correctly, to |z|. MMWS's balance t-tests and outcome tables also use z correctly; MMWS's propensity table applies it to z² (section 4.2) and its balance tables to the discrete covariates' chi-squares (section 4.5).
- For t-ratios HLM uses an exact t distribution with approximate d.f.; MMWS uses the normal approximation throughout.

## 6. MMWS and the existing R packages

WeightIt (`weightit(..., subclass = k)`) and MatchIt (`matchit(..., method = "subclass")`) both implement marginal mean weighting through stratification. Both are GPL (≥ 2), so their code can be reused in a GPL-compatible package.

- **MMWS's weights match MatchIt's.** MatchIt's ATE subclass weights, nₛ / n_z,ₛ normalized to mean 1 within each treatment group (its default), equal MMWS's saved weights to 10⁻¹⁵. WeightIt's subclass weights are the inverse of the stratum-specific treated proportion, so multiplying them by the marginal proportion in each treatment group gives the same weights. (WeightIt's documentation says `stabilize = TRUE` gives Hong's weights; in our Nov 9 check that option gave different values, probably because WeightIt's strata differ from MMWS's; not yet looked into.)
- **Strata differ slightly.** Using MMWS's own logit and 5 strata (R 4.3.3, MatchIt 4.8.2, WeightIt 2.1.0), MatchIt put 1,034 of the 1,038 STAR children in the same stratum as MMWS. The other 4 sit at cut points, because `quantile()` cuts differ from MMWS's blocks of ⌈n/k⌉; the weights differ by at most 0.075 as a result. Applied to MMWS's own strata, MatchIt's weight function reproduces `mmws_wgt` exactly.

| | MMWS 2.4 | MatchIt `subclass` | WeightIt `subclass` | `mmwsteps` and OpenMMWS |
|---|---|---|---|---|
| Strata | sort by the balance score and fill blocks of ⌈n/k⌉; user can edit cut points | quantiles of the distance (by estimand), or user-supplied | quantiles of the PS, by estimand | as MMWS 2.4 |
| Estimands | ATE only | ATT (default), ATC, ATE | ATE, ATT, ATC | ATE (default), ATT, ATC |
| Strata with no one in a group | no warning (only the first status light turns red) | `min.n` (default 1) moves units in from other subclasses; with `min.n = 0` such subclasses are dropped | units moved in from neighbouring subclasses | their cases get weight 0 (MMWS 2.4's behaviour as an option) |
| Common support | its own options (with the row-pairing bug) | `discard =` options | none built in | full range, overlap of the two groups or with calipers (MMWS 2.4's treated-group range with compatibility on), without the row-pairing bug |
| Balance check | F-statistics within strata, weighted balance tables, status lights | `summary()`, via cobalt | via cobalt | as MMWS 2.4, with correct p-values by default |
| Missing covariates | built-in EM imputation | none | none | multiple imputation from a multivariate normal model (EM, then draws of the parameters and the missing values), pooled by Rubin's rules |
| Workflow | step-by-step dialogs | one call | one call | one function per step (R); step by step in the OpenMMWS app |

## 7. Open questions and follow-ups

**Not yet worked out:**

- How MMWS imputes the categorical covariates themselves (the starting regressions use them only as predictors; section 4.9).

**Points that may be worth raising with the authors:**

- The propensity-fit clipping (section 4.1) and the z² p-values (section 4.2).
- The common-support row pairing (section 4.7).
- The per-stratum t-tests' use of the other group's mean (section 4.4).
- Counting empty strata in the F-statistic (section 4.4).
- The n − p − 2 divisor in the outcome model's s² (section 4.6).
- The balance tables (section 4.5): the discrete chi-squares' p-values (the chi-square taken as z) and the last category left out; the double-counted continuous covariates and the signed test for discrete ones in the summary; the control SD centered at Σx/(n₀ − 1); and the second light not being repainted (on Windows it keeps its old colour until MMWS is minimized and restored).
- The intended stratum cut rule.
- Common support taken as the treated group's range rather than the overlap of the two groups (section 4.3).
- Backward removal, which selects covariates by their association with the outcome (not the treatment), and whose "logistic regression" choice changes nothing (section 4.2a).
- The Relative Descriptives' SD for the kept cases, divided by the full sample's n − 1 (section 4.10).
- The imputation's starting regressions, where incomplete categorical covariates get an indicator for every category (missing as the reference), so two of them missing for the same cases make the setup singular and the outcome depends on rounding (section 4.9).

## 8. Reproducing it in R

The R package `mmwsteps` (working name; see the R roadmap) reproduces MMWS's strata, weights, common support (`common_support(compat = TRUE)`), F-statistic, balance-checking tables and both status lights (`balance()` and `balance_check()`), descriptive tables (`descriptives()`, `bivariate()`, `tolerance()`, `relative_descriptives()`), sensitivity analysis and standard errors, with tests against MMWS's own numbers. It fixes MMWS's clipping, z² p-values and common-support row pairing by default, and `compat = TRUE` reproduces MMWS's standard errors, p-values and balance counts. OpenMMWS (a Rust core with a command line and a step-by-step app) carries out the same steps and is tested against `mmwsteps`. Both add what MMWS 2.4 doesn't have: ATT and ATC weights (December 1, 2026: ATC weights are 1 for controls and n₀ₛ · Pr(Z = 1) / (n₁ₛ · Pr(Z = 0)) for treated cases), multiple imputation of missing values with the steps run on each completed data set (`mmws_impute()`; in OpenMMWS's Rust core, command line and app since December 1), and treatments with three or more categories (`mmws_multi()`, December 1): a multinomial propensity model, strata on the logit of each category's score, and the weight n_s · Pr(Z = z) / n_z,s for a case that received z, from its stratum on z's score (Hong, 2012).

## References

Checked on November 16, 2026 against publisher, journal or indexing pages, together with the claim each supports here (see the citation audit). Software behaviour (MatchIt, WeightIt) was checked against the installed packages' help pages.

- Abramowitz, M., & Stegun, I. A. (Eds.). (1964). *Handbook of mathematical functions with formulas, graphs, and mathematical tables* (Applied Mathematics Series 55). National Bureau of Standards. Formula 26.2.18 (normal tail, 4 coefficients, error < 2.5 × 10⁻⁴).
- Hong, G. (2010). Marginal mean weighting through stratification: Adjustment for selection bias in multilevel data. *Journal of Educational and Behavioral Statistics, 35*(5), 499–531. https://doi.org/10.3102/1076998609359785
- Hong, G. (2012). Marginal mean weighting through stratification: A generalized method for evaluating multivalued and multiple treatments with nonexperimental data. *Psychological Methods, 17*(1), 44–60. https://doi.org/10.1037/a0024918 (checked December 1, 2026, on PubMed.)
- Rodwell, L., Lee, K. J., Romaniuk, H., & Carlin, J. B. (2014). Comparison of methods for imputing limited-range variables: A simulation study. *BMC Medical Research Methodology, 14*, 57. https://doi.org/10.1186/1471-2288-14-57
