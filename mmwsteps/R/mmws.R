# Marginal mean weighting through stratification (Hong, 2010), step by step,
# following the MMWS program's sequence of choices and its tables.

.fmt4 <- function(x) formatC(x, format = "f", digits = 4)

#' Step 1: data and variable roles
#'
#' @param data data frame.
#' @param outcome outcome variable.
#' @param treatment binary (0/1) treatment indicator.
#' @param covariates pretreatment covariates (for the propensity model and the
#'   balance checks).
#' @param id optional ID variable.
#' @export
mmws_data <- function(data, outcome, treatment, covariates, id = NULL) {
  data <- as.data.frame(data)
  vars <- c(outcome, treatment, covariates)
  miss <- setdiff(vars, names(data)); if (length(miss)) stop("not in the data: ", paste(miss, collapse = ", "))
  z <- data[[treatment]]
  if (!all(z[!is.na(z)] %in% c(0, 1)))
    stop("the treatment must be coded 0/1. For more than two groups, make one 0/1 indicator per comparison (one run per group).")
  for (v in vars) if (!is.numeric(data[[v]])) stop(v, " is not numeric")
  ok <- stats::complete.cases(data[, vars])
  if (any(!ok)) message(sum(!ok), " cases with missing values were set aside (MMWS can impute them; this package does not yet).")
  d <- data[ok, , drop = FALSE]; rownames(d) <- NULL
  structure(list(data = d, outcome = outcome, treatment = treatment, covariates = covariates, id = id,
                 n_missing = sum(!ok), steps = "data"), class = "mmws")
}

.clipped_irls <- function(X, y, maxit = 1000, tol_pct = 1e-5) {
  # MMWS 2.4's propensity fit, reproduced for comparison: fitted probabilities
  # are clipped to [0.01, 0.99] on every iteration, which can stop it converging.
  b <- solve(crossprod(X), crossprod(X, y)); prev <- NULL; it <- 0
  for (k in 0:maxit) {
    eta <- drop(X %*% b)
    if (k < 8) eta <- ifelse(eta < -30, -2, ifelse(eta > 30, 2, eta))
    p <- 1 / (1 + exp(-eta))
    lo <- p < 0.01; hi <- p > 0.99
    p[lo] <- 0.01; p[hi] <- 0.99; eta[lo] <- -3; eta[hi] <- 3
    w <- p * (1 - p); z <- eta + (y - p) / w
    ll <- sum(y * log(p) + (1 - y) * log(1 - p))
    if (!is.null(prev) && k != 1 && abs((ll - prev) * 100 / prev) <= tol_pct) break
    prev <- ll; it <- k
    b <- solve(crossprod(X, X * w), crossprod(X, w * z))
  }
  list(coef = drop(b), w = w, iterations = it, converged = it < maxit)
}

#' Step 2: the propensity model and the balancing score
#'
#' Fits a logistic regression of the treatment on the covariates by maximum
#' likelihood; the balancing score is its linear predictor (the logit of the
#' propensity score), as in MMWS.
#' @param x object from [mmws_data()].
#' @param covariates covariates for the propensity model (default: all).
#' @param score optional: supply your own balancing score (e.g. a logit
#'   estimated elsewhere) instead of fitting the model.
#' @param method "ml" (maximum likelihood; default) or "mmws" (MMWS 2.4's own
#'   algorithm, which clips fitted probabilities and may not converge; for
#'   comparison only).
#' @export
propensity <- function(x, covariates = x$covariates, score = NULL, method = c("ml", "mmws")) {
  method <- match.arg(method)
  d <- x$data; y <- d[[x$treatment]]
  if (!is.null(score)) {
    if (length(score) != nrow(d)) stop("score must have one value per case")
    x$score <- score; x$ps <- NULL; x$steps <- c(x$steps, "propensity"); return(x)
  }
  X <- cbind(Intercept = 1, as.matrix(d[, covariates, drop = FALSE]))
  if (method == "ml") {
    f <- stats::glm.fit(X, y, family = stats::binomial())
    b <- f$coefficients; V <- solve(crossprod(X, X * f$weights)); conv <- f$converged; it <- f$iter
  } else {
    f <- .clipped_irls(X, y); b <- f$coef; V <- solve(crossprod(X, X * f$w)); conv <- f$converged; it <- f$iterations
  }
  se <- sqrt(diag(V)); z <- b / se
  x$ps <- structure(list(table = data.frame(Predictor = colnames(X), Coefficient = b, SE = se, z = z,
                                            p = 2 * stats::pnorm(-abs(z)), row.names = NULL),
                         method = method, converged = conv, iterations = it), class = "mmws_propensity")
  x$score <- drop(X %*% b)
  x$steps <- c(x$steps, "propensity")
  x
}

#' @export
print.mmws_propensity <- function(x, ...) {
  cat("Propensity model (logistic regression", if (x$method == "mmws") ", MMWS 2.4 algorithm" else "", ")\n\n", sep = "")
  t <- x$table; t[, 2:5] <- lapply(t[, 2:5], .fmt4); print(t, row.names = FALSE)
  if (!x$converged) cat("\nWARNING: the fit did not converge.\n")
  cat("\nz = coefficient / SE; p is the two-sided normal p-value.\n")
  invisible(x)
}

#' Step 3: region of common support
#'
#' @param x object with a balancing score.
#' @param method "full" (keep everyone; MMWS's "Full range"), "overlap" (keep
#'   cases whose score lies between the larger of the two groups' minimums and
#'   the smaller of their maximums) or "caliper" (the overlap region widened by
#'   `caliper` standard deviations of the score on each side).
#' @param caliper width in standard deviations of the score (default 0.2).
#' @param compat TRUE for MMWS 2.4's rule (found Nov 24, 2026, in `mmws24.exe`,
#'   function 0x403220, and checked against its "Relative Descriptives"
#'   output): MMWS's "Common support" keeps the cases whose score lies within
#'   the **treated group's** range, [min, max] of the treated scores, and
#'   "Common support with calipers" widens that range by 0.2 standard
#'   deviations of the score (all cases, n - 1). So every treated case is kept,
#'   including treated cases with no comparable controls; only controls are
#'   trimmed. (The bounds are those of the last histogram MMWS draws, the
#'   treated group's.)
#' @export
common_support <- function(x, method = c("full", "overlap", "caliper"), caliper = 0.2, compat = FALSE) {
  method <- match.arg(method)
  s <- x$score; z <- x$data[[x$treatment]]
  if (is.null(s)) stop("fit the propensity model first")
  if (compat) { lo <- min(s[z == 1]); hi <- max(s[z == 1]) } else {
    lo <- max(tapply(s, z, min)); hi <- min(tapply(s, z, max)) }
  m <- if (method == "caliper") caliper * stats::sd(s) else 0
  keep <- if (method == "full") rep(TRUE, length(s)) else s >= lo - m & s <= hi + m
  x$support <- list(method = method, keep = keep, lower = lo - m, upper = hi + m, compat = compat)
  x$steps <- c(x$steps, "support")
  x
}

#' Step 4: strata on the balancing score
#'
#' MMWS's rule: sort the cases in the analysis sample by the score and fill
#' strata of ceiling(n / k) cases each (the last stratum gets the remainder).
#' Cut points can also be given directly.
#' @param x object with a balancing score.
#' @param k number of strata.
#' @param cuts optional cut points on the score (overrides `k`).
#' @export
stratify <- function(x, k = 5, cuts = NULL) {
  keep <- if (is.null(x$support)) rep(TRUE, nrow(x$data)) else x$support$keep
  s <- x$score; st <- rep(NA_integer_, length(s))
  if (is.null(cuts)) {
    n <- sum(keep); r <- rank(s[keep], ties.method = "first") - 1
    st[keep] <- as.integer(r %/% ceiling(n / k) + 1)
  } else {
    cuts <- sort(cuts); st[keep] <- findInterval(s[keep], cuts) + 1L; k <- length(cuts) + 1
  }
  x$strata <- list(stratum = st, k = k, cuts = cuts)
  x$steps <- c(x$steps, "strata")
  x
}

#' Step 5: balance within strata
#'
#' For each stratum, the mean balancing score by treatment group, the
#' difference, its standard error (Welch) and t-test (left blank when a group
#' has fewer than two cases); and MMWS's overall
#' F-statistic: the sum over strata of n0 n1 / (n0 + n1) times the squared
#' difference, divided by k, over the pooled within-group variance with
#' N - 2k degrees of freedom. Strata with nobody in one group are flagged.
#'
#' With `compat = TRUE` the per-stratum standard errors and p-values are
#' MMWS 2.4's. Its SE (found by decompiling MMWS and checked on the STAR data,
#' all five strata exact) measures each group's spread around the *other*
#' group's mean: SE^2 = sum_T (x - mean_C)^2 / ((n1 - 1) n1) +
#' sum_C (x - mean_T)^2 / ((n0 - 1) n0). This adds roughly the squared
#' difference itself to the variance, so the t-statistics are too small (the
#' test is conservative) whenever the groups differ. Its p-values are two-sided
#' normal p-values with the Abramowitz & Stegun 26.2.18 approximation.
#' @param x stratified object.
#' @param variable variable to check (default: the balancing score).
#' @param compat TRUE for MMWS 2.4's per-stratum SEs and p-values.
#' @details The printout also gives MMWS 2.4's first status light, "Status of
#' critical criterion": green when the F-test's p-value is above 0.05, red
#' otherwise (including when p can't be computed). MMWS's second light,
#' "Status of critical criteria", comes from its balance-checking tables after
#' weighting: see [balance_check()].
#' @export
balance <- function(x, variable = NULL, compat = FALSE) {
  d <- x$data; z <- d[[x$treatment]]; st <- x$strata$stratum; k <- x$strata$k
  v <- if (is.null(variable)) x$score else d[[variable]]
  rows <- list(); ssb <- 0; ssw <- 0
  for (s in seq_len(k)) {
    a <- v[st %in% s & z == 0]; b <- v[st %in% s & z == 1]
    n0 <- length(a); n1 <- length(b)
    m0 <- if (n0) mean(a) else 0; m1 <- if (n1) mean(b) else 0
    s0 <- if (n0 > 1) stats::sd(a) else 0; s1 <- if (n1 > 1) stats::sd(b) else 0
    if (n0) ssw <- ssw + sum((a - m0)^2); if (n1) ssw <- ssw + sum((b - m1)^2)
    diff <- se <- t <- p <- NA
    if (n0 && n1) {
      ssb <- ssb + n0 * n1 / (n0 + n1) * (m1 - m0)^2
      diff <- m1 - m0
      if (compat) {
        # MMWS divides by n - 1; with a single case in a group the result is
        # not a number and MMWS prints SE 0, t 0, p 1
        se2 <- if (n0 > 1 && n1 > 1) sum((b - m0)^2) / ((n1 - 1) * n1) + sum((a - m1)^2) / ((n0 - 1) * n0) else 0
        se <- sqrt(se2); t <- if (se2 > 0) diff / se else 0; p <- if (se2 > 0) .p_norm_as(t) else 1
      } else if (n0 > 1 && n1 > 1) {
        se <- sqrt(s0^2 / n0 + s1^2 / n1)
        t <- diff / se; p <- 2 * stats::pt(-abs(t), n0 + n1 - 2)
      }
    }
    rows[[s]] <- data.frame(Stratum = s, n0 = n0, Mean0 = m0, SD0 = s0, n1 = n1, Mean1 = m1, SD1 = s1,
                            Difference = diff, SE = se, t = t, p = p)
  }
  tab <- do.call(rbind, rows)
  N <- sum(!is.na(st)); df2 <- N - 2 * k
  F <- (ssb / k) / (ssw / df2)
  structure(list(table = tab, F = F, df = c(k, df2), p = stats::pf(F, k, df2, lower.tail = FALSE),
                 empty = tab$Stratum[tab$n0 == 0 | tab$n1 == 0],
                 variable = if (is.null(variable)) "the balancing score (logit of the propensity score)" else variable,
                 totals = c(n0 = sum(z[!is.na(st)] == 0), n1 = sum(z[!is.na(st)] == 1))), class = "mmws_balance")
}

#' @export
print.mmws_balance <- function(x, ...) {
  cat("Stratum-specific descriptives:", x$variable, "\n\n")
  t <- x$table; t[, c(3, 4, 6:11)] <- lapply(t[, c(3, 4, 6:11)], function(c) ifelse(is.na(c), "", .fmt4(c)))
  names(t) <- c("Stratum", "n (Z=0)", "Mean", "SD", "n (Z=1)", "Mean", "SD", "Difference", "SE", "t", "p")
  print(t, row.names = FALSE)
  cat(sprintf("\nF-statistic: %.6f   d.f. = (%d, %d)   p: %.6f\n", x$F, x$df[1], x$df[2], x$p))
  cat("It is advisable to adjust the strata so that this F-statistic is non-significant, i.e. p > 0.05.\n")
  # MMWS 2.4's first status light ("Status of critical criterion"): green iff p > 0.05; a p that
  # is not a number (an empty stratum) gives red
  cat("Status of critical criterion (MMWS's first light):",
      if (!is.na(x$p) && x$p > 0.05) "green (p > 0.05)" else "red (p <= 0.05 or not computable)", "\n")
  if (length(x$empty)) cat("\nWARNING: stratum", paste(x$empty, collapse = ", "),
                           "has no cases in one treatment group. Re-stratify (fewer strata or different cut points).\n")
  invisible(x)
}

#' Step 6: the weights
#'
#' ATE weights (as in MMWS): w = n_s Pr(Z = z) / n_zs, where n_s is the size of
#' stratum s, n_zs the number in treatment group z in stratum s and Pr(Z = z)
#' the proportion in group z in the analysis sample. ATT weights (the average
#' treatment effect on the treated): 1 for treated cases, n_1s Pr(Z = 0) /
#' (n_0s Pr(Z = 1)) for controls. ATC weights (on the controls): 1 for controls,
#' n_0s Pr(Z = 1) / (n_1s Pr(Z = 0)) for treated cases.
#' @param x stratified object.
#' @param estimand "ATE" (default; MMWS's only choice), "ATT" or "ATC".
#' @param empty what to do with cases in a stratum that has nobody in the other
#'   group: "drop" (weight 0; default) or "keep" (MMWS 2.4's behavior).
#' @export
mmws_weights <- function(x, estimand = c("ATE", "ATT", "ATC"), empty = c("drop", "keep")) {
  estimand <- match.arg(estimand); empty <- match.arg(empty)
  z <- x$data[[x$treatment]]; st <- x$strata$stratum
  inS <- !is.na(st)
  pz <- c(mean(z[inS] == 0), mean(z[inS] == 1))
  w <- rep(0, length(z))
  ns <- table(factor(st[inS], levels = seq_len(x$strata$k)))
  nzs <- table(factor(st[inS], levels = seq_len(x$strata$k)), factor(z[inS], levels = 0:1))
  for (i in which(inS)) {
    s <- st[i]; zz <- z[i] + 1
    bad <- any(nzs[s, ] == 0)
    if (bad && empty == "drop") next
    w[i] <- switch(estimand,
      ATE = ns[s] * pz[zz] / nzs[s, zz],
      ATT = if (z[i] == 1) 1 else nzs[s, 2] * pz[1] / (nzs[s, 1] * pz[2]),
      ATC = if (z[i] == 0) 1 else nzs[s, 1] * pz[2] / (nzs[s, 2] * pz[1]))
  }
  x$weights <- w; x$estimand <- estimand
  x$weight_table <- data.frame(Stratum = seq_len(x$strata$k), n0 = as.vector(nzs[, 1]),
    Weight0 = vapply(seq_len(x$strata$k), function(s) { i <- which(st == s & z == 0); if (length(i)) w[i[1]] else 0 }, 1),
    n1 = as.vector(nzs[, 2]),
    Weight1 = vapply(seq_len(x$strata$k), function(s) { i <- which(st == s & z == 1); if (length(i)) w[i[1]] else 0 }, 1))
  x$steps <- c(x$steps, "weights")
  x
}

#' Step 7: weighted estimation of the treatment effect
#'
#' Weighted least squares regression of the outcome on the treatment (and
#' optional covariates) with the MMW weights. Standard errors: "model-based"
#' treats the weights as sampling weights and assumes a constant error
#' variance, s^2 (X'WX)^-1 X'W^2 X (X'WX)^-1 with s^2 = sum(e^2)/(n - p)
#' (unweighted residuals); "robust" is the heteroskedasticity-consistent
#' sandwich (X'WX)^-1 X'W diag(e^2) W X (X'WX)^-1 (HC0).
#'
#' MMWS 2.4 uses the same two formulas but divides by n - p - 2 instead of
#' n - p, and computes p-values from the normal distribution with the
#' Abramowitz & Stegun 26.2.18 approximation. `compat = TRUE` reproduces its
#' table exactly (checked on the class's nsw data, with and without covariates).
#' @param x object with weights.
#' @param covariates optional covariates for additional covariance adjustment.
#' @param compat TRUE for MMWS 2.4's divisor and p-values.
#' @export
estimate_effect <- function(x, covariates = NULL, compat = FALSE) {
  d <- x$data; w <- x$weights; use <- w > 0
  X <- cbind(Intercept = 1, as.matrix(d[use, c(x$treatment, covariates), drop = FALSE]))
  y <- d[[x$outcome]][use]; w <- w[use]
  A <- crossprod(X, X * w); Ai <- solve(A)
  b <- drop(Ai %*% crossprod(X, w * y)); e <- drop(y - X %*% b)
  n <- nrow(X); p <- ncol(X)
  s2 <- sum(e^2) / (n - p - if (compat) 2 else 0)
  Vm <- s2 * Ai %*% crossprod(X, X * w^2) %*% Ai
  Vr <- Ai %*% crossprod(X, X * (w * e)^2) %*% Ai
  se <- sqrt(diag(Vm)); ser <- sqrt(diag(Vr))
  pv <- function(t) if (compat) .p_norm_as(t) else 2 * stats::pt(-abs(t), n - p)
  tab <- data.frame(Predictor = colnames(X), Coefficient = b, SE = se, t = b / se, p = pv(b / se),
                    RobustSE = ser, t_robust = b / ser, p_robust = pv(b / ser), row.names = NULL)
  x$estimate <- structure(list(table = tab, covariates = covariates, n = n, df = n - p), class = "mmws_estimate")
  x$steps <- c(x$steps, "estimate")
  x
}

#' @export
print.mmws_estimate <- function(x, ...) {
  cat("Weighted estimation of the treatment effect", if (length(x$covariates)) " with additional covariance adjustment", "\n\n", sep = "")
  t <- x$table; t[, -1] <- lapply(t[, -1], .fmt4)
  names(t) <- c("Predictor", "Coefficient", "Model-based SE", "t", "p", "Robust SE", "t", "p")
  print(t, row.names = FALSE)
  cat("\nModel-based SEs assume a constant error variance; robust SEs do not, but need a fairly large sample.\n")
  invisible(x)
}

#' Sensitivity analysis for omitted covariates (MMWS's table)
#'
#' For each covariate, as if it had been omitted: zeta = its coefficient in an
#' (unweighted) OLS regression of the outcome on the treatment and all the
#' covariates; lambda = the treated-minus-control difference in its mean
#' (unweighted); selection bias = zeta * lambda; adjusted effect = estimate -
#' zeta * lambda, with 95% confidence intervals from the model-based and the
#' robust standard errors. These reproduce MMWS's table exactly.
#' @param x object with an estimate.
#' @export
sensitivity <- function(x) {
  if (is.null(x$estimate)) stop("estimate the treatment effect first")
  d <- if (is.null(x$support)) x$data else x$data[x$support$keep, ]
  cv <- x$covariates; z <- d[[x$treatment]]
  X <- cbind(1, z, as.matrix(d[, cv, drop = FALSE]))
  zeta <- stats::lm.fit(X, d[[x$outcome]])$coefficients[-(1:2)]
  lambda <- vapply(cv, function(v) mean(d[[v]][z == 1]) - mean(d[[v]][z == 0]), 1)
  est <- x$estimate$table[2, ]
  adj <- est$Coefficient - zeta * lambda
  q <- stats::qnorm(0.975)
  tab <- data.frame(Covariate = cv, zeta = zeta, lambda = lambda, bias = zeta * lambda, adjusted = adj,
                    lo = adj - q * est$SE, hi = adj + q * est$SE, lo_r = adj - q * est$RobustSE, hi_r = adj + q * est$RobustSE,
                    row.names = NULL)
  structure(list(table = tab), class = "mmws_sensitivity")
}

#' @export
print.mmws_sensitivity <- function(x, ...) {
  cat("Sensitivity analysis (each covariate in turn treated as if omitted)\n\n")
  t <- x$table
  out <- data.frame(Covariate = t$Covariate, zeta = .fmt4(t$zeta), lambda = .fmt4(t$lambda), `zeta*lambda` = .fmt4(t$bias),
                    `adjusted effect` = .fmt4(t$adjusted),
                    `95% CI (model SE)` = sprintf("(%.3f, %.3f)", t$lo, t$hi),
                    test = ifelse(t$lo > 0 | t$hi < 0, "Reject the null", "Retain the null"),
                    `95% CI (robust SE)` = sprintf("(%.3f, %.3f)", t$lo_r, t$hi_r),
                    test_r = ifelse(t$lo_r > 0 | t$hi_r < 0, "Reject the null", "Retain the null"), check.names = FALSE)
  print(out, row.names = FALSE)
  cat("\nzeta: association of the covariate with the outcome; lambda: treated-minus-control difference;\n",
      "zeta*lambda: selection bias if the covariate were omitted.\n", sep = "")
  invisible(x)
}

#' Covariate balance before and after weighting
#'
#' Treated-minus-control mean differences for each covariate, unweighted and
#' with the MMW weights, also standardized by the pooled (unweighted) SD.
#' @param x object with weights.
#' @param covariates covariates to check (default: all).
#' @export
covariate_balance <- function(x, covariates = x$covariates) {
  d <- x$data; z <- d[[x$treatment]]; w <- x$weights
  rows <- lapply(covariates, function(v) {
    y <- d[[v]]; sdp <- sqrt((stats::var(y[z == 1]) + stats::var(y[z == 0])) / 2)
    u <- mean(y[z == 1]) - mean(y[z == 0])
    ww <- sum(w[z == 1] * y[z == 1]) / sum(w[z == 1]) - sum(w[z == 0] * y[z == 0]) / sum(w[z == 0])
    data.frame(Covariate = v, diff_unweighted = u, std_unweighted = u / sdp, diff_weighted = ww, std_weighted = ww / sdp)
  })
  structure(list(table = do.call(rbind, rows)), class = "mmws_covbal")
}
#' @export
print.mmws_covbal <- function(x, ...) {
  t <- x$table; t[, -1] <- lapply(t[, -1], .fmt4)
  cat("Covariate balance (treated minus control)\n\n"); print(t, row.names = FALSE); invisible(x)
}

#' @export
print.mmws <- function(x, ...) {
  d <- x$data; z <- d[[x$treatment]]
  cat("MMWS analysis: outcome", x$outcome, "| treatment", x$treatment, "|", nrow(d), "cases (",
      sum(z == 0), "with", x$treatment, "= 0,", sum(z == 1), "with", x$treatment, "= 1 )\n")
  cat("Steps done:", paste(unique(x$steps), collapse = " -> "), "\n")
  if (!is.null(x$ps)) { cat("\n"); print(x$ps) }
  if (!is.null(x$support) && x$support$method != "full")
    cat(sprintf("\nCommon support (%s): %d of %d cases kept (score between %.4f and %.4f)\n", x$support$method,
                sum(x$support$keep), length(x$support$keep), x$support$lower, x$support$upper))
  if (!is.null(x$strata)) { cat("\n"); print(balance(x)) }
  if (!is.null(x$weight_table)) {
    cat("\nMMWS table (", x$estimand, " weights)\n\n", sep = "")
    t <- x$weight_table; t$Weight0 <- .fmt4(t$Weight0); t$Weight1 <- .fmt4(t$Weight1)
    names(t) <- c("Stratum", "n (Z=0)", "Weight", "n (Z=1)", "Weight"); print(t, row.names = FALSE)
  }
  if (!is.null(x$estimate)) { cat("\n"); print(x$estimate) }
  invisible(x)
}

# Two-sided normal p-value with the Abramowitz & Stegun 26.2.18 approximation
# to the normal distribution function, as MMWS 2.4 computes it (error up to
# about 0.00025).
.p_norm_as <- function(t) {
  x <- abs(t)
  2 * 0.5 / (1 + 0.196854 * x + 0.115194 * x^2 + 0.000344 * x^3 + 0.019527 * x^4)^4
}

#' Step 5b: MMWS's balance-checking tables and its second status light
#'
#' After weighting, compares the treatment groups on the balancing score and on
#' every covariate, as MMWS's "Balance Checking Tables" button does, and gives
#' the summary of imbalanced covariates and MMWS's second status light
#' ("Status of critical criteria"): green only when no covariate is flagged.
#'
#' For the balancing score and each continuous covariate: the weighted mean
#' difference (treated minus control), the standardized bias (that difference
#' divided by the control group's standard deviation) and two t-tests from a
#' weighted regression of the covariate on the treatment, one with the
#' model-based SE s^2 (X'WX)^-1 X'W^2X (X'WX)^-1, s^2 = sum(e^2)/(n - 2) with
#' unweighted residuals, and one with the robust (HC0) SE. For each discrete
#' covariate: the weighted proportion difference and standardized bias for
#' every category (difference / sqrt(p(1 - p)), p = the category's proportion
#' among controls) and a Pearson chi-square on the table of weighted counts.
#' A covariate is flagged when |bias| > 0.2 or a test has p < 0.05; for the
#' balancing score the bias criterion is one-sided (bias > 0.2), as in MMWS.
#'
#' `compat = TRUE` reproduces MMWS 2.4's numbers and counts, slips included
#' (decompiled from `mmws24.exe` and checked against two of its runs on the
#' Project STAR data, Nov 23, 2026):
#' * the control standard deviation is centered at sum(x)/(n0 - 1) instead of
#'   the mean, and a category's p is its count / (n0 - 1); for a binary
#'   covariate both categories use the second category's p;
#' * for a covariate with more than two categories the differences are
#'   printed as control minus treated (treated minus control everywhere else);
#' * the chi-square for a covariate with more than two categories leaves out
#'   the last category's cells, and its p-value is computed as if the
#'   chi-square were a z-statistic (2(1 - Phi(chi-square)), Abramowitz & Stegun
#'   26.2.18), so it is far too small: any chi-square above 1.96 gives p < 0.05;
#' * a discrete covariate counts toward "standardized bias > 0.2" only if its
#'   first category's bias exceeds +0.2 (no absolute value), and discrete
#'   covariates never count toward the robust test;
#' * continuous covariates with p < 0.05 are counted twice in both test rows,
#'   and the balancing score is counted too, so the proportions (count / number
#'   of covariates) can exceed what they claim.
#' The light depends only on whether any count is nonzero. MMWS paints it when
#' the page opens and doesn't repaint it after the tables are computed, so the
#' light on screen can still show its old colour until the window is redrawn
#' (on Windows, switching back from Word doesn't update it; minimizing and
#' restoring MMWS does).
#' @param x object with weights (after [mmws_weights()]).
#' @param discrete names of discrete covariates (MMWS asks for each
#'   covariate's scale). Default: covariates with integer values and at most 10
#'   distinct values.
#' @param compat TRUE for MMWS 2.4's computations.
#' @export
balance_check <- function(x, discrete = NULL, compat = FALSE) {
  if (is.null(x$weights)) stop("compute the weights first (mmws_weights())")
  d <- x$data; z <- d[[x$treatment]]; w <- x$weights; keep <- w > 0
  if (is.null(discrete))
    discrete <- Filter(function(v) { u <- unique(d[[v]]); all(u == round(u)) && length(u) <= 10 }, x$covariates)
  cont <- setdiff(x$covariates, discrete)
  t1 <- keep & z == 1; c0 <- keep & z == 0
  W0 <- sum(w[c0])
  pfun <- function(t) if (compat) .p_norm_as(t) else 2 * stats::pnorm(-abs(t))
  ctrl_sd <- function(v) {
    xc <- v[c0]
    if (compat) { m <- sum(xc) / (W0 - 1); sqrt(sum((xc - m)^2) / (W0 - 1)) } else stats::sd(xc)
  }
  cont_row <- function(v, name) {
    diff <- sum(w[t1] * v[t1]) / sum(w[t1]) - sum(w[c0] * v[c0]) / sum(w[c0])
    X <- cbind(1, z[keep]); y <- v[keep]; ww <- w[keep]; n <- length(y)
    A <- crossprod(X, X * ww); Ai <- solve(A); b <- Ai %*% crossprod(X, ww * y); e <- drop(y - X %*% b)
    Vm <- sum(e^2) / (n - 2) * Ai %*% crossprod(X, X * ww^2) %*% Ai
    Vr <- Ai %*% crossprod(X, X * (ww^2 * e^2)) %*% Ai
    tm <- b[2] / sqrt(Vm[2, 2]); tr <- b[2] / sqrt(Vr[2, 2])
    data.frame(Covariate = name, Difference = diff, Bias = diff / ctrl_sd(v), t_model = tm, p_model = pfun(tm),
               t_robust = tr, p_robust = pfun(tr))
  }
  score <- cont_row(x$score, "Logit Propensity")
  ctab <- do.call(rbind, lapply(cont, function(v) cont_row(d[[v]], v)))
  drows <- lapply(discrete, function(v) {
    xv <- d[[v]]; cats <- sort(unique(xv[keep]))
    O <- rbind(vapply(cats, function(k) sum(w[c0 & xv == k]), 1), vapply(cats, function(k) sum(w[t1 & xv == k]), 1))
    E <- outer(rowSums(O), colSums(O)) / sum(O); cell <- (O - E)^2 / E
    chi <- if (compat && length(cats) > 2) sum(cell[, -length(cats)]) else sum(cell)
    p <- if (compat) .p_norm_as(chi) else stats::pchisq(chi, length(cats) - 1, lower.tail = FALSE)
    rows <- lapply(cats, function(k) {
      diff <- sum(w[t1 & xv == k]) / sum(w[t1]) - sum(w[c0 & xv == k]) / W0
      # MMWS: for a binary covariate both rows use the second category's p; with
      # more categories each has its own p, and the difference is control minus treated
      kk <- if (compat && length(cats) == 2) cats[2] else k
      if (compat && length(cats) > 2) diff <- -diff
      pc <- if (compat) sum(c0 & xv == kk) / (W0 - 1) else mean(xv[c0] == k)
      data.frame(Covariate = v, Category = k, Difference = diff, Bias = diff / sqrt(abs(pc * (1 - pc))))
    })
    tab <- do.call(rbind, rows); tab$chisq <- c(chi, rep(NA, nrow(tab) - 1)); tab$p <- c(p, rep(NA, nrow(tab) - 1))
    tab
  })
  dtab <- if (length(drows)) do.call(rbind, drows) else NULL
  # counts of imbalanced covariates (the balancing score included, as in MMWS)
  nb <- (score$Bias > 0.2) + sum(abs(ctab$Bias) > 0.2)
  nm <- (score$p_model < 0.05) + (1 + compat) * sum(ctab$p_model < 0.05)
  nr <- (score$p_robust < 0.05) + (1 + compat) * sum(ctab$p_robust < 0.05)
  for (v in discrete) {
    r <- dtab[dtab$Covariate == v, ]
    nb <- nb + if (compat) r$Bias[1] > 0.2 else any(abs(r$Bias) > 0.2)
    nm <- nm + (r$p[1] < 0.05)
    if (!compat) nr <- nr + (r$p[1] < 0.05)
  }
  k <- length(x$covariates)
  summ <- data.frame(Criterion = c("Standardized Bias > 0.2", "Imbalanced (model-based SE)", "Imbalanced (robust SE)"),
                     Number = c(nb, nm, nr), Proportion = c(nb, nm, nr) / k)
  structure(list(score = score, continuous = ctab, discrete = dtab, summary = summ, n_covariates = k,
                 light = if (nb + nm + nr == 0) "green" else "red", compat = compat), class = "mmws_balance_check")
}

#' @export
print.mmws_balance_check <- function(x, ...) {
  f <- function(t) { for (j in seq_along(t)) if (is.numeric(t[[j]]) && names(t)[j] != "Category")
    t[[j]] <- ifelse(is.na(t[[j]]), "", .fmt4(t[[j]])); t }
  cat("Balance after weighting (treated minus control)\n\nBalancing score\n")
  print(f(x$score), row.names = FALSE)
  if (!is.null(x$continuous) && nrow(x$continuous)) { cat("\nContinuous covariates\n"); print(f(x$continuous), row.names = FALSE) }
  if (!is.null(x$discrete)) { cat("\nDiscrete covariates\n"); print(f(x$discrete), row.names = FALSE) }
  cat("\nSummary (", x$n_covariates, " covariates)\n", sep = ""); s <- x$summary; s$Proportion <- .fmt4(s$Proportion)
  print(s, row.names = FALSE)
  cat("\nStatus of critical criteria (MMWS's second light):", x$light,
      if (x$light == "green") "(nothing flagged)" else "(at least one covariate flagged)", "\n")
  if (x$compat) cat("compat = TRUE: MMWS 2.4's counts, which count continuous covariates twice in the test rows and use",
                    "a p-value for the discrete chi-squares that is far too small; see ?balance_check.\n")
  invisible(x)
}

#' Backward removal of covariates ("Other covariates")
#'
#' MMWS's variable selection, as found in `mmws24.exe` (Nov 25, 2026, by
#' stopping MMWS in a debugger at its decision and reading the p-values it
#' uses). Starting from an ordinary least-squares regression of the outcome on
#' the treatment, the "important" covariates and the candidates, it removes the
#' candidate with the largest p-value, refits, and repeats until every remaining
#' candidate has p < `threshold`. The treatment and the important covariates are
#' never removed. MMWS's p-values are normal approximations to |t| (Abramowitz &
#' Stegun 26.2.18); `compat = TRUE` uses them, the default uses the t
#' distribution. In MMWS 2.4 the "logistic regression" choice gave the same
#' least-squares fit (checked with a 0/1 outcome).
#'
#' So the selection keeps the candidates related to the outcome, given the
#' treatment and the other covariates, not those related to the treatment.
#' @param x an `mmws` object from [mmws_data()].
#' @param other candidate covariates (MMWS's "Other covariates").
#' @param important covariates always kept (default: the other covariates of `x`).
#' @param threshold removal threshold for the p-value.
#' @param compat use MMWS's normal-approximation p-values.
#' @return `x` with `covariates` set to the kept ones, and `removal`, a table of
#'   the steps (removed covariate and its p-value).
#' @export
backward_removal <- function(x, other, important = setdiff(x$covariates, other), threshold = 0.05, compat = FALSE) {
  d <- x$data; keep <- other; steps <- data.frame(step = integer(), removed = character(), p = numeric())
  pas <- function(t) { t <- abs(t); 2 * (1 - (1 - 0.5 * (1 + 0.196854 * t + 0.115194 * t^2 + 0.000344 * t^3 + 0.019527 * t^4)^-4)) }
  repeat {
    if (!length(keep)) break
    X <- cbind(Intercept = 1, as.matrix(d[, c(x$treatment, important, keep), drop = FALSE]))
    f <- stats::lm.fit(X, d[[x$outcome]])
    s2 <- sum(f$residuals^2) / f$df.residual
    t <- f$coefficients / sqrt(diag(chol2inv(qr.R(f$qr)))[order(f$qr$pivot)] * s2)
    p <- if (compat) pas(t) else 2 * stats::pt(-abs(t), f$df.residual)
    pk <- p[colnames(X) %in% keep]; names(pk) <- colnames(X)[colnames(X) %in% keep]
    j <- which.max(pk)
    if (pk[j] < threshold) break
    steps <- rbind(steps, data.frame(step = nrow(steps) + 1L, removed = names(pk)[j], p = unname(pk[j])))
    keep <- setdiff(keep, names(pk)[j])
  }
  x$covariates <- c(important, keep); x$removal <- steps
  x$steps <- c(x$steps, "backward_removal")
  x
}
