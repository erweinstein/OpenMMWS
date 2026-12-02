#' Multinomial logistic regression by Newton-Raphson
#'
#' @param X design matrix with an intercept.
#' @param z treatment codes 1..K (1 is the reference category).
#' @return list with the coefficients (one column per non-reference
#'   category), their covariance matrix, the fitted probabilities and the
#'   number of iterations.
#' @noRd
.multinom <- function(X, z, maxit = 100, tol = 1e-10) {
  n <- nrow(X); p <- ncol(X); K <- max(z); J <- K - 1
  Y <- outer(z, 2:K, "==") * 1
  B <- matrix(0, p, J); ll_old <- -Inf
  for (it in seq_len(maxit)) {
    E <- exp(X %*% B); P <- E / (1 + rowSums(E))
    g <- c(crossprod(X, Y - P))
    H <- matrix(0, p * J, p * J)
    for (a in seq_len(J)) for (b in seq_len(J)) {
      wab <- P[, a] * ((a == b) - P[, b])
      H[(a - 1) * p + 1:p, (b - 1) * p + 1:p] <- crossprod(X, X * wab)
    }
    B <- B + matrix(solve(H, g), p, J)
    E <- exp(X %*% B); P <- E / (1 + rowSums(E))
    ll <- sum(log(cbind(1 - rowSums(P), P)[cbind(seq_len(n), z)]))
    if (abs(ll - ll_old) <= tol * (abs(ll) + tol)) break
    ll_old <- ll
  }
  for (a in seq_len(J)) for (b in seq_len(J)) {
    wab <- P[, a] * ((a == b) - P[, b])
    H[(a - 1) * p + 1:p, (b - 1) * p + 1:p] <- crossprod(X, X * wab)
  }
  list(coef = B, vcov = solve(H), prob = cbind(1 - rowSums(P), P), iterations = it, loglik = ll)
}

#' MMWS for a multivalued treatment
#'
#' Marginal mean weighting through stratification for a treatment with three
#' or more categories (Hong, 2012). A multinomial logistic regression of the
#' treatment on the covariates gives each case a propensity score for every
#' treatment category. For each category z, the cases are stratified on the
#' logit of their propensity score for z (blocks of ceiling(n/k) cases, as
#' MMWS forms them), and a case that received z gets the weight
#' n_s Pr(Z = z) / n_zs, where s is its stratum on that score, n_s the size of
#' the stratum, n_zs the number in it who received z and Pr(Z = z) the
#' proportion who received z. Each weighted group then has the composition of
#' the whole sample, so comparing the weighted group means estimates the
#' average effects of the categories against the reference (the first).
#'
#' Within-stratum balance for each category is MMWS's F-test of the
#' category's score between the cases that received it and the others. After
#' weighting, each covariate's weighted mean in every group is compared with
#' its mean in the analysis sample, in SD units of the analysis sample.
#'
#' @param data data frame.
#' @param outcome,treatment,covariates variable names. The treatment's
#'   categories are taken in sorted order; the first is the reference.
#' @param k number of strata for each category's score.
#' @param support "full" (every case) or "overlap": keep the cases whose score
#'   for each category lies within every group's range of that score.
#' @param adjust optional covariates for covariance adjustment in the
#'   outcome model.
#' @return an object of class `mmws_multi`: the propensity model, the strata,
#'   the weights, the balance tables and the outcome model (WLS of the outcome
#'   on indicators of the non-reference categories, with model-based and
#'   robust SEs, as [estimate_effect()]).
#' @references Hong, G. (2012). Marginal mean weighting through stratification:
#'   A generalized method for evaluating multivalued and multiple treatments
#'   with nonexperimental data. *Psychological Methods, 17*(1), 44-60.
#'   https://doi.org/10.1037/a0024918
#' @export
mmws_multi <- function(data, outcome, treatment, covariates, k = 5, support = c("full", "overlap"),
                       adjust = NULL) {
  support <- match.arg(support)
  d <- as.data.frame(data)
  d <- d[stats::complete.cases(d[, c(outcome, treatment, covariates)]), , drop = FALSE]
  lev <- sort(unique(d[[treatment]])); K <- length(lev)
  if (K < 3) stop("the treatment has ", K, " categories; use the binary steps (mmws_data() ...) for two")
  z <- match(d[[treatment]], lev)
  X <- cbind(Intercept = 1, as.matrix(d[, covariates]))
  fit <- .multinom(X, z)
  th <- stats::qlogis(fit$prob); colnames(th) <- paste0("logit_", lev)
  keep <- rep(TRUE, nrow(d))
  bounds <- NULL
  if (support == "overlap") {
    lo <- apply(th, 2, function(s) max(tapply(s, z, min))); hi <- apply(th, 2, function(s) min(tapply(s, z, max)))
    for (j in seq_len(K)) keep <- keep & th[, j] >= lo[j] & th[, j] <= hi[j]
    bounds <- data.frame(Score = colnames(th), Lower = lo, Upper = hi, row.names = NULL)
  }
  n <- sum(keep); pz <- tabulate(z[keep], K) / n
  st <- matrix(NA_integer_, nrow(d), K)
  for (j in seq_len(K)) {
    r <- rank(th[keep, j], ties.method = "first") - 1
    st[keep, j] <- as.integer(r %/% ceiling(n / k) + 1)
  }
  w <- rep(0, nrow(d)); wt <- list(); bal <- list(); empty <- 0L
  for (j in seq_len(K)) {
    s <- st[, j]; ns <- tabulate(s[keep], k); nzs <- tabulate(s[keep & z == j], k)
    i <- which(keep & z == j); w[i] <- ns[s[i]] * pz[j] / nzs[s[i]]
    empty <- empty + sum(nzs == 0 & ns > 0)
    wt[[j]] <- data.frame(Category = lev[j], Stratum = seq_len(k), n = ns, n_z = nzs,
                          Weight = ifelse(nzs > 0, ns * pz[j] / pmax(nzs, 1), NA))
    # MMWS's F-test of this category's score: those who received it against the others
    v <- th[keep, j]; g <- z[keep] == j; sk <- s[keep]
    ssb <- 0; ssw <- 0
    for (q in seq_len(k)) {
      a <- v[sk == q & !g]; b <- v[sk == q & g]
      if (length(a) && length(b)) ssb <- ssb + length(a) * length(b) / (length(a) + length(b)) * (mean(b) - mean(a))^2
      if (length(a)) ssw <- ssw + sum((a - mean(a))^2)
      if (length(b)) ssw <- ssw + sum((b - mean(b))^2)
    }
    df2 <- n - 2 * k; Fs <- (ssb / k) / (ssw / df2)
    bal[[j]] <- data.frame(Category = lev[j], F = Fs, df1 = k, df2 = df2, p = stats::pf(Fs, k, df2, lower.tail = FALSE))
  }
  # balance after weighting: each group's weighted mean against the analysis sample's mean
  cb <- do.call(rbind, lapply(covariates, function(v) {
    xv <- d[[v]][keep]; m <- mean(xv); sdv <- stats::sd(xv)
    wm <- vapply(seq_len(K), function(j) { i <- keep & z == j; sum(w[i] * d[[v]][i]) / sum(w[i]) }, 1)
    um <- vapply(seq_len(K), function(j) mean(d[[v]][keep & z == j]), 1)
    data.frame(Covariate = v, Mean = m, SD = sdv, MaxDiffBefore = max(abs(um - m)) / sdv,
               MaxDiffAfter = max(abs(wm - m)) / sdv, t(stats::setNames(wm, paste0("Weighted_", lev))), row.names = NULL)
  }))
  # outcome model
  use <- w > 0
  D <- outer(z[use], 2:K, "==") * 1; colnames(D) <- paste0(treatment, "=", lev[-1])
  Xo <- cbind(Intercept = 1, D, as.matrix(d[use, adjust, drop = FALSE]))
  y <- d[[outcome]][use]; wu <- w[use]
  Ai <- solve(crossprod(Xo, Xo * wu)); b <- drop(Ai %*% crossprod(Xo, wu * y)); e <- drop(y - Xo %*% b)
  nn <- nrow(Xo); p <- ncol(Xo)
  Vm <- sum(e^2) / (nn - p) * Ai %*% crossprod(Xo, Xo * wu^2) %*% Ai
  Vr <- Ai %*% crossprod(Xo, Xo * (wu * e)^2) %*% Ai
  se <- sqrt(diag(Vm)); ser <- sqrt(diag(Vr))
  pv <- function(t) 2 * stats::pt(-abs(t), nn - p)
  est <- data.frame(Predictor = colnames(Xo), Coefficient = b, SE = se, t = b / se, p = pv(b / se),
                    RobustSE = ser, t_robust = b / ser, p_robust = pv(b / ser), row.names = NULL)
  ps <- data.frame(Category = rep(lev[-1], each = ncol(X)), Predictor = rep(colnames(X), K - 1),
                   Coefficient = c(fit$coef), SE = sqrt(diag(fit$vcov)), row.names = NULL)
  ps$z <- ps$Coefficient / ps$SE; ps$p <- 2 * stats::pnorm(-abs(ps$z))
  structure(list(levels = lev, propensity = ps, loglik = fit$loglik, iterations = fit$iterations,
                 score = th, keep = keep, bounds = bounds, strata = st, k = k, weights = w,
                 weight_table = do.call(rbind, wt), balance = do.call(rbind, bal), empty_cells = empty,
                 covariate_balance = cb, estimate = est, n = nn, df = nn - p, data = d,
                 outcome = outcome, treatment = treatment, covariates = covariates),
            class = "mmws_multi")
}

#' @export
print.mmws_multi <- function(x, ...) {
  f4 <- function(t) { t[] <- lapply(t, function(v) if (is.numeric(v) && !all(v == round(v), na.rm = TRUE)) formatC(v, format = "f", digits = 4) else v); t }
  cat("MMWS for a multivalued treatment (", x$treatment, ": ", paste(x$levels, collapse = ", "),
      "; reference ", x$levels[1], ")\n\nMultinomial propensity model (", x$iterations, " iterations)\n\n", sep = "")
  print(f4(x$propensity), row.names = FALSE)
  cat("\nCases in the analysis:", sum(x$keep), "of", length(x$keep), "\n\nBalance of each category's score within its strata\n\n")
  print(f4(x$balance), row.names = FALSE)
  if (x$empty_cells > 0) cat("\n", x$empty_cells, " strata have nobody who received their category.\n", sep = "")
  cat("\nWeights\n\n"); print(f4(x$weight_table), row.names = FALSE)
  cat("\nCovariate balance (largest difference of a group mean from the sample mean, in SDs)\n\n")
  print(f4(x$covariate_balance), row.names = FALSE)
  cat("\nTreatment effects (weighted least squares; t on ", x$df, " d.f.; robust SEs: HC0)\n\n", sep = "")
  print(f4(x$estimate), row.names = FALSE)
  invisible(x)
}

#' Multiple imputation with a multivalued treatment
#'
#' As [mmws_impute()], for a treatment with three or more categories: the
#' missing values of the outcome and the covariates are imputed `m` times from
#' a multivariate normal model that includes indicators of the treatment
#' categories, [mmws_multi()] is run on each completed data set, and each
#' category's effect is pooled with Rubin's rules (separately for the
#' model-based and the robust standard errors).
#' @inheritParams mmws_multi
#' @param m number of imputations.
#' @param seed random seed (for reproducible imputations).
#' @return an object of class `mmws_mi`, as [mmws_impute()] returns.
#' @export
mmws_multi_impute <- function(data, outcome, treatment, covariates, m = 5, k = 5,
                              support = c("full", "overlap"), adjust = NULL, seed = NULL) {
  support <- match.arg(support)
  if (!is.null(seed)) set.seed(seed)
  d <- as.data.frame(data)
  d <- d[!is.na(d[[outcome]]) & !is.na(d[[treatment]]), , drop = FALSE]
  lev <- sort(unique(d[[treatment]]))
  if (length(lev) < 3) stop("the treatment has ", length(lev), " categories; use mmws_impute() for two")
  D <- outer(d[[treatment]], lev[-1], "==") * 1
  Y <- cbind(as.matrix(d[, outcome, drop = FALSE]), D, as.matrix(d[, covariates]))
  storage.mode(Y) <- "double"
  vars <- c(outcome, paste0(treatment, "=", lev[-1]), covariates)
  nmiss <- stats::setNames(colSums(is.na(Y)), vars)
  em <- .em_mvn(Y)
  res <- vector("list", m); comp <- vector("list", m)
  for (i in seq_len(m)) {
    Yi <- .impute_once(Y, em$mu, em$S)
    di <- d; di[, c(outcome, covariates)] <- Yi[, c(1, ncol(D) + 1 + seq_along(covariates))]
    comp[[i]] <- di
    res[[i]] <- mmws_multi(di, outcome, treatment, covariates, k = k, support = support, adjust = adjust)$estimate
  }
  out <- .pool_mi(res, m)
  out$missing <- nmiss[nmiss > 0]; out$em_iterations <- em$iterations; out$completed <- comp
  class(out) <- "mmws_mi"
  out
}
