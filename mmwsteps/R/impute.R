# Multiple imputation of missing covariates (MMWS's "Impute" step), and the
# MMWS analysis repeated on each completed data set, pooled by Rubin's rules.
#
# Imputation model: multivariate normal for all the variables in the analysis
# (outcome, treatment and covariates), as in MMWS (whose EM algorithm is for a
# multivariate normal model). Parameters are estimated by EM; each imputation
# draws the mean and covariance from their approximate posterior and then the
# missing values from their conditional normal distribution (data augmentation,
# Schafer 1997). Imputed values are not rounded, as in MMWS.

.em_mvn <- function(Y, maxit = 1000, tol = 1e-8) {
  n <- nrow(Y); p <- ncol(Y)
  mu <- colMeans(Y, na.rm = TRUE)
  S <- stats::cov(Y, use = "pairwise.complete.obs"); S[is.na(S)] <- 0
  diag(S) <- pmax(diag(S), 1e-8)
  pat <- apply(is.na(Y), 1, paste, collapse = "")
  groups <- split(seq_len(n), pat)
  for (it in seq_len(maxit)) {
    T1 <- numeric(p); T2 <- matrix(0, p, p)
    for (g in groups) {
      m <- is.na(Y[g[1], ]); o <- !m
      Yg <- Y[g, , drop = FALSE]
      if (!any(m)) { T1 <- T1 + colSums(Yg); T2 <- T2 + crossprod(Yg); next }
      B <- S[m, o, drop = FALSE] %*% solve(S[o, o, drop = FALSE])
      Cm <- S[m, m, drop = FALSE] - B %*% S[o, m, drop = FALSE]
      Yh <- Yg
      Yh[, m] <- sweep(sweep(Yg[, o, drop = FALSE], 2, mu[o]) %*% t(B), 2, mu[m], "+")
      T1 <- T1 + colSums(Yh); T2 <- T2 + crossprod(Yh)
      T2[m, m] <- T2[m, m] + length(g) * Cm
    }
    mu_new <- T1 / n; S_new <- T2 / n - tcrossprod(mu_new)
    ch <- max(abs(mu_new - mu), abs(S_new - S))
    mu <- mu_new; S <- S_new
    if (ch < tol) break
  }
  list(mu = mu, S = S, iterations = it)
}

.impute_once <- function(Y, mu, S) {
  n <- nrow(Y); p <- ncol(Y)
  # draw parameters: S ~ inverse Wishart(n - 1, n S), mu | S ~ N(mean, S/n)
  W <- stats::rWishart(1, n - 1, solve(n * S))[, , 1]
  Sd <- solve(W); mud <- mu + drop(t(chol(Sd / n)) %*% stats::rnorm(p))
  out <- Y
  for (i in which(rowSums(is.na(Y)) > 0)) {
    m <- is.na(Y[i, ]); o <- !m
    if (all(m)) { out[i, ] <- mud + drop(t(chol(Sd)) %*% stats::rnorm(p)); next }
    B <- Sd[m, o, drop = FALSE] %*% solve(Sd[o, o, drop = FALSE])
    cm <- mud[m] + B %*% (Y[i, o] - mud[o])
    Cm <- Sd[m, m, drop = FALSE] - B %*% Sd[o, m, drop = FALSE]
    out[i, m] <- drop(cm) + drop(t(chol(Cm + diag(1e-12, sum(m)))) %*% stats::rnorm(sum(m)))
  }
  out
}

#' Multiple imputation and pooled MMWS analysis
#'
#' Imputes the missing values in the outcome, treatment and covariates `m`
#' times, runs the MMWS steps on each completed data set and pools the
#' treatment effect with Rubin's rules (separately for the model-based and the
#' robust standard errors).
#' @param data data frame with missing values.
#' @param outcome,treatment,covariates as in [mmws_data()]. Cases missing the
#'   outcome or the treatment are dropped before imputation.
#' @param m number of imputations.
#' @param k number of strata.
#' @param support common-support method (see [common_support()]).
#' @param adjust optional covariates for covariance adjustment in the outcome model.
#' @param estimand "ATE" (default), "ATT" or "ATC" (see [mmws_weights()]).
#' @param seed random seed (for reproducible imputations).
#' @return a list with the pooled table, the per-imputation estimates and the
#'   completed data sets.
#' @export
mmws_impute <- function(data, outcome, treatment, covariates, m = 5, k = 5, support = "full",
                        adjust = NULL, estimand = c("ATE", "ATT", "ATC"), seed = NULL) {
  estimand <- match.arg(estimand)
  if (!is.null(seed)) set.seed(seed)
  d <- as.data.frame(data)
  d <- d[!is.na(d[[outcome]]) & !is.na(d[[treatment]]), , drop = FALSE]
  vars <- c(outcome, treatment, covariates)
  Y <- as.matrix(d[, vars]); storage.mode(Y) <- "double"
  nmiss <- colSums(is.na(Y))
  em <- .em_mvn(Y)
  res <- vector("list", m); comp <- vector("list", m)
  for (i in seq_len(m)) {
    Yi <- .impute_once(Y, em$mu, em$S)
    di <- d; di[, vars] <- Yi; comp[[i]] <- di
    x <- suppressMessages(mmws_data(di, outcome, treatment, covariates)) |> propensity() |>
      common_support(support) |> stratify(k) |> mmws_weights(estimand) |> estimate_effect(adjust)
    res[[i]] <- x$estimate$table
  }
  out <- .pool_mi(res, m)
  out$missing <- nmiss[nmiss > 0]; out$em_iterations <- em$iterations; out$completed <- comp
  class(out) <- "mmws_mi"
  out
}

#' Rubin's rules for each coefficient of a list of estimate tables
#' (columns Predictor, Coefficient, SE, RobustSE).
#' @noRd
.pool_mi <- function(res, m) {
  est <- t(sapply(res, function(t) t$Coefficient)); colnames(est) <- res[[1]]$Predictor
  pool <- function(se_col) {
    U <- colMeans(t(sapply(res, function(t) t[[se_col]]^2)))
    Q <- colMeans(est); B <- apply(est, 2, stats::var)
    Tt <- U + (1 + 1 / m) * B
    r <- (1 + 1 / m) * B / U
    df <- (m - 1) * (1 + 1 / r)^2
    data.frame(Predictor = colnames(est), Coefficient = Q, SE = sqrt(Tt), t = Q / sqrt(Tt),
               df = df, p = 2 * stats::pt(-abs(Q / sqrt(Tt)), df), FMI = (r + 2 / (df + 3)) / (r + 1), row.names = NULL)
  }
  list(model_based = pool("SE"), robust = pool("RobustSE"), estimates = est, m = m)
}

#' @export
print.mmws_mi <- function(x, ...) {
  cat("Multiple imputation:", x$m, "imputations. Missing values imputed:\n")
  print(x$missing)
  for (nm in c("model_based", "robust")) {
    cat("\nPooled estimates (Rubin's rules), ", if (nm == "model_based") "model-based SEs" else "robust SEs", "\n\n", sep = "")
    t <- x[[nm]]; t[, -1] <- lapply(t[, -1], function(z) formatC(z, format = "f", digits = 4))
    print(t, row.names = FALSE)
  }
  cat("\nFMI = fraction of missing information.\n")
  invisible(x)
}

#' Will MMWS's imputation stop with "Unable to impute"?
#'
#' MMWS 2.4 starts its imputation by regressing each incomplete continuous
#' variable on the other variables in the analysis, using the cases where that
#' variable is observed (found in `mmws24.exe`, Nov 25, 2026, by reading the
#' matrix MMWS builds just before its "Unable to impute" check). A categorical
#' variable with missing values enters that regression as one indicator per
#' observed category, so a missing value acts as its own (reference) category;
#' a complete categorical variable enters with one category left out. When two
#' incomplete categorical variables are missing in exactly the same cases, their
#' indicators add up to the same column, and when an incomplete categorical
#' variable is missing only where the continuous variable is missing, its
#' indicators add up to the intercept. Either way the matrix is singular, and
#' whether MMWS stops is then decided by rounding (on made-up data it stopped
#' with 3, 10 or 20 such cases and not with 5 or 30). `mmws_impute_check()`
#' builds the same regressions and reports the ones that are rank deficient.
#'
#' @param data data frame with missing values.
#' @param outcome,treatment,covariates as in [mmws_data()].
#' @param discrete covariates MMWS treats as categorical. By default those
#'   with two observed values (MMWS reads 0/1 variables as dichotomous).
#' @return a data frame with one row per incomplete continuous variable: cases
#'   used, columns in the regression, its rank, and whether it is deficient;
#'   printed with an explanation.
#' @examples
#' set.seed(1); n <- 200
#' d <- data.frame(y = rnorm(n), z = rbinom(n, 1, 0.5), b1 = rbinom(n, 1, 0.5),
#'                 b2 = rbinom(n, 1, 0.3), c1 = rnorm(n))
#' d$b1[1:4] <- NA; d$b2[1:4] <- NA; d$c1[10:30] <- NA
#' mmws_impute_check(d, "y", "z", c("b1", "b2", "c1"))
#' @export
mmws_impute_check <- function(data, outcome, treatment, covariates, discrete = NULL) {
  d <- as.data.frame(data); vars <- c(outcome, treatment, covariates)
  if (is.null(discrete)) discrete <- covariates[vapply(covariates, function(v) length(unique(stats::na.omit(d[[v]]))) == 2, TRUE)]
  incomplete <- vars[colSums(is.na(d[, vars, drop = FALSE])) > 0]
  targets <- setdiff(incomplete, discrete)
  cols <- list(`(Intercept)` = rep(1, nrow(d))); notes <- character()
  for (v in setdiff(vars, targets)) {
    x <- d[[v]]
    if (v %in% discrete) {
      lev <- sort(unique(stats::na.omit(x)))
      use <- if (anyNA(x)) lev else lev[-1]                # missing = reference category
      for (l in use) cols[[paste0(v, "=", l)]] <- as.numeric(!is.na(x) & x == l)
    } else cols[[v]] <- x
  }
  X <- do.call(cbind, cols)
  out <- do.call(rbind, lapply(targets, function(t) {
    obs <- !is.na(d[[t]]) & stats::complete.cases(X)
    r <- qr(X[obs, , drop = FALSE])$rank
    data.frame(variable = t, cases = sum(obs), columns = ncol(X), rank = r, deficient = r < ncol(X))
  }))
  if (is.null(out)) out <- data.frame(variable = character(), cases = integer(), columns = integer(), rank = integer(), deficient = logical())
  same <- character()
  inc_d <- intersect(incomplete, discrete)
  if (length(inc_d) > 1) for (i in 1:(length(inc_d) - 1)) for (j in (i + 1):length(inc_d))
    if (identical(is.na(d[[inc_d[i]]]), is.na(d[[inc_d[j]]]))) same <- c(same, paste(inc_d[i], "and", inc_d[j]))
  attr(out, "same_pattern") <- same
  class(out) <- c("mmws_impute_check", "data.frame")
  out
}

#' @export
print.mmws_impute_check <- function(x, ...) {
  cat("MMWS's starting regressions for its imputation\n\n")
  print(as.data.frame(unclass(x)[c("variable", "cases", "columns", "rank", "deficient")]), row.names = FALSE)
  same <- attr(x, "same_pattern")
  if (length(same)) cat("\nCategorical covariates missing in exactly the same cases:", paste(same, collapse = "; "), "\n")
  if (any(x$deficient))
    cat("\nAt least one regression is rank deficient, so MMWS may stop with \"Unable to impute\"",
        "\n(whether it does depends on rounding). Impute outside MMWS, e.g. with mmws_impute().\n")
  else cat("\nNo rank deficiency: this cause of \"Unable to impute\" doesn't apply.\n")
  invisible(x)
}
