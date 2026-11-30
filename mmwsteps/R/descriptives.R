# MMWS's descriptive tables (imputation page and common-support page).
# Formulas found Nov 24, 2026 by running MMWS 2.4 under Wine on made-up data and
# reading mmws24.exe; checked against its printed output (tests/testthat/test-descriptives.R).

.is_discrete <- function(d, v) { u <- unique(d[[v]][!is.na(d[[v]])]); all(u == round(u)) && length(u) <= 10 }

#' MMWS's "Show Descriptives" table
#'
#' N, minimum, maximum, mean and standard deviation (n - 1) of the outcome,
#' the treatment and each covariate, as MMWS prints them before any imputation
#' ("Original Descriptive Statistics").
#' @param x an `mmws` object from [mmws_data()].
#' @export
descriptives <- function(x) {
  d <- x$data; vars <- c(x$outcome, x$treatment, x$covariates)
  tab <- do.call(rbind, lapply(vars, function(v) {
    u <- d[[v]][!is.na(d[[v]])]
    data.frame(Variable = v, N = length(u), Minimum = min(u), Maximum = max(u), Mean = mean(u), SD = stats::sd(u))
  }))
  structure(list(table = tab, title = "Original Descriptive Statistics"), class = "mmws_table")
}

#' MMWS's "Show Bivariate Stats": treated-control differences before weighting
#'
#' Continuous covariates: each group's mean and SD, the difference (treated
#' minus control), Welch's standard error sqrt(s1^2/n1 + s0^2/n0), t and a
#' two-sided p-value. MMWS takes that p from a t distribution on n1 + n0 - 2
#' d.f. (`compat = TRUE`), which doesn't go with Welch's SE; the default uses
#' Welch's d.f. Discrete covariates: for each category, the
#' proportion of that category's cases that are treated and that are controls
#' (row proportions, as MMWS prints them), with Pearson's chi-square for the
#' covariate-by-treatment table. MMWS's p-value for that chi-square is the
#' Wilson-Hilferty approximation (the chi-square's cube root taken as normal),
#' as in HLM; `compat = FALSE` gives the exact chi-square p-value.
#' @param x an `mmws` object.
#' @param discrete names of discrete covariates (default: integer values with
#'   at most 10 distinct values).
#' @param compat TRUE for MMWS's p-values (t on n1 + n0 - 2 d.f.;
#'   Wilson-Hilferty for the chi-square).
#' @export
bivariate <- function(x, discrete = NULL, compat = FALSE) {
  d <- x$data; z <- d[[x$treatment]]
  if (is.null(discrete)) discrete <- Filter(function(v) .is_discrete(d, v), x$covariates)
  cont <- setdiff(x$covariates, discrete)
  ctab <- do.call(rbind, lapply(cont, function(v) {
    a <- d[[v]][z == 1]; b <- d[[v]][z == 0]; a <- a[!is.na(a)]; b <- b[!is.na(b)]
    se <- sqrt(stats::var(a) / length(a) + stats::var(b) / length(b)); diff <- mean(a) - mean(b)
    n1 <- length(a); n0 <- length(b); v1 <- stats::var(a) / n1; v0 <- stats::var(b) / n0
    df <- if (compat) n1 + n0 - 2 else (v1 + v0)^2 / (v1^2 / (n1 - 1) + v0^2 / (n0 - 1))
    data.frame(Covariate = v, MeanT = mean(a), SDT = stats::sd(a), MeanC = mean(b), SDC = stats::sd(b),
               Difference = diff, SE = se, t = diff / se, p = 2 * stats::pt(-abs(diff / se), df))
  }))
  dtab <- do.call(rbind, lapply(discrete, function(v) {
    xv <- d[[v]]; ok <- !is.na(xv); cats <- sort(unique(xv[ok]))
    O <- table(factor(xv[ok], cats), z[ok]); E <- outer(rowSums(O), colSums(O)) / sum(O)
    chi <- sum((O - E)^2 / E); k <- length(cats) - 1
    p <- if (compat) .p_chisq_wh(chi, k) else stats::pchisq(chi, k, lower.tail = FALSE)
    data.frame(Covariate = v, Category = cats, PropTreated = O[, "1"] / rowSums(O),
               PropControl = O[, "0"] / rowSums(O), chisq = c(chi, rep(NA, k)), p = c(p, rep(NA, k)))
  }))
  structure(list(continuous = ctab, discrete = dtab, title = "Between-treatment group differences"),
            class = "mmws_bivariate")
}

# Wilson-Hilferty: z = ((x/k)^(1/3) - (1 - 2/(9k))) / sqrt(2/(9k)), upper tail with A&S 26.2.18
.p_chisq_wh <- function(x, k) {
  zz <- ((x / k)^(1 / 3) - (1 - 2 / (9 * k))) / sqrt(2 / (9 * k))
  p2 <- .p_norm_as(zz)                       # two-sided for |z|
  ifelse(zz >= 0, p2 / 2, 1 - p2 / 2)
}

#' MMWS's "Tolerance Table"
#'
#' For each covariate, R^2 from the least-squares regression of that covariate
#' (with an intercept) on all the other covariates, and the tolerance 1 - R^2.
#' @param x an `mmws` object.
#' @export
tolerance <- function(x) {
  d <- x$data[stats::complete.cases(x$data[x$covariates]), x$covariates, drop = FALSE]
  tab <- do.call(rbind, lapply(x$covariates, function(v) {
    X <- cbind(1, as.matrix(d[setdiff(x$covariates, v)])); y <- d[[v]]
    e <- stats::lm.fit(X, y)$residuals; r2 <- 1 - sum(e^2) / sum((y - mean(y))^2)
    data.frame(Covariate = v, R2 = r2, Tolerance = 1 - r2)
  }))
  structure(list(table = tab, title = "Tolerance values for each covariate"), class = "mmws_table")
}

#' MMWS's "Relative Descriptives": covariates in the full data and in the common-support sample
#'
#' n, mean and SD of each covariate for all cases and, after [common_support()],
#' for the cases kept. MMWS divides the kept cases' sum of squares by the
#' **full** sample's n - 1, which understates their SD (`compat = TRUE`); the
#' default uses the kept cases' own n - 1.
#' @param x an `mmws` object.
#' @param compat TRUE for MMWS's SD.
#' @export
relative_descriptives <- function(x, compat = FALSE) {
  d <- x$data; N <- nrow(d)
  keep <- if (is.null(x$support)) rep(TRUE, N) else x$support$keep
  tab <- do.call(rbind, lapply(x$covariates, function(v) {
    u <- d[[v]]; k <- u[keep]; ss <- sum((k - mean(k))^2)
    data.frame(Covariate = v, n = N, Mean = mean(u), SD = stats::sd(u), n_cs = length(k), Mean_cs = mean(k),
               SD_cs = sqrt(ss / ((if (compat) N else length(k)) - 1)))
  }))
  if (all(keep)) tab <- tab[, 1:4]
  structure(list(table = tab, title = if (all(keep)) "Descriptive Statistics For Full Data" else
    "Descriptive Statistics For Full Data And Common Support"), class = "mmws_table")
}

#' @export
print.mmws_table <- function(x, ...) {
  t <- x$table; for (j in seq_along(t)) if (is.numeric(t[[j]]) && !names(t)[j] %in% c("N", "n", "n_cs")) t[[j]] <- .fmt4(t[[j]])
  cat(x$title, "\n\n"); print(t, row.names = FALSE); invisible(x)
}

#' @export
print.mmws_bivariate <- function(x, ...) {
  f <- function(t) { for (j in seq_along(t)) if (is.numeric(t[[j]]) && names(t)[j] != "Category")
    t[[j]] <- ifelse(is.na(t[[j]]), "", .fmt4(t[[j]])); t }
  cat("Between-treatment group difference in continuous covariates\n\n"); if (!is.null(x$continuous)) print(f(x$continuous), row.names = FALSE)
  cat("\nBetween-treatment group difference in discrete covariates\n\n"); if (!is.null(x$discrete)) print(f(x$discrete), row.names = FALSE)
  invisible(x)
}
