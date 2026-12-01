set.seed(1)
n <- 600
d <- data.frame(x1 = rnorm(n), x2 = rbinom(n, 1, 0.4))
d$z <- rbinom(n, 1, plogis(-0.3 + 0.8 * d$x1 + 0.5 * d$x2))
d$y <- 2 + 1.5 * d$z + d$x1 + 0.5 * d$x2 + rnorm(n)

test_that("propensity model is the ML logit", {
  x <- mmws_data(d, "y", "z", c("x1", "x2")) |> propensity()
  g <- glm(z ~ x1 + x2, binomial, d)
  expect_equal(unname(x$ps$table$Coefficient), unname(coef(g)), tolerance = 1e-8)
  expect_equal(x$score, unname(predict(g)), tolerance = 1e-8)
})

test_that("strata follow MMWS's blocks of ceiling(n/k)", {
  x <- mmws_data(d, "y", "z", c("x1", "x2")) |> propensity() |> stratify(7)
  expect_equal(as.vector(table(x$strata$stratum)), c(rep(86, 6), 84))
})

test_that("weights are n_s Pr(Z=z) / n_zs and sum to group sizes", {
  x <- mmws_data(d, "y", "z", c("x1", "x2")) |> propensity() |> stratify(5) |> mmws_weights()
  s <- x$strata$stratum; z <- d$z
  w <- ave(rep(1, n), s, FUN = length) * ifelse(z == 1, mean(z), 1 - mean(z)) / ave(rep(1, n), s, z, FUN = length)
  expect_equal(x$weights, w)
  expect_equal(sum(x$weights[z == 1]), sum(z == 1))
})

test_that("ATT and ATC weights reweight one group to the other's strata", {
  x <- mmws_data(d, "y", "z", c("x1", "x2")) |> propensity() |> stratify(5)
  s <- x$strata$stratum; z <- d$z
  n0s <- as.vector(tapply(z == 0, s, sum))[s]; n1s <- as.vector(tapply(z == 1, s, sum))[s]
  att <- mmws_weights(x, "ATT")$weights; atc <- mmws_weights(x, "ATC")$weights
  expect_equal(att[z == 1], rep(1, sum(z == 1)))
  expect_equal(atc[z == 0], rep(1, sum(z == 0)))
  expect_equal(unname(atc[z == 1]), unname((n0s * mean(z) / (n1s * (1 - mean(z))))[z == 1]))
  # the weighted treated cases have the controls' distribution over strata, scaled to the treated total
  expect_equal(unname(tapply(atc * (z == 1), s, sum)), unname(tapply(z == 0, s, sum)) * mean(z) / (1 - mean(z)))
  expect_equal(sum(atc[z == 1]), sum(z == 1))
})

test_that("balance F-statistic is MMWS's formula", {
  x <- mmws_data(d, "y", "z", c("x1", "x2")) |> propensity() |> stratify(5)
  b <- balance(x); s <- x$strata$stratum; v <- x$score
  ssb <- sum(sapply(1:5, function(k) { a <- v[s == k & d$z == 0]; c <- v[s == k & d$z == 1]
    length(a) * length(c) / (length(a) + length(c)) * (mean(c) - mean(a))^2 }))
  ssw <- sum(tapply(v, list(s, d$z), function(u) sum((u - mean(u))^2)))
  expect_equal(b$F, (ssb / 5) / (ssw / (n - 10)))
})

test_that("weighted estimate equals the weighted difference in means", {
  x <- mmws_data(d, "y", "z", c("x1", "x2")) |> propensity() |> stratify(5) |> mmws_weights() |> estimate_effect()
  w <- x$weights
  dm <- weighted.mean(d$y[d$z == 1], w[d$z == 1]) - weighted.mean(d$y[d$z == 0], w[d$z == 0])
  expect_equal(x$estimate$table$Coefficient[2], dm)
})

test_that("sensitivity analysis: zeta from OLS with all covariates, lambda = raw difference", {
  x <- mmws_data(d, "y", "z", c("x1", "x2")) |> propensity() |> stratify(5) |> mmws_weights() |> estimate_effect()
  s <- sensitivity(x)$table
  expect_equal(s$zeta, unname(coef(lm(y ~ z + x1 + x2, d))[3:4]))
  expect_equal(s$lambda, c(mean(d$x1[d$z == 1]) - mean(d$x1[d$z == 0]), mean(d$x2[d$z == 1]) - mean(d$x2[d$z == 0])))
})

test_that("non-binary treatment is refused", {
  d2 <- d; d2$z[1] <- 2
  expect_error(mmws_data(d2, "y", "z", "x1"), "0/1")
})

test_that("multiple imputation recovers the complete-data estimate approximately", {
  d2 <- d; set.seed(2); d2$x1[sample(n, 60)] <- NA
  full <- mmws_data(d, "y", "z", c("x1", "x2")) |> propensity() |> stratify(5) |> mmws_weights() |> estimate_effect()
  mi <- mmws_impute(d2, "y", "z", c("x1", "x2"), m = 5, k = 5, seed = 3)
  expect_equal(mi$model_based$Coefficient[2], full$estimate$table$Coefficient[2], tolerance = 0.1)
  expect_true(all(mi$model_based$FMI >= 0 & mi$model_based$FMI <= 1))
  expect_equal(unname(mi$missing), 60)
})

test_that("compat = TRUE reproduces MMWS 2.4's outcome-model SEs (nsw, saved MMWS weights)", {
  s <- read.csv(system.file("extdata", "nsw_mmws.csv", package = "mmwsteps"))
  cv <- c("age", "education", "black", "hispanic", "married", "nodegree", "re75", "re74")
  x <- mmws_data(s, "re78", "treat", cv); x$weights <- s$mmws_wgt
  e <- estimate_effect(x, compat = TRUE)$estimate$table
  expect_equal(round(e$Coefficient, 4), c(8380.6227, -103.4367))
  expect_equal(round(e$SE, 4), c(99.1854, 1822.0687))
  expect_equal(round(e$RobustSE, 4), c(98.4443, 1642.1914))
  e <- estimate_effect(x, cv, compat = TRUE)$estimate$table
  expect_equal(round(e$SE[1:3], 4), c(730.8720, 1555.7699, 9.1571))
  expect_equal(round(e$RobustSE[1:3], 4), c(883.4724, 2032.0252, 8.7529))
  expect_equal(round(e$SE[10], 4), 0.0206); expect_equal(round(e$RobustSE[10], 4), 0.0313)
})

test_that("compat = TRUE reproduces MMWS 2.4's per-stratum t-tests (STAR)", {
  s <- read.csv(system.file("extdata", "star_mmws.csv", package = "mmwsteps"))
  x <- mmws_data(s, "g1tmathss", "D", "eta"); x$score <- s$eta; x$strata <- list(stratum = s$stratum, k = 5)
  b <- balance(x, compat = TRUE)$table
  expect_equal(round(b$SE, 4), c(0.0510, 0.0221, 0.0209, 0.0544, 0.3338))
  expect_equal(round(b$t, 4), c(0.9477, -0.0779, 0.3445, -0.1932, 1.0442))
  expect_equal(round(b$p, 4), c(0.3437, 0.9384, 0.7302, 0.8471, 0.2969))
  expect_equal(round(balance(x)$F, 6), 1.156851)
})

test_that("guided mode follows MMWS's steps", {
  answers <- list("y", "z", FALSE, c("x1", "x2"), "Full range (keep everyone)", 3, FALSE, 5, TRUE, FALSE, TRUE)
  i <- 0; ask <- function(...) { i <<- i + 1; answers[[i]] }
  out <- capture.output(g <- mmws_guide(d, ask))
  ref <- mmws_data(d, "y", "z", c("x1", "x2")) |> propensity() |> stratify(5) |> mmws_weights() |> estimate_effect()
  expect_equal(g$estimate$table$Coefficient, ref$estimate$table$Coefficient)
  expect_true(any(grepl("F-statistic", out)))
  expect_true(any(grepl("Sensitivity", out)))
})

test_that("balance_check gives the balance tables and the second light", {
  set.seed(11); n <- 600
  sim <- data.frame(x1 = rnorm(n), x2 = rbinom(n, 1, 0.4), x3 = sample(1:3, n, TRUE))
  sim$z <- rbinom(n, 1, plogis(-0.3 + 0.8 * sim$x1 + 0.5 * sim$x2)); sim$y <- sim$x1 + sim$z + rnorm(n)
  x <- mmws_data(sim, "y", "z", c("x1", "x2", "x3")) |> propensity() |> stratify(5) |> mmws_weights()
  b <- balance_check(x)
  expect_equal(b$continuous$Covariate, "x1"); expect_setequal(unique(b$discrete$Covariate), c("x2", "x3"))
  z <- sim$z; w <- x$weights
  d1 <- sum(w[z == 1] * sim$x1[z == 1]) / sum(w[z == 1]) - sum(w[z == 0] * sim$x1[z == 0]) / sum(w[z == 0])
  expect_equal(b$continuous$Difference, d1); expect_equal(b$continuous$Bias, d1 / sd(sim$x1[z == 0]))
  # robust t: HC0 sandwich of the weighted regression
  f <- lm(x1 ~ z, data = sim, weights = w); X <- model.matrix(f); e <- residuals(f)
  Ai <- solve(crossprod(X, X * w)); V <- Ai %*% crossprod(X, X * (w^2 * e^2)) %*% Ai
  expect_equal(b$continuous$t_robust, unname(coef(f)[2] / sqrt(V[2, 2])))
  expect_true(b$light %in% c("green", "red"))
  expect_identical(b$light == "green", all(b$summary$Number == 0))
  bc <- balance_check(x, compat = TRUE)
  expect_gte(bc$summary$Number[2], b$summary$Number[2] - 1)
})
