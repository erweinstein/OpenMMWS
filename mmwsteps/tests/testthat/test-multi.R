d <- read.csv(system.file("extdata", "multi", "multi_sim.csv", package = "mmwsteps"))
cv <- c("pretest", "ses", "female")

test_that("the multinomial model solves its score equations", {
  x <- mmws_multi(d, "score", "program", cv)
  X <- cbind(1, as.matrix(d[, cv])); P <- exp(cbind(0, X %*% matrix(x$propensity$Coefficient, 4)))
  P <- P / rowSums(P)
  expect_equal(x$score, qlogis(P), ignore_attr = TRUE, tolerance = 1e-8)
  expect_lt(max(abs(crossprod(X, outer(d$program, 1:2, "==") - P[, 2:3]))), 1e-6)
})

test_that("each weighted group has the sample's distribution over its own category's strata", {
  x <- mmws_multi(d, "score", "program", cv)
  z <- match(d$program, x$levels); n <- nrow(d)
  for (j in 1:3) {
    s <- x$strata[, j]; i <- z == j
    expect_equal(as.vector(tapply(x$weights[i], factor(s[i], 1:5), sum)), as.vector(table(s)) * mean(z == j))
    expect_equal(sum(x$weights[i]), sum(i))
  }
  # without covariates, the coefficients are the weighted mean differences
  wm <- vapply(1:3, function(j) weighted.mean(d$score[z == j], x$weights[z == j]), 1)
  expect_equal(x$estimate$Coefficient, c(wm[1], wm[2] - wm[1], wm[3] - wm[1]))
})

test_that("overlap keeps the cases within every group's range of every score", {
  x <- mmws_multi(d, "score", "program", cv, support = "overlap")
  z <- match(d$program, x$levels)
  for (j in 1:3) {
    r <- sapply(1:3, function(g) range(x$score[z == g, j]))
    expect_equal(x$bounds$Lower[j], max(r[1, ])); expect_equal(x$bounds$Upper[j], min(r[2, ]))
  }
  expect_true(all(x$weights[!x$keep] == 0))
  expect_error(mmws_multi(d[d$program < 2, ], "score", "program", cv), "binary")
})

test_that("multivalued imputation pools mmws_multi over completed data sets", {
  dm <- d; set.seed(3); dm$ses[sample(nrow(dm), 150)] <- NA
  x <- mmws_multi_impute(dm, "score", "program", cv, m = 4, seed = 9)
  expect_equal(nrow(x$model_based), 3)
  expect_equal(unname(x$missing), 150)
  expect_true(all(!is.na(x$completed[[2]]$ses)))
  expect_equal(x$model_based$Coefficient, unname(colMeans(x$estimates)))
  one <- mmws_multi(x$completed[[3]], "score", "program", cv)$estimate$Coefficient
  expect_equal(unname(x$estimates[3, ]), one)
  expect_error(mmws_multi_impute(dm[dm$program < 2, ], "score", "program", cv), "mmws_impute")
})
