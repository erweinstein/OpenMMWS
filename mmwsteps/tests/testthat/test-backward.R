test_that("backward_removal(compat = TRUE) reproduces MMWS's removal steps", {
  # MMWS 2.4 under a debugger (Nov 25, 2026): bw2 with all six covariates as "Other covariates";
  # the p-value of the removed covariate at each step, read from MMWS's memory
  d <- read.csv(system.file("extdata", "backward", "bw2.csv", package = "mmwsteps"))
  cand <- c("b", "e", "a", "g", "cc", "f")
  r <- backward_removal(mmws_data(d, "y", "z", cand), cand, compat = TRUE)
  expect_equal(r$removal$removed, c("f", "g", "b", "e", "cc")); expect_equal(r$covariates, "a")
  expect_equal(r$removal$p, c(0.815424, 0.790935, 0.572739, 0.347211, 0.160786), tolerance = 2e-6)
  d$y <- as.numeric(d$y > median(d$y))                    # 0/1 outcome, "logistic regression" chosen
  r <- backward_removal(mmws_data(d, "y", "z", cand), cand, compat = TRUE)
  expect_equal(r$removal$removed, c("f", "e", "b", "g", "cc"))
  expect_equal(r$removal$p, c(0.961195, 0.960522, 0.865928, 0.771652, 0.509441), tolerance = 2e-6)
  r2 <- backward_removal(mmws_data(d, "y", "z", cand), cand)  # t-distribution p-values
  expect_equal(r2$covariates, "a")
})
