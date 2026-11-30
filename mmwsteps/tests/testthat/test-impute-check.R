test_that("mmws_impute_check() flags categorical covariates missing for the same cases", {
  # MMWS 2.4 stopped ("Unable to impute") on made-up files with b1 and b2 missing together
  # and c1 incomplete; the debugger showed its starting regression of c1 to be singular
  set.seed(5); n <- 600
  c1 <- rnorm(n, 50, 10); c2 <- 0.6 * c1 + rnorm(n, 0, 8); b1 <- rbinom(n, 1, plogis((c1 - 50) / 10)); b2 <- rbinom(n, 1, 0.3)
  z <- rbinom(n, 1, plogis(-0.5 + 0.05 * (c1 - 50) + 0.4 * b1)); y <- 0.5 * c1 + 2 * z + 3 * b2 + rnorm(n, 0, 5)
  base <- data.frame(y, z, b1, b2, c1, c2)
  chk <- function(d) mmws_impute_check(d, "y", "z", c("b1", "b2", "c1", "c2"))
  d <- base; d$b1[1:10] <- NA; d$b2[1:10] <- NA; d$c1[11:79] <- NA
  r <- chk(d); expect_true(r$deficient); expect_equal(c(r$cases, r$columns, r$rank), c(531, 8, 7))
  expect_equal(attr(r, "same_pattern"), "b1 and b2")
  d <- base; d$b1[1:3] <- NA; d$c1[4:72] <- NA                     # one binary only: fine
  expect_false(chk(d)$deficient)
  d <- base; d$b1[1:3] <- NA; d$b2[1:3] <- NA                      # nothing continuous to impute
  expect_equal(nrow(chk(d)), 0)
  d <- base; d$b1[1:3] <- NA; d$c1[1:69] <- NA                     # b1 missing only where c1 is
  expect_true(chk(d)$deficient)
  expect_output(print(chk(d)), "rank deficient")
})
