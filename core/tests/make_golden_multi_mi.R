# Reference results for multiple imputation with a multivalued treatment
# (mmwsteps::mmws_multi_impute), for the Rust core's test.
#   Rscript core/tests/make_golden_multi_mi.R   (from the repository root, with mmwsteps installed)
suppressMessages(library(mmwsteps))
d <- read.csv("mmwsteps/inst/extdata/multi/multi_sim.csv")
set.seed(20261202)
for (v in c("pretest", "ses")) d[[v]][sample(nrow(d), round(0.1 * nrow(d)))] <- NA
d$id <- NULL
write.csv(d, "core/tests/data/multi_mi.csv", row.names = FALSE, na = "")
cv <- c("pretest", "ses", "female")
Y <- cbind(d$score, outer(d$program, 1:2, "==") * 1, as.matrix(d[, cv]))
em <- mmwsteps:::.em_mvn(Y)
x <- mmws_multi_impute(d, "score", "program", cv, m = 200, k = 5, adjust = "pretest", seed = 1)
out <- rbind(
  data.frame(key = "mu", value = em$mu), data.frame(key = "S", value = c(em$S)),
  data.frame(key = "iter", value = em$iterations),
  data.frame(key = "pooled", value = c(x$model_based$Coefficient, x$model_based$SE)),
  data.frame(key = "pooled_robust", value = x$robust$SE),
  data.frame(key = "between_sd", value = apply(x$estimates, 2, sd)))
out$value <- sprintf("%.17g", out$value)
write.csv(out, "core/tests/golden_multi_mi.csv", row.names = FALSE)
print(x)
