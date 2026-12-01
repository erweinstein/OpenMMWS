# Reference results for the Rust core's multiple-imputation test, from mmwsteps:
# the nsw_cps data with values deleted at random (seeded), EM estimates, and a pooled
# analysis with many imputations (a Monte Carlo reference for the Rust draws).
#   Rscript core/tests/make_golden_mi.R   (from the repository root, with mmwsteps installed)
suppressMessages(library(mmwsteps))
d <- read.csv("mmwsteps/inst/extdata/nsw_mmws.csv")
cv <- c("age", "education", "black", "hispanic", "married", "nodegree", "re75", "re74")
set.seed(20261201)
for (v in c("education", "married", "re74", "re75")) d[[v]][runif(nrow(d)) < 0.10] <- NA
write.csv(d[, c("re78", "treat", cv)], "core/tests/data/nsw_mi.csv", row.names = FALSE, na = "")
Y <- as.matrix(d[, c("re78", "treat", cv)])
em <- mmwsteps:::.em_mvn(Y)
mi <- mmws_impute(d, "re78", "treat", cv, m = 200, k = 5, seed = 1)
out <- rbind(data.frame(key = "mu", value = sprintf("%.17g", em$mu)),
             data.frame(key = "S", value = sprintf("%.17g", c(em$S))),
             data.frame(key = "iter", value = em$iterations),
             data.frame(key = "pooled", value = sprintf("%.17g", unlist(mi$model_based[2, c("Coefficient", "SE")]))),
             data.frame(key = "pooled_robust", value = sprintf("%.17g", unlist(mi$robust[2, c("Coefficient", "SE")]))),
             data.frame(key = "between_sd", value = sprintf("%.17g", sd(mi$estimates[, 2]))))
write.csv(out, "core/tests/golden_mi.csv", row.names = FALSE)
