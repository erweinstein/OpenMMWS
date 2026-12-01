# Reference results from mmwsteps::mmws_multi for the Rust core's multivalued-treatment test.
#   Rscript core/tests/make_golden_multi.R   (from the repository root, with mmwsteps installed)
suppressMessages(library(mmwsteps))
d <- read.csv("mmwsteps/inst/extdata/multi/multi_sim.csv")
cv <- c("pretest", "ses", "female")
out <- list()
put <- function(case, key, v) out[[length(out) + 1]] <<- data.frame(case = case, key = key, i = seq_along(v), value = sprintf("%.17g", v))
for (cs in list(list("F", "full", 5, NULL), list("O", "overlap", 6, "pretest"))) {
  x <- mmws_multi(d, "score", "program", cv, k = cs[[3]], support = cs[[2]], adjust = cs[[4]])
  nm <- cs[[1]]
  put(nm, "ps", c(x$propensity$Coefficient, x$propensity$SE))
  put(nm, "score", c(x$score))
  put(nm, "keep", sum(x$keep))
  put(nm, "weights", x$weights)
  put(nm, "F", c(x$balance$F, x$balance$p))
  cb <- x$covariate_balance; put(nm, "covbal", c(t(as.matrix(cb[, -1]))))
  e <- x$estimate; put(nm, "est", c(e$Coefficient, e$SE, e$p, e$RobustSE, e$p_robust))
}
write.csv(do.call(rbind, out), "core/tests/golden_multi.csv", row.names = FALSE)
