# Writes reference results from the R package mmwsteps for the Rust core's tests.
#   Rscript core/tests/make_golden.R   (from the repository root, with mmwsteps installed)
suppressMessages(library(mmwsteps))
d <- read.csv("mmwsteps/inst/extdata/nsw_mmws.csv")
cv <- c("age", "education", "black", "hispanic", "married", "nodegree", "re75", "re74")
out <- list()
put <- function(case, key, v) out[[length(out) + 1]] <<- data.frame(case = case, key = key, i = seq_along(v), value = sprintf("%.17g", v))
cases <- list(A = list(method = "ml", support = "full", k = 5, est = "ATE", compat = FALSE),
              B = list(method = "mmws", support = "caliper", k = 10, est = "ATT", compat = TRUE),
              C = list(method = "ml", support = "overlap", k = 6, est = "ATE", compat = TRUE),
              E = list(method = "ml", support = "full", k = 5, est = "ATC", compat = FALSE))
for (nm in names(cases)) {
  o <- cases[[nm]]
  x <- mmws_data(d, "re78", "treat", cv) |> propensity(method = o$method) |> common_support(o$support, compat = o$compat) |>
    stratify(o$k) |> mmws_weights(o$est)
  put(nm, "ps_coef", x$ps$table$Coefficient); put(nm, "ps_se", x$ps$table$SE)
  put(nm, "support", c(sum(x$support$keep), x$support$lower, x$support$upper))
  put(nm, "strata", as.vector(table(factor(x$strata$stratum, levels = seq_len(o$k)))))
  b <- mmwsteps:::balance(x, compat = o$compat); put(nm, "F", c(b$F, b$p)); put(nm, "bal_se", ifelse(is.na(b$table$SE), -1, b$table$SE))
  put(nm, "bal_p", ifelse(is.na(b$table$p), -1, b$table$p))
  put(nm, "weights", c(t(as.matrix(x$weight_table[, c("Weight0", "Weight1")]))))
  x <- estimate_effect(x, compat = o$compat); e <- x$estimate$table
  put(nm, "est", c(e$Coefficient, e$SE, e$p, e$RobustSE, e$p_robust))
  s <- sensitivity(x)$table; put(nm, "sens", c(t(as.matrix(s[, -1]))))
  bc <- balance_check(x, discrete = c("black", "hispanic", "married", "nodegree"), compat = o$compat)
  put(nm, "wbal_score", unlist(bc$score[1, -1]))
  put(nm, "wbal_cont", c(t(as.matrix(bc$continuous[, -1]))))
  dd <- bc$discrete; put(nm, "wbal_disc", c(t(as.matrix(dd[, c("Difference", "Bias")]))))
  put(nm, "wbal_chi", c(t(as.matrix(dd[!is.na(dd$chisq), c("chisq", "p")]))))
  put(nm, "wbal_counts", c(bc$summary$Number, bc$light == "green"))
}
write.csv(do.call(rbind, out), "core/tests/golden_nsw.csv", row.names = FALSE)
# descriptive tables and backward removal (case D: caliper support so the relative table has two parts)
out <- list()
x <- mmws_data(d, "re78", "treat", cv) |> propensity() |> common_support("caliper")
dsc <- descriptives(x)$table; put("D", "desc", c(t(as.matrix(dsc[, -1]))))
for (cp in c(FALSE, TRUE)) {
  b <- bivariate(x, discrete = c("black", "hispanic", "married", "nodegree"), compat = cp); tag <- if (cp) "c" else "d"
  put("D", paste0("biv_cont_", tag), c(t(as.matrix(b$continuous[, -1]))))
  dd <- b$discrete; put("D", paste0("biv_disc_", tag), c(t(as.matrix(dd[, c("PropTreated", "PropControl")]))))
  put("D", paste0("biv_chi_", tag), c(t(as.matrix(dd[!is.na(dd$chisq), c("chisq", "p")]))))
  r <- relative_descriptives(x, compat = cp)$table; put("D", paste0("rel_", tag), c(t(as.matrix(r[, -1]))))
  br <- backward_removal(x, other = c("re74", "re75", "married", "nodegree", "hispanic"), compat = cp)
  put("D", paste0("br_", tag), c(match(br$removal$removed, cv) - 1, br$removal$p))
}
tl <- tolerance(x)$table; put("D", "tol", c(t(as.matrix(tl[, -1]))))
write.csv(do.call(rbind, out), "core/tests/golden_describe.csv", row.names = FALSE)

# data files for the readers (core/tests/data): the made-up tutoring data, with missing values and a
# string variable, written by haven as Stata releases 113-118 and as SPSS files
suppressMessages(library(haven))
tut <- read.csv("mmwsteps/inst/extdata/tutoring/tutoring_practice.csv")
tut$age[c(3, 10)] <- NA; tut$school <- sprintf("s%02d", tut$id %% 7)
dir.create("core/tests/data", showWarnings = FALSE)
write.csv(tut, "core/tests/data/tut.csv", row.names = FALSE, na = "")
for (v in c(8, 10, 12, 13, 14, 15)) write_dta(tut, sprintf("core/tests/data/tut_v%d.dta", v), version = v)
write_sav(tut, "core/tests/data/tut_none.sav", compress = "none")
write_sav(tut, "core/tests/data/tut_byte.sav", compress = "byte")
