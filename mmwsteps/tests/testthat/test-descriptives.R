# MMWS 2.4 output for made-up data, run under Wine (Nov 24, 2026); files in inst/extdata.
html_tab <- function(file) {
  s <- paste(readLines(file, warn = FALSE), collapse = "\n")
  rows <- regmatches(s, gregexpr("<tr>.*?</tr>", s))[[1]]
  lapply(rows, function(r) { cells <- regmatches(r, gregexpr("<td[^>]*>.*?</td>", r))[[1]]
    trimws(gsub("&gt;", ">", gsub("<[^>]+>|&nbsp;", "", cells))) })
}
row_of <- function(rows, label, which = 1) suppressWarnings(as.numeric(Filter(function(r) length(r) && r[1] == label, rows)[[which]][-1]))
f4 <- function(x) as.numeric(sprintf("%.4f", x))
ext <- function(...) system.file("extdata", ..., package = "mmwsteps")
tut <- function() mmws_data(read.csv(ext("tutoring", "tutoring_practice.csv")), "posttest", "tutor", c("pretest", "female", "urban", "age"))

test_that("descriptives(), bivariate() and tolerance() match MMWS", {
  x <- tut()
  r <- html_tab(ext("tutoring", "mmws_descriptives.html")); t <- descriptives(x)$table
  for (i in seq_len(nrow(t))) expect_equal(f4(unlist(t[i, -1])), row_of(r, t$Variable[i]))
  r <- html_tab(ext("tutoring", "mmws_bivariate.html")); b <- bivariate(x, compat = TRUE)
  for (v in c("pretest", "age")) expect_equal(f4(unlist(b$continuous[b$continuous$Covariate == v, -1])), row_of(r, v))
  for (v in c("female", "urban")) {
    dd <- b$discrete[b$discrete$Covariate == v, ]
    expect_equal(f4(unlist(dd[1, c("PropTreated", "PropControl", "chisq", "p")])), row_of(r, v)[-1])
  }
  # groups of 20 and 200 with unequal SDs: MMWS's p is t on n - 2 d.f., not Welch's
  bv <- mmws_data(read.csv(ext("backward", "bv.csv")), "y", "z", c("x1", "x2"))
  r2 <- html_tab(ext("backward", "bv_bivariate.html")); b2 <- bivariate(bv, compat = TRUE)
  for (v in c("x1", "x2")) expect_equal(f4(unlist(b2$continuous[b2$continuous$Covariate == v, -1])), row_of(r2, v))
  expect_gt(bivariate(bv)$continuous$p[1], 0.014)
  r <- html_tab(ext("tutoring", "mmws_tolerance.html")); t <- tolerance(x)$table
  for (i in seq_len(nrow(t))) expect_equal(f4(unlist(t[i, -1])), row_of(r, t$Covariate[i]))
})

test_that("MMWS's common support keeps the treated group's range; relative_descriptives() matches", {
  d <- read.csv(ext("backward", "bw2.csv")); cv <- c("a", "b", "e", "g", "cc", "f")
  x <- mmws_data(d, "y", "z", cv) |> propensity(method = "mmws")
  for (m in c("full", "overlap", "caliper")) {
    file <- c(full = "reldesc_full.html", overlap = "reldesc_cs.html", caliper = "reldesc_csc.html")[m]
    r <- html_tab(ext("backward", file))
    t <- relative_descriptives(common_support(x, m, compat = TRUE), compat = TRUE)$table
    if (m != "full") expect_equal(t$n_cs[1], c(overlap = 986, caliper = 993)[[m]])
    for (v in cv) expect_equal(f4(unlist(t[t$Covariate == v, -1])), row_of(r, v), tolerance = 2e-4)
  }
  # the standard overlap rule trims treated cases too
  expect_lt(sum(common_support(x, "overlap")$support$keep), 986)
})
