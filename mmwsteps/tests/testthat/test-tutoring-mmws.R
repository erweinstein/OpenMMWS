# Made-up tutoring data (500 students), run through MMWS 2.4 on Windows 11 (Nov 24, 2026):
# stratum table and balance-checking tables with 2 strata, balance-checking tables with 5.
# MMWS's own HTML output is in inst/extdata/tutoring.
html_rows <- function(file) {
  s <- paste(readLines(file, warn = FALSE), collapse = "\n")
  rows <- regmatches(s, gregexpr("<tr>.*?</tr>", s))[[1]]
  lapply(rows, function(r) {
    cells <- regmatches(r, gregexpr("<td[^>]*>.*?</td>", r))[[1]]
    cells <- gsub("<[^>]+>|&nbsp;", "", cells); trimws(gsub("&gt;", ">", cells))
  })
}
num_row <- function(rows, label, which = 1) {
  r <- Filter(function(r) length(r) && r[1] == label, rows)[[which]]
  suppressWarnings(as.numeric(r[-1]))
}
tut <- function(k) {
  d <- read.csv(system.file("extdata", "tutoring", "tutoring_practice.csv", package = "mmwsteps"))
  mmws_data(d, "posttest", "tutor", c("pretest", "female", "urban", "age")) |>
    propensity(method = "mmws") |> stratify(k) |> mmws_weights()
}
f4 <- function(x) as.numeric(sprintf("%.4f", x))

test_that("2 strata: stratum descriptives, F, weights match MMWS", {
  x <- tut(2); b <- balance(x, compat = TRUE)
  rows <- html_rows(system.file("extdata", "tutoring", "mmws_strata_2strata.html", package = "mmwsteps"))
  for (s in 1:2) {
    m <- num_row(rows, as.character(s))
    expect_equal(f4(unlist(b$table[s, 2:11])), m[1:10][c(1:10)], tolerance = 1e-8)
  }
  expect_equal(round(b$F, 6), 20.453553)
  for (s in 1:2) expect_equal(f4(unlist(x$weight_table[s, 2:5])), num_row(rows, as.character(s), which = 2))
})

for (k in c(2, 5)) test_that(paste(k, "strata: balance-checking tables match MMWS"), {
  bc <- balance_check(tut(k), discrete = c("female", "urban"), compat = TRUE)
  rows <- html_rows(system.file("extdata", "tutoring", sprintf("mmws_balance_%dstrata.html", k), package = "mmwsteps"))
  expect_equal(f4(unlist(bc$score[1, -1])), num_row(rows, "Logit Propensity"))
  for (v in c("pretest", "age"))
    expect_equal(f4(unlist(bc$continuous[bc$continuous$Covariate == v, -1])), num_row(rows, v))
  for (v in c("female", "urban")) {
    r <- bc$discrete[bc$discrete$Covariate == v, ]
    m <- num_row(rows, v)        # category 0 row: "0:", difference, bias, chi-square, p
    expect_equal(f4(c(r$Difference[1], r$Bias[1], r$chisq[1], r$p[1])), m[-1])
  }
  expect_equal(bc$summary$Number, c(num_row(rows, "Standardized Bias > 0.2")[1],
                                    num_row(rows, "Imbalanced (model-based SE)")[1],
                                    num_row(rows, "Imbalanced (robust SE)")[1]))
  expect_identical(bc$light, if (k == 2) "red" else "green")   # as seen on Windows after a repaint
})
