# Made-up data for a three-category treatment (0, 1, 2): 1,500 students, three covariates.
#   Rscript inst/extdata/multi/make_multi_sim.R   (from mmwsteps/)
set.seed(20261201)
n <- 1500
pretest <- round(rnorm(n, 50, 10), 1)
ses <- round(rnorm(n), 3)
female <- rbinom(n, 1, 0.5)
eta1 <- -0.5 + 0.06 * (pretest - 50) + 0.5 * ses
eta2 <- -1.0 + 0.10 * (pretest - 50) - 0.3 * ses + 0.4 * female
p0 <- 1 / (1 + exp(eta1) + exp(eta2))
u <- runif(n)
program <- ifelse(u < p0, 0, ifelse(u < p0 + p0 * exp(eta1), 1, 2))
score <- round(20 + 0.6 * pretest + 3 * ses + 1.5 * female + 2 * (program == 1) + 4 * (program == 2) + rnorm(n, 0, 6), 1)
write.csv(data.frame(id = seq_len(n), score, program, pretest, ses, female), "inst/extdata/multi/multi_sim.csv", row.names = FALSE)
