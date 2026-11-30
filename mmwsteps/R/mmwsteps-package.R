#' mmwsteps: marginal mean weighting through stratification, step by step
#'
#' The steps, in MMWS's order: [mmws_data()] (variable roles), [propensity()],
#' [common_support()], [stratify()], [balance()], [mmws_weights()],
#' [estimate_effect()], [sensitivity()]; also [covariate_balance()].
#' @keywords internal
#' @importFrom stats glm binomial coef pnorm pt pf qnorm sd var lm.fit plogis cov rnorm rWishart
"_PACKAGE"
