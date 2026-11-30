# Guided mode: asks for each choice in turn, in MMWS's order, and prints each
# step's results. Useful for students who are new to R.

.mmws_ask <- function(type, prompt, choices = NULL, multiple = FALSE) {
  if (type == "select") {
    if (multiple) return(utils::select.list(choices, multiple = TRUE, title = prompt, graphics = FALSE))
    i <- utils::menu(choices, title = prompt); if (i == 0) stop("stopped") else return(choices[i])
  }
  if (type == "yesno") return(utils::menu(c("Yes", "No"), title = prompt) == 1)
  if (type == "number") { v <- suppressWarnings(as.numeric(readline(paste0(prompt, " ")))); if (is.na(v)) stop("not a number") else return(v) }
}

#' Guided analysis (asks one question at a time, in MMWS's order)
#'
#' Walks through MMWS's screens: the variables' roles (outcome, treatment,
#' covariates), with the treated-control differences before weighting; the propensity model (fitted here, or a balancing score you
#' supply); common support; the number of strata, with the balance table after
#' each try, until you accept the strata; the weights, with the balance-checking
#' tables (standardized biases and MMWS's second status light); the weighted estimate of
#' the treatment effect, with or without covariance adjustment; and the
#' sensitivity analysis. Each step's table is printed as it is done.
#' @param data a data frame.
#' @param ask function used to ask questions (for testing); the default uses
#'   console menus.
#' @return the analysis object, with every step's results.
#' @export
mmws_guide <- function(data, ask = .mmws_ask) {
  v <- names(data)
  outcome <- ask("select", "Which variable is the outcome?", v)
  treatment <- ask("select", "Which variable is the (0/1) treatment?", setdiff(v, outcome))
  own <- ask("yesno", "Do you have your own balancing score (for example, a logit of the propensity score from Stata or R)?")
  score <- if (own) ask("select", "Which variable is the balancing score?", setdiff(v, c(outcome, treatment))) else NULL
  covs <- ask("select", "Covariates (for the propensity model and the sensitivity analysis):",
              setdiff(v, c(outcome, treatment, score)), multiple = TRUE)
  x <- mmws_data(data, outcome, treatment, covs)
  print(bivariate(x))
  x <- if (own) propensity(x, score = data[[score]]) else propensity(x)
  print(x$ps)
  cs <- ask("select", "Common support:", c("Full range (keep everyone)", "Overlap of the two groups' scores",
                                           "Overlap, extended by a caliper (0.2 SD of the score)"))
  x <- common_support(x, c("full", "overlap", "caliper")[match(cs, c("Full range (keep everyone)", "Overlap of the two groups' scores",
                                                                    "Overlap, extended by a caliper (0.2 SD of the score)"))])
  repeat {
    k <- ask("number", "How many strata?")
    x <- stratify(x, k)
    print(balance(x))
    if (ask("yesno", "Use these strata?")) break
  }
  x <- mmws_weights(x)
  print(x$weight_table)
  print(balance_check(x))
  adj <- ask("yesno", "Add covariates to the weighted outcome model (covariance adjustment)?")
  x <- estimate_effect(x, if (adj) ask("select", "Covariates for the outcome model:", covs, multiple = TRUE) else NULL)
  print(x$estimate)
  if (length(covs) && ask("yesno", "Run the sensitivity analysis?")) print(sensitivity(x))
  invisible(x)
}
