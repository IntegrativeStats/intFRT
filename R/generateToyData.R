#' Toy Continuous Outcome Dataset
#'
#' These datasets are provided only to facilitate examples. They are not based
#'   on or representative of any real-world applications.
#'
#' @name intFRTToy
#' @rdname intFRTToy
#' @aliases intFRTToy.rct intFRTToy.ec
#'
#' @usage data("intFRTToy")
#'
#' @format intFRTToy provides two datasets. The intFRTToy.rct
#'   100 participant records; intFRTToy.ec 50 participant records. Each
#'   data.frame provides the following:
#' \itemize{
#'   \item Y: A continuous outcome.
#'   \item X1: A continuous covariate.
#'   \item X2: A continuous covariate.
#'   \item A: A binary treatment variable
#' }
#'
#' @keywords datasets
NULL

#' Generate Package Dataset
#' 
#' @noRd
#' @param n.rct An integer. The number of participants in the RCT data.
#' @param n.ec An integer. The number of participants in the EC data.
#' @param seed An integer. The random seed
#'
#' @returns List containing the RCT and EC datasets
#' 
#' @importFrom stats runif rnorm
#' @keywords internal
.generateToyData <- function(n.rct, n.ec, seed) {
  
  n <- n.rct + n.ec
  n_rct_a0 <- as.integer(n.rct / 2L)
  n_rct_a1 <- n.rct - n_rct_a0
  
  withr::with_seed(seed, {
    # Covariates (2 covariates, uniformly distributed)
    X <- matrix(stats::runif(n * 2L), n, 2L, 
                dimnames = list(NULL, c("X1", "X2")))
  
    # Generate potential outcomes (continuous)
    Y1 <- 1.0 + 2.0 * X[, 1L] + 0.1 * X[, 2L] + stats::rnorm(n)
    Y0 <- 2.0 * X[, 1L] + 0.1 * X[, 2L] + stats::rnorm(n)
  })
  
  # Treatment assignment (1 = treatment, 0 = control)
  A <- c(rep(0L, n_rct_a0), rep(1L, n_rct_a1), rep(0, n.ec))
  
  S <- c(rep(1L, n.rct), rep(0L, n.ec))
  
  # Introduce bias in half of the external controls
  id_biased_EC <- tail(which(S == 0), n = as.integer(n.ec / 2))
  Y0[id_biased_EC] <- Y0[id_biased_EC] - 10.0
  
  # Observed outcome
  Y <- A * Y1 + (1.0 - A) * Y0
  
  data <- data.frame("Y" = Y, "A" = A, "X1" = X[, 1L], "X2" = X[, 2L])
  intFRTToy.rct <- subset(data, S == 1L)
  intFRTToy.ec <- subset(data, S == 0L)
  
  list("RCT" = intFRTToy.rct, 
       "EC" = intFRTToy.ec)
}