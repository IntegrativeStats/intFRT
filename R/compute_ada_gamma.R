#' Determine the Adaptive Threshold for Conformal Selective Borrowing
#'
#' This function adaptively determines the threshold (gamma) to minimize the
#' Mean Squared Error (MSE) when performing Conformal Selective Borrowing.
#'
#' @param data.rct The value object returned by \code{dataInput()} for the
#'   data from a randomized clinical trial (RCT). See \link{dataInput} for
#'   further details.
#' @param data.ec NULL or the value object returned by \code{dataInput()} for the
#'   data from an external control. See \link{dataInput} for
#'   further details.
#' @param outcome.type A character object. The type of outcome. Must be one of
#'   "cont", "bin" indicating continuous or binary, respectively.
#' @param gamma.grid Numeric vector representing the grid of potential gamma
#'   values to search over. Default is a sequence from 0 to 1 with 11 grids.
#' @param n.rep.gamma Integer specifying the number of resampling iterations
#'   for estimating the MSE given a certain gamma. Default is `10L`.
#' @param n.cores Integer specifying the number of cores to use for parallel
#'   computing. For sequential analyses, set to 1L.
#' @param ... Additional arguments passed to `ec_borrow()`. Note that
#'   the following inputs cannot be changed: method = 'CfAIPW'; n.boot = 0;
#'   and n.fisher = 0.
#'
#' @return A numeric value representing the selected gamma that minimizes the
#'   empirical MSE.
#'
#' @examples
#' # This example illustrates the use of the Fisher Randomization Test (FRT)
#' # and different borrowing methods for hybrid controlled trials.
#'
#' data(intFRTToy)
#' 
#' data.rct <- dataInput(intFRTToy.rct, outcome.model = Y ~ A*X1,
#'                       ps.model = A ~ 1, q.model = ~ X1, cf.model = ~ X1)
#' data.ec <- dataInput(intFRTToy.ec, outcome.model = Y ~ A*X1,
#'                      ps.model = A ~ 1, q.model = ~ X1, cf.model = ~ X1)
#'
#' #ada_g <- compute_ada_gamma(data.rct, data.ec, gamma.grid = c(0.1, 1.0))
#' #ada_g
#'
#' @include compute_ada_helpers.R dataInput.R ec_borrow.R stopTests.R
#' @export
compute_ada_gamma <- function(data.rct, data.ec,
                              outcome.type = c("cont", "bin"),
                              gamma.grid = seq(0.0, 1.0, by = 0.1),
                              n.rep.gamma = 10L,
                              n.cores = 1L,
                              ...) {
  
  outcome.type <- match.arg(outcome.type)
  
  stopifnot(
    "`data.rct` must be provided" = !missing(data.rct) && intFRTKe:::.isDI(data.rct),
    "`data.ec` must be provided" = !missing(data.ec) && intFRTKe:::.isDI(data.ec),
    "`gamma.grid` must be a numeric vector in [0, 1]" = intFRTKe:::.isNumericVector(gamma.grid) &&
      all(gamma.grid >= {0.0 - 1e-8}) && all(gamma.grid <= {1.0 + 1e-8}),
    "`n.rep.gamma` must be an integer" = intFRTKe:::.isIntegerLikeVector(n.rep.gamma, 1L),
    "`n.cores` must be an integer" = intFRTKe:::.isIntegerLikeVector(n.cores, 1L)
  )
  
  n.cores <- as.integer(n.cores)
  n.rep.gamma <- as.integer(n.rep.gamma)
  
  gamma.grid <- c(gamma.grid, 1.0) |> unique() |> sort()
  
  if (is.null(n.rep.gamma) || n.rep.gamma == 0L) {
    
    .ada_gamma_no_rep(data.rct = data.rct, data.ec = data.ec,
                      outcome.type = outcome.type,
                      gamma.grid = gamma.grid,
                      n.rep.gamma = n.rep.gamma,
                      n.cores = n.cores,
                      ...)
    
  } else {
    
    .ada_gamma_with_rep(data.rct = data.rct, data.ec = data.ec,
                        outcome.type = outcome.type,
                        gamma.grid = gamma.grid,
                        n.rep.gamma = n.rep.gamma,
                        n.cores = n.cores,
                        ...)
  }
  
}