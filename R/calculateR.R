#' @noRd
#' @param data.rct A dataInput object.
#' @param data.ec A dataInput object.
#' @param max.r A scalar numeric.
#' @param ... Additional arguments passed to .fitECOutcome(). Must include
#'   rct.trControl, rct.method, ect.trControl, and ec.method
#' 
#' @importFrom stats var
#' @include dataInput.R fitWithRegressor.R Regressor.R stopTests.R
#' @keywords internal
.calculateR <- function(data.rct, data.ec, max.r, outcome.regressor, ...) {
  
  stopifnot(
    "`data.rct` must be a dataInput object" = !missing(data.rct) & is.dataInput(data.rct),
    "`data.ec` must be a dataInput object" = !missing(data.ec) & is.dataInput(data.ec),
    "`max.r` must be a scalar numeric" = !missing(max.r) && .isNumericVector(max.r, 1L),
    "`outcome.regressor` must be a Regressor object" = !missing(outcome.regressor) &&
      is.Regressor(outcome.regressor)
  )
  
  if (data.rct$outcome.type == "cont") {
    data_tmp <- .subset(data.rct, data.rct$A == 0L)
    
    fit <- .fitHelper(data.train = data_tmp, 
                      regressor = outcome.regressor, 
                      RHS = "main", 
                      LHS = attr(data.rct$Y, "name"), 
                      comp = FALSE, type = "response")

    r1 <- stats::var(data_tmp$Y - fit$fitted.values) 

    fit <- .fitHelper(data.train = data.ec, 
                      regressor = outcome.regressor, 
                      RHS = "main", 
                      LHS = attr(data.ec$Y, "name"), 
                      comp = FALSE, type = "response")

    r0 <- stats::var(data.ec$Y - fit$fitted.values) 

    r <- min(r1 / r0, max.r)
  } else if (data.rct$outcome.type == "bin") {
    r <- 1.0
  } else {
    stop("unrecognized outcome.type", call. = FALSE)
  }
  
  r
  
}