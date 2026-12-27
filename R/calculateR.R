# A saturated lm or glm can leave small, positive round-off residuals.
# Use the fitted model's residual df before computing the variance ratio.
.control_residual_variance <- function(data, outcome.regressor, external) {
  model <- .fitDataInputWithRegressor(data.train = data, regressor = outcome.regressor,
                                      RHS = "main", LHS = attr(data$Y, "name"))
  group <- if (external) "External controls" else "Trial controls"
  engine <- if (inherits(model$fit, "model_fit")) model$fit$fit else model$fit
  if (inherits(engine, c("lm", "glm")) && stats::df.residual(engine) <= 0L) {
    stop(errorCondition(
      paste(group, "have no residual degrees of freedom in the outcome model."),
      class = c(if (external) "intFRT_ec_no_df", "intFRT_variance_error")))
  }
  fitted <- .predictOnDataInputWithRegressor(model, newdata = data, type = "response")
  variance <- stats::var(data$Y - fitted)
  if (!is.finite(variance) || variance <= 0) {
    stop(errorCondition(
      paste(group, "must have a finite, positive residual variance."),
      class = "intFRT_variance_error"))
  }
  variance
}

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
    controls <- .subset(data.rct, data.rct$A == 0L)
    r1 <- .control_residual_variance(controls, outcome.regressor, external = FALSE)
    r0 <- .control_residual_variance(data.ec, outcome.regressor, external = TRUE)
    ratio <- r1 / r0
    if (!is.finite(ratio) || ratio <= 0) {
      stop(errorCondition("The residual variance ratio must be finite and positive.",
                          class = "intFRT_variance_error"))
    }
    r <- min(ratio, max.r)
  } else if (data.rct$outcome.type == "bin") {
    r <- 1.0
  } else {
    stop("unrecognized outcome.type", call. = FALSE)
  }
  
  r
  
}
