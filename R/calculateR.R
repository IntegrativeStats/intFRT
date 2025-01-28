#' @noRd
#' @param data.rct A dataInput object.
#' @param data.ec A dataInput object.
#' @param outcome.type A character object. Must be one of 'cont', 'bin'
#' @param max.r A scalar numeric.
#' @param ... Additional arguments passed to .fitECOutcome(). Must include
#'   rct.trControl, rct.method, ect.trControl, and ec.method
#' 
#' @importFrom stats var
#' @include dataInput.R fitWithCaret.R stopTests.R
#' @keywords internal
.calculateR <- function(data.rct, data.ec, outcome.type, max.r, ...) {
  
  stopifnot(
    "`data.rct` must be a dataInput object" = !missing(data.rct) & .isDIProcessed(data.rct),
    "`data.ec` must be a dataInput object" = !missing(data.ec) & .isDIProcessed(data.ec),
    "`outcome.type` must be one of cont, bin" = !missing(outcome.type) &&
      .isCharacterVector(outcome.type, 1L) && outcome.type %in% c("cont", "bin"),
    "`max.r` must be a scalar numeric" = !missing(max.r) && .isNumericVector(max.r, 1L)
  )
  
  if (outcome.type == "cont") {
    data_tmp <- .subset(data.rct, data.rct$A == 0L)
    args <- list(...)
    if (!all(c("rct.trControl") %in% names(args))) {
      stop("required inputs not provided to calculate R; contact maintainer",
           call. = FALSE)
    }

    fit <- .fitWithCaret_1model(data.train = data_tmp, 
                                data.test = data_tmp, 
                                outcome.type = outcome.type,
                                trControl = args$rct.trControl, 
                                outcome.name = "response.name",
                                model.name = "mainName")

    r1 <- stats::var(data_tmp$Y - fit$outcome.hat) 

    if (!all(c("ec.trControl") %in% names(args))) {
      stop("required inputs not provided to calculate R; contact maintainer",
           call. = FALSE)
    }
    fit <- .fitWithCaret_1model(data.train = data.ec, 
                                data.test = data.ec, 
                                outcome.type = outcome.type,
                                trControl = args$ec.trControl, 
                                outcome.name = "response.name",
                                model.name = "mainName")

    r0 <- stats::var(data.ec$Y - fit$outcome.hat) 

    r <- min(r1 / r0, max.r)
  } else if (outcome.type == "bin") {
    r <- 1.0
  } else {
    stop("unrecognized outcome.type", call. = FALSE)
  }
  
  r
  
}