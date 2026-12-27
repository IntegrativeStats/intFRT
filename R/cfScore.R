#-------------------------------------------------------------------------------
# Counterfactual Scoring and Quantile Utilities
#
# Provides internal functions for computing counterfactual-based scores and 
#   prediction intervals using a variety of models, including quantile 
#   regression, generalized random forests, and nearest neighbor methods. These 
#   utilities are used to support flexible model-agnostic construction of 
#   counterfactual scores for selective inference.
#-------------------------------------------------------------------------------

.warn_once_env <- new.env(parent = emptyenv())

.warn_once <- function(key, msg) {
  if (!exists(key, envir = .warn_once_env)) {
    assign(key, TRUE, envir = .warn_once_env)
    warning(msg, call. = FALSE)
  }
}
#' Score Calculation Methods
#'
#' Implements various scoring functions used in counterfactual evaluation. These 
#'  include absolute residual (AR), hinge loss (HL), squared hinge loss (SHL), 
#'  binary cross entropy (BCE), accuracy proxy scores (APS, HPS), 
#'  rank loss (RANK), and more.
#'
#' @noRd
#' @param score A string or S3 object indicating the score type.
#' @param Y Vector of observed outcomes.
#' @param Y.hat Vector of predicted values.
#' @param d1,d0 Optional: nearest neighbor distances for binary CF scores.
#' @param sd.hat Optional: predicted residual standard deviation.
#' @param ... Ignored.
#' @returns A numeric vector of scores.
#' @keywords internal
.calcScore <- function(score, ...) {
  UseMethod(".calcScore")
}

.calcScore.localAR <- function(score, Y, Y.hat, sd.hat, ...) {
  abs(Y.hat - Y) / sd.hat
}
.calcScore.stdAR <- function(score, Y, Y.hat, ...) {
  abs(Y.hat - Y) / sqrt(Y.hat * {1.0 - Y.hat})
}
.calcScore.NN <- function(score, Y, d1, d0, ...) {
  {Y * d1 + {1.0 - Y} * d0} |> unname()
}
.calcScore.NNR <- function(score, Y, d1, d0, ...) {
  {Y * d1 / {d0 + 1e-8} + {1.0 - Y} * d0 / {d1 + 1e-8}} |> unname()
}
.calcScore.AR <- function(score, Y, Y.hat, ...) abs(Y.hat - Y)
.calcScore.HPS <- function(score, Y, Y.hat, ...) {
  {{1.0 - Y.hat} * {2.0 * Y - 1} - Y} |> unname()
}
.calcScore.APS <- function(score, Y, Y.hat, ...) {
  {- {Y * ifelse(Y.hat >= 0.5, 1.0, Y.hat) +
      {1.0 - Y} * ifelse(Y.hat <= 0.5, 1.0, 1.0 - Y.hat)}} |> unname()
}
.calcScore.RANK <- function(score, Y, Y.hat, ...) {
  {- {Y * {Y.hat > 0.5} + {1.0 - Y} * {Y.hat < 0.5}}} |> unname()
}
.calcScore.BCE <- function(score, Y, Y.hat, ...) {
  - {Y * log(Y.hat) + (1.0 - Y) * log(1.0 - Y.hat)}
}
.calcScore.HL <- function(score, Y, Y.hat, ...) {
  pmax(0.0, 1.0 - Y * log(Y.hat / (1.0 - Y.hat)) + 
         (1.0 - Y) * log(Y.hat / (1.0 - Y.hat)))
}
.calcScore.SHL <- function(score, Y, Y.hat, ...) {
  {pmax(0.0, 1.0 - Y * log(Y.hat / (1.0 - Y.hat)) + 
          (1.0 - Y) * log(Y.hat / (1.0 - Y.hat)))}^2
}
.calcScore.MSE <- function(score, Y, Y.hat, ...) {
  {Y - Y.hat}^2
}
.calcScore.EL <- function(score, Y, Y.hat, ...) {
  exp(-{Y - {1.0 - Y}} * log(Y.hat / {1.0 - Y.hat}))
}


#' Dispatch Method for Counterfactual Scores
#'
#' Generic method for computing counterfactual scores from a fitted Regressor 
#'   object. Specific methods include scoring strategies for quantile regression, 
#'   local residuals, nearest neighbor distances, and parametric regressors.
#'
#' @noRd
#' @param score Character or S3 score object indicating the score type.
#' @param ... Additional arguments passed to specific methods.
#' @keywords internal
.cfScore <- function(score, ...) {
  UseMethod(".cfScore")
}


#' Dispatch Method for Counterfactual Quantile Predictions
#'
#' Generic function to compute lower and upper prediction quantiles for a fitted 
#'   Regressor object, used in conformal quantile regression or interval-based 
#'   scoring methods.
#'
#' @noRd
#' @param cf.regressor A fitted Regressor object.
#' @param ... Additional arguments passed to specific methods.
#' @returns A numeric matrix with two columns representing lower and upper quantile predictions.
#' @keywords internal
.cfQuantile <- function(cf.regressor, ...) {
  UseMethod(".cfQuantile")
}

#' Quantile Prediction for Regressor.RQ
#'
#' Computes the lower and upper prediction quantiles using quantile regression (RQ).
#'   The quantile level \code{tau} must be specified in the Regressor's \code{args}.
#'
#' @noRd
#' @param cf.regressor A Regressor object of class \code{Regressor.RQ}.
#' @param train A \code{dataInput} object containing training data.
#' @param test A \code{dataInput} object containing test data.
#' @param ... Ignored.
#' 
#' @returns A numeric matrix with 2 columns: lower and upper quantile predictions.
#'
#' @include dataInput.R fitWithRegressor.R Regressor.R
#' @keywords internal
.cfQuantile.Regressor.RQ <- function(cf.regressor, train, test, ...) {
  
  stopifnot(
    "`train` must be a dataInput object" = !missing(train) && is.dataInput(train),
    "`test` must be a dataInput object" = !missing(test) && is.dataInput(test),
    "`tau` must be specified in cf Regressor object" = "tau" %in% names(cf.regressor$args)
  )
  
  cf.regressor$args$tau <- cf.regressor$args$tau / 2.0
  
  if (cf.regressor$args$tau > 0.5) cf.regressor$args$tau <- 1.0 - cf.regressor$args$tau
  
  low_fit <- .fitHelper(data.train = train, 
                        regressor = cf.regressor, 
                        RHS = "cf", 
                        LHS = attr(train$Y, "name"), 
                        comp = FALSE, type = "response")
  pred_low <- low_fit$predict(test, type = "none")

  cf.regressor$args$tau <- 1.0 - cf.regressor$args$tau
  
  high_fit <- .fitHelper(data.train = train, 
                         regressor = cf.regressor, 
                         RHS = "cf", 
                         LHS = attr(train$Y, "name"), 
                         comp = FALSE, type = "response")
  pred_high <- high_fit$predict(test, type = "none")
  
  cbind(pred_low, pred_high)
}

#' Quantile Prediction for Regressor.GRF
#'
#' Computes lower and upper prediction quantiles using generalized random forests (GRF).
#'   The quantile level \code{quantiles} must be specified in the Regressor's \code{args}.
#'
#' @noRd
#' @param cf.regressor A Regressor object of class \code{Regressor.GRF}.
#' @param train A \code{dataInput} object containing training data.
#' @param test A \code{dataInput} object containing test data.
#' @param ... Ignored.
#' 
#' @returns A numeric matrix with 2 columns: lower and upper quantile predictions.
#' @keywords internal
#'
#' @include dataInput.R fitWithRegressor.R Regressor.R
.cfQuantile.Regressor.GRF <- function(cf.regressor, train, test, ...) {
  
  stopifnot(
    "`train` must be a dataInput object" = !missing(train) && is.dataInput(train),
    "`test` must be a dataInput object" = !missing(test) && is.dataInput(test),
    "`quantiles` must be a scalar numeric specified in cf Regressor object" = 
      "quantiles" %in% names(cf.regressor$args) && 
      .isNumericVector(cf.regressor$args$quantiles) 
  )
  
  if (length(cf.regressor$args$quantiles) == 1L) {
    cf.regressor$args$quantiles <- cf.regressor$args$quantiles / 2.0
    cf.regressor$args$quantiles <- c(cf.regressor$args$quantiles, 1.0 - cf.regressor$args$quantiles)
  } else if (length(cf.regressor$args$quantiles) > 2L) {
    stop("at most 2 quantiles can be specified in cf Regressor object")
  }
  cf.regressor$args$quantiles <- sort(cf.regressor$args$quantiles)

  fit <- .fitHelper(data.train = train, 
                    regressor = cf.regressor, 
                    RHS = "cf", 
                    LHS = attr(train$Y, "name"), 
                    comp = FALSE, type = "response")
  
  fit$predict(newdata = test, type = "none")
}

#' Counterfactual Score via Conformal Quantile Regression (CQR)
#'
#' Computes conformal prediction interval scores based on lower and upper 
#'   quantiles estimated using a Regressor object. The score is
#'   max(lower - Y, Y - upper) and can be negative inside the interval.
#'
#' @noRd
#' @param train A \code{dataInput} object.
#' @param test A \code{dataInput} object.
#' @param cf.regressor A Regressor object with a \code{tau} or \code{quantiles} argument.
#' @param ... Ignored.
#' @returns A numeric vector of conformal interval scores.
#'
#' @include dataInput.R fitWithRegressor.R Regressor.R
#' @keywords internal
.cfScore.CQR <- function(score, train, test, cf.regressor, ...) {
  
  stopifnot(
    "`train` must be provided" = !missing(train),
    "`test` must be provided" = !missing(test) && is.dataInput(test),
    "`cf.regressor` must be provided" = !missing(cf.regressor) && is.Regressor(cf.regressor)
  )

  qhat <- .cfQuantile(cf.regressor = cf.regressor, train = train, test = test)

  res <- pmax(qhat[, 1L] - test$Y, test$Y - qhat[, 2L])
  attr(res, "name") <- NULL
  res
} 


#' Estimate Mean and Residual Standard Deviation
#'
#' Computes counterfactual mean and standard deviation estimates using a 
#'   two-stage model fitted via a Regressor object. First fits the outcome, 
#'   then estimates residual magnitude.
#'
#' @noRd
#' @param train A \code{dataInput} object.
#' @param test A \code{dataInput} object.
#' @param cf.regressor A Regressor object.
#' @param ... Ignored.
#' @returns A list with elements \code{Y.hat} and \code{sd.hat}.
#'
#' @import stats
#' @include dataInput.R fitWithRegressor.R Regressor.R stopTests.R
#' @keywords internal
.cfMeanSD <- function(train, test, cf.regressor, ...) {
  
  stopifnot(
    "`train` must be a dataInput object" = !missing(train) && is.dataInput(train),
    "`test` must be a dataInput object" = !missing(test) && is.dataInput(test),
    "`cf.regressor` must be a Regressor object" = !missing(cf.regressor) &&
      is.Regressor(cf.regressor)
  )
  
  fit <- .fitHelper(data.train = train, 
                    regressor = cf.regressor, 
                    RHS = "cf", 
                    LHS = attr(train$Y, "name"), 
                    comp = FALSE, type = "response")
  
  train$Y <- abs(fit$fitted.values - train$Y)
  train$outcome.type <- "cont"
  
  if (inherits(cf.regressor, "Regressor.GLM")) {
    cf.regressor$args$family = gaussian(link = 'log')
  } else if (inherits(cf.regressor, "Regressor.parsnip")) {
    spec <- cf.regressor$model_spec
    
    # check if current spec has an engine that supports `family`
    if ("family" %in% names(spec$eng_args)) {
      spec <- parsnip::set_engine(spec, engine = spec$engine, family = gaussian(link = "log"))
      cf.regressor$model_spec <- spec
    } else {
      .warn_once("no family", "
                 Regressor may not support family=gaussian(link='log'); ensure this is valid for the model backend.")
    }
  } else {
    if (!"family" %in% names(cf.regressor$args)) {
      .warn_once("no family", "
                 Regressor may not support family=gaussian(link='log'); ensure this is valid for the model backend.")
    }
    cf.regressor$args$family = gaussian(link = 'log')
  }
  
  sd_fit <- .fitHelper(data.train = train, 
                       regressor = cf.regressor, 
                       RHS = "cf", 
                       LHS = attr(train$Y, "name"), 
                       comp = FALSE, type = "response")
  
  list("Y.hat" = fit$predict(test, type = "response"), 
       "sd.hat" = sd_fit$predict(test, type = "response"))
}

#' Counterfactual Score Based on Local Absolute Residuals
#'
#' Computes a standardized absolute residual score using local mean and residual 
#'.  standard deviation estimates from a counterfactual Regressor model.
#'
#' @noRd
#' @param train A \code{dataInput} object.
#' @param test A \code{dataInput} object.
#' @param cf.regressor A Regressor object.
#' @param score A character string specifying the score type (e.g., "localAR").
#' @param ... Ignored.
#'
#' @returns A numeric vector of standardized residual scores.
#'
#' @include dataInput.R Regressor.R
#' @keywords internal
.cfScore.localAR <- 
  .cfScore.stdAR <- function(score, train, test, cf.regressor, ...) {
  
  stopifnot(
    "`train` must be a dataInput object" = !missing(train) && is.dataInput(train),
    "`test` must be a dataInput object" = !missing(test) && is.dataInput(test),
    "`cf.regressor` must be a Regressor object" = !missing(cf.regressor) &&
      is.Regressor(cf.regressor)
  )
  
  fit <- .cfMeanSD(train = train, test = test, cf.regressor = cf.regressor)

  res <- .calcScore(score, Y = test$Y, Y.hat = fit$Y.hat, sd.hat = fit$sd.hat)
  attr(res, "name") <- NULL
  res
}

#' Counterfactual Score Based on Nearest Neighbor Distances
#'
#' NN uses the k-th nearest neighbor with the same outcome. NNR divides
#'   that distance by the k-th nearest distance to the other outcome
#'   plus a small constant. Both scores are for binary outcomes.
#'
#' @noRd
#' @param score Character or S3 score object ("NN" or "NNR").
#' @param train A \code{dataInput} object with binary outcomes.
#' @param test A \code{dataInput} object.
#' @param cf.regressor A Regressor object with \code{k} in \code{args}.
#' @param exclude.self TRUE only when train and test are the same augmented sample.
#' @param ... Ignored.
#'
#' @returns A numeric vector of distance-based scores.
#'
#' @include dataInput.R fitWithRegressor.R Regressor.R
#' @keywords internal
.cfScore.NN <- 
  .cfScore.NNR <- function(score, train, test, cf.regressor, ..., exclude.self = FALSE) {
  
  stopifnot(
    "`train` must be provided" = !missing(train) && is.dataInput(train),
    "`test` must be provided" = !missing(test) && is.dataInput(test),
    "`cf.regressor` must be a Regressor object" = !missing(cf.regressor) && 
      is.Regressor(cf.regressor)
  )
    
  if (train$outcome.type != "bin") 
    stop("NN method cannot be used for continuous response", call. = FALSE)

  k <- cf.regressor$args$k
  if (exclude.self) {
    .check_label_training(tabulate(train$Y + 1L, nbins = 2L) - 1L, k)
  }

  distance_to <- function(y) {
    same <- train$Y == y
    d <- numeric(length(test$Y))
    if (!any(same)) return(d)
    group <- .subset(train, same)
    nn <- .fitDataInputWithRegressor(group, cf.regressor,
                                      LHS = attr(train$Y, "name"), RHS = "cf")
    if (!exclude.self) return(.predictOnDataInputWithRegressor(nn, test))

    # Full conformal scores every row in the augmented sample. The opposite
    # label never includes the query, so its neighbor order stays at k.
    if (score == "NNR") {
      d[!same] <- .predictOnDataInputWithRegressor(nn, .subset(test, !same))
    }
    # Skip exactly one zero (the query), keeping genuine duplicate neighbors.
    nn$args$k <- k + 1L
    d[same] <- .predictOnDataInputWithRegressor(nn, group)
    d
  }
  res <- .calcScore(score, Y = test$Y, d1 = distance_to(1L), d0 = distance_to(0L))
  attr(res, "name") <- NULL
  res
}

#' Default Counterfactual Scoring Method
#'
#' Computes a model-based prediction score using a fitted Regressor object. For 
#'   binary outcomes, the prediction is clamped to avoid instability in 
#'   downstream scoring rules.
#'
#' @noRd
#' @param score A score type (e.g., "AR", "BCE", "HL").
#' @param train A \code{dataInput} object.
#' @param test A \code{dataInput} object.
#' @param cf.regressor A Regressor object.
#' @param ... Ignored.
#' 
#' @returns A numeric vector of prediction-based scores.
#' 
#' @include dataInput.R fitWithRegressor.R Regressor.R
#' @keywords internal
.cfScore.default <- function(score, train, test, cf.regressor, ...) {
  
  stopifnot(
    "`train` must be provided" = !missing(train) && is.dataInput(train),
    "`test` must be provided" = !missing(test) && is.dataInput(test),
    "`cf.regressor` must be a Regressor object" = !missing(cf.regressor) &&
      is.Regressor(cf.regressor)
  )
  
  fit <- .fitHelper(data.train = train, 
                    regressor = cf.regressor, 
                    RHS = "cf", 
                    LHS = attr(train$Y, "name"), 
                    comp = FALSE, type = "response")
  
  yhat <- fit$predict(newdata = test, type = "response")

  if (train$outcome.type == "bin") {
    yhat <- pmin(pmax(yhat, 1e-12), 1.0 - 1e-12)
  }
  
  res <- .calcScore(score, Y = test$Y, Y.hat = yhat)
  attr(res, "name") <- NULL
  res
}
