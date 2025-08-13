#' Fit Regression Model to dataInput Object
#'
#' Constructs and fits a regression model using covariate and response information 
#'  extracted from a \code{dataInput} object, according to the structure defined by 
#'  the specified model name and a provided \code{Regressor} object.
#'
#' @noRd
#' @param data.train A \code{dataInput} object containing the training data. 
#' @param regressor A \code{Regressor} object representing the model-fitting engine 
#'   (e.g., from \code{lm()}, \code{glmnet}, \code{parsnip}, etc.).
#' @param LHS A string giving the element of dataInput object holding the LHS variable.
#' @param RHS A string the element of dataInput object holding the RHS covariate
#'   names. (e.g., \code{"mainName"}, \code{"sieveModel"}).
#' @param comp Logical; if \code{TRUE}, uses the complement treatment coding 
#'   (i.e., replaces \code{A} with \code{I(1-A)} when constructing interaction terms).
#' @param ... Additional arguments passed to the \code{fit()} method of the 
#'   \code{Regressor} object.
#'
#' @return A fitted \code{Regressor} object with attributes:
#'   \item{model.name}{The string value of the \code{model.name} argument.}
#'   \item{dof}{The number of non-missing coefficients (degrees of freedom).}
#'
#' @details 
#' The function constructs a regression formula based on the requested model type:
#' \itemize{
#'   \item If \code{RHS == "outcome"}, it builds a formula of the form
#'   \code{f_main(X) + A  + A:f_contrast(X)} using \code{mainName} and \code{contName}.
#'   \item Otherwise, it uses the specified covariate set from \code{data.train[[RHS]]}.
#' }
#' 
#' The training data matrix \code{data.train$X} is converted to a \code{data.frame} and 
#' augmented with the outcome and treatment variables before model fitting.
#'
#' @keywords internal
.fitDataInputWithRegressor <- function(data.train, 
                                       regressor,
                                       LHS,
                                       RHS, 
                                       comp = FALSE, ...) {

  stopifnot(
    "`data.train` must be a dataInput object" = !missing(data.train) && 
      .isDI(data.train),
    "`regressor` must be a Regressor object" = !missing(regressor) &&
      inherits(regressor, "Regressor"),
    "`LHS` must be a character" = !missing(LHS) && .isCharacterVector(LHS, 1L),
    "`RHS` must be a character" = !missing(RHS) && .isCharacterVector(RHS, 1L),
    "`comp` must be a logical object" = .isLogicalVector(comp, 1L)
  )

  form <- .formula(data = data.train, RHS = RHS, LHS = LHS, comp = comp)

  # creating a data.frame object from the training data
  df <- as.data.frame(data.train)

  regressor <- fit(regressor, formula = form, data = df)
  
  dof <- tryCatch(
    sum(!is.na(stats::coef(regressor))),
    error = function(e) NA)
  
  attr(regressor, "formula") <- form
  attr(regressor, "model.name") <- RHS
  attr(regressor, "dof") <- dof
  regressor

}

#' Generate Predictions from a Fitted Regressor
#'
#' Uses a fitted \code{Regressor} object to generate predictions on new data 
#'   supplied in a \code{dataInput} object.
#'
#' @noRd
#' @param regressor A fitted \code{Regressor} object created using \code{.fitWithRegressor()}.
#' @param data A \code{dataInput} object containing the prediction data. Must include
#'   \code{X}, \code{Y}, and \code{A} entries.
#' @param type A character object indicating the type of prediction to return.
#'
#' @return A numeric vector of predicted values of the same length as \code{nrow(data$X)}. 
#'   For regression models, this corresponds to predicted outcomes \eqn{\hat{Y}}; 
#'   for classification models, this is typically the predicted probability \eqn{P(Y = 1)}.
#'
#' @details 
#' The function converts the covariate matrix \code{data$X} into a \code{data.frame}, and 
#'   adds the outcome and treatment variables. These are included to satisfy formulas 
#'   that may reference them. The resulting data frame is passed to the \code{predict()} 
#'   method for the supplied \code{regressor}, with \code{type = "response"}.
#'
#' @keywords internal
.predictOnDataInputWithRegressor <- function(regressor, newdata, type = "response", ...) {

  predict(regressor, newdata = as.data.frame(newdata), type = type, ...)
  
}

#' Fit an Outcome Regressor and Return Prediction Closure
#'
#' Fits the specified outcome regression model using the training data. 
#'   Returns in-sample fitted values and a 
#'   prediction function that applies the fitted model to new data.
#'
#' @noRd
#' @param data.train A \code{dataInput} object to be used for model fitting. 
#' @param regressor A \code{Regressor} object specifying the regression method to use.
#' @param LHS A string giving the element of dataInput object holding the LHS variable.
#' @param RHS A string the element of dataInput object holding the RHS covariate
#'   names. (e.g., \code{"mainName"}, \code{"sieveModel"}).
#' @param comp A logical. If true, A -> I(1-A) in formula creation.
#'
#' @return A list with components:
#' \describe{
#'   \item{\code{fitted.values}}{In-sample predictions from the fitted model.}
#'   \item{\code{selected}}{Selected basis function names used for fitting.}
#'   \item{\code{formula}}{Full formula from which basis generated.}
#'   \item{\code{predict}}{A function that takes new \code{dataInput}-style data 
#'     and returns predictions using the same sieve transformation and selection.}
#' }
#'
#' @keywords internal
.fitHelper <- function(data.train, regressor, RHS, LHS, comp = FALSE, type = "response") {
  
  regressor <- .fitDataInputWithRegressor(data.train = data.train, 
                                          regressor = regressor,
                                          LHS = LHS, RHS = RHS, comp = comp)

  pred <- .predictOnDataInputWithRegressor(regressor, 
                                           newdata = data.train, 
                                           type = type)
  
  structure(list(fitted.values = pred, 
                 predict = function(newdata, type = "response", ...) {
                   .predictOnDataInputWithRegressor(regressor, newdata, type, ...)
                 },
                 generateDesign = function(newdata) {
                   stats::model.matrix(attr(regressor, "formula"), 
                                       as.data.frame(newdata))
                 },
                 coef = function() {
                   res <- tryCatch(coef(regressor), error = function(e) NA_real_)
                   if (!is.vector(res)) res <- NA_real_
                   },
                 vcov = function() {
                   tryCatch(vcov(regressor$fit), error = function(e) NA_real_)
                 },
                 dof = attr(regressor, "dof")),
            class = "FittedRegressor")
}

#' @noRd
#' @keywords internal
is.FittedRegressor <- function(object, ...) inherits(object, "FittedRegressor")
