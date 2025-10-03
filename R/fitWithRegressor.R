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
#'   \item{formula}{The formula object passed to the Regressor.}
#'   \item{model.name}{The string value of the \code{model.name} argument.}
#'   \item{dof}{The number of non-missing coefficients (degrees of freedom).}
#'
#' @keywords internal
.fitDataInputWithRegressor <- function(data.train, 
                                       regressor,
                                       LHS,
                                       RHS, 
                                       comp = FALSE, ...) {

  stopifnot(
    "`data.train` must be a dataInput object" = !missing(data.train) && 
      is.dataInput(data.train),
    "`regressor` must be a Regressor object" = !missing(regressor) &&
      inherits(regressor, "Regressor"),
    "`LHS` must be a character" = !missing(LHS) && .isCharacterVector(LHS, 1L),
    "`RHS` must be a character" = !missing(RHS) && .isCharacterVector(RHS, 1L),
    "`comp` must be a logical object" = .isLogicalVector(comp, 1L)
  )

  # create the formula
  form <- .formula(data = data.train, RHS = RHS, LHS = LHS)

  # create a data.frame object from the training dataInput object
  df <- as.data.frame(data.train)

  # use Regressor to fit
  regressor <- fit(regressor, formula = form, data = df)

  # if possible, get the degrees of freedom, NA if no coef method defined
  dof <- tryCatch(
    sum(!is.na(stats::coef(regressor))),
    error = function(e) attr(terms(form), "intercept") + length(attr(terms(form), "term.labels")))
  
  # keep the formula, RHS, and dof as attributes of the fit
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
#' @param newdata A \code{dataInput} object containing the prediction data.
#' @param type A character object indicating the type of prediction to return.
#'
#' @return A numeric vector of predicted values of the same length as 
#'   \code{nrow(newdata$X)} or \code{nrow(newdata$data)}. 
#'
#' @keywords internal
.predictOnDataInputWithRegressor <- function(regressor, newdata, type = "response", ...) {
  predict(regressor, newdata = as.data.frame(newdata), type = type, ...)
}

#' Fit an Outcome Regressor and Return Prediction
#'
#' Fits the specified outcome regression model using the training data. 
#'   Returns in-sample fitted values; a prediction function that applies 
#'   the fitted model to new data; 
#'   a function to retrieve the coefficients; a function to retrieve
#'   the variance-covariance matrix; and the degrees of freedom.
#'
#' @noRd
#' @param data.train A \code{dataInput} object to be used for model fitting. 
#' @param regressor A \code{Regressor} object specifying the regression method to use.
#' @param LHS A string giving the element of dataInput object holding the LHS variable.
#' @param RHS A string the element of dataInput object holding the RHS covariate
#'   names. (e.g., \code{"main"}, \code{"cont"}).
#' @param comp A logical. If true, A -> I(1-A) in formula creation.
#' @param type A character. The type of fitted.values to return.
#'
#' @return An S3 FittedRegressor object that extends list with components:
#' \describe{
#'   \item{\code{fitted.values}}{In-sample predictions from the fitted model.}
#'   \item{\code{predict}}{A function that takes new \code{dataInput}-style data 
#'     and returns predictions using the same sieve transformation and selection.}
#'   \item{\code{coef}}{A function to retrieve estimated parameters.}
#'   \item{\code{vcov}}{A function to retrieve variance-covariance matrix.}
#'   \item{\code{df}}{An integer. The degrees of freedom.}     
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
  
  structure(list("fitted.values" = pred, 
                 "predict" = function(newdata, type = "response", ...) {
                   .predictOnDataInputWithRegressor(regressor, newdata, type, ...)
                 },
                 "coef" = function() {
                   res <- tryCatch(coef(regressor), error = function(e) NA_real_)
                   if (!is.vector(res)) res <- NA_real_
                   res
                   },
                 "vcov" = function() {
                   tryCatch(vcov(regressor$fit), error = function(e) NA_real_)
                 },
                 "dof" = attr(regressor, "dof")),
            class = "FittedRegressor")
}

#' @noRd
#' @keywords internal
is.FittedRegressor <- function(object, ...) inherits(object, "FittedRegressor")
