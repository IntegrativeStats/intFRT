#' All S3 objects that extend Regressor must include a fit(), predict(), and 
#'   coef() method. 
#'   
#' The fit() method must set element regressor$fit as the value 
#'   object returned by the regression tool. The fit() function should return 
#'   the modified Regressor object. At this time, it is assumed that formula
#'   and data (a data.frame) will always be passed to fit().
#'     fit.* <- function(regressor, formula, data, ...)
#'   
#' The predict() method must accept formula, newdata, and type input and 
#'   return an unnamed prediction vector. At this time, it is assumed that
#'   newdata will be a data.frame upon which to make predictions. Type
#'   is the type of prediction (response, linear predictor, etc.)
#'     predict.* <- function(object, newdata, type, ...)
#'   
#'  The coef() function must return the coefficients of the fitted model or
#'   provide a stop function indicating that a coefficient method is not
#'   available.
#'     coef.* <- function(object, ...)
#'   
#' @noRd
#' @keywords internal
fit <- function(regressor, ...) {
  UseMethod("fit")
}

#' Construct a Standardized Regressor Object
#'
#' Creates a regression wrapper compatible with outcome, propensity, or auxiliary 
#'   models. This constructor dispatches to a selected 
#'   regression engine and returns an object that supports a unified interface for 
#'   fitting and prediction across model types.
#'
#' @param type A character string indicating which regression engine to use.
#'   Must be one of `"glm"` (stats::glm), `"lm"` (stats::lm), 
#'   `"grf"` (grf::quantile_forest), `"rg"` (quantreg::rq), 
#'   `"NN"` (RANN::nn2) or `"parsnip"`. 
#'   This determines the method used to fit the model.
#'
#' @param args A named list used to configure the selected regression engine.
#'   Include only arguments for which the default setting must be changed, 
#'   i.e., argument `family` of glm or argument `k` (# of nearest neighbors) in
#'   RANN::nn2(). For parsnip models, args should be the model specification 
#'   (see example).
#'
#' @return An object of class `"Regressor"` that implements:
#' \describe{
#'   \item{\code{fit(regressor, formula, data)}}{Fits the specified model to data.}
#'   \item{\code{predict(regressor, newdata, type = "response", ...)}}{Computes predicted values.}
#'   \item{\code{coef(regressor, ...)}}{Returns model coefficients, if available.}
#' }
#'
#' @examples
#' # Logistic regression with glm
#' glm_reg <- Regressor("glm", args = list(family = binomial()))
#'
#' # Parsnip model
#' if (requireNamespace("parsnip", quietly = TRUE)) {
#'   library(parsnip)
#'   spec <- logistic_reg() %>% set_engine("glm")
#'   parsnip_reg <- Regressor("parsnip", args = spec)
#' }
#'
#' @export
Regressor <- function(type = c("glm", "lm", "rq", "grf", "NN", "parsnip"), 
                      args = list()) {
  type <- match.arg(type)
  switch(type,
         "glm" = RegressorGLM(args),
         "lm" = RegressorLM(args),
         "rq" = RegressorRQ(args),
         "grf" = RegressorGRF(args),
         "NN" = RegressorNN(args),
         "parsnip" = RegressorParsnip(args))
}

#' @noRd
#' @keywords internal
is.Regressor <- function(object, ...) {
  inherits(object, "Regressor")
}