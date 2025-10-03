# Regressor using parsnip
#' @noRd
#' @keywords internal
#' @include Regressor.R
RegressorParsnip <- function(args) {
  
  if (!requireNamespace("parsnip", quietly = TRUE)) {
    stop("The 'parsnip' package is required for this regressor. Please install it.", call. = FALSE)
  }
  
  if (!inherits(args, "model_spec")) 
    stop("`args` must inherit from `model_spec`)", call. = FALSE)
  
  structure(list("model_spec" = args), 
            class = c("Regressor.parsnip", "Regressor"))
}

#' convenience function to test of x is binary 0/1; NAs are allowed.
#' parsnip is careful about how binary values are communicated.
#' @noRd
#' @keywords internal
.is_binary01 <- function(x) {
  is.numeric(x) && all(is.na(x) | x %in% c(0, 1))
}

#' parsnip is rigorous about types, ensure binary are factors
#' @noRd
#' @keywords internal
.ensure_outcome_type <- function(spec, formula, data) {
  
  stopifnot(inherits(formula, "formula") && length(formula) == 3L)
  
  # find outcome column name and vector
  y_name <- all.vars(formula)[1L]
  
  if (!nzchar(y_name) || !(y_name %in% names(data))) {
    stop("outcome variable not found in data.", call. = FALSE)
  }
  y <- data[[y_name]]
  
  mode <- spec$mode
  if (is.null(mode) || identical(mode, "unknown")) {
    if (inherits(y, "Surv")) mode <- "censored regression"
    else if (is.factor(y))   mode <- "classification"
    else                     mode <- "regression"
    spec <- parsnip::set_mode(spec, mode)
  }
  
  if (identical(mode, "classification")) {
    # parsnip wants a factor; coerce common cases.
    # NOTE: THIS MAKES ASSUMPTIONS ABOUT BASE LEVEL. 
    if (is.logical(y)) y <- factor(y, levels = c(FALSE, TRUE))
    if (.is_binary01(y)) y <- factor(y, levels = c(0, 1))
    
    if (!is.factor(y)) {
      stop("classification spec requires a factor outcome (or coercible 0/1 or logical).",
           call. = FALSE)
    }
    
    # if logistic_reg(), ensure binary
    if (inherits(spec, "logistic_reg") && nlevels(y) != 2L) {
      stop("logistic_reg() expects a two-class factor; for >2 classes use multinom_reg().",
           call. = FALSE)
    }
    
    data[[y_name]] <- y
  }
  
  if (identical(mode, "regression")) {
    if (!is.numeric(y)) {
      stop("regression spec requires a numeric outcome.", call. = FALSE)
    }
  }
  
  if (identical(mode, "censored regression")) {
    if (!inherits(y, "Surv")) {
      stop("censored regression spec requires a Surv(...) outcome.", call. = FALSE)
    }
  }
  
  list("spec" = spec, "data" = data, "outcome" = y_name, "mode" = mode)
}

#' @noRd
#' @keywords internal
fit.Regressor.parsnip = function(regressor, formula, data, ...) {
  
  args <- if (is.null(regressor$args)) { list() } else { regressor$args }
  
  checked <- .ensure_outcome_type(regressor$model_spec, formula, data)

  args <- utils::modifyList(args, 
                            list("object" = regressor$model_spec,
                                 "formula" = formula, 
                                 "data" = checked$data))
  
  regressor$fit <- tryCatch(
    do.call(parsnip::fit, args),
    error = function(e) {
      stop("error encountered during parsnip regression\n\t",
           e$message, call. = FALSE)
    })

  invisible(regressor)
}

#' @noRd
#' @importFrom stats predict
#' @keywords internal
predict.Regressor.parsnip <- function(object, newdata, type = "response", ...) {
  
  if (is.null(object$fit)) stop("regressor has not yet been fit", call. = FALSE)
  
  mode <- object$fit$spec$mode
  
  # decide actual parsnip predict type
  actual_type <- switch(
    type,
    "response" = switch(
      mode,
      "regression" = "numeric",
      "classification" = "prob",
      stop("Unsupported mode for 'response': ", mode, call. = FALSE)
    ),
    type
  )
  
  # call parsnip
  preds <- tryCatch(
    predict(object$fit, new_data = newdata, type = actual_type, ...),
    error = function(e) {
      stop("error encountered in parsnip prediction\n\t", e$message, call. = FALSE)
    }
  )
  
  # handle classification probabilities, i.e., return P(positive)
  if (mode == "classification" && identical(actual_type, "prob")) {
    # determine class levels
    lv <- object$fit$lvl
    if (is.null(lv) || length(lv) < 2L) {
      stop("could not find class levels on the fitted parsnip object.", call. = FALSE)
    }
    
    # choose the "positive" level
    event_first <- isTRUE(getOption("yardstick.event_first", FALSE))
    pos <- if (event_first) lv[1L] else lv[length(lv)]

    col_name <- paste0(".pred_", pos)
    if (!col_name %in% names(preds)) {
      stop(
        "expected column '", col_name, "' not found in parsnip probability output. ",
        "available columns: ", paste(names(preds), collapse = ", "),
        "\nclass levels: ", paste(lv, collapse = ", "),
        "\nyou may need to relevel your outcome or set options(yardstick.event_first=...);",
        "\ncontact developer",
        call. = FALSE
      )
    }
    preds <- unname(as.vector(preds[[col_name]]))
    return(preds)
  }
  
  # handle regression numeric
  if (mode == "regression" && identical(actual_type, "numeric")) {
    if (is.data.frame(preds) && ncol(preds) == 1L) {
      return(unname(as.vector(preds[[1L]])))
    }
    # if parsnip returns intervals or something richer, we won't be able to understand
    stop("selected parsnip engine must predict a single response value;",
         "more complex object, unsupported object returned", call. = FALSE)
  }
  
  preds
}

#' @noRd
#' @importFrom stats coef
#' @keywords internal
#' NOTE: for glmnet, it is hard-coded to take the lambda.min value
coef.Regressor.parsnip <- function(object, ...) {
  if (is.null(object$fit)) {
    stop("regressor has not yet been fit", call. = FALSE)
  }
  
  eng_fit <- object$fit$fit
  if (is.null(eng_fit)) {
    stop("no engine fit found on parsnip object", call. = FALSE)
  }
  
  # special handling: glmnet often needs 's='
  if (inherits(eng_fit, "glmnet") || inherits(eng_fit, "cv.glmnet")) {
    # parsnip stores penalty in spec$args$penalty for glmnet
    s <- tryCatch(object$fit$spec$args$penalty, error = function(e) NULL)
    # If it is a CV fit, prefer lambda.min
    if (is.null(s) && inherits(eng_fit, "cv.glmnet")) {
      s <- eng_fit$lambda.min
    }
    if (is.null(s)) stop ("unable to identify penalty for extracting coef")
    return(stats::coef(object = eng_fit, s= s))
  }
  
  # general case: only call coef() if a method exists for the engine class
  has_s4  <- methods::hasMethod("coef", class(eng_fit))
  has_s3  <- !is.null(utils::getS3method("coef", class(eng_fit), optional = TRUE))
  if (has_s4 || has_s3) {
    return(stats::coef(eng_fit, ...))
  }
  
  stop("estimator requires a coef() method; this engine does not provide one",
       call. = FALSE)
}
