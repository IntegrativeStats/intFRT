.checkNoTreatmentInRHSOnly <- function(model, tx.name) {
  factors <- attr(stats::terms(model), "factors")
  if (!is.null(rownames(factors)) && tx.name %in% rownames(factors)) {
    stop("Treatment variable '", tx.name, "' should not appear in the RHS-only model:\n  ",
         deparse(model), call. = FALSE)
  }
}


#' Extract response variable from provided formula
#'
#' @noRd
#' @param formula A formula object of the form LHS ~ RHS
#' @param data A data.frame object containing at a minimum the covariates and
#'   response variable of formula
#'
#' @returns A vector object.
#'
#' @importFrom stats model.frame model.response
#' @keywords internal
.extractResponseVariable <- function(formula, data) {
  
  stopifnot(
    "`formula` must be a formula of the form LHS ~ RHS" = !missing(formula) &&
      inherits(formula, "formula") && length(formula) == 3L,
    "`data` must be a data.frame" = !missing(data) && is.data.frame(data))
  
  response <- tryCatch(stats::model.response(stats::model.frame(formula, data)),
                       error = function(e) {
                         stop("unable to extract response variable\n\t",
                              e$message, call. = FALSE)
                       })
  if (is.null(response)) {
    stop("response variable not in provided formula", format(formula),
         call. = FALSE)
  }
  
  if (!is.atomic(response) || is.matrix(response)) {
    stop("response variable must be a vector object", call. = FALSE)
  }
  
  response
}

#' Process `outcome.model` to identify main effects and contrast components
#'
#' @noRd
#' @param outcome.model A formula object of the form LHS ~ RHS
#' @param ps.model A formula object of the form LHS ~ RHS. Used to extract
#'   variable name of treatment.
#'
#' @returns A list object. Element ME contains a formula representation of the
#'   main effect model. Element CO contains a formula representation of the
#'   Z for the HTE.
#'
#' @importFrom stats as.formula terms
#' @keywords internal
.separateOutcomeModel <- function(outcome.model, ps.model) {
  
  stopifnot(
    "`outcome.model` must be a formula of the form LHS ~ RHS" = !missing(outcome.model) &&
      inherits(outcome.model, "formula") && length(outcome.model) == 3L,
    "`ps.model` must be a formula of the form LHS ~ RHS" = !missing(ps.model) &&
      inherits(ps.model, "formula") && length(ps.model) == 3L)
  
  avar <- ps.model[[2L]] |> as.character()
  
  outcome_factors <- attr(stats::terms(outcome.model), "factors")
  
  if (length(outcome_factors) == 0L) {
    warning("no treatment variable in `outcome.model`; assumed HTE ~ A\n", 
            call. = FALSE)
    outcome_factors <- matrix(1L, nrow = 1L, ncol = 1L,
                              dimnames = list(avar, avar))
    
  }
  
  # main effects are those terms that do not interact with avar
  factors_a_row <- which(rownames(outcome_factors) == avar)
  
  # To accommodate the possibility of having a more complex model for
  # those under treatment 0, we will allow for the possibility of 
  # specifying the contrasts component as I(1-A)
  new_factors_a_row <- which(gsub(" ", "", rownames(outcome_factors)) == paste0("I(1-", avar, ")"))
  
  if (length(factors_a_row) == 0L && length(new_factors_a_row) == 0L) {
    
    warning("no treatment variable in `outcome.model`; assumed HTE ~ A\n", 
            call. = FALSE)
    
    # add a row and column for the treatment variable
    outcome_factors <- rbind(outcome_factors,
                             integer(ncol(outcome_factors)))
    rownames(outcome_factors)[nrow(outcome_factors)] <- avar
    
    outcome_factors <- cbind(outcome_factors,
                             c(rep(0L, nrow(outcome_factors) - 1L), 1L))
    colnames(outcome_factors)[ncol(outcome_factors)] <- avar
    
    factors_a_row <- which(rownames(outcome_factors) == avar)
  } else if (length(factors_a_row) > 1L) {
    stop("multiple rows attributed to ", avar,
         " in attr(stats::terms(outcome.model), 'factor')",
         " verify input", call. = FALSE)
  } else if (length(new_factors_a_row) > 1L) {
    stop("multiple rows attributed to I(1 - ", avar,
         ") in attr(stats::terms(outcome.model), 'factor')",
         " verify input", call. = FALSE)
  } else if (length(new_factors_a_row) == 1L && length(factors_a_row) == 1L) {
    stop("cannot use both ", avar, " and I(1 - ", avar, ")", call. = FALSE)
  }
  
  if (length(new_factors_a_row) > 0L) {
    complement <- TRUE
    factors_a_row <- new_factors_a_row
  } else {
    complement <- FALSE
  }
  
  # separate the factors matrix into main effects and Z
  avar_related_cols <- which(outcome_factors[factors_a_row, ] > 0)
  avar_related_cols_names <- colnames(outcome_factors)[avar_related_cols]
  
  me_factors <- outcome_factors[, -avar_related_cols, drop = FALSE]
  co_factors <- outcome_factors[, avar_related_cols, drop = FALSE]
  
  # remove avar row
  me_factors <- me_factors[-factors_a_row, , drop = FALSE]
  co_factors <- co_factors[-factors_a_row, , drop = FALSE]
  
  if (complement) {
    co_factors <- co_factors[, gsub(" ", "", colnames(co_factors)) != paste0("I(1-", avar, ")"), drop = FALSE]
  } else {
    co_factors <- co_factors[, colnames(co_factors) != avar, drop = FALSE]
  }
  
  if (any(colSums(me_factors) == 0L) || any(colSums(co_factors) == 0L)) {
    stop("failed to separate main effects and Z; contact developer", call. = FALSE)
  }
  
  # column names of me_factors defines main effects model
  if (is.null(colnames(me_factors))) {
    me_model <- stats::as.formula("~ 1")
  } else  {
    me_model <- stats::as.formula(paste("~ 1",
                                        paste(colnames(me_factors), collapse = "+"),
                                        sep = "+"))
  }
  
  # have to be more clever for contrasts to remove avar from expression
  co_model <- "1"
  i <- 1L
  while (i <= ncol(co_factors)) {
    if (all(co_factors[, i] == 0L)) next
    co_model <- c(co_model,
                  paste(rownames(co_factors)[co_factors[, i] > 0L], collapse = ":"))
    i <- i + 1L
  }
  co_model <- stats::as.formula(paste("~", paste(co_model, collapse = "+")))
  
  list("ME" = me_model, "CO" = co_model, "comp" = complement)
  
}

.processModel <- function(data, model, model.name) {
  # Create design matrix and use column headers to define mainName
  X <- stats::model.matrix(stats::update.formula(model, ~ . -1), data)
  res <- colnames(X)
  if (length(res) == 0L) res <- 1L
  res
}

#' Prepare Required Data Inputs for Primary Tools For a Single data.frame
#'
#' Provided a data.frame and models for the outcome and propensity regressions,
#'   generates a list in the format required by the primary tool.
#'
#' @noRd
#' @param data A data.frame object. Must contain the outcome of 
#'   interest, the treatment, and all model covariates.
#' @param outcome.model A formula object. Must be of the form LHS ~ RHS. The
#'   LHS is the outcome of interest. The RHS defines the main effects model and
#'   the Z covariates of the treatment effect function; i.e., of the form
#'   LHS ~ main_effects + treatment_variable * Z.
#' @param ps.model A formula object. The propensity score model. Must be of the 
#'   form LHS ~ RHS, where LHS is the treatment variable.
#'
#' @returns A list, object appropriately formatted for use 
#'   as input to in \code{analysis()}.
#'   \itemize{
#'     \item \code{X}: The covariate matrix excluding an intercept. It
#'       contains all covariates required of the models specified through inputs.
#'     \item \code{Y} The response vector.
#'     \item \code{A} The treatment vector.
#'     \item \code{mainName} The column headers of X defining the main effects
#'       component of the outcome model or 1, indicating an intercept-only model.
#'     \item \code{contName} The column headers of X defining Z or 1, indicating
#'       an intercept-only model.
#'     \item \code{psName} The column headers of X defining the propensity score
#'       model or 1, indicating an intercept-only model.
#'   }
#'
#'
#' @importFrom stats model.matrix reformulate terms
#' @keywords internal
.singleData <- function(data, models) {
  
  input_obj <- structure(list(), class = "dataInput")
  
  ### Process the outcome model
  
  # extract response variable from outcome.model; store as Y
  input_obj$Y <- .extractResponseVariable(models$outcome, data)
  attr(input_obj$Y, "name") <- deparse(models$outcome[[2L]])
  
  # identify main effects and contrast components
  outcome_components <- .separateOutcomeModel(models$outcome, models$ps)
  input_obj$mainName <- .processModel(data, outcome_components$ME)
  input_obj$contName <- .processModel(data, outcome_components$CO)
  input_obj$complement <- outcome_components$comp
  
  # extract response variable from models$ps; store as A
  # because we are requiring a 3 element formula, can safely extract the 2nd element
  input_obj$A <- .extractResponseVariable(models$ps, data)
  if (!is.numeric(input_obj$A)) {
    if (is.character(input_obj$A)) input_obj$A <- factor(input_obj$A)
    input_obj$A <- unclass(input_obj$A) - 1L
  } else if (!is.integer(input_obj$A)) {
    if (!isTRUE(all.equal(input_obj$A, round(input_obj$A, 0L)))) {
      stop("methods do no support continuous treatments", call. = FALSE)
    }
    input_obj$A <- as.integer(round(input_obj$A, 0L))
  }
  if (!all(input_obj$A %in% c(0L, 1L))) {
    stop("treatment could not be coersced to binary 0/1", call. = FALSE)
  }
  
  attr(input_obj$A, "name") <- deparse(models$ps[[2L]])
  input_obj$psName <- .processModel(data, models$ps)
  
  model_names <- c("mainName", "contName", "psName")
  
  for (nm in setdiff(names(models), c("outcome", "ps"))) {
    .checkNoTreatmentInRHSOnly(models[[nm]], attr(input_obj$A, "name"))
    var_names <- attr(terms(models[[nm]]), "term.labels")
    input_obj[[paste0(nm, "Name")]] <- var_names
    model_names <- c(model_names, paste0(nm, "Name"))
  }
  
  ### Create design matrix containing all covariates
  mega_model <- unique(unlist(input_obj[model_names]))
  mega_model <- mega_model[mega_model != "1"]
  if (length(mega_model) == 0L) mega_model <- "1"
  mega_model <- stats::reformulate(mega_model)
  
  for (i in models) {
    # ensure offset variables are included in the mega_model
    offset_terms <- attr(terms(i), "offset")
    if (!is.null(offset_terms)) {
      offset_vars <- all.vars(attr(terms(i), "variables"))[offset_terms]
      rhs_terms <- attr(terms(mega_model), "term.labels")
      rhs_vars <- unique(c(rhs_terms, offset_vars))
      mega_model <- reformulate(rhs_vars)
    }
  }
  
  input_obj$X <- stats::model.matrix(mega_model, data)[, -1L, drop = FALSE]
  
  ### Storing models for convenience
  input_obj$models <- models
  input_obj$all.model <- mega_model
  
  first <- c("Y", "A", "X", "models", "all.model", "mainName", "contName", "complement", "psName")
  structure(input_obj[c(first, setdiff(names(input_obj), first))], 
            class = "dataInput")
}

.nextData <- function(data, dataInput, models) {
  
  input_obj <- dataInput
  
  ### Process the outcome model
  
  # extract response variable from outcome.model; store as Y
  input_obj$Y <- .extractResponseVariable(models$outcome, data)
  attr(input_obj$Y, "name") <- attr(dataInput$Y, "name")

  input_obj$A <- data[[attr(dataInput$A, "name")]]
  if (!is.numeric(input_obj$A)) {
    if (is.character(input_obj$A)) input_obj$A <- factor(input_obj$A)
    input_obj$A <- unclass(input_obj$A) - 1L
  } else if (!is.integer(input_obj$A)) {
    if (!isTRUE(all.equal(input_obj$A, round(input_obj$A, 0L)))) {
      stop("methods do no support continuous treatments", call. = FALSE)
    }
    input_obj$A <- as.integer(round(input_obj$A, 0L))
  }
  attr(input_obj$A, "name") <- attr(dataInput$A, "name")
  if (!all(input_obj$A %in% c(0L, 1L))) {
    stop("treatment could not be coersced to binary 0/1", call. = FALSE)
  }
  
  ### Create design matrix containing all covariates
  mega_model <- dataInput$all.model
  input_obj$X <- tryCatch(
    stats::model.matrix(mega_model, data)[, -1L, drop = FALSE],
    error = function(e) {
      stop("error while generating design matrix\n\t",
           e$message, call. = FALSE)
    })
  
  input_obj
}

#' Prepare Data for Flexible Outcome and Propensity Modeling
#'
#' Constructs a standardized input object for modeling tools that estimate
#'   outcomes, treatment effects, etc. using user-specified regression
#'   models. The function supports arbitrary combinations of outcome
#'   types and formula-based regression structures,
#'   including interactions and offsets.
#'
#' @param ... One or more `data.frame` objects, each representing a dataset
#'   (e.g., trial and external control). Each must contain the outcome,
#'   treatment, and all covariates referenced in the model formulas.
#' @param models A named list of formula objects. Must contain at minimum:
#'   \describe{
#'     \item{`outcome`}{A formula of the form `Y ~ ...`, where `Y` is the outcome
#'       of interest and the
#'       RHS includes the main effects and interaction terms (if applicable).}
#'     \item{`ps`}{A formula of the form `A ~ ...`, where `A` is the binary
#'       treatment assignment and the RHS defines the propensity score model.
#'       Constant models (e.g., via `offset()`) are supported.}
#'   }
#'   Additional named formulas (e.g., `cf`, `ss`) may be provided
#'   to support estimators that require specialized models. These will be processed
#'   similarly, and their covariate names stored in corresponding elements such as
#'   `cfName` or `ssName`.
#'
#' @return A list (or list of lists, if multiple datasets are provided) with class
#'   `"dataInput"`. Each element contains:
#'   \describe{
#'     \item{`X`}{A design matrix containing all covariates used across all 
#'       model components, excluding the intercept. Variables used in `offset()` 
#'       terms are included if necessary for prediction.}
#'     \item{`Y`}{The response variable, a numeric vector.}
#'     \item{`A`}{A binary treatment vector, coerced to 0/1.}
#'     \item{`mainName`}{Character vector of column names in `X` used in the 
#'       main effects of the outcome model.}
#'     \item{`contName`}{Character vector of column names in `X` used in 
#'       interaction terms with treatment (Z covariates).}
#'     \item{`psName`}{Character vector of column names in `X` used in the 
#'       propensity score model.}
#'     \item{`models`}{The original model list.}
#'     \item{`all.model`}{The full formula used to construct the design matrix `X`.}
#'   }
#'
#' @details
#' This function builds a design matrix that merges all model-specific covariates
#'   into a unified `X`, ensuring consistency for downstream fitting and prediction.
#'
#' The response variable (`Y`) may be a numeric vector (for continuous or binary outcomes).
#'   
#' Treatment variables (`A`) are coerced to integer 0/1 values if not already in that form.
#'   Non-binary treatments or continuous values will trigger an error.
#'
#' The `models` list must include at least `outcome` and `ps`, which define the
#'   outcome regression and the propensity score model, respectively. Additional
#'   formulas may be included (e.g., `ss`, `cf`) to support more
#'   complex estimators; these will be parsed, validated, and stored automatically
#'   with their associated variable names extracted from the design matrix.
#'
#' @examples
#' data("intFRTToy")
#'
#' data_object <- dataInput(intFRTToy.rct,
#'                          intFRTToy.ec,
#'                          models = list(outcome = Y ~ X1 + X2 * A,
#'                                        ps = A ~ X1 * X2))
#'
#' @importFrom stats as.formula model.matrix
#' @export
dataInput <- function(..., models = list()) {
  
  if (!all(c("outcome", "ps") %in% names(models))) {
    stop("`models` must contain elements 'outcome' and 'ps'")
  }
  
  for (i in seq_along(models)) {
    if (!inherits(models[[i]], "formula")) {
      models[[i]] <- tryCatch(stats::as.formula(models[[i]]),
                              error = function(e) {
                                stop("unable to create formula from models$",
                                     names(models)[i], "\n\t",
                                     e$message, call. = FALSE)
                              })
    }
  }
  
  data_objects <- list(...)
  
  stopifnot(
    "at least 1 data.frame must be provided" = length(data_objects) > 0L &&
      all(lapply(data_objects, is.data.frame) |> unlist()),
    "`models$outcome` must be a formula of the form LHS ~ RHS" = 
      inherits(models$outcome, "formula") && length(models$outcome) == 3L,
    "`models$ps` must be a formula of the form LHS ~ RHS" = 
      inherits(models$ps, "formula") && length(models$ps) == 3L
  )
  
  res <- .singleData(data_objects[[1L]], models)

  if (length(data_objects) > 1L) {
    res <- list(res)
    for (i in 2L:length(data_objects)) {
      res[[i]] <- .nextData(data_objects[[i]], res[[1L]], models)
    }
    names(res) <- names(data_objects)
  }
  
  res
}

#' @include stopTests.R
.isViableModel <- function(model, X, model.name) {
  if (!{{.isNumericVector(model, 1L) && isTRUE(all.equal(model, 1))} ||
      {.isCharacterVector(model) && all(model %in% colnames(X))}}) {
    stop("element `$", model.name, "` ",
         "of a dataInput object must be 1L or a character vector of column headers in `$X`",
         call. = FALSE)
  }
  TRUE
}

#' @include stopTests.R
.isDIOnEntry <- function(object, object.name = "object") {
  
  if (missing(object)) stop("`object` must be provided", call. = FALSE)
  
  if (inherits(object, "dataInput")) return(TRUE)
  
  required_elements <- c("X", "Y", "A", "mainName", "contName", "psName")
  if (!is.vector(object, mode = "list") || !all(required_elements %in% names(object))) {
    stop("A dataInput object must be a named list containing elements ",
         paste(required_elements, collapse = ", "), call. = FALSE)
  }
  
  if (!{.isNamedNumericMatrix(object$X) || ncol(object$X) == 0L}) {
    stop("`$X` of a dataInput object must be a matrix with column names",
         call. = FALSE)
  }
  
  .isViableModel(object$mainName, object$X, "mainName")
  .isViableModel(object$contName, object$X, "contName")
  .isViableModel(object$psName, object$X, "psName")
  
  TRUE
}

#' @include stopTests.R
.isDI <- function(object, ...) {
  if (missing(object)) stop("`object` must be provided", call. = FALSE)
  inherits(object, "dataInput")
}

.isReducedDI <- function(object, object.name = "object") {
  
  if (missing(object)) stop("`object` must be provided", call. = FALSE)
  
  required_elements <- c("X", "Y")
  
  if (is.data.frame(object) || !is.list(object) || !all(required_elements %in% names(object))) {
    stop("`", object.name, "` must be a named list containing elements ",
         paste(required_elements, collapse = ", "), call. = FALSE)
  }
  
  if (is.null(object$X) || !{.isNamedNumericMatrix(object$X) || ncol(object$X) == 0L}) {
    stop("`", object.name, "$X` must be a matrix with column names",
         call. = FALSE)
  }
  
  TRUE
}

#' Combine the data object. Note that only the models from di1 are kept.
#' @noRd
.combine <- function(di1, di2) {
  stopifnot(.isDI(di1), .isDI(di2))
  new_d <- di1
  
  add_0_to_di1 <- setdiff(colnames(di2$X), colnames(di1$X))
  if (length(add_0_to_di1) > 0L) {
    mat <- matrix(NA_real_, nrow = nrow(di1$X), ncol = length(add_0_to_di1),
                  dimnames = list(NULL, add_0_to_di1))
    di1$X <- cbind(di1$X, mat)
  }
  
  add_0_to_di2 <- setdiff(colnames(di1$X), colnames(di2$X))
  if (length(add_0_to_di2) > 0L) {
    mat <- matrix(NA_real_, nrow = nrow(di2$X), ncol = length(add_0_to_di2),
                  dimnames = list(NULL, add_0_to_di2))
    di2$X <- cbind(di2$X, mat)
  }
  
  idx <- match(colnames(di1$X), colnames(di2$X))
  new_d$X <- rbind(di1$X, di2$X[, idx, drop = FALSE])
  
  new_d$Y <- c(di1$Y, di2$Y)
  attr(new_d$Y, "name") <- attr(di1$Y, "name")
  new_d$A <- c(di1$A, di2$A)
  attr(new_d$A, "name") <- attr(di1$A, "name")
  class(new_d) <- sort(unique(c(class(di1), class(di2))))
  new_d
}

.subset <- function(di, subset) {
  di$X <- di$X[subset, , drop = FALSE]
  nm <- attr(di$Y, "name")
  di$Y <- di$Y[subset]
  attr(di$Y, "name") <- nm
  nm <- attr(di$A, "name")
  di$A <- di$A[subset]
  attr(di$A, "name") <- nm
  di
}

#' @keywords internal
as.data.frame.dataInput <- function(x, row.names = NULL, optional = FALSE, ...) {
  df <- as.data.frame(x$X)
  df[[attr(x$Y, "name")]] <- x$Y
  df[[attr(x$A, "name")]] <- x$A
  df
}

.formula <- function(data, RHS, LHS, comp = FALSE) {
  
  if (length(RHS) == 1L && RHS %in% names(data$models)) {
    # taking from user provided input
    form <- data$models[[RHS]]
    if (length(form) == 2L) {
      form <- stats::reformulate(deparse(form[[2]]), response = LHS)
    }
  } else {
    covariates <- unique(unlist(data[RHS]))
    if (comp && data$complement && all(RHS == "mainName")) {
      # if complement model provided and allowed, add model is main effects
      # add contrasts. This mean that outcome model was specified as
      # Y ~ f_me(X) + I(1-A) f_cont(X); so if A = 1, comp should always be 
      # false and model is f_me(X); 
      # if A = 0, comp should always be true and model will be f_me(X) + f_cont(X)
      covariates <- unique(c(covariates, unlist(data$contName)))
    }
    if (is.null(covariates)) covariates <- "1"
    if (!is.character(covariates)) covariates <- as.character(covariates)
    form <- stats::reformulate(covariates, response = LHS)
  }
  form
}