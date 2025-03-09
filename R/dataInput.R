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
    warning(rep("! ", 10L), "\n",
            "`outcome.model` is intercept only; \n",
            "assuming intercept only for main effects model and Z for HTE\n",
            rep("! ", 10L), call. = FALSE)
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
    
    warning(rep("! ", 10L), "\n",
            "unable to identify treatment variable in `outcome.model`\n",
            "assuming intercept only Z for HTE\n",
            rep("! ", 10L), call. = FALSE)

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
  X <- stats::model.matrix(model, data)
  if (attr(stats::terms(model), "intercept") == 1L) {
    X <- X[, -1L, drop = FALSE]
  }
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
#' @param s.model A formula object. The sampling score model. LHS is ignored
#'   if provided.
#' @param cf.model A formula object. The conformal score model. LHS is ignored
#'   if provided.
#'
#' @returns A list, object appropriately formatted for use 
#'   as input to in \code{intFRT()}.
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
#'     \item \code{cfName} The column headers of X defining the sampling score
#'       model or 1, indicating an intercept-only model.
#'     \item \code{ssName} The column headers of X defining the conformal score
#'       model or 1, indicating an intercept-only model.
#'     \item \code{complement} A logical indicating of contName is prefixed with
#'       A (FALSE) or I(1-A) (TRUE).
#'   }
#'
#'
#' @importFrom stats model.matrix terms
#' @keywords internal
.singleData <- function(data, outcome.model, ps.model, ss.model, cf.model) {
  
  input_obj <- list()
  
  # extract response variable from outcome.model; store as Y
  input_obj$Y <- .extractResponseVariable(outcome.model, data)
  
  # extract response variable from ps.model; store as A
  # because we are requiring a 3 element formula, can safely extract the 2nd element
  input_obj$A <- .extractResponseVariable(ps.model, data)
  
  # process outcome.model to identify main effects and contrast components
  outcome_components <- .separateOutcomeModel(outcome.model, ps.model)
  
  input_obj$mainName <- .processModel(data, outcome_components$ME)
  input_obj$contName <- .processModel(data, outcome_components$CO)  
  input_obj$psName <- .processModel(data, ps.model)
  input_obj$ssName <- .processModel(data, ss.model)
  input_obj$cfName <- .processModel(data, cf.model)
  
  mega_model <- c(input_obj$mainName, input_obj$contName, 
                  input_obj$psName, 
                  input_obj$ssName, input_obj$cfName) |> unique()
  mega_model <- mega_model[mega_model != "1"]
  if (length(mega_model) == 0L) mega_model <- "1"
  mega_model <- stats::as.formula(paste("~", paste(mega_model, collapse = " + ")))
  input_obj$X <- stats::model.matrix(mega_model, data)[, -1L, drop = FALSE]

  input_obj$complement <- outcome_components$comp
  class(input_obj) <- c("dataInput", class(input_obj))
  input_obj
}

#' Prepare Required Data Inputs for Primary Tools
#'
#' Provided a data.frame and models for the outcome and propensity regressions,
#'   generates a list in the format required by the primary tool.
#'
#' @param ... One or more data.frame objects. Each must contain the outcome of 
#'   interest, the treatment, and all model covariates.
#' @param outcome.model A formula object. Must be of the form LHS ~ RHS. The
#'   LHS is the outcome of interest. The RHS defines the main effects model and
#'   the Z covariates of the treatment effect function; i.e., of the form
#'   LHS ~ main_effects + treatment_variable * Z.
#' @param ps.model A formula object. The propensity score model. Must be of the 
#'   form LHS ~ RHS, where LHS is the treatment variable.
#' @param q.model A formula object. The sampling score model. LHS is ignored
#'   if provided.
#' @param cf.model A formula object. The conformal score model. LHS is ignored
#'   if provided.
#'
#' @returns A list, one element for each data.frame provided as input. 
#'   Each element is itself a list object appropriately formatted for use 
#'   as input to in \code{intFRT()}.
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
#'     \item \code{cfName} The column headers of X defining the sampling score
#'       model or 1, indicating an intercept-only model.
#'     \item \code{ssName} The column headers of X defining the conformal score
#'       model or 1, indicating an intercept-only model.
#'     \item \code{complement} A logical indicating of contName is prefixed with
#'       A (FALSE) or I(1-A) (TRUE).
#'   }
#'
#' @examples
#' data("intFRTToy")
#'
#' data_object <- dataInput(intFRTToy.rct,
#'                          intFRTToy.ec,
#'                          outcome.model = Y ~ X1 + X2 * A,
#'                          ps.model = A ~ X1 * X2,
#'                          ss.model = ~ X2,
#'                          cf.model = ~ X1)
#'
#' data_object <- dataInput(intFRTToy.rct,
#'                          intFRTToy.ec,
#'                          outcome.model = Y ~ X1 + X2 * I(1-A),
#'                          ps.model = A ~ X1 * X2,
#'                          ss.model = ~ X2,
#'                          cf.model = ~ X1)
#'
#' @importFrom stats as.formula model.matrix
#' @export
dataInput <- function(..., outcome.model, ps.model, 
                      ss.model = NULL, cf.model = NULL) {

  if (!missing(outcome.model) && !inherits(outcome.model, "formula")) {
    outcome.model <- tryCatch(stats::as.formula(outcome.model),
                              error = function(e) {
                                stop("unable to create formula from `outcome.model`",
                                     e$message, call. = FALSE)
                              })
  }
  
  if (!missing(ps.model) && !inherits(ps.model, "formula")) {
    ps.model <- tryCatch(stats::as.formula(ps.model),
                         error = function(e) {
                           stop("unable to create formula from `ps.model`",
                                e$message, call. = FALSE)
                         })
  }
  
  if (is.null(ss.model)) ss.model <- ~ 1
  if (is.null(cf.model)) cf.model <- ~ 1
  
  if (!inherits(ss.model, "formula")) {
    ss.model <- tryCatch(stats::as.formula(ss.model),
                        error = function(e) {
                          stop("unable to create formula from `ss.model`",
                               e$message, call. = FALSE)
                        })
  }
  
  if (!inherits(cf.model, "formula")) {
    cf.model <- tryCatch(stats::as.formula(cf.model),
                         error = function(e) {
                           stop("unable to create formula from `cf.model`",
                                e$message, call. = FALSE)
                         })
  }
  
  data_objects <- list(...)

  stopifnot(
    "at least 1 data.frame must be provided" = length(data_objects) > 0L &&
      all(lapply(data_objects, is.data.frame) |> unlist()),
    "`outcome.model` must be a formula of the form LHS ~ RHS" = !missing(outcome.model) &&
      inherits(outcome.model, "formula") && length(outcome.model) == 3L,
    "`ps.model` must be a formula of the form LHS ~ RHS" = !missing(ps.model) &&
      inherits(ps.model, "formula") && length(ps.model) == 3L,
    "`ss.model` must be a formula" = inherits(ss.model, "formula") && 
      length(ss.model) >= 2L,
    "`cf.model` must be a formula" = inherits(cf.model, "formula") && 
      length(cf.model) >= 2L
  )

  res <- lapply(data_objects, .singleData, outcome.model = outcome.model, 
                ps.model = ps.model, ss.model = ss.model, cf.model = cf.model)
  
  if (length(data_objects) == 1L) res <- res[[1L]]
  res
  
}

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
.isDI <- function(object, object.name = "object") {

  if (missing(object)) stop("`object` must be provided", call. = FALSE)
  
  if (inherits(object, "dataInput")) return(TRUE)

  required_elements <- c("X", "Y", "A", "mainName", "contName", "psName", 
                         "ssName", "cfName", "complement")

  if (!is.vector(object, mode = "list") || !all(required_elements %in% names(object))) {
    stop("A dataInput object must be a named list containing elements ",
         paste(required_elements, collapse = ", "), call. = FALSE)
  }

  if (!{.isNamedNumericMatrix(object$X) || ncol(object$X) == 0L}) {
    stop("`$X` of a dataInput object must be a matrix with column names",
         call. = FALSE)
  }
  
  if (!.isLogicalVector(object$complement, 1L)) {
    stop("`$complement` of a dataInput object must be a logical", call. = FALSE)
  }

  .isViableModel(object$mainName, object$X, "mainName")
  .isViableModel(object$contName, object$X, "contName")
  .isViableModel(object$psName, object$X, "psName")
  .isViableModel(object$ssName, object$X, "ssName")
  .isViableModel(object$cfName, object$X, "cfName")
  
  TRUE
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

.combine <- function(di1, di2) {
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
  new_d$X <- rbind(di1$X, di2$X[, idx])
  
  new_d$Y <- c(di1$Y, di2$Y)
  new_d$A <- c(di1$A, di2$A)
  class(new_d) <- sort(unique(c(class(di1), class(di2))))
  new_d
}

.subset <- function(di, subset) {
  di$X <- di$X[subset, , drop = FALSE]
  di$Y <- di$Y[subset]
  di$A <- di$A[subset]
  di
}