#' Ensure that there is no treatment variable on RHS of formula
#' 
#' @noRd
#' @param model A formula.
#' @param tx.name A character string
#' @keywords internal
.checkNoTreatmentInRHSOnly <- function(model, tx.name) {
  
  stopifnot(inherits(model, "formula"), .isCharacterVector(tx.name, 1L))
  
  rhs <- if (length(model) == 3L) model[[3L]] else model[[2L]]
  
  covariates <- unique(all.vars(rhs))
  
  if (tx.name %in% covariates) {
    stop("treatment variable '", tx.name, "' should not appear in the RHS-only model:\n  ",
         deparse(model), call. = FALSE)
  }
  invisible(NULL)
}


#' Extract response variable from provided formula
#'
#' Note: It is assumed that all NA processing has occured prior to calling
#'   this function, thus ensuring that the extracted response will be of the
#'   dimension as all covariate matrices.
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
  
  if (survival::is.Surv(response)) return(response)
  
  if (!is.atomic(response) || is.matrix(response)) {
    stop("response variable must be a vector object", call. = FALSE)
  }
  
  response
}

#' Process `outcome.model` to identify main effects and contrast components
#'
#' @noRd
#' @param outcome.model A formula object.
#' @param ps.model A formula object of the form LHS ~ RHS. Used to extract
#'   variable name of treatment.
#'
#' @returns A list object. Element ME contains a formula representation of the
#'   main effect model. Element CO contains a formula representation of the
#'   Z for the HTE. Element comp is TRUE if outcome model used I(1-A) rather
#'   than A; FALSE otherwise.
#'
#' @importFrom stats as.formula terms
#' @keywords internal
.separateRoles <- function(outcome.model, ps.model) {
  
  stopifnot(
    "`outcome.model` must be a formula" = 
      !missing(outcome.model) &&
      inherits(outcome.model, "formula"),
    "`ps.model` must be a formula of the form LHS ~ RHS" = 
      !missing(ps.model) &&
      inherits(ps.model, "formula") && 
      length(ps.model) == 3L)
  
  avar <- deparse(ps.model[[2L]])
  
  outcome_labels <- attr(stats::terms(outcome.model), "term.labels")
  
  if (length(outcome_labels) == 0L) {
    warning("no treatment variable in `outcome.model`; assumed HTE ~ ", avar, "\n", 
            call. = FALSE)
    outcome_labels <- avar
  }
  
  vars_per_term <- lapply(outcome_labels, function(x) all.vars(str2lang(x)))
  
  depend_on_tx <- vapply(vars_per_term, 
                         function(x) avar %in% x,
                         logical(1L))
  
  main_effect_terms <- outcome_labels[!depend_on_tx]
  if (is.null(main_effect_terms) || length(main_effect_terms) == 0L)
    main_effect_terms <- "1"

  main_effect_terms <- stats::reformulate(main_effect_terms, response = NULL, env = baseenv())
  .checkNoTreatmentInRHSOnly(main_effect_terms, avar)
  
  contrast_terms <- outcome_labels[depend_on_tx]
  
  if (is.null(contrast_terms) || length(contrast_terms) == 0L) {
    warning("no treatment variable in `outcome.mode`; assumed HTE ~ ", avar, "\n",
            call. = FALSE)
    contrast_terms <- avar
  }
  contrast_terms <- gsub(" ", "", contrast_terms)

  has_comp <- any(grepl(paste0("I\\(1-", avar, "\\)"), contrast_terms))
  
  which_tr <- avar
  if (has_comp) which_tr <- paste0("I\\(1-", avar, "\\)")
  
  # first covariate
  contrast_terms <- gsub(paste0("^", which_tr, ":"), "", contrast_terms)
  # last covariate
  contrast_terms <- gsub(paste0(":", which_tr, "$"), "", contrast_terms)
  # middle covariate
  contrast_terms <- gsub(paste0(":", which_tr, ":"), ":", contrast_terms)
  # only covariate
  contrast_terms <- gsub(paste0("^", which_tr, "$"), "1", contrast_terms)

  contrast_terms <- stats::reformulate(contrast_terms, response = NULL, env = baseenv())
  tryCatch(
    .checkNoTreatmentInRHSOnly(contrast_terms, avar),
    error = function(e) {
      stop("unable to separate treatement variable; model can include either A or I(1-A), not both",
           call. = FALSE)
    })
  
  list("ME" = main_effect_terms, "CO" = contrast_terms, "comp" = has_comp)
  
}

#' Prepare Required Data Inputs for Primary Tools For a Single data.frame
#'
#' Provided a data.frame and models,
#'   generates a list in the format required by the primary tool.
#'   
#' Note that in creating the mega model the na.action is na.omit, so this
#'   is a cleaning step
#'
#' @noRd
#' @param data A data.frame object. Must contain the outcome of 
#'   interest, the treatment, and all model covariates.
#' @param models A named list containing all required models.
#'
#' @returns A list, object appropriately formatted for use 
#'   as input to in \code{analysis()}.
#'   \itemize{
#'     \item \code{data}: The user provided data.frame cleaned to exclude NA.
#'     \item \code{Y} The response vector.
#'     \item \code{A} The treatment vector.
#'     \item \code{models} A named list of the models.
#'     \item \code{roles} A names list of the rmst components.
#'     \item \code{mega.model} A concatenation of all models.
#'     \item \code{n} The number of rows in data.
#'   }
#'
#'
#' @keywords internal
.singleData <- function(data, models) {
  
  # extract all variables from models and construct a model.frame to identify
  # rows that will be omitted.
  mega_vars <- lapply(models, all.vars) |> unlist() |> unique()
  mega_terms <- lapply(models, 
                       function(m) attr(stats::terms(m), "term.labels")) |> unlist() |> unique()
  mega_vars <- {c(mega_vars, mega_terms)} |> unique()
  mega_model <- if (length(mega_vars) > 0L) {
    stats::reformulate(mega_vars, env = baseenv()) 
  } else {
    ~ 1
  }
  mf <- stats::model.frame(mega_model, 
                           data = data, 
                           na.action = stats::na.omit)
  
  # use the model.frame to identify the rows that will need to be omitted and
  # modify provided data.frame
  omit <- attr(mf, "na.action")
  data <- data[setdiff(seq_len(nrow(data)), omit), , drop = FALSE]
  
  ### If provided, process the outcome model to identify roles
  
  if (!is.null(models$outcome)) {
    # identify main effects and contrast components
    rmst_components <- .separateRoles(models$outcome, models$ps)
    roles <- list(
      "main" = rmst_components$ME,
      "cont" = rmst_components$CO,
      "complement" = rmst_components$comp)
  } else {
    roles <- list("main" = NA, "cont" = NA, "complement" = FALSE)
  }
  
  # extract response variable from outcome; store as Y
  Y <- .extractResponseVariable(models$outcome, data) |> unname()
  attr(Y, "name") <- deparse(models$outcome[[2L]])
  
  ## it absolutely must be a survival object here
#  if (!survival::is.Surv(Y)) 
#    stop("the LHS of the pc model must be a Surv object", call. = FALSE)
#  attr(Y, "name") <- "ySurv"
  
  # extract response variable from models$ps; store as A
  # because we are requiring a 3 element formula, can safely extract the 2nd element
  # treatment; coerce to {0,1}
  tvar <- deparse(models$ps[[2L]])
  A <- data[[tvar]] |> unname()
  
  if (is.factor(A)) {
    if (nlevels(A) > 2L) stop("treatment factor must have no more than 2 levels", call. = FALSE)
    A <- as.integer(A) - 1L
  } else if (is.character(A)) {
    fA <- factor(A)
    if (nlevels(fA) > 2L) stop("treatment must have no more than 2 unique values", call. = FALSE)
    A <- as.integer(fA) - 1L
  } else {
    if (!isTRUE(all.equal(A, round(A)))) stop("continuous treatments not supported", call. = FALSE)
    A <- as.integer(round(A))
    if (!all(A %in% 0:1)) stop("treatment must be binary 0/1")
  }
  attr(A, "name") <- tvar
  
  di <- list()
  di$data <- data
  di$Y <- Y
  di$A <- A
  di$models <- models
  di$roles <- roles
  di$mega.model <- mega_model
  di$n <- nrow(data)
  
  structure(di, class = "dataInput")
}

# simplified initialization step used when more than 1 dataset
# is provided in call to dataInput()
.nextData <- function(data, dataInput, models = dataInput$models) {
  
  stopifnot(inherits(dataInput, "dataInput"))
  
  # Only the treatment indicator can be inferred for external controls.
  tvar <- attr(dataInput$A, "name")
  if (is.null(tvar))
    stop("a name has been dropped; contact developer", call. = FALSE)
  required <- setdiff(all.vars(dataInput$mega.model), tvar)
  missing_vars <- setdiff(required, names(data))
  if (length(missing_vars) > 0L) {
    stop("External data are missing required columns: ",
         paste(missing_vars, collapse = ", "), call. = FALSE)
  }
  if (!tvar %in% names(data)) {
    message("Setting missing external treatment column '", tvar, "' to zero.")
    data[[tvar]] <- numeric(nrow(data))
  }
  
  mf <- stats::model.frame(dataInput$mega.model, 
                           data = data, 
                           na.action = stats::na.omit)
  # use model.frame to identify rows that need to be omitted
  omit <- attr(mf, "na.action")
  data <- data[setdiff(seq_len(nrow(data)), omit), , drop = FALSE]
  
  # extract Y and A
  Ynew <- .extractResponseVariable(models$outcome, data) |> unname()
#  if (!survival::is.Surv(Ynew)) 
#    stop("the LHS of the pc model must be a Surv object", call. = FALSE)
  attr(Ynew, "name") <- attr(dataInput$Y, "name")
  
  Anew <- data[[tvar]] |> unname()
  
  # treatment; coerce to {0,1}
  if (is.factor(Anew)) {
    if (nlevels(Anew) > 2L) 
      stop("treatment factor must have no more than 2 levels", call. = FALSE)
    Anew <- as.integer(Anew) - 1L
  } else if (is.character(Anew)) {
    fA <- factor(Anew)
    if (nlevels(fA) > 2L) 
      stop("treatment must have no more than 2 unique values", call. = FALSE)
    Anew <- as.integer(fA) - 1L
  } else {
    if (!isTRUE(all.equal(Anew, round(Anew)))) 
      stop("continuous treatments not supported", call. = FALSE)
    Anew <- as.integer(round(Anew))
    if (!all(Anew %in% 0:1)) stop("treatment must be binary 0/1")
  }
  attr(Anew, "name") <- tvar
  
  # build a dataInput for the new data
  di <- list()
  di$data <- data
  di$Y <- Ynew
  di$A <- Anew
  di$models <- dataInput$models
  di$roles <- dataInput$roles
  di$mega.model <- dataInput$mega.model
  di$n <- nrow(data)
  
  structure(di, class = "dataInput")

}



#' Prepare Data for Flexible Modeling
#'
#' Constructs a standardized input object for modeling tools that estimate
#'   outcomes, treatment effects, etc. using user-specified regression
#'   models. The function supports arbitrary combinations of outcome
#'   types and formula-based regression structures,
#'   including interactions and offsets.
#'
#' @param ... One or more `data.frame` objects, with trial data first.
#'   Every dataset must contain the outcome and all covariates referenced
#'   in the model formulas. The trial must also contain the treatment
#'   column named on the left-hand side of `ps`. If an external control
#'   dataset omits this column, `dataInput()` sets it to zero for all rows.
#' @param models A named list of formula objects. Must contain at minimum:
#'   \describe{
#'     \item{`outcome`}{A formula of the form `Y ~ m + A:c`, where the
#'     LHS is a continuous or binary vector and the
#'     RHS defines the outcome model.}
#'     \item{`ps`}{A formula of the form `A ~ ...`, where `A` is the binary
#'       treatment assignment and the RHS defines the propensity score model.
#'       Constant models (e.g., via `offset()`) are supported.}
#'   }
#'   Additional named formulas (e.g., `rmst`) may be provided
#'   to support estimators that require specialized models.
#'
#' @return A list (or list of lists, if multiple datasets are provided) with class
#'   `"dataInput"`. Each element contains:
#'   \describe{
#'     \item{`data`}{The input data after omitting rows with missing
#'       values in the model variables.}
#'     \item{`Y`}{The response vector from the outcome model.}
#'     \item{`A`}{A binary treatment vector, coerced to 0/1.}
#'     \item{`roles`}{A list of term labels for specific components of the rmst. 
#'       Also indicates of complement of treatment used.}
#'     \item{`models`}{The original model list.}
#'     \item{`mega.model`}{A formula containing all model variables.}
#'     \item{`n`}{The number of rows in data.}
#'   }
#'
#' @details
#' Treatment variables (`A`) are coerced to integer 0/1 values if not already in that form.
#'   Non-binary treatments or continuous values will trigger an error.
#'
#' The `models` list must include at least `outcome` and `ps`, which define the
#'   outcome and the propensity score model, respectively. 
#'   Additional formulas may be included (e.g., `ss`, `cf`) to support more
#'   complex estimators.
#'
#' @examples
#' data("intFRTToy")
#'
#' data_object <- dataInput(intFRTToy.rct,
#'                          models = list(ps = A ~ 1,
#'                                        outcome = Y ~ X1 + X2 * A))
#'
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
is.dataInput <- function(object, ...) {
  if (missing(object)) stop("`object` must be provided", call. = FALSE)
  inherits(object, "dataInput")
}

#' Convert the data.frame version to model matrices. Note that intercepts
#'   are not kept
#' 
#' @noRd
#' @param di A dataInput object
#' 
#' @returns a dataInput.MM object
#' @keywords internal
.convertToModelMatrix <- function(di) {
  
  mm <- matrix(0.0, nrow = nrow(di$data), ncol = 0L)
  for (i in seq_along(di$models)) {
    # create design matrix for model i
    tmp <- stats::model.matrix(stats::update.formula(di$models[[i]],  ~ . - 1), di$data)
    
    # if there is an offset in the model, stop with error -- not allowed at this time
    if (!is.null(attr(stats::terms(di$models[[i]]), "offset"))) 
      stop("offset(.) is currently not supported", call. = FALSE)
    
    # bind the columns of the design matrix that have not yet been added
    mm <- cbind(mm, tmp[, setdiff(colnames(tmp), colnames(mm)), drop = FALSE])
    
    # models are converted to indices of the full design matrix
    di$models[[i]] <- match(colnames(tmp), colnames(mm))
  }
  
  role_formula_names <- intersect(names(di$roles), c("main", "cont"))
  for (nm in role_formula_names) {
    if (!is.null(attr(stats::terms(di$roles[[nm]]), "offset"))) 
      stop("offset(.) is currently not supported", call. = FALSE)
    
    tmp <- stats::model.matrix(stats::update.formula(di$roles[[nm]], ~ . - 1), di$data)
    
    mm <- cbind(mm, tmp[, setdiff(colnames(tmp), colnames(mm)), drop = FALSE])
    di$roles[[nm]] <- match(colnames(tmp), colnames(mm))
  }
  di$X <- mm
  di$data <- NULL
  di$n <- nrow(di$X)
  
  class(di) <- c("MM", class(di))
  di
}

#' @include stopTests.R
is.dataInput.MM <- function(object, ...) {
  if (missing(object)) stop("`object` must be provided", call. = FALSE)
  inherits(object, "dataInput") && inherits(object, "MM")
}



#' @export
as.data.frame.dataInput <- function(x, ..., model) {
  if (inherits(x, "MM")) {
    if (missing(model)) 
      stop("`model` must be provided; contact developer", call. = FALSE)
    
    idx <- if (model %in% names(x$roles)) {
      x$roles[[model]]
    } else if (model %in% names(x$models)) {
      x$models[[model]]
    } else {
      stop("unknown `model` name: ", model, call. = FALSE)
    }
    data.frame(stats::setNames(list(x$Y), attr(x$Y, "name")),
               stats::setNames(list(x$A), attr(x$A, "name")),
               as.data.frame(x$X[, idx, drop = FALSE]),
               check.names = FALSE)
  } else {
    res <- x$data
    res[[attr(x$Y, "name")]] <- x$Y
    res[[attr(x$A, "name")]] <- x$A
    res
  }
}

.na_like <- function(x, n) {
  if (is.factor(x)) return(factor(rep(levels(x)[1L], n), levels = levels(x)))
  if (is.integer(x)) return(rep(0L, n))
  if (is.numeric(x)) return(rep(0.0, n))
  if (is.logical(x)) return(rep(FALSE, n))
  # fallback
  vector(mode = storage.mode(x), length = n)
}

.pad_df_cols <- function(df, all_cols, prototypes) {
  for (nm in setdiff(all_cols, names(df))) {
    df[[nm]] <- .na_like(prototypes[[nm]], nrow(df))
  }
  df[all_cols]
}


#' Combine the data objects. Note that only the models from di1 are kept.
#' Combine two dataInput objects (rows), keeping di1's models/roles
#' columns are reconciled by name: zero-filled and reordered.
#' @noRd
.combine <- function(di1, di2) {
  
  stopifnot(is.dataInput(di1), is.dataInput(di2))
  
#  if (!identical(survival::is.Surv(di1$Y), survival::is.Surv(di2$Y)))
#    stop("outcome types differ (Surv vs non-Surv).", call. = FALSE)
  
  res <- di1
  
  res$Y <- c(di1$Y, di2$Y)
  attr(res$Y, "name") <- attr(di1$Y, "name")
  
  res$A <- c(di1$A, di2$A)
  attr(res$A, "name") <- attr(di1$A, "name")
  if (inherits(di1, "MM") && inherits(di2, "MM")) {
    
    c1 <- colnames(di1$X)
    c2 <- colnames(di2$X)
    
    # zero-fill missing columns in di2
    if (length(setdiff(c1, c2)) > 0L) {
      add <- setdiff(c1, c2)
      di2$X <- cbind(di2$X, 
                     matrix(0.0, nrow = nrow(di2$X),
                            ncol = length(add),
                            dimnames = list(NULL, add)))
    }
    # order according to di1$X
    X2 <- di2$X[, c1, drop = FALSE]
    
    res$X <- rbind(di1$X, X2)
    res$n <- nrow(res$X)
  } else if (is.data.frame(di1$data) && is.data.frame(di2$data)) {
    c1 <- colnames(di1$data)
    d2 <- .pad_df_cols(di2$data, c1, di1$data)
    res$data <- rbind(di1$data, d2)
    res$n <- nrow(res$data)
  } else {
    print(inherits(di1, "MM"))
    print(inherits(di2, "MM"))
    print(is.data.frame(di1$data))
    print(is.data.frame(di2$data))
    stop("mixing data structures is not supported; contact developer", call. = FALSE)
  }
  
  class(res) <- class(di1)
  
  res
}

#' Subset a dataInput object
#' 
#' @noRd
#' @param di A dataInput object
#' @param subset A TRUE/FALSE vector or vector of indices
#' 
#' @returns A dataInput object
.subset <- function(di, subset) {
  stopifnot(is.dataInput(di), {is.logical(subset) || is.integer(subset)})
  
  if (inherits(di, "MM")) {
    if (.isLogicalVector(subset)) {
      stopifnot("subset must be a logical vector or a vector of indices" = 
                  length(subset) == nrow(di$X))
    }
    if (.isIntegerLikeVector(subset)) {
      stopifnot("subset must be a vector of indices" = 
                  max(subset) <= nrow(di$X))
    }
    di$X <- di$X[subset, , drop = FALSE]
    di$n <- nrow(di$X)
  } else {
    if (.isLogicalVector(subset)) {
      stopifnot("subset must be a logical vector or a vector of indices" = 
                  length(subset) == nrow(di$data))
    }
    if (.isIntegerLikeVector(subset)) {
      stopifnot("subset must be a vector of indices" = 
                  max(subset) <= nrow(di$data))
    }
    di$data <- di$data[subset, , drop = FALSE]
    di$n <- nrow(di$data)
  }
  
  nm <- attr(di$Y, "name")
  di$Y <- di$Y[subset]
  attr(di$Y, "name") <- nm
  if (is.factor(di$Y)) di$Y <- droplevels(di$Y)
  
  nm <- attr(di$A, "name")
  di$A <- di$A[subset]
  attr(di$A, "name") <- nm
  if (is.factor(di$A)) di$A <- droplevels(di$A)
  
  di
}

#' Add a new column to the design matrix or data.frame
#' 
#' @noRd
#' @param di A dataInput or dataInput.MM object
#' @param vec A vector. The values to add.
#' @param nm A character. The column header for the new variable
#' 
#' @returns A dataInput or dataInput.MM object with the vector added to
#'  X or data element
#' @keywords internal
.add <- function(di, vec, nm) {
  
  if (inherits(di, "MM")) {
    if (length(vec) != nrow(di$X)) stop("inappropriate length vector")
    di$X <- cbind(di$X, vec)
    colnames(di$X)[ncol(di$X)] <- nm
  } else {
    if (length(vec) != nrow(di$data)) stop("inappropriate length vector")
    di$data[[nm]] <- vec
  }
  di
}

#' Retrieve a specific model formula
#' 
#' @noRd
#' @param data The dataInput object
#' @param RHS A character. Must be a "role" or a "model"
#' @param LHS A character. The outcome variable.
#' 
#' @returns A formula object
.formula <- function(data, RHS, LHS) {
  
  if (inherits(data, "MM")) {
    if (length(RHS) == 1L && RHS %in% names(data$models)) {
      # RHS is the name of a formula provided by the user when creating dataInput
      form <- colnames(data$X)[data$models[[RHS]]]
    } else if (length(RHS) == 1L && RHS %in% names(data$roles)) {
      # RHS is the name of a formula provided by the user when creating dataInput
      form <- colnames(data$X)[data$roles[[RHS]]]
    } else {
      stop("unsupported model specified; contact developer ", RHS, call. = FALSE)
    }
    
    form <- stats::reformulate(form, response = LHS)
    return(form)
  } else {
    if (length(RHS) == 1L && RHS %in% names(data$models)) {
      # RHS is the name of a formula provided by the user when creating dataInput
      form <- data$models[[RHS]]
    } else if (length(RHS) == 1L && RHS %in% names(data$roles)) {
      # RHS is the name of a formula provided by the user when creating dataInput
      form <- data$roles[[RHS]]
    } else {
      stop("unsupported model specified; contact developer ", RHS, call. = FALSE)
    }
    
    if (length(form) == 2L) {
      form <- stats::reformulate(deparse(form[[2L]]), response = LHS)
    } else {
      form <- stats::reformulate(deparse(form[[3L]]), response = LHS)
    }
    return(form)
  }
  
}
