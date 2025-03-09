.newVariableName <- function(existing, proposed, max.length = 10L) {
  variable_name <- proposed
  while (variable_name %in% existing) {
    variable_name <- paste(sample(letters, max.length, TRUE), collapse = "")
  }
  variable_name
}

.adjustModelCoding <- function(model.names, available.covariates) {
  if (is.null(model.names)) {
    model.names <- available.covariates
  } else if (is.numeric(model.names)) {
    model.names <- NULL
  } else {
    if (!all(model.names %in% available.covariates)) {
      stop("unrecognized model covariate provided", call. = FALSE)
    }
  }
  model.names
}

.processDataInput <- function(data, response.name, treatment.name) {
  
  # Shift from default coding of intercept only models as 1 => NULL and
  # NULL => all covariates
  models <- c("mainName", "contName", "psName", "ssName", "cfName")
  data[models] <- lapply(data[models], .adjustModelCoding, colnames(data$X))

  # identify a unique response variable name
  response_name <- .newVariableName(colnames(data$X), response.name)
  # identify a unique treatment variable name
  tx_name <- .newVariableName(c(colnames(data$X), response_name), treatment.name)

  data$response.name <- response_name
  data$tx.name <- tx_name
  
  class(data) <- c("processed", class(data))

  data
}

.isViableProcessedModel <- function(model, X, model.name) {
  if (!{is.null(model) ||
      {.isCharacterVector(model) && all(model %in% colnames(X))}}) {
    stop("element `$", model.name, "` ",
         "of a processed dataInput object must be NULL or a character vector of column headers in `$X`",
         call. = FALSE)
  }
  TRUE
}

#' @include stopTests.R
.isDIProcessed <- function(object, object.name = "object") {
  
  if (missing(object)) stop("`object` must be provided", call. = FALSE)
  
  if (inherits(object, "processed") && inherits(object, "dataInput")) return(TRUE)
  
  required_elements <- c("X", "Y", "A", "mainName", "contName", "psName", 
                         "ssName", "cfName", "complement")

  if (!inherits(object, "list") || !all(required_elements %in% names(object))) {
    stop("A processed dataInput object must be a named list containing elements ",
         paste(required_elements, collapse = ", "), call. = FALSE)
  }
  
  if (!{.isNamedNumericMatrix(object$X) || ncol(object$X) == 0L}) {
    stop("`$X` of a processed dataInput object must be a matrix with column names",
         call. = FALSE)
  }
  
  if (!.isLogicalVector(object$complement, 1L)) {
    stop("`$complement` of a processed dataInput object must be a logical", call. = FALSE)
  }
  
  .isViableProcessedModel(object$mainName, object$X, "mainName")
  .isViableProcessedModel(object$contName, object$X, "contName")
  .isViableProcessedModel(object$psName, object$X, "psName")
  .isViableProcessedModel(object$ssName, object$X, "ssName")
  .isViableProcessedModel(object$cfName, object$X, "cfName")
  
  TRUE
}
