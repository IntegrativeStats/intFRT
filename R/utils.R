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

.conformalControls <- function(input.list) {
  default_list <- list("type" = "cv+",
                       "score" = "AR",
                       "method" = "glm",
                       "cv.folds" = 10L,
                       "split.train" = 0.75,
                       "k" = 2L,
                       "tau" = 0.05)
  
  default_list[names(input.list)] <- input.list
  
  default_list$type <- match.arg(default_list$type, 
                                 c("cv+", "split", "full", "jackknife+"))
  default_list$score <- match.arg(default_list$score, 
                                  c("AR", "localAR", "CQR", "NN"))
  
  if (default_list$score == "CQR") {
    default_list$method <- match.arg(default_list$method, c("rf", "rq"))
    if (!.isNumericVector(default_list$tau, 1L)) {
      stop("Only 1 tau can be specified for CQR conformal procedure", call. = FALSE)
    }
  } else if (default_list$score == "NN") {
    default_list$method <- NULL
    if (!.isIntegerLikeVector(default_list$k, 1L)) {
      stop("k must be a single integer for NN conformal procedure", call. = FALSE)
    }
  }
  
  if (default_list$score != "NN") default_list$k <- NULL
  
  if (default_list$type == "cv+") {
    default_list$type <- "cv"
    default_list$cv.folds <- as.integer(default_list$cv.folds)
    default_list$split.train <- NULL
  } else if (default_list$type == "split") {
    stopifnot("split.train must be in [0, 1]" = .isNumericVector(default_list$split.train, 1L) &&
                default_list$split.train >= 0.0 && default_list$split.train <= 1.0)
    default_list$cv.folds <- NULL
  } else if (default_list$type == "full") {
    default_list$cv.folds <- NULL
    default_list$split.train <- NULL
  } else if (default_list$type == "jackknife+") {
    default_list$type <- "jackknife"
    default_list$cv.folds <- NULL
    default_list$split.train <- NULL
  }
  
  default_list
  
}