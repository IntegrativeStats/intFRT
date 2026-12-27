
.conformalControls <- function(input.list, outcome.type, cf.regressor) {
  # Fixed and tuned thresholds share the same calibration and scoring defaults.
  binary <- outcome.type == "bin"
  default_list <- list("type" = "cv+",
                       "label.conditional" = binary,
                       "score" = if (binary) "NN" else "CQR",
                       "cv.folds" = 10L,
                       "split.train" = 0.75,
                       "n.min" = 3L)
  
  default_list[names(input.list)] <- input.list
  
  default_list$type <- match.arg(default_list$type, 
                                 c("cv+", "split", "full", "jackknife+"))
  
  if (outcome.type == "cont") {
    default_list$score <- match.arg(default_list$score, 
                                    c("AR", "localAR", "CQR"))
  } else {
    default_list$score <- match.arg(default_list$score, 
                                    c("NN", "NNR", "localAR", "stdAR", "CQR",
                                      "AR", "HPS", "APS", "RANK", "BCE", "HL", "SHL", "MSE", "EL"))
  }
  
  if (default_list$score == "CQR") {
    if (is.null(cf.regressor)) cf.regressor <- Regressor("grf", list(quantiles = 0.05))
    if (!inherits(cf.regressor, "Regressor.RQ") && 
        !inherits(cf.regressor, "Regressor.GRF")) {
      stop("CQR requires an 'rq' or 'grf' cf.regressor. For absolute residuals, ",
           "set cf.control = list(score = 'AR').", call. = FALSE)
    }
    if (inherits(cf.regressor, "Regressor.RQ")){
      if (is.null(cf.regressor$args$tau)) cf.regressor$args$tau <- 0.05
      if (!.isNumericVector(cf.regressor$args$tau, 1L)) {
        stop("Only 1 tau can be specified for CQR conformal procedure", call. = FALSE)
      }
    } else if (inherits(cf.regressor, "Regressor.GRF")){
      if (is.null(cf.regressor$args$quantiles)) cf.regressor$args$quantiles <- 0.05
      if (!.isNumericVector(cf.regressor$args$quantiles, 1L)) {
        stop("Only 1 quantiles can be specified for CQR conformal procedure", call. = FALSE)
      }
    }
  } else if (default_list$score %in% c("NN", "NNR")) {
    if (is.null(cf.regressor)) cf.regressor <- Regressor("NN", list(k = 1L))
    if (!inherits(cf.regressor, "Regressor.NN")) {
      stop("NN and NNR require an 'NN' cf.regressor. For absolute residuals, ",
           "set cf.control = list(score = 'AR').", call. = FALSE)
    }
    if (is.null(cf.regressor$args$k)) cf.regressor$args$k <- 1L
    if (!.isIntegerLikeVector(cf.regressor$args$k, 1L)) {
      stop("k must be a single integer for NN conformal procedure", call. = FALSE)
    }
  } else {
    if (is.null(cf.regressor)) cf.regressor <- 
        Regressor("glm", list(family = ifelse(outcome.type == "cont", "gaussian", "binomial")))
  }
  
  if (!.isIntegerLikeVector(default_list$n.min, 1L) || default_list$n.min <= 0) {
    stop("n.min must be a single positive integer for conformal procedure", call. = FALSE)
  }
  
  if (default_list$type == "cv+") {
    default_list$type <- "cv"
    default_list$cv.folds <- as.integer(default_list$cv.folds)
    default_list$split.train <- NULL
  } else if (default_list$type == "split") {
    stopifnot("split.train must be strictly between 0 and 1" =
                .isNumericVector(default_list$split.train, 1L) &&
                default_list$split.train > 0 && default_list$split.train < 1)
    default_list$cv.folds <- NULL
  } else if (default_list$type == "full") {
    default_list$cv.folds <- NULL
    default_list$split.train <- NULL
    # label-conditional is allowed only in cv and split
    default_list$label.conditional <- FALSE
  } else if (default_list$type == "jackknife+") {
    default_list$type <- "jackknife"
    default_list$cv.folds <- NULL
    default_list$split.train <- NULL
    # label-conditional is allowed only in cv and split
    default_list$label.conditional <- FALSE
  }
  
  # label-conditional is allowed only for nearest-neighbor methods
  if (outcome.type != "bin" ||
      !{default_list$score %in% c("NN", "NNR")}) default_list$label.conditional <- FALSE
  
  default_list$score <- structure(default_list$score, class = default_list$score)
  
  list("cf.control" = default_list, "cf.regressor" = cf.regressor)
  
}