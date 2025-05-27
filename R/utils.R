
.conformalControls <- function(input.list, outcome.type) {
  default_list <- list("type" = "cv+",
                       "score" = "AR",
                       "method" = "glm",
                       "cv.folds" = 10L,
                       "split.train" = 0.75,
                       "k" = 2L,
                       "tau" = 0.05,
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
    default_list$method <- match.arg(default_list$method, c("rf", "rq"))
    if (!.isNumericVector(default_list$tau, 1L)) {
      stop("Only 1 tau can be specified for CQR conformal procedure", call. = FALSE)
    }
  } else if (default_list$score %in% c("NN", "NNR")) {
    default_list$method <- NULL
    if (!.isIntegerLikeVector(default_list$k, 1L)) {
      stop("k must be a single integer for NN conformal procedure", call. = FALSE)
    }
  }
  
  if (!.isIntegerLikeVector(default_list$n.min, 1L) || default_list$n.min <= 0) {
    stop("n.min must be a single positive integer for conformal procedure", call. = FALSE)
  }
  
  if (!{default_list$score %in% c("NN", "NNR")}) default_list$k <- NULL
  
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