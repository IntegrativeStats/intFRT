#' @noRd
#' @param train A dataInput object.
#' @param test A dataInput object.
#' @param cf.control A list object.
#' @param n.test A scalar integer.
#' @param n.cal A scalar integer.
#' @param counts.only Return comparison counts for cross-validation.
#' @param ... Additional arguments passed to .cfScore()
#'
#' @returns A numeric vector.
#' 
#' @importFrom utils head tail
#' @include cfScore.R dataInput.R Regressor.R
#' @keywords internal
.conformalP_iteration <- function(train, test, score, cf.regressor, n.test, n.cal, ...,
                                  counts.only = FALSE) {

  stopifnot(
    "`train` must be a dataInput object" = !missing(train) && 
      is.dataInput(train),
    "`test` must be a dataInput object" = !missing(test) && 
      is.dataInput(test),
    "`score` must be provided" = !missing(score),
    "`cf.regressor` must be provided" = !missing(cf.regressor),
    "`n.test` must be an integer" = !missing(n.test) && 
      .isIntegerVector(n.test, 1L) && n.test > 0L,
    "`n.cal` must be an integer" = !missing(n.cal) && 
      .isIntegerVector(n.cal, 1L) && n.cal > 0L
  )

  score_pred <- .cfScore(score = score,
                         train = train,
                         test = test,
                         cf.regressor = cf.regressor)

  score_test <- utils::head(score_pred, n.test)
  score_cal <- utils::tail(score_pred, n.cal)

  # Score ties count toward the conformal rank. Pool integer counts across
  # folds before division so roundoff cannot change selection at a tie.
  counts <- vapply(score_test, function(x) sum(score_cal >= x), numeric(1L))
  if (counts.only) return(counts)
  (counts + 1) / (n.cal + 1)
}

# Use the same strict screen and minimum size however the threshold is chosen.
.csb_indices <- function(p, gamma) {
  if (!length(p) || any(!is.finite(p) | p <= 0 | p > 1))
    stop("Invalid conformal p-values.")
  keep <- which(p > gamma)
  if (length(keep) < 5L) integer() else keep
}

.conformalP <- function(cf.control, ...) {
  switch(cf.control$type,
         "full" = .conformalP.full(cf.control = cf.control, ...),
         "cv" = .conformalP.cv(cf.control = cf.control, ...),
         "jackknife" =,
         "jackknife+" = .conformalP.jackknife(cf.control = cf.control, ...),
         "split" = .conformalP.split(cf.control = cf.control, ...))
}

#' @noRd
#' @param data.rct A dataInput object.
#' @param data.ec A dataInput object.
#' @param ... Additional arguments passed to .conformalP_iteration()
#'
#' @returns A numeric vector.
#' 
#' @include dataInput.R
#' @keywords internal
.conformalP.full <- function(data.rct, data.ec, cf.control, 
                             cf.regressor, ...) {
  
  stopifnot(
    "`data.rct` must be a dataInput object" = !missing(data.rct) && is.dataInput(data.rct),
    "`data.ec` must be a dataInput object" = !missing(data.ec) && is.dataInput(data.ec)
  )
  
  tmp_data <- .combine(.subset(data.ec, c(TRUE, rep(FALSE, nrow(data.ec$data)-1L))),
                       data.rct)
  tmp_data <- append(tmp_data,
                     data.rct[!{names(data.rct) %in% names(tmp_data)}])
  class(tmp_data) <- "dataInput"
  
  p_cf <- numeric(nrow(data.ec$data))  
  for (j in seq_len(nrow(data.ec$data))) {
    tmp_data$data[1L, ] <- data.ec$data[j, ]
    tmp_data$Y[1L] <- data.ec$Y[j]
    tmp_data$A[1L] <- data.ec$A[j]
    
    p_cf[j] <- .conformalP_iteration(train = tmp_data, 
                                     test = tmp_data, 
                                     score = cf.control$score,
                                     cf.regressor = cf.regressor,
                                     n.test = 1L, 
                                     n.cal = nrow(tmp_data$data) - 1L, ...)

  }
  p_cf
}

#' @noRd
#' @param data.rct A dataInput object.
#' @param data.ec A dataInput object.
#' @param cf.control A list object.
#' @param ... Additional arguments passed to .conformalP_iteration()
#'
#' @returns A numeric vector.
#' 
#' @include dataInput.R stopTests.R
#' @keywords internal
.conformalP.split <- function(data.rct, data.ec, cf.control, cf.regressor, ...) {
  
  stopifnot(
    "`data.rct` must be a dataInput object" = !missing(data.rct) && is.dataInput(data.rct),
    "`data.ec` must be a dataInput object" = !missing(data.ec) && is.dataInput(data.ec)
  )
  
  n_ec <- nrow(data.ec$data)
  n_rct <- nrow(data.rct$data)

  if (isTRUE(cf.control$label.conditional) && data.rct$outcome.type == "bin") {
    id_y0 <- which(data.rct$Y == 0L)
    id_y1 <- which(data.rct$Y == 1L)
    
    n_train_y0 <- ceiling(cf.control$split.train * length(id_y0))
    n_train_y1 <- ceiling(cf.control$split.train * length(id_y1))
    
    id_train <- c(
      sample(id_y0, n_train_y0),
      sample(id_y1, n_train_y1)
    )
    id_cal <- setdiff(seq_len(n_rct), id_train)
  } else {
    n_train <- as.integer(ceiling(cf.control$split.train * n_rct))
    split_id_rc <- split(seq_len(n_rct),
                         c(rep(1, n_rct - n_train), rep(2, n_train)) |> sample())
    id_cal <- split_id_rc[[1L]]
    id_train <- split_id_rc[[2L]]
  }
  n_cal <- length(id_cal)
  
  data_train <- .subset(data.rct, seq_len(n_rct) %in% id_train)
  data_test <- .combine(data.ec,
                        .subset(data.rct, seq_len(n_rct) %in% id_cal))
  
  .conformalP_iteration(train = data_train, 
                        test = data_test, 
                        score = cf.control$score, 
                        n.test = n_ec, 
                        n.cal = n_cal, 
                        cf.regressor = cf.regressor) |> unname()

}

#' @noRd
#' @param data.rct A dataInput object.
#' @param data.ec A dataInput object.
#' @param cv.fold An integer object.
#' @param ... Additional arguments passed to .conformalP_iteration()
#'
#' @returns A numeric vector.
#' 
#' @include dataInput.R stopTests.R
#' @keywords internal
.conformalP.cv <- function(data.rct, data.ec, cf.control, cf.regressor, ...) {

  stopifnot(
    "`data.rct` must be a dataInput object" = !missing(data.rct) && is.dataInput(data.rct),
    "`data.ec` must be a dataInput object" = !missing(data.ec) && is.dataInput(data.ec)
  )

  n_rct <- nrow(data.rct$data)
  n_ec <- nrow(data.ec$data)
  
  if (isTRUE(cf.control$label.conditional) && data.rct$outcome.type == "bin") {
    return(.conformalP.cv.label(data.rct, data.ec, cf.control, cf.regressor, ...))
  }
  folds <- cf.control[["cv.fold"]]
  if (is.null(folds)) folds <- cf.control$cv.folds
  fold_id <- sample(rep_len(seq_len(min(folds, n_rct)), n_rct))
  split_ids <- split(seq_len(n_rct), fold_id)
  counts <- numeric(n_ec)
  for (held_out in split_ids) {
    train <- .subset(data.rct, !seq_len(n_rct) %in% held_out)
    test <- .combine(data.ec, .subset(data.rct, held_out))
    counts <- counts + .conformalP_iteration(
      train = train, test = test, score = cf.control$score,
      n.test = n_ec, n.cal = length(held_out), cf.regressor = cf.regressor,
      counts.only = TRUE
    )
  }
  unname((counts + 1) / (n_rct + 1))
}

.conformalP.cv.label <- function(data.rct, data.ec, cf.control, cf.regressor, ...) {
  
  stopifnot(
    "`data.rct` must be a dataInput object" = !missing(data.rct) && is.dataInput(data.rct),
    "`data.ec` must be a dataInput object" = !missing(data.ec) && is.dataInput(data.ec)
  )
  
  cf.control$label.conditional <- FALSE
  res <- numeric(nrow(data.ec$data))
  for (y in 0:1) {
    j <- which(data.ec$Y == y)
    if (!length(j)) next
    i <- which(data.rct$Y == y)
    res[j] <- .conformalP.cv(.subset(data.rct, i), .subset(data.ec, j),
                              cf.control, cf.regressor, ...)
  }
  res
}

#' @noRd
#' @param data.rct A dataInput object.
#' @param ... Additional arguments passed to next .conformalP()
#'
#' @returns A numeric vector.
#' 
#' @include dataInput.R
#' @keywords internal
.conformalP.jackknife <- function(data.rct, cf.control, cf.regressor, ...) {
  
  stopifnot(
    "`data.rct` must be a dataInput object" = !missing(data.rct) && 
      is.dataInput(data.rct)
  )
  
  cf.control$cv.fold <- nrow(data.rct$data)

  .conformalP.cv(data.rct = data.rct, cf.control = cf.control, cf.regressor = cf.regressor, ...)
}