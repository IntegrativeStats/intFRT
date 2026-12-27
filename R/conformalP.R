#' @noRd
#' @param train A dataInput object.
#' @param test A dataInput object.
#' @param score A conformal score name.
#' @param n.test A scalar integer.
#' @param n.cal A scalar integer.
#' @param exclude.self In full conformal NN scoring, omit each query itself.
#' @param counts.only Return comparison counts for cross-validation.
#' @param label.conditional Rank scores within each observed outcome label.
#' @param ... Additional arguments passed to .cfScore()
#'
#' @returns A numeric vector.
#' 
#' @importFrom utils head tail
#' @include cfScore.R dataInput.R Regressor.R
#' @keywords internal
.conformalP_iteration <- function(train, test, score, cf.regressor, n.test, n.cal, ...,
                                  counts.only = FALSE, label.conditional = FALSE,
                                  exclude.self = FALSE) {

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
                         cf.regressor = cf.regressor,
                         exclude.self = exclude.self)

  score_test <- utils::head(score_pred, n.test)
  score_cal <- utils::tail(score_pred, n.cal)

  # Score ties count toward the conformal rank. Pool integer counts across
  # folds before division so roundoff cannot change selection at a tie.
  rank_counts <- function(query, reference) {
    vapply(query, function(x) sum(reference >= x), numeric(1L))
  }
  if (label.conditional) {
    # Vovk (2012), Eq. (8), with distances as nonconformity scores.
    # NNR needs both labels for training. Only the rank is restricted.
    y_test <- utils::head(test$Y, n.test)
    y_cal <- utils::tail(test$Y, n.cal)
    counts <- numeric(n.test)
    for (y in 0:1) {
      j <- which(y_test == y)
      counts[j] <- rank_counts(score_test[j], score_cal[y_cal == y])
    }
    if (!counts.only) n.cal <- tabulate(y_cal + 1L, nbins = 2L)[y_test + 1L]
  } else {
    counts <- rank_counts(score_test, score_cal)
  }
  if (counts.only) return(counts)
  (counts + 1) / (n.cal + 1)
}

.check_label_training <- function(n.train, k) {
  if (!.isIntegerLikeVector(k, 1L) || !is.finite(k) || k < 1L)
    stop("k must be a positive integer.")
  if (any(n.train < k))
    stop("Each training set needs at least k trial controls of each label.")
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
  
  # Bind the trial first to preserve its model and factor coding, then put
  # the current EC first for the usual test-versus-calibration ranking.
  n <- nrow(data.rct$data)
  rows <- c(n + 1L, seq_len(n))
  vapply(seq_len(nrow(data.ec$data)), function(j) {
    augmented <- .subset(.combine(data.rct, .subset(data.ec, j)), rows)
    .conformalP_iteration(train = augmented, test = augmented,
                          score = cf.control$score, cf.regressor = cf.regressor,
                          n.test = 1L, n.cal = n, exclude.self = TRUE, ...)
  }, numeric(1L))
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

  by_label <- isTRUE(cf.control$label.conditional) && data.rct$outcome.type == "bin"
  if (by_label) {
    groups <- lapply(0:1, function(y) which(data.rct$Y == y))
    n <- lengths(groups)
    # Leave one calibration control per label, even after rounding up.
    n_train <- pmin(ceiling(cf.control$split.train * n), n - 1L)
    .check_label_training(n_train, cf.regressor$args$k)
    id_train <- c(sample(groups[[1L]], n_train[1L]),
                  sample(groups[[2L]], n_train[2L]))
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
                        cf.regressor = cf.regressor,
                        label.conditional = by_label) |> unname()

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
  
  by_label <- isTRUE(cf.control$label.conditional) && data.rct$outcome.type == "bin"
  if (by_label && cf.control$score != "NNR") {
    return(.conformalP.cv.label(data.rct, data.ec, cf.control, cf.regressor, ...))
  }
  folds <- cf.control[["cv.fold"]]
  if (is.null(folds)) folds <- cf.control$cv.folds
  draw_folds <- function(n) sample(rep_len(seq_len(min(folds, n)), n))
  if (by_label) {
    # For NNR, hold out one fold per label and train on both complements.
    n <- tabulate(data.rct$Y + 1L, nbins = 2L)
    .check_label_training(n - ceiling(n / folds), cf.regressor$args$k)
    fold_id <- integer(n_rct)
    for (y in 0:1) fold_id[data.rct$Y == y] <- draw_folds(n[y + 1L])
    n_cal <- n[data.ec$Y + 1L]
  } else {
    fold_id <- draw_folds(n_rct)
    n_cal <- n_rct
  }
  split_ids <- split(seq_len(n_rct), fold_id)
  counts <- numeric(n_ec)
  for (held_out in split_ids) {
    train <- .subset(data.rct, !seq_len(n_rct) %in% held_out)
    test <- .combine(data.ec, .subset(data.rct, held_out))
    counts <- counts + .conformalP_iteration(
      train = train, test = test, score = cf.control$score,
      n.test = n_ec, n.cal = length(held_out), cf.regressor = cf.regressor,
      counts.only = TRUE, label.conditional = by_label
    )
  }
  unname((counts + 1) / (n_cal + 1))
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