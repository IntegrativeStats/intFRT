#' @noRd
#' @param train A dataInput object.
#' @param test A dataInput object.
#' @param cf.control A list object.
#' @param n.test A scalar integer.
#' @param n.cal A scalar integer.
#' @param ... Additional arguments passed to .cfScore()
#'
#' @returns A numeric vector.
#' 
#' @importFrom utils head tail
#' @include dataInput.R cfScore.R
#' @keywords internal
.conformalP_iteration <- function(train, test, cf.control, n.test, n.cal, ...) {

  stopifnot(
    "`train` must be a dataInput object" = !missing(train) && 
      .isDIProcessed(train),
    "`test` must be a dataInput object" = !missing(test) && 
      .isDIProcessed(test),
    "`cf.control` must be a list" = !missing(cf.control) && 
      is.vector(cf.control, "list"),
    "`n.test` must be an integer" = !missing(n.test) && 
      .isIntegerVector(n.test, 1L) && n.test > 0L,
    "`n.cal` must be an integer" = !missing(n.cal) && 
      .isIntegerVector(n.cal, 1L) && n.cal > 0L
  )

  score_pred <- switch(cf.control$score,
                       "stdAR" = .cfScore.localAR(train, test, method = cf.control$method, cfScore = cf.control$score, ...),
                       "localAR" = .cfScore.localAR(train, test, method = cf.control$method, cfScore = cf.control$score, ...),
                       "CQR" = .cfScore.CQR(train, test, method = cf.control$method, tau = cf.control$tau, ...),
                       "NN" = .cfScore.NN(train, test, k = cf.control$k, cfScore = cf.control$score, ...),
                       "NNR" = .cfScore.NN(train, test, k = cf.control$k, cfScore = cf.control$score, ...),
                       .cfScore.general(train, test, method = cf.control$method, cfScore = cf.control$score, ...))

  score_test <- utils::head(score_pred, n.test)
  score_cal <- utils::tail(score_pred, n.cal)

  sapply(score_test,
         function(x, y) mean(c(y >= x, 1.0)),
         y = score_cal)
  
}

.conformalP <- function(cf.control, ...) {
  switch(cf.control$type,
         "full" = .conformalP.full(cf.control = cf.control, ...),
         "cv" = .conformalP.cv(cf.control = cf.control, ...),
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
.conformalP.full <- function(data.rct, data.ec, cf.control, ...) {
  
  stopifnot(
    "`data.rct` must be a dataInput object" = !missing(data.rct) && 
      .isDIProcessed(data.rct),
    "`data.ec` must be a dataInput object" = !missing(data.ec) && 
      .isDIProcessed(data.ec)
  )
  
  tmp_data <- .combine(.subset(data.ec, c(TRUE, rep(FALSE, nrow(data.ec$X)-1L))),
                       data.rct)
  tmp_data <- append(tmp_data,
                     data.rct[!{names(data.rct) %in% names(tmp_data)}])
  
  args <- list(...)
  if (!{"ec.trControl" %in% names(args)}) stop("missing inputs. contact maintainer")
  
  p_cf <- numeric(nrow(data.ec$X))  
  for (j in seq_len(nrow(data.ec$X))) {
    tmp_data$X[1L, ] <- data.ec$X[j, ]
    tmp_data$Y[1L] <- data.ec$Y[j]
    tmp_data$A[1L] <- data.ec$A[j]
    
    p_cf[j] <- .conformalP_iteration(train = tmp_data, 
                                     test = tmp_data, 
                                     cf.control = cf.control, 
                                     n.test = 1L, 
                                     n.cal = nrow(tmp_data$X) - 1L, ...)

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
.conformalP.split <- function(data.rct, data.ec, cf.control, ...) {
  
  stopifnot(
    "`data.rct` must be a dataInput object" = !missing(data.rct) && 
      .isDIProcessed(data.rct),
    "`data.ec` must be a dataInput object" = !missing(data.ec) && 
      .isDIProcessed(data.ec)
  )
  
  n_ec <- nrow(data.ec$X)
  n_rct <- nrow(data.rct$X)
  n_train <- as.integer(ceiling(cf.control$split.train * n_rct))
  n_cal <- n_rct - n_train
  
  split_id_rc <- split(seq_len(n_rct),
                       c(rep(1, n_cal), rep(2, n_train)) |> sample())
  
  id_cal <- split_id_rc[[1L]]
  id_train <- split_id_rc[[2L]]
  
  data_train <- .subset(data.rct, seq_len(n_rct) %in% id_train)
  data_test <- .combine(data.ec,
                        .subset(data.rct, seq_len(n_rct) %in% id_cal))
  
  .conformalP_iteration(train = data_train, 
                        test = data_test, 
                        cf.control = cf.control, 
                        n.test = n_ec, 
                        n.cal = n_cal, ...) |> unname()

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
.conformalP.cv <- function(data.rct, data.ec, cf.control, ...) {

  stopifnot(
    "`data.rct` must be a dataInput object" = !missing(data.rct) && .isDIProcessed(data.rct),
    "`data.ec` must be a dataInput object" = !missing(data.ec) && .isDIProcessed(data.ec)
  )
  
  n_rct <- nrow(data.rct$X)
  n_ec <- nrow(data.ec$X)

  split_ids <- split(seq_len(n_rct),
      rep(seq_len(cf.control$cv.fold), ceiling(n_rct / cf.control$cv.fold))[seq_len(n_rct)] |> sample())

  compare_all <- list()
  
  for (i in seq_len(length(split_ids))) {

    data_train <- .subset(data.rct, setdiff(seq_len(n_rct), split_ids[[i]]))
    data_test <- .combine(data.ec,
                          .subset(data.rct, seq_len(n_rct) %in% split_ids[[i]]))

    tmp <- .conformalP_iteration(train = data_train, 
                                 test = data_test, 
                                 cf.control = cf.control, 
                                 n.test = n_ec, 
                                 n.cal = length(split_ids[[i]]), ...) |> unname()
    
    compare_all[[i]] <-  tmp * {length(split_ids[[i]]) + 1.0} - 1.0

  }

  compare_all <- do.call(cbind, compare_all)

  res <-{{rowSums(compare_all) + 1.0}} |> unname()
  res <- res / {n_rct + 1L}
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
.conformalP.jackknife <- function(data.rct, cf.control, ...) {
  
  stopifnot(
    "`data.rct` must be a dataInput object" = !missing(data.rct) && 
      .isDIProcessed(data.rct)
  )
  
  cf.control$cv.fold <- nrow(data.rct$X)

  .conformalP.cv(data.rct = data.rct, cf.control = cf.control, ...)
}