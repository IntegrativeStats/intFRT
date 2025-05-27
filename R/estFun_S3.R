#' @noRd
#'
#' @param data.rct A list object of class dataInput.
#' @param ... included to allow for extensions.
#' 
#' @returns A list containing all or some of the following
#' \item{tau.hat}{A scalar numeric. The estimated treatment effect.}
#' \item{sd.hat}{A scalar numeric. The standard error of the mean.}
#' \item{ci}{A numeric vector of length 2. The confidence interval for the mean.}
#' \item{p.value}{A scalar numeric. The p-value for the test.}
#' \item{ess.sel}{A scalar integer. The effective sample size.}
#' \item{id.sel}{NULL. The row numbers of the selected samples.}
#'   
#' @keywords internal
estFun <- function(data.rct, ...) {
  UseMethod("estFun")
}

#' @noRd
#'
#' @param data.rct A list object of class dataInput.
#' @param ... ignored
#' 
#' @returns A list containing
#' \item{tau.hat}{A scalar numeric. The estimated treatment effect.}
#' \item{sd.hat}{A scalar numeric. The standard error of the mean.}
#' \item{ci}{A numeric vector of length 2. The confidence interval for the mean.}
#' \item{p.value}{A scalar numeric. The p-value for the test.}
#' \item{ess.sel}{A scalar integer. The effective sample size; no borrowing in
#'   this method, so set to 0.}
#' \item{id.sel}{NULL. The row numbers of the selected samples; no borrowing in this
#'   method, so set to NULL}
#'   
#' @importFrom stats t.test
#' @include dataInput.R
#' @keywords internal
estFun.NoBorrowDiM <- function(data.rct, outcome.type, ...) {
  
  stopifnot(
    "`data.rct` must be a dataInput object" = !missing(data.rct) && 
      .isDIProcessed(data.rct),
    "`outcome.type` must be a character object" = !missing(outcome.type) &&
      .isCharacterVector(outcome.type, 1L) && outcome.type %in% c("cont", "bin")
  )
  
  fit <- tryCatch(
    stats::t.test(formula = Y ~ A, 
                  data = data.frame(Y = data.rct$Y, A = data.rct$A)),
    error = function(e) {
      warning("unable to perform t-test for NoBorrowDiM estimating function\n\t", 
              e$message, call. = FALSE)
      list("estimate" = c(NA_real_, NA_real_), 
           "stderr" = NA_real_, 
           "conf.int" = c(NA_real_, NA_real_), 
           "p.value" = NA_real_)
    })

  tau_hat <- .estOfInterest(fit$estimate[2L], fit$estimate[1L], outcome.type)

  if (outcome.type == "cont") {
    fit <- fit[c("stderr", "conf.int", "p.value")]
    names(fit) <- c("sd.hat", "ci", "p.value")
    fit$tau.hat <- tau_hat |> unname()
    if (!is.na(fit$tau.hat)) fit$ci <- sort(-fit$ci)
    fit <- fit[c("tau.hat", "sd.hat", "ci", "p.value")]
  } else {
    fit <- list("tau.hat" = tau_hat)
  }
  fit$ess.sel <- 0L
  fit$id.sel <- list()

  fit
}

#' @noRd
#'
#' @param data.rct A list object of class dataInput.
#' @param ... Additional arguments passed to .aipw().
#' 
#' @returns A list containing the value object returned by .aipw() with
#'  additional elements
#' \item{ess.sel}{A scalar integer. The effective sample size; no borrowing in
#'   this method, so set to 0.}
#' \item{id.sel}{NULL. The row numbers of the selected samples; no borrowing in this
#'   method, so set to NULL}
#'   
#' @include dataInput.R estFun_helpers.R
#' @keywords internal
estFun.NoBorrowAIPW <- function(data.rct, ...) {
  
  stopifnot(
    "`data.rct` must be a dataInput object" = !missing(data.rct) & .isDIProcessed(data.rct)
  )
  
  res <- .aipw(data.rct, ...)
  res$ess.sel <- 0L
  res$id.sel <- list()
  
  res
}

#' @noRd
#'
#' @param data.rct A list object of class dataInput.
#' @param data.ec A list object of class dataInput.
#' @param ... Additional arguments passed to .aipw().
#' 
#' @returns A list containing the value object returned by .aipw() with
#'  additional elements
#' \item{ess.sel}{A scalar integer. The effective sample size.}
#' \item{id.sel}{An integer vector. The row numbers of the selected samples.}
#'   
#' @include dataInput.R estFun_helpers.R
#' @keywords internal
estFun.BorrowNaive <- function(data.rct, data.ec, ...) {
  
  stopifnot(
    "`data.rct` must be a dataInput object" = !missing(data.rct) &&
      .isDIProcessed(data.rct),
    "`data.ec` must be a dataInput object" = !missing(data.ec) &&
      .isDIProcessed(data.ec)
  )

  data_combined <- .combine(data.rct, data.ec)
  
  res <- .aipw(data_combined, ...)
  res$ess.sel <- nrow(data.ec$X)
  res$id.sel <- seq_len(nrow(data.ec$X))
  res
}

#' @noRd
#'
#' @param data.rct A list object of class dataInput.
#' @param data.ec A list object of class dataInput.
#' @param ... Additional arguments passed to .fitWithCaret_1model()
#' 
#' @returns A list containing
#' \item{tau.hat}{A scalar numeric. The estimated treatment effect.}
#' \item{ess.sel}{A scalar integer. The effective sample size.}
#' \item{id.sel}{An integer vector. The row numbers of the selected samples.}
#'   
#' @importFrom utils head
#' @include dataInput.R fitWithCaret.R
#' @keywords internal
estFun.BorrowOM <- function(data.rct, data.ec, ...) {
  
  stopifnot(
    "`data.rct` must be a dataInput object" = !missing(data.rct) &&
      .isDIProcessed(data.rct),
    "`data.ec` must be a dataInput object" = !missing(data.ec) &&
      .isDIProcessed(data.ec)
  )
  
  data_combined <- .combine(data.rct, data.ec)
  
  args <- list(...)
  if (!all(c("rct.trControl", "outcome.type") %in% names(args))) {
    stop("required inputs not provided to perform RCT regression; contact maintainer",
         call. = FALSE)
  }
  
  m1 <- .fitWithCaret_1model(data.train = .subset(data_combined, data_combined$A == 1L), 
                             data.test = data_combined,
                             trControl = args$rct.trControl, 
                             outcome.type = args$outcome.type,
                             outcome.name = "response.name",
                             model.name = "mainName",
                             comp = FALSE)
  
  m0 <- .fitWithCaret_1model(data.train = .subset(data_combined, data_combined$A == 0L), 
                             data.test = data_combined,
                             trControl = args$rct.trControl, 
                             outcome.type = args$outcome.type,
                             outcome.name = "response.name",
                             model.name = "mainName",
                             comp = TRUE)
  
  tau_hat <- .estOfInterest(utils::head(m1$outcome.hat, nrow(data.rct$X)), 
                            utils::head(m0$outcome.hat, nrow(data.rct$X)), 
                            args$outcome.type)

  list("tau.hat" = tau_hat,
       "ess.sel" = nrow(data.ec$X),
       "id.sel" = seq_len(nrow(data.ec$X)))
}

#' @noRd
#'
#' @param data.rct A list object of class dataInput.
#' @param data.ec A list object of class dataInput.
#' @param ... Additional arguments passed to .ipw()
#' 
#' @returns A list containing
#' \item{tau.hat}{A scalar numeric. The estimated treatment effect.}
#' \item{ess.sel}{A scalar integer. The effective sample size.}
#' \item{id.sel}{An integer vector. The row numbers of the selected samples.}
#'
#' @include dataInput.R estFun_helpers.R
#' @keywords internal
estFun.BorrowIPW <- 
  estFun.BorrowStableIPW <- 
  estFun.BorrowCW <- function(data.rct, data.ec, ...) {

  stopifnot(
    "`data.rct` must be a dataInput object" = !missing(data.rct) &&
      .isDIProcessed(data.rct),
    "`data.ec` must be a dataInput object" = !missing(data.ec) &&
      .isDIProcessed(data.ec)
  )
  
  .ipw(data.rct = data.rct, data.ec = data.ec, 
       stable = !inherits(data.rct, "BorrowIPW"), ...)
}

#' @noRd
#'
#' @param data.rct A list object of class dataInput.
#' @param data.ec A list object of class dataInput.
#' @param ... Additional arguments passed to .aipwACW().
#' 
#' @returns A list as returned by .aipwACW() augmented with
#' \item{ess.sel}{A scalar integer. The effective sample size.}
#' \item{id.sel}{An integer vector. The row numbers of the selected samples.}
#'   
#' @include dataInput.R estFun_helpers.R
#' @keywords internal
estFun.BorrowAIPW <- 
  estFun.BorrowACW <- function(data.rct, data.ec, ...) {
  
  stopifnot(
    "`data.rct` must be a dataInput object" = !missing(data.rct) &&
      .isDIProcessed(data.rct),
    "`data.ec` must be a dataInput object" = !missing(data.ec) &&
      .isDIProcessed(data.ec)
  )

  res <- .aipwACW(data.rct = data.rct, data.ec = data.ec, stable = TRUE, ...)

  res$id.sel <- seq_len(nrow(data.ec$X))
  
  res
}


#' @noRd
#'
#' @param data.rct A list object of class dataInput.
#' @param data.ec A list object of class dataInput.
#' @param gamma.sel A scalar numeric.
#' @param ... Additional arguments passed to .conformalP() and subsequent estFun().
#' 
#' @returns A list as returned by .aipwACW() augmented with
#' \item{ess.sel}{A scalar integer. The effective sample size.}
#' \item{id.sel}{An integer vector. The row numbers of the selected samples.}
#'   
#' @include dataInput.R conformalP.R
#' @keywords internal
estFun.ConformalBorrowAIPW <- 
  estFun.ConformalBorrowACW <- function(data.rct, data.ec, 
                                        gamma.sel, cf.control, 
                                        outcome.type,
                                        ...) {
  
  stopifnot(
    "`data.rct` must be a dataInput object" = !missing(data.rct) && 
      .isDIProcessed(data.rct),
    "`data.ec` must be a dataInput object" = !missing(data.ec) &&
      .isDIProcessed(data.ec),
    "`gamma.sel` must be a scalar numeric" = !missing(gamma.sel) &&
      .isNumericVector(gamma.sel, 1L),
    "`cf.control` must be a list" = !missing(cf.control) && is.list(cf.control),
    "`outcome.type` must be a character" = !missing(outcome.type) &&
      .isCharacterVector(outcome.type, 1L) && outcome.type %in% c("cont", "bin")
  )
  
  run_conformal <- TRUE
  if (outcome.type == "bin") {
    if (!{"n.min" %in% names(cf.control)}) 
      stop("cf.control mal-formed; contact developer", call. = FALLSE)
    
    if ({sum(data.rct$A == 0L & data.rct$Y == 1L) < cf.control$n.min} ||
        {sum(data.rct$A == 0L & data.rct$Y == 0L) < cf.control$n.min}) {
      run_conformal <- FALSE
    }
  }

  if (run_conformal) {
    p_cf <- .conformalP(data.rct = .subset(data.rct, data.rct$A == 0L), 
                        data.ec = data.ec, 
                        cf.control = cf.control, 
                        outcome.type = outcome.type,
                        ...)

    bias_ec <- ifelse(p_cf >= gamma.sel, 0L, 1L)
  }

  if (!run_conformal || sum(bias_ec == 0L) < 5L) {
    res <- estFun.NoBorrowAIPW(data.rct = data.rct, 
                               outcome.type = outcome.type, ...)
  } else {
    res <- estFun.BorrowACW(data.rct = data.rct, 
                            data.ec = .subset(data.ec, bias_ec == 0L), 
                            outcome.type = outcome.type, ...)
    res$id.sel <- which(bias_ec == 0L)
  }
  res
}
