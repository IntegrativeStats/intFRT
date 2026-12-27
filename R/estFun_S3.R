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
estFun.NoBorrowDiM <- function(data.rct, ...) {
  
  stopifnot(
    "`data.rct` must be a dataInput object" = !missing(data.rct) && is.dataInput(data.rct)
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

  tau_hat <- .estOfInterest(fit$estimate[2L], fit$estimate[1L], data.rct$outcome.type)

  if (data.rct$outcome.type == "cont") {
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
    "`data.rct` must be a dataInput object" = !missing(data.rct) & is.dataInput(data.rct)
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
    "`data.rct` must be a dataInput object" = !missing(data.rct) && is.dataInput(data.rct),
    "`data.ec` must be a dataInput object" = !missing(data.ec) && is.dataInput(data.ec)
  )

  data_combined <- .combine(data.rct, data.ec)
  
  res <- .aipw(data_combined, ...)
  res$ess.sel <- nrow(data.ec$data)
  res$id.sel <- seq_len(nrow(data.ec$data))
  res
}

#' @noRd
#'
#' @param data.rct A list object of class dataInput.
#' @param data.ec A list object of class dataInput.
#' @param outcome.regressor A Regressor object.
#' @param ... Ignored
#' 
#' @returns A list containing
#' \item{tau.hat}{A scalar numeric. The estimated treatment effect.}
#' \item{ess.sel}{A scalar integer. The effective sample size.}
#' \item{id.sel}{An integer vector. The row numbers of the selected samples.}
#'   
#' @importFrom utils head
#' @include dataInput.R fitWithRegressor.R Regressor.R
#' @keywords internal
estFun.BorrowOM <- function(data.rct, data.ec, outcome.regressor, ...) {
  
  stopifnot(
    "`data.rct` must be a dataInput object" = !missing(data.rct) && is.dataInput(data.rct),
    "`data.ec` must be a dataInput object" = !missing(data.ec) && is.dataInput(data.ec),
    "`outcome.regressor` must be a Regressor object" = !missing(outcome.regressor) &&
      is.Regressor(outcome.regressor)
  )
  
  data_combined <- .combine(data.rct, data.ec)
  

  fit_m1 <- .fitHelper(data.train = .subset(data_combined, data_combined$A == 1L), 
                       regressor = outcome.regressor, 
                       RHS = "main", 
                       LHS = attr(data.rct$Y, "name"), 
                       comp = FALSE, type = "response")
  m1 <- fit_m1$predict(newdata = data_combined, type = "response")
  
  fit_m0 <- .fitHelper(data.train = .subset(data_combined, data_combined$A == 0L), 
                       regressor = outcome.regressor, 
                       RHS = "main", 
                       LHS = attr(data.rct$Y, "name"), 
                       comp = TRUE, type = "response")
  m0 <- fit_m0$predict(newdata = data_combined, type = "response")
  
  tau_hat <- .estOfInterest(utils::head(m1, nrow(data.rct$data)), 
                            utils::head(m0, nrow(data.rct$data)), 
                            data.rct$outcome.type)

  list("tau.hat" = tau_hat,
       "ess.sel" = nrow(data.ec$data),
       "id.sel" = seq_len(nrow(data.ec$data)))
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
    "`data.rct` must be a dataInput object" = !missing(data.rct) && is.dataInput(data.rct),
    "`data.ec` must be a dataInput object" = !missing(data.ec) && is.dataInput(data.ec)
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
    "`data.rct` must be a dataInput object" = !missing(data.rct) && is.dataInput(data.rct),
    "`data.ec` must be a dataInput object" = !missing(data.ec) && is.dataInput(data.ec)
  )

  res <- .aipwACW(data.rct = data.rct, data.ec = data.ec, stable = TRUE, ...)

  res$id.sel <- seq_len(nrow(data.ec$data))
  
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
                                        ..., debug = FALSE) {
  
  stopifnot(
    "`data.rct` must be a dataInput object" = !missing(data.rct) && is.dataInput(data.rct),
    "`data.ec` must be a dataInput object" = !missing(data.ec) && is.dataInput(data.ec),
    "`gamma.sel` must be a scalar numeric" = !missing(gamma.sel) &&
      .isNumericVector(gamma.sel, 1L),
    "`cf.control` must be a list" = !missing(cf.control) && is.list(cf.control)
  )

  run_conformal <- gamma.sel < 1
  if (data.rct$outcome.type == "bin") {
    if (!{"n.min" %in% names(cf.control)}) 
      stop("cf.control mal-formed; contact developer", call. = FALSE)
    
    if ({sum(data.rct$A == 0L & data.rct$Y == 1L) < cf.control$n.min} ||
        {sum(data.rct$A == 0L & data.rct$Y == 0L) < cf.control$n.min}) {
      run_conformal <- FALSE
    }
  }
  
  if (run_conformal) {
    p_cf <- .conformalP(data.rct = .subset(data.rct, data.rct$A == 0L), 
                        data.ec = data.ec, 
                        cf.control = cf.control, ...)
    keep <- .csb_indices(p_cf, gamma.sel)
  }

  if (!run_conformal || !length(keep))
    return(estFun.NoBorrowAIPW(data.rct = data.rct, ...))

  tryCatch({
    res <- estFun.BorrowACW(data.rct = data.rct, data.ec = .subset(data.ec, keep), ...)
    res$id.sel <- keep
    res
  }, intFRT_ec_no_df = function(e) {
    res <- estFun.NoBorrowAIPW(data.rct = data.rct, ...)
    res$fallback.reason <- "no_ec_residual_df"
    res
  })
}
