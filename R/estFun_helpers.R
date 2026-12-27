#' @noRd
#' @param data.rct A dataInput object.
#' @param data.ec A dataInput object.
#' @param stable A logical.
#'
#' @returns A list containing tau.hat, the estimated treatment effect; ess.sel,
#'   the estimated sample size, and id.sel the elements of ec selected for 
#'   borrowing.
#' 
#' @include dataInput.R stopTests.R txEffect.R
#' @keywords internal
.ipw <- function(data.rct, data.ec, stable, ps.regressor, ...) {
  
  stopifnot(
    "`data.rct` must be a dataInput object" = !missing(data.rct) && is.dataInput(data.rct),
    "`data.ec` must be a dataInput object" = !missing(data.ec) && is.dataInput(data.ec),
    "`stable` must be a logical" = !missing(stable) && .isLogicalVector(stable, 1L),
    "`ps.regressor` must be a Regressor object" = !missing(ps.regressor) &&
      is.Regressor(ps.regressor)
  )

  n_rct <- nrow(data.rct$data)
  n_rct_a1 <- sum(data.rct$A)
  n_rct_a0 <- sum(data.rct$A == 0L)
  
  n_ec <- nrow(data.ec$data)
  
  n_all <- n_rct + n_ec
  
  fit_ps <- .fitHelper(data.train = data.rct, 
                       regressor = ps.regressor, 
                       RHS = "ps", 
                       LHS = attr(data.rct$A, "name"), 
                       comp = FALSE, type = "response")
  
  prob_a1 <- fit_ps$predict(newdata = .combine(data.rct, data.ec), type = "response")

  d1 <- .d1(data.rct = data.rct,
            data.ec = data.ec,
            prob.a1 = prob_a1,
            Y.hat = rep(0.0, n_rct))

  d0 <- .d0(data.rct = data.rct,
            data.ec = data.ec,
            prob.a1 = prob_a1,
            stable = stable,
            Y.hat = rep(0.0, n_all),
            ps.regressor = ps.regressor, ...)
  
  args <- list(...)

  tau_hat <- .estOfInterest(d1, d0, data.rct$outcome.type)

  list("tau.hat" = tau_hat,
       "ess.sel" = max(0.0, attr(d0, "ESS") - n_rct_a0),
       "id.sel" = seq_len(n_ec))
}

#' @noRd
#' @param data.rct A dataInput object.
#' @param data.ec A dataInput object.
#' @param small.n.adj A logical.
#' @param stable A logical.
#'
#' @returns A list containing tau.hat, the estimated treatment effect; sd.hat,
#'   the estimated standard error, and ess.sel, the estimated sample size.
#' 
#' @include dataInput.R stopTests.R txEffect.R
#' @importFrom stats binomial
#' @keywords internal
.aipwACW <- function(data.rct, data.ec, small.n.adj, stable, 
                     ps.regressor, 
                     outcome.regressor, ..., keep.difference = FALSE) {
  
  stopifnot(
    "`data.rct` must be a dataInput object" = !missing(data.rct) && is.dataInput(data.rct),
    "`data.ec` must be a dataInput object" = !missing(data.ec) && is.dataInput(data.ec),
    "`small.n.adj` must be a logical" = !missing(small.n.adj) && 
      .isLogicalVector(small.n.adj, 1L),
    "`stable` must be a logical" = !missing(stable) && .isLogicalVector(stable, 1L),
    "`ps.regressor` must be a Regressor object" = !missing(ps.regressor) &&
      is.Regressor(ps.regressor),
    "`outcome.regressor` must be a Regressor object" = !missing(outcome.regressor) &&
      is.Regressor(outcome.regressor)
  )
  
  n_rct <- nrow(data.rct$data)
  n_rct_a1 <- sum(data.rct$A)
  n_rct_a0 <- sum(data.rct$A == 0L)
  
  n_ec <- nrow(data.ec$data)
  
  n_all <- n_rct + n_ec
  
  data_combined <- .combine(data.rct, data.ec)

  fit_ps <- .fitHelper(data.train = data.rct, 
                       regressor = ps.regressor, 
                       RHS = "ps", 
                       LHS = attr(data.rct$A, "name"), 
                       comp = FALSE, type = "response")
  
  prob_a1 <- fit_ps$predict(newdata = data_combined, type = "response")

  fit_m1 <- .fitHelper(data.train = .subset(data_combined, data_combined$A == 1L), 
                       regressor = outcome.regressor, 
                       RHS = "main", 
                       LHS = attr(data.rct$Y, "name"), 
                       comp = FALSE, type = "response")
  m1 <- fit_m1$predict(newdata = data_combined, type = "response")

  d1 <- .d1(data.rct = data.rct, 
            data.ec = data.ec, 
            prob.a1 = prob_a1, 
            Y.hat = m1[seq_len(n_rct)])

  fit_m0 <- .fitHelper(data.train = .subset(data_combined, data_combined$A == 0L), 
                       regressor = outcome.regressor, 
                       RHS = "main", 
                       LHS = attr(data.rct$Y, "name"), 
                       comp = TRUE, type = "response")
  m0 <- fit_m0$predict(newdata = data_combined, type = "response")

  d0 <- .d0(data.rct = data.rct, 
            data.ec = data.ec, 
            prob.a1 = prob_a1, 
            stable = stable, 
            Y.hat = m0, 
            outcome.regressor = outcome.regressor, 
            ps.regressor = ps.regressor, ...)

  tau_hat <- .estOfInterest(d1, d0, data.rct$outcome.type)
  se_hat <-  .seOfInterest(d1, d0, tau_hat, n_rct, n_ec)

  dof <- ifelse(small.n.adj, max(n_all - {fit_m0$dof + fit_m1$dof}, 1), n_all)
  
  result <- list("tau.hat" = tau_hat,
                 "sd.hat" = se_hat / dof,
                 "ess.sel" = max(0.0, attr(d0, "ESS") - n_rct_a0))
  if (keep.difference) result$h <- .difference_contribution(d1, d0, tau_hat, n_rct, dof)
  result
}


#' @noRd
#' @param data.rct A dataInput object.
#' @param small.n.adj A logical.
#'
#' @returns A list containing tau.hat, the estimated treatment effect; and sd.hat
#'   the estimated standard error.
#' 
#' @include dataInput.R stopTests.R txEffect.R
#' @keywords internal
.aipw <- function(data.rct, data.ec = NULL, stable = FALSE, small.n.adj, 
                  ps.regressor, outcome.regressor, ..., keep.difference = FALSE) {

  stopifnot(
    "`data.rct` must be a dataInput object" = !missing(data.rct) && is.dataInput(data.rct),
    "`data.ec` must be NULL or a dataInput object" = is.null(data.ec) || is.dataInput(data.ec),
    "`stable` must be a logical" = .isLogicalVector(stable, 1L),
    "`small.n.adj` must be a logical" = !missing(small.n.adj) && 
      .isLogicalVector(small.n.adj, 1L),
    "`ps.regressor` must be a Regressor object" = !missing(ps.regressor) &&
      is.Regressor(ps.regressor),
    "`outcome.regressor` must be a Regressor object" = !missing(outcome.regressor) &&
      is.Regressor(outcome.regressor)
  )

  n_rct_a1 <- sum(data.rct$A)
  n_rct <- nrow(data.rct$data)

  data_ec <- data.rct
  data_ec$data <- as.data.frame(
    matrix(NA_real_, nrow = 0L, ncol = ncol(data.rct$data),
           dimnames = list(NULL, colnames(data.rct$data))))
  data_ec$Y <- numeric(0L)
  data_ec$A <- integer(0L)

  fit_ps <- .fitHelper(data.train = data.rct, 
                       regressor = ps.regressor, 
                       RHS = "ps", 
                       LHS = attr(data.rct$A, "name"), 
                       comp = FALSE, type = "response")

  prob_a1 <- fit_ps$predict(newdata = .combine(data.rct, data_ec), type = "response")

  # outcome model
  fit_m1 <- .fitHelper(data.train = .subset(data.rct, data.rct$A == 1L), 
                       regressor = outcome.regressor, 
                       RHS = "main", 
                       LHS = attr(data.rct$Y, "name"), 
                       comp = FALSE, type = "response")
  m1 <- fit_m1$predict(newdata = data.rct, type = "response")
  
  d1 <- .d1(data.rct = data.rct, 
            data.ec = data_ec, 
            prob.a1 = prob_a1, 
            Y.hat = m1)
  
  fit_m0 <- .fitHelper(data.train = .subset(data.rct, data.rct$A == 0L), 
                       regressor = outcome.regressor, 
                       RHS = "main", 
                       LHS = attr(data.rct$Y, "name"), 
                       comp = TRUE, type = "response")
  m0 <- fit_m0$predict(newdata = data.rct, type = "response")

  d0 <- .d0(data.rct = data.rct, 
            data.ec = data_ec, 
            prob.a1 = prob_a1, 
            stable = FALSE, 
            Y.hat = m0, ...)

  tau_hat <- .estOfInterest(d1, d0, data.rct$outcome.type)
  se_hat <-  .seOfInterest(d1, d0, tau_hat, n_rct, 0L)
  
  dof <- ifelse(small.n.adj, max(n_rct - {fit_m0$dof + fit_m1$dof}, 1), n_rct)
  
  result <- list("tau.hat" = tau_hat,
                 "sd.hat" = se_hat / dof)
  if (keep.difference) result$h <- .difference_contribution(d1, d0, tau_hat, n_rct, dof)
  result
}