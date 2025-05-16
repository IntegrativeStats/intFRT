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
.ipw <- function(data.rct, data.ec, stable, ps.method, ...) {
  
  stopifnot(
    "`data.rct` must be a dataInput object" = !missing(data.rct) && 
      .isDIProcessed(data.rct),
    "`data.ec` must be a dataInput object" = !missing(data.ec) && 
      .isDIProcessed(data.ec),
    "`stable` must be a logical" = !missing(stable) && 
      .isLogicalVector(stable, 1L)
  )
  
  n_rct <- nrow(data.rct$X)
  n_rct_a1 <- sum(data.rct$A)
  n_rct_a0 <- sum(data.rct$A == 0L)
  
  n_ec <- nrow(data.ec$X)
  
  n_all <- n_rct + n_ec
  
  prob_a1 <- .fitWithCaret_1model(data.train = data.rct, 
                                  data.test = .combine(data.rct, data.ec),
                                  outcome.type = "bin",
                                  trControl = append(caret::trainControl(method = "none"),
                                                     list("MoreArgs" = list("method" = ps.method,
                                                                            "family" = "binomial"))),
                                  outcome.name = "tx.name",
                                  model.name = "psName")$outcome.hat

  d1 <- .d1(data.rct = data.rct, 
            data.ec = data.ec, 
            prob.a1 = prob_a1, 
            Y.hat = rep(0.0, n_rct))
  
  d0 <- .d0(data.rct = data.rct, 
            data.ec = data.ec, 
            prob.a1 = prob_a1, 
            stable = stable, 
            Y.hat = rep(0.0, n_all), ...)
  
  args <- list(...)
  if (!all(c("outcome.type") %in% names(args))) {
    stop("required inputs not provided to .ipw; contact maintainer",
         call. = FALSE)
  }
  
  tau_hat <- .estOfInterest(d1, d0, args$outcome.type)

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
.aipwACW <- function(data.rct, data.ec, small.n.adj, stable, ps.method, ...) {
  
  stopifnot(
    "`data.rct` must be a dataInput object" = !missing(data.rct) && 
      .isDIProcessed(data.rct),
    "`data.ec` must be a dataInput object" = !missing(data.ec) && 
      .isDIProcessed(data.ec),
    "`small.n.adj` must be a logical" = !missing(small.n.adj) && 
      .isLogicalVector(small.n.adj, 1L),
    "`stable` must be a logical" = !missing(stable) && 
      .isLogicalVector(stable, 1L)
  )
  
  n_rct <- nrow(data.rct$X)
  n_rct_a1 <- sum(data.rct$A)
  n_rct_a0 <- sum(data.rct$A == 0L)
  
  n_ec <- nrow(data.ec$X)
  
  n_all <- n_rct + n_ec
  
  data_combined <- .combine(data.rct, data.ec)
  
  prob_a1 <- .fitWithCaret_1model(data.train = data.rct, 
                                  data.test = data_combined,
                                  outcome.type = "bin",
                                  trControl = append(caret::trainControl(method = "none"),
                                                     list("MoreArgs" = list("method" = ps.method,
                                                                            "family" = stats::binomial()))),
                                  outcome.name = "tx.name",
                                  model.name = "psName")$outcome.hat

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
  
  d1 <- .d1(data.rct = data.rct, 
            data.ec = data.ec, 
            prob.a1 = prob_a1, 
            Y.hat = m1$outcome.hat[seq_len(n_rct)])
  
  m0 <- .fitWithCaret_1model(data.train = .subset(data_combined, data_combined$A == 0L), 
                             data.test = data_combined,
                             trControl = args$rct.trControl, 
                             outcome.type = args$outcome.type,
                             outcome.name = "response.name",
                             model.name = "mainName",
                             comp = TRUE)
  
  d0 <- .d0(data.rct = data.rct, 
            data.ec = data.ec, 
            prob.a1 = prob_a1, 
            stable = stable, 
            Y.hat = m0$outcome.hat, ...)
  
  tau_hat <- .estOfInterest(d1, d0, args$outcome.type)
  se_hat <-  .seOfInterest(d1, d0, tau_hat, n_rct, n_ec)
  
  dof <- ifelse(small.n.adj, max(n_all - {m0$df + m1$df}, 1), n_all)

  list("tau.hat" = tau_hat,
       "sd.hat" = se_hat / dof,
       "ess.sel" = max(0.0, attr(d0, "ESS") - n_rct_a0))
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
.aipw <- function(data.rct, data.ec = NULL, stable = FALSE, small.n.adj, ps.method, ...) {

  stopifnot(
    "`data.rct` must be a dataInput object" = !missing(data.rct) &&
      .isDIProcessed(data.rct),
    "`small.n.adj` must be a logical" = !missing(small.n.adj) && 
      .isLogicalVector(small.n.adj, 1L)
  )

  n_rct_a1 <- sum(data.rct$A)
  n_rct <- nrow(data.rct$X)

  data_ec <- data.rct
  data_ec$X <- matrix(NA_real_, nrow = 0L, ncol = ncol(data.rct$X),
                      dimnames = list(NULL, colnames(data.rct$X)))
  data_ec$Y <- numeric(0L)
  data_ec$A <- integer(0L)

  prob_a1 <- .fitWithCaret_1model(data.train = data.rct, 
                                  data.test = .combine(data.rct, data_ec),
                                  outcome.type = "bin",
                                  trControl = append(caret::trainControl(method = "none"),
                                                     list("MoreArgs" = list("method" = ps.method,
                                                                            "family" = "binomial"))),
                                  outcome.name = "tx.name",
                                  model.name = "psName")$outcome.hat

  # outcome model
  args <- list(...)
  if (!all(c("rct.trControl", "outcome.type") %in% names(args))) {
    stop("required inputs not provided to perform RCT regression; contact maintainer",
         call. = FALSE)
  }
  m1 <- .fitWithCaret_1model(data.train = .subset(data.rct, data.rct$A == 1L), 
                             data.test = data.rct,
                             trControl = args$rct.trControl, 
                             outcome.type = args$outcome.type,
                             outcome.name = "response.name",
                             model.name = "mainName",
                             comp = FALSE)

  d1 <- .d1(data.rct = data.rct, 
            data.ec = data_ec, 
            prob.a1 = prob_a1, 
            Y.hat = m1$outcome.hat)
  
  m0 <- .fitWithCaret_1model(data.train = .subset(data.rct, data.rct$A == 0L), 
                             data.test = data.rct,
                             trControl = args$rct.trControl, 
                             outcome.type = args$outcome.type,
                             outcome.name = "response.name",
                             model.name = "mainName",
                             comp = TRUE)
  
  d0 <- .d0(data.rct = data.rct, 
            data.ec = data_ec, 
            prob.a1 = prob_a1, 
            stable = FALSE, 
            Y.hat = m0$outcome.hat, ...)
  
  tau_hat <- .estOfInterest(d1, d0, args$outcome.type)
  se_hat <-  .seOfInterest(d1, d0, tau_hat, n_rct, n_ec)
  
  dof <- ifelse(small.n.adj, max(n_rct - {m0$df + m1$df}, 1), n_rct)

  list("tau.hat" = tau_hat,
       "sd.hat" = se_hat / dof)
}