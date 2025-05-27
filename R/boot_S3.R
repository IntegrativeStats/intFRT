#' @noRd
#' @param data.rct A dataInput object.
.boot <- function(data.rct, ...) {
  UseMethod(".boot")
}

#' @noRd
#' @param data.rct A dataInput object - used only to identify estimator type
#' @param est.result A list containing key analysis results. Expected to 
#'   include tau.hat, sd.hat, est.id, and ess.sel
#' @param sig.level A numeric. The significance level for CI estimates.
#' 
#' @returns A list containing:
#'   \item{tau.hat}{The estimated treatment effect.}
#'   \item{sd.hat}{The estimated standard error.}
#'   \item{ci}{The (1-sig.level) confidence interval of tau.hat.}
#'   \item{p.value}{The p.value.}
#'   \item{n.sel}{The number of participants selected for borrowing from the EC dataset.}
#'   \item{ess.sel}{The effective sample size of the borrowed subset.}
#' @importFrom stats pnorm qnorm
.boot.default <- function(data.rct, est.result, sig.level, ...) {
  sig <- stats::qnorm(1.0 - sig.level / 2.0)

  if (length(est.result$tau.hat) == 3L) {
    ci <- matrix(0.0, nrow = 3L, ncol = 2L)
    ci[1L, ] <- c(est.result$tau.hat[1L] - sig * est.result$sd.hat[1L],
                  est.result$tau.hat[1L] + sig * est.result$sd.hat[1L])
    ci[2L:3L, ] <- cbind(est.result$tau.hat[2L:3L] * exp(-sig * est.result$sd.hat[2L:3L] / est.result$tau.hat[2L:3L]),
                         est.result$tau.hat[2L:3L] * exp( sig * est.result$sd.hat[2L:3L] / est.result$tau.hat[2L:3L]))
    z_score <- c(est.result$tau.hat[1L] / est.result$sd.hat[1L],
                 log(est.result$tau.hat[2L:3L]) / {est.result$sd.hat[2L:3L] / est.result$tau.hat[2L:3L]})
    p_value <- cbind("lower" = stats::pnorm(z_score),
                     "est" = (1.0 - stats::pnorm(abs(z_score))) * 2.0,
                     "upper" = 1.0 - stats::pnorm(z_score))
  } else {
    ci <- c(est.result$tau.hat - sig * est.result$sd.hat,
            est.result$tau.hat + sig * est.result$sd.hat)
    z_score <- est.result$tau.hat / est.result$sd.hat
    p_value <- cbind("lower" = stats::pnorm(z_score),
                     "est" = (1.0 - stats::pnorm(abs(z_score))) * 2.0,
                     "upper" = 1.0 - stats::pnorm(z_score))
  }

  list("tau.hat" = est.result$tau.hat,
       "sd.hat" = est.result$sd.hat,
       "ci" = ci,
       "p.value" = p_value,
       "n.sel" = length(est.result$id.sel),
       "ess.sel" = est.result$ess.sel)
  
}

#' @noRd
#' @param data.rct A dataInput object.
#' @param data.ec A dataInput object.
#' @param est.result A list containing key analysis results. Expected to 
#'   include tau.hat, sd.hat, est.id, and ess.sel
#' @param n.boot A scalar integer. The number of bootstrap iterations.
#' @param n.cores A scalar integer. The number of cores for possible parallel
#'   processing.
#' 
#' @returns A list containing:
#'   \item{tau.hat}{The estimated treatment effect.}
#'   \item{sd.hat}{The estimated standard error.}
#'   \item{ci}{The (1-sig.level) confidence interval of tau.hat.}
#'   \item{p.value}{The p.value.}
#'   \item{n.sel}{The number of participants selected for borrowing from the EC dataset.}
#'   \item{ess.sel}{The effective sample size of the borrowed subset.}
#'   
#' @importFrom stats pnorm qnorm sd
#' @import doParallel
#' @importFrom doRNG '%dorng%'
#' @import foreach
#' @import progressr
#' @include estFun_S3.R
.boot.NoBorrowDiM <-
  .boot.BorrowOM <-
  .boot.BorrowIPW <-
  .boot.BorrowStableIPW <-
  .boot.BorrowCW <- function(data.rct, data.ec, est.result, n.boot, n.cores, seed = NULL, ...) {

  stopifnot(
    "`data.rct` must be a dataInput object" = !missing(data.rct) && 
      .isDIProcessed(data.rct),
    "`data.ec` must be a dataInput object" = !missing(data.ec) && 
      .isDIProcessed(data.ec),
    "`est.result` must be a list object" = !missing(est.result) && 
      is.vector(est.result, mode = "list"),
    "`n.boot` must be a non-negative integer" = !missing(n.boot) && {
      .isIntegerVector(n.boot, 1L) && n.boot >= 0L},
    "`n.cores` must be a positive integer" = !missing(n.cores) && 
      .isIntegerVector(n.cores, 1L) && n.cores >= 1L
  )

  if (n.boot == 0L) 
    return( .boot.default(data.rct = data.rct, 
                          est.result = est.result, ...) )
  
  if (n.cores > 1L) {
    cluster = parallel::makeCluster(n.cores, type = "PSOCK")
    doParallel::registerDoParallel(cl = cluster)
    on.exit(parallel::stopCluster(cluster))
  }

  message("Running bootstrap")
  #progressr::handlers(global = TRUE)

  if (is.null(seed)) seed <- sample.int(.Machine$integer.max, size = 1L)

  seeds <- withr::with_seed(seed,
                            sample.int(.Machine$integer.max, size = n.boot))
    
  i <- NULL
  progressr::with_progress({
    prog_bar <- progressr::progressor(along = seq_len(n.boot))
    out_boot <- foreach::foreach(
      i = seq_len(n.boot), .packages = "intFRTKe", .combine = rbind) %dopar% {
        withr::with_seed(
          seeds[i],
          {
            rct_a1 <- sample(which(data.rct$A == 1L), replace = TRUE)
            rct_a0 <- sample(which(data.rct$A == 0L), replace = TRUE)
            data_rct <- .subset(data.rct, c(rct_a1, rct_a0))
        
            ec_a0 <- sample(seq_len(nrow(data.ec$X)), replace = TRUE)
            data_ec <- .subset(data.ec, ec_a0)
            
            prog_bar()
            
            
            tryCatch(estFun("data.rct" = data_rct,
                            "data.ec" = data_ec, ...)$tau.hat,
                     error = function(e) { NA_real_ })
          })
      }
  })

  if (n.cores > 1L) foreach::registerDoSEQ()

  est.result$sd.hat <- apply(out_boot, 2L, stats::sd, na.rm = TRUE)
  
  if (any(is.na(out_boot))) {
    warning(paste0("There are ", sum(is.na(out_boot)),
                   " NA results in bootstrap for ", class(data.rct)[1L]))
  }
  
  .boot.default(data.rct = data.rct, 
                est.result = est.result, ...)
}

