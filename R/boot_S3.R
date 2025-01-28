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
  list("tau.hat" = est.result$tau.hat,
       "sd.hat" = est.result$sd.hat,
       "ci" = c(est.result$tau.hat - stats::qnorm(1.0 - sig.level / 2.0) * est.result$sd.hat,
                est.result$tau.hat + stats::qnorm(1.0 - sig.level / 2.0) * est.result$sd.hat),
       "p.value" = (1.0 - stats::pnorm(abs(est.result$tau.hat / est.result$sd.hat))) * 2.0,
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
.boot.BorrowOM <-
  .boot.BorrowIPW <-
  .boot.BorrowStableIPW <-
  .boot.BorrowCW <- function(data.rct, data.ec, est.result, n.boot, n.cores, ...) {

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

  progressr::with_progress({
    prog_bar <- progressr::progressor(along = seq_len(n.boot))
    out_boot <- foreach::foreach(
      i = seq_len(n.boot), .packages = "intFRTKe") %dorng% {
        rct_a1 <- sample(which(data.rct$A == 1L), replace = TRUE)
        rct_a0 <- sample(which(data.rct$A == 0L), replace = TRUE)
        data_rct <- .subset(data.rct, c(rct_a1, rct_a0))
        
        ec_a0 <- sample(seq_len(nrow(data.ec$X)), replace = TRUE)
        data_ec <- .subset(data.ec, ec_a0)
        
        prog_bar()
          
        tryCatch(estFun("data.rct" = data_rct,
                        "data.ec" = data_ec, ...)$tau.hat,
                 error = function(e) { NA_real_ })
      }
  })
    
  if (n.cores > 1L) foreach::registerDoSEQ()

  est.result$sd.hat <- stats::sd(unlist(out_boot), na.rm = TRUE)
  
  if (any(is.na(out_boot))) {
    warning(paste0("There are ", sum(is.na(out_boot)),
                   " NA results in bootstrap for ", class(data.rct)[1L]))
  }
  
  .boot.default(data.rct = data.rct, 
                est.result = est.result, ...)
}

