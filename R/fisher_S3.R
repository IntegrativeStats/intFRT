.fisher <- function(data.rct, ...) {
  UseMethod(".fisher")
}

# Count numerical ties only when comparing FRT statistics. A trial-based
# scale protects differences close to zero, including in small outcome units.
.frt_geq <- function(x, y, outcome.type, trial.sd = 0) {
  scale <- if (outcome.type == "bin") 1 else trial.sd
  if (!is.finite(scale)) scale <- 0
  tol <- 64 * .Machine$double.eps * pmax(abs(x), abs(y), scale)
  x >= y | (is.finite(x) & is.finite(y) & abs(x - y) <= tol)
}

#' @importFrom stats fisher.test
# .fisher.NoBorrowDiM <- function(data.rct, outcome.type, n.fisher, ...) {
# 
#   stopifnot(
#     "`data.rct` must be a dataInput object" = !missing(data.rct) &&
#       is.dataInput(data.rct),
#     "`outcome.type` must be one of cont/bin" = !missing(outcome.type) &&
#       .isCharacterVector(outcome.type, 1L) && outcome.type %in% c("cont", "bin"),
#     "`n.fisher` must be an integer" = !missing(n.fisher) &&
#       .isIntegerVector(n.fisher, 1L) && n.fisher >= 0L
#   )
#   
#   if (n.fisher == 0L) { return(NULL) }
#   
#   if (outcome.type == "bin") {
#     
#     n_a0_y1 <- sum(data.rct$A == 0L & data.rct$Y == 1L)
#     n_a0_y0 <- sum(data.rct$A == 0L & data.rct$Y == 0L)
# 
#     n_a1_y1 <- sum(data.rct$A == 1L & data.rct$Y == 1L)
#     n_a1_y0 <- sum(data.rct$A == 1L & data.rct$Y == 0L)
#     
#     fit <- matrix(c(n_a1_y1, n_a0_y1, n_a1_y0, n_a0_y0), 2L, 2L,
#                   dimnames = list(c("t", "c"), c("Event", "No Event"))) |> fisher.test()
#     
#     list("method" = paste0(class(data.rct)[1L], "+FRT"),
#          "p.value" = fit$p.value)
#   } else {
#     .fisher.default(data.rct, outcome.type = outcome.type, 
#                     n.fisher = n.fisher, ...)
#   }
#   
# }

#' @import doParallel
#' @import foreach
#' @import progressr
#' @include estFun_S3.R
.fisher.default <- function(data.rct, data.ec, n.fisher, n.cores, est.result, seed = NULL, ...) {
  
  if (n.fisher == 0L) { return(NULL) }
  
  if (n.cores > 1L) {
    cl <- parallel::makeCluster(n.cores, type = "PSOCK")
    doParallel::registerDoParallel(cl)
    on.exit({
      try(parallel::stopCluster(cl), silent = TRUE)
      foreach::registerDoSEQ()
    }, add = TRUE)
  } else {
    foreach::registerDoSEQ()
  }
  
  if (is.null(seed)) seed <- sample.int(.Machine$integer.max, size = 1L)
  
  seeds <- withr::with_seed(seed,
                            sample.int(.Machine$integer.max, size = n.fisher))
  
  message("Running Fisher Information procedure")
  
  worker_function <- function(i, data.rct, data.ec, est.result, n.cores = 1L, ...) {
    withr::with_seed(
      seeds[i],
      {
        data_rct <- data.rct
        nm <- attr(data.rct$A, "name")
        
        data_rct$A <- unname(sample(data.rct$A))
        attr(data_rct$A, "name") <- nm
        
        tryCatch({
          fit <- estFun(data.rct = data_rct, data.ec = data.ec, n.cores = 1L, ..., debug = FALSE)
          list(est = fit$tau.hat, no.df = identical(fit$fallback.reason, "no_ec_residual_df"))
        }, intFRT_variance_error = function(e) list(error = e),
           error = function(e) list(est = est.result$tau.hat * NA_real_, no.df = FALSE))
        
      }
    )
  }
  
  iFisher <- NULL

  progressr::with_progress({
    p <- progressr::progressor(along = seq_len(n.fisher))
    
    draws <- foreach::foreach(iFisher = seq_len(n.fisher), .packages = "intFRT") %dopar% {
      result <- worker_function(iFisher, data.rct, data.ec, est.result, n.cores = 1L, ...)
      p()
      result
    }
  })
  
  # Re-throw the original condition on the main process, including for PSOCK.
  failed <- which(vapply(draws, function(z) !is.null(z$error), logical(1L)))
  if (length(failed)) {
    i <- failed[1L]
    e <- draws[[i]]$error
    e$message <- paste0("Randomization ", i, " failed: ", conditionMessage(e))
    stop(e)
  }
  estimates <- lapply(draws, "[[", "est")
  if (n.fisher > 1L) names(estimates) <- paste0("result.", seq_along(estimates))
  out_frt <- do.call(cbind, estimates)
  if (any(is.na(out_frt))) {
    warning("There are ", sum(is.na(out_frt)), " NA in ", class(data.rct)[1L], "+FRT")
  }
  
  tmp_frt <- out_frt
  tmp_frt[-1L, ] <- tmp_frt[-1L, ] - 1.0
  tmp_est <- est.result$tau.hat
  tmp_est[-1L] <- tmp_est[-1L] - 1.0
  
  type <- data.rct$outcome.type
  trial.sd <- stats::sd(data.rct$Y)
  count <- .frt_geq(abs(tmp_frt), abs(tmp_est), type, trial.sd)
  count_upper <- .frt_geq(tmp_frt, tmp_est, type, trial.sd)
  count_lower <- .frt_geq(-tmp_frt, -tmp_est, type, trial.sd)
  
  count <- cbind(rep(TRUE, nrow(tmp_frt)), count)
  count_upper <- cbind(rep(TRUE, nrow(tmp_frt)), count_upper)
  count_lower <- cbind(rep(TRUE, nrow(tmp_frt)), count_lower)
  rm(tmp_frt, tmp_est)
  
  frtp_t <- rowMeans(count, na.rm = TRUE)
  frtp_tu <- rowMeans(count_upper, na.rm = TRUE)
  frtp_tl <- rowMeans(count_lower, na.rm = TRUE)

  res <- list("method" = paste0(class(data.rct)[1L], "+FRT"),
              "est" = out_frt,
              "p.value" = cbind("lower" = frtp_tl, "est" = frtp_t, "upper" = frtp_tu))
  if (type == "cont" && inherits(data.rct, c("ConformalBorrowAIPW", "ConformalBorrowACW"))) {
    no.df <- vapply(draws, "[[", logical(1L), "no.df")
    res$fallback <- list(ec.residual.df = list(permutations = no.df, count = sum(no.df)))
  }
  res
}
