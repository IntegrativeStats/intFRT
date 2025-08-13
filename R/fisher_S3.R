.fisher <- function(data.rct, ...) {
  UseMethod(".fisher")
}

#' @importFrom stats fisher.test
# .fisher.NoBorrowDiM <- function(data.rct, outcome.type, n.fisher, ...) {
# 
#   stopifnot(
#     "`data.rct` must be a dataInput object" = !missing(data.rct) &&
#       .isDIProcessed(data.rct),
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
#' @import doRNG %dorng$
#' @import foreach
#' @import progressor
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
        
        tryCatch(estFun(data.rct = data_rct, data.ec = data.ec, n.cores = 1L, ..., debug = FALSE)$tau.hat,
                 error = function(e) { NA_real_ })
        
      }
    )
  }
  
  out_frt <- vector("list", n.fisher)
  iFisher <- NULL

  progressr::with_progress({
    p <- progressr::progressor(along = seq_len(n.fisher))
    
    out_frt <- foreach::foreach(iFisher = seq_len(n.fisher), .combine = cbind, 
                                .packages = "intFRT") %dopar% {
      result <- worker_function(iFisher, data.rct, data.ec, est.result, n.cores = 1L, ...)
      p()
      result
    }
  })
  
  if (!is.matrix(out_frt)) out_frt <- matrix(out_frt, ncol = 1L)

  if (ncol(out_frt) < n.fisher) {
    warning("ncol(out_frt) is ", nrow(out_frt), " for ", class(data.rct)[1L], "+FRT")
  }
  if (any(is.na(out_frt))) {
    warning("There are ", sum(is.na(out_frt)), " NA in ", class(data.rct)[1L], "+FRT")
  }
  
  tmp_frt <- out_frt
  tmp_frt[-1L, ] <- tmp_frt[-1L, ] - 1.0
  tmp_est <- est.result$tau.hat
  tmp_est[-1L] <- tmp_est[-1L] - 1.0
  
  count <- abs(tmp_frt) >= abs(tmp_est)
  count_upper <- {tmp_frt - tmp_est} >= 0.0
  count_lower <- {tmp_frt - tmp_est} <= 0.0
  
  count <- cbind(rep(TRUE, nrow(tmp_frt)), count)
  count_upper <- cbind(rep(TRUE, nrow(tmp_frt)), count_upper)
  count_lower <- cbind(rep(TRUE, nrow(tmp_frt)), count_lower)
  rm(tmp_frt, tmp_est)
  
  frtp_t <- rowMeans(count, na.rm = TRUE)
  frtp_tu <- rowMeans(count_upper, na.rm = TRUE)
  frtp_tl <- rowMeans(count_lower, na.rm = TRUE)

  list("method" = paste0(class(data.rct)[1L], "+FRT"),
       "est" = out_frt,
       "p.value" = cbind("lower" = frtp_tl, "est" = frtp_t, "upper" = frtp_tu))
}