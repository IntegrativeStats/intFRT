#' @importFrom doRNG "%dorng%"
.ada_gamma_with_rep<- function(data.rct, data.ec,
                               gamma.grid,
                               n.rep.gamma,
                               n.cores,
                               method = NULL,
                               n.fisher = 0L,
                               n.boot = 0L,
                               gamma.select = 0.0,
                               ...) {
  
  id_nb <- length(gamma.grid)
  
  g <- NULL
  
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
  
  worker_fun <- function(ig, data.rct, data.ec, n.rep.gamma, ...) {

    fit1 <- ec_borrow(data.rct = data.rct,
                      data.ec = data.ec,
                      outcome.type = data.rct$outcome.type,
                      method = "CfAIPW",
                      n.fisher = 0L,
                      n.boot = 0L,
                      gamma.select = gamma.grid[ig],
                      n.cores = 1L, ...)$CfAIPW$tau.hat[1L]
    
    fit2 <- numeric(n.rep.gamma)
    
    for (j in seq_len(n.rep.gamma)) {
      fold1 <- c(sample(which(data.rct$A == 1), replace = TRUE),
                 sample(which(data.rct$A == 0), replace = TRUE)) |> sort()
      fit2[j] <- ec_borrow(data.rct = .subset(data.rct,  fold1),
                           data.ec = data.ec,
                           outcome.type = data.rct$outcome.type,
                           method = "CfAIPW",
                           n.fisher = 0L,
                           n.boot = 0L,
                           gamma.select = gamma.grid[ig],
                           n.cores = 1L, ...)$CfAIPW$tau.hat[1L]
    }
    c(fit1, fit2)
    
  }

  iGrid <- NULL

  progressr::with_progress({
    p <- progressr::progressor(along = seq_len(n.boot))
    
    est_grid <- foreach::foreach(iGrid = seq_along(gamma.grid), .combine = rbind,
                                 .packages = "intFRT") %dorng% {
      result <- worker_fun(ig = iGrid,
                           data.rct = data.rct, data.ec = data.ec, n.rep.gamma = n.rep.gamma, ...)
      p()
      result
    }
  })
  
  est_one <- est_grid[, 1L]
  est_grid <- est_grid[, -1L]
  last_grid <- nrow(est_grid)

  var_hat <- apply(est_grid, 1L, var)
  bias_hat <- {est_one - est_one[last_grid]}^2 -
    apply(sweep(est_grid, 2, est_grid[last_grid, ], FUN = "-"), 1L, var)
  bias_hat <- pmax(bias_hat, 0.0)
  res_grid <- bias_hat + var_hat
  names(res_grid) <- gamma.grid
  
  list("selected" = gamma.grid[which.min(res_grid)],
       "mse.hat" = res_grid)

}