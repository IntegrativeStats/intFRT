.ada_gamma_no_rep <- function(data.rct, data.ec,
                              outcome.type,
                              gamma.grid,
                              n.rep.gamma,
                              n.cores,
                              ...) {
  
  id_nb <- length(gamma.grid)
  
  n_rct <- nrow(data.rct$X)
  n_full <- nrow(data.ec$X) + n_rct
  g <- NULL
  print("HERE")
  est_grid <- foreach::foreach(g = gamma.grid, 
    .packages = "intFRTKe") %dorng% {
      
      fit <- ec_borrow(data.rct = data.rct,
                       data.ec = data.ec,
                       outcome.type = outcome.type,
                       method = "CfAIPW",
                       n.fisher = 0L,
                       n.boot = 0L,
                       gamma.select = g,
                       n.cores = 1L, ...)
      fit$CfAIPW[c("tau.hat", "sd.hat", "d")]
    }
  
  res_grid <- lapply(seq_along(est_grid),
                     function(i) {
                       d_g <- est_grid[[i]]$d
                       d_0 <- est_grid[[id_nb]]$d
                       
                       d_dif <- d_g - c(d_0, rep(0, length(d_g) - length(d_0)))
                       var_dif_hat <- sum((d_dif - mean(d_dif))^2) / n_rct / n_full
                       
                       var_hat <- est_grid[[i]]$sd.hat^2
                       
                       if (gamma.grid[i] == 1) {
                         bias2_hat <- 0
                       } else {
                         bias2_hat <- max(
                           (est_grid[[i]]$tau.hat - est_grid[[id_nb]]$tau.hat)^2 - var_dif_hat,
                           0
                         )
                       }
                       mse_hat <- bias2_hat + var_hat
                       
                       # output
                       message("For gamma_sel = ", gamma.grid[i], ", MSE = ", mse_hat)
                       mse_hat
                     }) |> unlist()
  
  gamma.grid[which.min(res_grid)]
}

.ada_gamma_with_rep<- function(data.rct, data.ec,
                               outcome.type,
                               gamma.grid,
                               n.rep.gamma,
                               n.cores,
                               ...) {
  
  id_nb <- length(gamma.grid)
  
  g <- NULL
  est_grid <- foreach::foreach(g = gamma.grid, 
    .packages = "intFRTKe") %dorng% {
      
      fit1 <- ec_borrow(data.rct = data.rct,
                        data.ec = data.ec,
                        outcome.type = outcome.type,
                        method = "CfAIPW",
                        n.fisher = 0L,
                        n.boot = 0L,
                        gamma.select = g,
                        n.cores = 1L, ...)$CfAIPW$tau.hat
 
      fit2 <- numeric(n.rep.gamma)
      for (j in seq_len(n.rep.gamma)) {
        fold1 <- c(sample(which(data.rct$A == 1), replace = TRUE),
                   sample(which(data.rct$A == 0), replace = TRUE)) |> sort()
        
        fit2[j] <- ec_borrow(data.rct = .subset(data.rct, fold1),
                             data.ec = data.ec,
                             outcome.type = outcome.type,
                             method = "CfAIPW",
                             n.fisher = 0L,
                             n.boot = 0L,
                             gamma.select = g,
                             n.cores = 1L, ...)$CfAIPW$tau.hat
      }
      c(fit1, fit2)
      
    }
  
  res_grid <- lapply(seq_along(est_grid),
                     function(i) {
                       var_hat <- var(est_grid[[i]][-1L])
                       
                       if (gamma.grid[i] == 1) {
                         bias2_hat <- 0.0
                       } else {
                         tmp <- {est_grid[[i]][-1L] - est_grid[[id_nb]][-1L]} |> var()
                         bias2_hat <- max(
                           {est_grid[[i]][1L] - est_grid[[id_nb]][1L]}^2 - tmp,
                           0.0
                         )
                       }
                       mse_hat <- bias2_hat + var_hat
                       
                       message("For gamma_sel = ", gamma.grid[i], ", MSE = ", mse_hat)
                       mse_hat
                     }) |> unlist()
  
  gamma.grid[which.min(res_grid)]

}