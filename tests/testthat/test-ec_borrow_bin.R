data_rct$Y <- as.integer(data_rct$Y < stats::quantile(data_rct$Y, probs = 0.6))
attr(data_rct$Y, "name") <- "Y"
data_ec$Y <- as.integer(data_ec$Y < stats::quantile(data_ec$Y, probs = 0.6))
attr(data_ec$Y, "name") <- "Y"

test_that("compare original to new for a CfAIPW", {
  
  for (score in c("NN", "NNR", "localAR", "stdAR", "CQR",
                  "AR", "HPS", "APS", "RANK", "BCE", "HL", "SHL", "MSE", "EL")) {
    if (score == "CQR") cf.regressor <- Regressor("grf", list(quantiles = 0.05))
    if (score %in% c("NN", "NNR")) cf.regressor <- Regressor("NN", list(k = 1L))
    if (!score %in% c("NN", "NNR", "CQR")) cf.regressor <- Regressor("glm", list(family = "binomial"))
    
    new <- withr::with_seed(1234, ec_borrow(
      data.rct = data_rct, data.ec = data_ec,
      outcome.type = "bin",
      method = "CfAIPW",
      cf.regressor = cf.regressor,
      n.fisher = 3, n.boot = 100,
      gamma.select = 0.6, max.r = Inf,
      cf.control = list(type = "cv+", cv.folds = 10, split.train = 0.75, score = score,
                        n.min = 3L, label.conditional = FALSE),
      small.n.adj = TRUE,
      seed = 684654
    ))
    X = rbind(model.matrix(data_rct$models$ss, data_rct$data), 
              model.matrix(data_ec$models$ss, data_ec$data))
    
    orig <- withr::with_seed(1234, ec_borrow_bin(
      Y = c(data_rct$Y, data_ec$Y),
      A = c(data_rct$A, data_ec$A),
      S = c(rep(1, nrow(data_rct$data)), rep(0, nrow(data_ec$data))),
      X = X,
      method = "Conformal Selective Borrow AIPW",
      family = "binomial",
      n_fisher = 3,
      n_boot = 100,
      gamma_sel = 0.6,
      cf = "cv+",
      cf_score = ifelse(score == "stdAR", "Standardized AR", ifelse(score == "localAR", "local AR", score)),
      cf_model = ifelse(score == "CQR", "rf", "glm"),
      split_train = 0.75,
      cv_fold = 10,
      outcome_model = "glm",
      max_r = Inf,
      sig_level = 0.05,
      small_n_adj = TRUE,
      parallel = FALSE,
      n_cores = parallel::detectCores(logical = FALSE),
      output_frt = TRUE,
      sd_est = ifelse(score == "stdAR", "direct", "model"),
      seed = 684654
    ))
    
    expect_equal(unname(new$CfAIPW$tau.hat), unname(orig$res$est[1L:3L]))
    expect_equal(unname(new$CfAIPW$sd.hat), unname(orig$res$se[1L:3L]))
    expect_equal(unname(new$CfAIPW$ci[, 1L]), unname(orig$res$ci_l[1L:3L]))
    expect_equal(unname(new$CfAIPW$ci[, 2L]), unname(orig$res$ci_u[1L:3L]))
    expect_equal(unname(new$CfAIPW$p.value[,1L]), unname(orig$res$p_value_lower[1L:3L]))
    expect_equal(unname(new$CfAIPW$p.value[,2L]), unname(orig$res$p_value[1L:3L]))
    expect_equal(unname(new$CfAIPW$p.value[,3L]), unname(orig$res$p_value_upper[1L:3L]))
    expect_equal(unname(new$CfAIPW$n.sel), lengths(orig$out$id_sel)[1L])
    expect_equal(unname(new$CfAIPW$ess.sel), orig$out$ess_sel[1L])
    
    expect_equal(unname(new$"CfAIPW+FRT"$p.value[, 1L]), orig$res$p_value_lower[4L:6L])
    expect_equal(unname(new$"CfAIPW+FRT"$p.value[, 2L]), orig$res$p_value[4L:6L])
    expect_equal(unname(new$"CfAIPW+FRT"$p.value[, 3L]), orig$res$p_value_upper[4L:6L])
    expect_equal(unname(new$"CfAIPW+FRT"$est), matrix(orig$out_frt$est, nrow = 3L))
  }
})

test_that("compare original to new for a CfAIPW", {
  
  for (score in c("NN", "NNR", "localAR", "stdAR", "CQR",
                  "AR", "HPS", "APS", "RANK", "BCE", "HL", "SHL", "MSE", "EL")) {
    if (score == "CQR") cf.regressor <- Regressor("grf", list(quantiles = 0.05))
    if (score %in% c("NN", "NNR")) cf.regressor <- Regressor("NN", list(k = 1L))
    if (!score %in% c("NN", "NNR", "CQR")) cf.regressor <- Regressor("glm", list(family = "binomial"))
    new <- withr::with_seed(1234, ec_borrow(
      data.rct = data_rct, data.ec = data_ec,
      outcome.type = "bin",
      method = "CfACW",
      cf.regressor = cf.regressor,
      n.fisher = 10, n.boot = 100,
      gamma.select = 0.6, max.r = Inf,
      cf.control = list(type = "cv+", cv.folds = 10, split.train = 0.75, score = score,
                        n.min = 3L, label.conditional = FALSE),
      small.n.adj = TRUE,
      seed = 684654
    ))
    
    X = rbind(model.matrix(data_rct$models$ss, data_rct$data), 
              model.matrix(data_ec$models$ss, data_ec$data))
    colnames(X)[1] <- "Intercept"
    
    orig <- withr::with_seed(1234, ec_borrow_bin(
      Y = c(data_rct$Y, data_ec$Y),
      A = c(data_rct$A, data_ec$A),
      S = c(rep(1, nrow(data_rct$data)), rep(0, nrow(data_ec$data))),
      X = X,
      method = "Conformal Selective Borrow ACW",
      family = "binomial",
      n_fisher = 10,
      n_boot = 100,
      gamma_sel = 0.6,
      cf = "cv+",
      cf_score = ifelse(score == "stdAR", "Standardized AR", ifelse(score == "localAR", "local AR", score)),
      cf_model = ifelse(score == "CQR", "rf", "glm"),
      split_train = 0.75,
      cv_fold = 10,
      outcome_model = "glm",
      max_r = Inf,
      sig_level = 0.05,
      small_n_adj = TRUE,
      parallel = FALSE,
      n_cores = parallel::detectCores(logical = FALSE),
      output_frt = TRUE,
      sd_est = ifelse(score == "stdAR", "direct", "model"),
      seed = 684654
    ))
    
    expect_equal(unname(new$CfACW$tau.hat), unname(orig$res$est[1L:3L]))
    expect_equal(unname(new$CfACW$sd.hat), unname(orig$res$se[1L:3L]))
    expect_equal(unname(new$CfACW$ci[, 1L]), unname(orig$res$ci_l[1L:3L]))
    expect_equal(unname(new$CfACW$ci[, 2L]), unname(orig$res$ci_u[1L:3L]))
    expect_equal(unname(new$CfACW$p.value[,1L]), unname(orig$res$p_value_lower[1L:3L]))
    expect_equal(unname(new$CfACW$p.value[,2L]), unname(orig$res$p_value[1L:3L]))
    expect_equal(unname(new$CfACW$p.value[,3L]), unname(orig$res$p_value_upper[1L:3L]))
    expect_equal(unname(new$CfACW$n.sel), lengths(orig$out$id_sel)[1L])
    expect_equal(unname(new$CfACW$ess.sel), orig$out$ess_sel[1L])
    
    expect_equal(unname(new$"CfACW+FRT"$p.value[, 1L]), orig$res$p_value_lower[4L:6L])
    expect_equal(unname(new$"CfACW+FRT"$p.value[, 2L]), orig$res$p_value[4L:6L])
    expect_equal(unname(new$"CfACW+FRT"$p.value[, 3L]), orig$res$p_value_upper[4L:6L])
    expect_equal(unname(new$"CfACW+FRT"$est), matrix(orig$out_frt$est, nrow = 3L), tol = 1e-6)
  }
})

test_that("compare original to new for non-conformal methods", {
  
  for (method in c("NbUnadj", "NbCovAdj", "Naive", "OM", "IPW", "sIPW", "CW", "AIPW", "ACW")) {
    
    new <- withr::with_seed(1234, ec_borrow(
      data.rct = data_rct, data.ec = data_ec,
      outcome.type = "bin",
      method = method,
      n.fisher = 10, n.boot = 100,
      gamma.select = 0.6, max.r = Inf,
      small.n.adj = TRUE,
      seed = 684654
    ))
    
    method_orig <-
      switch(method,
             "NbUnadj" = "No Borrow DiM",
             "NbCovAdj" = "No Borrow AIPW",
             "Naive" = "Borrow Naive",
             "OM" = "Borrow OM",
             "IPW" = "Borrow IPW",
             "sIPW" = "Borrow staIPW",
             "CW" = "Borrow CW",
             "AIPW" = "Borrow AIPW",
             "ACW" = "Borrow ACW")
    
    X = rbind(model.matrix(data_rct$models$ss, data_rct$data), 
              model.matrix(data_ec$models$ss, data_ec$data))
    colnames(X)[1] <- "Intercept"
    
    orig <- withr::with_seed(1234, ec_borrow_bin(
      Y = c(data_rct$Y, data_ec$Y),
      A = c(data_rct$A, data_ec$A),
      S = c(rep(1, nrow(data_rct$data)), rep(0, nrow(data_ec$data))),
      X = X,
      method = method_orig,
      family = "binomial",
      n_fisher = 10,
      n_boot = 100,
      gamma_sel = 0.6,
      cf = "cv+",
      cf_score = ifelse(score == "stdAR", "Standardized AR", ifelse(score == "localAR", "local AR", score)),
      cf_model = ifelse(score == "CQR", "rf", "glm"),
      split_train = 0.75,
      cv_fold = 10,
      outcome_model = "glm",
      max_r = Inf,
      sig_level = 0.05,
      small_n_adj = TRUE,
      parallel = FALSE,
      n_cores = parallel::detectCores(logical = FALSE),
      output_frt = TRUE,
      sd_est = ifelse(score == "stdAR", "direct", "model"),
      seed = 684654
    ))
    
    expect_equal(unname(new[[method]]$tau.hat), unname(orig$res$est[1L:3L]))
    expect_equal(unname(new[[method]]$sd.hat), unname(orig$res$se[1L:3L]))
    expect_equal(unname(new[[method]]$ci[, 1L]), unname(orig$res$ci_l[1L:3L]))
    expect_equal(unname(new[[method]]$ci[, 2L]), unname(orig$res$ci_u[1L:3L]))
    expect_equal(unname(new[[method]]$p.value[,1L]), unname(orig$res$p_value_lower[1L:3L]))
    expect_equal(unname(new[[method]]$p.value[,2L]), unname(orig$res$p_value[1L:3L]))
    expect_equal(unname(new[[method]]$p.value[,3L]), unname(orig$res$p_value_upper[1L:3L]))
    expect_equal(unname(new[[method]]$n.sel), lengths(orig$out$id_sel)[1L])
    expect_equal(unname(new[[method]]$ess.sel), orig$out$ess_sel[1L])
    
    expect_equal(unname(new[[paste0(method, "+FRT")]]$p.value[, 1L]), orig$res$p_value_lower[4L:6L])
    expect_equal(unname(new[[paste0(method, "+FRT")]]$p.value[, 2L]), orig$res$p_value[4L:6L])
    expect_equal(unname(new[[paste0(method, "+FRT")]]$p.value[, 3L]), orig$res$p_value_upper[4L:6L])
    expect_equal(unname(new[[paste0(method, "+FRT")]]$est), matrix(orig$out_frt$est, nrow = 3L), tol = 1e-6)
  }
})

test_that("compare original to new for a CfAIPW", {
  
  for (score in c("NN")) {
    if (score %in% c("NN")) cf.regressor <- Regressor("NN", list(k = 1L))
    new <- withr::with_seed(1234, ec_borrow(
      data.rct = data_rct, data.ec = data_ec,
      outcome.type = "bin",
      method = "CfACW",
      cf.regressor = cf.regressor,
      n.fisher = 10, n.boot = 100,
      gamma.select = 0.6, max.r = Inf,
      cf.control = list(type = "cv+", cv.folds = 10, split.train = 0.75, score = score,
                        n.min = 3L, label.conditional = TRUE),
      small.n.adj = TRUE,
      seed = 684654
    ))
    
    X = rbind(model.matrix(data_rct$models$ss, data_rct$data), 
              model.matrix(data_ec$models$ss, data_ec$data))
    colnames(X)[1] <- "Intercept"
    
    orig <- withr::with_seed(1234, ec_borrow_bin(
      Y = c(data_rct$Y, data_ec$Y),
      A = c(data_rct$A, data_ec$A),
      S = c(rep(1, nrow(data_rct$data)), rep(0, nrow(data_ec$data))),
      X = X,
      method = "Conformal Selective Borrow ACW",
      family = "binomial",
      n_fisher = 10,
      n_boot = 100,
      gamma_sel = 0.6,
      cf = "cv+",
      cf_score = "LC",
      cf_model = "NN",
      split_train = 0.75,
      cv_fold = 10,
      outcome_model = "glm",
      max_r = Inf,
      sig_level = 0.05,
      small_n_adj = TRUE,
      parallel = FALSE,
      n_cores = parallel::detectCores(logical = FALSE),
      output_frt = TRUE,
      sd_est = ifelse(score == "stdAR", "direct", "model"),
      seed = 684654
    ))
    
    expect_equal(unname(new$CfACW$tau.hat), unname(orig$res$est[1L:3L]))
    expect_equal(unname(new$CfACW$sd.hat), unname(orig$res$se[1L:3L]))
    expect_equal(unname(new$CfACW$ci[, 1L]), unname(orig$res$ci_l[1L:3L]))
    expect_equal(unname(new$CfACW$ci[, 2L]), unname(orig$res$ci_u[1L:3L]))
    expect_equal(unname(new$CfACW$p.value[,1L]), unname(orig$res$p_value_lower[1L:3L]))
    expect_equal(unname(new$CfACW$p.value[,2L]), unname(orig$res$p_value[1L:3L]))
    expect_equal(unname(new$CfACW$p.value[,3L]), unname(orig$res$p_value_upper[1L:3L]))
    expect_equal(unname(new$CfACW$n.sel), lengths(orig$out$id_sel)[1L])
    expect_equal(unname(new$CfACW$ess.sel), orig$out$ess_sel[1L])
    
    expect_equal(unname(new$"CfACW+FRT"$p.value[, 1L]), orig$res$p_value_lower[4L:6L])
    expect_equal(unname(new$"CfACW+FRT"$p.value[, 2L]), orig$res$p_value[4L:6L])
    expect_equal(unname(new$"CfACW+FRT"$p.value[, 3L]), orig$res$p_value_upper[4L:6L])
    expect_equal(unname(new$"CfACW+FRT"$est), matrix(orig$out_frt$est, nrow = 3L), tol = 1e-6)
  }
})