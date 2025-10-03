test_that("`ec_borrow` input checks work as expected", {
  
  expect_error(
    ec_borrow(data.rct = NULL, data.ec = data_ec),
    "`data.rct` must be provided"
  )
  expect_error(
    ec_borrow(data.rct = list(a = 1), data.ec = data_ec),
    "`data.rct` must be provided"
  )
  
  expect_error(
    ec_borrow(data.rct = data_rct, data.ec = NULL),
    "`data.ec` must be provided"
  )
  expect_error(
    ec_borrow(data.rct = data_rct, data.ec = list(c = 3)),
    "`data.ec` must be provided"
  )
  
  expect_error(
    ec_borrow(data.rct = data_rct, data.ec = data_ec, outcome.regressor = "glm"),
    "`outcome.regressor` must be a Regressor obj"
  )
  expect_error(
    ec_borrow(data.rct = data_rct, data.ec = data_ec,
              ps.regressor = "glm"),
    "`ps.regressor` must be a Regressor obj"
  )
  expect_error(
    ec_borrow(data.rct = data_rct, data.ec = data_ec, ss.regressor = "glm"),
    "`ss.regressor` must be a Regressor obj"
  )
  
  expect_error(
    ec_borrow(data.rct = data_rct, data.ec = data_ec, n.fisher = "not_an_integer"),
    "`n.fisher` must be an integer"
  )
  expect_error(
    ec_borrow(data.rct = data_rct, data.ec = data_ec, n.fisher = 2.5),
    "`n.fisher` must be an integer"
  )
  
  expect_error(
    ec_borrow(data.rct = data_rct, data.ec = data_ec, n.boot = "not_an_integer"),
    "`n.boot` must be an integer"
  )
  expect_error(
    ec_borrow(data.rct = data_rct, data.ec = data_ec, n.boot = 2.5),
    "`n.boot` must be an integer"
  )
  
  expect_error(
    ec_borrow(data.rct = data_rct, data.ec = data_ec, gamma.select = -1),
    "`gamma.select` must be a non-negative scalar numeric"
  )
  expect_error(
    ec_borrow(data.rct = data_rct, data.ec = data_ec, gamma.select = "not_numeric"),
    "`gamma.select` must be a non-negative scalar numeric"
  )
  
  expect_error(
    ec_borrow(data.rct = data_rct, data.ec = data_ec, max.r = -1),
    "`max.r` must be a positive scalar numeric"
  )
  expect_error(
    ec_borrow(data.rct = data_rct, data.ec = data_ec, max.r = "not_numeric"),
    "`max.r` must be a positive scalar numeric"
  )
  
  expect_error(
    ec_borrow(data.rct = data_rct, data.ec = data_ec, cf.control = "not_a_list"),
    "`cf.control` must be a list"
  )
  expect_error(
    ec_borrow(data.rct = data_rct, data.ec = data_ec, cf.control = NULL),
    "`cf.control` must be a list"
  )
  
  # Add a positive case to ensure valid inputs work
  expect_error(
    ec_borrow(data.rct = data_rct, data.ec = data_ec),
    NA
  )
})

test_that("compare original to new for a CfAIPW", {
  
  for (score in c("AR", "localAR", "CQR")) {
    if (score == "CQR") cf.regressor <- Regressor("grf", list(quantiles = 0.05))
    if (score != "CQR") cf.regressor <- Regressor("glm")
    new <- withr::with_seed(
      1234,
      ec_borrow(
        data.rct = data_rct, data.ec = data_ec,
        outcome.type = "cont",
        method = "CfAIPW",
        n.fisher = 10, n.boot = 100,
        gamma.select = 0.6, max.r = Inf,
        cf.regressor = cf.regressor,
        cf.control = list(type = "cv+", cv.folds = 10, split.train = 0.75, score = score, n.min = 3L),
        small.n.adj = TRUE,
        seed = 684654
      ))
    
    orig <- withr::with_seed(1234, ec_borrow_orig(
      Y = c(data_rct$Y, data_ec$Y),
      A = c(data_rct$A, data_ec$A),
      S = c(rep(1, nrow(data_rct$data)), rep(0, nrow(data_ec$data))),
      X = rbind(model.matrix(data_rct$models$ss, data_rct$data),
                model.matrix(data_ec$models$ss, data_ec$data)),
      method = "Conformal Selective Borrow AIPW",
      family = "gaussian",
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
    
    expect_equal(unname(new$CfAIPW$tau.hat), unname(orig$res$est[1L]))
    expect_equal(unname(new$CfAIPW$sd.hat), unname(orig$res$se[1L]))
    expect_equal(unname(new$CfAIPW$ci[1L]), unname(orig$res$ci_l[1L]))
    expect_equal(unname(new$CfAIPW$ci[2L]), unname(orig$res$ci_u[1L]))
    expect_equal(unname(new$CfAIPW$p.value[2L]), unname(orig$res$p_value[1L]))
    expect_equal(unname(new$CfAIPW$n.sel), lengths(orig$out$id_sel)[1L])
    expect_equal(unname(new$CfAIPW$ess.sel), orig$out$ess_sel[1L])
    
    expect_equal(unname(new$"CfAIPW+FRT"$p.value[2L]), orig$res$p_value[2L])
    expect_equal(unname(new$"CfAIPW+FRT"$est), matrix(orig$out_frt$est, nrow = 1L))
  }
})



test_that("compare original to new for a CfACW", {
  
  for (score in c("AR", "localAR", "CQR")) {
    if (score == "CQR") cf.regressor <- Regressor("grf", list(quantiles = 0.05))
    if (score != "CQR") cf.regressor <- Regressor("glm")
    
    if (score == "CQR") data_rct$models$cf <- ~ -1 + X1*X2
    new <- withr::with_seed(1234, ec_borrow(
      data.rct = data_rct, data.ec = data_ec,
      outcome.type = "cont",
      method = "CfACW",
      n.fisher = 10, n.boot = 100,
      gamma.select = 0.6, max.r = Inf,
      cf.regressor = cf.regressor,
      cf.control = list(type = "cv+", cv.folds = 3, split.train = 0.75, score = score, n.min = 3L),
      small.n.adj = TRUE,
      seed = 684654
    ))
    
    X <- rbind(model.matrix(data_rct$models$ss, data_rct$data),
               model.matrix(data_ec$models$ss, data_ec$data))
    
    X <- X[, -1L]
    
    orig <- withr::with_seed(1234, ec_borrow_orig(
      Y = c(data_rct$Y, data_ec$Y),
      A = c(data_rct$A, data_ec$A),
      S = c(rep(1, nrow(data_rct$data)), rep(0, nrow(data_ec$data))),
      X = X,
      method = "Conformal Selective Borrow ACW",
      family = "gaussian",
      n_fisher = 10,
      n_boot = 100,
      gamma_sel = 0.6,
      cf = "cv+",
      cf_score = ifelse(score == "stdAR", "Standardized AR", ifelse(score == "localAR", "local AR", score)),
      cf_model = ifelse(score == "CQR", "rf", "glm"),
      split_train = 0.75,
      cv_fold = 3,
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
    
    expect_equal(unname(new$CfACW$tau.hat), unname(orig$res$est[1L]))
    expect_equal(unname(new$CfACW$sd.hat), unname(orig$res$se[1L]))
    expect_equal(unname(new$CfACW$ci[1L]), unname(orig$res$ci_l[1L]))
    expect_equal(unname(new$CfACW$ci[2L]), unname(orig$res$ci_u[1L]))
    expect_equal(unname(new$CfACW$p.value[2L]), unname(orig$res$p_value[1L]))
    expect_equal(unname(new$CfACW$n.sel), lengths(orig$out$id_sel)[1L])
    expect_equal(unname(new$CfACW$ess.sel), orig$out$ess_sel[1L])
    
    expect_equal(unname(new$"CfACW+FRT"$p.value[2L]), orig$res$p_value[2L])
    expect_equal(unname(new$"CfACW+FRT"$est), matrix(orig$out_frt$est, nrow = 1L))
  }
})

test_that("compare original to new for non-conformal methods", {
  
  for (method in c("NbUnadj", "NbCovAdj", "Naive", "OM", "IPW", "sIPW", "CW", "AIPW", "ACW")) {
    
    new <- withr::with_seed(1234, ec_borrow(
      data.rct = data_rct, data.ec = data_ec,
      outcome.type = "cont",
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
    
    X <- rbind(model.matrix(data_rct$models$ss, data_rct$data),
               model.matrix(data_ec$models$ss, data_ec$data))
    if (method %in% c("CW", "AIPW", "ACW")) X <- X[, -1L]
    
    orig <- withr::with_seed(1234, ec_borrow_orig(
      Y = c(data_rct$Y, data_ec$Y),
      A = c(data_rct$A, data_ec$A),
      S = c(rep(1, nrow(data_rct$data)), rep(0, nrow(data_ec$data))),
      X = X,
      method = method_orig,
      family = "gaussian",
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
    
    expect_equal(unname(new[[method]]$tau.hat), unname(orig$res$est[1L]))
    expect_equal(unname(new[[method]]$sd.hat), unname(orig$res$se[1L]))
    expect_equal(unname(new[[method]]$ci[1L]), unname(orig$res$ci_l[1L]))
    expect_equal(unname(new[[method]]$ci[2L]), unname(orig$res$ci_u[1L]))
    expect_equal(unname(new[[method]]$p.value[2L]), unname(orig$res$p_value[1L]))
    expect_equal(unname(new[[method]]$n.sel), lengths(orig$out$id_sel)[1L])
    expect_equal(unname(new[[method]]$ess.sel), orig$out$ess_sel[1L])
    
    expect_equal(unname(new[[paste0(method, "+FRT")]]$p.value[2L]), orig$res$p_value[2L])
    expect_equal(unname(new[[paste0(method, "+FRT")]]$est), matrix(orig$out_frt$est, nrow = 1L))
  }
})

test_that("compare original to new for a CfAIPW with glm parsnip", {
  library(parsnip)
  
  glm_spec <-
    linear_reg() %>%
    set_engine("glm", family = "gaussian")
  outcome.regressor <- Regressor("parsnip", glm_spec)
  
  glm_spec_bin <-
    logistic_reg() %>%
    set_engine("glm")
  ps.regressor <- Regressor("parsnip", glm_spec_bin)
  ss.regressor <- Regressor("parsnip", glm_spec_bin)
  
  for (score in c("AR", "localAR", "CQR")) {
    if (score == "CQR") cf.regressor <- Regressor("grf", list(quantiles = 0.05))
    if (score != "CQR") cf.regressor <- Regressor("parsnip", glm_spec)
    if (score == "CQR") data_rct$models$cf <- ~ -1 + X1*X2
    new <- withr::with_seed(
      1234,
      ec_borrow(
        data.rct = data_rct, data.ec = data_ec,
        outcome.type = "cont",
        method = "CfAIPW",
        outcome.regressor = outcome.regressor,
        ps.regressor = ps.regressor,
        ss.regressor = ss.regressor,
        n.fisher = 10, n.boot = 100,
        gamma.select = 0.6, max.r = Inf,
        cf.regressor = cf.regressor,
        cf.control = list(type = "cv+", cv.folds = 10, split.train = 0.75, score = score, n.min = 3L),
        small.n.adj = TRUE,
        seed = 684654
      ))

    X <- rbind(model.matrix(data_rct$models$ss, data_rct$data),
               model.matrix(data_ec$models$ss, data_ec$data))
    
    X <- X[, -1L]
    
    orig <- withr::with_seed(1234, ec_borrow_orig(
      Y = c(data_rct$Y, data_ec$Y),
      A = c(data_rct$A, data_ec$A),
      S = c(rep(1, nrow(data_rct$data)), rep(0, nrow(data_ec$data))),
      X = X,
      method = "Conformal Selective Borrow AIPW",
      family = "gaussian",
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
    
    expect_equal(unname(new$CfAIPW$tau.hat), unname(orig$res$est[1L]))
    expect_equal(unname(new$CfAIPW$sd.hat), unname(orig$res$se[1L]))
    expect_equal(unname(new$CfAIPW$ci[1L]), unname(orig$res$ci_l[1L]))
    expect_equal(unname(new$CfAIPW$ci[2L]), unname(orig$res$ci_u[1L]))
    expect_equal(unname(new$CfAIPW$p.value[2L]), unname(orig$res$p_value[1L]))
    expect_equal(unname(new$CfAIPW$n.sel), lengths(orig$out$id_sel)[1L])
    expect_equal(unname(new$CfAIPW$ess.sel), orig$out$ess_sel[1L])
    
    expect_equal(unname(new$"CfAIPW+FRT"$p.value[2L]), orig$res$p_value[2L])
    expect_equal(unname(new$"CfAIPW+FRT"$est), matrix(orig$out_frt$est, nrow = 1L))
  }
})