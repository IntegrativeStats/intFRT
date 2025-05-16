test_that("`ec_borrow` input checks work as expected", {
  
  expect_error(
    ec_borrow(data.rct = NULL, data.ec = data_ec, me.method = "method1"),
    "A dataInput object must be a named list containing elements X, Y, A, mainName, contName, psName, ssName, cfName, complement"
  )
  expect_error(
    ec_borrow(data.rct = list(a = 1), data.ec = data_ec, me.method = "method1"),
    "A dataInput object must be a named list containing elements X, Y, A, mainName, contName, psName, ssName, cfName, complement"
  )
  
  # Test: data.ec must be provided and valid
  expect_error(
    ec_borrow(data.rct = data_rct, data.ec = NULL, me.method = "method1"),
    "A dataInput object must be a named list containing elements X, Y, A, mainName, contName, psName, ssName, cfName, complement"
  )
  expect_error(
    ec_borrow(data.rct = data_rct, data.ec = list(c = 3), me.method = "method1"),
    "A dataInput object must be a named list containing elements X, Y, A, mainName, contName, psName, ssName, cfName, complement"
  )
  
  # Test: me.method must be a character
  expect_error(
    ec_borrow(data.rct = data_rct, data.ec = data_ec, me.method = NULL),
    "`me.method` must be a character"
  )
  expect_error(
    ec_borrow(data.rct = data_rct, data.ec = data_ec, me.method = 123),
    "`me.method` must be a character"
  )
  
  # Test: ps.method must be a character
  expect_error(
    ec_borrow(data.rct = data_rct, data.ec = data_ec, ps.method = NULL),
    "`ps.method` must be a character"
  )
  expect_error(
    ec_borrow(data.rct = data_rct, data.ec = data_ec, ps.method = 123),
    "`ps.method` must be a character"
  )
  
  # Test: n.fisher must be an integer
  expect_error(
    ec_borrow(data.rct = data_rct, data.ec = data_ec, n.fisher = "not_an_integer"),
    "`n.fisher` must be an integer"
  )
  expect_error(
    ec_borrow(data.rct = data_rct, data.ec = data_ec, n.fisher = 2.5),
    "`n.fisher` must be an integer"
  )
  
  # Test: n.boot must be an integer
  expect_error(
    ec_borrow(data.rct = data_rct, data.ec = data_ec, n.boot = "not_an_integer"),
    "`n.boot` must be an integer"
  )
  expect_error(
    ec_borrow(data.rct = data_rct, data.ec = data_ec, n.boot = 2.5),
    "`n.boot` must be an integer"
  )
  
  # Test: gamma.select must be a positive scalar numeric
  expect_error(
    ec_borrow(data.rct = data_rct, data.ec = data_ec, gamma.select = -1),
    "`gamma.select` must be a non-negative scalar numeric"
  )
  expect_error(
    ec_borrow(data.rct = data_rct, data.ec = data_ec, gamma.select = "not_numeric"),
    "`gamma.select` must be a non-negative scalar numeric"
  )
  
  # Test: max.r must be a positive scalar numeric
  expect_error(
    ec_borrow(data.rct = data_rct, data.ec = data_ec, max.r = -1),
    "`max.r` must be a positive scalar numeric"
  )
  expect_error(
    ec_borrow(data.rct = data_rct, data.ec = data_ec, max.r = "not_numeric"),
    "`max.r` must be a positive scalar numeric"
  )
  
  # Test: cf.control must be a list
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
    ec_borrow(
      data.rct = data_rct, data.ec = data_ec,
      me.method = "method1", ps.method = "method2",
      n.fisher = 10, n.boot = 100,
      gamma.select = 1.5, max.r = 2.5,
      cf.control = list(param = "value")
    ),
    NA
  )
})

test_that("compare original to new for a few cases", {
  new <- withr::with_seed(1234, ec_borrow(
    data.rct = data_rct, data.ec = data_ec,
    outcome.type = "cont",
    method = "CfAIPW",
    me.method = "glm", ps.method = "glm",
    n.fisher = 10, n.boot = 100,
    gamma.select = 0.6, max.r = Inf,
    cf.control = list(type = "full", cv.folds = 10, split.train = 0.75, score = "AR", method = "glm", k = 2, tau = 0.05),
    small.n.adj = TRUE
  ))

  orig <- withr::with_seed(1234, ec_borrow_orig(
    Y = c(data_rct$Y, data_ec$Y), 
    A = c(data_rct$A, data_ec$A), 
    S = c(rep(1, nrow(data_rct$X)), rep(0, nrow(data_ec$X))), 
    X = rbind(data_rct$X, data_ec$X),
    method = "Conformal Selective Borrow AIPW",
    family = "gaussian",
    n_fisher = 10,
    n_boot = 100,
    gamma_sel = 0.6,
    cf = "full",
    cf_score = "AR",
    cf_model = "glm",
    split_train = 0.75,
    cv_fold = 10,
    outcome_model = "glm",
    max_r = Inf,
    sig_level = 0.05,
    small_n_adj = TRUE,
    parallel = FALSE,
    n_cores = parallel::detectCores(logical = FALSE),
    output_frt = TRUE
  ))
  
  expect_equal(new$CfAIPW$tau.hat, orig$res$est[1L])
  expect_equal(new$CfAIPW$sd.hat, orig$res$se[1L])
  expect_equal(new$CfAIPW$p.value, orig$res$p_value[1L])
  expect_equal(unname(new$"CfAIPW+FRT"$p.value[2L]), orig$res$p_value[2L])
  
})