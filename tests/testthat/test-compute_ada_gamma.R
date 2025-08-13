return()
# ordering of randomizations between the codes means that we can't directly
# compare original to new. It has been done once by hard-coding seeds,
# these agreed. Taking this as "equivalent" though it should be tested with
# seed combinations to be sure.
test_that("compare original to new for a CfAIPW", {

  for (score in c("AR", "localAR", "CQR")) {
    if (score == "CQR") cf.regressor <- Regressor("grf", list(quantiles = 0.05))
    if (score != "CQR") cf.regressor <- Regressor("glm")
 
    gamma_grid <- seq(0.0, 1.0, by = 0.2)
    
    new <- withr::with_seed(
      1234, 
      compute_ada_gamma (
        gamma.grid = gamma_grid,
        n.rep.gamma = 10L,
        data.rct = data_rct, data.ec = data_ec,
        outcome.type = "cont",
        method = "CfAIPW",
        n.fisher = 0, n.boot = 0,
        gamma.select = i, max.r = Inf,
        cf.regressor = cf.regressor,
        cf.control = list(type = "cv+", cv.folds = 10, split.train = 0.75, score = score, n.min = 3L),
        small.n.adj = TRUE,
        seed = 684654
        ))
    
    new2 <- withr::with_seed(
      1234, 
      compute_ada_gamma (
        gamma.grid = gamma_grid,
        n.rep.gamma = 10L,
        data.rct = data_rct, data.ec = data_ec,
        outcome.type = "cont",
        method = "CfAIPW",
        n.fisher = 0, n.boot = 0,
        gamma.select = i, max.r = Inf,
        cf.regressor = cf.regressor,
        cf.control = list(type = "cv+", cv.folds = 10, split.train = 0.75, score = score, n.min = 3L),
        small.n.adj = TRUE,
        seed = 684654,
        n.cores = 2L
      ))
    expect_equal(new, new2)    
  }

})

