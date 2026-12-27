test_that("ec_borrow has one adaptive interface and guards conflicting arguments", {
  utils::data("intFRTToy", package = "intFRT", envir = environment())
  d <- dataInput(intFRTToy.rct, intFRTToy.ec, models = list(
    outcome = Y ~ A + X1 + X2, ps = A ~ 1, ss = ~ X2, cf = ~ X1 + X2))
  run <- function(...) ec_borrow(d[[1]], d[[2]], seed = 1234, ...)
  expect_true("adaptive" %in% names(formals(ec_borrow)))
  expect_false("ec_borrow_adaptive" %in% getNamespaceExports("intFRT"))
  expect_error(run(adaptive = TRUE, method = "IPW"), "CfAIPW or CfACW")
  expect_error(run(adaptive = TRUE, gamma.select = .2), "gamma.grid")
  expect_error(run(gamma.grid = c(0, 1)), "adaptive")
  expect_error(run(fisher.seed = 123), "adaptive")
  expect_error(run(adaptive = TRUE, n.fisher = .999999999), "n.fisher")
  expect_error(run(adaptive = NA), "adaptive")
  expect_error(run(adaptive = TRUE, n.boot = 1), "analytic variance")
  expect_identical(attr(run(adaptive = TRUE), "method"), "CfAIPW")
  x <- run(method = "CfACW")
  expect_equal(x$gamma.select, .6)
  expect_null(x$grid)
  expect_identical(x$CfACW, run(method = "CfACW", adaptive = FALSE)$CfACW)
  e <- dataInput(intFRTToy.ec, models = list(outcome = Y ~ A + X2, ps = A ~ 1,
                                             ss = ~ X2, cf = ~ X2))
  e$data$X1 <- NULL
  expect_error(ec_borrow(d[[1]], e, adaptive = TRUE), "missing required columns: X1")
})

test_that("CfACW with threshold tuning matches ACW, NB and each fixed fit under reassignment", {
  utils::data("intFRTToy", package = "intFRT", envir = environment())
  grid <- c(0, .4, .6, .8, 1)
  B <- 3L
  assignments <- withr::with_seed(2026, replicate(B, sample(intFRTToy.rct$A), simplify = FALSE))
  for (type in c("cont", "bin")) {
    trial <- intFRTToy.rct
    ec <- intFRTToy.ec
    cc <- list(score = "AR")
    if (type == "bin") {
      trial$Y <- as.integer(trial$Y > 1)
      ec$Y <- as.integer(ec$Y > 1)
      cc <- list(score = "NN", label.conditional = TRUE)
    }
    for (i in 0:B) {
      if (i > 0L) trial$A <- assignments[[i]]
      d <- dataInput(trial, ec, models = list(
        outcome = Y ~ A + X1 + X2, ps = A ~ 1, ss = ~ X2, cf = ~ X1 + X2))
      run <- function(method, ...) ec_borrow(d[[1]], d[[2]], outcome.type = type,
        method = method, seed = 1234, ...)
      fit <- run("CfACW", adaptive = TRUE, gamma.grid = grid, fisher.seed = 2026,
                 cf.control = cc, n.fisher = if (i == 0L) B else 0L)
      expect_identical(attr(fit, "method"), "CfACW")
      expect_null(fit$CfAIPW)
      k <- which.min(fit$grid$corrected)
      expect_equal(fit$gamma.select, grid[k])
      expect_equal(fit$CfACW$tau.hat[[1]], fit$grid[[2L]][k])
      nb <- run("NbCovAdj")$NbCovAdj$tau.hat[[1]]
      fb <- run("ACW")$ACW$tau.hat[[1]]
      expect_equal(fit$grid[[2L]][c(1L, length(grid))], c(fb, nb))
      for (j in seq_along(grid)) {
        fixed <- run("CfACW", gamma.select = grid[j], cf.control = cc)
        expect_equal(as.integer(fit$id.grid[[j]]), as.integer(fixed$id.sel))
        expect_equal(fit$grid[[2L]][j], fixed$CfACW$tau.hat[[1]])
        expect_equal(fit$grid$se[j], fixed$CfACW$sd.hat[[1]])
      }
      expected <- c(nb, fb, fit$grid[[2L]][k])
      if (i == 0L) {
        draws <- fit$permutations
        expect_equal(fit$frt[[1]], expected)
        expect_false(isTRUE(all.equal(fb, run("AIPW")$AIPW$tau.hat[[1]])))
      } else {
        expect_equal(unname(draws[i, ]), c(expected, k))
      }
    }
    if (type == "cont") {
      z <- run("CfACW", adaptive = TRUE, n.fisher = 1L, cf.control = list(score = "CQR"),
               cf.regressor = Regressor("rq", list(tau = .1)))
      expect_true(all(is.finite(z$grid$corrected)))
    }
  }
})

test_that("intercept-only calibration gives equal weights for CW, ACW and CfACW", {
  utils::data("intFRTToy", package = "intFRT", envir = environment())
  for (type in c("cont", "bin")) {
    trial <- intFRTToy.rct
    ec <- intFRTToy.ec[1:37, ]
    if (type == "bin") {
      trial$Y <- as.integer(trial$Y > 1)
      ec$Y <- as.integer(ec$Y > 1)
    }
    d <- dataInput(trial, ec, models = list(
      outcome = Y ~ A + X1 + X2, ps = A ~ 1, ss = ~ 1, cf = ~ X1 + X2))
    run <- function(method, ...) ec_borrow(d[[1]], d[[2]], outcome.type = type,
                                            method = method, seed = 1234, ...)
    q <- intFRT:::.qhat.BorrowACW(d[[1]], d[[2]])
    expect_equal(q, rep(nrow(trial) / nrow(ec), nrow(trial) + nrow(ec)))
    expect_equal(sum(tail(q, nrow(ec))), nrow(trial))
    expect_equal(run("CW")$CW$tau.hat, run("sIPW")$sIPW$tau.hat)
    expect_equal(run("ACW")$ACW$tau.hat, run("AIPW")$AIPW$tau.hat)
    expect_equal(run("CfACW")$CfACW$tau.hat, run("CfAIPW")$CfAIPW$tau.hat)
    adaptive <- function(method) run(method, adaptive = TRUE, n.fisher = 2L,
                                      fisher.seed = 2026)
    acw <- adaptive("CfACW")
    aipw <- adaptive("CfAIPW")
    expect_equal(acw$grid, aipw$grid)
    expect_equal(acw$permutations, aipw$permutations)
    expect_equal(acw$frt, aipw$frt)
  }
})

test_that("unrequested bootstrap inference is missing without losing estimates", {
  utils::data("intFRTToy", package = "intFRT", envir = environment())
  for (type in c("bin", "cont")) {
    trial <- intFRTToy.rct
    ec <- intFRTToy.ec
    if (type == "bin") {
      trial$Y <- rep(0:1, length.out = nrow(trial))
      ec$Y <- rep(1:0, length.out = nrow(ec))
    }
    d <- dataInput(trial, ec, models = list(outcome = Y ~ A + X1 + X2,
                   ps = A ~ 1, ss = ~ 1, cf = ~ X1 + X2))
    for (method in c("CW", "IPW", "sIPW", "OM")) {
      run <- function(B) suppressMessages(ec_borrow(d[[1]], d[[2]], method = method,
        outcome.type = type, seed = 1234, n.boot = B))[[method]]
      z <- run(0L)
      expect_true(all(is.finite(z$tau.hat)))
      expect_length(z$sd.hat, length(z$tau.hat))
      expect_true(all(is.na(c(z$sd.hat, z$ci, z$p.value))))
      boot <- run(4L)
      expect_equal(boot$tau.hat, z$tau.hat)
      expect_true(all(is.finite(boot$sd.hat)))
    }
  }
})
