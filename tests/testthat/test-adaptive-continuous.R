test_that("continuous CfAIPW uses paired variance and positive-part correction", {
  y0 <- rep(c(-1, 1), 12L)
  y1 <- rep(c(.2, 1.2), 9L)
  ye <- rep(c(-.05, 2.9, .15, 3.1), 4L)
  trial <- data.frame(A = rep(0:1, c(length(y0), length(y1))), Y = c(y0, y1))
  external <- data.frame(A = 0L, Y = ye)
  d <- dataInput(trial, external, models = list(
    outcome = Y ~ A, ps = A ~ 1, ss = ~ 1, cf = ~ 1))

  # Each training mean lies in [-1/3, 1/3]. Odd EC residuals are smaller
  # than every held-out absolute residual and even ones are larger.
  grid <- c(0, 1 / 25, .5, 1)
  p <- rep(c(1, 1 / 25), 8L)
  ids <- lapply(grid, function(g) which(p > g))
  fit <- ec_borrow(adaptive = TRUE, d[[1]], d[[2]], outcome.type = "cont",
    method = "CfAIPW", max.r = Inf, gamma.grid = grid, seed = 37,
    cf.control = list(score = "AR", cv.folds = 4L), small.n.adj = TRUE)
  tab <- fit$grid
  expect_equal(as.numeric(fit$p.ec), p)
  expect_equal(tab$gamma, grid)
  expect_equal(tab$n.sel, c(16, 8, 8, 0))
  expect_equal(unname(lapply(fit$id.grid, as.integer)), ids)

  # For intercept-only fits the control estimate is a weighted mean.
  # The outcome regression still predicts the unweighted pooled mean.
  by_hand <- function(keep) {
    ec <- ye[keep]
    r <- if (length(ec)) stats::var(y0) / stats::var(ec) else 0
    den <- length(y0) + r * length(ec)
    mu <- (sum(y0) + r * sum(ec)) / den
    pooled <- mean(c(y0, ec))
    nr <- nrow(trial)
    n <- nr + length(ec)
    trial.h <- c(-(y0 - pooled) / den, (y1 - mean(y1)) / length(y1)) +
      (mu - pooled) / nr
    ec.h <- -r * (ec - pooled) / den
    list(ate = mean(y1) - mu, h = c(trial.h, ec.h) * n / (n - 2))
  }
  nb <- by_hand(integer())
  expected <- do.call(rbind, lapply(ids, function(keep) {
    z <- by_hand(keep)
    v <- sum(z$h^2)
    # Only the trial observations contribute to the covariance with NB.
    cov.nb <- sum(z$h[seq_len(nrow(trial))] * nb$h)
    vd <- v + sum(nb$h^2) - 2 * cov.nb
    gap <- (z$ate - nb$ate)^2
    data.frame(ate = z$ate, se = sqrt(v), vdiff = vd, gap2 = gap,
               raw = v + gap - vd, corrected = v + max(0, gap - vd))
  }))
  expect_gt(expected$gap2[1], expected$vdiff[1])
  expect_lt(expected$gap2[2], expected$vdiff[2])
  for (nm in names(expected)) {
    expect_equal(tab[[nm]], expected[[nm]], tolerance = 1e-8, info = nm)
  }
  # The two interior thresholds tie for the minimum.
  best <- which.min(expected$corrected)
  expect_equal(best, 2L)
  expect_equal(fit$gamma.select, grid[best])
  expect_equal(as.integer(fit$id.sel), ids[[best]])
  expect_equal(fit$CfAIPW$n.sel, length(ids[[best]]))
  expect_equal(unname(fit$CfAIPW$tau.hat), expected$ate[best])
  expect_equal(unname(fit$CfAIPW$sd.hat), expected$se[best])
})

test_that("continuous CSB recalibrates and retunes for every randomization", {
  utils::data("intFRTToy", package = "intFRT", envir = environment())
  models <- list(outcome = Y ~ A * (X1 + X2), ps = A ~ 1,
                 ss = ~ X1 + X2, cf = ~ X1 + X2)
  grid <- c(0, .3, .6, 1)
  B <- 3L
  score.seed <- 321L
  fisher.seed <- 12L
  inputs <- function(a) {
    trial <- intFRTToy.rct
    trial$A <- a
    dataInput(trial, intFRTToy.ec, models = models)
  }
  adaptive <- function(x, draws) {
    ec_borrow(adaptive = TRUE, x[[1]], x[[2]], outcome.type = "cont", method = "CfAIPW",
                       cf.control = list(score = "AR"), gamma.grid = grid,
                       n.fisher = draws, seed = score.seed,
                       fisher.seed = fisher.seed)
  }
  x <- inputs(intFRTToy.rct$A)
  fit <- adaptive(x, B)
  assignments <- withr::with_seed(fisher.seed, {
    replicate(B, sample(x[[1]]$A), simplify = FALSE)
  })

  # Rebuild the inputs for each assignment. Compare every candidate to a
  # separate fixed fit, using the independent FB and NB fits at the endpoints.
  replay <- function(a, observed = FALSE) {
    dat <- inputs(a)
    z <- adaptive(dat, 0L)
    expect_null(z$frt)
    if (observed) {
      expect_equal(fit$grid, z$grid)
      expect_equal(fit$id.grid, z$id.grid)
      expect_equal(fit$id.sel, z$id.sel)
    }
    tab <- z$grid
    expect_equal(tab$gamma, grid)
    expect_equal(tab$n.sel, lengths(z$id.grid))
    expect_equal(tab$gap2, (tab$ate - tab$ate[length(grid)])^2)
    expect_equal(tab$corrected, pmax(0, tab$gap2 - tab$vdiff) + tab$se^2)
    for (i in seq_along(grid)) {
      g <- grid[i]
      method <- if (g == 0) "AIPW" else if (g == 1) "NbCovAdj" else "CfAIPW"
      fixed <- ec_borrow(dat[[1]], dat[[2]], outcome.type = "cont",
                         method = method, gamma.select = g, seed = score.seed,
                         cf.control = list(score = "AR"))
      expect_equal(as.integer(z$id.grid[[i]]), as.integer(fixed$id.sel))
      expect_equal(tab$ate[i], unname(fixed[[method]]$tau.hat))
      expect_equal(tab$se[i], unname(fixed[[method]]$sd.hat))
    }
    k <- which.min(tab$corrected)
    expect_equal(z$gamma.select, grid[k])
    expect_equal(z$id.sel, z$id.grid[[k]])
    expect_equal(unname(z$CfAIPW$tau.hat), tab$ate[k])
    c(NB = tab$ate[length(grid)], FB = tab$ate[1], CSB = tab$ate[k], index = k)
  }

  observed <- replay(intFRTToy.rct$A, observed = TRUE)
  expected <- t(vapply(assignments, replay, numeric(4)))
  expect_gt(length(unique(expected[, "index"])), 1L)
  expect_equal(fit$gamma.select, grid[observed[["index"]]])
  expect_equal(colnames(fit$permutations), colnames(expected))
  expect_equal(unname(fit$permutations), unname(expected))
  expect_equal(rownames(fit$frt), c("NB", "FB", "CSB"))
  expect_equal(fit$frt$ATE, unname(observed[1:3]))
  exceed <- colSums(sweep(abs(expected[, 1:3]), 2L, abs(observed[1:3]), ">="))
  expect_equal(fit$frt$exceed, unname(exceed))
  expect_equal(fit$frt$p, unname((1 + exceed) / (B + 1)))
})

test_that("continuous scores and residual variance caps respect the analysis options", {
  utils::data("intFRTToy", package = "intFRT", envir = environment())
  d <- dataInput(intFRTToy.rct, intFRTToy.ec, models = list(
    outcome = Y ~ A + X1 + X2, ps = A ~ 1, ss = ~ X2, cf = ~ X1 + X2))
  run <- function(...) ec_borrow(adaptive = TRUE, d[[1L]], d[[2L]], outcome.type = "cont",
    gamma.grid = c(0, .5, 1), seed = 1234, fisher.seed = 2026, ...)
  expect_error(run(max.r = 0), "max.r")
  expect_error(run(max.r = NA_real_), "max.r")
  expect_error(run(cf.control = list(n.min = 3L)), "binary")
  expect_error(run(cf.control = list(label.conditional = TRUE)), "binary")
  expect_error(run(cf.regressor = Regressor("NN")), "binary")
  expect_error(run(cf.control = list(type = "split")), "cv")
  expect_error(run(cf.control = list(score = "NN")))
  for (score in c("AR", "localAR", "CQR")) {
    reg <- if (score == "CQR") Regressor("rq", list(tau = .1)) else NULL
    z <- run(n.fisher = 1L, cf.control = list(score = score),
             cf.regressor = reg, max.r = .5, sig.level = .1, small.n.adj = FALSE)
    expect_true(all(is.finite(z$grid$ate)))
    expect_equal(z$grid$ci.lower, z$grid$ate - stats::qnorm(.95) * z$grid$se)
    expect_equal(dim(z$permutations), c(1L, 4L))
    expect_false(z$fallback$observed)
    expect_equal(z$fallback$count, 0L)
    expect_equal(z$frt$mcse, sqrt(z$frt$p * (1 - z$frt$p)))
    fixed <- ec_borrow(d[[1L]], d[[2L]], outcome.type = "cont", method = "CfAIPW",
      gamma.select = .5, seed = 1234, cf.control = list(score = score),
      cf.regressor = reg, max.r = .5, small.n.adj = FALSE)
    expect_equal(z$id.grid[[2L]], fixed$id.sel)
    expect_equal(z$grid$ate[2L], fixed$CfAIPW$tau.hat)
    expect_equal(z$grid$se[2L], fixed$CfAIPW$sd.hat)
  }
  d[[2L]]$Y[1L] <- Inf
  expect_error(run(), "finite numeric")
})
