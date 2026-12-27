# With X = 0 in the trial, every held-out distance is zero. External
# observations at X = 0 have p = 1; at X = 1 only the plus-one term remains.
adaptive_inputs <- function(n.close = 6L, sparse = FALSE) {
  trial <- data.frame(A = rep(0:1, each = 38L), Y = rep(0:1, 38L), X = 0)
  trial$Y[c(39L, 41L)] <- 1L
  if (sparse) trial$Y <- rep(c(1L, 0L, 1L, 0L), c(2L, 36L, 4L, 34L))
  external <- data.frame(
    A = 0L, Y = c(rep(0:1, length.out = n.close), rep(1:0, c(16L, 4L))),
    X = rep(0:1, c(n.close, 20L))
  )
  models <- list(outcome = Y ~ A, ps = A ~ 1, ss = ~ 1, cf = ~ X)
  dataInput(trial, external, models = models)
}

# For intercept-only fits the RD is the difference of two sample means.
# Compute the paired variance directly from their centered observations.
pooled_grid <- function(trial, external, a, grid) {
  n.label <- tabulate(trial$Y[a == 0] + 1L, nbins = 2L)
  p <- ifelse(external$data$X == 0, 1, 1 / (n.label[external$Y + 1L] + 1))
  y <- c(trial$Y, external$Y)
  treated <- which(a == 1)
  estimates <- lapply(grid, function(g) {
    keep <- which(p > g)
    if (length(keep) < 5L) keep <- integer()
    controls <- c(which(a == 0), length(a) + keep)
    n <- length(a) + length(keep)
    m1 <- mean(y[treated])
    m0 <- mean(y[controls])
    h <- numeric(length(y))
    h[treated] <- (y[treated] - m1) / length(treated)
    h[controls] <- -(y[controls] - m0) / length(controls)
    list(rd = m1 - m0, h = h * n / (n - 2L))
  })
  nb <- estimates[[length(grid)]]
  do.call(rbind, lapply(estimates, function(z) {
    v <- sum(z$h^2)
    vd <- sum((z$h - nb$h)^2)
    d2 <- (z$rd - nb$rd)^2
    data.frame(rd = z$rd, se = sqrt(v), vdiff = vd, gap2 = d2,
               corrected = v + max(0, d2 - vd), raw = v + d2 - vd)
  }))
}

test_that("strict screening, paired variance and the smallest minimizer agree", {
  x <- adaptive_inputs()
  fit <- ec_borrow(adaptive = TRUE, outcome.type = "bin", x[[1]], x[[2]], gamma.grid = c(1, .5, .05, .5, 0))
  expect_s3_class(fit, "ecBorrow")
  expect_null(fit$frt)
  expect_false(fit$fallback$observed)
  grid <- c(0, .05, .5, 1)
  expect_equal(fit$grid$gamma, grid)
  expect_equal(as.numeric(fit$p.ec), rep(c(1, .05), c(6, 20)))
  expect_equal(fit$grid$n.sel, c(26, 6, 6, 0))
  expect_equal(unname(lapply(fit$id.grid, as.integer)),
               list(1:26, 1:6, 1:6, integer()))
  expect_equal(fit$gamma.select, .05)
  expect_equal(as.integer(fit$id.sel), 1:6)
  expected <- pooled_grid(x[[1]], x[[2]], x[[1]]$A, grid)
  for (nm in names(expected)) {
    expect_equal(fit$grid[[nm]], expected[[nm]], tolerance = 1e-8, info = nm)
  }
  half.width <- stats::qnorm(.975) * expected$se
  expect_equal(fit$grid$ci.lower, expected$rd - half.width)
  expect_equal(fit$grid$ci.upper, expected$rd + half.width)
  expect_equal(unname(fit$CfAIPW$tau.hat["RD"]), expected$rd[2])
  expect_equal(unname(fit$CfAIPW$sd.hat["RD"]), expected$se[2])
})

test_that("prespecified and tuned thresholds exclude threshold ties and agree on the same subsets", {
  x <- adaptive_inputs()
  fit <- ec_borrow(adaptive = TRUE, outcome.type = "bin", x[[1]], x[[2]], gamma.grid = c(0, .05, 1))
  fixed <- function(g) {
    ec_borrow(x[[1]], x[[2]], outcome.type = "bin", method = "CfAIPW",
              cf.regressor = Regressor("NN", list(k = 1L)),
              cf.control = list(score = "NN", label.conditional = TRUE),
              gamma.select = g, seed = 1234)
  }
  expect_equal(fixed(.05)$CfAIPW$n.sel, 6)
  expect_equal(fixed(1)$CfAIPW$n.sel, 0)
  expect_equal(fit$grid$n.sel, c(26, 6, 0))
  expect_equal(fit$CfAIPW$ci, fixed(.05)$CfAIPW$ci)
  nb <- ec_borrow(x[[1]], x[[2]], outcome.type = "bin", method = "NbCovAdj")
  fb <- ec_borrow(x[[1]], x[[2]], outcome.type = "bin", method = "AIPW")
  expect_equal(fit$grid$rd[c(1, 3)],
               unname(c(fb$AIPW$tau.hat["RD"], nb$NbCovAdj$tau.hat["RD"])))
})

test_that("nonconstant covariates reproduce a seeded fixed-threshold fit", {
  x <- withr::with_seed(103, {
    trial <- data.frame(A = rep(0:1, each = 38L), Y = rep(0:1, 38L),
                        X = stats::rnorm(76), W = stats::rbinom(76, 1, .4))
    external <- data.frame(A = 0L, Y = c(rep(0:1, 3L), rep(1:0, c(16L, 4L))),
                           X = stats::rnorm(26), W = stats::rbinom(26, 1, .6))
    dataInput(trial, external, models = list(
      outcome = Y ~ (X + W) * A, ps = A ~ 1, ss = ~ X + W, cf = ~ X + W))
  })
  fit <- ec_borrow(adaptive = TRUE, outcome.type = "bin", x[[1]], x[[2]], n.fisher = 1L, seed = 1234)
  expect_equal(fit$grid$gamma, (0:10) / 10)
  expect_equal(dim(fit$permutations), c(1L, 4L))
  fixed <- ec_borrow(x[[1]], x[[2]], outcome.type = "bin", method = "CfAIPW",
                     cf.regressor = Regressor("NN", list(k = 1L)),
                     cf.control = list(score = "NN", label.conditional = TRUE),
                     gamma.select = .5, seed = 1234)
  i <- match(.5, fit$grid$gamma)
  expect_equal(fit$id.grid[[i]], fixed$id.sel)
  expect_equal(fit$grid$rd[i], unname(fixed$CfAIPW$tau.hat["RD"]))
  expect_equal(fit$grid$se[i], unname(fixed$CfAIPW$sd.hat["RD"]))
})

test_that("four qualifying controls fall back to NB and five are retained", {
  counts <- function(n) {
    x <- adaptive_inputs(n)
    ec_borrow(adaptive = TRUE, outcome.type = "bin", x[[1]], x[[2]], gamma.grid = c(0, .5, 1))$grid
  }
  four <- counts(4)
  expect_equal(four$n.sel, c(24, 0, 0))
  expect_equal(four$vdiff[2], 0)
  expect_equal(four$rd[2], four$rd[3])
  expect_equal(counts(5)$n.sel, c(25, 5, 0))
})

test_that("sparse labels trigger NB for the CSB statistic and preserve FB", {
  x <- adaptive_inputs(sparse = TRUE)
  grid <- c(0, .5, 1)
  B <- 3L
  fit <- ec_borrow(adaptive = TRUE, outcome.type = "bin", x[[1]], x[[2]], gamma.grid = grid, n.fisher = B,
                            fisher.seed = 2026)
  observed <- pooled_grid(x[[1]], x[[2]], x[[1]]$A, grid)
  expect_true(fit$fallback$observed)
  expect_equal(fit$grid$n.sel, c(0, 0, 0))
  expect_equal(fit$grid$rd, rep(observed$rd[3], 3L))
  expect_equal(fit$frt["FB", "RD"], observed$rd[1])
  expect_equal(fit$frt["CSB", "RD"], observed$rd[3])

  assignments <- withr::with_seed(2026, replicate(B, sample(x[[1]]$A), simplify = FALSE))
  sparse <- vapply(assignments, function(a) sum(x[[1]]$Y[a == 0]) < 3, logical(1))
  expect_true(any(sparse) && !all(sparse))
  expect_equal(fit$fallback$permutations, sparse)
  expect_equal(fit$fallback$count, sum(sparse))
  expect_equal(unname(fit$permutations[sparse, "CSB"]),
               unname(fit$permutations[sparse, "NB"]))
  fb <- vapply(assignments, function(a) {
    pooled_grid(x[[1]], x[[2]], a, grid)$rd[1]
  }, numeric(1))
  expect_equal(fit$permutations[, "FB"], fb)
})

test_that("each reassignment recalibrates, screens and minimizes the criterion", {
  x <- adaptive_inputs()
  grid <- c(0, .05, .5, 1)
  B <- 3L
  assignments <- withr::with_seed(110, replicate(B, sample(x[[1]]$A), simplify = FALSE))
  statistic <- function(a) {
    tab <- pooled_grid(x[[1]], x[[2]], a, grid)
    j <- which.min(tab$corrected)
    c(NB = tab$rd[nrow(tab)], FB = tab$rd[1], CSB = tab$rd[j], index = j)
  }
  observed <- statistic(x[[1]]$A)[1:3]
  expected <- t(vapply(assignments, statistic, numeric(4)))
  expect_gt(length(unique(expected[, "index"])), 1L)
  fit <- ec_borrow(adaptive = TRUE, outcome.type = "bin", x[[1]], x[[2]], gamma.grid = grid,
                            n.fisher = B, fisher.seed = 110)
  expect_equal(colnames(fit$permutations), colnames(expected))
  expect_equal(unname(fit$permutations), unname(expected))
  exceed <- colSums(sweep(abs(expected[, 1:3]), 2L, abs(observed), ">="))
  p <- (exceed + 1) / (B + 1)
  expect_equal(rownames(fit$frt), names(observed))
  expect_equal(fit$frt$RD, unname(observed))
  expect_equal(fit$frt$exceed, unname(exceed))
  expect_equal(fit$frt$p, unname(p))
  expect_equal(fit$frt$mcse, unname(sqrt(p * (1 - p) / B)))
})

test_that("CSB threshold selection validates inputs and requires both endpoints", {
  x <- adaptive_inputs()
  run <- function(outcome.type = "bin", ...) ec_borrow(x[[1]], x[[2]],
    outcome.type = outcome.type, adaptive = TRUE, ...)
  for (grid in list(c(0, .5), c(.5, 1), c(0, NA, 1), c(0, 1, 1.1))) {
    expect_error(run(gamma.grid = grid))
  }
  expect_error(run(outcome.type = "other"))
  expect_error(run(method = "AIPW"))
  expect_error(run(n.fisher = -1L))
  expect_error(run(n.fisher = 1.5))
  expect_error(run(cf.control = list(cv.folds = 2.5)), "cv.folds")
  expect_error(run(cf.control = list(n.min = 1)), "n.min")
  expect_error(run(cf.control = list(label.conditional = FALSE)), "label-conditional")
  expect_error(run(cf.regressor = Regressor("NN", list(k = 0))), "k must")
  expect_error(run(cf.regressor = Regressor("NN", list(k = 19))), "training fold")
  expect_error(ec_borrow(adaptive = TRUE, outcome.type = "bin", NULL, x[[2]]))
})
