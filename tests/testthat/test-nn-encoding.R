test_that("changing only external factor levels leaves NN screening and FRT unchanged", {
  withr::with_seed(2026, {
    trial <- data.frame(A = rep(0:1, each = 40), Y = rbinom(80, 1, .5),
                        X = runif(80), Z = factor(sample(c("F", "M"), 80, TRUE)))
    external <- data.frame(A = 0L, Y = rbinom(60, 1, .5),
                           X = runif(60), Z = factor(sample(c("F", "M"), 60, TRUE)))
  })
  models <- list(outcome = Y ~ A + X, ps = A ~ 1, ss = ~ X, cf = ~ X + Z)
  inputs <- function(ec) dataInput(trial, ec, models = models)
  adaptive <- function(d) ec_borrow(adaptive = TRUE, outcome.type = "bin", d[[1]], d[[2]], seed = 123,
    n.fisher = 3L, fisher.seed = 765)
  fixed <- function(d) ec_borrow(d[[1]], d[[2]], outcome.type = "bin",
    method = "CfAIPW", cf.control = list(score = "NN", label.conditional = TRUE),
    gamma.select = .5, seed = 123)

  original <- inputs(external)
  external$Z <- factor(external$Z, levels = rev(levels(external$Z)))
  reversed <- inputs(external)
  a <- adaptive(original)
  b <- adaptive(reversed)
  expect_identical(a$p.ec, b$p.ec)
  expect_identical(a$id.grid, b$id.grid)
  expect_identical(a$gamma.select, b$gamma.select)
  expect_identical(a$permutations, b$permutations)
  expect_identical(a$frt, b$frt)
  expect_identical(fixed(original)$id.sel, fixed(reversed)$id.sel)
})

test_that("NN reuses training contrasts and rejects unknown categories", {
  trial <- data.frame(A = rep(0:1, each = 32), Y = rep(0:1, 32),
                      X = rep(0:31, each = 2), Z = rep(c("F", "M"), each = 2))
  external <- data.frame(A = 0L, Y = rep(0:1, 12),
                         X = rep(c(0, .5, 6, 7), each = 6), Z = "F")
  score <- function(z, new.z) {
    d <- dataInput(transform(trial, Z = z), transform(external, Z = new.z),
      models = list(outcome = Y ~ A, ps = A ~ 1, ss = ~ 1, cf = ~ X + Z))
    ec_borrow(adaptive = TRUE, outcome.type = "bin", d[[1]], d[[2]], seed = 123, cf.control = list(cv.folds = 4L))$p.ec
  }

  # The query has just one observed level. Compare against explicit numeric coding.
  indicator <- as.integer(trial$Z == "M")
  expect_equal(score(trial$Z, external$Z), score(indicator, 0))
  z <- factor(trial$Z, levels = c("F", "M"))
  contrasts(z) <- contr.sum(2)
  expect_equal(score(z, factor(external$Z)), score(1 - 2 * indicator, 1))
  # Each outcome label contains only one of the two declared factor levels.
  by.label <- factor(trial$Y, labels = c("F", "M"))
  expect_equal(score(by.label, factor(external$Z)), score(trial$Y, 0))
  expect_error(score(z, "unknown"), "Unknown level in NN predictor Z: unknown")
})
