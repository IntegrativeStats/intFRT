label_ranks <- function(type, score, k = 1L, folds = 7L, fraction = .5,
                        by_label = TRUE, rows = 1:6, sparse = FALSE) {
  trial <- data.frame(A = 0L, Y = rep(0:1, c(8, 6)),
                      X = c(1:8, 9, 11, 14, 20, 27, 40))
  ec <- data.frame(A = 0L, Y = rep(1:0, 3), X = c(10, 11, 27, 7, 23, 0))
  if (sparse) {
    trial <- data.frame(A = 0L, Y = rep(0:1, each = 3), X = rep(c(0, 10), each = 3))
    ec$X <- c(10, 0, 11, 1, 12, 2)
  }
  d <- dataInput(trial, ec[rows, ], models = list(
    outcome = Y ~ A, ps = A ~ 1, ss = ~ 1, cf = ~ X))
  d[[1]]$outcome.type <- d[[2]]$outcome.type <- "bin"
  cfg <- intFRT:::.conformalControls(
    list(type = type, score = score, label.conditional = by_label,
         cv.folds = folds, split.train = fraction),
    "bin", Regressor("NN", list(k = k)))
  withr::with_seed(42, intFRT:::.conformalP(
    cfg$cf.control, data.rct = d[[1]], data.ec = d[[2]],
    cf.regressor = cfg$cf.regressor))
}

test_that("split ranks use only same-label calibration scores, including ties", {
  # Calibration X: 2, 3, 4, 7 for Y=0 and 9, 14, 27 for Y=1.
  # NN scores:    1, 2, 1, 1 for Y=0 and 2,  3,  7 for Y=1.
  # E.g., for X=27, Y=1, one score ties the EC's 7, giving (1+1)/(3+1).
  nn <- c(1, 1/5, 2/4, 1, 3/4, 1)
  nnr <- c(3/4, 1/5, 1, 3/5, 1, 1)
  expect_equal(label_ranks("split", "NN"), nn)
  expect_equal(label_ranks("split", "NNR"), nnr)
  expect_equal(label_ranks("split", "NNR", rows = 6:1), rev(nnr))
  expect_equal(label_ranks("split", "NN", rows = c(1, 3, 5)), nn[c(1, 3, 5)])
  expect_equal(label_ranks("split", "NN", by_label = FALSE), c(8, 4, 3, 8, 4, 4)/8)
})

test_that("split retains a calibration control per label and checks training size", {
  for (score in c("NN", "NNR")) {
    # At n = 3 per label, ceiling(.75 * 3) would leave no calibration data.
    expect_equal(label_ranks("split", score, k = 2L, fraction = .75, sparse = TRUE),
                 c(1, 1, rep(.5, 4)))
    expect_error(label_ranks("split", score, k = 3L, fraction = .75, sparse = TRUE),
                 "at least k")
    for (fraction in c(0, 1))
      expect_error(label_ranks("split", score, fraction = fraction), "split.train")
  }
})

test_that("CV+ NNR uses both labels for distances and one label for ranks", {
  # Seven folds, six controls with label 1. Its empty fold adds no count.
  # For EC 1, four of six held-out ratios are at least the EC's ratio,
  # while all six same-label distances are at least its NN distance.
  nnr <- c(5/7, 1/9, 1, 1, 1, 7/9)
  expect_equal(label_ranks("cv+", "NNR"), nnr)
  expect_equal(label_ranks("cv+", "NNR", rows = c(1, 3, 5)), nnr[c(1, 3, 5)])
  expect_equal(label_ranks("cv+", "NN"), c(1, 1/9, 1, 1, 5/7, 7/9))
  expect_equal(label_ranks("cv+", "NNR", folds = 2L, k = 2L),
               c(2/7, 1/9, 6/7, 8/9, 4/7, 6/9))
  expect_error(label_ranks("cv+", "NNR", folds = 2L, k = 4L), "at least k")
})
