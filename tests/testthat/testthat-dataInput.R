test_that(".checkNoTreatmentInRHSOnly() returns expected results/errors", {
  expect_error(.checkNoTreatmentInRHSOnly(~A*X1, tx.name = "A"),
               "treatment variable 'A' should not appear in the RHS-only model:\n  ~A * X1",
               fixed = TRUE)
  expect_error(.checkNoTreatmentInRHSOnly(~poly(A)*X1, tx.name = "A"),
               "treatment variable 'A' should not appear in the RHS-only model:",
               fixed = TRUE)
  expect_null(.checkNoTreatmentInRHSOnly(~X1*X2, "B"))
})

test_that("`.extractResponseVariable()` returns expected results/errors", {
  expect_error(.extractResponseVariable(),
               "`formula` must be a formula of the form LHS ~ RHS")
  expect_error(.extractResponseVariable(formula = "y ~ 1"),
               "`formula` must be a formula of the form LHS ~ RHS")
  expect_error(.extractResponseVariable(formula =  ~ 1),
               "`formula` must be a formula of the form LHS ~ RHS")

  df <- data.frame("y" = 1L:10L, "x" = 1L:10L)
  expect_error(.extractResponseVariable(formula = y ~ x),
               "`data` must be a data.frame")
  expect_error(.extractResponseVariable(formula = y ~ x, data = data.matrix(df)),
               "`data` must be a data.frame")
  expect_error(.extractResponseVariable(formula = y ~ x, data = df$y),
               "`data` must be a data.frame")

  expect_error(.extractResponseVariable(formula = y ~ x1, data = df),
               "unable to extract response variable\n\t", fixed = TRUE)
  
  df <- data.frame("y" = 1L:10L, "x" = 1L:10L)
  expect_equal(.extractResponseVariable(formula = y ~ x, data = df) |> unname(),
               df$y)
  expect_equal(.extractResponseVariable(formula = x ~ y, data = df) |> unname(),
               df$x)
  
  library(survival)
  df <- withr::with_seed(
    23416784,
    data.frame("t" = stats::runif(100, 10, 50), 
               "d" = stats::rbinom(100, 1, 0.4),
               "x" = rnorm(100)))
  expect_equal(.extractResponseVariable(formula = Surv(t,d) ~ x, data = df) |> unname(),
               unname(Surv(df$t,df$d)))
  expect_equal(.extractResponseVariable(formula = x ~ Surv(t,d), data = df) |> unname(),
               df$x)
})

test_that("`.separateRoles()` returns expected errors", {
  expect_error(.separateRoles(),
               "`outcome.model` must be a formula")
  expect_error(.separateRoles(outcome.model = "y ~ 1"),
               "`outcome.model` must be a formula")

  expect_error(.separateRoles(outcome.model = y ~ x),
               "`ps.model` must be a formula of the form LHS ~ RHS")
  expect_error(.separateRoles(outcome.model = y ~ x, ps.model = "y ~ 1"),
               "`ps.model` must be a formula of the form LHS ~ RHS")
  expect_error(.separateRoles(outcome.model = y ~ x, ps.model =  ~ 1),
               "`ps.model` must be a formula of the form LHS ~ RHS")
})

test_that("`.separateRoles() returns expected results", {
  expect_equal(.separateRoles(outcome.model = y ~ x*A, ps.model = A ~ x),
               list(ME = ~ x, CO = ~ 1 + x, comp = FALSE))
  expect_equal(.separateRoles(outcome.model = y ~ x+A, ps.model = A ~ x),
               list(ME = ~ x, CO = ~ 1, comp = FALSE))
  expect_equal(.separateRoles(outcome.model = y ~ x+I(1-A), ps.model = A ~ x),
               list(ME = ~ x, CO = ~ 1, comp = TRUE))
  expect_equal(.separateRoles(outcome.model = y ~ x+I(1-A)*x, ps.model = A ~ x),
               list(ME = ~ x, CO = ~ 1 + x, comp = TRUE))
  expect_warning(out <- .separateRoles(outcome.model = y ~ x, ps.model = A ~ x))
  expect_equal(out, list(ME = ~ x, CO = ~ 1, comp = FALSE))
  expect_error(.separateRoles(outcome.model = y ~ x + I(1-A)*x + A*x, ps.model = A ~ x),
               "unable to separate treatement variable; model can include either A or I(1-A), not both",
               fixed = TRUE)

  expect_warning(.separateRoles(outcome.model = y ~ x + I(1-A)*x + A*x, ps.model = B ~ x),
                 "no treatment variable in `outcome.mode`; assumed HTE ~ B")
  
})

test_that(".singleData() returns expected results/error", {
  n <- 100L
  withr::with_seed(
    3287642,
    df <- data.frame("Y" = stats::rnorm(n), "Tx" = stats::rbinom(n, 1, 0.4),
                     "X1" = stats::rnorm(n), "X2" = stats::rnorm(n), 
                     "X3" = stats::rnorm(n), "X4" = stats::rnorm(n),
                     "X5" = stats::rnorm(n))
  )
  
  df$Y[10] <- NA_real_
  df$Tx[11] <- NA_integer_
  df$X1[12] <- NA_real_
  df$X2[13] <- NA_real_
  df$X3[14] <- NA_real_
  df$X4[15] <- NA_real_
  
  expected <- list(
    data = df[-c(10:15), ],
    Y = df$Y[-c(10:15)],
    A = df$Tx[-c(10:15)],
    models = list("outcome" = Y ~ X1 + Tx*X2 + Tx:X5, ps = Tx ~ X3, qf = ~ X4),
    roles = list("main" = ~ X1 + X2, "cont" = ~ 1 + X2 + X5, "complement" = FALSE),
    mega.model = ~ Y + X1 + Tx + X2 + X5 + X3 + X4 + Tx:X2 + Tx:X5,
    n = 94
  )
  attr(expected$Y, "name") <- "Y"
  attr(expected$A, "name") <- "Tx"
  class(expected) <- "dataInput"
  
  expect_equal(.singleData(df, models = list("outcome" = Y ~ X1 + Tx*X2 + Tx:X5, ps = Tx ~ X3, qf = ~ X4)),
               expected)
})


test_that(".singleData() returns expected results/error", {
  n <- 100L
  withr::with_seed(
    3287642,
    df <- data.frame("Y" = stats::rnorm(n), "Tx" = stats::rbinom(n, 1, 0.4),
                     "X1" = stats::rnorm(n), "X2" = stats::rnorm(n), 
                     "X3" = stats::rnorm(n), "X4" = stats::rnorm(n),
                     "X5" = stats::rnorm(n))
  )
  
  df$Y[10] <- NA_real_
  df$Tx[11] <- NA_integer_
  df$X1[12] <- NA_real_
  df$X2[13] <- NA_real_
  df$X3[14] <- NA_real_
  df$X4[15] <- NA_real_
  
  expected <- list(
    data = df[-c(10:15), ],
    Y = df$Y[-c(10:15)],
    A = df$Tx[-c(10:15)],
    models = list("outcome" = Y ~ X1 + I(1-Tx)*X2 + I(1-Tx):X5, ps = Tx ~ X3, qf = ~ X4),
    roles = list("main" = ~ X1 + X2, "cont" = ~ 1 + X2 + X5, "complement" = TRUE),
    mega.model = ~ Y + X1 + Tx + X2 + X5 + X3 + X4 + I(1-Tx) + I(1-Tx):X2 + I(1-Tx):X5,
    n = 94
  )
  attr(expected$Y, "name") <- "Y"
  attr(expected$A, "name") <- "Tx"
  class(expected) <- "dataInput"

  expect_equal(.singleData(df, models = list("outcome" = Y ~ X1 + I(1-Tx)*X2 + I(1-Tx):X5, ps = Tx ~ X3, qf = ~ X4)),
               expected)
})

test_that(".nextData() requires covariates interacting with the treatment complement", {
  n <- 100L
  withr::with_seed(
    3287642,
    df <- data.frame("Y" = stats::rnorm(n), "Tx" = stats::rbinom(n, 1, 0.4),
                     "X1" = stats::rnorm(n), "X2" = stats::rnorm(n), 
                     "X3" = stats::rnorm(n), "X4" = stats::rnorm(n),
                     "X5" = stats::rnorm(n))
  )
  
  df$Y[10] <- NA_real_
  df$Tx[11] <- NA_integer_
  df$X1[12] <- NA_real_
  df$X2[13] <- NA_real_
  df$X3[14] <- NA_real_
  df$X4[15] <- NA_real_
  
  di1 <- list(
    data = df[-c(10:15), ],
    Y = df$Y[-c(10:15)],
    A = df$Tx[-c(10:15)],
    models = list("outcome" = Y ~ X1 + I(1-Tx)*X2 + I(1-Tx):X5, ps = Tx ~ X3, qf = ~ X4),
    roles = list("main" = ~ X1 + X2, "cont" = ~ 1 + X2, "complement" = TRUE),
    mega.model = ~ Y + X1 + Tx + X2 + X5 + X3 + X4 + I(1-Tx) + I(1-Tx):X2 + I(1-Tx):X5,
    n = 94
  )
  attr(di1$Y, "name") <- "Y"
  attr(di1$A, "name") <- "Tx"
  class(di1) <- "dataInput"
  
 
  n <- 50L
  withr::with_seed(
    3287642,
    df <- data.frame("Y" = stats::rnorm(n), "Tx" = stats::rbinom(n, 1, 0.4),
                     "X1" = stats::rnorm(n), "X2" = stats::rnorm(n), 
                     "X3" = stats::rnorm(n), "X4" = stats::rnorm(n))
  )
  
  df$Y[20] <- NA_real_
  df$Tx[21] <- NA_integer_
  df$X1[22] <- NA_real_
  df$X2[23] <- NA_real_
  df$X3[24] <- NA_real_
  df$X4[25] <- NA_real_
  
  expected <- list(
    data = df[-c(20:25), ],
    Y = df$Y[-c(20:25)],
    A = df$Tx[-c(20:25)],
    models = list("outcome" = Y ~ X1 + I(1-Tx)*X2 + I(1-Tx):X5, ps = Tx ~ X3, qf = ~ X4),
    roles = list("main" = ~ X1 + X2, "cont" = ~ 1 + X2, "complement" = TRUE),
    mega.model = ~ Y + X1 + Tx + X2 + X5 + X3 + X4 + I(1-Tx) + I(1-Tx):X2 + I(1-Tx):X5,
    n = 44L
  )
  expected$data$X5 <- 0.0
  
  attr(expected$Y, "name") <- "Y"
  attr(expected$A, "name") <- "Tx"
  class(expected) <- "dataInput"

  expect_error(.nextData(df, di1), "missing required columns: X5")
  df$X5 <- 0.0
  expect_equal(.nextData(df, di1),
               expected)
})

test_that(".nextData() requires covariates interacting with treatment", {
  n <- 100L
  withr::with_seed(
    3287642,
    df <- data.frame("Y" = stats::rnorm(n), "Tx" = stats::rbinom(n, 1, 0.4),
                     "X1" = stats::rnorm(n), "X2" = stats::rnorm(n), 
                     "X3" = stats::rnorm(n), "X4" = stats::rnorm(n),
                     "X5" = stats::rnorm(n))
  )
  
  df$Y[10] <- NA_real_
  df$Tx[11] <- NA_integer_
  df$X1[12] <- NA_real_
  df$X2[13] <- NA_real_
  df$X3[14] <- NA_real_
  df$X4[15] <- NA_real_
  
  di1 <- list(
    data = df[-c(10:15), ],
    Y = df$Y[-c(10:15)],
    A = df$Tx[-c(10:15)],
    models = list("outcome" = Y ~ X1 + Tx*X2 + Tx:X5, ps = Tx ~ X3, qf = ~ X4),
    roles = list("main" = ~ X1 + X2, "cont" = ~ 1 + X2 + X5, "complement" = TRUE),
    mega.model = ~ Y + X1 + Tx + X2 + X5 + X3 + X4 + Tx:X2 + Tx:X5,
    n = 94
  )
  attr(di1$Y, "name") <- "Y"
  attr(di1$A, "name") <- "Tx"
  class(di1) <- "dataInput"
  
  
  n <- 50L
  withr::with_seed(
    3287642,
    df <- data.frame("Y" = stats::rnorm(n), "Tx" = stats::rbinom(n, 1, 0.4),
                     "X1" = stats::rnorm(n), "X2" = stats::rnorm(n), 
                     "X3" = stats::rnorm(n), "X4" = stats::rnorm(n))
  )
  
  df$Y[20] <- NA_real_
  df$Tx[21] <- NA_integer_
  df$X1[22] <- NA_real_
  df$X2[23] <- NA_real_
  df$X3[24] <- NA_real_
  df$X4[25] <- NA_real_
  
  expected <- list(
    data = df[-c(20:25), ],
    Y = df$Y[-c(20:25)],
    A = df$Tx[-c(20:25)],
    models = list("outcome" = Y ~ X1 + Tx*X2 + Tx:X5, ps = Tx ~ X3, qf = ~ X4),
    roles = list("main" = ~ X1 + X2, "cont" = ~ 1 + X2 + X5, "complement" = TRUE),
    mega.model = ~ Y + X1 + Tx + X2 + X5 + X3 + X4 + Tx:X2 + Tx:X5,
    n = 44L
  )
  expected$data$X5 <- 0.0
  
  attr(expected$Y, "name") <- "Y"
  attr(expected$A, "name") <- "Tx"
  class(expected) <- "dataInput"
  
  expect_error(.nextData(df, di1), "missing required columns: X5")
  df$X5 <- 0.0
  expect_equal(.nextData(df, di1),
               expected)
})

test_that(".nextData() returns expected results/error", {
  n <- 100L
  withr::with_seed(
    3287642,
    df <- data.frame("Y" = stats::rnorm(n), "Tx" = stats::rbinom(n, 1, 0.4),
                     "X1" = stats::rnorm(n), "X2" = stats::rnorm(n), 
                     "X3" = stats::rnorm(n), "X4" = stats::rnorm(n))
  )
  
  df$Y[10] <- NA_real_
  df$Tx[11] <- NA_integer_
  df$X1[12] <- NA_real_
  df$X2[13] <- NA_real_
  df$X3[14] <- NA_real_
  df$X4[15] <- NA_real_
  
  di1 <- list(
    data = df[-c(10:15), ],
    Y = df$Y[-c(10:15)],
    A = df$Tx[-c(10:15)],
    models = list("outcome" = Y ~ X1 + Tx*X2, ps = Tx ~ X3, qf = ~ X4),
    roles = list("main" = ~ X1 + X2, "cont" = ~ 1 + X2, "complement" = FALSE),
    mega.model = ~ Y + X1 + Tx + X2 + X3 + X4 + Tx:X2,
    n = 94
  )
  attr(di1$Y, "name") <- "Y"
  attr(di1$A, "name") <- "Tx"
  class(di1) <- "dataInput"
  
  
  n <- 50L
  withr::with_seed(
    3287642,
    df2 <- data.frame("Y" = stats::rnorm(n), "Tx" = stats::rbinom(n, 1, 0.4),
                     "X1" = stats::rnorm(n), "X2" = stats::rnorm(n), 
                     "X3" = stats::rnorm(n), "X4" = stats::rnorm(n))
  )
  
  df2$Y[20] <- NA_real_
  df2$Tx[21] <- NA_integer_
  df2$X1[22] <- NA_real_
  df2$X2[23] <- NA_real_
  df2$X3[24] <- NA_real_
  df2$X4[25] <- NA_real_
  
  expected2 <- list(
    data = df2[-c(20:25), ],
    Y = df2$Y[-c(20:25)],
    A = df2$Tx[-c(20:25)],
    models = list("outcome" = Y ~ X1 + Tx*X2, ps = Tx ~ X3, qf = ~ X4),
    roles = list("main" = ~ X1 + X2, "cont" = ~ 1 + X2, "complement" = FALSE),
    mega.model = ~ Y + X1 + Tx + X2 + X3 + X4 + Tx:X2,
    n = 44L
  )
  attr(expected2$Y, "name") <- "Y"
  attr(expected2$A, "name") <- "Tx"
  class(expected2) <- "dataInput"
  
  expected <- list(di1, expected2)
  
  expect_equal(dataInput(df, df2, models = list("outcome" = Y ~ X1 + Tx*X2, ps = Tx ~ X3, qf = ~ X4)),
               expected)
})

test_that(".convertToModelMatrix() returns expected results/errors", {
  
  n <- 100L
  withr::with_seed(
    3287642,
    df <- data.frame("Y" = stats::rnorm(n), "Tx" = stats::rbinom(n, 1, 0.4),
                     "X1" = stats::rnorm(n), "X2" = stats::rnorm(n), 
                     "X3" = stats::rnorm(n), "X4" = stats::rnorm(n),
                     "X5" = stats::rnorm(n))
  )
  
  df$Y[10] <- NA_real_
  df$Tx[11] <- NA_integer_
  df$X1[12] <- NA_real_
  df$X2[13] <- NA_real_
  df$X3[14] <- NA_real_
  df$X4[15] <- NA_real_
  
  di1 <- list(
    data = df[-c(10:15), ],
    Y = df$Y[-c(10:15)],
    A = df$Tx[-c(10:15)],
    models = list("outcome" = Y ~ X1 + Tx*X2 + Tx:X5, ps = Tx ~ X3, qf = ~ X4),
    roles = list("main" = ~ X1 + X2, "cont" = ~ 1 + X2 + X5, "complement" = FALSE),
    mega.model = ~ Y + X1 + Tx + X2 + X5 + X3 + X4 + Tx:X2 + Tx:X5,
    n = 94
  )
  attr(di1$Y, "name") <- "Y"
  attr(di1$A, "name") <- "Tx"
  class(di1) <- "dataInput"
  
  new <- .convertToModelMatrix(di1)
  
  expected <- di1
  di1$X <- model.matrix(~-1 + X1+Tx*X2+Tx:X5, di1$data)
  di1$models$outcome <- c(1L, 2L, 3L, 4L, 5L)
  di1$X <- cbind(di1$X, X3 = di1$data$X3, X4 = di1$data$X4, X5 = di1$data$X5)
  
  di1$models$ps <- 6L
  di1$models$qf <- 7L

  di1$roles$main = c(1L, 3L)
  di1$roles$cont = c(3L, 8L)
  di1$n <- 94L
  di1$data <- NULL
  class(di1) <- c("MM", "dataInput")
  
  expect_equal(new, di1)
})

test_that(".combine() returns expected results/errors", {
  
  n <- 100L
  withr::with_seed(
    3287642,
    df <- data.frame("Y" = stats::rnorm(n), "Tx" = stats::rbinom(n, 1, 0.4),
                     "X1" = stats::rnorm(n), "X2" = stats::rnorm(n), 
                     "X3" = stats::rnorm(n), "X4" = stats::rnorm(n),
                     "X5" = stats::rnorm(n))
  )
  
  df$Y[10] <- NA_real_
  df$Tx[11] <- NA_integer_
  df$X1[12] <- NA_real_
  df$X2[13] <- NA_real_
  df$X3[14] <- NA_real_
  df$X4[15] <- NA_real_
  
  di1 <- dataInput(df, models = list("outcome" = Y ~ X1 + Tx*X2 + Tx:X5, ps = Tx ~ X3, qf = ~ X4))
  
  n <- 50L
  withr::with_seed(
    3287642,
    df <- data.frame("Y" = stats::rnorm(n), "Tx" = stats::rbinom(n, 1, 0.4),
                     "X1" = stats::rnorm(n), "X2" = stats::rnorm(n), 
                     "X3" = stats::rnorm(n), "X4" = stats::rnorm(n))
  )
  
  df$Y[20] <- NA_real_
  df$Tx[21] <- NA_integer_
  df$X1[22] <- NA_real_
  df$X2[23] <- NA_real_
  df$X3[24] <- NA_real_
  df$X4[25] <- NA_real_
  
  di2 <- dataInput(df, models = list("outcome" = Y ~ X1 + Tx*X2, ps = Tx ~ X3, qf = ~ X4))
  
  expected <- list(
    data = rbind(di1$data, cbind(di2$data, "X5" = 0.0)),
    Y = c(di1$Y, di2$Y),
    A = c(di1$A, di2$A),
    models = list("outcome" = Y ~ X1 + Tx*X2 + Tx:X5, ps = Tx ~ X3, qf = ~ X4),
    roles = list("main" = ~ X1 + X2, "cont" = ~ 1 + X2 + X5, "complement" = FALSE),
    mega.model = ~ Y + X1 + Tx + X2 + X5 + X3 + X4 + Tx:X2 + Tx:X5,
    n = 138
  )
  attr(expected$Y, "name") <- "Y"
  attr(expected$A, "name") <- "Tx"
  class(expected) <- "dataInput"

  new <- .combine(di1, di2)

  expect_equal(.combine(di1, di2), expected)
})

test_that(".combine() returns expected results/errors", {
  
  n <- 100L
  withr::with_seed(
    3287642,
    df <- data.frame("Y" = stats::rnorm(n), "Tx" = stats::rbinom(n, 1, 0.4),
                     "X1" = stats::rnorm(n), "X2" = stats::rnorm(n), 
                     "X3" = stats::rnorm(n), "X4" = stats::rnorm(n),
                     "X5" = stats::rnorm(n))
  )
  
  df$Y[10] <- NA_real_
  df$Tx[11] <- NA_integer_
  df$X1[12] <- NA_real_
  df$X2[13] <- NA_real_
  df$X3[14] <- NA_real_
  df$X4[15] <- NA_real_
  
  di2 <- dataInput(df, models = list("outcome" = Y ~ X1 + Tx*X2 + Tx:X5, ps = Tx ~ X3, qf = ~ X4))
  
  n <- 50L
  withr::with_seed(
    3287642,
    df <- data.frame("Y" = stats::rnorm(n), "Tx" = stats::rbinom(n, 1, 0.4),
                     "X1" = stats::rnorm(n), "X2" = stats::rnorm(n), 
                     "X3" = stats::rnorm(n), "X4" = stats::rnorm(n))
  )
  
  df$Y[20] <- NA_real_
  df$Tx[21] <- NA_integer_
  df$X1[22] <- NA_real_
  df$X2[23] <- NA_real_
  df$X3[24] <- NA_real_
  df$X4[25] <- NA_real_
  
  di1 <- dataInput(df, models = list("outcome" = Y ~ X1 + Tx*X2, ps = Tx ~ X3, qf = ~ X4))
  
  expected <- list(
    data = rbind(di1$data, di2$data[, colnames(di1$data)]),
    Y = c(di1$Y, di2$Y),
    A = c(di1$A, di2$A),
    models = list("outcome" = Y ~ X1 + Tx*X2, ps = Tx ~ X3, qf = ~ X4),
    roles = list("main" = ~ X1 + X2, "cont" = ~ 1 + X2, "complement" = FALSE),
    mega.model = ~ Y + X1 + Tx + X2 + X3 + X4 + Tx:X2,
    n = 138
  )
  attr(expected$Y, "name") <- "Y"
  attr(expected$A, "name") <- "Tx"
  class(expected) <- "dataInput"
  
  new <- .combine(di1, di2)
  
  expect_equal(.combine(di1, di2), expected)
})

test_that(".combine() returns expected results/errors", {
  
  n <- 100L
  withr::with_seed(
    3287642,
    df <- data.frame("Y" = stats::rnorm(n), "Tx" = stats::rbinom(n, 1, 0.4),
                     "X1" = stats::rnorm(n), "X2" = stats::rnorm(n), 
                     "X3" = stats::rnorm(n), "X4" = stats::rnorm(n),
                     "X5" = stats::rnorm(n))
  )
  
  df$Y[10] <- NA_real_
  df$Tx[11] <- NA_integer_
  df$X1[12] <- NA_real_
  df$X2[13] <- NA_real_
  df$X3[14] <- NA_real_
  df$X4[15] <- NA_real_
  
  di1 <- dataInput(df, models = list("outcome" = Y ~ X1 + Tx*X2 + Tx:X5, ps = Tx ~ X3, qf = ~ X4))
  di1X <- .convertToModelMatrix(di1)
  
  n <- 50L
  withr::with_seed(
    3287642,
    df <- data.frame("Y" = stats::rnorm(n), "Tx" = stats::rbinom(n, 1, 0.4),
                     "X1" = stats::rnorm(n), "X2" = stats::rnorm(n), 
                     "X3" = stats::rnorm(n), "X4" = stats::rnorm(n))
  )
  
  df$Y[20] <- NA_real_
  df$Tx[21] <- NA_integer_
  df$X1[22] <- NA_real_
  df$X2[23] <- NA_real_
  df$X3[24] <- NA_real_
  df$X4[25] <- NA_real_
  
  di2 <- dataInput(df, models = list("outcome" = Y ~ X1 + Tx*X2, ps = Tx ~ X3, qf = ~ X4))
  di2X <- .convertToModelMatrix(di2)
  
  X2 <- cbind(di2X$X, X5 = 0.0, "Tx:X5" = 0.0)
  X2 <- X2[, colnames(di1X$X)]
  
  expected <- list(
    Y = c(di1X$Y, di2X$Y),
    A = c(di1X$A, di2X$A),
    models = list("outcome" = 1L:5L, ps = 6L, qf = 7L),
    roles = list("main" = c(1L, 3L), "cont" = c(3L, 8L), "complement" = FALSE),
    mega.model = ~ Y + X1 + Tx + X2 + X5 + X3 + X4 + Tx:X2 + Tx:X5,
    n = 138,
    X = rbind(di1X$X, X2)
  )
  attr(expected$Y, "name") <- "Y"
  attr(expected$A, "name") <- "Tx"
  class(expected) <- c("MM", "dataInput")
  
  new <- .combine(di1X, di2X)
  expect_equal(new, expected)
})

test_that(".combine() returns expected results/errors", {
  
  n <- 100L
  withr::with_seed(
    3287642,
    df <- data.frame("Y" = stats::rnorm(n), "Tx" = stats::rbinom(n, 1, 0.4),
                     "X1" = stats::rnorm(n), "X2" = stats::rnorm(n), 
                     "X3" = stats::rnorm(n), "X4" = stats::rnorm(n),
                     "X5" = stats::rnorm(n))
  )
  
  df$Y[10] <- NA_real_
  df$Tx[11] <- NA_integer_
  df$X1[12] <- NA_real_
  df$X2[13] <- NA_real_
  df$X3[14] <- NA_real_
  df$X4[15] <- NA_real_
  
  di2 <- dataInput(df, models = list("outcome" = Y ~ X1 + Tx*X2 + Tx:X5, ps = Tx ~ X3, qf = ~ X4))
  di2X <- .convertToModelMatrix(di2)
  
  n <- 50L
  withr::with_seed(
    3287642,
    df <- data.frame("Y" = stats::rnorm(n), "Tx" = stats::rbinom(n, 1, 0.4),
                     "X1" = stats::rnorm(n), "X2" = stats::rnorm(n), 
                     "X3" = stats::rnorm(n), "X4" = stats::rnorm(n))
  )
  
  df$Y[20] <- NA_real_
  df$Tx[21] <- NA_integer_
  df$X1[22] <- NA_real_
  df$X2[23] <- NA_real_
  df$X3[24] <- NA_real_
  df$X4[25] <- NA_real_
  
  di1 <- dataInput(df, models = list("outcome" = Y ~ X1 + Tx*X2, ps = Tx ~ X3, qf = ~ X4))
  di1X <- .convertToModelMatrix(di1)
  
  X2 <- di2X$X[, colnames(di1X$X)]
  
  expected <- list(
    Y = c(di1X$Y, di2X$Y),
    A = c(di1X$A, di2X$A),
    models = list("outcome" = c(1L, 2L, 3L, 4L), ps = 5L, qf = 6L),
    roles = list("main" = c(1L, 3L), "cont" = 3L, "complement" = FALSE),
    mega.model = ~ Y + X1 + Tx + X2 + X3 + X4 + Tx:X2,
    n = 138,
    X = rbind(di1X$X, X2)
  )
  attr(expected$Y, "name") <- "Y"
  attr(expected$A, "name") <- "Tx"
  class(expected) <- c("MM", "dataInput")
  
  expect_equal(.combine(di1X, di2X), expected)
})

test_that(".subset() returns expected results/errors", {
  
  n <- 100L
  withr::with_seed(
    3287642,
    df <- data.frame("Y" = stats::rnorm(n), "Tx" = stats::rbinom(n, 1, 0.4),
                     "X1" = stats::rnorm(n), "X2" = stats::rnorm(n), 
                     "X3" = stats::rnorm(n), "X4" = stats::rnorm(n),
                     "X5" = stats::rnorm(n))
  )
  
  df$Y[10] <- NA_real_
  df$Tx[11] <- NA_integer_
  df$X1[12] <- NA_real_
  df$X2[13] <- NA_real_
  df$X3[14] <- NA_real_
  df$X4[15] <- NA_real_
  
  di1 <- dataInput(df, models = list("outcome" = Y ~ X1 + Tx*X2 + Tx:X5, ps = Tx ~ X3, qf = ~ X4))
  di1X <- .convertToModelMatrix(di1)
  
  expected <- list(
    data = di1$data[1L:5L, ],
    Y = di1$Y[1L:5L],
    A = di1$A[1L:5L],
    models = list("outcome" = Y ~ X1 + Tx*X2 + Tx:X5, ps = Tx ~ X3, qf = ~ X4),
    roles = list("main" = ~ X1 + X2, "cont" = ~ 1 + X2 + X5, "complement" = FALSE),
    mega.model = ~ Y + X1 + Tx + X2 + X5 + X3 + X4 + Tx:X2 + Tx:X5,
    n = 5L
  )
  attr(expected$Y, "name") <- "Y"
  attr(expected$A, "name") <- "Tx"
  class(expected) <- c("dataInput")

  expect_equal(.subset(di1, 1L:5L), expected)
  expect_error(.subset(di1, c(rep(TRUE, 5L), rep(FALSE, 95L))), 
               "subset must be a logical vector or a vector of indices")
  expect_error(.subset(di1, c(90:100L)), 
               "subset must be a vector of indices")
  expect_equal(.subset(di1, c(rep(TRUE, 5), rep(FALSE, 89))), expected)
  
  expected <- list(
    Y = di1X$Y[1L:5L],
    A = di1X$A[1L:5L],
    models = list("outcome" = 1L:5L, ps = 6L, qf = 7L),
    roles = list("main" = c(1L, 3L), "cont" = c(3L, 8L), "complement" = FALSE),
    mega.model = ~ Y + X1 + Tx + X2 + X5 + X3 + X4 + Tx:X2 + Tx:X5,
    n = 5L,
    X = di1X$X[1:5, ]
  )
  attr(expected$Y, "name") <- "Y"
  attr(expected$A, "name") <- "Tx"
  class(expected) <- c("MM", "dataInput")
  
  expect_equal(.subset(di1X, 1L:5L), expected)
  expect_error(.subset(di1X, c(rep(TRUE, 5L), rep(FALSE, 95L))), 
               "subset must be a logical vector or a vector of indices")
  expect_error(.subset(di1X, c(90:100L)), 
               "subset must be a vector of indices")
  expect_equal(.subset(di1X, c(rep(TRUE, 5), rep(FALSE, 89))), expected)
  
})

test_that(".add() returns expected results/errors", {
  
  n <- 100L
  withr::with_seed(
    3287642, {
    df <- data.frame("Y" = stats::rnorm(n), "Tx" = stats::rbinom(n, 1, 0.4),
                     "X1" = stats::rnorm(n), "X2" = stats::rnorm(n), 
                     "X3" = stats::rnorm(n), "X4" = stats::rnorm(n),
                     "X5" = stats::rnorm(n))
    new_vec <- stats::rnorm(n-6)
    }
  )
  
  df$Y[10] <- NA_real_
  df$Tx[11] <- NA_integer_
  df$X1[12] <- NA_real_
  df$X2[13] <- NA_real_
  df$X3[14] <- NA_real_
  df$X4[15] <- NA_real_
  
  di1 <- dataInput(df, models = list("outcome" = Y ~ X1 + Tx*X2 + Tx:X5, ps = Tx ~ X3, qf = ~ X4))
  di1X <- .convertToModelMatrix(di1)
  
  expected <- di1
  expected$data <- cbind(expected$data, "new_vec" = new_vec)

  expect_equal(.add(di1, new_vec, "new_vec"), expected)
  expect_error(.add(di1, 1:93, "new_vec"), "inappropriate length vector")
  expect_error(.add(di1, 1:95, "new_vec"), "inappropriate length vector")
  
  expected <- di1X
  expected$X <- cbind(expected$X, "new_vec" = new_vec)
  
  expect_equal(.add(di1X, new_vec, "new_vec"), expected)
  expect_error(.add(di1X, 1:93, "new_vec"), "inappropriate length vector")
  expect_error(.add(di1X, 1:95, "new_vec"), "inappropriate length vector")
  
})

test_that(".formula() returns expected results/errors", {
  n <- 100L
  withr::with_seed(
    3287642, {
      df <- data.frame("Y" = stats::rnorm(n), "Tx" = stats::rbinom(n, 1, 0.4),
                       "X1" = stats::rnorm(n), "X2" = stats::rnorm(n), 
                       "X3" = stats::rnorm(n), "X4" = stats::rnorm(n),
                       "X5" = stats::rnorm(n))
      new_vec <- stats::rnorm(n-6)
    }
  )
  
  df$Y[10] <- NA_real_
  df$Tx[11] <- NA_integer_
  df$X1[12] <- NA_real_
  df$X2[13] <- NA_real_
  df$X3[14] <- NA_real_
  df$X4[15] <- NA_real_
  
  di1 <- dataInput(df, models = list("outcome" = Y ~ X1 + Tx*X2 + Tx:X5, ps = Tx ~ X3, qf = ~ X4))
  di1X <- .convertToModelMatrix(di1)

  expect_equal(.formula(di1, "outcome", "YY"), YY ~ X1 + Tx*X2 + Tx:X5)  
  expect_equal(.formula(di1, "ps", "AAA"), AAA ~ X3)  
  expect_equal(.formula(di1, "qf", "YY"), YY ~ X4)  
  expect_equal(.formula(di1, "main", "YY"), YY ~ X1 + X2)  
  expect_equal(.formula(di1, "cont", "YY"), YY ~ 1 + X2 + X5)  
  
  expect_equal(.formula(di1X, "outcome", "YY"), YY ~ X1 + Tx + X2 + Tx:X2 + Tx:X5)  
  expect_equal(.formula(di1X, "ps", "AAA"), AAA ~ X3)  
  expect_equal(.formula(di1X, "qf", "YY"), YY ~ X4)  
  expect_equal(.formula(di1X, "main", "YY"), YY ~ X1 + X2)  
  expect_equal(.formula(di1X, "cont", "YY"), YY ~ X2 + X5)  
  
})
