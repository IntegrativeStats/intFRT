n <- 1000L
data_test <- dataInput(
  data = withr::with_seed(
    2342,
    data.frame(Y = rbinom(n, 1, 0.4),
               X1 = rnorm(n),
               X2 = rnorm(n, 3, 8),
               A = rbinom(n, 1, 0.2))),
  outcome.model = Y~X1*X2 + A*X1 + A*X2,
  ps.model = A ~ X1*X2,
  ss.model = ~ X1*X2,
  cf.model = ~ X1*X2)
data_test <- .processDataInput(data_test, "Y", "A")

test_that("`.fitWithCaret_1model()` returns expected errors", {
  
  expect_error(.fitWithCaret_1model(),
               "`data.train` must be a dataInput object")
  expect_error(.fitWithCaret_1model(data_test),
               "`data.test` must be a dataInput object")

  expect_error(.fitWithCaret_1model(data_test, data_test),
               "`outcome.type` must be one of cont/bin")
  expect_error(.fitWithCaret_1model(data_test, data_test, c("A", "B")),
               "`outcome.type` must be one of cont/bin")
  expect_error(.fitWithCaret_1model(data_test, data_test, 1.0),
               "`outcome.type` must be one of cont/bin")
  expect_error(.fitWithCaret_1model(data_test, data_test, list("A")),
               "`outcome.type` must be one of cont/bin")
  expect_error(.fitWithCaret_1model(data_test, data_test, "CONT"),
               "`outcome.type` must be one of cont/bin")
  
  expect_error(.fitWithCaret_1model(data_test, data_test, "bin"),
               "`trControl` must be a list")
  expect_error(.fitWithCaret_1model(data_test, data_test, "bin", data.frame("A" = 1, "B" = 2)),
               "`trControl` must be a list")
  
  expect_error(.fitWithCaret_1model(data_test, data_test, "bin", list()),
               "`outcome.name` must be a character")
  expect_error(.fitWithCaret_1model(data_test, data_test, "bin", list(), c("A", "B")),
               "`outcome.name` must be a character")
  expect_error(.fitWithCaret_1model(data_test, data_test, "bin", list(), 1.0),
               "`outcome.name` must be a character")
  expect_error(.fitWithCaret_1model(data_test, data_test, "bin", list(), list("A")),
               "`outcome.name` must be a character")
  
  expect_error(.fitWithCaret_1model(data_test, data_test, "bin", list(), "response.name"),
               "`model.name` must be a character")
  expect_error(.fitWithCaret_1model(data_test, data_test, "bin", list(), "response.name", c("A", "B")),
               "`model.name` must be a character")
  expect_error(.fitWithCaret_1model(data_test, data_test, "bin", list(), "response.name", 1.0),
               "`model.name` must be a character")
  expect_error(.fitWithCaret_1model(data_test, data_test, "bin", list(), "response.name", list("A")),
               "`model.name` must be a character")
  
  dt <- data_test
  dt$response.name <- "Y"
  dt$tx.name <- "A"
  dt$Y <- withr::with_seed(2523, rnorm(n, 8, 1))

  expect_error(.fitWithCaret_1model(dt, dt, outcome.type = "bin", 
                      trControl = c(caret::trainControl(method = "none"), 
                                    list(MoreArgs = list(method = "glm", family = "binomial"))),
                      outcome.name = "response.name",
                      model.name = "mainName"),
    "error encountered in glm training\n\ty values must be 0 <= y <= 1",
    fixed = TRUE)
})

test_that("`.fitWithCaret_1model()` returns expected results multiple covariates", {
  
  data_test$response.name <- "Y"
  data_test$tx.name <- "A"
  data_test$Y <- factor(data_test$Y)
  fit <- caret::train(Y ~ X1*X2, 
                      cbind("Y" = data_test$Y, "A" = data_test$A, as.data.frame(data_test$X)),
                      trControl = caret::trainControl(method = "none"),
                      method = "glm", family = "binomial")
  
  expected <- list("outcome.hat" = predict(fit, as.data.frame(cbind("Y" = data_test$Y, "A" = data_test$A, data_test$X)),
                                           type = "prob")[, 2L],
                   "df" = 4,
                   "fitted.values" = unname(fitted.values(fit)))
  
  expect_equal(.fitWithCaret_1model(data_test, data_test, outcome.type = "bin", 
                                    trControl = append(caret::trainControl(method = "none"), 
                                                       list(MoreArgs = list(family = "binomial", method = "glm"))),
                                    outcome.name = "response.name",
                                    model.name = "mainName"),
               expected)

})

test_that("`.fitWithCaret_1model()` returns expected results intercept only model", {
  
  data_test$response.name <- "Y"
  data_test$tx.name <- "A"
  data_test$Y <- factor(data_test$Y)
  data_test$X <- matrix(0, n, 0)
  
  data_test$cfName <- NULL
  data_test$mainName <- NULL
  data_test$contName <- NULL
  data_test$psName <- NULL
  
  fit <- caret::train(Y ~ -1 + TT1, 
                      cbind("Y" = data_test$Y, "A" = data_test$A, "TT1" = 1, as.data.frame(data_test$X)),
                      trControl = caret::trainControl(method = "none"),
                      method = "glm", family = "binomial")
  
  expected <- list(outcome.hat = predict(fit, cbind("Y" = data_test$Y, "A" = data_test$A, "TT1" = 1, as.data.frame(data_test$X)),
                                         type = "prob")[, 2L],
                   df = 1,
                   fitted.values = unname(fitted.values(fit)))
  
  expect_equal(.fitWithCaret_1model(data_test, data_test, "bin", 
                                    trControl = append(caret::trainControl(method = "none"), 
                                                       list(MoreArgs = list(family = "binomial", method = "glm"))),
                                    outcome.name = "response.name",
                                    model.name = "psName"),
               expected)
  
  
})


test_that("`.fitWithCaret_1model()` returns expected results intercept only models without covariates", {
  
  data.rct <- withr::with_seed(
    1234,
    list("X" = matrix(0, nrow = 100L, ncol = 0L),
         "Y" = rnorm(100),
         "A" = rbinom(100, 1, 0.4), 
         "mainName" = NULL,
         "psName" = NULL,
         "contName" = NULL,
         "cfName" = NULL,
         "ssName" = NULL,
         "complement" = FALSE,
         "response.name" = "Y",
         "tx.name" = "A"))
  
  fit <- caret::train(Y ~ -1 + X11, 
                      cbind("Y" = data.rct$Y, "A" = data.rct$A, "X11" = 1.0, as.data.frame(data.rct$X)),
                      trControl = caret::trainControl(method = "none"),
                      method = "glm", family = "gaussian")
  
  expected <- list("outcome.hat" = unname(predict(fit, as.data.frame(cbind("Y" = data.rct$Y, "X11" = 1.0, "A" = data.rct$A, data.rct$X)),
                           type = "raw")),
                   "df" = 1,
                   "fitted.values" = unname(fitted.values(fit)))
  
  data.rct$response.name <- "Y"
  expect_equal(.fitWithCaret_1model(data.rct, data.rct, "cont", 
                                    trControl = append(caret::trainControl(method = "none"), 
                                                       list(MoreArgs = list(family = "gaussian", method = "glm"))),
                                    outcome.name = "response.name",
                                    model.name = "mainName"),
               expected)
  
})