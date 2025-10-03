test_that("fit.Regressor.GLM() returns expected results", {
  withr::with_seed(
    234987,
    data <- data.frame(Y = stats::rnorm(n),
                       Yb = stats::rbinom(n, 1, 0.4),
                       X1 = stats::rnorm(n, 2, 1),
                       X2 = stats::rnorm(n, 5, 2))
  )
  
  new <- fit.Regressor.GLM(RegressorGLM(args = list("family" = "gaussian", x = TRUE)),
                           formula = Y ~ X1*X2, data = data)
  new$fit$call <- NULL
  
  orig <- glm(Y ~ X1*X2, data, family = "gaussian", x = TRUE)
  orig$call <- NULL
  expect_equal(new$fit, orig)
  expect_equal(orig$x, model.matrix(Y ~ X1*X2, data))
  expect_equal(new$fit$x, orig$x)
  expect_equal(unname(predict(orig)), predict.Regressor.GLM(new))
  expect_equal(unname(predict(orig, data[1:10,])), predict.Regressor.GLM(new, data[1:10, ]))
  expect_equal(unname(predict(orig, data[1:10,], type = "link")), predict.Regressor.GLM(new, data[1:10, ], type = "link"))
  
  new <- fit.Regressor.GLM(RegressorGLM(args = list("formula" = Y ~ X1, "family" = "gaussian", x = TRUE)),
                           formula = Y ~ X1*X2, data = data)
  new$fit$call <- NULL
  
  orig <- glm(Y ~ X1*X2, data, family = "gaussian", x = TRUE)
  orig$call <- NULL
  expect_equal(new$fit, orig)
  expect_equal(new$fit$x, model.matrix(Y ~ X1*X2, data))
  expect_equal(new$fit$x, orig$x)
  
  new <- fit.Regressor.GLM(RegressorGLM(args = list("family" = "binomial")),
                           formula = Yb ~ X1*X2, data = data)
  new$fit$call <- NULL
  
  orig <- glm(Yb ~ X1*X2, data, family = "binomial")
  orig$call <- NULL
  expect_equal(new$fit, orig)
  expect_equal(unname(predict(orig, type = "response")), predict.Regressor.GLM(new))
  expect_equal(unname(predict(orig, data[1:10,], type = "response")), predict.Regressor.GLM(new, data[1:10, ]))
  expect_equal(unname(predict(orig, data[1:10,], type = "link")), predict.Regressor.GLM(new, data[1:10, ], type = "link"))
})

test_that("fit.Regressor.LM() returns expected results", {
  withr::with_seed(
    234987,
    data <- data.frame(Y = stats::rnorm(n),
                       X1 = stats::rnorm(n, 2, 1),
                       X2 = stats::rnorm(n, 5, 2))
  )
  
  new <- fit.Regressor.LM(RegressorLM(args = list(x = TRUE)),
                           formula = Y ~ X1*X2, data = data)
  new$fit$call <- NULL
  
  orig <- lm(Y ~ X1*X2, data, x = TRUE)
  orig$call <- NULL
  expect_equal(new$fit, orig)
  expect_equal(orig$x, model.matrix(Y ~ X1*X2, data))
  expect_equal(new$fit$x, orig$x)
  expect_equal(unname(predict(orig)), predict.Regressor.LM(new))
  expect_equal(unname(predict(orig, data[1:10,])), predict.Regressor.LM(new, data[1:10, ]))
  expect_equal(unname(predict(orig, data[1:10,], type = "terms")), predict.Regressor.LM(new, data[1:10, ], type = "terms"))
  
})