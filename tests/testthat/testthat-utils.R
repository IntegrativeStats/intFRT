test_that("`.newVariableName()` returns expected results", {
  use <- withr::with_seed(1234, paste(sample(letters, 10L, TRUE), collapse = ""))
  expect_equal(withr::with_seed(1234, .newVariableName("Y", "Y")),
               use)
  
  use <- withr::with_seed(1234, paste(sample(letters, 8L, TRUE), collapse = ""))
  expect_equal(withr::with_seed(1234, .newVariableName("Y", "Y", 8L)),
               use)

  expect_equal(withr::with_seed(1234, .newVariableName("Y2", "Y", 8L)),
               "Y")
})