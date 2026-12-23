test_that("compiled routines are called as objects, not by name", {
  # CRAN asks for forceSymbols = TRUE
  expect_s3_class(`_estimatr_AtA`, "NativeSymbolInfo")
  expect_error(.Call("_estimatr_AtA", matrix(1), PACKAGE = "estimatr"), "not available for .Call()", fixed = TRUE)
})
