test_that("lav2ram() recovers the standardized parameters", {
  m <- "
  A =~ 0.7 * A1 + 0.8 * A2 + 0.9 * A3 + 0.3 * B1
  B =~ 0.7 * B1 + 0.8 * B2 + 0.9 * B3
  B ~ 0.6 * A
  "
  set.seed(3)
  d <- sim_standardized(m, n = 20000, latent = FALSE, errors = FALSE)
  fit <- lavaan::sem(model = fixed2free(m), data = d)
  ram <- lav2ram(fit)

  expect_named(ram, c("A", "S", "F"))
  # Loadings are A[indicator, factor]; regressions are A[outcome, predictor]
  expect_equal(ram$A[["A2", "A"]], 0.8, tolerance = 0.03)
  expect_equal(ram$A[["B1", "A"]], 0.3, tolerance = 0.1)
  expect_equal(ram$A[["B", "A"]], 0.6, tolerance = 0.03)
  # S is symmetric and holds standardized (residual) variances
  expect_true(isSymmetric(ram$S))
  expect_equal(ram$S[["A2", "A2"]], 1 - 0.8^2, tolerance = 0.03)
  # F selects the observed variables
  expect_equal(rownames(ram$F),
               c("A1", "A2", "A3", "B1", "B2", "B3"))
  expect_equal(unname(rowSums(ram$F)), rep(1, 6))
})
