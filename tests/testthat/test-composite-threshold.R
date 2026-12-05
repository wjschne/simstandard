test_that("composite_threshold drops indicators with small loadings", {
  m <- "A =~ 0.8 * A1 + 0.8 * A2 + 0.1 * A3"
  fit <- sim_standardized_matrices(m, composite_threshold = 0.3)
  w <- fit$Coefficients$composite_score

  # Composite of A1 and A2 only, standardized: SD of A1 + A2 is
  # sqrt(2 + 2 * 0.8 * 0.8)
  expect_equal(w[["A3", "A_Composite"]], 0)
  expect_equal(w[["A1", "A_Composite"]], 1 / sqrt(2 + 2 * 0.64))
  expect_equal(w[["A2", "A_Composite"]], 1 / sqrt(2 + 2 * 0.64))
  expect_equal(fit$Coefficients$composite_score_validity[["A_Composite"]],
               1.6 / sqrt(2 + 2 * 0.64))
})

test_that("without composite_threshold, every indicator counts", {
  m <- "A =~ 0.8 * A1 + 0.8 * A2 + 0.1 * A3"
  w <- sim_standardized_matrices(m)$Coefficients$composite_score
  expect_true(all(w[, "A_Composite"] > 0))
})

test_that("composite_threshold uses absolute loadings", {
  m <- "A =~ 0.8 * A1 + 0.8 * A2 + -0.7 * A3"
  w <- sim_standardized_matrices(m, composite_threshold = 0.3)$
    Coefficients$composite_score
  expect_lt(w[["A3", "A_Composite"]], 0)
})

test_that("composite_threshold applies at each level of a higher-order factor", {
  m <- "
  G =~ 0.8 * F1 + 0.2 * F2
  F1 =~ 0.7 * a + 0.7 * b
  F2 =~ 0.7 * c + 0.7 * d
  "
  w <- sim_standardized_matrices(m, composite_threshold = 0.3)$
    Coefficients$composite_score
  expect_equal(unname(w[c("c", "d"), "G_Composite"]), c(0, 0))
  expect_true(all(w[c("a", "b"), "G_Composite"] > 0))
  # F2's own composite still uses its indicators
  expect_true(all(w[c("c", "d"), "F2_Composite"] > 0))
})

test_that("composite_threshold that excludes every indicator is an error", {
  m <- "A =~ 0.2 * A1 + 0.2 * A2 + 0.2 * A3"
  expect_error(
    sim_standardized_matrices(m, composite_threshold = 0.3),
    "No indicator of A has a loading of at least composite_threshold = 0.3"
  )
})

test_that("composite_threshold passes through sim_standardized()", {
  m <- "A =~ 0.8 * A1 + 0.8 * A2 + 0.1 * A3"
  d <- data.frame(A1 = 1, A2 = 1, A3 = 2)
  d_cs <- add_composite_scores(d, m, composite_threshold = 0.3)
  expect_equal(d_cs$A_Composite, 2 / sqrt(2 + 2 * 0.64))
})
