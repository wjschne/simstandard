m_sim <- "
A =~ 0.7 * A1 + 0.8 * A2 + 0.9 * A3
B =~ 0.6 * B1 + 0.7 * B2 + 0.8 * B3
B ~ 0.5 * A
"

test_that("sim_standardized() returns the requested columns", {
  set.seed(1)
  d <- sim_standardized("A ~ 0.5 * B", n = 10)
  expect_s3_class(d, "tbl_df")
  expect_equal(dim(d), c(10, 3))
  expect_equal(colnames(d), c("A", "B", "e_A"))

  d <- sim_standardized("A =~ 0.5 * A1 + 0.8 * A2 + 0.8 * A3", n = 10,
                        factor_scores = TRUE, composites = TRUE,
                        matrices = TRUE)
  expect_equal(colnames(d),
               c("A1", "A2", "A3", "A", "e_A1", "e_A2", "e_A3",
                 "A_FS", "A_Composite"))
  expect_s3_class(attr(d, "matrices"), "simstandard")
})

test_that("simulated data match the model-implied correlations", {
  set.seed(123)
  n <- 20000
  d <- sim_standardized(m_sim, n = n, factor_scores = TRUE,
                        composites = TRUE)
  R <- get_model_implied_correlations(m_sim, latent = TRUE, errors = TRUE,
                                      factor_scores = TRUE,
                                      composites = TRUE)
  v <- colnames(d)
  expect_setequal(v, colnames(R))
  # Sampling SE of a correlation is at most 1 / sqrt(n), about .007
  expect_lt(max(abs(stats::cor(d)[v, v] - R[v, v])), 0.03)
  expect_lt(max(abs(colMeans(d))), 0.03)

  # Observed, latent, and composite variables have SD 1; factor scores have
  # SD equal to their validity; errors and disturbances have SD equal to the
  # square root of their residual variance
  fit <- sim_standardized_matrices(m_sim)
  sds <- apply(d, 2, stats::sd)
  unit <- c(fit$v_names$v_observed, fit$v_names$v_latent,
            fit$v_names$v_composite_score)
  expect_lt(max(abs(sds[unit] - 1)), 0.03)
  expect_lt(max(abs(sds[c("A_FS", "B_FS")] -
                      fit$Coefficients$factor_score_validity[c("A_FS", "B_FS")])),
            0.03)
  residual_sd <- sqrt(diag(fit$RAM_matrices$S))
  expect_equal(sds[["e_A1"]], residual_sd[["A1"]], tolerance = 0.03)
  expect_equal(sds[["d_B"]], residual_sd[["B"]], tolerance = 0.03)
})

test_that("simulated factor scores equal the coefficients applied to the data", {
  set.seed(2)
  d <- sim_standardized(m_sim, n = 50, latent = FALSE, errors = FALSE,
                        factor_scores = TRUE)
  w <- get_factor_score_coefficients(m_sim)
  observed <- as.matrix(d[, rownames(w)])
  expect_equal(unname(as.matrix(d[, c("A_FS", "B_FS")])),
               unname(observed %*% w))
})
