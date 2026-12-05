# A model with an observed outcome (y) that is not an indicator: e_y has
# no factor score, so errors = TRUE must leave it out.
m_outcome <- "
A =~ 0.8 * A1 + 0.7 * A2 + 0.6 * A3
y ~ 0.5 * A
"

test_that("errors = TRUE works with an observed outcome", {
  v_expected <- c("A_FS", "e_A1_FS", "e_A2_FS", "e_A3_FS")

  w <- get_factor_score_coefficients(m_outcome, errors = TRUE)
  expect_equal(colnames(w), v_expected)
  expect_false(anyNA(w))

  validity <- get_factor_score_validity(m_outcome, errors = TRUE)
  expect_equal(names(validity), v_expected)
  expect_false(anyNA(validity))

  se <- get_factor_score_validity_se(m_outcome, errors = TRUE)
  expect_equal(names(se), v_expected)
  expect_equal(unname(se), sqrt(1 - unname(validity)^2))
})

test_that("get_model_names() lists only factor scores that exist", {
  fit <- sim_standardized_matrices(m_outcome)
  v_names <- get_model_names(fit)
  expect_equal(v_names$v_factor_score_error,
               c("e_A1_FS", "e_A2_FS", "e_A3_FS"))
  expect_true(all(
    c(v_names$v_factor_score, v_names$v_factor_score_error) %in%
      colnames(fit$Coefficients$factor_score)
  ))
})

test_that("errors = TRUE includes disturbances of latent outcomes", {
  m <- "
  A =~ 0.5 * A1 + 0.8 * A2 + 0.8 * A3
  B =~ 0.5 * B1 + 0.8 * B2 + 0.8 * B3
  B ~ 0.5 * A
  "
  w <- get_factor_score_coefficients(m, latent = FALSE, errors = TRUE)
  expect_equal(colnames(w)[1], "d_B_FS")
  expect_equal(ncol(w), 7)
})

test_that("one-factor factor score validity matches the closed form", {
  # For one factor with loadings l, validity^2 = s / (1 + s), where
  # s = sum(l^2 / (1 - l^2))
  l <- c(0.8, 0.7, 0.6)
  s <- sum(l^2 / (1 - l^2))
  expect_equal(get_factor_score_validity(m_outcome)[["A_FS"]],
               sqrt(s / (1 + s)))
})
