# Model checks (MOD-1, MOD-3) ----

test_that("formative variables are an error", {
  m <- "A <~ 0.8 * A1 + 0.8 * A2 + 0.8 * A3"
  expect_error(
    sim_standardized_matrices(m),
    paste0("Formative variables \\(defined with <~\\) ",
           "are not allowed for this function.")
  )
})

test_that("user-set variances are an error that lists them", {
  m <- "A =~ 0.8 * A1 + 0.8 * A2 + 0.8 * A3
        A ~~ 2 * A"
  expect_error(
    sim_standardized_matrices(m),
    paste0("All variances are set automatically to create ",
           "standardized data. You may not set variances manually. ",
           "Remove the following parameter:\nA ~~ 2 \\* A")
  )
})

test_that("unset parameters are 0, with a warning that lists them", {
  m <- "A =~ A1 + 0.8 * A2 + 0.8 * A3"
  expect_warning(
    fit <- sim_standardized_matrices(m),
    "Because the following relationship was not set, it is assumed to be 0:\nA =~ A1"
  )
  expect_equal(fit$RAM_matrices$A[["A1", "A"]], 0)
  expect_equal(fit$Correlations$R[["A1", "A2"]], 0)
})

test_that("values outside -1 to 1 give a warning that lists them", {
  expect_warning(
    sim_standardized_matrices("A ~~ -0.99 * B\nC ~ 1.01 * A + 0.1 * B"),
    "The following path was set to a value outside the range of -1 to 1:\nC ~ 1.01 \\* A"
  )
  expect_warning(
    sim_standardized_matrices("x ~~ 1.1 * y"),
    "outside the range of -1 to 1:\nx ~~ 1.1 \\* y"
  )
})

test_that("a model that does not converge is an error", {
  m <- "A =~ 0.5 * A1 + 0.8 * A2 + 0.8 * A3"
  expect_error(sim_standardized_matrices(m, max_iterations = 0),
               "Model did not converge after 0 iterations")
})

# Model-implied correlations ----

test_that("correlations of exogenous variables are as set", {
  fit <- sim_standardized_matrices("x ~~ 0.5 * y")
  expect_equal(fit$Correlations$R[["x", "y"]], 0.5)
})

test_that("indicator correlations are products of loadings", {
  fit <- sim_standardized_matrices("A =~ 0.8 * A1 + 0.7 * A2 + 0.4 * A3")
  R <- fit$Correlations$R
  expect_equal(R[["A1", "A2"]], 0.8 * 0.7)
  expect_equal(R[["A1", "A3"]], 0.8 * 0.4)
  expect_equal(R[["A", "A2"]], 0.7)
})

test_that("correlations follow paths through a latent regression", {
  m <- "
  A =~ 0.5 * A1 + 0.8 * A2 + 0.8 * A3
  B =~ 0.5 * B1 + 0.8 * B2 + 0.8 * B3
  B ~ 0.5 * A
  "
  fit <- sim_standardized_matrices(m)
  R <- fit$Correlations$R
  expect_equal(R[["A", "B"]], 0.5)
  expect_equal(R[["A2", "B2"]], 0.8 * 0.5 * 0.8)
  expect_equal(R[["A1", "B"]], 0.5 * 0.5)
  # The disturbance of B has variance 1 - 0.5^2
  expect_equal(fit$RAM_matrices$S[["B", "B"]], 0.75)
  expect_equal(unname(fit$v_names$v_latent_endogenous), "B")
  expect_equal(unname(fit$v_names$v_disturbance), "d_B")
})

test_that("an observed outcome of a latent variable gets an error term", {
  m <- "
  A =~ 0.5 * A1 + 0.8 * A2 + 0.8 * A3
  B ~ 0.5 * A
  "
  fit <- sim_standardized_matrices(m)
  expect_equal(fit$Correlations$R[["B", "A1"]], 0.5 * 0.5)
  expect_setequal(unname(fit$v_names$v_error),
                  c("e_A1", "e_A2", "e_A3", "e_B"))
  expect_length(fit$v_names$v_disturbance, 0)
})

test_that("correlated predictors add their indirect paths", {
  fit <- sim_standardized_matrices("y ~ 0.3 * x1 + 0.4 * x2\nx1 ~~ 0.5 * x2")
  expect_equal(fit$Correlations$R[["y", "x1"]], 0.3 + 0.4 * 0.5)
  # Residual variance: 1 - R^2, with R^2 = b1^2 + b2^2 + 2 * b1 * b2 * r12
  expect_equal(fit$RAM_matrices$S[["y", "y"]],
               1 - (0.3^2 + 0.4^2 + 2 * 0.3 * 0.4 * 0.5))
})

# Standardization (MOD-2) ----

test_that("every variable, residual, and score has a variance of 1", {
  m <- "
  Ga =~ 0.83 * Ga1 + 0.92 * Ga2 + 0.95 * Ga3
  Gc =~ 0.88 * Gc1 + 0.71 * Gc2 + 0.85 * Gc3
  RD =~ 0.93 * RD1 + 0.87 * RD2 + 0.85 * RD3
  Ga ~~ 0.68 * Gc
  RD ~ 0.57 * Ga + 0.33 * Gc
  "
  fit <- sim_standardized_matrices(m)
  expect_equal(unname(diag(fit$Correlations$R)), rep(1, 12))
  expect_equal(unname(diag(fit$Correlations$R_all)),
               rep(1, nrow(fit$Correlations$R_all)))
  # Error variance of an indicator is 1 minus its squared loading
  expect_equal(fit$RAM_matrices$S[["Ga1", "Ga1"]], 1 - 0.83^2)
  # Exogenous latent variables have variance 1
  expect_equal(fit$RAM_matrices$S[["Ga", "Ga"]], 1)
})

# Factor and composite scores ----

test_that("one-factor factor score coefficients match the closed form", {
  # w = D^-1 l / (1 + l' D^-1 l), with D the diagonal of error variances
  l <- c(0.8, 0.7, 0.6)
  fit <- sim_standardized_matrices("A =~ 0.8 * A1 + 0.7 * A2 + 0.6 * A3")
  w <- (l / (1 - l^2)) / (1 + sum(l^2 / (1 - l^2)))
  expect_equal(unname(fit$Coefficients$factor_score[, "A_FS"]), w)
})

test_that("composite score validity matches the closed form", {
  l <- c(0.8, 0.7, 0.6)
  fit <- sim_standardized_matrices("A =~ 0.8 * A1 + 0.7 * A2 + 0.6 * A3")
  r_sum <- sum(outer(l, l)) - sum(l^2) + length(l)
  expect_equal(fit$Coefficients$composite_score_validity[["A_Composite"]],
               sum(l) / sqrt(r_sum))
})

test_that("factor score SE is sqrt(1 - validity^2)", {
  fit <- sim_standardized_matrices("A =~ 0.8 * A1 + 0.7 * A2 + 0.6 * A3")
  expect_equal(fit$Coefficients$factor_score_se,
               sqrt(1 - fit$Coefficients$factor_score_validity^2))
})

test_that("every latent variable gets a factor score name", {
  m_reading <- "
  Ga =~ 0.83 * Ga1 + 0.92 * Ga2 + 0.95 * Ga3
  Gc =~ 0.88 * Gc1 + 0.71 * Gc2 + 0.85 * Gc3
  RD =~ 0.93 * RD1 + 0.87 * RD2 + 0.85 * RD3
  RC =~ 0.91 * RC1 + 0.86 * RC2 + 0.90 * RC3
  Ga ~~ 0.68 * Gc
  RD ~  0.57 * Ga + 0.33 * Gc
  RC ~  0.05 * Ga + 0.40 * Gc  + 0.43 * RD
  "
  expect_equal(get_model_names(m_reading)$v_factor_score,
               paste0(c("Ga", "Gc", "RD", "RC"), "_FS"))
})

# lavaan syntax ----

test_that("model_complete() adds the solved variances", {
  m <- "
  A =~ 0.5 * A1 + 0.8 * A2 + 0.8 * A3
  B =~ 0.5 * B1 + 0.8 * B2 + 0.8 * B3
  B ~ 0.5 * A
  "
  pt <- lavaan::lavaanify(model_complete(m))
  variance <- function(v) pt$ustart[pt$lhs == v & pt$rhs == v & pt$op == "~~"]
  expect_equal(variance("A2"), 1 - 0.8^2)
  expect_equal(variance("B"), 1 - 0.5^2)
  expect_equal(variance("A"), 1)
})
