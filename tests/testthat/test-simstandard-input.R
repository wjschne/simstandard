# Every function that takes a model accepts lavaan syntax or the output of
# sim_standardized_matrices() (ARG-3), with the same result.

m <- "
A =~ 0.5 * A1 + 0.8 * A2 + 0.8 * A3
B =~ 0.5 * B1 + 0.8 * B2 + 0.8 * B3
B ~ 0.5 * A
"
fit <- sim_standardized_matrices(m)
d <- data.frame(A1 = c(1, -1), A2 = c(0.5, 0), A3 = c(2, -0.5),
                B1 = c(0, 1), B2 = c(1, 1), B3 = c(-1, 0.5))

test_that("sim_standardized() accepts a simstandard object", {
  set.seed(1)
  d_syntax <- sim_standardized(m, n = 20, factor_scores = TRUE)
  set.seed(1)
  d_fit <- sim_standardized(fit, n = 20, factor_scores = TRUE)
  expect_equal(d_fit, d_syntax)
})

test_that("model_complete() accepts a simstandard object", {
  expect_equal(model_complete(fit), model_complete(m))
})

test_that("add_*() accept a simstandard object", {
  expect_equal(add_factor_scores(d, fit, ci = 0.95),
               add_factor_scores(d, m, ci = 0.95))
  expect_equal(add_composite_scores(d, fit), add_composite_scores(d, m))
})

test_that("get_*() accept a simstandard object", {
  expect_equal(get_model_implied_correlations(fit, latent = TRUE),
               get_model_implied_correlations(m, latent = TRUE))
  expect_equal(get_factor_score_coefficients(fit),
               get_factor_score_coefficients(m))
  expect_equal(get_factor_score_validity(fit), get_factor_score_validity(m))
  expect_equal(get_factor_score_validity_se(fit),
               get_factor_score_validity_se(m))
  expect_equal(get_model_names(fit), get_model_names(m))
})

test_that("... is ignored, with a warning, for a simstandard object", {
  msg <- "Arguments in \\.\\.\\. are ignored because m is already the output"
  expect_warning(model_complete(fit, max_iterations = 5), msg)
  expect_warning(get_model_names(fit, composite_threshold = 0.6), msg)
  expect_warning(
    w <- add_composite_scores(d, fit, composite_threshold = 0.6), msg)
  expect_equal(w, add_composite_scores(d, fit))
})

test_that("... reaches sim_standardized_matrices() for lavaan syntax", {
  expect_error(model_complete(m, max_iterations = 0),
               "Model did not converge")
  w_thresh <- add_composite_scores(d, m, composite_threshold = 0.6,
                                   keep_observed_scores = FALSE)
  w_all <- add_composite_scores(d, m, keep_observed_scores = FALSE)
  expect_false(isTRUE(all.equal(w_thresh, w_all)))
})
