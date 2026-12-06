m_two <- "
A =~ 0.9 * A1 + 0.8 * A2 + 0.7 * A3
B =~ 0.5 * B1 + 0.5 * B2 + 0.5 * B3
"
d_two <- data.frame(A1 = c(1, 0, -1), A2 = c(1, 0, -1), A3 = c(1, 0, -1),
                    B1 = c(1, 0, -1), B2 = c(1, 0, -1), B3 = c(1, 0, -1))

# ci ----

test_that("ci adds bounds of the right width to every row", {
  d <- add_factor_scores(d_two, m_two, ci = 0.90, mu = 100, sigma = 15)
  se <- get_factor_score_validity_se(m_two)
  z <- stats::qnorm(0.95)
  expect_equal(d$A_FS_UB - d$A_FS, rep(z * se[["A_FS"]] * 15, 3))
  expect_equal(d$A_FS - d$A_FS_LB, rep(z * se[["A_FS"]] * 15, 3))
  expect_equal(d$B_FS_UB - d$B_FS, rep(z * se[["B_FS"]] * 15, 3))
  expect_equal(d$B_FS - d$B_FS_LB, rep(z * se[["B_FS"]] * 15, 3))
})

test_that("ci = NULL adds no bounds; TRUE means .95", {
  expect_false(any(grepl("_(LB|UB)$", colnames(add_factor_scores(d_two, m_two)))))
  expect_equal(add_factor_scores(d_two, m_two, ci = TRUE),
               add_factor_scores(d_two, m_two, ci = 0.95))
  expect_equal(add_factor_scores(d_two, m_two, ci = FALSE),
               add_factor_scores(d_two, m_two))
})

test_that("an invalid ci is an error", {
  msg <- "ci must be NULL or a single confidence level between 0 and 1"
  expect_error(add_factor_scores(d_two, m_two, ci = 95), msg)
  expect_error(add_factor_scores(d_two, m_two, ci = c(0.9, 0.95)), msg)
  expect_error(add_factor_scores(d_two, m_two, ci = "0.95"), msg)
  expect_error(add_factor_scores(d_two, m_two, ci = NA_real_), msg)
})

test_that("CI and p still work, with a deprecation warning", {
  msg <- "The CI and p arguments of add_factor_scores\\(\\) are deprecated"
  expect_warning(d1 <- add_factor_scores(d_two, m_two, CI = TRUE), msg)
  expect_equal(d1, add_factor_scores(d_two, m_two, ci = 0.95))

  expect_warning(d2 <- add_factor_scores(d_two, m_two, CI = TRUE, p = 0.9), msg)
  expect_equal(d2, add_factor_scores(d_two, m_two, ci = 0.9))

  expect_warning(d3 <- add_factor_scores(d_two, m_two, p = 0.9), msg)
  expect_equal(d3, add_factor_scores(d_two, m_two, ci = 0.9))

  expect_warning(d4 <- add_factor_scores(d_two, m_two, CI = FALSE), msg)
  expect_equal(d4, add_factor_scores(d_two, m_two))
})

# Class of the result ----

test_that("add_*() keep a data.frame a data.frame, with its row names", {
  d <- d_two
  rownames(d) <- c("x", "y", "z")
  fs <- add_factor_scores(d, m_two)
  cs <- add_composite_scores(d, m_two)
  expect_identical(class(fs), "data.frame")
  expect_identical(class(cs), "data.frame")
  expect_identical(rownames(fs), c("x", "y", "z"))
})

test_that("add_*() keep a tibble a tibble", {
  d <- tibble::as_tibble(d_two)
  expect_s3_class(add_factor_scores(d, m_two), "tbl_df")
  expect_s3_class(add_factor_scores(d, m_two, ci = 0.95), "tbl_df")
  expect_s3_class(add_composite_scores(d, m_two), "tbl_df")
  expect_s3_class(
    add_composite_scores(d, m_two, keep_observed_scores = FALSE), "tbl_df")
  expect_equal(as.data.frame(add_factor_scores(d, m_two)),
               add_factor_scores(d_two, m_two),
               ignore_attr = TRUE)
})

test_that("add_*() keep a matrix a matrix", {
  d <- as.matrix(d_two)
  fs <- add_factor_scores(d, m_two, ci = 0.95)
  cs <- add_composite_scores(d, m_two, keep_observed_scores = FALSE)
  expect_true(is.matrix(fs))
  expect_true(is.matrix(cs))
  expect_identical(colnames(cs), c("A_Composite", "B_Composite"))
  expect_equal(unname(fs[, "A_FS"]), add_factor_scores(d_two, m_two)$A_FS)
})

test_that("sim_standardized() output can be piped into add_*()", {
  set.seed(1)
  d <- sim_standardized(m_two, n = 10, latent = FALSE, errors = FALSE)
  expect_s3_class(add_factor_scores(d, m_two), "tbl_df")
})
