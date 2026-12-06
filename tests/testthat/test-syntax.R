# Exact output of fixed2free() and matrix2lavaan(), pinned when they were
# rewritten in base R (outputs matched the dplyr/tidyr versions).

test_that("fixed2free() orders lines by operator, then left-hand side", {
  m <- "
  b =~ 0.7 * b2 + 0.7 * B1
  A =~ 0.7 * a1 + 0.7 * A2
  x9 ~ 0.3 * b
  Z ~ 0.2 * A + 0.1 * b
  A ~~ 0.3 * b
  "
  expect_equal(
    fixed2free(m),
    "b ~~ A\nZ ~ A + b\nx9 ~ b\nA =~ a1 + A2\nb =~ b2 + B1"
  )
})

test_that("fixed2free() adds covariances of exogenous observed variables", {
  expect_equal(fixed2free("y ~ 0.5 * x1 + 0.2 * x2"),
               "x1 ~~ x2\ny ~ x1 + x2")
})

test_that("fixed2free() keeps higher-order and unset loadings", {
  expect_equal(
    fixed2free("G =~ 0.8 * F1 + 0.7 * F2
                F1 =~ 0.7 * a + 0.7 * b
                F2 =~ 0.7 * c + 0.7 * d"),
    "F1 =~ a + b\nF2 =~ c + d\nG =~ F1 + F2"
  )
  expect_equal(fixed2free("A =~ A1 + 0.8 * A2 + 0.8 * A3"),
               "A =~ A1 + A2 + A3")
})

test_that("matrix2lavaan() writes all three parts", {
  m <- data.frame(X = c(0.7, 0.8, 0, 0), Y = c(0, 0, 0.8, 0.9))
  rownames(m) <- c("A", "B", "C", "D")
  s <- matrix(0.5, nrow = 1, ncol = 1, dimnames = list("Y", "X"))
  sigma <- matrix(c(1, 0.3, 0.3, 1), 2,
                  dimnames = list(c("B", "C"), c("B", "C")))
  expect_equal(
    matrix2lavaan(m, s, sigma),
    "X =~ 0.7 * A + 0.8 * B\nY =~ 0.8 * C + 0.9 * D\nY ~ 0.5 * X\nB ~~ 0.3 * C"
  )
})

test_that("matrix2lavaan() orders criteria in C-locale or factor-level order", {
  s <- data.frame(Criterion = c("b", "C", "a"),
                  X = c(0.1, 0, 0.3),
                  W = c(0.2, 0.4, 0))
  expect_equal(matrix2lavaan(structural_model = s),
               "\nC ~ 0.4 * W\na ~ 0.3 * X\nb ~ 0.1 * X + 0.2 * W\n")

  s$Criterion <- factor(s$Criterion, levels = c("b", "a", "C"))
  expect_equal(matrix2lavaan(structural_model = s),
               "\nb ~ 0.1 * X + 0.2 * W\na ~ 0.3 * X\nC ~ 0.4 * W\n")
})

test_that("matrix2lavaan() keeps the lower triangle and non-unit variances", {
  sigma <- matrix(c(1, 0.3, 0.2,
                    0.3, 0.5, 0,
                    0.2, 0, 1), 3,
                  dimnames = list(c("Z", "A", "M"), c("Z", "A", "M")))
  expect_equal(matrix2lavaan(covariances = sigma),
               "\n\nZ ~~ 0.3 * A + 0.2 * M\nA ~~ 0.5 * A")
})

test_that("matrix2lavaan() drops zero and NA coefficients", {
  m <- data.frame(Ind = c("a", "b", "c"),
                  F2 = c(0, 0, 0),
                  F1 = c(0.5, NA, 0.7))
  expect_equal(matrix2lavaan(m), "F1 =~ 0.5 * a + 0.7 * c\n\n")
})

test_that("matrix2lavaan() writes nothing for an all-zero part", {
  z <- data.frame(I = c("a", "b"), F = c(0, 0))
  # As with no arguments at all
  expect_equal(matrix2lavaan(z), character(0))
  expect_equal(matrix2lavaan(structural_model = z), character(0))

  s <- matrix(0.5, nrow = 1, ncol = 1, dimnames = list("Y", "X"))
  expect_equal(matrix2lavaan(z, s), "\nY ~ 0.5 * X\n")
})

test_that("check_matrix2lavaan() accepts an ordered factor of names", {
  m <- data.frame(I = factor(c("a", "b"), ordered = TRUE), F = c(0.6, 0.7))
  expect_equal(matrix2lavaan(m), "F =~ 0.6 * a + 0.7 * b\n\n")
})

test_that("matrix2lavaan() checks its input", {
  s <- matrix(0.5, nrow = 1, ncol = 1, dimnames = list("Y", "X"))
  sigma <- matrix(c(1, 0.3, 0.3, 1), 2,
                  dimnames = list(c("B", "C"), c("B", "C")))
  m <- data.frame(X = c(0.7, 0.8, 0, 0), Y = c(0, 0, 0.8, 0.9))

  expect_error(
    matrix2lavaan(m, s, sigma),
    paste0("Measurement model must either have indicator variable names ",
           "in the first column or as rownames of the data.frame.")
  )

  rownames(m) <- c("A", "B", "C", "D")
  m <- as.matrix(m)
  m_no_colnames <- m
  colnames(m_no_colnames) <- NULL
  expect_error(matrix2lavaan(m_no_colnames, s, sigma),
               "Measurement model must have column names.")
  m_no_rownames <- m
  rownames(m_no_rownames) <- NULL
  expect_error(matrix2lavaan(m_no_rownames, s, sigma),
               "Measurement model must have row names.")
  expect_error(matrix2lavaan(as.list(m), s, sigma),
               "Measurement model must be a data.frame, tibble, or matrix.")
})

test_that("matrix2lavaan() requires symmetric covariances", {
  m <- data.frame(Indicators = c("A", "B", "C", "D"),
                  X = c(0.7, 0.8, 0, 0),
                  Y = c(0, 0, 0.8, 0.9))
  s <- matrix(0.5, nrow = 1, ncol = 1, dimnames = list("Y", "X"))
  sigma <- matrix(c(1, 0.31, 0.3, 1), 2,
                  dimnames = list(c("B", "C"), c("B", "C")))
  expect_error(matrix2lavaan(m, s, sigma), "covariances must be symmetric.")
})

test_that("matrix2lavaan() output round-trips through sim_standardized_matrices()", {
  m <- data.frame(Indicators = c("A", "B", "C", "D"),
                  X = c(0.7, 0.8, 0, 0),
                  Y = c(0, 0, 0.8, 0.9))
  s <- matrix(0.5, nrow = 1, ncol = 1, dimnames = list("Y", "X"))
  fit <- sim_standardized_matrices(matrix2lavaan(m, s))
  expect_equal(fit$Correlations$R[["A", "C"]], 0.7 * 0.5 * 0.8)
})
