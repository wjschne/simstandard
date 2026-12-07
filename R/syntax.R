# lavaan syntax ----

#' Remove fixed parameters from a lavaan model
#'
#' @export
#' @param m Structural model represented by lavaan syntax
#' @return character string representing lavaan model
#' @examples
#' # lavaan model with fixed parameters
#' m = "
#' Latent_1 =~ 0.9 * Ob_11 + 0.8 * Ob_12 + 0.7 * Ob_13
#' Latent_2 =~ 0.9 * Ob_21 + 0.6 * Ob_22 + 0.4 * Ob_23
#' "
#' # Same model, but with fixed parameters removed.
#' m_free <- fixed2free(m)
#' cat(m_free)
fixed2free <- function(m) {
  pt <- lavaan::lavaanify(m, fixed.x = FALSE)
  pt <- pt[pt$lhs != pt$rhs, c("lhs", "op", "rhs")]
  if (nrow(pt) == 0) return("")

  # One line per left-hand side and operator: covariances, then
  # regressions, then loadings; left-hand sides in C-locale order
  lines <- unique(pt[, c("lhs", "op")])
  lines <- lines[order(lines$op, lines$lhs,
                       decreasing = c(TRUE, FALSE),
                       method = "radix"), ]

  rhs <- mapply(
    function(lhs, op) {
      paste(pt$rhs[pt$lhs == lhs & pt$op == op], collapse = " + ")
    },
    lines$lhs,
    lines$op,
    USE.NAMES = FALSE
  )

  paste(lines$lhs, lines$op, rhs, collapse = "\n")
}

#' Function that takes a lavaan model with standardized paths and
#' loadings and returns a complete lavaan model syntax with
#' standardized variances
#'
#' @export
#' @param m Structural model represented by lavaan syntax, or the output
#' of `sim_standardized_matrices()`
#' @param ... Arguments passed to `sim_standardized_matrices()`. Ignored,
#' with a warning, if `m` is already its output.
#' @return character string representing lavaan model
#' @inherit sim_standardized_matrices references
#' @examples
#' # lavaan model
#' m = "
#' Latent_1 =~ 0.9 * Ob_11 + 0.8 * Ob_12 + 0.7 * Ob_13
#' Latent_2 =~ 0.9 * Ob_21 + 0.6 * Ob_22 + 0.4 * Ob_23
#' Latent_2 ~ 0.6 * Latent_1
#' "
#' # Same lavaan syntax, but with standardized variances
#' m_complete <- model_complete(m)
#' cat(m_complete)
model_complete <- function(m, ...) {
  as_simstandard(m, ...)$lavaan_models$model_with_variances
}

#' Create lavaan model syntax from matrix coefficients
#'
#' @export
#' @param measurement_model A matrix or data.frame with measurement model
#' loadings. Column names are latent variables. Row names or the first
#' column of a data.frame are indicator variables.
#' @param structural_model A matrix or data.frame with structural model
#' coefficients (i.e., regressions). Column names are "causal" variables.
#' Row names or the first column of a data.frame are "effect" variables.
#' @param covariances A matrix or data.frame with model covariances.
#' Column names must match the row names. If a data.frame, row variable
#' names can be specified in the first column.
#' @return a character string with lavaan syntax
#' @examples
#' # Specifying the measurement model:
#' # For a data.frame, the column names are latent variables,
#' # and the indicators can be specified as rownames.
#' m <- data.frame(X = c(0.7,0.8,0,0),
#'                 Y = c(0,0,0.8,0.9))
#' rownames(m) <- c("A", "B", "C", "D")
#' # Indicator variables can also be specified
#' # as the first column variable
#' # with subsequent column names as latent variables
#' m <- data.frame(Indicators = c("A", "B", "C", "D"),
#'                 X = c(0.7,0.8,0,0),
#'                 Y = c(0,0,0.8,0.9))
#' # Alternately, a matrix can be used:
#' m <- matrix(c(0.7,0.8,0,0,
#'               0,0,0.8,0.9),
#'               ncol = 2,
#'               dimnames = list(c("A", "B", "C", "D"),
#'                               c("X", "Y")))
#' # Specifying the structural coefficients:
#' # The regression coefficients of the structural model can be
#' # specified as either a data.frame or a matrix. Column names
#' # are the predictors and row names are the criterion variables.
#' # With a data.frame, criterion variables can alternataly be
#' # specified with as the first column.
#' s <- matrix(0.5, nrow = 1, ncol = 1, dimnames = list("Y", "X"))
#' # The covariance matrix must be symmetric. Can also be specified
#' # as a data. frame.
#' Sigma <- matrix(c(1, 0.3,
#'                   0.3, 1),
#'                 nrow = 2,
#'                 ncol = 2,
#'                 dimnames = list(c("B","C"),
#'                                 c("B","C")) )
#' model <- matrix2lavaan(measurement_model = m,
#'                        structural_model = s,
#'                        covariances = Sigma)
#' cat(model)
matrix2lavaan <- function(
  measurement_model = NULL,
  structural_model = NULL,
  covariances = NULL) {
  lav_m <- character(0)
  lav_s <- character(0)
  lav_c <- character(0)

  # Measurement model ----
  if (!is.null(measurement_model)) {
    measurement_model <- check_matrix2lavaan(
      m = measurement_model,
      mname = "Measurement model")

    # One line per latent variable (column)
    lav_m <- coefficients2lavaan(measurement_model,
                                 op = "=~",
                                 lhs = "columns")
  }

  # Structural model ----
  if (!is.null(structural_model)) {
    structural_model <- check_matrix2lavaan(
      m = structural_model,
      mname = "Structural model")

    # One line per criterion (row)
    lav_s <- coefficients2lavaan(structural_model,
                                 op = "~",
                                 lhs = "rows")
  }

  # Covariances ----
  if (!is.null(covariances)) {
    covariances <- check_matrix2lavaan(
      m = covariances,
      mname = "Covariances")

    mcovariances <- as.matrix(covariances[, -1, drop = FALSE])
    rownames(mcovariances) <- colnames(mcovariances)
    if (!isSymmetric(mcovariances)) stop("covariances must be symmetric.", call. = FALSE)

    # Keep the lower triangle, and the diagonal where it is not 1
    for (j in seq(2, ncol(covariances))) {
      for (i in seq_len(nrow(covariances))) {
        if (i + 1 < j) covariances[i, j] <- NA
        if (i + 1 == j && isTRUE(covariances[i, j] == 1)) {
          covariances[i, j] <- NA
        }
      }
    }

    # One line per column
    lav_c <- coefficients2lavaan(covariances,
                                 op = "~~",
                                 lhs = "columns")
  }

  paste(lav_m, lav_s, lav_c, sep = "\n")

}

# Coefficient tables to lavaan syntax ----

#' Checks matrices for matrix2lavaan function
#'
#' @param m matrix, data.frame or tibble
#' @param mname Name of m
#' @keywords internal
#' @usage NULL
check_matrix2lavaan <- function(m, mname) {

  if (inherits(m, "matrix")) {
    if (is.null(rownames(m))) stop(paste(mname, "must have row names."), call. = FALSE)
    if (is.null(colnames(m))) stop(paste(mname, "must have column names."), call. = FALSE)
    m <- rownames_to_first_column(as.data.frame(m))
  }

  if (!inherits(m, "data.frame")) {
    stop(
      paste(mname, "must be a data.frame, tibble, or matrix."),
      call. = FALSE)
  }

  if (!inherits(m[[1]], c("character", "factor"))) {
    if (any(rownames(m) == as.character(seq_len(nrow(m))))) {
      stop(
        paste(mname,
              paste0("must either have indicator variable names ",
                     "in the first column or as rownames of the data.frame.")),
        call. = FALSE
      )
    } else {
      m <- rownames_to_first_column(m)
    }
  }

  m
}

#' Move row names to a first column named Test
#'
#' @param m A data.frame
#' @noRd
rownames_to_first_column <- function(m) {
  m <- as.data.frame(m)
  d <- data.frame(Test = rownames(m), stringsAsFactors = FALSE)
  d <- cbind(d, m)
  rownames(d) <- NULL
  d
}

#' Write lavaan syntax from a table of coefficients
#'
#' Turns a data.frame whose first column names the row variables and whose
#' other columns hold coefficients into lavaan syntax, one line per left-hand
#' side. Coefficients that are 0 or `NA` are left out.
#'
#' @param d A data.frame from `check_matrix2lavaan()`
#' @param op The lavaan operator (`"=~"`, `"~"`, or `"~~"`)
#' @param lhs `"columns"` if the column variables are on the left-hand side
#' (in column order), or `"rows"` if the row variables are (in the order of
#' factor levels, or in C-locale order for character names)
#' @return A single string, or `character(0)` if every coefficient is 0
#' @noRd
coefficients2lavaan <- function(d, op, lhs = c("columns", "rows")) {
  lhs <- match.arg(lhs)
  row_names <- d[[1]]
  col_names <- colnames(d)[-1]
  values <- d[, -1, drop = FALSE]

  # Long format, column by column
  long <- data.frame(
    row = rep(as.character(row_names), times = length(col_names)),
    col = rep(col_names, each = nrow(d)),
    value = unlist(values, use.names = FALSE),
    stringsAsFactors = FALSE
  )
  long <- long[!is.na(long$value) & long$value != 0, ]
  if (nrow(long) == 0) return(character(0))

  if (lhs == "columns") {
    long$lhs <- long$col
    long$term <- paste0(long$value, " * ", long$row)
    lhs_order <- col_names
  } else {
    long$lhs <- long$row
    long$term <- paste0(long$value, " * ", long$col)
    lhs_order <- if (is.factor(row_names)) {
      levels(row_names)
    } else {
      sort(unique(long$row), method = "radix")
    }
  }
  lhs_order <- lhs_order[lhs_order %in% long$lhs]

  rhs <- vapply(
    lhs_order,
    function(v) paste0(long$term[long$lhs == v], collapse = " + "),
    character(1),
    USE.NAMES = FALSE
  )
  paste0(lhs_order, " ", op, " ", rhs, collapse = "\n")
}
