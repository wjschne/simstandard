# Factor and composite scores of new data ----

#' For each latent variable in a structural model, add an estimated
#' factor score to observed data.
#'
#' @export
#' @param d A data.frame, tibble, or matrix with observed data in
#' standardized form (i.e, z-scores)
#' @param m Structural model represented by lavaan syntax, or the output
#' of `sim_standardized_matrices()`
#' @param mu Population mean of the observed scores. Factor scores
#' will also have this mean. Defaults to 0.
#' @param sigma Population standard deviation of the observed scores.
#' Factor scores will also have this standard deviation. Defaults to 1.
#' @param ci Confidence level of an interval around each factor score
#' (e.g., `.95`), or `NULL` (the default) for no interval. `TRUE` means
#' `.95`. The lower bound of factor score `X` is `X_LB`, and the upper bound
#' is `X_UB`.
#' @param names_suffix A character string added to each factor score name
#' @param keep_observed_scores The observed scores are returned along
#' with the factor scores.
#' @param ... Arguments passed to `sim_standardized_matrices()`. Ignored,
#' with a warning, if `m` is already its output.
#' @param CI,p Deprecated. Use `ci` instead: `CI = TRUE, p = .9` is
#' `ci = .9`.
#' @return Observed data and estimated factor scores, as a tibble if `d` is a
#' tibble, a matrix if `d` is a matrix, and a data.frame otherwise
#' @inherit sim_standardized_matrices references
#' @examples
#' # lavaan model
#' m = "
#' X =~ 0.9 * X1 + 0.8 * X2 + 0.7 * X3
#' "
#'
#' # Make data.frame for two cases
#' d <- data.frame(
#'   X1 = c(1.2, -1.2),
#'   X2 = c(1.5, -1.8),
#'   X3 = c(1.8, -1.1))
#'
#' # Compute factor scores for two cases
#' add_factor_scores(d, m)
add_factor_scores <- function(d,
                              m,
                              mu = 0,
                              sigma = 1,
                              ci = NULL,
                              names_suffix = "_FS",
                              keep_observed_scores = TRUE,
                              ...,
                              CI,
                              p) {
  # Deprecated CI and p
  if (!missing(CI) || !missing(p)) {
    warning(
      paste0("The CI and p arguments of add_factor_scores() are deprecated. ",
             "Use ci instead (e.g., ci = 0.95)."),
      call. = FALSE
    )
    if (missing(p)) p <- 0.95
    if (missing(CI)) CI <- TRUE
    ci <- if (isTRUE(CI)) p else NULL
  }
  ci <- check_ci(ci)

  sm <- as_simstandard(m, ...)

  # Coefficients for estimated factor scores
  v_FS <- paste0(sm$v_names$v_latent, "_FS")
  latent_factor_score <- sm$Coefficients$factor_score[, v_FS, drop = FALSE]

  # Get observed score names
  v_observed <- rownames(sm$Coefficients$factor_score)

  if (!all(v_observed %in% colnames(d))) stop(
    "Some observed variables specified in the model are missing from the data.",
    call. = FALSE
    )

  # Get observed data
  d_observed <- (as.matrix(d[, v_observed, drop = FALSE]) - mu) / sigma


  # Make factor scores
  d_factor_score <- (d_observed %*% latent_factor_score) * sigma + mu
  colnames(d_factor_score) <- sub(pattern = "_FS$",
                            replacement = names_suffix,
                            x = colnames(d_factor_score))

  # Bind factor scores to observed data
  if (keep_observed_scores) {
    d_all <- cbind(as.data.frame(d), as.data.frame(d_factor_score))
  } else {
    d_all <- as.data.frame(d_factor_score)
  }

  if (!is.null(ci)) {
    # Confidence intervals
    z <- -1 * stats::qnorm((1 - ci) / 2)
    FS_se <- sm$Coefficients$factor_score_se[v_FS]
    d_lower_bound <- sweep(d_factor_score, 2, z * FS_se * sigma, "-")
    colnames(d_lower_bound) <- paste0(colnames(d_factor_score), "_LB")
    d_upper_bound <- sweep(d_factor_score, 2, z * FS_se * sigma, "+")
    colnames(d_upper_bound) <- paste0(colnames(d_factor_score), "_UB")
    d_all <- cbind(d_all, d_lower_bound, d_upper_bound)
  }

  like_d(d_all, d)
}

#' For each latent variable in a structural model, add a
#' composite score to observed data.
#'
#' @export
#' @param d A data.frame, tibble, or matrix with observed data in
#' standardized form (i.e, z-scores)
#' @param m Structural model represented by lavaan syntax, or the output
#' of `sim_standardized_matrices()`
#' @param mu Score means. Composite scores will also have this mean.
#' Defaults to 0.
#' @param sigma Score standard deviations. Composite scores will also have
#' this standard deviation. Defaults to 1.
#' @param names_suffix A character string added to each composite score name
#' @param keep_observed_scores The observed scores are returned along
#' with the composite scores.
#' @param ... Arguments passed to `sim_standardized_matrices()`. Ignored,
#' with a warning, if `m` is already its output.
#' @return Observed data and composite scores, as a tibble if `d` is a
#' tibble, a matrix if `d` is a matrix, and a data.frame otherwise
#' @inherit sim_standardized_matrices references
#' @examples
#' # lavaan model
#' m = "
#' X =~ 0.9 * X1 + 0.8 * X2 + 0.7 * X3
#' "
#'
#' # Make data.frame for two cases
#' d <- data.frame(
#'   X1 = c(1.2, -1.2),
#'   X2 = c(1.5, -1.8),
#'   X3 = c(1.8, -1.1))
#'
#' # Compute composite scores for two cases
#' add_composite_scores(d, m)
add_composite_scores <- function(d,
                                 m,
                                 mu = 0,
                                 sigma = 1,
                                 names_suffix = "_Composite",
                                 keep_observed_scores = TRUE,
                                 ...) {
  sm <- as_simstandard(m, ...)

  # Coefficients for composite scores
  l_composite_score <- sm$Coefficients$composite_score

  # Get observed score names
  v_observed <- rownames(sm$Coefficients$composite_score)

  # Get data column names
  d_names <- colnames(d)

  if (!all(v_observed %in% d_names)) stop(
    "Some observed variables specified in the model are missing from the data.",
    call. = FALSE
    )

  # Get observed data
  d_observed <- (as.matrix(d[, v_observed, drop = FALSE]) - mu) / sigma

  # Make composite scores
  d_composite_score <- (d_observed %*% l_composite_score) * sigma + mu
  colnames(d_composite_score) <- sub(pattern = "_Composite$",
                            replacement = names_suffix,
                            x = colnames(d_composite_score))

  # Bind composite scores to observed data
  if (keep_observed_scores) {
    d_all <- cbind(as.data.frame(d), as.data.frame(d_composite_score))
  } else {
    d_all <- as.data.frame(d_composite_score)
  }

  like_d(d_all, d)
}

# Returned data and confidence levels ----

#' Return a data.frame in the class of the data it was made from
#'
#' A tibble stays a tibble (grouping and other subclasses are dropped), and a
#' matrix stays a matrix. Any other input gives a data.frame.
#'
#' @param x A data.frame
#' @param d The data `x` was made from
#' @noRd
like_d <- function(x, d) {
  if (inherits(d, "tbl_df")) return(tibble::as_tibble(x))
  if (is.matrix(d)) return(as.matrix(x))
  x
}

#' Check a confidence level
#'
#' @param ci `NULL`, `TRUE`, `FALSE`, or a number between 0 and 1
#' @return `NULL` for no interval, or the confidence level
#' @noRd
check_ci <- function(ci) {
  if (is.null(ci) || isFALSE(ci)) return(NULL)
  if (isTRUE(ci)) return(0.95)
  if (!is.numeric(ci) || length(ci) != 1 || is.na(ci) || ci <= 0 || ci >= 1) {
    stop(
      "ci must be NULL or a single confidence level between 0 and 1 (e.g., 0.95).",
      call. = FALSE
    )
  }
  ci
}
