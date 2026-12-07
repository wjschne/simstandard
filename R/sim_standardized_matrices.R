# Standardized model matrices ----

#' Return model characteristics
#'
#' Function that takes a lavaan model with standardized parameters
#' and returns a list with model characteristics
#'
#' This function supports the `~` operator for regressions,
#' the `~~` for covariances (but not variances), and the `=~` latent
#' variable loadings. It does not support intercepts (e.g,. `y ~ 1`),
#' thresholds, scaling factors, formative factors, or equality constraints.
#' @export
#' @param m Structural model represented by lavaan syntax
#' @param max_iterations Maximum number of iterations before the algorithm fails
#' @param composite_threshold Loadings with absolute values less
#' than this threshold will not be counted as composite indicators.
#' For a higher-order factor, the threshold applies at each level: an
#' observed variable counts toward the higher-order composite only if its
#' loading on its lower-order factor, and that factor's loading on the
#' higher-order factor, both meet the threshold. Defaults to `NULL`
#' (all indicators count).
#' @return list of path and covariance coefficients
#' @references
#' Schneider, W. J. (2013). What if we took our models seriously? Estimating
#' latent scores in individuals. *Journal of Psychoeducational Assessment,
#' 31*(2), 186–201. \doi{10.1177/0734282913478046}
#' @examples
#' # lavaan model
#' m = "Latent_1 =~ 0.8 * Ob_1 + 0.7 * Ob_2 + 0.4 * Ob_3"
#'
#' sim_standardized_matrices(m)
sim_standardized_matrices <- function(m,
                                      max_iterations = 100,
                                      composite_threshold = NULL) {

  # Parameter Table
  pt <- lavaan::lavParTable(m, fixed.x = FALSE)

  # Checks----

  # Check for formative variables
  if (any(pt$op == "<~")) stop(
    "Formative variables (defined with <~) are not allowed for this function.",
    call. = FALSE)

  # Check for user-set variances
  if (any((pt$user != 0) & (pt$lhs == pt$rhs) & (pt$op == "~~"))) {
    pt_manual_var <- pt[(pt$user != 0) & (pt$lhs == pt$rhs) & (pt$op == "~~"), ]
    pt_manual_rows <- paste0(pt_manual_var$lhs,
      " ", pt_manual_var$op,
      " ", ifelse(is.na(pt_manual_var$ustart),
        "",
        paste0(pt_manual_var$ustart, " * ")
      ),
      pt_manual_var$rhs,
      collapse = "\n"
    )
    stop(paste0(
      "All variances are set automatically to create standardized data.",
      " You may not set variances manually. ",
      ifelse(nrow(pt_manual_var) > 1,
        "Remove the following parameters:\n",
        "Remove the following parameter:\n"
      ),
      pt_manual_rows
    ), call. = FALSE)
  }


  # Check for unset paths and covariances
  if (any(pt$free == 1, na.rm = TRUE)) {
    pt_unset <- pt[pt$free == 1, ]
    pt_unset_rows <- paste0(pt_unset$lhs,
      " ", pt_unset$op,
      " ", pt_unset$rhs,
      collapse = "\n"
    )
    warning(paste0(
      ifelse(nrow(pt_unset) > 1,
        paste0("Because the following relations were not set, ",
               "they are assumed to be 0:\n"),
        paste0("Because the following relationship was not set, ",
               "it is assumed to be 0:\n")
      ),
      pt_unset_rows
    ), call. = FALSE)
  }

  # Check for paths greater than 1
  if (any(abs(pt$ustart) > 1, na.rm = TRUE)) {
    pt_greater <- pt[abs(pt$ustart) > 1, ]
    pt_greater_rows <- paste0(pt_greater$lhs,
      " ", pt_greater$op,
      " ", pt_greater$ustart,
      " * ", pt_greater$rhs,
      collapse = "\n"
    )
    warningmessage <- paste0(
      "Although it is sometimes possible to set standardized parameters ",
      "greater than 1 or less than -1, it is rare to do so. More often ",
      "than not, it causes model convergence problems. Check to make sure ",
      "you set such a value on purpose. ",
      ifelse(
       nrow(pt_greater) > 1,
       "The following paths were set to values outside the range of -1 to 1:\n",
       "The following path was set to a value outside the range of -1 to 1:\n"
      ),
      pt_greater_rows
    )

    warning(warningmessage, call. = FALSE)
  }


  # Variable Names----
  v_all <- unique(c(pt$lhs, pt$rhs))
  v_latent <- unique(pt$lhs[pt$op == "=~"])
  v_observed <- v_all[!(v_all %in% v_latent)]
  v_indicator <- unique(pt$rhs[pt$op == "=~"])
  v_y <- unique(pt$lhs[pt$op == "~"])
  v_latent_endogenous <- v_latent[
    (v_latent %in% v_y) | (v_latent %in% v_indicator)]
  v_latent_exogenous <- v_latent[!(v_latent %in% v_latent_endogenous)]

  v_observed_endogenous <- v_observed[
    v_observed %in% v_y | v_observed %in% v_indicator]
  v_observed_exogenous <- v_observed[!v_observed %in% v_observed_endogenous]
  v_observed_indicator <- v_observed[v_observed %in% v_indicator]
  v_latent_indicator <- v_latent[v_latent %in% v_indicator]
  v_observed_y <- v_observed_endogenous[!(v_observed_endogenous %in%
                                            v_observed_indicator)]
  v_order <- c(v_observed, v_latent)
  v_error_y <- str_affix(v_observed_y, prefix = "e_")
  names(v_error_y) <- v_observed_y

  v_disturbance <- str_affix(v_latent_endogenous, prefix = "d_")
  names(v_disturbance) <- v_latent_endogenous

  v_error <- str_affix(v_observed_endogenous, prefix = "e_")
  names(v_error) <- v_observed_endogenous

  v_exogenous <- c(v_latent_exogenous, v_observed_exogenous)
  v_endogenous <- c(v_latent_endogenous, v_observed_endogenous)
  v_residual <- c(v_disturbance, v_error)
  v_ellipse <- c(v_latent, v_residual)
  v_source <- c(v_exogenous, v_residual)
  v_factor_score <- v_ellipse[!(v_ellipse %in% v_error_y)]
  v_FS <- str_affix(v_factor_score, suffix = "_FS")

  # Set unspecified parameters to 0
  pt[is.na(pt[, "ustart"]), "ustart"] <- 0

  # Make RAM matrices----

  # Names for A, S and new S matrices
  vS <- vA <- c(v_endogenous, v_exogenous)

  # Number of Variables
  k <- length(vA)

  # Initialize A matrix and exogenous correlation matrix
  exo_cor <- A <- matrix(0, k, k, dimnames = list(vA, vA))



  # Assign loadings to A
  for (i in pt[pt[, "op"] == "=~", "id"]) {
    A[pt$rhs[i], pt$lhs[i]] <- pt$ustart[i]
  }

  # Assign regressions to A
  for (i in pt[pt[, "op"] == "~", "id"]) {
    A[pt$lhs[i], pt$rhs[i]] <- pt$ustart[i]
  }

  # Assign correlations to exo_cor
  diag(exo_cor) <- 1
  for (i in pt[(pt[, "op"] == "~~") & pt$lhs != pt$rhs, "id"]) {
    exo_cor[pt$lhs[i], pt$rhs[i]] <- pt$ustart[i]
    exo_cor[pt$rhs[i], pt$lhs[i]] <- pt$ustart[i]
  }

  # Solving for error variances and correlation matrix----

  # Column of k ones
  v1 <- matrix(1, k)

  # Initial estimate of error variances
  varS <- as.vector(v1 - (A * A) %*% v1)
  S <- diag(varS) %*% exo_cor %*% diag(varS)

  # Initial estimate of the correlation matrix
  iA <- solve(diag(k) - A)
  R <- iA %*% S %*% t(iA)

  # Set interaction count at 0
  iterations <- 0

  # Find values for S matrix
  while ((round(sum(diag(R)), 10) != k) * (iterations < max_iterations)) {
    # Estimate correlations R
    R <- iA %*% S %*% t(iA)
    # Get standard deviations of S
    sdS <- diag(diag(S) ^ 0.5)
    # Add difference from unity in R diagonal
    S <- diag(diag(diag(k) - R)) + (sdS %*% exo_cor %*% sdS)
    # set negative covariances to a positive value
    diag(S)[diag(S) < 0] <- 0.00000001
    iterations <- iterations + 1
  }
  if (iterations >= max_iterations) {
    stop(paste0(
      "Model did not converge after ",
      max_iterations,
      " iterations because at least one variable had a negative variance: ",
      paste0(colnames(A)[(diag(S) == 0.00000001)], collapse = ", ")
    ), call. = FALSE)
  }

  dimnames(S) <- dimnames(A)

  # Filter Matrix
  filter_matrix <- diag((vA %in% v_observed) * 1)
  dimnames(filter_matrix) <- dimnames(A)

  # Big Matrices----

  A_residual_diag <- sqrt(diag(S[v_endogenous, v_endogenous, drop = FALSE]))
  if (length(A_residual_diag) > 1) {
    A_residual <- diag(A_residual_diag)
  } else {
    if (length(A_residual_diag) == 1) {
      A_residual <- matrix(A_residual_diag, nrow = 1, ncol = 1)
    } else {
      A_residual <- matrix(nrow = 0, ncol = 0)
    }
  }

  A_big <- rbind(
    cbind(A[v_endogenous, , drop = FALSE], A_residual),
    matrix(0, nrow = nrow(A), ncol = nrow(A) + length(v_residual))
  )
  v_big <- c(vA, v_residual)
  dimnames(A_big) <- list(v_big, v_big)

  # Initialize S_big
  S_big <- matrix(0,
    nrow = length(v_big),
    ncol = length(v_big),
    dimnames = dimnames(A_big)
  )

  # Insert off-diagonal values of S into S_big
  S_big[
    v_source,
    v_source
  ] <- exo_cor[c(v_exogenous, v_endogenous),
    c(v_exogenous, v_endogenous),
    drop = FALSE
  ]
  # Insert diagonal values of S_big
  diag(S_big) <- c(
    rep(0, length(v_endogenous)),
    rep(1, length(v_exogenous) + length(v_residual))
  )


  # Compute big correlation matrix of all variables
  iA_big <- solve(diag(nrow(A_big)) - A_big)
  R_big <- iA_big %*% S_big %*% t(iA_big)

  R_xx <- R_big[v_observed_indicator, v_observed_indicator, drop = FALSE]
  R_xy <- R_big[v_observed_indicator, v_factor_score, drop = FALSE]


  # Factor and composite scores ----

  if (length(v_observed_indicator) > 0) {
    i_Rxx <- solve(R_xx)

    A_factor_score <- i_Rxx %*% R_xy

    colnames(A_factor_score) <- v_factor_score

    if (length(v_latent) > 0) {
      v_composite_score <- paste0(v_latent, "_Composite")
    } else {
      v_composite_score <- character(0)
    }


    # Matrix of which observed variables are summed to create composite scores for each latent variable
    A_composite <- matrix(0,
                          nrow =  length(v_observed_indicator),
                          ncol = length(v_latent),
                          dimnames = list(v_observed_indicator, v_latent))





    # Loadings that count toward composites: all of them, or only those
    # whose absolute value is at least composite_threshold
    pt_loadings <- pt[pt[, "op"] == "=~", ]
    if (!is.null(composite_threshold)) {
      pt_loadings <- pt_loadings[
        abs(pt_loadings$ustart) >= composite_threshold, ]
    }

    # Observed indicators of v, directly or through lower-order factors
    find_observed_indicators <- function(v) {
      indicators <- pt_loadings[pt_loadings$lhs == v, "rhs"]
      observed_indicators <- indicators[indicators %in% v_observed_indicator]
      latent_indicators <- indicators[indicators %in% v_latent]
      for (li in latent_indicators) {
        observed_indicators <- c(observed_indicators,
                                 find_observed_indicators(li))
      }
      unique(observed_indicators)
    }

    for (v in v_latent) {
      which_indicators <- find_observed_indicators(v)
      if (length(which_indicators) == 0) {
        stop(
          paste0(
            "No indicator of ", v, " has a loading of at least ",
            "composite_threshold = ", composite_threshold,
            ", so its composite score cannot be computed. ",
            "Lower composite_threshold."
          ),
          call. = FALSE
        )
      }
      A_composite[which_indicators, v] <- sign(R_big[which_indicators, v])
    }


    CM_composite <- t(A_composite) %*%
      R[v_observed_indicator,
        v_observed_indicator,
        drop = FALSE] %*%
      A_composite

    A_composite_w <- A_composite %*%
      diag(diag(CM_composite) ^ -0.5, nrow = nrow(CM_composite))

    colnames(A_composite_w) <- v_composite_score

    colnames(A_factor_score) <- v_FS

    # Factor weights
    fw <- cbind(A_factor_score, A_composite_w)
    W <- matrix(0,
      nrow = nrow(A_big),
      ncol = nrow(A_big) + ncol(fw),
      dimnames = list(
        rownames(A_big),
        c(rownames(A_big), colnames(fw))
      )
    )

    diag(W) <- 1

    W[rownames(fw), colnames(fw)] <- fw

    # Grand correlation matrix of all variables
    R_all <- stats::cov2cor(t(W) %*% R_big %*% W)


    v_order_all <- c(v_order, v_residual, v_FS, v_composite_score)

    R_all <- R_all[v_order_all, v_order_all]
  } else {
    R_all <- R_big
    A_factor_score <- NULL
    A_composite_w <- NULL
    v_FS <- character(0)
    v_composite_score <- character(0)
  }

  # Make complete lavaan model syntax
  lavaan_variances <- paste0(
    v_order,
    " ~~ ",
    diag(S[v_order, v_order]),
    " * ",
    v_order,
    collapse = "\n")

  # Factor Score Validity
  factor_score_validity <- diag(R_all[v_FS,
                                      v_factor_score,
                                      drop = FALSE])
  names(factor_score_validity) <- v_FS
  factor_score_se <- sqrt(1 - factor_score_validity ^ 2)

  # Composite Score Validity
  composite_score_validity <- diag(R_all[v_latent,
                                         v_composite_score,
                                         drop = FALSE])
  names(composite_score_validity) <- v_composite_score


  # Return list ----

  l_names <- list(
    v_observed = v_observed,
    v_latent = v_latent,
    v_latent_exogenous = v_latent_exogenous,
    v_latent_endogenous = v_latent_endogenous,
    v_observed_exogenous = v_observed_exogenous,
    v_observed_endogenous = v_observed_endogenous,
    v_observed_indicator = v_observed_indicator,
    v_disturbance = v_disturbance,
    v_error = v_error,
    v_residual = v_residual,
    v_factor_score = str_affix(v_latent, suffix = "_FS"),
    v_factor_score_disturbance = str_affix(v_disturbance, suffix = "_FS"),
    # Errors of observed variables that are not indicators have no factor
    # scores (they are not estimable from the indicators)
    v_factor_score_error = str_affix(v_error[!(v_error %in% v_error_y)],
                                     suffix = "_FS"),
    v_composite_score = v_composite_score
  )

  l <- list(
    RAM_matrices = list(
      A = A[v_order, v_order],
      S = S[v_order, v_order],
      filter_matrix = filter_matrix[v_order, v_order],
      iA = iA[v_order, v_order]
    ),
    Correlations = list(
      R = R[v_order, v_order],
      R_all = R_all
    ),
    Coefficients = list(
      factor_score = A_factor_score,
      factor_score_validity = factor_score_validity,
      factor_score_se = factor_score_se,
      composite_score = A_composite_w,
      composite_score_validity = composite_score_validity
    ),
    lavaan_models = list(
      model_without_variances = m,
      model_with_variances = paste0(m, "\n# Variances\n", lavaan_variances),
      model_free = fixed2free(m)
    ),
    v_names = l_names,
    iterations = iterations
  )

  class(l) <- c("simstandard", class(l))
  l
}

# Models given as syntax or as simstandard objects ----

#' Turn a model into a simstandard object
#'
#' @param m lavaan syntax, or the output of `sim_standardized_matrices()`
#' @param ... Arguments passed to `sim_standardized_matrices()`
#' @return A `simstandard` object
#' @noRd
as_simstandard <- function(m, ...) {
  if (inherits(m, "simstandard")) {
    if (...length() > 0) {
      warning(
        paste0("Arguments in ... are ignored because m is already the ",
               "output of sim_standardized_matrices(). Pass them to ",
               "sim_standardized_matrices() instead."),
        call. = FALSE
      )
    }
    return(m)
  }
  sim_standardized_matrices(m, ...)
}

# Names of generated variables ----

#' Affix a prefix and/or suffix to a vector, but not if the vector is empty
#'
#' @param prefix a vector
#' @param suffix a vector
#' @param ... arguments passed on to paste0
#' @noRd
str_affix <- function(x, prefix = "", suffix = "", ...) {
  # when ready to use R >= 4.0.1, use paste0 with recycle0 = TRUE
  if (length(x) == 0) return(character(0))
  paste0(prefix, x, suffix, ...)
}
