# RAM matrices of fitted lavaan models ----

#' Extract standardized RAM matrices from a lavaan object
#'
#' @export
#' @param fit An object of class lavaan
#' @return list of RAM matrices A (asymmetric paths),
#' S (symmetric paths), and F (filter matrix)
#' @examples
#' m <- "
#' A =~ 0.7 * A1 + 0.8 * A2 + 0.9 * A3
#' B =~ 0.7 * B1 + 0.8 * B2 + 0.9 * B3
#' B ~ 0.6 * A
#' "
#' # Simulate data, then fit the same model with free parameters
#' set.seed(1)
#' d <- sim_standardized(m, n = 500, latent = FALSE, errors = FALSE)
#' fit <- lavaan::sem(fixed2free(m), data = d)
#'
#' # Standardized RAM matrices of the fitted model
#' lav2ram(fit)
lav2ram <- function(fit) {
  pt <- lavaan::standardizedSolution(fit)
  pt$id <- seq_len(nrow(pt))
  v_all <- unique(c(pt$lhs, pt$rhs))
  v_latent <- unique(pt$lhs[pt$op == "=~"])
  v_observed <- v_all[!(v_all %in% v_latent)]

  k <- length(v_all)
  A <- matrix(0, nrow = k, ncol = k, dimnames = list(v_all, v_all))
  S <- matrix(0, nrow = k, ncol = k, dimnames = list(v_all, v_all))
  F_matrix <- A
  diag(F_matrix) <- 1
  F_matrix <- F_matrix[v_observed, ]

  # Assign loadings to A
  for (i in pt[pt[, "op"] == "=~", "id"]) {
    A[pt$rhs[i], pt$lhs[i]] <- pt$est.std[i]
  }

  # Assign regressions to A
  for (i in pt[pt[, "op"] == "~", "id"]) {
    A[pt$lhs[i], pt$rhs[i]] <- pt$est.std[i]
  }

  # Assign correlations to exo_cor

  for (i in pt[(pt[, "op"] == "~~"), "id"]) {
    S[pt$lhs[i], pt$rhs[i]] <- pt$est.std[i]
    S[pt$rhs[i], pt$lhs[i]] <- pt$est.std[i]
  }

  list(A = A, S = S, F = F_matrix)

}
