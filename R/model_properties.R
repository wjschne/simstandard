# Model properties ----

#' Return model-implied correlation matrix
#'
#' Function that takes a lavaan model with standardized parameters and
#' returns a model-implied correlation matrix
#' @export
#' @param m Structural model represented by lavaan syntax, or the output
#' of `sim_standardized_matrices()`
#' @param observed Include observed variables
#' @param latent Include latent variables
#' @param errors Include observed error and latent disturbances variables
#' @param factor_scores Include factor score variables
#' @param composites Include composite variables
#' @param ... Arguments passed to `sim_standardized_matrices()`. Ignored,
#' with a warning, if `m` is already its output.
#' @return A correlation matrix
#' @inherit sim_standardized_matrices references
#' @examples
#' # lavaan model
#' m = "Latent_1 =~ 0.8 * Ob_1 + 0.7 * Ob_2 + 0.4 * Ob_3"
#'
#' get_model_implied_correlations(m)
get_model_implied_correlations <- function(m,
                                           observed = TRUE,
                                           latent = FALSE,
                                           errors = FALSE,
                                           factor_scores = FALSE,
                                           composites = FALSE,
                                           ...) {
  fit <- as_simstandard(m, ...)

  # Variable names
  v_names <- character(0)

  # Observed Variable Names
  if (observed) v_names <- c(v_names, fit$v_names$v_observed)

  # Latent Variable Names
  if (latent) v_names <- c(v_names, fit$v_names$v_latent)

  # Error Variable Names
  if (errors) v_names <- c(v_names, fit$v_names$v_residual)

  # Factor-Score Variable Names
  if (factor_scores) v_names <- c(v_names, paste0(fit$v_names$v_latent, "_FS"))

  # Composite Variable Names
  if (composites) v_names <- c(v_names, fit$v_names$v_composite_score)

  # Return correlation matrix
  fit$Correlations$R_all[v_names, v_names]
}

#' Return factor score coefficients
#'
#' @param m Structural model represented by lavaan syntax, or the output
#' of `sim_standardized_matrices()`
#' @param latent Include latent variables.
#' @param errors Include observed error and latent disturbances variables.
#' @param ... Arguments passed to `sim_standardized_matrices()`. Ignored,
#' with a warning, if `m` is already its output.
#'
#' @return A matrix of factor score coefficients
#' @export
#'
#' @inherit sim_standardized_matrices references
#' @examples
#' m <- "
#' A =~ 0.5 * A1 + 0.8 * A2 + 0.8 * A3
#' B =~ 0.5 * B1 + 0.8 * B2 + 0.8 * B3
#' B ~ 0.5 * A
#' "
#' get_factor_score_coefficients(m)
get_factor_score_coefficients <- function(m,
                                          latent = TRUE,
                                          errors = FALSE,
                                          ...) {
  fit <- as_simstandard(m, ...)

  v_names <- factor_score_names(fit, latent = latent, errors = errors)

  fit$Coefficients$factor_score[, v_names, drop = FALSE]

}

#' Return factor score validity coefficients
#'
#' @param m Structural model represented by lavaan syntax, or the output
#' of `sim_standardized_matrices()`
#' @param latent Include latent variables.
#' @param errors Include observed error and latent disturbances variables.
#' @param ... Arguments passed to `sim_standardized_matrices()`. Ignored,
#' with a warning, if `m` is already its output.
#'
#' @return A matrix of validity coefficients
#' @export
#'
#' @inherit sim_standardized_matrices references
#' @examples
#' m <- "
#' A =~ 0.5 * A1 + 0.8 * A2 + 0.8 * A3
#' B =~ 0.5 * B1 + 0.8 * B2 + 0.8 * B3
#' B ~ 0.5 * A
#' "
#' get_factor_score_validity(m)
get_factor_score_validity <- function(m,
                                      latent = TRUE,
                                      errors = FALSE,
                                      ...) {
  fit <- as_simstandard(m, ...)

  v_names <- factor_score_names(fit, latent = latent, errors = errors)

  fit$Coefficients$factor_score_validity[v_names]
}

#' Return factor score validity coefficient standard errors
#'
#' @param m Structural model represented by lavaan syntax, or the output
#' of `sim_standardized_matrices()`
#' @param latent Include latent variables.
#' @param errors Include observed error and latent disturbances variables.
#' @param ... Arguments passed to `sim_standardized_matrices()`. Ignored,
#' with a warning, if `m` is already its output.
#'
#' @return A matrix of factor score standard errors
#' @export
#'
#' @inherit sim_standardized_matrices references
#' @examples
#' m <- "
#' A =~ 0.5 * A1 + 0.8 * A2 + 0.8 * A3
#' B =~ 0.5 * B1 + 0.8 * B2 + 0.8 * B3
#' B ~ 0.5 * A
#' "
#' get_factor_score_validity_se(m)
get_factor_score_validity_se <- function(m,
                                      latent = TRUE,
                                      errors = FALSE,
                                      ...) {
  fit <- as_simstandard(m, ...)

  v_names <- factor_score_names(fit, latent = latent, errors = errors)

  fit$Coefficients$factor_score_se[v_names]
}

#' Return model names
#'
#' @param m Structural model represented by lavaan syntax, or the output
#' of `sim_standardized_matrices()`
#' @param ... Arguments passed to `sim_standardized_matrices()`. Ignored,
#' with a warning, if `m` is already its output.
#'
#' @return A list of variable names
#' @export
#'
#' @examples
#' m <- "
#' A =~ 0.5 * A1 + 0.8 * A2 + 0.8 * A3
#' B =~ 0.5 * B1 + 0.8 * B2 + 0.8 * B3
#' B ~ 0.5 * A
#' "
#' get_model_names(m)
get_model_names <- function(m,
                            ...) {
  fit <- as_simstandard(m, ...)

  fit$v_names
}

# Names of factor scores ----

#' Names of factor scores in a simstandard object
#'
#' Errors of observed variables that are not indicators have no factor
#' scores, so they are left out.
#' @param fit A `simstandard` object
#' @param latent Include factor scores of latent variables
#' @param errors Include factor scores of disturbances and errors
#' @noRd
factor_score_names <- function(fit, latent = TRUE, errors = FALSE) {
  v_names <- character(0)
  if (latent) v_names <- c(v_names, fit$v_names$v_factor_score)
  if (errors) {
    v_names <- c(v_names,
                 fit$v_names$v_factor_score_disturbance,
                 fit$v_names$v_factor_score_error)
  }
  v_names
}
