# Changelog

## simstandard 0.7.0 *development version*

### Changes that can affect existing code

- `composite_threshold` in
  [`sim_standardized_matrices()`](https://wjschne.github.io/simstandard/reference/sim_standardized_matrices.md)
  (and in the functions that pass `...` to it) now works. It was
  documented since 0.3.0 but ignored, so every indicator counted toward
  composite scores whatever its loading. Indicators whose absolute
  loading is below the threshold are now left out. For a higher-order
  factor the threshold applies at each level, so an observed variable
  counts only if its own loading and the loadings of the factors above
  it all meet the threshold. A threshold that leaves a factor with no
  indicators is an error. To get the old composites, leave
  `composite_threshold` as `NULL`.
- [`add_factor_scores()`](https://wjschne.github.io/simstandard/reference/add_factor_scores.md)
  and
  [`add_composite_scores()`](https://wjschne.github.io/simstandard/reference/add_composite_scores.md)
  return data in the class of `d`: a tibble stays a tibble and a matrix
  stays a matrix. Before, they always returned a data.frame. Other data
  frames (including grouped tibbles and data.tables) give a data.frame,
  as before. To get a data.frame, wrap the call in
  [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html).
- In
  [`add_factor_scores()`](https://wjschne.github.io/simstandard/reference/add_factor_scores.md),
  `ci` replaces `CI` and `p`: `ci = .95` adds a 95% interval around each
  factor score, and `ci = NULL` (the default) adds none. `CI` and `p`
  still work but give a deprecation warning; `CI = TRUE, p = .9` is now
  `ci = .9`. Code that passed `p` by position (sixth argument) must name
  it.
- In the output of
  [`get_model_names()`](https://wjschne.github.io/simstandard/reference/get_model_names.md)
  and in `v_names` of
  [`sim_standardized_matrices()`](https://wjschne.github.io/simstandard/reference/sim_standardized_matrices.md),
  the vectors `v_error`, `v_disturbance`, and `v_residual` are named by
  the variable each residual belongs to (e.g., `c(A1 = "e_A1")`).
  Before, they had no names. Code that compares them with
  [`identical()`](https://rdrr.io/r/base/identical.html) or
  `expect_equal()` may need
  [`unname()`](https://rdrr.io/r/base/unname.html).

### Other improvements

- Changed Depends field from R (\>= 3.4.0) to R (\>= 3.5.0) because of
  dependency on mvtnorm package.
- [`fixed2free()`](https://wjschne.github.io/simstandard/reference/fixed2free.md)
  and
  [`matrix2lavaan()`](https://wjschne.github.io/simstandard/reference/matrix2lavaan.md)
  are written in base R, so simstandard no longer needs dplyr, tidyr,
  purrr, or rlang. Before, the core functions failed if dplyr and tidyr
  (listed only in Suggests) were not installed. The syntax they return
  is unchanged.
- [`matrix2lavaan()`](https://wjschne.github.io/simstandard/reference/matrix2lavaan.md)
  accepts an ordered factor of variable names in the first column.
- [`sim_standardized()`](https://wjschne.github.io/simstandard/reference/sim_standardized.md),
  [`model_complete()`](https://wjschne.github.io/simstandard/reference/model_complete.md),
  [`add_factor_scores()`](https://wjschne.github.io/simstandard/reference/add_factor_scores.md),
  and
  [`add_composite_scores()`](https://wjschne.github.io/simstandard/reference/add_composite_scores.md)
  accept the output of
  [`sim_standardized_matrices()`](https://wjschne.github.io/simstandard/reference/sim_standardized_matrices.md)
  as well as lavaan syntax, as the `get_*()` functions already did, so a
  model’s matrices can be computed once and reused. Arguments in `...`
  are ignored, with a warning, when `m` is already that output.
- [`model_complete()`](https://wjschne.github.io/simstandard/reference/model_complete.md)
  gains `...`, passed to
  [`sim_standardized_matrices()`](https://wjschne.github.io/simstandard/reference/sim_standardized_matrices.md)
  (e.g., `max_iterations`).
- Help pages cite Schneider (2013) for the methods,
  [`lav2ram()`](https://wjschne.github.io/simstandard/reference/lav2ram.md)
  has an example, and code formatting in help pages now renders (it
  showed backticks before).
- Error and warning messages no longer start with the internal call that
  raised them.
- The tutorial vignette is built with Quarto.

### Bug fixes

- Fixed bug in how composite score indicators are assigned for
  higher-order factors. Previous code did not distinguish between
  indicator paths and regression paths.
- [`get_factor_score_coefficients()`](https://wjschne.github.io/simstandard/reference/get_factor_score_coefficients.md),
  [`get_factor_score_validity()`](https://wjschne.github.io/simstandard/reference/get_factor_score_validity.md),
  and
  [`get_factor_score_validity_se()`](https://wjschne.github.io/simstandard/reference/get_factor_score_validity_se.md)
  with `errors = TRUE` no longer fail (or return `NA`) when the model
  has an observed outcome that is not an indicator (e.g.,
  `y ~ 0.5 * A`). Such errors have no factor scores, so they are left
  out, and
  [`get_model_names()`](https://wjschne.github.io/simstandard/reference/get_model_names.md)
  no longer lists them in `v_factor_score_error`.
- [`fixed2free()`](https://wjschne.github.io/simstandard/reference/fixed2free.md)
  no longer gives a tidyselect deprecation warning or a
  [`summarise()`](https://dplyr.tidyverse.org/reference/summarise.html)
  grouping message.
- With two or more factors and two or more cases, the confidence
  intervals from
  [`add_factor_scores()`](https://wjschne.github.io/simstandard/reference/add_factor_scores.md)
  used the wrong factor’s standard error in some rows (the vector of
  standard errors was recycled down the rows instead of across the
  columns). Each factor score now uses its own standard error.
- [`matrix2lavaan()`](https://wjschne.github.io/simstandard/reference/matrix2lavaan.md)
  leaves out a part whose coefficients are all 0. Before, it wrote
  invalid syntax such as `" =~ "`.

## simstandard 0.6.3 *2021-05-07*

CRAN release: 2021-05-07

- Added `get_factor_score_validity_se` function to return factor score
  standard errors.
- Added `get_model_names` function to return a list of model variable
  names.

## simstandard 0.6.2 *2021-01-21*

CRAN release: 2021-01-21

- Added `get_factor_score_coefficients` function to return factor score
  coefficients
- Added `get_factor_score_validity` function to return factor score
  validity coefficients
- Added `v_factor_score_disturbance` and `v_factor_score_residual` to
  `v_names` list returned by `sim_standardized_matrices`.
- The `v_factor_score` list now only returns factor score names
  associated with the latent variables.

## simstandard 0.6.1 *2020-12-22*

- Can specify a mean and standard deviation in the
  `add_composite_scores` and `add_factor_scores` functions.
- The `add_factor_scores` function now appends `_FS` to the factor score
  names.

## simstandard 0.6.0 *2020-11-25*

CRAN release: 2020-11-25

- Added `get_model_implied_correlations` function, which returns the
  model-implied correlation matrix of observed variables, latent
  variables, error terms, factor scores, and composite variables.

## simstandard 0.5.0 *2020-10-22*

CRAN release: 2020-10-22

- Added `composite_score_validity` to list returned by
  `sim_standardized_matrices`
- Added `add_composite_scores` function to add composite scores to new
  data.

## simstandard 0.4.0 *2019-01-08*

- Fixed bug that prevents computation of composite scores of third-order
  and fourth-order latent variables.

## simstandard 0.3.0 *2019-01-07*

CRAN release: 2019-01-07

- Added the `matrix2lavaan` function to provide a convenient method of
  creating lavaan syntax from matrices.
- Added the `lav2ram` function to extract standardized RAM matrices from
  a lavaan object.
- The `sim_standardized_matrices` function has a new argument,
  `composite_threshold`. If this argument is specified, variables with
  loadings below the threshold are not used as indicators of the
  composite scores.
- Removed the semPlot package from suggests list

## simstandard 0.2.1 *2018-11-09*

- Fixed the method of finding indicators for composite variables. A
  composite now is only created from direct indicators unless the latent
  variable is a higher-order factor with no direct indicators.

## simstandard 0.2.0 *2018-11-08*

CRAN release: 2018-11-08

- Added the `fixed2free` function, which takes a `lavaan` syntax model
  with fixed parameters and returns a `lavaan` syntax model in which all
  parameters are free.
- Added the `model_complete` function, which takes a `lavaan` syntax
  model with standardized loadings, structure coefficients, and
  covariances, and returns a `lavaan` syntax model with all standardized
  coefficients, including standardized variances.
- Added the `add_factor_scores` function, which adds predicted factor
  scores to a data.frame.

## simstandard 0.1.0 *2018-10-06*

CRAN release: 2018-10-16

- Initial release
