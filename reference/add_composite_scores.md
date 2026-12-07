# For each latent variable in a structural model, add a composite score to observed data.

For each latent variable in a structural model, add a composite score to
observed data.

## Usage

``` r
add_composite_scores(
  d,
  m,
  mu = 0,
  sigma = 1,
  names_suffix = "_Composite",
  keep_observed_scores = TRUE,
  ...
)
```

## Arguments

- d:

  A data.frame, tibble, or matrix with observed data in standardized
  form (i.e, z-scores)

- m:

  Structural model represented by lavaan syntax, or the output of
  [`sim_standardized_matrices()`](https://wjschne.github.io/simstandard/reference/sim_standardized_matrices.md)

- mu:

  Score means. Composite scores will also have this mean. Defaults to 0.

- sigma:

  Score standard deviations. Composite scores will also have this
  standard deviation. Defaults to 1.

- names_suffix:

  A character string added to each composite score name

- keep_observed_scores:

  The observed scores are returned along with the composite scores.

- ...:

  Arguments passed to
  [`sim_standardized_matrices()`](https://wjschne.github.io/simstandard/reference/sim_standardized_matrices.md).
  Ignored, with a warning, if `m` is already its output.

## Value

Observed data and composite scores, as a tibble if `d` is a tibble, a
matrix if `d` is a matrix, and a data.frame otherwise

## References

Schneider, W. J. (2013). What if we took our models seriously?
Estimating latent scores in individuals. *Journal of Psychoeducational
Assessment, 31*(2), 186–201.
[doi:10.1177/0734282913478046](https://doi.org/10.1177/0734282913478046)

## Examples

``` r
# lavaan model
m = "
X =~ 0.9 * X1 + 0.8 * X2 + 0.7 * X3
"

# Make data.frame for two cases
d <- data.frame(
  X1 = c(1.2, -1.2),
  X2 = c(1.5, -1.8),
  X3 = c(1.8, -1.1))

# Compute composite scores for two cases
add_composite_scores(d, m)
#>     X1   X2   X3 X_Composite
#> 1  1.2  1.5  1.8    1.723139
#> 2 -1.2 -1.8 -1.1   -1.569971
```
