# Return factor score validity coefficients

Return factor score validity coefficients

## Usage

``` r
get_factor_score_validity(m, latent = TRUE, errors = FALSE, ...)
```

## Arguments

- m:

  Structural model represented by lavaan syntax, or the output of
  [`sim_standardized_matrices()`](https://wjschne.github.io/simstandard/reference/sim_standardized_matrices.md)

- latent:

  Include latent variables.

- errors:

  Include observed error and latent disturbances variables.

- ...:

  Arguments passed to
  [`sim_standardized_matrices()`](https://wjschne.github.io/simstandard/reference/sim_standardized_matrices.md).
  Ignored, with a warning, if `m` is already its output.

## Value

A matrix of validity coefficients

## References

Schneider, W. J. (2013). What if we took our models seriously?
Estimating latent scores in individuals. *Journal of Psychoeducational
Assessment, 31*(2), 186–201.
[doi:10.1177/0734282913478046](https://doi.org/10.1177/0734282913478046)

## Examples

``` r
m <- "
A =~ 0.5 * A1 + 0.8 * A2 + 0.8 * A3
B =~ 0.5 * B1 + 0.8 * B2 + 0.8 * B3
B ~ 0.5 * A
"
get_factor_score_validity(m)
#>      A_FS      B_FS 
#> 0.8974064 0.8974064 
```
