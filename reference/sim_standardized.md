# Generates simulated data with standardized parameters.

This function takes a lavaan model with standardized parameters and
simulates latent scores, errors, disturbances, and observed scores.

## Usage

``` r
sim_standardized(
  m,
  n = 1000,
  observed = TRUE,
  latent = TRUE,
  errors = TRUE,
  factor_scores = FALSE,
  composites = FALSE,
  matrices = FALSE,
  ...
)
```

## Arguments

- m:

  Structural model represented by lavaan syntax, or the output of
  [`sim_standardized_matrices()`](https://wjschne.github.io/simstandard/reference/sim_standardized_matrices.md)

- n:

  Number of simulated cases

- observed:

  Include observed variables

- latent:

  Include latent variables

- errors:

  Include observed error and latent disturbances variables

- factor_scores:

  Include factor score variables

- composites:

  Include composite variables

- matrices:

  Include matrices as attribute of tibble

- ...:

  Arguments passed to
  [`sim_standardized_matrices()`](https://wjschne.github.io/simstandard/reference/sim_standardized_matrices.md).
  Ignored, with a warning, if `m` is already its output.

## Value

tibble with standardized data

## Details

This function supports the `~` operator for regressions, the `~~` for
covariances (but not variances), and the `=~` latent variable loadings.
It does not support intercepts (e.g,. `y ~ 1`), thresholds, scaling
factors, formative factors, or equality constraints.

## References

Schneider, W. J. (2013). What if we took our models seriously?
Estimating latent scores in individuals. *Journal of Psychoeducational
Assessment, 31*(2), 186–201.
[doi:10.1177/0734282913478046](https://doi.org/10.1177/0734282913478046)

## Examples

``` r
# Lavaan model
m = "Latent_1 =~ 0.8 * Ob_1 + 0.7 * Ob_2 + 0.4 * Ob_3"

# simulate 10 cases
sim_standardized(m, n = 10)
#> # A tibble: 10 × 7
#>        Ob_1     Ob_2     Ob_3 Latent_1  e_Ob_1  e_Ob_2  e_Ob_3
#>       <dbl>    <dbl>    <dbl>    <dbl>   <dbl>   <dbl>   <dbl>
#>  1 -1.76    -0.400   -0.0176   -1.35   -0.681   0.546   0.523 
#>  2  0.0703   1.55    -0.651     1.61   -1.22    0.422  -1.30  
#>  3 -0.00321  0.00812 -1.70     -1.38    1.10    0.977  -1.15  
#>  4 -0.0796   0.0568  -0.157    -0.0848 -0.0117  0.116  -0.123 
#>  5 -0.102    1.40    -0.408     0.302  -0.344   1.19   -0.529 
#>  6 -1.69    -1.85    -1.33     -1.83   -0.234  -0.576  -0.597 
#>  7  0.989    1.01     0.905     1.31   -0.0599  0.0924  0.381 
#>  8 -0.762   -0.194   -1.39      0.289  -0.993  -0.397  -1.50  
#>  9  2.41     1.53     0.180     1.30    1.38    0.623  -0.339 
#> 10  0.0537   0.356    0.00834   0.183  -0.0931  0.227  -0.0650
```
