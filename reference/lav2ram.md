# Extract standardized RAM matrices from a lavaan object

Extract standardized RAM matrices from a lavaan object

## Usage

``` r
lav2ram(fit)
```

## Arguments

- fit:

  An object of class lavaan

## Value

list of RAM matrices A (asymmetric paths), S (symmetric paths), and F
(filter matrix)

## Examples

``` r
m <- "
A =~ 0.7 * A1 + 0.8 * A2 + 0.9 * A3
B =~ 0.7 * B1 + 0.8 * B2 + 0.9 * B3
B ~ 0.6 * A
"
# Simulate data, then fit the same model with free parameters
set.seed(1)
d <- sim_standardized(m, n = 500, latent = FALSE, errors = FALSE)
fit <- lavaan::sem(fixed2free(m), data = d)

# Standardized RAM matrices of the fitted model
lav2ram(fit)
#> $A
#>            B         A A1 A2 A3 B1 B2 B3
#> B  0.0000000 0.6246712  0  0  0  0  0  0
#> A  0.0000000 0.0000000  0  0  0  0  0  0
#> A1 0.0000000 0.7119289  0  0  0  0  0  0
#> A2 0.0000000 0.8131456  0  0  0  0  0  0
#> A3 0.0000000 0.9055952  0  0  0  0  0  0
#> B1 0.7196859 0.0000000  0  0  0  0  0  0
#> B2 0.8008601 0.0000000  0  0  0  0  0  0
#> B3 0.8987827 0.0000000  0  0  0  0  0  0
#> 
#> $S
#>            B A        A1        A2        A3        B1        B2        B3
#> B  0.6097859 0 0.0000000 0.0000000 0.0000000 0.0000000 0.0000000 0.0000000
#> A  0.0000000 1 0.0000000 0.0000000 0.0000000 0.0000000 0.0000000 0.0000000
#> A1 0.0000000 0 0.4931573 0.0000000 0.0000000 0.0000000 0.0000000 0.0000000
#> A2 0.0000000 0 0.0000000 0.3387943 0.0000000 0.0000000 0.0000000 0.0000000
#> A3 0.0000000 0 0.0000000 0.0000000 0.1798973 0.0000000 0.0000000 0.0000000
#> B1 0.0000000 0 0.0000000 0.0000000 0.0000000 0.4820522 0.0000000 0.0000000
#> B2 0.0000000 0 0.0000000 0.0000000 0.0000000 0.0000000 0.3586231 0.0000000
#> B3 0.0000000 0 0.0000000 0.0000000 0.0000000 0.0000000 0.0000000 0.1921897
#> 
#> $F
#>    B A A1 A2 A3 B1 B2 B3
#> A1 0 0  1  0  0  0  0  0
#> A2 0 0  0  1  0  0  0  0
#> A3 0 0  0  0  1  0  0  0
#> B1 0 0  0  0  0  1  0  0
#> B2 0 0  0  0  0  0  1  0
#> B3 0 0  0  0  0  0  0  1
#> 
```
