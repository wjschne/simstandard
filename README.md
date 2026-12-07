
<!-- README.md is generated from README.Rmd. Please edit that file -->

# simstandard <a href="https://wjschne.github.io/simstandard/"><img src="man/figures/logo.png" align="right" height="120" /></a>

<!-- badges: start -->

[![R-CMD-check](https://github.com/wjschne/simstandard/workflows/R-CMD-check/badge.svg)](https://github.com/wjschne/simstandard/actions)
[![CRAN
status](https://www.r-pkg.org/badges/version/simstandard)](https://CRAN.R-project.org/package=simstandard)
[![Lifecycle:
stable](https://img.shields.io/badge/lifecycle-stable-brightgreen.svg)](https://lifecycle.r-lib.org/articles/stages.html#stable)
[![Codecov test
coverage](https://codecov.io/gh/wjschne/simstandard/branch/main/graph/badge.svg)](https://app.codecov.io/gh/wjschne/simstandard?branch=main)
[![R-CMD-check](https://github.com/wjschne/simstandard/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/wjschne/simstandard/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

Sometimes you have a structural model with standardized path
coefficients, structural coefficients, and correlations, but you do not
know the error and disturbance variances. The purpose of `simstandard`
is to calculate these variances and then simulate multivariate normal
data based on your model.

## Installation

You can either install simstandard from CRAN or install the development
version of simstandard from github.

### Option 1: Install the most recent stable release from CRAN

You can install simstandard from CRAN by running this code:

``` r
install.packages("simstandard")
```

### Option 2: Install the development version from GitHub

To install the development version of simstandard, you need to check if
the remotes packages is installed. If not, run this:

``` r
install.packages("remotes")
```

Once you are sure you have the remotes package installed, you can
install the development version of simstandard from GitHub by running
this code:

``` r
remotes::install_github("wjschne/simstandard")
```

## Example

The `simstandard` package uses [lavaan
syntax](https://lavaan.ugent.be/tutorial/syntax1.html) to specify
models.

``` r
library(simstandard)
model <- "
A =~ 0.5 * A1 + 0.8 * A2
B =~ 0.6 * B1 + 0.7 * B2
B ~ 0.8 * A
C ~~ 0.5 * A
"
data <- sim_standardized(m = model, n = 500)

knitr::kable(head(data), digits = 2)
```

|    A1 |    A2 |    B1 |    B2 |     C |     A |     B |  e_A1 |  e_A2 |  e_B1 |  e_B2 |   d_B |
|------:|------:|------:|------:|------:|------:|------:|------:|------:|------:|------:|------:|
| -0.02 |  0.07 |  0.09 |  1.05 |  0.54 |  1.08 |  0.71 | -0.56 | -0.79 | -0.34 |  0.55 | -0.15 |
| -1.31 | -1.77 | -1.15 | -0.57 |  0.65 | -1.42 | -1.86 | -0.60 | -0.64 | -0.03 |  0.73 | -0.73 |
| -0.71 | -1.46 | -1.43 | -1.02 | -1.35 | -1.19 | -1.33 | -0.11 | -0.51 | -0.63 | -0.09 | -0.38 |
| -1.62 | -1.09 | -0.79 | -0.39 | -0.26 | -1.02 | -1.37 | -1.11 | -0.27 |  0.03 |  0.57 | -0.56 |
| -0.26 | -1.09 | -1.50 | -1.18 | -0.77 | -1.25 | -0.55 |  0.36 | -0.09 | -1.17 | -0.80 |  0.45 |
|  0.87 |  0.18 | -0.84 | -0.16 |  0.08 | -0.64 | -0.85 |  1.18 |  0.70 | -0.33 |  0.43 | -0.33 |

See more in the [tutorial for this
package](https://wjschne.github.io/simstandard//articles/simstandard_tutorial.html).
