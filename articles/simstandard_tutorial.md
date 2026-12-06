# Using the simstandard package

## Purpose of simstandard

In [Figure 1](#fig-model), you can see a hypothetical structural model
with its standardized loadings and path coefficients.

![](ModelFigure.png)

Figure 1: Structural model with standardized coefficients and variances
not yet computed

Suppose you need to simulate multivariate normal data based on this
model, but you do not know the error variances and the latent
disturbance variances needed to make your model produce standardized
data. It is often difficult to find such values algebraically, and
instead they must be found iteratively.

The simstandard package finds the standardized variances and creates
standardized multivariate normal data using [lavaan
syntax](https://lavaan.ugent.be/tutorial/syntax1.html). It can also
create latent variable scores, error terms, disturbance terms, estimated
factor scores, and equally weighted composite scores for each latent
variable.

## Generate Model-Based Multivariate Data

``` r

library(simstandard)
library(lavaan)
library(knitr)
library(dplyr)
library(ggplot2)
library(tibble)
library(tidyr)

# lavaan syntax for model
m <- "
A =~ 0.7 * A1 + 0.8 * A2 + 0.9 * A3 + 0.3 * B1
B =~ 0.7 * B1 + 0.8 * B2 + 0.9 * B3
B ~ 0.6 * A
"

# Simulate data
d <- sim_standardized(m, n = 100000)

# Display First 6 rows
d
#> # A tibble: 100,000 × 15
#>         A1     A2        A3     B1     B2     B3       A      B   e_A1   e_A2
#>      <dbl>  <dbl>     <dbl>  <dbl>  <dbl>  <dbl>   <dbl>  <dbl>  <dbl>  <dbl>
#>  1  1.51    0.884  1.03      2.38   3.58   2.87   1.31    2.79   0.595 -0.166
#>  2  1.57    0.587  0.514     0.334  0.509  1.12   1.05    0.678  0.834 -0.256
#>  3 -0.498   0.589  0.762     0.363 -0.313  0.705  0.0385  0.175 -0.525  0.558
#>  4 -0.269  -0.941 -0.763    -0.288  0.217 -0.683 -0.856  -0.458  0.330 -0.256
#>  5 -0.0163 -0.814  0.447    -0.226  0.723  0.203  1.04   -0.266 -0.747 -1.65 
#>  6 -1.44   -0.192 -0.795    -1.13  -0.441 -0.822 -0.966  -0.671 -0.765  0.581
#>  7  1.85    0.503  0.613     0.715  0.713  1.22   1.54    0.651  0.776 -0.727
#>  8 -0.683  -0.796  0.000360 -0.430 -0.866 -0.400  0.123  -0.596 -0.769 -0.894
#>  9  1.34    0.894  1.09      1.26   0.696  0.788  1.30    1.23   0.429 -0.148
#> 10 -2.38   -0.988 -2.04     -2.02  -2.66  -2.48  -1.56   -2.78  -1.29   0.263
#> # ℹ 99,990 more rows
#> # ℹ 5 more variables: e_A3 <dbl>, e_B1 <dbl>, e_B2 <dbl>, e_B3 <dbl>, d_B <dbl>
```

Let’s make a function to display correlations and covariance matrices:

``` r

ggcor <- function(d) {
  as.data.frame(d) |>
    tibble::rownames_to_column("rowname") |>
    tidyr::pivot_longer(-rowname, names_to = "colname", values_to = "r") |>
    dplyr::mutate(rowname = forcats::fct_inorder(rowname) |>
                    forcats::fct_rev()) |>
    dplyr::mutate(colname = factor(colname,
                                   levels = rev(levels(rowname)))) |>
    ggplot(aes(colname, rowname, fill = r)) +
    geom_tile(color = "gray90") +
    geom_text(
      aes(
        label = formatC(r, digits = 2, format = "f") |>
          stringr::str_replace_all("0\\.", ".") |>
          stringr::str_replace_all("1.00", "1")
      ),
      color = "white",
      fontface = "bold",
      family = "serif"
    ) +
    scale_fill_gradient2(
      NULL,
      na.value = "gray20",
      limits = c(-1.01, 1.01),
      high = "#7b3294",
      low = "#008837"
    ) +
    coord_equal() +
    scale_x_discrete(NULL, position = "top") +
    scale_y_discrete(NULL) +
    theme_light(base_family = "serif", base_size = 14)
}
```

Because the data are standardized, the covariance matrix of the observed
and latent variables should be nearly identical to a correlation matrix.
The error and disturbance terms are not standardized.

``` r

cov(d) |>
  ggcor()
```

![](simstandard_tutorial_files/figure-html/fig-modelcov-1.png)

Figure 2: Model implied covariances

To return only the observed variables

``` r

d <- sim_standardized(m,
                      n = 100000,
                      latent = FALSE,
                      errors = FALSE)
# Display First 6 rows
d
#> # A tibble: 100,000 × 6
#>        A1     A2      A3     B1      B2      B3
#>     <dbl>  <dbl>   <dbl>  <dbl>   <dbl>   <dbl>
#>  1  1.61   1.15   2.06    0.903 -0.0472 -0.0756
#>  2  1.46   1.50   0.684   0.125 -0.483   0.339 
#>  3 -0.891 -1.19  -1.22   -0.517  0.396  -0.725 
#>  4  0.133 -1.55  -0.787  -1.00  -0.171  -1.18  
#>  5 -0.929 -1.64  -0.964  -1.23  -1.51   -1.01  
#>  6 -0.434 -0.242 -0.0973 -0.869 -0.781  -1.21  
#>  7  1.03   1.46   1.08    0.287 -0.382   1.13  
#>  8  0.276 -0.284 -0.432   0.129 -1.06   -0.408 
#>  9 -0.360 -0.630 -1.24   -1.20   0.955   0.343 
#> 10  0.578  0.501 -0.885  -0.861 -2.66   -1.37  
#> # ℹ 99,990 more rows
```

## Inspecting model matrices

You can inspect the matrices that simstandard uses to create the data by
calling `simstandardized_matrices`.

``` r

matrices <- sim_standardized_matrices(m)
```

The A matrix contains all the asymmetric path coefficients (i.e., the
loadings and the structural coefficients). These coefficients are
specified in the lavaan model syntax.

``` r

matrices$RAM_matrices$A |>
  ggcor()
```

![](simstandard_tutorial_files/figure-html/fig-Amatrix-1.png)

Figure 3: Asymmetric paths

The S matrix contains all the symmetric path coefficients (i.e., the
variances and correlations of the observed and latent variables). For
endogenous variables, the variances and correlations refer to the
variance and correlations of the variable’s associated error or
disturbance term. In this case, A is the only endogenous variable, and
thus its variance on the diagonal of the S matrix is 1.

``` r

matrices$RAM_matrices$S |>
  ggcor()
```

![](simstandard_tutorial_files/figure-html/fig-Smatrix-1.png)

Figure 4: Symmetric paths

Thus, we can use these results to insert the missing values from the
path diagram in [Figure 1](#fig-model).

![](ModelFigureComplete.png)

Figure 5: Structural model with standardized coefficients and variances

## Estimated Factor Scores

If you want to estimate factor scores using the regression method (i.e.,
Thurstone’s method), set `factor_scores` to `TRUE`. All scores ending in
*FS* are factor score estimates.

``` r

m <- "
A =~ 0.9 * A1 + 0.8 * A2 + 0.7 * A3
"
sim_standardized(m,
                 n = 100000,
                 factor_scores = TRUE) |>
  head()
#> # A tibble: 6 × 8
#>       A1     A2     A3      A   e_A1   e_A2   e_A3    A_FS
#>    <dbl>  <dbl>  <dbl>  <dbl>  <dbl>  <dbl>  <dbl>   <dbl>
#> 1 -1.02  -1.24  -0.436 -1.95   0.736  0.323  0.932 -1.02  
#> 2  0.383 -0.728  0.806  0.664 -0.214 -1.26   0.341  0.163 
#> 3  0.398  1.44  -0.328  0.641 -0.179  0.932 -0.777  0.580 
#> 4 -1.34  -0.895 -1.76  -2.26   0.694  0.914 -0.179 -1.34  
#> 5 -0.751  0.203 -0.665 -0.626 -0.187  0.705 -0.227 -0.502 
#> 6 -0.211  0.764 -0.395 -0.370  0.122  1.06  -0.136  0.0196
```

### Adding factor scores to new data

Suppose you have some new data and wish to add estimated factor scores
to it. The `add_factor_scores` function will take your data and return
your data with the estimated factors added to it.

``` r

d <- tibble::tribble(
  ~A1,  ~A2,  ~A3,
   2L,  2.5,  1.3,
  -1L, -1.5, -2.1
  )

add_factor_scores(d, m)
#> # A tibble: 2 × 4
#>      A1    A2    A3  A_FS
#>   <int> <dbl> <dbl> <dbl>
#> 1     2   2.5   1.3  2.10
#> 2    -1  -1.5  -2.1 -1.37
```

## Composite Scores

If you want to calculate equally-weighted composite scores based on the
indicators of each latent variable, set \`composites = TRUE’.

``` r

m <- "
A =~ 0.9 * A1 + 0.8 * A2 + 0.7 * A3
"
sim_standardized(
  m,
  n = 100000,
  composites = TRUE
  ) |>
  head()
#> # A tibble: 6 × 8
#>        A1     A2     A3       A    e_A1   e_A2    e_A3 A_Composite
#>     <dbl>  <dbl>  <dbl>   <dbl>   <dbl>  <dbl>   <dbl>       <dbl>
#> 1  0.0243  0.612 -0.497 -0.0600  0.0783  0.660 -0.455       0.0533
#> 2 -0.454  -0.739 -1.63  -1.12    0.550   0.155 -0.844      -1.08  
#> 3  0.367   0.953  1.27   0.206   0.182   0.789  1.13        0.993 
#> 4  0.530   0.114  1.23   0.466   0.110  -0.259  0.904       0.718 
#> 5 -1.22   -0.545 -0.112 -0.487  -0.784  -0.155  0.229      -0.720 
#> 6 -2.08   -1.13  -1.75  -2.39    0.0732  0.786 -0.0724     -1.90
```

Composite scores with equal weights can also be added to new data:

``` r

add_composite_scores(d, m)
#> # A tibble: 2 × 4
#>      A1    A2    A3 A_Composite
#>   <int> <dbl> <dbl>       <dbl>
#> 1     2   2.5   1.3        2.22
#> 2    -1  -1.5  -2.1       -1.76
```

## Return lavaan syntax with all parameters set free

Suppose that we want to verify that the data generated by the
`sim_standardized` function is correct. We will need an analogous model,
but with all the fixed parameters set free. We could manually remove the
fixed parameter values, but with large models the process is tedious and
introduces a risk of error. The `fixed2free` function painlessly removes
the fixed parameters values from the model.

``` r

# lavaan syntax for model
m <- "
A =~ 0.7 * A1 + 0.8 * A2 + 0.9 * A3 + 0.3 * B1
B =~ 0.7 * B1 + 0.8 * B2 + 0.9 * B3
B ~ 0.6 * A
"
# Make model m free
m_free <- fixed2free(m)
# Display model m_free
cat(m_free)
#> B ~ A
#> A =~ A1 + A2 + A3 + B1
#> B =~ B1 + B2 + B3
```

Now let’s use lavaan to see if the observed data in `d` conform to the
model in `m_free`.

``` r

# Set the random number generator for reproducible results
set.seed(12)
# Generate data based on model m
d <- sim_standardized(
  m,
  n = 100000,
  latent = FALSE,
  errors = FALSE)

# Evaluate the fit of model m_free on data d
library(lavaan)
lav_results <- sem(
  model = m_free,
  data = d)

# Display summary of model
summary(
  lav_results,
  standardized = TRUE,
  fit.measures = TRUE)
#> lavaan 0.7-3 ended normally after 27 iterations
#> 
#>   Estimator                                         ML
#>   Optimization method                           NLMINB
#>   Number of model parameters                        14
#> 
#>   Number of observations                        100000
#> 
#> Model Test User Model:
#>                                                       
#>   Test statistic                                 7.493
#>   Degrees of freedom                                 7
#>   P-value (Chi-square)                           0.379
#>                                                       
#>   Browne's residual (NT model-based) test             
#>   Test statistic                                 7.494
#>   Degrees of freedom                                 7
#>   P-value (Chi-square)                           0.379
#> 
#> Model Test Baseline Model:
#> 
#>   Test statistic                            371352.125
#>   Degrees of freedom                                15
#>   P-value                                        0.000
#> 
#> User Model versus Baseline Model:
#> 
#>   Comparative Fit Index (CFI)                    1.000
#>   Tucker-Lewis Index (TLI)                       1.000
#> 
#> Loglikelihood and Information Criteria:
#> 
#>   Loglikelihood user model (H0)            -666610.982
#>   Loglikelihood unrestricted model (H1)    -666607.236
#>                                                       
#>   Akaike (AIC)                             1333249.965
#>   Bayesian (BIC)                           1333383.146
#>   Sample-size adjusted Bayesian (SABIC)    1333338.653
#> 
#> Root Mean Square Error of Approximation:
#> 
#>   RMSEA                                          0.001
#>   90 Percent confidence interval - lower         0.000
#>   90 Percent confidence interval - upper         0.004
#>   P-value H_0: RMSEA <= 0.050                    1.000
#>   P-value H_0: RMSEA >= 0.080                    0.000
#> 
#> Standardized Root Mean Square Residual:
#> 
#>   SRMR                                           0.001
#> 
#> Goodness of Fit Index:
#> 
#>   Goodness of Fit Index (GFI)                    1.000
#>   90 Percent confidence interval - lower         1.000
#>   90 Percent confidence interval - upper         1.000
#> 
#> Parameter Estimates:
#> 
#>   Standard errors                             Standard
#>   Information                                 Expected
#>   Information saturated (h1) model          Structured
#> 
#> Latent Variables:
#>                    Estimate  Std.Err  z-value  P(>|z|)   Std.lv  Std.all
#>   A =~                                                                  
#>     A1                1.000                               0.703    0.703
#>     A2                1.142    0.005  231.116    0.000    0.803    0.800
#>     A3                1.284    0.005  247.676    0.000    0.903    0.901
#>     B1                0.427    0.004  114.547    0.000    0.300    0.300
#>   B =~                                                                  
#>     B1                1.000                               0.701    0.700
#>     B2                1.139    0.005  238.139    0.000    0.798    0.798
#>     B3                1.288    0.005  247.366    0.000    0.902    0.901
#> 
#> Regressions:
#>                    Estimate  Std.Err  z-value  P(>|z|)   Std.lv  Std.all
#>   B ~                                                                   
#>     A                 0.597    0.004  141.196    0.000    0.599    0.599
#> 
#> Variances:
#>                    Estimate  Std.Err  z-value  P(>|z|)   Std.lv  Std.all
#>    .A1                0.507    0.003  194.579    0.000    0.507    0.506
#>    .A2                0.362    0.002  165.904    0.000    0.362    0.359
#>    .A3                0.188    0.002   97.276    0.000    0.188    0.188
#>    .B1                0.170    0.001  130.982    0.000    0.170    0.169
#>    .B2                0.362    0.002  178.775    0.000    0.362    0.362
#>    .B3                0.189    0.002  106.863    0.000    0.189    0.189
#>     A                 0.495    0.004  121.519    0.000    1.000    1.000
#>    .B                 0.315    0.003  124.248    0.000    0.641    0.641

# Extract RAM paths
ram <- lav2ram(lav_results)
```

``` r

ggcor(ram$A)
```

![](simstandard_tutorial_files/figure-html/fig-rama-1.png)

Figure 6: Display asymmetric paths (i.e., single-headed arrows for
loadings and structure coefficients)

``` r

ggcor(ram$S )
```

![](simstandard_tutorial_files/figure-html/fig-rams-1.png)

Figure 7: Display symmetric paths (i.e., curved double-headed arrows
exogenous variances, error variances, disturbance variances, and any
covariances among these)

As can be seen, all the fit measures indicate a near-perfect fit, and
the parameter estimates are within rounding error of the fixed
parameters in model `m`.

## Return lavaan syntax for a model with standardized variances specified

Although the `simstandardized` function will generate data for you, you
might want to use a function from a different package instead, such as
[`lavaan::simulateData`](https://rdrr.io/pkg/lavaan/man/simulateData.html)
or `simsem::sim`. In this case, you can use the `model_complete`
function to output the lavaan syntax for a standardized model with all
standardized variances specified.

``` r

# Specify model
m <- "
A =~ 0.7 * A1 + 0.8 * A2 + 0.9 * A3 + 0.3 * B1
B =~ 0.7 * B1 + 0.8 * B2 + 0.9 * B3
B ~ 0.6 * A
"
m_complete <- model_complete(m)
# Display complete model
cat(m_complete)
#> 
#> A =~ 0.7 * A1 + 0.8 * A2 + 0.9 * A3 + 0.3 * B1
#> B =~ 0.7 * B1 + 0.8 * B2 + 0.9 * B3
#> B ~ 0.6 * A
#> 
#> # Variances
#> A1 ~~ 0.51 * A1
#> A2 ~~ 0.36 * A2
#> A3 ~~ 0.19 * A3
#> B1 ~~ 0.168 * B1
#> B2 ~~ 0.36 * B2
#> B3 ~~ 0.19 * B3
#> A ~~ 1 * A
#> B ~~ 0.64 * B
```

## Return lavaan syntax from matrices

Suppose that a research article provides model coefficients in a table.
We could spend time creating lavaan syntax by hand, but such work can be
tedious. The `matrix2lavaan` function can help save time when the models
are already specified in matrix form.

### The measurement model

The measurement model can be specified with a matrix in which the column
names are latent variables and the row names are indicator variables.

Here we have three latent variables, Vocabulary, Working Memory
Capacity, and Reading, each defined by three indicator variables.

``` r

m_meas <- matrix(c(
  .8, 0, 0,  # VC1
  .9, 0, 0,  # VC2
  .7, 0, 0,  # VC3
  0, .6, 0,  # WM1
  0, .7, 0,  # WM2
  0, .8, 0,  # WM3
  0, 0, .9,  # RD1
  0, 0, .7,  # RD2
  0, 0, .8), # RD3
  nrow = 9,
  byrow = TRUE,
  dimnames = list(
    c("VC1", "VC2", "VC3",
      "WM1", "WM2", "WM3",
      "RD1", "RD2", "RD3"),
    c("Vocabulary", "WorkingMemory", "Reading")
  ))
```

### The structural model

The structural model can be specified with a matrix in which the
predictors are the column names and the criterion variables are the row
names.

Here we have Vocabulary and Working Memory Capacity predicting Reading
Scores.

``` r

m_struct <- matrix(c(0.4, 0.3),
                   ncol = 2,
                   dimnames = list("Reading",
                                   c("Vocabulary", "WorkingMemory")))
```

This could have been a 3 by 3 matrix with zeroes (which are ignored).

``` r

m_struct <- matrix(c(0,   0,   0,  # Vocabulary
                     0,   0,   0,  # WorkingMemory
                     0.4, 0.3, 0), # Reading
                   nrow = 3,
                   byrow = TRUE)
rownames(m_struct) <- c("Vocabulary", "WorkingMemory", "Reading")
colnames(m_struct) <- c("Vocabulary", "WorkingMemory", "Reading")
```

### Covariances

The variances and covariances must be specified as a symmetric matrix,
though variables can be omitted.

Here we specify that the latent variables Vocabulary and Working Memory
Capacity are correlated.

``` r

m_cov <- matrix(c(1,   0.5,
                  0.5, 1),
                nrow = 2,
                dimnames = list(
                  c("Vocabulary", "WorkingMemory"),
                  c("Vocabulary", "WorkingMemory")
                ))
```

### Using the `matrix2lavaan` function

The `matrix2lavaan` function takes arguments for the measurement model,
structural model, and covariances. Any of the three matrices can be
omitted.

``` r

model <- matrix2lavaan(measurement_model = m_meas,
                       structural_model = m_struct,
                       covariances = m_cov)
cat(model)
#> Vocabulary =~ 0.8 * VC1 + 0.9 * VC2 + 0.7 * VC3
#> WorkingMemory =~ 0.6 * WM1 + 0.7 * WM2 + 0.8 * WM3
#> Reading =~ 0.9 * RD1 + 0.7 * RD2 + 0.8 * RD3
#> Reading ~ 0.4 * Vocabulary + 0.3 * WorkingMemory
#> Vocabulary ~~ 0.5 * WorkingMemory
```

### Specifying models with data.frames instead of matrices

As an alternative, the `matrix2lavaan` function can take data.frames (or
tibbles) with either rownames or the first column as a character vector.

``` r

# A tibble with indicator variables listed in the first column
m_meas <- tibble::tribble(
     ~Test, ~Vocabulary, ~WorkingMemory, ~Reading,
     "VC1",         0.8,              0,        0,
     "VC2",         0.9,              0,        0,
     "VC3",         0.7,              0,        0,
     "WM1",           0,            0.6,        0,
     "WM2",           0,            0.7,        0,
     "WM3",           0,            0.8,        0,
     "RD1",           0,              0,      0.9,
     "RD2",           0,              0,      0.7,
     "RD3",           0,              0,      0.8)

# A data.frame with criterion variable specified as a row name
m_struct <- data.frame(Vocabulary = 0.4,
                       WorkingMemory = 0.3,
                       row.names = "Reading")

# A data.frame with variable names specified as row names
m_cov <- data.frame(Vocabulary = c(1, 0.5),
                    WorkingMemory = c(0.5, 1))
rownames(m_cov) <- c("Vocabulary", "WorkingMemory")


model <- matrix2lavaan(measurement_model = m_meas,
                       structural_model = m_struct,
                       covariances = m_cov)
```

## Return model-implied correlation matrices

After specifying a standardized model with lavaan syntax, we can extract
a model-implied correlation matrix. By default, we extract just the
correlations among the observed variables
([Figure 8](#fig-modelimpliedcor)).

``` r

get_model_implied_correlations(m) |>
  ggcor()
```

![](simstandard_tutorial_files/figure-html/fig-modelimpliedcor-1.png)

Figure 8: Model-implied correlations among observed variables

It is possible to extract the model-implied correlations among the
observed variables, latent variables, error terms, factor scores, and
composite variables. For example, in
[Figure 9](#fig-modelimpliedcorlatent), we extract correlations among
the observed and latent variables.

``` r

get_model_implied_correlations(
  m,
  latent = TRUE) |>
  ggcor()
```

![](simstandard_tutorial_files/figure-html/fig-modelimpliedcorlatent-1.png)

Figure 9: Model-implied correlations among observed and latent variables
