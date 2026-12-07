## Submission

simstandard 0.7.0 is an update of 0.6.3 (on CRAN since 2021-05-07). It fixes
bugs, drops dplyr, tidyr, purrr, and rlang as dependencies, deprecates two
arguments of `add_factor_scores()` (they still work, with a warning), and
moves the tutorial vignette to Quarto. See NEWS.md.

## Test environments

- Local: Windows 11, R 4.6.2
- GitHub Actions: macOS (release), Windows (release), Ubuntu (devel, release,
  oldrel-1). TODO: confirm Windows passes after the workflow fix that
  installs the package before building the Quarto vignette.
- win-builder: TODO (devel and release)
- R-hub: TODO

## R CMD check results

0 errors | 0 warnings | 0 notes

## Reverse dependencies

There are four reverse dependencies: FCO, ggdiagram, kfa, and unusualprofile.

- FCO calls `fixed2free()`, whose output is unchanged (tested against the
  previous version on 21 models and coefficient tables).
- unusualprofile calls `sim_standardized()` and the `Correlations$R_all`
  element of `sim_standardized_matrices()`, neither of which changed.
- ggdiagram uses simstandard only in a pkgdown article.
- kfa: TODO (no use of simstandard found in its code; confirm with a
  reverse-dependency check).
