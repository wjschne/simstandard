# simstandard Development Priorities

Working checklist for simstandard development. Check items off (`- [x]`) as they are finished, and add new items under the right section. Keep finished items in place until the next release, then move them to the **Done** section (and to NEWS.md).

Last reviewed: 2026-12-06

## Before the next CRAN release (0.7.0)

- [x] (done 2026-12-06: 0.6.3 is on CRAN, published 2021-05-07; 0.6.4 was never released; tagged `v0.6.3` at 92fc401 (local, not pushed); `CRAN-RELEASE` deleted) Confirm the version on CRAN and the last submission (NEWS.md ends at 0.6.3, `CRAN-RELEASE` refers to the 2021-05-07 submission, and `cran-comments.md` reports a check of 0.6.4). Delete `CRAN-RELEASE` once the 0.6.x release is tagged; `devtools::submit_cran()` now writes `CRAN-SUBMISSION`.
- [x] (done 2026-12-05; NEWS entry for the named vectors added 2026-12-06) Commit the work in progress: the `DESCRIPTION` reformatting, the named residual vectors and solver comments in `R/main.R`, and the move of the tutorial from `.Rmd` to `.qmd`. The named vectors change what `get_model_names()` returns (its vectors now have names), so add a NEWS entry.
- [x] Fix the bugs below marked *release blocker* (done 2026-12-05).
- [x] (done 2026-12-05: both functions rewritten in base R with identical output; purrr and rlang dropped from Imports too) Resolve CONVENTIONS open inconsistency 1 (`dplyr` and `tidyr` used in package code but listed in Suggests). `R CMD check` with only hard dependencies installed would fail.
- [x] (done 2026-12-05: `R CMD check --as-cran` clean locally, vignette rebuilt; Quarto set up in the R-CMD-check and pkgdown workflows) Finish the Quarto vignette: set `VignetteBuilder: quarto` and add `quarto` to Suggests (the engine is `quarto::html` but `DESCRIPTION` still says `knitr`); add `^vignettes/.*_files$` and the rendered `vignettes/simstandard_tutorial.html` to `.Rbuildignore`; check that `ModelFigure*` images still render.
- [x] (done 2026-12-06: deleted; not used by the Quarto vignette or the pkgdown workflow) Decide whether `fixdocs.R` (PNG-to-SVG renaming for pkgdown) is still needed with the Quarto vignette; it has a bug (`seq_len(newsrc)` should be `seq_along(newsrc)`). Delete it if not.
- [x] Review `dev/CONVENTIONS.md` against the code, and decide or fix its open inconsistencies (every release). Drafted 2026-12-05 with 14 open; all resolved by 2026-12-06 (5 and 14 accepted as exceptions).
- [x] (done 2026-12-06: wording fixed in `DESCRIPTION` and `CITATION.cff`; `R (>= 3.5.0)` holds, since mvtnorm needs it and the code uses `...length()` and `isFALSE()`; `CITATION.cff` dependencies updated by hand, cffr not installed) Update `DESCRIPTION`: "standardized loading" should be "standardized loadings"; run `devtools::document()` to update `RoxygenNote`; check that `R (>= 3.5.0)` still matches the dependencies.
- [x] (done 2026-12-06; set the date in the heading at submission) NEWS.md: entries for everything since 0.6.3, under the NEWS-1 headings.
- [x] (done 2026-12-06, R 4.6.2 on Windows 11, with the PDF manual) Run `R CMD check --as-cran` locally with 0 errors, 0 warnings, and 0 notes.
- [ ] Run `devtools::check_win_devel()` and the rhub checks (`.github/workflows/rhub.yaml`).
- [x] Run `spelling::spell_check_package()` and `urlchecker::url_check()`. (done 2026-12-06: no typos, words added to `inst/WORDLIST`; all 10 URLs correct)
- [x] Rebuild the README and the pkgdown site (the workflow deploys it). (README rebuilt 2026-12-06; pkgdown deploys on push)
- [ ] Rewrite `cran-comments.md` (it lists R 4.0.3 and Travis CI). Drafted 2026-12-06; fill in the TODOs (win-builder, R-hub, kfa) before submitting.
- [x] (done 2026-12-07: all five R-CMD-check jobs pass, Windows included, on 23d5108) Fix CI: R-CMD-check failed on Windows (the Quarto vignette's R session couldn't find the package) and test-coverage failed at the Codecov upload (no token). Windows fixed in the workflows 2026-12-06; Codecov dropped 2026-12-06 to match the other packages (workflow, `codecov.yml`, badge, and `covr` in Suggests removed; check coverage locally with `covr::package_coverage()`).
- [ ] Before building the tarball to submit, install the development version (`devtools::install()`). Quarto's R session loads the installed simstandard, so an older installed version ends up in the built vignette.
- [ ] Run a reverse-dependency check (FCO, ggdiagram, kfa, unusualprofile), e.g. with revdepcheck.
- [ ] Push the `v0.6.3` tag, and tag `v0.7.0` once CRAN accepts it.

## Bugs

- [x] *Release blocker.* (done 2026-12-05: applied to direct loadings at each level; a threshold that leaves a factor with no indicators is an error; tests in `test-composite-threshold.R`) `composite_threshold` in `sim_standardized_matrices()` is documented but never used: with `composite_threshold = 0.3`, an indicator loading 0.1 is still in the composite (checked 2026-12-05). Apply it in the `A_composite` loop (absolute loading, per MOD and the help text), and decide how it applies to indicators of higher-order factors. The existing test only checks `expect_silent()`; add a value test.
- [x] *Release blocker.* (done 2026-12-05: `v_factor_score_error` now omits errors of non-indicators, and the `get_factor_score_*()` functions build names with the internal `factor_score_names()`; tests in `test-factor-score-errors.R`) `errors = TRUE` fails in `get_factor_score_coefficients()` ("subscript out of bounds") and returns `NA` in `get_factor_score_validity()` and `get_factor_score_validity_se()` when the model has an observed endogenous variable that is not an indicator (e.g., `y ~ 0.5 * A`): those functions ask for `e_y_FS`, which is never computed. `get_model_names()$v_factor_score_error` lists the same missing names. Build the names from the columns that exist, or compute the missing ones.
- [x] (done 2026-12-05, with the `composite_threshold` fix) `find_observed_indicators()` tested `length(latent_indicators > 0)`; it works by accident. Should be `length(latent_indicators) > 0`.
- [x] (found and fixed 2026-12-05; tests in `test-add-scores.R`) With two or more factors and cases, `add_factor_scores()` confidence intervals recycled the vector of standard errors down the rows, so some rows used another factor's *SE*. Now `sweep()` applies each factor's *SE* to its own column.
- [ ] The convergence error in `sim_standardized_matrices()` finds the offending variables with `diag(S) == 0.00000001`, so it names none when the loop stops for another reason (e.g., `max_iterations = 0`). Report the variables whose implied variance is not 1.
- [x] `fixed2free()` used `.data$` inside `tidyr::unite()` (deprecated in tidyselect 1.2) and could print a `summarise()` grouping message (done 2026-12-05; rewritten in base R).

## Code and API consistency

From the open inconsistencies in `dev/CONVENTIONS.md`.

- [x] One internal helper that turns `m` into a `simstandard` object (ARG-3), used by every function that takes a model (CONVENTIONS 2; done 2026-12-05: `as_simstandard()`).
- [x] Decide on `CI`/`p` vs. `ci` in `add_factor_scores()` (CONVENTIONS 4; decided and done 2026-12-05: `ci`, with `CI` and `p` deprecated per ARG-5).
- [x] Decide whether `add_*()` keep the class of `d` (CONVENTIONS 6; decided and done 2026-12-05: tibble and matrix kept, other data frames give a data.frame).
- [ ] Remove the deprecated `CI` and `p` arguments of `add_factor_scores()` in the release after 0.7.0 (ARG-5).
- [x] `inherits()` for class checks (CONVENTIONS 7; done 2026-12-05).
- [ ] Decide on cli for errors and warnings, as in apa7. It would add an Import. (CONVENTIONS 12 was resolved on 2026-12-05 with `call. = FALSE` throughout, so this is now optional.)
- [x] Replace `tidyr::gather()` (superseded) in `matrix2lavaan()`, or rewrite it in base R with `fixed2free()` (done 2026-12-05, base R).
- [ ] Decide whether to keep re-exporting `%>%` (and the `magrittr` Import) or use the native pipe internally and require R >= 4.1. Dropping the re-export would break users who rely on `simstandard::"%>%"`, so it needs a NEWS entry.
- [ ] `str_affix()` can become `paste0(..., recycle0 = TRUE)` if R >= 4.0.1 is required.
- [x] Split `R/main.R` by topic (CONVENTIONS 13), after the bug fixes, in a commit that changes nothing else (done 2026-12-06: ca67df8, listed in `.git-blame-ignore-revs`).

## Tests

- [x] Split `tests/testthat/testthat.R` into `test-*.R` files and give tests unique names (CONVENTIONS 10; done 2026-12-05).
- [x] (done 2026-12-05, CONVENTIONS 11) Value tests: implied correlations equal products of paths; residual variances make every variance 1; factor score validity matches a closed form for a one-factor model; simulated correlations are close to `R` for large `n` with a seed; `add_factor_scores()` CI bounds equal the score ± *z* × *SE* × `sigma`.
- [ ] Tests for single-variable cases that rely on `drop = FALSE` (RET-4): one indicator, one latent variable, a model with only observed variables.
- [ ] Tests for each warning and error message by text (TEST-2), including the plural forms. (Every message is matched by text since 2026-12-05; the plural forms are not tested yet.)

## Documentation

- [x] Examples without `library(simstandard)`, and an example for `lav2ram()` (CONVENTIONS 8; done 2026-12-05).
- [x] `@references` to Schneider (2013) (CONVENTIONS 9; done 2026-12-05). Roxygen markdown turned on at the same time.
- [ ] Typos: "e.g,." (twice), "varibles", "matricx", "alternataly", "with as the first column".
- [ ] `sim_standardized_matrices()` and `lav2ram()`: describe the returned list element by element.
- [ ] Group the pkgdown reference index in `_pkgdown.yml` (simulation; scores; model syntax; model properties).
- [ ] Decide whether to move `README.Rmd` to `README.qmd`, as in apa7.
- [ ] `matrix2lavaan()` pads its output with blank lines when a part is missing (e.g., `"\nY ~ 0.5 * X\n"` for a structural model alone). lavaan ignores them, but the output would read better without them. Changing it changes the returned string, so it needs a NEWS entry.

## Ideas / backlog

- [ ] Means and intercepts (`y ~ 1`) so that simulated data can have a metric other than *z*-scores without rescaling afterward.
- [ ] Ordinal indicators through thresholds (`|`).
- [ ] Accept a fitted `lavaan` object in `sim_standardized()` (simulate from its standardized solution, via `lav2ram()`).
- [ ] A `print()` method for `simstandard` objects that summarizes the model instead of printing every matrix.
- [ ] A `seed` argument, or document `set.seed()` in the examples, for reproducible simulations.

<!-- New ideas go here until they get a priority -->

## Done

<!-- Move finished items here at release time -->

### 0.6.3 (on CRAN, 2021-05)

- [x] `get_factor_score_validity_se()` and `get_model_names()` (see NEWS.md)
