# simstandard Conventions

The rules simstandard follows, so that new functions look and behave like
the existing ones. Each rule has an ID (e.g., ARG-2) that commits, NEWS
entries, and reviews can refer to.

**Keeping this document current**

* A change that sets or changes a convention updates this file in the same
  commit.
* Rules marked *Checked* are enforced by tests. Others rely on review.
  Prefer adding a check over adding prose.
* Before each CRAN release, review this file against the code (see
  `dev/priorities.md`).
* Known departures from a rule are listed under [Open
  inconsistencies](#open-inconsistencies) until they are fixed or accepted
  as exceptions.

## New-function checklist

For a new exported function:

- [ ] Arguments follow [ARG](#arguments): first argument, shared names, defaults
- [ ] Accepts lavaan syntax or a `simstandard` object where it takes a model ([ARG-3](#arguments))
- [ ] Generated variable names follow [MOD-4](#models-and-generated-variables)
- [ ] Return value follows [RET](#return-values)
- [ ] Help page: description, every argument with its default, `@return`, examples that run ([DOC](#documentation))
- [ ] Listed in `_pkgdown.yml` (once the reference index is grouped) and in the tutorial vignette if users need it
- [ ] Placed under a descriptive heading in its file ([CODE-4](#code))
- [ ] Tests, including each warning and error message and at least one numerical check ([TEST](#tests))
- [ ] NEWS entry ([NEWS](#news))

---

## Arguments

**ARG-1: The first argument names what the function takes.**
`m` for a model (lavaan syntax as a single string, or a `simstandard`
object; see ARG-3); `d` for a data frame of observed scores; `fit` for a
fitted `lavaan` object. Functions that add columns to data (`add_*()`)
take `d` first and `m` second, so they work in a pipe.
*Why:* the name tells users what to pipe in.
*Exception:* `matrix2lavaan()` builds a model rather than taking one, so
its arguments name the parts it builds from (`measurement_model`,
`structural_model`, `covariances`).

**ARG-2: The same idea has the same name, and the same default, everywhere.**

| Idea | Name | Default |
|---|---|---|
| Model | `m` | none |
| Data frame of observed scores | `d` | none |
| Number of simulated cases | `n` | `1000` |
| Include observed variables | `observed` | `TRUE` |
| Include latent variables | `latent` | `TRUE` in `sim_standardized()` and the `get_factor_score_*()` functions; `FALSE` in `get_model_implied_correlations()` |
| Include errors and disturbances | `errors` | `TRUE` in `sim_standardized()`; `FALSE` elsewhere |
| Include factor scores | `factor_scores` | `FALSE` |
| Include composite scores | `composites` | `FALSE` |
| Mean and *SD* of the observed scores' metric | `mu`, `sigma` | `0`, `1` |
| Confidence level of an interval (`NULL` for none; `TRUE` means `.95`), checked by `check_ci()` | `ci` | `NULL` in `add_factor_scores()` (intervals are opt-in) |
| Text appended to new score names | `names_suffix` | `"_FS"` or `"_Composite"` (MOD-4) |
| Return the observed scores with the new scores | `keep_observed_scores` | `TRUE` |
| Iterations before `sim_standardized_matrices()` gives up | `max_iterations` | `100` |
| Smallest loading counted as a composite indicator | `composite_threshold` | `NULL` (all loadings) |

The include switches (`observed`, `latent`, `errors`, `factor_scores`,
`composites`) mean the same thing wherever they appear. Their defaults
differ on purpose: a simulated data set shows the whole model, while a
correlation matrix or coefficient table shows only what is usually
reported.

**ARG-3: A function that takes a model accepts lavaan syntax or the output
of `sim_standardized_matrices()`**, through the internal `as_simstandard()`
(which warns that `...` is ignored when `m` is already a `simstandard`
object), so the matrices are computed once and reused. *Why:* the solver iterates, and users often call several `get_*()`
functions on one model.

**ARG-4: `...` passes arguments to `sim_standardized_matrices()`**, and the
help page says so with the function name in backticks.

**ARG-5: A renamed argument keeps working for at least one release**,
placed after `...` (so that it must be named) and documented as
deprecated. Using it gives a warning that names the replacement, and its
value is translated to the new argument. *Why:* 0.7.0 replaced `CI` and
`p` with `ci`.

## Models and generated variables

**MOD-1: Supported lavaan syntax is `=~` (loadings), `~` (regressions),
and `~~` (covariances between different variables).** Unsupported syntax
is an error that names the problem, never silently ignored. Variances
(`x ~~ x`) and formative factors (`<~`) are errors now; intercepts,
thresholds, scaling factors, and equality constraints are listed in the
Details of each help page as unsupported. *Checked* (variances, `<~`).

**MOD-2: Every variable has a variance of 1.** Variances of residuals are
solved for, never set by the user (MOD-1).

**MOD-3: Unset parameters are 0, with a warning that lists them in lavaan
syntax.** Standardized values outside −1 to 1 get a warning that lists
them. Each warning lists every offending parameter, one per line, with a
singular or plural lead sentence. *Checked.*

**MOD-4: Generated variables are named from the variable they belong to.**

| Variable | Name |
|---|---|
| Error of an observed endogenous variable `x` | `e_x` |
| Disturbance of a latent endogenous variable `X` | `d_X` |
| Factor score of `X` | `X_FS` |
| Composite score of `X` | `X_Composite` |
| Lower and upper confidence bounds of a score `S` | `S_LB`, `S_UB` |

Internal name vectors of residuals (`v_error`, `v_disturbance`,
`v_error_y`) are named by the variable they belong to, so that
`v_error["x"]` is `"e_x"`. Prefixes and suffixes are added with
`str_affix()`, which returns `character(0)` for empty input.

**MOD-5: Variables are ordered observed, latent, residuals (disturbances,
then errors), factor scores, composite scores**, in matrices and data
frames alike. Within each group, the order is the order of first
appearance in the model syntax.

## Return values

**RET-1: Each kind of function returns one kind of object.**

| Function | Returns |
|---|---|
| `sim_standardized()` | tibble |
| `add_factor_scores()`, `add_composite_scores()` | the class of `d`, through `like_d()`: tibble for a tibble, matrix for a matrix, data.frame otherwise (grouped tibbles and data.tables give a tibble and a data.frame) |
| `sim_standardized_matrices()` | list of class `simstandard` |
| `get_model_implied_correlations()`, `get_factor_score_coefficients()` | matrix with dimnames |
| `get_factor_score_validity()`, `get_factor_score_validity_se()` | named numeric vector |
| `get_model_names()` | named list of character vectors |
| `fixed2free()`, `model_complete()`, `matrix2lavaan()` | one string of lavaan syntax, lines separated by `"\n"` |
| `lav2ram()` | list of matrices `A`, `S`, and `F` |

**RET-2: The structure of a `simstandard` object is public.** Its elements
(`RAM_matrices`, `Correlations`, `Coefficients`, `lavaan_models`,
`v_names`, `iterations`) and their sub-elements are used in user code and
the tutorial. Add elements freely; renaming or removing one is a breaking
change that needs a NEWS entry under NEWS-1's first heading.

**RET-3: Class checks use `inherits()`**, not `"x" %in% class(x)`.

**RET-4: Matrices are subset with `drop = FALSE`** wherever a model can
have a single variable of a kind (one indicator, one latent variable, one
residual).

## Documentation

**DOC-1: Every argument is documented** with its accepted values and
default.

**DOC-2: The title says what the function does; the description adds a
sentence or two.** Anything with several steps, or a list of supported and
unsupported syntax (MOD-1), goes in Details.

**DOC-3: Every exported function has examples that run**, using models
with realistic standardized values. Examples call simstandard functions
without `library(simstandard)` and call other packages with `pkg::fun()`,
guarded with `requireNamespace()` for Suggests.

**DOC-4: Non-ASCII characters are written as `\u` escapes in R code.**
Roxygen comments may contain UTF-8.

**DOC-5: The method is cited.** Help pages for functions that compute
factor scores, composite scores, or the standardized solution cite
Schneider (2013) <doi:10.1177/0734282913478046> under `@references`,
written once in `sim_standardized_matrices()` and pulled in elsewhere with
`@inherit sim_standardized_matrices references`.

**DOC-6: The tutorial vignette and help pages agree.** When the vignette
shows a function's arguments or output, a change to them updates the
vignette in the same commit.

## Tests

**TEST-1: Tests live in `tests/testthat/test-<topic>.R`**, one file per
exported function or close family (e.g., `test-factor-scores.R`).

**TEST-2: Each warning and error message has a test that matches its
text**, and each argument has a test.

**TEST-3: Tests check values, not just silence.** A test of a computation
compares the result with a value known from the model (e.g., the
model-implied correlation of two indicators is the product of their
loadings), not only `expect_silent()`. Simulation tests set a seed with
`withr::local_seed()` or `set.seed()` and use a tolerance suited to `n`.

**TEST-4: Suggested packages are skipped when missing**
(`skip_if_not_installed()`).

**TEST-5: Check cadence.** Targeted tests after each change; the full
`R CMD check --as-cran` before a push or a CRAN submission.

## Code

**CODE-1:** tidyverse style, roxygen2 with markdown.

**CODE-2: Errors, warnings, and messages** use `stop()`, `warning()`, and
`message()` with `call. = FALSE` (`message()` has no `call.`), and say what is wrong and how to fix it,
listing the offending parameters in lavaan syntax (MOD-3). (Whether to
move to cli, as apa7 did, is an open decision; see `dev/priorities.md`.)

**CODE-3: Packages used in package code are in Imports**, called with
`pkg::fun()`. Packages used only in examples, tests, and the vignette are
in Suggests. Package code uses base R where it is short to write (matrix
algebra, reshaping and pasting syntax), so that Imports stay at lavaan,
mvtnorm, tibble, stats, and magrittr (for the `%>%` re-export).

**CODE-4: Each file in `R/` is organized under descriptive headings**,
written as RStudio sections (`# Heading ----`). A heading names what its
functions do (e.g., `# Factor and composite scores ----`), not the kind of
function. Exported functions come first, followed by the internal
functions they use. Files are split by topic:

| File | Contents |
|---|---|
| `R/sim_standardized_matrices.R` | The solver, `as_simstandard()`, and `str_affix()` |
| `R/sim_standardized.R` | Simulated data |
| `R/scores.R` | `add_*()` and their helpers |
| `R/model_properties.R` | `get_*()` and `factor_score_names()` |
| `R/syntax.R` | `fixed2free()`, `model_complete()`, `matrix2lavaan()`, and their helpers |
| `R/lav2ram.R` | `lav2ram()` |

A commit that only moves or reformats code changes nothing else, and its
full hash goes in `.git-blame-ignore-revs` in the next commit. The ignore
list skips such commits only for lines that stay in the same file; for
code moved to another file (as from `R/main.R`), use `git blame -C -C`,
which follows lines across files to the commit that wrote them.

**CODE-5: Internal functions are documented with `@noRd`** (or
`@keywords internal` when a help page is wanted) and are not exported.

## NEWS

**NEWS-1:** Entries for a version go under these headings, in this order,
leaving out empty ones: "Changes that can affect existing code", "New
functions", "Other improvements", "Bug fixes".
*Exception:* entries for versions before 0.7.0 are flat lists and stay as
they are.

**NEWS-2:** An entry says what changed, what happened before, and how to
get the old behavior if it changed.

---

## Open inconsistencies

Each needs a decision: fix it, or record it as an exception to the rule.
Found while drafting this document on 2026-12-05.

Resolved on 2026-12-05: 1 (`fixed2free()` and `matrix2lavaan()` rewritten
in base R, with output pinned by `tests/testthat/test-syntax.R`; dplyr and
tidyr stay in Suggests for the vignette, and purrr and rlang left Imports),
4 (`ci` replaces `CI` and `p`, recorded under ARG-2; deprecation recorded
as ARG-5), 6 (`add_*()` return the class of `d`, recorded under RET-1),
2 (every function that takes a model uses `as_simstandard()`), 3 (`...`
documented as passed to `sim_standardized_matrices()` everywhere), and 7
(`inherits()` everywhere, through `as_simstandard()`).

Resolved on 2026-12-05: 8 (no `library()` calls in examples; `lav2ram()`
has an example), 9 (Schneider, 2013, under `@references` in
`sim_standardized_matrices()` and inherited by the functions that use its
solution), and 12 (`call. = FALSE` on every error and warning; cli stays
an open question in `dev/priorities.md`). Found and fixed while doing 9:
roxygen markdown was off (CODE-1), so backticks showed literally in help
pages; `Roxygen: list(markdown = TRUE)` is now in `DESCRIPTION`.

Resolved on 2026-12-05: 10 (`tests/testthat/testthat.R` split into
`test-*.R` files by topic, with unique test names) and 11 (every
`expect_silent()` replaced by checks of values derived from the model;
line coverage 98.2% to 99.6%).

Resolved on 2026-12-06: 13 (`R/main.R` split into six files by topic in
ca67df8, which moves code only; listed in `.git-blame-ignore-revs`; the
files are listed under CODE-4), 5 (accepted as an exception under ARG-1:
`matrix2lavaan()` builds a model rather than taking one), and 14 (accepted
as an exception under NEWS-1: entries before 0.7.0 stay flat lists).

No inconsistencies are open. Add new departures to this table:

| # | Rule | Departure | Suggested resolution |
|---|---|---|---|
