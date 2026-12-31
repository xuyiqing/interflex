# CRAN submission comments

## Submission

interflex 1.4.2, an update to interflex 1.4.1, which is currently on CRAN.

## Reason for this submission

This release corrects errors in reported results:

* standard errors of the average effect, for nonlinear outcome models and for
  the kernel estimator;
* delta-method standard errors of the kernel estimator's differences between
  moderator values, which were far too small, and its standard errors and
  intervals with instruments or fixed effects;
* clustered standard errors: a cluster variable given without `vcov.type` was
  ignored, and the kernel estimator never clustered its delta-method standard
  errors;
* the binning estimator's Wald test with fixed effects, which ignored
  `vcov.type`;
* uniform confidence bands based on few bootstrap draws;
* group effects and the effect curve of the causal forest estimator;
* group effects of the double machine learning and linear estimators;
* percentiles used by `inter.test(percentile = TRUE)`.

It also fixes several calls that stopped with an error, and updates the
citation to a book that has now been published. See the "interflex 1.4.2"
section of NEWS.md for the full list. No exported function gained or lost an
argument. When `cl` is given without `vcov.type`, `interflex()` now reports
clustered standard errors.

## Test environments

* local: macOS 27.2.1, aarch64-apple-darwin20, R 4.5.3 (checked 2026-12-30)
* Ubuntu 24.04.5 LTS, x86_64-pc-linux-gnu, R 4.6.2 (checked 2026-12-31)
* win-builder: Windows, R-devel (2026-12-27 r91164 ucrt) (checked 2026-12-30)

## R CMD check results

`R CMD check --as-cran`:

* macOS: 0 errors | 0 warnings | 1 note
* Ubuntu (with `--no-manual`): 0 errors | 0 warnings | 0 notes
* win-builder: 0 errors | 0 warnings | 0 notes (Status: OK)

The NOTE on macOS is "checking for future file timestamps ... unable to verify
current time": that machine could not reach the time servers. It is not about
the package.

On Ubuntu, 'mlr3extralearners' was not installed for the check. It appeared
only as informational text under "checking CRAN incoming feasibility", not as
a NOTE. The paragraph about it under "Notes for the reviewer" is kept, since
it may still surface as a NOTE on CRAN's own submission infrastructure.

The package's full test suite (158 tests; all but a few smoke tests are
skipped on CRAN with `skip_on_cran()`) also passes on macOS and Ubuntu with 0
failures. One test was skipped on both because it needs an optional data file,
and two more on Ubuntu because they need 'mlr3extralearners'.

## Reverse dependencies

None on CRAN.

## Notes for the reviewer

* The package Suggests 'mlr3extralearners', which is not on CRAN; it is
  declared via `Additional_repositories: https://mlr-org.r-universe.dev`
  and used only for optional double-machine-learning backends, guarded by
  `requireNamespace()`. This is unchanged from 1.4.0 and is expected to
  produce the standard "Suggests or Enhances not in mainstream
  repositories" NOTE.
