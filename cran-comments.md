# CRAN submission comments

## Submission

interflex 1.4.2, an update to interflex 1.4.1, which is currently on CRAN.

## Reason for this submission

This release corrects errors in reported results:

* standard errors of the average effect, for nonlinear outcome models and for
  the kernel estimator;
* uniform confidence bands based on few bootstrap draws;
* group effects and the effect curve of the causal forest estimator;
* group effects of the double machine learning and linear estimators;
* percentiles used by `inter.test(percentile = TRUE)`.

It also fixes several calls that stopped with an error, and updates the
citation to a book that has now been published. See the "interflex 1.4.2"
section of NEWS.md for the full list. No exported function's arguments or
return structure changed.

## Test environments

* local: macOS 27.2.1, aarch64-apple-darwin20, R 4.5.3 (checked 2026-12-26)
* win-builder: Windows, R-devel (2026-12-25 r91158) (checked 2026-12-26)

## R CMD check results

0 errors | 0 warnings | 0 notes, in both environments

The package's full test suite (140 tests; all but a few smoke tests are
skipped on CRAN with `skip_on_cran()`) also passes locally against the
built tarball: 0 failures, 0 errors.

The mlr3extralearners Suggests item appeared only as informational text
under "checking CRAN incoming feasibility", not as a NOTE, in the local
--as-cran run; the "Notes for the reviewer" paragraph about it below is
kept as-is, since it may still surface as a NOTE on CRAN's own submission
infrastructure.

## Reverse dependencies

None on CRAN.

## Notes for the reviewer

* The package Suggests 'mlr3extralearners', which is not on CRAN; it is
  declared via `Additional_repositories: https://mlr-org.r-universe.dev`
  and used only for optional double-machine-learning backends, guarded by
  `requireNamespace()`. This is unchanged from 1.4.0 and is expected to
  produce the standard "Suggests or Enhances not in mainstream
  repositories" NOTE.
