# CRAN submission comments

## Submission

interflex 1.4.2, an update to interflex 1.4.1, which is currently on CRAN.

## Reason for this submission

This release corrects the delta-method standard error of the average effect
for nonlinear outcome models and for the kernel estimator, and fixes several
failures in small samples and with panel data. It also updates the citation to
a book that has now been published. See the "interflex 1.4.2" section of
NEWS.md for the full list. No exported function's arguments or return
structure changed.

## Test environments

* local: macOS 27.2.1, aarch64-apple-darwin20, R 4.5.3 (checked 2026-12-22)
* win-builder (R-devel) and macbuilder: to be run before submission

## R CMD check results

0 errors | 0 warnings | 1 note

The note, "checking for future file timestamps ... unable to verify current
time", appears because the local machine could not reach the time server.

The package's full test suite (126 tests; all but a few smoke tests are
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
