## Resubmission / first submission notes

This is the first submission of `iop` (0.1.0).

## Test environments

* local Windows 11, R 4.6.1 (R CMD check --as-cran, final tarball): 0 errors,
  0 warnings, 1 note (new submission; author surnames flagged as possibly
  misspelled).
* GitHub Actions (r-lib/actions): ubuntu-latest (R release, devel, oldrel-1),
  macOS-latest (release), windows-latest (release): 0 errors, 0 warnings.
* win-builder R-devel (R Under development 2026-08-22 r90443 ucrt): 0 errors,
  0 warnings, 1 note (new submission; the author surnames Bagozzi, Joo,
  Mukherjee, Vuong and Zhao flagged as possibly misspelled; the GitHub URLs,
  which were still private at check time). Examples 32 s, tests 186 s.
* win-builder R-release (R 4.6.1 ucrt): 0 errors, 0 warnings, the same single
  note. Examples 31 s, tests 184 s.

## R CMD check results

0 errors | 0 warnings | 1 note

* The only NOTE is "New submission". The words flagged as possibly misspelled
  in the Description are author surnames (Bagozzi, Joo, Mukherjee, Vuong,
  Zhao); the repository URLs are public.

## Notes for the reviewer

* The package compiles a small amount of C++ (Rcpp) for the likelihoods and a
  bivariate-normal routine; no system requirements beyond a C++11 compiler.
* Examples run in well under 10 seconds per help page; long-running examples
  (correlated-error fits) are wrapped in \donttest{}. The test suite runs in
  three to five minutes (it includes the published-application replications and
  a reduced bootstrap); the vignettes build in about a minute.
* Three small datasets (< 25 KB total) are bundled with their sources
  documented; all strings are ASCII.
