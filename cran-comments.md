## Resubmission / first submission notes

This is the first submission of `iop` (0.1.0).

## Test environments

* local Windows 11, R 4.6.1 (R CMD check --as-cran): 0 errors, 0 warnings, 1 note
  (new submission).

## R CMD check results

0 errors | 0 warnings | 1 note

* The only NOTE is "New submission".

## Notes for the reviewer

* The package compiles a small amount of C++ (Rcpp) for the likelihoods and a
  bivariate-normal routine; no system requirements beyond a C++11 compiler.
* Examples run in well under 10 seconds per help page; long-running examples
  (correlated-error fits) are wrapped in \donttest{}. The test suite runs in
  about one minute.
* Three small datasets (< 25 KB total) are bundled with their sources
  documented; all strings are ASCII.
