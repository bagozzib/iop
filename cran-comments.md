## Update

This is an update of `iop` from 0.1.0 to 0.1.1. It adds methods for the
`marginaleffects`, `sandwich`, `micsr`, `insight` and `parameters` packages and two
vignettes, and it corrects the errors listed in NEWS.md.

## Test environments

* local Windows 11, R 4.6.1 (R CMD check --as-cran): 0 errors, 0 warnings, 3 notes.

## R CMD check results

0 errors | 0 warnings | 3 notes

The three notes come from the local computer:

* Six examples took between 5 and 8 seconds of elapsed time while other programs were
  running. Each used less than 4 seconds of CPU time.
* README.md and NEWS.md were not checked because pandoc was not on the search path.
* Math rendering in the HTML manual was not checked because the package V8 is not
  installed.

## Notes for the reviewer

* The package compiles a small amount of C++ (Rcpp) for the likelihoods and a
  bivariate-normal routine; no system requirements beyond a C++11 compiler.
* Long-running examples are wrapped in \donttest{}.
* Three small datasets (< 25 KB total) are bundled with their sources
  documented; all strings are ASCII.
