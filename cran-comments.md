## Update

This is an update of `iop` from 0.1.0 to 0.1.1. It adds methods for the
`marginaleffects`, `sandwich`, `micsr`, `insight` and `parameters` packages and two
vignettes, and it corrects the errors listed in NEWS.md.

## Test environments

* local Windows 11, R 4.6.1 (R CMD check --as-cran): 0 errors, 0 warnings, 1 note.
* win-builder: R-devel, R-release and R-oldrelease: OK.
* GitHub Actions: Ubuntu (R-devel, release, oldrel-1), macOS (release), Windows
  (release): OK.

## R CMD check results

0 errors | 0 warnings | 1 note

The note comes from the local computer: math rendering in the HTML manual was not
checked because the package V8 is not installed.

The update also registers its compiled routines with forced symbols, which answers
the note on the CRAN results page for 0.1.0 (r-devel, Fedora).

## Notes for the reviewer

* The package compiles a small amount of C++ (Rcpp) for the likelihoods and a
  bivariate-normal routine; no system requirements beyond a C++11 compiler.
* Longer tests are skipped on CRAN to limit the check time.
* Long-running examples are wrapped in \donttest{}.
* Three small datasets (< 25 KB total) are bundled with their sources
  documented; all strings are ASCII.
