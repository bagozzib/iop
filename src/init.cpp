#include <Rcpp.h>
#include <R_ext/Rdynload.h>

// Compiled routines are found only through their registered symbols.
// [[Rcpp::init]]
void iop_force_symbols(DllInfo *dll) {
  R_forceSymbols(dll, TRUE);
}
