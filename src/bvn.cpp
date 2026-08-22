// bvn.cpp -- R-level access to the bivariate-normal routines in iop_bvn.h,
// used by the distribution functions and by the tests that validate the
// quadrature against mvtnorm::pmvnorm and pbivnorm::pbivnorm. Arguments are
// recycled to the longest; an empty argument yields an empty result.
#include <Rcpp.h>
#include "iop_bvn.h"
using namespace Rcpp;

namespace {
inline int recycle_n(const NumericVector &a, const NumericVector &b, const NumericVector &rho) {
  if (a.size() == 0 || b.size() == 0 || rho.size() == 0) return 0;
  return std::max(a.size(), std::max(b.size(), rho.size()));
}
}

// [[Rcpp::export]]
NumericVector pbvn_cpp(NumericVector a, NumericVector b, NumericVector rho) {
  int n = recycle_n(a, b, rho);
  NumericVector out(n);
  for (int i = 0; i < n; i++)
    out[i] = iop::pbvn(a[i % a.size()], b[i % b.size()], rho[i % rho.size()]);
  return out;
}

// [[Rcpp::export]]
NumericVector dbvn_cpp(NumericVector a, NumericVector b, NumericVector rho) {
  int n = recycle_n(a, b, rho);
  NumericVector out(n);
  for (int i = 0; i < n; i++)
    out[i] = iop::dbvn(a[i % a.size()], b[i % b.size()], rho[i % rho.size()]);
  return out;
}

// Partial derivatives (d/da, d/db, d/drho) of Phi2(a, b; rho), one row per input.
// [[Rcpp::export]]
NumericMatrix pbvn_grad_cpp(NumericVector a, NumericVector b, NumericVector rho) {
  int n = recycle_n(a, b, rho);
  NumericMatrix out(n, 3);
  for (int i = 0; i < n; i++) {
    double da, db, dr;
    iop::pbvn_grad(a[i % a.size()], b[i % b.size()], rho[i % rho.size()], da, db, dr);
    out(i, 0) = da; out(i, 1) = db; out(i, 2) = dr;
  }
  return out;
}
