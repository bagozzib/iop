// iord_ll.cpp -- the likelihood engine shared by every estimator in the package:
// ordered probit/logit, (partial) non-parallel ("generalized") variants, and the
// inflated ordered probit/logit with an inflated category k, with or without
// correlated errors (probit only).
//
// Model (per observation i, categories j = 0..J-1, cutpoints tau_1 < ... < tau_{J-1}):
//   outcome stage   eta_ij = offx_i + x_i' beta  [+ xnp_i' beta_np(j) for non-parallel terms]
//                   b_ij   = tau_j - eta_ij,   F_ij = F(b_ij),  F_i0 = 0, F_iJ = 1
//                   pi_ij  = F_ij - F_i,j-1                          (ordered cell probability)
//   inflation stage a_i = offz_i + z_i' gamma,  q_i = F(a_i) = P(s_i = 1)  (NON-inflated regime)
//   uncorrelated    P(y_i = j) = q_i pi_ij + 1{j = k} (1 - q_i)
//   correlated      G_ij = Phi2(a_i, b_ij; -rho)  (j = 1..J-1), G_i0 = 0, G_iJ = Phi(a_i)
//                   P(y_i = j) = G_ij - G_i,j-1 + 1{j = k} (1 - q_i)
// so that with no inflation (k < 0) the engine is a plain cumulative-link model.
// The correlated form follows Bagozzi, Hill, Moore & Mukherjee (2015, eq. 5) and
// Bagozzi, Joo & Mukherjee (2024, eq. 5), generalized from the zero/top category
// to any single category k: u_i and eps_i bivariate normal with correlation rho;
// P(s = 1, y* <= tau_j) = P(-u < z'gamma, eps <= tau_j - x'beta) = Phi2(a, b; -rho).
//
// Parameter vector theta (raw / optimizer scale), in this order:
//   beta      (p)              parallel outcome coefficients
//   beta_np   (pnp * (J-1))    non-parallel coefficients, variable-major: var v, cut j
//   t         (J-1)            cutpoints: tau_1 = t_1, tau_j = tau_{j-1} + exp(t_j)  (tau_incr)
//                              or tau_j = t_j unconstrained                        (!tau_incr)
//   gamma     (pz)             inflation coefficients (pz = 0 when no inflation)
//   r         (1)              atanh(rho) when correlated
// The engine returns the weighted negative log-likelihood, its analytic gradient
// on the raw scale, per-observation score rows (for sandwich covariances), and
// the full probability decomposition (for predict()). All derivatives are exact
// and validated against numDeriv in tests/testthat/test-engine.R.
#include <Rcpp.h>
#include <cmath>
#include <vector>
#include "iop_bvn.h"
using namespace Rcpp;

namespace {

struct Spec {
  int n, J, p, pnp, pz, link, k;   // link: 0 probit, 1 logit; k: inflated category index or -1
  bool corr, tau_incr;
  int npar;
  int off_np, off_t, off_g, off_r; // offsets of each block in theta
};

inline double Fcdf(double x, int link) {
  return link == 0 ? R::pnorm(x, 0.0, 1.0, 1, 0) : R::plogis(x, 0.0, 1.0, 1, 0);
}
inline double FcdfU(double x, int link) {
  return link == 0 ? R::pnorm(x, 0.0, 1.0, 0, 0) : R::plogis(x, 0.0, 1.0, 0, 0);
}
inline double fpdf(double x, int link) {
  return link == 0 ? R::dnorm(x, 0.0, 1.0, 0) : R::dlogis(x, 0.0, 1.0, 0);
}
// F(hi) - F(lo) computed from the tail that avoids cancellation (lo < hi; lo may be
// -Inf, hi may be +Inf).
inline double cdf_diff(double lo, double hi, int link) {
  if (lo == R_NegInf) return (hi == R_PosInf) ? 1.0 : Fcdf(hi, link);
  if (hi == R_PosInf) return FcdfU(lo, link);
  if (lo > 0.0) return FcdfU(lo, link) - FcdfU(hi, link);
  return Fcdf(hi, link) - Fcdf(lo, link);
}

Spec make_spec(int n, int J, int p, int pnp, int pz, int link, int k, bool corr, bool tau_incr) {
  Spec s;
  s.n = n; s.J = J; s.p = p; s.pnp = pnp; s.pz = pz; s.link = link; s.k = k;
  s.corr = corr; s.tau_incr = tau_incr;
  s.off_np = p;
  s.off_t  = p + pnp * (J - 1);
  s.off_g  = s.off_t + (J - 1);
  s.off_r  = s.off_g + pz;
  s.npar   = s.off_r + (corr ? 1 : 0);
  return s;
}

// natural-scale cutpoints from the raw block
void get_tau(const double *theta, const Spec &s, std::vector<double> &tau) {
  tau.assign(s.J - 1, 0.0);
  for (int j = 0; j < s.J - 1; j++) {
    double t = theta[s.off_t + j];
    tau[j] = (s.tau_incr && j > 0) ? tau[j - 1] + std::exp(t) : t;
  }
}

// chain rule from d/dtau (natural) to d/dt (raw) for the increment parameterization
void tau_chain(const double *theta, const Spec &s, const std::vector<double> &gtau, double *gt) {
  if (!s.tau_incr) { for (int j = 0; j < s.J - 1; j++) gt[j] = gtau[j]; return; }
  // tau_m = t_1 + sum_{l=2..m} exp(t_l): dtau_m/dt_1 = 1; dtau_m/dt_l = exp(t_l) for 2<=l<=m
  double cum = 0.0;
  for (int m = s.J - 2; m >= 0; m--) {
    cum += gtau[m];                                     // sum_{m' >= m} gtau_m'
    gt[m] = (m == 0) ? cum : cum * std::exp(theta[s.off_t + m]);
  }
}

// Per-observation cell probability P(y = j) and, optionally, its gradient with
// respect to the RAW parameter vector. `grad` must have length s.npar (zeroed here).
// Returns P; sets `bad` if the cell probability is not positive.
double cell_prob_grad(int i, int j, const double *theta, const Spec &s,
                      const NumericMatrix &Xp, const NumericMatrix &Xnp, const NumericMatrix &Z,
                      const NumericVector &offx, const NumericVector &offz,
                      const std::vector<double> &tau, bool want_grad, double *grad, bool &bad) {
  const int J = s.J, p = s.p, pnp = s.pnp, pz = s.pz, link = s.link, k = s.k;
  if (want_grad) for (int m = 0; m < s.npar; m++) grad[m] = 0.0;

  // outcome linear predictor for the two boundaries of cell j
  double eta_par = offx[i];
  for (int m = 0; m < p; m++) eta_par += Xp(i, m) * theta[m];
  auto eta_at = [&](int cut) {               // cut index 0..J-2 (tau_{cut+1})
    double e = eta_par;
    for (int v = 0; v < pnp; v++) e += Xnp(i, v) * theta[s.off_np + v * (J - 1) + cut];
    return e;
  };
  // lower boundary b_{j-1} (cut index j-1) and upper boundary b_j (cut index j)
  bool has_lo = (j > 0), has_hi = (j < J - 1);
  double b_lo = has_lo ? tau[j - 1] - eta_at(j - 1) : R_NegInf;
  double b_hi = has_hi ? tau[j]     - eta_at(j)     : R_PosInf;

  double P, q = 1.0, a = 0.0, fz = 0.0;
  bool infl = (k >= 0);
  if (infl) {
    a = offz[i];
    for (int m = 0; m < pz; m++) a += Z(i, m) * theta[s.off_g + m];
    q = Fcdf(a, link); fz = fpdf(a, link);
  }

  if (!s.corr) {
    double pi_j = cdf_diff(b_lo, b_hi, link);
    double f_lo = has_lo ? fpdf(b_lo, link) : 0.0;
    double f_hi = has_hi ? fpdf(b_hi, link) : 0.0;
    P = infl ? q * pi_j + ((j == k) ? (1.0 - q) : 0.0) : pi_j;
    if (!(P > 0.0)) { bad = true; return P; }
    if (!want_grad) return P;
    // d pi_j / d eta = -f_hi + f_lo ; d pi_j / d tau_j = f_hi ; d pi_j / d tau_{j-1} = -f_lo
    double g_eta = q * (-f_hi + f_lo);
    for (int m = 0; m < p; m++) grad[m] += g_eta * Xp(i, m);
    if (pnp) {
      for (int v = 0; v < pnp; v++) {
        if (has_hi) grad[s.off_np + v * (J - 1) + j]     += -q * f_hi * Xnp(i, v);
        if (has_lo) grad[s.off_np + v * (J - 1) + j - 1] +=  q * f_lo * Xnp(i, v);
      }
    }
    std::vector<double> gtau(J - 1, 0.0);
    if (has_hi) gtau[j]     +=  q * f_hi;
    if (has_lo) gtau[j - 1] += -q * f_lo;
    tau_chain(theta, s, gtau, grad + s.off_t);
    if (infl) {
      double g_a = fz * (pi_j - ((j == k) ? 1.0 : 0.0));
      for (int m = 0; m < pz; m++) grad[s.off_g + m] += g_a * Z(i, m);
    }
    return P;
  }

  // correlated errors (probit): r = -rho
  double rho = std::tanh(theta[s.off_r]), r = -rho;
  // G_hi = Phi2(a, b_hi; r) with b_hi = +Inf -> Phi(a); G_lo = Phi2(a, b_lo; r) with b_lo = -Inf -> 0
  double G_hi = has_hi ? iop::pbvn(a, b_hi, r) : q;
  double G_lo = has_lo ? iop::pbvn(a, b_lo, r) : 0.0;
  P = G_hi - G_lo + ((j == k) ? (1.0 - q) : 0.0);
  if (!(P > 0.0)) { bad = true; return P; }
  if (!want_grad) return P;
  double dhi_a = 0, dhi_b = 0, dhi_r = 0, dlo_a = 0, dlo_b = 0, dlo_r = 0;
  if (has_hi) iop::pbvn_grad(a, b_hi, r, dhi_a, dhi_b, dhi_r); else dhi_a = fz;
  if (has_lo) iop::pbvn_grad(a, b_lo, r, dlo_a, dlo_b, dlo_r);
  // d/d eta (db/deta = -1): -(dhi_b - dlo_b)
  double g_eta = -(dhi_b - dlo_b);
  for (int m = 0; m < p; m++) grad[m] += g_eta * Xp(i, m);
  if (pnp) {
    for (int v = 0; v < pnp; v++) {
      if (has_hi) grad[s.off_np + v * (J - 1) + j]     += -dhi_b * Xnp(i, v);
      if (has_lo) grad[s.off_np + v * (J - 1) + j - 1] +=  dlo_b * Xnp(i, v);
    }
  }
  std::vector<double> gtau(J - 1, 0.0);
  if (has_hi) gtau[j]     +=  dhi_b;
  if (has_lo) gtau[j - 1] += -dlo_b;
  tau_chain(theta, s, gtau, grad + s.off_t);
  double g_a = dhi_a - dlo_a - ((j == k) ? fz : 0.0);
  for (int m = 0; m < pz; m++) grad[s.off_g + m] += g_a * Z(i, m);
  // d/d rho = -(dhi_r - dlo_r); d rho / d r_raw = 1 - rho^2
  grad[s.off_r] += -(dhi_r - dlo_r) * (1.0 - rho * rho);
  return P;
}

} // namespace

// Weighted negative log-likelihood; returns 1e10 if any observed cell has a
// non-positive probability (crossing cutpoints in a non-parallel fit).
// [[Rcpp::export]]
double iord_nll_cpp(NumericVector theta, NumericMatrix Xp, NumericMatrix Xnp, NumericMatrix Z,
                    IntegerVector y, NumericVector w, NumericVector offx, NumericVector offz,
                    int J, int link, int k, bool corr, bool tau_incr) {
  Spec s = make_spec(y.size(), J, Xp.ncol(), Xnp.ncol(), Z.ncol(), link, k, corr, tau_incr);
  if (theta.size() != s.npar) stop("theta has length %d; expected %d", (int)theta.size(), s.npar);
  std::vector<double> tau; get_tau(theta.begin(), s, tau);
  double ll = 0.0; bool bad = false;
  for (int i = 0; i < s.n; i++) {
    double P = cell_prob_grad(i, y[i], theta.begin(), s, Xp, Xnp, Z, offx, offz, tau, false, NULL, bad);
    if (bad) return 1e10;
    ll += w[i] * std::log(P);
  }
  if (!R_finite(ll)) return 1e10;
  return -ll;
}

// Analytic gradient of the weighted negative log-likelihood (raw scale).
// [[Rcpp::export]]
NumericVector iord_grad_cpp(NumericVector theta, NumericMatrix Xp, NumericMatrix Xnp, NumericMatrix Z,
                            IntegerVector y, NumericVector w, NumericVector offx, NumericVector offz,
                            int J, int link, int k, bool corr, bool tau_incr) {
  Spec s = make_spec(y.size(), J, Xp.ncol(), Xnp.ncol(), Z.ncol(), link, k, corr, tau_incr);
  if (theta.size() != s.npar) stop("theta has length %d; expected %d", (int)theta.size(), s.npar);
  std::vector<double> tau; get_tau(theta.begin(), s, tau);
  NumericVector g(s.npar); std::vector<double> gi(s.npar); bool bad = false;
  for (int i = 0; i < s.n; i++) {
    double P = cell_prob_grad(i, y[i], theta.begin(), s, Xp, Xnp, Z, offx, offz, tau, true, gi.data(), bad);
    if (bad) { std::fill(g.begin(), g.end(), 0.0); return g; }
    double f = w[i] / P;
    for (int m = 0; m < s.npar; m++) g[m] -= f * gi[m];
  }
  return g;
}

// Per-observation score rows (d log-lik_i / d theta, weighted), n x npar, for
// the robust/cluster sandwich.
// [[Rcpp::export]]
NumericMatrix iord_scores_cpp(NumericVector theta, NumericMatrix Xp, NumericMatrix Xnp, NumericMatrix Z,
                              IntegerVector y, NumericVector w, NumericVector offx, NumericVector offz,
                              int J, int link, int k, bool corr, bool tau_incr) {
  Spec s = make_spec(y.size(), J, Xp.ncol(), Xnp.ncol(), Z.ncol(), link, k, corr, tau_incr);
  if (theta.size() != s.npar) stop("theta has length %d; expected %d", (int)theta.size(), s.npar);
  std::vector<double> tau; get_tau(theta.begin(), s, tau);
  NumericMatrix S(s.n, s.npar); std::vector<double> gi(s.npar); bool bad = false;
  for (int i = 0; i < s.n; i++) {
    double P = cell_prob_grad(i, y[i], theta.begin(), s, Xp, Xnp, Z, offx, offz, tau, true, gi.data(), bad);
    double f = bad ? NA_REAL : w[i] / P;
    for (int m = 0; m < s.npar; m++) S(i, m) = f * gi[m];
    bad = false;
  }
  return S;
}

// Full probability decomposition for predict(): a list with
//   prob      n x J   P(y = j)
//   prob_out  n x J   P(y = j | s = 1)  (the ordered-stage cell probabilities)
//   q         n       P(s = 1) = probability of the NON-inflated regime (1 when no inflation)
//   eta       n x (J-1)  outcome linear predictors per cutpoint (offset + x'beta [+ xnp'beta_np(j)])
//   a         n       inflation linear predictor (0 when no inflation)
//   tau       J-1     natural-scale cutpoints
// [[Rcpp::export]]
List iord_probs_cpp(NumericVector theta, NumericMatrix Xp, NumericMatrix Xnp, NumericMatrix Z,
                    NumericVector offx, NumericVector offz,
                    int J, int link, int k, bool corr, bool tau_incr) {
  int n = Xp.nrow();
  Spec s = make_spec(n, J, Xp.ncol(), Xnp.ncol(), Z.ncol(), link, k, corr, tau_incr);
  if (theta.size() != s.npar) stop("theta has length %d; expected %d", (int)theta.size(), s.npar);
  std::vector<double> tau; get_tau(theta.begin(), s, tau);
  NumericMatrix prob(n, J), prob_out(n, J), eta(n, J - 1);
  NumericVector q(n, 1.0), a(n, 0.0);
  bool infl = (k >= 0);
  double rho = corr ? std::tanh(theta[s.off_r]) : 0.0, r = -rho;
  for (int i = 0; i < n; i++) {
    double eta_par = offx[i];
    for (int m = 0; m < s.p; m++) eta_par += Xp(i, m) * theta[m];
    std::vector<double> b(J - 1);
    for (int c = 0; c < J - 1; c++) {
      double e = eta_par;
      for (int v = 0; v < s.pnp; v++) e += Xnp(i, v) * theta[s.off_np + v * (J - 1) + c];
      eta(i, c) = e; b[c] = tau[c] - e;
    }
    double ai = 0.0, qi = 1.0;
    if (infl) {
      ai = offz[i];
      for (int m = 0; m < s.pz; m++) ai += Z(i, m) * theta[s.off_g + m];
      qi = Fcdf(ai, link);
    }
    q[i] = qi; a[i] = ai;
    for (int j = 0; j < J; j++) {
      double b_lo = (j > 0) ? b[j - 1] : R_NegInf;
      double b_hi = (j < J - 1) ? b[j] : R_PosInf;
      double pi_j = cdf_diff(b_lo, b_hi, link);
      prob_out(i, j) = pi_j;
      if (!infl) { prob(i, j) = pi_j; continue; }
      if (!corr) {
        prob(i, j) = qi * pi_j + ((j == k) ? (1.0 - qi) : 0.0);
      } else {
        double G_hi = (j < J - 1) ? iop::pbvn(ai, b_hi, r) : qi;
        double G_lo = (j > 0) ? iop::pbvn(ai, b_lo, r) : 0.0;
        prob(i, j) = G_hi - G_lo + ((j == k) ? (1.0 - qi) : 0.0);
      }
    }
  }
  return List::create(_["prob"] = prob, _["prob_out"] = prob_out, _["q"] = q,
                      _["eta"] = eta, _["a"] = a, _["tau"] = NumericVector(tau.begin(), tau.end()),
                      _["rho"] = rho);
}
