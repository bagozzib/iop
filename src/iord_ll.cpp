// iord_ll.cpp -- the likelihood engine shared by every estimator in the package:
// ordered probit/logit, (partial) non-parallel ("generalized") variants, and the
// inflated ordered probit/logit with an inflated category k, with or without
// correlated errors (probit only), with or without random intercepts.
//
// Model (per observation i, categories j = 0..J-1, cutpoints tau_1 < ... < tau_{J-1}):
//   outcome stage   eta_ij = offx_i + x_i' beta  [+ xnp_i' beta_np(j) for non-parallel terms] [+ u_g(i)]
//                   b_ij   = tau_j - eta_ij,   F_ij = F(b_ij),  F_i0 = 0, F_iJ = 1
//                   pi_ij  = F_ij - F_i,j-1                          (ordered cell probability)
//   inflation stage a_i = offz_i + z_i' gamma [+ v_g(i)],  q_i = F(a_i) = P(s_i = 1)  (NON-inflated regime)
//   uncorrelated    P(y_i = j) = q_i pi_ij + 1{j = k} (1 - q_i)
//   correlated      G_ij = Phi2(a_i, b_ij; -rho)  (j = 1..J-1), G_i0 = 0, G_iJ = Phi(a_i)
//                   P(y_i = j) = G_ij - G_i,j-1 + 1{j = k} (1 - q_i)
// so that with no inflation (k < 0) the engine is a plain cumulative-link model.
// The correlated form follows Bagozzi, Hill, Moore & Mukherjee (2015, eq. 5) and
// Bagozzi, Joo & Mukherjee (2024, eq. 5), generalized from the zero/top category
// to any single category k: u_i and eps_i bivariate normal with correlation rho;
// P(s = 1, y* <= tau_j) = P(-u < z'gamma, eps <= tau_j - x'beta) = Phi2(a, b; -rho).
//
// Random intercepts: u_g ~ N(0, sigma_u^2) in the outcome equation and, optionally,
// v_g ~ N(0, sigma_v^2) in the inflation equation (independent), integrated out per
// unit g by adaptive Gauss-Hermite quadrature (mode and curvature of the unit's
// log-integrand found by Newton steps; nodes re-centered and re-scaled per unit).
//
// Parameter vector theta (raw / optimizer scale), in this order:
//   beta      (p)              parallel outcome coefficients
//   beta_np   (pnp * (J-1))    non-parallel coefficients, variable-major: var v, cut j
//   t         (J-1)            cutpoints: tau_1 = t_1, tau_j = tau_{j-1} + exp(t_j)  (tau_incr)
//                              or tau_j = t_j unconstrained                        (!tau_incr)
//   gamma     (pz)             inflation coefficients (pz = 0 when no inflation)
//   r         (1)              atanh(rho) when correlated
//   log sigma_u (1)            when re (random intercept, outcome equation)
//   log sigma_v (1)            when re_infl (random intercept, inflation equation)
// All derivatives are exact (the random-effects gradient treats the adaptive
// node locations as fixed, the standard practice) and validated against numDeriv.
#include <Rcpp.h>
#include <cmath>
#include <vector>
#include <algorithm>
#include "iop_bvn.h"
using namespace Rcpp;

namespace {

struct Spec {
  int n, J, p, pnp, pz, link, k;   // link: 0 probit, 1 logit; k: inflated category index or -1
  bool corr, tau_incr;
  int npar;                        // fixed-effect parameters (without the sigma block)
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
  double cum = 0.0;
  for (int m = s.J - 2; m >= 0; m--) {
    cum += gtau[m];
    gt[m] = (m == 0) ? cum : cum * std::exp(theta[s.off_t + m]);
  }
}

// Per-observation cell probability P(y = j) given the observation's outcome
// offset `offx_i` and inflation offset `offz_i` (random intercepts enter here),
// and optionally its gradient with respect to the RAW fixed-effect parameter
// vector (length s.npar, zeroed here) plus dP/d eta (`d_eta`) and dP/d a (`d_a`).
// Returns P; sets `bad` if the cell probability is not positive.
double cell_prob_grad(int i, int j, const double *theta, const Spec &s,
                      const NumericMatrix &Xp, const NumericMatrix &Xnp, const NumericMatrix &Z,
                      double offx_i, double offz_i, const std::vector<double> &tau,
                      bool want_grad, double *grad, double &d_eta, double &d_a, bool &bad) {
  const int J = s.J, p = s.p, pnp = s.pnp, pz = s.pz, link = s.link, k = s.k;
  if (want_grad) for (int m = 0; m < s.npar; m++) grad[m] = 0.0;
  d_eta = 0.0; d_a = 0.0;

  double eta_par = offx_i;
  for (int m = 0; m < p; m++) eta_par += Xp(i, m) * theta[m];
  auto eta_at = [&](int cut) {
    double e = eta_par;
    for (int v = 0; v < pnp; v++) e += Xnp(i, v) * theta[s.off_np + v * (J - 1) + cut];
    return e;
  };
  bool has_lo = (j > 0), has_hi = (j < J - 1);
  double b_lo = has_lo ? tau[j - 1] - eta_at(j - 1) : R_NegInf;
  double b_hi = has_hi ? tau[j]     - eta_at(j)     : R_PosInf;

  double P, q = 1.0, a = 0.0, fz = 0.0;
  bool infl = (k >= 0);
  if (infl) {
    a = offz_i;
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
    double g_eta = q * (-f_hi + f_lo);
    d_eta = g_eta;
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
      d_a = g_a;
      for (int m = 0; m < pz; m++) grad[s.off_g + m] += g_a * Z(i, m);
    }
    return P;
  }

  // correlated errors (probit): r = -rho
  double rho = std::tanh(theta[s.off_r]), r = -rho;
  double G_hi = has_hi ? iop::pbvn(a, b_hi, r) : q;
  double G_lo = has_lo ? iop::pbvn(a, b_lo, r) : 0.0;
  P = G_hi - G_lo + ((j == k) ? (1.0 - q) : 0.0);
  if (!(P > 0.0)) { bad = true; return P; }
  if (!want_grad) return P;
  double dhi_a = 0, dhi_b = 0, dhi_r = 0, dlo_a = 0, dlo_b = 0, dlo_r = 0;
  if (has_hi) iop::pbvn_grad(a, b_hi, r, dhi_a, dhi_b, dhi_r); else dhi_a = fz;
  if (has_lo) iop::pbvn_grad(a, b_lo, r, dlo_a, dlo_b, dlo_r);
  double g_eta = -(dhi_b - dlo_b);
  d_eta = g_eta;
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
  d_a = g_a;
  for (int m = 0; m < pz; m++) grad[s.off_g + m] += g_a * Z(i, m);
  grad[s.off_r] += -(dhi_r - dlo_r) * (1.0 - rho * rho);
  return P;
}

// all J cell probabilities for observation i (for predict)
void cell_probs_all(int i, const double *theta, const Spec &s,
                    const NumericMatrix &Xp, const NumericMatrix &Xnp, const NumericMatrix &Z,
                    double offx_i, double offz_i, const std::vector<double> &tau,
                    double *prob, double *prob_out, double &q_out, double &a_out, double *eta_out) {
  const int J = s.J;
  double eta_par = offx_i;
  for (int m = 0; m < s.p; m++) eta_par += Xp(i, m) * theta[m];
  std::vector<double> b(J - 1);
  for (int c = 0; c < J - 1; c++) {
    double e = eta_par;
    for (int v = 0; v < s.pnp; v++) e += Xnp(i, v) * theta[s.off_np + v * (J - 1) + c];
    if (eta_out) eta_out[c] = e;
    b[c] = tau[c] - e;
  }
  bool infl = (s.k >= 0);
  double ai = 0.0, qi = 1.0;
  if (infl) {
    ai = offz_i;
    for (int m = 0; m < s.pz; m++) ai += Z(i, m) * theta[s.off_g + m];
    qi = Fcdf(ai, s.link);
  }
  q_out = qi; a_out = ai;
  double rho = s.corr ? std::tanh(theta[s.off_r]) : 0.0, r = -rho;
  for (int j = 0; j < J; j++) {
    double b_lo = (j > 0) ? b[j - 1] : R_NegInf;
    double b_hi = (j < J - 1) ? b[j] : R_PosInf;
    double pi_j = cdf_diff(b_lo, b_hi, s.link);
    prob_out[j] = pi_j;
    if (!infl) { prob[j] = pi_j; continue; }
    if (!s.corr) prob[j] = qi * pi_j + ((j == s.k) ? (1.0 - qi) : 0.0);
    else {
      double G_hi = (j < J - 1) ? iop::pbvn(ai, b_hi, r) : qi;
      double G_lo = (j > 0) ? iop::pbvn(ai, b_lo, r) : 0.0;
      prob[j] = G_hi - G_lo + ((j == s.k) ? (1.0 - qi) : 0.0);
    }
  }
}

} // namespace

// ---------------------------------------------------------------------------
// fixed-effects (no random intercept) interface
// ---------------------------------------------------------------------------

// Weighted negative log-likelihood; returns 1e10 if any observed cell has a
// non-positive probability (crossing cutpoints in a non-parallel fit).
// [[Rcpp::export]]
double iord_nll_cpp(NumericVector theta, NumericMatrix Xp, NumericMatrix Xnp, NumericMatrix Z,
                    IntegerVector y, NumericVector w, NumericVector offx, NumericVector offz,
                    int J, int link, int k, bool corr, bool tau_incr) {
  Spec s = make_spec(y.size(), J, Xp.ncol(), Xnp.ncol(), Z.ncol(), link, k, corr, tau_incr);
  if (theta.size() != s.npar) stop("theta has length %d; expected %d", (int)theta.size(), s.npar);
  std::vector<double> tau; get_tau(theta.begin(), s, tau);
  double ll = 0.0, de, da; bool bad = false;
  for (int i = 0; i < s.n; i++) {
    double P = cell_prob_grad(i, y[i], theta.begin(), s, Xp, Xnp, Z, offx[i], offz[i], tau, false, NULL, de, da, bad);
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
  NumericVector g(s.npar); std::vector<double> gi(s.npar); double de, da; bool bad = false;
  for (int i = 0; i < s.n; i++) {
    double P = cell_prob_grad(i, y[i], theta.begin(), s, Xp, Xnp, Z, offx[i], offz[i], tau, true, gi.data(), de, da, bad);
    if (bad) { std::fill(g.begin(), g.end(), 0.0); return g; }
    double f = w[i] / P;
    for (int m = 0; m < s.npar; m++) g[m] -= f * gi[m];
  }
  return g;
}

// Per-observation score rows (d log-lik_i / d theta, weighted), n x npar.
// [[Rcpp::export]]
NumericMatrix iord_scores_cpp(NumericVector theta, NumericMatrix Xp, NumericMatrix Xnp, NumericMatrix Z,
                              IntegerVector y, NumericVector w, NumericVector offx, NumericVector offz,
                              int J, int link, int k, bool corr, bool tau_incr) {
  Spec s = make_spec(y.size(), J, Xp.ncol(), Xnp.ncol(), Z.ncol(), link, k, corr, tau_incr);
  if (theta.size() != s.npar) stop("theta has length %d; expected %d", (int)theta.size(), s.npar);
  std::vector<double> tau; get_tau(theta.begin(), s, tau);
  NumericMatrix S(s.n, s.npar); std::vector<double> gi(s.npar); double de, da; bool bad = false;
  for (int i = 0; i < s.n; i++) {
    double P = cell_prob_grad(i, y[i], theta.begin(), s, Xp, Xnp, Z, offx[i], offz[i], tau, true, gi.data(), de, da, bad);
    double f = bad ? NA_REAL : w[i] / P;
    for (int m = 0; m < s.npar; m++) S(i, m) = f * gi[m];
    bad = false;
  }
  return S;
}

// Full probability decomposition for predict(): prob (n x J) P(y = j); prob_out
// (n x J) P(y = j | s = 1); q (n) P(s = 1); eta (n x (J-1)); a (n); tau; rho.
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
  std::vector<double> pr(J), po(J), et(J - 1);
  for (int i = 0; i < n; i++) {
    double qi, ai;
    cell_probs_all(i, theta.begin(), s, Xp, Xnp, Z, offx[i], offz[i], tau, pr.data(), po.data(), qi, ai, et.data());
    for (int j = 0; j < J; j++) { prob(i, j) = pr[j]; prob_out(i, j) = po[j]; }
    for (int c = 0; c < J - 1; c++) eta(i, c) = et[c];
    q[i] = qi; a[i] = ai;
  }
  return List::create(_["prob"] = prob, _["prob_out"] = prob_out, _["q"] = q,
                      _["eta"] = eta, _["a"] = a, _["tau"] = NumericVector(tau.begin(), tau.end()),
                      _["rho"] = corr ? std::tanh(theta[s.off_r]) : 0.0);
}

// ---------------------------------------------------------------------------
// random-intercept interface (adaptive Gauss-Hermite quadrature per unit)
// ---------------------------------------------------------------------------
namespace {

struct REWork {
  // per-unit bookkeeping
  int G; std::vector<int> start, len;           // observations of unit g are idx[start[g] .. start[g]+len[g]-1]
  std::vector<int> idx;
};

REWork make_rework(IntegerVector unit, int G) {
  REWork w; w.G = G; w.start.assign(G, 0); w.len.assign(G, 0);
  int n = unit.size();
  for (int i = 0; i < n; i++) w.len[unit[i]]++;
  for (int g = 1; g < G; g++) w.start[g] = w.start[g - 1] + w.len[g - 1];
  std::vector<int> pos(w.start); w.idx.assign(n, 0);
  for (int i = 0; i < n; i++) w.idx[pos[unit[i]]++] = i;
  return w;
}

// log-integrand h(s, t) of unit g at standardized effects (s, t) plus its
// gradient with respect to (s, t) and (optionally) the fixed-effect gradient
// accumulated into `gfix` (length npar) and the sums for the sigma gradients.
// Returns h = sum_i w_i log P_i(sigma_u s, sigma_v t) - s^2/2 - t^2/2 (log phi
// constants dropped consistently) ; sets bad on a non-positive cell.
double unit_h(int g, double sv, double tv, double sig_u, double sig_v, bool re_infl,
              const double *theta, const Spec &s, const REWork &W,
              const NumericMatrix &Xp, const NumericMatrix &Xnp, const NumericMatrix &Z,
              const IntegerVector &y, const NumericVector &w, const NumericVector &offx, const NumericVector &offz,
              const std::vector<double> &tau, bool want_grad, double &dh_ds, double &dh_dt,
              double *gfix, double &dsum_u, double &dsum_v, std::vector<double> &gi, bool &bad) {
  double h = -0.5 * sv * sv - (re_infl ? 0.5 * tv * tv : 0.0);
  dh_ds = -sv; dh_dt = re_infl ? -tv : 0.0;
  if (want_grad) { for (int m = 0; m < s.npar; m++) gfix[m] = 0.0; dsum_u = 0.0; dsum_v = 0.0; }
  double de, da;
  for (int r = 0; r < W.len[g]; r++) {
    int i = W.idx[W.start[g] + r];
    double P = cell_prob_grad(i, y[i], theta, s, Xp, Xnp, Z, offx[i] + sig_u * sv, offz[i] + (re_infl ? sig_v * tv : 0.0),
                              tau, true, gi.data(), de, da, bad);
    if (bad) return R_NegInf;
    double f = w[i] / P;
    h += w[i] * std::log(P);
    dh_ds += f * de * sig_u;
    if (re_infl) dh_dt += f * da * sig_v;
    if (want_grad) {
      for (int m = 0; m < s.npar; m++) gfix[m] += f * gi[m];
      dsum_u += f * de * sig_u * sv;        // d/d log sigma_u: d log P/d eta * (sigma_u s)
      if (re_infl) dsum_v += f * da * sig_v * tv;
    }
  }
  return h;
}

// Newton search for the mode of h(s, t) (per unit); returns mode and the
// per-dimension adaptive scales 1/sqrt(-h_ss), 1/sqrt(-h_tt) (numerical second
// derivatives from the analytic gradient). Starts at (0, 0).
void unit_mode(int g, double sig_u, double sig_v, bool re_infl, const double *theta, const Spec &s,
               const REWork &W, const NumericMatrix &Xp, const NumericMatrix &Xnp, const NumericMatrix &Z,
               const IntegerVector &y, const NumericVector &w, const NumericVector &offx, const NumericVector &offz,
               const std::vector<double> &tau, std::vector<double> &gi,
               double &ms, double &mt, double &sc_s, double &sc_t, bool &bad) {
  ms = 0.0; mt = 0.0; sc_s = 1.0; sc_t = 1.0;
  double gs, gt, du, dv; double *nullp = NULL;
  double h = unit_h(g, ms, mt, sig_u, sig_v, re_infl, theta, s, W, Xp, Xnp, Z, y, w, offx, offz, tau, false, gs, gt, nullp, du, dv, gi, bad);
  if (bad) return;
  const double eps = 1e-4;
  for (int it = 0; it < 40; it++) {
    // numerical Hessian of h from analytic gradient (central differences)
    double gs1, gt1, gs2, gt2;
    unit_h(g, ms + eps, mt, sig_u, sig_v, re_infl, theta, s, W, Xp, Xnp, Z, y, w, offx, offz, tau, false, gs1, gt1, nullp, du, dv, gi, bad);
    unit_h(g, ms - eps, mt, sig_u, sig_v, re_infl, theta, s, W, Xp, Xnp, Z, y, w, offx, offz, tau, false, gs2, gt2, nullp, du, dv, gi, bad);
    if (bad) { bad = false; break; }
    double hss = (gs1 - gs2) / (2 * eps), hts = (gt1 - gt2) / (2 * eps), htt = -1.0, hst = 0.0;
    if (re_infl) {
      double gs3, gt3, gs4, gt4;
      unit_h(g, ms, mt + eps, sig_u, sig_v, re_infl, theta, s, W, Xp, Xnp, Z, y, w, offx, offz, tau, false, gs3, gt3, nullp, du, dv, gi, bad);
      unit_h(g, ms, mt - eps, sig_u, sig_v, re_infl, theta, s, W, Xp, Xnp, Z, y, w, offx, offz, tau, false, gs4, gt4, nullp, du, dv, gi, bad);
      if (bad) { bad = false; break; }
      htt = (gt3 - gt4) / (2 * eps); hst = (gs3 - gs4) / (2 * eps); hts = 0.5 * (hts + hst); hst = hts;
    }
    if (!(hss < 0)) hss = -1.0;            // safeguard: concave step
    if (!(htt < 0)) htt = -1.0;
    double ds, dt;
    if (re_infl) {
      double det = hss * htt - hst * hts; if (std::fabs(det) < 1e-12) { det = hss * htt; hst = hts = 0.0; }
      ds = -( htt * gs - hst * gt) / det; dt = -(-hts * gs + hss * gt) / det;
    } else { ds = -gs / hss; dt = 0.0; }
    // step halving on h
    double lam = 1.0, hn = R_NegInf, ns = ms, nt = mt; bool ok = false;
    for (int hh = 0; hh < 20; hh++) {
      ns = ms + lam * ds; nt = mt + lam * dt;
      hn = unit_h(g, ns, nt, sig_u, sig_v, re_infl, theta, s, W, Xp, Xnp, Z, y, w, offx, offz, tau, false, gs1, gt1, nullp, du, dv, gi, bad);
      if (bad) { bad = false; lam *= 0.5; continue; }
      if (hn >= h - 1e-12) { ok = true; break; }
      lam *= 0.5;
    }
    if (!ok) break;
    double move = std::fabs(ns - ms) + std::fabs(nt - mt);
    ms = ns; mt = nt; h = hn; gs = gs1; gt = gt1;
    sc_s = 1.0 / std::sqrt(-hss); sc_t = re_infl ? 1.0 / std::sqrt(-htt) : 1.0;
    if (move < 1e-8 || (std::fabs(gs) < 1e-9 && std::fabs(gt) < 1e-9)) break;
  }
  // final curvature at the mode
  double gs1, gt1, gs2, gt2;
  unit_h(g, ms + eps, mt, sig_u, sig_v, re_infl, theta, s, W, Xp, Xnp, Z, y, w, offx, offz, tau, false, gs1, gt1, nullp, du, dv, gi, bad);
  unit_h(g, ms - eps, mt, sig_u, sig_v, re_infl, theta, s, W, Xp, Xnp, Z, y, w, offx, offz, tau, false, gs2, gt2, nullp, du, dv, gi, bad);
  if (!bad) { double hss = (gs1 - gs2) / (2 * eps); if (hss < 0) sc_s = 1.0 / std::sqrt(-hss); }
  if (re_infl) {
    unit_h(g, ms, mt + eps, sig_u, sig_v, re_infl, theta, s, W, Xp, Xnp, Z, y, w, offx, offz, tau, false, gs1, gt1, nullp, du, dv, gi, bad);
    unit_h(g, ms, mt - eps, sig_u, sig_v, re_infl, theta, s, W, Xp, Xnp, Z, y, w, offx, offz, tau, false, gs2, gt2, nullp, du, dv, gi, bad);
    if (!bad) { double htt = (gt1 - gt2) / (2 * eps); if (htt < 0) sc_t = 1.0 / std::sqrt(-htt); }
  }
  bad = false;
}

// core: marginal log-likelihood (sum over units), gradient (length npar + nre),
// per-unit scores (G x (npar + nre)), and posterior modes; mode = 0 nll only,
// 1 gradient, 2 scores
void re_core(NumericVector theta_full, NumericMatrix Xp, NumericMatrix Xnp, NumericMatrix Z,
             IntegerVector y, NumericVector w, NumericVector offx, NumericVector offz,
             int J, int link, int k, bool corr, bool tau_incr, IntegerVector unit, int G, bool re_infl,
             NumericVector gh_x, NumericVector gh_w, int mode,
             double &nll, std::vector<double> &grad, NumericMatrix *scores, NumericMatrix *modes) {
  Spec s = make_spec(y.size(), J, Xp.ncol(), Xnp.ncol(), Z.ncol(), link, k, corr, tau_incr);
  int nre = re_infl ? 2 : 1;
  if (theta_full.size() != s.npar + nre) stop("theta has length %d; expected %d", (int)theta_full.size(), s.npar + nre);
  const double *theta = theta_full.begin();
  double sig_u = std::exp(theta[s.npar]), sig_v = re_infl ? std::exp(theta[s.npar + 1]) : 0.0;
  std::vector<double> tau; get_tau(theta, s, tau);
  REWork W = make_rework(unit, G);
  int Q = gh_x.size(), ntot = s.npar + nre;
  grad.assign(ntot, 0.0);
  std::vector<double> gi(s.npar), gfix(s.npar), gq(ntot);
  std::vector<double> logw(Q * (re_infl ? Q : 1)), hval(Q * (re_infl ? Q : 1));
  std::vector<std::vector<double> > gnode;
  if (mode > 0) gnode.assign(Q * (re_infl ? Q : 1), std::vector<double>(ntot));
  nll = 0.0; bool bad = false;
  const double SQRT2 = 1.4142135623730951;
  for (int g = 0; g < G; g++) {
    double ms, mt, sc_s, sc_t;
    unit_mode(g, sig_u, sig_v, re_infl, theta, s, W, Xp, Xnp, Z, y, w, offx, offz, tau, gi, ms, mt, sc_s, sc_t, bad);
    if (modes) { (*modes)(g, 0) = ms * sig_u; (*modes)(g, 1) = re_infl ? mt * sig_v : 0.0; (*modes)(g, 2) = sc_s * sig_u; (*modes)(g, 3) = re_infl ? sc_t * sig_v : 0.0; }
    int nq = re_infl ? Q * Q : Q; double mx = R_NegInf;
    for (int a = 0; a < Q; a++) {
      for (int b = 0; b < (re_infl ? Q : 1); b++) {
        int qq = re_infl ? a * Q + b : a;
        double sv = ms + SQRT2 * sc_s * gh_x[a];
        double tv = re_infl ? mt + SQRT2 * sc_t * gh_x[b] : 0.0;
        double dhs, dht, du, dv;
        double h = unit_h(g, sv, tv, sig_u, sig_v, re_infl, theta, s, W, Xp, Xnp, Z, y, w, offx, offz, tau,
                          mode > 0, dhs, dht, gfix.data(), du, dv, gi, bad);
        if (bad) { h = R_NegInf; bad = false; }
        double lw = std::log(gh_w[a]) + gh_x[a] * gh_x[a] + (re_infl ? std::log(gh_w[b]) + gh_x[b] * gh_x[b] : 0.0);
        logw[qq] = lw; hval[qq] = h;
        if (h + lw > mx) mx = h + lw;
        if (mode > 0) {
          for (int m = 0; m < s.npar; m++) gnode[qq][m] = gfix[m];
          gnode[qq][s.npar] = du;
          if (re_infl) gnode[qq][s.npar + 1] = dv;
        }
      }
    }
    if (!R_finite(mx)) { nll = 1e10; return; }
    double sum = 0.0;
    for (int qq = 0; qq < nq; qq++) sum += std::exp(hval[qq] + logw[qq] - mx);
    // log L_g = log(sqrt(2) sc_s [sqrt(2) sc_t]) + mx + log(sum) - (1/2) log(2 pi) per dim [from phi], constants dropped consistently:
    // h carried -s^2/2 (and -t^2/2): log phi(s) = -s^2/2 - 0.5 log(2 pi)
    double lg = std::log(SQRT2 * sc_s) + (re_infl ? std::log(SQRT2 * sc_t) : 0.0) + mx + std::log(sum) - 0.5 * std::log(2 * M_PI) * nre;
    nll -= lg;
    if (mode > 0) {
      for (int m = 0; m < ntot; m++) gq[m] = 0.0;
      for (int qq = 0; qq < nq; qq++) {
        double pw = std::exp(hval[qq] + logw[qq] - mx) / sum;
        for (int m = 0; m < ntot; m++) gq[m] += pw * gnode[qq][m];
      }
      for (int m = 0; m < ntot; m++) grad[m] -= gq[m];
      if (scores) for (int m = 0; m < ntot; m++) (*scores)(g, m) = gq[m];
    }
  }
  if (!R_finite(nll)) nll = 1e10;
}

} // namespace

// [[Rcpp::export]]
double iord_re_nll_cpp(NumericVector theta, NumericMatrix Xp, NumericMatrix Xnp, NumericMatrix Z,
                       IntegerVector y, NumericVector w, NumericVector offx, NumericVector offz,
                       int J, int link, int k, bool corr, bool tau_incr,
                       IntegerVector unit, int G, bool re_infl, NumericVector gh_x, NumericVector gh_w) {
  double nll; std::vector<double> grad;
  re_core(theta, Xp, Xnp, Z, y, w, offx, offz, J, link, k, corr, tau_incr, unit, G, re_infl, gh_x, gh_w, 0, nll, grad, NULL, NULL);
  return nll;
}

// [[Rcpp::export]]
NumericVector iord_re_grad_cpp(NumericVector theta, NumericMatrix Xp, NumericMatrix Xnp, NumericMatrix Z,
                               IntegerVector y, NumericVector w, NumericVector offx, NumericVector offz,
                               int J, int link, int k, bool corr, bool tau_incr,
                               IntegerVector unit, int G, bool re_infl, NumericVector gh_x, NumericVector gh_w) {
  double nll; std::vector<double> grad;
  re_core(theta, Xp, Xnp, Z, y, w, offx, offz, J, link, k, corr, tau_incr, unit, G, re_infl, gh_x, gh_w, 1, nll, grad, NULL, NULL);
  NumericVector out(grad.begin(), grad.end());
  if (nll >= 1e10) std::fill(out.begin(), out.end(), 0.0);
  return out;
}

// per-unit scores (G x npar_total) and posterior modes/scales (G x 4:
// mode_u, mode_v, sd_u, sd_v on the natural scale)
// [[Rcpp::export]]
List iord_re_scores_cpp(NumericVector theta, NumericMatrix Xp, NumericMatrix Xnp, NumericMatrix Z,
                        IntegerVector y, NumericVector w, NumericVector offx, NumericVector offz,
                        int J, int link, int k, bool corr, bool tau_incr,
                        IntegerVector unit, int G, bool re_infl, NumericVector gh_x, NumericVector gh_w) {
  double nll; std::vector<double> grad;
  int nre = re_infl ? 2 : 1;
  NumericMatrix S(G, theta.size()), M(G, 4);
  re_core(theta, Xp, Xnp, Z, y, w, offx, offz, J, link, k, corr, tau_incr, unit, G, re_infl, gh_x, gh_w, 2, nll, grad, &S, &M);
  (void)nre;
  return List::create(_["scores"] = S, _["modes"] = M, _["nll"] = nll);
}

// Marginal (population-averaged) category probabilities, integrating the random
// intercept(s) out by Gauss-Hermite quadrature per observation, plus the
// conditional probabilities at u = v = 0.
// [[Rcpp::export]]
List iord_re_probs_cpp(NumericVector theta, NumericMatrix Xp, NumericMatrix Xnp, NumericMatrix Z,
                       NumericVector offx, NumericVector offz,
                       int J, int link, int k, bool corr, bool tau_incr, bool re_infl,
                       NumericVector gh_x, NumericVector gh_w) {
  int n = Xp.nrow();
  Spec s = make_spec(n, J, Xp.ncol(), Xnp.ncol(), Z.ncol(), link, k, corr, tau_incr);
  int nre = re_infl ? 2 : 1;
  if (theta.size() != s.npar + nre) stop("theta has length %d; expected %d", (int)theta.size(), s.npar + nre);
  double sig_u = std::exp(theta[s.npar]), sig_v = re_infl ? std::exp(theta[s.npar + 1]) : 0.0;
  std::vector<double> tau; get_tau(theta.begin(), s, tau);
  int Q = gh_x.size();
  NumericMatrix prob(n, J), prob_out(n, J), cprob(n, J), cprob_out(n, J);
  NumericVector q(n), cq(n);
  std::vector<double> pr(J), po(J);
  const double SQRT2 = 1.4142135623730951, ISQRTPI = 0.5641895835477563;
  for (int i = 0; i < n; i++) {
    double qi, ai;
    cell_probs_all(i, theta.begin(), s, Xp, Xnp, Z, offx[i], offz[i], tau, pr.data(), po.data(), qi, ai, NULL);
    for (int j = 0; j < J; j++) { cprob(i, j) = pr[j]; cprob_out(i, j) = po[j]; prob(i, j) = 0.0; prob_out(i, j) = 0.0; }
    cq[i] = qi; q[i] = 0.0;
    for (int a = 0; a < Q; a++) {
      for (int b = 0; b < (re_infl ? Q : 1); b++) {
        double wt = gh_w[a] * ISQRTPI * (re_infl ? gh_w[b] * ISQRTPI : 1.0);
        double ou = offx[i] + sig_u * SQRT2 * gh_x[a];
        double ov = offz[i] + (re_infl ? sig_v * SQRT2 * gh_x[b] : 0.0);
        cell_probs_all(i, theta.begin(), s, Xp, Xnp, Z, ou, ov, tau, pr.data(), po.data(), qi, ai, NULL);
        for (int j = 0; j < J; j++) { prob(i, j) += wt * pr[j]; prob_out(i, j) += wt * po[j]; }
        q[i] += wt * qi;
      }
    }
  }
  return List::create(_["prob"] = prob, _["prob_out"] = prob_out, _["q"] = q,
                      _["cprob"] = cprob, _["cprob_out"] = cprob_out, _["cq"] = cq,
                      _["tau"] = NumericVector(tau.begin(), tau.end()),
                      _["rho"] = corr ? std::tanh(theta[s.off_r]) : 0.0, _["sigma_u"] = sig_u, _["sigma_v"] = sig_v);
}
