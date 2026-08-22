## ---------------------------------------------------------------------------
## The d/p/q/r family for the (inflated) ordered probit / logit response
## distribution: probability mass, cumulative probability, quantile, and random
## draws of the ordered outcome given its linear predictors and parameters --
## or taken from a fitted model (optionally at new covariate values).
## ---------------------------------------------------------------------------

## the n x J probability matrix of the response given linear predictors
## eta (n), cutpoints tau (J-1), and -- for inflated models -- the split
## linear predictor a (n, or n x (J-1) for a category-specific split), the
## inflated category index k (0-based), and rho (scalar or length J-1)
.iord_pmf <- function(eta, tau, a = NULL, k = NULL, link = c("probit", "logit"), rho = 0) {
  link <- match.arg(link)
  Fcdf <- if (link == "probit") stats::pnorm else stats::plogis
  eta <- as.numeric(eta); n <- length(eta); J <- length(tau) + 1L
  if (any(diff(tau) <= 0)) stop("'tau' must be strictly increasing.")
  B <- outer(eta, tau, function(e, t) t - e)                       # n x (J-1): b_ij = tau_j - eta_i
  cum <- cbind(0, Fcdf(B), 1)                                       # n x (J+1)
  pi <- cum[, -1L, drop = FALSE] - cum[, -(J + 1L), drop = FALSE]   # n x J
  if (is.null(a) || is.null(k)) return(pi)
  k <- as.integer(k); if (k < 0L || k > J - 1L) stop("'k' must be a 0-based category index.")
  A <- as.matrix(a); if (nrow(A) == 1L && n > 1L) A <- A[rep(1L, n), , drop = FALSE]
  if (nrow(A) != n) stop("'a' must have one row (or element) per element of 'eta'.")
  nsplit <- ncol(A)
  if (!nsplit %in% c(1L, J - 1L)) stop("'a' must be a vector (common split) or an n x (J - 1) matrix (one split equation per non-inflated category).")
  if (any(rho != 0) && link != "probit") stop("'rho' is only defined for the probit link.")
  if (!length(rho) %in% c(1L, nsplit)) stop("'rho' must have length 1 or one entry per split equation.")
  rho <- rep_len(rho, nsplit)
  split_of <- function(j) if (nsplit == 1L) 1L else (if (j < k) j else j - 1L) + 1L   # j is 0-based
  R <- matrix(0, n, J)                                              # regime-1 cell probabilities
  for (j in seq_len(J) - 1L) {
    if (nsplit > 1L && j == k) next
    c <- split_of(j); ac <- A[, c]; r <- rho[c]
    if (r == 0) { R[, j + 1L] <- Fcdf(ac) * pi[, j + 1L] } else {
      lo <- if (j > 0L) B[, j] else rep(-Inf, n); hi <- if (j < J - 1L) B[, j + 1L] else rep(Inf, n)
      Ghi <- ifelse(is.finite(hi), pbvn_cpp(ac, hi, -r), stats::pnorm(ac))
      Glo <- ifelse(is.finite(lo), pbvn_cpp(ac, lo, -r), 0)
      R[, j + 1L] <- Ghi - Glo
    }
  }
  P <- R
  if (nsplit == 1L) P[, k + 1L] <- R[, k + 1L] + (1 - Fcdf(A[, 1L]))
  else P[, k + 1L] <- 1 - rowSums(R[, -(k + 1L), drop = FALSE])
  P
}

## resolve the parameter arguments, from a fitted object when given
.iord_dist_args <- function(object, newdata, eta, tau, a, k, link, rho) {
  if (!is.null(object)) {
    if (!inherits(object, "iord")) stop("'object' must be a fitted iop-package model.")
    if (!is.null(object$re)) stop("The distribution functions use the fixed-effects linear predictors; random-intercept fits are not supported here (use predict()).")
    pr <- .iord_probs(object, newdata = newdata)
    eta <- if (ncol(object$Xnp)) stop("Non-parallel fits have a linear predictor per cutpoint; use predict(type = \"prob\").") else as.numeric(pr$eta[, 1L])
    tau <- object$cutpoints; link <- object$link
    if (object$inflated) { a <- pr$a; k <- object$k; rho <- if (object$correlated) object$rho else 0 } else { a <- NULL; k <- NULL; rho <- 0 }
    labels <- object$levels
  } else {
    if (is.null(eta) || is.null(tau)) stop("Supply either 'object' or 'eta' and 'tau'.")
    labels <- NULL
  }
  list(eta = eta, tau = tau, a = a, k = k, link = link, rho = rho, labels = labels)
}

#' Distribution functions of the (inflated) ordered response
#'
#' Probability mass (`diord`), cumulative probability (`piord`), quantile
#' (`qiord`), and random generation (`riord`) for the ordered outcome of the
#' models in this package, given the outcome linear predictor `eta`, the
#' cutpoints `tau`, and -- for inflated models -- the inflation linear
#' predictor(s) `a`, the inflated category `k`, and the error correlation
#' `rho`; or taken from a fitted model (`object`, optionally at `newdata`).
#' Categories are indexed `0, ..., J - 1` (the order of the fitted levels).
#'
#' @details With `a = NULL` the distribution is the plain ordered probit or
#'   logit, \eqn{P(y = j) = F(\tau_j - \eta) - F(\tau_{j-1} - \eta)}. With a
#'   vector `a` it is the inflated model of [iop()] / [iol()],
#'   \eqn{P(y = j) = F(a)\,\pi_j + 1\{j = k\}[1 - F(a)]} (with the bivariate
#'   normal rectangle probabilities when `rho != 0`), and with an
#'   `n x (J - 1)` matrix `a` it is the category-specific split model
#'   (`split = "category"`), one column per non-inflated category in order.
#'   `qiord()` returns the smallest category whose cumulative probability
#'   reaches `p`; `riord()` draws categories by inversion. The functions are
#'   vectorized over `eta` (recycling `x`, `q`, `p` against it); [riop()]
#'   remains the data-generating simulator that also draws covariates.
#'
#' @param x,q Vector of categories (0-based indices, or level labels when
#'   `object` is given).
#' @param p Vector of probabilities.
#' @param n Number of draws (one per element of `eta`; a scalar `n` with a
#'   single `eta` gives `n` draws).
#' @param eta Outcome linear predictor \eqn{x'\beta} (numeric vector).
#' @param tau Cutpoints, strictly increasing (length J - 1).
#' @param a Inflation linear predictor \eqn{z'\gamma}: a vector (common
#'   split) or an n x (J - 1) matrix (category-specific split); `NULL` for the
#'   plain ordered model.
#' @param k The inflated category, a 0-based index (or a level label when
#'   `object` is given); `NULL` for the plain ordered model.
#' @param link `"probit"` or `"logit"`.
#' @param rho Error correlation (probit only; a vector with one entry per
#'   split equation under a category-specific split).
#' @param object Optional fitted `"iord"` object from which `eta`, `tau`,
#'   `a`, `k`, `link`, and `rho` are taken (fixed-effects fits only).
#' @param newdata Optional data frame of covariate values for `object`
#'   (default: the estimation data).
#' @param log,log.p,lower.tail As in the base distribution functions.
#' @return `diord`: probabilities P(y = x); `piord`: P(y <= q); `qiord`:
#'   categories (0-based, or labels when `object` is given); `riord`: drawn
#'   categories. For `object`-based calls the length is the number of rows of
#'   `newdata` (or of the estimation data), recycling `x`/`q`/`p`.
#' @examples
#' ## plain ordered probit, one observation
#' diord(0:2, eta = 0.3, tau = c(-0.5, 0.8))
#' piord(1, eta = 0.3, tau = c(-0.5, 0.8))
#' ## zero-inflated ordered probit: a split probability of F(0.4) = 0.66
#' diord(0:2, eta = 0.3, tau = c(-0.5, 0.8), a = 0.4, k = 0)
#' diord(0:2, eta = 0.3, tau = c(-0.5, 0.8), a = 0.4, k = 0, rho = -0.5)
#' qiord(c(0.1, 0.5, 0.9), eta = 0.3, tau = c(-0.5, 0.8), a = 0.4, k = 0)
#' table(riord(1000, eta = 0.3, tau = c(-0.5, 0.8), a = 0.4, k = 0))
#' ## from a fitted model
#' data(bp)
#' m <- iop(violence ~ loggdppc + parliament + disaster | loggdppc + parliament, data = bp,
#'          inflate = "bottom")
#' head(diord("none", object = m))                      # P(y = none) for each observation
#' head(piord("repression", object = m))                # P(y <= repression)
#' qiord(0.5, object = m, newdata = bp[1:5, ])          # median category at five profiles
#' @seealso [riop()] -- not the low-level sampler: it simulates whole data
#'   sets (covariates included) from a chosen data-generating process, whereas
#'   `riord()` draws the response given linear predictors; [predict.iord()],
#'   [simulate.iord()]
#' @family simulation and diagnostics
#' @name iord-distribution
#' @export
diord <- function(x, eta = NULL, tau = NULL, a = NULL, k = NULL, link = c("probit", "logit"), rho = 0,
                  object = NULL, newdata = NULL, log = FALSE) {
  link <- match.arg(link)
  ar <- .iord_dist_args(object, newdata, eta, tau, a, k, link, rho)
  P <- .iord_pmf(ar$eta, ar$tau, ar$a, ar$k, ar$link, ar$rho)
  xi <- .iord_cat_index(x, ar$labels, ncol(P))
  n <- nrow(P); xi <- rep_len(xi, max(n, length(xi)))
  if (length(xi) > n) P <- P[rep_len(seq_len(n), length(xi)), , drop = FALSE]
  out <- P[cbind(seq_along(xi), xi + 1L)]
  out[is.na(xi)] <- 0
  if (log) log(out) else out
}

#' @rdname iord-distribution
#' @export
piord <- function(q, eta = NULL, tau = NULL, a = NULL, k = NULL, link = c("probit", "logit"), rho = 0,
                  object = NULL, newdata = NULL, lower.tail = TRUE, log.p = FALSE) {
  link <- match.arg(link)
  ar <- .iord_dist_args(object, newdata, eta, tau, a, k, link, rho)
  P <- .iord_pmf(ar$eta, ar$tau, ar$a, ar$k, ar$link, ar$rho)
  cum <- t(apply(P, 1L, cumsum)); if (ncol(P) == 1L) cum <- matrix(cum, ncol = 1L)
  qi <- .iord_cat_index(q, ar$labels, ncol(P), allow_outside = TRUE)
  n <- nrow(P); qi <- rep_len(qi, max(n, length(qi)))
  if (length(qi) > n) cum <- cum[rep_len(seq_len(n), length(qi)), , drop = FALSE]
  out <- ifelse(qi < 0, 0, ifelse(qi >= ncol(P) - 1L, 1, cum[cbind(seq_along(qi), pmax(pmin(qi, ncol(P) - 1L), 0) + 1L)]))
  if (!lower.tail) out <- 1 - out
  if (log.p) log(out) else out
}

#' @rdname iord-distribution
#' @export
qiord <- function(p, eta = NULL, tau = NULL, a = NULL, k = NULL, link = c("probit", "logit"), rho = 0,
                  object = NULL, newdata = NULL, lower.tail = TRUE, log.p = FALSE) {
  link <- match.arg(link)
  ar <- .iord_dist_args(object, newdata, eta, tau, a, k, link, rho)
  P <- .iord_pmf(ar$eta, ar$tau, ar$a, ar$k, ar$link, ar$rho)
  if (log.p) p <- exp(p); if (!lower.tail) p <- 1 - p
  if (any(p < 0 | p > 1, na.rm = TRUE)) stop("'p' must be in [0, 1].")
  cum <- t(apply(P, 1L, cumsum)); if (ncol(P) == 1L) cum <- matrix(cum, ncol = 1L)
  n <- nrow(P); p <- rep_len(p, max(n, length(p)))
  if (length(p) > n) cum <- cum[rep_len(seq_len(n), length(p)), , drop = FALSE]
  out <- vapply(seq_along(p), function(i) { j <- which(cum[i, ] >= p[i] - 1e-12)[1L]; if (is.na(j)) ncol(P) else j }, numeric(1)) - 1
  if (!is.null(ar$labels)) factor(ar$labels[out + 1L], levels = ar$labels, ordered = TRUE) else as.integer(out)
}

#' @rdname iord-distribution
#' @export
riord <- function(n, eta = NULL, tau = NULL, a = NULL, k = NULL, link = c("probit", "logit"), rho = 0,
                  object = NULL, newdata = NULL) {
  link <- match.arg(link)
  ar <- .iord_dist_args(object, newdata, eta, tau, a, k, link, rho)
  P <- .iord_pmf(ar$eta, ar$tau, ar$a, ar$k, ar$link, ar$rho)
  if (nrow(P) == 1L && n > 1L) P <- P[rep(1L, n), , drop = FALSE]
  if (nrow(P) != n) stop("'n' must equal the number of linear predictors (rows), or 'eta' must be a single value.")
  cum <- t(apply(P, 1L, cumsum)); if (ncol(P) == 1L) cum <- matrix(cum, ncol = 1L)
  u <- stats::runif(n); out <- integer(n)
  for (j in seq_len(ncol(P) - 1L)) out <- out + (u > cum[, j])
  if (!is.null(ar$labels)) factor(ar$labels[out + 1L], levels = ar$labels, ordered = TRUE) else out
}

## category argument -> 0-based index (labels allowed when `labels` known)
.iord_cat_index <- function(x, labels, J, allow_outside = FALSE) {
  if (is.factor(x)) x <- as.character(x)
  if (is.character(x)) {
    if (is.null(labels)) stop("Category labels need a fitted 'object'; otherwise give 0-based indices.")
    xi <- match(x, labels) - 1L
    if (anyNA(xi)) stop("Unknown category label(s): ", paste(unique(x[is.na(xi)]), collapse = ", "))
    return(xi)
  }
  xi <- as.integer(round(x))
  if (!allow_outside && any(!is.na(xi) & (xi < 0L | xi > J - 1L))) xi[xi < 0L | xi > J - 1L] <- NA_integer_
  xi
}
