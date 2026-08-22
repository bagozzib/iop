## ---------------------------------------------------------------------------
## Model comparison: Vuong tests (with AIC/BIC corrections), likelihood-ratio
## tests for nested pairs, the inflation test wrapper, and a side-by-side
## fit table.
## ---------------------------------------------------------------------------

## per-observation (weighted) log-likelihood contributions of an iord fit
.iord_lli <- function(object) {
  object$weights * log(object$fitted.values[cbind(seq_len(object$n), object$y + 1L)])
}

#' Vuong test for non-nested (or boundary-nested) model comparison
#'
#' The Vuong (1989) test compares two models fit to the same observations by
#' the mean and dispersion of the per-observation log-likelihood differences.
#' The inflated ordered models reduce to the plain ordered model only in the
#' limit \eqn{z'\gamma \to \infty} (every unit in the ordered regime), a point
#' outside the parameter space, so the likelihood-ratio test has no standard
#' distribution there and the Vuong test is the comparison used in this
#' literature (Harris and Zhao 2007; Bagozzi et al. 2015). The raw statistic
#' and the AIC- and BIC-corrected versions (which penalize the model with more
#' parameters) are reported, as in `pscl::vuong()`.
#'
#' @param m1,m2 Two fitted `"iord"` objects on the same data (same response
#'   and observations).
#' @return An object of class `"vuong"`: a data frame with one row per
#'   correction (`raw`, `AIC`, `BIC`) giving the statistic, the one-sided
#'   p-value that `m1` is closer to the truth, the one-sided p-value that `m2`
#'   is, and the two-sided p-value; positive statistics favor `m1`.
#' @references Vuong, Q.H. (1989). Likelihood ratio tests for model selection
#'   and non-nested hypotheses. \emph{Econometrica}, 57, 307-333.
#' @examples
#' set.seed(3)
#' d <- riop(600, beta = c(0.8, -0.5), tau = c(-0.6, 0.7), gamma = c(0.3, 1), inflate = "bottom")
#' vuong(iop(y ~ x1 + x2 | z1, d, inflate = "bottom"), oprobit(y ~ x1 + x2, d))
#' @seealso [inflation_test()], [lr_test()], [compare_models()]
#' @family model comparison
#' @export
vuong <- function(m1, m2) {
  if (!inherits(m1, "iord") || !inherits(m2, "iord")) stop("'m1' and 'm2' must be fitted iop-package models.")
  if (m1$n != m2$n || !identical(m1$y, m2$y))
    stop("The two models must be fit to the same observations (same response rows).")
  l1 <- .iord_lli(m1); l2 <- .iord_lli(m2); n <- m1$n
  m <- l1 - l2
  adj <- c(raw = 0, AIC = (m1$df - m2$df), BIC = (m1$df - m2$df) * log(n) / 2)
  stat <- vapply(adj, function(a) (sum(m) - a) / (sqrt(n) * stats::sd(m)), numeric(1))
  out <- data.frame(correction = names(adj), statistic = stat,
                    p_m1_better = stats::pnorm(stat, lower.tail = FALSE),
                    p_m2_better = stats::pnorm(stat),
                    p_two_sided = 2 * stats::pnorm(-abs(stat)), row.names = NULL)
  attr(out, "models") <- c(deparse(substitute(m1))[1L], deparse(substitute(m2))[1L])
  attr(out, "labels") <- c(.model_title(m1), .model_title(m2))
  class(out) <- c("vuong", "data.frame")
  out
}

#' @export
print.vuong <- function(x, digits = 3, ...) {
  nm <- attr(x, "models"); lb <- attr(x, "labels")
  cat("Vuong test:  m1 =", nm[1], "[", lb[1], "]\n             m2 =", nm[2], "[", lb[2], "]\n")
  cat("positive statistics favor m1\n\n")
  y <- as.data.frame(x); y[-1] <- lapply(y[-1], round, digits)
  print.data.frame(y, row.names = FALSE)
  invisible(x)
}

#' Likelihood-ratio test for nested ordered / inflated ordered fits
#'
#' For pairs in which the restricted model is an interior special case of the
#' full one: a parallel vs a (partially) non-parallel fit of the same model, or
#' an uncorrelated inflated probit vs its correlated version (\eqn{\rho = 0}).
#' Not appropriate for an ordered vs an inflated ordered comparison, where the
#' restriction sits at infinity; use [vuong()] / [inflation_test()] there.
#'
#' @param restricted,full Two `"iord"` objects on the same data; `full` must
#'   have the larger log-likelihood and more parameters.
#' @return A data frame with the statistic, degrees of freedom, and p-value,
#'   of class `"lr_test"`.
#' @examples
#' set.seed(4)
#' d <- riop(500, beta = c(0.8, -0.5), tau = c(-0.6, 0.7))
#' lr_test(ologit(y ~ x1 + x2, d), ologit(y ~ x1 + x2, d, parallel = FALSE))
#' @seealso [vuong()], [compare_models()], [parallel_test()]
#' @family model comparison
#' @export
lr_test <- function(restricted, full) {
  if (!inherits(restricted, "iord") || !inherits(full, "iord")) stop("Both arguments must be fitted iop-package models.")
  if (restricted$n != full$n || !identical(restricted$y, full$y)) stop("The two models must be fit to the same observations.")
  df <- full$df - restricted$df
  if (df <= 0) stop("'full' must have more parameters than 'restricted'.")
  if (restricted$inflated != full$inflated)
    stop("An ordered vs inflated-ordered comparison is not a standard nested test; use vuong() or inflation_test().")
  if (restricted$link != full$link) stop("The two models use different links; they are not nested.")
  if (restricted$inflated && !identical(restricted$k, full$k))
    stop("The two models inflate different categories; they are not nested (use vuong()).")
  if (!identical(is.null(restricted$re), is.null(full$re)) && !is.null(restricted$re))
    stop("A random-intercept model is not nested in a model without it; fit the restriction explicitly.")
  stat <- 2 * (full$loglik - restricted$loglik)
  if (stat < -1e-6) warning("The restricted model has the higher log-likelihood; the fits may not be nested or one did not converge.")
  out <- data.frame(statistic = max(stat, 0), df = df, p.value = stats::pchisq(max(stat, 0), df, lower.tail = FALSE))
  class(out) <- c("lr_test", "data.frame")
  out
}

#' @export
print.lr_test <- function(x, digits = 4, ...) {
  cat("Likelihood-ratio test\n")
  cat(sprintf("  LR = %.*f on %d df, p = %s\n", digits, x$statistic, x$df, format.pval(x$p.value, digits = digits)))
  invisible(x)
}

## the uninflated counterpart of an inflated fit on its own design (same
## random-intercept structure): the baseline stored by the engine, or a refit
.refit_uninflated <- function(object) {
  sp0 <- .sp_strip(object$spec, inflated = FALSE)
  D0 <- .iord_design_of(object); D0$Z <- matrix(0, object$n, 0L); D0$offz <- rep(0, object$n)
  fn <- .iord_fns(D0, sp0)
  if (!is.null(object$theta_uninflated)) {
    th <- object$theta_uninflated
    return(list(loglik = -fn$nll(th), df = length(th), prob = fn$probs(th)$prob, theta = th))
  }
  best <- .iord_fit_spec(D0, sp0, 1000, 1e-10)
  if (is.null(best)) stop("The uninflated counterpart could not be fit.")
  pr <- fn$probs(best$theta)
  list(loglik = -best$value, df = length(best$theta), prob = pr$prob, theta = best$theta)
}

#' Test for category inflation
#'
#' Compares an inflated ordered fit with the plain ordered model of the same
#' link on the same design (refit internally), reporting the Vuong test with
#' its AIC and BIC corrections and the information criteria. A likelihood-ratio
#' test is deliberately not reported: the plain ordered model is the limit of
#' the inflated one as the inflation intercept tends to infinity, outside the
#' parameter space, so the usual chi-squared reference does not apply.
#'
#' @param object An `"iop"` or `"iol"` fit.
#' @return A list of class `"inflation_test"` with the Vuong table (`vuong`),
#'   the log-likelihoods and information criteria of both models (`fit`), and
#'   the inflated-category share.
#' @examples
#' set.seed(5)
#' d <- riop(700, beta = c(0.8, -0.5), tau = c(-0.6, 0.7), gamma = c(0.3, 1), inflate = "top")
#' inflation_test(iop(y ~ x1 + x2 | z1, d, inflate = "top"))
#' @seealso [vuong()], [lr_test()]
#' @family model comparison
#' @export
inflation_test <- function(object) {
  if (!inherits(object, "iord") || !object$inflated) stop("'object' must be an iop() or iol() fit.")
  u <- .refit_uninflated(object)
  n <- object$n
  l1 <- .iord_lli(object)
  l2 <- object$weights * log(u$prob[cbind(seq_len(n), object$y + 1L)])
  m <- l1 - l2
  adj <- c(raw = 0, AIC = (object$df - u$df), BIC = (object$df - u$df) * log(n) / 2)
  stat <- vapply(adj, function(a) (sum(m) - a) / (sqrt(n) * stats::sd(m)), numeric(1))
  vt <- data.frame(correction = names(adj), statistic = stat,
                   p_inflated_better = stats::pnorm(stat, lower.tail = FALSE),
                   p_ordered_better = stats::pnorm(stat), p_two_sided = 2 * stats::pnorm(-abs(stat)), row.names = NULL)
  fit <- data.frame(model = c(.model_title(object), paste(if (object$link == "probit") "Ordered probit" else "Ordered logit", "(uninflated)")),
                    logLik = c(object$loglik, u$loglik), df = c(object$df, u$df),
                    AIC = c(-2 * object$loglik + 2 * object$df, -2 * u$loglik + 2 * u$df),
                    BIC = c(-2 * object$loglik + log(n) * object$df, -2 * u$loglik + log(n) * u$df), row.names = NULL)
  structure(list(vuong = vt, fit = fit, inflate = object$inflate,
                 share = stats::weighted.mean(object$y == object$k, object$weights)), class = "inflation_test")
}

#' @export
print.inflation_test <- function(x, digits = 3, ...) {
  cat(sprintf("Inflation test: inflated category \"%s\" (observed share %.3f)\n\n", x$inflate, x$share))
  f <- x$fit; f[-1] <- lapply(f[-1], round, 2); print.data.frame(f, row.names = FALSE)
  cat("\nVuong test, inflated vs uninflated (positive favors the inflated model):\n")
  v <- x$vuong; v[-1] <- lapply(v[-1], round, digits); print.data.frame(v, row.names = FALSE)
  invisible(x)
}

#' Side-by-side fit statistics for ordered / inflated ordered models
#'
#' @param ... Named `"iord"` fits.
#' @return A data frame with one row per model: model label, log-likelihood,
#'   degrees of freedom, AIC, BIC, N, and the inflated category (if any),
#'   sorted as supplied.
#' @examples
#' set.seed(6)
#' d <- riop(500, beta = c(0.8, -0.5), tau = c(-0.6, 0.7), gamma = c(0.3, 1), inflate = "bottom")
#' compare_models(op = oprobit(y ~ x1 + x2, d), ziop = iop(y ~ x1 + x2 | z1, d, inflate = "bottom"))
#' @seealso [vuong()], [lr_test()], [glance.iord()]
#' @family model comparison
#' @export
compare_models <- function(...) {
  fits <- list(...)
  if (!length(fits)) stop("Supply at least one fitted model.")
  if (!all(vapply(fits, inherits, logical(1), "iord"))) stop("All arguments must be fitted iop-package models.")
  nm <- names(fits); if (is.null(nm)) nm <- paste0("model", seq_along(fits))
  nm[!nzchar(nm)] <- paste0("model", which(!nzchar(nm)))
  out <- data.frame(model = nm,
                    type = vapply(fits, .model_title, character(1)),
                    logLik = vapply(fits, function(f) f$loglik, numeric(1)),
                    df = vapply(fits, function(f) f$df, integer(1)),
                    AIC = vapply(fits, function(f) -2 * f$loglik + 2 * f$df, numeric(1)),
                    BIC = vapply(fits, function(f) -2 * f$loglik + log(f$n) * f$df, numeric(1)),
                    N = vapply(fits, function(f) f$n, integer(1)),
                    row.names = NULL, stringsAsFactors = FALSE)
  out
}
