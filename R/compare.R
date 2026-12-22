## ---------------------------------------------------------------------------
## Model comparison: Vuong tests (with AIC/BIC corrections), likelihood-ratio
## tests for nested pairs, the inflation test wrapper, and a side-by-side
## fit table.
## ---------------------------------------------------------------------------

## per-observation (weighted) log-likelihood contributions of an iord fit
.iord_lli <- function(object) {
  object$weights * log(object$fitted.values[cbind(seq_len(object$n), object$y + 1L)])
}

## Vuong statistics (raw, AIC- and BIC-corrected) from two vectors of WEIGHTED
## per-observation log-likelihood contributions. The weights are frequency
## weights: the statistic equals the one computed on the duplicated rows, so
## the effective sample size is the weight total N, the per-row difference is
## the unweighted d_i = (l1_i - l2_i) / w_i, and its mean and variance are
## weighted (variance with the duplicated-rows divisor N - 1).
.vuong_stat <- function(l1, l2, w, ddf) {
  keep <- w > 0
  w <- w[keep]; d <- (l1[keep] - l2[keep]) / w
  N <- sum(w); mu <- sum(w * d) / N
  v <- sum(w * (d - mu)^2) / (N - 1)
  adj <- c(raw = 0, AIC = ddf, BIC = ddf * log(N) / 2)
  list(stat = vapply(adj, function(a) (N * mu - a) / sqrt(N * v), numeric(1)), N = N)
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
  if (m1$n != m2$n || !identical(m1$y, m2$y) || !identical(rownames(m1$data), rownames(m2$data)))
    stop("The two models must be fit to the same observations (same data rows and response).")
  vs <- .vuong_stat(.iord_lli(m1), .iord_lli(m2), m1$weights, m1$df - m2$df)
  stat <- vs$stat
  out <- data.frame(correction = names(stat), statistic = stat,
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
  if (restricted$n != full$n || !identical(restricted$y, full$y) || !identical(rownames(restricted$data), rownames(full$data)))
    stop("The two models must be fit to the same observations (same data rows and response).")
  df <- full$df - restricted$df
  if (df <= 0) stop("'full' must have more parameters than 'restricted'.")
  if (restricted$inflated != full$inflated)
    stop("An ordered vs inflated-ordered comparison is not a standard nested test; use vuong() or inflation_test().")
  if (restricted$link != full$link) stop("The two models use different links; they are not nested.")
  if (restricted$inflated && !identical(restricted$k, full$k))
    stop("The two models inflate different categories; they are not nested (use vuong()).")
  if (!identical(is.null(restricted$re), is.null(full$re)))
    stop("The test is not available between a fit with a random intercept and one without: a zero variance is on the ",
         "boundary of the parameter space, so the statistic is not chi-squared.")
  if (!.iord_nested(restricted, full))
    stop("'restricted' is not a special case of 'full'; the models are not nested (use vuong()).")
  stat <- 2 * (full$loglik - restricted$loglik)
  if (stat < -1e-6) warning("The restricted model has the higher log-likelihood; the fits may not be nested or one did not converge.")
  out <- data.frame(statistic = max(stat, 0), df = df, p.value = stats::pchisq(max(stat, 0), df, lower.tail = FALSE))
  class(out) <- c("lr_test", "data.frame")
  out
}

## is every restricted model a special case of the full one? Each design must lie
## in the column space of the full model's (the cutpoints absorb a constant)
.iord_nested <- function(r, f) {
  inside <- function(A, B) {
    if (!ncol(A)) return(TRUE)
    A <- scale(A, center = FALSE, scale = pmax(sqrt(colSums(A^2)), 1e-300)); B <- cbind(1, B)
    B <- scale(B, center = FALSE, scale = pmax(sqrt(colSums(B^2)), 1e-300))
    max(abs(qr.resid(qr(B), A))) < 1e-6
  }
  inside(r$Xnp, f$Xnp) && inside(cbind(r$Xp, r$Xnp), cbind(f$Xp, f$Xnp)) &&
    (!r$inflated || inside(r$Z, f$Z)) && !(r$correlated && !f$correlated) &&
    !(isTRUE(r$nsplit > 1L) && !isTRUE(f$nsplit > 1L))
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
#' its AIC and BIC corrections, the information criteria, and -- with
#' `boot > 0` -- a parametric-bootstrap likelihood-ratio test.
#'
#' @details The plain ordered model is the limit of the inflated one as the
#'   inflation intercept tends to infinity, a point on the boundary of the
#'   parameter space, so the classical chi-squared reference for the
#'   likelihood-ratio statistic does not apply (Andrews 2001). The applied
#'   literature has used the Vuong (1989) test for this comparison (Harris and
#'   Zhao 2007; Bagozzi et al. 2015), which is what `vuong` reports; Wilson
#'   (2015) and Dale and Sirchenko (2021) object that the two models are
#'   nested (the Vuong z-test is derived for non-nested or overlapping
#'   models), and Dale and Sirchenko's Monte Carlo finds the information
#'   criteria the most reliable selectors. The parametric bootstrap sidesteps
#'   the boundary problem directly: `boot` data sets are simulated from the
#'   fitted plain ordered model, both models are refit on each, and the
#'   p-value is the share of bootstrap likelihood-ratio statistics at least as
#'   large as the observed one (with the +1 correction). The data sets are
#'   simulated from estimated parameters, so the test is valid asymptotically.
#'   It costs `boot` inflated refits; 199
#'   is a reasonable default for a reported test. Not available for
#'   random-intercept fits.
#'
#' @param object An `"iop"` or `"iol"` fit.
#' @param boot Number of parametric-bootstrap replications for the
#'   likelihood-ratio test (0, the default, skips it).
#'   Each replication refits both models, so the cost is `boot` inflated fits
#'   and grows with the sample size (a few minutes for `bp` with `boot = 199`
#'   on one core; tens of minutes for samples of several thousand rows):
#'   use `cores =` to parallelize. A seed set before the call (`set.seed()`)
#'   makes the replications reproducible; sequential and parallel runs use
#'   different random streams. The simulated data sets are drawn independently
#'   from the fitted ordered model; a `cluster =` structure of the fit is not
#'   reproduced in the reference distribution.
#' @param cores Number of parallel workers for the bootstrap refits.
#' @return A list of class `"inflation_test"` with the Vuong table (`vuong`),
#'   the log-likelihoods and information criteria of both models (`fit`), the
#'   inflated-category share, and -- with `boot > 0` -- `lr` (the observed
#'   statistic, the bootstrap p-value, the number of replications, and the
#'   bootstrap statistics).
#' @references Andrews, D.W.K. (2001). Testing when a parameter is on the
#'   boundary of the maintained hypothesis. \emph{Econometrica}, 69, 683-734.
#'   Wilson, P. (2015). The misuse of the Vuong test for non-nested models to
#'   test for zero-inflation. \emph{Economics Letters}, 127, 51-53. Dale, D.
#'   and Sirchenko, A. (2021). Estimation of nested and zero-inflated ordered
#'   probit models. \emph{Stata Journal}, 21, 3-38.
#' @examples
#' set.seed(5)
#' d <- riop(700, beta = c(0.8, -0.5), tau = c(-0.6, 0.7), gamma = c(0.3, 1), inflate = "top")
#' m <- iop(y ~ x1 + x2 | z1, d, inflate = "top")
#' inflation_test(m)
#' \donttest{
#' inflation_test(m, boot = 99)       # parametric-bootstrap likelihood-ratio test
#' }
#' @seealso [vuong()], [lr_test()], [split_test()]
#' @family model comparison
#' @export
inflation_test <- function(object, boot = 0, cores = 1) {
  if (!inherits(object, "iord") || !object$inflated) stop("'object' must be an iop() or iol() fit.")
  u <- .refit_uninflated(object)
  n <- object$n
  l1 <- .iord_lli(object)
  l2 <- object$weights * log(u$prob[cbind(seq_len(n), object$y + 1L)])
  vs <- .vuong_stat(l1, l2, object$weights, object$df - u$df)
  stat <- vs$stat; N <- vs$N
  vt <- data.frame(correction = names(stat), statistic = stat,
                   p_inflated_better = stats::pnorm(stat, lower.tail = FALSE),
                   p_ordered_better = stats::pnorm(stat), p_two_sided = 2 * stats::pnorm(-abs(stat)), row.names = NULL)
  fit <- data.frame(model = c(.model_title(object), paste(if (object$link == "probit") "Ordered probit" else "Ordered logit", "(uninflated)")),
                    logLik = c(object$loglik, u$loglik), df = c(object$df, u$df),
                    AIC = c(-2 * object$loglik + 2 * object$df, -2 * u$loglik + 2 * u$df),
                    BIC = c(-2 * object$loglik + log(N) * object$df, -2 * u$loglik + log(N) * u$df), row.names = NULL)
  out <- list(vuong = vt, fit = fit, inflate = object$inflate,
              share = stats::weighted.mean(object$y == object$k, object$weights))
  boot <- as.integer(boot)
  if (boot > 0L && isTRUE(object$clustered))
    message("inflation_test(boot = ): the parametric bootstrap draws independent observations from the fitted ordered model; the cluster structure of the fit is not reproduced in the reference distribution.")
  if (boot > 0L) {
    if (!is.null(object$re)) stop("The bootstrap likelihood-ratio test is not available for random-intercept fits.")
    lr_obs <- max(2 * (object$loglik - u$loglik), 0)
    lr_b <- .inflation_boot_lr(object, u$prob, boot, cores)
    p <- (1 + sum(lr_b >= lr_obs - 1e-10, na.rm = TRUE)) / (sum(!is.na(lr_b)) + 1)
    out$lr <- list(statistic = lr_obs, df_diff = object$df - u$df, p.value = p, R = boot, n_ok = sum(!is.na(lr_b)), boot = lr_b)
  }
  structure(out, class = "inflation_test")
}

## parametric bootstrap of the LR statistic under the plain ordered model: draw
## responses from the fitted ordered probabilities, refit the inflated model
## (whose engine fits the ordered baseline first), and return 2 (ll1 - ll0)
.inflation_boot_lr <- function(object, prob0, boot, cores = 1) {
  yname <- all.vars(object$formula)[1L]
  orig <- object$data[[yname]]
  lev <- object$levels
  to_response <- function(yi) {                          # 0-based category index -> the response's type
    v <- lev[yi + 1L]
    if (is.factor(orig)) factor(v, levels = levels(orig), ordered = is.ordered(orig))
    else if (is.numeric(orig)) as.numeric(v) else if (is.logical(orig)) as.logical(v) else v
  }
  cum <- t(apply(prob0, 1L, cumsum)); n <- nrow(prob0); J <- ncol(prob0)
  one <- function(b) {
    u <- stats::runif(n); yb <- integer(n)
    for (j in seq_len(J - 1L)) yb <- yb + (u > cum[, j])
    d <- object$data; d[[yname]] <- to_response(yb)
    f <- tryCatch(suppressWarnings(suppressMessages(.iord_refit(object, data = d, se = "none"))), error = function(e) NULL)
    if (is.null(f) || is.null(f$loglik_uninflated)) return(NA_real_)
    max(2 * (f$loglik - f$loglik_uninflated), 0)
  }
  cores <- max(1L, as.integer(cores))
  ## time one replicate and say how long the rest will take when it is long
  t0 <- proc.time()[["elapsed"]]; first <- one(1L); t1 <- proc.time()[["elapsed"]] - t0
  if (t1 * (boot - 1L) / cores > 60)
    message(sprintf("inflation_test(boot = %d): about %.0f seconds per refit; expect roughly %.0f minutes%s.",
                    boot, t1, t1 * (boot - 1L) / cores / 60, if (cores == 1L) " (cores = parallelizes the refits)" else ""))
  if (boot == 1L) return(first)
  boot_rest <- boot - 1L
  if (cores > 1L && requireNamespace("parallel", quietly = TRUE)) {
    cl <- parallel::makeCluster(min(cores, boot_rest)); on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterSetRNGStream(cl, iseed = sample.int(.Machine$integer.max, 1L))
    parallel::clusterEvalQ(cl, library(iop))
    parallel::clusterExport(cl, c("object", "cum", "n", "J", "to_response", "yname", "lev", "orig"), envir = environment())
    c(first, unlist(parallel::parLapply(cl, seq_len(boot_rest), one)))
  } else c(first, vapply(seq_len(boot_rest), one, numeric(1)))
}

#' @export
print.inflation_test <- function(x, digits = 3, ...) {
  cat(sprintf("Inflation test: inflated category \"%s\" (observed share %.3f)\n\n", x$inflate, x$share))
  f <- x$fit; f[-1] <- lapply(f[-1], round, 2); print.data.frame(f, row.names = FALSE)
  cat("\nVuong test, inflated vs uninflated (positive favors the inflated model):\n")
  v <- x$vuong; v[-1] <- lapply(v[-1], round, digits); print.data.frame(v, row.names = FALSE)
  if (!is.null(x$lr))
    cat(sprintf("\nParametric-bootstrap likelihood-ratio test (null: the plain ordered model; %d of %d replications):\n  LR = %.*f, bootstrap p = %s\n",
                x$lr$n_ok, x$lr$R, digits, x$lr$statistic, format.pval(x$lr$p.value, digits = digits)))
  else
    cat("(The plain model is nested at the boundary of the inflated one, so the Vuong test is contested for this comparison; for a reported test add the parametric-bootstrap LR with boot = 199 or more.)\n")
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
                    BIC = vapply(fits, function(f) stats::BIC(f), numeric(1)),
                    N = vapply(fits, function(f) f$n, integer(1)),
                    row.names = NULL, stringsAsFactors = FALSE)
  out
}

#' Test of a common versus category-specific split equation
#'
#' Tests the restriction that the inflation (split) equation is the same for
#' every non-inflated category -- the ZiOP / MiOP / TiOP -- against the
#' category-specific split of Brown, Harris and Spencer (2020) (`split =
#' "category"`): a Lagrange-multiplier (score) test computed from the
#' common-split fit alone, and the likelihood-ratio test from the
#' category-specific refit (or from the stored common-split counterpart when
#' `object` was fit with `split = "category"`). Under the null both statistics
#' are chi-squared with `(J - 2)` times the number of split coefficients
#' degrees of freedom (plus `J - 2` for the correlations when
#' `correlated = TRUE`).
#'
#' @details The LM statistic is \eqn{s' I^{-1} s}, with \eqn{s} the score of
#'   the category-specific model evaluated at the common-split estimates
#'   (every split equation set equal to the common one) and \eqn{I} an
#'   estimate of the information matrix at that point. It needs no refit.
#'   `information = "opg"` (default) uses the outer product of the
#'   per-observation scores, as Brown, Harris and Spencer (2020) do;
#'   `"hessian"` uses the observed information (the negative Hessian of the
#'   category-specific log-likelihood at the restricted estimates). Under the
#'   null both are correctly sized (in a 120-replication simulation at
#'   n = 1500 both reject 4.2 percent of the time at the 5 percent level, as
#'   does the LR) and the Hessian form tracks the LR more closely. But the LM
#'   is a *local* test: it evaluates the information where the restriction
#'   holds, and when the restriction is strongly violated neither estimate is
#'   representative there -- on the `bp` application the OPG statistic is 267
#'   where the LR is 57 (outer-product information is known to over-reject;
#'   Davidson and MacKinnon 1983), and the observed information is not even
#'   positive definite at the restricted estimates (the Hessian-form
#'   statistic is then reported as `NA` with a note). The LR test refits the
#'   category-specific model, which is nested in the restricted one as an
#'   interior restriction, so the classical reference applies (unlike the
#'   ordered-versus-inflated comparison of [inflation_test()]). Treat the LM
#'   as a screening statistic and report the LR.
#'
#' @param object An `"iop"` or `"iol"` fit with `split = "common"` (the
#'   default) or `split = "category"`.
#' @param lr Also compute the likelihood-ratio test (refits the
#'   category-specific model when `object` has a common split).
#' @param information Information-matrix estimate for the LM statistic:
#'   `"opg"` (outer product of gradients, as in Brown, Harris and Spencer;
#'   default) or `"hessian"` (observed information; `NA` when it is not
#'   positive definite at the restricted estimates).
#' @return A data frame of class `"split_test"` with one row per test (`LM`,
#'   and `LR` when requested): `statistic`, `df`, `p.value`, and the
#'   log-likelihoods of the two models on the LR row; the `information`
#'   attribute records the LM variant and `note` any caveat.
#' @references Davidson, R. and MacKinnon, J.G. (1983). Small sample
#'   properties of alternative forms of the Lagrange multiplier test.
#'   \emph{Economics Letters}, 12, 269-275.
#' @references Brown, S., Harris, M.N. and Spencer, C. (2020). Modelling
#'   category inflation with multiple inflation processes: Estimation,
#'   specification, and testing. \emph{Oxford Bulletin of Economics and
#'   Statistics}, 82, 1342-1361.
#' @examples
#' set.seed(8)
#' G <- cbind(c(0.3, 1), c(0.3, 1))                # equal split equations: the common model holds
#' d <- riop(800, beta = c(0.8, -0.5), tau = c(-0.6, 0.7), gamma = G, inflate = "bottom")
#' m <- iop(y ~ x1 + x2 | z1, d, inflate = "bottom")
#' split_test(m)
#' \donttest{
#' G2 <- cbind(c(0.3, 1.2), c(1.0, 0.2))            # different split equations
#' d2 <- riop(800, beta = c(0.8, -0.5), tau = c(-0.6, 0.7), gamma = G2, inflate = "bottom")
#' split_test(iop(y ~ x1 + x2 | z1, d2, inflate = "bottom"))
#' }
#' @seealso [iop()] (`split`), [inflation_test()], [lr_test()]
#' @family model comparison
#' @export
split_test <- function(object, lr = TRUE, information = c("opg", "hessian")) {
  if (!inherits(object, "iord") || !object$inflated) stop("'object' must be an iop() or iol() fit.")
  if (!is.null(object$re)) stop("split_test() is not available for random-intercept fits.")
  information <- match.arg(information)
  general <- isTRUE(object$nsplit > 1L)
  J <- object$J; pz <- ncol(object$Z); nsplit <- J - 1L
  ## the common-split fit and the category-specific spec
  if (general) {
    if (is.null(object$theta_common)) stop("This category-specific fit was started from user-supplied values and has no stored common-split counterpart; refit without 'start', or test from the common-split fit.")
    th_c <- object$theta_common; sp_g <- object$spec
    ll_c <- object$loglik_common; df_c <- object$df_common; ll_g <- object$loglik; df_g <- object$df
  } else {
    th_c <- object$theta
    sp_g <- object$spec
    g_names <- as.vector(t(outer(paste0("infl_", colnames(object$Z)), object$split_levels, paste, sep = ":")))
    r_names <- if (object$correlated) paste0("rho:", object$split_levels) else character(0)
    nb <- length(sp_g$idx$beta) + length(sp_g$idx$beta_np) + length(sp_g$idx$tau)
    sp_g$nsplit <- nsplit
    sp_g$idx$gamma <- nb + seq_len(pz * nsplit)
    sp_g$idx$rho <- if (object$correlated) nb + pz * nsplit + seq_len(nsplit) else integer(0)
    sp_g$par_names <- c(sp_g$par_names[seq_len(nb)], g_names, r_names)
    ll_c <- object$loglik; df_c <- object$df; ll_g <- NULL; df_g <- NULL
  }
  th_g0 <- .expand_split(th_c, sp_g, nsplit)
  D <- .iord_design_of(object)
  fn_g <- .iord_fns(D, sp_g)
  S <- fn_g$scores(th_g0)
  if (anyNA(S)) stop("The score of the category-specific model could not be evaluated at the common-split estimates.")
  ## score and information in the optimizer's scaled parameterization (every
  ## covariate column standardized): the statistic s' I^{-1} s is invariant to
  ## the reparameterization, but its numerical evaluation -- and the
  ## positive-definiteness check below -- is not, and in raw units a split
  ## covariate in dollars next to a dummy makes a perfectly regular observed
  ## information look indefinite
  sc <- .scale_mult(sp_g, .col_scales(D$Xp, D$w), .col_scales(D$Xnp, D$w), .col_scales(D$Z, D$w))
  S <- sweep(S, 2L, sc, "*")
  s <- colSums(S)
  I <- if (information == "opg") crossprod(S) else .hess_fd(function(ts) sc * fn_g$grad(ts * sc), th_g0 / sc)   # observed information = Hessian of the NLL
  if (!all(is.finite(I))) stop("The information matrix of the category-specific model could not be evaluated at the common-split estimates.")
  lm_note <- NULL
  ## the observed information at the RESTRICTED estimates is only guaranteed
  ## positive definite near the null; under a strong alternative it can be
  ## indefinite (the LM statistic would be negative) or unrepresentative -- the
  ## LM is a local test, and the LR is the one to report in that case
  pd <- if (information == "hessian") { ev <- eigen(I, symmetric = TRUE, only.values = TRUE)$values; all(ev > 1e-10 * max(abs(ev))) } else TRUE
  lm_stat <- if (!pd) NA_real_ else tryCatch(as.numeric(t(s) %*% solve(I, s)), error = function(e) as.numeric(t(s) %*% MASS::ginv(I) %*% s))
  if (!pd) lm_note <- "observed information not positive definite at the common-split estimates (the restriction is strongly violated there); the Hessian-form LM is undefined -- use information = \"opg\" or, better, the LR"
  df <- (pz + as.integer(object$correlated)) * (nsplit - 1L)
  out <- data.frame(test = "LM", statistic = lm_stat, df = df, p.value = stats::pchisq(lm_stat, df, lower.tail = FALSE),
                    logLik_common = ll_c, logLik_category = NA_real_, stringsAsFactors = FALSE)
  if (lr) {
    if (is.null(ll_g)) {
      fg <- suppressWarnings(suppressMessages(.iord_refit(object, se = "none", split = "category")))
      ll_g <- fg$loglik; df_g <- fg$df
    }
    lr_stat <- max(2 * (ll_g - ll_c), 0)
    out <- rbind(out, data.frame(test = "LR", statistic = lr_stat, df = df_g - df_c,
                                 p.value = stats::pchisq(lr_stat, df_g - df_c, lower.tail = FALSE),
                                 logLik_common = ll_c, logLik_category = ll_g, stringsAsFactors = FALSE))
  }
  rownames(out) <- NULL
  attr(out, "information") <- information; attr(out, "note") <- lm_note
  class(out) <- c("split_test", "data.frame")
  out
}

#' @export
print.split_test <- function(x, digits = 3, ...) {
  cat("Test of a common split equation against category-specific split equations (Brown, Harris and Spencer 2020)\n")
  if (!is.null(attr(x, "information")))
    cat("LM information: ", if (attr(x, "information") == "opg") "outer product of gradients (Brown, Harris and Spencer); a local screening statistic -- report the LR when they disagree" else "observed (Hessian)", "\n", sep = "")
  if (!is.null(attr(x, "note"))) cat("Note: ", attr(x, "note"), ".\n", sep = "")
  y <- as.data.frame(x); y$statistic <- round(y$statistic, digits); y$p.value <- signif(y$p.value, digits)
  y$logLik_common <- round(y$logLik_common, 2); y$logLik_category <- round(y$logLik_category, 2)
  print.data.frame(y, row.names = FALSE, na.print = "")
  invisible(x)
}
