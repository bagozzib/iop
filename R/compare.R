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
#'   large as the observed one (with the +1 correction). It is exact up to
#'   simulation error under the null and costs `boot` inflated refits; 199
#'   is a reasonable default for a reported test. Not available for
#'   random-intercept fits.
#'
#' @param object An `"iop"` or `"iol"` fit.
#' @param boot Number of parametric-bootstrap replications for the
#'   likelihood-ratio test (0, the default, skips it).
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
  out <- list(vuong = vt, fit = fit, inflate = object$inflate,
              share = stats::weighted.mean(object$y == object$k, object$weights))
  boot <- as.integer(boot)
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
  if (cores > 1L && requireNamespace("parallel", quietly = TRUE)) {
    cl <- parallel::makeCluster(min(cores, boot)); on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterSetRNGStream(cl, iseed = sample.int(.Machine$integer.max, 1L))
    parallel::clusterEvalQ(cl, library(iop))
    parallel::clusterExport(cl, c("object", "cum", "n", "J", "to_response", "yname", "lev", "orig"), envir = environment())
    unlist(parallel::parLapply(cl, seq_len(boot), one))
  } else vapply(seq_len(boot), one, numeric(1))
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
#' @details The LM statistic is \eqn{s' [S'S]^{-1} s}, with \eqn{S} the
#'   per-observation score matrix of the category-specific model evaluated at
#'   the common-split estimates (every split equation set equal to the common
#'   one) and \eqn{s} its column sums; the outer-product-of-gradients
#'   information is the one Brown, Harris and Spencer use. It needs no refit.
#'   The LR test refits the category-specific model, which is nested in the
#'   restricted one as an interior restriction, so the classical reference
#'   applies (unlike the ordered-versus-inflated comparison of
#'   [inflation_test()]). The two statistics agree closely in well-behaved
#'   samples; a large gap between them is itself a warning about the
#'   category-specific fit's identification.
#'
#' @param object An `"iop"` or `"iol"` fit with `split = "common"` (the
#'   default) or `split = "category"`.
#' @param lr Also compute the likelihood-ratio test (refits the
#'   category-specific model when `object` has a common split).
#' @return A data frame of class `"split_test"` with one row per test (`LM`,
#'   and `LR` when requested): `statistic`, `df`, `p.value`, and the
#'   log-likelihoods of the two models on the LR row.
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
split_test <- function(object, lr = TRUE) {
  if (!inherits(object, "iord") || !object$inflated) stop("'object' must be an iop() or iol() fit.")
  if (!is.null(object$re)) stop("split_test() is not available for random-intercept fits.")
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
  s <- colSums(S)
  I <- crossprod(S)
  lm_stat <- tryCatch(as.numeric(t(s) %*% solve(I, s)), error = function(e) as.numeric(t(s) %*% MASS::ginv(I) %*% s))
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
  class(out) <- c("split_test", "data.frame")
  out
}

#' @export
print.split_test <- function(x, digits = 3, ...) {
  cat("Test of a common split equation against category-specific split equations (Brown, Harris and Spencer 2020)\n")
  y <- as.data.frame(x); y$statistic <- round(y$statistic, digits); y$p.value <- signif(y$p.value, digits)
  y$logLik_common <- round(y$logLik_common, 2); y$logLik_category <- round(y$logLik_category, 2)
  print.data.frame(y, row.names = FALSE, na.print = "")
  invisible(x)
}
