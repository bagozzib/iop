## ---------------------------------------------------------------------------
## Data generation: riop() draws from the (inflated) ordered probit/logit DGP
## for examples, tests, and Monte Carlo work; simulate() draws replicate
## responses from a fitted model (feeds DHARMa::createDHARMa).
## ---------------------------------------------------------------------------

#' Simulate data from an (inflated) ordered probit or logit process
#'
#' Draws a data frame from the data-generating process of [oprobit()],
#' [ologit()], [iop()], or [iol()]: an ordered latent equation
#' \eqn{y^* = x'\beta + \epsilon} cut at `tau`, and, when `inflate` is given,
#' a split equation \eqn{s^* = z'\gamma + u} that sends units with
#' \eqn{s^* \le 0} to the inflated category. Errors are standard normal
#' (`link = "probit"`) or standard logistic (`"logit"`); with `rho != 0`
#' (probit only) \eqn{(u, \epsilon)} are bivariate normal with that
#' correlation.
#'
#' Covariates are drawn as: `x1`, ..., `x<p>` standard normal, `z1`, ...,
#' `z<q>` standard normal (the inflation equation also gets an intercept, the
#' first element of `gamma`), unless `X` / `Z` matrices are supplied.
#'
#' @param n Number of observations (ignored when `X` is supplied).
#' @param beta Outcome coefficients (length p).
#' @param tau Cutpoints, strictly increasing (length J - 1).
#' @param gamma Inflation coefficients, intercept first (length 1 + q); `NULL`
#'   for an uninflated process. A matrix with 1 + q rows and J - 1 columns
#'   gives every non-inflated category its own split equation (one column per
#'   non-inflated category, in category order): the generalised
#'   (category-specific split) process of Brown, Harris and Spencer (2020)
#'   fitted by `split = "category"`.
#' @param inflate The inflated category: `"bottom"`, `"middle"`, `"top"`, or
#'   a 0-based category index; `NULL` for an uninflated process.
#' @param rho Error correlation (probit with inflation only); a vector of
#'   length J - 1 (one per split equation) when `gamma` is a matrix.
#' @param link `"probit"` or `"logit"`.
#' @param X,Z Optional covariate matrices (without intercept for `X`; without
#'   intercept for `Z`, the intercept is added).
#' @param labels Optional category labels (length J); default `0:(J-1)`.
#' @return A data frame with the response `y` (an ordered factor when
#'   `labels` is given, otherwise an integer 0..J-1), the covariates, and two
#'   attributes: `"regime"` (the latent \eqn{s} indicator; 1 = ordered regime)
#'   and `"truth"` (the parameter list).
#' @examples
#' d <- riop(500, beta = c(1, -0.5), tau = c(-0.5, 0.8), gamma = c(0.3, 1), inflate = "bottom")
#' table(d$y)
#' mean(attr(d, "regime") == 0)         # share of inflated-regime units
#' ## a middle-inflated logit process with labelled categories
#' d2 <- riop(500, beta = c(0.8, -0.5), tau = c(-0.8, 0.8), gamma = c(0.2, 1),
#'            inflate = "middle", link = "logit", labels = c("disagree", "neutral", "agree"))
#' table(d2$y)
#' @seealso [iop()], [iol()], [simulate.iord()]; [riord()] is the low-level
#'   response sampler given linear predictors (the d/p/q/r family), whereas
#'   `riop()` draws whole data sets including the covariates.
#' @family simulation and diagnostics
#' @export
riop <- function(n, beta, tau, gamma = NULL, inflate = NULL, rho = 0, link = c("probit", "logit"),
                 X = NULL, Z = NULL, labels = NULL) {
  link <- match.arg(link)
  if (any(diff(tau) <= 0)) stop("'tau' must be strictly increasing.")
  J <- length(tau) + 1L
  inflated <- !is.null(gamma)
  general <- inflated && is.matrix(gamma)
  if (inflated && is.null(inflate)) stop("'inflate' is required when 'gamma' is supplied.")
  if (!inflated && any(rho != 0)) stop("'rho' requires an inflated process.")
  if (any(rho != 0) && link != "probit") stop("'rho' is only defined for the probit link.")
  if (general && ncol(gamma) != J - 1L) stop("a matrix 'gamma' needs one column per non-inflated category (J - 1 = ", J - 1L, ").")
  if (general && !length(rho) %in% c(1L, J - 1L)) stop("with a matrix 'gamma', 'rho' must have length 1 or J - 1.")
  if (!general && length(rho) != 1L) stop("'rho' must be a single number unless 'gamma' is a matrix.")
  if (general && length(rho) == 1L) rho <- rep(rho, J - 1L)
  if (is.null(X)) { p <- length(beta); X <- matrix(stats::rnorm(n * p), n, p); colnames(X) <- paste0("x", seq_len(p)) }
  n <- nrow(X)
  if (length(beta) != ncol(X)) stop("length(beta) must equal ncol(X).")
  k <- if (!inflated) -1L else if (is.character(inflate)) {
    switch(inflate, bottom = 0L, top = J - 1L,
           middle = { if (J %% 2L == 0L) stop("'middle' needs an odd number of categories."); as.integer((J - 1L) / 2L) },
           stop("'inflate' must be \"bottom\", \"middle\", \"top\", or a 0-based index."))
  } else as.integer(inflate)
  if (inflated && (k < 0L || k > J - 1L)) stop("'inflate' index out of range.")
  if (inflated) {
    q <- (if (general) nrow(gamma) else length(gamma)) - 1L
    if (is.null(Z)) { Z <- if (q > 0L) matrix(stats::rnorm(n * q), n, q) else matrix(0, n, 0L); if (q > 0L) colnames(Z) <- paste0("z", seq_len(q)) }
    if (ncol(Z) != q) stop(if (general) "nrow(gamma)" else "length(gamma)", " must equal 1 + ncol(Z).")
  }
  ## errors. Common split: the split error u, then the outcome error e (correlated
  ## with u under the probit). Category split: e first, then each unit's split
  ## error with its own split equation's rho.
  if (!general) {
    if (link == "probit") {
      if (inflated && rho != 0) { u <- stats::rnorm(n); e <- rho * u + sqrt(1 - rho^2) * stats::rnorm(n) }
      else { u <- stats::rnorm(n); e <- stats::rnorm(n) }
    } else { u <- stats::rlogis(n); e <- stats::rlogis(n) }
  } else {
    if (link == "probit") { e <- stats::rnorm(n); z <- stats::rnorm(n) } else { e <- stats::rlogis(n); z <- stats::rlogis(n) }
  }
  ystar <- as.numeric(X %*% beta) + e
  y <- findInterval(ystar, tau)                       # 0..J-1
  s <- rep(1L, n)
  if (inflated) {
    if (!general) {
      sstar <- gamma[1L] + (if (ncol(Z)) as.numeric(Z %*% gamma[-1L]) else 0) + u
      s <- as.integer(sstar > 0)
      y[s == 0L] <- k
    } else {
      ## every non-inflated ordered outcome j has its own split c(j); units whose
      ## ordered outcome is already k have no split (regime 1 by convention)
      cidx <- ifelse(y < k, y, pmax(y - 1L, 0L)) + 1L   # column of gamma / entry of rho (units at k: any valid column, masked below)
      lin <- gamma[1L, cidx] + (if (ncol(Z)) rowSums(Z * t(gamma[-1L, cidx, drop = FALSE])) else 0)
      rc <- rho[cidx]
      u <- if (link == "probit") rc * e + sqrt(1 - rc^2) * z else z
      sstar <- lin + u
      s <- as.integer(sstar > 0); s[y == k] <- 1L
      y[s == 0L] <- k
    }
  }
  yout <- if (!is.null(labels)) { if (length(labels) != J) stop("'labels' must have length J."); factor(labels[y + 1L], levels = labels, ordered = TRUE) } else as.integer(y)
  d <- if (inflated && ncol(Z)) data.frame(y = yout, X, Z) else data.frame(y = yout, X)
  attr(d, "regime") <- s
  attr(d, "truth") <- list(beta = beta, tau = tau, gamma = gamma, rho = rho, inflate = if (inflated) k else NULL, link = link,
                           split = if (general) "category" else if (inflated) "common" else NULL)
  d
}

#' Simulate responses from a fitted ordered / inflated ordered model
#'
#' Draws `nsim` replicate response vectors from the fitted category
#' probabilities at the estimation data, in the format of
#' [stats::simulate()]. The main consumer is simulated-residual diagnostics:
#' \preformatted{
#' sims <- simulate(fit, nsim = 250)
#' DHARMa::createDHARMa(simulatedResponse = as.matrix(sims),
#'                      observedResponse  = fit$y,
#'                      fittedPredictedResponse = as.numeric(fitted(fit) \%*\% (0:(fit$J - 1))),
#'                      integerResponse = TRUE)
#' }
#' Responses are returned as integers 0..J-1 (the internal category index;
#' `fit$levels` maps them to labels), which is what DHARMa expects.
#'
#' @param object An `"iord"` object.
#' @param nsim Number of replicate response vectors.
#' @param seed Optional seed, handled as in [stats::simulate()].
#' @param ... Unused.
#' @return A data frame with `nsim` integer columns, one row per observation,
#'   with a `"seed"` attribute.
#' @examples
#' set.seed(1)
#' d <- riop(300, beta = c(0.8, -0.4), tau = c(-0.5, 0.6), gamma = c(0.5, 0.8), inflate = "bottom")
#' m <- iop(y ~ x1 + x2 | z1, data = d, inflate = "bottom")
#' s <- simulate(m, nsim = 3)
#' table(s$sim_1)
#' @seealso [residuals.iord()], [riop()] for drawing from a chosen
#'   data-generating process, [predict.iord()].
#' @family simulation and diagnostics
#' @method simulate iord
#' @export
simulate.iord <- function(object, nsim = 1, seed = NULL, ...) {
  if (!exists(".Random.seed", envir = globalenv(), inherits = FALSE)) stats::runif(1)
  if (is.null(seed)) rng_state <- get(".Random.seed", envir = globalenv())
  else {
    prev <- get(".Random.seed", envir = globalenv()); set.seed(seed)
    rng_state <- structure(seed, kind = as.list(RNGkind()))
    on.exit(assign(".Random.seed", prev, envir = globalenv()))
  }
  n <- object$n; J <- object$J
  out <- matrix(0L, n, nsim)
  if (is.null(object$re)) {
    P <- object$fitted.values
    cum <- t(apply(P, 1L, cumsum))
    u <- matrix(stats::runif(n * nsim), n, nsim)
    for (j in seq_len(J - 1L)) out <- out + (u > cum[, j])
  } else {
    ## marginal simulation: fresh random intercepts per unit in every replicate,
    ## then categories from the conditional probabilities
    sp <- object$spec; nfix <- length(object$theta) - length(sp$idx$lsig)
    thf <- object$theta[seq_len(nfix)]
    for (r in seq_len(nsim)) {
      ug <- stats::rnorm(object$n_units, 0, object$sigma_u)[object$unit_index + 1L]
      vg <- if (isTRUE(object$re_inflation)) stats::rnorm(object$n_units, 0, object$sigma_v)[object$unit_index + 1L] else 0
      pr <- iord_probs_cpp(thf, object$Xp, object$Xnp, object$Z, object$offset + ug, object$offset_inflation + vg,
                           sp$J, sp$link_code, sp$k, sp$correlated, sp$tau_incr, if (is.null(sp$nsplit)) 1L else sp$nsplit)
      cum <- t(apply(pr$prob, 1L, cumsum)); uu <- stats::runif(n)
      for (j in seq_len(J - 1L)) out[, r] <- out[, r] + (uu > cum[, j])
    }
  }
  out <- as.data.frame(out); names(out) <- paste0("sim_", seq_len(nsim))
  attr(out, "seed") <- rng_state
  out
}
