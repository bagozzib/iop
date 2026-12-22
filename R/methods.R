## ---------------------------------------------------------------------------
## S3 methods for class "iord" (oprobit / ologit / iop / iol share every method)
## ---------------------------------------------------------------------------

.model_title <- function(x) {
  base <- if (x$link == "probit") "ordered probit" else "ordered logit"
  t <- if (x$inflated) paste0("Inflated ", base, " (inflated category: ", x$inflate, ")",
                              if (x$correlated) ", correlated errors" else "",
                              if (isTRUE(x$nsplit > 1L)) ", category-specific split" else "")
       else paste0(toupper(substr(base, 1, 1)), substr(base, 2, nchar(base)))
  if (!is.null(x$re)) t <- paste0(t, ", random intercept", if (isTRUE(x$re_inflation)) "s (both equations)" else "",
                                  " by ", x$re)
  t
}

#' Empirical-Bayes unit effects of a random-intercept fit
#'
#' Posterior modes and posterior standard deviations of the unit random
#' intercept(s), from the adaptive quadrature at the fitted parameters.
#'
#' @param object An `"iord"` object fit with `re`.
#' @param ... Unused.
#' @return A data frame with one row per unit: `unit`, `u` (outcome-equation
#'   intercept), `u_sd`, and for `re_inflation = TRUE` also `v`, `v_sd`.
#' @examples
#' set.seed(3)
#' d <- riop(300, beta = c(0.8, -0.5), tau = c(-0.5, 0.7))
#' d$unit <- rep(1:15, each = 20)
#' m <- oprobit(y ~ x1 + x2, d, re = "unit", nAGQ = 7)
#' head(ranef(m))
#' ## marginal (population-averaged) vs conditional (u = 0) probabilities
#' head(cbind(predict(m)[, 1], predict(m, type = "prob_conditional")[, 1]), 3)
#' @seealso The `re`, `re_inflation`, and `nAGQ` arguments of [oprobit()] and
#'   [iop()]; [predict.iord()] for marginal and conditional probabilities.
#' @family panel tools
#' @export
ranef <- function(object, ...) UseMethod("ranef")

#' @rdname ranef
#' @method ranef iord
#' @export
ranef.iord <- function(object, ...) {
  if (is.null(object$re)) stop("This fit has no random intercept (no 're').")
  object$ranef
}

#' @export
print.iord <- function(x, digits = 4, ...) {
  cat(.model_title(x), "\n")
  cat("Response levels (in order):", paste(x$levels, collapse = " < "), "\n")
  if (length(x$nonparallel_terms))
    cat("Non-parallel (category-specific) terms:", paste(x$nonparallel_terms, collapse = ", "), "\n")
  cat("Call:  ", paste(deparse(x$call), collapse = "\n"), "\n\n", sep = "")
  oc <- setdiff(c(x$idx$beta, x$idx$beta_np), x$fe_index)
  cat("Outcome coefficients:\n"); print(round(x$coefficients[oc], digits))
  if (length(x$fe_index)) cat("(", length(x$fe_index), " unit fixed-effect dummies by ", x$fe, " not shown; see coef())\n", sep = "")
  cat("\nCutpoints:\n"); print(round(x$cutpoints, digits))
  if (x$inflated) {
    cat("\nInflation coefficients (positive = higher P(ordered regime)",
        if (isTRUE(x$nsplit > 1L)) "; one split equation per non-inflated category" else "", "):\n", sep = "")
    g <- x$coefficients[x$idx$gamma]; names(g) <- sub("^infl_", "", names(g))
    if (isTRUE(x$nsplit > 1L)) print(round(matrix(g, ncol = x$nsplit, byrow = TRUE,
                                                dimnames = list(sub(":[^:]*$", "", names(g)[seq(1, length(g), by = x$nsplit)]), x$split_levels)), digits))
    else print(round(g, digits))
    if (x$correlated) { cat("\nrho:"); r <- round(x$rho, digits); if (length(r) > 1L) { cat("\n"); print(r) } else cat(" ", r, "\n") }
  }
  if (!is.null(x$re)) cat("\nRandom-intercept SD:", round(x$sigma_u, digits),
                          if (isTRUE(x$re_inflation)) paste0(" (inflation equation: ", round(x$sigma_v, digits), ")"),
                          " over", x$n_units, "units\n")
  cat("\nlogLik:", round(x$loglik, 2), "  N:", x$n, "\n")
  if (isTRUE(x$boundary)) cat("WARNING: boundary fit -- ", paste(x$boundary_messages, collapse = "; "), ".\n", sep = "")
  if (!isTRUE(x$converged)) cat("WARNING: the optimizer did not report convergence.\n")
  invisible(x)
}

#' @method coef iord
#' @export
coef.iord <- function(object, ...) object$coefficients

#' Covariance matrix of an ordered / inflated ordered fit
#'
#' @param object An `"iord"` object.
#' @param scale `"natural"` (default) returns the covariance of the reported
#'   coefficients (outcome coefficients, cutpoints, inflation coefficients,
#'   `rho`); `"internal"` returns the covariance on the optimizer's scale
#'   (cutpoint increments, `atanh(rho)`), which the delta-method quantities of
#'   interest use.
#' @param ... Unused.
#' @return A symmetric matrix with dimnames.
#' @examples
#' set.seed(1)
#' d <- riop(500, beta = c(0.8, -0.5), tau = c(-0.6, 0.7), gamma = c(0.3, 1), inflate = "bottom")
#' m <- iop(y ~ x1 + x2 | z1, d, inflate = "bottom")
#' round(sqrt(diag(vcov(m))), 3)                   # standard errors on the natural scale
#' colnames(vcov(m, scale = "internal"))          # the optimizer's parameterization
#' m_cl <- iop(y ~ x1 + x2 | z1, d, inflate = "bottom", se = "robust")
#' round(sqrt(diag(vcov(m_cl))), 3)                # sandwich standard errors
#' @seealso [confint.iord()], [summary.iord()], the `se` and `cluster`
#'   arguments of [oprobit()] and [iop()].
#' @family inference methods
#' @method vcov iord
#' @export
vcov.iord <- function(object, scale = c("natural", "internal"), ...) {
  scale <- match.arg(scale)
  V <- if (scale == "natural") object$vcov else object$vcov_raw
  if (is.null(V)) stop("No covariance available; refit with se != \"none\".")
  V
}

#' @method logLik iord
#' @export
logLik.iord <- function(object, ...)
  structure(object$loglik, df = object$df,
            nobs = if (is.null(object$nobs_weighted)) object$n else object$nobs_weighted, class = "logLik")

#' @method nobs iord
#' @export
nobs.iord <- function(object, ...) object$n

#' @method fitted iord
#' @export
fitted.iord <- function(object, ...) object$fitted.values

#' Residuals for ordered / inflated ordered fits
#'
#' Ordinal outcomes have no canonical residual; two are offered. `"response"`
#' is the observed category index minus its expected index under the fitted
#' probabilities (on the 0, 1, ..., J-1 scale). `"pearson"` divides that by the
#' fitted standard deviation of the index. For model checking prefer the
#' simulation route: `simulate()` feeds `DHARMa::createDHARMa()`; see
#' [simulate.iord()].
#'
#' @param object An `"iord"` object.
#' @param type `"response"` or `"pearson"`.
#' @param ... Unused.
#' @return A numeric vector.
#' @examples
#' data(bp)
#' m <- oprobit(violence ~ loggdppc + parliament + disaster, data = bp)
#' r <- residuals(m, type = "pearson")
#' summary(r)
#' ## the simulation route, preferred for model checking
#' s <- simulate(m, nsim = 5)
#' dim(s)
#' @seealso [simulate.iord()] for simulated-residual diagnostics with
#'   \pkg{DHARMa}; [fitted()] for the fitted category probabilities.
#' @family simulation and diagnostics
#' @method residuals iord
#' @export
residuals.iord <- function(object, type = c("response", "pearson"), ...) {
  type <- match.arg(type)
  P <- object$fitted.values; idx <- 0:(object$J - 1L)
  mu <- as.numeric(P %*% idx)
  r <- object$y - mu
  if (type == "pearson") {
    v <- as.numeric(P %*% idx^2) - mu^2
    r <- r / sqrt(pmax(v, 1e-12))
  }
  r
}

## ---------------------------------------------------------------------------
## summary
## ---------------------------------------------------------------------------

#' Summarize an ordered / inflated ordered fit
#'
#' The printed summary shows the outcome equation, the cutpoints, and -- for
#' inflated models -- the inflation equation (with the observed share of the
#' inflated category and the mean fitted probability of the ordered regime)
#' and the error correlation, followed by the random-intercept and
#' fixed-effect summaries where relevant and the fit statistics. Unit
#' fixed-effect dummies are counted but not printed (see `coef()`).
#'
#' @param object An `"iord"` object.
#' @param ... Unused.
#' @return An object of class `"summary.iord"` holding the coefficient table
#'   (`coefficients`: estimate, standard error, z, p) with a parallel `block`
#'   vector naming each row's block (`"outcome"`, `"cutpoint"`,
#'   `"inflation"`, `"rho"`, `"random"`, `"fixed effect"`), plus the fit
#'   statistics (`loglik`, `aic`, `bic`, `df`, `n`, `se.type`, `converged`).
#' @examples
#' data(bp)
#' m <- iop(violence ~ loggdppc + parliament + disaster | loggdppc + parliament + disaster,
#'          data = bp, inflate = "bottom")
#' s <- summary(m)
#' s
#' s$coefficients[s$block == "inflation", ]
#' @seealso [confint.iord()], [vcov.iord()], [tidy.iord()] for a data-frame
#'   version of the table, [compare_models()].
#' @family inference methods
#' @method summary iord
#' @export
summary.iord <- function(object, ...) {
  est <- object$coefficients
  ## a non-positive variance (non-PSD covariance at a flat optimum) is reported
  ## as an NA standard error, never as zero
  se  <- if (is.null(object$vcov)) rep(NA_real_, length(est)) else { v <- diag(object$vcov); ifelse(is.finite(v) & v > 0, sqrt(pmax(v, 0)), NA_real_) }
  ## parameters the fit itself declared undefined (a cutpoint at +/-Inf behind an
  ## emptied inflated category) are NA as well, whatever the generalized inverse says
  if (length(object$se_na)) se[names(est) %in% object$se_na] <- NA_real_
  ## multiplier that puts each standard error on the standardized scale (times
  ## the covariate's SD for slopes, 1 otherwise), so size notes ignore units
  se_scale <- tryCatch(1 / .scale_mult(object$spec, .col_scales(object$Xp, object$weights),
                                       .col_scales(object$Xnp, object$weights), .col_scales(object$Z, object$weights)),
                       error = function(e) rep(1, length(est)))
  z <- est / se
  ctab <- cbind(Estimate = est, `Std. Error` = se, `z value` = z, `Pr(>|z|)` = 2 * stats::pnorm(-abs(z)))
  rownames(ctab) <- names(est)
  block <- rep("outcome", length(est))
  block[object$idx$tau] <- "cutpoint"
  if (object$inflated) block[object$idx$gamma] <- "inflation"
  if (object$correlated) block[object$idx$rho] <- "rho"
  if (length(object$idx$lsig)) block[object$idx$lsig] <- "random"
  if (length(object$fe_index)) block[object$fe_index] <- "fixed effect"
  structure(list(call = object$call, title = .model_title(object), coefficients = ctab, block = block,
                 fe = object$fe, fe_units = object$fe_units, fe_dropped = object$fe_dropped,
                 model = object$model, link = object$link, inflated = object$inflated,
                 inflate = object$inflate, correlated = object$correlated, rho = object$rho,
                 re = object$re, n_units = object$n_units, nAGQ = object$nAGQ,
                 nonparallel_terms = object$nonparallel_terms,
                 share_inflated_cat = if (object$inflated) stats::weighted.mean(object$y == object$k, object$weights) else NA,
                 mean_regime = if (!object$inflated) NA else if (isTRUE(object$nsplit > 1L))
                   apply(object$regime, 2L, stats::weighted.mean, w = object$weights) else stats::weighted.mean(object$regime, object$weights),
                 nsplit = if (is.null(object$nsplit)) 1L else object$nsplit, split_levels = object$split_levels,
                 levels = object$levels, loglik = object$loglik, df = object$df, n = object$n, nobs_weighted = object$nobs_weighted,
                 aic = -2 * object$loglik + 2 * object$df, bic = -2 * object$loglik + log(if (is.null(object$nobs_weighted)) object$n else object$nobs_weighted) * object$df,
                 se.type = object$se.type, n_clusters = object$n_clusters, converged = object$converged,
                 flat_hessian = isTRUE(object$flat_hessian), boundary = isTRUE(object$boundary),
                 boundary_messages = object$boundary_messages, ill_conditioned = isTRUE(object$ill_conditioned),
                 hessian_rcond = object$hessian_rcond, se_na = object$se_na, se_scale = se_scale, fe_correction = object$fe_correction,
                 boot = if (!is.null(object$boot)) object$boot[c("R", "n_ok", "n_boundary", "n_nonconverged", "resample")] else NULL,
                 iterations = object$iterations),
            class = "summary.iord")
}

#' @export
print.summary.iord <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  cat("\n", x$title, "\n", sep = "")
  cat("Call:  ", paste(deparse(x$call), collapse = "\n"), "\n", sep = "")
  cat("Response levels (in order):", paste(x$levels, collapse = " < "), "\n")
  cat("N =", x$n, if (!is.na(x$nobs_weighted) && abs(x$nobs_weighted - x$n) > 1e-8) paste0("(weighted ", format(round(x$nobs_weighted, 1)), ")"),
      "  inference:", x$se.type,
      if (x$se.type == "cluster" && !is.na(x$n_clusters)) paste0(" (", x$n_clusters, " clusters)"),
      if (x$se.type == "bootstrap" && !is.null(x$boot)) sprintf(" (%d of %d refits, resampling %s%s)", x$boot$n_ok, x$boot$R, x$boot$resample,
                                                               if (isTRUE(x$boot$n_boundary > 0)) sprintf("; %d refits at a boundary -- see confint(type = \"percentile\")", x$boot$n_boundary) else ""), "\n")
  if (length(x$nonparallel_terms))
    cat("Non-parallel (category-specific) terms:", paste(x$nonparallel_terms, collapse = ", "), "\n")
  pr <- function(rows, header) {
    if (!length(rows)) return(invisible())
    cat("\n", header, "\n", sep = "")
    stats::printCoefmat(x$coefficients[rows, , drop = FALSE], digits = digits, P.values = TRUE,
                        has.Pvalue = TRUE, na.print = "NA", signif.legend = FALSE)
  }
  pr(which(x$block == "outcome"), paste0("Outcome equation (", if (x$link == "probit") "ordered probit" else "ordered logit", "):"))
  pr(which(x$block == "cutpoint"), "Cutpoints:")
  if (x$inflated) {
    if (isTRUE(x$nsplit > 1L))
      cat(sprintf("\nInflation equations, one per non-inflated category (P(ordered regime | category); inflated category \"%s\", observed share %.3f; mean fitted P(ordered regime): %s):\n",
                  x$inflate, x$share_inflated_cat, paste(sprintf("%s %.3f", x$split_levels, x$mean_regime), collapse = ", ")))
    else
      cat(sprintf("\nInflation equation (P(ordered regime); inflated category \"%s\", observed share %.3f, mean fitted P(ordered regime) %.3f):\n",
                  x$inflate, x$share_inflated_cat, x$mean_regime))
    tab <- x$coefficients[x$block == "inflation", , drop = FALSE]
    if (!nrow(tab)) tab <- x$coefficients[integer(0), , drop = FALSE]
    rownames(tab) <- sub("^infl_", "", rownames(tab))
    stats::printCoefmat(tab, digits = digits, P.values = TRUE, has.Pvalue = TRUE, na.print = "NA", signif.legend = FALSE)
    if (x$correlated) {
      cat("\nError correlation:\n")
      stats::printCoefmat(x$coefficients[x$block == "rho", , drop = FALSE], digits = digits, P.values = TRUE,
                          has.Pvalue = TRUE, na.print = "NA", signif.legend = FALSE)
    }
  }
  if (!is.null(x$re)) {
    cat(sprintf("\nRandom intercept(s) by %s (%d units, adaptive Gauss-Hermite with %d nodes):\n", x$re, x$n_units, x$nAGQ))
    tab <- x$coefficients[x$block == "random", 1:2, drop = FALSE]
    print(round(tab, digits))
  }
  if (!is.null(x$fe))
    cat(sprintf("\nUnit fixed effects by %s: %d dummies estimated (not shown; see coef()), %d unit(s) dropped for no within-unit variation.\n",
                x$fe, sum(x$block == "fixed effect"), x$fe_dropped))
  cat("---\nSignif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1\n")
  cat(sprintf("logLik = %.2f   AIC = %.2f   BIC = %.2f   df = %d\n", x$loglik, x$aic, x$bic, x$df))
  if (!x$converged) cat("WARNING: the optimizer did not report convergence.\n")
  if (isTRUE(x$boundary))
    cat("WARNING: boundary fit -- ", paste(x$boundary_messages, collapse = "; "), ".\n", sep = "")
  if (isTRUE(x$ill_conditioned))
    cat(sprintf("WARNING: the information matrix is nearly singular (reciprocal condition number %.1e): some parameters are not separately identified; their standard errors are unreliable.\n", x$hessian_rcond))
  if (length(x$se_na))
    cat("Note: standard errors reported as NA (", paste(x$se_na, collapse = ", "), ") have a non-positive delta-method variance at the optimum or belong to a parameter at the boundary.\n", sep = "")
  if (isTRUE(x$flat_hessian))
    cat("Note: the log-likelihood is nearly flat in at least one direction at the optimum (weak identification, typically an inflation equation without an exclusion restriction); the affected standard errors are large.\n")
  if (identical(x$fe_correction, "jackknife"))
    cat("Note: coefficients are split-panel-jackknife bias-corrected; the covariance is the full-sample one, which is asymptotically valid for the corrected estimator (Dhaene and Jochmans 2015).\n")
  big <- is.finite(x$coefficients[, 2L]) & x$coefficients[, 2L] * x$se_scale > 50
  if (any(big))
    cat("Note: very large standard error(s) for ", paste(rownames(x$coefficients)[big], collapse = ", "),
        " (above 50 on the standardized scale) -- the likelihood is nearly flat in that direction (often quasi-separation in the inflation or outcome equation).\n", sep = "")
  invisible(x)
}

## ---------------------------------------------------------------------------
## confint: Wald on the natural scale; rho via atanh scale
## ---------------------------------------------------------------------------

#' Confidence intervals for an ordered / inflated ordered fit
#'
#' Wald intervals from the fitted covariance matrix (the interval for `rho`
#' is formed on the \eqn{\tanh^{-1}} scale and transformed back, so it
#' respects the (-1, 1) bounds), or -- for a fit with `se = "bootstrap"` --
#' percentile intervals from the bootstrap replicates.
#'
#' @param object An `"iord"` object fit with standard errors.
#' @param parm Optional subset of coefficient names.
#' @param level Confidence level (default 0.95).
#' @param type `"wald"` (default) or `"percentile"` (requires
#'   `se = "bootstrap"`; quantiles of the replicate estimates on the natural
#'   scale).
#' @param ... Unused.
#' @return A matrix of lower/upper bounds.
#' @examples
#' data(pta)
#' m <- iop(flexibility ~ depth + democracy + gdp | gdp + democracy, data = pta, inflate = "top")
#' confint(m)
#' confint(m, parm = c("depth", "infl_democracy"), level = 0.9)
#' \donttest{
#' mc <- iop(flexibility ~ depth + democracy + gdp | gdp + democracy, data = pta,
#'           inflate = "top", correlated = TRUE)
#' confint(mc, parm = "rho")                      # formed on the atanh scale
#' }
#' @seealso [vcov.iord()], [summary.iord()], [tidy.iord()] (`conf.int = TRUE`).
#' @family inference methods
#' @method confint iord
#' @export
confint.iord <- function(object, parm, level = 0.95, type = c("wald", "percentile"), ...) {
  type <- match.arg(type)
  a <- (1 - level) / 2
  est <- object$coefficients
  if (type == "percentile") {
    if (is.null(object$boot)) stop("Percentile intervals need a fit with se = \"bootstrap\".")
    B <- object$boot$coefficients
    ci <- t(apply(B, 2L, stats::quantile, probs = c(a, 1 - a), na.rm = TRUE))
  } else {
    if (is.null(object$vcov)) stop("No covariance available; refit with se != \"none\".")
    zq <- stats::qnorm(1 - a)
    se <- sqrt(pmax(diag(object$vcov), 0))
    if (length(object$se_na)) se[names(se) %in% object$se_na] <- NA_real_
    ci <- cbind(est - zq * se, est + zq * se)
    if (object$correlated && !is.null(object$vcov_raw)) {
      for (i in object$idx$rho) {
        ser <- sqrt(max(object$vcov_raw[i, i], 0)); r <- object$theta[i]
        ci[i, ] <- tanh(c(r - zq * ser, r + zq * ser))
      }
    }
  }
  dimnames(ci) <- list(names(est), paste0(format(100 * c(a, 1 - a), trim = TRUE), "%"))
  if (!missing(parm)) ci <- ci[parm, , drop = FALSE]
  ci
}

## ---------------------------------------------------------------------------
## design for newdata and the probability decomposition used by predict()
## and the quantities of interest
## ---------------------------------------------------------------------------

.iord_newdesign <- function(object, newdata, offset = NULL, offset_inflation = NULL) {
  newdata <- as.data.frame(newdata)
  tx <- stats::delete.response(object$terms_x)
  need <- all.vars(tx); if (object$inflated) need <- union(need, all.vars(object$terms_z))
  miss <- setdiff(need, names(newdata))
  if (length(miss))
    stop("'newdata' is missing required variable(s): ", paste(miss, collapse = ", "),
         ". Supply every predictor in the model.")
  ## an all-NA column arrives as logical (data.frame(x = NA)); model.matrix would
  ## treat it as a two-level factor and the fitted column would not be found --
  ## give it the fitted type so the row becomes an NA prediction instead
  for (v in need)
    if (is.logical(newdata[[v]]) && all(is.na(newdata[[v]])))
      newdata[[v]] <- if (!is.null(object$xlevels) && v %in% names(object$xlevels))
        factor(rep(NA_character_, nrow(newdata)), levels = object$xlevels[[v]]) else rep(NA_real_, nrow(newdata))
  ## the fixed-effects unit column was coerced to a factor at fitting time; do the
  ## same here (units dropped at fitting time, or unseen, give NA predictions)
  if (!is.null(object$fe) && object$fe %in% names(newdata) && !is.factor(newdata[[object$fe]]))
    newdata[[object$fe]] <- factor(as.character(newdata[[object$fe]]), levels = object$fe_units)
  ## a factor carrying its own contrasts attribute makes model.frame(xlev =)
  ## warn ("contrasts dropped"); the fitted contrasts are re-imposed below
  ## through contrasts.arg, so the attribute is redundant here
  for (nm in names(newdata))
    if (is.factor(newdata[[nm]]) && !is.null(attr(newdata[[nm]], "contrasts"))) attr(newdata[[nm]], "contrasts") <- NULL
  xl <- object$xlevels
  xlx <- if (is.null(xl)) NULL else xl[intersect(names(xl), .iord_varnames(tx))]
  new_level <- function(e) stop("'newdata' contains a factor level that was not in the estimation data (",
                                conditionMessage(e), "); predictions are not defined for new levels -- recode it ",
                                "to a fitted level or refit the model.", call. = FALSE)
  mfx <- tryCatch(stats::model.frame(tx, newdata, xlev = xlx, na.action = stats::na.pass), error = new_level)
  Xf <- stats::model.matrix(tx, mfx, contrasts.arg = object$contrasts)
  keep <- attr(Xf, "assign") != 0L
  Xf <- Xf[, keep, drop = FALSE]
  Xp  <- Xf[, colnames(object$Xp),  drop = FALSE]
  Xnp <- Xf[, colnames(object$Xnp), drop = FALSE]
  n <- nrow(Xf)
  if (object$inflated) {
    xlz <- if (is.null(xl)) NULL else xl[intersect(names(xl), .iord_varnames(object$terms_z))]
    mfz <- tryCatch(stats::model.frame(object$terms_z, newdata, xlev = xlz, na.action = stats::na.pass), error = new_level)
    Z <- stats::model.matrix(object$terms_z, mfz, contrasts.arg = object$contrasts_z)
    Z <- Z[, colnames(object$Z), drop = FALSE]
  } else Z <- matrix(0, n, 0L)
  getoff <- function(o) {
    if (is.null(o)) return(rep(0, n))
    v <- if (is.character(o) && length(o) == 1L) newdata[[o]] else o
    if (length(v) != n) stop("offset must have one entry per row of 'newdata'.")
    as.numeric(v)
  }
  list(Xp = Xp, Xnp = Xnp, Z = Z, offx = getoff(offset), offz = getoff(offset_inflation), n = n)
}

## names of the variables of a model frame, as written in the formula
## (`factor(x)`, not `x`): the names under which factor levels are stored
.iord_varnames <- function(tt) vapply(as.list(attr(tt, "variables"))[-1L], function(v) paste(deparse(v, width.cutoff = 500L, backtick = !is.symbol(v)), collapse = " "), "")

## Jacobian of a quantity of interest in the internal parameters. The numerical
## step is taken in standardized parameters (coefficients times the covariates'
## standard deviations), so the units of the covariates do not matter.
.iord_qoi_jacobian <- function(f, object) {
  m <- .scale_mult(object$spec, .col_scales(object$Xp, object$weights), .col_scales(object$Xnp, object$weights),
                   .col_scales(object$Z, object$weights))
  sweep(numDeriv::jacobian(function(u) f(u * m), object$theta / m), 2L, m, "/")
}

## with correlated errors and one split, P(y = j | s = 1) is the joint
## probability of the category and the ordered regime over that of the regime;
## NA where the regime probability is too small for the ratio to be computed
.iord_given_regime <- function(P, pk_ord, q, k) {
  P[, k + 1L] <- pk_ord
  P <- P / as.numeric(q)
  P[as.numeric(q) < 1e-10, ] <- NA_real_
  P
}

## probability decomposition at parameter vector `theta` (raw scale) for a
## design list D (Xp, Xnp, Z, offx, offz). For random-intercept fits the
## returned `prob`/`prob_out`/`q` are marginal (population-averaged) and
## `cprob`/`cprob_out`/`cq` conditional on u = v = 0; `eta`/`a` are the
## fixed-effect linear predictors.
.iord_probs_design <- function(object, theta, D) {
  sp <- object$spec
  ns <- if (is.null(sp$nsplit)) 1L else sp$nsplit
  if (!isTRUE(sp$re)) {
    pr <- iord_probs_cpp(theta, D$Xp, D$Xnp, D$Z, D$offx, D$offz, sp$J, sp$link_code, sp$k,
                         sp$correlated, sp$tau_incr, ns)
    pr$cprob <- pr$prob; pr$cprob_out <- pr$prob_out; pr$cq <- pr$q; pr$cpk_ord <- pr$pk_ord
  } else {
    pr <- iord_re_probs_cpp(theta, D$Xp, D$Xnp, D$Z, D$offx, D$offz, sp$J, sp$link_code, sp$k,
                            sp$correlated, sp$tau_incr, ns, sp$re_infl, object$gh$x, object$gh$w)
    nfix <- length(theta) - length(sp$idx$lsig)
    fe <- iord_probs_cpp(theta[seq_len(nfix)], D$Xp, D$Xnp, D$Z, D$offx, D$offz, sp$J, sp$link_code, sp$k,
                         sp$correlated, sp$tau_incr, ns)
    pr$eta <- fe$eta; pr$a <- fe$a
  }
  if (isTRUE(sp$correlated) && ns == 1L) {
    pr$prob_out <- .iord_given_regime(pr$prob, pr$pk_ord, pr$q, sp$k)
    pr$cprob_out <- .iord_given_regime(pr$cprob, pr$cpk_ord, pr$cq, sp$k)
  }
  colnames(pr$prob) <- colnames(pr$prob_out) <- colnames(pr$cprob) <- colnames(pr$cprob_out) <- object$levels
  if (ns > 1L) { pr$q <- as.matrix(pr$q); pr$cq <- as.matrix(pr$cq); colnames(pr$q) <- colnames(pr$cq) <- object$split_levels
                 pr$a <- as.matrix(pr$a); colnames(pr$a) <- object$split_levels }
  pr
}

## the two components of P(y = k): through the inflation process and through the
## ordered stage (Harris and Zhao's two types of zeros); n x 2 matrix
.iord_zeros <- function(object, pr) {
  pk <- pr$prob[, object$k + 1L]; po <- as.numeric(pr$pk_ord)
  cbind(inflation = pk - po, ordered = po)
}

## ... for the fitted design (newdata = NULL) or a new design
.iord_probs <- function(object, theta = object$theta, newdata = NULL, offset = NULL, offset_inflation = NULL) {
  D <- if (is.null(newdata)) list(Xp = object$Xp, Xnp = object$Xnp, Z = object$Z,
                                  offx = object$offset, offz = object$offset_inflation)
       else .iord_newdesign(object, newdata, offset, offset_inflation)
  .iord_probs_design(object, theta, D)
}

#' Predictions from an ordered / inflated ordered fit
#'
#' @param object An `"iord"` object.
#' @param newdata Optional data frame of covariate profiles; if omitted, the
#'   estimation data are used. Every covariate of both equations must be
#'   present (a missing one is an error); extra columns are ignored; a factor
#'   level not seen at estimation is an error; rows with missing covariate
#'   values give `NA` predictions.
#' @param type What to return:
#'   * `"prob"` (default): the n x J matrix of category probabilities
#'     \eqn{P(y = j)} (for random-intercept fits: marginal over the random
#'     intercept, i.e. population-averaged);
#'   * `"prob_conditional"`: for random-intercept fits, the category
#'     probabilities at \eqn{u = 0} (a median unit); identical to `"prob"`
#'     otherwise;
#'   * `"class"`: the modal category (a factor with the response levels);
#'   * `"prob_outcome"`: the ordered-stage probabilities
#'     \eqn{P(y = j \mid s = 1)} (equal to `"prob"` for uninflated models).
#'     With `split = "category"` there is no single ordered regime, and these
#'     are the probabilities \eqn{P(y^* = j)} before any case is moved to the
#'     inflated category;
#'   * `"regime"`: \eqn{P(s = 1)}, the probability of the ordered
#'     (non-inflated) regime (1 for uninflated models);
#'   * `"inflated"`: \eqn{P(s = 0) = 1 - P(s = 1)};
#'   * `"posterior"`: the posterior probability that an observation in the
#'     inflated category is an inflated case,
#'     \eqn{P(s = 0 \mid y = k) = (1 - P(s = 1)) / P(y = k)}, and 0 for
#'     observations in other categories (needs the response: available for the
#'     estimation data, or when `newdata` contains it); under a
#'     category-specific split, the probability that the observation was
#'     tempered into \eqn{k} from another category;
#'   * `"zeros"`: the two components of \eqn{P(y = k)} -- an n x 2 matrix
#'     with columns `inflation` (through the inflation process:
#'     \eqn{1 - P(s = 1)} under a common split, or the tempered mass under a
#'     category-specific split) and `ordered` (through the ordered stage:
#'     \eqn{P(s = 1, y^* = k)}), which sum to \eqn{P(y = k)} -- Harris and
#'     Zhao's (2007) two types of zeros;
#'   * `"mean"`: the expected category index \eqn{\sum_j j\,P(y = j)} on the
#'     0, ..., J-1 scale;
#'   * `"cumulative"`: the n x (J-1) matrix of \eqn{P(y \le j)};
#'   * `"link"`: the outcome-equation linear predictor \eqn{x'\beta} (a matrix
#'     with one column per cutpoint when any term is non-parallel);
#'   * `"link_inflation"`: the inflation-equation linear predictor
#'     \eqn{z'\gamma} (one column per split equation under a
#'     category-specific split).
#'
#'   Under a category-specific split (`split = "category"`), `"regime"` and
#'   `"inflated"` return an n x (J-1) matrix with one column per non-inflated
#'   category (\eqn{P(s_j = 1)} for a unit whose ordered outcome would be
#'   \eqn{j}).
#' @param offset,offset_inflation Optional offsets for `newdata` (column names
#'   in `newdata` or numeric vectors); the fitted offsets are used when
#'   `newdata` is `NULL`.
#' @param se.fit If `TRUE` (probability types only, including `"zeros"`,
#'   `"mean"`, and `"cumulative"`), also return delta-method standard errors:
#'   a list with `fit` and `se.fit` of the same shape.
#' @param ... Unused.
#' @return A numeric vector, matrix, or factor as described under `type`; with
#'   `se.fit = TRUE`, a list `fit` / `se.fit`.
#' @examples
#' data(bp)
#' m <- iop(violence ~ loggdppc + parliament + disaster | loggdppc + parliament + disaster,
#'          data = bp, inflate = "bottom")
#' head(predict(m), 3)                                  # P(y = j)
#' head(predict(m, type = "class"), 3)                  # modal category
#' head(predict(m, type = "prob_outcome"), 3)           # P(y = j | ordered regime)
#' summary(predict(m, type = "inflated"))               # P(structurally peaceful)
#' ## posterior probability that an observed "none" is a structural zero
#' summary(predict(m, type = "posterior")[bp$violence == "none"])
#' ## covariate profiles, with delta-method standard errors
#' nd <- data.frame(loggdppc = c(7, 9), parliament = 0, disaster = 0)
#' predict(m, newdata = nd, se.fit = TRUE)
#' predict(m, newdata = nd, type = "regime")
#' @seealso [first_difference()] and [ame()] for changes in these
#'   probabilities; [fitted()] (the `"prob"` matrix at the estimation data);
#'   [ranef()] for random-intercept fits.
#' @family quantities of interest
#' @method predict iord
#' @export
predict.iord <- function(object, newdata = NULL,
                         type = c("prob", "prob_conditional", "class", "prob_outcome", "regime", "inflated", "posterior",
                                  "zeros", "mean", "cumulative", "link", "link_inflation"),
                         offset = NULL, offset_inflation = NULL, se.fit = FALSE, ...) {
  type <- match.arg(type)
  general <- isTRUE(object$nsplit > 1L)
  if (type == "zeros" && !object$inflated) stop("type = \"zeros\" applies to inflated models only.")
  regime_of <- function(pr) if (general) pr$q else as.numeric(pr$q)
  pick <- function(pr) switch(type, prob = pr$prob, prob_conditional = pr$cprob, prob_outcome = pr$prob_out,
                              regime = regime_of(pr), inflated = 1 - regime_of(pr),
                              zeros = .iord_zeros(object, pr),
                              mean = as.numeric(pr$prob %*% (seq_len(object$J) - 1L)),
                              cumulative = { cm <- t(apply(pr$prob, 1L, cumsum))[, -object$J, drop = FALSE]
                                             colnames(cm) <- paste0("<=", object$levels[-object$J]); cm })
  if (isTRUE(se.fit)) {
    if (!type %in% c("prob", "prob_conditional", "prob_outcome", "regime", "inflated", "zeros", "mean", "cumulative"))
      stop("se.fit is available for the probability types only.")
    if (is.null(object$vcov_raw)) stop("No covariance available; refit with se != \"none\".")
    D <- if (is.null(newdata)) list(Xp = object$Xp, Xnp = object$Xnp, Z = object$Z, offx = object$offset, offz = object$offset_inflation)
         else .iord_newdesign(object, newdata, offset, offset_inflation)
    f <- function(th) as.vector(pick(.iord_probs_design(object, th, D)))
    est <- pick(.iord_probs_design(object, object$theta, D))
    G <- .iord_qoi_jacobian(f, object)
    se <- sqrt(pmax(rowSums((G %*% object$vcov_raw) * G), 0))
    se <- if (is.matrix(est)) matrix(se, nrow(est), ncol(est), dimnames = dimnames(est)) else se
    return(list(fit = est, se.fit = se))
  }
  pr <- .iord_probs(object, newdata = newdata, offset = offset, offset_inflation = offset_inflation)
  switch(type,
    prob = pr$prob,
    prob_conditional = pr$cprob,
    class = factor(object$levels[max.col(pr$prob, ties.method = "first")], levels = object$levels),
    prob_outcome = pr$prob_out,
    regime = regime_of(pr),
    inflated = 1 - regime_of(pr),
    zeros = pick(pr),
    mean = pick(pr),
    cumulative = pick(pr),
    posterior = {
      if (!object$inflated) return(rep(0, nrow(pr$prob)))
      yv <- if (is.null(newdata)) object$y else {
        rn <- all.vars(object$formula)[1L]
        if (!rn %in% names(newdata)) stop("type = \"posterior\" needs the response (", rn, ") in 'newdata'.")
        yy <- newdata[[rn]]
        if (is.character(yy)) yy <- factor(yy)
        yi <- if (is.factor(yy)) match(as.character(yy), object$levels) else match(as.character(yy), object$levels)
        if (anyNA(yi)) stop("'newdata' response has values outside the fitted categories.")
        yi - 1L
      }
      out <- numeric(length(yv))
      atk <- yv == object$k
      if (general) { z <- .iord_zeros(object, pr); out[atk] <- z[atk, "inflation"] / pr$prob[atk, object$k + 1L] }
      else out[atk] <- (1 - pr$q[atk]) / pr$prob[atk, object$k + 1L]
      out
    },
    link = if (ncol(object$Xnp)) pr$eta else as.numeric(pr$eta[, 1L]),
    link_inflation = if (general) pr$a else as.numeric(pr$a))
}

#' Update and refit an iord model
#'
#' `update()` modifies the stored call and refits. For the two-part formulas
#' of [iop()] and [iol()] the `formula.` argument may itself be two-part:
#' `. ~ . + x3 | .` adds `x3` to the outcome equation and keeps the inflation
#' equation, `. ~ . | . + z2` changes only the inflation equation, and a
#' one-part `. ~ . + x3` changes the outcome equation and keeps the inflation
#' equation ([stats::update.formula()] alone would fold the `|` into the
#' outcome part). Other arguments replace or add to the stored call as in
#' [stats::update()].
#'
#' @param object a fitted `"iord"` model.
#' @param formula. changes to the formula, as in [stats::update.formula()],
#'   optionally two-part (see Description).
#' @param ... further arguments to the estimator, replacing those in the
#'   stored call (`data = `, `se = `, `inflate = `, ...).
#' @param evaluate if `FALSE`, return the modified call unevaluated.
#' @return the refitted model (or the modified call). As with every `update()`
#'   method, the refit evaluates the stored call in the calling environment, so
#'   the data object named in the original call must exist there; a fit
#'   restored with `readRDS()` in a fresh session can be updated only once that
#'   object is available again (`predict()`, `summary()`, and the table methods
#'   need nothing beyond the fit itself).
#' @examples
#' data(bp)
#' m <- oprobit(violence ~ loggdppc + parliament, data = bp)
#' m2 <- update(m, . ~ . + disaster)
#' m3 <- update(m, se = "robust")
#' ## two-part formulas: change one equation at a time
#' mi <- iop(violence ~ loggdppc | parliament, data = bp, inflate = "bottom")
#' mi2 <- update(mi, . ~ . + disaster | .)     # outcome equation only
#' update(mi, . ~ . | . + disaster, evaluate = FALSE)   # the call that would refit
#' @method update iord
#' @export
update.iord <- function(object, formula., ..., evaluate = TRUE) {
  call <- object$call
  if (is.null(call)) stop("'object' has no stored call to update.")
  extras <- match.call(expand.dots = FALSE)$...
  if (!missing(formula.)) {
    old <- object$formula
    op <- .split_bar(old)
    np <- .split_bar(formula.)
    if (np$has_bar && .split_bar(np$outcome)$has_bar)
      stop("'formula.' may contain at most one `|` (outcome part | inflation part).")
    if (np$has_bar && !op$has_bar)
      stop("'formula.' has an inflation part (`| z`) but the fit has no inflation equation; refit with iop() or iol() instead of update().")
    if (op$has_bar) {
      out_new <- stats::update.formula(op$outcome, np$outcome)
      inf_new <- if (np$has_bar) stats::update.formula(op$inflation, np$inflation) else op$inflation
      new <- out_new
      new[[3L]] <- call("|", out_new[[3L]], inf_new[[2L]])
      environment(new) <- environment(old)
      call$formula <- new
    } else {
      call$formula <- stats::update.formula(old, formula.)
    }
  }
  if (length(extras)) {
    existing <- !is.na(match(names(extras), names(call)))
    for (a in names(extras)[existing]) call[[a]] <- extras[[a]]
    if (any(!existing)) {
      call <- c(as.list(call), extras[!existing])
      call <- as.call(call)
    }
  }
  if (evaluate) eval(call, parent.frame()) else call
}
