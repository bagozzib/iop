## ---------------------------------------------------------------------------
## broom (tidyverse) integration for "iord" fits; registered only when broom is
## installed (Suggests). modelsummary consumes these; texreg is served in zzz.R.
## ---------------------------------------------------------------------------

#' Tidy an ordered / inflated ordered fit (broom method)
#'
#' @param x An `"iord"` object.
#' @param conf.int If `TRUE`, add `conf.low`/`conf.high` (see [confint.iord()]).
#' @param vcov Optional covariance matrix of the parameters, such as one from
#'   \pkg{sandwich}, used in place of the fit's own.
#' @param conf.level Confidence level for the interval.
#' @param ... Unused.
#' @return A data frame with one row per parameter: `term`, `estimate`,
#'   `std.error`, `statistic`, `p.value`, and `component` (one of `"outcome"`,
#'   `"cutpoint"`, `"inflation"`, `"rho"`); inflation terms keep their
#'   `infl_` prefix so both equations' terms stay distinct in tables.
#' @examples
#' if (requireNamespace("broom", quietly = TRUE)) {
#'   data(bp)
#'   m <- iop(violence ~ loggdppc + disaster | loggdppc + disaster, data = bp, inflate = "bottom")
#'   broom::tidy(m, conf.int = TRUE)
#'   broom::glance(m)
#'   head(broom::augment(m))
#' }
#' @seealso [summary.iord()]; `modelsummary::modelsummary()` consumes these
#'   methods, and `texreg::screenreg()` uses the package's `extract()` method;
#'   both carry the fit's `converged`/`boundary`/`ill_conditioned` flags.
#' @family broom methods
#' @exportS3Method broom::tidy
tidy.iord <- function(x, conf.int = FALSE, conf.level = 0.95, vcov = NULL, ...) {
  s <- summary(x)
  ct <- if (is.null(vcov)) s$coefficients else .iop_coef_table(x, vcov)
  out <- data.frame(term = rownames(ct), estimate = ct[, 1L], std.error = ct[, 2L], statistic = ct[, 3L],
                    p.value = ct[, 4L], component = s$block, row.names = NULL, stringsAsFactors = FALSE)
  if (conf.int && (!is.null(x$vcov) || !is.null(vcov))) {
    ci <- .iop_wald_ci(x, vcov, conf.level)
    out$conf.low <- ci[, 1L]; out$conf.high <- ci[, 2L]
  }
  out
}

#' Glance at an ordered / inflated ordered fit (broom method)
#'
#' @param x An `"iord"` object.
#' @param ... Unused.
#' @return A one-row data frame: `logLik`, `AIC`, `BIC`, `df`, `nobs`, for
#'   inflated models `inflate` (the category) and `share_inflated` (its
#'   observed share), `rho` for correlated fits (one column per split equation
#'   with `split = "category"`), and the fit-quality flags
#'   `converged`, `boundary`, and `ill_conditioned` (see `?iop`, section
#'   "Diagnostics and fixed thresholds"), so that tables built with
#'   \pkg{modelsummary} or by filtering `glance()` output carry them.
#' @seealso [compare_models()] for several fits side by side.
#' @family broom methods
#' @exportS3Method broom::glance
glance.iord <- function(x, ...) {
  out <- data.frame(logLik = x$loglik, AIC = -2 * x$loglik + 2 * x$df, BIC = -2 * x$loglik + log(if (is.null(x$nobs_weighted)) x$n else x$nobs_weighted) * x$df,
                    df = x$df, nobs = x$n, row.names = NULL)
  if (x$inflated) { out$inflate <- x$inflate; out$share_inflated <- stats::weighted.mean(x$y == x$k, x$weights) }
  if (x$correlated) {
    if (length(x$rho) == 1L) out$rho <- unname(x$rho)
    else out[paste0("rho_", x$split_levels)] <- as.list(unname(x$rho))
  }
  ## the fit-quality flags travel with the table so that a pipeline can filter
  ## or annotate on them without anyone having read the console
  out$converged <- isTRUE(x$converged)
  out$boundary <- isTRUE(x$boundary)
  out$ill_conditioned <- isTRUE(x$ill_conditioned)
  out
}

#' Augment data with fitted classes and regime probabilities (broom method)
#'
#' @param x An `"iord"` object.
#' @param ... Unused.
#' @return The estimation data with `.fitted` (the modal category), `.prob_<level>`
#'   columns, and for inflated models `.regime` (fitted \eqn{P(s = 1)}).
#' @seealso [predict.iord()] for the full set of prediction types.
#' @family broom methods
#' @exportS3Method broom::augment
augment.iord <- function(x, ...) {
  d <- x$data
  d$.fitted <- predict(x, type = "class")
  P <- x$fitted.values; colnames(P) <- paste0(".prob_", x$levels)
  d <- cbind(d, as.data.frame(P))
  if (x$inflated) d$.regime <- x$regime
  rownames(d) <- NULL
  d
}
