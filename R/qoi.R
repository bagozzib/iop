## ---------------------------------------------------------------------------
## Quantities of interest: first differences in category and regime
## probabilities for a change in one covariate, by stage, with delta-method or
## simulation (Krinsky-Robb) intervals, at a covariate profile or averaged
## over the estimation data.
##
## Unified contract: every first_difference() returns a data frame of class
## c("iop_fd", "data.frame") with columns
##   component | from | to | diff | lower | upper | method
## where component is a category label (P(y = j)) or "P(ordered regime)".
## Unknown arguments error loudly (no silent ... swallowing).
## ---------------------------------------------------------------------------

.fd_dots <- function(...) {
  if (...length() > 0L) {
    nm <- names(list(...)); nm <- if (is.null(nm)) "<positional>" else ifelse(nzchar(nm), nm, "<positional>")
    stop("unused argument(s) for first_difference(): ", paste(nm, collapse = ", "), call. = FALSE)
  }
  invisible(NULL)
}

## the "typical" covariate profile: weighted means of numeric variables, modal
## level of factors/characters/logicals, over the estimation data
.iord_profile <- function(object) {
  d <- object$data; w <- object$weights
  out <- lapply(d, function(v) {
    if (is.numeric(v)) stats::weighted.mean(v, w)
    else { tb <- tapply(w, as.character(v), sum); vv <- names(tb)[which.max(tb)]
           if (is.factor(v)) factor(vv, levels = levels(v)) else if (is.logical(v)) as.logical(vv) else vv }
  })
  as.data.frame(out, stringsAsFactors = FALSE, check.names = FALSE)
}

## set variable `var` to `value` in a data frame, respecting its type
.set_var <- function(d, var, value) {
  v <- d[[var]]
  if (is.factor(v)) {
    if (!as.character(value) %in% levels(v)) stop("'", value, "' is not a level of ", var, ".")
    d[[var]] <- factor(rep(as.character(value), nrow(d)), levels = levels(v))
  } else if (is.logical(v)) d[[var]] <- rep(as.logical(value), nrow(d))
  else d[[var]] <- rep(value, nrow(d))
  d
}

## the quantities a first difference / marginal effect is reported for: category
## probabilities, the regime probability (one per split equation under a
## category-specific split), and optionally the two components of P(y = k)
## `w` are the prior weights of the rows being averaged (the fit's weights when
## averaging over the estimation data; NULL for a single profile)
.qoi_vec <- function(object, pr, decompose = FALSE, w = NULL) {
  wm <- function(M) { M <- as.matrix(M); if (is.null(w)) colMeans(M) else as.numeric(crossprod(w, M)) / sum(w) }
  out <- wm(pr$prob)
  if (object$inflated) out <- c(out, wm(pr$q))
  if (decompose && object$inflated) { z <- .iord_zeros(object, pr); out <- c(out, wm(z)) }
  out
}
.qoi_components <- function(object, decompose = FALSE) {
  comp <- paste0("P(y = ", object$levels, ")")
  if (object$inflated)
    comp <- c(comp, if (isTRUE(object$nsplit > 1L)) paste0("P(ordered regime | ", object$split_levels, ")") else "P(ordered regime)")
  if (decompose && object$inflated)
    comp <- c(comp, paste0("P(y = ", object$inflate, ": inflation)"), paste0("P(y = ", object$inflate, ": ordered)"))
  comp
}

## category + regime probabilities (averaged over rows) at parameter theta, with
## the outcome design from `d_out` and the inflation design from `d_inf`
.fd_quantities <- function(object, theta, d_out, d_inf, decompose = FALSE, w = NULL) {
  Do <- .iord_newdesign(object, d_out); Di <- .iord_newdesign(object, d_inf)
  pr <- .iord_probs_design(object, theta, list(Xp = Do$Xp, Xnp = Do$Xnp, Z = Di$Z, offx = Do$offx, offz = Di$offz))
  .qoi_vec(object, pr, decompose, w)
}

#' First differences in predicted probabilities
#'
#' The change in each category probability \eqn{P(y = j)} -- and, for inflated
#' models, in the ordered-regime probability \eqn{P(s = 1)} -- when one
#' covariate moves from `from` to `to`, holding the others at a profile
#' (default: weighted means of numeric covariates and modal levels of factors)
#' or averaging over every observation's own covariates (`average = TRUE`).
#' For inflated models the covariate can be moved in both equations (the
#' total effect), in the outcome equation only, or in the inflation equation
#' only; a covariate absent from an equation simply has no effect there.
#'
#' Intervals are by the delta method (analytic gradient of the probabilities
#' with respect to the parameters, from the fitted covariance) or by
#' simulation (`R` draws of the parameters from their asymptotic normal
#' distribution, percentile bounds; Krinsky and Robb 1986; King, Tomz and
#' Wittenberg 2000).
#'
#' @param object An `"iord"` object.
#' @param var Name of the covariate to move.
#' @param from,to Its two values (numbers, or level labels for a factor).
#' @param newdata Optional one-row data frame giving the profile of the other
#'   covariates; default is the typical profile described above. For a
#'   fixed-effects fit the default profile sits at the modal unit (ties go to
#'   the first level); `average = TRUE` evaluates every unit at its own
#'   fixed effect, which is usually the more natural summary there. For a
#'   random-intercept fit the probabilities are marginal over the intercept.
#' @param average If `TRUE`, average the first difference over the
#'   estimation data (each observation keeps its own other covariates);
#'   `newdata` is then ignored.
#' @param stage For inflated models: `"both"` (default), `"outcome"`, or
#'   `"inflation"`.
#' @param ci `"delta"` (default), `"sim"`, or `"none"`.
#' @param level Confidence level.
#' @param R Number of simulation draws when `ci = "sim"`.
#' @param decompose For inflated models, also report the change in the two
#'   components of the inflated-category probability -- through the inflation
#'   process and through the ordered stage (see `predict(type = "zeros")`),
#'   the decomposition of Harris and Zhao (2007).
#' @param ... Unused; unknown arguments are an error.
#' @return A data frame of class `c("iop_fd", "data.frame")` with one row per
#'   category (and one for `P(ordered regime)` in inflated models -- one per
#'   non-inflated category under a category-specific split -- plus the two
#'   components of the inflated-category probability when
#'   `decompose = TRUE`): `component`, `from`, `to`, `diff`, `lower`, `upper`,
#'   `method`.
#' @references King, G., Tomz, M. and Wittenberg, J. (2000). Making the most of
#'   statistical analyses: improving interpretation and presentation.
#'   \emph{American Journal of Political Science}, 44, 347-361. Harris, M.N.
#'   and Zhao, X. (2007). A zero-inflated ordered probit model, with an
#'   application to modelling tobacco consumption. \emph{Journal of
#'   Econometrics}, 141, 1073-1099.
#' @examples
#' set.seed(7)
#' d <- riop(600, beta = c(0.8, -0.5), tau = c(-0.6, 0.7), gamma = c(0.3, 1), inflate = "bottom")
#' m <- iop(y ~ x1 + x2 | z1, d, inflate = "bottom")
#' first_difference(m, "x1", from = -1, to = 1)
#' first_difference(m, "z1", from = -1, to = 1, stage = "inflation", average = TRUE)
#' first_difference(m, "z1", from = -1, to = 1, decompose = TRUE)     # the two types of zeros
#' plot(first_difference(m, "x1", from = -1, to = 1))
#' @seealso [predict.iord()], [ame()] for average marginal effects of every
#'   covariate, [plot.iop_fd()].
#' @family quantities of interest
#' @export
first_difference <- function(object, var, from, to, newdata = NULL, average = FALSE,
                             stage = c("both", "outcome", "inflation"), ci = c("delta", "sim", "none"),
                             level = 0.95, R = 1000, decompose = FALSE, ...) {
  .fd_dots(...)
  if (!inherits(object, "iord")) stop("'object' must be a fitted iop-package model.")
  stage <- match.arg(stage); ci <- match.arg(ci)
  if (!object$inflated && stage != "both") stop("'stage' applies only to inflated models.")
  if (!object$inflated && isTRUE(decompose)) stop("'decompose' applies only to inflated models.")
  if (!var %in% names(object$data)) stop("'", var, "' is not a variable in the model.")
  base <- if (average) object$data else if (is.null(newdata)) .iord_profile(object) else {
    if (!is.data.frame(newdata) || nrow(newdata) != 1L) stop("'newdata' must be a one-row data frame.")
    newdata
  }
  d_from <- .set_var(base, var, from); d_to <- .set_var(base, var, to)
  ## "from" uses d_from in both equations; "to" moves the covariate in the
  ## outcome design, the inflation design, or both, according to `stage`
  out_from <- d_from; inf_from <- d_from
  out_to  <- if (stage == "inflation") d_from else d_to
  inf_to  <- if (stage == "outcome")   d_from else d_to
  w <- if (average) object$weights else NULL                # averages over the data honour the fit's weights
  qfun <- function(th) .fd_quantities(object, th, out_to, inf_to, decompose, w) - .fd_quantities(object, th, out_from, inf_from, decompose, w)
  pf <- .fd_quantities(object, object$theta, out_from, inf_from, decompose, w)
  pt <- .fd_quantities(object, object$theta, out_to, inf_to, decompose, w)
  comp <- .qoi_components(object, decompose)
  lower <- upper <- rep(NA_real_, length(comp)); method <- "none"
  if (ci != "none" && !is.null(object$vcov_raw)) {
    V <- object$vcov_raw; zq <- stats::qnorm(1 - (1 - level) / 2)
    if (ci == "delta") {
      G <- .iord_qoi_jacobian(qfun, object)
      se <- sqrt(pmax(rowSums((G %*% V) * G), 0))
      lower <- (pt - pf) - zq * se; upper <- (pt - pf) + zq * se; method <- "delta"
    } else {
      draws <- MASS::mvrnorm(R, object$theta, V)
      sims <- apply(draws, 1L, qfun)
      if (is.null(dim(sims))) sims <- matrix(sims, nrow = 1L)
      a <- (1 - level) / 2
      lower <- apply(sims, 1L, stats::quantile, a); upper <- apply(sims, 1L, stats::quantile, 1 - a)
      method <- paste0("simulation (R=", R, ")")
    }
  } else if (ci != "none") warning("No covariance available (se = \"none\"); intervals are NA.")
  out <- data.frame(component = comp, from = pf, to = pt, diff = pt - pf, lower = lower, upper = upper,
                    method = method, row.names = NULL, stringsAsFactors = FALSE)
  attr(out, "var") <- var; attr(out, "values") <- c(from, to); attr(out, "stage") <- stage; attr(out, "average") <- average
  attr(out, "profile") <- if (is.null(newdata)) "typical" else "supplied"
  class(out) <- c("iop_fd", "data.frame")
  out
}

#' @export
print.iop_fd <- function(x, digits = 3, ...) {
  cat(sprintf("First differences: %s from %s to %s%s%s\n", attr(x, "var"), attr(x, "values")[1], attr(x, "values")[2],
              if (attr(x, "stage") != "both") paste0(" (", attr(x, "stage"), " equation only)") else "",
              if (isTRUE(attr(x, "average"))) " [averaged over the estimation data]" else if (identical(attr(x, "profile"), "supplied")) " [at the profile in 'newdata']" else " [at the typical profile]"))
  y <- as.data.frame(x); num <- vapply(y, is.numeric, logical(1)); y[num] <- lapply(y[num], round, digits)
  if (all(is.na(y$lower))) y$lower <- y$upper <- NULL
  if (all(y$method == "none")) y$method <- NULL
  print.data.frame(y, row.names = FALSE)
  invisible(x)
}
