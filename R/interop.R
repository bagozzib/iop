## ---------------------------------------------------------------------------
## Methods for other packages' generics: estfun() and bread() (sandwich),
## llobs() (micsr), get_coef(), set_coef(), get_vcov() and get_predict()
## (marginaleffects), and the accessors of insight. All of these packages are
## in Suggests; each method is registered when its package is loaded. The
## parameter vector is the one coef() and vcov() report: outcome coefficients,
## cutpoints, inflation coefficients, rho and random-effect standard deviations.
## ---------------------------------------------------------------------------

.iop_no_jackknife <- function(x, what) {
  if (!identical(x$fe_correction, "none"))
    stop(what, " is not available for a jackknife-corrected fit, whose estimates do not maximize its likelihood.",
         call. = FALSE)
  invisible(x)
}

.iop_scores <- function(x) .iord_fns(.iord_design_of(x), x$spec)$scores(x$theta)

#' Methods for the sandwich and micsr packages
#'
#' `estfun()` and `bread()` methods let `sandwich()`, `vcovCL()` (types HC0 and
#' HC1) and `vcovHAC()` of the \pkg{sandwich} package work on a fit after it is
#' made. `vcovHC()` and `vcovBS()` need parts of a linear model and do not work. An `llobs()` method
#' does the same for `ndvuong()` of the \pkg{micsr} package, the
#' non-degenerate Vuong test of Shi (2015).
#'
#' `estfun()` returns one row per observation and one column per parameter, in
#' the order and on the scale of `coef()`. For a fit with a random
#' intercept the independent contributions are the units', so there is one row
#' per unit. `sandwich::sandwich()` gives the covariance of `se = "robust"`,
#' and `sandwich::vcovCL(, cadjust = FALSE)` that of `se = "cluster"`. The
#' cluster vector needs one value per row of `estfun()`: one per observation
#' used in the fit (`d[rownames(m$data), "country"]` when rows of `d` were
#' dropped for missing values), or one per unit for a random-intercept fit.
#'
#' `llobs()` returns the observations' log-likelihood contributions. It is not
#' available for weighted fits or for fits with a random intercept.
#' `ndvuong()` cannot tell whether two fits use the same observations, so check
#' this when covariates have missing values; [vuong()] stops if they differ.
#'
#' @section Testing for inflation:
#' The test of Shi (2015) compares two models that may be non-nested or
#' overlapping. It suits comparisons such as an inflated probit against an
#' inflated logit, or two inflated models with different splitting equations.
#' It requires each model's parameters to be identified and in the interior of
#' the parameter space. That fails for an inflated model when the data contain
#' no inflation, because the splitting coefficients are then not identified. In
#' simulated data without inflation, `ndvuong(nested = TRUE)` rejected the plain
#' ordered model far more often than its nominal level, so it should not be
#' used to test for inflation. [inflation_test()] with `boot` gives a
#' parametric-bootstrap test of that hypothesis.
#'
#' @param x An `"iord"` fit.
#' @param ... Unused.
#' @return `estfun()` a matrix, `bread()` a square matrix, `llobs()` a numeric
#'   vector.
#' @references Shi, X. (2015). A nondegenerate Vuong test. *Quantitative
#'   Economics*, 6(1), 85--121. \doi{10.3982/QE382}
#' @examples
#' set.seed(1)
#' d <- riop(500, beta = c(0.8, -0.5), tau = c(-0.6, 0.7), gamma = c(0.3, 1), inflate = "bottom")
#' m <- iop(y ~ x1 + x2 | z1, d, inflate = "bottom")
#' if (requireNamespace("sandwich", quietly = TRUE))
#'   sqrt(diag(sandwich::sandwich(m)))
#' @name iop_sandwich
#' @seealso [vcov.iord()], [vuong()], [inflation_test()]
#' @family inference methods
NULL

#' @rdname iop_sandwich
#' @exportS3Method sandwich::estfun
estfun.iord <- function(x, ...) {
  .iop_no_jackknife(x, "estfun()")
  S <- .iop_scores(x) %*% solve(.iord_jacobian(x$theta, x$spec))
  dimnames(S) <- list(NULL, names(x$coefficients))
  S
}

#' @rdname iop_sandwich
#' @exportS3Method sandwich::bread
bread.iord <- function(x, ...) {
  .iop_no_jackknife(x, "bread()")
  fn <- .iord_fns(.iord_design_of(x), x$spec)
  sc <- .scale_mult(x$spec, .col_scales(x$Xp, x$weights), .col_scales(x$Xnp, x$weights), .col_scales(x$Z, x$weights))
  V <- .iord_vcov_raw(x$theta, fn, "analytic", scale = sc)
  if (is.null(V)) stop("The information matrix could not be computed for this fit.", call. = FALSE)
  J <- .iord_jacobian(x$theta, x$spec)
  V <- J %*% V %*% t(J)
  dimnames(V) <- rep(list(names(x$coefficients)), 2L)
  nrow(.iop_scores(x)) * V
}

#' @rdname iop_sandwich
#' @exportS3Method micsr::llobs
llobs.iord <- function(x, ...) {
  .iop_no_jackknife(x, "llobs()")
  if (!is.null(x$re)) stop("llobs() is not available for a random-intercept fit: its observations are not independent.",
                           call. = FALSE)
  if (any(x$weights != 1)) stop("llobs() is not available for a weighted fit.", call. = FALSE)
  as.numeric(.iord_lli(x))
}

## ---- marginaleffects ------------------------------------------------------

## marginaleffects accepts a class outside its own list only if this option names it
.iop_me_register <- function() {
  old <- getOption("marginaleffects_model_classes")
  if (is.null(old) || is.character(old)) options(marginaleffects_model_classes = union(old, "iord"))
  invisible()
}

#' Use a fit with the marginaleffects package
#'
#' Methods that let `predictions()`, `comparisons()`, `slopes()`,
#' `hypotheses()` and their averages, from the \pkg{marginaleffects} package
#' (Arel-Bundock, Greifer and Heiss 2024), work on any fit of this package.
#'
#' `type` takes the values of [predict.iord()] that give numbers: `"prob"` (the
#' default), `"prob_conditional"`, `"prob_outcome"`, `"cumulative"`, `"zeros"`,
#' `"regime"`, `"inflated"`, `"mean"`, `"link"` and `"link_inflation"`. Types
#' with one column per category return one estimate per category, labeled in
#' the `group` column. Covariates of both equations are found, so
#' `avg_slopes()` reports the total effect of a variable that enters both.
#'
#' Standard errors use the covariance chosen when the model was fit. Another
#' covariance matrix can be given as `vcov`. Averages do not use the fit's
#' weights unless they are passed as `wts`. A fit with an offset is not
#' supported, because the offset is not part of the data these functions
#' predict on; use [ame()] or [first_difference()].
#'
#' Loading this package adds its class to the option
#' `marginaleffects_model_classes`. If you set that option yourself afterwards,
#' include `"iord"`.
#'
#' @param model An `"iord"` fit.
#' @param coefs A named vector of parameter values.
#' @param vcov `NULL` or `TRUE` for the fit's own covariance, `FALSE` for none,
#'   or a covariance matrix of the parameters. The rows and columns of a named
#'   matrix are matched to the parameters by name.
#' @param newdata A data frame of predictor values.
#' @param type A prediction type; see Details.
#' @param ... Unused.
#' @return The objects \pkg{marginaleffects} expects from these methods.
#' @references Arel-Bundock, V., Greifer, N., and Heiss, A. (2024). How to
#'   interpret statistical models using marginaleffects for R and Python.
#'   *Journal of Statistical Software*, 111(9), 1--32.
#'   \doi{10.18637/jss.v111.i09}
#' @examples
#' set.seed(1)
#' d <- riop(400, beta = c(0.8, -0.5), tau = c(-0.6, 0.7), gamma = c(0.3, 1), inflate = "bottom")
#' m <- iop(y ~ x1 + x2 | z1, d, inflate = "bottom")
#' if (requireNamespace("marginaleffects", quietly = TRUE))
#'   marginaleffects::avg_slopes(m, variables = "x1")
#' @name iop_marginaleffects
#' @seealso [ame()], [first_difference()], [predict.iord()]
NULL

#' @rdname iop_marginaleffects
#' @exportS3Method marginaleffects::get_coef
get_coef.iord <- function(model, ...) model$coefficients

#' @rdname iop_marginaleffects
#' @exportS3Method marginaleffects::set_coef
set_coef.iord <- function(model, coefs, ...) {
  b <- model$coefficients
  if (is.null(names(coefs))) names(coefs) <- names(b)
  b[names(coefs)] <- coefs
  model$coefficients <- b
  model$theta <- .iord_raw_from_natural(b, model$theta, model$spec, rho_max = 1 - 1e-12)
  model
}

## a covariance matrix given by the user, in the order of the parameters
.iop_match_vcov <- function(model, V) {
  nm <- names(model$coefficients)
  if (!is.matrix(V) || !is.numeric(V))
    stop("Give 'vcov' as a matrix, or choose the kind of standard error when fitting (the 'se' argument).", call. = FALSE)
  if (!identical(dim(V), rep(length(nm), 2L)))
    stop("'vcov' must have one row and column for each of the fit's ", length(nm), " parameters.", call. = FALSE)
  given <- if (is.null(rownames(V))) colnames(V) else rownames(V)
  if (!is.null(given)) {
    if (!setequal(given, nm) || anyDuplicated(given) || (!is.null(colnames(V)) && !identical(colnames(V), given)))
      stop("The names of 'vcov' do not match the fit's parameters.", call. = FALSE)
    i <- match(nm, given); V <- V[i, i, drop = FALSE]
  }
  dimnames(V) <- list(nm, nm)
  V
}

## the coefficient table of summary() and the limits of confint(), with an
## optional covariance matrix in place of the fit's own
.iop_with_vcov <- function(model, vcov) {
  if (is.null(vcov) || isTRUE(vcov)) return(model)
  V <- .iop_match_vcov(model, vcov)
  Ji <- solve(.iord_jacobian(model$theta, model$spec))
  model$vcov <- V; model$vcov_raw <- Ji %*% V %*% t(Ji)
  model
}
.iop_coef_table <- function(model, vcov = NULL) summary(.iop_with_vcov(model, vcov))$coefficients
.iop_wald_ci <- function(model, vcov = NULL, level = 0.95) stats::confint(.iop_with_vcov(model, vcov), level = level)

#' @rdname iop_marginaleffects
#' @exportS3Method marginaleffects::get_vcov
get_vcov.iord <- function(model, vcov = NULL, ...) {
  if (isFALSE(vcov)) return(NULL)
  if (is.matrix(vcov)) return(.iop_match_vcov(model, vcov))
  if (!is.null(vcov) && !isTRUE(vcov))
    stop("Give 'vcov' as a matrix, or choose the kind of standard error when fitting (the 'se' argument).", call. = FALSE)
  model$vcov
}

#' @rdname iop_marginaleffects
#' @exportS3Method marginaleffects::get_predict
get_predict.iord <- function(model, newdata = NULL, type = "prob", ...) {
  if (any(model$offset != 0) || any(model$offset_inflation != 0))
    stop("A fit with an offset is not supported here; use ame(), first_difference() or predict().", call. = FALSE)
  if (is.null(type) || identical(type, "response")) type <- "prob"
  if (type %in% c("class", "posterior"))
    stop("type = \"", type, "\" is not available here; use predict().", call. = FALSE)
  if (is.null(newdata)) newdata <- model$data
  p <- stats::predict(model, newdata = newdata, type = type)
  id <- if ("rowid" %in% names(newdata)) newdata[["rowid"]] else seq_len(nrow(newdata))
  if (is.null(dim(p))) return(data.frame(rowid = id, estimate = as.numeric(p)))
  g <- colnames(p); if (is.null(g)) g <- as.character(seq_len(ncol(p)))
  data.frame(rowid = rep(id, times = ncol(p)), group = factor(rep(g, each = nrow(p)), levels = g),
             estimate = as.vector(p))
}

## ---- insight (used by marginaleffects, parameters and other packages) -----

#' @exportS3Method insight::find_formula
find_formula.iord <- function(x, ...) {
  resp <- x$formula[[2L]]
  f <- list(conditional = stats::reformulate(c(.iop_labels(x$terms_x)), response = resp))
  if (x$inflated) f$zero_inflated <- stats::reformulate(.iop_labels(x$terms_z))
  f
}

.iop_labels <- function(tt) { l <- attr(tt, "term.labels"); if (length(l)) l else "1" }

#' @exportS3Method insight::get_data
get_data.iord <- function(x, ...) x$data

#' @exportS3Method insight::get_varcov
get_varcov.iord <- function(x, component = "all", vcov = NULL, ...) {
  use <- .iop_in_component(x, component)
  V <- if (is.null(vcov)) stats::vcov(x) else .iop_match_vcov(x, vcov)
  V[use, use, drop = FALSE]
}

.iop_component <- function(x) {
  comp <- rep("conditional", length(x$coefficients))
  comp[x$idx$tau] <- "alpha"; comp[x$idx$gamma] <- "zero_inflated"
  comp[c(x$idx$rho, x$idx$lsig)] <- "extra"
  comp
}

.iop_in_component <- function(x, component = "all") {
  comp <- .iop_component(x)
  if (is.null(component) || "all" %in% component) return(rep(TRUE, length(comp)))
  bad <- setdiff(component, c("conditional", "alpha", "zero_inflated", "extra"))
  if (length(bad)) stop("'component' must be \"all\", \"conditional\", \"alpha\", \"zero_inflated\" or \"extra\".", call. = FALSE)
  comp %in% component
}

#' @exportS3Method insight::find_parameters
find_parameters.iord <- function(x, component = "all", flatten = FALSE, ...) {
  use <- .iop_in_component(x, component)
  nm <- names(x$coefficients)[use]; comp <- .iop_component(x)[use]
  if (flatten) nm else split(nm, factor(comp, unique(comp)))
}

## no Component column: marginaleffects would paste it in front of the names, and
## hypotheses() would then not accept the names coef() shows
#' @exportS3Method insight::get_parameters
get_parameters.iord <- function(x, component = "all", ...) {
  use <- .iop_in_component(x, component)
  data.frame(Parameter = names(x$coefficients)[use], Estimate = unname(x$coefficients)[use], stringsAsFactors = FALSE)
}

#' @exportS3Method insight::get_statistic
get_statistic.iord <- function(x, ...) {
  ct <- .iop_coef_table(x)
  out <- data.frame(Parameter = rownames(ct), Statistic = unname(ct[, 3L]), Component = .iop_component(x),
                    stringsAsFactors = FALSE)
  attr(out, "statistic") <- "z-statistic"
  out
}

## parameters accepts only the classes on its own list, so the table is built here.
## `vcov` takes a matrix, as modelsummary passes it; requests that cannot be met
## stop, so that no table silently shows something else.
#' @exportS3Method parameters::model_parameters
model_parameters.iord <- function(model, ci = 0.95, vcov = NULL, ...) {
  dots <- list(...); dots <- dots[!vapply(dots, function(v) is.null(v) || isFALSE(v), logical(1))]
  harmless <- c("verbose", "effects", "ci_random", "digits", "ci_digits", "p_digits", "pretty_names", "summary")
  if (length(dots$ci_method) && dots$ci_method %in% c("wald", "normal")) dots$ci_method <- NULL
  bad <- setdiff(names(dots), harmless)
  if (length(bad)) stop("model_parameters() does not support ", paste0("'", bad, "'", collapse = ", "), " for this fit.",
                        call. = FALSE)
  if (length(ci) > 1L) stop("Give one confidence level in 'ci'.", call. = FALSE)
  ct <- .iop_coef_table(model, vcov)
  out <- data.frame(Parameter = rownames(ct), Coefficient = ct[, 1L], SE = ct[, 2L], row.names = NULL,
                    stringsAsFactors = FALSE)
  if (length(ci)) {
    lim <- .iop_wald_ci(model, vcov, ci)
    out$CI <- ci; out$CI_low <- unname(lim[, 1L]); out$CI_high <- unname(lim[, 2L])
  }
  out$z <- unname(ct[, 3L]); out$df_error <- Inf; out$p <- unname(ct[, 4L]); out$Component <- .iop_component(model)
  structure(out, ci = ci, class = c("parameters_model", "see_parameters_model", "data.frame"))
}
