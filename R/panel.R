## ---------------------------------------------------------------------------
## Panel tools that compose with every estimator: the Mundlak / correlated-
## random-effects device. Cluster-robust standard errors, unit fixed effects
## (`fe`), and random intercepts (`re`) are built into the estimators.
## ---------------------------------------------------------------------------

#' Mundlak (correlated random effects) device
#'
#' Augments a data frame with the unit-level means of the time-varying numeric
#' covariates in `formula` (both equations of a two-part `y ~ x | z` formula),
#' and returns the augmented formula and data. Fitting any estimator in the
#' package on the result implements the Mundlak / correlated-random-effects
#' specification: the coefficients on the original covariates describe the
#' within-unit effects, while the coefficients on the unit means capture (and
#' test) the correlation between the covariates and the unit effect. For
#' ordered and inflated ordered models this is the recommended panel device:
#' it avoids the incidental-parameters bias of unit dummies in short panels
#' while preserving between-unit variation, and it pairs naturally with
#' cluster-robust standard errors (`cluster = unit`) or a random intercept
#' (`re = unit`). With `re` the coefficients are on the unit-level scale. With
#' `cluster` alone they are on the population-averaged scale, on which every
#' coefficient is smaller when units differ; compare marginal effects rather
#' than coefficients across the two. A covariate that is constant within every
#' unit gets no unit mean.
#'
#' @param formula A model formula, possibly with a `| z` inflation part.
#' @param data A data frame.
#' @param unit Column name identifying the panel unit.
#' @param suffix Suffix for the added unit-mean columns (default `"_mean"`).
#' @return A list with `formula` (the augmented formula, keeping the `|`
#'   structure), `data` (the augmented data frame), and `added` (the names of
#'   the unit-mean columns).
#' @references Mundlak, Y. (1978). On the pooling of time series and cross
#'   section data. \emph{Econometrica}, 46, 69-85. Wooldridge, J.M. (2010).
#'   \emph{Econometric Analysis of Cross Section and Panel Data}, 2nd ed.
#' @examples
#' set.seed(1)
#' d <- riop(600, beta = c(0.8, -0.5), tau = c(-0.5, 0.7), gamma = c(0.4, 1), inflate = "bottom")
#' d$unit <- rep(1:30, each = 20)
#' m <- mundlak(y ~ x1 + x2 | z1, d, unit = "unit")
#' m$formula
#' fit <- iop(m$formula, m$data, inflate = "bottom", cluster = "unit")
#' coef(fit)[m$added]                         # unit-mean coefficients
#' @seealso [iop()], [oprobit()]; the `re`, `fe`, and `cluster` arguments of
#'   the estimators; [ranef()].
#' @family panel tools
#' @export
mundlak <- function(formula, data, unit, suffix = "_mean") {
  if (!unit %in% names(data)) stop("'unit' must be a column in 'data'.")
  uf <- data[[unit]]
  parts <- .split_bar(formula)
  ## the unit-mean columns for a set of variables: returns the augmented data and
  ## the names added (numeric, time-varying covariates other than the unit id)
  constant <- character(0)
  add_means <- function(aug, vars) {
    added <- character(0)
    for (v in intersect(vars, names(data))) {
      if (is.numeric(data[[v]]) && v != unit) {
        varies <- any(tapply(data[[v]], uf, function(z) length(unique(z[!is.na(z)])) > 1L), na.rm = TRUE)
        if (!varies) { constant <<- union(constant, v); next }
        nm <- paste0(v, suffix)
        if (!nm %in% names(aug)) aug[[nm]] <- stats::ave(data[[v]], uf, FUN = function(z) mean(z, na.rm = TRUE))
        added <- c(added, nm)
      }
    }
    list(data = aug, added = added)
  }
  r1 <- add_means(data, all.vars(parts$outcome)[-1L]); aug <- r1$data; a1 <- r1$added
  rhs1 <- c(labels(stats::terms(parts$outcome)), a1)
  f_out <- stats::reformulate(rhs1, response = all.vars(parts$outcome)[1L])
  added <- a1
  if (parts$has_bar) {
    r2 <- add_means(aug, all.vars(parts$inflation)); aug <- r2$data; a2 <- r2$added
    rhs2 <- c(labels(stats::terms(parts$inflation)), a2)
    added <- unique(c(added, a2))
    f <- stats::as.formula(paste(all.vars(parts$outcome)[1L], "~", paste(rhs1, collapse = " + "), "|", paste(rhs2, collapse = " + ")))
  } else f <- f_out
  environment(f) <- environment(formula)
  if (length(constant))
    message("No unit mean is added for ", paste(constant, collapse = ", "), ": constant within every unit.")
  if (!length(added)) warning("No time-varying numeric covariates found to average.")
  list(formula = f, data = aug, added = added)
}
