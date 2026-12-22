## ---------------------------------------------------------------------------
## Extensions built on the shared engine: refitting a stored fit under new
## settings, likelihood-ratio tests of the parallel-regression assumption with
## an automatic relaxation search, average marginal effects, plot methods for
## the effect tables, and the split-panel jackknife for unit fixed effects.
## ---------------------------------------------------------------------------

## refit a stored fit with some settings changed (everything else from the object)
.iord_refit <- function(object, parallel = NULL, se = "none", fe_correction = "none", data = NULL, split = NULL, ...) {
  sub <- if (is.null(data)) seq_len(object$n) else match(rownames(data), rownames(object$data))
  if (anyNA(sub)) stop("internal: refit data rows must be a subset of the fitted rows.")
  .iord_fit(formula = object$formula, data = if (is.null(data)) object$data else data, link = object$link,
            inflate = object$inflate, correlated = object$correlated,
            parallel = if (is.null(parallel)) (if (length(object$nonparallel_terms)) object$parallel_spec else TRUE) else parallel,
            weights = object$weights[sub], offset = object$offset[sub],
            offset_inflation = if (object$inflated) object$offset_inflation[sub] else NULL,
            re = object$re, re_inflation = isTRUE(object$re_inflation), nAGQ = if (is.null(object$nAGQ)) 15L else object$nAGQ,
            fe = object$fe, fe_inflation = isTRUE(object$fe_inflation), fe_correction = fe_correction,
            se = se, cluster = if (se == "cluster") object$cluster[sub] else NULL,
            model_label = object$model, call = object$call, se_missing = FALSE,
            split = if (!is.null(split)) split else if (is.null(object$split)) "common" else object$split, ...)
}

#' Likelihood-ratio tests of the parallel-regression assumption
#'
#' For every outcome-equation term currently held parallel, fits the model
#' with that term's effect made category-specific and reports the
#' likelihood-ratio test of the parallel restriction (the likelihood-based
#' counterpart of the Brant test), together with the omnibus test that relaxes
#' every term at once. Works for all four models; in inflated models the
#' inflation equation is unchanged.
#'
#' @param object An `"iord"` object.
#' @return A data frame of class `"parallel_test"`: one row per term plus an
#'   `all terms` row, with `LR`, `df`, `p.value`, and the log-likelihood of the
#'   relaxed fit.
#' @examples
#' set.seed(1)
#' d <- riop(700, beta = c(0.8, -0.5), tau = c(-0.6, 0.4, 1.3))
#' parallel_test(ologit(y ~ x1 + x2, d))
#' ## automatic relaxation: the steps are stored on the fit
#' m_auto <- ologit(y ~ x1 + x2, d, parallel = "auto")
#' m_auto$autofit$relaxed
#' @seealso [lr_test()], the `parallel` argument of [oprobit()]
#' @family model comparison
#' @export
parallel_test <- function(object) {
  if (!inherits(object, "iord")) stop("'object' must be a fitted iop-package model.")
  tl <- attr(object$terms_x, "term.labels")
  tl <- setdiff(tl, c(object$fe, object$nonparallel_terms))
  if (!length(tl)) stop("No parallel outcome terms left to test.")
  cur_np <- object$nonparallel_terms
  rows <- lapply(tl, function(t) {
    np <- union(cur_np, t)
    f <- suppressWarnings(suppressMessages(.iord_refit(object, parallel = stats::reformulate(setdiff(attr(object$terms_x, "term.labels"), np)))))
    stat <- max(2 * (f$loglik - object$loglik), 0); df <- f$df - object$df
    data.frame(term = t, LR = stat, df = df, p.value = stats::pchisq(stat, df, lower.tail = FALSE), logLik = f$loglik)
  })
  all_np <- union(cur_np, tl)
  keep <- setdiff(attr(object$terms_x, "term.labels"), all_np)
  fa <- suppressWarnings(suppressMessages(.iord_refit(object, parallel = if (length(keep)) stats::reformulate(keep) else FALSE)))
  stat <- max(2 * (fa$loglik - object$loglik), 0); df <- fa$df - object$df
  out <- rbind(do.call(rbind, rows),
               data.frame(term = "all terms", LR = stat, df = df, p.value = stats::pchisq(stat, df, lower.tail = FALSE), logLik = fa$loglik))
  rownames(out) <- NULL
  class(out) <- c("parallel_test", "data.frame")
  out
}

#' @export
print.parallel_test <- function(x, digits = 3, ...) {
  cat("Likelihood-ratio tests of the parallel-regression assumption (relax one term at a time; last row relaxes all)\n")
  y <- as.data.frame(x); y$LR <- round(y$LR, digits); y$logLik <- round(y$logLik, 2); y$p.value <- signif(y$p.value, digits)
  print.data.frame(y, row.names = FALSE)
  invisible(x)
}

## automatic relaxation: start all-parallel, relax the term with the smallest
## p-value while it is below alpha (forward version of gologit2's autofit)
.iord_autofit <- function(alpha = 0.05, se, cluster, se_missing, ...) {
  args <- list(...); args$start <- NULL                      # starts cannot carry across specifications
  the_call <- args$call; args["call"] <- list(NULL)          # a language object must not travel through do.call()
  base <- do.call(.iord_fit, c(args, list(parallel = TRUE, se = "none", cluster = NULL, se_missing = FALSE)))
  tl <- setdiff(attr(base$terms_x, "term.labels"), base$fe)
  relaxed <- character(0); steps <- list(); cur <- base
  repeat {
    cand <- setdiff(tl, relaxed)
    if (!length(cand)) break
    tests <- lapply(cand, function(t) {
      f <- tryCatch(suppressWarnings(suppressMessages(do.call(.iord_fit, c(args, list(parallel = stats::reformulate(setdiff(tl, c(relaxed, t))), se = "none", cluster = NULL, se_missing = FALSE))))),
                    error = function(e) NULL)
      if (is.null(f)) return(data.frame(term = t, LR = NA, df = NA, p.value = NA))
      stat <- max(2 * (f$loglik - cur$loglik), 0); df <- f$df - cur$df
      data.frame(term = t, LR = stat, df = df, p.value = stats::pchisq(stat, df, lower.tail = FALSE))
    })
    tab <- do.call(rbind, tests)
    best <- which.min(tab$p.value)
    steps[[length(steps) + 1L]] <- cbind(step = length(steps) + 1L, tab, relaxed = tab$term == tab$term[best] & tab$p.value[best] < alpha)
    if (!length(best) || is.na(tab$p.value[best]) || tab$p.value[best] >= alpha) break
    relaxed <- c(relaxed, tab$term[best])
    cur <- suppressWarnings(suppressMessages(do.call(.iord_fit, c(args, list(parallel = stats::reformulate(setdiff(tl, relaxed)), se = "none", cluster = NULL, se_missing = FALSE)))))
  }
  final <- do.call(.iord_fit, c(args, list(parallel = if (length(relaxed)) stats::reformulate(setdiff(tl, relaxed)) else TRUE,
                                           se = se, cluster = cluster, se_missing = se_missing)))
  final$call <- the_call
  final$autofit <- list(alpha = alpha, relaxed = relaxed, steps = do.call(rbind, steps))
  final
}

## ---------------------------------------------------------------------------
## average marginal effects
## ---------------------------------------------------------------------------

## average of (P_to - P_from) over the estimation data for a data pair; `stage`
## moves the covariate in the outcome design, the inflation design, or both
.ame_avg <- function(object, theta, d_from, d_to, decompose = FALSE, stage = "both") {
  Df <- .iord_newdesign(object, d_from); Dt <- .iord_newdesign(object, d_to)
  Do <- if (stage == "inflation") Df else Dt         # outcome design at "to"
  Di <- if (stage == "outcome") Df else Dt           # inflation design at "to"
  pf <- .iord_probs_design(object, theta, Df)
  pt <- .iord_probs_design(object, theta, list(Xp = Do$Xp, Xnp = Do$Xnp, Z = Di$Z, offx = Do$offx, offz = Di$offz))
  w <- object$weights                                          # averages over the data honour the fit's weights
  .qoi_vec(object, pt, decompose, w) - .qoi_vec(object, pf, decompose, w)
}

#' Average marginal effects
#'
#' Average (over the estimation data) effect of each covariate on every
#' category probability and, for inflated models, on the probability of the
#' ordered regime (one per split equation under a category-specific split).
#' `ame()` has no profile mode by design -- it always averages over the
#' estimation data (or over `newdata`); for the effect at a covariate profile
#' use [first_difference()] with `newdata =`.
#' Numeric covariates get a derivative (central difference
#' averaged over observations); 0/1 covariates get the discrete change 0 -> 1;
#' factors get each level against the base level. By default a covariate is
#' moved in every equation in which it appears (the total effect); `stage`
#' restricts the move to the outcome or the inflation equation, as in
#' [first_difference()]. Intervals are by the delta method.
#'
#' @param object An `"iord"` object.
#' @param vars Covariates to include (default: all covariates in either
#'   equation, excluding unit identifiers).
#' @param level Confidence level.
#' @param ci `"delta"` (default) or `"none"`.
#' @param eps Relative step for numeric derivatives (times the covariate's
#'   SD).
#' @param decompose For inflated models, also report the effects on the two
#'   components of the inflated-category probability -- through the inflation
#'   process and through the ordered stage (Harris and Zhao 2007; see
#'   `predict(type = "zeros")`).
#' @param stage For inflated models: move each covariate in `"both"`
#'   equations (default, the total effect), in the `"outcome"` equation only,
#'   or in the `"inflation"` equation only. A covariate absent from the
#'   selected equation has a zero effect.
#' @return A data frame of class `c("iop_ame", "data.frame")`: `variable`,
#'   `contrast`, `component`, `estimate`, `lower`, `upper`, `method`.
#' @examples
#' set.seed(2)
#' d <- riop(600, beta = c(0.8, -0.5), tau = c(-0.6, 0.7), gamma = c(0.3, 1), inflate = "bottom")
#' m <- iop(y ~ x1 + x2 | z1, d, inflate = "bottom")
#' ame(m)
#' ame(m, vars = "x1")
#' ame(m, vars = "z1", decompose = TRUE)
#' ame(m, vars = "z1", stage = "inflation")           # through the split equation only
#' @seealso [first_difference()], [plot.iop_fd()], [predict.iord()]
#' @family quantities of interest
#' @export
ame <- function(object, vars = NULL, level = 0.95, ci = c("delta", "none"), eps = 1e-4, decompose = FALSE,
                stage = c("both", "outcome", "inflation")) {
  if (!inherits(object, "iord")) stop("'object' must be a fitted iop-package model.")
  ci <- match.arg(ci); stage <- match.arg(stage)
  if (!object$inflated && isTRUE(decompose)) stop("'decompose' applies only to inflated models.")
  if (!object$inflated && stage != "both") stop("'stage' applies only to inflated models.")
  d <- object$data
  cand <- setdiff(names(d), c(all.vars(object$formula)[1L], object$fe, object$re))
  if (!is.null(vars)) { bad <- setdiff(vars, cand); if (length(bad)) stop("not covariates of the model: ", paste(bad, collapse = ", ")); cand <- vars }
  if (!length(cand)) stop("No covariates to evaluate.")
  comp <- .qoi_components(object, decompose)
  ## build the list of (from, to) data pairs
  pairs <- list()
  for (v in cand) {
    x <- d[[v]]
    if (is.factor(x) || is.character(x) || is.logical(x)) {
      lev <- if (is.factor(x)) levels(x) else sort(unique(as.character(x)))
      for (l in lev[-1L]) pairs[[length(pairs) + 1L]] <- list(var = v, contrast = paste0(lev[1L], " -> ", l),
                                                              from = .set_var(d, v, lev[1L]), to = .set_var(d, v, l), scale = 1)
    } else if (all(x %in% c(0, 1))) {
      pairs[[length(pairs) + 1L]] <- list(var = v, contrast = "0 -> 1", from = .set_var(d, v, 0), to = .set_var(d, v, 1), scale = 1)
    } else {
      h <- eps * max(stats::sd(x), 1e-8)
      dm <- d; dm[[v]] <- x - h; dp <- d; dp[[v]] <- x + h
      pairs[[length(pairs) + 1L]] <- list(var = v, contrast = "dP/dx", from = dm, to = dp, scale = 1 / (2 * h))
    }
  }
  qfun <- function(th) unlist(lapply(pairs, function(p) p$scale * .ame_avg(object, th, p$from, p$to, decompose, stage)))
  est <- qfun(object$theta)
  lower <- upper <- rep(NA_real_, length(est)); method <- "none"
  if (ci == "delta" && !is.null(object$vcov_raw)) {
    G <- .iord_qoi_jacobian(qfun, object)
    se <- sqrt(pmax(rowSums((G %*% object$vcov_raw) * G), 0)); zq <- stats::qnorm(1 - (1 - level) / 2)
    lower <- est - zq * se; upper <- est + zq * se; method <- "delta"
  }
  out <- data.frame(variable = rep(vapply(pairs, `[[`, "", "var"), each = length(comp)),
                    contrast = rep(vapply(pairs, `[[`, "", "contrast"), each = length(comp)),
                    component = rep(comp, length(pairs)), estimate = est, lower = lower, upper = upper,
                    method = method, row.names = NULL, stringsAsFactors = FALSE)
  attr(out, "stage") <- stage
  class(out) <- c("iop_ame", "data.frame")
  out
}

#' @export
print.iop_ame <- function(x, digits = 4, ...) {
  cat("Average marginal effects (delta-method intervals; derivatives for continuous covariates, discrete changes otherwise",
      if (!is.null(attr(x, "stage")) && attr(x, "stage") != "both") paste0("; ", attr(x, "stage"), " equation only") else "", ")\n", sep = "")
  y <- as.data.frame(x); num <- vapply(y, is.numeric, logical(1)); y[num] <- lapply(y[num], round, digits)
  if (all(is.na(y$lower))) y$lower <- y$upper <- NULL
  y$method <- NULL
  print.data.frame(y, row.names = FALSE)
  invisible(x)
}

#' Plot first differences or average marginal effects
#'
#' A dot-and-whisker display of the estimates and their intervals, one point
#' per component (category / regime), grouped by variable for [ame()] tables.
#'
#' @param x An object from [first_difference()] or [ame()].
#' @param ... Passed to [graphics::plot()] (e.g. `main`).
#' @return `x`, invisibly.
#' @examples
#' set.seed(3)
#' d <- riop(500, beta = c(0.8, -0.5), tau = c(-0.6, 0.7), gamma = c(0.3, 1), inflate = "bottom")
#' m <- iop(y ~ x1 + x2 | z1, d, inflate = "bottom")
#' plot(first_difference(m, "x1", -1, 1))
#' plot(ame(m))
#' @seealso [first_difference()], [ame()]
#' @family quantities of interest
#' @rdname plot.iop_fd
#' @export
plot.iop_fd <- function(x, ...) {
  y <- as.data.frame(x); k <- nrow(y)
  rng <- range(c(y$diff, y$lower, y$upper, 0), na.rm = TRUE)
  graphics::plot(y$diff, rev(seq_len(k)), xlim = rng, yaxt = "n", pch = 19, xlab = "first difference", ylab = "", ...)
  graphics::axis(2, at = rev(seq_len(k)), labels = y$component, las = 1, cex.axis = 0.8)
  graphics::abline(v = 0, lty = 3)
  if (!all(is.na(y$lower))) graphics::segments(y$lower, rev(seq_len(k)), y$upper, rev(seq_len(k)))
  invisible(x)
}

#' @rdname plot.iop_fd
#' @export
plot.iop_ame <- function(x, ...) {
  y <- as.data.frame(x); k <- nrow(y)
  lab <- paste0(y$variable, " (", y$contrast, "): ", y$component)
  rng <- range(c(y$estimate, y$lower, y$upper, 0), na.rm = TRUE)
  op <- graphics::par(mar = c(4, max(8, 0.5 * max(nchar(lab))), 2, 1)); on.exit(graphics::par(op))
  graphics::plot(y$estimate, rev(seq_len(k)), xlim = rng, yaxt = "n", pch = 19, xlab = "average marginal effect", ylab = "", ...)
  graphics::axis(2, at = rev(seq_len(k)), labels = lab, las = 1, cex.axis = 0.7)
  graphics::abline(v = 0, lty = 3)
  if (!all(is.na(y$lower))) graphics::segments(y$lower, rev(seq_len(k)), y$upper, rev(seq_len(k)))
  invisible(x)
}

## ---------------------------------------------------------------------------
## split-panel jackknife for unit fixed effects (Dhaene & Jochmans 2015)
## ---------------------------------------------------------------------------

## natural-scale common parameters -> raw theta (inverse of .iord_natural) for
## the non-dummy entries; dummies keep the full-sample raw values
.iord_raw_from_natural <- function(nat, theta_full, sp, rho_max = 0.999) {
  th <- theta_full
  idx <- sp$idx
  th[idx$beta] <- nat[idx$beta]; th[idx$beta_np] <- nat[idx$beta_np]
  if (sp$tau_incr && sp$J > 2L) { tau <- nat[idx$tau]; th[idx$tau] <- c(tau[1L], log(pmax(diff(tau), 1e-8))) } else th[idx$tau] <- nat[idx$tau]
  if (length(idx$gamma)) th[idx$gamma] <- nat[idx$gamma]
  if (length(idx$rho)) th[idx$rho] <- atanh(pmax(pmin(nat[idx$rho], rho_max), -rho_max))
  if (length(idx$lsig)) th[idx$lsig] <- log(pmax(nat[idx$lsig], 1e-8))
  th
}

.iord_jackknife <- function(full, time = NULL) {
  d <- full$data; fe <- full$fe
  u <- d[[fe]]
  ord <- if (!is.null(time)) { if (!time %in% names(d)) stop("'time' must be a column in 'data'."); d[[time]] } else seq_len(nrow(d))
  rk <- stats::ave(ord, u, FUN = function(v) rank(v, ties.method = "first"))
  Tg <- stats::ave(ord, u, FUN = length)
  half1 <- rk <= ceiling(Tg / 2) & Tg >= 2; half2 <- rk > ceiling(Tg / 2)
  f1 <- suppressWarnings(suppressMessages(.iord_refit(full, data = d[half1, , drop = FALSE])))
  f2 <- suppressWarnings(suppressMessages(.iord_refit(full, data = d[half2, , drop = FALSE])))
  common <- setdiff(names(full$coefficients), names(full$coefficients)[full$fe_index])
  common <- intersect(common, intersect(names(f1$coefficients), names(f2$coefficients)))
  nat <- full$coefficients
  nat[common] <- 2 * full$coefficients[common] - (f1$coefficients[common] + f2$coefficients[common]) / 2
  list(coefficients = nat,
       half_coefficients = rbind(half1 = f1$coefficients[common], half2 = f2$coefficients[common]),
       half_logliks = c(f1$loglik, f2$loglik), n_half = c(f1$n, f2$n),
       units_dropped_half = c(f1$fe_dropped, f2$fe_dropped))
}
