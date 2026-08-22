## ---------------------------------------------------------------------------
## Nonparametric bootstrap standard errors (se = "bootstrap"): the estimation
## rows -- or the clusters / random-intercept units when those are given -- are
## resampled with replacement, the model is refit from the full-sample estimate
## on every resample, and the covariance of the replicate estimates replaces the
## information-matrix covariance (natural scale and, for the delta-method
## quantities of interest, the internal scale). Dale and Sirchenko (2021) report
## that in small samples the asymptotic standard errors of the error correlation
## in the correlated (endogenous-switching) models undercover while the
## bootstrap ones do not; this is the remedy they recommend.
## ---------------------------------------------------------------------------

## one bootstrap resample of the estimation data: rows, or whole blocks (units /
## clusters) with duplicated blocks relabelled so each copy is its own unit
.iord_boot_resample <- function(args, obj) {
  d <- args$data; n <- nrow(d)
  blocks <- args$blocks
  if (is.null(blocks) && !is.null(args$re)) blocks <- d[[args$re]]
  if (is.null(blocks)) {
    idx <- sample.int(n, n, replace = TRUE)
    d_b <- d[idx, , drop = FALSE]
    return(list(data = d_b, idx = idx, re = args$re))
  }
  bl <- as.character(blocks); ub <- unique(bl)
  draw <- sample(ub, length(ub), replace = TRUE)
  rows_of <- split(seq_len(n), bl)
  idx <- integer(0); copy_no <- integer(0)
  seen <- integer(0); names(seen) <- character(0)
  for (b in draw) {
    cnt <- if (b %in% names(seen)) seen[[b]] + 1L else 1L
    seen[b] <- cnt
    r <- rows_of[[b]]
    idx <- c(idx, r)
    copy_no <- c(copy_no, rep(cnt, length(r)))
  }
  d_b <- d[idx, , drop = FALSE]
  ## relabel the random-intercept units so duplicated blocks are distinct units,
  ## with a suffix chosen to be absent from the original unit labels
  if (!is.null(args$re)) {
    ru <- as.character(d[[args$re]])[idx]
    sep <- "#copy"; while (any(grepl(sep, unique(ru), fixed = TRUE))) sep <- paste0(sep, "_")
    d_b[[args$re]] <- ifelse(copy_no > 1L, paste0(ru, sep, copy_no), ru)
  }
  list(data = d_b, idx = idx, re = args$re)
}

## one bootstrap refit; returns list(coef, theta) or NULL on failure
.iord_boot_one <- function(args, obj) {
  rs <- .iord_boot_resample(args, obj)
  d_b <- rs$data; idx <- rs$idx
  rownames(d_b) <- NULL
  fit <- tryCatch(suppressWarnings(suppressMessages(
    .iord_fit(args$formula, d_b, link = args$link, inflate = args$inflate, correlated = args$correlated,
              parallel = args$parallel, weights = args$weights[idx], offset = args$offset[idx],
              offset_inflation = if (is.null(args$offset_inflation)) NULL else args$offset_inflation[idx],
              re = args$re, re_inflation = args$re_inflation, nAGQ = args$nAGQ, fe = NULL, fe_inflation = FALSE,
              fe_correction = "none", time = NULL, se = "none", cluster = NULL,
              start = if (is.null(args$re)) obj$theta else NULL, maxit = args$maxit, reltol = args$reltol,
              model_label = args$model_label, call = args$call, se_missing = FALSE, split = args$split, nboot = 0L))),
    error = function(e) NULL)
  if (is.null(fit) || !identical(names(fit$coefficients), names(obj$coefficients))) return(NULL)
  list(coef = fit$coefficients, theta = fit$theta, boundary = isTRUE(fit$boundary), converged = isTRUE(fit$converged))
}

## attach bootstrap covariances (and the replicate draws) to a fitted object
.iord_boot_se <- function(obj, args, nboot, cores = 1L) {
  cores <- max(1L, as.integer(cores))
  reps <- if (cores > 1L && requireNamespace("parallel", quietly = TRUE)) {
    cl <- parallel::makeCluster(min(cores, nboot))
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterSetRNGStream(cl, iseed = sample.int(.Machine$integer.max, 1L))
    parallel::clusterEvalQ(cl, library(iop))
    parallel::clusterExport(cl, c("args", "obj"), envir = environment())
    parallel::parLapply(cl, seq_len(nboot), function(b) .iord_boot_one(args, obj))
  } else lapply(seq_len(nboot), function(b) .iord_boot_one(args, obj))
  ok <- !vapply(reps, is.null, logical(1))
  if (sum(ok) < 2L) stop("se = \"bootstrap\": fewer than two bootstrap refits succeeded.")
  if (any(!ok)) warning(sprintf("se = \"bootstrap\": %d of %d bootstrap refits failed and were dropped.", sum(!ok), nboot))
  B <- do.call(rbind, lapply(reps[ok], `[[`, "coef"))
  Th <- do.call(rbind, lapply(reps[ok], `[[`, "theta"))
  colnames(B) <- names(obj$coefficients); colnames(Th) <- names(obj$coefficients)
  n_boundary <- sum(vapply(reps[ok], `[[`, logical(1), "boundary"))
  n_nonconv  <- sum(!vapply(reps[ok], `[[`, logical(1), "converged"))
  vn <- stats::cov(B); vr <- stats::cov(Th)
  dimnames(vn) <- dimnames(vr) <- list(names(obj$coefficients), names(obj$coefficients))
  obj$vcov <- vn; obj$vcov_raw <- vr
  obj$se.type <- "bootstrap"
  obj$boot <- list(R = nboot, n_ok = sum(ok), n_boundary = n_boundary, n_nonconverged = n_nonconv,
                   resample = if (!is.null(args$blocks)) "clusters" else if (!is.null(args$re)) "units" else "rows",
                   coefficients = B, theta = Th)
  ## replicates whose split (or rho) ran to a boundary have coefficients that are
  ## not finite in the limit; they dominate the covariance of the affected block
  if (n_boundary > 0L)
    warning(sprintf("se = \"bootstrap\": %d of %d bootstrap refits reached a boundary (degenerate or quasi-separated split, or rho at +-1); their replicate estimates inflate the bootstrap standard errors of the affected parameters. Prefer confint(type = \"percentile\") for those parameters, or simplify the split equation.",
                    n_boundary, sum(ok)))
  obj
}
