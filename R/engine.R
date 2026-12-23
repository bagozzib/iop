## ---------------------------------------------------------------------------
## The shared fitting engine behind oprobit(), ologit(), iop(), and iol().
##
## One code path builds the design (outcome stage | inflation stage), chooses
## starting values, maximizes the C++ log-likelihood (iord_nll_cpp /
## iord_grad_cpp, or their random-intercept counterparts iord_re_*) by
## quasi-Newton with the analytic gradient and a Newton polish,
## forms analytic, robust, cluster-robust, or bootstrap covariances, and returns
## one object class ("iord") so every downstream method is written once. The
## four exported estimators are thin wrappers that fix `link`, `inflate`, and
## `correlated`.
##
## Internal (raw) parameter scale: see src/iord_ll.cpp. The natural scale
## reported to users is (beta, beta_np, tau, gamma, rho, sigma_u, sigma_v); the
## cutpoints use increments (tau_j = tau_{j-1} + exp(t_j)) whenever every
## outcome term is parallel, so the cutpoints stay ordered during optimization,
## and are free otherwise (a partial/non-parallel model, where ordering at
## x = 0 would be a substantive restriction). rho is estimated as atanh(rho)
## and the random-intercept SDs as log(sigma). Natural-scale covariances come
## from the delta method.
##
## Split (inflation) equations: `split = "common"` is the single split equation
## of the ZiOP/MiOP/TiOP; `split = "category"` gives every non-inflated
## category its own split equation (and its own rho), the generalised
## GZiOP/GMiOP of Brown, Harris and Spencer (2020). The gamma block is then
## variable-major (term m: split 1..J-1) and rho has J-1 entries.
## ---------------------------------------------------------------------------

## split `y ~ x | z` into the outcome formula (y ~ x) and the inflation RHS (~ z);
## `|` is the lowest-precedence formula operator, so it is the top-level call
## when present (update() may wrap the right-hand side in parentheses).
.split_bar <- function(formula) {
  rhs <- formula[[3L]]
  while (is.call(rhs) && identical(rhs[[1L]], as.name("(")) && length(rhs) == 2L) rhs <- rhs[[2L]]
  if (is.call(rhs) && identical(rhs[[1L]], as.name("|"))) {
    fx <- formula; fx[[3L]] <- rhs[[2L]]
    fz <- stats::as.formula(call("~", rhs[[3L]]), env = environment(formula))
    list(outcome = fx, inflation = fz, has_bar = TRUE)
  } else list(outcome = formula, inflation = NULL, has_bar = FALSE)
}

## levels of the factor and character variables of a model frame, for safe
## prediction on newdata
.iord_xlevels <- function(mf) stats::.getXlevels(attr(mf, "terms"), mf)

## resolve the `inflate` argument to a 0-based category index given the levels
.resolve_inflate <- function(inflate, lev) {
  J <- length(lev)
  if (is.character(inflate) && length(inflate) == 1L && inflate %in% c("bottom", "middle", "top")) {
    if (inflate == "bottom") return(0L)
    if (inflate == "top") return(J - 1L)
    if (J %% 2L == 0L)
      stop("inflate = \"middle\" is only defined for an odd number of categories (J = ", J,
           "); name the inflated category explicitly (one of: ", paste(lev, collapse = ", "), ").")
    return(as.integer((J - 1L) / 2L))
  }
  k <- match(as.character(inflate), lev)
  if (is.na(k))
    stop("'inflate' must be \"bottom\", \"middle\", \"top\", or one of the response categories (",
         paste(lev, collapse = ", "), ").")
  k - 1L
}

## resolve a column-name-or-vector argument (weights / offset / cluster / unit)
## aligned to the model-frame rows
.aligned_vec <- function(x, data, mf, what) {
  if (is.null(x)) return(NULL)
  v <- if (is.character(x) && length(x) == 1L) {
    if (!x %in% names(data)) stop("'", what, "' names a column (", x, ") that is not in 'data'.")
    data[[x]]
  } else x
  if (length(v) != nrow(data)) stop("'", what, "' must be a column name in 'data' or a vector with one entry per row of 'data'.")
  v <- v[match(rownames(mf), rownames(data))]
  if (anyNA(v)) stop("'", what, "' has missing values on the estimation rows.")
  v
}

## Gauss-Hermite nodes/weights (weight function exp(-x^2)) by Golub-Welsch
.gh_nodes <- function(Q) {
  if (Q < 1L) stop("nAGQ must be at least 1.")
  if (Q == 1L) return(list(x = 0, w = sqrt(pi)))
  i <- seq_len(Q - 1L); b <- sqrt(i / 2)
  A <- matrix(0, Q, Q); A[cbind(i, i + 1L)] <- b; A[cbind(i + 1L, i)] <- b
  e <- eigen(A, symmetric = TRUE)
  list(x = e$values, w = sqrt(pi) * e$vectors[1L, ]^2)
}

## natural-scale parameter vector and names from the raw vector
.iord_natural <- function(theta, sp) {
  out <- theta
  if (sp$tau_incr && sp$J > 2L) {
    t <- theta[sp$idx$tau]
    out[sp$idx$tau] <- cumsum(c(t[1L], exp(t[-1L])))
  }
  if (sp$correlated) out[sp$idx$rho] <- tanh(theta[sp$idx$rho])
  if (length(sp$idx$lsig)) out[sp$idx$lsig] <- exp(theta[sp$idx$lsig])
  names(out) <- sp$par_names
  out
}

## Jacobian d(natural)/d(raw) for the delta method
.iord_jacobian <- function(theta, sp) {
  Jm <- diag(length(theta))
  if (sp$tau_incr && sp$J > 2L) {
    t <- theta[sp$idx$tau]; m <- length(t)
    Jt <- matrix(0, m, m)
    for (r in seq_len(m)) { Jt[r, 1L] <- 1; if (r > 1L) for (l in 2:r) Jt[r, l] <- exp(t[l]) }
    Jm[sp$idx$tau, sp$idx$tau] <- Jt
  }
  if (sp$correlated) for (i in sp$idx$rho) Jm[i, i] <- 1 - tanh(theta[i])^2
  for (i in sp$idx$lsig) Jm[i, i] <- exp(theta[i])
  Jm
}

## nll / gradient / scores / probs closures over a fixed design D and spec sp.
## With random intercepts (sp$re) the C++ random-effects routines are used and
## `scores` returns one row per UNIT.
.iord_fns <- function(D, sp) {
  ns <- if (is.null(sp$nsplit)) 1L else as.integer(sp$nsplit)
  if (!isTRUE(sp$re)) {
    a <- list(D$Xp, D$Xnp, D$Z, D$y, D$w, D$offx, D$offz, sp$J, sp$link_code, sp$k, sp$correlated, sp$tau_incr, ns)
    list(
      nll  = function(th) do.call(iord_nll_cpp,  c(list(th), a)),
      grad = function(th) do.call(iord_grad_cpp, c(list(th), a)),
      scores = function(th) do.call(iord_scores_cpp, c(list(th), a)),
      probs = function(th, Xp = D$Xp, Xnp = D$Xnp, Z = D$Z, offx = D$offx, offz = D$offz)
        iord_probs_cpp(th, Xp, Xnp, Z, offx, offz, sp$J, sp$link_code, sp$k, sp$correlated, sp$tau_incr, ns))
  } else {
    a <- list(D$Xp, D$Xnp, D$Z, D$y, D$w, D$offx, D$offz, sp$J, sp$link_code, sp$k, sp$correlated, sp$tau_incr, ns,
              D$unit, D$G, sp$re_infl, D$gh$x, D$gh$w)
    list(
      nll  = function(th) do.call(iord_re_nll_cpp,  c(list(th), a)),
      grad = function(th) do.call(iord_re_grad_cpp, c(list(th), a)),
      scores = function(th) do.call(iord_re_scores_cpp, c(list(th), a))$scores,
      modes  = function(th) do.call(iord_re_scores_cpp, c(list(th), a))$modes,
      probs = function(th, Xp = D$Xp, Xnp = D$Xnp, Z = D$Z, offx = D$offx, offz = D$offz)
        iord_re_probs_cpp(th, Xp, Xnp, Z, offx, offz, sp$J, sp$link_code, sp$k, sp$correlated, sp$tau_incr, ns,
                          sp$re_infl, D$gh$x, D$gh$w))
  }
}

## the design list of a fitted object (for refits and profiles)
.iord_design_of <- function(object) {
  list(Xp = object$Xp, Xnp = object$Xnp, Z = object$Z, y = object$y, w = object$weights,
       offx = object$offset, offz = object$offset_inflation,
       unit = object$unit_index, G = object$n_units, gh = object$gh)
}

## Hessian of the objective as the Jacobian of the ANALYTIC gradient by central
## differences: 2p gradient evaluations (numDeriv's Richardson default needs
## about 8p and was the dominant cost of fits with many unit dummies). The
## analytic gradient is exact, so central differences with a relative step of
## 1e-5 give the Hessian to roughly 1e-8 relative accuracy, which is what the
## Newton polish and the delta-method covariances need.
.hess_fd <- function(grad, th, h = 1e-5) {
  p <- length(th); H <- matrix(0, p, p)
  step <- h * pmax(1, abs(th))
  for (j in seq_len(p)) {
    e <- numeric(p); e[j] <- step[j]
    H[, j] <- (grad(th + e) - grad(th - e)) / (2 * step[j])
  }
  (H + t(H)) / 2
}

## one optimization run from a start: BFGS with the analytic gradient, then a
## Newton polish using a numerical Hessian (central-difference Jacobian of the
## analytic gradient) with step halving, so the optimum is located to machine
## precision even when quasi-Newton progress along a flat ridge has stalled.
## Convergence is declared from the Newton decrement g' H^{-1} g (the scaled
## gradient), with a gradient + positive-semidefiniteness fallback.
.iord_optim <- function(fn, start, maxit, reltol, nd_tol = 1e-6, polish = TRUE, n = NULL) {
  o <- tryCatch(stats::optim(start, fn$nll, fn$grad, method = "BFGS",
                             control = list(maxit = maxit, reltol = reltol)),
                error = function(e) NULL)
  if (is.null(o) || !is.finite(o$value) || o$value >= 1e9) return(NULL)
  th <- o$par; f <- o$value; nd <- NA_real_; H_last <- NULL
  if (!polish) { o$newton_decrement <- NA_real_; o$max_grad <- NA_real_; o$flat <- FALSE; return(o) }
  for (it in seq_len(25L)) {
    g <- fn$grad(th)
    H <- tryCatch(.hess_fd(fn$grad, th), error = function(e) NULL)
    if (is.null(H) || !all(is.finite(H))) break
    H_last <- H
    step <- tryCatch(solve(H, g), error = function(e) NULL)
    if (is.null(step) || !all(is.finite(step))) break
    nd <- sum(g * step)
    if (!is.finite(nd) || nd < 0) { step <- g / max(sqrt(sum(g * g)), 1e-12) * 1e-3; nd <- NA_real_ }
    else if (nd < 1e-9) break
    lam <- 1; ok <- FALSE
    for (h in 1:30) {
      cand <- th - lam * step; fc <- fn$nll(cand)
      if (is.finite(fc) && fc < f - 1e-12 * abs(f)) { th <- cand; f <- fc; ok <- TRUE; break }
      lam <- lam / 2
    }
    if (!ok) break
  }
  g <- fn$grad(th)
  o$par <- th; o$value <- f; o$newton_decrement <- nd; o$max_grad <- max(abs(g)); o$flat <- FALSE
  conv <- if (is.finite(nd) && nd < nd_tol) 0L else if (o$convergence == 0L && is.finite(nd) && nd < 100 * nd_tol) 0L else 1L
  ## The Newton decrement is unavailable when the (numerical) Hessian is singular
  ## or indefinite. A near-flat direction at a genuine optimum -- weak
  ## identification -- makes it singular while the gradient is already zero;
  ## that is convergence, not failure. Fall back to the gradient, scaled by
  ## the number of observations, together with a positive-semidefiniteness check.
  if (!is.null(H_last)) {
    ev <- tryCatch(eigen(H_last, symmetric = TRUE, only.values = TRUE)$values, error = function(e) NULL)
    ## near-flat direction of the final (scaled-design) Hessian: weak identification
    if (!is.null(ev)) o$flat <- (min(ev) / max(abs(ev))) < 1e-10
    if (conv != 0L && !is.null(ev)) {
      gtol <- 1e-6 * max(1, if (is.null(n)) 1 else n)
      ## isTRUE(): the gradient can be undefined when a correlation is at its bound
      if (isTRUE(o$max_grad <= gtol && min(ev) >= -1e-8 * max(abs(ev)))) conv <- 0L
    }
  }
  o$convergence <- conv
  o
}

## column scales for the optimizer: every non-constant design column is divided
## by its (weighted) SD during optimization, which keeps the quasi-Newton
## iterations well conditioned when covariates live on very different scales.
## Intercept-like (constant) columns keep scale 1; coefficients and covariances
## are mapped back afterwards.
.col_scales <- function(M, w) {
  if (!ncol(M)) return(numeric(0))
  s <- apply(M, 2L, function(v) { m <- sum(w * v) / sum(w); sqrt(sum(w * (v - m)^2) / sum(w)) })
  ## a column counts as constant (scale 1) only when its SD is negligible
  ## RELATIVE to its magnitude, so a covariate measured in billionths is
  ## standardized like any other rather than left at scale 1
  mx <- apply(abs(M), 2L, max)
  s[!is.finite(s) | s <= 1e-10 * pmax(mx, .Machine$double.xmin)] <- 1
  s
}

## multiplier that maps a raw parameter vector on the SCALED design to the raw
## vector on the original design (beta_orig = beta_scaled / s; others unchanged)
.scale_mult <- function(sp, sx, sxn, sz) {
  m <- rep(1, length(sp$par_names))
  m[sp$idx$beta] <- 1 / sx
  if (length(sp$idx$beta_np)) m[sp$idx$beta_np] <- rep(1 / sxn, each = sp$J - 1L)
  if (length(sp$idx$gamma)) m[sp$idx$gamma] <- rep(1 / sz, each = if (is.null(sp$nsplit)) 1L else sp$nsplit)
  m
}

## optimize on the scaled design from a list of (original-scale) starts; returns
## the best solution on the ORIGINAL scale, or NULL
.iord_optimize <- function(D, sp, starts, maxit, reltol) {
  sx <- .col_scales(D$Xp, D$w); sxn <- .col_scales(D$Xnp, D$w); sz <- .col_scales(D$Z, D$w)
  Ds <- D
  Ds$Xp  <- sweep(D$Xp,  2L, sx,  "/"); Ds$Xnp <- sweep(D$Xnp, 2L, sxn, "/")
  if (ncol(D$Z)) Ds$Z <- sweep(D$Z, 2L, sz, "/")
  mult <- .scale_mult(sp, sx, sxn, sz)
  fn <- .iord_fns(Ds, sp)
  ## the random-effects gradient treats the adaptive nodes as fixed (standard
  ## practice), so it is consistent with the objective only up to the quadrature
  ## error; the Newton-decrement criterion is relaxed accordingly
  nd_tol <- if (isTRUE(sp$re)) 1e-4 else 1e-6
  ## staged multistart: with several starts, each first gets a short
  ## quasi-Newton run (no Newton polish); the two best are then run to
  ## convergence and polished. One or two starts go straight to the full run.
  best <- NULL; vals <- rep(NA_real_, length(starts)); nobs <- length(D$y)
  if (length(starts) > 2L) {
    stage1 <- lapply(starts, function(st) .iord_optim(fn, st / mult, min(maxit, 80L), reltol, nd_tol, polish = FALSE))
    vals <- vapply(stage1, function(o) if (is.null(o)) NA_real_ else -o$value, numeric(1))
    ord <- order(vals, decreasing = TRUE, na.last = NA)
    finalists <- ord[seq_len(min(2L, length(ord)))]
    for (i in finalists) {
      o <- .iord_optim(fn, stage1[[i]]$par, maxit, reltol, nd_tol = nd_tol, n = nobs)
      if (!is.null(o)) { vals[i] <- -o$value; if (is.null(best) || o$value < best$value) best <- o }
    }
  } else {
    for (i in seq_along(starts)) {
      o <- .iord_optim(fn, starts[[i]] / mult, maxit, reltol, nd_tol = nd_tol, n = nobs)
      vals[i] <- if (is.null(o)) NA_real_ else -o$value
      if (!is.null(o) && (is.null(best) || o$value < best$value)) best <- o
    }
  }
  if (is.null(best)) return(NULL)
  list(theta = best$par * mult, theta_scaled = best$par, value = best$value, convergence = best$convergence,
       counts = best$counts, newton_decrement = best$newton_decrement, max_grad_scaled = best$max_grad,
       flat = isTRUE(best$flat), start_values = vals)
}

## expand a raw parameter vector laid out for a common split (nsplit = 1) to the
## category-specific layout of `sp` (gamma repeated per split, rho repeated)
.expand_split <- function(th, sp, nsplit) {
  if (nsplit == 1L) return(th)
  ## th is in the COMMON layout: beta, beta_np, tau, gamma (pz), rho (1), [sigmas]
  pz <- length(sp$idx$gamma) / nsplit
  nfix_c <- length(sp$idx$beta) + length(sp$idx$beta_np) + length(sp$idx$tau)
  g <- th[nfix_c + seq_len(pz)]
  r <- if (sp$correlated) th[nfix_c + pz + 1L] else NULL
  used <- nfix_c + pz + length(r)
  rest <- if (length(th) > used) th[-seq_len(used)] else NULL
  c(th[seq_len(nfix_c)], rep(g, each = nsplit), if (sp$correlated) rep(r, nsplit), rest)
}

## starting values for a spec without random intercepts:
##   ordered stage: beta = 0, tau from the (weighted) cumulative response shares
##   inflation stage: the likelihood of an inflated mixture can have several
##   modes (a "soft" split with modest inflation coefficients and a "sharp"
##   split with steep ones can both be stationary), so the inflation equation is
##   started from a binary fit of 1{y != k} on Z at several slope scales (x1, x2,
##   x4) and with the opposite sign, from flat high-regime values, and -- when
##   the engine has the ordered baseline -- from that baseline (.iord_fit adds
##   those). Every start is optimized and the best optimum is kept. For a
##   category-specific split every start is expanded to the J-1 equations.
.iord_starts <- function(D, sp) {
  J <- sp$J; p <- ncol(D$Xp); pnp <- ncol(D$Xnp); pz <- ncol(D$Z)
  ns <- if (is.null(sp$nsplit)) 1L else sp$nsplit
  qF <- if (sp$link_code == 0L) stats::qnorm else stats::qlogis
  cum <- cumsum(tapply(D$w, factor(D$y, levels = 0:(J - 1L)), sum, default = 0)) / sum(D$w)
  cum <- pmin(pmax(cum[-J], 1e-3), 1 - 1e-3)
  tau0 <- qF(cum)
  if (any(diff(tau0) <= 0)) tau0 <- qF(seq(0.2, 0.8, length.out = J - 1L))
  t0 <- if (sp$tau_incr) c(tau0[1L], log(pmax(diff(tau0), 1e-3))) else tau0
  base <- c(rep(0, p), rep(0, pnp * (J - 1L)), t0)
  if (sp$k < 0L) return(list(base))
  yk <- as.numeric(D$y != sp$k)
  has_int <- "(Intercept)" %in% colnames(D$Z)
  g0 <- tryCatch({
    v <- suppressWarnings(stats::glm.fit(D$Z, yk, weights = D$w, offset = D$offz,
                                         family = stats::binomial(link = sp$link)))$coefficients
    v[!is.finite(v)] <- 0; v
  }, error = function(e) c(if (has_int) qF(0.8), rep(0, pz - has_int)))
  gflat <- if (has_int) c(qF(0.85), rep(0, pz - 1L)) else rep(0, pz)
  ## slope scalings: the glm of 1{y != k} underestimates the split's steepness
  ## (it mixes the ordered stage's zeros in), so steeper versions are tried too
  scale_g <- function(mult, sign = 1) { g <- g0 * mult * sign; if (has_int) g[1L] <- g0[1L] * mult * sign + (mult - 1) * qF(0.9); g }
  gammas <- list(g0, gflat, scale_g(2), scale_g(4), scale_g(1, -1), scale_g(2, -1))
  rho_starts <- if (sp$correlated) c(0, 0.4, -0.4) else 0
  starts <- list()
  for (r in rho_starts) for (g in gammas)
    starts[[length(starts) + 1L]] <- c(base, rep(g, each = ns), if (sp$correlated) rep(atanh(r), ns))
  starts
}

## a spec with every random-intercept / inflation / correlation piece removed
.sp_strip <- function(sp, re = sp$re, inflated = sp$k >= 0L, correlated = sp$correlated) {
  s <- sp
  s$k <- if (inflated) sp$k else -1L
  s$correlated <- correlated && inflated
  s$re <- re; s$re_infl <- re && isTRUE(sp$re_infl) && inflated
  s$nsplit <- if (inflated) (if (is.null(sp$nsplit)) 1L else sp$nsplit) else 1L
  keep <- c(sp$idx$beta, sp$idx$beta_np, sp$idx$tau, if (inflated) sp$idx$gamma, if (s$correlated) sp$idx$rho,
            if (re) sp$idx$lsig[1L], if (s$re_infl) sp$idx$lsig[2L])
  pos <- match(seq_along(sp$par_names), keep)         # new position of each old parameter
  remap <- function(i) pos[i][!is.na(pos[i])]
  s$idx <- list(beta = remap(sp$idx$beta), beta_np = remap(sp$idx$beta_np), tau = remap(sp$idx$tau),
                gamma = if (inflated) remap(sp$idx$gamma) else integer(0),
                rho = if (s$correlated) remap(sp$idx$rho) else integer(0),
                lsig = c(if (re) remap(sp$idx$lsig[1L]), if (s$re_infl) remap(sp$idx$lsig[2L])))
  s$par_names <- sp$par_names[keep]
  s$keep <- keep
  s
}

## the plain ordered counterpart of a design (same random-intercept structure,
## no inflation): its fixed-effects log-likelihood is concave, so this fit is
## reliable, and it is the boundary limit of the inflated model (inflation
## intercept -> +Inf). It seeds the inflated fit and bounds its log-likelihood.
.iord_baseline <- function(D, sp, maxit, reltol) {
  sp0 <- .sp_strip(sp, inflated = FALSE)
  D0 <- D; D0$Z <- matrix(0, length(D$y), 0L); D0$offz <- rep(0, length(D$y))
  fit <- .iord_fit_spec(D0, sp0, maxit, reltol, starts = NULL)
  list(fit = fit, D = D0, sp = sp0)
}

## fit a (D, sp) pair: without random intercepts from the standard starts (or
## given starts); with random intercepts, from the fixed-effects solution plus
## log sigma = 0 starts. Returns the .iord_optimize() result.
.iord_fit_spec <- function(D, sp, maxit, reltol, starts = NULL) {
  if (!isTRUE(sp$re)) {
    if (is.null(starts)) starts <- .iord_starts(D, sp)
    return(.iord_optimize(D, sp, starts, maxit, reltol))
  }
  if (is.null(starts)) {
    spf <- .sp_strip(sp, re = FALSE)
    f0 <- .iord_optimize(D, spf, .iord_starts(D, spf), maxit, reltol)
    if (is.null(f0)) return(NULL)
    nre <- length(sp$idx$lsig)
    starts <- list(c(f0$theta, rep(log(1), nre)), c(f0$theta, rep(log(0.4), nre)))
  }
  .iord_optimize(D, sp, starts, maxit, reltol)
}

## covariance on the RAW scale: analytic (inverse observed information), robust
## (HC sandwich over observations, or over units for random-intercept fits), or
## cluster-robust; NULL on failure
.iord_vcov_raw <- function(theta, fn, type, cluster = NULL, scale = NULL) {
  ## Everything here is computed in the optimizer's scaled parameterization
  ## (theta_s = theta / scale, every covariate column standardized) and mapped
  ## back at the end: the finite-difference Hessian, its condition number, the
  ## inverse, and the sandwich. In raw units a covariate in cents next to a
  ## dummy has a coefficient of order 1e-7 and the difference step
  ## h * max(1, |theta|) perturbs the latent index by several units -- the
  ## Hessian row is garbage and the variance can come out negative -- while
  ## the raw information matrix also looks near-singular for a perfectly
  ## identified fit. With S = diag(scale): theta = S theta_s,
  ## grad_s = S grad, H_s = S H S, H^{-1} = S H_s^{-1} S, V = S V_s S.
  if (is.null(scale)) scale <- rep(1, length(theta))
  grad_s <- function(ts) scale * fn$grad(ts * scale)
  Hs <- tryCatch(.hess_fd(grad_s, theta / scale), error = function(e) NULL)
  if (is.null(Hs) || !all(is.finite(Hs))) return(NULL)
  rc <- tryCatch(rcond(Hs), error = function(e) NA_real_)
  bread_s <- tryCatch(solve(Hs), error = function(e) NULL)
  used_ginv <- is.null(bread_s)
  if (used_ginv) bread_s <- MASS::ginv(Hs)
  V_s <- if (type == "analytic") bread_s else {
    S <- fn$scores(theta)
    if (anyNA(S)) return(NULL)
    S <- sweep(S, 2L, scale, "*")                       # scores with respect to theta_s
    meat <- if (type == "cluster") {
      if (is.null(cluster)) stop("se = \"cluster\" requires 'cluster'.")
      if (length(cluster) != nrow(S)) stop("cluster length does not match the score rows.")
      crossprod(as.matrix(rowsum(S, group = cluster)))
    } else crossprod(S)
    bread_s %*% meat %*% bread_s
  }
  V <- V_s * tcrossprod(scale)
  ## the reciprocal condition number of the information matrix and whether a
  ## generalized inverse had to be used are diagnostics of identification
  attr(V, "rcond") <- rc; attr(V, "ginv") <- used_ginv
  V
}

## ---------------------------------------------------------------------------
## .iord_fit(): the engine. Arguments are documented on the exported wrappers.
## ---------------------------------------------------------------------------
.iord_fit <- function(formula, data, link = c("probit", "logit"), inflate = NULL, correlated = FALSE,
                      parallel = TRUE, weights = NULL, offset = NULL, offset_inflation = NULL,
                      re = NULL, re_inflation = FALSE, nAGQ = 15L, fe = NULL, fe_inflation = FALSE,
                      fe_correction = c("none", "jackknife"), time = NULL,
                      se = c("analytic", "robust", "cluster", "bootstrap", "none"), cluster = NULL,
                      start = NULL, maxit = 1000, reltol = 1e-10, model_label, call, se_missing = FALSE,
                      split = c("common", "category"), nboot = 200L, cores = 1L) {
  link <- match.arg(link); se <- match.arg(se); fe_correction <- match.arg(fe_correction); split <- match.arg(split)
  ## automatic relaxation of the parallel-regression assumption
  if (identical(parallel, "auto"))
    return(.iord_autofit(alpha = 0.05, se = se, cluster = cluster, se_missing = se_missing,
                         formula = formula, data = data, link = link, inflate = inflate, correlated = correlated,
                         weights = weights, offset = offset, offset_inflation = offset_inflation, re = re,
                         re_inflation = re_inflation, nAGQ = nAGQ, fe = fe, fe_inflation = fe_inflation,
                         fe_correction = fe_correction, time = time, start = start, maxit = maxit, reltol = reltol,
                         model_label = model_label, call = call, split = split, nboot = nboot, cores = cores))
  ## split-panel jackknife: fit the full panel, then the two half-panels, and
  ## bias-correct the common parameters (unit dummies are nuisance parameters)
  if (fe_correction == "jackknife") {
    if (is.null(fe)) stop("fe_correction = \"jackknife\" requires 'fe'.")
    full <- .iord_fit(formula, data, link, inflate, correlated, parallel, weights, offset, offset_inflation,
                      re, re_inflation, nAGQ, fe, fe_inflation, "none", time, se, cluster, start, maxit, reltol,
                      model_label, call, se_missing, split = split, nboot = nboot, cores = cores)
    if (!is.null(time) && !time %in% names(data)) stop("'time' must be a column in 'data'.")
    if (!is.null(time)) full$data[[time]] <- data[[time]][match(rownames(full$data), rownames(data))]
    jk <- .iord_jackknife(full, time = time)
    full$coefficients_uncorrected <- full$coefficients
    full$coefficients <- jk$coefficients
    full$theta <- .iord_raw_from_natural(jk$coefficients, full$theta, full$spec)
    full$fe_correction <- "jackknife"; full$jackknife <- jk
    fn <- .iord_fns(.iord_design_of(full), full$spec)
    pr <- fn$probs(full$theta)
    probs <- pr$prob; colnames(probs) <- full$levels
    full$fitted.values <- probs; full$regime <- .regime_of(pr, full); full$cutpoints <- setNames(pr$tau, full$spec$cutlab)
    full$loglik_corrected_params <- -fn$nll(full$theta)
    if (full$correlated) full$rho[] <- full$coefficients[full$idx$rho]
    if (!is.null(full$vcov_raw)) {                       # delta method at the corrected estimates
      Jm <- .iord_jacobian(full$theta, full$spec)
      full$vcov[] <- Jm %*% full$vcov_raw %*% t(Jm)
    }
    return(full)
  }
  if (!is.null(cluster) && se_missing) se <- "cluster"          # uniform cluster semantics
  if (!is.null(cluster) && !se %in% c("cluster", "bootstrap")) warning("'cluster' is ignored unless se = \"cluster\" (or se = \"bootstrap\", where it defines the resampling blocks).")
  if (!is.data.frame(data)) data <- as.data.frame(data)
  parts <- .split_bar(formula)
  if (parts$has_bar && .split_bar(parts$outcome)$has_bar)
    stop("The formula may contain at most one `|` (outcome covariates | inflation covariates).")
  inflated <- !is.null(inflate)
  if (parts$has_bar && !inflated)
    stop("A `| z` inflation part in the formula is only used by iop() and iol().")
  ## defensive only: iol() exposes no `correlated` argument and iop() fixes the
  ## probit link, so this cannot be reached through the exported estimators; it
  ## guards the internal refit paths (.iord_refit, bootstrap, jackknife)
  if (correlated && link != "probit")
    stop("correlated = TRUE is only available for the probit link (iop()); there is no canonical ",
         "bivariate-logistic counterpart.")
  if (split == "category" && !inflated) stop("'split' applies only to inflated models.")
  has_re <- !is.null(re)
  if (re_inflation && !has_re) stop("'re_inflation' requires 're' (the unit identifier).")
  if (re_inflation && !inflated) stop("'re_inflation' applies only to inflated models.")
  if (split == "category" && has_re)
    stop("split = \"category\" (category-specific split equations) is not available with random intercepts.")
  has_fe <- !is.null(fe)
  if (fe_inflation && !has_fe) stop("'fe_inflation' requires 'fe' (the unit identifier).")
  if (fe_inflation && !inflated) stop("'fe_inflation' applies only to inflated models.")
  if (split == "category" && fe_inflation)
    stop("split = \"category\" is not available together with fe_inflation = TRUE.")
  if (has_fe && has_re && identical(fe, re)) stop("'fe' and 're' cannot name the same unit identifier.")
  if (se == "bootstrap") {
    if (has_fe) stop("se = \"bootstrap\" is not available with unit fixed effects; use cluster-robust standard errors (cluster =).")
    nboot <- as.integer(nboot)
    if (!is.finite(nboot) || nboot < 2L) stop("'nboot' must be at least 2 for se = \"bootstrap\".")
  }
  fx <- parts$outcome
  fz <- if (inflated) { if (parts$has_bar) parts$inflation else stats::update(fx[-2L], ~ .) } else NULL
  for (f in list(fx, fz))
    if (!is.null(f) && !is.null(attr(stats::terms(f, data = data), "offset")))
      stop("offset() in the formula is not supported; use the arguments 'offset' and 'offset_inflation'.")
  if (inflated && !parts$has_bar)
    message("No `| z` part in the formula: the inflation equation uses the outcome covariates. ",
            "Identification then rests on functional form; an exclusion restriction is advisable.")

  ## unit fixed effects: dummies added to the outcome equation (and, with
  ## fe_inflation, to the inflation equation). Units without within-unit
  ## variation that would send a dummy to +-Inf are dropped with a message:
  ## outcome equation -- units whose response is constant at an extreme
  ## category; inflation equation -- units never / always in the inflated category.
  fe_dropped <- 0L; fe_units <- NULL
  if (has_fe) {
    if (!is.character(fe) || length(fe) != 1L || !fe %in% names(data)) stop("'fe' must name a column in 'data'.")
    yname <- all.vars(fx)[1L]
    yv <- data[[yname]]
    ylev <- if (is.factor(yv)) levels(droplevels(yv)) else sort(unique(stats::na.omit(yv)))
    uf <- factor(data[[fe]])
    yi <- match(as.character(yv), as.character(ylev))
    rng <- tapply(yi, uf, function(v) { v <- v[!is.na(v)]; if (!length(v)) c(NA, NA) else range(v) })
    drop_u <- vapply(rng, function(r) !anyNA(r) && r[1L] == r[2L] && (r[1L] == 1L || r[1L] == length(ylev)), logical(1))
    if (fe_inflation) {
      kk <- .resolve_inflate(inflate, as.character(ylev)) + 1L
      ink <- tapply(yi, uf, function(v) { v <- v[!is.na(v)]; if (!length(v)) NA else mean(v == kk) })
      drop_u <- drop_u | vapply(ink, function(m) !is.na(m) && (m == 0 || m == 1), logical(1))
    }
    if (any(drop_u)) {
      keep_rows <- !(as.character(uf) %in% names(drop_u)[drop_u]) | is.na(uf)
      fe_dropped <- sum(drop_u)
      message(fe_dropped, " of ", nlevels(uf), " units have no within-unit variation that identifies their fixed effect",
              " (response constant at an extreme category", if (fe_inflation) ", or never/always in the inflated category" else "",
              "); their ", sum(!keep_rows), " observations are dropped.")
      data <- data[keep_rows, , drop = FALSE]
      if (!is.null(weights) && !is.character(weights)) weights <- weights[keep_rows]
      if (!is.null(offset) && !is.character(offset)) offset <- offset[keep_rows]
      if (!is.null(offset_inflation) && !is.character(offset_inflation)) offset_inflation <- offset_inflation[keep_rows]
      if (!is.null(cluster) && !is.character(cluster)) cluster <- cluster[keep_rows]
    }
    data[[fe]] <- factor(data[[fe]])
    fe_units <- levels(data[[fe]])
    Tbar <- stats::median(table(data[[fe]]))
    if (Tbar < 10)
      warning(sprintf("Unit fixed effects with few observations per unit (median %d): maximum-likelihood dummies carry incidental-parameters bias in nonlinear models (Greene 2004); consider re = \"%s\" or mundlak() with cluster = \"%s\".", as.integer(Tbar), fe, fe))
    fx <- stats::update(fx, stats::as.formula(paste(". ~ . +", fe)))
    if (fe_inflation) fz <- stats::update(fz, stats::as.formula(paste("~ . +", fe)))
  }

  ## estimation rows: complete cases over every TERM of both equations (one
  ## combined model frame), then per-equation model frames on those rows so the
  ## terms objects carry `predvars` (poly(), ns(), scale(), ... predict
  ## correctly on new data) and the response may itself be an expression
  vars <- unique(c(all.vars(fx), if (!is.null(fz)) all.vars(fz)))
  tl_all <- unique(c(attr(stats::terms(fx, data = data), "term.labels"),
                     if (!is.null(fz)) attr(stats::terms(fz, data = data), "term.labels")))
  allf <- stats::as.formula(paste(deparse(fx[[2L]], width.cutoff = 500L), "~",
                                  if (length(tl_all)) paste(tl_all, collapse = " + ") else "1"))
  environment(allf) <- environment(formula)
  mf <- stats::model.frame(allf, data, na.action = stats::na.omit)
  if (nrow(mf) == 0L)
    stop("No complete cases: every row of 'data' has a missing value in at least one model variable (",
         paste(vars, collapse = ", "), ").")
  rows <- match(rownames(mf), rownames(data))
  data_est <- data[rows, , drop = FALSE]
  ## factor levels unused on the estimation rows would create all-zero dummy
  ## columns (not identified); drop them, as predict() then treats them as new levels
  for (nm in intersect(vars, names(data_est)))
    if (is.factor(data_est[[nm]]) && nlevels(data_est[[nm]]) > length(unique(data_est[[nm]])))
      data_est[[nm]] <- droplevels(data_est[[nm]])
  ## the unit levels actually estimated (a unit can disappear through missing
  ## covariates after the within-unit-variation screen above)
  if (has_fe) fe_units <- levels(data_est[[fe]])
  mfx <- stats::model.frame(fx, data_est, na.action = stats::na.pass)
  yraw <- stats::model.response(mfx)
  if (is.character(yraw))
    stop("The response is a character vector; its categories would be ordered alphabetically (",
         paste(sort(unique(yraw)), collapse = " < "), "), which is rarely the intended order. ",
         "Supply a factor whose levels are in the intended order, e.g. factor(y, levels = c(...), ordered = TRUE), ",
         "or integer codes.")
  if (is.logical(yraw)) yraw <- factor(yraw, levels = c(FALSE, TRUE))
  yf <- if (is.factor(yraw)) droplevels(yraw) else factor(yraw, levels = sort(unique(yraw)))
  lev <- levels(yf); J <- length(lev)
  if (J < 3L) stop("The response has ", J, " distinct categor", if (J == 1L) "y" else "ies",
                   "; an ordered model needs at least 3.")
  y <- as.integer(yf) - 1L
  n <- length(y)

  ## outcome design: no intercept (absorbed by the cutpoints); split parallel / non-parallel
  tx <- attr(mfx, "terms")
  if (attr(tx, "intercept") == 0L) {
    ## `0 +` / `- 1` is meaningless here and would give factors a full set of
    ## dummies that sums to the constant the cutpoints absorb
    message("The ordered model has no intercept (the cutpoints absorb it): `0 +` / `- 1` in the outcome ",
            "formula is ignored and factors are coded as with an intercept.")
    attr(tx, "intercept") <- 1L
    attr(mfx, "terms") <- tx
  }
  Xfull <- stats::model.matrix(tx, mfx)
  if (nrow(Xfull) != n) stop("internal: outcome design rows do not match the response.")
  asg <- attr(Xfull, "assign"); tl <- attr(tx, "term.labels")
  ## the contrasts actually used (a factor may carry its own contrasts attribute,
  ## e.g. a non-default base level); captured BEFORE the column subset below,
  ## which strips attributes, so that predict() rebuilds identical columns
  ctr_x <- attr(Xfull, "contrasts")
  keep <- asg != 0L
  Xfull <- Xfull[, keep, drop = FALSE]; asg <- asg[keep]
  const_col <- vapply(seq_len(ncol(Xfull)), function(j) all(Xfull[, j] == Xfull[1L, j]), logical(1))
  if (any(const_col))
    stop("Constant covariate(s) in the outcome equation: ", paste(colnames(Xfull)[const_col], collapse = ", "),
         ". The ordered model has no intercept (the cutpoints absorb it), so a constant term is not identified.")
  ## with unit fixed effects, a covariate that never varies within a unit is an
  ## exact linear combination of the dummies; name it rather than letting the
  ## rank check below blame an arbitrary dummy column
  if (has_fe) {
    fe_cols <- asg == match(fe, tl)
    uf_est <- data_est[[fe]]
    tiv <- vapply(which(!fe_cols), function(j)
      all(tapply(Xfull[, j], uf_est, function(v) max(v) - min(v)) < 1e-12), logical(1))
    if (any(tiv))
      stop("Covariate(s) ", paste(colnames(Xfull)[!fe_cols][tiv], collapse = ", "),
           " do not vary within the units of '", fe, "' on the estimation rows and are collinear with the unit ",
           "fixed effects. Drop them from the outcome equation, or keep them with re = \"", fe,
           "\" or mundlak() instead of fe =.")
  }
  ## rank check WITH a constant column: the cutpoints absorb the intercept, so a
  ## set of columns that sums to a constant (a full set of factor dummies from
  ## `0 + g` or from an interaction without its main effect, poly(x, 2)1 next
  ## to x, ...) is collinear with the thresholds even though X alone has full
  ## column rank; the constant is first, so qr() never pivots it out
  qx <- qr(cbind(1, Xfull))
  if (qx$rank < ncol(Xfull) + 1L) {
    bad <- setdiff(seq_len(ncol(Xfull) + 1L), qx$pivot[seq_len(qx$rank)]) - 1L
    stop("The outcome design matrix is rank deficient: ", paste(colnames(Xfull)[bad[bad > 0L]], collapse = ", "),
         " is a linear combination of the other columns (or of them and the constant the cutpoints absorb); ",
         "drop it, or another member of the dependent set.")
  }
  np_terms <- character(0)
  if (isFALSE(parallel)) np_terms <- tl
  else if (inherits(parallel, "formula")) {
    has_dot <- "." %in% all.vars(parallel)
    ptl <- if (has_dot) attr(stats::terms(stats::update(stats::reformulate(tl), parallel)), "term.labels")
           else attr(stats::terms(parallel), "term.labels")
    bad <- setdiff(ptl, tl)
    if (length(bad)) stop("'parallel' names term(s) not in the outcome equation: ", paste(bad, collapse = ", "))
    np_terms <- setdiff(tl, ptl)
  } else if (!isTRUE(parallel)) stop("'parallel' must be TRUE, FALSE, or a one-sided formula.")
  if (has_fe) np_terms <- setdiff(np_terms, fe)          # unit dummies are always parallel
  np_cols <- asg %in% match(np_terms, tl)
  Xp  <- Xfull[, !np_cols, drop = FALSE]
  Xnp <- Xfull[, np_cols, drop = FALSE]
  ## which columns of Xp (and, below, of Z) are the unit dummies: taken from the
  ## design's term assignment, never from a name-prefix match (a covariate
  ## called `unitprice` next to fe = "unit" is a covariate)
  fe_cols_p <- if (has_fe) (asg == match(fe, tl))[!np_cols] else logical(0)
  fe_cols_z <- logical(0)
  tau_incr <- ncol(Xnp) == 0L

  ## inflation design (with intercept)
  if (inflated) {
    mfz <- stats::model.frame(fz, data_est, na.action = stats::na.pass)
    tz <- attr(mfz, "terms")
    Z <- stats::model.matrix(tz, mfz)
    if (nrow(Z) != n) stop("internal: inflation design rows do not match the response.")
    if (fe_inflation) {
      asgz <- attr(Z, "assign"); tlz <- attr(tz, "term.labels")
      fz_cols <- asgz == 0L | asgz == match(fe, tlz)
      fe_cols_z <- asgz == match(fe, tlz)
      uf_est <- data_est[[fe]]
      tivz <- vapply(which(!fz_cols), function(j)
        all(tapply(Z[, j], uf_est, function(v) max(v) - min(v)) < 1e-12), logical(1))
      if (any(tivz))
        stop("Covariate(s) ", paste(colnames(Z)[!fz_cols][tivz], collapse = ", "),
             " do not vary within the units of '", fe, "' on the estimation rows and are collinear with the ",
             "inflation-equation fixed effects. Drop them from the inflation equation or do not use fe_inflation = TRUE.")
    }
    if (ncol(Z) && qr(Z)$rank < ncol(Z))
      stop("The inflation design matrix is rank deficient (collinear or constant covariates): ",
           paste(colnames(Z)[-qr(Z)$pivot[seq_len(qr(Z)$rank)]], collapse = ", "), ".")
    k <- .resolve_inflate(inflate, lev)
    if (parts$has_bar && length(attr(tz, "term.labels")) &&
        all(attr(tz, "term.labels") %in% attr(tx, "term.labels")))
      message("The inflation equation contains no covariate that is excluded from the outcome equation",
              if (all(attr(tx, "term.labels") %in% attr(tz, "term.labels")))
                "; the split is then identified by functional form alone", ". An exclusion restriction is advisable.")
  } else { mfz <- NULL; tz <- NULL; Z <- matrix(0, n, 0L); k <- -1L }
  nsplit <- if (inflated && split == "category") J - 1L else 1L
  split_levels <- if (inflated) lev[-(k + 1L)] else character(0)   # categories with a split equation (category-specific split)

  w    <- .aligned_vec(weights, data, mf, "weights"); if (is.null(w)) w <- rep(1, n)
  if (any(w < 0)) stop("'weights' must be non-negative.")
  offx <- .aligned_vec(offset, data, mf, "offset");   if (is.null(offx)) offx <- rep(0, n)
  offz <- .aligned_vec(offset_inflation, data, mf, "offset_inflation"); if (is.null(offz)) offz <- rep(0, n)
  if (!inflated && !is.null(offset_inflation)) stop("'offset_inflation' applies only to inflated models.")
  clid <- NULL
  if (se %in% c("cluster", "bootstrap") && !is.null(cluster)) {
    clid <- .aligned_vec(cluster, data, mf, "cluster")
    if (se == "cluster") {
      ng <- length(unique(clid))
      if (ng < 30L) warning(sprintf("only %d clusters; the cluster-robust SE has no small-sample correction and may be unreliable.", ng))
    }
  }
  if (se == "cluster" && is.null(clid)) stop("se = \"cluster\" needs 'cluster' (a column name or vector).")
  ## random-intercept unit structure
  unit_f <- NULL; unit_index <- NULL; G <- NULL; gh <- NULL
  if (has_re) {
    uv <- .aligned_vec(re, data, mf, "re")
    unit_f <- factor(uv); unit_index <- as.integer(unit_f) - 1L; G <- nlevels(unit_f)
    if (G < 2L) stop("'re' needs at least two units.")
    nAGQ <- as.integer(nAGQ); if (nAGQ < 1L || nAGQ > 100L) stop("'nAGQ' must be between 1 and 100.")
    gh <- .gh_nodes(nAGQ)
    if (se == "cluster") {                         # clusters must nest units: cluster of each unit
      cu <- tapply(clid, unit_f, function(v) length(unique(v)))
      if (any(cu > 1L)) stop("with a random intercept, 'cluster' must nest the units (each unit in one cluster).")
    }
  }

  ## parameter bookkeeping
  cutlab <- paste(lev[-J], lev[-1L], sep = "|")
  np_names <- if (ncol(Xnp)) as.vector(t(outer(colnames(Xnp), cutlab, paste, sep = ":"))) else character(0)
  p <- ncol(Xp); pnp <- ncol(Xnp); pz <- ncol(Z)
  g_names <- if (!inflated) character(0)
             else if (nsplit == 1L) paste0("infl_", colnames(Z))
             else as.vector(t(outer(paste0("infl_", colnames(Z)), split_levels, paste, sep = ":")))
  r_names <- if (!correlated) character(0) else if (nsplit == 1L) "rho" else paste0("rho:", split_levels)
  nfix <- p + pnp * (J - 1L) + (J - 1L) + pz * nsplit + as.integer(correlated) * nsplit
  par_names <- c(colnames(Xp), np_names, cutlab, g_names, r_names,
                 if (has_re) "sigma_u", if (re_inflation) "sigma_v")
  idx <- list(beta = seq_len(p), beta_np = p + seq_len(pnp * (J - 1L)),
              tau = p + pnp * (J - 1L) + seq_len(J - 1L),
              gamma = p + pnp * (J - 1L) + (J - 1L) + seq_len(pz * nsplit),
              rho = if (correlated) p + pnp * (J - 1L) + (J - 1L) + pz * nsplit + seq_len(nsplit) else integer(0),
              lsig = if (has_re) nfix + seq_len(1L + as.integer(re_inflation)) else integer(0))
  sp <- list(J = J, link = link, link_code = if (link == "probit") 0L else 1L, k = k,
             correlated = correlated, tau_incr = tau_incr, idx = idx, par_names = par_names,
             np_terms = np_terms, lev = lev, cutlab = cutlab, nsplit = nsplit, split_levels = split_levels,
             re = has_re, re_infl = re_inflation, nAGQ = if (has_re) nAGQ else NULL)
  D <- list(Xp = Xp, Xnp = Xnp, Z = Z, y = y, w = w, offx = offx, offz = offz,
            unit = unit_index, G = G, gh = gh)
  fn <- .iord_fns(D, sp)
  qF <- if (link == "probit") stats::qnorm else stats::qlogis
  if (length(par_names) >= n)
    warning(sprintf("%s: %d parameters for %d observations; the model is not identified and the fit is not meaningful.",
                    model_label, length(par_names), n))

  ## fit. Inflated models first fit the plain ordered baseline (same random-
  ## intercept structure), which seeds an additional start (high regime
  ## probability) and bounds the log-likelihood from below; a correlated fit
  ## starts from its own uncorrelated solution at rho = 0, +-0.5; a
  ## category-specific split starts from its common-split counterpart.
  base <- NULL; uncorr <- NULL; common <- NULL
  if (inflated && nsplit == 1L) {
    base <- .iord_baseline(D, sp, maxit, reltol)
    if (is.null(base$fit)) stop(model_label, ": the ordered baseline fit failed.")
  }
  g_from_base <- function(q0, rho0 = NULL) {              # natural-scale start from the baseline
    bt <- base$fit$theta; sp0 <- base$sp
    c(bt[c(sp0$idx$beta, sp0$idx$beta_np, sp0$idx$tau)], qF(q0), rep(0, pz - 1L),
      if (correlated) (if (is.null(rho0)) 0 else atanh(rho0)), bt[sp0$idx$lsig], if (re_inflation) log(0.5))
  }
  if (!is.null(start)) {
    if (length(start) != length(par_names)) stop("'start' has length ", length(start), "; expected ", length(par_names), ".")
    starts <- list(start)
    best <- .iord_optimize(D, sp, starts, maxit, reltol)
    if (inflated && nsplit > 1L) {
      ## the baseline is still needed for inflation_test(); fit it directly
      base <- .iord_baseline(D, sp, maxit, reltol)
    }
  } else if (inflated && nsplit > 1L) {
    ## category-specific split: the common split is the nested special case
    ## (all J-1 split equations equal); fit it first and expand its solution
    cf <- suppressWarnings(suppressMessages(
      .iord_fit(formula, data, link, inflate, correlated, parallel, weights, offset, offset_inflation,
                re = NULL, re_inflation = FALSE, nAGQ = nAGQ, fe = fe, fe_inflation = FALSE, fe_correction = "none",
                time = NULL, se = "none", cluster = NULL, start = NULL, maxit = maxit, reltol = reltol,
                model_label = model_label, call = call, se_missing = FALSE, split = "common", nboot = 0L)))
    common <- cf
    base <- list(fit = list(theta = cf$theta_uninflated, value = -cf$loglik_uninflated))
    th0 <- .expand_split(cf$theta, sp, nsplit)
    ic <- match("(Intercept)", colnames(Z)); if (is.na(ic)) ic <- 1L
    g_int <- idx$gamma[(ic - 1L) * nsplit + seq_len(nsplit)]
    pert <- function(scale) { th <- th0; th[g_int] <- th[g_int] + scale * seq(-1, 1, length.out = nsplit); th }
    scaled <- { th <- th0; th[idx$gamma] <- th[idx$gamma] * rep(seq(0.6, 1.4, length.out = nsplit), times = pz); th }
    starts <- c(list(th0, pert(0.5), pert(-0.5), scaled), .iord_starts(D, sp))
    best <- .iord_optimize(D, sp, starts, maxit, reltol)
    if (!is.null(best) && best$value > -cf$loglik + 1e-8) {
      more <- .iord_optimize(D, sp, list(th0), maxit * 2L, reltol)
      if (!is.null(more) && more$value < best$value) best <- more
    }
  } else if (correlated) {
    sp0 <- .sp_strip(sp, correlated = FALSE)
    u <- .iord_fit_spec(D, sp0, maxit, reltol, starts = c(if (!has_re) .iord_starts(D, sp0),
                                                           list(g_from_base(0.95)[sp0$keep])))
    if (is.null(u)) stop(model_label, ": the uncorrelated starting fit failed.")
    if (u$value > base$fit$value + 1e-8)
      u <- .iord_optimize(D, sp0, list(g_from_base(0.9)[sp0$keep], g_from_base(0.995)[sp0$keep]), maxit, reltol)
    uncorr <- u
    ins <- function(th, r) { out <- numeric(length(par_names)); out[sp0$keep] <- th; out[idx$rho] <- atanh(r); out }
    best <- .iord_optimize(D, sp, lapply(c(0, 0.5, -0.5), function(r) ins(u$theta, r)), maxit, reltol)
  } else if (inflated) {
    starts <- c(if (!has_re) .iord_starts(D, sp), list(g_from_base(0.95), g_from_base(0.7), g_from_base(0.995)))
    best <- .iord_fit_spec(D, sp, maxit, reltol, starts = starts)
  } else {
    best <- .iord_fit_spec(D, sp, maxit, reltol)
  }
  if (is.null(best)) stop(model_label, ": optimization failed from every starting value.")
  ## an inflated fit can never be worse than its ordered baseline (boundary limit):
  ## if it is, the optimizer stalled at an interior stationary point -- retry from the baseline
  if (inflated && is.null(start) && nsplit == 1L && best$value > base$fit$value + 1e-8) {
    more <- .iord_optimize(D, sp, lapply(c(0.9, 0.995), function(q) g_from_base(q)), maxit, reltol)
    if (!is.null(more) && more$value < best$value) best <- more
    if (best$value > base$fit$value + 1e-6)
      warning(sprintf("%s: the inflated fit (logLik %.3f) is below its plain ordered baseline (logLik %.3f); the optimizer could not climb toward the no-inflation limit. Treat the inflation stage as unidentified in these data.",
                      model_label, -best$value, -base$fit$value))
  }
  if (inflated && nsplit > 1L && !is.null(common) && best$value > -common$loglik + 1e-6)
    warning(sprintf("%s: the category-specific split fit (logLik %.3f) is below its common-split counterpart (logLik %.3f), which it nests; the optimizer stalled. Treat the category-specific split as unidentified in these data.",
                    model_label, -best$value, common$loglik))
  theta <- best$theta
  ## boundary diagnostics. (1) A degenerate split puts every unit's regime
  ## probability at 0 or 1: the fit has collapsed to the plain ordered model
  ## (all at 1) or the split is perfectly separated (some at 0, the rest at 1).
  ## (2) A quasi-separated / step-function split: the standardized split
  ## coefficients are implausibly large (a one-SD move of a covariate shifts the
  ## split index by more than 10, or the intercept exceeds 40 -- legitimately
  ## sharp splits in the package's applications stay below 6 and 21), or the
  ## split's standard errors are degenerate (above 50, or below 1e-6 times the
  ## coefficient); the MLE is then not finite or numerically unbounded. (3) rho
  ## at +-1; (4) a random-intercept SD at zero. The thresholds are fixed by
  ## design and documented in ?iop.
  ## parameter positions of the unit dummies (outcome, then inflation equation)
  fe_pos <- if (has_fe) c(idx$beta[fe_cols_p], if (any(fe_cols_z)) idx$gamma[fe_cols_z]) else integer(0)
  ## column scales of the estimation design, used by every standardized
  ## diagnostic below and by the covariance (computed once)
  sx <- .col_scales(D$Xp, D$w); sxn <- .col_scales(D$Xnp, D$w); sz <- .col_scales(D$Z, D$w)
  boundary <- FALSE; boundary_msg <- character(0)
  if (inflated) {
    G_hat <- matrix(theta[idx$gamma], pz, nsplit, byrow = TRUE)
    a_hat <- matrix(D$offz, n, nsplit) + D$Z %*% G_hat
    q_hat <- if (link == "probit") stats::pnorm(a_hat) else stats::plogis(a_hat)
    degenerate <- apply(q_hat, 2L, function(q) all(q < 1e-6 | q > 1 - 1e-6))
    if (any(degenerate)) {
      boundary <- TRUE
      if (nsplit == 1L) {
        n0 <- sum(q_hat[, 1L] < 1e-6)
        boundary_msg <- c(boundary_msg, if (n0 == 0L)
          "the inflation equation is degenerate (regime probabilities at 1 for every unit): the data show no separate inflation process and the fit collapses toward the plain ordered model"
          else sprintf("the inflation equation separates the sample perfectly (%d unit%s at P(ordered regime) = 0, the rest at 1): the split is quasi-separated and its coefficients are not finite; simplify the inflation equation", n0, if (n0 == 1L) "" else "s"))
      } else {
        boundary_msg <- c(boundary_msg, sprintf("the split equation%s for categor%s %s %s degenerate (split probabilities at 0/1 for every unit); the data do not identify a separate split for %s -- consider split = \"common\"",
                                                if (sum(degenerate) > 1L) "s" else "", if (sum(degenerate) > 1L) "ies" else "y",
                                                paste(split_levels[degenerate], collapse = ", "), if (sum(degenerate) > 1L) "are" else "is",
                                                if (sum(degenerate) > 1L) "those categories" else "that category"))
      }
    }
    ## graded quasi-separation signature on the standardized split coefficients
    is_int <- colnames(D$Z) == "(Intercept)"
    scaled <- abs(G_hat) * ifelse(is_int, 1, sz)               # pz x nsplit
    ## inflation-equation unit dummies are exempt, as on the outcome side: a
    ## unit with few observations can legitimately sit at a large value, and the
    ## incidental-parameters warning and the conditioning flag already speak
    excl_z <- is_int | (if (length(fe_cols_z)) fe_cols_z else FALSE)
    big_slope <- apply(scaled[!excl_z, , drop = FALSE], 2L, function(v) if (length(v)) max(v) else 0) > 10
    big_int <- if (any(is_int)) abs(G_hat[is_int, ]) > 40 else rep(FALSE, nsplit)
    sep_c <- (big_slope | big_int) & !degenerate
    if (any(sep_c)) {
      boundary <- TRUE
      boundary_msg <- c(boundary_msg, if (nsplit == 1L)
        sprintf("the inflation equation is quasi-separated: its standardized coefficients are implausibly large (max slope %.1f, intercept %.1f on the probit/logit index scale), i.e. the split acts as a step function and its maximum-likelihood estimate may not be finite (or is numerically unbounded); the reported split coefficients and their standard errors are not interpretable -- simplify the inflation equation or drop the near-deterministic covariate",
                max(scaled[!excl_z, 1L], 0), abs(G_hat[is_int, 1L]))
        else sprintf("the split equation%s for categor%s %s %s quasi-separated (standardized coefficients implausibly large; the split acts as a step function and its estimate may not be finite) -- consider split = \"common\"",
                     if (sum(sep_c) > 1L) "s" else "", if (sum(sep_c) > 1L) "ies" else "y",
                     paste(split_levels[sep_c], collapse = ", "), if (sum(sep_c) > 1L) "are" else "is"))
    }
  }
  ## the same signature for the outcome equation: a covariate whose
  ## standardized coefficient exceeds 10 on the latent scale classifies an
  ## extreme category almost perfectly (unit dummies are exempt: a unit with
  ## few observations can legitimately carry a large effect)
  {
    out_pos <- c(idx$beta, idx$beta_np)
    std_out <- c(abs(theta[idx$beta]) * sx, if (length(idx$beta_np)) abs(theta[idx$beta_np]) * rep(sxn, each = J - 1L))
    out_names <- par_names[out_pos]
    is_fe_col <- out_pos %in% fe_pos
    big_out <- std_out > 10 & !is_fe_col
    if (any(big_out)) {
      boundary <- TRUE
      boundary_msg <- c(boundary_msg, sprintf("the outcome equation is quasi-separated: %s (standardized coefficient%s %s on the latent scale) classif%s an extreme category almost perfectly; the estimate may not be finite and its standard error is unreliable",
                                              paste(out_names[big_out], collapse = ", "), if (sum(big_out) > 1L) "s" else "",
                                              paste(sprintf("%.1f", std_out[big_out]), collapse = ", "), if (sum(big_out) > 1L) "y" else "ies"))
    }
  }
  if (correlated && any(abs(tanh(theta[idx$rho])) > 0.985)) {
    boundary <- TRUE
    boundary_msg <- c(boundary_msg, "rho is at the boundary (|rho| > 0.985): the error correlation is not identified in these data; report the uncorrelated fit")
  }
  if (has_re && any(theta[idx$lsig] < log(1e-3))) {
    boundary <- TRUE
    boundary_msg <- c(boundary_msg, "a random-intercept standard deviation is at zero: the data show no unit-level heterogeneity in that equation")
  }
  ## fitted probabilities (the hurdle-type boundary check below needs the
  ## ordered-stage share of the inflated category's probability mass)
  pr <- fn$probs(theta)
  ord_share <- NA_real_
  if (inflated) {
    pk_tot <- pr$prob[, k + 1L]; pk_ord <- as.numeric(pr$pk_ord)
    ord_share <- sum(w * pk_ord) / sum(w * pk_tot)
  }
  if (boundary) warning(model_label, ": ", paste(boundary_msg, collapse = "; "), ".")
  ## largest gradient component in the optimizer's standardized parameterization
  ## (the units the convergence decision uses; the raw gradient scales with the covariates)
  gmax <- max(abs(.scale_mult(sp, sx, sxn, sz) * fn$grad(theta)))
  if (best$convergence != 0)
    warning(sprintf("The optimizer did not reach a clean optimum (Newton decrement %.2g, max |gradient| %.2g); inspect the fit and consider simplifying the specification.",
                    best$newton_decrement, gmax))
  if (!tau_incr) {                                       # cutpoint crossing check for non-parallel fits
    pr0 <- fn$probs(theta)
    po <- if (has_re) pr0$cprob_out else pr0$prob_out
    nneg <- sum(po < -1e-12)
    if (nneg) warning(nneg, " cell probabilit", if (nneg == 1L) "y is" else "ies are",
                      " negative at the optimum (non-parallel cutpoints cross); the partial-proportional-odds ",
                      "specification is too flexible for these data. Consider holding more terms parallel.")
  }
  natural <- .iord_natural(theta, sp)

  ## covariances (robust/cluster sandwiches use per-observation scores, or
  ## per-unit scores under random intercepts); the bootstrap is attached below.
  ## Identification diagnostics from the information matrix: its reciprocal
  ## condition number (< 1e-12: near-collinear covariates or a near-flat split
  ## direction), a generalized inverse having been needed, and non-positive
  ## variances (a non-PSD delta-method covariance at a flat optimum), which are
  ## reported as NA standard errors rather than as zeros.
  vr <- NULL; vn <- NULL; h_rcond <- NA_real_; ill_cond <- FALSE; se_na <- character(0)
  if (!se %in% c("none", "bootstrap")) {
    cl_use <- clid
    if (has_re && se == "cluster") cl_use <- as.vector(tapply(clid, unit_f, function(v) v[1L]))
    par_scale <- .scale_mult(sp, sx, sxn, sz)
    vr <- tryCatch(.iord_vcov_raw(theta, fn, se, cl_use, scale = par_scale), error = function(e) NULL)
    if (is.null(vr)) warning("Covariance matrix could not be computed; standard errors are NA.")
    else {
      h_rcond <- attr(vr, "rcond"); ill_cond <- isTRUE(attr(vr, "ginv")) || (is.finite(h_rcond) && h_rcond < 1e-12)
      attr(vr, "rcond") <- NULL; attr(vr, "ginv") <- NULL
      Jm <- .iord_jacobian(theta, sp)
      vn <- Jm %*% vr %*% t(Jm)
      dimnames(vn) <- list(par_names, par_names); dimnames(vr) <- list(par_names, par_names)
      dv <- diag(vn); se_na <- par_names[!is.finite(dv) | dv <= 0]
      if (ill_cond)
        warning(sprintf("%s: the information matrix is nearly singular (reciprocal condition number %.1e%s): some parameters are not separately identified (near-collinear covariates, a near-flat split direction, or a cutpoint at the boundary); their standard errors are unreliable.",
                        model_label, h_rcond, if (isTRUE(attr(vr, "ginv"))) ", generalized inverse used" else ""))
      if (length(se_na))
        warning(sprintf("%s: the covariance matrix is not positive definite at the optimum for %s; those standard errors are reported as NA.", model_label, paste(se_na, collapse = ", ")))
    }
  }
  ## split-equation standard errors that are themselves degenerate are a further
  ## signature of quasi-separation (a fit whose split index is a step function);
  ## the size test is on the standardized scale (SE times the covariate's SD),
  ## so the units of the covariates play no role
  if (inflated && !is.null(vn)) {
    gse <- sqrt(pmax(diag(vn)[idx$gamma], 0)); gco <- abs(theta[idx$gamma])
    gse_std <- gse * rep(ifelse(is_int, 1, sz), each = nsplit)
    keep_g <- !(idx$gamma %in% fe_pos)                          # inflation dummies exempt
    degenerate_se <- any(gse_std[keep_g] > 50) || any(gse[keep_g] > 0 & gse[keep_g] < 1e-6 * pmax(gco[keep_g], 1))
    if (degenerate_se && !boundary) {
      boundary <- TRUE
      boundary_msg <- c(boundary_msg, "the inflation equation's standard errors are degenerate (above 50 on the standardized scale, or vanishing relative to coefficients in the hundreds): the split is quasi-separated and its coefficients are not interpretable -- simplify the inflation equation")
      warning(model_label, ": ", boundary_msg[length(boundary_msg)], ".")
    }
  }
  ## the outcome-equation counterpart of the degenerate-SE signature: a
  ## covariate whose standardized standard error exceeds 50 sits on a flat
  ## direction (separation with a moderate coefficient, e.g. a dummy with no
  ## observations in an extreme category); unit dummies exempt
  if (!is.null(vn)) {
    out_pos <- c(idx$beta, idx$beta_np)
    if (length(out_pos)) {
      ose_std <- sqrt(pmax(diag(vn)[out_pos], 0)) * c(sx, if (length(idx$beta_np)) rep(sxn, each = J - 1L))
      out_names <- par_names[out_pos]
      is_fe_col <- out_pos %in% fe_pos
      big_ose <- is.finite(ose_std) & ose_std > 50 & !is_fe_col
      if (any(big_ose) && !any(grepl("outcome equation is quasi-separated", boundary_msg, fixed = TRUE))) {
        boundary <- TRUE
        boundary_msg <- c(boundary_msg, sprintf("the outcome equation is quasi-separated: the standard error%s of %s %s degenerate (above 50 on the standardized scale) -- the likelihood is flat in that direction and the estimate may not be finite",
                                                if (sum(big_ose) > 1L) "s" else "", paste(out_names[big_ose], collapse = ", "), if (sum(big_ose) > 1L) "are" else "is"))
        warning(model_label, ": ", boundary_msg[length(boundary_msg)], ".")
      }
    }
  }
  ## the ordered stage can empty the inflated category: every y = k is then
  ## attributed to the inflation process (a hurdle-type split), the adjacent
  ## cutpoint runs to -Inf (bottom) / +Inf (top) or the bracketing cutpoints
  ## merge (middle), and that cutpoint carries no information; the finite value
  ## the optimizer stops at is an artifact and its standard error is undefined.
  ## Flagged when the ordered stage supplies less than 1e-6 of the inflated
  ## category's fitted probability mass, or less than 1e-2 of it while the
  ## adjacent cutpoint's standard error already exceeds 50 (the optimizer
  ## stopped on its gradient tolerance before the cutpoint ran further out).
  se_na_cut <- character(0)
  if (inflated && is.finite(ord_share)) {
    cut_pos <- if (k == 0L) idx$tau[1L] else if (k == J - 1L) idx$tau[J - 1L] else NA_integer_
    cut_se <- if (!is.na(cut_pos) && !is.null(vn)) sqrt(max(diag(vn)[cut_pos], 0)) else NA_real_
    hurdle <- ord_share < 1e-6 || (ord_share < 1e-2 && is.finite(cut_se) && cut_se > 50)
    if (hurdle) {
      boundary <- TRUE
      where <- if (k == 0L) { se_na_cut <- cutlab[1L]; sprintf("the first cutpoint %s is not identified (at -Inf) and its standard error is reported as NA", cutlab[1L]) }
               else if (k == J - 1L) { se_na_cut <- cutlab[J - 1L]; sprintf("the last cutpoint %s is not identified (at +Inf) and its standard error is reported as NA", cutlab[J - 1L]) }
               else sprintf("the cutpoints %s and %s coincide (a zero-width ordered-stage category)", cutlab[k], cutlab[k + 1L])
      boundary_msg <- c(boundary_msg, sprintf("the ordered stage assigns essentially no probability to the inflated category '%s' (%.1e of its fitted probability mass%s): every '%s' observation is attributed to the inflation process, the fit is a hurdle-type split, and %s",
                                              lev[k + 1L], ord_share, if (is.finite(cut_se) && cut_se > 50) sprintf(", cutpoint standard error %.0f", cut_se) else "", lev[k + 1L], where))
      warning(model_label, ": ", boundary_msg[length(boundary_msg)], ".")
      se_na <- union(se_na, se_na_cut)
    }
  }
  probs <- pr$prob; colnames(probs) <- lev
  ranef <- NULL
  if (has_re) {
    md <- fn$modes(theta)
    ranef <- data.frame(unit = levels(unit_f), u = md[, 1L], u_sd = md[, 3L], stringsAsFactors = FALSE)
    if (re_inflation) { ranef$v <- md[, 2L]; ranef$v_sd <- md[, 4L] }
  }
  obj <- structure(list(
    coefficients = natural, theta = theta, vcov = vn, vcov_raw = vr,
    model = model_label, link = link, inflated = inflated, inflate = if (inflated) lev[k + 1L] else NULL,
    k = k, correlated = correlated, rho = if (correlated) { r <- unname(natural[idx$rho]); if (nsplit > 1L) setNames(r, split_levels) else r } else NULL,
    split = if (inflated) split else NULL, nsplit = nsplit, split_levels = split_levels,
    re = if (has_re) (if (is.character(re) && length(re) == 1L) re else "unit") else NULL,
    re_inflation = re_inflation, nAGQ = sp$nAGQ,
    fe = if (has_fe) fe else NULL, fe_inflation = fe_inflation, fe_units = fe_units, fe_dropped = fe_dropped,
    fe_index = fe_pos,
    sigma_u = if (has_re) unname(natural[idx$lsig[1L]]) else NULL,
    sigma_v = if (re_inflation) unname(natural[idx$lsig[2L]]) else NULL,
    ranef = ranef, unit_index = unit_index, unit_levels = if (has_re) levels(unit_f) else NULL, n_units = G, gh = gh,
    parallel = if (length(np_terms)) setdiff(tl, np_terms) else TRUE, nonparallel_terms = np_terms,
    tau_incr = tau_incr, spec = sp, idx = idx,
    loglik = -best$value, df = length(theta), n = n, nobs_weighted = sum(w), J = J, levels = lev,
    y = y, yf = yf, fitted.values = probs, regime = NULL, pk_ord = as.numeric(pr$pk_ord),
    fitted_conditional = if (has_re) { cp <- pr$cprob; colnames(cp) <- lev; cp } else NULL,
    linear.predictors = if (has_re) NULL else pr$eta,
    inflation.predictors = if (has_re) NULL else pr$a, cutpoints = setNames(pr$tau, cutlab),
    Xp = Xp, Xnp = Xnp, Z = Z, weights = w, offset = offx, offset_inflation = offz,
    terms_x = tx, terms_z = tz,
    xlevels = { xl <- c(.iord_xlevels(mfx), if (inflated) .iord_xlevels(mfz)); if (length(xl)) xl[!duplicated(names(xl))] else NULL },
    contrasts = ctr_x,
    contrasts_z = if (inflated) attr(Z, "contrasts") else NULL,
    formula = formula,
    data = data[match(rownames(mf), rownames(data)), intersect(unique(c(vars, if (has_re) re, if (has_fe) fe)), names(data)), drop = FALSE],
    parallel_spec = if (inherits(parallel, "formula")) parallel else parallel,
    fe_correction = "none",
    se.type = se, cluster = clid, clustered = !is.null(clid) && se == "cluster",
    n_clusters = if (!is.null(clid)) length(unique(clid)) else NA_integer_,
    converged = best$convergence == 0, iterations = unname(best$counts[1L]), max_grad = gmax,
    newton_decrement = best$newton_decrement, flat_hessian = isTRUE(best$flat), boundary = boundary,
    boundary_messages = boundary_msg, hessian_rcond = h_rcond, ill_conditioned = ill_cond, se_na = se_na,
    start_logliks = best$start_values,
    loglik_uninflated = if (inflated) -base$fit$value else NULL,
    theta_uninflated = if (inflated) base$fit$theta else NULL,
    loglik_uncorrelated = if (correlated && !is.null(uncorr)) -uncorr$value else NULL,
    loglik_common = if (!is.null(common)) common$loglik else NULL,
    theta_common = if (!is.null(common)) common$theta else NULL,
    df_common = if (!is.null(common)) common$df else NULL,
    call = call), class = c(model_label, "iord"))
  obj$regime <- .regime_of(pr, obj)
  if (se == "bootstrap") {
    boot_args <- list(formula = formula, data = data_est, link = link, inflate = inflate, correlated = correlated,
                      parallel = parallel, weights = w, offset = offx, offset_inflation = if (inflated) offz else NULL,
                      re = re, re_inflation = re_inflation, nAGQ = nAGQ, maxit = maxit, reltol = reltol,
                      model_label = model_label, call = call, split = split, blocks = clid)
    obj <- .iord_boot_se(obj, boot_args, nboot = nboot, cores = cores)
  }
  obj
}

## fitted regime probabilities from a probs list: a vector (common split) or an
## n x (J-1) matrix with one column per non-inflated category (category split)
.regime_of <- function(pr, object) {
  if (!object$inflated) return(as.numeric(pr$q))
  if (object$nsplit == 1L) return(as.numeric(pr$q))
  q <- as.matrix(pr$q); colnames(q) <- object$split_levels; q
}
