## ---------------------------------------------------------------------------
## The shared fitting engine behind oprobit(), ologit(), iop(), and iol().
##
## One code path builds the design (outcome stage | inflation stage), chooses
## starting values, maximizes the C++ log-likelihood (iord_nll_cpp /
## iord_grad_cpp) by quasi-Newton with the analytic gradient, forms analytic,
## robust, or cluster-robust covariances from the C++ per-observation scores,
## and returns one object class ("iord") so every downstream method is written
## once. The four exported estimators are thin wrappers that fix `link`,
## `inflate`, and `correlated`.
##
## Internal (raw) parameter scale: see src/iord_ll.cpp. The natural scale
## reported to users is (beta, beta_np, tau, gamma, rho); the cutpoints use
## increments (tau_j = tau_{j-1} + exp(t_j)) whenever every outcome term is
## parallel, so the cutpoints stay ordered during optimization, and are free
## otherwise (a partial/non-parallel model, where ordering at x = 0 would be a
## substantive restriction). Natural-scale covariances come from the delta method.
## ---------------------------------------------------------------------------

## split `y ~ x | z` into the outcome formula (y ~ x) and the inflation RHS (~ z);
## `|` is the lowest-precedence formula operator, so it is the top-level call
## when present.
.split_bar <- function(formula) {
  rhs <- formula[[3L]]
  while (is.call(rhs) && identical(rhs[[1L]], as.name("(")) && length(rhs) == 2L) rhs <- rhs[[2L]]  # update() wraps the RHS
  if (is.call(rhs) && identical(rhs[[1L]], as.name("|"))) {
    fx <- formula; fx[[3L]] <- rhs[[2L]]
    fz <- stats::as.formula(call("~", rhs[[3L]]), env = environment(formula))
    list(outcome = fx, inflation = fz, has_bar = TRUE)
  } else list(outcome = formula, inflation = NULL, has_bar = FALSE)
}

## factor levels of a model frame for safe prediction on newdata
.iord_xlevels <- function(mf) {
  fac <- vapply(mf, is.factor, logical(1))
  if (!any(fac)) return(NULL)
  lapply(mf[fac], levels)
}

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

## resolve a column-name-or-vector argument (weights / offset / cluster) aligned
## to the model-frame rows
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

## natural-scale parameter vector and names from the raw vector
.iord_natural <- function(theta, sp) {
  out <- theta
  if (sp$tau_incr && sp$J > 2L) {
    t <- theta[sp$idx$tau]
    out[sp$idx$tau] <- cumsum(c(t[1L], exp(t[-1L])))
  }
  if (sp$correlated) out[sp$idx$rho] <- tanh(theta[sp$idx$rho])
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
  if (sp$correlated) Jm[sp$idx$rho, sp$idx$rho] <- 1 - tanh(theta[sp$idx$rho])^2
  Jm
}

## nll / gradient / scores / probs closures over a fixed design
.iord_fns <- function(D, sp) {
  a <- list(D$Xp, D$Xnp, D$Z, D$y, D$w, D$offx, D$offz, sp$J, sp$link_code, sp$k, sp$correlated, sp$tau_incr)
  list(
    nll  = function(th) do.call(iord_nll_cpp,  c(list(th), a)),
    grad = function(th) do.call(iord_grad_cpp, c(list(th), a)),
    scores = function(th) do.call(iord_scores_cpp, c(list(th), a)),
    probs = function(th, Xp = D$Xp, Xnp = D$Xnp, Z = D$Z, offx = D$offx, offz = D$offz)
      iord_probs_cpp(th, Xp, Xnp, Z, offx, offz, sp$J, sp$link_code, sp$k, sp$correlated, sp$tau_incr))
}

## column scales for the optimizer: every non-constant design column is divided
## by its (weighted) SD during optimization, which keeps the quasi-Newton
## iterations well conditioned when covariates live on very different scales
## (years of age next to 0/1 dummies). Intercept-like (constant) columns keep
## scale 1. Coefficients and covariances are mapped back afterwards.
.col_scales <- function(M, w) {
  if (!ncol(M)) return(numeric(0))
  s <- apply(M, 2L, function(v) { m <- sum(w * v) / sum(w); sqrt(sum(w * (v - m)^2) / sum(w)) })
  s[!is.finite(s) | s < 1e-8] <- 1
  s
}

## multiplier that maps a raw parameter vector on the SCALED design to the raw
## vector on the original design (beta_orig = beta_scaled / s; tau, rho unchanged)
.scale_mult <- function(sp, sx, sxn, sz) {
  m <- rep(1, length(sp$par_names))
  m[sp$idx$beta] <- 1 / sx
  if (length(sp$idx$beta_np)) m[sp$idx$beta_np] <- rep(1 / sxn, each = sp$J - 1L)
  if (length(sp$idx$gamma)) m[sp$idx$gamma] <- 1 / sz
  m
}

## optimize on the scaled design from a list of (original-scale) starts; returns
## list(theta, value, convergence, counts) on the ORIGINAL scale, or NULL
.iord_optimize <- function(D, sp, starts, maxit, reltol) {
  sx <- .col_scales(D$Xp, D$w); sxn <- .col_scales(D$Xnp, D$w); sz <- .col_scales(D$Z, D$w)
  Ds <- D
  Ds$Xp  <- sweep(D$Xp,  2L, sx,  "/"); Ds$Xnp <- sweep(D$Xnp, 2L, sxn, "/")
  if (ncol(D$Z)) Ds$Z <- sweep(D$Z, 2L, sz, "/")
  mult <- .scale_mult(sp, sx, sxn, sz)
  fn <- .iord_fns(Ds, sp)
  best <- NULL
  for (st in starts) {
    o <- .iord_optim(fn, st / mult, maxit, reltol)      # start on the scaled parameterization
    if (!is.null(o) && (is.null(best) || o$value < best$value)) best <- o
  }
  if (is.null(best)) return(NULL)
  list(theta = best$par * mult, theta_scaled = best$par, value = best$value, convergence = best$convergence,
       counts = best$counts, newton_decrement = best$newton_decrement, max_grad_scaled = best$max_grad)
}

## the uninflated (plain ordered) counterpart of a design: its log-likelihood is
## concave in (beta, tau), so this fit is reliable and is the boundary limit of
## the inflated model (inflation intercept -> +Inf). It seeds the inflated fit
## and bounds its log-likelihood from below.
.iord_baseline <- function(D, sp, maxit, reltol) {
  sp0 <- sp; sp0$k <- -1L; sp0$correlated <- FALSE
  sp0$idx <- list(beta = sp$idx$beta, beta_np = sp$idx$beta_np, tau = sp$idx$tau, gamma = integer(0), rho = integer(0))
  sp0$par_names <- sp$par_names[c(sp$idx$beta, sp$idx$beta_np, sp$idx$tau)]
  D0 <- D; D0$Z <- matrix(0, length(D$y), 0L); D0$offz <- rep(0, length(D$y))
  list(fit = .iord_optimize(D0, sp0, .iord_starts(D0, sp0), maxit, reltol), D = D0, sp = sp0)
}

## one optimization run from a start: BFGS with the analytic gradient, then a
## Newton polish using the exact Hessian (numerical Jacobian of the analytic
## gradient) with step halving, so the optimum is located to machine precision
## even when quasi-Newton progress along a flat ridge has stalled. Convergence
## is declared from the Newton decrement g' H^{-1} g (the scaled gradient), not
## from the quasi-Newton step count. Returns optim-like list or NULL.
.iord_optim <- function(fn, start, maxit, reltol) {
  o <- tryCatch(stats::optim(start, fn$nll, fn$grad, method = "BFGS",
                             control = list(maxit = maxit, reltol = reltol)),
                error = function(e) NULL)
  if (is.null(o) || !is.finite(o$value) || o$value >= 1e9) return(NULL)
  th <- o$par; f <- o$value; nd <- NA_real_
  for (it in seq_len(25L)) {
    g <- fn$grad(th)
    H <- tryCatch(numDeriv::jacobian(fn$grad, th), error = function(e) NULL)
    if (is.null(H)) break
    H <- (H + t(H)) / 2
    step <- tryCatch(solve(H, g), error = function(e) NULL)
    if (is.null(step) || !all(is.finite(step))) break
    nd <- sum(g * step)                                    # Newton decrement (>= 0 at a positive-definite H)
    if (!is.finite(nd) || nd < 0) { step <- g / max(sqrt(sum(g * g)), 1e-12) * 1e-3; nd <- NA_real_ }  # indefinite H: tiny gradient step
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
  o$par <- th; o$value <- f; o$newton_decrement <- nd; o$max_grad <- max(abs(g))
  o$convergence <- if (is.finite(nd) && nd < 1e-6) 0L else if (o$convergence == 0L && is.finite(nd) && nd < 1e-4) 0L else 1L
  o
}

## starting values
##   ordered stage: beta = 0, tau from the (weighted) cumulative response shares
##   inflation stage: binary fit of 1{y != k} on Z, with the intercept lifted so
##   the implied regime probability covers the observed non-inflated share
.iord_starts <- function(D, sp) {
  J <- sp$J; p <- ncol(D$Xp); pnp <- ncol(D$Xnp); pz <- ncol(D$Z)
  qF <- if (sp$link_code == 0L) stats::qnorm else stats::qlogis
  cum <- cumsum(tapply(D$w, factor(D$y, levels = 0:(J - 1L)), sum, default = 0)) / sum(D$w)
  cum <- pmin(pmax(cum[-J], 1e-3), 1 - 1e-3)
  tau0 <- qF(cum)
  if (any(diff(tau0) <= 0)) tau0 <- qF(seq(0.2, 0.8, length.out = J - 1L))
  t0 <- if (sp$tau_incr) c(tau0[1L], log(pmax(diff(tau0), 1e-3))) else tau0
  base <- c(rep(0, p), rep(0, pnp * (J - 1L)), t0)
  if (sp$k < 0L) return(list(base))
  yk <- as.numeric(D$y != sp$k)
  g0 <- tryCatch({
    v <- suppressWarnings(stats::glm.fit(D$Z, yk, weights = D$w, offset = D$offz,
                                         family = stats::binomial(link = sp$link)))$coefficients
    v[!is.finite(v)] <- 0; v
  }, error = function(e) c(qF(0.8), rep(0, pz - 1L)))
  ## flat alternative: a high non-inflated share, no covariate effects
  gflat <- c(qF(0.85), rep(0, pz - 1L))
  if (!("(Intercept)" %in% colnames(D$Z))) gflat <- rep(0, pz)
  rho_starts <- if (sp$correlated) c(0, 0.4, -0.4) else 0
  starts <- list()
  for (r in rho_starts) {
    starts[[length(starts) + 1L]] <- c(base, g0, if (sp$correlated) atanh(r))
    if (r == 0) starts[[length(starts) + 1L]] <- c(base, gflat, if (sp$correlated) 0)
  }
  starts
}

## covariance on the RAW scale: analytic (inverse observed information), robust
## (HC sandwich), or cluster-robust; NULL on failure
.iord_vcov_raw <- function(theta, fn, type, cluster = NULL) {
  H <- tryCatch(numDeriv::jacobian(fn$grad, theta), error = function(e) NULL)
  if (is.null(H)) return(NULL)
  H <- (H + t(H)) / 2
  bread <- tryCatch(solve(H), error = function(e) MASS::ginv(H))
  if (type == "analytic") return(bread)
  S <- fn$scores(theta)                                   # n x npar weighted score rows
  if (anyNA(S)) return(NULL)
  meat <- if (type == "cluster") {
    if (is.null(cluster)) stop("se = \"cluster\" requires 'cluster'.")
    crossprod(as.matrix(rowsum(S, group = cluster)))      # sum scores within cluster
  } else crossprod(S)
  bread %*% meat %*% bread
}

## ---------------------------------------------------------------------------
## .iord_fit(): the engine. Arguments are documented on the exported wrappers.
## ---------------------------------------------------------------------------
.iord_fit <- function(formula, data, link = c("probit", "logit"), inflate = NULL, correlated = FALSE,
                      parallel = TRUE, weights = NULL, offset = NULL, offset_inflation = NULL,
                      se = c("analytic", "robust", "cluster", "none"), cluster = NULL,
                      start = NULL, maxit = 1000, reltol = 1e-10, model_label, call, se_missing = FALSE) {
  link <- match.arg(link); se <- match.arg(se)
  if (!is.null(cluster) && se_missing) se <- "cluster"          # uniform cluster semantics
  if (!is.null(cluster) && se != "cluster") warning("'cluster' is ignored unless se = \"cluster\".")
  if (!is.data.frame(data)) data <- as.data.frame(data)
  parts <- .split_bar(formula)
  inflated <- !is.null(inflate)
  if (parts$has_bar && !inflated)
    stop("A `| z` inflation part in the formula is only used by iop() and iol().")
  if (correlated && link != "probit")
    stop("correlated = TRUE is only available for the probit link (iop()); there is no canonical ",
         "bivariate-logistic counterpart.")
  fx <- parts$outcome
  fz <- if (inflated) { if (parts$has_bar) parts$inflation else stats::update(fx[-2L], ~ .) } else NULL
  if (inflated && !parts$has_bar)
    message("No `| z` part in the formula: the inflation equation uses the outcome covariates. ",
            "Identification then rests on functional form; an exclusion restriction is advisable.")

  ## one model frame over every variable used
  vars <- unique(c(all.vars(fx), if (!is.null(fz)) all.vars(fz)))
  allf <- stats::reformulate(if (length(vars) > 1L) vars[-1L] else "1", response = vars[1L])
  environment(allf) <- environment(formula)
  mf <- stats::model.frame(allf, data, na.action = stats::na.omit)
  yraw <- stats::model.response(mf)
  if (is.character(yraw)) yraw <- factor(yraw)
  if (is.logical(yraw)) yraw <- factor(yraw, levels = c(FALSE, TRUE))
  yf <- if (is.factor(yraw)) droplevels(yraw) else factor(yraw, levels = sort(unique(yraw)))
  if (is.factor(yraw) && !is.ordered(yraw) && nlevels(yf) > 2L && !is.numeric(yraw))
    NULL   # plain factor: level order is taken as the ordinal order (documented)
  lev <- levels(yf); J <- length(lev)
  if (J < 3L) stop("The response has ", J, " distinct categor", if (J == 1L) "y" else "ies",
                   "; an ordered model needs at least 3.")
  y <- as.integer(yf) - 1L
  n <- length(y)

  ## outcome design: no intercept (absorbed by the cutpoints); split parallel / non-parallel
  tx <- stats::terms(fx, data = data)
  Xfull <- stats::model.matrix(tx, mf)
  asg <- attr(Xfull, "assign"); tl <- attr(tx, "term.labels")
  keep <- asg != 0L
  Xfull <- Xfull[, keep, drop = FALSE]; asg <- asg[keep]
  np_terms <- character(0)
  if (isFALSE(parallel)) np_terms <- tl
  else if (inherits(parallel, "formula")) {
    ptl <- attr(stats::terms(parallel, data = data), "term.labels")
    has_dot <- any(grepl("^\\.$", all.vars(parallel))) ||
      any(vapply(as.list(attr(stats::terms(parallel, data = data[0, , drop = FALSE]), "variables"))[-1L],
                 function(v) identical(v, as.name(".")), logical(1)))
    if (has_dot) {                                     # "~ . - x2": all terms except the removed ones
      pf <- stats::update(stats::reformulate(tl), parallel)
      ptl <- attr(stats::terms(pf), "term.labels")
    }
    bad <- setdiff(ptl, tl)
    if (length(bad)) stop("'parallel' names term(s) not in the outcome equation: ", paste(bad, collapse = ", "))
    np_terms <- setdiff(tl, ptl)
  } else if (!isTRUE(parallel)) stop("'parallel' must be TRUE, FALSE, or a one-sided formula.")
  np_cols <- asg %in% match(np_terms, tl)
  Xp  <- Xfull[, !np_cols, drop = FALSE]
  Xnp <- Xfull[, np_cols, drop = FALSE]
  tau_incr <- ncol(Xnp) == 0L

  ## inflation design (with intercept)
  if (inflated) {
    tz <- stats::terms(fz, data = data)
    Z <- stats::model.matrix(tz, mf)
    k <- .resolve_inflate(inflate, lev)
  } else { tz <- NULL; Z <- matrix(0, n, 0L); k <- -1L }

  w    <- .aligned_vec(weights, data, mf, "weights"); if (is.null(w)) w <- rep(1, n)
  if (any(w < 0)) stop("'weights' must be non-negative.")
  offx <- .aligned_vec(offset, data, mf, "offset");   if (is.null(offx)) offx <- rep(0, n)
  offz <- .aligned_vec(offset_inflation, data, mf, "offset_inflation"); if (is.null(offz)) offz <- rep(0, n)
  if (!inflated && !is.null(offset_inflation)) stop("'offset_inflation' applies only to inflated models.")
  clid <- NULL
  if (se == "cluster") {
    clid <- .aligned_vec(cluster, data, mf, "cluster")
    if (is.null(clid)) stop("se = \"cluster\" needs 'cluster' (a column name or vector).")
    ng <- length(unique(clid))
    if (ng < 30L) warning(sprintf("only %d clusters; the cluster-robust SE has no small-sample correction and may be unreliable.", ng))
  }

  ## parameter bookkeeping
  cutlab <- paste(lev[-J], lev[-1L], sep = "|")
  np_names <- if (ncol(Xnp)) as.vector(t(outer(colnames(Xnp), cutlab, paste, sep = ":"))) else character(0)
  par_names <- c(colnames(Xp), np_names, cutlab,
                 if (inflated) paste0("infl_", colnames(Z)), if (correlated) "rho")
  p <- ncol(Xp); pnp <- ncol(Xnp); pz <- ncol(Z)
  idx <- list(beta = seq_len(p), beta_np = p + seq_len(pnp * (J - 1L)),
              tau = p + pnp * (J - 1L) + seq_len(J - 1L),
              gamma = p + pnp * (J - 1L) + (J - 1L) + seq_len(pz),
              rho = if (correlated) p + pnp * (J - 1L) + (J - 1L) + pz + 1L else integer(0))
  sp <- list(J = J, link = link, link_code = if (link == "probit") 0L else 1L, k = k,
             correlated = correlated, tau_incr = tau_incr, idx = idx, par_names = par_names,
             np_terms = np_terms, lev = lev, cutlab = cutlab)
  D <- list(Xp = Xp, Xnp = Xnp, Z = Z, y = y, w = w, offx = offx, offz = offz)
  fn <- .iord_fns(D, sp)

  ## fit: multi-start on the column-scaled design, keep the best.
  ##  * inflated models first fit the plain ordered baseline (concave, reliable),
  ##    which is also the boundary limit of the inflated model; it seeds an
  ##    additional start (high regime probability) and bounds the log-likelihood;
  ##  * a correlated fit starts from its own uncorrelated solution at rho = 0, +-0.5.
  qF <- if (link == "probit") stats::qnorm else stats::qlogis
  base <- NULL; uncorr <- NULL
  if (inflated) {
    base <- .iord_baseline(D, sp, maxit, reltol)
    if (is.null(base$fit)) stop(model_label, ": the ordered baseline fit failed.")
  }
  g_from_base <- function(q0) c(base$fit$theta, qF(q0), rep(0, pz - 1L))   # natural-scale start with P(regime) = q0
  if (!is.null(start)) {
    if (length(start) != length(par_names)) stop("'start' has length ", length(start), "; expected ", length(par_names), ".")
    starts <- list(start)
  } else if (correlated) {
    sp0 <- sp; sp0$correlated <- FALSE; sp0$idx$rho <- integer(0); sp0$par_names <- par_names[-idx$rho]
    u <- .iord_optimize(D, sp0, c(.iord_starts(D, sp0), list(g_from_base(0.95))), maxit, reltol)
    if (is.null(u)) stop(model_label, ": the uncorrelated starting fit failed.")
    if (u$value > base$fit$value + 1e-8) u <- .iord_optimize(D, sp0, list(g_from_base(0.9), g_from_base(0.995)), maxit, reltol)
    uncorr <- u
    starts <- lapply(c(0, 0.5, -0.5), function(r) c(u$theta, atanh(r)))
  } else if (inflated) {
    starts <- c(.iord_starts(D, sp), list(g_from_base(0.95)))
  } else starts <- .iord_starts(D, sp)
  best <- .iord_optimize(D, sp, starts, maxit, reltol)
  if (is.null(best)) stop(model_label, ": optimization failed from every starting value.")
  ## an inflated fit can never be worse than its ordered baseline (boundary limit):
  ## if it is, the optimizer stalled at an interior stationary point -- retry from the baseline
  if (inflated && is.null(start) && best$value > base$fit$value + 1e-8) {
    more <- .iord_optimize(D, sp, lapply(c(0.9, 0.995), function(q) {
      st <- g_from_base(q); if (correlated) c(st, 0) else st }), maxit, reltol)
    if (!is.null(more) && more$value < best$value) best <- more
    if (best$value > base$fit$value + 1e-6)
      warning(sprintf("%s: the inflated fit (logLik %.3f) is below its plain ordered baseline (logLik %.3f); the optimizer could not climb toward the no-inflation limit. Treat the inflation stage as unidentified in these data.",
                      model_label, -best$value, -base$fit$value))
  }
  theta <- best$theta
  ## boundary diagnostics on the optimizer's scaled parameterization: an
  ## inflation equation pushing P(regime) to 1 for everyone (intercept huge) or
  ## rho at +-1 means the MLE sits at the edge of the parameter space
  boundary <- FALSE; boundary_msg <- character(0)
  if (inflated && any(abs(best$theta_scaled[idx$gamma]) > 15)) {
    boundary <- TRUE
    boundary_msg <- c(boundary_msg, "the inflation equation is degenerate (regime probabilities at 0/1 for all units): the data show no separate inflation process and the fit collapses toward the plain ordered model")
  }
  if (correlated && abs(tanh(theta[idx$rho])) > 0.985) {
    boundary <- TRUE
    boundary_msg <- c(boundary_msg, "rho is at the boundary (|rho| > 0.985): the error correlation is not identified in these data; report the uncorrelated fit")
  }
  if (boundary) warning(model_label, ": ", paste(boundary_msg, collapse = "; "), ".")
  gmax <- max(abs(fn$grad(theta)))
  if (best$convergence != 0)
    warning(sprintf("The optimizer did not reach a clean optimum (Newton decrement %.2g, max |gradient| %.2g); inspect the fit and consider simplifying the specification.",
                    best$newton_decrement, gmax))
  if (!tau_incr) {                                       # cutpoint crossing check for non-parallel fits
    pr <- fn$probs(theta)
    nneg <- sum(pr$prob_out < -1e-12)
    if (nneg) warning(nneg, " cell probabilit", if (nneg == 1L) "y is" else "ies are",
                      " negative at the optimum (non-parallel cutpoints cross); the partial-proportional-odds ",
                      "specification is too flexible for these data. Consider holding more terms parallel.")
  }
  natural <- .iord_natural(theta, sp)

  ## covariances
  vr <- NULL; vn <- NULL
  if (se != "none") {
    vr <- tryCatch(.iord_vcov_raw(theta, fn, se, clid), error = function(e) NULL)
    if (is.null(vr)) warning("Covariance matrix could not be computed; standard errors are NA.")
    else {
      Jm <- .iord_jacobian(theta, sp)
      vn <- Jm %*% vr %*% t(Jm)
      dimnames(vn) <- list(par_names, par_names); dimnames(vr) <- list(par_names, par_names)
    }
  }
  pr <- fn$probs(theta)
  probs <- pr$prob; colnames(probs) <- lev
  structure(list(
    coefficients = natural, theta = theta, vcov = vn, vcov_raw = vr,
    model = model_label, link = link, inflated = inflated, inflate = if (inflated) lev[k + 1L] else NULL,
    k = k, correlated = correlated, rho = if (correlated) unname(natural[idx$rho]) else NULL,
    parallel = if (length(np_terms)) setdiff(tl, np_terms) else TRUE, nonparallel_terms = np_terms,
    tau_incr = tau_incr, spec = sp, idx = idx,
    loglik = -best$value, df = length(theta), n = n, nobs_weighted = sum(w), J = J, levels = lev,
    y = y, yf = yf, fitted.values = probs, regime = pr$q, linear.predictors = pr$eta,
    inflation.predictors = pr$a, cutpoints = setNames(pr$tau, cutlab),
    Xp = Xp, Xnp = Xnp, Z = Z, weights = w, offset = offx, offset_inflation = offz,
    terms_x = tx, terms_z = tz, xlevels = .iord_xlevels(mf), contrasts = attr(Xfull, "contrasts"),
    contrasts_z = if (inflated) attr(Z, "contrasts") else NULL,
    formula = formula, data = data[match(rownames(mf), rownames(data)), intersect(vars, names(data)), drop = FALSE],
    se.type = se, cluster = clid, clustered = !is.null(clid),
    n_clusters = if (!is.null(clid)) length(unique(clid)) else NA_integer_,
    converged = best$convergence == 0, iterations = unname(best$counts[1L]), max_grad = gmax,
    newton_decrement = best$newton_decrement, boundary = boundary,
    loglik_uninflated = if (inflated) -base$fit$value else NULL,
    theta_uninflated = if (inflated) base$fit$theta else NULL,
    loglik_uncorrelated = if (correlated) -uncorr$value else NULL,
    call = call), class = c(model_label, "iord"))
}
