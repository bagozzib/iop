## Random intercepts: the AGHQ engine (gradient checks), agreement with
## ordinal::clmm for the plain ordered models, and recovery for inflated models.
make_panel <- function(G = 60, T = 12, sigma_u = 1, beta = c(0.8, -0.5), tau = c(-0.6, 0.5, 1.3),
                       gamma = NULL, inflate = NULL, link = "probit", sigma_v = 0, seed = 1) {
  set.seed(seed)
  n <- G * T; unit <- rep(seq_len(G), each = T)
  u <- rnorm(G, 0, sigma_u)[unit]
  X <- cbind(x1 = rnorm(n), x2 = rnorm(n))
  eps <- if (link == "probit") rnorm(n) else rlogis(n)
  ystar <- as.numeric(X %*% beta) + u + eps
  y <- findInterval(ystar, tau)
  d <- data.frame(y = y, X, unit = unit)
  if (!is.null(gamma)) {
    d$z1 <- rnorm(n)
    v <- if (sigma_v > 0) rnorm(G, 0, sigma_v)[unit] else 0
    e2 <- if (link == "probit") rnorm(n) else rlogis(n)
    s <- as.integer(gamma[1] + gamma[2] * d$z1 + v + e2 > 0)
    k <- switch(inflate, bottom = 0L, top = length(tau), middle = as.integer(length(tau) / 2))
    d$y[s == 0L] <- k
    attr(d, "regime") <- s
  }
  d
}

test_that("random-intercept engine: analytic gradient matches numDeriv (1-D and 2-D)", {
  skip_on_cran()
  skip_if_not_installed("numDeriv")
  d <- make_panel(G = 12, T = 8, gamma = c(0.3, 1), inflate = "bottom", sigma_v = 0.5, seed = 5)
  Xp <- as.matrix(d[, c("x1", "x2")]); Z <- cbind(1, d$z1); y <- d$y; n <- nrow(d)
  gh <- iop:::.gh_nodes(15)
  unit <- as.integer(factor(d$unit)) - 1L; G <- length(unique(unit))
  for (cf in list(list(k = -1L, infl = FALSE, corr = FALSE), list(k = 0L, infl = FALSE, corr = FALSE),
                  list(k = 0L, infl = TRUE, corr = FALSE), list(k = 0L, infl = TRUE, corr = TRUE))) {
    Zc <- if (cf$k >= 0) Z else matrix(0, n, 0)
    th <- c(0.7, -0.4, -0.6, log(1.1), log(0.8), if (cf$k >= 0) c(0.3, 0.9), if (cf$corr) atanh(0.3), log(0.9), if (cf$infl) log(0.5))
    args <- list(Xp, matrix(0, n, 0), Zc, y, rep(1, n), rep(0, n), rep(0, n), 4L, 0L, cf$k, cf$corr, TRUE, 1L,
                 unit, G, cf$infl, gh$x, gh$w)
    f <- function(t) do.call(iop:::iord_re_nll_cpp, c(list(t), args))
    ga <- do.call(iop:::iord_re_grad_cpp, c(list(th), args))
    gn <- numDeriv::grad(f, th)
    expect_lt(max(abs(ga - gn)), 2e-3)   # adaptive nodes treated as fixed: consistent up to the quadrature error
    S <- do.call(iop:::iord_re_scores_cpp, c(list(th), args))$scores
    expect_equal(dim(S), c(G, length(th)))
    expect_lt(max(abs(colSums(S) + ga)), 1e-8)
  }
})

test_that("random-intercept ordered probit/logit match ordinal::clmm", {
  skip_on_cran()
  skip_if_not_installed("ordinal")
  d <- make_panel(G = 50, T = 10, seed = 2)
  d$yf <- factor(d$y, ordered = TRUE); d$unit <- factor(d$unit)
  mp <- oprobit(y ~ x1 + x2, d, re = "unit", nAGQ = 15)
  cp <- ordinal::clmm(yf ~ x1 + x2 + (1 | unit), data = d, link = "probit", nAGQ = 15)
  expect_equal(mp$loglik, as.numeric(logLik(cp)), tolerance = 1e-4)
  expect_equal(unname(coef(mp)[c("x1", "x2")]), unname(coef(cp)[c("x1", "x2")]), tolerance = 1e-3)
  expect_equal(unname(mp$cutpoints), unname(coef(cp)[1:3]), tolerance = 1e-3)
  expect_equal(mp$sigma_u, unname(sqrt(ordinal::VarCorr(cp)$unit[1, 1])), tolerance = 1e-2)
  expect_equal(unname(sqrt(diag(vcov(mp)))[c("x1", "x2")]), unname(sqrt(diag(vcov(cp)))[c("x1", "x2")]), tolerance = 5e-3)
  ml <- ologit(y ~ x1 + x2, d, re = "unit", nAGQ = 15)
  cl <- ordinal::clmm(yf ~ x1 + x2 + (1 | unit), data = d, link = "logit", nAGQ = 15)
  expect_equal(ml$loglik, as.numeric(logLik(cl)), tolerance = 1e-4)
  expect_equal(unname(coef(ml)[c("x1", "x2")]), unname(coef(cl)[c("x1", "x2")]), tolerance = 1e-3)
  ## methods
  re <- ranef(mp)
  expect_equal(nrow(re), 50L); expect_true(all(c("u", "u_sd") %in% names(re)))
  expect_gt(cor(re$u, tapply(d$y, d$unit, mean)), 0.6)
  expect_true(all(abs(rowSums(predict(mp)) - 1) < 1e-10))
  expect_true(all(abs(rowSums(predict(mp, type = "prob_conditional")) - 1) < 1e-10))
  expect_output(print(summary(mp)), "Random intercept")
  s <- simulate(mp, nsim = 2); expect_equal(dim(s), c(nrow(d), 2L))
  expect_error(ranef(oprobit(y ~ x1 + x2, d)), "no random intercept")
})

test_that("inflated models with random intercepts recover the DGP", {
  skip_on_cran()
  d <- make_panel(G = 120, T = 15, sigma_u = 0.8, gamma = c(0.4, 1.0), inflate = "bottom", seed = 3)
  m <- iop(y ~ x1 + x2 | z1, d, inflate = "bottom", re = "unit", nAGQ = 11)
  expect_true(m$converged)
  expect_equal(unname(coef(m)[c("x1", "x2")]), c(0.8, -0.5), tolerance = 0.15)
  expect_equal(m$sigma_u, 0.8, tolerance = 0.3)
  expect_equal(unname(coef(m)[c("infl_(Intercept)", "infl_z1")]), c(0.4, 1.0), tolerance = 0.25)
  expect_true(!is.null(m$loglik_uninflated))
  it <- inflation_test(m)
  expect_gt(it$vuong$statistic[1], 2)
  fd <- first_difference(m, "x1", from = -1, to = 1)
  expect_equal(nrow(fd), 5L)
  ## both-equation random intercepts run and nest the one-equation fit
  m2 <- iop(y ~ x1 + x2 | z1, d, inflate = "bottom", re = "unit", re_inflation = TRUE, nAGQ = 7)
  expect_gte(m2$loglik, m$loglik - 1e-4)
  expect_true("sigma_v" %in% names(coef(m2)))
  mc <- iop(y ~ x1 + x2 | z1, d, inflate = "bottom", re = "unit", nAGQ = 7, cluster = "unit")
  expect_equal(mc$se.type, "cluster")
  expect_true(all(is.finite(sqrt(diag(vcov(mc))))))
})
