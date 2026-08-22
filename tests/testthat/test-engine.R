## The C++ engine: analytic gradient vs numerical differentiation, score/gradient
## consistency, probability decomposition, across every model configuration.
engine_case <- function(link, k, corr, np, tau_incr, n = 120, J = 4, seed = 11) {
  set.seed(seed)
  Xp <- matrix(rnorm(n * 2), n, 2); Xnp <- if (np) matrix(rnorm(n), n, 1) else matrix(0, n, 0)
  Z <- if (k >= 0) cbind(1, rnorm(n)) else matrix(0, n, 0)
  y <- sample(0:(J - 1), n, TRUE); w <- runif(n, 0.5, 1.5); offx <- rnorm(n, 0, 0.1); offz <- rnorm(n, 0, 0.1)
  p <- 2; pnp <- ncol(Xnp); pz <- ncol(Z)
  th <- c(rnorm(p, 0, 0.3), rnorm(pnp * (J - 1), 0, 0.15),
          if (tau_incr) c(-0.8, log(0.7), log(0.9)) else c(-0.8, -0.1, 0.8),
          rnorm(pz, 0, 0.3), if (corr) atanh(0.4))
  list(th = th, args = list(Xp, Xnp, Z, y, w, offx, offz, J, link, k, corr, tau_incr, 1L), y = y, w = w)
}

test_that("engine gradient matches numDeriv and scores sum to the gradient", {
  skip_if_not_installed("numDeriv")
  cfg <- list(c(0, -1, FALSE, FALSE, TRUE), c(1, -1, FALSE, FALSE, TRUE), c(0, -1, FALSE, TRUE, FALSE),
              c(0, 0, FALSE, FALSE, TRUE), c(0, 1, FALSE, FALSE, TRUE), c(0, 3, FALSE, FALSE, TRUE),
              c(1, 2, FALSE, FALSE, TRUE), c(0, 0, TRUE, FALSE, TRUE), c(0, 2, TRUE, FALSE, TRUE),
              c(0, 3, TRUE, FALSE, TRUE), c(0, 1, TRUE, TRUE, FALSE), c(1, 0, FALSE, TRUE, FALSE))
  for (cf in cfg) {
    cs <- engine_case(as.integer(cf[1]), as.integer(cf[2]), as.logical(cf[3]), as.logical(cf[4]), as.logical(cf[5]))
    f  <- function(t) do.call(iop:::iord_nll_cpp, c(list(t), cs$args))
    ga <- do.call(iop:::iord_grad_cpp, c(list(cs$th), cs$args))
    if (f(cs$th) >= 1e9) next                                   # random non-parallel draw crossed; skip
    gn <- numDeriv::grad(f, cs$th)
    expect_lt(max(abs(ga - gn)), 1e-5)
    S <- do.call(iop:::iord_scores_cpp, c(list(cs$th), cs$args))
    expect_lt(max(abs(colSums(S) + ga)), 1e-10)
    pr <- do.call(iop:::iord_probs_cpp, c(list(cs$th), cs$args[-c(4, 5)]))
    expect_lt(max(abs(rowSums(pr$prob) - 1)), 1e-12)
    expect_lt(max(abs(rowSums(pr$prob_out) - 1)), 1e-12)
    ll <- -sum(cs$w * log(pr$prob[cbind(seq_along(cs$y), cs$y + 1)]))
    expect_equal(f(cs$th), ll, tolerance = 1e-10)
    if (cf[2] >= 0) expect_true(all(pr$q > 0 & pr$q < 1))
  }
})

test_that("engine flags non-positive cell probabilities instead of returning NaN", {
  cs <- engine_case(1L, -1L, FALSE, TRUE, FALSE)
  th <- cs$th; th[3:5] <- c(0, 3, -3) * 5         # wildly non-parallel: certain crossing
  expect_equal(do.call(iop:::iord_nll_cpp, c(list(th), cs$args)), 1e10)
})
