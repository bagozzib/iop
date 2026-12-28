## d/p/q/r family for the (inflated) ordered response, and stage-specific
## average marginal effects.

test_that("diord/piord/qiord/riord are a coherent distribution family (plain, inflated, correlated, category split, logit)", {
  tau <- c(-0.5, 0.8); eta <- c(-1, 0.3, 1.2)
  ## plain ordered probit: pmf sums to one, cdf is the cumulative pmf, quantile inverts it
  P <- sapply(0:2, function(j) diord(j, eta = eta, tau = tau))
  expect_equal(rowSums(P), rep(1, 3), tolerance = 1e-12)
  expect_equal(P[, 1], pnorm(tau[1] - eta), tolerance = 1e-12)
  expect_equal(piord(1, eta = eta, tau = tau), P[, 1] + P[, 2], tolerance = 1e-12)
  expect_equal(piord(-1, eta = eta, tau = tau), rep(0, 3)); expect_equal(piord(2, eta = eta, tau = tau), rep(1, 3))
  expect_equal(qiord(0.999999, eta = eta, tau = tau), rep(2L, 3))
  expect_equal(qiord(1e-9, eta = eta, tau = tau), rep(0L, 3))
  expect_equal(diord(5, eta = eta, tau = tau), rep(0, 3))                  # outside the support
  ## logit
  expect_equal(diord(0, eta = 0.3, tau = tau, link = "logit"), plogis(tau[1] - 0.3), tolerance = 1e-12)
  ## zero-inflated: matches the closed form
  a <- 0.4; q <- pnorm(a)
  pi <- c(pnorm(tau[1] - 0.3), pnorm(tau[2] - 0.3) - pnorm(tau[1] - 0.3), 1 - pnorm(tau[2] - 0.3))
  expect_equal(diord(0:2, eta = 0.3, tau = tau, a = a, k = 0), c(q * pi[1] + 1 - q, q * pi[2], q * pi[3]), tolerance = 1e-12)
  ## top-inflated logit
  expect_equal(sum(diord(0:2, eta = 0.3, tau = tau, a = 0.4, k = 2, link = "logit")), 1, tolerance = 1e-12)
  ## correlated: probabilities sum to one and reduce to the uncorrelated ones at rho = 0
  pc <- diord(0:2, eta = 0.3, tau = tau, a = a, k = 0, rho = -0.5)
  expect_equal(sum(pc), 1, tolerance = 1e-10)
  expect_equal(diord(0:2, eta = 0.3, tau = tau, a = a, k = 0, rho = 0), diord(0:2, eta = 0.3, tau = tau, a = a, k = 0), tolerance = 1e-12)
  ## category-specific split: a matrix of split predictors, one per non-inflated category
  A <- cbind(0.4, -0.2)
  pg <- diord(0:2, eta = 0.3, tau = tau, a = A, k = 0)
  expect_equal(sum(pg), 1, tolerance = 1e-12)
  expect_equal(pg[2], pnorm(0.4) * pi[2], tolerance = 1e-12); expect_equal(pg[3], pnorm(-0.2) * pi[3], tolerance = 1e-12)
  ## random draws reproduce the pmf
  set.seed(1); r <- riord(20000, eta = 0.3, tau = tau, a = a, k = 0)
  expect_equal(unname(as.numeric(table(factor(r, levels = 0:2))) / 20000), diord(0:2, eta = 0.3, tau = tau, a = a, k = 0), tolerance = 0.02)
  expect_error(diord(0, eta = 0.3, tau = c(1, 0)), "strictly increasing")
  expect_error(diord(0, eta = 0.3, tau = tau, a = 0.4, k = 0, rho = 0.3, link = "logit"), "probit")
})

test_that("the distribution functions agree with predict() on fitted models, including labels and correlated / category splits", {
  skip_on_cran()
  set.seed(81)
  d <- riop(800, beta = c(0.8, -0.5), tau = c(-0.6, 0.7), gamma = c(0.3, 1), inflate = "bottom", labels = c("lo", "mid", "hi"))
  m <- iop(y ~ x1 + x2 | z1, d, inflate = "bottom")
  P <- predict(m)
  expect_equal(unname(diord("lo", object = m)), unname(P[, "lo"]), tolerance = 1e-10)
  expect_equal(unname(diord(1, object = m)), unname(P[, "mid"]), tolerance = 1e-10)
  expect_equal(unname(piord("mid", object = m)), unname(P[, "lo"] + P[, "mid"]), tolerance = 1e-10)
  expect_equal(unname(diord("hi", object = m, newdata = d[1:5, ])), unname(P[1:5, "hi"]), tolerance = 1e-10)
  qq <- qiord(0.5, object = m, newdata = d[1:5, ])
  expect_s3_class(qq, "factor"); expect_equal(levels(qq), c("lo", "mid", "hi"))
  set.seed(2); r <- riord(nrow(d), object = m); expect_equal(levels(r), c("lo", "mid", "hi"))
  expect_error(diord("zzz", object = m), "Unknown category")
  mc <- suppressWarnings(iop(y ~ x1 + x2 | z1, d, inflate = "bottom", correlated = TRUE))
  expect_equal(unname(diord("lo", object = mc)), unname(predict(mc)[, "lo"]), tolerance = 1e-10)
  mg <- suppressWarnings(iop(y ~ x1 + x2 | z1, d, inflate = "bottom", split = "category"))
  expect_equal(unname(diord("mid", object = mg)), unname(predict(mg)[, "mid"]), tolerance = 1e-10)
  ml <- ologit(y ~ x1 + x2, d)
  expect_equal(unname(diord("hi", object = ml)), unname(predict(ml)[, "hi"]), tolerance = 1e-10)
  d$u <- rep(1:20, each = 40)
  mr <- suppressWarnings(oprobit(y ~ x1 + x2, d, re = "u", nAGQ = 5))   # no unit effect in this DGP: sigma_u -> 0 warning is expected
  expect_error(diord("lo", object = mr), "random-intercept")
})

test_that("ame(stage =) isolates the outcome- and inflation-equation effects and adds up", {
  set.seed(82)
  d <- riop(900, beta = c(0.8, -0.5), tau = c(-0.6, 0.7), gamma = c(0.3, 1), inflate = "bottom")
  d$w <- rnorm(900)
  m <- iop(y ~ x1 + x2 + w | z1 + w, d, inflate = "bottom")
  a_both <- ame(m, vars = "w"); a_out <- ame(m, vars = "w", stage = "outcome"); a_inf <- ame(m, vars = "w", stage = "inflation")
  expect_equal(attr(a_out, "stage"), "outcome")
  ## regime probability moves only through the inflation equation
  i_reg <- a_out$component == "P(ordered regime)"
  expect_equal(a_out$estimate[i_reg], 0, tolerance = 1e-8)
  expect_equal(a_inf$estimate[i_reg], a_both$estimate[i_reg], tolerance = 1e-8)
  ## a covariate absent from the inflation equation has no inflation-stage effect; and vice versa
  expect_true(all(abs(ame(m, vars = "x1", stage = "inflation")$estimate) < 1e-10))
  expect_true(all(abs(ame(m, vars = "z1", stage = "outcome")$estimate) < 1e-10))
  ## the derivative effects are (to first order) additive across stages
  expect_equal(a_both$estimate, a_out$estimate + a_inf$estimate, tolerance = 1e-4)
  expect_error(ame(oprobit(y ~ x1 + x2, d), stage = "outcome"), "inflated models")
  expect_true(any(grepl("outcome equation only", capture.output(print(a_out)))))
})
