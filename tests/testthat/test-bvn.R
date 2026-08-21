test_that("bivariate normal CDF matches pbivnorm and mvtnorm on a wide grid", {
  g <- expand.grid(a = c(-6, -3, -1.5, -0.5, 0, 0.3, 1, 2.5, 5), b = c(-5, -2, -0.7, 0, 0.4, 1.2, 3, 6),
                   r = c(-0.999, -0.95, -0.9, -0.74, -0.5, -0.29, 0, 0.1, 0.3, 0.6, 0.75, 0.9, 0.93, 0.999))
  v1 <- iop:::pbvn_cpp(g$a, g$b, g$r)
  expect_true(all(v1 >= 0 & v1 <= 1))
  skip_if_not_installed("pbivnorm")
  v2 <- pbivnorm::pbivnorm(g$a, g$b, g$r)
  expect_lt(max(abs(v1 - v2)), 1e-13)
  skip_if_not_installed("mvtnorm")
  sub <- g[seq(1, nrow(g), by = 7), ]
  v3 <- mapply(function(a, b, r) mvtnorm::pmvnorm(lower = c(-Inf, -Inf), upper = c(a, b),
                   corr = matrix(c(1, r, r, 1), 2), algorithm = mvtnorm::GenzBretz(abseps = 1e-12, maxpts = 1e6))[1],
               sub$a, sub$b, sub$r)
  expect_lt(max(abs(iop:::pbvn_cpp(sub$a, sub$b, sub$r) - v3)), 1e-10)
})

test_that("bivariate normal CDF handles infinite limits and rho = +-1 exactly", {
  expect_equal(iop:::pbvn_cpp(Inf, 0.3, 0.5), pnorm(0.3))
  expect_equal(iop:::pbvn_cpp(0.3, Inf, -0.5), pnorm(0.3))
  expect_equal(iop:::pbvn_cpp(-Inf, 0.3, 0.5), 0)
  expect_equal(iop:::pbvn_cpp(0.3, -Inf, 0.5), 0)
  expect_equal(iop:::pbvn_cpp(Inf, Inf, 0.2), 1)
  expect_equal(iop:::pbvn_cpp(0.2, 0.7, 1), pnorm(0.2))
  expect_equal(iop:::pbvn_cpp(0.2, 0.7, -1), pnorm(0.2) + pnorm(0.7) - 1)
  expect_equal(iop:::pbvn_cpp(0.4, -0.2, 0), pnorm(0.4) * pnorm(-0.2))
})

test_that("bivariate normal partial derivatives match numerical differentiation", {
  skip_if_not_installed("numDeriv")
  set.seed(3)
  a <- rnorm(25); b <- rnorm(25); r <- runif(25, -0.97, 0.97)
  an <- iop:::pbvn_grad_cpp(a, b, r)
  nu <- t(mapply(function(a, b, r) numDeriv::grad(function(p) iop:::pbvn_cpp(p[1], p[2], p[3]), c(a, b, r)), a, b, r))
  expect_lt(max(abs(an - nu)), 1e-8)
  # density integrates: d/drho Phi2 = phi2 (Plackett's identity) and symmetry in (a, b)
  expect_equal(iop:::dbvn_cpp(0.3, -0.4, 0.5), iop:::dbvn_cpp(-0.4, 0.3, 0.5))
})
