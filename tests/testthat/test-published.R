## Regression tests against PUBLISHED results on the bundled data (Bagozzi, Hill,
## Moore & Mukherjee 2015, JCR, Table 1 -- Besley-Persson political violence),
## and against the ordered-baseline identities that the engine guarantees.

test_that("JCR 2015 Table 1 (bp): OP, ZiOP and ZiOPC reproduce the published fits", {
  data(bp)
  op <- oprobit(violence ~ loggdppc + parliament + disaster + major_oil + major_primary, bp)
  expect_equal(op$loglik, -1432.24, tolerance = 1e-4)                       # published -1,432
  expect_equal(unname(coef(op)[["loggdppc"]]), -0.212, tolerance = 0.01)
  expect_equal(unname(op$cutpoints), c(-1.073, -0.230), tolerance = 0.01)
  m2 <- iop(violence ~ loggdppc + parliament + disaster + major_oil + major_primary | loggdppc + parliament, bp, inflate = "bottom")
  expect_equal(m2$loglik, -1385.91, tolerance = 1e-4)                       # published -1,386
  expect_equal(unname(coef(m2)[c("loggdppc", "parliament", "disaster", "major_oil", "major_primary")]),
               c(0.041, -0.095, 0.265, 1.707, -0.422), tolerance = 0.01)
  expect_equal(unname(coef(m2)[c("infl_(Intercept)", "infl_parliament")]), c(18.782, -0.293), tolerance = 0.01)
  expect_equal(unname(m2$cutpoints), c(0.772, 1.678), tolerance = 0.01)
  expect_false(m2$boundary)
  skip_on_cran()
  mc <- iop(violence ~ loggdppc + parliament + disaster + major_oil + major_primary | loggdppc + parliament, bp,
            inflate = "bottom", correlated = TRUE)
  expect_equal(mc$loglik, -1374.17, tolerance = 1e-4)                       # published -1,374
  expect_equal(mc$rho, -0.889, tolerance = 0.005)                            # published -0.889 (0.094)
  expect_equal(unname(sqrt(diag(vcov(mc)))[["rho"]]), 0.094, tolerance = 0.1)   # published 0.094; ours 0.091
  ## ZiOPC2: the full inflation equation -- a second likelihood mode that the
  ## multistart must find (published -1,370, rho -0.912)
  mc2 <- iop(violence ~ loggdppc + parliament + disaster + major_oil + major_primary |
               loggdppc + parliament + disaster + major_oil + major_primary, bp, inflate = "bottom", correlated = TRUE)
  expect_equal(mc2$loglik, -1370.26, tolerance = 1e-4)
  expect_equal(mc2$rho, -0.912, tolerance = 0.005)
  expect_gte(mc2$loglik, mc$loglik)                                          # nests ZiOPC
})

test_that("multistart reports per-start log-likelihoods and keeps the best", {
  skip_on_cran()
  data(bp)
  m <- iop(violence ~ loggdppc + parliament + disaster + major_oil + major_primary |
             loggdppc + parliament + disaster + major_oil + major_primary, bp, inflate = "bottom")
  expect_true(length(m$start_logliks) >= 6)
  expect_equal(max(m$start_logliks, na.rm = TRUE), m$loglik, tolerance = 1e-8)
  expect_gte(m$loglik, -1384.26 - 1e-3)                                      # the higher of the two modes
})

test_that("formulas with transformed terms fit and predict correctly", {
  skip_on_cran()
  set.seed(41)
  d <- riop(700, beta = c(0.8, -0.5), tau = c(-0.6, 0.4, 1.3), gamma = c(0.4, 1), inflate = "bottom")
  d$g <- factor(sample(c("a", "b", "c"), nrow(d), TRUE))
  m <- iop(y ~ poly(x1, 2) + I(x2^2) + g + x2:g | poly(z1, 2) + g, d, inflate = "bottom")
  expect_false(m$ill_conditioned)
  ## x1:g without an x1 main effect is fully dummy-coded (ga:x1 + gb:x1 + gc:x1 = x1),
  ## an affine function of poly(x1, 2)1 -- collinear through the constant the cutpoints absorb
  expect_error(iop(y ~ poly(x1, 2) + g + x1:g | z1, d, inflate = "bottom"), "rank deficient")
  ## `0 +` in the outcome formula is ignored with a message (full dummies would sum to the constant)
  expect_message(m0 <- oprobit(y ~ 0 + g + x1, d), "no intercept")
  expect_equal(coef(m0), coef(oprobit(y ~ g + x1, d)), tolerance = 1e-6)
  expect_equal(unname(predict(m0, newdata = d[1:5, ])), unname(predict(oprobit(y ~ g + x1, d), newdata = d[1:5, ])), tolerance = 1e-6)
  expect_equal(max(abs(predict(m, newdata = d) - fitted(m))), 0, tolerance = 1e-10)
  m2 <- oprobit(y ~ scale(x1) + splines::ns(x2, 3), d)
  expect_equal(max(abs(predict(m2, newdata = d[1:50, ]) - fitted(m2)[1:50, ])), 0, tolerance = 1e-10)
  m3 <- oprobit(factor(y, levels = 0:3) ~ x1, d)                             # response as an expression
  expect_equal(m3$levels, c("0", "1", "2", "3"))
  expect_error(oprobit(as.character(y) ~ x1, d), "character vector")        # character responses are refused
  fd <- first_difference(m, "x1", 0, 1, average = TRUE)
  expect_equal(nrow(fd), 5L)
  ## unused factor levels are dropped; constant / collinear covariates are rejected
  d2 <- d; levels(d2$g) <- c("a", "b", "c", "zzz")
  m4 <- oprobit(y ~ x1 + g, d2)
  expect_false(any(grepl("zzz", names(coef(m4)))))
  expect_error(oprobit(y ~ x1 + I(x1 * 0 + 1), d), "Constant covariate")
  expect_error(oprobit(y ~ x1 + I(2 * x1), d), "rank deficient")
  expect_error(iop(y ~ x1 | z1 + I(2 * z1), d, inflate = "bottom"), "rank deficient")
})

test_that("ordered-model identities: reversal, frequency weights, offsets", {
  set.seed(42)
  d <- riop(1000, beta = c(0.8, -0.5), tau = c(-0.6, 0.4, 1.3), gamma = c(0.4, 1), inflate = "bottom")
  d_rev <- d; d_rev$y <- 3 - d$y
  m_bot <- iop(y ~ x1 + x2 | z1, d, inflate = "bottom"); m_top <- iop(y ~ x1 + x2 | z1, d_rev, inflate = "top")
  expect_equal(m_top$loglik, m_bot$loglik, tolerance = 1e-6)
  expect_equal(unname(coef(m_top)[1:2]), -unname(coef(m_bot)[1:2]), tolerance = 1e-4)
  expect_equal(unname(rev(-m_top$cutpoints)), unname(m_bot$cutpoints), tolerance = 1e-4)
  expect_equal(unname(coef(m_top)[m_top$idx$gamma]), unname(coef(m_bot)[m_bot$idx$gamma]), tolerance = 1e-4)
  m1 <- oprobit(y ~ x1 + x2, d, weights = rep(2, nrow(d))); m2 <- oprobit(y ~ x1 + x2, rbind(d, d))
  expect_equal(coef(m1), coef(m2), tolerance = 1e-6)
  expect_equal(sqrt(diag(vcov(m1))), sqrt(diag(vcov(m2))), tolerance = 1e-5)
  m0 <- oprobit(y ~ x1 + x2, d); b <- coef(m0)[["x1"]]
  mo <- oprobit(y ~ x2, d, offset = b * d$x1)
  expect_equal(mo$loglik, m0$loglik, tolerance = 1e-6)
})
