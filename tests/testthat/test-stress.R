## Regression tests from the cross-domain stress battery (econ / health / survey
## data from AER, carData, wooldridge, MASS, ordinal, ...): factors with
## non-default contrasts, new factor levels in newdata, n <= p, weights vs
## expanded rows, numeric gapped responses, and the convergence verdict on
## weakly identified (near-flat) but converged fits.

test_that("factors with their own contrasts attribute predict consistently (the NMES1988 case)", {
  set.seed(71)
  d <- riop(700, beta = c(0.8, -0.5), tau = c(-0.6, 0.7), gamma = c(0.3, 1), inflate = "bottom")
  d$region <- factor(sample(c("northeast", "midwest", "west", "other"), 700, TRUE), levels = c("northeast", "midwest", "west", "other"))
  contrasts(d$region) <- contr.treatment(levels(d$region), base = 4)   # base level "other", as in AER::NMES1988
  m <- iop(y ~ x1 + x2 + region | z1 + region, d, inflate = "bottom")
  expect_true(all(c("regionnortheast", "regionmidwest", "regionwest") %in% names(coef(m))))
  expect_false("regionother" %in% names(coef(m)))
  expect_false(is.null(m$contrasts))
  ## predict on the estimation data reproduces the fitted probabilities; profiles and AMEs run
  ## without R's "contrasts dropped" warning (the fitted contrasts are re-imposed)
  expect_equal(unname(predict(m, newdata = d[1:20, ])), unname(fitted(m)[1:20, ]), tolerance = 1e-10)
  expect_warning(predict(m, newdata = d[1:20, ]), NA)
  expect_s3_class(first_difference(m, "region", "northeast", "west"), "iop_fd")
  expect_warning(a <- ame(m, vars = c("region", "x1")), NA)
  expect_s3_class(a, "iop_ame")
  ## sum contrasts too
  d$g <- factor(sample(c("a", "b", "c"), 700, TRUE)); contrasts(d$g) <- contr.sum(3)
  m2 <- oprobit(y ~ x1 + g, d)
  expect_equal(unname(predict(m2, newdata = d[1:10, ])), unname(fitted(m2)[1:10, ]), tolerance = 1e-10)
})

test_that("a new factor level in newdata gives the package's own message", {
  set.seed(72)
  d <- riop(400, beta = c(0.8, -0.5), tau = c(-0.6, 0.7), gamma = c(0.3, 1), inflate = "bottom")
  d$f <- factor(sample(c("a", "b", "c"), 400, TRUE))
  m <- iop(y ~ x1 + f | z1 + f, d, inflate = "bottom")
  expect_error(predict(m, newdata = data.frame(x1 = 0, f = "zzz", z1 = 0)), "factor level that was not in the estimation data")
})

test_that("more parameters than observations warns; weights equal expanded rows; numeric gapped responses", {
  set.seed(73)
  d <- riop(300, beta = c(0.8, -0.5), tau = c(-0.6, 0.7))
  d$f <- factor(sample(letters[1:4], 300, TRUE)); d$w <- sample(1:3, 300, TRUE)
  ## seven rows spanning all three categories, seven parameters (5 slopes + 2 cutpoints)
  idx <- c(which(d$y == 0)[1:3], which(d$y == 1)[1:2], which(d$y == 2)[1:2])
  w <- NULL
  withCallingHandlers(oprobit(y ~ x1 + x2 + I(x1^2) + I(x2^2) + I(x1 * x2), d[idx, ]),
                      warning = function(cnd) { w <<- c(w, conditionMessage(cnd)); invokeRestart("muffleWarning") })
  expect_true(any(grepl("not identified", w)))
  ## frequency weights == expanded rows
  m_w <- oprobit(y ~ x1 + x2, d, weights = "w")
  dx <- d[rep(seq_len(nrow(d)), d$w), ]
  m_x <- oprobit(y ~ x1 + x2, dx)
  expect_equal(m_w$loglik, m_x$loglik, tolerance = 1e-8)
  expect_equal(coef(m_w), coef(m_x), tolerance = 1e-6)
  ## numeric response with gaps (0/1/2/3/7/12 as in Fair's affairs data)
  d$yg <- c(0, 3, 12)[d$y + 1L]
  m_g <- suppressWarnings(suppressMessages(iop(yg ~ x1 + x2 | x1, d, inflate = 0)))   # x1 in both equations: weakly identified by design
  expect_equal(m_g$levels, c("0", "3", "12"))
  expect_equal(m_g$inflate, "0")
  expect_equal(unname(predict(m_g, type = "mean"))[1:3], unname(as.numeric(fitted(m_g)[1:3, ] %*% 0:2)), tolerance = 1e-12)
})

test_that("a converged fit with a near-flat direction is reported as converged (not as a failure)", {
  ## inflation equation identical to the outcome equation (no exclusion restriction):
  ## weakly identified but the optimizer reaches the optimum
  set.seed(74)
  d <- riop(2000, beta = c(0.8, -0.5), tau = c(-0.6, 0.7), gamma = c(0.3, 1), inflate = "bottom")
  w <- NULL
  m <- withCallingHandlers(suppressMessages(iop(y ~ x1 + x2 | x1 + x2, d, inflate = "bottom")),
                           warning = function(cnd) { w <<- c(w, conditionMessage(cnd)); invokeRestart("muffleWarning") })
  expect_true(m$converged)
  expect_false(any(grepl("did not reach a clean optimum", w)))
  expect_true(is.logical(m$flat_hessian))
  ## summary prints without error
  expect_silent(capture.output(print(summary(m))))
})
