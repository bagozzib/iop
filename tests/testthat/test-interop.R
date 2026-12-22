## methods for sandwich, micsr, marginaleffects, insight and parameters

mk <- function(n = 600, seed = 11) {
  set.seed(seed)
  d <- riop(n, beta = c(0.8, -0.5), tau = c(-0.6, 0.7), gamma = c(0.3, 1), inflate = "bottom")
  d$g <- rep(seq_len(n / 10), each = 10)
  d
}

test_that("estfun() and bread() reproduce the robust and clustered covariances", {
  skip_if_not_installed("sandwich")
  d <- mk()
  fits <- list(oprobit(y ~ x1 + x2, d, se = "robust"),
               iop(y ~ x1 + x2 | z1, d, inflate = "bottom", se = "robust"),
               iop(y ~ x1 + x2 | z1, d, inflate = "bottom", correlated = TRUE, se = "robust"),
               iol(y ~ x1 + x2 | z1, d, inflate = "bottom", se = "robust"))
  for (m in fits) {
    expect_equal(sandwich::sandwich(m), vcov(m), tolerance = 1e-5, ignore_attr = TRUE)
    expect_lt(max(abs(colSums(sandwich::estfun(m)))), 0.05)
    expect_identical(colnames(sandwich::estfun(m)), names(coef(m)))
  }
  m <- iop(y ~ x1 + x2 | z1, d, inflate = "bottom", se = "cluster", cluster = "g")
  expect_equal(sandwich::vcovCL(m, cluster = d$g, type = "HC0", cadjust = FALSE), vcov(m), tolerance = 1e-5, ignore_attr = TRUE)
  ## the bread does not depend on the standard error chosen at the fit
  m0 <- iop(y ~ x1 + x2 | z1, d, inflate = "bottom")
  expect_equal(sandwich::bread(m) / nrow(d), vcov(m0), tolerance = 1e-4, ignore_attr = TRUE)
})

test_that("estfun() has one row per unit for a random-intercept fit", {
  skip_if_not_installed("sandwich")
  skip_on_cran()
  m <- oprobit(y ~ x1 + x2, mk(300), re = "g", se = "robust")
  expect_equal(nrow(sandwich::estfun(m)), 30L)
  expect_equal(sandwich::sandwich(m), vcov(m), tolerance = 1e-4, ignore_attr = TRUE)
})

test_that("llobs() sums to the log-likelihood and ndvuong() runs", {
  skip_if_not_installed("micsr")
  d <- mk()
  m1 <- iop(y ~ x1 + x2 | z1, d, inflate = "bottom")
  m2 <- iol(y ~ x1 + x2 | z1, d, inflate = "bottom")
  expect_equal(sum(micsr::llobs(m1)), as.numeric(logLik(m1)))
  set.seed(1)
  v <- micsr::ndvuong(m1, m2)
  expect_true(is.finite(v$statistic) && v$p.value >= 0 && v$p.value <= 1)
  mw <- oprobit(y ~ x1, d, weights = rep(2, nrow(d)))
  expect_error(micsr::llobs(mw), "weighted")
})

test_that("marginaleffects reproduces ame() and predict()", {
  skip_if_not_installed("marginaleffects")
  d <- mk()
  fits <- list(oprobit(y ~ x1 + x2, d), iop(y ~ x1 + x2 | z1 + x1, d, inflate = "bottom"),
               iop(y ~ x1 + x2 | z1, d, inflate = "bottom", correlated = TRUE))
  for (m in fits) {
    a <- ame(m, "x1"); a <- a[a$component %in% paste0("P(y = ", m$levels, ")"), ]
    s <- as.data.frame(marginaleffects::avg_slopes(m, variables = "x1"))
    expect_equal(as.character(s$group), m$levels)
    expect_equal(s$estimate, a$estimate, tolerance = 1e-4)
    expect_equal(s$std.error, (a$upper - a$lower) / (2 * qnorm(0.975)), tolerance = 1e-3)
    p <- predict(m, newdata = d[1:5, ], type = "prob", se.fit = TRUE)
    q <- as.data.frame(marginaleffects::predictions(m, newdata = d[1:5, ]))
    q <- q[order(match(q$group, m$levels), q$rowid), ]
    expect_equal(q$estimate, as.vector(p$fit), tolerance = 1e-8)
    expect_equal(q$std.error, as.vector(p$se.fit), tolerance = 1e-3)
  }
  ## a covariate of the splitting equation only
  s <- as.data.frame(marginaleffects::avg_slopes(fits[[2]]))
  expect_true("z1" %in% s$term)
  r <- as.data.frame(marginaleffects::avg_slopes(fits[[2]], variables = "z1", type = "regime"))
  expect_equal(nrow(r), 1L)
  expect_equal(nrow(as.data.frame(marginaleffects::predictions(fits[[2]], newdata = "mean"))), 3L)
  expect_error(marginaleffects::avg_slopes(oprobit(y ~ x1, d, offset = d$x2)), "offset")
})

test_that("set_coef() moves both parameter scales", {
  m <- iop(y ~ x1 + x2 | z1, mk(), inflate = "bottom", correlated = TRUE)
  b <- coef(m); b["x1"] <- 0
  k <- iop:::set_coef.iord(m, b)
  expect_equal(coef(k), b)
  expect_equal(iop:::set_coef.iord(k, coef(m))$theta, m$theta, tolerance = 1e-8)
})

test_that("insight and parameters read the fit", {
  skip_if_not_installed("insight")
  m <- iop(y ~ x1 + x2 | z1, mk(), inflate = "bottom")
  expect_setequal(insight::find_predictors(m, flatten = TRUE), c("x1", "x2", "z1"))
  expect_equal(insight::get_parameters(m)$Estimate, unname(coef(m)))
  skip_if_not_installed("parameters")
  p <- as.data.frame(parameters::model_parameters(m))
  expect_equal(p$Coefficient, unname(coef(m)), tolerance = 1e-8)
  expect_false(is.null(utils::getS3method('model_parameters', 'iord', envir = asNamespace('parameters'))))
  expect_equal(p$SE, unname(sqrt(diag(vcov(m)))), tolerance = 1e-8)
  ci <- confint(m)
  expect_equal(p$CI_low, unname(ci[, 1]), tolerance = 1e-6)
  expect_output(print(parameters::model_parameters(m)), "x1")
})
