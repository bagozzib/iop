## Unit fixed effects (dummies): recovery with long panels, no-variation drops,
## incidental-parameters warning, summary display, inflated models.
make_fe_panel <- function(G = 40, T = 25, seed = 1, gamma = NULL, inflate = NULL) {
  set.seed(seed)
  n <- G * T; unit <- rep(seq_len(G), each = T)
  alpha <- rnorm(G, 0, 1)[unit]
  x1 <- rnorm(n) + 0.5 * alpha                  # covariate correlated with the unit effect
  x2 <- rnorm(n)
  ystar <- 0.8 * x1 - 0.5 * x2 + alpha + rnorm(n)
  y <- findInterval(ystar, c(-0.8, 0.6, 1.8))
  d <- data.frame(y = y, x1 = x1, x2 = x2, unit = unit)
  if (!is.null(gamma)) {
    d$z1 <- rnorm(n)
    s <- as.integer(gamma[1] + gamma[2] * d$z1 + rnorm(n) > 0)
    d$y[s == 0L] <- 0L
  }
  d
}
## units whose response is constant at an extreme category (no finite fixed effect)
n_extreme_constant <- function(d) {
  sum(tapply(d$y, d$unit, function(v) length(unique(v)) == 1L && v[1] %in% range(d$y)))
}

test_that("unit fixed effects recover slopes with a long panel and mark dummies as a block", {
  d <- make_fe_panel()
  ndrop <- n_extreme_constant(d); G_eff <- 40L - ndrop
  m <- suppressMessages(oprobit(y ~ x1 + x2, d, fe = "unit"))
  expect_equal(m$fe, "unit")
  expect_equal(m$fe_dropped, ndrop)
  expect_equal(unname(coef(m)[c("x1", "x2")]), c(0.8, -0.5), tolerance = 0.15)
  expect_equal(length(m$fe_index), G_eff - 1L)          # G - 1 dummies
  s <- summary(m)
  expect_equal(sum(s$block == "fixed effect"), G_eff - 1L)
  out <- capture.output(print(s))
  expect_true(any(grepl(sprintf("Unit fixed effects by unit: %d dummies", G_eff - 1L), out)))
  ## pooled fit is biased by the omitted, correlated unit effect; FE is not
  m0 <- oprobit(y ~ x1 + x2, d)
  expect_gt(abs(coef(m0)[["x1"]] - 0.8), abs(coef(m)[["x1"]] - 0.8))
  skip_if_not_installed("broom")
  expect_true("fixed effect" %in% broom::tidy(m)$component)
})

test_that("units without identifying variation are dropped with a message; short panels warn", {
  d <- make_fe_panel(G = 30, T = 20, seed = 2)
  d$y[d$unit == 1] <- 0L; d$y[d$unit == 2] <- 3L; d$y[d$unit == 3] <- 1L   # 1, 2 dropped; 3 kept (interior)
  ndrop <- n_extreme_constant(d)
  expect_gte(ndrop, 2L)
  expect_message(m <- oprobit(y ~ x1 + x2, d, fe = "unit"), sprintf("%d of 30 units", ndrop))
  expect_equal(m$fe_dropped, ndrop)
  expect_equal(m$n, (30L - ndrop) * 20L)
  expect_equal(length(m$fe_units), 30L - ndrop)
  expect_false("unit1" %in% names(coef(m)) || "unit2" %in% names(coef(m)))
  d2 <- make_fe_panel(G = 60, T = 5, seed = 3)
  expect_warning(suppressMessages(oprobit(y ~ x1 + x2, d2, fe = "unit")), "incidental-parameters")
  expect_error(oprobit(y ~ x1 + x2, d, fe = "nope"), "must name a column")
  expect_error(oprobit(y ~ x1 + x2, d, fe = "unit", re = "unit"), "cannot name the same")
})

test_that("fixed effects work in inflated models, including the inflation equation", {
  skip_on_cran()
  d <- make_fe_panel(G = 40, T = 25, seed = 4, gamma = c(0.5, 1))
  m <- suppressMessages(iop(y ~ x1 + x2 | z1, d, inflate = "bottom", fe = "unit"))
  expect_equal(unname(coef(m)[c("x1", "x2")]), c(0.8, -0.5), tolerance = 0.2)
  expect_equal(unname(coef(m)[["infl_z1"]]), 1, tolerance = 0.3)
  expect_false(any(startsWith(names(coef(m))[m$idx$gamma], "infl_unit")))
  ## one unit's inflation dummy goes to the boundary (its zeros are all absorbed by
  ## the ordered stage): the fit must say so rather than report a finite SE
  m2 <- suppressWarnings(suppressMessages(iop(y ~ x1 + x2 | z1, d, inflate = "bottom", fe = "unit", fe_inflation = TRUE)))
  expect_true(any(startsWith(names(coef(m2))[m2$idx$gamma], "infl_unit")))
  expect_true(isTRUE(m2$boundary) || isTRUE(m2$ill_conditioned) || isTRUE(m2$se_na))
  ## the boundary dummy shows up as an NA standard error, a boundary flag, or (on
  ## some platforms' optimizer paths) a finite-but-huge standard error with the
  ## conditioning flag set -- any of these is the documented behaviour
  expect_true(any(is.na(summary(m2)$coefficients[m2$idx$gamma, 2])) || isTRUE(m2$boundary) || isTRUE(m2$ill_conditioned))
  expect_error(iop(y ~ x1 + x2 | z1, d, inflate = "bottom", fe_inflation = TRUE), "requires 'fe'")
  expect_error(suppressMessages(oprobit(y ~ x1 + x2, d, fe = "unit", parallel = ~ x1)), NA)   # dummies stay parallel
  m3 <- suppressWarnings(suppressMessages(oprobit(y ~ x1 + x2, d, fe = "unit", parallel = FALSE)))
  expect_false("unit" %in% m3$nonparallel_terms)
  ## predict() on user data where the unit column is still an integer
  nd <- d[1:10, ]; expect_true(is.numeric(nd$unit))
  p <- predict(m, nd)
  expect_equal(unname(p), unname(fitted(m)[1:10, ]), tolerance = 1e-10)
  nd$unit[1] <- 99999L                                   # an unseen unit -> NA prediction
  p2 <- predict(m, nd)
  expect_true(all(is.na(p2[1, ])) && !anyNA(p2[-1, ]))
})

test_that("covariates that do not vary within units are refused by name under fixed effects", {
  d <- make_fe_panel(G = 30, T = 20, seed = 5, gamma = c(0.5, 1))
  d$tiv <- rep(rnorm(30), each = 20)                     # unit-level covariate
  expect_error(suppressMessages(oprobit(y ~ x1 + x2 + tiv, d, fe = "unit")),
               "Covariate\\(s\\) tiv do not vary within the units of 'unit'")
  expect_error(suppressMessages(iop(y ~ x1 + x2 | z1 + tiv, d, inflate = "bottom", fe = "unit", fe_inflation = TRUE)),
               "Covariate\\(s\\) tiv do not vary within the units of 'unit'.*inflation-equation")
  ## the same covariate is fine without fe, with re, or in the inflation equation without fe_inflation
  expect_error(oprobit(y ~ x1 + x2 + tiv, d), NA)
  expect_error(suppressMessages(iop(y ~ x1 + x2 | z1 + tiv, d, inflate = "bottom", fe = "unit")), NA)
})
