## first_difference(), vuong(), lr_test(), inflation_test(), compare_models(),
## simulate(), broom methods
setup_fits <- function() {
  set.seed(201)
  d <- riop(1500, beta = c(0.8, -0.5), tau = c(-0.5, 0.6, 1.4), gamma = c(0.4, 1.0), inflate = "bottom")
  d$g <- factor(sample(c("a", "b"), nrow(d), TRUE))
  list(d = d,
       m = iop(y ~ x1 + x2 + g | z1, data = d, inflate = "bottom"),
       op = oprobit(y ~ x1 + x2 + g, data = d))
}

test_that("first_difference honors stage, profile, averaging, and interval methods", {
  skip_on_cran()
  f <- setup_fits(); m <- f$m
  fd <- first_difference(m, "x1", from = -1, to = 1)
  expect_s3_class(fd, "iop_fd")
  expect_equal(nrow(fd), 5L)                              # 4 categories + regime
  expect_equal(fd$component[5], "P(ordered regime)")
  expect_equal(sum(fd$diff[1:4]), 0, tolerance = 1e-10)   # probabilities sum to one at both ends
  expect_equal(fd$diff[5], 0)                             # x1 is not in the inflation equation
  expect_true(all(fd$lower <= fd$diff & fd$diff <= fd$upper))
  expect_equal(unique(fd$method), "delta")
  ## positive beta on x1: raising x1 lowers the bottom category and raises the top
  expect_lt(fd$diff[1], 0); expect_gt(fd$diff[4], 0)
  fz <- first_difference(m, "z1", from = -1, to = 1, stage = "inflation")
  expect_gt(fz$diff[5], 0)                                # positive gamma raises P(ordered regime)
  expect_lt(fz$diff[1], 0)                                # hence fewer bottom-category outcomes
  fz_out <- first_difference(m, "z1", from = -1, to = 1, stage = "outcome")
  expect_true(all(abs(fz_out$diff) < 1e-10))              # z1 is absent from the outcome equation
  fa <- first_difference(m, "x1", from = -1, to = 1, average = TRUE)
  expect_true(isTRUE(attr(fa, "average")))
  expect_false(isTRUE(all.equal(fa$diff, fd$diff)))
  fs <- first_difference(m, "x1", from = -1, to = 1, ci = "sim", R = 300)
  expect_match(fs$method[1], "simulation")
  expect_true(all(abs(fs$lower - fd$lower) < 0.05))       # delta and simulation intervals agree roughly
  fg <- first_difference(m, "g", from = "a", to = "b")
  expect_equal(nrow(fg), 5L)
  nd <- f$d[3, ]
  fn <- first_difference(m, "x2", from = 0, to = 1, newdata = nd)
  expect_equal(nrow(fn), 5L)
  expect_error(first_difference(m, "x1", from = 0, to = 1, bogus = 2), "unused argument")
  expect_error(first_difference(m, "nope", from = 0, to = 1), "not a variable")
  expect_error(first_difference(f$op, "x1", from = 0, to = 1, stage = "outcome"), "only to inflated")
  fo <- first_difference(f$op, "x1", from = -1, to = 1)
  expect_equal(nrow(fo), 4L)
  expect_output(print(fd), "First differences")
})

test_that("vuong, inflation_test, lr_test, and compare_models behave", {
  f <- setup_fits()
  v <- vuong(f$m, f$op)
  expect_s3_class(v, "vuong"); expect_equal(nrow(v), 3L)
  expect_true(all(v$statistic > 0))                       # the inflated DGP favors the inflated model
  expect_lt(v$p_m1_better[1], 0.05)
  expect_output(print(v), "Vuong test")
  it <- inflation_test(f$m)
  expect_s3_class(it, "inflation_test")
  expect_equal(it$fit$logLik[2], f$op$loglik, tolerance = 1e-6)
  expect_output(print(it), "Inflation test")
  expect_error(inflation_test(f$op), "iop\\(\\) or iol\\(\\)")
  cm <- compare_models(op = f$op, ziop = f$m)
  expect_equal(cm$model, c("op", "ziop")); expect_lt(cm$AIC[2], cm$AIC[1])
  expect_error(lr_test(f$op, f$m), "not a standard nested test")
  mnp <- oprobit(y ~ x1 + x2 + g, data = f$d, parallel = ~ . - g)
  lt <- lr_test(f$op, mnp)
  expect_equal(lt$df, 2L); expect_true(lt$p.value >= 0 && lt$p.value <= 1)
  expect_output(print(lt), "Likelihood-ratio")
  expect_error(vuong(f$m, oprobit(y ~ x1, data = f$d[1:100, ])), "same observations")
})

test_that("simulate draws valid replicate responses and feeds DHARMa", {
  f <- setup_fits(); m <- f$m
  s <- simulate(m, nsim = 4, seed = 1)
  expect_equal(dim(s), c(m$n, 4L))
  expect_true(all(unlist(s) %in% 0:3))
  s2 <- simulate(m, nsim = 4, seed = 1)
  expect_equal(s, s2)                                     # seed reproducibility
  ## simulated category shares track fitted shares
  expect_equal(as.numeric(table(factor(s$sim_1, levels = 0:3))) / m$n, unname(colMeans(fitted(m))), tolerance = 0.05)
  skip_if_not_installed("DHARMa")
  ss <- simulate(m, nsim = 100)
  res <- DHARMa::createDHARMa(simulatedResponse = as.matrix(ss), observedResponse = m$y,
                              fittedPredictedResponse = as.numeric(fitted(m) %*% (0:3)), integerResponse = TRUE)
  expect_s3_class(res, "DHARMa")
})

test_that("broom methods and texreg extraction work", {
  skip_if_not_installed("broom")
  f <- setup_fits(); m <- f$m
  td <- broom::tidy(m, conf.int = TRUE)
  expect_true(all(c("term", "estimate", "std.error", "component", "conf.low") %in% names(td)))
  expect_equal(nrow(td), length(coef(m)))
  expect_setequal(unique(td$component), c("outcome", "cutpoint", "inflation"))
  gl <- broom::glance(m)
  expect_equal(gl$nobs, m$n); expect_equal(gl$inflate, "0")
  au <- broom::augment(m)
  expect_equal(nrow(au), m$n); expect_true(".regime" %in% names(au))
  skip_if_not_installed("texreg")
  tr <- texreg::extract(m)
  expect_s4_class(tr, "texreg")
  expect_true(any(grepl("^Inflation:", tr@coef.names)))
})
