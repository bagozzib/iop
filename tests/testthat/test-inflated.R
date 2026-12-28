## iop() / iol(): parameter recovery on known DGPs (every inflation position,
## with and without correlated errors), interface behavior, and predictions.

test_that("iop recovers a zero-inflated ordered probit DGP", {
  set.seed(101)
  d <- riop(2500, beta = c(0.8, -0.5), tau = c(-0.5, 0.6, 1.4), gamma = c(0.4, 1.0, -0.6), inflate = "bottom")
  m <- iop(y ~ x1 + x2 | z1 + z2, data = d, inflate = "bottom")
  expect_s3_class(m, "iop"); expect_s3_class(m, "iord")
  expect_true(m$converged)
  expect_equal(unname(coef(m)[c("x1", "x2")]), c(0.8, -0.5), tolerance = 0.12)
  expect_equal(unname(m$cutpoints), c(-0.5, 0.6, 1.4), tolerance = 0.15)
  expect_equal(unname(coef(m)[c("infl_(Intercept)", "infl_z1", "infl_z2")]), c(0.4, 1.0, -0.6), tolerance = 0.2)
  expect_equal(m$inflate, "0"); expect_equal(m$k, 0L)
  expect_true(all(is.finite(sqrt(diag(vcov(m))))))
  ## regime probabilities track the true regime
  s <- attr(d, "regime")
  expect_gt(mean(predict(m, type = "regime")[s == 1]), mean(predict(m, type = "regime")[s == 0]))
  ## posterior P(inflated | y = 0) lies in [0, 1] and is 0 off the inflated category
  post <- predict(m, type = "posterior")
  expect_true(all(post >= 0 & post <= 1)); expect_true(all(post[d$y != 0] == 0))
  expect_true(all(abs(rowSums(predict(m)) - 1) < 1e-10))
})

test_that("iop recovers middle- and top-inflated DGPs and iol a logit DGP", {
  skip_on_cran()
  set.seed(102)
  dm <- riop(2500, beta = c(0.7, -0.4), tau = c(-0.8, 0.8), gamma = c(0.5, 0.9), inflate = "middle")
  mm <- iop(y ~ x1 + x2 | z1, data = dm, inflate = "middle")
  expect_equal(mm$k, 1L)
  expect_equal(unname(coef(mm)[c("x1", "x2")]), c(0.7, -0.4), tolerance = 0.15)
  expect_equal(unname(coef(mm)[c("infl_(Intercept)", "infl_z1")]), c(0.5, 0.9), tolerance = 0.2)
  dt <- riop(2500, beta = c(0.7, -0.4), tau = c(-0.8, 0.3, 1.2), gamma = c(0.2, 1.1), inflate = "top")
  mt <- iop(y ~ x1 + x2 | z1, data = dt, inflate = "top")
  expect_equal(mt$k, 3L)
  expect_equal(unname(coef(mt)[c("x1", "x2")]), c(0.7, -0.4), tolerance = 0.15)
  expect_equal(unname(coef(mt)[c("infl_(Intercept)", "infl_z1")]), c(0.2, 1.1), tolerance = 0.2)
  dl <- riop(2500, beta = c(1.2, -0.7), tau = c(-1, 0.5, 2), gamma = c(0.6, 1.5), inflate = "bottom", link = "logit")
  ml <- iol(y ~ x1 + x2 | z1, data = dl, inflate = "bottom")
  expect_s3_class(ml, "iol")
  expect_equal(unname(coef(ml)[c("x1", "x2")]), c(1.2, -0.7), tolerance = 0.15)
  expect_equal(unname(coef(ml)[c("infl_(Intercept)", "infl_z1")]), c(0.6, 1.5), tolerance = 0.25)
  ## naming the category directly is equivalent to the keyword
  mt2 <- iop(y ~ x1 + x2 | z1, data = dt, inflate = 3)
  expect_equal(coef(mt2), coef(mt), tolerance = 1e-6)
})

test_that("iop with correlated errors recovers rho and nests the uncorrelated fit", {
  skip_on_cran()
  set.seed(103)
  d <- riop(4000, beta = c(0.8, -0.5), tau = c(-0.5, 0.7), gamma = c(0.3, 1.0), inflate = "bottom", rho = 0.5)
  mc <- iop(y ~ x1 + x2 | z1, data = d, inflate = "bottom", correlated = TRUE)
  expect_true(mc$correlated)
  expect_equal(mc$rho, 0.5, tolerance = 0.3)
  expect_equal(unname(coef(mc)[c("x1", "x2")]), c(0.8, -0.5), tolerance = 0.15)
  ci <- confint(mc)
  expect_true(ci["rho", 1] > -1 && ci["rho", 2] < 1)
  m0 <- iop(y ~ x1 + x2 | z1, data = d, inflate = "bottom")
  expect_gte(mc$loglik, m0$loglik - 1e-6)
  lt <- lr_test(m0, mc)
  expect_equal(lt$df, 1L)
  ## top-inflated correlated: the boundary conventions (G_J = Phi(a)) are exercised
  dt <- riop(3000, beta = c(0.7, -0.4), tau = c(-0.8, 0.3, 1.2), gamma = c(0.2, 1.1), inflate = "top", rho = -0.4)
  mt <- iop(y ~ x1 + x2 | z1, data = dt, inflate = "top", correlated = TRUE)
  expect_true(all(abs(rowSums(fitted(mt)) - 1) < 1e-10))
  expect_equal(unname(coef(mt)[c("x1", "x2")]), c(0.7, -0.4), tolerance = 0.2)
})

test_that("inflated-model interface: messages, errors, weights, cluster, parallel, offsets", {
  skip_on_cran()
  set.seed(104)
  d <- riop(800, beta = c(0.8, -0.5), tau = c(-0.5, 0.6, 1.4), gamma = c(0.4, 1.0), inflate = "bottom")
  d$w <- runif(nrow(d), 0.5, 2); d$cl <- rep(1:40, length.out = nrow(d))
  expect_error(iop(y ~ x1 + x2 | z1, data = d), "'inflate' is required")
  expect_message(iop(y ~ x1 + x2, data = d, inflate = "bottom"), "exclusion restriction")
  expect_error(iop(y ~ x1 + x2 | z1, data = d, inflate = "middle"), "odd number of categories")
  expect_error(iop(y ~ x1 + x2 | z1, data = d, inflate = "nope"), "must be")
  expect_error(iol(y ~ x1 + x2 | z1, data = d, inflate = "bottom", correlated = TRUE), "unused argument")
  expect_error(oprobit(y ~ x1 | z1, data = d), "only used by iop")
  mw <- iop(y ~ x1 + x2 | z1, data = d, inflate = "bottom", weights = "w", cluster = "cl")
  expect_equal(mw$se.type, "cluster"); expect_equal(mw$n_clusters, 40L)
  expect_true(all(is.finite(sqrt(diag(vcov(mw))))))
  mp <- iop(y ~ x1 + x2 | z1, data = d, inflate = "bottom", parallel = ~ x1)
  expect_equal(mp$nonparallel_terms, "x2")
  expect_true(any(grepl("^x2:", names(coef(mp)))))
  m0 <- iop(y ~ x1 + x2 | z1, data = d, inflate = "bottom")
  expect_gte(mp$loglik, m0$loglik - 1e-6)
  d$offz <- 0.5 * d$z1
  mo <- iop(y ~ x1 + x2 | z1, data = d, inflate = "bottom", offset_inflation = "offz")
  expect_equal(unname(coef(mo)[["infl_z1"]]), unname(coef(m0)[["infl_z1"]]) - 0.5, tolerance = 1e-3)
  ## summary prints every block; print works
  out <- capture.output(print(summary(m0)))
  expect_true(any(grepl("Inflation equation", out)) && any(grepl("Cutpoints", out)))
  expect_output(print(m0), "Inflated ordered probit")
  ## predictions on newdata with every type
  nd <- d[1:5, ]
  expect_equal(dim(predict(m0, nd)), c(5L, 4L))
  expect_length(predict(m0, nd, type = "inflated"), 5L)
  expect_equal(predict(m0, nd, type = "regime") + predict(m0, nd, type = "inflated"), rep(1, 5))
  expect_equal(predict(m0, nd, type = "posterior"), predict(m0, type = "posterior")[1:5])
  expect_s3_class(predict(m0, nd, type = "class"), "factor")
  expect_error(predict(m0, nd[, c("y", "x1")]), "missing required variable")
  expect_true(all(abs(rowSums(predict(m0, nd, type = "prob_outcome")) - 1) < 1e-10))
})

test_that("inflated fits are bounded below by the ordered baseline and flag boundary solutions", {
  set.seed(106)
  ## no inflation in the DGP: the MLE sits at the no-inflation limit; the fit
  ## must reach the baseline log-likelihood and say so
  d <- riop(800, beta = c(0.8, -0.5), tau = c(-0.5, 0.6, 1.4))
  d$z1 <- rnorm(nrow(d))
  op <- oprobit(y ~ x1 + x2, data = d)
  m <- suppressWarnings(iop(y ~ x1 + x2 | z1, data = d, inflate = "bottom"))
  expect_equal(m$loglik_uninflated, op$loglik, tolerance = 1e-6)
  expect_gte(m$loglik, op$loglik - 1e-6)
  expect_true(is.logical(m$boundary))
  it <- inflation_test(m)
  expect_equal(it$fit$logLik[2], op$loglik, tolerance = 1e-6)
  expect_lt(abs(it$vuong$statistic[1]), 2.5)              # no evidence of inflation
  ## a genuinely inflated DGP: well inside the parameter space
  d2 <- riop(1500, beta = c(0.8, -0.5), tau = c(-0.5, 0.6, 1.4), gamma = c(0.4, 1.0), inflate = "bottom")
  m2 <- iop(y ~ x1 + x2 | z1, data = d2, inflate = "bottom")
  expect_false(m2$boundary)
  expect_gt(m2$loglik, m2$loglik_uninflated + 5)
})

test_that("a factor response with labels works and inflate accepts a label", {
  set.seed(105)
  d <- riop(1200, beta = c(0.8, -0.5), tau = c(-0.5, 0.9), gamma = c(0.4, 1.0), inflate = "top",
            labels = c("none", "some", "max"))
  m <- iop(y ~ x1 + x2 | z1, data = d, inflate = "max")
  expect_equal(m$inflate, "max"); expect_equal(m$k, 2L)
  expect_equal(names(m$cutpoints), c("none|some", "some|max"))
  expect_equal(levels(predict(m, type = "class")), c("none", "some", "max"))
  m2 <- iop(y ~ x1 + x2 | z1, data = d, inflate = "top")
  expect_equal(coef(m), coef(m2))
  ## update() parenthesizes the right-hand side: y ~ (x1 + x2 | z1) must still split
  f3 <- update(y ~ x1 + x2, . ~ . | z1)
  m3 <- iop(f3, data = d, inflate = "top")
  expect_equal(coef(m3), coef(m2))
})
