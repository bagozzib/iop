## parallel_test / parallel = "auto", ame(), plot methods, predict(se.fit), the
## split-panel jackknife for fixed effects.

test_that("parallel_test and parallel = 'auto' detect a non-parallel term", {
  set.seed(51)
  n <- 2000; x1 <- rnorm(n); x2 <- pmin(pmax(rnorm(n), -2.5), 2.5)
  ## partial proportional-odds logit: x1 parallel, x2 category-specific (no crossing on the support)
  u <- runif(n)
  p1 <- plogis(-1.0 - 0.8 * x1 - 0.3 * x2); p2 <- plogis(1.0 - 0.8 * x1 - 1.0 * x2)   # P(y<=0), P(y<=1)
  y <- ifelse(u < p1, 0L, ifelse(u < p2, 1L, 2L))
  d <- data.frame(y, x1, x2)
  m <- ologit(y ~ x1 + x2, d)
  pt <- parallel_test(m)
  expect_s3_class(pt, "parallel_test")
  expect_equal(pt$term, c("x1", "x2", "all terms"))
  expect_lt(pt$p.value[pt$term == "x2"], 1e-4)
  expect_gt(pt$p.value[pt$term == "x1"], 1e3 * pt$p.value[pt$term == "x2"])   # x2 is the violator, by far
  expect_output(print(pt), "parallel-regression")
  ma <- ologit(y ~ x1 + x2, d, parallel = "auto")
  expect_true("x2" %in% ma$nonparallel_terms)
  expect_true(is.list(ma$autofit)); expect_true("x2" %in% ma$autofit$relaxed)
  expect_true(all(is.finite(sqrt(diag(vcov(ma))))))
  expect_equal(as.character(ma$call[[1]]), "ologit")
  expect_true(grepl("auto", deparse(ma$call)[1]))
  ## nothing to relax: auto returns the all-parallel fit
  set.seed(52); d0 <- riop(800, beta = c(0.8, -0.5), tau = c(-0.6, 0.4, 1.3))
  m0 <- oprobit(y ~ x1 + x2, d0, parallel = "auto")
  expect_length(m0$nonparallel_terms, 0)
  expect_equal(coef(m0), coef(oprobit(y ~ x1 + x2, d0)), tolerance = 1e-8)
})

test_that("ame: averages, contrasts, intervals, and consistency with first_difference", {
  skip_on_cran()
  set.seed(53)
  d <- riop(900, beta = c(0.8, -0.5), tau = c(-0.6, 0.7), gamma = c(0.3, 1), inflate = "bottom")
  d$b <- rbinom(nrow(d), 1, 0.5); d$g <- factor(sample(c("lo", "hi"), nrow(d), TRUE))
  m <- iop(y ~ x1 + x2 + b + g | z1 + b, d, inflate = "bottom")
  a <- ame(m)
  expect_s3_class(a, "iop_ame")
  expect_setequal(unique(a$variable), c("x1", "x2", "b", "g", "z1"))
  expect_equal(unique(a$contrast[a$variable == "b"]), "0 -> 1")
  expect_equal(unique(a$contrast[a$variable == "g"]), "hi -> lo")      # base level (alphabetical) first
  expect_equal(unique(a$contrast[a$variable == "x1"]), "dP/dx")
  ## category effects sum to zero within each contrast; regime effect only via z1/b
  for (v in unique(a$variable)) {
    s <- a[a$variable == v & a$component != "P(ordered regime)", ]
    expect_lt(abs(sum(s$estimate)), 1e-8)
  }
  expect_equal(a$estimate[a$variable == "x1" & a$component == "P(ordered regime)"], 0, tolerance = 1e-10)
  expect_true(all(is.finite(a$lower)))
  ## the 0->1 contrast equals first_difference(average = TRUE)
  fd <- first_difference(m, "b", 0, 1, average = TRUE, ci = "none")
  expect_equal(a$estimate[a$variable == "b"], fd$diff, tolerance = 1e-10)
  expect_output(print(a), "Average marginal effects")
  expect_error(ame(m, vars = "nope"), "not covariates")
  pdf(NULL); plot(a); plot(first_difference(m, "x1", -1, 1)); dev.off()
})

test_that("predict(se.fit = TRUE) returns delta-method SEs that match a manual jacobian", {
  skip_on_cran()
  set.seed(54)
  d <- riop(600, beta = c(0.8, -0.5), tau = c(-0.6, 0.7), gamma = c(0.3, 1), inflate = "bottom")
  m <- iop(y ~ x1 + x2 | z1, d, inflate = "bottom")
  p <- predict(m, d[1:4, ], se.fit = TRUE)
  expect_equal(dim(p$fit), c(4L, 3L)); expect_equal(dim(p$se.fit), c(4L, 3L))
  expect_true(all(p$se.fit > 0))
  r <- predict(m, d[1:4, ], type = "regime", se.fit = TRUE)
  expect_length(r$se.fit, 4L)
  expect_error(predict(m, type = "class", se.fit = TRUE), "probability types")
  ## manual: simulate parameters and compare the SE of P(y = 0) for row 1
  V <- vcov(m, "internal"); set.seed(1)
  draws <- MASS::mvrnorm(4000, m$theta, V)
  sims <- apply(draws, 1, function(th) iop:::.iord_probs(m, th, newdata = d[1, ])$prob[1, 1])
  expect_equal(unname(p$se.fit[1, 1]), sd(sims), tolerance = 0.15)
})

test_that("split-panel jackknife for fixed effects reduces the incidental-parameters bias", {
  skip_on_cran()
  set.seed(55)
  G <- 150; T <- 8; n <- G * T; unit <- rep(seq_len(G), each = T)
  alpha <- rnorm(G)[unit]; x1 <- rnorm(n) + 0.5 * alpha; x2 <- rnorm(n)
  y <- findInterval(0.8 * x1 - 0.5 * x2 + alpha + rnorm(n), c(-0.8, 0.6, 1.8))
  d <- data.frame(y, x1, x2, unit, t = rep(seq_len(T), G))
  ## T = 8 triggers the short-panel incidental-parameters warning by design
  m0 <- suppressWarnings(suppressMessages(oprobit(y ~ x1 + x2, d, fe = "unit")))
  mj <- suppressWarnings(suppressMessages(oprobit(y ~ x1 + x2, d, fe = "unit", fe_correction = "jackknife", time = "t")))
  expect_equal(mj$fe_correction, "jackknife")
  expect_equal(unname(mj$coefficients_uncorrected[c("x1", "x2")]), unname(coef(m0)[c("x1", "x2")]), tolerance = 1e-8)
  expect_lt(abs(coef(mj)[["x1"]] - 0.8), abs(coef(m0)[["x1"]] - 0.8))     # corrected closer to the truth
  expect_true(all(is.finite(sqrt(diag(vcov(mj))))))
  expect_true(all(abs(rowSums(fitted(mj)) - 1) < 1e-10))
  ## the half-panel fits are stored for inspection and reproduce the correction
  hc <- mj$jackknife$half_coefficients
  expect_equal(dim(hc), c(2L, length(setdiff(names(coef(mj)), names(coef(mj))[mj$fe_index]))))
  expect_equal(unname(coef(mj)[c("x1", "x2")]),
               unname(2 * mj$coefficients_uncorrected[c("x1", "x2")] - colMeans(hc[, c("x1", "x2")])), tolerance = 1e-10)
  expect_equal(length(mj$jackknife$half_logliks), 2L)
  expect_error(oprobit(y ~ x1 + x2, d, fe_correction = "jackknife"), "requires 'fe'")
})
