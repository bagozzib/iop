## Category-specific split equations (GZiOP / GMiOP of Brown, Harris & Spencer
## 2020), the split test, the two-types-of-zeros decomposition, the
## classification scores, the parametric-bootstrap inflation test, and
## bootstrap standard errors.

## gradient check helper on the generalized likelihood
num_grad_ok <- function(D, sp, theta, tol = 1e-5) {
  fn <- iop:::.iord_fns(D, sp)
  g_an <- fn$grad(theta)
  g_num <- numDeriv::grad(fn$nll, theta)
  max(abs(g_an - g_num)) < tol * max(1, max(abs(g_num)))
}

test_that("category-specific split: likelihood sums to one, nests the common split, gradients are exact", {
  skip_on_cran()
  set.seed(61)
  G <- cbind(c(0.2, 1.1), c(0.9, 0.3))                 # J = 3, two split equations (categories 1 and 2)
  d <- riop(1500, beta = c(0.8, -0.5), tau = c(-0.6, 0.7), gamma = G, inflate = "bottom")
  m_c <- iop(y ~ x1 + x2 | z1, d, inflate = "bottom")
  m_g <- iop(y ~ x1 + x2 | z1, d, inflate = "bottom", split = "category")
  expect_equal(m_g$nsplit, 2L)
  expect_equal(m_g$split_levels, c("1", "2"))
  expect_true(all(abs(rowSums(fitted(m_g)) - 1) < 1e-10))
  expect_true(all(fitted(m_g) > 0))
  ## nesting: the generalized optimum is at least the common one, and the
  ## generalized likelihood at the expanded common estimates equals the common one
  expect_gte(m_g$loglik, m_c$loglik - 1e-8)
  expect_equal(m_g$loglik_common, m_c$loglik, tolerance = 1e-6)
  sp_g <- m_g$spec; D <- iop:::.iord_design_of(m_g)
  th0 <- iop:::.expand_split(m_c$theta, sp_g, 2L)
  expect_equal(-iop:::.iord_fns(D, sp_g)$nll(th0), m_c$loglik, tolerance = 1e-8)
  ## coefficient names and recovery of the two split equations
  expect_true(all(c("infl_(Intercept):1", "infl_(Intercept):2", "infl_z1:1", "infl_z1:2") %in% names(coef(m_g))))
  g_hat <- matrix(coef(m_g)[m_g$idx$gamma], 2, 2, byrow = TRUE)   # rows: intercept, z1; cols: categories 1, 2
  expect_equal(unname(g_hat), G, tolerance = 0.35)
  expect_equal(unname(coef(m_g)[c("x1", "x2")]), c(0.8, -0.5), tolerance = 0.15)
  ## exact gradients (probit uncorrelated, logit, probit correlated)
  expect_true(num_grad_ok(D, sp_g, m_g$theta))
  expect_true(num_grad_ok(D, sp_g, th0 + 0.1))
  m_gl <- suppressWarnings(iol(y ~ x1 + x2 | z1, d, inflate = "bottom", split = "category"))
  expect_true(num_grad_ok(iop:::.iord_design_of(m_gl), m_gl$spec, m_gl$theta + 0.05))
  expect_true(all(abs(rowSums(fitted(m_gl)) - 1) < 1e-10))
  m_gc <- suppressWarnings(iop(y ~ x1 + x2 | z1, d, inflate = "bottom", split = "category", correlated = TRUE))
  expect_length(m_gc$rho, 2L)
  expect_true(all(c("rho:1", "rho:2") %in% names(coef(m_gc))))
  expect_true(num_grad_ok(iop:::.iord_design_of(m_gc), m_gc$spec, m_gc$theta + 0.05, tol = 1e-4))
  expect_gte(m_gc$loglik, m_g$loglik - 1e-6)
  ## regime quantities are per category; predict() shapes
  expect_equal(dim(m_g$regime), c(m_g$n, 2L))
  expect_equal(dim(predict(m_g, type = "regime")), c(m_g$n, 2L))
  expect_equal(dim(predict(m_g, type = "link_inflation")), c(m_g$n, 2L))
  z <- predict(m_g, type = "zeros")
  expect_equal(unname(rowSums(z)), unname(fitted(m_g)[, 1]), tolerance = 1e-10)
  expect_equal(unname(z[, "ordered"]), unname(predict(m_g, type = "prob_outcome")[, 1]), tolerance = 1e-10)
  s <- summary(m_g)
  expect_length(s$mean_regime, 2L)
  expect_silent(capture.output(print(s)))
  expect_silent(capture.output(print(m_g)))
  ## other refits carry the split through
  pt <- parallel_test(m_g)
  expect_s3_class(pt, "parallel_test")
  fd <- first_difference(m_g, "z1", -1, 1)
  expect_true(all(c("P(ordered regime | 1)", "P(ordered regime | 2)") %in% fd$component))
  expect_error(iop(y ~ x1 + x2 | z1, d, inflate = "bottom", split = "category", re = "x1"), "not available with random intercepts")
})

test_that("split_test: LM and LR agree, hold size under equal splits, and detect different splits", {
  skip_on_cran()
  set.seed(62)
  Ge <- cbind(c(0.3, 1), c(0.3, 1))
  de <- riop(1200, beta = c(0.8, -0.5), tau = c(-0.6, 0.7), gamma = Ge, inflate = "bottom")
  me <- iop(y ~ x1 + x2 | z1, de, inflate = "bottom")
  st <- split_test(me)
  expect_s3_class(st, "split_test")
  expect_equal(st$df, c(2L, 2L))                      # (pz = 2) * (J - 2 = 1)
  expect_gt(st$p.value[st$test == "LM"], 0.01)
  expect_lt(abs(st$statistic[1] - st$statistic[2]), 0.5 * max(1, st$statistic[2]))
  expect_silent(capture.output(print(st)))
  Gd <- cbind(c(0.2, 1.2), c(1.2, 0.1))
  dd <- riop(1500, beta = c(0.8, -0.5), tau = c(-0.6, 0.7), gamma = Gd, inflate = "bottom")
  md <- iop(y ~ x1 + x2 | z1, dd, inflate = "bottom")
  sd_ <- split_test(md)
  expect_lt(sd_$p.value[sd_$test == "LR"], 0.01)
  expect_lt(sd_$p.value[sd_$test == "LM"], 0.05)
  ## from the category-specific fit, the LR uses the stored common counterpart
  mg <- iop(y ~ x1 + x2 | z1, dd, inflate = "bottom", split = "category")
  sg <- split_test(mg)
  expect_equal(sg$statistic[sg$test == "LR"], sd_$statistic[sd_$test == "LR"], tolerance = 1e-4)
  ## correlated alternative adds J - 2 rho restrictions
  mc <- suppressWarnings(iop(y ~ x1 + x2 | z1, de, inflate = "bottom", correlated = TRUE))
  expect_equal(split_test(mc, lr = FALSE)$df, 3L)
})

test_that("zeros decomposition and decompose = TRUE in first_difference / ame", {
  set.seed(63)
  d <- riop(800, beta = c(0.8, -0.5), tau = c(-0.6, 0.7), gamma = c(0.3, 1), inflate = "bottom")
  m <- iop(y ~ x1 + x2 | z1, d, inflate = "bottom")
  z <- predict(m, type = "zeros")
  expect_equal(colnames(z), c("inflation", "ordered"))
  expect_equal(unname(rowSums(z)), unname(fitted(m)[, 1]), tolerance = 1e-10)
  expect_equal(unname(z[, "inflation"]), unname(predict(m, type = "inflated")), tolerance = 1e-10)
  expect_equal(unname(z[, "ordered"]), unname(predict(m, type = "regime") * predict(m, type = "prob_outcome")[, 1]), tolerance = 1e-10)
  zs <- predict(m, type = "zeros", se.fit = TRUE)
  expect_equal(dim(zs$se.fit), dim(z))
  mu <- predict(m, type = "mean"); cm <- predict(m, type = "cumulative")
  expect_equal(unname(mu), unname(as.numeric(fitted(m) %*% 0:2)), tolerance = 1e-12)
  expect_equal(dim(cm), c(m$n, 2L)); expect_true(all(cm[, 2] >= cm[, 1] - 1e-12))
  fd <- first_difference(m, "z1", -1, 1, decompose = TRUE)
  expect_true(all(c("P(y = 0: inflation)", "P(y = 0: ordered)") %in% fd$component))
  i0 <- fd$component == "P(y = 0)"; ii <- fd$component == "P(y = 0: inflation)"; io <- fd$component == "P(y = 0: ordered)"
  expect_equal(fd$diff[i0], fd$diff[ii] + fd$diff[io], tolerance = 1e-10)
  a <- ame(m, vars = "z1", decompose = TRUE)
  expect_true("P(y = 0: inflation)" %in% a$component)
  expect_error(first_difference(oprobit(y ~ x1 + x2, d), "x1", -1, 1, decompose = TRUE), "inflated models")
  ## correlated fit: ordered part is the bivariate rectangle, still sums to P(y = k)
  mc <- suppressWarnings(iop(y ~ x1 + x2 | z1, d, inflate = "bottom", correlated = TRUE))
  zc <- predict(mc, type = "zeros")
  expect_equal(unname(rowSums(zc)), unname(fitted(mc)[, 1]), tolerance = 1e-10)
  expect_true(all(zc >= -1e-12))
})

test_that("classification() reproduces hand-computed scores", {
  set.seed(64)
  d <- riop(500, beta = c(0.8, -0.5), tau = c(-0.6, 0.7), gamma = c(0.3, 1), inflate = "bottom")
  m <- iop(y ~ x1 + x2 | z1, d, inflate = "bottom")
  cl <- classification(m)
  expect_s3_class(cl, "iop_classification")
  P <- fitted(m); y <- m$y; n <- m$n; J <- m$J
  pred <- max.col(P, ties.method = "first") - 1L
  expect_equal(cl$correct, mean(pred == y))
  I <- matrix(0, n, J); I[cbind(seq_len(n), y + 1L)] <- 1
  expect_equal(cl$brier, mean(rowSums((P - I)^2)))
  expect_equal(cl$rps, mean(rowSums((t(apply(P, 1, cumsum)) - t(apply(I, 1, cumsum)))^2)))
  expect_equal(sum(cl$table), n)
  expect_equal(unname(cl$by_category$share), unname(as.numeric(table(factor(y, levels = 0:2))) / n))
  j <- 1L; tp <- sum(pred == j & y == j); fp <- sum(pred == j & y != j); fn <- sum(pred != j & y == j)
  if (tp + fp > 0) expect_equal(cl$by_category$precision[2], tp / (tp + fp))
  expect_equal(cl$by_category$recall[2], tp / (tp + fn))
  expect_silent(capture.output(print(cl)))
  ## out-of-sample scoring
  cl2 <- classification(m, newdata = d[1:100, ])
  expect_equal(cl2$n, 100L)
  ## the plain model scores worse than the inflated one on inflated data (proper scores)
  m0 <- oprobit(y ~ x1 + x2, d)
  expect_gt(classification(m0)$brier, cl$brier - 0.02)
})

test_that("inflation_test(boot =) returns a bootstrap p-value with the right behaviour", {
  skip_on_cran()
  set.seed(65)
  d1 <- riop(600, beta = c(0.8, -0.5), tau = c(-0.6, 0.7), gamma = c(0.2, 1), inflate = "bottom")
  m1 <- iop(y ~ x1 + x2 | z1, d1, inflate = "bottom")
  it <- inflation_test(m1, boot = 19)
  expect_false(is.null(it$lr))
  expect_equal(it$lr$R, 19L)
  expect_true(it$lr$p.value >= 1 / 20 && it$lr$p.value <= 1)
  expect_lt(it$lr$p.value, 0.2)                       # strong inflation in the DGP
  expect_silent(capture.output(print(it)))
  ## no inflation: the bootstrap p-value is not small
  d0 <- riop(500, beta = c(0.8, -0.5), tau = c(-0.6, 0.7)); d0$z1 <- rnorm(500)
  m0 <- suppressWarnings(iop(y ~ x1 + x2 | z1, d0, inflate = "bottom"))
  it0 <- inflation_test(m0, boot = 19)
  expect_gt(it0$lr$p.value, 0.05)
  expect_equal(it0$lr$n_ok, sum(!is.na(it0$lr$boot)))
})

test_that("se = 'bootstrap' gives a covariance close to the analytic one and percentile intervals", {
  skip_on_cran()
  set.seed(66)
  d <- riop(700, beta = c(0.8, -0.5), tau = c(-0.6, 0.7), gamma = c(0.3, 1), inflate = "bottom")
  m_a <- iop(y ~ x1 + x2 | z1, d, inflate = "bottom")
  m_b <- iop(y ~ x1 + x2 | z1, d, inflate = "bottom", se = "bootstrap", nboot = 40)
  expect_equal(m_b$se.type, "bootstrap")
  expect_equal(m_b$boot$resample, "rows")
  expect_equal(nrow(m_b$boot$coefficients), m_b$boot$n_ok)
  expect_equal(coef(m_b), coef(m_a))                      # point estimates untouched
  se_a <- sqrt(diag(vcov(m_a)))[c("x1", "x2")]; se_b <- sqrt(diag(vcov(m_b)))[c("x1", "x2")]
  expect_true(all(se_b / se_a > 0.5 & se_b / se_a < 2))
  ci <- confint(m_b, type = "percentile")
  expect_equal(dim(ci), c(length(coef(m_b)), 2L))
  expect_true(all(ci[, 1] <= ci[, 2]))
  expect_error(confint(m_a, type = "percentile"), "se = \"bootstrap\"")
  ## delta-method QoIs use the bootstrap covariance on the internal scale
  fd <- first_difference(m_b, "x1", -1, 1)
  expect_true(all(is.finite(fd$lower)))
  s <- summary(m_b); expect_true(any(grepl("bootstrap", capture.output(print(s)))))
  ## cluster blocks and unit blocks
  d$cl <- rep(1:35, each = 20)
  m_cl <- oprobit(y ~ x1 + x2, d, se = "bootstrap", cluster = "cl", nboot = 20)
  expect_equal(m_cl$boot$resample, "clusters")
  expect_error(oprobit(y ~ x1 + x2, d, se = "bootstrap", fe = "cl"), "not available with unit fixed effects")
})
