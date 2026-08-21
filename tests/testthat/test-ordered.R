## oprobit()/ologit() against independent implementations: MASS::polr (probit and
## logistic), ordinal::clm, and VGAM::vglm for the non-parallel model.
make_ord <- function(n = 600, seed = 1) {
  set.seed(seed)
  x <- rnorm(n); z <- rbinom(n, 1, 0.5); g <- factor(sample(c("a", "b", "c"), n, TRUE))
  ystar <- 0.8 * x - 0.5 * z + 0.4 * (g == "b") + rnorm(n)
  y <- cut(ystar, c(-Inf, -0.7, 0.5, 1.4, Inf), labels = c("low", "mid", "high", "top"), ordered_result = TRUE)
  data.frame(y, x, z, g, w = runif(n, 0.5, 2))
}

test_that("oprobit matches MASS::polr(method = 'probit')", {
  d <- make_ord()
  m <- oprobit(y ~ x + z + g, data = d)
  p <- MASS::polr(y ~ x + z + g, data = d, method = "probit", Hess = TRUE)
  expect_equal(unname(coef(m)[1:4]), unname(coef(p)), tolerance = 1e-4)
  expect_equal(unname(m$cutpoints), unname(p$zeta), tolerance = 1e-4)
  expect_equal(m$loglik, as.numeric(logLik(p)), tolerance = 1e-7)
  expect_equal(names(m$cutpoints), names(p$zeta))
  se_m <- sqrt(diag(vcov(m)))[1:4]; se_p <- sqrt(diag(vcov(p)))[1:4]
  expect_equal(unname(se_m), unname(se_p), tolerance = 1e-3)
  expect_equal(unname(fitted(m)[1:5, ]), unname(fitted(p)[1:5, ]), tolerance = 1e-4)
  expect_equal(as.character(predict(m, type = "class")[1:20]), as.character(predict(p)[1:20]))
})

test_that("ologit matches MASS::polr(method = 'logistic') and ordinal::clm", {
  d <- make_ord(seed = 2)
  m <- ologit(y ~ x + z + g, data = d)
  p <- MASS::polr(y ~ x + z + g, data = d, method = "logistic")
  expect_equal(unname(coef(m)[1:4]), unname(coef(p)), tolerance = 1e-4)
  expect_equal(unname(m$cutpoints), unname(p$zeta), tolerance = 1e-4)
  expect_equal(m$loglik, as.numeric(logLik(p)), tolerance = 1e-7)
  skip_if_not_installed("ordinal")
  cl <- ordinal::clm(y ~ x + z + g, data = d, link = "logit")
  expect_equal(unname(coef(m)[1:4]), unname(coef(cl)[-(1:3)]), tolerance = 1e-4)
  expect_equal(unname(m$cutpoints), unname(coef(cl)[1:3]), tolerance = 1e-4)
  expect_equal(unname(sqrt(diag(vcov(m)))), unname(sqrt(diag(vcov(cl))))[c(4:7, 1:3)], tolerance = 1e-3)
})

test_that("weights and offsets are honored (vs polr with weights)", {
  d <- make_ord(seed = 3)
  m <- oprobit(y ~ x + z, data = d, weights = "w")
  p <- suppressWarnings(MASS::polr(y ~ x + z, data = d, weights = w, method = "probit"))
  expect_equal(unname(coef(m)[1:2]), unname(coef(p)), tolerance = 1e-4)
  expect_equal(m$loglik, as.numeric(logLik(p)), tolerance = 1e-6)
  # an offset equal to a covariate effect: coefficient on x should shrink by that amount
  d$off <- 0.5 * d$x
  mo <- oprobit(y ~ x + z, data = d, offset = "off")
  m0 <- oprobit(y ~ x + z, data = d)
  expect_equal(unname(coef(mo)[["x"]]), unname(coef(m0)[["x"]]) - 0.5, tolerance = 1e-4)
})

test_that("robust and cluster-robust standard errors run and differ from analytic", {
  d <- make_ord(seed = 4); d$cl <- rep(1:60, length.out = nrow(d))
  ma <- oprobit(y ~ x + z, data = d)
  mr <- oprobit(y ~ x + z, data = d, se = "robust")
  mc <- oprobit(y ~ x + z, data = d, cluster = "cl")
  expect_equal(mc$se.type, "cluster"); expect_equal(mc$n_clusters, 60L)
  expect_equal(coef(ma), coef(mr)); expect_equal(coef(ma), coef(mc))
  sa <- sqrt(diag(vcov(ma))); sr <- sqrt(diag(vcov(mr))); sc <- sqrt(diag(vcov(mc)))
  expect_true(all(is.finite(sr)) && all(is.finite(sc)))
  expect_false(isTRUE(all.equal(sa, sr, tolerance = 1e-6)))
  skip_if_not_installed("sandwich")
  ## robust SE vs sandwich::sandwich(polr) -- the same HC0 estimator from polr's scores
  p <- MASS::polr(y ~ x + z, data = d, method = "probit", Hess = TRUE)
  vs <- sandwich::sandwich(p)
  expect_equal(unname(sr[1:2]), unname(sqrt(diag(vs))[1:2]), tolerance = 1e-3)
  vcl <- sandwich::vcovCL(p, cluster = d$cl, type = "HC0", cadjust = FALSE)
  expect_equal(unname(sc[1:2]), unname(sqrt(diag(vcl))[1:2]), tolerance = 1e-3)
})

test_that("non-parallel (generalized ordered) fits match VGAM::vglm cumulative(parallel = FALSE)", {
  skip_if_not_installed("VGAM")
  d <- make_ord(seed = 5)
  m <- ologit(y ~ x + z, data = d, parallel = FALSE)
  v <- VGAM::vglm(y ~ x + z, family = VGAM::cumulative(parallel = FALSE), data = d)
  expect_equal(m$loglik, VGAM::logLik(v), tolerance = 1e-6)
  cv <- coef(v)                          # (Intercept):1..3, x:1..3, z:1..3 on P(Y<=j) = F(alpha_j + x'b_j)
  expect_equal(unname(m$cutpoints), unname(cv[grep("^\\(Intercept\\)", names(cv))]), tolerance = 1e-4)
  expect_equal(unname(coef(m)[grep("^x:", names(coef(m)))]), -unname(cv[grep("^x:", names(cv))]), tolerance = 1e-4)
  expect_equal(unname(coef(m)[grep("^z:", names(coef(m)))]), -unname(cv[grep("^z:", names(cv))]), tolerance = 1e-4)
  ## partial: hold x parallel, relax z ( ~ . - z  and  ~ x  are the same request)
  m1 <- ologit(y ~ x + z, data = d, parallel = ~ x)
  m2 <- ologit(y ~ x + z, data = d, parallel = ~ . - z)
  expect_equal(m1$loglik, m2$loglik, tolerance = 1e-8)
  expect_equal(m1$nonparallel_terms, "z")
  v2 <- VGAM::vglm(y ~ x + z, family = VGAM::cumulative(parallel = FALSE ~ z), data = d)
  expect_equal(m1$loglik, VGAM::logLik(v2), tolerance = 1e-6)
  expect_error(ologit(y ~ x + z, data = d, parallel = ~ q), "not in the outcome equation")
})

test_that("input validation and response handling", {
  d <- make_ord(seed = 6)
  expect_error(oprobit(y ~ x | z, data = d), "only used by iop")
  d2 <- d; d2$y2 <- as.integer(d2$y)                      # numeric response: sorted values define order
  m <- oprobit(y2 ~ x + z, data = d2)
  m0 <- oprobit(y ~ x + z, data = d)
  expect_equal(unname(coef(m)), unname(coef(m0)), tolerance = 1e-6)
  expect_equal(names(m$cutpoints), c("1|2", "2|3", "3|4"))
  d3 <- d; d3$yb <- factor(d3$y == "top")
  expect_error(oprobit(yb ~ x, data = d3), "at least 3")
  expect_error(oprobit(y ~ x, data = d, offset_inflation = 1), "unused argument")
})
