## Regression tests: weighted averaging
## in the quantities of interest, graded quasi-separation diagnostics surfaced
## in summary(), ill-conditioned information matrices, NA (not zero) standard
## errors, Hessian- vs OPG-based LM, update(), the same-rows guard of vuong(),
## bootstrap relabelling, and the bivariate-normal length-0 guard.

test_that("ame() and first_difference(average = TRUE) honour the fit's weights (weights == duplicated rows)", {
  set.seed(99)
  d <- riop(300, beta = c(0.7, -0.3), tau = c(-0.4, 0.6, 1.2))
  d$w <- sample(1:3, nrow(d), TRUE)
  d_dup <- d[rep(seq_len(nrow(d)), d$w), ]
  m_w <- oprobit(y ~ x1 + x2, d, weights = "w"); m_dup <- oprobit(y ~ x1 + x2, d_dup)
  expect_equal(coef(m_w), coef(m_dup), tolerance = 1e-6)
  fd_w <- first_difference(m_w, "x1", -1, 1, average = TRUE, ci = "none")
  fd_d <- first_difference(m_dup, "x1", -1, 1, average = TRUE, ci = "none")
  expect_equal(fd_w$diff, fd_d$diff, tolerance = 1e-6)
  a_w <- ame(m_w, vars = "x1", ci = "none"); a_d <- ame(m_dup, vars = "x1", ci = "none")
  expect_equal(a_w$estimate, a_d$estimate, tolerance = 1e-6)
  ## inflated model too, including the regime row and the decomposition
  d2 <- riop(400, beta = c(0.8, -0.5), tau = c(-0.6, 0.7), gamma = c(0.3, 1), inflate = "bottom")
  d2$w <- sample(1:3, 400, TRUE); d2_dup <- d2[rep(seq_len(400), d2$w), ]
  mi_w <- iop(y ~ x1 + x2 | z1, d2, inflate = "bottom", weights = "w"); mi_d <- iop(y ~ x1 + x2 | z1, d2_dup, inflate = "bottom")
  expect_equal(ame(mi_w, vars = "z1", ci = "none", decompose = TRUE)$estimate,
               ame(mi_d, vars = "z1", ci = "none", decompose = TRUE)$estimate, tolerance = 1e-5)
})

test_that("quasi-separated and near-separated splits are flagged programmatically and in summary()", {
  skip_on_cran()
  ## complete separation by a step in z1, several n
  for (n in c(500, 2000)) {
    set.seed(n); x1 <- rnorm(n); x2 <- rnorm(n); z1 <- rnorm(n)
    y <- findInterval(0.8 * x1 - 0.5 * x2 + rnorm(n), c(-0.6, 0.7)); y[z1 <= 0] <- 0L
    d <- data.frame(y, x1, x2, z1)
    m <- suppressWarnings(suppressMessages(iop(y ~ x1 + x2 | z1, d, inflate = "bottom")))
    expect_true(m$boundary)
    expect_true(any(grepl("quasi-separated|separates the sample perfectly", m$boundary_messages)))
    out <- capture.output(print(summary(m)))
    expect_true(any(grepl("WARNING: boundary fit", out)))
    expect_true(any(grepl("boundary fit", capture.output(print(m)))))
  }
  ## near-perfect proxy: caught through the degenerate standard errors
  set.seed(5); dd <- riop(300, beta = c(0.8, -0.5), tau = c(-0.6, 0.7), gamma = c(0.2, 1), inflate = "bottom")
  dd$z_perfect <- ifelse(attr(dd, "regime") == 1, rnorm(300, 8, 0.1), rnorm(300, -8, 0.1))
  m2 <- suppressWarnings(suppressMessages(iop(y ~ x1 + x2 | z_perfect, dd, inflate = "bottom")))
  expect_true(m2$boundary)
  ## legitimately sharp splits are NOT flagged
  data(bp)
  m3 <- suppressMessages(iop(violence ~ loggdppc + parliament + disaster | loggdppc + parliament, bp, inflate = "bottom"))
  expect_false(m3$boundary)
  set.seed(16); d6 <- riop(1500, beta = c(0.8, -0.5), tau = c(-0.6, 0.7), gamma = c(0.3, 6), inflate = "bottom")
  expect_false(iop(y ~ x1 + x2 | z1, d6, inflate = "bottom")$boundary)
})

test_that("ill-conditioned information matrices and non-positive variances are reported, never silently", {
  set.seed(3); n <- 800; x1 <- rnorm(n); x2 <- x1 + rnorm(n, sd = 1e-6)
  y <- findInterval(0.8 * x1 + rnorm(n), c(-0.5, 0.5)); d <- data.frame(y, x1, x2)
  w <- NULL
  m <- withCallingHandlers(oprobit(y ~ x1 + x2, d), warning = function(cnd) { w <<- c(w, conditionMessage(cnd)); invokeRestart("muffleWarning") })
  expect_true(m$ill_conditioned)
  expect_true(is.finite(m$hessian_rcond) && m$hessian_rcond < 1e-12)
  expect_true(any(grepl("nearly singular", w)))
  expect_true(any(grepl("nearly singular", capture.output(print(summary(m))))))
  ## a covariance with a non-positive diagonal gives NA standard errors in summary(), not zeros
  m$vcov[1, 1] <- -1e-10; m$se_na <- "x1"
  s <- summary(m)
  expect_true(is.na(s$coefficients["x1", "Std. Error"]))
  expect_true(any(grepl("reported as NA", capture.output(print(s)))))
})

test_that("split_test(information =) offers OPG (default) and Hessian forms; under the null both track the LR", {
  skip_on_cran()
  set.seed(62)
  d <- riop(1200, beta = c(0.8, -0.5), tau = c(-0.6, 0.7), gamma = c(0.3, 1), inflate = "bottom")
  m <- iop(y ~ x1 + x2 | z1, d, inflate = "bottom")
  so <- split_test(m); sh <- split_test(m, information = "hessian")
  expect_equal(attr(so, "information"), "opg"); expect_equal(attr(sh, "information"), "hessian")
  lr <- so$statistic[so$test == "LR"]
  expect_lt(abs(sh$statistic[sh$test == "LM"] - lr), 0.3 * max(1, lr))
  expect_true(any(grepl("outer product", capture.output(print(so)))))
  expect_true(any(grepl("observed", capture.output(print(sh)))))
  ## under a strong alternative the Hessian form is undefined (not positive definite) and says so
  data(bp)
  mb <- suppressMessages(iop(violence ~ loggdppc + parliament + disaster + major_oil + major_primary | loggdppc + parliament, bp, inflate = "bottom"))
  shb <- split_test(mb, information = "hessian", lr = FALSE)
  expect_true(is.na(shb$statistic[shb$test == "LM"]) || shb$statistic[shb$test == "LM"] >= 0)
  if (is.na(shb$statistic[1])) expect_true(grepl("not positive definite", attr(shb, "note")))
  sob <- split_test(mb, lr = FALSE)
  expect_gt(sob$statistic[1], 0)
})

test_that("update() works through the stored call; vuong()/lr_test() refuse different rows; print(inflation_test) nudges toward boot", {
  set.seed(7)
  d <- riop(500, beta = c(0.8, -0.5), tau = c(-0.6, 0.7), gamma = c(0.3, 1), inflate = "bottom")
  d$g <- rnorm(500)
  m <- iop(y ~ x1 + x2 | z1, d, inflate = "bottom")
  m2 <- update(m, . ~ . + g | .)
  expect_true("g" %in% names(coef(m2)) && !"infl_g" %in% names(coef(m2)))
  m2i <- update(m, . ~ . | . + g)
  expect_true("infl_g" %in% names(coef(m2i)) && !"g" %in% names(coef(m2i)))
  m2o <- update(m, . ~ . + g)             # one-part: outcome only, inflation kept
  expect_equal(names(coef(m2o)), names(coef(m2)))
  expect_true(is.call(update(m, . ~ . - x2 | ., evaluate = FALSE)))
  m3 <- update(m, data = d[1:300, ]); expect_equal(m3$n, 300L)
  ## same response values on different rows are not "the same observations"
  dA <- d[1:250, ]; dB <- d[251:500, ]; dB$y <- dA$y
  mA <- oprobit(y ~ x1, dA); mB <- oprobit(y ~ x1, dB)
  expect_error(vuong(mA, mB), "same observations")
  expect_error(lr_test(mA, mB), "same observations")
  it <- inflation_test(m)
  expect_true(any(grepl("boot = 199", capture.output(print(it)))))
})

test_that("bootstrap relabelling of duplicated units never collides with existing labels; bvn guards empty input", {
  set.seed(8)
  d <- riop(300, beta = c(0.8, -0.5), tau = c(-0.6, 0.7))
  d$u <- rep(c("7", "7#copy2", "8", "9", "10", "11"), each = 50)        # a label that looks like a relabel
  args <- list(data = d, re = "u", blocks = NULL)
  rs <- iop:::.iord_boot_resample(args, NULL)
  u_b <- rs$data$u
  ## each original unit's copies carry distinct labels, none equal to another original unit's label
  expect_true(all(table(u_b) %% 50 == 0))
  expect_equal(length(iop:::pbvn_cpp(numeric(0), 0.3, 0.5)), 0L)
  expect_equal(iop:::pbvn_cpp(0.3, 0.4, 0), pnorm(0.3) * pnorm(0.4))
})

test_that("an emptied inflated category (hurdle-type split) is flagged and its cutpoint SE is NA", {
  skip_on_cran()
  set.seed(81)
  ## every zero comes from the inflation process: the ordered-stage P(0) is ~1e-12
  db <- riop(1000, beta = c(0.8, -0.5), tau = c(-7, 0.5), gamma = c(0.3, 1), inflate = "bottom")
  mb <- suppressWarnings(iop(y ~ x1 + x2 | z1, db, inflate = "bottom"))
  expect_true(mb$boundary)
  expect_true(any(grepl("hurdle-type", mb$boundary_messages)))
  expect_true("0|1" %in% mb$se_na)
  expect_true(is.na(summary(mb)$coefficients["0|1", 2]))
  expect_true(is.na(confint(mb)["0|1", 1]))
  expect_false(is.na(summary(mb)$coefficients["x1", 2]))
  expect_true(any(grepl("boundary", capture.output(print(summary(mb))))))
  ## top-inflated counterpart
  dt <- riop(1000, beta = c(0.8, -0.5), tau = c(-0.5, 7), gamma = c(0.3, 1), inflate = "top")
  mt <- suppressWarnings(iop(y ~ x1 + x2 | z1, dt, inflate = "top"))
  expect_true(any(grepl("hurdle-type", mt$boundary_messages)))
  expect_true("1|2" %in% mt$se_na)
  ## a genuine inflated fit is not flagged
  dg <- riop(1000, beta = c(0.8, -0.5), tau = c(-0.6, 0.7), gamma = c(0.3, 1), inflate = "bottom")
  mg <- iop(y ~ x1 + x2 | z1, dg, inflate = "bottom")
  expect_false(any(grepl("hurdle-type", mg$boundary_messages)))
  expect_length(mg$se_na, 0L)
  ## flat_hessian is computed for every fit
  expect_true(is.logical(mg$flat_hessian) && !mg$flat_hessian)
})

## ----

test_that("standard errors, the condition number, and split_test do not depend on covariate units", {
  skip_on_cran()
  set.seed(91)
  d <- riop(1500, beta = c(0.8, -0.5), tau = c(-0.6, 0.7), gamma = c(0.3, 1), inflate = "bottom")
  d$x1b <- d$x1 * 1e4; d$z1b <- d$z1 * 1e-4
  m0 <- iop(y ~ x1 + x2 | z1, d, inflate = "bottom")
  m1 <- iop(y ~ x1b + x2 | z1b, d, inflate = "bottom")
  expect_equal(m0$loglik, m1$loglik, tolerance = 1e-8)
  expect_equal(unname(coef(m1)["x1b"]) * 1e4, unname(coef(m0)["x1"]), tolerance = 1e-6)
  expect_equal(unname(coef(m1)["infl_z1b"]) * 1e-4, unname(coef(m0)["infl_z1"]), tolerance = 1e-6)
  s0 <- summary(m0)$coefficients; s1 <- summary(m1)$coefficients
  expect_length(m1$se_na, 0L)
  expect_equal(unname(s1["x1b", 2]) * 1e4, unname(s0["x1", 2]), tolerance = 1e-5)
  expect_equal(unname(s1["infl_z1b", 2]) * 1e-4, unname(s0["infl_z1", 2]), tolerance = 1e-5)
  expect_equal(unname(s1["x2", 2]), unname(s0["x2", 2]), tolerance = 1e-5)
  expect_equal(m0$hessian_rcond, m1$hessian_rcond, tolerance = 1e-6)
  expect_false(m1$ill_conditioned)
  ## robust and cluster sandwiches transform the same way
  r0 <- iop(y ~ x1 + x2 | z1, d, inflate = "bottom", se = "robust"); r1 <- iop(y ~ x1b + x2 | z1b, d, inflate = "bottom", se = "robust")
  expect_equal(unname(sqrt(diag(vcov(r1)))["x1b"]) * 1e4, unname(sqrt(diag(vcov(r0)))["x1"]), tolerance = 1e-5)
  ## split_test: both information forms invariant
  for (inf in c("opg", "hessian")) {
    t0 <- split_test(m0, lr = FALSE, information = inf); t1 <- split_test(m1, lr = FALSE, information = inf)
    expect_equal(t0$statistic[1], t1$statistic[1], tolerance = 1e-5)
    expect_false(is.na(t1$statistic[1]))
  }
  ## plain ordered probit on bp with log GDP in thousandths
  data(bp); bp$g1000 <- bp$loggdppc * 1000
  a <- oprobit(violence ~ loggdppc + parliament, bp); b <- oprobit(violence ~ g1000 + parliament, bp)
  expect_equal(unname(summary(b)$coefficients["g1000", 2]) * 1000, unname(summary(a)$coefficients["loggdppc", 2]), tolerance = 1e-6)
})

test_that("update() refuses malformed formula. arguments; estimators refuse two bars", {
  set.seed(92)
  d <- riop(400, beta = c(0.8, -0.5), tau = c(-0.6, 0.7), gamma = c(0.3, 1), inflate = "bottom")
  m <- iop(y ~ x1 + x2 | z1, d, inflate = "bottom")
  expect_error(update(m, . ~ . | . | x2, evaluate = FALSE), "at most one")
  mo <- oprobit(y ~ x1 + x2, d)
  expect_error(update(mo, . ~ . | z1, evaluate = FALSE), "no inflation equation")
  expect_error(iop(y ~ x1 | z1 | x2, d, inflate = "bottom"), "at most one")
})

test_that("a quasi-separated outcome equation is flagged", {
  set.seed(93)
  n <- 400
  x1 <- rnorm(n); x2 <- rnorm(n)
  y <- ifelse(x1 < -0.5, 0L, ifelse(x1 > 0.5, 2L, 1L))          # x1 classifies the extremes perfectly
  d <- data.frame(y = y, x1 = x1, x2 = x2)
  m <- suppressWarnings(oprobit(y ~ x1 + x2, d))
  expect_true(m$boundary)
  expect_true(any(grepl("outcome equation is quasi-separated", m$boundary_messages)))
  expect_true(any(grepl("x1", m$boundary_messages)))
  ## a legitimately strong but finite effect is not flagged
  dg <- riop(1000, beta = c(2, -0.5), tau = c(-0.6, 0.7), gamma = c(0.3, 1), inflate = "bottom")
  mg <- iop(y ~ x1 + x2 | z1, dg, inflate = "bottom")
  expect_false(any(grepl("outcome equation", mg$boundary_messages)))
})

test_that("the low-level C++ entry points refuse a parameter vector of the wrong length", {
  set.seed(94)
  d <- riop(200, beta = c(0.8, -0.5), tau = c(-0.6, 0.7), gamma = c(0.3, 1), inflate = "bottom")
  m <- iop(y ~ x1 + x2 | z1, d, inflate = "bottom")
  args <- list(m$Xp, m$Xnp, m$Z, m$y, m$weights, m$offset, m$offset_inflation, m$J,
               if (m$link == "probit") 0L else 1L, m$k, m$correlated, m$tau_incr, 1L)
  expect_error(do.call(iop:::iord_nll_cpp, c(list(m$theta[-1]), args)), "expected")
  expect_error(do.call(iop:::iord_grad_cpp, c(list(c(m$theta, 0)), args)), "expected")
  expect_error(do.call(iop:::iord_scores_cpp, c(list(m$theta[-1]), args)), "expected")
})

## ----

test_that("a covariate whose name starts with the fe variable's name is not mistaken for a dummy", {
  set.seed(101)
  G <- 30; Tn <- 20; n <- G * Tn
  unit <- rep(seq_len(G), each = Tn)
  x1 <- rnorm(n); unitprice <- rnorm(n)
  y <- ifelse(unitprice < -0.5, 0L, ifelse(unitprice > 0.5, 2L, 1L))   # unitprice separates the outcome perfectly
  d <- data.frame(y, x1, unitprice, unit)
  m <- suppressWarnings(suppressMessages(oprobit(y ~ x1 + unitprice, d, fe = "unit")))
  expect_false("unitprice" %in% names(coef(m))[m$fe_index])
  expect_equal(length(m$fe_index), length(m$fe_units) - 1L)
  expect_true(m$boundary)
  expect_true(any(grepl("unitprice", m$boundary_messages)))
  expect_true(any(grepl("unitprice", capture.output(print(m)))))
  expect_equal(unname(summary(m)$block[names(coef(m)) == "unitprice"]), "outcome")
  ## the same data with a non-colliding fe name is flagged the same way
  d$g <- d$unit
  m2 <- suppressWarnings(suppressMessages(oprobit(y ~ x1 + unitprice, d, fe = "g")))
  expect_true(m2$boundary)
  expect_true(any(grepl("unitprice", m2$boundary_messages)))
  expect_equal(length(m2$fe_index), length(m$fe_index))
})

test_that("glance() and the texreg extract carry the fit-quality flags", {
  set.seed(102)
  d <- riop(500, beta = c(0.8, -0.5), tau = c(-0.6, 0.7), gamma = c(0.3, 1), inflate = "bottom")
  m <- iop(y ~ x1 + x2 | z1, d, inflate = "bottom")
  g <- broom::glance(m)
  expect_true(all(c("converged", "boundary", "ill_conditioned") %in% names(g)))
  expect_true(g$converged); expect_false(g$boundary); expect_false(g$ill_conditioned)
  skip_if_not_installed("texreg")
  tr <- iop:::.extract_iord(m)
  expect_true(all(c("Converged", "Boundary/ill-conditioned") %in% tr@gof.names))
  expect_equal(tr@gof[tr@gof.names == "Boundary/ill-conditioned"], 0)
})

test_that("covariates measured in billionths are standardized like any other", {
  set.seed(103)
  d <- riop(1200, beta = c(0.8, -0.5), tau = c(-0.6, 0.7), gamma = c(0.3, 1), inflate = "bottom")
  d$x1s <- d$x1 * 1e-9; d$x2b <- d$x2 * 1e9
  m0 <- iop(y ~ x1 + x2 | z1, d, inflate = "bottom")
  m1 <- iop(y ~ x1s + x2b | z1, d, inflate = "bottom")
  expect_true(m1$converged); expect_false(m1$ill_conditioned)
  expect_equal(m0$loglik, m1$loglik, tolerance = 1e-8)
  expect_equal(unname(summary(m1)$coefficients["x1s", 2]) * 1e-9, unname(summary(m0)$coefficients["x1", 2]), tolerance = 1e-5)
  expect_equal(unname(summary(m1)$coefficients["x2b", 2]) * 1e9, unname(summary(m0)$coefficients["x2", 2]), tolerance = 1e-5)
})

test_that("name collisions with the fe variable are handled in the inflation equation and by the jackknife", {
  skip_on_cran()
  set.seed(104)
  G <- 40; Tn <- 15; n <- G * Tn
  unit <- rep(seq_len(G), each = Tn); alpha <- rnorm(G)
  unit_income <- rnorm(n); x1 <- rnorm(n); unit_share <- rnorm(n)
  ystar <- 0.8 * x1 + 0.4 * unit_income + alpha[unit] + rnorm(n)
  y <- findInterval(ystar, c(-0.8, 0.8))
  s <- rbinom(n, 1, pnorm(0.5 + unit_share))                   # inflation process
  y[s == 0] <- 0L
  d <- data.frame(y, x1, unit_income, unit_share, unit, t = rep(seq_len(Tn), G))
  ## fe_inflation = TRUE with colliding names on both sides
  m <- suppressWarnings(suppressMessages(iop(y ~ x1 + unit_income | unit_share, d, inflate = "bottom", fe = "unit", fe_inflation = TRUE)))
  fe_names <- names(coef(m))[m$fe_index]
  expect_false(any(c("unit_income", "infl_unit_share") %in% fe_names))
  expect_true(all(grepl("^unit[0-9]+$|^infl_unit[0-9]+$", fe_names)))
  expect_equal(unname(summary(m)$block[names(coef(m)) == "unit_income"]), "outcome")
  expect_equal(unname(summary(m)$block[names(coef(m)) == "infl_unit_share"]), "inflation")
  ## the jackknife corrects the colliding covariate like any other common parameter
  mj <- suppressWarnings(suppressMessages(oprobit(y ~ x1 + unit_income, d, fe = "unit", fe_correction = "jackknife", time = "t")))
  expect_true("unit_income" %in% colnames(mj$jackknife$half_coefficients))
  expect_false("unit_income" %in% names(coef(mj))[mj$fe_index])
  expect_false(isTRUE(all.equal(coef(mj)[["unit_income"]], mj$coefficients_uncorrected[["unit_income"]])))
})

## ----

test_that("fe_units reflects the estimation rows when a unit disappears through missing covariates", {
  set.seed(105)
  G <- 12; Tn <- 20; n <- G * Tn
  unit <- rep(seq_len(G), each = Tn); alpha <- rnorm(G)
  x1 <- rnorm(n); x2 <- rnorm(n)
  y <- findInterval(0.8 * x1 - 0.5 * x2 + alpha[unit] + rnorm(n), c(-0.8, 0.8))
  d <- data.frame(y, x1, x2, unit)
  d$x2[d$unit == 5] <- NA                                     # unit 5 has no complete rows
  m <- suppressMessages(oprobit(y ~ x1 + x2, d, fe = "unit"))
  expect_false("5" %in% m$fe_units)
  expect_equal(length(m$fe_units), 11L)
  expect_equal(length(m$fe_index), length(m$fe_units) - 1L)
  expect_equal(m$n, 220L)
})

test_that("the remaining low-level C++ entry points refuse a parameter vector of the wrong length", {
  set.seed(106)
  d <- riop(300, beta = c(0.8, -0.5), tau = c(-0.6, 0.7), gamma = c(0.3, 1), inflate = "bottom")
  d$unit <- rep(1:15, each = 20)
  m <- iop(y ~ x1 + x2 | z1, d, inflate = "bottom")
  pargs <- list(m$Xp, m$Xnp, m$Z, m$offset, m$offset_inflation, m$J, 0L, m$k, m$correlated, m$tau_incr, 1L)
  expect_error(do.call(iop:::iord_probs_cpp, c(list(m$theta[-1]), pargs)), "expected")
  mr <- suppressWarnings(iop(y ~ x1 + x2 | z1, d, inflate = "bottom", re = "unit", nAGQ = 5))
  rargs <- list(mr$Xp, mr$Xnp, mr$Z, mr$y, mr$weights, mr$offset, mr$offset_inflation, mr$J, 0L, mr$k, mr$correlated,
                mr$tau_incr, 1L, mr$unit_index, mr$n_units, mr$spec$re_infl, mr$gh$x, mr$gh$w)
  expect_error(do.call(iop:::iord_re_nll_cpp, c(list(mr$theta[-1]), rargs)), "expected")
  expect_error(do.call(iop:::iord_re_grad_cpp, c(list(c(mr$theta, 0)), rargs)), "expected")
  expect_error(do.call(iop:::iord_re_scores_cpp, c(list(mr$theta[-1]), rargs)), "expected")
  prargs <- list(mr$Xp, mr$Xnp, mr$Z, mr$offset, mr$offset_inflation, mr$J, 0L, mr$k, mr$correlated, mr$tau_incr, 1L,
                 mr$spec$re_infl, mr$gh$x, mr$gh$w)
  expect_error(do.call(iop:::iord_re_probs_cpp, c(list(mr$theta[-1]), prargs)), "expected")
})

test_that("the cross-field vignette examples fit cleanly", {
  skip_on_cran()
  skip_if_not_installed("AER")
  data("Affairs", package = "AER"); data("NMES1988", package = "AER")
  ma <- iop(affairs ~ age + yearsmarried + religiousness + rating | gender + children, data = Affairs, inflate = "bottom")
  expect_true(ma$converged); expect_false(ma$boundary); expect_false(ma$ill_conditioned)
  expect_equal(ma$levels, c("0", "1", "2", "3", "7", "12"))
  z <- predict(ma, type = "zeros")
  expect_equal(unname(rowSums(z)), unname(fitted(ma)[, "0"]), tolerance = 1e-10)
  it <- inflation_test(ma); expect_s3_class(it, "inflation_test")
  mn <- iop(health ~ age + gender + married + chronic + adl + income + insurance | school + age, data = NMES1988, inflate = "middle")
  expect_true(mn$converged); expect_false(mn$boundary); expect_false(mn$ill_conditioned)
  expect_equal(mn$inflate, "average")
  a <- ame(mn, vars = c("chronic", "insurance")); expect_true(all(is.finite(a$estimate)))
})

## ----

test_that("vuong() and inflation_test() are frequency-weight consistent", {
  set.seed(201)
  d <- riop(200, beta = c(0.8, -0.5), tau = c(-0.6, 0.7), gamma = c(0.3, 1), inflate = "bottom")
  w <- sample(1:3, 200, TRUE)
  dd <- d[rep(seq_len(200), w), ]
  m1w <- iop(y ~ x1 + x2 | z1, d, inflate = "bottom", weights = w); m0w <- oprobit(y ~ x1 + x2, d, weights = w)
  m1d <- iop(y ~ x1 + x2 | z1, dd, inflate = "bottom");             m0d <- oprobit(y ~ x1 + x2, dd)
  vw <- vuong(m1w, m0w); vd <- vuong(m1d, m0d)
  expect_equal(vw$statistic, vd$statistic, tolerance = 1e-6)
  iw <- inflation_test(m1w); id <- inflation_test(m1d)
  expect_equal(iw$vuong$statistic, id$vuong$statistic, tolerance = 1e-6)
  expect_equal(iw$fit$BIC, id$fit$BIC, tolerance = 1e-6)
  expect_equal(summary(m1w)$bic, summary(m1d)$bic, tolerance = 1e-6)
  expect_equal(broom::glance(m1w)$BIC, broom::glance(m1d)$BIC, tolerance = 1e-6)
  ## the weighted confusion table sums to the weight total and agrees with the weighted accuracy
  cl <- classification(m1w)
  expect_equal(sum(cl$table), sum(w))
  expect_equal(sum(diag(cl$table)) / sum(cl$table), cl$correct, tolerance = 1e-12)
  expect_equal(unname(cl$table), unname(classification(m1d)$table))
})

test_that("a subnormal cell probability does not poison the gradient", {
  set.seed(202)
  d <- riop(300, beta = c(0.8, -0.5), tau = c(-0.6, 0.7), gamma = c(0.3, 1), inflate = "bottom")
  m <- oprobit(y ~ x1 + x2, d)
  off <- rep(0, 300); off[1] <- 38                         # pushes one observation into the subnormal zone
  D <- list(Xp = m$Xp, Xnp = m$Xnp, Z = m$Z, y = m$y, w = m$weights, offx = off, offz = m$offset_inflation)
  fn <- iop:::.iord_fns(D, m$spec)
  g <- fn$grad(m$theta)
  expect_true(all(is.finite(g)))
  expect_true(is.finite(fn$nll(m$theta)))
  ## random intercept, large unit variance, many nodes: finite gradient at the outer nodes
  G <- 40; Tn <- 8; unit <- rep(seq_len(G), each = Tn)
  alpha <- rnorm(G, sd = 4); x <- rnorm(G * Tn)
  dd <- data.frame(y = findInterval(0.8 * x + alpha[unit] + rnorm(G * Tn), c(-1, 1)), x, unit)
  mr <- suppressWarnings(oprobit(y ~ x, dd, re = "unit", nAGQ = 9))
  th <- mr$theta; th[length(th)] <- log(12)                # sigma_u = 12 at nAGQ = 51
  sp <- mr$spec
  gh <- iop:::.gh_nodes(51L)
  args <- list(mr$Xp, mr$Xnp, mr$Z, mr$y, mr$weights, mr$offset, mr$offset_inflation, mr$J, 0L, mr$k, mr$correlated,
               mr$tau_incr, 1L, mr$unit_index, mr$n_units, sp$re_infl, gh$x, gh$w)
  gr <- do.call(iop:::iord_re_grad_cpp, c(list(th), args))
  expect_true(all(is.finite(gr)))
})

test_that("character responses are refused with the alphabetical order named; print shows the level order", {
  set.seed(203)
  d <- riop(300, beta = c(0.8, -0.5), tau = c(-0.6, 0.7), gamma = c(0.3, 1), inflate = "bottom")
  d$ychar <- c("low", "medium", "high")[d$y + 1L]
  expect_error(oprobit(ychar ~ x1 + x2, d), "high < low < medium")
  d$yf <- factor(d$ychar, levels = c("low", "medium", "high"))
  m <- oprobit(yf ~ x1 + x2, d)
  expect_equal(m$levels, c("low", "medium", "high"))
  expect_true(any(grepl("low < medium < high", capture.output(print(m)))))
  expect_true(any(grepl("low < medium < high", capture.output(print(summary(m))))))
})

test_that("predict() gives NA rows for an all-NA logical column and no-complete-case data errors clearly", {
  set.seed(204)
  d <- riop(300, beta = c(0.8, -0.5), tau = c(-0.6, 0.7), gamma = c(0.3, 1), inflate = "bottom")
  d$g <- factor(sample(c("a", "b"), 300, TRUE))
  m <- iop(y ~ x1 + g | z1, d, inflate = "bottom")
  p <- predict(m, newdata = data.frame(x1 = NA, g = "a", z1 = 0))     # logical NA
  expect_equal(dim(p), c(1L, 3L)); expect_true(all(is.na(p)))
  p2 <- predict(m, newdata = data.frame(x1 = 0, g = NA, z1 = 0))     # all-NA factor column
  expect_true(all(is.na(p2)))
  p3 <- predict(m, newdata = data.frame(x1 = c(NA, 0.5), g = c("a", "b"), z1 = c(0, 1)))
  expect_true(all(is.na(p3[1, ])) && all(is.finite(p3[2, ])))
  d$x1 <- NA_real_
  expect_error(iop(y ~ x1 + g | z1, d, inflate = "bottom"), "No complete cases")
})

test_that("max_grad is reported in standardized units", {
  set.seed(205)
  d <- riop(600, beta = c(0.8, -0.5), tau = c(-0.6, 0.7), gamma = c(0.3, 1), inflate = "bottom")
  d$x1b <- d$x1 * 1e6
  m0 <- oprobit(y ~ x1 + x2, d); m1 <- oprobit(y ~ x1b + x2, d)
  expect_lt(m1$max_grad, 1e-3)
  expect_lt(abs(log10(m1$max_grad + 1e-12) - log10(m0$max_grad + 1e-12)), 3)
})

test_that("prob_outcome conditions on the ordered regime with correlated errors", {
  skip_on_cran()
  skip_if_not_installed("mvtnorm")
  set.seed(21); d <- riop(1500, beta = c(0.8, -0.5), tau = c(-0.6, 0.7), gamma = c(0.3, 1), inflate = "bottom", rho = -0.6)
  m <- iop(y ~ x1 + x2 | z1, d, inflate = "bottom", correlated = TRUE)
  P <- predict(m, type = "prob_outcome"); q <- predict(m, type = "regime")
  expect_equal(rowSums(P), rep(1, nrow(d)), tolerance = 1e-8, ignore_attr = TRUE)
  expect_equal(P[, 2:3] * q, predict(m)[, 2:3], tolerance = 1e-10, ignore_attr = TRUE)
  a <- predict(m, type = "link_inflation")[1]; b <- m$cutpoints[1] - predict(m, type = "link")[1]
  S <- matrix(c(1, -m$rho, -m$rho, 1), 2)
  expect_equal(P[1, 1], mvtnorm::pmvnorm(upper = c(a, b), corr = S)[1] / pnorm(a), tolerance = 1e-5, ignore_attr = TRUE)
  expect_true(all(is.finite(predict(m, d[1:3, ], type = "prob_outcome", se.fit = TRUE)$se.fit)))
})

test_that("delta-method standard errors do not depend on the covariates' units", {
  set.seed(22); d <- riop(600, beta = c(0.8, -0.5), tau = c(-0.6, 0.7), gamma = c(0.3, 1), inflate = "bottom")
  d$big <- 1e6 * d$x1
  m1 <- oprobit(y ~ x1 + x2, d); m2 <- oprobit(y ~ big + x2, d); w <- function(a) a$upper - a$lower
  expect_equal(1e6 * w(ame(m2, "big")), w(ame(m1, "x1")), tolerance = 1e-4)
  expect_equal(w(first_difference(m2, "big", 0, 1e6)), w(first_difference(m1, "x1", 0, 1)), tolerance = 1e-4)
  expect_equal(predict(m2, d[1:5, ], se.fit = TRUE)$se.fit, predict(m1, d[1:5, ], se.fit = TRUE)$se.fit, tolerance = 1e-4)
})

test_that("new data may contain only some levels of a character, factor() or ordered term", {
  skip_on_cran()
  set.seed(23); d <- riop(600, beta = c(0.8, -0.5), tau = c(-0.6, 0.7), gamma = c(0.3, 1), inflate = "bottom")
  d$ch <- sample(c("a", "b", "c"), 600, TRUE); d$o <- factor(d$ch, ordered = TRUE); d$num <- match(d$ch, letters)
  for (f in list(y ~ x1 + ch | z1, y ~ x1 + factor(num) | z1, y ~ x1 + o | z1, y ~ x1 + factor(o) | z1, y ~ x1 | z1 + ch)) {
    m <- iop(f, d, inflate = "bottom")
    expect_equal(predict(m, d[1:2, ]), predict(m)[1:2, ], tolerance = 1e-10, ignore_attr = TRUE)
  }
  m <- oprobit(y ~ x1 + ch, d)
  expect_equal(nrow(ame(m, "ch")), 6L)
  nd <- d[1, ]; nd$ch <- "zz"
  expect_error(predict(m, nd), "not in the estimation data")
})

test_that("offset() in a formula is refused", {
  set.seed(24); d <- riop(300, beta = c(0.8, -0.5), tau = c(-0.6, 0.7), gamma = c(0.3, 1), inflate = "bottom")
  expect_error(oprobit(y ~ x1 + offset(x2), d), "offset_inflation")
  expect_error(iop(y ~ x1 | z1 + offset(x2), d, inflate = "bottom"), "offset_inflation")
})

test_that("information criteria of a weighted fit equal those of the duplicated rows", {
  set.seed(25); d <- riop(300, beta = c(0.8, -0.5), tau = c(-0.6, 0.7), gamma = c(0.3, 1), inflate = "bottom")
  w <- oprobit(y ~ x1, d, weights = rep(2, 300)); dd <- oprobit(y ~ x1, rbind(d, d))
  expect_equal(BIC(w), BIC(dd), tolerance = 1e-8)
  expect_equal(compare_models(w)$BIC, BIC(dd), tolerance = 1e-8)
})

test_that("lr_test() accepts nested pairs only", {
  skip_on_cran()
  set.seed(26); d <- riop(600, beta = c(0.8, -0.5), tau = c(-0.6, 0.7), gamma = c(0.3, 1), inflate = "bottom")
  d$g <- rep(1:60, each = 10); d$f <- factor(rep(1:3, 200)); d$fn <- as.numeric(d$f)
  expect_error(lr_test(oprobit(y ~ x2, d), oprobit(y ~ x1 + z1, d)), "not nested")
  expect_s3_class(lr_test(oprobit(y ~ x1, d), oprobit(y ~ x1 + x2, d)), "lr_test")
  expect_s3_class(lr_test(oprobit(y ~ fn, d), oprobit(y ~ f, d)), "lr_test")
  expect_error(lr_test(oprobit(y ~ x1, d), oprobit(y ~ x1, d, re = "g")), "random intercept")
  m <- iop(y ~ x1 + x2 | z1, d, inflate = "bottom")
  g <- suppressWarnings(iop(y ~ x1 + x2 | z1, d, inflate = "bottom", split = "category"))
  expect_s3_class(lr_test(m, g), "lr_test")
  cc <- suppressWarnings(iop(y ~ x1 + x2 | z1, d, inflate = "bottom", correlated = TRUE))
  expect_error(lr_test(cc, g), "not nested")
})

test_that("mundlak() skips covariates constant within units", {
  set.seed(27); d <- riop(400, beta = c(0.8, -0.5), tau = c(-0.6, 0.7), gamma = c(0.3, 1), inflate = "bottom")
  d$g <- rep(1:40, each = 10); d$reg <- as.numeric(d$g > 20)
  expect_message(md <- mundlak(y ~ x1 + reg | z1 + reg, d, "g"), "reg")
  expect_equal(md$added, c("x1_mean", "z1_mean"))
  expect_s3_class(oprobit(mundlak(y ~ x1 + reg, d, "g")$formula, md$data), "iord")
})

test_that("glance() reports every correlation of a category-specific split", {
  skip_on_cran()
  set.seed(28); d <- riop(1000, beta = c(0.8, -0.5), tau = c(-0.6, 0.7), gamma = c(0.3, 1), inflate = "bottom")
  g <- iop:::glance.iord(suppressWarnings(iop(y ~ x1 | z1, d, inflate = "bottom", correlated = TRUE, split = "category")))
  expect_equal(nrow(g), 1L); expect_equal(sum(grepl("^rho_", names(g))), 2L)
})

test_that("a correlation at its bound with an undefined gradient is flagged, not an error", {
  skip_on_cran()
  n <- 3000; set.seed(120049)
  d <- data.frame(x1 = rnorm(n), x2 = rbinom(n, 1, 0.5)); d$z1 <- 0.3 * d$x1 + sqrt(1 - 0.3^2) * rnorm(n)
  u <- rnorm(n)
  d$y <- factor(findInterval(0.8 * d$x1 - 0.5 * d$x2 + rnorm(n), c(0, 1)), ordered = TRUE)
  f <- suppressWarnings(iop(y ~ x1 + x2 | x1 + z1, d, inflate = "0", correlated = TRUE))
  expect_s3_class(f, "iord"); expect_true(f$boundary)
})
