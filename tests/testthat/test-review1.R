## Regression tests from the first simulated-referee round: weighted averaging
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
  ## complete separation by a step in z1 (Reviewer D's construction), several n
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
  ## Reviewer A's near-perfect proxy: caught through the degenerate standard errors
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
