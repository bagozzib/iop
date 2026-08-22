## Adversarial batch 1: misuse battery + internal-consistency identities.
## Runs against the lib2 install. Each item prints PASS / FAIL / note; failures are collected.
.libPaths(c("C:/Users/bagoz/AppData/Local/iop_lib2", .libPaths()))
suppressMessages(library(iop))
fails <- character(0); note <- function(...) cat(sprintf(...), "\n")
chk <- function(label, expr, expect = c("ok", "error", "warning", "message")) {
  expect <- match.arg(expect)
  res <- tryCatch({
    w <- NULL; m <- NULL
    val <- withCallingHandlers(expr,
      warning = function(c) { w <<- c(w, conditionMessage(c)); invokeRestart("muffleWarning") },
      message = function(c) { m <<- c(m, conditionMessage(c)); invokeRestart("muffleMessage") })
    list(status = "ok", val = val, w = w, m = m)
  }, error = function(e) list(status = "error", msg = conditionMessage(e)))
  got <- if (res$status == "error") "error" else if (!is.null(res$w)) "warning" else if (!is.null(res$m)) "message" else "ok"
  ok <- if (expect == "error") got == "error" else if (expect == "warning") !is.null(res$w) else if (expect == "message") !is.null(res$m) else got %in% c("ok", "message")
  tag <- if (ok) "PASS" else "FAIL"
  if (!ok) fails <<- c(fails, label)
  detail <- if (res$status == "error") paste0("error: ", substr(res$msg, 1, 160)) else if (!is.null(res$w)) paste0("warning: ", substr(res$w[1], 1, 160)) else if (!is.null(res$m)) paste0("message: ", substr(res$m[1], 1, 120)) else "ok"
  note("[%s] %-70s %s", tag, label, detail)
  invisible(res)
}
set.seed(1)
d <- riop(1200, beta = c(0.8, -0.5), tau = c(-0.6, 0.4, 1.3), gamma = c(0.4, 1), inflate = "bottom")
d$g <- factor(sample(c("a", "b", "c"), nrow(d), TRUE)); d$w <- runif(nrow(d), 0.5, 2); d$cl <- rep(1:40, length.out = nrow(d))

## ---- misuse battery ------------------------------------------------------
chk("oprobit: bar formula rejected", oprobit(y ~ x1 | z1, d), "error")
chk("iop: inflate missing", iop(y ~ x1 | z1, d), "error")
chk("iop: inflate bad label", iop(y ~ x1 | z1, d, inflate = "nope"), "error")
chk("iop: inflate middle with even J", iop(y ~ x1 | z1, d, inflate = "middle"), "error")
chk("iop: inflate numeric matches level 3", iop(y ~ x1 | z1, d, inflate = 3))
chk("iop: inflate = 1.5 rejected", iop(y ~ x1 | z1, d, inflate = 1.5), "error")
chk("iol: correlated rejected", iol(y ~ x1 | z1, d, inflate = 0, correlated = TRUE), "error")
chk("oprobit: 2-category response rejected", oprobit(I(y > 1) ~ x1, d), "error")
chk("oprobit: constant response", oprobit(I(y * 0) ~ x1, d), "error")
chk("oprobit: weights wrong length", oprobit(y ~ x1, d, weights = 1:5), "error")
chk("oprobit: negative weights", oprobit(y ~ x1, d, weights = -d$w), "error")
chk("oprobit: weights by name missing col", oprobit(y ~ x1, d, weights = "nope"), "error")
chk("oprobit: cluster with se=analytic warns", oprobit(y ~ x1, d, se = "analytic", cluster = "cl"), "warning")
chk("oprobit: se=cluster without cluster", oprobit(y ~ x1, d, se = "cluster"), "error")
chk("oprobit: few clusters warns", oprobit(y ~ x1, d, cluster = rep(1:5, length.out = nrow(d))), "warning")
chk("oprobit: parallel bad term", oprobit(y ~ x1 + x2, d, parallel = ~ q), "error")
chk("oprobit: parallel wrong type", oprobit(y ~ x1 + x2, d, parallel = "x1"), "error")
chk("oprobit: start wrong length", oprobit(y ~ x1, d, start = c(1, 2)), "error")
chk("iop: offset_inflation on oprobit", oprobit(y ~ x1, d, offset_inflation = 1), "error")
chk("iop: no bar -> message", iop(y ~ x1 + x2, d, inflate = "bottom"), "message")
chk("iop: intercept-only inflation", iop(y ~ x1 + x2 | 1, d, inflate = "bottom"))
chk("iop: inflation without intercept", iop(y ~ x1 + x2 | 0 + z1, d, inflate = "bottom"))
chk("oprobit: data is a matrix", oprobit(y ~ x1, as.matrix(d[, c("y", "x1")])))
chk("oprobit: collinear covariates", oprobit(y ~ x1 + I(2 * x1), d), "error")
chk("oprobit: constant covariate", oprobit(y ~ x1 + I(x1 * 0 + 1), d), "error")
chk("oprobit: character response", oprobit(as.character(y) ~ x1, d))
chk("oprobit: ordered factor with custom level order", {
  d2 <- d; d2$yf <- factor(c("low", "mid", "high", "top")[d2$y + 1], levels = c("low", "mid", "high", "top"), ordered = TRUE)
  m <- oprobit(yf ~ x1 + x2, d2); stopifnot(identical(m$levels, c("low", "mid", "high", "top"))); m })
chk("oprobit: factor level order respected vs alphabetical", {
  d2 <- d; d2$yf <- factor(c("low", "mid", "high", "top")[d2$y + 1], levels = c("low", "mid", "high", "top"))
  m1 <- oprobit(yf ~ x1 + x2, d2); m0 <- oprobit(y ~ x1 + x2, d)
  stopifnot(isTRUE(all.equal(unname(coef(m1)[1:2]), unname(coef(m0)[1:2]), tolerance = 1e-6))); m1 })
chk("oprobit: response with gaps (0,2,5,7)", { d2 <- d; d2$yg <- c(0, 2, 5, 7)[d2$y + 1]; m <- oprobit(yg ~ x1, d2); stopifnot(identical(names(m$cutpoints), c("0|2", "2|5", "5|7"))); m })
chk("oprobit: NA rows dropped + weights aligned", { d2 <- d; d2$x1[1:10] <- NA; m <- oprobit(y ~ x1 + x2, d2, weights = "w"); stopifnot(m$n == nrow(d) - 10); m })
chk("oprobit: tibble input", { skip <- !requireNamespace("tibble", quietly = TRUE); if (skip) TRUE else oprobit(y ~ x1, tibble::as_tibble(d)) })
chk("oprobit: subset data with odd rownames + cluster alignment", { d2 <- d[sample(nrow(d), 500), ]; m <- oprobit(y ~ x1, d2, cluster = "cl"); stopifnot(m$n_clusters == length(unique(d2$cl))); m })
chk("predict: newdata missing variable", predict(oprobit(y ~ x1 + x2, d), newdata = d[1:3, "x1", drop = FALSE]), "error")
chk("predict: newdata with NA gives NA rows", { m <- oprobit(y ~ x1 + x2, d); nd <- d[1:3, ]; nd$x1[2] <- NA; p <- predict(m, nd); stopifnot(all(is.na(p[2, ])) && !anyNA(p[-2, ])); p })
chk("predict: new factor level in newdata", { m <- oprobit(y ~ x1 + g, d); nd <- d[1:2, ]; nd$g <- factor(c("zzz", "a")); predict(m, nd) }, "error")
chk("predict: posterior needs response in newdata", predict(iop(y ~ x1 | z1, d, inflate = "bottom"), d[1:3, c("x1", "z1")], type = "posterior"), "error")
chk("first_difference: unused arg", first_difference(oprobit(y ~ x1, d), "x1", 0, 1, bogus = 1), "error")
chk("first_difference: bad factor level", first_difference(oprobit(y ~ x1 + g, d), "g", "a", "zzz"), "error")
chk("first_difference: newdata with 2 rows", first_difference(oprobit(y ~ x1, d), "x1", 0, 1, newdata = d[1:2, ]), "error")
chk("vuong: different data", vuong(oprobit(y ~ x1, d), oprobit(y ~ x1, d[1:100, ])), "error")
chk("vuong: non-iord object", vuong(oprobit(y ~ x1, d), lm(y ~ x1, d)), "error")
chk("lr_test: wrong nesting direction warns", lr_test(oprobit(y ~ x1 + x2, d), oprobit(y ~ x1 + x2, d, parallel = FALSE)))
chk("lr_test: ordered vs inflated rejected", lr_test(oprobit(y ~ x1, d), iop(y ~ x1 | z1, d, inflate = "bottom")), "error")
chk("inflation_test: on oprobit rejected", inflation_test(oprobit(y ~ x1, d)), "error")
chk("ranef: on non-RE fit", ranef(oprobit(y ~ x1, d)), "error")
chk("riop: bad tau", riop(100, beta = 1, tau = c(1, 0)), "error")
chk("riop: gamma without inflate", riop(100, beta = 1, tau = c(0, 1), gamma = c(0, 1)), "error")
chk("riop: rho with logit", riop(100, beta = 1, tau = c(0, 1), gamma = c(0, 1), inflate = "bottom", rho = 0.3, link = "logit"), "error")
chk("mundlak: missing unit", mundlak(y ~ x1, d, unit = "nope"), "error")
chk("re: one unit", oprobit(y ~ x1, d, re = I(rep(1, nrow(d)))), "error")
chk("re: nAGQ = 0", oprobit(y ~ x1, transform(d, u = cl), re = "u", nAGQ = 0), "error")
chk("re: cluster not nesting units", oprobit(y ~ x1, transform(d, u = cl, c2 = sample(1:5, nrow(d), TRUE)), re = "u", cluster = "c2"), "error")
chk("fe: column missing", oprobit(y ~ x1, d, fe = "nope"), "error")
chk("fe + re same column", oprobit(y ~ x1, transform(d, u = cl), fe = "u", re = "u"), "error")
chk("re_inflation without re", iop(y ~ x1 | z1, d, inflate = "bottom", re_inflation = TRUE), "error")
chk("fe_inflation without fe", iop(y ~ x1 | z1, d, inflate = "bottom", fe_inflation = TRUE), "error")
chk("vcov: se=none", vcov(oprobit(y ~ x1, d, se = "none")), "error")
chk("confint: se=none", confint(oprobit(y ~ x1, d, se = "none")), "error")
chk("first_difference: se=none warns", first_difference(oprobit(y ~ x1, d, se = "none"), "x1", 0, 1), "warning")

## ---- identities ----------------------------------------------------------
note("\n--- identities ---")
m_top <- iop(y ~ x1 + x2 | z1, transform(d, yr = 3 - y), inflate = "bottom")
m_bot <- iop(y ~ x1 + x2 | z1, d, inflate = "bottom")
d_rev <- d; d_rev$y <- 3 - d$y
m_rev <- iop(y ~ x1 + x2 | z1, d_rev, inflate = "top")
chk("identity: TiOP on reversed y == ZiOP on y (logLik)", { stopifnot(abs(m_rev$loglik - m_bot$loglik) < 1e-6); TRUE })
chk("identity: beta flips sign", { stopifnot(max(abs(coef(m_rev)[1:2] + coef(m_bot)[1:2])) < 1e-4); TRUE })
chk("identity: cutpoints reverse and negate", { stopifnot(max(abs(rev(-m_rev$cutpoints) - m_bot$cutpoints)) < 1e-4); TRUE })
chk("identity: gamma identical", { stopifnot(max(abs(coef(m_rev)[m_rev$idx$gamma] - coef(m_bot)[m_bot$idx$gamma])) < 1e-4); TRUE })
mc_rev <- iop(y ~ x1 + x2 | z1, d_rev, inflate = "top", correlated = TRUE)
mc_bot <- iop(y ~ x1 + x2 | z1, d, inflate = "bottom", correlated = TRUE)
chk("identity (correlated): logLik equal, rho flips sign", { stopifnot(abs(mc_rev$loglik - mc_bot$loglik) < 1e-5, abs(mc_rev$rho + mc_bot$rho) < 1e-3); TRUE })
## weights = 2 equals duplicated data (coefficients and logLik)
chk("identity: frequency weights == duplicated rows", {
  m1 <- oprobit(y ~ x1 + x2, d, weights = rep(2, nrow(d))); m2 <- oprobit(y ~ x1 + x2, rbind(d, d))
  stopifnot(max(abs(coef(m1) - coef(m2))) < 1e-6, abs(m1$loglik - m2$loglik) < 1e-6,
            max(abs(sqrt(diag(vcov(m1))) - sqrt(diag(vcov(m2))))) < 1e-5); TRUE })
chk("identity: iop with weights == duplicated rows", {
  m1 <- iop(y ~ x1 | z1, d, inflate = "bottom", weights = rep(3, nrow(d))); m2 <- iop(y ~ x1 | z1, rbind(d, d, d), inflate = "bottom")
  stopifnot(max(abs(coef(m1) - coef(m2))) < 1e-5, abs(m1$loglik - m2$loglik) < 1e-5); TRUE })
## probit/logit scale
chk("identity: logit coefs ~ 1.6-1.9 x probit", { a <- coef(oprobit(y ~ x1 + x2, d))[1:2]; b <- coef(ologit(y ~ x1 + x2, d))[1:2]; r <- b / a; stopifnot(all(r > 1.5 & r < 2.0)); TRUE })
## serialization
chk("identity: saveRDS/readRDS fit still predicts", { m <- iop(y ~ x1 + g | z1, d, inflate = "bottom"); f <- tempfile(); saveRDS(m, f); m2 <- readRDS(f)
  stopifnot(isTRUE(all.equal(predict(m2, d[1:5, ]), predict(m, d[1:5, ])))); TRUE })
## poly() / ns() / I() / interactions / factor in both equations predict correctly on newdata
chk("identity: poly()/I()/factor terms: predict(newdata = data) == fitted", {
  m <- iop(y ~ poly(x1, 2) + I(x2^2) + g + x1:g | poly(z1, 2) + g, d, inflate = "bottom")
  p <- predict(m, newdata = d); stopifnot(max(abs(p - fitted(m))) < 1e-10); TRUE })
chk("identity: splines::ns() term predicts on newdata", {
  m <- oprobit(y ~ splines::ns(x1, 3) + x2, d); p <- predict(m, newdata = d); stopifnot(max(abs(p - fitted(m))) < 1e-10); TRUE })
chk("identity: scale() in formula predicts on newdata", {
  m <- oprobit(y ~ scale(x1) + x2, d); p <- predict(m, newdata = d[1:50, ]); stopifnot(max(abs(p - fitted(m)[1:50, ])) < 1e-10); TRUE })
chk("identity: first_difference average with poly runs", { m <- iop(y ~ poly(x1, 2) | z1, d, inflate = "bottom"); fd <- first_difference(m, "x1", 0, 1, average = TRUE); stopifnot(nrow(fd) == 5); TRUE })
## offsets: fixing a coefficient via offset reproduces it
chk("identity: offset = beta*x recovers model with x dropped", {
  m0 <- oprobit(y ~ x1 + x2, d); b <- coef(m0)[["x1"]]
  m1 <- oprobit(y ~ x2, d, offset = b * d$x1); stopifnot(abs(coef(m1)[["x2"]] - coef(m0)[["x2"]]) < 1e-5, abs(m1$loglik - m0$loglik) < 1e-6); TRUE })
## update() keeps working
chk("identity: update(fit, . ~ . - x2) runs", { m <- oprobit(y ~ x1 + x2, d); m2 <- update(m, . ~ . - x2); stopifnot(!"x2" %in% names(coef(m2))); TRUE })
## predict types consistency
chk("identity: regime + inflated == 1; prob == q*prob_out + (1-q)*1[k]", {
  m <- iop(y ~ x1 | z1, d, inflate = "bottom"); q <- predict(m, type = "regime"); po <- predict(m, type = "prob_outcome"); p <- predict(m)
  stopifnot(max(abs(q + predict(m, type = "inflated") - 1)) < 1e-12, max(abs(p - (q * po + cbind(1 - q, 0, 0, 0)))) < 1e-10); TRUE })
chk("identity: posterior = (1-q)/P(y=k) on the inflated category", {
  m <- iop(y ~ x1 | z1, d, inflate = "bottom"); post <- predict(m, type = "posterior"); q <- predict(m, type = "regime"); p <- predict(m)
  i <- d$y == 0; stopifnot(max(abs(post[i] - (1 - q[i]) / p[i, 1])) < 1e-12, all(post[!i] == 0)); TRUE })
## summary / print never error across models
chk("print/summary for every model type", {
  for (m in list(oprobit(y ~ x1, d), ologit(y ~ x1, d, parallel = FALSE), iop(y ~ x1 | z1, d, inflate = "bottom"), iol(y ~ x1 | z1, d, inflate = 2),
                 iop(y ~ x1 | z1, d, inflate = "top", correlated = TRUE), oprobit(y ~ x1, transform(d, u = cl), re = "u", nAGQ = 5),
                 oprobit(y ~ x1, transform(d, u = cl), fe = "u")))
    invisible(capture.output({ print(m); print(summary(m)) })); TRUE })
note("\nFAILURES: %d", length(fails)); if (length(fails)) print(fails)
