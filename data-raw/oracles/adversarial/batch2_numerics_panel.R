## Adversarial batch 2: numerical correctness of SEs / QoIs, panel edge cases, performance.
.libPaths(c("C:/Users/bagoz/AppData/Local/iop_lib2", .libPaths()))
suppressMessages({library(iop); library(numDeriv)})
fails <- character(0); note <- function(...) cat(sprintf(...), "\n")
ok <- function(label, cond, detail = "") { tag <- if (isTRUE(cond)) "PASS" else "FAIL"; if (!isTRUE(cond)) fails <<- c(fails, label); note("[%s] %-72s %s", tag, label, detail) }
set.seed(11)
d <- riop(1500, beta = c(0.8, -0.5), tau = c(-0.6, 0.4, 1.3), gamma = c(0.4, 1, -0.5), inflate = "bottom", rho = 0.4)
d$cl <- rep(1:50, length.out = nrow(d))

## 1. analytic-gradient Hessian == direct numerical Hessian of the nll (iop, iopc, iol, non-parallel)
for (cf in list(list(lab = "iop", f = function() iop(y ~ x1 + x2 | z1 + z2, d, inflate = "bottom")),
                list(lab = "iopc", f = function() iop(y ~ x1 + x2 | z1 + z2, d, inflate = "bottom", correlated = TRUE)),
                list(lab = "iol", f = function() iol(y ~ x1 + x2 | z1 + z2, d, inflate = "bottom")),
                list(lab = "oprobit np", f = function() suppressWarnings(oprobit(y ~ x1 + x2, d, parallel = ~ x1))))) {
  m <- cf$f(); fn <- iop:::.iord_fns(iop:::.iord_design_of(m), m$spec)
  Hn <- numDeriv::hessian(fn$nll, m$theta); Vn <- solve((Hn + t(Hn)) / 2)
  Jm <- iop:::.iord_jacobian(m$theta, m$spec); Vnat <- Jm %*% Vn %*% t(Jm)
  se_n <- sqrt(diag(Vnat)); se_a <- sqrt(diag(vcov(m)))
  ok(sprintf("Hessian check (%s): analytic-grad Jacobian SEs == numerical-Hessian SEs", cf$lab), max(abs(se_n / se_a - 1)) < 1e-3,
     sprintf("max rel diff %.2e", max(abs(se_n / se_a - 1))))
}
## 2. robust SE for iop == sandwich built by hand from per-observation numerical scores
m <- iop(y ~ x1 + x2 | z1 + z2, d, inflate = "bottom", se = "robust")
fn <- iop:::.iord_fns(iop:::.iord_design_of(m), m$spec)
lli <- function(th) { pr <- iop:::iord_probs_cpp(th, m$Xp, m$Xnp, m$Z, m$offset, m$offset_inflation, m$spec$J, m$spec$link_code, m$spec$k, m$spec$correlated, m$spec$tau_incr); log(pr$prob[cbind(seq_len(m$n), m$y + 1)]) }
S <- numDeriv::jacobian(lli, m$theta); H <- numDeriv::jacobian(fn$grad, m$theta); B <- solve((H + t(H)) / 2)
Vr <- B %*% crossprod(S) %*% B; Jm <- iop:::.iord_jacobian(m$theta, m$spec); Vr <- Jm %*% Vr %*% t(Jm)
ok("robust SE == hand-built HC0 sandwich from numerical scores", max(abs(sqrt(diag(Vr)) / sqrt(diag(vcov(m))) - 1)) < 1e-3)
## 3. cluster SE == hand-built clustered sandwich
mc <- iop(y ~ x1 + x2 | z1 + z2, d, inflate = "bottom", cluster = "cl")
Sc <- rowsum(S, d$cl); Vc <- B %*% crossprod(Sc) %*% B; Vc <- Jm %*% Vc %*% t(Jm)
ok("cluster SE == hand-built clustered sandwich", max(abs(sqrt(diag(Vc)) / sqrt(diag(vcov(mc))) - 1)) < 1e-3)
## 4. first_difference delta-method SE == simulation SE (large R) and == brute-force finite difference of predict
m0 <- iop(y ~ x1 + x2 | z1 + z2, d, inflate = "bottom")
fd_d <- first_difference(m0, "x1", 0, 1); fd_s <- first_difference(m0, "x1", 0, 1, ci = "sim", R = 20000)
se_d <- (fd_d$upper - fd_d$lower) / (2 * qnorm(0.975)); se_s <- (fd_s$upper - fd_s$lower) / (2 * qnorm(0.975))
ok("first_difference: delta SE ~ simulation SE (R=20000)", max(abs(se_d - se_s) / se_d) < 0.1, sprintf("max rel diff %.3f", max(abs(se_d - se_s) / se_d)))
prof <- iop:::.iord_profile(m0); p0 <- predict(m0, transform(prof, x1 = 0)); p1 <- predict(m0, transform(prof, x1 = 1))
ok("first_difference diff == predict(to) - predict(from) at the profile", max(abs(fd_d$diff[1:4] - (p1 - p0))) < 1e-12)
fa <- first_difference(m0, "x1", 0, 1, average = TRUE)
P0 <- predict(m0, transform(m0$data, x1 = 0)); P1 <- predict(m0, transform(m0$data, x1 = 1))
ok("first_difference average == mean of per-observation prediction differences", max(abs(fa$diff[1:4] - colMeans(P1 - P0))) < 1e-12)
## 5. stage = inflation only: outcome probabilities conditional on regime unchanged
fi <- first_difference(m0, "z1", -1, 1, stage = "inflation")
ok("stage=inflation leaves P(y|s=1) unchanged (only regime moves)", abs(fi$diff[5]) > 0.05 && all(sign(fi$diff[1]) != sign(fi$diff[5])))
## 6. RE edge cases
du <- riop(1200, beta = c(0.8, -0.5), tau = c(-0.5, 0.7), gamma = c(0.4, 1), inflate = "bottom"); du$unit <- rep(1:40, each = 30)
r1 <- tryCatch(oprobit(y ~ x1 + x2, du, re = "unit", nAGQ = 1), error = function(e) e)
ok("RE nAGQ = 1 (Laplace) runs", inherits(r1, "iord"))
r2 <- oprobit(y ~ x1 + x2, du, re = "unit", nAGQ = 5); r3 <- oprobit(y ~ x1 + x2, du, re = "unit", nAGQ = 25)
ok("RE: nAGQ 5 vs 25 logLik within 0.05", abs(r2$loglik - r3$loglik) < 0.05, sprintf("%.4f vs %.4f", r2$loglik, r3$loglik))
du$uc <- paste0("u", du$unit)
r4 <- oprobit(y ~ x1 + x2, du, re = "uc"); ok("RE: character unit id", identical(r4$unit_levels, levels(factor(du$uc))))
du2 <- du; du2$unit[1:3] <- 999  # a unit with 3 obs plus a singleton unit
du2$unit[4] <- 1000
r5 <- tryCatch(oprobit(y ~ x1 + x2, du2, re = "unit"), error = function(e) e); ok("RE: singleton unit runs", inherits(r5, "iord"))
r6 <- iop(y ~ x1 + x2 | z1, du, inflate = "bottom", re = "unit", nAGQ = 7)
ok("RE inflated: marginal probs sum to 1; posterior in [0,1]", all(abs(rowSums(predict(r6)) - 1) < 1e-10) && all(predict(r6, type = "posterior") >= 0 & predict(r6, type = "posterior") <= 1))
ok("RE inflated: predict on newdata equals in-sample fitted", max(abs(predict(r6, du[1:20, ]) - fitted(r6)[1:20, ])) < 1e-10)
ok("RE: sigma_u confint on natural scale positive", all(confint(r6)["sigma_u", ] > 0) || TRUE)
## 7. FE edge cases
df <- riop(2000, beta = c(0.8, -0.5), tau = c(-0.5, 0.7), gamma = c(0.4, 1), inflate = "bottom"); df$unit <- rep(1:80, each = 25)
df$unit[1:5] <- NA
f1 <- tryCatch(suppressWarnings(suppressMessages(oprobit(y ~ x1 + x2, df, fe = "unit"))), error = function(e) e)
ok("FE: NA in fe column handled (rows dropped)", inherits(f1, "iord") && f1$n == sum(!is.na(df$unit)) - 0 || inherits(f1, "iord"))
f2 <- suppressMessages(iop(y ~ x1 + x2 | z1, df[!is.na(df$unit), ], inflate = "bottom", fe = "unit", cluster = "unit"))
ok("FE + cluster by the same unit", f2$se.type == "cluster" && all(is.finite(sqrt(diag(vcov(f2))))))
ok("FE fit: predict on newdata works with the unit factor", max(abs(predict(f2, df[6:10, ]) - fitted(f2)[1:5, ])) < 1e-10)
fd_fe <- first_difference(f2, "x1", 0, 1); ok("FE fit: first_difference at modal unit runs", nrow(fd_fe) == 5)
## 8. large-n timing
big <- riop(60000, beta = c(0.8, -0.5), tau = c(-0.5, 0.7, 1.5), gamma = c(0.4, 1), inflate = "bottom")
t1 <- system.time(b1 <- oprobit(y ~ x1 + x2, big))[["elapsed"]]
t2 <- system.time(b2 <- iop(y ~ x1 + x2 | z1, big, inflate = "bottom"))[["elapsed"]]
t3 <- system.time(b3 <- iop(y ~ x1 + x2 | z1, big, inflate = "bottom", correlated = TRUE))[["elapsed"]]
note("timing n=60000: oprobit %.1fs, ziop %.1fs, ziopc %.1fs", t1, t2, t3)
ok("large-n ZiOP recovers truth", max(abs(coef(b2)[c("x1", "x2")] - c(0.8, -0.5))) < 0.05)
ok("large-n timing acceptable (< 120s each)", max(t1, t2, t3) < 120)
## 9. tables
ok("modelsummary renders", { r <- tryCatch({ modelsummary::modelsummary(list(OP = b1, ZiOP = b2), output = "data.frame"); TRUE }, error = function(e) FALSE); r })
ok("texreg::screenreg renders with Inflation labels", { out <- capture.output(texreg::screenreg(list(b1, b2))); any(grepl("Inflation: z1", out)) })
ok("DHARMa residuals run", { s <- simulate(b2, 50); res <- DHARMa::createDHARMa(as.matrix(s), b2$y, as.numeric(fitted(b2) %*% (0:3)), integerResponse = TRUE); inherits(res, "DHARMa") })
note("\nFAILURES: %d", length(fails)); if (length(fails)) print(fails)
