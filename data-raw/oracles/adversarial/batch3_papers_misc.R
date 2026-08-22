## Adversarial batch 3: remaining paper replications (FPA Girod appendix; Harris-Zhao tobacco spec),
## inflated-logit sanity, sparse/extreme categories, and multistart reporting.
.libPaths(c("C:/Users/bagoz/AppData/Local/iop_lib2", .libPaths()))
suppressMessages({library(iop); library(foreign)})
fails <- character(0); note <- function(...) cat(sprintf(...), "\n")
ok <- function(label, cond, detail = "") { tag <- if (isTRUE(cond)) "PASS" else "FAIL"; if (!isTRUE(cond)) fails <<- c(fails, label); note("[%s] %-72s %s", tag, label, detail) }

## A. FPA-2024 appendix Table A.5 (Girod repression): bundled `repression` vs the 2020 scripts' TiOP/TiOPC
A <- "C:/Users/bagoz/Dropbox/Methods Projects/Underdispersion/Ordered/TIOP/Replication Files/Appendix"
e <- new.env(); suppressMessages({ sys.source(file.path(A, "OP_Model.R"), envir = e); sys.source(file.path(A, "ZMTIOP_Model.R"), envir = e); sys.source(file.path(A, "ZMTIOPC_Model.R"), envir = e) })
data(repression); r <- repression; r$interaction <- r$negxpol * r$oilrent
op_old <- e$op(repression ~ negxpol + oilrent + interaction, data = r)
t1_old <- e$iop(repression ~ negxpol + oilrent + interaction | dom_media + civil_war, data = r, type = "tiop")
op_new <- oprobit(repression ~ negxpol * oilrent, r)
t1_new <- iop(repression ~ negxpol * oilrent | dom_media + civil_war, r, inflate = "top")
ok("Girod A.5: OP logLik == 2020 script", abs(op_new$loglik - op_old$ll) < 1e-4, sprintf("%.4f vs %.4f", op_new$loglik, op_old$ll))
ok("Girod A.5: TiOP1 logLik >= 2020 script (within 1e-3 of it or better)", t1_new$loglik >= t1_old$ll - 1e-3, sprintf("%.4f vs %.4f", t1_new$loglik, t1_old$ll))
ok("Girod A.5: TiOP1 coefficients close to 2020 script", max(abs(coef(t1_new)[1:3] - unlist(t1_old$coefficients$ordered)[c("negxpol", "oilrent", "interaction")])) < 0.02,
   sprintf("ours %s | old %s", paste(round(coef(t1_new)[1:3], 3), collapse = ","), paste(round(unlist(t1_old$coefficients$ordered), 3), collapse = ",")))
t2_new <- iop(repression ~ negxpol * oilrent | dom_media + civil_war + negxpol + oilrent, r, inflate = "top")
ok("Girod A.5: TiOP2 nests TiOP1", t2_new$loglik >= t1_new$loglik - 1e-6)
c1_new <- iop(repression ~ negxpol * oilrent | dom_media + civil_war, r, inflate = "top", correlated = TRUE)
## evaluate the 2020 tiopc() likelihood at our TiOPC1 estimates
ps <- c(c1_new$theta[c1_new$idx$tau], c1_new$theta[c1_new$idx$gamma], c1_new$theta[c1_new$idx$beta], c1_new$rho)
old_ll <- -e$tiopc(ps, r$repression, c1_new$Xp, c1_new$Z, r, weights = rep(1, nrow(r)), offsetx = rep(0, nrow(r)), offsetz = rep(0, nrow(r)))
ok("Girod A.5: 2020 tiopc() likelihood at our TiOPC1 estimates == ours", abs(old_ll - c1_new$loglik) < 1e-8, sprintf("%.6f vs %.6f rho %.3f", old_ll, c1_new$loglik, c1_new$rho))

## B. Harris-Zhao tobacco specification (idcempy's tobacco_cons.csv): ZiOP/ZiOPC run, nest, and behave
tb <- read.csv("C:/Users/bagoz/AppData/Local/Temp/claude/C--Users-bagoz-Dropbox-Methods-Projects-Underdispersion/5a991b21-e07b-4d5c-8c0d-99f71d1e833f/scratchpad/oracle/tobacco.csv")
top <- oprobit(cig_count ~ age + grade + gender_dum, tb)
tz <- iop(cig_count ~ age + grade + gender_dum | age + grade + gender_dum, tb, inflate = "bottom")
tzc <- iop(cig_count ~ age + grade + gender_dum | age + grade + gender_dum, tb, inflate = "bottom", correlated = TRUE)
ok("tobacco: ZiOP >= OP >= and ZiOPC >= ZiOP", tz$loglik >= top$loglik - 1e-6 && tzc$loglik >= tz$loglik - 1e-6, sprintf("OP %.2f ZiOP %.2f ZiOPC %.2f rho %.3f", top$loglik, tz$loglik, tzc$loglik, tzc$rho))
ok("tobacco: inflation_test runs and Vuong favors ZiOP", { it <- inflation_test(tz); it$vuong$statistic[1] > 0 })
ok("tobacco: start_logliks recorded (multistart transparency)", length(tz$start_logliks) >= 6 && max(tz$start_logliks, na.rm = TRUE) <= tz$loglik + 1e-8)

## C. inflated logit sanity: iol vs iop on the same data give similar regime predictions
set.seed(5); dl <- riop(3000, beta = c(1.2, -0.7), tau = c(-1, 0.5, 2), gamma = c(0.6, 1.5), inflate = "bottom", link = "logit")
ml <- iol(y ~ x1 + x2 | z1, dl, inflate = "bottom"); mp <- iop(y ~ x1 + x2 | z1, dl, inflate = "bottom")
ok("iol vs iop: regime probabilities correlate > 0.98", cor(predict(ml, type = "regime"), predict(mp, type = "regime")) > 0.98)
ok("iol: logit recovers truth", max(abs(coef(ml)[c("x1", "x2")] - c(1.2, -0.7))) < 0.12)
## middle inflation with J = 5 and a sparse adjacent category
set.seed(6); dm <- riop(4000, beta = c(0.7, -0.4), tau = c(-1.5, -0.3, 0.9, 2.6), gamma = c(0.3, 1), inflate = "middle")
mm <- iop(y ~ x1 + x2 | z1, dm, inflate = "middle")
ok("MiOP J=5: k = 2 and recovery", mm$k == 2L && max(abs(coef(mm)[c("x1", "x2")] - c(0.7, -0.4))) < 0.12)
## a category with only a handful of observations
ds <- dm; ds$y[ds$y == 4] <- 3; ds$y[sample(which(ds$y == 3), 4)] <- 4
ms <- tryCatch(iop(y ~ x1 + x2 | z1, ds, inflate = "middle"), error = function(e) e)
ok("sparse top category (4 obs) still fits", inherits(ms, "iord"), if (inherits(ms, "error")) conditionMessage(ms) else sprintf("cut %s", paste(round(ms$cutpoints, 2), collapse = ",")))
## inflation on a category that is NOT inflated in the DGP: must not beat the baseline by much and should flag/behave
mi <- suppressWarnings(iop(y ~ x1 + x2 | z1, dm, inflate = "top"))
ok("inflating a non-inflated category: logLik within 3 of the baseline, no crash", mi$loglik - mi$loglik_uninflated < 3 && mi$loglik >= mi$loglik_uninflated - 1e-6,
   sprintf("gain %.3f boundary %s", mi$loglik - mi$loglik_uninflated, mi$boundary))
## D. very unbalanced inflation (95% in the inflated category)
set.seed(7); dh <- riop(3000, beta = c(0.8, -0.5), tau = c(-0.5, 0.7), gamma = c(-1.5, 1), inflate = "bottom")
mh <- iop(y ~ x1 + x2 | z1, dh, inflate = "bottom")
ok("heavy inflation (share in k high): fits, recovers gamma", abs(coef(mh)[["infl_z1"]] - 1) < 0.25, sprintf("share k = %.2f, infl_z1 = %.3f", mean(dh$y == 0), coef(mh)[["infl_z1"]]))
## E. weights from a survey-type design with iol + cluster
dl$w <- rexp(nrow(dl)) + 0.2; dl$psu <- rep(1:60, length.out = nrow(dl))
mw <- iol(y ~ x1 + x2 | z1, dl, inflate = "bottom", weights = "w", cluster = "psu")
ok("iol with survey weights + cluster runs and is sane", all(is.finite(sqrt(diag(vcov(mw))))) && abs(coef(mw)[["x1"]] - 1.2) < 0.2)
note("\nFAILURES: %d", length(fails)); if (length(fails)) print(fails)
