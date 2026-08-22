## Size of split_test() under the null of a common split: the Lagrange-multiplier
## statistic with outer-product (OPG) and observed-information (Hessian) forms,
## and the likelihood-ratio statistic from the category-specific refit.
## DGP: common-split ZiOP, n = 1500, J = 3, beta = (0.8, -0.5),
## tau = (-0.6, 0.7), gamma = (0.3, 1) on (1, z1), 120 replications, seeds
## 1000 + r. Writes split_test_size_results.csv (one row per replication) and
## prints rejection rates and LM/LR ratio quantiles. About 6 minutes.
suppressPackageStartupMessages(library(iop))
R <- 120; n <- 1500
res <- data.frame(rep = seq_len(R), LM_opg = NA_real_, LM_hess = NA_real_, LR = NA_real_)
t0 <- Sys.time()
for (r in seq_len(R)) {
  set.seed(1000 + r)
  d <- riop(n, beta = c(0.8, -0.5), tau = c(-0.6, 0.7), gamma = c(0.3, 1), inflate = "bottom")
  m <- tryCatch(suppressWarnings(suppressMessages(iop(y ~ x1 + x2 | z1, d, inflate = "bottom"))), error = function(e) NULL)
  if (is.null(m)) next
  so <- tryCatch(suppressWarnings(split_test(m)), error = function(e) NULL)
  sh <- tryCatch(suppressWarnings(split_test(m, lr = FALSE, information = "hessian")), error = function(e) NULL)
  if (is.null(so)) next
  res$LM_opg[r] <- so$statistic[so$test == "LM"]; res$LR[r] <- so$statistic[so$test == "LR"]
  if (!is.null(sh)) res$LM_hess[r] <- sh$statistic[sh$test == "LM"]
  if (r %% 20 == 0) cat(sprintf("rep %d/%d  elapsed %.0fs\n", r, R, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}
write.csv(res, "split_test_size_results.csv", row.names = FALSE)
df <- 2
ok <- complete.cases(res)
cat(sprintf("\nreplications used: %d of %d\n", sum(ok), R))
rej <- function(x, a) mean(x > qchisq(1 - a, df), na.rm = TRUE)
for (a in c(0.10, 0.05, 0.01))
  cat(sprintf("nominal %.2f: LM_opg %.3f  LM_hess %.3f  LR %.3f\n", a, rej(res$LM_opg[ok], a), rej(res$LM_hess[ok], a), rej(res$LR[ok], a)))
cat("mean statistics (df = 2, expected 2):", round(colMeans(res[ok, -1]), 3), "\n")
cat("LM_opg / LR quantiles (10, 50, 90%):", round(quantile(res$LM_opg[ok] / pmax(res$LR[ok], 1e-8), c(.1, .5, .9)), 2), "\n")
cat("LM_hess / LR quantiles (10, 50, 90%):", round(quantile(res$LM_hess[ok] / pmax(res$LR[ok], 1e-8), c(.1, .5, .9)), 2), "\n")
