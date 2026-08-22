## fe_bias.R -- Monte Carlo: incidental-parameters bias of unit-dummy fixed
## effects in the ordered probit, against the random-intercept (AGHQ) and the
## Mundlak correlated-random-effects alternatives, by panel length T.
##
## DGP: y*_{gt} = 0.8 x1 + (-0.5) x2 + alpha_g + e, alpha_g ~ N(0, 1),
##      x1_{gt} = N(0,1) + 0.5 alpha_g (correlated with the unit effect), 4 categories.
## Reported: mean and RMSE of the x1 coefficient for G = 100 units and
## T in {4, 8, 16, 32}, R replications. Results are written next to this script
## (fe_bias_results.csv) and summarized in the package documentation.
## Run: Rscript inst/mc/fe_bias.R [R]
args <- commandArgs(trailingOnly = TRUE)
R <- if (length(args)) as.integer(args[1]) else 200L
suppressMessages(library(iop))
sim <- function(G, T, seed) {
  set.seed(seed)
  n <- G * T; unit <- rep(seq_len(G), each = T)
  alpha <- rnorm(G)[unit]
  x1 <- rnorm(n) + 0.5 * alpha; x2 <- rnorm(n)
  y <- findInterval(0.8 * x1 - 0.5 * x2 + alpha + rnorm(n), c(-0.8, 0.6, 1.8))
  data.frame(y, x1, x2, unit)
}
res <- list()
for (T in c(4L, 8L, 16L, 32L)) {
  out <- matrix(NA_real_, R, 4, dimnames = list(NULL, c("pooled", "fe", "re", "mundlak")))
  for (r in seq_len(R)) {
    d <- sim(100L, T, 1000 * T + r)
    out[r, "pooled"] <- tryCatch(coef(oprobit(y ~ x1 + x2, d, se = "none"))[["x1"]], error = function(e) NA)
    out[r, "fe"]     <- tryCatch(coef(suppressWarnings(suppressMessages(oprobit(y ~ x1 + x2, d, fe = "unit", se = "none"))))[["x1"]], error = function(e) NA)
    out[r, "re"]     <- tryCatch(coef(oprobit(y ~ x1 + x2, d, re = "unit", nAGQ = 9, se = "none"))[["x1"]], error = function(e) NA)
    md <- mundlak(y ~ x1 + x2, d, unit = "unit")
    out[r, "mundlak"] <- tryCatch(coef(oprobit(md$formula, md$data, re = "unit", nAGQ = 9, se = "none"))[["x1"]], error = function(e) NA)
    if (r %% 25 == 0) cat(sprintf("T = %d: %d / %d\n", T, r, R))
  }
  res[[length(res) + 1L]] <- data.frame(T = T, estimator = colnames(out),
                                        mean = colMeans(out, na.rm = TRUE),
                                        bias_pct = 100 * (colMeans(out, na.rm = TRUE) - 0.8) / 0.8,
                                        rmse = sqrt(colMeans((out - 0.8)^2, na.rm = TRUE)),
                                        n_ok = colSums(!is.na(out)), row.names = NULL)
  print(res[[length(res)]])
}
tab <- do.call(rbind, res)
write.csv(tab, "fe_bias_results.csv", row.names = FALSE)     # written to the working directory
print(tab)
