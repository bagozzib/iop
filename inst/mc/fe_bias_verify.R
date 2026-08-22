## fe_bias_verify.R -- audit of the fe_bias.R Monte Carlo: are the reported
## biases properties of the estimators, or artefacts of the code?
##   1. the pooled bias has a closed form under the DGP; the MC must match it;
##   2. each estimator used in the MC must reproduce an independent implementation
##      on the same draw (MASS::polr with unit dummies; ordinal::clmm; clmm + manual
##      unit means);
##   3. incidental-parameters signature: the dummy bias does not change with the
##      number of units G, and a split-panel jackknife removes most of it;
##   4. dropping units with no identifying variation does not itself bias the
##      (unbiased) Mundlak estimator on the retained sample.
## Run: Rscript inst/mc/fe_bias_verify.R
suppressMessages({library(iop); library(ordinal)})
sim <- function(G, T, seed) {
  set.seed(seed)
  n <- G * T; unit <- rep(seq_len(G), each = T)
  alpha <- rnorm(G)[unit]
  x1 <- rnorm(n) + 0.5 * alpha; x2 <- rnorm(n)
  y <- findInterval(0.8 * x1 - 0.5 * x2 + alpha + rnorm(n), c(-0.8, 0.6, 1.8))
  data.frame(y, x1, x2, unit)
}
cat("== 1. closed-form pooled bias ==\n")
## x1 = e1 + 0.5 alpha, Var(x1) = 1.25, Cov(x1, alpha) = 0.5 -> projection of alpha on (x1, x2): 0.4 x1,
## residual variance 1 - 0.25/1.25 = 0.8; pooled latent equation y* = (0.8 + 0.4) x1 - 0.5 x2 + v,
## Var(v) = 1 + 0.8 = 1.8 -> probit coefficient on x1 = 1.2 / sqrt(1.8)
cat(sprintf("predicted pooled x1 coefficient %.4f (bias %+.1f%%); MC means %.4f / %.4f / %.4f / %.4f at T = 4/8/16/32\n",
            1.2 / sqrt(1.8), 100 * (1.2 / sqrt(1.8) / 0.8 - 1), 0.8954, 0.8925, 0.8934, 0.8941))
cat(sprintf("predicted pooled x2 coefficient %.4f\n", -0.5 / sqrt(1.8)))

cat("\n== 2. estimators vs independent implementations (one draw per T) ==\n")
for (T in c(4L, 8L, 16L)) {
  d <- sim(100L, T, 777L + T)
  ## FE: iop vs polr with unit dummies on the SAME retained units
  m_fe <- suppressWarnings(suppressMessages(oprobit(y ~ x1 + x2, d, fe = "unit", se = "none")))
  keep <- d$unit %in% as.integer(m_fe$fe_units)
  dk <- d[keep, ]; dk$yf <- factor(dk$y, ordered = TRUE); dk$uf <- factor(dk$unit)
  c_fe <- ordinal::clm(yf ~ x1 + x2 + uf, data = dk, link = "probit")     # independent FE-dummy fit
  cat(sprintf("T=%2d FE   : iop %.5f  clm %.5f  (diff %.1e; %d/%d units kept; logLik %.3f vs %.3f)\n", T,
              coef(m_fe)[["x1"]], coef(c_fe)[["x1"]], abs(coef(m_fe)[["x1"]] - coef(c_fe)[["x1"]]),
              length(m_fe$fe_units), 100L, m_fe$loglik, as.numeric(logLik(c_fe))))
  ## RE: iop vs clmm (same nAGQ)
  m_re <- oprobit(y ~ x1 + x2, d, re = "unit", nAGQ = 9, se = "none")
  d$yf <- factor(d$y, ordered = TRUE); d$uf <- factor(d$unit)
  c_re <- ordinal::clmm(yf ~ x1 + x2 + (1 | uf), data = d, link = "probit", nAGQ = 9)
  cat(sprintf("T=%2d RE   : iop %.5f  clmm %.5f  (diff %.1e; sigma %.4f vs %.4f; logLik %.3f vs %.3f)\n", T,
              coef(m_re)[["x1"]], coef(c_re)[["x1"]], abs(coef(m_re)[["x1"]] - coef(c_re)[["x1"]]),
              m_re$sigma_u, sqrt(ordinal::VarCorr(c_re)$uf[1, 1]), m_re$loglik, as.numeric(logLik(c_re))))
  ## Mundlak: iop mundlak()+re vs clmm with manual unit means
  md <- mundlak(y ~ x1 + x2, d, unit = "unit")
  m_mk <- oprobit(md$formula, md$data, re = "unit", nAGQ = 9, se = "none")
  d$x1m <- ave(d$x1, d$unit); d$x2m <- ave(d$x2, d$unit)
  c_mk <- ordinal::clmm(yf ~ x1 + x2 + x1m + x2m + (1 | uf), data = d, link = "probit", nAGQ = 9)
  cat(sprintf("T=%2d MUND : iop %.5f  clmm %.5f  (diff %.1e)\n", T, coef(m_mk)[["x1"]], coef(c_mk)[["x1"]],
              abs(coef(m_mk)[["x1"]] - coef(c_mk)[["x1"]])))
}

cat("\n== 3. incidental-parameters signature ==\n")
R <- 40L
fe_bias <- function(G, T) {
  b <- replicate(R, { d <- sim(G, T, sample.int(1e6, 1)); coef(suppressWarnings(suppressMessages(oprobit(y ~ x1 + x2, d, fe = "unit", se = "none"))))[["x1"]] })
  c(mean = mean(b), bias_pct = 100 * (mean(b) - 0.8) / 0.8)
}
set.seed(1)
cat(sprintf("FE bias at T=4: G=100 %+.1f%%   G=300 %+.1f%%   (incidental-parameters bias is O(1/T), not O(1/G))\n",
            fe_bias(100L, 4L)[["bias_pct"]], fe_bias(300L, 4L)[["bias_pct"]]))
## split-panel jackknife (Dhaene & Jochmans 2015): 2*b_full - mean(b_half1, b_half2); bias O(1/T) -> O(1/T^2)
set.seed(2); T <- 8L
jk <- replicate(R, {
  d <- sim(100L, T, sample.int(1e6, 1))
  bf <- coef(suppressWarnings(suppressMessages(oprobit(y ~ x1 + x2, d, fe = "unit", se = "none"))))[["x1"]]
  t_in <- ave(seq_len(nrow(d)), d$unit, FUN = seq_along)
  b1 <- coef(suppressWarnings(suppressMessages(oprobit(y ~ x1 + x2, d[t_in <= T / 2, ], fe = "unit", se = "none"))))[["x1"]]
  b2 <- coef(suppressWarnings(suppressMessages(oprobit(y ~ x1 + x2, d[t_in > T / 2, ], fe = "unit", se = "none"))))[["x1"]]
  c(full = bf, jackknife = 2 * bf - (b1 + b2) / 2)
})
cat(sprintf("T=8 FE bias %+.1f%% ; split-panel jackknife bias %+.1f%%  (jackknife should remove most of an O(1/T) bias)\n",
            100 * (mean(jk["full", ]) - 0.8) / 0.8, 100 * (mean(jk["jackknife", ]) - 0.8) / 0.8))

cat("\n== 4. does dropping no-variation units bias anything? Mundlak on the FE-retained sample ==\n")
set.seed(3)
mk_kept <- replicate(R, {
  d <- sim(100L, 4L, sample.int(1e6, 1))
  m_fe <- suppressWarnings(suppressMessages(oprobit(y ~ x1 + x2, d, fe = "unit", se = "none")))
  dk <- d[d$unit %in% as.integer(m_fe$fe_units), ]
  md <- mundlak(y ~ x1 + x2, dk, unit = "unit")
  c(kept = mean(d$unit %in% as.integer(m_fe$fe_units)), b = coef(oprobit(md$formula, md$data, re = "unit", nAGQ = 9, se = "none"))[["x1"]])
})
cat(sprintf("T=4: FE keeps %.0f%% of observations; Mundlak on the retained sample: bias %+.1f%%\n",
            100 * mean(mk_kept["kept", ]), 100 * (mean(mk_kept["b", ]) - 0.8) / 0.8))
cat("\nDONE\n")
