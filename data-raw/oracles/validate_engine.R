## validate_engine.R -- numeric validation of the C++ core against independent oracles
suppressMessages({library(iop); library(mvtnorm); library(pbivnorm); library(numDeriv)})
pb <- function(a, b, r) mapply(function(a, b, r) mvtnorm::pmvnorm(lower = c(-Inf, -Inf), upper = c(a, b),
                                        corr = matrix(c(1, r, r, 1), 2), algorithm = mvtnorm::GenzBretz(abseps = 1e-12, maxpts = 1e6))[1], a, b, r)
set.seed(1)
## 1. bivariate normal CDF on a wide grid incl. extreme rho and tails
g <- expand.grid(a = c(-6, -3, -1.5, -0.5, 0, 0.3, 1, 2.5, 5), b = c(-5, -2, -0.7, 0, 0.4, 1.2, 3, 6),
                 r = c(-0.999, -0.95, -0.9, -0.74, -0.5, -0.29, 0, 0.1, 0.3, 0.6, 0.75, 0.9, 0.93, 0.999))
v1 <- iop:::pbvn_cpp(g$a, g$b, g$r)
v2 <- pbivnorm::pbivnorm(g$a, g$b, g$r)
v3 <- pb(g$a, g$b, g$r)
cat("pbvn vs pbivnorm: max abs diff =", format(max(abs(v1 - v2)), digits = 3), "\n")
cat("pbvn vs mvtnorm : max abs diff =", format(max(abs(v1 - v3)), digits = 3), "\n")
## infinite limits and rho = +-1
cat("inf checks:", iop:::pbvn_cpp(Inf, 0.3, 0.5) - pnorm(0.3), iop:::pbvn_cpp(0.3, Inf, -0.5) - pnorm(0.3),
    iop:::pbvn_cpp(-Inf, 0.3, 0.5), iop:::pbvn_cpp(0.2, 0.7, 1) - pnorm(0.2), iop:::pbvn_cpp(0.2, 0.7, -1) - (pnorm(0.2)+pnorm(0.7)-1), "\n")
## 2. partial derivatives vs numeric
gg <- g[sample(nrow(g), 60), ]; gg <- gg[abs(gg$r) < 0.995, ]
an <- iop:::pbvn_grad_cpp(gg$a, gg$b, gg$r)
nu <- t(mapply(function(a, b, r) numDeriv::grad(function(p) iop:::pbvn_cpp(p[1], p[2], p[3]), c(a, b, r)), gg$a, gg$b, gg$r))
cat("pbvn grad vs numDeriv: max abs diff =", format(max(abs(an - nu)), digits = 3), "\n")

## 3. engine gradient vs numDeriv for every model configuration
mk <- function(n = 150, J = 4, p = 2, pnp = 1, pz = 2) {
  Xp <- matrix(rnorm(n * p), n, p); Xnp <- matrix(rnorm(n * pnp), n, pnp); Z <- cbind(1, matrix(rnorm(n * (pz - 1)), n, pz - 1))
  y <- sample(0:(J - 1), n, TRUE); w <- runif(n, 0.5, 1.5); offx <- rnorm(n, 0, 0.1); offz <- rnorm(n, 0, 0.1)
  list(Xp = Xp, Xnp = Xnp, Z = Z, y = y, w = w, offx = offx, offz = offz, J = J)
}
d <- mk()
cfgs <- list(
  list(lab = "oprobit",        link = 0L, k = -1L, corr = FALSE, tau_incr = TRUE,  np = FALSE),
  list(lab = "ologit",         link = 1L, k = -1L, corr = FALSE, tau_incr = TRUE,  np = FALSE),
  list(lab = "oprobit-np",     link = 0L, k = -1L, corr = FALSE, tau_incr = FALSE, np = TRUE),
  list(lab = "ologit-np",      link = 1L, k = -1L, corr = FALSE, tau_incr = FALSE, np = TRUE),
  list(lab = "iop k=0",        link = 0L, k = 0L,  corr = FALSE, tau_incr = TRUE,  np = FALSE),
  list(lab = "iop k=1 (mid)",  link = 0L, k = 1L,  corr = FALSE, tau_incr = TRUE,  np = FALSE),
  list(lab = "iop k=3 (top)",  link = 0L, k = 3L,  corr = FALSE, tau_incr = TRUE,  np = FALSE),
  list(lab = "iol k=2",        link = 1L, k = 2L,  corr = FALSE, tau_incr = TRUE,  np = FALSE),
  list(lab = "iopc k=0",       link = 0L, k = 0L,  corr = TRUE,  tau_incr = TRUE,  np = FALSE),
  list(lab = "iopc k=2",       link = 0L, k = 2L,  corr = TRUE,  tau_incr = TRUE,  np = FALSE),
  list(lab = "iopc k=3 (top)", link = 0L, k = 3L,  corr = TRUE,  tau_incr = TRUE,  np = FALSE),
  list(lab = "iopc k=1 np",    link = 0L, k = 1L,  corr = TRUE,  tau_incr = FALSE, np = TRUE),
  list(lab = "iol k=0 np",     link = 1L, k = 0L,  corr = FALSE, tau_incr = FALSE, np = TRUE))
for (cf in cfgs) {
  Xnp <- if (cf$np) d$Xnp else matrix(0, nrow(d$Xp), 0)
  Z   <- if (cf$k >= 0) d$Z else matrix(0, nrow(d$Xp), 0)
  J <- d$J; p <- ncol(d$Xp); pnp <- ncol(Xnp); pz <- ncol(Z)
  npar <- p + pnp * (J - 1) + (J - 1) + pz + cf$corr
  th <- c(rnorm(p, 0, 0.3), rnorm(pnp * (J - 1), 0, 0.2),
          if (cf$tau_incr) c(-0.8, log(0.7), log(0.9)) else c(-0.8, -0.1, 0.8),
          rnorm(pz, 0, 0.3), if (cf$corr) atanh(0.4))
  f  <- function(t) iop:::iord_nll_cpp(t, d$Xp, Xnp, Z, d$y, d$w, d$offx, d$offz, J, cf$link, cf$k, cf$corr, cf$tau_incr)
  ga <- iop:::iord_grad_cpp(th, d$Xp, Xnp, Z, d$y, d$w, d$offx, d$offz, J, cf$link, cf$k, cf$corr, cf$tau_incr)
  gn <- numDeriv::grad(f, th)
  S  <- iop:::iord_scores_cpp(th, d$Xp, Xnp, Z, d$y, d$w, d$offx, d$offz, J, cf$link, cf$k, cf$corr, cf$tau_incr)
  pr <- iop:::iord_probs_cpp(th, d$Xp, Xnp, Z, d$offx, d$offz, J, cf$link, cf$k, cf$corr, cf$tau_incr)
  ll_direct <- -sum(d$w * log(pr$prob[cbind(seq_along(d$y), d$y + 1)]))
  cat(sprintf("%-16s nll=%.4f  |grad-num|max=%.2e  |colSums(S)+grad|=%.2e  rowsum(prob)-1 max=%.1e  nll-direct=%.1e\n",
              cf$lab, f(th), max(abs(ga - gn)), max(abs(colSums(S) + ga)), max(abs(rowSums(pr$prob) - 1)), f(th) - ll_direct))
}
