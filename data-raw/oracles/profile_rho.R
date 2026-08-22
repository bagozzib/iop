suppressMessages(library(iop))
xv <- c("logGDPpc","parliament","disaster","major_oil","major_primary")
fo <- as.formula(paste("rep_civwar_DV ~", paste(xv, collapse = "+"), "|", paste(xv, collapse = "+")))
prof <- function(d, label) {
  m0 <- iop(fo, d, inflate = "bottom")
  sp <- m0$spec; sp$correlated <- TRUE; sp$idx$rho <- length(m0$theta) + 1L; sp$par_names <- c(sp$par_names, "rho")
  D <- list(Xp = m0$Xp, Xnp = m0$Xnp, Z = m0$Z, y = m0$y, w = m0$weights, offx = m0$offset, offz = m0$offset_inflation)
  fn <- iop:::.iord_fns(D, sp)
  cat(sprintf("\n%s: n=%d  uncorrelated logLik %.4f\n", label, m0$n, m0$loglik))
  th <- m0$theta
  for (r in c(-0.99, -0.95, -0.9, -0.8, -0.7, -0.5, -0.3, 0, 0.3, 0.5, 0.7, 0.9)) {
    f <- function(t) fn$nll(c(t, atanh(r))); g <- function(t) fn$grad(c(t, atanh(r)))[-length(th) - 1L]
    o <- optim(th, f, g, method = "BFGS", control = list(maxit = 2000, reltol = 1e-12))
    o2 <- nlminb(o$par, f, g, control = list(iter.max = 2000)); if (o2$objective < o$value) { o$par <- o2$par; o$value <- o2$objective }
    cat(sprintf("  rho = %5.2f  profile logLik = %.4f   infl intercept %.2f  max|gamma| %.2f\n", r, -o$value, o$par[m0$idx$gamma][1], max(abs(o$par[m0$idx$gamma]))))
    th <- o$par
  }
  mc <- iop(fo, d, inflate = "bottom", correlated = TRUE)
  cat(sprintf("  iop(correlated): logLik %.4f rho %.4f converged %s\n", mc$loglik, mc$rho, mc$converged))
}
bp600 <- read.csv("bp_600.csv"); prof(bp600, "BP subsample")
bp <- read.csv("bp.csv"); prof(bp, "BP full")
