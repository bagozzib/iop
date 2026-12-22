## The TiOPC likelihood code of Bagozzi, Joo and Mukherjee (2024), evaluated at iop's
## estimates for the appendix application (Table A.5, `repression` data).
suppressMessages({library(iop); library(mvtnorm)})
A <- Sys.getenv("IOP_RAW")          # folder with the article's replication scripts
e <- new.env(); sys.source(file.path(A, "ZMTIOPC_Model.R"), envir = e)
data(repression); r <- repression
m <- iop(repression ~ negxpol * oilrent | dom_media + civil_war, r, inflate = "top", correlated = TRUE)
ps <- c(m$theta[m$idx$tau], m$theta[m$idx$gamma], m$theta[m$idx$beta], m$rho)
nll <- e$tiopc(ps, r$repression, m$Xp, m$Z, r, weights = rep(1, nrow(r)), offsetx = rep(0, nrow(r)), offsetz = rep(0, nrow(r)))
cat(sprintf("log-likelihood: article's code %.6f, iop %.6f, rho %.3f\n", -nll, m$loglik, m$rho))
