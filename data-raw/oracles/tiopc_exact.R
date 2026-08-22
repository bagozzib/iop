## Oracle 4: the FPA-2024 TiOPC likelihood code (ZMTIOPC_Model.R's tiopc()) evaluated at OUR estimates
suppressMessages({library(iop); library(foreign); library(mvtnorm)})
A <- "C:/Users/bagoz/Dropbox/Methods Projects/Underdispersion/Ordered/TIOP/Replication Files/Appendix"
e <- new.env(); sys.source(file.path(A, "ZMTIOPC_Model.R"), envir = e)
d <- read.dta(file.path(A, "flexibility_depth_compatable.dta"))
vars <- c("EscapeFlexibility","Depth","GDP","GDPpc","Trade","Regime_di1","GATTWTO","NoMembers","Democratization")
d <- d[complete.cases(d[, vars]), vars]
fo <- EscapeFlexibility ~ Depth + GDP + GDPpc + Trade + Regime_di1 + Regime_di1:Depth + GATTWTO + NoMembers + Democratization | GDP + GDPpc + Regime_di1 + Democratization
mc <- iop(fo, d, inflate = "top", correlated = TRUE)
cat(sprintf("our TiOPC1: logLik %.4f rho %.4f converged %s boundary %s (uncorrelated %.4f; published TiOPC1 -704.11)\n", mc$loglik, mc$rho, mc$converged, mc$boundary, mc$loglik_uncorrelated))
## old layout: pstart = (tau1, log-incr..., gamma (Z incl intercept), beta, rho)
Y <- d$EscapeFlexibility; X <- mc$Xp; Z <- mc$Z
pstart <- c(mc$theta[mc$idx$tau], mc$theta[mc$idx$gamma], mc$theta[mc$idx$beta], mc$rho)
old_nll <- e$tiopc(pstart, Y, X, Z, d, weights = rep(1, nrow(d)), offsetx = rep(0, nrow(d)), offsetz = rep(0, nrow(d)))
cat(sprintf("2020 tiopc() likelihood at our estimates: %.4f   ours: %.4f   diff %.2e\n", -old_nll, mc$loglik, -old_nll - mc$loglik))
fo2 <- EscapeFlexibility ~ Depth + GDP + GDPpc + Trade + Regime_di1 + Regime_di1:Depth + GATTWTO + NoMembers + Democratization | Depth + GDP + GDPpc + Trade + Regime_di1 + Regime_di1:Depth + GATTWTO + NoMembers + Democratization
mc2 <- iop(fo2, d, inflate = "top", correlated = TRUE)
cat(sprintf("our TiOPC2: logLik %.4f rho %.4f converged %s boundary %s (published TiOPC2 -697.95)\n", mc2$loglik, mc2$rho, mc2$converged, mc2$boundary))
pstart2 <- c(mc2$theta[mc2$idx$tau], mc2$theta[mc2$idx$gamma], mc2$theta[mc2$idx$beta], mc2$rho)
old_nll2 <- e$tiopc(pstart2, Y, mc2$Xp, mc2$Z, d, weights = rep(1, nrow(d)), offsetx = rep(0, nrow(d)), offsetz = rep(0, nrow(d)))
cat(sprintf("2020 tiopc() likelihood at our TiOPC2 estimates: %.4f   ours: %.4f   diff %.2e\n", -old_nll2, mc2$loglik, -old_nll2 - mc2$loglik))
