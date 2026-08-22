.libPaths(c("C:/Users/bagoz/AppData/Local/iop_lib2", .libPaths())); suppressMessages({library(iop); library(foreign); library(mvtnorm)})
A <- "C:/Users/bagoz/Dropbox/Methods Projects/Underdispersion/Ordered/TIOP/Replication Files/Appendix"
e <- new.env(); suppressMessages(sys.source(file.path(A, "ZMTIOPC_Model.R"), envir = e))
data(repression); r <- repression
c1 <- iop(repression ~ negxpol * oilrent | dom_media + civil_war, r, inflate = "top", correlated = TRUE)
ps <- c(c1$theta[c1$idx$tau], c1$theta[c1$idx$gamma], c1$theta[c1$idx$beta], c1$rho)
cat("ps:", round(ps, 4), "\n"); cat("dims X", dim(c1$Xp), "Z", dim(c1$Z), "Y range", range(r$repression), "table", table(r$repression), "\n")
res <- tryCatch(e$tiopc(ps, r$repression, c1$Xp, c1$Z, r, weights = rep(1, nrow(r)), offsetx = rep(0, nrow(r)), offsetz = rep(0, nrow(r))),
                error = function(err) { cat("ERROR:", conditionMessage(err), "\n"); NULL })
cat("2020 tiopc nll:", res, " ours:", -c1$loglik, "\n")
## replicate their likelihood by hand with our pbvn to locate the failing cell
Y <- r$repression; X <- c1$Xp; Z <- c1$Z; y.cat <- 4; tau <- rep(1, 4); for (i in 1:3) tau[i] <- ifelse(i == 1, ps[i], tau[i-1] + exp(ps[i]))
gamma <- ps[4:6]; beta <- ps[7:9]; rho <- ps[10]; ZG <- Z %*% gamma; XB <- X %*% beta
cat("tau:", tau, " rho:", rho, "\n")
bad <- which(!is.finite(ZG) | !is.finite(XB)); cat("non-finite linear predictors:", length(bad), "\n")
## mvtnorm pmvnorm with rho near? try one cell
print(tryCatch(pmvnorm(mean = c(0, 0), lower = c(-Inf, -Inf), upper = c(ZG[1], XB[1] - tau[3]), sigma = matrix(c(1, rho, rho, 1), 2)), error = function(err) conditionMessage(err)))
