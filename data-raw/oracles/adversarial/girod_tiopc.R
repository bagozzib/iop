.libPaths(c("C:/Users/bagoz/AppData/Local/iop_lib2", .libPaths())); suppressMessages({library(iop); library(foreign)})
A <- "C:/Users/bagoz/Dropbox/Methods Projects/Underdispersion/Ordered/TIOP/Replication Files/Appendix"
e <- new.env(); suppressMessages({ sys.source(file.path(A, "OP_Model.R"), envir = e); sys.source(file.path(A, "ZMTIOP_Model.R"), envir = e); sys.source(file.path(A, "ZMTIOPC_Model.R"), envir = e) })
data(repression); r <- repression; r$interaction <- r$negxpol * r$oilrent
c1 <- iop(repression ~ negxpol * oilrent | dom_media + civil_war, r, inflate = "top", correlated = TRUE)
cat(sprintf("ours TiOPC1 Girod: logLik %.4f rho %.4f boundary %s converged %s | uncorrelated %.4f\n", c1$loglik, c1$rho, c1$boundary, c1$converged, c1$loglik_uncorrelated))
cat("start logliks:", round(c1$start_logliks, 3), "\n")
print(round(coef(c1), 3))
t0 <- Sys.time()
old <- e$iopc(repression ~ negxpol + oilrent + interaction | dom_media + civil_war, data = r, type = "tiopc")
cat(sprintf("2020 iopc(): logLik %.4f rho %.4f  (%.1f min)\n", old$ll, old$coefficients$rho, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
print(lapply(old$coefficients, function(v) round(unlist(v), 3)))
