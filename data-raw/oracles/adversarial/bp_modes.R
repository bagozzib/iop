.libPaths(c("C:/Users/bagoz/AppData/Local/iop_lib2", .libPaths())); suppressMessages(library(iop))
data(bp)
f2 <- violence ~ loggdppc + parliament + disaster + major_oil + major_primary | loggdppc + parliament
f5 <- violence ~ loggdppc + parliament + disaster + major_oil + major_primary | loggdppc + parliament + disaster + major_oil + major_primary
op <- oprobit(violence ~ loggdppc + parliament + disaster + major_oil + major_primary, bp)
cat(sprintf("OP logLik %.3f (published -1432)\n", op$loglik))
m2 <- iop(f2, bp, inflate = "bottom"); cat(sprintf("ZiOP split(2): logLik %.3f (published -1386); gamma: %s\n", m2$loglik, paste(round(coef(m2)[m2$idx$gamma], 3), collapse = ", ")))
print(round(coef(m2), 3))
m5 <- iop(f5, bp, inflate = "bottom"); cat(sprintf("ZiOP split(5): logLik %.3f ; gamma: %s\n", m5$loglik, paste(round(coef(m5)[m5$idx$gamma], 3), collapse = ", ")))
## start the 5-var model from the 2-var solution (extra gammas = 0): must be >= -1386
st <- m5$theta; st[] <- 0
st[m5$idx$beta] <- m2$theta[m2$idx$beta]; st[m5$idx$tau] <- m2$theta[m2$idx$tau]
st[m5$idx$gamma[1:3]] <- m2$theta[m2$idx$gamma]
m5b <- iop(f5, bp, inflate = "bottom", start = st); cat(sprintf("ZiOP split(5) from split(2) start: logLik %.3f ; gamma: %s\n", m5b$loglik, paste(round(coef(m5b)[m5b$idx$gamma], 3), collapse = ", ")))
## published ZiOP split(2) coefficients as a start for the 2-var model
m2c <- iop(f2, bp, inflate = "bottom", correlated = TRUE); cat(sprintf("ZiOPC split(2): logLik %.3f rho %.3f (published -1374, rho -0.889)\n", m2c$loglik, m2c$rho))
m5c <- iop(f5, bp, inflate = "bottom", correlated = TRUE); cat(sprintf("ZiOPC split(5): logLik %.3f rho %.3f (published ZiOPC2 -1370, rho -0.912)\n", m5c$loglik, m5c$rho))
