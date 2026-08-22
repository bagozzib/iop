## Oracle 1: PA-2012 MiOP / MiOPC (Bagozzi & Mukherjee 2012, Table 1) on the
## published estimation sample. MIOPC.Main.Results.dta is Dataset.Expanded after
## na.omit plus the predicted P(inflated) computed from the PUBLISHED MiOP and
## MiOPC estimates -> a direct numeric target for predict(type = "inflated").
suppressMessages({library(iop); library(foreign)})
d <- read.dta("C:/Users/bagoz/AppData/Local/Temp/claude/C--Users-bagoz-Dropbox-Methods-Projects-Underdispersion/5a991b21-e07b-4d5c-8c0d-99f71d1e833f/scratchpad/miop_rep/Main Paper Replication Files/Figure 1/MIOPC.Main.Results.dta")
cat("N =", nrow(d), " y table:"); print(table(d$EU_support_ET))
print(names(d))
fo <- EU_support_ET ~ polit_trust + Xenophobia + discuss_politics + Professional + Executive + Manual + Farmer + Unemployed +
  rural + female + age + student + income + Educ_high + Educ_high_mid + Educ_low_mid |
  discuss_politics + rural + female + age + student + EUbid_Know + EU_Know_obj + TV + Educ_high + Educ_high_mid + Educ_low_mid
t0 <- Sys.time()
m_op <- oprobit(EU_support_ET ~ polit_trust + Xenophobia + discuss_politics + Professional + Executive + Manual + Farmer + Unemployed +
  rural + female + age + student + income + Educ_high + Educ_high_mid + Educ_low_mid, data = d)
m1 <- iop(fo, data = d, inflate = "middle", maxit = 5000); cat("MiOP fit:", format(Sys.time() - t0), " logLik", m1$loglik, " conv", m1$converged, "\n")
m2 <- iop(fo, data = d, inflate = "middle", correlated = TRUE, maxit = 5000); cat("MiOPC fit:", format(Sys.time() - t0), " logLik", m2$loglik, " rho", m2$rho, " conv", m2$converged, "\n")
cat("OP logLik", m_op$loglik, "\n")
print(summary(m2))
## targets stored from the published estimates
pcol1 <- grep("^Prob.Infl.MIOP$|^Prob_Infl_MIOP$", names(d), value = TRUE); pcol2 <- grep("^Prob.Infl.MIOPC$|^Prob_Infl_MIOPC$", names(d), value = TRUE); cat("prob cols:", pcol1, pcol2, "
")
if (length(pcol1)) {
  p1 <- predict(m1, type = "inflated")
  cat(sprintf("MiOP  P(inflated): corr with published = %.6f, max abs diff = %.2e, mean diff = %.2e\n",
              cor(p1, d[[pcol1]]), max(abs(p1 - d[[pcol1]])), mean(p1 - d[[pcol1]])))
}
p2 <- predict(m2, type = "inflated")
cat(sprintf("MiOPC P(inflated): corr with published = %.6f, max abs diff = %.2e, mean diff = %.2e\n",
            cor(p2, d[[pcol2]]), max(abs(p2 - d[[pcol2]])), mean(p2 - d[[pcol2]])))
## the 2012 code's own MiOP / MiOPC likelihood evaluated at OUR estimates, to pin the likelihood definition
MIOPC2012 <- function(b, data, rho = NULL) {
  y <- data$EU_support_ET
  z <- as.matrix(data[, c("polit_trust","Xenophobia","discuss_politics","Professional","Executive","Manual","Farmer","Unemployed","rural","female","age","student","income","Educ_high","Educ_high_mid","Educ_low_mid")])
  x <- cbind(1, as.matrix(data[, c("discuss_politics","rural","female","age","student","EUbid_Know","EU_Know_obj","TV","Educ_high","Educ_high_mid","Educ_low_mid")]))
  tau2 <- b[1]; tau3 <- b[2]; B <- b[3:14]; G <- b[15:30]
  XB <- as.numeric(x %*% B); ZG <- as.numeric(z %*% G)
  if (is.null(rho)) {
    ll <- ifelse(y == 1, log(pnorm(XB) * pnorm(tau2 - ZG)),
          ifelse(y == 2, log((1 - pnorm(XB)) + pnorm(XB) * (pnorm(tau3 - ZG) - pnorm(tau2 - ZG))),
                         log(pnorm(XB) * (1 - pnorm(tau3 - ZG)))))
  } else {
    P2 <- function(a, b, r) iop:::pbvn_cpp(a, b, r)
    ll <- ifelse(y == 1, log(P2(XB, tau2 - ZG, -rho)),
          ifelse(y == 2, log((1 - pnorm(XB)) + P2(XB, tau3 - ZG, -rho) - P2(XB, tau2 - ZG, -rho)),
                         log(P2(XB, ZG - tau3, rho))))
  }
  sum(ll)
}
b1 <- c(m1$cutpoints, coef(m1)[grep("^infl_", names(coef(m1)))], coef(m1)[1:16])
cat("2012-likelihood at our MiOP estimates:", MIOPC2012(b1, d), " vs ours", m1$loglik, "\n")
b2 <- c(m2$cutpoints, coef(m2)[grep("^infl_", names(coef(m2)))], coef(m2)[1:16])
cat("2012-likelihood at our MiOPC estimates:", MIOPC2012(b2, d, rho = m2$rho), " vs ours", m2$loglik, "\n")
saveRDS(list(op = m_op, miop = m1, miopc = m2), "pa2012_fits.rds")
