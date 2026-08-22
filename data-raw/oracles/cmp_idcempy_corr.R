suppressMessages(library(iop)); library(jsonlite)
J <- fromJSON("idcempy_corr_results.json", simplifyVector = FALSE)
bp <- read.csv("bp_600.csv")
xv <- c("logGDPpc","parliament","disaster","major_oil","major_primary")
fo <- as.formula(paste("rep_civwar_DV ~", paste(xv, collapse = "+"), "|", paste(xv, collapse = "+")))
m0 <- iop(fo, bp, inflate = "bottom")
mc <- iop(fo, bp, inflate = "bottom", correlated = TRUE)
py <- J[["bp600:ziopc"]]; c <- py$coefs
tab <- data.frame(term = unlist(c$index), idcempy = unlist(c$Coef), idcempy_se = unlist(c$SE))
map <- function(t) { t <- sub("^Ordered: ", "", t); t <- sub("^Inflation: int$", "infl_(Intercept)", t); t <- sub("^Inflation: ", "infl_", t); t[t=="cut1"] <- "0|1"; t[t=="cut2"] <- "1|2"; t }
tab$ours <- coef(mc)[map(tab$term)]; tab$ours_se <- sqrt(diag(vcov(mc)))[map(tab$term)]
cat(sprintf("ZiOPC bp600: logLik ours %.4f (uncorrelated %.4f) | idcempy %.4f ; rho ours %.4f\n", mc$loglik, m0$loglik, -py$llik, mc$rho))
print(tab, digits = 4, row.names = FALSE)
cat("(idcempy cut2 is the log-increment parameter; ours is the cutpoint)\n")
