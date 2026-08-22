## Oracle 3: FPA-2024 TiOP / TiOPC (Bagozzi, Joo & Mukherjee 2024, Table 1 spec) --
## the Feb-2020 scripts' estimates (old_tiop_results.rds) vs iop() on the same data.
suppressMessages({library(iop); library(foreign)})
A <- "C:/Users/bagoz/Dropbox/Methods Projects/Underdispersion/Ordered/TIOP/Replication Files/Appendix"
d <- read.dta(file.path(A, "flexibility_depth_compatable.dta"))
old <- readRDS("tiop_old/old_tiop_results.rds")
cat("old fits available:", names(old), "\n")
vars <- c("EscapeFlexibility","Depth","GDP","GDPpc","Trade","Regime_di1","GATTWTO","NoMembers","Democratization")
d <- d[complete.cases(d[, vars]), vars]
cat("N =", nrow(d), " y:"); print(table(d$EscapeFlexibility))
fo_out <- EscapeFlexibility ~ Depth + GDP + GDPpc + Trade + Regime_di1 + Regime_di1:Depth + GATTWTO + NoMembers + Democratization
show <- function(label, ours, oldfit) {
  oc <- oldfit$coefficients
  oldvec <- c(unlist(oc$ordered), unlist(oc$cutpoints), unlist(oc$inflation), if (!is.null(oc$rho)) oc$rho)
  cat(sprintf("\n== %s ==  logLik ours %.4f | old %.4f (diff %.2e)\n", label, ours$loglik, oldfit$ll, ours$loglik - oldfit$ll))
  cat("old coefficient blocks:", names(oc), " lengths:", sapply(oc, length), "\n")
  print(round(coef(ours), 4))
  print(lapply(oc, function(v) round(unlist(v), 4)))
  invisible(NULL)
}
op <- oprobit(fo_out, d)
cat("OP: ours", op$loglik, " old", old$op$ll, "\n")
t1 <- iop(update(fo_out, . ~ . | GDP + GDPpc + Regime_di1 + Democratization), d, inflate = "top")
show("TiOP 1", t1, old$tiop1)
t2 <- iop(update(fo_out, . ~ . | Depth + GDP + GDPpc + Trade + Regime_di1 + Regime_di1:Depth + GATTWTO + NoMembers + Democratization), d, inflate = "top")
show("TiOP 2", t2, old$tiop2)
if (!is.null(old$tiopc1)) {
  c1 <- iop(update(fo_out, . ~ . | GDP + GDPpc + Regime_di1 + Democratization), d, inflate = "top", correlated = TRUE)
  show("TiOPC 1", c1, old$tiopc1); cat("rho ours", c1$rho, "\n")
}
if (!is.null(old$tiopc2)) {
  c2 <- iop(update(fo_out, . ~ . | Depth + GDP + GDPpc + Trade + Regime_di1 + Regime_di1:Depth + GATTWTO + NoMembers + Democratization), d, inflate = "top", correlated = TRUE)
  show("TiOPC 2", c2, old$tiopc2); cat("rho ours", c2$rho, "\n")
}
cat("\nPublished (script comments, N=559): OP -724.45 | TiOP1 -704.11 | TiOP2 -698.77 | TiOPC1 -704.11 | TiOPC2 -697.95\n")
