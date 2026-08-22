## Oracle 2: idcempy (Python; Huynh, Bejar, Yadav & Mukherjee 2021) vs iop on identical rows
suppressMessages(library(iop)); library(jsonlite)
J <- fromJSON("idcempy_results.json", simplifyVector = FALSE)
getc <- function(key) { c <- J[[key]]$coefs; data.frame(term = unlist(c$index), coef = unlist(c$Coef), se = unlist(c$SE), stringsAsFactors = FALSE) }
cmp <- function(label, ours, key, map) {
  py <- getc(key); oc <- coef(ours); ose <- sqrt(diag(vcov(ours)))
  py$ours <- oc[map(py$term)]; py$ours_se <- ose[map(py$term)]
  cat(sprintf("\n== %s ==  logLik ours %.4f | idcempy %.4f  (diff %.2e)\n", label, ours$loglik, -J[[key]]$llik, ours$loglik + J[[key]]$llik))
  py$dcoef <- py$ours - py$coef; py$dse <- py$ours_se - py$se
  print(py, digits = 4, row.names = FALSE)
  cat(sprintf("max |dcoef| = %.2e   max |dse| = %.2e\n", max(abs(py$dcoef), na.rm = TRUE), max(abs(py$dse), na.rm = TRUE)))
}
## name maps: idcempy labels -> our coefficient names
mk_map <- function(lev) function(t) {
  t <- sub("^Ordered: ", "", t); t <- sub("^Inflation: int$", "infl_(Intercept)", t); t <- sub("^Inflation: ", "infl_", t)
  t[t == "cut1"] <- paste(lev[1], lev[2], sep = "|"); t[t == "cut2"] <- paste(lev[2], lev[3], sep = "|")
  t[t == "cut3"] <- if (length(lev) > 3) paste(lev[3], lev[4], sep = "|") else t[t == "cut3"]
  t
}
bp <- read.csv("bp.csv"); lev <- as.character(sort(unique(bp$rep_civwar_DV)))
op <- oprobit(rep_civwar_DV ~ logGDPpc + parliament + disaster + major_oil + major_primary, bp)
cmp("BP ordered probit", op, "bp:op", mk_map(lev))
zi <- iop(rep_civwar_DV ~ logGDPpc + parliament + disaster + major_oil + major_primary | logGDPpc + parliament + disaster + major_oil + major_primary, bp, inflate = "bottom")
cmp("BP ZiOP", zi, "bp:ziop", mk_map(lev))
tb <- read.csv("tobacco.csv"); lev <- as.character(sort(unique(tb$cig_count)))
opt <- oprobit(cig_count ~ age + grade + gender_dum, tb)
cmp("Tobacco ordered probit", opt, "tobacco:op", mk_map(lev))
zit <- iop(cig_count ~ age + grade + gender_dum | age + gender_dum, tb, inflate = "bottom")
cmp("Tobacco ZiOP (idcempy likely stuck: its nll 5060 > OP 4413)", zit, "tobacco:ziop", mk_map(lev))
eu <- read.csv("eu_sub.csv"); lev <- as.character(sort(unique(eu$EU_support_ET)))
ope <- oprobit(EU_support_ET ~ polit_trust + Xenophobia + discuss_politics + Professional + Executive + Manual + Farmer + Unemployed + rural + female + age + student + income + Educ_high + Educ_high_mid + Educ_low_mid, eu)
cmp("EU ordered probit", ope, "eu:op", mk_map(lev))
mi <- iop(EU_support_ET ~ polit_trust + Xenophobia + discuss_politics + Professional + Executive + Manual + Farmer + Unemployed + rural + female + age + student + income + Educ_high + Educ_high_mid + Educ_low_mid | discuss_politics + rural + female + age + student + EUbid_Know + EU_Know_obj + TV + Educ_high + Educ_high_mid + Educ_low_mid, eu, inflate = "middle")
cmp("EU MiOP", mi, "eu:miop", mk_map(lev))
