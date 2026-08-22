## make_data.R -- build the bundled example datasets from their public
## replication archives. Run from the package root; the raw files are NOT part
## of the package (sizes / archive terms), so set RAW to a local folder holding:
##   bp_exact_for_analysis.dta   Besley & Persson (2009) as used by Bagozzi, Hill,
##                               Moore & Mukherjee (2015, JCR); public copy in the
##                               idcempy repository (github.com/hknd23/idcempy/data)
##   flexibility_depth_compatable.dta   Baccini, Dur & Elsig (2015, ISQ) as used by
##                               Bagozzi, Joo & Mukherjee (2024, FPA); FPA replication
##                               archive (Harvard Dataverse)
##   GSW_updated.dta             Girod, Stewart & Walters (2018, CMPS) as used by
##                               Bagozzi, Joo & Mukherjee (2024, FPA appendix); same archive
## Only the analysis variables of the published specifications are kept.
RAW <- Sys.getenv("IOP_RAW", "C:/Users/bagoz/Dropbox/Methods Projects/Underdispersion/Ordered/TIOP/Replication Files/Appendix")
BPF <- Sys.getenv("IOP_BP", "C:/Users/bagoz/AppData/Local/Temp/claude/C--Users-bagoz-Dropbox-Methods-Projects-Underdispersion/5a991b21-e07b-4d5c-8c0d-99f71d1e833f/scratchpad/oracle/bp_exact_for_analysis.dta")
library(foreign)
## ASCII transliteration of the few accented names (iconv TRANSLIT is not portable)
ascii <- function(x) {
  x <- as.character(x)
  if (any(!validUTF8(x))) x <- iconv(x, "latin1", "UTF-8")   # Stata (<= v13) strings are latin1
  from <- c("é","è","ê","à","á","â","ç","ñ","ü","ö","ä","í","ó","ô","ú","É","Ö","Ü","Á")
  to   <- c("e","e","e","a","a","a","c","n","u","o","a","i","o","o","u","E","O","U","A")
  for (i in seq_along(from)) x <- gsub(from[i], to[i], x, fixed = TRUE)
  bad <- grepl("[^\x01-\x7F]", x, perl = TRUE)
  if (any(bad)) stop("non-ASCII strings remain: ", paste(unique(x[bad]), collapse = "; "))
  x
}
lab <- function(d, v) { l <- attr(d, "var.labels"); setNames(l, names(d))[v] }

## 1. bp: political violence (none / repression / civil war), 1976-1996
b <- read.dta(BPF)
print(lab(b, c("rep_civwar_DV","logGDPpc","parliament","disaster","major_oil","major_primary")))
bv <- c("country","year","rep_civwar_DV","logGDPpc","parliament","disaster","major_oil","major_primary")
b <- b[complete.cases(b[, bv[-(1:2)]]), bv]
bp <- data.frame(country = ascii(b$country), year = as.integer(b$year),
                 violence = factor(b$rep_civwar_DV, levels = 0:2, labels = c("none", "repression", "civil war"), ordered = TRUE),
                 loggdppc = b$logGDPpc, parliament = as.integer(b$parliament), disaster = b$disaster,
                 major_oil = as.integer(b$major_oil), major_primary = as.integer(b$major_primary),
                 stringsAsFactors = FALSE)
rownames(bp) <- NULL
cat("bp:", dim(bp), "\n"); print(table(bp$violence))

## 2. pta: escape-flexibility provisions in preferential trade agreements
p <- read.dta(file.path(RAW, "flexibility_depth_compatable.dta"))
print(lab(p, c("EscapeFlexibility","Depth","GDP","GDPpc","Trade","Regime_di1","GATTWTO","NoMembers","Democratization")))
pv <- c("name","year","EscapeFlexibility","Depth","GDP","GDPpc","Trade","Regime_di1","GATTWTO","NoMembers","Democratization")
p <- p[complete.cases(p[, pv[-(1:2)]]), pv]
pta <- data.frame(agreement = ascii(p$name), year = as.integer(p$year),
                  flexibility = as.integer(p$EscapeFlexibility), depth = p$Depth, gdp = p$GDP, gdppc = p$GDPpc,
                  trade = p$Trade, democracy = as.integer(p$Regime_di1), gattwto = as.integer(p$GATTWTO),
                  members = as.integer(p$NoMembers), democratization = as.integer(p$Democratization),
                  stringsAsFactors = FALSE)
rownames(pta) <- NULL
cat("pta:", dim(pta), "\n"); print(table(pta$flexibility))

## 3. repression: state repression of nonviolent campaigns
g <- read.dta(file.path(RAW, "GSW_updated.dta"))
print(lab(g, c("repression","negxpol","l1oilr_pc_log","dom_media","ucdp_type3","nonviolentany","campaign","location")))
g <- subset(g, nonviolentany > 0)
gv <- c("campaign","location","year","repression","negxpol","l1oilr_pc_log","dom_media","ucdp_type3")
g <- g[complete.cases(g[, gv[-(1:3)]]), gv]
repression <- data.frame(campaign = ascii(g$campaign), country = ascii(g$location), year = as.integer(g$year),
                         repression = as.integer(g$repression), negxpol = g$negxpol, oilrent = g$l1oilr_pc_log,
                         dom_media = g$dom_media, civil_war = as.integer(g$ucdp_type3), stringsAsFactors = FALSE)
rownames(repression) <- NULL
cat("repression:", dim(repression), "\n"); print(table(repression$repression))

dir.create("data", showWarnings = FALSE)
save(bp, file = "data/bp.rda", compress = "xz")
save(pta, file = "data/pta.rda", compress = "xz")
save(repression, file = "data/repression.rda", compress = "xz")
print(file.info(list.files("data", full.names = TRUE))[, "size", drop = FALSE])
