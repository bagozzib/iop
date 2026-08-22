library(foreign)
set.seed(42)
bp <- read.dta("bp_exact_for_analysis.dta"); bp <- bp[complete.cases(bp[, c("rep_civwar_DV","logGDPpc","parliament","disaster","major_oil","major_primary")]), ]
write.csv(bp[, c("rep_civwar_DV","logGDPpc","parliament","disaster","major_oil","major_primary")], "bp.csv", row.names = FALSE)
eu <- read.dta("EUKnowledge.dta")
vars <- c("EU_support_ET","polit_trust","Xenophobia","discuss_politics","Professional","Executive","Manual","Farmer","Unemployed","rural","female","age","student","income","Educ_high","Educ_high_mid","Educ_low_mid","EUbid_Know","EU_Know_obj","TV")
eu <- eu[complete.cases(eu[, vars]), vars]
eu <- eu[sample(nrow(eu), 2500), ]
write.csv(eu, "eu_sub.csv", row.names = FALSE)
tb <- read.csv("tobacco_cons.csv")
cat("tobacco rows:", nrow(tb), "\n"); print(table(tb$cig_count)); print(names(tb))
tb <- tb[complete.cases(tb), ]
write.csv(tb, "tobacco.csv", row.names = FALSE)
cat("bp", nrow(bp), "eu_sub", nrow(eu), "tobacco", nrow(tb), "\n")
