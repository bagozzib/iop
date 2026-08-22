## PA-2012 marginal effects (Figure 3 "Female"): the published simulation-based
## changes in Pr(EU support) vs iop's first_difference at the same covariate
## profile. Profile from "Female Marginal Effects Calculations.R":
##   outcome eq: polit_trust .425, Xenophobia 0, discuss 2, occupations 0, rural 2,
##               female 0/1, age 45, student 0, income 5, Educ_high 0, high_mid 0, low_mid 1
##   inflation eq: discuss 2, rural 2, female (0/1, or held at 1 in the "Outcome" block),
##               age 45, student 0, EUbid_Know 1, EU_Know_obj 5, TV 5, educ 0/0/1
.libPaths(c("C:/Users/bagoz/AppData/Local/iop_lib2", .libPaths()))
suppressMessages({library(iop); library(foreign)})
R <- "C:/Users/bagoz/AppData/Local/Temp/claude/C--Users-bagoz-Dropbox-Methods-Projects-Underdispersion/5a991b21-e07b-4d5c-8c0d-99f71d1e833f/scratchpad/miop_rep/Main Paper Replication Files"
d <- read.dta(file.path(R, "Figure 1/MIOPC.Main.Results.dta"))
fo <- EU_support_ET ~ polit_trust + Xenophobia + discuss_politics + Professional + Executive + Manual + Farmer + Unemployed +
  rural + female + age + student + income + Educ_high + Educ_high_mid + Educ_low_mid |
  discuss_politics + rural + female + age + student + EUbid_Know + EU_Know_obj + TV + Educ_high + Educ_high_mid + Educ_low_mid
fo_op <- EU_support_ET ~ polit_trust + Xenophobia + discuss_politics + Professional + Executive + Manual + Farmer + Unemployed +
  rural + female + age + student + income + Educ_high + Educ_high_mid + Educ_low_mid
op <- oprobit(fo_op, d); m1 <- iop(fo, d, inflate = "middle"); m2 <- iop(fo, d, inflate = "middle", correlated = TRUE)
cat(sprintf("logLik OP %.3f MiOP %.3f MiOPC %.3f (rho %.3f)\n", op$loglik, m1$loglik, m2$loglik, m2$rho))
prof <- data.frame(polit_trust = .425, Xenophobia = 0, discuss_politics = 2, Professional = 0, Executive = 0, Manual = 0, Farmer = 0,
                   Unemployed = 0, rural = 2, female = 0, age = 45, student = 0, income = 5, Educ_high = 0, Educ_high_mid = 0,
                   Educ_low_mid = 1, EUbid_Know = 1, EU_Know_obj = 5, TV = 5)
pub <- function(f) { x <- read.dta(file.path(R, "Figures 2-3", f)); tapply(x[[1]], x[[2]], mean) }
cmp <- function(label, ours, f) {
  p <- pub(f); cat(sprintf("%-36s ours: %s | published sim mean: %s | max|diff| %.4f\n", label,
      paste(sprintf("%+.4f", ours), collapse = " "), paste(sprintf("%+.4f", p), collapse = " "), max(abs(ours - p))))
}
## OP: female 0 -> 1
cmp("OP female 0->1", first_difference(op, "female", 0, 1, newdata = prof, ci = "none")$diff[1:3], "OP.Marginals.female.dta")
## MiOP "both": female moves in both equations
cmp("MiOP female both", first_difference(m1, "female", 0, 1, newdata = prof, ci = "none")$diff[1:3], "MIOP.Marginals.both.female.dta")
## MiOP "outcome": inflation equation held at female = 1, outcome moves 0 -> 1
prof1 <- prof; prof1$female <- 1
fd <- first_difference(m1, "female", 1, 0, newdata = prof1, stage = "outcome", ci = "none")$diff[1:3]   # 1 -> 0 with inflation held at 1
cmp("MiOP female outcome (infl held at 1)", -fd, "MIOP.Marginals.Outcome.female.dta")
cmp("MiOPC female both", first_difference(m2, "female", 0, 1, newdata = prof, ci = "none")$diff[1:3], "MIOPC.Marginals.Both.female.dta")
fd <- first_difference(m2, "female", 1, 0, newdata = prof1, stage = "outcome", ci = "none")$diff[1:3]
cmp("MiOPC female outcome (infl held at 1)", -fd, "MIOPC.Marginals.Outcome.female.dta")
## Discuss politics 1 -> 3 (Figure 2): their DP profile has female = 1; "both" moves discuss in both
## equations; "outcome" holds the inflation equation at discuss = 2 while the outcome equation moves 1 -> 3.
## (Their script's y=1 cells for DP contain typos -- an extra 2*Executive term and discuss fixed at 3 -- so the
## published y=1 cells do not sum to zero with the others; only the y=0 and y=2 cells are comparable.)
profD <- prof; profD$female <- 1
cmp("MiOP discuss 1->3 both (female=1)", first_difference(m1, "discuss_politics", 1, 3, newdata = profD, ci = "none")$diff[1:3], "MIOP.Marginals.both.DP.dta")
profD2 <- profD; profD2$discuss_politics <- 2
a <- first_difference(m1, "discuss_politics", 2, 3, newdata = profD2, stage = "outcome", ci = "none")$diff[1:3]
b <- first_difference(m1, "discuss_politics", 2, 1, newdata = profD2, stage = "outcome", ci = "none")$diff[1:3]
cmp("MiOP discuss 1->3 outcome (infl at 2)", a - b, "MIOP.Marginals.Outcome.DP.dta")
cmp("MiOPC discuss 1->3 both (female=1)", first_difference(m2, "discuss_politics", 1, 3, newdata = profD, ci = "none")$diff[1:3], "MIOPC.Marginals.Both.DP.dta")
a <- first_difference(m2, "discuss_politics", 2, 3, newdata = profD2, stage = "outcome", ci = "none")$diff[1:3]
b <- first_difference(m2, "discuss_politics", 2, 1, newdata = profD2, stage = "outcome", ci = "none")$diff[1:3]
cmp("MiOPC discuss 1->3 outcome (infl at 2)", a - b, "MIOPC.Marginals.Outcome.DP.dta")
cmp("OP discuss 1->3 (female=1)", first_difference(op, "discuss_politics", 1, 3, newdata = profD, ci = "none")$diff[1:3], "OP.Marginals.DP.dta")
## Table 1 coefficient check (MiOPC published values)
pubc <- c(polit_trust = 0.848, Xenophobia = -0.528, discuss_politics = -0.030, Professional = -0.088, Executive = 0.116, Manual = -0.123,
          Farmer = -0.042, Unemployed = 0.109, rural = 0.028, female = 0.092, age = -0.001, student = 0.166, income = 0.068,
          Educ_high = 0.102, Educ_high_mid = 0.059, Educ_low_mid = 0.028, `1|2` = -0.613, `2|3` = 0.138,
          `infl_(Intercept)` = 0.576, infl_discuss_politics = 0.187, infl_rural = -0.082, infl_female = -0.330, infl_age = -0.006,
          infl_student = -0.301, infl_EUbid_Know = 0.395, infl_EU_Know_obj = 0.125, infl_TV = 0.044, infl_Educ_high = -0.198,
          infl_Educ_high_mid = -0.446, infl_Educ_low_mid = -0.431, rho = -0.747)
ours <- coef(m2)[names(pubc)]
cat(sprintf("\nMiOPC Table 1: max |ours - published| = %.4f (at %s)\n", max(abs(ours - pubc)), names(pubc)[which.max(abs(ours - pubc))]))
print(round(cbind(published = pubc, ours = ours, diff = ours - pubc), 3))
