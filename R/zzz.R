## Optional texreg integration (screenreg / texreg / htmlreg). texreg is in
## Suggests; its extract() method is registered on load only when texreg is
## installed, wrapped so a registration hiccup can never block loading. The S3
## class vectors are registered with setOldClass() so S4 dispatch on the
## texreg generic reaches the shared "iord" method from every estimator class.
## modelsummary users are served by the broom methods in broom.R (texreg also
## falls back to those when no extract method is found).

.extract_iord <- function(model, include.cutpoints = TRUE, include.fe = FALSE, ...) {
  s <- summary(model); ct <- s$coefficients
  keep <- rep(TRUE, nrow(ct))
  if (!include.cutpoints) keep <- keep & s$block != "cutpoint"
  if (!include.fe) keep <- keep & s$block != "fixed effect"
  nm <- rownames(ct)[keep]; bl <- s$block[keep]
  nm <- ifelse(bl == "inflation", paste0("Inflation: ", sub("^infl_", "", nm)),
               ifelse(bl == "cutpoint", paste0("Cut ", nm),
               ifelse(bl == "random", paste0("SD ", nm), nm)))
  nw <- if (is.null(model$nobs_weighted)) model$n else model$nobs_weighted
  gof <- c(-2 * model$loglik + 2 * model$df, -2 * model$loglik + log(nw) * model$df, model$loglik, model$n)
  gofn <- c("AIC", "BIC", "Log Likelihood", "Num. obs.")
  gofd <- c(TRUE, TRUE, TRUE, FALSE)
  if (model$inflated) {
    gof <- c(gof, stats::weighted.mean(model$y == model$k, model$weights))
    gofn <- c(gofn, "Share in inflated cat."); gofd <- c(gofd, TRUE)
  }
  ## the fit-quality flags travel with the table (drop with omit.gof if unwanted)
  gof <- c(gof, as.numeric(isTRUE(model$converged)), as.numeric(isTRUE(model$boundary) || isTRUE(model$ill_conditioned)))
  gofn <- c(gofn, "Converged", "Boundary/ill-conditioned"); gofd <- c(gofd, FALSE, FALSE)
  texreg::createTexreg(coef.names = nm, coef = unname(ct[keep, 1L]), se = unname(ct[keep, 2L]),
                       pvalues = unname(ct[keep, 4L]), gof.names = gofn, gof = gof, gof.decimal = gofd)
}

.onLoad <- function(libname, pkgname) {
  .iop_me_register()                                 # marginaleffects accepts the fits (interop.R)
  tryCatch({
    for (cl in c("oprobit", "ologit", "iop", "iol")) methods::setOldClass(c(cl, "iord"))
  }, error = function(e) invisible())
  if (!requireNamespace("texreg", quietly = TRUE)) return(invisible())
  tryCatch(methods::setMethod(texreg::extract, "iord", .extract_iord), error = function(e) invisible())
}
