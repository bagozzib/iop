#' iop: Inflated Ordered Probit and Logit Models
#'
#' Ordered probit and logit regression for outcomes with an inflated category:
#' a single ordered category that mixes observations from the ordered process
#' with observations from a distinct split-population process. The package
#' provides the standard ordered probit and logit ([oprobit()], [ologit()]),
#' the inflated ordered probit with optional correlated errors ([iop()]), the
#' inflated ordered logit ([iol()]), partial proportional-odds (non-parallel)
#' variants of each, and one set of methods for all of them: robust and
#' cluster-robust standard errors, predicted probabilities by regime,
#' first differences, model comparison ([vuong()], [compare_models()]),
#' simulation for residual diagnostics, and broom/texreg integration.
#'
#' @keywords internal
#' @useDynLib iop, .registration = TRUE
#' @importFrom Rcpp sourceCpp
#' @importFrom stats model.frame model.matrix model.response delete.response terms reformulate
#' @importFrom stats glm.fit binomial optim nlminb make.link
#' @importFrom stats nobs predict confint fitted residuals coef logLik AIC BIC vcov simulate
#' @importFrom stats pnorm qnorm dnorm plogis qlogis dlogis pchisq qchisq printCoefmat
#' @importFrom stats complete.cases na.omit cov var sd quantile setNames rnorm runif update
#' @importFrom stats na.pass weighted.mean
#' @importFrom graphics plot lines points abline barplot legend
"_PACKAGE"
