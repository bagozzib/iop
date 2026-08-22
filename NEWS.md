# iop 0.1.0

First release. `iop` estimates ordered probit and ordered logit models whose
outcome has an inflated category, together with the plain ordered models, on
one engine with one set of methods.

## Estimators

* `oprobit()`, `ologit()`: ordered probit / logit, with survey weights,
  offsets, partial proportional-odds (non-parallel) effects via `parallel =`,
  and analytic, robust, or cluster-robust standard errors.
* `iop()`: inflated ordered probit for any single inflated category
  (`inflate = "bottom" | "middle" | "top"` or a category label), the
  zero-/middle-/top-inflated ordered probit of Harris and Zhao (2007),
  Bagozzi and Mukherjee (2012), and Bagozzi, Joo and Mukherjee (2024), with
  optional correlated errors (`correlated = TRUE`).
* `iol()`: the inflated ordered logit counterpart.
* All four share the formula interface `y ~ x1 + x2 | z1 + z2`, a C++
  likelihood with analytic gradients (a deterministic Gauss--Legendre
  bivariate-normal algorithm for the correlated form), column-scaled
  quasi-Newton optimization with an exact-Hessian Newton polish, and one S3
  class (`"iord"`) for every method.

## Inference and comparison

* `summary()`, `confint()`, `vcov(scale = "natural" | "internal")`;
  `se = "analytic" | "robust" | "cluster"`.
* `vuong()` (raw, AIC-, BIC-corrected), `lr_test()` for nested pairs,
  `inflation_test()` (inflated vs plain ordered, refit internally),
  `compare_models()`.

## Quantities of interest and diagnostics

* `ame()`: average marginal effects (derivatives for continuous covariates,
  discrete changes for 0/1 covariates and factor levels) on every category
  and on the regime probability, with delta-method intervals; `plot()`
  methods for `ame()` and `first_difference()` tables.
* `predict(se.fit = TRUE)`: delta-method standard errors for predicted
  probabilities.
* `parallel_test()`: likelihood-ratio tests of the parallel-regression
  assumption term by term and jointly; `parallel = "auto"` relaxes terms
  automatically (forward `autofit`).
* `fe_correction = "jackknife"`: split-panel jackknife bias correction of
  the common parameters in fixed-effects fits (Dhaene and Jochmans 2015).

* `predict()` types: category probabilities, modal class, ordered-stage
  probabilities, regime and inflation probabilities, posterior probability of
  being an inflated case, linear predictors.
* `first_difference()` by category and regime, by stage (`"both"`,
  `"outcome"`, `"inflation"`), at a profile or averaged over the data, with
  delta-method or simulation intervals.
* `simulate()` for DHARMa-style simulated-residual diagnostics; `riop()`
  draws data from the model's DGP.
* Panels: unit random intercepts by adaptive Gauss--Hermite quadrature
  (`re =`, optionally also in the inflation equation with `re_inflation =
  TRUE`; `ranef()` for the empirical-Bayes unit effects, marginal and
  conditional predictions), unit fixed effects as dummies (`fe =`,
  `fe_inflation = TRUE`; units without identifying variation dropped with a
  message; incidental-parameters warning for short panels), and the
  `mundlak()` correlated-random-effects helper (both equations). A Monte
  Carlo (`inst/mc/`) documents the trade-off: with a covariate correlated with
  the unit effect, unit dummies are biased +26/+11/+5/+2.5 percent at T =
  4/8/16/32, a random intercept +21/+11/+6/+3 percent, pooled +12 percent,
  Mundlak within 0.3 percent.
* broom `tidy()`/`glance()`/`augment()`; texreg `extract()`.

## Data

* `bp` (Besley and Persson 2009 political-violence panel, as in Bagozzi et
  al. 2015), `pta` (Baccini, Dur and Elsig 2015 escape-flexibility data, as in
  Bagozzi, Joo and Mukherjee 2024), `repression` (Girod, Stewart and Walters
  2018 repression-of-campaigns data, as in the same article's appendix).

## Documentation

* Four vignettes: `vignette("iop")` (getting started), `vignette("quantities")`
  (predicted probabilities, first differences, average marginal effects,
  tables, diagnostics), `vignette("panels")` (random intercepts, fixed effects
  and the jackknife, the Mundlak device, the Monte Carlo), and
  `vignette("model")` (likelihood, identification, estimation, boundary cases,
  tests, validation).
* A package overview page (`?"iop-package"`) indexing every function; examples
  on every method page; `@family` cross-references between related pages; a
  pkgdown site configuration (`_pkgdown.yml`) and GitHub Actions workflows for
  `R CMD check` and the site.

## Robustness (adversarial pass)

* With `fe =`, a covariate that does not vary within units is refused with a
  message that names it (it is an exact linear combination of the unit
  dummies); previously the generic rank check blamed an arbitrary dummy
  column. The same check applies to the inflation equation with
  `fe_inflation = TRUE`.
* The boundary flag distinguishes its two inflation cases in the warning: a
  split that collapses to the plain ordered model (every regime probability
  at 1) and a quasi-separated split (a few units at regime probability 0, the
  rest at 1, coefficients not finite).
* `fe_correction = "jackknife"` stores the two half-panel coefficient vectors,
  log-likelihoods, sizes, and dropped-unit counts in `object$jackknife`, so
  the correction can be inspected before it is reported.

* Formulas with transformed terms (`poly()`, `ns()`, `scale()`, `I()`,
  interactions, expression responses) are built from per-equation model frames
  so that `predict()` on new data uses the fitted bases (`predvars`); constant
  or collinear covariates are rejected with a clear message; unused factor
  levels are dropped.
* Inflated fits are multi-start (binary-model starts at several slope scales
  and signs, flat high-regime starts, and the ordered baseline); the
  log-likelihood reached from every start is stored in `$start_logliks`. This
  finds the second likelihood mode of the Besley--Persson ZiOP/ZiOPC with the
  full inflation equation (published ZiOPC2: -1,370, rho -0.912).
* The degenerate-inflation diagnostic is based on the fitted regime
  probabilities (all at 0/1), not on coefficient magnitudes.
* `lr_test()` refuses pairs that differ in link, inflated category, or
  random-intercept structure.

## Validation

* Bivariate-normal probabilities agree with `pbivnorm` and `mvtnorm` to
  1e-13; analytic gradients agree with numerical differentiation in every
  model configuration.
* `oprobit()`/`ologit()` reproduce `MASS::polr`, `ordinal::clm`, and
  `VGAM::vglm(cumulative(parallel = FALSE))` (coefficients, cutpoints,
  log-likelihoods, robust and cluster-robust SEs via `sandwich`); their
  random-intercept versions reproduce `ordinal::clmm(nAGQ = 15)`.
* `iop()` reproduces Table 1 of Bagozzi, Hill, Moore and Mukherjee (2015) on
  the bundled `bp` data (OP, ZiOP, ZiOPC, ZiOPC2 log-likelihoods and rho),
  Table 1 and the marginal-effects figures of Bagozzi and Mukherjee (2012;
  MiOP and MiOPC, to the third decimal), and the TiOP/TiOPC log-likelihoods of
  Bagozzi, Joo and Mukherjee (2024; Table 1 and appendix Table A.5) -- the
  original likelihood code of each paper evaluated at `iop`'s estimates equals
  `iop`'s log-likelihood to machine precision -- and matches the Python
  `idcempy` implementation (ZiOP, MiOP) where that implementation converges.
