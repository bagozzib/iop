# iop 0.1.0.9000

* Fits work with the `marginaleffects` package: `predictions()`,
  `comparisons()`, `slopes()` and their averages.
* `estfun()` and `bread()` methods for the `sandwich` package, and an
  `llobs()` method for the non-degenerate Vuong test in `micsr`.
* Accessor methods for `insight`, and `model_parameters()` for `parameters`.
* New vignettes: choosing between plain and inflated models, and using fits with
  other packages.
* `predict(type = "prob_outcome")` for a fit with correlated errors now returns
  P(y = j | ordered regime). It returned the probabilities of the ordered
  equation alone, which are different when the correlation is not zero.
* Fits with `split = "category"` and `correlated = TRUE`: the jackknife
  correction kept only the smallest correlation when it recomputed the fitted
  probabilities, and `glance()` failed. Both are fixed.
* Delta-method standard errors of `ame()`, `first_difference()` and
  `predict(se.fit = TRUE)` no longer depend on the units of the covariates. They
  were too small for covariates with very large values, such as income in dollars.
* `BIC()` and `compare_models()` use the weight total for weighted fits, as
  `summary()` and `glance()` do.
* `predict()` and the functions built on it accept character covariates and
  `factor()` terms when the new data contain only some of the levels.
* `offset()` in a formula, which was ignored, is now an error. Use the `offset`
  and `offset_inflation` arguments.
* `lr_test()` stops when one model is not a special case of the other, and when
  only one of the two has a random intercept.
* `mundlak()` adds no unit mean for a covariate that is constant within every unit.
* The covariance of a jackknife-corrected fit is evaluated at the corrected
  estimates.
* `tidy()` has a `vcov` argument.
* Fits with `correlated = TRUE` no longer stop with "missing value where TRUE/FALSE
  needed" when the correlation ends at its bound; the fit is returned and flagged.
* Documentation: the parametric-bootstrap test is described as asymptotically
  valid, and the Hessian as a numerical Jacobian of the analytic gradient.

# iop 0.1.0

First release. `iop` estimates ordered probit and ordered logit models whose
outcome has an inflated category, together with the plain ordered models, with
one set of methods.

## Estimators

* `oprobit()` and `ologit()`: ordered probit and logit.
* `iop()` and `iol()`: inflated ordered probit and logit for any single inflated
  category (`inflate = "bottom" | "middle" | "top"` or a category label), after
  Harris and Zhao (2007), Bagozzi and Mukherjee (2012), and Bagozzi, Joo and
  Mukherjee (2024). `correlated = TRUE` adds correlated errors to the probit.
* `split = "category"`: a splitting equation for each non-inflated category
  (Brown, Harris and Spencer 2020).
* Partial proportional odds with `parallel =`, including automatic selection
  with `parallel = "auto"`.
* Frequency weights, and offsets in either equation.

## Panels

* Random intercepts (`re =`, `re_inflation =`) by adaptive Gauss--Hermite
  quadrature, with `ranef()`.
* Unit fixed effects (`fe =`, `fe_inflation =`), with the split-panel jackknife
  bias correction (`fe_correction = "jackknife"`).
* `mundlak()` for correlated random effects.

## Inference and comparison

* Model-based, robust, cluster-robust and bootstrap standard errors (`se =`,
  `cluster =`), `summary()`, `confint()`, `vcov()`, `update()`.
* `inflation_test()`: an inflated model against its plain counterpart, with an
  optional parametric-bootstrap likelihood-ratio test.
* `split_test()`: a common splitting equation against category-specific ones.
* `vuong()`, `lr_test()`, `parallel_test()`, `compare_models()` and
  `classification()`.
* Fits report boundary solutions and ill-conditioned information matrices; see
  "Diagnostics and fixed thresholds" in `?iop`.

## Quantities of interest

* `predict()` for category, regime, posterior and cumulative probabilities, with
  delta-method standard errors.
* `first_difference()` and `ame()`, for the whole model or one equation, with
  `plot()` methods.
* `diord()`, `piord()`, `qiord()`, `riord()`, `riop()` and `simulate()`.
* `tidy()`, `glance()` and `augment()` for `broom`, and `extract()` for `texreg`.

## Data and documentation

* Data sets `bp`, `pta` and `repression`.
* Vignettes on getting started, quantities of interest, panel data, and the
  model and its estimation.
* Monte Carlo studies in `inst/mc`.
