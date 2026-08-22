# Package index

## Package overview

- [`iop-package`](https://bagozzib.github.io/iop/reference/iop-package.md)
  : iop: Inflated Ordered Probit and Logit Models

## Estimators

One formula interface (`y ~ x | z`), one class, one set of methods.

- [`oprobit()`](https://bagozzib.github.io/iop/reference/ordered.md)
  [`ologit()`](https://bagozzib.github.io/iop/reference/ordered.md) :
  Ordered probit and ordered logit regression
- [`iop()`](https://bagozzib.github.io/iop/reference/inflated.md)
  [`iol()`](https://bagozzib.github.io/iop/reference/inflated.md) :
  Inflated ordered probit and inflated ordered logit regression

## Inference and summaries

- [`summary(`*`<iord>`*`)`](https://bagozzib.github.io/iop/reference/summary.iord.md)
  : Summarize an ordered / inflated ordered fit
- [`vcov(`*`<iord>`*`)`](https://bagozzib.github.io/iop/reference/vcov.iord.md)
  : Covariance matrix of an ordered / inflated ordered fit
- [`confint(`*`<iord>`*`)`](https://bagozzib.github.io/iop/reference/confint.iord.md)
  : Confidence intervals for an ordered / inflated ordered fit
- [`update(`*`<iord>`*`)`](https://bagozzib.github.io/iop/reference/update.iord.md)
  : Update and refit an iord model
- [`ranef()`](https://bagozzib.github.io/iop/reference/ranef.md) :
  Empirical-Bayes unit effects of a random-intercept fit

## Quantities of interest

- [`predict(`*`<iord>`*`)`](https://bagozzib.github.io/iop/reference/predict.iord.md)
  : Predictions from an ordered / inflated ordered fit
- [`first_difference()`](https://bagozzib.github.io/iop/reference/first_difference.md)
  : First differences in predicted probabilities
- [`ame()`](https://bagozzib.github.io/iop/reference/ame.md) : Average
  marginal effects
- [`plot(`*`<iop_fd>`*`)`](https://bagozzib.github.io/iop/reference/plot.iop_fd.md)
  [`plot(`*`<iop_ame>`*`)`](https://bagozzib.github.io/iop/reference/plot.iop_fd.md)
  : Plot first differences or average marginal effects

## Model comparison

- [`vuong()`](https://bagozzib.github.io/iop/reference/vuong.md) : Vuong
  test for non-nested (or boundary-nested) model comparison
- [`inflation_test()`](https://bagozzib.github.io/iop/reference/inflation_test.md)
  : Test for category inflation
- [`split_test()`](https://bagozzib.github.io/iop/reference/split_test.md)
  : Test of a common versus category-specific split equation
- [`lr_test()`](https://bagozzib.github.io/iop/reference/lr_test.md) :
  Likelihood-ratio test for nested ordered / inflated ordered fits
- [`compare_models()`](https://bagozzib.github.io/iop/reference/compare_models.md)
  : Side-by-side fit statistics for ordered / inflated ordered models
- [`parallel_test()`](https://bagozzib.github.io/iop/reference/parallel_test.md)
  : Likelihood-ratio tests of the parallel-regression assumption
- [`classification()`](https://bagozzib.github.io/iop/reference/classification.md)
  : Classification table and accuracy scores

## Panel tools

- [`mundlak()`](https://bagozzib.github.io/iop/reference/mundlak.md) :
  Mundlak (correlated random effects) device

## Simulation, distribution functions, and diagnostics

- [`riop()`](https://bagozzib.github.io/iop/reference/riop.md) :
  Simulate data from an (inflated) ordered probit or logit process
- [`diord()`](https://bagozzib.github.io/iop/reference/iord-distribution.md)
  [`piord()`](https://bagozzib.github.io/iop/reference/iord-distribution.md)
  [`qiord()`](https://bagozzib.github.io/iop/reference/iord-distribution.md)
  [`riord()`](https://bagozzib.github.io/iop/reference/iord-distribution.md)
  : Distribution functions of the (inflated) ordered response
- [`simulate(`*`<iord>`*`)`](https://bagozzib.github.io/iop/reference/simulate.iord.md)
  : Simulate responses from a fitted ordered / inflated ordered model
- [`residuals(`*`<iord>`*`)`](https://bagozzib.github.io/iop/reference/residuals.iord.md)
  : Residuals for ordered / inflated ordered fits

## broom methods

- [`tidy(`*`<iord>`*`)`](https://bagozzib.github.io/iop/reference/tidy.iord.md)
  : Tidy an ordered / inflated ordered fit (broom method)
- [`glance(`*`<iord>`*`)`](https://bagozzib.github.io/iop/reference/glance.iord.md)
  : Glance at an ordered / inflated ordered fit (broom method)
- [`augment(`*`<iord>`*`)`](https://bagozzib.github.io/iop/reference/augment.iord.md)
  : Augment data with fitted classes and regime probabilities (broom
  method)

## Data

- [`bp`](https://bagozzib.github.io/iop/reference/bp.md) : Political
  violence, 1976–1996 (Besley and Persson 2009)
- [`pta`](https://bagozzib.github.io/iop/reference/pta.md) :
  Escape-flexibility provisions in preferential trade agreements
- [`repression`](https://bagozzib.github.io/iop/reference/repression.md)
  : State repression of nonviolent campaigns
