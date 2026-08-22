# Monte Carlo: unit effects in the ordered probit

`fe_bias.R` compares four ways of handling unit heterogeneity in a panel
ordered probit when a covariate is correlated with the unit effect:

* `pooled` -- ordered probit ignoring the unit effect;
* `fe` -- unit dummies (`oprobit(..., fe = "unit")`);
* `re` -- a unit random intercept by adaptive Gauss--Hermite quadrature
  (`oprobit(..., re = "unit")`), which assumes the effect is uncorrelated with
  the covariates;
* `mundlak` -- the random intercept plus unit means of the covariates
  (`mundlak()` + `re = "unit"`), the correlated-random-effects device.

DGP: `y* = 0.8 x1 - 0.5 x2 + alpha_g + e`, `alpha_g ~ N(0, 1)`,
`x1 = N(0, 1) + 0.5 alpha_g`, four categories, G = 100 units, T in
{4, 8, 16, 32}, 100 replications per T. `fe_bias_results.csv` holds the mean,
percent bias, and RMSE of the `x1` coefficient (true value 0.8).

The qualitative pattern -- the pooled and random-intercept estimators are
biased by the omitted correlated effect, the dummies carry the
incidental-parameters bias that fades with T (Greene 2004), and the Mundlak
device is essentially unbiased at every T -- is why the documentation
recommends `mundlak()` (or `re` with Mundlak means) for short panels and
reserves `fe` for long ones.
