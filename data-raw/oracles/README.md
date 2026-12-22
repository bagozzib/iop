# Checks of `iop` against independent implementations

These scripts compare `iop` with code written independently of it: other R packages, the replication code of the
articles that introduced the models, and the Python package `idcempy`. They need the articles' replication files, which
are not redistributed here, so they are not part of the built package. Set two environment variables before running them:

* `IOP_RAW`: the folder with the replication files of Bagozzi, Joo and Mukherjee (2024).
* `IOP_PA2012`: the folder with the replication files of Bagozzi and Mukherjee (2012).

| Compared with | Scripts | Result |
|---|---|---|
| `MASS::polr`, `ordinal::clm`, `VGAM::vglm`, `sandwich` | `tests/testthat/test-ordered.R` | log-likelihoods agree to 1e-7, coefficients to 1e-4, standard errors to 1e-3 |
| `ordinal::clmm` | `tests/testthat/test-re.R` | log-likelihoods agree to 1e-4, coefficients to 1e-3 |
| `pbivnorm`, `mvtnorm::pmvnorm` | `validate_engine.R`, `tests/testthat/test-bvn.R` | bivariate normal probabilities agree to about 1e-15 |
| Bagozzi and Mukherjee (2012), Table 1 | `pa2012_miop.R` | the article's likelihood code at `iop`'s estimates returns `iop`'s log-likelihood (MiOP -7931.661, MiOPC -7921.774) |
| Bagozzi and Mukherjee (2012), Figures 2 and 3 | `pa2012_effects.R` | changes in predicted probability agree to 0.001 wherever the archived changes sum to zero across categories |
| Bagozzi, Hill, Moore and Mukherjee (2015), Table 1 | `tests/testthat/test-published.R` | log-likelihoods and error correlations reproduced; the published split coefficient on log GDP per capita, -2.802, is -2.082 here |
| Bagozzi, Joo and Mukherjee (2024), Table 1 | `run_old_tiop.R`, `cmp_tiop_old.R`, `tiopc_exact.R` | log-likelihoods reproduced (OP -724.45, TiOP -704.11 and -698.77, TiOPC -704.11 and -697.95) |
| Bagozzi, Joo and Mukherjee (2024), Table A.5 | `repression_tiopc.R` | the article's TiOPC likelihood code at `iop`'s estimates returns `iop`'s log-likelihood |
| `idcempy` (Huynh, Bejar, Yadav and Mukherjee 2021) | `prep_csv.R`, `run_idcempy.py`, `cmp_idcempy.R`, `run_idcempy_corr.py`, `cmp_idcempy_corr.R`, `tob_check.R` | log-likelihoods of the uncorrelated models agree to 1e-9; its correlated models did not converge on these data |
| Profile likelihood of the error correlation | `profile_rho.R` | the full `bp` sample has an interior optimum |

`data-raw/make_data.R` builds the bundled data sets.
