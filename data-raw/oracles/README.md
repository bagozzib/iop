# Oracle validation of `iop` (developer archive, not part of the built package)

Every likelihood in `iop` was checked against an implementation written
independently of this package. The scripts in this folder reproduce those
checks; they expect local copies of the source data described below (the
published replication archives), so they are kept outside the package build.

| Oracle | What it checks | Result (2026-08-21) |
|---|---|---|
| `MASS::polr`, `ordinal::clm`, `VGAM::vglm` (in `tests/testthat/test-ordered.R`) | `oprobit()`/`ologit()`, weights, offsets, non-parallel effects, robust/cluster SEs via `sandwich` | coefficients/cutpoints 1e-4, logLik 1e-7, SEs 1e-3 |
| `ordinal::clmm(nAGQ = 15)` (in `tests/testthat/test-re.R`) | random-intercept ordered probit/logit | logLik 1e-4, coefficients 1e-3, sigma 1e-2 |
| `pbivnorm`, `mvtnorm::pmvnorm` (`validate_engine.R`, `test-bvn.R`) | bivariate-normal CDF and its partials | 2.5e-16 / 4e-16; gradients 2e-11 |
| Bagozzi & Mukherjee (2012, PA) Table 1 code and published predicted P(inflated) (`pa2012_miop.R`) | MiOP and MiOPC on the published N = 9,113 sample (`EUKnowledge` / `MIOPC.Main.Results.dta` from the PA replication archive) | the 2012 likelihood code evaluated at `iop`'s estimates equals `iop`'s log-likelihood exactly (-7931.661 MiOP, -7921.774 MiOPC); P(inflated) correlates 0.99998 with the published values (max abs diff 0.004) |
| Bagozzi, Joo & Mukherjee (2024, FPA) Feb-2020 scripts (`run_old_tiop.R`, `cmp_tiop_old.R`, `tiopc_exact.R`) | OP, TiOP, TiOPC on the Baccini et al. escape-flexibility data, Model 3 (`flexibility_depth_compatable.dta` from the FPA replication archive) | OP -724.4496 identical; TiOP1 -704.1053 / TiOP2 -698.7673 vs published -704.11 / -698.77 (old scripts 1e-4 below `iop`); TiOPC1 -704.1053 / TiOPC2 -697.9539 vs published -704.11 / -697.95, and the 2020 `tiopc()` likelihood at `iop`'s estimates equals `iop`'s to 1e-13 |
| Python `idcempy` (Huynh, Bejar, Yadav & Mukherjee 2021) (`run_idcempy.py`, `cmp_idcempy.R`, `run_idcempy_corr.py`, `cmp_idcempy_corr*.R`) | OP / ZiOP / MiOP on the Besley--Persson (`bp`) and EUKnowledge data; ZiOPC/MiOPC on subsamples | OP/ZiOP/MiOP log-likelihoods equal to 1e-9 (SEs differ: idcempy reports scipy's BFGS inverse-Hessian approximation); idcempy's tobacco OP value is not the true likelihood (`polr` confirms `iop`); its correlated fits stall far below the optimum or fail on current SciPy, so they are not used as a reference |
| Profile likelihood (`profile_rho.R`) | ZiOPC on the full `bp` sample has an interior optimum (rho = -0.73); a 600-row subsample has its supremum at the no-inflation boundary | motivated the baseline-first fitting rule and the boundary diagnostics in `.iord_fit()` |

Data provenance for the bundled datasets is in `data-raw/make_data.R`.
