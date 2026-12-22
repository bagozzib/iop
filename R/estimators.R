## ---------------------------------------------------------------------------
## The four exported estimators: thin wrappers over .iord_fit() that fix the
## link, the inflation, and the error structure. Everything else (design,
## starting values, optimization, covariances, methods) is shared, so the
## models mirror one another's capabilities exactly.
## ---------------------------------------------------------------------------

#' Ordered probit and ordered logit regression
#'
#' Fits the standard ordered probit (`oprobit()`) or ordered logit (`ologit()`)
#' model by maximum likelihood, with optional partial proportional-odds
#' (non-parallel, "generalized ordered") effects, a unit random intercept,
#' survey weights, offsets, and analytic, robust, or cluster-robust standard
#' errors. These are the matched baselines for the inflated models [iop()] and
#' [iol()]: the same engine, the same cutpoint conventions, and the same
#' methods, so comparisons across the four are like for like.
#'
#' @details
#' The latent-variable model is \eqn{y_i^* = x_i'\beta + \epsilon_i} with
#' \eqn{y_i = j} when \eqn{\tau_{j-1} < y_i^* \le \tau_j}
#' (\eqn{\tau_0 = -\infty}, \eqn{\tau_J = \infty}), so
#' \eqn{P(y_i \le j) = F(\tau_j - x_i'\beta)}, with \eqn{F} the standard normal
#' (probit) or logistic (logit) distribution function. The outcome equation has
#' no intercept (it is absorbed by the cutpoints), matching [MASS::polr()].
#'
#' With `parallel = FALSE`, or a one-sided formula naming the terms held
#' parallel (all others relaxed; `~ . - x2` relaxes only `x2`), the relaxed
#' terms get a separate coefficient per cutpoint,
#' \eqn{P(y_i \le j) = F(\tau_j - x_i'\beta - \tilde x_i'\beta_j)}, the partial
#' proportional-odds / generalized ordered model of Peterson and Harrell (1990)
#' and Williams (2006). Such fits can imply negative cell probabilities when the
#' category-specific curves cross; the fit warns when that happens at the
#' optimum.
#'
#' With `re = "unit"` a random intercept \eqn{u_g \sim N(0, \sigma_u^2)} for the
#' units of that column enters the latent equation,
#' \eqn{y_{ig}^* = x_{ig}'\beta + u_g + \epsilon_{ig}}, and is integrated out by
#' adaptive Gauss--Hermite quadrature with `nAGQ` nodes per unit (the mode and
#' curvature of each unit's integrand re-center and re-scale the nodes), as in
#' [ordinal::clmm()]. Reported probabilities and first differences are then
#' population-averaged (marginal over the random intercept); conditional
#' probabilities at \eqn{u = 0} and the empirical-Bayes unit effects are
#' available through [predict.iord()] and [ranef()].
#'
#' For panels, [mundlak()] adds unit means of the covariates (correlated random
#' effects), which pairs naturally with `re =` or with `cluster =`.
#'
#' @section Missing values, refits, and new data:
#' Rows with a missing value in any variable of either equation (or in
#' `weights`, offsets, `cluster`, `re`, `fe`) are dropped before fitting --
#' there is no `na.action` argument -- and `object$data`, `fitted()`,
#' `residuals()`, and `predict()` without `newdata` refer to the retained
#' rows (so they are not padded to the original row positions as with
#' `na.exclude`). The stored call makes [update.iord()] work as usual
#' (`update(fit, . ~ . + x3)`, `update(fit, data = subset)`; for the
#' two-part formulas `update(fit, . ~ . + x3 | .)` changes the outcome
#' equation and `update(fit, . ~ . | . + z2)` the inflation equation). In
#' [predict.iord()], `newdata` must contain every covariate of both
#' equations; extra columns are ignored, unseen factor levels are an error,
#' and rows with missing covariates give `NA` predictions.
#'
#' @param formula A model formula `y ~ x1 + x2`. The response may be an
#'   ordered factor, a factor (level order taken as the ordinal order), or a
#'   numeric/integer vector (sorted unique values define the order). The
#'   outcome equation has no intercept (the cutpoints absorb it), so an
#'   explicit `0 +` / `- 1` is ignored with a message and factors are coded as
#'   with an intercept; a set of columns that sums to a constant is rejected as
#'   rank deficient.
#' @param data A data frame.
#' @param parallel `TRUE` (default; all effects parallel), `FALSE` (all
#'   effects category-specific), a one-sided formula naming the terms that
#'   are held parallel, e.g. `parallel = ~ . - x2`, or `"auto"`: starting from
#'   the all-parallel fit, relax the term whose parallel restriction has the
#'   smallest likelihood-ratio p-value while that p-value is below 0.05 (a
#'   forward version of Stata's `gologit2, autofit`; the steps are stored in
#'   `object$autofit`). See also [parallel_test()].
#' @param re Optional column name in `data` identifying units that receive a
#'   random intercept in the outcome equation.
#' @param fe Optional column name in `data` identifying units that receive a
#'   fixed effect (a dummy per unit, reference level omitted) in the outcome
#'   equation. Units whose response is constant at an extreme category have no
#'   finite fixed effect and are dropped with a message; a covariate that does
#'   not vary within units is collinear with the dummies and is refused by
#'   name (keep it with `re =` or [mundlak()] instead). Maximum-likelihood
#'   unit dummies carry incidental-parameters bias when units have few
#'   observations (Greene 2004); the fit warns when the median unit has fewer
#'   than 10. In the package's Monte Carlo (`system.file("mc", package =
#'   "iop")`: ordered probit, 100 units, a covariate correlated with a N(0,1)
#'   unit effect, 100 replications) the bias of that covariate's coefficient
#'   is +26 / +11 / +5 / +2.5 percent at T = 4 / 8 / 16 / 32 with unit
#'   dummies, +21 / +11 / +6 / +3 percent with a random intercept, +12 percent
#'   throughout when pooled, and within 0.3 percent at every T with the
#'   [mundlak()] device -- the recommended route for short panels; reserve
#'   `fe =` for long ones. Computationally the dummies enter the parameter
#'   vector one per unit, and the Newton polish and the
#'   covariance cost grow roughly with the square of the number of parameters
#'   (about 0.5 s at 20 units, 3 s at 100, 18 s at 300 for a plain ordered
#'   probit on 4,000 rows; the multistart of an inflated model multiplies
#'   this); for panels with many hundreds of units prefer `re =` or
#'   [mundlak()].
#' @param nAGQ Number of adaptive Gauss--Hermite quadrature nodes per random
#'   intercept (default 15).
#' @param fe_correction With `fe`, `"jackknife"` applies the split-panel
#'   jackknife of Dhaene and Jochmans (2015): the model is refit on the two
#'   half-panels of every unit (first and second half of the observations
#'   ordered by `time`, or by row order if `time` is missing) and the common
#'   parameters are bias-corrected as `2 * full - (half1 + half2) / 2`,
#'   removing the leading incidental-parameters bias; the uncorrected
#'   estimates are kept in `object$coefficients_uncorrected`, the half-panel
#'   estimates and log-likelihoods in `object$jackknife`, and the
#'   full-sample covariance is reported: Dhaene and Jochmans (2015, Section
#'   2) show that the split-panel jackknife removes the leading bias without
#'   changing the first-order asymptotic variance, so the full-sample
#'   covariance is the asymptotically valid one for the corrected estimator
#'   (its finite-sample variance is somewhat larger, which `se = "bootstrap"`
#'   cannot assess under `fe`; treat the intervals as approximate). Units with
#'   a single observation do not enter the half-panels. The correction is only as good as the
#'   half-panel fits: when a covariate is identified mainly by a within-unit
#'   trend, or the half-panels are very short, the half-panel estimates are
#'   noisy and the corrected estimate inherits that noise -- inspect
#'   `object$jackknife$half_coefficients` before reporting it.
#' @param time Optional column name ordering the observations within units
#'   (used by `fe_correction = "jackknife"`).
#' @param weights Optional weights: a column name in `data` or a numeric
#'   vector aligned to its rows. They enter as frequency weights: a fit with
#'   weight 2 equals a fit on duplicated rows, in the estimates, the
#'   model-based standard errors, the information criteria (whose `n` is the
#'   weight total), the Vuong statistics, and the averaged quantities of
#'   interest. Survey (sampling, probability) weights are not frequency
#'   weights: with them the default model-based standard errors are not the
#'   design-based ones, so use `se = "robust"` (the pseudo-maximum-likelihood
#'   sandwich) or `cluster =` for the primary sampling units.
#' @param offset Optional offset on the latent scale of the outcome equation: a
#'   column name in `data` or a numeric vector.
#' @param se Standard errors: `"analytic"` (inverse observed information,
#'   default), `"robust"` (heteroskedasticity-consistent sandwich over
#'   observations, or over units for random-intercept fits), `"cluster"`
#'   (cluster-robust; needs `cluster`), `"bootstrap"` (nonparametric bootstrap
#'   over the estimation rows -- or over the clusters when `cluster` is given,
#'   or over the units of a random-intercept fit -- with `nboot` refits from
#'   the full-sample estimate; the replicate estimates are kept in
#'   `object$boot` and [confint.iord()] can then report percentile intervals),
#'   or `"none"`. The bootstrap is not available with `fe`. Replicates whose
#'   split equation (or `rho`) runs to a boundary are counted in
#'   `object$boot$n_boundary` and trigger a warning: their estimates inflate
#'   the bootstrap standard errors of the affected block, for which the
#'   percentile intervals are the more robust summary.
#'   For `"bootstrap"`, a seed set before the call (`set.seed()`) makes the
#'   resamples reproducible; runs with `cores = 1` and `cores > 1` use
#'   different random streams.
#' @param cluster Optional cluster identifier (a column name in `data` or a
#'   vector aligned to its rows); supplying it selects `se = "cluster"` unless
#'   `se` is given explicitly (with `se = "bootstrap"` it defines the
#'   resampling blocks). With a random intercept, clusters must nest the
#'   units.
#' @param nboot Number of bootstrap refits for `se = "bootstrap"` (default
#'   200). Each refit costs about one fit of the model (roughly a third of a
#'   second per refit for the bundled `bp` ZiOP), so budget a minute or two
#'   at the default on data of that size, and use `cores`.
#' @param cores Number of parallel workers for the bootstrap refits (a PSOCK
#'   cluster via the \pkg{parallel} package; default 1).
#' @param start Optional starting values on the internal parameter scale (see
#'   `object$theta`); rarely needed.
#' @param maxit,reltol Controls for the BFGS stage of the optimizer, passed to
#'   [stats::optim()]; the Newton polish that follows runs up to
#'   25 further iterations regardless of `maxit` (so `maxit` bounds the
#'   quasi-Newton phase, not the total). Results are insensitive to `maxit`
#'   above a few hundred; `maxit = 0` is reported as non-converged.
#' @return An object of class `c("oprobit", "iord")` or `c("ologit", "iord")`:
#'   a list with `coefficients` (outcome coefficients, then the cutpoints named
#'   `"a|b"`, then `sigma_u` for a random-intercept fit), `vcov`, `loglik`,
#'   `fitted.values` (the n x J matrix of category probabilities), `cutpoints`,
#'   `converged`, `boundary`, and the design pieces used by the methods. See
#'   [summary.iord()], [predict.iord()], [first_difference()],
#'   [compare_models()].
#' @references
#' McKelvey, R.D. and Zavoina, W. (1975). A statistical model for the analysis
#' of ordinal level dependent variables. \emph{Journal of Mathematical
#' Sociology}, 4, 103-120.
#'
#' Peterson, B. and Harrell, F.E. (1990). Partial proportional odds models for
#' ordinal response variables. \emph{Applied Statistics}, 39, 205-217.
#'
#' Williams, R. (2006). Generalized ordered logit/partial proportional odds
#' models for ordinal dependent variables. \emph{Stata Journal}, 6, 58-82.
#'
#' Greene, W. (2004). The behaviour of the maximum likelihood estimator of
#' limited dependent variable models in the presence of fixed effects.
#' \emph{Econometrics Journal}, 7, 98-119.
#'
#' Dhaene, G. and Jochmans, K. (2015). Split-panel jackknife estimation of
#' fixed-effect models. \emph{Review of Economic Studies}, 82, 991-1030.
#'
#' Dale, D. and Sirchenko, A. (2021). Estimation of nested and zero-inflated
#' ordered probit models. \emph{Stata Journal}, 21, 3-38.
#' @examples
#' set.seed(1)
#' n <- 500; x <- rnorm(n); z <- rbinom(n, 1, 0.5)
#' ystar <- 0.8 * x - 0.5 * z + rnorm(n)
#' y <- cut(ystar, c(-Inf, -0.7, 0.5, Inf), labels = c("low", "mid", "high"), ordered_result = TRUE)
#' d <- data.frame(y, x, z)
#' m1 <- oprobit(y ~ x + z, data = d)
#' summary(m1)
#' m2 <- ologit(y ~ x + z, data = d, se = "robust")
#' compare_models(probit = m1, logit = m2)
#' head(predict(m1, type = "prob"))
#' @seealso [iop()], [iol()], [predict.iord()], [first_difference()], [vuong()],
#'   [parallel_test()], [mundlak()], [ranef()]; `vignette("iop")`,
#'   `vignette("panels")`.
#' @family estimators
#' @name ordered
#' @export
oprobit <- function(formula, data, parallel = TRUE, re = NULL, nAGQ = 15, fe = NULL, fe_correction = c("none", "jackknife"), time = NULL,
                    weights = NULL, offset = NULL,
                    se = c("analytic", "robust", "cluster", "bootstrap", "none"), cluster = NULL, nboot = 200, cores = 1,
                    start = NULL, maxit = 1000, reltol = 1e-10) {
  .iord_fit(formula, data, link = "probit", inflate = NULL, correlated = FALSE, parallel = parallel,
            weights = weights, offset = offset, re = re, nAGQ = nAGQ, fe = fe, fe_correction = match.arg(fe_correction), time = time,
            se = match.arg(se), cluster = cluster,
            start = start, maxit = maxit, reltol = reltol, model_label = "oprobit", call = match.call(),
            se_missing = missing(se), nboot = nboot, cores = cores)
}

#' @rdname ordered
#' @export
ologit <- function(formula, data, parallel = TRUE, re = NULL, nAGQ = 15, fe = NULL, fe_correction = c("none", "jackknife"), time = NULL,
                   weights = NULL, offset = NULL,
                   se = c("analytic", "robust", "cluster", "bootstrap", "none"), cluster = NULL, nboot = 200, cores = 1,
                   start = NULL, maxit = 1000, reltol = 1e-10) {
  .iord_fit(formula, data, link = "logit", inflate = NULL, correlated = FALSE, parallel = parallel,
            weights = weights, offset = offset, re = re, nAGQ = nAGQ, fe = fe, fe_correction = match.arg(fe_correction), time = time,
            se = match.arg(se), cluster = cluster,
            start = start, maxit = maxit, reltol = reltol, model_label = "ologit", call = match.call(),
            se_missing = missing(se), nboot = nboot, cores = cores)
}

#' Inflated ordered probit and inflated ordered logit regression
#'
#' Fits an ordered probit (`iop()`) or ordered logit (`iol()`) model in which
#' one ordered category is \emph{inflated}: it collects observations generated
#' by the ordered process together with observations generated by a distinct
#' split-population process that places them in that category regardless of the
#' ordered mechanism. The zero-inflated ordered probit of Harris and Zhao
#' (2007), the middle-inflated ordered probit of Bagozzi and Mukherjee (2012),
#' and the top-inflated ordered probit of Bagozzi, Joo and Mukherjee (2024) are
#' the cases `inflate = "bottom"`, `"middle"`, and `"top"`; any single category
#' may be named. `iop()` optionally estimates the correlation between the two
#' latent equations' errors (`correlated = TRUE`, the ZiOPC / MiOPC / TiOPC
#' models). Both accept unit random intercepts (`re`), in the outcome equation
#' and optionally also in the inflation equation.
#'
#' @details
#' Two latent equations are estimated jointly. The inflation (split) equation
#' \eqn{s_i^* = z_i'\gamma + u_i} assigns unit \eqn{i} to the ordered regime
#' (\eqn{s_i = 1}, with probability \eqn{P(s_i = 1) = F(z_i'\gamma)}) or to the
#' inflated regime (\eqn{s_i = 0}), in which the outcome is the inflated
#' category \eqn{k} with certainty. The outcome equation is the ordered model of
#' [oprobit()]/[ologit()] with cell probabilities \eqn{\pi_{ij}}. Hence
#' \deqn{P(y_i = j) = F(z_i'\gamma)\,\pi_{ij} + 1\{j = k\}\,[1 - F(z_i'\gamma)].}
#' Note the sign convention, which follows Harris and Zhao (2007) and the
#' political-science literature: \strong{positive inflation coefficients raise
#' the probability of the ordered (non-inflated) regime}; `predict(type =
#' "inflated")` returns \eqn{1 - F(z_i'\gamma)}.
#'
#' With `correlated = TRUE` (probit only) \eqn{(u_i, \epsilon_i)} are bivariate
#' standard normal with correlation \eqn{\rho}, and the regime-1 cell
#' probabilities become rectangle probabilities of the bivariate normal,
#' \eqn{P(s_i = 1, y_i \le j) = \Phi_2(z_i'\gamma, \tau_j - x_i'\beta; -\rho)},
#' evaluated by a deterministic Gauss--Legendre algorithm (Drezner and
#' Wesolowsky 1990; Genz 2004) so the likelihood is smooth for the optimizer.
#' \eqn{\rho} is estimated on the \eqn{\tanh^{-1}} scale and reported on the
#' natural scale; its confidence interval is transformed from the former.
#'
#' The inflation equation is specified after a `|` in the formula,
#' `y ~ x1 + x2 | z1 + z2`, and includes an intercept. If the `|` part is
#' omitted the outcome covariates are reused, which identifies the model by
#' functional form alone; an exclusion restriction (a covariate in one equation
#' only) is advisable and a message says so.
#'
#' The likelihood of an inflated mixture can have several local maxima -- a
#' "soft" split with modest inflation coefficients and a "sharp" split with
#' steep ones can both be stationary points -- so every inflated fit is a
#' multi-start: the inflation equation is started from a binary model of
#' membership in the non-inflated category at several slope scales and signs,
#' from flat high-regime values, and from the plain ordered baseline, and the
#' best optimum is kept. Starts are staged: each gets a short quasi-Newton run,
#' and the two best are run to convergence and polished with Newton
#' steps (numerical Jacobian of the analytic gradient). `object$start_logliks` records the log-likelihood reached from
#' every start (short-run values for the non-finalists); a spread of several
#' units across starts is the signature of multimodality, and `start =` lets
#' you add your own. Every
#' inflated fit also fits its plain ordered counterpart first (whose
#' log-likelihood is concave) and checks that the inflated fit is not below it:
#' the plain model is the limit of the inflated one as the inflation intercept
#' tends to infinity, so the inflated log-likelihood can never be lower at a
#' true optimum. Fits whose inflation equation degenerates -- every regime
#' probability at 1 (the fit has collapsed to the plain ordered model) or a
#' quasi-separated split with a few units at 0 and the rest at 1 (the
#' coefficients are not finite) -- whose `rho` sits at \eqn{\pm 1}, or whose
#' random-intercept SD is zero are flagged (`object$boundary`) with a warning
#' that names the case; such data contain no identifiable inflation (or
#' correlation) process, or an over-rich split equation.
#'
#' Random intercepts (`re`) enter the outcome equation; with
#' `re_inflation = TRUE` an independent random intercept also enters the
#' inflation equation, integrated by two-dimensional adaptive Gauss--Hermite
#' quadrature (`nAGQ^2` nodes per unit).
#'
#' @section Diagnostics and fixed thresholds:
#' Every fit carries programmatic diagnostics that `summary()` and `print()`
#' also report. `object$boundary` (with `object$boundary_messages`) is `TRUE`
#' when (i) a split equation is degenerate -- every fitted regime probability
#' within 1e-6 of 0 or 1 (collapse to the plain ordered model, or a perfect
#' split); (ii) a split equation is quasi-separated: a standardized split
#' slope (coefficient times the covariate's SD) above 10 or a split intercept
#' above 40 in absolute value, i.e. the split acts as a step function and its
#' maximum-likelihood estimate may not be finite (legitimately sharp splits in
#' the package's applications stay below 6 and 21), or a split standard error
#' above 50 on the standardized scale or below 1e-6 times its coefficient;
#' the same signatures (standardized coefficient above 10, or standardized
#' standard error above 50) flag a quasi-separated outcome equation, unit
#' dummies excepted; (iii) `rho` beyond
#' 0.985 in absolute value; (iv) a random-intercept SD below 1e-3; (v) the
#' ordered stage supplies less than 1e-6 of the inflated category's fitted
#' probability mass, or less than 1e-2 of it while the adjacent cutpoint's
#' standard error exceeds 50 -- the inflation process absorbs every
#' observation in that category (a hurdle-type split), so the adjacent
#' cutpoint is at \eqn{-\infty} (bottom) or \eqn{+\infty} (top), or the
#' two cutpoints bracketing a middle category coincide; the finite value the
#' optimizer stops at is an artifact and that cutpoint's standard error is
#' reported as `NA`. Degenerate split- or outcome-equation standard errors
#' are left visible (they are the evidence of the problem and the warning
#' names them); only a cutpoint at \eqn{\pm\infty} is reported as `NA`,
#' because the finite value the optimizer stops at carries no information.
#' The flags also travel with `glance()` and the \pkg{texreg} GOF block.
#' `object$converged`
#' is `FALSE` when the Newton decrement at the optimum exceeds 1e-6 and the
#' gradient (per observation) exceeds 1e-6 or the Hessian is indefinite;
#' `object$max_grad` is the largest gradient component at the optimum in the
#' optimizer's standardized parameterization (the units the convergence rule
#' uses; the raw gradient scales with the covariates' units). `converged` is
#' a statement about the optimizer -- the returned point is a stationary point
#' of the likelihood -- while the boundary flags are statements about that
#' point; a quasi-separated fit can be converged in this sense, so check both.
#' `object$flat_hessian` marks a converged optimum with a near-flat direction
#' (relative eigenvalue of the final scaled Hessian below 1e-10, weak
#' identification; every ill-conditioned fit is flat, a flat fit whose
#' information matrix still inverts has computable but large standard errors);
#' `object$ill_conditioned` marks an information matrix with reciprocal
#' condition number below 1e-12 (near-collinear covariates or a near-flat
#' split), computed in the optimizer's scaled parameterization -- every
#' covariate column standardized -- so that the units of the covariates do not
#' affect it (the Hessian itself is differenced in that parameterization, so
#' the standard errors, like the condition number, are invariant to a change
#' of units); `object$se_na` lists parameters whose delta-method variance is not
#' positive (reported as `NA`, never as 0). These thresholds are fixed by
#' design (they are not tuning parameters) and were chosen from the package's
#' applications and stress tests so that every legitimate fit in them passes
#' and every constructed boundary case is caught; see `vignette("model")`.
#'
#' \strong{Category-specific split equations.} With `split = "category"`
#' every non-inflated category \eqn{j} gets its own split equation
#' \eqn{s_{ij}^* = z_i'\gamma_j + u_{ij}} (and, with `correlated = TRUE`, its
#' own \eqn{\rho_j}): a unit whose ordered outcome would be \eqn{j} is
#' "tempered" into the inflated category with probability
#' \eqn{1 - F(z_i'\gamma_j)}, so
#' \deqn{P(y_i = j) = F(z_i'\gamma_j)\,\pi_{ij}\ (j \ne k), \qquad
#'       P(y_i = k) = 1 - \sum_{j \ne k} F(z_i'\gamma_j)\,\pi_{ij}.}
#' This is the generalised zero-/middle-inflated ordered probit (GZiOP,
#' GMiOP, and their correlated versions) of Brown, Harris and Spencer (2020),
#' which nests the common-split model when all \eqn{\gamma_j} (and
#' \eqn{\rho_j}) are equal; [split_test()] tests that restriction by a score
#' (LM) test from the common-split fit and by the likelihood-ratio test. The
#' fit starts from its common-split counterpart (kept in
#' `object$loglik_common`) and checks that it is not below it. Identification
#' now rests on \eqn{J - 1} split equations, so exclusion restrictions matter
#' more; coefficients are named `infl_<term>:<category>` and `rho:<category>`,
#' and the regime quantities (`predict(type = "regime")`, `$regime`) become one
#' column per non-inflated category. Not available with random intercepts or
#' `fe_inflation`.
#'
#' @inheritParams ordered
#' @param split `"common"` (default): one split equation shared by every
#'   category (the ZiOP / MiOP / TiOP); `"category"`: a separate split
#'   equation for every non-inflated category (the generalised GZiOP / GMiOP
#'   of Brown, Harris and Spencer 2020; see Details).
#' @param inflate The inflated category: `"bottom"`, `"middle"` (odd number of
#'   categories only), `"top"`, or one of the response's categories (a level
#'   label or, for a numeric response, a value).
#' @param correlated Logical (`iop()` only): estimate the correlation between
#'   the inflation- and outcome-equation errors.
#' @param re_inflation Logical: with `re`, also give the inflation equation an
#'   (independent) unit random intercept.
#' @param fe_inflation Logical: with `fe`, also give the inflation equation unit
#'   dummies; units never or always in the inflated category are then dropped.
#'   A unit whose inflated-category observations are all absorbed by the ordered
#'   stage still has an inflation dummy at the boundary (regime probability 1);
#'   the fit reports that dummy's standard error as `NA` (`$se_na`) and flags
#'   the conditioning (`$ill_conditioned`); like the outcome-equation dummies,
#'   the inflation dummies are exempt from the quasi-separation signatures.
#' @param offset_inflation Optional offset on the latent scale of the inflation
#'   equation: a column name in `data` or a numeric vector.
#' @return An object of class `c("iop", "iord")` or `c("iol", "iord")`, as for
#'   [oprobit()], with additional components: `inflate` (the inflated
#'   category label), `k` (its 0-based index), `regime` (the fitted
#'   \eqn{P(s_i = 1)}), `rho` (when `correlated = TRUE`), `sigma_u` /
#'   `sigma_v` (random-intercept SDs), `loglik_uninflated` (the plain ordered
#'   baseline), `boundary`, and coefficients named `infl_<term>` for the
#'   inflation equation. The coefficient vector is ordered outcome terms,
#'   cutpoints (`"a|b"`), inflation terms, `rho`, `sigma_u`, `sigma_v`.
#' @references
#' Harris, M.N. and Zhao, X. (2007). A zero-inflated ordered probit model, with
#' an application to modelling tobacco consumption. \emph{Journal of
#' Econometrics}, 141, 1073-1099.
#'
#' Bagozzi, B.E. and Mukherjee, B. (2012). A mixture model for middle category
#' inflation in ordered survey responses. \emph{Political Analysis}, 20,
#' 369-386.
#'
#' Bagozzi, B.E., Hill, D.W., Moore, W.H. and Mukherjee, B. (2015). Modeling
#' two types of peace: The zero-inflated ordered probit (ZiOP) model in
#' conflict research. \emph{Journal of Conflict Resolution}, 59, 728-752.
#'
#' Bagozzi, B.E., Joo, M.M. and Mukherjee, B. (2024). Top-category inflation in
#' ordered international relations outcomes. \emph{Foreign Policy Analysis},
#' 20, orae006.
#'
#' Brooks, R., Harris, M.N. and Spencer, C. (2012). Inflated ordered outcomes.
#' \emph{Economics Letters}, 117, 683-686.
#'
#' Brown, S., Harris, M.N. and Spencer, C. (2020). Modelling category
#' inflation with multiple inflation processes: Estimation, specification, and
#' testing. \emph{Oxford Bulletin of Economics and Statistics}, 82, 1342-1361.
#'
#' Dale, D. and Sirchenko, A. (2021). Estimation of nested and zero-inflated
#' ordered probit models. \emph{Stata Journal}, 21, 3-38.
#'
#' Drezner, Z. and Wesolowsky, G.O. (1990). On the computation of the bivariate
#' normal integral. \emph{Journal of Statistical Computation and Simulation},
#' 35, 101-107. Genz, A. (2004). Numerical computation of rectangular bivariate
#' and trivariate normal and t probabilities. \emph{Statistics and Computing},
#' 14, 251-260.
#' @examples
#' set.seed(2)
#' d <- riop(n = 800, beta = c(0.8, -0.5), gamma = c(0.4, 1), tau = c(-0.6, 0.7),
#'           inflate = "bottom")
#' m <- iop(y ~ x1 + x2 | z1, data = d, inflate = "bottom")
#' summary(m)
#' head(predict(m, type = "prob"))
#' head(predict(m, type = "inflated"))         # P(inflated regime)
#' m0 <- oprobit(y ~ x1 + x2, data = d)
#' vuong(m, m0)                                # inflated vs plain ordered probit
#' \donttest{
#' mc <- iop(y ~ x1 + x2 | z1, data = d, inflate = "bottom", correlated = TRUE)
#' summary(mc)
#' }
#' @seealso [oprobit()], [ologit()], [riop()], [predict.iord()],
#'   [first_difference()], [ame()], [vuong()], [inflation_test()], [ranef()];
#'   `vignette("iop")`, `vignette("quantities")`, `vignette("model")`.
#' @family estimators
#' @name inflated
#' @export
iop <- function(formula, data, inflate, correlated = FALSE, split = c("common", "category"), parallel = TRUE,
                re = NULL, re_inflation = FALSE,
                nAGQ = 15, fe = NULL, fe_inflation = FALSE, fe_correction = c("none", "jackknife"), time = NULL,
                weights = NULL, offset = NULL, offset_inflation = NULL,
                se = c("analytic", "robust", "cluster", "bootstrap", "none"), cluster = NULL, nboot = 200, cores = 1,
                start = NULL, maxit = 1000, reltol = 1e-10) {
  if (missing(inflate)) stop("'inflate' is required: \"bottom\", \"middle\", \"top\", or a response category.")
  .iord_fit(formula, data, link = "probit", inflate = inflate, correlated = correlated, parallel = parallel,
            weights = weights, offset = offset, offset_inflation = offset_inflation,
            re = re, re_inflation = re_inflation, nAGQ = nAGQ, fe = fe, fe_inflation = fe_inflation,
            fe_correction = match.arg(fe_correction), time = time, se = match.arg(se),
            cluster = cluster, start = start, maxit = maxit, reltol = reltol, model_label = "iop",
            call = match.call(), se_missing = missing(se), split = match.arg(split), nboot = nboot, cores = cores)
}

#' @rdname inflated
#' @export
iol <- function(formula, data, inflate, split = c("common", "category"), parallel = TRUE, re = NULL, re_inflation = FALSE, nAGQ = 15,
                fe = NULL, fe_inflation = FALSE, fe_correction = c("none", "jackknife"), time = NULL,
                weights = NULL, offset = NULL, offset_inflation = NULL,
                se = c("analytic", "robust", "cluster", "bootstrap", "none"), cluster = NULL, nboot = 200, cores = 1,
                start = NULL, maxit = 1000, reltol = 1e-10) {
  if (missing(inflate)) stop("'inflate' is required: \"bottom\", \"middle\", \"top\", or a response category.")
  .iord_fit(formula, data, link = "logit", inflate = inflate, correlated = FALSE, parallel = parallel,
            weights = weights, offset = offset, offset_inflation = offset_inflation,
            re = re, re_inflation = re_inflation, nAGQ = nAGQ, fe = fe, fe_inflation = fe_inflation,
            fe_correction = match.arg(fe_correction), time = time, se = match.arg(se),
            cluster = cluster, start = start, maxit = maxit, reltol = reltol, model_label = "iol",
            call = match.call(), se_missing = missing(se), split = match.arg(split), nboot = nboot, cores = cores)
}
