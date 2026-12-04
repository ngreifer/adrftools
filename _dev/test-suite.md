# Test suite report (2026-11-12, updated 2026-12-03)

## Results

Line coverage is **94.9%** (`covr::package_coverage()` with `NOT_CRAN=true` on 2026-12-03, at commit `a6bd8ee`). It was 91.8% on the first pass (2026-11-12), 96.1% after the first audit, and 95.7% on 2026-11-16. Later on 2026-12-03, new tests raised `R/fast_paths.R` from 83.8% to 98.2% (measured from `test-fast-paths.R` and `test-integration-bayes.R` alone, so at least that in the full suite); the per-file table below is otherwise from the first run. After those tests and the `by` support in `as_adrf.clarify_adrf()`, all 20 test files pass with 437 tests (each *patrick* case counts as a test) and 1,701 expectations: 0 failures, 0 warnings, and 2 skips (the opt-in *brms* tests in `test-integration-bayes.R` and `test-categorical-outcomes.R`). That run used the development version of *clarify* (0.2.3.9000); with *clarify* 0.2.3, two more tests in `test-as_adrf.R` skip. The full suite runs in two to three minutes, most of it in `test-fast-paths.R` (63 s) and `test-parallel.R` (28 s).

Before the CRAN submission (2026-12-04, at `da086cb`), the full suite with `NOT_CRAN=true` passed with 439 tests: 0 failures, 0 warnings, and 4 skips (the two opt-in *brms* tests and the two *clarify* `by` tests, which need a version of *clarify* after 0.2.3). Under `R CMD check --as-cran`, where CRAN's skips apply, the tests took 111 s.

| File | Coverage |
|---|---|
| `R/get_estimator.r` | 87.7% |
| `R/aux_functions.R` | 91.4% |
| `R/print.effect_curve.R` | 92.5% |
| `R/as_adrf.R` | 93.2% |
| `R/reference_curve.R` | 95.7% |
| `R/parallel.R` | 95.8% |
| `R/as.data.frame.effect_curve.R` | 96.0% |
| `R/ade.R` | 96.2% |
| `R/shift_curve.R` | 96.9% |
| `R/utils.R` | 97.7% |
| `R/adrf.R` | 97.9% |
| `R/summary.effect_curve.R` | 98.4% |
| `R/curve_projection.R` | 99.0% |
| `R/fast_paths.R` | 98.2% |
| `R/plot.effect_curve.R` | 99.2% |
| `R/amef.R`, `R/curve_contrast.R`, `R/effect_curve.R`, `R/gradient.R`, `R/point_contrast.R`, `R/posterior_inference.R`, `R/summary.curve_est.R` | 100% |

| Test file | Tests | Expectations |
|---|---|---|
| `test-adrf.R` | 87 | 292 |
| `test-summary.effect_curve.R` | 21 | 131 |
| `test-internals.R` | 20 | 121 |
| `test-summary.curve_est.R` | 26 | 106 |
| `test-as_adrf.R` | 31 | 104 |
| `test-fast-paths.R` | 45 | 141 |
| `test-bootstrap.R` | 17 | 87 |
| `test-curve-modifiers.R` | 17 | 87 |
| `test-integration-bayes.R` | 22 | 88 |
| `test-curve_projection.R` | 19 | 80 |
| `test-categorical-outcomes.R` | 17 | 79 |
| `test-shift-curve.R` | 21 | 79 |
| `test-effect_curve.R` | 26 | 71 |
| `test-integration-mi.R` | 12 | 54 |
| `test-plot.R` | 8 | 52 |
| `test-integration-survey.R` | 17 | 47 |
| `test-parallel.R` | 14 | 26 |
| `test-integrate.R` | 6 | 25 |
| `test-integration-bart.R` | 5 | 17 |
| `test-integration-weightit.R` | 6 | 14 |

Every issue in `_dev/audit.md` (issue 12 was retracted) and `_dev/audit-2.md` is fixed, and each fix has a regression test in the relevant file, so `test-known-issues.R` was removed. The remaining uncovered lines are mostly error branches for unusual inputs and model types, and the `interactive()` hint in `print.effect_curve()`. `R/simultaneous_ci_level.R`, which held an unused helper, moved to `_dev/` and was deleted on 2026-12-03, since *simultaneous* replaces it.

On CRAN, the Bayesian and BART files and most of `test-parallel.R` skip (`skip_on_cran()`), so CRAN coverage is lower; that matters only for the coverage number, not for correctness.

## Files

- `helper-adrftools.R`: loads `nhanes3lead` and defines the independent reference computations and accessors. `manual_adrf()` averages `predict()` over counterfactual data; `manual_uncond_vcov_lm()` builds the unconditional influence function by hand, with the HC2 adjustment by default or HC0 or HC1 on request; `ribbon_data()` extracts a plot's confidence band; `call_method()` calls a method of an internal generic from the namespace, since those methods are not registered.
- `test-adrf.R`: point estimates for `lm`, `glm`, negative binomial, `betareg`, *fixest*, splines, offsets, matrix responses, models fit without `data`, and aliased coefficients (for every variance, and on the *marginaleffects* path); conditional variance against `marginaleffects::avg_predictions()`; the unconditional variance with HC2 against the hand-built influence function, the leverages against `hatvalues()` for six models (including zero weights, a weighted quasibinomial `glm()`, and `MASS::rlm()`), `.qr_q1()` against `qr.qy()` and its fallback, the HC1 fallback, and `na.exclude` against `na.omit`; cluster-robust variance with CR2 (against a hand computation with eigendecompositions, against `sandwich::vcovCL()` for linear models, and equal to HC2 with singleton clusters), two-way clustering, and the CR1 fallback; `mgcv::gam()` fits (a fit without smooths equals `lm()`, the coefficient influence against *mgcv*'s sandwich, and extended families falling back to the conditional variance); routing to the fast path (including character predictors with `subset`); the model matrix built one treatment value at a time, against predictions on the whole grid for formulas that depend on other rows or read the treatment without naming it; `range`, `n`, `subset` (factors, row names, row numbers, empty subsets), `by` (including missing values), `wts` (validation, zero weights), reserved treatment names, the treatment-only shortcut, and input validation.
- `test-fast-paths.R`: the analytic gradients of `gam()`, `betareg()`, `polr()`, and `feols()` fits give the variance of the numerical gradient (including on the link scale and with the cloglog and cauchit links of `polr()`), and the `polr()` proposal reproduces `predict()` for all five links; `polr()` fits with the loglog link, which *insight* and *sandwich* cannot describe, get an ADRF with the residual degrees of freedom and the conditional variance; a planted analytic gradient that does not reproduce the predictions falls back to the numerical gradient, as do models without one and *fixest* fits whose predictions disagree with their model matrix; each method declines models and coefficients it cannot read, and a gradient with the wrong dimensions fails the check; the check leaves the random number stream alone. The *brms* proposal is tested on fits made with `brm(empty = TRUE)`, which need no compilation, with the draws of the coefficients supplied by mocking `.brms_coef_draws()`: the design of new data against `lm()`'s, the inverse link by scale, mismatched draws, and the models it declines.
- `test-effect_curve.R`: evaluating curves at and between grid points (exact for cubic ADRFs, and for linear ADRFs with very few grid points), values just outside the grid (moved to the end points) and farther outside (errors), invariance to the scale of the treatment, `coef()`/`vcov()` labels, subgroup `subset`, and printing (the grid, subgroups, sample size, and the small-sample adjustment or covariance matrix used).
- `test-summary.curve_est.R`: Wald intervals and p-values against hand computations, simultaneous against pointwise, transformations (equivalent specifications of the logit and log links, `sqrt` and `exp`, and errors for other functions), errors for a null value or an explicit transformation outside the transformation's domain, null values, zero-variance estimates, non-integer degrees of freedom (the critical value lies between those for the integers on either side), and estimates on a very small scale (finite p-values, intervals of positive width, and enough printed digits).
- `test-curve-modifiers.R`: `amef()` against analytic derivatives (and of a reference curve), `reference_curve()`, `curve_contrast()` (including the error for one subgroup), `point_contrast()` (including of a `summary()`), and `subset = TRUE`, each against hand-built contrast matrices.
- `test-curve_projection.R`: projection coefficients and standard errors against a numerical Jacobian, named and formula models, transformed projections, large-scale treatments, subgroup subsets, `anova()` (F equals the squared t for one df; errors for different transformations, `vcov = "none"`, and extra terms that cannot be identified; long formulas), and errors for projections with too many or linearly dependent terms.
- `test-summary.effect_curve.R`: the omnibus test across all six p-value methods (agreement with Imhof), a direct Imhof computation, hypotheses by name, formula, and number, subgroups (and errors for `subset` without `by`), and transformations.
- `test-integrate.R`: `integrate = "uniform"` as the default and unchanged results; `integrate = "empirical"` weighting the grid by the density of all treatment values (with target weights and subgroups), an empirically weighted projection as weighted least squares on the grid, modified curves keeping the density, and densities pooled across imputations.
- `test-plot.R`: plotted values and bands against `summary()` (the same simultaneous critical value under the same seed), null lines, subgroups, contrasts, projections, and transformations, using `ggplot2::layer_data()`; `as.data.frame()` against the bands `plot()` draws, for contrasts, curves without inference, and shift curves.
- `test-shift-curve.R`: shift-curve estimates as mean predictions at the shifted treatment (overall and within subgroups), the unconditional variance against a hand-computed influence function, the conditional variance against *marginaleffects*, the default shift, the ADE against `marginaleffects::avg_slopes()` and as the derivative of the shift curve at 0 (including for a multiplicative shift, within subgroups, and on curve contrasts), simultaneous bands for highly correlated estimates (a rank-1 covariance gives the pointwise critical value), `svyglm` models with data-dependent bases, the bootstrap, multiply imputed data, and input validation.
- `test-categorical-outcomes.R`: an ADRF for each category of `polr()` and multinomial models, the unconditional variance against a hand computation, the `outcome` argument (including with a `by` variable named `outcome`), curve contrasts within categories, plot panels, `type` requesting a single prediction per unit, shift curves and the ADE, the bootstrap, multiply imputed data, printing and `as.data.frame()`, and (opt in) *brms* categorical models.
- `test-as_adrf.R`: `as_adrf()` reproducing `adrf()` from the same estimates and covariance (with and without `by`, and with estimates out of order), point estimates only without `vcov`, a stored family for transformed inference, the error for `integrate = "empirical"`, unequally spaced grids, input checks (a *patrick* test), and conversion of `clarify::sim_adrf()` output (ADRFs, AMEFs, and the cases it refuses); with *clarify* after 0.2.3, subgroups from `by` (each subgroup's curve against *clarify*'s with `subset`, shuffled and subsetted output, `curve_contrast()`) and the stored family and outcome (used only on the scale of the outcome, and overridden by `family`).
- `test-bootstrap.R`: *fwb* bootstrap estimates, percentile, Wald, and BC intervals, every curve modifier with bootstrap draws, replicates that alias a coefficient (against refitting with `predict()`), projections of draws (against per-draw fits, with and without a transformation), projection summaries with `subset`, draws outside a transformation's domain (a warning for the model's link, an error for an explicit transformation), and zero-variance p-values.
- `test-parallel.R`: effect curves that do not depend on the *future* plan or the number of workers (under the default and another RNG kind), different bootstrap replicates in two calls in a row, the same draws for each unit's stream with or without a plan, and refits that find the global objects their call names. It runs on the installed package, because *future* workers load it, so install the current code first.
- `test-integration-survey.R`: *svyglm* with survey weights, unconditional variance against the equivalent weighted `lm()` (with the latter's HC2 adjustment switched off, since survey designs are not adjusted) and against a hand Binder linearization on stratified, calibrated, domain, PPS, and cluster designs with missing values, two-phase designs, conditional variance against `vcov(fit)`, logistic models with `by`, and the error for bootstrapping.
- `test-integration-weightit.R`: `glm_weightit()` and `lm_weightit()` with estimated weights and with sampling weights, `vcov = "HC0"` fits, whose unconditional variance treats the weights as fixed and matches `lm(weights = )`, and `ordinal_weightit()` on the link scale, which uses HC2 with the leverages from `hatvalues()` (WeightIt 2.2.0 or later is required).
- `test-integration-mi.R`: *mice* `mira` objects checked against Rubin's-rules pooling of single-dataset ADRFs by hand (`pool_by_hand()`), covering `glm` on the response and link scales, `subset` and `by`, `vcov = "none"`, custom `vcov` and `cluster`, *betareg*, `wts`, variables outside the model, the Reiter degrees of freedom, stacked posterior draws for *rstanarm*, and *MatchThem* `mimira` objects.
- `test-integration-bayes.R`: *rstanarm* draws checked against `posterior_epred()` draw by draw, percentile and Wald inference (with p-values that invert the intervals), curve modifiers, projections, contrasts, subgroups, and plots; posterior draws of GLMs from the model matrix against those from the predictions, with fallbacks for draws that do not match and for models the shortcut does not apply to, and the `stan_glm()` proposal declining renamed coefficients and offset terms. A *brms* test runs when `ADRFTOOLS_TEST_BRMS=true` (it compiles a Stan model).
- `test-integration-bart.R`: *bartisan* (Gaussian and binomial), *dbarts*, and *stan4bart*, each checked against the package's own posterior predictions.
- `test-internals.R`: kernel and local-polynomial weights, bandwidths (including the local bandwidth on unequally spaced grids), numerical gradients, simulated p-values for the omnibus test (against exact chi-squared and F p-values), Rubin's rules, formatting, and small utilities; that `summary()` and `plot()` use the same simultaneous critical value, that simultaneous Wald and posterior inference match `calibrate_level()`, `simultaneous_p_value()`, and `simultaneous_ci()` from the copy of *simultaneous* in `R/simultaneous.R` called directly (the accuracy of those computations is tested in *simultaneous*), and that no name is defined twice in `R/` (only when the source is available, so not under `R CMD check`).

## Parameterized tests

Twenty-eight tests in 13 files use `patrick::with_parameters_test_that()`, each nested in an outer `test_that()` that calls `skip_if_not_installed("patrick")` after any plain checks. The first eleven (2026-11-12 to 2026-11-16) were the kernel types in `test-internals.R`, the grid sizes in `test-effect_curve.R` (twice), the equivalent `transform` specifications in `test-summary.curve_est.R` (three, for the logit, the log, and `sqrt` and `exp`), the p-value methods in `test-summary.effect_curve.R`, the named projection models in `test-curve_projection.R`, and the `vcov` abbreviations, `subset` forms, and formulas that challenge building the model matrix by treatment value in `test-adrf.R`. Eight of them came from the conversion of existing tests on 2026-11-12, described next; the others were written that way, as were the seventeen added later: the leverage models and the `gam()` families in `test-adrf.R`, five in `test-fast-paths.R` (the models with analytic gradients, the link-scale and other-link cases, planted errors, fallback cases, and the *brms* models declined), three in `test-integration-bayes.R` (the GLM draws, planted errors, and fallback cases), two in `test-categorical-outcomes.R` (the categorical models), the survey designs in `test-integration-survey.R`, the `as_adrf()` input checks, the plans in `test-parallel.R`, the shift functions in `test-shift-curve.R`, and the printed adjustments in `test-effect_curve.R`.

The conversion was checked as follows. Old and new versions of each file gave identical reporter totals, except `test-adrf.R` (104 vs. 103 passing), where the row-name `subset` case now also checks the covariance. Four planted bugs (a family passed to `transform` treated as identity, unnormalized triangular kernel weights, a shifted Liu p-value, and row-name subsets dropping a unit) produced the same failures in both versions, plus one more in the new `test-adrf.R` from that added check. With *patrick* reported as missing, only the eight parameterized tests skipped. No comparison lost its exactness.

## Conventions followed

- Numeric comparisons of separately computed quantities use `expect_equal()` with an explicit tolerance (1e-8 to 1e-10 for exact identities, looser only for Monte Carlo or numerical-derivative checks).
- Every correctness test compares against an independent computation (`predict()`, *marginaleffects*, *sandwich*, *survey*, the posterior predictions of the fitting package, or algebra), not against stored adrftools output. The exception is the simultaneous inference, which is checked against the copy of *simultaneous*'s code called directly, since its accuracy is tested in that package.
- Tests that need a suggested package call `skip_if_not_installed()`. Bayesian, BART, and parallel tests use `skip_on_cran()` and small numbers of draws.

## Running

```r
devtools::test(filter = "adrf")                 # one file
devtools::test()                                # everything except Bayesian/BART/parallel on CRAN settings
Sys.setenv(NOT_CRAN = "true"); devtools::test() # everything (install the package first for test-parallel.R)
```
