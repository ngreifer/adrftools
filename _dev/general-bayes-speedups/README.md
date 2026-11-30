# Speedups for the general and Bayesian paths (2026-11-29)

Where `adrf()` spends its time for models that do not take the fast path (predictions from the model matrix and coefficients), and prototypes of what would make them faster. Ten models were fit to `nhanes3lead` (`fits.R`): four on the general path (`betareg()`, `mgcv::gam()`, `MASS::polr()`, `fixest::feols()` with fixed effects) and six on the Bayesian path (`rstanarm::stan_glm()` with identity and logit links, `brms::brm()`, `bartisan()`, `dbarts::bart2()`, `stan4bart()`). Timings are single-threaded on an Apple M4 with R 4.6.2 and its reference BLAS, with no *future* plan.

## Summary

**General path.** The numerical gradient is nearly all of the time: with the default variance, `adrf()` took 76.8 s on the `gam()` fit (33 coefficients), 16.9 s on `polr()`, 5.3 s on `betareg()`, and 1.3 s on `feols()`; with `vcov = "none"`, 1.1 s, 0.41 s, 0.09 s, and 0.05 s. Each coefficient costs two predictions on the whole grid (here 128,571 rows), and each prediction rebuilds the model frame and matrix.

- **Forward differences** halve the gradient (72.5 to 37.4 s for `gam()`, 18.1 to 8.5 s for `polr()`) with no loss of accuracy. With the current step (1e-8 relative), central differences are limited by rounding, not truncation: both agreed with the analytic gradient to 1e-7 (1.5e-6 for `gam()`). The predictions at the coefficient estimates, which `.gradientFD()` would need as `.f0`, are already computed for the estimates. This is a small change to `.gradient()`'s call in `.adrf_fit_one()` and applies to every model on the general path.
- **Analytic Jacobians** from a design matrix of the new data remove the gradient's cost: `gam()` 72.5 s to 1.4 s (one `predict(type = "lpmatrix")` call), `polr()` 18.1 s to 0.11 s (cumulative-link formula), `betareg()` 4.8 s to 0.05 s (the mean submodel's design; the precision coefficients do not enter the mean), `feols()` 1.15 s to 0.03 s (the right-hand-side matrix; the fixed effects enter as an offset). Each agreed with the numerical gradient to its numerical error. This generalizes the fast path: a per-class function returning the design (and offset) of new data, with columns matched to `get_coef()` and zero columns for coefficients that do not enter the mean, checked against `get_predict()` on a sample of the grid as `.get_model_type()` does now. `gam()` is the most valuable case, since it is a natural outcome model for a dose-response function and is the slowest. Ordinal models (`polr()`, `ordinal_weightit()`, `ordinal::clm()`, `svyolr()`) share one formula.
- Compact row names on the grid would not help: the grid already has them. The `pmatch()` and `anyDuplicated()` time in `betareg()` (27% of a prediction) is in `predict.betareg()`'s own data-frame subsetting.

**Bayesian path.** Each grid value is one call to the model's prediction function on every unit, and those calls are nearly all of the time (11 values: `bartisan()` 17.1 s, `stan4bart()` 6.5 s, `brms()` 1.7 s, `dbarts` 1.4 s, `stan_glm()` 0.5 to 0.7 s).

- **For GLMs, the draws of the mean prediction come from the model matrix and the coefficient draws** without `posterior_epred()`: with an identity link, the mean over units of $X_k \beta$ is $\bar{x}_k^\top \beta$, so only the column means of the model matrix are needed. With 51 values, `stan_glm()` went from 7.9 s to 0.05 s and `brms()` from 7.0 s to 0.06 s; with a logit link, which needs the full product, from 5.9 s to 1.3 s. The draws matched to 1e-13. This needs models with population-level terms only (no group-level terms, smooths, or distributional parameters in the mean) and the same check against `get_predict()` on a sample; `brms` strips punctuation from coefficient names, so its columns are matched by position. About 45% of a `brms` prediction call is string handling in `prepare_predictions()`, which this bypasses.
- **Batching values into one prediction call** saved little or nothing (11 values: `stan_glm()` 1.6 to 1.0 s, `brms()` 1.1 to 0.9 s, the three BART models within 10% either way), because the cost is in computing the predictions, not in the calls.
- **BART models** spend 88% to 99% of their time in their own prediction code (`bartisan()` 1.6 s per grid value). *adrftools* cannot reduce that; the workers of a *future* plan, which `adrf()` already uses for the grid values, are the remedy, along with fewer grid values or draws.

**A wrong ADRF found along the way.** `predict()` on a `fixest::feols()` fit (0.14.2) is wrong when a data-dependent basis (`ns()`, `poly()`) is interacted with another variable, even on the training data: `max |predict(fit, data) - fitted(fit)|` was 1.28 for `Math ~ ns(logBLL, 4) * Male + Age + PIR | Race`, 1.56 for `ns(logBLL, 4) * Male`, 3.44 for `ns(logBLL, 4):Male`, and 0.83 for `poly(logBLL, 3) * Male`, and 3.6e-15 with no interaction. `adrf()` predicts with it, so its ADRF for the first model differed from that of the equivalent `lm()` with `Race` dummies (7.96 vs 8.37 at the second grid value). `model.matrix(fit, data = , type = "rhs")` gives the right basis, so the design-based path above would also avoid the problem; independently, comparing a model's predictions on its own data with its fitted values would catch this kind of failure for any model on the general path. The `feols()` fit in the benchmarks has no interaction for that reason.

## Safety of the speedups (`checks.R`)

**Forward differences and zero or near-zero gradients.** Forward differences have a bias of $(h/2) f''$ and central differences one of $(h^2/24) f'''$ (with the step $h$ split across both sides), and both have a rounding error of order $\epsilon |f| / h$. The bias depends on the curvature, not the slope, so a gradient near zero does not make it larger. At the current step ($h = 10^{-8} \max(|b_j|, 1)$), rounding dominates both unless $|f''| > 20 |f|$ per unit of the coefficient. On `betareg()` (867 entries) and `polr()` (3,468):

- Entries where the coefficient does not enter (112 and 346, e.g., precision coefficients, thresholds of other categories) were exactly zero with both methods.
- Near-zero entries (below 1e-3 of the largest; 27 and 337) had absolute errors of 4e-8 and 1e-7 (forward) against 8e-8 and 9e-8 (central), relative to the largest entry. Relative to their own size the errors reached 2% to 7% with either method; central differences did not do better.
- The standard errors of the ADRF were off by at most 2.2e-6 and 3.1e-6 (forward) and 1.4e-6 and 1.9e-6 (central).

The case where forward differences would lose is a coefficient on a covariate of large scale with $|b_j| < 1$, because the step's floor is absolute: with income in dollars ($x_j \approx 5 \times 10^4$), the linear predictor moves by $5 \times 10^{-4}$ and the relative bias is about $10^{-4}$. A step proportional to each coefficient's standard error, available whenever the gradient is needed, removes the dependence on scale for either method and measures the step in the units that matter for the variance.

**Making analytic Jacobians safe: propose, then verify.** A per-class function only proposes a Jacobian (returning `NULL` for anything not on a short list: offsets, unusual families, special terms); the proposal is used only if it reproduces the model's own predictions, and the numerical gradient is used otherwise, so a misread model costs time, not correctness. The check, against `get_predict()` (the function the numerical gradient differentiates now):

1. The predictions implied by the proposal at $\hat{b}$ equal those already computed on the whole grid.
2. For a random direction $d = L z$, with $V = L L^\top$ the covariance of the coefficients and $z \sim N(0, I)$, the directional derivative of the ADRF from two predictions on the whole grid at $\hat{b} \pm t d$ ($t = 10^{-4}$) equals $J d$.

If the proposed $J$ differs from the true one, $(J - J_{\text{true}}) L z$ is zero only on a set of probability zero, and its size is in the units of the standard errors it would distort, since $E[\|(J - J_{\text{true}}) L z\|^2]$ is the trace of $(J - J_{\text{true}}) V (J - J_{\text{true}})^\top$. Two directions make a miss vanishingly unlikely. With 5 directions each (results/checks.rds), the largest relative discrepancy of the correct Jacobian was 1.2e-9 (`betareg()`) and 7.2e-10 (`polr()`); planted errors gave at least 1.4e-2 (a coefficient read as not entering, the weakest one, with 3% of the strongest's influence), 1.4e-4 (that coefficient's column 1% off), and 3.3e-2 (two columns swapped). A tolerance of 1e-6 separates them by two orders of magnitude on each side. One direction cost 0.30 s (`betareg()`) and 0.95 s (`polr()`), against 4.8 s and 18.1 s for the central-difference gradient; for `gam()`, two directions plus the analytic Jacobian would take about 6 s against 72.5 s. The check assumes `set_coef()` works for the class, as the numerical gradient already does. The `lm()`/`glm()` fast path, which checks values at $\hat{b}$ only, could add step 2 cheaply.

**Bayesian GLMs.** The same structure, with a stronger check: compare the draws from the model matrix with `posterior_epred()` at all units and all draws at a few grid values (the smallest, the largest, and one interior value), to 1e-8. This compares the final quantity at every draw, so any misreading (a family whose mean is not the inverse link of the linear predictor, such as the lognormal or hurdle families; distributional or group-level terms; offsets; mismatched columns) shows at those values. What it cannot see is a mapping that is right at the checked values and wrong at others, which would need the treatment to enter the design differently at different values through something `model.matrix()` handles differently from the model (smooths, monotonic or Gaussian-process terms, which the short list excludes). Three checking calls cost 3/51 of the current time at 51 values (`stan_glm()` about 7.9 s to 0.5 s) but 3/11 at 11 values (0.9 s to about 0.3 s).

## Implementation (2026-11-30)

The analytic gradients and the Bayesian GLM draws are in `R/fast_paths.R`, following the propose-then-verify design above. Differences from the prototypes:

- The check directions are fixed rather than random, so the check draws no random numbers and leaves the session's stream alone: each coefficient moves by 1 to 2 standard errors, with signs and sizes from irrational sequences. The standard errors come from the influence of the units (unconditional variance) or from the covariance matrix (conditional). The check is skipped (numerical gradient) when there are two coefficients or fewer, since it costs four predictions.
- *fixest* names the interaction columns of a term with several columns differently from its model matrix (`ns(x, 3):z1` against `ns(x, 3)1:z`), so `feols()` columns are matched by position and the check verifies the match. The interacted `feols()` fit whose `predict()` is wrong is therefore a real case of the check failing; `adrf()` then uses the numerical gradient, as before.
- The Bayesian check compares the draws with those of `.posterior_means_at()` at the smallest, middle, and largest grid values, which are kept; the others come from the model matrix. With three or fewer values the shortcut is not tried. `rstanarm` binomial models with several trials pass (`posterior_epred()` gives probabilities); models with an offset are declined.
- The methods of the internal generics are not registered, so a test that wraps them must call the method from the namespace (`call_method()` in `tests/testthat/helper-adrftools.R`); the first version of the fallback tests called the generic from the test, got an error, and fell back for that reason. The tests now record that the check ran and what it returned, and three planted bugs (a check that always passes, for each path, and a `betareg()` column 0.1% off) failed 27, 12, and 13 expectations.

`adrf(fit, treat = "logBLL")` end to end (`OUT=results/profile-after.rds Rscript profile.R`; 51 values on the general path, 11 on the Bayesian path):

| Model | Before (s) | After (s) | `vcov = "none"` (s) |
|---|---|---|---|
| `gam()` | 76.78 | 7.30 | 1.18 |
| `polr()` | 16.93 | 2.88 | 0.55 |
| `betareg()` | 5.33 | 1.16 | 0.11 |
| `feols()` | 1.25 | 0.28 | 0.06 |
| `brm()` | 1.72 | 0.54 | 0.52 |
| `stan_glm()`, logit | 0.74 | 0.47 | 0.63 |
| `stan_glm()` | 0.53 | 0.17 | 0.15 |

What remains on the general path is the check (four predictions on the grid) and the design matrix; one direction instead of two would bring `gam()` to about 5 s.

## Files

- `fits.R`: fits the ten models and saves them to `FIT_DIR` (outside the repository; the BART fits are 18 to 28 MB). `stan4bart()` keeps its trees behind an external pointer that does not survive `saveRDS()`, so the scripts refit it.
- `profile.R`: times `adrf()` (results to `$OUT`, by default `results/profile.rds`) with the default variance and with `vcov = "none"` and profiles one call (`results/profile.rds`, `results/profile-*.log`; `profile-1.log` has the earlier `feols()` fit with the interaction).
- `prototypes.R`: the central, forward, and analytic gradients for the general-path models, and per-value against batched predictions for the Bayesian ones (`results/prototypes.rds`).
- `checks.R`: forward against central differences entry by entry, and the randomized check of analytic Jacobians with planted errors, for `betareg()` and `polr()` (`results/checks.rds`; sources the functions in `prototypes.R`).
- `bayes_linear.R`: draws from the model matrix and coefficient draws for `stan_glm()` and `brms()` (`results/bayes_linear.rds`).

Run each with `FIT_DIR=<dir> Rscript <file>` from this directory, after `fits.R`.

## Results

`adrf(fit, treat = "logBLL")` end to end (51 values on the general path, 11 on the Bayesian path):

| Model | Path | Coefficients | Default variance (s) | `vcov = "none"` (s) |
|---|---|---|---|---|
| `gam(Math ~ s(logBLL) + s(PIR) + s(Age) + Male + Race + Enough_Food)` | general | 33 | 76.78 | 1.11 |
| `polr(4 categories ~ ns(logBLL, 4) * Male + Age + Race + PIR)` | general | 17 | 16.93 | 0.41 |
| `betareg(y ~ ns(logBLL, 4) * Male + Age + Race + PIR \| PIR)` | general | 17 | 5.33 | 0.09 |
| `feols(Math ~ ns(logBLL, 4) + Male + Age + PIR \| Race)` | general | 7 | 1.25 | 0.05 |
| `bartisan()` (`dpm` family, defaults) | Bayesian | | 17.11 | 17.09 |
| `stan4bart()`, 1,000 draws | Bayesian | | 6.54 | 6.51 |
| `brm()`, 1,000 draws | Bayesian | 16 | 1.72 | 1.69 |
| `dbarts::bart2()`, 2 chains | Bayesian | | 1.37 | 1.48 |
| `stan_glm()`, logit, 1,000 draws | Bayesian | | 0.74 | 0.74 |
| `stan_glm()`, 1,000 draws | Bayesian | | 0.53 | 0.78 |

Gradients of the mean prediction at 51 values (seconds), and their largest difference from the analytic gradient relative to its largest entry:

| Model | Coefficients | One prediction | Central (current) | Forward | Analytic | Central vs analytic | Forward vs analytic |
|---|---|---|---|---|---|---|---|
| `gam()` | 33 | 1.09 | 72.52 | 37.40 | 1.41 | 1.5e-6 | 1.4e-6 |
| `polr()` | 17 | 0.68 | 18.10 | 8.54 | 0.11 | 1.3e-7 | 1.2e-7 |
| `betareg()` | 17 | 0.11 | 4.77 | 2.33 | 0.05 | 9.6e-8 | 1.0e-7 |
| `feols()` | 7 | 0.18 | 1.15 | 0.69 | 0.03 | 4.0e-7 | 3.8e-7 |

Posterior means at 11 values, one prediction call per value (current) against one call for all 11 (seconds; results identical):

| Model | Per value | Batched |
|---|---|---|
| `bartisan()` | 17.11 | 16.63 |
| `stan4bart()` | 6.35 | 6.84 |
| `stan_glm()` | 1.64 | 1.02 |
| `brm()` | 1.14 | 0.90 |
| `stan_glm()`, logit | 1.04 | 1.12 |
| `dbarts` | 1.08 | 1.53 |

Draws of the mean prediction from the model matrix and coefficient draws (seconds; largest absolute difference from the current draws):

| Model | Values | Current | From the model matrix | Difference |
|---|---|---|---|---|
| `stan_glm()` | 11 | 0.93 | 0.02 | 1.4e-13 |
| `stan_glm()` | 51 | 7.87 | 0.05 | 1.6e-13 |
| `stan_glm()`, logit | 11 | 1.11 | 0.25 | 0 |
| `stan_glm()`, logit | 51 | 5.87 | 1.33 | 0 |
| `brm()` | 11 | 1.69 | 0.02 | 1.4e-13 |
| `brm()` | 51 | 6.99 | 0.06 | 1.6e-13 |
