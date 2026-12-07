<!-- Issue title: estfun() and bread() are wrong for weighted polr, multinom, rlm, and gam/bam fits -->

While testing unconditional standard errors for weighted fits in *adrftools*, I found several places where `estfun()` or `bread()` gives the wrong scores or bread for weighted models. (Zero weights cause separate problems, which I've added to #7.)

All results below came from sandwich 3.1-3.99, with MASS 7.3-66, nnet 7.3-21, mgcv 1.9-5, ordinal 2026.7-26, and WeightIt 2.2.0. The attached script, `sandwich-weights-issue.R`, reproduces every number on simulated data (`set.seed(1)`, n = 500, weights drawn from `runif(n, 0.2, 2)`).

The checks rest on the following properties of a correct sandwich estimator:

- The scores sum to 0 at the estimates.
- The bread equals `n` times the inverse of the negative Jacobian of the summed scores.
- Multiplying the weights by a constant leaves the robust covariance unchanged, as it does for `lm()` and `glm()`.
- A fit gives the same covariance as an equivalent fit (e.g., a `gam()` with no smooths and the same `glm()`).

## `bread.polr()`

`bread.polr()` is `vcov(x) * x$n`, but `polr()` sets `n` to the sum of the weights (551.0 here), not the number of units. The robust covariance therefore scales with the weights, and it is wrong even when they are not rescaled, unless they happen to sum to the number of units:

| | weights | weights multiplied by 10 |
|---|---|---|
| `bread(x) / vcov(x)` | 551.0 | 5509.6 |
| SE of `x1`, `sandwich()` | 0.09778 | 0.97778 |
| SE of `x1`, bread = `vcov(x) * 500` | 0.08873 | 0.08873 |

The last row equals the SE from `WeightIt::ordinal_weightit()` with the same fixed weights, which treats the rows as the units, and from `sandwich()` on the equivalent `ordinal::clm()` fit. The fix is to replace `x$n` with the number of units with nonzero weight, which is the same count the fix proposed in #7 would use.

`bread.clm()` has the same form, `vcov(x) * x$n`, but it is correct now (apart from zero weights; see #7) because *ordinal* stores the number of rows (500) in `n`. If `bread.clm()` and `bread.polr()` are changed to share code, note that `nobs()` for clm fits returns the sum of the weights, like `x$n` for polr fits, so it can't be used in place of `x$n`.

## `estfun.multinom()`

`estfun.multinom()` reads the weights from `model.weights(model.frame(x))`. `multinom()` does not store the model frame unless `model = TRUE`, and `nnet:::model.frame.multinom()` then rebuilds it from only the `formula`, `data`, `subset`, and `na.action` arguments of the call, so the rebuilt frame has no weights, and by default the scores are unweighted:

| | `model = FALSE` (default) | `model = TRUE` |
|---|---|---|
| largest absolute column sum of `estfun()` | 12 | 4.8e-06 |
| SE of `mid:x1`, `sandwich()` | 0.10511 | 0.13290 |

`multinom()` stores the weights it used in `x$weights` (a one-column matrix), and multiplying the default scores by them reproduces the `model = TRUE` scores exactly, so `estfun.multinom()` could use `as.vector(x$weights)` in place of the model frame.

## `estfun.rlm()` and `bread.rlm()`

Both methods ignore how `rlm()` uses the weights. Below, `psi()` means the influence function, which in *MASS* is `x$psi(z) * z` (`x$psi()` returns the weight function, `psi(z) / z`), `w_i` is the weight of unit `i`, `r_i` is its residual `y_i - x_i'b`, and `s` is the scale `x$s`.

With `wt.method = "inv.var"`, the default, `rlm()` fits the regression of `sqrt(w) * y` on `sqrt(w) * x` without weights. The score of unit i is then `psi(z_i) * sqrt(w_i) * x_i`, where `z_i = sqrt(w_i) * r_i / s`. `estfun.rlm()` instead returns `psi(r_i / s) * w_i * x_i`. These scores do not sum to 0 (largest column sum 5.39, against 0.0065 for the unweighted fit to the transformed data, which has identical coefficients). The SE of `x1` is 0.05402, against 0.06444 from the transformed fit.

With `wt.method = "case"`, the scores `w_i * psi(r_i / s) * x_i` are correct, but `bread.rlm()` multiplies the rows of the model matrix by `w_i` before forming the cross-product, so the bread involves `w_i^2` where it should involve `w_i`. For `x1`, `bread()` gives 1.0974, while `n` times the inverse of the negative numerical Jacobian of the summed scores (holding `s` fixed) gives 1.4321, which is what the bread gives with `sqrt(w_i)` in place of `w_i`.

Under both methods, multiplying the weights by 10 changes the SE of `x1`: from 0.05402 to 0.00662 under `"inv.var"`, and from 0.05310 to 0.00531 under `"case"`.

`rlm()` does not store `wt.method` except in the call, where it may be a variable rather than a string. The stored working residuals identify it, though: `x$wresid` equals `sqrt(w) * residuals(x)` under `"inv.var"` and `residuals(x)` under `"case"`. So `z = x$wresid / x$s` is the right standardized residual under both methods, and only the weight on the scores differs: `v = sqrt(w)` under `"inv.var"` and `v = w` under `"case"`. With `X = model.matrix(x)`, `w = weights(x)`, and `n = nrow(X)`, the corrected methods are:

```r
z <- x$wresid / x$s
estfun: X * (x$psi(z) * z * v)
bread:  chol2inv(qr.R(qr(X * sqrt(abs(x$psi(z, deriv = 1)) / x$s * w)))) * n
```

The bread has the same form under both methods because the derivative of the scores with respect to the coefficients is `-psi'(z_i) * w_i * x_i x_i' / s` under both. Without weights, these give exactly the current results. Under `"inv.var"`, they give exactly the scores, bread, and covariance of the transformed regression; under `"case"`, the bread equals the numerical one above. The SE of `x1` is then 0.06444 under `"inv.var"` and 0.06914 under `"case"`, for the weights and for the weights multiplied by 10.

## `estfun()` for gam and bam fits

`gam` objects use `estfun.glm()`, which multiplies `residuals(x, "working")` by `weights(x, "working")`. That product is not the score in two cases.

For families with a non-canonical link, *mgcv* fits by full Newton iterations. The working residuals it stores in `x$residuals` (`x$z - x$linear.predictors`) are the Newton ones, but `x$weights`, which `weights(x, "working")` returns, are the Fisher weights (they equal the working weights of the same `glm()`). The Newton weights are stored separately in `x$working.weights`, and `x$working.weights * residuals(x, "working")` equals the score exactly; the product with the Fisher weights does not. For a `Gamma("log")` model with no smooths, the coefficients equal those of the same `glm()`, but the largest column sum of `estfun()` is 35.8 (0.0003 for the glm), and the SE of `x1` is 0.13133 (0.02687 for the glm). Scores computed from the family, `prior.weights * (y - mu) * mu.eta(eta) / variance(mu)`, sum to 0, and divided by the same dispersion that `bread.gam()` multiplies by (so that it cancels in `sandwich()`), they reproduce the glm SE of 0.02687. That dispersion is itself computed from the mismatched product, so it is not the scale estimate of the fit, but it cancels as long as `estfun()` and `bread()` use the same value.

For `bam()` fits, the working residuals are also scaled differently. For a gaussian `bam()`, `x$residuals`, which `residuals(x, "working")` returns, equals `sqrt(w) * (y - fitted)`, while `weights(x, "working")` equals `w`, so the scores carry an extra `sqrt(w)`. For a gaussian `bam()` with no smooths, the SE of `x1` is 0.11155 against 0.08916 for `gam()` and `lm()`, and 0.35276 with the weights multiplied by 10. This may be better reported to Simon Wood as a problem with how `bam()` stores its working residuals, but computing the scores from the family as above avoids it in either case.

I'm happy to send patches for any of these if that would help.
