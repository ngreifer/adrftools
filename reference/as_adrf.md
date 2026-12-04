# Create an ADRF from estimates on a grid

`as_adrf()` creates an `<effect_curve>` object from estimates of the
average dose-response function (ADRF) computed elsewhere at a grid of
treatment values, along with their covariance matrix. The result can be
printed, plotted, and tested like the output of
[`adrf()`](https://ngreifer.github.io/adrftools/reference/adrf.md). A
method converts the output of
[`clarify::sim_adrf()`](https://iqss.github.io/clarify/reference/sim_adrf.html)
, including its simulated draws.

## Usage

``` r
as_adrf(x, ...)

# Default S3 method
as_adrf(
  x,
  values,
  vcov = NULL,
  treat = "treat",
  by = NULL,
  family = NULL,
  response = NULL,
  df = Inf,
  ...
)

# S3 method for class 'clarify_adrf'
as_adrf(x, family = NULL, response = NULL, ...)
```

## Arguments

- x:

  for the default method, a numeric vector of estimates of the ADRF, one
  for each treatment value in `values` (and, when `by` is supplied, for
  each subgroup). For the `clarify_adrf` method, the output of
  [`clarify::sim_adrf()`](https://iqss.github.io/clarify/reference/sim_adrf.html)
  .

- ...:

  further arguments passed to other methods; ignored by the default
  method.

- values:

  a numeric vector of the treatment values at which the estimates in `x`
  were computed, with one value for each estimate. The treatment values
  need not be equally spaced, but when `by` is supplied, the same
  treatment values must appear in every subgroup. The estimates can be
  supplied in any order; they will be sorted by subgroup and treatment
  value.

- vcov:

  optional; the covariance matrix of the estimates in `x`, with one row
  and one column for each estimate, in the same order as `x`. It must be
  symmetric and positive semidefinite. If omitted, the effect curve has
  point estimates only, and no inference can be performed. Standard
  errors alone cannot be supplied; see Details.

- treat:

  a string containing the name of the treatment, which is used as the
  name of the argument to the effect curve and in printed and plotted
  output. Default is `"treat"`.

- by:

  optional; a data frame with one row for each estimate in `x`
  identifying the subgroup in which that estimate was computed, with one
  column for each variable defining the subgroups. Can also be a vector
  or a named list of vectors. Supplying `by` allows the effect curves to
  be compared across subgroups using
  [`curve_contrast()`](https://ngreifer.github.io/adrftools/reference/curve_contrast.md).

- family:

  optional; a family object (e.g.,
  [`binomial()`](https://rdrr.io/r/stats/family.html)), a family
  function, or the name of one (e.g., `"binomial"`), describing the
  scale of the estimates. When supplied, `transform = TRUE` in
  [`summary.effect_curve()`](https://ngreifer.github.io/adrftools/reference/summary.effect_curve.md),
  [`plot.effect_curve()`](https://ngreifer.github.io/adrftools/reference/plot.effect_curve.md),
  and
  [`summary.curve_est()`](https://ngreifer.github.io/adrftools/reference/summary.curve_est.md)
  computes intervals and performs tests on the scale of the family's
  link (e.g., the logit scale for probabilities with
  [`binomial()`](https://rdrr.io/r/stats/family.html)). Default is to
  use the identity link, except for the `clarify_adrf` method, for which
  the default is the family of the model when
  [`clarify::sim_adrf()`](https://iqss.github.io/clarify/reference/sim_adrf.html)
  stored it and the estimates are on the scale of the outcome. Only used
  when the result is an ADRF.

- response:

  optional; a string containing the name of the outcome, which is used
  in printed output and in the axis label of the plot. For the
  `clarify_adrf` method, the default is the name of the outcome when
  [`clarify::sim_adrf()`](https://iqss.github.io/clarify/reference/sim_adrf.html)
  stored it.

- df:

  the "denominator" degrees of freedom to use for tests and confidence
  intervals by default. Default is `Inf`, which uses the normal and
  \\\chi^2\\ distributions; this can be overridden by the `df` argument
  of the functions that perform inference.

## Value

An object of class `<effect_curve>`, just like the output of
[`adrf()`](https://ngreifer.github.io/adrftools/reference/adrf.md) or,
for the output of `clarify::sim_adrf(contrast = "amef")`, of
[`amef()`](https://ngreifer.github.io/adrftools/reference/amef.md). See
[`effect_curve`](https://ngreifer.github.io/adrftools/reference/effect_curve.md)
for details on this function and its outputs.

## Details

`as_adrf()` allows estimates of an ADRF from methods not supported by
[`adrf()`](https://ngreifer.github.io/adrftools/reference/adrf.md)
(e.g., a doubly robust estimator, or average adjusted predictions from
[`marginaleffects::avg_predictions()`](https://rdrr.io/pkg/marginaleffects/man/predictions.html)
for a model
[`adrf()`](https://ngreifer.github.io/adrftools/reference/adrf.md) does
not support) to be used with the tools *adrftools* provides for
characterizing and testing effect curves. The supplied treatment values
serve as the grid points of the effect curve, and estimates between them
are interpolated as described at
[`effect_curve`](https://ngreifer.github.io/adrftools/reference/effect_curve.md),
so a fine grid (e.g., 51 points, the default in
[`adrf()`](https://ngreifer.github.io/adrftools/reference/adrf.md)) is
required for accurate estimates between grid points and for the omnibus
tests in
[`summary.effect_curve()`](https://ngreifer.github.io/adrftools/reference/summary.effect_curve.md),
which integrate over the grid. The grid does not have to be equally
spaced (e.g., it can be the quantiles of the treatment), but where the
gaps between grid points are wide, the interpolated estimates and the
integrals are less accurate, so no region of the range should be covered
only sparsely.

The covariance matrix must contain the covariances between all the
estimates, not only their variances. Simultaneous confidence bands,
omnibus tests, projections, the AMEF, and contrasts all depend on how
the estimates vary together, so standard errors alone (which some
packages report) are not enough. A covariance matrix that is not exactly
symmetric (e.g., because of rounding) is made symmetric. The inference
uses Wald tests and intervals based on the supplied covariance matrix,
which is labeled as "user-supplied" in printed output.

The result can be supplied to
[`plot.effect_curve()`](https://ngreifer.github.io/adrftools/reference/plot.effect_curve.md),
[`summary.effect_curve()`](https://ngreifer.github.io/adrftools/reference/summary.effect_curve.md),
[`curve_projection()`](https://ngreifer.github.io/adrftools/reference/curve_projection.md),
[`amef()`](https://ngreifer.github.io/adrftools/reference/amef.md),
[`reference_curve()`](https://ngreifer.github.io/adrftools/reference/reference_curve.md),
[`point_contrast()`](https://ngreifer.github.io/adrftools/reference/point_contrast.md),
and, when `by` is supplied,
[`curve_contrast()`](https://ngreifer.github.io/adrftools/reference/curve_contrast.md),
and can be called to compute estimates at new treatment values within
the range of the grid. Because no model or data is supplied, nothing can
be re-estimated: the range of the effect curve and the subgroups are
those supplied, `integrate = "empirical"` cannot be used in
[`summary.effect_curve()`](https://ngreifer.github.io/adrftools/reference/summary.effect_curve.md)
or
[`curve_projection()`](https://ngreifer.github.io/adrftools/reference/curve_projection.md)
because the distribution of the treatment is unknown, and the
uncertainty cannot be estimated by a different method than the one used
to compute `vcov`. To estimate a shift curve or the average derivative
effect, use
[`shift_curve()`](https://ngreifer.github.io/adrftools/reference/shift_curve.md)
and [`ade()`](https://ngreifer.github.io/adrftools/reference/ade.md)
with the fitted model.

### Simulation-based inference with *clarify*

The `clarify_adrf` method takes the treatment, the treatment values, the
estimates, and the simulated draws from the output of
[`clarify::sim_adrf()`](https://iqss.github.io/clarify/reference/sim_adrf.html)
. The estimates are those computed from the original model coefficients,
as in
[`clarify::summary.clarify_est()`](https://iqss.github.io/clarify/reference/summary.clarify_est.html)
, and the simulated draws are treated as draws from a (quasi-Bayesian)
posterior, so intervals and p-values are computed from them as for
Bayesian models in
[`adrf()`](https://ngreifer.github.io/adrftools/reference/adrf.md) and
are labeled "posterior" in printed output. When
[`clarify::sim_adrf()`](https://iqss.github.io/clarify/reference/sim_adrf.html)
was called with `contrast = "amef"`, the result is an AMEF rather than
an ADRF; its estimates are the derivatives of the average predictions
computed by *clarify*, which are more accurate than those
[`amef()`](https://ngreifer.github.io/adrftools/reference/amef.md)
computes from an interpolated ADRF, especially on the coarse grid
[`clarify::sim_adrf()`](https://iqss.github.io/clarify/reference/sim_adrf.html)
uses by default (21 points). Calling
[`amef()`](https://ngreifer.github.io/adrftools/reference/amef.md) on it
is not allowed, because it is already a derivative.

Versions of *clarify* after 0.2.3 also store the subgroups defined by
the `by` argument of
[`clarify::sim_adrf()`](https://iqss.github.io/clarify/reference/sim_adrf.html)
, the name of the outcome, and the family of the model. When `by` was
supplied, the result has an effect curve for each subgroup, as with the
`by` argument of
[`adrf()`](https://ngreifer.github.io/adrftools/reference/adrf.md), so
the curves can be compared using
[`curve_contrast()`](https://ngreifer.github.io/adrftools/reference/curve_contrast.md).
The family is used for `transform = TRUE` in
[`summary.effect_curve()`](https://ngreifer.github.io/adrftools/reference/summary.effect_curve.md),
[`plot.effect_curve()`](https://ngreifer.github.io/adrftools/reference/plot.effect_curve.md),
and
[`summary.curve_est()`](https://ngreifer.github.io/adrftools/reference/summary.curve_est.md)
when the estimates are on the scale of the outcome (i.e., `type` was not
supplied to
[`clarify::sim_adrf()`](https://iqss.github.io/clarify/reference/sim_adrf.html)
or was `"response"`), as it is for the output of
[`adrf()`](https://ngreifer.github.io/adrftools/reference/adrf.md).
Output computed with `by` by earlier versions of *clarify* cannot be
converted, because they store the subgroups only in the labels of the
estimates, from which they cannot be recovered reliably; update
*clarify*, or compute the ADRF in each subgroup separately using the
`subset` argument of
[`clarify::sim_adrf()`](https://iqss.github.io/clarify/reference/sim_adrf.html)
. The outcome and family are not available from earlier versions, so
they must be supplied to `response` and `family` if needed.

## See also

- [`adrf()`](https://ngreifer.github.io/adrftools/reference/adrf.md) for
  estimating the ADRF from a fitted model

- [`effect_curve`](https://ngreifer.github.io/adrftools/reference/effect_curve.md)
  for computing estimates along the ADRF

- [`plot.effect_curve()`](https://ngreifer.github.io/adrftools/reference/plot.effect_curve.md)
  for plotting the ADRF

- [`summary.effect_curve()`](https://ngreifer.github.io/adrftools/reference/summary.effect_curve.md)
  for testing hypotheses about the ADRF

## Examples

``` r
data("nhanes3lead")

fit <- lm(Math ~ poly(logBLL, 5) *
            (Male + Age + Race + PIR +
               Enough_Food),
          data = nhanes3lead)

# Average predictions on a grid of logBLL,
# computed with marginaleffects
p <- marginaleffects::avg_predictions(
  fit,
  variables = list(logBLL = seq(-.5, 2, length.out = 51)),
  vcov = "unconditional"
)

adrf1 <- as_adrf(p$estimate, values = p$logBLL,
                 vcov = vcov(p), treat = "logBLL",
                 response = "Math")

adrf1
#> An <effect_curve> object
#> 
#>  - curve type: ADRF
#>  - response: Math
#>  - treatment: logBLL
#>    + range: -0.5 to 2
#>    + grid points: 51
#>  - inference: user-supplied
#> 

plot(adrf1)


# Omnibus test of a flat ADRF
summary(adrf1)
#>                   Omnibus Curve Test
#> ───────────────────────────────────────────────────────
#> H₀: ADRF is flat for values of logBLL between -0.5 and
#>     2
#> 
#>   P-value
#>  < 0.0001
#> ───────────────────────────────────────────────────────
#> Computed using the Imhof approximation
#>   * Saddlepoint approximation used for p-values below .0001

# AMEF of the converted ADRF
amef(adrf1)(logBLL = c(0, 1, 2)) |>
  summary()
#>                       AMEF Estimates
#> ───────────────────────────────────────────────────────────
#>  logBLL Estimate Std. Error       z P-value  CI Low CI High
#>       0  -0.2467     0.4057 -0.6081  0.8675 -1.1964  0.7029
#>       1  -0.7282     0.2657 -2.7407  0.0167 -1.3501 -0.1063
#>       2  -1.0602     0.6315 -1.6789  0.2169 -2.5381  0.4178
#> ───────────────────────────────────────────────────────────
#> Inference: user-supplied, simultaneous
#> Confidence level: 95% (z* = 2.34)
#> Null value: 0
```
