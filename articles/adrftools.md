# Estimating the ADRF with adrftools

## Introduction

*adrftools* contains functions to support effect estimation, inference,
and visualization with continuous (i.e., non-discrete) treatments. The
primary estimand with a continuous treatment is the average
dose-response function (ADRF), \\ \theta\_\text{ADRF}(a) = E\[Y(a)\]
\\where \\Y(a)\\ is the potential outcome under treatment value \\a\\
and \\E\[.\]\\ is the expectation operator, here taken over the
distribution of covariates \\X\\ in the population, where \\Y(a) =
h_a(X)\\ for some function \\h_a()\\. Unlike with categorical treatments
for which the treatment effect can be understood as a contrast between
expected potential outcomes under the fixed treatment levels, the effect
of a continuous treatment is a function, which makes interpreting it and
communicating it challenging. *adrftools* aims to simplify these tasks
while allowing for a rich understanding of the relationship being
studied.

When certain causal assumptions are met by the data and study design,
the ADRF can be identified as \\ E \left\[ Y(a) \right\] = E_X \left\[ E
\left\[ Y\|A=a, X \right\] \right\] \\Much of the effort in the causal
inference literature has been on finding consistent estimators of this
function. This is often quite challenging because in addition to
requiring knowledge of the relationship between \\X\\ and \\A\\ or
between \\X\\ and \\Y\\ (or both), it requires knowledge about the
relationship between \\A\\ and \\Y\\. With categorical treatments, this
latter relationship is direct. Popular methods for adjusting for \\X\\
in estimating the ADRF include weighting, g-computation, and
doubly-robust approaches. See Zhang et al.
([2016](#ref-zhangCausalInferenceQuantitative2016)) for a review of
these methods.

A full characterization of the ADRF can involve multiple steps. Often,
the ADRF does not correspond directly to a set of coefficients in the
outcome model. Rather, it must be computed for each treatment value from
the outcome model parameters using g-computation. This means simply
writing down the ADRF as a function of parameters is either impossible
or would fail to provide interpretable information about the effect of
treatment. There are a few solutions to this problem: one is to
visualize the ADRF in a plot. Another is to project a simpler function
onto the ADRF as a more interpretable summary; this strategy is
described in Neugebauer and Laan
([2007](#ref-neugebauerNonparametricCausalEffects2007)). *adrftools*
provides functionality for both of these strategies.

One may also want to perform inference on the ADRF to answer substantive
questions, such as whether the ADRF is flat, whether the ADRF is linear,
or whether the slope of a linear projection of the ADRF is nonzero.
Inference for the ADRF can be challenging, as multiple sources of
uncertainty must be accounted for, including sampling from the
population, estimation of weights to balance covariates, and estimation
of the outcome model parameters. *adrftools* offers methods to account
for this uncertainty when performing inference on the ADRF.

### Effect Curves

The ADRF is one of a variety of functions we call “effect curves”, which
are functions of the treatment. The following are the effect curves
available in *adrftools*:

- The ADRF: \\\theta\_\text{ADRF}(a) = E\[Y(a)\]\\
- A subgroup ADRF (where \\G\\ is a grouping variable and \\g\\ is a
  level of \\G\\): \\\theta\_{\text{ADRF},g}(a) =
  E\left\[Y(a)\|G=g\right\]\\
- The average marginal effect function (AMEF)—the derivative of the
  ADRF: \\\theta\_\text{AMEF}(a) =
  \frac{d\theta\_\text{ADRF}(t)}{dt}\Bigr\|\_{t = a}\\
- The reference effect curve—the contrast between each point on an
  effect curve (\\\theta(a)\\) and a given (fixed) value on that curve
  (\\\theta(a_0)\\): \\\theta\_\text{ref}(a; a_0) = \theta(a) -
  \theta(a_0)\\
- The effect curve contrast—the contrast between effect curves computed
  within subgroups \\G=g_1\\ and \\G=g_2\\: \\\theta\_\text{contr}(a;
  g_1, g_2) = \theta\_{g_1}(a) - \theta\_{g_2}(a)\\

All of these are linear functions of the ADRF, which means if we can
account for uncertainty in the ADRF, we can account for uncertainty in
the effect curves derived from it using the delta method.

*adrftools* can also estimate shift curves, which describe the expected
outcome if each unit’s treatment were changed from the value it actually
received (e.g., increased by a fixed amount) rather than set to the same
value for everyone, and the average derivative effect (ADE), the
derivative of the shift curve at a shift of 0. Because these involve
only treatment values near those each unit actually received, they rely
on weaker assumptions than the ADRF when the treatment is strongly
related to the covariates, and the ADE provides a single-number summary
of the effect of the treatment. Shift curves and the ADE are computed
using
[`shift_curve()`](https://ngreifer.github.io/adrftools/reference/shift_curve.md)
and [`ade()`](https://ngreifer.github.io/adrftools/reference/ade.md);
see
[`vignette("shift-effects")`](https://ngreifer.github.io/adrftools/articles/shift-effects.md)
for details.

### This Guide

In this guide, we will walk through a standard analysis, demonstrating
how we can use *adrftools* to perform the tasks above. First we’ll load
*adrftools* using [`library()`](https://rdrr.io/r/base/library.html).

``` r

library(adrftools)
```

In what follows, we’ll describe the dataset used in this tutorial and
the help files of the package functions. Next, we’ll describe the basics
of the package as it is used to construct, visualize, and perform
inference on the ADRF. Next we’ll discuss other effect curves, and
finally other scenarios that require special attention (non-continuous
outcome, multiply imputed data, and sampling and balancing weights).

## The Data

The data we use in this guide is the `nhanes3lead` dataset that comes
with *adrftools*. This data is a subset of the NHANES III survey. We
will estimate and characterize the effect of blood lead levels on
cognitive test scores, adjusting for potential confounders.

``` r

data("nhanes3lead")

head(nhanes3lead)
##         Age Male     Race   PIR Enough_Food Smoke_in_Home Smoke_Pregnant NICU     logBLL Math Reading Block Digit   MEC_wt
## 1 10.583333    0    White 1.266           1             0              0    0 -0.3566749   10       8    12     7  7785.67
## 2  7.166667    0    Black 0.603           1             1              1    0  2.0014800   13       9     8    12 11001.98
## 3 11.916667    0 Hispanic 3.173           1             0              0    0  1.3609766    6      10    11     7  7024.62
## 4  6.583333    1    White 1.543           1             1              0    0  1.1631508    6       5     8     5  7901.41
## 5  8.250000    0    White 3.043           1             0              0    0  0.7419373    8       9    14     8  9997.87
## 6  8.250000    1    Other 1.746           1             1              0    0  1.3609766   12      10    11     8 11979.76
```

The treatment variable is `logBLL`, the natural log of blood lead levels
in μg/dL, and for this analysis, we will use `Math` as the outcome
variable, which is the score on the WISC Math test. Covariates include
`Age`, `Male`, `Race`, `PIR`, `Enough_Food`, `Smoke_in_Home`,
`Smoke_Pregnant`, and `NICU`.

## Analysis

We will use g-computation to estimate the ADRF of `logBLL` on `Math`
adjusting for the covariates. It is also possible to use weighted
g-computation or propensity score weighting alone to adjust for the
covariates; we will demonstrate those in the section “Additional
Scenarios”. The procedure for these is essentially the same.

We will use *adrftools* to answer the following research questions:

- What does the ADRF look like?
- Is the ADRF flat?
- Is the ADRF linear?
- What is the linear projection of the ADRF? Is its slope zero?
- What is the expected difference in Math scores under a low and high
  level of blood lead exposure?

### Fitting the outcome model

The first step is to fit the outcome model. This model is not to be
interpreted and should be flexible enough to capture nonlinear
relationships, especially between the treatment and the outcome.
*adrftools* supports any model also supported by
[*marginaleffects*](https://cran.r-project.org/package=marginaleffects),
but performance is improved with models fit with
[`lm()`](https://rdrr.io/r/stats/lm.html) or
[`glm()`](https://rdrr.io/r/stats/glm.html).

Below, we use [`lm()`](https://rdrr.io/r/stats/lm.html) to fit a linear
regression of `Math` on `logBLL`, the covariates, and their interaction.
We will supply `logBLL` as a natural cubic spline with 5 degrees of
freedom to capture potential nonlinearities using
[`splines::ns()`](https://rdrr.io/r/splines/ns.html). We will also allow
the full ADRF to vary across levels of `Male` to allow us to examine sex
differences later.

``` r

fit <- lm(Math ~ splines::ns(logBLL, df = 5) * Male *
            (Age + Race + PIR + Enough_Food +
               Smoke_in_Home + Smoke_Pregnant + NICU),
          data = nhanes3lead)
```

We won’t even look at this model; none of its coefficients are
interpretable. Instead, we’ll use functions in *adrftools* to
characterize the ADRF and perform inference on it.

### Computing and plotting the ADRF

To compute the ADRF, we supply the outcome model to
[`adrf()`](https://ngreifer.github.io/adrftools/reference/adrf.md),
which also requires the name of the treatment to be supplied to `treat`.

``` r

adrf_bll <- adrf(fit, treat = "logBLL")
```

The ADRF is only evaluated for a range of treatment values. That range
can be controlled by the `range` argument to
[`adrf()`](https://ngreifer.github.io/adrftools/reference/adrf.md). By
default, the range is the middle 95% of treatment values, which in this
case corresponds to values from -0.3567 to 2.4248. It is important to
know this range because all inferences made generalize only to treatment
values in this range. Typically, values on the edges of the observed
treatment range are estimated with less certainty, and values beyond the
observed treatment range involve extrapolation.

[`adrf()`](https://ngreifer.github.io/adrftools/reference/adrf.md) also
provides options for uncertainty estimation using the `vcov` argument.
The default, `vcov = "unconditional"`, uses M-estimation to account for
uncertainty in estimation and sampling analytically as described by
Hansen and Overgaard ([2024](#ref-hansenVarianceEstimationAverage2024)),
with a small-sample adjustment based on the leverages of the units (see
[`?adrf`](https://ngreifer.github.io/adrftools/reference/adrf.md)); this
requires the model object to have `estfun()` and `bread()` methods.
Setting `vcov = "boot"` or `vcov = "fwb"` use the traditional or
fractional weighted bootstrap ([Xu et al. 2020](#ref-xu2020)),
respectively, as implemented in
[*fwb*](https://ngreifer.github.io/fwb/); these both also account for
sampling and estimation uncertainty. Finally, any argument to the `vcov`
argument of
[`marginaleffects::get_vcov()`](https://rdrr.io/pkg/marginaleffects/man/get_vcov.html)
can be supplied to perform conditional inference (i.e., treating the
sample as fixed); the “default” variance can be requested by setting
`vcov = "conditional"` (which typically just uses the
[`vcov()`](https://rdrr.io/r/stats/vcov.html) method for the model
object).

The output of
[`adrf()`](https://ngreifer.github.io/adrftools/reference/adrf.md) is an
`<effect_curve>` object. Printing the object displays some information
about the effect curve.

``` r

adrf_bll
## An <effect_curve> object
## 
##  - curve type: ADRF
##  - response: Math
##  - treatment: logBLL
##    + range: -0.3567 to 2.4248
##    + grid points: 51
##  - sample size: 2,521
##  - inference: unconditional (HC2)
```

An `<effect_curve>` object is a function that takes in values of the
treatment and returns estimates of the ADRF at those points. For
example, to display the ADRF estimates at values of `logBLL` equal to 0,
1, and 2, we can run the following:

``` r

adrf_bll(logBLL = c(0, 1, 2))
##  ADRF Estimates
## ────────────────
##  logBLL Estimate
##       0    8.421
##       1    8.025
##       2    7.146
## ────────────────
```

Perhaps the most useful summary of an effect curve is its plot, which we
can produce simply by running
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) on the
`<effect_curve>` object:

``` r

plot(adrf_bll)
```

![](adrftools_files/figure-html/unnamed-chunk-8-1.png)

The x-axis is the treatment and the y-axis is the value of the ADRF at
the treatment level (labeled \\\text{E\[Math\]}\\). The solid red line
is the ADRF and the pink ribbon is the 95% uniform confidence band.

By default, confidence bands are computed providing uniform coverage,
meaning the nominal rate refers to simultaneous coverage of all points
on the line rather than to a single given point ([Montiel Olea and
Plagborg-Møller 2019](#ref-montielolea2019)). Pointwise confidence bands
can instead be requested by setting `simultaneous = FALSE` in the call
to [`plot()`](https://rdrr.io/r/graphics/plot.default.html). This is
generally not recommended as it overstates the precision of the
estimated ADRF. The confidence level can be set with `conf_level`, and
if bootstrapping is used in
[`adrf()`](https://ngreifer.github.io/adrftools/reference/adrf.md), the
method of computing the confidence interval can be controlled by the
`ci.type` argument, which is passed to
[`fwb::summary.fwb()`](https://ngreifer.github.io/fwb/reference/summary.fwb.html).
Simultaneous coverage is only possible when `ci.type` is `"perc"`
(percentile confidence intervals, the default for bootstrapping) or
`"wald"`.

To compute confidence intervals around specific points of the ADRF, one
can use [`summary()`](https://rdrr.io/r/base/summary.html) on the output
of the `<effect_curve>` object:

``` r

adrf_bll(logBLL = c(0, 1, 2)) |>
  summary()
##               ADRF Estimates
## ──────────────────────────────────────────
##  logBLL Estimate Std. Error CI Low CI High
##       0    8.421     0.1742  8.006   8.837
##       1    8.025     0.1146  7.751   8.298
##       2    7.146     0.2268  6.604   7.687
## ──────────────────────────────────────────
## Inference: unconditional, simultaneous
## Confidence level: 95% (t* = 2.387, df = 2401)
```

[`summary()`](https://rdrr.io/r/base/summary.html) accepts the same
arguments as [`plot()`](https://rdrr.io/r/graphics/plot.default.html) to
control the confidence interval coverage and whether inference is
simultaneous. Unlike with
[`plot()`](https://rdrr.io/r/graphics/plot.default.html), with
[`summary()`](https://rdrr.io/r/base/summary.html), simultaneous
inference only accounts for the estimates requested, not the full effect
curve.

Points along the ADRF can be contrasted pairwise using
[`point_contrast()`](https://ngreifer.github.io/adrftools/reference/point_contrast.md)
on the output of the `<effect_curve>` object (and then using
[`summary()`](https://rdrr.io/r/base/summary.html) on that output):

``` r

adrf_bll(logBLL = c(0, 1, 2)) |>
  point_contrast() |>
  summary()
##                               ADRF Point Contrasts
## ────────────────────────────────────────────────────────────────────────────────
##                         Term Estimate Std. Error      t  P-value  CI Low CI High
##  [logBLL = 1] - [logBLL = 0]  -0.3964     0.2193 -1.807   0.1649 -0.9091  0.1163
##  [logBLL = 2] - [logBLL = 0]  -1.2757     0.2925 -4.362 < 0.0001 -1.9594 -0.5921
##  [logBLL = 2] - [logBLL = 1]  -0.8793     0.2748 -3.200   0.0039 -1.5217 -0.2370
## ────────────────────────────────────────────────────────────────────────────────
## Inference: unconditional, simultaneous
## Confidence level: 95% (t* = 2.338, df = 2401)
## Null value: 0
```

In addition to the contrast estimates and confidence intervals, test
statistics and p-values for the tests that the contrasts are equal to 0
are displayed. The `Null value` note below the table indicates the null
value used for the tests.

### Testing the ADRF

To test omnibus hypotheses about the ADRF, such as whether it is flat or
linear, we can use [`summary()`](https://rdrr.io/r/base/summary.html) on
the `<effect_curve>` object itself, rather than on its output. In
particular, [`summary()`](https://rdrr.io/r/base/summary.html) tests
whether a given projection of the ADRF is sufficient to characterize it.
This projection is determined by the argument to `hypothesis`. By
default, this is `"flat"`, which tests the null hypothesis that the ADRF
is flat. If this hypothesis is rejected, this implies there is some
effect of the treatment.

``` r

summary(adrf_bll)
##                   Omnibus Curve Test
## ───────────────────────────────────────────────────────
## H₀: ADRF is flat for values of logBLL between -0.3567
##     and 2.4248
## 
##   P-value
##  < 0.0001
## ───────────────────────────────────────────────────────
## Computed using the Imhof approximation
##   * Saddlepoint approximation used for p-values below .0001
```

This test works in two steps: first, the projection \\\hat{P}(a)\\ is
computed, and second, the residuals of the projection are used to
compute the test statistic. The test statistic \\T\\ is defined as

\\ T=\int\_{a\_\text{low}}^{a\_\text{high}} {\left(\hat{\theta}(a) -
\hat{P}(a) \right)^2 da} \\

where \\\hat{\theta}(a)\\ is the ADRF estimate at treatment value \\a\\
and \\a\_\text{low}\\ and \\a\_\text{high}\\ are the lower and upper
bounds of the treatment domain, respectively. If the ADRF is perfectly
flat, \\T=0\\ because the difference between the ADRF and its flat
projection will be 0. It is possible to compute the cumulative
distribution function (CDF) of \\T\\ under the null hypothesis that the
true ADRF is equal to the specified projection, and that CDF is used to
compute the p-value along with the test statistic \\T\\ computed in the
sample.

There are several methods of approximating the CDF, and this choice is
controlled by the `method` argument to
[`summary()`](https://rdrr.io/r/base/summary.html):

1.  Monte Carlo simulation of the distribution of \\T\\ under the null
    hypothesis (`method = "sim"`)
2.  Analytic approximation using functionality in the
    [*CompQuadForm*](https://cran.r-project.org/package=CompQuadForm)
    package (`method = "imhof"`, `"davies"`, or `"liu"`)
3.  Satterthwaite’s approximation based on moment matching to a scaled
    \\\chi^2\\ distribution, or to a scaled \\F\\ distribution when `df`
    is finite (`method = "satterthwaite"`)
4.  Kuonen’s saddlepoint approximation (`method = "saddlepoint"`)

`method = "imhof"` and `method = "sim"` are the most reliable. The
former is fast and deterministic, and so is used by default when the
*CompQuadForm* package is installed. The latter is slower and subject to
Monte Carlo error, but does not require any additional packages.
`method = "saddlepoint"` performs well, too, is very fast, does not
require any additional packages, and is used by default if the
*CompQuadForm* package is not installed.

`hypothesis` can also be `"linear"`, `"quadratic"`, `"cubic"`, or a
formula representing the projection to test. Rejecting the null
hypothesis indicates that the ADRF is more complicated than the supplied
model; for example, rejecting the null hypothesis for
`hypothesis = "linear"` means the ADRF is nonlinear, and failing to
reject the null hypothesis for `hypothesis = "quadratic"` means there is
not enough evidence to claim the ADRF is more complicated than a
quadratic model. Rejecting any of these hypotheses also rejects the null
hypothesis for a lower-order model, including `"flat"`.

Finally, `hypothesis` can be a single number, indicating the null
hypothesis that the ADRF is flat and equal to that value. Typically,
this is more useful when testing other effect curves that have a natural
null value (e.g., 0).

In the example above, the p-value for the test that the ADRF is flat in
the range listed is less than .0001, so we can reject the null
hypothesis that the line is flat and therefore claim that there is an
effect of `logBLL` on `Math`. We can also test whether the ADRF is
approximately linear:

``` r

summary(adrf_bll, hypothesis = "linear")
##                   Omnibus Curve Test
## ───────────────────────────────────────────────────────
## H₀: ADRF is linear for values of logBLL between
##     -0.3567 and 2.4248
## 
##  P-value
##   0.5278
## ───────────────────────────────────────────────────────
## Computed using the Imhof approximation
```

In this case, the high p-value indicates that we cannot reject the null
hypothesis that the ADRF is linear, even though there appears to be a
curve in the plot. We can interpret this as indicating that a linear
ADRF is consistent with the data, or, more precisely, that there isn’t
evidence that the ADRF is nonlinear.

It’s important to only interpret these tests within the range listed in
the test output. It is possible for the ADRF to have a different shape
beyond this range, and it is possible that including a different range
could change the results of the test. For example, including parts of
the ADRF that are estimated with less precision can make the whole test
less precise.

### Estimating a linear projection

Though we have characterized, visualized, and tested the ADRF in a
flexible way, there may be use in finding a simpler representation of it
that can be used as a more interpretable summary. We were unable to
reject the null hypothesis that the ADRF is linear, so we can try
projecting the ADRF onto a linear model to more easily interpret its
form as a slope and intercept. This will also allow us to make a firmer
statement about the magnitude and direction of the effect of `logBLL` on
`Math`. We don’t need to re-fit the outcome model; the outcome model
does not correspond to the ADRF because it is a conditional model,
whereas the ADRF marginalizes over the distribution of covariates.
Instead, we can use
[`curve_projection()`](https://ngreifer.github.io/adrftools/reference/curve_projection.md)
to perform the projection.

[`curve_projection()`](https://ngreifer.github.io/adrftools/reference/curve_projection.md)
takes in an `<effect_curve>` object and a projection model that includes
only the treatment. This model can be in any form, but in this case, it
makes sense to supply a simple linear model. Any value that can be
supplied to `hypothesis` in
[`summary()`](https://rdrr.io/r/base/summary.html) can be supplied to
the `model` argument of
[`curve_projection()`](https://ngreifer.github.io/adrftools/reference/curve_projection.md),
which essentially fits a linear regression of the effect curve estimates
on the treatment values and correctly accounts for the uncertainty in
the effect curve estimates for estimating the uncertainty of the
projection model parameters. The projection is formed by minimizing the
loss function

\\ \int\_{a\_\text{low}}^{a\_\text{high}}{\left(\hat{\theta}(a)-P(a;
\mathbf{\hat{b}})\right)^2 \\da} \\

where \\P(a; \mathbf{\hat{b}})\\ is the projection model with parameters
\\\mathbf{\hat{b}}=\\\hat{b}\_0,\\ \dots,\\ \hat{b}\_k \\\\ evaluated at
treatment value \\a\\. When requesting a linear projection,

\\ P(a; \mathbf{\hat{b}})=\hat b_0 + \hat b_1 a \\

Below, we fit the linear projection using
[`curve_projection()`](https://ngreifer.github.io/adrftools/reference/curve_projection.md):

``` r

proj <- curve_projection(adrf_bll, "linear")

summary(proj)
##                  ADRF Projection Coefficients
## ──────────────────────────────────────────────────────────────
##         Term Estimate Std. Error     t  P-value CI Low CI High
##  (Intercept)    8.485     0.1381 61.46 < 0.0001  8.215   8.756
##       logBLL   -0.612     0.1343 -4.56 < 0.0001 -0.876  -0.349
## ──────────────────────────────────────────────────────────────
## Inference: unconditional
## Confidence level: 95% (t* = 1.961, df = 2401)
## Null value: 0
```

The output of [`summary()`](https://rdrr.io/r/base/summary.html) is
similar to that when applied to an `<lm>` object; we can see the
coefficient estimates, standard errors, tests, and confidence intervals.
As expected, we find a negative slope that is significant at the .001
level, indicating that an increase in `logBLL` corresponds to a decrease
in average `Math` scores.

We can plot the projection either alone or on top of the ADRF plot. To
plot it alone, we can simply use
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) on the
[`curve_projection()`](https://ngreifer.github.io/adrftools/reference/curve_projection.md)
output:

``` r

plot(proj)
```

![](adrftools_files/figure-html/unnamed-chunk-14-1.png)

This plot is similar in interpretation to the ADRF plot.

To add the projection to the original estimated ADRF plot, we can supply
the
[`curve_projection()`](https://ngreifer.github.io/adrftools/reference/curve_projection.md)
output to the `proj` argument of
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) applied to the
original `<effect_curve>` object:

``` r

plot(adrf_bll, proj = proj)
```

![](adrftools_files/figure-html/unnamed-chunk-15-1.png)

The dashed line is the projection, and the solid line and shaded region
correspond to the original ADRF estimate and the original ADRF
estimate’s confidence bands.

Two nested projection models can be compared with a Wald test using
[`anova()`](https://rdrr.io/r/stats/anova.html), just as for typical
linear models.

### Weighting treatment values

The test statistic and the projection loss above both integrate over the
treatment range with every treatment value counted equally. This is
controlled by the `integrate` argument to
[`summary()`](https://rdrr.io/r/base/summary.html) and
[`curve_projection()`](https://ngreifer.github.io/adrftools/reference/curve_projection.md).
The default, `integrate = "uniform"`, gives every value in the range the
same weight. Setting `integrate = "empirical"` instead weights each
treatment value by an estimate of the density of the treatment,
\\f(a)\\, so that, for example, the test statistic becomes

\\ T=\int\_{a\_\text{low}}^{a\_\text{high}} {\left(\hat{\theta}(a) -
\hat{P}(a) \right)^2 f(a) \\ da} \\

with \\f(a)\\ scaled to integrate to 1 over the range, and the
projection loss is weighted the same way. Values of the treatment that
many units receive count more than values few units receive.
Equivalently, empirical weighting is uniform weighting on the scale of
the treatment’s percentiles rather than on the scale of the treatment
itself.

For the omnibus tests, the choice does not change the null hypothesis.
Because the estimated density is positive throughout the range, \\T\\ is
0 under either option only when the effect curve is equal to the
projection everywhere in the range, so both options test the same
hypothesis; they differ in which departures from it they are most able
to detect. The ADRF is estimated least precisely where the treatment is
sparse, typically near the edges of the range, and that is also where
its estimate depends most on the functional form of the outcome model
rather than on the data. Empirical weighting gives those regions the
least weight, which can increase power when the treatment is unevenly
distributed and makes the test less sensitive to errors in
extrapolation. The cost is that departures from the null hypothesis in
those regions count for less, even when they are where the substantive
question lies (e.g., a threshold at high blood lead levels, which few
children have). When the treatment is close to evenly distributed over
the range, the two options give nearly the same result. As with any
test, the choice should be made before seeing the results rather than by
comparing p-values.

For projections, the choice changes the projection itself. If the
projection model fit the ADRF exactly, both options would yield the same
coefficients, but a projection is a summary of the ADRF, so it almost
never fits exactly, and the weighting determines which parts of the ADRF
the summary describes ([Neugebauer and Laan
2007](#ref-neugebauerNonparametricCausalEffects2007)). For example, the
slope of a linear projection is a weighted average of the AMEF (the
derivative of the ADRF) across treatment values ([Yitzhaki
1996](#ref-yitzhakiUsingLinearRegressions1996)). With uniform weighting,
the weights are highest in the middle of the range and fall to 0 at its
ends, regardless of how the treatment is distributed. With empirical
weighting, they are concentrated where the treatment is common. Neither
slope is the ADE; see
[`vignette("shift-effects")`](https://ngreifer.github.io/adrftools/articles/shift-effects.md)
for how these quantities relate. A uniform projection describes the ADRF
over the range of the treatment, so two populations with the same ADRF
over the same range have the same uniform projection even if the
treatment is distributed differently in each. An empirical projection
describes the ADRF as it applies to the population at hand, giving each
treatment value weight in proportion to how many units receive it.

Uniform weighting also depends on the scale on which the treatment is
measured, whereas empirical weighting does not. Here, the treatment is
`logBLL`, so uniform weighting gives equal weight to equal intervals of
log blood lead levels; for example, the interval from 1 to 2 μg/dL
counts as much as the interval from 5 to 10 μg/dL, because both span the
same distance on the log scale. Had the ADRF been computed over blood
lead levels in μg/dL instead, uniform weighting would have given the
second interval five times the weight of the first. Empirical weighting
depends only on the proportion of units in each interval, so it gives
the same results for any monotone transformation of the treatment.
Uniform weighting is most natural when equal intervals of the treatment
are substantively comparable on the scale used.

Below, we test whether the ADRF is linear and estimate its linear
projection with empirical weighting.

``` r

summary(adrf_bll, hypothesis = "linear",
        integrate = "empirical")
##                   Omnibus Curve Test
## ───────────────────────────────────────────────────────
## H₀: ADRF is linear for values of logBLL between
##     -0.3567 and 2.4248
## 
##  P-value
##   0.4863
## ───────────────────────────────────────────────────────
## Computed using the Imhof approximation
## Deviations weighted by the distribution of logBLL

proj_e <- curve_projection(adrf_bll, "linear",
                           integrate = "empirical")

summary(proj_e)
##                  ADRF Projection Coefficients
## ──────────────────────────────────────────────────────────────
##         Term Estimate Std. Error     t  P-value CI Low CI High
##  (Intercept)    8.563     0.1342 63.81 < 0.0001  8.300   8.826
##       logBLL   -0.658     0.1272 -5.17 < 0.0001 -0.907  -0.408
## ──────────────────────────────────────────────────────────────
## Inference: unconditional
## Confidence level: 95% (t* = 1.961, df = 2401)
## Null value: 0
```

The conclusion of the test is the same as with uniform weighting. The
slope of the empirical projection, -0.658, is slightly steeper than that
of the uniform projection, -0.612, and its standard error is slightly
smaller (0.127 compared to 0.134), reflecting the lower weight given to
the less precisely estimated edges of the range. The two slopes describe
different summaries of the same ADRF, so they are not competing
estimates of a single quantity.

There are a few other considerations when using empirical weighting.
When `by` is supplied to
[`adrf()`](https://ngreifer.github.io/adrftools/reference/adrf.md) to
compute subgroup ADRFs (described below), the projection in each
subgroup is weighted by the density of the treatment in that subgroup,
so differences in empirical projection coefficients across subgroups can
reflect differences in the distribution of the treatment as well as
differences in the subgroup ADRFs; with uniform weighting, all subgroups
are weighted the same way. Contrasts between subgroup ADRFs computed
with
[`curve_contrast()`](https://ngreifer.github.io/adrftools/reference/curve_contrast.md)
use the density of the treatment in the subgroups pooled, so both
subgroups are weighted the same way in tests of the contrast. Finally,
the density is estimated from the sample and treated as known, so the
standard errors of an empirical projection are those of the projection
weighted by the sample distribution of the treatment, and they do not
account for the estimation of the density.

### Other effect curves

There is more to learn about the effect of the treatment on the outcome
than the ADRF alone can provide. Other effect curves help us answer
substantive questions about this effect. Below, we’ll describe computing
reference effect curves, the average marginal effect function (AMEF),
subgroup ADRFs, and contrasts between subgroup ADRFs. All these steps
use the ADRF as a building block.

#### Reference effect curves

A reference effect curve is a function representing the contrast between
the ADRF and the ADRF at a single level of the treatment. For example,
one may be interested in characterizing the effect of treatment as the
difference between the ADRF at nonzero treatment values and the ADRF
with treatment set to 0.

To compute a reference effect curve for the ADRF, we can supply the ADRF
to
[`reference_curve()`](https://ngreifer.github.io/adrftools/reference/reference_curve.md),
supplying an argument to `reference` corresponding to the level of the
treatment to use as the reference. Below, we set the reference to 0
(which is arbitrary in this example because the treatment is on a log
scale).

``` r

adrf_bll_ref <- reference_curve(adrf_bll, reference = 0)
```

This produces a `<reference_curve>` object, which, when printed,
displays the reference level.

``` r

adrf_bll_ref
## An <effect_curve> object
## 
##  - curve type: ADRF reference
##  - response: Math
##  - treatment: logBLL
##    + range: -0.3567 to 2.4248
##    + grid points: 52
##  - reference level: 0
##  - sample size: 2,521
##  - inference: unconditional (HC2)
```

We can plot the reference curve, which will essentially be the original
ADRF shifted so that the curve height at the reference level is equal to
0.

``` r

plot(adrf_bll_ref)
```

![](adrftools_files/figure-html/unnamed-chunk-19-1.png)

Notice that the confidence bands narrow for treatment levels close to
the reference level; we have greater certainty about ADRF deviations
from its value at the reference level in that region.

We can use [`summary()`](https://rdrr.io/r/base/summary.html) to test
whether the reference curve is equal to 0 everywhere, which tests
whether the ADRF differs from its value at the reference level:

``` r

summary(adrf_bll_ref)
##                   Omnibus Curve Test
## ───────────────────────────────────────────────────────
## H₀: ADRF difference from reference (logBLL = 0) is 0
##     for values of logBLL between -0.3567 and 2.4248
## 
##   P-value
##  < 0.0001
## ───────────────────────────────────────────────────────
## Computed using the Imhof approximation
##   * Saddlepoint approximation used for p-values below .0001
```

Theoretically, this is equivalent to testing whether the ADRF is flat
(no matter what the reference level is set to), though there may be
slight differences between the results of this test and those of the
test for flatness applied directly to the ADRF.

We can test whether individual values of the ADRF differ from the value
of the ADRF at the reference level by calling
[`summary()`](https://rdrr.io/r/base/summary.html) on the output of the
`<reference_curve>` object applied to the desired treatment levels:

``` r

adrf_bll_ref(logBLL = c(.5, 1, 1.5)) |>
  summary()
##                  ADRF Reference Estimates
## ───────────────────────────────────────────────────────────
##  logBLL Estimate Std. Error      t  P-value  CI Low CI High
##     0.5  -0.1113     0.1529 -0.728   0.7839 -0.4673  0.2446
##     1.0  -0.3964     0.2193 -1.807   0.1623 -0.9070  0.1142
##     1.5  -0.9598     0.2294 -4.184 < 0.0001 -1.4938 -0.4258
## ───────────────────────────────────────────────────────────
## Inference: unconditional, simultaneous
## Confidence level: 95% (t* = 2.328, df = 2401)
## Reference: logBLL = 0 | Null value: 0
```

From this output, we can see that the value of the ADRF at
`logBLL = 1.5` differs from that at `logBLL = 0` with a tiny p-value.
The note below the table indicates the value of the reference and the
null value for the hypothesis tests.

#### The AMEF

The AMEF is the derivative of the ADRF. Because it is a level of
abstraction away from the ADRF, it can be more challenging to interpret.
Each point on the AMEF represents the instantaneous effect of the
treatment on the outcome. Where the AMEF is 0, the ADRF is flat. In
*adrftools*,
[`amef()`](https://ngreifer.github.io/adrftools/reference/amef.md) can
be used to compute the AMEF by supplying to it an `<effect_curve>`
object.

``` r

amef_bll <- amef(adrf_bll)

amef_bll
## An <effect_curve> object
## 
##  - curve type: AMEF
##  - response: Math
##  - treatment: logBLL
##    + range: -0.3567 to 2.4248
##    + grid points: 51
##  - sample size: 2,521
##  - inference: unconditional (HC2)
```

The result is an `<amef_curve>` object, which, like all `<effect_curve>`
objects, is a function. We can plot the AMEF with
[`plot()`](https://rdrr.io/r/graphics/plot.default.html).

``` r

plot(amef_bll)
```

![](adrftools_files/figure-html/unnamed-chunk-23-1.png)

Unlike when plotting the ADRF, plotting the AMEF automatically includes
a horizontal line with a y-intercept of 0. This can be controlled with
the `null` argument to
[`plot()`](https://rdrr.io/r/graphics/plot.default.html).

We can compute estimates of the AMEF as specific values by supplying
those values to the `<amef_curve>` object and using
[`summary()`](https://rdrr.io/r/base/summary.html) to examine its
output:

``` r

amef_bll(c(0, 1, 2)) |>
  summary()
##                       AMEF Estimates
## ───────────────────────────────────────────────────────────
##  logBLL Estimate Std. Error       t P-value  CI Low CI High
##       0  -0.0982     0.5427 -0.1810  0.9970 -1.3937  1.1972
##       1  -0.8166     0.6745 -1.2107  0.5317 -2.4263  0.7932
##       2  -0.1605     0.7058 -0.2275  0.9940 -1.8452  1.5241
## ───────────────────────────────────────────────────────────
## Inference: unconditional, simultaneous
## Confidence level: 95% (t* = 2.387, df = 2401)
## Null value: 0
```

Here, a p-value for the test that the AMEF value is equal to 0 is
displayed along with confidence intervals. The null value for this test
can be controlled with the `null` argument to
[`summary()`](https://rdrr.io/r/base/summary.html).

Testing whether the AMEF is uniformly equal to 0 is theoretically
equivalent to testing whether the ADRF is flat. We can perform this test
using [`summary()`](https://rdrr.io/r/base/summary.html) on the
`<amef_curve>` object itself. The default value for `hypothesis` is 0 to
test whether the AMEF is 0 everywhere.

``` r

summary(amef_bll)
##                   Omnibus Curve Test
## ───────────────────────────────────────────────────────
## H₀: AMEF is 0 for values of logBLL between -0.3567 and
##     2.4248
## 
##  P-value
##    0.403
## ───────────────────────────────────────────────────────
## Computed using the Imhof approximation
```

Conclusions from the test that the ADRF is flat and that the AMEF is 0
may differ due to differing sensitivities to local alternatives between
the tests. More research is needed to understand these differences. For
now, we recommend not using the test for the AMEF and instead testing
the flatness of the ADRF directly.

The AMEF gives the slope of the ADRF at each treatment value, with the
slope at each value averaged over all units. A related single-number
summary is the ADE, computed using
[`ade()`](https://ngreifer.github.io/adrftools/reference/ade.md), which
instead averages each unit’s slope at the treatment value it actually
received. When the treatment is related to the covariates, the ADE is
not simply an average of the AMEF across treatment values, because it
gives more weight to the slopes of the units most likely to receive each
treatment value. See
[`vignette("shift-effects")`](https://ngreifer.github.io/adrftools/articles/shift-effects.md)
for how to compute the ADE and how it relates to the AMEF and to the
slope of a linear projection of the ADRF.

#### Subgroup ADRFs

The ADRF can be computed within subgroups to further probe the effect of
treatment for different unit profiles. To compute the ADRF in a
subgroup, one can simply use the `subset` argument to
[`adrf()`](https://ngreifer.github.io/adrftools/reference/adrf.md) as
one would in a call to [`lm()`](https://rdrr.io/r/stats/lm.html). The
supplied argument to `subset` should evaluate to a logical vector using
the data fit to the original model.

Below, we compute the ADRF of `logBLL` for the group `Male == 0`.

``` r

adrf_bll_male_0 <- adrf(fit, treat = "logBLL",
                        subset = Male == 0)
```

All functionality for full-sample ADRFs can be used with a subgroup
ADRF.

``` r

plot(adrf_bll_male_0)
```

![](adrftools_files/figure-html/unnamed-chunk-27-1.png)

It’s also possible to compute the ADRF in multiple subgroups
simultaneously. To do so, one can use the `by` argument to
[`adrf()`](https://ngreifer.github.io/adrftools/reference/adrf.md),
which accepts a one-sided formula with the subgrouping variables on the
right side.

``` r

adrf_bll_by_male <- adrf(fit, treat = "logBLL",
                         by = ~Male)
```

Printing the stratified `<effect_curve>` object displays which variables
were supplied to `by`:

``` r

adrf_bll_by_male
## An <effect_curve> object
## 
##  - curve type: ADRF
##  - response: Math
##  - treatment: logBLL
##    + range: -0.3567 to 2.4248
##    + grid points: 51
##  - by: Male (2 subgroups)
##  - sample size: 2,521
##  - inference: unconditional (HC2)
```

When we plot the ADRF, we can see curves for both groups:

``` r

plot(adrf_bll_by_male)
```

![](adrftools_files/figure-html/unnamed-chunk-30-1.png)

Indeed, all functions that operate on the ADRF or its estimates produce
results for all subgroups. Below, we test the null hypotheses that the
ADRF for each subgroup is flat:

``` r

summary(adrf_bll_by_male)
##                   Omnibus Curve Test
## ───────────────────────────────────────────────────────
## H₀: ADRF is flat for values of logBLL between -0.3567
##     and 2.4248
## 
##  Male  P-value
##     0   0.1030
##     1 < 0.0001
## ───────────────────────────────────────────────────────
## Computed using the Imhof approximation
##   * Saddlepoint approximation used for p-values below .0001
```

We can reject the null hypothesis for the `Male = 1` group, but not for
the `Male = 0` group at the .05 level.

We can display ADRF estimates for each subgroup by supplying values of
the treatment to the `<effect_curve>` object and calling
[`summary()`](https://rdrr.io/r/base/summary.html) on its output:

``` r

adrf_bll_by_male(logBLL = c(0, 1, 2)) |>
  summary()
##                 ADRF Estimates
## ───────────────────────────────────────────────
##  Male logBLL Estimate Std. Error CI Low CI High
##     0      0    8.469     0.2449  7.825   9.113
##     0      1    8.460     0.1556  8.050   8.869
##     0      2    7.619     0.3473  6.705   8.532
##     1      0    8.375     0.2477  7.724   9.027
##     1      1    7.605     0.1670  7.165   8.044
##     1      2    6.689     0.2932  5.917   7.460
## ───────────────────────────────────────────────
## Inference: unconditional, simultaneous
## Confidence level: 95% (t* = 2.631, df = 2401)
```

Columns for the subgrouping variables are displayed on the left.

When we project the ADRFs onto a linear model, we also get separate
projection coefficients for each subgroup:

``` r

proj_by_male <- curve_projection(adrf_bll_by_male, "linear")

# Coefficient estimates
summary(proj_by_male)
##                    ADRF Projection Coefficients
## ───────────────────────────────────────────────────────────────────
##  Male        Term Estimate Std. Error     t  P-value CI Low CI High
##     0 (Intercept)    8.623     0.1962 43.94 < 0.0001  8.238   9.008
##     0      logBLL   -0.441     0.2003 -2.20   0.0277 -0.834  -0.048
##     1 (Intercept)    8.353     0.1942 43.02 < 0.0001  7.972   8.734
##     1      logBLL   -0.778     0.1796 -4.33 < 0.0001 -1.130  -0.426
## ───────────────────────────────────────────────────────────────────
## Inference: unconditional
## Confidence level: 95% (t* = 1.961, df = 2401)
## Null value: 0
```

``` r

# Projection plot
plot(proj_by_male)
```

![](adrftools_files/figure-html/unnamed-chunk-34-1.png)

``` r

# ADRF plot with projection
plot(adrf_bll_by_male, proj = proj_by_male)
```

![](adrftools_files/figure-html/unnamed-chunk-35-1.png)

Note that any corrections for multiple comparisons when
`simultaneous = TRUE` in
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) and
[`summary()`](https://rdrr.io/r/base/summary.html) will be made
accounting for all subgroups, which can quickly escalate with the
additional estimates within subgroups.

To display results for a subset of the subgroups,
[`plot()`](https://rdrr.io/r/graphics/plot.default.html), the
`<effect_curve>` object, and
[`summary()`](https://rdrr.io/r/base/summary.html) all accept a `subset`
argument that works like that supplied to
[`adrf()`](https://ngreifer.github.io/adrftools/reference/adrf.md), but
it operates only on the subgroup estimates included in the
`<effect_curve>` object by the `by` argument. For example, to plot each
of the subgroups separately, we can use the following:

#### 

- `Male = 0`
- `Male = 1`

``` r

plot(adrf_bll_by_male, subset = Male == 0)
```

![](adrftools_files/figure-html/unnamed-chunk-37-1.png)

``` r

plot(adrf_bll_by_male, subset = Male == 1)
```

![](adrftools_files/figure-html/unnamed-chunk-39-1.png)

#### 

This produces the same output as plotting the ADRF computed by supplying
`subset` to
[`adrf()`](https://ngreifer.github.io/adrftools/reference/adrf.md) with
the same arguments. We can do the same with other functions as well:

#### 

- `Male = 0`
- `Male = 1`

``` r

# Testing whether the ADRF is flat
summary(adrf_bll_by_male, subset = Male == 0)
##                   Omnibus Curve Test
## ───────────────────────────────────────────────────────
## H₀: ADRF is flat for values of logBLL between -0.3567
##     and 2.4248
## 
##  Male P-value
##     0   0.103
## ───────────────────────────────────────────────────────
## Computed using the Imhof approximation

# Estimates along the ADRF
adrf_bll_by_male(logBLL = c(0, 1, 2), subset = Male == 0) |>
  summary()
##                 ADRF Estimates
## ───────────────────────────────────────────────
##  Male logBLL Estimate Std. Error CI Low CI High
##     0      0    8.469     0.2449  7.885   9.053
##     0      1    8.460     0.1556  8.088   8.831
##     0      2    7.619     0.3473  6.790   8.447
## ───────────────────────────────────────────────
## Inference: unconditional, simultaneous
## Confidence level: 95% (t* = 2.386, df = 2401)
```

``` r

# Testing whether the ADRF is flat
summary(adrf_bll_by_male, subset = Male == 1)
##                   Omnibus Curve Test
## ───────────────────────────────────────────────────────
## H₀: ADRF is flat for values of logBLL between -0.3567
##     and 2.4248
## 
##  Male  P-value
##     1 < 0.0001
## ───────────────────────────────────────────────────────
## Computed using the Imhof approximation
##   * Saddlepoint approximation used for p-values below .0001

# Estimates along the ADRF
adrf_bll_by_male(logBLL = c(0, 1, 2), subset = Male == 1) |>
  summary()
##                 ADRF Estimates
## ───────────────────────────────────────────────
##  Male logBLL Estimate Std. Error CI Low CI High
##     1      0    8.375     0.2477  7.784   8.966
##     1      1    7.605     0.1670  7.206   8.003
##     1      2    6.689     0.2932  5.989   7.388
## ───────────────────────────────────────────────
## Inference: unconditional, simultaneous
## Confidence level: 95% (t* = 2.386, df = 2401)
```

#### 

Notice the critical \\t\\ value (displayed as `t*` in the output)
differs when examining estimates within a subgroup and including both
subgroups because the adjustment to the value for simultaneous inference
is smaller with fewer estimates.

#### Subgroup ADRF contrasts

When `by` is used to compute the ADRF within subgroups, we compute a new
effect curve corresponding to the contrast between subgroup ADRFs. Using
[`curve_contrast()`](https://ngreifer.github.io/adrftools/reference/curve_contrast.md)
produces a `<contrast_curve>` object, which is an `<effect_curve>`
object.

``` r

adrf_bll_male_contrast <- curve_contrast(adrf_bll_by_male)
```

Printing the object displays the contrast(s) computed. With more than
two subgroups, all pairs of subgroups are compared.

``` r

adrf_bll_male_contrast
## An <effect_curve> object
## 
##  - curve type: ADRF contrast
##  - response: Math
##  - treatment: logBLL
##    + range: -0.3567 to 2.4248
##    + grid points: 51
##  - contrast: [Male = 1] - [Male = 0]
##  - sample size: 2,521
##  - inference: unconditional (HC2)
```

We can plot the difference between the two ADRFs using
[`plot()`](https://rdrr.io/r/graphics/plot.default.html):

``` r

plot(adrf_bll_male_contrast)
```

![](adrftools_files/figure-html/unnamed-chunk-44-1.png)

Here, the y-axis corresponds to the difference between the subgroup ADRF
estimates, and a horizontal line at 0 is displayed. We can use
[`summary()`](https://rdrr.io/r/base/summary.html) to test whether the
ADRF contrast curve is equal to 0 everywhere, which would indicate that
the ADRF does not differ across subgroups:

``` r

summary(adrf_bll_male_contrast)
##                   Omnibus Curve Test
## ───────────────────────────────────────────────────────
## H₀: ADRF contrast is 0 for values of logBLL between
##     -0.3567 and 2.4248
## 
##                 Contrast P-value
##  [Male = 1] - [Male = 0]  0.0183
## ───────────────────────────────────────────────────────
## Computed using the Imhof approximation
```

Given the small p-value, we can reject the null hypothesis that the ADRF
contrast is 0, implying the subgroup ADRFs differ from each other.

We can use [`summary()`](https://rdrr.io/r/base/summary.html) on the
output of the `<contrast_curve>` object to test for differences between
the subgroup ADRFs at specific points:

``` r

adrf_bll_male_contrast(logBLL = c(0, 1, 2)) |>
  summary()
##                              ADRF Contrast Estimates
## ──────────────────────────────────────────────────────────────────────────────────
##                 Contrast logBLL Estimate Std. Error      t P-value  CI Low CI High
##  [Male = 1] - [Male = 0]      0  -0.0938     0.3483 -0.269  0.9901 -0.9250  0.7374
##  [Male = 1] - [Male = 0]      1  -0.8551     0.2283 -3.746  0.0006 -1.3998 -0.3103
##  [Male = 1] - [Male = 0]      2  -0.9300     0.4545 -2.046  0.1164 -2.0147  0.1547
## ──────────────────────────────────────────────────────────────────────────────────
## Inference: unconditional, simultaneous
## Confidence level: 95% (t* = 2.386, df = 2401)
## Null value: 0
```

Here we see evidence that the ADRF values at `logBLL = 1` differ between
the `Male = 1` and `Male = 0` subgroups.

## Additional Scenarios

Above, we demonstrated the basic use of *adrftools* with a linear
outcome model. Often, analyses are more complicated. For example, we
might be in a scenario with missing data, survey weights, inverse
probability weighting, nonlinear models, etc. Below, we briefly explain
how to modify the above procedures to deal with these issues.

### Nonlinear outcome models

If our outcome is binary, we may use a logistic regression to fit the
outcome model instead of a linear model. This adds an additional
complication because many of the procedures in *adrftools* assume
linearity of the quantities being analyzed. In general, though,
*adrftools* works smoothly with nonlinear models, such as generalized
linear models. Below, we demonstrate some of the differences when
dealing with such models.

For our outcome, we will use a binarized version of `Block`,
`Block_bin`, which is 1 if `Block` is 12 or greater and 0 otherwise.
We’ll create that variable below and use it as the outcome of our
outcome model:

``` r

nhanes3lead$Block_bin <- as.integer(nhanes3lead$Block >= 12)

table(nhanes3lead$Block_bin)
## 
##    0    1 
## 2049  472

fit_bin <- glm(Block_bin ~ splines::ns(logBLL, df = 5) *
                 (Age + Male + Race + PIR + Enough_Food +
                    Smoke_in_Home + Smoke_Pregnant + NICU),
               data = nhanes3lead,
               family = binomial)
```

To compute the ADRF, we simply call
[`adrf()`](https://ngreifer.github.io/adrftools/reference/adrf.md). We
can supply the `type` argument, which specifies the type of prediction
to use. The default, `type = "response"`, computes the ADRF on the
probability scale, which is the most natural for a binary outcome.

``` r

adrf_bll_bin <- adrf(fit_bin, treat = "logBLL")

adrf_bll_bin
## An <effect_curve> object
## 
##  - curve type: ADRF
##  - response: Block_bin
##  - treatment: logBLL
##    + range: -0.3567 to 2.4248
##    + grid points: 51
##  - sample size: 2,521
##  - inference: unconditional (HC2)
```

We can plot the ADRF with
[`plot()`](https://rdrr.io/r/graphics/plot.default.html):

``` r

plot(adrf_bll_bin)
```

![](adrftools_files/figure-html/unnamed-chunk-49-1.png)

An important thing to notice is that the confidence bands are
asymmetrical. This is because symmetrical Wald confidence bands are
first computed on transformed versions of the ADRF estimates before
being back-transformed to be on the original scale. This isn’t the same
as computing the ADRF on the linear predictor of the outcome model
(i.e., by specifying `type = "link"` in the call to
[`adrf()`](https://ngreifer.github.io/adrftools/reference/adrf.md));
this involves computing the ADRF as usual on the original (probability)
scale, transforming the ADRF estimates, using the delta method to
compute the variance of the transformed estimates, and then computing
Wald confidence bands using the variance of the transformed estimates
before back-transforming[^1]. This ensures the confidence bands respect
the bounds implied by the link function used in the outcome model.

To instead compute symmetric confidence bands around the original ADRF
estimates, one can specify `transform = FALSE` to
[`plot()`](https://rdrr.io/r/graphics/plot.default.html). This produces
the same ADRF line, but the confidence bands will be symmetrical around
it, which means it is possible for the confidence bands to fall outside
0 and 1, as they do below:

#### 

- Transformed
- Untransformed

``` r

plot(adrf_bll_bin)
```

![](adrftools_files/figure-html/unnamed-chunk-51-1.png)

``` r

plot(adrf_bll_bin, transform = FALSE)
```

![](adrftools_files/figure-html/unnamed-chunk-53-1.png)

#### 

Bootstrapping and using percentile confidence bands avoids this issue
because such bands are invariant to transformation and respect the
bounds of the outcome.

[`summary()`](https://rdrr.io/r/base/summary.html) applied to the ADRF
point estimates also has a `transform` argument for the same purpose; by
default, it computes transformed confidence intervals.

#### 

- Transformed
- Untransformed

``` r

adrf_bll_bin(logBLL = c(0, 1, 2)) |>
  summary()
##         ADRF Estimates
## ───────────────────────────────
##  logBLL Estimate CI Low CI High
##       0   0.2420 0.1921  0.2999
##       1   0.1926 0.1599  0.2301
##       2   0.0752 0.0387  0.1412
## ───────────────────────────────
## Inference: unconditional, simultaneous
## Confidence level: 95% (z* = 2.386)
```

``` r

adrf_bll_bin(logBLL = c(0, 1, 2)) |>
  summary(transform = FALSE)
##               ADRF Estimates
## ──────────────────────────────────────────
##  logBLL Estimate Std. Error CI Low CI High
##       0   0.2420     0.0226 0.1880  0.2959
##       1   0.1926     0.0147 0.1574  0.2276
##       2   0.0752     0.0205 0.0262  0.1241
## ──────────────────────────────────────────
## Inference: unconditional, simultaneous
## Confidence level: 95% (z* = 2.386)
```

#### 

When `transform = FALSE`, standard errors are displayed; otherwise, they
are omitted because the computed standard errors are on the transformed
estimates. Note that regardless of `transform`, all estimates and
confidence intervals are reported on the scale of the original
prediction type (in this case, probabilities). `transform` only changes
how the confidence intervals are computed.

`transform` can be `TRUE`, `FALSE`, a `<family>` object, a link object
(e.g., from [`make.link()`](https://rdrr.io/r/stats/make.link.html)), or
one of the functions [`log()`](https://rdrr.io/r/base/Log.html),
[`sqrt()`](https://rdrr.io/r/base/MathFun.html),
[`exp()`](https://rdrr.io/r/base/Log.html),
[`qlogis()`](https://rdrr.io/r/stats/Logistic.html), or
[`qnorm()`](https://rdrr.io/r/stats/Normal.html). When `TRUE` (the
default for all *adrftools* functions that use it), the link function of
the outcome model will be used. When a `<family>` or link object is
supplied, its link function will be used. A transformation takes in as
input the estimate on the outcome scale (e.g., probabilities for binary
outcomes) and returns a quantity on an unbounded scale; examples include
[`qlogis()`](https://rdrr.io/r/stats/Logistic.html) and
[`qnorm()`](https://rdrr.io/r/stats/Normal.html) for binary outcomes
(corresponding to logistic and probit links) and
[`log()`](https://rdrr.io/r/base/Log.html) for count outcomes.

When projecting the ADRF onto a simpler model, one has the option of
specifying the projection either as a transformation of the linear
predictor or as the linear predictor itself (i.e., untransformed). For
example, with a binary outcome and a logistic transformation, specifying
the projection as a transformation will yield a logistic (S-shaped)
curve, whereas specifying the projection as the linear predictor will
yield a straight line. For a transformation \\g(\mu)\\ with inverse
\\g^{-1}(\eta)\\ (e.g., \\g(\mu) = \log{\frac{\mu}{1-\mu}}\\ with
\\g^{-1}(\eta) = \frac{1}{1 + \exp(-\eta)}\\), the transformed
projection is estimated by minimizing

\\
\int\_{a\_\text{low}}^{a\_\text{high}}{\left(\hat{\theta}(a)-g^{-1}\left(P(a;
\mathbf{\hat{b}})\right)\right)^2 \\da} \\

where \\P(a; \mathbf{\hat{b}})\\ is the linear predictor of the
projection model evaluated at treatment value \\a\\ (e.g., \\P(a;
\mathbf{\hat{b}})=\hat{b}\_0 + \hat{b}\_1 a\\ for a simple linear
projection model). The projection is estimated using nonlinear
least-squares, with propagation of the uncertainty in the ADRF carried
through using the delta method.

The choice of whether to use a transformed projection or an
untransformed projection affects the output of
[`summary()`](https://rdrr.io/r/base/summary.html) and
[`curve_projection()`](https://ngreifer.github.io/adrftools/reference/curve_projection.md),
both of which involve a projection of the ADRF. When transformation is
requested with [`summary()`](https://rdrr.io/r/base/summary.html) (the
default), the null hypothesis tested is whether the ADRF is sufficiently
described by the transformed linear predictor. For example, consider a
scenario in which the true ADRF is S-shaped. Testing whether the ADRF is
linear **without** transformation corresponds to testing whether the
ADRF is more complicated than a straight line, and therefore will likely
yield rejection of the null hypothesis (i.e., because a straight line is
not sufficient to characterize the S-shaped ADRF). Testing whether the
ADRF is linear **with** transformation corresponds to testing whether
the ADRF is more complicated than an S-shaped curve, and therefore will
likely yield a failure to reject the null hypothesis (i.e., because the
S-shaped curve is sufficient to characterize the ADRF). The correct
choice depends on the specifics of the research question and context.

When testing whether the ADRF is flat, the test using the transformed
linear predictor is typically equivalent to that using the linear
predictor itself; ideally these tests should yield the same conclusion.
When testing whether the ADRF is equal to a given value, the test
transforms the ADRF estimate and the given value before computing the
test statistic.

In the tabbed output below, we run
[`summary()`](https://rdrr.io/r/base/summary.html) and
[`curve_projection()`](https://ngreifer.github.io/adrftools/reference/curve_projection.md)
with and without transformation:

#### 

- Transformed
- Untransformed

``` r

# Test for flatness
summary(adrf_bll_bin)
##                   Omnibus Curve Test
## ───────────────────────────────────────────────────────
## H₀: ADRF is flat (transformed) for values of logBLL
##     between -0.3567 and 2.4248
## 
##   P-value
##  < 0.0001
## ───────────────────────────────────────────────────────
## Computed using the Imhof approximation
##   * Saddlepoint approximation used for p-values below .0001

# Test for linearity
summary(adrf_bll_bin, "linear")
##                   Omnibus Curve Test
## ───────────────────────────────────────────────────────
## H₀: ADRF is linear (transformed) for values of logBLL
##     between -0.3567 and 2.4248
## 
##  P-value
##   0.1662
## ───────────────────────────────────────────────────────
## Computed using the Imhof approximation

# Estimate projection on transformed ADRF
proj_t <- curve_projection(adrf_bll_bin, "linear")

summary(proj_t)
##                   ADRF Projection Coefficients
## ─────────────────────────────────────────────────────────────────
##         Term Estimate Std. Error       z  P-value  CI Low CI High
##  (Intercept)  -1.0964     0.0935 -11.726 < 0.0001 -1.2797 -0.9132
##       logBLL  -0.5372     0.0941  -5.708 < 0.0001 -0.7216 -0.3527
## ─────────────────────────────────────────────────────────────────
## Inference: unconditional
## Confidence level: 95% (z* = 1.96)
## Null value: 0
```

``` r

# Test for flatness
summary(adrf_bll_bin, transform = FALSE)
##                   Omnibus Curve Test
## ───────────────────────────────────────────────────────
## H₀: ADRF is flat for values of logBLL between -0.3567
##     and 2.4248
## 
##   P-value
##  < 0.0001
## ───────────────────────────────────────────────────────
## Computed using the Imhof approximation
##   * Saddlepoint approximation used for p-values below .0001

# Test for linearity
summary(adrf_bll_bin, "linear", transform = FALSE)
##                   Omnibus Curve Test
## ───────────────────────────────────────────────────────
## H₀: ADRF is linear for values of logBLL between
##     -0.3567 and 2.4248
## 
##  P-value
##   0.5455
## ───────────────────────────────────────────────────────
## Computed using the Imhof approximation

# Estimate projection on untransformed ADRF
proj_u <- curve_projection(adrf_bll_bin, "linear", transform = FALSE)

summary(proj_u)
##                   ADRF Projection Coefficients
## ────────────────────────────────────────────────────────────────
##         Term Estimate Std. Error      z  P-value  CI Low CI High
##  (Intercept)   0.2497     0.0165 15.090 < 0.0001  0.2172  0.2821
##       logBLL  -0.0788     0.0137 -5.766 < 0.0001 -0.1056 -0.0520
## ────────────────────────────────────────────────────────────────
## Inference: unconditional
## Confidence level: 95% (z* = 1.96)
## Null value: 0
```

#### 

#### 

- Transformed
- Untransformed

``` r

# Plot transformed projection
plot(proj_t)

plot(adrf_bll_bin, proj = proj_t)
```

![](adrftools_files/figure-html/unnamed-chunk-59-1.png)![](adrftools_files/figure-html/unnamed-chunk-59-2.png)

``` r

# Plot untransformed projection
plot(proj_u)

plot(adrf_bll_bin, proj = proj_u)
```

![](adrftools_files/figure-html/unnamed-chunk-61-1.png)![](adrftools_files/figure-html/unnamed-chunk-61-2.png)

#### 

Notice that the projections appear somewhat different depending on
whether transformation is requested. If so (the default), the projection
coefficients are interpreted like those from a generalized linear model
of the outcome on the treatment with the transformation as the given
link function (in this case, on the log odds scale). The projection is
curved to reflect the nonlinear relationship implied by the
transformation. If not, the projection coefficients are interpreted
directly as though fitted with a linear model, and the projection is
linear. Transformed projections may be more realistic by respecting the
scale of the outcome, but their coefficients can be harder to interpret.

In the example above, the untransformed linear projection appears to fit
the ADRF slightly better; it would be reasonable to say that in the
observed treatment range, the ADRF can be sufficiently described as
linear. However, knowing that the outcome is bounded by 0 and 1, we know
the ADRF cannot be linear across the entirety of the real number line.

### Balancing weights

G-computation typically requires unlikely conditions to be met in order
to be effective at adjusting for confounding. Those conditions can be
weakened by first weighting the sample so that the treatment is
independent of the covariates. After weighting, one can either use
g-computation in the weighted sample or simply fit an unconditional
dose-response function without further adjusting for covariates, in
which case the estimated dose-response function corresponds to the ADRF.

*adrftools* can handle weighted samples in a straightforward way.
Nothing needs to change from the previous scenarios; the only issue to
be concerned about is the need to refit the weighting model when
bootstrapping for uncertainty estimation. Fortunately, functionality in
*WeightIt* makes this straightforward. If using *WeightIt* to estimate
weights, one can use one of *WeightIt*’s built-in outcome modeling
functions like
[`glm_weightit()`](https://ngreifer.github.io/WeightIt/reference/glm_weightit.html)
to fit the outcome model. See an example below, in which we first
estimate balancing weights using generalized propensity score weighting.

``` r

library(WeightIt)

w_fit <- weightit(logBLL ~ Male + Age + Race + PIR + Enough_Food +
                    Smoke_in_Home + Smoke_Pregnant + NICU,
                  data = nhanes3lead,
                  method = "glm")

w_fit
## A weightit object
##  - method: "glm" (propensity score weighting with GLM)
##  - number of obs.: 2521
##  - sampling weights: none
##  - treatment: continuous
##  - covariates: Male, Age, Race, PIR, Enough_Food, Smoke_in_Home, Smoke_Pregnant, NICU
```

Normally, we would assess balance on the weights, but we’ll skip that
here (see
[`vignette("cobalt", package = "cobalt")`](https://ngreifer.github.io/cobalt/articles/cobalt.html)
for details on how to do this). We’ll use
[`glm_weightit()`](https://ngreifer.github.io/WeightIt/reference/glm_weightit.html)
to fit a linear model for `Math`, incorporating the estimation of the
weights into the variance of the outcome model parameters.

``` r

fit <- glm_weightit(Math ~ splines::ns(logBLL, df = 5) *
                      (Age + Male + Race + PIR + Enough_Food +
                         Smoke_in_Home + Smoke_Pregnant + NICU),
                    data = nhanes3lead,
                    weightit = w_fit)
```

Finally, we can use
[`adrf()`](https://ngreifer.github.io/adrftools/reference/adrf.md) to
compute the ADRF, just as we did with the output of
[`lm()`](https://rdrr.io/r/stats/lm.html).

``` r

adrf_bll_w <- adrf(fit, treat = "logBLL")

plot(adrf_bll_w)
```

![](adrftools_files/figure-html/unnamed-chunk-64-1.png)

### Sampling weights

Sampling weights can be a bit more complicated than balancing weights;
in addition to using the weights to fit the outcome model, the sampling
weights need to be incorporated into the g-computation procedure to
estimate the ADRF. For outcome models fit with
[`survey::svyglm()`](https://rdrr.io/pkg/survey/man/svyglm.html), no
special operation is required—the sampling weights are automatically
incorporated into the estimation and variance estimates.

If sampling weights are used with another model or are not included in a
model, the `wts` argument to
[`adrf()`](https://ngreifer.github.io/adrftools/reference/adrf.md) needs
to be specified. `wts` can be `TRUE` to use the weights used to fit the
outcome model, a string containing the name of the variable in the
original dataset containing the sampling weights, or a vector of
sampling weights. In general, it’s best to use a model that
automatically incorporates the sampling weights; `wts` should typically
not be specified.

In the `nhanes3lead` dataset, the `MEC_wt` variable contains sampling
weights. Below, we’ll demonstrate three common approaches to
incorporating sampling weights:

1.  Using
    [`survey::svyglm()`](https://rdrr.io/pkg/survey/man/svyglm.html)
2.  Using the `s.weights` argument in
    [`WeightIt::weightit()`](https://ngreifer.github.io/WeightIt/reference/weightit.html)
3.  Using the `weights` argument in
    [`glm()`](https://rdrr.io/r/stats/glm.html)

Only the last of these three requires using the `wts` argument.

#### Using *survey*

First, we’ll use *survey* functionality to incorporate sampling weights.

``` r

library(survey)

# Incorporate weights into surveydesign object
des <- svydesign(~1, weights = ~MEC_wt,
                 data = nhanes3lead)

# Fit weighted outcome model
fit_sv <- svyglm(Math ~ splines::ns(logBLL, df = 5) *
                   (Age + Male + Race + PIR + Enough_Food +
                      Smoke_in_Home + Smoke_Pregnant + NICU),
                 design = des)
```

Simply calling
[`adrf()`](https://ngreifer.github.io/adrftools/reference/adrf.md)
automatically incorporates sampling weights. With
[`svyglm()`](https://rdrr.io/pkg/survey/man/svyglm.html) models, the
ADRF always generalizes to the population represented by the survey
design, so `wts` cannot be supplied.

``` r

adrf_sv <- adrf(fit_sv, treat = "logBLL")

plot(adrf_sv)
```

![](adrftools_files/figure-html/unnamed-chunk-66-1.png)

#### Using `glm()`

If the survey design is simple and can be captured using weights alone
(i.e., without stratification or clustering),
[`glm()`](https://rdrr.io/r/stats/glm.html) (or
[`lm()`](https://rdrr.io/r/stats/lm.html)) with the `weights` argument
can be used instead of
[`svyglm()`](https://rdrr.io/pkg/survey/man/svyglm.html). A special
standard error is required for the estimates to be valid, but
[`adrf()`](https://ngreifer.github.io/adrftools/reference/adrf.md)
calculates that standard error automatically when
`vcov = "unconditional"` (the default).

``` r

# Fit weighted outcome model
fit_gs <- glm(Math ~ splines::ns(logBLL, df = 5) *
                (Age + Male + Race + PIR + Enough_Food +
                   Smoke_in_Home + Smoke_Pregnant + NICU),
              data = nhanes3lead,
              weights = MEC_wt)
```

With [`glm()`](https://rdrr.io/r/stats/glm.html), we need to set
`wts = TRUE` in the call to
[`adrf()`](https://ngreifer.github.io/adrftools/reference/adrf.md) to
ensure the weights are properly included in the ADRF estimation. If not,
the weights will be used only in fitting the outcome model, but the ADRF
will generalize to the unweighted population. This is okay if the
weights are balancing weights, but if they are sampling weights, it is
critical for them to be incorporated into the ADRF as well.

``` r

adrf_gs <- adrf(fit_gs, treat = "logBLL",
                wts = TRUE)

plot(adrf_gs)
```

![](adrftools_files/figure-html/unnamed-chunk-68-1.png)

Using `wts = "MEC_wt"` would yield the same results and can be used if
the weights used to fit the outcome model are different from those used
to generalize the ADRF (as we will see below when combining sampling and
balancing weights).

#### Sampling weights and balancing weights together

If you want to use balancing weights in a sampling-weighted sample, some
additional considerations are required. Importantly, the product of the
sampling weights and balancing weights is used to fit the outcome model,
but the ADRF is computed incorporating the sampling weights alone. Doing
this with *WeightIt* is the most straightforward; simply supplying the
`s.weights` argument to
[`weightit()`](https://ngreifer.github.io/WeightIt/reference/weightit.html)
makes everything work as expected. They are automatically included in
the outcome model when fit with
[`glm_weightit()`](https://ngreifer.github.io/WeightIt/reference/glm_weightit.html)[^2].

``` r

library(WeightIt)

# Estimate balancing weights incorporating
# sampling weights
w_sw_fit <- weightit(logBLL ~ Male + Age + Race + PIR + Enough_Food +
                       Smoke_in_Home + Smoke_Pregnant + NICU,
                     data = nhanes3lead,
                     method = "glm",
                     s.weights = "MEC_wt")

# Fit weighted outcome model
fit_sw <- glm_weightit(Math ~ splines::ns(logBLL, df = 5) *
                         (Age + Male + Race + PIR + Enough_Food +
                            Smoke_in_Home + Smoke_Pregnant + NICU),
                       data = nhanes3lead,
                       weightit = w_sw_fit)
```

By default,
[`adrf()`](https://ngreifer.github.io/adrftools/reference/adrf.md) uses
the sampling weights, but not the balancing weights, in standardizing
the ADRF estimate. This ensures the estimates generalize to the
sampling-weighted sample[^3].

``` r

adrf_sw <- adrf(fit_sw, treat = "logBLL")

plot(adrf_sw)
```

![](adrftools_files/figure-html/unnamed-chunk-70-1.png)

#### Other scenarios

In general, `wts` can accept one of a few arguments. Leaving it `NULL`,
as we did in two of the cases above, automatically includes the weights
in the estimation of the ADRF if the outcome model is fit using
[`svyglm()`](https://rdrr.io/pkg/survey/man/svyglm.html) or using
[`glm_weightit()`](https://ngreifer.github.io/WeightIt/reference/glm_weightit.html)
with `s.weights` supplied in the original call to
[`weightit()`](https://ngreifer.github.io/WeightIt/reference/weightit.html).
Otherwise, weights are not included. To use the same weights in the ADRF
that were used to fit the outcome model, set `wts = TRUE`, as we did in
the [`glm()`](https://rdrr.io/r/stats/glm.html) example above. To use a
set of weights in the ADRF different from those used to fit the outcome
model, supply the names of the weights as a string or a numeric vector
containing the weights to `wts`. This should be done if, for example,
the product of sampling weights and balancing weights was used to fit
the outcome model but only the sampling weights are to be used in
computing the ADRF (and this was done without using
[`glm_weightit()`](https://ngreifer.github.io/WeightIt/reference/glm_weightit.html),
which automatically uses the correct calculation).

### Multiply imputed data

Multiple imputation is a popular strategy to deal with missing data, and
*adrftools* can accept models fit to multiply imputed data to compute
the ADRF.
[`adrf()`](https://ngreifer.github.io/adrftools/reference/adrf.md)
computes the ADRF in each imputed dataset and pools the results,
yielding a single object similar to one had
[`adrf()`](https://ngreifer.github.io/adrftools/reference/adrf.md) been
called on a single model. Rubin’s rules are used to pool the ADRF
estimates and covariance matrix.

*adrftools* requires `<mira>` objects from
[*mice*](https://cran.r-project.org/package=mice) (including `<mimira>`
objects from
[*MatchThem*](https://cran.r-project.org/package=MatchThem)); other
forms of model fit to imputed data need to be converted to this form,
e.g., using
[`mice::as.mira()`](https://amices.org/mice/reference/as.mira.html).
Below, we’ll demonstrate using multiply imputed data generated by *mice*
with *adrftools*. First, we’ll generate some missing data artificially
using [`mice::ampute()`](https://amices.org/mice/reference/ampute.html).

``` r

library(mice)
set.seed(1234)

# Create MCAR missing values
nhanes3lead_mis <- ampute(nhanes3lead, mech = "MCAR")$amp

summary(nhanes3lead_mis)
##       Age              Male              Race          PIR         Enough_Food     Smoke_in_Home    Smoke_Pregnant        NICU            logBLL             Math           Reading      
##  Min.   : 5.833   Min.   :0.0000   Black   :806   Min.   :0.000   Min.   :0.0000   Min.   :0.0000   Min.   :0.0000   Min.   :0.0000   Min.   :-0.3567   Min.   : 0.000   Min.   : 0.000  
##  1st Qu.: 7.500   1st Qu.:0.0000   Hispanic:843   1st Qu.:0.671   1st Qu.:1.0000   1st Qu.:0.0000   1st Qu.:0.0000   1st Qu.:0.0000   1st Qu.: 0.4700   1st Qu.: 6.000   1st Qu.: 4.000  
##  Median : 9.083   Median :1.0000   Other   :108   Median :1.287   Median :1.0000   Median :0.0000   Median :0.0000   Median :0.0000   Median : 0.9933   Median : 8.000   Median : 7.000  
##  Mean   : 9.017   Mean   :0.5078   White   :684   Mean   :1.627   Mean   :0.8887   Mean   :0.3899   Mean   :0.1995   Mean   :0.1121   Mean   : 0.9730   Mean   : 7.947   Mean   : 6.977  
##  3rd Qu.:10.500   3rd Qu.:1.0000   NAs     : 80   3rd Qu.:2.375   3rd Qu.:1.0000   3rd Qu.:1.0000   3rd Qu.:0.0000   3rd Qu.:0.0000   3rd Qu.: 1.4586   3rd Qu.:10.000   3rd Qu.:10.000  
##  Max.   :11.917   Max.   :1.0000                  Max.   :6.943   Max.   :1.0000   Max.   :1.0000   Max.   :1.0000   Max.   :1.0000   Max.   : 3.3810   Max.   :20.000   Max.   :18.000  
##  NAs    :88       NAs    :89                      NAs    :79      NAs    :86       NAs    :77       NAs    :80       NAs    :85       NAs    :86        NAs    :97       NAs    :90      
##      Block            Digit            MEC_wt          Block_bin     
##  Min.   : 1.000   Min.   : 1.000   Min.   :  213.4   Min.   :0.0000  
##  1st Qu.: 7.000   1st Qu.: 6.000   1st Qu.: 1660.2   1st Qu.:0.0000  
##  Median : 9.000   Median : 8.000   Median : 3117.1   Median :0.0000  
##  Mean   : 8.666   Mean   : 8.192   Mean   : 7190.2   Mean   :0.1861  
##  3rd Qu.:11.000   3rd Qu.:10.000   3rd Qu.: 9090.0   3rd Qu.:0.0000  
##  Max.   :19.000   Max.   :19.000   Max.   :70105.7   Max.   :1.0000  
##  NAs    :84       NAs    :78       NAs    :81        NAs    :76
```

Next, we’ll use
[`mice::mice()`](https://amices.org/mice/reference/mice.html) to impute
the missing data into 5 imputed datasets. Note that in practice, many
more imputations should be used and the usual methods for assessing
convergence and imputation quality should be implemented; we skip those
here.

``` r

# Multiple imputation
imp <- mice(nhanes3lead_mis, m = 5, print = FALSE)
```

Next, we can fit an outcome model using
[`with()`](https://rdrr.io/r/base/with.html) to create a `<mira>` object
containing a list of the model fits.

``` r

fit_mi <- with(
  imp,
  lm(Math ~ splines::ns(logBLL, df = 5) *
       (Age + Male + Race + PIR + Enough_Food +
          Smoke_in_Home + Smoke_Pregnant + NICU))
)
```

We can supply the `<mira>` object to
[`adrf()`](https://ngreifer.github.io/adrftools/reference/adrf.md),
which automatically estimates the ADRF in each imputed dataset and pools
the results.

``` r

adrf_mi <- adrf(fit_mi, treat = "logBLL")

plot(adrf_mi)
```

![](adrftools_files/figure-html/unnamed-chunk-74-1.png)

The only capability not supported with multiply imputed data is
bootstrapping. Setting `vcov = "boot"` or `vcov = "fwb"` in
[`adrf()`](https://ngreifer.github.io/adrftools/reference/adrf.md) will
yield an error.

#### Using *MatchThem*

To estimate balancing weights in multiply imputed data, we can use
[`MatchThem::weightthem()`](https://rdrr.io/pkg/MatchThem/man/weightthem.html).
All analyses work similarly to when using *mice* alone.

``` r

library(MatchThem)

# Estimate balancing weights
w_mi <- weightthem(logBLL ~ Male + Age + Race + PIR + Enough_Food +
                     Smoke_in_Home + Smoke_Pregnant + NICU,
                   datasets = imp,
                   method = "glm")

fit_w_mi <- with(
  w_mi,
  lm_weightit(Math ~ splines::ns(logBLL, df = 5) *
                (Age + Male + Race + PIR + Enough_Food +
                   Smoke_in_Home + Smoke_Pregnant + NICU))
)

adrf_w_mi <- adrf(fit_w_mi, treat = "logBLL")

plot(adrf_w_mi)
```

![](adrftools_files/figure-html/unnamed-chunk-75-1.png)

### Bayesian models

All of the described functionality works similarly for Bayesian models
(e.g., those fit with
[`brms::brm()`](https://paulbuerkner.com/brms/reference/brm.html),
[`bartisan::bartisan()`](https://ngreifer.github.io/bartisan/reference/bartisan.html),
or
[`rstanarm::stan_glm()`](https://mc-stan.org/rstanarm/reference/stan_glm.html))
as it does for frequentist models. *adrftools* is a primarily
frequentist ecosystem, but special procedures exist for Bayesian models
as well. After fitting a Bayesian outcome model, it can be supplied to
[`adrf()`](https://ngreifer.github.io/adrftools/reference/adrf.md) as
usual to compute the ADRF. Unlike with frequentist models, the ADRF
posterior is also computed and forms the basis for inference on the
ADRF. All reported estimates are expected *a posteriori* (EAP)
estimates.

When calling
[`adrf()`](https://ngreifer.github.io/adrftools/reference/adrf.md) on a
Bayesian model, `vcov` can be set either to `"none"` to omit the
posterior and just use the EAP estimates or to `"posterior"` to retain
the posterior for inference. Leaving `vcov` unspecified uses
`"posterior"`. Below, we fit a Bayesian additive regression trees (BART)
model using [*bartisan*](https://ngreifer.github.io/bartisan/), whose
interface follows that of [`glm()`](https://rdrr.io/r/stats/glm.html).
By default, *bartisan* uses the soft decision rules of Linero and Yang
([2018](#ref-linero2018)), so the fitted model, and therefore the ADRF,
is smooth in the treatment rather than a step function as it would be
with standard BART[^4].

``` r

library(bartisan)

bfit <- bartisan(Math ~ logBLL + Male + Age + Race +
                   PIR + Enough_Food + Smoke_in_Home +
                   Smoke_Pregnant + NICU,
                 data = nhanes3lead,
                 family = "dpm")

adrf_bll_bayes <- adrf(bfit, treat = "logBLL", n = 21)

adrf_bll_bayes
## An <effect_curve> object
## 
##  - curve type: ADRF
##  - response: Math
##  - treatment: logBLL
##    + range: -0.3567 to 2.4248
##    + grid points: 21
##  - sample size: 2,521
##  - inference: posterior (800 draws)
```

All credible intervals and bands use the confidence interval interface
(e.g., using `conf_level` in
[`summary()`](https://rdrr.io/r/base/summary.html) and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) to request the
credibility level). The posterior can be treated as a multivariate
normal distribution to compute Wald-based credible intervals by setting
`ci.type = "wald"`, though the default is to use equi-tailed percentile
intervals with `ci.type = "perc"`. Simultaneous inference for
equi-tailed percentile intervals, if requested, uses the Bayesian
algorithm described by Montiel Olea and Plagborg-Møller
([2019](#ref-montielolea2019)), which ensures the band has the requested
credibility simultaneously across the whole effect curve, up to Monte
Carlo error from the finite number of posterior draws.

``` r

plot(adrf_bll_bayes)
```

![](adrftools_files/figure-html/unnamed-chunk-77-1.png)

``` r


adrf_bll_bayes(logBLL = c(0, 1, 2)) |>
  summary()
##         ADRF Estimates
## ───────────────────────────────
##  logBLL Estimate CI Low CI High
##       0    8.379  8.092   8.717
##       1    8.000  7.708   8.281
##       2    7.167  6.734   7.533
## ───────────────────────────────
## Inference: posterior, simultaneous
## Confidence level: 95%
```

Omnibus tests for the shape of the line (i.e., by using
[`summary()`](https://rdrr.io/r/base/summary.html) on an
`<effect_curve>` object) are strictly frequentist and use a shifted
version of the posterior as if it were the sampling distribution of the
effect curve under the null hypothesis.

When Bayesian models are fit to multiply imputed data, the draws of the
ADRF estimates across imputed datasets are pooled to form a single
posterior as described by Zhou and Reiter
([2010](#ref-zhouNoteBayesianInference2010)).

## References

Hansen, Stefan Nygaard, and Morten Overgaard. 2024. “Variance Estimation
for Average Treatment Effects Estimated by g-Computation.” *Metrika*,
ahead of print, April 6. <https://doi.org/10.1007/s00184-024-00962-4>.

Linero, Antonio R., and Yun Yang. 2018. “Bayesian Regression Tree
Ensembles That Adapt to Smoothness and Sparsity.” *Journal of the Royal
Statistical Society Series B: Statistical Methodology* 80 (5): 1087–110.
<https://doi.org/10.1111/rssb.12293>.

Montiel Olea, José Luis, and Mikkel Plagborg-Møller. 2019. “Simultaneous
Confidence Bands: Theory, Implementation, and an Application to SVARs.”
*Journal of Applied Econometrics* 34 (1): 1–17.
<https://doi.org/10.1002/jae.2656>.

Neugebauer, Romain, and Mark van der Laan. 2007. “Nonparametric Causal
Effects Based on Marginal Structural Models.” *Journal of Statistical
Planning and Inference* 137 (2): 419–34.
<https://doi.org/10.1016/j.jspi.2005.12.008>.

Xu, Li, Chris Gotwalt, Yili Hong, Caleb B. King, and William Q. Meeker.
2020. “Applications of the Fractional-Random-Weight Bootstrap.” *The
American Statistician* 74 (4): 345–58.
<https://doi.org/10.1080/00031305.2020.1731599>.

Yitzhaki, Shlomo. 1996. “On Using Linear Regressions in Welfare
Economics.” *Journal of Business & Economic Statistics* 14 (4): 478–86.
<https://doi.org/10.1080/07350015.1996.10524677>.

Zhang, Zhiwei, Jie Zhou, Weihua Cao, and Jun Zhang. 2016. “Causal
Inference with a Quantitative Exposure.” *Statistical Methods in Medical
Research* 25 (1): 315–35. <https://doi.org/10.1177/0962280212452333>.

Zhou, Xiang, and Jerome P. Reiter. 2010. “A Note on Bayesian Inference
After Multiple Imputation.” *The American Statistician* 64 (2): 159–63.
<https://doi.org/10.1198/tast.2010.09109>.

[^1]: Note that the confidence bands are symmetrical when a scaling
    corresponding to the transformation is applied to the y-axis; to see
    this, run
    `plot(adrf_bll_bin) + ggplot2::scale_y_continuous(transform = "logit")`

[^2]: Note that this same procedure can be used without actually
    estimating balancing weights by setting `method = NULL` in the call
    to
    [`weightit()`](https://ngreifer.github.io/WeightIt/reference/weightit.html).
    This yields the same results as the previous two methods.

[^3]: If, for some reason, you want to include the product of the
    sampling weights and balancing weights in the estimation of the
    ADRF, set `wts = TRUE` instead of leaving it unspecified.

[^4]: Predictions from a model with soft rules take longer to compute,
    and
    [`adrf()`](https://ngreifer.github.io/adrftools/reference/adrf.md)
    computes a prediction for every unit and posterior draw at each
    point on the grid of treatment values, so we set `n = 21` to request
    a coarser grid than the default of 51 points.
