# Plan: multivariate treatments (2026-11-25)

> **Status (2026-12-02).** The first phase of this plan is implemented on the local branch `multivariate-treatments` (commits `5cd8ece` and `d6d4bbf`), which is set aside for a future release and not merged into `main`. Run `git checkout multivariate-treatments` to work on it; the decisions taken there and what remains are in that branch's `_dev/TASKS.md`. The rest of this plan describes the design as it stood before implementation.

Adds ADRFs for two (and possibly three) continuous treatments estimated jointly, $\psi(a_1, a_2) = E[\mu(a_1, a_2, X)]$, along with displays and tests for them. It replaces the draft in `_dev/adrf_mv.R`, which predates most of the current internals. Nothing has been implemented. The displays and tests were prototyped in `_dev/multivariate-viz/prototype.R` on `nhanes3lead` (the joint effect of `logBLL` and `PIR` on `Math`), and the figures referred to below are in that folder.

**Recommendation.** Implement it, but as a thin layer over the existing machinery rather than a parallel set of functions. Estimate the surface once on a tensor grid; every other quantity (slices at fixed values of one treatment, curves averaged over one treatment, differences from a reference point, partial derivatives, the interaction component, and every test below) is a linear map of the grid estimates, which is how `amef()`, `reference_curve()`, and `curve_contrast()` already work through `.make_fun(.contrast_mat = )`. The estimation itself needs few changes, because `.adrf_fit_one()` already indexes everything by grid point. The default display should be a heatmap masked outside the support of the joint treatment distribution, with uncertainty shown on slices (curves of one treatment at several values of the other, with simultaneous bands) and, optionally, on a map of where the surface is confidently above or below a level. 3D surfaces belong outside the package. The cheapest and most robust answer to "does A do what B does" is not on the surface at all: it is a comparison of the two treatments' average derivative effects, which needs only local positivity.

## Estimands

Write $A = (A_1, \dots, A_d)$ and $\mu(a, x) = E[Y \mid A = a, X = x]$. The ADRF surface is $\psi(a) = E[\mu(a, X)]$, averaged over the target population as now (`subset`, `wts`, `by`). It requires $f(a \mid X) > 0$ for every unit at every grid point, which is much stronger than positivity for each treatment separately: with correlated treatments, whole corners of the rectangle formed by the marginal ranges have almost no units. In `nhanes3lead` ($r = -0.37$), the corner with high `logBLL` and high `PIR` has a handful of units and dominates every display that does not account for it (figures 01, 02, 12).

The quantities derived from the surface, all linear in $\psi$ (shown for $d = 2$ with treatments $a$ and $b$):

- **Slice** (conditional ADRF): $\psi(a, b_0)$ as a function of $a$, the mean outcome if every unit received $B = b_0$ and $A = a$.
- **Averaged curve** (partial dependence): $\bar\psi_A(a) = \int \psi(a, b)\, dG(b)$, with $G$ uniform on the range of $B$ or the marginal distribution of $B$. With the marginal, it is $E[Y(a, B^*)]$ for $B^*$ drawn from the distribution of $B$ independently of $X$. This differs from the existing univariate ADRF of $A$ with $B$ in the model as a covariate, $E[\mu(a, B, X)]$, which keeps each unit's own $B$ (and is meaningful only if $A$ does not affect $B$). In the prototype the marginal average and the univariate ADRF nearly coincide and the uniform average does not (figure 09), because `PIR` is unrelated to the outcome model's other effect modifier (`Male`); they would separate if it were.
- **Partial derivative surfaces**: $\partial\psi/\partial a$ and $\partial\psi/\partial b$, the analog of the AMEF.
- **Difference from a reference point**: $\psi(a, b) - \psi(a_0, b_0)$.
- **Interaction component**: with product weights $w_A \otimes w_B$ (the trapezoidal weights of each grid), $\psi = \psi_0 + \psi_A(a) + \psi_B(b) + \psi_{AB}(a, b)$, the functional ANOVA decomposition. $\psi_{AB} = 0$ exactly when every interaction contrast $\psi(a, b) - \psi(a, b_0) - \psi(a_0, b) + \psi(a_0, b_0)$ is 0, i.e., when the surface is additive.
- **Paths**: $\psi(\gamma(t))$ along a curve through the plane, such as every treatment at its $t$-th quantile (the "overall mixture effect" of the exposure-mixtures literature; Gao et al. 2025, Fig. 8).
- **Average derivative effect of each treatment**: $E[\partial_{a_j}\mu(A, X)]$, each unit's slope in one treatment at its own treatment values (Liu and Gustafson's average predictive comparison). It is not a function of the surface and needs only local positivity.

## Prototype findings

`_dev/multivariate-viz/prototype.R` computes the surface by hand on a $25 \times 25$ grid (from the .025 to .975 quantiles of each treatment) with the estimator of `adrf()`: g-computation with the unconditional variance and the HC2 adjustment. The outcome model is `lm(Math ~ poly(logBLL, 3) * poly(PIR, 2) * Male + Age + Race + Enough_Food + Smoke_in_Home + NICU)`. The numbers are in `results.txt`.

**Computation is not an obstacle at these sizes.** Building all 625 model matrices took 0.6 s. As a proxy for the package's own cost, `adrf()` with one treatment and $n$ grid points does the same work per grid point as a surface with $n$ grid points:

| Grid points | `adrf()` | `summary()` | `plot()` | Object |
|---|---|---|---|---|
| 51 | 0.32 s | 0.01 s | 0.22 s | 0.1 MB |
| 441 ($21^2$) | 0.93 s | 0.23 s | 0.45 s | 1.6 MB |
| 961 ($31^2$) | 2.26 s | 1.76 s | 1.60 s | 7.2 MB |

`summary()` grows fastest because it takes `eigen()` of the $G \times G$ weighted covariance; a $51 \times 51$ grid (2,601 points) would take roughly 20 times as long and a 54 MB covariance matrix. Models whose predictions are slow scale linearly in $G$: the *bartisan* soft-rule fit in the vignette (1.7 s per grid point) would take about 18 minutes on a $25 \times 25$ grid.

**The surface's covariance has low rank.** The rank was 12, the number of treatment basis functions in the outcome model ($4 \times 3$ from `poly(logBLL, 3) * poly(PIR, 2)`), so the grid's resolution adds no degrees of freedom to the tests. The simultaneous critical value over the whole rectangle was 3.23 (1.96 pointwise), below the Scheffé bound for rank 12 (4.59).

**Every test proposed below ran as a linear constraint on the grid estimates**, all seven in 1.2 s, with the omnibus statistic and weighted chi-squared reference distribution of `summary.effect_curve()` (`.omnibus_p_value()`):

| Null hypothesis | p |
|---|---|
| Flat: no effect of either treatment | .006 |
| No effect of `logBLL` at any `PIR` | .084 |
| No effect of `PIR` at any `logBLL` | .002 |
| Additive (nonparametric), uniform weights | .067 |
| Additive (nonparametric), weighted by the joint density | .198 |
| Bilinear surface ($a + b + ab$) | .059 |
| Curve of `logBLL` averaged uniformly over `PIR` is flat | .129 |

The two additivity tests differ because uniform weights let the sparse corner, where the interaction is largest, count as much as the region where the units are.

**Displays**, judged on this example:

- *Heatmap with iso-response contours* (01). Readable, but the color scale is spent on the unsupported corner, so the supported region looks flat. Masking cells outside the region holding 95% of units and setting the color scale from the rest (01b) fixes it and is the best overall picture. Williams and Crespi's trimmed convex hull (red in 01b) excluded only that corner and kept regions with almost no units; a density level set is a better definition of the support.
- *Slices with a continuous color scale* (06) and *small multiples of the slices* (07). The clearest way to show uncertainty: each curve gets its band, and the bands are simultaneous over all of them. Taking the slices from the estimated surface means any values can be chosen after fitting, and the continuous color scale avoids presenting the fixed treatment as categorical. The 90th-percentile slice runs into the unsupported corner at high `logBLL`, so slices should be drawn differently (e.g., dashed) where they leave the support.
- *Level-set confidence regions* (11): where the surface is above or below a chosen level with simultaneous confidence (the CoPE sets of Sommerfeld, Sain, and Schwartzman). Readable and inferential; a good optional display.
- *Averaged curves* (09): ordinary 1D curves, so they are plotted and tested by existing code.
- *The band as three surfaces on one color scale* (02), *opacity by standard error* (04), and *washing out cells whose band includes 0* (05, 10): all dominated by the unsupported corner, whose extreme values set the color scale. They would need masking and a color scale set by the supported region, and even then add little to slices and level sets.
- *3D surfaces*: the static version (12) is dominated by the corner spike, the band's wireframes are invisible elsewhere, and no value can be read off it. The interactive *plotly* version (13, 3.9 MB HTML) is good for exploring the shape but cannot go in a paper, and it would add a heavy suggested dependency.

## Design

### Estimation

`.adrf_fit_one()` already builds the counterfactual data through `.cf_at(k)` (the treatment for every unit at the $k$-th grid point) and indexes the predictions, `cross_id`, the gradient, `S`, the covariate-sampling term, clusters, the bootstrap's cache of model-matrix columns, and the posterior draws by grid point. None of that depends on what a grid point is. The changes:

- `grid_values` becomes a data frame of grid points (one column per treatment, the first varying fastest), and `n` its number of rows.
- `.cf_at()`, `.data_grid()`, `data_check`, and `.posterior_means_at()` set every treatment column rather than one.
- The `.quick` shortcut checks that every model variable is a treatment.
- `shift_fun` stays single-treatment until multivariate shift curves are added (see below).

In `.effect_curve_internal()`, `process_treat()` is applied to each treatment, `process_range()` is generalized to `range` given as one value for all treatments or a named list (the logic of `process_range_mv()` in the draft can be reused), `n` can be one number or one per treatment, and `.get_treat_density()` gets a joint version (below). Multiple imputation, `by`, `subset`, `wts`, `cluster`, categorical outcomes, every `vcov` type, and the *future* parallelization need no changes.

### The effect surface object

The object stays an `<effect_curve>` (a function with attributes), with `.treat` a character vector of length $d$ and `.values` a named list of the marginal grids (left a numeric vector when $d = 1$, so the roughly 90 lines in 12 files that read it as a vector are untouched). A helper returns the full grid as a data frame. An extra class, e.g. `effect_surface`, in front of `effect_curve` routes `print()`, `plot()`, `summary()`, and `as.data.frame()` to methods for surfaces; the functions that modify curves (`reference_curve()`, `curve_contrast()`, `curve_projection()`, `amef()`) branch on `length(.treat)`, and `check_effect_curve()` refuses surfaces in functions that do not support them. `.treat_density` holds the joint density at each grid point in each subgroup and the density levels that define the support.

### Evaluating the surface

The function's formals are the treatment names, then `subset` and `outcome` as now: `s(logBLL = c(0, 1), PIR = 2)`. Supplied values are crossed, as in the draft and in `marginaleffects::datagrid()`, so the call above gives two points. The result is a `curve_est` with a column per treatment, and `summary.curve_est()` and `point_contrast()` work with labels such as `logBLL = 0, PIR = 2`.

Interpolation is a tensor product of the existing 1D interpolation: the weight of grid point $(i, j)$ for a value $(a, b)$ is $w_i(a)\, w_j(b)$, where $w(a)$ and $w(b)$ are rows of `get_locpoly_w()` for each margin (with exact matches getting weight 1, as now). The interpolation matrix is the row-wise Kronecker product of the 1D matrices, so it stays linear in the grid estimates, reproduces tensor-product polynomials of degree 3, and costs nothing extra. Derivatives use the derivative weights of `amef()` in one margin and the level weights in the other. `.snap_to_grid()` is applied to each margin.

### Support of the joint treatment distribution

Stored at estimation: a product Gaussian kernel density at each grid point (bandwidths as in `MASS::kde2d()`, computed directly, no new dependency) and the density levels enclosing given shares of the weighted sample. A grid point is supported if its density is at least the level enclosing 95% of units. The support is used to mask plots and set their color scales, to restrict simultaneous critical values to supported points (which can only make them smaller, if slightly when the covariance has low rank), to draw slices differently outside it, and possibly to restrict the integration region of tests (see the decisions below). Evaluating the surface at an unsupported point could give a message.

### Computation

Default to about 25 points per treatment for $d = 2$ (625) and 11 for $d = 3$ (1,331), and cap the total near 2,500 (the 1D cap is 1,000) with an informative error. Above that, `summary()` should compute eigenvalues from a low-rank factor of the covariance (rank 12 in the prototype) rather than the $G \times G$ matrix; that can wait until someone needs it. `adrf()` should mention the expected cost for Bayesian models with large grids (time is linear in $G$).

## Displays

For $d = 2$, `plot()` gives:

- **Default**: the masked heatmap of figure 01b, with iso-response contours, an outline of the support, and the color scale set by the supported region; faceted by subgroup or contrast as now. It shows the estimate only, and the subtitle says how to show uncertainty.
- **`type = "slices"`**: curves of one treatment at values of the other (default: the 10th, 25th, 50th, 75th, and 90th weighted percentiles), on a continuous color scale, with simultaneous bands over all of them, solid within the support and dashed outside; `facet = TRUE` gives small multiples (07). Internally this is the plot of a derived 1D curve (see `curve_slice()` below), so it reuses `plot.effect_curve()`, which needs a continuous color scale for numeric subgroup columns.
- **`type = "level"`** with `level = `: the level-set confidence regions of figure 11.

Bowman (2019) reaches the same conclusion about bands for surfaces: he rejects surfaces at $\pm 2$ SE and recommends contours marking where the estimate is far from 0, an interval shown at a clicked point, or animated draws from the estimates' distribution. Animation and interaction need *plotly* or *gganimate*, so they stay outside the package.

For $d = 3$, slices of surfaces: heatmaps or slice plots faceted over values of the third treatment. 3D surfaces stay outside the package: `as.data.frame()` returns the grid with the band and the support indicator, and a vignette example can show *plotly* code (evaluated only when it is installed, or not at all).

New functions that derive ordinary 1D curves from a surface, so everything in the package applies to them (names open):

- `curve_slice(x, PIR = c(1, 2, 3))`: the curves of the other treatment with `PIR` fixed at each value, stored with `PIR` as a numeric column of `.by_grid` (as outcome categories are), so `subset`, `curve_contrast()` (differences between slices, i.e., interaction contrasts), `summary()`, and `curve_projection()` work unchanged.
- `curve_average(x, over = "PIR", integrate = "uniform")`: the averaged curve, with `integrate = "empirical"` for the marginal density. With correlated treatments, both averages pass through unsupported regions. Accumulated local effects (Apley and Zhu 2020) avoid that by integrating the partial derivative of $A$ over the conditional distribution of $B$ given $A$; this needs the conditional density at each grid point, which the stored joint density gives, so it is a possible later option.
- Later, `curve_path()` for paths such as the joint-quantile curve.

## Tests

### Hypotheses on the surface

Each null is a projection of the surface onto a set of functions, tested with the existing omnibus statistic (the weighted sum of squared residuals from the projection) and its weighted chi-squared reference distribution, with the bootstrap and posterior variants as now. Integration weights are products of the trapezoidal weights ("uniform") or those times the joint density ("empirical"). The projection is fit through `.nls_fit()`, so `transform` works as it does for curves. In `summary.effect_surface()`:

| Null | Specification | Projection basis |
|---|---|---|
| No effect of either treatment | `hypothesis = "flat"` (default) | constant |
| No effect of $A$ at any value of $B$ | `"flat", wrt = "A"` | saturated in $B$: $I_B \otimes 1_A$ |
| $A$ linear at every value of $B$ (slopes may vary with $B$) | `"linear", wrt = "A"` | $I_B \otimes [1, a]$ |
| No interaction (nonparametric) | `"additive"` | saturated additive: indicators of each $a$ and each $b$ |
| A parametric surface (lack of fit) | formula, e.g. `~ logBLL * PIR` | its model matrix |
| Interchangeable treatments (below) | `"sum"`, `ratio = 1` | linear constraint on the partial derivatives |

The `wrt` argument (name open) makes any 1D hypothesis apply along chosen treatments, saturated in the others. The averaged curve's hypotheses ("main effects") are tested on the output of `curve_average()` with the 1D `summary()`.

The distinction between "no effect of $A$ at any $B$" and "the averaged curve of $A$ is flat" matters: with a crossover interaction, the averaged curve can be flat while $A$ has large effects at every value of $B$. The first is the test of whether $A$ matters at all (the analog of Maity and Lin's garrote test that a function does not depend on one input, as a main effect or in interactions); the second, of whether it matters on average over a chosen distribution of $B$.

### Interaction

The additivity test is the nonparametric test of interaction asked for, distinct from testing the product term of a projection. Its statistic is the weighted $L_2$ distance between the surface and its best additive approximation, the quantity Derbort, Dette, and Munk (2002) test in nonparametric regression; with the joint density as the weight, the decomposition is Hooker's (2007) generalized functional ANOVA for dependent inputs. They answer different questions, and the projection's product term is not a valid test of interaction in general: under product weights the additive and interaction components are orthogonal, so an additive surface projects to a zero product coefficient, but under non-product weights (e.g., `integrate = "empirical"` with correlated treatments) the nonlinear main effects leak into the product term. The scale matters too, and `transform` already handles it: with `transform = TRUE` the test is of additivity on the link scale (no interaction on the log-odds scale for a logistic model), and with `FALSE`, on the scale of the outcome (additive interaction in VanderWeele and Knol's sense). The interaction component (figure 10) and `curve_contrast()` of slices show where the interaction is.

### Interchangeable treatments and relative potency

"Increasing $A$ does what increasing $B$ does" has a precise version: $\psi(a, b) = h(a + \rho b)$ for some function $h$ and a relative potency $\rho$, under which the contours of the surface are parallel lines of slope $-1/\rho$. This is the linear isobole of constant relative potency in the drug-combination literature (Loewe additivity), and it means the two can be modeled as one treatment, $A + \rho B$. It holds exactly when $\rho\, \partial_a\psi - \partial_b\psi = 0$ everywhere, which for a given $\rho$ (1 when the treatments share units) is a linear constraint on the partial derivative surfaces, tested against 0 like an AMEF. With $\rho$ unknown, it can be estimated as the ratio of the two averaged partial derivatives, with a delta-method interval, before testing whether the ratio of partial derivatives is constant; that nonlinear test is a later addition. Under the single-index model the ratio of average derivatives recovers $\rho$ (Powell, Stock, and Stoker 1989), and the model says the causal central mean subspace of Hsiao, Chang, and Nabi (2026) is one-dimensional and spanned by $(1, \rho)$; Stute and Zhu (2005) test single-index models directly. The ratio itself, and the test of whether the two average derivative effects are equal, need no surface (next section) and are the robust version: they compare the treatments where the data are.

## Shift curves and the ADE for several treatments

`shift_curve(fit, treat = c("A", "B"))` would estimate one shift curve per treatment (shifting only that treatment, each unit's other treatments at their observed values) in one pass, stored with the treatment as a column of `.by_grid`, as outcome categories are. All the curves share one influence function, so `ade()` gives both ADEs with their joint covariance, and comparing them (in each treatment's units or in SD units) answers whether a small increase in $A$ does what one in $B$ does. A joint shift of every treatment by $\delta$ SDs gives the mixture effect of quantile g-computation. The shift curves need no grid in the joint space and only local positivity. This is a separate piece of work from the surface and could come first, since it is the smaller change (generalizing `shift_fun` to act on several treatment columns).

## Scope and Phasing

- **First**: `adrf()` with two or three treatments under every `vcov` type, `by`, `subset`, `wts`, `cluster`, categorical outcomes, and multiply imputed data; evaluating the surface; `print()`; `as.data.frame()`; `plot()` (masked heatmap and slices); `summary()` with `"flat"`, `wrt`, `"additive"`, and formulas; `curve_projection()` with formulas in several treatments (the draft's string shortcuts need definitions: "linear" as $a + b$, "quadratic" as the full quadratic with the product term); `reference_curve()` at a point; `curve_contrast()` across subgroups; `curve_slice()`; `curve_average()`.
- **Second**: `amef()` with respect to each treatment; the interchangeability test and the relative potency; the level-set plot; multivariate shift curves and ADEs (or first, as noted above); paths.
- **Later, if asked for**: a *plotly* helper; more than three treatments; eigenvalues from a low-rank factor; estimating $\rho$ inside the interchangeability test.
- **Left out**: static 3D plots, and grids shaped to the support (e.g., points on the convex hull, as Williams and Crespi evaluate). A non-rectangular grid would lose the tensor-product interpolation and integration weights for a gain that masking already provides.

## Decisions

1. **The class and the `.values` attribute**: an `effect_surface` class in front of `effect_curve` with `.values` a list of margins (recommended, since it leaves the 1D code alone), or one object whose `.values` is always a data frame of grid points (cleaner, but touches every file).
2. **Evaluation**: crossing the supplied values (recommended) or pairing them. Crossing cannot express a path; pairing makes `s(A = 1:3, B = 2)` recycle.
3. **Defaults for the grid**: the number of points per treatment by dimension, and the cap on the total.
4. **The support**: the share of units defining it (95%?), whether simultaneous bands and `summary()` should use only supported grid points by default, and whether the default `integrate` for surfaces should be `"empirical"` (the prototype's additivity p-value went from .067 to .198 between the two). This interacts with the open question about the 1D default in `_dev/TASKS.md`.
5. **Names**: `curve_slice()`, `curve_average()`, `wrt`, and `"sum"`/`ratio`.
6. **Dependencies**: whether *plotly* goes in Suggests for a vignette example or a helper.
7. **Dimension**: whether three treatments are supported in the first version (estimation and tests are the same code; plots are the extra work).
8. **Order**: the surface first, or multivariate shift curves and ADEs first.

## The draft in `_dev/adrf_mv.R`

`process_treat_mv()` and `process_range_mv()` can be reused with small changes (`arg` in place of `chk`). `.effect_curve_internal_mv()` predates multiple imputation, `type`, categorical outcomes, HC2 and CR2, `svyglm` variances, and *future*, and is superseded by generalizing `.adrf_fit_one()`. Its line 23, `n < nrow(values)`, compares instead of assigning, so `n` stays the per-treatment count; the interpolation in `.make_fun_mv()` applies `outer()` to data frames, which does not work; `curve_projection_mv()` calls the 1D `.make_fun()`; and `plot.effect_curve()` there is the 1D plot.

## Verification

- The unconditional variance on a 2D grid against the hand computation in `prototype.R`.
- A slice of the surface at a grid value $b_0$ must equal the univariate ADRF of $A$ computed with $B$ set to $b_0$ for every unit, in estimates and covariance, under every `vcov` type.
- With a linear model in which no term involves both treatments (treatment-by-covariate terms are allowed), the surface is additive, so the interaction component is 0 and the additivity test gives $p = 1$.
- Existing 1D tests unchanged.
- Size and power of the additivity, `wrt`, and interchangeability tests in a simulation like `_dev/omnibus-size-study/`, with correlated treatments, under both weightings.

## Literature

### In the Zotero library

Multivariate continuous treatments are covered mostly as propensity-score estimation:

- `williamsCausalInferenceMultiple2020` (Williams and Crespi, multivariate GPS). Calls the estimand a dose-response surface; evaluates it on the trimmed convex hull of the observed treatments rather than the rectangle of marginal ranges and shows a 3D surface with the hull and a scatter of the treatments. Interval surfaces only in an online interactive version. Recommends trimming at $q = .99$ and warns that correlated treatments give extreme weights.
- `gaoEstimatingCausalEffects2025` (npmvCBGPS, *mvCBGPS*). Spline curves of each exposure with the others at their medians, with bands (Fig. 7), and a joint-exposure curve with every exposure at the same percentile (Fig. 8).
- `liUseGeneralizedPropensity2023`. A 3D surface paired with a contour plot of the change relative to a reference point, without uncertainty; notes that confounders can change how the exposures are associated and that semicontinuous exposures give a non-rectangular support.
- `chenCausalEffectEstimation2023` (entropy balancing for multivariate continuous treatments). Pairs the estimated surface with a 2D histogram of the treatments to show where the data are.
- `eggerGeneralizedPropensityScores2013`, `imaiCausalInferenceGeneral2004` (Section 4: a bivariate treatment with an additive outcome model and a contour plot of effect heterogeneity over the two propensity functions), `zhaoPropensityScorebasedMethods2020`, `yiuCovariateAssociationEliminating2018`, `hulingIndependenceWeightsCausal2024` (scalar treatment, though distance covariance extends to vectors). No displays or tests beyond these.

On interaction and per-treatment summaries:

- `liuAveragePredictiveComparisons2008`. The average predictive comparison (the ADE of each treatment); an additive model fit to a surface with interactions still estimates it consistently when the inputs are independent or jointly normal, with bias growing when they are both skewed and correlated.
- `vansteelandtMultiplyRobustInference2008`. Tests of interaction conditional on $X$ on the additive and multiplicative scales; the multiplicative version is noncollapsible. The surface tests here are marginal.
- `vanderweeleTutorialInteraction2014`, `keeleCausalInteractionEffect2017`. Additive and multiplicative scales; causal interaction requires the confounders of both treatments.
- `hinesParameterizingEffectContinuous2026`. The ADE for a scalar treatment; the per-treatment ADEs above are its natural extension.

### Outside the library

None of these is in the library. Each was confirmed on 2026-11-25 by resolving its DOI to the publisher's page (or by its arXiv or PubMed record), not by matching titles; seven DOIs and both preprints were rechecked by hand. The descriptions come from the abstracts or the relevant sections, except where noted.

*Displays and uncertainty*

- Bowman, A. W. (2019). Graphics for uncertainty. *JRSS A*, 182(2), 403–418. doi:10.1111/rssa.12379. Rejects $\pm 2$ SE surfaces; recommends contours where the estimate is far from 0, intervals at a clicked point, and animated draws.
- Friedman, J. H. (2001). Greedy function approximation: A gradient boosting machine. *Annals of Statistics*, 29(5), 1189–1232. doi:10.1214/aos/1013203451. Partial dependence, including on pairs of inputs; the same averaging as g-computation.
- Zhao, Q., & Hastie, T. (2021). Causal interpretations of black-box models. *JBES*, 39(1), 272–281. doi:10.1080/07350015.2019.1624293. Partial dependence is the back-door adjustment formula.
- Apley, D. W., & Zhu, J. (2020). Visualizing the effects of predictor variables in black box supervised learning models. *JRSS B*, 82(4), 1059–1086. doi:10.1111/rssb.12377. Accumulated local effects avoid extrapolating outside the joint support; the second-order version is a pure interaction surface.
- Correll, M., Moritz, D., & Heer, J. (2018). Value-suppressing uncertainty palettes. *Proceedings of CHI 2018*. doi:10.1145/3173574.3174216. A bivariate color map in which uncertain cells collapse to fewer, washed-out colors (a refined version of figure 04).
- Hullman, J., Resnick, P., & Adar, E. (2015). Hypothetical outcome plots outperform error bars and violin plots for inferences about reliability of variable ordering. *PLOS ONE*, 10(11), e0142444. doi:10.1371/journal.pone.0142444. Animated draws in place of intervals.
- Lucchesi, L. R., & Wikle, C. K. (2017). Visualizing uncertainty in areal data with bivariate choropleth maps, map pixelation and glyph rotation. *Stat*, 6(1), 292–302. doi:10.1002/sta4.150. Pixelation (cells filled with values drawn within the margin of error) transfers to a gridded heatmap.

*Simultaneous inference on 2D domains*

- Sommerfeld, M., Sain, S. R., & Schwartzman, A. (2018). Confidence regions for spatial excursion sets from repeated random field observations, with an application to climate. *JASA*, 113(523), 1327–1340. doi:10.1080/01621459.2017.1341838. Nested inner and outer sets for where a function exceeds a level (figure 11).
- Bowring, A., Telschow, F., Schwartzman, A., & Nichols, T. E. (2019). Spatial confidence sets for raw effect size images. *NeuroImage*, 203, 116187. doi:10.1016/j.neuroimage.2019.116187. The same for effects estimated by a linear model.
- Sun, J., & Loader, C. R. (1994). Simultaneous confidence bands for linear regression and smoothing. *Annals of Statistics*, 22(3), 1328–1345. doi:10.1214/aos/1176325631. Tube-formula critical values for linear estimators with multidimensional inputs, an analytic alternative to simulating the critical value.
- Telschow, F. J. E., & Schwartzman, A. (2022). Simultaneous confidence bands for functional data using the Gaussian kinematic formula. *JSPI*, 216, 70–94. doi:10.1016/j.jspi.2021.05.008. Bands on compact domains in $\mathbb{R}^D$.
- Wang, Y., Wang, G., Wang, L., & Ogden, R. T. (2020). Simultaneous confidence corridors for mean functions in functional data analysis of imaging data. *Biometrics*, 76(2), 427–437. doi:10.1111/biom.13156. Corridors for 2D means on irregular domains (bivariate splines on triangulations).
- Myllymäki, M., Mrkvička, T., Grabarnik, P., Seijo, H., & Hahn, U. (2017). Global envelope tests for spatial processes. *JRSS B*, 79(2), 381–404. doi:10.1111/rssb.12172; Myllymäki, M., & Mrkvička, T. (2024). GET: Global envelopes in R. *JSS*, 111(3). doi:10.18637/jss.v111.i03. Global envelopes for 1D and 2D functions, with functional ANOVA; the plots mark where a function leaves the envelope.
- Zhang, J.-T. (2013). *Analysis of Variance for Functional Data*. Chapman & Hall/CRC. doi:10.1201/b15005. The $L_2$-norm test the omnibus test is built on (described from secondary sources).

*Tests of additivity, of dependence on one input, and of single-index structure*

- Derbort, S., Dette, H., & Munk, A. (2002). A test for additivity in nonparametric regression. *AISM*, 54(1), 60–82. doi:10.1023/A:1016113704805. The $L_2$ distance to the best additive approximation, asymptotically normal under the null.
- Barry, D. (1993). Testing for additivity of a regression function. *Annals of Statistics*, 21(1), 235–254. doi:10.1214/aos/1176349024; Eubank, R. L., Hart, J. D., Simpson, D. G., & Stefanski, L. A. (1995). Testing for additivity in nonparametric regression. *Annals of Statistics*, 23(6), 1896–1920. doi:10.1214/aos/1034713639. Earlier additivity tests on lattice designs; Eubank et al. show Tukey-type tests can be inconsistent.
- Sperlich, S., Tjøstheim, D., & Yang, L. (2002). Nonparametric estimation and testing of interaction in additive models. *Econometric Theory*, 18(2), 197–251. doi:10.1017/S0266466602182016. Interaction terms by marginal integration (the averaging of g-computation), with bootstrap tests.
- Friedman, J. H., & Popescu, B. E. (2008). Predictive learning via rule ensembles. *Annals of Applied Statistics*, 2(3), 916–954. doi:10.1214/07-AOAS148. The $H$-statistic, the share of the two-way partial dependence not explained by the one-way ones, with a parametric-bootstrap null.
- Hooker, G. (2007). Generalized functional ANOVA diagnostics for high-dimensional functions of dependent variables. *JCGS*, 16(3), 709–732. doi:10.1198/106186007X237892. The decomposition under dependent inputs, weighted by the joint density (described from secondary sources).
- Gu, C., & Wahba, G. (1993). Smoothing spline ANOVA with component-wise Bayesian "confidence intervals". *JCGS*, 2(1), 97–117. doi:10.1080/10618600.1993.10474601; Gu, C. (2013). *Smoothing Spline ANOVA Models* (2nd ed.). Springer. doi:10.1007/978-1-4614-5369-7. Intervals for each component of $c + f_1 + f_2 + f_{12}$.
- Wood, S. N. (2006). Low-rank scale-invariant tensor product smooths for generalized additive mixed models. *Biometrics*, 62(4), 1025–1036. doi:10.1111/j.1541-0420.2006.00574.x; Wood, S. N. (2013). On p-values for smooth components of an extended generalized additive model. *Biometrika*, 100(1), 221–228. doi:10.1093/biomet/ass048. `te()` smooths and the Wald-type test that, applied to an interaction-only `ti()` term (Wood, 2017, *Generalized Additive Models*, 2nd ed., §5.6.3), tests additivity of the outcome model rather than of the ADRF.
- Maity, A., & Lin, X. (2011). Powerful tests for detecting a gene effect in the presence of possible gene–gene interactions using garrote kernel machines. *Biometrics*, 67(4), 1271–1284. doi:10.1111/j.1541-0420.2011.01598.x. A test that a function does not depend on one input at all; a mixture of chi-squared reference distribution with a Satterthwaite approximation.
- Stute, W., & Zhu, L.-X. (2005). Nonparametric checks for single-index models. *Annals of Statistics*, 33(3), 1048–1083. doi:10.1214/009053605000000020.
- Powell, J. L., Stock, J. H., & Stoker, T. M. (1989). Semiparametric estimation of index coefficients. *Econometrica*, 57(6), 1403–1430. doi:10.2307/1913713. Average derivatives estimate the index direction, so their ratio estimates $\rho$.
- Dette, H., Möllenhoff, K., Volgushev, S., & Bretz, F. (2018). Equivalence of regression curves. *JASA*, 113(522), 711–729. doi:10.1080/01621459.2017.1281813. Equivalence tests of two curves, e.g., $\psi(t, 0)$ against $\psi(0, t)$, if "the same effect" should be shown rather than not rejected.

*Exposure mixtures and interaction*

- Bobb, J. F., Valeri, L., Claus Henn, B., Christiani, D. C., Wright, R. O., Mazumdar, M., Godleski, J. J., & Coull, B. A. (2015). Bayesian kernel machine regression for estimating the health effects of multi-pollutant mixtures. *Biostatistics*, 16(3), 493–508. doi:10.1093/biostatistics/kxu058; Bobb, J. F., Claus Henn, B., Valeri, L., & Coull, B. A. (2018). Statistical software for analyzing the health effects of multiple concurrent exposures via Bayesian kernel machine regression. *Environmental Health*, 17, 67. doi:10.1186/s12940-018-0413-y. The *bkmr* displays: curves of one exposure at quantiles of another, bivariate surfaces, the overall effect with every exposure at its $q$-th quantile, and single-exposure effects at levels of the others.
- Keil, A. P., Buckley, J. P., O'Brien, K. M., Ferguson, K. K., Zhao, S., & White, A. J. (2020). A quantile-based g-computation approach to addressing the effects of exposure mixtures. *EHP*, 128(4), 047004. doi:10.1289/EHP5838. The effect of raising every exposure by one quantile, by g-computation: the joint-quantile path and the joint shift.
- VanderWeele, T. J., & Knol, M. J. (2014). A tutorial on interaction. *Epidemiologic Methods*, 3(1), 33–72. doi:10.1515/em-2013-0005. Also in the library (`vanderweeleTutorialInteraction2014`).

*Drug combinations* (constant relative potency gives linear isoboles, the interchangeability hypothesis above)

- Tallarida, R. J. (2006). An overview of drug combination analysis with isobolograms. *JPET*, 319(1), 1–7. doi:10.1124/jpet.106.104117. Constant potency gives linear isoboles and varying potency curved ones.
- Tallarida, R. J., & Raffa, R. B. (2010). The application of drug dose equivalence in the quantitative analysis of receptor occupation and drug combinations. *Pharmacology & Therapeutics*, 127(2), 165–174. doi:10.1016/j.pharmthera.2010.04.011.
- Kong, M., & Lee, J. J. (2006). A generalized response surface model with varying relative potency for assessing drug interaction. *Biometrics*, 62(4), 986–995. doi:10.1111/j.1541-0420.2006.00579.x; Kong, M., & Lee, J. J. (2008). A semiparametric response surface model for assessing drug interaction. *Biometrics*, 64(2), 396–405. doi:10.1111/j.1541-0420.2007.00882.x. Relative potency varying with dose; an additive part plus a spline departure surface.
- Lee, J. J., Kong, M., Ayers, G. D., & Lotan, R. (2007). Interaction index and different methods for determining drug interaction in combination therapy. *J Biopharm Stat*, 17(3), 461–480. doi:10.1080/10543400701199593; Lee, J. J., & Kong, M. (2009). Confidence intervals of interaction index for assessing multiple drug interaction. *Stat Biopharm Res*, 1(1), 4–17. doi:10.1198/sbr.2009.0001.
- Lee, S. I. (2010). Drug interaction: Focusing on response surface models. *Korean J Anesthesiol*, 58(5), 421–434. doi:10.4097/kjae.2010.58.5.421. A review of response surface models.
- Yadav, B., Wennerberg, K., Aittokallio, T., & Tang, J. (2015). Searching for drug synergy in complex dose–response landscapes using an interaction potency model. *Comput Struct Biotechnol J*, 13, 504–513. doi:10.1016/j.csbj.2015.09.001. An interaction map over the whole dose grid.
- Greco, W. R., Bravo, G., & Parsons, J. C. (1995). The search for synergy: A critical review from a response surface perspective. *Pharmacological Reviews*, 47(2), 331–385. PMID 7568331. Loewe and Bliss reference models (no abstract online; not read).

*Causal inference with several continuous treatments*

- Singh, R., Xu, L., & Gretton, A. (2024). Kernel methods for causal functions: Dose, heterogeneous and incremental response curves. *Biometrika*, 111(2), 497–516. doi:10.1093/biomet/asad042. Allows treatments in general spaces, including vectors, and incremental (derivative) curves.
- Huang, Z., Dong, K., Lin, T., & Antonelli, J. (2026). Multivariate incremental effects for continuous treatments. arXiv:2604.23534. Exponential tilting for several exposures, motivated by positivity violations, and how to compare intervention directions fairly; relevant to multivariate shift curves.
- Hsiao, T. W., Chang, H. H., & Nabi, R. (2026). Causal sufficient dimension reduction for multiple continuous exposures. arXiv:2606.14840. Low-dimensional summaries of an exposure-response surface, with an importance score per exposure.
- Hines, O. J., Diaz-Ordaz, K., & Vansteelandt, S. (2026). Parameterizing the effect of a continuous treatment using average derivative effects. *Biometrika*, 113(2). doi:10.1093/biomet/asag012. Also in the library.
