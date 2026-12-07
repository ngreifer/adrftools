**Zero weights.** I checked the case I suggested testing, and the SEs are off by that ratio. With 20% of the weights set to 0, the unconditional SEs are 0.80 times those from the same fit with the zero-weight rows dropped, and 0.80 is the fraction of rows with nonzero weight. The estimates are identical, so the two SEs should be too. This is on marginaleffects 1.0.0, but the code on this branch has the same structure: `sandwich::bread()` scaled by the rows with nonzero weight, multiplied with `estfun()` over every row, and averaged with `n = nrow(modeldata)`.

```r
library(marginaleffects)
data("nhanes3lead", package = "adrftools")

set.seed(2)
d <- transform(nhanes3lead, w = MEC_wt / mean(MEC_wt))
d$w[sample.int(nrow(d), 504)] <- 0   # 20% of the weights set to 0

f <- Math ~ splines::ns(logBLL, 3) + Male + Age + PIR
fit_all <- lm(f, data = d, weights = w)
fit_pos <- lm(f, data = subset(d, w > 0), weights = w)

se <- function(fit) {
  avg_predictions(fit, variables = list(logBLL = c(0, 1, 2)), wts = "w",
                  vcov = vcovUnconditional("HC0"))$std.error
}

se(fit_all) / se(fit_pos)
#> [1] 0.8014626 0.8046144 0.8020404
sum(d$w > 0) / nrow(d)
#> [1] 0.8000793
```

The same happens with `glm()`. The cause is in _sandwich_, whose `sandwich()` and `vcovHC()` have the same problem for `lm()` and `glm()` fits (https://codeberg.org/zeileis/sandwich/issues/7): `bread.lm()` and `bread.glm()` count only the rows with nonzero weight, while `meat()` divides by all the rows of `estfun()`. Until it's fixed there, multiplying the coefficient part of the influence function, `scores %*% bread`, by `nrow(modeldata) / sum(weights(model) > 0)` gives the dropped-rows answer. That's what _adrftools_ does, and its SEs are the same with and without the zero-weight rows. The `n` in the HC1 factor should probably count only those rows as well.

**Agreement with _adrftools_.** I compared `avg_predictions(vcov = vcovUnconditional())` on a 51-point grid with `adrftools::adrf()`, with _adrftools_ switched to HC0 (its default is HC2) and, with clusters, to the `G / (G - 1)` adjustment. I tried `lm()` and `glm()` fits, weighted fits with `wts` in both, and one-way clustering. The estimates are identical, and the SEs agree to within 1e-4 (0.99994 to 1.00009 times each other). With `numderiv = "richardson"`, the covariance matrices agree to 1.5e-8, so what's left is the forward-difference Jacobian. On this branch the unconditional path uses the analytic Jacobian, so that difference should be gone.

**Memory in 1.0.0.** In the CRAN release, `get_unconditional_aggregate_phi()` starts average predictions with a dense matrix of zeros with `n` rows and `n * k` columns, for `k` grid values. With `k = 51`, R uses 3.6 GB at `n = 2521` and 14 GB at `n = 5000`, and an `lm()` fit with `n = 10000` exceeds the 24 GB vector limit. Skipping the product when `base_phi` is `NULL` gives the same covariance matrix and runs about 9 times faster at `n = 5000`. I see 93b611d4 on this branch already removes it, so this is just to say it matters: anyone asking for an unconditional curve on a fine grid with more than a few thousand rows runs into it with 1.0.0. I haven't run this branch itself.
