# xtx in adrftools (2026-11-29)

Benchmarks of replacing the model-frame, model-matrix, and product code in `adrf()` with *xtx* 0.0.1 (Arel-Bundock; builds designs from factor codes and numeric variables and computes `X b`, `X'w`, grouped column sums, and `diag(X V X')` without the dense matrix). The fast path of `.adrf_fit_one()` (`lm` and `glm` model types) was rewritten several ways and timed end to end; the general path was timed as a what-if on a `betareg` fit. *xtx.fit* was not used.

The baseline is the code with the two base-R speedups this study first suggested: the grid model frame built with `na.action = na.pass` and an `anyNA()` check, and the HC2 leverages and CR2 blocks computed as $X R^{-1}$ by `.qr_q1()`. The first run, against the code before those changes, is in `results/before-base-r/` and summarized at the end.

All timings are single-threaded medians on an Apple M4 with R 4.6.2 and its reference BLAS. The installed *xtx* was built from source without OpenMP (`xtx:::xtx_max_threads()` is 1 even outside the sandbox, because CRAN's macOS R leaves `SHLIB_OPENMP_CFLAGS` empty), so its multi-threaded fill and kernels were not tested.

## Summary

One change helps: building a single *xtx* design for the whole grid (`design_matrix(tt, data = mf)`, which stores only the variables) and computing the predictions with `D %*% b` and the gradient with `colSums(w * D, group = )` on it, with no loop over treatment values. Against the current code it cut `adrf()` time by 23% to 36% and allocations by 31% to 49% on every unconditional, HC3, and CR2 call on 2,521 units (64 instead of 94 ms on the `?adrf` example), by 24% with 25,210 units (754 instead of 993 ms), and by 15% with 25,210 units and CR2. Estimates and covariances matched the current code to 1e-14 relative in 12 cases (`check.R`). The absolute savings are about 30 ms on the example and a quarter of a second at 10 times its size.

It does not lower peak memory, and with 25,210 units it raised it: 344 to 375 MB above the session's baseline in four runs, against 283 to 327 MB for the current code, because every per-row vector (linear predictor, weights, derivative of the inverse link) now spans the whole grid of 1.3 million rows. On 2,521 units the peaks were the same.

The rest of *xtx* adds little to the current code:

- `design_frame()` is now faster than `model.frame()` with `na.pass` (7.5 vs 11.1 ms; 112 vs 156 ms with 25,210 units), because it does not recode factors that already have the levels in `xlev`. Used alone, it saved 0% to 10% end to end (88 vs 94 ms; 909 vs 993 ms).
- `quadratic_diagonal()` for the HC2 leverages is no faster than `.qr_q1()` (5.5 vs 5.8 ms; 55 vs 57 ms), and replacing it added at most 11% on top of the whole-grid design, within the run-to-run noise of most calls.
- The dense fill (`as.matrix(design_matrix())`) took as long as `model.matrix()` on one thread, and a design per treatment value without the dense matrix was slower end to end than the current code at 2,521 units (per-call overhead).
- `D %*% b` was no faster than the dense product per value (5.5 vs 5.1 ms); the gain of the whole-grid design comes from not building 51 matrices (0.2 vs 18 ms, and 0.8 vs 212 ms with 25,210 units) and from the grouped column sums (11.5 vs 26.2 ms).
- The bootstrap did not change (3.2 s for R = 200): refitting the model dominates, and the stored fixed and treatment columns already make the per-replicate predictions as fast as `D %*% b`. *xtx* removes the 56 ms set-up once.

The large opportunity is still the general path, which *xtx* cannot enter without new code. For a `betareg` fit (2,521 units, 13 mean and 3 precision coefficients, 51 values), `adrf()` took 2.2 s, nearly all of it the central-difference gradient through `marginaleffects::get_predict()` (with `vcov = "none"`, 75 ms in the first run). The same gradient computed analytically from `design_matrix(fit, newdata = grid, component = "mean")` took 11 ms and agreed with the numerical one to 2.1e-7 (the finite-difference error). `design_parts()` has methods for `betareg`, `polr`, `multinom`, `clm`, `glmmTMB`, `lme4`, `nlme`, `zeroinfl`, `hurdle`, `survreg`, `ivreg`, `lm_robust`, and others, but each class would need its own link between the design and the predictions (thresholds, several components), checked as `.get_model_type()` checks the fast path now.

*xtx* is not on CRAN (its README installs it from GitHub), so *adrftools* could only suggest it and keep the current code as a fallback.

## Files

- `adrf_fit_one_xtx.R`: a copy of `.adrf_fit_one()` from `R/adrf.R` (with the base-R speedups) whose fast path switches on `options(bench.xtx = )`: `"base"` (current), `"frame"` (`design_frame()` for the grid model frame), `"dense"` (frame + `as.matrix(design_matrix())` per value), `"perk"` (frame + a design per value, no dense matrix), `"grid"` (frame + one design for the whole grid, used in the bootstrap too).
- `setup.R`: loads the package with `pkgload::load_all()`, puts the copy in the namespace, and adds an *xtx* `.hat_values()` for `lm` and `glm` fits, used by the `"grid+hat"` variant.
- `check.R`: compares every variant with the current code on 12 cases (unconditional, `by`, `subset`, an aliased coefficient, terms that depend on other rows, HC3, `cluster`, weights, logit, Poisson with an offset, `shift_curve()`, `fwb`).
- `bench.R`: the end-to-end and component benchmarks (`results/bench.rds`).
- `peak_memory.R`: peak memory of the current code and the `"grid+hat"` variant (`results/peak_memory.rds`).
- `results/before-base-r/`: results of the first run, the variant copy it used, and `alternatives.R`, which compared the base-R alternatives with *xtx*.

## Results

The `?adrf` example is `lm(Math ~ poly(logBLL, 5) * Male * (Age + Race + PIR + Enough_Food), data = nhanes3lead)`; the 25,210-unit data repeat `nhanes3lead` 10 times; `cl` has 100 clusters on 2,521 units and 250 on 25,210. "Change" compares the fastest *xtx* variant with the current code.

| Call | Current (ms) | `design_frame()` only | Dense xtx fill per value | xtx design per value | Whole-grid xtx design | + xtx hat values | Change | Allocated (MB), current to best |
|---|---|---|---|---|---|---|---|---|
| lm, 2,521 units, 84 coefs, 51 values, unconditional | 94 | 88 | 99 | 114 | 64 | 61 | -35% | 187 to 103 |
| lm, by = ~Male | 111 | 110 | 117 | 123 | 80 | 76 | -32% | 183 to 105 |
| lm, 201 values | 410 | 407 | 393 | 452 | 304 | 303 | -26% | 656 to 337 |
| lm, 25,210 units (data x10) | 993 | 909 | 970 | 732 | 754 | 673 | -32% | 1,783 to 989 |
| glm logit, 2,521 units, 32 coefs | 47 | 45 | 54 | 67 | 33 | 33 | -31% | 98 to 68 |
| lm, vcov = "HC3" | 106 | 104 | 113 | 129 | 78 | 79 | -27% | 184 to 104 |
| shift_curve(), lm | 99 | 89 | 96 | 112 | 63 | 63 | -36% | 183 to 103 |
| lm, cluster = ~cl (CR2) | 117 | 113 | 122 | 138 | 90 | 87 | -25% | 216 to 136 |
| lm, 25,210 units, cluster = ~cl (CR2) | 1,348 | 1,347 | 1,332 | 1,173 | 1,143 | 1,111 | -18% | 2,163 to 1,355 |
| lm, vcov = "fwb", R = 200 | 3,234 |  | 3,284 |  | 3,429 |  | +2% | 2,697 to 2,690 |

Components, on the grid of the `?adrf` example (2,521 units by 51 values) unless stated:

| Workload | Implementation | Median (ms) | Allocated (MB) |
|---|---|---|---|
| model frame of the grid (2,521 x 51 rows) | stats::model.frame(na.pass) + anyNA() (current) | 11.1 | 45.1 |
| model frame of the grid (2,521 x 51 rows) | xtx::design_frame(na.pass) + anyNA() | 7.5 | 39.4 |
| model frame of the grid (25,210 x 51 rows) | stats::model.frame(na.pass) + anyNA() (current) | 155.7 | 451.2 |
| model frame of the grid (25,210 x 51 rows) | xtx::design_frame(na.pass) + anyNA() | 112.1 | 392.4 |
| build the matrix, 51 values (2,521 units) | model.matrix() per value | 18.2 | 200.0 |
| build the matrix, 51 values (2,521 units) | as.matrix(design_matrix()) per value | 25.2 | 97.0 |
| build the matrix, 51 values (2,521 units) | design_matrix() per value, no dense | 9.7 | 12.0 |
| build the matrix, 51 values (2,521 units) | design_matrix() of whole grid | 0.2 | 1.0 |
| build the matrix, 51 values (25,210 units) | model.matrix() per value | 211.5 | 2,013.3 |
| build the matrix, 51 values (25,210 units) | as.matrix(design_matrix()) per value | 187.3 | 960.1 |
| build the matrix, 51 values (25,210 units) | design_matrix() per value, no dense | 40.3 | 115.9 |
| build the matrix, 51 values (25,210 units) | design_matrix() of whole grid | 0.8 | 9.8 |
| X b over the grid (51 x 2,521 rows, 84 cols) | dense mm %*% b, per value | 5.1 | 2.0 |
| X b over the grid (51 x 2,521 rows, 84 cols) | xtx D %*% b, whole grid | 5.5 | 8.1 |
| gradient: weighted column sums by value | collapse::fsum(mm, g, w), per value | 26.2 | 0.5 |
| gradient: weighted column sums by value | xtx colSums(w * D, group =), whole grid | 11.5 | 6.8 |
| HC2 hat values, lm (2,521 x 84) | X R^-1 from .qr_q1() (current) | 5.8 | 5.4 |
| HC2 hat values, lm (2,521 x 84) | xtx::quadratic_diagonal() | 5.5 | 7.1 |
| HC2 hat values, lm (25,210 x 84) | X R^-1 from .qr_q1() (current) | 57.4 | 50.7 |
| HC2 hat values, lm (25,210 x 84) | xtx::quadratic_diagonal() | 55.3 | 65.9 |
| HC2 hat values, glm logit (2,521 x 32) | X R^-1 from .qr_q1() (current) | 1.0 | 1.9 |
| HC2 hat values, glm logit (2,521 x 32) | xtx::quadratic_diagonal() | 1.0 | 2.4 |
| predictions in one bootstrap replicate | stored fixed/treatment columns (current) | 5.6 | 4.0 |
| predictions in one bootstrap replicate | xtx D %*% b, whole grid | 5.5 | 8.1 |
| bootstrap set-up (matrices stored once) | 51 model.matrix() + column comparison (current) | 55.9 | 136.3 |
| bootstrap set-up (matrices stored once) | xtx design_matrix() of whole grid | 0.2 | 1.0 |
| refit of the model in one replicate (for scale) | lm.wfit() on 2,521 x 84 | 9.3 | 5.2 |
| betareg, 2,521 units, 16 coefs (13 mean), 51 values | adrf() end to end (current, general path) | 2,158.3 | 2,408.2 |
| betareg, 2,521 units, 16 coefs (13 mean), 51 values | numerical gradient via get_predict() (current) | 847.4 | 2,435.2 |
| betareg, 2,521 units, 16 coefs (13 mean), 51 values | xtx design + analytic gradient (what-if) | 10.6 | 39.4 |

The numerical gradient called on its own (847 ms) is faster than inside `adrf()`, where it is nearly all of the 2.2 s; the difference was not tracked down.

Peak memory above the session's baseline (`gc()` max used, MB, four runs each, alternating):

| Call | Current | Whole-grid design + xtx hat values |
|---|---|---|
| adrf(), 2,521 units, 51 values | 73, 73, 90, 96 | 73, 73, 73, 176 |
| adrf(), 2,521 units, 201 values | 145, 145, 146, 191 | 141, 141, 154, 184 |
| adrf(), 25,210 units, 51 values | 283, 298, 298, 327 | 344, 375, 375, 375 |

## First run, before the base-R speedups

Against the earlier code (`na.omit()` for the grid model frame, `qr.qy()` on an $n \times r$ identity for the leverages), the whole-grid design with *xtx* hat values cut `adrf()` by 25% to 40% (128 to 77 ms on the `?adrf` example; 1,191 to 756 ms with 25,210 units). That run also found that `model.frame(na.action = na.pass)` with `anyNA()` was faster than `design_frame()` with `na.omit()` (12.8 vs 16.6 ms), and that a dense `rowSums((X[, piv] %*% R^-1)^2)` matched `quadratic_diagonal()` (5.3 vs 5.4 ms), both 2.6 times faster than `qr.qy()`; those two base-R changes were then made in the package. Against the previous commit they took `adrf()` on the example from 160 to 94 ms and on 25,210 units from 1,095 to 920 ms (`_dev/TASKS.md`, 2026-11-29).
