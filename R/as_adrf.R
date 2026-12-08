#' Create an ADRF from estimates on a grid
#'
#' @description
#' `as_adrf()` creates an `<effect_curve>` object from estimates of the average dose-response function (ADRF) computed elsewhere at a grid of treatment values, along with their covariance matrix. The result can be printed, plotted, and tested like the output of [adrf()]. A method converts the output of \pkgfun{clarify}{sim_adrf}, including its simulated draws.
#'
#' @param x for the default method, a numeric vector of estimates of the ADRF, one for each treatment value in `values` (and, when `by` is supplied, for each subgroup). For the `clarify_adrf` method, the output of \pkgfun{clarify}{sim_adrf}.
#' @param values a numeric vector of the treatment values at which the estimates in `x` were computed, with one value for each estimate. The treatment values need not be equally spaced, but when `by` is supplied, the same treatment values must appear in every subgroup. The estimates can be supplied in any order; they will be sorted by subgroup and treatment value.
#' @param vcov optional; the covariance matrix of the estimates in `x`, with one row and one column for each estimate, in the same order as `x`. It must be symmetric and positive semidefinite. If omitted, the effect curve has point estimates only, and no inference can be performed. Standard errors alone cannot be supplied; see Details.
#' @param treat a string containing the name of the treatment, which is used as the name of the argument to the effect curve and in printed and plotted output. Default is `"treat"`.
#' @param by optional; a data frame with one row for each estimate in `x` identifying the subgroup in which that estimate was computed, with one column for each variable defining the subgroups. Can also be a vector or a named list of vectors. Supplying `by` allows the effect curves to be compared across subgroups using [curve_contrast()].
#' @param family optional; a family object (e.g., `binomial()`), a family function, or the name of one (e.g., `"binomial"`), describing the scale of the estimates. When supplied, `transform = TRUE` in [summary.effect_curve()], [plot.effect_curve()], and [summary.curve_est()] computes intervals and performs tests on the scale of the family's link (e.g., the logit scale for probabilities with `binomial()`). Default is to use the identity link, except for the `clarify_adrf` method, for which the default is the family of the model when \pkgfun{clarify}{sim_adrf} stored it and the estimates are on the scale of the outcome. Only used when the result is an ADRF.
#' @param response optional; a string containing the name of the outcome, which is used in printed output and in the axis label of the plot. For the `clarify_adrf` method, the default is the name of the outcome when \pkgfun{clarify}{sim_adrf} stored it.
#' @param df the "denominator" degrees of freedom to use for tests and confidence intervals by default. Default is `Inf`, which uses the normal and \eqn{\chi^2} distributions; this can be overridden by the `df` argument of the functions that perform inference.
#' @param \dots further arguments passed to other methods; ignored by the default method.
#'
#' @returns
#' An object of class `<effect_curve>`, just like the output of [adrf()] or, for the output of `clarify::sim_adrf(contrast = "amef")`, of [amef()]. See [`effect_curve-class`] for details on this function and its outputs.
#'
#' @details
#' `as_adrf()` allows estimates of an ADRF from methods not supported by [adrf()] (e.g., a doubly robust estimator, or average adjusted predictions from [marginaleffects::avg_predictions()] for a model `adrf()` does not support) to be used with the tools *adrftools* provides for characterizing and testing effect curves. The supplied treatment values serve as the grid points of the effect curve, and estimates between them are interpolated as described at [`effect_curve-class`], so a fine grid (e.g., 51 points, the default in `adrf()`) is required for accurate estimates between grid points and for the omnibus tests in [summary.effect_curve()], which integrate over the grid. The grid does not have to be equally spaced (e.g., it can be the quantiles of the treatment), but where the gaps between grid points are wide, the interpolated estimates and the integrals are less accurate, so no region of the range should be covered only sparsely.
#'
#' The covariance matrix must contain the covariances between all the estimates, not only their variances. Simultaneous confidence bands, omnibus tests, projections, the AMEF, and contrasts all depend on how the estimates vary together, so standard errors alone (which some packages report) are not enough. A covariance matrix that is not exactly symmetric (e.g., because of rounding) is made symmetric. The inference uses Wald tests and intervals based on the supplied covariance matrix, which is labeled as "user-supplied" in printed output.
#'
#' The result can be supplied to [plot.effect_curve()], [summary.effect_curve()], [curve_projection()], [amef()], [reference_curve()], [point_contrast()], and, when `by` is supplied, [curve_contrast()], and can be called to compute estimates at new treatment values within the range of the grid. Because no model or data is supplied, nothing can be re-estimated: the range of the effect curve and the subgroups are those supplied, `integrate = "empirical"` cannot be used in [summary.effect_curve()] or [curve_projection()] because the distribution of the treatment is unknown, and the uncertainty cannot be estimated by a different method than the one used to compute `vcov`. To estimate a shift curve or the average derivative effect, use [shift_curve()] and [ade()] with the fitted model.
#'
#' ## Simulation-based inference with *clarify*
#'
#' The `clarify_adrf` method takes the treatment, the treatment values, the estimates, and the simulated draws from the output of \pkgfun{clarify}{sim_adrf}. The estimates are those computed from the original model coefficients, as in \pkgfun{clarify}{summary.clarify_est}, and the simulated draws are treated as draws from a (quasi-Bayesian) posterior, so intervals and p-values are computed from them as for Bayesian models in [adrf()] and are labeled "posterior" in printed output. When \pkgfun{clarify}{sim_adrf} was called with `contrast = "amef"`, the result is an AMEF rather than an ADRF; its estimates are the derivatives of the average predictions computed by *clarify*, which are more accurate than those [amef()] computes from an interpolated ADRF, especially on the coarse grid \pkgfun{clarify}{sim_adrf} uses by default (21 points). Calling [amef()] on it is not allowed, because it is already a derivative.
#'
#' Versions of *clarify* after 0.2.3 also store the subgroups defined by the `by` argument of \pkgfun{clarify}{sim_adrf}, the name of the outcome, and the family of the model. When `by` was supplied, the result has an effect curve for each subgroup, as with the `by` argument of [adrf()], so the curves can be compared using [curve_contrast()]. The family is used for `transform = TRUE` in [summary.effect_curve()], [plot.effect_curve()], and [summary.curve_est()] when the estimates are on the scale of the outcome (i.e., `type` was not supplied to \pkgfun{clarify}{sim_adrf} or was `"response"`), as it is for the output of [adrf()]. Output computed with `by` by earlier versions of *clarify* cannot be converted, because they store the subgroups only in the labels of the estimates, from which they cannot be recovered reliably; update *clarify*, or compute the ADRF in each subgroup separately using the `subset` argument of \pkgfun{clarify}{sim_adrf}. The outcome and family are not available from earlier versions, so they must be supplied to `response` and `family` if needed.
#'
#' @seealso
#' * [adrf()] for estimating the ADRF from a fitted model
#' * [`effect_curve-class`] for computing estimates along the ADRF
#' * [plot.effect_curve()] for plotting the ADRF
#' * [summary.effect_curve()] for testing hypotheses about the ADRF
#'
#' @examples
#' data("nhanes3lead")
#'
#' fit <- lm(Math ~ poly(logBLL, 5) *
#'             (Male + Age + Race + PIR +
#'                Enough_Food),
#'           data = nhanes3lead)
#'
#' # Average predictions on a grid of logBLL,
#' # computed with marginaleffects
#' p <- marginaleffects::avg_predictions(
#'   fit,
#'   variables = list(logBLL = seq(-.5, 2, length.out = 21)),
#'   vcov = "unconditional"
#' )
#'
#' adrf1 <- as_adrf(p$estimate, values = p$logBLL,
#'                  vcov = vcov(p), treat = "logBLL",
#'                  response = "Math")
#'
#' adrf1
#'
#' plot(adrf1)
#'
#' # Omnibus test of a flat ADRF
#' summary(adrf1)
#'
#' # AMEF of the converted ADRF
#' amef(adrf1)(logBLL = c(0, 1, 2)) |>
#'   summary()
#'
#' @export
as_adrf <- function(x, ...) {
  UseMethod("as_adrf")
}

#' @rdname as_adrf
#' @export
as_adrf.default <- function(x, values, vcov = NULL, treat = "treat", by = NULL,
                            family = NULL, response = NULL, df = Inf, ...) {
  arg::arg_numeric(x)
  arg::arg_numeric(values)
  arg::arg_string(treat)
  arg::when_not_null(response, arg::arg_string)
  arg::arg_number(df)
  arg::arg_gt(df, 0)

  x <- as.numeric(x)
  values <- as.numeric(values)
  k <- length(x)

  if (k < 2L) {
    arg::err("{.arg x} must contain at least 2 estimates")
  }

  if (!all(is.finite(x))) {
    arg::err("all estimates in {.arg x} must be finite")
  }

  if (length(values) != k) {
    arg::err("{.arg values} must contain one treatment value for each estimate in {.arg x}")
  }

  if (!all(is.finite(values))) {
    arg::err("all values in {.arg values} must be finite")
  }

  # The treatment names the first argument of the effect curve, whose other
  # arguments are `subset` and `outcome`
  if (anyv(c("subset", "outcome"), treat)) {
    arg::err("{.arg treat} cannot be {.val {treat}}")
  }

  vcov <- .process_as_adrf_vcov(vcov, k)

  if (!is_null(by)) {
    by <- .process_as_adrf_by(by, k, treat)
  }

  layout <- .as_adrf_layout(values, by)
  ord <- layout[["ord"]]

  x <- x[ord]

  if (!is_null(vcov)) {
    vcov <- vcov[ord, ord, drop = FALSE]
  }

  vcov_type <- if (is_null(vcov)) "none" else "user-supplied"

  .make_fun(.est = x,
            .vcov = vcov,
            .values = layout[["grid"]],
            .treat = treat,
            .vcov_type = vcov_type,
            .curve_type = "ADRF",
            .family = .process_as_adrf_family(family),
            .df = df,
            .response = response,
            .by_grid = layout[["by_grid"]])
}

#' @rdname as_adrf
#' @exportS3Method as_adrf clarify_adrf
as_adrf.clarify_adrf <- function(x, family = NULL, response = NULL, ...) {
  arg::when_not_null(response, arg::arg_string)

  contrast <- .attr(x, "contrast")

  if (!anyv(c("adrf", "amef"), contrast %or% "")) {
    arg::err("{.arg x} must be the output of {.fun clarify::sim_adrf} with {.code contrast = \"adrf\"} or {.code contrast = \"amef\"}")
  }

  treat <- .attr(x, "var")
  values <- .attr(x, "at")

  draws <- unclass(x) |>
    unname()

  attributes(draws) <- list(dim = dim(draws))

  k <- fncol(draws)

  .est <- unname(.attr(x, "original") %or% colMeans(draws))

  if (!is.character(treat) || length(treat) != 1L || !is.numeric(values) || length(values) != k ||
      length(.est) != k) {
    arg::err("{.arg x} is missing the treatment or treatment values {.fun clarify::sim_adrf} stores, or they do not match its estimates")
  }

  if (anyv(c("subset", "outcome"), treat)) {
    arg::err("the treatment in {.arg x} cannot be named {.val {treat}}")
  }

  if (fnrow(draws) < 2L) {
    arg::err("{.arg x} must contain at least 2 simulated draws")
  }

  if (!all(is.finite(.est)) || !all(is.finite(draws))) {
    arg::err("the estimates and simulated draws in {.arg x} must be finite")
  }

  by <- .clarify_by(x, k, treat)

  layout <- .as_adrf_layout(values, by, arg = "x")
  ord <- layout[["ord"]]

  draws <- draws[, ord, drop = FALSE]
  .est <- .est[ord]

  # The simulated draws are treated as posterior draws, which they are under
  # the quasi-Bayesian justification of simulation-based inference, so
  # percentile intervals and draw-based p-values are available
  .make_fun(.est = .est,
            .vcov = stats::cov(draws),
            .values = layout[["grid"]],
            .treat = treat,
            .vcov_type = "posterior",
            .draws = draws,
            .curve_type = toupper(contrast),
            .family = {
              if (!is_null(family)) .process_as_adrf_family(family)
              else if (contrast == "adrf") .clarify_family(x)
            },
            .df = Inf,
            .response = response %or% .clarify_response(x),
            .by_grid = layout[["by_grid"]])
}

# The subgroup of each estimate in the output of clarify::sim_adrf(), as a data
# frame with one row per estimate, or NULL without `by`. *clarify* stores them
# in the attributes "by_grid" (one row per subgroup) and "by_id" (the row of
# each estimate) since version 0.2.3.9000; output of earlier versions has only
# the names of the variables ("by") and the subgroups pasted into the labels of
# the estimates, which cannot be split back reliably.
.clarify_by <- function(x, k, treat) {
  if (is_null(.attr(x, "by"))) {
    return(NULL)
  }

  by_grid <- .attr(x, "by_grid")
  by_id <- .attr(x, "by_id")

  if (is_null(by_grid) || is_null(by_id)) {
    arg::err(c("{.arg x} was computed with {.arg by} by a version of {.pkg clarify} that does not store the subgroups.",
               i = "Update {.pkg clarify} and call {.fun clarify::sim_adrf} again, or call it with {.arg subset} for each subgroup and supply each result to {.fun as_adrf} separately."))
  }

  if (!is.data.frame(by_grid) || fncol(by_grid) == 0L || !is.numeric(by_id) ||
      length(by_id) != k || anyNA(by_id) || any(by_id < 1 | by_id > fnrow(by_grid))) {
    arg::err("the subgroups stored in {.arg x} do not match its estimates")
  }

  # Subgroups removed by subsetting the output with `[` are dropped
  by <- by_grid[by_id, , drop = FALSE]

  .process_as_adrf_by(by, k, treat)
}

# The family of the model stored by clarify::sim_adrf(), when the estimates are
# on the scale of its mean; NULL (the identity) otherwise, or when it cannot be
# used
.clarify_family <- function(x) {
  fam <- .attr(x, "family")
  type <- .attr(x, "type")

  if (!inherits(fam, "family") ||
      !(is_null(type) || anyv(c("response", "invlink(link)"), type))) {
    return(NULL)
  }

  fam <- rlang::try_fetch(.clean_family(fam), error = function(e) NULL)

  if (is_null(fam)) {
    return(NULL)
  }

  fam
}

# The name of the outcome stored by clarify::sim_adrf()
.clarify_response <- function(x) {
  response <- .attr(x, "response")

  if (!is.character(response) || length(response) != 1L || is.na(response)) {
    return(NULL)
  }

  response
}

# The order of the estimates (by subgroup, then treatment value), the grid of
# treatment values, and the subgroups, coded in the sorted order of their
# unique rows, as in adrf(). `by` is NULL or a data frame with one row per
# estimate. `arg` names the argument the estimates came from in messages.
.as_adrf_layout <- function(values, by = NULL, arg = "values") {
  k <- length(values)

  by_grid <- NULL
  by_id <- rep.int(1L, k)

  if (!is_null(by)) {
    by_grid <- funique(by) |>
      roworderv()

    rownames(by_grid) <- NULL

    by_id <- fmatch(by, by_grid)
  }

  n_by <- get_n_by(.by_grid = by_grid)

  # The estimates are stored by subgroup, then by treatment value
  ord <- radixorder(by_id, values)

  n_values <- tabulate(by_id, n_by)

  if (any(n_values != n_values[1L])) {
    arg::err("every subgroup defined by {.arg by} must have the same number of estimates in {.arg {arg}}")
  }

  grid <- .check_as_adrf_grid(matrix(values[ord], ncol = n_by),
                              by_supplied = n_by > 1L, arg = arg)

  list(ord = ord, grid = grid, by_grid = by_grid)
}

# Checks that the covariance matrix of `k` estimates is a symmetric, positive
# semidefinite matrix and returns it made exactly symmetric and unnamed
.process_as_adrf_vcov <- function(vcov, k) {
  if (is_null(vcov)) {
    return(NULL)
  }

  if (is.data.frame(vcov)) {
    vcov <- as.matrix(vcov)
  }

  if (!is.matrix(vcov) || !is.numeric(vcov)) {
    arg::err(c("{.arg vcov} must be a numeric covariance matrix.",
               i = "Standard errors alone cannot be used, because inference about the effect curve requires the covariances between the estimates."))
  }

  if (nrow(vcov) != k || ncol(vcov) != k) {
    arg::err("{.arg vcov} must have one row and one column for each estimate in {.arg x} ({k})")
  }

  if (!all(is.finite(vcov))) {
    arg::err("all values in {.arg vcov} must be finite")
  }

  vcov <- unname(vcov)

  if (!isSymmetric(vcov, tol = sqrt(.Machine$double.eps))) {
    arg::err("{.arg vcov} must be symmetric")
  }

  vcov <- (vcov + t(vcov)) / 2

  ev <- eigen(vcov, symmetric = TRUE, only.values = TRUE)$values

  if (min(ev) < -sqrt(.Machine$double.eps) * max(abs(ev))) {
    arg::err("{.arg vcov} must be positive semidefinite")
  }

  vcov
}

# Turns `by` into a data frame with one row per estimate
.process_as_adrf_by <- function(by, k, treat) {
  if (is.atomic(by) && is_null(dim(by))) {
    by <- data.frame(by = by)
  }
  else if (is.list(by) && !is.data.frame(by)) {
    if (is_null(names(by)) || !all(nzchar(names(by)))) {
      arg::err("when {.arg by} is a list, all its entries must be named")
    }

    by <- as.data.frame(by, optional = TRUE)
  }
  else if (!is.data.frame(by)) {
    arg::err("{.arg by} must be a data frame, a vector, or a named list of vectors")
  }

  if (fnrow(by) != k) {
    arg::err("{.arg by} must have one row for each estimate in {.arg x}")
  }

  if (anyNA(by)) {
    arg::err("{.arg by} cannot contain missing values")
  }

  clash <- intersect(names(by), c(treat, "estimate"))

  if (!is_null(clash)) {
    arg::err("the variables in {.arg by} cannot be named {.val {clash}}, which {?is a name/are names} used in the output of the effect curve")
  }

  rownames(by) <- NULL

  by
}

# `values` has one column per subgroup with the treatment values in increasing
# order; returns the grid after checking that the treatment values are the same
# in every subgroup and unique
.check_as_adrf_grid <- function(values, by_supplied = FALSE, arg = "values") {
  grid <- values[, 1L]
  tol <- .grid_tol(grid)

  if (any(abs(values - grid) > tol)) {
    arg::err("the same treatment values must appear in {.arg {arg}} for every subgroup defined by {.arg by}")
  }

  if (length(grid) < 2L) {
    arg::err("{.arg {arg}} must contain at least 2 unique treatment values{if (by_supplied) ' in each subgroup' else ''}")
  }

  if (any(diff1(grid) <= tol)) {
    arg::err("each treatment value can appear in {.arg {arg}} only once{if (by_supplied) ' in each subgroup' else ''}")
  }

  grid
}

# The family describing the scale of the estimates, supplied as a family
# object, a family function, or its name, as in glm()
.process_as_adrf_family <- function(family) {
  if (is_null(family)) {
    return(NULL)
  }

  if (is.character(family)) {
    arg::arg_string(family)

    family <- get(family, mode = "function", envir = parent.frame(2L))
  }

  if (is.function(family)) {
    family <- family()
  }

  if (!inherits(family, "family")) {
    arg::err("{.arg family} must be a family object (e.g., {.code binomial()}), a family function, or the name of one")
  }

  .clean_family(family)
}
