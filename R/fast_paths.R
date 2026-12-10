# Faster computations for models whose predictions .adrf_fit_one() does not
# compute from the model matrix: analytic gradients of the mean predictions for
# models on the general path, and posterior draws of the mean predictions of
# Bayesian GLMs from their coefficient draws. Each is built from what a method
# below reads from the model, which can be wrong for a model the method did not
# anticipate, so each is used only after it reproduces the model's own
# predictions (marginaleffects::get_predict(), which the original computations
# use). A model whose structure is misread takes the original path, which costs
# time but not correctness.

# Analytic gradients ------------------------------------------------------------

# The gradient of the weighted mean predictions in each group of `g` with
# respect to the coefficients `b`, in the order of the estimates (category,
# then subgroup, then treatment value): analytic when a method of
# .jacobian_proposal() proposes one that passes .jacobian_matches(), and
# numerical otherwise. `phat` are the predictions on the grid at `b`, `se_b`
# the standard errors of the coefficients (which scale the check), and `g_one`
# and `w_one` the groups (subgroup, then treatment value) and weights of the
# rows of the grid for one category of the outcome.
.mean_prediction_gradient <- function(x, b, phat, se_b, data_grid, type,
                                      outcome, g, w, g_one, w_one, mean_fun,
                                      ...) {
  gr <- .analytic_gradient(x, b = b, phat = phat, se_b = se_b,
                           data_grid = data_grid, type = type,
                           outcome = outcome, g = g, w = w, g_one = g_one,
                           w_one = w_one, mean_fun = mean_fun, ...)

  if (!is_null(gr)) {
    return(gr)
  }

  gr <- .gradient(.mean_prediction, .x = b, model = x, data_grid = data_grid,
                  type = type, outcome = outcome, g = g, w = w,
                  mean_fun = mean_fun, ..., .packages = .worker_packages(x))

  # The predictions of a regression model depend on at least one coefficient,
  # so a gradient of 0 means that setting the coefficients with
  # marginaleffects::set_coef() did not change the model's predictions (e.g.,
  # because predict() reads the coefficients from elsewhere in the model, as
  # for fastglm_ordinal() fits), and every standard error would be 0
  if (length(b) > 0L && !anyNA(gr) && all(gr == 0)) {
    arg::err("the predictions of the model do not change with its coefficients as set by {.fn marginaleffects::set_coef}, so the standard errors cannot be computed with the delta method; use {.code vcov = \"boot\"} or {.code vcov = \"fwb\"} to bootstrap them instead")
  }

  gr
}

# The checked analytic gradient, or NULL when there is none
.analytic_gradient <- function(x, b, phat, se_b, data_grid, type, outcome, g,
                               w, g_one, w_one, mean_fun, ...) {
  # The check costs four predictions on the grid, as many as the numerical
  # gradient for two coefficients
  if (length(b) <= 2L || length(se_b) != length(b) ||
      !all(is.finite(se_b) & se_b > 0)) {
    return(NULL)
  }

  prop <- rlang::try_fetch(suppressWarnings({
    .jacobian_proposal(x, data_grid = data_grid, b = b, type = type,
                       outcome = outcome, pred = phat, g = g_one, w = w_one)
  }), error = function(e) NULL)

  if (is_null(prop)) {
    return(NULL)
  }

  ok <- rlang::try_fetch(suppressWarnings({
    .jacobian_matches(prop, x = x, b = b, phat = phat, se_b = se_b,
                      data_grid = data_grid, type = type, outcome = outcome,
                      g = g, w = w, mean_fun = mean_fun, ...)
  }), error = function(e) NULL)

  if (!isTRUE(ok)) {
    return(NULL)
  }

  gr <- prop[["grad"]]
  dimnames(gr) <- list(names(mean_fun(phat, g = g, w = w)), names(b))

  gr
}

# Whether a proposed gradient is that of the model's own mean predictions.
# First, the predictions implied by the proposal must equal `phat` on every
# row of the grid. Second, along each of two directions `d` in the space of
# the coefficients, the directional derivative of the mean predictions,
# computed by central differences from the model's predictions at
# `b + step * d` and `b - step * d`, must equal `grad %*% d` to within `tol`
# of the largest entry of `grad %*% d`.
#
# The directions are in units of the standard errors of the coefficients, so
# the discrepancy of a wrong gradient is measured on the scale of the error it
# would cause in the standard errors of the estimates. A wrong gradient passes
# only if its error is orthogonal to both directions; see
# .check_directions(). At `step = 1e-4` standard errors, the numerical error
# of the directional derivative is near 1e-10 of its size, well below `tol`,
# and a column of the gradient 1% off for a coefficient with 3% of the
# largest influence on the estimates gives a discrepancy near 1e-4.
.jacobian_matches <- function(prop, x, b, phat, se_b, data_grid, type, outcome,
                              g, w, mean_fun, ..., tol = 1e-6, step = 1e-4) {
  pred <- prop[["pred"]]
  grad <- prop[["grad"]]

  if (!is.numeric(pred) || length(pred) != length(phat) || anyNA(pred) ||
      !is.matrix(grad) || fncol(grad) != length(b) || anyNA(grad) ||
      fnrow(grad) != length(mean_fun(phat, g = g, w = w))) {
    return(FALSE)
  }

  scale <- max(abs(phat), .Machine$double.eps)

  if (!is.finite(scale) || max(abs(pred - phat)) > 1e-8 * scale) {
    return(FALSE)
  }

  d <- .check_directions(length(b)) * se_b

  b_steps <- list(b + step * d[, 1L], b - step * d[, 1L],
                  b + step * d[, 2L], b - step * d[, 2L])

  # The check draws no random numbers, so it leaves the session's stream as it
  # found it; see parallel_streams()
  restore <- restore_stream()
  on.exit(restore(), add = TRUE)

  f <- par_lapply(b_steps, .mean_prediction, model = x,
                  data_grid = data_grid, type = type, outcome = outcome,
                  g = g, w = w, mean_fun = mean_fun, ...,
                  seeds = parallel_streams(length(b_steps)),
                  packages = .worker_packages(x))

  for (k in 1:2) {
    num <- (f[[2L * k - 1L]] - f[[2L * k]]) / (2 * step)
    jd <- drop(grad %*% d[, k])
    s <- max(abs(jd))

    if (!is.finite(s) || s == 0 || length(num) != length(jd) ||
        max(abs(num - jd)) > tol * s) {
      return(FALSE)
    }
  }

  TRUE
}

# Two directions in the space of `p` coefficients, in units of their standard
# errors. They are fixed rather than random so the check draws no random
# numbers. Every coefficient moves by between 1 and 2 standard errors in each
# direction, so a column of the gradient for any one coefficient that is wrong
# shows in both; the signs and sizes follow irrational sequences, so errors in
# several columns cancel only if they are arranged to match those sequences in
# both directions at once.
.check_directions <- function(p) {
  j <- seq_len(p)

  frac <- function(z) {
    z - floor(z)
  }

  cbind((-1)^j * (1 + frac(j * (1 + sqrt(5)) / 2)),
        ifelse(frac(j * sqrt(3)) < .5, -1, 1) * (1 + frac(j * sqrt(2))))
}

# The weighted mean of the rows of `X`, each multiplied by `m`, in each group of
# `g`; this is the gradient of the mean predictions when `X` is the design and
# `m` the derivative of the predictions with respect to the linear predictor.
# The multiplier goes into the weights so that `X` is not copied.
.group_mean_rows <- function(X, g, w, m = 1) {
  fsum(X, g = g, w = w * m) / fsum(w, g = g)
}

# A proposed analytic gradient: a list with the predictions on `data_grid` at
# the coefficients `b` (`pred`, in the order of the predictions of
# .get_predict()) and the gradient of the weighted mean predictions in each
# group of `g` with respect to `b` (`grad`, with one block of rows per
# category of the outcome and columns in the order of `b`), or NULL when the
# model is not one whose predictions a method knows how to compute. `pred` are
# the model's own predictions at `b`, which the methods can use for the parts
# of the predictions that do not depend on `b` (e.g., fixed effects).
.jacobian_proposal <- function(x, ...) {
  UseMethod(".jacobian_proposal")
}

#' @exportS3Method NULL
.jacobian_proposal.default <- function(x, ...) {
  NULL
}

# mgcv::gam() and mgcv::bam() fits with an exponential family: the linear
# predictor is the "lpmatrix" times the coefficients plus any offset
#' @exportS3Method NULL
.jacobian_proposal.gam <- function(x, data_grid, b, type, g, w, ...) {
  fam <- x[["family"]]

  if (!anyv(c("response", "link"), type) || !inherits(fam, "family") ||
      inherits(fam, c("extended.family", "general.family"))) {
    return(NULL)
  }

  X <- stats::predict(x, newdata = data_grid, type = "lpmatrix")

  if (fnrow(X) != fnrow(data_grid) || !identical(colnames(X), names(b))) {
    return(NULL)
  }

  eta <- drop(X %*% b) + (.attr(X, "model.offset") %or% 0)

  if (identical(type, "link")) {
    return(list(pred = eta, grad = .group_mean_rows(X, g, w)))
  }

  list(pred = fam$linkinv(eta),
       grad = .group_mean_rows(X, g, w, fam$mu.eta(eta)))
}

# betareg::betareg() fits on the scale of the mean: the coefficients of the
# precision model do not enter the mean, so their columns are zero
#' @exportS3Method NULL
.jacobian_proposal.betareg <- function(x, data_grid, b, type, g, w, ...) {
  if (!anyv(c("response", "link"), type)) {
    return(NULL)
  }

  tt <- stats::delete.response(x[["terms"]][["mean"]])

  if (!is_null(.attr(tt, "offset")) ||
      any(x[["offset"]][["mean"]] %or% 0 != 0)) {
    return(NULL)
  }

  mf <- stats::model.frame(tt, data = data_grid,
                           xlev = x[["levels"]][["mean"]],
                           na.action = stats::na.pass)
  X <- stats::model.matrix(tt, data = mf,
                           contrasts.arg = x[["contrasts"]][["mean"]])

  k <- fncol(X)

  if (k >= length(b) || !identical(colnames(X), names(b)[seq_len(k)])) {
    return(NULL)
  }

  eta <- drop(X %*% b[seq_len(k)])

  out <- {
    if (identical(type, "link")) list(pred = eta, grad = .group_mean_rows(X, g, w))
    else list(pred = x[["link"]][["mean"]]$linkinv(eta),
              grad = .group_mean_rows(X, g, w, x[["link"]][["mean"]]$mu.eta(eta)))
  }

  out[["grad"]] <- cbind(out[["grad"]],
                         matrix(0, nrow = fnrow(out[["grad"]]),
                                ncol = length(b) - k))

  out
}

# MASS::polr() fits on the scale of the probabilities of the categories, with
# P(Y = j) = F(zeta_j - eta) - F(zeta_{j - 1} - eta), where eta is the model
# matrix (without the intercept) times the coefficients and zeta_0 = -Inf and
# zeta_J = Inf
#' @exportS3Method NULL
.jacobian_proposal.polr <- function(x, data_grid, b, type, outcome = NULL, g,
                                    w, ...) {
  if (!identical(type, "probs")) {
    return(NULL)
  }

  tt <- stats::delete.response(stats::terms(x))

  if (!is_null(.attr(tt, "offset")) ||
      !is_null(stats::getCall(x)[["offset"]])) {
    return(NULL)
  }

  dist <- switch(x[["method"]],
                 logistic = list(p = stats::plogis, d = stats::dlogis),
                 probit = list(p = stats::pnorm, d = stats::dnorm),
                 cauchit = list(p = stats::pcauchy, d = stats::dcauchy),
                 cloglog = list(p = function(q) -expm1(-exp(q)),
                                d = function(q) exp(q - exp(q))),
                 loglog = list(p = function(q) exp(-exp(-q)),
                               d = function(q) exp(-q - exp(-q))))

  if (is_null(dist)) {
    return(NULL)
  }

  mf <- stats::model.frame(tt, data = data_grid, xlev = x[["xlevels"]],
                           na.action = stats::na.pass)
  X <- stats::model.matrix(tt, data = mf, contrasts.arg = x[["contrasts"]])

  if (colnames(X)[1L] != "(Intercept)") {
    return(NULL)
  }

  X <- X[, -1L, drop = FALSE]

  zeta <- x[["zeta"]]
  coef_names <- c(names(zeta), colnames(X))

  if (length(coef_names) != length(b) || !setequal(coef_names, names(b))) {
    return(NULL)
  }

  eta <- drop(X %*% b[colnames(X)])
  zeta <- b[names(zeta)]

  n_zeta <- length(zeta)

  categories <- {
    if (is_null(outcome)) seq_len(n_zeta + 1L)
    else match(outcome, x[["lev"]])
  }

  if (anyNA(categories)) {
    return(NULL)
  }

  # F() and f() at zeta_j - eta, for j = 0, ..., J
  .at <- function(fun, j) {
    if (j == 0L || j == n_zeta + 1L) 0
    else fun(zeta[j] - eta)
  }

  sw <- fsum(w, g = g)

  pieces <- lapply(categories, function(j) {
    upper <- .at(dist$p, j) + (j == n_zeta + 1L)
    lower <- .at(dist$p, j - 1L) + (j - 1L == n_zeta + 1L)

    f_upper <- .at(dist$d, j)
    f_lower <- .at(dist$d, j - 1L)

    grad_zeta <- matrix(0, nrow = length(sw), ncol = n_zeta)

    if (j <= n_zeta) {
      grad_zeta[, j] <- fsum(f_upper * w, g = g) / sw
    }

    if (j > 1L) {
      grad_zeta[, j - 1L] <- -fsum(f_lower * w, g = g) / sw
    }

    grad <- cbind(grad_zeta, .group_mean_rows(X, g, w, f_lower - f_upper))
    colnames(grad) <- coef_names

    list(pred = upper - lower, grad = grad[, names(b), drop = FALSE])
  })

  list(pred = unlist(lapply(pieces, .subset2, "pred"), use.names = FALSE),
       grad = do.call("rbind", lapply(pieces, .subset2, "grad")))
}

# fixest::feols() fits: the fixed effects enter as an offset that does not
# depend on the coefficients, so the predictions themselves are the model's
# own and the check rests on the directional derivatives. *fixest* names the
# interactions of a term with several columns differently from its model
# matrix (e.g., `ns(x, 3):z1` for the column `ns(x, 3)1:z`), so the columns are
# matched by position when the names differ.
#' @exportS3Method NULL
.jacobian_proposal.fixest <- function(x, data_grid, b, type, pred, g, w, ...) {
  if (!identical(type, "response") || !identical(x[["method_type"]], "feols") ||
      !is_null(x[["iv"]])) {
    return(NULL)
  }

  X <- stats::model.matrix(x, data = data_grid, type = "rhs")

  if (fnrow(X) != fnrow(data_grid) || fncol(X) != length(b)) {
    return(NULL)
  }

  list(pred = pred, grad = .group_mean_rows(X, g, w))
}

# Posterior draws of the mean predictions of Bayesian GLMs ----------------------

# The posterior draws of the weighted mean predictions in each group of `g`
# with the treatment of every unit set to each element of `cf`, as
# .posterior_means_at() would return them, computed from the model matrix and
# the draws of the coefficients; NULL when a method of
# .posterior_glm_proposal() does not propose a way to compute them or the
# draws do not match those of .posterior_means_at() at the smallest, middle,
# and largest treatment values. The match is checked for every unit, every
# draw, and every group, so a misread model (e.g., a family whose mean is not
# the inverse link of the linear predictor, terms other than population-level
# effects, an offset, or mismatched coefficients) shows at those values; what
# it cannot see is a design that is right at those values and wrong at others,
# which the methods avoid by building the design with model.matrix() from the
# terms of the model.
.posterior_means_glm <- function(x, cf, model_data, treat, type, outcome, g,
                                 w, mean_fun, ...) {
  n <- length(cf)

  # The check predicts at three treatment values
  if (n <= 3L || !is_null(outcome) || !anyv(c("response", "link"), type)) {
    return(NULL)
  }

  prop <- rlang::try_fetch(suppressWarnings({
    .posterior_glm_proposal(x, model_data = model_data, type = type)
  }), error = function(e) NULL)

  if (is_null(prop)) {
    return(NULL)
  }

  tB <- t(prop[["B"]])
  design <- prop[["design"]]
  linkinv <- prop[["linkinv"]]

  # With *XtX*, the designs of the units at each treatment value (see
  # .xtx_designs()), whose columns must be those of the coefficient draws
  xd <- {
    if (is_null(prop[["terms"]])) NULL
    else .xtx_designs(x, prop[["terms"]], model_data = model_data,
                      treat = treat, n = n, cf_at = function(k) cf[[k]],
                      single = all(vapply(cf, all_the_same, logical(1L))))
  }

  if (!is_null(xd) && fncol(xd(1L)) != fncol(prop[["B"]])) {
    xd <- NULL
  }

  g_id <- if (!is_null(xd)) GRPid(g)

  .means_at <- function(a, k = NULL) {
    if (!is_null(xd) && !is_null(k)) {
      D <- xd(k)

      if (prop[["identity"]]) {
        # The weighted means of the rows of the design by group, then the
        # draws, without the linear predictor of every unit for every draw
        M <- XtX::design_statistic(D, "mean", by = g_id, w = w)
        return(matrix(M, nrow = length(unique(g_id))) %*% tB)
      }

      return((D %*% tB) |>
               linkinv() |>
               mean_fun(g = g, w = w))
    }

    model_data[[treat]] <- a
    X <- design(model_data)

    # With an identity link, the mean of the linear predictors is the linear
    # predictor at the mean of the rows of the model matrix
    if (prop[["identity"]]) {
      mean_fun(X, g = g, w = w) %*% tB
    }
    else {
      (X %*% tB) |>
        linkinv() |>
        mean_fun(g = g, w = w)
    }
  }

  chk <- funique(c(1L, (n + 1L) %/% 2L, n))

  restore <- restore_stream()
  on.exit(restore(), add = TRUE)

  orig <- par_lapply(cf[chk], .posterior_means_at, model = x,
                     model_data = model_data, treat = treat, type = type,
                     outcome = outcome, g = g, w = w, mean_fun = mean_fun,
                     ..., seeds = parallel_streams(length(chk)),
                     packages = .worker_packages(x),
                     local = !.prepare_for_workers(x))

  ok <- rlang::try_fetch(suppressWarnings({
    all(vapply(seq_along(chk), function(i) {
      .draws_match(unname(.means_at(cf[[chk[i]]], chk[i])), unname(orig[[i]]))
    }, logical(1L)))
  }), error = function(e) NULL)

  if (!isTRUE(ok)) {
    return(NULL)
  }

  out <- vector("list", n)
  out[chk] <- orig

  for (k in setdiff(seq_len(n), chk)) {
    out[[k]] <- .means_at(cf[[k]], k)
    dimnames(out[[k]]) <- dimnames(orig[[1L]])
  }

  out
}

# Whether the draws `a` from the model matrix match the draws `b` of
# .posterior_means_at()
.draws_match <- function(a, b) {
  is.matrix(a) && is.matrix(b) && identical(dim(a), dim(b)) &&
    !anyNA(a) && !anyNA(b) &&
    max(abs(a - b)) <= 1e-8 * max(abs(b), .Machine$double.eps)
}

# A proposed way to compute the posterior draws of the predictions of a
# Bayesian GLM: a list with the draws of the coefficients (`B`, one row per
# draw), a function returning the model matrix of new data with columns in the
# order of `B` (`design`), the inverse link (`linkinv`), and whether it is the
# identity (`identity`); NULL when the model is not one a method knows how to
# read
.posterior_glm_proposal <- function(x, ...) {
  UseMethod(".posterior_glm_proposal")
}

#' @exportS3Method NULL
.posterior_glm_proposal.default <- function(x, ...) {
  NULL
}

# The families whose expected value is the inverse link of the linear predictor
.glm_mean_families <- function() {
  c("gaussian", "binomial", "bernoulli", "poisson", "Gamma",
    "inverse.gaussian", "neg_binomial_2", "negbinomial", "student")
}

# rstanarm::stan_glm() fits; models with group-level terms (stan_glmer()) or
# an offset are not proposed
#' @exportS3Method NULL
.posterior_glm_proposal.stanreg <- function(x, model_data, type, ...) {
  fam <- x[["family"]]

  if (!is_null(x[["glmod"]]) || !inherits(fam, "family") ||
      !anyv(.glm_mean_families(), fam[["family"]]) ||
      any(x[["offset"]] %or% 0 != 0)) {
    return(NULL)
  }

  coef_names <- names(x[["coefficients"]])
  B <- as.matrix(x)

  if (!all(coef_names %in% colnames(B))) {
    return(NULL)
  }

  tt <- get_tt(x, model_data)

  if (!is_null(.attr(tt, "offset"))) {
    return(NULL)
  }

  design <- function(nd) {
    mf <- stats::model.frame(tt, data = nd, xlev = .model_xlev(x),
                             na.action = stats::na.pass)
    X <- stats::model.matrix(tt, data = mf, contrasts.arg = x[["contrasts"]])

    if (!identical(colnames(X), coef_names)) {
      stop("the columns of the model matrix do not match the coefficients")
    }

    X
  }

  link <- if (identical(type, "link")) "identity" else fam[["link"]]

  list(B = B[, coef_names, drop = FALSE], design = design, terms = tt,
       linkinv = if (identical(type, "link")) identity else fam[["linkinv"]],
       identity = identical(link, "identity"))
}

# brms::brm() fits with population-level effects only. *brms* removes
# punctuation from the names of the coefficients (e.g., `nslogBLL41` for the
# first column of `ns(logBLL, 4)`) but keeps the order of the columns of the
# model matrix, so the columns are matched by position.
#' @exportS3Method NULL
.posterior_glm_proposal.brmsfit <- function(x, model_data, type, ...) {
  fam <- x[["family"]]

  if (!anyv(.glm_mean_families(), fam[["family"]])) {
    return(NULL)
  }

  bf <- stats::formula(x)

  if (!is_null(bf[["pforms"]]) || !is_null(bf[["pfix"]]) ||
      isTRUE(.attr(bf[["formula"]], "nl")) || !is_null(bf[["forms"]])) {
    return(NULL)
  }

  tt <- stats::terms(bf[["formula"]]) |>
    stats::delete.response()

  special <- "\\||^(s|t2|gp|mo|me|mi|cs|ar|arma|cosy|car|sar|fcor|unstr|offset|gr|mm)\\("

  if (any(grepl(special, attr(tt, "term.labels"))) ||
      !is_null(.attr(tt, "offset"))) {
    return(NULL)
  }

  # The model frame of the data the model was fit to fixes the bases that
  # depend on the data (e.g., `ns()`) to those of the fit
  tt <- stats::model.frame(tt, data = x[["data"]]) |>
    stats::terms()

  B <- .brms_coef_draws(x)

  if (("Intercept" %in% colnames(B)) != (.attr(tt, "intercept") == 1L)) {
    return(NULL)
  }

  design <- function(nd) {
    mf <- stats::model.frame(tt, data = nd, na.action = stats::na.pass)
    X <- stats::model.matrix(tt, data = mf)

    if (fncol(X) != fncol(B)) {
      stop("the columns of the model matrix do not match the coefficients")
    }

    X
  }

  link <- if (identical(type, "link")) "identity" else fam[["link"]]

  list(B = B, design = design, terms = stats::delete.response(tt),
       linkinv = stats::make.link(link)$linkinv,
       identity = identical(link, "identity"))
}

# The draws of the population-level coefficients of a brms::brm() fit, one row
# per draw (a function of its own so the tests can supply draws for a fit made
# with `empty = TRUE`, which has none)
.brms_coef_draws <- function(x) {
  brms::fixef(x, summary = FALSE)
}
