# Infrastructure for the unconditional variance of Hansen et al. (2024). The
# variance combines the influence of each unit on the model coefficients
# (estfun() times bread(), with a small-sample adjustment), propagated to the
# estimates through the gradient of the mean predictions, with the influence of
# sampling the covariates, which is added in .adrf_fit_one(); the
# covariance matrix is then formed by .unconditional_vcov().

# The influence of each unit on the coefficients, estfun() %*% t(bread()),
# used for the unconditional variance, or NULL when the model has no estfun()
# or bread() method. The rows are scaled so that the covariance of the
# coefficients is their crossproduct divided by the squared number of rows.
# For svyglm models, it is computed from the survey design.
.coef_influence <- function(model, hc2 = TRUE, cluster = NULL) {
  if (inherits(model, "svyglm")) {
    X <- stats::model.matrix(model)
    infl <- .attr(model, "influence")

    if (is_null(infl)) {
      infl <- tcrossprod(X * stats::resid(model, "working") * model$weights,
                         model$naive.cov)
    }
    else if (!is_null(model[["na.action"]]) &&
             fnrow(infl) == nrow(X) + length(model[["na.action"]])) {
      # svyglm(influence = TRUE) pads the units dropped for missing values with
      # rows of 0
      infl <- infl[-model[["na.action"]], , drop = FALSE]
    }

    return(fnrow(infl) * infl)
  }

  eb <- {
    if (inherits(model, "gam")) .gam_estfun_bread(model)
    else if (inherits(model, "rlm")) .rlm_estfun_bread(model)
    else .sandwich_estfun_bread(model)
  }

  if (is_null(eb)) {
    return(NULL)
  }

  ef <- eb[["ef"]]
  br <- eb[["br"]]

  infl <- tcrossprod(ef, br)

  if (hc2) {
    infl <- .hc2_adjust(infl, model)
  }

  if (!is_null(cluster)) {
    cr2 <- lapply(cluster, function(f) .cr2_estfun(model, ef, f))

    if (!any_apply(cr2, is_null)) {
      attr(infl, "cr2") <- lapply(cr2, tcrossprod, br)
    }
  }

  # bread() is scaled by the number of units with nonzero weight, but the
  # variance averages over every row of estfun(), including units with zero
  # weight, so the scales are matched. WeightIt's bread() is scaled by every
  # row already, so its fits are left as they are.
  n_bread <- {
    if (.is_weightit_fit(model)) NULL
    else .nobs_units(model)
  }

  if (!is_null(n_bread) && n_bread > 0 && n_bread < fnrow(infl)) {
    k <- fnrow(infl) / n_bread

    infl <- infl * k

    if (!is_null(.attr(infl, "cr2"))) {
      attr(infl, "cr2") <- lapply(.attr(infl, "cr2"), `*`, k)
    }
  }

  infl
}

# Reorders the columns of `infl` (the influence of each unit on the
# coefficients) to match `coef_names` when both are named with the same set of
# names in a different order; otherwise, `infl` is returned unchanged
.align_to_coef <- function(infl, coef_names) {
  cn <- colnames(infl)

  if (is_null(cn) || is_null(coef_names) || identical(cn, coef_names) ||
      anyDuplicated(cn) > 0L || !setequal(cn, coef_names)) {
    return(infl)
  }

  infl[, coef_names, drop = FALSE]
}

# estfun() and bread() from sandwich, as a list, or NULL when either fails
.sandwich_estfun_bread <- function(model) {
  if (inherits(model, "fastglm_multinom")) {
    return(.fastglm_multinom_estfun_bread(model))
  }

  # ordinal::clm() drops the units with zero weight from its fitted values but
  # not from its model frame, and sandwich's estfun() for clm fits then pairs
  # units with the wrong probabilities, so its scores cannot be used
  if (inherits(model, "clm") &&
      length(model[["fitted.values"]]) != length(.case_weights(model) %or%
                                                 model[["fitted.values"]])) {
    return(NULL)
  }

  ef <- rlang::try_fetch({
    # A WeightIt fit with `vcov = "HC0"` treats the weights as fixed, so the
    # estimation of the weights is left out of the influence function
    if (inherits(model, "glm_weightit") && identical(model[["vcov_type"]], "HC0"))
      sandwich::estfun(model, asympt = FALSE)
    else
      sandwich::estfun(model)
  }, error = function(e) NULL)

  if (is_null(ef)) {
    return(NULL)
  }

  # sandwich's estfun() for nnet::multinom() fits looks for the weights in the
  # model frame, which does not include them, so its scores are unweighted;
  # they are multiplied here by the weights stored in the fit
  if (inherits(model, "multinom")) {
    ef <- .weight_multinom_estfun(model, ef)
  }

  # With na.action = na.exclude, estfun() pads the units dropped from the fit
  # with NA rows; the influence values are for the units used in the fit
  na_act <- model[["na.action"]]

  if (inherits(na_act, "exclude") && fnrow(ef) > length(na_act)) {
    ef <- ef[-na_act, , drop = FALSE]
  }

  pw <- .positive_weight_rows(model, fnrow(ef))

  if (!is_null(pw)) {
    ef_all <- matrix(0, nrow = pw[["n"]], ncol = ncol(ef),
                     dimnames = list(NULL, colnames(ef)))
    ef_all[pw[["pos"]], ] <- ef
    ef <- ef_all
  }

  br <- rlang::try_fetch(sandwich::bread(model), error = function(e) NULL)

  if (is_null(br)) {
    return(NULL)
  }

  # sandwich's bread() for MASS::polr() and ordinal::clm() fits is the
  # covariance matrix times the `n` stored in the fit, which for polr() fits is
  # the sum of the weights, making the influence values proportional to the
  # scale of the weights; the bread is rescaled to the number of units with
  # nonzero weight, as for other models
  if (inherits(model, c("polr", "clm")) && is_number(model[["n"]]) &&
      model[["n"]] > 0) {
    n <- .nobs_units(model)

    if (!is_null(n)) {
      br <- br * n / model[["n"]]
    }
  }

  list(ef = ef, br = br)
}

# Multiplies the rows of sandwich::estfun() for an nnet::multinom() fit by the
# weights stored in the fit, unless the model frame includes the weights (in
# which case estfun() has already used them) or the weights cannot be matched
# to the rows
.weight_multinom_estfun <- function(model, ef) {
  w <- model[["weights"]]

  if (is_null(w) || !is.numeric(w) || length(w) != fnrow(ef) ||
      all(w == 1)) {
    return(ef)
  }

  mf <- rlang::try_fetch(stats::model.frame(model), error = function(e) NULL)

  if (!is_null(mf) && !is_null(stats::model.weights(mf))) {
    return(ef)
  }

  ef * as.vector(w)
}

# The equivalents of estfun() and bread() for multinomial logit models fit with
# fastglm::fastglm_multinom() (fastglm >= 0.1.5), which has no estfun() method.
# The score of each unit for the coefficients of category k and column j of the
# model matrix is its weight times the difference between its count in k (its
# indicator of k, for a factor response) and its total count times the fitted
# probability of k, times its value of column j; the bread is the covariance
# matrix times the number of units, as for sandwich::bread(). Returns NULL when
# the fit does not store the model matrix and the fitted probabilities (e.g.,
# fits to a fastglm_source()), when the coefficients are not one per category
# and column, and for bias-reduced fits (`firth = TRUE`), whose estimates do
# not solve the ordinary score equations.
.fastglm_multinom_estfun_bread <- function(model) {
  X <- model[["x"]]
  P <- model[["fitted.values"]]
  y <- model[["y"]]
  w <- model[["prior.weights"]]
  b <- stats::coef(model)

  if (isTRUE(model[["firth"]]) || !is.matrix(X) || !is.matrix(P) ||
      is_null(colnames(P)) || fnrow(X) != fnrow(P) || is_null(y)) {
    return(NULL)
  }

  Y <- {
    if (is.factor(y) || is.character(y))
      outer(as.character(y), colnames(P), "==") * 1
    else if (is.matrix(y) && identical(dim(y), dim(P)))
      y
    else
      NULL
  }

  if (is_null(Y)) {
    return(NULL)
  }

  if (is_null(w)) {
    w <- rep.int(1, fnrow(X))
  }

  R <- w * (Y - rowSums(Y) * P)

  categories <- setdiff(colnames(P), model[["reference"]])

  ef <- do.call("cbind", lapply(seq_len(fncol(X)), function(j) {
    R[, categories, drop = FALSE] * X[, j]
  }))

  # By column of the model matrix, then by category, as fastglm names the
  # coefficients ("mid:(Intercept)", "hi:(Intercept)", "mid:x", ...)
  colnames(ef) <- paste0(rep(categories, times = fncol(X)), ":",
                         rep(colnames(X), each = length(categories)))

  if (anyDuplicated(colnames(ef)) > 0L || !setequal(colnames(ef), names(b)) ||
      length(b) != fncol(ef)) {
    return(NULL)
  }

  ef <- ef[, names(b), drop = FALSE]

  br <- stats::vcov(model)[names(b), names(b), drop = FALSE] * fnrow(ef)

  list(ef = ef, br = br)
}

# The equivalents of estfun() and bread() for mgcv's gam() and bam() fits, as
# a list, or NULL when they cannot be computed. sandwich's methods cannot be
# used: in sandwich 3.1-3 and earlier, bread() has a gam method, which omits
# the dispersion, but estfun() falls back to the glm method, which divides by
# it, so with an estimated scale the standard errors are too small by a factor
# of the dispersion. The development version (3.1-3.99) fixes this, but its
# estfun() still multiplies the `weights` and `residuals` stored in the fit,
# which for families with a non-canonical link (e.g., Gamma("log")) are those
# of mgcv's full Newton iterations and do not give the scores, and bam() fits
# store the residuals multiplied by the square root of the weights.
# mgcv::vcov.gam(sandwich = TRUE) cannot be used either, because it omits the
# prior weights. The penalized coefficients solve X'W(z - X beta) - S beta = 0
# at the Fisher working weights W and working residuals z - X beta, so the
# influence of unit i on them is Vp x_i w_i r_i / scale, with w_i and r_i the
# Fisher working weight (including the prior weight) and working residual.
# The uncertainty in the smoothing parameters is not included. Extended
# families (e.g., nb(), tw(), ocat()) estimate other parameters (theta)
# jointly with the coefficients, which this leaves out, so they are not
# supported.
.gam_estfun_bread <- function(model) {
  if (!inherits(model[["family"]], "family") ||
      inherits(model[["family"]], c("extended.family", "general.family"))) {
    return(NULL)
  }

  X <- rlang::try_fetch(stats::model.matrix(model), error = function(e) NULL)

  if (is_null(X)) {
    return(NULL)
  }

  Vp <- model[["Vp"]]
  scale <- model[["sig2"]]
  fam <- model[["family"]]
  eta <- model[["linear.predictors"]]
  mu <- model[["fitted.values"]]
  n <- fnrow(X)

  # The working weights and residuals are computed from the fit rather than
  # taken from `weights` and `residuals`, because bam() fits store the
  # residuals multiplied by the square root of the weights
  d_eta <- fam$mu.eta(eta)
  w <- model[["prior.weights"]] * d_eta^2 / fam$variance(mu)
  r <- (model[["y"]] - mu) / d_eta

  if (!is.matrix(Vp) || fncol(X) != fncol(Vp) || length(w) != n || length(r) != n ||
      !is_number(scale) || !is.finite(scale) || scale <= 0) {
    return(NULL)
  }

  ef <- X * (w * r / scale)
  attr(ef, "lpi") <- NULL
  attr(ef, "model.offset") <- NULL

  # Scaled like sandwich::bread(), by the number of units with nonzero weight
  n_bread <- .nobs_units(model) %or% sum(w > 0)

  list(ef = ef, br = n_bread * Vp)
}

# The equivalents of estfun() and bread() for MASS::rlm() fits. sandwich's
# methods ignore how the weights were used: with `wt.method = "inv.var"`, the
# default, rlm() fits the regression of sqrt(w) * y on sqrt(w) * x, so the
# score of unit i is psi(z_i) sqrt(w_i) x_i with z_i = sqrt(w_i) r_i / s,
# whereas with `wt.method = "case"` it is w_i psi(z_i) x_i with z_i = r_i / s.
# sandwich evaluates psi() at r_i / s and multiplies by w_i in both cases,
# and its bread multiplies the rows by w_i where sqrt(w_i) is needed, so the
# influence values depend on the scale of the weights. The method is found
# from the residuals stored in `wresid`, which are multiplied by sqrt(w) with
# "inv.var"; when neither form matches, sandwich's methods are used. Without
# weights, the two agree exactly.
.rlm_estfun_bread <- function(model) {
  X <- rlang::try_fetch(stats::model.matrix(model), error = function(e) NULL)
  r <- model[["residuals"]]
  s <- model[["s"]]
  w <- model[["weights"]] %or% rep.int(1, length(r))

  if (is_null(X) || !is.function(model[["psi"]]) || length(r) != fnrow(X) ||
      length(w) != fnrow(X) || !is_number(s) || !is.finite(s) || s <= 0) {
    return(.sandwich_estfun_bread(model))
  }

  wr <- model[["wresid"]]
  same <- function(a, b) {
    isTRUE(all.equal(a, b, tolerance = 1e-8, check.attributes = FALSE))
  }

  if (same(wr, sqrt(w) * r)) {
    z <- sqrt(w) * r / s
    w_score <- sqrt(w)
  }
  else if (same(wr, r)) {
    z <- r / s
    w_score <- w
  }
  else {
    return(.sandwich_estfun_bread(model))
  }

  ef <- X * (model[["psi"]](z) * z * w_score)
  attr(ef, "assign") <- NULL
  attr(ef, "contrasts") <- NULL

  # As in sandwich::bread.rlm(), with the derivative of psi() in absolute value
  d_psi <- abs(model[["psi"]](z, deriv = 1))
  br <- (X * sqrt(d_psi / s * w)) |>
    qr() |>
    qr.R() |>
    chol2inv()
  br <- br * fnrow(X)
  dimnames(br) <- list(colnames(X), colnames(X))

  list(ef = ef, br = br)
}

# Some estfun() and hatvalues() methods (e.g., those for lm_robust fits in
# estimatr 2.1.0) return values only for the units with positive weight, where
# sandwich's estfun.lm() returns a row of 0 for each unit with zero weight.
# When `m`, the number of values returned, is the number of units with positive
# weight and fewer than the number of units used in the fit, returns the
# positions of those units (`pos`) and the number of units (`n`), so that the
# values can be placed among all units; otherwise, returns NULL.
.positive_weight_rows <- function(model, m) {
  w <- rlang::try_fetch(stats::weights(model), error = function(e) NULL)

  if (is_null(w) || !is.numeric(w)) {
    return(NULL)
  }

  # With na.action = na.exclude, weights() pads the dropped rows with NAs
  w <- w[!is.na(w)]
  pos <- which(w > 0)

  if (m >= length(w) || m != length(pos)) {
    return(NULL)
  }

  list(pos = pos, n = length(w))
}

# The number of units used to fit the model with nonzero weight, from nobs().
# Some nobs() methods (e.g., those for MASS::polr() and ordinal::clm() fits)
# return the sum of the weights instead, which depends on their scale; when
# nobs() is the sum of the weights, the units with nonzero weight are counted
# instead. Returns NULL when nobs() fails.
.nobs_units <- function(model) {
  n <- rlang::try_fetch(stats::nobs(model), error = function(e) NULL)

  if (is_null(n) || !is_number(n) || !is.finite(n)) {
    return(NULL)
  }

  w <- .case_weights(model)

  if (!is_null(w) &&
      abs(n - sum(w)) <= sqrt(.Machine$double.eps) * max(1, sum(w))) {
    n <- sum(w > 0)
  }

  n
}

# Whether the model is an outcome model fit by WeightIt, whose bread() is
# scaled by the number of rows of estfun(), including units with zero weight,
# rather than by nobs(). ordinal_weightit and multinom_weightit fits do not
# inherit from glm_weightit.
.is_weightit_fit <- function(model) {
  inherits(model, c("glm_weightit", "ordinal_weightit", "multinom_weightit",
                    "coxph_weightit"))
}

# The weights used to fit the model, from weights() or, when it returns
# nothing (e.g., for MASS::polr() fits), the model frame; NULL when there are
# none
.case_weights <- function(model) {
  w <- rlang::try_fetch(stats::weights(model), error = function(e) NULL)

  if (is_null(w)) {
    w <- NULL
  }

  if (is_null(w)) {
    mf <- rlang::try_fetch(stats::model.frame(model), error = function(e) NULL)

    if (!is_null(mf)) {
      w <- stats::model.weights(mf)
    }
  }

  if (is_null(w) || !is.numeric(w)) {
    return(NULL)
  }

  w <- as.vector(w)

  w[!is.na(w)]
}

# The HC2 adjustment: each unit's influence on the coefficients is divided by
# sqrt(1 - h), with h its leverage. A residual is shrunk toward 0 by the fit,
# with E[e^2] = (1 - h) sigma^2 under homoskedasticity, so the HC0 variance is
# biased downward, most for the contrasts that depend on units with high
# leverage (e.g., an ADRF at the extremes of the treatment); the HC2
# adjustment removes this bias under homoskedasticity (MacKinnon and White,
# 1985). When the leverages cannot be found, the HC1 adjustment is used
# instead, which removes the bias for the average leverage, p / n, and the
# influence values get the attribute `hc2_failed`.
.hc2_adjust <- function(infl, model) {
  h <- .hat_values(model, fnrow(infl))

  if (is_null(h)) {
    infl <- infl * sqrt(.hc1_factor(model, infl))
    attr(infl, "hc2_failed") <- TRUE
    return(infl)
  }

  # A unit with leverage 1 has a residual of 0, so its row is left unscaled
  # rather than divided by 0
  adj <- rep.int(1, length(h))
  ok <- h < 1 - sqrt(.Machine$double.eps)
  adj[ok] <- 1 / sqrt(1 - h[ok])

  infl * adj
}

# Leverages (hat values) of the units, one per row of estfun(), or NULL when
# they cannot be found. For lm() and glm() fits (and models inheriting from
# them), they are computed from the QR decomposition stored in the fit, which
# covers only the units with positive (working) weights; the others get a
# leverage of 0. gam() fits store their leverages. For other models,
# hatvalues() is used.
.hat_values <- function(model, n) {
  q <- model[["qr"]]

  if (inherits(model, "lm") && inherits(q, "qr")) {
    w <- model[["weights"]]

    if (is_null(w)) {
      w <- rep.int(1, n)
    }

    pos <- which(w > 0)

    if (length(w) == n && length(pos) == nrow(q[["qr"]])) {
      mm <- rlang::try_fetch(stats::model.matrix(model),
                             error = function(e) NULL)

      h <- numeric(n)
      h[pos] <- rowSums(.qr_q1(q, mm, w, pos)^2)
      return(h)
    }
  }

  # gam() fits store the leverages of the penalized fit, which sum to the
  # effective degrees of freedom; bam() fits store something else in `hat`
  if (inherits(model, "gam") && !inherits(model, "bam")) {
    h <- model[["hat"]]

    if (is.numeric(h) && length(h) == n && !anyNA(h) && all(h >= 0) &&
        all(h <= 1 + sqrt(.Machine$double.eps))) {
      return(unname(h))
    }
  }

  # hatvalues() for betareg fits forms the n x n hat matrix to take its
  # diagonal, which needs memory quadratic in the number of units
  h <- {
    if (inherits(model, "betareg")) {
      rlang::try_fetch(.betareg_hatvalues(model), error = function(e) NULL)
    }
  }

  if (is_null(h)) {
    h <- rlang::try_fetch(stats::hatvalues(model), error = function(e) NULL)
  }

  if (!is_null(h) && is.numeric(h)) {
    h <- .fixest_weighted_hatvalues(model, h)

    pw <- .positive_weight_rows(model, length(h))

    if (!is_null(pw) && pw[["n"]] == n) {
      h_all <- numeric(n)
      h_all[pw[["pos"]]] <- h
      h <- h_all
    }
  }

  if (is_null(h) || !is.numeric(h) || length(h) != n ||
      anyNA(h) || any(h < 0) || any(h > 1 + sqrt(.Machine$double.eps))) {
    return(NULL)
  }

  unname(h)
}

# The leverages of a betareg::betareg() fit, as hatvalues() computes them
# (w_i x_i' (X'WX)^-1 x_i for the mean model, with the weights of its Fisher
# information), from the diagonal alone rather than the n x n hat matrix
.betareg_hatvalues <- function(model) {
  if (!is_null(model[["dist"]]) && !identical(model[["dist"]], "beta")) {
    return(NULL)
  }

  x <- stats::model.matrix(model, model = "mean")
  z <- stats::model.matrix(model, model = "precision")

  if (fncol(x) < 1L) {
    return(rep.int(0, fnrow(x)))
  }

  off_mu <- model[["offset"]][["mean"]] %or% 0
  off_phi <- model[["offset"]][["precision"]] %or% 0

  wts <- stats::weights(model) %or% 1

  eta <- drop(x %*% stats::coef(model, model = "mean")) + off_mu
  phi_eta <- drop(z %*% stats::coef(model, model = "precision")) + off_phi

  link_mu <- model[["link"]][["mean"]]
  mu <- link_mu$linkinv(eta)
  phi <- model[["link"]][["precision"]]$linkinv(phi_eta)

  w <- wts * phi * (trigamma(mu * phi) + trigamma((1 - mu) * phi)) *
    link_mu$mu.eta(eta)^2

  xwx1 <- chol2inv(qr.R(qr(sqrt(w) * x)))

  unname(w * rowSums((x %*% xwx1) * x))
}

# hatvalues() for fixest::feols() fits without fixed effects (fixest 0.14.2)
# leaves out the weights, giving x_i'(X'WX)^-1 x_i in place of
# w_i x_i'(X'WX)^-1 x_i, so the leverages depend on the scale of the weights.
# The leverages are multiplied by the weights only when that makes them sum to
# the number of coefficients, as leverages must, and they do not already.
.fixest_weighted_hatvalues <- function(model, h) {
  w <- model[["weights"]]

  if (!inherits(model, "fixest") || !is.numeric(w) || length(w) != length(h)) {
    return(h)
  }

  p <- sum(!is.na(stats::coef(model)))
  tol <- 1e-6 * p

  if (abs(sum(h) - p) > tol && abs(sum(h * w) - p) <= tol) {
    h <- h * w
  }

  h
}

# The first r columns of the orthogonal factor Q of `q`, the QR decomposition
# stored in an lm() or glm() fit, for the units in `pos` (those with positive
# weights); the sums of squares of its rows are the leverages. They are
# computed as X R^-1, where X holds the columns of the model matrix `mm` kept
# in the decomposition, with each row scaled by the square root of the unit's
# weight in `w`, which is several times faster than applying the reflections
# of Q to the columns of an identity matrix. This needs the weights of the
# decomposition, which some fits do not store as `weights` (e.g., MASS::rlm(),
# whose decomposition includes the robustness weights), so X'X and R'R applied
# to a vector are compared, and Q is formed instead when they differ or `mm`
# is not the model matrix.
.qr_q1 <- function(q, mm, w, pos) {
  r <- q[["rank"]]

  if (r > 0L && is.matrix(mm) && fnrow(mm) == length(w) &&
      fncol(mm) == fncol(q[["qr"]])) {
    keep <- q[["pivot"]][seq_len(r)]
    R <- qr.R(q)[seq_len(r), seq_len(r), drop = FALSE]
    X <- mm[pos, keep, drop = FALSE] * sqrt(w[pos])

    v <- 1 / seq_len(r)

    same_gram <- all.equal(crossprod(X, X %*% v), crossprod(R, R %*% v),
                           tolerance = 1e-8, check.attributes = FALSE) |>
      isTRUE()

    if (same_gram) {
      return(X %*% backsolve(R, diag(r)))
    }
  }

  qr.qy(q, diag(1, length(pos), r))
}

# The HC1 factor n / (n - p), with n the number of units with nonzero weight
# and p the number of estimated parameters (columns of estfun(), including
# ancillary parameters such as thresholds, or the effective degrees of
# freedom of a penalized fit); the leverages of any model sum to p, so this
# corrects the bias for the average leverage. It is 1 when n <= p.
.hc1_factor <- function(model, infl) {
  n <- .n_fit_units(model, infl)
  p <- .n_params(model, infl)

  if (n <= p) 1
  else n / (n - p)
}

# The CR1 factor (n - 1) / (n - p) that multiplies G / (G - 1), as in
# sandwich::vcovCL() with its default type. It is 1 when n <= p.
.cr1_factor <- function(model, infl) {
  n <- .n_fit_units(model, infl)
  p <- .n_params(model, infl)

  if (n <= p) 1
  else (n - 1) / (n - p)
}

# The number of estimated parameters: the columns of estfun(), or the
# effective degrees of freedom of a gam() or bam() fit, whose penalized
# coefficients are not free parameters
.n_params <- function(model, infl) {
  if (inherits(model, "gam") && is.numeric(model[["edf"]]) &&
      length(model[["edf"]]) == fncol(infl)) {
    return(sum(model[["edf"]]))
  }

  fncol(infl)
}

# The number of units used to fit the model with nonzero weight
.n_fit_units <- function(model, infl) {
  .nobs_units(model) %or% sum(rowSums(abs(infl)) > 0)
}

# The CR2 adjustment for the clustering factor `f`, as described by
# Pustejovsky and Tipton (2018): within each cluster g, the vector of
# (weighted) residuals u_g is replaced by (I - H_gg)^(-1/2) u_g, with H_gg the
# block of the hat matrix for the cluster, which makes the cluster-robust
# variance unbiased when the working model's errors are correct. For GLMs,
# the residuals and hat matrix are those of the final weighted least squares
# fit; sandwich::vcovCL(type = "HC2") instead applies the nonsymmetric
# (I - X_g (X'WX)^(-1) X_g' W_g)^(-1/2) to W_g r_g, which differs when the
# working weights vary within a cluster. Returns the adjusted rows of estfun(), whose
# sums within clusters are the adjusted cluster scores, or NULL when the model
# is not an lm() or glm() fit whose estfun() is the usual product of the
# weighted residuals and model matrix (e.g., a WeightIt fit that accounts for
# the estimation of the weights). With clusters of one unit, it is the HC2
# adjustment. Fits that inherit from lm() or glm() but do not store the QR
# decomposition (e.g., fastglm::fastglm() fits) get one of the weighted model
# matrix.
.cr2_estfun <- function(model, ef, f) {
  if (!inherits(model, "lm")) {
    return(NULL)
  }

  n <- fnrow(ef)

  w <- model[["weights"]] %or% rep.int(1, n)
  res <- model[["residuals"]]
  mm <- rlang::try_fetch(stats::model.matrix(model), error = function(e) NULL)

  if (is_null(mm) || length(w) != n || length(res) != n || fnrow(mm) != n ||
      length(f) != n) {
    return(NULL)
  }

  aliased <- is.na(stats::coef(model))
  X <- mm[, !aliased, drop = FALSE]

  pos <- which(w > 0)

  q <- model[["qr"]]

  if (!inherits(q, "qr")) {
    q <- qr(mm[pos, , drop = FALSE] * sqrt(w[pos]))
  }

  if (length(pos) != nrow(q[["qr"]]) || fncol(X) != fncol(ef)) {
    return(NULL)
  }

  # estfun() should be a scalar multiple (e.g., 1 / dispersion) of z * u, with
  # z = sqrt(w) x and u = sqrt(w) r for working residuals r
  sw <- sqrt(w[pos])
  Z <- X[pos, , drop = FALSE] * sw
  u <- sw * res[pos]
  ef_std <- Z * u

  k <- sum(ef[pos, ] * ef_std) / sum(ef_std^2)

  tol <- sqrt(.Machine$double.eps) * max(abs(ef), .Machine$double.xmin)

  if (!is.finite(k) || any(abs(ef[pos, , drop = FALSE] - k * ef_std) > tol) ||
      any(abs(ef[-pos, , drop = FALSE]) > tol)) {
    return(NULL)
  }

  # Rows of the orthonormal factor of the weighted model matrix, so that
  # H_gg = Q_g Q_g'
  Q <- .qr_q1(q, mm, w, pos)

  # With the singular value decomposition Q_g = U D V', I - H_gg = I - U D^2 U',
  # so (I - H_gg)^(-1/2) u_g = u_g + U ((1 - d^2)^(-1/2) - 1) U'u_g; a direction
  # with leverage 1, in which the residual is 0, is dropped
  Au <- u

  for (idx in split(seq_along(pos), f[pos], drop = TRUE)) {
    sv <- svd(Q[idx, , drop = FALSE], nv = 0L)
    d2 <- sv$d^2
    a <- rep.int(-1, length(d2))
    ok <- d2 < 1 - sqrt(.Machine$double.eps)
    a[ok] <- 1 / sqrt(1 - d2[ok]) - 1

    Au[idx] <- u[idx] + drop(sv$u %*% (a * crossprod(sv$u, u[idx])))
  }

  out <- ef
  out[pos, ] <- k * Z * Au
  out[-pos, ] <- 0

  out
}

# Design-based variance of estimates from a svyglm model, given the matrix `S`
# of their influence values (one row per unit, scaled so that
# crossprod(S / nrow(S)) is the i.i.d. variance). Following Binder (1983), the
# estimates are linearized as totals of the influence values; dividing by the
# sampling weights and totaling them with svytotal() lets survey apply the
# variance estimator appropriate to the design (clusters, strata,
# finite-population corrections, calibration, two-phase sampling, or replicate
# weights). The target weights are always the design weights (see
# process_wts_list()), which is what makes the calibration adjustment
# svytotal() applies to the whole influence value correct.
.svyglm_vcov <- function(x, S) {
  des <- x[["survey.design"]]

  w_d <- {
    if (inherits(des, "svyrep.design")) stats::weights(des, "sampling")
    else stats::weights(des)
  }

  n <- fnrow(S)
  na_act <- x[["na.action"]]

  # Designs that cannot drop rows (e.g., calibrated and PPS designs) keep the
  # units the fit dropped for missing values, with weights of 0
  keep <- {
    if (length(w_d) == n) seq_len(n)
    else if (!is_null(na_act) && length(w_d) == n + length(na_act) &&
             all(w_d[na_act] == 0)) -na_act
  }

  if (is_null(keep)) {
    arg::err("the survey design and the fitted model have different numbers of observations")
  }

  z <- matrix(0, nrow = length(w_d), ncol = fncol(S))
  z[keep, ] <- S / n / w_d[keep]

  # Units with weights of 0 (e.g., outside a subset() of the design) have
  # influence values of 0
  z[w_d == 0, ] <- 0

  # The matrix is passed directly rather than added to the design's variables,
  # which two-phase designs do not read and which may already have a column of
  # the same name
  v <- survey::svytotal(z, design = des) |>
    stats::vcov()

  matrix(v, nrow = fncol(z), ncol = fncol(z))
}

# The covariance matrix of the estimates from `S`, the influence of each unit
# on them (one column per estimate), from the survey design for svyglm models
# and summed within clusters with `cluster`. `infl` and `gr` (the influence on
# the coefficients and the gradient of the estimates with respect to them) are
# needed only with the CR2 adjustment, in which each clustering term has its
# own adjusted influence on the coefficients.
.unconditional_vcov <- function(model, S, infl = NULL, gr = NULL, cl_list = NULL) {
  if (inherits(model, "svyglm")) {
    return(.svyglm_vcov(model, S))
  }

  if (is_null(cl_list)) {
    return(crossprod(S / fnrow(S)))
  }

  V <- Reduce("+", lapply(seq_along(cl_list[["cluster"]]), function(j) {
    S_j <- {
      if (is_null(cl_list[["infl_cl"]])) S
      else S + tcrossprod(cl_list[["infl_cl"]][[j]] - infl, gr)
    }

    crossprod(fsum(S_j, cl_list[["cluster"]][[j]]) / fnrow(S)) * cl_list[["adj"]][j]
  }))

  # Multiway clustering can give negative eigenvalues
  if (length(cl_list[["cluster"]]) > 1L) {
    V <- .clip_psd(V)
  }

  V
}
