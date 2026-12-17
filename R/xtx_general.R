# Predictions and gradients from *XtX* designs for the general path -----------
#
# Models whose predictions are not the inverse link of the model matrix times
# the coefficients (ordinal models, beta regressions, models with fixed
# effects) take the general path of .adrf_fit_one(): the predictions on the
# whole grid (every unit at every treatment value) come from
# marginaleffects::get_predict(), and their gradient from a method of
# .jacobian_proposal(), which builds the model matrix of the whole grid and is
# checked with four more predictions on the whole grid.
#
# For the models a method of .xtx_lp_proposal() knows, the predictions are
# instead a function of a linear predictor X_k b and of other parameters
# (thresholds, fixed effects), so they and their gradient are computed one
# treatment value at a time from the design of the units with the variables
# that depend on the treatment replaced (see .xtx_designs()), without the grid
# and without the dense model matrix. Before use, the proposal must reproduce
# get_predict() on a sample of units at three treatment values, and its
# gradient must reproduce the directional derivatives of the mean of
# get_predict() on that sample along two directions (as in
# .jacobian_matches(), but on the sample rather than the whole grid). A model
# that fails takes the original general path.

# A list with `est_fun(model, b)` (the predictions, in the order of the grid
# of the general path: category, then treatment value, then unit) and
# `grad(b)` (the predictions and the gradient of the weighted mean
# predictions in each category, subgroup, and treatment value with respect to
# the coefficients `b`), or NULL
.xtx_general <- function(x, tt, model_data, treat, n, cf_at, single, type,
                         outcome, categories, beta0, by_id, w_unit, ...) {
  if (!.use_xtx() || length(beta0) == 0L || anyNA(beta0)) {
    return(NULL)
  }

  rlang::try_fetch(suppressWarnings({
    .xtx_general_impl(x, tt, model_data = model_data, treat = treat, n = n,
                      cf_at = cf_at, single = single, type = type,
                      outcome = outcome, categories = categories,
                      beta0 = beta0, by_id = by_id, w_unit = w_unit, ...)
  }), error = function(e) NULL)
}

.xtx_general_impl <- function(x, tt, model_data, treat, n, cf_at, single, type,
                              outcome, categories, beta0, by_id, w_unit, ...) {
  prop <- .xtx_lp_proposal(x, type = type, beta0 = beta0)

  if (is_null(prop)) {
    return(NULL)
  }

  xd <- .xtx_designs(x, tt = prop[["terms"]] %or% tt,
                     model_data = model_data, treat = treat, n = n,
                     cf_at = cf_at, single = single,
                     design = prop[["design"]])

  if (is_null(xd)) {
    return(NULL)
  }

  D1 <- xd(1L)

  # Each column of the design takes the coefficient at `idx` (0 when NA)
  idx <- .xtx_coef_index(colnames(D1), names(beta0), prop[["drop"]])

  if (is_null(idx)) {
    return(NULL)
  }

  # The categories of the outcome the estimates are for, among those of the
  # proposal
  cats <- {
    if (is_null(prop[["levels"]])) 1L
    else if (is_null(categories)) seq_along(prop[["levels"]])
    else match(categories, prop[["levels"]])
  }

  if (anyNA(cats) ||
      (!is_null(prop[["levels"]]) && !is_null(categories) &&
       length(categories) != length(cats))) {
    return(NULL)
  }

  ni <- fnrow(model_data)
  p <- length(beta0)
  g_int <- as.integer(by_id)
  sw <- fsum(w_unit, g = by_id)
  n_by <- length(sw)

  .b_design <- function(b) {
    out <- numeric(length(idx))
    out[!is.na(idx)] <- b[idx[!is.na(idx)]]
    out
  }

  # The part of the predictions that does not depend on the coefficients
  # (e.g., fixed effects), for the model whose coefficients are `b`
  D_obs <- .attr(xd, "base")

  .fixed <- function(model, b) {
    if (is_null(prop[["fixed"]])) 0
    else prop[["fixed"]](model, b = b, eta = drop(D_obs %*% .b_design(b)),
                         rows = NULL)
  }

  # The predictions (ni x categories) and, if `grad`, the gradient of their
  # weighted means in each subgroup with respect to the coefficients, at the
  # k-th treatment value
  off_all <- .attr(xd, "offset") %or% 0

  .at <- function(k, b, fixed, grad = FALSE, D = xd(k), w = w_unit,
                  g = g_int, s_w = sw, off = off_all) {
    eta <- drop(D %*% .b_design(b)) + off + fixed
    ev <- prop[["eval"]](eta, b, grad = grad)

    pred <- ev[["pred"]][, cats, drop = FALSE]

    if (!grad) {
      return(list(pred = pred))
    }

    gr <- lapply(cats, function(j) {
      m <- rep_len(w * ev[["mult"]][, j], length(eta))
      Gd <- XtX::design_statistic(m * D, "sum", by = g)
      Gd <- matrix(Gd, ncol = length(idx))

      G <- matrix(0, nrow = fnrow(Gd), ncol = p)

      for (c in which(!is.na(idx))) {
        G[, idx[c]] <- G[, idx[c]] + Gd[, c]
      }

      # Derivatives with respect to coefficients that are not in the linear
      # predictor (e.g., thresholds)
      if (!is_null(ev[["direct"]])) {
        dj <- ev[["direct"]][[j]]
        G[, dj[["cols"]]] <- G[, dj[["cols"]]] +
          fsum(dj[["vals"]], g = g, w = w)
      }

      G / s_w
    })

    list(pred = pred, grad = gr)
  }

  # The check, on a sample of units at three treatment values, against
  # get_predict() and its directional derivatives
  probe <- funique(round(seq(1, ni, length.out = min(ni, 25L))))
  chk <- funique(c(1L, (n + 1L) %/% 2L, n))

  nd_chk <- lapply(chk, function(k) {
    nd <- ss(model_data, probe)
    nd[[treat]] <- cf_at(k)[probe]
    nd
  })
  nd_chk <- do.call("rbind", nd_chk)

  D_chk <- lapply(chk, function(k) xd(k)[probe, , drop = FALSE])

  .fixed_probe <- function(model, b) {
    if (is_null(prop[["fixed"]])) 0
    else prop[["fixed"]](model, b = b, rows = probe,
                         eta = drop(D_obs[probe, , drop = FALSE] %*%
                                      .b_design(b)))
  }

  .prop_chk <- function(b, grad) {
    fx <- .fixed_probe(x, b)
    lapply(seq_along(chk), function(i) {
      .at(chk[i], b, fixed = fx, grad = grad, D = D_chk[[i]],
          w = rep.int(1, length(probe)), g = rep.int(1L, length(probe)),
          s_w = length(probe),
          off = if (length(off_all) == 1L) off_all else off_all[probe])
    })
  }

  .own_chk <- function(b) {
    .set_coef(x, b) |>
      .get_predict(newdata = nd_chk, type = type, outcome = categories, ...) |>
      as.vector()
  }

  # Predictions in the order of .own_chk(): category, then row of nd_chk
  .flat <- function(res) {
    unlist(lapply(seq_along(cats), function(j) {
      unlist(lapply(res, function(r) r[["pred"]][, j]), use.names = FALSE)
    }), use.names = FALSE)
  }

  own <- .own_chk(beta0)
  res0 <- .prop_chk(beta0, grad = TRUE)
  pred0 <- .flat(res0)

  scale <- max(abs(own), .Machine$double.eps)

  if (length(own) != length(pred0) || anyNA(pred0) ||
      max(abs(pred0 - own)) > 1e-8 * scale) {
    return(NULL)
  }

  # The gradient of the mean over the probe rows at each checked treatment
  # value, for each category: rows in the order category, treatment value
  grad0 <- do.call("rbind", lapply(seq_along(cats), function(j) {
    do.call("rbind", lapply(res0, function(r) r[["grad"]][[j]]))
  }))

  se_b <- sqrt(pmax(diag(.xtx_vcov_scale(x, beta0)), 0))

  if (length(se_b) != p || !all(is.finite(se_b) & se_b > 0)) {
    se_b <- pmax(abs(beta0), 1) * 1e-2
  }

  d <- .check_directions(p) * se_b
  step <- 1e-4
  n_probe <- length(probe)

  .means <- function(v) {
    # Mean over the probe rows of each (category, treatment value) block
    colMeans(matrix(v, nrow = n_probe))
  }

  for (k in 1:2) {
    num <- (.means(.own_chk(beta0 + step * d[, k])) -
              .means(.own_chk(beta0 - step * d[, k]))) / (2 * step)
    jd <- drop(grad0 %*% d[, k])
    s <- max(abs(jd))

    if (!is.finite(s) || s == 0 || length(num) != length(jd) ||
        max(abs(num - jd)) > 1e-6 * s) {
      return(NULL)
    }
  }

  # The full computation
  .pass <- function(model, b, grad) {
    fixed <- .fixed(model, b)
    res <- lapply(seq_len(n), function(k) .at(k, b, fixed = fixed, grad = grad))

    phat <- unlist(lapply(seq_along(cats), function(j) {
      unlist(lapply(res, function(r) r[["pred"]][, j]), use.names = FALSE)
    }), use.names = FALSE)

    gr <- if (grad) {
      # Rows in the order category, subgroup, treatment value
      do.call("rbind", lapply(seq_along(cats), function(j) {
        G <- do.call("rbind", lapply(res, function(r) r[["grad"]][[j]]))
        ss(G, .value_major_to_by_major(n, n_by))
      }))
    }

    if (grad) colnames(gr) <- names(beta0)

    list(phat = phat, gr = gr)
  }

  list(est_fun = function(model = NULL, b = NULL) {
         if (is_null(b)) {
           b <- marginaleffects::get_coef(model)[names(beta0)]
           b[is.na(b)] <- 0
         }

         .pass(model %or% x, b, grad = FALSE)[["phat"]]
       },
       grad = function(b) .pass(x, b, grad = TRUE))
}

# The covariance of the coefficients, to scale the directions of the check; a
# diagonal of 1 when it cannot be found
.xtx_vcov_scale <- function(x, beta0) {
  V <- rlang::try_fetch(marginaleffects::get_vcov(x), error = function(e) NULL)

  if (!is.matrix(V) || !identical(dim(V), rep(length(beta0), 2L))) {
    return(diag(length(beta0)))
  }

  V
}

# For each column of a design, the position of its coefficient in `coef_names`
# (NA for a column without one, such as the intercept of an ordinal model,
# named in `drop`): by name, or by position when the names differ but the
# numbers of columns and coefficients match (e.g., *fixest*, which names the
# interactions of a term with several columns differently from the model
# matrix). NULL when they cannot be matched.
.xtx_coef_index <- function(cols, coef_names, drop = NULL) {
  keep <- !cols %in% drop
  idx <- rep.int(NA_integer_, length(cols))

  m <- match(cols[keep], coef_names)

  if (!anyNA(m)) {
    idx[keep] <- m
    return(idx)
  }

  # By position, among the coefficients the design has
  if (sum(keep) > length(coef_names)) {
    return(NULL)
  }

  idx[keep] <- seq_len(sum(keep))
  idx
}

# A proposal for computing the predictions from a linear predictor: a list
# with `eval(eta, b, grad)` returning the predictions (`pred`, one column per
# category of the outcome), their derivatives with respect to the linear
# predictor (`mult`, same shape), and, for coefficients outside the linear
# predictor, `direct` (one element per category: the columns of `b` and the
# derivatives of the predictions with respect to them, one row per unit);
# optionally `design(tt, data, xlev)` (the *XtX* design of the units),
# `terms`, `drop` (the columns of the design without a coefficient), `levels`
# (the categories, for models with several), and `fixed(model, b, eta, rows)`
# (the part of the predictions that does not depend on the coefficients,
# such as fixed effects, for the units in `rows`, or all of them). NULL when
# no method knows the model.
.xtx_lp_proposal <- function(x, ...) {
  UseMethod(".xtx_lp_proposal")
}

#' @exportS3Method NULL
.xtx_lp_proposal.default <- function(x, ...) {
  NULL
}

# MASS::polr(): P(Y = j) = F(zeta_j - eta) - F(zeta_{j - 1} - eta), with eta
# the model matrix without its intercept times the coefficients
#' @exportS3Method NULL
.xtx_lp_proposal.polr <- function(x, type, beta0, ...) {
  if (!identical(type, "probs")) {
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

  zeta_names <- names(x[["zeta"]])

  if (is_null(dist) || !all(zeta_names %in% names(beta0))) {
    return(NULL)
  }

  zi <- match(zeta_names, names(beta0))
  J <- length(zi) + 1L

  list(drop = "(Intercept)",
       levels = x[["lev"]],
       eval = function(eta, b, grad = FALSE) {
         zeta <- b[zi]

         # F() and f() at zeta_j - eta for j = 0, ..., J (0 and 1, and 0 and 0,
         # at the ends)
         .at_zeta <- function(fun) {
           vapply(zeta, function(z) fun(z - eta), numeric(length(eta))) |>
             matrix(nrow = length(eta))
         }

         Fz <- cbind(0, .at_zeta(dist$p), 1)
         fz <- cbind(0, .at_zeta(dist$d), 0)

         pred <- Fz[, -1L, drop = FALSE] - Fz[, -(J + 1L), drop = FALSE]

         if (!grad) {
           return(list(pred = pred))
         }

         mult <- fz[, -(J + 1L), drop = FALSE] - fz[, -1L, drop = FALSE]

         direct <- lapply(seq_len(J), function(j) {
           cols <- integer(0L)
           vals <- NULL

           if (j < J) {
             cols <- c(cols, zi[j])
             vals <- cbind(vals, fz[, j + 1L])
           }

           if (j > 1L) {
             cols <- c(cols, zi[j - 1L])
             vals <- cbind(vals, -fz[, j])
           }

           list(cols = cols, vals = vals)
         })

         list(pred = pred, mult = mult, direct = direct)
       })
}

# betareg::betareg() on the scale of the mean: the precision coefficients do
# not enter the mean
#' @exportS3Method NULL
.xtx_lp_proposal.betareg <- function(x, type, beta0, ...) {
  if (!anyv(c("response", "link"), type)) {
    return(NULL)
  }

  link <- x[["link"]][["mean"]]

  if (!is.list(link) || !is.function(link$linkinv)) {
    return(NULL)
  }

  list(terms = stats::delete.response(x[["terms"]][["mean"]]),
       design = function(tt, data, xlev) {
         XtX::design_matrix(x, newdata = data)
       },
       eval = function(eta, b, grad = FALSE) {
         if (identical(type, "link")) {
           return(list(pred = cbind(eta),
                       mult = cbind(rep.int(1, length(eta)))))
         }

         list(pred = cbind(link$linkinv(eta)),
              mult = if (grad) cbind(link$mu.eta(eta)))
       })
}

# fixest::feols() without instruments: the fixed effects enter the predictions
# as a part that does not depend on the coefficients, which is the model's own
# prediction minus the linear predictor at the observed data. Fixed effects
# whose slopes vary with the treatment do not have this form, which the check
# finds.
#' @exportS3Method NULL
.xtx_lp_proposal.fixest <- function(x, type, beta0, ...) {
  if (!identical(type, "response") || !identical(x[["method_type"]], "feols") ||
      !is_null(x[["iv"]])) {
    return(NULL)
  }

  fixed_cache <- new.env(parent = emptyenv())

  list(drop = "(Intercept)",
       design = function(tt, data, xlev) {
         fixed_cache$data <- data
         XtX::design_matrix(x, newdata = data)
       },
       eval = function(eta, b, grad = FALSE) {
         list(pred = cbind(eta), mult = cbind(rep.int(1, length(eta))))
       },
       fixed = function(model, b, eta, rows) {
         data <- fixed_cache$data

         if (!is_null(rows)) {
           data <- ss(data, rows)
         }

         own <- stats::predict(model, newdata = data)

         if (length(own) != length(eta) || anyNA(own)) {
           stop("the fixed effects could not be found for every unit")
         }

         own - eta
       })
}
