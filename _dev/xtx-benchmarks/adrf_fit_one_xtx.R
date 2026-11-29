.adrf_fit_one_xtx <- function(x, treat, grid_values, model_data, s, wts, by_id, n_by,
                          cl_list, vcov_type, is_bayes, type, data = NULL,
                          fwb.args = list(), shift_fun = NULL, outcome = NULL,
                          ...) {
  # The grid is not named `values`, which is an argument of some predict()
  # methods (e.g., WeightIt's) that can be supplied through `...`
  values <- grid_values

  vcov <- cl_list[["vcov"]]
  infl <- cl_list[["infl"]]
  cl_list[c("vcov", "infl", "adjustment")] <- NULL

  model_data <- ss(model_data, s)

  by_id <- qG(by_id)

  n <- length(values)

  # type is ignored for linear models
  if (inherits(x, "lm") && !inherits(x, "glm")) {
    type <- "response"
  }

  # The counterfactual treatment of every unit at the k-th grid value: the
  # grid value itself for an ADRF, or the shifted observed treatment for a
  # shift curve
  .cf_at <- {
    if (is_null(shift_fun)) {
      function(k) rep.int(values[k], fnrow(model_data))
    }
    else {
      A_obs <- model_data[[treat]]

      function(k) shift_fun(A_obs, values[k])
    }
  }

  # Speed up if treat is the only variable by treating dataset as a single
  # observation; not for a shift curve, where the counterfactual treatment
  # differs across units
  if (is_null(shift_fun) && allv(names(model_data), treat) && all_the_same(by_id) &&
      !isFALSE(...get(".quick"))) {
    model_data <- ss(model_data, 1L)
    wts <- 1.0
    s <- 1L
    by_id <- by_id[1L]

    .fmean <- .no_mean
  }
  else {
    .fmean <- collapse::fmean
  }

  ni <- fnrow(model_data)
  ii <- seq_len(ni)

  vi <- seq_len(n)
  val_id <- rep(vi, each = ni)

  w_unit <- ss(wts, s)

  # The grid of every unit at every treatment value, with the rows ordered by
  # treatment value, then unit
  .data_grid <- function() {
    data_grid <- ss(model_data, rep.int(ii, n))
    data_grid[[treat]] <- {
      if (is_null(shift_fun)) values[val_id]
      else unlist(lapply(vi, .cf_at), use.names = FALSE)
    }
    data_grid
  }

  # A sample of up to 20 rows of the grid for checking the model type
  rows <- seq(1, ni * n, length.out = min(ni * n, 20L)) |>
    round() |>
    funique()

  rows_i <- (rows - 1L) %% ni + 1L
  rows_k <- (rows - 1L) %/% ni + 1L

  data_check <- ss(model_data, rows_i)
  data_check[[treat]] <- vapply(seq_along(rows), function(r) {
    .cf_at(rows_k[r])[rows_i[r]]
  }, numeric(1L))

  switch(.get_model_type(x, type = type, data_grid = data_check,
                         model_data = model_data, is_bayes = is_bayes, ...),
         "lm" = {
           linkinv <- .get_linkinv.lm(x)
           grad_fun <- .get_grad_fun.lm(x)
           pred_fun <- .get_pred_fun.lm(x)
         },
         "glm" = {
           linkinv <- .get_linkinv.glm(x)
           grad_fun <- .get_grad_fun.glm(x)
           pred_fun <- .get_pred_fun.glm(x, type = type)
         },
         {
           linkinv <- .get_linkinv.default(x)
           grad_fun <- .get_grad_fun.default(x)
           pred_fun <- .get_pred_fun.default(x, type = type)
         })

  # The categories of the outcome, for models that give one prediction per
  # category, found from the predictions for one unit; models whose
  # predictions come from the model matrix ("lm" and "glm" model types) give
  # one prediction per unit
  categories <- {
    if (is_null(pred_fun) || inherits(x, "stan4bartFit")) NULL
    else .get_predict(x, newdata = ss(data_check, 1L), type = type, ...) |>
      .attr("outcome")
  }

  if (!is_null(outcome)) {
    outcome <- process_outcome(outcome, categories)

    pred_fun <- .get_pred_fun.default(x, type = type, outcome = outcome)
    categories <- outcome
  }

  n_out <- max(length(categories), 1L)

  # Groups of the predictions over the grid, which are ordered by category,
  # then treatment value, then unit; the estimates are ordered by category,
  # then subgroup, then treatment value
  cross_id <- GRP(list(out_id = rep(seq_len(n_out), each = ni * n),
                       by_id = rep.int(by_id, n * n_out),
                       val_id = rep.int(val_id, n_out)),
                  sort = TRUE)

  wi <- rep.int(w_unit, n * n_out)

  if (!is_bayes) {
    # Aliased coefficients are dropped once, here, for every branch;
    # marginaleffects::get_vcov() drops them from the covariance matrix too
    beta0 <- marginaleffects::get_coef(x)
    aliased <- is.na(beta0)
    beta0 <- beta0[!aliased]

    # The influence of each unit on the coefficients must be in the order of
    # the coefficients, which can differ (e.g., MASS::polr() models, whose
    # thresholds come first in marginaleffects::get_coef() but last in
    # sandwich::estfun())
    infl <- .align_to_coef(infl, names(beta0))

    if (!is_null(cl_list[["infl_cl"]])) {
      cl_list[["infl_cl"]] <- lapply(cl_list[["infl_cl"]], .align_to_coef,
                                     coef_names = names(beta0))
    }
  }

  # Predictions from the model matrix and coefficients ("lm" and "glm" model
  # types) are computed one treatment value at a time, so that only one model
  # matrix the size of the data is held at once rather than one for the whole
  # grid
  fast <- !is_bayes && is_null(pred_fun)

  if (fast) {
    tt <- get_tt(x, model_data)

    # The variables of the model (the model frame) are evaluated on the whole
    # grid at once, as predict() would with the grid as new data, because a
    # variable can depend on other rows (e.g., `I(treat - mean(treat))` or
    # `rank(treat)`) and so would differ if evaluated one treatment value at
    # a time. The model matrix, which is computed row by row from the model
    # frame and is usually much larger, is then built for one treatment value
    # at a time from the rows of the model frame for that value.
    data_grid <- .data_grid()

    # Offsets (which model.matrix() leaves out) for each row of the grid, or 0
    # when the model has no offset
    off_grid <- .grid_offset(x, data_grid, model_data)

    # Missing values are kept and searched for rather than dropped with
    # na.omit(), which copies every column of the frame even when no row is
    # dropped; a missing value means a variable could not be computed for some
    # unit at some treatment value
    # BENCH: variant of the fast path
    #   base  = current code
    #   frame = xtx::design_frame() for the grid model frame, else as base
    #   dense = frame + dense matrix per value from as.matrix(design_matrix())
    #   perk  = frame + design_matrix() per value, no dense matrix:
    #           D %*% b and colSums(w * D, group = by_id)
    #   grid  = frame + one design_matrix() for the whole grid, no loop over
    #           values: D %*% b and colSums(w * D, group = by x value)
    .xv <- getOption("bench.xtx", "base")

    mf <- {
      if (.xv == "base") stats::model.frame(tt, data = data_grid, xlev = .model_xlev(x),
                                            na.action = stats::na.pass)
      else xtx::design_frame(tt, data = data_grid, xlev = .model_xlev(x),
                             na.action = stats::na.pass)
    }

    rm(data_grid)

    # Coefficient vector over every column of the model matrix (aliased ones
    # set to 0), for products with a design, which cannot drop columns
    .b_full <- function(b) {
      bf <- numeric(length(aliased))
      bf[!aliased] <- b
      bf
    }

    D_all <- if (.xv == "grid") xtx::design_matrix(tt, data = mf)

    if (anyNA(mf)) {
      if (is_null(shift_fun)) {
        arg::err("the variables in the model could not be computed for every unit at every treatment value")
      }
      else {
        arg::err("the variables in the model could not be computed for every unit at every shift, possibly because some shifted treatment values are outside the values the model allows; try a narrower {.arg shift}")
      }
    }

    .rows_at <- function(k) {
      (k - 1L) * ni + ii
    }

    .off_at <- function(k) {
      if (length(off_grid) == 1L) off_grid
      else off_grid[.rows_at(k)]
    }

    .mm_at <- function(k) {
      mm <- {
        if (.xv %in% c("base", "frame")) model.matrix(tt, data = mf[.rows_at(k), , drop = FALSE])
        else as.matrix(xtx::design_matrix(tt, data = mf[.rows_at(k), , drop = FALSE]))
      }

      # Subsetting copies the matrix, so only when needed
      if (any(aliased)) mm[, !aliased, drop = FALSE]
      else mm
    }

    # Coefficients of a refit model (e.g., in a bootstrap replicate) use the
    # original aliasing pattern so they match the columns of the model matrix;
    # a coefficient newly aliased in the refit is set to 0, as predict() does
    .refit_coef <- function(model) {
      b <- marginaleffects::get_coef(model)[!aliased]
      b[is.na(b)] <- 0
      b
    }

    # Predictions in the order of the grid and, if `grad = TRUE`, the gradient
    # of the weighted mean predictions in each subgroup and at each treatment
    # value with respect to the coefficients, in the order of `cross_id`
    # (subgroup, then treatment value). The gradient is computed as weighted
    # sums so that the rows of the model matrix are not multiplied in a copy.
    .fast_pass <- function(b, grad = FALSE) {
      if (.xv == "grid") {
        eta <- drop(D_all %*% .b_full(b)) + off_grid
        phat <- linkinv(eta)

        if (!grad) {
          return(list(phat = phat))
        }

        # Groups of the grid rows by subgroup, then treatment value (the order
        # of `cross_id`); by_id is 1..n_by
        g_bv <- (rep.int(as.integer(by_id), n) - 1L) * n + val_id
        w_by <- fsum(w_unit, g = by_id)

        gr <- xtx::colSums((rep.int(w_unit, n) * grad_fun(eta)) * D_all, group = g_bv)
        gr <- gr[, !aliased, drop = FALSE] / rep(w_by, each = n)
        dimnames(gr) <- NULL

        return(list(phat = phat, gr = gr))
      }

      phat <- vector("list", n)
      gr <- if (grad) vector("list", n)

      if (.xv == "perk") {
        bf <- .b_full(b)
        w_by <- fsum(w_unit, g = by_id)

        for (k in vi) {
          D <- xtx::design_matrix(tt, data = mf[.rows_at(k), , drop = FALSE])

          eta <- drop(D %*% bf) + .off_at(k)

          phat[[k]] <- linkinv(eta)

          if (grad) {
            gk <- xtx::colSums((w_unit * grad_fun(eta)) * D, group = as.integer(by_id))
            gr[[k]] <- gk[, !aliased, drop = FALSE] / w_by
          }
        }

        return(list(phat = unlist(phat, use.names = FALSE),
                    gr = if (grad) {
                      gr <- do.call("rbind", gr)
                      dimnames(gr) <- NULL
                      ss(gr, .value_major_to_by_major(n, fnrow(gr) / n))
                    }))
      }

      for (k in vi) {
        mm <- .mm_at(k)

        eta <- drop(mm %*% b) + .off_at(k)

        phat[[k]] <- linkinv(eta)

        if (grad) {
          gr[[k]] <- fsum(mm, g = by_id, w = w_unit * grad_fun(eta)) /
            fsum(w_unit, g = by_id)
        }
      }

      list(phat = unlist(phat, use.names = FALSE),
           gr = if (grad) {
             gr <- do.call("rbind", gr)
             ss(gr, .value_major_to_by_major(n, fnrow(gr) / n))
           })
    }

    est_fun <- function(model = NULL, b = NULL) {
      if (is_null(b)) {
        b <- .refit_coef(model)
      }

      .fast_pass(b)[["phat"]]
    }
  }
  else {
    # The Bayesian branch predicts one treatment value at a time (see
    # .posterior_means_at())
    data_grid <- if (!is_bayes) .data_grid()

    # Attributes of the predictions (e.g., the categories of the outcome) are
    # dropped so they do not carry over to the estimates
    est_fun <- function(model = NULL, b = NULL) {
      pred_fun(data_grid = data_grid, beta0 = b, model = model, ...) |>
        as.vector()
    }
  }

  out <- list(est = NULL, vcov = NULL, boot = NULL, draws = NULL,
              outcome = categories)

  if (is_bayes) {
    # Predictions are computed one treatment value at a time to limit the size
    # of the posterior draws held at once
    out_by_id <- GRP(list(out_id = rep(seq_len(n_out), each = ni),
                          by_id = rep.int(by_id, n_out)),
                     sort = TRUE)

    w_out <- rep.int(w_unit, n_out)

    # Each treatment value is predicted on its own, so the treatment values
    # run on the workers of a future plan when there is one. Each worker is
    # sent the counterfactual treatments of its unit; the model and the data
    # are shared by every unit.
    cf <- lapply(vi, .cf_at)

    draws <- par_lapply(cf, .posterior_means_at,
                        model = x, model_data = model_data, treat = treat,
                        type = type, outcome = outcome, g = out_by_id,
                        w = w_out, mean_fun = .fmean, ...,
                        seeds = parallel_streams(n),
                        packages = .worker_packages(x),
                        local = !.prepare_for_workers(x))

    out[["draws"]] <- draws |>
      do.call(what = "rbind") |>
      t() |>
      ss(j = .value_major_to_by_major(n, n_by * n_out))

    if (fnrow(out[["draws"]]) < 2L) {
      arg::err("at least two posterior draws are required")
    }

    if (anyNA(out[["draws"]])) {
      arg::err("the posterior draws of the predictions contain missing values")
    }

    out[["est"]] <- colMeans(out[["draws"]])
  }
  else if (identical(vcov_type, "none")) {
    out[["est"]] <- est_fun(x) |>
      .fmean(g = cross_id, w = wi)
  }
  else if (identical(vcov_type, "bootstrap")) {
    # The model is refit with its own weights times the bootstrap weights; the
    # target weights times the bootstrap weights are used to average the
    # predictions
    refit <- .make_boot_refit(x, data)

    if (fast && .xv == "grid") {
      # The design of the whole grid holds only the variables, so it is kept
      # as is and multiplied by each replicate's coefficients
      est_fun <- function(model = NULL, b = NULL) {
        if (is_null(b)) {
          b <- .refit_coef(model)
        }

        linkinv(drop(D_all %*% .b_full(b)) + off_grid)
      }
    }
    else if (fast) {
      # Predictions are needed in every replicate, so the model matrix is
      # stored rather than rebuilt. Columns that are identical at every
      # treatment value are stored once and the others once per treatment
      # value. Which columns are identical is found by comparing them rather
      # than from the formula, because a variable can depend on the treatment
      # without naming it, so the stored columns reproduce the model matrix at
      # each treatment value exactly.
      mm1 <- .mm_at(1L)

      tc <- rep.int(FALSE, fncol(mm1))

      for (k in vi[-1L]) {
        tc <- tc | .cols_differ(.mm_at(k), mm1)
      }

      mm_fixed <- mm1[, !tc, drop = FALSE]
      mm_treat <- lapply(vi, function(k) {
        (if (k == 1L) mm1 else .mm_at(k))[, tc, drop = FALSE]
      })

      rm(mm1)

      est_fun <- function(model = NULL, b = NULL) {
        if (is_null(b)) {
          b <- .refit_coef(model)
        }

        eta_fixed <- drop(mm_fixed %*% b[!tc])
        b_treat <- b[tc]

        lapply(vi, function(k) {
          linkinv(eta_fixed + drop(mm_treat[[k]] %*% b_treat) + .off_at(k))
        }) |>
          unlist(use.names = FALSE)
      }
    }

    bootfun <- function(data, w, ...) {
      x_boot <- withCallingHandlers(refit(w), warning = function(cnd) {
        if (grepl("non-integer", conditionMessage(cnd), fixed = TRUE)) {
          invokeRestart("muffleWarning")
        }
      })

      wi_boot <- {
        if (ni == 1L) alloc(1.0, n * n_out)
        else rep.int(ss(wts * w, s), n * n_out)
      }

      est_fun(x_boot) |>
        .fmean(g = cross_id, w = wi_boot)
    }

    if (is_null(fwb.args)) {
      fwb.args <- list()
    }

    arg::arg_list(fwb.args)

    if (identical(vcov, "boot")) {
      fwb.args[["wtype"]] <- "multinom"
    }

    if (!is_null(cl_list[["cluster"]])) {
      # Only one clustering variable is allowed with bootstrapping, which is
      # checked in process_vcov_and_cluster()
      fwb.args[["cluster"]] <- cl_list[["cluster"]][[1L]]
    }

    # fwb() draws the bootstrap weights before the replicates are computed
    # (all at once, or for each replicate from its own random number stream),
    # so the replicates are the same however many workers compute them;
    # `cl = "future"` has fwb() use the workers of the plan
    if (!utils::hasName(fwb.args, "cl") && use_future()) {
      fwb.args[["cl"]] <- "future"
    }

    out[["boot"]] <- c(list(data = process_model_data(x, data),
                            statistic = bootfun,
                            drop0 = FALSE),
                       fwb.args) |>
      .fwb()

    out[["est"]] <- stats::coef(out[["boot"]])
    out[["vcov"]] <- stats::vcov(out[["boot"]])
  }
  else if (identical(vcov_type, "unconditional")) {
    if (fast) {
      fp <- .fast_pass(beta0, grad = TRUE)
      phat <- fp[["phat"]]
      gr <- fp[["gr"]]
    }
    else {
      phat <- est_fun(x)

      gr <- .gradient(.mean_prediction, .x = beta0, model = x,
                      data_grid = data_grid, type = type, outcome = outcome,
                      g = cross_id, w = wi, mean_fun = .fmean, ...,
                      .packages = .worker_packages(x))
    }

    out[["est"]] <- .fmean(phat, g = cross_id, w = wi)

    # `infl` (the influence of each unit on the coefficients) was computed by
    # .coef_influence() in process_vcov_and_cluster()

    if (!inherits(x, "svyglm")) {
      # bread() is scaled by the number of units with nonzero model weights,
      # but `S` is averaged over every row of estfun(), including units with
      # zero model weights, so the scales are matched
      n_bread <- try(stats::nobs(x), silent = TRUE)

      if (!null_or_error(n_bread) && is_number(n_bread) &&
          n_bread > 0 && n_bread < fnrow(infl)) {
        infl <- infl * fnrow(infl) / n_bread

        if (!is_null(cl_list[["infl_cl"]])) {
          cl_list[["infl_cl"]] <- lapply(cl_list[["infl_cl"]], `*`, fnrow(infl) / n_bread)
        }
      }
    }

    S <- tcrossprod(infl, gr)

    if (ni > 1L) {
      # Influence of sampling the covariates on the weighted mean of the
      # predictions in subgroup b, scaled like the rows of `S`
      N <- fnrow(S)

      # `phat` is ordered by category, then treatment value, then unit, so its
      # columns as a matrix are the treatment values within each category; the
      # columns of `S` for subgroup g in category o are its n treatment values
      # (in the order of `cross_id`). Every unit contributes to every category.
      P <- matrix(phat, nrow = ni)

      b_split <- gsplit(ii, by_id)

      for (o in seq_len(n_out)) {
        for (g in seq_len(n_by)) {
          u <- b_split[[g]]
          b <- s[u]
          k <- ((o - 1L) * n_by + g - 1L) * n + vi

          S[b, k] <- S[b, k] +
            wts[b] * TRA(ss(P, u, (o - 1L) * n + vi), out[["est"]][k], "-") * N / sum(wts[b])
        }
      }
    }

    out[["vcov"]] <- {
      if (inherits(x, "svyglm")) .svyglm_vcov(x, S)
      else if (is_null(cl_list)) crossprod(S / fnrow(S))
      else {
        V <- Reduce("+", lapply(seq_along(cl_list[["cluster"]]), function(j) {
          # With the CR2 adjustment, each clustering term has its own adjusted
          # influence on the coefficients
          S_j <- {
            if (is_null(cl_list[["infl_cl"]])) S
            else S + tcrossprod(cl_list[["infl_cl"]][[j]] - infl, gr)
          }

          crossprod(fsum(S_j, cl_list[["cluster"]][[j]]) / fnrow(S)) * cl_list[["adj"]][j]
        }))

        # Multiway clustering can give negative eigenvalues
        if (length(cl_list[["cluster"]]) > 1L) .clip_psd(V)
        else V
      }
    }
  }
  else {
    if (fast) {
      fp <- .fast_pass(beta0, grad = TRUE)
      phat <- fp[["phat"]]
      gr <- fp[["gr"]]
    }
    else {
      phat <- est_fun(x)

      gr <- .gradient(.mean_prediction, .x = beta0, model = x,
                      data_grid = data_grid, type = type, outcome = outcome,
                      g = cross_id, w = wi, mean_fun = .fmean, ...,
                      .packages = .worker_packages(x))
    }

    out[["est"]] <- .fmean(phat, g = cross_id, w = wi)

    V <- marginaleffects::get_vcov(x, vcov = vcov)

    if (fncol(gr) != fnrow(V)) {
      arg::err("the supplied covariance matrix does not have the right dimensions. It should have dimension {fncol(gr)} by {fncol(gr)} but actually has dimension {fnrow(V)} by {fncol(V)}")
    }

    out[["vcov"]] <- quad_mult(gr, V)
  }

  out
}
