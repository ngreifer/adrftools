# Model matrices from *XtX* ----------------------------------------------------
#
# For models whose predictions come from the model matrix ("lm" and "glm" model
# types), .adrf_fit_one() needs, at each treatment value of the grid, the
# linear predictor X_k b and the weighted means of the rows of X_k by subgroup.
# Without *XtX*, the model frame is evaluated on the whole grid (every unit at
# every treatment value) and a dense model matrix is built for each treatment
# value. With *XtX* (in Suggests), one design of the units is built and, for
# each treatment value, only the variables of the model frame that depend on
# the treatment are replaced (within() on the design); the products with the
# design are computed from the factor codes and numeric variables without
# forming the dense matrix, and the interactions of the treatment with the
# other variables are never formed.
#
# The original computation evaluates the variables of the model on the whole
# grid at once, as predict() would with the grid as new data, because a
# variable can depend on other rows (e.g., `I(treat - mean(treat))` or
# `rank(treat)`). The values used here are computed one treatment value at a
# time, so they are used only when the variables that depend on the treatment
# are computed row by row, which is checked: evaluated on several treatment
# values at once, they must equal their values at each treatment value on its
# own. The design is also checked against model.matrix() on a sample of rows
# at three treatment values. A model that fails either check takes the
# original path, which costs time but not correctness.
#
# options(adrftools.xtx = FALSE) turns the *XtX* path off (for tests and
# comparisons).

.use_xtx <- function() {
  !isFALSE(getOption("adrftools.xtx")) &&
    requireNamespace("XtX", quietly = TRUE)
}

# A function returning the design at the k-th treatment value, with the
# offset of each unit (or 0) in its attribute "offset", or NULL when
# *XtX* is not used or the checks fail. `tt` are the terms of the model (no
# response), `model_data` the units, `cf_at(k)` the counterfactual treatment of
# every unit at the k-th grid value, and `single` whether that treatment is the
# same for every unit (an ADRF rather than a shift curve).
.xtx_designs <- function(x, tt, model_data, treat, n, cf_at, single,
                         design = NULL) {
  if (!.use_xtx()) {
    return(NULL)
  }

  rlang::try_fetch(suppressWarnings({
    .xtx_designs_impl(x, tt, model_data = model_data, treat = treat, n = n,
                      cf_at = cf_at, single = single, design = design)
  }), error = function(e) NULL)
}

.xtx_designs_impl <- function(x, tt, model_data, treat, n, cf_at, single,
                              design = NULL) {
  # Offsets that do not depend on the treatment are the same at every
  # treatment value, so they are computed once, from the units; an offset
  # that depends on the treatment takes the original path
  call_off <- rlang::try_fetch(stats::getCall(x)[["offset"]],
                               error = function(e) NULL)
  off_terms <- as.list(.attr(tt, "variables"))[-1L][.attr(tt, "offset")]

  if (any(vapply(c(off_terms, list(call_off)), function(e) {
    treat %in% all.vars(e)
  }, logical(1L)))) {
    return(NULL)
  }

  off <- {
    if (is_null(.attr(tt, "offset")) && is_null(call_off)) 0
    else .grid_offset(x, model_data, model_data)
  }

  if (!is.numeric(off) || !(length(off) %in% c(1L, fnrow(model_data))) ||
      anyNA(off)) {
    return(NULL)
  }

  xlev <- .model_xlev(x)

  # A model-specific design (see .xtx_lp_proposal()) is checked by its caller
  # against the model's own predictions rather than against model.matrix(),
  # and its own terms name its variables
  D0 <- {
    if (is_null(design)) XtX::design_matrix(tt, data = model_data, xlev = xlev)
    else design(tt, model_data, xlev)
  }

  if (!inherits(D0, "xtx_matrix") || nrow(D0) != fnrow(model_data)) {
    return(NULL)
  }

  # The terms of the model name the variables of a model-specific design
  # with the parameters of its model frame (`predvars`); the terms of the
  # design are used only when they do not
  if (!is_null(design)) {
    .frame_names <- function(tt) {
      vapply(as.list(.attr(tt, "variables"))[-1L], function(e) {
        paste(deparse(e, width.cutoff = 500L), collapse = " ")
      }, character(1L))
    }

    if (is_null(tt) || !all(.frame_names(tt) %in% names(D0[["vars"]]))) {
      tt <- stats::delete.response(stats::terms(D0))
    }
  }

  vars <- as.list(.attr(tt, "variables"))[-1L]
  pv <- .attr(tt, "predvars")
  pv <- if (is_null(pv)) vars else as.list(pv)[-1L]

  if (length(pv) != length(vars)) {
    return(NULL)
  }

  frame_names <- vapply(vars, function(e) {
    paste(deparse(e, width.cutoff = 500L), collapse = " ")
  }, character(1L))

  dvars <- D0[["vars"]]

  if (!is.list(dvars) || !all(frame_names %in% names(dvars))) {
    return(NULL)
  }

  dep <- which(vapply(pv, function(e) treat %in% all.vars(e), logical(1L)))

  env <- environment(tt) %or% globalenv()

  # A variable that depends only on the treatment, for an ADRF, is computed
  # once per treatment value (a single row); otherwise for every unit
  only_treat <- vapply(pv[dep], function(e) all(all.vars(e) %in% treat),
                       logical(1L))

  .eval_at <- function(i, a, rows = NULL) {
    e <- pv[[dep[i]]]

    if (single && only_treat[i] && is_null(rows)) {
      return(eval(e, stats::setNames(list(a), treat), env))
    }

    nd <- if (is_null(rows)) model_data else ss(model_data, rows)
    nd[[treat]] <- a

    eval(e, nd, env)
  }

  .as_value <- function(val, old) {
    if (is.factor(old)) {
      val <- factor(as.character(val), levels = levels(old))
      class(val) <- class(old)

      if (anyNA(val)) {
        stop("a value of a factor is not among its levels")
      }
    }
    else if (is.numeric(val) || is.logical(val)) {
      if (is.matrix(val)) {
        storage.mode(val) <- "double"
      }
      else {
        val <- as.double(val)
      }
    }
    else {
      stop("unsupported variable")
    }

    if (anyNA(val)) {
      stop("the variables in the model could not be computed")
    }

    val
  }

  .values_at <- function(k) {
    a <- if (single) cf_at(k)[1L] else cf_at(k)

    out <- lapply(seq_along(dep), function(i) {
      .as_value(.eval_at(i, a), dvars[[frame_names[dep[i]]]])
    })

    stats::setNames(out, frame_names[dep])
  }

  design_at <- {
    if (length(dep) == 0L) function(k) D0
    else function(k) .xtx_replace(D0, .values_at(k))
  }

  chk <- funique(c(1L, (n + 1L) %/% 2L, n))
  ni <- fnrow(model_data)

  # The variables that depend on the treatment must be computed row by row:
  # evaluated on the grid rows of several treatment values at once, they
  # equal their values at each treatment value on its own
  .same <- function(a, b) {
    a <- as.matrix(if (is.factor(a)) as.integer(a) else a)
    b <- as.matrix(if (is.factor(b)) as.integer(b) else b)

    identical(dim(a), dim(b)) && !anyNA(a) && !anyNA(b) &&
      max(abs(a - b)) <= 1e-12 * max(abs(b), 1)
  }

  for (i in seq_along(dep)) {
    if (single && only_treat[i]) {
      # Each grid value on its own and all of them at once
      a_all <- vapply(seq_len(n), function(k) cf_at(k)[1L], numeric(1L))
      v_all <- as.matrix(.eval_at(i, a_all, rows = rep.int(1L, n)))
      v_one <- lapply(seq_len(n), function(k) as.matrix(.eval_at(i, a_all[k])))

      if (!.same(v_all, do.call("rbind", v_one))) {
        return(NULL)
      }
    }
    else {
      rows <- rep.int(seq_len(ni), length(chk))
      a_all <- unlist(lapply(chk, cf_at), use.names = FALSE)
      v_all <- as.matrix(.eval_at(i, a_all, rows = rows))
      v_one <- lapply(chk, function(k) {
        as.matrix(.eval_at(i, cf_at(k), rows = seq_len(ni)))
      })

      if (!.same(v_all, do.call("rbind", v_one))) {
        return(NULL)
      }
    }
  }

  # The design must reproduce model.matrix() on a sample of rows
  probe <- funique(round(seq(1, ni, length.out = min(ni, 20L))))

  for (k in if (is_null(design)) chk) {
    nd <- ss(model_data, probe)
    nd[[treat]] <- cf_at(k)[probe]

    mf <- stats::model.frame(tt, data = nd, xlev = xlev,
                             na.action = stats::na.pass)
    ref <- stats::model.matrix(tt, data = mf)

    Dk <- as.matrix(design_at(k)[probe, , drop = FALSE])

    if (!identical(dim(ref), dim(Dk)) ||
        !identical(colnames(ref), colnames(Dk)) ||
        !.same(unname(Dk), unname(ref))) {
      return(NULL)
    }
  }

  attr(design_at, "offset") <- off
  attr(design_at, "base") <- D0
  # Built when first needed (the bootstrap and the point estimates), since
  # it evaluates the variables at every treatment value
  eta_all <- NULL
  eta_built <- FALSE

  attr(design_at, "eta_all") <- function() {
    if (!eta_built) {
      eta_all <<- rlang::try_fetch(suppressWarnings({
        .xtx_eta_all(D0, tt, dep = dep, frame_names = frame_names,
                     dvars = dvars, n = n, values_at = .values_at,
                     design_at = design_at)
      }), error = function(e) NULL)
      eta_built <<- TRUE
    }

    eta_all
  }

  design_at
}

# The design `D` with the variables of its model frame named in `vals`
# replaced by their values (XtX's within() method for designs: a variable of
# the model frame assigned a new value is replaced, and the products with the
# design use the new values without forming the dense matrix)
.xtx_replace <- function(D, vals) {
  within(D, list2env(vals, environment()))
}

# A function of the coefficients `b` returning the linear predictors at every
# treatment value (an ni x n matrix, without offsets) from 1 + J products with
# designs rather than n, or NULL when it does not apply. A column of the model
# matrix is the product of one column of each variable of its term, so when
# no term has two variables that depend on the treatment, and those variables
# are numeric, the linear predictor is linear in their values:
# X_k b = X_0 b + sum_j v_kj (X_j b - X_0 b), with X_0 the design with every
# such variable set to 0, X_j the design with the j-th of their J columns set
# to 1 (the others 0), and v_kj the value of that column at the k-th treatment
# value. This is the linear predictor used for the predictions in each
# bootstrap replicate. It is checked against the products with the designs
# at three treatment values for coefficients that are not special.
.xtx_eta_all <- function(D0, tt, dep, frame_names, dvars, n, values_at,
                         design_at) {
  if (length(dep) == 0L) {
    return(NULL)
  }

  fac <- .attr(tt, "factors")

  if (!is.matrix(fac) || !all(frame_names[dep] %in% rownames(fac)) ||
      any(colSums(fac[frame_names[dep], , drop = FALSE] > 0) > 1)) {
    return(NULL)
  }

  old <- dvars[frame_names[dep]]

  numeric_var <- function(v) is.numeric(v) && !is.factor(v)

  if (!all(vapply(old, numeric_var, logical(1L)))) {
    return(NULL)
  }

  ncols <- vapply(old, function(v) if (is.matrix(v)) ncol(v) else 1L,
                  integer(1L))

  .zero <- function(v) {
    if (is.matrix(v)) matrix(0, 1L, ncol(v)) else 0
  }

  zeros <- lapply(old, .zero)

  D_zero <- .xtx_replace(D0, zeros)

  D_unit <- unlist(lapply(seq_along(old), function(i) {
    lapply(seq_len(ncols[i]), function(j) {
      vals <- zeros
      vals[[i]][j] <- 1
      .xtx_replace(D0, vals)
    })
  }), recursive = FALSE)

  # The values of the J columns at each treatment value, one row (the same
  # for every unit) or one row per unit
  V <- lapply(seq_len(n), function(k) {
    do.call("cbind", lapply(values_at(k), as.matrix))
  })

  eta_all <- function(b) {
    e0 <- drop(D_zero %*% b)
    E <- vapply(D_unit, function(D) drop(D %*% b), numeric(length(e0))) - e0
    E <- matrix(E, ncol = length(D_unit))

    out <- vapply(V, function(v) {
      if (nrow(v) == 1L) e0 + drop(E %*% t(v))
      else e0 + rowSums(E * v)
    }, numeric(length(e0)))

    matrix(out, nrow = length(e0))
  }

  b <- 1 + .check_directions(ncol(D0))[, 1L]
  chk <- unique(c(1L, (n + 1L) %/% 2L, n))
  eta <- eta_all(b)[, chk, drop = FALSE]
  ref <- vapply(chk, function(k) drop(design_at(k) %*% b),
                numeric(nrow(eta))) |>
    matrix(nrow = nrow(eta))

  if (!identical(dim(ref), dim(eta)) ||
      max(abs(ref - eta)) > 1e-10 * max(abs(ref), 1)) {
    return(NULL)
  }

  eta_all
}
