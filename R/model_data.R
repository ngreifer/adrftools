process_model_data <- function(model, data = NULL) {
  if (utils::hasName(model, "survey.design")) {
    vars <- insight::find_predictors(model, effects = "fixed", component = "all",
                                     flatten = TRUE, verbose = FALSE)

    dat <- insight::get_data(model, verbose = FALSE,
                             source = "mf")

    # For designs that cannot drop rows (e.g., calibrated and PPS designs),
    # this includes the units the fit dropped for missing values
    na_act <- model[["na.action"]]

    if (!is_null(na_act) &&
        fnrow(dat) == nrow(stats::model.matrix(model)) + length(na_act)) {
      dat <- ss(dat, -na_act)
    }

    return(ss(dat, j = intersect(vars, colnames(dat))))
  }

  dat <- rlang::try_fetch(insight::get_predictors(model, verbose = FALSE),
                          error = function(e) NULL)

  recovered <- !is_null(dat)

  if (recovered && .data_matches_model(model, dat)) {
    return(dat)
  }

  if (is_null(data)) {
    # insight looks for the dataset in the environment of the formula, which
    # does not hold it when the formula was created elsewhere (e.g., passed to
    # the fitting function as a variable)
    n_fit <- rlang::try_fetch(nrow(stats::model.frame(model)),
                              error = function(e) NULL)

    if (!is_null(n_fit) && is.numeric(n_fit)) {
      for (cand in .call_data_candidates(model)) {
        cand <- .align_to_model_rows(model, cand, n_fit)

        if (!is_null(cand) && .data_matches_model(model, cand)) {
          return(cand)
        }
      }
    }

    if (recovered) {
      arg::err(c("The dataset used to fit the model could not be recovered.",
                 i = "Only the model frame was found, and it contains transformed variables (e.g., from {.fun poly}) rather than the original ones. This can happen when the model is fit inside a function or its formula was created in another environment.",
                 i = "Supply the original dataset to {.arg data}."))
    }

    if (insight::is_model_supported(model)) {
      arg::err("{.fun insight::get_predictors} could not extract the dataset used to fit the model. Please supply the dataset to {.arg data}")
    }
    else {
      arg::err("because the fitted model is not supported by {.pkg insight}, {.arg data} must be supplied")
    }
  }

  arg::arg_data.frame(data)

  # Restrict the supplied dataset to the rows used in the fit (e.g., when the
  # model dropped rows with missing values)
  n_fit <- rlang::try_fetch(nrow(stats::model.frame(model)),
                            error = function(e) NULL)

  if (!is_null(n_fit) && is.numeric(n_fit) && fnrow(data) != n_fit) {
    aligned <- .align_to_model_rows(model, data, n_fit)

    if (is_null(aligned)) {
      arg::err("the dataset supplied to {.arg data} has {fnrow(data)} rows, but the model was fit to {n_fit}, and the rows used could not be matched by row name")
    }

    data <- aligned
  }

  data
}

# The original dataset, with all of its variables, for the rows used in the fit.
# It is used to evaluate `subset`, `by`, `wts`, and `cluster`, which may refer
# to variables that are not in the model. Candidates are the survey design's
# variables, the user-supplied `data`, and the `data` argument of the model
# call; each must reproduce the model frame. Falls back to `model_data` (the
# predictors) when none does.
process_eval_data <- function(model, model_data, data = NULL) {
  candidates <- c(
    list(if (utils::hasName(model, "survey.design")) model[["survey.design"]][["variables"]],
         data),
    .call_data_candidates(model)
  )

  for (cand in candidates) {
    if (!is.data.frame(cand)) {
      next
    }

    cand <- .align_to_model_rows(model, cand, fnrow(model_data))

    if (!is_null(cand) && .data_matches_model(model, cand)) {
      return(cand)
    }
  }

  model_data
}

# Candidates for the dataset the model was fit to, nearest first: the `data`
# argument of the model's call evaluated in the environment of its formula, the
# dataset stored in the fit (e.g., `data` in glm() and fastglm::fastglm()
# fits), and, when the `data` argument is a name, the object of that name in
# the frames of the calls that led to adrf(), so that a dataset created inside
# a function is found when adrf() is called from that function. The first is
# where insight looks; the others cover a formula created in another
# environment (e.g., passed to the fitting function as a variable). Frames of
# adrftools's own functions are skipped, and nothing is evaluated in the
# calling frames, only looked up by name. Each candidate must still be checked
# against the model frame with .data_matches_model().
.call_data_candidates <- function(model) {
  out <- list()

  model_call <- rlang::try_fetch(stats::getCall(model),
                                 error = function(e) NULL)
  call_data <- if (!is_null(model_call)) model_call[["data"]]

  if (!is_null(call_data)) {
    env <- rlang::try_fetch(environment(stats::formula(model)),
                            error = function(e) NULL)

    if (!is.environment(env)) {
      env <- globalenv()
    }

    out <- c(out, list(rlang::try_fetch(eval(call_data, envir = env),
                                        error = function(e) NULL)))
  }

  stored <- rlang::try_fetch(model[["data"]], error = function(e) NULL)
  out <- c(out, list(stored))

  if (is.name(call_data)) {
    nm <- as.character(call_data)
    ns <- topenv(environment(.call_data_candidates))

    for (fr in rev(sys.frames())) {
      if (identical(topenv(fr), ns)) {
        next
      }

      out <- c(out, list(get0(nm, envir = fr, inherits = FALSE)))
    }
  }

  Filter(is.data.frame, out)
}

# Restricts `data` to the rows used in the model fit, matched by row name, when
# it has more rows than were used (e.g., because of missing values or `subset`)
.align_to_model_rows <- function(model, data, n) {
  if (fnrow(data) == n) {
    return(data)
  }

  mf <- rlang::try_fetch(stats::model.frame(model), error = function(e) NULL)

  # nrow() rather than fnrow(), which counts the columns of a matrix response
  # (e.g., cbind(successes, failures)) as rows
  if (is_null(mf) || nrow(mf) != n) {
    return(NULL)
  }

  idx <- match(rownames(mf), rownames(data))

  if (anyNA(idx)) {
    return(NULL)
  }

  # The original row names are kept so that `subset` can refer to them
  out <- ss(data, idx)
  attr(out, "row.names") <- rownames(data)[idx]

  out
}

# Adds variables used in the model's offsets that are missing from `model_data`
# (e.g., from an `offset` argument rather than an offset() term), taking them
# from `eval_data`
add_offset_vars <- function(model, model_data, eval_data) {
  off_vars <- rlang::try_fetch(insight::find_offset(model),
                               error = function(e) NULL)

  if (is_null(off_vars) || !is.character(off_vars)) {
    return(model_data)
  }

  off_vars <- setdiff(intersect(off_vars, names(eval_data)), names(model_data))

  if (is_null(off_vars)) {
    return(model_data)
  }

  cbind(model_data, ss(eval_data, j = off_vars))
}

# Checks whether evaluating the model's terms on `data` reproduces the model
# frame. When insight cannot find the original dataset, it falls back to the
# model frame, where a term like poly(x, 2) is stored as its basis; using that
# basis as `x` gives silently wrong counterfactual predictions. Returns TRUE
# when the check cannot be performed.
.data_matches_model <- function(model, data) {
  mf <- rlang::try_fetch(stats::model.frame(model), error = function(e) NULL)

  if (is_null(mf) || !is.data.frame(mf)) {
    return(TRUE)
  }

  # The candidates are restricted to the rows used in the fit, so a different
  # number of rows means a different dataset (e.g., an object with the same
  # name as the model's `data` found in the environment of its formula)
  if (nrow(mf) != fnrow(data)) {
    return(FALSE)
  }

  tt <- rlang::try_fetch(stats::terms(mf) |> stats::delete.response(),
                         error = function(e) NULL)

  if (is_null(tt)) {
    return(TRUE)
  }

  rebuilt <- rlang::try_fetch({
    stats::model.frame(tt, data = data, na.action = stats::na.pass)
  }, error = function(e) NULL)

  if (is_null(rebuilt)) {
    return(FALSE)
  }

  for (nm in intersect(names(rebuilt), names(mf))) {
    a <- mf[[nm]]
    b <- rebuilt[[nm]]

    same <- {
      if (is.numeric(a) && is.numeric(b))
        isTRUE(all.equal(unname(as.matrix(a)), unname(as.matrix(b)),
                         check.attributes = FALSE))
      else identical(as.character(unlist(a)), as.character(unlist(b)))
    }

    if (!same) {
      return(FALSE)
    }
  }

  TRUE
}

process_model_data_mi <- function(model, data = NULL) {
  data_list <- get_data_mids(model)

  if (anyv(vlengths(data_list), 0L)) {
    if (is_null(data)) {
      arg::err("the dataset used to fit the model could not be extracted. Please supply the dataset to {.arg data}")
    }

    arg::arg_is(data, "mids")

    m <- data[["m"]]

    if (!is_number(m) || m != length(model[["analyses"]])) {
      arg::err("the {.cls mids} object supplied to {.arg data} must have the same number of imputed datasets as models fit in {.arg x}")
    }

    rlang::check_installed("mice")

    data_list[] <- mice::complete(data, action = "all")
  }

  rowbind(data_list, idcol = ".imp")
}

# All variables in each imputed dataset, stacked, for evaluating `subset`, `by`,
# and `cluster`; falls back to the stacked predictors when they cannot be
# recovered with the same rows and the same values of the predictors
process_eval_data_mi <- function(model, model_data, data = NULL) {
  data_list <- {
    if (inherits(data, "mids")) mice::complete(data, action = "all")
    else get_data_mids(model, all_vars = TRUE)
  }

  if (!is.list(data_list) || anyv(vlengths(data_list), 0L)) {
    return(model_data)
  }

  dat <- rlang::try_fetch(rowbind(data_list, idcol = ".imp"),
                          error = function(e) NULL)

  if (is_null(dat) || fnrow(dat) != fnrow(model_data) ||
      !all(names(model_data) %in% names(dat))) {
    return(model_data)
  }

  for (v in setdiff(names(model_data), ".imp")) {
    if (!isTRUE(all.equal(dat[[v]], model_data[[v]], check.attributes = FALSE))) {
      return(model_data)
    }
  }

  dat
}

get_data_mids <- function(x, imp = NULL, all_vars = FALSE) {
  m <- length(x[["analyses"]])

  if (is_null(imp)) {
    imp <- seq_len(m)
  }

  data_list <- make_list(m)

  for (.i in imp) {
    xi <- x[["analyses"]][[.i]]

    vars <- insight::find_predictors(xi, effects = "fixed", component = "all",
                                     flatten = TRUE, verbose = FALSE)

    if (is.data.frame(xi[["data"]])) {
      dat <- xi[["data"]]

      data_list[[.i]] <- {
        if (all_vars) dat
        else ss(dat, j = intersect(vars, names(dat)))
      }
    }
    else {
      dat <- rlang::try_fetch({
        l <- {
          if (is.environment(xi[["data"]])) xi[["data"]]
          else insight::find_formula(xi)$conditional |>
            environment()
        } |>
          as.list()

        l_vars <- l[intersect(vars, names(l))]

        if (all_vars) {
          # Keep every variable with as many values as the predictors
          n <- length(l_vars[[1L]])
          l_vars <- Filter(function(v) is.atomic(v) && length(v) == n, l)
        }

        list2DF(l_vars)
      }, error = function(e) NULL)

      if (!is_null(dat)) {
        data_list[[.i]] <- dat
      }
    }
  }

  if (length(imp) == 1L) {
    return(data_list[[imp]])
  }

  data_list
}

process_family <- function(model, type = "response") {
  if (type %!in% c("response", "probs")) {
    .family <- stats::quasi("identity")
  }
  else if (inherits(model, "bart")) {
    .family <- {
      if (is_null(model[["sigma"]])) stats::binomial("probit")
      else stats::gaussian()
    }
  }
  else {
    .family <- rlang::try_fetch(insight::get_family(model),
                                error = function(e) NULL)

    if (!inherits(.family, "family")) {
      .family <- stats::quasi("identity")
    }
  }

  .clean_family(.family)
}

# Keeps only the link of a family, rebuilding the link functions from its name
# when they are missing; the identity link is used when they cannot be found
.clean_family <- function(.family) {
  # Some families (e.g., from bartisan) store only the name of the link;
  # rebuild the link functions from it when possible
  if (!all(c("linkfun", "linkinv", "mu.eta") %in% names(.family))) {
    link_obj <- rlang::try_fetch(stats::make.link(.family[["link"]]),
                                 error = function(e) NULL)

    if (inherits(link_obj, "link-glm")) {
      .family[c("linkfun", "linkinv", "mu.eta")] <- link_obj[c("linkfun", "linkinv", "mu.eta")]
    }
    else {
      .family <- stats::quasi("identity")
    }
  }

  .family[setdiff(names(.family), c("link", "linkfun", "linkinv", "mu.eta"))] <- NULL

  .family
}

process_response <- function(model) {
  insight::find_formula(model, verbose = FALSE)$conditional |>
    rlang::f_lhs() |>
    deparse1()
}

# The levels of the factor and character predictors used to fit the model, so
# that model.matrix() keeps the columns of levels absent from a subset of the
# data (as it already does for factors)
.model_xlev <- function(model) {
  xlev <- rlang::try_fetch(model[["xlevels"]], error = function(e) NULL)

  if (is.list(xlev)) xlev
  else NULL
}

get_tt <- function(model, model_data = NULL) {
  tt <- terms(model) |>
    delete.response()

  if (is_null(.attr(tt, "dataClasses"))) {
    tt <- model.frame(tt, data = model_data) |>
      terms()
  }

  tt
}

.is_bayesian <- function(x, data = NULL) {
  if (insight::is_model_supported(x)) {
    return(insight::is_bayesian_model(x))
  }

  if (inherits(x, c("bart", "stan4bartFit", "bartisan_fit"))) {
    return(TRUE)
  }

  if (is_null(data)) {
    data <- insight::get_data(x, verbose = FALSE)
  }

  p <- rlang::try_fetch({
    marginaleffects::get_predict(x, newdata = ss(data, seq_len(min(fnrow(data), 2L))))
  }, error = function(e) NULL)

  !is_null(.attr(p, "posterior_draws"))
}
