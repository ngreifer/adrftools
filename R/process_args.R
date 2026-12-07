process_by <- function(by, data) {
  if (is_null(by)) {
    return(list(by_grid = NULL,
                by_id = qG(alloc(1L, fnrow(data)))))
  }

  if (is.character(by)) {
    by <- reformulate(by)
  }
  else if (!rlang::is_formula(by)) {
    arg::err("{.arg by} must be a one-sided formula or character vector")
  }

  by_mf <- rlang::try_fetch({
    update(by, NULL ~ .) |>
      model.frame(data = data, na.action = stats::na.pass)
  }, error = function(e) e)

  if (inherits(by_mf, "error")) {
    arg::err(c("{.arg by} could not be evaluated.",
               x = conditionMessage(by_mf),
               i = "Variables named in {.arg by} must be in the dataset used to fit the model. If that dataset cannot be found, supply it to {.arg data}."))
  }

  attr(by_mf, "terms") <- NULL

  if (anyNA(by_mf)) {
    arg::err("the variables in {.arg by} cannot contain missing values among the units used to compute the effect curve")
  }

  by_grid <- funique(by_mf) |>
    roworderv()

  by_grid$.by_id <- seq_row(by_grid)

  by_mf <- by_mf |>
    ftransform(.merge_id = seq_row(by_mf)) |>
    merge(by_grid,
          by = seq_col(by_mf),
          all.x = TRUE, all.y = FALSE,
          sort = FALSE) |>
    roworderv(".merge_id")

  list(by_grid = by_grid[-fncol(by_grid)],
       by_id = qG(by_mf[[length(by_mf)]]))
}

process_subset <- function(index.sub, data, env = parent.frame(2L)) {

  if (is_null(index.sub)) {
    return(seq_row(data))
  }

  subset <- rlang::try_fetch(eval(index.sub, data, env),
                             error = function(e) e)

  if (inherits(subset, "error")) {
    arg::err(c("{.arg subset} could not be evaluated.",
               x = conditionMessage(subset),
               i = "Variables named in {.arg subset} must be in the dataset used to fit the model. If that dataset cannot be found, supply it to {.arg data}."))
  }

  if (!is.atomic(subset)) {
    arg::err("{.arg subset} must evaluate to an atomic vector")
  }

  if (is.logical(subset)) {
    if (length(subset) != fnrow(data)) {
      arg::err("when {.arg subset} is logical, it must have one value for each unit used to fit the model")
    }

    return(.check_subset_nonempty(which(subset)))
  }

  if (is.factor(subset)) {
    arg::err(c("{.arg subset} cannot be a factor.",
               i = "Supply a logical vector (e.g., {.code subset = group == \"a\"}), row numbers, or row names."))
  }

  if (is.numeric(subset)) {
    subset <- subset[!is.na(subset)]

    if (!all(check_if_zero(subset - round(subset)))) {
      arg::err("when {.arg subset} is numeric, it must contain whole numbers corresponding to row numbers")
    }

    if (any(subset > 0) && any(subset < 0)) {
      arg::err("{.arg subset} cannot contain both positive and negative row numbers")
    }

    if (any(abs(subset) > fnrow(data))) {
      arg::err("{.arg subset} contains row numbers larger than the number of units used to fit the model ({fnrow(data)})")
    }

    # Indexing the row numbers handles positive and negative indices alike
    s <- seq_row(data) %in% seq_row(data)[subset]
  }
  else if (is.character(subset)) {
    subset <- subset[!is.na(subset)]

    bad <- setdiff(subset, rownames(data))

    if (!is_null(bad)) {
      arg::err(c("When {.arg subset} is a character vector, it must contain row names of units used to fit the model.",
                 x = "{cli::qty(length(bad))}The value{?s} {.val {bad}} {?is/are} not {?a /}row name{?s}."))
    }

    s <- rownames(data) %in% subset
  }
  else {
    arg::err("{.arg subset} must be a logical vector, row numbers, or row names")
  }

  .check_subset_nonempty(which(s))
}

.check_subset_nonempty <- function(s) {
  if (is_null(s)) {
    arg::err("{.arg subset} must select at least one unit")
  }

  s
}

# Which blocks of estimates (subgroups, contrasts, or categories of the
# outcome) to keep, as a logical vector with one value per block (or TRUE when
# there is a single block). `index.sub` is the unevaluated `subset` argument,
# which refers to the variables in `by`, and `outcome` names categories of the
# outcome, which are stored in the column of `.by_grid` named by `.outcome`.
process_subset_by_grid <- function(index.sub, .by_grid = NULL, .contrast = NULL,
                                   outcome = NULL, .outcome = NULL) {
  n_blocks <- get_n_by(.contrast, .by_grid)

  subset <- alloc(TRUE, n_blocks)

  if (!is_null(index.sub)) {
    if (!is_null(.contrast)) {
      arg::err("{.arg subset} cannot be specified with {.fun curve_contrast}")
    }

    by_vars <- setdiff(names(.by_grid), .outcome)

    if (is_null(by_vars)) {
      arg::err("{.arg subset} cannot be specified when {.arg by} was not used in the original call to {.fun adrf} or {.fun shift_curve}")
    }

    vars_in_subset <- get_varnames(index.sub)

    if (!all(vars_in_subset %in% by_vars)) {
      arg::err("all variables named in {.arg subset} must be present in the original {.arg by} argument supplied to {.fun adrf} or {.fun shift_curve}")
    }

    subset <- eval(index.sub, ss(.by_grid, j = by_vars))

    if (!is.atomic(subset) || !is.logical(subset)) {
      arg::err("{.arg subset} must evaluate to a logical vector")
    }

    if (length(subset) == 1L) {
      subset <- rep.int(subset, n_blocks)
    }
    else if (length(subset) != n_blocks) {
      arg::err("{.arg subset} must evaluate to a single value or one value for each subgroup")
    }

    subset[is.na(subset)] <- FALSE

    if (!any(subset)) {
      arg::err("{.arg subset} must identify a real subset of units")
    }
  }

  if (!is_null(outcome)) {
    if (is_null(.outcome)) {
      arg::err("{.arg outcome} can only be specified when the model gives a separate prediction for each category of the outcome")
    }

    outcome_col <- .by_grid[[.outcome]]

    outcome <- process_outcome(outcome, levels(outcome_col))

    subset <- subset & outcome_col %in% outcome

    if (!any(subset)) {
      arg::err("{.arg subset} and {.arg outcome} must together identify at least one subgroup")
    }
  }

  if (n_blocks == 1L) {
    return(TRUE)
  }

  subset
}

# Checks that `outcome` names categories of the outcome among `categories` and
# returns them in the order of `categories`
process_outcome <- function(outcome, categories) {
  if (is_null(categories)) {
    arg::err("{.arg outcome} can only be specified when the model gives a separate prediction for each category of the outcome")
  }

  if (is.factor(outcome)) {
    outcome <- as.character(outcome)
  }

  arg::arg_character(outcome)

  bad <- setdiff(outcome, categories)

  if (!is_null(bad)) {
    arg::err(c("{.arg outcome} must contain only categories of the outcome.",
               x = "{cli::qty(length(bad))}The value{?s} {.val {bad}} {?is/are} not {?a /}categor{?y/ies}.",
               i = "The categories are {.val {categories}}."))
  }

  categories[categories %in% outcome]
}

process_range <- function(range = .95, n, treat_var, w = NULL, strict = FALSE) {
  arg::arg_numeric(range)
  arg::arg_length(range, 1:2)


  arg::arg_count(n)
  arg::arg_between(n, c(2L, 1000L))

  if (length(range) > 1L) {
    range <- sort(range)

    if (range[1L] == range[2L]) {
      arg::err("the two values in {.arg range} must differ")
    }

    range_t <- .range(treat_var)

    if (strict) {
      if (any(range < range_t[1L]) || any(range > range_t[2L])) {
        r <- format(range_t, digits = 4L, drop0trailing = TRUE)
        arg::err("no values in {.arg range} can be outside the range of observed treatment values ({r[1L]} to {r[2L]})")
      }
    }
    else {
      range_diff <- range_t[2L] - range_t[1L]

      if (any(range < range_t[1L] - .1 * range_diff) ||
          any(range > range_t[2L] + .1 * range_diff)) {
        arg::err("some values in {.arg range} are outside the range of observed treatment values")
      }
    }
  }
  else if (range == 1) {
    range <- .range(treat_var)
  }
  else if (range > 0 && range < 1) {
    range <- .quantile(treat_var, probs = c(1 - range, 1 + range) / 2,
                       w = w)
  }
  else {
    arg::err("if {.arg range} is a single number, it must be a quantile (i.e., between 0 and 1)")
  }

  if (!(range[2L] > range[1L])) {
    arg::err("the treatment values in the range requested by {.arg range} are all equal, so an effect curve cannot be computed")
  }

  seq(range[1L], range[2L], length.out = n)
}

# Arguments of shift_curve() supplied to adrf(), or of adrf() supplied to
# shift_curve(), which would otherwise be passed through `...` and give
# confusing errors or be ignored
.check_misplaced_args <- function(dots_names, fun) {
  if (fun == "adrf") {
    bad <- intersect(c("shift", "shift_fun"), dots_names)

    if (!is_null(bad)) {
      arg::err("{.arg {bad}} can only be used with {.fun shift_curve}, which estimates the mean outcome when each unit's treatment is shifted from its observed value")
    }
  }
  else if (anyv(dots_names, "range")) {
    arg::err("{.arg range} cannot be used with {.fun shift_curve}; supply the range of shifts to {.arg shift}")
  }
}

# Processes the `shift_fun` argument of shift_curve(): a string naming a
# built-in shift or a function of the observed treatment values and a single
# shift value. `label` is how the shift is described in printed output.
process_shift_fun <- function(shift_fun, label = NULL) {
  if (is.function(shift_fun)) {
    # args() gives the formals of primitive functions too (or NULL, in which
    # case the function is checked only when it is called)
    fmls <- names(formals(args(shift_fun)))

    if (!is_null(args(shift_fun)) && length(fmls) < 2L && !anyv(fmls, "...")) {
      arg::err("when {.arg shift_fun} is a function, it must take two arguments: the observed treatment values and a single shift value")
    }

    return(list(fun = shift_fun, type = "custom",
                label = label %or% "custom"))
  }

  if (!rlang::is_string(shift_fun)) {
    arg::err("{.arg shift_fun} must be {.val additive}, {.val multiplicative}, or a function")
  }

  type <- arg::match_arg(shift_fun, c("additive", "multiplicative"))

  fun <- switch(type,
                additive = function(a, delta) a + delta,
                multiplicative = function(a, delta) a * (1 + delta))

  list(fun = fun, type = type, label = type)
}

# Processes the `shift` argument of shift_curve() and checks the shift
# function on the observed treatment values, `A.list`, which hold the treatment
# values of the units in `subset` in each imputed dataset (or in the single
# dataset), with their target weights in `w.list`. Returns the information
# stored in the `.shift` attribute of a shift curve, plus the grid of shifts in
# `values`.
process_shift <- function(shift, shift_fun, n, A.list, w.list, treat) {
  arg::arg_count(n)
  arg::arg_between(n, c(2L, 1000L))

  type <- shift_fun[["type"]]
  fun <- shift_fun[["fun"]]

  A <- unlist(A.list, use.names = FALSE)

  if (type == "multiplicative" && fmin(A) < 0) {
    arg::err("{.code shift_fun = \"multiplicative\"} requires the treatment to be nonnegative")
  }

  sd_A <- .w_sd(A, w = unlist(w.list, use.names = FALSE))

  if (is_null(shift)) {
    if (type != "additive") {
      arg::err("{.arg shift} must be supplied when {.arg shift_fun} is not {.val additive}")
    }

    shift <- .5
  }

  arg::arg_numeric(shift)
  arg::arg_length(shift, 1:2)

  if (!all(is.finite(shift))) {
    arg::err("{.arg shift} must contain finite values")
  }

  sd_units <- NULL

  if (length(shift) == 1L) {
    arg::arg_gt(shift, 0)

    bounds <- c(-shift, shift)

    if (type == "additive") {
      if (!is.finite(sd_A) || !(sd_A > 0)) {
        arg::err("the treatment does not vary, so {.arg shift} cannot be in standard deviations of the treatment; supply the bounds of the shift as two numbers")
      }

      sd_units <- bounds
      bounds <- bounds * sd_A
    }
  }
  else {
    bounds <- sort(shift)

    if (bounds[1L] == bounds[2L]) {
      arg::err("the two values in {.arg shift} must differ")
    }
  }

  if (type == "multiplicative" && bounds[1L] < -1) {
    arg::err("with {.code shift_fun = \"multiplicative\"}, {.arg shift} cannot be below -1, which would make the treatment negative")
  }

  values <- seq(bounds[1L], bounds[2L], length.out = n)

  # A shift of 0 computed from the bounds can differ from 0 by rounding error
  values[abs(values) < sqrt(.Machine$double.eps) * diff(bounds)] <- 0

  # The shift function must give a finite treatment value for every unit at
  # every shift
  for (A_i in A.list) {
    for (v in values) {
      a_new <- rlang::try_fetch(fun(A_i, v), error = function(e) e)

      if (inherits(a_new, "error")) {
        arg::err(c("{.arg shift_fun} produced an error:",
                   "!" = conditionMessage(a_new)))
      }

      if (!is.numeric(a_new) || length(a_new) != length(A_i) || !is_null(dim(a_new))) {
        arg::err("{.arg shift_fun} must return a numeric vector with one value for each value of the treatment")
      }

      if (!all(is.finite(a_new))) {
        arg::err("{.arg shift_fun} produced non-finite treatment values for some units at some values of {.arg shift}")
      }
    }
  }

  # Whether a shift of 0 leaves every unit's treatment unchanged, which is
  # required for ade()
  identity0 <- all_apply(A.list, function(A_i) {
    a0 <- rlang::try_fetch(fun(A_i, 0), error = function(e) NULL)

    is.numeric(a0) && length(a0) == length(A_i) &&
      all(abs(a0 - A_i) <= sqrt(.Machine$double.eps) * pmax(1, abs(A_i)))
  })

  list(values = values,
       fun = fun,
       type = type,
       label = shift_fun[["label"]],
       treat = treat,
       sd = sd_A,
       sd_units = sd_units,
       identity0 = identity0)
}

# The local polynomial used to interpolate between grid points cannot
# extrapolate reliably beyond the grid (just past its ends, the estimates are
# `NA`), so values outside the grid give an error. Values outside it by at most
# 0.1% of its width (e.g., an end point typed as printed, after rounding) are
# moved to the nearest end.
.snap_to_grid <- function(x, v, arg_name, shift = FALSE) {
  r <- .range(v)
  leeway <- .001 * (r[2L] - r[1L])

  if (any(x < r[1L] - leeway | x > r[2L] + leeway, na.rm = TRUE)) {
    rf <- format(r, digits = 10L, drop0trailing = TRUE)

    if (shift) {
      arg::err(c("All values of {.arg {arg_name}} must be within the range of shifts at which the shift curve was computed ({rf[1L]} to {rf[2L]}).",
                 i = "To estimate the shift curve outside this range, supply a wider range to {.arg shift} in the call to {.fun shift_curve}."))
    }

    arg::err(c("All values of {.arg {arg_name}} must be within the range of treatment values at which the effect curve was computed ({rf[1L]} to {rf[2L]}).",
               i = "To estimate the effect curve outside this range, supply a wider range to {.arg range} in the call to {.fun adrf}."))
  }

  squish(x, lo = r[1L], hi = r[2L])
}

check_reference <- function(reference, values, strict = TRUE, shift = FALSE) {
  arg::arg_number(reference)

  range_t <- .range(values)

  range_diff <- range_t[2L] - range_t[1L]

  if (strict) {
    return(.snap_to_grid(reference, values, "reference", shift = shift))
  }
  else {
    if (any(reference < range_t[1L] - .1 * range_diff) ||
        any(reference > range_t[2L] + .1 * range_diff)) {
      arg::wrn("{.arg reference} is outside the range of observed treatment values supplied to {.fun adrf}")
    }
  }

  reference
}

process_eps <- function(eps, values) {
  arg::arg_number(eps)
  arg::arg_gt(eps, 0)

  eps * diff1(frange(values)) / 4
}

process_treat <- function(treat, data) {
  arg::arg_string(treat)

  # The effect curve is a function whose first argument is named after the
  # treatment, so the treatment cannot share a name with its other argument or
  # with the objects it uses internally
  reserved <- c("subset", rlang::fn_fmls_names(.make_fun))

  if (anyv(reserved, treat)) {
    arg::err("the treatment cannot be named {.val {treat}}; rename it before fitting the model")
  }

  if (!anyv(names(data), treat)) {
    arg::err(c("{.arg treat} must be the name of a variable in the original dataset.",
               "*" = "Supplied value: {.val {treat}}",
               "*" = "Available names: {.or {.val {names(data)}}}"))
  }

  treat_var <- data[[treat]]

  if (!is.numeric(treat_var) || !is_null(dim(treat_var))) {
    arg::err("{.arg treat} must be the name of a numeric variable in the original dataset")
  }

  treat_var
}

process_wts <- function(wts, model, data = NULL) {
  if (is_null(wts)) {
    if (endsWith(class(model)[1L], "_weightit") &&
        utils::hasName(model.frame(model), "(s.weights)")) {
      wts <- "(s.weights)"
    }
    else {
      wts <- inherits(model, "svyglm")
    }
  }
  else if (!rlang::is_string(wts) && !rlang::is_bool(wts) && !is.numeric(wts)) {
    arg::err("{.arg wts} must be {.val {list(NULL)}}, {.val {TRUE}}, {.val {FALSE}}, a numeric vector, or a string containing the name of the variable containing weights in the original dataset")
  }

  if (isTRUE(wts)) {
    # insight::get_weights() returns NULL for svyglm models fit to replicate-weight
    # designs; prior.weights holds the (normalized) sampling weights for every svyglm
    wts <- {
      if (inherits(model, "svyglm")) model[["prior.weights"]]
      else insight::get_weights(model)
    } %or% FALSE
  }

  if (rlang::is_string(wts)) {
    if (wts %in% c("(weights)", "(s.weights)") && !is_null(model[["model"]]) &&
        utils::hasName(model[["model"]], wts)) {
      data <- model[["model"]]
    }
    else if (is_null(data)) {
      data <- rlang::try_fetch(insight::get_data(model, verbose = FALSE),
                               error = function(e) NULL)
    }

    if (!is.data.frame(data)) {
      arg::err("no dataset could be found to extract the weights named in {.arg wts}. Please supply a dataset to {.arg data}")
    }

    if (!utils::hasName(data, wts)) {
      arg::err("when supplied as a string, {.arg wts} must be the name of the variable in the original dataset")
    }

    wts <- data[[wts]]

    if (!is.numeric(wts)) {
      arg::err("when supplied as a string, {.arg wts} must be the name of a numeric variable")
    }

    return(.check_wts(as.vector(wts)))
  }

  # The rows of the evaluation data are the units used in the fit, including
  # any with zero model weights, which insight::n_obs() leaves out
  n <- {
    if (is.data.frame(data)) fnrow(data)
    else insight::n_obs(model)
  }

  if (is_null(n)) {
    if (is_null(data)) {
      data <- rlang::try_fetch(insight::get_data(model, verbose = FALSE),
                               error = function(e) NULL)

      if (!is.data.frame(data)) {
        arg::err("no dataset could be found to process the weights supplied to {.arg wts}. Please supply a dataset to {.arg data}")
      }
    }
    else {
      arg::arg_data.frame(data)
    }

    n <- fnrow(data)
  }

  if (isFALSE(wts)) {
    return(alloc(1.0, n))
  }

  if (length(wts) != n) {
    arg::err("when supplied as a numeric vector, {.arg wts} must have as many values as the number of observations in the original model")
  }

  .check_wts(as.vector(wts))
}

.check_wts <- function(wts) {
  if (!all(is.finite(wts))) {
    arg::err("{.arg wts} cannot contain missing or non-finite values")
  }

  if (any(wts < 0)) {
    arg::err("{.arg wts} cannot contain negative values")
  }

  if (sum(wts) <= 0) {
    arg::err("at least one value of {.arg wts} must be positive")
  }

  wts
}

# Target weights for each model: one model, or the models fit to each imputed
# dataset. Numeric weights for multiply imputed data may have one value per row
# of the stacked imputed datasets or one value per row of each imputed dataset.
process_wts_list <- function(wts, models, eval_data.list) {
  m <- length(models)

  # The design-based variance of svyglm models linearizes the estimates over
  # the population the design represents, so the target weights must be the
  # design weights
  if (!is_null(wts) && !isTRUE(wts) && inherits(models[[1L]], "svyglm")) {
    arg::err("{.arg wts} cannot be supplied with {.cls svyglm} models, for which the survey weights are always used")
  }

  if (m == 1L) {
    return(list(process_wts(wts, models[[1L]], eval_data.list[[1L]])))
  }

  if (!is.numeric(wts)) {
    return(lapply(seq_len(m), function(.i) {
      process_wts(wts, models[[.i]], eval_data.list[[.i]])
    }))
  }

  ns <- vapply(eval_data.list, fnrow, integer(1L))

  if (length(wts) == sum(ns)) {
    return(as.vector(wts) |>
             split(rep.int(seq_len(m), ns)) |>
             unname())
  }

  if (!all_the_same(ns)) {
    arg::err("when {.arg wts} is supplied as a numeric vector with multiply imputed data, it must have length equal to the sum of the number of observations across all imputed datasets, or the imputed datasets must have the same number of observations")
  }

  if (length(wts) != ns[1L]) {
    arg::err("when {.arg wts} is supplied as a numeric vector with multiply imputed data, it must have length equal to the sum of the number of observations across all imputed datasets or to the number of observations in each imputed dataset")
  }

  rep.int(list(as.vector(wts)), m)
}

# `null` is a numeric null value to be tested on the transformed scale, named
# `null_arg` in messages, and `check_draws` is whether the bootstrap or
# posterior draws will be transformed (they are not for percentile intervals).
# A transformation requested explicitly that cannot be applied to every value
# it will be applied to gives an error, as does a null value outside its
# domain; the link function of the outcome model (`transform = TRUE`) is
# replaced by the identity with a warning instead, since the user did not
# choose it.
process_transform <- function(transform, x = NULL, .est = NULL, null = NULL,
                              null_arg = "null", check_draws = TRUE) {
  if (inherits(x, "effect_curve")) {
    if (!.is_pure_adrf(x)) {
      transform <- FALSE
    }
  }
  else if (!identical(get_curve_type(x), "ADRF") ||
           !is_null(.attr(x, ".contrast")) ||
           !is_null(.attr(x, ".reference"))) {
    transform <- FALSE
  }

  if (isFALSE(transform)) {
    .family <- stats::quasi("identity")
  }
  else if (isTRUE(transform)) {
    .family <- .attr(x, ".family") %or% stats::quasi("identity")
  }
  else if (inherits(transform, c("family", "link-glm")) &&
           all(c("linkfun", "linkinv", "mu.eta") %in% names(transform))) {
    .family <- transform
  }
  else if (is.function(transform) && !is_null(.known_transform(transform))) {
    .family <- .known_transform(transform)
  }
  else {
    arg::err("{.arg transform} must be {.val {TRUE}}, {.val {FALSE}}, a family, a link object (e.g., from {.fun make.link}), or one of {.fun log}, {.fun sqrt}, {.fun exp}, {.fun qlogis}, or {.fun qnorm}")
  }

  if (!is_null(.est) && !.is_identity_family(.family)) {
    .family <- .check_transform_values(.family, x, .est, null, null_arg,
                                       check_draws, explicit = !isTRUE(transform))
  }

  linkfun <- .family$linkfun
  mu.eta <- .family$mu.eta

  list(transform = linkfun,
       inv_transform = .family$linkinv,
       d_transform = function(mu) 1 / mu.eta(linkfun(mu)),
       d_inv_transform = mu.eta)
}

.is_identity_family <- function(.family) {
  identical(.family[["link"]] %or% .family[["name"]], "identity")
}

# Checks that the transformation can be applied to and reversed for the null
# value, the estimates, and, when they will be transformed, the bootstrap or
# posterior draws, which between grid points can fall outside the domain of
# the transformation. Returns the family to use.
.check_transform_values <- function(.family, x, .est, null, null_arg,
                                    check_draws, explicit) {
  null <- null[!is.na(null)]

  if (!is_null(null) && !.transform_is_valid(.family, null)) {
    arg::err(c("The null value supplied to {.arg {null_arg}} ({null}) is outside the domain of the transformation, so it cannot be tested on the transformed scale.",
               i = "Set {.code transform = FALSE} to perform the test on the original scale."))
  }

  draws <- {
    if (check_draws) .attr(x, ".boot")[["t"]] %or% .attr(x, ".draws")
  }

  what <- {
    if (!.transform_is_valid(.family, .est)) "estimates"
    else if (!is_null(draws) && !.transform_is_valid(.family, draws)) {
      if (is_null(.attr(x, ".boot"))) "posterior draws"
      else "bootstrap estimates"
    }
  }

  if (is_null(what)) {
    return(.family)
  }

  if (explicit) {
    arg::err(c("The transformation supplied to {.arg transform} cannot be applied to all of the {what}, some of which are outside its domain.",
               i = "Supply a different transformation or set {.code transform = FALSE}{if (what != \"estimates\") \", or use percentile intervals where available\" else \"\"}."))
  }

  arg::wrn("some of the {what} are outside the domain of the link function of the outcome model, so they are not transformed. Set {.code transform = FALSE} to silence this warning")

  stats::quasi("identity")
}

# Families for the transformations that can be supplied as functions; each has
# a closed-form inverse and derivative
.known_transform <- function(transform) {
  if (identical(transform, log)) {
    stats::quasi("log")
  }
  else if (identical(transform, sqrt)) {
    stats::quasi("sqrt")
  }
  else if (identical(transform, qlogis)) {
    stats::quasi("logit")
  }
  else if (identical(transform, qnorm)) {
    stats::quasi("probit")
  }
  else if (identical(transform, exp)) {
    list(linkfun = exp,
         linkinv = log,
         mu.eta = function(eta) 1 / eta)
  }
}

.transform_is_valid <- function(.family, .est) {
  if (!all(is.finite(.est))) {
    return(FALSE)
  }

  .t_est <- rlang::try_fetch(suppressWarnings(.family$linkfun(.est)),
                             error = function(e) NULL)

  if (is_null(.t_est) || length(.t_est) != length(.est) ||
      !all(is.finite(.t_est))) {
    return(FALSE)
  }

  .back <- rlang::try_fetch(suppressWarnings(.family$linkinv(.t_est)),
                            error = function(e) NULL)

  if (is_null(.back) || length(.back) != length(.est) ||
      !all(is.finite(.back))) {
    return(FALSE)
  }

  # Tolerance relative to the scale of the estimates
  tol <- sqrt(.Machine$double.eps) * max(abs(.est), .Machine$double.eps)

  all(abs(.back - .est) <= tol)
}

process_conf_level <- function(conf_level = .95) {
  arg::arg_number(conf_level)
  arg::arg_between(conf_level, c(0, 1), inclusive = c(TRUE, FALSE))

  conf_level
}

process_ci.type <- function(ci.type, .vcov_type, simultaneous = NULL) {
  if (.vcov_type == "none") {
    return(NULL)
  }

  if (.vcov_type == "posterior") {
    ci.type <- arg::match_arg(ci.type, c("perc", "wald"),
                              .context = "with Bayesian models,")

    return(ci.type)
  }

  if (.vcov_type != "bootstrap") {
    return("wald")
  }

  arg::arg_string(ci.type)

  if (isTRUE(simultaneous)) {
    ci.type <- arg::match_arg(ci.type, c("perc", "wald"),
                              .context = "when {.code simultaneous = TRUE},")
  }

  ci.type
}

process_simultaneous <- function(simultaneous, .est) {
  if (length(.est) <= 1) {
    return(FALSE)
  }

  arg::arg_flag(simultaneous)

  simultaneous
}

process_null <- function(null = NULL, x = NULL) {
  if (!is_null(null)) {
    if (length(null) == 1L && allNA(null)) {
      return(NA_real_)
    }

    arg::arg_number(null)
    return(null)
  }

  if (inherits(x, "effect_curve")) {
    null <- if (.is_pure_adrf(x)) NA_real_ else 0
  }
  else if (identical(get_curve_type(x), "ADRF") &&
           is_null(.attr(x, ".contrast")) &&
           is_null(.attr(x, ".reference"))) {
    null <- NA_real_
  }
  else {
    null <- 0
  }

  null
}

check_proj <- function(x, proj = NULL) {
  if (!is_null(proj)) {
    arg::arg_is(proj, "curve_projection")

    if (any_apply(c(".values", ".treat", ".vcov_type", ".curve_type", ".response",
                    ".by_grid", ".contrast", ".reference", ".family", ".df", ".shift"),
                  function(a) !identical(.attr(x, a), .attr(proj, a)))) {
      arg::err("{.arg proj} must be the output of {.fun curve_projection} applied to the {.cls effect_curve} object")
    }
  }
}

check_effect_curve <- function(x, amef_ok = TRUE, reference_ok = TRUE,
                               contrast_ok = TRUE, projection_ok = TRUE,
                               nm = rlang::caller_arg(x)) {

  arg::arg_is(x, "effect_curve")

  if (!amef_ok && inherits(x, "amef_curve")) {
    arg::err("{.arg {nm}} cannot be an {.cls amef_curve} object")
  }

  if (!reference_ok && inherits(x, "reference_curve")) {
    arg::err("{.arg {nm}} cannot be a {.cls reference_curve} object")
  }

  if (!contrast_ok && inherits(x, "contrast_curve")) {
    arg::err("{.arg {nm}} cannot be a {.cls contrast_curve} object")
  }

  if (!projection_ok && inherits(x, "curve_projection")) {
    arg::err("{.arg {nm}} cannot be a {.cls curve_projection} object")
  }
}

# Processes the `integrate` argument of summary.effect_curve() and
# curve_projection()
process_integrate <- function(integrate, x) {
  integrate <- arg::match_arg(integrate, c("uniform", "empirical"))

  if (integrate == "empirical") {
    if (!is_null(.attr(x, ".shift"))) {
      arg::err("{.code integrate = \"empirical\"} cannot be used with a shift curve, because the shift has no distribution to weight by")
    }

    if (is_null(.attr(x, ".treat_density"))) {
      arg::err(c("{.code integrate = \"empirical\"} requires the distribution of the treatment, which is not stored in this effect curve.",
                 i = "It is stored by {.fun adrf} in versions of {.pkg adrftools} after 0.1.0, but not by {.fun as_adrf}; rerun {.fun adrf} to use it."))
    }
  }

  integrate
}
