# Returns a function that refits `x` with bootstrap weights `w` (one per unit
# used in the fit). The model is refit through its own call, on the rows used in
# the original fit, so that missing values, `subset`, and the environment the
# model was fit in do not matter. The model's own weights are multiplied by the
# bootstrap weights. For models fit with a weightit object, the weights are
# re-estimated in each replicate by refitting the weighting model with its
# sampling weights multiplied by the bootstrap weights, as WeightIt does.
.make_boot_refit <- function(x, data = NULL) {
  fit_data <- rlang::try_fetch(insight::get_data(x, verbose = FALSE),
                               error = function(e) NULL)

  if (is_null(fit_data) || !is.data.frame(fit_data) ||
      !.data_matches_model(x, fit_data)) {
    if (is_null(data)) {
      arg::err("the dataset used to fit the model could not be recovered for bootstrapping. Supply it to {.arg data}")
    }

    arg::arg_data.frame(data)
    fit_data <- data
  }

  model_call <- stats::getCall(x)

  if (is_null(model_call)) {
    arg::err("bootstrapping requires a model object that stores the call used to fit it")
  }

  genv <- environment(stats::formula(x)) %or% globalenv()

  fn <- rlang::try_fetch(eval(model_call[[1L]], envir = genv),
                         error = function(e) NULL)

  if (is.function(fn)) {
    model_call <- match.call(fn, model_call)
  }

  if (utils::hasName(as.list(model_call), "formula")) {
    model_call$formula <- stats::formula(x)
  }

  model_call$data <- quote(.adrftools_data)
  model_call$subset <- NULL

  weightit <- x[["weightit"]]

  if (!is_null(weightit)) {
    wcall <- weightit[["call"]]

    # weightit() stores its calling environment only for top-level calls
    wenv <- weightit[["env"]] %or% environment(weightit[["formula"]]) %or% globalenv()

    if (is_null(wcall) || !is.environment(wenv)) {
      arg::err("bootstrapping cannot be used because the {.cls weightit} object supplied to the model cannot be re-estimated")
    }

    sw <- weightit[["s.weights"]] %or% 1

    model_call$weightit <- quote(.adrftools_weightit)
    model_call$vcov <- "none"

    wglobals <- .call_globals(wcall, wenv)
    mglobals <- .call_globals(model_call, genv)

    return(function(w) {
      wcall$s.weights <- sw * w

      weightit_boot <- wglobals |>
        list2env(parent = wenv) |>
        eval(expr = wcall) |>
        suppressWarnings() |>
        suppressMessages()

      c(mglobals,
        list(.adrftools_data = fit_data,
             .adrftools_weightit = weightit_boot)) |>
        list2env(parent = genv) |>
        .eval_with_formula_env(expr = model_call)
    })
  }

  v <- rlang::try_fetch(stats::weights(x), error = function(e) NULL)

  if (is_null(v) || !is.numeric(v)) {
    v <- 1
  }
  else if (!is_null(x[["na.action"]]) &&
           length(v) == fnrow(fit_data) + length(x[["na.action"]])) {
    # With na.action = na.exclude, weights() pads the dropped rows with NAs
    v <- v[-x[["na.action"]]]
  }

  # Weights are passed as a column of the data so that model.frame() finds them
  model_call$weights <- quote(.adrftools_w)

  mglobals <- .call_globals(model_call, genv)

  function(w) {
    fit_data$.adrftools_w <- v * w

    c(mglobals, list(.adrftools_data = fit_data)) |>
      list2env(parent = genv) |>
      .eval_with_formula_env(expr = model_call)
  }
}

# fwb::fwb() called with the arguments in `args`. With `cl = "future"`, fwb()
# gives the same replicates as without, but future.apply moves the random
# number stream of the session on by a step that a sequential run does not
# (with `wtype = "multinom"`, the default for `vcov = "boot"`), so whatever is
# drawn next, such as the replicates of the next bootstrap, would depend on the
# plan. The stream is then put back where a sequential run leaves it by
# running fwb() again sequentially from the same starting point with a
# statistic that does nothing, which draws the same weights and nothing else.
.fwb <- function(args) {
  if (!identical(args[["cl"]], "future")) {
    return(do.call(fwb::fwb, args))
  }

  seeded <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  restore <- restore_stream()

  out <- do.call(fwb::fwb, args)

  if (seeded) {
    restore()

    args[["statistic"]] <- function(data, w, ...) 0
    args[["cl"]] <- NULL
    args[["verbose"]] <- FALSE

    do.call(fwb::fwb, args)
  }

  out
}

# The objects a call refers to that a new R session would not have: those
# found in the global environment or in a package attached to the search path
# rather than only loaded, such as the fitting function and a dataset named in
# the call. The refit in a bootstrap replicate runs on the workers of a future
# plan when there is one, and in a separate R session (e.g., with
# `plan(multisession)`) neither the user's global objects nor their attached
# packages are there; evaluating the call where these objects are found makes
# the refit the same wherever it runs. Objects found in other environments
# (e.g., the frame of the function in which the model was fit, or a package
# namespace) travel to the workers with the environment.
.call_globals <- function(expr, env) {
  out <- list()

  for (nm in unique(all.names(expr))) {
    e <- env
    global <- FALSE

    while (!identical(e, emptyenv()) && !identical(e, baseenv())) {
      global <- global || identical(e, globalenv())

      if (exists(nm, envir = e, inherits = FALSE)) {
        if (global) {
          out[[nm]] <- get(nm, envir = e, inherits = FALSE)
        }

        break
      }

      e <- parent.env(e)
    }
  }

  out
}

# Evaluates a model call in `env` with the formula in the call (if any) given
# `env` as its environment, so that variables and functions in the formula
# that are not in the data (e.g., `ns()` after `library(splines)`) are found
# among the objects collected by .call_globals() and then where they were
# found when the model was fit, since `env` encloses that environment.
.eval_with_formula_env <- function(env, expr) {
  if (inherits(expr$formula, "formula")) {
    environment(expr$formula) <- env
  }

  eval(expr, env)
}
