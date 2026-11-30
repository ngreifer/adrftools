data("nhanes3lead", package = "adrftools")

# Average counterfactual predictions computed directly with predict(), used as
# an independent check on adrf() point estimates
manual_adrf <- function(fit, data, treat, values, w = NULL, type = "response") {
  if (is.null(w)) {
    w <- rep(1, nrow(data))
  }

  vapply(values, function(v) {
    data[[treat]] <- v
    stats::weighted.mean(stats::predict(fit, newdata = data, type = type), w)
  }, numeric(1L))
}

# Unconditional (Hansen et al.) variance computed by hand for a linear model:
# influence function of the coefficients plus the sampling term for the
# covariate distribution. With `type = "HC2"` (what adrf() uses), each unit's
# influence on the coefficients is divided by sqrt(1 - h); with "HC1", it is
# multiplied by sqrt(n / (n - p)).
manual_uncond_vcov_lm <- function(fit, data, treat, values, type = "HC2") {
  N <- nrow(data)
  IFb <- sandwich::estfun(fit) %*% sandwich::bread(fit)

  if (type == "HC2") {
    IFb <- IFb / sqrt(1 - stats::hatvalues(fit))
  }
  else if (type == "HC1") {
    IFb <- IFb * sqrt(N / (N - length(stats::coef(fit))))
  }

  tt <- stats::delete.response(stats::terms(fit))

  pieces <- lapply(values, function(v) {
    data[[treat]] <- v
    X <- stats::model.matrix(tt, data = data)
    p <- drop(X %*% stats::coef(fit))
    list(g = colMeans(X), p = p)
  })

  G <- do.call("rbind", lapply(pieces, `[[`, "g"))
  P <- do.call("cbind", lapply(pieces, `[[`, "p"))

  IF <- tcrossprod(IFb, G) + sweep(P, 2L, colMeans(P))

  crossprod(IF) / N^2
}

# The same for a shift curve: each unit's treatment is shifted by each value of
# `shifts` (an additive shift), so the sampling term involves the treatment as
# well as the covariates
manual_uncond_shift_vcov_lm <- function(fit, data, treat, shifts) {
  N <- nrow(data)
  IFb <- sandwich::estfun(fit) %*% sandwich::bread(fit) /
    sqrt(1 - stats::hatvalues(fit))

  tt <- stats::delete.response(stats::terms(fit))

  pieces <- lapply(shifts, function(v) {
    nd <- data
    nd[[treat]] <- data[[treat]] + v
    X <- stats::model.matrix(tt, stats::model.frame(tt, nd))
    list(g = colMeans(X), p = drop(X %*% stats::coef(fit)))
  })

  G <- do.call("rbind", lapply(pieces, `[[`, "g"))
  P <- do.call("cbind", lapply(pieces, `[[`, "p"))

  IF <- tcrossprod(IFb, G) + sweep(P, 2L, colMeans(P))

  crossprod(IF) / N^2
}

get_est <- function(x) unname(attr(x, ".est", exact = TRUE))
get_vcov <- function(x) unname(attr(x, ".vcov", exact = TRUE))
get_values <- function(x) attr(x, ".values", exact = TRUE)
get_se <- function(x) sqrt(diag(get_vcov(x)))

# Layers of a plot() result: the curve, and the confidence band
plot_data <- function(p) ggplot2::layer_data(p, 1L)
ribbon_data <- function(p) {
  geoms <- vapply(p$layers, function(l) class(l$geom)[1L], character(1L))
  ggplot2::layer_data(p, which(geoms == "GeomRibbon"))
}

# Runs `make()` with internal functions of the package replaced. Each argument
# in `...` is named for a function and is a function of the original that
# returns its replacement, e.g., `.gradient = counter$wrap` or
# `.analytic_gradient = no_shortcut`.
run_mocked <- function(make, ...) {
  wraps <- list(...)
  ns <- asNamespace("adrftools")

  # The originals are fetched before any binding is replaced, since a wrapper
  # that fetched its original lazily would get itself
  originals <- lapply(names(wraps), get, envir = ns)
  mocks <- Map(function(wrap, orig) wrap(orig), wraps, originals)
  names(mocks) <- names(wraps)

  do.call(testthat::local_mocked_bindings,
          c(mocks, list(.package = "adrftools", .env = environment())))

  make()
}

# A replacement that counts the calls to the original, read with `count()`
call_counter <- function() {
  n <- 0L

  list(wrap = function(orig) {
    force(orig)

    function(...) {
      n <<- n + 1L
      orig(...)
    }
  },
  count = function() n)
}

# A replacement that turns off one of the shortcuts in R/fast_paths.R
# (.analytic_gradient() or .posterior_means_glm()), so the original
# computation runs
no_shortcut <- function(orig) {
  function(...) NULL
}

# Calls the method of the internal generic `.generic` for `.x`. The methods of
# internal generics are not registered, so UseMethod() finds them only when
# the generic is called from inside the namespace, not from a test. The
# arguments start with a dot so that arguments in `...` (e.g., `g`) are not
# partially matched to them.
call_method <- function(.generic, .x, ...) {
  ns <- asNamespace("adrftools")

  for (cl in c(class(.x), "default")) {
    m <- get0(paste0(.generic, ".", cl), envir = ns, inherits = FALSE)

    if (!is.null(m)) {
      return(m(.x, ...))
    }
  }

  stop("no method")
}

# A replacement that records what the original returns, read with `values()`.
# For an internal generic, name it in `generic` so its methods are found (see
# call_method()).
call_recorder <- function(generic = NULL) {
  vals <- list()

  list(wrap = function(orig) {
    if (!is.null(generic)) {
      orig <- function(x, ...) call_method(generic, x, ...)
    }

    force(orig)

    function(...) {
      out <- orig(...)
      vals <<- c(vals, list(out))
      out
    }
  },
  values = function() vals)
}
