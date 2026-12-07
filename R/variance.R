process_vcov_and_cluster <- function(vcov, model, cluster = NULL, is_bayes = FALSE,
                                     data = NULL) {
  if (is_null(vcov) || isFALSE(vcov) || identical(vcov, "none")) {
    if (!is_null(cluster)) {
      .v <- if (is_null(vcov)) list(NULL) else vcov

      arg::wrn("{.arg cluster} is ignored when {.code vcov = {.val {(.v)}}}")
    }

    return(list(vcov = "none"))
  }

  if (is_bayes) {
    if (identical(vcov, "unconditional")) {
      vcov <- "posterior"
    }
    else {
      builtin_vcovs <- c("none", "posterior")

      vcov <- arg::match_arg(vcov, builtin_vcovs, .context = "with Bayesian models,")

      if (vcov == "none") {
        return(Recall(vcov = "none", model = model, cluster = cluster,
                      is_bayes = is_bayes, data = data))
      }
    }

    if (!is_null(cluster)) {
      arg::wrn("{.arg cluster} is ignored with Bayesian models")
    }

    return(list(vcov = vcov))
  }

  builtin_vcovs <- c("none", "unconditional", "conditional", "boot", "fwb")

  if (rlang::is_string(vcov)) {
    p <- pmatch(vcov, builtin_vcovs, nomatch = 0L)

    if (p != 0L) {
      if (builtin_vcovs[p] == "none") {
        return(Recall(vcov = "none", model = model, cluster = cluster,
                      is_bayes = is_bayes, data = data))
      }

      if (builtin_vcovs[p] %in% c("boot", "fwb")) {
        if (inherits(model, "svyglm")) {
          arg::err(c("Bootstrapping cannot be used with {.cls svyglm} models because resampling units ignores the survey design.",
                     i = "Use {.code vcov = \"unconditional\"}, which uses the survey design, or fit the model to a replicate-weight design."))
        }

        rlang::check_installed("fwb (>= 1.0.0)")

        if (!is_null(cluster)) {
          cl <- process_cluster(cluster, model, data)

          if (length(cl[["cluster"]]) > 1L) {
            arg::err(c("Only one clustering variable can be supplied to {.arg cluster} with {.code vcov = {.val {builtin_vcovs[p]}}}.",
                       i = "For multiway clustering, use {.code vcov = \"unconditional\"} with {.arg cluster}, or supply a multiway cluster bootstrap covariance matrix of the model coefficients (e.g., {.code vcov = fwb::vcovFWB(fit, cluster = ~a + b)}), which uses Wald inference."))
          }

          return(c(list(vcov = builtin_vcovs[p]),
                   cl))
        }

        return(list(vcov = builtin_vcovs[p]))
      }

      if (builtin_vcovs[p] == "unconditional") {
        if (inherits(model, "svyglm") && !is_null(cluster)) {
          arg::wrn("{.arg cluster} is ignored with {.cls svyglm} models when {.code vcov = \"unconditional\"}; the survey design is used instead")
          cluster <- NULL
        }

        cl <- process_cluster(cluster, model, data)

        # Computed here, where it also checks that the model is supported, and
        # passed on so that estfun() and bread() are not computed twice. The
        # HC2 adjustment is used without clustering and the CR2 adjustment
        # with it (survey designs are handled in .coef_influence())
        infl <- .coef_influence(model, hc2 = is_null(cl), cluster = cl[["cluster"]])

        if (is_null(infl)) {
          arg::wrn('{.arg vcov} cannot be {.val unconditional} with this type of model. Using {.val conditional}')

          return(Recall(vcov = "conditional", model = model, cluster = cluster,
                        is_bayes = is_bayes, data = data))
        }

        if (isTRUE(.attr(infl, "hc2_failed"))) {
          arg::msg("the leverages of the units could not be found for this type of model, so the unconditional variance uses the HC1 small-sample adjustment in place of HC2")
        }

        if (!is_null(cl)) {
          if (is_null(.attr(infl, "cr2"))) {
            arg::msg("the CR2 small-sample adjustment is available only for {.fun lm} and {.fun glm} models, so the cluster-robust unconditional variance uses the CR1 adjustment in place of CR2")

            # CR1: G / (G - 1), already in `adj`, times (n - 1) / (n - p)
            cl[["adj"]] <- cl[["adj"]] * .cr1_factor(model, infl)
          }
          else {
            # One adjusted influence matrix per clustering term; the CR2
            # adjustment replaces the G / (G - 1) factor
            cl[["infl_cl"]] <- .attr(infl, "cr2")
            cl[["adj"]] <- sign(cl[["adj"]])
          }
        }

        # The small-sample adjustment, which print() reports
        adjustment <- {
          if (inherits(model, "svyglm")) "survey design"
          else if (is_null(cl) && isTRUE(.attr(infl, "hc2_failed"))) "HC1"
          else if (is_null(cl)) "HC2"
          else if (is_null(.attr(infl, "cr2"))) "CR1"
          else "CR2"
        }

        attr(infl, "hc2_failed") <- NULL
        attr(infl, "cr2") <- NULL

        return(c(list(vcov = builtin_vcovs[p], infl = infl, adjustment = adjustment),
                 cl))
      }

      if (!is_null(cluster)) {
        # The default type of sandwich::vcovCL()
        return(.cluster_vcov(model, cluster, data, type = NULL))
      }

      # Use default get_vcov() below
      vcov <- NULL
    }
    else if (!is_null(cluster)) {
      cl_types <- c("HC0", "HC1", "HC2", "HC3")

      if (vcov %!in% cl_types) {
        arg::err(c("{.arg vcov} cannot be {.val {vcov}} when {.arg cluster} is supplied.",
                   i = "With {.arg cluster}, {.arg vcov} can be {.or {.val {c(builtin_vcovs[2:3], cl_types)}}}, or a cluster-robust covariance matrix of the model coefficients."))
      }

      return(.cluster_vcov(model, cluster, data, type = vcov))
    }
  }

  if ((is.function(vcov) || rlang::is_formula(vcov)) && !is_null(cluster)) {
    arg::err(c("{.arg cluster} cannot be supplied when {.arg vcov} is a function or formula.",
               i = "Supply the clustering variables to {.arg cluster} with a string for {.arg vcov}, or include them in the function or formula."))
  }

  if (is.numeric(vcov) && !is_null(cluster)) {
    arg::wrn("{.arg cluster} is ignored when {.arg vcov} is supplied as a numeric matrix")
    cluster <- NULL
  }

  vcov_try <- rlang::try_fetch({
    marginaleffects::get_vcov(model, vcov = cluster %or% vcov)
  }, error = function(e) NULL)

  if (is_null(vcov_try)) {
    arg::err("{.arg vcov} must be either one of {.or {.val {builtin_vcovs}}} or one of the allowed arguments to {.fun marginaleffects::get_vcov}")
  }

  c(list(vcov = vcov_try),
    process_cluster(cluster, model, data))
}

# The covariance specification for each model: one model, or the models fit to
# each imputed dataset. With multiply imputed data, `vcov` may be a list with
# one entry per imputed dataset, and bootstrapping is not allowed.
process_vcov_and_cluster_list <- function(vcov, models, cluster = NULL, is_bayes = FALSE,
                                          data_list) {
  m <- length(models)

  if (m == 1L) {
    return(list(process_vcov_and_cluster(vcov, models[[1L]], cluster,
                                         is_bayes, data_list[[1L]])))
  }

  if (rlang::is_string(vcov) && !is_bayes) {
    builtin_vcovs <- c("none", "unconditional", "conditional", "boot", "fwb")
    p <- pmatch(vcov, builtin_vcovs, nomatch = 0L)

    if (p %in% 4:5) {
      arg::err("{.arg vcov} cannot be {.val {builtin_vcovs[p]}} with multiply imputed data")
    }
  }

  vcov.list <- {
    if (is.list(vcov)) vcov
    else rep.int(list(vcov), m)
  }

  if (length(vcov.list) != m) {
    arg::err("{.arg vcov} must have length equal to the number of imputed datasets")
  }

  # Warnings and messages would be the same for every imputed dataset, so
  # they are given only for the first
  lapply(seq_len(m), function(.i) {
    out <- function() {
      process_vcov_and_cluster(vcov.list[[.i]], models[[.i]], cluster,
                               is_bayes, data_list[[.i]])
    }

    if (.i == 1L) out()
    else suppressMessages(suppressWarnings(out()))
  })
}

process_cluster <- function(.cluster, model, data) {
  if (is_null(.cluster)) {
    return(NULL)
  }

  if (rlang::is_formula(.cluster)) {
    # Retrieve the variables named in the formula for exactly the rows used in
    # the fit (na.expand = TRUE), then evaluate its terms (e.g.,
    # interaction(a, b)) using them
    cluster <- rlang::try_fetch({
      model |>
        expand.model.frame(extras = reformulate(all.vars(.cluster)),
                           na.expand = TRUE) |>
        model.frame(formula = .cluster, na.action = na.pass)
    }, error = function(e) e)

    if (inherits(cluster, "error")) {
      cluster <- rlang::try_fetch({
        model.frame(.cluster, data = data, na.action = na.pass)
      }, error = function(e) e)
    }

    if (inherits(cluster, "error")) {
      arg::err(c("{.arg cluster} could not be evaluated.",
                 x = conditionMessage(cluster),
                 i = "Variables named in {.arg cluster} must be in the dataset used to fit the model. If that dataset cannot be found, supply it to {.arg data}, or supply {.arg cluster} as a data frame or list."))
    }
  }
  else {
    cluster <- qDF(.cluster)
  }

  if (fnrow(cluster) != fnrow(data)) {
    arg::err("the number of observations in {.arg cluster} must equal that in the original dataset")
  }

  if (anyNA(cluster, recursive = TRUE)) {
    arg::err("{.val {NA}}s are not allowed in the {cli::qty(fncol(cluster))} clustering variable{?s}")
  }

  # Levels with no units (e.g., because of missing values or `subset`) would
  # count as clusters
  cluster[] <- lapply(cluster, qF, drop = TRUE)

  if (any(vapply(cluster, fnlevels, numeric(1L)) < 2)) {
    arg::err("each clustering variable must have at least 2 clusters among the units used to fit the model")
  }

  # The clustering variables themselves, for sandwich::vcovCL()
  cluster_vars <- cluster

  p <- length(cluster)
  if (p > 1L) {
    clu <- lapply(seq_len(p), function(i) utils::combn(seq_len(p), i, simplify = FALSE)) |>
      unlist(recursive = FALSE)
    sgn <- (-1L)^(vlengths(clu) + 1L)
    cluster <- lapply(clu, function(i) fdroplevels(finteraction(cluster[i])))
  }
  else {
    sgn <- 1
  }

  #For small sample adjustment (setting cadjust = TRUE in vcovCL)
  g <- vapply(cluster, fnlevels, numeric(1L))

  list(cluster = cluster,
       adj = sgn * g / (g - 1),
       vars = cluster_vars)
}

# Cluster-robust covariance matrix of the model coefficients from
# sandwich::vcovCL(), using the clustering variables as processed by
# process_cluster(), so formulas with transformations and data with missing
# values work. `type = NULL` uses vcovCL()'s default type.
.cluster_vcov <- function(model, cluster, data, type = NULL) {
  cl <- process_cluster(cluster, model, data)

  # With multiway clustering, negative eigenvalues are set to 0
  vcov_try <- rlang::try_fetch({
    sandwich::vcovCL(model, type = type, cluster = cl[["vars"]],
                     fix = fncol(cl[["vars"]]) > 1L)
  }, error = function(e) e)

  if (inherits(vcov_try, "error")) {
    .type <- type %or% "conditional"

    arg::err(c("The cluster-robust covariance matrix could not be computed with {.code vcov = {.val {(.type)}}}.",
               x = conditionMessage(vcov_try),
               i = if (.type %in% c("HC2", "HC3")) "{.val {(.type)}} with {.arg cluster} is available only for {.cls lm} and {.cls glm} models."))
  }

  c(list(vcov = vcov_try), cl)
}

# Sets negative eigenvalues of a symmetric matrix to 0, as
# sandwich::vcovCL(fix = TRUE) does for multiway clustering
.clip_psd <- function(V) {
  e <- eigen(V, symmetric = TRUE)

  if (all(e$values >= 0)) {
    return(V)
  }

  tcrossprod(e$vectors %*% diag(pmax(e$values, 0), nrow = length(e$values)), e$vectors)
}

process_df <- function(fit) {
  if (inherits(fit, "mira")) {
    .df <- vapply(fit[["analyses"]], process_df, numeric(1L)) |>
      min()

    return(.df)
  }

  if (!insight::is_model_supported(fit) ||
      insight::is_bayesian_model(fit)) {
    return(Inf)
  }

  # insight cannot describe some models it supports (e.g., MASS::polr() fits
  # with `method = "loglog"`, for which it calls binomial(link = "loglog")), so
  # their residual degrees of freedom are used instead
  statistic <- rlang::try_fetch(insight::find_statistic(fit),
                                error = function(e) NULL)

  if (is_null(statistic)) {
    return(.residual_df(fit))
  }

  if (identical(statistic, "chi-squared statistic")) {
    return(Inf)
  }

  .df <- rlang::try_fetch({
    insight::get_df(fit, type = "wald", statistic = statistic)
  }, error = function(e) NULL)

  if (is_null(.df)) {
    return(.residual_df(fit))
  }

  .df
}

# The residual degrees of freedom of a model, or Inf when it has none
.residual_df <- function(fit) {
  .df <- rlang::try_fetch(stats::df.residual(fit), error = function(e) NULL)

  if (is_null(.df) || !is.numeric(.df) || length(.df) != 1L ||
      !is.finite(.df) || .df <= 0) {
    return(Inf)
  }

  .df
}

# Pool multiply imputed estimates using Rubin's rules
pool_est <- function(est.list, vcov.list = NULL) {
  est.mat <- do.call("rbind", est.list)

  out <- list(est = colMeans(est.mat))

  if (!is_null(vcov.list)) {
    m <- length(vcov.list)

    v_w <- Reduce("+", vcov.list) / m

    v_b <- cov(est.mat)

    out$vcov <- v_w + (1 + 1 / m) * v_b
    out$vcov_w <- v_w
    out$vcov_b <- v_b
  }

  out
}

# Denominator degrees of freedom for joint inference on estimates pooled from
# m imputed datasets: Reiter (2007) when the complete-data degrees of freedom
# `df_com` are finite, and Li, Raghunathan, and Rubin (1991) otherwise. These
# assume the fraction of missing information is the same for every estimate,
# so the same degrees of freedom apply to any linear combination of them.
.mi_df <- function(v_w, v_b, m, df_com = Inf) {
  # The within-imputation covariance of points along a curve is rank deficient
  # when there are more points than model coefficients, so the average relative
  # increase in variance is computed in its span
  e <- eigen(v_w, symmetric = TRUE)
  keep <- e$values > sqrt(.Machine$double.eps) * max(e$values, 0)

  if (!any(keep)) {
    return(df_com)
  }

  Q <- e$vectors[, keep, drop = FALSE]
  k <- sum(keep)

  r <- (1 + 1 / m) * sum(diag(crossprod(Q, v_b %*% Q)) / e$values[keep]) / k

  if (r <= sqrt(.Machine$double.eps)) {
    return(df_com)
  }

  t <- k * (m - 1)

  df_li <- {
    if (t > 4) 4 + (t - 4) * (1 + (1 - 2 / t) / r)^2
    else t * (1 + 1 / k) * (1 + 1 / r)^2 / 2
  }

  if (!is.finite(df_com)) {
    return(df_li)
  }

  v_star <- (df_com + 1) / (df_com + 3) * df_com

  if (t > 4) {
    a <- r * t / (t - 2)
    c0 <- 1 / (t - 4)
    c1 <- v_star - 2 * (1 + a)
    c2 <- v_star - 4 * (1 + a)

    z <- 1 / c2 +
      c0 * (a^2 * c1 / ((1 + a)^2 * c2)) +
      c0 * (8 * a^2 * c1 / ((1 + a) * c2^2) + 4 * a^2 / ((1 + a) * c2)) +
      c0 * (4 * a^2 / (c2 * c1) + 16 * a^2 * c1 / c2^3) +
      c0 * (8 * a^2 / c2^2)

    df_reiter <- 4 + 1 / z

    if (is.finite(df_reiter) && df_reiter > 0) {
      return(df_reiter)
    }
  }

  # With few estimates or imputations, combine the large-sample degrees of
  # freedom with those of the observed data, as in Barnard and Rubin (1999)
  1 / (1 / df_li + (1 + r) / v_star)
}
