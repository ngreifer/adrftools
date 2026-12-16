# Prototype of a posterior omnibus test for effect curves from Bayesian models
# ("option 2"): the credible region for the residual curve whose inversion
# gives the test is a ball in the same weighted L2 metric as the omnibus
# statistic of summary.effect_curve(), read off the posterior draws rather
# than approximated by a generalized chi-squared distribution.
#
# For each block (the curve, each subgroup, or each contrast), with grid
# weights w, posterior-mean residual curve r_hat (the posterior mean curve
# minus its projection under the null), and residual curve r_s of each draw
# around its own projection:
#
#   rms_dev   = sqrt(sum(w * r_hat^2)), the weighted RMS distance between the
#               posterior mean curve and the nearest curve in the null
#   radius_95 = the 95th percentile of sqrt(sum(w * (r_s - r_hat)^2)), the
#               radius of the 95% credible ball around r_hat
#   p_post    = mean(sum(w * (r_s - r_hat)^2) >= sum(w * r_hat^2)), the
#               posterior mass outside the smallest such ball that reaches
#               the null; 1 - p_post is the credible level of that ball
#
# The null lies outside the 95% ball exactly when rms_dev > radius_95, i.e.,
# when p_post < .05. p_supt is the sup-t counterpart on the same residual
# draws (studentized sup norm instead of weighted L2). p_wald is the p-value summary() gives now, from the
# generalized chi-squared distribution with the covariance of the residual
# draws, for comparison.
#
# Requires devtools::load_all() of adrftools, since it uses internal helpers.

posterior_omnibus <- function(object, hypothesis, integrate = "uniform",
                              transform = TRUE) {
  if (.attr(object, ".vcov_type") != "posterior") {
    arg::err("{.fun posterior_omnibus} requires an effect curve computed from a Bayesian model")
  }

  if (missing(hypothesis) || is_null(hypothesis)) {
    hypothesis <- if (.is_pure_adrf(object)) "flat" else 0
  }
  else if (rlang::is_string(hypothesis)) {
    hypothesis <- arg::match_arg(hypothesis, c("flat", "linear", "quadratic", "cubic"))
  }

  .est0 <- .attr(object, ".est")
  .draws <- .attr(object, ".draws")
  .values <- .attr(object, ".values")
  .by_grid <- .attr(object, ".by_grid")
  .contrast <- .attr(object, ".contrast")
  .treat <- .attr(object, ".treat")

  integrate <- process_integrate(integrate, object)

  transform_list <- process_transform(transform, object, .est0,
                                      null = if (is.numeric(hypothesis)) hypothesis,
                                      null_arg = "hypothesis")

  n <- length(.values)

  by_list <- {
    if (is_null(.by_grid) && is_null(.contrast)) list(seq_len(n))
    else if (!is_null(.contrast)) gsplit(seq_along(.est0), rep(seq_along(.contrast), each = n))
    else gsplit(seq_along(.est0), rep(seq_row(.by_grid), each = n))
  }

  if (rlang::is_string(hypothesis)) {
    mm <- switch(hypothesis,
                 flat = matrix(1, nrow = n, ncol = 1L),
                 linear = cbind(1, .values),
                 quadratic = cbind(1, poly(.values, 2)),
                 cubic = cbind(1, poly(.values, 3)))
  }
  else if (rlang::is_formula(hypothesis)) {
    proj_data <- qDF(.values) |>
      setNames(.treat) |>
      model.frame(formula = hypothesis, na.action = stats::na.pass)

    mm <- .attr(proj_data, "terms") |>
      model.matrix(data = proj_data)
  }

  w_list <- get_grid_w(.values, integrate, .attr(object, ".treat_density"),
                       seq_along(by_list))

  res <- lapply(seq_along(by_list), function(k) {
    .b <- by_list[[k]]
    w <- w_list[[k]]

    if (is.numeric(hypothesis)) {
      r_hat <- transform_list$transform(.est0[.b]) - transform_list$transform(hypothesis)

      r_draws <- transform_list$transform(ss(.draws, j = .b)) - transform_list$transform(hypothesis)
    }
    else {
      fit <- .nls_fit(x = mm, y = .est0[.b], w = w, transform = transform_list)

      r_hat <- .est0[.b] - fit$fitted.values

      r_draws <- .proj_resid_draws(mm, ss(.draws, j = .b), w, transform_list,
                                   fit$coefficients)
    }

    dev_sq <- (r_draws - rep(r_hat, each = nrow(r_draws)))^2

    d2 <- drop(dev_sq %*% w)
    stat <- sum(w * r_hat^2)

    # Sup-t counterpart on the same residual draws: the null is that the
    # residual curve is 0 at every grid point, rejected when any simultaneous
    # percentile interval excludes 0
    p_supt <- r_draws |>
      posterior_p_value(null = 0, simultaneous = TRUE) |>
      min(na.rm = TRUE)

    c(rms_dev = sqrt(stat),
      radius_95 = sqrt(unname(stats::quantile(d2, .95))),
      p_post = mean(d2 >= stat),
      p_supt = p_supt)
  })

  p_wald <- summary(object, hypothesis = hypothesis, integrate = integrate,
                    transform = transform)$p.value

  out <- do.call("rbind", res) |>
    qDF() |>
    ftransform(p_wald = p_wald) |>
    add_est_labels(.contrast, .by_grid)

  attr(out, "n_draws") <- nrow(.draws)
  attr(out, "hypothesis") <- hypothesis
  attr(out, "integrate") <- integrate
  attr(out, ".treat") <- .treat
  attr(out, ".values") <- .values

  class(out) <- c("posterior_omnibus", class(out))

  out
}

print.posterior_omnibus <- function(x, digits = 3L, ...) {
  n_draws <- .attr(x, "n_draws")
  hypothesis <- .attr(x, "hypothesis")
  .values <- .attr(x, ".values")

  h <- {
    if (rlang::is_formula(hypothesis)) deparse1(hypothesis)
    else hypothesis
  }

  fmt_p <- function(p) {
    ifelse(p == 0, sprintf("<%s", format(1 / n_draws, digits = 1L)),
           formatC(p, digits = digits, format = "f"))
  }

  label_cols <- setdiff(names(x), c("rms_dev", "radius_95", "p_post", "p_supt", "p_wald"))

  tab <- data.frame(row.names = seq_len(nrow(x)))

  for (j in label_cols) {
    tab[[j]] <- x[[j]]
  }

  tab[["RMS dev."]] <- signif(x[["rms_dev"]], digits)
  tab[["95% radius"]] <- signif(x[["radius_95"]], digits)
  tab[["P (post.)"]] <- fmt_p(x[["p_post"]])
  tab[["P (sup-t)"]] <- fmt_p(x[["p_supt"]])
  tab[["P (Wald)"]] <- formatC(x[["p_wald"]], digits = digits, format = "f")

  cli::cat_line(c("Posterior Omnibus Curve Test (prototype)",
                  sprintf("H0: curve is %s for %s between %s and %s",
                          h, .attr(x, ".treat"),
                          round(min(.values), 3L), round(max(.values), 3L)),
                  ""))

  print(tab, row.names = FALSE)

  cli::cat_line(c("",
                  sprintf("%s posterior draws; integrate = \"%s\"",
                          prettyNum(n_draws, big.mark = ","), .attr(x, "integrate"))))

  invisible(x)
}
