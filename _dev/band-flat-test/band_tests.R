# Reconstruction of the abandoned test of a flat ADRF that inverts the
# simultaneous (sup-t) confidence band: the p-value is one minus the level of
# the narrowest band that contains a horizontal line. The original g_test(...,
# "supt") was never committed; these are written from its description, in a
# Wald version and a version computed from draws (bootstrap or posterior).
#
# Alongside them, for comparison on the same estimates:
#   * the sup-t test on the residuals of the curve around its weighted mean,
#     which tests the same null with the level of the curve removed
#   * the Mahalanobis (chi-squared) test on those residuals, whose acceptance
#     region is the smallest-volume ellipsoid
# The generalized chi-squared test is summary.effect_curve()'s own.
#
# Requires devtools::load_all() of adrftools (uses get_trapezoidal_w() and the
# simultaneous code in R/simultaneous.R).

# Narrowest Wald sup-t band est +/- c * se that contains a horizontal line:
# for every pair (j, k) the line needs est_j - c se_j <= est_k + c se_k, so
# c* = max over pairs of (est_j - est_k) / (se_j + se_k). The p-value is
# P(max_j |Z_j| > c*), the simultaneous p-value of a point whose |t| is c*.
band_flat_wald <- function(est, V) {
  se <- sqrt(diag(V))

  c_star <- outer(est, est, "-") / outer(se, se, "+")
  c_star <- max(c_star)

  p <- simultaneous_p_value(estimate = c_star * se, vcov = V, null = 0,
                            method = "wald", simultaneous = TRUE)

  list(p = unname(p[1L]), c_star = c_star)
}

# Draws version: the band is the product of equal-tailed percentile intervals
# with a common tail probability zeta (Montiel Olea and Plagborg-Moller, 2019,
# Algorithm 2). It contains a horizontal line when max_j q_j(zeta) <=
# min_j q_j(1 - zeta); the narrowest such band has the largest such zeta, found
# by bisection, and its level is the proportion of draws inside it.
band_flat_draws <- function(draws) {
  contains_flat <- function(zeta) {
    lo <- apply(draws, 2L, stats::quantile, probs = zeta, type = 7L)
    hi <- apply(draws, 2L, stats::quantile, probs = 1 - zeta, type = 7L)

    max(lo) <= min(hi)
  }

  zeta <- c(0, .5)

  for (i in seq_len(40L)) {
    mid <- mean(zeta)

    if (contains_flat(mid)) {
      zeta[1L] <- mid
    }
    else {
      zeta[2L] <- mid
    }
  }

  lo <- apply(draws, 2L, stats::quantile, probs = zeta[1L], type = 7L)
  hi <- apply(draws, 2L, stats::quantile, probs = 1 - zeta[1L], type = 7L)

  inside <- (t(draws) >= lo) & (t(draws) <= hi)

  list(p = 1 - mean(colSums(!inside) == 0L), zeta = zeta[1L])
}

# Residuals of the curve (and its covariance) around its weighted mean, the
# projection under the flat null
flat_residuals <- function(est, V, w) {
  M <- diag(length(est)) - matrix(w, length(est), length(est), byrow = TRUE)

  list(r = drop(M %*% est), V = M %*% V %*% t(M), M = M)
}

supt_resid_wald <- function(est, V, w) {
  res <- flat_residuals(est, V, w)

  simultaneous_p_value(estimate = res$r, vcov = res$V, null = 0,
                       method = "wald", simultaneous = TRUE) |>
    min(na.rm = TRUE)
}

supt_resid_draws <- function(draws, w) {
  M <- flat_residuals(draws[1L, ], diag(ncol(draws)), w)$M

  simultaneous_p_value(draws = draws %*% t(M), null = 0,
                       simultaneous = TRUE) |>
    min(na.rm = TRUE)
}

# Mahalanobis test on the residuals, with the rank and the pseudo-inverse from
# the eigenvalues above a relative tolerance
mahalanobis_flat <- function(est, V, w, tol = 1e-8) {
  res <- flat_residuals(est, V, w)

  e <- eigen(res$V, symmetric = TRUE)
  keep <- e$values > tol * e$values[1L]

  z <- crossprod(e$vectors[, keep, drop = FALSE], res$r) / sqrt(e$values[keep])

  c(p = stats::pchisq(sum(z^2), df = sum(keep), lower.tail = FALSE),
    df = sum(keep))
}

# Share of the uncertainty in the curve that lies in its level: the variance
# of its weighted mean over the weighted average pointwise variance. Near 1,
# the estimates move up and down together and the band is wide mostly because
# of the level, which the flat null leaves free.
level_share <- function(V, w) {
  drop(crossprod(w, V %*% w)) / sum(w * diag(V))
}

all_flat_tests <- function(a, n_draws = 4000L) {
  est <- .attr(a, ".est")
  V <- .attr(a, ".vcov")
  w <- get_trapezoidal_w(.attr(a, ".values"))

  draws <- MASS::mvrnorm(n_draws, est, V)

  bw <- band_flat_wald(est, V)

  c(chisq_gen = summary(a)$p.value,
    band_wald = bw$p,
    band_draws = band_flat_draws(draws)$p,
    supt_resid_wald = supt_resid_wald(est, V, w),
    supt_resid_draws = supt_resid_draws(draws, w),
    mahalanobis = unname(mahalanobis_flat(est, V, w)["p"]),
    c_star = bw$c_star,
    level_share = level_share(V, w))
}

# The DGP of the earlier simulation (an untitled script in the RStudio
# session): flat ADRF when delta = 0, and a bump of height delta at A = 2.5
# otherwise
gen_dat <- function(n, delta) {
  X <- MASS::mvrnorm(n, rep(0, 4), diag(4))

  lambda <- drop(X %*% c(.1, .1, -.1, .2))
  A <- 5 * stats::rbeta(n, stats::plogis(lambda), 1 - stats::plogis(lambda))

  mu <- drop(X %*% c(.2, .2, .3, -.1) + A * (X %*% c(-.1, 0, .1, 0))) +
    exp(-(A - 2.5)^2 / .25) * drop(cbind(1, X) %*% c(delta, .05, -.03, 0, .4))

  data.frame(Y = stats::rnorm(n, mu, .5), A, X)
}

fit_adrf <- function(d) {
  fit <- lm(Y ~ splines::ns(A, df = 4) * (X1 + X2 + X3 + X4), data = d)

  adrf(fit, treat = "A")
}
