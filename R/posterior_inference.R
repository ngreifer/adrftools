#Posterior inference

# Equal-tailed percentile intervals and the p-values that invert them, computed
# from the posterior draws in the columns `parm` of `draws`. The simultaneous
# versions are the sup-t bands of Montiel Olea and Plagborg-Moller (2019,
# Algorithm 2), computed by simultaneous. Estimates with no variance (e.g., a
# reference curve at its reference point) have NA p-values.
posterior_ci <- function(draws, parm, level = .95, simultaneous = FALSE) {
  if (!missing(parm)) {
    draws <- ss(draws, j = parm)
  }

  simultaneous::simultaneous_ci(draws = draws,
                                conf_level = level,
                                simultaneous = simultaneous) |>
    unname()
}

posterior_p_value <- function(draws, parm, null = 0, simultaneous = FALSE) {
  if (!missing(parm)) {
    draws <- ss(draws, j = parm)
  }

  simultaneous::simultaneous_p_value(draws = draws,
                                     null = null,
                                     simultaneous = simultaneous) |>
    unname()
}

# Columns of draws with no variance, judged relative to the largest range
# among the columns, as they are in simultaneous
.zero_var <- function(draws) {
  ranges <- unname(fmax(draws) - fmin(draws))

  ranges <= sqrt(.Machine$double.eps) * max(ranges)
}
