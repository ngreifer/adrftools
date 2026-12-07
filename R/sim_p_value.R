#' Compute p-value of quadratic form by simulation
#' @noRd
#' @param stat value of `sum(x^2)` to test
#' @param v covariance matrix of `x` under H0
#' @param n number of iterations
#' @param max_size longest length allowed for a given vector
#' @param df degrees of freedom
# P(Q >= stat) for Q = sum_k ev[k] * Z_k^2, with Z_k independent standard
# normal, by simulation; with finite `df`, Q is divided by an independent
# chi^2_df / df, as for the quadratic form of a multivariate t vector. Each
# term is drawn directly, which needs only the eigenvalues, and the draws are
# made in chunks of `chunk` so memory does not grow with `n`.
.sim_p_value <- function(stat, ev, n = 1e6, df = Inf, chunk = 1e5) {
  ev <- ev[ev > 0]

  sizes <- c(rep.int(chunk, n %/% chunk), n %% chunk)
  sizes <- sizes[sizes > 0]

  hits <- vapply(sizes, function(m) {
    q <- numeric(m)

    for (k in seq_along(ev)) {
      q <- q + ev[k] * stats::rnorm(m)^2
    }

    if (is.finite(df)) {
      q <- q / (stats::rchisq(m, df) / df)
    }

    sum(q >= stat)
  }, numeric(1L))

  sum(hits) / n
}

make_rmvt <- function(mu, Sigma, df = Inf, tol = 1e-7) {
  #Returns p x n matrix (easier to get col maxes)
  p <- length(mu)

  if (!allv(dim(Sigma), p)) {
    arg::err("incompatible arguments")
  }

  eS <- eigen(Sigma, symmetric = TRUE)
  ev <- eS$values

  if (any(ev < -tol * abs(ev[1L]))) {
    arg::err("{.arg Sigma} must be positive definite")
  }

  mu <- drop(mu)
  scale_mat <- eS$vectors %*% diag(sqrt(pmax(ev, 0)), p)

  if (is.finite(df)) {
    #Shifted t-distribution
    function(n) {
      X <- matrix(rnorm(n * p), nrow = n, ncol = p, byrow = TRUE)

      mu + (tcrossprod(scale_mat, X) %r/% sqrt(rchisq(n, df) / df))
    }
  }
  else {
    function(n) {
      X <- matrix(rnorm(n * p), nrow = n, ncol = p, byrow = TRUE)

      mu + tcrossprod(scale_mat, X)
    }
  }
}
