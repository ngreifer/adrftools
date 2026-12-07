# Weights of the grid points for omnibus tests and projections, one vector
# per block of estimates (subgroup or contrast) in `blocks`: the trapezoidal
# weights of the grid ("uniform"), or those times the density of the
# treatment at each grid point ("empirical"), normalized to sum to 1
get_grid_w <- function(values, integrate = "uniform", treat_density = NULL,
                       blocks = 1L) {
  w0 <- get_trapezoidal_w(values)

  if (integrate == "uniform") {
    return(rep.int(list(w0), length(blocks)))
  }

  lapply(blocks, function(k) {
    f <- stats::approx(treat_density[["x"]], treat_density[["y"]][, k],
                       xout = values, rule = 2L)$y
    w <- w0 * pmax(f, 0)
    w / sum(w)
  })
}

# The bandwidth for interpolating at each value in `x` from the grid `v`. By
# default, it is `constant` times the local spacing of the grid, which is the
# average of the two gaps adjacent to each grid point (the one gap at either
# end), interpolated linearly between grid points. On an equally spaced grid
# this is `constant` times the spacing everywhere. The bandwidth varies
# smoothly with `x` so that numerical derivatives of the interpolated curve
# (e.g., in amef()) do not cross a jump in the bandwidth at a grid point. A
# string, function, or number gives a single bandwidth for all of `x`.
process_bw <- function(bw, v, constant = .5, x = v) {
  if (is_null(bw)) {
    arg::arg_number(constant)
    arg::arg_gt(constant, 0)

    v <- funique(v) |>
      sort.int()

    n <- length(v)

    if (n < 2L) {
      arg::err("at least two grid points are required for interpolation")
    }

    gaps <- diff1(v)

    h <- c(gaps[1L], (gaps[-1L] + gaps[-(n - 1L)]) / 2, gaps[n - 1L])

    h_x <- stats::approx(v, h, xout = x, rule = 2L)[["y"]]

    return(constant * h_x)
  }

  if (is.character(bw)) {
    bw <- sprintf("bw.%s", tolower(bw)) |>
      match.fun()
  }

  if (is.function(bw)) {
    bw <- match.fun(bw)

    bw <- bw(v)
  }

  if (!is.numeric(bw)) {
    arg::err("{.arg bw} must be a string, function, or number")
  }

  arg::arg_number(bw)
  arg::arg_gt(bw, 0)

  bw
}

#' Get kernel weights for interpolation
#' @noRd
#' @param x the predictor values to impute
#' @param v the values on the existing grid
#' @param kernel the name of kernel; `"gaussian"`, `"epanechnikov"`, or `"triangular"`
#' @param constant when `bw` is `NULL`, `constant` times the local spacing of the grid is used as the bandwidth (see `process_bw()`).
#' @param bw the bandwidth (function or value) to use. If `NULL`, the bandwidth follows the local spacing of the grid.
#' @param ... ignored.
get_kernel_w <- function(x, v = x, kernel = "gaussian", constant = .5, bw = NULL, ...) {

  n <- length(v)
  tol <- .grid_tol(v)

  if (length(x) == n && all(abs(x - v) <= tol)) {
    return(diag(1, n, n))
  }

  if (all(x %in% v)) {
    w <- outer(x, v, function(a, b) abs(a - b) <= tol)

    return(w / rowSums(w))
  }

  bw <- process_bw(bw, v, constant, x = x)

  kernel <- arg::match_arg(kernel, c("gaussian", "epanechnikov",
                                     "triangular"))

  # Distances standardized by the bandwidth for each row of `x` (dividing the
  # matrix recycles `bw` down its columns)
  z <- abs(outer(x, v, "-")) / bw

  # The normalizing constants of the kernels are omitted because each row is
  # normalized below, so the weights do not depend on the scale of the
  # treatment
  w <- switch(kernel,
              gaussian = dnorm(z),
              epanechnikov = {
                z <- z / sqrt(5)
                (z < 1) * .75 * (1 - z^2)
              },
              triangular = {
                z <- z / sqrt(6)
                (z < 1) * (1 - z)
              })

  w <- matrix(w, nrow = length(x))

  rs <- rowSums(w)

  zeros <- rs <= 0

  if (any(zeros)) {
    w[zeros, ] <- 0
  }

  if (!all(zeros)) {
    w[!zeros, ] <- w[!zeros, ] / rs[!zeros]
  }

  w
}

#' Get weights for local polynomial interpolation
#' @noRd
#' @param x the predictor values to impute
#' @param v the values on the existing grid
#' @param w a matrix of length(x) by length(v) weights; if null, kernel weights are estimated
#' @param p the degree of the local polynomial. Set to 0 to use Nadaraya-Watson interpolation.
#' @param ... args passed to `get_kernel_w()` when `w` is `NULL`
get_locpoly_w <- function(x, v = x, w = NULL, p = 3, ...) {
  arg::arg_count(p)

  if (is_null(w)) {
    w <- get_kernel_w(x = x, v = v, ...)
  }

  arg::arg_equal(length(x), fnrow(w))
  arg::arg_equal(length(v), fncol(w))

  if (p == 0) {
    return(w)
  }

  n <- length(v)

  # A polynomial basis requires fewer degrees than unique points
  p <- min(p, length(funique(c(v, x))) - 1L)

  # Each local polynomial is fit in coordinates centered at the point being
  # interpolated and scaled by the width of the window, so its basis is well
  # conditioned however narrow the window is relative to the grid, and the
  # interpolated value is the intercept. A basis orthogonal over the whole grid
  # is nearly collinear within a narrow window (e.g., with 101 grid points),
  # which made the decomposition below rank deficient.
  lw <- matrix(0, nrow = length(x), ncol = n)

  for (i in seq_along(x)) {
    wi <- w[i, ]
    pos <- which(wi > 1e-10)

    if (is_null(pos)) {
      arg::err("all kernel weights estimated as 0, indicating severe extrapolation")
    }

    wi <- wi[pos]
    wi <- wi / sum(wi)

    # A local polynomial of degree p needs at least p + 1 grid points
    p_i <- min(p, length(pos) - 1L)

    z <- v[pos] - x[i]
    z <- z / max(abs(z), .Machine$double.eps)

    Z <- outer(z, 0:p_i, `^`)

    # Weighted least squares through the QR decomposition of sqrt(w) Z. The
    # kernel weights can span many orders of magnitude, so solving the normal
    # equations (Z'WZ)^-1 Z'W loses precision, which numerical derivatives of
    # the interpolated curve amplify
    sw <- sqrt(wi)
    qr_i <- qr(Z * sw)

    lw[i, pos] <- qr.coef(qr_i, diag(sw, nrow = length(pos)))[1L, ]
  }

  lw
}

# Get quadrature weights for trapezoidal Riemann sum along given grid
# Kernel density estimates of the treatment in each subgroup, for weighting
# the grid by the distribution of the treatment. `A_list`, `w_list`, and
# `by_list` hold, for each imputed dataset, the treatment values, target
# weights, and subgroup codes of the units used; with multiply imputed data,
# each dataset's units get weight 1 / m. Each density uses stats::density()
# with the bandwidth from Scott's rule (bw.nrd()) for the subgroup's treatment values, and all are
# evaluated on a common fine grid spanning the treatment values, so a density
# can be interpolated at any grid point (including points added later, such as
# a reference value). Returns the fine grid `x`, a matrix `y` with one column
# per subgroup, and each subgroup's total target weight `tot`, used to pool
# subgroups for contrasts.
.get_treat_density <- function(A_list, w_list, by_list, n_by, n_fine = 512L) {
  m <- length(A_list)

  A <- unlist(A_list)
  w <- unlist(lapply(w_list, function(wi) wi / m))
  b <- unlist(by_list)

  A_split <- gsplit(A, b)
  w_split <- gsplit(w, b)
  tot <- fsum(w, b, use.g.names = FALSE)

  bws <- vapply(A_split, function(Ak) {
    if (fnunique(Ak) > 1L) bw.nrd(Ak) else 1
  }, numeric(1L))

  x <- seq(fmin(A) - 3 * max(bws), fmax(A) + 3 * max(bws), length.out = n_fine)

  y <- vapply(seq_len(n_by), function(k) {
    stats::density(A_split[[k]], weights = w_split[[k]] / tot[k], bw = bws[k],
                   from = x[1L], to = x[n_fine], n = n_fine)$y
  }, numeric(n_fine))

  list(x = x,
       y = matrix(y, nrow = n_fine),
       tot = tot)
}

get_trapezoidal_w <- function(grid) {
  val_diff <- diff1(grid)

  w <- (c(0, val_diff) + c(val_diff, 0)) / 2

  w / sum(w)
}
