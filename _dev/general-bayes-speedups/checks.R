# Two checks behind the proposals in README.md, on betareg() and polr():
# 1. Forward against central differences entry by entry, including the entries
#    of the gradient that are zero or near zero, and the standard errors each
#    implies.
# 2. A randomized check of an analytic Jacobian against the model's own
#    predictions: the directional derivative of the mean predictions along a
#    random direction scaled by the coefficients' covariance, computed with two
#    calls to get_predict() on the whole grid, against J %*% d. Planted errors
#    show what it catches.
# Usage: FIT_DIR=<dir> Rscript checks.R   (fits from fits.R)
source("prototypes.R")   # make_grid(), numerical(), analytic, packages, d

out_file <- "results/checks.rds"

# Directional derivative of the mean predictions along d, by central
# differences with a step of t standard-error units (d is already in those
# units), against J %*% d
directional <- function(fit, G, type, J, d, t = 1e-4) {
  b <- marginaleffects::get_coef(fit)
  b <- b[!is.na(b)]
  p1 <- .get_predict(fit, newdata = ss(G$grid, 1L), type = type)
  K <- max(length(.attr(p1, "outcome")), 1L)
  g <- GRP(list(out = rep(seq_len(K), each = nrow(G$grid)), val = rep.int(G$val, K)), sort = TRUE)
  f <- function(bb) .mean_prediction(bb, model = fit, data_grid = G$grid, type = type,
                                     outcome = NULL, g = g, w = rep(1, nrow(G$grid) * K),
                                     mean_fun = fmean)
  num <- (f(b + t * d) - f(b - t * d)) / (2 * t)
  list(num = num, secs = NA)
}

check_unit <- function(m, n = 51, n_dir = 5) {
  fit <- readRDS(file.path(fit_dir, paste0(m, ".rds")))
  G <- make_grid(fit, n)
  type <- if (m == "polr") "probs" else "response"
  V <- marginaleffects::get_vcov(fit)
  se_b <- sqrt(diag(V))

  cen <- unname(numerical(fit, G, "center", type)$value)
  fwd <- unname(numerical(fit, G, "right", type)$value)
  A <- unname(analytic[[m]](fit, G))
  scale <- max(abs(A))

  # 1. Entry by entry
  zero <- A == 0
  near <- !zero & abs(A) <= 1e-3 * scale
  se <- function(J) sqrt(rowSums((J %*% V) * J))
  se_A <- se(A)
  acc <- data.frame(
    model = m, entries = length(A), exact_zero = sum(zero), near_zero = sum(near),
    fwd_nonzero_at_zero = sum(fwd[zero] != 0), cen_nonzero_at_zero = sum(cen[zero] != 0),
    # absolute error at the near-zero entries, relative to the largest entry
    fwd_err_near = max(abs(fwd - A)[near]) / scale, cen_err_near = max(abs(cen - A)[near]) / scale,
    # the same entries' error relative to their own size
    fwd_relerr_near = max(abs(fwd - A)[near] / abs(A[near])),
    cen_relerr_near = max(abs(cen - A)[near] / abs(A[near])),
    # the standard errors of the ADRF (and category probabilities)
    fwd_se_relerr = max(abs(se(fwd) - se_A) / se_A), cen_se_relerr = max(abs(se(cen) - se_A) / se_A))

  # 2. Randomized check, with the correct Jacobian and with planted errors
  L <- t(chol(V))
  influence <- sqrt(colSums(A^2)) * se_b      # each coefficient's pull on the ADRF
  weakest <- which(influence == min(influence[influence > 0]))[1L]
  planted <- list(
    correct = A,
    # a coefficient read as not entering the mean
    drop_weakest = local({ J <- A; J[, weakest] <- 0; J }),
    # its column 1% off
    weakest_1pct = local({ J <- A; J[, weakest] <- 1.01 * J[, weakest]; J }),
    # two design columns in the wrong order
    swap = local({ J <- A; k <- which(influence > 0)[1:2]; J[, k] <- J[, rev(k)]; J }))
  set.seed(20261129)
  dirs <- replicate(n_dir, drop(L %*% rnorm(ncol(A))), simplify = FALSE)
  t0 <- proc.time()[["elapsed"]]
  nums <- lapply(dirs, function(d) directional(fit, G, type, A, d)$num)
  check_s <- (proc.time()[["elapsed"]] - t0) / n_dir
  disc <- do.call(rbind, lapply(names(planted), function(nm) {
    r <- vapply(seq_len(n_dir), function(k) {
      Jd <- drop(planted[[nm]] %*% dirs[[k]])
      max(abs(nums[[k]] - Jd)) / max(abs(Jd))
    }, numeric(1))
    data.frame(model = m, jacobian = nm, min_discrepancy = min(r), max_discrepancy = max(r))
  }))
  list(accuracy = acc, check = disc, check_s = check_s,
       weakest = c(coef = names(marginaleffects::get_coef(fit))[weakest],
                   share = unname(influence[weakest] / max(influence))))
}

pr <- prog_init(total = 2, title = "general/Bayes speedups: checks", unit = "model",
                kind = "benchmark", root = "/Users/NoahGreifer/Dropbox/Research/R/adrftools/.progress-runs")
on.exit(prog_end(pr, "failed"), add = TRUE)
res <- list()
invisible(prog_lapply(pr, c("betareg", "polr"), function(m) {
  r <- check_unit(m)
  res[[m]] <<- r
  saveRDS(list(res = res, complete = FALSE), out_file)
  print(r$accuracy, digits = 3, row.names = FALSE)
  print(r$check, digits = 3, row.names = FALSE)
  cat(sprintf("weakest coefficient %s (%.2g of the strongest); %.2f s per direction\n",
              r$weakest[["coef"]], as.numeric(r$weakest[["share"]]), r$check_s))
  r
}, label = identity))
saveRDS(list(res = res, complete = TRUE), out_file)
on.exit()
prog_end(pr, "done")
