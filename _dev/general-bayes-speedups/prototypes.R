# Prototypes of speedups for the general and Bayesian paths of adrf(), each
# timed against the current computation and checked for agreement with it.
# Usage: FIT_DIR=<dir> Rscript prototypes.R   (fits from fits.R)
suppressMessages(pkgload::load_all("/Users/NoahGreifer/Dropbox/Research/R/adrftools", quiet = TRUE))
source("/Users/NoahGreifer/.claude/skills/live-progress/assets/progress.R")
library(collapse)

for (pkg in c("betareg", "mgcv", "MASS", "fixest", "rstanarm", "brms", "bartisan", "dbarts", "stan4bart")) {
  loadNamespace(pkg)
}

fit_dir <- Sys.getenv("FIT_DIR")
d <- readRDS(file.path(fit_dir, "data.rds"))
dir.create("results", showWarnings = FALSE)
out_file <- "results/prototypes.rds"

tm <- function(expr) {
  gc()
  t0 <- proc.time()[["elapsed"]]
  val <- force(expr)
  list(value = val, secs = proc.time()[["elapsed"]] - t0)
}

# The grid adrf() predicts on: every unit at every treatment value, ordered by
# value, then unit
make_grid <- function(fit, n) {
  md <- process_model_data(fit, d)
  ni <- nrow(md)
  vals <- seq(min(d$logBLL), max(d$logBLL), length.out = n)
  g <- ss(md, rep.int(seq_len(ni), n))
  g$logBLL <- rep(vals, each = ni)
  list(grid = g, ni = ni, n = n, val = rep(seq_len(n), each = ni))
}

# The numerical gradient adrf() computes now (central differences), and the
# same with forward differences, of the mean prediction at each value (within
# each category of the outcome for categorical models)
numerical <- function(fit, G, direction, type = "response") {
  b <- marginaleffects::get_coef(fit)
  b <- b[!is.na(b)]
  p1 <- .get_predict(fit, newdata = ss(G$grid, 1L), type = type)
  K <- max(length(.attr(p1, "outcome")), 1L)
  g <- GRP(list(out = rep(seq_len(K), each = nrow(G$grid)), val = rep.int(G$val, K)), sort = TRUE)
  tm(.gradient(.mean_prediction, .x = b, model = fit, data_grid = G$grid, type = type,
               outcome = NULL, g = g, w = rep(1, nrow(G$grid) * K), mean_fun = fmean,
               .direction = direction))
}

# Analytic gradients, columns in the order of get_coef()
analytic <- list(
  # gam(): the linear predictor matrix for new data, from predict(type = "lpmatrix")
  gam = function(fit, G) {
    Xp <- predict(fit, newdata = G$grid, type = "lpmatrix")
    eta <- drop(Xp %*% coef(fit))
    fam <- fit$family
    fsum(Xp, g = G$val, w = fam$mu.eta(eta)) / G$ni
  },
  # betareg(): the mean submodel's design; the precision coefficients do not
  # enter the mean
  betareg = function(fit, G) {
    tt <- delete.response(fit$terms$mean)
    mf <- model.frame(tt, G$grid, xlev = fit$levels$mean)
    X <- model.matrix(tt, mf, contrasts.arg = fit$contrasts$mean)
    bm <- coef(fit, model = "mean")
    eta <- drop(X %*% bm)
    gm <- fsum(X, g = G$val, w = fit$link$mean$mu.eta(eta)) / G$ni
    cbind(gm, matrix(0, nrow(gm), length(coef(fit)) - length(bm)))
  },
  # feols() with fixed effects: identity link, the fixed effects enter as an
  # offset that does not depend on the coefficients
  feols = function(fit, G) {
    X <- model.matrix(fit, data = G$grid, type = "rhs")
    fsum(X, g = G$val) / G$ni
  },
  # polr(): P(Y = j) = F(zeta_j - eta) - F(zeta_{j-1} - eta), eta = X b without
  # an intercept; columns in the order of get_coef() (thresholds, then b)
  polr = function(fit, G) {
    tt <- delete.response(terms(fit))
    mf <- model.frame(tt, G$grid, xlev = fit$xlevels)
    X <- model.matrix(tt, mf, contrasts.arg = fit$contrasts)[, -1, drop = FALSE]
    eta <- drop(X %*% coef(fit))
    zeta <- fit$zeta
    dens <- switch(fit$method, logistic = dlogis, probit = dnorm, cloglog = function(x) exp(x - exp(x)))
    K <- length(zeta) + 1L
    # f(zeta_j - eta) for j = 0..K, with f = 0 at -Inf and Inf
    f <- cbind(0, vapply(zeta, function(z) dens(z - eta), numeric(length(eta))), 0)
    out <- lapply(seq_len(K), function(j) {
      d_eta <- -(f[, j + 1L] - f[, j])
      d_zeta <- matrix(0, length(eta), length(zeta))
      if (j <= length(zeta)) d_zeta[, j] <- f[, j + 1L]
      if (j > 1L) d_zeta[, j - 1L] <- -f[, j]
      cbind(fsum(d_zeta, g = G$val), fsum(X * d_eta, g = G$val)) / G$ni
    })
    g <- do.call(rbind, out)
    nm <- names(marginaleffects::get_coef(fit))
    colnames(g) <- c(names(zeta), colnames(X))
    g[, nm, drop = FALSE]
  }
)

gradient_unit <- function(m, n = 51) {
  fit <- readRDS(file.path(fit_dir, paste0(m, ".rds")))
  G <- make_grid(fit, n)
  type <- if (m == "polr") "probs" else "response"
  pred <- tm(.get_predict(fit, newdata = G$grid, type = type))
  cen <- numerical(fit, G, "center", type)
  fwd <- numerical(fit, G, "right", type)
  ana <- tm(analytic[[m]](fit, G))
  A <- unname(ana$value)
  rel <- function(x) max(abs(unname(x) - A)) / max(abs(A))
  data.frame(model = m, p = ncol(cen$value), one_prediction_s = pred$secs,
             central_s = cen$secs, forward_s = fwd$secs, analytic_s = ana$secs,
             central_vs_analytic = rel(cen$value), forward_vs_analytic = rel(fwd$value))
}

# Bayesian: posterior means at each value from one prediction call per value
# (what adrf() does), against one call for a batch of values
bayes_unit <- function(m, n = 11, batch = n) {
  fit <- if (m == "stan4bart") {
    suppressWarnings(stan4bart::stan4bart(Math ~ bart(logBLL + Age + PIR) + Male + Race,
                                          data = d, chains = 2, iter = 1000, verbose = -1,
                                          seed = 1, bart_args = list(keepTrees = TRUE)))
  }
  else readRDS(file.path(fit_dir, paste0(m, ".rds")))
  md <- process_model_data(fit, d)
  ni <- nrow(md)
  vals <- seq(min(d$logBLL), max(d$logBLL), length.out = n)
  per_value <- function(a) {
    md$logBLL <- a
    .posterior_means_at(a, model = fit, model_data = md, treat = "logBLL", type = "response",
                        outcome = NULL, g = GRP(rep(1L, ni)), w = rep(1, ni), mean_fun = fmean)
  }
  cur <- tm(do.call(cbind, lapply(vals, per_value)))
  batched <- tm({
    chunks <- split(seq_len(n), ceiling(seq_len(n) / batch))
    do.call(cbind, lapply(chunks, function(k) {
      g <- ss(md, rep.int(seq_len(ni), length(k)))
      g$logBLL <- rep(vals[k], each = ni)
      draws <- if (inherits(fit, "stan4bartFit")) t(predict(fit, newdata = g, type = "ev"))
               else .attr(.get_predict(fit, newdata = g, type = "response"), "posterior_draws")
      # draws: one row per row of g, one column per draw
      if (nrow(draws) != nrow(g)) draws <- t(draws)
      fmean(draws, g = rep(seq_along(k), each = ni))
    })) |> t()
  })
  same <- max(abs(unname(drop(cur$value)) - unname(drop(batched$value))))
  data.frame(model = m, values = n, batch = batch, per_value_s = cur$secs,
             batched_s = batched$secs, max_abs_diff = same)
}

# Run only when called with Rscript, so checks.R can source() the functions
if (sys.nframe() == 0L) {
units <- c(list(
  list(id = "gradient betareg", f = function() gradient_unit("betareg")),
  list(id = "gradient feols", f = function() gradient_unit("feols")),
  list(id = "gradient polr", f = function() gradient_unit("polr")),
  list(id = "gradient gam", f = function() gradient_unit("gam"))),
  lapply(c("stan_glm", "stan_glm_logit", "brms", "dbarts", "stan4bart", "bartisan"), function(m) {
    list(id = paste("batch", m), f = function() bayes_unit(m))
  }))

only <- Sys.getenv("UNITS")
if (nzchar(only)) {
  units <- Filter(function(u) u$id %in% strsplit(only, ",")[[1]], units)
}

pr <- prog_init(total = length(units), title = "general/Bayes speedups: prototypes", unit = "prototype",
                kind = "benchmark", root = "/Users/NoahGreifer/Dropbox/Research/R/adrftools/.progress-runs")
on.exit(prog_end(pr, "failed"), add = TRUE)
res <- if (file.exists(out_file)) readRDS(out_file)$res else list()
invisible(prog_lapply(pr, units, function(u) {
  r <- u$f()
  res[[u$id]] <<- r
  saveRDS(list(res = res, complete = FALSE), out_file)
  print(r, digits = 3, row.names = FALSE)
  r
}, label = function(u) u$id))
saveRDS(list(res = res, complete = TRUE), out_file)
on.exit()
prog_end(pr, "done")
}
