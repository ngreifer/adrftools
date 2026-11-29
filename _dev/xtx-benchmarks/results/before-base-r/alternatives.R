# Can the gains be had without xtx? Base-R alternatives to the two biggest
# component wins, plus peak memory of adrf() with and without the xtx grid design.
source("setup.R")
source("/Users/NoahGreifer/.claude/skills/live-progress/assets/progress.R")

dir.create("results", showWarnings = FALSE)
out_file <- "results/alternatives.rds"

d <- nhanes3lead
d10 <- d[rep(seq_len(nrow(d)), 10), ]
rownames(d10) <- NULL
f_doc <- Math ~ poly(logBLL, 5) * Male * (Age + Race + PIR + Enough_Food)
fit <- lm(f_doc, d)
fit10 <- lm(f_doc, d10)

grid_of <- function(data, n = 51) {
  ni <- nrow(data)
  g <- data[rep.int(seq_len(ni), n), ]
  g$logBLL <- rep(seq(min(data$logBLL), max(data$logBLL), length.out = n), each = ni)
  g
}

comp <- function(label, exprs, env, iters) {
  bm <- bench::mark(exprs = exprs, env = env, min_iterations = iters,
                    max_iterations = iters, check = FALSE, filter_gc = FALSE,
                    memory = TRUE, time_unit = "s")
  data.frame(group = "alternative", unit = label, expression = names(exprs),
             median_s = as.numeric(bm$median), mem_MB = as.numeric(bm$mem_alloc) / 2^20,
             n_itr = bm$n_itr)
}

frame_unit <- function(m, data, label, iters) {
  e <- list2env(list(tt = get_tt(m, data), grid = grid_of(data), xlev = m$xlevels))
  # The current code relies on na.omit() to drop rows whose variables could
  # not be computed, then compares the row count; with na.pass the same check
  # is a scan for missing values
  comp(label, list(
    "model.frame() (current)" = quote(model.frame(tt, grid, xlev = xlev)),
    "model.frame(na.action = na.pass) + NA scan" = quote({
      mf <- model.frame(tt, grid, xlev = xlev, na.action = na.pass)
      stopifnot(!anyNA(mf))
      mf
    }),
    "xtx::design_frame()" = quote(xtx::design_frame(tt, grid, xlev = xlev))), e, iters)
}

hat_unit <- function(m, label, iters) {
  e <- list2env(list(m = m))
  comp(label, list(
    "qr.qy() on n x r identity (current)" = quote(.orig_hat_values(m, nobs(m))),
    "stats::hatvalues()" = quote(stats::hatvalues(m)),
    "dense rowSums((X %*% R^-1)^2)" = quote({
      q <- m$qr; r <- q$rank; piv <- q$pivot[seq_len(r)]
      X <- model.matrix(m)[, piv, drop = FALSE]
      w <- m$weights
      if (!is.null(w)) X <- sqrt(w) * X
      Rinv <- backsolve(qr.R(q)[seq_len(r), seq_len(r), drop = FALSE], diag(r))
      rowSums((X %*% Rinv)^2)
    }),
    "xtx::quadratic_diagonal()" = quote(with_variant("grid+hat", adrftools:::.hat_values(m, nobs(m))))),
    e, iters)
}

# Peak memory (max used, MB) of one call, from gc(): unlike bench's mem_alloc,
# which totals every allocation, this is what R held at once
peak_unit <- function(label, call) {
  do.call(rbind, lapply(c("base", "grid+hat"), function(v) {
    invisible(gc(reset = TRUE))
    t <- system.time(with_variant(v, suppressMessages(eval(call))))[["elapsed"]]
    g <- gc()
    peak <- sum(g[, ncol(g)])  # "max used" in MB, Ncells + Vcells
    data.frame(group = "peak memory", unit = label, expression = v,
               median_s = t, mem_MB = peak, n_itr = 1L)
  }))
}

units <- list(
  list(id = "model frame (2,521)", f = function() frame_unit(fit, d, "grid model frame, 2,521 x 51 rows", 10)),
  list(id = "model frame (25,210)", f = function() frame_unit(fit10, d10, "grid model frame, 25,210 x 51 rows", 4)),
  list(id = "hat values (2,521)", f = function() hat_unit(fit, "HC2 hat values, lm 2,521 x 84", 20)),
  list(id = "hat values (25,210)", f = function() hat_unit(fit10, "HC2 hat values, lm 25,210 x 84", 6)),
  list(id = "peak memory", f = function() rbind(
    peak_unit("adrf(), 2,521 units, 51 values", quote(adrf(fit, treat = "logBLL"))),
    peak_unit("adrf(), 2,521 units, 201 values", quote(adrf(fit, treat = "logBLL", n = 201))),
    peak_unit("adrf(), 25,210 units, 51 values", quote(adrf(fit10, treat = "logBLL")))))
)

pr <- prog_init(total = length(units), title = "xtx in adrftools: base-R alternatives",
                unit = "benchmark", kind = "benchmark",
                root = "/Users/NoahGreifer/Dropbox/Research/R/adrftools/.progress-runs")
on.exit(prog_end(pr, "failed"), add = TRUE)

res <- list()
invisible(prog_lapply(pr, units, function(u) {
  r <- u$f()
  res[[u$id]] <<- r
  saveRDS(list(res = do.call(rbind, res), complete = FALSE, done = length(res),
               total = length(units)), out_file)
  print(r, digits = 3, row.names = FALSE)
  r
}, label = function(u) u$id))

saveRDS(list(res = do.call(rbind, res), complete = TRUE, done = length(res),
             total = length(units)), out_file)
on.exit()
prog_end(pr, "done")
