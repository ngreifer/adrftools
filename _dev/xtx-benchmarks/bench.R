# Benchmarks of xtx replacements in adrftools' fast path (lm and glm models).
# Run from _dev/xtx-benchmarks/: Rscript bench.R
source("setup.R")
source("/Users/NoahGreifer/.claude/skills/live-progress/assets/progress.R")
library(collapse)

out_file <- "results/bench.rds"
dir.create("results", showWarnings = FALSE)

set.seed(20261129)
d <- nhanes3lead
d$hi <- as.integer(d$Math > median(d$Math))
d10 <- d[rep(seq_len(nrow(d)), 10), ]
rownames(d10) <- NULL
d$cl <- rep(seq_len(100), length.out = nrow(d))
d10$cl <- rep(seq_len(250), length.out = nrow(d10))

f_doc <- Math ~ poly(logBLL, 5) * Male * (Age + Race + PIR + Enough_Food)
fit <- lm(f_doc, d)
fit10 <- lm(f_doc, d10)
gfit <- glm(hi ~ poly(logBLL, 3) * (Male + Age + Race + PIR), binomial, d)

all_v <- c("base", "frame", "dense", "perk", "grid", "grid+hat")

# One bench::mark() over variants of one call. Every iteration is kept (GC is
# part of the real cost of building large matrices).
e2e <- function(label, call, variants = all_v, iters = 10) {
  if (smoke) iters <- 1
  exprs <- lapply(variants, function(v) bquote(with_variant(.(v), suppressMessages(.(call)))))
  names(exprs) <- variants
  bm <- bench::mark(exprs = exprs, min_iterations = iters, max_iterations = iters,
                    check = FALSE, filter_gc = FALSE, memory = TRUE,
                    time_unit = "s")
  data.frame(group = "end-to-end", unit = label, expression = variants,
             median_s = as.numeric(bm$median), mem_MB = as.numeric(bm$mem_alloc) / 2^20,
             n_itr = bm$n_itr)
}

# A component benchmark: named expressions evaluated in `env`
comp <- function(label, exprs, env, iters = 10) {
  if (smoke) iters <- 1
  bm <- bench::mark(exprs = exprs, env = env, min_iterations = iters,
                    max_iterations = iters, check = FALSE, filter_gc = FALSE,
                    memory = TRUE, time_unit = "s")
  data.frame(group = "component", unit = label, expression = names(exprs),
             median_s = as.numeric(bm$median), mem_MB = as.numeric(bm$mem_alloc) / 2^20,
             n_itr = bm$n_itr)
}

# The pieces of the fast path for a fitted model, as .adrf_fit_one() builds them
fast_pieces <- function(m, data, n = 51) {
  tt <- get_tt(m, data)
  ni <- nrow(data)
  vals <- seq(min(data$logBLL), max(data$logBLL), length.out = n)
  grid <- data[rep.int(seq_len(ni), n), ]
  grid$logBLL <- rep(vals, each = ni)
  mf <- model.frame(tt, grid, xlev = m$xlevels)
  b <- coef(m)
  list(tt = tt, ni = ni, n = n, grid = grid, mf = mf, b = b, xlev = m$xlevels,
       by = rep.int(1L, ni), w = rep.int(1, ni),
       val_id = rep(seq_len(n), each = ni),
       rows = lapply(seq_len(n), function(k) (k - 1L) * ni + seq_len(ni)))
}

# The grid model frame as the current code builds it, and with xtx
frame_exprs <- list(
  "stats::model.frame(na.pass) + anyNA() (current)" = quote({
    mf <- model.frame(tt, grid, xlev = xlev, na.action = na.pass)
    anyNA(mf)
    mf
  }),
  "xtx::design_frame(na.pass) + anyNA()" = quote({
    mf <- xtx::design_frame(tt, grid, xlev = xlev, na.action = na.pass)
    anyNA(mf)
    mf
  }))

units <- list(
  # ---- end to end
  list(id = "E1 lm (doc), unconditional", f = function()
    e2e("lm, 2,521 units, 84 coefs, 51 values, unconditional",
        quote(adrf(fit, treat = "logBLL")))),
  list(id = "E2 lm by Male", f = function()
    e2e("lm, by = ~Male", quote(adrf(fit, treat = "logBLL", by = ~Male)))),
  list(id = "E3 lm 201 values", f = function()
    e2e("lm, 201 values", quote(adrf(fit, treat = "logBLL", n = 201)), iters = 6)),
  list(id = "E4 lm 10x data", f = function()
    e2e("lm, 25,210 units (data x10)", quote(adrf(fit10, treat = "logBLL")), iters = 4)),
  list(id = "E5 glm logit", f = function()
    e2e("glm logit, 2,521 units, 32 coefs", quote(adrf(gfit, treat = "logBLL")))),
  list(id = "E6 lm HC3", f = function()
    e2e("lm, vcov = \"HC3\"", quote(adrf(fit, treat = "logBLL", vcov = "HC3")))),
  list(id = "E7 shift curve", f = function()
    e2e("shift_curve(), lm", quote(shift_curve(fit, treat = "logBLL")))),
  list(id = "E9 lm cluster", f = function()
    e2e("lm, cluster = ~cl (CR2)", quote(adrf(fit, treat = "logBLL", cluster = ~cl)))),
  list(id = "E10 lm 10x cluster", f = function()
    e2e("lm, 25,210 units, cluster = ~cl (CR2)", quote(adrf(fit10, treat = "logBLL", cluster = ~cl)),
        iters = 4)),
  list(id = "E8 bootstrap", f = function()
    e2e("lm, vcov = \"fwb\", R = 200",
        quote({set.seed(1); adrf(fit, treat = "logBLL", vcov = "fwb",
                                 fwb.args = list(R = 200, verbose = FALSE))}),
        variants = c("base", "dense", "grid"), iters = 3)),

  # ---- components
  list(id = "C1 model frame", f = function() {
    rbind(
      { p <- fast_pieces(fit, d)
        comp("model frame of the grid (2,521 x 51 rows)",
             frame_exprs, env = list2env(p)) },
      { p <- fast_pieces(fit10, d10)
        comp("model frame of the grid (25,210 x 51 rows)",
             frame_exprs, env = list2env(p), iters = 4) })
  }),
  list(id = "C2 model matrix", f = function() {
    ex <- list(
      "model.matrix() per value" = quote(for (r in rows) model.matrix(tt, data = mf[r, , drop = FALSE])),
      "as.matrix(design_matrix()) per value" = quote(for (r in rows) as.matrix(xtx::design_matrix(tt, data = mf[r, , drop = FALSE]))),
      "design_matrix() per value, no dense" = quote(for (r in rows) xtx::design_matrix(tt, data = mf[r, , drop = FALSE])),
      "design_matrix() of whole grid" = quote(xtx::design_matrix(tt, data = mf)))
    rbind(comp("build the matrix, 51 values (2,521 units)", ex, list2env(fast_pieces(fit, d))),
          comp("build the matrix, 51 values (25,210 units)", ex, list2env(fast_pieces(fit10, d10)), iters = 4))
  }),
  list(id = "C3 X b and gradient", f = function() {
    p <- fast_pieces(fit, d)
    e <- list2env(p)
    e$mms <- lapply(p$rows, function(r) model.matrix(p$tt, data = p$mf[r, , drop = FALSE]))
    e$D <- xtx::design_matrix(p$tt, data = p$mf)
    e$wg <- runif(length(p$val_id))
    e$wk <- split(e$wg, p$val_id)
    e$val <- p$val_id
    rbind(
      comp("X b over the grid (51 x 2,521 rows, 84 cols)",
           list("dense mm %*% b, per value" = quote(for (m in mms) drop(m %*% b)),
                "xtx D %*% b, whole grid" = quote(drop(D %*% b))), e, iters = 20),
      comp("gradient: weighted column sums by value",
           list("collapse::fsum(mm, g, w), per value" = quote(for (k in seq_along(mms)) fsum(mms[[k]], g = by, w = wk[[k]])),
                "xtx colSums(w * D, group =), whole grid" = quote(xtx::colSums(wg * D, group = val))), e, iters = 20))
  }),
  list(id = "C4 hat values", f = function() {
    ex <- list("X R^-1 from .qr_q1() (current)" = quote(.orig_hat_values(m, nobs(m))),
               "xtx::quadratic_diagonal()" = quote(with_variant("grid+hat", adrftools:::.hat_values(m, nobs(m)))))
    rbind(comp("HC2 hat values, lm (2,521 x 84)", ex, list2env(list(m = fit))),
          comp("HC2 hat values, lm (25,210 x 84)", ex, list2env(list(m = fit10)), iters = 4),
          comp("HC2 hat values, glm logit (2,521 x 32)", ex, list2env(list(m = gfit))))
  }),
  list(id = "C5 bootstrap replicate", f = function() {
    p <- fast_pieces(fit, d)
    e <- list2env(p)
    mms <- lapply(p$rows, function(r) model.matrix(p$tt, data = p$mf[r, , drop = FALSE]))
    tc <- Reduce(`|`, lapply(mms[-1], function(m) colSums(m != mms[[1]]) > 0))
    e$mm_fixed <- mms[[1]][, !tc, drop = FALSE]
    e$mm_treat <- lapply(mms, function(m) m[, tc, drop = FALSE])
    e$tc <- tc
    e$D <- xtx::design_matrix(p$tt, data = p$mf)
    rm(mms)
    rbind(
      comp("predictions in one bootstrap replicate",
           list("stored fixed/treatment columns (current)" = quote({
                  ef <- drop(mm_fixed %*% b[!tc]); bt <- b[tc]
                  unlist(lapply(mm_treat, function(m) ef + drop(m %*% bt)))}),
                "xtx D %*% b, whole grid" = quote(drop(D %*% b))), e, iters = 20),
      comp("bootstrap set-up (matrices stored once)",
           list("51 model.matrix() + column comparison (current)" = quote({
                  mms <- lapply(rows, function(r) model.matrix(tt, data = mf[r, , drop = FALSE]))
                  Reduce(`|`, lapply(mms[-1], function(m) colSums(m != mms[[1]]) > 0))}),
                "xtx design_matrix() of whole grid" = quote(xtx::design_matrix(tt, data = mf))), e, iters = 5),
      comp("refit of the model in one replicate (for scale)",
           list("lm.wfit() on 2,521 x 84" = quote(lm.wfit(X, y, w = rexp(nrow(X))))),
           list2env(list(X = model.matrix(fit), y = d$Math)), iters = 20))
  }),
  list(id = "C6 general path (betareg)", f = function() {
    db <- d
    db$y <- (db$Math + 0.5) / (max(db$Math) + 1)
    bfit <- betareg::betareg(y ~ poly(logBLL, 3) * Male + Age + Race + PIR | Age + PIR, data = db)
    n <- 51; ni <- nrow(db)
    vals <- seq(min(db$logBLL), max(db$logBLL), length.out = n)
    grid <- db[rep.int(seq_len(ni), n), ]
    grid$logBLL <- rep(vals, each = ni)
    val <- rep(seq_len(n), each = ni)
    e <- list2env(list(bfit = bfit, grid = grid, val = val, g = GRP(val),
                       w = rep(1, nrow(grid)), b = coef(bfit),
                       bm = coef(bfit, model = "mean"), lk = bfit$link$mean))
    # Check the analytic gradient against adrftools' numerical one
    with(e, {
      G_num <- adrftools:::.gradient(adrftools:::.mean_prediction, .x = b, model = bfit,
                                     data_grid = grid, type = "response", outcome = NULL,
                                     g = g, w = w, mean_fun = fmean)
      D <- xtx::design_matrix(bfit, newdata = grid, component = "mean")
      eta <- drop(D %*% bm)
      G_xtx <- xtx::colSums(lk$mu.eta(eta) * D, group = val) / tabulate(val)
      G_all <- cbind(G_xtx, matrix(0, n, length(b) - length(bm)))
      est_ok <- isTRUE(all.equal(fmean(lk$linkinv(eta), g = val),
                                 fmean(predict(bfit, grid, type = "response"), g = val),
                                 check.attributes = FALSE))
      cat(sprintf("betareg: estimates equal: %s; max |numeric - analytic gradient| = %.2g (max |gradient| %.2g)\n",
                  est_ok, max(abs(G_num - G_all)), max(abs(G_all))))
    })
    rbind(
      comp("betareg, 2,521 units, 16 coefs (13 mean), 51 values",
           list("adrf() end to end (current, general path)" = quote(suppressMessages(adrf(bfit, treat = "logBLL"))),
                "numerical gradient via get_predict() (current)" = quote(
                  adrftools:::.gradient(adrftools:::.mean_prediction, .x = b, model = bfit,
                                        data_grid = grid, type = "response", outcome = NULL,
                                        g = g, w = w, mean_fun = fmean)),
                "xtx design + analytic gradient (what-if)" = quote({
                  D <- xtx::design_matrix(bfit, newdata = grid, component = "mean")
                  eta <- drop(D %*% bm)
                  list(fmean(lk$linkinv(eta), g = val),
                       xtx::colSums(lk$mu.eta(eta) * D, group = val))
                })), e, iters = 3))
  })
)

smoke <- nzchar(Sys.getenv("SMOKE"))
if (smoke) {
  units <- Filter(function(u) sub(" .*", "", u$id) %in% c("E1", "E9", "C1", "C4"), units)
  out_file <- "results/smoke.rds"
}

pr <- prog_init(total = length(units), title = if (smoke) "xtx in adrftools: smoke" else "xtx in adrftools: benchmarks",
                unit = "benchmark", kind = "benchmark",
                root = "/Users/NoahGreifer/Dropbox/Research/R/adrftools/.progress-runs")
on.exit(prog_end(pr, "failed"), add = TRUE)

res <- list()
invisible(prog_lapply(pr, units, function(u) {
  r <- u$f()
  res[[u$id]] <<- r
  # Checkpoint after every unit: a killed run keeps every finished benchmark
  saveRDS(list(res = do.call(rbind, res), complete = FALSE, done = length(res),
               total = length(units)), out_file)
  print(r, digits = 3, row.names = FALSE)
  r
}, label = function(u) u$id))

saveRDS(list(res = do.call(rbind, res), complete = TRUE, done = length(res),
             total = length(units)), out_file)
on.exit()
prog_end(pr, "done")
