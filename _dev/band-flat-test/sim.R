# Size and power of the band-inversion test of a flat ADRF against the
# generalized chi-squared test of summary.effect_curve(), the sup-t test on the
# residuals, and the Mahalanobis test, on the DGP of the earlier simulation.
# Run from the package root (submitted to pueue):
#   script -q /dev/null Rscript _dev/band-flat-test/sim.R < /dev/null

pkg_root <- normalizePath(".")

suppressMessages(devtools::load_all(pkg_root, quiet = TRUE))
source("_dev/band-flat-test/band_tests.R")
source(file.path(Sys.getenv("HOME"), ".config/agents/skills/live-progress/assets/progress.R"))

out_dir <- "_dev/band-flat-test"
n_rep <- 1000L

grid <- expand.grid(rep = seq_len(n_rep), n = c(200L, 1000L), delta = c(0, .15))

one_rep <- function(i) {
  if (!exists(".attr", mode = "function")) {
    suppressMessages(devtools::load_all(pkg_root, quiet = TRUE))
  }

  d <- gen_dat(grid$n[i], grid$delta[i])
  a <- fit_adrf(d)

  est <- .attr(a, ".est")
  V <- .attr(a, ".vcov")
  w <- get_trapezoidal_w(.attr(a, ".values"))

  c(i = i,
    chisq_gen = summary(a)$p.value,
    band_wald = band_flat_wald(est, V)$p,
    supt_resid_wald = supt_resid_wald(est, V, w),
    mahalanobis = unname(mahalanobis_flat(est, V, w)["p"]),
    level_share = level_share(V, w))
}

set.seed(20261216)

pr <- prog_init(total = nrow(grid), title = "Band-inversion flat test: size and power",
                unit = "replicate", kind = "simulation")
on.exit(prog_end(pr, "failed"), add = TRUE)

res <- prog_parallel(pr, seq_len(nrow(grid)), one_rep,
                     label = function(i) sprintf("n = %d, delta = %s, rep %d",
                                                 grid$n[i], grid$delta[i], grid$rep[i]),
                     checkpoint = file.path(out_dir, "sim"))

res <- do.call("rbind", res) |>
  as.data.frame()

res <- cbind(grid[res$i, c("n", "delta")], res)

saveRDS(list(res = res, complete = TRUE, done = nrow(res), total = nrow(grid)),
        file.path(out_dir, "sim-results.rds"))

tests <- c("chisq_gen", "band_wald", "supt_resid_wald", "mahalanobis")

rej <- lapply(c(.05, .10), function(alpha) {
  aggregate(res[tests] < alpha, by = res[c("n", "delta")], FUN = mean) |>
    cbind(alpha = alpha)
}) |>
  do.call(what = "rbind")

print(rej, digits = 3)

on.exit()
prog_end(pr, "done")
