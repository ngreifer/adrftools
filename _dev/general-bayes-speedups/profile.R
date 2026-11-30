# Where the time goes in adrf() for models on the general and Bayesian paths.
# Usage: FIT_DIR=<dir> Rscript profile.R   (fits from fits.R)
suppressMessages(pkgload::load_all("/Users/NoahGreifer/Dropbox/Research/R/adrftools", quiet = TRUE))
source("/Users/NoahGreifer/.claude/skills/live-progress/assets/progress.R")

fit_dir <- Sys.getenv("FIT_DIR")

# Methods such as vcov.gam() are registered only when the model's package is
# loaded, which readRDS() does not do
for (pkg in c("betareg", "mgcv", "MASS", "fixest", "rstanarm", "brms", "bartisan", "dbarts", "stan4bart")) {
  loadNamespace(pkg)
}

# stan4bart keeps its trees behind an external pointer that does not survive
# saveRDS(), so it is fitted here
load_fit <- function(m) {
  if (m == "stan4bart") {
    suppressWarnings(stan4bart::stan4bart(Math ~ bart(logBLL + Age + PIR) + Male + Race,
                                          data = d, chains = 2, iter = 1000, verbose = -1,
                                          seed = 1, bart_args = list(keepTrees = TRUE)))
  }
  else {
    readRDS(file.path(fit_dir, paste0(m, ".rds")))
  }
}
d <- readRDS(file.path(fit_dir, "data.rds"))
dir.create("results", showWarnings = FALSE)
out_file <- Sys.getenv("OUT", "results/profile.rds")

models <- c(general = c("betareg", "gam", "polr", "feols"),
            bayes = c("stan_glm", "stan_glm_logit", "brms", "bartisan", "dbarts", "stan4bart"))
only <- Sys.getenv("MODELS")
if (nzchar(only)) {
  keep <- models %in% strsplit(only, ",")[[1]]
  models <- models[keep]
}
path_of <- setNames(sub("[0-9]+$", "", names(models)), models)

# Fewer grid points for the Bayesian models, whose cost is per grid point
n_of <- function(m) if (path_of[[m]] == "bayes") 11L else 51L

profile_one <- function(m) {
  fit <- load_fit(m)
  n <- n_of(m)
  run <- function(...) suppressMessages(suppressWarnings(adrf(fit, treat = "logBLL", n = n, data = d, ...)))

  run()  # warm-up (compiles, caches)
  t_full <- system.time(a <- run())[["elapsed"]]
  t_none <- system.time(run(vcov = "none"))[["elapsed"]]

  prof <- tempfile()
  Rprof(prof, interval = 0.005)
  run()
  Rprof(NULL)
  s <- summaryRprof(prof)

  p <- tryCatch(length(marginaleffects::get_coef(fit)), error = function(e) NA_integer_)
  list(model = m, path = path_of[[m]], n = n, p = p, t_full = t_full, t_none = t_none,
       vcov_type = as.character(attr(a, ".vcov_type")),
       by_total = head(s$by.total[, c("total.time", "total.pct")], 40),
       by_self = head(s$by.self[, c("self.time", "self.pct")], 25))
}

pr <- prog_init(total = length(models), title = "general/Bayes speedups: profiles", unit = "model",
                kind = "benchmark", root = "/Users/NoahGreifer/Dropbox/Research/R/adrftools/.progress-runs")
on.exit(prog_end(pr, "failed"), add = TRUE)
res <- if (file.exists(out_file)) readRDS(out_file)$res else list()
invisible(prog_lapply(pr, unname(models), function(m) {
  r <- profile_one(m)
  res[[m]] <<- r
  saveRDS(list(res = res, complete = FALSE), out_file)
  cat(sprintf("\n===== %s (%s path, %d values, %s coefs): %.2f s with %s, %.2f s with vcov = \"none\"\n",
              m, r$path, r$n, r$p, r$t_full, r$vcov_type, r$t_none))
  print(r$by_self[1:12, ])
  r
}, label = function(m) m))
saveRDS(list(res = res, complete = TRUE), out_file)
on.exit()
prog_end(pr, "done")
