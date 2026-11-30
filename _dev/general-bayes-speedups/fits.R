# Fits representative general-path and Bayesian models on nhanes3lead and saves
# each to FIT_DIR (one .rds per model; existing ones are kept).
# Usage: FIT_DIR=<dir> Rscript fits.R
suppressMessages(pkgload::load_all("/Users/NoahGreifer/Dropbox/Research/R/adrftools", quiet = TRUE))
source("/Users/NoahGreifer/.claude/skills/live-progress/assets/progress.R")

fit_dir <- Sys.getenv("FIT_DIR")
stopifnot(nzchar(fit_dir), dir.exists(fit_dir))

d <- nhanes3lead
d$y01 <- (d$Math + 0.5) / (max(d$Math) + 1)
d$hi <- as.integer(d$Math > median(d$Math))
d$Mcat <- cut(d$Math, c(-Inf, 6, 9, 12, Inf), labels = c("low", "mid", "high", "top"), ordered_result = TRUE)

f_lin <- ~ splines::ns(logBLL, 4) * Male + Age + Race + PIR

fits <- list(
  betareg = function() betareg::betareg(y01 ~ splines::ns(logBLL, 4) * Male + Age + Race + PIR | PIR, data = d),
  gam = function() mgcv::gam(Math ~ s(logBLL) + s(PIR) + s(Age) + Male + Race + Enough_Food, data = d),
  polr = function() MASS::polr(Mcat ~ splines::ns(logBLL, 4) * Male + Age + Race + PIR, data = d, Hess = TRUE),
  # No interaction with the spline: predict.fixest() is wrong for interacted
  # data-dependent bases (fixest 0.14.2), even on the training data
  feols = function() fixest::feols(Math ~ splines::ns(logBLL, 4) + Male + Age + PIR | Race, data = d),
  stan_glm = function() rstanarm::stan_glm(update(f_lin, Math ~ .), data = d, chains = 2, iter = 1000,
                                           refresh = 0, seed = 1),
  stan_glm_logit = function() rstanarm::stan_glm(update(f_lin, hi ~ .), data = d, family = binomial(),
                                                 chains = 2, iter = 1000, refresh = 0, seed = 1),
  brms = function() brms::brm(Math ~ splines::ns(logBLL, 4) * Male + Age + Race + PIR, data = d,
                              chains = 2, iter = 1000, refresh = 0, seed = 1, silent = 2,
                              backend = "rstan"),
  bartisan = function() { set.seed(1); bartisan::bartisan(Math ~ logBLL + Male + Age + Race + PIR, data = d) },
  dbarts = function() { set.seed(1); dbarts::bart2(Math ~ logBLL + Male + Age + Race + PIR, data = d,
                                                   keepTrees = TRUE, verbose = FALSE, n.chains = 2) },
  stan4bart = function() suppressWarnings(stan4bart::stan4bart(Math ~ bart(logBLL + Age + PIR) + Male + Race,
                                                               data = d, chains = 2, iter = 1000, verbose = -1,
                                                               seed = 1, bart_args = list(keepTrees = TRUE)))
)

todo <- names(fits)[!file.exists(file.path(fit_dir, paste0(names(fits), ".rds")))]

pr <- prog_init(total = length(todo), title = "general/Bayes speedups: fits", unit = "fit",
                kind = "fits", root = "/Users/NoahGreifer/Dropbox/Research/R/adrftools/.progress-runs")
on.exit(prog_end(pr, "failed"), add = TRUE)
invisible(prog_lapply(pr, todo, function(nm) {
  t <- system.time(fit <- fits[[nm]]())[["elapsed"]]
  saveRDS(fit, file.path(fit_dir, paste0(nm, ".rds")))
  cat(sprintf("%s fitted in %.1f s\n", nm, t))
  TRUE
}, label = function(nm) nm))
saveRDS(d, file.path(fit_dir, "data.rds"))
on.exit()
prog_end(pr, "done")
