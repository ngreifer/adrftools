# Sample output of the posterior omnibus prototype (posterior_omnibus.R) on
# Bayesian fits with known and unknown truths. Run from the package root:
#   script -q /dev/null Rscript _dev/posterior-omnibus/examples.R < /dev/null
# Writes the fitted effect curves to results.rds after each example and the
# printed output to sample-output.txt.

suppressMessages(devtools::load_all(quiet = TRUE))
source("_dev/posterior-omnibus/posterior_omnibus.R")
source(file.path(Sys.getenv("HOME"), ".config/agents/skills/live-progress/assets/progress.R"))

out_dir <- "_dev/posterior-omnibus"

set.seed(20261216)

# Treatment depends on the covariates; the effect of A on Y is f(A)
sim_data <- function(n, f) {
  X1 <- rnorm(n)
  X2 <- rnorm(n)
  A <- .6 * X1 - .4 * X2 + rnorm(n)
  Y <- f(A) + X1 + .5 * X2 + rnorm(n, sd = 2)

  data.frame(Y, A, X1, X2)
}

d_flat <- sim_data(500, function(a) 0)
d_linear <- sim_data(500, function(a) .5 * a)
d_curved <- sim_data(500, function(a) .4 * a^2)

stan_fit <- function(d) {
  rstanarm::stan_glm(Y ~ splines::ns(A, 4) + X1 + X2, data = d,
                     chains = 2, iter = 2000, refresh = 0, seed = 1)
}

bart_fit <- function(d) {
  dbarts::bart2(Y ~ A + X1 + X2, data = d, keepTrees = TRUE, verbose = FALSE,
                n.chains = 2, n.samples = 1000, n.burn = 500, seed = 1)
}

examples <- list(
  list(name = "stan_glm, true ADRF flat",
       run = function() {
         a <- adrf(stan_fit(d_flat), treat = "A", n = 31)
         list(adrf = a,
              tests = list(flat = posterior_omnibus(a, "flat")))
       }),
  list(name = "stan_glm, true ADRF linear (slope .5)",
       run = function() {
         a <- adrf(stan_fit(d_linear), treat = "A", n = 31)
         list(adrf = a,
              tests = list(flat = posterior_omnibus(a, "flat"),
                           linear = posterior_omnibus(a, "linear")))
       }),
  list(name = "stan_glm, true ADRF quadratic (.4 A^2)",
       run = function() {
         a <- adrf(stan_fit(d_curved), treat = "A", n = 31)
         list(adrf = a,
              tests = list(flat = posterior_omnibus(a, "flat"),
                           linear = posterior_omnibus(a, "linear"),
                           flat_empirical = posterior_omnibus(a, "flat",
                                                              integrate = "empirical")))
       }),
  list(name = "stan_glm logistic, nhanes3lead, P(Block >= 12) by Male",
       run = function() {
         fit <- rstanarm::stan_glm(I(Block >= 12) ~ splines::ns(logBLL, 3) * Male +
                                     Age + Race + PIR + NICU + Smoke_Pregnant,
                                   data = nhanes3lead, family = binomial,
                                   chains = 2, iter = 2000, refresh = 0, seed = 1)
         a <- adrf(fit, treat = "logBLL", by = ~Male, n = 31)
         list(adrf = a,
              tests = list(flat = posterior_omnibus(a, "flat"),
                           linear_transformed = posterior_omnibus(a, "linear"),
                           linear_untransformed = posterior_omnibus(a, "linear",
                                                                    transform = FALSE),
                           contrast_zero = posterior_omnibus(curve_contrast(a))))
       }),
  list(name = "BART (dbarts), true ADRF flat",
       run = function() {
         a <- adrf(bart_fit(d_flat), treat = "A", data = d_flat, n = 31)
         list(adrf = a,
              tests = list(flat = posterior_omnibus(a, "flat")))
       }),
  list(name = "BART (dbarts), true ADRF quadratic (.4 A^2)",
       run = function() {
         a <- adrf(bart_fit(d_curved), treat = "A", data = d_curved, n = 31)
         list(adrf = a,
              tests = list(flat = posterior_omnibus(a, "flat"),
                           linear = posterior_omnibus(a, "linear")))
       })
)

pr <- prog_init(total = length(examples), title = "Posterior omnibus prototype examples",
                unit = "example", kind = "batch")
on.exit(prog_end(pr, "failed"), add = TRUE)

results <- list()

for (k in seq_along(examples)) {
  ex <- examples[[k]]

  results[[ex$name]] <- prog_do(pr, i = k, f = function(i) ex$run(), label = ex$name)

  saveRDS(list(results = results, complete = FALSE,
               done = k, total = length(examples)),
          file.path(out_dir, "results.rds"))
}

saveRDS(list(results = results, complete = TRUE,
             done = length(examples), total = length(examples)),
        file.path(out_dir, "results.rds"))

txt <- utils::capture.output({
  for (nm in names(results)) {
    cat("=====", nm, "=====\n\n")

    for (tn in names(results[[nm]]$tests)) {
      cat("--", tn, "--\n")
      print(results[[nm]]$tests[[tn]])
      cat("\n")
    }
  }
})

writeLines(txt, file.path(out_dir, "sample-output.txt"))
cat(txt, sep = "\n")

on.exit()
prog_end(pr, "done")
