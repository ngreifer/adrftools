# Posterior draws of the ADRF for Bayesian GLMs from the model matrix and the
# coefficient draws, against adrf()'s per-value posterior_epred() calls.
# Usage: FIT_DIR=<dir> Rscript bayes_linear.R   (fits from fits.R)
suppressMessages(pkgload::load_all("/Users/NoahGreifer/Dropbox/Research/R/adrftools", quiet = TRUE))
library(collapse)
for (pkg in c("rstanarm", "brms")) loadNamespace(pkg)

fit_dir <- Sys.getenv("FIT_DIR")
d <- readRDS(file.path(fit_dir, "data.rds"))
out_file <- "results/bayes_linear.rds"

# Draws of the mean prediction at each value (rows: draws, columns: values)
# from the model matrix of the counterfactual data and the coefficient draws.
# With an identity link, the mean of X_k b over units is colMeans(X_k) b, so
# only the column means of the model matrix are needed.
linear_draws <- function(fit, vals) {
  if (inherits(fit, "brmsfit")) {
    B <- as.matrix(fit, variable = paste0("b_", rownames(brms::fixef(fit))))
    colnames(B) <- sub("^b_", "", colnames(B))
    tt <- delete.response(terms(brms::brmsterms(fit$formula)$dpars$mu$fe))
    linkinv <- brms:::inv_link
    link <- fit$family$link
    inv <- function(eta) linkinv(eta, link)
    mf0 <- model.frame(tt, d)
  }
  else {
    B <- as.matrix(fit)[, names(rstanarm::fixef(fit)), drop = FALSE]
    tt <- delete.response(terms(fit))
    inv <- fit$family$linkinv
    link <- fit$family$link
  }
  # predvars of the training frame fix the bases (ns(), poly()) to the fit's
  tt <- terms(model.frame(tt, d))
  vapply(vals, function(a) {
    nd <- d
    nd$logBLL <- a
    X <- model.matrix(tt, model.frame(tt, nd))
    colnames(X)[colnames(X) == "(Intercept)"] <- "Intercept"
    colnames(B)[colnames(B) == "(Intercept)"] <- "Intercept"
    # brms strips punctuation from coefficient names (splines::nslogBLL41 for
    # splines::ns(logBLL, 4)1) but keeps model.matrix()'s column order
    if (inherits(fit, "brmsfit")) {
      stopifnot(ncol(X) == ncol(B))
      colnames(X) <- colnames(B)
    }
    X <- X[, colnames(B), drop = FALSE]
    if (identical(link, "identity")) drop(B %*% colMeans(X))
    else colMeans(inv(X %*% t(B)))
  }, numeric(nrow(B)))
}

current_draws <- function(fit, vals) {
  md <- process_model_data(fit, d)
  ni <- nrow(md)
  vapply(vals, function(a) {
    .posterior_means_at(a, model = fit, model_data = md, treat = "logBLL", type = "response",
                        outcome = NULL, g = GRP(rep(1L, ni)), w = rep(1, ni), mean_fun = fmean) |>
      drop()
  }, numeric(ndraws(fit)))
}

ndraws <- function(fit) if (inherits(fit, "brmsfit")) brms::ndraws(fit) else nrow(as.matrix(fit))

res <- do.call(rbind, lapply(c("stan_glm", "stan_glm_logit", "brms"), function(m) {
  fit <- readRDS(file.path(fit_dir, paste0(m, ".rds")))
  do.call(rbind, lapply(c(11L, 51L), function(n) {
    vals <- seq(min(d$logBLL), max(d$logBLL), length.out = n)
    t_cur <- system.time(cur <- current_draws(fit, vals))[["elapsed"]]
    t_lin <- system.time(lin <- linear_draws(fit, vals))[["elapsed"]]
    data.frame(model = m, values = n, draws = nrow(cur), current_s = t_cur, linear_s = t_lin,
               max_abs_diff = max(abs(unname(cur) - unname(lin))))
  }))
}))
saveRDS(res, out_file)
print(res, digits = 3, row.names = FALSE)
