# The unconditional variance treats the model weights as sampling weights, so
# multiplying them by a constant must leave the estimates and their standard
# errors unchanged. Each model is fit with the weights multiplied by 1, 7.3,
# and 0.13, because some of the errors this guards against appeared only when
# the weights summed to more than the number of units and others only when
# they summed to less.

skip_on_cran()

d_w <- transform(nhanes3lead,
                 w = MEC_wt / mean(MEC_wt),
                 M3 = cut(Math, 3, labels = c("lo", "mid", "hi")),
                 bin = as.integer(Math > median(Math)),
                 cnt = round(Math),
                 Math1 = Math + 1,
                 Mprop = (Math + 1) / (max(Math) + 2),
                 cl = rep_len(seq_len(40L), nrow(nhanes3lead)))
d_w$Mo <- ordered(d_w$M3)

weight_scales <- c(1, 7.3, 0.13)

# Fits `model` to `d`, whose weights are in `wk` and are `k` times `w`
fit_weighted <- function(model, d, k) {
  f <- Math ~ logBLL + Male + PIR

  switch(model,
         lm = lm(f, data = d, weights = wk),
         glm_binomial = glm(bin ~ logBLL + Male + PIR, data = d, weights = wk,
                            family = binomial()),
         glm_quasibinomial = glm(bin ~ logBLL + Male + PIR, data = d,
                                 weights = wk, family = quasibinomial()),
         glm_poisson = glm(cnt ~ logBLL + Male + PIR, data = d, weights = wk,
                           family = poisson()),
         glm_gamma = glm(Math1 ~ logBLL + Male + PIR, data = d, weights = wk,
                         family = Gamma("log")),
         glm.nb = MASS::glm.nb(cnt ~ logBLL + Male + PIR, data = d,
                               weights = wk),
         rlm = MASS::rlm(f, data = d, weights = wk),
         rlm_case = MASS::rlm(f, data = d, weights = wk, wt.method = "case"),
         rlm_bisquare = MASS::rlm(f, data = d, weights = wk,
                                  psi = MASS::psi.bisquare, maxit = 100),
         polr = MASS::polr(Mo ~ logBLL + Male + PIR, data = d, weights = wk,
                           Hess = TRUE),
         multinom = nnet::multinom(M3 ~ logBLL + Male + PIR, data = d,
                                   weights = wk, trace = FALSE,
                                   reltol = 1e-12),
         clm = ordinal::clm(Mo ~ logBLL + Male + PIR, data = d, weights = wk),
         betareg = betareg::betareg(Mprop ~ logBLL + Male + PIR, data = d,
                                    weights = wk),
         gam = mgcv::gam(Math ~ s(logBLL) + Male + PIR, data = d, weights = wk),
         # With the weights as frequency weights, the same fit needs the
         # smoothing parameter multiplied by the same constant
         gam_binomial = mgcv::gam(bin ~ s(logBLL) + Male + PIR, data = d,
                                  weights = wk, family = binomial(),
                                  sp = 0.05 * k),
         gam_gamma = mgcv::gam(Math1 ~ s(logBLL) + Male + PIR, data = d,
                               weights = wk, family = Gamma("log")),
         bam = mgcv::bam(Math ~ s(logBLL) + Male + PIR, data = d, weights = wk),
         feols = fixest::feols(f, data = d, weights = ~wk),
         feglm = fixest::feglm(bin ~ logBLL + Male + PIR, data = d,
                               weights = ~wk, family = "logit"),
         lm_robust = estimatr::lm_robust(f, data = d, weights = wk),
         fastglm = fastglm::fastglm(bin ~ logBLL + Male + PIR, data = d,
                                    weights = wk, family = binomial()),
         fastglm_multinom = fastglm::fastglm_multinom(M3 ~ logBLL + Male + PIR,
                                                      data = d, weights = wk,
                                                      tol = 1e-12),
         glm_weightit = WeightIt::glm_weightit(bin ~ logBLL + Male + PIR,
                                               data = d, weights = wk,
                                               family = binomial()),
         ordinal_weightit = WeightIt::ordinal_weightit(Mo ~ logBLL + Male + PIR,
                                                       data = d, weights = wk),
         multinom_weightit = WeightIt::multinom_weightit(M3 ~ logBLL + Male + PIR,
                                                         data = d, weights = wk),
         svyglm = survey::svyglm(f, design = survey::svydesign(ids = ~1,
                                                               weights = ~wk,
                                                               data = d)))
}

# The ADRF from the fit with the weights multiplied by each of `weight_scales`
adrf_at_scales <- function(model, ...) {
  lapply(weight_scales, function(k) {
    d <- transform(d_w, wk = w * k)

    # Some fits warn about non-integer weights or slow convergence
    fit <- suppressWarnings(fit_weighted(model, d, k))

    suppressMessages(adrf(fit, treat = "logBLL", n = 3, range = c(0, 2),
                          data = d, ...))
  })
}

# Closed-form fits agree to rounding error. Iterative fits stop at different
# points for different scales of the weights, and the working weights stored
# by glm() and similar fits are those of the last iteration but one, so the
# standard errors agree only to about the size of the last step (up to 7e-6
# for feglm() and nnet::multinom()). The errors these tests guard against
# changed the standard errors by 0.1% or more.
weight_cases <- patrick::cases(
  list(model = "lm", pkg = "stats", ver = "0", tol = 1e-8),
  list(model = "glm_binomial", pkg = "stats", ver = "0", tol = 1e-5),
  list(model = "glm_quasibinomial", pkg = "stats", ver = "0", tol = 1e-5),
  list(model = "glm_poisson", pkg = "stats", ver = "0", tol = 1e-5),
  list(model = "glm_gamma", pkg = "stats", ver = "0", tol = 1e-5),
  list(model = "glm.nb", pkg = "MASS", ver = "0", tol = 1e-5),
  list(model = "rlm", pkg = "MASS", ver = "0", tol = 1e-6),
  list(model = "rlm_case", pkg = "MASS", ver = "0", tol = 1e-6),
  list(model = "rlm_bisquare", pkg = "MASS", ver = "0", tol = 1e-6),
  # polr() converges only to about 1e-5 in the estimates
  list(model = "polr", pkg = "MASS", ver = "0", tol = 1e-3),
  list(model = "multinom", pkg = "nnet", ver = "0", tol = 1e-4),
  list(model = "clm", pkg = "ordinal", ver = "0", tol = 1e-5),
  list(model = "betareg", pkg = "betareg", ver = "0", tol = 1e-6),
  list(model = "gam", pkg = "mgcv", ver = "0", tol = 1e-6),
  list(model = "gam_binomial", pkg = "mgcv", ver = "0", tol = 1e-6),
  list(model = "gam_gamma", pkg = "mgcv", ver = "0", tol = 1e-6),
  list(model = "bam", pkg = "mgcv", ver = "0", tol = 1e-6),
  list(model = "feols", pkg = "fixest", ver = "0", tol = 1e-8),
  list(model = "feglm", pkg = "fixest", ver = "0", tol = 1e-4),
  list(model = "lm_robust", pkg = "estimatr", ver = "2.1.0", tol = 1e-8),
  list(model = "fastglm", pkg = "fastglm", ver = "0", tol = 1e-6),
  list(model = "fastglm_multinom", pkg = "fastglm", ver = "0.1.5", tol = 1e-5),
  list(model = "glm_weightit", pkg = "WeightIt", ver = "0", tol = 1e-5),
  list(model = "ordinal_weightit", pkg = "WeightIt", ver = "0", tol = 1e-4),
  list(model = "multinom_weightit", pkg = "WeightIt", ver = "0", tol = 1e-4),
  list(model = "svyglm", pkg = "survey", ver = "0", tol = 1e-8)
)

test_that("the unconditional variance does not depend on the scale of the weights", {
  skip_if_not_installed("patrick")

  patrick::with_parameters_test_that(
    "{model}",
    {
      skip_if_not_installed(pkg, ver)

      a <- adrf_at_scales(model)

      expect_identical(as.vector(attr(a[[1L]], ".vcov_type")), "unconditional")

      for (a_k in a[-1L]) {
        expect_equal(get_est(a_k), get_est(a[[1L]]), tolerance = tol)
        expect_equal(sqrt(diag(get_vcov(a_k))), sqrt(diag(get_vcov(a[[1L]]))),
                     tolerance = tol)
      }
    },
    .cases = weight_cases
  )
})

# With `cluster`, the CR2 adjustment is used for lm() and glm() fits and the
# CR1 adjustment, whose factor involves the number of units, for the others
test_that("the cluster-robust unconditional variance does not depend on the scale of the weights", {
  skip_if_not_installed("patrick")

  patrick::with_parameters_test_that(
    "{model}",
    {
      skip_if_not_installed(pkg, ver)

      a <- adrf_at_scales(model, cluster = ~cl)

      expect_true(isTRUE(attr(attr(a[[1L]], ".vcov_type"), "clustered")))

      for (a_k in a[-1L]) {
        expect_equal(sqrt(diag(get_vcov(a_k))), sqrt(diag(get_vcov(a[[1L]]))),
                     tolerance = tol)
      }
    },
    .cases = weight_cases[weight_cases$model %in% c("lm", "glm_binomial", "rlm",
                                                    "polr", "multinom", "clm",
                                                    "gam", "feols"), ]
  )
})

test_that("the influence of a weighted rlm() fit is that of the regression it solves", {
  skip_if_not_installed("MASS")
  skip_if_not_installed("sandwich")

  # With wt.method = "inv.var" (the default), rlm() fits the regression of
  # sqrt(w) * y on sqrt(w) * x without weights, to which sandwich's methods
  # apply
  fit <- MASS::rlm(Math ~ logBLL + Male + PIR, data = d_w, weights = w)

  X <- stats::model.matrix(fit) * sqrt(d_w$w)
  fit_t <- MASS::rlm(X, sqrt(d_w$w) * d_w$Math)

  expect_equal(unname(stats::coef(fit_t)), unname(stats::coef(fit)),
               tolerance = 1e-10)

  eb <- adrftools:::.rlm_estfun_bread(fit)

  expect_equal(tcrossprod(eb$ef, eb$br),
               tcrossprod(sandwich::estfun(fit_t), sandwich::bread(fit_t)),
               tolerance = 1e-10, ignore_attr = TRUE)

  # Without weights, it is sandwich's
  fit_u <- MASS::rlm(Math ~ logBLL + Male + PIR, data = d_w)
  eb_u <- adrftools:::.rlm_estfun_bread(fit_u)

  expect_equal(tcrossprod(eb_u$ef, eb_u$br),
               tcrossprod(sandwich::estfun(fit_u), sandwich::bread(fit_u)),
               tolerance = 1e-12, ignore_attr = TRUE)
})

