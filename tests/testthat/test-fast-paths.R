# Analytic gradients of the mean predictions for models on the general path
# (R/fast_paths.R) are used only when they reproduce the model's own
# predictions, and the numerical gradient is used otherwise. The fast path
# must give the same variance as the numerical gradient, and every way the
# shortcut can fail must lead back to the numerical gradient with the same
# result as when the shortcut is turned off. The Bayesian shortcut is tested in
# test-integration-bayes.R.
#
# The XtX path (R/xtx_general.R), which computes the predictions and their
# gradient for some of these models without the shortcuts tested here, is
# turned off; it is tested in test-xtx.R.
withr::local_options(adrftools.xtx = FALSE)

d_fast <- transform(nhanes3lead,
                    y01 = (Math + .5) / 31,
                    B3 = cut(Block, 3, labels = c("lo", "mid", "hi")))

fit_general <- function(model) {
  switch(model,
         gam = mgcv::gam(Math ~ s(logBLL) + s(PIR) + Male, data = d_fast),
         gam_logit = mgcv::gam(I(Block >= 12) ~ s(logBLL) + PIR + Male,
                               data = d_fast, family = stats::binomial),
         betareg = betareg::betareg(y01 ~ splines::ns(logBLL, 3) * Male + PIR | PIR,
                                    data = d_fast),
         polr = MASS::polr(ordered(B3) ~ splines::ns(logBLL, 3) + Male + PIR,
                           data = d_fast, Hess = TRUE),
         polr_probit = MASS::polr(ordered(B3) ~ logBLL + Male + PIR, data = d_fast,
                                  Hess = TRUE, method = "probit"),
         polr_cloglog = MASS::polr(ordered(B3) ~ logBLL + Male + PIR, data = d_fast,
                                   Hess = TRUE, method = "cloglog"),
         polr_loglog = MASS::polr(ordered(B3) ~ logBLL + Male + PIR, data = d_fast,
                                  Hess = TRUE, method = "loglog"),
         polr_cauchit = MASS::polr(ordered(B3) ~ logBLL + Male + PIR, data = d_fast,
                                   Hess = TRUE, method = "cauchit"),
         feols = fixest::feols(Math ~ splines::ns(logBLL, 3) + Male + PIR | Race,
                               data = d_fast))
}

# Checks that adrf() on `fit` uses the analytic gradient, which passes its
# check, and that it gives the variance of the numerical gradient; `...` are
# passed to adrf()
expect_analytic_gradient <- function(fit, ...) {
  make <- function() {
    suppressMessages(adrf(fit, treat = "logBLL", n = 5, ...))
  }

  checks <- call_recorder()
  numerical <- call_counter()
  a <- run_mocked(make, .jacobian_matches = checks$wrap,
                  .gradient = numerical$wrap)

  # The analytic gradient passed its check, so no numerical gradient
  expect_identical(checks$values(), list(TRUE))
  expect_identical(numerical$count(), 0L)

  # Against the numerical gradient by Richardson extrapolation, which is
  # accurate to far below the error of the central differences adrf()
  # otherwise uses
  richardson <- function(orig) {
    force(orig)

    function(...) {
      orig(..., .method = "richardson")
    }
  }

  b <- run_mocked(make, .analytic_gradient = no_shortcut,
                  .gradient = richardson)

  expect_equal(get_est(a), get_est(b), tolerance = 1e-10)
  expect_equal(get_vcov(a), get_vcov(b), tolerance = 1e-6)
}

test_that("analytic gradients give the variance of the numerical gradient", {
  skip_if_not_installed("patrick")

  patrick::with_parameters_test_that(
    "{model}, {vcov} variance, outcome = '{outcome}', by = {by}",
    {
      skip_if_not_installed(pkg)

      expect_analytic_gradient(fit_general(model), vcov = vcov,
                               outcome = if (nzchar(outcome)) strsplit(outcome, ",")[[1L]],
                               by = if (by) ~Male)
    },
    .cases = patrick::cases(
      list(model = "gam", pkg = "mgcv", vcov = "unconditional", outcome = "", by = FALSE),
      list(model = "gam", pkg = "mgcv", vcov = "conditional", outcome = "", by = TRUE),
      list(model = "gam_logit", pkg = "mgcv", vcov = "unconditional", outcome = "", by = FALSE),
      list(model = "betareg", pkg = "betareg", vcov = "unconditional", outcome = "", by = TRUE),
      list(model = "betareg", pkg = "betareg", vcov = "conditional", outcome = "", by = FALSE),
      list(model = "polr", pkg = "MASS", vcov = "unconditional", outcome = "", by = FALSE),
      # A subset of the categories, out of order
      list(model = "polr", pkg = "MASS", vcov = "conditional", outcome = "hi,lo", by = TRUE),
      list(model = "polr_probit", pkg = "MASS", vcov = "unconditional", outcome = "", by = FALSE),
      list(model = "feols", pkg = "fixest", vcov = "unconditional", outcome = "", by = FALSE),
      list(model = "feols", pkg = "fixest", vcov = "conditional", outcome = "", by = TRUE)
    )
  )
})

test_that("analytic gradients on the link scale and with other links give the variance of the numerical gradient", {
  skip_if_not_installed("patrick")

  patrick::with_parameters_test_that(
    "{model}, type = '{type}'",
    {
      skip_if_not_installed(pkg)

      expect_analytic_gradient(fit_general(model), type = if (nzchar(type)) type)
    },
    .cases = patrick::cases(
      list(model = "gam_logit", pkg = "mgcv", type = "link"),
      list(model = "betareg", pkg = "betareg", type = "link"),
      list(model = "polr_cloglog", pkg = "MASS", type = ""),
      list(model = "polr_cauchit", pkg = "MASS", type = "")
    )
  )
})

test_that("an analytic gradient that does not match the predictions falls back to the numerical gradient", {
  skip_if_not_installed("patrick")
  skip_if_not_installed("betareg")
  skip_if_not_installed("MASS")

  # Proposals with planted errors, each made from the correct one. The weakest
  # coefficient is the one whose column of the gradient is smallest, which is
  # the hardest to catch.
  weakest <- function(grad) {
    norms <- sqrt(colSums(grad^2))
    which(norms == min(norms[norms > 0]))[1L]
  }

  corruptions <- list(
    drop_weakest = function(prop) {
      prop$grad[, weakest(prop$grad)] <- 0
      prop
    },
    weakest_1pct = function(prop) {
      j <- weakest(prop$grad)
      prop$grad[, j] <- 1.01 * prop$grad[, j]
      prop
    },
    swap_columns = function(prop) {
      k <- which(colSums(abs(prop$grad)) > 0)[1:2]
      prop$grad[, k] <- prop$grad[, rev(k)]
      prop
    },
    one_prediction_off = function(prop) {
      prop$pred[1L] <- prop$pred[1L] + 1e-6 * max(abs(prop$pred))
      prop
    }
  )

  patrick::with_parameters_test_that(
    "{model}: {corruption}",
    {
      fit <- fit_general(model)

      make <- function() {
        suppressMessages(adrf(fit, treat = "logBLL", n = 5))
      }

      corrupt <- corruptions[[corruption]]
      corrupted <- function(orig) {
        function(x, ...) {
          corrupt(call_method(".jacobian_proposal", x, ...))
        }
      }

      checks <- call_recorder()
      numerical <- call_counter()
      a <- run_mocked(make, .jacobian_proposal = corrupted,
                      .jacobian_matches = checks$wrap,
                      .gradient = numerical$wrap)

      # The corrupted proposal reached the check and failed it, and the
      # numerical gradient was used
      expect_identical(checks$values(), list(FALSE))
      expect_identical(numerical$count(), 1L)

      b <- run_mocked(make, .analytic_gradient = no_shortcut)

      expect_equal(get_est(a), get_est(b), tolerance = 1e-10)
      expect_equal(get_vcov(a), get_vcov(b), tolerance = 1e-10)
    },
    .cases = expand.grid(model = c("betareg", "polr"),
                         corruption = names(corruptions),
                         stringsAsFactors = FALSE)
  )
})

test_that("models without an analytic gradient use the numerical gradient", {
  skip_if_not_installed("patrick")

  patrick::with_parameters_test_that(
    "{case}",
    {
      skip_if_not_installed(pkg)

      fit <- make_fit()

      proposals <- call_recorder(".jacobian_proposal")
      checks <- call_counter()
      numerical <- call_counter()
      a <- run_mocked(function() {
        suppressMessages(suppressWarnings(adrf(fit, treat = "logBLL", n = 5, type = if (nzchar(type)) type)))
      }, .jacobian_proposal = proposals$wrap, .jacobian_matches = checks$wrap,
      .gradient = numerical$wrap)

      # The method declined to propose a gradient, so there was nothing to
      # check
      expect_identical(proposals$values(), list(NULL))
      expect_identical(checks$count(), 0L)
      expect_identical(numerical$count(), 1L)
      expect_true(all(is.finite(get_se(a))))
    },
    .cases = patrick::cases(
      list(case = "a gam() fit with an extended family", pkg = "mgcv", type = "",
           make_fit = function() {
             mgcv::gam(Block ~ s(logBLL) + Male + PIR, data = d_fast, family = mgcv::nb())
           }),
      list(case = "a betareg() fit on the scale of the precision", pkg = "betareg",
           type = "precision",
           make_fit = function() {
             betareg::betareg(y01 ~ logBLL + Male | logBLL + PIR, data = d_fast)
           }),
      list(case = "a betareg() fit with an offset", pkg = "betareg", type = "",
           make_fit = function() {
             betareg::betareg(y01 ~ logBLL + Male + offset(PIR / 10), data = d_fast)
           }),
      list(case = "a feglm() fit", pkg = "fixest", type = "",
           make_fit = function() {
             fixest::feglm(I(Block >= 12) ~ logBLL + Male + PIR | Race, data = d_fast,
                           family = stats::binomial)
           })
    )
  )
})

test_that("fixest predictions that disagree with the model matrix fall back to the numerical gradient", {
  skip_if_not_installed("fixest")

  # predict() on a feols() fit with a basis interacted with another variable
  # does not use the basis of the fit in fixest 0.14.2, even on the data the
  # model was fit to, so the predictions do not follow the model matrix and the
  # check fails; adrf() then differentiates the predictions numerically, as it
  # did before there was an analytic gradient
  fit <- fixest::feols(Math ~ splines::ns(logBLL, 3) * Male + PIR | Race, data = d_fast)

  skip_if(max(abs(stats::predict(fit, d_fast) - stats::fitted(fit))) < 1e-8,
          "this version of fixest predicts this model correctly")

  make <- function() {
    adrf(fit, treat = "logBLL", n = 5)
  }

  checks <- call_recorder()
  numerical <- call_counter()
  a <- run_mocked(make, .jacobian_matches = checks$wrap, .gradient = numerical$wrap)

  expect_identical(checks$values(), list(FALSE))
  expect_identical(numerical$count(), 1L)
  expect_equal(get_vcov(a), get_vcov(run_mocked(make, .analytic_gradient = no_shortcut)),
               tolerance = 1e-10)
})

test_that("the check of an analytic gradient leaves the random number stream alone", {
  skip_if_not_installed("betareg")

  fit <- fit_general("betareg")

  set.seed(1)
  adrf(fit, treat = "logBLL", n = 5)
  after <- stats::runif(3L)

  set.seed(1)
  expect_identical(stats::runif(3L), after)
})

test_that("proposals decline models and coefficients they cannot read", {
  skip_if_not_installed("mgcv")
  skip_if_not_installed("betareg")
  skip_if_not_installed("MASS")
  skip_if_not_installed("fixest")

  grid <- d_fast[1:20, ]
  propose <- function(fit, b = stats::coef(fit), type = "response", g = NULL,
                      w = NULL, ...) {
    suppressWarnings(call_method(".jacobian_proposal", fit, data_grid = grid,
                                 b = b, type = type, g = g, w = w, ...))
  }

  renamed <- function(b) {
    stats::setNames(b, paste0("x", seq_along(b)))
  }

  # Coefficients that are not those of the model's design
  gam_fit <- fit_general("gam")
  expect_null(propose(gam_fit, b = renamed(stats::coef(gam_fit))))

  beta_fit <- fit_general("betareg")
  expect_null(propose(beta_fit, b = renamed(stats::coef(beta_fit))))

  feols_fit <- fit_general("feols")
  expect_null(propose(feols_fit, b = stats::coef(feols_fit)[-1L]))

  # polr() fits: only the probabilities of the categories, no offsets, known
  # links, an intercept in the design, the model's own coefficients, and its
  # own categories
  polr_fit <- fit_general("polr_probit")
  polr_b <- c(polr_fit$zeta, stats::coef(polr_fit))

  expect_null(propose(polr_fit, b = polr_b, type = "class"))

  offset_fit <- MASS::polr(ordered(B3) ~ logBLL + Male + offset(PIR / 10),
                           data = d_fast, Hess = TRUE)
  expect_null(propose(offset_fit, b = c(offset_fit$zeta, stats::coef(offset_fit)),
                      type = "probs"))

  unknown <- polr_fit
  unknown$method <- "unknown"
  expect_null(propose(unknown, b = polr_b, type = "probs"))

  no_intercept <- polr_fit
  attr(no_intercept$terms, "intercept") <- 0L
  expect_null(propose(no_intercept, b = polr_b, type = "probs"))

  expect_null(propose(polr_fit, b = renamed(polr_b), type = "probs"))
  expect_null(propose(polr_fit, b = polr_b, type = "probs", outcome = "none"))

  # The proposal for the right model is returned
  expect_type(propose(polr_fit, b = polr_b, type = "probs",
                      g = rep(1L, 20L), w = rep(1, 20L)), "list")
})

test_that("polr() proposals reproduce the predicted probabilities for every link", {
  skip_if_not_installed("MASS")

  grid <- d_fast[1:40, ]

  for (method in c("logistic", "probit", "cloglog", "loglog", "cauchit")) {
    fit <- MASS::polr(ordered(B3) ~ logBLL + Male + PIR, data = d_fast,
                      Hess = TRUE, method = method)

    prop <- call_method(".jacobian_proposal", fit, data_grid = grid,
                        b = c(fit$zeta, stats::coef(fit)), type = "probs",
                        g = rep(1L, 40L), w = rep(1, 40L))

    expect_equal(prop$pred, as.vector(stats::predict(fit, grid, type = "probs")),
                 tolerance = 1e-10, info = method)
  }
})

test_that("polr() fits with the loglog link get an ADRF with the analytic gradient", {
  skip_if_not_installed("MASS")

  # insight cannot build the family of these fits, so process_df() uses the
  # residual degrees of freedom, and sandwich cannot compute their estimating
  # functions, so the unconditional variance falls back to the conditional one
  fit <- fit_general("polr_loglog")

  expect_identical(adrftools:::process_df(fit), fit$df.residual)

  expect_analytic_gradient(fit, vcov = "conditional")

  a <- adrf(fit, treat = "logBLL", n = 5, vcov = "conditional")
  vals <- get_values(a)
  manual <- vapply(vals, function(v) {
    colMeans(stats::predict(fit, transform(d_fast, logBLL = v), type = "probs"))
  }, numeric(3L))
  expect_equal(get_est(a), as.vector(t(manual)), tolerance = 1e-10)
  expect_identical(attr(a, ".df"), fit$df.residual)

  expect_warning(adrf(fit, treat = "logBLL", n = 5), "Using \"conditional\"")
})

test_that("a proposed gradient with the wrong dimensions fails its check before any prediction", {
  mean_fun <- function(p, g, w) {
    fsum <- collapse::fsum
    fsum(p, g = g, w = w) / fsum(w, g = g)
  }

  g <- c(1L, 1L, 2L, 2L)
  phat <- c(.1, .2, .3, .4)
  b <- c(a = 1, b = 2, c = 3)

  # One row for two groups; reaching the predictions would need a model
  prop <- list(pred = phat, grad = matrix(0, nrow = 1L, ncol = 3L))
  expect_false(adrftools:::.jacobian_matches(prop, x = NULL, b = b, phat = phat,
                                             se_b = c(1, 1, 1), data_grid = NULL,
                                             type = "response", outcome = NULL,
                                             g = g, w = rep(1, 4L), mean_fun = mean_fun))

  prop <- list(pred = phat, grad = matrix(0, nrow = 2L, ncol = 2L))
  expect_false(adrftools:::.jacobian_matches(prop, x = NULL, b = b, phat = phat,
                                             se_b = c(1, 1, 1), data_grid = NULL,
                                             type = "response", outcome = NULL,
                                             g = g, w = rep(1, 4L), mean_fun = mean_fun))
})

# brms fits made with `empty = TRUE` have a formula, family, and data but no
# draws and need no compilation; the draws of the coefficients are supplied by
# replacing .brms_coef_draws(). That the draws from the model matrix equal the
# model's own predictions for a fitted brms model is tested in
# test-integration-bayes.R (ADRFTOOLS_TEST_BRMS=true).

empty_brm <- function(formula, family = gaussian()) {
  suppressMessages(brms::brm(formula, data = nhanes3lead, family = family,
                             empty = TRUE))
}

propose_brms <- function(fit, B, type = "response") {
  testthat::local_mocked_bindings(.brms_coef_draws = function(x) B,
                                  .package = "adrftools")

  call_method(".posterior_glm_proposal", fit, model_data = nhanes3lead,
              type = type)
}

test_that("the brms proposal builds the model matrix of new data with the bases of the fit", {
  skip_if_not_installed("brms")

  fit <- empty_brm(Math ~ splines::ns(logBLL, 3) + Male + PIR)

  # The same model fit by lm() gives the design independently
  lm_fit <- lm(Math ~ splines::ns(logBLL, 3) + Male + PIR, data = nhanes3lead)
  tt <- stats::delete.response(stats::terms(lm_fit))

  set.seed(1)
  B <- matrix(stats::rnorm(10L * 6L), nrow = 10L,
              dimnames = list(NULL, c("Intercept", "nssplineslogBLL31",
                                      "nssplineslogBLL32", "nssplineslogBLL33",
                                      "Male", "PIR")))

  prop <- propose_brms(fit, B)

  expect_identical(prop$B, B)
  expect_true(prop$identity)

  nd <- transform(nhanes3lead[1:50, ], logBLL = 1.5)
  expect_equal(unname(prop$design(nd)),
               unname(stats::model.matrix(tt, stats::model.frame(tt, nd))),
               tolerance = 1e-12)

  # Draws that do not match the design
  expect_null(propose_brms(fit, B[, -1L]))
  expect_error(propose_brms(fit, B[, -2L])$design(nd), "do not match")
})

test_that("the brms proposal uses the inverse link only on the scale of the outcome", {
  skip_if_not_installed("brms")

  fit <- empty_brm(I(Block >= 12) ~ logBLL + Male, family = brms::bernoulli())

  B <- matrix(c(-1, -.5, .2, .3, .1, 0), nrow = 2L,
              dimnames = list(NULL, c("Intercept", "logBLL", "Male")))

  prop <- propose_brms(fit, B)
  expect_false(prop$identity)
  expect_equal(prop$linkinv(c(-1, 0, 2)), stats::plogis(c(-1, 0, 2)))

  prop <- propose_brms(fit, B, type = "link")
  expect_true(prop$identity)
  expect_equal(prop$linkinv(c(-1, 0, 2)), c(-1, 0, 2))
})

test_that("the brms proposal declines models with terms other than population-level effects", {
  skip_if_not_installed("brms")
  skip_if_not_installed("patrick")

  patrick::with_parameters_test_that(
    "{case}",
    {
      fit <- make_fit()

      # The draws are never asked for
      expect_null(propose_brms(fit, B = NULL))
    },
    .cases = patrick::cases(
      list(case = "a family whose mean is not the inverse link",
           make_fit = function() brms:::brmsfit_example4),
      list(case = "a model of another parameter",
           make_fit = function() brms:::brmsfit_example1),
      list(case = "a nonlinear model",
           make_fit = function() brms:::brmsfit_example2),
      list(case = "measurement error and multimembership terms",
           make_fit = function() brms:::brmsfit_example3),
      list(case = "a group-level term",
           make_fit = function() empty_brm(Math ~ logBLL + (1 | Race))),
      list(case = "a smooth",
           make_fit = function() empty_brm(Math ~ s(logBLL) + Male)),
      list(case = "an offset",
           make_fit = function() empty_brm(Math ~ logBLL + Male + offset(PIR)))
    )
  )
})
