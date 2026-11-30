# Analytic gradients of the mean predictions for models on the general path
# (R/fast_paths.R) are used only when they reproduce the model's own
# predictions, and the numerical gradient is used otherwise. The fast path
# must give the same variance as the numerical gradient, and every way the
# shortcut can fail must lead back to the numerical gradient with the same
# result as when the shortcut is turned off. The Bayesian shortcut is tested in
# test-integration-bayes.R.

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
         feols = fixest::feols(Math ~ splines::ns(logBLL, 3) + Male + PIR | Race,
                               data = d_fast))
}

test_that("analytic gradients give the variance of the numerical gradient", {
  skip_if_not_installed("patrick")

  patrick::with_parameters_test_that(
    "{model}, {vcov} variance, outcome = '{outcome}', by = {by}",
    {
      skip_if_not_installed(pkg)

      fit <- fit_general(model)

      make <- function() {
        suppressMessages(adrf(fit, treat = "logBLL", n = 5, vcov = vcov,
                              outcome = if (nzchar(outcome)) strsplit(outcome, ",")[[1L]],
                              by = if (by) ~Male))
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
