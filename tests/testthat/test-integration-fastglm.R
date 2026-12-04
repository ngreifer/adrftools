skip_if_not_installed("fastglm", "0.1.3")

fastglm_data <- function() {
  d <- nhanes3lead
  d$hi <- as.integer(d$Math > 8)
  d$Math_c <- cut(d$Math, c(-Inf, 5, 9, 12, Inf), labels = c("a", "b", "c", "d"),
                  ordered_result = TRUE)
  d$wt <- d$MEC_wt / mean(d$MEC_wt)
  d
}

# fastglm's own delta-method average predictions with every unit's treatment
# set to each of `vals`
fastglm_avg <- function(fit, data, vals) {
  out <- lapply(vals, function(v) {
    data$logBLL <- v
    fastglm::fastglm_average(fit, newdata = data)
  })

  list(est = vapply(out, function(o) o$estimate[1L], numeric(1L)),
       se = vapply(out, function(o) o$std.error[1L], numeric(1L)))
}

patrick::with_parameters_test_that(
  "fastglm {label} fits give the estimates and conditional variance of fastglm_average()",
  {
    d <- fastglm_data()
    if (positive) {
      d <- d[d$Math > 0, ]
    }

    fit <- eval(fit_call)

    a <- adrf(fit, treat = "logBLL", n = 3, range = c(0, 2), vcov = "conditional")
    ref <- fastglm_avg(fit, d, get_values(a))

    expect_equal(get_est(a), manual_adrf(fit, d, "logBLL", get_values(a)),
                 tolerance = 1e-10)
    expect_equal(get_est(a), ref$est, tolerance = 1e-10)
    # fastglm_average() uses its own numerical derivatives for count models
    expect_equal(get_se(a), ref$se, tolerance = 1e-4)
  },
  patrick::cases(
    list(label = "gaussian", positive = FALSE,
         fit_call = quote(fastglm::fastglm(Math ~ splines::ns(logBLL, 3) * Male + PIR + Age,
                                           data = d))),
    list(label = "binomial", positive = FALSE,
         fit_call = quote(fastglm::fastglm(hi ~ logBLL * Male + PIR + Age, data = d,
                                           family = binomial()))),
    list(label = "negbin()", positive = FALSE,
         fit_call = quote(fastglm::fastglm(Math ~ logBLL * Male + PIR, data = d,
                                           family = fastglm::negbin(5)))),
    list(label = "truncated", positive = TRUE,
         fit_call = quote(fastglm::fastglm_truncated(Math ~ logBLL + Male + PIR,
                                                     data = d, dist = "negbin"))),
    list(label = "hurdle", positive = FALSE,
         fit_call = quote(fastglm::fastglm_hurdle(Math ~ logBLL + Male + PIR, data = d))),
    list(label = "hurdle (negative binomial)", positive = FALSE,
         fit_call = quote(fastglm::fastglm_hurdle(Math ~ logBLL + Male + PIR, data = d,
                                                  dist = "negbin"))),
    list(label = "zero-inflated", positive = FALSE,
         fit_call = quote(fastglm::fastglm_zi(Math ~ logBLL + Male + PIR, data = d))),
    list(label = "two-part", positive = FALSE,
         fit_call = quote(fastglm::fastglm_twopart(Math ~ logBLL + Male + PIR, data = d)))
  )
)

test_that("hurdle and zero-inflated fastglm coefficients are set in each part", {
  d <- fastglm_data()
  fit <- fastglm::fastglm_hurdle(Math ~ logBLL + Male + PIR, data = d)

  b <- marginaleffects::get_coef(fit)
  b[c("count_logBLL", "zero_Male")] <- b[c("count_logBLL", "zero_Male")] + .1

  fit_b <- adrftools:::.set_coef(fit, b)

  expect_identical(marginaleffects::get_coef(fit_b), b)
  expect_identical(names(fit_b$coefficients), c("count", "zero"))
  expect_false(isTRUE(all.equal(predict(fit_b, newdata = d[1:10, ]),
                                predict(fit, newdata = d[1:10, ]))))
})

patrick::with_parameters_test_that(
  "fastglm() {label} fits give the unconditional variance of the same glm() fit",
  {
    d <- fastglm_data()

    # The calls are evaluated here so that the formula's environment holds `d`
    f <- eval(f_call)
    g <- eval(g_call)

    a_f <- adrf(f, treat = "logBLL", n = 3, range = c(0, 2))
    a_g <- adrf(g, treat = "logBLL", n = 3, range = c(0, 2))

    expect_output(print(a_f), "unconditional \\(HC2\\)")
    expect_equal(get_est(a_f), get_est(a_g), tolerance = 1e-10)
    expect_equal(get_vcov(a_f), get_vcov(a_g), tolerance = 1e-8)

    # fastglm() fits store no QR decomposition, so CR2 computes one
    c_f <- adrf(f, treat = "logBLL", n = 3, range = c(0, 2), cluster = ~Race)
    c_g <- adrf(g, treat = "logBLL", n = 3, range = c(0, 2), cluster = ~Race)

    expect_output(print(c_f), "clustered, CR2")
    expect_equal(get_vcov(c_f), get_vcov(c_g), tolerance = 1e-8)
  },
  patrick::cases(
    list(label = "linear",
         f_call = quote(fastglm::fastglm(Math ~ splines::ns(logBLL, 3) * Male + PIR,
                                         data = d, weights = wt, tol = 1e-12)),
         g_call = quote(glm(Math ~ splines::ns(logBLL, 3) * Male + PIR,
                            data = d, weights = wt,
                            control = glm.control(epsilon = 1e-12)))),
    list(label = "Poisson",
         f_call = quote(fastglm::fastglm(Math ~ logBLL * Male + PIR, data = d,
                                         family = poisson(), weights = wt,
                                         tol = 1e-12)),
         g_call = quote(glm(Math ~ logBLL * Male + PIR, data = d,
                            family = poisson(), weights = wt,
                            control = glm.control(epsilon = 1e-12))))
  )
)

test_that("fastglm() fits whose formula was created elsewhere use the stored dataset", {
  fitter <- function(formula) {
    d <- fastglm_data()
    fastglm::fastglm(formula, data = d, family = poisson())
  }

  fit <- fitter(local(Math ~ splines::ns(logBLL, 3) * Male + PIR))

  a <- adrf(fit, treat = "logBLL", n = 3, cluster = ~Race, by = ~Race)
  ref <- adrf(fit, treat = "logBLL", n = 3, cluster = ~Race, by = ~Race,
              data = fastglm_data())

  expect_equal(get_est(a), get_est(ref), tolerance = 1e-10)
  expect_equal(get_vcov(a), get_vcov(ref), tolerance = 1e-10)
})

test_that("fastglm_ordinal() fits refuse the delta method and can be bootstrapped", {
  d <- fastglm_data()
  fit <- fastglm::fastglm_ordinal(Math_c ~ logBLL + Male + PIR, data = d)

  # predict() reads the coefficients from parts of the fit that
  # marginaleffects::set_coef() does not change, so every standard error
  # would be 0
  expect_error(adrf(fit, treat = "logBLL", n = 3, vcov = "conditional"),
               "do not change with its coefficients")

  set.seed(123)
  a <- adrf(fit, treat = "logBLL", n = 3, range = c(0, 2), vcov = "boot",
            fwb.args = list(R = 20, verbose = FALSE))

  probs <- vapply(get_values(a), function(v) {
    d$logBLL <- v
    colMeans(predict(fit, newdata = d, type = "probability"))
  }, numeric(4L))

  # Estimates are ordered by category, then treatment value
  expect_equal(get_est(a), as.vector(t(probs)), tolerance = 1e-10)
  expect_true(all(is.finite(get_se(a)) & get_se(a) > 0))
})
