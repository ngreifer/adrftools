skip_on_cran()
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

# The coefficients are moved by position, not by name, because the prefix of
# the count part differs across versions of fastglm ("count_" or "positive_"
# for two-part fits)
patrick::with_parameters_test_that(
  "{label} fastglm coefficients are set in each part",
  {
    d <- fastglm_data()
    fit <- eval(fit_call)

    b <- marginaleffects::get_coef(fit)
    n_count <- length(fit$coefficients$count)
    p <- predict(fit, newdata = d[1:10, ])

    for (j in c(2L, n_count + 3L)) {
      b_j <- b
      b_j[j] <- b_j[j] + .1

      fit_b <- adrftools:::.set_coef(fit, b_j)

      expect_identical(marginaleffects::get_coef(fit_b), b_j)
      expect_identical(names(fit_b$coefficients), c("count", "zero"))
      expect_false(isTRUE(all.equal(predict(fit_b, newdata = d[1:10, ]), p)))
    }

    # Coefficients missing from `b` (e.g., aliased ones) keep their values
    b_j <- b[-1L]
    b_j[1L] <- b_j[1L] + .1
    expect_identical(marginaleffects::get_coef(adrftools:::.set_coef(fit, b_j)),
                     replace(b, 2L, b[2L] + .1))
  },
  patrick::cases(
    list(label = "hurdle",
         fit_call = quote(fastglm::fastglm_hurdle(Math ~ logBLL + Male + PIR, data = d))),
    list(label = "zero-inflated",
         fit_call = quote(fastglm::fastglm_zi(Math ~ logBLL + Male + PIR, data = d))),
    list(label = "two-part",
         fit_call = quote(fastglm::fastglm_twopart(Math ~ logBLL + Male + PIR, data = d)))
  )
)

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

# Multinomial fits are new in fastglm 0.1.5, and their predict() method calls
# the probabilities "probability"
fastglm_multinom_fit <- function(d, weighted = FALSE, firth = FALSE) {
  d$Math_c <- factor(d$Math_c, ordered = FALSE)

  if (weighted) {
    fastglm::fastglm_multinom(Math_c ~ logBLL + Male + PIR, data = d,
                              weights = wt, tol = 1e-12, firth = firth)
  }
  else {
    fastglm::fastglm_multinom(Math_c ~ logBLL + Male + PIR, data = d,
                              tol = 1e-12, firth = firth)
  }
}

test_that("fastglm_multinom() fits give the estimates and conditional variance of fastglm_average()", {
  skip_if_not_installed("fastglm", "0.1.5")

  d <- fastglm_data()
  fit <- fastglm_multinom_fit(d)

  # No `type`: the probability of each category
  a <- adrf(fit, treat = "logBLL", n = 3, range = c(0, 2), vcov = "conditional")

  expect_identical(as.character(attr(a, ".by_grid")[["outcome"]]),
                   levels(d$Math_c))

  ref <- lapply(get_values(a), function(v) {
    d$logBLL <- v
    fastglm::fastglm_average(fit, newdata = d)
  })

  # Estimates are ordered by category, then treatment value
  expect_equal(get_est(a), as.vector(t(sapply(ref, `[[`, "estimate"))),
               tolerance = 1e-10)
  expect_equal(get_se(a), as.vector(t(sapply(ref, `[[`, "std.error"))),
               tolerance = 1e-5)
})

test_that("fastglm_multinom() scores give fastglm's HC0 covariance and the unconditional variance", {
  skip_if_not_installed("fastglm", "0.1.5")

  d <- fastglm_data()

  # Weighted, because sandwich's estfun() for nnet::multinom() fits drops the
  # weights, and the scores here must not
  fit_w <- fastglm_multinom_fit(d, weighted = TRUE)
  eb <- adrftools:::.fastglm_multinom_estfun_bread(fit_w)
  n <- nrow(eb$ef)

  expect_identical(colnames(eb$ef), names(coef(fit_w)))
  expect_lt(max(abs(colSums(eb$ef))), 1e-8)
  expect_equal(eb$br %*% crossprod(eb$ef) %*% eb$br / n^2,
               fastglm::fastglm_vcov(fit_w, type = "HC0"),
               tolerance = 1e-10, ignore_attr = TRUE)

  # Bias-reduced estimates do not solve the score equations, so these fits
  # fall back to the conditional variance
  expect_null(adrftools:::.fastglm_multinom_estfun_bread(fastglm_multinom_fit(d, firth = TRUE)))

  # The unconditional variance against a hand computation from the scores,
  # with the HC1 adjustment, since the leverages are not available
  fit <- fastglm_multinom_fit(d)
  a <- suppressMessages(adrf(fit, treat = "logBLL", n = 3, range = c(0, 2)))
  vals <- get_values(a)

  expect_output(print(a), "unconditional \\(HC1\\)")

  preds_at <- function(b) {
    m <- marginaleffects::set_coef(fit, b)

    lapply(vals, function(v) {
      d$logBLL <- v
      predict(m, newdata = d, type = "probability")
    })
  }

  # By category, then treatment value
  est_fun <- function(b) {
    vapply(preds_at(b), colMeans, numeric(4L)) |> t() |> as.vector()
  }

  b0 <- coef(fit)
  G <- vapply(seq_along(b0), function(j) {
    h <- 1e-6 * max(abs(b0[j]), 1)
    bp <- bm <- b0
    bp[j] <- b0[j] + h / 2
    bm[j] <- b0[j] - h / 2
    (est_fun(bp) - est_fun(bm)) / h
  }, numeric(length(get_est(a))))

  eb <- adrftools:::.fastglm_multinom_estfun_bread(fit)
  n <- nrow(eb$ef)
  infl <- tcrossprod(eb$ef, eb$br) * sqrt(n / (n - length(b0)))

  P <- do.call("cbind", lapply(preds_at(b0), identity))
  P <- P[, order(rep(seq_len(4L), times = length(vals)))]

  S <- tcrossprod(infl, G) + sweep(P, 2L, est_fun(b0))

  expect_equal(get_est(a), est_fun(b0), tolerance = 1e-10)
  expect_equal(get_vcov(a), crossprod(S) / n^2, tolerance = 1e-5,
               ignore_attr = TRUE)
})

test_that("fastglm_nb() formula fits give the variances of the same MASS::glm.nb() fit", {
  # fastglm_nb() takes a formula from fastglm 0.1.5
  skip_if_not_installed("fastglm", "0.1.5")
  skip_if_not_installed("MASS")

  d <- fastglm_data()
  f <- fastglm::fastglm_nb(Math ~ logBLL * Male + PIR, data = d)
  g <- MASS::glm.nb(Math ~ logBLL * Male + PIR, data = d)

  for (v in c("conditional", "unconditional")) {
    a_f <- adrf(f, treat = "logBLL", n = 3, range = c(0, 2), vcov = v)
    a_g <- adrf(g, treat = "logBLL", n = 3, range = c(0, 2), vcov = v)

    expect_equal(get_est(a_f), get_est(a_g), tolerance = 1e-8)
    expect_equal(get_vcov(a_f), get_vcov(a_g), tolerance = 1e-6)
  }
})
