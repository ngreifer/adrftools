test_that("as_adrf() reproduces adrf() from the same estimates and covariance", {
  fit <- lm(Math ~ poly(logBLL, 3) * Male + PIR, data = nhanes3lead)
  a0 <- adrf(fit, treat = "logBLL", n = 21, range = c(0, 2),
             vcov = "conditional")

  a <- as_adrf(get_est(a0), values = get_values(a0), vcov = get_vcov(a0),
               treat = "logBLL", response = "Math")

  expect_s3_class(a, c("adrf_curve", "effect_curve"))
  expect_identical(names(formals(a))[1L], "logBLL")
  expect_identical(get_est(a), get_est(a0))
  expect_equal(get_vcov(a), get_vcov(a0), tolerance = 1e-12)
  expect_identical(attr(a, ".vcov_type"), "user-supplied")

  # Interpolation, the AMEF, and inference all follow from the grid estimates
  new_vals <- c(.13, 1, 1.77)
  expect_equal(a(logBLL = new_vals)$estimate, a0(logBLL = new_vals)$estimate,
               tolerance = 1e-10)
  expect_equal(get_est(amef(a)), get_est(amef(a0)), tolerance = 1e-10)
  expect_equal(get_vcov(reference_curve(a, 1)), get_vcov(reference_curve(a0, 1)),
               tolerance = 1e-10)
  expect_equal(summary(a, df = Inf)$p.value, summary(a0, df = Inf)$p.value,
               tolerance = 1e-8)

  expect_output(print(a), "inference: user-supplied")
  expect_output(print(a), "response: Math")
})

test_that("as_adrf() sorts estimates supplied out of order", {
  fit <- lm(Math ~ poly(logBLL, 3) + Male + PIR, data = nhanes3lead)
  a0 <- adrf(fit, treat = "logBLL", n = 11, vcov = "conditional")

  set.seed(123)
  o <- sample.int(11)

  a <- as_adrf(get_est(a0)[o], values = get_values(a0)[o],
               vcov = get_vcov(a0)[o, o], treat = "logBLL")

  expect_equal(get_values(a), get_values(a0))
  expect_identical(get_est(a), get_est(a0))
  expect_equal(get_vcov(a), get_vcov(a0), tolerance = 1e-12)
})

test_that("as_adrf() with `by` reproduces adrf() with `by`", {
  fit <- lm(Math ~ poly(logBLL, 3) * Male + PIR, data = nhanes3lead)
  a0 <- adrf(fit, treat = "logBLL", n = 11, range = c(0, 2), by = ~Male,
             vcov = "conditional")

  # Supplied with the treatment varying slowest, the reverse of the stored
  # order
  vals <- get_values(a0)
  o <- order(rep(seq_along(vals), 2L), rep(1:2, each = length(vals)))
  by_df <- data.frame(Male = rep(0:1, each = length(vals)))[o, , drop = FALSE]

  a <- as_adrf(get_est(a0)[o], values = rep(vals, 2L)[o],
               vcov = get_vcov(a0)[o, o], treat = "logBLL", by = by_df)

  expect_identical(get_est(a), get_est(a0))
  expect_equal(get_vcov(a), get_vcov(a0), tolerance = 1e-12)
  expect_equal(attr(a, ".by_grid"), attr(a0, ".by_grid"), ignore_attr = TRUE)

  expect_equal(get_est(curve_contrast(a)), get_est(curve_contrast(a0)),
               tolerance = 1e-10)
  expect_equal(a(logBLL = 1, subset = Male == 1)$estimate,
               a0(logBLL = 1, subset = Male == 1)$estimate,
               tolerance = 1e-10)

  # A vector or named list gives the same subgroups
  a_v <- as_adrf(get_est(a0)[o], values = rep(vals, 2L)[o],
                 by = by_df$Male, treat = "logBLL")
  expect_identical(names(attr(a_v, ".by_grid")), "by")
  expect_identical(get_est(a_v), get_est(a0))

  a_l <- as_adrf(get_est(a0)[o], values = rep(vals, 2L)[o],
                 by = list(Male = by_df$Male), treat = "logBLL")
  expect_identical(names(attr(a_l, ".by_grid")), "Male")
})

test_that("as_adrf() without `vcov` gives point estimates only", {
  a <- as_adrf(c(1, 2, 4, 8), values = 1:4)

  expect_identical(attr(a, ".vcov_type"), "none")
  expect_null(attr(a, ".vcov", exact = TRUE))
  expect_identical(names(formals(a))[1L], "treat")
  expect_equal(a(treat = 2)$estimate, 2)
  expect_output(print(a), "inference: none")
  expect_no_match(capture.output(print(a)), "response")
  expect_s3_class(plot(a), "ggplot")
})

test_that("as_adrf() stores a family for transformed inference", {
  est <- c(.2, .3, .5, .7, .8)
  V <- diag(.002, 5)

  a <- as_adrf(est, values = 1:5, vcov = V, family = "binomial")

  expect_identical(attr(a, ".family")[["link"]], "logit")
  expect_identical(attr(as_adrf(est, values = 1:5, vcov = V, family = binomial),
                        ".family"),
                   attr(a, ".family"))

  s <- summary(a(treat = 1), transform = TRUE)
  expect_gt(s$conf.low, 0)
  expect_equal(s$conf.low,
               plogis(qlogis(.2) - qnorm(.975) * sqrt(.002) / (.2 * .8)),
               tolerance = 1e-8)

  expect_identical(attr(as_adrf(est, values = 1:5, vcov = V, df = 10), ".df"), 10)
})

test_that("as_adrf() curves cannot use integrate = \"empirical\"", {
  a <- as_adrf(c(1, 2, 4, 8), values = 1:4, vcov = diag(4))

  expect_error(summary(a, integrate = "empirical"), "not by `as_adrf\\(\\)`")
})

test_that("as_adrf() accepts an unequally spaced grid", {
  f <- function(a) sin(2 * a) + a^2 / 3
  fp <- function(a) 2 * cos(2 * a) + 2 * a / 3

  v <- sort(c(0, 3, qbeta(seq(.01, .99, length.out = 49), .7, 1.5) * 3))
  V <- .01 * exp(-abs(outer(v, v, "-")))

  a <- as_adrf(f(v), values = v, vcov = V)

  expect_s3_class(a, "effect_curve")
  expect_identical(attr(a, ".values"), v)

  x <- c(.1, 1, 2.5)
  expect_equal(a(treat = x)$estimate, f(x), tolerance = 1e-3)
  expect_equal(a(treat = v[c(3, 40)])$estimate, f(v[c(3, 40)]))

  expect_equal(amef(a)(treat = x)$estimate, fp(x), tolerance = 1e-2)

  expect_no_error(summary(a, hypothesis = "flat"))
  expect_no_error(curve_projection(a, ~poly(treat, 2)))
})

test_that("as_adrf() checks its inputs", {
  skip_if_not_installed("patrick")

  V <- diag(4)

  patrick::with_parameters_test_that(
    "{label}",
    {
      expect_error(do.call(as_adrf, args), msg)
    },
    patrick::cases(
      list(label = "non-numeric estimates",
           args = list(letters[1:4], values = 1:4), msg = "numeric"),
      list(label = "non-finite estimates",
           args = list(c(1, NA, 3, 4), values = 1:4), msg = "finite"),
      list(label = "a single estimate",
           args = list(1, values = 1), msg = "at least 2"),
      list(label = "values of the wrong length",
           args = list(1:4 + 0, values = 1:3), msg = "one treatment value"),
      list(label = "repeated values",
           args = list(1:4 + 0, values = c(1, 1, 2, 3)), msg = "only once"),
      list(label = "standard errors in place of a covariance matrix",
           args = list(1:4 + 0, values = 1:4, vcov = rep(1, 4)), msg = "Standard errors alone"),
      list(label = "a covariance matrix of the wrong size",
           args = list(1:4 + 0, values = 1:4, vcov = diag(3)), msg = "one row and one column"),
      list(label = "an asymmetric covariance matrix",
           args = list(1:4 + 0, values = 1:4, vcov = V + upper.tri(V)), msg = "symmetric"),
      list(label = "an indefinite covariance matrix",
           args = list(1:4 + 0, values = 1:4, vcov = V - 2 * diag(c(1, 0, 0, 0))), msg = "positive semidefinite"),
      list(label = "a treatment named subset",
           args = list(1:4 + 0, values = 1:4, treat = "subset"), msg = "cannot be"),
      list(label = "a non-positive df",
           args = list(1:4 + 0, values = 1:4, df = 0), msg = "df"),
      list(label = "a non-family family",
           args = list(1:4 + 0, values = 1:4, family = list(link = "logit")), msg = "family object"),
      list(label = "by of the wrong length",
           args = list(1:4 + 0, values = c(1, 2, 1, 2), by = 1:3), msg = "one row"),
      list(label = "by with missing values",
           args = list(1:4 + 0, values = c(1, 2, 1, 2), by = c(1, 1, NA, 2)), msg = "missing values"),
      list(label = "subgroups of different sizes",
           args = list(1:4 + 0, values = c(1, 2, 3, 1), by = c(1, 1, 1, 2)), msg = "same number"),
      list(label = "different values in each subgroup",
           args = list(1:4 + 0, values = c(1, 2, 1, 3), by = c(1, 1, 2, 2)), msg = "same treatment values"),
      list(label = "a by variable named like the treatment",
           args = list(1:4 + 0, values = c(1, 2, 1, 2), by = data.frame(treat = c(1, 1, 2, 2))), msg = "cannot be named"),
      list(label = "an unnamed list for by",
           args = list(1:4 + 0, values = c(1, 2, 1, 2), by = list(c(1, 1, 2, 2))), msg = "must be named")
    )
  )
})

test_that("as_adrf() converts an ADRF from clarify::sim_adrf()", {
  skip_on_cran()
  skip_if_not_installed("clarify")

  fit <- lm(Math ~ poly(logBLL, 3) * Male + PIR, data = nhanes3lead)

  set.seed(123)
  s <- clarify::sim(fit, n = 200)
  ca <- clarify::sim_adrf(s, var = "logBLL", contrast = "adrf",
                          at = c(0, .1, .3, .6, 1, 1.5, 2), verbose = FALSE)

  a <- as_adrf(ca, response = "Math")

  expect_s3_class(a, c("adrf_curve", "effect_curve"))
  expect_identical(names(formals(a))[1L], "logBLL")
  expect_identical(attr(a, ".values"), attr(ca, "at"))
  expect_identical(attr(a, ".vcov_type"), "posterior")

  # The estimates come from the original coefficients, and the draws are
  # used for inference as posterior draws
  draws <- unname(unclass(ca)[, seq_len(ncol(ca))])
  expect_identical(get_est(a), unname(attr(ca, "original")))
  expect_identical(unname(attr(a, ".draws", exact = TRUE)), draws)

  vals <- c(0, .6, 2)
  est <- summary(a(logBLL = vals), simultaneous = FALSE, ci.type = "perc")
  expect_equal(est$estimate, unname(attr(ca, "original"))[c(1, 4, 7)])
  expect_equal(est$conf.low,
               unname(apply(draws[, c(1, 4, 7)], 2, quantile, .025)))

  expect_output(print(a), "inference: posterior \\(200 draws\\)")
  expect_no_error(summary(a, hypothesis = "flat"))
  expect_no_error(amef(a))
})

test_that("as_adrf() converts an AMEF from clarify::sim_adrf() to an AMEF", {
  skip_on_cran()
  skip_if_not_installed("clarify")

  fit <- lm(Math ~ poly(logBLL, 3) + Male + PIR, data = nhanes3lead)

  set.seed(123)
  s <- clarify::sim(fit, n = 200)
  cm <- clarify::sim_adrf(s, var = "logBLL", contrast = "amef", n = 11,
                          verbose = FALSE)

  m <- as_adrf(cm)

  expect_s3_class(m, c("amef_curve", "effect_curve"))
  expect_false(inherits(m, "adrf_curve"))
  expect_identical(get_est(m), unname(attr(cm, "original")))

  # The AMEF is already a derivative, and its tests default to a null of 0
  expect_error(amef(m), "amef_curve")
  expect_false(anyNA(summary(m(logBLL = 1))$p.value))
})

test_that("as_adrf() refuses clarify output it cannot convert", {
  skip_on_cran()
  skip_if_not_installed("clarify")

  fit <- lm(Math ~ logBLL * Male + PIR, data = nhanes3lead)

  set.seed(123)
  s <- clarify::sim(fit, n = 50)

  # Output with `by` from versions of clarify that do not store the subgroups
  cb <- clarify::sim_adrf(s, var = "logBLL", n = 5, by = ~Male,
                          verbose = FALSE)
  attr(cb, "by_grid") <- attr(cb, "by_id") <- NULL
  expect_error(as_adrf(cb), "does not store the subgroups")

  ca <- clarify::sim_adrf(s, var = "logBLL", n = 5, verbose = FALSE)

  bad <- ca
  attr(bad, "contrast") <- "other"
  expect_error(as_adrf(bad), "contrast")

  bad <- ca
  bad[1L, 2L] <- NA
  expect_error(as_adrf(bad), "finite")
})

# Versions of clarify after 0.2.3 store the subgroups defined by `by`, the
# name of the outcome, and the family of the model
skip_if_old_clarify <- function() {
  skip_on_cran()
  skip_if_not_installed("clarify")
  skip_if(utils::packageVersion("clarify") <= "0.2.3",
          "this version of clarify does not store subgroups or the family")
}

test_that("as_adrf() converts subgroup ADRFs from clarify::sim_adrf() with `by`", {
  skip_if_old_clarify()

  fit <- glm(I(Block >= 12) ~ poly(logBLL, 2) * Male + PIR + Race,
             data = nhanes3lead, family = binomial)

  set.seed(123)
  s <- clarify::sim(fit, n = 100)
  at <- c(0, .5, 1, 1.5, 2)
  cb <- clarify::sim_adrf(s, var = "logBLL", at = at, by = ~Male + Race,
                          verbose = FALSE)

  a <- as_adrf(cb)

  by_grid <- attr(a, ".by_grid")
  expect_identical(names(by_grid), c("Male", "Race"))
  expect_identical(nrow(by_grid), 8L)
  expect_identical(levels(by_grid$Race), levels(nhanes3lead$Race))
  expect_identical(get_values(a), at)

  # Each subgroup's curve is the one clarify computes with `subset`, which
  # uses the same simulated coefficients
  for (i in c(1L, 6L)) {
    sub <- by_grid[i, ]
    cs <- clarify::sim_adrf(s, var = "logBLL", at = at, verbose = FALSE,
                            subset = Male == sub$Male & Race == sub$Race)
    a_i <- as_adrf(cs)
    rows <- (i - 1L) * length(at) + seq_along(at)

    expect_equal(get_est(a)[rows], get_est(a_i), tolerance = 1e-12)
    expect_equal(unname(attr(a, ".draws", exact = TRUE))[, rows],
                 unname(attr(a_i, ".draws", exact = TRUE)), tolerance = 1e-12)
  }

  # The family and outcome of the model are used
  expect_identical(attr(a, ".family")$link, "logit")
  expect_output(print(a), "Block >= 12")

  # The order of the estimates does not matter, and subgroups removed by
  # subsetting are dropped
  shuffled <- as_adrf(cb[rev(seq_len(ncol(cb)))])
  expect_identical(get_est(shuffled), get_est(a))
  expect_identical(attr(shuffled, ".by_grid"), by_grid)

  kept <- attr(cb, "by_id") %in% c(2L, 5L)
  a_kept <- as_adrf(cb[kept])
  expect_identical(nrow(attr(a_kept, ".by_grid")), 2L)
  expect_identical(get_est(a_kept), get_est(a)[c(6:10, 21:25)])

  # Subgroups can be compared
  cc <- curve_contrast(a_kept)
  expect_equal(get_est(cc), get_est(a)[21:25] - get_est(a)[6:10], tolerance = 1e-12)
  expect_no_error(summary(cc, hypothesis = "flat"))

  # A subgroup missing a treatment value cannot be converted
  expect_error(as_adrf(cb[-1L]), "same number of estimates")
})

test_that("as_adrf() uses the family clarify stores only for estimates on the scale of the outcome", {
  skip_if_old_clarify()

  fit <- glm(I(Block >= 12) ~ poly(logBLL, 2) + Male + PIR,
             data = nhanes3lead, family = binomial)

  set.seed(123)
  s <- clarify::sim(fit, n = 50)

  ca <- clarify::sim_adrf(s, var = "logBLL", n = 5, verbose = FALSE)
  expect_identical(attr(as_adrf(ca), ".family")$link, "logit")

  # A supplied family overrides it
  expect_identical(attr(as_adrf(ca, family = gaussian), ".family")$link, "identity")

  # On the link scale, the estimates are not means of the outcome
  cl <- clarify::sim_adrf(s, var = "logBLL", n = 5, type = "link", verbose = FALSE)
  expect_null(attr(as_adrf(cl), ".family"))

  # An AMEF is not on the scale of the outcome either
  cm <- clarify::sim_adrf(s, var = "logBLL", n = 5, contrast = "amef", verbose = FALSE)
  expect_null(attr(as_adrf(cm), ".family"))

  # Output without the family and outcome, as from earlier versions of clarify,
  # is converted without them
  old <- ca
  attr(old, "family") <- attr(old, "response") <- NULL
  a_old <- as_adrf(old)
  expect_null(attr(a_old, ".family"))
  expect_null(attr(a_old, ".response"))
  expect_identical(get_est(a_old), get_est(as_adrf(ca)))

  # Stored subgroups that do not match the estimates
  cb <- clarify::sim_adrf(s, var = "logBLL", n = 5, by = ~Male, verbose = FALSE)
  bad <- cb
  attr(bad, "by_id") <- attr(bad, "by_id")[-1L]
  expect_error(as_adrf(bad), "do not match its estimates")
})
