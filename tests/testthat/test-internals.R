test_that("get_kernel_w() returns normalized kernel weights", {
  v <- seq(0, 1, length.out = 11)
  x <- c(.05, .52, .93)

  skip_if_not_installed("patrick")

  patrick::with_parameters_test_that(
    "kernel = {kernel}",
    {
      w <- adrftools:::get_kernel_w(x, v, kernel = kernel)

      expect_identical(dim(w), c(3L, 11L))
      expect_equal(rowSums(w), rep(1, 3), tolerance = 1e-10)
      expect_true(all(w >= 0))
    },
    kernel = c("gaussian", "epanechnikov", "triangular")
  )
})

test_that("get_kernel_w() handles grid points and extrapolation", {
  v <- seq(0, 1, length.out = 11)
  x <- c(.05, .52, .93)

  # Exact grid points get indicator weights
  expect_equal(adrftools:::get_kernel_w(v[c(2, 5)], v),
               rbind(replace(numeric(11), 2, 1), replace(numeric(11), 5, 1)))
  expect_equal(adrftools:::get_kernel_w(v, v), diag(11))

  # Points far outside the grid get zero weights under compact kernels
  w_far <- adrftools:::get_kernel_w(5, v, kernel = "epanechnikov")
  expect_true(all(w_far == 0))

  expect_error(adrftools:::get_kernel_w(x, v, kernel = "box"))
})

test_that("process_bw() handles grids, strings, functions, and numbers", {
  v <- seq(0, 1, length.out = 11)

  # On an equally spaced grid, the bandwidth is a constant times the spacing
  expect_equal(adrftools:::process_bw(NULL, v), rep(.05, 11))
  expect_equal(adrftools:::process_bw(NULL, v, constant = 1), rep(.1, 11))
  expect_equal(adrftools:::process_bw(NULL, v, x = c(.03, .51)), c(.05, .05))

  # On an unequally spaced grid, it follows the local spacing: the average of
  # the adjacent gaps at grid points, interpolated linearly between them
  v_irr <- c(0, .1, .3, .7, 1.5)
  expect_equal(adrftools:::process_bw(NULL, v_irr, constant = 1),
               c(.1, .15, .3, .6, .8))
  expect_equal(adrftools:::process_bw(NULL, v_irr, constant = 1,
                                      x = c(-1, .05, .5, 2)),
               c(.1, .125, .45, .8))

  set.seed(1)
  v_rand <- sort(runif(20))
  expect_equal(adrftools:::process_bw("nrd0", v_rand), bw.nrd0(v_rand))
  expect_equal(adrftools:::process_bw(bw.SJ, v_rand), bw.SJ(v_rand))
  expect_equal(adrftools:::process_bw(.3, v), .3)

  expect_error(adrftools:::process_bw(-1, v))
  expect_error(adrftools:::process_bw(TRUE, v), "string, function, or number")
  expect_error(adrftools:::process_bw(NULL, v, constant = 0))
})

test_that("interpolation on an unequally spaced grid is accurate and smooth", {
  f <- function(a) sin(2 * a) + a^2 / 3
  fp <- function(a) 2 * cos(2 * a) + 2 * a / 3

  # Dense near 0 and sparse near 3, with the widest gap 75 times the narrowest
  v <- sort(c(0, 3, qbeta(seq(.01, .99, length.out = 49), .7, 1.5) * 3))
  x <- seq(.05, 2.95, length.out = 400)

  W <- adrftools:::get_locpoly_w(x, v)
  expect_lt(max(abs(drop(W %*% f(v)) - f(x))), 1e-3)

  # The bandwidth changes smoothly, so central differences give the derivative
  eps <- 1e-5
  d <- drop((adrftools:::get_locpoly_w(x + eps, v) -
               adrftools:::get_locpoly_w(x - eps, v)) %*% f(v)) / (2 * eps)
  expect_lt(max(abs(d - fp(x))), 2e-2)

  # Cubic polynomials are reproduced exactly
  expect_equal(drop(W %*% (1 + v - v^2 + v^3)), 1 + x - x^2 + x^3,
               tolerance = 1e-8)
})

test_that("get_locpoly_w() reproduces polynomials up to degree p", {
  v <- seq(0, 1, length.out = 21)
  x <- c(.03, .51, .98)

  W <- adrftools:::get_locpoly_w(x, v)
  expect_equal(drop(W %*% v^3), x^3, tolerance = 1e-8)

  W0 <- adrftools:::get_locpoly_w(x, v, p = 0)
  expect_equal(W0, adrftools:::get_kernel_w(x, v))

  W1 <- adrftools:::get_locpoly_w(x, v, p = 1, kernel = "triangular")
  expect_equal(drop(W1 %*% (2 * v)), 2 * x, tolerance = 1e-8)

  expect_error(adrftools:::get_locpoly_w(5, v, kernel = "epanechnikov"),
               "extrapolation")
})

test_that(".gradient() computes numerical derivatives", {
  f <- function(b) c(sum(b^2), prod(b))
  b <- c(1, 2, 3)
  J <- rbind(2 * b, c(6, 3, 2))

  expect_equal(unname(adrftools:::.gradient(f, b)), J, tolerance = 1e-5)
  expect_equal(unname(adrftools:::.gradient(f, b, .direction = "left")), J, tolerance = 1e-5)
  expect_equal(unname(adrftools:::.gradient(f, b, .direction = "right")), J, tolerance = 1e-5)
  expect_equal(unname(adrftools:::.gradient(f, b, .method = "richardson")), J, tolerance = 1e-6)
  expect_equal(unname(adrftools:::.gradient(f, b, .method = "richardson", .direction = "left")),
               J, tolerance = 1e-5)
  expect_equal(unname(adrftools:::.gradient(f, b, .method = "richardson", .direction = "right")),
               J, tolerance = 1e-5)
})

test_that(".sim_p_value() agrees with exact p-values", {
  stat <- qchisq(.9, 3)

  set.seed(1)
  p <- adrftools:::.sim_p_value(stat, c(1, 1, 1), n = 1e5)
  expect_lt(abs(p - .1), 4 * sqrt(.1 * .9 / 1e5))

  # Splitting into chunks of unequal size gives the same kind of answer
  set.seed(1)
  p_chunk <- adrftools:::.sim_p_value(stat, c(1, 1, 1), n = 1e5 + 7, chunk = 3e4)
  expect_lt(abs(p_chunk - .1), 4 * sqrt(.1 * .9 / 1e5))

  # With finite df, Q / 3 has an F(3, 10) distribution
  set.seed(1)
  p_t <- adrftools:::.sim_p_value(stat, c(1, 1, 1), n = 1e5, df = 10)
  p_f <- pf(stat / 3, 3, 10, lower.tail = FALSE)
  expect_lt(abs(p_t - p_f), 4 * sqrt(p_f * (1 - p_f) / 1e5))

  # Unequal eigenvalues, against the saddlepoint approximation; zero
  # eigenvalues are dropped
  ev <- c(3, 1, .5, .1, 0)
  set.seed(1)
  p_w <- adrftools:::.sim_p_value(6, ev, n = 2e5)
  expect_equal(p_w, adrftools:::.quad_form_tail(6, ev, method = "saddlepoint"), tolerance = .03)

  expect_error(adrftools:::make_rmvt(c(0, 0), -diag(2)), "positive definite")
  expect_error(adrftools:::make_rmvt(c(0, 0), diag(3)), "Incompatible")
})

test_that("pool_est() applies Rubin's rules", {
  est <- list(c(1, 2), c(3, 4))
  V <- list(diag(2), 3 * diag(2))

  p <- adrftools:::pool_est(est, V)
  expect_equal(p$est, c(2, 3))
  expect_equal(p$vcov, 2 * diag(2) + 1.5 * matrix(2, 2, 2))

  expect_null(adrftools:::pool_est(est)$vcov)
})

test_that("formatting utilities", {
  expect_identical(adrftools:::.format_p_value(c(.5, 1e-6, NA), digits = 3),
                   c("0.500", "< 0.001", NA))

  df <- data.frame(a = c(1.23456, -0.00001, NA), b = c("1", "2", "x"), c = c(Inf, 1, 2))
  out <- adrftools:::round_df_char(df, digits = 2, na_vals = ".")
  expect_identical(out$a, c("1.23", "-0.00", "."))
  expect_identical(out$c[1], "N/A")

  out_pad <- adrftools:::round_df_char(data.frame(a = c(1.5, 2.25)), digits = 2, pad = " ")
  expect_identical(nchar(out_pad$a), c(4L, 4L))

  expect_identical(adrftools:::round_df_char(data.frame(), 2), data.frame())
  expect_s3_class(adrftools:::round_df_char(matrix(1.234, 1, 1), 1), "data.frame")

  expect_identical(adrftools:::add_quotes("a"), '"a"')
  expect_identical(adrftools:::add_quotes("a", 1), "'a'")
  expect_identical(adrftools:::add_quotes("a", FALSE), "a")
  expect_identical(adrftools:::add_quotes("a", TRUE), '"a"')
  expect_identical(adrftools:::add_quotes("a", "`"), "`a`")
  expect_identical(adrftools:::add_quotes("a", "(["), "([a[(")
  expect_error(adrftools:::add_quotes("a", 3))

  expect_identical(adrftools:::center_just("ab", wrt = "abcdef"), "  ab")
  expect_type(adrftools:::center_just("ab"), "character")

  expect_identical(adrftools:::str2num(c("1", NA, "a")), c(1, NA, NA))
  expect_true(adrftools:::can_str2num(c("1", NA)))
  expect_false(adrftools:::can_str2num("a"))
  expect_true(adrftools:::can_str2num(1:2))

  expect_identical(adrftools:::get_by_grid_labels(data.frame(a = 1:2, b = c("x", "y"))),
                   c('a = 1, b = "x"', 'a = 2, b = "y"'))
})

test_that("miscellaneous helpers", {
  expect_identical(adrftools:::block_diag(matrix(1, 1, 2), 2),
                   rbind(c(1, 1, 0, 0), c(0, 0, 1, 1)))
  expect_identical(adrftools:::block_diag(1:2), matrix(1:2))

  expect_identical(adrftools:::get_varnames(quote(log(x) + y$z * f(w, 2))),
                   c("x", "y$z", "w"))

  df <- adrftools:::make_df(c("a", "b"), 2, types = c("integer", NA))
  expect_identical(names(df), c("a", "b"))
  expect_type(df$a, "integer")
  expect_identical(dim(adrftools:::make_df(NULL, NULL)), c(0L, 0L))
  expect_identical(rownames(adrftools:::make_df(1, c("r1", "r2"))), c("r1", "r2"))
  expect_error(adrftools:::make_df(2, 1, types = c("numeric", "numeric", "numeric")))
  expect_error(adrftools:::make_df(1, 1, types = "date"))

  expect_identical(adrftools:::make_list(2), list(NULL, NULL))
  expect_identical(adrftools:::make_list(NULL), list())
  expect_identical(names(adrftools:::make_list(c("a", "b"))), c("a", "b"))
  expect_error(adrftools:::make_list(list(1)))

  expect_identical(adrftools:::rep_with(1, c(a = 1, b = 2)), c(a = 1, b = 1))

  expect_true(adrftools:::all_the_same(c(1, 1, NA)))
  expect_false(adrftools:::all_the_same(c(1, NA), na.rm = FALSE))
  expect_true(adrftools:::all_the_same(c("a", "a")))
  expect_true(adrftools:::all_the_same(1))

  expect_identical(adrftools:::squish(c(-1, .5, 2), 0, 1), c(0, .5, 1))

  expect_true(adrftools:::is_count(3))
  expect_false(adrftools:::is_count(3.5))

  expect_true(adrftools:::any_apply(list(1, "a"), is.character))
  expect_false(adrftools:::any_apply(1:3, is.character))
  expect_true(adrftools:::all_apply(list(1, 2), is.numeric))
  expect_false(adrftools:::all_apply(factor("a"), is.numeric))

  f <- function(...) adrftools:::...get("b", 0)
  expect_identical(f(a = 1, b = 2), 2)
  expect_identical(f(a = 1), 0)

  g <- function(...) adrftools:::...mget(c("a", "c"))
  expect_identical(g(a = 1, b = 2), list(a = 1))
  expect_identical(g(b = 2), list())

  expect_s3_class(adrftools:::.it("a"), "cli_ansi_string")
})

test_that("process_df() returns Inf for chi-squared statistics and unsupported models", {
  fit <- glm(I(Block >= 14) ~ logBLL, data = nhanes3lead, family = binomial)
  expect_identical(adrftools:::process_df(fit), Inf)

  fit_lm <- lm(Math ~ logBLL, data = nhanes3lead)
  expect_equal(adrftools:::process_df(fit_lm), df.residual(fit_lm))

  expect_identical(adrftools:::process_df(structure(list(), class = "not_a_model")), Inf)
})

test_that("process_family() reduces families to their link functions", {
  fit <- glm(I(Block >= 14) ~ logBLL, data = nhanes3lead, family = binomial)

  f <- adrftools:::process_family(fit)
  expect_named(f, c("link", "linkfun", "linkinv", "mu.eta"), ignore.order = TRUE)

  expect_identical(adrftools:::process_family(fit, type = "link")$link, "identity")
  expect_identical(adrftools:::process_family(structure(list(), class = "not_a_model"))$link,
                   "identity")
})

test_that("process_ci.type() validates the interval type", {
  expect_null(adrftools:::process_ci.type("perc", "none"))
  expect_identical(adrftools:::process_ci.type("perc", "unconditional"), "wald")
  expect_identical(adrftools:::process_ci.type("perc", "posterior"), "perc")
  expect_error(adrftools:::process_ci.type("bc", "posterior"))
  expect_identical(adrftools:::process_ci.type("bc", "bootstrap", FALSE), "bc")
})

test_that("process_family() rebuilds link functions from the link name", {
  fam <- structure(list(family = "custom", link = "logit"), class = "family")
  local_mocked_bindings(get_family = function(...) fam, .package = "insight")

  f <- adrftools:::process_family(structure(list(), class = "some_model"))
  expect_equal(f$linkinv(0), .5)
  expect_equal(f$linkfun(.5), 0)
  expect_equal(f$mu.eta(0), .25)

  fam$link <- "not_a_link"
  f2 <- adrftools:::process_family(structure(list(), class = "some_model"))
  expect_identical(f2$link, "identity")
})

test_that("summary() intervals and plot() bands use the same simultaneous critical value", {
  fit <- lm(Math ~ poly(logBLL, 3) + Male + PIR, data = nhanes3lead)
  a <- adrf(fit, treat = "logBLL", n = 21)

  set.seed(10)
  s <- summary(a(logBLL = get_values(a)))
  set.seed(10)
  rb <- ribbon_data(plot(a))

  expect_equal(rb$ymin, s$conf.low, tolerance = 1e-12)
  expect_equal(rb$ymax, s$conf.high, tolerance = 1e-12)
})

test_that("simultaneous Wald inference uses the sup-t critical value and p-values from simultaneous", {
  fit <- lm(Math ~ poly(logBLL, 3) + Male + PIR, data = nhanes3lead)
  a <- adrf(fit, treat = "logBLL", n = 21)
  est <- a(logBLL = get_values(a))
  V <- vcov(est)

  set.seed(10)
  s <- summary(est, df = 30.5)
  set.seed(10)
  crit <- adrftools:::calibrate_level(.95, vcov = V, df = 30.5)

  expect_equal(attr(s, "crit"), attr(crit, "crit"), ignore_attr = TRUE)

  set.seed(11)
  s <- summary(est, null = 50, conf_level = 0)
  set.seed(11)
  p <- adrftools:::simultaneous_p_value(coef(est), vcov = V, null = 50)

  expect_equal(s$p.value, unname(p))
})

test_that("posterior inference uses the percentile intervals and p-values from simultaneous", {
  set.seed(1)
  dr <- matrix(rnorm(3000), ncol = 3L) %*% chol(matrix(c(1, .8, .6, .8, 1, .8, .6, .8, 1), 3))
  dr[, 3L] <- 0

  for (sim in c(TRUE, FALSE)) {
    expect_equal(adrftools:::posterior_ci(dr, parm = 1:2, level = .9, simultaneous = sim),
                 adrftools:::simultaneous_ci(draws = dr[, 1:2], conf_level = .9,
                                             simultaneous = sim),
                 ignore_attr = TRUE)

    p <- adrftools:::posterior_p_value(dr, null = .5, simultaneous = sim)

    expect_equal(p, adrftools:::simultaneous_p_value(draws = dr, null = .5,
                                                     simultaneous = sim),
                 ignore_attr = TRUE)
    expect_true(is.na(p[3L]))
  }
})

test_that("no object is defined twice in the package source", {
  # The code copied from simultaneous (R/simultaneous.R) must not share a name
  # with anything else in the package, since one definition would silently
  # replace the other. The source is available under devtools::test() but not
  # R CMD check.
  r_dir <- test_path("..", "..", "R")
  skip_if_not(file.exists(file.path(r_dir, "simultaneous.R")),
              "the package source is not available")

  defined <- unlist(lapply(list.files(r_dir, pattern = "\\.[rR]$", full.names = TRUE),
                           function(f) {
    exprs <- parse(f, keep.source = FALSE)

    unlist(lapply(exprs, function(e) {
      if (is.call(e) && (identical(e[[1L]], as.name("<-")) ||
                         identical(e[[1L]], as.name("="))) &&
          (is.name(e[[2L]]) || is.character(e[[2L]]))) {
        as.character(e[[2L]])
      }
    }))
  }))

  expect_true(all(c("calibrate_level", "simultaneous_ci", "simultaneous_p_value",
                    ".sup_t_crit") %in% defined))
  expect_identical(unique(defined[duplicated(defined)]), character(0L))
})
