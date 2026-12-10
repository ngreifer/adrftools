# The xtx path (see R/xtx.R) must give the estimates and covariances of the
# original path, and fall back to it when a variable of the model depends on
# other rows of the grid

skip_if_not_installed("XtX")

# Whether the xtx designs were used while evaluating `expr`
xtx_used <- function(expr, env = parent.frame()) {
  used <- FALSE
  orig <- adrftools:::.xtx_designs
  local_mocked_bindings(.xtx_designs = function(...) {
    out <- orig(...)
    used <<- used || !is.null(out)
    out
  })
  force(expr)
  used
}

compare_paths <- function(call, used = TRUE) {
  withr::local_options(adrftools.xtx = FALSE)
  a <- eval.parent(call)

  withr::local_options(adrftools.xtx = TRUE)
  u <- xtx_used(b <- eval.parent(call))

  expect_identical(u, used)
  expect_equal(attr(b, ".est"), attr(a, ".est"), tolerance = 1e-10)

  if (!is.null(attr(a, ".vcov"))) {
    expect_equal(attr(b, ".vcov"), attr(a, ".vcov"), tolerance = 1e-8)
  }
}

set.seed(123)
n <- 300
d <- data.frame(x1 = rnorm(n), x2 = rnorm(n),
                f = factor(sample(letters[1:3], n, TRUE)),
                g = factor(sample(LETTERS[1:2], n, TRUE)),
                w = runif(n, .5, 2))
d$A <- .5 * d$x1 + rnorm(n)
d$Ap <- exp(d$A / 2)
d$Y <- 1 + .5 * d$A + sin(d$A) + .3 * d$x1 + rnorm(n)
d$B <- rbinom(n, 1, plogis(-.3 + .4 * d$A + .2 * d$x1))
d$C <- rpois(n, exp(.2 + .2 * d$A))

test_that("lm and glm with splines and interactions", {
  fit1 <- lm(Y ~ splines::ns(A, 3) * (x1 + f) + x2, data = d)
  compare_paths(quote(adrf(fit1, treat = "A")))
  compare_paths(quote(adrf(fit1, treat = "A", vcov = "HC3")))
  compare_paths(quote(adrf(fit1, treat = "A", by = ~g)))
  compare_paths(quote(adrf(fit1, treat = "A", vcov = "none")))

  fit2 <- glm(B ~ poly(A, 3) * f + x1, data = d, family = binomial)
  compare_paths(quote(adrf(fit2, treat = "A")))
  compare_paths(quote(adrf(fit2, treat = "A", by = ~g, wts = "w")))

  fit3 <- glm(C ~ A + I(A^2) + A:x1 + log(Ap) + x2, data = d, family = poisson)
  compare_paths(quote(adrf(fit3, treat = "A")))
})

test_that("weights, clusters, and aliased coefficients", {
  fit <- glm(B ~ splines::bs(A, 4) + x1 + f, data = d, family = quasibinomial,
             weights = w)
  compare_paths(quote(adrf(fit, treat = "A")))
  compare_paths(quote(adrf(fit, treat = "A", cluster = ~g)))

  d$x3 <- 2 * d$x1
  fit2 <- lm(Y ~ splines::ns(A, 3) + x1 + x3 + f, data = d)
  compare_paths(quote(adrf(fit2, treat = "A")))
})

test_that("shift curves", {
  fit <- lm(Y ~ splines::ns(A, 3) * x1 + f, data = d)
  compare_paths(quote(shift_curve(fit, treat = "A")))
})

test_that("variables that depend on other rows fall back to the original path", {
  # The treatment as the only variable: the units are collapsed to one
  fit0 <- glm(B ~ splines::ns(A, 3), data = d, family = binomial)
  compare_paths(quote(adrf(fit0, treat = "A")))
  compare_paths(quote(adrf(fit0, treat = "A", vcov = "none")))

  fit1 <- lm(Y ~ I(A - mean(A)) + x1, data = d)
  compare_paths(quote(adrf(fit1, treat = "A")), used = FALSE)

  fit2 <- lm(Y ~ rank(A) + x1, data = d)
  compare_paths(quote(adrf(fit2, treat = "A")), used = FALSE)

  fit3 <- glm(C ~ A + x1 + offset(.1 * A), data = d, family = poisson)
  compare_paths(quote(adrf(fit3, treat = "A")), used = FALSE)
})

test_that("offsets that do not depend on the treatment", {
  d$E <- runif(n, 1, 3)

  fit1 <- glm(C ~ splines::ns(A, 3) + x1 + offset(log(E)), data = d,
              family = poisson)
  compare_paths(quote(adrf(fit1, treat = "A")))

  fit2 <- glm(C ~ splines::ns(A, 3) + x1, offset = log(E), data = d,
              family = poisson)
  compare_paths(quote(adrf(fit2, treat = "A")))
})

test_that("the bootstrap gives the same replicates", {
  skip_if_not_installed("fwb")
  fit <- glm(B ~ splines::ns(A, 3) * x1 + f, data = d, family = binomial)

  set.seed(1)
  withr::with_options(list(adrftools.xtx = FALSE), {
    a <- adrf(fit, treat = "A", vcov = "fwb", fwb.args = list(R = 20, verbose = FALSE))
  })
  set.seed(1)
  b <- adrf(fit, treat = "A", vcov = "fwb", fwb.args = list(R = 20, verbose = FALSE))

  expect_equal(attr(b, ".boot")[["t"]], attr(a, ".boot")[["t"]], tolerance = 1e-10)
})

# The general path (see R/xtx_general.R) -----------------------------------------

xtx_general_used <- function(expr) {
  used <- FALSE
  orig <- adrftools:::.xtx_general
  local_mocked_bindings(.xtx_general = function(...) {
    out <- orig(...)
    used <<- used || !is.null(out)
    out
  })
  force(expr)
  used
}

compare_general <- function(call, used = TRUE) {
  withr::local_options(adrftools.xtx = FALSE)
  a <- suppressMessages(eval.parent(call))

  withr::local_options(adrftools.xtx = TRUE)
  u <- xtx_general_used(b <- suppressMessages(eval.parent(call)))

  expect_identical(u, used)
  expect_equal(attr(b, ".est"), attr(a, ".est"), tolerance = 1e-10)

  if (!is.null(attr(a, ".vcov"))) {
    expect_equal(attr(b, ".vcov"), attr(a, ".vcov"), tolerance = 1e-8)
  }
}

test_that("ordinal models on the general path", {
  skip_if_not_installed("MASS")
  d$O <- cut(.5 * d$A + .3 * d$x1 + rlogis(n), c(-Inf, -1, 0, 1, Inf),
             ordered_result = TRUE)

  fit <- MASS::polr(O ~ splines::ns(A, 3) * x1 + f, data = d, Hess = TRUE)
  compare_general(quote(adrf(fit, treat = "A")))
  compare_general(quote(adrf(fit, treat = "A", by = ~g)))
  compare_general(quote(adrf(fit, treat = "A", outcome = c("(0,1]", "(1, Inf]"))))

  fit2 <- MASS::polr(O ~ A + I(A^2) + x1, data = d, Hess = TRUE, method = "probit")
  compare_general(quote(adrf(fit2, treat = "A")))

  # The treatment as the only variable: the units are collapsed to one
  fit3 <- MASS::polr(O ~ splines::ns(A, 3), data = d, Hess = TRUE)
  compare_general(quote(adrf(fit3, treat = "A")))
})

test_that("beta regressions on the general path", {
  skip_if_not_installed("betareg")
  d$P <- pmin(pmax(plogis(.5 * d$A + rnorm(n, sd = .5)), 1e-3), 1 - 1e-3)

  fit <- betareg::betareg(P ~ splines::ns(A, 3) * x1 + f | x2, data = d)
  compare_general(quote(adrf(fit, treat = "A")))
  compare_general(quote(adrf(fit, treat = "A", type = "link")))
})

test_that("fixest models on the general path", {
  skip_if_not_installed("fixest")

  fit <- fixest::feols(Y ~ (A + I(A^2)) * x1 + x2 | f, data = d)
  compare_general(quote(adrf(fit, treat = "A")))
  compare_general(quote(adrf(fit, treat = "A", by = ~g)))

  fit2 <- fixest::feols(Y ~ splines::ns(A, 3) + x1 | f, data = d)
  compare_general(quote(adrf(fit2, treat = "A")))

  # predict() for fixest models evaluates a spline basis in an interaction on
  # the new data rather than with the parameters of the fit, which the XtX
  # designs use, so the check against the model's own predictions fails
  fit3 <- fixest::feols(Y ~ splines::ns(A, 3) * x1 | f, data = d)
  compare_general(quote(adrf(fit3, treat = "A")), used = FALSE)
})

test_that("betareg leverages match hatvalues() without the n x n hat matrix", {
  skip_if_not_installed("betareg")
  d$P <- pmin(pmax(plogis(.5 * d$A + rnorm(n, sd = .5)), 1e-3), 1 - 1e-3)

  for (fit in list(betareg::betareg(P ~ A + x1 | x2, data = d),
                   betareg::betareg(P ~ splines::ns(A, 3) + f, data = d, weights = w))) {
    expect_equal(adrftools:::.betareg_hatvalues(fit), unname(hatvalues(fit)),
                 tolerance = 1e-12)
  }
})
