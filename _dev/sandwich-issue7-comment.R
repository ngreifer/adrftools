# Reproduces the numbers in the comment on https://codeberg.org/zeileis/sandwich/issues/7
library(sandwich)
cat("sandwich", format(packageVersion("sandwich")), "| mgcv", format(packageVersion("mgcv")),
    "| ordinal", format(packageVersion("ordinal")), "\n")

set.seed(1)
n <- 500
d <- data.frame(x1 = rnorm(n), x2 = rbinom(n, 1, 0.5))
eta <- 0.5 * d$x1 - 0.5 * d$x2
d$yo <- cut(eta + rlogis(n), c(-Inf, -0.5, 0.5, Inf), labels = c("lo", "mid", "hi"), ordered_result = TRUE)
d$ym <- factor(d$yo, ordered = FALSE)
d$yc <- 1 + eta + rt(n, df = 3)
d$yg <- rgamma(n, shape = 2, rate = 2 / exp(0.2 + eta))
d$yb <- rbinom(n, 1, plogis(eta))
d$w <- runif(n, 0.2, 2)
se <- function(V, j = "x1") { if (is.null(dimnames(V))) j <- 2L; sqrt(V[j, j]) }

cat("\n== Zero weights in glm, gam, and clm fits ==\n")
d$w0 <- d$w * (seq_len(n) %% 10 != 0)                                     # 50 of 500 weights set to 0
d1 <- d[d$w0 > 0, ]
muffle <- function(expr) withCallingHandlers(expr, warning = function(w) { cat("warning:", conditionMessage(w), "\n"); invokeRestart("muffleWarning") })
# glm
g0 <- suppressWarnings(glm(yb ~ x1 + x2, data = d, weights = w0, family = quasibinomial()))
g1 <- suppressWarnings(glm(yb ~ x1 + x2, data = d1, weights = w0, family = quasibinomial()))
cat("glm: bread() uses", sum(suppressWarnings(summary(g0))$df[1:2]), "units, NROW(estfun()) =", NROW(estfun(g0)),
    ", length(hatvalues()) =", length(hatvalues(g0)), "\n")
cat("glm SE(x1) sandwich(), zero weights kept:", round(se(suppressWarnings(sandwich(g0))), 5),
    " dropped:", round(se(sandwich(g1)), 5), "\n")
# gam
for (fam in list(gaussian(), Gamma("log"))) {
  ga0 <- mgcv::gam(update(yc ~ x1 + x2, if (fam$family == "Gamma") yg ~ . else . ~ .), data = d, weights = w0, family = fam)
  cat(sprintf("gam (%s): NA working residuals: %d | NA rows of estfun(): %d | all of sandwich() NA: %s | summary(x)$n used by bread.gam(): %d\n",
      fam$family, sum(is.na(residuals(ga0, "working"))), sum(!complete.cases(estfun(ga0))),
      all(is.na(sandwich(ga0))), summary(ga0)$n))
}
# clm
c0 <- ordinal::clm(yo ~ x1 + x2, data = d, weights = w0)
cat("clm: length(fitted.values):", length(c0$fitted.values), " nrow(model.frame):", nrow(model.frame(c0)), " x$n:", c0$n, "\n")
ef <- muffle(estfun(c0))
c1 <- ordinal::clm(yo ~ x1 + x2, data = d1, weights = w0)
cat("clm: max |colSums(estfun())|, zero weights kept:", signif(max(abs(colSums(ef))), 3), " dropped:", signif(max(abs(colSums(estfun(c1)))), 3), "\n")
# rescaling the bread fixes HC0 but not vcovCL()
m0 <- lm(yc ~ x1 + x2, data = d, weights = w0)
m1 <- lm(yc ~ x1 + x2, data = d1, weights = w0)
B <- bread(m0) / sum(summary(m0)$df[1:2]) * n                             # bread scaled by NROW(estfun())
cat("lm, bread rescaled: SE(x1) ratio to positive-weight fit, HC0:", round(se(sandwich(m0, bread. = B)) / se(sandwich(m1)), 4),
    " vcovCL() default:", round(se(sandwich(m0, bread. = B, meat. = meatCL(m0))) / se(vcovCL(m1)), 4), "\n")
