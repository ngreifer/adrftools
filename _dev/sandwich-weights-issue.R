library(sandwich)
cat("sandwich", format(packageVersion("sandwich")), "| MASS", format(packageVersion("MASS")),
    "| nnet", format(packageVersion("nnet")), "| mgcv", format(packageVersion("mgcv")),
    "| ordinal", format(packageVersion("ordinal")), "| WeightIt", format(packageVersion("WeightIt")), "\n")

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

cat("\n== 1. bread.polr() ==\n")
for (k in c(1, 10)) {
  d$wk <- d$w * k
  p <- MASS::polr(yo ~ x1 + x2, data = d, weights = wk, Hess = TRUE)
  g <- suppressWarnings(glm(yb ~ x1 + x2, data = d, weights = wk, family = quasibinomial()))
  cat(sprintf("weights x%-3s polr: bread/vcov = %7.1f (nrow = %d), SE(x1) sandwich() = %.5f, with bread = vcov * nrow: %.5f | glm SE(x1) sandwich() = %.5f\n",
      k, mean(bread(p)[1:2, 1:2] / vcov(p)[1:2, 1:2]), n, se(sandwich(p)),
      se((B <- bread(p) / p$n * n) %*% meat(p) %*% B / n), se(sandwich(g))))
}
p <- MASS::polr(yo ~ x1 + x2, data = d, weights = w, Hess = TRUE)
cl <- ordinal::clm(yo ~ x1 + x2, data = d, weights = w)
cat("polr x$n:", round(p$n, 1), "| SE(x1) WeightIt::ordinal_weightit():",
    round(se(vcov(WeightIt::ordinal_weightit(yo ~ x1 + x2, data = d, weights = d$w))), 5),
    "| clm sandwich():", round(se(sandwich(cl)), 5), "\n")
cat("clm x$n:", cl$n, " nobs():", round(nobs(cl), 1), "\n")

cat("\n== 2. estfun.multinom() ==\n")
m0 <- nnet::multinom(ym ~ x1 + x2, data = d, weights = w, trace = FALSE, reltol = 1e-12)
m1 <- nnet::multinom(ym ~ x1 + x2, data = d, weights = w, trace = FALSE, reltol = 1e-12, model = TRUE)
cat("max |colSums(estfun())|, model = FALSE:", signif(max(abs(colSums(estfun(m0)))), 3),
    " model = TRUE:", signif(max(abs(colSums(estfun(m1)))), 3), "\n")
cat("SE(mid:x1) sandwich(), model = FALSE:", round(se(sandwich(m0), "mid:x1"), 5),
    " model = TRUE:", round(se(sandwich(m1), "mid:x1"), 5), "\n")
cat("estfun(model = FALSE) * x$weights equals estfun(model = TRUE):",
    isTRUE(all.equal(estfun(m0) * as.vector(m0$weights), estfun(m1), check.attributes = FALSE)), "\n")

cat("\n== 3. estfun.rlm() and bread.rlm() ==\n")
X <- model.matrix(~ x1 + x2, d)
r1 <- MASS::rlm(yc ~ x1 + x2, data = d, weights = w)                     # wt.method = "inv.var"
rt <- MASS::rlm(X * sqrt(d$w), d$yc * sqrt(d$w))                          # the regression inv.var fits
cat("inv.var: coef equal to transformed fit:", isTRUE(all.equal(unname(coef(r1)), unname(coef(rt)))),
    "| max |colSums(estfun())|:", signif(max(abs(colSums(estfun(r1)))), 3),
    "(transformed fit:", signif(max(abs(colSums(estfun(rt)))), 3), ")\n")
cat("inv.var: SE(x1) sandwich() =", round(se(sandwich(r1)), 5), " transformed fit:", round(sqrt(sandwich(rt)[2, 2]), 5), "\n")
for (k in c(1, 10)) {
  d$wk <- d$w * k
  ri <- MASS::rlm(yc ~ x1 + x2, data = d, weights = wk)
  rc <- MASS::rlm(yc ~ x1 + x2, data = d, weights = wk, wt.method = "case")
  cat(sprintf("weights x%-3s SE(x1) sandwich(): inv.var %.5f, case %.5f\n", k, se(sandwich(ri)), se(sandwich(rc))))
}
# case weights: bread vs n * inverse of the numerical Jacobian of the summed scores (s held fixed)
rc <- MASS::rlm(yc ~ x1 + x2, data = d, weights = w, wt.method = "case")
score_sum <- function(b) { z <- drop(d$yc - X %*% b) / rc$s; colSums(X * (rc$psi(z) * z * d$w)) }
J <- sapply(1:3, function(j) { h <- 1e-6; e <- replace(numeric(3), j, h); (score_sum(coef(rc) + e) - score_sum(coef(rc) - e)) / (2 * h) })
cat("case: max |colSums(estfun())|:", signif(max(abs(colSums(estfun(rc)))), 3),
    "| bread()[x1,x1] =", round(bread(rc)[2, 2], 4), " n * solve(-J)[x1,x1] =", round((n * solve(-J))[2, 2], 4), "\n")
zc <- residuals(rc) / rc$s
br_ok <- chol2inv(qr.R(qr(X * sqrt(abs(rc$psi(zc, deriv = 1)) / rc$s * d$w)))) * n
cat("case: bread with sqrt(w) in place of w, [x1,x1] =", round(br_ok[2, 2], 4), "\n")
cat("wresid: inv.var equals sqrt(w) * residuals:", isTRUE(all.equal(unname(r1$wresid), unname(sqrt(d$w) * residuals(r1)))),
    "| case equals residuals:", isTRUE(all.equal(unname(rc$wresid), unname(residuals(rc)))), "\n")
# the corrected methods
rlm_fixed <- function(x, inv.var) {
  X <- model.matrix(x); w <- weights(x); n <- nrow(X)
  z <- x$wresid / x$s
  v <- if (inv.var) sqrt(w) else w
  ef <- X * (x$psi(z) * z * v)
  br <- chol2inv(qr.R(qr(X * sqrt(abs(x$psi(z, deriv = 1)) / x$s * w)))) * n
  list(ef = ef, bread = br, vcov = br %*% crossprod(ef) %*% br / n^2)
}
f1 <- rlm_fixed(r1, inv.var = TRUE)
cat("fixed inv.var: estfun, bread, vcov equal transformed fit:",
    isTRUE(all.equal(unname(f1$ef), unname(estfun(rt)), check.attributes = FALSE)), isTRUE(all.equal(f1$bread, unname(bread(rt)))),
    isTRUE(all.equal(f1$vcov, unname(sandwich(rt)))), "\n")
cat("fixed case: bread[x1,x1] =", round(rlm_fixed(rc, inv.var = FALSE)$bread[2, 2], 4), "\n")
r0 <- MASS::rlm(yc ~ x1 + x2, data = d)
r0f <- r0; r0f$weights <- rep(1, n)
cat("fixed, no weights: vcov equals current sandwich():", isTRUE(all.equal(rlm_fixed(r0f, TRUE)$vcov, unname(sandwich(r0)))), "\n")
for (k in c(1, 10)) {
  d$wk <- d$w * k
  ri <- MASS::rlm(yc ~ x1 + x2, data = d, weights = wk)
  rc2 <- MASS::rlm(yc ~ x1 + x2, data = d, weights = wk, wt.method = "case")
  cat(sprintf("weights x%-3s fixed SE(x1): inv.var %.5f, case %.5f\n", k,
      sqrt(rlm_fixed(ri, TRUE)$vcov[2, 2]), sqrt(rlm_fixed(rc2, FALSE)$vcov[2, 2])))
}

cat("\n== 4. estfun() for gam and bam fits ==\n")
gg <- glm(yg ~ x1 + x2, data = d, weights = w, family = Gamma("log"))
ga <- mgcv::gam(yg ~ x1 + x2, data = d, weights = w, family = Gamma("log"))
cat("Gamma(log), no smooths: coef equal to glm:", isTRUE(all.equal(unname(coef(gg)), unname(coef(ga)), tolerance = 1e-6)),
    "| max |colSums(estfun())| gam:", signif(max(abs(colSums(estfun(ga)))), 3), " glm:", signif(max(abs(colSums(estfun(gg)))), 3), "\n")
cat("Gamma(log), no smooths: SE(x1) sandwich() gam:", round(se(sandwich(ga)), 5), " glm:", round(se(sandwich(gg)), 5), "\n")
sc <- ga$prior.weights * (ga$y - fitted(ga)) * ga$family$mu.eta(ga$linear.predictors) / ga$family$variance(fitted(ga))
cat("gam: weights(x, 'working') equal glm working weights:", isTRUE(all.equal(unname(weights(ga, "working")), unname(weights(gg, "working")))),
    "| residuals(x, 'working') equal x$z - eta:", isTRUE(all.equal(unname(residuals(ga, "working")), unname(ga$z - ga$linear.predictors)) ), "\n")
cat("gam: x$working.weights * working residuals equal score:", isTRUE(all.equal(unname(ga$working.weights * residuals(ga, "working")), unname(sc))),
    "| x$weights * working residuals equal score:", isTRUE(all.equal(unname(ga$weights * residuals(ga, "working")), unname(sc))), "\n")
wres <- residuals(ga, "working") * weights(ga, "working")
disp <- sum(wres^2) / sum(weights(ga, "working"))                    # the dispersion bread.gam() uses
efs <- sc * model.matrix(ga) / disp
cat("gam: family scores max |colSums|:", signif(max(abs(colSums(efs))), 3),
    "| SE(x1) sandwich() with family scores:", round(se(sandwich(ga, meat. = crossprod(efs) / n)), 5), "\n")
for (k in c(1, 10)) {
  d$wk <- d$w * k
  b <- mgcv::bam(yc ~ x1 + x2, data = d, weights = wk)
  g2 <- mgcv::gam(yc ~ x1 + x2, data = d, weights = wk)
  cat(sprintf("weights x%-3s gaussian, no smooths: SE(x1) sandwich() bam %.5f, gam %.5f, lm %.5f\n", k,
      se(sandwich(b)), se(sandwich(g2)), se(sandwich(lm(yc ~ x1 + x2, data = d, weights = wk)))))
}
b <- mgcv::bam(yc ~ x1 + x2, data = d, weights = w)
cat("bam: residuals(x, 'working') equal sqrt(w) * (y - fitted):", isTRUE(all.equal(unname(residuals(b, "working")), sqrt(d$w) * (b$y - b$fitted.values))),
    "| weights(x, 'working') equal w:", isTRUE(all.equal(unname(weights(b, "working")), d$w)), "\n")
