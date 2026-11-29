suppressMessages(pkgload::load_all("/Users/NoahGreifer/Dropbox/Research/R/adrftools", quiet = TRUE))
library(xtx)
ns <- asNamespace("adrftools")
.orig_fit_one <- get(".adrf_fit_one", ns)
local({
  src <- new.env(parent = ns)
  sys.source("adrf_fit_one_xtx.R", envir = src)
  f <- src$.adrf_fit_one_xtx
  environment(f) <- ns
  utils::assignInNamespace(".adrf_fit_one", f, "adrftools")
})
variants <- c("base", "frame", "dense", "perk", "grid", "grid+hat")
with_variant <- function(v, expr) {
  old <- options(bench.xtx = v)
  on.exit(options(old))
  force(expr)
}
data("nhanes3lead", package = "adrftools")

# Hat values for lm()/glm() fits from xtx::quadratic_diagonal() on the design of
# the fit, used in place of qr.qy() on an n x r identity when
# options(bench.hat = "xtx")
.orig_hat_values <- get(".hat_values", ns)
.hat_values_xtx <- function(model, n) {
  q <- model[["qr"]]
  if (getOption("bench.hat", "base") != "xtx" || !inherits(model, "lm") ||
      !inherits(q, "qr")) {
    return(.orig_hat_values(model, n))
  }
  r <- q[["rank"]]
  p <- ncol(q[["qr"]])
  piv <- q[["pivot"]][seq_len(r)]
  Rinv <- backsolve(qr.R(q)[seq_len(r), seq_len(r), drop = FALSE], diag(r))
  V <- matrix(0, p, p)
  V[piv, piv] <- tcrossprod(Rinv)
  w <- model[["weights"]]
  D <- xtx::design_matrix(model)
  if (nrow(D) != n) return(.orig_hat_values(model, n))
  h <- if (is.null(w)) xtx::quadratic_diagonal(D, V) else xtx::quadratic_diagonal(sqrt(w) * D, V)
  unname(h)
}
environment(.hat_values_xtx) <- list2env(list(.orig_hat_values = .orig_hat_values), parent = ns)
utils::assignInNamespace(".hat_values", .hat_values_xtx, "adrftools")
with_variant <- function(v, expr) {
  hat <- if (grepl("\\+hat$", v)) "xtx" else "base"
  old <- options(bench.xtx = sub("\\+hat$", "", v), bench.hat = hat)
  on.exit(options(old))
  force(expr)
}
