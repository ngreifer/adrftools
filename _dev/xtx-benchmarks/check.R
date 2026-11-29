source("setup.R")
set.seed(1)
d <- nhanes3lead
d$Dup <- d$Age * 2                  # aliased coefficient
d$hi <- as.integer(d$Math > median(d$Math))
d$cnt <- rpois(nrow(d), 3)
d$expo <- runif(nrow(d), 1, 3)
d$cl <- sample(1:60, nrow(d), TRUE)

f_doc <- Math ~ poly(logBLL, 5) * Male * (Age + Race + PIR + Enough_Food)
cases <- list(
  lm_uncond   = function() adrf(lm(f_doc, d), treat = "logBLL"),
  lm_by       = function() adrf(lm(f_doc, d), treat = "logBLL", by = ~Male),
  lm_subset   = function() adrf(lm(f_doc, d), treat = "logBLL", subset = Race == "White"),
  lm_aliased  = function() adrf(lm(Math ~ splines::ns(logBLL, 4) * Male + Age + Dup + Race, d), treat = "logBLL"),
  lm_rowdep   = function() adrf(lm(Math ~ I(logBLL - mean(logBLL)) * Race + I((logBLL - mean(logBLL))^2) + Age, d), treat = "logBLL"),
  lm_HC3      = function() adrf(lm(f_doc, d), treat = "logBLL", vcov = "HC3"),
  lm_cluster  = function() adrf(lm(f_doc, d), treat = "logBLL", cluster = ~cl),
  lm_wts      = function() adrf(lm(f_doc, d, weights = MEC_wt), treat = "logBLL"),
  glm_logit   = function() adrf(glm(hi ~ poly(logBLL, 3) * (Male + Age + Race + PIR), binomial, d), treat = "logBLL"),
  glm_offset  = function() adrf(glm(cnt ~ splines::ns(logBLL, 3) + Male + Age + offset(log(expo)), poisson, d), treat = "logBLL"),
  shift       = function() shift_curve(lm(f_doc, d), treat = "logBLL"),
  boot        = function() { set.seed(9); adrf(lm(f_doc, d), treat = "logBLL", vcov = "fwb", fwb.args = list(R = 50, verbose = FALSE)) }
)

res <- lapply(names(cases), function(nm) {
  out <- lapply(variants, function(v) with_variant(v, suppressMessages(cases[[nm]]())))
  names(out) <- variants
  b <- out[["base"]]
  cmp <- vapply(variants[-1], function(v) {
    e <- max(abs(attr(out[[v]], ".est") - attr(b, ".est")) / pmax(1, abs(attr(b, ".est"))))
    V <- max(abs(attr(out[[v]], ".vcov") - attr(b, ".vcov"))) / max(abs(attr(b, ".vcov")))
    max(e, V)
  }, numeric(1))
  data.frame(case = nm, t(signif(cmp, 2)))
})
print(do.call(rbind, res), row.names = FALSE)
