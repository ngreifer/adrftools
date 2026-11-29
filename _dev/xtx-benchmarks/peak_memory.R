# Peak memory of adrf() with the current code and with the whole-grid xtx design
# and xtx hat values: gc() "max used" above the session's baseline, four runs of
# each, alternating. Unlike bench's mem_alloc, which totals every allocation,
# this is what R held at once.
source("setup.R")
source("/Users/NoahGreifer/.claude/skills/live-progress/assets/progress.R")

dir.create("results", showWarnings = FALSE)
out_file <- "results/peak_memory.rds"

d <- nhanes3lead
d10 <- d[rep(seq_len(nrow(d)), 10), ]
rownames(d10) <- NULL
f_doc <- Math ~ poly(logBLL, 5) * Male * (Age + Race + PIR + Enough_Food)
fit <- lm(f_doc, d)
fit10 <- lm(f_doc, d10)

peak <- function(v, call) {
  invisible(gc(reset = TRUE))
  base <- sum(gc()[, "used"] * c(56, 8)) / 2^20
  with_variant(v, suppressMessages(eval(call)))
  g <- gc()
  sum(g[, ncol(g)]) - base
}

calls <- list(
  "adrf(), 2,521 units, 51 values" = quote(adrf(fit, treat = "logBLL")),
  "adrf(), 2,521 units, 201 values" = quote(adrf(fit, treat = "logBLL", n = 201)),
  "adrf(), 25,210 units, 51 values" = quote(adrf(fit10, treat = "logBLL"))
)

pr <- prog_init(total = length(calls), title = "xtx in adrftools: peak memory",
                unit = "call", kind = "benchmark",
                root = "/Users/NoahGreifer/Dropbox/Research/R/adrftools/.progress-runs")
on.exit(prog_end(pr, "failed"), add = TRUE)

res <- list()
invisible(prog_lapply(pr, names(calls), function(nm) {
  r <- do.call(rbind, lapply(rep(c("base", "grid+hat"), 4), function(v) {
    data.frame(call = nm, variant = v, peak_MB = peak(v, calls[[nm]]))
  }))
  res[[nm]] <<- r
  saveRDS(list(res = do.call(rbind, res), complete = FALSE, done = length(res),
               total = length(calls)), out_file)
  print(r, digits = 3, row.names = FALSE)
  r
}, label = function(nm) nm))

saveRDS(list(res = do.call(rbind, res), complete = TRUE, done = length(res),
             total = length(calls)), out_file)
on.exit()
prog_end(pr, "done")
