# Prototype displays and tests for a bivariate ADRF, supporting
# _dev/plan-multivariate-treatments.md. The example is the joint effect of
# logBLL and PIR on Math in nhanes3lead (the two are correlated, r = -.37, so
# corners of the rectangular grid have little data).
#
# The package cannot estimate a bivariate ADRF yet, so the surface is computed
# here by hand with the same estimator adrf() uses: g-computation on a tensor
# grid (logBLL varying fastest) with the unconditional variance and the HC2
# adjustment. Every derived display (slices, marginal curves, differences from
# a reference, the interaction component) is a linear map of the grid
# estimates, as the plan proposes, using the package's own interpolation
# weights (get_locpoly_w()) and critical values (.mvt_crit()).
#
# Run from the package root:
#   Rscript _dev/multivariate-viz/prototype.R

main <- function() {
  root <- normalizePath(".")
  pkgload::load_all(root, quiet = TRUE, helpers = FALSE)
  source(path.expand("~/.claude/skills/live-progress/assets/progress.R"))
  library(ggplot2)

  out_dir <- file.path(root, "_dev", "multivariate-viz")

  n1 <- 25L
  n2 <- 25L

  # A tick per row of the grid, plot, the tests, and grid size timed
  pr <- prog_init(total = n2 + 18L, title = "Bivariate ADRF prototypes",
                  unit = "step", kind = "prototype")
  on.exit(prog_end(pr, "failed"), add = TRUE)

  tick <- function(label) {
    prog_tick(pr, label = label)
  }

  save_plot <- function(p, name, width = 7, height = 5) {
    ggsave(file.path(out_dir, name), p, width = width, height = height,
           dpi = 150)
    tick(name)
  }

  d <- adrftools::nhanes3lead

  fit <- lm(Math ~ poly(logBLL, 3) * poly(PIR, 2) * Male + Age + Race +
              Enough_Food + Smoke_in_Home + NICU,
            data = d)

  # Tensor grid over the .025 and .975 quantiles of each treatment
  gA <- seq(quantile(d$logBLL, .025), quantile(d$logBLL, .975), length.out = n1)
  gB <- seq(quantile(d$PIR, .025), quantile(d$PIR, .975), length.out = n2)

  grid <- expand.grid(logBLL = gA, PIR = gB, KEEP.OUT.ATTRS = FALSE)
  G <- nrow(grid)
  N <- nrow(d)

  # Mean model matrix (the gradient) and unit predictions at each grid point
  tt <- delete.response(terms(fit))
  b <- coef(fit)

  M <- matrix(0, nrow = G, ncol = length(b))
  P <- matrix(0, nrow = N, ncol = G)

  t_grid <- system.time({
    for (j in seq_len(n2)) {
      for (i in seq_len(n1)) {
        g <- (j - 1L) * n1 + i
        nd <- d
        nd$logBLL <- gA[i]
        nd$PIR <- gB[j]

        X <- model.matrix(tt, model.frame(tt, nd, xlev = fit$xlevels))

        M[g, ] <- colMeans(X)
        P[, g] <- drop(X %*% b)
      }

      tick(sprintf("grid row PIR = %.2f", gB[j]))
    }
  })

  psi <- colMeans(P)

  # Unconditional variance with HC2, as in .adrf_fit_one()
  h <- hatvalues(fit)
  infl <- (sandwich::estfun(fit) / sqrt(1 - h)) %*% sandwich::bread(fit)

  S <- tcrossprod(infl, M) + sweep(P, 2L, psi)
  V <- crossprod(S) / N^2

  se <- sqrt(diag(V))

  crit <- .mvt_crit(.95, cov2cor(V))

  est_df <- cbind(grid,
                  estimate = psi, se = se,
                  lower = psi - crit * se, upper = psi + crit * se)

  # Support of the joint treatment distribution: a product Gaussian kernel
  # density (MASS::kde2d's bandwidths) and the levels enclosing 50% and 95% of
  # the units (highest density regions)
  hA <- MASS::bandwidth.nrd(d$logBLL) / 4
  hB <- MASS::bandwidth.nrd(d$PIR) / 4

  kde_at <- function(a, bb) {
    vapply(seq_along(a), function(k) {
      mean(dnorm(a[k], d$logBLL, hA) * dnorm(bb[k], d$PIR, hB))
    }, numeric(1L))
  }

  dens_obs <- kde_at(d$logBLL, d$PIR)
  hdr <- quantile(dens_obs, c(.05, .5))

  fine <- expand.grid(logBLL = seq(min(gA), max(gA), length.out = 120),
                      PIR = seq(min(gB), max(gB), length.out = 120),
                      KEEP.OUT.ATTRS = FALSE)
  fine$density <- kde_at(fine$logBLL, fine$PIR)

  est_df$density <- kde_at(est_df$logBLL, est_df$PIR)

  pts <- subset(d, logBLL >= min(gA) & logBLL <= max(gA) &
                  PIR >= min(gB) & PIR <= max(gB))

  support_layer <- geom_contour(data = fine, aes(z = density),
                                breaks = hdr, color = "black",
                                linetype = "22", linewidth = .4)

  base_theme <- theme_bw() +
    theme(plot.title = element_text(hjust = .5),
          plot.subtitle = element_text(hjust = .5))

  # Weights and linear maps -------------------------------------------------
  wA <- get_trapezoidal_w(gA)
  wB <- get_trapezoidal_w(gB)
  # kronecker() of two vectors is a 1-d array, which does not recycle against
  # a matrix
  w_unif <- as.vector(kronecker(wB, wA))

  w_emp <- w_unif * est_df$density
  w_emp <- w_emp / sum(w_emp)

  IA <- diag(n1)
  IB <- diag(n2)

  # The covariance and simultaneous band of a linear map `L` of the grid
  # estimates
  map_est <- function(L) {
    est <- drop(L %*% psi)
    Vl <- L %*% V %*% t(L)
    se_l <- sqrt(pmax(diag(Vl), 0))
    keep <- se_l > 1e-8 * max(se_l)
    cr <- .mvt_crit(.95, cov2cor(Vl[keep, keep]))
    list(est = est, se = se_l, lower = est - cr * se_l,
         upper = est + cr * se_l, vcov = Vl, crit = cr)
  }

  # 1. Heatmap with contours, data, and support ------------------------------
  p1 <- ggplot(est_df, aes(logBLL, PIR)) +
    geom_raster(aes(fill = estimate), interpolate = TRUE) +
    geom_contour(aes(z = estimate), color = "white", linewidth = .3,
                 bins = 12) +
    geom_point(data = pts, size = .3, alpha = .25) +
    support_layer +
    scale_fill_viridis_c(name = "E[Math]") +
    coord_cartesian(expand = FALSE) +
    labs(title = "ADRF surface: heatmap with iso-response contours",
         subtitle = "Points: units; dashed: regions holding 50% and 95% of units") +
    base_theme

  save_plot(p1, "01-heatmap-support.png")

  # 1b. The same, masked outside the support, with the color scale set by the
  # supported region. Two definitions of support: the region holding 95% of
  # units (dashed) and the convex hull of the units within the marginal .025
  # and .975 quantiles (Williams & Crespi's trimmed hull, red)
  in_hull <- pts[grDevices::chull(pts$logBLL, pts$PIR), ]

  est_df$supported <- est_df$density >= hdr[[1L]]

  p1b <- ggplot(est_df, aes(logBLL, PIR)) +
    geom_raster(aes(fill = estimate), interpolate = TRUE) +
    geom_contour(aes(z = estimate), color = "white", linewidth = .3,
                 bins = 12) +
    geom_tile(data = subset(est_df, !supported), fill = "grey85", alpha = .85) +
    geom_polygon(data = in_hull, fill = NA, color = "#E41A1C",
                 linewidth = .5) +
    support_layer +
    scale_fill_viridis_c(name = "E[Math]",
                         limits = range(est_df$estimate[est_df$supported]),
                         oob = scales::squish) +
    coord_cartesian(expand = FALSE) +
    labs(title = "Masked outside the region holding 95% of units",
         subtitle = "Color scale set by the supported region; red: trimmed convex hull") +
    base_theme

  save_plot(p1b, "01b-heatmap-masked.png")

  # 2. Simultaneous band as three panels on one scale ------------------------
  band_long <- rbind(
    transform(est_df, panel = "Lower bound", z = lower),
    transform(est_df, panel = "Estimate", z = estimate),
    transform(est_df, panel = "Upper bound", z = upper)
  )

  band_long$panel <- factor(band_long$panel,
                            levels = c("Lower bound", "Estimate", "Upper bound"))

  p2 <- ggplot(band_long, aes(logBLL, PIR)) +
    geom_raster(aes(fill = z), interpolate = TRUE) +
    geom_contour(aes(z = z), color = "white", linewidth = .25, bins = 12) +
    support_layer +
    facet_wrap(~panel, nrow = 1L) +
    scale_fill_viridis_c(name = "E[Math]") +
    coord_cartesian(expand = FALSE) +
    labs(title = "95% simultaneous band as three surfaces on one color scale") +
    base_theme

  save_plot(p2, "02-band-panels.png", width = 11, height = 4.2)

  # 3. Standard error surface -------------------------------------------------
  p3 <- ggplot(est_df, aes(logBLL, PIR)) +
    geom_raster(aes(fill = se), interpolate = TRUE) +
    geom_point(data = pts, size = .3, alpha = .25) +
    support_layer +
    scale_fill_viridis_c(name = "SE", option = "magma") +
    coord_cartesian(expand = FALSE) +
    labs(title = "Standard error of the ADRF surface",
         subtitle = "Uncertainty grows where the joint distribution is thin") +
    base_theme

  save_plot(p3, "03-se-surface.png")

  # 4. Estimate faded by its uncertainty --------------------------------------
  p4 <- ggplot(est_df, aes(logBLL, PIR)) +
    geom_tile(aes(fill = estimate, alpha = se)) +
    support_layer +
    scale_fill_viridis_c(name = "E[Math]") +
    scale_alpha_continuous(name = "SE", range = c(1, .15)) +
    coord_cartesian(expand = FALSE) +
    labs(title = "Estimate with opacity decreasing in its standard error") +
    base_theme

  save_plot(p4, "04-fade-by-se.png")

  # 5. Difference from a reference point, with significance regions -----------
  ref <- c(logBLL = median(d$logBLL), PIR = median(d$PIR))

  r_w <- kronecker(get_locpoly_w(ref[["PIR"]], gB),
                   get_locpoly_w(ref[["logBLL"]], gA))

  L_ref <- diag(G) - matrix(1, G, 1) %*% r_w
  diff_ref <- map_est(L_ref)

  diff_df <- cbind(grid, estimate = diff_ref$est,
                   lower = diff_ref$lower, upper = diff_ref$upper)

  diff_df$region <- with(diff_df, ifelse(lower > 0, "Higher",
                                         ifelse(upper < 0, "Lower", "Not distinguishable")))

  diff_df$sig <- as.numeric(diff_df$region != "Not distinguishable")

  p5 <- ggplot(diff_df, aes(logBLL, PIR)) +
    geom_raster(aes(fill = estimate), interpolate = TRUE) +
    geom_tile(data = subset(diff_df, sig == 0), fill = "white", alpha = .65) +
    geom_contour(aes(z = sig), breaks = .5, color = "black", linewidth = .5) +
    annotate("point", x = ref[["logBLL"]], y = ref[["PIR"]], shape = 4,
             size = 3, stroke = 1.2) +
    scale_fill_distiller(name = "Difference", palette = "RdBu", direction = 1,
                         limits = c(-1, 1) * max(abs(diff_df$estimate))) +
    coord_cartesian(expand = FALSE) +
    labs(title = "Difference from the ADRF at the medians (x)",
         subtitle = "Washed out where the 95% simultaneous band includes 0") +
    base_theme

  save_plot(p5, "05-difference-significance.png")

  # 6-8. Slices: curves of one treatment at fixed values of the other ---------
  slice_df <- function(at, along) {
    if (along == "logBLL") {
      Ls <- lapply(at, function(v) kronecker(get_locpoly_w(v, gB), IA))
      xs <- gA
    }
    else {
      Ls <- lapply(at, function(v) kronecker(IB, get_locpoly_w(v, gA)))
      xs <- gB
    }

    me <- map_est(do.call("rbind", Ls))

    data.frame(x = rep.int(xs, length(at)),
               at = rep(at, each = length(xs)),
               estimate = me$est, lower = me$lower, upper = me$upper)
  }

  qB <- quantile(d$PIR, c(.1, .25, .5, .75, .9))
  sB <- slice_df(qB, along = "logBLL")

  p6 <- ggplot(sB, aes(x, estimate, group = at)) +
    geom_ribbon(aes(ymin = lower, ymax = upper, fill = at), alpha = .12) +
    geom_line(aes(color = at), linewidth = .8) +
    scale_color_viridis_c(name = "PIR", aesthetics = c("color", "fill"),
                          end = .9) +
    labs(x = "logBLL", y = "E[Math]",
         title = "ADRF of logBLL with PIR set to its 10th-90th percentiles",
         subtitle = "95% simultaneous bands over all five curves") +
    coord_cartesian(expand = FALSE) +
    base_theme

  save_plot(p6, "06-slices-color.png")

  sB$panel <- factor(sprintf("PIR = %.2f", sB$at),
                     levels = sprintf("PIR = %.2f", qB))

  p7 <- ggplot(sB, aes(x, estimate)) +
    geom_line(data = transform(sB, panel = NULL), aes(group = at),
              color = "grey75", linewidth = .4) +
    geom_ribbon(aes(ymin = lower, ymax = upper), alpha = .2, fill = "#E41A1C") +
    geom_line(color = "#E41A1C", linewidth = .8) +
    facet_wrap(~panel, nrow = 1L) +
    labs(x = "logBLL", y = "E[Math]",
         title = "Small multiples of the same slices (grey: the other slices)") +
    coord_cartesian(expand = FALSE) +
    base_theme

  save_plot(p7, "07-slices-facets.png", width = 11, height = 3.8)

  qA <- quantile(d$logBLL, c(.1, .25, .5, .75, .9))
  sA <- slice_df(qA, along = "PIR")

  p8 <- ggplot(sA, aes(x, estimate, group = at)) +
    geom_ribbon(aes(ymin = lower, ymax = upper, fill = at), alpha = .12) +
    geom_line(aes(color = at), linewidth = .8) +
    scale_color_viridis_c(name = "logBLL", option = "plasma",
                          aesthetics = c("color", "fill"), end = .9) +
    labs(x = "PIR", y = "E[Math]",
         title = "ADRF of PIR with logBLL set to its 10th-90th percentiles") +
    coord_cartesian(expand = FALSE) +
    base_theme

  save_plot(p8, "08-slices-transposed.png")

  # 9. Marginal curves of logBLL ------------------------------------------------
  densB <- vapply(gB, function(v) mean(dnorm(v, d$PIR, MASS::bandwidth.nrd(d$PIR) / 4)),
                  numeric(1L))
  wB_emp <- wB * densB / sum(wB * densB)

  m_unif <- map_est(kronecker(matrix(wB, 1L), IA))
  m_emp <- map_est(kronecker(matrix(wB_emp, 1L), IA))

  # The univariate ADRF from the package, with PIR at its observed values
  a1 <- adrf(fit, treat = "logBLL", range = range(gA), n = n1)
  a1_df <- as.data.frame(a1)

  marg_df <- rbind(
    data.frame(x = gA, estimate = m_unif$est, lower = m_unif$lower,
               upper = m_unif$upper,
               curve = "Averaged over PIR, uniform on its range"),
    data.frame(x = gA, estimate = m_emp$est, lower = m_emp$lower,
               upper = m_emp$upper,
               curve = "Averaged over PIR, its marginal density"),
    data.frame(x = a1_df$logBLL, estimate = a1_df$estimate,
               lower = a1_df$conf.low, upper = a1_df$conf.high,
               curve = "adrf(treat = \"logBLL\"): PIR at observed values")
  )

  p9 <- ggplot(marg_df, aes(x, estimate, color = curve, fill = curve)) +
    geom_ribbon(aes(ymin = lower, ymax = upper), alpha = .12, color = NA) +
    geom_line(linewidth = .8) +
    scale_color_brewer(palette = "Set1", aesthetics = c("color", "fill"),
                       name = NULL) +
    labs(x = "logBLL", y = "E[Math]",
         title = "Three 'marginal' ADRFs of logBLL") +
    coord_cartesian(expand = FALSE) +
    base_theme +
    theme(legend.position = "bottom", legend.direction = "vertical")

  save_plot(p9, "09-marginal-curves.png", height = 5.5)

  # 10. Interaction component of the functional ANOVA decomposition -----------
  JA <- matrix(1, n1, 1) %*% matrix(wA, 1)
  JB <- matrix(1, n2, 1) %*% matrix(wB, 1)

  L_int <- kronecker(IB - JB, IA - JA)
  int_c <- map_est(L_int)

  int_df <- cbind(grid, estimate = int_c$est, lower = int_c$lower,
                  upper = int_c$upper)
  int_df$sig <- as.numeric(int_df$lower > 0 | int_df$upper < 0)

  # Tests ------------------------------------------------------------------
  # The omnibus statistic of summary.effect_curve(): sum(w * r^2) for the
  # residual r = L psi, with the weighted chi-squared reference distribution
  omnibus <- function(L, w) {
    r <- drop(L %*% psi)
    Vr <- L %*% V %*% t(L)
    sw <- sqrt(w)
    ev <- eigen(Vr * tcrossprod(sw), symmetric = TRUE, only.values = TRUE)$values
    .omnibus_p_value(sum(w * r^2), ev, scale = max(ev), method = "imhof")
  }

  # Projection residual (I - H) for a weighted least squares fit of the grid
  # estimates on `X` with weights `w`
  proj_resid <- function(X, w) {
    XtW <- t(X * w)
    diag(G) - X %*% MASS::ginv(XtW %*% X) %*% XtW
  }

  fA <- factor(grid$logBLL)
  fB <- factor(grid$PIR)

  X_add <- model.matrix(~ fA + fB)
  X_bilin <- model.matrix(~ logBLL * PIR, data = grid)

  t_tests <- system.time({
    tests <- data.frame(
      hypothesis = c(
        "Flat: no effect of either treatment",
        "No effect of logBLL at any PIR (surface depends on PIR only)",
        "No effect of PIR at any logBLL (surface depends on logBLL only)",
        "Additive: no interaction (nonparametric)",
        "Additive: no interaction, weighted by the joint density",
        "Bilinear: surface = a + b logBLL + c PIR + d logBLL PIR",
        "Marginal curve of logBLL (uniform over PIR) is flat"
      ),
      p.value = c(
        omnibus(proj_resid(matrix(1, G, 1), w_unif), w_unif),
        omnibus(kronecker(IB, IA - JA), w_unif),
        omnibus(kronecker(IB - JB, IA), w_unif),
        omnibus(L_int, w_unif),
        omnibus(proj_resid(X_add, w_emp), w_emp),
        omnibus(proj_resid(X_bilin, w_unif), w_unif),
        omnibus((IA - JA) %*% kronecker(matrix(wB, 1L), IA), wA)
      )
    )
  })

  tick("tests")

  p_add <- tests$p.value[4L]

  p10 <- ggplot(int_df, aes(logBLL, PIR)) +
    geom_raster(aes(fill = estimate), interpolate = TRUE) +
    geom_tile(data = subset(int_df, sig == 0), fill = "white", alpha = .65) +
    support_layer +
    scale_fill_distiller(name = "Interaction", palette = "PuOr", direction = 1,
                         limits = c(-1, 1) * max(abs(int_df$estimate))) +
    coord_cartesian(expand = FALSE) +
    labs(title = "Interaction component: surface minus its additive projection",
         subtitle = sprintf("Nonparametric additivity test p = %s; washed out where the band includes 0",
                            format.pval(p_add, digits = 3))) +
    base_theme

  save_plot(p10, "10-interaction-component.png")

  # 11. Confidence sets for a level set (CoPE-style) ---------------------------
  c0 <- 9

  cope <- transform(est_df,
                    region = ifelse(lower > c0, "Above 9 (band excludes 9)",
                                    ifelse(upper < c0, "Below 9 (band excludes 9)",
                                           "Undetermined")))

  p11 <- ggplot(cope, aes(logBLL, PIR)) +
    geom_tile(aes(fill = region)) +
    geom_contour(aes(z = estimate), breaks = c0, color = "black",
                 linewidth = .8) +
    geom_contour(aes(z = lower), breaks = c0, color = "black",
                 linewidth = .4, linetype = "22") +
    geom_contour(aes(z = upper), breaks = c0, color = "black",
                 linewidth = .4, linetype = "22") +
    scale_fill_manual(name = NULL,
                      values = c("#9ECAE1", "#FCBBA1", "grey92")) +
    coord_cartesian(expand = FALSE) +
    labs(title = "Where is E[Math] above or below 9?",
         subtitle = "Solid: estimated contour; dashed: contours of the band's limits") +
    base_theme +
    theme(legend.position = "bottom")

  save_plot(p11, "11-level-set-confidence.png", height = 5.5)

  # 12. Static 3D surface --------------------------------------------------------
  zmat <- matrix(psi, n1, n2)
  zlo <- matrix(est_df$lower, n1, n2)
  zhi <- matrix(est_df$upper, n1, n2)
  zlim <- range(zlo, zhi)

  png(file.path(out_dir, "12-surface-3d-static.png"), width = 7, height = 5.5,
      units = "in", res = 150)

  facet_col <- function(z) {
    zf <- (z[-1, -1] + z[-1, -n2] + z[-n1, -1] + z[-n1, -n2]) / 4
    pal <- hcl.colors(100, "viridis")
    pal[cut(zf, breaks = seq(zlim[1], zlim[2], length.out = 101),
            include.lowest = TRUE)]
  }

  for (k in 1:3) {
    z <- list(zlo, zmat, zhi)[[k]]

    persp(gA, gB, z, zlim = zlim, theta = -40, phi = 22, expand = .7,
          col = if (k == 2L) facet_col(zmat) else NA,
          border = if (k == 2L) "grey30" else adjustcolor("grey40", .35),
          lwd = if (k == 2L) .3 else .4,
          xlab = "logBLL", ylab = "PIR", zlab = "E[Math]",
          ticktype = "detailed", cex.axis = .6, cex.lab = .8,
          box = k == 1L, axes = k == 1L)

    if (k < 3L) {
      par(new = TRUE)
    }
  }

  title("Static 3D: estimate with wireframes of the band's limits", cex.main = .9)

  dev.off()

  tick("12-surface-3d-static.png")

  # 13. Interactive 3D surface (plotly) ----------------------------------------
  p13 <- plotly::plot_ly(x = gA, y = gB) |>
    plotly::add_surface(z = t(zmat), colorscale = "Viridis",
                        colorbar = list(title = "E[Math]")) |>
    plotly::add_surface(z = t(zlo), opacity = .35, showscale = FALSE,
                        colorscale = list(c(0, 1), c("grey", "grey"))) |>
    plotly::add_surface(z = t(zhi), opacity = .35, showscale = FALSE,
                        colorscale = list(c(0, 1), c("grey", "grey"))) |>
    plotly::layout(scene = list(xaxis = list(title = "logBLL"),
                                yaxis = list(title = "PIR"),
                                zaxis = list(title = "E[Math]")))

  htmlwidgets::saveWidget(p13, file.path(out_dir, "13-surface-3d.html"),
                          selfcontained = TRUE, title = "Bivariate ADRF")

  unlink(file.path(out_dir, "13-surface-3d_files"), recursive = TRUE)

  tick("13-surface-3d.html")

  # Cost of the package's estimation at 2D-sized grids --------------------------
  # adrf() with one treatment and n grid points costs about what a bivariate
  # grid of n points would, since the work scales with the number of grid
  # points times the number of units
  timing <- do.call("rbind", lapply(c(51L, 441L, 961L), function(k) {
    t_fit <- system.time(ak <- adrf(fit, treat = "logBLL", n = k))[["elapsed"]]
    t_sum <- system.time(summary(ak))[["elapsed"]]
    t_plot <- system.time(print(plot(ak)))[["elapsed"]]

    tick(sprintf("timing n = %d", k))

    data.frame(grid_points = k, adrf_sec = t_fit, summary_sec = t_sum,
               plot_sec = t_plot,
               object_mb = as.numeric(utils::object.size(ak)) / 2^20)
  }))

  sink(file.path(out_dir, "results.txt"))
  cat("Bivariate ADRF prototype: Math on logBLL x PIR, nhanes3lead\n")
  cat(sprintf("Grid: %d x %d = %d points; N = %d; %d coefficients\n",
              n1, n2, G, N, length(b)))
  cat(sprintf("Hand computation of the grid (model matrices): %.1f s\n",
              t_grid[["elapsed"]]))
  cat(sprintf("Simultaneous critical value for the surface: %.3f (pointwise 1.960)\n",
              crit))
  cat(sprintf("Rank of the surface covariance (eigenvalues > 1e-8 of max): %d\n",
              sum(eigen(V, symmetric = TRUE, only.values = TRUE)$values >
                    1e-8 * max(diag(V)))))
  cat(sprintf("All seven tests: %.2f s\n\n", t_tests[["elapsed"]]))
  cat("Omnibus tests (uniform trapezoidal weights unless stated):\n")
  print(transform(tests, p.value = format.pval(p.value, digits = 3)),
        right = FALSE, row.names = FALSE)
  cat("\nCost of adrf() with one treatment at 2D-sized grids (unconditional variance):\n")
  print(round(timing, 2), row.names = FALSE)
  sink()

  on.exit()
  prog_end(pr, "done")
}

main()
