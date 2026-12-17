## Round 9: the chosen Jost Medium design leaves a gap under the right half of the
## curve, between the band (lower edge near y = 330) and the tops of "tools" (near
## y = 618). These are wordless ways to fill it, each drawn from what an ADRF plot can
## show: the observed data, the distribution of the treatment, the curve's slope, or
## the axes. Writes gallery-fill.html. Jost is installed in ~/Library/Fonts.

out_dir <- commandArgs(trailingOnly = TRUE)[1L]

pal <- c(fill = "#5AA3DA", border = "#C4DFF4")

hex_pts <- local({
  a <- (-90 + 60 * 0:5) * pi / 180
  paste(sprintf("%.1f,%.1f", 500 + 438 * cos(a), 500 + 438 * sin(a)), collapse = " ")
})

mu <- function(x) 0.10 + 0.74 / (1 + exp(-7 * (x - 0.42)))
hw <- function(x) 0.075 + 0.45 * (x - 0.45)^2
dmu <- function(x) {
  e <- exp(-7 * (x - 0.42))
  0.74 * 7 * e / (1 + e)^2
}

xs <- seq(0, 1, length.out = 120L)
box <- c(x0 = 90, x1 = 910, y0 = 185, y1 = 600)

sx <- function(x) box[["x0"]] + x * (box[["x1"]] - box[["x0"]])
sy <- function(y) box[["y1"]] - y * (box[["y1"]] - box[["y0"]])

poly_d <- function(x, y) {
  paste0("M", paste(sprintf("%.1f,%.1f", sx(x), sy(y)), collapse = " L"))
}

curve_d <- poly_d(xs, mu(xs))
band_d <- paste0(poly_d(c(xs, rev(xs)), c(mu(xs) + hw(xs), mu(rev(xs)) - hw(rev(xs)))), " Z")

## The treatment's distribution: a smooth, slightly right-leaning hump, which sits in
## the gap under the right half of the curve.
dens <- function(x) 0.6 * dnorm(x, 0.58, 0.2) + 0.4 * dnorm(x, 0.8, 0.13)
dens_h <- function(x) 0.36 * dens(x) / max(dens(xs))

set.seed(19)
n <- 260L
tx <- ifelse(runif(n) < 0.6, rnorm(n, 0.58, 0.2), rnorm(n, 0.8, 0.13))
tx <- tx[tx > 0.02 & tx < 0.98]

## Layers. Each is drawn inside the hexagon clip, under the band and curve.
layers <- list()

layers$none <- list("As it is", "", "")

layers$rug <- list(
  "Rug", "a tick for each unit's treatment value, along the bottom of the plot",
  paste(sprintf('<path d="M%.1f,562 L%.1f,586"/>', sx(tx[1:40]), sx(tx[1:40])), collapse = "") |>
    sprintf(fmt = '<g stroke="#FFFFFF" stroke-opacity="0.6" stroke-width="4">%s</g>')
)

layers$density <- list(
  "Treatment density", "the distribution of the treatment, as a soft hill",
  sprintf('<path d="%s Z" fill="#FFFFFF" fill-opacity="0.22"/>',
          poly_d(c(0, xs, 1), c(0, dens_h(xs), 0)))
)

layers$points <- local({
  px <- runif(60L, 0.03, 0.97)
  py <- mu(px) + rnorm(length(px), 0, 0.2)
  keep <- py > 0.03 & py < 1.02
  list("Data points", "observed outcomes scattered around the curve",
       sprintf('<g fill="#FFFFFF" fill-opacity="0.5">%s</g>',
               paste(sprintf('<circle cx="%.1f" cy="%.1f" r="11"/>', sx(px[keep]), sy(py[keep])),
                     collapse = "")))
})

layers$slope <- list(
  "Slope curve", "the derivative of the ADRF, dashed, the other curve adrftools estimates",
  sprintf(paste0('<path d="%s" fill="none" stroke="#FFFFFF" stroke-opacity="0.75" stroke-width="7" ',
                 'stroke-dasharray="16 13" stroke-linecap="round"/>'),
          poly_d(xs, 0.36 * dmu(xs) / max(dmu(xs))))
)

layers$axis <- local({
  ticks <- seq(0.1, 0.9, by = 0.2)
  list("Axes", "a dose axis with ticks along the bottom and a reference line",
       sprintf(paste0('<g stroke="#FFFFFF" stroke-opacity="0.65" stroke-width="5" stroke-linecap="round">',
                      '<path d="M%.1f,600 L%.1f,600"/>%s</g>',
                      '<path d="M90,%.1f L910,%.1f" stroke="#FFFFFF" stroke-opacity="0.5" stroke-width="5" ',
                      'stroke-dasharray="14 14"/>'),
               sx(0.06), sx(0.97),
               paste(sprintf('<path d="M%.1f,600 L%.1f,578"/>', sx(ticks), sx(ticks)), collapse = ""),
               sy(mu(0.42)), sy(mu(0.42))))
})

layers$rugdens <- list(
  "Density and rug", "the hill and the ticks together",
  paste0(layers$density[[3L]],
         gsub('stroke-opacity="0.6"', 'stroke-opacity="0.55"', layers$rug[[3L]], fixed = TRUE))
)

logo_svg <- function(id, layer, px) {
  sprintf(paste0(
    '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1000 1000" width="%d" height="%d">\n',
    '  <defs><clipPath id="hex-%s"><polygon points="%s"/></clipPath></defs>\n',
    '  <polygon points="%s" fill="%s" stroke="%s" stroke-width="100" stroke-linejoin="round"/>\n',
    '  <polygon points="%s" fill="%s" stroke="%s" stroke-width="8" stroke-linejoin="round"/>\n',
    '  <g clip-path="url(#hex-%s)">\n',
    '    %s\n',
    '    <path d="%s" fill="#FFFFFF" fill-opacity="0.42"/>\n',
    '    <path d="%s" fill="none" stroke="#FFFFFF" stroke-width="16"/>\n',
    '  </g>\n',
    '  <text x="500" y="733" text-anchor="middle" fill="#FFFFFF" ',
    'font-family="\'Jost\'" font-weight="500" font-size="164">adrftools</text>\n',
    '</svg>'),
    px, px, id, hex_pts, hex_pts, pal[["border"]], pal[["border"]], hex_pts, pal[["fill"]],
    pal[["fill"]], id, layer, band_d, curve_d)
}

cells <- vapply(names(layers), function(nm) {
  l <- layers[[nm]]
  sprintf(paste0(
    '<div class="row">\n<figure>%s<figcaption><b>%s</b><br><small>%s</small></figcaption></figure>\n',
    '<div class="small">%s%s</div>\n</div>'),
    logo_svg(paste0(nm, "-big"), l[[3L]], 300L), l[[1L]], l[[2L]],
    logo_svg(paste0(nm, "-mid"), l[[3L]], 120L), logo_svg(paste0(nm, "-sm"), l[[3L]], 60L))
}, character(1L))

html <- paste0(
  '<!DOCTYPE html>\n<html><head><meta charset="utf-8"><title>adrftools logo: filling the gap</title>\n<style>\n',
  'body{font-family:-apple-system,system-ui,sans-serif;margin:24px;color:#222}\n',
  '.grid{display:flex;flex-wrap:wrap;gap:24px 22px}\n',
  '.row{display:flex;flex-direction:column;align-items:center;width:300px}\n',
  '.small{display:flex;align-items:flex-end;gap:20px;margin-top:8px}\n',
  'figure{margin:0;width:300px;text-align:center}\n',
  'figcaption{font-size:14px;line-height:1.35;min-height:58px}\n',
  'small{color:#666}\n',
  '</style></head><body>\n<h2>adrftools: filling the space under the curve</h2>\n',
  '<div class="grid">\n', paste(cells, collapse = "\n"), '\n</div>\n</body></html>\n')

writeLines(html, file.path(out_dir, "gallery-fill.html"), sep = "")
