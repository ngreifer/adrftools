## Round 10: the Jost Medium design with a single white horizontal line for the x-axis
## under the curve, at a few heights, weights and lengths. The plot's floor (y = 0 of
## the curve) is at 600; the tops of "tools" are near 618. Writes gallery-axis.html.
## Jost is installed in ~/Library/Fonts.

out_dir <- commandArgs(trailingOnly = TRUE)[1L]

pal <- c(fill = "#5AA3DA", border = "#C4DFF4")

hex_pts <- local({
  a <- (-90 + 60 * 0:5) * pi / 180
  paste(sprintf("%.1f,%.1f", 500 + 438 * cos(a), 500 + 438 * sin(a)), collapse = " ")
})

mu <- function(x) 0.10 + 0.74 / (1 + exp(-7 * (x - 0.42)))
hw <- function(x) 0.075 + 0.45 * (x - 0.45)^2

xs <- seq(0, 1, length.out = 120L)
box <- c(x0 = 90, x1 = 910, y0 = 185, y1 = 600)

sx <- function(x) box[["x0"]] + x * (box[["x1"]] - box[["x0"]])
sy <- function(y) box[["y1"]] - y * (box[["y1"]] - box[["y0"]])

poly_d <- function(x, y) {
  paste0("M", paste(sprintf("%.1f,%.1f", sx(x), sy(y)), collapse = " L"))
}

curve_d <- poly_d(xs, mu(xs))
band_d <- paste0(poly_d(c(xs, rev(xs)), c(mu(xs) + hw(xs), mu(rev(xs)) - hw(rev(xs)))), " Z")

## A horizontal line at height `y`, `width` thick, from `x0` to `x1` (edge to edge of
## the hexagon by default, where the clip trims it).
axis_line <- function(y, width, x0 = 0, x1 = 1000, opacity = 1) {
  sprintf(paste0('<path d="M%s,%s L%s,%s" stroke="#FFFFFF" stroke-width="%s" ',
                 'stroke-opacity="%s" stroke-linecap="round"/>'),
          x0, y, x1, y, width, opacity)
}

variants <- list(
  list("As it is", "", ""),
  list("Floor, edge to edge", "at the plot's floor (600), 8 thick", axis_line(600, 8)),
  list("Floor, same weight as the curve", "at 600, 16 thick, translucent", axis_line(600, 16, opacity = 0.55)),
  list("Floor, inset", "at 600, 8 thick, rounded ends inside the hexagon", axis_line(600, 8, 150, 850)),
  list("Raised", "at 580, 6 thick, edge to edge", axis_line(580, 6)),
  list("Raised, inset to the plot", "at 580, 6 thick, spanning the curve's dose range", axis_line(580, 6, 90, 910))
)

logo_svg <- function(id, layer, px) {
  sprintf(paste0(
    '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1000 1000" width="%d" height="%d">\n',
    '  <defs><clipPath id="hex-%s"><polygon points="%s"/></clipPath></defs>\n',
    '  <polygon points="%s" fill="%s" stroke="%s" stroke-width="100" stroke-linejoin="round"/>\n',
    '  <polygon points="%s" fill="%s" stroke="%s" stroke-width="8" stroke-linejoin="round"/>\n',
    '  <g clip-path="url(#hex-%s)">\n',
    '    <path d="%s" fill="#FFFFFF" fill-opacity="0.42"/>\n',
    '    <path d="%s" fill="none" stroke="#FFFFFF" stroke-width="16"/>\n',
    '    %s\n',
    '  </g>\n',
    '  <text x="500" y="733" text-anchor="middle" fill="#FFFFFF" ',
    'font-family="\'Jost\'" font-weight="500" font-size="164">adrftools</text>\n',
    '</svg>'),
    px, px, id, hex_pts, hex_pts, pal[["border"]], pal[["border"]], hex_pts, pal[["fill"]],
    pal[["fill"]], id, band_d, curve_d, layer)
}

cells <- vapply(seq_along(variants), function(i) {
  v <- variants[[i]]
  sprintf(paste0(
    '<div class="row">\n<figure>%s<figcaption><b>%s</b><br><small>%s</small></figcaption></figure>\n',
    '<div class="small">%s%s</div>\n</div>'),
    logo_svg(paste0("big", i), v[[3L]], 300L), v[[1L]], v[[2L]],
    logo_svg(paste0("mid", i), v[[3L]], 120L), logo_svg(paste0("sm", i), v[[3L]], 60L))
}, character(1L))

html <- paste0(
  '<!DOCTYPE html>\n<html><head><meta charset="utf-8"><title>adrftools logo: x-axis line</title>\n<style>\n',
  'body{font-family:-apple-system,system-ui,sans-serif;margin:24px;color:#222}\n',
  '.grid{display:flex;flex-wrap:wrap;gap:24px 22px}\n',
  '.row{display:flex;flex-direction:column;align-items:center;width:300px}\n',
  '.small{display:flex;align-items:flex-end;gap:20px;margin-top:8px}\n',
  'figure{margin:0;width:300px;text-align:center}\n',
  'figcaption{font-size:14px;line-height:1.35;min-height:58px}\n',
  'small{color:#666}\n',
  '</style></head><body>\n<h2>adrftools: a single x-axis line</h2>\n',
  '<div class="grid">\n', paste(cells, collapse = "\n"), '\n</div>\n</body></html>\n')

writeLines(html, file.path(out_dir, "gallery-axis.html"), sep = "")
