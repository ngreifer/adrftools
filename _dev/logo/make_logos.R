## Draft hex logos for adrftools, matching the geometry of the other package logos:
## 1000 x 1000 canvas, pointy-top regular hexagon (circumradius 438) with a 50px
## rounded border in a pale tint of the fill, white name and graphic.

out_dir <- commandArgs(trailingOnly = TRUE)[1L]

palettes <- list(
  light = c(fill = "#9DCFF2", border = "#DAEEFB"),
  soft  = c(fill = "#7DB8E6", border = "#D0E6F7"),
  deep  = c(fill = "#5AA3DA", border = "#C4DFF4")
)

hex_pts <- local({
  a <- (-90 + 60 * 0:5) * pi / 180
  paste(sprintf("%.1f,%.1f", 500 + 438 * cos(a), 500 + 438 * sin(a)), collapse = " ")
})

## The ADRF: a rising, saturating curve whose bands widen toward the extremes of the
## dose distribution, where data are sparse.
mu <- function(x) 0.10 + 0.74 / (1 + exp(-7 * (x - 0.42)))
hw <- function(x) 0.05 + 0.34 * (x - 0.45)^2

xs <- seq(0, 1, length.out = 120L)

to_svg <- function(x, y, box) {
  cbind(box[["x0"]] + x * (box[["x1"]] - box[["x0"]]),
        box[["y1"]] - y * (box[["y1"]] - box[["y0"]]))
}

poly_d <- function(m) {
  paste0("M", paste(sprintf("%.1f,%.1f", m[, 1L], m[, 2L]), collapse = " L"))
}

curve_d <- function(box) {
  poly_d(to_svg(xs, mu(xs), box))
}

band_d <- function(box, mult = 1) {
  up <- to_svg(xs, mu(xs) + mult * hw(xs), box)
  lo <- to_svg(rev(xs), mu(rev(xs)) - mult * hw(rev(xs)), box)
  paste0(poly_d(rbind(up, lo)), " Z")
}

bound_d <- function(box, mult, side) {
  poly_d(to_svg(xs, mu(xs) + side * mult * hw(xs), box))
}

svg_open <- function(pal) {
  sprintf(paste0(
    '<svg xmlns="http://www.w3.org/2000/svg" width="1000" height="1000" viewBox="0 0 1000 1000">\n',
    '  <defs><clipPath id="hex"><polygon points="%s"/></clipPath></defs>\n',
    '  <polygon points="%s" fill="%s" stroke="%s" stroke-width="100" stroke-linejoin="round"/>\n',
    '  <polygon points="%s" fill="%s" stroke="%s" stroke-width="8" stroke-linejoin="round"/>\n'),
    hex_pts, hex_pts, pal[["border"]], pal[["border"]], hex_pts, pal[["fill"]], pal[["fill"]])
}

name_text <- function(y, size, family, weight, spacing = 0) {
  sprintf(paste0('  <text x="500" y="%d" text-anchor="middle" fill="#FFFFFF" ',
                 'font-family="%s" font-weight="%s" font-size="%d" letter-spacing="%s">adrftools</text>\n'),
          y, family, weight, size, spacing)
}

## 1. Banner: the bands run edge to edge, as in simultaneous
v_banner <- function(pal) {
  box <- c(x0 = 100, x1 = 900, y0 = 400, y1 = 790)
  paste0(
    svg_open(pal),
    name_text(290, 124, "Futura, 'Futura PT', 'Century Gothic', sans-serif", "bold"),
    '  <g clip-path="url(#hex)">\n',
    sprintf('    <path d="%s" fill="#FFFFFF" fill-opacity="0.35"/>\n', band_d(box, 1.45)),
    sprintf('    <path d="%s" fill="#FFFFFF" fill-opacity="0.55"/>\n', band_d(box, 1)),
    sprintf('    <path d="%s" fill="none" stroke="#FFFFFF" stroke-width="16"/>\n', curve_d(box)),
    '  </g>\n</svg>\n')
}

## 2. Plot: axes, band, and a rug of doses, with a monospace name like cobalt/WeightIt
v_plot <- function(pal) {
  box <- c(x0 = 285, x1 = 745, y0 = 420, y1 = 745)
  set.seed(19)
  rug <- sort(c(stats::rbeta(26, 2.6, 2.6)))
  rug_x <- box[["x0"]] + rug * (box[["x1"]] - box[["x0"]])
  paste0(
    svg_open(pal),
    name_text(330, 132, "'Fira Code', 'Fira Mono', 'Droid Sans Mono', monospace", "500"),
    sprintf('  <path d="%s" fill="#FFFFFF" fill-opacity="0.50"/>\n', band_d(box, 1.3)),
    sprintf('  <path d="%s" fill="none" stroke="#FFFFFF" stroke-width="13" stroke-linecap="round"/>\n',
            curve_d(box)),
    sprintf('  <path d="M255,405 L255,775 L775,775" fill="none" stroke="#FFFFFF" stroke-width="10" stroke-linecap="round" stroke-linejoin="round"/>\n'),
    paste(sprintf('  <line x1="%.1f" y1="790" x2="%.1f" y2="815" stroke="#FFFFFF" stroke-width="5" stroke-linecap="round"/>\n',
                  rug_x, rug_x), collapse = ""),
    '</svg>\n')
}

## 3. Graphic above, name below
v_stacked <- function(pal) {
  box <- c(x0 = 200, x1 = 800, y0 = 230, y1 = 560)
  paste0(
    svg_open(pal),
    sprintf('  <path d="%s" fill="#FFFFFF" fill-opacity="0.35"/>\n', band_d(box, 1.45)),
    sprintf('  <path d="%s" fill="#FFFFFF" fill-opacity="0.55"/>\n', band_d(box, 1)),
    sprintf('  <path d="%s" fill="none" stroke="#FFFFFF" stroke-width="15" stroke-linecap="round"/>\n',
            curve_d(box)),
    name_text(735, 132, "'Avenir Next', Avenir, 'Nunito Sans', sans-serif", "800"),
    '</svg>\n')
}

## 4. Line art: curve plus band limits as strokes, like optweight and WeightIt
v_lines <- function(pal) {
  box <- c(x0 = 230, x1 = 770, y0 = 420, y1 = 770)
  line <- '  <path d="%s" fill="none" stroke="#FFFFFF" stroke-width="%s" stroke-linecap="round" %s/>\n'
  paste0(
    svg_open(pal),
    name_text(300, 124, "Futura, 'Futura PT', 'Century Gothic', sans-serif", "bold"),
    sprintf(line, bound_d(box, 1.45, 1), 9, 'stroke-dasharray="0.1 20"'),
    sprintf(line, bound_d(box, 1.45, -1), 9, 'stroke-dasharray="0.1 20"'),
    sprintf(line, bound_d(box, 1, 1), 7, ""),
    sprintf(line, bound_d(box, 1, -1), 7, ""),
    sprintf(line, curve_d(box), 16, ""),
    '</svg>\n')
}

designs <- list(banner = v_banner, plot = v_plot, stacked = v_stacked, lines = v_lines)

for (d in names(designs)) {
  for (p in names(palettes)) {
    writeLines(designs[[d]](palettes[[p]]),
               file.path(out_dir, sprintf("adrftools-%s-%s.svg", d, p)), sep = "")
  }
}
