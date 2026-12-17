## Round 4: the two-line layout mirrored. The curve falls from the upper left to the
## lower right, and "adrf" over "tools" is left-justified in the space under it on
## the left. Futura only, at every weight installed, plus synthetic in-between
## weights made by stroking the letters in their own color. Writes gallery-flip.html.

out_dir <- commandArgs(trailingOnly = TRUE)[1L]

pal <- c(fill = "#5AA3DA", border = "#C4DFF4")

hex_pts <- local({
  a <- (-90 + 60 * 0:5) * pi / 180
  paste(sprintf("%.1f,%.1f", 500 + 438 * cos(a), 500 + 438 * sin(a)), collapse = " ")
})

mu <- function(x) 0.10 + 0.74 / (1 + exp(-7 * (x - 0.42)))
hw <- function(x) 0.075 + 0.45 * (x - 0.45)^2

xs <- seq(0, 1, length.out = 120L)

## Same box as the right-justified version, mirrored left to right, so the curve now
## falls from the upper left.
box <- c(x0 = 910, x1 = 90, y0 = 195, y1 = 750)

to_svg <- function(x, y) {
  cbind(box[["x0"]] + x * (box[["x1"]] - box[["x0"]]),
        box[["y1"]] - y * (box[["y1"]] - box[["y0"]]))
}

poly_d <- function(m) {
  paste0("M", paste(sprintf("%.1f,%.1f", m[, 1L], m[, 2L]), collapse = " L"))
}

curve_d <- poly_d(to_svg(xs, mu(xs)))
band_d <- paste0(poly_d(rbind(to_svg(xs, mu(xs) + hw(xs)),
                              to_svg(rev(xs), mu(rev(xs)) - hw(rev(xs))))), " Z")

## `stretch` picks Futura's condensed cut; `stroke` thickens the letters by that many
## units on each side, for weights between and beyond the two Futura ships with.
logo_svg <- function(id, weight, stretch = "normal", stroke = 0) {
  stroke_attr <- if (stroke > 0) {
    sprintf(' stroke="#FFFFFF" stroke-width="%s" stroke-linejoin="round"', 2 * stroke)
  }
  else {
    ""
  }
  sprintf(paste0(
    '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1000 1000" width="300" height="300">\n',
    '  <defs><clipPath id="hex-%s"><polygon points="%s"/></clipPath></defs>\n',
    '  <polygon points="%s" fill="%s" stroke="%s" stroke-width="100" stroke-linejoin="round"/>\n',
    '  <polygon points="%s" fill="%s" stroke="%s" stroke-width="8" stroke-linejoin="round"/>\n',
    '  <g clip-path="url(#hex-%s)">\n',
    '    <path d="%s" fill="#FFFFFF" fill-opacity="0.42"/>\n',
    '    <path d="%s" fill="none" stroke="#FFFFFF" stroke-width="16"/>\n',
    '  </g>\n',
    '  <g class="two" fill="#FFFFFF" font-family="Futura" font-weight="%s" font-stretch="%s"%s ',
    'font-size="120" text-anchor="start">\n',
    '    <text class="l1" x="178" y="580">adrf</text>\n',
    '    <text class="l2" x="178" y="700">tools</text>\n',
    '  </g>\n</svg>'),
    id, hex_pts, hex_pts, pal[["border"]], pal[["border"]], hex_pts, pal[["fill"]], pal[["fill"]],
    id, band_d, curve_d, weight, stretch, stroke_attr)
}

variants <- list(
  list("medium", "Futura Medium", "installed", 500, "normal", 0),
  list("medium-plus", "Futura Medium, thickened", "synthetic, between Medium and Bold", 500, "normal", 3),
  list("bold", "Futura Bold", "installed", 700, "normal", 0),
  list("bold-plus", "Futura Bold, thickened", "synthetic, heavier than Bold", 700, "normal", 3),
  list("cond-medium", "Futura Condensed Medium", "installed", 500, "condensed", 0),
  list("cond-xbold", "Futura Condensed ExtraBold", "installed", 800, "condensed", 0)
)

figs <- vapply(variants, function(v) {
  sprintf('<figure>%s<figcaption><b>%s</b><br><small>%s</small><br><small class="size"></small></figcaption></figure>',
          logo_svg(v[[1L]], v[[4L]], v[[5L]], v[[6L]]), v[[2L]], v[[3L]])
}, character(1L))

html <- paste0(
  '<!DOCTYPE html>\n<html><head><meta charset="utf-8"><title>adrftools logo: Futura weights</title>\n<style>\n',
  'body{font-family:-apple-system,system-ui,sans-serif;margin:24px;color:#222}\n',
  '.grid{display:flex;flex-wrap:wrap;gap:8px 18px}\n',
  'figure{margin:0;width:300px;text-align:center}\n',
  'figcaption{font-size:14px;line-height:1.35;min-height:58px}\n',
  'small{color:#666}\n',
  '</style></head><body>\n<h2>adrftools: mirrored layout, Futura weights</h2>\n',
  '<div class="grid">\n', paste(figs, collapse = "\n"), '\n</div>\n',
  '<script>\n',
  '// Both lines share one size, fitted so "tools" is the same width in every weight, but\n',
  '// capped so the narrow condensed cut is not blown up past the height of the others.\n',
  'const TOOLS_WIDTH = 310, LINE_HEIGHT = 0.88, BASELINE = 712;\n',
  'document.fonts.ready.then(() => {\n',
  '  for (const g of document.querySelectorAll("g.two")) {\n',
  '    const s = Math.min(150, 120 * TOOLS_WIDTH / g.querySelector(".l2").getBBox().width);\n',
  '    g.setAttribute("font-size", s.toFixed(0));\n',
  '    g.querySelector(".l2").setAttribute("y", BASELINE);\n',
  '    g.querySelector(".l1").setAttribute("y", (BASELINE - LINE_HEIGHT * s).toFixed(0));\n',
  '    g.closest("figure").querySelector(".size").textContent = "font-size " + s.toFixed(0);\n',
  '  }\n',
  '});\n</script>\n</body></html>\n')

writeLines(html, file.path(out_dir, "gallery-flip.html"), sep = "")
