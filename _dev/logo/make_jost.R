## Round 6: the one-line layout from round 5 (name raised 12 units and fitted to 630
## units), with the name in Jost, a free Futura-style family whose variable font has
## true weights from 100 to 900. Lighter weights than Futura Medium are shown, to open
## the "s" and the gap between the bowl and stem of the "a", with Futura Medium first
## for comparison. Each is also drawn at the sizes the logo is seen at on a pkgdown
## site and a README. Writes gallery-jost.html; Jost is installed in ~/Library/Fonts.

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

logo_svg <- function(id, family, weight, px) {
  sprintf(paste0(
    '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1000 1000" width="%d" height="%d">\n',
    '  <defs><clipPath id="hex-%s"><polygon points="%s"/></clipPath></defs>\n',
    '  <polygon points="%s" fill="%s" stroke="%s" stroke-width="100" stroke-linejoin="round"/>\n',
    '  <polygon points="%s" fill="%s" stroke="%s" stroke-width="8" stroke-linejoin="round"/>\n',
    '  <g clip-path="url(#hex-%s)">\n',
    '    <path d="%s" fill="#FFFFFF" fill-opacity="0.42"/>\n',
    '    <path d="%s" fill="none" stroke="#FFFFFF" stroke-width="16"/>\n',
    '  </g>\n',
    '  <text class="name" x="500" y="733" text-anchor="middle" fill="#FFFFFF" ',
    'font-family="%s" font-weight="%s" font-size="120">adrftools</text>\n',
    '</svg>'),
    px, px, id, hex_pts, hex_pts, pal[["border"]], pal[["border"]], hex_pts, pal[["fill"]],
    pal[["fill"]], id, band_d, curve_d, family, weight)
}

variants <- list(
  list("Futura", 500, "Futura Medium", "for comparison"),
  list("'Jost'", 500, "Jost Medium", "500"),
  list("'Jost'", 450, "Jost, between Regular and Medium", "450"),
  list("'Jost'", 400, "Jost Regular", "400"),
  list("'Jost'", 350, "Jost, between Light and Regular", "350")
)

rows <- vapply(seq_along(variants), function(i) {
  v <- variants[[i]]
  sprintf(paste0(
    '<div class="row">\n<figure>%s<figcaption><b>%s</b><br><small>%s</small><br>',
    '<small class="size"></small></figcaption></figure>\n',
    '<div class="small">%s%s</div>\n</div>'),
    logo_svg(paste0("big", i), v[[1L]], v[[2L]], 300L), v[[3L]], v[[4L]],
    logo_svg(paste0("mid", i), v[[1L]], v[[2L]], 120L),
    logo_svg(paste0("sm", i), v[[1L]], v[[2L]], 60L))
}, character(1L))

html <- paste0(
  '<!DOCTYPE html>\n<html><head><meta charset="utf-8"><title>adrftools logo: Jost</title>\n<style>\n',
  'body{font-family:-apple-system,system-ui,sans-serif;margin:24px;color:#222}\n',
  '.grid{display:flex;flex-wrap:wrap;gap:24px 22px}\n',
  '.row{display:flex;flex-direction:column;align-items:center;width:300px}\n',
  '.small{display:flex;align-items:flex-end;gap:20px;margin-top:8px}\n',
  'figure{margin:0;width:300px;text-align:center}\n',
  'figcaption{font-size:14px;line-height:1.35}\n',
  'small{color:#666}\n',
  '</style></head><body>\n<h2>adrftools: one line, Jost weights</h2>\n',
  '<div class="grid">\n', paste(rows, collapse = "\n"), '\n</div>',
  '\n<script>\n',
  '// Fit every name to the same width, 630 units.\n',
  'document.fonts.load("500 120px \'Jost\'").then(() => document.fonts.ready).then(() => {\n',
  '  for (const t of document.querySelectorAll("text.name")) {\n',
  '    const s = Math.min(170, 120 * 630 / t.getBBox().width);\n',
  '    t.setAttribute("font-size", s.toFixed(0));\n',
  '    const f = t.closest("figure");\n',
  '    if (f) f.querySelector(".size").textContent = "font-size " + s.toFixed(0);\n',
  '  }\n',
  '});\n</script>\n</body></html>\n')

writeLines(html, file.path(out_dir, "gallery-jost.html"), sep = "")

## The chosen design, Jost Medium at the size the page fitted it to (164), saved as a
## standalone SVG. It needs Jost installed until the text is outlined.
saved <- logo_svg("adrftools", "'Jost'", 500, 1000L) |>
  sub(pattern = 'font-size="120"', replacement = 'font-size="164"', fixed = TRUE)
writeLines(saved, file.path(out_dir, "adrftools-jost-medium.svg"))
