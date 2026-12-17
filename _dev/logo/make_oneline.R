## Round 5: back to the round 2 layout (curve rising from the lower left, "adrftools"
## on one line under it), set in Futura Medium thickened by stroking the letters in
## their own color. The name is raised and enlarged from round 4. Plain Medium was
## chosen; it is shown beside versions thinned to open the "s" and the "a", each also drawn at the sizes the logo is seen at
## on a pkgdown site and a README. Writes gallery-oneline.html.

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

## `y` is the baseline, `width` the width the name is fitted to, and `stroke` the
## thickening in units a side. A negative `stroke` thins the letters instead, by
## stroking them in the blue of the fill, which is drawn over their edges.
logo_svg <- function(id, stroke, px, y = 745, width = 600) {
  sprintf(paste0(
    '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1000 1000" width="%d" height="%d">\n',
    '  <defs><clipPath id="hex-%s"><polygon points="%s"/></clipPath></defs>\n',
    '  <polygon points="%s" fill="%s" stroke="%s" stroke-width="100" stroke-linejoin="round"/>\n',
    '  <polygon points="%s" fill="%s" stroke="%s" stroke-width="8" stroke-linejoin="round"/>\n',
    '  <g clip-path="url(#hex-%s)">\n',
    '    <path d="%s" fill="#FFFFFF" fill-opacity="0.42"/>\n',
    '    <path d="%s" fill="none" stroke="#FFFFFF" stroke-width="16"/>\n',
    '  </g>\n',
    '  <text class="name" x="500" y="%s" data-width="%s" text-anchor="middle" fill="#FFFFFF" ',
    'stroke="%s" stroke-width="%s" stroke-linejoin="round" ',
    'font-family="Futura" font-weight="500" font-size="120">adrftools</text>\n',
    '</svg>'),
    px, px, id, hex_pts, hex_pts, pal[["border"]], pal[["border"]], hex_pts, pal[["fill"]],
    pal[["fill"]], id, band_d, curve_d, y, width,
    if (stroke < 0) pal[["fill"]] else "#FFFFFF", 2 * abs(stroke))
}

variants <- list(
  list(0, "Plain Futura Medium", "the chosen weight", 733, 630),
  list(-1, "Thinned 1 unit a side", "", 733, 630),
  list(-2, "Thinned 2 units a side", "", 733, 630),
  list(-3, "Thinned 3 units a side", "", 733, 630)
)

rows <- vapply(seq_along(variants), function(i) {
  v <- variants[[i]]
  sprintf(paste0(
    '<div class="row">\n<figure>%s<figcaption><b>%s</b><br><small>%s</small><br>',
    '<small class="size"></small></figcaption></figure>\n',
    '<div class="small">%s%s</div>\n</div>'),
    logo_svg(paste0("big", i), v[[1L]], 300L, v[[4L]], v[[5L]]), v[[2L]], v[[3L]],
    logo_svg(paste0("mid", i), v[[1L]], 120L, v[[4L]], v[[5L]]),
    logo_svg(paste0("sm", i), v[[1L]], 60L, v[[4L]], v[[5L]]))
}, character(1L))

html <- paste0(
  '<!DOCTYPE html>\n<html><head><meta charset="utf-8"><title>adrftools logo: one line</title>\n<style>\n',
  'body{font-family:-apple-system,system-ui,sans-serif;margin:24px;color:#222}\n',
  '.grid{display:flex;flex-wrap:wrap;gap:24px 22px}\n',
  '.row{display:flex;flex-direction:column;align-items:center;width:300px}\n',
  '.small{display:flex;align-items:flex-end;gap:20px;margin-top:8px}\n',
  'figure{margin:0;width:300px;text-align:center}\n',
  'figcaption{font-size:14px;line-height:1.35}\n',
  'small{color:#666}\n',
  '</style></head><body>\n<h2>adrftools: one line, Futura Medium and thinner</h2>\n',
  '<div class="grid">\n', paste(rows, collapse = "\n"), '\n</div>',
  '\n<script>\n',
  '// Fit each name to the width it asks for.\n',
  'document.fonts.ready.then(() => {\n',
  '  for (const t of document.querySelectorAll("text.name")) {\n',
  '    const s = Math.min(170, 120 * t.dataset.width / t.getBBox().width);\n',
  '    t.setAttribute("font-size", s.toFixed(0));\n',
  '    const f = t.closest("figure");\n',
  '    if (f) f.querySelector(".size").textContent = "font-size " + s.toFixed(0);\n',
  '  }\n',
  '});\n</script>\n</body></html>\n')

writeLines(html, file.path(out_dir, "gallery-oneline.html"), sep = "")
