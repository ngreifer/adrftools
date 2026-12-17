## Round 3: compare the one-line layout (curve above the name) with a two-line layout
## ("adrf" over "tools", right-justified in the space under the curve), in Futura,
## Avenir Next, and DM Sans. Writes gallery-layout.html; DM Sans is installed in
## ~/Library/Fonts.

out_dir <- commandArgs(trailingOnly = TRUE)[1L]

pal <- c(fill = "#5AA3DA", border = "#C4DFF4")

hex_pts <- local({
  a <- (-90 + 60 * 0:5) * pi / 180
  paste(sprintf("%.1f,%.1f", 500 + 438 * cos(a), 500 + 438 * sin(a)), collapse = " ")
})

mu <- function(x) 0.10 + 0.74 / (1 + exp(-7 * (x - 0.42)))
hw <- function(x) 0.075 + 0.45 * (x - 0.45)^2

xs <- seq(0, 1, length.out = 120L)

## The one-line layout keeps the curve in the top half; the two-line layout lets it
## run corner to corner, leaving the lower right free for the name.
boxes <- list(
  one = c(x0 = 90, x1 = 910, y0 = 185, y1 = 600),
  two = c(x0 = 90, x1 = 910, y0 = 195, y1 = 750)
)

to_svg <- function(x, y, box) {
  cbind(box[["x0"]] + x * (box[["x1"]] - box[["x0"]]),
        box[["y1"]] - y * (box[["y1"]] - box[["y0"]]))
}

poly_d <- function(m) {
  paste0("M", paste(sprintf("%.1f,%.1f", m[, 1L], m[, 2L]), collapse = " L"))
}

graphic <- function(box) {
  curve_d <- poly_d(to_svg(xs, mu(xs), box))
  band_d <- paste0(poly_d(rbind(to_svg(xs, mu(xs) + hw(xs), box),
                                to_svg(rev(xs), mu(rev(xs)) - hw(rev(xs)), box))), " Z")
  sprintf(paste0('    <path d="%s" fill="#FFFFFF" fill-opacity="0.42"/>\n',
                 '    <path d="%s" fill="none" stroke="#FFFFFF" stroke-width="16"/>\n'),
          band_d, curve_d)
}

name_one <- function(family, weight) {
  sprintf(paste0('  <text class="one" x="500" y="745" text-anchor="middle" fill="#FFFFFF" ',
                 'font-family="%s" font-weight="%s" font-size="120">adrftools</text>\n'),
          family, weight)
}

## Both lines share one size, fitted in the browser so "tools" has the same width in
## every font; the first line is then placed one line-height above the second.
name_two <- function(family, weight) {
  sprintf(paste0(
    '  <g class="two" fill="#FFFFFF" font-family="%s" font-weight="%s" font-size="120" text-anchor="end">\n',
    '    <text class="l1" x="822" y="580">adrf</text>\n',
    '    <text class="l2" x="822" y="700">tools</text>\n',
    '  </g>\n'),
    family, weight)
}

logo_svg <- function(id, layout, family, weight) {
  sprintf(paste0(
    '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1000 1000" width="300" height="300">\n',
    '  <defs><clipPath id="hex-%s"><polygon points="%s"/></clipPath></defs>\n',
    '  <polygon points="%s" fill="%s" stroke="%s" stroke-width="100" stroke-linejoin="round"/>\n',
    '  <polygon points="%s" fill="%s" stroke="%s" stroke-width="8" stroke-linejoin="round"/>\n',
    '  <g clip-path="url(#hex-%s)">\n%s  </g>\n%s</svg>'),
    id, hex_pts, hex_pts, pal[["border"]], pal[["border"]], hex_pts, pal[["fill"]], pal[["fill"]],
    id, graphic(boxes[[layout]]),
    if (layout == "one") name_one(family, weight) else name_two(family, weight))
}

## Each row: a font, with the one-line layout for reference and the two-line layout in
## two weights.
rows <- list(
  list(name = "Futura", family = "Futura",
       cells = list(c("one", 500, "Medium"), c("two", 500, "Medium"), c("two", 700, "Bold"))),
  list(name = "Avenir Next", family = "'Avenir Next'",
       cells = list(c("one", 700, "Bold"), c("two", 600, "Demi Bold"), c("two", 700, "Bold"))),
  list(name = "DM Sans", family = "'DM Sans'",
       cells = list(c("one", 700, "Bold"), c("two", 600, "SemiBold"), c("two", 700, "Bold")))
)

row_html <- function(r) {
  figs <- vapply(r$cells, function(cl) {
    id <- gsub("[^a-z0-9]", "", tolower(paste(r$name, cl[[1L]], cl[[2L]])))
    lab <- if (cl[[1L]] == "one") "one line" else "two lines"
    sprintf('<figure>%s<figcaption><b>%s %s</b><br><small>%s</small><br><small class="size"></small></figcaption></figure>',
            logo_svg(id, cl[[1L]], r$family, cl[[2L]]), r$name, cl[[3L]], lab)
  }, character(1L))
  sprintf('<h3>%s</h3>\n<div class="grid">\n%s\n</div>', r$name, paste(figs, collapse = "\n"))
}

html <- paste0(
  '<!DOCTYPE html>\n<html><head><meta charset="utf-8"><title>adrftools logo layouts</title>\n<style>\n',
  'body{font-family:-apple-system,system-ui,sans-serif;margin:24px;color:#222}\n',
  '.grid{display:flex;flex-wrap:wrap;gap:8px 18px}\n',
  'figure{margin:0;width:300px;text-align:center}\n',
  'figcaption{font-size:14px;line-height:1.35;min-height:58px}\n',
  'small{color:#666}\n',
  '</style></head><body>\n<h2>adrftools: one line vs. two lines</h2>\n',
  paste(vapply(rows, row_html, character(1L)), collapse = "\n"),
  '\n<script>\n',
  'const TOOLS_WIDTH = 310, LINE_HEIGHT = 0.88, BASELINE = 712;\n',
  'document.fonts.ready.then(() => {\n',
  '  for (const t of document.querySelectorAll("text.one")) {\n',
  '    const s = Math.min(170, 120 * 600 / t.getBBox().width);\n',
  '    t.setAttribute("font-size", s.toFixed(0));\n',
  '    t.closest("figure").querySelector(".size").textContent = "font-size " + s.toFixed(0);\n',
  '  }\n',
  '  for (const g of document.querySelectorAll("g.two")) {\n',
  '    const s = 120 * TOOLS_WIDTH / g.querySelector(".l2").getBBox().width;\n',
  '    g.setAttribute("font-size", s.toFixed(0));\n',
  '    g.querySelector(".l2").setAttribute("y", BASELINE);\n',
  '    g.querySelector(".l1").setAttribute("y", (BASELINE - LINE_HEIGHT * s).toFixed(0));\n',
  '    g.closest("figure").querySelector(".size").textContent = "font-size " + s.toFixed(0);\n',
  '  }\n',
  '});\n</script>\n</body></html>\n')

writeLines(html, file.path(out_dir, "gallery-layout.html"), sep = "")
